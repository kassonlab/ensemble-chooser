#!/usr/bin/env python3
"""Step 3: UMAP map of one protein's conformations (Figure 2a-b), built from the pairwise
backbone RMSD of 2000 snapshots per ensemble (the same snapshots step 2 compares).

Input:  work/frames/<protein>_frames.npz from step 1
Output: results/03_conformational_sampling/umap/<protein>_umap.npz (embedding, ensemble, run and time of each snapshot)

Usage: python 03_conformational_sampling/3_umap.py --protein A4GCJ7
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.simplefilter('ignore')   # umap-learn/numba warnings that do not affect the result
import umap  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FRAMES_DIR = REPOSITORY_ROOT / 'work' / 'frames'   # written by step 1
DEFAULT_OUT_DIR = REPOSITORY_ROOT / 'results' / '03_conformational_sampling' / 'umap'

# The three ensembles, by the name of their simulation folder.
ENSEMBLES = ('bioemu_sim', 'alphafold_sim', '1micro')

SNAPSHOTS_PER_ENSEMBLE = 2000
# 50 neighbours keep the large-scale layout stable; a small minimum distance lets
# tight clusters stay tight. The fixed seed makes the map reproducible.
UMAP_NEIGHBOURS = 50
UMAP_MIN_DISTANCE = 0.05
RANDOM_SEED = 0
RMSD_BLOCK_SIZE = 192   # frames per BLAS call in the RMSD


# ---------------------------------------------------------------------------
# Which snapshots are embedded (identical to step 2)
# ---------------------------------------------------------------------------
def evenly_spaced_in_time(run_frames, time_ns, quota):
    """`quota` frames of one run, evenly spaced in time (first and last included)."""
    run_frames = run_frames[np.argsort(time_ns[run_frames])]
    if len(run_frames) <= quota:
        return run_frames
    return run_frames[np.linspace(0, len(run_frames) - 1, quota).astype(int)]


def select_snapshots(ensemble, run, time_ns):
    """2000 snapshots per ensemble, split evenly over its runs (first runs get the remainder)."""
    selected = []
    for name in ENSEMBLES:
        ensemble_frames = np.where(ensemble == name)[0]
        if not len(ensemble_frames):
            continue
        run_ids = np.unique(run[ensemble_frames])
        per_run, n_runs_with_one_more = divmod(SNAPSHOTS_PER_ENSEMBLE, len(run_ids))
        for rank, run_id in enumerate(run_ids):
            quota = per_run + (1 if rank < n_runs_with_one_more else 0)
            if quota > 0:
                selected.append(evenly_spaced_in_time(
                    ensemble_frames[run[ensemble_frames] == run_id], time_ns, quota))
    return np.sort(np.concatenate(selected))


# ---------------------------------------------------------------------------
# Pairwise RMSD after optimal superposition (identical to step 2)
# ---------------------------------------------------------------------------
def symmetric_3x3_eigenvalues(matrices):
    """Eigenvalues (ascending) of a batch of symmetric 3x3 matrices, closed form (Smith 1961)."""
    a00, a11, a22 = matrices[:, 0, 0], matrices[:, 1, 1], matrices[:, 2, 2]
    a01, a02, a12 = matrices[:, 0, 1], matrices[:, 0, 2], matrices[:, 1, 2]
    mean = (a00 + a11 + a22) / 3.0
    off_diagonal = a01 ** 2 + a02 ** 2 + a12 ** 2
    spread = np.sqrt(np.maximum(((a00 - mean) ** 2 + (a11 - mean) ** 2 + (a22 - mean) ** 2
                                 + 2.0 * off_diagonal) / 6.0, 0.0))
    is_identity_multiple = spread < 1e-12
    safe_spread = np.where(is_identity_multiple, 1.0, spread)
    b00, b11, b22 = (a00 - mean) / safe_spread, (a11 - mean) / safe_spread, (a22 - mean) / safe_spread
    b01, b02, b12 = a01 / safe_spread, a02 / safe_spread, a12 / safe_spread
    determinant = (b00 * (b11 * b22 - b12 * b12) - b01 * (b01 * b22 - b12 * b02)
                   + b02 * (b01 * b12 - b11 * b02))
    angle = np.arccos(np.clip(determinant / 2.0, -1.0, 1.0)) / 3.0
    largest = mean + 2.0 * spread * np.cos(angle)
    smallest = mean + 2.0 * spread * np.cos(angle + 2.0 * np.pi / 3.0)
    eigenvalues = np.stack([smallest, 3.0 * mean - largest - smallest, largest], axis=-1)
    if is_identity_multiple.any():
        eigenvalues[is_identity_multiple] = mean[is_identity_multiple, None]
    return eigenvalues


def center_frames(coords):
    """Frames centred on their centroid (float64) and their sums of squares."""
    centred = np.asarray(coords, dtype=np.float64)
    centred = centred - centred.mean(axis=1, keepdims=True)
    return centred, np.einsum('nij,nij->n', centred, centred)


def rmsd_between_blocks(centred_a, norms_a, centred_b, norms_b, n_atoms):
    """Kabsch RMSD of every frame of block a against every frame of block b."""
    n_a, n_b = centred_a.shape[0], centred_b.shape[0]
    left = centred_a.transpose(0, 2, 1).reshape(n_a * 3, -1)
    right = centred_b.transpose(1, 0, 2).reshape(-1, n_b * 3)
    correlations = (left @ right).reshape(n_a, 3, n_b, 3).transpose(0, 2, 1, 3).reshape(-1, 3, 3)
    singular_values = np.sqrt(np.maximum(
        symmetric_3x3_eigenvalues(np.matmul(correlations.transpose(0, 2, 1), correlations)), 0.0))
    reflection_sign = np.where(np.linalg.det(correlations) < 0.0, -1.0, 1.0)
    trace = singular_values[:, 2] + singular_values[:, 1] + reflection_sign * singular_values[:, 0]
    msd = (norms_a[:, None] + norms_b[None, :] - 2.0 * trace.reshape(n_a, n_b)) / n_atoms
    return np.sqrt(np.maximum(msd, 0.0))


def pairwise_rmsd(coords):
    """Symmetric float32 matrix of the RMSD (Angstrom) between every pair of frames."""
    centred, norms = center_frames(coords)
    n_frames, n_atoms = centred.shape[0], centred.shape[1]
    rmsd_matrix = np.zeros((n_frames, n_frames), dtype=np.float32)
    for start in range(0, n_frames, RMSD_BLOCK_SIZE):
        stop = min(start + RMSD_BLOCK_SIZE, n_frames)
        # Only the lower triangle is computed; it is mirrored below.
        rmsd_matrix[start:stop, :stop] = rmsd_between_blocks(
            centred[start:stop], norms[start:stop], centred[:stop], norms[:stop], n_atoms)
    rmsd_matrix = np.maximum(rmsd_matrix, rmsd_matrix.T)
    np.fill_diagonal(rmsd_matrix, 0.0)
    return rmsd_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--protein', required=True, help='frames file name, e.g. A4GCJ7 or P04271_af3100')
    parser.add_argument('--frames-dir', type=Path, default=DEFAULT_FRAMES_DIR)
    parser.add_argument('--out-dir', type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    frames_path = args.frames_dir / f'{args.protein}_frames.npz'
    if not frames_path.exists():
        sys.exit(f'no frames file at {frames_path}; run 1_extract_backbone.py first')
    frames = np.load(frames_path, allow_pickle=True)

    frame_index = select_snapshots(frames['method'], frames['run'], frames['time_ns'])
    coords = frames['coords'][frame_index]

    start_time = time.time()
    rmsd_matrix = pairwise_rmsd(coords)
    print(f'{args.protein}: pairwise RMSD of {len(coords)} snapshots ({time.time() - start_time:.0f}s)')

    embedding = umap.UMAP(metric='precomputed', n_neighbors=UMAP_NEIGHBOURS, min_dist=UMAP_MIN_DISTANCE,
                          random_state=RANDOM_SEED).fit_transform(rmsd_matrix.astype(np.float64))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    output_path = args.out_dir / f'{args.protein}_umap.npz'
    np.savez_compressed(output_path, embedding=embedding,
                        method=frames['method'][frame_index], run=frames['run'][frame_index],
                        time_ns=frames['time_ns'][frame_index], frame_index=frame_index)
    print(f'wrote {output_path}')


if __name__ == '__main__':
    main()
