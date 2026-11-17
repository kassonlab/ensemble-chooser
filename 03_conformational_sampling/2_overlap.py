#!/usr/bin/env python3
"""Step 2: overlap between the ensembles: the fraction of snapshots within 3 A of another
ensemble, with bootstrap (Figure 2c-e) or BioEmu-subsample-10 (SI) intervals.

Input:  work/frames/<protein>_frames.npz from step 1 (without it, the committed distances in
        results/03_conformational_sampling/nearest_replica_distances/ are used)
Output: results/03_conformational_sampling/nearest_replica_distances/<protein>_asym_nearest_*.npz and
        results/03_conformational_sampling/coverage_bootstrap/asymmetry_bootstrap_<tag>.csv

Usage:
    python 03_conformational_sampling/2_overlap.py                                          # Figure 2c-e
    python 03_conformational_sampling/2_overlap.py --frame-set matched --resample subsample # SI
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPOSITORY_ROOT / 'results' / '03_conformational_sampling'
DEFAULT_FRAMES_DIR = REPOSITORY_ROOT / 'work' / 'frames'           # written by step 1
DEFAULT_DISTANCES_DIR = RESULTS_DIR / 'nearest_replica_distances'  # committed
DEFAULT_OUT_DIR = RESULTS_DIR / 'coverage_bootstrap'

# The three ensembles, by the name of their simulation folder.
BIOEMU = 'bioemu_sim'        # BioEmu-seeded MD
AF3_100NS = 'alphafold_sim'  # AF3-seeded MD, 10 runs of 100 ns
AF3_1US = '1micro'           # AF3-seeded MD, one 1 us run
ENSEMBLES = (BIOEMU, AF3_100NS, AF3_1US)

# The three pairs compared, (A, B), in panel order. A -> B is the fraction of
# A's snapshots that have a snapshot of B within the cutoff.
ENSEMBLE_PAIRS = {
    'af3_1us': (AF3_100NS, AF3_1US),
    'bioemu_af3': (BIOEMU, AF3_100NS),
    'bioemu_1us': (BIOEMU, AF3_1US),
}

# The ten proteins (P04271's files carry the historical name P04271_af3100),
# and the BMRB entry each one is labelled with in the figure.
PROTEINS = ('A4GCJ7', 'O30195', 'P00282', 'P04271_af3100', 'P61926',
            'P62498', 'Q04773', 'Q14524', 'Q15046', 'Q6XBY4')
BMRB_ENTRY = {'A4GCJ7': '16907', 'O30195': '18477', 'P00282': '6243', 'P04271': '15923',
              'P61926': '50238', 'P62498': '18092', 'Q04773': '15562', 'Q14524': '30834',
              'Q15046': '19993', 'Q6XBY4': '27594'}

SNAPSHOTS_PER_ENSEMBLE = 2000   # the same snapshots step 3 embeds with UMAP
RMSD_CUTOFF_ANGSTROM = 3.0
REPEATS = 1000                  # bootstrap repeats or subsample draws
INTERVAL_PERCENT = 90.0         # 5th to 95th percentile
SEED = 0                        # reset for every protein
SUBSAMPLE_SIZE = 10             # BioEmu runs per draw = number of AF3 runs
BIOEMU_MAX_NS = 100.0           # matched set: BioEmu runs cut here, like the AF3 runs
TIME_TOLERANCE_NS = 1e-6
RMSD_BLOCK_SIZE = 192           # frames per BLAS call in the RMSD


# ---------------------------------------------------------------------------
# Which snapshots are compared
# ---------------------------------------------------------------------------
def evenly_spaced_in_time(run_frames, time_ns, quota):
    """`quota` frames of one run, evenly spaced in time (first and last included)."""
    run_frames = run_frames[np.argsort(time_ns[run_frames])]
    if len(run_frames) <= quota:
        return run_frames
    return run_frames[np.linspace(0, len(run_frames) - 1, quota).astype(int)]


def select_snapshots(ensemble, run, time_ns, snapshots_per_ensemble=SNAPSHOTS_PER_ENSEMBLE):
    """The same number of snapshots from each ensemble, split evenly over its runs.

    When the split is uneven, the first runs (in text order of their folders)
    get one extra snapshot. Deterministic: no random draws.
    """
    selected = []
    for name in ENSEMBLES:
        ensemble_frames = np.where(ensemble == name)[0]
        if not len(ensemble_frames):
            continue
        run_ids = np.unique(run[ensemble_frames])
        per_run, n_runs_with_one_more = divmod(snapshots_per_ensemble, len(run_ids))
        for rank, run_id in enumerate(run_ids):
            quota = per_run + (1 if rank < n_runs_with_one_more else 0)
            if quota > 0:
                selected.append(evenly_spaced_in_time(
                    ensemble_frames[run[ensemble_frames] == run_id], time_ns, quota))
    return np.sort(np.concatenate(selected))


def select_matched_snapshots(ensemble, run, time_ns):
    """The "matched" set used for the BioEmu-subsample-10 version.

    AF3 and the 1 us run keep the snapshots of select_snapshots. Every BioEmu run
    (cut at 100 ns) gets as many snapshots as one AF3 run has (200), so any draw
    of 10 BioEmu runs has as many snapshots, as evenly spaced, as the AF3 ensemble.

    Returns:
        (sorted frame indices, snapshots per BioEmu run)
    """
    standard = select_snapshots(ensemble, run, time_ns)
    af3_and_long = standard[np.isin(ensemble[standard], (AF3_100NS, AF3_1US))]
    af3_per_run = np.unique(run[standard][ensemble[standard] == AF3_100NS], return_counts=True)[1]
    per_run = int(af3_per_run.max())

    bioemu_frames = np.where((ensemble == BIOEMU) & (time_ns <= BIOEMU_MAX_NS + TIME_TOLERANCE_NS))[0]
    bioemu_selection = [evenly_spaced_in_time(bioemu_frames[run[bioemu_frames] == run_id], time_ns, per_run)
                        for run_id in np.unique(run[bioemu_frames])]
    return np.sort(np.concatenate([af3_and_long] + bioemu_selection)), per_run


# ---------------------------------------------------------------------------
# RMSD after optimal superposition, for millions of pairs at once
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
    """Kabsch RMSD of every frame of block a against every frame of block b.

    RMSD^2 = (|A|^2 + |B|^2 - 2 * sum of singular values of A^T B) / n_atoms,
    with the smallest singular value negated when the best fit is a reflection.
    """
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


def cross_rmsd(coords_a, coords_b):
    """float32 matrix of the RMSD (Angstrom) of every frame of A against every frame of B."""
    centred_a, norms_a = center_frames(coords_a)
    centred_b, norms_b = center_frames(coords_b)
    result = np.empty((len(centred_a), len(centred_b)), dtype=np.float32)
    for start in range(0, len(centred_a), RMSD_BLOCK_SIZE):
        stop = min(start + RMSD_BLOCK_SIZE, len(centred_a))
        result[start:stop] = rmsd_between_blocks(centred_a[start:stop], norms_a[start:stop],
                                                 centred_b, norms_b, centred_a.shape[1])
    return result


# ---------------------------------------------------------------------------
# Nearest RMSD from every snapshot to every run of the other ensembles (slow part)
# ---------------------------------------------------------------------------
def nearest_per_run(rmsd_matrix, run_of_column, n_runs):
    """[i, r] = smallest RMSD from row snapshot i to any snapshot of run r."""
    return np.stack([rmsd_matrix[:, run_of_column == r].min(axis=1) for r in range(n_runs)], axis=1)


def nearest_distances(coords, ensemble, run):
    """Every per-run nearest RMSD the six overlaps need.

    Key names are those of the original analysis, so the committed files can be read:
        M_<ens>     (1 us snapshots, runs of <ens>): nearest RMSD from each 1 us snapshot to each run
        E_<ens>     (snapshots of <ens>,): nearest RMSD from each snapshot to the 1 us run
        Erun_<ens>  run (0..N-1) of each snapshot of <ens>
        X_bio       (BioEmu snapshots, AF3 runs);  X_af3  (AF3 snapshots, BioEmu runs)
        frun_bio, frun_af3  copies of Erun_bioemu_sim / Erun_alphafold_sim
    """
    frames_of = {name: np.where(ensemble == name)[0] for name in ENSEMBLES}
    run_of = {name: np.searchsorted(np.unique(run[frames_of[name]]), run[frames_of[name]])
              for name in (BIOEMU, AF3_100NS)}
    n_runs = {name: run_of[name].max() + 1 for name in (BIOEMU, AF3_100NS)}

    distances, start_time = {}, time.time()
    for name in (AF3_100NS, BIOEMU):
        long_to_ensemble = cross_rmsd(coords[frames_of[AF3_1US]], coords[frames_of[name]])
        distances[f'M_{name}'] = nearest_per_run(long_to_ensemble, run_of[name], n_runs[name])
        distances[f'E_{name}'] = long_to_ensemble.min(axis=0)
        distances[f'Erun_{name}'] = run_of[name]
    bioemu_to_af3 = cross_rmsd(coords[frames_of[BIOEMU]], coords[frames_of[AF3_100NS]])
    distances['X_bio'] = nearest_per_run(bioemu_to_af3, run_of[AF3_100NS], n_runs[AF3_100NS])
    distances['X_af3'] = nearest_per_run(bioemu_to_af3.T, run_of[BIOEMU], n_runs[BIOEMU])
    distances['frun_bio'] = run_of[BIOEMU]
    distances['frun_af3'] = run_of[AF3_100NS]
    print(f'    distances for {len(coords)} snapshots ({time.time() - start_time:.0f}s)', flush=True)
    return distances


def load_or_compute_distances(protein, frame_set, frames_dir, distances_dir):
    """Per-run nearest distances of one protein.

    If step 1's frames file exists, the snapshots are selected from it and the
    saved distance file is reused only if it was computed on exactly those
    snapshots. Without the frames file, the committed distance file is used.
    """
    frames_path = frames_dir / f'{protein}_frames.npz'
    if not frames_path.exists():
        pattern = (f'{protein}_asym_nearest_umap.npz' if frame_set == 'umap'
                   else f'{protein}_asym_nearest_matched*_ens{BIOEMU_MAX_NS:g}ns.npz')
        matches = sorted(distances_dir.glob(pattern))
        if len(matches) != 1:
            sys.exit(f'{protein}: no frames file in {frames_dir} and no single {pattern} in {distances_dir}')
        return np.load(matches[0], allow_pickle=True)

    frames = np.load(frames_path, allow_pickle=True)
    ensemble, run, time_ns = frames['method'], frames['run'], frames['time_ns']
    if frame_set == 'umap':
        frame_index = select_snapshots(ensemble, run, time_ns)
        output_path = distances_dir / f'{protein}_asym_nearest_umap.npz'
    else:
        frame_index, per_run = select_matched_snapshots(ensemble, run, time_ns)
        output_path = distances_dir / f'{protein}_asym_nearest_matched{per_run}_ens{BIOEMU_MAX_NS:g}ns.npz'

    if output_path.exists():
        saved = np.load(output_path, allow_pickle=True)
        if np.array_equal(saved['frame_index'], frame_index):
            return saved
    print(f'  {protein}: computing distances', flush=True)
    distances = nearest_distances(frames['coords'][frame_index], ensemble[frame_index], run[frame_index])
    distances_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output_path, frame_index=frame_index, **distances)
    return np.load(output_path, allow_pickle=True)


# ---------------------------------------------------------------------------
# Overlap at 3 A, with resampling of runs (fast part)
# ---------------------------------------------------------------------------
def covered_fraction(is_covered, run_of_snapshot, n_runs, drawn_runs):
    """Fraction of the drawn runs' snapshots that are covered (a run drawn twice counts twice)."""
    covered_per_run = np.bincount(run_of_snapshot, weights=is_covered, minlength=n_runs)
    snapshots_per_run = np.bincount(run_of_snapshot, minlength=n_runs)
    return float(covered_per_run[drawn_runs].sum() / snapshots_per_run[drawn_runs].sum())


def pair_overlaps(distances, drawn_af3, drawn_bioemu):
    """{pair: (A -> B, B -> A)} for one draw of AF3 and BioEmu runs."""
    cutoff = RMSD_CUTOFF_ANGSTROM
    distinct_af3, distinct_bioemu = np.unique(drawn_af3), np.unique(drawn_bioemu)
    overlaps = {}
    for pair, name, drawn, distinct in (('af3_1us', AF3_100NS, drawn_af3, distinct_af3),
                                        ('bioemu_1us', BIOEMU, drawn_bioemu, distinct_bioemu)):
        long_to_run = distances[f'M_{name}']
        ensemble_to_long = covered_fraction(distances[f'E_{name}'] <= cutoff, distances[f'Erun_{name}'],
                                            long_to_run.shape[1], drawn)
        # A 1 us snapshot is covered if ANY drawn run comes within the cutoff.
        long_to_ensemble = float((long_to_run[:, distinct].min(axis=1) <= cutoff).mean())
        overlaps[pair] = (ensemble_to_long, long_to_ensemble)

    n_af3, n_bioemu = distances[f'M_{AF3_100NS}'].shape[1], distances[f'M_{BIOEMU}'].shape[1]
    bioemu_to_af3 = covered_fraction(distances['X_bio'][:, distinct_af3].min(axis=1) <= cutoff,
                                     distances[f'Erun_{BIOEMU}'], n_bioemu, drawn_bioemu)
    af3_to_bioemu = covered_fraction(distances['X_af3'][:, distinct_bioemu].min(axis=1) <= cutoff,
                                     distances[f'Erun_{AF3_100NS}'], n_af3, drawn_af3)
    overlaps['bioemu_af3'] = (bioemu_to_af3, af3_to_bioemu)
    return overlaps


def resample(distances, resampling):
    """{pair: array (REPEATS, 2)} of overlaps over the repeats.

    bootstrap: AF3 and BioEmu runs each drawn N of N with replacement.
    subsample: AF3 keeps all its runs; BioEmu gets SUBSAMPLE_SIZE distinct runs.
    """
    n_af3, n_bioemu = distances[f'M_{AF3_100NS}'].shape[1], distances[f'M_{BIOEMU}'].shape[1]
    random_generator = np.random.default_rng(SEED)
    repeated = {pair: np.empty((REPEATS, 2)) for pair in ENSEMBLE_PAIRS}
    for repeat in range(REPEATS):
        if resampling == 'subsample':
            drawn_af3 = np.arange(n_af3)
            drawn_bioemu = random_generator.choice(n_bioemu, SUBSAMPLE_SIZE, replace=False)
        else:
            drawn_af3 = random_generator.choice(n_af3, n_af3, replace=True)
            drawn_bioemu = random_generator.choice(n_bioemu, n_bioemu, replace=True)
        for pair, values in pair_overlaps(distances, drawn_af3, drawn_bioemu).items():
            repeated[pair][repeat] = values
    return repeated


def figure_label(protein):
    """BMRB entry of the protein, as shown in the figure."""
    return BMRB_ENTRY[protein.replace('_af3100', '')]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--frame-set', choices=('umap', 'matched'), default='umap',
                        help='umap: the 2000 snapshots per ensemble that step 3 embeds; '
                             'matched: 200 per BioEmu run, for --resample subsample')
    parser.add_argument('--resample', choices=('bootstrap', 'subsample'), default='bootstrap')
    parser.add_argument('--proteins', nargs='+', default=list(PROTEINS))
    parser.add_argument('--frames-dir', type=Path, default=DEFAULT_FRAMES_DIR)
    parser.add_argument('--distances-dir', type=Path, default=DEFAULT_DISTANCES_DIR)
    parser.add_argument('--out-dir', type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    is_subsample = args.resample == 'subsample'
    low, high = 50 - INTERVAL_PERCENT / 2, 50 + INTERVAL_PERCENT / 2
    rows = []
    for protein in args.proteins:
        distances = load_or_compute_distances(protein, args.frame_set, args.frames_dir, args.distances_dir)
        n_af3, n_bioemu = distances[f'M_{AF3_100NS}'].shape[1], distances[f'M_{BIOEMU}'].shape[1]
        full = pair_overlaps(distances, np.arange(n_af3), np.arange(n_bioemu))
        repeated = resample(distances, args.resample)
        for pair, (ensemble_a, ensemble_b) in ENSEMBLE_PAIRS.items():
            draws = repeated[pair]
            # Bootstrap: plot the all-run value. Subsample: plot the median over draws.
            a_to_b, b_to_a = np.median(draws, axis=0) if is_subsample else full[pair]
            (a_lo, b_lo), (a_hi, b_hi) = np.percentile(draws, [low, high], axis=0)
            asym_lo, asym_hi = np.percentile(draws[:, 0] - draws[:, 1], [low, high])
            rows.append([protein, figure_label(protein), args.frame_set, args.resample, pair,
                         ensemble_a, ensemble_b, n_af3, SUBSAMPLE_SIZE if is_subsample else n_bioemu,
                         n_bioemu, REPEATS, f'{full[pair][0]:.5f}', f'{full[pair][1]:.5f}',
                         f'{a_to_b:.5f}', f'{a_lo:.5f}', f'{a_hi:.5f}',
                         f'{b_to_a:.5f}', f'{b_lo:.5f}', f'{b_hi:.5f}',
                         f'{a_to_b - b_to_a:.5f}', f'{asym_lo:.5f}', f'{asym_hi:.5f}',
                         f'{float((draws[:, 0] > draws[:, 1]).mean()):.4f}',
                         f'{float((draws[:, 0] == draws[:, 1]).mean()):.4f}'])
        print(f'  {protein}: done', flush=True)

    tag = f'{RMSD_CUTOFF_ANGSTROM:g}A_' + ('umap2000' if args.frame_set == 'umap' else 'matched')
    if is_subsample:
        tag += f'_bioemusub{SUBSAMPLE_SIZE}'
    interval = f'ci{INTERVAL_PERCENT:g}'
    args.out_dir.mkdir(parents=True, exist_ok=True)
    output_path = args.out_dir / f'asymmetry_bootstrap_{tag}.csv'
    with open(output_path, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['protein', 'bmrb', 'frames', 'resample', 'pair', 'A', 'B', 'n_af3',
                         'n_bioemu_used', 'n_bioemu_total', 'nboot', 'A_to_B_full', 'B_to_A_full',
                         'A_to_B', f'A_to_B_{interval}_lo', f'A_to_B_{interval}_hi',
                         'B_to_A', f'B_to_A_{interval}_lo', f'B_to_A_{interval}_hi',
                         'asym_A_minus_B', f'asym_{interval}_lo', f'asym_{interval}_hi',
                         'frac_draws_A_to_B_gt_B_to_A', 'frac_draws_A_to_B_eq_B_to_A'])
        writer.writerows(rows)
    print(f'wrote {output_path}')


if __name__ == '__main__':
    main()
