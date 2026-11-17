#!/usr/bin/env python3
"""Step 2: compute the N-H orientational correlation function
C(tau) = < P2( v(t) . v(t+tau) ) > of every residue in every MD run of one protein,
up to half the run or 50 ns, whichever is shorter.

Input:  <analysis folder>/nh_vectors/ from step 1
Output: <analysis folder>/correlation_functions/<run>_ct.npz

Usage: python 04_nmr_relaxation/2_compute_ct.py --protein O30195
       (P04271: add --max-frames af3_ensemble=1001 to use the first 100 ns of its 1 us AF3 runs)
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

NH_VECTORS_FOLDER = "nh_vectors"                     # input, from step 1
CORRELATION_FUNCTIONS_FOLDER = "correlation_functions"  # output

# The longest lag is half the run, but never longer than 50 ns. The cap gives
# the 1 us run a C(tau) of the same length as a 100 ns run.
MAX_LAG_FRACTION_OF_RUN = 0.5
MAX_LAG_NS = 50.0

PROGRESS_EVERY_N_LAGS = 200


def read_protein(uniprot_id):
    """The row of proteins.csv for one protein."""
    with open(PROTEINS_TABLE) as handle:
        for row in csv.DictReader(handle):
            if row["uniprot_id"] == uniprot_id:
                return row
    sys.exit(f"{uniprot_id} is not in {PROTEINS_TABLE}")


def analysis_folder_of(protein, nmr_data_dir):
    """Where one protein's NMR files live: <NMR data>/<UniProt>/<BMRB entry>/analysis/."""
    return Path(nmr_data_dir) / protein["uniprot_id"] / protein["bmrb_entry"] / "analysis"


def correlation_function(unit_vectors, n_lags):
    """C(tau) of every residue: for each lag, P2 of the cosine between v(t) and
    v(t + tau), averaged over all time origins t.

    Args:
        unit_vectors: (n_frames, n_residues, 3) N-H unit vectors, kept in float32
            as stored so the result matches the original analysis exactly.
        n_lags: Number of lags (0 .. n_lags - 1 frames).

    Returns:
        C(tau), shape (n_lags, n_residues), float64.
    """
    n_frames, n_residues, _ = unit_vectors.shape
    correlation = np.zeros((n_lags, n_residues), dtype=np.float64)
    print(f"    Computing C(t): {n_lags} lags, {n_residues} residues, {n_frames} frames")

    start_time = time.time()
    for lag in range(n_lags):
        cosine = np.einsum("ijk,ijk->ij", unit_vectors[:n_frames - lag], unit_vectors[lag:n_frames])
        second_legendre_polynomial = (3.0 * cosine**2 - 1.0) / 2.0
        correlation[lag] = np.mean(second_legendre_polynomial, axis=0)

        if (lag + 1) % PROGRESS_EVERY_N_LAGS == 0 or lag == n_lags - 1:
            elapsed = max(time.time() - start_time, 1e-9)
            remaining = (n_lags - lag - 1) / ((lag + 1) / elapsed)
            print(f"      lag {lag + 1}/{n_lags} ({elapsed:.0f} s elapsed, ~{remaining:.0f} s remaining)")
    return correlation


def number_of_lags(n_frames, time_step_ps):
    """Half the run, capped at MAX_LAG_NS."""
    n_lags = int(n_frames * MAX_LAG_FRACTION_OF_RUN)
    n_lags_at_cap = int(MAX_LAG_NS * 1000.0 / time_step_ps)   # ns -> frames
    if n_lags_at_cap < n_lags:
        print(f"    Capping the longest lag: {n_lags} -> {n_lags_at_cap} frames ({MAX_LAG_NS} ns)")
        n_lags = n_lags_at_cap
    return n_lags


def parse_max_frames(items):
    """Turn ["af3_ensemble=1001", ...] into {"af3_ensemble": 1001}."""
    max_frames_by_stem = {}
    for item in items or []:
        stem, _, count = item.partition("=")
        if not stem or not count.isdigit() or int(count) < 2:
            raise SystemExit(f"--max-frames expects STEM=N with N >= 2, got {item!r}")
        max_frames_by_stem[stem] = int(count)
    return max_frames_by_stem


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--protein", required=True, help="UniProt ID (see proteins.csv)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="folder holding <UniProt>/<BMRB entry>/")
    parser.add_argument("--max-frames", action="append", metavar="STEM=N",
                        help="use only the first N frames of every <STEM>_sim_*.npz")
    parser.add_argument("--overwrite", action="store_true",
                        help="recompute runs that already have a C(t) file")
    arguments = parser.parse_args()
    max_frames_by_stem = parse_max_frames(arguments.max_frames)

    analysis_folder = analysis_folder_of(read_protein(arguments.protein), arguments.nmr_data_dir)
    vector_files = sorted((analysis_folder / NH_VECTORS_FOLDER).glob("*.npz"))
    if not vector_files:
        sys.exit(f"No .npz files in {analysis_folder / NH_VECTORS_FOLDER}/. Run 1_extract_nh.py first.")
    output_folder = analysis_folder / CORRELATION_FUNCTIONS_FOLDER
    output_folder.mkdir(exist_ok=True)

    for vector_file in vector_files:
        output_path = output_folder / f"{vector_file.stem}_ct.npz"
        if output_path.exists() and not arguments.overwrite:
            print(f"  {output_path.name} exists, skipping")
            continue
        print(f"\n  Processing {vector_file.name}...")
        stored = np.load(vector_file)
        unit_vectors, residue_numbers, time_step_ps = stored["vectors"], stored["resids"], float(stored["dt"])

        # Optionally keep only the first N frames (e.g. the first 100 ns of a
        # longer run). Rotation was removed relative to each run's own first
        # frame, so this equals having extracted only N frames.
        n_frames_in_file = unit_vectors.shape[0]
        frame_limit = max_frames_by_stem.get(vector_file.stem.split("_sim_")[0])
        if frame_limit is not None and n_frames_in_file > frame_limit:
            unit_vectors = unit_vectors[:frame_limit]
            print(f"    Using the first {frame_limit} of {n_frames_in_file} frames")

        n_frames = unit_vectors.shape[0]
        correlation = correlation_function(unit_vectors, number_of_lags(n_frames, time_step_ps))
        np.savez_compressed(output_path, ct=correlation, resids=residue_numbers, dt=time_step_ps,
                            n_frames=n_frames, n_frames_original=n_frames_in_file)
        print(f"    Saved {output_path.name}")


if __name__ == "__main__":
    main()
