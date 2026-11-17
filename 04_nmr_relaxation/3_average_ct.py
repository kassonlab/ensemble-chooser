#!/usr/bin/env python3
"""Step 3: average the C(tau) of all runs of each ensemble (BioEmu, AF3 100 ns, AF3 1 us)
of one protein; runs of different length are cut to the shortest.

Input:  <analysis folder>/correlation_functions/ from step 2
Output: <analysis folder>/averaged_ct/<ensemble>_avg_ct.npz

Usage: python 04_nmr_relaxation/3_average_ct.py --protein O30195
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

CORRELATION_FUNCTIONS_FOLDER = "correlation_functions"   # input, from step 2
AVERAGED_CORRELATION_FUNCTIONS_FOLDER = "averaged_ct"    # output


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


def group_runs_by_ensemble(correlation_files):
    """{ensemble stem: [per-run C(t) files]}, keeping the sorted order."""
    files_by_stem = {}
    for correlation_file in correlation_files:
        run_name = correlation_file.stem.replace("_ct", "")
        name_parts = run_name.split("_sim_")
        stem = name_parts[0] if len(name_parts) == 2 else run_name
        files_by_stem.setdefault(stem, []).append(correlation_file)
    return files_by_stem


def average_ensemble(stem, correlation_files, output_folder):
    """Average one ensemble's C(tau) over its runs and save the mean and spread.

    Averaging C(tau) first and computing the spectral density afterwards is the
    statistically correct way to treat an ensemble of runs. Runs whose residue
    list differs from the first run's are skipped.
    """
    print(f"\nAveraging {stem} ({len(correlation_files)} runs)")
    run_correlations = []
    residue_numbers, time_step_ps = None, None
    for correlation_file in correlation_files:
        stored = np.load(correlation_file)
        if residue_numbers is None:
            residue_numbers, time_step_ps = stored["resids"], float(stored["dt"])
        elif not np.array_equal(stored["resids"], residue_numbers):
            print(f"  WARNING: {correlation_file.name} has different residues, skipping")
            continue
        run_correlations.append(stored["ct"])

    shortest = min(correlation.shape[0] for correlation in run_correlations)
    if any(correlation.shape[0] != shortest for correlation in run_correlations):
        print(f"  Cutting every C(t) to the shortest run: {shortest} lags")
    run_correlations = [correlation[:shortest] for correlation in run_correlations]

    output_path = output_folder / f"{stem}_avg_ct.npz"
    np.savez_compressed(output_path, avg_ct=np.mean(run_correlations, axis=0),
                        std_ct=np.std(run_correlations, axis=0), resids=residue_numbers,
                        dt=time_step_ps, n_trajs=len(run_correlations))
    print(f"  Saved {output_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--protein", required=True, help="UniProt ID (see proteins.csv)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="folder holding <UniProt>/<BMRB entry>/")
    arguments = parser.parse_args()

    analysis_folder = analysis_folder_of(read_protein(arguments.protein), arguments.nmr_data_dir)
    correlation_files = sorted((analysis_folder / CORRELATION_FUNCTIONS_FOLDER).glob("*_ct.npz"))
    if not correlation_files:
        sys.exit(f"No C(t) files in {analysis_folder / CORRELATION_FUNCTIONS_FOLDER}/. Run 2_compute_ct.py first.")
    output_folder = analysis_folder / AVERAGED_CORRELATION_FUNCTIONS_FOLDER
    output_folder.mkdir(exist_ok=True)
    for stem, files in group_runs_by_ensemble(correlation_files).items():
        average_ensemble(stem, files, output_folder)


if __name__ == "__main__":
    main()
