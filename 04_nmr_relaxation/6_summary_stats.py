#!/usr/bin/env python3
"""Step 6: compare each ensemble's calculated R1, R2 and het-NOE with experiment, per
protein, and write summary_stats.csv (Pearson r, RMSD, ...), the data of Figure 3a-c.

Input:  each protein's experimental tables, tau_c_results.json and results/*_relaxation.csv
        (default: the committed copies in results/04_nmr_relaxation/)
Output: results/04_nmr_relaxation/summary_stats.csv

Usage: python 04_nmr_relaxation/6_summary_stats.py                         (committed results)
       python 04_nmr_relaxation/6_summary_stats.py --nmr-data-dir data/nmr  (after steps 0-5)
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPOSITORY_ROOT / "results" / "04_nmr_relaxation"

# BMRB entry and spectrometer field of each NMR protein, in output order.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

# Inputs inside each protein's analysis folder.
EXPERIMENTAL_RATES_FILE = "experimental_relaxation.csv"        # step 0
EXCHANGE_FLAGS_FILE = "experimental_relaxation_corrected.csv"  # step 4
TAU_C_RESULTS_FILE = "tau_c_results.json"                      # step 4
CALCULATED_RATES_FOLDER = "results"                            # step 5
SUMMARY_TABLE_FILE = "summary_stats.csv"                       # output
TAU_C_DECIMALS = 2

# Each ensemble's file stem, and the label written in the "method" column.
METHOD_LABEL_BY_FILE_STEM = {"bioemu": "bioemu", "af3_ensemble": "AF3", "af3_long": "long simulation"}
OBSERVABLES = ("R1", "R2", "NOE")

SUMMARY_COLUMNS = ["uniprot", "tau_c_ns", "MHz", "method", "param", "pearson_r", "rmsd",
                   "rmsd_over_sigma", "r2_one_to_one", "n_residues"]


def read_proteins():
    """All rows of proteins.csv, in file order."""
    with open(PROTEINS_TABLE) as handle:
        return list(csv.DictReader(handle))


def analysis_folder_of(protein, nmr_data_dir):
    """Where one protein's NMR files live: <NMR data>/<UniProt>/<BMRB entry>/analysis/."""
    return Path(nmr_data_dir) / protein["uniprot_id"] / protein["bmrb_entry"] / "analysis"


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------
def parse_number(text, default=np.nan):
    """A table entry as a float; blanks and the BMRB placeholders "." and "?" give the default."""
    if text is None or text.strip() in ("", ".", "?"):
        return default
    try:
        return float(text)
    except ValueError:
        return default


def load_experimental_rates(csv_path):
    """{residue: {"R1": ..., "R1_err": ..., ...}} from experimental_relaxation.csv."""
    rates_by_residue = {}
    with open(csv_path) as handle:
        for row in csv.DictReader(handle):
            try:
                residue_number = int(row["resid"])
            except (ValueError, KeyError, TypeError):
                continue
            record = {}
            for observable in OBSERVABLES:
                record[observable] = parse_number(row.get(observable))
                record[observable + "_err"] = parse_number(row.get(observable + "_err"), default=0.0)
            rates_by_residue[residue_number] = record
    return rates_by_residue


def load_exchange_flagged_residues(analysis_folder):
    """Residues step 4 flagged as exchange-broadened (exchange_flag == "excluded")."""
    flags_path = analysis_folder / EXCHANGE_FLAGS_FILE
    if not flags_path.exists():
        return set()
    with open(flags_path) as handle:
        return {int(row["resid"]) for row in csv.DictReader(handle)
                if (row.get("exchange_flag") or "").strip().lower() == "excluded"}


def load_calculated_rates(csv_path):
    """{"resids": ..., "R1": ..., "R2": ..., "NOE": ...} from a step 5 rates table."""
    table = np.genfromtxt(csv_path, delimiter=",", names=True)
    calculated = {"resids": np.atleast_1d(table["resid"]).astype(int)}
    calculated.update({observable: np.atleast_1d(table[observable]) for observable in OBSERVABLES})
    return calculated


# ---------------------------------------------------------------------------
# Agreement
# ---------------------------------------------------------------------------
def agreement_with_experiment(calculated, experimental, observable):
    """(pearson_r, rmsd, rmsd_over_sigma, n_residues) of one ensemble for one observable.

    Residues are paired by number and kept only if both values are finite.
    Fewer than three pairs give NaN statistics. rmsd_over_sigma divides the
    RMSD by the standard deviation of the experimental values.
    """
    experimental_values, calculated_values = [], []
    for index, residue_number in enumerate(calculated["resids"]):
        record = experimental.get(int(residue_number))
        if record is None:
            continue
        if np.isfinite(record[observable]) and np.isfinite(calculated[observable][index]):
            experimental_values.append(record[observable])
            calculated_values.append(calculated[observable][index])
    experimental_values, calculated_values = np.array(experimental_values), np.array(calculated_values)
    n_residues = len(experimental_values)
    if n_residues < 3:
        return np.nan, np.nan, np.nan, n_residues
    pearson_r = np.corrcoef(calculated_values, experimental_values)[0, 1]
    rmsd = np.sqrt(np.mean((calculated_values - experimental_values) ** 2))
    experimental_spread = np.std(experimental_values)
    rmsd_over_sigma = rmsd / experimental_spread if experimental_spread > 0 else np.nan
    return pearson_r, rmsd, rmsd_over_sigma, n_residues


def protein_rows(protein, nmr_data_dir):
    """The summary rows of one protein: every ensemble x observable."""
    analysis_folder = analysis_folder_of(protein, nmr_data_dir)
    experimental = load_experimental_rates(analysis_folder / EXPERIMENTAL_RATES_FILE)
    tau_c_results = json.loads((analysis_folder / TAU_C_RESULTS_FILE).read_text())
    tau_c_ns = round(tau_c_results["tau_c_ns"], TAU_C_DECIMALS)

    # MD C(t) is only 50 ns long, so calculated R2 contains no chemical exchange
    # (us-ms). The experimental R2 of exchange-broadened residues is therefore
    # left out; R1 and het-NOE keep every residue.
    for residue_number in load_exchange_flagged_residues(analysis_folder):
        if residue_number in experimental:
            experimental[residue_number]["R2"] = np.nan

    rows = []
    for file_stem, method_label in METHOD_LABEL_BY_FILE_STEM.items():
        rates_path = analysis_folder / CALCULATED_RATES_FOLDER / f"{file_stem}_relaxation.csv"
        calculated = load_calculated_rates(rates_path) if rates_path.exists() else None
        for observable in OBSERVABLES:
            if calculated is None:   # missing ensemble: blank in the figures, not a failure
                pearson_r, rmsd, rmsd_over_sigma, n_residues = np.nan, np.nan, np.nan, 0
            else:
                pearson_r, rmsd, rmsd_over_sigma, n_residues = agreement_with_experiment(
                    calculated, experimental, observable)
            # R^2 about the line y = x: also rewards getting the absolute values right.
            r2_one_to_one = 1.0 - np.asarray(rmsd_over_sigma, dtype=float) ** 2
            rows.append([protein["uniprot_id"], tau_c_ns, protein["spectrometer_mhz"], method_label,
                         observable, f"{pearson_r:.4f}", f"{rmsd:.4f}", f"{rmsd_over_sigma:.4f}",
                         f"{float(r2_one_to_one):.4f}", n_residues])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--nmr-data-dir", type=Path, default=RESULTS_DIR,
                        help="folder holding <UniProt>/<BMRB entry>/analysis/ of every protein "
                             "(default: the committed copies)")
    parser.add_argument("--output-dir", type=Path, default=RESULTS_DIR)
    arguments = parser.parse_args()

    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    output_path = arguments.output_dir / SUMMARY_TABLE_FILE
    with open(output_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(SUMMARY_COLUMNS)
        for protein in read_proteins():
            writer.writerows(protein_rows(protein, arguments.nmr_data_dir))
    print(f"wrote {output_path}")


if __name__ == "__main__":
    main()
