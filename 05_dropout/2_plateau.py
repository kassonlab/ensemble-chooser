#!/usr/bin/env python3
"""Step 2 of the dropout analysis: from step 1's draws, find the plateau n* of each
ensemble and observable: the smallest number of runs k such that at least 95% of the
random subsets lie within the standard error of the all-runs Pearson r, at k and at
every larger size. Writes the per-protein tables and plateau_strict_summary.csv (Figure 4).

Input:  results/05_dropout/<UniProt>/convergence.csv from step 1
Output: results/05_dropout/<UniProt>/convergence_summary.csv and convergence_plateau.csv, and
        results/05_dropout/plateau_strict_summary.csv

Usage: python 05_dropout/2_plateau.py
"""

import argparse
import csv
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DROPOUT_DIR = REPOSITORY_ROOT / "results" / "05_dropout"

# The ten NMR proteins, in table order (shared with 04).
PROTEINS_TABLE = REPOSITORY_ROOT / "04_nmr_relaxation" / "proteins.csv"

ALL_DRAWS_FILE = "convergence.csv"              # input, from step 1
SUMMARY_FILE = "convergence_summary.csv"        # output, per protein (Figure 4a-c curves)
PLATEAU_FILE = "convergence_plateau.csv"        # output, per protein
PLATEAU_SUMMARY_FILE = "plateau_strict_summary.csv"   # output, all proteins (Figure 4d-f)

SUMMARY_COLUMNS = ["method", "param", "n_runs", "n_draws", "r_median", "r_mean", "r_p_lo", "r_p_hi",
                   "r_sd", "frac_within_tol", "rmsd_median", "rmsd_over_sigma_median", "n_residues",
                   "tau_c_ns", "MHz"]
PLATEAU_COLUMNS = ["method", "param", "n_runs_max", "r_full", "n_residues", "tol", "tol_source",
                   "plateau_N_median", "plateau_N_strict", "strict_fraction", "tau_c_ns", "MHz"]
PLATEAU_SUMMARY_COLUMNS = ["uniprot", "method", "param", "n_runs_max", "plateau_N_strict", "r_full"]

METHODS = ("bioemu", "AF3")
OBSERVABLES = ("R1", "R2", "NOE")

# Share of subsets that must lie within the tolerance (the paper uses 0.95).
DEFAULT_PLATEAU_FRACTION = 0.95

# Percentiles of r over the subsets: the shaded band in Figure 4a-c.
LOW_PERCENTILE = 10
HIGH_PERCENTILE = 90


def read_draws(csv_path):
    """Step 1's draws grouped as {(method, n_runs): {observable: [row, ...]}}, in file order.

    Returns:
        (groups, tau_c_ns text, MHz text); the dict keeps the order of the file
        (method by method, from N runs down to 1).
    """
    groups, tau_c_ns, mhz = {}, None, None
    with open(csv_path) as csv_file:
        for row in csv.DictReader(csv_file):
            key = (row["method"], int(row["n_runs"]))
            groups.setdefault(key, {observable: [] for observable in OBSERVABLES})[row["param"]].append(row)
            tau_c_ns, mhz = row["tau_c_ns"], row["MHz"]
    return groups, tau_c_ns, mhz


def values(rows, column):
    """One column of a group of draws, as a float array (draw order kept)."""
    return np.array([float(row[column]) for row in rows], dtype=float)


def tolerance_from_standard_error(pearson_r_all_runs, n_residues):
    """The change in r too small to count: the standard error of r itself,

        SE(r) = (1 - r^2) / sqrt(n - 3)        (n residues compared)

    e.g. about 0.026 for r = 0.85 and n = 120. NaN if r is not finite or n <= 4.
    """
    if not np.isfinite(pearson_r_all_runs) or n_residues <= 4:
        return np.nan
    return (1.0 - min(abs(pearson_r_all_runs), 1.0) ** 2) / np.sqrt(n_residues - 3)


def smallest_size_from_which_condition_holds(condition, largest_subset_size):
    """Smallest k for which condition holds at k AND at every larger size; NaN if none.

    Demanding every larger size makes this a plateau, not a crossing: a curve
    that dips into the band and out again does not count.
    """
    for subset_size in range(1, largest_subset_size + 1):
        if all(condition(larger_size) for larger_size in range(subset_size, largest_subset_size + 1)):
            return subset_size
    return np.nan


def find_plateau(r_by_size, r_all_runs, n_residues, number_of_runs, plateau_fraction):
    """Tolerance, plateaus and the share of subsets within tolerance at each size.

    plateau_N_strict (n*, used in the paper): at least plateau_fraction of the
    subsets are within the tolerance of the all-runs r. plateau_N_median: the
    median r is within it. Both at that size and every larger one.

    Returns:
        (tolerance, plateau_N_median, plateau_N_strict, {size: fraction within tolerance})
    """
    tolerance = tolerance_from_standard_error(r_all_runs, n_residues)
    median_r_by_size, fraction_within_by_size = {}, {}
    for subset_size in range(1, number_of_runs + 1):
        r_values = r_by_size.get(subset_size)
        has_r_values = r_values is not None and len(r_values)
        median_r_by_size[subset_size] = np.nanmedian(r_values) if has_r_values else np.nan
        if not has_r_values or not np.isfinite(tolerance):
            fraction_within_by_size[subset_size] = np.nan
        else:
            # A subset whose r is NaN compares as False: it counts as outside.
            with np.errstate(invalid="ignore"):
                fraction_within_by_size[subset_size] = float(
                    np.nanmean(np.abs(r_values - r_all_runs) <= tolerance))

    if not np.isfinite(tolerance):
        return tolerance, np.nan, np.nan, fraction_within_by_size
    plateau_median = smallest_size_from_which_condition_holds(
        lambda size: np.isfinite(median_r_by_size[size]) and abs(median_r_by_size[size] - r_all_runs) <= tolerance,
        number_of_runs)
    plateau_strict = smallest_size_from_which_condition_holds(
        lambda size: (np.isfinite(fraction_within_by_size[size])
                      and fraction_within_by_size[size] >= plateau_fraction),
        number_of_runs)
    return tolerance, plateau_median, plateau_strict, fraction_within_by_size


def analyse_protein(protein_dir, plateau_fraction):
    """Write convergence_summary.csv and convergence_plateau.csv of one protein.

    Returns:
        {method: (number of runs, {observable: (r_all_runs, plateau_N_strict)})}
    """
    groups, tau_c_ns, mhz = read_draws(protein_dir / ALL_DRAWS_FILE)
    methods_in_file = list(dict.fromkeys(method for method, _ in groups))

    summary_rows, plateau_rows, plateaus = [], [], {}
    for method in methods_in_file:
        sizes = [size for group_method, size in groups if group_method == method]   # N .. 1
        number_of_runs = max(sizes)
        r_by_observable = {observable: {} for observable in OBSERVABLES}
        n_residues_by_observable = {}
        for size in sizes:
            for observable in OBSERVABLES:
                rows = groups[(method, size)][observable]
                r_values = values(rows, "pearson_r")
                r_by_observable[observable][size] = r_values
                # Residues compared: the value of the last draw, as originally.
                n_residues_by_observable[observable] = int(rows[-1]["n_residues"])
                summary_rows.append({
                    "method": method, "param": observable, "n_runs": size, "n_draws": len(rows),
                    "r_median": np.nanmedian(r_values), "r_mean": np.nanmean(r_values),
                    "r_p_lo": np.nanpercentile(r_values, LOW_PERCENTILE),
                    "r_p_hi": np.nanpercentile(r_values, HIGH_PERCENTILE), "r_sd": np.nanstd(r_values),
                    "rmsd_median": np.nanmedian(values(rows, "rmsd")),
                    "rmsd_over_sigma_median": np.nanmedian(values(rows, "rmsd_over_sigma")),
                    "n_residues": int(rows[-1]["n_residues"]), "tau_c_ns": tau_c_ns, "MHz": mhz})

        plateaus[method] = (number_of_runs, {})
        for observable in OBSERVABLES:
            r_all_runs = float(r_by_observable[observable][number_of_runs][0])   # k = N: one draw
            n_residues = n_residues_by_observable[observable]                     # from k = 1
            tolerance, plateau_median, plateau_strict, fraction_within_by_size = find_plateau(
                r_by_observable[observable], r_all_runs, n_residues, number_of_runs, plateau_fraction)
            for row in summary_rows:
                if row["method"] == method and row["param"] == observable:
                    row["frac_within_tol"] = fraction_within_by_size.get(row["n_runs"], np.nan)
            plateau_rows.append([method, observable, number_of_runs, f"{r_all_runs:.6f}", n_residues,
                                 f"{tolerance:.6f}", "se_of_r", plateau_median, plateau_strict,
                                 plateau_fraction, tau_c_ns, mhz])
            plateaus[method][1][observable] = (r_all_runs, plateau_strict)
            print(f"    {method:<7} {observable:<4} r(all runs) = {r_all_runs:+.3f}  "
                  f"tolerance = {tolerance:.3f}  n* = {plateau_strict}")

    # Floats are written with 6 decimals, as in the published files.
    float_columns = ("r_median", "r_mean", "r_p_lo", "r_p_hi", "r_sd", "frac_within_tol",
                     "rmsd_median", "rmsd_over_sigma_median")
    with open(protein_dir / SUMMARY_FILE, "w", newline="") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=SUMMARY_COLUMNS)
        writer.writeheader()
        for row in summary_rows:
            writer.writerow({**row, **{column: f"{float(row[column]):.6f}" for column in float_columns}})
    with open(protein_dir / PLATEAU_FILE, "w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(PLATEAU_COLUMNS)
        writer.writerows(plateau_rows)
    return plateaus


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dropout-dir", type=Path, default=DEFAULT_DROPOUT_DIR,
                        help="folder with <UniProt>/convergence.csv from step 1")
    parser.add_argument("--plateau-fraction", type=float, default=DEFAULT_PLATEAU_FRACTION,
                        help="share of subsets that must lie within the standard error (default 0.95)")
    arguments = parser.parse_args()

    with open(PROTEINS_TABLE) as handle:
        uniprot_ids = [row["uniprot_id"] for row in csv.DictReader(handle)]

    summary_rows = []
    for uniprot_id in uniprot_ids:
        protein_dir = arguments.dropout_dir / uniprot_id
        if not (protein_dir / ALL_DRAWS_FILE).exists():
            print(f"  {uniprot_id}: no {ALL_DRAWS_FILE}; left out (run 1_convergence.py)")
            continue
        print(f"{uniprot_id}")
        plateaus = analyse_protein(protein_dir, arguments.plateau_fraction)
        for method in METHODS:
            for observable in OBSERVABLES:
                if method not in plateaus:          # ensemble missing
                    summary_rows.append([uniprot_id, method, observable, "", "", f"{np.nan:.6f}"])
                    continue
                number_of_runs, by_observable = plateaus[method]
                r_all_runs, plateau_strict = by_observable[observable]
                summary_rows.append([uniprot_id, method, observable, number_of_runs,
                                     "" if not np.isfinite(plateau_strict) else int(plateau_strict),
                                     f"{r_all_runs:.6f}"])

    output_path = arguments.dropout_dir / PLATEAU_SUMMARY_FILE
    with open(output_path, "w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(PLATEAU_SUMMARY_COLUMNS)
        writer.writerows(summary_rows)
    print(f"wrote {output_path}")


if __name__ == "__main__":
    main()
