#!/usr/bin/env python3
"""Step 7: per protein, contrast d = mean(r_BioEmu, r_AF3) - r_long (Pearson r from step 6),
then test across proteins whether d > 0: one-sided Wilcoxon signed-rank test, rank-biserial
effect size, bootstrap 95% interval of the median d, Holm correction (Figure 3d-f).

Input:  results/04_nmr_relaxation/summary_stats.csv from step 6
Output: results/04_nmr_relaxation/ensemble_contrast.csv and ensemble_contrast_per_protein.csv

Usage: python 04_nmr_relaxation/7_contrast_statistics.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
NMR_RESULTS_DIR = REPOSITORY_ROOT / "results" / "04_nmr_relaxation"

SUMMARY_TABLE_FILE = "summary_stats.csv"                                  # input, from step 6
ENSEMBLE_CONTRAST_FILE = "ensemble_contrast.csv"                          # output: one row per observable
ENSEMBLE_CONTRAST_PER_PROTEIN_FILE = "ensemble_contrast_per_protein.csv"  # output: the d values
OBSERVABLES = ("R1", "R2", "NOE")

# Method labels (as written in summary_stats.csv) of the two multi-run
# ensembles and of the single long trajectory.
ENSEMBLE_METHODS = ["bioemu", "AF3"]
LONG_TRAJECTORY_METHOD = "long simulation"

# The agreement statistic being contrasted.
METRIC = "pearson_r"

# Bootstrap of the median d.
N_BOOTSTRAP = 10000
RANDOM_SEED = 0


def holm_adjusted_p_values(p_values) -> np.ndarray:
    """Holm-Bonferroni step-down adjusted p-values, in the input order.

    The smallest p is multiplied by m, the next by m - 1, and so on; each
    adjusted value is forced to be at least the previous one and at most 1.
    """
    p_values = np.asarray(p_values, dtype=float)
    n_tests = len(p_values)
    adjusted = np.empty(n_tests)
    running_maximum = 0.0
    for rank, index in enumerate(np.argsort(p_values)):
        running_maximum = max(running_maximum, (n_tests - rank) * p_values[index])
        adjusted[index] = min(running_maximum, 1.0)
    return adjusted


def contrast_per_protein(summary: pd.DataFrame, observable: str) -> pd.DataFrame:
    """Per-protein table of the three Pearson r values and the contrast d.

    Returns:
        One row per protein (index: uniprot) with columns param, bioemu, AF3,
        long simulation, ensemble_mean and d.
    """
    rows = summary[summary["param"] == observable]
    table = rows.pivot(index="uniprot", columns="method", values=METRIC)
    table = table[ENSEMBLE_METHODS + [LONG_TRAJECTORY_METHOD]]
    incomplete_proteins = table.index[table.isna().any(axis=1)].tolist()
    if incomplete_proteins:
        print(f"  [{observable}] leaving out proteins with a missing ensemble: {incomplete_proteins}")
    table = table.dropna()
    table["ensemble_mean"] = table[ENSEMBLE_METHODS].mean(axis=1)
    table["d"] = table["ensemble_mean"] - table[LONG_TRAJECTORY_METHOD]
    table.insert(0, "param", observable)
    return table


def bootstrap_median_interval(contrasts: np.ndarray, random_generator) -> np.ndarray:
    """Percentile-bootstrap 95% interval of the median of the contrasts."""
    resampled_indices = random_generator.integers(0, len(contrasts),
                                                  size=(N_BOOTSTRAP, len(contrasts)))
    resampled_medians = np.median(contrasts[resampled_indices], axis=1)
    return np.percentile(resampled_medians, [2.5, 97.5])


def test_contrast(table: pd.DataFrame, observable: str, random_generator) -> dict:
    """One-sided Wilcoxon test, effect size and bootstrap interval for one observable."""
    contrasts = table["d"].values
    wilcoxon = stats.wilcoxon(contrasts, alternative="greater", method="auto")

    nonzero_contrasts = contrasts[contrasts != 0]
    ranks = stats.rankdata(np.abs(nonzero_contrasts))
    rank_biserial = ((ranks[nonzero_contrasts > 0].sum() - ranks[nonzero_contrasts < 0].sum())
                     / ranks.sum())

    interval_low, interval_high = bootstrap_median_interval(contrasts, random_generator)
    return {"param": observable, "n_proteins": len(contrasts),
            "n_ensembles_better": int((contrasts > 0).sum()),
            "n_long_better": int((contrasts < 0).sum()),
            "median_d": np.median(contrasts), "mean_d": contrasts.mean(),
            "boot95_lo": interval_low, "boot95_hi": interval_high,
            "wilcoxon_W_plus": wilcoxon.statistic, "p_one_sided": wilcoxon.pvalue,
            "rank_biserial": rank_biserial}


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Test whether the multi-run ensembles match experiment better than the "
                    "single long trajectory.")
    parser.add_argument("--summary-table", type=Path,
                        default=NMR_RESULTS_DIR / SUMMARY_TABLE_FILE,
                        help="summary_stats.csv from step 6 "
                             "(default: %(default)s)")
    parser.add_argument("--output-dir", type=Path, default=NMR_RESULTS_DIR,
                        help="folder for the two output tables (default: %(default)s)")
    return parser.parse_args()


def main():
    arguments = parse_arguments()
    summary = pd.read_csv(arguments.summary_table)
    missing_methods = set(ENSEMBLE_METHODS + [LONG_TRAJECTORY_METHOD]) - set(summary["method"].unique())
    if missing_methods:
        sys.exit(f"methods not found in {arguments.summary_table}: {missing_methods}")

    random_generator = np.random.default_rng(RANDOM_SEED)
    per_protein_tables, test_rows = [], []
    for observable in OBSERVABLES:
        table = contrast_per_protein(summary, observable)
        per_protein_tables.append(table.reset_index())
        test_rows.append(test_contrast(table, observable, random_generator))

    test_results = pd.DataFrame(test_rows)
    test_results["p_holm"] = holm_adjusted_p_values(test_results["p_one_sided"])
    per_protein = pd.concat(per_protein_tables, ignore_index=True)

    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    test_results.to_csv(arguments.output_dir / ENSEMBLE_CONTRAST_FILE, index=False)
    per_protein.to_csv(arguments.output_dir / ENSEMBLE_CONTRAST_PER_PROTEIN_FILE, index=False)

    pd.set_option("display.width", 200)
    pd.set_option("display.float_format", "{:.4f}".format)
    print("\nd = mean(r_bioemu, r_AF3) - r_long    H1: median d > 0 (one-sided)")
    print(test_results.to_string(index=False))
    print(f"\nWrote {arguments.output_dir / ENSEMBLE_CONTRAST_FILE} and "
          f"{arguments.output_dir / ENSEMBLE_CONTRAST_PER_PROTEIN_FILE}")


if __name__ == "__main__":
    main()
