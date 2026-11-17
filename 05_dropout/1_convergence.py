#!/usr/bin/env python3
"""Step 1 of the dropout analysis: for every subset size k (N runs down to 1), draw 100
random subsets of k runs, compute R1, R2 and het-NOE from the subset, and score them
against experiment (Pearson r). Writes every draw to convergence.csv.

Input:  each protein's correlation_functions/, experimental tables and tau_c_results.json from 04_nmr_relaxation
Output: results/05_dropout/<UniProt>/convergence.csv (every random subset's scores)

Usage: python 05_dropout/1_convergence.py                    (all ten proteins)
       python 05_dropout/1_convergence.py --proteins O30195
"""

import argparse
import csv
import json
import zlib
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"
DEFAULT_OUTPUT_DIR = REPOSITORY_ROOT / "results" / "05_dropout"

# BMRB entry and spectrometer field of each NMR protein (shared with 04).
PROTEINS_TABLE = REPOSITORY_ROOT / "04_nmr_relaxation" / "proteins.csv"

# Inputs inside each protein's analysis folder (written by 04_nmr_relaxation).
EXPERIMENTAL_RATES_FILE = "experimental_relaxation.csv"        # step 0
EXCHANGE_FLAGS_FILE = "experimental_relaxation_corrected.csv"  # step 4
TAU_C_RESULTS_FILE = "tau_c_results.json"                      # step 4
CORRELATION_FUNCTIONS_FOLDER = "correlation_functions"         # step 2
MAIN_RESULTS_FOLDER = "results"                                # step 5 (self-check only)
TAU_C_DECIMALS = 2                                             # tau_c used rounded to 0.01 ns

ALL_DRAWS_FILE = "convergence.csv"   # output
ALL_DRAWS_COLUMNS = ["method", "param", "draw", "n_runs", "pearson_r", "rmsd",
                     "rmsd_over_sigma", "n_residues", "tau_c_ns", "MHz"]

# The ensembles whose run count is varied: (file stem of their C(t) files, method label).
# The 1 us run is a single run, so it has nothing to vary. The method label is
# written into the tables AND seeds the random generator, so it must stay
# exactly "bioemu" / "AF3" for the published subsets to be drawn again.
SWEPT_ENSEMBLES = (("bioemu", "bioemu"), ("af3_ensemble", "AF3"))

DRAWS_PER_SUBSET_SIZE = 100

# Each ensemble gets its own random stream, seeded with (RANDOM_SEED, crc32 of
# its method label). The protein is NOT part of the seed, so two proteins with
# the same number of runs get the same sequence of subsets (as positions in
# their run lists). This is how the published numbers were made.
RANDOM_SEED = 0

OBSERVABLES = ("R1", "R2", "NOE")

# Self-check: with all runs pooled, the rates must equal 04's results (written with 4 decimals).
SELF_CHECK_TOLERANCE = 2e-4

# Physical constants (identical to 04_nmr_relaxation/5_compute_relaxation.py).
VACUUM_PERMEABILITY = 4 * np.pi * 1e-7     # mu_0
REDUCED_PLANCK_CONSTANT = 1.0546e-34       # hbar, J s
GYROMAGNETIC_RATIO_1H = 2.6752e8           # gamma_H, rad / (s T)
GYROMAGNETIC_RATIO_15N = -2.7126e7         # gamma_N, rad / (s T)
NH_BOND_LENGTH_M = 1.02e-10                # r_NH, m
CSA_15N = -170e-6                          # 15N chemical shift anisotropy (-170 ppm)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def read_proteins():
    """All rows of proteins.csv (uniprot_id, bmrb_entry, spectrometer_mhz), in file order."""
    with open(PROTEINS_TABLE) as handle:
        return list(csv.DictReader(handle))


def read_experimental_rates(csv_path):
    """{residue: {"R1": value, "R2": value, "NOE": value}}; empty cells become NaN."""
    rates_by_residue = {}
    with open(csv_path) as csv_file:
        for row in csv.DictReader(csv_file):
            try:
                residue_number = int(row["resid"])
            except (ValueError, KeyError):
                continue
            rates_by_residue[residue_number] = {
                observable: (float(row[observable]) if row.get(observable) else np.nan)
                for observable in OBSERVABLES}
    return rates_by_residue


def read_exchange_broadened_residues(csv_path):
    """Residues 04's step 4 flagged as exchange-broadened ("excluded")."""
    if not csv_path.exists():
        return set()
    with open(csv_path) as csv_file:
        return {int(row["resid"]) for row in csv.DictReader(csv_file)
                if row.get("exchange_flag", "").strip().lower() == "excluded"}


def read_correlation_functions(correlation_folder, file_stem):
    """Per-run C(t) of one ensemble: (list of (n_lags, n_residues) arrays, residues, time step ps).

    Files are read in text order (sim_10 before sim_2). The order matters:
    random subsets are drawn as positions in this list.
    """
    run_files = sorted(correlation_folder.glob(f"{file_stem}_sim_*_ct.npz"))
    if not run_files:
        return None, None, None
    correlation_functions, residue_numbers, time_step_ps = [], None, None
    for run_file in run_files:
        run_data = np.load(run_file)
        if residue_numbers is None:
            residue_numbers, time_step_ps = run_data["resids"], float(run_data["dt"])
        elif not np.array_equal(run_data["resids"], residue_numbers):
            print(f"  WARNING: {run_file.name} has different residues, skipping!")
            continue
        correlation_functions.append(run_data["ct"])
    return correlation_functions, residue_numbers, time_step_ps


# ---------------------------------------------------------------------------
# Physics (the same equations as 04_nmr_relaxation, vectorised over residues)
# ---------------------------------------------------------------------------
def field_dependent_constants(spectrometer_mhz):
    """(omega_H, omega_N, dipolar prefactor d^2/4, CSA prefactor c^2/3) at one field."""
    magnetic_field_tesla = spectrometer_mhz * 1e6 * 2 * np.pi / GYROMAGNETIC_RATIO_1H
    omega_h = GYROMAGNETIC_RATIO_1H * magnetic_field_tesla
    omega_n = abs(GYROMAGNETIC_RATIO_15N) * magnetic_field_tesla
    dipolar_coupling = (VACUUM_PERMEABILITY * REDUCED_PLANCK_CONSTANT
                        * GYROMAGNETIC_RATIO_1H * GYROMAGNETIC_RATIO_15N) / (4 * np.pi * NH_BOND_LENGTH_M**3)
    return omega_h, omega_n, dipolar_coupling**2 / 4.0, (omega_n * CSA_15N) ** 2 / 3.0


def spectral_densities_of_run(correlation_function, time_step_ps, tau_c_s, angular_frequencies):
    """J(omega) of one run at each frequency, per residue: shape (n_frequencies, n_residues).

    C_total(t) = C_internal(t) exp(-t/tau_c);  J(omega) = (2/5) integral C_total(t) cos(omega t) dt.
    Averaging J over the runs of a subset equals averaging C(t) first, because
    the transform is linear.
    """
    time_step_s = time_step_ps * 1e-12
    lag_times_s = np.arange(correlation_function.shape[0]) * time_step_s
    total_correlation = correlation_function * np.exp(-lag_times_s / tau_c_s)[:, None]
    return np.array([(2.0 / 5.0) * np.trapezoid(
        total_correlation * np.cos(angular_frequency * lag_times_s)[:, None], dx=time_step_s, axis=0)
        for angular_frequency in angular_frequencies])


def relaxation_rates(spectral_densities, dipolar_prefactor, csa_prefactor):
    """{"R1", "R2", "NOE"} per residue from J at [0, wN, wH, wH - wN, wH + wN]."""
    j_zero, j_n, j_h, j_h_minus_n, j_h_plus_n = spectral_densities
    r1 = dipolar_prefactor * (j_h_minus_n + 3 * j_n + 6 * j_h_plus_n) + csa_prefactor * j_n
    r2 = ((dipolar_prefactor / 2.0) * (4 * j_zero + j_h_minus_n + 3 * j_n + 6 * j_h + 6 * j_h_plus_n)
          + (csa_prefactor / 6.0) * (4 * j_zero + 3 * j_n))
    with np.errstate(divide="ignore", invalid="ignore"):
        noe = 1.0 + dipolar_prefactor * (GYROMAGNETIC_RATIO_1H / GYROMAGNETIC_RATIO_15N) \
            * (6 * j_h_plus_n - j_h_minus_n) / r1
    noe = np.where(np.abs(r1) > 1e-10, noe, np.nan)
    return {"R1": r1, "R2": r2, "NOE": noe}


# ---------------------------------------------------------------------------
# Agreement with experiment
# ---------------------------------------------------------------------------
def match_residues_to_experiment(residue_numbers, experimental_rates, observable):
    """(positions of residues that have a finite experimental value, those values)."""
    positions, values = [], []
    for position, residue_number in enumerate(residue_numbers):
        experimental = experimental_rates.get(int(residue_number))
        if experimental is not None and np.isfinite(experimental[observable]):
            positions.append(position)
            values.append(experimental[observable])
    return np.array(positions, dtype=int), np.array(values, dtype=float)


def agreement_with_experiment(calculated_values, matched_positions, experimental_values):
    """(pearson_r, rmsd, rmsd/sigma_experiment, residues compared); NaN if < 3 residues."""
    if len(matched_positions) == 0:
        return np.nan, np.nan, np.nan, 0
    calculated = calculated_values[matched_positions]
    is_finite = np.isfinite(calculated)
    n_residues = int(is_finite.sum())
    if n_residues < 3:
        return np.nan, np.nan, np.nan, n_residues
    calculated, experimental = calculated[is_finite], experimental_values[is_finite]
    if np.std(calculated) == 0 or np.std(experimental) == 0:
        return np.nan, np.nan, np.nan, n_residues
    pearson_r = np.corrcoef(calculated, experimental)[0, 1]
    rmsd = np.sqrt(np.mean((calculated - experimental) ** 2))
    experimental_sd = np.std(experimental)
    return pearson_r, rmsd, (rmsd / experimental_sd if experimental_sd > 0 else np.nan), n_residues


# ---------------------------------------------------------------------------
# The sweep over subset sizes
# ---------------------------------------------------------------------------
def sweep_subset_sizes(spectral_densities_per_run, residue_numbers, experimental_rates,
                       method_label, dipolar_prefactor, csa_prefactor):
    """Score random subsets of runs, for every subset size from N down to 1.

    At every size k < N, 100 subsets of k distinct runs are drawn (independent
    draws may repeat a subset when few exist). k = N is evaluated once, with
    every run: it reproduces 04's result. A subset's rates come from the mean
    of its runs' spectral densities.

    Returns:
        One dict per draw and observable (the rows of convergence.csv).
    """
    number_of_runs = spectral_densities_per_run.shape[0]
    random_generator = np.random.default_rng((RANDOM_SEED, zlib.crc32(method_label.encode())))
    matched_by_observable = {observable: match_residues_to_experiment(residue_numbers, experimental_rates,
                                                                      observable)
                             for observable in OBSERVABLES}
    draw_rows = []
    for subset_size in range(number_of_runs, 0, -1):     # all runs first, then fewer
        draws_at_this_size = 1 if subset_size == number_of_runs else DRAWS_PER_SUBSET_SIZE
        for draw_index in range(draws_at_this_size):
            if subset_size == number_of_runs:
                run_positions = np.arange(number_of_runs)
            else:
                run_positions = random_generator.choice(number_of_runs, size=subset_size, replace=False)
            rates = relaxation_rates(spectral_densities_per_run[run_positions].mean(axis=0),
                                     dipolar_prefactor, csa_prefactor)
            for observable in OBSERVABLES:
                matched_positions, experimental_values = matched_by_observable[observable]
                pearson_r, rmsd, rmsd_over_sigma, n_residues = agreement_with_experiment(
                    rates[observable], matched_positions, experimental_values)
                draw_rows.append({"method": method_label, "param": observable, "draw": draw_index,
                                  "n_runs": subset_size, "pearson_r": pearson_r, "rmsd": rmsd,
                                  "rmsd_over_sigma": rmsd_over_sigma, "n_residues": n_residues})
    return draw_rows


def check_all_runs_against_main_results(rates_all_runs, residue_numbers, results_csv):
    """Print PASS/FAIL: all runs pooled must reproduce 04's rates (never stops the run).

    A FAIL usually means the lag window shared by both ensembles here is
    shorter than the one 04 averaged over (one run shorter than the others).
    """
    if not results_csv.exists():
        print(f"    self-check: skipped, no {results_csv}")
        return
    saved = np.genfromtxt(results_csv, delimiter=",", names=True)
    if not np.array_equal(np.atleast_1d(saved["resid"]).astype(int), np.asarray(residue_numbers).astype(int)):
        print(f"    self-check: skipped, residue lists differ from {results_csv.name}")
        return
    largest_difference = max(np.nanmax(np.abs(np.atleast_1d(saved[observable]) - rates_all_runs[observable]))
                             for observable in OBSERVABLES)
    verdict = "PASS" if largest_difference < SELF_CHECK_TOLERANCE else "FAIL"
    print(f"    self-check against {results_csv.name}: largest difference {largest_difference:.2e}  {verdict}")


# ---------------------------------------------------------------------------
# One protein
# ---------------------------------------------------------------------------
def analyse_protein(protein, nmr_data_dir, output_dir):
    """Draw and score the subsets of one protein; write <output_dir>/<UniProt>/convergence.csv."""
    analysis_folder = Path(nmr_data_dir) / protein["uniprot_id"] / protein["bmrb_entry"] / "analysis"
    spectrometer_mhz = int(protein["spectrometer_mhz"])
    tau_c_ns = round(json.loads((analysis_folder / TAU_C_RESULTS_FILE).read_text())["tau_c_ns"],
                     TAU_C_DECIMALS)
    print(f"\n{protein['uniprot_id']} (BMRB {protein['bmrb_entry']}): tau_c = {tau_c_ns} ns, "
          f"{spectrometer_mhz} MHz")

    # MD C(t) cannot contain chemical exchange (us-ms), so the experimental R2 of
    # exchange-broadened residues is left out (as in 04's step 6).
    experimental_rates = read_experimental_rates(analysis_folder / EXPERIMENTAL_RATES_FILE)
    for residue_number in read_exchange_broadened_residues(analysis_folder / EXCHANGE_FLAGS_FILE):
        if residue_number in experimental_rates:
            experimental_rates[residue_number]["R2"] = np.nan

    loaded_ensembles = {}
    for file_stem, method_label in SWEPT_ENSEMBLES:
        correlation_functions, residue_numbers, time_step_ps = read_correlation_functions(
            analysis_folder / CORRELATION_FUNCTIONS_FOLDER, file_stem)
        if correlation_functions is None or len(correlation_functions) < 2:
            print(f"  {file_stem}: fewer than two runs, nothing to vary")
            continue
        loaded_ensembles[method_label] = (file_stem, correlation_functions, residue_numbers, time_step_ps)
        print(f"  {file_stem}: {len(correlation_functions)} runs, {correlation_functions[0].shape[1]} residues")

    # All runs of BOTH ensembles are cut to one common number of lags (the
    # shortest C(t) of any run), so the integration window is the same for every
    # subset and both ensembles.
    common_lag_count = min(correlation_function.shape[0]
                           for _, correlation_functions, _, _ in loaded_ensembles.values()
                           for correlation_function in correlation_functions)
    print(f"  common lag window: {common_lag_count} lags")

    omega_h, omega_n, dipolar_prefactor, csa_prefactor = field_dependent_constants(spectrometer_mhz)
    angular_frequencies = (0.0, omega_n, omega_h, omega_h - omega_n, omega_h + omega_n)

    draw_rows = []
    for method_label, (file_stem, correlation_functions, residue_numbers, time_step_ps) in loaded_ensembles.items():
        # The spectral densities of each run are computed once; subsets average them.
        spectral_densities_per_run = np.array([
            spectral_densities_of_run(correlation_function[:common_lag_count], time_step_ps,
                                      tau_c_ns * 1e-9, angular_frequencies)
            for correlation_function in correlation_functions])
        check_all_runs_against_main_results(
            relaxation_rates(spectral_densities_per_run.mean(axis=0), dipolar_prefactor, csa_prefactor),
            residue_numbers, analysis_folder / MAIN_RESULTS_FOLDER / f"{file_stem}_relaxation.csv")
        draw_rows.extend(sweep_subset_sizes(spectral_densities_per_run, residue_numbers, experimental_rates,
                                            method_label, dipolar_prefactor, csa_prefactor))

    # Scores are written at full precision (repr), so step 2 recomputes the
    # published statistics exactly.
    protein_output_dir = Path(output_dir) / protein["uniprot_id"]
    protein_output_dir.mkdir(parents=True, exist_ok=True)
    with open(protein_output_dir / ALL_DRAWS_FILE, "w", newline="") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=ALL_DRAWS_COLUMNS)
        writer.writeheader()
        for row in draw_rows:
            writer.writerow(dict(row, pearson_r=repr(float(row["pearson_r"])), rmsd=repr(float(row["rmsd"])),
                                 rmsd_over_sigma=repr(float(row["rmsd_over_sigma"])),
                                 tau_c_ns=tau_c_ns, MHz=spectrometer_mhz))
    print(f"  wrote {protein_output_dir / ALL_DRAWS_FILE}")


def main():
    proteins = read_proteins()
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--proteins", nargs="+", default=[p["uniprot_id"] for p in proteins],
                        help="UniProt IDs (default: all ten NMR proteins)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="folder holding <UniProt>/<BMRB entry>/analysis/ (from 04_nmr_relaxation)")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR,
                        help="convergence.csv is written to <output-dir>/<UniProt>/")
    arguments = parser.parse_args()
    protein_by_id = {protein["uniprot_id"]: protein for protein in proteins}
    for uniprot_id in arguments.proteins:
        analyse_protein(protein_by_id[uniprot_id], arguments.nmr_data_dir, arguments.output_dir)


if __name__ == "__main__":
    main()
