#!/usr/bin/env python3
"""Step 5: compute 15N R1, R2 and het-NOE of every residue from each ensemble's averaged
C(tau): add overall tumbling exp(-t/tau_c), take the spectral density J(omega), and apply
the standard relaxation equations at the protein's spectrometer field.

Input:  <analysis folder>/averaged_ct/ (step 3), <analysis folder>/tau_c_results.json (step 4), field from proteins.csv
Output: <analysis folder>/results/<ensemble>_relaxation.csv (R1, R2, NOE per residue)

Usage: python 04_nmr_relaxation/5_compute_relaxation.py --protein O30195
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

AVERAGED_CORRELATION_FUNCTIONS_FOLDER = "averaged_ct"   # input, from step 3
TAU_C_RESULTS_FILE = "tau_c_results.json"               # input, from step 4
TAU_C_DECIMALS = 2                                      # tau_c is used rounded to 0.01 ns
CALCULATED_RATES_FOLDER = "results"                     # output: <stem>_relaxation.csv

# Physical constants (SI units).
VACUUM_PERMEABILITY = 4 * np.pi * 1e-7      # mu_0
REDUCED_PLANCK_CONSTANT = 1.0546e-34        # hbar, J s
PROTON_GYROMAGNETIC_RATIO = 2.6752e8        # gamma_H, rad s^-1 T^-1
NITROGEN_GYROMAGNETIC_RATIO = -2.7126e7     # gamma_N (negative for 15N)
NH_BOND_LENGTH_M = 1.02e-10                 # r_NH = 1.02 Angstrom
NITROGEN_CSA = -170e-6                      # 15N chemical shift anisotropy, -170 ppm

# Below this R1 (s^-1) the het-NOE, which divides by R1, is not computed.
SMALLEST_R1_FOR_NOE = 1e-10

PROGRESS_EVERY_N_RESIDUES = 20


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


# ---------------------------------------------------------------------------
# Physics
# ---------------------------------------------------------------------------
def field_constants(spectrometer_mhz):
    """Field-dependent constants of the relaxation equations.

    Returns:
        (omega_H, omega_N, dipolar term d^2/4, CSA term c^2/3), with
        d = mu0 hbar gamma_H gamma_N / (4 pi r_NH^3) and c = omega_N * CSA.
    """
    magnetic_field_tesla = spectrometer_mhz * 1e6 * 2 * np.pi / PROTON_GYROMAGNETIC_RATIO
    proton_angular_frequency = PROTON_GYROMAGNETIC_RATIO * magnetic_field_tesla
    nitrogen_angular_frequency = abs(NITROGEN_GYROMAGNETIC_RATIO) * magnetic_field_tesla
    dipolar_constant = (VACUUM_PERMEABILITY * REDUCED_PLANCK_CONSTANT
                        * PROTON_GYROMAGNETIC_RATIO * NITROGEN_GYROMAGNETIC_RATIO) \
        / (4 * np.pi * NH_BOND_LENGTH_M**3)
    csa_constant = nitrogen_angular_frequency * NITROGEN_CSA
    return (proton_angular_frequency, nitrogen_angular_frequency,
            dipolar_constant**2 / 4.0, csa_constant**2 / 3.0)


def add_overall_tumbling(internal_correlation, time_step_ps, tau_c_seconds):
    """C_total(t) = C_internal(t) * exp(-t / tau_c).

    Overall rotation was removed from the trajectories (step 1), so this adds
    back isotropic tumbling with the experimental tau_c.
    """
    lag_times_s = np.arange(internal_correlation.shape[0]) * time_step_ps * 1e-12
    return internal_correlation * np.exp(-lag_times_s / tau_c_seconds)[:, np.newaxis]


def spectral_density(correlation, time_step_ps, angular_frequency):
    """J(omega) = (2/5) * integral_0^T C(t) cos(omega t) dt, by the trapezoidal rule."""
    time_step_s = time_step_ps * 1e-12
    lag_times_s = np.arange(len(correlation)) * time_step_s
    integrand = correlation * np.cos(angular_frequency * lag_times_s)
    return (2.0 / 5.0) * np.trapezoid(integrand, dx=time_step_s)


def relaxation_rates(correlation, time_step_ps, constants):
    """R1, R2 and het-NOE of one residue from its total correlation function.

    With D = d^2/4, C = c^2/3 and J at 0, wN, wH, wH - wN and wH + wN:
        R1  = D [J(wH-wN) + 3 J(wN) + 6 J(wH+wN)] + C J(wN)
        R2  = (D/2) [4 J(0) + J(wH-wN) + 3 J(wN) + 6 J(wH) + 6 J(wH+wN)] + (C/6) [4 J(0) + 3 J(wN)]
        NOE = 1 + D (gamma_H / gamma_N) [6 J(wH+wN) - J(wH-wN)] / R1
    """
    omega_h, omega_n, dipolar, csa = constants
    j_zero = spectral_density(correlation, time_step_ps, 0.0)
    j_nitrogen = spectral_density(correlation, time_step_ps, omega_n)
    j_proton = spectral_density(correlation, time_step_ps, omega_h)
    j_difference = spectral_density(correlation, time_step_ps, omega_h - omega_n)
    j_sum = spectral_density(correlation, time_step_ps, omega_h + omega_n)

    r1 = dipolar * (j_difference + 3*j_nitrogen + 6*j_sum) + csa * j_nitrogen
    r2 = (dipolar/2.0) * (4*j_zero + j_difference + 3*j_nitrogen + 6*j_proton + 6*j_sum) \
        + (csa/6.0) * (4*j_zero + 3*j_nitrogen)
    gyromagnetic_ratio_h_over_n = PROTON_GYROMAGNETIC_RATIO / NITROGEN_GYROMAGNETIC_RATIO
    if abs(r1) > SMALLEST_R1_FOR_NOE:
        het_noe = 1.0 + dipolar * gyromagnetic_ratio_h_over_n * (6*j_sum - j_difference) / r1
    else:
        het_noe = np.nan
    return r1, r2, het_noe


# ---------------------------------------------------------------------------
# One ensemble
# ---------------------------------------------------------------------------
def rates_of_ensemble(averaged_file, tau_c_seconds, constants):
    """(residue numbers, R1, R2, het-NOE) of every residue of one ensemble."""
    stored = np.load(averaged_file)
    internal_correlation = stored["avg_ct"]     # (n_lags, n_residues)
    residue_numbers = stored["resids"]
    time_step_ps = float(stored["dt"])
    print(f"  {int(stored['n_trajs'])} runs averaged; {internal_correlation.shape[1]} residues; "
          f"{internal_correlation.shape[0]} lags of {time_step_ps} ps")

    total_correlation = add_overall_tumbling(internal_correlation, time_step_ps, tau_c_seconds)
    n_residues = internal_correlation.shape[1]
    r1_values, r2_values, noe_values = np.zeros(n_residues), np.zeros(n_residues), np.zeros(n_residues)
    for residue_index in range(n_residues):
        r1, r2, noe = relaxation_rates(total_correlation[:, residue_index], time_step_ps, constants)
        r1_values[residue_index], r2_values[residue_index], noe_values[residue_index] = r1, r2, noe
        if (residue_index + 1) % PROGRESS_EVERY_N_RESIDUES == 0 or residue_index == n_residues - 1:
            print(f"    residue {residue_index + 1}/{n_residues}: R1={r1:.3f}, R2={r2:.3f}, NOE={noe:.3f}")
    return residue_numbers, r1_values, r2_values, noe_values


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--protein", required=True, help="UniProt ID (see proteins.csv)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="folder holding <UniProt>/<BMRB entry>/")
    parser.add_argument("--output-dir", type=Path,
                        help="output folder (default: results/ inside the protein's analysis folder)")
    arguments = parser.parse_args()

    protein = read_protein(arguments.protein)
    analysis_folder = analysis_folder_of(protein, arguments.nmr_data_dir)
    output_dir = arguments.output_dir or analysis_folder / CALCULATED_RATES_FOLDER
    output_dir.mkdir(parents=True, exist_ok=True)

    # The field comes from proteins.csv; tau_c is step 4's estimate, rounded
    # to 0.01 ns as in the published analysis.
    spectrometer_mhz = int(protein["spectrometer_mhz"])
    tau_c_results = json.loads((analysis_folder / TAU_C_RESULTS_FILE).read_text())
    tau_c_ns = round(tau_c_results["tau_c_ns"], TAU_C_DECIMALS)
    constants = field_constants(spectrometer_mhz)
    print(f"{protein['uniprot_id']}: field {spectrometer_mhz} MHz, tau_c = {tau_c_ns} ns")

    averaged_files = sorted((analysis_folder / AVERAGED_CORRELATION_FUNCTIONS_FOLDER).glob("*_avg_ct.npz"))
    if not averaged_files:
        sys.exit(f"No averaged C(t) files in {analysis_folder / AVERAGED_CORRELATION_FUNCTIONS_FOLDER}/. "
                 f"Run 3_average_ct.py first.")
    for averaged_file in averaged_files:
        stem = averaged_file.stem.replace("_avg_ct", "")
        print(f"\nRelaxation rates of {stem}")
        residue_numbers, r1_values, r2_values, noe_values = rates_of_ensemble(
            averaged_file, tau_c_ns * 1e-9, constants)
        output_path = output_dir / f"{stem}_relaxation.csv"
        np.savetxt(output_path, np.column_stack([residue_numbers, r1_values, r2_values, noe_values]),
                   delimiter=",", header="resid,R1,R2,NOE", comments="",
                   fmt=["%d", "%.4f", "%.4f", "%.4f"])
        print(f"  Saved {output_path}")


if __name__ == "__main__":
    main()
