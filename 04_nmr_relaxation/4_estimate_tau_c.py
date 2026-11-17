#!/usr/bin/env python3
"""Step 4: estimate the protein's rotational correlation time tau_c from the experimental
R2/R1 ratio (Kay 1989; rigid residues with het-NOE > 0.65), removing exchange-broadened
residues by iterative Clore trimming; those residues are flagged in
experimental_relaxation_corrected.csv.

Input:  <analysis folder>/experimental_relaxation.csv from step 0 (optionally the BMRB R2.str for deposited Rex)
Output: <analysis folder>/tau_c_results.json and <analysis folder>/experimental_relaxation_corrected.csv

Usage: python 04_nmr_relaxation/4_estimate_tau_c.py --protein O30195 [--rex-file <BMRB folder>/R2.str]
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

EXPERIMENTAL_RATES_FILE = "experimental_relaxation.csv"      # input, from step 0
TAU_C_RESULTS_FILE = "tau_c_results.json"                     # output
EXCHANGE_FLAGS_FILE = "experimental_relaxation_corrected.csv"  # output

# Gyromagnetic ratios (rad s^-1 T^-1), used to get the 15N Larmor frequency.
PROTON_GYROMAGNETIC_RATIO = 2.6752e8
NITROGEN_GYROMAGNETIC_RATIO = -2.7126e7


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


def nitrogen_larmor_frequency_hz(spectrometer_mhz):
    """15N Larmor frequency: B0 = 2 pi nu_H / gamma_H, then nu_N = |gamma_N| B0 / 2 pi."""
    magnetic_field_tesla = spectrometer_mhz * 1e6 * 2 * np.pi / PROTON_GYROMAGNETIC_RATIO
    return abs(NITROGEN_GYROMAGNETIC_RATIO) * magnetic_field_tesla / (2 * np.pi)

# ===========================================================================
# Settings of the trimming
# ===========================================================================
# Residues with a het-NOE above this value count as rigid (structured).
RIGID_RESIDUE_MIN_NOE = 0.65

# Fewest residues needed: the het-NOE filter is only applied if at least this
# many residues pass it, and trimming stops when fewer than this many remain.
MIN_RESIDUES = 5

# A residue is dropped for exchange when its D_i exceeds this many standard
# deviations of D.
EXCHANGE_OUTLIER_SD_FACTOR = 1.5

# Upper limit on the number of trimming rounds.
MAX_TRIMMING_ROUNDS = 20

# tau_c above this value (ns) is unusual for a monomeric protein and is reported.
UNUSUALLY_LONG_TAU_C_NS = 20

# Placeholders BMRB uses for a missing value.
MISSING_VALUE_MARKERS = (".", "?", "")


# ===========================================================================
# Reading the data
# ===========================================================================
def read_experimental_rates(csv_path: Path) -> dict[str, np.ndarray]:
    """Read the experimental table into arrays.

    Returns:
        {"resids", "R1", "R1_err", "R2", "R2_err", "NOE", "NOE_err"}, one entry
        per residue. A blank value becomes NaN and a blank error becomes 0.
        Rows that cannot be read are skipped.
    """
    columns = {name: [] for name in ("resids", "R1", "R1_err", "R2", "R2_err", "NOE", "NOE_err")}
    with open(csv_path) as handle:
        for row in csv.DictReader(handle):
            try:
                residue_number = int(row["resid"])
                r1 = float(row["R1"]) if row["R1"] else np.nan
                r2 = float(row["R2"]) if row["R2"] else np.nan
                noe = float(row["NOE"]) if row["NOE"] else np.nan
                r1_error = float(row["R1_err"]) if row.get("R1_err") else 0
                r2_error = float(row["R2_err"]) if row.get("R2_err") else 0
                noe_error = float(row["NOE_err"]) if row.get("NOE_err") else 0
            except (ValueError, KeyError):
                continue
            columns["resids"].append(residue_number)
            columns["R1"].append(r1)
            columns["R1_err"].append(r1_error)
            columns["R2"].append(r2)
            columns["R2_err"].append(r2_error)
            columns["NOE"].append(noe)
            columns["NOE_err"].append(noe_error)
    return {name: np.array(values) for name, values in columns.items()}


def read_deposited_rex(star_file: Path) -> dict[int, dict[str, float]]:
    """Read deposited exchange terms (Rex) and order parameters from a BMRB file.

    Looks for NMR-STAR loops with Rex or order-parameter columns (the results
    of a model-free analysis deposited with the relaxation data).

    Returns:
        {residue number: {"Rex": ..., "Rex_err": ..., "S2": ..., "tau_e": ...}}
        with only the quantities that are present. Empty if the file does not
        exist or has no such data.
    """
    if not Path(star_file).exists():
        return {}
    star_text = Path(star_file).read_text(errors="replace")

    deposited = {}
    loop_pattern = re.compile(r"loop_\s*\n(.*?)\n\s*stop_", re.DOTALL)
    for match in loop_pattern.finditer(star_text):
        lines = match.group(1).strip().split("\n")

        column_names = []
        first_data_line = 0
        for line_number, line in enumerate(lines):
            stripped = line.strip()
            if stripped.startswith("_"):
                column_names.append(stripped.split(".")[-1] if "." in stripped else stripped)
            elif stripped and not stripped.startswith("#"):
                first_data_line = line_number
                break

        has_rex = any("Rex" in name for name in column_names)
        has_order_parameter = any("Order_param" in name or "S2" in name for name in column_names)
        if not (has_rex or has_order_parameter):
            continue

        values = []
        for line in lines[first_data_line:]:
            stripped = line.strip()
            if not stripped or stripped.startswith("_") or stripped.startswith("#"):
                continue
            values.extend(stripped.split())

        n_columns = len(column_names)
        for start in range(0, len(values), n_columns):
            if start + n_columns > len(values):
                continue
            row = dict(zip(column_names, values[start:start + n_columns]))

            residue_number = None
            for residue_column in ("Seq_ID", "Comp_index_ID", "Auth_seq_ID"):
                if residue_column in row:
                    try:
                        residue_number = int(row[residue_column])
                        break
                    except ValueError:
                        continue
            if residue_number is None:
                continue

            record = {}
            # Each quantity may be stored under several column names; a later
            # name overwrites an earlier one, as in the original script.
            for quantity, candidate_columns in (
                    ("Rex", ("Rex_val", "Rex")),
                    ("Rex_err", ("Rex_err", "Rex_val_err")),
                    ("S2", ("S2_val", "S2", "Order_param_val")),
                    ("tau_e", ("Tau_e_val", "Tau_e", "Tau_s_val"))):
                for column in candidate_columns:
                    if column in row and row[column] not in MISSING_VALUE_MARKERS:
                        try:
                            record[quantity] = float(row[column])
                        except ValueError:
                            pass
            if record:
                deposited[residue_number] = record
    return deposited


# ===========================================================================
# tau_c from R2/R1
# ===========================================================================
def kay_tau_c(r1: np.ndarray, r2: np.ndarray, nitrogen_frequency_hz: float):
    """tau_c from the R2/R1 ratio of each residue (Kay, Torchia & Bax 1989).

    tau_c_i = sqrt(6 * R2_i/R1_i - 7) / (4 * pi * nu_N)

    Residues with 6 R2/R1 - 7 <= 0 (no real solution) are NaN.

    Args:
        r1, r2: Rates of the selected residues, in s^-1.
        nitrogen_frequency_hz: 15N Larmor frequency nu_N, in Hz.

    Returns:
        (median tau_c in seconds or None if no residue is usable,
         tau_c of every residue in seconds).
    """
    rate_ratio = r2 / r1
    has_solution = (6 * rate_ratio - 7) > 0
    if np.sum(has_solution) == 0:
        return None, np.array([])

    tau_c_per_residue = np.full_like(rate_ratio, np.nan)
    tau_c_per_residue[has_solution] = \
        (1.0 / (4 * np.pi * nitrogen_frequency_hz)) * np.sqrt(6 * rate_ratio[has_solution] - 7)
    return np.nanmedian(tau_c_per_residue), tau_c_per_residue


def trim_exchange_broadened_residues(residue_numbers, r1, r2, noe, nitrogen_frequency_hz,
                                     verbose=True):
    """Estimate tau_c while iteratively removing exchange-broadened residues.

    Clore et al. (1990): residue i is dropped when
        D_i = (<T2> - T2_i)/<T2> - (<T1> - T1_i)/<T1>  >  1.5 * SD(D),
    i.e. when its T2 is anomalously short relative to its T1, the signature of
    chemical exchange.

    Args:
        residue_numbers, r1, r2, noe: Arrays of the experimental table.
        nitrogen_frequency_hz: 15N Larmor frequency, in Hz.
        verbose: Print every round.

    Returns:
        (tau_c in seconds,
         boolean array: residues used for the final estimate,
         list of residues dropped for exchange,
         list with one dict per round: iteration, n_residues, n_outliers,
         tau_c_ns, sd).
    """
    # Start from residues with valid, positive R1 and R2 and a valid het-NOE,
    # restricted to rigid residues if enough of them exist.
    usable = (np.isfinite(r1) & np.isfinite(r2) &
              np.isfinite(noe) & (r1 > 0) & (r2 > 0))
    rigid = noe > RIGID_RESIDUE_MIN_NOE
    if np.sum(usable & rigid) >= MIN_RESIDUES:
        usable = usable & rigid

    included = usable.copy()
    rounds_log = []
    if verbose:
        print("\nStarting Clore/Pawley iterative trimming")
        print(f"  Initial residues: {np.sum(usable)} (after NOE > {RIGID_RESIDUE_MIN_NOE} filter)")

    for round_number in range(MAX_TRIMMING_ROUNDS):
        current = included
        if np.sum(current) < MIN_RESIDUES:
            if verbose:
                print(f"  Round {round_number}: too few residues ({np.sum(current)}), stopping")
            break

        # The criterion is written in relaxation times, T = 1/R.
        t1 = 1.0 / r1[current]
        t2 = 1.0 / r2[current]
        mean_t1 = np.mean(t1)
        mean_t2 = np.mean(t2)
        relative_t2_shortening = (mean_t2 - t2) / mean_t2
        relative_t1_shortening = (mean_t1 - t1) / mean_t1
        deviation = relative_t2_shortening - relative_t1_shortening

        deviation_sd = np.std(deviation)
        is_outlier = deviation > EXCHANGE_OUTLIER_SD_FACTOR * deviation_sd
        n_outliers = np.sum(is_outlier)

        tau_c, _ = kay_tau_c(r1[current], r2[current], nitrogen_frequency_hz)
        rounds_log.append({
            "iteration": round_number,
            "n_residues": int(np.sum(current)),
            "n_outliers": int(n_outliers),
            "tau_c_ns": tau_c * 1e9 if tau_c else None,
            "sd": float(deviation_sd),
        })
        if verbose:
            tau_c_text = f"{tau_c*1e9:.2f} ns" if tau_c else "N/A"
            print(f"  Round {round_number}: {np.sum(current)} residues, tau_c = {tau_c_text}, "
                  f"{n_outliers} outliers (SD={deviation_sd:.4f})")

        if n_outliers == 0:
            if verbose:
                print(f"  Converged after {round_number + 1} rounds")
            break

        # Remove this round's outliers. is_outlier indexes the currently
        # included residues, so map it back to positions in the full table.
        positions_in_table = np.where(included)[0]
        for index_among_included, outlier in enumerate(is_outlier):
            if outlier:
                included[positions_in_table[index_among_included]] = False

    tau_c, _ = kay_tau_c(r1[included], r2[included], nitrogen_frequency_hz)
    excluded_residues = residue_numbers[usable & ~included].tolist()

    if verbose:
        print(f"\n  Final tau_c = {tau_c*1e9:.2f} ns")
        print(f"  Used {np.sum(included)} residues")
        print(f"  Excluded {len(excluded_residues)} residues for exchange: {excluded_residues}")
    return tau_c, included, excluded_residues, rounds_log


def subtract_deposited_rex(experimental: dict[str, np.ndarray],
                           deposited: dict[int, dict[str, float]]) -> dict[str, np.ndarray]:
    """Return a copy of the experimental arrays with R2 replaced by R2 - Rex.

    Only residues with a finite R2 and a positive deposited Rex are changed.
    """
    corrected = experimental.copy()
    corrected_r2 = experimental["R2"].copy()
    n_corrected = 0
    for index, residue_number in enumerate(experimental["resids"]):
        if residue_number in deposited and "Rex" in deposited[residue_number]:
            rex = deposited[residue_number]["Rex"]
            if np.isfinite(corrected_r2[index]) and rex > 0:
                corrected_r2[index] -= rex
                n_corrected += 1
    corrected["R2"] = corrected_r2
    print(f"  Subtracted Rex from {n_corrected} residues")
    return corrected


# ===========================================================================
# Writing the results
# ===========================================================================
def write_tau_c_results(output_path: Path, spectrometer_mhz: float, tau_c, tau_c_rex_corrected,
                        excluded_residues, included, n_residues_total, rounds_log, deposited):
    """Write tau_c_results.json (tau_c in ns rounded to 0.001 ns, Rex to 0.0001)."""
    results = {
        "spec_freq_mhz": spectrometer_mhz,
        "tau_c_ns": round(tau_c * 1e9, 3),
        "tau_c_rex_corrected_ns": (round(tau_c_rex_corrected * 1e9, 3)
                                   if tau_c_rex_corrected else None),
        "exchange_excluded_resids": excluded_residues,
        "n_residues_used": int(np.sum(included)),
        "n_residues_total": int(n_residues_total),
        "iterations": rounds_log,
    }
    if deposited:
        results["deposited_rex"] = {
            int(residue): {quantity: round(value, 4) for quantity, value in record.items()}
            for residue, record in deposited.items()
        }
    with open(output_path, "w") as handle:
        json.dump(results, handle, indent=2)
    print(f"\n  Saved: {output_path}")


def write_corrected_table(output_path: Path, experimental, deposited, excluded_residues):
    """Write the experimental table plus R2_corrected, Rex and exchange_flag.

    exchange_flag is "excluded" for residues dropped by the trimming. Kept
    exactly as in the original script: a missing value and an error of exactly
    0 are both written as an empty field.
    """
    with open(output_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["resid", "R1", "R1_err", "R2", "R2_err",
                         "R2_corrected", "NOE", "NOE_err", "Rex", "exchange_flag"])
        for index, residue_number in enumerate(experimental["resids"]):
            corrected_r2, rex = "", ""
            exchange_flag = "excluded" if residue_number in excluded_residues else ""
            if residue_number in deposited and "Rex" in deposited[residue_number]:
                rex = deposited[residue_number]["Rex"]
                if np.isfinite(experimental["R2"][index]):
                    corrected_r2 = experimental["R2"][index] - deposited[residue_number]["Rex"]

            def value_or_blank(name):
                value = experimental[name][index]
                return value if np.isfinite(value) else ""

            def error_or_blank(name):
                error = experimental[name][index]
                return error if error else ""

            writer.writerow([residue_number,
                             value_or_blank("R1"), error_or_blank("R1_err"),
                             value_or_blank("R2"), error_or_blank("R2_err"),
                             corrected_r2,
                             value_or_blank("NOE"), error_or_blank("NOE_err"),
                             rex, exchange_flag])
    print(f"  Saved: {output_path}")


# ===========================================================================
# Main
# ===========================================================================
def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Estimate tau_c from experimental R2/R1 and flag exchange-broadened residues.")
    parser.add_argument("--protein", required=True,
                        help="UniProt ID of one of the ten NMR proteins (see proteins.csv)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="NMR data folder holding <UniProt>/<BMRB entry>/ (default: %(default)s)")
    parser.add_argument("--experimental-csv", type=Path,
                        help="experimental table (default: experimental_relaxation.csv in the "
                             "protein's analysis folder)")
    parser.add_argument("--rex-file", type=Path,
                        help="BMRB NMR-STAR file with deposited Rex values (optional)")
    parser.add_argument("--output-dir", type=Path,
                        help="folder for the outputs (default: the protein's analysis folder)")
    return parser.parse_args()


def main():
    arguments = parse_arguments()
    protein = read_protein(arguments.protein)
    analysis_folder = analysis_folder_of(protein, arguments.nmr_data_dir)
    experimental_csv = arguments.experimental_csv or analysis_folder / EXPERIMENTAL_RATES_FILE
    output_dir = arguments.output_dir or analysis_folder
    output_dir.mkdir(parents=True, exist_ok=True)

    # tau_c scales as 1/nu_N, so the field must be the one of the experiment
    # (600 vs 800 MHz would be a 1.33x error); it comes from the protein table.
    spectrometer_mhz = float(protein["spectrometer_mhz"])
    nitrogen_frequency_hz = nitrogen_larmor_frequency_hz(spectrometer_mhz)

    print(f"Loading {experimental_csv}...")
    experimental = read_experimental_rates(experimental_csv)
    print(f"  {len(experimental['resids'])} residues")
    for observable in ("R1", "R2", "NOE"):
        print(f"  {observable}: {np.sum(np.isfinite(experimental[observable]))} valid")

    deposited = {}
    if arguments.rex_file and arguments.rex_file.exists():
        print(f"\nReading deposited Rex from {arguments.rex_file}...")
        deposited = read_deposited_rex(arguments.rex_file)
        rex_values = [record["Rex"] for record in deposited.values() if "Rex" in record]
        print(f"  Found Rex for {len(rex_values)} residues and "
              f"S2 for {sum(1 for record in deposited.values() if 'S2' in record)} residues")
        if rex_values:
            print(f"  Rex range: {min(rex_values):.2f} - {max(rex_values):.2f} s^-1")

    print(f"\n{'=' * 60}\nClore/Pawley iterative trimming for tau_c\n{'=' * 60}")
    tau_c, included, excluded_residues, rounds_log = trim_exchange_broadened_residues(
        experimental["resids"], experimental["R1"], experimental["R2"], experimental["NOE"],
        nitrogen_frequency_hz)

    # Informational only: tau_c again, from R2 with the deposited Rex removed.
    tau_c_rex_corrected = None
    if deposited:
        print(f"\n{'=' * 60}\nWith Rex-corrected R2\n{'=' * 60}")
        rex_corrected = subtract_deposited_rex(experimental, deposited)
        tau_c_rex_corrected, _, _, _ = trim_exchange_broadened_residues(
            rex_corrected["resids"], rex_corrected["R1"], rex_corrected["R2"],
            rex_corrected["NOE"], nitrogen_frequency_hz)

    print(f"\n{'=' * 60}\nRESULTS\n{'=' * 60}")
    print(f"  Spectrometer: {spectrometer_mhz} MHz")
    print(f"  tau_c (Clore trimming): {tau_c*1e9:.2f} ns")
    if tau_c_rex_corrected:
        print(f"  tau_c (Rex-corrected):  {tau_c_rex_corrected*1e9:.2f} ns")
    print(f"  Exchange-affected residues ({len(excluded_residues)}): {excluded_residues}")
    if tau_c * 1e9 > UNUSUALLY_LONG_TAU_C_NS:
        print(f"\n  WARNING: tau_c > {UNUSUALLY_LONG_TAU_C_NS} ns is unusual. "
              f"Check: oligomerization? low temperature? membrane?")

    write_tau_c_results(output_dir / TAU_C_RESULTS_FILE, spectrometer_mhz, tau_c,
                        tau_c_rex_corrected, excluded_residues, included,
                        len(experimental["resids"]), rounds_log, deposited)
    write_corrected_table(output_dir / EXCHANGE_FLAGS_FILE, experimental, deposited,
                          excluded_residues)
    print(f"\n  tau_c = {tau_c*1e9:.2f} ns. 5_compute_relaxation.py reads it from "
          f"{TAU_C_RESULTS_FILE} (rounded to 0.01 ns).")


if __name__ == "__main__":
    main()
