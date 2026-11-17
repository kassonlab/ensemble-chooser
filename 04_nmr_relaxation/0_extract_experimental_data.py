#!/usr/bin/env python3
"""Step 0: extract one protein's experimental 15N R1, R2 and het-NOE from its BMRB
files ({R1,R2,NOE}.str) into experimental_relaxation.csv.

Input:  data/nmr/<UniProt>/<BMRB entry>/{R1,R2,NOE}.str
Output: data/nmr/<UniProt>/<BMRB entry>/analysis/experimental_relaxation.csv

Usage: python 04_nmr_relaxation/0_extract_experimental_data.py --protein O30195
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

EXPERIMENTAL_RATES_FILE = "experimental_relaxation.csv"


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

# ===========================================================================
# Settings
# ===========================================================================
# Preferred spectrometer field (1H frequency, MHz) and how close a data loop
# must be to it to count as a match.
TARGET_FIELD_MHZ = 600.0
FIELD_TOLERANCE_MHZ = 10.0

# BMRB entries whose declared T1/T2 units are wrong. Key: BMRB entry ID;
# value: {data type: true unit}. Add an entry only after checking the raw
# values by hand (a folded protein has T1 of about 0.5-2 s at 600-900 MHz).
KNOWN_UNIT_OVERRIDES = {
    # Q14524: declares "ms", but the values are in seconds (T1 = 0.645, 1.362, ...).
    "30834": {"T1": "s", "T2": "s"},
}

# Plausible range of the MEDIAN rate after conversion, in s^-1. Deliberately
# wide: it exists to catch 1000x unit errors, not to judge the data.
PLAUSIBLE_MEDIAN_RATE_RANGE = {"R1": (0.1, 10.0), "R2": (0.5, 200.0)}

# A 15N T1 or T2 given in seconds is always below this value, and given in
# milliseconds always above it (T1 is about 0.2-3 s, T2 about 0.005-2 s).
MAX_TIME_CONSTANT_IN_SECONDS = 5.0

# The 15N het-NOE lies between about -3.9 and +0.9; a margin is allowed for errors.
HET_NOE_PLAUSIBLE_RANGE = (-4.5, 1.5)

# How the stored values are expressed. These codes are used internally.
TIME_IN_SECONDS = "T_s"
TIME_IN_MILLISECONDS = "T_ms"
RATE_PER_SECOND = "R"

# Unit names accepted on the command line, and their internal code.
UNIT_CODE_BY_NAME = {"s": TIME_IN_SECONDS, "ms": TIME_IN_MILLISECONDS,
                     "s-1": RATE_PER_SECOND, "1/s": RATE_PER_SECOND}

# Fragments of the NMR-STAR tag names that identify each kind of data loop.
LOOP_TAG_FRAGMENTS = {
    "T1": ["T1", "R1"],
    "T2": ["T2", "R2"],
    "NOE": ["Heteronucl_NOE", "Het_NOE", "heteronuclear_NOE", "NOE"],
}

# Column names that may hold the residue number, the value and its error, in
# order of preference (they differ between NMR-STAR versions).
RESIDUE_NUMBER_TAGS = ["Seq_ID", "Seq_ID_1", "SeqID", "Comp_index_ID",
                       "Comp_index_ID_1", "CompindexID",
                       "Auth_seq_ID", "Auth_seq_ID_1", "AuthseqID"]
VALUE_TAGS = ["Val", "T1_val", "T2_val", "R1_val", "R2_val",
              "T1val", "T2val", "R1val", "R2val"]
ERROR_TAGS = ["Val_err", "Valerr",
              "T1_val_err", "T2_val_err", "R1_val_err", "R2_val_err",
              "T1valerr", "T2valerr"]

# Placeholders BMRB uses for a missing value.
MISSING_VALUE_MARKERS = (".", "?", "")


# ===========================================================================
# Reading NMR-STAR files
# ===========================================================================
def find_entry_id(star_text: str) -> str | None:
    """Return the BMRB entry ID (_Entry.ID) of a file, or None."""
    match = re.search(r"^\s*_Entry\.ID\s+(\S+)", star_text, re.MULTILINE)
    return match.group(1) if match else None


def find_field_before(star_text: str, position: int) -> float | None:
    """Find the spectrometer field that applies to a data loop.

    NMR-STAR records the field in the header of the save frame that contains
    the loop, so the text before the loop is searched and the last (closest)
    match is used.

    Returns:
        The 1H frequency in MHz, or None if none is recorded.
    """
    preceding_text = star_text[:position]
    field_patterns = [
        re.compile(r"Spectrometer_frequency_1H\s+([\d.]+)", re.IGNORECASE),
        re.compile(r"spectrometer_frequency\s+([\d.]+)", re.IGNORECASE),
        re.compile(r"\.Spectrometer_freq\s+([\d.]+)", re.IGNORECASE),
    ]
    for pattern in field_patterns:
        matches = list(pattern.finditer(preceding_text))
        if matches:
            try:
                return float(matches[-1].group(1))
            except ValueError:
                continue
    return None


def read_star_loops(star_text: str, tag_fragment: str) -> list[dict]:
    """Read every loop_ block whose tag names contain a given fragment.

    An NMR-STAR loop is a list of tag names (lines starting with "_")
    followed by whitespace-separated values, ended by "stop_". Values are
    grouped into rows of as many values as there are tags. Only the last part
    of each tag name (after the final ".") is kept as the column name.

    Args:
        star_text: The whole file as text.
        tag_fragment: Keep a loop only if one of its column names contains
            this text (for example "T1", which matches "T1_list_ID").

    Returns:
        One dict per matching loop: {"tags": column names, "rows": list of
        {column name: value text}, "field_mhz": spectrometer field or None}.
    """
    loops = []
    loop_pattern = re.compile(r"loop_\s*\n(.*?)\n\s*stop_", re.DOTALL)

    for match in loop_pattern.finditer(star_text):
        lines = match.group(1).strip().split("\n")

        # The tag lines come first; the first non-tag, non-comment line starts
        # the data.
        column_names = []
        first_data_line = 0
        for line_number, line in enumerate(lines):
            stripped = line.strip()
            if stripped.startswith("_"):
                column_names.append(stripped.split(".")[-1] if "." in stripped else stripped)
            elif stripped and not stripped.startswith("#"):
                first_data_line = line_number
                break

        if not any(tag_fragment in name for name in column_names):
            continue

        # Collect all values, then cut them into rows.
        values = []
        for line in lines[first_data_line:]:
            stripped = line.strip()
            if not stripped or stripped.startswith("_") or stripped.startswith("#"):
                continue
            values.extend(stripped.split())

        n_columns = len(column_names)
        rows = []
        for start in range(0, len(values), n_columns):
            if start + n_columns <= len(values):
                rows.append(dict(zip(column_names, values[start:start + n_columns])))

        if rows:
            loops.append({"tags": column_names, "rows": rows,
                          "field_mhz": find_field_before(star_text, match.start())})

    return loops


def find_relaxation_loops(star_text: str, data_type: str) -> list[dict]:
    """Find the data loops of one relaxation data type.

    Prefers loops recorded at TARGET_FIELD_MHZ; if there are none, returns
    every loop found (the caller then uses the first one that has data).

    Args:
        star_text: The whole file as text.
        data_type: "T1", "T2" or "NOE".
    """
    if data_type not in LOOP_TAG_FRAGMENTS:
        raise ValueError(f"Unknown data type: {data_type}")

    all_loops = []
    for tag_fragment in LOOP_TAG_FRAGMENTS[data_type]:
        all_loops.extend(read_star_loops(star_text, tag_fragment))
    if not all_loops:
        return []

    fields_found = [loop.get("field_mhz") for loop in all_loops if loop.get("field_mhz")]
    if fields_found:
        distinct_fields = sorted(set(fields_found))
        print(f"    Fields found for {data_type}: "
              f"{', '.join(f'{field:.1f} MHz' for field in distinct_fields)}")

    if TARGET_FIELD_MHZ is not None and fields_found:
        loops_at_target = [loop for loop in all_loops
                           if loop.get("field_mhz") is not None
                           and abs(loop["field_mhz"] - TARGET_FIELD_MHZ) < FIELD_TOLERANCE_MHZ]
        if loops_at_target:
            print(f"    Selected {TARGET_FIELD_MHZ:.0f} MHz data")
            return loops_at_target
        print(f"    No data at {TARGET_FIELD_MHZ:.0f} MHz; "
              f"using the first available ({distinct_fields[0]:.0f} MHz)")

    return all_loops


def detect_data_types(star_text: str) -> list[str]:
    """List the relaxation data types ("T1", "T2", "NOE") a file mentions."""
    lower_text = star_text.lower()
    detected = []
    if "heteronucl_t1" in lower_text or "heteronucl_r1" in lower_text or "_t1." in lower_text:
        detected.append("T1")
    if "heteronucl_t2" in lower_text or "heteronucl_r2" in lower_text or "_t2." in lower_text:
        detected.append("T2")
    if "heteronucl_noe" in lower_text or "heteronuclear_noe" in lower_text or "_noe." in lower_text:
        detected.append("NOE")
    return detected


def first_present(candidates: list[str], row: dict) -> str | None:
    """Return the first column name from candidates that the row has, or None."""
    for name in candidates:
        if name in row:
            return name
    return None


def read_relaxation_values(rows: list[dict], data_type: str) -> list[tuple[int, float, float]]:
    """Turn the rows of one data loop into (residue number, value, error).

    Rows with a missing value are skipped; a missing error becomes 0. If a
    residue appears twice, the first row is kept.
    """
    if not rows:
        return []

    first_row = rows[0]
    residue_column = first_present(RESIDUE_NUMBER_TAGS, first_row)
    value_column = first_present(VALUE_TAGS, first_row)
    error_column = first_present(ERROR_TAGS, first_row)
    if residue_column is None or value_column is None:
        print(f"  Warning: no residue or value column found for {data_type}")
        print(f"  Available columns: {list(first_row.keys())}")
        return []

    values = []
    seen_residues = set()
    for row in rows:
        try:
            residue_number = int(row[residue_column])
            if residue_number in seen_residues:
                print(f"  WARNING: duplicate {data_type} row for residue "
                      f"{residue_number}; keeping the first")
                continue
            value_text = row[value_column]
            if value_text in MISSING_VALUE_MARKERS:
                continue
            value = float(value_text)

            error = 0.0
            if error_column and row.get(error_column) not in (*MISSING_VALUE_MARKERS, None):
                error = float(row[error_column])

            values.append((residue_number, value, error))
            seen_residues.add(residue_number)
        except (ValueError, KeyError):
            continue
    return values


# ===========================================================================
# Units
# ===========================================================================
def declared_time_unit(star_text: str, data_type: str) -> str | None:
    """Return the unit code declared for T1 or T2 data, or None if not found."""
    if data_type not in ("T1", "T2"):
        return None
    match = re.search(rf"{data_type}.*val.*units?\s+(\S+)", star_text, re.IGNORECASE)
    if not match:
        return None
    unit = match.group(1).strip()
    print(f"  Found {data_type} units: {unit}")
    if "s-1" in unit or "1/s" in unit:
        return RATE_PER_SECOND
    if unit == "ms":
        return TIME_IN_MILLISECONDS
    if unit == "s":
        return TIME_IN_SECONDS
    return None


def choose_time_unit(declared_unit: str | None, data_type: str, entry_id: str | None,
                     command_line_units: dict) -> str | None:
    """Decide the unit code of T1 or T2 data.

    Priority: command-line flag, then KNOWN_UNIT_OVERRIDES[entry ID], then the
    unit declared in the file.
    """
    if command_line_units.get(data_type):
        unit_code = UNIT_CODE_BY_NAME[command_line_units[data_type]]
        print(f"  ** {data_type} units set on the command line: "
              f"{command_line_units[data_type]} (declared: {declared_unit})")
        return unit_code
    known_unit = KNOWN_UNIT_OVERRIDES.get(entry_id or "", {}).get(data_type)
    if known_unit:
        unit_code = UNIT_CODE_BY_NAME[known_unit]
        print(f"  ** {data_type} units corrected for BMRB {entry_id} "
              f"(KNOWN_UNIT_OVERRIDES): true unit '{known_unit}' (declared: {declared_unit})")
        return unit_code
    return declared_unit


def median_value(values: list[float]) -> float:
    """Median of a list of numbers (the mean of the two middle ones if even)."""
    values = sorted(values)
    n_values = len(values)
    if n_values % 2:
        return values[n_values // 2]
    return 0.5 * (values[n_values // 2 - 1] + values[n_values // 2])


def convert_to_rates(values: list[tuple[int, float, float]], unit_code: str | None,
                     data_type: str, unit_from_command_line: bool = False
                     ) -> list[tuple[int, float, float]]:
    """Convert (residue, T, error) to (residue, R, error) with R in s^-1.

    R = 1/T (with T in seconds) and sigma_R = sigma_T / T^2. Values that are
    already rates are returned unchanged.

    Unless the unit came from the command line, a declared time unit is
    checked against the magnitude of the values (see
    MAX_TIME_CONSTANT_IN_SECONDS); if they disagree, the magnitude wins.

    Args:
        values: (residue number, value, error) tuples.
        unit_code: TIME_IN_SECONDS, TIME_IN_MILLISECONDS, RATE_PER_SECOND or None.
        data_type: "T1" or "T2" (used in messages and to name the rate).
        unit_from_command_line: True if the unit was given on the command line.
    """
    if not values:
        return values

    positive_values = [(residue, value, error) for residue, value, error in values if value > 0]
    if len(positive_values) < len(values):
        print(f"  WARNING: dropped {len(values) - len(positive_values)} {data_type} rows "
              f"with value <= 0")
    values = positive_values
    median_of_values = median_value([value for _, value, _ in values])

    if unit_code is None:
        sys.exit(f"  ERROR: {data_type} units could not be read from the file "
                 f"(median value {median_of_values:.4g}). Re-run with "
                 f"--{data_type.lower()}-units s|ms|s-1 after checking the raw values.")

    if unit_code in (TIME_IN_SECONDS, TIME_IN_MILLISECONDS) and not unit_from_command_line:
        unit_from_magnitude = (TIME_IN_SECONDS if median_of_values < MAX_TIME_CONSTANT_IN_SECONDS
                               else TIME_IN_MILLISECONDS)
        if unit_from_magnitude != unit_code:
            print(f"  !!! {data_type}: declared unit "
                  f"{'s' if unit_code == TIME_IN_SECONDS else 'ms'} contradicts the values "
                  f"(median {median_of_values:.4g}); using "
                  f"{'s' if unit_from_magnitude == TIME_IN_SECONDS else 'ms'} instead.")
            unit_code = unit_from_magnitude

    if unit_code == RATE_PER_SECOND:
        print(f"  {data_type}: values are already rates (s^-1), no conversion")
        return values

    # R [s^-1] = conversion_factor / T: the factor is 1000 when T is in
    # milliseconds (1000 ms per s) and 1 when T is in seconds.
    conversion_factor = 1000.0 if unit_code == TIME_IN_MILLISECONDS else 1.0
    print(f"  Converting {data_type} ({'ms' if conversion_factor == 1000 else 's'}) "
          f"to R{data_type[1]} (1/s): R = {conversion_factor:g}/T")
    return [(residue, conversion_factor / value, conversion_factor * error / value ** 2)
            for residue, value, error in values]


# ===========================================================================
# Sanity checks (warnings only)
# ===========================================================================
def warn_if_het_noe_out_of_range(values: list[tuple[int, float, float]]) -> None:
    """Warn if het-NOE values fall outside the physically possible range."""
    if not values:
        return
    noe_values = [value for _, value, _ in values]
    lowest_allowed, highest_allowed = HET_NOE_PLAUSIBLE_RANGE
    out_of_range = [value for value in noe_values if not lowest_allowed <= value <= highest_allowed]
    if out_of_range:
        print(f"\n  !!! WARNING: {len(out_of_range)} NOE values outside "
              f"[{lowest_allowed}, {highest_allowed}] (min {min(noe_values):.3g}, "
              f"max {max(noe_values):.3g}). Values of about 10-100 suggest percent; "
              f"check whether the entry stores I_sat/I_ref or another quantity.")


def warn_if_median_rate_implausible(values: list[tuple[int, float, float]], rate_name: str) -> None:
    """Warn loudly if the median rate lies outside PLAUSIBLE_MEDIAN_RATE_RANGE."""
    if not values:
        return
    sorted_rates = sorted(value for _, value, _ in values)
    median_rate = sorted_rates[len(sorted_rates) // 2]
    lowest_plausible, highest_plausible = PLAUSIBLE_MEDIAN_RATE_RANGE[rate_name]
    if not lowest_plausible <= median_rate <= highest_plausible:
        flag = "--t1-units" if rate_name == "R1" else "--t2-units"
        print(f"\n  !!! WARNING: median {rate_name} = {median_rate:.4g} s^-1 is outside "
              f"[{lowest_plausible}, {highest_plausible}]. This usually means the declared "
              f"T units are wrong (1000x error).\n      Check the raw values and re-run "
              f"with {flag}, or add the entry to KNOWN_UNIT_OVERRIDES.")


# ===========================================================================
# Main workflow
# ===========================================================================
def extract_from_files(star_files: list[Path], command_line_units: dict):
    """Read T1, T2 and het-NOE from one or more NMR-STAR files.

    Each data type is taken from the first file (in the given order) that
    contains it.

    Returns:
        (T1 values, T1 unit code, T2 values, T2 unit code, NOE values),
        values as (residue number, value, error) tuples.
    """
    t1_values, t2_values, noe_values = [], [], []
    t1_unit, t2_unit = None, None

    for star_file in star_files:
        print(f"\nReading {star_file}...")
        star_text = star_file.read_text(errors="replace")
        entry_id = find_entry_id(star_text)
        if entry_id:
            print(f"  BMRB entry: {entry_id}")

        detected_types = detect_data_types(star_text)
        if detected_types:
            print(f"  Detected data types: {', '.join(detected_types)}")
        else:
            print("  Could not detect the data type, trying all...")
            detected_types = ["T1", "T2", "NOE"]

        if "T1" in detected_types and not t1_values:
            print("  Looking for T1/R1 data...")
            t1_loops = find_relaxation_loops(star_text, "T1")
            t1_unit = choose_time_unit(declared_time_unit(star_text, "T1"), "T1",
                                       entry_id, command_line_units)
            for loop in t1_loops:
                t1_values = read_relaxation_values(loop["rows"], "T1")
                if t1_values:
                    print(f"    Found {len(t1_values)} T1/R1 values in {star_file.name}")
                    break

        if "T2" in detected_types and not t2_values:
            print("  Looking for T2/R2 data...")
            t2_loops = find_relaxation_loops(star_text, "T2")
            t2_unit = choose_time_unit(declared_time_unit(star_text, "T2"), "T2",
                                       entry_id, command_line_units)
            for loop in t2_loops:
                t2_values = read_relaxation_values(loop["rows"], "T2")
                if t2_values:
                    print(f"    Found {len(t2_values)} T2/R2 values in {star_file.name}")
                    break

        if "NOE" in detected_types and not noe_values:
            print("  Looking for heteronuclear NOE data...")
            for loop in find_relaxation_loops(star_text, "NOE"):
                noe_values = read_relaxation_values(loop["rows"], "NOE")
                if noe_values:
                    print(f"    Found {len(noe_values)} NOE values in {star_file.name}")
                    break

    return t1_values, t1_unit, t2_values, t2_unit, noe_values


def write_relaxation_table(output_path: Path, r1_values, r2_values, noe_values) -> int:
    """Write one row per residue: resid, R1, R1_err, R2, R2_err, NOE, NOE_err.

    Every residue that has at least one value is listed, in increasing order;
    missing values are left blank.

    Returns:
        The number of residues written.
    """
    all_residues = sorted({residue for values in (r1_values, r2_values, noe_values)
                           for residue, _, _ in values})
    r1_by_residue = {residue: (value, error) for residue, value, error in r1_values}
    r2_by_residue = {residue: (value, error) for residue, value, error in r2_values}
    noe_by_residue = {residue: (value, error) for residue, value, error in noe_values}

    with open(output_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["resid", "R1", "R1_err", "R2", "R2_err", "NOE", "NOE_err"])
        for residue in all_residues:
            r1, r1_error = r1_by_residue.get(residue, ("", ""))
            r2, r2_error = r2_by_residue.get(residue, ("", ""))
            noe, noe_error = noe_by_residue.get(residue, ("", ""))
            writer.writerow([residue, r1, r1_error, r2, r2_error, noe, noe_error])
    return len(all_residues)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Extract experimental R1, R2 and het-NOE from BMRB NMR-STAR files.")
    parser.add_argument("--protein", required=True,
                        help="UniProt ID of one of the ten NMR proteins (see proteins.csv)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="NMR data folder holding <UniProt>/<BMRB entry>/ "
                             "(default: %(default)s)")
    parser.add_argument("--str-files", type=Path, nargs="+",
                        help="NMR-STAR files to read, in order of preference "
                             "(default: R1.str, R2.str and NOE.str in the protein's BMRB folder)")
    parser.add_argument("--output-dir", type=Path,
                        help="folder for experimental_relaxation.csv "
                             "(default: the protein's analysis folder)")
    parser.add_argument("--t1-units", choices=sorted(UNIT_CODE_BY_NAME),
                        help="force the unit of the T1 data (overrides the file)")
    parser.add_argument("--t2-units", choices=sorted(UNIT_CODE_BY_NAME),
                        help="force the unit of the T2 data (overrides the file)")
    return parser.parse_args()


def main():
    arguments = parse_arguments()
    protein = read_protein(arguments.protein)
    analysis_folder = analysis_folder_of(protein, arguments.nmr_data_dir)
    bmrb_folder = analysis_folder.parent

    star_files = arguments.str_files or [bmrb_folder / name
                                         for name in ("R1.str", "R2.str", "NOE.str")]
    for star_file in star_files:
        if not star_file.exists():
            sys.exit(f"Error: {star_file} not found")

    command_line_units = {"T1": arguments.t1_units, "T2": arguments.t2_units}
    t1_values, t1_unit, t2_values, t2_unit, noe_values = extract_from_files(
        star_files, command_line_units)

    print(f"\n{'=' * 40}\nParsed data:")
    print(f"  R1/T1: {len(t1_values)} values" if t1_values else "  R1/T1: NOT FOUND")
    print(f"  R2/T2: {len(t2_values)} values" if t2_values else "  R2/T2: NOT FOUND")
    print(f"  NOE:   {len(noe_values)} values" if noe_values else "  NOE:   NOT FOUND")
    print("=" * 40)

    print()
    r1_values = convert_to_rates(t1_values, t1_unit, "T1",
                                 unit_from_command_line=arguments.t1_units is not None)
    r2_values = convert_to_rates(t2_values, t2_unit, "T2",
                                 unit_from_command_line=arguments.t2_units is not None)

    warn_if_median_rate_implausible(r1_values, "R1")
    warn_if_median_rate_implausible(r2_values, "R2")
    warn_if_het_noe_out_of_range(noe_values)

    output_dir = arguments.output_dir or analysis_folder
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / EXPERIMENTAL_RATES_FILE
    n_residues = write_relaxation_table(output_path, r1_values, r2_values, noe_values)

    print(f"\nSaved: {output_path}")
    print(f"  {n_residues} residues: {len(r1_values)} R1, {len(r2_values)} R2, "
          f"{len(noe_values)} NOE values")
    for name, values in (("R1", r1_values), ("R2", r2_values), ("NOE", noe_values)):
        if values:
            numbers = [value for _, value, _ in values]
            print(f"  {name} range: {min(numbers):.3f} - {max(numbers):.3f}")
    print("Check the table: for a small folded protein, R1 is about 1-3 s^-1, "
          "R2 about 5-20 s^-1 and the het-NOE about 0.6-0.85 in structured regions.")


if __name__ == "__main__":
    main()
