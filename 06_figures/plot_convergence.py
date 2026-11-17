#!/usr/bin/env python3
"""Pearson r against experiment as a function of the number of runs pooled (from
05_dropout): one row per protein, one panel per observable; median and 10-90% band over
the random subsets, the all-runs r (dotted) and the plateau n* (hollow circle).

Input:  results/05_dropout/<UniProt>/convergence_summary.csv and convergence_plateau.csv
Output: figures/<proteins>_convergence[_<observables>].{png,pdf,tiff}

Usage:
    python 06_figures/plot_convergence.py                          # Figure 4a-c (O30195)
    python 06_figures/plot_convergence.py --proteins A4GCJ7
    python 06_figures/plot_convergence.py --proteins O30195 P00282 Q04773 --observables R2 NOE
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")   # figures are only written to files
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DROPOUT_DIR = REPOSITORY_ROOT / "results" / "05_dropout"
DEFAULT_OUT_DIR = REPOSITORY_ROOT / "figures"
SUMMARY_FILE = "convergence_summary.csv"   # per protein: the curves (05_dropout/2_plateau.py)
PLATEAU_FILE = "convergence_plateau.csv"   # per protein: all-runs r and n*

PAPER_PROTEINS = ("O30195",)

OBSERVABLES = ("R1", "R2", "NOE")
OBSERVABLE_TITLES = {"R1": r"$R_1$ (s$^{-1}$)", "R2": r"$R_2$ (s$^{-1}$)", "NOE": "het-NOE"}
BMRB_ENTRY = {"A4GCJ7": "16907", "O30195": "18477", "P00282": "6243", "P04271": "15923",
              "P61926": "50238", "P62498": "18092", "Q04773": "15562", "Q14524": "30834",
              "Q15046": "19993", "Q6XBY4": "27594"}

# The two ensembles whose run count was varied (the 1 us run is a single run).
PLOTTED_METHODS = ("bioemu", "AF3")
METHOD_COLORS = {"bioemu": "#2a78d6", "AF3": "#eb6834"}
METHOD_DISPLAY_NAMES = {"bioemu": "BioEmu", "AF3": "AF3"}
CONVERGED_MARKER_LEGEND_COLOR = "#6b6b6b"

# Printed sizes: ACS double column is 7 in wide; text >= 8 pt, lines >= 0.5 pt.
FIGURE_SIZE_IN = (7.0, 2.6)                     # one protein, three observables
MARGINS = dict(left=0.075, right=0.85, top=0.86, bottom=0.17, wspace=0.10)
LEGEND_ANCHOR = (0.86, 0.55)
ROW_GAP_IN = 0.75                               # between rows: x-axis label plus next titles
MULTI_ROW_LEFT_IN = 0.80                        # room for the protein name in the y labels
PANEL_TITLE_FONT_PT = 9
AXIS_LABEL_FONT_PT = 8
TICK_LABEL_FONT_PT = 8
LEGEND_FONT_PT = 8
PANEL_LETTER_FONT_PT = 10
AXIS_LINE_WIDTH_PT = 0.6
TICK_LENGTH_PT = 2.5
TICK_LABEL_PADDING_PT = 2.0
PANEL_TITLE_PADDING_PT = 4
PANEL_LETTER_TOP_OFFSET_IN = 0.03
LEGEND_HANDLE_LENGTH = 1.3
MEDIAN_LINE_WIDTH_PT = 1.0
ALL_RUNS_LINE_WIDTH_PT = 0.7
PLATEAU_MARKER_SIZE_PT = 4.0
PLATEAU_MARKER_EDGE_WIDTH_PT = 1.0
PERCENTILE_BAND_OPACITY = 0.18
X_LABEL_PADDING_PT = 2
Y_LABEL_PADDING_PT = 3
RASTER_DPI = 600
PEARSON_R_AXIS_LABEL = r"Pearson $r$ vs experiment"

URW_FONT_FOLDER = Path("/usr/share/fonts/urw-base35")   # Nimbus Sans (Helvetica clone)


def use_print_style():
    """Matplotlib's built-in defaults plus Nimbus Sans (mathtext too, for the italic r
    and R_1 subscripts), editable text in PDFs, and printed line and tick sizes."""
    if URW_FONT_FOLDER.exists():
        for font_path in sorted(URW_FONT_FOLDER.glob("NimbusSans-*.otf")):
            font_manager.fontManager.addfont(str(font_path))
    matplotlib.rcdefaults()   # built-in defaults, whatever a personal matplotlibrc says
    matplotlib.use("Agg")     # rcdefaults() unsets the backend
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "Helvetica", "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans", "mathtext.it": "Nimbus Sans:italic",
        "mathtext.bf": "Nimbus Sans:bold", "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.linewidth": AXIS_LINE_WIDTH_PT, "xtick.major.width": AXIS_LINE_WIDTH_PT,
        "ytick.major.width": AXIS_LINE_WIDTH_PT, "xtick.major.size": TICK_LENGTH_PT,
        "ytick.major.size": TICK_LENGTH_PT, "xtick.major.pad": TICK_LABEL_PADDING_PT,
        "ytick.major.pad": TICK_LABEL_PADDING_PT,
    })


def parse_float(text):
    """A table cell as float; empty or non-numeric cells become NaN."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def read_curves(csv_path):
    """{(method, observable): (subset sizes, median r, 10th percentile, 90th percentile)}, sorted by size."""
    rows_by_key = {}
    with open(csv_path) as csv_file:
        for row in csv.DictReader(csv_file):
            rows_by_key.setdefault((row["method"], row["param"]), []).append(
                (int(row["n_runs"]), parse_float(row["r_median"]), parse_float(row["r_p_lo"]),
                 parse_float(row["r_p_hi"])))
    curves = {}
    for key, rows in rows_by_key.items():
        table = np.array(sorted(rows), dtype=float)
        curves[key] = (table[:, 0], table[:, 1], table[:, 2], table[:, 3])
    return curves


def read_plateaus(csv_path):
    """{(method, observable): (all-runs r, plateau n*)} from convergence_plateau.csv."""
    with open(csv_path) as csv_file:
        return {(row["method"], row["param"]): (parse_float(row["r_full"]), parse_float(row["plateau_N_strict"]))
                for row in csv.DictReader(csv_file)}


def draw_panel(axis, curves, plateaus, observable):
    """One protein, one observable: median line, 10-90% band, all-runs r and n* per ensemble."""
    for method in PLOTTED_METHODS:
        if (method, observable) not in curves:
            continue
        subset_sizes, median_r, low_r, high_r = curves[(method, observable)]
        color = METHOD_COLORS[method]
        axis.fill_between(subset_sizes, low_r, high_r, color=color, alpha=PERCENTILE_BAND_OPACITY,
                          linewidth=0, zorder=1)
        axis.plot(subset_sizes, median_r, color=color, linewidth=MEDIAN_LINE_WIDTH_PT, zorder=3)

        r_all_runs, plateau_size = plateaus.get((method, observable), (np.nan, np.nan))
        if np.isfinite(r_all_runs):
            axis.axhline(r_all_runs, color=color, linestyle=":", linewidth=ALL_RUNS_LINE_WIDTH_PT, zorder=2)
        if np.isfinite(plateau_size):   # the plateau n*, marked on the median line
            matching = np.flatnonzero(subset_sizes == plateau_size)
            if len(matching):
                axis.plot(plateau_size, median_r[matching[0]], marker="o", markersize=PLATEAU_MARKER_SIZE_PT,
                          markerfacecolor="white", markeredgecolor=color,
                          markeredgewidth=PLATEAU_MARKER_EDGE_WIDTH_PT, linestyle="none", zorder=5)

    axis.set_title(OBSERVABLE_TITLES[observable], fontsize=PANEL_TITLE_FONT_PT, pad=PANEL_TITLE_PADDING_PT)
    axis.set_xlabel("runs pooled", fontsize=AXIS_LABEL_FONT_PT, labelpad=X_LABEL_PADDING_PT)
    axis.tick_params(labelsize=TICK_LABEL_FONT_PT)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)


def add_panel_letters(figure, axes_rows, first_letter):
    """Bold letters at the left edge of each panel's block, level with the top of its row."""
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    figure_width_in, figure_height_in = figure.get_size_inches()
    letter_index = 0
    for row in axes_rows:
        row_top_in = max(axis.get_tightbbox(renderer).y1 for axis in row) / figure.dpi
        for axis in row:
            panel_left_in = axis.get_tightbbox(renderer).x0 / figure.dpi
            if len(axes_rows) == 1:   # the paper layout: letters at the top edge of the figure
                letter_top_in = figure_height_in - PANEL_LETTER_TOP_OFFSET_IN
            else:
                letter_top_in = row_top_in + 0.10
            figure.text(max(panel_left_in, 0.02) / figure_width_in, letter_top_in / figure_height_in,
                        chr(ord(first_letter) + letter_index), fontsize=PANEL_LETTER_FONT_PT,
                        fontweight="bold", ha="left", va="top")
            letter_index += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--proteins", nargs="+", default=list(PAPER_PROTEINS),
                        help="UniProt IDs, one row each (default: O30195, as in Figure 4a-c)")
    parser.add_argument("--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
                        help="one panel per observable (default: R1 R2 NOE)")
    parser.add_argument("--first-letter", default="a", help="letter of the first panel (default: a)")
    parser.add_argument("--stem", help="output file stem (default: <proteins>_convergence)")
    parser.add_argument("--dropout-dir", type=Path, default=DEFAULT_DROPOUT_DIR,
                        help="folder with <UniProt>/convergence_summary.csv and convergence_plateau.csv")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    arguments = parser.parse_args()

    use_print_style()
    observables = [observable for observable in OBSERVABLES if observable in arguments.observables]
    protein_data = []
    for protein in arguments.proteins:
        protein_dir = arguments.dropout_dir / protein
        if not (protein_dir / SUMMARY_FILE).exists() or not (protein_dir / PLATEAU_FILE).exists():
            sys.exit(f"missing {protein_dir}/{SUMMARY_FILE} or {PLATEAU_FILE}; run 05_dropout first")
        protein_data.append((protein, read_curves(protein_dir / SUMMARY_FILE),
                             read_plateaus(protein_dir / PLATEAU_FILE)))

    n_rows, n_columns = len(protein_data), len(observables)
    if n_rows == 1 and n_columns == 3:   # the paper's layout, exactly
        figure_size, margins, legend_anchor = FIGURE_SIZE_IN, MARGINS, LEGEND_ANCHOR
    else:
        # Same panel size and spacing as the paper's figure, in inches.
        panel_width_in = (MARGINS["right"] - MARGINS["left"]) * FIGURE_SIZE_IN[0] / (3 + 2 * MARGINS["wspace"])
        panel_height_in = (MARGINS["top"] - MARGINS["bottom"]) * FIGURE_SIZE_IN[1]
        left_in = MARGINS["left"] * FIGURE_SIZE_IN[0] if n_rows == 1 else MULTI_ROW_LEFT_IN
        right_in = (1 - MARGINS["right"]) * FIGURE_SIZE_IN[0]
        top_in, bottom_in = (1 - MARGINS["top"]) * FIGURE_SIZE_IN[1], MARGINS["bottom"] * FIGURE_SIZE_IN[1]
        width = left_in + panel_width_in * (n_columns + (n_columns - 1) * MARGINS["wspace"]) + right_in
        height = top_in + n_rows * panel_height_in + (n_rows - 1) * ROW_GAP_IN + bottom_in
        figure_size = (width, height)
        margins = dict(left=left_in / width, right=1 - right_in / width, top=1 - top_in / height,
                       bottom=bottom_in / height, wspace=MARGINS["wspace"], hspace=ROW_GAP_IN / panel_height_in)
        legend_anchor = (margins["right"] + 0.01 * FIGURE_SIZE_IN[0] / width,
                         1 - (top_in + panel_height_in / 2) / height)

    figure, axes = plt.subplots(n_rows, n_columns, figsize=figure_size,
                                sharey=True if n_rows == 1 else "row", squeeze=False)
    for row_axes, (protein, curves, plateaus) in zip(axes, protein_data):
        for axis, observable in zip(row_axes, observables):
            draw_panel(axis, curves, plateaus, observable)
        y_label = PEARSON_R_AXIS_LABEL if n_rows == 1 else \
            f"{protein} (BMRB {BMRB_ENTRY.get(protein, '?')})\n{PEARSON_R_AXIS_LABEL}"
        row_axes[0].set_ylabel(y_label, fontsize=AXIS_LABEL_FONT_PT, labelpad=Y_LABEL_PADDING_PT)

    # Legend: one line per ensemble plus a grey example of the plateau marker.
    legend_entries = [Line2D([], [], color=METHOD_COLORS[method], linewidth=MEDIAN_LINE_WIDTH_PT,
                             label=METHOD_DISPLAY_NAMES[method]) for method in PLOTTED_METHODS]
    legend_entries.append(Line2D([], [], marker="o", linestyle="none", markersize=PLATEAU_MARKER_SIZE_PT,
                                 markerfacecolor="white", markeredgecolor=CONVERGED_MARKER_LEGEND_COLOR,
                                 markeredgewidth=PLATEAU_MARKER_EDGE_WIDTH_PT, label="Converged"))
    figure.legend(handles=legend_entries, loc="center left", bbox_to_anchor=legend_anchor, frameon=False,
                  fontsize=LEGEND_FONT_PT, handlelength=LEGEND_HANDLE_LENGTH)
    figure.subplots_adjust(**margins)
    add_panel_letters(figure, axes, arguments.first_letter)

    stem = arguments.stem or "_".join(arguments.proteins) + "_convergence"
    if not arguments.stem and n_columns < 3:
        stem += "_" + "_".join(observables)
    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    output_stem = arguments.out_dir / stem
    figure.savefig(f"{output_stem}.png", dpi=RASTER_DPI)
    figure.savefig(f"{output_stem}.pdf")
    figure.savefig(f"{output_stem}.tiff", dpi=RASTER_DPI, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(figure)
    print(f"wrote {output_stem}.png / .pdf / .tiff")


if __name__ == "__main__":
    main()
