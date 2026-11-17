#!/usr/bin/env python3
"""The plateau n* of every protein (from 05_dropout/2_plateau.py), BioEmu-seeded against
AF3-seeded MD: one panel per observable, one dot per protein and ensemble, each protein's
two dots joined, with the median per ensemble.

Input:  results/05_dropout/plateau_strict_summary.csv
Output: figures/plateau_strict_summary[_<selection>].{png,pdf,tiff}

Usage:
    python 06_figures/plot_plateau.py                                    # Figure 4d-f
    python 06_figures/plot_plateau.py --observables NOE
    python 06_figures/plot_plateau.py --proteins O30195 P00282 Q04773 Q14524 Q15046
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
DEFAULT_SUMMARY_TABLE = REPOSITORY_ROOT / "results" / "05_dropout" / "plateau_strict_summary.csv"
DEFAULT_OUT_DIR = REPOSITORY_ROOT / "figures"

OBSERVABLES = ("R1", "R2", "NOE")
OBSERVABLE_TITLES = {"R1": r"$R_1$ (s$^{-1}$)", "R2": r"$R_2$ (s$^{-1}$)", "NOE": "het-NOE"}

# The two ensembles whose run count was varied, their column, colour and name.
PLOTTED_METHODS = ("bioemu", "AF3")
X_POSITION_OF_METHOD = {"bioemu": 0.0, "AF3": 1.0}
METHOD_COLORS = {"bioemu": "#2a78d6", "AF3": "#eb6834"}
METHOD_DISPLAY_NAMES = {"bioemu": "BioEmu", "AF3": "AF3"}

# Greys for marks that do not belong to one ensemble.
NOTE_TEXT_COLOR = "#6b6b6b"
PROTEIN_PAIR_LINE_COLOR = "#bdbdbd"
AF3_CEILING_LINE_COLOR = "#8c8c8c"
MEDIAN_LEGEND_LINE_COLOR = "#5b5b5b"

# Sideways jitter of the dots: one offset per protein and ensemble, drawn for every
# protein in the table (so a protein keeps its offset whatever subset is plotted).
JITTER_SEED = 0
JITTER_HALF_WIDTH = 0.17

# Printed sizes: ACS double column is 7 in wide; text >= 8 pt, lines >= 0.5 pt.
FIGURE_SIZE_IN = (7.0, 2.6)                     # three observables
MARGINS = dict(left=0.085, right=0.85, top=0.86, bottom=0.12, wspace=0.10)
LEGEND_ANCHOR = (0.86, 0.55)
PANEL_TITLE_FONT_PT = 9
AXIS_LABEL_FONT_PT = 8
TICK_LABEL_FONT_PT = 8
LEGEND_FONT_PT = 8
PANEL_LETTER_FONT_PT = 10
AXIS_LINE_WIDTH_PT = 0.6
TICK_LENGTH_PT = 2.5
TICK_LABEL_PADDING_PT = 2.0
PANEL_LETTER_TOP_OFFSET_IN = 0.03
LEGEND_HANDLE_LENGTH = 1.3
PROTEIN_PAIR_LINE_WIDTH_PT = 0.5
DOT_AREA_PT2 = 10
MEDIAN_LINE_WIDTH_PT = 1.6
AF3_CEILING_LINE_WIDTH_PT = 0.6
LEGEND_DOT_SIZE_PT = 3.5
MEDIAN_BAR_HALF_WIDTH = 0.27         # x-axis units
MEDIAN_LABEL_OFFSET = 0.31
X_AXIS_LIMITS = (-0.6, 1.75)
Y_LABEL_PADDING_PT = 3
TITLE_PADDING_PT = 4
RASTER_DPI = 600

URW_FONT_FOLDER = Path("/usr/share/fonts/urw-base35")   # Nimbus Sans (Helvetica clone)


def use_print_style():
    """Matplotlib's built-in defaults plus Nimbus Sans (mathtext too), editable text in
    PDFs, and printed line and tick sizes."""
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


def read_plateaus(csv_path):
    """{UniProt: {(method, observable): (n*, runs in the ensemble)}}, proteins in table order.
    n* is NaN where the curve never settles."""
    plateaus = {}
    with open(csv_path) as csv_file:
        for row in csv.DictReader(csv_file):
            plateau_size = float(row["plateau_N_strict"]) if row["plateau_N_strict"] else np.nan
            plateaus.setdefault(row["uniprot"], {})[(row["method"], row["param"])] = (
                plateau_size, int(row["n_runs_max"]))
    return plateaus


def draw_panel(axis, plateaus, proteins, jitter, observable, af3_ceiling):
    """One observable: each protein's two n* joined by a grey line, the median per ensemble,
    and a note on how many proteins never settled (they are left out)."""
    plateau_size_by_method = {method: {} for method in PLOTTED_METHODS}
    for protein in proteins:
        for method in PLOTTED_METHODS:
            plateau_size = plateaus[protein].get((method, observable), (np.nan, 0))[0]
            if np.isfinite(plateau_size):
                plateau_size_by_method[method][protein] = plateau_size

    for protein in proteins:   # lines first, underneath the dots
        if protein in plateau_size_by_method["bioemu"] and protein in plateau_size_by_method["AF3"]:
            axis.plot([X_POSITION_OF_METHOD["bioemu"] + jitter[(protein, "bioemu")],
                       X_POSITION_OF_METHOD["AF3"] + jitter[(protein, "AF3")]],
                      [plateau_size_by_method["bioemu"][protein], plateau_size_by_method["AF3"][protein]],
                      color=PROTEIN_PAIR_LINE_COLOR, linewidth=PROTEIN_PAIR_LINE_WIDTH_PT, zorder=1)

    not_converged_notes = []
    for method in PLOTTED_METHODS:
        color = METHOD_COLORS[method]
        converged = list(plateau_size_by_method[method])
        axis.scatter([X_POSITION_OF_METHOD[method] + jitter[(protein, method)] for protein in converged],
                     [plateau_size_by_method[method][protein] for protein in converged],
                     s=DOT_AREA_PT2, color=color, zorder=3, linewidth=0)
        if converged:
            median_plateau_size = float(np.median(list(plateau_size_by_method[method].values())))
            column_x = X_POSITION_OF_METHOD[method]
            axis.plot([column_x - MEDIAN_BAR_HALF_WIDTH, column_x + MEDIAN_BAR_HALF_WIDTH],
                      [median_plateau_size, median_plateau_size], color=color, linewidth=MEDIAN_LINE_WIDTH_PT,
                      zorder=4, solid_capstyle="butt")
            axis.text(column_x + MEDIAN_LABEL_OFFSET, median_plateau_size, f"{median_plateau_size:g}",
                      color=color, fontsize=TICK_LABEL_FONT_PT, va="center", ha="left")
        if len(proteins) - len(converged):
            not_converged_notes.append(f"{METHOD_DISPLAY_NAMES[method]}: "
                                       f"{len(proteins) - len(converged)} not converged")

    # The AF3 ensemble has only so many runs, so its n* cannot exceed that.
    axis.axhline(af3_ceiling, color=AF3_CEILING_LINE_COLOR, linestyle="--", linewidth=AF3_CEILING_LINE_WIDTH_PT,
                 zorder=0)
    if not_converged_notes:
        axis.text(0.98, 0.98, "\n".join(not_converged_notes), transform=axis.transAxes, ha="right", va="top",
                  fontsize=TICK_LABEL_FONT_PT, color=NOTE_TEXT_COLOR)
    axis.set_xticks([0, 1])
    axis.set_xticklabels([METHOD_DISPLAY_NAMES[method] for method in PLOTTED_METHODS], fontsize=TICK_LABEL_FONT_PT)
    axis.set_xlim(*X_AXIS_LIMITS)
    axis.set_title(OBSERVABLE_TITLES[observable], fontsize=PANEL_TITLE_FONT_PT, pad=TITLE_PADDING_PT)
    axis.tick_params(labelsize=TICK_LABEL_FONT_PT)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)


def add_panel_letters(figure, axes, first_letter):
    """Bold letters at the left edge of each panel's block, a fixed distance below the top."""
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    figure_width_in, figure_height_in = figure.get_size_inches()
    for index, axis in enumerate(axes):
        panel_left_in = axis.get_tightbbox(renderer).x0 / figure.dpi
        figure.text(max(panel_left_in, 0.02) / figure_width_in,
                    (figure_height_in - PANEL_LETTER_TOP_OFFSET_IN) / figure_height_in,
                    chr(ord(first_letter) + index), fontsize=PANEL_LETTER_FONT_PT, fontweight="bold",
                    ha="left", va="top")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--proteins", nargs="+", help="UniProt IDs to include (default: all)")
    parser.add_argument("--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
                        help="one panel per observable (default: R1 R2 NOE)")
    parser.add_argument("--first-letter", default="d", help="letter of the first panel (default: d)")
    parser.add_argument("--stem", help="output file stem (default: plateau_strict_summary, plus the selection)")
    parser.add_argument("--summary-table", type=Path, default=DEFAULT_SUMMARY_TABLE)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    arguments = parser.parse_args()

    if not arguments.summary_table.exists():
        sys.exit(f"missing {arguments.summary_table}; run 05_dropout/2_plateau.py first")
    use_print_style()
    plateaus = read_plateaus(arguments.summary_table)
    all_proteins = list(plateaus)

    # Offsets for every protein in table order (BioEmu before AF3), then the selection.
    random_generator = np.random.default_rng(JITTER_SEED)
    jitter = {(protein, method): random_generator.uniform(-JITTER_HALF_WIDTH, JITTER_HALF_WIDTH)
              for protein in all_proteins for method in PLOTTED_METHODS}
    proteins = [protein for protein in all_proteins if not arguments.proteins or protein in arguments.proteins]
    if not proteins:
        sys.exit(f"none of {arguments.proteins} is in {arguments.summary_table}")
    observables = [observable for observable in OBSERVABLES if observable in arguments.observables]
    af3_ceiling = max(plateaus[protein][("AF3", observable)][1] for protein in proteins
                      for observable in OBSERVABLES if ("AF3", observable) in plateaus[protein])

    if len(observables) == 3:   # the paper's layout, exactly
        figure_size, margins, legend_anchor = FIGURE_SIZE_IN, MARGINS, LEGEND_ANCHOR
    else:   # same panel size and spacing, narrower figure
        panel_width_in = (MARGINS["right"] - MARGINS["left"]) * FIGURE_SIZE_IN[0] / (3 + 2 * MARGINS["wspace"])
        left_in, right_in = MARGINS["left"] * FIGURE_SIZE_IN[0], (1 - MARGINS["right"]) * FIGURE_SIZE_IN[0]
        width = left_in + panel_width_in * (len(observables) + (len(observables) - 1) * MARGINS["wspace"]) + right_in
        figure_size = (width, FIGURE_SIZE_IN[1])
        margins = dict(MARGINS, left=left_in / width, right=1 - right_in / width)
        legend_anchor = (margins["right"] + 0.01 * FIGURE_SIZE_IN[0] / width, LEGEND_ANCHOR[1])

    figure, axes = plt.subplots(1, len(observables), figsize=figure_size, sharey=True, squeeze=False)
    axes = list(axes[0])
    for axis, observable in zip(axes, observables):
        draw_panel(axis, plateaus, proteins, jitter, observable, af3_ceiling)
    axes[0].text(-0.55, af3_ceiling + 0.3, f"AF3 ceiling ({af3_ceiling})", color=NOTE_TEXT_COLOR,
                 fontsize=TICK_LABEL_FONT_PT, va="bottom", ha="left")
    axes[0].set_ylim(bottom=0)
    axes[0].set_ylabel("Minimum ensemble members\nfor convergence", fontsize=AXIS_LABEL_FONT_PT,
                       labelpad=Y_LABEL_PADDING_PT)

    legend_entries = [Line2D([], [], marker="o", linestyle="none", markersize=LEGEND_DOT_SIZE_PT,
                             color=METHOD_COLORS[method], label=METHOD_DISPLAY_NAMES[method])
                      for method in PLOTTED_METHODS]
    legend_entries.append(Line2D([], [], color=MEDIAN_LEGEND_LINE_COLOR, linewidth=MEDIAN_LINE_WIDTH_PT,
                                 label="Median"))
    figure.legend(handles=legend_entries, loc="center left", bbox_to_anchor=legend_anchor, frameon=False,
                  fontsize=LEGEND_FONT_PT, handlelength=LEGEND_HANDLE_LENGTH)
    figure.subplots_adjust(**margins)
    add_panel_letters(figure, axes, arguments.first_letter)

    stem = arguments.stem or "plateau_strict_summary"
    if not arguments.stem:
        if len(observables) < 3:
            stem += "_" + "_".join(observables)
        if arguments.proteins:
            stem += "_" + "_".join(arguments.proteins)
    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    output_stem = arguments.out_dir / stem
    figure.savefig(f"{output_stem}.png", dpi=RASTER_DPI)
    figure.savefig(f"{output_stem}.pdf")
    figure.savefig(f"{output_stem}.tiff", dpi=RASTER_DPI, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(figure)
    print(f"wrote {output_stem}.png / .pdf / .tiff")


if __name__ == "__main__":
    main()
