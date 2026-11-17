#!/usr/bin/env python3
"""Per-protein agreement of each ensemble with the experimental R1, R2 and het-NOE (from
04_nmr_relaxation/6_summary_stats.py): one panel per observable, one dot per protein and
ensemble, each protein's dots joined, with the median per ensemble.

Input:  results/04_nmr_relaxation/summary_stats.csv
Output: figures/paired_methods[_<selection>].{svg,png,pdf,tiff}

Usage:
    python 06_figures/plot_nmr_agreement.py                                   # Figure 3a-c
    python 06_figures/plot_nmr_agreement.py --metric rmsd_over_sigma
    python 06_figures/plot_nmr_agreement.py --observables R2 --proteins O30195 P00282 Q04773 Q14524 Q15046
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")   # figures are only written to files
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SUMMARY_TABLE = REPOSITORY_ROOT / "results" / "04_nmr_relaxation" / "summary_stats.csv"
DEFAULT_OUT_DIR = REPOSITORY_ROOT / "figures"

OBSERVABLES = ("R1", "R2", "NOE")
OBSERVABLE_PANEL_TITLES = {"R1": r"$R_1$", "R2": r"$R_2$", "NOE": "het-NOE"}
OBSERVABLE_UNITS = {"R1": r" (s$^{-1}$)", "R2": r" (s$^{-1}$)", "NOE": ""}   # shown when plotting RMSD

# Ensembles left to right, by their "method" label in summary_stats.csv, with
# their colour and the name under their column.
METHOD_LABELS = ["bioemu", "AF3", "long simulation"]
METHOD_COLORS = {"bioemu": "#2a78d6", "AF3": "#eb6834", "long simulation": "#1baf7a"}
COLUMN_LABELS = {"bioemu": "BioEmu-\ninitialized\nensemble", "AF3": "AF3-\ninitialized\nensemble",
                 "long simulation": "Single\ntrajectory"}

# Agreement statistics that can be plotted: (y-axis title, fixed y range or None).
METRICS = {
    "pearson_r": (r"Pearson $r$ vs experiment", (-0.55, 1.0)),
    "rmsd": ("RMSD vs experiment", None),   # units go in the panel titles
    "rmsd_over_sigma": (r"RMSD / $\sigma_{\mathrm{exp}}$", None),
    "r2_one_to_one": (r"$R^2$ about $y = x$", None),
}

# Colours of everything that is not data.
BACKGROUND_COLOR = "#ffffff"
TEXT_COLOR = "#1a1a1a"
LIGHT_AXIS_COLOR = "#b9bec2"
GRID_COLOR = "#e6e8ea"
SAME_PROTEIN_LINE_COLOR = "#d5d8db"   # thin line joining one protein's dots

# Printed size (ACS double column, 7 in, for three panels); text >= 8 pt, lines >= 0.5 pt.
FIGURE_SIZE_IN = (7.0, 3.1)
# The three-panel layout as fractions of the figure, and the same margins in inches,
# used to size figures with fewer panels so each panel keeps its width.
LEFT_FRACTION, RIGHT_FRACTION, TOP_FRACTION, BOTTOM_FRACTION = 0.075, 0.885, 0.89, 0.215
LEFT_MARGIN_IN = LEFT_FRACTION * FIGURE_SIZE_IN[0]
LEGEND_MARGIN_IN = (1 - RIGHT_FRACTION) * FIGURE_SIZE_IN[0]
PANELS_AREA_PER_PANEL_IN = (RIGHT_FRACTION - LEFT_FRACTION) * FIGURE_SIZE_IN[0] / 3
PANEL_TITLE_SIZE_PT = 9
AXIS_LABEL_SIZE_PT = 8
TICK_LABEL_SIZE_PT = 8
LEGEND_SIZE_PT = 8
VALUE_LABEL_SIZE_PT = 8
PANEL_LETTER_SIZE_PT = 10
PANEL_LETTER_TOP_MARGIN_IN = 0.03
RASTER_DPI = 600

SAME_PROTEIN_LINE_WIDTH_PT = 0.5
DOT_AREA_PT2 = 14
DOT_EDGE_WIDTH_PT = 0.5
MEDIAN_BAR_HALF_WIDTH = 0.22          # x-axis units (one column = 1)
MEDIAN_BAR_LINE_WIDTH_PT = 1.6
ZERO_LINE_WIDTH_PT = 0.5

# Sideways jitter of the dots (x-axis units), with a fixed seed so the figure is reproducible.
JITTER_HALF_WIDTH = 0.06
JITTER_SEED = 1

URW_FONT_FOLDER = Path("/usr/share/fonts/urw-base35")   # Nimbus Sans (Helvetica clone)


def apply_nmr_style():
    """The style of the NMR figures: Nimbus Sans (mathtext too), dark text on white,
    left/bottom spines only, outward ticks, editable text in vector files."""
    if URW_FONT_FOLDER.exists():
        for font_path in sorted(URW_FONT_FOLDER.glob("NimbusSans-*.otf")):
            font_manager.fontManager.addfont(str(font_path))
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "Helvetica", "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans", "mathtext.it": "Nimbus Sans:italic",
        "mathtext.bf": "Nimbus Sans:bold",
        "font.size": 12.5, "axes.labelsize": 13.0, "axes.titlesize": 14.0, "xtick.labelsize": 12.5,
        "ytick.labelsize": 12.5, "legend.fontsize": 12.5,
        "figure.facecolor": BACKGROUND_COLOR, "axes.facecolor": BACKGROUND_COLOR, "axes.edgecolor": TEXT_COLOR,
        "axes.labelcolor": TEXT_COLOR, "axes.titlecolor": TEXT_COLOR, "xtick.color": TEXT_COLOR,
        "ytick.color": TEXT_COLOR, "xtick.labelcolor": TEXT_COLOR, "ytick.labelcolor": TEXT_COLOR,
        "text.color": TEXT_COLOR, "grid.color": GRID_COLOR,
        "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 2.8, "ytick.major.size": 2.8,
        "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.pad": 2.5, "ytick.major.pad": 2.5,
        "lines.linewidth": 1.1, "grid.linewidth": 0.7, "legend.frameon": False, "legend.handlelength": 1.6,
        "legend.handletextpad": 0.5, "legend.borderaxespad": 0.3,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def values_by_protein(summary, observable, metric, proteins):
    """Proteins x ensembles table of one metric for one observable.

    Proteins missing any of the three ensembles are left out.
    """
    rows = summary[summary["param"] == observable]
    if proteins:
        rows = rows[rows["uniprot"].isin(proteins)]
    return rows.pivot(index="uniprot", columns="method", values=metric)[METHOD_LABELS].dropna()


def draw_panel(axes, table, random_generator, y_range):
    """One observable: each protein's dots joined by a grey line, a black bar at each median.

    The random generator is shared by all panels, so the jitter is reproducible as a whole.
    """
    column_positions = np.arange(len(METHOD_LABELS))
    for _, protein_row in table.iterrows():
        jittered_x = column_positions + random_generator.uniform(-JITTER_HALF_WIDTH, JITTER_HALF_WIDTH,
                                                                 len(METHOD_LABELS))
        values = protein_row[METHOD_LABELS].values
        axes.plot(jittered_x, values, color=SAME_PROTEIN_LINE_COLOR, lw=SAME_PROTEIN_LINE_WIDTH_PT, zorder=2)
        for x, value, method in zip(jittered_x, values, METHOD_LABELS):
            axes.scatter(x, value, s=DOT_AREA_PT2, color=METHOD_COLORS[method], edgecolor=BACKGROUND_COLOR,
                         linewidth=DOT_EDGE_WIDTH_PT, zorder=3)

    for column, method in enumerate(METHOD_LABELS):
        median_value = np.median(table[method])
        axes.plot([column - MEDIAN_BAR_HALF_WIDTH, column + MEDIAN_BAR_HALF_WIDTH], [median_value, median_value],
                  color=TEXT_COLOR, lw=MEDIAN_BAR_LINE_WIDTH_PT, solid_capstyle="butt", zorder=4)
        axes.text(column + MEDIAN_BAR_HALF_WIDTH + 0.03, median_value, f"{median_value:.2f}", ha="left",
                  va="center", fontsize=VALUE_LABEL_SIZE_PT, color=TEXT_COLOR, zorder=5,
                  bbox=dict(boxstyle="round,pad=0.08", fc=BACKGROUND_COLOR, ec="none", alpha=0.85))

    axes.axhline(0, color=LIGHT_AXIS_COLOR, ls=(0, (2, 2)), lw=ZERO_LINE_WIDTH_PT, zorder=1)
    axes.set_xticks(column_positions, [COLUMN_LABELS[method] for method in METHOD_LABELS])
    axes.tick_params(axis="x", length=0, pad=4, labelsize=TICK_LABEL_SIZE_PT)
    axes.tick_params(axis="y", labelsize=TICK_LABEL_SIZE_PT)
    axes.set_xlim(-0.5, len(METHOD_LABELS) - 0.35)
    if y_range is not None:
        axes.set_ylim(*y_range)
    axes.grid(False)


def add_panel_letters(figure, panels, first_letter):
    """Bold letters at the left edge of each panel's block (tick labels included),
    a fixed distance below the top of the figure."""
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    figure_width_in, figure_height_in = figure.get_size_inches()
    for index, panel in enumerate(panels):
        panel_left_in = panel.get_tightbbox(renderer).x0 / figure.dpi
        figure.text(max(panel_left_in, 0.02) / figure_width_in,
                    (figure_height_in - PANEL_LETTER_TOP_MARGIN_IN) / figure_height_in,
                    chr(ord(first_letter) + index), fontsize=PANEL_LETTER_SIZE_PT, fontweight="bold",
                    color=TEXT_COLOR, ha="left", va="top")


def save_in_print_formats(figure, output_stem):
    """SVG, PNG, PDF and TIFF (PNG/TIFF at 600 dpi)."""
    figure.savefig(f"{output_stem}.svg", facecolor=BACKGROUND_COLOR)
    figure.savefig(f"{output_stem}.png", dpi=RASTER_DPI, facecolor=BACKGROUND_COLOR)
    figure.savefig(f"{output_stem}.pdf", facecolor=BACKGROUND_COLOR)
    figure.savefig(f"{output_stem}.tiff", dpi=RASTER_DPI, facecolor=BACKGROUND_COLOR,
                   pil_kwargs={"compression": "tiff_lzw"})
    plt.close(figure)
    print(f"wrote {output_stem}.svg / .png / .pdf / .tiff")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--proteins", nargs="+", help="UniProt IDs to include (default: all)")
    parser.add_argument("--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
                        help="one panel per observable (default: R1 R2 NOE)")
    parser.add_argument("--metric", choices=METRICS, default="pearson_r",
                        help="agreement statistic to plot (default: pearson_r)")
    parser.add_argument("--first-letter", default="a", help="letter of the first panel (default: a)")
    parser.add_argument("--stem", help="output file stem (default: paired_methods, plus the selection)")
    parser.add_argument("--summary-table", type=Path, default=DEFAULT_SUMMARY_TABLE)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    arguments = parser.parse_args()

    apply_nmr_style()
    summary = pd.read_csv(arguments.summary_table)
    if arguments.proteins and not summary["uniprot"].isin(arguments.proteins).any():
        sys.exit(f"none of {arguments.proteins} is in {arguments.summary_table}")
    observables = [observable for observable in OBSERVABLES if observable in arguments.observables]
    y_axis_title, y_range = METRICS[arguments.metric]
    random_generator = np.random.default_rng(JITTER_SEED)

    # RMSD has the units of each observable, so those panels do not share a y axis.
    share_y_axis = arguments.metric != "rmsd"

    # Three panels use the paper's 7-inch layout; fewer panels keep the same
    # panel width and margins, so the figure gets narrower.
    if len(observables) == 3:
        figure_size, left, right = FIGURE_SIZE_IN, LEFT_FRACTION, RIGHT_FRACTION
    else:
        figure_width = LEFT_MARGIN_IN + len(observables) * PANELS_AREA_PER_PANEL_IN + LEGEND_MARGIN_IN
        figure_size = (figure_width, FIGURE_SIZE_IN[1])
        left, right = LEFT_MARGIN_IN / figure_width, 1 - LEGEND_MARGIN_IN / figure_width
    figure, panels = plt.subplots(1, len(observables), figsize=figure_size, sharey=share_y_axis,
                                  squeeze=False)
    panels = list(panels[0])
    for panel, observable in zip(panels, observables):
        draw_panel(panel, values_by_protein(summary, observable, arguments.metric, arguments.proteins),
                   random_generator, y_range)
        title = OBSERVABLE_PANEL_TITLES[observable]
        if arguments.metric == "rmsd":
            title += OBSERVABLE_UNITS[observable]
        panel.set_title(title, loc="center", pad=6, fontsize=PANEL_TITLE_SIZE_PT)
    panels[0].set_ylabel(y_axis_title, labelpad=3, fontsize=AXIS_LABEL_SIZE_PT)
    if share_y_axis:
        for panel in panels[1:]:
            panel.tick_params(axis="y", labelleft=False)

    legend_entries = [Line2D([], [], color=SAME_PROTEIN_LINE_COLOR, lw=1.0, label="same\nprotein"),
                      Line2D([], [], color=TEXT_COLOR, lw=MEDIAN_BAR_LINE_WIDTH_PT, label="median")]
    figure.legend(handles=legend_entries, loc="center left", ncol=1, bbox_to_anchor=(right, 0.55),
                  labelspacing=1.0, handlelength=1.4, fontsize=LEGEND_SIZE_PT)
    figure.subplots_adjust(left=left, right=right, top=TOP_FRACTION, bottom=BOTTOM_FRACTION,
                           wspace=0.10 if share_y_axis else 0.28)
    add_panel_letters(figure, panels, arguments.first_letter)

    # The paper's selection keeps the published name; other selections say what they show.
    stem = arguments.stem or "paired_methods"
    if not arguments.stem:
        if arguments.metric != "pearson_r":
            stem += f"_{arguments.metric}"
        if len(observables) < len(OBSERVABLES):
            stem += "_" + "_".join(observables)
        if arguments.proteins:
            stem += "_" + "_".join(arguments.proteins)
    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    save_in_print_formats(figure, arguments.out_dir / stem)


if __name__ == "__main__":
    main()
