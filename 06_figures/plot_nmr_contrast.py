#!/usr/bin/env python3
"""Do the multi-run ensembles match experiment better than the single 1 us trajectory?
(from 04_nmr_relaxation/7_contrast_statistics.py): per protein, d = mean(r_BioEmu, r_AF3) - r_long,
one panel per observable, with the median d, its bootstrap 95% interval and the one-sided
Wilcoxon p.

Input:  results/04_nmr_relaxation/ensemble_contrast.csv and ensemble_contrast_per_protein.csv
Output: figures/ensemble_contrast[_<selection>].{svg,png,pdf,tiff}

Usage:
    python 06_figures/plot_nmr_contrast.py                                   # Figure 3d-f
    python 06_figures/plot_nmr_contrast.py --observables NOE
    python 06_figures/plot_nmr_contrast.py --proteins O30195 P00282 Q04773 Q14524 Q15046
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")   # figures are only written to files
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS_DIR = REPOSITORY_ROOT / "results" / "04_nmr_relaxation"
DEFAULT_OUT_DIR = REPOSITORY_ROOT / "figures"

TEST_RESULTS_FILE = "ensemble_contrast.csv"                 # one row per observable (all proteins)
PER_PROTEIN_FILE = "ensemble_contrast_per_protein.csv"      # the d value of every protein

OBSERVABLES = ("R1", "R2", "NOE")
OBSERVABLE_PANEL_TITLES = {"R1": r"$R_1$", "R2": r"$R_2$", "NOE": "het-NOE"}

# Proteins are labelled by the BMRB entry of their experimental data.
BMRB_ENTRY = {"A4GCJ7": "16907", "O30195": "18477", "P00282": "6243", "P04271": "15923",
              "P61926": "50238", "P62498": "18092", "Q04773": "15562", "Q14524": "30834",
              "Q15046": "19993", "Q6XBY4": "27594"}

# Statistics recomputed for a protein subset, exactly as in 7_contrast_statistics.py.
N_BOOTSTRAP = 10000
BOOTSTRAP_SEED = 0

# Colours.
BACKGROUND_COLOR = "#ffffff"
TEXT_COLOR = "#1a1a1a"
LIGHT_AXIS_COLOR = "#b9bec2"
GRID_COLOR = "#e6e8ea"
ENSEMBLES_BETTER_COLOR = TEXT_COLOR          # d > 0
LONG_TRAJECTORY_BETTER_COLOR = "#1baf7a"     # d < 0 (the 1 us run's colour)

# Printed size (ACS double column, 7 in, for three panels); text >= 8 pt, lines >= 0.5 pt.
FIGURE_SIZE_IN = (7.0, 3.4)
LEFT_FRACTION, RIGHT_FRACTION, TOP_FRACTION, BOTTOM_FRACTION, PANEL_SPACING = 0.075, 0.86, 0.90, 0.15, 0.38
CONTRAST_AXIS_RANGE = (-0.65, 0.65)
PANEL_TITLE_SIZE_PT = 9
AXIS_LABEL_SIZE_PT = 8
TICK_LABEL_SIZE_PT = 8
LEGEND_SIZE_PT = 8
VALUE_LABEL_SIZE_PT = 8
PROTEIN_LABEL_SIZE_PT = 8
PANEL_LETTER_SIZE_PT = 10
PANEL_LETTER_TOP_MARGIN_IN = 0.03
RASTER_DPI = 600

DOT_AREA_PT2 = 14
DOT_EDGE_WIDTH_PT = 0.5
MEDIAN_MARKER_AREA_PT2 = 26
MEDIAN_MARKER_EDGE_WIDTH_PT = 0.6
STEM_LINE_WIDTH_PT = 0.8              # line from zero to each protein's dot
INTERVAL_LINE_WIDTH_PT = 1.6          # bootstrap 95% interval of the median
ZERO_LINE_WIDTH_PT = 0.6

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


def statistics_for_subset(per_protein, random_generator):
    """Median d, its bootstrap 95% interval and the one-sided Wilcoxon p for a protein subset,
    computed as in 04_nmr_relaxation/7_contrast_statistics.py (H1: median d > 0)."""
    contrasts = per_protein["d"].values
    resampled_medians = np.median(
        contrasts[random_generator.integers(0, len(contrasts), size=(N_BOOTSTRAP, len(contrasts)))], axis=1)
    interval_low, interval_high = np.percentile(resampled_medians, [2.5, 97.5])
    p_value = stats.wilcoxon(contrasts, alternative="greater", method="auto").pvalue
    return pd.Series({"median_d": np.median(contrasts), "boot95_lo": interval_low, "boot95_hi": interval_high,
                      "p_one_sided": p_value})


def draw_panel(axes, per_protein, test_result):
    """One observable: proteins sorted by d (dark = ensembles better, green = single
    trajectory better), and a bottom row with the median d and its 95% interval."""
    per_protein = per_protein.sort_values("d").reset_index(drop=True)
    protein_rows_y = np.arange(len(per_protein)) + 1.5    # proteins sit above the median row
    dot_colors = [ENSEMBLES_BETTER_COLOR if contrast > 0 else LONG_TRAJECTORY_BETTER_COLOR
                  for contrast in per_protein["d"]]

    axes.axvline(0, color=LIGHT_AXIS_COLOR, ls=(0, (3, 2)), lw=ZERO_LINE_WIDTH_PT, zorder=1)
    axes.hlines(protein_rows_y, 0, per_protein["d"], colors=dot_colors, lw=STEM_LINE_WIDTH_PT, alpha=0.45, zorder=2)
    axes.scatter(per_protein["d"], protein_rows_y, s=DOT_AREA_PT2, color=dot_colors,
                 edgecolor=BACKGROUND_COLOR, linewidth=DOT_EDGE_WIDTH_PT, zorder=3)

    axes.plot([test_result["boot95_lo"], test_result["boot95_hi"]], [0, 0], color=TEXT_COLOR,
              lw=INTERVAL_LINE_WIDTH_PT, solid_capstyle="butt", zorder=3)
    axes.scatter([test_result["median_d"]], [0], s=MEDIAN_MARKER_AREA_PT2, marker="D", color=TEXT_COLOR,
                 edgecolor=BACKGROUND_COLOR, linewidth=MEDIAN_MARKER_EDGE_WIDTH_PT, zorder=4)
    axes.text(test_result["boot95_hi"] + 0.03, 0, f"{test_result['median_d']:.2f}", ha="left", va="center",
              fontsize=VALUE_LABEL_SIZE_PT, color=TEXT_COLOR)

    # One-sided Wilcoxon p (uncorrected), top-left: empty because the top rows hold the largest d.
    p_value = test_result["p_one_sided"]
    axes.text(0.02, 0.985, "p < 0.001" if p_value < 0.001 else f"p = {p_value:.3f}", transform=axes.transAxes,
              ha="left", va="top", fontsize=VALUE_LABEL_SIZE_PT, color=TEXT_COLOR)

    axes.set_yticks([0, *protein_rows_y], ["median", *[BMRB_ENTRY.get(p, p) for p in per_protein["uniprot"]]])
    axes.tick_params(axis="y", length=0, pad=3, labelsize=PROTEIN_LABEL_SIZE_PT)
    axes.get_yticklabels()[0].set_fontsize(TICK_LABEL_SIZE_PT)
    axes.tick_params(axis="x", labelsize=TICK_LABEL_SIZE_PT)
    axes.set_xlim(*CONTRAST_AXIS_RANGE)
    axes.set_xticks([-0.5, -0.25, 0, 0.25, 0.5], ["−0.5", "", "0", "", "0.5"])
    axes.set_ylim(-0.7, len(per_protein) + 1.1)
    axes.grid(False)
    axes.spines["left"].set_visible(False)


def add_panel_letters(figure, panels, first_letter):
    """Bold letters at the left edge of each panel's block, a fixed distance below the top."""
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
    parser.add_argument("--proteins", nargs="+",
                        help="UniProt IDs to include (default: all); the statistics are then recomputed "
                             "for this subset")
    parser.add_argument("--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
                        help="one panel per observable (default: R1 R2 NOE)")
    parser.add_argument("--first-letter", default="d", help="letter of the first panel (default: d)")
    parser.add_argument("--stem", help="output file stem (default: ensemble_contrast, plus the selection)")
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    arguments = parser.parse_args()

    apply_nmr_style()
    test_results = pd.read_csv(arguments.results_dir / TEST_RESULTS_FILE).set_index("param")
    per_protein = pd.read_csv(arguments.results_dir / PER_PROTEIN_FILE)
    if arguments.proteins:
        per_protein = per_protein[per_protein["uniprot"].isin(arguments.proteins)]
        if per_protein.empty:
            sys.exit(f"none of {arguments.proteins} is in {PER_PROTEIN_FILE}")
        # The published statistics cover all proteins, so recompute them for the subset, with
        # one random generator used for R1, then R2, then NOE, as in 7_contrast_statistics.py.
        random_generator = np.random.default_rng(BOOTSTRAP_SEED)
        test_results = pd.DataFrame({observable: statistics_for_subset(
            per_protein[per_protein["param"] == observable], random_generator)
            for observable in OBSERVABLES}).T
    observables = [observable for observable in OBSERVABLES if observable in arguments.observables]

    # Three panels use the paper's 7-inch layout; fewer panels keep the same
    # panel width and spacing, so the figure gets narrower.
    if len(observables) == 3:
        figure_size, left, right, label_x, legend_x = FIGURE_SIZE_IN, LEFT_FRACTION, RIGHT_FRACTION, 0.46, 0.865
    else:
        panel_width_in = (RIGHT_FRACTION - LEFT_FRACTION) * FIGURE_SIZE_IN[0] / (3 + 2 * PANEL_SPACING)
        panels_width_in = panel_width_in * (len(observables) + (len(observables) - 1) * PANEL_SPACING)
        left_in, legend_in = LEFT_FRACTION * FIGURE_SIZE_IN[0], (1 - RIGHT_FRACTION) * FIGURE_SIZE_IN[0]
        figure_width = left_in + panels_width_in + legend_in
        figure_size = (figure_width, FIGURE_SIZE_IN[1])
        left, right = left_in / figure_width, 1 - legend_in / figure_width
        label_x, legend_x = (left + right) / 2, right + 0.005 * FIGURE_SIZE_IN[0] / figure_width
    figure, panels = plt.subplots(1, len(observables), figsize=figure_size, squeeze=False)
    panels = list(panels[0])
    for panel, observable in zip(panels, observables):
        draw_panel(panel, per_protein[per_protein["param"] == observable], test_results.loc[observable])
        panel.set_title(OBSERVABLE_PANEL_TITLES[observable], loc="center", pad=6, fontsize=PANEL_TITLE_SIZE_PT)
    figure.supxlabel(r"Δ Pearson $r$  (ensemble mean − single trajectory)", fontsize=AXIS_LABEL_SIZE_PT,
                     x=label_x, y=0.015)

    legend_entries = [
        Line2D([], [], marker="o", ls="", color=ENSEMBLES_BETTER_COLOR, markersize=4, label="ensembles\nbetter"),
        Line2D([], [], marker="o", ls="", color=LONG_TRAJECTORY_BETTER_COLOR, markersize=4,
               label="single\ntrajectory\nbetter"),
        Line2D([], [], marker="D", color=TEXT_COLOR, lw=INTERVAL_LINE_WIDTH_PT, markersize=4, label="median\n(95% CI)"),
    ]
    figure.legend(handles=legend_entries, loc="center left", ncol=1, bbox_to_anchor=(legend_x, 0.55),
                  labelspacing=1.2, handlelength=1.4, fontsize=LEGEND_SIZE_PT)
    figure.subplots_adjust(left=left, right=right, top=TOP_FRACTION, bottom=BOTTOM_FRACTION, wspace=PANEL_SPACING)
    add_panel_letters(figure, panels, arguments.first_letter)

    stem = arguments.stem or "ensemble_contrast"
    if not arguments.stem:
        if len(observables) < len(OBSERVABLES):
            stem += "_" + "_".join(observables)
        if arguments.proteins:
            stem += "_" + "_".join(arguments.proteins)
    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    save_in_print_formats(figure, arguments.out_dir / stem)


if __name__ == "__main__":
    main()
