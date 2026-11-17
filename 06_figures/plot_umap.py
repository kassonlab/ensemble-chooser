#!/usr/bin/env python3
"""UMAP maps of one or more proteins (output of 03_conformational_sampling/3_umap.py), one
panel per protein; colour shows the ensemble, lightness how far through its run a frame is.

Input:  results/03_conformational_sampling/umap/<protein>_umap.npz
Output: figures/<proteins>_overlap_time.{pdf,png,tiff}

Usage:
    python 06_figures/plot_umap.py                                  # Figure 2a-b (P04271, A4GCJ7)
    python 06_figures/plot_umap.py --proteins O30195
    python 06_figures/plot_umap.py --proteins O30195 P00282 Q04773 Q14524 Q15046
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")   # figures are only written to files
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_UMAP_DIR = REPOSITORY_ROOT / "results" / "03_conformational_sampling" / "umap"
DEFAULT_OUT_DIR = REPOSITORY_ROOT / "figures"

# The pair shown in Figure 2a-b. P04271's files carry the historical name P04271_af3100.
PAPER_PROTEINS = ("P04271_af3100", "A4GCJ7")

# The three ensembles, in drawing order, by the name of their simulation folder.
BIOEMU, AF3_100NS, AF3_1US = "bioemu_sim", "alphafold_sim", "1micro"
ENSEMBLES = (BIOEMU, AF3_100NS, AF3_1US)
LEGEND_LABEL = {BIOEMU: "BioEmu ensemble", AF3_100NS: "AF3 ensemble", AF3_1US: "Single 1 µs trajectory"}

# Light-to-dark colour ramp of each ensemble (light = start of a run, dark = end).
# Each passes through the ensemble's colour (blue, orange, aqua) at its midpoint.
TIME_RAMP = {
    BIOEMU: ["#A8C8EA", "#5D9AE0", "#2a78d6", "#1F5AA3", "#16406F"],
    AF3_100NS: ["#F7C09E", "#F1904F", "#eb6834", "#C24A17", "#8C3006"],
    AF3_1US: ["#9BDDC2", "#4CC79A", "#1baf7a", "#12855C", "#0C6647"],
}

# Panel titles: the BMRB entry of the NMR proteins; other proteins show their name.
BMRB_ENTRY = {"A4GCJ7": "16907", "O30195": "18477", "P00282": "6243", "P04271": "15923",
              "P61926": "50238", "P62498": "18092", "Q04773": "15562", "Q14524": "30834",
              "Q15046": "19993", "Q6XBY4": "27594"}

# Colours of everything that is not data.
BACKGROUND_COLOR = "white"
PRIMARY_TEXT_COLOR = "#1A1A1A"
SECONDARY_TEXT_COLOR = "#5B6166"
PANEL_EDGE_COLOR = "#B9BEC2"
PANEL_EDGE_WIDTH = 0.5

# ACS print rules: figures at most 7 in (177.8 mm) wide, text >= 8 pt, lines >= 0.5 pt.
FIGURE_WIDTH_MM = 177.8
MIN_LINE_WIDTH_PT = 0.5
URW_FONT_FOLDER = Path("/usr/share/fonts/urw-base35")   # Nimbus Sans (Helvetica clone)

# Layout, in inches at the printed size.
INCHES_PER_MM = 1 / 25.4
SIDE_MARGIN = 0.06
GAP_BETWEEN_PANELS = 0.16
GAP_BEFORE_LEGEND = 0.14
LEGEND_COLUMN_WIDTH = 1.45
HEADER_HEIGHT = 0.26           # strip above each row of panels for letters and titles
BOTTOM_MARGIN = 0.04
LETTER_FROM_TOP = 0.03         # top of a row's band to the top of its panel letters
TITLE_ABOVE_PANEL = 0.07
COUNT_STRIP_FRACTION = 0.07    # empty strip at the top of each panel for the run count
AXIS_PADDING_FRACTION = 0.04
MAX_PANELS_PER_ROW = 4
MAX_PANEL_SIZE = 2.6           # a single protein does not fill the whole width
MIN_PANEL_SIZE_FOR_LONG_LABEL = 2.0   # narrower panels get the short run-count label

# Legend geometry.
LEGEND_TOP_BELOW_HEADER = 0.05
LEGEND_BAR_WIDTH = LEGEND_COLUMN_WIDTH - 0.40
LEGEND_BAR_HEIGHT = 0.075
LEGEND_LABEL_TO_BAR = 0.20
LEGEND_BAR_TO_NEXT_LABEL = 0.26

# Points and fonts (pt).
POINT_AREA_PT2 = 1.6
POINT_ALPHA = 0.85
TITLE_FONT_SIZE = 9
LETTER_FONT_SIZE = 10
LEGEND_FONT_SIZE = 8
SMALL_FONT_SIZE = 8
DEFAULT_DPI = 600


def apply_print_style():
    """Use Nimbus Sans (if installed) and 0.5 pt axis lines; editable text in PDFs."""
    font_family = "DejaVu Sans"
    font_paths = [URW_FONT_FOLDER / name for name in ("NimbusSans-Regular.otf", "NimbusSans-Bold.otf")]
    if all(path.exists() for path in font_paths):
        for path in font_paths:
            font_manager.fontManager.addfont(str(path))
        font_family = "Nimbus Sans"
    plt.rcParams.update({"font.family": font_family, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.linewidth": MIN_LINE_WIDTH_PT, "xtick.major.width": MIN_LINE_WIDTH_PT,
                         "ytick.major.width": MIN_LINE_WIDTH_PT})


def short_protein_name(results_name):
    """Name for figures: "UniRef50_A0A023ED71_TaxID_..." -> "A0A023ED71", "P04271_af3100" -> "P04271"."""
    name = results_name.split("_")[1] if results_name.startswith("UniRef50_") else results_name
    return name.replace("_af3100", "")


def default_title(results_name):
    """The protein's BMRB entry, or its short name if it has none."""
    name = short_protein_name(results_name)
    return BMRB_ENTRY.get(name, name)


def format_duration(time_ns):
    """"100 ns" below 1000 ns, else "1 µs"."""
    return f"{time_ns / 1000:.0f} µs" if time_ns >= 1000 else f"{time_ns:.0f} ns"


def run_counts_and_lengths(ensemble, run, time_ns):
    """{ensemble: (number of runs, run length in ns)}, read off the frames."""
    return {name: (len(np.unique(run[ensemble == name])), float(time_ns[ensemble == name].max()))
            for name in ENSEMBLES if (ensemble == name).any()}


def time_colormap(ensemble_name):
    return LinearSegmentedColormap.from_list(ensemble_name, TIME_RAMP[ensemble_name])


def draw_umap_panel(axes, embedding, ensemble, time_ns):
    """Scatter one protein's UMAP. Within each ensemble frames are drawn in time
    order, so the end of a run is never hidden under its start. A strip is left
    free at the top for the BioEmu run count."""
    x_values, y_values = embedding[:, 0], embedding[:, 1]
    for ensemble_name in ENSEMBLES:
        frames = np.where(ensemble == ensemble_name)[0]
        if not len(frames):
            continue
        frames = frames[np.argsort(time_ns[frames])]
        axes.scatter(x_values[frames], y_values[frames], s=POINT_AREA_PT2, c=time_ns[frames],
                     cmap=time_colormap(ensemble_name), norm=Normalize(0.0, float(time_ns[frames].max())),
                     lw=0, alpha=POINT_ALPHA)
    x_padding = (x_values.max() - x_values.min()) * AXIS_PADDING_FRACTION
    y_padding = (y_values.max() - y_values.min()) * AXIS_PADDING_FRACTION
    axes.set_xlim(x_values.min() - x_padding, x_values.max() + x_padding)
    y_bottom, y_top = y_values.min() - y_padding, y_values.max() + y_padding
    axes.set_ylim(y_bottom, y_bottom + (y_top - y_bottom) / (1.0 - COUNT_STRIP_FRACTION))
    axes.set_xticks([])
    axes.set_yticks([])   # UMAP coordinates have no physical meaning
    axes.set_facecolor(BACKGROUND_COLOR)
    for spine in axes.spines.values():
        spine.set_color(PANEL_EDGE_COLOR)
        spine.set_linewidth(PANEL_EDGE_WIDTH)


def draw_legend(figure, left, top, run_length_by_ensemble, lengths_are_shared, figure_width, figure_height):
    """One block per ensemble: its name and a colour bar from the start to the end of a run.

    If the proteins' runs have different lengths, the bar ends at "end of run"
    instead of a duration. Positions are in inches, converted to figure fractions.
    """
    y_position = top
    for ensemble_name, run_length_ns in run_length_by_ensemble.items():
        figure.text(left / figure_width, y_position / figure_height, LEGEND_LABEL[ensemble_name],
                    fontsize=LEGEND_FONT_SIZE, color=PRIMARY_TEXT_COLOR, ha="left", va="top")
        bar_bottom = y_position - LEGEND_LABEL_TO_BAR
        bar_axes = figure.add_axes((left / figure_width, bar_bottom / figure_height,
                                    LEGEND_BAR_WIDTH / figure_width, LEGEND_BAR_HEIGHT / figure_height))
        colorbar = figure.colorbar(plt.cm.ScalarMappable(norm=Normalize(0.0, run_length_ns),
                                                         cmap=time_colormap(ensemble_name)),
                                   cax=bar_axes, orientation="horizontal")
        colorbar.outline.set_visible(False)
        colorbar.set_ticks([0, run_length_ns])
        colorbar.set_ticklabels(["0", format_duration(run_length_ns) if lengths_are_shared else "end of run"])
        bar_axes.tick_params(labelsize=SMALL_FONT_SIZE, colors=SECONDARY_TEXT_COLOR, length=1.5,
                             width=0.5, pad=1.5)
        y_position = bar_bottom - LEGEND_BAR_TO_NEXT_LABEL


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--proteins", nargs="+", default=list(PAPER_PROTEINS),
                        help="protein names as in the UMAP file names (default: the Figure 2a-b pair); "
                             f"more than {MAX_PANELS_PER_ROW} wrap onto further rows")
    parser.add_argument("--titles", nargs="+", help="panel titles, one per protein (default: BMRB entry or name)")
    parser.add_argument("--first-letter", default="a", help="letter of the first panel (default: a)")
    parser.add_argument("--stem", help="output file stem (default: protein names joined by _)")
    parser.add_argument("--umap-dir", type=Path, default=DEFAULT_UMAP_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--dpi", type=int, default=DEFAULT_DPI, help="resolution of the PNG and TIFF")
    arguments = parser.parse_args()

    apply_print_style()
    titles = arguments.titles or [default_title(protein) for protein in arguments.proteins]
    if len(titles) != len(arguments.proteins):
        sys.exit("--titles needs one entry per protein")

    panels = []
    for protein in arguments.proteins:
        umap_path = arguments.umap_dir / f"{protein}_umap.npz"
        if not umap_path.exists():
            sys.exit(f"no UMAP file at {umap_path}")
        umap_file = np.load(umap_path, allow_pickle=True)
        panels.append((umap_file["embedding"], umap_file["method"], umap_file["time_ns"],
                       run_counts_and_lengths(umap_file["method"], umap_file["run"], umap_file["time_ns"])))

    # The legend states each ensemble's run length when every protein has the same.
    run_length_by_ensemble = {name: length for name, (_, length) in panels[0][3].items()}
    lengths_are_shared = all({name: length for name, (_, length) in panel[3].items()} == run_length_by_ensemble
                             for panel in panels)

    # Grid: up to MAX_PANELS_PER_ROW panels per row, legend to the right of the first row.
    n_panels = len(panels)
    n_columns = min(n_panels, MAX_PANELS_PER_ROW)
    n_rows = -(-n_panels // n_columns)
    full_width = FIGURE_WIDTH_MM * INCHES_PER_MM
    panel_size = (full_width - 2 * SIDE_MARGIN - (n_columns - 1) * GAP_BETWEEN_PANELS
                  - GAP_BEFORE_LEGEND - LEGEND_COLUMN_WIDTH) / n_columns
    figure_width = full_width
    if panel_size > MAX_PANEL_SIZE:   # few panels: keep them a sensible size, narrow the figure
        panel_size = MAX_PANEL_SIZE
        figure_width = (2 * SIDE_MARGIN + n_columns * panel_size + (n_columns - 1) * GAP_BETWEEN_PANELS
                        + GAP_BEFORE_LEGEND + LEGEND_COLUMN_WIDTH)
    figure_height = BOTTOM_MARGIN + n_rows * (panel_size + HEADER_HEIGHT)
    figure = plt.figure(figsize=(figure_width, figure_height))
    figure.patch.set_facecolor(BACKGROUND_COLOR)

    for panel_number, ((embedding, ensemble, time_ns, summary), title) in enumerate(zip(panels, titles)):
        row, column = divmod(panel_number, n_columns)
        band_top = figure_height - row * (panel_size + HEADER_HEIGHT)
        panel_left = SIDE_MARGIN + column * (panel_size + GAP_BETWEEN_PANELS)
        panel_bottom = band_top - HEADER_HEIGHT - panel_size
        axes = figure.add_axes((panel_left / figure_width, panel_bottom / figure_height,
                                panel_size / figure_width, panel_size / figure_height))
        draw_umap_panel(axes, embedding, ensemble, time_ns)
        if BIOEMU in summary:   # run counts differ between proteins, so they go in the panel
            run_count = summary[BIOEMU][0]
            run_count_label = (f"BioEmu ensemble members: {run_count}" if panel_size >= MIN_PANEL_SIZE_FOR_LONG_LABEL
                               else f"{run_count} BioEmu runs")   # narrow panels: shorter text
            axes.text(0.025, 0.985, run_count_label, transform=axes.transAxes,
                      fontsize=SMALL_FONT_SIZE, ha="left", va="top", color=PRIMARY_TEXT_COLOR, zorder=6)
        figure.text(panel_left / figure_width, (band_top - LETTER_FROM_TOP) / figure_height,
                    chr(ord(arguments.first_letter) + panel_number), fontsize=LETTER_FONT_SIZE,
                    fontweight="bold", color=PRIMARY_TEXT_COLOR, ha="left", va="top")
        figure.text((panel_left + panel_size / 2) / figure_width,
                    (panel_bottom + panel_size + TITLE_ABOVE_PANEL) / figure_height, title,
                    fontsize=TITLE_FONT_SIZE, color=PRIMARY_TEXT_COLOR, ha="center", va="bottom")

    legend_left = (SIDE_MARGIN + n_columns * panel_size + (n_columns - 1) * GAP_BETWEEN_PANELS
                   + GAP_BEFORE_LEGEND)
    draw_legend(figure, legend_left, figure_height - HEADER_HEIGHT - LEGEND_TOP_BELOW_HEADER,
                run_length_by_ensemble, lengths_are_shared, figure_width, figure_height)

    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    stem = (arguments.stem or "_".join(short_protein_name(p) for p in arguments.proteins)) + "_overlap_time"
    figure.savefig(arguments.out_dir / f"{stem}.pdf", facecolor=figure.get_facecolor())
    figure.savefig(arguments.out_dir / f"{stem}.png", facecolor=figure.get_facecolor(), dpi=arguments.dpi)
    figure.savefig(arguments.out_dir / f"{stem}.tiff", facecolor=figure.get_facecolor(), dpi=arguments.dpi,
                   pil_kwargs={"compression": "tiff_lzw"})
    print(f"wrote {arguments.out_dir / stem}.pdf / .png / .tiff")


if __name__ == "__main__":
    main()
