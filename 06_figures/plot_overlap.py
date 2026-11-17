"""Overlap between ensembles (from 03_conformational_sampling/2_overlap.py): one panel per pair
of ensembles, each point one protein, x = fraction of A's snapshots within 3 A of B, y = the
reverse, with resampling intervals; distance from the diagonal is the asymmetry.

Input:  results/03_conformational_sampling/coverage_bootstrap/asymmetry_bootstrap_<tag>.csv
Output: figures/asymmetry_bootstrap_panels_<tag>_pub_fraction[_<selection>].{pdf,png,tiff}

Usage:
    python 06_figures/plot_overlap.py                                                    # Figure 2c-e
    python 06_figures/plot_overlap.py --frame-set matched --resample subsample --first-letter a   # SI figure
    python 06_figures/plot_overlap.py --proteins O30195 P00282 Q04773 Q14524 Q15046
    python 06_figures/plot_overlap.py --pairs bioemu_af3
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
from matplotlib.transforms import Bbox  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS_DIR = REPOSITORY_ROOT / 'results' / '03_conformational_sampling' / 'coverage_bootstrap'
DEFAULT_OUT_DIR = REPOSITORY_ROOT / 'figures'

# The three ensembles, by the name of their simulation folder, and how panels name them.
BIOEMU, AF3_100NS, AF3_1US = 'bioemu_sim', 'alphafold_sim', '1micro'
ENSEMBLE_NAME_IN_WORDS = {BIOEMU: 'BioEmu ensemble', AF3_100NS: 'AF3 ensemble', AF3_1US: '1 µs trajectory'}

# The pairs compared, (A, B), in panel order: x is A -> B, y is B -> A.
ENSEMBLE_PAIRS = {'af3_1us': (AF3_100NS, AF3_1US), 'bioemu_af3': (BIOEMU, AF3_100NS),
                  'bioemu_1us': (BIOEMU, AF3_1US)}
PAIR_PANEL_ORDER = tuple(ENSEMBLE_PAIRS)

# Colours of everything that is not data.
BACKGROUND_COLOR = 'white'
PRIMARY_TEXT_COLOR = '#1A1A1A'
SECONDARY_TEXT_COLOR = '#5B6166'

# ACS print rules: figures at most 7 in (177.8 mm) wide, text >= 8 pt, lines >= 0.5 pt.
ACS_FIGURE_WIDTH_MM = 177.8
MIN_LINE_WIDTH_PT = 0.5
URW_FONT_FOLDER = Path('/usr/share/fonts/urw-base35')   # Nimbus Sans (Helvetica clone)


def apply_print_style():
    """Use Nimbus Sans (if installed) and 0.5 pt axis lines; editable text in PDFs."""
    font_family = 'DejaVu Sans'
    font_paths = [URW_FONT_FOLDER / name for name in ('NimbusSans-Regular.otf', 'NimbusSans-Bold.otf')]
    if all(path.exists() for path in font_paths):
        for path in font_paths:
            font_manager.fontManager.addfont(str(path))
        font_family = 'Nimbus Sans'
    plt.rcParams.update({'font.family': font_family, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'axes.linewidth': MIN_LINE_WIDTH_PT, 'xtick.major.width': MIN_LINE_WIDTH_PT,
                         'ytick.major.width': MIN_LINE_WIDTH_PT})


def results_file_tag(rmsd_cutoff_angstrom, frame_set, resampling, subsample_size):
    """How 2_overlap.py names its tables, e.g. "3A_umap2000" or "3A_matched_bioemusub10"."""
    tag = f"{rmsd_cutoff_angstrom:g}A_{'umap2000' if frame_set == 'umap' else 'matched'}"
    if resampling == 'subsample':
        tag += f'_bioemusub{subsample_size}'
    return tag


def short_protein_name(results_name):
    """"P04271_af3100" -> "P04271" (the historical name of P04271's files)."""
    return results_name.replace('_af3100', '')

# ---------------------------------------------------------------------------
# Layout, in inches at the printed size
# ---------------------------------------------------------------------------
INCHES_PER_MM = 1 / 25.4
FIGURE_WIDTH_MM = ACS_FIGURE_WIDTH_MM
# Every panel needs room on its left for its two-line y-axis title, so the gap
# between panels equals the left margin.
LEFT_PADDING = 0.52
RIGHT_PADDING = 0.06
TOP_PADDING = 0.44        # room for the two-line panel titles
BOTTOM_PADDING = 0.48     # room for the x-axis titles: 0.36, plus 0.12 for their second line
TITLE_ABOVE_PANEL = 0.10
LETTER_FROM_TOP = 0.03    # as in plot_umap.py, so stacked letters align
LETTER_RIGHT_OF_BLOCK = 0.06

# Font sizes in points (JACS Au asks for at least 8 pt).
TITLE_FONT_SIZE = 9
AXIS_TITLE_FONT_SIZE = 8
TICK_FONT_SIZE = 8
LETTER_FONT_SIZE = 10
POINT_LABEL_FONT_SIZE = 8

# Colours and line widths.
POINT_COLOR = '#2a78d6'
BAR_COLOR = '#8DB4E8'                 # bars of points that are not highlighted
DEFAULT_HIGHLIGHT_COLOR = '#C8366B'
DIAGONAL_COLOR = '#8A9095'
AXIS_LINE_COLOR = '#3A3F44'
LEADER_LINE_COLOR = '#9AA0A5'         # line from a far-placed label to its point
LEADER_LINE_WIDTH = MIN_LINE_WIDTH_PT
BAR_LINE_WIDTH = 0.6
POINT_AREA_PT2 = 12

# Highlight used in the paper: three proteins on the first panel.
PAPER_HIGHLIGHT_BMRB = ('16907', '18477', '15923')
PAPER_HIGHLIGHT_PANELS = ('af3_1us',)

# Points closer than this (in data units) on both axes share one label.
SHARED_LABEL_DISTANCE = 0.035

# Candidate label positions around a point, searched ring by ring outwards.
# Within a ring, directly right or left of the point comes first and diagonals
# last: a label level with its point reads as attached to it, a diagonal one
# can read as its neighbour's.
LABEL_ANGLES_RADIANS = np.radians([0, 180, 15, -15, 165, -165, 90, -90, 35, -35, 145, -145,
                                   60, -60, 120, -120])
LABEL_RING_RADII_PT = (5, 9, 14, 20, 27, 35, 45, 58)
# Labels placed beyond this ring get a leader line to their point.
LEADER_FROM_RING_PT = 6
# Radius, in points, of the region around each point that labels avoid.
POINT_KEEP_OUT_PT = 3.0

# Output resolution of the PNG and TIFF.
DEFAULT_DPI = 600

# The CSV columns that hold a panel's point and bars, in the order
# (x, x low, x high, y, y low, y high).
POINT_AND_INTERVAL_COLUMNS = ('A_to_B', 'A_to_B_ci90_lo', 'A_to_B_ci90_hi',
                              'B_to_A', 'B_to_A_ci90_lo', 'B_to_A_ci90_hi')


def read_panel_rows(csv_path, wanted_proteins=None):
    """Points and bars of every panel, in the order of the CSV.

    Args:
        wanted_proteins: Keep only these proteins, named by UniProt ID or BMRB
            entry (None keeps every protein).

    Returns:
        {pair key: [(label, x, x low, x high, y, y low, y high), ...]}
    """
    rows_by_pair = {pair_key: [] for pair_key in PAIR_PANEL_ORDER}
    with open(csv_path) as handle:
        for row in csv.DictReader(handle):
            if wanted_proteins and not ({short_protein_name(row['protein']), row['bmrb']} & wanted_proteins):
                continue
            values = tuple(float(row[column]) for column in POINT_AND_INTERVAL_COLUMNS)
            rows_by_pair[row['pair']].append((row['bmrb'],) + values)
    return rows_by_pair


def axis_title(source_ensemble: str, target_ensemble: str) -> str:
    """Axis title for "fraction of source's frames within 3 A of target".

    Written on two lines, because one line does not fit the printed panel.
    """
    return (f'Fraction: {ENSEMBLE_NAME_IN_WORDS[source_ensemble]}\n'
            f'within {ENSEMBLE_NAME_IN_WORDS[target_ensemble]}')


def merge_coinciding_points(points):
    """Give proteins whose points coincide at print size one shared label.

    Several proteins sit at (0, 0) or (1, 1); separate labels for them cannot
    all fit next to what is effectively one dot.

    Args:
        points: List of (label, x, y).

    Returns:
        List of (comma-separated labels, mean x, mean y), one per group.
        Numeric labels (BMRB entries) sort as numbers, others as text.
    """
    groups = []
    for label, x_value, y_value in sorted(points, key=lambda point: (point[1], point[2])):
        for group in groups:
            if any(abs(x_value - group_x) < SHARED_LABEL_DISTANCE
                   and abs(y_value - group_y) < SHARED_LABEL_DISTANCE
                   for _, group_x, group_y in group):
                group.append((label, x_value, y_value))
                break
        else:
            groups.append([(label, x_value, y_value)])

    def sort_key(label):
        return (0, int(label), '') if label.isdigit() else (1, 0, label)

    return [(', '.join(sorted((label for label, _, _ in group), key=sort_key)),
             float(np.mean([x_value for _, x_value, _ in group])),
             float(np.mean([y_value for _, _, y_value in group])))
            for group in groups]


def place_point_labels(figure, axes, points, obstacles=(), highlight=frozenset(),
                       highlight_color=None) -> None:
    """Place every label at the closest free spot around its point.

    Search ring by ring across ALL labels, not label by label: every label gets
    a chance at the spot right beside its own point before any label may move
    further out. (Label by label, a crowded label searching outward could take
    a neighbour's spot, pushing that one out too and crossing leader lines.)
    Within a ring, long (merged) labels and labels in crowded areas choose
    first, because they fit the fewest places. Points, bars and labels already
    placed are obstacles. A label that fits nowhere is placed at a default
    offset and reported, rather than dropped.

    Args:
        figure, axes: Where to draw.
        points: List of (label, x, y).
        obstacles: Artists that labels must not cover (the bars).
        highlight: Labels to draw in highlight_color.
        highlight_color: Colour of highlighted labels and their leader lines.
    """
    figure.canvas.draw()
    axes_box = axes.get_window_extent()
    occupied = [obstacle.get_window_extent() for obstacle in obstacles]
    for _, x_value, y_value in points:
        x_pixel, y_pixel = axes.transData.transform((x_value, y_value))
        radius_pixel = POINT_KEEP_OUT_PT * figure.dpi / 72
        occupied.append(Bbox([[x_pixel - radius_pixel, y_pixel - radius_pixel],
                              [x_pixel + radius_pixel, y_pixel + radius_pixel]]))

    labels = merge_coinciding_points(points)
    labels_in_order = sorted(
        labels, key=lambda label: (-len(label[0]),
                                   -sum(abs(label[1] - other[1]) + abs(label[2] - other[2]) < 0.15
                                        for other in labels)))

    def is_highlighted(label_text):
        # A merged label is coloured only if every protein in it is
        # highlighted, so no protein is highlighted by association.
        names = [name.strip() for name in label_text.split(',')]
        return bool(highlight) and all(name in highlight for name in names)

    def draw_label(label_text, x_value, y_value, x_offset, y_offset, with_leader):
        # Anchor the text on the side facing the point, so every direction
        # leaves the same gap.
        horizontal = 'left' if x_offset > 1 else 'right' if x_offset < -1 else 'center'
        vertical = 'bottom' if y_offset > 1 else 'top' if y_offset < -1 else 'center'
        highlighted = is_highlighted(label_text)
        leader_style = dict(arrowstyle='-', lw=LEADER_LINE_WIDTH,
                            color=highlight_color if highlighted else LEADER_LINE_COLOR,
                            shrinkA=0.5, shrinkB=2.2)
        return axes.annotate(label_text, (x_value, y_value), textcoords='offset points',
                             xytext=(x_offset, y_offset), fontsize=POINT_LABEL_FONT_SIZE,
                             color=highlight_color if highlighted else SECONDARY_TEXT_COLOR,
                             linespacing=1.1, ha=horizontal, va=vertical, zorder=5,
                             arrowprops=leader_style if with_leader else None)

    for label_text, _, _ in labels:
        names = [name.strip() for name in label_text.split(',')]
        if len(names) > 1 and any(name in highlight for name in names) \
                and not is_highlighted(label_text):
            print(f'  label "{label_text}": shares a point with non-highlighted proteins, '
                  f'drawn in grey', file=sys.stderr)

    pending = list(labels_in_order)
    for ring_radius in LABEL_RING_RADII_PT:
        not_yet_placed = []
        for label_text, x_value, y_value in pending:
            for angle in LABEL_ANGLES_RADIANS:
                x_offset, y_offset = ring_radius * np.cos(angle), ring_radius * np.sin(angle)
                trial = draw_label(label_text, x_value, y_value, x_offset, y_offset,
                                   with_leader=False)
                figure.canvas.draw()
                label_box = trial.get_window_extent()
                inside_axes = (label_box.x0 >= axes_box.x0 and label_box.x1 <= axes_box.x1 + 4
                               and label_box.y0 >= axes_box.y0 and label_box.y1 <= axes_box.y1 + 4)
                trial.remove()
                if inside_axes and not any(label_box.overlaps(box) for box in occupied):
                    occupied.append(label_box.expanded(1.05, 1.15))
                    # Beyond the first ring a label is no longer obviously next
                    # to its point, so a leader line shows which one it labels.
                    draw_label(label_text, x_value, y_value, x_offset, y_offset,
                               with_leader=ring_radius > LEADER_FROM_RING_PT)
                    break
            else:
                not_yet_placed.append((label_text, x_value, y_value))
        pending = not_yet_placed

    for label_text, x_value, y_value in pending:
        print(f'  label {label_text}: no free position, placed at default', file=sys.stderr)
        axes.annotate(label_text, (x_value, y_value), textcoords='offset points', xytext=(4, 2),
                      fontsize=POINT_LABEL_FONT_SIZE,
                      color=highlight_color if is_highlighted(label_text) else SECONDARY_TEXT_COLOR,
                      linespacing=1.1, zorder=5)


def draw_pair_panel(figure, axes, rows, ensemble_a, ensemble_b, highlight,
                    highlight_color) -> None:
    """One pair's scatter: points with interval bars, diagonal, axes, labels.

    Args:
        rows: List of (label, x, x low, x high, y, y low, y high).
        ensemble_a, ensemble_b: The pair; x is A -> B and y is B -> A.
        highlight: Labels drawn in highlight_color on this panel.
    """
    axes.set_facecolor(BACKGROUND_COLOR)
    # The y = x line, dotted so it reads as a guide rather than data.
    axes.plot([0, 1], [0, 1], color=DIAGONAL_COLOR, lw=0.8, ls=(0, (1, 2)), zorder=1)

    bar_lines = []
    for label, x_value, x_low, x_high, y_value, y_low, y_high in rows:
        highlighted = label in highlight
        point_color = highlight_color if highlighted else POINT_COLOR
        # Bars are drawn as plain line segments rather than errorbar(): for
        # "X -> resampled ensemble" the interval can lie entirely below the
        # point, which errorbar() cannot draw.
        for segment_x, segment_y in (([x_low, x_high], [y_value, y_value]),
                                     ([x_value, x_value], [y_low, y_high])):
            bar_lines += axes.plot(segment_x, segment_y,
                                   color=point_color if highlighted else BAR_COLOR,
                                   lw=BAR_LINE_WIDTH, solid_capstyle='butt', zorder=3)
        axes.scatter(x_value, y_value, s=POINT_AREA_PT2, c=point_color, lw=0, alpha=0.95,
                     zorder=4)

    axes.set_xlim(-0.04, 1.06)
    axes.set_ylim(-0.04, 1.06)
    axes.set_xticks([0, 0.5, 1])
    axes.set_yticks([0, 0.5, 1])
    axes.set_xticklabels(['0', '0.5', '1'])
    axes.set_yticklabels(['0', '0.5', '1'])
    axes.set_aspect('equal')
    axes.set_xlabel(axis_title(ensemble_a, ensemble_b), fontsize=AXIS_TITLE_FONT_SIZE,
                    color=PRIMARY_TEXT_COLOR, labelpad=2)
    axes.set_ylabel(axis_title(ensemble_b, ensemble_a), fontsize=AXIS_TITLE_FONT_SIZE,
                    color=PRIMARY_TEXT_COLOR, labelpad=2)
    axes.tick_params(labelsize=TICK_FONT_SIZE, color=AXIS_LINE_COLOR,
                     labelcolor=SECONDARY_TEXT_COLOR, length=2, pad=1.5)
    for side in ('top', 'right'):
        axes.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        axes.spines[side].set_color(AXIS_LINE_COLOR)
    # Every bar segment is an obstacle, so no label is placed across a bar.
    place_point_labels(figure, axes, [(label, x_value, y_value)
                                      for label, x_value, _, _, y_value, _, _ in rows],
                       obstacles=bar_lines, highlight=highlight,
                       highlight_color=highlight_color)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--proteins', nargs='+',
                        help='proteins to plot, by UniProt ID or BMRB entry (default: every protein)')
    parser.add_argument('--pairs', nargs='+', choices=PAIR_PANEL_ORDER, default=list(PAIR_PANEL_ORDER),
                        help='ensemble pairs to draw, one panel each (default: all three)')
    parser.add_argument('--frame-set', choices=('umap', 'matched'), default='umap',
                        help='which results of 2_overlap.py to draw (default: umap)')
    parser.add_argument('--resample', choices=('bootstrap', 'subsample'), default='bootstrap',
                        help='resampling of the results to draw (default: bootstrap)')
    parser.add_argument('--subsample-size', type=int, default=10, help='BioEmu runs per draw (subsample only)')
    parser.add_argument('--rmsd-cutoff', type=float, default=3.0, help='overlap cutoff of the results, Angstrom')
    parser.add_argument('--highlight', nargs='*', default=list(PAPER_HIGHLIGHT_BMRB), metavar='BMRB',
                        help='BMRB entries to highlight (default: the paper\'s three); give the option '
                             'with no entries to highlight none')
    parser.add_argument('--highlight-panels', nargs='+', default=list(PAPER_HIGHLIGHT_PANELS),
                        choices=PAIR_PANEL_ORDER, help='panels the highlight applies to (default: af3_1us)')
    parser.add_argument('--highlight-color', default=DEFAULT_HIGHLIGHT_COLOR)
    parser.add_argument('--first-letter', default=None,
                        help='letter of the first panel (e.g. c gives c, d, e); default: no letters, '
                             'as in the file used for Figure 2c-e')
    parser.add_argument('--stem', help='output file stem (default: derived from the selection)')
    parser.add_argument('--results-dir', type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument('--out-dir', type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument('--dpi', type=int, default=DEFAULT_DPI, help='resolution of the PNG and TIFF')
    arguments = parser.parse_args()

    apply_print_style()
    tag = results_file_tag(arguments.rmsd_cutoff, arguments.frame_set, arguments.resample,
                           arguments.subsample_size)
    csv_path = arguments.results_dir / f'asymmetry_bootstrap_{tag}.csv'
    if not csv_path.exists():
        sys.exit(f'no results at {csv_path}; run 03_conformational_sampling/2_overlap.py')
    wanted_proteins = set(arguments.proteins) if arguments.proteins else None
    rows_by_pair = read_panel_rows(csv_path, wanted_proteins)
    if not any(rows_by_pair.values()):
        sys.exit(f'none of {arguments.proteins} is in {csv_path.name}')
    pairs = [pair for pair in PAIR_PANEL_ORDER if pair in arguments.pairs]   # keep panel order

    # Panels keep the size they have in the paper's three-panel figure; with
    # fewer panels the figure is narrower.
    full_width = FIGURE_WIDTH_MM * INCHES_PER_MM
    panel_size = (full_width - 3 * LEFT_PADDING - RIGHT_PADDING) / 3
    figure_width = full_width if len(pairs) == 3 else len(pairs) * (LEFT_PADDING + panel_size) + RIGHT_PADDING
    figure_height = BOTTOM_PADDING + panel_size + TOP_PADDING
    figure = plt.figure(figsize=(figure_width, figure_height))
    figure.patch.set_facecolor(BACKGROUND_COLOR)

    for panel_number, pair_key in enumerate(pairs):
        ensemble_a, ensemble_b = ENSEMBLE_PAIRS[pair_key]
        panel_left = LEFT_PADDING + panel_number * (panel_size + LEFT_PADDING)
        axes = figure.add_axes((panel_left / figure_width, BOTTOM_PADDING / figure_height,
                                panel_size / figure_width, panel_size / figure_height))
        highlight = frozenset(arguments.highlight) if pair_key in arguments.highlight_panels else frozenset()
        draw_pair_panel(figure, axes, rows_by_pair[pair_key], ensemble_a, ensemble_b,
                        highlight, arguments.highlight_color)

        if arguments.first_letter:
            # Journal style: the letter sits at the top-left corner of the
            # panel's block (y-axis title included), top-aligned to the figure edge.
            figure.text((panel_left - LEFT_PADDING + LETTER_RIGHT_OF_BLOCK) / figure_width,
                        (figure_height - LETTER_FROM_TOP) / figure_height,
                        chr(ord(arguments.first_letter) + panel_number), fontsize=LETTER_FONT_SIZE,
                        fontweight='bold', color=PRIMARY_TEXT_COLOR, ha='left', va='top')
        title = (f'{ENSEMBLE_NAME_IN_WORDS[ensemble_a]}  ↔\n'
                 f'{ENSEMBLE_NAME_IN_WORDS[ensemble_b]}')
        figure.text((panel_left + panel_size / 2) / figure_width,
                    (BOTTOM_PADDING + panel_size + TITLE_ABOVE_PANEL) / figure_height, title,
                    linespacing=1.2, fontsize=TITLE_FONT_SIZE, color=PRIMARY_TEXT_COLOR,
                    ha='center', va='bottom')

    # The full selection keeps the published file name; a subset says what it shows.
    stem = arguments.stem or f'asymmetry_bootstrap_panels_{tag}_pub_fraction'
    if not arguments.stem and len(pairs) < 3:
        stem += '_' + '_'.join(pairs)
    if not arguments.stem and arguments.proteins:
        stem += '_' + '_'.join(arguments.proteins)
    arguments.out_dir.mkdir(parents=True, exist_ok=True)
    output_path = arguments.out_dir / stem
    figure.savefig(f'{output_path}.pdf', facecolor=BACKGROUND_COLOR)
    figure.savefig(f'{output_path}.png', facecolor=BACKGROUND_COLOR, dpi=arguments.dpi)
    figure.savefig(f'{output_path}.tiff', facecolor=BACKGROUND_COLOR, dpi=arguments.dpi,
                   pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(figure)
    print(f'wrote {output_path}.pdf / .png / .tiff from {csv_path.name}')


if __name__ == '__main__':
    main()
