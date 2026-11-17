# `06_figures/plot_overlap.py`

## Summary

Plots the overlap between ensembles computed by
`03_conformational_sampling/2_overlap.py`. It draws one panel per pair of
ensembles, and each point is one protein, labelled by its BMRB entry:
- **x** is the fraction of A's snapshots that lie within 3 Å backbone RMSD of a
  snapshot of B;
- **y** is the same fraction with A and B swapped;
- **bars** are the resampling intervals (90%).

A point's distance from the dotted diagonal is the asymmetry. Above the
diagonal, B sits inside what A explored; below it, A sits inside what B
explored. With no options, the script draws Figure 2c–e.

## How it works

- **Labels.** Each label is placed at the closest free spot around its point,
  avoiding points, bars and other labels. Proteins whose points coincide at print
  size share one label (e.g. "15562, 19993"). Labels placed far from their point
  get a leader line.
- **Highlighting.** Chosen proteins can be drawn in a highlight colour on chosen
  panels. The paper highlights BMRB 16907, 18477 and 15923 on the first panel.
- **Panel size.** Panels keep the size they have in the paper's three-panel
  figure. With fewer panels the figure is narrower.
- **Output.** PDF, PNG and TIFF (600 dpi), named
  `asymmetry_bootstrap_panels_<tag>_pub_fraction`. When a subset is chosen, the
  pairs and proteins are added to the name.

| Option | Meaning |
|---|---|
| `--proteins` | proteins to plot, by UniProt ID or BMRB entry (default: all in the table) |
| `--pairs` | any of `af3_1us`, `bioemu_af3`, `bioemu_1us` (default: all three) |
| `--frame-set`, `--resample`, `--subsample-size`, `--rmsd-cutoff` | which table of `2_overlap.py` to draw (default: 2000-snapshot set, bootstrap, 3 Å) |
| `--highlight`, `--highlight-panels`, `--highlight-color` | proteins to highlight and where |
| `--first-letter` | panel letters (default: none, as in the file used for Figure 2c–e) |
| `--stem`, `--results-dir`, `--out-dir`, `--dpi` | output name, input folder, output folder, raster resolution |

## How to run

```bash
python 06_figures/plot_overlap.py                                                          # Figure 2c-e
python 06_figures/plot_overlap.py --frame-set matched --resample subsample --first-letter a   # SI figure
python 06_figures/plot_overlap.py --proteins O30195 P00282 Q04773 Q14524 Q15046
python 06_figures/plot_overlap.py --pairs bioemu_af3
```

## Ported from

`py_scripts/figure_asymmetry_bootstrap.py`, the plotting part. The drawing and
label placement are unchanged. New are the protein and pair selection, the
derived output names, and the fact that the script is self-contained.

## Verification

- The default call is pixel-identical to the published Figure 2c–e PNG.
- The SI call is pixel-identical to the published SI PNG.
- The 5-protein and single-pair figures were checked by eye.
