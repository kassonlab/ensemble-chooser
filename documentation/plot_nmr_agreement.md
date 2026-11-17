# `06_figures/plot_nmr_agreement.py`

## Summary

Plots how well each ensemble reproduces the experimental relaxation data, protein
by protein. The data come from `summary_stats.csv`, written by
`04_nmr_relaxation/6_summary_stats.py`.

The figure has one panel per observable (R1, R2, het-NOE):
- each protein contributes one dot per ensemble (BioEmu-initialized, AF3-initialized, single trajectory);
- a protein's three dots are joined by a thin grey line;
- a black bar marks each ensemble's median, with its value.

With no options the script draws Figure 3a–c.

## How it works

- **Jitter.** Dots are spread sideways by a small random jitter (seed 1), so
  overlapping proteins stay visible and the figure is reproducible.
- **Missing ensembles.** Proteins without all three ensembles are left out of a
  panel.
- **Print size.** The figure is drawn at its printed size: 7 in wide for three
  panels, with text of at least 8 pt. With fewer panels, each panel keeps its
  width and the figure becomes narrower.
- **RMSD.** RMSD has the units of each observable. With `--metric rmsd` the
  panels therefore get their own y axes, and the units appear in the panel titles.
- **Output.** SVG, PNG, PDF and TIFF (PNG and TIFF at 600 dpi), named
  `paired_methods` plus the selection.

| Option | Meaning |
|---|---|
| `--proteins` | UniProt IDs to include (default: all) |
| `--observables` | any of R1, R2, NOE; one panel each (default: all three) |
| `--metric` | `pearson_r` (default), `rmsd`, `rmsd_over_sigma`, `r2_one_to_one` |
| `--first-letter` | letter of the first panel (default `a`) |
| `--stem`, `--summary-table`, `--out-dir` | output name, input table, output folder |

## How to run

```bash
python 06_figures/plot_nmr_agreement.py                         # Figure 3a-c
python 06_figures/plot_nmr_agreement.py --metric rmsd_over_sigma
python 06_figures/plot_nmr_agreement.py --observables R2 --proteins O30195 P00282 Q04773 Q14524 Q15046
```

## Ported from

`NMR_analysis/scripts/12_plot_paired_methods.py`. The drawing is unchanged. The
changes:
- new options for proteins, observables and metric;
- narrower figures when fewer panels are drawn;
- the script is self-contained.

## Verification

- The default call is pixel-identical to the published Figure 3a–c PNG.
- The RMSD, single-observable and 5-protein figures were checked by eye.
