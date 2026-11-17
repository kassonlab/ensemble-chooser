# `06_figures/plot_nmr_contrast.py`

## Summary

Asks whether the two multi-run ensembles match experiment better than the single
1 µs trajectory. For every protein it plots

    d = (r_BioEmu + r_AF3) / 2 − r_long

from `04_nmr_relaxation/7_contrast_statistics.py`, with one panel per observable.

- **Proteins** are labelled by BMRB entry and sorted by d.
- **Colour:** dark means the ensembles had the higher Pearson r for that protein;
  green means the long trajectory did.
- **Bottom row:** the median d (diamond) with its bootstrap 95% interval.
- **Top-left corner:** the one-sided Wilcoxon p (H1: median d > 0), uncorrected.

With no options the script draws Figure 3d–f.

## How it works

- **All proteins:** the median, interval and p come from `ensemble_contrast.csv`,
  so the published numbers are drawn.
- **A protein subset (`--proteins`):** those numbers no longer apply, so they are
  recomputed for the subset exactly as step 7 does:
  - median of d;
  - percentile bootstrap with 10,000 resamples of the proteins, using one random
    generator with seed 0, run for R1, then R2, then NOE;
  - one-sided Wilcoxon signed-rank test.
- **Size:** the figure is drawn at its printed size, 7 in wide for three panels,
  with text of at least 8 pt. With fewer panels, each panel keeps its width and
  the figure gets narrower.
- **Output:** SVG, PNG, PDF and TIFF (PNG and TIFF at 600 dpi), named
  `ensemble_contrast` plus the selection.

| Option | Meaning |
|---|---|
| `--proteins` | UniProt IDs to include (default: all); statistics are then recomputed for the subset |
| `--observables` | any of R1, R2, NOE; one panel each (default: all three) |
| `--first-letter` | letter of the first panel (default `d`) |
| `--stem`, `--results-dir`, `--out-dir` | output name, input folder, output folder |

## How to run

```bash
python 06_figures/plot_nmr_contrast.py                                  # Figure 3d-f
python 06_figures/plot_nmr_contrast.py --observables NOE
python 06_figures/plot_nmr_contrast.py --proteins O30195 P00282 Q04773 Q14524 Q15046
```

## Ported from

`NMR_analysis/scripts/10_plot_ensemble_contrast.py`. The drawing is unchanged.
New in this version:
- the protein and observable selection;
- subset statistics;
- narrower figures for fewer panels;
- the script is self-contained.

## Verification

- The default call is pixel-identical to the published Figure 3d–f PNG.
- For a 5-protein subset, the printed p-values (0.312, 0.094, 0.156) match an
  independent recomputation.
- The single-observable figure was checked by eye.
