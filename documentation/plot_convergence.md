# `06_figures/plot_convergence.py`

## Summary

Plots how agreement with experiment (Pearson r) changes with the number of runs
pooled, from the tables of `05_dropout`. The figure has one row per protein and
one panel per observable. For each ensemble (BioEmu-seeded in blue, AF3-seeded
100 ns in orange), each panel shows:
- **solid line:** the median r over the 100 random subsets of that many runs;
- **shaded band:** the 10th–90th percentile of those subsets;
- **dotted line:** r with all runs pooled;
- **hollow circle:** the plateau n*, the number of runs from which at least 95%
  of subsets stay within one standard error of the all-runs r.

With no options the script draws Figure 4a–c (O30195).

## How it works

- **Data.** It reads `results/05_dropout/<UniProt>/convergence_summary.csv` and
  `convergence_plateau.csv`; nothing is recomputed.
- **Layout.** A single protein with all three observables uses the paper's
  7-inch layout. Other selections keep the same panel size and spacing.
  - With several proteins, each row's y-axis label names the protein and its
    BMRB entry.
  - Panels in a row share the y axis.
- **Output.** PNG, PDF and TIFF (600 dpi).

| Option | Meaning |
|---|---|
| `--proteins` | UniProt IDs, one row each (default `O30195`) |
| `--observables` | any of R1, R2, NOE; one panel each (default: all three) |
| `--first-letter` | letter of the first panel (default `a`) |
| `--stem`, `--dropout-dir`, `--out-dir` | output name (default `<proteins>_convergence`), input folder, output folder |

## How to run

```bash
python 06_figures/plot_convergence.py                          # Figure 4a-c
python 06_figures/plot_convergence.py --proteins A4GCJ7
python 06_figures/plot_convergence.py --proteins O30195 P00282 Q04773 --observables R2 NOE
```

## Ported from

`NMR_analysis/scripts/7_convergence_plot.py`, the per-protein part. The drawing
is unchanged. The changes are:
- several proteins and an observable selection;
- the style is set plainly: Nimbus Sans registered, Matplotlib defaults, print
  settings;
- the script is self-contained.

## Verification

The default call is pixel-identical to the published Figure 4a–c PNG. The
single-protein and three-protein layouts were checked by eye.
