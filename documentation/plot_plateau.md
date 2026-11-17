# `06_figures/plot_plateau.py`

## Summary

Plots the plateau n* of every protein, comparing BioEmu-seeded with AF3-seeded MD.
n* is the smallest number of runs from which at least 95% of random subsets give
a Pearson r within one standard error of the all-runs r. It comes from
`results/05_dropout/plateau_strict_summary.csv`, written by
`05_dropout/2_plateau.py`.

There is one panel per observable. In each panel:
- each dot is one protein and ensemble;
- a grey line joins a protein's BioEmu and AF3 values;
- a bar marks each ensemble's median, with its value;
- a dashed line marks the AF3 ceiling: the AF3 ensemble has only 10 runs, so its
  n* cannot be larger.

With no options the script draws Figure 4d–f.

## How it works

- **Unsettled curves:** proteins whose curve never settles are left out of that
  panel and its median. A note in the panel says how many were left out.
- **Jitter:** dots are spread sideways by a fixed-seed jitter. The offsets are
  drawn for every protein in the table, so a protein keeps its position whatever
  subset is plotted.
- **Layout:** three observables use the paper's 7-inch layout. Fewer panels keep
  the same panel width, so the figure gets narrower.
- **Output:** PNG, PDF and TIFF (600 dpi), named `plateau_strict_summary`, with
  the selection added to the name.

| Option | Meaning |
|---|---|
| `--proteins` | UniProt IDs to include (default: all) |
| `--observables` | any of R1, R2, NOE, one panel each (default: all three) |
| `--first-letter` | letter of the first panel (default `d`) |
| `--stem`, `--summary-table`, `--out-dir` | output name, input table, output folder |

## How to run

```bash
python 06_figures/plot_plateau.py                         # Figure 4d-f
python 06_figures/plot_plateau.py --observables NOE
python 06_figures/plot_plateau.py --proteins O30195 P00282 Q04773 Q14524 Q15046
```

## Ported from

The summary part of `NMR_analysis/scripts/7_convergence_plot.py`. The drawing is
unchanged. The changes:
- **Selection options:** proteins and observables can be chosen.
- **AF3 ceiling:** now the largest AF3 run count among the shown proteins. The
  original took the last protein's count; both give 10.
- **Self-contained:** the script needs no shared modules.

## Verification

The default call is pixel-identical to the published Figure 4d–f PNG. The
single-observable and 5-protein figures were checked by eye.
