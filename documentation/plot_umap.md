# `06_figures/plot_umap.py`

## Summary

Draws UMAP maps of one or more proteins, one panel per protein, from the files
written by `03_conformational_sampling/3_umap.py`. Every dot is one snapshot:
- its **hue** shows the ensemble: blue for BioEmu-seeded MD, orange for
  AF3-seeded 100 ns, green for the 1 µs run;
- its **lightness** shows how far through its run the snapshot is (light is
  the start, dark is the end).

With no options it draws Figure 2a–b.

## How it works

- Within each ensemble, snapshots are drawn in time order, so the end of a run
  is never hidden under its start.
- Each panel shows its protein's BioEmu run count in a strip kept free at the
  top. Narrow panels use the shorter label "42 BioEmu runs".
- **Layout:** up to four panels per row, with more proteins wrapping onto
  further rows. The legend sits to the right of the first row. Panels are at
  most 2.6 in wide, so a single protein does not fill the whole page width.
- **Legend:** one colour bar per ensemble. If every chosen protein has the same
  run lengths, the bars end at the length ("100 ns", "1 µs"); otherwise they end
  at "end of run".
- **Print rules (ACS):** 177.8 mm page width, Nimbus Sans, text ≥ 8 pt.
- **Output:** PDF, plus PNG and TIFF at 600 dpi.

| Option | Meaning |
|---|---|
| `--proteins` | names as in the UMAP file names (`results/03_conformational_sampling/umap/<name>_umap.npz`); default `P04271_af3100 A4GCJ7` |
| `--titles` | panel titles (default: BMRB entry, else protein name) |
| `--first-letter` | letter of the first panel (default `a`) |
| `--stem` | output name (default: protein names joined by `_`), followed by `_overlap_time` |
| `--umap-dir`, `--out-dir`, `--dpi` | input folder, output folder (default `figures/`), raster resolution |

## How to run

```bash
python 06_figures/plot_umap.py                                   # Figure 2a-b
python 06_figures/plot_umap.py --proteins O30195
python 06_figures/plot_umap.py --proteins O30195 P00282 Q04773 Q14524 Q15046
```

## Ported from

`py_scripts/figure_overlap_time_panels.py`. The panel drawing is unchanged.
The changes:
- any number of proteins, with rows;
- the panel size cap;
- the short label for narrow panels;
- the "end of run" legend for mixed run lengths;
- it is self-contained.

## Verification

The default call is pixel-identical to the published Figure 2a–b PNG
(0 differing pixels). The 1-, 3- and 5-protein layouts were checked by eye.
