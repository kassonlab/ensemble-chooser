# `04_nmr_relaxation/6_summary_stats.py`

## Summary

Step 6 of the NMR analysis. Measures how well each ensemble reproduces the
experimental relaxation data, for every protein, ensemble and observable (R1,
R2, het-NOE). It writes `summary_stats.csv`, which Figure 3a–c plots and step 7
uses.

## How it works

1. **Pair the residues.** For each protein, the calculated rates (step 5) and
   the experimental rates (step 0) are paired by residue number. A residue is
   kept only if both values are finite.
2. **Drop exchange-broadened R2.** The experimental R2 of residues that step 4
   flagged as exchange-broadened is left out. The MD C(t) covers only 50 ns, so
   it cannot contain exchange (µs–ms), and calculated R2 is exchange-free by
   construction. R1 and het-NOE keep every residue.
3. **Compute the statistics:**

   | Column | Meaning |
   |---|---|
   | `pearson_r` | correlation across residues: does the ensemble reproduce the profile along the sequence? |
   | `rmsd` | root-mean-square difference, in the observable's units |
   | `rmsd_over_sigma` | rmsd divided by the standard deviation of the experimental values |
   | `r2_one_to_one` | 1 − rmsd_over_sigma²: R² about the line y = x, which also rewards getting the absolute values right |

   Fewer than three paired residues give NaN. An ensemble without a rates file
   gets NaN with 0 residues.
4. **Write the table.** `summary_stats.csv` has one row per protein × ensemble ×
   observable (90 rows). The `tau_c_ns` column is step 4's τc, rounded to
   0.01 ns, and `MHz` is the spectrometer field.

## How to run

```bash
python 04_nmr_relaxation/6_summary_stats.py                         # from the committed results
python 04_nmr_relaxation/6_summary_stats.py --nmr-data-dir data/nmr  # after re-running steps 0-5
```

## Ported from

The statistics part of `NMR_analysis/scripts/6_visualize.py`. The logic is
unchanged; the per-protein figures of that script are not part of the paper and
were not ported.

## Verification

Run on the committed per-protein files, it reproduces the published
`summary_stats.csv` byte for byte.
