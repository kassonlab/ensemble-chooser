# `05_dropout/2_plateau.py`

## Summary

Step 2 of the dropout analysis. From step 1's draws, it finds n*, the number of
runs from which the agreement with experiment has settled. Figure 4 plots n*.

## How it works

1. **Tolerance.** The tolerance is the standard error of the all-runs Pearson r:

       SE(r) = (1 − r²) / √(n − 3)

   n is the number of residues compared. A change in r smaller than this is
   within the uncertainty of r itself.
2. **Fraction within tolerance.** At every subset size k, it computes the share
   of the 100 subsets whose r lies within that tolerance of the all-runs r. A
   subset with NaN r counts as outside.
3. **Plateau.** n* is the smallest k for which at least 95% of the subsets are
   within the tolerance, at k **and at every larger size**. The second condition
   makes it a plateau, not a crossing. `--plateau-fraction` changes the 95%. The
   same rule applied to the median r gives `plateau_N_median`, which is
   reported but not used in the paper.
4. **Outputs:**
   - Per protein, in `results/05_dropout/<UniProt>/`:
     - `convergence_summary.csv`: median, 10th–90th percentile and spread of r
       per size, plus the fraction within tolerance. These are the curves of
       Figure 4a–c.
     - `convergence_plateau.csv`: the all-runs r, tolerance and n* per
       ensemble and observable.
   - Across proteins, `results/05_dropout/plateau_strict_summary.csv`: n* of
     every protein, ensemble and observable. This is Figure 4d–f.

## How to run

```bash
python 05_dropout/2_plateau.py
```

## Ported from

The tolerance and plateau part of `NMR_analysis/scripts/7_convergence.py`, and
the cross-protein table formerly written by `7_convergence_plot.py
--summary-only`. The logic is unchanged.

## Verification

Run on step 1's draws for all ten proteins, it reproduces all 20 per-protein
tables and `plateau_strict_summary.csv` byte for byte.
