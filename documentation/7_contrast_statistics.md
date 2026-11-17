# `04_nmr_relaxation/7_contrast_statistics.py`

## Summary

Step 7 of the NMR analysis. Asks, separately for R1, R2 and het-NOE: do the two
multi-run ensembles (BioEmu-seeded and AF3-seeded, 100 ns) reproduce experiment
better than the single 1 µs trajectory? These are the numbers behind Figure 3d–f.

## How it works

1. **Contrast per protein.** From the Pearson r values of step 6, each protein
   gets one contrast:

       d = (r_BioEmu + r_AF3) / 2 − r_long

   d > 0 means the ensembles beat the long trajectory for that protein. Each
   protein counts once. A protein missing any ensemble is left out.
2. **Statistics per observable:**
   - the median and mean of d, and how many proteins have d > 0 and d < 0;
   - a one-sided Wilcoxon signed-rank test, H1: median d > 0. scipy picks the
     exact distribution for small samples;
   - the rank-biserial correlation, an effect size between −1 and 1;
   - a percentile-bootstrap 95% interval of the median d, from 10,000
     resamples of the proteins with seed 0;
   - Holm-corrected p-values across the three observables (`p_holm`).
3. **Outputs:**
   - `ensemble_contrast.csv`: one row per observable;
   - `ensemble_contrast_per_protein.csv`: the d values.

Figure 3d–f prints the uncorrected one-sided p (`p_one_sided`) and draws the
median d with its bootstrap interval.

## How to run

```bash
python 04_nmr_relaxation/7_contrast_statistics.py
```

## Ported from

`NMR_analysis/scripts/9_ensemble_contrast.py`. The logic is unchanged.

## Verification

Run on the `summary_stats.csv` from step 6, it reproduces both published tables
byte for byte.
