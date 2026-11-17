# `05_dropout/1_convergence.py`

## Summary

Step 1 of the dropout (ensemble-size) analysis. It asks how the agreement with
experiment changes when an ensemble is built from fewer runs. It draws random
subsets of runs of every size and scores each subset against the experimental
R1, R2 and het-NOE.

## How it works

1. **Inputs**, from 04_nmr_relaxation, per protein:
   - the per-run C(t) of the BioEmu and AF3 100 ns ensembles;
   - the experimental rates;
   - the exchange flags;
   - τc, rounded to 0.01 ns.

   The 1 µs run is a single run, so it has nothing to vary.
2. **Spectral densities.** For every run, J(ω) is computed once with the step 5
   equations of 04: C(t)·exp(−t/τc), transformed at the five frequencies. All
   runs of both ensembles are cut to one common number of lags, the shortest
   run's, so every subset uses the same integration window.
3. **Subsets.** For every subset size k from N down to 1:
   - **Drawing:** 100 subsets of k distinct runs are drawn. k = N is evaluated
     once, with all runs.
   - **Rates:** a subset's rates come from the mean of its runs' J(ω). This
     equals averaging C(t) first, because the transform is linear.
   - **Score:** the score is Pearson r, RMSD and RMSD/σ against experiment.
     Exchange-flagged residues are left out of R2, as in 04's step 6.
4. **Random numbers.** Each ensemble has its own stream, seeded with
   (0, crc32 of the label `bioemu` or `AF3`). The protein is **not** part of the
   seed. Proteins with the same number of runs therefore draw the same sequence
   of subsets, as positions in their run lists; this is how the published
   numbers were made.
5. **Self-check.** With all runs pooled, the rates must equal 04's step 5
   results. The script prints PASS or FAIL and never stops. O30195's AF3
   ensemble prints FAIL, because the shared lag window (497 lags) is shorter
   than the 500 lags 04 used for it.
6. **Output.** `results/05_dropout/<UniProt>/convergence.csv` has one row per
   draw and observable. Scores are written at full precision so that step 2
   reproduces the published tables exactly.

## How to run

```bash
python 05_dropout/1_convergence.py                       # all ten proteins (about 1 minute)
python 05_dropout/1_convergence.py --proteins O30195
```

## Ported from

`NMR_analysis/scripts/7_convergence.py`. The subset drawing and scoring are
unchanged, and τc is read from 04's step 4 output. The tolerance and plateau
part of the original moved to step 2.

## Verification

Steps 1 and 2 together, run on the original inputs of all ten proteins, reproduce
every published `convergence_summary.csv`, `convergence_plateau.csv` and
`plateau_strict_summary.csv` byte for byte.
