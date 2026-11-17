# `04_nmr_relaxation/3_average_ct.py`

## Summary

Step 3 of the NMR analysis. Averages the C(τ) of all runs of each ensemble:
BioEmu-seeded, AF3-seeded 100 ns, and AF3-seeded 1 µs. Averaging C(τ) first and
computing the spectral density afterwards is the correct way to treat an
ensemble of runs.

## How it works

- Runs are grouped by file stem (`bioemu`, `af3_ensemble`, `af3_long`).
- A run whose residue list differs from the first run's is skipped.
- If runs have different numbers of lags, all are cut to the shortest. Some
  O30195 BioEmu runs are 3 frames shorter, so its BioEmu average has 497 lags.
- **Output:** `averaged_ct/<stem>_avg_ct.npz`, holding the mean and standard
  deviation over runs, the residue numbers, the time step and the number of
  runs.

## How to run

```bash
python 04_nmr_relaxation/3_average_ct.py --protein O30195
```

## Ported from

`NMR_analysis/scripts/3_average_ct.py`. The logic is unchanged.

## Verification

For P61926 and O30195, the averages computed from the regenerated C(τ) files are
identical to the originals.
