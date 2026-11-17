# `04_nmr_relaxation/2_compute_ct.py`

## Summary

Step 2 of the NMR analysis. Computes, for every residue of every run, the
orientational correlation function of its N–H bond:

    C(τ) = < P2( v(t) · v(t+τ) ) >_t,   P2(x) = (3x² − 1)/2

C(0) = 1, and C(τ) decays towards the residue's order parameter S² as the bond
loses memory of its orientation.

## How it works

- C(τ) is computed directly, lag by lag, averaging over every time origin t of
  the run.
- The longest lag is half the run, capped at 50 ns. With the cap, the 1 µs run
  gives a C(τ) as long as a 100 ns run's, but averaged over many more time
  origins.
- `--max-frames STEM=N` uses only the first N frames of one ensemble's runs.
  P04271's AF3 runs are 1 µs long, and only their first 100 ns (1001 frames)
  were used.
- **Input:** `nh_vectors/`, from step 1.
- **Output:** `correlation_functions/<run>_ct.npz`, holding `ct` (lags ×
  residues), the residue numbers, the time step and the frames used.

## How to run

```bash
python 04_nmr_relaxation/2_compute_ct.py --protein O30195
python 04_nmr_relaxation/2_compute_ct.py --protein P04271 --max-frames af3_ensemble=1001
```

## Ported from

`NMR_analysis/scripts/2_compute_ct.py`. The logic is unchanged.

## Verification

Run on the existing N–H vectors of P61926 and O30195 (94 runs), every C(τ) is
identical to the original. The output files also record `n_frames` and
`n_frames_original`, which the original files do not have.
