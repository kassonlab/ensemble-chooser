# `04_nmr_relaxation/5_compute_relaxation.py`

## Summary

Step 5 of the NMR analysis. Computes ¹⁵N R1, R2 and het-NOE for every residue,
from each ensemble's averaged correlation function.

## How it works

1. **Add overall tumbling.** `C_total(t) = C_internal(t) · exp(−t/τc)`, with τc
   read from step 4's `tau_c_results.json` and rounded to 0.01 ns, as in the
   published analysis.
2. **Spectral density.** `J(ω) = (2/5) ∫₀ᵀ C_total(t) cos(ωt) dt`, integrated by
   the trapezoidal rule over the 50 ns of lags. There is no model-free fit.
3. **Relaxation rates.** The standard equations take J at 0, ωN, ωH, ωH − ωN and
   ωH + ωN, with D = d²/4 (dipolar) and C = c²/3 (CSA):

       R1  = D[J(ωH−ωN) + 3J(ωN) + 6J(ωH+ωN)] + C·J(ωN)
       R2  = (D/2)[4J(0) + J(ωH−ωN) + 3J(ωN) + 6J(ωH) + 6J(ωH+ωN)] + (C/6)[4J(0) + 3J(ωN)]
       NOE = 1 + D(γH/γN)[6J(ωH+ωN) − J(ωH−ωN)] / R1

   Constants:
   - r_NH = 1.02 Å
   - ¹⁵N CSA = −170 ppm
   - γH = 2.6752×10⁸ rad s⁻¹ T⁻¹
   - γN = −2.7126×10⁷ rad s⁻¹ T⁻¹

   The field is the protein's spectrometer field, from `proteins.csv`.
4. **Output:** `results/<stem>_relaxation.csv`, with columns
   `resid, R1, R2, NOE` (4 decimals).

## How to run

```bash
python 04_nmr_relaxation/5_compute_relaxation.py --protein O30195
```

## Ported from

`NMR_analysis/scripts/4_compute_relaxation.py`. The changes:
- τc is read from step 4's output and the field from `proteins.csv`, instead
  of both being edited into the script by hand for each protein.
- An unused fallback τc estimate was removed. It gave values 2× too large.

## Verification

Run on the original averaged C(τ) files, it reproduces all 30 rate tables
(10 proteins × 3 ensembles) byte for byte.
