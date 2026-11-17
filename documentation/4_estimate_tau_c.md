# `04_nmr_relaxation/4_estimate_tau_c.py`

## Summary

Step 4 of the NMR analysis. Estimates the protein's rotational correlation time
τc from experiment alone, and flags residues whose R2 is inflated by chemical
exchange. MD boxes are too small and too short to give a reliable tumbling
time, so τc is taken from the measured data.

## How it works

1. **τc per residue.** For a rigid residue tumbling isotropically (Kay, Torchia
   and Bax 1989):

       τc = √(6·R2/R1 − 7) / (4π·νN)

   νN is the ¹⁵N Larmor frequency at the protein's spectrometer field (from
   `proteins.csv`). The median over residues is taken.
2. **Rigid residues only.** Residues with het-NOE ≤ 0.65 are left out, unless
   fewer than five residues would remain.
3. **Exchange removal** (Clore et al. 1990). For each residue,

       D = (⟨T2⟩ − T2)/⟨T2⟩ − (⟨T1⟩ − T1)/⟨T1⟩

   Residues with D > 1.5 standard deviations are dropped and the means
   recomputed. This repeats until nothing is dropped, fewer than five residues
   remain, or 20 rounds have passed.
4. **Deposited Rex (optional).** `--rex-file` reads exchange terms (Rex)
   deposited in the BMRB entry and also reports τc from R2 − Rex. That value is
   for information only.
5. **Outputs:**
   - `tau_c_results.json`: τc, the excluded residues, and a log of every round.
   - `experimental_relaxation_corrected.csv`: the experimental table plus an
     `exchange_flag` column. Step 6 leaves out the experimental R2 of flagged
     residues.

Step 5 reads τc from `tau_c_results.json`, rounded to 0.01 ns.

## How to run

```bash
python 04_nmr_relaxation/4_estimate_tau_c.py --protein O30195 --rex-file data/nmr/O30195/18477/R2.str
```

## Ported from

`NMR_analysis/scripts/estimate_tau_c.py`. The logic is unchanged.

## Verification

Run with `--rex-file <BMRB folder>/R2.str`, it reproduces `tau_c_results.json`
and `experimental_relaxation_corrected.csv` byte for byte for all ten proteins.
