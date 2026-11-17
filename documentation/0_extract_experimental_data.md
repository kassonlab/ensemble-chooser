# `04_nmr_relaxation/0_extract_experimental_data.py`

## Summary

Step 0 of the NMR analysis. Reads one protein's experimental ¹⁵N relaxation data
(R1, R2, het-NOE) from its BMRB NMR-STAR files and writes them per residue to
`experimental_relaxation.csv`.

## How it works

1. Reads `R1.str`, `R2.str` and `NOE.str` from `<NMR data>/<UniProt>/<BMRB entry>/`.
2. Finds the T1, T2 and het-NOE lists. When an entry has data at several
   fields, it prefers the list measured near 600 MHz.
3. Converts T1 and T2 to rates (R = 1/T), using the units stated in the file.
   `--t1-units` and `--t2-units` override them.
4. Prints a warning if the values look implausible:
   - a median R1 or R2 outside the usual range;
   - het-NOE values outside −1 to 1.
5. Writes `resid, R1, R1_err, R2, R2_err, NOE, NOE_err` to
   `<UniProt>/<BMRB entry>/analysis/experimental_relaxation.csv`.

The BMRB entry of each protein is listed in `04_nmr_relaxation/proteins.csv`.

## How to run

```bash
python 04_nmr_relaxation/0_extract_experimental_data.py --protein O30195
```

## Ported from

`NMR_analysis/scripts/0_extract_bmrb.py`. The logic is unchanged.

## Verification

Run on the original BMRB files, it reproduces all ten proteins'
`experimental_relaxation.csv` byte for byte.
