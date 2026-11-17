# `04_nmr_relaxation/1_extract_nh.py`

## Summary

Step 1 of the NMR analysis. Follows every backbone N–H bond through every MD run
of one protein and saves the unit vector from N to H in every frame. Overall
rotation is removed, so the vectors describe internal motion only. Tumbling is
added back in step 5.

## How it works

1. **Runs used:**

   | Ensemble | Run folders |
   |---|---|
   | BioEmu | `bioemu_sim/<P>/frames/run_0..49` |
   | AF3, 100 ns | `alphafold_sim/<P>/simulation/run_1..10` |
   | AF3, 1 µs | `1micro/<P>/run_0` |

   For O30195 and A4GCJ7, these are the original 100 ns AF3 runs, not the
   hudson runs used in Figure 2. Missing runs are skipped. Runs are read from
   `prod_davinci.tpr` and `prod_fixed_100ps.xtc` (see `02_simulation`).
2. **Residues used:** those with exactly one `N` and one `HN` atom. The
   N-terminus and prolines drop out.
3. **Rotation removal:** in every frame, the C-alpha atoms are superposed onto
   the run's first frame. The resulting rotation is applied to the N–H vectors
   only, which gives the same result as rotating the whole frame and uses
   little memory.
4. **Output:** `nh_vectors/<stem>_sim_<i>.npz`, holding the vectors (frames ×
   residues × 3), the residue numbers and the time step. `<stem>` is `bioemu`,
   `af3_ensemble` or `af3_long`. `<i>` is the run's position in the list
   above, not its folder number.

## How to run

```bash
python 04_nmr_relaxation/1_extract_nh.py --protein O30195
```

MDAnalysis writes a small `.xtc_offsets.npz` file next to every trajectory it
opens.

## Ported from

`NMR_analysis/scripts/1_extract_nh.py`, which was hard-coded to P61926; the run
lists are now built per protein. The script that produced the vectors for the
other nine proteins (`1_extract_nh_new.py`) no longer exists. The run lists here
match the runs present in the existing vector files for all ten proteins.

## Verification

Not run during the port, because reading trajectories writes offset files into
the simulation folders. Steps 2–5, run on the existing vectors, reproduce the
published results exactly.
