# `03_conformational_sampling/2_overlap.py`

## Summary

Step 2 of the conformational analysis. It measures how much each ensemble
overlaps another. The overlap A → B is the fraction of A's snapshots that have
a snapshot of B within 3 Å backbone RMSD. The uncertainty comes from
resampling runs, in one of two ways:
- **bootstrap**, for Figure 2c–e;
- **subsampling BioEmu to 10 runs**, for the SI figure.

## How it works

1. **Choose the snapshots.** These are 2000 per ensemble, split evenly over
   the ensemble's runs and evenly spaced in time. They are the same snapshots
   that step 3 embeds. `--frame-set matched` (SI only) instead gives every
   BioEmu run 200 snapshots, the same as one AF3 run. Any draw of 10 BioEmu runs
   then has as many snapshots as the AF3 ensemble.
2. **Nearest distances (slow).** For every snapshot, it finds the smallest RMSD
   to each run of the other ensembles. The RMSD is taken after optimal
   superposition (Kabsch), with all atoms weighted equally. The results are
   saved in `results/03_conformational_sampling/nearest_replica_distances/`.
   This step needs step 1's frames file. Without it, the committed distance
   files are used.
3. **Overlap with resampling (fast).** Repeated 1000 times, with seed 0 reset
   for every protein:
   - **bootstrap:** draw N of N AF3 runs and N of N BioEmu runs, with
     replacement;
   - **subsample:** keep all 10 AF3 runs and draw 10 BioEmu runs without
     replacement.

   For each draw it computes the six overlaps (three pairs, both directions).
   A run drawn twice counts twice. A 1 µs snapshot counts as covered if any
   drawn run comes within 3 Å.
4. **Write** `results/03_conformational_sampling/coverage_bootstrap/asymmetry_bootstrap_<tag>.csv`,
   with one row per protein and pair. Each row holds:
   - the overlap from all runs (`*_full`);
   - the plotted point. For the bootstrap this is the all-run value; for the
     subsample it is the median over draws;
   - the 5th–95th percentile interval.

## How to run

```bash
python 03_conformational_sampling/2_overlap.py                                          # Figure 2c-e
python 03_conformational_sampling/2_overlap.py --frame-set matched --resample subsample # SI figure
```

## Ported from

`py_scripts/figure_asymmetry_bootstrap.py` (resampling) and the distance code it
used. The snapshot selection comes from `py_scripts/umap_rmsd.py`. The arithmetic
is unchanged.

## Verification

- **Tables:** all three result tables regenerated from the committed distance
  files have 0 differing values from the originals.
- **Distances:** the A4GCJ7 distance files recomputed from the frames file are
  identical to the committed ones, for both snapshot sets.
