# `03_conformational_sampling/3_umap.py`

## Summary

Step 3 of the conformational analysis. It draws a 2D UMAP map of one protein's
conformations for Figure 2a–b. Nearby points are snapshots with similar
backbones.

## How it works

1. **Choose the snapshots.** It takes 2000 per ensemble, using the same rule
   as step 2: split evenly over runs and evenly spaced in time.
2. **Compute the RMSD.** It computes the backbone RMSD between every pair of
   the 6000 snapshots, after optimal superposition (Kabsch).
3. **Embed with UMAP.** It runs UMAP on that RMSD matrix (`metric='precomputed'`)
   with these settings:
   - 50 neighbours, which keeps the large-scale layout stable;
   - minimum distance 0.05, so tight clusters stay tight;
   - seed 0, for a reproducible map.
4. **Save** `results/03_conformational_sampling/umap/<protein>_umap.npz`. It
   holds the embedding, plus the ensemble, run and time of every snapshot.

## How to run

```bash
python 03_conformational_sampling/3_umap.py --protein A4GCJ7
```

## Ported from

`py_scripts/umap_rmsd.py`. The UMAP part is unchanged. The HDBSCAN clustering
and the statistics table were dropped, because the paper figures do not use
them.

## Verification

The A4GCJ7 map recomputed from the frames file is identical to the committed
one, bit for bit.
