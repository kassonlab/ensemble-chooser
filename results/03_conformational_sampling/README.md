# Committed results: conformational sampling (Figure 2)

These are the intermediate results behind Figure 2 and its SI version. They let
every Figure 2 panel be redrawn, and the resampling of step 2 be re-run, without
the MD trajectories or the multi-GB frames files.

All files are byte-identical copies of the files the paper figures were made
from. They were copied on 2026-11-17 with their original dates preserved.

The ten proteins are A4GCJ7, O30195, P00282, P04271 (saved as `P04271_af3100`),
P61926, P62498, Q04773, Q14524, Q15046 and Q6XBY4.

| Folder | Files | Made by | Read by |
|---|---|---|---|
| `umap/` | `<protein>_umap.npz`: UMAP map of 2000 snapshots per ensemble (about 1 MB in total) | `3_umap.py` | `06_figures/plot_umap.py` |
| `nearest_replica_distances/` | `<protein>_asym_nearest_umap.npz` (Figure 2c–e) and `<protein>_asym_nearest_matched200_ens100ns.npz` (SI): smallest RMSD from every snapshot to every run of the other ensembles (about 17 MB) | `2_overlap.py` | `2_overlap.py` |
| `coverage_bootstrap/` | `asymmetry_bootstrap_3A_umap2000.csv` (Figure 2c–e), `asymmetry_bootstrap_3A_matched_bioemusub10.csv` (SI), `asymmetry_bootstrap_3A_umap2000_bioemusub10.csv` (SI alternative) | `2_overlap.py` | `06_figures/plot_overlap.py` |

**Extra fields in the UMAP files.** The committed UMAP files also contain HDBSCAN
cluster labels and RMSD-to-start values from the original analysis.
`3_umap.py` no longer writes them, and no figure reads them.

**Older layout of one table.** `asymmetry_bootstrap_3A_umap2000.csv` has the
18-column layout of the script version that made it. `2_overlap.py` writes 24
columns and reproduces all 17 shared columns of this file exactly.

**Not committed.** The frames files (`<protein>_frames.npz` from
`1_extract_backbone.py`, about 1.9 GB for the ten proteins) and the
trajectories.
