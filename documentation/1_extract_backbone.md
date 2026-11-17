# `03_conformational_sampling/1_extract_backbone.py`

## Summary

Step 1 of the conformational analysis. Reads every MD run of one protein once
and saves the backbone coordinates (N, CA, C, O) of every frame, from all three
ensembles, to `work/frames/<protein>_frames.npz`. Steps 2 and 3 work from this
file, so the trajectories are only read once.

## How it works

1. **Find the runs.** It looks in each ensemble's folder (`bioemu_sim/`,
   `alphafold_sim/`, `1micro/`). Each run's `7_prod` folder must contain:
   - a topology: `prod_davinci.tpr` is preferred;
   - a trajectory: `prod_fixed_100ps.xtc` is preferred, from
     `02_simulation/postprocess_trajectories.sh`. The raw `prod.xtc` is used
     only as a fallback.
2. **Apply the paper's run rules:**
   - AF3-seeded MD uses runs 1–10 when all ten exist.
   - For O30195 and A4GCJ7, the AF3 runs are the hudson runs 10–19. If any is
     missing, the script stops.
   - AF3-seeded MD is read only up to 100 ns.
3. **Read every run** with MDAnalysis. A run whose sequence or atom count
   differs from the first run read is skipped with a message.

Output arrays:

| Array | Contents |
|---|---|
| `coords` | (frames, atoms, 3) float32, in Å |
| `method` | ensemble of each frame |
| `run` | run position within its ensemble; runs are ordered by folder name as text, so `run_10` sorts before `run_2` |
| `run_dir` | run folder of each frame |
| `time_ns` | simulation time of each frame |

## How to run

```bash
python 03_conformational_sampling/1_extract_backbone.py --protein A4GCJ7
python 03_conformational_sampling/1_extract_backbone.py --protein P04271 --name P04271_af3100
```

Opening a trajectory with MDAnalysis writes a small `.xtc_offsets.npz` index
next to it.

## Ported from

`py_scripts/featurize.py`, with the run rules from `py_scripts/runs.py`. The
logic is unchanged.
