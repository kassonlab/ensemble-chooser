# `02_simulation/postprocess_trajectories.sh`

## Summary

Prepares each MD run for analysis. From a run's raw production output it
writes the two files that every analysis script in this repository reads:

| File | What it is |
|---|---|
| `prod_davinci.tpr` | the run input, regenerated with the local GROMACS |
| `prod_fixed_100ps.xtc` | the trajectory, with molecules whole and the protein centred, one frame every 100 ps |

## Why each step is needed

1. **Local topology.** The simulations ran on the LUMI supercomputer, and
   `topol.top` includes the force-field files by absolute LUMI paths, which do
   not exist anywhere else. The script writes a local copy, `topol_local.top`,
   with that path prefix removed, so GROMACS finds the same files in its own
   share folder. The original `topol.top` is not modified.
2. **Regenerated run input.** The `.tpr` written on LUMI by GROMACS 2025.4 is
   rebuilt with the local GROMACS (version 2023 for the paper's data), so the
   local tools and MDAnalysis can read it. The physics is unchanged: `grompp`
   is given the same `prod.mdp`, the coordinates at the end of the second NPT
   equilibration (`npt_2.gro`, also used as the restraint reference) and its
   checkpoint (`npt_2.cpt`).
3. **Whole, centred molecules.** Periodic boundary conditions split the
   protein across the box edge in some frames. `trjconv -pbc mol` makes every
   molecule whole again, and `-center` puts the protein (index group 1) in the
   middle of the box. Without this, RMSDs and N–H bond vectors are wrong
   whenever the protein crosses the boundary.

The output keeps every atom, water and ions included (index group 0,
"System"), exactly as in the published analysis. Frames are written every
100 ps because that is the output interval set in `prod.mdp`; `trjconv` skips
no frames, hence `_100ps` in the file name.

## How to run

Each argument is a run's `7_prod` folder, containing `prod.mdp`, `npt_2.gro`,
`npt_2.cpt`, `topol.top` (with the `.itp` files it includes) and `prod.xtc`.
Set `GMX` to the name of your GROMACS executable (default `gmx`; the paper's
data were processed with `gmx2023`).

```bash
GMX=gmx2023 ./02_simulation/postprocess_trajectories.sh \
    data/simulations/bioemu_sim/Q15046/frames/run_{31,32,33}/7_prod
```

The script stops at the first error (`set -euo pipefail`).

## Running on another cluster

The simulations used LUMI-specific job scripts, but this step needs only a
GROMACS installation: set `GMX`. To run the simulations elsewhere, keep the
`.mdp` files deposited with the data unchanged. Only the job-scheduler header
(account, partition and modules) depends on the cluster.

## Ported from

`bash_scripts/get_rmsd.sh` in each simulation folder. **Changes from the
original:**
- **Arguments:** run folders are given on the command line. The original
  looped over `run_0` to `run_9` of the current folder.
- **Topology:** the LUMI path prefix is removed in a copy (`topol_local.top`)
  instead of editing `topol.top` in place (`sed -i.bak`). The `grompp` input is
  the same.
- **GROMACS executable:** set through `GMX` instead of being hard-coded as
  `gmx2023`.
- **Index groups:** the group numbers are named constants (`CENTER_ON_GROUP=1`,
  `WRITE_OUT_GROUP=0`). The original piped `1` and `0`.
- **Removed:** the quality-control commands that follow in the original. These
  were `gmx rms` against the first and the 100 ns frame, and `trjconv -dump`
  of the 100 ns frame. They produced RMSD-vs-time plots, which no figure of
  the paper uses.
- **Removed:** the SLURM header (GPU partition, node exclusions). The step is
  run however suits the cluster.

## Verification

This script was not run during the port, because running it writes new files
into the simulation folders. Its GROMACS commands and arguments are the same
as the original's, apart from the topology copy described above.
