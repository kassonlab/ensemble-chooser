#!/usr/bin/env python3
"""Step 1: read every MD run of one protein once and save its backbone coordinates.

Input:  each run's prod_davinci.tpr and prod_fixed_100ps.xtc, under data/simulations/{bioemu_sim,alphafold_sim,1micro}/<protein>/
Output: work/frames/<protein>_frames.npz (backbone coordinates of every frame, with ensemble, run and time)

Usage: python 03_conformational_sampling/1_extract_backbone.py --protein A4GCJ7
(For P04271 the paper's files are named P04271_af3100: add --name P04271_af3100.)
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.simplefilter('ignore')   # MDAnalysis warns about topology attributes we don't use
import MDAnalysis  # noqa: E402
from MDAnalysis.lib.util import convert_aa_code  # noqa: E402

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SIMULATIONS_DIR = REPOSITORY_ROOT / 'data' / 'simulations'
DEFAULT_FRAMES_DIR = REPOSITORY_ROOT / 'work' / 'frames'

# The three ensembles, by the name of their folder in the simulations folder.
BIOEMU = 'bioemu_sim'        # BioEmu-seeded MD
AF3_100NS = 'alphafold_sim'  # AF3-seeded MD, 10 runs
AF3_1US = '1micro'           # AF3-seeded MD, one 1 us run
ENSEMBLES = (BIOEMU, AF3_100NS, AF3_1US)

# Atoms saved for every frame: N, CA, C and O of every residue.
ATOM_SELECTION = 'backbone'

# Files read from each run's 7_prod folder, in order of preference. The first
# ones are written by 02_simulation/postprocess_trajectories.sh (protein whole
# and centred); the raw simulation output is the fallback.
TOPOLOGY_FILES = ('prod_davinci.tpr', 'prod.tpr', 'npt_2.gro', 'prod.gro')
TRAJECTORY_FILES = ('prod_fixed_100ps.xtc', 'prod.xtc')

# Run-selection rules of the paper:
# 1. AF3-seeded MD uses runs 1-10 when all ten exist (otherwise every run).
PREFERRED_AF3_RUNS = tuple(range(1, 11))
# 2. For O30195 and A4GCJ7 the AF3 runs come only from the hudson simulations,
#    runs 10-19; a missing run is an error.
HUDSON_AF3_RUNS = {'O30195': tuple(range(10, 20)), 'A4GCJ7': tuple(range(10, 20))}
# 3. AF3-seeded MD is only ever analysed over its first 100 ns.
AF3_MAX_TIME_NS = 100.0

# A frame at exactly 100 ns is kept despite floating-point rounding.
TIME_TOLERANCE_NS = 1e-6


def run_number(run_folder):
    """N for a folder named run_N or sim_N, else None."""
    last_part = Path(run_folder).name.rsplit('_', 1)[-1]
    return int(last_part) if last_part.isdigit() else None


def production_folders(ensemble, simulations_dir, protein):
    """Every 7_prod folder of one protein in one ensemble, sorted as text.

    The folder layout differs between ensembles because they were set up at
    different times. For each ensemble the patterns are tried in order and the
    first that matches anything is used.
    """
    if ensemble == AF3_100NS and protein in HUDSON_AF3_RUNS:
        hudson_folder = simulations_dir / 'alphafold_sim' / 'hudson' / protein
        return sorted(folder for folder in hudson_folder.glob('run_*/7_prod') if folder.is_dir())

    if ensemble == BIOEMU:
        base_folder, patterns = simulations_dir / BIOEMU / protein / 'frames', ('run_*/7_prod', 'sim_*/7_prod')
    elif ensemble == AF3_100NS:
        base_folder, patterns = (simulations_dir / AF3_100NS / protein,
                                 ('simulation*/run_*/7_prod', 'simulation*/sim_*/7_prod'))
    else:
        base_folder, patterns = simulations_dir / AF3_1US / protein, ('run_*/7_prod', 'sim_*/7_prod', '7_prod')

    for pattern in patterns:
        folders = sorted(folder for folder in base_folder.glob(pattern) if folder.is_dir())
        if folders:
            return folders
    return []


def find_runs(simulations_dir, protein):
    """{ensemble: [(topology, trajectory), ...]} for one protein, with the selection rules applied.

    A run without a usable topology or trajectory is dropped, so a half-written
    run does not stop the rest of its ensemble from being used.
    """
    runs_by_ensemble = {}
    for ensemble in ENSEMBLES:
        runs = []
        for folder in production_folders(ensemble, simulations_dir, protein):
            topology = next((folder / name for name in TOPOLOGY_FILES if (folder / name).exists()), None)
            trajectory = next((folder / name for name in TRAJECTORY_FILES if (folder / name).exists()), None)
            if topology is not None and trajectory is not None:
                runs.append((topology, trajectory))
        numbers = [run_number(trajectory.parent.parent) for _, trajectory in runs]

        if ensemble == AF3_100NS and protein in HUDSON_AF3_RUNS:            # rule 2
            missing = sorted(set(HUDSON_AF3_RUNS[protein]) - set(numbers))
            if missing:
                raise FileNotFoundError(f'{protein}: hudson AF3 runs {missing} are missing')
            runs = [run for run, number in zip(runs, numbers) if number in HUDSON_AF3_RUNS[protein]]
        elif ensemble == AF3_100NS and set(PREFERRED_AF3_RUNS) <= set(numbers):  # rule 1
            runs = [run for run, number in zip(runs, numbers) if number in PREFERRED_AF3_RUNS]

        if runs:
            runs_by_ensemble[ensemble] = runs
    return runs_by_ensemble


def one_letter_sequence(universe):
    """Sequence of the CA atoms, used to check that every run holds the same protein."""
    return ''.join(convert_aa_code(name) if len(name) == 3 else 'X'
                   for name in universe.select_atoms('name CA').resnames)


def read_run(topology, trajectory, max_time_ns):
    """Backbone coordinates (float32, Angstrom), times (ns) and sequence of one run."""
    universe = MDAnalysis.Universe(str(topology), str(trajectory))
    backbone = universe.select_atoms(ATOM_SELECTION)
    coords, times_ns = [], []
    for timestep in universe.trajectory:
        time_ns = timestep.time / 1000.0          # MDAnalysis gives ps
        if max_time_ns is not None and time_ns > max_time_ns + TIME_TOLERANCE_NS:
            break
        coords.append(backbone.positions.copy())
        times_ns.append(time_ns)
    if not coords:
        return None, None, one_letter_sequence(universe)
    return (np.asarray(coords, dtype=np.float32), np.asarray(times_ns, dtype=np.float32),
            one_letter_sequence(universe))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--protein', required=True, help='protein folder name, e.g. A4GCJ7')
    parser.add_argument('--name', help='output name <name>_frames.npz (default: --protein)')
    parser.add_argument('--simulations-dir', type=Path, default=DEFAULT_SIMULATIONS_DIR,
                        help='folder holding bioemu_sim/, alphafold_sim/ and 1micro/')
    parser.add_argument('--frames-dir', type=Path, default=DEFAULT_FRAMES_DIR, help='output folder')
    args = parser.parse_args()

    runs_by_ensemble = find_runs(args.simulations_dir, args.protein)
    if not runs_by_ensemble:
        sys.exit(f'no runs found for {args.protein} in {args.simulations_dir}')

    all_coords, all_ensemble, all_run, all_time_ns, all_run_folder = [], [], [], [], []
    n_atoms = reference_sequence = None
    for ensemble, runs in runs_by_ensemble.items():
        start_time = time.time()
        max_time_ns = AF3_MAX_TIME_NS if ensemble == AF3_100NS else None   # rule 3
        n_kept = 0
        # run_position counts every run, including skipped ones, so a run keeps
        # the same position whatever happens to its neighbours.
        for run_position, (topology, trajectory) in enumerate(runs):
            coords, times_ns, sequence = read_run(topology, trajectory, max_time_ns)
            if reference_sequence is None:
                reference_sequence = sequence
            elif sequence != reference_sequence:
                print(f'  {ensemble} run {run_position}: different sequence, skipped', file=sys.stderr)
                continue
            if coords is None:
                print(f'  {ensemble} run {run_position}: no frames, skipped', file=sys.stderr)
                continue
            if n_atoms is None:
                n_atoms = coords.shape[1]
            elif coords.shape[1] != n_atoms:
                print(f'  {ensemble} run {run_position}: {coords.shape[1]} atoms, expected '
                      f'{n_atoms}, skipped', file=sys.stderr)
                continue
            all_coords.append(coords)
            all_ensemble.append(np.full(len(coords), ensemble))
            all_run.append(np.full(len(coords), run_position, dtype=np.int32))
            all_time_ns.append(times_ns)
            all_run_folder.append(np.full(len(coords), trajectory.parent.parent.name))
            n_kept += 1
        print(f'  {ensemble}: {n_kept} runs ({time.time() - start_time:.0f}s)', flush=True)

    args.frames_dir.mkdir(parents=True, exist_ok=True)
    output_path = args.frames_dir / f'{args.name or args.protein}_frames.npz'
    np.savez_compressed(output_path,
                        coords=np.concatenate(all_coords),         # (frames, atoms, 3)
                        method=np.concatenate(all_ensemble),       # ensemble of each frame
                        run=np.concatenate(all_run),               # run position within its ensemble
                        run_dir=np.concatenate(all_run_folder),
                        time_ns=np.concatenate(all_time_ns),
                        selection=np.array(ATOM_SELECTION), stride=np.array(1))
    print(f'wrote {output_path}')


if __name__ == '__main__':
    main()
