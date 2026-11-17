#!/usr/bin/env python3
"""Step 1: extract the backbone N-H unit vectors of every MD run of one protein, with
overall rotation removed (each frame's C-alphas superposed on the run's first frame).

Runs used: BioEmu bioemu_sim/<P>/frames/run_0..49, AF3 alphafold_sim/<P>/simulation/run_1..10
(the original 100 ns runs, also for O30195 and A4GCJ7), 1 us 1micro/<P>/run_0.

Input:  each run's prod_davinci.tpr and prod_fixed_100ps.xtc, under data/simulations/
Output: <analysis folder>/nh_vectors/<ensemble>_sim_<i>.npz, where <analysis folder> is
        data/nmr/<UniProt>/<BMRB entry>/analysis/

Usage: python 04_nmr_relaxation/1_extract_nh.py --protein O30195
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SIMULATIONS_DIR = REPOSITORY_ROOT / "data" / "simulations"
DEFAULT_NMR_DATA_DIR = REPOSITORY_ROOT / "data" / "nmr"

# BMRB entry and spectrometer field of each NMR protein.
PROTEINS_TABLE = Path(__file__).with_name("proteins.csv")

# Simulation folder of each ensemble, and the file stem its NMR files use.
BIOEMU_FOLDER, BIOEMU_NMR_STEM = "bioemu_sim", "bioemu"
AF3_100NS_FOLDER, AF3_100NS_NMR_STEM = "alphafold_sim", "af3_ensemble"
AF3_1US_FOLDER, AF3_1US_NMR_STEM = "1micro", "af3_long"
NMR_FILE_STEMS = (BIOEMU_NMR_STEM, AF3_100NS_NMR_STEM, AF3_1US_NMR_STEM)

NH_VECTORS_FOLDER = "nh_vectors"


def read_protein(uniprot_id):
    """The row of proteins.csv for one protein."""
    with open(PROTEINS_TABLE) as handle:
        for row in csv.DictReader(handle):
            if row["uniprot_id"] == uniprot_id:
                return row
    sys.exit(f"{uniprot_id} is not in {PROTEINS_TABLE}")


def analysis_folder_of(protein, nmr_data_dir):
    """Where one protein's NMR files live: <NMR data>/<UniProt>/<BMRB entry>/analysis/."""
    return Path(nmr_data_dir) / protein["uniprot_id"] / protein["bmrb_entry"] / "analysis"

# ===========================================================================
# Settings
# ===========================================================================
# Run folder numbers of each ensemble, in output order. Every NMR protein has
# fewer than 50 BioEmu runs, so 0..49 covers them all.
BIOEMU_RUN_NUMBERS = range(50)
AF3_100NS_RUN_NUMBERS = range(1, 11)
AF3_1US_RUN_NUMBERS = (0,)

# Files read from each run's 7_prod folder.
TOPOLOGY_FILE = "prod_davinci.tpr"
TRAJECTORY_FILE = "prod_fixed_100ps.xtc"

# Atom names of the backbone amide nitrogen and its hydrogen.
NITROGEN_ATOM_NAME = "N"
AMIDE_HYDROGEN_ATOM_NAME = "HN"


# ===========================================================================
# Run folders
# ===========================================================================
def af3_simulation_folder(simulations_dir: Path, uniprot_id: str) -> Path:
    """Return the folder holding a protein's AF3-seeded 100 ns runs.

    It is called "simulation" for most proteins and "simulations" for A4GCJ7.
    """
    protein_folder = Path(simulations_dir) / AF3_100NS_FOLDER / uniprot_id
    for name in ("simulation", "simulations"):
        if (protein_folder / name).is_dir():
            return protein_folder / name
    return protein_folder / "simulation"


def run_folders_by_ensemble(simulations_dir: Path, uniprot_id: str) -> dict[str, list[Path]]:
    """List the 7_prod folder of every run, per ensemble, in output order.

    Returns:
        {NMR file stem: [7_prod folder of run 0 in the list, run 1, ...]}.
        Folders that do not exist are still listed (and skipped later), so a
        run's position in the list is fixed.
    """
    simulations_dir = Path(simulations_dir)
    bioemu_frames = simulations_dir / BIOEMU_FOLDER / uniprot_id / "frames"
    af3_folder = af3_simulation_folder(simulations_dir, uniprot_id)
    long_run_folder = simulations_dir / AF3_1US_FOLDER / uniprot_id
    return {
        BIOEMU_NMR_STEM: [bioemu_frames / f"run_{n}" / "7_prod" for n in BIOEMU_RUN_NUMBERS],
        AF3_100NS_NMR_STEM: [af3_folder / f"run_{n}" / "7_prod" for n in AF3_100NS_RUN_NUMBERS],
        AF3_1US_NMR_STEM: [long_run_folder / f"run_{n}" / "7_prod" for n in AF3_1US_RUN_NUMBERS],
    }


# ===========================================================================
# Extraction
# ===========================================================================
def extract_nh_vectors(topology_path: Path, trajectory_path: Path):
    """Read one run and return its N-H unit vectors with overall rotation removed.

    Args:
        topology_path: GROMACS run input file (.tpr) of the run.
        trajectory_path: PBC-corrected trajectory (.xtc) of the run.

    Returns:
        (vectors: (n_frames, n_residues, 3) float32 unit vectors,
         residue numbers of the included residues,
         time between frames in ps).
    """
    # MDAnalysis is imported here so the rest of the repository works without it.
    import MDAnalysis as mda
    from MDAnalysis.analysis.align import rotation_matrix

    universe = mda.Universe(str(topology_path), str(trajectory_path))

    # Residues with exactly one N and one HN atom.
    protein_atoms = universe.select_atoms("protein")
    residues_with_amide = []
    for residue_number in sorted(set(protein_atoms.resids)):
        nitrogen = universe.select_atoms(
            f"protein and name {NITROGEN_ATOM_NAME} and resid {residue_number}")
        hydrogen = universe.select_atoms(
            f"protein and name {AMIDE_HYDROGEN_ATOM_NAME} and resid {residue_number}")
        if len(nitrogen) == 1 and len(hydrogen) == 1:
            residues_with_amide.append(residue_number)
    if not residues_with_amide:
        raise ValueError("No residue has both an N and an HN atom")

    nitrogen_atoms = universe.select_atoms(" or ".join(
        f"(name {NITROGEN_ATOM_NAME} and resid {residue_number})"
        for residue_number in residues_with_amide))
    hydrogen_atoms = universe.select_atoms(" or ".join(
        f"(name {AMIDE_HYDROGEN_ATOM_NAME} and resid {residue_number})"
        for residue_number in residues_with_amide))
    assert len(nitrogen_atoms) == len(hydrogen_atoms) == len(residues_with_amide)

    # Reference for removing rotation: the centred C-alpha atoms of frame 0.
    alpha_carbons = universe.select_atoms("name CA and protein")
    universe.trajectory[0]
    reference_alpha_carbons = alpha_carbons.positions - alpha_carbons.positions.mean(axis=0)

    unit_vectors_per_frame = []
    frame_times_ps = []
    for frame in universe.trajectory:
        centred_alpha_carbons = alpha_carbons.positions - alpha_carbons.positions.mean(axis=0)
        # Rotation that best superposes this frame's C-alphas onto frame 0.
        rotation, _ = rotation_matrix(centred_alpha_carbons, reference_alpha_carbons)
        bond_vectors = (hydrogen_atoms.positions - nitrogen_atoms.positions) @ rotation.T
        bond_lengths = np.linalg.norm(bond_vectors, axis=1, keepdims=True)
        unit_vectors_per_frame.append(bond_vectors / bond_lengths)
        frame_times_ps.append(frame.time)

    unit_vectors = np.array(unit_vectors_per_frame, dtype=np.float32)  # float32 saves memory
    time_step_ps = frame_times_ps[1] - frame_times_ps[0] if len(frame_times_ps) > 1 else 1.0
    return unit_vectors, residues_with_amide, time_step_ps


def extract_ensemble(file_stem: str, run_folders: list[Path], output_folder: Path,
                     overwrite: bool) -> None:
    """Extract and save the N-H vectors of every run of one ensemble."""
    print(f"\n{'=' * 60}\nEnsemble: {file_stem}\n{'=' * 60}")
    for position, run_folder in enumerate(run_folders):
        progress = f"[{position + 1}/{len(run_folders)}]"
        output_path = output_folder / f"{file_stem}_sim_{position}.npz"
        if output_path.exists() and not overwrite:
            print(f"  {progress} {output_path.name} exists, skipping")
            continue

        topology_path = run_folder / TOPOLOGY_FILE
        trajectory_path = run_folder / TRAJECTORY_FILE
        if not topology_path.exists():
            print(f"  {progress} topology not found: {topology_path}")
            continue
        if not trajectory_path.exists():
            print(f"  {progress} trajectory not found: {trajectory_path}")
            continue

        print(f"  {progress} processing {run_folder.parent.name}...", end=" ", flush=True)
        start_time = time.time()
        try:
            unit_vectors, residue_numbers, time_step_ps = extract_nh_vectors(
                topology_path, trajectory_path)
        except Exception as error:  # report and carry on with the next run
            print(f"FAILED: {error}")
            continue
        np.savez_compressed(output_path, vectors=unit_vectors,
                            resids=np.array(residue_numbers), dt=time_step_ps)
        print(f"OK ({unit_vectors.shape[0]} frames, {unit_vectors.shape[1]} residues, "
              f"dt={time_step_ps:.1f} ps, {time.time() - start_time:.1f} s)")


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Extract N-H unit vectors (overall rotation removed) from every MD run "
                    "of one protein.")
    parser.add_argument("--protein", required=True,
                        help="UniProt ID of one of the ten NMR proteins (see proteins.csv)")
    parser.add_argument("--simulations-dir", type=Path, default=DEFAULT_SIMULATIONS_DIR,
                        help="folder holding bioemu_sim/, alphafold_sim/ and 1micro/ "
                             "(default: %(default)s)")
    parser.add_argument("--nmr-data-dir", type=Path, default=DEFAULT_NMR_DATA_DIR,
                        help="NMR data folder holding <UniProt>/<BMRB entry>/ (default: %(default)s)")
    parser.add_argument("--ensembles", nargs="+", choices=NMR_FILE_STEMS, default=NMR_FILE_STEMS,
                        help="which ensembles to extract (default: all three)")
    parser.add_argument("--overwrite", action="store_true",
                        help="recompute runs that already have an output file")
    return parser.parse_args()


def main():
    arguments = parse_arguments()
    protein = read_protein(arguments.protein)
    output_folder = analysis_folder_of(protein, arguments.nmr_data_dir) / NH_VECTORS_FOLDER
    output_folder.mkdir(parents=True, exist_ok=True)

    run_folders = run_folders_by_ensemble(arguments.simulations_dir, protein["uniprot_id"])
    for file_stem in arguments.ensembles:
        extract_ensemble(file_stem, run_folders[file_stem], output_folder, arguments.overwrite)
    print(f"\nDone. N-H vectors are in {output_folder}/")


if __name__ == "__main__":
    main()
