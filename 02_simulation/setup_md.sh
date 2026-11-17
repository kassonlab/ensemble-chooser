#!/bin/bash
# Builds and equilibrates one MD run (one SLURM array task per run).
# Input:  run_<i>/struct_fixed.pdb (the starting structure) and the parameter files in mdp/.
# Output: run_<i>/0_cleanup .. 6_npt_2/: topology (CHARMM36-jul2022, TIP3P water), solvated and
#         neutralised box, energy minimisation, NVT and two NPT equilibrations (ending in
#         6_npt_2/npt_2.gro and npt_2.cpt).
# INSERT RELEVANT SLURM DIRECTIVES
# IMPORT RELEVANT CLUSTER MODULES

#provide this based on the number of simulations 
i=${SLURM_ARRAY_TASK_ID}

cd run_$i

#cleanup
mkdir -p 0_cleanup
cd 0_cleanup
cd 1_cleanup
cp ../struct_fixed.pdb .
gmx pdb2gmx -f struct_fixed.pdb -o processed.gro -water tip3p -ter -ignh -ff charmm36-jul2022
cd ..

# solvate
mkdir -p 1_solvate
cd 1_solvate
cp ../0_cleanup/processed.gro . 
cp ../0_cleanup/topol.top . 
gmx editconf -f processed.gro -o newbox.gro -c -d 1.2 -bt cubic 
gmx solvate -cp newbox.gro -cs spc216.gro -o solvated.gro -p topol.top 
cd .. 

# ionimize 
mkdir -p 2_ions #
cd 2_ions
cp ../1_solvate/solvated.gro .
cp ../1_solvate/topol.top .
cp mdp_files/ions.mdp . 
gmx grompp -f ions.mdp -c solvated.gro -p topol.top -o ions.tpr
printf "13\n" | gmx genion -s ions.tpr -o ionized.gro -p topol.top -pname NA -nname CL -neutral
cd ..

#energy minimization 
mkdir -p 3_em
cd 3_em
cp ../2_ions/ionized.gro . 
cp ../2_ions/topol.top . 
cp mdp_files/em.mdp . 
gmx grompp -f em.mdp -c ionized.gro -p topol.top -o em.tpr
srun gmx_mpi mdrun -v -deffnm em
cd ..

#nvt equilibration 
mkdir 4_nvt
cd 4_nvt
cp ../3_em/em.gro .
cp ../3_em/topol.top .
cp ../0_cleanup/posre.itp .
cp mdp_files/nvt.mdp .
srun gmx_mpi grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
srun gmx_mpi mdrun -v -deffnm nvt
cd ..

#npt_1 equilibration
mkdir 5_npt_1
cd 5_npt_1
cp ../4_nvt/nvt.gro . 
cp ../4_nvt/topol.top .
cp ../0_cleanup/posre.itp .
cp mdp_files/npt_1.mdp .
srun gmx_mpi grompp -f npt_1.mdp -c nvt.gro -r nvt.gro -p topol.top -o npt_1.tpr
srun gmx_mpi mdrun -v -deffnm npt_1
cd ..

#npt_2 equilibration 
mkdir 6_npt_2
cd 6_npt_2
cp ../5_npt_1/npt_1.gro .
cp ../5_npt_1/topol.top . 
cp ../0_cleanup/posre.itp .
cp mdp_files/npt_2.mdp .
srun gmx_mpi grompp -f npt_2.mdp -c npt_1.gro -r npt_1.gro -p topol.top -o npt_2.tpr
srun gmx_mpi mdrun -v -deffnm npt_2

