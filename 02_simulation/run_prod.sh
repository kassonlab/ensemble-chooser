#!/bin/bash
# Runs the production MD of one run (one SLURM array task per run), continuing from the
# second NPT equilibration; the last two commands extend a run to 1 us.
# Input:  run_<i>/6_npt_2/{npt_2.gro, npt_2.cpt, topol.top, posre.itp} and mdp/prod.mdp.
# Output: run_<i>/7_prod/prod.{tpr,xtc,edr,log,cpt}: 100 ns, or 1 us after the extension.
# INSERT RELEVANT SLURM DIRECTIVES
# IMPORT RELEVANT CLUSTER MODULES

#provide this based on the number of simulations 
i=${SLURM_ARRAY_TASK_ID}

cd run_$i
mkdir -p 7_prod
cd 7_prod
cp ../6_npt_2/npt_2.gro .
cp ../6_npt_2/npt_2.cpt .
cp ../../mdp_files/prod.mdp .
cp ../6_npt_2/topol.top .
cp ../6_npt_2/posre.itp . 

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

srun gmx_mpi grompp -f prod.mdp -c npt_2.gro -r npt_2.gro -p topol.top -t npt_2.cpt -o prod.tpr
#cp npt_2.tpr bench.tpr
srun gmx_mpi mdrun -s prod.tpr -v  -deffnm prod

#to extend to 1 microsecond:
srun gmx_mpi convert-tpr -s prod.tpr -until 1000000 -o extended_prod.tpr
srun gmx_mpi mdrun -s extended_prod.tpr -deffnm prod -cpi prod.cpt -append -v -maxh 47.5 -cpt 5 -nb gpu -pme gpu -bonded gpu

# post processing (can be run on login node): 
print "1\n0\n" | gmx_mpi trjconv -f prod.xtc -s prod.tpr -o prod_fixed.xtc -pbc mol -center 