#!/bin/bash
#SBATCH --job-name=stencil_P96_N120
#SBATCH --output=slurm_output/P96_N120_%j.out
#SBATCH --error=slurm_output/P96_N120_%j.err
#SBATCH --ntasks=96
#SBATCH --ntasks-per-node=48
#SBATCH --time=00:30:00

# Configuration: P=96, px=6, py=4, pz=4, nx=ny=nz=120
# d=7, ppn=48, T=5, seed=1000, F=2, isovalue=500

mkdir -p slurm_output

for run in 1 2 3 4 5; do
    echo "=== Run ${run} ==="
    mpirun -np 96 ./stencil 7 48 6 4 4 120 120 120 5 1000 2 500
    echo "---"
done
