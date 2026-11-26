#!/bin/bash
#SBATCH --job-name=stencil_P48_N240
#SBATCH --output=slurm_output/P48_N240_%j.out
#SBATCH --error=slurm_output/P48_N240_%j.err
#SBATCH --ntasks=48
#SBATCH --ntasks-per-node=48
#SBATCH --time=01:00:00

# Configuration: P=48, px=6, py=4, pz=2, nx=ny=nz=240
# d=7, ppn=48, T=5, seed=1000, F=2, isovalue=500

mkdir -p slurm_output

for run in 1 2 3 4 5; do
    echo "=== Run ${run} ==="
    mpirun -np 48 ./stencil 7 48 6 4 2 240 240 240 5 1000 2 500
    echo "---"
done
