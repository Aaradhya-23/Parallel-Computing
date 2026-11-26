#!/bin/bash
#SBATCH --job-name=stencil_P64_N240
#SBATCH --output=slurm_output/P64_N240_%j.out
#SBATCH --error=slurm_output/P64_N240_%j.err
#SBATCH --ntasks=64
#SBATCH --ntasks-per-node=32
#SBATCH --time=01:00:00

# Configuration: P=64, px=4, py=4, pz=4, nx=ny=nz=240
# d=7, ppn=32, T=5, seed=1000, F=2, isovalue=500

mkdir -p slurm_output

for run in 1 2 3 4 5; do
    echo "=== Run ${run} ==="
    mpirun -np 64 ./stencil 7 32 4 4 4 240 240 240 5 1000 2 500
    echo "---"
done
