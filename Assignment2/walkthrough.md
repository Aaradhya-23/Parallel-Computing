# Assignment 2 - MPI 3D Stencil + Isovalue Counting

## Created Files

| File | Purpose |
|------|---------|
| [src.c](file:///home/swixzt/parallel/src.c) | Main MPI program |
| [Makefile](file:///home/swixzt/parallel/Makefile) | Build with `mpicc -O2` |
| [job_P32_N120.sh](file:///home/swixzt/parallel/job_P32_N120.sh) | SLURM: P=32, N=120 |
| [job_P48_N120.sh](file:///home/swixzt/parallel/job_P48_N120.sh) | SLURM: P=48, N=120 |
| [job_P64_N120.sh](file:///home/swixzt/parallel/job_P64_N120.sh) | SLURM: P=64, N=120 |
| [job_P96_N120.sh](file:///home/swixzt/parallel/job_P96_N120.sh) | SLURM: P=96, N=120 |
| [job_P32_N240.sh](file:///home/swixzt/parallel/job_P32_N240.sh) | SLURM: P=32, N=240 |
| [job_P48_N240.sh](file:///home/swixzt/parallel/job_P48_N240.sh) | SLURM: P=48, N=240 |
| [job_P64_N240.sh](file:///home/swixzt/parallel/job_P64_N240.sh) | SLURM: P=64, N=240 |
| [job_P96_N240.sh](file:///home/swixzt/parallel/job_P96_N240.sh) | SLURM: P=96, N=240 |
| [plot.py](file:///home/swixzt/parallel/plot.py) | Boxplot generation from timing CSV |

## Key Design Decisions

- **Stencil**: `d = 6r + 1` axis-aligned points; at boundaries divide by actual neighbor count `m` (not `d`)
- **Grid**: Padded ghost-cell layout [(nx+2h) x (ny+2h) x (nz+2h)](file:///home/swixzt/parallel/src.c#19-27) for clean stencil access
- **Halo exchange**: Non-blocking `MPI_Isend`/`MPI_Irecv`, dimension-by-dimension
- **Isovalue**: Surface crossing detection (sign change of `value - isovalue` across edges), double-counted at boundaries per FAQ
- **Topology**: `MPI_Cart_create` with non-periodic boundaries

## Verification

- Compiled cleanly with `mpicc -O2 -Wall` (no warnings)
- Tested with `mpirun -np 8 ./stencil 7 8 2 2 2 10 10 10 2 1000 2 500`
- Output format verified: T lines of F counts + wall-clock time
