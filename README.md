# Parallel Game of Life with MPI Domain Decomposition

Conway's Game of Life implemented in Fortran with MPI parallelization, exploring
three domain decomposition strategies: 1D column strips, 1D row strips, and 2D
block decomposition. Written as a course project for AM250 (Parallel Computing).

## Overview

The grid is partitioned across MPI ranks, each owning a local subdomain. Each
timestep, processes exchange halo (ghost) cells with neighbors via
`MPI_Sendrecv`, apply the Game of Life rules locally, then gather results to
rank 0 for output. Periodic boundary conditions are used in all directions.

## Source Files

| File | Description |
|------|-------------|
| `GOL_MPI_col_efficient.f90` | 1D column-strip decomposition. The grid is divided into vertical slabs, one per rank. Each rank exchanges ghost columns with its left and right neighbors. Uses `MPI_Scatterv`/`MPI_Gatherv` for flexible (non-power-of-two) process counts. Timesteps configurable at line 22. |
| `GOL_MPI_rows_efficient.f90` | 1D row-strip decomposition. The grid is divided into horizontal slabs. Ghost row exchange uses an MPI derived vector type (`MPI_Type_vector`) to communicate non-contiguous rows efficiently. Timesteps configurable at line 23. |
| `GOL_MPI_2D.f90` | 2D block decomposition. Processes are arranged in a 2D grid (√P × √P). Each rank exchanges ghost cells with all 8 neighbors (edges and corners). Generations configurable via `max_gens` at line 5. |
| `GOL_MPI.sh` | SLURM batch script for running on an HPC cluster (tested on a system with `gnu13` + `openmpi5` modules). Edit `#SBATCH -N` / `--ntasks` and the `mpifort`/`mpirun` lines as needed. |
| `input.txt` | Sample 20×20 initial grid containing a Glider pattern in the top-left corner. |

## Performance Characteristics

| Decomposition | Isoefficiency | Notes |
|---------------|---------------|-------|
| 1D column or row | O(P²) | Communication volume grows with P because each rank's halo is proportional to the full row/column length |
| 2D block | O(P) | Halo perimeter scales as √P, so total communication per rank stays nearly constant as P grows |

The 2D decomposition achieves better parallel efficiency and is preferred for
large grids and high process counts.

## Requirements

- Fortran compiler with MPI support (e.g., `mpifort` from OpenMPI or MPICH)
- MPI runtime

## Compile

```bash
mpifort GOL_MPI_2D.f90           -o gol_2d
mpifort GOL_MPI_col_efficient.f90 -o gol_col
mpifort GOL_MPI_rows_efficient.f90 -o gol_row
```

## Run

All three programs read their initial grid from `input.txt`, which must be in
the working directory.

```bash
mpirun -np 4 ./gol_2d
mpirun -np 4 ./gol_col
mpirun -np 4 ./gol_row
```

**`input.txt` format:**

```
<rows> <cols>
<row 1: space-separated 0s and 1s>
<row 2: ...>
...
```

Example (20×20 Glider):

```
20 20
0 1 0 0 ...
0 0 1 0 ...
1 1 1 0 ...
...
```

## Adjusting Parameters

- **Grid size**: edit `input.txt` (first line sets dimensions; grid data must match).
- **Number of processes**: change `-np` in `mpirun` and `#SBATCH --ntasks` in the SLURM script.
- **Timesteps / generations**:
  - `GOL_MPI_col_efficient.f90`: `timesteps` variable at line 22
  - `GOL_MPI_rows_efficient.f90`: `timesteps` variable at line 23
  - `GOL_MPI_2D.f90`: `max_gens` parameter at line 5
- **2D decomposition constraint**: `grid_rows` must be divisible by √P and `grid_cols` by P/√P.

## On an HPC Cluster (SLURM)

Edit `GOL_MPI.sh` to set the desired process count and source file:

```bash
#SBATCH -N 4
#SBATCH --ntasks=4

mpifort GOL_MPI_2D.f90 -o GOL_MPI
mpirun -np 4 ./GOL_MPI
```

Then submit with:

```bash
sbatch GOL_MPI.sh
```

Output is written to `GOL_MPI_<jobid>.out`.
