#!/bin/bash

#SBATCH --partition=128x24
#SBATCH --time=0-00:10:00
#SBATCH --job-name=GOL_MPI
#SBATCH --mail-user=arjsilbe@ucsc.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out

#SBATCH -N 4
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=1

module load gnu13/13.2.0
module load openmpi5


mpif90 GOL_MPI_2D.f90 -o GOL_MPI

mpirun -np 4 ./GOL_MPI
