#!/bin/bash

# pe request
#$ -pe mpi_24 24

# our Job name 
#$ -N MAIMDrerum

#$ -S /bin/bash

#$ -q all.q@gnode01
### p1.q p2.q p3.q

#$ -V

#$ -cwd

# needs in 
#   $NSLOTS          
#       the number of tasks to be used
#   $TMPDIR/machines 
#       a valid machiche file to be passed to mpirun 
#   enables $TMPDIR/rsh to catch rsh calls if available

echo "Got $NSLOTS slots."
cat $TMPDIR/machines


 cd $SGE_O_WORKDIR

#module load intel-22.2/gromacs-2019.6
#module load intel-22.2/gromacs-2022.3
#module load intel-22.2/lammps-03Mar20
module load intel-22.2/lammps-23Jun2022
#module load intel-22.2/vasp-5.4.1
#module load intel-22.2/vasp-5.4.1-vtst
#module load intel-22.2/vasp-5.4.4
#module load intel-22.2/vasp-5.4.4-vtst


mpirun -machinefile $TMPDIR/machines -n $NSLOTS lmp_mpi < input
# mpirun -machinefile $TMPDIR/machines -n $NSLOTS gmx_mpi
# mpirun -machinefile $TMPDIR/machines -n $NSLOTS vasp_std < INCAR

