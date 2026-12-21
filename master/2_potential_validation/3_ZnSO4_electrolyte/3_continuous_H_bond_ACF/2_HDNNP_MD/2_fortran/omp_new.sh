#!/bin/bash
#$ -N M_300
#$ -S /bin/bash
#$ -cwd
#$ -V
#$ -q all.q@gnode02
#$ -pe mpi_24 24

echo "1. Compiling Code..."
echo "PWD = $(pwd)"
ls -l hb_ACF.f90
which gfortran
gfortran --version

gfortran -O3 -fopenmp -o run_hb hb_ACF.f90 2>&1 | tee compile.log
compile_status=${PIPESTATUS[0]}

if [ $compile_status -ne 0 ]; then
    echo "Error: 컴파일 실패! compile.log를 확인하세요."
    exit 1
fi

echo "2. Running Job on Node 04..."
export OMP_NUM_THREADS=$NSLOTS

echo "Allocated Slots: $NSLOTS"
./run_hb
