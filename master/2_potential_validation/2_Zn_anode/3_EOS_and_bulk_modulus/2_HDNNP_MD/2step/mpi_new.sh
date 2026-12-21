#!/bin/bash
#$ -pe mpi_40 40
#$ -N Mev_all
#$ -S /bin/bash
#$ -q p1.q@node03
#$ -V
#$ -cwd

cd $SGE_O_WORKDIR
module load intel-22.2/lammps-23Jun2022

echo "Step 1: E-V curve..."
echo "# strain volume(A^3) energy(eV) pressure(bar)" > ev_data.txt
# Ver1 : strain
for i in {-5..5}; do #-+5%에서 1%간격으로 11개:ev_data.txt
    strain=$(printf "%.4f" $(echo "scale=4; $i*0.01" | bc))
    echo "  Strain = $strain"
    sed "s/STRAIN_VALUE/${strain}/g" input | \
        mpirun -machinefile $TMPDIR/machines -n $NSLOTS lmp_mpi    
done

echo ""
echo "Step 2: Sorting..."
(head -1 ev_data.txt && tail -n +2 ev_data.txt | sort -n) > temp.txt
mv temp.txt ev_data.txt

echo "Done! Check ev_data.txt"
