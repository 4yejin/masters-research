#!/bin/bash
#$ -pe mpi_72 72
#$ -N Mev_all
#$ -S /bin/bash
#$ -q p2.q@node04
#$ -V
#$ -cwd

cd $SGE_O_WORKDIR
module load intel-22.2/lammps-23Jun2022

echo "Step 1: Equilibrium..."
mpirun -machinefile $TMPDIR/machines -n $NSLOTS lmp_mpi < input_1_equilibrium

echo ""
echo "Step 2: E-V curve..."
# Ver1 : strain
for i in {-5..-1} {1..5}; do #-+5%에서 1%간격으로 11개:ev_data.txt
    strain=$(printf "%.4f" $(echo "scale=4; $i*0.01" | bc))
    # {-10..-1} {1..10} 이고 $i*0.005일 때 -+5% 에서 0.5% 간격으로 20개:_1.txt (V)
    	# i=-10(-0.05, -5%), i=-9(-0.045, -4.5%) ... i=1(0.005, 0.5%), i=2(0.01, 1%)... 
    # {-20..-1} {1..20}이고 $i*0.002일 때 -+4% 에서 0.2% 간격으로 40개:_2.txt  (x)
    	# i=-20(-0.04, -4%), i=-19(-0.038, -3.8%)... i=1(0.002, 0.2%), i=2(0.004, 0.4%)... 
    # {-20..-1} {1..20}이고 $i*0.0025일 때-+5%에서 0.25%간격으로 40개:_3.txt  (x)
    # {-4..-1} {1..4} 이고 $i*0.01일 때 -+4%에서 1%간격으로 9개 (x)
    echo "  Strain = $strain"
    sed "s/STRAIN_VALUE/${strain}/g" input_2_ev_calc | \
        mpirun -machinefile $TMPDIR/machines -n $NSLOTS lmp_mpi    
done

echo ""
echo "Step 3: Sorting..."
(head -1 ev_data.txt && tail -n +2 ev_data.txt | sort -n) > temp.txt
mv temp.txt ev_data.txt

echo "Done! Check ev_data.txt"
