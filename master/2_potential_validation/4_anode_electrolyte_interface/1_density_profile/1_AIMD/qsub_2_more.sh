#!/bin/bash
# seed_change/ 안의 폴더에서 qsub 제출

SEEDDIR=$(pwd)/1_650K #1_650K, 2_1000K

echo "=== qsub 제출 시작 ==="

for i in $(seq 2 12); do
    cd $SEEDDIR/$i
    qsub mpi.sh
    echo "$i 번 제출 완료"
done

# node03(40 40): 21~30
#for i in $(seq 21 30); do
#    cd $SEEDDIR/$i
#    qsub mpi.sh
#    echo "$i 번 제출 완료"
#done
