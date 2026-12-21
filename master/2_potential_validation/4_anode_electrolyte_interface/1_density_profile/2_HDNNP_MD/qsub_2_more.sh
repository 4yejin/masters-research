#!/bin/bash
# seed_change/ 안의 폴더에서 qsub 제출

SEEDDIR=$(pwd)/2_seed

echo "=== qsub 제출 시작 ==="

for i in $(seq 29 36); do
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
