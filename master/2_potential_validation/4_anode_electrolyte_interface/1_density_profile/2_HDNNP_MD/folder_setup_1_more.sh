#!/bin/bash
# 실행시키는 방법 : bash (파일명).sh

BASEDIR=$(pwd)
SEEDDIR=$BASEDIR/2_seed

for i in $(seq 29 36); do
    SEED1=$((10000 + i))   # 10001 ~ 10020
    SEED2=$((50000 + i))
    FOLDER=$SEEDDIR/$i

    # 폴더 생성
    mkdir -p $FOLDER

    # input 파일 생성 (시드 번호만 치환)
    sed -e "s/velocity water create 300.0 [0-9]*/velocity water create 300.0 $SEED1/" \
          -e "s/velocity mobile create 300.0 [0-9]*/velocity mobile create 300.0 $SEED2/" \
        $BASEDIR/input > $FOLDER/input

    if [ $i -le 29 ]; then # 만약, 전부 통일해줄거면 이 줄 지우기
    # mpi.sh 생성 (잡 이름, pe, queue 치환)
        sed "s/#\$ -N .*/#\$ -N M_10nnp$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_40 40/" \
        | sed "s/#\$ -q .*/#\$ -q p1.q@node03/" \
        > $FOLDER/mpi.sh
elif [ $i -le 31 ]; then
        sed "s/#\$ -N .*/#\$ -N Mnnp$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_36 36/" \
        | sed "s/#\$ -q .*/#\$ -q p2.q@node04/" \
        > $FOLDER/mpi.sh
elif [ $i -le 33 ]; then
        sed "s/#\$ -N .*/#\$ -N Mnnp$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_36 36/" \
        | sed "s/#\$ -q .*/#\$ -q p2.q@node05/" \
        > $FOLDER/mpi.sh
elif [ $i -le 34 ]; then
        sed "s/#\$ -N .*/#\$ -N Mnnp$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_72 72/" \
        | sed "s/#\$ -q .*/#\$ -q p2.q@node06/" \
        > $FOLDER/mpi.sh
else
	sed "s/#\$ -N .*/#\$ -N M_10nnp$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_36 36/" \
        | sed "s/#\$ -q .*/#\$ -q p2.q@node07/" \
        > $FOLDER/mpi.sh
     fi


    # 공통 파일 복사
    cp $BASEDIR/finaldata               $FOLDER/finaldata
    cp $BASEDIR/potential_saved_bestmodel $FOLDER/potential_saved_bestmodel

    echo "폴더 $i 생성 완료 (seed1: $SEED1, seed2: $SEED2)"
done

echo ""
echo "done"
