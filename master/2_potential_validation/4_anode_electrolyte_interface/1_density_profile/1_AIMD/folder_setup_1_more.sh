#!/bin/bash
# 실행시키는 방법 : bash (파일명).sh

BASEDIR=$(pwd)
SEEDDIR=$BASEDIR/2_1000K #1_650K, 2_1000K

for i in $(seq 1 12); do
    SEED=$((10000 + i))   # 10001 ~ 
    FOLDER=$SEEDDIR/$i

    # 폴더 생성
    mkdir -p $FOLDER

    if [ $i -le 4 ]; then # 전부 통일시, 이 줄 지우기
    # mpi.sh 생성 (잡 이름, pe, queue 치환)
        # mpi_24 24, p3.q@node08
        sed "s/#\$ -N .*/#\$ -N M10dft$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_10 10/" \
        | sed "s/#\$ -q .*/#\$ -q p1.q@node03/" \
        > $FOLDER/mpi.sh
    
	# 전부 통일 시 하단 부터 fi까지 지우기
    elif [ $i -le 6 ]; then
        # 5~6: 20코어 할당
        sed "s/#\$ -N .*/#\$ -N M10dft$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_20 20/" \
        | sed "s/#\$ -q .*/#\$ -q p1.q@node03/" \
        > $FOLDER/mpi.sh
    else
	sed "s/#\$ -N .*/#\$ -N M10dft$i/" $BASEDIR/mpi.sh \
        | sed "s/#\$ -pe .*/#\$ -pe mpi_24 24/" \
        | sed "s/#\$ -q .*/#\$ -q p3.q@node08/" \
        > $FOLDER/mpi.sh
    fi

    # 공통 파일 복사
    cp $BASEDIR/INCAR                  $FOLDER/INCAR
    cp $BASEDIR/POTCAR               $FOLDER/POTCAR
    cp $BASEDIR/KPOINTS              $FOLDER/KPOINTS

    echo "폴더 $i 생성 완료 (seed: $SEED)"
done

echo ""
echo "done"
