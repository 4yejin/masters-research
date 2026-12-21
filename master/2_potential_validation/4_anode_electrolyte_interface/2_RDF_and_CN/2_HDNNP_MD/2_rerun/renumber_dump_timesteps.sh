#!/bin/bash
	
#for i in {11..35}; do
	
#	cp -r int $i
#	cp dump.dat dump_new.dat
	
	    awk '
    BEGIN { step=0 }
    /ITEM: TIMESTEP/ { print; getline; print step; step++; next }
    { print } 
    ' "dump_2" > temp && mv temp "dump_new"
	
#   	cd $i
#        qsub mpi.sh
#	cd ..
#done

# bash file(=실행파일) : 실행시킬 때 ./파일이름 
# -> dump TIMESTEP 아래 1열 정렬 바꾸기(왜? minimize해서 0 8 108 ...과 같이 나와서
# rdf가 안나오기 때문!!! 이거 실행시켝서 dump 가공해준 뒤
# 가공한 dump 사용해서 rerun수행하기
