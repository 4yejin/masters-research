#!/bin/bash
echo "# scale energy(eV) volume(A^3) converged" > EV_data_new.txt

for dir in */; do
    # 폴더명 정리 (끝 슬래시 제거)
    foldername=$(echo $dir | sed 's/\///')
    
    # scale 추출: 폴더명 마지막의 _### 또는 _###_standard 패턴
    if [[ "$foldername" == *"standard"* ]]; then
        # "6_100_standard" → 100
        scale=$(echo $foldername | sed 's/_standard//' | awk -F'_' '{print $NF}')
    else
        # "1_095" → 095 → 95
        scale=$(echo $foldername | awk -F'_' '{print $NF}')
    fi
    # 앞의 0 제거
    scale=$(echo $scale | sed 's/^0*//')
    [ -z "$scale" ] && scale=0  # 만약 빈 문자열이면 0
    
    # OUTCAR 존재 확인
    if [ ! -f "${dir}OUTCAR" ]; then
        echo "WARNING: ${dir}OUTCAR not found, skipping"
        continue
    fi
    
    # E와 V를 OUTCAR에서 직접 읽기
    energy=$(grep "TOTEN" ${dir}OUTCAR | tail -1 | awk '{print $5}')
    volume=$(grep "volume of cell" ${dir}OUTCAR | tail -1 | awk '{print $NF}')
    
    # SCF 수렴 확인
    if grep -q "reached required accuracy" ${dir}OUTCAR; then
        converged="OK"
    else
        converged="CHECK"
    fi
    
    echo "$scale $energy $volume $converged" >> EV_data_new.txt
done

# scale 기준으로 정렬 (header 제외하고)
(head -1 EV_data_new.txt && tail -n +2 EV_data_new.txt | sort -n) > EV_data_sorted.txt
mv EV_data_sorted.txt EV_data_new.txt

cat EV_data_new.txt

