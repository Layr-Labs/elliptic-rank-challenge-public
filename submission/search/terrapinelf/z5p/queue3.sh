#!/bin/bash
# queue3.sh -- run the KUB_DIVS-restricted Z/5 class shells of queue3.txt (T N ROLE HLO HHI DIVS) one after another; skip lines already started
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI DV; do
  [ -z "$T" ] && continue; TAG=d${DV//,/x}_t${T}n${N}${R}_${HLO}_${HHI}
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ3 ] && exit 0
  ./z5div.sh $T $N $R $HLO $HHI $DV
done < queue3.txt
echo "$(date -u +%T) z5p queue3 empty" >> z5p.log
