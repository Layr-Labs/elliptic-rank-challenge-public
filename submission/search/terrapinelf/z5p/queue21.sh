#!/bin/bash
# queue21.sh -- plain Z/5 class shells of queue21.txt (T N ROLE HLO HHI [QLO [QHI]]) one after another via z5class.sh (QLO > 1: complement of a paused shell; QHI: outer-value cap, the low-q part of a role-A class); skip lines already started; stop file STOPQ21
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI QL QH; do
  [ -z "$T" ] && continue; QL=${QL:-1}; QH=${QH:-100000000000}
  TAG=t${T}n${N}${R}_${HLO}_${HHI}; [ "$QL" != 1 ] && TAG=${TAG}_q$QL; [ "$QH" != 100000000000 ] && TAG=${TAG}_to$QH
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ21 ] && exit 0
  QLO=$QL QHI=$QH ./z5class.sh $T $N $R $HLO $HHI
done < queue21.txt
echo "$(date -u +%T) z5p queue21 empty" >> z5p.log
