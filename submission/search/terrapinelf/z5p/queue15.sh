#!/bin/bash
# queue15.sh -- plain Z/5 class shells of queue15.txt (T N ROLE HLO HHI QLO) one after another via z5class.sh (QLO > 1: complement of a shell paused at outer value QLO); skip lines already started; stop file STOPQ15
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI QL; do
  [ -z "$T" ] && continue; QL=${QL:-1}
  TAG=t${T}n${N}${R}_${HLO}_${HHI}; [ "$QL" != 1 ] && TAG=${TAG}_q$QL
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ15 ] && exit 0
  QLO=$QL ./z5class.sh $T $N $R $HLO $HHI
done < queue15.txt
echo "$(date -u +%T) z5p queue15 empty" >> z5p.log
