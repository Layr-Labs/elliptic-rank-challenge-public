#!/bin/bash
# queue.sh -- run Z/5 class shells one after another (each line of queue2.txt: T N ROLE HLO HHI); skip lines already started
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI; do
  [ -z "$T" ] && continue; TAG=t${T}n${N}${R}_${HLO}_${HHI}
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ2 ] && exit 0
  ./z5class.sh $T $N $R $HLO $HHI
done < queue2.txt
echo "$(date -u +%T) z5p queue2 empty" >> z5p.log
