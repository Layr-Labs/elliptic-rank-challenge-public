#!/bin/bash
# queue27.sh -- KUB_DIVS class shells of queue27.txt (DIVS T N ROLE HLO HHI [QLO]) one after another via z5div.sh; skip lines already started; stop file STOPQ27
cd /root/ecrank-work/z5p
while read -r DV T N R HLO HHI QL; do
  [ -z "$DV" ] && continue; QL=${QL:-1}
  TAG=d${DV//,/x}_t${T}n${N}${R}_${HLO}_${HHI}; [ "$QL" != 1 ] && TAG=${TAG}_q$QL
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ27 ] && exit 0
  QLO=$QL ./z5div.sh $T $N $R $HLO $HHI $DV
done < queue27.txt
echo "$(date -u +%T) z5p queue27 empty" >> z5p.log
