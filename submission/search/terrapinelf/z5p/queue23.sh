#!/bin/bash
# queue23.sh -- loose-cut re-sweep of the a+b=6 cells (classes t3n3B, t4n2A, t4n2B, t5n1A, t5n1B, t6n0A, t6n0B per band; their a+b>=7 parts are in queue22): same z5class.sh shells
# with the two binding cuts loosened, S(300) >= 7.0 (was 8.5) and S(700) early exit 11.0 (was 12.5); S(2000)/S(1e4)/S(1e5) unchanged (22/32/50,
# 5.7-9.5 units below the known rank-9 minima). Tag suffix _loose. Lines: T N ROLE HLO HHI. Stop file STOPQ23.
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI; do
  [ -z "$T" ] && continue
  TAG=t${T}n${N}${R}_${HLO}_${HHI}_loose
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ23 ] && exit 0
  C1=7.0 TA=11.0 TAGX=_loose ./z5class.sh $T $N $R $HLO $HHI
done < queue23.txt
echo "$(date -u +%T) z5p queue23 empty" >> z5p.log
