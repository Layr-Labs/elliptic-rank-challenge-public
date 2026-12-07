#!/bin/bash
# queue22.sh -- loose-cut re-sweep of the a+b>=7 cells (where 10 of the 11 known Z/5 rank-9 curves lie): same class shells via z5class.sh
# with the two binding cuts loosened, S(300) >= 7.0 (was 8.5) and S(700) early exit 11.0 (was 12.5); S(2000)/S(1e4)/S(1e5) unchanged (22/32/50,
# 5.7-9.5 units below the known rank-9 minima). Tag suffix _loose. Lines: T N ROLE HLO HHI. Stop file STOPQ22.
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI; do
  [ -z "$T" ] && continue
  TAG=t${T}n${N}${R}_${HLO}_${HHI}_loose
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ22 ] && exit 0
  C1=7.0 TA=11.0 TAGX=_loose ./z5class.sh $T $N $R $HLO $HHI
done < queue22.txt
echo "$(date -u +%T) z5p queue22 empty" >> z5p.log
