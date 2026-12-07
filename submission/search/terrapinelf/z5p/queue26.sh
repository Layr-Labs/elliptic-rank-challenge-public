#!/bin/bash
# queue26.sh -- loose-cut sweep of the floor band [15.7267,16.8) (below the class shells, above the exhaustive 5/8 sweep) for the a+b>=5 classes: same z5class.sh shells
# with the two binding cuts loosened, S(300) >= 7.0 (was 8.5) and S(700) early exit 11.0 (was 12.5); S(2000)/S(1e4)/S(1e5) unchanged (22/32/50,
# 5.7-9.5 units below the known rank-9 minima). Tag suffix _loose. Lines: T N ROLE HLO HHI. Stop file STOPQ26.
cd /root/ecrank-work/z5p
while read -r T N R HLO HHI; do
  [ -z "$T" ] && continue
  TAG=t${T}n${N}${R}_${HLO}_${HHI}_loose
  grep -q "z5p $TAG start" z5p.log && continue
  [ -e STOPQ26 ] && exit 0
  C1=7.0 TA=11.0 TAGX=_loose ./z5class.sh $T $N $R $HLO $HHI
done < queue26.txt
echo "$(date -u +%T) z5p queue26 empty" >> z5p.log
