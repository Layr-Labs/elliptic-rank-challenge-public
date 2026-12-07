#!/bin/bash
# lanekeeper.sh -- keep 5 GPU lanes busy while unattended: every 2 min, if fewer than 5 kubg sieves run (re-checked after 20 s, so a runner
# moving to its next shell is not mistaken for a free lane), start one runner: queue27 (KUB_DIVS shells) first while it has unstarted lines
# and no STOPQ27, else queue25 (plain class shells) while it has unstarted lines and no STOPQ25. Stop file STOPLK.
cd /root/ecrank-work/z5p
unstarted25() { local n=0; while read -r T N R HLO HHI QL QH; do [ -z "$T" ] && continue; QL=${QL:-1}; QH=${QH:-100000000000}; TAG=t${T}n${N}${R}_${HLO}_${HHI}; [ "$QL" != 1 ] && TAG=${TAG}_q$QL; [ "$QH" != 100000000000 ] && TAG=${TAG}_to$QH; grep -q "z5p $TAG start" z5p.log || n=$((n+1)); done < queue25.txt; echo $n; }
unstarted27() { local n=0; while read -r DV T N R HLO HHI QL; do [ -z "$DV" ] && continue; QL=${QL:-1}; TAG=d${DV//,/x}_t${T}n${N}${R}_${HLO}_${HHI}; [ "$QL" != 1 ] && TAG=${TAG}_q$QL; grep -q "z5p $TAG start" z5p.log || n=$((n+1)); done < queue27.txt; echo $n; }
while [ ! -e STOPLK ]; do
  if [ $(pgrep -fc '^/root/ecrank-work/bin/kubg') -lt 5 ]; then
    sleep 20; n=$(pgrep -fc '^/root/ecrank-work/bin/kubg'); u27=$(unstarted27); u25=$(unstarted25)
    if [ $n -lt 5 ] && [ $u27 -gt 0 ] && [ ! -e STOPQ27 ]; then nohup ./queue27.sh > /dev/null 2>&1 & echo "$(date -u +%T) lanekeeper: $n lanes, $u27 queue27 lines left -> started a queue27 runner" >> z5p.log; sleep 30
    elif [ $n -lt 5 ] && [ $u25 -gt 0 ] && [ ! -e STOPQ25 ]; then nohup ./queue25.sh > /dev/null 2>&1 & echo "$(date -u +%T) lanekeeper: $n lanes, $u25 queue25 lines left -> started a queue25 runner" >> z5p.log; sleep 30; fi
  fi
  sleep 120
done
