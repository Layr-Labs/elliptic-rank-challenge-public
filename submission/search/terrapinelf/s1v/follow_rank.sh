#!/bin/bash
# follow_rank.sh DIR CANDFILE NPROC CPULIST -- rank the new lines of a growing candidate file every 30 s (stops when DIR/STOP exists
# and the file has been fully ranked).  Env: S1V_MODE MINR.
DIR=$1; CF=$2; NP=${3:-2}; CPUS=${4:-3,4}
GP=/root/yukon/ec-rank/tools/pari/bin/gp; RG=/root/yukon/ec-rank/submission/search/terrapinelf/s1v/s1v_rank.gp
cd $DIR; mkdir -p found; done=$(cat ranked.lines 2>/dev/null || echo 0); k=0
while true; do
  n=$(wc -l < $CF)
  if [ "$n" -gt "$done" ]; then
    k=$((k+1)); sed -n "$((done+1)),${n}p" $CF > fr_chunk.txt; split -n r/$NP -d fr_chunk.txt fr_p
    for f in fr_p*; do S1V_IN=$f S1V_OUT=found S1V_MINR=${MINR:-12} nice -n 5 taskset -c $CPUS $GP -q $RG > $f.out 2>&1 & done; wait
    grep -h '^[0-9]' fr_p*.out | awk 'NF==9' >> ranked.txt; grep -h FOUND fr_p*.out >> FOUND.txt; rm -f fr_p*
    done=$n; echo $done > ranked.lines
    echo "$(date -u +%T) ranked up to line $done; histogram: $(awk '{print $6}' ranked.txt | sort -n | uniq -c | tr '\n' ' ')" >> follow.log
  else
    [ -f STOP ] && break
    sleep 30
  fi
done
