#!/bin/bash
# lane.sh DIR MFILE HMAX START COUNT  -- production loop: one m (or A) at a time on the GPU, rank stage of the previous m in the
# background on CPUs 0-4 (4 PARI processes).  Env passed through: S1V_MODE S1V_TORS S1V_NMAX S1V_T50 S1V_T5000 S1V_XLO S1V_XHI, T300 T2000 MINR.
DIR=$1; MF=$2; HM=$3; START=$4; COUNT=$5
BIN=/root/ecrank-work/bin/s1v; GP=/root/yukon/ec-rank/tools/pari/bin/gp; RG=/root/yukon/ec-rank/submission/search/terrapinelf/s1v/s1v_rank.gp
mkdir -p $DIR/found; cd $DIR
echo "$(date -u +%FT%T) lane start $MF H<$HM m[$START,$((START+COUNT))) env MODE=$S1V_MODE TORS=$S1V_TORS NMAX=$S1V_NMAX T50=$S1V_T50 T300=${T300:-13} T2000=${T2000:-28} T5000=$S1V_T5000 XLO=$S1V_XLO XHI=$S1V_XHI" >> lane.log
rankjob() {  # $1 = index
  local f=c_$1.txt
  split -n r/4 -d $f r_$1.p
  for i in 0 1 2 3; do S1V_IN=r_$1.p0$i S1V_OUT=found S1V_MINR=${MINR:-12} nice -n 5 taskset -c $((i+1)) $GP -q $RG > r_$1.p0$i.out 2>&1 & done; wait
  grep -h '^[0-9]' r_$1.p0?.out | awk 'NF==9' > r_$1.out; rm -f r_$1.p0?
  grep -h FOUND r_$1.p0?.out >> FOUND.txt; rm -f r_$1.p0?.out
  echo "$(date -u +%T) m#$1 ranked $(wc -l < r_$1.out): $(awk '{print $6}' r_$1.out | sort -n | uniq -c | tr '\n' ' ')" >> lane.log
}
for ((k=START; k<START+COUNT; k++)); do
  [ -f STOP ] && break
  taskset -c 0-4 $BIN $MF $HM 100 ${T300:-13} -100 ${T2000:-28} 300 $k 1 > c_$k.txt 2> s_$k.log
  echo "$(date -u +%T) $(tail -1 s_$k.log)" >> lane.log
  while [ $(jobs -r | wc -l) -ge 2 ]; do sleep 2; done
  rankjob $k &
done
wait
echo "$(date -u +%FT%T) lane done" >> lane.log
