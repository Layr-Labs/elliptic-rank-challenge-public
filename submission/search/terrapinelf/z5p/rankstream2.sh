#!/bin/bash
# rankstream.sh DIR FAM HCAP WSIGN MINR DONEMARK LOG CPUS -- streaming ranker over DIR/{A,B,C}.txt (sieve outputs):
# new lines -> filt.gp (minimal model, Hmin < HCAP, root number WSIGN) -> rank.gp (MINR); results appended to DIR/ranked.txt
DIR=$1; FAM=$2; HCAP=$3; WS=$4; MR=$5; MARK=$6; LOG=$7; CPUS=$8
cd $DIR; GP=/root/yukon/ec-rank/tools/pari/bin/gp
IFS=',' read -ra CL <<< "$CPUS"; NW=${#CL[@]}; mkdir -p inc found
while true; do
  fin=0; grep -q "$MARK" $LOG && fin=1
  : > inc/new.in
  for s in A B C; do [ -f $s.txt ] || continue; o=$(cat inc/off_$s 2>/dev/null || echo 0); n=$(wc -l < $s.txt); [ "$n" -gt "$o" ] && sed -n "$((o+1)),${n}p" $s.txt >> inc/new.in; echo $n > inc/off_$s; done
  if [ -s inc/new.in ]; then
    k=$(ls inc/c*.in 2>/dev/null | wc -l); k=$((k+1)); f=$(printf "inc/c%05d" $k); mv inc/new.in $f.in
    split -n l/$NW -d -a 1 $f.in $f.part
    i=0; for c in "${CL[@]}"; do
      ( FAM=$FAM HCAP=$HCAP WSIGN=$WS IN=$f.part$i taskset -c $c $GP -q /root/ecrank-work/pipe/filt.gp 2>/dev/null > $f.part$i.f
        MINR=$MR EFFORT=1 TMAX=600 OUTDIR=$DIR/found IN=$f.part$i.f taskset -c $c $GP -q /root/ecrank-work/pipe/rank.gp > $f.part$i.out 2>/dev/null ) &
      i=$((i+1)); done
    wait; cat $f.part?.out >> ranked.txt
  elif [ "$fin" = 1 ]; then echo "$(date -u +%T) rankstream $DIR finished: $(wc -l < ranked.txt 2>/dev/null) ranked" >> $LOG; exit 0
  fi
  sleep 60
done
