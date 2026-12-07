#!/bin/bash
# prank.sh FAM INFILE OUTPREFIX MINRANK [NPROC] -- split candidates over CPUs 0-4 and run kub_rank.gp
FAM=$1; IN=$2; OUT=$3; MINR=$4; NP=${5:-5}
GP=/root/yukon/ec-rank/tools/pari/bin/gp
SRC=/root/yukon/ec-rank/submission/search/gpu-table-sieve/src
mkdir -p "$OUT.found"
split -n r/$NP -d "$IN" "$OUT.part"
for i in $(seq 0 $((NP-1))); do
  f=$(printf "%s.part%02d" "$OUT" $i)
  KUB_FAMS=$SRC/fams.txt KUB_FAM=$FAM KUB_IN=$f KUB_MINRANK=$MINR EC_OUT=$OUT.found KUB_TMAX=${KUB_TMAX:-120} KUB_HCAP=${KUB_HCAP:-1e9} KUB_WSIGN=${KUB_WSIGN:-0} taskset -c $i $GP -q /root/yukon/ec-rank/submission/search/terrapinelf/kub_rank.gp > $f.out 2>&1 &
done
wait
cat $OUT.part*.out > $OUT.ranked
