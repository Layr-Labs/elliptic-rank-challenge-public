#!/bin/bash
# z5class.sh T N ROLE HLO HHI -- one Z/5 progression-class shell (zereraz's kubg class mode: KUB_QRICH=KUB_QRICHMAX=T, KUB_PROG=N, KUB_ROLE).
# N=0: dense inner (no KUB_PROG), i.e. outer value with exactly T primes of W, every inner value of the shell.
# Cuts default 8.5/22/32, S(700) exit 12.5, S(1e5) >= 50 (looser than zereraz rank-9 settings 9.5/24/34/14/55 so borderline rank-9 curves pass)
T=$1; N=$2; R=$3; HLO=$4; HHI=$5; QLO=${QLO:-1}; QHI=${QHI:-100000000000}; TAG=t${T}n${N}${R}_${HLO}_${HHI}; [ "$QLO" != 1 ] && TAG=${TAG}_q$QLO; [ "$QHI" != 100000000000 ] && TAG=${TAG}_to$QHI; TAG=${TAG}${TAGX:-}; D=/root/ecrank-work/z5p/$TAG; mkdir -p $D; cd $D   # QLO env: first outer value (complement of a paused shell)
export KUB_FAMS=/root/yukon/ec-rank/submission/search/gpu-table-sieve/src/fams.txt KUB_TABDIR=/root/ecrank-work/z5/tabs
echo "$(date -u +%T) z5p $TAG start" >> ../z5p.log
nohup /root/ecrank-work/pipe/rankstream2.sh $D 5 20.4364 0 9 "z5p $TAG done" /root/ecrank-work/z5p/z5p.log 10,11,12,13,14 > /dev/null 2>&1 &
PE=""; [ "$N" != 0 ] && PE="KUB_PROG=$N"
env $PE KUB_QRICH=$T KUB_QRICHMAX=$T KUB_ROLE=$R KUB_HMIN=$HLO KUB_THR4=${THR4:-50} KUB_TA=${TA:-12.5} KUB_BATCHLOG=28 taskset -c 0-3 /root/ecrank-work/bin/kubg sieve 5 $HHI $QLO $QHI ${C1:-8.5} ${C2:-22} ${C3:-32} 3 2> $R.sv.log > $R.txt
echo "$(date -u +%T) z5p $TAG done: $(grep -h '^done' $R.sv.log)" >> ../z5p.log
