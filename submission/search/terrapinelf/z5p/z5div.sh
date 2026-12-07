#!/bin/bash
# z5div.sh T N ROLE HLO HHI DIVS -- one Z/5 class shell (zereraz's kubg class mode: outer value with exactly T primes of W={7..47},
# inner divisible by >= N further primes of W (N=0: dense inner); ROLE A: outer = larger, B: outer = smaller) restricted with the
# terrapinelf kubg patch KUB_DIVS (every prime power in DIVS divides p*q; e.g. 4,9,5 <=> 180 | pq), shell [HLO,HHI) of the integral model.
# Why: high-rank Z/5 curves are strongly enriched in 4|pq, 9|pq, 5|pq (ledger rank-8/9 curves and our own rank-8: 180|pq in 33-44 % at a base rate of 1.9 %).
# Cuts 8/21/31, S(700) exit 12, S(1e5) >= 48 (one unit looser: 2|pq, 3|pq, 5|pq take away the forced good-reduction terms a_3 = -1, a_5 in {1,-4} from S); streaming ranker (any root number, MINR 9) on cores 10-14.
T=$1; N=$2; R=$3; HLO=$4; HHI=$5; DV=$6; QLO=${QLO:-1}; TAG=d${DV//,/x}_t${T}n${N}${R}_${HLO}_${HHI}; [ "$QLO" != 1 ] && TAG=${TAG}_q$QLO; D=/root/ecrank-work/z5p/$TAG; mkdir -p $D; cd $D
export KUB_FAMS=/root/yukon/ec-rank/submission/search/gpu-table-sieve/src/fams.txt KUB_TABDIR=/root/ecrank-work/z5/tabs
echo "$(date -u +%T) z5p $TAG start" >> ../z5p.log
nohup /root/ecrank-work/pipe/rankstream2.sh $D 5 20.4364 0 9 "z5p $TAG done" /root/ecrank-work/z5p/z5p.log 10,11,12,13,14 > /dev/null 2>&1 &
PE=""; [ "$N" != 0 ] && PE="KUB_PROG=$N"
env $PE KUB_DIVS=$DV KUB_QRICH=$T KUB_QRICHMAX=$T KUB_ROLE=$R KUB_HMIN=$HLO KUB_THR4=${THR4:-48} KUB_TA=${TA:-12} KUB_BATCHLOG=28 taskset -c 0-3 /root/ecrank-work/bin/kubg_div sieve 5 $HHI $QLO 100000000000 ${C1:-8} ${C2:-21} ${C3:-31} 3 2> $R.sv.log > $R.txt
echo "$(date -u +%T) z5p $TAG done: $(grep -h '^done' $R.sv.log)" >> ../z5p.log
