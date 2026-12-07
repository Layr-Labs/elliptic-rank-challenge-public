#!/bin/bash
# errfix9.sh -- re-rank Z/5 class curves that came back lb = -1 from a streaming ranker (wall-clock alarm TMAX=60 under CPU sharing;
# the printed time is CPU time) with TMAX 1800 on core 4. A row is marked done only if the re-rank resolves it (lb >= 0).
cd /root/ecrank-work/z5p; GP=/root/yukon/ec-rank/tools/pari/bin/gp; mkdir -p errfix errfix/found
cat $(ls -d */ | grep -v -e errfix -e amb | sed "s%/$%/ranked.txt%") 2>/dev/null | awk 'NF==10 && $7<0' | sort -u > errfix/err.txt
comm -13 <(sort -u errfix/done.txt 2>/dev/null) errfix/err.txt > errfix/todo.txt
[ -s errfix/todo.txt ] || exit 0
while read -r line; do
  set -- $line; echo "$1 $2 $3 $4 $5 $6" > errfix/one6.txt
  FAM=5 HCAP=20.4364 WSIGN=0 IN=errfix/one6.txt taskset -c 4 $GP -q /root/ecrank-work/pipe/filt.gp 2>/dev/null > errfix/one.f
  out=$(MINR=9 EFFORT=1 TMAX=1800 OUTDIR=/root/ecrank-work/z5p/errfix/found IN=errfix/one.f taskset -c 4 $GP -q /root/ecrank-work/pipe/rank.gp 2>/dev/null)
  echo "$out" >> errfix/ranked.txt
  lb=$(echo "$out" | head -1 | awk '{print $7}'); [ -n "$lb" ] && [ "$lb" -ge 0 ] 2>/dev/null && echo "$line" >> errfix/done.txt
done < errfix/todo.txt
echo "$(date -u +%T) errfix9 pass: $(wc -l < errfix/todo.txt) curves re-ranked (TMAX 1800); unresolved $(comm -13 <(sort -u errfix/done.txt) errfix/err.txt | wc -l); found now $(ls errfix/found/*.ec 2>/dev/null | wc -l)" >> z5p.log
