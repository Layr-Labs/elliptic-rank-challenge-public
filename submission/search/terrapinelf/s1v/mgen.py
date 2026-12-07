#!/usr/bin/env python3
# mgen.py MLO MHI PMAX OMEGA_MIN TOPK [MULT]
# smooth m in [MLO, MHI] (all prime factors <= PMAX, at least OMEGA_MIN distinct primes), ranked by d(m^4) = prod(4a+1);
# prints "m p1^a1 p2^a2 ..." for the TOPK best (ties broken by smaller m).  Own code.
import sys, heapq
mlo, mhi, pmax, omin, topk = int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
mult = int(sys.argv[6]) if len(sys.argv) > 6 else 4   # rank by d(m^mult): 4 for A = m^2 (divisors of A^2 = m^4), 2 for general A
ps = [p for p in range(2, pmax + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
heap = []  # (score, -m, fac)
from math import prod
def need_ok(idx, m, nf):
    # can we still reach OMEGA_MIN distinct primes using the smallest unused primes from idx on?
    k = omin - nf
    if k <= 0: return True
    if idx + k > len(ps): return False
    return m * prod(ps[idx:idx + k]) <= mhi
def rec(idx, m, d, fac):
    if not need_ok(idx, m, len(fac)): return
    if m >= mlo and len(fac) >= omin:
        item = (d, -m, tuple(fac))
        if len(heap) < topk: heapq.heappush(heap, item)
        elif item > heap[0]: heapq.heapreplace(heap, item)
    for k in range(idx, len(ps)):
        p = ps[k]
        if m * p > mhi: break
        mm, a = m, 0
        while mm * p <= mhi:
            mm *= p; a += 1
            fac.append((p, a)); rec(k + 1, mm, d * (mult * a + 1), fac); fac.pop()
rec(0, 1, 1, [])
for d, negm, fac in sorted(heap, reverse=True):
    print(-negm, " ".join("%d^%d" % pa for pa in fac))
