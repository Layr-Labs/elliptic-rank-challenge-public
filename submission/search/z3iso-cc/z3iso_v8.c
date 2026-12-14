// z3iso.c -- our own search for Z/3 curves  E: y^2 + 3u*x*y + N*y = x^3,  D = u^3 - N,  Delta = 27 N^3 D.
// Idea (public method of gunjoh001 submissions 87bb569f/237bf8bf/dbd347e5; rank bound rule = kaankolcu z3sel):
//   rank <= n + k, n = #primes of N (3 | N), k = #primes p = 1 mod 3 dividing D, with equality of the Selmer bound when
//   every prime of N (incl. 3) is a cube mod every such p, every prime q != 3 of N is +-1 mod 9, v3(N) = 1, u != N/3 mod 3.
// K-side search: choose s seed primes q (+-1 mod 9) of N; compatible split primes = those p where 3 and all seeds are cubes;
//   choose k of them, K = prod p; D = sigma * m * K (m = product of inert primes, given list); solve u^3 = D mod 27*Q (CRT);
//   N = u^3 - D; cofactor C = N / (3 Q) must be +- a product of primes +-1 mod 9, each a cube mod every p; need >= c new primes.
// v2: MODE env Z3MODE=0 (q=+-1 mod 9, u!=N/3 mod 3, bound n+k) or 1 (any q incl 2, u=N/3 mod 3, bound n+k-1);
//     incremental K mod q, cube-root tables, CRT basis.
// v8b: MODE 6 = MODE 3 with 3 | u allowed (al >= 2, be = 0: z3sel <b>, trivial when N = +-1 mod 9): bound omega(N) + k
// v8: MODE 5 = (a, b) = (9v, 9N''), v3(b) = 2, al >= 2 (z3sel row <b>), N'' = 3v^3 - D'' = +-1 mod 9, q = +-1 mod 9: bound n + k (n counts 3)
// v6: MODE 3 (a=3u, 3!|N, N=+-1 mod 9, q=+-1 mod 9, bound n'+k, p no 3-cube) and MODE 4 (a=3u, 3!|N, W=units, bound n'+k-1)
// v5: early compat checks in trial division, 128-bit Miller-Rabin for the last cofactor (prime -> automatically compatible)
// v4: MODE 2 = 3 !| a (a = S directly), 3 !| N, D = S^3 - 27N, bound = omega(N) + k - 1, split primes need not have 3 cube
// v3: Nagao trace score S1(B) = sum_{p<=B good, p>3} (2-a_p)/(p+1) log p printed at each HIT (a_p by Legendre sums)
// usage: z3iso R S K HMAX SHARD NSHARDS PMAX QMAX MLIST [HMIN] [QMIN]
//   R target rank, S seeds, K split primes, c = R-1-S-K cofactor primes; MLIST comma list of D multipliers (e.g. 1,2,4,8)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

typedef __int128 i128;
typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef int64_t i64;

static int R, S, KK, C; static int MODE = 0; static int MOD0 = 27;
static double HMAX, HMIN = 0;
static int SHARD, NSH;
static int PMAX, QMAX, QMIN = 5;
static i64 mlist[256]; static int nm = 0;

static int *primes; static int np;
static int *sp; static int nsp;          // split primes p = 1 mod 3 with 3 a cube mod p, p <= PMAX
static int *ql; static int nql;          // seed candidates q = +-1 mod 9, QMIN <= q <= QMAX
static u64 **mask; static int W;         // mask[qi] bitset over sp: q cube mod p
static u64 *m3;                          // all-ones over sp (3 is cube by construction)
static int *qomega;                      // per q: primitive cube root of unity mod q (q=1 mod 3), else 0

static u64 cnt_seed = 0, cnt_k = 0, cnt_res = 0, cnt_u = 0, cnt_h = 0, cnt_quick = 0, cnt_fact = 0, cnt_hit = 0;

static u64 powmod(u64 b, u64 e, u64 m) { u128 r = 1, x = b % m; while (e) { if (e & 1) r = r * x % m; x = x * x % m; e >>= 1; } return (u64)r; }
static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }

static void sieve(int n) {
  char *c = calloc(n + 1, 1); primes = malloc(sizeof(int) * (n / 2 + 10)); np = 0;
  for (int i = 2; i <= n; i++) { if (!c[i]) { primes[np++] = i; for (long j = (long)i * i; j <= n; j += i) c[j] = 1; } }
  free(c);
}

// Miller-Rabin deterministic for 64-bit
static int isprime64(u64 n) {
  if (n < 2) return 0;
  static const u64 sm[] = {2,3,5,7,11,13,17,19,23,29,31,37};
  for (int i = 0; i < 12; i++) { if (n % sm[i] == 0) return n == sm[i]; }
  u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 12; i++) {
    u64 a = sm[i]; u64 x = powmod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    int ok = 0; for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
    if (!ok) return 0;
  }
  return 1;
}

static u128 mulmod128(u128 a, u128 b, u128 m) {
  if ((a >> 64) == 0 && (b >> 64) == 0 && (m >> 64) == 0) return (u128)((u64)((u128)(u64)a * (u64)b % (u64)m));
  u128 r = 0; a %= m; b %= m;
  while (b) { if (b & 1) { r += a; if (r >= m || r < a) r -= m; } b >>= 1; if (b) { u128 a2 = a << 1; if (a2 >= m || (a >> 127)) a2 -= m; a = a2; } }
  return r;
}
static u128 powmod128(u128 b, u128 e, u128 m) { u128 r = 1; b %= m; while (e) { if (e & 1) r = mulmod128(r, b, m); b = mulmod128(b, b, m); e >>= 1; } return r; }
static int isprime128(u128 n) {
  if (n < 2) return 0; if ((n >> 64) == 0) return isprime64((u64)n);
  static const u64 sm[] = {2,3,5,7,11,13,17,19,23,29,31,37,41};
  for (int i = 0; i < 13; i++) if (n % sm[i] == 0) return 0;
  u128 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 13; i++) { u128 x = powmod128(sm[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
    for (int r = 1; r < s; r++) { x = mulmod128(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
  return 1;
}

static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 rho(u64 n) {
  if (n % 2 == 0) return 2;
  for (u64 c = 1;; c++) {
    u64 x = 2, y = 2, d = 1, q = 1, ys = 2; int m = 128;
    u64 r = 1;
    do {
      x = y;
      for (u64 i = 0; i < r; i++) y = (mulmod(y, y, n) + c) % n;
      u64 k = 0;
      do {
        ys = y;
        for (int i = 0; i < m && k < r; i++, k++) { y = (mulmod(y, y, n) + c) % n; q = mulmod(q, x > y ? x - y : y - x, n); }
        d = gcd64(q, n);
      } while (k < r && d == 1);
      r <<= 1;
    } while (d == 1 && r < (1ULL << 40));
    if (d == n) { do { ys = (mulmod(ys, ys, n) + c) % n; d = gcd64(x > ys ? x - ys : ys - x, n); } while (d == 1); }
    if (d != n && d != 1) return d;
  }
}
// factor n (64-bit) into out[] (with multiplicity); returns count
static int factor64(u64 n, u64 *out, int cnt) {
  if (n == 1) return cnt;
  if (isprime64(n)) { out[cnt++] = n; return cnt; }
  u64 d = rho(n);
  cnt = factor64(d, out, cnt); return factor64(n / d, out, cnt);
}

static int iscube_mod(u64 x, u64 p) { // p prime = 1 mod 3
  x %= p; if (x == 0) return 0; return powmod(x, (p - 1) / 3, p) == 1;
}

// cube roots of a mod q (q prime); returns number of roots written to r[]
static int cuberoots(u64 a, u64 q, u64 omega, u64 *r) {
  a %= q;
  if (q == 3) { r[0] = a; return 1; }
  if (q % 3 == 2) { r[0] = powmod(a, (2 * q - 1) / 3, q); return 1; }
  if (a == 0) { r[0] = 0; return 1; }
  if (powmod(a, (q - 1) / 3, q) != 1) return 0;
  u64 x;
  if (q % 9 == 4) x = powmod(a, (2 * q + 1) / 9, q);
  else if (q % 9 == 7) x = powmod(a, (q + 2) / 9, q);
  else {
    // q = 1 mod 9: Adleman-Manders-Miller style. q-1 = 3^e * t, 3 !| t
    u64 t = q - 1; int e = 0; while (t % 3 == 0) { t /= 3; e++; }
    // find non-cube z
    u64 z = 2; while (powmod(z, (q - 1) / 3, q) == 1) z++;
    u64 g = powmod(z, t, q);              // generator of 3-Sylow
    // want x with x^3 = a. Let k with 3k = 1 mod t or 3k = -1 mod t
    u64 k3; int sgn;
    if (t % 3 == 1) { k3 = (2 * t + 1) / 3; sgn = 1; } // 3*k3 = 2t+1 = 1 mod t  -> a^{3 k3} = a * a^{2t}
    else { k3 = (t + 1) / 3; sgn = 1; }               // 3*k3 = t+1 = 1 mod t
    (void)sgn;
    // x0 = a^{k3}; then x0^3 = a * a^{(3k3-1)}, with a^{3k3-1} in 3-Sylow (since (3k3-1) multiple of t)
    u64 x0 = powmod(a, k3, q);
    u64 b = mulmod(powmod(x0, 3, q), powmod(a, q - 2, q), q); // b = x0^3 / a, an element of 3-Sylow subgroup
    // find h in 3-Sylow with h^3 = b^{-1}: brute discrete log in group of order 3^e generated by g
    u64 ord = 1; for (int i = 0; i < e; i++) ord *= 3;
    u64 binv = powmod(b, q - 2, q);
    // discrete log of binv base g: binv = g^j ; need j divisible by 3 (binv is a cube in Sylow since a is a cube)
    u64 j = 0, cur = 1; int found = 0;
    if (ord <= 200000) { for (j = 0; j < ord; j++) { if (cur == binv) { found = 1; break; } cur = mulmod(cur, g, q); } }
    else { // Pohlig-Hellman base 3
      u64 gi = powmod(g, q - 2, q); j = 0; u64 pw = 1; u64 gord3 = powmod(g, ord / 3, q); // element of order 3
      for (int i = 0; i < e; i++) {
        u64 h = mulmod(binv, powmod(gi, j, q), q);
        u64 hh = powmod(h, ord / (pw * 3), q);
        int d = (hh == 1) ? 0 : (hh == gord3 ? 1 : 2);
        j += d * pw; pw *= 3;
      }
      found = 1;
    }
    if (!found || j % 3) return 0;
    u64 h = powmod(g, j / 3, q);
    x = mulmod(x0, h, q);
  }
  if (powmod(x, 3, q) != a) return 0;
  r[0] = x; r[1] = mulmod(x, omega, q); r[2] = mulmod(r[1], omega, q);
  return 3;
}

static double HD(long double u, long double D) {
  if (MODE == 5) {
    long double a = 9.0L * u, b = 9.0L * (3.0L * u * u * u - D), a3 = a * a * a;
    long double c4 = fabsl(a * (a3 - 24.0L * b)), c6 = fabsl(-a3 * a3 + 36.0L * a3 * b - 216.0L * b * b);
    long double x = c4 > 0 ? logl(c4) / 4.0L : -1e9, y = c6 > 0 ? logl(c6) / 6.0L : -1e9;
    return (double)(x > y ? x : y);
  }
  if (MODE == 2) {
    long double s3 = u * u * u;
    long double c4 = fabsl(u * (s3 + 8.0L * D) / 9.0L);
    long double c6 = fabsl((s3 * s3 - 20.0L * s3 * D - 8.0L * D * D) / 27.0L);
    long double a = c4 > 0 ? logl(c4) / 4.0L : -1e9, b = c6 > 0 ? logl(c6) / 6.0L : -1e9;
    return (double)(a > b ? a : b);
  }
  long double u3 = u * u * u;
  long double c4 = fabsl(9.0L * u * (u3 + 8.0L * D));
  long double c6 = fabsl(27.0L * (u3 * u3 - 20.0L * u3 * D - 8.0L * D * D));
  long double a = c4 > 0 ? logl(c4) / 4.0L : -1e9, b = c6 > 0 ? logl(c6) / 6.0L : -1e9;
  return (double)(a > b ? a : b);
}


// Nagao score: E: y^2 + A x y + B y = x^3 ; #E(F_p) = p + 1 + sum_x chi((A x + B)^2 + 4 x^3)  ->  a_p = -sum_x chi(...)
static signed char *qrtab = NULL;
static double nagao(i128 A, i128 Bv, int Bmax) {
  if (!qrtab) qrtab = malloc(100001);
  double s = 0;
  for (int i = 0; i < np && primes[i] <= Bmax; i++) {
    int p = primes[i]; if (p < 5) continue;
    i128 am = A % p; if (am < 0) am += p; i128 bm = Bv % p; if (bm < 0) bm += p;
    long a = (long)am, b = (long)bm;
    // discriminant of curve: 27 N^3 D ... check p | B or p | (A^3 - 27 B)
    long disc = (b * b % p * b % p) * (((a * a % p * a - 27 * b) % p + p) % p) % p;
    if (disc == 0) continue;
    for (int x = 0; x < p; x++) qrtab[x] = -1;
    qrtab[0] = 0; for (long y = 1; y < p; y++) qrtab[y * y % p] = 1;
    long sum = 0;
    for (long x = 0; x < p; x++) { long t = (a * x + b) % p; long f = (t * t + 4 * (x * x % p) * x) % p; sum += qrtab[f]; }
    long ap = -sum;
    s += (2.0 - ap) / (p + 1.0) * log((double)p);
  }
  return s;
}

static void print128(FILE *f, i128 x) {
  char buf[64]; int i = 63; buf[i] = 0; int neg = x < 0; u128 y = neg ? -(u128)x : (u128)x;
  if (y == 0) buf[--i] = '0';
  while (y) { buf[--i] = '0' + (int)(y % 10); y /= 10; }
  if (neg) buf[--i] = '-';
  fputs(buf + i, f);
}

// current state
static int seeds[16]; static i64 Qprod;
static int kidx[16];
static int clist[1 << 16]; static int nclist;

// allowed u mod 27 for each D mod 27
static int A27[81][81]; static int nA27[81];

static double Umax_all, Dmax_all;
static time_t T0;
static char FIXSEEDS[512] = ""; static long double QPMAX = 0;

static void test_u(i128 u, i128 D, i64 m, int sigma, i128 Kv) {
  cnt_u++;
  double H = HD((long double)u, (long double)D);
  if (H >= HMAX || H < HMIN) return;
  cnt_h++;
  i128 u3 = u * u * u; i128 N = u3 - D;
  i128 Q3 = (i128)3 * Qprod;
  if (MODE == 5) { N = 3 * u3 - D; Q3 = Qprod; }
  if (MODE == 2) { if (N % 27 != 0) { fprintf(stderr, "BUG27\n"); return; } N /= 27; Q3 = Qprod; }
  if (MODE == 3 || MODE == 4 || MODE == 6) Q3 = Qprod;
  if (N % Q3 != 0) { fprintf(stderr, "BUG N mod Q\n"); return; }
  i128 Cf = N / Q3;
  if (Cf % 3 == 0) return; // v3(N) must be 1
  u128 aC = Cf < 0 ? -(u128)Cf : (u128)Cf;
  // gcd(u, N) = 1 needed: check seeds dividing u
  for (int i = 0; i < S; i++) { if (u % ql[seeds[i]] == 0) return; }
  // quick: cofactor a cube mod every chosen p
  for (int i = 0; i < KK; i++) {
    u64 p = sp[kidx[i]]; u64 cm = (u64)(aC % p);
    if (cm == 0) return; // p | N and p | D -> p | u: bad
    if (powmod(cm, (p - 1) / 3, p) != 1) return;
  }
  cnt_quick++;
  // factor cofactor with early checks
  u64 fac[128]; int nf = 0; int bigprime = 0; u128 bigp = 0;
  u128 rem = aC;
  for (int i = 0; i < np && (u128)primes[i] * primes[i] <= rem; i++) {
    u64 p = primes[i];
    if (rem % p == 0) {
      if (p == 3) return;
      if (MODE == 0 || MODE == 3 || MODE == 5 || MODE == 6) { if (p == 2) return; int r9 = p % 9; if (r9 != 1 && r9 != 8) return; }
      if (u % p == 0) return;
      for (int j = 0; j < KK; j++) { u64 pp = sp[kidx[j]]; if (p == pp) return; if (!iscube_mod(p, pp)) return; }
      while (rem % p == 0) { rem /= p; fac[nf++] = p; }
    }
    if (p > 1000000) break;
  }
  if (rem > 1) {
    if (rem >> 64) {
      if (isprime128(rem)) { bigprime = 1; bigp = rem; }   // last prime: automatically a cube mod every p and +-1 mod 9
      else { cnt_fact++;
        printf("BIG u="); print128(stdout, u); printf(" N="); print128(stdout, N); printf(" D="); print128(stdout, D);
        printf(" H=%.6f m=%ld\n", H, (long)m); fflush(stdout); return; }
    } else nf = factor64((u64)rem, fac, nf);
  }
  cnt_fact++;
  int newc = 0; u64 seen[128]; int ns = 0;
  for (int i = 0; i < nf; i++) {
    u64 l = fac[i];
    if (MODE == 0 || MODE == 3 || MODE == 5 || MODE == 6) { int r9 = l % 9; if (r9 != 1 && r9 != 8) return; } else if (l == 3) return;
    if (u % l == 0) return;
    for (int j = 0; j < KK; j++) { u64 p = sp[kidx[j]]; if (l == p) return; if (!iscube_mod(l, p)) return; }
    int dup = 0; for (int j = 0; j < S; j++) if ((u64)ql[seeds[j]] == l) dup = 1;
    for (int j = 0; j < ns; j++) if (seen[j] == l) dup = 1;
    if (!dup) { seen[ns++] = l; newc++; }
  }
  if (bigprime) newc++;
  int bound = (MODE == 0 || MODE == 5) ? 1 + S + newc + KK : (MODE == 1 || MODE == 3 || MODE == 6) ? S + newc + KK : S + newc + KK - 1;
  if (bound < R) return;
  cnt_hit++;
  i128 a1 = (MODE == 2) ? u : (MODE == 5 ? 9 * u : 3 * u); i128 b1 = (MODE == 5) ? 9 * N : N; double s443 = nagao(a1, b1, 443), s1000 = nagao(a1, b1, 1000);
  printf("HIT bound=%d H=%.6f S443=%.2f S1000=%.2f u=", bound, H, s443, s1000); print128(stdout, u);
  printf(" a="); print128(stdout, a1); printf(" N="); print128(stdout, b1); printf(" D="); print128(stdout, D);
  printf(" m=%ld seeds=", (long)m); for (int i = 0; i < S; i++) printf("%d%s", ql[seeds[i]], i + 1 < S ? "," : "");
  printf(" K="); for (int i = 0; i < KK; i++) printf("%d%s", sp[kidx[i]], i + 1 < KK ? "," : "");
  printf(" cof="); for (int i = 0; i < nf; i++) printf("%lu%s", (unsigned long)fac[i], i + 1 < nf ? "," : ""); if (bigprime) { printf(",P"); print128(stdout, (i128)bigp); }
  printf("\n"); fflush(stdout);
  (void)sigma; (void)Kv;
}


// per-seed-set CRT data
static i128 CRT_M; static i128 CRT_e[17]; // e[0] for MOD0 part, e[1+i] for seed i
static int *ctab[100000]; // cube-root tables for seeds (index by ql index), NULL if q too large
static u64 kmodv[17][16]; // kmodv[depth][i] = K_partial mod q_i
static u64 mmod[256][16];  // m mod q_i

static void setup_crt(void) {
  CRT_M = (i128)MOD0 * Qprod;
  // e0: = 1 mod MOD0, 0 mod Q
  { u64 Qm = (u64)(Qprod % MOD0); u64 inv = 0; for (u64 x = 1; x < (u64)MOD0; x++) if ((Qm * x) % MOD0 == 1) { inv = x; break; }
    CRT_e[0] = ((i128)Qprod * inv) % CRT_M; }
  for (int i = 0; i < S; i++) {
    u64 q = ql[seeds[i]]; i128 Mi = CRT_M / q; u64 mi = (u64)(Mi % q); u64 inv = powmod(mi, q - 2, q);
    CRT_e[1 + i] = (Mi * inv) % CRT_M;
  }
}

static void do_D(i128 Kv, i64 m, int mi, int sigma) {
  i128 D = (i128)sigma * m * Kv;
  int dm27 = (int)(((D % MOD0) + MOD0) % MOD0);
  if (nA27[dm27] == 0) return;
  u64 roots[16][3]; int nr[16];
  for (int i = 0; i < S; i++) {
    u64 q = ql[seeds[i]];
    u64 dq = mulmod(kmodv[KK][i], mmod[mi][i], q); if (sigma < 0 && dq) dq = q - dq;
    if (MODE == 5) dq = mulmod(dq, powmod(3, q - 2, q), q);
    if (ctab[seeds[i]]) {
      int r0 = ctab[seeds[i]][dq];
      if (r0 < 0) return;
      roots[i][0] = r0;
      if (q % 3 == 1 && dq != 0) { nr[i] = 3; roots[i][1] = mulmod(r0, qomega[seeds[i]], q); roots[i][2] = mulmod(roots[i][1], qomega[seeds[i]], q); }
      else nr[i] = 1;
    } else {
      nr[i] = cuberoots(dq, q, qomega[seeds[i]], roots[i]);
      if (nr[i] == 0) return;
    }
  }
  i128 M = CRT_M;
  i128 Um = (i128)Umax_all + 1;
  int tot = 1; for (int i = 0; i < S; i++) tot *= nr[i];
  for (int a = 0; a < nA27[dm27]; a++) {
    i128 base = (CRT_e[0] * A27[dm27][a]) % M;
    for (int comb = 0; comb < tot; comb++) {
      int cc = comb; i128 r = base;
      for (int i = 0; i < S; i++) { int ri = cc % nr[i]; cc /= nr[i]; r += CRT_e[1 + i] * (i128)roots[i][ri]; }
      r %= M;
      cnt_res++;
      for (i128 u = (r == 0 ? M : r); u <= Um; u += M) test_u(u, D, m, sigma, Kv);
    }
  }
}

static long double KMAX;
static void kdfs(int depth, int start, i128 prod) {
  if (depth == KK) {
    cnt_k++;
    for (int mi = 0; mi < nm; mi++) {
      if ((long double)prod * mlist[mi] > Dmax_all) continue;
      do_D(prod, mlist[mi], mi, 1); do_D(prod, mlist[mi], mi, -1);
    }
    return;
  }
  int rem = KK - depth;
  for (int i = start; i <= nclist - rem; i++) {
    i64 p = sp[clist[i]];
    long double lp = (long double)prod; for (int j = 0; j < rem; j++) lp *= p;
    if (lp > KMAX) break;
    kidx[depth] = clist[i];
    for (int j = 0; j < S; j++) { u64 q = ql[seeds[j]]; kmodv[depth + 1][j] = mulmod(kmodv[depth][j], (u64)p % q, q); }
    kdfs(depth + 1, i + 1, prod * p);
  }
}

static double NMAX;
static void sdfs(int depth, int start, u64 *bits) {
  if (depth == S) {
    // shard by hash of seeds
    u64 h = 1469598103934665603ULL; for (int i = 0; i < S; i++) { h ^= (u64)seeds[i]; h *= 1099511628211ULL; }
    if ((int)(h % NSH) != SHARD) return;
    if (FIXSEEDS[0]) { char buf[512]; int o = 0; for (int i = 0; i < S; i++) o += sprintf(buf + o, "%d%s", ql[seeds[i]], i + 1 < S ? "," : ""); if (strcmp(buf, FIXSEEDS)) return; }
    cnt_seed++;
    if ((cnt_seed & 0xFFFFF) == 0) { fprintf(stderr, "prog seeds=%lu q1=%d q2=%d kcombos=%lu res=%lu u=%lu h=%lu quick=%lu hits=%lu t=%lds\n", (unsigned long)cnt_seed, ql[seeds[0]], S > 1 ? ql[seeds[1]] : 0, (unsigned long)cnt_k, (unsigned long)cnt_res, (unsigned long)cnt_u, (unsigned long)cnt_h, (unsigned long)cnt_quick, (unsigned long)cnt_hit, (long)(time(NULL) - T0)); }
    nclist = 0;
    for (int w = 0; w < W; w++) { u64 x = bits[w]; while (x) { int b = __builtin_ctzll(x); x &= x - 1; clist[nclist++] = w * 64 + b; } }
    if (nclist < KK) return;
    setup_crt();
    for (int j = 0; j < S; j++) { u64 q = ql[seeds[j]]; kmodv[0][j] = 1 % q; for (int mi = 0; mi < nm; mi++) mmod[mi][j] = (u64)(mlist[mi] % (i64)q); }
    kdfs(0, 0, 1);
    return;
  }
  u64 nb[W];
  int rem = S - depth; // seeds still to choose including this
  for (int i = start; i < nql; i++) {
    i64 q = ql[i];
    // prune: 3*Qprod*q^rem*q^C > NMAX (cofactor primes > largest seed)
    long double lp = 3.0L * Qprod; for (int j = 0; j < rem + C; j++) lp *= q;
    if (lp > NMAX) break;
    if (QPMAX > 0) { long double lq = (long double)Qprod; for (int j = 0; j < rem; j++) lq *= q; if (lq > QPMAX) break; }
    int pc = 0;
    for (int w = 0; w < W; w++) { nb[w] = bits[w] & mask[i][w]; pc += __builtin_popcountll(nb[w]); }
    if (pc < KK) continue;
    seeds[depth] = i; i64 save = Qprod; Qprod *= q;
    sdfs(depth + 1, i + 1, nb);
    Qprod = save;
  }
}

int main(int argc, char **argv) {
  if (argc < 10) { fprintf(stderr, "usage: z3iso R S K HMAX SHARD NSHARDS PMAX QMAX MLIST [HMIN] [QMIN] [KMAXLOG10]\n"); return 1; }
  if (getenv("Z3MODE")) MODE = atoi(getenv("Z3MODE"));
  if (getenv("Z3SEEDS")) strncpy(FIXSEEDS, getenv("Z3SEEDS"), 500);
  if (getenv("Z3QPMAX")) QPMAX = strtold(getenv("Z3QPMAX"), NULL);
  R = atoi(argv[1]); S = atoi(argv[2]); KK = atoi(argv[3]); HMAX = atof(argv[4]);
  SHARD = atoi(argv[5]); NSH = atoi(argv[6]); PMAX = atoi(argv[7]); QMAX = atoi(argv[8]);
  { char *s = strdup(argv[9]); char *t = strtok(s, ","); while (t) { mlist[nm++] = atoll(t); t = strtok(NULL, ","); } }
  if (argc > 10) HMIN = atof(argv[10]);
  if (MODE != 0 && MODE != 3 && MODE != 5 && MODE != 6) QMIN = 2;
  if (argc > 11) QMIN = atoi(argv[11]);
  C = (MODE == 0 || MODE == 5) ? R - 1 - S - KK : (MODE == 1 || MODE == 3 || MODE == 6) ? R - S - KK : R - S - KK + 1; if (C < 0) { fprintf(stderr, "c<0\n"); return 1; }
  int lim = PMAX > QMAX ? PMAX : QMAX; if (lim < 1000100) lim = 1000100;
  sieve(lim);
  sp = malloc(sizeof(int) * np); nsp = 0;
  for (int i = 0; i < np; i++) { int p = primes[i]; if (p > PMAX) break; if (MODE >= 2 && MODE != 5) { if (p % 3 == 1) sp[nsp++] = p; } else if (p % 3 == 1 && p > 7 && iscube_mod(3, p)) sp[nsp++] = p; }
  W = (nsp + 63) / 64;
  ql = malloc(sizeof(int) * np); nql = 0;
  for (int i = 0; i < np; i++) { int q = primes[i]; if (q > QMAX) break; if (q < QMIN) continue; if (MODE == 0 || MODE == 3 || MODE == 5 || MODE == 6) { if (q % 9 == 1 || q % 9 == 8) ql[nql++] = q; } else { if (q != 3) ql[nql++] = q; } }
  mask = malloc(sizeof(u64 *) * nql); qomega = malloc(sizeof(int) * nql);
  for (int i = 0; i < nql; i++) {
    mask[i] = calloc(W, sizeof(u64)); u64 q = ql[i];
    for (int j = 0; j < nsp; j++) { u64 p = sp[j]; if (p != q && iscube_mod(q, p)) mask[i][j / 64] |= 1ULL << (j % 64); }
    qomega[i] = 0;
    if (q % 3 == 1) { for (u64 g = 2;; g++) { u64 w = powmod(g, (q - 1) / 3, q); if (w != 1) { qomega[i] = (int)w; break; } } }
  }
  for (int i = 0; i < nql; i++) {
    int q = ql[i]; ctab[i] = NULL; if (q > 40000 || i >= 100000) continue;
    ctab[i] = malloc(sizeof(int) * q); for (int x = 0; x < q; x++) ctab[i][x] = -1;
    for (int y = 0; y < q; y++) { int c = (int)((u64)y * y % q * y % q); if (ctab[i][c] < 0) ctab[i][c] = y; }
  }
  m3 = malloc(sizeof(u64) * W); for (int w = 0; w < W; w++) m3[w] = ~0ULL;
  if (nsp % 64) m3[W - 1] = (1ULL << (nsp % 64)) - 1;
  // allowed u mod 27 per D mod 27: u != 0 mod 3, N = u^3 - D = 3 or 24 mod 27, u mod 3 != (N/3) mod 3
  if (MODE == 0) {
  for (int d = 0; d < 27; d++) { nA27[d] = 0;
    for (int u = 0; u < 27; u++) { if (u % 3 == 0) continue; int N = ((u * u * u - d) % 27 + 27) % 27; if (N != 3 && N != 24) continue;
      int n3 = (N / 3) % 3; if (u % 3 == n3) continue; A27[d][nA27[d]++] = u; } }
  } else if (MODE == 5) {
    MOD0 = 9;
    for (int d = 0; d < 27; d++) { nA27[d] = 0; if (d >= 9) continue;
      for (int v = 0; v < 9; v++) { int N = ((3 * v * v * v - d) % 9 + 9) % 9; if (N == 1 || N == 8) A27[d][nA27[d]++] = v; } }
  } else if (MODE == 6) {
    MOD0 = 27;
    for (int d = 0; d < 27; d++) { nA27[d] = 0;
      for (int u = 0; u < 27; u++) { int N = ((u * u * u - d) % 27 + 27) % 27; if (N % 3 == 0) continue;
        if (!(N % 9 == 1 || N % 9 == 8)) continue;
        if (u % 3 != 0) { int u3 = (u * u * u) % 27; int s19 = 0; for (int x = 0; x < 27; x++) if ((x * u3) % 27 == N) { s19 = (x == 19); break; } if (s19) continue; }
        A27[d][nA27[d]++] = u; } }
  } else if (MODE == 3 || MODE == 4) {
    MOD0 = 27;
    for (int d = 0; d < 27; d++) { nA27[d] = 0;
      for (int u = 0; u < 27; u++) { if (u % 3 == 0) continue; int N = ((u * u * u - d) % 27 + 27) % 27; if (N % 3 == 0) continue;
        int pm1 = (N % 9 == 1 || N % 9 == 8);
        int u3 = (u * u * u) % 27; int s19 = 0; for (int x = 0; x < 27; x++) if ((x * u3) % 27 == N) { s19 = (x == 19); break; }
        int good = (MODE == 3) ? (pm1 && !s19) : (!pm1 || s19);
        if (good) A27[d][nA27[d]++] = u; } }
  } else if (MODE == 2) {
    MOD0 = 81;
    for (int d = 0; d < 81; d++) { nA27[d] = 0;
      for (int u = 0; u < 81; u++) { if (u % 3 == 0) continue; int N = ((u * u * u - d) % 81 + 81) % 81; if (N % 27 != 0) continue; if (N == 0) continue;
        A27[d][nA27[d]++] = u; } }
  } else {
    MOD0 = 9;
    for (int d = 0; d < 27; d++) { nA27[d] = 0; if (d >= 9) continue;
      for (int u = 0; u < 9; u++) { if (u % 3 == 0) continue; int N = ((u * u * u - d) % 9 + 9) % 9; if (N != 3 && N != 6) continue;
        int n3 = (N / 3) % 3; if (u % 3 != n3) continue; A27[d][nA27[d]++] = u; } }
  }
  Umax_all = exp(HMAX) / 1.70;           // |u| bound (c6 ~ 27 u^6, c4 ~ 9u^4 or 12.5 u^4)
  Dmax_all = exp(3 * HMAX) / 14.0;      // |D| bound (c6 ~ 216 D^2)
  NMAX = Umax_all * Umax_all * Umax_all + Dmax_all;
  if (MODE == 5) { Umax_all = exp(HMAX) * 0.2; NMAX = 0.025 * exp(3 * HMAX) + 3 * Umax_all * Umax_all * Umax_all; Dmax_all = NMAX; }
  if (MODE == 2) { Umax_all = exp(HMAX) * 1.74; Dmax_all = exp(3 * HMAX) * 1.84; NMAX = (Umax_all * Umax_all * Umax_all + Dmax_all) / 27.0; }
  KMAX = Dmax_all;
  if (argc > 12) { double kl = atof(argv[12]); long double kk = powl(10.0L, kl); if (kk < KMAX) KMAX = kk; }
  fprintf(stderr, "MODE=%d R=%d S=%d K=%d C=%d HMAX=%.6f nsp=%d nql=%d Umax=%.3e Dmax=%.3e NMAX=%.3e KMAX=%.3Le\n", MODE, R, S, KK, C, HMAX, nsp, nql, Umax_all, Dmax_all, NMAX, KMAX);
  Qprod = 1;
  time_t t0 = time(NULL); T0 = t0;
  sdfs(0, 0, m3);
  fprintf(stderr, "done seeds=%lu kcombos=%lu res=%lu u=%lu h=%lu quick=%lu fact=%lu hits=%lu time=%lds\n",
    (unsigned long)cnt_seed, (unsigned long)cnt_k, (unsigned long)cnt_res, (unsigned long)cnt_u, (unsigned long)cnt_h, (unsigned long)cnt_quick,
    (unsigned long)cnt_fact, (unsigned long)cnt_hit, (long)(time(NULL) - t0));
  return 0;
}
