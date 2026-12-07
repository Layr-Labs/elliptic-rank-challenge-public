// s1v.cu -- GPU search for full-2-torsion curves E_{A,w}: y^2 = x (x - A)(x + w) with A = m^2 a perfect square,
// carrying two "s = 1" integral points (x(x - A) and x + w both perfect squares).  Own code (terrapinelf, Claude Opus 5.5).
//
// Method (credited in the submission note): integral-point voting on y^2 = x(x-A)(x+w) and the closed-form s = 1 pair
// intersection w = u_i^2 - x_i = u_j^2 - x_j, D = u_i - u_j | x_i - x_j (public notes of earlier submissions); square A makes
// the 2-isogenous curve E/<(0,0)> a Z/4 curve of the same rank.  Everything in this file is written from scratch.
//
// For every m of the input list: the s = 1 abscissae x come from factor pairs e f = A^2 = m^4, x = (A + (e+f)/2)/2 (and A - x),
// with e in [A/R, A).  Every pair x_i > x_j is tested on the GPU: the 300-smooth part of Delta = x_i - x_j is split off by trial
// division, its divisors D in the window allowed by the height bound are enumerated, and w = u_i^2 - x_i with
// u_i = (D + Delta/D)/2 is kept when H_int(A,w) = (1/4) log(16 (w^2 + A w + A^2)) <= HMAX.  A second kernel computes the
// Mestre-Nagao sums S(B) = sum_{5 <= p < B} -a_p log(p)/p of every survivor from Legendre tables (a_p of y^2 = X(X-1)(X+mu),
// mu = w/A mod p; A is a square so no twist character), and the host prints the survivors above the cut-offs.
//
// usage: s1v MFILE HMAX R T300 T1000 T2000 [PD] [MSKIP] [MCOUNT]   > cand.txt      (progress on stderr)
// output line: m w x_i x_j S300 S1000 S2000 S5000 Hint   (env S1V_T50, S1V_T5000: extra cut-offs; S1V_NMAX: max points per side)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
#include <cuda_runtime.h>
typedef __int128 i128;
typedef unsigned __int128 u128;
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(2); } } while (0)

// ------------------------------------------------------------------ small primes for the D factorisation
#define NPD_MAX 64
__constant__ unsigned c_pd[NPD_MAX];          // odd primes 3..PD
__constant__ unsigned long long c_pdinv64[NPD_MAX];   // floor(2^64 / p)
__constant__ unsigned long long c_pd2_64[NPD_MAX];    // 2^64 mod p
__constant__ u128 c_pdinvmod[NPD_MAX];        // p^-1 mod 2^128 (exact division)
__constant__ int c_npd;

__device__ __forceinline__ unsigned mod64_small(unsigned long long x, unsigned p, unsigned long long inv) {
    unsigned long long q = __umul64hi(x, inv);
    unsigned long long r = x - q * p;
    while (r >= p) r -= p;
    return (unsigned)r;
}
__device__ __forceinline__ unsigned mod128_small(u128 x, int k) {
    unsigned p = c_pd[k]; unsigned long long inv = c_pdinv64[k];
    unsigned long long hi = (unsigned long long)(x >> 64), lo = (unsigned long long)x;
    unsigned a = mod64_small(hi, p, inv), b = mod64_small(lo, p, inv);
    unsigned long long t = (unsigned long long)a * c_pd2_64[k] + b;
    return mod64_small(t, p, inv);
}
__device__ __forceinline__ u128 isqrt128(u128 n) {   // floor(sqrt(n))
    if (n == 0) return 0;
    double d = sqrt((double)n);
    u128 r = (u128)d;
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

struct Hit { int i, j; long long whi; unsigned long long wlo; };   // w = whi * 2^64 + wlo (signed i128)

__host__ __device__ __forceinline__ i128 hit_w(const Hit &h) { return (i128)(((u128)(unsigned long long)h.whi << 64) | h.wlo); }


// stage-1 Mestre-Nagao data for primes 5..300 (inline in the pair kernel); per-A constants updated for every m
#define NP1 60
__constant__ unsigned c_p1[NP1];
__constant__ unsigned long long c_p1inv64[NP1], c_p12_64[NP1];
__constant__ unsigned c_p1ofs[NP1], c_p1ofs1[NP1];
__constant__ unsigned short c_invA1[NP1];
__constant__ unsigned char c_pdm1[NP1];
__constant__ int c_np1, c_n50;
__constant__ int c_T50, c_T300, c_tonly, c_nos1;
__device__ __forceinline__ unsigned mod128s_1(i128 xs, int k) {
    unsigned p = c_p1[k]; unsigned long long inv = c_p1inv64[k];
    bool neg = xs < 0; u128 x = neg ? (u128)(-xs) : (u128)xs;
    unsigned a = mod64_small((unsigned long long)(x >> 64), p, inv), b = mod64_small((unsigned long long)x, p, inv);
    unsigned r = mod64_small((unsigned long long)a * c_p12_64[k] + b, p, inv);
    return (neg && r) ? p - r : r;
}
__device__ __forceinline__ bool stage1(i128 w, const short *tab, const signed char *chi) {
    int s = 0;
    for (int k = 0; k < c_np1; k++) {
        unsigned p = c_p1[k], wm = mod128s_1(w, k);
        if (c_pdm1[k] == 1) { int ap = chi[c_p1ofs[k] + wm]; s += (int)lrintf(-ap * 64.0f * __logf((float)p) / p); }
        else { int v = tab[c_p1ofs[k] + (unsigned)(((unsigned long long)wm * c_invA1[k]) % p)]; s += c_pdm1[k] ? -v : v; }
        if (k + 1 == c_n50 && s < c_T50) return false;
    }
    return s >= c_T300;
}


// faster stage 1: w mod p = (u mod p)^2 - (x_i mod p), with x_i mod p precomputed per point (Xm[i * NP1 + k])
__device__ __forceinline__ bool stage1u(unsigned long long u, const unsigned short *xm, const short *tab, const signed char *chi) {
    int s = 0;
    for (int k = 0; k < c_np1; k++) {
        unsigned p = c_p1[k];
        unsigned um = mod64_small(u, p, c_p1inv64[k]);
        unsigned wm = (unsigned)(((unsigned long long)um * um + p - xm[k]) % p);
        if (c_pdm1[k] == 1) { int ap = chi[c_p1ofs[k] + wm]; s += (int)lrintf(-ap * 64.0f * __logf((float)p) / p); }
        else { int v = tab[c_p1ofs[k] + (unsigned)(((unsigned long long)wm * c_invA1[k]) % p)]; s += c_pdm1[k] ? -v : v; }
        if (k + 1 == c_n50 && s < c_T50) return false;
    }
    return s >= c_T300;
}


// stage 1 with per-A lookup tables: contribution table tA[ofs1[k] + (w mod p)] (twist by chi(A) and the p | A case folded in),
// square table sq[ofs1[k] + r] = r^2 mod p; only 32-bit work besides one 64-bit Barrett reduction per prime
__device__ __forceinline__ bool stage1t(unsigned long long u, const unsigned short *xm, const short *tA, const unsigned short *sq) {
    int s = 0;
    for (int k = 0; k < c_np1; k++) {
        unsigned p = c_p1[k], o = c_p1ofs1[k];
        unsigned um = mod64_small(u, p, c_p1inv64[k]);
        unsigned wm = sq[o + um] + p - xm[k]; if (wm >= p) wm -= p;
        s += tA[o + wm];
        if (k + 1 == c_n50 && s < c_T50) return false;
    }
    return s >= c_T300;
}

// pair kernel: k-th pair of the triangle (i > j) over a range of k
__global__ void pair_kernel(const i128 *X, int N, long long k0, long long nk, i128 A, i128 Wlo, i128 Whi,
                            Hit *hits, unsigned *nhits, unsigned cap, unsigned long long *nwin, const short *tab, const signed char *chi, const unsigned short *Xm, const int *PL, const short *tA, const unsigned short *sq) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long stride = (long long)gridDim.x * blockDim.x;
    unsigned long long mywin = 0;
    for (long long kk = t; kk < nk; kk += stride) {
        long long k = k0 + kk;
        // k -> (i, j), i >= 1, j < i: k = i(i-1)/2 + j
        long long i, j;
        if (PL) { i = PL[2 * k]; j = PL[2 * k + 1]; }      // explicit pair list (torsion-voter lane)
        else {
        i = (long long)((1.0 + sqrt(1.0 + 8.0 * (double)k)) * 0.5);
        while (i * (i - 1) / 2 > k) i--;
        while ((i + 1) * i / 2 <= k) i++;
        j = k - i * (i - 1) / 2; }
        if (i >= N) continue;
        i128 xi = X[i], xj = X[j];
        if (xi == xj) continue;
        if (c_tonly && !(xi == A || xj == A || xi == 0 || xj == 0)) continue;   // torsion-voter pairs only (Z/4 lane)
        u128 Dl = (u128)(xi - xj);
        // w window: w in [max(Wlo, 1 - xj), Whi]
        i128 wlo = Wlo; if (1 - xj > wlo) wlo = 1 - xj;
        if (wlo > Whi) continue;
        // u_i range
        u128 ulo = isqrt128((u128)(xi + wlo)); if (ulo * ulo < (u128)(xi + wlo)) ulo++;
        u128 uhi = isqrt128((u128)(xi + Whi));
        if (ulo > uhi) continue;
        double dD = (double)Dl, dUh = (double)uhi, dUl = (double)ulo;
        double Dlo_d = dUh - sqrt(fmax(dUh * dUh - dD, 0.0));       // D at u_i = uhi
        if (dUh * dUh >= dD) Dlo_d = dD / (dUh + sqrt(dUh * dUh - dD)); // stable form
        double Dhi_d = (dUl * dUl > dD) ? dD / (dUl + sqrt(dUl * dUl - dD)) : sqrt(dD);
        Dlo_d *= (1.0 - 1e-9); Dhi_d *= (1.0 + 1e-9);
        if (Dlo_d < 1.0) Dlo_d = 1.0;
        if (Dhi_d < Dlo_d) continue;
        // parity: D and Delta/D of the same parity
        int v2 = 0; { u128 tt = Dl; while (!(tt & 1)) { tt >>= 1; v2++; } }
        if (v2 == 1) continue;
        // smooth factorisation of the odd part
        u128 rough = Dl >> v2;
        unsigned char pe[NPD_MAX]; int pk[NPD_MAX]; int nf = 0;
        for (int q = 0; q < c_npd; q++) {
            if (mod128_small(rough, q) == 0) {
                int e = 0;
                do { rough *= c_pdinvmod[q]; e++; } while (mod128_small(rough, q) == 0);
                pk[nf] = q; pe[nf] = (unsigned char)e; nf++;
            }
        }
        // odometer over divisors D = 2^a * prod p^b of the smooth part, D <= Dhi; a in [1, v2-1] if v2 >= 2, a = 0 if v2 == 0
        int amin = v2 ? 1 : 0, amax = v2 ? v2 - 1 : 0;
        unsigned long long DHI = (unsigned long long)fmin(Dhi_d, 1.8e19), DLO = (unsigned long long)Dlo_d;
        u128 odd = Dl >> v2;
        for (int a = amin; a <= amax; a++) {
            unsigned long long base = 1ULL << a;
            if (base > DHI) break;
            int expo[NPD_MAX]; unsigned long long pw[NPD_MAX];
            for (int q = 0; q < nf; q++) { expo[q] = 0; pw[q] = 1; }
            unsigned long long cur = base;
            while (true) {
                if (cur >= DLO) {
                    mywin++;
                    u128 Qo = odd;
                    for (int q = 0; q < nf; q++) for (int e = 0; e < expo[q]; e++) Qo *= c_pdinvmod[pk[q]];
                    u128 Q = Qo << (v2 - a);
                    u128 Dx = cur;
                    if (Q > Dx) {
                        u128 ui = (Dx + Q) >> 1;
                        i128 w = (i128)(ui * ui) - xi;
                        if (w >= wlo && w <= Whi && w != 0 && w != -A && !c_nos1 && ((ui >> 64) ? stage1(w, tab, chi) : stage1t((unsigned long long)ui, Xm + (size_t)i * NP1, tA, sq))) {
                            unsigned slot = atomicAdd(nhits, 1u);
                            if (slot < cap) { Hit h; h.i = (int)i; h.j = (int)j; h.whi = (long long)(w >> 64); h.wlo = (unsigned long long)w; hits[slot] = h; }
                        }
                    }
                }
                int d = 0;
                while (d < nf) {
                    unsigned p = c_pd[pk[d]];
                    if (expo[d] < pe[d] && cur <= DHI / p) { expo[d]++; pw[d] *= p; cur *= p; break; }
                    cur /= pw[d]; pw[d] = 1; expo[d] = 0; d++;
                }
                if (d == nf) break;
            }
        }
    }
    if (mywin) atomicAdd(nwin, mywin);
}

// ------------------------------------------------------------------ Mestre-Nagao sums of the survivors
#define NPS_MAX 700
__constant__ unsigned c_ps[NPS_MAX];
__constant__ unsigned long long c_psinv64[NPS_MAX];
__constant__ unsigned long long c_ps2_64[NPS_MAX];
__constant__ unsigned c_tabofs[NPS_MAX];
__constant__ int c_nps, c_n300, c_n1000, c_n2000;
// tab[ofs + mu] = round(SCALE * (-a_p(X(X-1)(X+mu))) * log p / p), int16;  chi[ofs + r] = Legendre symbol
__device__ __forceinline__ unsigned mod128_ps(i128 xs, int k) {
    unsigned p = c_ps[k]; unsigned long long inv = c_psinv64[k];
    bool neg = xs < 0; u128 x = neg ? (u128)(-xs) : (u128)xs;
    unsigned long long hi = (unsigned long long)(x >> 64), lo = (unsigned long long)x;
    unsigned a = mod64_small(hi, p, inv), b = mod64_small(lo, p, inv);
    unsigned r = mod64_small((unsigned long long)a * c_ps2_64[k] + b, p, inv);
    return (neg && r) ? p - r : r;
}
#define SSCALE 64.0
__global__ void s_kernel(const Hit *hits, unsigned nh, const short *tab, const signed char *chi, const unsigned short *invA,
                         const unsigned char *pdivm, int *s300, int *s1000, int *s2000, int *s5000) {
    unsigned t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= nh) return;
    i128 w = hit_w(hits[t]);
    int s = 0, a = 0, b = 0, c = 0;
    for (int k = 0; k < c_nps; k++) {
        unsigned p = c_ps[k];
        unsigned wm = mod128_ps(w, k);
        int v;
        if (pdivm[k] == 1) {            // p | m: y^2 = x^2 (x + w): a_p = chi(w); additive (a_p = 0) if p | w
            int ap = chi[c_tabofs[k] + wm];
            v = (int)lrint(-ap * SSCALE * log((double)p) / p);
        } else {
            unsigned mu = (unsigned)(((unsigned long long)wm * invA[k]) % p);
            v = tab[c_tabofs[k] + mu]; if (pdivm[k] == 2) v = -v;    // twist by chi(A) (x = A X)
        }
        s += v;
        if (k + 1 == c_n300) a = s;
        if (k + 1 == c_n1000) b = s;
        if (k + 1 == c_n2000) c = s;
    }
    s300[t] = a; s1000[t] = b; s2000[t] = c; s5000[t] = s;
}

// ------------------------------------------------------------------ host
static std::vector<unsigned> primes_upto(unsigned n) { std::vector<char> c(n + 1, 0); std::vector<unsigned> r; for (unsigned i = 2; i <= n; i++) if (!c[i]) { r.push_back(i); for (unsigned long long j = (unsigned long long)i * i; j <= n; j += i) c[j] = 1; } return r; }
static std::string i128s(i128 v) { if (v == 0) return "0"; bool n = v < 0; u128 u = n ? (u128)(-v) : (u128)v; std::string s; while (u) { s += char('0' + (int)(u % 10)); u /= 10; } if (n) s += '-'; std::reverse(s.begin(), s.end()); return s; }
static u128 powu(u128 b, int e) { u128 r = 1; while (e--) r *= b; return r; }

static short *d_tA; static unsigned short *d_sq; static unsigned TOT1;
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: s1v MFILE HMAX R T300 T1000 T2000 [PD] [MSKIP] [MCOUNT]\n"); return 1; }
    const char *mfile = argv[1]; double HMAX = atof(argv[2]), R = atof(argv[3]);
    double T300 = atof(argv[4]), T1000 = atof(argv[5]), T2000 = atof(argv[6]), T5000 = getenv("S1V_T5000") ? atof(getenv("S1V_T5000")) : -1e9;
    unsigned PD = argc > 7 ? atoi(argv[7]) : 300; long mskip = argc > 8 ? atol(argv[8]) : 0, mcount = argc > 9 ? atol(argv[9]) : 1000000000L;
    unsigned NMAX = getenv("S1V_NMAX") ? atoi(getenv("S1V_NMAX")) : 60000;
    // D primes
    std::vector<unsigned> pd; for (unsigned p : primes_upto(PD)) if (p > 2) pd.push_back(p);
    if (pd.size() > NPD_MAX) pd.resize(NPD_MAX);
    { int n = pd.size(); unsigned long long inv[NPD_MAX], m2[NPD_MAX]; u128 im[NPD_MAX];
      for (int k = 0; k < n; k++) { unsigned p = pd[k]; inv[k] = (unsigned long long)(((u128)1 << 64) / p); m2[k] = (unsigned long long)(((u128)1 << 64) % p);
        u128 x = 1; for (int it = 0; it < 7; it++) x *= 2 - (u128)p * x; im[k] = x; }  // Newton inverse mod 2^128
      CK(cudaMemcpyToSymbol(c_pd, pd.data(), n * sizeof(unsigned))); CK(cudaMemcpyToSymbol(c_pdinv64, inv, n * 8)); CK(cudaMemcpyToSymbol(c_pd2_64, m2, n * 8));
      CK(cudaMemcpyToSymbol(c_pdinvmod, im, n * 16)); CK(cudaMemcpyToSymbol(c_npd, &n, sizeof(int))); }
    // S primes 5..2000 and tables
    std::vector<unsigned> ps; for (unsigned p : primes_upto(5000)) if (p >= 5) ps.push_back(p);
    int nps = ps.size(), n300 = 0, n1000 = 0, n2000 = 0; for (int k = 0; k < nps; k++) { if (ps[k] < 300) n300 = k + 1; if (ps[k] < 1000) n1000 = k + 1; if (ps[k] < 2000) n2000 = k + 1; }
    std::vector<unsigned> ofs(nps); unsigned tot = 0; for (int k = 0; k < nps; k++) { ofs[k] = tot; tot += ps[k]; }
    std::vector<short> tab(tot); std::vector<signed char> chi(tot);
    const char *tcache = getenv("S1V_TABCACHE") ? getenv("S1V_TABCACHE") : "/root/ecrank-work/s1v/tab5000.bin";
    bool loaded = false;
    if (FILE *tf = fopen(tcache, "rb")) { size_t a = fread(tab.data(), 2, tot, tf), b = fread(chi.data(), 1, tot, tf); fclose(tf); loaded = (a == tot && b == tot); }
    if (!loaded) {
    for (int k = 0; k < nps; k++) {
        unsigned p = ps[k]; std::vector<signed char> c(p, -1); c[0] = 0; for (unsigned long long x = 1; x < p; x++) c[x * x % p] = 1;
        for (unsigned r = 0; r < p; r++) chi[ofs[k] + r] = c[r];
        double lw = log((double)p) / p;
        for (unsigned mu = 0; mu < p; mu++) {
            long s = 0;   // sum_X chi(X (X-1)(X+mu)) = -a_p
            for (unsigned long long X = 0; X < p; X++) s += c[(X * ((X + p - 1) % p) % p) * ((X + mu) % p) % p];
            tab[ofs[k] + mu] = (short)lrint(s * SSCALE * lw);
        }
    }
    if (FILE *tf = fopen(tcache, "wb")) { fwrite(tab.data(), 2, tot, tf); fwrite(chi.data(), 1, tot, tf); fclose(tf); }
    }
    unsigned long long psinv[NPS_MAX], ps2[NPS_MAX];
    for (int k = 0; k < nps; k++) { psinv[k] = (unsigned long long)(((u128)1 << 64) / ps[k]); ps2[k] = (unsigned long long)(((u128)1 << 64) % ps[k]); }
    CK(cudaMemcpyToSymbol(c_ps, ps.data(), nps * 4)); CK(cudaMemcpyToSymbol(c_psinv64, psinv, nps * 8)); CK(cudaMemcpyToSymbol(c_ps2_64, ps2, nps * 8));
    CK(cudaMemcpyToSymbol(c_tabofs, ofs.data(), nps * 4)); CK(cudaMemcpyToSymbol(c_nps, &nps, 4)); CK(cudaMemcpyToSymbol(c_n300, &n300, 4)); CK(cudaMemcpyToSymbol(c_n1000, &n1000, 4)); CK(cudaMemcpyToSymbol(c_n2000, &n2000, 4));
    { int np1 = 0, n50 = 0; unsigned p1[NP1], o1[NP1]; unsigned long long i1[NP1], m1[NP1];
      for (int k = 0; k < nps && ps[k] < 300 && np1 < NP1; k++) { p1[np1] = ps[k]; o1[np1] = ofs[k]; i1[np1] = psinv[k]; m1[np1] = ps2[k]; if (ps[k] < 50) n50 = np1 + 1; np1++; }
      int t50 = (int)lrint((getenv("S1V_T50") ? atof(getenv("S1V_T50")) : -100.0) * SSCALE), t300 = (int)lrint(T300 * SSCALE);
      { unsigned o1b[NP1]; unsigned acc = 0; std::vector<unsigned short> sqv; for (int k = 0; k < np1; k++) { o1b[k] = acc; for (unsigned r = 0; r < p1[k]; r++) sqv.push_back((unsigned short)((r * r) % p1[k])); acc += p1[k]; }
        TOT1 = acc; CK(cudaMemcpyToSymbol(c_p1ofs1, o1b, np1 * 4)); CK(cudaMalloc(&d_sq, acc * 2)); CK(cudaMalloc(&d_tA, acc * 2)); CK(cudaMemcpy(d_sq, sqv.data(), acc * 2, cudaMemcpyHostToDevice)); }
      CK(cudaMemcpyToSymbol(c_p1, p1, np1 * 4)); CK(cudaMemcpyToSymbol(c_p1ofs, o1, np1 * 4)); CK(cudaMemcpyToSymbol(c_p1inv64, i1, np1 * 8)); CK(cudaMemcpyToSymbol(c_p12_64, m1, np1 * 8));
      CK(cudaMemcpyToSymbol(c_np1, &np1, 4)); CK(cudaMemcpyToSymbol(c_n50, &n50, 4)); CK(cudaMemcpyToSymbol(c_T50, &t50, 4)); CK(cudaMemcpyToSymbol(c_T300, &t300, 4)); int to = getenv("S1V_TONLY") ? 1 : 0; CK(cudaMemcpyToSymbol(c_tonly, &to, 4)); int ns = getenv("S1V_NOS1") ? 1 : 0; CK(cudaMemcpyToSymbol(c_nos1, &ns, 4)); }
    short *d_tab; signed char *d_chi; CK(cudaMalloc(&d_tab, tot * 2)); CK(cudaMalloc(&d_chi, tot)); CK(cudaMemcpy(d_tab, tab.data(), tot * 2, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d_chi, chi.data(), tot, cudaMemcpyHostToDevice));
    unsigned short *d_invA; unsigned char *d_pdivm; CK(cudaMalloc(&d_invA, nps * 2)); CK(cudaMalloc(&d_pdivm, nps));
    const unsigned CAP = 1u << 24;
    Hit *d_hits; unsigned *d_nh; unsigned long long *d_nwin; i128 *d_X;
    CK(cudaMalloc(&d_hits, (size_t)CAP * sizeof(Hit))); CK(cudaMalloc(&d_nh, 4)); CK(cudaMalloc(&d_nwin, 8)); CK(cudaMalloc(&d_X, (size_t)NMAX * 2 * 16 + 256)); unsigned short *d_Xm; CK(cudaMalloc(&d_Xm, ((size_t)NMAX * 2 + 16) * NP1 * 2));
    int *d_s3, *d_s10, *d_s20, *d_s50; CK(cudaMalloc(&d_s50, CAP * 4)); CK(cudaMalloc(&d_s3, CAP * 4)); CK(cudaMalloc(&d_s10, CAP * 4)); CK(cudaMalloc(&d_s20, CAP * 4));
    std::vector<Hit> hh; std::vector<int> s3, s10, s20, s50;
    FILE *mf = fopen(mfile, "r"); if (!mf) { fprintf(stderr, "cannot open %s\n", mfile); return 1; }
    char line[4096]; long mi = -1; double tpairs = 0, thits = 0, tout = 0;
    while (fgets(line, sizeof line, mf)) {
        mi++; if (mi < mskip) continue; if (mi >= mskip + mcount) break;
        // parse m and factorisation
        std::vector<std::pair<unsigned, int>> fac; u128 m = 0;
        { char *s = line; while (*s >= '0' && *s <= '9') { m = m * 10 + (u128)(*s - '0'); s++; } while (*s) { while (*s == ' ') s++; if (!*s || *s == '\n') break; unsigned p = strtoul(s, &s, 10); int a = 1; if (*s == '^') { s++; a = strtol(s, &s, 10); } fac.push_back({p, a}); } }
        const bool modeA = getenv("S1V_MODE") && getenv("S1V_MODE")[0] == 'A';   // input line = A and its factorisation (A need not be a square)
        u128 A = modeA ? (u128)m : (u128)m * m; double dA = (double)A;
        const int expmul = modeA ? 2 : 4;   // A^2 = prod p^(expmul a)
        // w window from H_int <= HMAX: 16 (w^2 + A w + A^2) <= K, K = exp(4 HMAX)
        double K = exp(4.0 * HMAX) / 16.0;
        double disc = 4.0 * K - 3.0 * dA * dA; if (disc <= 0) { fprintf(stderr, "m=%s: A too large for HMAX\n", i128s((i128)m).c_str()); continue; }
        double r1 = (-dA - sqrt(disc)) / 2.0, r2 = (-dA + sqrt(disc)) / 2.0;
        i128 Wlo = (i128)r1, Whi = (i128)r2;
        // divisors e of A^2 = m^4 in [A/R, A)
        // divisor pairs (e, f) with e f = A^2, built prime by prime (f is the exact cofactor; no A^2 overflow when A > 2^64)
        std::vector<std::pair<u128, u128>> divs; divs.push_back({1, 1});
        for (auto &pa : fac) { int E = expmul * pa.second; size_t n0 = divs.size(); std::vector<std::pair<u128, u128>> nd; nd.reserve(n0 * (E + 1));
            std::vector<u128> pw(E + 1, 1); for (int b = 1; b <= E; b++) pw[b] = pw[b - 1] * pa.first;
            for (size_t q = 0; q < n0; q++) for (int b = 0; b <= E; b++) nd.push_back({divs[q].first * pw[b], divs[q].second * pw[E - b]});
            divs.swap(nd); }
        std::vector<i128> X;
        // band of distances from the roots: |x| (x <= 0) and x - A (x >= A) in [XLO A, XHI A]   (env S1V_XLO, S1V_XHI; defaults 1e-4, 1e-1)
        const double XLO = getenv("S1V_XLO") ? atof(getenv("S1V_XLO")) : 1e-4, XHI = getenv("S1V_XHI") ? atof(getenv("S1V_XHI")) : 1e-1;
        (void)R;
        std::vector<i128> Xp;   // x - A >= 0 for the points right of A
        for (auto &ef : divs) {
            u128 e = ef.first;
            if (e >= A) continue;
            double r = dA / (double)e, dist = (r - 1) * (r - 1) / (4 * r);   // (x - A)/A
            if (dist < XLO || dist > XHI) continue;
            u128 f = ef.second;
            if (((f - e) & 3) != 0) continue;              // f = e mod 4  (v = (f-e)/4 integral)
            u128 s = (e + f) >> 1;                         // 2x - A = s
            if (((A + s) & 1) != 0) continue;
            Xp.push_back((i128)((A + s) >> 1) - (i128)A);
        }
        std::sort(Xp.begin(), Xp.end()); Xp.erase(std::unique(Xp.begin(), Xp.end()), Xp.end());
        if (Xp.size() > (size_t)NMAX) {   // evenly spaced subsample (in the sorted order of x - A)
            std::vector<i128> Y; Y.reserve(NMAX);
            for (unsigned q = 0; q < NMAX; q++) Y.push_back(Xp[(size_t)((double)q * Xp.size() / NMAX)]);
            Xp = Y;
        }
        for (i128 d : Xp) { X.push_back((i128)A + d); X.push_back(-d); }    // x and A - x
        if (getenv("S1V_TORS")) { X.push_back(0); X.push_back((i128)A); }   // torsion voters: w = u^2 or A + w = u^2 (Z/4 on E/<(-w,0)>)
        std::sort(X.begin(), X.end()); X.erase(std::unique(X.begin(), X.end()), X.end());
        int N = X.size();
        // per-A S tables: invA mod p, p | m flags
        std::vector<unsigned short> invA(nps); std::vector<unsigned char> pdm(nps);
        for (int k = 0; k < nps; k++) { unsigned p = ps[k]; unsigned am = (unsigned)(A % p); pdm[k] = am == 0; unsigned iv = 0;
            if (am) { long long b = 1, base = am, e = (p - 1) / 2; while (e) { if (e & 1) b = b * base % p; base = base * base % p; e >>= 1; } if (b != 1) pdm[k] = 2; }
            if (am) { unsigned long long b = 1, base = am, e = p - 2; while (e) { if (e & 1) b = b * base % p; base = base * base % p; e >>= 1; } iv = (unsigned)b; } invA[k] = (unsigned short)iv; }
        CK(cudaMemcpy(d_invA, invA.data(), nps * 2, cudaMemcpyHostToDevice));
        { std::vector<short> tA(TOT1); unsigned o = 0;
          for (int k = 0; k < NP1 && ps[k] < 300; k++) { unsigned p = ps[k];
            for (unsigned wm = 0; wm < p; wm++) {
              int v;
              if (pdm[k] == 1) v = (int)lrint(-chi[ofs[k] + wm] * SSCALE * log((double)p) / p);
              else { v = tab[ofs[k] + (unsigned)(((unsigned long long)wm * invA[k]) % p)]; if (pdm[k] == 2) v = -v; }
              tA[o + wm] = (short)v; }
            o += p; }
          CK(cudaMemcpy(d_tA, tA.data(), TOT1 * 2, cudaMemcpyHostToDevice)); }
        CK(cudaMemcpyToSymbol(c_invA1, invA.data(), NP1 * 2)); CK(cudaMemcpyToSymbol(c_pdm1, pdm.data(), NP1)); CK(cudaMemcpy(d_pdivm, pdm.data(), nps, cudaMemcpyHostToDevice));
        CK(cudaMemcpy(d_X, X.data(), (size_t)N * 16, cudaMemcpyHostToDevice));
        { std::vector<unsigned short> xm((size_t)N * NP1, 0);
          for (int q = 0; q < N; q++) for (int k = 0; k < NP1 && ps[k] < 300; k++) { unsigned p = ps[k]; i128 x = X[q]; long long r = (long long)(x % (i128)p); if (r < 0) r += p; xm[(size_t)q * NP1 + k] = (unsigned short)r; }
          CK(cudaMemcpy(d_Xm, xm.data(), xm.size() * 2, cudaMemcpyHostToDevice)); }
        long long npairs = (long long)N * (N - 1) / 2;
        int *d_PL = nullptr;
        if (getenv("S1V_TONLY")) {   // pairs (x, 0) and (x, A) only, listed explicitly with the larger abscissa first
            std::vector<int> pl; int i0 = -1, iA = -1;
            for (int q = 0; q < N; q++) { if (X[q] == 0) i0 = q; if (X[q] == (i128)A) iA = q; }
            for (int q = 0; q < N; q++) for (int t : {i0, iA}) { if (t < 0 || q == t) continue; pl.push_back(std::max(q, t)); pl.push_back(std::min(q, t)); }
            npairs = pl.size() / 2;
            CK(cudaMalloc(&d_PL, pl.size() * 4 + 8)); CK(cudaMemcpy(d_PL, pl.data(), pl.size() * 4, cudaMemcpyHostToDevice));
        }
        const long long CH = getenv("S1V_CH") ? atoll(getenv("S1V_CH")) : (1LL << 26);
        unsigned long long nwin_tot = 0; long nout = 0; long nh_tot = 0;
        for (long long k0 = 0; k0 < npairs; k0 += CH) {
            long long nk = std::min(CH, npairs - k0);
            CK(cudaMemset(d_nh, 0, 4)); CK(cudaMemset(d_nwin, 0, 8));
            pair_kernel<<<48 * 32, 256>>>(d_X, N, k0, nk, (i128)A, Wlo, Whi, d_hits, d_nh, CAP, d_nwin, d_tab, d_chi, d_Xm, d_PL, d_tA, d_sq);
            CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
            unsigned nh; unsigned long long nw; CK(cudaMemcpy(&nh, d_nh, 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(&nw, d_nwin, 8, cudaMemcpyDeviceToHost));
            if (nh > CAP) { fprintf(stderr, "hit buffer overflow (%u)\n", nh); nh = CAP; }
            nwin_tot += nw; nh_tot += nh;
            if (nh) {
                s_kernel<<<(nh + 255) / 256, 256>>>(d_hits, nh, d_tab, d_chi, d_invA, d_pdivm, d_s3, d_s10, d_s20, d_s50);
                CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
                hh.resize(nh); s50.resize(nh); s3.resize(nh); s10.resize(nh); s20.resize(nh);
                CK(cudaMemcpy(hh.data(), d_hits, (size_t)nh * sizeof(Hit), cudaMemcpyDeviceToHost));
                CK(cudaMemcpy(s3.data(), d_s3, nh * 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(s10.data(), d_s10, nh * 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(s20.data(), d_s20, nh * 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(s50.data(), d_s50, nh * 4, cudaMemcpyDeviceToHost));
                for (unsigned q = 0; q < nh; q++) {
                    double a = s3[q] / SSCALE, b = s10[q] / SSCALE, c = s20[q] / SSCALE, d5 = s50[q] / SSCALE;
                    if (a < T300 || b < T1000 || c < T2000 || d5 < T5000) continue;
                    i128 w = hit_w(hh[q]); double dw = (double)w;
                    double Hint = 0.25 * log(16.0 * (dw * dw + dA * dw + dA * dA));
                    printf("%s %s %s %s %.2f %.2f %.2f %.2f %.4f\n", i128s((i128)m).c_str(), i128s(w).c_str(), i128s(X[hh[q].i]).c_str(), i128s(X[hh[q].j]).c_str(), a, b, c, d5, Hint);
                    nout++;
                }
            }
        }
        if (d_PL) CK(cudaFree(d_PL));
        fflush(stdout);
        tpairs += npairs; thits += nh_tot; tout += nout;
        fprintf(stderr, "m %ld %s N=%d pairs=%.3g windowD=%llu hits=%ld out=%ld | total pairs %.4g hits %.4g out %.4g\n", mi, i128s((i128)m).c_str(), N, (double)npairs, nwin_tot, nh_tot, nout, tpairs, thits, tout);
    }
    return 0;
}
