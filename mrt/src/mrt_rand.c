/*
 * mrt_rand.c - random numbers with MATLAB's global stream: rng, rand,
 * randn, randi, randperm.
 *
 * The stream lives in the context (one per thread, so parfor workers
 * never share it). Each generator type supplies its seeding, a uniform
 * draw and its State as a column of doubles (MATLAB stores it as uint32;
 * mrt has no integer classes, so rng returns the same values as double).
 *
 * MATLAB's default generator ('twister') is MT19937 (mt19937ar):
 * rng(0) seeds it with 5489, rng(s) with s. rand draws the 53-bit
 * value ((a >> 5) * 2^26 + (b >> 6)) / 2^53 from two 32-bit outputs and
 * skips 0 (MATLAB's rand is on the open interval).
 *
 * randn (Ziggurat), randi and randperm are matched to MATLAB from
 * ref_rasgele.mat (ip_ref_cases_rasgele.m, tests/py/ref_rasgele_check.py):
 * bit-identical values and the same number of words used per call.
 * Generator types done the same way: simdTwister (dSFMT19937),
 * combRecursive (mrg32k3a; seeds below 2^16 so far), philox (Philox4x32-10)
 * and threefry (Threefry4x64-20; their Inversion randn is within a few ulp).
 * multFibonacci, v4, v5uniform and v5normal report mrt:notImplemented
 * rather than give numbers that differ from MATLAB's.
 */
#include "mrt_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MT_N 624
#define MT_M 397

/* ---- generator table ---------------------------------------------------- */

enum {
    GEN_TWISTER = 0,
    GEN_SIMDTWISTER,
    GEN_COMBRECURSIVE,
    GEN_MULTFIBONACCI,
    GEN_PHILOX,
    GEN_THREEFRY,
    GEN_V4,
    GEN_V5UNIFORM,
    GEN_V5NORMAL,
    GEN_COUNT
};

static const char *const gen_names[GEN_COUNT] = {
    "twister", "simdTwister", "combRecursive", "multFibonacci", "philox", "threefry",
    "v4", "v5uniform", "v5normal"
};

#define MF_L 63      /* multFibonacci lags */
#define MF_ROWS 130  /* multFibonacci State rows */

/* implemented generators: all nine of rng's */
static int gen_ready(int type)
{
    return type >= 0 && type < GEN_COUNT;
}

/* State length in 32-bit words (MATLAB's RandStream State) */
static int state_len(int type)
{
    switch (type) {
    case GEN_SIMDTWISTER:
        return 776;
    case GEN_COMBRECURSIVE:
        return 12;
    case GEN_PHILOX:
        return 7;
    case GEN_THREEFRY:
        return 17;
    case GEN_V4:
        return 1;
    case GEN_V5UNIFORM:
        return 35;
    case GEN_MULTFIBONACCI:
        return 2 * MF_ROWS;
    case GEN_V5NORMAL:
        return 2;
    default:
        return MT_N + 1;
    }
}

static int gen_index(const mrt_val *v)
{
    int k;
    for (k = 0; k < GEN_COUNT; k++) {
        if (mrt_is_string(v, gen_names[k])) {
            return k;
        }
    }
    return -1;
}

/* ---- MT19937 ------------------------------------------------------------ */

void mrt__mt_seed(mrt_rng *r, unsigned int s)
{
    int i;
    r->mt[0] = s;
    for (i = 1; i < MT_N; i++) {
        r->mt[i] = 1812433253u * (r->mt[i - 1] ^ (r->mt[i - 1] >> 30)) + (unsigned int)i;
    }
    r->mt[MT_N] = MT_N;   /* index: next call regenerates */
}

unsigned int mrt__mt_next(mrt_rng *r)
{
    unsigned int y;
    unsigned int *mt = r->mt;
    if (mt[MT_N] >= MT_N) {
        int k;
        for (k = 0; k < MT_N - MT_M; k++) {
            y = (mt[k] & 0x80000000u) | (mt[k + 1] & 0x7fffffffu);
            mt[k] = mt[k + MT_M] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
        }
        for (; k < MT_N - 1; k++) {
            y = (mt[k] & 0x80000000u) | (mt[k + 1] & 0x7fffffffu);
            mt[k] = mt[k + (MT_M - MT_N)] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
        }
        y = (mt[MT_N - 1] & 0x80000000u) | (mt[0] & 0x7fffffffu);
        mt[MT_N - 1] = mt[MT_M - 1] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
        mt[MT_N] = 0;
    }
    y = mt[mt[MT_N]++];
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    y ^= (y >> 18);
    return y;
}

double mrt__mt_double(mrt_rng *r)
{
    double v;
    do {
        unsigned int a = mrt__mt_next(r) >> 5, b = mrt__mt_next(r) >> 6;
        v = ((double)a * 67108864.0 + (double)b) * (1.0 / 9007199254740992.0);
    } while (v == 0.0);
    return v;
}

/* ---- dSFMT19937 ('simdTwister') -------------------------------------------
 * Saito and Matsumoto's double precision SFMT (MEXP 19937). MATLAB's State
 * is the 192 128-bit words as 768 32-bit words (low word first), then the
 * index of the next 64-bit output (382 = all used) and 7 zero words.
 * rng(s): init_gen_rand(s) (seed 0 stays 0). rand is the open-open form
 * (bits | 1 read as a double in [1,2), minus 1); randn's Ziggurat takes the
 * layer from bits 24..31 of one output and x from the close-open double of
 * the next.
 */
#define DS_N 191
#define DS_POS1 117
#define DS_SL1 19
#define DS_SR 12
#define DS_MSK1 0x000ffafffffffb3fULL
#define DS_MSK2 0x000ffdfffc90fffdULL
#define DS_IDX 768

static unsigned long long ds_get(const unsigned int *w, int k)
{
    return (unsigned long long)w[2 * k] | ((unsigned long long)w[2 * k + 1] << 32);
}

static void ds_put(unsigned int *w, int k, unsigned long long v)
{
    w[2 * k] = (unsigned int)v;
    w[2 * k + 1] = (unsigned int)(v >> 32);
}

static void ds_gen_all(unsigned int *w)
{
    unsigned long long l0 = ds_get(w, 2 * DS_N), l1 = ds_get(w, 2 * DS_N + 1);
    int i;
    for (i = 0; i < DS_N; i++) {
        int j = i + DS_POS1 < DS_N ? i + DS_POS1 : i + DS_POS1 - DS_N;
        unsigned long long t0 = ds_get(w, 2 * i), t1 = ds_get(w, 2 * i + 1);
        unsigned long long n0 = (t0 << DS_SL1) ^ (l1 >> 32) ^ (l1 << 32) ^ ds_get(w, 2 * j);
        unsigned long long n1 = (t1 << DS_SL1) ^ (l0 >> 32) ^ (l0 << 32) ^ ds_get(w, 2 * j + 1);
        l0 = n0;
        l1 = n1;
        ds_put(w, 2 * i, (n0 >> DS_SR) ^ (n0 & DS_MSK1) ^ t0);
        ds_put(w, 2 * i + 1, (n1 >> DS_SR) ^ (n1 & DS_MSK2) ^ t1);
    }
    ds_put(w, 2 * DS_N, l0);
    ds_put(w, 2 * DS_N + 1, l1);
    w[DS_IDX] = 0;
}

static unsigned long long ds_next(mrt_rng *r)
{
    unsigned int *w = r->w;
    unsigned long long v;
    if (w[DS_IDX] >= 2 * DS_N) {
        ds_gen_all(w);
    }
    v = ds_get(w, (int)w[DS_IDX]);
    w[DS_IDX]++;
    return v;
}

static double ds_as_double(unsigned long long v)
{
    double d;
    memcpy(&d, &v, sizeof d);
    return d;
}

static double ds_double(mrt_rng *r)
{
    return ds_as_double(ds_next(r) | 1ULL) - 1.0;
}

static void ds_seed(mrt_rng *r, unsigned int s)
{
    unsigned int *w = r->w;
    unsigned long long t0, t1, inner;
    int i;
    w[0] = s;
    for (i = 1; i < (DS_N + 1) * 4; i++) {
        w[i] = 1812433253u * (w[i - 1] ^ (w[i - 1] >> 30)) + (unsigned int)i;
    }
    for (i = 0; i < 2 * DS_N; i++) {
        ds_put(w, i, (ds_get(w, i) & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL);
    }
    /* period certification */
    t0 = ds_get(w, 2 * DS_N) ^ 0x90014964b32f4329ULL;
    t1 = ds_get(w, 2 * DS_N + 1) ^ 0x3b8d12ac548a7c7aULL;
    inner = (t0 & 0x3d84e1ac0dc82880ULL) ^ (t1 & 0x0000000000000001ULL);
    for (i = 32; i > 0; i >>= 1) {
        inner ^= inner >> i;
    }
    if ((inner & 1ULL) == 0) {
        ds_put(w, 2 * DS_N + 1, ds_get(w, 2 * DS_N + 1) ^ 1ULL);
    }
    w[DS_IDX] = 2 * DS_N;
    for (i = DS_IDX + 1; i < 776; i++) {
        w[i] = 0;
    }
}

/* ---- mrg32k3a ('combRecursive') ------------------------------------------
 * w[0..5] = x(n-3) x(n-2) x(n-1) y(n-3) y(n-2) y(n-1), w[6..11] the start
 * of the current substream (MATLAB's 12-word State). A double takes two
 * outputs z1, z2 of L'Ecuyer's recurrence: z1*2^-32' + z2*2^-32'*2^-24 with
 * 2^-32' = 1/(m1+1) (MATLAB's full-precision form, measured).
 */
#define MRG_M1 4294967087ULL
#define MRG_M2 4294944443ULL
#define MRG_NORM 2.328306549295727688e-10

static unsigned long long mrg_next(mrt_rng *r)
{
    unsigned int *w = r->w;
    unsigned long long x, y;
    long long p1, p2;
    p1 = (long long)((1403580ULL * w[1]) % MRG_M1) - (long long)((810728ULL * w[0]) % MRG_M1);
    if (p1 < 0) {
        p1 += (long long)MRG_M1;
    }
    p2 = (long long)((527612ULL * w[5]) % MRG_M2) - (long long)((1370589ULL * w[3]) % MRG_M2);
    if (p2 < 0) {
        p2 += (long long)MRG_M2;
    }
    x = (unsigned long long)p1;
    y = (unsigned long long)p2;
    w[0] = w[1];
    w[1] = w[2];
    w[2] = (unsigned int)x;
    w[3] = w[4];
    w[4] = w[5];
    w[5] = (unsigned int)y;
    return x > y ? x - y : x - y + MRG_M1;
}

static double mrg_double(mrt_rng *r)
{
    double a = (double)mrg_next(r), b = (double)mrg_next(r);
    return a * MRG_NORM + b * MRG_NORM * 5.9604644775390625e-08;   /* 2^-24 */
}

/* rng(s, 'combRecursive'): each State word is base + s * step mod its
 * modulus (measured on 24 seeds up to 2^32-209, including 2^31 +- 1 and
 * both moduli). s = 2^32-2 does not follow it and is left out, as is
 * 2^32-1. */
static const unsigned int mrg_base[6] = { 2637242579u, 1747669293u, 2112977067u, 2633436652u, 3518603782u, 229738972u };
static const unsigned int mrg_step[6] = { 365802135u, 3556479016u, 796581547u, 783493203u, 2143420242u, 2896987649u };

static void mrg_seed(mrt_rng *r, unsigned int s)
{
    int i;
    for (i = 0; i < 6; i++) {
        unsigned long long m = i < 3 ? MRG_M1 : MRG_M2;
        r->w[i] = (unsigned int)((mrg_base[i] + ((unsigned long long)s * mrg_step[i]) % m) % m);
        r->w[i + 6] = r->w[i];
    }
}

/* ---- counter-based generators --------------------------------------------
 * The double from a 53-bit integer m is the largest double below
 * (m+1)*2^-53 (MATLAB's open-interval form: exact for u >= 1/2, more low
 * bits for smaller u).
 */
static double open53(unsigned long long m)
{
    double hi = (double)(m + 1ULL) * 1.1102230246251565e-16;   /* 2^-53 */
    return nextafter(hi, 0.0);
}

/* Philox4x32-10. w[0..1] key, w[2..5] counter, w[6] doubles used from the
 * current block (0 or 1). rng(s): key 0, counter s, s+1, s+2, s+3 (mod 2^32).
 * A double uses two words a, b of the block: m = (a * 2^21) xor b. */
static void philox_block(const unsigned int *key, const unsigned int *ctr, unsigned int *out)
{
    unsigned int c0 = ctr[0], c1 = ctr[1], c2 = ctr[2], c3 = ctr[3], k0 = key[0], k1 = key[1];
    int i;
    for (i = 0; i < 10; i++) {
        unsigned long long p0 = 0xD2511F53ULL * c0, p1 = 0xCD9E8D57ULL * c2;
        unsigned int hi0 = (unsigned int)(p0 >> 32), lo0 = (unsigned int)p0;
        unsigned int hi1 = (unsigned int)(p1 >> 32), lo1 = (unsigned int)p1;
        c0 = hi1 ^ c1 ^ k0;
        c1 = lo1;
        c2 = hi0 ^ c3 ^ k1;
        c3 = lo0;
        k0 += 0x9E3779B9u;
        k1 += 0xBB67AE85u;
    }
    out[0] = c0;
    out[1] = c1;
    out[2] = c2;
    out[3] = c3;
}

static double philox_double(mrt_rng *r)
{
    unsigned int blk[4];
    unsigned int *w = r->w;
    unsigned int j = w[6];
    double u;
    philox_block(w, w + 2, blk);
    u = open53((((unsigned long long)blk[2 * j] << 21) ^ blk[2 * j + 1]) & 0x1FFFFFFFFFFFFFULL);
    if (j == 1) {
        int i;
        w[6] = 0;
        for (i = 2; i < 6 && ++w[i] == 0; i++) {
        }
    } else {
        w[6] = 1;
    }
    return u;
}

static void philox_seed(mrt_rng *r, unsigned int s)
{
    r->w[0] = 0;
    r->w[1] = 0;
    r->w[2] = s;
    r->w[3] = s + 1u;
    r->w[4] = s + 2u;
    r->w[5] = s + 3u;
    r->w[6] = 0;
}

/* Threefry4x64-20. w[0..7] key, w[8..15] counter as four 64-bit words
 * (high word first), w[16] doubles used from the current block (0..3).
 * rng(s): key 0, 32-bit counter words s, s+1, ..., s+7 (the 64-bit word j
 * holds s+2j+1 high and s+2j low). A double uses one 64-bit word: m = w >> 11. */
static unsigned long long rotl64(unsigned long long x, int n)
{
    return (x << n) | (x >> (64 - n));
}

static void threefry_block(const unsigned long long *key, const unsigned long long *ctr, unsigned long long *x)
{
    static const int rot[8][2] = { { 14, 16 }, { 52, 57 }, { 23, 40 }, { 5, 37 },
                                   { 25, 33 }, { 46, 12 }, { 58, 22 }, { 32, 32 } };
    unsigned long long ks[5];
    int i, rd;
    ks[4] = 0x1BD11BDAA9FC1A22ULL;
    for (i = 0; i < 4; i++) {
        ks[i] = key[i];
        ks[4] ^= key[i];
        x[i] = ctr[i] + key[i];
    }
    for (rd = 0; rd < 20; rd++) {
        unsigned long long t;
        x[0] += x[1];
        x[1] = rotl64(x[1], rot[rd % 8][0]) ^ x[0];
        x[2] += x[3];
        x[3] = rotl64(x[3], rot[rd % 8][1]) ^ x[2];
        t = x[1];
        x[1] = x[3];
        x[3] = t;
        if (rd % 4 == 3) {
            int sk = (rd + 1) / 4;
            for (i = 0; i < 4; i++) {
                x[i] += ks[(sk + i) % 5];
            }
            x[3] += (unsigned long long)sk;
        }
    }
}

static double threefry_double(mrt_rng *r)
{
    unsigned long long key[4], ctr[4], x[4];
    unsigned int *w = r->w;
    unsigned int j = w[16];
    int i;
    for (i = 0; i < 4; i++) {
        key[i] = ((unsigned long long)w[2 * i] << 32) | w[2 * i + 1];
        ctr[i] = ((unsigned long long)w[8 + 2 * i] << 32) | w[8 + 2 * i + 1];
    }
    threefry_block(key, ctr, x);
    if (j == 3) {
        w[16] = 0;
        for (i = 0; i < 4; i++) {
            ctr[i]++;
            w[8 + 2 * i] = (unsigned int)(ctr[i] >> 32);
            w[8 + 2 * i + 1] = (unsigned int)ctr[i];
            if (ctr[i] != 0) {
                break;
            }
        }
    } else {
        w[16] = j + 1;
    }
    return open53(x[j] >> 11);
}

static void threefry_seed(mrt_rng *r, unsigned int s)
{
    int i;
    for (i = 0; i < 8; i++) {
        r->w[i] = 0;
    }
    for (i = 0; i < 4; i++) {
        r->w[8 + 2 * i] = s + (unsigned int)(2 * i + 1);
        r->w[8 + 2 * i + 1] = s + (unsigned int)(2 * i);
    }
    r->w[16] = 0;
}

/* ---- stream operations --------------------------------------------------- */

void mrt_rng_init(mrt_rng *r)
{
    memset(r, 0, sizeof(*r));
    r->type = GEN_TWISTER;
    r->seed = 0.0;
    r->normal = 0;
    mrt__mt_seed(r, 5489u);
}

/* ---- legacy 'v4' (mcg16807) ----------------------------------------------
 *
 * Park-Miller x <- 16807 x mod (2^31-1), rand = x * (1/(2^31-1)).
 * State holds x with its 16-bit halves swapped; a swapped word with bit 31
 * set folds that bit into bit 15 (fold). rng(s) stores s itself (0: MATLAB 4's
 * default 931316785), so x = fold(swap(s)); 2^31-1 lands on x = 2^31-2.
 */
#define V4_M 2147483647u

static unsigned int v4_swap(unsigned int v)
{
    return (v >> 16) | (v << 16);
}

static unsigned int v4_fold(unsigned int v)
{
    return (v & 0x7fffffffu) + ((v >> 31) ? 0x8000u : 0u);
}

static unsigned int v4_x(const mrt_rng *r)
{
    unsigned int x = v4_fold(v4_swap(r->w[0]));
    return x >= V4_M ? V4_M - 1u : x;
}

static double v4_double(mrt_rng *r)
{
    unsigned long long x = (unsigned long long)v4_x(r) * 16807u % V4_M;
    r->w[0] = v4_fold(v4_swap((unsigned int)x));
    return (double)x * (1.0 / (double)V4_M);
}

/* v4 randn: Marsaglia's polar method, one value per accepted pair */
static double v4_normal(mrt_rng *r)
{
    double a, b, q;
    do {
        a = 2.0 * v4_double(r) - 1.0;
        b = 2.0 * v4_double(r) - 1.0;
        q = a * a + b * b;
    } while (!(q <= 1.0));
    return a * sqrt(-2.0 * log(q) / q);
}

/* ---- 'multFibonacci' (mlfg6331_64) ---------------------------------------
 *
 * Multiplicative lagged Fibonacci x_n = x_{n-63} * x_{n-31} mod 2^64 on odd
 * words (SPRNG's MLFG, lags 63/31); a double is x_n * 2^-64. The 63 lags
 * sit in a ring, the next write goes to (idx + 1) mod 63 and multiplies it
 * by the word 32 places further on. Seeding (measured, bit-exact State on
 * 25 seeds up to 2^32-1): e_1 = ((s << 29) | s) + 1, e_k = a e_{k-1} + k
 * mod 2^61-1 for k = 2..62, E_k = 2 e_k (E_16 also gets its low bit), E_0 =
 * E_1 = 0; lag k = (-1)^bit_k(S) * 3^E_k mod 2^64 with S = 0x6db6db6db6db6db6.
 * State (130 x 2, [hi lo] words): 63 lags, 63 E, S, 0, 0, idx (62 after
 * seeding). Here word k lives in w[2k] (hi) and w[2k+1] (lo).
 */


static const unsigned long long mf_a = 1267205010812451270ULL;
static const unsigned long long mf_p = 2305843009213693951ULL;   /* 2^61 - 1 */
static const unsigned long long mf_sign = 0x6db6db6db6db6db6ULL;

static unsigned long long mf_get(const mrt_rng *r, int k)
{
    return ((unsigned long long)r->w[2 * k] << 32) | r->w[2 * k + 1];
}

static void mf_put(mrt_rng *r, int k, unsigned long long v)
{
    r->w[2 * k] = (unsigned int)(v >> 32);
    r->w[2 * k + 1] = (unsigned int)v;
}

/* a * b mod 2^61-1 for a, b < 2^61, with 32-bit pieces (no 128-bit type) */
static unsigned long long mf_mulmod(unsigned long long a, unsigned long long b)
{
    unsigned long long a0 = a & 0xffffffffULL, a1 = a >> 32, b0 = b & 0xffffffffULL, b1 = b >> 32;
    unsigned long long p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    unsigned long long mid = (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
    unsigned long long lo = (p00 & 0xffffffffULL) | (mid << 32);
    unsigned long long hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    unsigned long long x = (lo & mf_p) + ((lo >> 61) | (hi << 3));
    x = (x & mf_p) + (x >> 61);
    return x >= mf_p ? x - mf_p : x;
}

static unsigned long long mf_pow3(unsigned long long e)
{
    unsigned long long v = 1, b = 3;
    while (e) {
        if (e & 1) {
            v *= b;
        }
        b *= b;
        e >>= 1;
    }
    return v;
}

static void mf_seed(mrt_rng *r, unsigned int s)
{
    unsigned long long x = ((((unsigned long long)s << 29) | s) + 1) % mf_p;
    int k;
    memset(r->w, 0, 2 * MF_ROWS * sizeof(r->w[0]));
    for (k = 2; k < MF_L; k++) {
        unsigned long long e;
        x = mf_mulmod(mf_a, x) + (unsigned long long)k;
        if (x >= mf_p) {
            x -= mf_p;
        }
        e = 2 * x;
        if (k == 16) {
            e |= 1;
        }
        mf_put(r, MF_L + k, e);
    }
    for (k = 0; k < MF_L; k++) {
        unsigned long long v = mf_pow3(mf_get(r, MF_L + k));
        mf_put(r, k, (mf_sign >> k) & 1 ? 0 - v : v);
    }
    mf_put(r, 2 * MF_L, mf_sign);
    mf_put(r, MF_ROWS - 1, MF_L - 1);
}

static double mf_double(mrt_rng *r)
{
    int p = (int)(mf_get(r, MF_ROWS - 1) + 1) % MF_L, q = (p + 32) % MF_L;
    unsigned long long y = mf_get(r, p) * mf_get(r, q);
    mf_put(r, p, y);
    mf_put(r, MF_ROWS - 1, (unsigned long long)p);
    /* hi * 2^32 + lo is one correctly rounded sum of two exact doubles */
    return ((double)(unsigned int)(y >> 32) * 4294967296.0 + (double)(unsigned int)y) * 5.421010862427522e-20;
}

/* ---- legacy 'v5uniform' (swb2712) ---------------------------------------
 *
 * MATLAB 5's rand('state'): a subtract-with-borrow generator on 32 doubles
 * z with borrow b, x = z[i+20] - z[i+5] - b (indices mod 32), x < 0 adds 1
 * and sets b = 1.11022302462516e-16 (2^-53 to 15 digits, as MATLAB
 * stores it); then the 52-bit fraction of x is XORed with bits
 * from a 32-bit xorshift j (13/17/5). rng(s) fills z bit by bit from bit 19
 * of successive xorshift outputs started at j = s (s = 0: 2^31), b = 0,
 * i = 0. State (35 doubles) = [z; b; i*2^-52; j*2^-52]. Algorithm as in
 * Moler's NCM randtx.m. Here z, b live in dw[0..32], i, j in w[0], w[1].
 */
static unsigned int swb_int(unsigned int j)
{
    j ^= j << 13;
    j ^= j >> 17;
    j ^= j << 5;
    return j;
}

static void swb_seed(mrt_rng *r, unsigned int j)
{
    int k, d;
    for (k = 0; k < 32; k++) {
        double x = 0.0;
        for (d = 0; d < 53; d++) {
            j = swb_int(j);
            x = 2.0 * x + (double)((j >> 19) & 1u);
        }
        r->dw[k] = ldexp(x, -53);
    }
    r->dw[32] = 0.0;
    r->w[0] = 0;
}

static double swb_double(mrt_rng *r)
{
    unsigned int i = r->w[0], jlo = r->w[1], jhi;
    double x = r->dw[(i + 20) & 31] - r->dw[(i + 5) & 31] - r->dw[32], f;
    unsigned long long m, mask;
    int e;
    if (x < 0.0) {
        x += 1.0;
        r->dw[32] = 1.11022302462516e-16;   /* MATLAB's borrow: 2^-53 rounded to 15 digits */
    } else {
        r->dw[32] = 0.0;
    }
    r->dw[i] = x;
    r->w[0] = (i + 1) & 31;
    jhi = swb_int(jlo);
    r->w[1] = jhi;
    mask = (((unsigned long long)jhi << 32) & 0xfffffffffffffULL) ^ (unsigned long long)jlo;
    f = frexp(x, &e);
    m = (unsigned long long)ldexp(f, 53);
    return ldexp((double)(m ^ mask), e - 53);
}

/* ---- legacy 'v5normal' (shr3cong) ----------------------------------------
 *
 * State [cong; shr3]: cong <- 69069 cong + 1234567, shr3 <- xorshift 13/17/5,
 * output (cong + shr3) mod 2^32 times 2.328306436538696e-10.
 * rng(s): [362436069; s] (s = 0: 521288629).
 */
static unsigned int sc_next(mrt_rng *r)
{
    unsigned int j = r->w[1];
    j ^= j << 13;
    j ^= j >> 17;
    j ^= j << 5;
    r->w[1] = j;
    r->w[0] = 69069u * r->w[0] + 1234567u;
    return r->w[0] + j;
}

static double sc_double(mrt_rng *r)
{
    return (double)sc_next(r) * 2.328306436538696e-10;
}

/* signed uniform on (0,1) used inside the v5normal Ziggurat */
static double sc_sym(mrt_rng *r)
{
    return (double)(int)sc_next(r) * 2.328306436538696e-10 + 0.5;
}

/*
 * v5normal randn: MATLAB 5's 64-layer Ziggurat on one shr3cong word.
 * Layer k = (w & 63) + 1 of the edges zx[] (zx[0] tops the first layer;
 * the last four layers share the base edge R). x = int32(w) * 2^-31 * zx[k]
 * is returned when |x| <= zx[k-1]. Otherwise t = position of |x| inside the
 * overhang and a second word v decide: t + v above an upper line reflects
 * into the central cap (C - C t, C = 0.4878992), below a lower line keeps x;
 * between the lines the cap point is kept when v is above a density bound,
 * else x is kept when the wedge test passes, else the tail beyond R is
 * sampled (Marsaglia's exponential method).
 */
static const double zx[65] = {
    0.340945, 0.4573146, 0.5397793, 0.6062427, 0.6631691, 0.7136975, 0.7596125, 0.8020356,
    0.8417227, 0.8792102, 0.9148948, 0.9490791, 0.9820005, 1.0138492, 1.044781, 1.0749254,
    1.1043917, 1.1332738, 1.161653, 1.189601, 1.2171815, 1.2444516, 1.2714635, 1.298265,
    1.3249008, 1.3514125, 1.3778399, 1.4042211, 1.4305929, 1.4569915, 1.4834527, 1.5100122,
    1.5367061, 1.5635712, 1.5906454, 1.617968, 1.6455802, 1.6735255, 1.7018503, 1.7306045,
    1.7598422, 1.7896223, 1.8200099, 1.851077, 1.8829044, 1.9155831, 1.9492166, 1.9839239,
    2.0198431, 2.0571356, 2.095993, 2.136645, 2.1793713, 2.2245175, 2.2725186, 2.3239338,
    2.3795008, 2.4402218, 2.5075117, 2.5834658, 2.6713916, 2.7769942, 2.7769942, 2.7769942,
    2.7769942
};

static double sc_normal(mrt_rng *r)
{
    const double cap = 0.4878992, rt = 2.776994;
    unsigned int w = sc_next(r);
    int k = (int)(w & 63u) + 1;
    double x = (double)(int)w * 4.6566128730773926e-10 * zx[k];
    double t, v, sum, y, e;
    if (fabs(x) <= zx[k - 1]) {
        return x;
    }
    t = (fabs(x) - zx[k - 1]) / (zx[k] - zx[k - 1]);
    v = sc_sym(r);
    sum = t + v;
    if (sum > 1.301198) {
        return x < 0.0 ? cap * t - cap : cap - cap * t;
    }
    if (sum <= 0.9689279) {
        return x;
    }
    y = cap - cap * t;
    if (v > 12.67706 - exp(-0.5 * y * y) * 12.37586) {
        return x < 0.0 ? -y : y;
    }
    if (exp(-0.5 * zx[k] * zx[k]) + v * 0.01958303 / zx[k] <= exp(-0.5 * x * x)) {
        return x;
    }
    do {
        e = log(sc_sym(r)) / rt;
    } while (!(log(sc_sym(r)) * -2.0 > e * e));
    return x < 0.0 ? e - rt : rt - e;
}

static int not_ready(mrt_ctx *c, const char *what)
{
    return mrt_error(c, "mrt:notImplemented",
                     "%s is not implemented yet (waiting for MATLAB reference data).", what);
}

/* seed the stream with generator type and seed (validated by the caller) */
static int rng_seed(mrt_ctx *c, mrt_rng *r, int type, double seed)
{
    if (!gen_ready(type)) {
        return not_ready(c, "This generator");
    }
    memset(r, 0, sizeof(*r));
    r->type = type;
    r->seed = seed;
    r->normal = 0;
    switch (type) {
    case GEN_SIMDTWISTER:
        ds_seed(r, (unsigned int)seed);
        break;
    case GEN_COMBRECURSIVE:
        if (seed >= 4294967294.0) {
            return not_ready(c, "Generator 'combRecursive' with a seed of 2^32-2 or more");
        }
        mrg_seed(r, (unsigned int)seed);
        break;
    case GEN_PHILOX:
        philox_seed(r, (unsigned int)seed);
        break;
    case GEN_THREEFRY:
        threefry_seed(r, (unsigned int)seed);
        break;
    case GEN_V4:
        r->w[0] = seed == 0.0 ? 931316785u : (unsigned int)seed;
        r->w[0] = v4_fold(v4_swap(v4_x(r)));   /* State as MATLAB shows it */
        break;
    case GEN_MULTFIBONACCI:
        mf_seed(r, (unsigned int)seed);
        break;
    case GEN_V5UNIFORM:
        r->w[1] = seed == 0.0 ? 2147483648u : (unsigned int)seed;
        swb_seed(r, r->w[1]);
        break;
    case GEN_V5NORMAL:
        r->w[0] = 362436069u;
        r->w[1] = seed == 0.0 ? 521288629u : (unsigned int)seed;
        break;
    case GEN_TWISTER:
    default:
        mrt__mt_seed(r, seed == 0.0 ? 5489u : (unsigned int)seed);
        break;
    }
    r->normal = (type == GEN_PHILOX || type == GEN_THREEFRY) ? 2 : type == GEN_V4 ? 1 : 0;
    return 0;
}

/* one uniform draw on (0,1) */
static double rng_u01(mrt_rng *r)
{
    switch (r->type) {
    case GEN_SIMDTWISTER:
        return ds_double(r);
    case GEN_COMBRECURSIVE:
        return mrg_double(r);
    case GEN_PHILOX:
        return philox_double(r);
    case GEN_THREEFRY:
        return threefry_double(r);
    case GEN_V4:
        return v4_double(r);
    case GEN_MULTFIBONACCI:
        return mf_double(r);
    case GEN_V5UNIFORM:
        return swb_double(r);
    case GEN_V5NORMAL:
        return sc_double(r);
    case GEN_TWISTER:
    default:
        return mrt__mt_double(r);
    }
}

/* ---- normal draws: twister Ziggurat --------------------------------------
 *
 * MATLAB's 'twister' randn is a 256-layer Ziggurat. Each attempt takes two
 * 32-bit outputs a, b: the layer is i = 255 - (b >> 24) and the 53-bit
 * value U = ((a >> 3) * 2^24 + (b & 0xffffff)) / 2^53 gives x = (2U-1)*X[i].
 * |x| < X[i+1] is accepted at once. Layer 0 is the tail beyond R = X[1]
 * (Marsaglia's exponential method with uniform draws), any other layer
 * accepts x when Y[i] + u*(Y[i+1]-Y[i]) < exp(-x^2/2) with Y = exp(-X^2/2).
 * The edges X are MATLAB's constants, measured to the last digit from
 * ref_rasgele.mat (bit-identical on 20000 draws per seed).
 */
static const double zig_x[257] = {
    3.91075795952492, 3.65415288536101, 3.44927829856143, 3.32024473383983,
    3.2245750520478, 3.147889289518, 3.08352613200214, 3.02783779176959,
    2.97860327988184, 2.93436686720889, 2.89412105361341, 2.85713873087322,
    2.82287739682644, 2.79092117400193, 2.76094400527999, 2.73268535904401,
    2.70593365612306, 2.68051464328574, 2.65628303757674, 2.63311639363158,
    2.61091051848882, 2.58957598670829, 2.56903545268184, 2.54922155032478,
    2.53007523215985, 2.51154444162669, 2.49358304127105, 2.47614993967052,
    2.4592083743347, 2.44272531820036, 2.42667098493715, 2.41101841390112,
    2.39574311978193, 2.38082279517208, 2.36623705671729, 2.35196722737914,
    2.33799614879653, 2.32430801887113, 2.31088825060137, 2.29772334890286,
    2.28480080272449, 2.27210899022838, 2.25963709517379, 2.24737503294739,
    2.23531338492992, 2.22344334009251, 2.21175664288416, 2.20024554661128,
    2.18890277162636, 2.17772146774029, 2.16669518035431, 2.15581781987674,
    2.14508363404789, 2.13448718284602, 2.12402331568952, 2.11368715068665,
    2.10347405571488, 2.09337963113879, 2.0833996939983, 2.07353026351874,
    2.06376754781173, 2.05410793165065, 2.04454796521753, 2.03508435372962,
    2.02571394786385, 2.0164337349062, 2.00724083056053, 1.99813247135842,
    1.98910600761744, 1.98015889690048, 1.97128869793366, 1.96249306494436,
    1.95376974238465, 1.94511656000868, 1.93653142827569, 1.92801233405266,
    1.91955733659319, 1.91116456377125, 1.90283220855043, 1.8945585256707,
    1.88634182853678, 1.878180486293, 1.87007292107127, 1.86201760539967,
    1.8540130597602, 1.84605785028518, 1.83815058658281, 1.83028991968276,
    1.82247454009388, 1.81470317596628, 1.80697459135082, 1.79928758454972,
    1.79164098655216, 1.78403365954944, 1.77646449552452, 1.76893241491127,
    1.76143636531891, 1.75397532031767, 1.74654827828172, 1.73915426128591,
    1.73179231405296, 1.72446150294804, 1.71716091501782, 1.7098896570713,
    1.70264685479992, 1.69543165193456, 1.68824320943719, 1.68108070472517,
    1.67394333092612, 1.66683029616166, 1.65974082285818, 1.65267414708306,
    1.64562951790478, 1.63860619677555, 1.63160345693487, 1.62462058283303,
    1.61765686957301, 1.61071162236983, 1.60378415602609, 1.59687379442279,
    1.58997987002419, 1.58310172339603, 1.57623870273591, 1.56939016341512,
    1.56255546753104, 1.55573398346918, 1.54892508547417, 1.542128153229,
    1.53534257144151, 1.52856772943771, 1.521803020761, 1.51504784277671,
    1.50830159628131, 1.50156368511546, 1.49483351578049, 1.48811049705745,
    1.48139403962819, 1.47468355569786, 1.46797845861808, 1.46127816251028,
    1.45458208188841, 1.44788963128058, 1.44120022484872, 1.43451327600589,
    1.42782819703026, 1.42114439867531, 1.41446128977547, 1.4077782768464,
    1.40109476367925, 1.39441015092814, 1.38772383568998, 1.38103521107586,
    1.37434366577317, 1.36764858359748, 1.36094934303328, 1.35424531676263,
    1.34753587118059, 1.3408203658964, 1.33409815321936, 1.32736857762793,
    1.32063097522106, 1.31388467315022, 1.30712898903073, 1.30036323033084,
    1.29358669373695, 1.28679866449324, 1.27999841571382, 1.27318520766536,
    1.26635828701823, 1.25951688606371, 1.2526602218949, 1.24578749554863,
    1.23889789110569, 1.23199057474614, 1.22506469375653, 1.21811937548548,
    1.2111537262437, 1.20416683014438, 1.19715774787944, 1.19012551542669,
    1.18306914268269, 1.17598761201545, 1.16887987673083, 1.16174485944561,
    1.15458145035993, 1.14738850542085, 1.14016484436815, 1.13290924865253,
    1.12562045921553, 1.11829717411934, 1.11093804601357, 1.10354167942464,
    1.09610662785202, 1.08863139065398, 1.0811144097034, 1.07355406579244,
    1.06594867476212, 1.05829648333067, 1.05059566459093, 1.04284431314415,
    1.03504043983344, 1.02718196603564, 1.01926671746548, 1.01129241744,
    1.00325667954467, 0.99515699963509, 0.986990747099062, 0.978755155294224,
    0.970447311064224, 0.96206414322304, 0.953602409881086, 0.945058684468165,
    0.936429340286575, 0.927710533401999, 0.91889818364959, 0.909987953496718,
    0.900975224461221, 0.891855070732941, 0.882622229585165, 0.87327106808886,
    0.863795545553308, 0.854189171008163, 0.844444954909153, 0.834555354086381,
    0.824512208752291, 0.814306670135215, 0.80392911698997, 0.793369058840623,
    0.782615023307232, 0.771654424224568, 0.760473406430107, 0.749056662017815,
    0.737387211434295, 0.725446140909999, 0.713212285190975, 0.700661841106814,
    0.687767892795788, 0.674499822837293, 0.660822574244419, 0.646695714894993,
    0.63207223638606, 0.61689699000775, 0.601104617755991, 0.584616766106378,
    0.567338257053817, 0.549151702327164, 0.529909720661557, 0.50942332960209,
    0.487443966139235, 0.46363433679088, 0.43751840220787, 0.408389134611989,
    0.375121332878378, 0.335737519214422, 0.286174591792068, 0.215241895984875,
    0.0
};

static const double zig_rinv = 0.273661237329758;   /* 1/R as MATLAB writes it */

static double zig_y(int i)
{
    return exp(-0.5 * zig_x[i] * zig_x[i]);
}

static double mt_normal(mrt_rng *r)
{
    for (;;) {
        unsigned int a = mrt__mt_next(r), b = mrt__mt_next(r);
        int i = 255 - (int)(b >> 24);
        double u = ((double)(a >> 3) * 16777216.0 + (double)(b & 0xffffffu)) * (1.0 / 9007199254740992.0);
        double s = 2.0 * u - 1.0;
        double x = s * zig_x[i];
        if (fabs(x) < zig_x[i + 1]) {
            return x;
        }
        if (i == 0) {
            double x1, y;
            do {
                x1 = -log(mrt__mt_double(r)) * zig_rinv;
                y = -log(mrt__mt_double(r));
            } while (y + y < x1 * x1);
            return s > 0.0 ? zig_x[1] + x1 : -(zig_x[1] + x1);
        } else {
            double y0 = zig_y(i), y1 = zig_y(i + 1);
            if (y0 + mrt__mt_double(r) * (y1 - y0) < exp(-0.5 * x * x)) {
                return x;
            }
        }
    }
}

/* The same Ziggurat on a generator's doubles (combRecursive, measured):
 * an attempt takes u1, u2; layer i = 255 - floor(256*u1), x = (2*u2-1)*X[i];
 * tail and wedge as for twister. v5uniform's and multFibonacci's randn is
 * the same. */
static double zig_double(mrt_rng *r)
{
    for (;;) {
        double u1 = rng_u01(r), u2 = rng_u01(r);
        int i = 255 - (int)(u1 * 256.0);
        double s = 2.0 * u2 - 1.0;
        double x = s * zig_x[i];
        if (fabs(x) < zig_x[i + 1]) {
            return x;
        }
        if (i == 0) {
            double x1, y;
            do {
                x1 = -log(rng_u01(r)) * zig_rinv;
                y = -log(rng_u01(r));
            } while (y + y < x1 * x1);
            return s > 0.0 ? zig_x[1] + x1 : -(zig_x[1] + x1);
        } else {
            double y0 = zig_y(i), y1 = zig_y(i + 1);
            if (y0 + rng_u01(r) * (y1 - y0) < exp(-0.5 * x * x)) {
                return x;
            }
        }
    }
}

static double ds_normal(mrt_rng *r)
{
    for (;;) {
        unsigned long long w1 = ds_next(r), w2 = ds_next(r);
        int i = 255 - (int)((w1 >> 24) & 0xffu);
        double s = 2.0 * (ds_as_double(w2) - 1.0) - 1.0;
        double x = s * zig_x[i];
        if (fabs(x) < zig_x[i + 1]) {
            return x;
        }
        if (i == 0) {
            double x1, y;
            do {
                x1 = -log(rng_u01(r)) * zig_rinv;
                y = -log(rng_u01(r));
            } while (y + y < x1 * x1);
            return s > 0.0 ? zig_x[1] + x1 : -(zig_x[1] + x1);
        } else {
            double y0 = zig_y(i), y1 = zig_y(i + 1);
            if (y0 + rng_u01(r) * (y1 - y0) < exp(-0.5 * x * x)) {
                return x;
            }
        }
    }
}

/* Inversion (philox, threefry): one double through Wichura's AS 241
 * (PPND16). Matches MATLAB exactly in the tails and to the last bit in
 * about 96% of the central draws (1 ulp otherwise). */
static double ppnd16(double p)
{
    double q = p - 0.5, r, v;
    if (fabs(q) <= 0.425) {
        r = 0.180625 - q * q;
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608)
               / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
                       + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
                    + 42.313330701600911252) * r + 1.0);
    }
    r = q < 0.0 ? p : 1.0 - p;
    r = sqrt(-log(r));
    if (r <= 5.0) {
        r -= 1.6;
        v = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                 + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
              + 4.6303378461565452959) * r + 1.42343711074968357734)
            / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                   + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                + 2.05319162663775882187) * r + 1.0);
    } else {
        r -= 5.0;
        v = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                 + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
              + 5.4637849111641143699) * r + 6.6579046435011037772)
            / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                   + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                + 0.59983220655588793769) * r + 1.0);
    }
    return q < 0.0 ? -v : v;
}

/* one standard normal draw */
static int rng_normal(mrt_ctx *c, mrt_rng *r, double *x)
{
    switch (r->type) {
    case GEN_TWISTER:
        *x = mt_normal(r);
        return 0;
    case GEN_SIMDTWISTER:
        *x = ds_normal(r);
        return 0;
    case GEN_COMBRECURSIVE:
    case GEN_MULTFIBONACCI:
    case GEN_V5UNIFORM:
        *x = zig_double(r);
        return 0;
    case GEN_PHILOX:
    case GEN_THREEFRY:
        *x = ppnd16(rng_u01(r));
        return 0;
    case GEN_V4:
        *x = v4_normal(r);
        return 0;
    case GEN_V5NORMAL:
        *x = sc_normal(r);
        return 0;
    default:
        *x = 0.0;
        return not_ready(c, "randn with this generator");
    }
}

/* State as a column of doubles */
static mrt_val *rng_state(mrt_ctx *c, const mrt_rng *r)
{
    int k, n = state_len(r->type);
    const unsigned int *w = r->type == GEN_TWISTER ? r->mt : r->w;
    mrt_val *y = r->type == GEN_MULTFIBONACCI ? mrt_new2(c, MRT_DOUBLE, 0, MF_ROWS, 2)
                                              : mrt_new2(c, MRT_DOUBLE, 0, n, 1);
    if (!y) {
        return NULL;
    }
    if (r->type == GEN_MULTFIBONACCI) {
        for (k = 0; k < MF_ROWS; k++) {
            mrt_re(y)[k] = (double)r->w[2 * k];
            mrt_re(y)[MF_ROWS + k] = (double)r->w[2 * k + 1];
        }
        return y;
    }
    if (r->type == GEN_V5UNIFORM) {
        for (k = 0; k < 33; k++) {
            mrt_re(y)[k] = r->dw[k];
        }
        mrt_re(y)[33] = ldexp((double)r->w[0], -52);
        mrt_re(y)[34] = ldexp((double)r->w[1], -52);
        return y;
    }
    for (k = 0; k < n; k++) {
        mrt_re(y)[k] = (double)w[k];
    }
    return y;
}

static int rng_set_state(mrt_ctx *c, mrt_rng *r, const mrt_val *st)
{
    static const char *const alg[GEN_COUNT] = {
        "mt19937ar", "dsfmt19937", "mrg32k3a", "mlfg6331_64", "philox4x32_10", "threefry4x64_20",
        "mcg16807", "swb2712", "shr3cong"
    };
    int k, n = state_len(r->type), bad = 0;
    unsigned int *w = r->type == GEN_TWISTER ? r->mt : r->w;
    if (st->cls != MRT_DOUBLE || st->cplx || st->n != n) {
        bad = 1;
    }
    if (!bad && r->type == GEN_V5UNIFORM) {
        const double *u = mrt_re(st);
        double i = ldexp(u[33], 52), j = ldexp(u[34], 52);
        for (k = 0; k < 33; k++) {
            if (!(u[k] >= 0.0 && u[k] < 1.0)) {
                bad = 1;
            }
        }
        if (bad || !(i >= 0.0 && i < 32.0) || i != floor(i) || !(j >= 0.0 && j <= 4294967295.0)
            || j != floor(j)) {
            return mrt_error(c, "MATLAB:RandStream:setstate:InvalidState",
                             "Invalid state vector for the %s generator.", alg[r->type]);
        }
        for (k = 0; k < 33; k++) {
            r->dw[k] = u[k];
        }
        r->w[0] = (unsigned int)i;
        r->w[1] = (unsigned int)j;
        return 0;
    }
    for (k = 0; !bad && k < n; k++) {
        double v = mrt_re(st)[k];
        if (!(v >= 0.0 && v <= 4294967295.0) || v != floor(v)) {
            bad = 1;
        }
    }
    if (!bad) {
        unsigned int last = (unsigned int)mrt_re(st)[n - 1];
        if (r->type == GEN_SIMDTWISTER) {
            last = (unsigned int)mrt_re(st)[DS_IDX];
        }
        if ((r->type == GEN_TWISTER && last > MT_N) || (r->type == GEN_PHILOX && last > 1)
            || (r->type == GEN_SIMDTWISTER && last > 2 * DS_N)
            || (r->type == GEN_THREEFRY && last > 3)
            || (r->type == GEN_MULTFIBONACCI
                && (mrt_re(st)[MF_ROWS - 1] != 0.0 || mrt_re(st)[2 * MF_ROWS - 1] >= MF_L))) {
            bad = 1;
        }
    }
    if (bad) {
        return mrt_error(c, "MATLAB:RandStream:setstate:InvalidState",
                         "Invalid state vector for the %s generator.", alg[r->type]);
    }
    if (r->type == GEN_MULTFIBONACCI) {
        for (k = 0; k < MF_ROWS; k++) {
            w[2 * k] = (unsigned int)mrt_re(st)[k];
            w[2 * k + 1] = (unsigned int)mrt_re(st)[MF_ROWS + k];
        }
        return 0;
    }
    for (k = 0; k < n; k++) {
        w[k] = (unsigned int)mrt_re(st)[k];
    }
    return 0;
}

/* ---- rng ---------------------------------------------------------------- */

static int seed_value(mrt_ctx *c, const mrt_val *v, double *s)
{
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:rng:badFirstOpt",
                         "The first input must be a nonnegative integer seed less than 2^32, 'shuffle', 'default', or generator settings captured previously using S = RNG.");
    }
    if (v->n != 1 || v->cplx) {
        return mrt_error(c, "MATLAB:rng:badSeed",
                         "SD must be a nonnegative integer seed less than 2^32.");
    }
    *s = mrt__getd(v, 0);
    /* MATLAB accepts a fractional seed and uses its integer part */
    if (!(*s >= 0.0 && *s < 4294967296.0)) {
        return mrt_error(c, "MATLAB:rng:badSeed",
                         "SD must be a nonnegative integer seed less than 2^32.");
    }
    *s = floor(*s);
    return 0;
}

static double shuffle_seed(void)
{
    /* MATLAB seeds from the current time; any changing value will do */
    double t = (double)time(NULL);
    double k = (double)clock();
    return fmod(t * 1000.0 + k, 4294967296.0);
}

static mrt_val *rng_settings(mrt_ctx *c, const mrt_rng *r)
{
    static const char *const names[3] = { "Type", "Seed", "State" };
    mrt_int one[2] = { 1, 1 };
    mrt_val *s = mrt_new_struct(c, 2, one, 3, names);
    mrt_val *v;
    if (!s) {
        return NULL;
    }
    v = mrt_str(c, gen_names[r->type]);
    if (!v || mrt_field_set(c, &s, "Type", v)) {
        mrt_free(v);
        mrt_free(s);
        return NULL;
    }
    mrt_free(v);
    v = mrt_scalar(c, r->seed);
    if (!v || mrt_field_set(c, &s, "Seed", v)) {
        mrt_free(v);
        mrt_free(s);
        return NULL;
    }
    mrt_free(v);
    v = rng_state(c, r);
    if (!v || mrt_field_set(c, &s, "State", v)) {
        mrt_free(v);
        mrt_free(s);
        return NULL;
    }
    mrt_free(v);
    return s;
}

static int rng_restore(mrt_ctx *c, const mrt_val *s)
{
    int it = mrt__field_index(s, "Type"), is = mrt__field_index(s, "Seed"), ist = mrt__field_index(s, "State");
    const mrt_val *const *f;
    mrt_rng tmp;
    double seed;
    int type;
    if (s->n != 1 || it < 0 || is < 0 || ist < 0) {
        return mrt_error(c, "MATLAB:rng:badSettings",
                         "The settings structure must contain the fields 'Type', 'Seed', and 'State'.");
    }
    f = (const mrt_val *const *)mrt_cells(s);
    type = gen_index(f[it]);
    if (type < 0) {
        return mrt_error(c, "MATLAB:rng:unknownRNGType", "Unknown random number generator type.");
    }
    if (seed_value(c, f[is], &seed) || rng_seed(c, &tmp, type, seed) || rng_set_state(c, &tmp, f[ist])) {
        return MRT_ERR;
    }
    c->rng = tmp;
    return 0;
}

/* first use of the generator in this context: the host's state first */
static int rng_touch(mrt_ctx *c)
{
    if (c->rng_mark && mrt__rng_save(c)) {
        return MRT_ERR;
    }
    if (!c->rng_used) {
        c->rng_used = 1;
        if (c->rng_pull && c->rng_pull(c)) {
            c->rng_used = 0;     /* nothing to write back */
            return MRT_ERR;
        }
    }
    return 0;
}

int mrt_bi_rng(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *prev = NULL;
    mrt_rng tmp;
    /* rng(seed, type), rng('default') and rng(settings) without an output
       set the whole state: the host's state is not read first (it is
       written back after the call) */
    int fresh = !c->rng_used && nout == 0 && nin >= 1 &&
                (in[0]->cls == MRT_STRUCT ? nin == 1 : (nin == 2 || mrt_is_string(in[0], "default")));
    MRT_ARGS(0, 2, 1);
    if (fresh ? c->rng_mark && mrt__rng_save(c) : rng_touch(c)) {
        return MRT_ERR;
    }
    if (nout >= 1 || nin == 0) {
        prev = rng_settings(c, &c->rng);
        if (!prev) {
            return MRT_ERR;
        }
    }
    if (nin >= 1) {
        const mrt_val *a = in[0];
        int type = c->rng.type;
        double seed = 0.0;
        if (nin == 2) {
            type = gen_index(in[1]);
            if (type < 0) {
                mrt_free(prev);
                return mrt_error(c, "MATLAB:rng:unknownRNGType", "Unknown random number generator type.");
            }
        }
        if (a->cls == MRT_STRUCT) {
            if (nin != 1 || rng_restore(c, a)) {
                mrt_free(prev);
                return nin != 1 ? mrt_error(c, "MATLAB:rng:badFirstOpt",
                                            "Specify only one input when restoring settings.")
                                : MRT_ERR;
            }
        } else {
            if (mrt_is_string(a, "default")) {
                if (nin != 1) {
                    mrt_free(prev);
                    return mrt_error(c, "MATLAB:rng:badFirstOpt",
                                     "'default' takes no generator type.");
                }
                type = GEN_TWISTER;
                seed = 0.0;
            } else if (mrt_is_string(a, "shuffle")) {
                seed = shuffle_seed();
            } else if (seed_value(c, a, &seed)) {
                mrt_free(prev);
                return MRT_ERR;
            }
            if (rng_seed(c, &tmp, type, seed)) {
                mrt_free(prev);
                return MRT_ERR;
            }
            c->rng = tmp;
        }
    }
    if (fresh) {
        c->rng_used = 1;
    }
    if (prev) {
        return mrt__ret(out, prev);
    }
    return 0;
}

/* ---- rand / randn -------------------------------------------------------- */

#define RAND_LIKE (1u << MRT_DOUBLE)

static int size_or_class(mrt_ctx *c, const char *fn, int nin, mrt_val *const *in, int *nd, mrt_int *dim, int *cplx)
{
    mrt_cls cls;
    char id[64];
    if (nin >= 1 && in[0]->cls == MRT_CHAR && !mrt_is_string(in[0], "double") && !mrt_is_string(in[0], "like")) {
        if (mrt_is_string(in[0], "single")) {
            return mrt_error(c, "mrt:notImplemented", "%s(..., 'single') is not implemented.", fn);
        }
        return mrt_error(c, "mrt:notImplemented",
                         "%s with legacy generator options is not implemented yet.", fn);
    }
    sprintf(id, "MATLAB:%s:invalidLike", fn);
    if (mrt__size_args(c, nin, in, MRT_DOUBLE, RAND_LIKE, id,
                       "Input following 'like' must be a numeric floating point array.", nd, dim, &cls, cplx)) {
        return MRT_ERR;
    }
    return 0;
}

/* rand/randn(..., 'single') and (..., 'like', single): MATLAB draws the
   doubles from the stream and rounds them to single (measured on twister) */
static int single_class(int nin, mrt_val *const *in)
{
    if (nin >= 1 && in[nin - 1]->cls == MRT_CHAR && mrt_is_string(in[nin - 1], "single")) {
        return 1;
    }
    if (nin >= 2 && in[nin - 2]->cls == MRT_CHAR && mrt_is_string(in[nin - 2], "like")
        && in[nin - 1]->cls == MRT_SINGLE) {
        return 2;
    }
    return 0;
}

static mrt_val *call1(mrt_ctx *c, const char *fn, mrt_val *x)
{
    mrt_val *y = NULL;
    return mrt_call(c, fn, 1, &y, 1, &x) ? NULL : y;
}

static int as_single(mrt_ctx *c, mrt_fn f, int nout, mrt_val **out, int nin, mrt_val *const *in, int drop)
{
    mrt_val *d = NULL, *s = NULL;
    int rc;
    if (drop == 2) {
        /* keep the prototype's complexity rule: like a double of the same kind */
        mrt_val *a[MRT_MAXND + 4];
        int k;
        mrt_val *proto = call1(c, "double", in[nin - 1]);
        if (!proto) {
            return MRT_ERR;
        }
        for (k = 0; k < nin - 1 && k < MRT_MAXND + 3; k++) {
            a[k] = in[k];
        }
        a[nin - 1] = proto;
        rc = f(c, 1, &d, nin, a);
        mrt_free(proto);
    } else {
        rc = f(c, 1, &d, nin - 1, in);
    }
    if (rc) {
        return rc;
    }
    s = call1(c, "single", d);
    mrt_free(d);
    if (!s) {
        return MRT_ERR;
    }
    (void)nout;
    return mrt__ret(out, s);
}

int mrt_bi_rand(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k;
    mrt_val *y;
    MRT_ARGS(0, -1, 1);
    if (rng_touch(c)) {
        return MRT_ERR;
    }
    if (single_class(nin, in)) {
        return as_single(c, mrt_bi_rand, nout, out, nin, in, single_class(nin, in));
    }
    if (size_or_class(c, "rand", nin, in, &nd, dim, &cplx)) {
        return MRT_ERR;
    }
    if (cplx) {
        return mrt_error(c, "MATLAB:rand:complexOrSparsePrototype",
                         "Complex or sparse input following 'like' is not supported.");
    }
    if (!gen_ready(c->rng.type)) {
        return not_ready(c, "rand with this generator");
    }
    y = mrt_new(c, MRT_DOUBLE, cplx, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    if (cplx) {
        for (k = 0; k < 2 * y->n; k++) {
            mrt_cx(y)[k] = rng_u01(&c->rng);
        }
    } else {
        for (k = 0; k < y->n; k++) {
            mrt_re(y)[k] = rng_u01(&c->rng);
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_randn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k;
    mrt_val *y;
    MRT_ARGS(0, -1, 1);
    if (rng_touch(c)) {
        return MRT_ERR;
    }
    if (single_class(nin, in)) {
        return as_single(c, mrt_bi_randn, nout, out, nin, in, single_class(nin, in));
    }
    if (size_or_class(c, "randn", nin, in, &nd, dim, &cplx)) {
        return MRT_ERR;
    }
    if (cplx) {
        return mrt_error(c, "MATLAB:randn:complexOrSparsePrototype",
                         "Complex or sparse input following 'like' is not supported.");
    }
    y = mrt_new(c, MRT_DOUBLE, cplx, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < (cplx ? 2 : 1) * y->n; k++) {
        double x;
        if (rng_normal(c, &c->rng, &x)) {
            mrt_free(y);
            return MRT_ERR;
        }
        if (cplx) {
            mrt_cx(y)[k] = x;
        } else {
            mrt_re(y)[k] = x;
        }
    }
    return mrt__ret(out, y);
}

/* ---- randi / randperm ---------------------------------------------------- */

#define RANDI_BAD "First input must be a positive scalar integer value IMAX, or two integer values [IMIN IMAX] with IMIN less than or equal to IMAX."

int mrt_bi_randi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *lim;
    double lo, hi, span;
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k;
    mrt_val *y;
    MRT_ARGS(1, -1, 1);
    if (rng_touch(c)) {
        return MRT_ERR;
    }
    if (nin >= 2 && in[nin - 1]->cls == MRT_CHAR) {
        /* randi(..., classname): the doubles drawn as for 'double', then
           converted (integer limits are checked against the class) */
        static const char *const CL[] = { "single", "int8", "uint8", "int16", "uint16",
                                          "int32", "uint32", "int64", "uint64" };
        int j;
        for (j = 0; j < 9; j++) {
            if (mrt_is_string(in[nin - 1], CL[j])) {
                mrt_val *d = NULL, *r;
                if (mrt_bi_randi(c, 1, &d, nin - 1, in)) {
                    return MRT_ERR;
                }
                r = call1(c, CL[j], d);
                mrt_free(d);
                return r ? mrt__ret(out, r) : MRT_ERR;
            }
        }
    }
    lim = in[0];
    if ((lim->cls != MRT_DOUBLE && lim->cls != MRT_LOGICAL && lim->cls != MRT_CHAR) || lim->cplx
        || (lim->n != 1 && lim->n != 2)) {
        return mrt_error(c, "MATLAB:RandStream:randi:invalidLimits", RANDI_BAD);
    }
    if (lim->n == 1) {
        lo = 1.0;
        hi = mrt__getd(lim, 0);
    } else {
        lo = mrt__getd(lim, 0);
        hi = mrt__getd(lim, 1);
    }
    if (lo != floor(lo) || hi != floor(hi) || !isfinite(lo) || !isfinite(hi) || hi < lo) {
        return mrt_error(c, "MATLAB:RandStream:randi:invalidLimits", RANDI_BAD);
    }
    if (hi >= 9007199254740992.0 || lo <= -9007199254740992.0) {
        return mrt_error(c, "MATLAB:RandStream:randi:LimitsTooLarge", "IMIN and IMAX must be less than 2^53.");
    }
    span = hi - lo + 1.0;
    if (span > 9007199254740992.0) {
        return mrt_error(c, "MATLAB:RandStream:randi:LimitsTooLarge", "IMIN and IMAX must be less than 2^53.");
    }
    if (size_or_class(c, "randi", nin - 1, in + 1, &nd, dim, &cplx)) {
        return MRT_ERR;
    }
    if (!gen_ready(c->rng.type)) {
        return not_ready(c, "randi with this generator");
    }
    if (cplx) {
        return mrt_error(c, "MATLAB:randi:complexOrSparsePrototype",
                         "Complex or sparse input following 'like' is not supported.");
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    /* one uniform per value: lo - 1 + ceil(u * span) */
    for (k = 0; k < y->n; k++) {
        mrt_re(y)[k] = lo - 1.0 + ceil(rng_u01(&c->rng) * span);
    }
    return mrt__ret(out, y);
}

/*
 * randperm(n): the order that sorts n uniform draws (stable), as MATLAB's
 * [~, p] = sort(rand(1, n)).
 * randperm(n, k), k < n: k draws, each picks one of the n-i items still
 * left (floor(u*(n-i))) and moves the last one left into its place.
 * Used while 4k < n.
 * randperm(n, k), n <= 4k < 4n: two draws per item. The first picks the
 * next item of a sorted sample by sequential skips (u' = 1-u: skip while
 * top/left > u', with top = n-k shrinking along; the last item is
 * floor(left*u) further on). The second places the item inside-out:
 * position floor(u*(m+1)) among the m items placed so far.
 * randperm(n, n): inside-out shuffle, item i+1 goes to position
 * floor(u*(i+1)) for i = 1..n-1 (one draw each).
 */
typedef struct { double u; mrt_int i; } perm_key;

static int perm_cmp(const void *pa, const void *pb)
{
    const perm_key *a = (const perm_key *)pa, *b = (const perm_key *)pb;
    if (a->u < b->u) {
        return -1;
    }
    if (a->u > b->u) {
        return 1;
    }
    return a->i < b->i ? -1 : (a->i > b->i);
}

static int randperm_fill(mrt_ctx *c, mrt_val **out, mrt_int n, mrt_int k, int haveK)
{
    mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, 1, k);
    double *p;
    mrt_int i;
    if (!y) {
        return MRT_ERR;
    }
    p = mrt_re(y);
    if (!haveK) {
        perm_key *key = (perm_key *)malloc((size_t)(n > 0 ? n : 1) * sizeof(perm_key));
        if (!key) {
            mrt_free(y);
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (i = 0; i < n; i++) {
            key[i].u = rng_u01(&c->rng);
            key[i].i = i;
        }
        qsort(key, (size_t)n, sizeof(perm_key), perm_cmp);
        for (i = 0; i < n; i++) {
            p[i] = (double)(key[i].i + 1);
        }
        free(key);
    } else if (k == n) {
        for (i = 0; i < n; i++) {
            mrt_int j = i > 0 ? (mrt_int)(rng_u01(&c->rng) * (double)(i + 1)) : 0;
            if (j == i) {
                p[i] = (double)(i + 1);
            } else {
                p[i] = p[j];
                p[j] = (double)(i + 1);
            }
        }
    } else if (k > 0 && 4 * k >= n) {
        double top = (double)(n - k), left = (double)n, cur = 0.0;
        mrt_int m;
        for (m = 0; m < k; m++) {
            mrt_int j;
            if (m < k - 1) {
                double v = 1.0 - rng_u01(&c->rng);
                double quot = top / left, skip = 0.0;
                while (quot > v) {
                    skip += 1.0;
                    top -= 1.0;
                    left -= 1.0;
                    quot = quot * top / left;
                }
                cur += skip + 1.0;
                left -= 1.0;
            } else {
                cur += floor(left * rng_u01(&c->rng)) + 1.0;
            }
            j = (mrt_int)(rng_u01(&c->rng) * (double)(m + 1));
            if (j == m) {
                p[m] = cur;
            } else {
                p[m] = p[j];
                p[j] = cur;
            }
        }
    } else if (k > 0) {
        double *pool = (double *)malloc((size_t)n * sizeof(double));
        if (!pool) {
            mrt_free(y);
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (i = 0; i < n; i++) {
            pool[i] = (double)(i + 1);
        }
        for (i = 0; i < k; i++) {
            mrt_int r = (mrt_int)(rng_u01(&c->rng) * (double)(n - i));
            p[i] = pool[r];
            pool[r] = pool[n - i - 1];
        }
        free(pool);
    }
    return mrt__ret(out, y);
}

int mrt_bi_randperm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double n, k;
    MRT_ARGS(1, 2, 1);
    if (rng_touch(c)) {
        return MRT_ERR;
    }
    if (mrt_get_double(c, in[0], &n)) {
        return MRT_ERR;
    }
    if (!(n >= 0.0) || n != floor(n) || !isfinite(n)) {
        return mrt_error(c, "MATLAB:randperm:inputType", "Input N must be a nonnegative integer.");
    }
    k = n;
    if (nin == 2) {
        if (mrt_get_double(c, in[1], &k)) {
            return MRT_ERR;
        }
        if (!(k >= 0.0) || k != floor(k) || !isfinite(k)) {
            return mrt_error(c, "MATLAB:randperm:inputType", "Input K must be a nonnegative integer.");
        }
        if (k > n) {
            return mrt_error(c, "MATLAB:randperm:inputKTooLarge", "K must be less than or equal to N.");
        }
    }
    if (!gen_ready(c->rng.type)) {
        return not_ready(c, "randperm with this generator");
    }
    return randperm_fill(c, out, (mrt_int)n, (mrt_int)k, nin == 2);
}
