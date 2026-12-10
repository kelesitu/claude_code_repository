/*
 * mrt_rand.c - random number generators with MATLAB's streams.
 *
 * MATLAB's default generator ('twister') is MT19937 (mt19937ar):
 * rng(0) seeds it with 5489, rng(s) with s. rand draws the 53-bit
 * value ((a >> 5) * 2^26 + (b >> 6)) / 2^53 from two 32-bit outputs and
 * skips 0. The rest of the stream functions (randn, randi, randperm,
 * other generator types) follow once ref_rasgele.mat is measured.
 */
#include "mrt_internal.h"

#include <string.h>

#define MT_N 624
#define MT_M 397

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

void mrt_rng_init(mrt_rng *r)
{
    memset(r, 0, sizeof(*r));
    r->type = 0;
    r->seed = 0.0;
    r->normal = 0;
    mrt__mt_seed(r, 5489u);
}
