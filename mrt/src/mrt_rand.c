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
 * The normal transform, randi, randperm and the other generator types are
 * matched to MATLAB from ref_rasgele.mat (ip_ref_cases_rasgele.m); until
 * a part is measured it reports mrt:notImplemented rather than give
 * numbers that differ from MATLAB's.
 */
#include "mrt_internal.h"

#include <math.h>
#include <stdio.h>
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

/* implemented generators */
static int gen_ready(int type)
{
    return type == GEN_TWISTER;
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

/* ---- stream operations --------------------------------------------------- */

void mrt_rng_init(mrt_rng *r)
{
    memset(r, 0, sizeof(*r));
    r->type = GEN_TWISTER;
    r->seed = 0.0;
    r->normal = 0;
    mrt__mt_seed(r, 5489u);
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
        char msg[64];
        sprintf(msg, "Generator '%s'", gen_names[type]);
        return not_ready(c, msg);
    }
    memset(r, 0, sizeof(*r));
    r->type = type;
    r->seed = seed;
    r->normal = 0;
    switch (type) {
    case GEN_TWISTER:
    default:
        mrt__mt_seed(r, seed == 0.0 ? 5489u : (unsigned int)seed);
        break;
    }
    return 0;
}

/* one uniform draw on (0,1) */
static double rng_u01(mrt_rng *r)
{
    switch (r->type) {
    case GEN_TWISTER:
    default:
        return mrt__mt_double(r);
    }
}

/* one standard normal draw */
static int rng_normal(mrt_ctx *c, mrt_rng *r, double *x)
{
    (void)r;
    *x = 0.0;
    return not_ready(c, "randn");
}

/* State as a column of doubles */
static mrt_val *rng_state(mrt_ctx *c, const mrt_rng *r)
{
    mrt_val *y;
    int k;
    switch (r->type) {
    case GEN_TWISTER:
    default:
        y = mrt_new2(c, MRT_DOUBLE, 0, MT_N + 1, 1);
        if (!y) {
            return NULL;
        }
        for (k = 0; k <= MT_N; k++) {
            mrt_re(y)[k] = (double)r->mt[k];
        }
        return y;
    }
}

static int rng_set_state(mrt_ctx *c, mrt_rng *r, const mrt_val *st)
{
    int k;
    switch (r->type) {
    case GEN_TWISTER:
    default:
        if (st->cls != MRT_DOUBLE || st->cplx || st->n != MT_N + 1) {
            return mrt_error(c, "MATLAB:RandStream:setstate:InvalidState",
                             "Invalid state vector for the mt19937ar generator.");
        }
        for (k = 0; k <= MT_N; k++) {
            double v = mrt_re(st)[k];
            if (!(v >= 0.0 && v <= 4294967295.0) || v != floor(v)) {
                return mrt_error(c, "MATLAB:RandStream:setstate:InvalidState",
                                 "Invalid state vector for the mt19937ar generator.");
            }
            r->mt[k] = (unsigned int)v;
        }
        if (r->mt[MT_N] > MT_N) {
            return mrt_error(c, "MATLAB:RandStream:setstate:InvalidState",
                             "Invalid state vector for the mt19937ar generator.");
        }
        return 0;
    }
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
                         "The seed value must be a nonnegative integer less than 2^32.");
    }
    *s = mrt__getd(v, 0);
    if (!(*s >= 0.0 && *s < 4294967296.0) || *s != floor(*s)) {
        return mrt_error(c, "MATLAB:rng:badSeed",
                         "The seed value must be a nonnegative integer less than 2^32.");
    }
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

int mrt_bi_rng(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *prev = NULL;
    mrt_rng tmp;
    MRT_ARGS(0, 2, 1);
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
    if (nin >= 1 && in[nin - 1]->cls == MRT_CHAR && mrt_is_string(in[nin - 1], "single")) {
        return mrt_error(c, "mrt:notImplemented", "%s(..., 'single') is not implemented.", fn);
    }
    sprintf(id, "MATLAB:%s:invalidLike", fn);
    if (mrt__size_args(c, nin, in, MRT_DOUBLE, RAND_LIKE, id,
                       "Input following 'like' must be a numeric floating point array.", nd, dim, &cls, cplx)) {
        return MRT_ERR;
    }
    return 0;
}

int mrt_bi_rand(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k;
    mrt_val *y;
    MRT_ARGS(0, -1, 1);
    if (size_or_class(c, "rand", nin, in, &nd, dim, &cplx)) {
        return MRT_ERR;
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
    if (size_or_class(c, "randn", nin, in, &nd, dim, &cplx)) {
        return MRT_ERR;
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

int mrt_bi_randi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *lim;
    double lo, hi;
    int nd, cplx;
    mrt_int dim[MRT_MAXND];
    MRT_ARGS(1, -1, 1);
    lim = in[0];
    if (lim->cls != MRT_DOUBLE && lim->cls != MRT_LOGICAL && lim->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:randi:invalidLimits",
                         "The first input must be a positive integer scalar value, or a 2-element vector of integers.");
    }
    if (lim->cplx || (lim->n != 1 && lim->n != 2)) {
        return mrt_error(c, "MATLAB:randi:invalidLimits",
                         "The first input must be a positive integer scalar value, or a 2-element vector of integers.");
    }
    if (lim->n == 1) {
        lo = 1.0;
        hi = mrt__getd(lim, 0);
    } else {
        lo = mrt__getd(lim, 0);
        hi = mrt__getd(lim, 1);
    }
    if (lo != floor(lo) || hi != floor(hi) || !isfinite(lo) || !isfinite(hi) || hi < lo) {
        return mrt_error(c, "MATLAB:randi:invalidLimits",
                         "The first input must be a positive integer scalar value, or a 2-element vector of integers.");
    }
    if (size_or_class(c, "randi", nin - 1, in + 1, &nd, dim, &cplx)) {
        return MRT_ERR;
    }
    return not_ready(c, "randi");
}

int mrt_bi_randperm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double n, k;
    MRT_ARGS(1, 2, 1);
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
    return not_ready(c, "randperm");
}
