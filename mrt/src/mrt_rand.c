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
 * bit-identical values and the same number of words used per call. The
 * other generator types report mrt:notImplemented rather than give
 * numbers that differ from MATLAB's.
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

/* one standard normal draw */
static int rng_normal(mrt_ctx *c, mrt_rng *r, double *x)
{
    switch (r->type) {
    case GEN_TWISTER:
        *x = mt_normal(r);
        return 0;
    default:
        *x = 0.0;
        return not_ready(c, "randn with this generator");
    }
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
 * Measured on k << n; MATLAB takes another path when k is a large part of
 * n (see faz1_plan.md), which this does not reproduce yet.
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
