/*
 * mrt_reduce.c - reductions along a dimension: sum, prod, mean, median,
 * mode, var, std, max, min, bounds, any, all, the cumulative forms
 * (cumsum, cumprod, cummax, cummin), diff, trapz, cumtrapz, maxk, mink,
 * nonzeros.
 *
 * Sums and products run sequentially from the first element along the
 * dimension (measured: MATLAB's results for 1000-element vectors and the
 * columns / rows of 1000x3 matrices agree bit for bit with this order).
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int num_like(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int undefined_for(mrt_ctx *c, const char *fn, const mrt_val *x)
{
    return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.", fn,
                     mrt_class_name(x));
}

/* ---- options -------------------------------------------------------------------- */
typedef struct {
    int dim;        /* 0-based; -1: default */
    int all;
    int nan;        /* -1 default, 0 includenan, 1 omitnan */
    int type;       /* 0 default, 1 'double', 2 'native' */
    int reverse;
} ropt;

/* trailing option strings from in[first..] */
static int parse_flags(mrt_ctx *c, const char *fn, int nin, mrt_val *const *in, int first, ropt *o, unsigned allow)
{
    int k;
    for (k = first; k < nin; k++) {
        const mrt_val *v = in[k];
        if (v->cls != MRT_CHAR) {
            char id[64];
            sprintf(id, "MATLAB:%s:unknownFlag", fn);
            return mrt_error(c, id, "Invalid option. Option must be 'all', 'double', 'native', 'default', 'omitnan', or 'includenan'.");
        }
        if ((allow & 1) && mrt_is_string(v, "all")) {
            o->all = 1;
        } else if ((allow & 2) && mrt_is_string(v, "omitnan")) {
            o->nan = 1;
        } else if ((allow & 2) && mrt_is_string(v, "includenan")) {
            o->nan = 0;
        } else if ((allow & 4) && mrt_is_string(v, "native")) {
            o->type = 2;
        } else if ((allow & 4) && mrt_is_string(v, "double")) {
            o->type = 1;
        } else if ((allow & 4) && mrt_is_string(v, "default")) {
            o->type = 0;
        } else if ((allow & 8) && mrt_is_string(v, "reverse")) {
            o->reverse = 1;
        } else if ((allow & 8) && mrt_is_string(v, "forward")) {
            o->reverse = 0;
        } else {
            char id[64];
            sprintf(id, "MATLAB:%s:unknownFlag", fn);
            return mrt_error(c, id, "Invalid option.");
        }
    }
    return 0;
}

/* (x, dim?, flags...) starting at in[at] */
static int parse_dim_flags(mrt_ctx *c, const char *fn, int nin, mrt_val *const *in, int at, ropt *o, unsigned allow)
{
    o->dim = -1;
    o->all = 0;
    o->nan = -1;
    o->type = 0;
    o->reverse = 0;
    if (at < nin && in[at]->cls != MRT_CHAR) {
        const mrt_val *d = in[at];
        double x;
        if (d->n != 1 || !mrt__is_intscalar(d) || (x = mrt__getd(d, 0)) < 1) {
            if (d->n > 1) {
                return mrt_error(c, "mrt:notImplemented", "Vector dimension arguments are not implemented yet.");
            }
            return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                             "Dimension argument must be a positive integer scalar within indexing range.");
        }
        o->dim = x > 64 ? 64 : (int)x - 1;
        at++;
    }
    return parse_flags(c, fn, nin, in, at, o, allow);
}

static int default_dim(const mrt_val *x)
{
    int k;
    for (k = 0; k < x->nd; k++) {
        if (x->dim[k] != 1) {
            return k;
        }
    }
    return 0;
}

static int is_e00(const mrt_val *x)
{
    return x->nd == 2 && x->dim[0] == 0 && x->dim[1] == 0;
}

/* ---- geometry ------------------------------------------------------------------- */
typedef struct {
    mrt_int inner, len, outer;
    int nd;
    mrt_int od[MRT_MAXND];
} rgeo;

/* reduce along dim (or everything); the reduced dimension becomes 1, or
   stays 0 when keep0 and it is empty (max/min: nothing to return) */
static void geo(const mrt_val *x, int dim, int all, int keep0, rgeo *g)
{
    int k;
    for (k = 0; k < MRT_MAXND; k++) {
        g->od[k] = 1;
    }
    if (all) {
        g->inner = 1;
        g->len = x->n;
        g->outer = 1;
        g->nd = 2;
        return;
    }
    g->nd = x->nd > dim + 1 ? x->nd : dim + 1;
    if (g->nd > MRT_MAXND) {
        g->nd = MRT_MAXND;
    }
    for (k = 0; k < x->nd; k++) {
        g->od[k] = x->dim[k];
    }
    if (dim >= x->nd) {
        g->inner = x->n;
        g->len = 1;
        g->outer = 1;
        g->nd = x->nd;
        return;
    }
    g->inner = 1;
    for (k = 0; k < dim; k++) {
        g->inner *= x->dim[k];
    }
    g->len = x->dim[dim];
    g->outer = 1;
    for (k = dim + 1; k < x->nd; k++) {
        g->outer *= x->dim[k];
    }
    g->od[dim] = (keep0 && g->len == 0) ? 0 : 1;
}

/* the reduction set up the usual way: dim given, 'all', or the default
   (first non-singleton dimension; [] reduces to a scalar when e00all) */
static void geo_default(const mrt_val *x, const ropt *o, int e00all, int keep0, rgeo *g)
{
    if (o->all || (o->dim < 0 && e00all && is_e00(x))) {
        geo(x, 0, 1, keep0, g);
        return;
    }
    geo(x, o->dim >= 0 ? o->dim : default_dim(x), 0, keep0, g);
}

#define AT(g, i, k, o) ((i) + (k) * (g)->inner + (o) * (g)->inner * (g)->len)

static mrt_val *finish(mrt_ctx *c, mrt_val *y)
{
    if (y && y->cplx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

static mrt_z pmul(mrt_z a, mrt_z b);

/* ---- sum / prod ------------------------------------------------------------------- */
static int sum_prod(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int prod)
{
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *y;
    mrt_int i, k, q;
    MRT_ARGS(1, 4, 1);
    x = in[0];
    if (nin == 1 && x->cls == MRT_DOUBLE && !x->cplx && x->nd == 2 && x->n >= 1 &&
        (x->dim[0] == 1 || x->dim[1] == 1)) {
        /* a real double vector: the same sequence of operations as below */
        const double *p = (const double *)x->data;
        double s = p[0];
        if (prod) {
            for (k = 1; k < x->n; k++) {
                s *= p[k];
            }
        } else {
            for (k = 1; k < x->n; k++) {
                s += p[k];
            }
        }
        y = mrt_scalar(c, s);
        return y ? mrt__ret(out, y) : MRT_ERR;
    }
    if (nin == 1 && x->cls == MRT_LOGICAL && x->nd == 2 && x->n >= 1 &&
        (x->dim[0] == 1 || x->dim[1] == 1)) {
        /* a logical vector: a count (or all-true test), exact in any order */
        const mrt_bool *p = mrt_lg(x);
        mrt_int cnt = 0;
        for (k = 0; k < x->n; k++) {
            cnt += p[k] != 0;
        }
        y = mrt_scalar(c, prod ? (cnt == x->n ? 1.0 : 0.0) : (double)cnt);
        return y ? mrt__ret(out, y) : MRT_ERR;
    }
    if (!num_like(x)) {
        return undefined_for(c, prod ? "prod" : "sum", x);
    }
    if (prod && x->cls == MRT_CHAR) {
        return mrt_error(c, "MATLAB:prod:charInput", "PROD does not work with char inputs.");
    }
    if (parse_dim_flags(c, prod ? "prod" : "sum", nin, in, 1, &o, 1 | 2 | 4)) {
        return MRT_ERR;
    }
    geo_default(x, &o, 1, 0, &g);
    if (o.type == 2 && x->cls == MRT_LOGICAL && !prod) {
        y = mrt_new(c, MRT_LOGICAL, 0, g.nd, g.od);
        if (!y) {
            return MRT_ERR;
        }
        for (q = 0; q < g.outer; q++) {
            for (i = 0; i < g.inner; i++) {
                int any = 0;
                for (k = 0; k < g.len; k++) {
                    any |= mrt_lg(x)[AT(&g, i, k, q)] != 0;
                }
                mrt_lg(y)[i + q * g.inner] = (mrt_bool)any;
            }
        }
        return mrt__ret(out, y);
    }
    if (o.type == 2 && x->cls == MRT_CHAR) {
        return mrt_error(c, prod ? "MATLAB:prod:nativeChar" : "MATLAB:sum:nativeChar",
                         "'native' is not supported for char inputs.");
    }
    y = mrt_new(c, MRT_DOUBLE, x->cplx, g.nd, g.od);
    if (!y) {
        return MRT_ERR;
    }
    if (x->cls == MRT_DOUBLE && !x->cplx && o.nan != 1) {
        /* real double: the operations of the loop below, each output
           accumulated in the same order (across a row of outputs at a time
           when reducing a later dimension) */
        const double *p = (const double *)x->data;
        double *r = (double *)y->data;
        for (q = 0; q < g.outer; q++) {
            double *rq = r + q * g.inner;
            if (g.len == 0) {
                for (i = 0; i < g.inner; i++) {
                    rq[i] = prod ? 1.0 : 0.0;
                }
                continue;
            }
            if (g.inner == 1) {
                const double *pq = p + AT(&g, 0, 0, q);
                double a = pq[0];
                if (prod) {
                    for (k = 1; k < g.len; k++) {
                        a *= pq[k];
                    }
                } else {
                    for (k = 1; k < g.len; k++) {
                        a += pq[k];
                    }
                }
                rq[0] = a;
                continue;
            }
            memcpy(rq, p + AT(&g, 0, 0, q), (size_t)g.inner * sizeof(double));
            for (k = 1; k < g.len; k++) {
                const double *pk = p + AT(&g, 0, k, q);
                if (prod) {
                    for (i = 0; i < g.inner; i++) {
                        rq[i] *= pk[i];
                    }
                } else {
                    for (i = 0; i < g.inner; i++) {
                        rq[i] += pk[i];
                    }
                }
            }
        }
        return mrt__ret(out, y);
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_z s = mrt_z_make(prod ? 1.0 : 0.0, 0.0);
            int first = 1;
            for (k = 0; k < g.len; k++) {
                mrt_int e = AT(&g, i, k, q);
                mrt_z v = mrt_z_make(mrt__getd(x, e), mrt__geti(x, e));
                if (o.nan == 1 && (isnan(v.re) || isnan(v.im))) {
                    continue;
                }
                if (first) {
                    s = v;
                    first = 0;
                } else if (!prod) {
                    s.re += v.re;
                    s.im += v.im;
                } else if (!x->cplx) {
                    s.re *= v.re;
                } else {
                    s = pmul(s, v);
                }
            }
            if (y->cplx) {
                mrt_cx(y)[2 * (i + q * g.inner)] = s.re;
                mrt_cx(y)[2 * (i + q * g.inner) + 1] = s.im;
            } else {
                mrt_re(y)[i + q * g.inner] = s.re;
            }
        }
    }
    return mrt__ret(out, finish(c, y));
}

int mrt_bi_sum(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return sum_prod(c, nout, out, nin, in, 0);
}

int mrt_bi_prod(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return sum_prod(c, nout, out, nin, in, 1);
}

/* ---- mean: sum(x) ./ n ---------------------------------------------------------- */
int mrt_bi_mean(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *y;
    mrt_int i, k, q;
    MRT_ARGS(1, 4, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, "mean", x);
    }
    if (parse_dim_flags(c, "mean", nin, in, 1, &o, 1 | 2 | 4)) {
        return MRT_ERR;
    }
    geo_default(x, &o, 1, 0, &g);
    y = mrt_new(c, MRT_DOUBLE, x->cplx, g.nd, g.od);
    if (!y) {
        return MRT_ERR;
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_z s = mrt_z_make(0.0, 0.0);
            mrt_int n = 0;
            int first = 1;
            for (k = 0; k < g.len; k++) {
                mrt_int e = AT(&g, i, k, q);
                mrt_z v = mrt_z_make(mrt__getd(x, e), mrt__geti(x, e));
                if (o.nan == 1 && (isnan(v.re) || isnan(v.im))) {
                    continue;
                }
                n++;
                if (first) {
                    s = v;
                    first = 0;
                } else {
                    s.re += v.re;
                    s.im += v.im;
                }
            }
            if (y->cplx) {
                mrt_cx(y)[2 * (i + q * g.inner)] = s.re / (double)n;
                mrt_cx(y)[2 * (i + q * g.inner) + 1] = s.im == 0.0 ? 0.0 : s.im / (double)n;
            } else {
                mrt_re(y)[i + q * g.inner] = s.re / (double)n;
            }
        }
    }
    return mrt__ret(out, finish(c, y));
}

/* ---- comparisons: real, or complex by abs then angle (mrt__zcmp, mrt_sort.c) ------------ */
static int zcmp(mrt_z a, mrt_z b, int cplx)
{
    return mrt__zcmp(a, b, cplx, 0);
}

/* complex product as MATLAB's prod/cumprod form it: the element-wise product of times */
static mrt_z pmul(mrt_z a, mrt_z b)
{
    return mrt__zmul(a, b);
}

static mrt_z zget(const mrt_val *x, mrt_int k)
{
    return mrt_z_make(mrt__getd(x, k), mrt__geti(x, k));
}

static void put(mrt_val *y, mrt_int t, mrt_z v)
{
    if (y->cls == MRT_LOGICAL) {
        mrt_lg(y)[t] = (mrt_bool)(v.re != 0.0);
    } else if (y->cplx) {
        mrt_cx(y)[2 * t] = v.re;
        mrt_cx(y)[2 * t + 1] = v.im;
    } else {
        mrt_re(y)[t] = v.re;
    }
}

/* ---- ascending order of a slice (median, mode) --------------------------------------------- */
static int zisnan(mrt_z v)
{
    return isnan(v.re) || isnan(v.im);
}

static int zless(mrt_z a, mrt_z b, int cplx)
{
    if (zisnan(a)) {
        return 0;
    }
    if (zisnan(b)) {
        return 1;
    }
    return zcmp(a, b, cplx) < 0;
}

/* stable merge sort, NaN values last in their original order; tmp holds n values */
static void zsort(mrt_z *v, mrt_int n, int cplx, mrt_z *tmp)
{
    mrt_int w, lo;
    for (w = 1; w < n; w *= 2) {
        for (lo = 0; lo < n; lo += 2 * w) {
            mrt_int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
            mrt_int p = lo, r = mid, t = lo;
            while (p < mid && r < hi) {
                tmp[t++] = zless(v[r], v[p], cplx) ? v[r++] : v[p++];
            }
            while (p < mid) {
                tmp[t++] = v[p++];
            }
            while (r < hi) {
                tmp[t++] = v[r++];
            }
        }
        memcpy(v, tmp, (size_t)n * sizeof(mrt_z));
    }
}

/* every imaginary part zero: MATLAB's x(:) or other indexing turns such a value real */
static int imag_all_zero(const mrt_val *x)
{
    mrt_int k;
    if (!x->cplx) {
        return 1;
    }
    for (k = 0; k < x->n; k++) {
        if (mrt_cx(x)[2 * k + 1] != 0.0) {
            return 0;
        }
    }
    return 1;
}

/* ---- median ---------------------------------------------------------------------- */
/* MATLAB's mean of the two middle values: a + (b-a)/2 when sign(a) == sign(b) and both are
 * finite, (a+b)/2 otherwise (sign of a complex value is a ./ abs(a)) */
static double meanof(double a, double b)
{
    if ((a < 0) != (b < 0) || (a == 0) != (b == 0) || isinf(a) || isinf(b)) {
        return (a + b) / 2;
    }
    return a + (b - a) / 2;
}

static mrt_z zmeanof(mrt_z a, mrt_z b, int cplx)
{
    double ha, hb;
    int same;
    if (!cplx) {
        return mrt_z_make(meanof(a.re, b.re), 0.0);
    }
    ha = mrt_fd_hypot(a.re, a.im);
    hb = mrt_fd_hypot(b.re, b.im);
    if (ha == 0.0 || hb == 0.0) {
        same = ha == hb;
    } else {
        same = a.re / ha == b.re / hb && a.im / ha == b.im / hb;
    }
    if (!same || isinf(a.re) || isinf(a.im) || isinf(b.re) || isinf(b.im)) {
        return mrt_z_make((a.re + b.re) / 2, (a.im + b.im) / 2);
    }
    return mrt_z_make(a.re + (b.re - a.re) / 2, a.im + (b.im - a.im) / 2);
}

int mrt_bi_median(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *y;
    mrt_int i, k, q;
    mrt_z *buf;
    int cplx;
    MRT_ARGS(1, 3, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, "median", x);
    }
    if (parse_dim_flags(c, "median", nin, in, 1, &o, 1 | 2)) {
        return MRT_ERR;
    }
    /* median(x, 'all') works on x(:), which is real when every imaginary part is zero */
    cplx = x->cplx && !(o.all && imag_all_zero(x));
    geo_default(x, &o, 1, 0, &g);
    y = mrt_new(c, x->cls == MRT_LOGICAL ? MRT_LOGICAL : MRT_DOUBLE, cplx, g.nd, g.od);
    buf = (mrt_z *)malloc((size_t)(g.len > 0 ? 2 * g.len : 2) * sizeof(mrt_z));
    if (!y || !buf) {
        mrt_free(y);
        free(buf);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_int m = 0;
            int nan = 0;
            mrt_z r;
            for (k = 0; k < g.len; k++) {
                mrt_z v = zget(x, AT(&g, i, k, q));
                if (!cplx) {
                    v.im = 0.0;
                }
                if (zisnan(v)) {
                    nan = 1;
                    continue;
                }
                buf[m++] = v;
            }
            if ((nan && o.nan != 1) || m == 0) {
                r = mrt_z_make(NAN, 0.0);
            } else {
                zsort(buf, m, cplx, buf + g.len);
                r = (m % 2) ? buf[m / 2] : zmeanof(buf[m / 2 - 1], buf[m / 2], cplx);
            }
            put(y, i + q * g.inner, r);
        }
    }
    free(buf);
    return mrt__ret(out, finish(c, y));
}

/* ---- mode -------------------------------------------------------------------------- */
/* NaN values are distinct (each one its own value, sorted last); the result is the smallest of
 * the most frequent values; a complex input with zero imaginary parts is treated as real */
static int zsame(mrt_z a, mrt_z b)
{
    return a.re == b.re && a.im == b.im;
}

int mrt_bi_mode(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *m = NULL, *f = NULL, *cc = NULL;
    mrt_int i, k, q;
    mrt_z *buf;
    int cplx, e00;
    MRT_ARGS(1, 2, 3);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, "mode", x);
    }
    if (parse_dim_flags(c, "mode", nin, in, 1, &o, 0)) {
        return MRT_ERR;
    }
    e00 = o.dim < 0 && is_e00(x);
    if (e00) {
        mrt_warning(c, "MATLAB:mode:EmptyInput", "Mode of an empty array is NaN.");
    }
    cplx = x->cplx && !imag_all_zero(x);
    geo_default(x, &o, 1, 0, &g);
    m = mrt_new(c, x->cls == MRT_LOGICAL ? MRT_LOGICAL : MRT_DOUBLE, cplx, g.nd, g.od);
    f = mrt_new(c, MRT_DOUBLE, 0, g.nd, g.od);
    cc = nout > 2 ? mrt_new(c, MRT_CELL, 0, g.nd, g.od) : NULL;
    buf = (mrt_z *)malloc((size_t)(g.len > 0 ? 2 * g.len : 2) * sizeof(mrt_z));
    if (!m || !f || (nout > 2 && !cc) || !buf) {
        mrt_free(m);
        mrt_free(f);
        mrt_free(cc);
        free(buf);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_int n = 0, best = 0, run, j, nb = 0;
            mrt_z r = mrt_z_make(NAN, 0.0);
            for (k = 0; k < g.len; k++) {
                mrt_z v = zget(x, AT(&g, i, k, q));
                if (!cplx) {
                    v.im = 0.0;
                }
                buf[n++] = v;
            }
            zsort(buf, n, cplx, buf + g.len);
            for (j = 0; j < n; j += run) {
                for (run = 1; j + run < n && zsame(buf[j + run], buf[j]); run++) {
                }
                if (run > best) {
                    best = run;
                    r = buf[j];
                }
            }
            put(m, i + q * g.inner, r);
            mrt_re(f)[i + q * g.inner] = (double)best;
            if (cc) {
                mrt_val *list;
                for (j = 0; j < n; j += run) {
                    for (run = 1; j + run < n && zsame(buf[j + run], buf[j]); run++) {
                    }
                    nb += run == best;
                }
                /* an empty slice gives zeros(0,1) for mode([]) and zeros(1,0) otherwise */
                list = n ? mrt_new2(c, m->cls, cplx, nb, 1)
                         : (e00 ? mrt_new2(c, m->cls, 0, 0, 1) : mrt_new2(c, m->cls, 0, 1, 0));
                if (!list) {
                    mrt_free(m);
                    mrt_free(f);
                    mrt_free(cc);
                    free(buf);
                    return MRT_ERR;
                }
                for (nb = 0, j = 0; j < n; j += run) {
                    for (run = 1; j + run < n && zsame(buf[j + run], buf[j]); run++) {
                    }
                    if (run == best) {
                        put(list, nb++, buf[j]);
                    }
                }
                list = finish(c, list);
                if (!list) {
                    mrt_free(m);
                    mrt_free(f);
                    mrt_free(cc);
                    free(buf);
                    return MRT_ERR;
                }
                mrt_cells(cc)[i + q * g.inner] = list;
            }
        }
    }
    free(buf);
    out[0] = finish(c, m);
    if (!out[0]) {
        mrt_free(f);
        mrt_free(cc);
        return MRT_ERR;
    }
    if (nout > 1) {
        out[1] = f;
    } else {
        mrt_free(f);
    }
    if (nout > 2) {
        out[2] = cc;
    }
    return 0;
}

/* ---- var / std ------------------------------------------------------------------------ */
static int var_std(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int isstd)
{
    const mrt_val *x, *w = NULL;
    ropt o;
    rgeo g;
    mrt_val *y;
    mrt_int i, k, q;
    double wflag = 0;
    const char *fn = isstd ? "std" : "var";
    MRT_ARGS(1, 4, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, fn, x);
    }
    if (nin >= 2 && in[1]->cls != MRT_CHAR) {
        const mrt_val *a = in[1];
        if (a->n == 1) {
            wflag = mrt__getd(a, 0);
            if (wflag != 0.0 && wflag != 1.0) {
                return mrt_error(c, isstd ? "MATLAB:std:invalidWgts" : "MATLAB:var:invalidWgts",
                                 "W must be a vector of nonnegative weights, or a scalar 0 or 1.");
            }
        } else if (a->n > 1) {
            w = a;
        }
    }
    if (parse_dim_flags(c, fn, nin, in, (nin >= 2 && in[1]->cls != MRT_CHAR) ? 2 : 1, &o, 1 | 2)) {
        return MRT_ERR;
    }
    if (o.dim < 0 && !o.all && is_e00(x)) {
        return mrt__ret(out, mrt_scalar(c, NAN));
    }
    geo_default(x, &o, 1, 0, &g);
    if (w) {
        if (!mrt_is_vector(w) || w->n != g.len) {
            return mrt_error(c, isstd ? "MATLAB:std:invalidSizeWgts" : "MATLAB:var:invalidSizeWgts",
                             "The length of W must be compatible with X.");
        }
        for (k = 0; k < w->n; k++) {
            if (!(mrt__getd(w, k) >= 0)) {
                return mrt_error(c, isstd ? "MATLAB:std:invalidWgts" : "MATLAB:var:invalidWgts",
                                 "W must be a vector of nonnegative weights, or a scalar 0 or 1.");
            }
        }
    }
    y = mrt_new(c, MRT_DOUBLE, 0, g.nd, g.od);
    if (!y) {
        return MRT_ERR;
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_z s = mrt_z_make(0.0, 0.0), mu;
            mrt_int n = 0;
            double ss = 0.0, r, den, wsum = 0.0;
            int first = 1;
            for (k = 0; k < g.len; k++) {
                mrt_int e = AT(&g, i, k, q);
                mrt_z v = zget(x, e);
                if (o.nan == 1 && (isnan(v.re) || isnan(v.im))) {
                    continue;
                }
                n++;
                if (w) {
                    double wk = mrt__getd(w, k);
                    wsum = first ? wk : wsum + wk;
                    v.re *= wk;
                    v.im *= wk;
                }
                if (first) {
                    s = v;
                    first = 0;
                } else {
                    s.re += v.re;
                    s.im += v.im;
                }
            }
            if (n == 0) {
                r = NAN;
            } else {
                double div = w ? wsum : (double)n;
                mu = mrt_z_make(s.re / div, s.im / div);
                first = 1;
                for (k = 0; k < g.len; k++) {
                    mrt_int e = AT(&g, i, k, q);
                    mrt_z v = zget(x, e);
                    double a2;
                    if (o.nan == 1 && (isnan(v.re) || isnan(v.im))) {
                        continue;
                    }
                    if (x->cplx) {
                        double dr = v.re - mu.re, di = v.im - mu.im, h = mrt_fd_hypot(dr, di);
                        a2 = (isnan(dr) || isnan(di)) ? NAN : h * h;
                    } else {
                        double d = v.re - mu.re;
                        a2 = d * d;
                    }
                    if (w) {
                        a2 *= mrt__getd(w, k);
                    }
                    ss = first ? a2 : ss + a2;
                    first = 0;
                }
                if (w) {
                    den = wsum;
                } else if (wflag == 1.0) {
                    den = (double)n;
                } else {
                    den = n > 1 ? (double)(n - 1) : 1.0;
                }
                r = ss / den;
            }
            mrt_re(y)[i + q * g.inner] = isstd ? sqrt(r) : r;
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_var(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return var_std(c, nout, out, nin, in, 0);
}

int mrt_bi_std(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return var_std(c, nout, out, nin, in, 1);
}

/* ---- max / min -------------------------------------------------------------------------- */
static mrt_cls minmax_cls(const mrt_val *x)
{
    return x->cls == MRT_LOGICAL ? MRT_LOGICAL : MRT_DOUBLE;
}

/* binary max(a, b) / min(a, b) with implicit expansion */
static int minmax2(mrt_ctx *c, mrt_val **out, const mrt_val *a, const mrt_val *b, int ismax, int incnan)
{
    int nd, cplx = a->cplx || b->cplx;
    mrt_int d[MRT_MAXND], k;
    mrt__iter it;
    mrt_val *y;
    mrt_cls cls = (a->cls == MRT_LOGICAL && b->cls == MRT_LOGICAL) ? MRT_LOGICAL : MRT_DOUBLE;
    if (mrt__expand_dims(c, a, b, &nd, d)) {
        return MRT_ERR;
    }
    y = mrt_new(c, cls, cplx, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, y->dim, a, b);
    for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
        mrt_z p = zget(a, it.ia), r = zget(b, it.ib), v;
        int pn = isnan(p.re) || isnan(p.im), rn = isnan(r.re) || isnan(r.im);
        if (pn || rn) {
            if (incnan) {
                v = pn ? p : r;
            } else {
                v = pn ? r : p;
            }
        } else {
            int s = zcmp(p, r, cplx);
            v = (ismax ? s >= 0 : s <= 0) ? p : r;
        }
        put(y, k, v);
    }
    return mrt__ret(out, finish(c, y));
}

static int minmax_red(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int ismax, int at);

/* max(x) / min(x) of a real double vector: the scalar without the
   general reduction (NaN skipped unless all are NaN; the first of equal
   values, as minmax_red); 1 when not such a call */
static int minmax_vec(mrt_ctx *c, int nout, mrt_val **out, const mrt_val *x, int ismax)
{
    const double *p;
    mrt_int k, best = -1, firstnan = -1;
    double bv = NAN;
    if (x->cls != MRT_DOUBLE || x->cplx || x->nd != 2 || x->n < 1 || (x->dim[0] != 1 && x->dim[1] != 1)) {
        return 1;
    }
    p = (const double *)x->data;
    for (k = 0; k < x->n; k++) {
        double v = p[k];
        if (isnan(v)) {
            if (firstnan < 0) {
                firstnan = k;
            }
        } else if (best < 0 || (ismax ? v > bv : v < bv)) {
            best = k;
            bv = v;
        }
    }
    if (best < 0) {
        best = firstnan;
        bv = p[firstnan];
    }
    out[0] = mrt_scalar(c, bv);
    if (!out[0]) {
        return MRT_ERR;
    }
    if (nout > 1) {
        out[1] = mrt_scalar(c, (double)(best + 1));
        if (!out[1]) {
            mrt_free(out[0]);
            out[0] = NULL;
            return MRT_ERR;
        }
    }
    return 0;
}

static int minmax(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int ismax)
{
    const mrt_val *x;
    ropt o;
    const char *fn = ismax ? "max" : "min";
    MRT_ARGS(1, 4, 2);
    x = in[0];
    if (nin == 1) {
        int r = minmax_vec(c, nout, out, x, ismax);
        if (r != 1) {
            return r;
        }
    }
    if (!num_like(x)) {
        return undefined_for(c, fn, x);
    }
    /* max(a, b) is always the two-input form (max(2, []) is 0x0, max('ab', 'ba') compares the
     * codes); max(x, [], dim/flags) with three or more inputs reduces */
    if (nin == 2 || (nin >= 3 && !(in[1]->cls == MRT_DOUBLE && is_e00(in[1])))) {
        /* max(a, b, nanflag) */
        if (nout > 1) {
            return mrt_error(c, ismax ? "MATLAB:max:TwoInTwoOutCaseNotSupported" : "MATLAB:min:TwoInTwoOutCaseNotSupported",
                             "%s with two matrices to compare and two output arguments is not supported.",
                             ismax ? "MAX" : "MIN");
        }
        if (!num_like(in[1])) {
            return undefined_for(c, fn, in[1]);
        }
        o.nan = -1;
        o.all = 0;
        o.type = 0;
        o.reverse = 0;
        if (parse_flags(c, fn, nin, in, 2, &o, 2)) {
            return MRT_ERR;
        }
        return minmax2(c, out, x, in[1], ismax, o.nan == 0);
    }
    return minmax_red(c, nout, out, nin, in, ismax, nin >= 2 ? 2 : 1);
}

/* the reducing form; dim and flags start at in[at] */
static int minmax_red(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int ismax, int at)
{
    const mrt_val *x = in[0];
    ropt o;
    rgeo g;
    mrt_val *y, *ix = NULL;
    mrt_int i, k, q;
    const char *fn = ismax ? "max" : "min";
    if (parse_dim_flags(c, fn, nin, in, at, &o, 1 | 2)) {
        return MRT_ERR;
    }
    if (o.all) {
        rgeo t;
        geo(x, 0, 1, 1, &t);
        g = t;
        if (x->n == 0) {
            g.od[0] = x->dim[0] == 1 && x->nd == 2 ? 1 : 0;
            g.od[1] = is_e00(x) ? 0 : (x->dim[0] == 1 && x->nd == 2 ? 0 : 1);
        }
    } else {
        geo(x, o.dim >= 0 ? o.dim : default_dim(x), 0, 1, &g);
    }
    y = mrt_new(c, minmax_cls(x), x->cplx, g.nd, g.od);
    if (nout > 1) {
        ix = mrt_new(c, MRT_DOUBLE, 0, g.nd, g.od);
    }
    if (!y || (nout > 1 && !ix)) {
        mrt_free(y);
        mrt_free(ix);
        return MRT_ERR;
    }
    if (g.len > 0) {
        for (q = 0; q < g.outer; q++) {
            for (i = 0; i < g.inner; i++) {
                mrt_int best = -1, firstnan = -1;
                mrt_z bv = mrt_z_make(NAN, 0.0);
                for (k = 0; k < g.len; k++) {
                    mrt_z v = zget(x, AT(&g, i, k, q));
                    if (isnan(v.re) || isnan(v.im)) {
                        if (firstnan < 0) {
                            firstnan = k;
                        }
                        continue;
                    }
                    if (best < 0) {
                        best = k;
                        bv = v;
                    } else {
                        int s = zcmp(v, bv, x->cplx);
                        if (ismax ? s > 0 : s < 0) {
                            best = k;
                            bv = v;
                        }
                    }
                }
                if (firstnan >= 0 && (best < 0 || o.nan == 0)) {
                    best = firstnan;
                    bv = zget(x, AT(&g, i, firstnan, q));
                }
                put(y, i + q * g.inner, bv);
                if (ix) {
                    mrt_re(ix)[i + q * g.inner] = (double)(best + 1);
                }
            }
        }
    }
    out[0] = finish(c, y);
    if (!out[0]) {
        mrt_free(ix);
        return MRT_ERR;
    }
    if (nout > 1) {
        out[1] = ix;
    }
    return 0;
}

int mrt_bi_max(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return minmax(c, nout, out, nin, in, 1);
}

int mrt_bi_min(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return minmax(c, nout, out, nin, in, 0);
}

int mrt_bi_bounds(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 3, 2);
    if (!num_like(in[0])) {
        return undefined_for(c, "bounds", in[0]);
    }
    if (minmax_red(c, 1, &out[0], nin, in, 0, 1)) {
        return MRT_ERR;
    }
    if (nout > 1 && minmax_red(c, 1, &out[1], nin, in, 1, 1)) {
        mrt_free(out[0]);
        out[0] = NULL;
        return MRT_ERR;
    }
    return 0;
}

/* ---- any / all -------------------------------------------------------------------------- */
static int anyall(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int isall)
{
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *y;
    mrt_int i, k, q;
    MRT_ARGS(1, 2, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, isall ? "all" : "any", x);
    }
    if (parse_dim_flags(c, isall ? "all" : "any", nin, in, 1, &o, 1)) {
        return MRT_ERR;
    }
    geo_default(x, &o, 1, 0, &g);
    y = mrt_new(c, MRT_LOGICAL, 0, g.nd, g.od);
    if (!y) {
        return MRT_ERR;
    }
    if (x->cls == MRT_LOGICAL || (x->cls == MRT_DOUBLE && !x->cplx)) {
        /* logical and real double: the loop below on the flat data (any
           skips NaN, all counts it as nonzero) */
        int lg = x->cls == MRT_LOGICAL;
        const mrt_bool *pl = lg ? mrt_lg(x) : NULL;
        const double *pd = lg ? NULL : (const double *)x->data;
        for (q = 0; q < g.outer; q++) {
            for (i = 0; i < g.inner; i++) {
                int r = isall;
                for (k = 0; k < g.len; k++) {
                    mrt_int e = AT(&g, i, k, q);
                    int nz = lg ? pl[e] != 0 : (pd[e] != 0.0 && (isall || !isnan(pd[e])));
                    if (isall ? !nz : nz) {
                        r = !isall;
                        break;
                    }
                }
                mrt_lg(y)[i + q * g.inner] = (mrt_bool)r;
            }
        }
        return mrt__ret(out, y);
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            int r = isall;
            for (k = 0; k < g.len; k++) {
                mrt_int e = AT(&g, i, k, q);
                double re = mrt__getd(x, e), im = mrt__geti(x, e);
                int nz;
                if (!isall && (isnan(re) || isnan(im))) {
                    continue;   /* any ignores NaN, and a complex value with a NaN part */
                }
                nz = re != 0.0 || im != 0.0;
                if (isall && !nz) {
                    r = 0;
                    break;
                }
                if (!isall && nz) {
                    r = 1;
                    break;
                }
            }
            mrt_lg(y)[i + q * g.inner] = (mrt_bool)r;
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_any(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return anyall(c, nout, out, nin, in, 0);
}

int mrt_bi_all(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return anyall(c, nout, out, nin, in, 1);
}

/* ---- cumulative forms ------------------------------------------------------------------- */
enum { C_SUM, C_PROD, C_MAX, C_MIN };

static int cumulative(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int op)
{
    static const char *const names[] = { "cumsum", "cumprod", "cummax", "cummin" };
    const mrt_val *x;
    ropt o;
    rgeo g;
    mrt_val *y, *ix = NULL;
    mrt_int i, q;
    int mm = op == C_MAX || op == C_MIN;
    MRT_ARGS(1, 4, mm ? 2 : 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, names[op], x);
    }
    if (x->cls == MRT_CHAR && (op == C_SUM || op == C_PROD)) {
        return mrt_error(c, op == C_SUM ? "MATLAB:cumsum:wrongInput" : "MATLAB:cumprod:wrongInput",
                         "Invalid data type. First input argument must be numeric or logical.");
    }
    if (parse_dim_flags(c, names[op], nin, in, 1, &o, 2 | 4 | 8)) {
        return MRT_ERR;
    }
    geo(x, o.dim >= 0 ? o.dim : default_dim(x), 0, 0, &g);
    y = mrt_new(c, (mm && x->cls == MRT_LOGICAL) ? MRT_LOGICAL : MRT_DOUBLE, x->cplx, x->nd, x->dim);
    if (mm && nout > 1) {
        ix = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    }
    if (!y || (mm && nout > 1 && !ix)) {
        mrt_free(y);
        mrt_free(ix);
        return MRT_ERR;
    }
    if (!mm && x->cls == MRT_DOUBLE && !x->cplx && o.nan != 1) {
        /* real double cumsum / cumprod: the loop below on the flat data */
        const double *p = (const double *)x->data;
        double *r = (double *)y->data;
        for (q = 0; q < g.outer; q++) {
            for (i = 0; i < g.inner; i++) {
                mrt_int j;
                double s = 0.0;
                for (j = 0; j < g.len; j++) {
                    mrt_int e = AT(&g, i, o.reverse ? g.len - 1 - j : j, q);
                    s = j == 0 ? p[e] : (op == C_SUM ? s + p[e] : s * p[e]);
                    r[e] = s;
                }
            }
        }
        return mrt__ret(out, y);
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            mrt_z s = mrt_z_make(op == C_PROD ? 1.0 : 0.0, 0.0);
            mrt_int best = -1, j;
            int first = 1, nanseen = 0;
            for (j = 0; j < g.len; j++) {
                mrt_int kk = o.reverse ? g.len - 1 - j : j, e = AT(&g, i, kk, q);
                mrt_z v = zget(x, e);
                int isn = isnan(v.re) || isnan(v.im);
                if (!mm) {
                    if (o.nan == 1 && isn) {
                        /* omitnan: the running value carries on */
                    } else if (first) {
                        s = v;
                        first = 0;
                    } else if (op == C_SUM) {
                        s.re += v.re;
                        s.im += v.im;
                    } else if (!x->cplx) {
                        s.re *= v.re;
                    } else {
                        s = pmul(s, v);
                    }
                    put(y, e, s);
                    continue;
                }
                if (isn) {
                    if (o.nan == 0 && !nanseen) {
                        nanseen = 1;
                        s = v;
                        best = kk;
                    } else if (best < 0) {
                        s = v;
                        best = kk;
                        first = 1;
                    }
                } else if (!nanseen) {
                    if (first) {
                        s = v;
                        best = kk;
                        first = 0;
                    } else {
                        int cmp = zcmp(v, s, x->cplx);
                        if (op == C_MAX ? cmp > 0 : cmp < 0) {
                            s = v;
                            best = kk;
                        }
                    }
                }
                put(y, e, s);
                if (ix) {
                    mrt_re(ix)[e] = (double)(best + 1);
                }
            }
        }
    }
    out[0] = finish(c, y);
    if (!out[0]) {
        mrt_free(ix);
        return MRT_ERR;
    }
    if (ix) {
        out[1] = ix;
    }
    return 0;
}

int mrt_bi_cumsum(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return cumulative(c, nout, out, nin, in, C_SUM);
}

int mrt_bi_cumprod(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return cumulative(c, nout, out, nin, in, C_PROD);
}

int mrt_bi_cummax(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return cumulative(c, nout, out, nin, in, C_MAX);
}

int mrt_bi_cummin(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return cumulative(c, nout, out, nin, in, C_MIN);
}

/* ---- diff ---------------------------------------------------------------------------------- */
/* first difference along dim (x as double / complex) */
static mrt_val *diff1(mrt_ctx *c, const mrt_val *x, int dim)
{
    rgeo g;
    mrt_int d[MRT_MAXND], i, k, q;
    int nd = x->nd > dim + 1 ? x->nd : dim + 1, j;
    mrt_val *y;
    geo(x, dim, 0, 0, &g);
    for (j = 0; j < nd; j++) {
        d[j] = j < x->nd ? x->dim[j] : 1;
    }
    d[dim] = g.len > 0 ? g.len - 1 : 0;
    y = mrt__new_nz(c, MRT_DOUBLE, x->cplx, nd, d);   /* (every element is written) */
    if (!y) {
        return NULL;
    }
    /* keep trailing zero sizes (diff(x,1,3) of a matrix is m-by-n-by-0) */
    if (d[dim] == 0 && dim >= y->nd) {
        y->nd = dim + 1;
        y->dim[dim] = 0;
    }
    if (x->cls == MRT_DOUBLE && !x->cplx) {
        const double *p = (const double *)x->data;
        double *r = (double *)y->data;
        if (g.inner == 1 && g.outer == 1) {
            for (k = 0; k + 1 < g.len; k++) {
                r[k] = p[k + 1] - p[k];
            }
            return y;
        }
        for (q = 0; q < g.outer; q++) {
            for (k = 0; k + 1 < g.len; k++) {
                const double *pa = p + AT(&g, 0, k, q), *pb = p + AT(&g, 0, k + 1, q);
                double *rt = r + k * g.inner + q * g.inner * (g.len - 1);
                for (i = 0; i < g.inner; i++) {
                    rt[i] = pb[i] - pa[i];
                }
            }
        }
        return y;
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            for (k = 0; k + 1 < g.len; k++) {
                mrt_z a = zget(x, AT(&g, i, k, q)), b = zget(x, AT(&g, i, k + 1, q));
                mrt_int t = i + k * g.inner + q * g.inner * (g.len - 1);
                if (y->cplx) {
                    mrt_cx(y)[2 * t] = b.re - a.re;
                    mrt_cx(y)[2 * t + 1] = b.im - a.im;
                } else {
                    mrt_re(y)[t] = b.re - a.re;
                }
            }
        }
    }
    return y;
}

int mrt_bi_diff(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    double n = 1;
    int dim = -1;
    MRT_ARGS(1, 3, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, "diff", x);
    }
    if (nin >= 2 && in[1]->n > 0) {
        if (!mrt__is_intscalar(in[1]) || (n = mrt__getd(in[1], 0)) < 0) {
            return mrt_error(c, "MATLAB:diff:differenceOrderMustBePositiveInteger",
                             "Difference order N must be a positive integer scalar.");
        }
    }
    if (nin == 3) {
        double d;
        if (!mrt__is_intscalar(in[2]) || (d = mrt__getd(in[2], 0)) < 1) {
            return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                             "Dimension argument must be a positive integer scalar within indexing range.");
        }
        dim = d > MRT_MAXND ? MRT_MAXND - 1 : (int)d - 1;
    }
    y = mrt_ref((mrt_val *)x);
    if (y->cls != MRT_DOUBLE) {
        mrt_val *t = NULL;
        if (mrt__convert(c, y, MRT_DOUBLE, 0, &t)) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_free(y);
        y = t;
    }
    while (n > 0) {
        mrt_val *t;
        int dd = dim;
        if (dd < 0) {
            int k;
            for (k = 0; k < y->nd && y->dim[k] == 1; k++) {
            }
            if (k == y->nd) {
                mrt_free(y);
                return mrt__ret(out, mrt_new2(c, MRT_DOUBLE, 0, 0, 0));
            }
            dd = k;
            if (y->dim[dd] == 0) {
                break;
            }
        }
        t = diff1(c, y, dd);
        mrt_free(y);
        if (!t) {
            return MRT_ERR;
        }
        y = t;
        n -= 1;
        if (dim >= 0 && (dd < y->nd ? y->dim[dd] : 1) == 0) {
            break;
        }
    }
    return mrt__ret(out, finish(c, y));
}

/* ---- trapz / cumtrapz ----------------------------------------------------------------------- */
/* (y), (x, y), (y, dim), (x, y, dim); a scalar x is the spacing */
static int trapz_args(mrt_ctx *c, int nin, mrt_val *const *in, const mrt_val **x, const mrt_val **y, int *dim)
{
    *x = NULL;
    *dim = -1;
    if (nin == 1) {
        *y = in[0];
    } else if (nin == 2) {
        if (in[1]->n == 1 && in[1]->cls != MRT_CHAR) {
            /* trapz(y, dim): a scalar second argument is the dimension (trapz([], 2) is 0x1) */
            double d;
            *y = in[0];
            if (!mrt__is_intscalar(in[1]) || (d = mrt__getd(in[1], 0)) < 1) {
                return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                                 "Dimension argument must be a positive integer scalar within indexing range.");
            }
            *dim = (int)d - 1;
        } else {
            *x = in[0];
            *y = in[1];
        }
    } else {
        double d;
        *x = in[0];
        *y = in[1];
        if (!mrt__is_intscalar(in[2]) || (d = mrt__getd(in[2], 0)) < 1) {
            return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                             "Dimension argument must be a positive integer scalar within indexing range.");
        }
        *dim = (int)d - 1;
    }
    if (!num_like(*y) || (*x && !num_like(*x))) {
        return undefined_for(c, "trapz", !num_like(*y) ? *y : *x);
    }
    if (*dim < 0) {
        *dim = is_e00(*y) ? -2 : default_dim(*y);
    }
    if (*x && (*x)->n != 1 && *dim >= 0) {
        mrt_int len = *dim < (*y)->nd ? (*y)->dim[*dim] : 1;
        if ((*x)->n != len) {
            return mrt_error(c, "MATLAB:trapz:LengthXMismatchY", "length(x) must equal length of the first non-singleton dimension of y.");
        }
    }
    return 0;
}

static int trapz_core(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int cum)
{
    const mrt_val *x, *Y;
    int dim;
    rgeo g;
    mrt_val *r;
    mrt_int i, k, q;
    MRT_ARGS(1, 3, 1);
    if (trapz_args(c, nin, in, &x, &Y, &dim)) {
        return MRT_ERR;
    }
    if (dim == -2) {
        /* 0x0 with the default dimension: trapz gives 0, cumtrapz gives 0x0 */
        return mrt__ret(out, cum ? mrt_new2(c, MRT_DOUBLE, 0, 0, 0) : mrt_scalar(c, 0.0));
    }
    geo(Y, dim, 0, 0, &g);
    r = cum ? mrt_new(c, MRT_DOUBLE, Y->cplx, Y->nd, Y->dim) : mrt_new(c, MRT_DOUBLE, Y->cplx, g.nd, g.od);
    if (!r) {
        return MRT_ERR;
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            /* as trapz.m and cumtrapz.m form them: with unit or scalar spacing h,
             * h * sum(y(1:m-1)+y(2:m)) / 2 and h * cumsum(...) / 2 (h times a complex
             * sum is MATLAB's element-wise product, mrt__zmul); with a spacing vector,
             * diff(x).' * (...) / 2 (a real row times a complex matrix, part by part)
             * and cumsum(diff(x)/2 .* (...)) */
            mrt_z s = mrt_z_make(0.0, 0.0);
            int first = 1;
            int unit = !x || x->n == 1;
            int zg = Y->cplx && g.inner * g.outer > 1;
            double h1 = !x ? 1.0 : (x->n == 1 ? mrt__getd(x, 0) : 0.0);
            if (cum && g.len > 0) {
                put(r, AT(&g, i, 0, q), mrt_z_make(0.0, 0.0));
            }
            for (k = 0; k + 1 < g.len; k++) {
                mrt_z a = zget(Y, AT(&g, i, k, q)), b = zget(Y, AT(&g, i, k + 1, q));
                mrt_z t = mrt_z_make(a.re + b.re, a.im + b.im), v;
                if (unit) {
                    v = t;
                } else if (cum) {
                    double dt = (mrt__getd(x, k + 1) - mrt__getd(x, k)) / 2.0;
                    v = Y->cplx ? mrt__zmul(mrt_z_make(dt, 0.0), t) : mrt_z_make(dt * t.re, 0.0);
                } else {
                    /* diff(x).' * (...): a real row times a complex matrix.
                       With one result MATLAB forms it part by part (temel2
                       trapz_x: NaN + Inf i); with several results it is
                       zgemm on (h + 0i), so an Inf or NaN in one part
                       reaches both (temel3 trapz_x: NaN + NaN i) */
                    double h = mrt__getd(x, k + 1) - mrt__getd(x, k);
                    v = zg ? mrt_z_make(h * t.re - 0.0 * t.im, h * t.im + 0.0 * t.re) : mrt_z_make(h * t.re, h * t.im);
                }
                if (first) {
                    s = v;
                    first = 0;
                } else {
                    s.re += v.re;
                    s.im += v.im;
                }
                if (cum) {
                    mrt_z w = s;
                    if (unit) {
                        w = Y->cplx ? mrt__zmul(mrt_z_make(h1, 0.0), s) : mrt_z_make(h1 * s.re, 0.0);
                        w = mrt_z_div(w, mrt_z_make(2.0, 0.0));
                    }
                    put(r, AT(&g, i, k + 1, q), w);
                }
            }
            if (!cum) {
                mrt_z w = s;
                if (unit) {
                    w = Y->cplx ? mrt__zmul(mrt_z_make(h1, 0.0), s) : mrt_z_make(h1 * s.re, 0.0);
                }
                put(r, i + q * g.inner, mrt_z_div(w, mrt_z_make(2.0, 0.0)));
            }
        }
    }
    return mrt__ret(out, finish(c, r));
}

int mrt_bi_trapz(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return trapz_core(c, nout, out, nin, in, 0);
}

int mrt_bi_cumtrapz(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return trapz_core(c, nout, out, nin, in, 1);
}

/* ---- maxk / mink ------------------------------------------------------------------------------ */
typedef struct {
    const mrt_val *x;
    mrt_int base, step;
    int ismax;
} kctx;

static int kbefore(const kctx *t, mrt_int a, mrt_int b)
{
    mrt_z p = zget(t->x, t->base + a * t->step), r = zget(t->x, t->base + b * t->step);
    int pn = isnan(p.re) || isnan(p.im), rn = isnan(r.re) || isnan(r.im), s;
    if (pn || rn) {
        if (pn && rn) {
            return a < b;
        }
        return rn;   /* maxk and mink both place NaN after every other value */
    }
    s = mrt__zcmp(p, r, t->x->cplx, t->ismax);   /* maxk orders like sort 'descend' */
    if (s == 0) {
        return a < b;
    }
    return t->ismax ? s > 0 : s < 0;
}

static int maxk_mink(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int ismax)
{
    const mrt_val *x;
    double kd;
    mrt_int kk, i, k, q, j, *idx;
    int dim;
    rgeo g;
    mrt_val *y, *ix = NULL;
    MRT_ARGS(2, 3, 2);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, ismax ? "maxk" : "mink", x);
    }
    if (!mrt__is_intscalar(in[1]) || (kd = mrt__getd(in[1], 0)) < 0) {
        return mrt_error(c, ismax ? "MATLAB:maxk:InvalidK" : "MATLAB:mink:InvalidK", "K must be a non-negative integer scalar.");
    }
    if (nin == 3) {
        double d;
        if (!mrt__is_intscalar(in[2]) || (d = mrt__getd(in[2], 0)) < 1) {
            return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                             "Dimension argument must be a positive integer scalar within indexing range.");
        }
        dim = (int)d - 1;
    } else {
        dim = default_dim(x);
    }
    geo(x, dim, 0, 0, &g);
    kk = (mrt_int)kd < g.len ? (mrt_int)kd : g.len;
    {
        mrt_int d[MRT_MAXND];
        int t;
        for (t = 0; t < MRT_MAXND; t++) {
            d[t] = t < x->nd ? x->dim[t] : 1;
        }
        if (dim < MRT_MAXND) {
            d[dim] = kk;
        }
        y = mrt_new(c, x->cls == MRT_LOGICAL ? MRT_LOGICAL : MRT_DOUBLE, x->cplx, g.nd, d);
        if (nout > 1) {
            ix = mrt_new(c, MRT_DOUBLE, 0, g.nd, d);
        }
    }
    idx = (mrt_int *)malloc((size_t)(g.len > 0 ? g.len : 1) * sizeof(mrt_int));
    if (!y || (nout > 1 && !ix) || !idx) {
        mrt_free(y);
        mrt_free(ix);
        free(idx);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (q = 0; q < g.outer; q++) {
        for (i = 0; i < g.inner; i++) {
            kctx t;
            t.x = x;
            t.base = i + q * g.inner * g.len;
            t.step = g.inner;
            t.ismax = ismax;
            for (k = 0; k < g.len; k++) {
                idx[k] = k;
            }
            /* insertion sort (stable) of the first kk positions */
            for (k = 1; k < g.len; k++) {
                mrt_int v = idx[k];
                for (j = k; j > 0 && kbefore(&t, v, idx[j - 1]); j--) {
                    idx[j] = idx[j - 1];
                }
                idx[j] = v;
            }
            for (k = 0; k < kk; k++) {
                mrt_int dst = i + k * g.inner + q * g.inner * kk;
                put(y, dst, zget(x, t.base + idx[k] * t.step));
                if (ix) {
                    mrt_re(ix)[dst] = (double)(idx[k] + 1);
                }
            }
        }
    }
    free(idx);
    out[0] = finish(c, y);
    if (!out[0]) {
        mrt_free(ix);
        return MRT_ERR;
    }
    if (ix) {
        out[1] = ix;
    }
    return 0;
}

int mrt_bi_maxk(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return maxk_mink(c, nout, out, nin, in, 1);
}

int mrt_bi_mink(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return maxk_mink(c, nout, out, nin, in, 0);
}

/* ---- nonzeros ------------------------------------------------------------------------------------ */
int mrt_bi_nonzeros(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_int k, m = 0;
    mrt_val *y;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (!num_like(x)) {
        return undefined_for(c, "nonzeros", x);
    }
    for (k = 0; k < x->n; k++) {
        m += mrt__getd(x, k) != 0.0 || mrt__geti(x, k) != 0.0;
    }
    y = mrt_new2(c, x->cls, x->cplx, m, 1);
    if (!y) {
        return MRT_ERR;
    }
    for (m = 0, k = 0; k < x->n; k++) {
        if (mrt__getd(x, k) != 0.0 || mrt__geti(x, k) != 0.0) {
            mrt__elcpy(y, m++, x, k, 1);
        }
    }
    return mrt__ret(out, finish(c, y));
}
