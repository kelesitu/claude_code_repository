/*
 * mrt_create.c - array creation: zeros, ones, NaN, Inf, true, false, eye,
 * pi, eps, realmax, realmin, linspace, logspace, colon.
 *
 * Rules measured in MATLAB R2019b (ref_temel 'olustur' cases):
 *   - size arguments: () scalar, (n) n-by-n, (m,n,...), ([m n ...]);
 *     negative sizes count as 0; non-integers -> MATLAB:NonIntegerInput.
 *   - 'like', p: class and complexity of p. NaN/Inf need a floating p
 *     (MATLAB:NaN:invalidInputClass), true/false a logical p
 *     (MATLAB:True:invalidInputClass).
 *   - linspace(a, b, n) = (a*(n-1-k) + b*k)/(n-1) with exact end points.
 *   - colon: the published colonop algorithm (both ends computed from
 *     their own end point, the middle element as their mean).
 */
#include "mrt_internal.h"

#include <float.h>
#include <string.h>

#define CLS_BIT(k) (1u << (unsigned)(k))
#define FLOAT_BITS (CLS_BIT(MRT_DOUBLE) | CLS_BIT(MRT_SINGLE))
#define INT_BITS (CLS_BIT(MRT_INT8) | CLS_BIT(MRT_UINT8) | CLS_BIT(MRT_INT16) | CLS_BIT(MRT_UINT16) | \
                  CLS_BIT(MRT_INT32) | CLS_BIT(MRT_UINT32) | CLS_BIT(MRT_INT64) | CLS_BIT(MRT_UINT64))
#define NUM_BITS (FLOAT_BITS | INT_BITS)

/* class named by a char row (numeric classes and logical), -1 if none */
static int named_cls(const mrt_val *t)
{
    static const mrt_cls list[] = {
        MRT_DOUBLE, MRT_LOGICAL, MRT_SINGLE, MRT_INT8, MRT_UINT8, MRT_INT16, MRT_UINT16,
        MRT_INT32, MRT_UINT32, MRT_INT64, MRT_UINT64
    };
    size_t k;
    for (k = 0; k < sizeof list / sizeof list[0]; k++) {
        if (mrt__streq(t, mrt__cls_name(list[k]))) {
            return (int)list[k];
        }
    }
    return -1;
}

int mrt__size_value(mrt_ctx *c, double x, mrt_int *d)
{
    if (x != floor(x) || isnan(x)) {
        return mrt_error(c, "MATLAB:NonIntegerInput", "Size inputs must be integers.");
    }
    if (x < 0) {
        x = 0;
    }
    if (x > 281474976710655.0) {
        return mrt_error(c, "MATLAB:pmaxsize", "Maximum variable size allowed by the program is exceeded.");
    }
    *d = (mrt_int)x;
    return 0;
}

int mrt__size_args(mrt_ctx *c, int nin, mrt_val *const *in, mrt_cls defcls, unsigned like_ok,
                   const char *badlike_id, const char *badlike_msg, int *nd, mrt_int *dim,
                   mrt_cls *cls, int *cplx)
{
    int k, ns = nin;
    *cls = defcls;
    *cplx = 0;
    /* trailing class name or 'like', p */
    if (nin >= 2 && in[nin - 2]->cls == MRT_CHAR && mrt_is_string(in[nin - 2], "like")) {
        const mrt_val *p = in[nin - 1];
        if (!(like_ok & CLS_BIT(p->cls))) {
            return mrt_error(c, badlike_id, "%s", badlike_msg);
        }
        *cls = p->cls;
        *cplx = p->cplx;
        ns = nin - 2;
    } else if (nin >= 1 && in[nin - 1]->cls == MRT_CHAR) {
        const mrt_val *t = in[nin - 1];
        int nc = named_cls(t);
        if (nc >= 0 && (like_ok & CLS_BIT(nc))) {
            *cls = (mrt_cls)nc;
        } else if (mrt_is_string(t, "like")) {
            return mrt_error(c, "MATLAB:zeros:likeNotFollowedByInput",
                             "Specify an array after the 'like' argument.");
        } else {
            return mrt_error(c, "MATLAB:zeros:invalidInputClass",
                             "Trailing string input must be a valid numeric class name.");
        }
        ns = nin - 1;
    }
    for (k = 0; k < ns; k++) {
        const mrt_val *a = in[k];
        if (!MRT_IS_NUM(a->cls) && a->cls != MRT_LOGICAL && a->cls != MRT_CHAR) {
            return mrt_error(c, "MATLAB:dimensionMustBeRealInteger",
                             "Size inputs must be numeric.");
        }
        if (a->cplx) {
            return mrt_error(c, "MATLAB:dimensionMustBeRealInteger",
                             "Size inputs must be real.");
        }
    }
    if (ns == 0) {
        *nd = 2;
        dim[0] = dim[1] = 1;
        return 0;
    }
    if (ns == 1) {
        const mrt_val *a = in[0];
        if (a->n == 1) {
            if (mrt__size_value(c, mrt__getd(a, 0), &dim[0])) {
                return MRT_ERR;
            }
            dim[1] = dim[0];
            *nd = 2;
            return 0;
        }
        if (a->n < 2 || !mrt_is_vector(a)) {
            return mrt_error(c, "MATLAB:checkDimCommon:nonRowVector",
                             "Size vector must be a row vector with real elements.");
        }
        if (a->n > MRT_MAXND) {
            return mrt_error(c, "mrt:maxdims", "More than %d dimensions are not supported.", MRT_MAXND);
        }
        for (k = 0; k < a->n; k++) {
            if (mrt__size_value(c, mrt__getd(a, k), &dim[k])) {
                return MRT_ERR;
            }
        }
        *nd = (int)a->n;
        return 0;
    }
    if (ns > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "More than %d dimensions are not supported.", MRT_MAXND);
    }
    for (k = 0; k < ns; k++) {
        if (in[k]->n != 1) {
            return mrt_error(c, "MATLAB:checkDimCommon:nonScalarSizeInput",
                             "Size inputs must be scalar.");
        }
        if (mrt__size_value(c, mrt__getd(in[k], 0), &dim[k])) {
            return MRT_ERR;
        }
    }
    *nd = ns;
    return 0;
}

/* constant-filled array */
static int filled(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, double val,
                  double sval, mrt_cls defcls, unsigned like_ok, const char *bad_id, const char *bad_msg)
{
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k;
    mrt_cls cls;
    mrt_val *y;
    if (nout > 1) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    if (mrt__size_args(c, nin, in, defcls, like_ok, bad_id, bad_msg, &nd, dim, &cls, &cplx)) {
        return MRT_ERR;
    }
    y = mrt_new(c, cls, cplx, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    if (cls == MRT_SINGLE) {
        val = sval;
    }
    if (MRT_IS_XNUM(cls)) {
        for (k = 0; k < y->n; k++) {
            mrt__setd(y, k, val, 0.0);
        }
    } else if (val != 0.0 || signbit(val)) {
        for (k = 0; k < y->n; k++) {
            if (cls == MRT_LOGICAL) {
                mrt_lg(y)[k] = (mrt_bool)(val != 0.0);
            } else if (cplx) {
                mrt_cx(y)[2 * k] = val;
            } else {
                mrt_re(y)[k] = val;
            }
        }
    }
    return mrt__ret(out, y);
}

static const char NUMLIKE_ID[] = "MATLAB:zeros:invalidInputClass";
static const char NUMLIKE_MSG[] = "Input following 'like' is not a numeric array.";

int mrt_bi_zeros(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, 0.0, 0.0, MRT_DOUBLE, NUM_BITS | CLS_BIT(MRT_LOGICAL),
                  NUMLIKE_ID, NUMLIKE_MSG);
}

int mrt_bi_ones(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, 1.0, 1.0, MRT_DOUBLE, NUM_BITS | CLS_BIT(MRT_LOGICAL),
                  "MATLAB:ones:invalidInputClass", NUMLIKE_MSG);
}

int mrt_bi_NaN(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, NAN, NAN, MRT_DOUBLE, FLOAT_BITS, "MATLAB:NaN:invalidInputClass",
                  "Input following 'like' is not a single or double array.");
}

int mrt_bi_Inf(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, INFINITY, INFINITY, MRT_DOUBLE, FLOAT_BITS,
                  "MATLAB:Inf:invalidInputClass", "Input following 'like' is not a single or double array.");
}

int mrt_bi_true(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, 1.0, 1.0, MRT_LOGICAL, CLS_BIT(MRT_LOGICAL), "MATLAB:True:invalidInputClass",
                  "Input following 'like' is not a logical array.");
}

int mrt_bi_false(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, 0.0, 0.0, MRT_LOGICAL, CLS_BIT(MRT_LOGICAL),
                  "MATLAB:False:invalidInputClass", "Input following 'like' is not a logical array.");
}

int mrt_bi_pi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, M_PI, M_PI, MRT_DOUBLE, FLOAT_BITS, "MATLAB:pi:invalidInputClass",
                  "Input following 'like' is not a single or double array.");
}

int mrt_bi_realmax(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, DBL_MAX, FLT_MAX, MRT_DOUBLE, FLOAT_BITS,
                  "MATLAB:realmax:invalidInputClass", "Input following 'like' is not a single or double array.");
}

int mrt_bi_realmin(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return filled(c, nout, out, nin, in, DBL_MIN, FLT_MIN, MRT_DOUBLE, FLOAT_BITS,
                  "MATLAB:realmin:invalidInputClass", "Input following 'like' is not a single or double array.");
}

int mrt_bi_eye(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nd, cplx;
    mrt_int dim[MRT_MAXND], k, m;
    mrt_cls cls;
    mrt_val *y;
    if (nout > 1) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    if (mrt__size_args(c, nin, in, MRT_DOUBLE, NUM_BITS | CLS_BIT(MRT_LOGICAL),
                       "MATLAB:eye:invalidInputClass", NUMLIKE_MSG, &nd, dim, &cls, &cplx)) {
        return MRT_ERR;
    }
    if (nd > 2) {
        return mrt_error(c, "MATLAB:eye:tooManyDims", "N-dimensional arrays are not supported.");
    }
    y = mrt_new(c, cls, cplx, 2, dim);
    if (!y) {
        return MRT_ERR;
    }
    m = dim[0] < dim[1] ? dim[0] : dim[1];
    for (k = 0; k < m; k++) {
        mrt_int i = k + k * dim[0];
        if (MRT_IS_XNUM(cls)) {
            mrt__setd(y, i, 1.0, 0.0);
        } else if (cls == MRT_LOGICAL) {
            mrt_lg(y)[i] = 1;
        } else if (cplx) {
            mrt_cx(y)[2 * i] = 1.0;
        } else {
            mrt_re(y)[i] = 1.0;
        }
    }
    return mrt__ret(out, y);
}

/* eps of one value: distance to the next larger double in magnitude */
static double eps_of(double x)
{
    int e;
    x = fabs(x);
    if (!isfinite(x)) {
        return NAN;
    }
    if (x < DBL_MIN) {
        return ldexp(1.0, -1074);
    }
    frexp(x, &e);                 /* x = f * 2^e, 0.5 <= f < 1 */
    return ldexp(1.0, e - 53);
}

/* eps(x) of a double scalar (typed generated code) */
double mrt_k_eps(double x)
{
    return eps_of(x);
}

int mrt_bi_eps(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    if (nin == 1 && in[0]->cls == MRT_DOUBLE) {
        const mrt_val *x = in[0];
        mrt_val *y;
        mrt_int k;
        if (nout > 1) {
            return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
        }
        y = mrt__like(c, x, MRT_DOUBLE, 0);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < x->n; k++) {
            mrt_re(y)[k] = eps_of(mrt__getd(x, k));
        }
        return mrt__ret(out, y);
    }
    if (nin == 1 && in[0]->cls == MRT_SINGLE) {
        const mrt_val *x = in[0];
        mrt_val *y;
        mrt_int k;
        y = mrt__like(c, x, MRT_SINGLE, 0);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < x->n; k++) {
            double a = fabs(mrt__getd(x, k));
            int e;
            double r;
            if (!isfinite(a)) {
                r = NAN;
            } else if (a < FLT_MIN) {
                r = ldexp(1.0, -149);
            } else {
                frexp(a, &e);
                r = ldexp(1.0, e - 24);
            }
            ((float *)y->data)[k] = (float)r;
        }
        return mrt__ret(out, y);
    }
    if (nin == 1 && in[0]->cls == MRT_CHAR && !mrt_is_string(in[0], "double") && !mrt_is_string(in[0], "single")) {
        return mrt_error(c, "MATLAB:eps:invalidClassName", "Class name must be 'double' or 'single'.");
    }
    return filled(c, nout, out, nin, in, DBL_EPSILON, FLT_EPSILON, MRT_DOUBLE, FLOAT_BITS,
                  "MATLAB:eps:invalidInputClass", "Input following 'like' is not a single or double array.");
}

/* ---- linspace / logspace ------------------------------------------------ */
static int scalar_arg(mrt_ctx *c, const mrt_val *v, const char *fname, mrt_z *z)
{
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Undefined function '%s' for input arguments of type '%s'.", fname,
                         mrt_class_name(v));
    }
    if (v->n != 1) {
        return mrt_error(c, "MATLAB:linspace:scalarInputs", "Inputs must be scalars.");
    }
    z->re = mrt__getd(v, 0);
    z->im = mrt__geti(v, 0);
    return 0;
}

static int npoints(mrt_ctx *c, int nin, mrt_val *const *in, double def, mrt_int *n)
{
    double x = def;
    if (nin >= 3) {
        if (in[2]->n != 1) {
            return mrt_error(c, "MATLAB:linspace:scalarInputs", "Inputs must be scalars.");
        }
        x = floor(mrt__getd(in[2], 0));
    }
    if (isnan(x)) {
        x = 0;
    }
    if (x < 1) {
        x = 0;
    }
    if (x > 281474976710655.0) {
        return mrt_error(c, "MATLAB:pmaxsize", "Maximum variable size allowed by the program is exceeded.");
    }
    *n = (mrt_int)x;
    return 0;
}

static double lin_pt(double a, double b, mrt_int k, mrt_int n1)
{
    /* MATLAB: d1 + (k*(d2-d1))/n1; a symmetric range (d1 == -d2) is
       computed as ((2k-n1)/n1)*d2 so that the points are symmetric */
    double v = a == -b ? ((double)(2 * k - n1) / (double)n1) * b : a + ((double)k * (b - a)) / (double)n1;
    if (!isfinite(v) && isfinite(a) && isfinite(b)) {
        v = a + (double)k * (b / (double)n1 - a / (double)n1);
    }
    return v;
}

static mrt_val *linspace_val(mrt_ctx *c, mrt_z a, mrt_z b, mrt_int n, int cplx)
{
    mrt_int k, n1 = n - 1;
    mrt_val *y = mrt_new2(c, MRT_DOUBLE, cplx, 1, n);
    if (!y || n == 0) {
        return y;
    }
    for (k = 0; k < n; k++) {
        double re, im = 0.0;
        if (n1 == 0) {
            re = b.re;
            im = b.im;
        } else if (k == 0) {
            re = a.re;
            im = a.im;
        } else if (k == n1) {
            re = b.re;
            im = b.im;
        } else {
            re = a.re == b.re ? a.re : lin_pt(a.re, b.re, k, n1);
            if (cplx) {
                im = a.im == b.im ? a.im : lin_pt(a.im, b.im, k, n1);
            }
        }
        if (cplx) {
            mrt_cx(y)[2 * k] = re;
            mrt_cx(y)[2 * k + 1] = im;
        } else {
            mrt_re(y)[k] = re;
        }
    }
    return y;
}

int mrt_bi_linspace(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z a, b;
    mrt_int n = 0;
    mrt_val *y;
    MRT_ARGS(2, 3, 1);
    if (scalar_arg(c, in[0], "linspace", &a) || scalar_arg(c, in[1], "linspace", &b) ||
        npoints(c, nin, in, 100.0, &n)) {
        return MRT_ERR;
    }
    y = linspace_val(c, a, b, n, in[0]->cplx || in[1]->cplx);
    if (!y || mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_logspace(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z a, b;
    mrt_int n = 0, k;
    mrt_val *y, *ten, *p, *args[2];
    int rc;
    MRT_ARGS(2, 3, 1);
    if (scalar_arg(c, in[0], "logspace", &a) || scalar_arg(c, in[1], "logspace", &b) ||
        npoints(c, nin, in, 50.0, &n)) {
        return MRT_ERR;
    }
    if (b.re == M_PI && b.im == 0.0) {
        b.re = mrt_fd_log10(M_PI);
    }
    y = linspace_val(c, a, b, n, in[0]->cplx || in[1]->cplx);
    ten = mrt_scalar(c, 10.0);
    if (!y || !ten) {
        mrt_free(y);
        mrt_free(ten);
        return MRT_ERR;
    }
    args[0] = ten;
    args[1] = y;
    rc = mrt_bi_power(c, 1, &p, 2, args);
    mrt_free(ten);
    mrt_free(y);
    if (rc) {
        return MRT_ERR;
    }
    (void)k;
    return mrt__ret(out, p);
}

/* ---- colon --------------------------------------------------------------- */
static int colon_operand(mrt_ctx *c, const mrt_val *v, double *x, int *empty)
{
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Undefined function 'colon' for input arguments of type '%s'.",
                         mrt_class_name(v));
    }
    if (v->n == 0) {
        *empty = 1;
        *x = 0.0;
        return 0;
    }
    *x = mrt__getd(v, 0);
    return 0;
}

/* the elements of a:d:b as doubles (the published colonop algorithm):
   q->m + 1 of them (q->m == -1: none); element k is q->a + k*q->d in the
   first half, q->ce - (q->m - k)*q->d in the second, q->mid in the middle */
int mrt__colon_q(mrt_ctx *c, double a, double d, double b, mrt_crange *q)
{
    double n, cend, tol = 0.0;
    q->a = a;
    q->d = d;
    if (isnan(a) || isnan(d) || isnan(b)) {
        q->a = q->ce = q->mid = NAN;
        q->d = 0.0;
        q->m = 0;
        return 0;
    }
    if (d == 0.0 || (a < b && d < 0.0) || (a > b && d > 0.0)) {
        q->ce = q->mid = 0.0;
        q->m = -1;
        return 0;
    }
    if (isinf(a) || isinf(b)) {
        return mrt_error(c, "MATLAB:pmaxsize", "Maximum variable size allowed by the program is exceeded.");
    }
    if (isinf(d)) {
        q->ce = q->mid = a;
        q->d = 0.0;
        q->m = 0;
        return 0;
    }
    if (a == floor(a) && d == 1.0) {
        n = floor(b) - a;
        cend = a + n;
    } else if (a == floor(a) && d == floor(d)) {
        n = floor((b - a) / d);
        cend = a + n * d;
    } else {
        double sig = d > 0 ? 1.0 : -1.0;
        tol = 2.0 * DBL_EPSILON * (fabs(a) > fabs(b) ? fabs(a) : fabs(b));
        n = floor((b - a) / d + 0.5);   /* round((b-a)/d), (b-a)/d >= 0 here */
        if (sig * (a + n * d - b) > tol) {
            n = n - 1;
        }
        cend = a + n * d;
        if (sig * (cend - b) > -tol) {
            cend = b;
        }
    }
    if (!(n + 1.0 <= 281474976710655.0)) {
        return mrt_error(c, "MATLAB:pmaxsize", "Maximum variable size allowed by the program is exceeded.");
    }
    q->m = (mrt_int)n;
    q->ce = cend;
    q->mid = (a + cend) / 2.0;   /* the middle element of an odd count */
    return 0;
}

/* the row of the elements of q (a 1x0 empty when there are none) */
int mrt__colon_val(mrt_ctx *c, const mrt_crange *q, mrt_val **out)
{
    mrt_int k, m = q->m;
    mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, 1, m + 1);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k <= m; k++) {
        mrt_re(y)[k] = mrt__colon_el(q, k);
    }
    return mrt__ret(out, y);
}

/* a:d:b as doubles */
int mrt__colon(mrt_ctx *c, double a, double d, double b, mrt_val **out)
{
    mrt_crange q;
    if (mrt__colon_q(c, a, d, b, &q)) {
        return MRT_ERR;
    }
    return mrt__colon_val(c, &q, out);
}

int mrt_bi_colon(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double a = 0.0, d = 1.0, b = 0.0;
    int e = 0, k, allchar = 1, anylogical = 0;
    MRT_ARGS(2, 3, 1);
    for (k = 0; k < nin; k++) {
        if (in[k]->cls != MRT_CHAR) {
            allchar = 0;
        }
        if (in[k]->cls == MRT_LOGICAL) {
            anylogical = 1;
        }
    }
    if (colon_operand(c, in[0], &a, &e) || colon_operand(c, in[nin - 1], &b, &e) ||
        (nin == 3 && colon_operand(c, in[1], &d, &e))) {
        return MRT_ERR;
    }
    if (anylogical) {
        mrt_warning(c, "MATLAB:colon:logicalInput", "Colon operands should not be logical.");
    }
    if (e) {
        return mrt__ret(out, mrt_new2(c, allchar ? MRT_CHAR : MRT_DOUBLE, 0, 1, 0));
    }
    if (mrt__colon(c, a, d, b, out)) {
        return MRT_ERR;
    }
    if (allchar) {
        mrt_val *y = out[0], *ch = mrt__like(c, y, MRT_CHAR, 0);
        mrt_int i;
        if (!ch) {
            mrt_free(y);
            out[0] = NULL;
            return MRT_ERR;
        }
        for (i = 0; i < y->n; i++) {
            mrt_ch(ch)[i] = (mrt_char)mrt_re(y)[i];
        }
        mrt_free(y);
        out[0] = ch;
    }
    return 0;
}
