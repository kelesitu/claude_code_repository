/*
 * mrt_poly.c - polynomials and small vector functions: polyval, polyfit,
 * roots, conv, deconv, polyder, polyint, cplxpair, residue, unwrap,
 * cross, dot.
 *
 * The algorithms follow MATLAB's documentation:
 *   polyfit  Vandermonde matrix, [Q,R] = qr(V,0), p = R\(Q'*y)
 *   roots    eigenvalues of the companion matrix (leading and trailing
 *            zeros removed first)
 *   deconv   filter() (direct form II transposed) on an impulse
 *   residue  poles from roots, repeated poles grouped (tolerance 0.001)
 *            and averaged, residues from the Taylor expansion of the
 *            remaining factor
 *   unwrap   finite elements only; jumps of at least max(tol, pi) are
 *            removed by whole multiples of 2*pi
 */
#include "mrt_internal.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>

/* ---- helpers ------------------------------------------------------------- */
static void *xcalloc(mrt_ctx *c, size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1u, sz);
    if (!p) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return p;
}

static int numeric_in(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int undefined(mrt_ctx *c, const char *fn, const mrt_val *v)
{
    return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.", fn,
                     mrt_class_name(v));
}

/* elements of v as complex numbers; *cx: complex storage */
static int getz(mrt_ctx *c, const char *fn, const mrt_val *v, mrt_z **z, int *cx)
{
    mrt_int k;
    *z = NULL;
    if (!numeric_in(v)) {
        return undefined(c, fn, v);
    }
    *z = (mrt_z *)xcalloc(c, (size_t)v->n + 1, sizeof(mrt_z));
    if (!*z) {
        return MRT_ERR;
    }
    *cx = v->cls == MRT_DOUBLE && v->cplx;
    for (k = 0; k < v->n; k++) {
        (*z)[k].re = mrt__getd(v, k);
        (*z)[k].im = *cx ? mrt__geti(v, k) : 0.0;
    }
    return 0;
}

/* double value of the given size from z (complex storage when cx, then
   cleaned) */
static mrt_val *zval(mrt_ctx *c, const mrt_z *z, int cx, int nd, const mrt_int *dim)
{
    mrt_val *y = mrt_new(c, MRT_DOUBLE, cx, nd, dim);
    mrt_int k;
    if (!y) {
        return NULL;
    }
    for (k = 0; k < y->n; k++) {
        if (cx) {
            mrt_cx(y)[2 * k] = z[k].re;
            mrt_cx(y)[2 * k + 1] = z[k].im;
        } else {
            mrt_re(y)[k] = z[k].re;
        }
    }
    if (cx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

static mrt_val *zvec(mrt_ctx *c, const mrt_z *z, int cx, mrt_int n, int row)
{
    mrt_int d[2];
    d[0] = row ? 1 : n;
    d[1] = row ? n : 1;
    return zval(c, z, cx, 2, d);
}

/* MATLAB's products: a real operand scales the other one's parts */
static mrt_z zmul(mrt_z a, int acx, mrt_z b, int bcx)
{
    if (!acx && !bcx) {
        return mrt_z_make(a.re * b.re, 0.0);
    }
    if (!acx) {
        return mrt_z_make(a.re * b.re, a.re * b.im);
    }
    if (!bcx) {
        return mrt_z_make(a.re * b.re, a.im * b.re);
    }
    return mrt_z_mul(a, b);
}

static mrt_z zdiv(mrt_z a, int acx, mrt_z b, int bcx)
{
    if (!bcx) {
        return mrt_z_make(a.re / b.re, acx ? a.im / b.re : 0.0);
    }
    return mrt_z_div(a, b);
}

static mrt_z zadd(mrt_z a, mrt_z b, int bcx)
{
    return mrt_z_make(a.re + b.re, bcx ? a.im + b.im : a.im);
}

static mrt_z zsub(mrt_z a, mrt_z b, int bcx)
{
    return mrt_z_make(a.re - b.re, bcx ? a.im - b.im : a.im);
}

static int any_imag(const mrt_z *z, mrt_int n)
{
    mrt_int k;
    for (k = 0; k < n; k++) {
        if (z[k].im != 0.0) {
            return 1;
        }
    }
    return 0;
}

static int first_nonsingleton(const mrt_val *a)
{
    int k;
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != 1) {
            return k;
        }
    }
    return 0;
}

static int dim_arg(mrt_ctx *c, const mrt_val *v, int *dim)
{
    double x;
    if (!mrt__is_intscalar(v) || (x = mrt__getd(v, 0)) < 1) {
        return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                         "Dimension argument must be a positive integer scalar within indexing range.");
    }
    *dim = x > 1e6 ? 1000000 : (int)x - 1;
    return 0;
}

/* geometry of the vectors along dim: stride, length, count */
static void along(const mrt_val *v, int dim, mrt_int *stride, mrt_int *len, mrt_int *outer)
{
    mrt_int s = 1;
    int k;
    for (k = 0; k < dim && k < v->nd; k++) {
        s *= v->dim[k];
    }
    *stride = s;
    *len = dim < v->nd ? v->dim[dim] : 1;
    *outer = (*stride) * (*len) > 0 ? v->n / ((*stride) * (*len)) : 0;
}

/* full convolution of a (na) and b (nb) into r (na+nb-1) */
static void conv_full(const mrt_z *a, int acx, mrt_int na, const mrt_z *b, int bcx, mrt_int nb, mrt_z *r)
{
    mrt_int k, j;
    int cx = acx || bcx;
    for (k = 0; k < na + nb - 1; k++) {
        mrt_int lo = k - nb + 1 > 0 ? k - nb + 1 : 0, hi = k < na - 1 ? k : na - 1;
        mrt_z s = mrt_z_make(0.0, 0.0);
        int first = 1;
        for (j = lo; j <= hi; j++) {
            mrt_z t = zmul(a[j], acx, b[k - j], bcx);
            if (first) {
                s = t;
                first = 0;
            } else {
                s = zadd(s, t, cx);
            }
        }
        r[k] = s;
    }
}

/* ---- polyval ---------------------------------------------------------- */
int mrt_bi_polyval(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *p = in[0], *x = in[1];
    mrt_z *pz = NULL, *xz = NULL, *y = NULL;
    int pcx, xcx, ycx;
    mrt_int k, i;
    mrt_val *r;
    MRT_ARGS(2, 4, 1);
    if (!(mrt_is_vector(p) || p->n == 0)) {
        return mrt_error(c, "MATLAB:polyval:InvalidP", "Input argument P must be a vector.");
    }
    if (nin == 2 && p->cls == MRT_DOUBLE && !p->cplx && p->n > 0 && x->cls == MRT_DOUBLE) {
        /* real coefficients, x a double array: the loop below, element by
           element, without the copies (each element's steps and rules
           are the same: the first product real times x, then complex
           products) */
        const double *pc = mrt_re(p);
        mrt_int n = x->n, m = p->n;
        r = mrt_new(c, MRT_DOUBLE, x->cplx, x->nd, x->dim);
        if (!r) {
            return MRT_ERR;
        }
        if (!x->cplx) {
            const double *xs = mrt_re(x);
            double *ys = mrt_re(r);
            for (k = 0; k < n; k++) {
                double v = pc[0], xv = xs[k];
                for (i = 1; i < m; i++) {
                    v = xv * v + pc[i];
                }
                ys[k] = v;
            }
            return mrt__ret(out, r);
        }
        if (m == 1) {
            mrt_free(r);
            r = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
            if (!r) {
                return MRT_ERR;
            }
            for (k = 0; k < n; k++) {
                mrt_re(r)[k] = pc[0];
            }
            return mrt__ret(out, r);
        }
        {
            const double *xs = mrt_cx(x);
            double *ys = mrt_cx(r);
            for (k = 0; k < n; k++) {
                mrt_z xv = mrt_z_make(xs[2 * k], xs[2 * k + 1]), v;
                v = mrt_z_make(xv.re * pc[0] + pc[1], xv.im * pc[0]);
                for (i = 2; i < m; i++) {
                    v = mrt_z_mul(xv, v);
                    v.re += pc[i];
                }
                ys[2 * k] = v.re;
                ys[2 * k + 1] = v.im;
            }
        }
        if (mrt_clean_complex(c, &r)) {
            mrt_free(r);
            return MRT_ERR;
        }
        return mrt__ret(out, r);
    }
    if (getz(c, "polyval", p, &pz, &pcx) || getz(c, "polyval", x, &xz, &xcx)) {
        free(pz);
        return MRT_ERR;
    }
    if (nin == 4) {
        mrt_z *mu;
        int mcx;
        if (getz(c, "polyval", in[3], &mu, &mcx)) {
            free(pz);
            free(xz);
            return MRT_ERR;
        }
        if (in[3]->n < 2) {
            free(mu);
            free(pz);
            free(xz);
            return mrt_error(c, "MATLAB:badsubscript", "Index exceeds the number of array elements (%d).",
                             (int)in[3]->n);
        }
        for (k = 0; k < x->n; k++) {
            xz[k] = zdiv(zsub(xz[k], mu[0], mcx), xcx || mcx, mu[1], mcx);
        }
        xcx = xcx || mcx;
        free(mu);
    }
    y = (mrt_z *)xcalloc(c, (size_t)x->n + 1, sizeof(mrt_z));
    if (!y) {
        free(pz);
        free(xz);
        return MRT_ERR;
    }
    ycx = 0;
    if (p->n > 0) {
        for (k = 0; k < x->n; k++) {
            y[k] = pz[0];
        }
        ycx = pcx;
        for (i = 1; i < p->n; i++) {
            for (k = 0; k < x->n; k++) {
                y[k] = zadd(zmul(xz[k], xcx, y[k], ycx), pz[i], pcx);
            }
            ycx = ycx || xcx || pcx;
        }
    }
    r = zval(c, y, ycx, x->nd, x->dim);
    free(pz);
    free(xz);
    free(y);
    return mrt__ret(out, r);
}

/* ---- polyfit ------------------------------------------------------------ */
static int call1(mrt_ctx *c, const char *fn, mrt_val **r, int nin, mrt_val *a, mrt_val *b)
{
    mrt_val *args[2];
    args[0] = a;
    args[1] = b;
    return mrt_call(c, fn, 1, r, nin, args);
}

/* 1-norm condition number of the square upper triangular R (exact inverse) */
static double tri_cond1(const mrt_val *R)
{
    mrt_int n = R->dim[0], i, j, k;
    int cx = R->cplx;
    mrt_z *X;
    double na = 0.0, ni = 0.0;
    if (n == 0 || R->dim[1] != n) {
        return 0.0;
    }
    X = (mrt_z *)calloc((size_t)(n * n), sizeof(mrt_z));
    if (!X) {
        return HUGE_VAL;
    }
    /* inverse column by column: R*X(:,j) = e_j */
    for (j = 0; j < n; j++) {
        for (i = j; i >= 0; i--) {
            mrt_z s = mrt_z_make(i == j ? 1.0 : 0.0, 0.0);
            for (k = i + 1; k <= j; k++) {
                mrt_z r = mrt_z_make(mrt__getd(R, i + k * n), cx ? mrt__geti(R, i + k * n) : 0.0);
                s = zsub(s, mrt_z_mul(r, X[k + j * n]), 1);
            }
            X[i + j * n] = mrt_z_div(s, mrt_z_make(mrt__getd(R, i + i * n), cx ? mrt__geti(R, i + i * n) : 0.0));
        }
    }
    for (j = 0; j < n; j++) {
        double sa = 0.0, si = 0.0;
        for (i = 0; i < n; i++) {
            sa += mrt_z_abs(mrt_z_make(mrt__getd(R, i + j * n), cx ? mrt__geti(R, i + j * n) : 0.0));
            si += mrt_z_abs(X[i + j * n]);
        }
        if (sa > na || sa != sa) {
            na = sa;
        }
        if (si > ni || si != si) {
            ni = si;
        }
    }
    free(X);
    return na * ni;
}

int mrt_bi_polyfit(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *xv = NULL, *yv = NULL, *V = NULL, *qr[2] = { NULL, NULL }, *Qt = NULL, *Qty = NULL, *p = NULL;
    mrt_val *mu = NULL, *zero = NULL, *res[3] = { NULL, NULL, NULL };
    mrt_z *xz = NULL, *yz = NULL;
    int xcx, ycx, rc = MRT_ERR;
    mrt_int m, n, i, j;
    double deg;
    MRT_ARGS(3, 3, 3);
    if (!numeric_in(in[0]) || !numeric_in(in[1])) {
        return undefined(c, "polyfit", numeric_in(in[0]) ? in[1] : in[0]);
    }
    if (in[0]->n != in[1]->n) {
        return mrt_error(c, "MATLAB:polyfit:XYSizeMismatch", "The first two inputs must have the same number of elements.");
    }
    if (!mrt__is_intscalar(in[2]) || (deg = mrt__getd(in[2], 0)) < 0) {
        return mrt_error(c, "MATLAB:polyfit:InvalidDegree", "Degree must be a nonnegative integer scalar.");
    }
    if (getz(c, "polyfit", in[0], &xz, &xcx) || getz(c, "polyfit", in[1], &yz, &ycx)) {
        free(xz);
        return MRT_ERR;
    }
    m = in[0]->n;
    n = (mrt_int)deg;
    if (nout >= 3) {
        /* mu = [mean(x); std(x)], x = (x - mu(1))/mu(2) */
        mrt_val *xc = zvec(c, xz, xcx, m, 0), *mn = NULL, *sd = NULL;
        mrt_z zm[2];
        if (!xc || call1(c, "mean", &mn, 1, xc, NULL) || call1(c, "std", &sd, 1, xc, NULL)) {
            mrt_free(xc);
            mrt_free(mn);
            goto done;
        }
        mrt_free(xc);
        zm[0] = mrt_z_make(mrt__getd(mn, 0), mn->cplx ? mrt__geti(mn, 0) : 0.0);
        zm[1] = mrt_z_make(mrt__getd(sd, 0), 0.0);
        mu = zvec(c, zm, mn->cplx, 2, 0);
        for (i = 0; i < m; i++) {
            xz[i] = zdiv(zsub(xz[i], zm[0], mn->cplx), xcx || mn->cplx, zm[1], 0);
        }
        xcx = xcx || mn->cplx;
        mrt_free(mn);
        mrt_free(sd);
        if (!mu) {
            goto done;
        }
    }
    /* V(:,n+1) = 1, V(:,j) = x.*V(:,j+1) */
    V = mrt_new2(c, MRT_DOUBLE, xcx, m, n + 1);
    if (!V) {
        goto done;
    }
    for (i = 0; i < m; i++) {
        mrt_z v = mrt_z_make(1.0, 0.0);
        int vcx = 0;
        for (j = n; j >= 0; j--) {
            if (j < n) {
                v = zmul(xz[i], xcx, v, vcx);
                vcx = xcx;
            }
            if (xcx) {
                mrt_cx(V)[2 * (i + j * m)] = v.re;
                mrt_cx(V)[2 * (i + j * m) + 1] = v.im;
            } else {
                mrt_re(V)[i + j * m] = v.re;
            }
        }
    }
    yv = zvec(c, yz, ycx, m, 0);
    zero = mrt_scalar(c, 0.0);
    if (!yv || !zero) {
        goto done;
    }
    {
        mrt_val *args[2];
        args[0] = V;
        args[1] = zero;
        if (mrt_call(c, "qr", 2, qr, 2, args)) {
            goto done;
        }
    }
    if (call1(c, "ctranspose", &Qt, 1, qr[0], NULL) || call1(c, "mtimes", &Qty, 2, Qt, yv) ||
        call1(c, "mldivide", &p, 2, qr[1], Qty)) {
        goto done;
    }
    if (qr[1]->dim[1] > qr[1]->dim[0]) {
        mrt_warning(c, "MATLAB:polyfit:PolyNotUnique", "Polynomial is not unique; degree >= number of data points.");
    } else if (tri_cond1(qr[1]) > 1.0e10) {
        if (nout >= 3) {
            mrt_warning(c, "MATLAB:polyfit:RepeatedPoints",
                        "Polynomial is badly conditioned. Add points with distinct X values or reduce the degree of the polynomial.");
        } else {
            mrt_warning(c, "MATLAB:polyfit:RepeatedPointsOrRescale",
                        "Polynomial is badly conditioned. Add points with distinct X values, reduce the degree of the polynomial, or try centering and scaling as described in HELP POLYFIT.");
        }
    }
    if (call1(c, "transpose", &res[0], 1, p, NULL)) {
        goto done;
    }
    if (nout >= 2) {
        static const char *const names[3] = { "R", "df", "normr" };
        mrt_int one[2] = { 1, 1 };
        mrt_val *Vp = NULL, *r = NULL, *nr = NULL, *df;
        mrt_val *S = mrt_new_struct(c, 2, one, 3, names);
        if (!S) {
            goto done;
        }
        res[1] = S;
        if (call1(c, "mtimes", &Vp, 2, V, p) || call1(c, "minus", &r, 2, yv, Vp) || call1(c, "norm", &nr, 1, r, NULL)) {
            mrt_free(Vp);
            mrt_free(r);
            goto done;
        }
        mrt_free(Vp);
        mrt_free(r);
        df = mrt_scalar(c, m - (n + 1) > 0 ? (double)(m - (n + 1)) : 0.0);
        if (!df) {
            mrt_free(nr);
            goto done;
        }
        if (mrt_field_set(c, &res[1], "R", qr[1]) || mrt_field_set(c, &res[1], "df", df) ||
            mrt_field_set(c, &res[1], "normr", nr)) {
            mrt_free(df);
            mrt_free(nr);
            goto done;
        }
        mrt_free(df);
        mrt_free(nr);
    }
    if (nout >= 3) {
        res[2] = mu;
        mu = NULL;
    }
    for (i = 0; i < (nout < 1 ? 1 : nout); i++) {
        out[i] = res[i];
        res[i] = NULL;
    }
    rc = 0;
done:
    for (i = 0; i < 3; i++) {
        mrt_free(res[i]);
    }
    mrt_free(xv);
    mrt_free(yv);
    mrt_free(V);
    mrt_free(qr[0]);
    mrt_free(qr[1]);
    mrt_free(Qt);
    mrt_free(Qty);
    mrt_free(p);
    mrt_free(mu);
    mrt_free(zero);
    free(xz);
    free(yz);
    return rc;
}

/* ---- roots ----------------------------------------------------------------- */
/* roots of the coefficients z (n, complex when cx) as a new column value */
static int roots_of(mrt_ctx *c, const mrt_z *z0, int cx, mrt_int n, mrt_val **out)
{
    mrt_int first = -1, last = -1, i, m, nz;
    mrt_z *z = NULL;
    mrt_val *zr = NULL, *A = NULL, *e = NULL;
    int rc = MRT_ERR;
    *out = NULL;
    for (i = 0; i < n; i++) {
        if (z0[i].re != 0.0 || z0[i].im != 0.0) {
            if (first < 0) {
                first = i;
            }
            last = i;
        }
    }
    if (first < 0) {
        *out = mrt_new2(c, MRT_DOUBLE, 0, 0, 1);
        return *out ? 0 : MRT_ERR;
    }
    nz = n - 1 - last;
    z = (mrt_z *)xcalloc(c, (size_t)(last - first + 1), sizeof(mrt_z));
    if (!z) {
        return MRT_ERR;
    }
    m = last - first + 1;
    memcpy(z, z0 + first, (size_t)m * sizeof(mrt_z));
    /* drop relatively small leading coefficients that would give Inf */
    for (;;) {
        int inf = 0;
        for (i = 1; i < m; i++) {
            mrt_z d = zdiv(z[i], cx, z[0], cx);
            if (isinf(d.re) || isinf(d.im)) {
                inf = 1;
            }
        }
        if (!inf) {
            break;
        }
        memmove(z, z + 1, (size_t)(m - 1) * sizeof(mrt_z));
        m--;
    }
    zr = mrt_new2(c, MRT_DOUBLE, 0, nz, 1);
    if (!zr) {
        goto done;
    }
    if (m > 1) {
        mrt_int k = m - 1;
        A = mrt_new2(c, MRT_DOUBLE, cx, k, k);
        if (!A) {
            goto done;
        }
        for (i = 0; i < k; i++) {
            mrt_z d = zdiv(z[i + 1], cx, z[0], cx);
            d.re = -d.re;
            d.im = -d.im;
            if (cx) {
                mrt_cx(A)[2 * (i * k)] = d.re;
                mrt_cx(A)[2 * (i * k) + 1] = d.im;
            } else {
                mrt_re(A)[i * k] = d.re;
            }
            if (i + 1 < k) {
                if (cx) {
                    mrt_cx(A)[2 * ((i + 1) + i * k)] = 1.0;
                } else {
                    mrt_re(A)[(i + 1) + i * k] = 1.0;
                }
            }
        }
        if (cx && mrt_clean_complex(c, &A)) {
            goto done;
        }
        if (call1(c, "eig", &e, 1, A, NULL)) {
            goto done;
        }
        {
            mrt_val *parts[2];
            parts[0] = zr;
            parts[1] = e;
            if (mrt_cat(c, 0, 2, parts, out)) {
                goto done;
            }
        }
    } else {
        *out = zr;
        zr = NULL;
    }
    rc = 0;
done:
    free(z);
    mrt_free(zr);
    mrt_free(A);
    mrt_free(e);
    return rc;
}

int mrt_bi_roots(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z *z;
    int cx, rc;
    mrt_int k;
    mrt_val *r;
    MRT_ARGS(1, 1, 1);
    if (in[0]->n > 0 && !mrt_is_vector(in[0])) {
        return mrt_error(c, "MATLAB:roots:NonVectorInput", "Input must be a vector.");
    }
    if (getz(c, "roots", in[0], &z, &cx)) {
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n; k++) {
        if (!isfinite(z[k].re) || !isfinite(z[k].im)) {
            free(z);
            return mrt_error(c, "MATLAB:roots:NonFiniteInput", "Input to ROOTS must not contain NaN or Inf.");
        }
    }
    rc = roots_of(c, z, cx, in[0]->n, &r);
    free(z);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, r);
}

/* ---- conv / deconv -------------------------------------------------------------- */
int mrt_bi_conv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a = in[0], *b = in[1];
    mrt_z *az = NULL, *bz = NULL, *r = NULL;
    int acx, bcx, shape = 0, row;
    mrt_int na, nb, nr, off = 0, len;
    mrt_val *y;
    MRT_ARGS(2, 3, 1);
    if (nin == 3) {
        if (mrt_is_string(in[2], "full")) {
            shape = 0;
        } else if (mrt_is_string(in[2], "same")) {
            shape = 1;
        } else if (mrt_is_string(in[2], "valid")) {
            shape = 2;
        } else {
            return mrt_error(c, "MATLAB:conv2:unknownShapeParameter", "SHAPE must be 'full', 'same', or 'valid'.");
        }
    }
    if (!numeric_in(a) || !numeric_in(b)) {
        return undefined(c, "conv", numeric_in(a) ? b : a);
    }
    if (!mrt_is_vector(a) || !mrt_is_vector(b)) {
        return mrt_error(c, "MATLAB:conv:AorBNotVector", "A and B must be vectors.");
    }
    if (getz(c, "conv", a, &az, &acx) || getz(c, "conv", b, &bz, &bcx)) {
        free(az);
        return MRT_ERR;
    }
    na = a->n;
    nb = b->n;
    /* MATLAB: an empty input gives zeros as long as the other one */
    nr = (na > 0 && nb > 0) ? na + nb - 1 : (na > nb ? na : nb);
    r = (mrt_z *)xcalloc(c, (size_t)nr + 1, sizeof(mrt_z));
    if (!r) {
        free(az);
        free(bz);
        return MRT_ERR;
    }
    if (na > 0 && nb > 0) {
        conv_full(az, acx, na, bz, bcx, nb, r);
    }
    len = nr;
    if (shape == 1) {
        off = nb / 2;
        len = na;
    } else if (shape == 2) {
        off = nb - 1;
        len = na - nb + 1 > 0 ? na - nb + 1 : 0;
    }
    if (off + len > nr) {
        len = nr - off > 0 ? nr - off : 0;
    }
    /* 'full': shaped like the longer input (b on a tie); 'same'/'valid':
       shaped like a */
    if (shape == 0) {
        row = na > nb ? mrt_rows(a) == 1 : mrt_rows(b) == 1;
    } else {
        row = mrt_rows(a) == 1 && a->n != 0 ? 1 : a->n == 0 ? mrt_rows(a) == 1 : 0;
    }
    y = zvec(c, r + off, acx || bcx, len, row);
    free(az);
    free(bz);
    free(r);
    return mrt__ret(out, y);
}

/* q = filter(b, a, [1 zeros(1, nq-1)]): direct form II transposed with the
   coefficients normalised by a(1); the final conditions stay in work + 2L */
static void filter_impulse(const mrt_z *b0, int bcx, mrt_int nb, const mrt_z *a0, int acx, mrt_int na, mrt_int nq,
                           mrt_z *q, mrt_z *work)
{
    mrt_int L = nb > na ? nb : na, i, m;
    mrt_z *bb = work, *aa = work + L, *z = work + 2 * L;
    int cx = acx || bcx;
    for (i = 0; i < L; i++) {
        bb[i] = i < nb ? zdiv(b0[i], bcx, a0[0], acx) : mrt_z_make(0.0, 0.0);
        aa[i] = i < na ? zdiv(a0[i], acx, a0[0], acx) : mrt_z_make(0.0, 0.0);
        z[i] = mrt_z_make(0.0, 0.0);
    }
    for (m = 0; m < nq; m++) {
        double x = m == 0 ? 1.0 : 0.0;
        mrt_z y = zadd(mrt_z_make(bb[0].re * x, bb[0].im * x), z[0], cx);
        for (i = 0; i + 1 < L; i++) {
            mrt_z t = zadd(mrt_z_make(bb[i + 1].re * x, bb[i + 1].im * x), i + 1 < L - 1 ? z[i + 1] : mrt_z_make(0.0, 0.0), cx);
            z[i] = zsub(t, zmul(aa[i + 1], cx, y, cx), cx);
        }
        q[m] = y;
    }
}

int mrt_bi_deconv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *b = in[1], *y = in[0];
    mrt_z *yz = NULL, *bz = NULL, *q = NULL, *w = NULL, *cv = NULL;
    int ycx, bcx, cx;
    mrt_int ny, nb, nq, k;
    mrt_val *Q = NULL, *Rm = NULL;
    MRT_ARGS(2, 2, 2);
    if (getz(c, "deconv", y, &yz, &ycx) || getz(c, "deconv", b, &bz, &bcx)) {
        free(yz);
        return MRT_ERR;
    }
    ny = y->n;
    nb = b->n;
    if (nb == 0 || (bz[0].re == 0.0 && bz[0].im == 0.0)) {
        free(yz);
        free(bz);
        return mrt_error(c, "MATLAB:deconv:ZeroCoef1", "First coefficient of A must be non-zero.");
    }
    cx = ycx || bcx;
    if (nb > ny) {
        Q = mrt_scalar(c, 0.0);
        Rm = mrt_copy(c, y);
        if (Rm && Rm->cls != MRT_DOUBLE) {
            mrt_val *t;
            if (mrt__convert(c, Rm, MRT_DOUBLE, 0, &t)) {
                mrt_free(Rm);
                Rm = NULL;
            } else {
                mrt_free(Rm);
                Rm = t;
            }
        }
    } else {
        mrt_int L = ny > nb ? ny : nb;
        nq = ny - nb + 1;
        q = (mrt_z *)xcalloc(c, (size_t)nq, sizeof(mrt_z));
        w = (mrt_z *)xcalloc(c, 3 * (size_t)L, sizeof(mrt_z));
        cv = (mrt_z *)xcalloc(c, (size_t)(nb + nq), sizeof(mrt_z));
        if (!q || !w || !cv) {
            goto fail;
        }
        filter_impulse(yz, ycx, ny, bz, bcx, nb, nq, q, w);
        /* MATLAB's deconv: the remainder from the final conditions zf of
           that filter, r(lq+1:end) = a(1)*zf(1:nb-lq), zeros before */
        for (k = 0; k < ny; k++) {
            cv[k] = k < nq ? mrt_z_make(0.0, 0.0) : zmul(bz[0], bcx, w[2 * L + (k - nq)], cx);
        }
        Q = zvec(c, q, cx, nq, mrt_rows(y) == 1);   /* q shaped like the numerator */
        Rm = zval(c, cv, cx, y->nd, y->dim);
    }
    if (!Q || !Rm) {
        goto fail;
    }
    free(yz);
    free(bz);
    free(q);
    free(w);
    free(cv);
    out[0] = Q;
    if (nout >= 2) {
        out[1] = Rm;
    } else {
        mrt_free(Rm);
    }
    return 0;
fail:
    free(yz);
    free(bz);
    free(q);
    free(w);
    free(cv);
    mrt_free(Q);
    mrt_free(Rm);
    return MRT_ERR;
}

/* ---- polyder / polyint ------------------------------------------------------- */
/* derivative of p (n) into d (max(n-1,1)) */
static mrt_int pder(const mrt_z *p, int cx, mrt_int n, mrt_z *d)
{
    mrt_int i;
    if (n < 2) {
        d[0] = mrt_z_make(0.0, 0.0);
        return 1;
    }
    for (i = 0; i < n - 1; i++) {
        double f = (double)(n - 1 - i);
        d[i] = mrt_z_make(p[i].re * f, cx ? p[i].im * f : 0.0);
    }
    return n - 1;
}

/* drop leading zeros (keeps one element) */
static mrt_int strip(mrt_z *p, mrt_int n)
{
    mrt_int f = 0;
    while (f < n - 1 && p[f].re == 0.0 && p[f].im == 0.0) {
        f++;
    }
    if (f > 0) {
        memmove(p, p + f, (size_t)(n - f) * sizeof(mrt_z));
    }
    return n - f;
}

int mrt_bi_polyder(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z *u = NULL, *v = NULL, *a = NULL, *b = NULL, *d = NULL, *e = NULL;
    int ucx, vcx = 0, cx;
    mrt_int nu, nv = 0, n, i;
    mrt_val *r1 = NULL, *r2 = NULL;
    MRT_ARGS(1, 2, 2);
    if (nout >= 2 && nin < 2) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    if (getz(c, "polyder", in[0], &u, &ucx) || (nin == 2 && getz(c, "polyder", in[1], &v, &vcx))) {
        free(u);
        return MRT_ERR;
    }
    nu = in[0]->n;
    nv = nin == 2 ? in[1]->n : 0;
    cx = ucx || vcx;
    n = nu + 2 * nv + 2; /* also holds v*v (2*nv-1) */
    a = (mrt_z *)xcalloc(c, (size_t)n, sizeof(mrt_z));
    b = (mrt_z *)xcalloc(c, (size_t)n, sizeof(mrt_z));
    d = (mrt_z *)xcalloc(c, (size_t)n, sizeof(mrt_z));
    e = (mrt_z *)xcalloc(c, (size_t)(2 * n), sizeof(mrt_z));
    if (!a || !b || !d || !e) {
        goto done;
    }
    if (nin == 1) {
        mrt_int m = pder(u, ucx, nu, d);
        m = strip(d, m);
        r1 = zvec(c, d, ucx, m, 1);
    } else if (nout < 2) {
        /* derivative of the product */
        mrt_int m;
        if (nu == 0 || nv == 0) {
            d[0] = mrt_z_make(0.0, 0.0);
            m = 1;
        } else {
            conv_full(u, ucx, nu, v, vcx, nv, a);
            m = pder(a, cx, nu + nv - 1, d);
        }
        m = strip(d, m);
        r1 = zvec(c, d, cx, m, 1);
    } else {
        /* quotient u/v: (u'v - uv') / v^2 */
        mrt_int nda = pder(u, ucx, nu, a), ndb = pder(v, vcx, nv, b), n1, n2, m;
        mrt_z *t1 = e, *t2 = e + n;
        n1 = nv + nda - 1;
        n2 = nu + ndb - 1;
        conv_full(v, vcx, nv, a, ucx, nda, t1);
        conv_full(u, ucx, nu, b, vcx, ndb, t2);
        m = n1 > n2 ? n1 : n2;
        for (i = 0; i < m; i++) {
            mrt_z x = i - (m - n1) >= 0 ? t1[i - (m - n1)] : mrt_z_make(0.0, 0.0);
            mrt_z y = i - (m - n2) >= 0 ? t2[i - (m - n2)] : mrt_z_make(0.0, 0.0);
            d[i] = zsub(x, y, cx);
        }
        m = strip(d, m);
        r1 = zvec(c, d, cx, m, 1);
        conv_full(v, vcx, nv, v, vcx, nv, a);
        m = strip(a, 2 * nv - 1);
        r2 = zvec(c, a, vcx, m, 1);
        if (!r2) {
            goto done;
        }
    }
done:
    free(u);
    free(v);
    free(a);
    free(b);
    free(d);
    free(e);
    if (!r1) {
        mrt_free(r2);
        return MRT_ERR;
    }
    out[0] = r1;
    if (nout >= 2) {
        out[1] = r2;
    }
    return 0;
}

int mrt_bi_polyint(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z *p = NULL, *r, k = { 0.0, 0.0 }, *kz = NULL;
    int pcx, kcx = 0;
    mrt_int n, i;
    mrt_val *y;
    MRT_ARGS(1, 2, 1);
    if (getz(c, "polyint", in[0], &p, &pcx)) {
        return MRT_ERR;
    }
    if (nin == 2) {
        if (getz(c, "polyint", in[1], &kz, &kcx)) {
            free(p);
            return MRT_ERR;
        }
        if (in[1]->n > 0) {
            k = kz[0];
        }
        free(kz);
    }
    n = in[0]->n;
    r = (mrt_z *)xcalloc(c, (size_t)n + 1, sizeof(mrt_z));
    if (!r) {
        free(p);
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        r[i] = zdiv(p[i], pcx, mrt_z_make((double)(n - i), 0.0), 0);
    }
    r[n] = k;
    y = zvec(c, r, pcx || kcx, n + 1, 1);
    free(p);
    free(r);
    return mrt__ret(out, y);
}

/* ---- cplxpair ---------------------------------------------------------------- */
typedef struct {
    mrt_z v;
    mrt_int i;
} zidx;

static int by_real(const void *a, const void *b)
{
    const zidx *x = (const zidx *)a, *y = (const zidx *)b;
    if (x->v.re < y->v.re) {
        return -1;
    }
    if (x->v.re > y->v.re) {
        return 1;
    }
    return x->i < y->i ? -1 : x->i > y->i;
}

static int by_imag(const void *a, const void *b)
{
    const zidx *x = (const zidx *)a, *y = (const zidx *)b;
    if (x->v.im < y->v.im) {
        return -1;
    }
    if (x->v.im > y->v.im) {
        return 1;
    }
    return x->i < y->i ? -1 : x->i > y->i;
}

/* pairs one vector (n) of z into o; 0 or MRT_ERR */
static int pair_vec(mrt_ctx *c, const mrt_z *z, mrt_int n, double tol, mrt_z *o, zidx *wc, zidx *wr)
{
    mrt_int nc = 0, nr = 0, k, q, pos = 0;
    for (k = 0; k < n; k++) {
        if (fabs(z[k].im) <= tol * mrt_z_abs(z[k])) {
            wr[nr].v = mrt_z_make(z[k].re, 0.0);
            wr[nr].i = k;
            nr++;
        } else {
            wc[nc].v = z[k];
            wc[nc].i = k;
            nc++;
        }
    }
    qsort(wc, (size_t)nc, sizeof(zidx), by_real);
    q = 0;
    while (q < nc) {
        mrt_int g = q + 1, m, h;
        double lim = tol * mrt_z_abs(wc[q].v);
        while (g < nc && fabs(wc[g].v.re - wc[q].v.re) <= lim) {
            g++;
        }
        m = g - q;
        if (m % 2) {
            return mrt_error(c, "MATLAB:cplxpair:ComplexValuesPaired", "Complex numbers can't be paired.");
        }
        qsort(wc + q, (size_t)m, sizeof(zidx), by_imag);
        for (h = 0; h < m / 2; h++) {
            mrt_z neg = wc[q + h].v, pz = wc[g - 1 - h].v;
            if (pz.im <= 0 || mrt_z_abs(mrt_z_make(neg.re - pz.re, neg.im + pz.im)) > tol * mrt_z_abs(neg)) {
                return mrt_error(c, "MATLAB:cplxpair:ComplexValuesPaired", "Complex numbers can't be paired.");
            }
            o[pos++] = mrt_z_make(pz.re, -pz.im);
            o[pos++] = pz;
        }
        q = g;
    }
    qsort(wr, (size_t)nr, sizeof(zidx), by_real);
    for (k = 0; k < nr; k++) {
        o[pos++] = wr[k].v;
    }
    return 0;
}

int mrt_bi_cplxpair(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    mrt_z *z = NULL, *o = NULL, *tv = NULL, *to = NULL;
    zidx *wc = NULL, *wr = NULL;
    double tol = 100.0 * DBL_EPSILON;
    int cx, dim, rc = MRT_ERR;
    mrt_int st, len, outer, i, j, k;
    mrt_val *y = NULL;
    MRT_ARGS(1, 3, 1);
    if (nin >= 2 && in[1]->n > 0) {
        if (mrt_get_double(c, in[1], &tol)) {
            return MRT_ERR;
        }
    }
    dim = first_nonsingleton(x);
    if (nin == 3 && dim_arg(c, in[2], &dim)) {
        return MRT_ERR;
    }
    if (getz(c, "cplxpair", x, &z, &cx)) {
        return MRT_ERR;
    }
    along(x, dim, &st, &len, &outer);
    o = (mrt_z *)xcalloc(c, (size_t)x->n + 1, sizeof(mrt_z));
    tv = (mrt_z *)xcalloc(c, (size_t)len + 1, sizeof(mrt_z));
    to = (mrt_z *)xcalloc(c, (size_t)len + 1, sizeof(mrt_z));
    wc = (zidx *)xcalloc(c, (size_t)len + 1, sizeof(zidx));
    wr = (zidx *)xcalloc(c, (size_t)len + 1, sizeof(zidx));
    if (!o || !tv || !to || !wc || !wr) {
        goto done;
    }
    for (k = 0; k < outer; k++) {
        for (i = 0; i < st; i++) {
            for (j = 0; j < len; j++) {
                tv[j] = z[i + j * st + k * st * len];
            }
            if (pair_vec(c, tv, len, tol, to, wc, wr)) {
                goto done;
            }
            for (j = 0; j < len; j++) {
                o[i + j * st + k * st * len] = to[j];
            }
        }
    }
    y = zval(c, o, cx, x->nd, x->dim);
    if (y) {
        rc = 0;
    }
done:
    free(z);
    free(o);
    free(tv);
    free(to);
    free(wc);
    free(wr);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- residue -------------------------------------------------------------------- */
/* coefficients of p(s0 + t) in ascending powers of t (repeated synthetic
   division); p descending, n coefficients */
static void taylor_shift(const mrt_z *p, mrt_int n, mrt_z s0, mrt_z *t, mrt_z *w)
{
    mrt_int k, i;
    memcpy(w, p, (size_t)n * sizeof(mrt_z));
    for (k = 0; k < n; k++) {
        /* Horner pass over w[0..n-1-k]; remainder is the k-th coefficient */
        for (i = 1; i < n - k; i++) {
            w[i] = zadd(mrt_z_mul(w[i - 1], s0), w[i], 1);
        }
        t[k] = w[n - 1 - k];
    }
}

int mrt_bi_residue(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_z *b = NULL, *a = NULL, *k = NULL, *p = NULL, *pg = NULL, *r = NULL, *q = NULL, *qq = NULL, *tb = NULL,
          *tq = NULL, *w = NULL, *F = NULL;
    mrt_int *grp = NULL, *mult = NULL, *ord = NULL;
    int bcx, acx, cx, rc = MRT_ERR;
    mrt_int nb, na, nk = 0, np, i, j, g, ng = 0, fb, fa;
    mrt_val *pr = NULL, *rr = NULL, *pp = NULL, *kk = NULL;
    MRT_ARGS(2, 3, 3);
    if (nin == 3) {
        return mrt_error(c, "mrt:notImplemented", "residue with three inputs is not implemented yet.");
    }
    if (getz(c, "residue", in[0], &b, &bcx) || getz(c, "residue", in[1], &a, &acx)) {
        free(b);
        return MRT_ERR;
    }
    cx = bcx || acx;
    nb = in[0]->n;
    na = in[1]->n;
    for (fa = 0; fa < na && a[fa].re == 0.0 && a[fa].im == 0.0; fa++) {
    }
    for (fb = 0; fb < nb && b[fb].re == 0.0 && b[fb].im == 0.0; fb++) {
    }
    if (fa == na) {
        free(b);
        free(a);
        return mrt_error(c, "MATLAB:residue:zeroDenominator", "Denominator must not be all zeros.");
    }
    memmove(a, a + fa, (size_t)(na - fa) * sizeof(mrt_z));
    na -= fa;
    memmove(b, b + fb, (size_t)(nb - fb) * sizeof(mrt_z));
    nb -= fb;
    w = (mrt_z *)xcalloc(c, (size_t)(5 * (na + nb + 4)), sizeof(mrt_z));
    k = (mrt_z *)xcalloc(c, (size_t)(nb + 1), sizeof(mrt_z));
    if (!w || !k) {
        goto done;
    }
    /* direct term: [k, b] = deconv(b, a) */
    if (nb >= na) {
        mrt_z *cv = w;
        nk = nb - na + 1;
        filter_impulse(b, bcx, nb, a, acx, na, nk, k, w + (nb + na + 4));
        conv_full(a, acx, na, k, cx, nk, cv);
        for (i = 0; i < nb; i++) {
            b[i] = zsub(b[i], cv[i], cx);
        }
        for (fb = 0; fb < nb && b[fb].re == 0.0 && b[fb].im == 0.0; fb++) {
        }
        memmove(b, b + fb, (size_t)(nb - fb) * sizeof(mrt_z));
        nb -= fb;
    }
    /* poles */
    if (roots_of(c, a, acx, na, &pr)) {
        goto done;
    }
    np = pr->n;
    p = (mrt_z *)xcalloc(c, (size_t)np + 1, sizeof(mrt_z));
    pg = (mrt_z *)xcalloc(c, (size_t)np + 1, sizeof(mrt_z));
    r = (mrt_z *)xcalloc(c, (size_t)np + 1, sizeof(mrt_z));
    grp = (mrt_int *)xcalloc(c, (size_t)np + 1, sizeof(mrt_int));
    mult = (mrt_int *)xcalloc(c, (size_t)np + 1, sizeof(mrt_int));
    ord = (mrt_int *)xcalloc(c, (size_t)np + 1, sizeof(mrt_int));
    q = (mrt_z *)xcalloc(c, (size_t)np + 2, sizeof(mrt_z));
    qq = (mrt_z *)xcalloc(c, (size_t)np + 2, sizeof(mrt_z));
    tb = (mrt_z *)xcalloc(c, (size_t)(nb + np + 2), sizeof(mrt_z));
    tq = (mrt_z *)xcalloc(c, (size_t)np + 2, sizeof(mrt_z));
    F = (mrt_z *)xcalloc(c, (size_t)np + 2, sizeof(mrt_z));
    if (!p || !pg || !r || !grp || !mult || !ord || !q || !qq || !tb || !tq || !F) {
        goto done;
    }
    for (i = 0; i < np; i++) {
        p[i] = mrt_z_make(mrt__getd(pr, i), pr->cplx ? mrt__geti(pr, i) : 0.0);
        ord[i] = i;
        grp[i] = -1;
    }
    /* order by decreasing magnitude (stable) */
    for (i = 1; i < np; i++) {
        mrt_int t = ord[i];
        j = i;
        while (j > 0 && mrt_z_abs(p[ord[j - 1]]) < mrt_z_abs(p[t])) {
            ord[j] = ord[j - 1];
            j--;
        }
        ord[j] = t;
    }
    /* group repeated poles (relative tolerance 0.001), averaged */
    for (i = 0; i < np; i++) {
        mrt_int pi_ = ord[i], m = 0;
        mrt_z sum = mrt_z_make(0.0, 0.0);
        double lim;
        if (grp[pi_] >= 0) {
            continue;
        }
        lim = 0.001 * (mrt_z_abs(p[pi_]) > 0 ? mrt_z_abs(p[pi_]) : 1.0);
        for (j = i; j < np; j++) {
            mrt_int pj = ord[j];
            if (grp[pj] < 0 && mrt_z_abs(mrt_z_make(p[pj].re - p[pi_].re, p[pj].im - p[pi_].im)) < lim) {
                grp[pj] = ng;
                sum = zadd(sum, p[pj], 1);
                m++;
            }
        }
        pg[ng] = m > 1 ? mrt_z_make(sum.re / (double)m, sum.im / (double)m) : p[pi_];
        mult[ng] = m;
        ng++;
    }
    /* residues: Taylor coefficients of b(s)/q(s) at each pole, q = a(1)*
       product of the other poles' factors */
    {
        mrt_int pos = 0;
        for (g = 0; g < ng; g++) {
            mrt_int nq = 1, m = mult[g], h, t;
            q[0] = a[0];
            for (h = 0; h < ng; h++) {
                if (h == g) {
                    continue;
                }
                for (t = 0; t < mult[h]; t++) {
                    /* q = q * (s - pg[h]) */
                    q[nq] = mrt_z_make(0.0, 0.0);
                    for (j = nq; j >= 1; j--) {
                        q[j] = zsub(q[j], mrt_z_mul(pg[h], q[j - 1]), 1);
                    }
                    nq++;
                }
            }
            if (nb > 0) {
                taylor_shift(b, nb, pg[g], tb, qq);
            }
            for (j = nb; j < m; j++) {
                tb[j] = mrt_z_make(0.0, 0.0);
            }
            taylor_shift(q, nq, pg[g], tq, qq);
            for (j = nq; j < m; j++) {
                tq[j] = mrt_z_make(0.0, 0.0);
            }
            for (j = 0; j < m; j++) {
                mrt_z s = j < nb ? tb[j] : mrt_z_make(0.0, 0.0);
                for (h = 1; h <= j; h++) {
                    s = zsub(s, mrt_z_mul(tq[h], F[j - h]), 1);
                }
                F[j] = mrt_z_div(s, tq[0]);
            }
            for (j = 0; j < m; j++) {
                r[pos] = F[m - 1 - j];
                p[pos] = pg[g];
                pos++;
            }
        }
    }
    {
        int rcx = any_imag(r, np) || cx, pcx = any_imag(p, np);
        rr = zvec(c, r, rcx, np, 0);
        pp = zvec(c, p, pcx, np, 0);
    }
    if (nk > 0) {
        kk = zvec(c, k, cx, nk, 1);
    } else {
        kk = mrt_new2(c, MRT_DOUBLE, 0, 0, 0);
    }
    if (!rr || !pp || !kk) {
        goto done;
    }
    out[0] = rr;
    rr = NULL;
    if (nout >= 2) {
        out[1] = pp;
        pp = NULL;
    }
    if (nout >= 3) {
        out[2] = kk;
        kk = NULL;
    }
    rc = 0;
done:
    free(b);
    free(a);
    free(k);
    free(p);
    free(pg);
    free(r);
    free(q);
    free(qq);
    free(tb);
    free(tq);
    free(w);
    free(F);
    free(grp);
    free(mult);
    free(ord);
    mrt_free(pr);
    mrt_free(rr);
    mrt_free(pp);
    mrt_free(kk);
    return rc;
}

/* ---- unwrap ---------------------------------------------------------------------- */
int mrt_bi_unwrap(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    double cut = M_PI;
    int dim, cx;
    mrt_z *z = NULL;
    mrt_int st, len, outer, i, j, k, *idx = NULL;
    mrt_val *y = NULL;
    MRT_ARGS(1, 3, 1);
    if (!numeric_in(x)) {
        return undefined(c, "unwrap", x);
    }
    if (nin >= 2 && in[1]->n > 0) {
        if (mrt_get_double(c, in[1], &cut)) {
            return MRT_ERR;
        }
        if (cut < M_PI) {
            cut = M_PI;
        }
    }
    dim = first_nonsingleton(x);
    if (nin == 3 && dim_arg(c, in[2], &dim)) {
        return MRT_ERR;
    }
    if (getz(c, "unwrap", x, &z, &cx)) {
        return MRT_ERR;
    }
    along(x, dim, &st, &len, &outer);
    idx = (mrt_int *)xcalloc(c, (size_t)len + 1, sizeof(mrt_int));
    if (!idx) {
        free(z);
        return MRT_ERR;
    }
    for (k = 0; k < outer; k++) {
        for (i = 0; i < st; i++) {
            mrt_int nf = 0, base = i + k * st * len;
            int qcx = 0;
            double M = 0.0;
            for (j = 0; j < len; j++) {
                mrt_z v = z[base + j * st];
                if (isfinite(v.re) && isfinite(v.im)) {
                    idx[nf++] = base + j * st;
                    if (v.im != 0.0) {
                        qcx = 1;
                    }
                }
            }
            if (nf == 0) {
                continue;
            }
            if (qcx) {
                if (nf >= 2) {
                    free(z);
                    free(idx);
                    return mrt_error(c, "MATLAB:rem:complexArgument", "Arguments must be real.");
                }
                continue;
            }
            /* real now (an indexed result drops zero imaginary parts);
               x(k) - 2*pi*M with M the running sum of whole turns */
            z[idx[0]].im = 0.0;
            {
                double prev = z[idx[0]].re;
                for (j = 1; j < nf; j++) {
                    double cur = z[idx[j]].re, dp = cur - prev;
                    if (fabs(dp) >= cut) {
                        double t = dp / (2.0 * M_PI);
                        M += isfinite(t) ? (t < 0 ? -floor(-t + 0.5) : floor(t + 0.5)) : t;
                    }
                    prev = cur;
                    z[idx[j]].re = cur - 2.0 * M_PI * M;
                    z[idx[j]].im = 0.0;
                }
            }
        }
    }
    if (x->cls == MRT_DOUBLE) {
        y = zval(c, z, cx, x->nd, x->dim);
    } else {
        mrt_val *d = zval(c, z, 0, x->nd, x->dim);
        if (d) {
            if (mrt__convert(c, d, x->cls, 0, &y)) {
                y = NULL;
            }
            mrt_free(d);
        }
    }
    free(z);
    free(idx);
    return mrt__ret(out, y);
}

/* ---- cross / dot --------------------------------------------------------------------- */
int mrt_bi_cross(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a = in[0], *b = in[1];
    mrt_z *az = NULL, *bz = NULL, *r = NULL;
    int acx, bcx, cx, dim = -1, k;
    mrt_int st, len, outer, i, o;
    mrt_val *y;
    MRT_ARGS(2, 3, 1);
    if (!numeric_in(a) || !numeric_in(b)) {
        return undefined(c, "cross", numeric_in(a) ? b : a);
    }
    if (nin == 3) {
        if (dim_arg(c, in[2], &dim)) {
            return MRT_ERR;
        }
    }
    if (!mrt_same_size(a, b)) {
        if (nin == 2 && mrt_is_vector(a) && mrt_is_vector(b) && a->n == 3 && b->n == 3) {
            /* vectors of length 3 in different orientations */
        } else {
            return mrt_error(c, "MATLAB:cross:InputSizeMismatch", "A and B must be of the same size.");
        }
    }
    if (dim < 0) {
        if (mrt_is_vector(a) && a->n == 3) {
            dim = first_nonsingleton(a);
        } else {
            for (k = 0; k < a->nd; k++) {
                if (a->dim[k] == 3) {
                    dim = k;
                    break;
                }
            }
        }
    }
    if (dim < 0 || dim >= a->nd || a->dim[dim] != 3) {
        return mrt_error(c, "MATLAB:cross:InvalidDimAorBForCrossProd",
                         "A and B must be of length 3 in the dimension in which the cross product is taken.");
    }
    if (getz(c, "cross", a, &az, &acx) || getz(c, "cross", b, &bz, &bcx)) {
        free(az);
        return MRT_ERR;
    }
    cx = acx || bcx;
    r = (mrt_z *)xcalloc(c, (size_t)a->n + 1, sizeof(mrt_z));
    if (!r) {
        free(az);
        free(bz);
        return MRT_ERR;
    }
    along(a, dim, &st, &len, &outer);
    if (b->dim[0] != a->dim[0]) {
        /* vector case: b in another orientation, same element order */
        st = 1;
        outer = 1;
    }
    for (o = 0; o < outer; o++) {
        for (i = 0; i < st; i++) {
            mrt_int i1 = i + o * st * 3, i2 = i1 + st, i3 = i2 + st;
            mrt_int j1 = (b->dim[0] != a->dim[0]) ? 0 : i1, j2 = (b->dim[0] != a->dim[0]) ? 1 : i2,
                    j3 = (b->dim[0] != a->dim[0]) ? 2 : i3;
            r[i1] = zsub(zmul(az[i2], acx, bz[j3], bcx), zmul(az[i3], acx, bz[j2], bcx), cx);
            r[i2] = zsub(zmul(az[i3], acx, bz[j1], bcx), zmul(az[i1], acx, bz[j3], bcx), cx);
            r[i3] = zsub(zmul(az[i1], acx, bz[j2], bcx), zmul(az[i2], acx, bz[j1], bcx), cx);
        }
    }
    y = zval(c, r, cx, a->nd, a->dim);
    free(az);
    free(bz);
    free(r);
    return mrt__ret(out, y);
}

int mrt_bi_dot(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *a = in[0], *b = in[1], *ac = NULL, *p = NULL, *args[2], *ra = NULL, *rb = NULL;
    int rc;
    MRT_ARGS(2, 3, 1);
    if (!numeric_in(a) || !numeric_in(b)) {
        return undefined(c, "dot", numeric_in(a) ? b : a);
    }
    if (nin == 2 && mrt_is_vector(a) && mrt_is_vector(b) && a->n == b->n && !mrt_same_size(a, b)) {
        /* vectors in different orientations: columns */
        mrt_int d[2];
        d[0] = a->n;
        d[1] = 1;
        ra = mrt_copy(c, a);
        rb = mrt_copy(c, b);
        if (!ra || !rb) {
            mrt_free(ra);
            mrt_free(rb);
            return MRT_ERR;
        }
        ra->nd = rb->nd = 2;
        ra->dim[0] = rb->dim[0] = d[0];
        ra->dim[1] = rb->dim[1] = d[1];
        a = ra;
        b = rb;
    } else if (!mrt_same_size(a, b)) {
        return mrt_error(c, "MATLAB:dot:InputSizeMismatch", "A and B must be same size.");
    }
    if (a->cls == MRT_DOUBLE && a->cplx) {
        if (call1(c, "conj", &ac, 1, a, NULL)) {
            mrt_free(ra);
            mrt_free(rb);
            return MRT_ERR;
        }
    } else {
        ac = mrt_ref(a);
    }
    rc = call1(c, "times", &p, 2, ac, b);
    mrt_free(ac);
    mrt_free(ra);
    mrt_free(rb);
    if (rc) {
        return MRT_ERR;
    }
    args[0] = p;
    if (nin == 3) {
        args[1] = in[2];
        rc = mrt_call(c, "sum", 1, out, 2, args);
    } else if (mrt_is_vector(p)) {
        rc = mrt_call(c, "sum", 1, out, 1, args);
    } else {
        rc = mrt_call(c, "sum", 1, out, 1, args);
    }
    mrt_free(p);
    return rc;
}
