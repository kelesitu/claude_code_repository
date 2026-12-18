/*
 * mrt_quadgk.c - quadgk as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_quadgk.m in C,
 * operation for operation: every element is computed with the same
 * expression in the same order (x.^2 as x*x, sums from the first element,
 * the dgemm calls of mtimes), so the results are the bits the converted
 * library file gives. The work arrays are made once per call and grow
 * with the number of subintervals; the argument of the function is
 * refilled in place while the function keeps no reference to it.
 *
 * Inputs the C code does not take run the library file instead, before
 * the first function call: limits that are not real double scalars or
 * are NaN, option names that are not char rows of the four names, option
 * values that are not real double (scalars, but for Waypoints), an odd
 * option count, waypoints that are not finite or make the mapped
 * interval complex, more than two outputs. A function value that is not
 * a real double row of the argument's size runs the library file from
 * the start (the random stream is put back as it was; other side effects
 * of the calls made so far happen again).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include "mrt_lapack.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define LIB() mrt__lib_call(c, "quadgk", "ipcl_quadgk", nout, out, nin, in)
#define NN 15   /* nodes per subinterval */

/* pnodes, pwt, pwt7 and the middle weight of the library file */
static const double PNODES[7] = { 0.2077849550078985, 0.4058451513773972, 0.5860872354676911,
                                  0.7415311855993944, 0.8648644233597691, 0.9491079123427585,
                                  0.9914553711208126 };
static const double PWT[7] = { 0.2044329400752989, 0.1903505780647854, 0.1690047266392679,
                               0.1406532597155259, 0.1047900103222502, 0.06309209262997855,
                               0.02293532201052922 };
static const double PWT7[8] = { 0, 0.1294849661688697, 0, 0.2797053914892767, 0,
                                0.3818300505051189, 0, 0.4179591836734694 };
static const double WMID = 0.2094821410847278;

/* NODES = [-pnodes(end:-1:1); 0; pnodes], WT = [pwt(end:-1:1), wmid, pwt],
   EWT = WT - [pwt7, pwt7(end-1:-1:1)] */
static void qgk_rule(double *nodes, double *wt, double *ewt)
{
    int i;
    for (i = 0; i < 7; i++) {
        nodes[i] = -PNODES[6 - i];
        nodes[8 + i] = PNODES[i];
        wt[i] = PWT[6 - i];
        wt[8 + i] = PWT[i];
    }
    nodes[7] = 0.0;
    wt[7] = WMID;
    for (i = 0; i < 8; i++) {
        ewt[i] = wt[i] - PWT7[i];
    }
    for (i = 0; i < 7; i++) {
        ewt[8 + i] = wt[8 + i] - PWT7[6 - i];
    }
}

static int real_scalar(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx && v->n == 1;
}

/* strcmpi(v, s) for an ASCII name s: 1 only for a char row that matches
   (anything else runs the library file, which decides) */
static int name_is(const mrt_val *v, const char *s)
{
    mrt_int k, n = (mrt_int)strlen(s);
    if (v->cls != MRT_CHAR || v->nd != 2 || v->dim[0] != 1 || v->n != n) {
        return 0;
    }
    for (k = 0; k < n; k++) {
        int a = mrt_ch(v)[k], b = (unsigned char)s[k];
        if (a > 127) {
            return 0;
        }
        if (a >= 'A' && a <= 'Z') {
            a += 'a' - 'A';
        }
        if (b >= 'A' && b <= 'Z') {
            b += 'a' - 'A';
        }
        if (a != b) {
            return 0;
        }
    }
    return 1;
}

/* sqrt of a real double >= 0 as the runtime gives it (sqrt(-0) is +0) */
static double rsqrt(double x)
{
    return x == 0.0 ? 0.0 : sqrt(x);
}

/* C = A (m-by-k) * B (k-by-n): mtimes' dgemm call for real double matrices */
static void mm(mrt_lint m, mrt_lint n, mrt_lint k, const double *A, const double *B, double *C)
{
    double one = 1.0, zero = 0.0;
    if (m > 0 && n > 0 && k > 0) {
        MRT_F77(dgemm)("N", "N", &m, &n, &k, &one, (double *)A, &m, (double *)B, &k, &zero, C, &m MRT_SL2);
    }
}

static int qgk_warn(mrt_ctx *c, const char *id, const char *msg)
{
    mrt_val *A[2], *o = NULL;
    int rc = MRT_ERR;
    A[0] = mrt_str(c, id);
    A[1] = mrt_str(c, msg);
    if (A[0] && A[1]) {
        rc = mrt_g_bi(c, mrt_bi_warning, 0, &o, 2, A);
        mrt_free(o);
    }
    mrt_free(A[0]);
    mrt_free(A[1]);
    return rc ? MRT_ERR : 0;
}

/* the work arrays, for cap subintervals */
typedef struct {
    mrt_int cap;
    double *subs, *nsubs;      /* 2-by-cap */
    double *mid, *hh, *qs, *es; /* cap */
    double *x, *u, *fx;        /* NN-by-cap */
} qgk_work;

static void work_free(qgk_work *w)
{
    free(w->subs);
    free(w->nsubs);
    free(w->mid);
    free(w->hh);
    free(w->qs);
    free(w->es);
    free(w->x);
    free(w->u);
    free(w->fx);
}

static int grow(double **p, size_t n)
{
    double *q = (double *)realloc(*p, n * sizeof(double));
    if (!q) {
        return 1;
    }
    *p = q;
    return 0;
}

/* room for m subintervals (the contents are kept) */
static int work_room(mrt_ctx *c, qgk_work *w, mrt_int m)
{
    size_t cap;
    if (m <= w->cap) {
        return 0;
    }
    cap = (size_t)(w->cap > 0 ? 2 * w->cap : 16);
    while (cap < (size_t)m) {
        cap *= 2;
    }
    if (grow(&w->subs, 2 * cap) || grow(&w->nsubs, 2 * cap) || grow(&w->mid, cap) || grow(&w->hh, cap) ||
        grow(&w->qs, cap) || grow(&w->es, cap) || grow(&w->x, NN * cap) || grow(&w->u, NN * cap) ||
        grow(&w->fx, NN * cap)) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    w->cap = (mrt_int)cap;
    return 0;
}

/* [x, pathlen] = qgk_split(t, 10) of the library file; *x is malloc'd */
static int qgk_split(mrt_ctx *c, const double *t, mrt_int L, double **xo, mrt_int *no, double *pathlen)
{
    double pl = t[L - 1] - t[0], *x;
    mrt_int i, p, n = 0, extra = 0;
    double udelta = 0.0;
    if (pl > 0) {
        udelta = 10.0 / pl;
        for (i = 0; i + 1 < L; i++) {
            double nnew = ceil(fabs(t[i + 1] - t[i]) * udelta) - 1.0;
            if (nnew > 0) {
                extra += (mrt_int)nnew;
            }
        }
    }
    x = (double *)malloc((size_t)(L + extra + 1) * sizeof(double));
    if (!x) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (i = 0; i + 1 < L; i++) {
        x[n++] = t[i];
        if (pl > 0) {
            double nnj = ceil(fabs(t[i + 1] - t[i]) * udelta) - 1.0;
            if (nnj > 0) {
                /* newpts = x(k) + (1:nnj) ./ (nnj + 1) * (x(k + 1) - x(k)) */
                double d = t[i + 1] - t[i], den = nnj + 1.0;
                mrt_int cnt = (mrt_int)nnj;
                for (p = 1; p <= cnt; p++) {
                    x[n++] = t[i] + ((double)p / den) * d;
                }
            }
        }
    }
    x[n++] = t[L - 1];
    /* x(abs(diff(x)) == 0) = [] */
    {
        mrt_int j = 0;
        for (i = 0; i < n; i++) {
            if (i + 1 < n && fabs(x[i + 1] - x[i]) == 0) {
                continue;
            }
            x[j++] = x[i];
        }
        n = j;
    }
    if (n == 1) {
        x[1] = x[0];
        n = 2;
    }
    *xo = x;
    *no = n;
    *pathlen = pl;
    return 0;
}

/* the integration loop: 0, MRT_ERR, or MRT_LIB (a function value the C
   code does not take) */
static int qgk_loop(mrt_ctx *c, mrt_val *fcn, int ptype, double A, double B, double rtol, double atol,
                    double maxic, const double *tx, mrt_int ntx, double pathlen, double *qo, double *eo)
{
    double NODES[NN], WT[NN], EWT[NN];
    qgk_work w;
    mrt_val *xb = NULL;
    mrt_int m = ntx - 1, j, i;
    double q = 0.0, errbnd = 0.0, q_ok = 0.0, err_ok = 0.0;
    int firsteval = 1, rc = 0;
    const double eps100 = 100.0 * DBL_EPSILON;

    qgk_rule(NODES, WT, EWT);
    memset(&w, 0, sizeof w);
    if (work_room(c, &w, m)) {
        return MRT_ERR;
    }
    /* subs = [tinterval(1:end - 1); tinterval(2:end)] */
    for (j = 0; j < m; j++) {
        w.subs[2 * j] = tx[j];
        w.subs[2 * j + 1] = tx[j + 1];
    }
    for (;;) {
        mrt_int N = NN * m, nconv = 0, r;
        double *x = w.x, *u = w.u, *tt, *y, sq, tol, lim, s;
        mrt_val *A2[2], *yv = NULL;
        /* midpt = sum(subs) / 2; halfh = diff(subs) / 2 */
        for (j = 0; j < m; j++) {
            w.mid[j] = (w.subs[2 * j] + w.subs[2 * j + 1]) / 2.0;
            w.hh[j] = (w.subs[2 * j + 1] - w.subs[2 * j]) / 2.0;
        }
        /* x = NODES * halfh + midpt. A scalar halfh: times. Else mtimes'
           dgemm with an inner dimension of 1, which gives each element as
           one product added to the zero it starts from (0 + -0 is +0) */
        if (m == 1) {
            for (i = 0; i < NN; i++) {
                x[i] = NODES[i] * w.hh[0] + w.mid[0];
            }
        } else {
            for (j = 0; j < m; j++) {
                double hj = w.hh[j], mj = w.mid[j];
                for (i = 0; i < NN; i++) {
                    x[i + NN * j] = (0.0 + NODES[i] * hj) + mj;
                }
            }
        }
        /* the argument value tt (refilled while only we hold it) */
        if (!(xb && xb->refs == 1 && xb->n == N)) {
            mrt_free(xb);
            xb = mrt_new2(c, MRT_DOUBLE, 0, 1, N);
            if (!xb) {
                rc = MRT_ERR;
                break;
            }
        }
        tt = mrt_re(xb);
        if (ptype == 1) {
            double c1 = 0.25 * (B - A), c2 = 0.5 * (B + A);
            for (i = 0; i < N; i++) {
                tt[i] = c1 * x[i] * (3.0 - x[i] * x[i]) + c2;
            }
        } else if (ptype == 2) {
            for (i = 0; i < N; i++) {
                u[i] = x[i] / (1.0 - x[i]);
                tt[i] = A + u[i] * u[i];
            }
        } else if (ptype == 3) {
            for (i = 0; i < N; i++) {
                u[i] = x[i] / (1.0 + x[i]);
                tt[i] = B - u[i] * u[i];
            }
        } else {
            for (i = 0; i < N; i++) {
                tt[i] = x[i] / (1.0 - x[i] * x[i]);
            }
        }
        if (!firsteval) {
            /* any(abs(diff(tt)) <= 100 * eps * max(ax(1:end - 1), ax(2:end))) */
            int hit = 0;
            for (i = 0; i + 1 < N; i++) {
                double d = fabs(tt[i + 1] - tt[i]), a0 = fabs(tt[i]), a1 = fabs(tt[i + 1]);
                /* max(a0, a1) as mrt_k_max (a NaN is ignored) */
                double mx = isnan(a0) ? a1 : (isnan(a1) ? a0 : (a0 >= a1 ? a0 : a1));
                if (d <= eps100 * mx) {
                    hit = 1;
                    break;
                }
            }
            if (hit) {
                rc = qgk_warn(c, "MATLAB:quadgk:MinStepSize", "Minimum step size reached; singularity possible.");
                break;
            }
        }
        firsteval = 0;
        /* y = feval(FUN, tt) */
        A2[0] = fcn;
        A2[1] = xb;
        if (mrt_g_bi(c, mrt_bi_feval, 1, &yv, 2, A2)) {
            rc = MRT_ERR;
            break;
        }
        if (!yv || yv->cls != MRT_DOUBLE || yv->cplx || yv->nd != 2 || yv->dim[0] != 1 || yv->dim[1] != N) {
            mrt_free(yv);
            rc = MRT_LIB;
            break;
        }
        y = mrt_re(yv);
        if (ptype == 1) {
            double c3 = 0.75 * (B - A);
            for (i = 0; i < N; i++) {
                w.fx[i] = c3 * y[i] * (1.0 - x[i] * x[i]);
            }
        } else if (ptype == 2) {
            for (i = 0; i < N; i++) {
                double d = 1.0 - x[i];
                w.fx[i] = 2.0 * u[i] * y[i] / (d * d);
            }
        } else if (ptype == 3) {
            for (i = 0; i < N; i++) {
                double d = 1.0 + x[i];
                w.fx[i] = -2.0 * u[i] * y[i] / (d * d);
            }
        } else {
            for (i = 0; i < N; i++) {
                double d = 1.0 - x[i] * x[i];
                w.fx[i] = y[i] * (1.0 + x[i] * x[i]) / (d * d);
            }
        }
        mrt_free(yv);
        /* qsubs = (WT * fx) .* halfh; errsubs = (EWT * fx) .* halfh */
        mm(1, m, NN, WT, w.fx, w.qs);
        mm(1, m, NN, EWT, w.fx, w.es);
        for (j = 0; j < m; j++) {
            w.qs[j] = w.qs[j] * w.hh[j];
            w.es[j] = w.es[j] * w.hh[j];
        }
        /* q = sum(qsubs) + q_ok; tol = max(atol, rtol * abs(q)) */
        sq = w.qs[0];
        for (j = 1; j < m; j++) {
            sq += w.qs[j];
        }
        q = sq + q_ok;
        tol = mrt_k_max(atol, rtol * fabs(q));
        /* ndx = find(abs(errsubs) <= (2 * tol / pathlen) * abs(halfh));
           err_ok = err_ok + sum(errsubs(ndx)); q_ok = q_ok + sum(qsubs(ndx)) */
        lim = 2.0 * tol / pathlen;
        {
            double se = 0.0, sqk = 0.0;
            for (j = 0; j < m; j++) {
                if (fabs(w.es[j]) <= lim * fabs(w.hh[j])) {
                    if (nconv == 0) {
                        se = w.es[j];
                        sqk = w.qs[j];
                    } else {
                        se += w.es[j];
                        sqk += w.qs[j];
                    }
                    nconv++;
                }
            }
            err_ok = err_ok + se;
            /* subs(:, ndx) = []; errsubs(ndx) = []; midpt(ndx) = [] */
            r = 0;
            for (j = 0; j < m; j++) {
                if (fabs(w.es[j]) <= lim * fabs(w.hh[j])) {
                    continue;
                }
                w.subs[2 * r] = w.subs[2 * j];
                w.subs[2 * r + 1] = w.subs[2 * j + 1];
                w.es[r] = w.es[j];
                w.mid[r] = w.mid[j];
                r++;
            }
            q_ok = q_ok + sqk;
        }
        /* errbnd = abs(err_ok) + sum(abs(errsubs)) */
        s = 0.0;
        for (j = 0; j < r; j++) {
            if (j == 0) {
                s = fabs(w.es[0]);
            } else {
                s += fabs(w.es[j]);
            }
        }
        errbnd = fabs(err_ok) + s;
        if (!(isfinite(q) && isfinite(errbnd))) {
            rc = qgk_warn(c, "MATLAB:quadgk:NonFiniteValue", "Infinite or Not-a-Number value encountered.");
            break;
        }
        if (r == 0 || errbnd <= tol) {
            break;
        }
        if (2.0 * (double)r > maxic) {
            rc = qgk_warn(c, "MATLAB:quadgk:MaxIntervalCountReached",
                          "Reached the limit on the maximum number of intervals in use.");
            break;
        }
        /* subs = reshape([subs(1, :); midpt; midpt; subs(2, :)], 2, []) */
        if (work_room(c, &w, 2 * r)) {
            rc = MRT_ERR;
            break;
        }
        for (j = 0; j < r; j++) {
            w.nsubs[4 * j] = w.subs[2 * j];
            w.nsubs[4 * j + 1] = w.mid[j];
            w.nsubs[4 * j + 2] = w.mid[j];
            w.nsubs[4 * j + 3] = w.subs[2 * j + 1];
        }
        {
            double *t = w.subs;
            w.subs = w.nsubs;
            w.nsubs = t;
        }
        m = 2 * r;
    }
    mrt_free(xb);
    work_free(&w);
    *qo = q;
    *eo = errbnd;
    return rc;
}

int mrt_bi_quadgk(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double A, B, rtol = 1e-6, atol = 1e-10, maxic = 650.0, q = 0.0, errbnd = 0.0, pathlen = 0.0;
    const mrt_val *wpv = NULL;
    mrt_int nwp = 0, L, i, ntx = 0;
    double *iv = NULL, *ti, *tx = NULL;
    int ptype, k, rc;
    mrt_rng_mark mark;

    if (nin < 3 || nout > 2) {
        return LIB();
    }
    /* the options: those the C code does not take (and the errors of the
       library file) go to the library file now */
    for (k = 3; k < nin; k += 2) {
        const mrt_val *nm = in[k], *val;
        if (k + 1 >= nin) {
            return LIB();
        }
        val = in[k + 1];
        if (name_is(nm, "RelTol")) {
            if (!real_scalar(val)) {
                return LIB();
            }
            rtol = mrt_re(val)[0];
        } else if (name_is(nm, "AbsTol")) {
            if (!real_scalar(val)) {
                return LIB();
            }
            atol = mrt_re(val)[0];
        } else if (name_is(nm, "MaxIntervalCount")) {
            if (!real_scalar(val)) {
                return LIB();
            }
            maxic = mrt_re(val)[0];
        } else if (name_is(nm, "Waypoints")) {
            if (val->cls != MRT_DOUBLE || val->cplx) {
                return LIB();
            }
            wpv = val;
        } else {
            return LIB();
        }
    }
    if (!real_scalar(in[1]) || !real_scalar(in[2])) {
        return LIB();
    }
    A = mrt_re(in[1])[0];
    B = mrt_re(in[2])[0];
    if (isnan(A) || isnan(B)) {
        return LIB();
    }
    nwp = wpv ? wpv->n : 0;
    for (i = 0; i < nwp; i++) {
        if (!isfinite(mrt_re(wpv)[i])) {
            return LIB();
        }
    }
    if (A == B) {
        /* q = 0; errbnd = 0 (the interval map before it has no effect) */
        goto result;
    }
    if (isfinite(A) && isfinite(B)) {
        ptype = 1;
    } else if (isfinite(A) && isinf(B)) {
        ptype = 2;
    } else if (isinf(A) && isfinite(B)) {
        ptype = 3;
    } else {
        ptype = 4;
    }
    /* interval = [A, wp, B] and tinterval */
    L = nwp + 2;
    iv = (double *)malloc((size_t)(2 * L) * sizeof(double));
    if (!iv) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    ti = iv + L;
    iv[0] = A;
    for (i = 0; i < nwp; i++) {
        iv[1 + i] = mrt_re(wpv)[i];
    }
    iv[L - 1] = B;
    if (ptype == 1) {
        if (nwp == 0) {
            ti[0] = -1.0;
            ti[1] = 1.0;
        } else {
            /* 2 * sin(asin((A + B - 2 * interval) / (A - B)) / 3); a
               complex asin runs the library file */
            double ab = A + B, amb = A - B;
            for (i = 0; i < L; i++) {
                double arg = (ab - 2.0 * iv[i]) / amb;
                if (!(fabs(arg) <= 1.0)) {
                    free(iv);
                    return LIB();
                }
                ti[i] = 2.0 * mrt_fd_sin(mrt_fd_asin(arg) / 3.0);
            }
            ti[0] = -1.0;
            ti[L - 1] = 1.0;
        }
    } else if (ptype == 2) {
        for (i = 0; i < L; i++) {
            double d = iv[i] - A, s;
            if (!(d >= 0.0)) {
                free(iv);
                return LIB();
            }
            s = rsqrt(d);
            ti[i] = s / (1.0 + s);
        }
        ti[0] = 0.0;
        ti[L - 1] = 1.0;
    } else if (ptype == 3) {
        for (i = 0; i < L; i++) {
            double d = B - iv[i], s;
            if (!(d >= 0.0)) {
                free(iv);
                return LIB();
            }
            s = -rsqrt(d);
            ti[i] = s / (1.0 - s);
        }
        ti[0] = -1.0;
        ti[L - 1] = 0.0;
    } else {
        for (i = 0; i < L; i++) {
            double v = iv[i];
            ti[i] = 2.0 * v / (1.0 + sqrt(1.0 + 4.0 * (v * v)));
        }
        ti[0] = -1.0;
        ti[L - 1] = 1.0;
    }
    if (qgk_split(c, ti, L, &tx, &ntx, &pathlen)) {
        free(iv);
        return MRT_ERR;
    }
    free(iv);
    if (pathlen == 0) {
        free(tx);
        goto result;
    }
    if (mrt__rng_mark(c, &mark)) {
        free(tx);
        return MRT_ERR;
    }
    rc = qgk_loop(c, in[0], ptype, A, B, rtol, atol, maxic, tx, ntx, pathlen, &q, &errbnd);
    free(tx);
    /* MRT_LIB: from the start in the library file, with the random
       stream as it was */
    mrt__rng_back(c, &mark, rc == MRT_LIB);
    if (rc == MRT_LIB) {
        return LIB();
    }
    if (rc) {
        return MRT_ERR;
    }
result:
    out[0] = mrt_scalar(c, q);
    if (!out[0]) {
        return MRT_ERR;
    }
    if (nout > 1) {
        out[1] = mrt_scalar(c, errbnd);
        if (!out[1]) {
            mrt_free(out[0]);
            out[0] = NULL;
            return MRT_ERR;
        }
    }
    return 0;
}
