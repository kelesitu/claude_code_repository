/*
 * mrt_optim.c - fminsearch, fzero and fminbnd as builtins.
 *
 * The steps of the library files matlab/faz1/kutuphane/ipcl_fminsearch.m,
 * ipcl_fzero.m and ipcl_fminbnd.m in C, operation for operation, so the
 * results are the bits of the converted library files; the work data is
 * in C arrays and the argument of the objective is refilled in place
 * while the objective keeps no reference to it.
 *
 * Inputs the C code does not take (a start point or an option that is
 * not real double, ...) and inputs the library file rejects before its
 * first function call run the library file instead. A function value
 * that is not a real double scalar runs the library file from the start
 * (the random stream is put back as it was; other side effects of the
 * calls made so far happen again).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    mrt_ctx *c;
    mrt_val *fcn;
    const mrt_val *shape;   /* x0: the argument has its size */
    mrt_val *xb;
} opt_call;

/* f(x) with x the column xs[0..n-1] in the shape of x0: 0, MRT_ERR, or
   MRT_LIB when the value is not a real double scalar */
static int opt_eval(opt_call *k, const double *xs, double *fx)
{
    mrt_val *A[2], *r = NULL;
    if (!k->xb || k->xb->refs != 1) {
        mrt_free(k->xb);
        k->xb = mrt_new(k->c, MRT_DOUBLE, 0, k->shape->nd, k->shape->dim);
        if (!k->xb) {
            return MRT_ERR;
        }
    }
    memcpy(mrt_re(k->xb), xs, (size_t)k->xb->n * sizeof(double));
    A[0] = k->fcn;
    A[1] = k->xb;
    if (mrt_g_bi(k->c, mrt_bi_feval, 1, &r, 2, A)) {
        return MRT_ERR;
    }
    if (!r || r->cls != MRT_DOUBLE || r->cplx || r->n != 1) {
        mrt_free(r);
        return MRT_LIB;
    }
    *fx = mrt_re(r)[0];
    mrt_free(r);
    return 0;
}

/* f(x) for a scalar x: 0, MRT_ERR, or MRT_LIB when the value is not a
   real double scalar */
static int sc_eval(opt_call *k, double x, double *fx)
{
    mrt_val *A[2], *r = NULL;
    if (k->xb && k->xb->refs == 1) {
        mrt_re(k->xb)[0] = x;
    } else {
        mrt_free(k->xb);
        k->xb = mrt_scalar(k->c, x);
        if (!k->xb) {
            return MRT_ERR;
        }
    }
    A[0] = k->fcn;
    A[1] = k->xb;
    if (mrt_g_bi(k->c, mrt_bi_feval, 1, &r, 2, A)) {
        return MRT_ERR;
    }
    if (!r || r->cls != MRT_DOUBLE || r->cplx || r->n != 1) {
        mrt_free(r);
        return MRT_LIB;
    }
    *fx = mrt_re(r)[0];
    mrt_free(r);
    return 0;
}

/* a real double scalar option (char: the default too when chr): 0, 1 (not one) */
static int opt_num(const mrt_val *o, const char *name, double def, int chr, double *x)
{
    const mrt_val *v = mrt__opt_get(o, name);
    if (!v || (chr && v->cls == MRT_CHAR)) {
        *x = def;
        return 0;
    }
    if (v->cls != MRT_DOUBLE || v->cplx || v->n != 1) {
        return 1;
    }
    *x = mrt_re(v)[0];
    return 0;
}

/* max(v) of a real vector: NaN only if every element is NaN */
static double vmax(const double *v, mrt_int n, mrt_int st)
{
    double m = NAN;
    mrt_int i;
    for (i = 0; i < n; i++) {
        double x = v[i * st];
        if (!isnan(x) && (isnan(m) || x > m)) {
            m = x;
        }
    }
    return m;
}

/* [fv, jj] = sort(fv); v = v(:, jj): ascending, NaN last, equal values
   in their order */
static void simplex_sort(double *fv, double *v, mrt_int n, mrt_int m, double *tmp)
{
    mrt_int i, j;
    for (i = 1; i < m; i++) {
        double f = fv[i];
        memcpy(tmp, v + i * n, (size_t)n * sizeof(double));
        j = i;
        /* f goes before fv[j - 1] when it is smaller (NaN: never) or
           fv[j - 1] is NaN and f is not */
        while (j > 0 && (isnan(fv[j - 1]) ? !isnan(f) : f < fv[j - 1])) {
            fv[j] = fv[j - 1];
            memcpy(v + j * n, v + (j - 1) * n, (size_t)n * sizeof(double));
            j--;
        }
        fv[j] = f;
        memcpy(v + j * n, tmp, (size_t)n * sizeof(double));
    }
}

/* the output structure: the counts (nc of them) named first, then
   algorithm and message '' */
static mrt_val *out_struct(mrt_ctx *c, int nc, const char *const *names, const double *cnt, const char *alg)
{
    mrt_int d[2] = { 1, 1 };
    mrt_val *s = mrt_new_struct(c, 2, d, nc + 2, names), *f[5];
    int k, nf = nc + 2;
    if (!s) {
        return NULL;
    }
    for (k = 0; k < nc; k++) {
        f[k] = mrt_scalar(c, cnt[k]);
    }
    f[nc] = mrt_str(c, alg);
    f[nc + 1] = mrt_str(c, "");
    for (k = 0; k < nf; k++) {
        if (!f[k]) {
            for (k = 0; k < nf; k++) {
                mrt_free(f[k]);
            }
            mrt_free(s);
            return NULL;
        }
    }
    for (k = 0; k < nf; k++) {
        mrt_cells(s)[k] = f[k];
    }
    return s;
}

static mrt_val *output_struct(mrt_ctx *c, double iter, double fevals)
{
    static const char *const names[] = { "iterations", "funcCount", "algorithm", "message" };
    double cnt[2];
    cnt[0] = iter;
    cnt[1] = fevals;
    return out_struct(c, 2, names, cnt, "Nelder-Mead simplex direct search");
}

/* out[0..3] = x, f, flag, output (as many as asked; at least x) */
static int ret4(mrt_ctx *c, int nout, mrt_val **out, double x, double f, double flag, mrt_val *o)
{
    int j, rc = 0;
    if (!(out[0] = mrt_scalar(c, x))) {
        rc = MRT_ERR;
    }
    if (!rc && nout >= 2 && !(out[1] = mrt_scalar(c, f))) {
        rc = MRT_ERR;
    }
    if (!rc && nout >= 3 && !(out[2] = mrt_scalar(c, flag))) {
        rc = MRT_ERR;
    }
    if (!rc && nout >= 4) {
        if (o) {
            out[3] = o;
            o = NULL;
        } else {
            rc = MRT_ERR;
        }
    }
    mrt_free(o);
    if (rc) {
        for (j = 0; j < nout && j < 4; j++) {
            mrt_free(out[j]);
            out[j] = NULL;
        }
    }
    return rc;
}

int mrt_bi_fminsearch(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    static const double rho = 1, chi = 2, psi = 0.5, sigma = 0.5;
    static const double usual_delta = 0.05, zero_term_delta = 0.00025;
    const mrt_val *x0, *opt;
    mrt_int n, i, j;
    double tolx, tolf, maxfun, maxiter, itercount, func_evals, f1, f2;
    double *mem, *v, *fv, *xbar, *xr, *xe, *y, *tmp;
    opt_call k;
    mrt_rng_mark mark;
    int rc = 0;
    if (nin < 2 || nin > 3 || nout > 4) {
        return mrt__lib_call(c, "fminsearch", "ipcl_fminsearch", nout, out, nin, in);
    }
    x0 = in[1];
    opt = nin > 2 ? in[2] : mrt_empty();
    if (x0->cls != MRT_DOUBLE || x0->cplx || x0->n == 0) {
        return mrt__lib_call(c, "fminsearch", "ipcl_fminsearch", nout, out, nin, in);
    }
    n = x0->n;
    if (opt_num(opt, "TolX", 1e-4, 0, &tolx) || opt_num(opt, "TolFun", 1e-4, 0, &tolf) ||
        opt_num(opt, "MaxFunEvals", 200.0 * (double)n, 1, &maxfun) ||
        opt_num(opt, "MaxIter", 200.0 * (double)n, 1, &maxiter)) {
        return mrt__lib_call(c, "fminsearch", "ipcl_fminsearch", nout, out, nin, in);
    }
    /* v (n-by-n+1), fv, xbar, xr, xe, y, tmp */
    mem = (double *)calloc((size_t)n * (size_t)(n + 1) + (size_t)(n + 1) + 5 * (size_t)n, sizeof(double));
    if (!mem) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (mrt__rng_mark(c, &mark)) {
        free(mem);
        return MRT_ERR;
    }
    v = mem;
    fv = v + (size_t)n * (size_t)(n + 1);
    xbar = fv + n + 1;
    xr = xbar + n;
    xe = xr + n;
    y = xe + n;
    tmp = y + n;
    k.c = c;
    k.fcn = in[0];
    k.shape = x0;
    k.xb = NULL;

    memcpy(v, mrt_re(x0), (size_t)n * sizeof(double));
    if ((rc = opt_eval(&k, v, &fv[0])) != 0) {
        goto done;
    }
    for (j = 0; j < n; j++) {
        memcpy(y, v, (size_t)n * sizeof(double));
        if (y[j] != 0) {
            y[j] = (1 + usual_delta) * y[j];
        } else {
            y[j] = zero_term_delta;
        }
        memcpy(v + (j + 1) * n, y, (size_t)n * sizeof(double));
        if ((rc = opt_eval(&k, y, &fv[j + 1])) != 0) {
            goto done;
        }
    }
    simplex_sort(fv, v, n, n + 1, tmp);
    itercount = 1;
    func_evals = (double)(n + 1);
    while (func_evals < maxfun && itercount < maxiter) {
        double *vend = v + n * n, m1, m2;
        /* max(abs(fv(1) - fv(2:n+1))) and max(max(abs(v(:, 2:n+1) - v(:, 1)))) */
        for (j = 0; j < n; j++) {
            tmp[j] = fabs(fv[0] - fv[j + 1]);
        }
        m1 = vmax(tmp, n, 1);
        m2 = NAN;
        for (j = 1; j <= n; j++) {
            for (i = 0; i < n; i++) {
                tmp[i] = fabs(v[j * n + i] - v[i]);
            }
            f1 = vmax(tmp, n, 1);
            if (!isnan(f1) && (isnan(m2) || f1 > m2)) {
                m2 = f1;
            }
        }
        if (m1 <= mrt_k_max(tolf, 10 * mrt_k_eps(fv[0])) && m2 <= mrt_k_max(tolx, 10 * mrt_k_eps(vmax(v, n, 1)))) {
            break;
        }
        /* xbar = sum(v(:, 1:n), 2) / n */
        for (i = 0; i < n; i++) {
            double s = v[i];
            for (j = 1; j < n; j++) {
                s += v[j * n + i];
            }
            xbar[i] = s / (double)n;
        }
        for (i = 0; i < n; i++) {
            xr[i] = (1 + rho) * xbar[i] - rho * vend[i];
        }
        if ((rc = opt_eval(&k, xr, &f1)) != 0) {
            goto done;
        }
        func_evals = func_evals + 1;
        if (f1 < fv[0]) {
            for (i = 0; i < n; i++) {
                xe[i] = (1 + rho * chi) * xbar[i] - rho * chi * vend[i];
            }
            if ((rc = opt_eval(&k, xe, &f2)) != 0) {
                goto done;
            }
            func_evals = func_evals + 1;
            if (f2 < f1) {
                memcpy(vend, xe, (size_t)n * sizeof(double));
                fv[n] = f2;
            } else {
                memcpy(vend, xr, (size_t)n * sizeof(double));
                fv[n] = f1;
            }
        } else if (f1 < fv[n - 1]) {
            memcpy(vend, xr, (size_t)n * sizeof(double));
            fv[n] = f1;
        } else {
            int shrink = 0;
            if (f1 < fv[n]) {
                for (i = 0; i < n; i++) {
                    xe[i] = (1 + psi * rho) * xbar[i] - psi * rho * vend[i];
                }
                if ((rc = opt_eval(&k, xe, &f2)) != 0) {
                    goto done;
                }
                func_evals = func_evals + 1;
                if (f2 <= f1) {
                    memcpy(vend, xe, (size_t)n * sizeof(double));
                    fv[n] = f2;
                } else {
                    shrink = 1;
                }
            } else {
                for (i = 0; i < n; i++) {
                    xe[i] = (1 - psi) * xbar[i] + psi * vend[i];
                }
                if ((rc = opt_eval(&k, xe, &f2)) != 0) {
                    goto done;
                }
                func_evals = func_evals + 1;
                if (f2 < fv[n]) {
                    memcpy(vend, xe, (size_t)n * sizeof(double));
                    fv[n] = f2;
                } else {
                    shrink = 1;
                }
            }
            if (shrink) {
                for (j = 1; j <= n; j++) {
                    for (i = 0; i < n; i++) {
                        v[j * n + i] = v[i] + sigma * (v[j * n + i] - v[i]);
                    }
                    if ((rc = opt_eval(&k, v + j * n, &fv[j])) != 0) {
                        goto done;
                    }
                }
                func_evals = func_evals + (double)n;
            }
        }
        simplex_sort(fv, v, n, n + 1, tmp);
        itercount = itercount + 1;
    }
    {
        mrt_val *X = mrt_new(c, MRT_DOUBLE, 0, x0->nd, x0->dim);
        double flag = func_evals >= maxfun ? 0.0 : itercount >= maxiter ? 0.0 : 1.0;
        if (!X) {
            rc = MRT_ERR;
            goto done;
        }
        memcpy(mrt_re(X), v, (size_t)n * sizeof(double));
        out[0] = X;
        if (nout >= 2 && !(out[1] = mrt_scalar(c, fv[0]))) {
            rc = MRT_ERR;
        }
        if (!rc && nout >= 3 && !(out[2] = mrt_scalar(c, flag))) {
            rc = MRT_ERR;
        }
        if (!rc && nout >= 4 && !(out[3] = output_struct(c, itercount, func_evals))) {
            rc = MRT_ERR;
        }
        if (rc) {
            for (j = 0; j < nout && j < 4; j++) {
                mrt_free(out[j]);
                out[j] = NULL;
            }
        }
    }
done:
    mrt_free(k.xb);
    free(mem);
    mrt__rng_back(c, &mark, rc == MRT_LIB);
    return rc == MRT_LIB ? mrt__lib_call(c, "fminsearch", "ipcl_fminsearch", nout, out, nin, in) : rc;
}

/* ---- fzero ------------------------------------------------------------------- */
static mrt_val *fz_output(mrt_ctx *c, double intervaliter, double iter, double fcount)
{
    static const char *const names[] = { "intervaliterations", "iterations", "funcCount", "algorithm",
                                         "message" };
    double cnt[3];
    cnt[0] = intervaliter;
    cnt[1] = iter;
    cnt[2] = fcount;
    return out_struct(c, 3, names, cnt, "bisection, interpolation");
}

#define FZ_LIB() mrt__lib_call(c, "fzero", "ipcl_fzero", nout, out, nin, in)
#define FZ_EVAL(x, fx)                         \
    do {                                       \
        if ((rc = sc_eval(&k, (x), &(fx))) != 0) { \
            goto done;                         \
        }                                      \
    } while (0)

int mrt_bi_fzero(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *X, *opt;
    double tol, maxfun, maxiter, exitflag = 1, fcount = 0, iter = 0, intervaliter = 0;
    double a = 0, b = 0, fa = 0, fb = 0, fc, c_, d, e, savefa, savefb, x, fx;
    opt_call k;
    mrt_rng_mark mark;
    int rc = 0, ret = 0;
    if (nin < 2 || nin > 3 || nout > 4) {
        return FZ_LIB();
    }
    X = in[1];
    opt = nin > 2 ? in[2] : mrt_empty();
    if (X->cls != MRT_DOUBLE || X->cplx || (X->n != 1 && X->n != 2) ||
        (X->n == 2 && !(isfinite(mrt_re(X)[0]) && isfinite(mrt_re(X)[1])))) {
        return FZ_LIB();
    }
    if (opt_num(opt, "TolX", mrt_k_eps(1.0), 0, &tol) || opt_num(opt, "MaxFunEvals", INFINITY, 0, &maxfun) ||
        opt_num(opt, "MaxIter", INFINITY, 0, &maxiter)) {
        return FZ_LIB();
    }
    if (mrt__rng_mark(c, &mark)) {
        return MRT_ERR;
    }
    k.c = c;
    k.fcn = in[0];
    k.shape = NULL;
    k.xb = NULL;
    if (X->n == 2) {
        a = mrt_re(X)[0];
        b = mrt_re(X)[1];
        FZ_EVAL(a, fa);
        FZ_EVAL(b, fb);
        fcount = 2;
        if (!isfinite(fa) || !isfinite(fb)) {
            rc = mrt_error(c, "MATLAB:fzero:ValueAtEndPtsComplexOrNotFinite",
                           "Function values at the interval endpoints must be finite and real.");
            goto done;
        }
        if (fa == 0) {
            ret = 1;
            b = a;
            fb = fa;
            goto done;
        } else if (fb == 0) {
            ret = 1;
            goto done;
        } else if ((fa > 0) == (fb > 0)) {
            rc = mrt_error(c, "MATLAB:fzero:ValuesAtEndPtsSameSign",
                           "The function values at the interval endpoints must differ in sign.");
            goto done;
        }
    } else {
        double dx, twosqrt;
        x = mrt_re(X)[0];
        FZ_EVAL(x, fx);
        fcount = 1;
        if (fx == 0) {
            ret = 1;
            b = x;
            fb = fx;
            goto done;
        } else if (!isfinite(fx)) {
            rc = mrt_error(c, "MATLAB:fzero:ValueAtInitGuessComplexOrNotFinite",
                           "Function value at starting guess must be finite and real.");
            goto done;
        }
        if (x != 0) {
            dx = x / 50;
        } else {
            dx = 1.0 / 50;
        }
        twosqrt = sqrt(2.0);
        a = x;
        fa = fx;
        b = x;
        fb = fx;
        while ((fa > 0) == (fb > 0)) {
            intervaliter = intervaliter + 1;
            dx = twosqrt * dx;
            a = x - dx;
            FZ_EVAL(a, fa);
            fcount = fcount + 1;
            if (!isfinite(fa) || !isfinite(a)) {
                exitflag = !isfinite(fa) ? -3 : -6;
                ret = 1;
                b = NAN;
                fb = NAN;
                goto done;
            }
            if ((fa > 0) != (fb > 0)) {
                break;
            }
            b = x + dx;
            FZ_EVAL(b, fb);
            fcount = fcount + 1;
            if (!isfinite(fb) || !isfinite(b)) {
                exitflag = !isfinite(fb) ? -3 : -6;
                ret = 1;
                b = NAN;
                fb = NAN;
                goto done;
            }
        }
    }
    savefa = fa;
    savefb = fb;
    fc = fb;
    c_ = b;
    d = 0;
    e = 0;
    while (fb != 0 && a != b) {
        double m, toler;
        if ((fb > 0) == (fc > 0)) {
            c_ = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if (fabs(fc) < fabs(fb)) {
            a = b;
            b = c_;
            c_ = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        m = 0.5 * (c_ - b);
        toler = 2.0 * tol * mrt_k_max(fabs(b), 1.0);
        if ((fabs(m) <= toler) || (fb == 0.0)) {
            break;
        }
        if (fcount >= maxfun || iter >= maxiter) {
            exitflag = 0;
            ret = 1;
            goto done;
        }
        if ((fabs(e) < toler) || (fabs(fa) <= fabs(fb))) {
            d = m;
            e = m;
        } else {
            double s = fb / fa, p, q, r;
            if (a == c_) {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                q = fa / fc;
                r = fb / fc;
                p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0) {
                q = -q;
            } else {
                p = -p;
            }
            if ((2.0 * p < 3.0 * m * q - fabs(toler * q)) && (p < fabs(0.5 * e * q))) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        }
        a = b;
        fa = fb;
        if (fabs(d) > toler) {
            b = b + d;
        } else if (b > c_) {
            b = b - toler;
        } else {
            b = b + toler;
        }
        FZ_EVAL(b, fb);
        fcount = fcount + 1;
        iter = iter + 1;
    }
    if (!(fabs(fb) <= mrt_k_max(fabs(savefa), fabs(savefb)))) {
        exitflag = -5;
    }
    ret = 1;
done:
    mrt_free(k.xb);
    mrt__rng_back(c, &mark, rc == MRT_LIB);
    if (rc == MRT_LIB) {
        return FZ_LIB();
    }
    if (rc || !ret) {
        return rc ? rc : MRT_ERR;
    }
    return ret4(c, nout, out, b, fb, exitflag, nout >= 4 ? fz_output(c, intervaliter, iter, fcount) : NULL);
}

/* ---- fminbnd ----------------------------------------------------------------- */
static mrt_val *fb_output(mrt_ctx *c, double iter, double funccount)
{
    static const char *const names[] = { "iterations", "funcCount", "algorithm", "message" };
    double cnt[2];
    cnt[0] = iter;
    cnt[1] = funccount;
    return out_struct(c, 2, names, cnt, "golden section search, parabolic interpolation");
}

static int real_scalar(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx && v->n == 1;
}

#define FB_LIB() mrt__lib_call(c, "fminbnd", "ipcl_fminbnd", nout, out, nin, in)

int mrt_bi_fminbnd(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *opt;
    double tol, maxfun, maxiter, funccount = 0, iter = 0, exitflag = 1;
    double ax, bx, seps, cg, a, b, v, w, xf, d, e, x, fx, fv, fw, fu, xm, tol1, tol2;
    opt_call k;
    mrt_rng_mark mark;
    int rc;
    if (nin < 3 || nin > 4 || nout > 4 || !real_scalar(in[1]) || !real_scalar(in[2])) {
        return FB_LIB();
    }
    opt = nin > 3 ? in[3] : mrt_empty();
    if (opt_num(opt, "TolX", 1e-4, 0, &tol) || opt_num(opt, "MaxFunEvals", 500, 0, &maxfun) ||
        opt_num(opt, "MaxIter", 500, 0, &maxiter)) {
        return FB_LIB();
    }
    ax = mrt_re(in[1])[0];
    bx = mrt_re(in[2])[0];
    if (ax > bx) {
        return ret4(c, nout, out, NAN, NAN, -2, nout >= 4 ? fb_output(c, iter, funccount) : NULL);
    }
    if (mrt__rng_mark(c, &mark)) {
        return MRT_ERR;
    }
    k.c = c;
    k.fcn = in[0];
    k.shape = NULL;
    k.xb = NULL;
    seps = sqrt(mrt_k_eps(1.0));
    cg = 0.5 * (3.0 - sqrt(5.0));
    a = ax;
    b = bx;
    v = a + cg * (b - a);
    w = v;
    xf = v;
    d = 0.0;
    e = 0.0;
    x = xf;
    if ((rc = sc_eval(&k, x, &fx)) != 0) {
        goto done;
    }
    funccount = funccount + 1;
    fv = fx;
    fw = fx;
    xm = 0.5 * (a + b);
    tol1 = seps * fabs(xf) + tol / 3.0;
    tol2 = 2.0 * tol1;
    while (fabs(xf - xm) > (tol2 - 0.5 * (b - a))) {
        int gs = 1;
        double si;
        if (fabs(e) > tol1) {
            double r, q, p;
            gs = 0;
            r = (xf - w) * (fx - fv);
            q = (xf - v) * (fx - fw);
            p = (xf - v) * q - (xf - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) {
                p = -p;
            }
            q = fabs(q);
            r = e;
            e = d;
            if ((fabs(p) < fabs(0.5 * q * r)) && (p > q * (a - xf)) && (p < q * (b - xf))) {
                d = p / q;
                x = xf + d;
                if (((x - a) < tol2) || ((b - x) < tol2)) {
                    si = mrt_k_sign(xm - xf) + ((xm - xf) == 0);
                    d = tol1 * si;
                }
            } else {
                gs = 1;
            }
        }
        if (gs) {
            if (xf >= xm) {
                e = a - xf;
            } else {
                e = b - xf;
            }
            d = cg * e;
        }
        si = mrt_k_sign(d) + (d == 0);
        x = xf + si * mrt_k_max(fabs(d), tol1);
        if ((rc = sc_eval(&k, x, &fu)) != 0) {
            goto done;
        }
        funccount = funccount + 1;
        iter = iter + 1;
        if (fu <= fx) {
            if (x >= xf) {
                a = xf;
            } else {
                b = xf;
            }
            v = w;
            fv = fw;
            w = xf;
            fw = fx;
            xf = x;
            fx = fu;
        } else {
            if (x < xf) {
                a = x;
            } else {
                b = x;
            }
            if ((fu <= fw) || (w == xf)) {
                v = w;
                fv = fw;
                w = x;
                fw = fu;
            } else if ((fu <= fv) || (v == xf) || (v == w)) {
                v = x;
                fv = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = seps * fabs(xf) + tol / 3.0;
        tol2 = 2.0 * tol1;
        if (funccount >= maxfun || iter >= maxiter) {
            exitflag = 0;
            break;
        }
    }
done:
    mrt_free(k.xb);
    mrt__rng_back(c, &mark, rc == MRT_LIB);
    if (rc == MRT_LIB) {
        return FB_LIB();
    }
    if (rc) {
        return rc;
    }
    return ret4(c, nout, out, xf, fx, exitflag, nout >= 4 ? fb_output(c, iter, funccount) : NULL);
}
