/*
 * mrt_optim.c - fminsearch as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_fminsearch.m
 * in C, operation for operation, so the results are the bits of the
 * converted library file; the simplex lives in one work array and the
 * argument of the objective is refilled in place while the objective
 * keeps no reference to it.
 *
 * Inputs the C code does not take (x0 or an option that is not real
 * double, ...) run the library file instead, before any objective call.
 * An objective value that is not a real double scalar runs the library
 * file from the start (the random stream is put back as it was; other
 * side effects of the calls made so far happen again).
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

static mrt_val *output_struct(mrt_ctx *c, double iter, double fevals)
{
    static const char *const names[] = { "iterations", "funcCount", "algorithm", "message" };
    mrt_int d[2] = { 1, 1 };
    mrt_val *s = mrt_new_struct(c, 2, d, 4, names), *f[4];
    int k;
    if (!s) {
        return NULL;
    }
    f[0] = mrt_scalar(c, iter);
    f[1] = mrt_scalar(c, fevals);
    f[2] = mrt_str(c, "Nelder-Mead simplex direct search");
    f[3] = mrt_str(c, "");
    for (k = 0; k < 4; k++) {
        if (!f[k]) {
            for (k = 0; k < 4; k++) {
                mrt_free(f[k]);
            }
            mrt_free(s);
            return NULL;
        }
    }
    for (k = 0; k < 4; k++) {
        mrt_cells(s)[k] = f[k];
    }
    return s;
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
