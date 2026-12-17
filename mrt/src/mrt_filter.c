/*
 * mrt_filter.c - filter as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_filter.m in C
 * (direct form II transposed, the coefficients normalised by a(1) with
 * the same divisions, the same expression per state in the same order),
 * so the results are the bits the converted library file gives. The C
 * code takes real double coefficients, data and initial conditions;
 * other inputs, and inputs for which the library file stops with an
 * error, run the library file (filter calls no function, so nothing has
 * happened by then).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int real_double(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx;
}

#define LIB() mrt__lib_call(c, "filter", "ipcl_filter", nout, out, nin, in)

int mrt_bi_filter(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *b, *a, *x, *zi = NULL;
    mrt_int nb, na, L, sz[MRT_MAXND], nsz, dim, n, pre = 1, post = 1, nv, i, k, p, q, col;
    double *bb, *aa, *Z, *z, *mem;
    const double *xr;
    double *yr;
    mrt_val *Y, *ZF = NULL;
    if (nin < 3 || nin > 5 || nout > 2) {
        return LIB();
    }
    b = in[0];
    a = in[1];
    x = in[2];
    if (!real_double(b) || !real_double(a) || !real_double(x) || a->n == 0 || mrt_re(a)[0] == 0) {
        return LIB();
    }
    if (nin > 3 && in[3]->n > 0) {
        zi = in[3];
        if (!real_double(zi)) {
            return LIB();
        }
    }
    nsz = x->nd;
    for (i = 0; i < nsz; i++) {
        sz[i] = x->dim[i];
    }
    if (nin > 4 && in[4]->n > 0) {
        double dv;
        if (!real_double(in[4]) || in[4]->n != 1) {
            return LIB();
        }
        dv = mrt_re(in[4])[0];
        if (!(dv >= 1 && dv <= MRT_MAXND) || dv != floor(dv)) {
            return LIB();
        }
        dim = (mrt_int)dv;
    } else {
        dim = 0;
        for (i = 0; i < nsz; i++) {
            if (sz[i] != 1) {
                dim = i + 1;
                break;
            }
        }
        if (dim == 0) {
            dim = 1;
        }
    }
    while (nsz < dim) {
        sz[nsz++] = 1;
    }
    nb = b->n;
    na = a->n;
    L = nb > na ? nb : na;
    n = sz[dim - 1];
    for (i = 0; i < dim - 1; i++) {
        pre *= sz[i];
    }
    for (i = dim; i < nsz; i++) {
        post *= sz[i];
    }
    nv = pre * post;
    if (zi) {
        int isvec = zi->nd == 2 && (zi->dim[0] == 1 || zi->dim[1] == 1);
        if (L == 1 || (isvec ? zi->n != L - 1 : zi->n != (L - 1) * nv)) {
            return LIB();
        }
    }
    mem = (double *)malloc(((size_t)2 * (size_t)L + (size_t)(L - 1) * (size_t)nv + 1) * sizeof(double));
    if (!mem) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    bb = mem;
    aa = bb + L;
    Z = aa + L;
    for (i = 0; i < L; i++) {
        bb[i] = i < nb ? mrt_re(b)[i] : 0.0;
        aa[i] = i < na ? mrt_re(a)[i] : 0.0;
    }
    if (aa[0] != 1) {
        double a1 = aa[0];
        for (i = 0; i < L; i++) {
            bb[i] = bb[i] / a1;
        }
        for (i = 0; i < L; i++) {
            aa[i] = aa[i] / a1;
        }
    }
    if (!zi) {
        memset(Z, 0, (size_t)(L - 1) * (size_t)nv * sizeof(double));
    } else if (zi->nd == 2 && (zi->dim[0] == 1 || zi->dim[1] == 1)) {
        for (col = 0; col < nv; col++) {
            memcpy(Z + col * (L - 1), mrt_re(zi), (size_t)(L - 1) * sizeof(double));
        }
    } else {
        memcpy(Z, mrt_re(zi), (size_t)(L - 1) * (size_t)nv * sizeof(double));
    }
    Y = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    if (!Y) {
        free(mem);
        return MRT_ERR;
    }
    xr = mrt_re(x);
    yr = mrt_re(Y);
    col = 0;
    for (q = 0; q < post; q++) {
        for (p = 0; p < pre; p++) {
            z = Z + col * (L - 1);
            col++;
            for (k = 0; k < n; k++) {
                mrt_int at = p + k * pre + q * pre * n;
                double xk = xr[at], yk;
                if (L > 1) {
                    yk = bb[0] * xk + z[0];
                    for (i = 1; i < L - 1; i++) {
                        z[i - 1] = bb[i] * xk + z[i] - aa[i] * yk;
                    }
                    z[L - 2] = bb[L - 1] * xk - aa[L - 1] * yk;
                } else {
                    yk = bb[0] * xk;
                }
                yr[at] = yk;
            }
        }
    }
    if (nout > 1) {
        if (dim == 1 || nv == 1) {
            ZF = mrt_new2(c, MRT_DOUBLE, 0, L - 1, nv);
        } else {
            mrt_int d[MRT_MAXND];
            int nd = 0;
            d[nd++] = L - 1;
            for (i = 0; i < dim - 1; i++) {
                d[nd++] = sz[i];
            }
            for (i = dim; i < nsz; i++) {
                d[nd++] = sz[i];
            }
            ZF = mrt_new(c, MRT_DOUBLE, 0, nd, d);
        }
        if (!ZF) {
            mrt_free(Y);
            free(mem);
            return MRT_ERR;
        }
        if (ZF->n > 0) {
            memcpy(mrt_re(ZF), Z, (size_t)ZF->n * sizeof(double));
        }
        out[1] = ZF;
    }
    out[0] = Y;
    free(mem);
    return 0;
}
