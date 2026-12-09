/*
 * ctrl_base.c - status strings, arena allocator, sample-time rules and
 * dense matrix helpers.
 */
#include <string.h>
#include <stdint.h>
#include "ctrl_internal.h"

const char *ctrl_status_str(int status)
{
    switch (status) {
    case CTRL_OK:         return "ok";
    case CTRL_E_ARG:      return "invalid argument";
    case CTRL_E_DIM:      return "incompatible dimensions";
    case CTRL_E_TS:       return "incompatible sample times";
    case CTRL_E_NOMEM:    return "workspace (arena) too small";
    case CTRL_E_SINGULAR: return "singular matrix or algebraic loop";
    case CTRL_E_LAPACK:   return "LAPACK error";
    case CTRL_E_IMPROPER: return "model must be proper/biproper";
    case CTRL_E_NOTIMPL:  return "not implemented";
    case CTRL_E_INDEX:    return "index out of range";
    case CTRL_E_DELAY:    return "not possible for models with (internal) time delays";
    default:              return "unknown status";
    }
}

/* ---- arena ------------------------------------------------------------ */

void ctrl_arena_init(ctrl_arena *a, void *buf, size_t size)
{
    a->base = (unsigned char *)buf;
    a->size = buf ? size : 0;
    a->used = 0;
    a->peak = 0;
}

void *ctrl_arena_alloc(ctrl_arena *a, size_t bytes)
{
    size_t addr, pad, need;
    if (a == NULL || a->base == NULL) return NULL;
    addr = (size_t)(uintptr_t)(a->base + a->used);
    pad = (16 - (addr & 15)) & 15;
    if (bytes == 0) bytes = 16;
    need = a->used + pad + bytes;
    if (need > a->size || need < a->used) return NULL;
    a->used = need;
    if (a->used > a->peak) a->peak = a->used;
    return a->base + (need - bytes);
}

double *ctrl_arena_doubles(ctrl_arena *a, ctrl_int n)
{
    if (n < 0) return NULL;
    return (double *)ctrl_arena_alloc(a, (size_t)(n > 0 ? n : 1) * sizeof(double));
}

ctrl_int *ctrl_arena_ints(ctrl_arena *a, ctrl_int n)
{
    if (n < 0) return NULL;
    return (ctrl_int *)ctrl_arena_alloc(a, (size_t)(n > 0 ? n : 1) * sizeof(ctrl_int));
}

ctrl_cplx *ctrl_arena_cplx(ctrl_arena *a, ctrl_int n)
{
    if (n < 0) return NULL;
    return (ctrl_cplx *)ctrl_arena_alloc(a, (size_t)(n > 0 ? n : 1) * sizeof(ctrl_cplx));
}

size_t ctrl_arena_mark(const ctrl_arena *a)
{
    return a->used;
}

void ctrl_arena_release(ctrl_arena *a, size_t mark)
{
    if (mark <= a->used) a->used = mark;
}

void ctrl_arena_reset(ctrl_arena *a)
{
    a->used = 0;
}

/* ---- sample time -------------------------------------------------------- */

int ctrl_ts_combine(double ts1, int static1, double ts2, int static2, double *ts)
{
    if (ts1 == ts2) { *ts = ts1; return CTRL_OK; }
    if (static1 && ts1 == 0.0) { *ts = ts2; return CTRL_OK; }
    if (static2 && ts2 == 0.0) { *ts = ts1; return CTRL_OK; }
    if (ts1 == -1.0 && ts2 > 0.0) { *ts = ts2; return CTRL_OK; }
    if (ts2 == -1.0 && ts1 > 0.0) { *ts = ts1; return CTRL_OK; }
    return CTRL_E_TS;
}

/* ---- dense helpers -------------------------------------------------------- */

void ctrl__mcopy(ctrl_int m, ctrl_int n, const double *src, ctrl_int lds,
                 double *dst, ctrl_int ldd)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j)
        for (i = 0; i < m; ++i)
            dst[i + j * ldd] = src[i + j * lds];
}

void ctrl__mcopy_scaled(ctrl_int m, ctrl_int n, double alpha, const double *src,
                        ctrl_int lds, double *dst, ctrl_int ldd)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j)
        for (i = 0; i < m; ++i)
            dst[i + j * ldd] = alpha * src[i + j * lds];
}

void ctrl__mzero(ctrl_int m, ctrl_int n, double *dst, ctrl_int ldd)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j)
        for (i = 0; i < m; ++i)
            dst[i + j * ldd] = 0.0;
}

void ctrl__gemm(const char *ta, const char *tb, ctrl_int m, ctrl_int n, ctrl_int k,
                double alpha, const double *A, ctrl_int lda,
                const double *B, ctrl_int ldb, double beta, double *C, ctrl_int ldc)
{
    ctrl_lint lm = m, ln = n, lk = k, la = lda, lb = ldb, lc = ldc;
    if (m <= 0 || n <= 0) return;
    if (k <= 0 || alpha == 0.0) {
        ctrl_int i, j;
        for (j = 0; j < n; ++j)
            for (i = 0; i < m; ++i)
                C[i + j * ldc] = (beta == 0.0) ? 0.0 : beta * C[i + j * ldc];
        return;
    }
    if (la < 1) la = 1;
    if (lb < 1) lb = 1;
    if (lc < 1) lc = 1;
    CTRL_F77(dgemm)(ta, tb, &lm, &ln, &lk, &alpha, A, &la, B, &lb, &beta, C, &lc
                    CTRL_SL2);
}

int ctrl__solve(ctrl_int n, ctrl_int nrhs, double *A, ctrl_int lda, double *B,
                ctrl_int ldb, ctrl_arena *ar)
{
    ctrl_lint ln = n, lr = nrhs, la = CTRL_LD(lda), lb = CTRL_LD(ldb), info = 0;
    ctrl_lint *ipiv;
    size_t mark;
    if (n == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    ipiv = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    if (!ipiv) return CTRL_E_NOMEM;
    CTRL_F77(dgetrf)(&ln, &ln, A, &la, ipiv, &info);
    if (info > 0) { ctrl_arena_release(ar, mark); return CTRL_E_SINGULAR; }
    if (info < 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    if (nrhs > 0) {
        CTRL_F77(dgetrs)("N", &ln, &lr, A, &la, ipiv, B, &lb, &info CTRL_SL1);
        if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl__zsolve(ctrl_int n, ctrl_int nrhs, ctrl_cplx *A, ctrl_int lda,
                 ctrl_cplx *B, ctrl_int ldb, ctrl_arena *ar)
{
    ctrl_lint ln = n, lr = nrhs, la = CTRL_LD(lda), lb = CTRL_LD(ldb), info = 0;
    ctrl_lint *ipiv;
    size_t mark;
    if (n == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    ipiv = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    if (!ipiv) return CTRL_E_NOMEM;
    CTRL_F77(zgetrf)(&ln, &ln, A, &la, ipiv, &info);
    if (info > 0) { ctrl_arena_release(ar, mark); return CTRL_E_SINGULAR; }
    if (info < 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    if (nrhs > 0) {
        CTRL_F77(zgetrs)("N", &ln, &lr, A, &la, ipiv, B, &lb, &info CTRL_SL1);
        if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
