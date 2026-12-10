/*
 * mrt_linalg.h - dense matrices for the LAPACK-based functions
 * (mrt_linalg.c, mrt_decomp.c, mrt_eig.c).
 */
#ifndef MRT_LINALG_H
#define MRT_LINALG_H

#include "mrt_internal.h"
#include "mrt_lapack.h"

/* column-major m-by-n work matrix; complex data interleaved */
typedef struct {
    mrt_int m, n;
    int cx;
    double *a;          /* m*n doubles, or 2*m*n when cx */
} mrt_lm;

#define LM_RE(A, i, j) ((A)->a[(i) + (j) * (A)->m])
#define LM_ZR(A, i, j) ((A)->a[2 * ((i) + (j) * (A)->m)])
#define LM_ZI(A, i, j) ((A)->a[2 * ((i) + (j) * (A)->m) + 1])

int  mrt__lm_alloc(mrt_ctx *c, mrt_lm *A, mrt_int m, mrt_int n, int cx);   /* zeros */
void mrt__lm_free(mrt_lm *A);
/* copy of a double/logical/char matrix (complex storage when cx) */
int  mrt__lm_from(mrt_ctx *c, const mrt_val *v, int cx, mrt_lm *A);
int  mrt__lm_copy(mrt_ctx *c, const mrt_lm *S, int cx, mrt_lm *A);
/* new mrt value from A (all-zero imaginary part dropped when clean) */
mrt_val *mrt__lm_val(mrt_ctx *c, const mrt_lm *A, int clean);
/* identity */
int  mrt__lm_eye(mrt_ctx *c, mrt_lm *A, mrt_int n, int cx);
/* C = A*B (new C) */
int  mrt__lm_mul(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *C);
/* X = A\B with mldivide's algorithm selection and warnings */
int  mrt__lm_solve(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *X);
/* X = B/A */
int  mrt__lm_rdivide(mrt_ctx *c, const mrt_lm *B, const mrt_lm *A, mrt_lm *X);
/* X = inv(A) with inv's warnings */
int  mrt__lm_inv(mrt_ctx *c, const mrt_lm *A, mrt_lm *X);
/* 1: any NaN, 2: any Inf (no NaN), 0: all finite */
int  mrt__lm_nonfinite(const mrt_lm *A);
int  mrt__lm_is_hermitian(const mrt_lm *A);
/* transpose (conj when ct) into new X */
int  mrt__lm_transpose(mrt_ctx *c, const mrt_lm *A, int ct, mrt_lm *X);

/* argument checks: double (logical/char converted when conv) 2-D */
int  mrt__lin_arg(mrt_ctx *c, const mrt_val *v, const char *fn, int conv, mrt_lm *A);
int  mrt__lin_square(mrt_ctx *c, const mrt_lm *A);

#endif
