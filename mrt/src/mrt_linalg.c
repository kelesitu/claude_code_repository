/*
 * mrt_linalg.c - matrix products and linear systems on LAPACK:
 * mtimes, mldivide, mrdivide, inv, det, trace, rcond, linsolve.
 *
 * Algorithm choice follows MATLAB's documentation (mldivide, inv,
 * linsolve "Algorithms"):
 *   square A   triangular                -> triangular solve, rcond xTRCON
 *              Hermitian, real positive diagonal -> Cholesky xPOTRF/xPOCON,
 *                                           LDL' when it fails
 *              Hermitian otherwise       -> LDL' xSYTRF/xHETRF, xSYCON
 *              otherwise                 -> LU xGETRF/xGECON
 *   rectangular A -> QR with column pivoting (xGEQP3), basic solution
 * Warnings (lastwarn): rcond 0 or a zero pivot -> MATLAB:singularMatrix,
 * rcond NaN -> MATLAB:illConditionedMatrix, rcond < eps ->
 * MATLAB:nearlySingularMatrix, rank < min(m,n) -> MATLAB:rankDeficientMatrix.
 */
#include "mrt_linalg.h"

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { S_AUTO, S_LU, S_UT, S_LT, S_CHOL, S_LDL, S_QR };

/* ---- work matrices ------------------------------------------------------ */
int mrt__lm_alloc(mrt_ctx *c, mrt_lm *A, mrt_int m, mrt_int n, int cx)
{
    size_t cnt = (size_t)m * (size_t)n * (cx ? 2u : 1u);
    A->m = m;
    A->n = n;
    A->cx = cx;
    A->a = (double *)mrt__zmalloc(cnt ? cnt : 1u, sizeof(double));
    if (!A->a) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return 0;
}

void mrt__lm_free(mrt_lm *A)
{
    free(A->a);
    A->a = NULL;
}

int mrt__lm_from(mrt_ctx *c, const mrt_val *v, int cx, mrt_lm *A)
{
    mrt_int k, cnt;
    if (v->cls == MRT_DOUBLE && v->cplx == cx) {
        /* every element copied: no zeroing */
        size_t b = (size_t)mrt_rows(v) * (size_t)mrt_cols(v) * (cx ? 2u : 1u) * sizeof(double);
        A->m = mrt_rows(v);
        A->n = mrt_cols(v);
        A->cx = cx;
        A->a = (double *)malloc(b ? b : sizeof(double));
        if (!A->a) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        if (b) {
            memcpy(A->a, v->data, b);
        }
        return 0;
    }
    if (mrt__lm_alloc(c, A, mrt_rows(v), mrt_cols(v), cx)) {
        return MRT_ERR;
    }
    cnt = A->m * A->n;
    if (v->cls == MRT_DOUBLE && v->cplx == cx) {
        if (cnt) {
            memcpy(A->a, v->data, (size_t)cnt * (cx ? 2u : 1u) * sizeof(double));
        }
        return 0;
    }
    for (k = 0; k < cnt; k++) {
        if (cx) {
            A->a[2 * k] = mrt__getd(v, k);
            A->a[2 * k + 1] = mrt__geti(v, k);
        } else {
            A->a[k] = mrt__getd(v, k);
        }
    }
    return 0;
}

int mrt__lm_copy(mrt_ctx *c, const mrt_lm *S, int cx, mrt_lm *A)
{
    mrt_int k, cnt = S->m * S->n;
    if (mrt__lm_alloc(c, A, S->m, S->n, cx)) {
        return MRT_ERR;
    }
    if (S->cx == cx) {
        if (cnt) {
            memcpy(A->a, S->a, (size_t)cnt * (cx ? 2u : 1u) * sizeof(double));
        }
    } else if (cx) {
        for (k = 0; k < cnt; k++) {
            A->a[2 * k] = S->a[k];
        }
    } else {
        for (k = 0; k < cnt; k++) {
            A->a[k] = S->a[2 * k];
        }
    }
    return 0;
}

mrt_val *mrt__lm_val(mrt_ctx *c, const mrt_lm *A, int clean)
{
    mrt_val *v = mrt_new2(c, MRT_DOUBLE, A->cx, A->m, A->n);
    if (!v) {
        return NULL;
    }
    if (A->m > 0 && A->n > 0) {
        memcpy(v->data, A->a, (size_t)(A->m * A->n) * (A->cx ? 2u : 1u) * sizeof(double));
    }
    if (clean && A->cx && mrt_clean_complex(c, &v)) {
        mrt_free(v);
        return NULL;
    }
    return v;
}

int mrt__lm_eye(mrt_ctx *c, mrt_lm *A, mrt_int n, int cx)
{
    mrt_int i;
    if (mrt__lm_alloc(c, A, n, n, cx)) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        A->a[(cx ? 2 : 1) * (i + i * n)] = 1.0;
    }
    return 0;
}

int mrt__lm_nonfinite(const mrt_lm *A)
{
    mrt_int k, cnt = A->m * A->n * (A->cx ? 2 : 1);
    int inf = 0;
    for (k = 0; k < cnt; k++) {
        double x = A->a[k];
        if (x != x) {
            return 1;
        }
        if (x - x != 0.0) {
            inf = 2;
        }
    }
    return inf;
}

int mrt__lm_is_hermitian(const mrt_lm *A)
{
    mrt_int i, j;
    if (A->m != A->n) {
        return 0;
    }
    for (j = 0; j < A->n; j++) {
        for (i = 0; i <= j; i++) {
            if (A->cx) {
                if (LM_ZR(A, i, j) != LM_ZR(A, j, i) || LM_ZI(A, i, j) != -LM_ZI(A, j, i)) {
                    return 0;
                }
            } else if (LM_RE(A, i, j) != LM_RE(A, j, i)) {
                return 0;
            }
        }
    }
    return 1;
}

int mrt__lm_transpose(mrt_ctx *c, const mrt_lm *A, int ct, mrt_lm *X)
{
    mrt_int i, j;
    if (mrt__lm_alloc(c, X, A->n, A->m, A->cx)) {
        return MRT_ERR;
    }
    for (j = 0; j < A->n; j++) {
        for (i = 0; i < A->m; i++) {
            if (A->cx) {
                LM_ZR(X, j, i) = LM_ZR(A, i, j);
                LM_ZI(X, j, i) = ct ? -LM_ZI(A, i, j) : LM_ZI(A, i, j);
            } else {
                LM_RE(X, j, i) = LM_RE(A, i, j);
            }
        }
    }
    return 0;
}

/* entry magnitude */
static double lm_abs(const mrt_lm *A, mrt_int i, mrt_int j)
{
    return A->cx ? mrt_fd_hypot(LM_ZR(A, i, j), LM_ZI(A, i, j)) : fabs(LM_RE(A, i, j));
}

static int lm_iszero(const mrt_lm *A, mrt_int i, mrt_int j)
{
    return A->cx ? (LM_ZR(A, i, j) == 0.0 && LM_ZI(A, i, j) == 0.0) : LM_RE(A, i, j) == 0.0;
}

static int is_lower(const mrt_lm *A)
{
    mrt_int i, j;
    for (j = 1; j < A->n; j++) {
        for (i = 0; i < j && i < A->m; i++) {
            if (!lm_iszero(A, i, j)) {
                return 0;
            }
        }
    }
    return 1;
}

static int is_upper(const mrt_lm *A)
{
    mrt_int i, j;
    for (j = 0; j < A->n; j++) {
        for (i = j + 1; i < A->m; i++) {
            if (!lm_iszero(A, i, j)) {
                return 0;
            }
        }
    }
    return 1;
}

/* real positive diagonal */
static int diag_pos(const mrt_lm *A)
{
    mrt_int i;
    for (i = 0; i < A->n; i++) {
        if (A->cx ? !(LM_ZR(A, i, i) > 0.0 && LM_ZI(A, i, i) == 0.0) : !(LM_RE(A, i, i) > 0.0)) {
            return 0;
        }
    }
    return 1;
}

/* split complex B into real [re(B) im(B)] and back */
static int split_cx(mrt_ctx *c, const mrt_lm *B, mrt_lm *R)
{
    mrt_int i, j;
    if (mrt__lm_alloc(c, R, B->m, 2 * B->n, 0)) {
        return MRT_ERR;
    }
    for (j = 0; j < B->n; j++) {
        for (i = 0; i < B->m; i++) {
            LM_RE(R, i, j) = LM_ZR(B, i, j);
            LM_RE(R, i, j + B->n) = LM_ZI(B, i, j);
        }
    }
    return 0;
}

static int join_cx(mrt_ctx *c, const mrt_lm *R, mrt_lm *X)
{
    mrt_int i, j, k = R->n / 2;
    if (mrt__lm_alloc(c, X, R->m, k, 1)) {
        return MRT_ERR;
    }
    for (j = 0; j < k; j++) {
        for (i = 0; i < R->m; i++) {
            LM_ZR(X, i, j) = LM_RE(R, i, j);
            LM_ZI(X, i, j) = LM_RE(R, i, j + k);
        }
    }
    return 0;
}

/* ---- product -------------------------------------------------------------- */
/* o = A*B on column-major data: A is m x k, B is k x n, complex when acx /
   bcx; o is m x n, complex when either is, and is not read. A real and a
   complex operand are multiplied as two real products (the real operand
   times the real and the imaginary parts), as MATLAB does. Work space for
   small products is on the stack. */
#define MUL_STK 512
static int mul_raw(mrt_ctx *c, const double *a, int acx, const double *b, int bcx, mrt_lint m, mrt_lint k,
                   mrt_lint n, double *o)
{
    double one = 1.0, zero = 0.0;
    double stk[MUL_STK], *S, *P;
    size_t ns, np;
    mrt_lint i, j;
    if (!acx && !bcx) {
        MRT_F77(dgemm)("N", "N", &m, &n, &k, &one, (double *)a, &m, (double *)b, &k, &zero, o, &m MRT_SL2);
        return 0;
    }
    if (acx && bcx) {
        double zone[2], zzero[2];
        zone[0] = 1.0;
        zone[1] = 0.0;
        zzero[0] = 0.0;
        zzero[1] = 0.0;
        MRT_F77(zgemm)("N", "N", &m, &n, &k, zone, (double *)a, &m, (double *)b, &k, zzero, o, &m MRT_SL2);
        return 0;
    }
    /* S: the complex operand split into real parts; P: the real product */
    ns = (size_t)(acx ? 2 * m * k : 2 * k * n);
    np = (size_t)(2 * m * n);
    if (ns + np <= MUL_STK) {
        S = stk;
    } else {
        S = (double *)malloc((ns + np) * sizeof(double));
        if (!S) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
    }
    P = S + ns;
    if (!acx) {
        /* real A, complex B: A*[re(B) im(B)] */
        mrt_lint n2 = 2 * n;
        for (j = 0; j < n; j++) {
            for (i = 0; i < k; i++) {
                S[i + j * k] = b[2 * (i + j * k)];
                S[i + (j + n) * k] = b[2 * (i + j * k) + 1];
            }
        }
        MRT_F77(dgemm)("N", "N", &m, &n2, &k, &one, (double *)a, &m, S, &k, &zero, P, &m MRT_SL2);
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                o[2 * (i + j * m)] = P[i + j * m];
                o[2 * (i + j * m) + 1] = P[i + (j + n) * m];
            }
        }
    } else {
        /* complex A, real B: [re(A); im(A)]*B */
        mrt_lint m2 = 2 * m;
        for (j = 0; j < k; j++) {
            for (i = 0; i < m; i++) {
                S[i + j * m2] = a[2 * (i + j * m)];
                S[i + m + j * m2] = a[2 * (i + j * m) + 1];
            }
        }
        MRT_F77(dgemm)("N", "N", &m2, &n, &k, &one, S, &m2, (double *)b, &k, &zero, P, &m2 MRT_SL2);
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                o[2 * (i + j * m)] = P[i + j * m2];
                o[2 * (i + j * m) + 1] = P[i + m + j * m2];
            }
        }
    }
    if (S != stk) {
        free(S);
    }
    return 0;
}

int mrt__lm_mul(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *C)
{
    mrt_lint m = A->m, n = B->n, k = A->n;
    if (mrt__lm_alloc(c, C, m, n, A->cx || B->cx)) {
        return MRT_ERR;
    }
    if (m == 0 || n == 0 || k == 0) {
        return 0;
    }
    if (mul_raw(c, A->a, A->cx, B->a, B->cx, m, k, n, C->a)) {
        mrt__lm_free(C);
        return MRT_ERR;
    }
    return 0;
}

/* ---- warnings ------------------------------------------------------------- */
static void rcond_warn(mrt_ctx *c, double rc)
{
    if (rc != rc) {
        mrt_warning(c, "MATLAB:illConditionedMatrix",
                    "Matrix is singular, close to singular or badly scaled. Results may be inaccurate. RCOND = NaN.");
    } else if (rc == 0.0) {
        mrt_warning(c, "MATLAB:singularMatrix", "Matrix is singular to working precision.");
    } else if (rc < DBL_EPSILON) {
        mrt_warning(c, "MATLAB:nearlySingularMatrix",
                    "Matrix is close to singular or badly scaled. Results may be inaccurate. RCOND = % e.", rc);
    }
}

/* ---- square solve ---------------------------------------------------------- */
typedef struct {
    double *w;          /* work (doubles; complex arrays use pairs) */
    mrt_lint *iw;
    mrt_lint lw;        /* work length in elements of the matrix type */
    int heap;           /* w and iw were allocated */
} lwork;

/* square solves of order <= WSTK_N keep their work arrays and pivots on
   the stack (same lengths as the allocated ones) */
#define WSTK_N 8
#define WSTK_D (64 * (WSTK_N + 1) * 2 + 16 * (WSTK_N + 1))

static int work_alloc(mrt_ctx *c, lwork *W, mrt_int n, int cx)
{
    W->lw = 64 * (n + 1);
    W->heap = 1;
    /* LAPACK work arrays: written before they are read, no zero fill */
    W->w = (double *)malloc(((size_t)W->lw * (cx ? 2u : 1u) + 16u * (size_t)(n + 1)) * sizeof(double));
    W->iw = (mrt_lint *)malloc((size_t)(n + 1) * sizeof(mrt_lint));
    if (!W->w || !W->iw) {
        free(W->w);
        free(W->iw);
        W->w = NULL;
        W->iw = NULL;
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return 0;
}

static void work_free(lwork *W)
{
    if (W->heap) {
        free(W->w);
        free(W->iw);
    }
}

/* the rwork part of W (after the complex work array) */
#define RWORK(W) ((W)->w + 2 * (W)->lw)

/* X (n x k, A's complexity) holds B on entry and the solution on exit.
   how: S_AUTO (mldivide) or a forced method. Returns rcond in *rcout. */
static void conj_lm(mrt_lm *X)
{
    mrt_int k, cnt = X->m * X->n;
    if (X->cx) {
        for (k = 0; k < cnt; k++) {
            X->a[2 * k + 1] = -X->a[2 * k + 1];
        }
    }
}

/* An upper bound of the infinity norm (norm1 = 0) or the 1-norm (norm1 = 1)
   of T^-1, T the upper triangle (upper) or the unit lower triangle of the
   n x n factor F: |T^-1| <= M(T)^-1 elementwise for the comparison matrix
   M(T) (|diagonal|, -|off-diagonal|), and M(T)^-1 e is one triangular
   solve with nonnegative terms. Complex moduli are bounded by |re| + |im|
   off the diagonal and max(|re|, |im|) on it. HUGE_VAL when there is no
   bound (a zero diagonal, overflow). y: n doubles of work. */
static double tri_inv_bound(const mrt_lm *F, int upper, int norm1, double *y)
{
    mrt_lint n = F->n, i, j;
    double mx = 0.0, s, d;
    const double *a = F->a;
#define TB_AB(i, j) (F->cx ? fabs(a[2 * ((i) + (j) * n)]) + fabs(a[2 * ((i) + (j) * n) + 1]) : fabs(a[(i) + (j) * n]))
#define TB_DG(i) (F->cx ? fmax(fabs(a[2 * ((i) + (i) * n)]), fabs(a[2 * ((i) + (i) * n) + 1])) : fabs(a[(i) + (i) * n]))
    if (upper && !norm1) {
        for (i = n - 1; i >= 0; i--) {
            for (s = 1.0, j = i + 1; j < n; j++) {
                s += TB_AB(i, j) * y[j];
            }
            d = TB_DG(i);
            if (!(d > 0.0)) {
                return HUGE_VAL;
            }
            y[i] = s / d;
            mx = y[i] > mx ? y[i] : mx;
        }
    } else if (upper) {
        for (j = 0; j < n; j++) {
            for (s = 1.0, i = 0; i < j; i++) {
                s += TB_AB(i, j) * y[i];
            }
            d = TB_DG(j);
            if (!(d > 0.0)) {
                return HUGE_VAL;
            }
            y[j] = s / d;
            mx = y[j] > mx ? y[j] : mx;
        }
    } else if (!norm1) {
        for (i = 0; i < n; i++) {
            for (s = 1.0, j = 0; j < i; j++) {
                s += TB_AB(i, j) * y[j];
            }
            y[i] = s;
            mx = s > mx ? s : mx;
        }
    } else {
        for (j = n - 1; j >= 0; j--) {
            for (s = 1.0, i = j + 1; i < n; i++) {
                s += TB_AB(i, j) * y[i];
            }
            y[j] = s;
            mx = s > mx ? s : mx;
        }
    }
#undef TB_AB
#undef TB_DG
    return mx < HUGE_VAL ? mx : HUGE_VAL;
}

/* MATLAB needs the rcond of a square solve only to decide its warnings
   (rcond < eps). LAPACK's estimate (xPOCON, xGECON) is never below the
   true rcond, up to rounding, so when a guaranteed lower bound of the
   true rcond is far above eps no warning can come and the estimate is
   left out: 1 and the bound in *rc. chol: F holds R of A = R'*R (1-norm);
   else the LU factors (1-norm, or the infinity norm when tr). */
static int rc_bound_ok(const mrt_lm *F, int chol, int tr, double anorm, double *w, double *rc)
{
    double b;
    if (chol) {
        b = tri_inv_bound(F, 1, 0, w);
        b = b < HUGE_VAL ? b * tri_inv_bound(F, 1, 1, w) : b;
    } else {
        b = tri_inv_bound(F, 1, !tr, w);
        b = b < HUGE_VAL ? b * tri_inv_bound(F, 0, !tr, w) : b;
    }
    if (!(b < HUGE_VAL) || !(anorm > 0.0) || !(anorm < HUGE_VAL)) {
        return 0;
    }
    *rc = 1.0 / (anorm * b);
    return *rc >= 0x1p-32;
}

/* tr: solve A.'*X = B with A's factors (mrdivide: B/A = (A.'\B.').'), the
   rcond then in the infinity norm */
static int solve_sq(mrt_ctx *c, const mrt_lm *A, mrt_lm *X, int how, int tr, int warn, double *rcout)
{
    const char *nrm = tr ? "I" : "1", *trs = tr ? "T" : "N";
    mrt_lint n = A->n, k = X->n, info = 0;
    mrt_lm F;
    lwork W;
    mrt_lint *ipiv = NULL;
    double wstk[WSTK_D];
    mrt_lint istk[2 * (WSTK_N + 1)];
    double rc = 0.0, anorm;
    int nf = mrt__lm_nonfinite(A), sing = 0, cx = A->cx, herm_tr;
    char uplo[2];
    uplo[1] = 0;
    if (how == S_AUTO) {
        if (is_lower(A)) {
            how = S_LT;
        } else if (is_upper(A)) {
            how = S_UT;
        } else if (mrt__lm_is_hermitian(A)) {
            how = diag_pos(A) ? S_CHOL : S_LDL;
            if (how == S_CHOL) {
                how = -S_CHOL;      /* Cholesky, LDL' when it fails */
            }
        } else {
            how = S_LU;
        }
    }
    if (mrt__lm_copy(c, A, cx, &F)) {
        return MRT_ERR;
    }
    herm_tr = tr && cx && (how == S_CHOL || how == -S_CHOL || how == S_LDL);
    if (herm_tr) {
        conj_lm(X);
    }
    if (n <= WSTK_N) {
        W.lw = 64 * (n + 1);
        W.heap = 0;
        W.w = wstk;
        W.iw = istk;
        ipiv = istk + (WSTK_N + 1);
        memset(ipiv, 0, (size_t)(n + 1) * sizeof(mrt_lint));
    } else {
        if (work_alloc(c, &W, n, cx)) {
            mrt__lm_free(&F);
            return MRT_ERR;
        }
        ipiv = (mrt_lint *)mrt__zmalloc((size_t)(n + 1), sizeof(mrt_lint));
        if (!ipiv) {
            mrt__lm_free(&F);
            work_free(&W);
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
    }
    if (how == S_UT || how == S_LT) {
        mrt_lint i;
        uplo[0] = how == S_UT ? 'U' : 'L';
        for (i = 0; i < n; i++) {
            if (lm_iszero(&F, i, i)) {
                sing = 1;
            }
        }
        if (!nf && !sing) {
            if (cx) {
                MRT_F77(ztrcon)(nrm, uplo, "N", &n, F.a, &n, &rc, W.w, RWORK(&W), &info MRT_SL3);
            } else {
                MRT_F77(dtrcon)(nrm, uplo, "N", &n, F.a, &n, &rc, W.w, W.iw, &info MRT_SL3);
            }
        }
        if (cx) {
            double one[2];
            one[0] = 1.0;
            one[1] = 0.0;
            MRT_F77(ztrsm)("L", uplo, trs, "N", &n, &k, one, F.a, &n, X->a, &n MRT_SL4);
        } else {
            double one = 1.0;
            MRT_F77(dtrsm)("L", uplo, trs, "N", &n, &k, &one, F.a, &n, X->a, &n MRT_SL4);
        }
    } else if (how == S_CHOL || how == -S_CHOL) {
        if (cx) {
            MRT_F77(zpotrf)("U", &n, F.a, &n, &info MRT_SL1);
        } else {
            MRT_F77(dpotrf)("U", &n, F.a, &n, &info MRT_SL1);
        }
        if (info != 0) {
            if (how == S_CHOL) {
                mrt__lm_free(&F);
                work_free(&W);
                if (W.heap) {
                    free(ipiv);
                }
                return mrt_error(c, "MATLAB:posdef", "Matrix must be positive definite.");
            }
            mrt__lm_free(&F);
            if (mrt__lm_copy(c, A, cx, &F)) {
                work_free(&W);
                if (W.heap) {
                    free(ipiv);
                }
                return MRT_ERR;
            }
            how = S_LDL;
        } else {
            if (!nf) {
                anorm = cx ? MRT_F77(zlanhe)("1", "U", &n, A->a, &n, RWORK(&W) MRT_SL2)
                           : MRT_F77(dlansy)("1", "U", &n, A->a, &n, W.w MRT_SL2);
                if ((!warn && !rcout) || (!rcout && rc_bound_ok(&F, 1, 0, anorm, W.w, &rc))) {
                    /* the estimate is not needed */
                } else if (cx) {
                    MRT_F77(zpocon)("U", &n, F.a, &n, &anorm, &rc, W.w, RWORK(&W), &info MRT_SL1);
                } else {
                    MRT_F77(dpocon)("U", &n, F.a, &n, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
                }
            }
            if (cx) {
                MRT_F77(zpotrs)("U", &n, &k, F.a, &n, X->a, &n, &info MRT_SL1);
            } else {
                MRT_F77(dpotrs)("U", &n, &k, F.a, &n, X->a, &n, &info MRT_SL1);
            }
        }
    }
    if (how == S_LDL) {
        mrt_lint lw = W.lw;
        if (cx) {
            MRT_F77(zhetrf)("U", &n, F.a, &n, ipiv, W.w, &lw, &info MRT_SL1);
        } else {
            MRT_F77(dsytrf)("U", &n, F.a, &n, ipiv, W.w, &lw, &info MRT_SL1);
        }
        sing = info > 0;
        if (!nf && !sing) {
            anorm = cx ? MRT_F77(zlanhe)("1", "U", &n, A->a, &n, RWORK(&W) MRT_SL2)
                       : MRT_F77(dlansy)("1", "U", &n, A->a, &n, W.w MRT_SL2);
            if (cx) {
                MRT_F77(zhecon)("U", &n, F.a, &n, ipiv, &anorm, &rc, W.w, &info MRT_SL1);
            } else {
                MRT_F77(dsycon)("U", &n, F.a, &n, ipiv, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
            }
        }
        if (cx) {
            MRT_F77(zhetrs)("U", &n, &k, F.a, &n, ipiv, X->a, &n, &info MRT_SL1);
        } else {
            MRT_F77(dsytrs)("U", &n, &k, F.a, &n, ipiv, X->a, &n, &info MRT_SL1);
        }
    } else if (how == S_LU) {
        if (cx) {
            MRT_F77(zgetrf)(&n, &n, F.a, &n, ipiv, &info);
        } else {
            MRT_F77(dgetrf)(&n, &n, F.a, &n, ipiv, &info);
        }
        sing = info > 0;
        if (!nf && !sing) {
            anorm = cx ? MRT_F77(zlange)(nrm, &n, &n, A->a, &n, RWORK(&W) MRT_SL1)
                       : MRT_F77(dlange)(nrm, &n, &n, A->a, &n, W.w MRT_SL1);
            if ((!warn && !rcout) || (!rcout && rc_bound_ok(&F, 0, tr, anorm, W.w, &rc))) {
                /* the estimate is not needed */
            } else if (cx) {
                MRT_F77(zgecon)(nrm, &n, F.a, &n, &anorm, &rc, W.w, RWORK(&W), &info MRT_SL1);
            } else {
                MRT_F77(dgecon)(nrm, &n, F.a, &n, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
            }
        }
        if (cx) {
            MRT_F77(zgetrs)(trs, &n, &k, F.a, &n, ipiv, X->a, &n, &info MRT_SL1);
        } else {
            MRT_F77(dgetrs)(trs, &n, &k, F.a, &n, ipiv, X->a, &n, &info MRT_SL1);
        }
    }
    if (herm_tr) {
        conj_lm(X);
    }
    if (nf == 1) {
        rc = NAN;
    } else if (nf == 2 || sing) {
        rc = 0.0;
    }
    if (warn) {
        rcond_warn(c, rc);
    }
    if (rcout) {
        *rcout = rc;
    }
    mrt__lm_free(&F);
    work_free(&W);
    if (W.heap) {
        free(ipiv);
    }
    return 0;
}

/* ---- rectangular solve: QR with column pivoting ------------------------------ */
static int solve_qr(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *X, int warn, double *rankout)
{
    mrt_lint m = A->m, n = A->n, k = B->n, mn = m < n ? m : n, info = 0, lw, r = 0, i, j;
    mrt_lm F, C;
    mrt_lint *jpvt = NULL;
    double *tau = NULL, *work = NULL, *rwork = NULL, tol, q[2];
    int cx = A->cx;
    if (mrt__lm_copy(c, A, cx, &F)) {
        return MRT_ERR;
    }
    if (mrt__lm_copy(c, B, cx, &C)) {
        mrt__lm_free(&F);
        return MRT_ERR;
    }
    jpvt = (mrt_lint *)mrt__zmalloc((size_t)n + 1, sizeof(mrt_lint));
    tau = (double *)mrt__zmalloc(2 * ((size_t)mn + 1), sizeof(double));
    rwork = (double *)mrt__zmalloc(2 * ((size_t)n + 1), sizeof(double));
    lw = -1;
    if (cx) {
        MRT_F77(zgeqp3)(&m, &n, F.a, &m, jpvt, tau, q, &lw, rwork, &info);
    } else {
        MRT_F77(dgeqp3)(&m, &n, F.a, &m, jpvt, tau, q, &lw, &info);
    }
    lw = (mrt_lint)q[0] + 64 * (n + k + 1);
    work = (double *)mrt__zmalloc(2 * (size_t)lw, sizeof(double));
    if (!jpvt || !tau || !rwork || !work) {
        mrt__lm_free(&F);
        mrt__lm_free(&C);
        free(jpvt);
        free(tau);
        free(rwork);
        free(work);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (cx) {
        MRT_F77(zgeqp3)(&m, &n, F.a, &m, jpvt, tau, work, &lw, rwork, &info);
    } else {
        MRT_F77(dgeqp3)(&m, &n, F.a, &m, jpvt, tau, work, &lw, &info);
    }
    tol = (double)(m > n ? m : n) * DBL_EPSILON * lm_abs(&F, 0, 0);
    while (r < mn && lm_abs(&F, r, r) > tol) {
        r++;
    }
    if (warn && r < mn) {
        mrt_warning(c, "MATLAB:rankDeficientMatrix", "Rank deficient, rank = %d, tol = % e.", (int)r, tol);
    }
    if (rankout) {
        *rankout = (double)r;
    }
    if (cx) {
        MRT_F77(zunmqr)("L", "C", &m, &k, &mn, F.a, &m, tau, C.a, &m, work, &lw, &info MRT_SL2);
    } else {
        MRT_F77(dormqr)("L", "T", &m, &k, &mn, F.a, &m, tau, C.a, &m, work, &lw, &info MRT_SL2);
    }
    if (r > 0) {
        if (cx) {
            double one[2];
            one[0] = 1.0;
            one[1] = 0.0;
            MRT_F77(ztrsm)("L", "U", "N", "N", &r, &k, one, F.a, &m, C.a, &m MRT_SL4);
        } else {
            double one = 1.0;
            MRT_F77(dtrsm)("L", "U", "N", "N", &r, &k, &one, F.a, &m, C.a, &m MRT_SL4);
        }
    }
    if (mrt__lm_alloc(c, X, n, k, cx) == 0) {
        for (j = 0; j < k; j++) {
            for (i = 0; i < r; i++) {
                mrt_int row = jpvt[i] - 1;
                if (cx) {
                    LM_ZR(X, row, j) = LM_ZR(&C, i, j);
                    LM_ZI(X, row, j) = LM_ZI(&C, i, j);
                } else {
                    LM_RE(X, row, j) = LM_RE(&C, i, j);
                }
            }
        }
    }
    mrt__lm_free(&F);
    mrt__lm_free(&C);
    free(jpvt);
    free(tau);
    free(rwork);
    free(work);
    return X->a ? 0 : MRT_ERR;
}

/* X = A\B; how: S_AUTO (mldivide), S_QR or a forced square method;
   aux: rcond (square) or rank (QR) */
static int solve_gen(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *X, int how, int tr, int warn, double *aux)
{
    mrt_lm Bw, Xr;
    int split = 0, rc;
    X->a = NULL;
    if (A->m == 0 || A->n == 0 || B->n == 0) {
        if (aux) {
            *aux = A->m == A->n && how != S_QR ? HUGE_VAL : 0.0;
        }
        return mrt__lm_alloc(c, X, A->n, B->n, A->cx || B->cx);
    }
    if (A->cx || !B->cx) {
        rc = mrt__lm_copy(c, B, A->cx, &Bw);
    } else {
        rc = split_cx(c, B, &Bw);
        split = 1;
    }
    if (rc) {
        return MRT_ERR;
    }
    if (A->m == A->n && how != S_QR) {
        rc = solve_sq(c, A, &Bw, how, tr, warn, aux);
        Xr = Bw;
        Bw.a = NULL;
    } else {
        rc = solve_qr(c, A, &Bw, &Xr, warn, aux);
        mrt__lm_free(&Bw);
    }
    if (rc) {
        mrt__lm_free(&Bw);
        return MRT_ERR;
    }
    if (split) {
        rc = join_cx(c, &Xr, X);
        mrt__lm_free(&Xr);
        return rc;
    }
    *X = Xr;
    return 0;
}

int mrt__lm_solve(mrt_ctx *c, const mrt_lm *A, const mrt_lm *B, mrt_lm *X)
{
    return solve_gen(c, A, B, X, S_AUTO, 0, 1, NULL);
}

int mrt__lm_rdivide(mrt_ctx *c, const mrt_lm *B, const mrt_lm *A, mrt_lm *X)
{
    mrt_lm At, Bt, Xt;
    int rc;
    X->a = NULL;
    if (A->m == A->n) {
        At = *A;
        At.a = NULL;
    } else if (mrt__lm_transpose(c, A, 0, &At)) {
        return MRT_ERR;
    }
    if (mrt__lm_transpose(c, B, 0, &Bt)) {
        mrt__lm_free(&At);
        return MRT_ERR;
    }
    rc = A->m == A->n ? solve_gen(c, A, &Bt, &Xt, S_AUTO, 1, 1, NULL)
                      : solve_gen(c, &At, &Bt, &Xt, S_AUTO, 0, 1, NULL);
    mrt__lm_free(&At);
    mrt__lm_free(&Bt);
    if (rc) {
        return MRT_ERR;
    }
    rc = mrt__lm_transpose(c, &Xt, 0, X);
    mrt__lm_free(&Xt);
    return rc;
}

/* ---- inverse ---------------------------------------------------------------- */
int mrt__lm_inv(mrt_ctx *c, const mrt_lm *A, mrt_lm *X)
{
    mrt_lint n = A->n, info = 0, lw, i, j;
    lwork W;
    mrt_lint *ipiv;
    double rc = 0.0, anorm, fill = 0.0;
    int nf = mrt__lm_nonfinite(A), herm = mrt__lm_is_hermitian(A), cx = A->cx, sing = 0;
    X->a = NULL;
    if (n == 0) {
        return mrt__lm_alloc(c, X, 0, 0, cx);
    }
    if (mrt__lm_copy(c, A, cx, X)) {
        return MRT_ERR;
    }
    if (work_alloc(c, &W, n, cx)) {
        mrt__lm_free(X);
        return MRT_ERR;
    }
    ipiv = (mrt_lint *)mrt__zmalloc((size_t)n + 1, sizeof(mrt_lint));
    if (!ipiv) {
        mrt__lm_free(X);
        work_free(&W);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    lw = W.lw;
    if (herm) {
        if (cx) {
            MRT_F77(zhetrf)("U", &n, X->a, &n, ipiv, W.w, &lw, &info MRT_SL1);
        } else {
            MRT_F77(dsytrf)("U", &n, X->a, &n, ipiv, W.w, &lw, &info MRT_SL1);
        }
        sing = info > 0;
        if (!sing) {
            if (!nf) {
                anorm = cx ? MRT_F77(zlanhe)("1", "U", &n, A->a, &n, RWORK(&W) MRT_SL2)
                           : MRT_F77(dlansy)("1", "U", &n, A->a, &n, W.w MRT_SL2);
                if (cx) {
                    MRT_F77(zhecon)("U", &n, X->a, &n, ipiv, &anorm, &rc, W.w, &info MRT_SL1);
                } else {
                    MRT_F77(dsycon)("U", &n, X->a, &n, ipiv, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
                }
            }
            if (cx) {
                MRT_F77(zhetri)("U", &n, X->a, &n, ipiv, W.w, &info MRT_SL1);
            } else {
                MRT_F77(dsytri)("U", &n, X->a, &n, ipiv, W.w, &info MRT_SL1);
            }
            for (j = 0; j < n; j++) {
                for (i = j + 1; i < n; i++) {
                    if (cx) {
                        LM_ZR(X, i, j) = LM_ZR(X, j, i);
                        LM_ZI(X, i, j) = -LM_ZI(X, j, i);
                    } else {
                        LM_RE(X, i, j) = LM_RE(X, j, i);
                    }
                }
            }
        }
    } else {
        if (cx) {
            MRT_F77(zgetrf)(&n, &n, X->a, &n, ipiv, &info);
        } else {
            MRT_F77(dgetrf)(&n, &n, X->a, &n, ipiv, &info);
        }
        sing = info > 0;
        if (!sing) {
            if (!nf) {
                anorm = cx ? MRT_F77(zlange)("1", &n, &n, A->a, &n, RWORK(&W) MRT_SL1)
                           : MRT_F77(dlange)("1", &n, &n, A->a, &n, W.w MRT_SL1);
                if (rc_bound_ok(X, 0, 0, anorm, W.w, &rc)) {
                    /* only the warning needs rcond: no estimate */
                } else if (cx) {
                    MRT_F77(zgecon)("1", &n, X->a, &n, &anorm, &rc, W.w, RWORK(&W), &info MRT_SL1);
                } else {
                    MRT_F77(dgecon)("1", &n, X->a, &n, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
                }
            }
            if (cx) {
                MRT_F77(zgetri)(&n, X->a, &n, ipiv, W.w, &lw, &info);
            } else {
                MRT_F77(dgetri)(&n, X->a, &n, ipiv, W.w, &lw, &info);
            }
        }
    }
    if (sing) {
        fill = HUGE_VAL;
    } else if (nf == 1) {
        fill = NAN;
    }
    if (fill != 0.0) {
        mrt_lint cnt = n * n;
        for (i = 0; i < cnt; i++) {
            if (cx) {
                X->a[2 * i] = fill;
                X->a[2 * i + 1] = 0.0;
            } else {
                X->a[i] = fill;
            }
        }
        mrt_warning(c, "MATLAB:singularMatrix", "Matrix is singular to working precision.");
    } else {
        rcond_warn(c, nf ? 0.0 : rc);
    }
    work_free(&W);
    free(ipiv);
    return 0;
}

/* ---- argument checks ---------------------------------------------------------- */
int mrt__lin_arg(mrt_ctx *c, const mrt_val *v, const char *fn, int conv, mrt_lm *A)
{
    A->a = NULL;
    if (v->cls != MRT_DOUBLE && !(conv && (v->cls == MRT_LOGICAL || v->cls == MRT_CHAR))) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.",
                         fn, mrt_class_name(v));
    }
    if (v->nd > 2) {
        char id[96];
        /* MATLAB's own identifiers where they differ from the pattern */
        if (strcmp(fn, "eig") == 0) {
            return mrt_error(c, "MATLAB:eig:inputMustBe2DStandard", "Input array must be 2-dimensional.");
        }
        if (strcmp(fn, "expm") == 0) {
            return mrt_error(c, "MATLAB:expectedSquare", "Expected input to be a square matrix.");
        }
        if (strcmp(fn, "trace") == 0) {
            return mrt_error(c, "MATLAB:trace:square", "Matrix must be square.");
        }
        sprintf(id, "MATLAB:%.40s:inputMustBe2D", fn);
        return mrt_error(c, id, "Input must be 2-D.");
    }
    return mrt__lm_from(c, v, v->cls == MRT_DOUBLE && v->cplx, A);
}

int mrt__lin_square(mrt_ctx *c, const mrt_lm *A)
{
    if (A->m != A->n) {
        return mrt_error(c, "MATLAB:square", "Matrix must be square.");
    }
    return 0;
}

static int ret_lm(mrt_ctx *c, mrt_val **out, mrt_lm *X)
{
    mrt_val *v = mrt__lm_val(c, X, 1);
    mrt__lm_free(X);
    if (!v) {
        return MRT_ERR;
    }
    out[0] = v;
    return 0;
}

static int numeric_ok(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int undefined_op(mrt_ctx *c, const char *op, const mrt_val *a, const mrt_val *b)
{
    const mrt_val *bad = numeric_ok(a) ? b : a;
    return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined operator '%s' for input arguments of type '%s'.", op,
                     mrt_class_name(bad));
}

/* ---- builtins ------------------------------------------------------------------ */
/* a' * b of a real double vector a (two or more elements) and a real double
   2-D b with a matching non-scalar shape: the dgemm call mtimes makes on a
   transposed copy of a (whose data is a's), without the copy; 1: not this
   case (nothing done) */
int mrt__tmtimes_fast(mrt_ctx *c, const mrt_val *a, const mrt_val *b, mrt_val **out)
{
    mrt_lint m, k, n;
    double one = 1.0, zero = 0.0;
    mrt_val *y;
    if (a->cls != MRT_DOUBLE || a->cplx || a->nd != 2 || (a->dim[0] != 1 && a->dim[1] != 1) || a->n < 2 ||
        b->cls != MRT_DOUBLE || b->cplx || b->nd != 2 || b->n < 2) {
        return 1;
    }
    m = a->dim[1];   /* a' is m-by-k */
    k = a->dim[0];
    n = b->dim[1];
    if (b->dim[0] != k) {
        return 1;
    }
    y = mrt_new2(c, MRT_DOUBLE, 0, (mrt_int)m, (mrt_int)n);
    if (!y) {
        return MRT_ERR;
    }
    if (m > 0 && n > 0 && k > 0) {
        MRT_F77(dgemm)("N", "N", &m, &n, &k, &one, (double *)a->data, &m, (double *)b->data, &k, &zero,
                       (double *)y->data, &m MRT_SL2);
    }
    *out = y;
    return 0;
}

int mrt_bi_mtimes(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, B, C;
    int rc;
    MRT_ARGS(2, 2, 1);
    if (!numeric_ok(in[0]) || !numeric_ok(in[1])) {
        return undefined_op(c, "*", in[0], in[1]);
    }
    if (mrt_is_scalar(in[0]) || mrt_is_scalar(in[1])) {
        /* (no object or single/integer input reaches here: mrt_g_bi and
           mrt_call dispatch those first). A complex scalar times a
           matrix multiplies as times with its zero imaginary part of
           the other sign (R2019b, temel3 mtimes_s / s_mtimes: the signs
           of the zeros and the NaN parts of Inf * 0) */
        int si = mrt_is_scalar(in[1]) && !mrt_is_scalar(in[0]) ? 1 : 0;
        const mrt_val *s = in[si];
        if (!mrt_is_scalar(in[1 - si]) && s->cls == MRT_DOUBLE && s->cplx && ((const double *)s->data)[1] == 0.0) {
            mrt_val *t = mrt_new2(c, MRT_DOUBLE, 1, 1, 1), *a2[2];
            if (!t) {
                return MRT_ERR;
            }
            ((double *)t->data)[0] = ((const double *)s->data)[0];
            ((double *)t->data)[1] = -((const double *)s->data)[1];
            a2[0] = in[0];
            a2[1] = in[1];
            a2[si] = t;
            rc = mrt_bi_times(c, nout, out, 2, a2);
            mrt_free(t);
            return rc;
        }
        return mrt_bi_times(c, nout, out, nin, in);
    }
    if (in[0]->nd > 2 || in[1]->nd > 2) {
        return mrt_error(c, "MATLAB:mtimes:inputsMustBe2D",
                         "Arguments must be 2-D, or at least one argument must be scalar. Use TIMES (.*) for elementwise multiplication.");
    }
    if (in[0]->dim[1] != in[1]->dim[0]) {
        return mrt_error(c, "MATLAB:innerdim",
                         "Incorrect dimensions for matrix multiplication. Check that the number of columns in the first matrix matches the number of rows in the second matrix. To perform elementwise multiplication, use '.*'.");
    }
    if (in[0]->cls == MRT_DOUBLE && in[1]->cls == MRT_DOUBLE) {
        /* double matrices: the BLAS calls of mrt__lm_mul on the values' own
           data, written straight into the result (no work copies) */
        mrt_lint m = in[0]->dim[0], k = in[0]->dim[1], n = in[1]->dim[1];
        int cx = in[0]->cplx || in[1]->cplx;
        mrt_val *y = mrt_new2(c, MRT_DOUBLE, cx, (mrt_int)m, (mrt_int)n);
        if (!y) {
            return MRT_ERR;
        }
        if (m > 0 && n > 0 && k > 0 &&
            mul_raw(c, (const double *)in[0]->data, in[0]->cplx, (const double *)in[1]->data, in[1]->cplx, m, k, n,
                    (double *)y->data)) {
            mrt_free(y);
            return MRT_ERR;
        }
        if (cx && mrt_clean_complex(c, &y)) {
            mrt_free(y);
            return MRT_ERR;
        }
        out[0] = y;
        return 0;
    }
    if (mrt__lm_from(c, in[0], in[0]->cls == MRT_DOUBLE && in[0]->cplx, &A)) {
        return MRT_ERR;
    }
    if (mrt__lm_from(c, in[1], in[1]->cls == MRT_DOUBLE && in[1]->cplx, &B)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    rc = mrt__lm_mul(c, &A, &B, &C);
    mrt__lm_free(&A);
    mrt__lm_free(&B);
    if (rc) {
        return MRT_ERR;
    }
    return ret_lm(c, out, &C);
}

/* a work matrix of a 2-D numeric value for routines that only read it: a
   double value's own data (no copy), other classes converted */
static int lm_in(mrt_ctx *c, const mrt_val *v, mrt_lm *A)
{
    if (v->cls == MRT_DOUBLE) {
        A->m = mrt_rows(v);
        A->n = mrt_cols(v);
        A->cx = v->cplx != 0;
        A->a = (double *)v->data;
        return 0;
    }
    return mrt__lm_from(c, v, 0, A);
}

static void lm_in_free(const mrt_val *v, mrt_lm *A)
{
    if (v->cls != MRT_DOUBLE) {
        mrt__lm_free(A);
    }
    A->a = NULL;
}

static int divide(mrt_ctx *c, mrt_val **out, mrt_val *const *in, int left)
{
    mrt_lm A, B, X;
    int rc;
    const mrt_val *a = left ? in[0] : in[1];   /* the matrix being "inverted" */
    const mrt_val *b = left ? in[1] : in[0];
    if (!numeric_ok(in[0]) || !numeric_ok(in[1])) {
        return undefined_op(c, left ? "\\" : "/", in[0], in[1]);
    }
    if (mrt_is_scalar(a)) {
        return mrt_call(c, left ? "ldivide" : "rdivide", 1, out, 2, in);
    }
    if (in[0]->nd > 2 || in[1]->nd > 2) {
        return mrt_error(c, left ? "MATLAB:mldivide:inputsMustBe2D" : "MATLAB:mrdivide:inputsMustBe2D",
                         left ? "Arguments must be 2-D, or at least one argument must be scalar. Use LDIVIDE (.\\) for elementwise left division."
                              : "Arguments must be 2-D, or at least one argument must be scalar. Use RDIVIDE (./) for elementwise right division.");
    }
    if (left ? a->dim[0] != b->dim[0] : a->dim[1] != b->dim[1]) {
        return mrt_error(c, "MATLAB:dimagree", "Matrix dimensions must agree.");
    }
    if (lm_in(c, a, &A)) {
        return MRT_ERR;
    }
    if (lm_in(c, b, &B)) {
        lm_in_free(a, &A);
        return MRT_ERR;
    }
    /* (the solvers only read A and B) */
    rc = left ? mrt__lm_solve(c, &A, &B, &X) : mrt__lm_rdivide(c, &B, &A, &X);
    lm_in_free(a, &A);
    lm_in_free(b, &B);
    if (rc) {
        return MRT_ERR;
    }
    return ret_lm(c, out, &X);
}

int mrt_bi_mldivide(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(2, 2, 1);
    return divide(c, out, in, 1);
}

int mrt_bi_mrdivide(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(2, 2, 1);
    return divide(c, out, in, 0);
}

int mrt_bi_inv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, X;
    int rc;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "inv", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    {
        /* MATLAB: NaN anywhere gives an all-NaN inverse (and the warning) */
        mrt_int k, cnt = (mrt_int)A.m * A.n * (A.cx ? 2 : 1);
        for (k = 0; k < cnt && A.a[k] == A.a[k]; k++) {
        }
        if (k < cnt) {
            mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, A.m, A.n);
            mrt__lm_free(&A);
            if (!y) {
                return MRT_ERR;
            }
            for (k = 0; k < y->n; k++) {
                mrt_re(y)[k] = NAN;
            }
            mrt_warning(c, "MATLAB:singularMatrix", "Matrix is singular to working precision.");
            return mrt__ret(out, y);
        }
    }
    rc = mrt__lm_inv(c, &A, &X);
    mrt__lm_free(&A);
    if (rc) {
        return MRT_ERR;
    }
    return ret_lm(c, out, &X);
}

int mrt_bi_det(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A;
    mrt_lint n, info = 0, i;
    mrt_lint *ipiv;
    double dr = 1.0, di = 0.0;
    mrt_val *v;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "det", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    ipiv = (mrt_lint *)mrt__zmalloc((size_t)n + 1, sizeof(mrt_lint));
    if (!ipiv) {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (n > 0) {
        if (A.cx) {
            MRT_F77(zgetrf)(&n, &n, A.a, &n, ipiv, &info);
        } else {
            MRT_F77(dgetrf)(&n, &n, A.a, &n, ipiv, &info);
        }
    }
    for (i = 0; i < n; i++) {
        if (A.cx) {
            double ur = LM_ZR(&A, i, i), ui = LM_ZI(&A, i, i);
            double t = dr * ur - di * ui;
            di = dr * ui + di * ur;
            dr = t;
        } else {
            dr *= LM_RE(&A, i, i);
        }
        if (ipiv[i] != i + 1) {
            dr = -dr;
            di = -di;
        }
    }
    v = A.cx && di != 0.0 ? mrt_cscalar(c, dr, di) : mrt_scalar(c, dr);
    mrt__lm_free(&A);
    free(ipiv);
    return mrt__ret(out, v);
}

int mrt_bi_trace(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A;
    mrt_int i;
    double sr = 0.0, si = 0.0;
    mrt_val *v;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "trace", 1, &A)) {
        return MRT_ERR;
    }
    if (A.m != A.n) {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:trace:square", "Matrix must be square.");
    }
    for (i = 0; i < A.n; i++) {
        if (A.cx) {
            sr += LM_ZR(&A, i, i);
            si += LM_ZI(&A, i, i);
        } else {
            sr += LM_RE(&A, i, i);
        }
    }
    v = A.cx && si != 0.0 ? mrt_cscalar(c, sr, si) : mrt_scalar(c, sr);
    mrt__lm_free(&A);
    return mrt__ret(out, v);
}

int mrt_bi_rcond(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A;
    mrt_lint n, info = 0;
    lwork W;
    mrt_lint *ipiv;
    double rc = 0.0, anorm;
    int nf;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "rcond", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    nf = mrt__lm_nonfinite(&A);
    if (n == 0 || nf) {
        mrt__lm_free(&A);
        return mrt__ret(out, mrt_scalar(c, n == 0 ? HUGE_VAL : nf == 1 ? NAN : 0.0));
    }
    if (work_alloc(c, &W, n, A.cx)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    ipiv = (mrt_lint *)mrt__zmalloc((size_t)n + 1, sizeof(mrt_lint));
    if (!ipiv) {
        mrt__lm_free(&A);
        work_free(&W);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    anorm = A.cx ? MRT_F77(zlange)("1", &n, &n, A.a, &n, RWORK(&W) MRT_SL1)
                 : MRT_F77(dlange)("1", &n, &n, A.a, &n, W.w MRT_SL1);
    if (A.cx) {
        MRT_F77(zgetrf)(&n, &n, A.a, &n, ipiv, &info);
    } else {
        MRT_F77(dgetrf)(&n, &n, A.a, &n, ipiv, &info);
    }
    if (info == 0) {
        if (A.cx) {
            MRT_F77(zgecon)("1", &n, A.a, &n, &anorm, &rc, W.w, RWORK(&W), &info MRT_SL1);
        } else {
            MRT_F77(dgecon)("1", &n, A.a, &n, &anorm, &rc, W.w, W.iw, &info MRT_SL1);
        }
    }
    mrt__lm_free(&A);
    work_free(&W);
    free(ipiv);
    return mrt__ret(out, mrt_scalar(c, rc));
}

/* linsolve(A, B, opts): LU (square) or QR (rectangular) unless opts says
   otherwise; [X, r] returns rcond or rank instead of warning */
static int opt_flag(mrt_ctx *c, const mrt_val *s, const char *name, int *val)
{
    int f = mrt__field_index(s, name);
    const mrt_val *v;
    *val = 0;
    if (f < 0) {
        return 0;
    }
    v = ((mrt_val **)s->data)[f];
    if (!(v->cls == MRT_LOGICAL || v->cls == MRT_DOUBLE) || v->n != 1 || (v->cls == MRT_DOUBLE && v->cplx)) {
        return mrt_error(c, "MATLAB:linsolve:InvalidOptions", "Field values of the options structure must be scalar logicals.");
    }
    *val = mrt__getd(v, 0) != 0.0;
    return 0;
}

int mrt_bi_linsolve(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, B, X, T;
    int how, lt = 0, ut = 0, uh = 0, sym = 0, pd = 0, rect = 0, ta = 0, rc;
    double aux = 0.0;
    MRT_ARGS(2, 3, 2);
    if (in[0]->cls != MRT_DOUBLE || in[1]->cls != MRT_DOUBLE) {
        return mrt_error(c, "MATLAB:linsolve:inputType", "Inputs must be floating point matrices.");
    }
    if (nin == 3) {
        const mrt_val *s = in[2];
        if (s->cls != MRT_STRUCT || s->n != 1) {
            return mrt_error(c, "MATLAB:linsolve:InvalidOptions", "Third input must be a structure.");
        }
        if (opt_flag(c, s, "LT", &lt) || opt_flag(c, s, "UT", &ut) || opt_flag(c, s, "UHESS", &uh) ||
            opt_flag(c, s, "SYM", &sym) || opt_flag(c, s, "POSDEF", &pd) || opt_flag(c, s, "RECT", &rect) ||
            opt_flag(c, s, "TRANSA", &ta)) {
            return MRT_ERR;
        }
    }
    if (mrt__lin_arg(c, in[0], "linsolve", 0, &A)) {
        return MRT_ERR;
    }
    if (ta) {
        if (mrt__lm_transpose(c, &A, 1, &T)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        mrt__lm_free(&A);
        A = T;
    }
    if (in[1]->nd > 2 || A.m != in[1]->dim[0]) {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:dimagree", "Matrix dimensions must agree.");
    }
    if (mrt__lm_from(c, in[1], in[1]->cplx, &B)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    if (A.m != A.n || rect) {
        how = S_QR;
    } else if (ut) {
        how = S_UT;
    } else if (lt) {
        how = S_LT;
    } else if (sym && pd) {
        how = S_CHOL;
    } else if (sym) {
        how = S_LDL;
    } else {
        (void)uh;
        how = S_LU;
    }
    rc = solve_gen(c, &A, &B, &X, how, 0, nout < 2, &aux);
    mrt__lm_free(&A);
    mrt__lm_free(&B);
    if (rc) {
        return MRT_ERR;
    }
    if (ret_lm(c, out, &X)) {
        return MRT_ERR;
    }
    if (nout >= 2) {
        out[1] = mrt_scalar(c, aux);
        if (!out[1]) {
            mrt_free(out[0]);
            out[0] = NULL;
            return MRT_ERR;
        }
    }
    return 0;
}
