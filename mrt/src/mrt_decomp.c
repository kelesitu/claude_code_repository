/*
 * mrt_decomp.c - factorizations and SVD-based functions on LAPACK:
 * lu, chol, qr, svd, norm, vecnorm, cond, rank, null, orth, pinv.
 *
 *   lu    xGETRF (one output: its packed result)
 *   chol  xPOTRF on the upper (or lower) triangle
 *   qr    xGEQRF / xORGQR (one output: the packed xGEQRF result),
 *         xGEQP3 with three outputs
 *   svd   xGESDD
 * rank/null/orth/pinv/cond use the singular values with MATLAB's documented
 * tolerances (max(size(A))*eps(max(s))).
 */
#include "mrt_linalg.h"

#include <float.h>
#if defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#define VN_SSE2 1
#else
#define VN_SSE2 0
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xcalloc(mrt_ctx *c, size_t n, size_t sz)
{
    void *p = mrt__zmalloc(n ? n : 1u, sz);
    if (!p) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return p;
}

static int put(mrt_ctx *c, mrt_val **out, int k, mrt_lm *X)
{
    out[k] = mrt__lm_val(c, X, 1);
    mrt__lm_free(X);
    return out[k] ? 0 : MRT_ERR;
}

static void free_outs(mrt_val **out, int k)
{
    int i;
    for (i = 0; i < k; i++) {
        mrt_free(out[i]);
        out[i] = NULL;
    }
}

/* eps(x) */
static double eps_of(double x)
{
    int e;
    double r;
    x = fabs(x);
    if (x != x || x - x != 0.0) {
        return NAN;
    }
    if (x < DBL_MIN) {
        return 4.9406564584124654e-324;
    }
    (void)frexp(x, &e);
    r = ldexp(1.0, e - 53);
    return r;
}

/* ---- lu -------------------------------------------------------------------- */
int mrt_bi_lu(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, L, U, P;
    mrt_lint m, n, mn, info = 0, i, j;
    mrt_lint *ipiv = NULL, *perm = NULL;
    int vec = 0, cx;
    MRT_ARGS(1, 2, 3);
    if (nin == 2) {
        if (mrt_is_string(in[1], "vector")) {
            vec = 1;
        } else if (!mrt_is_string(in[1], "matrix")) {
            return mrt_error(c, "MATLAB:lu:invalidOption", "Invalid option. Option must be 'vector' or 'matrix'.");
        }
    }
    if (mrt__lin_arg(c, in[0], "lu", 0, &A)) {
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    mn = m < n ? m : n;
    cx = A.cx;
    ipiv = (mrt_lint *)xcalloc(c, (size_t)mn + 1, sizeof(mrt_lint));
    perm = (mrt_lint *)xcalloc(c, (size_t)m + 1, sizeof(mrt_lint));
    if (!ipiv || !perm) {
        free(ipiv);
        free(perm);
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    if (mn > 0) {
        if (cx) {
            MRT_F77(zgetrf)(&m, &n, A.a, &m, ipiv, &info);
        } else {
            MRT_F77(dgetrf)(&m, &n, A.a, &m, ipiv, &info);
        }
    }
    if (nout <= 1) {
        free(ipiv);
        free(perm);
        return put(c, out, 0, &A);
    }
    for (i = 0; i < m; i++) {
        perm[i] = i;
    }
    for (i = 0; i < mn; i++) {
        mrt_lint t = perm[i];
        perm[i] = perm[ipiv[i] - 1];
        perm[ipiv[i] - 1] = t;
    }
    L.a = U.a = P.a = NULL;
    if (mrt__lm_alloc(c, &L, m, mn, cx) || mrt__lm_alloc(c, &U, mn, n, cx)) {
        goto fail;
    }
    /* L: row i of the factor goes to row perm[i] for [L,U] = lu(A) */
    for (j = 0; j < mn; j++) {
        for (i = 0; i < m; i++) {
            mrt_lint r = nout == 2 ? perm[i] : i;
            if (i == j) {
                if (cx) {
                    LM_ZR(&L, r, j) = 1.0;
                } else {
                    LM_RE(&L, r, j) = 1.0;
                }
            } else if (i > j) {
                if (cx) {
                    LM_ZR(&L, r, j) = LM_ZR(&A, i, j);
                    LM_ZI(&L, r, j) = LM_ZI(&A, i, j);
                } else {
                    LM_RE(&L, r, j) = LM_RE(&A, i, j);
                }
            }
        }
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i <= j && i < mn; i++) {
            if (cx) {
                LM_ZR(&U, i, j) = LM_ZR(&A, i, j);
                LM_ZI(&U, i, j) = LM_ZI(&A, i, j);
            } else {
                LM_RE(&U, i, j) = LM_RE(&A, i, j);
            }
        }
    }
    if (nout == 3) {
        if (vec) {
            if (mrt__lm_alloc(c, &P, 1, m, 0)) {
                goto fail;
            }
            for (i = 0; i < m; i++) {
                P.a[i] = (double)(perm[i] + 1);
            }
        } else {
            if (mrt__lm_alloc(c, &P, m, m, 0)) {
                goto fail;
            }
            for (i = 0; i < m; i++) {
                LM_RE(&P, i, perm[i]) = 1.0;
            }
        }
    }
    mrt__lm_free(&A);
    free(ipiv);
    free(perm);
    if (put(c, out, 0, &L)) {
        mrt__lm_free(&U);
        mrt__lm_free(&P);
        return MRT_ERR;
    }
    if (put(c, out, 1, &U)) {
        mrt__lm_free(&P);
        free_outs(out, 1);
        return MRT_ERR;
    }
    if (nout == 3 && put(c, out, 2, &P)) {
        free_outs(out, 2);
        return MRT_ERR;
    }
    return 0;
fail:
    mrt__lm_free(&A);
    mrt__lm_free(&L);
    mrt__lm_free(&U);
    mrt__lm_free(&P);
    free(ipiv);
    free(perm);
    return MRT_ERR;
}

/* ---- chol -------------------------------------------------------------------- */
int mrt_bi_chol(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, R;
    mrt_lint n, info = 0, i, j, k, bad = 0;
    int lower = 0;
    MRT_ARGS(1, 2, 2);
    if (nin == 2) {
        if (mrt_is_string(in[1], "lower")) {
            lower = 1;
        } else if (!mrt_is_string(in[1], "upper")) {
            return mrt_error(c, "MATLAB:chol:invalidOption", "Shape flag must be 'upper' or 'lower'.");
        }
    }
    if (mrt__lin_arg(c, in[0], "chol", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    if (A.cx) {
        for (i = 0; i < n && !bad; i++) {
            if (LM_ZI(&A, i, i) != 0.0) {
                bad = i + 1;
            }
        }
        if (bad && nout < 2) {
            mrt__lm_free(&A);
            return mrt_error(c, "MATLAB:chol:matrixMustBePosDefWithRealDiag",
                             "Matrix must be positive definite with real diagonal.");
        }
    }
    if (n > 0) {
        if (A.cx) {
            MRT_F77(zpotrf)(lower ? "L" : "U", &n, A.a, &n, &info MRT_SL1);
        } else {
            MRT_F77(dpotrf)(lower ? "L" : "U", &n, A.a, &n, &info MRT_SL1);
        }
    }
    /* a NaN pivot is a failure (reference xPOTRF checks it, some optimized
       kernels do not) */
    for (i = 0; i < n && info == 0; i++) {
        double d = A.cx ? LM_ZR(&A, i, i) : LM_RE(&A, i, i);
        if (d != d) {
            info = i + 1;
        }
    }
    if (bad && (info == 0 || bad < info)) {
        info = bad;
    }
    if (info > 0 && nout < 2) {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:posdef", "Matrix must be positive definite.");
    }
    k = info > 0 ? info - 1 : n;
    if (mrt__lm_alloc(c, &R, k, k, A.cx)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    for (j = 0; j < k; j++) {
        for (i = 0; i < k; i++) {
            if (lower ? i < j : i > j) {
                continue;
            }
            if (A.cx) {
                LM_ZR(&R, i, j) = LM_ZR(&A, i, j);
                LM_ZI(&R, i, j) = LM_ZI(&A, i, j);
            } else {
                LM_RE(&R, i, j) = LM_RE(&A, i, j);
            }
        }
    }
    mrt__lm_free(&A);
    if (put(c, out, 0, &R)) {
        return MRT_ERR;
    }
    if (nout >= 2) {
        out[1] = mrt_scalar(c, (double)info);
        if (!out[1]) {
            free_outs(out, 1);
            return MRT_ERR;
        }
    }
    return 0;
}

/* ---- qr ------------------------------------------------------------------------ */
int mrt_bi_qr(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, Q, R, E;
    mrt_lint m, n, mn, info = 0, lw, i, j, qc, rr;
    mrt_lint *jpvt = NULL;
    double *tau = NULL, *work = NULL, *rwork = NULL, q[2];
    int econ = 0, cx, piv = nout >= 3;
    MRT_ARGS(1, 2, 3);
    if (nin == 2) {
        if (mrt_is_string(in[1], "econ") || (in[1]->cls == MRT_DOUBLE && in[1]->n == 1 && mrt__getd(in[1], 0) == 0.0)) {
            econ = 1;
        } else if (in[1]->cls == MRT_CHAR && mrt_is_string(in[1], "vector")) {
            econ = 2;
        } else {
            return mrt_error(c, "MATLAB:qr:unknownOption", "Second argument must be 0 or 'econ'.");
        }
    }
    if (mrt__lin_arg(c, in[0], "qr", 0, &A)) {
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    mn = m < n ? m : n;
    cx = A.cx;
    Q.a = R.a = E.a = NULL;
    jpvt = (mrt_lint *)xcalloc(c, (size_t)n + 1, sizeof(mrt_lint));
    tau = (double *)xcalloc(c, 2 * ((size_t)mn + 1), sizeof(double));
    rwork = (double *)xcalloc(c, 2 * ((size_t)n + 1), sizeof(double));
    if (!jpvt || !tau || !rwork) {
        goto fail;
    }
    /* workspace: largest of the factorization and Q generation */
    lw = 64 * (m + n + 1);
    work = (double *)xcalloc(c, 2 * (size_t)lw, sizeof(double));
    if (!work) {
        goto fail;
    }
    (void)q;
    if (mn > 0) {
        if (piv) {
            if (cx) {
                MRT_F77(zgeqp3)(&m, &n, A.a, &m, jpvt, tau, work, &lw, rwork, &info);
            } else {
                MRT_F77(dgeqp3)(&m, &n, A.a, &m, jpvt, tau, work, &lw, &info);
            }
        } else if (cx) {
            MRT_F77(zgeqrf)(&m, &n, A.a, &m, tau, work, &lw, &info);
        } else {
            MRT_F77(dgeqrf)(&m, &n, A.a, &m, tau, work, &lw, &info);
        }
    } else {
        for (j = 0; j < n; j++) {
            jpvt[j] = j + 1;
        }
    }
    if (nout <= 1) {
        free(jpvt);
        free(tau);
        free(rwork);
        free(work);
        return put(c, out, 0, &A);
    }
    /* Q: m x m, or m x mn when economy-size and m > n */
    qc = (econ && m > n) ? mn : m;
    rr = (econ && m > n) ? mn : m;
    if (mrt__lm_alloc(c, &Q, m, qc, cx) || mrt__lm_alloc(c, &R, rr, n, cx)) {
        goto fail;
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i <= j && i < rr; i++) {
            if (cx) {
                LM_ZR(&R, i, j) = LM_ZR(&A, i, j);
                LM_ZI(&R, i, j) = LM_ZI(&A, i, j);
            } else {
                LM_RE(&R, i, j) = LM_RE(&A, i, j);
            }
        }
    }
    /* reflectors into Q's first mn columns, then generate qc columns */
    for (j = 0; j < mn; j++) {
        for (i = j + 1; i < m; i++) {
            if (cx) {
                LM_ZR(&Q, i, j) = LM_ZR(&A, i, j);
                LM_ZI(&Q, i, j) = LM_ZI(&A, i, j);
            } else {
                LM_RE(&Q, i, j) = LM_RE(&A, i, j);
            }
        }
    }
    if (m > 0 && qc > 0) {
        if (cx) {
            MRT_F77(zungqr)(&m, &qc, &mn, Q.a, &m, tau, work, &lw, &info);
        } else {
            MRT_F77(dorgqr)(&m, &qc, &mn, Q.a, &m, tau, work, &lw, &info);
        }
    }
    if (piv) {
        if (econ) {
            if (mrt__lm_alloc(c, &E, 1, n, 0)) {
                goto fail;
            }
            for (j = 0; j < n; j++) {
                E.a[j] = (double)jpvt[j];
            }
        } else {
            if (mrt__lm_alloc(c, &E, n, n, 0)) {
                goto fail;
            }
            for (j = 0; j < n; j++) {
                LM_RE(&E, jpvt[j] - 1, j) = 1.0;
            }
        }
    }
    mrt__lm_free(&A);
    free(jpvt);
    free(tau);
    free(rwork);
    free(work);
    if (put(c, out, 0, &Q)) {
        mrt__lm_free(&R);
        mrt__lm_free(&E);
        return MRT_ERR;
    }
    if (put(c, out, 1, &R)) {
        mrt__lm_free(&E);
        free_outs(out, 1);
        return MRT_ERR;
    }
    if (piv && put(c, out, 2, &E)) {
        free_outs(out, 2);
        return MRT_ERR;
    }
    return 0;
fail:
    mrt__lm_free(&A);
    mrt__lm_free(&Q);
    mrt__lm_free(&R);
    mrt__lm_free(&E);
    free(jpvt);
    free(tau);
    free(rwork);
    free(work);
    return MRT_ERR;
}

/* ---- svd ------------------------------------------------------------------------ */
static int svd_nonfinite(mrt_ctx *c, const mrt_lm *A)
{
    if (mrt__lm_nonfinite(A)) {
        return mrt_error(c, "MATLAB:svd:matrixWithNaNInf", "Input to SVD must not contain NaN or Inf.");
    }
    return 0;
}

/* singular values s (mn, descending) and, for job 'A' (full) or 'S'
   (economy), U and V (not V'); job 'N': values only. A is destroyed. */
static int svd_lm(mrt_ctx *c, mrt_lm *A, char job, double **sv, mrt_lm *U, mrt_lm *V)
{
    mrt_lint m = A->m, n = A->n, mn = m < n ? m : n, mx = m > n ? m : n, info = 0, lw, lrw, i, j;
    mrt_lint ucol, vtrow, ldu, ldvt;
    mrt_lm VT;
    double *s, *work = NULL, *rwork = NULL, q[2];
    mrt_lint *iwork = NULL;
    char jz[2];
    int cx = A->cx;
    jz[0] = job;
    jz[1] = 0;
    U->a = V->a = VT.a = NULL;
    s = (double *)xcalloc(c, (size_t)mn + 1, sizeof(double));
    if (!s) {
        return MRT_ERR;
    }
    *sv = s;
    ucol = job == 'A' ? m : mn;
    vtrow = job == 'A' ? n : mn;
    if (job != 'N') {
        if (mrt__lm_alloc(c, U, m, ucol, cx) || mrt__lm_alloc(c, &VT, vtrow, n, cx)) {
            goto fail;
        }
    }
    if (mn == 0) {
        /* empty: identity for the full-size factors */
        if (job == 'A') {
            for (i = 0; i < m; i++) {
                U->a[(cx ? 2 : 1) * (i + i * m)] = 1.0;
            }
            for (i = 0; i < n; i++) {
                VT.a[(cx ? 2 : 1) * (i + i * n)] = 1.0;
            }
        }
    } else {
        ldu = m;
        ldvt = vtrow > 0 ? vtrow : 1;
        iwork = (mrt_lint *)xcalloc(c, 8 * (size_t)mn, sizeof(mrt_lint));
        lrw = 5 * mn * mn + 7 * mn + 2 * mx * mn + 16;
        rwork = (double *)xcalloc(c, (size_t)lrw, sizeof(double));
        if (!iwork || !rwork) {
            goto fail;
        }
        lw = -1;
        if (cx) {
            MRT_F77(zgesdd)(jz, &m, &n, A->a, &m, s, job == 'N' ? q : U->a, &ldu, job == 'N' ? q : VT.a, &ldvt, q,
                            &lw, rwork, iwork, &info MRT_SL1);
        } else {
            MRT_F77(dgesdd)(jz, &m, &n, A->a, &m, s, job == 'N' ? q : U->a, &ldu, job == 'N' ? q : VT.a, &ldvt, q,
                            &lw, iwork, &info MRT_SL1);
        }
        lw = (mrt_lint)q[0] + 16;
        work = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)lw, sizeof(double));
        if (!work) {
            goto fail;
        }
        if (cx) {
            MRT_F77(zgesdd)(jz, &m, &n, A->a, &m, s, job == 'N' ? q : U->a, &ldu, job == 'N' ? q : VT.a, &ldvt,
                            work, &lw, rwork, iwork, &info MRT_SL1);
        } else {
            MRT_F77(dgesdd)(jz, &m, &n, A->a, &m, s, job == 'N' ? q : U->a, &ldu, job == 'N' ? q : VT.a, &ldvt,
                            work, &lw, iwork, &info MRT_SL1);
        }
        if (info != 0) {
            mrt_error(c, "MATLAB:svd:svdNoConvergence", "SVD did not converge.");
            goto fail;
        }
    }
    if (job != 'N') {
        if (mrt__lm_alloc(c, V, n, vtrow, cx)) {
            goto fail;
        }
        for (j = 0; j < vtrow; j++) {
            for (i = 0; i < n; i++) {
                if (cx) {
                    LM_ZR(V, i, j) = LM_ZR(&VT, j, i);
                    LM_ZI(V, i, j) = -LM_ZI(&VT, j, i);
                } else {
                    LM_RE(V, i, j) = LM_RE(&VT, j, i);
                }
            }
        }
        mrt__lm_free(&VT);
    }
    free(work);
    free(rwork);
    free(iwork);
    return 0;
fail:
    free(s);
    *sv = NULL;
    free(work);
    free(rwork);
    free(iwork);
    mrt__lm_free(U);
    mrt__lm_free(&VT);
    return MRT_ERR;
}

int mrt_bi_svd(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, V, S;
    double *s = NULL;
    mrt_lint m, n, mn, i;
    int econ = 0;
    char job;
    MRT_ARGS(1, 2, 3);
    if (nin == 2) {
        if (mrt_is_string(in[1], "econ")) {
            econ = 2;
        } else if (in[1]->cls == MRT_DOUBLE && in[1]->n == 1 && mrt__getd(in[1], 0) == 0.0) {
            econ = 1;
        } else {
            return mrt_error(c, "MATLAB:svd:invalidOption", "Second input must be 0 or 'econ'.");
        }
    }
    if (mrt__lin_arg(c, in[0], "svd", 0, &A)) {
        return MRT_ERR;
    }
    if (svd_nonfinite(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    mn = m < n ? m : n;
    if (econ == 1 && m <= n) {
        econ = 0;
    }
    job = nout <= 1 ? 'N' : econ ? 'S' : 'A';
    if (svd_lm(c, &A, job, &s, &U, &V)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    if (nout <= 1) {
        if (mrt__lm_alloc(c, &S, mn, 1, 0)) {
            free(s);
            return MRT_ERR;
        }
        for (i = 0; i < mn; i++) {
            S.a[i] = s[i];
        }
        free(s);
        return put(c, out, 0, &S);
    }
    if (mrt__lm_alloc(c, &S, econ ? mn : m, econ ? mn : n, 0)) {
        free(s);
        mrt__lm_free(&U);
        mrt__lm_free(&V);
        return MRT_ERR;
    }
    for (i = 0; i < mn; i++) {
        LM_RE(&S, i, i) = s[i];
    }
    free(s);
    if (put(c, out, 0, &U)) {
        mrt__lm_free(&S);
        mrt__lm_free(&V);
        return MRT_ERR;
    }
    if (put(c, out, 1, &S)) {
        mrt__lm_free(&V);
        free_outs(out, 1);
        return MRT_ERR;
    }
    if (nout >= 3) {
        if (put(c, out, 2, &V)) {
            free_outs(out, 2);
            return MRT_ERR;
        }
    } else {
        mrt__lm_free(&V);
    }
    return 0;
}

/* singular values of v (error on NaN/Inf); *k = count */
static int svals(mrt_ctx *c, const mrt_val *v, const char *fn, double **s, mrt_lint *k, mrt_lint *m, mrt_lint *n)
{
    mrt_lm A, U, V;
    if (mrt__lin_arg(c, v, fn, 0, &A)) {
        return MRT_ERR;
    }
    if (svd_nonfinite(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    *m = A.m;
    *n = A.n;
    *k = A.m < A.n ? A.m : A.n;
    if (svd_lm(c, &A, 'N', s, &U, &V)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    return 0;
}

/* ---- norm ------------------------------------------------------------------------ */
static double el_abs(const mrt_lm *A, mrt_int k)
{
    return A->cx ? mrt_fd_hypot(A->a[2 * k], A->a[2 * k + 1]) : fabs(A->a[k]);
}

/* x = hi + lo exactly, hi with the upper 26 bits (Veltkamp) */
static void vn_split(double x, double *hi, double *lo)
{
    double c = 134217729.0 * x; /* 2^27 + 1 (built without FMA contraction) */
    double h = c - (c - x);
    *hi = h;
    *lo = x - h;
}

/* (s, e) += x*x in double-double: Dekker's exact square and a two-sum */
static void vn_sq(double x, double *s, double *e)
{
    double xh, xl, p, pe, t, z;
    vn_split(x, &xh, &xl);
    p = x * x;
    pe = ((xh * xh - p) + 2.0 * xh * xl) + xl * xl;
    t = *s + p;
    z = t - *s;
    *e += ((*s - (t - z)) + (p - z)) + pe;
    *s = t;
}

/* (s, e) = sum of x[i]^2 in double-double, four independent chains (two
   SSE2 registers of two lanes where available: the same operations per
   lane as vn_sq, so the result does not depend on that) */
static void vn_sumsq(const double *x, mrt_int n, double *s, double *e)
{
    double sv[4] = {0.0, 0.0, 0.0, 0.0}, ev[4] = {0.0, 0.0, 0.0, 0.0}, t, z;
    mrt_int i = 0;
    int k;
#if VN_SSE2
    {
        const __m128d K = _mm_set1_pd(134217729.0), two = _mm_set1_pd(2.0);
        __m128d sa = _mm_setzero_pd(), sb = _mm_setzero_pd(), ea = _mm_setzero_pd(), eb = _mm_setzero_pd();
        for (; i + 4 <= n; i += 4) {
            __m128d xa = _mm_loadu_pd(x + i), xb = _mm_loadu_pd(x + i + 2);
            __m128d ca = _mm_mul_pd(K, xa), cb = _mm_mul_pd(K, xb);
            __m128d ha = _mm_sub_pd(ca, _mm_sub_pd(ca, xa)), hb = _mm_sub_pd(cb, _mm_sub_pd(cb, xb));
            __m128d la = _mm_sub_pd(xa, ha), lb = _mm_sub_pd(xb, hb);
            __m128d pa = _mm_mul_pd(xa, xa), pb = _mm_mul_pd(xb, xb);
            __m128d qa = _mm_add_pd(_mm_add_pd(_mm_sub_pd(_mm_mul_pd(ha, ha), pa), _mm_mul_pd(_mm_mul_pd(two, ha), la)),
                                    _mm_mul_pd(la, la));
            __m128d qb = _mm_add_pd(_mm_add_pd(_mm_sub_pd(_mm_mul_pd(hb, hb), pb), _mm_mul_pd(_mm_mul_pd(two, hb), lb)),
                                    _mm_mul_pd(lb, lb));
            __m128d ta = _mm_add_pd(sa, pa), tb = _mm_add_pd(sb, pb);
            __m128d za = _mm_sub_pd(ta, sa), zb = _mm_sub_pd(tb, sb);
            ea = _mm_add_pd(ea, _mm_add_pd(_mm_add_pd(_mm_sub_pd(sa, _mm_sub_pd(ta, za)), _mm_sub_pd(pa, za)), qa));
            eb = _mm_add_pd(eb, _mm_add_pd(_mm_add_pd(_mm_sub_pd(sb, _mm_sub_pd(tb, zb)), _mm_sub_pd(pb, zb)), qb));
            sa = ta;
            sb = tb;
        }
        _mm_storeu_pd(sv, sa);
        _mm_storeu_pd(sv + 2, sb);
        _mm_storeu_pd(ev, ea);
        _mm_storeu_pd(ev + 2, eb);
    }
#else
    for (; i + 4 <= n; i += 4) {
        for (k = 0; k < 4; k++) {
            vn_sq(x[i + k], &sv[k], &ev[k]);
        }
    }
#endif
    for (; i < n; i++) {
        vn_sq(x[i], &sv[0], &ev[0]);
    }
    /* (0 + 1) + (2 + 3) */
    for (k = 0; k < 4; k += 2) {
        t = sv[k] + sv[k + 1];
        z = t - sv[k];
        ev[k] += ((sv[k] - (t - z)) + (sv[k + 1] - z)) + ev[k + 1];
        sv[k] = t;
    }
    t = sv[0] + sv[2];
    z = t - sv[0];
    *e = ev[0] + (((sv[0] - (t - z)) + (sv[2] - z)) + ev[2]);
    *s = t;
}

/* sqrt(s + e) rounded once: a Newton correction with an exact residual */
static double vn_sqrt2(double s, double e)
{
    double hi = s + e, lo = e - (hi - s), r = sqrt(hi), rh, rl, q, qe;
    vn_split(r, &rh, &rl);
    q = r * r;
    qe = ((rh * rh - q) + 2.0 * rh * rl) + rl * rl;
    return r + (((hi - q) - qe) + lo) / (2.0 * r);
}

/* p-norm of the cnt elements of A starting at k0 with stride st */
static double vnorm(const mrt_lm *A, mrt_int k0, mrt_int st, mrt_int cnt, double p)
{
    mrt_int i;
    double s = 0.0, mx = 0.0, x;
    int nan = 0;
    for (i = 0; i < cnt; i++) {
        x = el_abs(A, k0 + i * st);
        if (x != x) {
            nan = 1;
        } else if (x > mx) {
            mx = x;
        }
    }
    if (nan) {
        return NAN;
    }
    if (p == HUGE_VAL) {
        return mx;
    }
    if (p == -HUGE_VAL) {
        double mn = HUGE_VAL;
        for (i = 0; i < cnt; i++) {
            x = el_abs(A, k0 + i * st);
            if (x < mn) {
                mn = x;
            }
        }
        return cnt ? mn : 0.0;
    }
    if (p == 1.0) {
        for (i = 0; i < cnt; i++) {
            s += el_abs(A, k0 + i * st);
        }
        return s;
    }
    if (mx == 0.0 || mx == HUGE_VAL) {
        return mx == HUGE_VAL && p > 0 ? HUGE_VAL : (p > 0 ? 0.0 : mx);
    }
    if (p == 2.0) {
        /* MATLAB gives the correctly rounded 2-norm (reference data: every
           vector, where the plain and the scaled sums each miss some): the
           sum of squares in double-double, then one corrected square root.
           The scaled sum (BLAS xNRM2 style) where that would overflow or
           underflow. */
        double scale = 0.0, ssq = 1.0, lo = 0.0;
        if (mx < 0x1p500 && mx > 0x1p-480) {
            if (st == 1) {
                /* contiguous (complex: re, im interleaved) */
                vn_sumsq(A->a + (A->cx ? 2 * k0 : k0), A->cx ? 2 * cnt : cnt, &s, &lo);
            } else {
                for (i = 0; i < cnt; i++) {
                    if (A->cx) {
                        vn_sq(A->a[2 * (k0 + i * st)], &s, &lo);
                        vn_sq(A->a[2 * (k0 + i * st) + 1], &s, &lo);
                    } else {
                        vn_sq(A->a[k0 + i * st], &s, &lo);
                    }
                }
            }
            if (s < HUGE_VAL && s >= 0x1p-900) {
                return vn_sqrt2(s, lo);
            }
        }
        for (i = 0; i < cnt; i++) {
            x = el_abs(A, k0 + i * st);
            if (x != 0.0) {
                if (scale < x) {
                    ssq = 1.0 + ssq * (scale / x) * (scale / x);
                    scale = x;
                } else {
                    ssq += (x / scale) * (x / scale);
                }
            }
        }
        return scale * sqrt(ssq);
    }
    for (i = 0; i < cnt; i++) {
        s += mrt_fd_pow(el_abs(A, k0 + i * st) / mx, p);
    }
    return mx * mrt_fd_pow(s, 1.0 / p);
}

/* p: 1, 2, Inf, -Inf, other number; fro: 'fro' */
static int norm_arg(mrt_ctx *c, const mrt_val *v, double *p, int *fro)
{
    char buf[8];
    *fro = 0;
    if (v->cls == MRT_CHAR) {
        if (mrt_get_string(c, v, buf, sizeof(buf)) == 0) {
            if (strcmp(buf, "fro") == 0) {
                *fro = 1;
                *p = 2.0;
                return 0;
            }
            if (mrt_is_string(v, "inf")) {
                *p = HUGE_VAL;
                return 0;
            }
        }
        mrt_clear_error(c);
        return mrt_error(c, "MATLAB:norm:unknownNorm", "The only matrix norms available are 1, 2, inf, and 'fro'.");
    }
    if (v->cls != MRT_DOUBLE || v->n != 1 || v->cplx) {
        return mrt_error(c, "MATLAB:norm:unknownNorm", "The only matrix norms available are 1, 2, inf, and 'fro'.");
    }
    *p = mrt__getd(v, 0);
    return 0;
}

int mrt_bi_norm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A;
    double p = 2.0, r = 0.0;
    int fro = 0, vec;
    mrt_int i, j;
    MRT_ARGS(1, 2, 1);
    if (nin == 2 && norm_arg(c, in[1], &p, &fro)) {
        return MRT_ERR;
    }
    if (in[0]->cls == MRT_LOGICAL || in[0]->cls == MRT_CHAR) {
        return mrt_error(c, "MATLAB:norm:inputType", "First argument must be single or double.");
    }
    if (in[0]->cls == MRT_DOUBLE && in[0]->nd == 2 && (in[0]->dim[0] == 1 || in[0]->dim[1] == 1) &&
        !(in[0]->dim[0] == 0 && in[0]->dim[1] == 0)) {
        /* a vector: read in place (the same layout as a work copy) */
        A.m = in[0]->dim[0];
        A.n = in[0]->dim[1];
        A.cx = in[0]->cplx != 0;
        A.a = (double *)in[0]->data;
        return mrt__ret(out, mrt_scalar(c, vnorm(&A, 0, 1, A.m * A.n, p)));
    }
    if (mrt__lin_arg(c, in[0], "norm", 0, &A)) {
        return MRT_ERR;
    }
    vec = (A.m == 1 || A.n == 1) && !(A.m == 0 && A.n == 0);
    if (vec) {
        r = vnorm(&A, 0, 1, A.m * A.n, p);
    } else if (fro) {
        r = vnorm(&A, 0, 1, A.m * A.n, 2.0);
    } else if (p == 1.0 || p == HUGE_VAL) {
        mrt_int outer = p == 1.0 ? A.n : A.m, inner = p == 1.0 ? A.m : A.n;
        for (j = 0; j < outer; j++) {
            double s = 0.0;
            for (i = 0; i < inner; i++) {
                s += p == 1.0 ? el_abs(&A, i + j * A.m) : el_abs(&A, j + i * A.m);
            }
            if (s != s || s > r) {
                r = s;
                if (s != s) {
                    break;
                }
            }
        }
    } else if (p == 2.0) {
        int nf = mrt__lm_nonfinite(&A);
        if (nf) {
            r = nf == 1 ? NAN : HUGE_VAL;
        } else if (A.m * A.n > 0) {
            double *s = NULL;
            mrt_lm U, V;
            if (svd_lm(c, &A, 'N', &s, &U, &V)) {
                mrt__lm_free(&A);
                return MRT_ERR;
            }
            r = s[0];
            free(s);
        }
    } else {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:norm:unknownNorm", "The only matrix norms available are 1, 2, inf, and 'fro'.");
    }
    mrt__lm_free(&A);
    return mrt__ret(out, mrt_scalar(c, r));
}

/* vecnorm(A, p, dim) */
int mrt_bi_vecnorm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    double p = 2.0;
    int dim = -1, nd, k;
    mrt_int d[MRT_MAXND], len, stride = 1, outer, inner, o, i;
    mrt_lm A;
    mrt_val *y;
    MRT_ARGS(1, 3, 1);
    if (x->cls != MRT_DOUBLE) {
        return mrt_error(c, "MATLAB:vecnorm:inputType", "Input must be a floating-point array.");
    }
    if (nin >= 2) {
        if (in[1]->cls != MRT_DOUBLE || in[1]->n != 1 || in[1]->cplx || !(mrt__getd(in[1], 0) > 0.0)) {
            return mrt_error(c, "MATLAB:vecnorm:unknownNorm", "Norm type must be positive scalar or Inf.");
        }
        p = mrt__getd(in[1], 0);
    }
    if (nin >= 3) {
        if (!mrt__is_intscalar(in[2]) || mrt__getd(in[2], 0) < 1) {
            return mrt_error(c, "MATLAB:getdimarg:invalidDim", "Dimension argument must be a positive integer scalar within indexing range.");
        }
        dim = (int)mrt__getd(in[2], 0) - 1;
    }
    nd = x->nd;
    for (k = 0; k < MRT_MAXND; k++) {
        d[k] = k < nd ? x->dim[k] : 1;
    }
    if (dim < 0) {
        dim = 0;
        for (k = 0; k < nd; k++) {
            if (d[k] != 1) {
                dim = k;
                break;
            }
        }
    }
    len = dim < MRT_MAXND ? d[dim] : 1;
    inner = 1;
    outer = 1;
    for (k = 0; k < MRT_MAXND; k++) {
        if (k < dim) {
            inner *= d[k];
        } else if (k > dim) {
            outer *= d[k];
        }
    }
    stride = inner;
    if (dim < MRT_MAXND) {
        d[dim] = 1;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd > dim + 1 ? nd : dim + 1, d);
    if (!y) {
        return MRT_ERR;
    }
    A.m = x->n;
    A.n = 1;
    A.cx = x->cplx;
    A.a = (double *)x->data;
    for (o = 0; o < outer; o++) {
        for (i = 0; i < inner; i++) {
            mrt_re(y)[i + o * inner] = vnorm(&A, i + o * inner * len, stride, len, p);
        }
    }
    return mrt__ret(out, y);
}

/* ---- cond, rank ------------------------------------------------------------------ */
int mrt_bi_rank(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double *s = NULL, tol;
    mrt_lint k, m, n, i, r = 0;
    MRT_ARGS(1, 2, 1);
    if (svals(c, in[0], "rank", &s, &k, &m, &n)) {
        return MRT_ERR;
    }
    if (nin == 2) {
        if (mrt_get_double(c, in[1], &tol)) {
            free(s);
            return MRT_ERR;
        }
    } else {
        tol = (double)(m > n ? m : n) * eps_of(k ? s[0] : 0.0);
    }
    for (i = 0; i < k; i++) {
        if (s[i] > tol) {
            r++;
        }
    }
    free(s);
    return mrt__ret(out, mrt_scalar(c, (double)r));
}

int mrt_bi_cond(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double *s = NULL, r;
    mrt_lint k, m, n;
    MRT_ARGS(1, 2, 1);
    if (nin == 2 && !(in[1]->cls == MRT_DOUBLE && in[1]->n == 1 && mrt__getd(in[1], 0) == 2.0)) {
        /* norm(A,p)*norm(inv(A),p) */
        mrt_val *a1[2], *iv = NULL, *n1 = NULL, *n2 = NULL;
        double x1, x2;
        if (in[0]->cls == MRT_DOUBLE && in[0]->nd == 2 && in[0]->dim[0] != in[0]->dim[1]) {
            return mrt_error(c, "MATLAB:cond:normMismatch", "A is rectangular.  Use the 2 norm.");
        }
        if (mrt_call(c, "inv", 1, &iv, 1, in)) {
            return MRT_ERR;
        }
        a1[0] = in[0];
        a1[1] = in[1];
        if (mrt_call(c, "norm", 1, &n1, 2, a1)) {
            mrt_free(iv);
            return MRT_ERR;
        }
        a1[0] = iv;
        if (mrt_call(c, "norm", 1, &n2, 2, a1)) {
            mrt_free(iv);
            mrt_free(n1);
            return MRT_ERR;
        }
        x1 = mrt__getd(n1, 0);
        x2 = mrt__getd(n2, 0);
        mrt_free(iv);
        mrt_free(n1);
        mrt_free(n2);
        return mrt__ret(out, mrt_scalar(c, in[0]->n == 0 ? 0.0 : x1 * x2));
    }
    if (svals(c, in[0], "cond", &s, &k, &m, &n)) {
        return MRT_ERR;
    }
    if (k == 0) {
        r = 0.0;
    } else if (s[k - 1] == 0.0) {
        r = HUGE_VAL;
    } else {
        r = s[0] / s[k - 1];
    }
    free(s);
    return mrt__ret(out, mrt_scalar(c, r));
}

/* ---- null, orth, pinv -------------------------------------------------------------- */
static double lm_abs_el(const mrt_lm *A, mrt_lint i, mrt_lint j)
{
    return A->cx ? mrt_fd_hypot(LM_ZR(A, i, j), LM_ZI(A, i, j)) : fabs(LM_RE(A, i, j));
}

/* reduced row echelon form in place (Gauss-Jordan, partial pivoting);
   pivot columns in jb[0..*r-1] */
static void rref_lm(mrt_lm *A, double tol, mrt_lint *jb, mrt_lint *r)
{
    mrt_lint m = A->m, n = A->n, i = 0, j = 0, k, q, t;
    *r = 0;
    while (i < m && j < n) {
        double p = -1.0;
        k = i;
        for (q = i; q < m; q++) {
            double x = lm_abs_el(A, q, j);
            if (x > p) {
                p = x;
                k = q;
            }
        }
        if (p <= tol) {
            for (q = i; q < m; q++) {
                if (A->cx) {
                    LM_ZR(A, q, j) = 0.0;
                    LM_ZI(A, q, j) = 0.0;
                } else {
                    LM_RE(A, q, j) = 0.0;
                }
            }
            j++;
            continue;
        }
        jb[(*r)++] = j;
        for (t = j; t < n; t++) {
            if (A->cx) {
                double a = LM_ZR(A, i, t), b = LM_ZI(A, i, t);
                LM_ZR(A, i, t) = LM_ZR(A, k, t);
                LM_ZI(A, i, t) = LM_ZI(A, k, t);
                LM_ZR(A, k, t) = a;
                LM_ZI(A, k, t) = b;
            } else {
                double a = LM_RE(A, i, t);
                LM_RE(A, i, t) = LM_RE(A, k, t);
                LM_RE(A, k, t) = a;
            }
        }
        /* A(i,j:n) = A(i,j:n)/A(i,j) */
        if (A->cx) {
            mrt_z piv = mrt_z_make(LM_ZR(A, i, j), LM_ZI(A, i, j));
            for (t = j; t < n; t++) {
                mrt_z v = mrt_z_div(mrt_z_make(LM_ZR(A, i, t), LM_ZI(A, i, t)), piv);
                LM_ZR(A, i, t) = v.re;
                LM_ZI(A, i, t) = v.im;
            }
        } else {
            double piv = LM_RE(A, i, j);
            for (t = j; t < n; t++) {
                LM_RE(A, i, t) /= piv;
            }
        }
        /* A(k,j:n) = A(k,j:n) - A(k,j)*A(i,j:n) for k ~= i */
        for (q = 0; q < m; q++) {
            if (q == i) {
                continue;
            }
            if (A->cx) {
                mrt_z f = mrt_z_make(LM_ZR(A, q, j), LM_ZI(A, q, j));
                for (t = j; t < n; t++) {
                    mrt_z v = mrt_z_mul(f, mrt_z_make(LM_ZR(A, i, t), LM_ZI(A, i, t)));
                    LM_ZR(A, q, t) -= v.re;
                    LM_ZI(A, q, t) -= v.im;
                }
            } else {
                double f = LM_RE(A, q, j);
                for (t = j; t < n; t++) {
                    LM_RE(A, q, t) -= f * LM_RE(A, i, t);
                }
            }
        }
        i++;
        j++;
    }
}

int mrt_bi_null(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, V, Z;
    double *s = NULL, tol;
    mrt_lint m, n, k, r = 0, i, j;
    MRT_ARGS(1, 2, 1);
    if (nin == 2 && !mrt_is_string(in[1], "r")) {
        return mrt_error(c, "MATLAB:null:invalidOption", "Second input must be 'r'.");
    }
    if (mrt__lin_arg(c, in[0], "null", 0, &A)) {
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    if (nin == 2) {
        /* rational basis from rref(A) */
        mrt_lint *jb = (mrt_lint *)xcalloc(c, (size_t)n + 1, sizeof(mrt_lint));
        char *ispiv = (char *)xcalloc(c, (size_t)n + 1, 1);
        mrt_lint col = 0;
        double anorm = 0.0;
        if (!jb || !ispiv) {
            free(jb);
            free(ispiv);
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        for (i = 0; i < m; i++) {
            double s1 = 0.0;
            for (j = 0; j < n; j++) {
                s1 += lm_abs_el(&A, i, j);
            }
            if (s1 > anorm || s1 != s1) {
                anorm = s1;
            }
        }
        tol = (double)(m > n ? m : n) * DBL_EPSILON * anorm;
        rref_lm(&A, tol, jb, &r);
        if (mrt__lm_alloc(c, &Z, n, n - r, A.cx)) {
            free(jb);
            free(ispiv);
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        for (i = 0; i < r; i++) {
            ispiv[jb[i]] = 1;
        }
        for (j = 0; j < n; j++) {
            if (ispiv[j]) {
                continue;
            }
            /* free variable j -> column col of Z */
            if (A.cx) {
                LM_ZR(&Z, j, col) = 1.0;
            } else {
                LM_RE(&Z, j, col) = 1.0;
            }
            for (i = 0; i < r; i++) {
                if (A.cx) {
                    LM_ZR(&Z, jb[i], col) = -LM_ZR(&A, i, j);
                    LM_ZI(&Z, jb[i], col) = -LM_ZI(&A, i, j);
                } else {
                    LM_RE(&Z, jb[i], col) = -LM_RE(&A, i, j);
                }
            }
            col++;
        }
        free(jb);
        free(ispiv);
        mrt__lm_free(&A);
        return put(c, out, 0, &Z);
    }
    if (svd_nonfinite(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    k = m < n ? m : n;
    if (svd_lm(c, &A, m > n ? 'S' : 'A', &s, &U, &V)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    mrt__lm_free(&U);
    tol = (double)(m > n ? m : n) * eps_of(k ? s[0] : 0.0);
    for (i = 0; i < k; i++) {
        if (s[i] > tol) {
            r++;
        }
    }
    free(s);
    if (mrt__lm_alloc(c, &Z, n, n - r, V.cx)) {
        mrt__lm_free(&V);
        return MRT_ERR;
    }
    if (n - r > 0) {
        memcpy(Z.a, V.a + (V.cx ? 2 : 1) * r * n, (size_t)((n - r) * n) * (V.cx ? 2u : 1u) * sizeof(double));
    }
    mrt__lm_free(&V);
    return put(c, out, 0, &Z);
}

int mrt_bi_orth(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, V, Q;
    double *s = NULL, tol;
    mrt_lint m, n, k, r = 0, i;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "orth", 0, &A)) {
        return MRT_ERR;
    }
    if (svd_nonfinite(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    k = m < n ? m : n;
    if (svd_lm(c, &A, 'S', &s, &U, &V)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    mrt__lm_free(&V);
    tol = (double)(m > n ? m : n) * eps_of(k ? s[0] : 0.0);
    for (i = 0; i < k; i++) {
        if (s[i] > tol) {
            r++;
        }
    }
    free(s);
    if (mrt__lm_alloc(c, &Q, m, r, U.cx)) {
        mrt__lm_free(&U);
        return MRT_ERR;
    }
    if (r > 0 && m > 0) {
        memcpy(Q.a, U.a, (size_t)(m * r) * (U.cx ? 2u : 1u) * sizeof(double));
    }
    mrt__lm_free(&U);
    return put(c, out, 0, &Q);
}

int mrt_bi_pinv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, V, X;
    double *s = NULL, tol;
    mrt_lint m, n, k, r = 0, i, j;
    MRT_ARGS(1, 2, 1);
    if (mrt__lin_arg(c, in[0], "pinv", 0, &A)) {
        return MRT_ERR;
    }
    if (svd_nonfinite(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    m = A.m;
    n = A.n;
    k = m < n ? m : n;
    if (k == 0) {
        mrt__lm_free(&A);
        if (mrt__lm_alloc(c, &X, n, m, 0)) {
            return MRT_ERR;
        }
        return put(c, out, 0, &X);
    }
    if (svd_lm(c, &A, 'S', &s, &U, &V)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    if (nin == 2) {
        if (mrt_get_double(c, in[1], &tol)) {
            free(s);
            mrt__lm_free(&U);
            mrt__lm_free(&V);
            return MRT_ERR;
        }
    } else {
        tol = (double)(m > n ? m : n) * eps_of(s[0]);
    }
    for (i = 0; i < k; i++) {
        if (s[i] > tol) {
            r++;
        }
    }
    /* X = (V(:,1:r).*(1./s(1:r)).') * U(:,1:r)' */
    for (j = 0; j < r; j++) {
        double inv = 1.0 / s[j];
        for (i = 0; i < n; i++) {
            if (V.cx) {
                LM_ZR(&V, i, j) *= inv;
                LM_ZI(&V, i, j) *= inv;
            } else {
                LM_RE(&V, i, j) *= inv;
            }
        }
    }
    free(s);
    if (mrt__lm_alloc(c, &X, n, m, V.cx)) {
        mrt__lm_free(&U);
        mrt__lm_free(&V);
        return MRT_ERR;
    }
    if (r > 0) {
        mrt_lint ldv = n, ldu = m, ldx = n;
        if (V.cx) {
            double one[2], zero[2];
            one[0] = 1.0;
            one[1] = 0.0;
            zero[0] = 0.0;
            zero[1] = 0.0;
            MRT_F77(zgemm)("N", "C", &n, &m, &r, one, V.a, &ldv, U.a, &ldu, zero, X.a, &ldx MRT_SL2);
        } else {
            double one = 1.0, zero = 0.0;
            MRT_F77(dgemm)("N", "T", &n, &m, &r, &one, V.a, &ldv, U.a, &ldu, &zero, X.a, &ldx MRT_SL2);
        }
    }
    mrt__lm_free(&U);
    mrt__lm_free(&V);
    return put(c, out, 0, &X);
}
