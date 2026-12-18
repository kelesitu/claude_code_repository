/*
 * mrt_eig.c - eigenvalue-based functions on LAPACK: eig, balance, hess,
 * schur, expm, logm, sqrtm, poly, mpower.
 *
 *   eig      Hermitian: xSYEV/xHEEV; otherwise xGEEV (balancing) or
 *            xGEEVX with balanc 'N' ('nobalance');
 *            eig(A,B): xSYGV/xHEGV when A is Hermitian and B Hermitian
 *            positive definite (unless 'qz'), else xGGEV
 *   balance  xGEBAL ('B', or 'S' for 'noperm')
 *   hess     Hermitian: xSYTRD/xHETRD ('U'), otherwise xGEHRD
 *   schur    xGEES / xGEES; 'complex' on real input: real Schur form
 *            converted by Givens rotations (rsf2csf)
 *   expm     scaling and squaring, Pade degrees 3..13 (Al-Mohy & Higham,
 *            SIAM J. Matrix Anal. Appl. 31(3), 2009), triangular inputs with
 *            the exact diagonal / superdiagonal at each squaring
 *   sqrtm    Schur method (Bjorck & Hammarling 1983, Higham 1987)
 *   logm     inverse scaling and squaring on the Schur form with a
 *            Pade approximant (Gauss-Legendre partial fractions)
 *   poly     characteristic polynomial from eig (MATLAB's documented
 *            recurrence)
 *   mpower   integer powers by repeated squaring, otherwise V*D.^p/V
 */
#include "mrt_linalg.h"

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xcalloc(mrt_ctx *c, size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1u, sz);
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

static mrt_z zget(const mrt_lm *A, mrt_int i, mrt_int j)
{
    return A->cx ? mrt_z_make(LM_ZR(A, i, j), LM_ZI(A, i, j)) : mrt_z_make(LM_RE(A, i, j), 0.0);
}

static void zset(mrt_lm *A, mrt_int i, mrt_int j, mrt_z v)
{
    if (A->cx) {
        LM_ZR(A, i, j) = v.re;
        LM_ZI(A, i, j) = v.im;
    } else {
        LM_RE(A, i, j) = v.re;
    }
}

static mrt_z zadd(mrt_z a, mrt_z b)
{
    return mrt_z_make(a.re + b.re, a.im + b.im);
}

static mrt_z zsub(mrt_z a, mrt_z b)
{
    return mrt_z_make(a.re - b.re, a.im - b.im);
}

static mrt_z zconj(mrt_z a)
{
    return mrt_z_make(a.re, -a.im);
}

static mrt_z zscale(mrt_z a, double s)
{
    return mrt_z_make(a.re * s, a.im * s);
}

static int nonfinite_err(mrt_ctx *c, const mrt_lm *A, const char *id, const char *msg)
{
    if (mrt__lm_nonfinite(A)) {
        return mrt_error(c, id, "%s", msg);
    }
    return 0;
}

/* ---- eig ---------------------------------------------------------------- */
/* real xGEEV/xGGEV eigenvector storage -> complex columns */
static int real_pairs_to_cx(mrt_ctx *c, const double *vr, mrt_lint n, const double *wi, mrt_lm *V)
{
    mrt_lint i, j;
    if (mrt__lm_alloc(c, V, n, n, 1)) {
        return MRT_ERR;
    }
    for (j = 0; j < n; j++) {
        if (wi[j] != 0.0 && j + 1 < n) {
            for (i = 0; i < n; i++) {
                LM_ZR(V, i, j) = vr[i + j * n];
                LM_ZI(V, i, j) = vr[i + (j + 1) * n];
                LM_ZR(V, i, j + 1) = vr[i + j * n];
                LM_ZI(V, i, j + 1) = -vr[i + (j + 1) * n];
            }
            j++;
        } else {
            for (i = 0; i < n; i++) {
                LM_ZR(V, i, j) = vr[i + j * n];
            }
        }
    }
    return 0;
}

/* eigenvalues w (n x 1) and, when asked, right (V) and left (W)
   eigenvectors; *herm: Hermitian path taken */
static int eig_std(mrt_ctx *c, const mrt_lm *A, int wantv, int wantw, int nobal, int *herm, mrt_lm *w, mrt_lm *V,
                   mrt_lm *W)
{
    mrt_lint n = A->n, info = 0, lw, ilo, ihi, i;
    mrt_lm F;
    double *work = NULL, *rwork = NULL, *wr = NULL, *wi = NULL, *vl = NULL, *vr = NULL, *scale = NULL, q[4];
    double abnrm, dummy[2];
    int cx = A->cx, anycx = 0, rc = MRT_ERR;
    const char *jl = wantw ? "V" : "N", *jr = wantv ? "V" : "N";
    mrt_lint ldvl = wantw ? n : 1, ldvr = wantv ? n : 1;
    w->a = V->a = W->a = NULL;
    *herm = mrt__lm_is_hermitian(A);
    if (mrt__lm_copy(c, A, cx, &F)) {
        return MRT_ERR;
    }
    if (n == 0) {
        mrt__lm_free(&F);
        if (mrt__lm_alloc(c, w, 0, 1, 0) || mrt__lm_alloc(c, V, 0, 0, 0) || mrt__lm_alloc(c, W, 0, 0, 0)) {
            return MRT_ERR;
        }
        return 0;
    }
    rwork = (double *)xcalloc(c, 4 * (size_t)n + 8, sizeof(double));
    wr = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    wi = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    scale = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    if (!rwork || !wr || !wi || !scale) {
        goto done;
    }
    if (*herm) {
        const char *jz = (wantv || wantw) ? "V" : "N";
        lw = -1;
        if (cx) {
            MRT_F77(zheev)(jz, "U", &n, F.a, &n, wr, q, &lw, rwork, &info MRT_SL2);
        } else {
            MRT_F77(dsyev)(jz, "U", &n, F.a, &n, wr, q, &lw, &info MRT_SL2);
        }
        lw = (mrt_lint)q[0] + 8;
        work = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)lw, sizeof(double));
        if (!work) {
            goto done;
        }
        if (cx) {
            MRT_F77(zheev)(jz, "U", &n, F.a, &n, wr, work, &lw, rwork, &info MRT_SL2);
        } else {
            MRT_F77(dsyev)(jz, "U", &n, F.a, &n, wr, work, &lw, &info MRT_SL2);
        }
        if (info != 0) {
            mrt_error(c, "MATLAB:eig:NoConvergence", "Eigenvalue computation did not converge.");
            goto done;
        }
        if (mrt__lm_alloc(c, w, n, 1, 0)) {
            goto done;
        }
        memcpy(w->a, wr, (size_t)n * sizeof(double));
        if (wantv || wantw) {
            if (mrt__lm_copy(c, &F, cx, V) || (wantw && mrt__lm_copy(c, &F, cx, W))) {
                goto done;
            }
        }
        rc = 0;
        goto done;
    }
    if (wantw) {
        vl = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)(n * n), sizeof(double));
    }
    if (wantv) {
        vr = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)(n * n), sizeof(double));
    }
    if ((wantw && !vl) || (wantv && !vr)) {
        goto done;
    }
    lw = -1;
    if (cx) {
        if (nobal) {
            MRT_F77(zgeevx)("N", jl, jr, "N", &n, F.a, &n, wr, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, &ilo,
                            &ihi, scale, &abnrm, dummy, dummy, q, &lw, rwork, &info MRT_SL4);
        } else {
            MRT_F77(zgeev)(jl, jr, &n, F.a, &n, wr, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, q, &lw, rwork,
                           &info MRT_SL2);
        }
    } else if (nobal) {
        MRT_F77(dgeevx)("N", jl, jr, "N", &n, F.a, &n, wr, wi, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, &ilo,
                        &ihi, scale, &abnrm, dummy, dummy, q, &lw, NULL, &info MRT_SL4);
    } else {
        MRT_F77(dgeev)(jl, jr, &n, F.a, &n, wr, wi, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, q, &lw,
                       &info MRT_SL2);
    }
    lw = (mrt_lint)q[0] + 8;
    work = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)lw, sizeof(double));
    if (!work) {
        goto done;
    }
    if (cx) {
        if (nobal) {
            MRT_F77(zgeevx)("N", jl, jr, "N", &n, F.a, &n, wr, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, &ilo,
                            &ihi, scale, &abnrm, dummy, dummy, work, &lw, rwork, &info MRT_SL4);
        } else {
            MRT_F77(zgeev)(jl, jr, &n, F.a, &n, wr, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, work, &lw, rwork,
                           &info MRT_SL2);
        }
    } else if (nobal) {
        MRT_F77(dgeevx)("N", jl, jr, "N", &n, F.a, &n, wr, wi, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, &ilo,
                        &ihi, scale, &abnrm, dummy, dummy, work, &lw, NULL, &info MRT_SL4);
    } else {
        MRT_F77(dgeev)(jl, jr, &n, F.a, &n, wr, wi, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, work, &lw,
                       &info MRT_SL2);
    }
    if (info != 0) {
        mrt_error(c, "MATLAB:eig:NoConvergence", "Eigenvalue computation did not converge.");
        goto done;
    }
    if (cx) {
        if (mrt__lm_alloc(c, w, n, 1, 1)) {
            goto done;
        }
        memcpy(w->a, wr, 2 * (size_t)n * sizeof(double));
        if (wantv) {
            if (mrt__lm_alloc(c, V, n, n, 1)) {
                goto done;
            }
            memcpy(V->a, vr, 2 * (size_t)(n * n) * sizeof(double));
        }
        if (wantw) {
            if (mrt__lm_alloc(c, W, n, n, 1)) {
                goto done;
            }
            memcpy(W->a, vl, 2 * (size_t)(n * n) * sizeof(double));
        }
        rc = 0;
        goto done;
    }
    for (i = 0; i < n; i++) {
        if (wi[i] != 0.0) {
            anycx = 1;
        }
    }
    if (mrt__lm_alloc(c, w, n, 1, anycx)) {
        goto done;
    }
    for (i = 0; i < n; i++) {
        if (anycx) {
            w->a[2 * i] = wr[i];
            w->a[2 * i + 1] = wi[i];
        } else {
            w->a[i] = wr[i];
        }
    }
    if (wantv) {
        if (anycx ? real_pairs_to_cx(c, vr, n, wi, V) : mrt__lm_alloc(c, V, n, n, 0)) {
            goto done;
        }
        if (!anycx) {
            memcpy(V->a, vr, (size_t)(n * n) * sizeof(double));
        }
    }
    if (wantw) {
        if (anycx ? real_pairs_to_cx(c, vl, n, wi, W) : mrt__lm_alloc(c, W, n, n, 0)) {
            goto done;
        }
        if (!anycx) {
            memcpy(W->a, vl, (size_t)(n * n) * sizeof(double));
        }
    }
    rc = 0;
done:
    if (rc) {
        mrt__lm_free(w);
        mrt__lm_free(V);
        mrt__lm_free(W);
    }
    mrt__lm_free(&F);
    free(work);
    free(rwork);
    free(wr);
    free(wi);
    free(vl);
    free(vr);
    free(scale);
    return rc;
}

/* generalized problem; alg 0 default, 1 'chol', 2 'qz' */
static int eig_gen(mrt_ctx *c, const mrt_lm *A0, const mrt_lm *B0, int alg, int wantv, int wantw, mrt_lm *w,
                   mrt_lm *V, mrt_lm *W)
{
    mrt_lint n = A0->n, info = 0, lw, i, one = 1;
    mrt_lm A, B;
    double *work = NULL, *rwork = NULL, *ar = NULL, *ai = NULL, *be = NULL, *vl = NULL, *vr = NULL, q[4], dummy[2];
    int cx = A0->cx || B0->cx, anycx = 0, rc = MRT_ERR;
    const char *jl = wantw ? "V" : "N", *jr = wantv ? "V" : "N";
    mrt_lint ldvl = wantw ? n : 1, ldvr = wantv ? n : 1;
    w->a = V->a = W->a = NULL;
    A.a = B.a = NULL;
    if (n == 0) {
        if (mrt__lm_alloc(c, w, 0, 1, 0) || mrt__lm_alloc(c, V, 0, 0, 0) || mrt__lm_alloc(c, W, 0, 0, 0)) {
            return MRT_ERR;
        }
        return 0;
    }
    rwork = (double *)xcalloc(c, 8 * (size_t)n + 8, sizeof(double));
    ar = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    ai = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    be = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    if (!rwork || !ar || !ai || !be) {
        goto done;
    }
    if (alg != 2 && mrt__lm_is_hermitian(A0) && mrt__lm_is_hermitian(B0)) {
        const char *jz = (wantv || wantw) ? "V" : "N";
        if (mrt__lm_copy(c, A0, cx, &A) || mrt__lm_copy(c, B0, cx, &B)) {
            goto done;
        }
        lw = -1;
        if (cx) {
            MRT_F77(zhegv)(&one, jz, "U", &n, A.a, &n, B.a, &n, ar, q, &lw, rwork, &info MRT_SL2);
        } else {
            MRT_F77(dsygv)(&one, jz, "U", &n, A.a, &n, B.a, &n, ar, q, &lw, &info MRT_SL2);
        }
        lw = (mrt_lint)q[0] + 8;
        work = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)lw, sizeof(double));
        if (!work) {
            goto done;
        }
        if (cx) {
            MRT_F77(zhegv)(&one, jz, "U", &n, A.a, &n, B.a, &n, ar, work, &lw, rwork, &info MRT_SL2);
        } else {
            MRT_F77(dsygv)(&one, jz, "U", &n, A.a, &n, B.a, &n, ar, work, &lw, &info MRT_SL2);
        }
        if (info == 0) {
            if (mrt__lm_alloc(c, w, n, 1, 0)) {
                goto done;
            }
            memcpy(w->a, ar, (size_t)n * sizeof(double));
            if ((wantv && mrt__lm_copy(c, &A, cx, V)) || (wantw && mrt__lm_copy(c, &A, cx, W))) {
                goto done;
            }
            rc = 0;
            goto done;
        }
        if (info <= n) {
            mrt_error(c, "MATLAB:eig:NoConvergence", "Eigenvalue computation did not converge.");
            goto done;
        }
        /* B not positive definite: QZ */
        mrt__lm_free(&A);
        mrt__lm_free(&B);
        free(work);
        work = NULL;
    }
    if (mrt__lm_copy(c, A0, cx, &A) || mrt__lm_copy(c, B0, cx, &B)) {
        goto done;
    }
    if (wantw) {
        vl = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)(n * n), sizeof(double));
    }
    if (wantv) {
        vr = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)(n * n), sizeof(double));
    }
    if ((wantw && !vl) || (wantv && !vr)) {
        goto done;
    }
    lw = -1;
    if (cx) {
        MRT_F77(zggev)(jl, jr, &n, A.a, &n, B.a, &n, ar, be, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, q, &lw,
                       rwork, &info MRT_SL2);
    } else {
        MRT_F77(dggev)(jl, jr, &n, A.a, &n, B.a, &n, ar, ai, be, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, q,
                       &lw, &info MRT_SL2);
    }
    lw = (mrt_lint)q[0] + 8;
    work = (double *)xcalloc(c, (cx ? 2u : 1u) * (size_t)lw, sizeof(double));
    if (!work) {
        goto done;
    }
    if (cx) {
        MRT_F77(zggev)(jl, jr, &n, A.a, &n, B.a, &n, ar, be, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr, work,
                       &lw, rwork, &info MRT_SL2);
    } else {
        MRT_F77(dggev)(jl, jr, &n, A.a, &n, B.a, &n, ar, ai, be, vl ? vl : dummy, &ldvl, vr ? vr : dummy, &ldvr,
                       work, &lw, &info MRT_SL2);
    }
    if (info != 0) {
        mrt_error(c, "MATLAB:eig:NoConvergence", "Eigenvalue computation did not converge.");
        goto done;
    }
    if (cx) {
        if (mrt__lm_alloc(c, w, n, 1, 1)) {
            goto done;
        }
        for (i = 0; i < n; i++) {
            mrt_z v = mrt_z_div(mrt_z_make(ar[2 * i], ar[2 * i + 1]), mrt_z_make(be[2 * i], be[2 * i + 1]));
            w->a[2 * i] = v.re;
            w->a[2 * i + 1] = v.im;
        }
        if (wantv) {
            if (mrt__lm_alloc(c, V, n, n, 1)) {
                goto done;
            }
            memcpy(V->a, vr, 2 * (size_t)(n * n) * sizeof(double));
        }
        if (wantw) {
            if (mrt__lm_alloc(c, W, n, n, 1)) {
                goto done;
            }
            memcpy(W->a, vl, 2 * (size_t)(n * n) * sizeof(double));
        }
        rc = 0;
        goto done;
    }
    for (i = 0; i < n; i++) {
        if (ai[i] != 0.0) {
            anycx = 1;
        }
    }
    if (mrt__lm_alloc(c, w, n, 1, anycx)) {
        goto done;
    }
    for (i = 0; i < n; i++) {
        if (anycx) {
            w->a[2 * i] = ar[i] / be[i];
            w->a[2 * i + 1] = ai[i] / be[i];
        } else {
            w->a[i] = ar[i] / be[i];
        }
    }
    if (wantv) {
        if (anycx ? real_pairs_to_cx(c, vr, n, ai, V) : mrt__lm_alloc(c, V, n, n, 0)) {
            goto done;
        }
        if (!anycx) {
            memcpy(V->a, vr, (size_t)(n * n) * sizeof(double));
        }
    }
    if (wantw) {
        if (anycx ? real_pairs_to_cx(c, vl, n, ai, W) : mrt__lm_alloc(c, W, n, n, 0)) {
            goto done;
        }
        if (!anycx) {
            memcpy(W->a, vl, (size_t)(n * n) * sizeof(double));
        }
    }
    rc = 0;
done:
    if (rc) {
        mrt__lm_free(w);
        mrt__lm_free(V);
        mrt__lm_free(W);
    }
    mrt__lm_free(&A);
    mrt__lm_free(&B);
    free(work);
    free(rwork);
    free(ar);
    free(ai);
    free(be);
    free(vl);
    free(vr);
    return rc;
}

/* diagonal matrix from a vector */
static int diag_of(mrt_ctx *c, const mrt_lm *w, mrt_lm *D)
{
    mrt_int i, n = w->m;
    if (mrt__lm_alloc(c, D, n, n, w->cx)) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        zset(D, i, i, w->cx ? mrt_z_make(w->a[2 * i], w->a[2 * i + 1]) : mrt_z_make(w->a[i], 0.0));
    }
    return 0;
}

static int eig_check(mrt_ctx *c, const mrt_lm *A)
{
    if (A->m != A->n) {
        return mrt_error(c, "MATLAB:square", "Matrix must be square.");
    }
    return nonfinite_err(c, A, "MATLAB:eig:matrixWithNaNInf", "Input matrix contains NaN or Inf.");
}

int mrt_bi_eig(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, B, w, V, W, D;
    int k, first = 1, gen = 0, vecfmt = -1, nobal = 0, alg = 0, herm = 0, rc;
    MRT_ARGS(1, 4, 3);
    if (nin >= 2 && in[1]->cls != MRT_CHAR) {
        gen = 1;
        first = 2;
    }
    for (k = first; k < nin; k++) {
        if (mrt_is_string(in[k], "vector")) {
            vecfmt = 1;
        } else if (mrt_is_string(in[k], "matrix")) {
            vecfmt = 0;
        } else if (mrt_is_string(in[k], "nobalance")) {
            nobal = 1;
        } else if (mrt_is_string(in[k], "balance")) {
            nobal = 0;
        } else if (gen && mrt_is_string(in[k], "chol")) {
            alg = 1;
        } else if (gen && mrt_is_string(in[k], "qz")) {
            alg = 2;
        } else {
            return mrt_error(c, "MATLAB:eig:invalidOption", "Invalid option.");
        }
    }
    if (mrt__lin_arg(c, in[0], "eig", 0, &A)) {
        return MRT_ERR;
    }
    if (eig_check(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    if (gen) {
        if (mrt__lin_arg(c, in[1], "eig", 0, &B)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        if (B.m != A.m || B.n != A.n) {
            mrt__lm_free(&A);
            mrt__lm_free(&B);
            return mrt_error(c, "MATLAB:eig:sizeMismatch", "Matrices must be of equal size.");
        }
        if (eig_check(c, &B)) {
            mrt__lm_free(&A);
            mrt__lm_free(&B);
            return MRT_ERR;
        }
        rc = eig_gen(c, &A, &B, alg, nout >= 2, nout >= 3, &w, &V, &W);
        mrt__lm_free(&B);
    } else {
        rc = eig_std(c, &A, nout >= 2, nout >= 3, nobal, &herm, &w, &V, &W);
    }
    mrt__lm_free(&A);
    if (rc) {
        return MRT_ERR;
    }
    if (nout <= 1) {
        mrt__lm_free(&V);
        mrt__lm_free(&W);
        if (vecfmt == 0) {
            if (diag_of(c, &w, &D)) {
                mrt__lm_free(&w);
                return MRT_ERR;
            }
            mrt__lm_free(&w);
            return put(c, out, 0, &D);
        }
        return put(c, out, 0, &w);
    }
    if (vecfmt != 1) {
        if (diag_of(c, &w, &D)) {
            mrt__lm_free(&w);
            mrt__lm_free(&V);
            mrt__lm_free(&W);
            return MRT_ERR;
        }
        mrt__lm_free(&w);
    } else {
        D = w;
    }
    if (put(c, out, 0, &V)) {
        mrt__lm_free(&D);
        mrt__lm_free(&W);
        return MRT_ERR;
    }
    if (put(c, out, 1, &D)) {
        mrt__lm_free(&W);
        free_outs(out, 1);
        return MRT_ERR;
    }
    if (nout >= 3) {
        if (put(c, out, 2, &W)) {
            free_outs(out, 2);
            return MRT_ERR;
        }
    } else {
        mrt__lm_free(&W);
    }
    return 0;
}

/* ---- balance -------------------------------------------------------------- */
int mrt_bi_balance(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, T, S, P;
    mrt_lint n, ilo = 1, ihi = 0, info = 0, i, j, ii, k;
    double *scale;
    const char *job = "B";
    MRT_ARGS(1, 2, 3);
    if (nin == 2) {
        if (!mrt_is_string(in[1], "noperm")) {
            return mrt_error(c, "MATLAB:balance:invalidOption", "Option must be 'noperm'.");
        }
        job = "S";
    }
    if (mrt__lin_arg(c, in[0], "balance", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A) ||
        nonfinite_err(c, &A, "MATLAB:balance:matrixWithNaNInf", "Input to BALANCE must not contain NaN or Inf.")) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    scale = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    if (!scale) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    if (n > 0) {
        if (A.cx) {
            MRT_F77(zgebal)(job, &n, A.a, &n, &ilo, &ihi, scale, &info MRT_SL1);
        } else {
            MRT_F77(dgebal)(job, &n, A.a, &n, &ilo, &ihi, scale, &info MRT_SL1);
        }
    }
    if (nout <= 1) {
        free(scale);
        return put(c, out, 0, &A);
    }
    /* T = P*D: the scaling, then xGEBAK's row interchanges */
    if (mrt__lm_alloc(c, &T, n, n, 0)) {
        free(scale);
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        LM_RE(&T, i, i) = (i + 1 >= ilo && i + 1 <= ihi) ? scale[i] : 1.0;
    }
    for (ii = 1; ii <= n; ii++) {
        i = ii;
        if (i >= ilo && i <= ihi) {
            continue;
        }
        if (i < ilo) {
            i = ilo - ii;
        }
        k = (mrt_lint)scale[i - 1];
        if (k == i) {
            continue;
        }
        for (j = 0; j < n; j++) {
            double t = LM_RE(&T, i - 1, j);
            LM_RE(&T, i - 1, j) = LM_RE(&T, k - 1, j);
            LM_RE(&T, k - 1, j) = t;
        }
    }
    free(scale);
    if (nout == 2) {
        if (put(c, out, 0, &T)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        if (put(c, out, 1, &A)) {
            free_outs(out, 1);
            return MRT_ERR;
        }
        return 0;
    }
    /* T(:,P) = diag(S) */
    if (mrt__lm_alloc(c, &S, n, 1, 0) || mrt__lm_alloc(c, &P, n, 1, 0)) {
        mrt__lm_free(&T);
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) {
            if (LM_RE(&T, i, j) != 0.0) {
                P.a[i] = (double)(j + 1);
                S.a[i] = LM_RE(&T, i, j);
            }
        }
    }
    mrt__lm_free(&T);
    if (put(c, out, 0, &S)) {
        mrt__lm_free(&P);
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    if (put(c, out, 1, &P)) {
        mrt__lm_free(&A);
        free_outs(out, 1);
        return MRT_ERR;
    }
    if (put(c, out, 2, &A)) {
        free_outs(out, 2);
        return MRT_ERR;
    }
    return 0;
}

/* ---- hess -------------------------------------------------------------------- */
int mrt_bi_hess(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, H, P;
    mrt_lint n, info = 0, lw, i, j;
    double *tau = NULL, *work = NULL, *d = NULL, *e = NULL;
    int herm, cx;
    MRT_ARGS(1, 1, 2);
    if (mrt__lin_arg(c, in[0], "hess", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    cx = A.cx;
    herm = mrt__lm_is_hermitian(&A);
    H.a = P.a = NULL;
    tau = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    d = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    e = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    lw = 64 * (n + 1);
    work = (double *)xcalloc(c, 2 * (size_t)lw, sizeof(double));
    if (!tau || !d || !e || !work) {
        goto fail;
    }
    if (herm) {
        if (n > 0) {
            if (cx) {
                MRT_F77(zhetrd)("U", &n, A.a, &n, d, e, tau, work, &lw, &info MRT_SL1);
            } else {
                MRT_F77(dsytrd)("U", &n, A.a, &n, d, e, tau, work, &lw, &info MRT_SL1);
            }
        }
        if (mrt__lm_alloc(c, &H, n, n, 0)) {
            goto fail;
        }
        for (i = 0; i < n; i++) {
            LM_RE(&H, i, i) = d[i];
            if (i + 1 < n) {
                LM_RE(&H, i, i + 1) = e[i];
                LM_RE(&H, i + 1, i) = e[i];
            }
        }
        if (nout >= 2) {
            if (mrt__lm_copy(c, &A, cx, &P)) {
                goto fail;
            }
            if (n > 0) {
                if (cx) {
                    MRT_F77(zungtr)("U", &n, P.a, &n, tau, work, &lw, &info MRT_SL1);
                } else {
                    MRT_F77(dorgtr)("U", &n, P.a, &n, tau, work, &lw, &info MRT_SL1);
                }
            }
        }
    } else {
        mrt_lint ilo = 1, ihi = n;
        if (n > 0) {
            if (cx) {
                MRT_F77(zgehrd)(&n, &ilo, &ihi, A.a, &n, tau, work, &lw, &info);
            } else {
                MRT_F77(dgehrd)(&n, &ilo, &ihi, A.a, &n, tau, work, &lw, &info);
            }
        }
        if (mrt__lm_copy(c, &A, cx, &H)) {
            goto fail;
        }
        for (j = 0; j < n; j++) {
            for (i = j + 2; i < n; i++) {
                zset(&H, i, j, mrt_z_make(0.0, 0.0));
            }
        }
        if (nout >= 2) {
            if (mrt__lm_copy(c, &A, cx, &P)) {
                goto fail;
            }
            if (n > 0) {
                if (cx) {
                    MRT_F77(zunghr)(&n, &ilo, &ihi, P.a, &n, tau, work, &lw, &info);
                } else {
                    MRT_F77(dorghr)(&n, &ilo, &ihi, P.a, &n, tau, work, &lw, &info);
                }
            }
        }
    }
    mrt__lm_free(&A);
    free(tau);
    free(work);
    free(d);
    free(e);
    if (nout <= 1) {
        return put(c, out, 0, &H);
    }
    if (put(c, out, 0, &P)) {
        mrt__lm_free(&H);
        return MRT_ERR;
    }
    if (put(c, out, 1, &H)) {
        free_outs(out, 1);
        return MRT_ERR;
    }
    return 0;
fail:
    mrt__lm_free(&A);
    mrt__lm_free(&H);
    mrt__lm_free(&P);
    free(tau);
    free(work);
    free(d);
    free(e);
    return MRT_ERR;
}

/* ---- Schur forms ------------------------------------------------------------- */
/* Schur form T and vectors U of A (real Schur for real A); wr/wi (n each)
   receive the eigenvalues in Schur order when non-NULL.  Hermitian A: the
   eigendecomposition (T real diagonal, ascending); otherwise Hessenberg
   reduction and QR iteration without balancing (xGEHRD, xORGHR/xUNGHR,
   xHSEQR) */
static int schur_lm(mrt_ctx *c, const mrt_lm *A, mrt_lm *U, mrt_lm *T, double *wr, double *wi)
{
    mrt_lint n = A->n, info = 0, lw, ilo = 1, ihi = A->n, i, j;
    double *work = NULL, *tau = NULL, *w = NULL, *wim = NULL, q[4];
    int cx = A->cx, rc = MRT_ERR;
    U->a = T->a = NULL;
    if (n == 0) {
        if (mrt__lm_alloc(c, T, 0, 0, cx) || mrt__lm_alloc(c, U, 0, 0, cx)) {
            mrt__lm_free(T);
            return MRT_ERR;
        }
        return 0;
    }
    if (mrt__lm_is_hermitian(A)) {
        mrt_lm ev, V, W;
        int herm;
        if (eig_std(c, A, 1, 0, 0, &herm, &ev, &V, &W)) {
            return MRT_ERR;
        }
        mrt__lm_free(&W);
        if (diag_of(c, &ev, T)) {
            mrt__lm_free(&ev);
            mrt__lm_free(&V);
            return MRT_ERR;
        }
        if (wr) {
            for (i = 0; i < n; i++) {
                wr[i] = ev.a[i];
                wi[i] = 0.0;
            }
        }
        mrt__lm_free(&ev);
        *U = V;
        return 0;
    }
    if (mrt__lm_copy(c, A, cx, T)) {
        return MRT_ERR;
    }
    tau = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    w = (double *)xcalloc(c, 2 * (size_t)n + 2, sizeof(double));
    wim = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    lw = 64 * (n + 1);
    work = (double *)xcalloc(c, 2 * (size_t)lw, sizeof(double));
    if (!tau || !w || !wim || !work) {
        goto done;
    }
    if (cx) {
        MRT_F77(zgehrd)(&n, &ilo, &ihi, T->a, &n, tau, work, &lw, &info);
    } else {
        MRT_F77(dgehrd)(&n, &ilo, &ihi, T->a, &n, tau, work, &lw, &info);
    }
    if (mrt__lm_copy(c, T, cx, U)) {
        goto done;
    }
    if (cx) {
        MRT_F77(zunghr)(&n, &ilo, &ihi, U->a, &n, tau, work, &lw, &info);
    } else {
        MRT_F77(dorghr)(&n, &ilo, &ihi, U->a, &n, tau, work, &lw, &info);
    }
    {
        mrt_lint ql = -1;
        if (cx) {
            MRT_F77(zhseqr)("S", "V", &n, &ilo, &ihi, T->a, &n, w, U->a, &n, q, &ql, &info MRT_SL2);
        } else {
            MRT_F77(dhseqr)("S", "V", &n, &ilo, &ihi, T->a, &n, w, wim, U->a, &n, q, &ql, &info MRT_SL2);
        }
        if ((mrt_lint)q[0] > lw) {
            lw = (mrt_lint)q[0] + 8;
            free(work);
            work = (double *)xcalloc(c, 2 * (size_t)lw, sizeof(double));
            if (!work) {
                goto done;
            }
        }
    }
    if (cx) {
        MRT_F77(zhseqr)("S", "V", &n, &ilo, &ihi, T->a, &n, w, U->a, &n, work, &lw, &info MRT_SL2);
    } else {
        MRT_F77(dhseqr)("S", "V", &n, &ilo, &ihi, T->a, &n, w, wim, U->a, &n, work, &lw, &info MRT_SL2);
    }
    if (info != 0) {
        mrt_error(c, "MATLAB:schur:NoConvergence", "Schur decomposition did not converge.");
        goto done;
    }
    /* quasi-triangular: clear below the subdiagonal */
    for (j = 0; j < n; j++) {
        for (i = j + (cx ? 1 : 2); i < n; i++) {
            zset(T, i, j, mrt_z_make(0.0, 0.0));
        }
    }
    if (wr) {
        for (i = 0; i < n; i++) {
            wr[i] = cx ? w[2 * i] : w[i];
            wi[i] = cx ? w[2 * i + 1] : wim[i];
        }
    }
    rc = 0;
done:
    if (rc) {
        mrt__lm_free(U);
        mrt__lm_free(T);
    }
    free(work);
    free(tau);
    free(w);
    free(wim);
    return rc;
}

/* real Schur form -> complex Schur form (Givens rotation per 2x2 block,
   bottom to top; the eigenvalue with positive imaginary part goes first) */
static int rsf2csf(mrt_ctx *c, mrt_lm *U, mrt_lm *T, const double *wr, const double *wi)
{
    mrt_lm U2, T2;
    mrt_int n = T->n, m, i, j;
    if (mrt__lm_copy(c, U, 1, &U2)) {
        return MRT_ERR;
    }
    if (mrt__lm_copy(c, T, 1, &T2)) {
        mrt__lm_free(&U2);
        return MRT_ERR;
    }
    for (m = n - 1; m >= 1; m--) {
        double t = LM_ZR(&T2, m, m - 1), r;
        mrt_z mu, cc;
        double s;
        if (t == 0.0) {
            continue;
        }
        mu = mrt_z_make(wr[m - 1] - LM_ZR(&T2, m, m), wi[m - 1] > 0 ? wi[m - 1] : -wi[m - 1]);
        r = mrt_fd_hypot(mrt_z_abs(mu), t);
        cc = zscale(mu, 1.0 / r);
        s = t / r;
        /* T(k, m-1:n) = G*T(k, m-1:n), G = [c' s; -s c] */
        for (j = m - 1; j < n; j++) {
            mrt_z x = zget(&T2, m - 1, j), y = zget(&T2, m, j);
            zset(&T2, m - 1, j, zadd(mrt_z_mul(zconj(cc), x), zscale(y, s)));
            zset(&T2, m, j, zadd(zscale(x, -s), mrt_z_mul(cc, y)));
        }
        /* T(1:m, k) = T(1:m, k)*G', U(:, k) = U(:, k)*G', G' = [c -s; s c'] */
        for (i = 0; i <= m; i++) {
            mrt_z x = zget(&T2, i, m - 1), y = zget(&T2, i, m);
            zset(&T2, i, m - 1, zadd(mrt_z_mul(x, cc), zscale(y, s)));
            zset(&T2, i, m, zadd(zscale(x, -s), mrt_z_mul(y, zconj(cc))));
        }
        for (i = 0; i < n; i++) {
            mrt_z x = zget(&U2, i, m - 1), y = zget(&U2, i, m);
            zset(&U2, i, m - 1, zadd(mrt_z_mul(x, cc), zscale(y, s)));
            zset(&U2, i, m, zadd(zscale(x, -s), mrt_z_mul(y, zconj(cc))));
        }
        LM_ZR(&T2, m, m - 1) = 0.0;
        LM_ZI(&T2, m, m - 1) = 0.0;
    }
    mrt__lm_free(U);
    mrt__lm_free(T);
    *U = U2;
    *T = T2;
    return 0;
}

static int has_blocks(const mrt_lm *T)
{
    mrt_int i;
    if (T->cx) {
        return 0;
    }
    for (i = 1; i < T->n; i++) {
        if (LM_RE(T, i, i - 1) != 0.0) {
            return 1;
        }
    }
    return 0;
}

int mrt_bi_schur(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, T;
    double *wr = NULL, *wi = NULL;
    int cplx = 0;
    MRT_ARGS(1, 2, 2);
    if (nin == 2) {
        if (mrt_is_string(in[1], "complex")) {
            cplx = 1;
        } else if (!mrt_is_string(in[1], "real")) {
            return mrt_error(c, "MATLAB:schur:invalidOption", "Second input must be 'real' or 'complex'.");
        }
    }
    if (mrt__lin_arg(c, in[0], "schur", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A) ||
        nonfinite_err(c, &A, "MATLAB:schur:matrixWithNaNInf", "Input to SCHUR must not contain NaN or Inf.")) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    wr = (double *)xcalloc(c, (size_t)A.n + 1, sizeof(double));
    wi = (double *)xcalloc(c, (size_t)A.n + 1, sizeof(double));
    if (!wr || !wi || schur_lm(c, &A, &U, &T, wr, wi)) {
        free(wr);
        free(wi);
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    mrt__lm_free(&A);
    if (cplx && has_blocks(&T) && rsf2csf(c, &U, &T, wr, wi)) {
        free(wr);
        free(wi);
        mrt__lm_free(&U);
        mrt__lm_free(&T);
        return MRT_ERR;
    }
    free(wr);
    free(wi);
    if (nout <= 1) {
        mrt__lm_free(&U);
        return put(c, out, 0, &T);
    }
    if (put(c, out, 0, &U)) {
        mrt__lm_free(&T);
        return MRT_ERR;
    }
    if (put(c, out, 1, &T)) {
        free_outs(out, 1);
        return MRT_ERR;
    }
    return 0;
}

/* ---- matrix functions on the Schur form ------------------------------------ */
/* complex Schur form of A: U, T (complex upper triangular); nonpos: some
   eigenvalue is real and <= 0 (strictly < 0 when strict) */
static int cschur(mrt_ctx *c, const mrt_lm *A, mrt_lm *U, mrt_lm *T, int *negreal, int *zero)
{
    double *wr, *wi;
    mrt_int i, n = A->n;
    int rc;
    wr = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    wi = (double *)xcalloc(c, (size_t)n + 1, sizeof(double));
    if (!wr || !wi) {
        free(wr);
        free(wi);
        return MRT_ERR;
    }
    rc = schur_lm(c, A, U, T, wr, wi);
    if (rc == 0) {
        *negreal = 0;
        *zero = 0;
        for (i = 0; i < n; i++) {
            if (wi[i] == 0.0 && wr[i] < 0.0) {
                *negreal = 1;
            }
            if (wi[i] == 0.0 && wr[i] == 0.0) {
                *zero = 1;
            }
        }
        if (has_blocks(T)) {
            rc = rsf2csf(c, U, T, wr, wi);
        }
        if (rc == 0 && !T->cx) {
            mrt_lm U2, T2;
            if (mrt__lm_copy(c, U, 1, &U2) || mrt__lm_copy(c, T, 1, &T2)) {
                rc = MRT_ERR;
            } else {
                mrt__lm_free(U);
                mrt__lm_free(T);
                *U = U2;
                *T = T2;
            }
        }
    }
    free(wr);
    free(wi);
    return rc;
}

/* X = U*R*U' */
static int unschur(mrt_ctx *c, const mrt_lm *U, const mrt_lm *R, mrt_lm *X)
{
    mrt_lm UR, Ut;
    int rc;
    if (mrt__lm_mul(c, U, R, &UR)) {
        return MRT_ERR;
    }
    if (mrt__lm_transpose(c, U, 1, &Ut)) {
        mrt__lm_free(&UR);
        return MRT_ERR;
    }
    rc = mrt__lm_mul(c, &UR, &Ut, X);
    mrt__lm_free(&UR);
    mrt__lm_free(&Ut);
    return rc;
}

/* principal square root of an upper triangular complex T (in R) */
static int sqrt_tri(mrt_ctx *c, const mrt_lm *T, mrt_lm *R)
{
    mrt_int n = T->n, i, j, k;
    if (mrt__lm_alloc(c, R, n, n, 1)) {
        return MRT_ERR;
    }
    for (j = 0; j < n; j++) {
        zset(R, j, j, mrt_z_sqrt(zget(T, j, j)));
        for (i = j - 1; i >= 0; i--) {
            mrt_z s = mrt_z_make(0.0, 0.0), den;
            for (k = i + 1; k < j; k++) {
                s = zadd(s, mrt_z_mul(zget(R, i, k), zget(R, k, j)));
            }
            den = zadd(zget(R, i, i), zget(R, j, j));
            zset(R, i, j, mrt_z_div(zsub(zget(T, i, j), s), den));
        }
    }
    return 0;
}

static int real_part(mrt_ctx *c, mrt_lm *X)
{
    mrt_lm Y;
    if (!X->cx) {
        return 0;
    }
    if (mrt__lm_copy(c, X, 0, &Y)) {
        return MRT_ERR;
    }
    mrt__lm_free(X);
    *X = Y;
    return 0;
}

static int finite_arg(mrt_ctx *c, const mrt_val *v, const char *fn, mrt_lm *A)
{
    if (mrt__lin_arg(c, v, fn, 0, A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, A) || nonfinite_err(c, A, "MATLAB:expectedFinite", "Expected input to be finite.")) {
        mrt__lm_free(A);
        return MRT_ERR;
    }
    return 0;
}

int mrt_bi_sqrtm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, T, R, X;
    int neg = 0, zero = 0, realin, rc;
    MRT_ARGS(1, 1, 1);
    if (finite_arg(c, in[0], "sqrtm", &A)) {
        return MRT_ERR;
    }
    realin = !A.cx;
    if (A.n == 0) {
        return put(c, out, 0, &A);
    }
    rc = cschur(c, &A, &U, &T, &neg, &zero);
    mrt__lm_free(&A);
    if (rc) {
        return MRT_ERR;
    }
    if (!realin) {
        mrt_int i;
        for (i = 0; i < T.n; i++) {
            if (LM_ZR(&T, i, i) == 0.0 && LM_ZI(&T, i, i) == 0.0) {
                zero = 1;
            }
        }
    }
    if (zero) {
        mrt_warning(c, "MATLAB:sqrtm:SingularMatrix", "Matrix is singular and may not have a square root.");
    }
    rc = sqrt_tri(c, &T, &R);
    mrt__lm_free(&T);
    if (rc == 0) {
        rc = unschur(c, &U, &R, &X);
        mrt__lm_free(&R);
    }
    mrt__lm_free(&U);
    if (rc) {
        return MRT_ERR;
    }
    if (realin && !neg && real_part(c, &X)) {
        mrt__lm_free(&X);
        return MRT_ERR;
    }
    return put(c, out, 0, &X);
}

/* log of an upper triangular complex T: inverse scaling and squaring with
   the [8/8] Pade approximant of log(1+x) in partial fractions */
static int log_tri(mrt_ctx *c, const mrt_lm *T0, mrt_lm *L)
{
    static const double gx[8] = { -0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
                                  -0.1834346424956498, 0.1834346424956498, 0.5255324099163290,
                                  0.7966664774136267, 0.9602898564975363 };
    static const double gw[8] = { 0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
                                  0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
                                  0.2223810344533745, 0.1012285362903763 };
    mrt_lm T, R, X, M, Y;
    mrt_lint n = T0->n, i, j, s = 0, q;
    double nrm, f;
    if (mrt__lm_copy(c, T0, 1, &T)) {
        return MRT_ERR;
    }
    for (;;) {
        nrm = 0.0;
        for (j = 0; j < n; j++) {
            double cs = 0.0;
            for (i = 0; i <= j; i++) {
                mrt_z v = zget(&T, i, j);
                if (i == j) {
                    v.re -= 1.0;
                }
                cs += mrt_z_abs(v);
            }
            if (cs > nrm) {
                nrm = cs;
            }
        }
        if (nrm <= 0.25 || s >= 100) {
            break;
        }
        if (sqrt_tri(c, &T, &R)) {
            mrt__lm_free(&T);
            return MRT_ERR;
        }
        mrt__lm_free(&T);
        T = R;
        s++;
    }
    /* X = T - I */
    X = T;
    for (i = 0; i < n; i++) {
        LM_ZR(&X, i, i) -= 1.0;
    }
    if (mrt__lm_alloc(c, L, n, n, 1)) {
        mrt__lm_free(&X);
        return MRT_ERR;
    }
    for (q = 0; q < 8; q++) {
        double xq = 0.5 * (1.0 + gx[q]), wq = 0.5 * gw[q];
        double one[2];
        /* Y = (I + xq X) \ X */
        if (mrt__lm_copy(c, &X, 1, &M) || mrt__lm_copy(c, &X, 1, &Y)) {
            mrt__lm_free(&X);
            mrt__lm_free(&M);
            mrt__lm_free(L);
            return MRT_ERR;
        }
        for (i = 0; i < n * n * 2; i++) {
            M.a[i] *= xq;
        }
        for (i = 0; i < n; i++) {
            LM_ZR(&M, i, i) += 1.0;
        }
        one[0] = 1.0;
        one[1] = 0.0;
        MRT_F77(ztrsm)("L", "U", "N", "N", &n, &n, one, M.a, &n, Y.a, &n MRT_SL4);
        for (i = 0; i < n * n * 2; i++) {
            L->a[i] += wq * Y.a[i];
        }
        mrt__lm_free(&M);
        mrt__lm_free(&Y);
    }
    mrt__lm_free(&X);
    f = ldexp(1.0, (int)s);
    for (i = 0; i < n * n * 2; i++) {
        L->a[i] *= f;
    }
    /* exact diagonal and first superdiagonal */
    for (i = 0; i < n; i++) {
        zset(L, i, i, mrt_z_log(zget(T0, i, i)));
    }
    for (i = 0; i + 1 < n; i++) {
        mrt_z l1 = zget(T0, i, i), l2 = zget(T0, i + 1, i + 1), t12 = zget(T0, i, i + 1), d, v;
        if (l1.re == l2.re && l1.im == l2.im) {
            v = mrt_z_div(t12, l1);
        } else {
            d = zsub(l2, l1);
            if (mrt_z_abs(d) > 0.5 * (mrt_z_abs(l1) > mrt_z_abs(l2) ? mrt_z_abs(l1) : mrt_z_abs(l2))) {
                v = mrt_z_div(mrt_z_mul(t12, zsub(mrt_z_log(l2), mrt_z_log(l1))), d);
            } else {
                mrt_z z = mrt_z_div(d, zadd(l2, l1));
                mrt_z dl = zsub(mrt_z_log(l2), mrt_z_log(l1));
                double u = ceil((dl.im - M_PI) / (2.0 * M_PI));
                mrt_z num = zadd(zscale(mrt_z_atanh(z), 2.0), mrt_z_make(0.0, 2.0 * M_PI * u));
                v = mrt_z_div(mrt_z_mul(t12, num), d);
            }
        }
        zset(L, i, i + 1, v);
    }
    return 0;
}

int mrt_bi_logm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, U, T, L, X;
    int neg = 0, zero = 0, realin, rc;
    mrt_int i;
    MRT_ARGS(1, 1, 1);
    if (finite_arg(c, in[0], "logm", &A)) {
        return MRT_ERR;
    }
    realin = !A.cx;
    if (A.n == 0) {
        return put(c, out, 0, &A);
    }
    rc = cschur(c, &A, &U, &T, &neg, &zero);
    mrt__lm_free(&A);
    if (rc) {
        return MRT_ERR;
    }
    if (!realin) {
        for (i = 0; i < T.n; i++) {
            if (LM_ZI(&T, i, i) == 0.0 && LM_ZR(&T, i, i) <= 0.0) {
                neg = 1;
            }
        }
    }
    if (neg || zero) {
        mrt_warning(c, "MATLAB:logm:nonPosRealEig",
                    "Principal matrix logarithm is not defined for A with nonpositive real eigenvalues. A non-principal matrix logarithm is returned.");
    }
    rc = log_tri(c, &T, &L);
    mrt__lm_free(&T);
    if (rc == 0) {
        rc = unschur(c, &U, &L, &X);
        mrt__lm_free(&L);
    }
    mrt__lm_free(&U);
    if (rc) {
        return MRT_ERR;
    }
    if (realin && !neg && !zero && real_part(c, &X)) {
        mrt__lm_free(&X);
        return MRT_ERR;
    }
    return put(c, out, 0, &X);
}

/* ---- expm ---------------------------------------------------------------------- */
static const double PADE3[] = { 120.0, 60.0, 12.0, 1.0 };
static const double PADE5[] = { 30240.0, 15120.0, 3360.0, 420.0, 30.0, 1.0 };
static const double PADE7[] = { 17297280.0, 8648640.0, 1995840.0, 277200.0, 25200.0, 1512.0, 56.0, 1.0 };
static const double PADE9[] = { 17643225600.0, 8821612800.0, 2075673600.0, 302702400.0, 30270240.0,
                                2162160.0, 110880.0, 3960.0, 90.0, 1.0 };
static const double PADE13[] = { 64764752532480000.0, 32382376266240000.0, 7771770303897600.0,
                                 1187353796428800.0, 129060195264000.0, 10559470521600.0,
                                 670442572800.0, 33522128640.0, 1323241920.0, 40840800.0,
                                 960960.0, 16380.0, 182.0, 1.0 };

static double norm1(const mrt_lm *A)
{
    mrt_int i, j;
    double r = 0.0;
    for (j = 0; j < A->n; j++) {
        double s = 0.0;
        for (i = 0; i < A->m; i++) {
            s += mrt_z_abs(zget(A, i, j));
        }
        if (s > r) {
            r = s;
        }
    }
    return r;
}

/* Y = sum_k a_k X_k (same size, X_k may be NULL = identity) */
static int lincomb(mrt_ctx *c, mrt_lm *Y, mrt_int n, int cx, int cnt, const double *a, const mrt_lm *const *X)
{
    int k;
    mrt_int i;
    if (mrt__lm_alloc(c, Y, n, n, cx)) {
        return MRT_ERR;
    }
    for (k = 0; k < cnt; k++) {
        if (!X[k]) {
            for (i = 0; i < n; i++) {
                Y->a[(cx ? 2 : 1) * (i + i * n)] += a[k];
            }
            continue;
        }
        for (i = 0; i < n * n * (cx ? 2 : 1); i++) {
            Y->a[i] += a[k] * X[k]->a[i];
        }
    }
    return 0;
}

/* ell(A, m): extra squarings needed for the backward error bound */
static int ell(mrt_ctx *c, const mrt_lm *A, int m, int *out)
{
    static const double fact[] = { 1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0,
                                   3628800.0, 39916800.0, 479001600.0, 6227020800.0 };
    mrt_lm B, P, Q;
    mrt_int i, n = A->n;
    int k, p = 2 * m + 1;
    double nA = norm1(A), cm, alpha, num;
    *out = 0;
    if (nA == 0.0) {
        return 0;
    }
    /* |c_{2m+1}| = (m!)^2 / ((2m)! (2m+1)!) */
    {
        double f2m = 1.0, f2m1;
        for (k = 2; k <= 2 * m; k++) {
            f2m *= (double)k;
        }
        f2m1 = f2m * (double)(2 * m + 1);
        cm = fact[m] * fact[m] / (f2m * f2m1);
    }
    if (mrt__lm_alloc(c, &B, n, n, 0)) {
        return MRT_ERR;
    }
    for (i = 0; i < n * n; i++) {
        B.a[i] = A->cx ? mrt_fd_hypot(A->a[2 * i], A->a[2 * i + 1]) : fabs(A->a[i]);
    }
    if (mrt__lm_copy(c, &B, 0, &P)) {
        mrt__lm_free(&B);
        return MRT_ERR;
    }
    for (k = 1; k < p; k++) {
        if (mrt__lm_mul(c, &P, &B, &Q)) {
            mrt__lm_free(&B);
            mrt__lm_free(&P);
            return MRT_ERR;
        }
        mrt__lm_free(&P);
        P = Q;
    }
    num = norm1(&P);
    mrt__lm_free(&B);
    mrt__lm_free(&P);
    alpha = cm * num / nA;
    if (alpha > 0.0) {
        double v = ceil(mrt__log2(alpha / ldexp(1.0, -53)) / (2.0 * m));
        *out = v > 0 ? (int)v : 0;
    }
    return 0;
}

/* exp of the 2x2 upper triangular [l1 t; 0 l2]: superdiagonal entry */
static mrt_z exp_super(mrt_z l1, mrt_z l2, mrt_z t)
{
    mrt_z avg = zscale(zadd(l1, l2), 0.5), half = zscale(zsub(l2, l1), 0.5), sinch;
    if (half.re == 0.0 && half.im == 0.0) {
        sinch = mrt_z_make(1.0, 0.0);
    } else {
        sinch = mrt_z_div(mrt_z_sinh(half), half);
    }
    return mrt_z_mul(t, mrt_z_mul(mrt_z_exp(avg), sinch));
}

static int is_upper_tri(const mrt_lm *A)
{
    mrt_int i, j;
    for (j = 0; j < A->n; j++) {
        for (i = j + 1; i < A->n; i++) {
            mrt_z v = zget(A, i, j);
            if (v.re != 0.0 || v.im != 0.0) {
                return 0;
            }
        }
    }
    return 1;
}

int mrt_bi_expm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    static const double theta[] = { 1.495585217958292e-2, 2.539398330063230e-1, 9.504178996162932e-1,
                                    2.097847961257068e0, 4.25 };
    mrt_lm A, A2, A4, A6, U, V, W, X, Y, P, Q, T0;
    const mrt_lm *ops[8];
    double cf[8], d4, d6, d8, d10, eta1, eta2, eta3, eta4, eta5;
    mrt_int n, i, k;
    int cx, s = 0, m = 13, l = 0, tri, rc = MRT_ERR;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "expm", 0, &A)) {
        return MRT_ERR;
    }
    if (mrt__lin_square(c, &A)) {
        mrt__lm_free(&A);
        return MRT_ERR;
    }
    n = A.n;
    cx = A.cx;
    if (n == 0) {
        return put(c, out, 0, &A);
    }
    if (mrt__lm_nonfinite(&A)) {
        for (i = 0; i < n * n * (cx ? 2 : 1); i++) {
            A.a[i] = (cx && (i & 1)) ? 0.0 : NAN;
        }
        return put(c, out, 0, &A);
    }
    A2.a = A4.a = A6.a = U.a = V.a = W.a = X.a = Y.a = P.a = Q.a = T0.a = NULL;
    tri = is_upper_tri(&A);
    if (mrt__lm_copy(c, &A, cx, &T0) || mrt__lm_mul(c, &A, &A, &A2) || mrt__lm_mul(c, &A2, &A2, &A4) ||
        mrt__lm_mul(c, &A2, &A4, &A6)) {
        goto done;
    }
    d4 = mrt_fd_pow(norm1(&A4), 0.25);
    d6 = mrt_fd_pow(norm1(&A6), 1.0 / 6.0);
    eta1 = d4 > d6 ? d4 : d6;
    if (eta1 <= theta[0] && ell(c, &A, 3, &l) == 0 && l == 0) {
        m = 3;
    } else {
        eta2 = eta1;
        if (eta2 <= theta[1] && ell(c, &A, 5, &l) == 0 && l == 0) {
            m = 5;
        } else {
            if (mrt__lm_mul(c, &A4, &A4, &P)) {
                goto done;
            }
            d8 = mrt_fd_pow(norm1(&P), 0.125);
            mrt__lm_free(&P);
            eta3 = d6 > d8 ? d6 : d8;
            if (eta3 <= theta[2] && ell(c, &A, 7, &l) == 0 && l == 0) {
                m = 7;
            } else if (eta3 <= theta[3] && ell(c, &A, 9, &l) == 0 && l == 0) {
                m = 9;
            } else {
                if (mrt__lm_mul(c, &A4, &A6, &P)) {
                    goto done;
                }
                d10 = mrt_fd_pow(norm1(&P), 0.1);
                mrt__lm_free(&P);
                eta4 = d8 > d10 ? d8 : d10;
                eta5 = eta3 < eta4 ? eta3 : eta4;
                s = eta5 > theta[4] ? (int)ceil(mrt__log2(eta5 / theta[4])) : 0;
                if (s < 0) {
                    s = 0;
                }
                {
                    mrt_lm As;
                    double f = ldexp(1.0, -s);
                    if (mrt__lm_copy(c, &A, cx, &As)) {
                        goto done;
                    }
                    for (i = 0; i < n * n * (cx ? 2 : 1); i++) {
                        As.a[i] *= f;
                    }
                    if (ell(c, &As, 13, &l)) {
                        mrt__lm_free(&As);
                        goto done;
                    }
                    mrt__lm_free(&As);
                    s += l;
                }
                if (s > 0) {
                    double f1 = ldexp(1.0, -s), f2 = ldexp(1.0, -2 * s), f4 = ldexp(1.0, -4 * s),
                           f6 = ldexp(1.0, -6 * s);
                    for (i = 0; i < n * n * (cx ? 2 : 1); i++) {
                        A.a[i] *= f1;
                        A2.a[i] *= f2;
                        A4.a[i] *= f4;
                        A6.a[i] *= f6;
                    }
                }
            }
        }
    }
    /* U = A*(odd part), V = even part */
    if (m == 13) {
        const double *b = PADE13;
        ops[0] = &A6;
        ops[1] = &A4;
        ops[2] = &A2;
        cf[0] = b[13];
        cf[1] = b[11];
        cf[2] = b[9];
        if (lincomb(c, &P, n, cx, 3, cf, ops) || mrt__lm_mul(c, &A6, &P, &Q)) {
            goto done;
        }
        mrt__lm_free(&P);
        ops[0] = &Q;
        ops[1] = &A6;
        ops[2] = &A4;
        ops[3] = &A2;
        ops[4] = NULL;
        cf[0] = 1.0;
        cf[1] = b[7];
        cf[2] = b[5];
        cf[3] = b[3];
        cf[4] = b[1];
        if (lincomb(c, &P, n, cx, 5, cf, ops) || mrt__lm_mul(c, &A, &P, &U)) {
            goto done;
        }
        mrt__lm_free(&P);
        mrt__lm_free(&Q);
        ops[0] = &A6;
        ops[1] = &A4;
        ops[2] = &A2;
        cf[0] = b[12];
        cf[1] = b[10];
        cf[2] = b[8];
        if (lincomb(c, &P, n, cx, 3, cf, ops) || mrt__lm_mul(c, &A6, &P, &Q)) {
            goto done;
        }
        mrt__lm_free(&P);
        ops[0] = &Q;
        ops[1] = &A6;
        ops[2] = &A4;
        ops[3] = &A2;
        ops[4] = NULL;
        cf[0] = 1.0;
        cf[1] = b[6];
        cf[2] = b[4];
        cf[3] = b[2];
        cf[4] = b[0];
        if (lincomb(c, &V, n, cx, 5, cf, ops)) {
            goto done;
        }
        mrt__lm_free(&Q);
    } else {
        const double *b = m == 3 ? PADE3 : m == 5 ? PADE5 : m == 7 ? PADE7 : PADE9;
        mrt_lm A8;
        const mrt_lm *pw[5];
        int j, cnt = 0;
        A8.a = NULL;
        if (m == 9 && mrt__lm_mul(c, &A4, &A4, &A8)) {
            goto done;
        }
        pw[0] = NULL;
        pw[1] = &A2;
        pw[2] = &A4;
        pw[3] = &A6;
        pw[4] = &A8;
        for (j = m; j >= 1; j -= 2) {
            ops[cnt] = pw[(j - 1) / 2];
            cf[cnt] = b[j];
            cnt++;
        }
        if (lincomb(c, &P, n, cx, cnt, cf, ops) || mrt__lm_mul(c, &A, &P, &U)) {
            mrt__lm_free(&A8);
            goto done;
        }
        mrt__lm_free(&P);
        cnt = 0;
        for (j = m - 1; j >= 0; j -= 2) {
            ops[cnt] = pw[j / 2];
            cf[cnt] = b[j];
            cnt++;
        }
        if (lincomb(c, &V, n, cx, cnt, cf, ops)) {
            mrt__lm_free(&A8);
            goto done;
        }
        mrt__lm_free(&A8);
    }
    /* (-U + V) X = (U + V) */
    ops[0] = &U;
    ops[1] = &V;
    cf[0] = -1.0;
    cf[1] = 1.0;
    if (lincomb(c, &P, n, cx, 2, cf, ops)) {
        goto done;
    }
    cf[0] = 1.0;
    if (lincomb(c, &Q, n, cx, 2, cf, ops)) {
        goto done;
    }
    if (mrt__lm_solve(c, &P, &Q, &X)) {
        goto done;
    }
    /* squaring (triangular: exact diagonal and superdiagonal each time) */
    for (k = s; k >= 0; k--) {
        if (k < s) {
            if (mrt__lm_mul(c, &X, &X, &Y)) {
                goto done;
            }
            mrt__lm_free(&X);
            X = Y;
            Y.a = NULL;
        }
        if (tri) {
            double f = ldexp(1.0, -(int)k);
            for (i = 0; i < n; i++) {
                zset(&X, i, i, mrt_z_exp(zscale(zget(&T0, i, i), f)));
            }
            for (i = 0; i + 1 < n; i++) {
                zset(&X, i, i + 1,
                     exp_super(zscale(zget(&T0, i, i), f), zscale(zget(&T0, i + 1, i + 1), f),
                               zscale(zget(&T0, i, i + 1), f)));
            }
        }
    }
    rc = 0;
done:
    mrt__lm_free(&A);
    mrt__lm_free(&A2);
    mrt__lm_free(&A4);
    mrt__lm_free(&A6);
    mrt__lm_free(&U);
    mrt__lm_free(&V);
    mrt__lm_free(&W);
    mrt__lm_free(&P);
    mrt__lm_free(&Q);
    mrt__lm_free(&Y);
    mrt__lm_free(&T0);
    if (rc) {
        mrt__lm_free(&X);
        return MRT_ERR;
    }
    return put(c, out, 0, &X);
}

/* ---- poly ---------------------------------------------------------------------- */
static int zcmp_sort(const void *a, const void *b)
{
    return mrt__zcmp(*(const mrt_z *)a, *(const mrt_z *)b, 1, 0);
}

int mrt_bi_poly(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_lm A, w, V, W, C;
    mrt_int n, i, j, k, np = 0, nn = 0;
    mrt_z *e = NULL, *pos = NULL, *neg = NULL, *cf = NULL;
    int herm, isreal = 1;
    MRT_ARGS(1, 1, 1);
    if (mrt__lin_arg(c, in[0], "poly", 0, &A)) {
        return MRT_ERR;
    }
    if (A.m == A.n) {
        if (eig_check(c, &A) || eig_std(c, &A, 0, 0, 0, &herm, &w, &V, &W)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        mrt__lm_free(&V);
        mrt__lm_free(&W);
    } else if (A.m == 1 || A.n == 1) {
        mrt_int cnt = A.m * A.n, q = 0;
        if (mrt__lm_alloc(c, &w, cnt, 1, A.cx)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        for (i = 0; i < cnt; i++) {
            mrt_z v = A.cx ? mrt_z_make(A.a[2 * i], A.a[2 * i + 1]) : mrt_z_make(A.a[i], 0.0);
            if (v.re - v.re != 0.0 || v.im - v.im != 0.0) {
                if (v.re == v.re && v.im == v.im) {
                    continue;   /* strip infinities */
                }
            }
            zset(&w, q, 0, v);
            q++;
        }
        w.m = q;
    } else {
        mrt__lm_free(&A);
        return mrt_error(c, "MATLAB:poly:InputSizeMismatch", "Argument must be a vector or a square matrix.");
    }
    mrt__lm_free(&A);
    n = w.m;
    e = (mrt_z *)xcalloc(c, (size_t)n + 1, sizeof(mrt_z));
    pos = (mrt_z *)xcalloc(c, (size_t)n + 1, sizeof(mrt_z));
    neg = (mrt_z *)xcalloc(c, (size_t)n + 1, sizeof(mrt_z));
    cf = (mrt_z *)xcalloc(c, (size_t)n + 2, sizeof(mrt_z));
    if (!e || !pos || !neg || !cf) {
        goto fail;
    }
    for (i = 0; i < n; i++) {
        e[i] = w.cx ? mrt_z_make(w.a[2 * i], w.a[2 * i + 1]) : mrt_z_make(w.a[i], 0.0);
    }
    mrt__lm_free(&w);
    cf[0] = mrt_z_make(1.0, 0.0);
    for (j = 0; j < n; j++) {
        for (k = j + 1; k >= 1; k--) {
            mrt_z t = e[j].im == 0.0 && cf[k - 1].im == 0.0
                          ? mrt_z_make(e[j].re * cf[k - 1].re, 0.0)
                          : mrt_z_mul(e[j], cf[k - 1]);
            cf[k] = zsub(cf[k], t);
        }
    }
    /* real when the roots come in conjugate pairs */
    for (i = 0; i < n; i++) {
        if (e[i].im > 0) {
            pos[np++] = e[i];
        } else if (e[i].im < 0) {
            neg[nn++] = zconj(e[i]);
        }
    }
    if (np != nn) {
        isreal = 0;
    } else {
        qsort(pos, (size_t)np, sizeof(mrt_z), zcmp_sort);
        qsort(neg, (size_t)nn, sizeof(mrt_z), zcmp_sort);
        for (i = 0; i < np; i++) {
            if (pos[i].re != neg[i].re || pos[i].im != neg[i].im) {
                isreal = 0;
            }
        }
    }
    if (mrt__lm_alloc(c, &C, 1, n + 1, !isreal)) {
        goto fail;
    }
    for (i = 0; i <= n; i++) {
        zset(&C, 0, i, cf[i]);
    }
    free(e);
    free(pos);
    free(neg);
    free(cf);
    return put(c, out, 0, &C);
fail:
    mrt__lm_free(&w);
    free(e);
    free(pos);
    free(neg);
    free(cf);
    return MRT_ERR;
}

/* ---- mpower --------------------------------------------------------------------- */
/* V*diag(f)*inv(V) as (V*diag(f))/V */
static int eig_func(mrt_ctx *c, const mrt_lm *V, const mrt_lm *f, mrt_lm *X)
{
    mrt_lm VF;
    mrt_int i, j, n = V->n;
    int rc;
    if (mrt__lm_alloc(c, &VF, n, n, V->cx || f->cx)) {
        return MRT_ERR;
    }
    for (j = 0; j < n; j++) {
        mrt_z fj = f->cx ? mrt_z_make(f->a[2 * j], f->a[2 * j + 1]) : mrt_z_make(f->a[j], 0.0);
        for (i = 0; i < n; i++) {
            mrt_z v = zget(V, i, j);
            zset(&VF, i, j, (fj.im == 0.0 && v.im == 0.0) ? mrt_z_make(v.re * fj.re, 0.0) : mrt_z_mul(v, fj));
        }
    }
    rc = mrt__lm_rdivide(c, &VF, V, X);
    mrt__lm_free(&VF);
    return rc;
}

/* elementwise power through the power builtin (MATLAB's scalar rules) */
static int pow_vec(mrt_ctx *c, const mrt_lm *w, const mrt_val *p, int base_is_scalar, const mrt_val *a, mrt_lm *f)
{
    mrt_val *wv, *args[2], *r = NULL;
    int rc;
    wv = mrt__lm_val(c, w, 0);
    if (!wv) {
        return MRT_ERR;
    }
    if (base_is_scalar) {
        args[0] = (mrt_val *)a;
        args[1] = wv;
    } else {
        args[0] = wv;
        args[1] = (mrt_val *)p;
    }
    rc = mrt_call(c, "power", 1, &r, 2, args);
    mrt_free(wv);
    if (rc) {
        return MRT_ERR;
    }
    rc = mrt__lm_from(c, r, r->cplx, f);
    mrt_free(r);
    return rc;
}

int mrt_bi_mpower(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a = in[0], *p = in[1];
    mrt_lm A, w, V, W, F, X, Z, Y;
    int herm, rc;
    MRT_ARGS(2, 2, 1);
    if (!(a->cls == MRT_DOUBLE || a->cls == MRT_LOGICAL || a->cls == MRT_CHAR) ||
        !(p->cls == MRT_DOUBLE || p->cls == MRT_LOGICAL || p->cls == MRT_CHAR)) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined operator '^' for input arguments of type '%s'.",
                         mrt_class_name((a->cls == MRT_DOUBLE || a->cls == MRT_LOGICAL || a->cls == MRT_CHAR) ? p : a));
    }
    if (mrt_is_scalar(a) && mrt_is_scalar(p)) {
        return mrt_bi_power(c, nout, out, nin, in);
    }
    if (mrt_is_scalar(p) && a->nd == 2 && a->dim[0] == a->dim[1]) {
        double pr = mrt__getd(p, 0), pi = p->cls == MRT_DOUBLE && p->cplx ? mrt__geti(p, 0) : 0.0;
        if (mrt__lm_from(c, a, a->cls == MRT_DOUBLE && a->cplx, &A)) {
            return MRT_ERR;
        }
        if (pi == 0.0 && pr == floor(pr) && fabs(pr) < 9.007199254740992e15) {
            double e = fabs(pr);
            if (pr == 0.0) {
                mrt__lm_free(&A);
                if (mrt__lm_eye(c, &X, a->dim[0], 0)) {
                    return MRT_ERR;
                }
                return put(c, out, 0, &X);
            }
            if (pr < 0.0) {
                rc = mrt__lm_inv(c, &A, &Z);
                mrt__lm_free(&A);
                if (rc) {
                    return MRT_ERR;
                }
            } else {
                Z = A;
            }
            X.a = NULL;
            for (;;) {
                double half = floor(e / 2.0);
                if (e - 2.0 * half == 1.0) {
                    if (X.a) {
                        if (mrt__lm_mul(c, &X, &Z, &Y)) {
                            mrt__lm_free(&X);
                            mrt__lm_free(&Z);
                            return MRT_ERR;
                        }
                        mrt__lm_free(&X);
                        X = Y;
                    } else if (mrt__lm_copy(c, &Z, Z.cx, &X)) {
                        mrt__lm_free(&Z);
                        return MRT_ERR;
                    }
                }
                e = half;
                if (e == 0.0) {
                    break;
                }
                if (mrt__lm_mul(c, &Z, &Z, &Y)) {
                    mrt__lm_free(&X);
                    mrt__lm_free(&Z);
                    return MRT_ERR;
                }
                mrt__lm_free(&Z);
                Z = Y;
            }
            mrt__lm_free(&Z);
            return put(c, out, 0, &X);
        }
        /* non-integer: V*D.^p/V */
        if (eig_check(c, &A) || eig_std(c, &A, 1, 0, 0, &herm, &w, &V, &W)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        mrt__lm_free(&A);
        mrt__lm_free(&W);
        rc = pow_vec(c, &w, p, 0, a, &F);
        mrt__lm_free(&w);
        if (rc == 0) {
            rc = eig_func(c, &V, &F, &X);
            mrt__lm_free(&F);
        }
        mrt__lm_free(&V);
        if (rc) {
            return MRT_ERR;
        }
        return put(c, out, 0, &X);
    }
    if (mrt_is_scalar(a) && p->nd == 2 && p->dim[0] == p->dim[1]) {
        /* scalar^matrix: V*diag(a.^d)/V */
        if (mrt__lm_from(c, p, p->cls == MRT_DOUBLE && p->cplx, &A)) {
            return MRT_ERR;
        }
        if (eig_check(c, &A) || eig_std(c, &A, 1, 0, 0, &herm, &w, &V, &W)) {
            mrt__lm_free(&A);
            return MRT_ERR;
        }
        mrt__lm_free(&A);
        mrt__lm_free(&W);
        rc = pow_vec(c, &w, p, 1, a, &F);
        mrt__lm_free(&w);
        if (rc == 0) {
            rc = eig_func(c, &V, &F, &X);
            mrt__lm_free(&F);
        }
        mrt__lm_free(&V);
        if (rc) {
            return MRT_ERR;
        }
        return put(c, out, 0, &X);
    }
    if (a->nd > 2 || p->nd > 2) {
        return mrt_error(c, "MATLAB:mpower:inputsMustBe2D", "Arguments must be 2-D. Use POWER (.^) for elementwise power.");
    }
    return mrt_error(c, "MATLAB:mpower:notScalarAndSquareMatrix",
                     "Incorrect dimensions for raising a matrix to a power. Check that the matrix is square and the power is a scalar. To perform elementwise matrix powers, use '.^'.");
}
