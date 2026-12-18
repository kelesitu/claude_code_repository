/*
 * ctrl_analysis.c - model analysis for Faz0b (see ctrl/ctrl_analysis.h).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

#define ALLOC_D(p, n) do { (p) = ctrl_arena_doubles(ar, (n)); if (!(p)) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; } } while (0)
#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

/* ======================================================================
 * small helpers
 * ==================================================================== */

static double nan_val(void)
{
    volatile double z = 0.0;   /* MSVC rejects a constant 0.0/0.0 */
    return z / z;
}

static void eye(ctrl_int n, double *X)
{
    ctrl_int i;
    ctrl__mzero(n, n, X, n);
    for (i = 0; i < n; ++i) X[i + i * n] = 1.0;
}

static void transpose(ctrl_int m, ctrl_int n, const double *X, double *Y)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j)
        for (i = 0; i < m; ++i) Y[j + i * n] = X[i + j * m];
}

static void symmetrize(ctrl_int n, double *X)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j)
        for (i = j + 1; i < n; ++i) {
            double v = 0.5 * (X[i + j * n] + X[j + i * n]);
            X[i + j * n] = v;
            X[j + i * n] = v;
        }
}

static double norm1(ctrl_int n, const double *A)
{
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i < n; ++i) s += fabs(A[i + j * n]);
        if (s > best) best = s;
    }
    return best;
}

/* explicit form of a descriptor model (ctrl_ss_explicit: E\A for an
 * invertible E, elimination of the nondynamic part for a singular E);
 * explicit models are shared. */
static int make_explicit(ctrl_ss *x, const ctrl_ss *s, ctrl_arena *ar)
{
    return ctrl_ss_explicit(x, s, ar);
}

/* real Schur form A = U T U' (dgees, no ordering). T, U n-by-n (T holds A
 * on entry); wr, wi eigenvalues. */
static int schur(ctrl_int n, double *T, double *U, double *wr, double *wi, ctrl_arena *ar)
{
    ctrl_lint ln = n, lwork = 8 * n + 64, sdim = 0, info = 0;
    double *work;
    ctrl_lint *bwork;
    size_t mark = ctrl_arena_mark(ar);
    if (n == 0) return CTRL_OK;
    work = ctrl_arena_doubles(ar, lwork);
    bwork = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    if (!work || !bwork) FAIL(CTRL_E_NOMEM);
    CTRL_F77(dgees)("V", "N", NULL, &ln, T, &ln, &sdim, wr, wi, U, &ln, work, &lwork,
                    bwork, &info CTRL_SL2);
    ctrl_arena_release(ar, mark);
    return info == 0 ? CTRL_OK : CTRL_E_LAPACK;
}

/* ======================================================================
 * poles, stability, dc gain
 * ==================================================================== */

int ctrl_ss_pole(ctrl_cplx *p, ctrl_int *np, const ctrl_ss *s, ctrl_arena *ar)
{
    *np = 0;
    if (s->nx == 0) return CTRL_OK;
    if (s->E) return ctrl__eig_pencil_finite(s->A, s->E, s->nx, p, np, ar);
    CTRL_TRY(ctrl__eig(s->A, s->nx, p, ar));
    *np = s->nx;
    return CTRL_OK;
}

int ctrl_ss_isstable(int *stable, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_cplx *p;
    ctrl_int np, i;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *stable = 1;
    if (s->nx == 0) return CTRL_OK;
    p = ctrl_arena_cplx(ar, s->nx);
    if (!p) return CTRL_E_NOMEM;
    st = ctrl_ss_pole(p, &np, s, ar);
    if (st) FAIL(st);
    for (i = 0; i < np; ++i) {
        if (s->Ts == 0.0) {
            if (!(p[i].re < 0.0)) *stable = 0;
        } else if (!(hypot(p[i].re, p[i].im) < 1.0)) {
            *stable = 0;
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* s0 E - A singular: limit of each entry k prod(s - z) / prod(s - p) at
 * s0, with roots within a relative 1e-8 of s0 counted as roots at s0 */
static int dc_limit(double *G, const ctrl_ss *s, double s0, ctrl_arena *ar)
{
    ctrl_zpk h;
    ctrl_int e, i;
    size_t mark = ctrl_arena_mark(ar);
    int st = ctrl_ss_to_zpk(&h, s, ar);
    if (st) FAIL(st);
    for (e = 0; e < s->ny * s->nu; ++e) {
        double vr = h.k[e], vi = 0.0, tol = 1e-8 * (1.0 + fabs(s0));
        ctrl_int nzr = 0, npr = 0;
        for (i = 0; i < h.nz[e]; ++i) {
            ctrl_cplx r = h.z[h.zoff[e] + i];
            double dr = s0 - r.re, di = -r.im, t;
            if (hypot(dr, di) <= tol) { ++nzr; continue; }
            t = vr * dr - vi * di; vi = vr * di + vi * dr; vr = t;
        }
        for (i = 0; i < h.np[e]; ++i) {
            ctrl_cplx r = h.p[h.poff[e] + i];
            double dr = s0 - r.re, di = -r.im, d2 = dr * dr + di * di, t;
            if (sqrt(d2) <= tol) { ++npr; continue; }
            t = (vr * dr + vi * di) / d2; vi = (vi * dr - vr * di) / d2; vr = t;
        }
        if (npr > nzr) G[e] = vr > 0.0 ? HUGE_VAL : (vr < 0.0 ? -HUGE_VAL : nan_val());
        else if (npr < nzr) G[e] = 0.0;
        else G[e] = vr;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_dcgain(double *G, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int n = s->nx, ny = s->ny, nu = s->nu, i, j;
    double s0 = (s->Ts == 0.0) ? 0.0 : 1.0;
    double *M, *X;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    for (i = 0; i < ny * nu; ++i) G[i] = s->D[i];
    if (n == 0 || ny == 0 || nu == 0) return CTRL_OK;
    ALLOC_D(M, n * n);
    ALLOC_D(X, n * nu);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double e = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
            M[i + j * n] = s0 * e - s->A[i + j * n];
        }
    ctrl__mcopy(n, nu, s->B, n, X, n);
    st = ctrl__solve(n, nu, M, n, X, n, ar);
    if (st == CTRL_OK) {
        ctrl__gemm("N", "N", ny, nu, n, 1.0, s->C, ny, X, n, 1.0, G, ny);
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    ctrl_arena_release(ar, mark);
    if (st != CTRL_E_SINGULAR) return st;
    return dc_limit(G, s, s0, ar);
}

/* ======================================================================
 * controllability / observability matrices
 * ==================================================================== */

int ctrl_ss_ctrb(double *Co, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n = s->nx, m = s->nu, k;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0 || m == 0) return CTRL_OK;
    st = make_explicit(&x, s, ar);
    if (st) FAIL(st);
    if (x.nx != n) FAIL(CTRL_E_DIM);          /* singular E: reduce first */
    ctrl__mcopy(n, m, x.B, n, Co, n);
    for (k = 1; k < n; ++k)
        ctrl__gemm("N", "N", n, m, n, 1.0, x.A, n, Co + (k - 1) * n * m, n, 0.0,
                   Co + k * n * m, n);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_obsv(double *Ob, const ctrl_ss *s, ctrl_arena *ar)
{
    /* Ob (n*p-by-n): block row k = C A^k */
    ctrl_ss x;
    ctrl_int n = s->nx, p = s->ny, k, i, j, rows = s->nx * s->ny;
    double *blk, *nxt;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0 || p == 0) return CTRL_OK;
    st = make_explicit(&x, s, ar);
    if (st) FAIL(st);
    if (x.nx != n) FAIL(CTRL_E_DIM);          /* singular E: reduce first */
    ALLOC_D(blk, p * n);
    ALLOC_D(nxt, p * n);
    ctrl__mcopy(p, n, x.C, p, blk, p);
    for (k = 0; k < n; ++k) {
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) Ob[k * p + i + j * rows] = blk[i + j * p];
        if (k + 1 < n) {
            ctrl__gemm("N", "N", p, n, n, 1.0, blk, p, x.A, n, 0.0, nxt, p);
            memcpy(blk, nxt, (size_t)(p * n) * sizeof(double));
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * singular values of the frequency response
 * ==================================================================== */

int ctrl_ss_sigma(double *sv, const ctrl_ss *s, ctrl_int nw, const double *w, int type,
                  ctrl_arena *ar)
{
    ctrl_int ny = s->ny, nu = s->nu, ns = ny < nu ? ny : nu, k, i;
    ctrl_lint lm = ny, ln = nu, lwork, info = 0, one = 1;
    ctrl_cplx *H, *W, *I, *work, dummy;
    double *rwork;
    ctrl__frk fk;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (type < 0 || type > 3) return CTRL_E_ARG;
    if (type > 0 && ny != nu) return CTRL_E_DIM;
    if (ns == 0) return CTRL_OK;
    lwork = 4 * (ny + nu) + 64;
    H = ctrl_arena_cplx(ar, ny * nu);
    W = ctrl_arena_cplx(ar, ny * nu);
    I = ctrl_arena_cplx(ar, ny * nu);
    work = ctrl_arena_cplx(ar, lwork);
    rwork = ctrl_arena_doubles(ar, 5 * ns + 8);
    if (!H || !W || !I || !work || !rwork) FAIL(CTRL_E_NOMEM);
    st = ctrl__frk_init(&fk, s, ar);
    if (st) FAIL(st);
    dummy.re = dummy.im = 0.0;
    for (k = 0; k < nw; ++k) {
        ctrl_cplx z;
        int bad = 0;
        if (s->Ts == 0.0) {
            z.re = 0.0; z.im = w[k];
        } else {
            double ts = s->Ts > 0.0 ? s->Ts : 1.0;
            z.re = cos(w[k] * ts); z.im = sin(w[k] * ts);
        }
        st = ctrl__frk_eval(H, &fk, z);
        if (st == CTRL_E_SINGULAR) bad = 1;
        else if (st) FAIL(st);
        if (!bad && (type == 1 || type == 3)) {
            /* H <- inv(H) */
            for (i = 0; i < ny * nu; ++i) { W[i] = H[i]; I[i].re = I[i].im = 0.0; }
            for (i = 0; i < ny; ++i) I[i + i * ny].re = 1.0;
            st = ctrl__zsolve(ny, ny, W, ny, I, ny, ar);
            if (st == CTRL_E_SINGULAR) bad = 1;
            else if (st) FAIL(st);
            else for (i = 0; i < ny * nu; ++i) H[i] = I[i];
        }
        if (bad) {
            for (i = 0; i < ns; ++i) sv[i + k * ns] = HUGE_VAL;
            continue;
        }
        if (type >= 2)
            for (i = 0; i < ny; ++i) H[i + i * ny].re += 1.0;
        CTRL_F77(zgesvd)("N", "N", &lm, &ln, H, &lm, sv + k * ns, &dummy, &one, &dummy, &one,
                         work, &lwork, rwork, &info CTRL_SL2);
        if (info != 0) FAIL(CTRL_E_LAPACK);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * Lyapunov equations
 * ==================================================================== */

/* solve the small Stein equation Tii Y Tjj' - Y = R (bi, bj <= 2) */
static int stein_small(ctrl_int bi, ctrl_int bj, const double *Tii, ctrl_int ldi,
                       const double *Tjj, ctrl_int ldj, double *Y /* bi-by-bj, in: R */)
{
    /* vec(Tii Y Tjj') = kron(Tjj, Tii) vec(Y) */
    double K[16], r[4];
    ctrl_int q = bi * bj, a, b, c, d, i, j, k, piv;
    for (b = 0; b < bj; ++b)
        for (a = 0; a < bi; ++a)
            for (d = 0; d < bj; ++d)
                for (c = 0; c < bi; ++c)
                    K[(a + b * bi) + (c + d * bi) * q] = Tjj[b + d * ldj] * Tii[a + c * ldi]
                        - ((a == c && b == d) ? 1.0 : 0.0);
    for (i = 0; i < q; ++i) r[i] = Y[(i % bi) + (i / bi) * bi];
    /* Gaussian elimination with partial pivoting */
    for (k = 0; k < q; ++k) {
        double best = fabs(K[k + k * q]);
        piv = k;
        for (i = k + 1; i < q; ++i)
            if (fabs(K[i + k * q]) > best) { best = fabs(K[i + k * q]); piv = i; }
        if (best == 0.0) return CTRL_E_SINGULAR;
        if (piv != k) {
            for (j = 0; j < q; ++j) { double t = K[k + j * q]; K[k + j * q] = K[piv + j * q]; K[piv + j * q] = t; }
            { double t = r[k]; r[k] = r[piv]; r[piv] = t; }
        }
        for (i = k + 1; i < q; ++i) {
            double f = K[i + k * q] / K[k + k * q];
            for (j = k; j < q; ++j) K[i + j * q] -= f * K[k + j * q];
            r[i] -= f * r[k];
        }
    }
    for (k = q - 1; k >= 0; --k) {
        double v = r[k];
        for (j = k + 1; j < q; ++j) v -= K[k + j * q] * r[j];
        r[k] = v / K[k + k * q];
    }
    for (i = 0; i < q; ++i) Y[(i % bi) + (i / bi) * bi] = r[i];
    return CTRL_OK;
}

/* T Y T' - Y = R with T n-by-n quasi-upper-triangular (real Schur form);
 * Y overwrites R. Block back-substitution, O(n^3). */
static int stein_schur(ctrl_int n, const double *T, double *Y, ctrl_arena *ar)
{
    ctrl_int *bs, *bz, nb = 0, i, jb, ib, kb, r, c, l;
    double *P, *V, *tmp;
    double blk[4];
    size_t mark = ctrl_arena_mark(ar);
    bs = ctrl_arena_ints(ar, n);
    bz = ctrl_arena_ints(ar, n);
    if (!bs || !bz) FAIL(CTRL_E_NOMEM);
    ALLOC_D(P, n * 2);      /* P(:, block j) = sum_{l>j} Y(:, l) T(j, l)' */
    ALLOC_D(V, n * 2);      /* V(k, :) = Y(k, j) T(j, j)' + P(k, j) for k > i */
    ALLOC_D(tmp, 4);
    for (i = 0; i < n; ) {
        bs[nb] = i;
        bz[nb] = (i + 1 < n && T[(i + 1) + i * n] != 0.0) ? 2 : 1;
        i += bz[nb];
        ++nb;
    }
    for (jb = nb - 1; jb >= 0; --jb) {
        ctrl_int j0 = bs[jb], bj = bz[jb];
        /* P(:, j) from the finished columns l > j */
        for (c = 0; c < bj; ++c)
            for (r = 0; r < n; ++r) {
                double v = 0.0;
                for (l = j0 + bj; l < n; ++l) v += Y[r + l * n] * T[(j0 + c) + l * n];
                P[r + c * n] = v;
            }
        for (ib = nb - 1; ib >= 0; --ib) {
            ctrl_int i0 = bs[ib], bi = bz[ib];
            int st;
            /* rhs = R_ij - T_ii P_ij - sum_{k>i} T_ik V_k */
            for (c = 0; c < bj; ++c)
                for (r = 0; r < bi; ++r) {
                    double v = Y[(i0 + r) + (j0 + c) * n];
                    ctrl_int q;
                    for (q = 0; q < bi; ++q) v -= T[(i0 + r) + (i0 + q) * n] * P[(i0 + q) + c * n];
                    for (kb = i0 + bi; kb < n; ++kb) v -= T[(i0 + r) + kb * n] * V[kb + c * n];
                    blk[r + c * bi] = v;
                }
            st = stein_small(bi, bj, T + i0 + i0 * n, n, T + j0 + j0 * n, n, blk);
            if (st) FAIL(st);
            for (c = 0; c < bj; ++c)
                for (r = 0; r < bi; ++r) Y[(i0 + r) + (j0 + c) * n] = blk[r + c * bi];
            /* V(rows of block i) = Y_ij T_jj' + P_ij */
            for (c = 0; c < bj; ++c)
                for (r = 0; r < bi; ++r) {
                    double v = P[(i0 + r) + c * n];
                    ctrl_int q;
                    for (q = 0; q < bj; ++q) v += Y[(i0 + r) + (j0 + q) * n] * T[(j0 + c) + (j0 + q) * n];
                    V[(i0 + r) + c * n] = v;
                }
        }
    }
    (void)tmp;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_lyap(double *X, ctrl_int n, const double *A, const double *Q, int discrete,
              ctrl_arena *ar)
{
    double *T, *U, *wr, *wi, *W;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0) return CTRL_OK;
    ALLOC_D(T, n * n);
    ALLOC_D(U, n * n);
    ALLOC_D(wr, n);
    ALLOC_D(wi, n);
    ALLOC_D(W, n * n);
    memcpy(T, A, (size_t)(n * n) * sizeof(double));
    st = schur(n, T, U, wr, wi, ar);
    if (st) FAIL(st);
    /* X <- -U' Q U */
    ctrl__gemm("T", "N", n, n, n, 1.0, U, n, Q, n, 0.0, W, n);
    ctrl__gemm("N", "N", n, n, n, -1.0, W, n, U, n, 0.0, X, n);
    if (!discrete) {
        ctrl_lint ln = n, isgn = 1, info = 0;
        double scale = 1.0;
        /* T Y + Y T' = scale * X */
        CTRL_F77(dtrsyl)("N", "T", &isgn, &ln, &ln, T, &ln, T, &ln, X, &ln, &scale,
                         &info CTRL_SL2);
        if (info < 0) FAIL(CTRL_E_LAPACK);
        if (info > 0) FAIL(CTRL_E_SINGULAR);
        if (scale != 1.0) {
            ctrl_int i;
            for (i = 0; i < n * n; ++i) X[i] /= scale;
        }
    } else {
        st = stein_schur(n, T, X, ar);
        if (st) FAIL(st);
    }
    /* X <- U Y U' */
    ctrl__gemm("N", "N", n, n, n, 1.0, U, n, X, n, 0.0, W, n);
    ctrl__gemm("N", "T", n, n, n, 1.0, W, n, U, n, 0.0, X, n);
    symmetrize(n, X);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* upper triangular R with X = R'R for symmetric positive semidefinite X
 * (Cholesky; eigen + QR fallback when X is only semidefinite) */
static int psd_factor(ctrl_int n, const double *X, double *R, ctrl_arena *ar)
{
    ctrl_lint ln = n, info = 0, lwork = 8 * n + 64;
    ctrl_int i, j;
    double *M, *w, *work, *tau;
    size_t mark = ctrl_arena_mark(ar);
    memcpy(R, X, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dpotrf)("U", &ln, R, &ln, &info CTRL_SL1);
    if (info == 0) {
        for (j = 0; j < n; ++j)
            for (i = j + 1; i < n; ++i) R[i + j * n] = 0.0;
        return CTRL_OK;
    }
    ALLOC_D(M, n * n);
    ALLOC_D(w, n);
    ALLOC_D(work, lwork);
    ALLOC_D(tau, n);
    memcpy(M, X, (size_t)(n * n) * sizeof(double));
    info = 0;
    CTRL_F77(dsyev)("V", "U", &ln, M, &ln, w, work, &lwork, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    /* R0 = diag(sqrt(w)) V' (X = R0' R0), then R0 = Q R */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) R[i + j * n] = sqrt(w[i] > 0.0 ? w[i] : 0.0) * M[j + i * n];
    info = 0;
    CTRL_F77(dgeqrf)(&ln, &ln, R, &ln, tau, work, &lwork, &info);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    for (j = 0; j < n; ++j)
        for (i = j + 1; i < n; ++i) R[i + j * n] = 0.0;
    for (i = 0; i < n; ++i)
        if (R[i + i * n] < 0.0)
            for (j = i; j < n; ++j) R[i + j * n] = -R[i + j * n];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_gram(double *W, const ctrl_ss *s, int type, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n = s->nx, m = s->nu, p = s->ny;
    double *Q, *At, *X;
    int st, stable, ctrl_side = (type == 'c' || type == 'C');
    size_t mark = ctrl_arena_mark(ar);
    if (type != 'c' && type != 'o' && type != 'C' && type != 'O') return CTRL_E_ARG;
    if (n == 0) return CTRL_OK;
    st = make_explicit(&x, s, ar);
    if (st) FAIL(st);
    if (x.nx != n) FAIL(CTRL_E_DIM);          /* singular E: reduce first */
    st = ctrl_ss_isstable(&stable, &x, ar);
    if (st) FAIL(st);
    if (!stable) FAIL(CTRL_E_ARG);
    ALLOC_D(Q, n * n);
    ALLOC_D(At, n * n);
    ALLOC_D(X, n * n);
    if (ctrl_side) {
        ctrl__gemm("N", "T", n, n, m, 1.0, x.B, n, x.B, n, 0.0, Q, n);
        memcpy(At, x.A, (size_t)(n * n) * sizeof(double));
    } else {
        ctrl__gemm("T", "N", n, n, p, 1.0, x.C, p, x.C, p, 0.0, Q, n);
        transpose(n, n, x.A, At);
    }
    if (m == 0 && ctrl_side) ctrl__mzero(n, n, Q, n);
    if (p == 0 && !ctrl_side) ctrl__mzero(n, n, Q, n);
    st = ctrl_lyap(X, n, At, Q, s->Ts != 0.0, ar);
    if (st) FAIL(st);
    if (type == 'c' || type == 'o') {
        memcpy(W, X, (size_t)(n * n) * sizeof(double));
    } else {
        st = psd_factor(n, X, W, ar);
        if (st) FAIL(st);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_norm2(double *nrm, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n, p = s->ny, m = s->nu, i, j;
    double *Wc, *CW, tr = 0.0;
    int st, stable;
    size_t mark = ctrl_arena_mark(ar);
    *nrm = 0.0;
    st = make_explicit(&x, s, ar);
    if (st == CTRL_E_IMPROPER && s->Ts == 0.0) { *nrm = HUGE_VAL; FAIL(CTRL_OK); }
    if (st) FAIL(st);                /* discrete improper: MATLAB error norm3 */
    n = x.nx;
    if (s->Ts == 0.0) {
        for (i = 0; i < p * m; ++i)
            if (x.D[i] != 0.0) { *nrm = HUGE_VAL; ctrl_arena_release(ar, mark); return CTRL_OK; }
    } else {
        for (i = 0; i < p * m; ++i) tr += x.D[i] * x.D[i];
    }
    if (n > 0 && p > 0 && m > 0) {
        st = ctrl_ss_isstable(&stable, &x, ar);
        if (st) FAIL(st);
        if (!stable) { *nrm = HUGE_VAL; ctrl_arena_release(ar, mark); return CTRL_OK; }
        ALLOC_D(Wc, n * n);
        ALLOC_D(CW, p * n);
        st = ctrl_ss_gram(Wc, &x, 'c', ar);
        if (st) FAIL(st);
        ctrl__gemm("N", "N", p, n, n, 1.0, x.C, p, Wc, n, 0.0, CW, p);
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) tr += CW[i + j * p] * x.C[i + j * p];
    }
    *nrm = sqrt(tr > 0.0 ? tr : 0.0);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * Riccati equations / LQR
 * ==================================================================== */

int ctrl_lqr(double *K, double *S, ctrl_cplx *e, ctrl_int n, ctrl_int m, const double *A,
             const double *B, const double *Q, const double *R, const double *N,
             int discrete, ctrl_arena *ar)
{
    ctrl_int n2 = 2 * n, i, j;
    ctrl_lint ln2 = n2, msel = 0, info = 0, lwork, liwork, one = 1, ijob0 = 0;
    double *Ri, *RiNt, *RiBt, *At, *G, *Qt, *H, *Mm, *U, *Z, *wr, *wi, *be, *work, *X, *Kt,
        *W, *U11, *U21, dum = 0.0, dumv[3];
    ctrl_lint *sel, *iwork;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0) return CTRL_OK;
    lwork = 16 * n2 + 64;
    liwork = n2 + 64;
    ALLOC_D(Ri, m * m);
    ALLOC_D(RiNt, m * n);
    ALLOC_D(RiBt, m * n);
    ALLOC_D(At, n * n);
    ALLOC_D(G, n * n);
    ALLOC_D(Qt, n * n);
    ALLOC_D(H, n2 * n2);
    ALLOC_D(Mm, n2 * n2);
    ALLOC_D(U, n2 * n2);
    ALLOC_D(Z, n2 * n2);
    ALLOC_D(wr, n2);
    ALLOC_D(wi, n2);
    ALLOC_D(be, n2);
    ALLOC_D(work, lwork);
    ALLOC_D(X, n * n);
    ALLOC_D(Kt, m * n);
    ALLOC_D(W, n * n);
    ALLOC_D(U11, n * n);
    ALLOC_D(U21, n * n);
    sel = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n2 * sizeof(ctrl_lint));
    iwork = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)liwork * sizeof(ctrl_lint));
    if (!sel || !iwork) FAIL(CTRL_E_NOMEM);

    /* R^-1 N', R^-1 B' */
    memcpy(Ri, R, (size_t)(m * m) * sizeof(double));
    transpose(n, m, B, RiBt);
    if (N) transpose(n, m, N, RiNt); else ctrl__mzero(m, n, RiNt, m);
    {
        double *Rc;
        ALLOC_D(Rc, m * m);
        memcpy(Rc, R, (size_t)(m * m) * sizeof(double));
        st = ctrl__solve(m, n, Rc, m, RiBt, m, ar);
        if (st) FAIL(st);
        memcpy(Rc, R, (size_t)(m * m) * sizeof(double));
        st = ctrl__solve(m, n, Rc, m, RiNt, m, ar);
        if (st) FAIL(st);
    }
    /* At = A - B R^-1 N', G = B R^-1 B', Qt = Q - N R^-1 N' */
    memcpy(At, A, (size_t)(n * n) * sizeof(double));
    ctrl__gemm("N", "N", n, n, m, -1.0, B, n, RiNt, m, 1.0, At, n);
    ctrl__gemm("N", "N", n, n, m, 1.0, B, n, RiBt, m, 0.0, G, n);
    memcpy(Qt, Q, (size_t)(n * n) * sizeof(double));
    if (N) ctrl__gemm("N", "N", n, n, m, -1.0, N, n, RiNt, m, 1.0, Qt, n);
    symmetrize(n, G);
    symmetrize(n, Qt);

    if (!discrete) {
        /* Hamiltonian [At -G; -Qt -At'], stable invariant subspace */
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                H[i + j * n2] = At[i + j * n];
                H[i + (j + n) * n2] = -G[i + j * n];
                H[(i + n) + j * n2] = -Qt[i + j * n];
                H[(i + n) + (j + n) * n2] = -At[j + i * n];
            }
        st = schur(n2, H, U, wr, wi, ar);
        if (st) FAIL(st);
        for (i = 0; i < n2; ++i) sel[i] = wr[i] < 0.0 ? 1 : 0;
        CTRL_F77(dtrsen)("N", "V", sel, &ln2, H, &ln2, U, &ln2, wr, wi, &msel, &dum, &dum,
                         work, &lwork, iwork, &liwork, &info CTRL_SL2);
        if (info != 0) FAIL(CTRL_E_LAPACK);
        if (msel != n) FAIL(CTRL_E_SINGULAR);
        Z = U;
    } else {
        /* symplectic pencil [At 0; -Qt I] - z [I G; 0 At'], |z| < 1 */
        ctrl_lint sdim = 0;
        ctrl_lint *bwork = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n2 * sizeof(ctrl_lint));
        if (!bwork) FAIL(CTRL_E_NOMEM);
        ctrl__mzero(n2, n2, H, n2);
        ctrl__mzero(n2, n2, Mm, n2);
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                H[i + j * n2] = At[i + j * n];
                H[(i + n) + j * n2] = -Qt[i + j * n];
                Mm[i + (j + n) * n2] = G[i + j * n];
                Mm[(i + n) + (j + n) * n2] = At[j + i * n];
            }
        for (i = 0; i < n; ++i) {
            H[(i + n) + (i + n) * n2] = 1.0;
            Mm[i + i * n2] = 1.0;
        }
        CTRL_F77(dgges)("V", "V", "N", NULL, &ln2, H, &ln2, Mm, &ln2, &sdim, wr, wi, be,
                        U, &ln2, Z, &ln2, work, &lwork, bwork, &info CTRL_SL3);
        if (info != 0) FAIL(CTRL_E_LAPACK);
        for (i = 0; i < n2; ++i) sel[i] = hypot(wr[i], wi[i]) < fabs(be[i]) ? 1 : 0;
        CTRL_F77(dtgsen)(&ijob0, &one, &one, sel, &ln2, H, &ln2,
                         Mm, &ln2, wr, wi, be, U, &ln2, Z, &ln2, &msel, &dum, &dum, dumv,
                         work, &lwork, iwork, &liwork, &info);
        if (info != 0) FAIL(CTRL_E_LAPACK);
        if (msel != n) FAIL(CTRL_E_SINGULAR);
    }
    /* S = Z21 Z11^-1: solve Z11' S = Z21' (S symmetric) */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            U11[j + i * n] = Z[i + j * n2];          /* U11 = Z11' */
            U21[j + i * n] = Z[(i + n) + j * n2];    /* U21 = Z21' */
        }
    st = ctrl__solve(n, n, U11, n, U21, n, ar);
    if (st) FAIL(CTRL_E_SINGULAR);
    memcpy(X, U21, (size_t)(n * n) * sizeof(double));
    symmetrize(n, X);
    for (i = 0; i < n * n; ++i)
        if (!(fabs(X[i]) < HUGE_VAL)) FAIL(CTRL_E_SINGULAR);

    /* K */
    if (!discrete) {
        /* K = R^-1 (B' S + N') */
        ctrl__gemm("N", "N", m, n, n, 1.0, RiBt, m, X, n, 0.0, Kt, m);
        for (i = 0; i < m * n; ++i) Kt[i] += RiNt[i];
    } else {
        /* K = (R + B' S B)^-1 (B' S A + N') */
        double *BS, *Rk;
        ALLOC_D(BS, m * n);
        ALLOC_D(Rk, m * m);
        ctrl__gemm("T", "N", m, n, n, 1.0, B, n, X, n, 0.0, BS, m);
        memcpy(Rk, R, (size_t)(m * m) * sizeof(double));
        ctrl__gemm("N", "N", m, m, n, 1.0, BS, m, B, n, 1.0, Rk, m);
        ctrl__gemm("N", "N", m, n, n, 1.0, BS, m, A, n, 0.0, Kt, m);
        if (N)
            for (j = 0; j < n; ++j)
                for (i = 0; i < m; ++i) Kt[i + j * m] += N[j + i * n];
        st = ctrl__solve(m, n, Rk, m, Kt, m, ar);
        if (st) FAIL(CTRL_E_SINGULAR);
    }
    if (K) memcpy(K, Kt, (size_t)(m * n) * sizeof(double));
    if (S) memcpy(S, X, (size_t)(n * n) * sizeof(double));
    if (e) {
        memcpy(W, A, (size_t)(n * n) * sizeof(double));
        ctrl__gemm("N", "N", n, n, m, -1.0, B, n, Kt, m, 1.0, W, n);
        st = ctrl__eig(W, n, e, ar);
        if (st) FAIL(st);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * matrix exponential (Higham 2005, scaling and squaring, Pade 3..13)
 * ==================================================================== */

static int pade_eval(ctrl_int n, const double *A, int mdeg, double *F, ctrl_arena *ar)
{
    static const double b3[] = {120.0, 60.0, 12.0, 1.0};
    static const double b5[] = {30240.0, 15120.0, 3360.0, 420.0, 30.0, 1.0};
    static const double b7[] = {17297280.0, 8648640.0, 1995840.0, 277200.0, 25200.0,
                                1512.0, 56.0, 1.0};
    static const double b9[] = {17643225600.0, 8821612800.0, 2075673600.0, 302702400.0,
                                30270240.0, 2162160.0, 110880.0, 3960.0, 90.0, 1.0};
    static const double b13[] = {64764752532480000.0, 32382376266240000.0,
                                 7771770303897600.0, 1187353796428800.0, 129060195264000.0,
                                 10559470521600.0, 670442572800.0, 33522128640.0,
                                 1323241920.0, 40840800.0, 960960.0, 16380.0, 182.0, 1.0};
    const double *b;
    double *P[5], *Uo, *Ve, *T1, *T2;
    ctrl_int nn = n * n, i, k;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    ALLOC_D(Uo, nn);
    ALLOC_D(Ve, nn);
    ALLOC_D(T1, nn);
    ALLOC_D(T2, nn);
    for (k = 0; k < 5; ++k) ALLOC_D(P[k], nn);
    /* P[0] = I, P[1] = A^2, P[2] = A^4, P[3] = A^6, P[4] = A^8 */
    eye(n, P[0]);
    ctrl__gemm("N", "N", n, n, n, 1.0, A, n, A, n, 0.0, P[1], n);
    if (mdeg == 13) {
        b = b13;
        ctrl__gemm("N", "N", n, n, n, 1.0, P[1], n, P[1], n, 0.0, P[2], n);
        ctrl__gemm("N", "N", n, n, n, 1.0, P[2], n, P[1], n, 0.0, P[3], n);
        /* U = A [A6 (b13 A6 + b11 A4 + b9 A2) + b7 A6 + b5 A4 + b3 A2 + b1 I] */
        for (i = 0; i < nn; ++i) T1[i] = b[13] * P[3][i] + b[11] * P[2][i] + b[9] * P[1][i];
        ctrl__gemm("N", "N", n, n, n, 1.0, P[3], n, T1, n, 0.0, T2, n);
        for (i = 0; i < nn; ++i)
            T2[i] += b[7] * P[3][i] + b[5] * P[2][i] + b[3] * P[1][i] + b[1] * P[0][i];
        ctrl__gemm("N", "N", n, n, n, 1.0, A, n, T2, n, 0.0, Uo, n);
        /* V = A6 (b12 A6 + b10 A4 + b8 A2) + b6 A6 + b4 A4 + b2 A2 + b0 I */
        for (i = 0; i < nn; ++i) T1[i] = b[12] * P[3][i] + b[10] * P[2][i] + b[8] * P[1][i];
        ctrl__gemm("N", "N", n, n, n, 1.0, P[3], n, T1, n, 0.0, Ve, n);
        for (i = 0; i < nn; ++i)
            Ve[i] += b[6] * P[3][i] + b[4] * P[2][i] + b[2] * P[1][i] + b[0] * P[0][i];
    } else {
        int npow = (mdeg - 1) / 2, q;     /* highest even power index */
        b = mdeg == 3 ? b3 : mdeg == 5 ? b5 : mdeg == 7 ? b7 : b9;
        for (q = 2; q <= npow; ++q)
            ctrl__gemm("N", "N", n, n, n, 1.0, P[q - 1], n, P[1], n, 0.0, P[q], n);
        for (i = 0; i < nn; ++i) { T1[i] = 0.0; Ve[i] = 0.0; }
        for (q = 0; q <= npow; ++q)
            for (i = 0; i < nn; ++i) {
                T1[i] += b[2 * q + 1] * P[q][i];
                Ve[i] += b[2 * q] * P[q][i];
            }
        ctrl__gemm("N", "N", n, n, n, 1.0, A, n, T1, n, 0.0, Uo, n);
    }
    /* F = (V - U) \ (V + U) */
    for (i = 0; i < nn; ++i) { T1[i] = Ve[i] - Uo[i]; F[i] = Ve[i] + Uo[i]; }
    st = ctrl__solve(n, n, T1, n, F, n, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

int ctrl_pade(double *num, double *den, double T, ctrl_int N)
{
    /* a(k+1) = -fact a(k), b(k+1) = fact b(k), fact = T(n-k+1)/(2n-k+1)/k;
     * both divided by b(n+1) and reversed */
    ctrl_int k;
    double bn;
    if (!num || !den || N < 0 || !(T > 0.0)) return CTRL_E_ARG;
    num[0] = 1.0;
    den[0] = 1.0;
    for (k = 1; k <= N; ++k) {
        double fact = T * (double)(N - k + 1) / (double)(2 * N - k + 1) / (double)k;
        num[k] = (-fact) * num[k - 1];
        den[k] = fact * den[k - 1];
    }
    bn = den[N];
    for (k = 0; k <= N; ++k) { num[k] /= bn; den[k] /= bn; }
    for (k = 0; k < (N + 1) / 2; ++k) {
        double t = num[k]; num[k] = num[N - k]; num[N - k] = t;
        t = den[k]; den[k] = den[N - k]; den[N - k] = t;
    }
    return CTRL_OK;
}

int ctrl_expm(double *F, ctrl_int n, const double *A, ctrl_arena *ar)
{
    static const double theta[] = {1.495585217958292e-2, 2.539398330063230e-1,
                                   9.504178996162932e-1, 2.097847961257068e+0,
                                   5.371920351148152e+0};
    static const int degs[] = {3, 5, 7, 9, 13};
    double nrm, *As, *T;
    ctrl_int i, s = 0, k;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0) return CTRL_OK;
    nrm = norm1(n, A);
    for (k = 0; k < 4; ++k)
        if (nrm <= theta[k]) return pade_eval(n, A, degs[k], F, ar);
    ALLOC_D(As, n * n);
    ALLOC_D(T, n * n);
    if (nrm > theta[4]) {
        double t = ceil(log(nrm / theta[4]) / log(2.0));
        s = t > 0.0 ? (ctrl_int)t : 0;
    }
    for (i = 0; i < n * n; ++i) As[i] = ldexp(A[i], (int)-s);
    st = pade_eval(n, As, 13, F, ar);
    if (st) FAIL(st);
    for (k = 0; k < s; ++k) {
        ctrl__gemm("N", "N", n, n, n, 1.0, F, n, F, n, 0.0, T, n);
        memcpy(F, T, (size_t)(n * n) * sizeof(double));
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * c2d
 * ==================================================================== */

/* Tustin for a descriptor model (MATLAB keeps the E matrix):
 * Ed = E - A/c, Ad = E + A/c, Bd = (2/c) E Ed^-1 B, Cd = C,
 * Dd = D + C (cE - A)^-1 B = D + (1/c) C Ed^-1 B */
static int c2d_tustin_dss(ctrl_ss *out, const ctrl_ss *s, double Ts, double prewarp,
                          ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, i;
    double c = (prewarp > 0.0) ? prewarp / tan(prewarp * Ts / 2.0) : 2.0 / Ts;
    double *Ed, *X;
    size_t mark;
    int st;
    st = ctrl_ss_alloc_e(out, n, p, m, Ts, 1, ar);
    if (st) return st;
    mark = ctrl_arena_mark(ar);
    ALLOC_D(Ed, n * n);
    ALLOC_D(X, n * m + 1);
    for (i = 0; i < n * n; ++i) {
        Ed[i] = s->E[i] - s->A[i] / c;
        out->E[i] = Ed[i];
        out->A[i] = s->E[i] + s->A[i] / c;
    }
    ctrl__mcopy(n, m, s->B, n, X, n);
    st = ctrl__solve(n, m, Ed, n, X, n, ar);         /* X = Ed^-1 B */
    if (st) FAIL(st);
    if (m > 0) ctrl__gemm("N", "N", n, m, n, 2.0 / c, s->E, n, X, n, 0.0, out->B, n);
    memcpy(out->C, s->C, (size_t)(p * n) * sizeof(double));
    memcpy(out->D, s->D, (size_t)(p * m) * sizeof(double));
    if (p > 0 && m > 0) ctrl__gemm("N", "N", p, m, n, 1.0 / c, s->C, p, X, n, 1.0, out->D, p);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* (c + v)/(c - v) for complex v; *inf = 1 when v == c */
static ctrl_cplx bilin(double c, ctrl_cplx v, int *inf)
{
    ctrl_cplx r;
    double nr = c + v.re, ni = v.im, dr = c - v.re, di = -v.im, q;
    *inf = (dr == 0.0 && di == 0.0);
    if (*inf) { r.re = r.im = 0.0; return r; }
    if (fabs(dr) >= fabs(di)) {
        double t = di / dr;
        q = dr + di * t;
        r.re = (nr + ni * t) / q;
        r.im = (ni - nr * t) / q;
    } else {
        double t = dr / di;
        q = di + dr * t;
        r.re = (nr * t + ni) / q;
        r.im = (ni * t - nr) / q;
    }
    return r;
}

int ctrl_zpk_c2d_tustin(ctrl_zpk *out, const ctrl_zpk *h, double Ts, double prewarp,
                        ctrl_arena *ar)
{
    ctrl_int ne = h->ny * h->nu, e, i, tz = 0, tp = 0, oz = 0, op = 0;
    ctrl_int *nz, *np;
    ctrl_cplx *z, *p;
    double *k, c;
    size_t mark;
    int st;
    if (h->Ts != 0.0 || !(Ts > 0.0)) return CTRL_E_TS;
    c = (prewarp > 0.0) ? prewarp / tan(prewarp * Ts / 2.0) : 2.0 / Ts;
    for (e = 0; e < ne; ++e) {
        ctrl_int d = h->np[e] - h->nz[e];
        tz += h->nz[e] + (d > 0 ? d : 0);
        tp += h->np[e] + (d < 0 ? -d : 0);
    }
    mark = ctrl_arena_mark(ar);
    nz = ctrl_arena_ints(ar, ne + 1);
    np = ctrl_arena_ints(ar, ne + 1);
    z = ctrl_arena_cplx(ar, tz + 1);
    p = ctrl_arena_cplx(ar, tp + 1);
    k = ctrl_arena_doubles(ar, ne + 1);
    if (!nz || !np || !z || !p || !k) FAIL(CTRL_E_NOMEM);
    for (e = 0; e < ne; ++e) {
        const ctrl_cplx *ze = h->z + h->zoff[e], *pe = h->p + h->poff[e];
        double gr = h->k[e], gi = 0.0, t;
        ctrl_int d = h->np[e] - h->nz[e], z0 = oz, p0 = op;
        int inf;
        /* gain: k prod(c - z_i) / prod(c - p_j); a zero (pole) at s = c
         * maps to infinity and contributes -2c instead */
        for (i = 0; i < h->nz[e]; ++i) {
            ctrl_cplx v = bilin(c, ze[i], &inf), f;
            if (inf) { f.re = -2.0 * c; f.im = 0.0; }
            else { z[oz++] = v; f.re = c - ze[i].re; f.im = -ze[i].im; }
            t = gr * f.re - gi * f.im;
            gi = gr * f.im + gi * f.re;
            gr = t;
        }
        for (i = 0; i < h->np[e]; ++i) {
            ctrl_cplx v = bilin(c, pe[i], &inf), f;
            double q;
            if (inf) { f.re = -2.0 * c; f.im = 0.0; }
            else { p[op++] = v; f.re = c - pe[i].re; f.im = -pe[i].im; }
            q = f.re * f.re + f.im * f.im;
            t = (gr * f.re + gi * f.im) / q;
            gi = (gi * f.re - gr * f.im) / q;
            gr = t;
        }
        for (i = 0; i < d; ++i) { z[oz].re = -1.0; z[oz].im = 0.0; ++oz; }
        for (i = 0; i < -d; ++i) { p[op].re = -1.0; p[op].im = 0.0; ++op; }
        nz[e] = oz - z0;
        np[e] = op - p0;
        k[e] = gr;
    }
    st = ctrl_zpk_create(out, h->ny, h->nu, nz, z, np, p, k, Ts, ar);
    if (st) FAIL(st);
    /* the result lies above the scratch: keep both (small) */
    return CTRL_OK;
}

int ctrl_ss_c2d(ctrl_ss *out, const ctrl_ss *s, double Ts, ctrl_c2d_method method,
                double prewarp, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n = s->nx, m = s->nu, p = s->ny, N, i, j;
    double *M, *F;
    size_t mark;
    int st;
    if (s->Ts != 0.0 || !(Ts > 0.0)) return CTRL_E_TS;
    if (method == CTRL_C2D_TUSTIN && s->E && n > 0)
        return c2d_tustin_dss(out, s, Ts, prewarp, ar);
    mark = ctrl_arena_mark(ar);
    st = make_explicit(&x, s, ar);
    if (st) FAIL(st);
    n = x.nx;
    st = ctrl_ss_alloc(out, n, p, m, Ts, ar);
    if (st) FAIL(st);
    memcpy(out->C, x.C, (size_t)(p * n) * sizeof(double));
    memcpy(out->D, x.D, (size_t)(p * m) * sizeof(double));
    if (method == CTRL_C2D_IMPULSE)          /* MATLAB drops D: Dd = Ts C B */
        ctrl__mzero(p, m, out->D, p);
    if (n == 0) return CTRL_OK;

    if (method == CTRL_C2D_TUSTIN) {
        /* c = 2/Ts or w0 / tan(w0 Ts / 2); Ad = (cI-A)\(cI+A),
         * Bd = 2 (cI-A)\B, Cd = c C (cI-A)^-1, Dd = D + C (cI-A)\B
         * (MATLAB R2019b, element by element) */
        double c = (prewarp > 0.0) ? prewarp / tan(prewarp * Ts / 2.0) : 2.0 / Ts;
        double *Mi, *R;
        ALLOC_D(Mi, n * n);
        ALLOC_D(R, n * (n + m));
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                Mi[i + j * n] = (i == j ? c : 0.0) - x.A[i + j * n];
                R[i + j * n] = (i == j ? c : 0.0) + x.A[i + j * n];
            }
        ctrl__mcopy(n, m, x.B, n, R + n * n, n);
        {
            double *Mc, *Ct;
            ALLOC_D(Mc, n * n);
            ALLOC_D(Ct, n * p);
            memcpy(Mc, Mi, (size_t)(n * n) * sizeof(double));
            st = ctrl__solve(n, n + m, Mc, n, R, n, ar);
            if (st) FAIL(st);
            /* C (cI-A)^-1 = ((cI-A)' \ C')' */
            transpose(p, n, x.C, Ct);
            transpose(n, n, Mi, Mc);
            st = ctrl__solve(n, p, Mc, n, Ct, n, ar);
            if (st) FAIL(st);
            memcpy(out->A, R, (size_t)(n * n) * sizeof(double));
            for (i = 0; i < n * m; ++i) out->B[i] = 2.0 * R[n * n + i];
            transpose(n, p, Ct, out->C);
            for (i = 0; i < p * n; ++i) out->C[i] *= c;
            ctrl__gemm("N", "N", p, m, n, 1.0, x.C, p, R + n * n, n, 1.0, out->D, p);
        }
        return CTRL_OK;
    }

    /* exponential of the augmented matrix */
    N = (method == CTRL_C2D_FOH) ? n + 2 * m : n + m;
    M = ctrl_arena_doubles(ar, N * N);
    F = ctrl_arena_doubles(ar, N * N);
    if (!M || !F) FAIL(CTRL_E_NOMEM);
    ctrl__mzero(N, N, M, N);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) M[i + j * N] = x.A[i + j * n] * Ts;
    for (j = 0; j < m; ++j)
        for (i = 0; i < n; ++i) M[i + (n + j) * N] = x.B[i + j * n] * Ts;
    if (method == CTRL_C2D_FOH)
        for (j = 0; j < m; ++j) M[(n + j) + (n + m + j) * N] = 1.0;
    st = ctrl_expm(F, N, M, ar);
    if (st) FAIL(st);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) out->A[i + j * n] = F[i + j * N];

    if (method == CTRL_C2D_ZOH) {
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) out->B[i + j * n] = F[i + (n + j) * N];
    } else if (method == CTRL_C2D_FOH) {
        /* Ad = Phi, Bd = G1 + (Phi - I) G2, Cd = C, Dd = D + C G2 */
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) {
                double g2 = F[i + (n + m + j) * N];
                out->B[i + j * n] = F[i + (n + j) * N] - g2;
            }
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) {
                ctrl_int q;
                double v = 0.0;
                for (q = 0; q < n; ++q) v += F[i + q * N] * F[q + (n + m + j) * N];
                out->B[i + j * n] += v;
            }
        for (j = 0; j < m; ++j)
            for (i = 0; i < p; ++i) {
                ctrl_int q;
                double v = 0.0;
                for (q = 0; q < n; ++q) v += x.C[i + q * p] * F[q + (n + m + j) * N];
                out->D[i + j * p] += v;
            }
    } else if (method == CTRL_C2D_IMPULSE) {
        /* Ad = Phi, Bd = Ts Phi B, Cd = C, Dd = Ts C B (the continuous D
         * is not used, as in MATLAB) */
        ctrl__gemm("N", "N", n, m, n, Ts, out->A, n, x.B, n, 0.0, out->B, n);
        ctrl__gemm("N", "N", p, m, n, Ts, x.C, p, x.B, n, 0.0, out->D, p);
    } else {
        FAIL(CTRL_E_ARG);
    }
    return CTRL_OK;
}
