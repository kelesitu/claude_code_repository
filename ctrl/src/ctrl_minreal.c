/*
 * ctrl_minreal.c - minreal for ss, tf and zpk (see ctrl/ctrl_minreal.h).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_minreal.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

static double norm1_cat(const double *A, ctrl_int n, const double *B, ctrl_int m)
{
    /* 1-norm (max column sum) of [A B], A n-by-n, B n-by-m */
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n + m; ++j) {
        double s = 0.0;
        const double *col = j < n ? A + j * n : B + (j - n) * n;
        for (i = 0; i < n; ++i) s += fabs(col[i]);
        if (s > best) best = s;
    }
    return best;
}

/* Controllable subspace basis Q (n-by-nc, orthonormal columns) of (A, B)
 * by the orthogonal staircase with absolute threshold thr. Q must hold
 * n*n doubles. */
static int stair(const double *A, ctrl_int n, const double *B, ctrl_int m, double thr,
                 double *Q, ctrl_int *nc, ctrl_arena *ar)
{
    ctrl_int k = 0, cols = m, i, j, q;
    double *W, *Wc, *s, *U, *work, dummy = 0.0;
    ctrl_lint lw, info, ln = n, lc;
    size_t mark = ctrl_arena_mark(ar);
    *nc = 0;
    if (n == 0) return CTRL_OK;
    W = ctrl_arena_doubles(ar, n * (m > n ? m : n));
    Wc = ctrl_arena_doubles(ar, n * (m > n ? m : n));
    s = ctrl_arena_doubles(ar, n + m);
    U = ctrl_arena_doubles(ar, n * n);
    lw = 10 * (n + m) + 64;
    work = ctrl_arena_doubles(ar, lw);
    if (!W || !Wc || !s || !U || !work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memcpy(W, B, (size_t)(n * m) * sizeof(double));
    while (k < n && cols > 0) {
        ctrl_int r = 0, mn;
        /* W := (I - Q Q') W */
        for (j = 0; j < cols; ++j)
            for (q = 0; q < k; ++q) {
                double d = 0.0;
                for (i = 0; i < n; ++i) d += Q[i + q * n] * W[i + j * n];
                for (i = 0; i < n; ++i) W[i + j * n] -= d * Q[i + q * n];
            }
        memcpy(Wc, W, (size_t)(n * cols) * sizeof(double));
        lc = cols;
        CTRL_F77(dgesvd)("S", "N", &ln, &lc, Wc, &ln, s, U, &ln, &dummy, &ln, work, &lw, &info
                         CTRL_SL2);
        if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
        mn = cols < n ? cols : n;
        for (i = 0; i < mn; ++i) if (s[i] > thr) ++r;
        if (r == 0) break;
        if (k + r > n) r = n - k;
        for (q = 0; q < r; ++q)
            memcpy(Q + (k + q) * n, U + q * n, (size_t)n * sizeof(double));
        /* next block: A * Q_new */
        ctrl__gemm("N", "N", n, r, n, 1.0, A, n, Q + k * n, n, 0.0, W, n);
        k += r;
        cols = r;
    }
    *nc = k;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* reduce (A,B,C) to the subspace Q (n-by-k): A' = Q'AQ, B' = Q'B, C' = CQ */
static int project(ctrl_ss *out, const ctrl_ss *a, const double *Q, ctrl_int k, ctrl_arena *ar)
{
    ctrl_int n = a->nx;
    double *T;
    size_t mark;
    CTRL_TRY(ctrl_ss_alloc(out, k, a->ny, a->nu, a->Ts, ar));
    memcpy(out->D, a->D, (size_t)(a->ny * a->nu) * sizeof(double));
    if (k == 0 || n == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    T = ctrl_arena_doubles(ar, n * k);
    if (!T) return CTRL_E_NOMEM;
    ctrl__gemm("N", "N", n, k, n, 1.0, a->A, n, Q, n, 0.0, T, n);
    ctrl__gemm("T", "N", k, k, n, 1.0, Q, n, T, n, 0.0, out->A, k);
    ctrl__gemm("T", "N", k, a->nu, n, 1.0, Q, n, a->B, n, 0.0, out->B, k);
    ctrl__gemm("N", "N", a->ny, k, n, 1.0, a->C, CTRL_LD(a->ny), Q, n, 0.0, out->C, CTRL_LD(a->ny));
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_minreal(ctrl_ss *out, const ctrl_ss *a, double tol, ctrl_arena *ar)
{
    ctrl_int n = a->nx, nc, no, i, j;
    double *Q, *At, *Ct, thr;
    ctrl_ss c1;
    size_t mark;
    int st;
    if (a->E) return CTRL_E_IMPROPER;
    if (tol < 0.0) tol = sqrt(DBL_EPSILON);
    if (n == 0) return ctrl_ss_copy(out, a, ar);
    /* sizes first: controllable part, then observable part of it */
    mark = ctrl_arena_mark(ar);
    Q = ctrl_arena_doubles(ar, n * n);
    if (!Q) return CTRL_E_NOMEM;
    thr = tol * norm1_cat(a->A, n, a->B, a->nu);
    st = stair(a->A, n, a->B, a->nu, thr, Q, &nc, ar);
    if (st == CTRL_OK) st = project(&c1, a, Q, nc, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    /* observability on (Ac', Cc') */
    At = ctrl_arena_doubles(ar, nc * nc);
    Ct = ctrl_arena_doubles(ar, nc * a->ny);
    if (!At || !Ct) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (j = 0; j < nc; ++j)
        for (i = 0; i < nc; ++i) At[i + j * nc] = c1.A[j + i * nc];
    for (j = 0; j < a->ny; ++j)
        for (i = 0; i < nc; ++i) Ct[i + j * nc] = c1.C[j + i * a->ny];
    thr = tol * norm1_cat(At, nc, Ct, a->ny);
    st = stair(At, nc, Ct, a->ny, thr, Q, &no, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    /* result allocated in place of the scratch: copy what is needed */
    {
        ctrl_ss r;
        st = project(&r, &c1, Q, no, ar);
        if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
        /* r lies above the scratch; the scratch below stays allocated
         * (small, freed with the arena) */
        *out = r;
    }
    return CTRL_OK;
}

int ctrl_zpk_minreal(ctrl_zpk *out, const ctrl_zpk *h, double tol, ctrl_arena *ar)
{
    ctrl_int ne = h->ny * h->nu, e, i, j, tz = 0, tp = 0;
    ctrl_int *nz, *np, *usedp;
    ctrl_cplx *z, *p;
    if (tol < 0.0) tol = sqrt(DBL_EPSILON);
    for (e = 0; e < ne; ++e) { tz += h->nz[e]; tp += h->np[e]; }
    nz = ctrl_arena_ints(ar, ne);
    np = ctrl_arena_ints(ar, ne);
    z = ctrl_arena_cplx(ar, tz);
    p = ctrl_arena_cplx(ar, tp);
    usedp = ctrl_arena_ints(ar, tp);
    if (!nz || !np || !z || !p || !usedp) return CTRL_E_NOMEM;
    tz = 0; tp = 0;
    for (e = 0; e < ne; ++e) {
        const ctrl_cplx *ze = h->z + h->zoff[e], *pe = h->p + h->poff[e];
        ctrl_int mz = 0, mp = 0;
        int *zc;
        for (j = 0; j < h->np[e]; ++j) usedp[j] = 0;
        zc = (int *)ctrl_arena_alloc(ar, (size_t)(h->nz[e] + 1) * sizeof(int));
        if (!zc) return CTRL_E_NOMEM;
        for (i = 0; i < h->nz[e]; ++i) {
            ctrl_int best = -1;
            double bd = HUGE_VAL;
            zc[i] = 0;
            for (j = 0; j < h->np[e]; ++j) {
                double d;
                if (usedp[j]) continue;
                d = hypot(ze[i].re - pe[j].re, ze[i].im - pe[j].im);
                if (d < bd) { bd = d; best = j; }
            }
            if (best >= 0) {
                double sc = hypot(pe[best].re, pe[best].im);
                if (bd <= tol * (sc > 1.0 ? sc : 1.0)) { usedp[best] = 1; zc[i] = 1; }
            }
        }
        for (i = 0; i < h->nz[e]; ++i) if (!zc[i]) z[tz + mz++] = ze[i];
        for (j = 0; j < h->np[e]; ++j) if (!usedp[j]) p[tp + mp++] = pe[j];
        nz[e] = mz; np[e] = mp;
        tz += mz; tp += mp;
    }
    return ctrl_zpk_create(out, h->ny, h->nu, nz, z, np, p, h->k, h->Ts, ar);
}

int ctrl_tf_minreal(ctrl_tf *out, const ctrl_tf *g, double tol, ctrl_arena *ar)
{
    ctrl_zpk h, r;
    CTRL_TRY(ctrl_tf_to_zpk(&h, g, ar));
    CTRL_TRY(ctrl_zpk_minreal(&r, &h, tol, ar));
    return ctrl_zpk_to_tf(out, &r, ar);
}
