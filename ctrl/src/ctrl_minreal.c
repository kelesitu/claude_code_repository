/*
 * ctrl_minreal.c - minreal for ss, tf and zpk (see ctrl/ctrl_minreal.h).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_minreal.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

static double mnorm1(ctrl_int m, ctrl_int n, const double *X, ctrl_int ld)
{
    /* 1-norm (max column sum) of the m-by-n matrix X */
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i < m; ++i) s += fabs(X[i + j * ld]);
        if (s > best) best = s;
    }
    return best;
}

/*
 * Uncontrollable modes of (A, B), A n-by-n, B n-by-m (PBH test).
 * The eigenvalues of A are grouped into clusters (transitively within
 * 1e-6 max(1,|lambda|); a complex cluster stands for its conjugate too).
 * For a cluster of multiplicity k with mean lambda, the smallest singular
 * values of [A - lambda I, B] at or below thr (at most k of them) mark
 * uncontrollable directions; their left singular vectors (real and
 * imaginary parts) span the uncontrollable left-invariant subspace W.
 * On return T (n-by-n storage) holds an orthonormal basis of the
 * complement of W in its first n - *r columns, *r = dim W.
 */
static int unctrb(const double *A, ctrl_int n, const double *B, ctrl_int m, double thr,
                  double *T, ctrl_int *r, ctrl_arena *ar)
{
    ctrl_cplx *ev, *M, *U, *zw;
    double *X, *sv, *rw, *work, dummy = 0.0;   /* work: real SVD below */
    ctrl_int *grp, i, j, q, c = 0, nc = n + m;
    unsigned char *used;
    ctrl_lint ln = n, lnc = nc, one = 1, info = 0, lzw, lw;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *r = 0;
    if (n == 0) return CTRL_OK;
    lzw = 4 * (n + nc) + 64;
    ev = ctrl_arena_cplx(ar, n);
    M = ctrl_arena_cplx(ar, n * nc);
    U = ctrl_arena_cplx(ar, n * n);
    zw = ctrl_arena_cplx(ar, lzw);
    X = ctrl_arena_doubles(ar, n * 2 * n);
    sv = ctrl_arena_doubles(ar, 2 * n + nc);
    rw = ctrl_arena_doubles(ar, 5 * (n + nc) + 8);
    grp = ctrl_arena_ints(ar, n);
    used = (unsigned char *)ctrl_arena_alloc(ar, (size_t)n);
    if (!ev || !M || !U || !zw || !X || !sv || !rw || !grp || !used) {
        ctrl_arena_release(ar, mark);
        return CTRL_E_NOMEM;
    }
    st = ctrl__eig(A, n, ev, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    memset(used, 0, (size_t)n);
    for (i = 0; i < n; ++i) {
        ctrl_int k = 1, g, kc;
        double ct, lr = 0.0, li = 0.0;
        if (used[i] || ev[i].im < 0.0) continue;
        ct = 1e-6 * (hypot(ev[i].re, ev[i].im) > 1.0 ? hypot(ev[i].re, ev[i].im) : 1.0);
        grp[0] = i;
        used[i] = 1;
        for (g = 0; g < k; ++g)          /* transitive closure */
            for (j = 0; j < n; ++j)
                if (!used[j] && hypot(ev[j].re - ev[grp[g]].re, ev[j].im - ev[grp[g]].im) <= ct) {
                    grp[k++] = j;
                    used[j] = 1;
                }
        for (g = 0; g < k; ++g) { lr += ev[grp[g]].re; li += ev[grp[g]].im; }
        lr /= (double)k;
        li /= (double)k;
        if (fabs(li) <= ct) li = 0.0;
        else                             /* the conjugate cluster */
            for (g = 0; g < k; ++g)
                for (j = 0; j < n; ++j)
                    if (!used[j] && hypot(ev[j].re - ev[grp[g]].re, ev[j].im + ev[grp[g]].im) <= ct)
                        used[j] = 1;
        /* M = [A - lambda I, B] */
        for (j = 0; j < n; ++j)
            for (q = 0; q < n; ++q) {
                M[q + j * n].re = A[q + j * n] - (q == j ? lr : 0.0);
                M[q + j * n].im = q == j ? -li : 0.0;
            }
        for (j = 0; j < m; ++j)
            for (q = 0; q < n; ++q) {
                M[q + (n + j) * n].re = B[q + j * n];
                M[q + (n + j) * n].im = 0.0;
            }
        CTRL_F77(zgesvd)("A", "N", &ln, &lnc, M, &ln, sv, U, &ln, &dummy, &one, zw, &lzw, rw,
                         &info CTRL_SL2);
        if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
        kc = 0;
        while (kc < k && sv[n - 1 - kc] <= thr) ++kc;
        for (g = n - kc; g < n && c + 2 <= 2 * n; ++g) {
            for (q = 0; q < n; ++q) X[q + c * n] = U[q + g * n].re;
            for (q = 0; q < n; ++q) X[q + (c + 1) * n] = U[q + g * n].im;
            c += 2;
        }
    }
    if (c > 0) {
        /* orthonormal basis of span(X) and of its complement */
        double *Ut = ctrl_arena_doubles(ar, n * n), *Xc = ctrl_arena_doubles(ar, n * c);
        ctrl_lint lc = c;
        ctrl_int mn = c < n ? c : n, rk = 0;
        if (!Ut || !Xc) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
        memcpy(Xc, X, (size_t)(n * c) * sizeof(double));
        lw = 5 * (n + c) + 8 * (n > c ? n : c) + 64;
        work = ctrl_arena_doubles(ar, lw);
        if (!work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
        CTRL_F77(dgesvd)("A", "N", &ln, &lc, Xc, &ln, sv, Ut, &ln, &dummy, &one, work, &lw,
                         &info CTRL_SL2);
        if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
        while (rk < mn && sv[rk] > 1e-6 * sv[0]) ++rk;
        *r = rk;
        memcpy(T, Ut + rk * n, (size_t)(n * (n - rk)) * sizeof(double));
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* x <- (T'AT, T'B, CT, D) of s, T n-by-k orthonormal; x holds storage for
 * at least k states (it may be s itself only through a copy) */
static void project(ctrl_ss *x, const ctrl_ss *s, const double *T, ctrl_int k, double *W)
{
    ctrl_int n = s->nx;
    ctrl__gemm("N", "N", n, k, n, 1.0, s->A, n, T, n, 0.0, W, n);
    ctrl__gemm("T", "N", k, k, n, 1.0, T, n, W, n, 0.0, x->A, CTRL_LD(k));
    if (s->nu > 0) ctrl__gemm("T", "N", k, s->nu, n, 1.0, T, n, s->B, n, 0.0, x->B, CTRL_LD(k));
    if (s->ny > 0) ctrl__gemm("N", "N", s->ny, k, n, 1.0, s->C, CTRL_LD(s->ny), T, n, 0.0, x->C,
                              CTRL_LD(s->ny));
    x->nx = k;
}

/*
 * minreal for ss (MATLAB's decisions, fitted to its results): modes are
 * removed by the PBH test per eigenvalue cluster, with the threshold
 * 10*tol*(|A|_1 + |B|_1) for controllability (dually 10*tol*(|A'|_1 +
 * |C'|_1) for observability); unobservable modes first, then the
 * uncontrollable modes of the remaining model. Each removal is an
 * orthogonal projection onto the complement of the (left- or
 * right-) invariant subspace of the removed modes. Nothing to remove:
 * the model is returned unchanged.
 */
int ctrl_ss_minreal(ctrl_ss *out, const ctrl_ss *a, double tol, ctrl_arena *ar)
{
    ctrl_int n = a->nx, p = a->ny, m = a->nu, r1 = 0, r2 = 0, n1, i, j;
    double *T, *W, *At, *Ct, thr;
    ctrl_ss s1;
    size_t mark;
    int st;
    if (a->E) return CTRL_E_IMPROPER;
    if (tol < 0.0) tol = sqrt(DBL_EPSILON);
    if (n == 0) return ctrl_ss_copy(out, a, ar);
    CTRL_TRY(ctrl_ss_alloc(out, n, p, m, a->Ts, ar));
    mark = ctrl_arena_mark(ar);
    T = ctrl_arena_doubles(ar, n * n);
    W = ctrl_arena_doubles(ar, n * n);
    At = ctrl_arena_doubles(ar, n * n);
    Ct = ctrl_arena_doubles(ar, n * (p > 0 ? p : 1));
    if (!T || !W || !At || !Ct) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    /* unobservable modes: uncontrollable modes of (A', C') */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) At[i + j * n] = a->A[j + i * n];
    for (j = 0; j < p; ++j)
        for (i = 0; i < n; ++i) Ct[i + j * n] = a->C[j + i * p];
    thr = 10.0 * tol * (mnorm1(n, n, At, n) + mnorm1(n, p, Ct, n));
    st = unctrb(At, n, Ct, p, thr, T, &r1, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    s1 = *a;
    n1 = n;
    if (r1 > 0) {
        /* reduced model in At/Ct-free scratch: s1 uses out's buffers */
        s1.A = ctrl_arena_doubles(ar, n * n);
        s1.B = ctrl_arena_doubles(ar, n * (m > 0 ? m : 1));
        s1.C = ctrl_arena_doubles(ar, (p > 0 ? p : 1) * n);
        if (!s1.A || !s1.B || !s1.C) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
        project(&s1, a, T, n - r1, W);
        n1 = n - r1;
    }
    /* uncontrollable modes of the remaining model */
    if (n1 > 0) {
        thr = 10.0 * tol * (mnorm1(n1, n1, s1.A, n1) + mnorm1(n1, m, s1.B, n1));
        st = unctrb(s1.A, n1, s1.B, m, thr, T, &r2, ar);
        if (st) { ctrl_arena_release(ar, mark); return st; }
    }
    if (r1 == 0 && r2 == 0) {
        ctrl_arena_release(ar, mark);
        memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
        memcpy(out->B, a->B, (size_t)(n * m) * sizeof(double));
        memcpy(out->C, a->C, (size_t)(p * n) * sizeof(double));
        memcpy(out->D, a->D, (size_t)(p * m) * sizeof(double));
        return CTRL_OK;
    }
    if (r2 > 0) project(out, &s1, T, n1 - r2, W);
    else {
        out->nx = n1;
        memcpy(out->A, s1.A, (size_t)(n1 * n1) * sizeof(double));
        memcpy(out->B, s1.B, (size_t)(n1 * m) * sizeof(double));
        memcpy(out->C, s1.C, (size_t)(p * n1) * sizeof(double));
    }
    memcpy(out->D, a->D, (size_t)(p * m) * sizeof(double));
    ctrl_arena_release(ar, mark);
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
