/*
 * ctrl_conv.c - conversions between ss, tf and zpk with MATLAB semantics
 * (see ctrl/ctrl_conv.h).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

/* ======================================================================
 * eigenvalues
 * ==================================================================== */

/* eigenvalues of the n-by-n matrix A (copied), LAPACK dgeev (balanced) */
static int eig_general(const double *A, ctrl_int n, ctrl_cplx *ev, ctrl_arena *ar)
{
    ctrl_lint ln = n, lwork, info = 0, one = 1;
    double *W, *wr, *wi, *work, dummy = 0.0;
    ctrl_int i;
    size_t mark = ctrl_arena_mark(ar);
    if (n == 0) return CTRL_OK;
    lwork = 8 * n + 64;
    W = ctrl_arena_doubles(ar, n * n);
    wr = ctrl_arena_doubles(ar, n);
    wi = ctrl_arena_doubles(ar, n);
    work = ctrl_arena_doubles(ar, lwork);
    if (!W || !wr || !wi || !work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memcpy(W, A, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dgeev)("N", "N", &ln, W, &ln, wr, wi, &dummy, &one, &dummy, &one,
                    work, &lwork, &info CTRL_SL2);
    if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    for (i = 0; i < n; ++i) { ev[i].re = wr[i]; ev[i].im = wi[i]; }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* finite generalized eigenvalues of (A, E) (both n-by-n, copied); writes
 * them to ev in LAPACK order and their count to *nf */
static int eig_pencil_finite(const double *A, const double *E, ctrl_int n, ctrl_cplx *ev,
                             ctrl_int *nf, ctrl_arena *ar)
{
    ctrl_lint ln = n, lwork, info = 0, one = 1;
    double *WA, *WE, *ar_, *ai_, *be, *work, dummy = 0.0, nrm = 0.0;
    ctrl_int i, m = 0;
    size_t mark = ctrl_arena_mark(ar);
    *nf = 0;
    if (n == 0) return CTRL_OK;
    lwork = 8 * n + 64;
    WA = ctrl_arena_doubles(ar, n * n);
    WE = ctrl_arena_doubles(ar, n * n);
    ar_ = ctrl_arena_doubles(ar, n);
    ai_ = ctrl_arena_doubles(ar, n);
    be = ctrl_arena_doubles(ar, n);
    work = ctrl_arena_doubles(ar, lwork);
    if (!WA || !WE || !ar_ || !ai_ || !be || !work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memcpy(WA, A, (size_t)(n * n) * sizeof(double));
    memcpy(WE, E, (size_t)(n * n) * sizeof(double));
    for (i = 0; i < n * n; ++i) {
        if (fabs(A[i]) > nrm) nrm = fabs(A[i]);
        if (fabs(E[i]) > nrm) nrm = fabs(E[i]);
    }
    CTRL_F77(dggev)("N", "N", &ln, WA, &ln, WE, &ln, ar_, ai_, be, &dummy, &one, &dummy,
                    &one, work, &lwork, &info CTRL_SL2);
    if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    for (i = 0; i < n; ++i) {
        double amag = fabs(ar_[i]) + fabs(ai_[i]);
        /* infinite eigenvalue: beta negligible relative to alpha */
        if (fabs(be[i]) <= 1e3 * DBL_EPSILON * (amag > nrm ? amag : nrm)) continue;
        ev[m].re = ar_[i] / be[i];
        ev[m].im = ai_[i] / be[i];
        ++m;
    }
    *nf = m;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * roots and tf -> zpk
 * ==================================================================== */

int ctrl_roots(const double *c, ctrl_int len, ctrl_cplx *r, ctrl_int *nr, ctrl_arena *ar)
{
    ctrl_int f = 0, tz = 0, m, i;
    double *Cm;
    size_t mark;
    int st;
    *nr = 0;
    while (f < len && c[f] == 0.0) ++f;
    if (f == len) return CTRL_OK;
    while (tz < len - f - 1 && c[len - 1 - tz] == 0.0) ++tz;
    m = len - f - tz - 1;
    if (m > 0) {
        mark = ctrl_arena_mark(ar);
        Cm = ctrl_arena_doubles(ar, m * m);
        if (!Cm) return CTRL_E_NOMEM;
        memset(Cm, 0, (size_t)(m * m) * sizeof(double));
        for (i = 0; i < m; ++i) Cm[0 + i * m] = -c[f + 1 + i] / c[f];
        for (i = 0; i + 1 < m; ++i) Cm[(i + 1) + i * m] = 1.0;
        st = eig_general(Cm, m, r, ar);
        ctrl_arena_release(ar, mark);
        if (st != CTRL_OK) return st;
    }
    for (i = 0; i < tz; ++i) { r[m + i].re = 0.0; r[m + i].im = 0.0; }
    *nr = m + tz;
    return CTRL_OK;
}

/* roots with the zero roots (from trailing zero coefficients) moved to the
 * front, as MATLAB's zpk(tf) returns them */
static int roots_zero_first(const double *c, ctrl_int len, ctrl_cplx *r, ctrl_int *nr,
                            ctrl_arena *ar)
{
    ctrl_int nz0 = 0, i;
    ctrl_cplx t;
    CTRL_TRY(ctrl_roots(c, len, r, nr, ar));
    while (nz0 < *nr && r[*nr - 1 - nz0].re == 0.0 && r[*nr - 1 - nz0].im == 0.0 &&
           c[len - 1 - nz0] == 0.0)
        ++nz0;
    /* rotate the last nz0 entries to the front */
    for (i = 0; i < nz0; ++i) {
        ctrl_int q;
        t = r[*nr - 1];
        for (q = *nr - 1; q > 0; --q) r[q] = r[q - 1];
        r[0] = t;
    }
    return CTRL_OK;
}

int ctrl_tf_to_zpk(ctrl_zpk *h, const ctrl_tf *g, ctrl_arena *ar)
{
    ctrl_int ne = g->ny * g->nu, e, tz = 0, tp = 0;
    ctrl_int *nz, *np, nr;
    ctrl_cplx *z, *p;
    double *k;
    for (e = 0; e < ne; ++e) { tz += g->len[e]; tp += g->len[e]; }
    h->ny = g->ny; h->nu = g->nu; h->Ts = g->Ts;
    h->nz = nz = ctrl_arena_ints(ar, ne);
    h->np = np = ctrl_arena_ints(ar, ne);
    h->zoff = ctrl_arena_ints(ar, ne);
    h->poff = ctrl_arena_ints(ar, ne);
    h->k = k = ctrl_arena_doubles(ar, ne);
    h->z = z = ctrl_arena_cplx(ar, tz);
    h->p = p = ctrl_arena_cplx(ar, tp);
    if (!nz || !np || !h->zoff || !h->poff || !k || !z || !p) return CTRL_E_NOMEM;
    tz = 0; tp = 0;
    for (e = 0; e < ne; ++e) {
        const double *num = g->num + g->off[e], *den = g->den + g->off[e];
        ctrl_int L = g->len[e], fn = 0, fd = 0;
        while (fn < L && num[fn] == 0.0) ++fn;
        while (fd < L && den[fd] == 0.0) ++fd;
        h->zoff[e] = tz; h->poff[e] = tp;
        if (fn == L) {
            /* zero entry: no zeros, gain 0, poles of the denominator */
            nz[e] = 0; k[e] = 0.0;
        } else {
            CTRL_TRY(roots_zero_first(num, L, z + tz, &nr, ar));
            nz[e] = nr;
            k[e] = num[fn] / den[fd];
        }
        CTRL_TRY(roots_zero_first(den, L, p + tp, &nr, ar));
        np[e] = nr;
        tz += nz[e]; tp += np[e];
    }
    return CTRL_OK;
}

/* ======================================================================
 * ss -> zpk / tf
 * ==================================================================== */

/* zeros, poles and gain of the SISO model s (structurally minimal) */
static int siso_zpk(const ctrl_ss *s, ctrl_cplx *z, ctrl_int *nz, ctrl_cplx *p, ctrl_int *np,
                    double *k, ctrl_arena *ar)
{
    ctrl_int n = s->nx, N = n + 1, i, j, r;
    double *M, *Nm;
    size_t mark;
    int st;
    *nz = 0; *np = 0;
    if (n == 0) { *k = s->D[0]; return CTRL_OK; }
    /* poles */
    if (s->E) {
        st = eig_pencil_finite(s->A, s->E, n, p, np, ar);
    } else {
        st = eig_general(s->A, n, p, ar);
        *np = n;
    }
    if (st != CTRL_OK) return st;
    /* zeros: finite generalized eigenvalues of ([A b; c d], [E 0; 0 0]) */
    mark = ctrl_arena_mark(ar);
    M = ctrl_arena_doubles(ar, N * N);
    Nm = ctrl_arena_doubles(ar, N * N);
    if (!M || !Nm) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memset(Nm, 0, (size_t)(N * N) * sizeof(double));
    for (j = 0; j < n; ++j) {
        for (i = 0; i < n; ++i) {
            M[i + j * N] = s->A[i + j * n];
            Nm[i + j * N] = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
        }
        M[n + j * N] = s->C[j];
    }
    for (i = 0; i < n; ++i) M[i + n * N] = s->B[i];
    M[n + n * N] = s->D[0];
    st = eig_pencil_finite(M, Nm, N, z, nz, ar);
    ctrl_arena_release(ar, mark);
    if (st != CTRL_OK) return st;
    /* gain */
    r = *np - *nz;
    if (!s->E && r >= 0) {
        if (r == 0) {
            *k = s->D[0];
        } else {
            /* first nonzero Markov parameter c A^(r-1) b */
            double *v, *w;
            mark = ctrl_arena_mark(ar);
            v = ctrl_arena_doubles(ar, n);
            w = ctrl_arena_doubles(ar, n);
            if (!v || !w) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
            memcpy(v, s->B, (size_t)n * sizeof(double));
            for (i = 1; i < r; ++i) {
                ctrl__gemm("N", "N", n, 1, n, 1.0, s->A, n, v, n, 0.0, w, n);
                memcpy(v, w, (size_t)n * sizeof(double));
            }
            *k = 0.0;
            for (i = 0; i < n; ++i) *k += s->C[i] * v[i];
            ctrl_arena_release(ar, mark);
        }
        if (*k != 0.0) return CTRL_OK;
    }
    /* by evaluation at a point away from poles and zeros */
    {
        double rad = 1.0;
        ctrl_cplx s0, H, num, den;
        for (i = 0; i < *np; ++i) { double m2 = hypot(p[i].re, p[i].im); if (m2 > rad) rad = m2; }
        for (i = 0; i < *nz; ++i) { double m2 = hypot(z[i].re, z[i].im); if (m2 > rad) rad = m2; }
        s0.re = 0.37 * rad + 0.5; s0.im = 1.9 * rad + 0.5;
        st = ctrl_ss_evalfr(&H, s, s0, ar);
        if (st != CTRL_OK) return st;
        num.re = H.re; num.im = H.im;
        den.re = 1.0; den.im = 0.0;
        for (i = 0; i < *np; ++i) {
            double a = s0.re - p[i].re, b = s0.im - p[i].im, re = num.re * a - num.im * b;
            num.im = num.re * b + num.im * a; num.re = re;
        }
        for (i = 0; i < *nz; ++i) {
            double a = s0.re - z[i].re, b = s0.im - z[i].im, re = den.re * a - den.im * b;
            den.im = den.re * b + den.im * a; den.re = re;
        }
        *k = (num.re * den.re + num.im * den.im) / (den.re * den.re + den.im * den.im);
    }
    if (*k == 0.0) { *nz = 0; }
    return CTRL_OK;
}

int ctrl_ss_to_zpk(ctrl_zpk *h, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int ne = s->ny * s->nu, cap = s->nx + 1, i, j, e, tz = 0, tp = 0;
    size_t mark;
    int st;
    h->ny = s->ny; h->nu = s->nu; h->Ts = s->Ts;
    h->nz = ctrl_arena_ints(ar, ne);
    h->np = ctrl_arena_ints(ar, ne);
    h->zoff = ctrl_arena_ints(ar, ne);
    h->poff = ctrl_arena_ints(ar, ne);
    h->k = ctrl_arena_doubles(ar, ne);
    h->z = ctrl_arena_cplx(ar, ne * cap);
    h->p = ctrl_arena_cplx(ar, ne * cap);
    if (!h->nz || !h->np || !h->zoff || !h->poff || !h->k || !h->z || !h->p) return CTRL_E_NOMEM;
    for (j = 0; j < s->nu; ++j)
        for (i = 0; i < s->ny; ++i) {
            ctrl_ss sub, red;
            ctrl_int nzv, npv;
            e = i + j * s->ny;
            h->zoff[e] = tz; h->poff[e] = tp;
            mark = ctrl_arena_mark(ar);
            st = ctrl_ss_subsys(&sub, s, 1, &i, 1, &j, ar);
            if (st == CTRL_OK) st = ctrl_ss_sminreal(&red, &sub, ar);
            if (st == CTRL_OK)
                st = siso_zpk(&red, h->z + tz, &nzv, h->p + tp, &npv, &h->k[e], ar);
            ctrl_arena_release(ar, mark);
            if (st != CTRL_OK) return st;
            h->nz[e] = nzv; h->np[e] = npv;
            tz += nzv; tp += npv;
        }
    return CTRL_OK;
}

int ctrl_ss_to_tf(ctrl_tf *g, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_zpk h;
    CTRL_TRY(ctrl_ss_to_zpk(&h, s, ar));
    return ctrl_zpk_to_tf(g, &h, ar);
}

/* shared with ctrl_analysis.c (see ctrl_internal.h) */
int ctrl__eig(const double *A, ctrl_int n, ctrl_cplx *ev, ctrl_arena *ar)
{
    return eig_general(A, n, ev, ar);
}

int ctrl__eig_pencil_finite(const double *A, const double *E, ctrl_int n, ctrl_cplx *ev,
                            ctrl_int *nf, ctrl_arena *ar)
{
    return eig_pencil_finite(A, E, n, ev, nf, ar);
}
