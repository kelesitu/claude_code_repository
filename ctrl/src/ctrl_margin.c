/*
 * ctrl_margin.c - gain crossings and stability margins:
 * getGainCrossover, bandwidth, allmargin (and margin, which picks from it).
 *
 * Gain crossings: sigma is a singular value of G at the frequency w exactly
 * when G v = g u, G^H u = g v. With x = (sE - A)\B v and the dual state y
 * this is a linear pencil in the variables (x, y, v, u):
 *
 *   continuous (s = jw):            discrete (z = e^{jwTs}):
 *   [A   0   B   0 ]     [E 0 0 0]   [A  0   B   0 ]     [E 0  0 0 ]
 *   [0  -A'  0  -C'] - s [0 E' 0 0]  [0  E'  0   0 ] - z [0 A' 0 C']
 *   [C   0   D  -gI]     [0 0 0 0]   [C  0   D  -gI]     [0 0  0 0 ]
 *   [0   B' -gI  D']     [0 0 0 0]   [0  B' -gI  D']     [0 0  0 0 ]
 *
 * No matrix is inverted (D'D - g^2 I may be singular), and descriptor and
 * improper models are covered. Eigenvalues on the imaginary axis (unit
 * circle) are candidates; a candidate is kept when sigma_max at its
 * frequency equals g (relative 1e-6), so MIMO models give the crossings of
 * the largest singular value, as getGainCrossover. Eigenvalues within the
 * merge tolerance form one cluster (a tangential touch is a double
 * eigenvalue); a frequency where several singular values tied with
 * sigma_max equal g (G = diag(h, h)) is listed once for each, as MATLAB
 * lists it (measured, round 11). MATLAB reports a
 * crossing at a tiny frequency (|eigenvalue|) when the gain at w = 0 equals
 * g; the same rule is used here.
 *
 * All singular values (ctrl_ss_gaincross_all, a ctrl extension): the same
 * clusters give every frequency where some singular value sigma_k equals
 * g: at the cluster's mean frequency the singular values within 1e-6 g of
 * g are the crossing ones, at most as many as the cluster has eigenvalues,
 * the closest first. Each is polished on its own sigma_k.
 *
 * Phase crossings (allmargin): G(jw) is real exactly when F(s) = G(s) -
 * G(-s) vanishes at s = jw; F has the realization (blkdiag(A, -A),
 * blkdiag(E, E), [B; B], [C, C], 0), and its finite zeros are the
 * generalized eigenvalues of ([A_F B_F; C_F 0], [E_F 0; 0 0]). Discrete
 * models are mapped with the bilinear transform z = (1 + s)/(1 - s) first
 * (w_d = 2 atan(w_c)/Ts). The limits w -> 0 and w -> Inf (Nyquist) are
 * taken from the zeros, poles and gain: with z0 zeros and p0 poles at s = 0
 * the phase tends to angle(c) + 90 (z0 - p0), and to angle(k) - 90 r with
 * relative degree r at infinity; a limit at -180 (mod 360) gives a gain
 * margin there (1/|G|, 0 or Inf), as MATLAB lists them.
 *
 * MATLAB's own margins are accurate to about 1e-4 .. 1e-8 only (they are
 * refined to a tolerance); the values here are exact up to rounding.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

#define PI_ 3.14159265358979323846
#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

static double nan_val(void)
{
    volatile double z = 0.0;
    return z / z;
}

static double sample_time(const ctrl_ss *s)
{
    return s->Ts > 0.0 ? s->Ts : 1.0;
}

/* G at frequency w (continuous s = jw, discrete z = e^{jwTs}); a pole
 * gives Inf entries (CTRL_OK) */
static int resp_at(ctrl_cplx *H, const ctrl_ss *s, double w, ctrl_arena *ar)
{
    ctrl_cplx z;
    int st;
    if (s->Ts == 0.0) {
        z.re = 0.0;
        z.im = w;
    } else {
        double t = sample_time(s);
        z.re = cos(w * t);
        z.im = sin(w * t);
    }
    st = ctrl_ss_evalfr(H, s, z, ar);
    return st == CTRL_E_SINGULAR ? CTRL_OK : st;
}

/* all singular values at w (descending; HUGE_VAL at a pole) into
 * sv[0..min(ny, nu)-1] */
static int sv_all(double *sv, const ctrl_ss *s, double w, ctrl_arena *ar)
{
    ctrl_int ns = s->ny < s->nu ? s->ny : s->nu, i;
    int st;
    if (ns == 0) return CTRL_OK;
    st = ctrl_ss_sigma(sv, s, 1, &w, 0, ar);
    if (st && st != CTRL_E_SINGULAR) return st;
    if (st == CTRL_E_SINGULAR)
        for (i = 0; i < ns; ++i) sv[i] = HUGE_VAL;
    return CTRL_OK;
}

/* singular value k (0: the largest) at w */
static int sv_at(double *g, const ctrl_ss *s, double w, ctrl_int k, ctrl_arena *ar)
{
    ctrl_int ns = s->ny < s->nu ? s->ny : s->nu;
    double *sv;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *g = 0.0;
    if (ns == 0) return CTRL_OK;
    sv = ctrl_arena_doubles(ar, ns);
    if (!sv) FAIL(CTRL_E_NOMEM);
    st = sv_all(sv, s, w, ar);
    if (st) FAIL(st);
    *g = sv[k];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static double max_abs(ctrl_int n, const double *X)
{
    double m = 0.0;
    ctrl_int i;
    for (i = 0; i < n; ++i)
        if (fabs(X[i]) > m) m = fabs(X[i]);
    return m;
}

static void sort_asc(double *w, ctrl_int n)
{
    ctrl_int i, j;
    for (i = 1; i < n; ++i) {
        double t = w[i];
        j = i - 1;
        while (j >= 0 && w[j] > t) { w[j + 1] = w[j]; --j; }
        w[j + 1] = t;
    }
}

/* ======================================================================
 * gain crossings
 * ==================================================================== */

/* secant steps on sigma_k(w) - g (k = 0: sigma_max) from the eigenvalue
 * estimate w (the eigenvalues of the pencil lose accuracy when it is badly
 * scaled); a step is kept only while it reduces the residual and stays
 * within 1e-6 */
static int polish(double *w, double gw, const ctrl_ss *s, double g, double wmax,
                  ctrl_int k, ctrl_arena *ar)
{
    double w0 = *w, f0 = gw - g, w1, f1, g1;
    int it, st;
    if (w0 <= 0.0 || f0 == 0.0) return CTRL_OK;
    w1 = w0 * (1.0 + 1e-8);
    if (w1 > wmax) w1 = w0 * (1.0 - 1e-8);
    st = sv_at(&g1, s, w1, k, ar);
    if (st) return st;
    f1 = g1 - g;
    for (it = 0; it < 6; ++it) {
        double wn, gn, fn;
        if (f1 == f0) break;
        wn = w1 - f1 * (w1 - w0) / (f1 - f0);
        if (!(fabs(wn - *w) <= 1e-6 * *w) || wn > wmax) break;
        st = sv_at(&gn, s, wn, k, ar);
        if (st) return st;
        fn = gn - g;
        w0 = w1; f0 = f1;
        w1 = wn; f1 = fn;
        if (fabs(fn) < fabs(gw - g)) { *w = wn; gw = gn; }
        if (fn == 0.0 || fabs(w1 - w0) <= 4.0 * DBL_EPSILON * w1) break;
    }
    return CTRL_OK;
}

/* sort the pairs (wc, ks) by frequency, then index */
static void sort_pairs(double *w, ctrl_int *k, ctrl_int n)
{
    ctrl_int i, j;
    for (i = 1; i < n; ++i) {
        double t = w[i];
        ctrl_int u = k[i];
        j = i - 1;
        while (j >= 0 && (w[j] > t || (w[j] == t && k[j] > u))) {
            w[j + 1] = w[j];
            k[j + 1] = k[j];
            --j;
        }
        w[j + 1] = t;
        k[j + 1] = u;
    }
}

/* ks == NULL: the crossings of sigma_max (getGainCrossover); otherwise
 * those of every singular value, ks[i] its 1-based index */
static int gaincross(double *wc, ctrl_int *ks, ctrl_int *nc, const ctrl_ss *s, double g,
                     ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, N = 2 * n + m + p, i, j, nf, k = 0, q;
    ctrl_int ns = m < p ? m : p, nw = 0;
    double *M, *Nm, *cw, *sv, ts = sample_time(s), sc, tola, wmax;
    ctrl_cplx *ev;
    int disc = s->Ts != 0.0, st;
    size_t mark = ctrl_arena_mark(ar);
    *nc = 0;
    if (n == 0 || m == 0 || p == 0 || !(g > 0.0)) return CTRL_OK;
    M = ctrl_arena_doubles(ar, N * N);
    Nm = ctrl_arena_doubles(ar, N * N);
    ev = ctrl_arena_cplx(ar, N);
    cw = ctrl_arena_doubles(ar, N);
    sv = ctrl_arena_doubles(ar, ns);
    if (!M || !Nm || !ev || !cw || !sv) FAIL(CTRL_E_NOMEM);
    wmax = disc ? PI_ / ts : HUGE_VAL;
    memset(M, 0, (size_t)(N * N) * sizeof(double));
    memset(Nm, 0, (size_t)(N * N) * sizeof(double));
    /* columns: x 0.., y n.., v 2n.., u 2n+m..; rows: 0.., n.., 2n (p), 2n+p (m) */
#define MM(r, c) M[(r) + (c) * N]
#define NN(r, c) Nm[(r) + (c) * N]
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double e = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
            double et = s->E ? s->E[j + i * n] : (i == j ? 1.0 : 0.0);
            MM(i, j) = s->A[i + j * n];
            NN(i, j) = e;
            if (!disc) {
                MM(n + i, n + j) = -s->A[j + i * n];
                NN(n + i, n + j) = et;
            } else {
                MM(n + i, n + j) = et;
                NN(n + i, n + j) = s->A[j + i * n];
            }
        }
    for (j = 0; j < m; ++j)
        for (i = 0; i < n; ++i) {
            MM(i, 2 * n + j) = s->B[i + j * n];              /* B in row 1 */
            MM(2 * n + p + j, n + i) = s->B[i + j * n];      /* B' in row 4 */
        }
    for (j = 0; j < n; ++j)
        for (i = 0; i < p; ++i) {
            MM(2 * n + i, j) = s->C[i + j * p];              /* C in row 3 */
            if (!disc) MM(n + j, 2 * n + m + i) = -s->C[i + j * p];   /* -C' */
            else NN(n + j, 2 * n + m + i) = s->C[i + j * p];          /* C' */
        }
    for (j = 0; j < m; ++j)
        for (i = 0; i < p; ++i) {
            MM(2 * n + i, 2 * n + j) = s->D[i + j * p];      /* D in row 3 */
            MM(2 * n + p + j, 2 * n + m + i) = s->D[i + j * p];   /* D' in row 4 */
        }
    for (i = 0; i < p; ++i) MM(2 * n + i, 2 * n + m + i) = -g;
    for (j = 0; j < m; ++j) MM(2 * n + p + j, 2 * n + j) = -g;
#undef MM
#undef NN
    sc = max_abs(n * n, s->A);
    if (s->E) {
        double es = max_abs(n * n, s->E);
        if (es > 0.0) sc /= es;
    }
    if (sc < 1.0) sc = 1.0;
    tola = disc ? 1e-6 : 1e-6 * sc;
    st = ctrl__eig_pencil_finite(M, Nm, N, ev, &nf, ar);
    if (st) FAIL(st);
    for (q = 0; q < nf; ++q) {
        double re = ev[q].re, im = ev[q].im, mag = hypot(re, im), w;
        if (im < 0.0) continue;
        if (!disc) {
            if (fabs(re) > 1e-6 * mag + tola) continue;
            w = mag;
        } else {
            double lr = log(mag), th = atan2(im, re);
            if (!(mag > 0.0) || fabs(lr) > 1e-6) continue;
            w = hypot(lr, th) / ts;
            if (w > PI_ / ts) w = PI_ / ts;
        }
        cw[nw++] = w;
    }
    /* clusters of axis eigenvalues (within the merge tolerance): at the
     * cluster's mean frequency the singular values equal to g, at most one
     * per eigenvalue, the closest first. getGainCrossover keeps those tied
     * with sigma_max (a frequency where two singular values equal g, as for
     * diag(h, h), is listed twice, as MATLAB lists it) */
    {
        double tw = disc ? 1e-6 / ts : tola;
        ctrl_int r, t;
        sort_asc(cw, nw);
        for (q = 0; q < nw; q = r) {
            double wm = 0.0, s1;
            for (r = q; r < nw && cw[r] - cw[q] <= 1e-6 * cw[r] + tw; ++r) wm += cw[r];
            wm /= (double)(r - q);
            if (wm > wmax) wm = wmax;
            st = sv_all(sv, s, wm, ar);
            if (st) FAIL(st);
            s1 = sv[0];
            if (!ks) {
                double w = wm;
                ctrl_int nt = 0;
                if (!(fabs(s1 - g) <= 1e-6 * g)) continue;
                for (i = 0; i < ns && nt < r - q; ++i)
                    if (fabs(sv[i] - g) <= 1e-6 * g && fabs(sv[i] - s1) <= 1e-6 * g) ++nt;
                st = polish(&w, s1, s, g, wmax, 0, ar);
                if (st) FAIL(st);
                for (t = 0; t < nt; ++t) wc[k++] = w;
                continue;
            }
            for (t = q; t < r; ++t) {
                ctrl_int kb = -1;
                double db = HUGE_VAL, w = wm;
                for (i = 0; i < ns; ++i) {
                    double d = fabs(sv[i] - g);
                    if (d <= 1e-6 * g && d < db) {
                        db = d;
                        kb = i;
                    }
                }
                if (kb < 0) break;
                st = polish(&w, sv[kb], s, g, wmax, kb, ar);
                if (st) FAIL(st);
                wc[k] = w;
                ks[k++] = kb + 1;
                sv[kb] = HUGE_VAL;          /* taken */
            }
        }
        if (ks) sort_pairs(wc, ks, k);
        else sort_asc(wc, k);
    }
    *nc = k;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_gaincross(double *wc, ctrl_int *nc, const ctrl_ss *s, double g, ctrl_arena *ar)
{
    return gaincross(wc, NULL, nc, s, g, ar);
}

int ctrl_ss_gaincross_all(double *wc, ctrl_int *ks, ctrl_int *nc, const ctrl_ss *s, double g,
                          ctrl_arena *ar)
{
    return gaincross(wc, ks, nc, s, g, ar);
}

int ctrl_ss_bandwidth(double *fb, const ctrl_ss *s, double drop, ctrl_arena *ar)
{
    double dc, thr, *wc;
    ctrl_int nc;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (s->ny != 1 || s->nu != 1) return CTRL_E_DIM;
    CTRL_TRY(ctrl_ss_dcgain(&dc, s, ar));
    dc = fabs(dc);
    if (!(dc < HUGE_VAL)) {
        *fb = nan_val();
        return CTRL_OK;
    }
    if (dc == 0.0) {                 /* MATLAB: Inf for a zero DC gain */
        *fb = HUGE_VAL;
        return CTRL_OK;
    }
    thr = dc * pow(10.0, drop / 20.0);
    wc = ctrl_arena_doubles(ar, 2 * s->nx + 2);
    if (!wc) FAIL(CTRL_E_NOMEM);
    st = ctrl_ss_gaincross(wc, &nc, s, thr, ar);
    if (st) FAIL(st);
    *fb = nc > 0 ? wc[0] : HUGE_VAL;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * margins
 * ==================================================================== */

/* loop k of the square model s, the other loops closed with unity
 * negative feedback (u_o = -y_o); E is shared */
static int close_others(ctrl_ss *L, const ctrl_ss *s, ctrl_int k, ctrl_arena *ar)
{
    ctrl_int n = s->nx, q = s->ny, no = q - 1, i, j, r, c;
    ctrl_int *idx;
    double *Mo, *X, *A, *B, *C, *D;
    int st;
    if (q == 1) { *L = *s; return CTRL_OK; }
    idx = ctrl_arena_ints(ar, no);
    Mo = ctrl_arena_doubles(ar, no * no);
    X = ctrl_arena_doubles(ar, no * (n + 1));
    A = ctrl_arena_doubles(ar, n * n + 1);
    B = ctrl_arena_doubles(ar, n + 1);
    C = ctrl_arena_doubles(ar, n + 1);
    D = ctrl_arena_doubles(ar, 1);
    if (!idx || !Mo || !X || !A || !B || !C || !D) return CTRL_E_NOMEM;
    for (i = 0, r = 0; i < q; ++i)
        if (i != k) idx[r++] = i;
    /* Mo = I + D_oo, X = Mo \ [C_o, D_ok] */
    for (c = 0; c < no; ++c)
        for (r = 0; r < no; ++r)
            Mo[r + c * no] = s->D[idx[r] + idx[c] * q] + (r == c ? 1.0 : 0.0);
    for (r = 0; r < no; ++r) {
        for (j = 0; j < n; ++j) X[r + j * no] = s->C[idx[r] + j * q];
        X[r + n * no] = s->D[idx[r] + k * q];
    }
    st = ctrl__solve(no, n + 1, Mo, no, X, no, ar);
    if (st) return st;
    /* A_L = A - B_o X_x, B_L = B_k - B_o X_d, C_L = C_k - D_ko X_x,
     * D_L = D_kk - D_ko X_d */
    memcpy(A, s->A, (size_t)(n * n) * sizeof(double));
    for (i = 0; i < n; ++i) B[i] = s->B[i + k * n];
    for (j = 0; j < n; ++j) C[j] = s->C[k + j * q];
    D[0] = s->D[k + k * q];
    for (r = 0; r < no; ++r) {
        const double *bo = s->B + idx[r] * n;
        double dko = s->D[k + idx[r] * q];
        for (j = 0; j < n; ++j) {
            double x = X[r + j * no];
            for (i = 0; i < n; ++i) A[i + j * n] -= bo[i] * x;
            C[j] -= dko * x;
        }
        for (i = 0; i < n; ++i) B[i] -= bo[i] * X[r + n * no];
        D[0] -= dko * X[r + n * no];
    }
    *L = *s;
    L->ny = 1;
    L->nu = 1;
    L->A = A;
    L->B = B;
    L->C = C;
    L->D = D;
    return CTRL_OK;
}

/* *stable: closed loop feedback(s, I) (s square), or with one extra sample
 * of delay in the loop (delay = 1, SISO discrete) */
static int closed_stable(int *stable, const ctrl_ss *s, int delay, ctrl_arena *ar)
{
    ctrl_int n = s->nx, q = s->ny, N = n + (delay ? 1 : 0), i, j;
    double *A, *E = NULL, *Mq, *X;
    ctrl_ss c;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *stable = 0;
    A = ctrl_arena_doubles(ar, N * N + 1);
    if (!A) FAIL(CTRL_E_NOMEM);
    memset(&c, 0, sizeof(c));
    if (delay) {
        /* [A B; -C -D], E = blkdiag(E, 1) */
        for (j = 0; j < n; ++j) {
            for (i = 0; i < n; ++i) A[i + j * N] = s->A[i + j * n];
            A[n + j * N] = -s->C[j];
        }
        for (i = 0; i < n; ++i) A[i + n * N] = s->B[i];
        A[n + n * N] = -s->D[0];
        if (s->E) {
            E = ctrl_arena_doubles(ar, N * N);
            if (!E) FAIL(CTRL_E_NOMEM);
            memset(E, 0, (size_t)(N * N) * sizeof(double));
            for (j = 0; j < n; ++j)
                for (i = 0; i < n; ++i) E[i + j * N] = s->E[i + j * n];
            E[n + n * N] = 1.0;
        }
    } else {
        /* A - B (I + D) \ C */
        Mq = ctrl_arena_doubles(ar, q * q + 1);
        X = ctrl_arena_doubles(ar, q * n + 1);
        if (!Mq || !X) FAIL(CTRL_E_NOMEM);
        for (j = 0; j < q; ++j)
            for (i = 0; i < q; ++i) Mq[i + j * q] = s->D[i + j * q] + (i == j ? 1.0 : 0.0);
        ctrl__mcopy(q, n, s->C, q, X, q);
        st = ctrl__solve(q, n, Mq, q, X, q, ar);
        if (st == CTRL_E_SINGULAR) { ctrl_arena_release(ar, mark); return CTRL_OK; }
        if (st) FAIL(st);
        memcpy(A, s->A, (size_t)(n * n) * sizeof(double));
        ctrl__gemm("N", "N", n, n, q, -1.0, s->B, n, X, q, 1.0, A, n);
        E = s->E;
    }
    c.nx = N;
    c.A = A;
    c.E = E;
    c.Ts = s->Ts;
    st = ctrl_ss_isstable(stable, &c, ar);
    if (st) FAIL(st);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* phase in units of 90 degrees, reduced to 0..3 */
static int quarter(int k)
{
    return ((k % 4) + 4) % 4;
}

/* product prod(-r) over the roots with |r| > t0 (conjugate pairs give a
 * real product) */
static ctrl_cplx neg_prod(const ctrl_cplx *r, ctrl_int n, double t0, ctrl_int *n0)
{
    ctrl_cplx v;
    ctrl_int i;
    v.re = 1.0;
    v.im = 0.0;
    *n0 = 0;
    for (i = 0; i < n; ++i) {
        double a, b;
        if (hypot(r[i].re, r[i].im) <= t0) { ++*n0; continue; }
        a = v.re * (-r[i].re) - v.im * (-r[i].im);
        b = v.re * (-r[i].im) + v.im * (-r[i].re);
        v.re = a;
        v.im = b;
    }
    return v;
}

int ctrl_ss_allmargin(ctrl_margins *mg, const ctrl_ss *s, ctrl_int loop, ctrl_arena *ar)
{
    ctrl_int n = s->nx, cap = 2 * n + 4, i, nf, nc, z0, p0, r;
    ctrl_ss L, Hc;
    ctrl_zpk h;
    double ts = sample_time(s), t0, rs, *wc, K, hinf;
    ctrl_cplx *ev, cz, cp, H;
    int disc = s->Ts != 0.0, st, stable_full, onaxis;
    size_t mark;
    if (s->ny != s->nu || s->ny < 1) return CTRL_E_DIM;
    if (loop < 0 || loop >= s->ny) return CTRL_E_ARG;
    memset(mg, 0, sizeof(*mg));
    mg->gm = ctrl_arena_doubles(ar, cap);
    mg->wgm = ctrl_arena_doubles(ar, cap);
    mg->pm = ctrl_arena_doubles(ar, cap);
    mg->wpm = ctrl_arena_doubles(ar, cap);
    mg->dm = ctrl_arena_doubles(ar, cap);
    mg->wdm = ctrl_arena_doubles(ar, cap);
    if (!mg->gm || !mg->wgm || !mg->pm || !mg->wpm || !mg->dm || !mg->wdm) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    st = closed_stable(&stable_full, s, 0, ar);
    if (st) FAIL(st);
    mg->stable = stable_full;
    st = close_others(&L, s, loop, ar);
    if (st) FAIL(st);

    /* ---- continuous-time model for the phase crossings and limits */
    if (disc) {
        double wax;
        st = ctrl__to_continuous(&Hc, &onaxis, &wax, &L, ar);
        if (st) FAIL(st);
        if (Hc.Ts != 0.0) FAIL(CTRL_E_NOTIMPL);     /* pole at z = -1 */
    } else {
        Hc = L;
    }
    st = ctrl_ss_to_zpk(&h, &Hc, ar);
    if (st) FAIL(st);
    K = h.k[0];
    rs = 1.0;
    for (i = 0; i < h.nz[0]; ++i)
        if (hypot(h.z[i].re, h.z[i].im) > rs) rs = hypot(h.z[i].re, h.z[i].im);
    for (i = 0; i < h.np[0]; ++i)
        if (hypot(h.p[i].re, h.p[i].im) > rs) rs = hypot(h.p[i].re, h.p[i].im);
    t0 = 1e-7 * rs;

    /* ---- gain margins: limit at w = 0 */
    if (K != 0.0) {
        double c0;
        cz = neg_prod(h.z, h.nz[0], t0, &z0);
        cp = neg_prod(h.p, h.np[0], t0, &p0);
        c0 = K * (cz.re * cp.re + cz.im * cp.im) / (cp.re * cp.re + cp.im * cp.im);
        if (quarter((c0 < 0.0 ? 2 : 0) + (int)(z0 - p0)) == 2) {
            mg->wgm[mg->ngm] = 0.0;
            mg->gm[mg->ngm++] = p0 > z0 ? 0.0 : (z0 > p0 ? HUGE_VAL : 1.0 / fabs(c0));
        }
    }
    /* phase crossings: finite zeros of G(s) - G(-s) on the imaginary axis */
    if (Hc.nx > 0) {
        ctrl_int m2 = 2 * Hc.nx, N = m2 + 1, j, k0 = mg->ngm;
        double *M = ctrl_arena_doubles(ar, N * N), *Nm = ctrl_arena_doubles(ar, N * N);
        ev = ctrl_arena_cplx(ar, N);
        if (!M || !Nm || !ev) FAIL(CTRL_E_NOMEM);
        memset(M, 0, (size_t)(N * N) * sizeof(double));
        memset(Nm, 0, (size_t)(N * N) * sizeof(double));
        for (j = 0; j < Hc.nx; ++j) {
            for (i = 0; i < Hc.nx; ++i) {
                double a = Hc.A[i + j * Hc.nx];
                double e = Hc.E ? Hc.E[i + j * Hc.nx] : (i == j ? 1.0 : 0.0);
                M[i + j * N] = a;
                M[(Hc.nx + i) + (Hc.nx + j) * N] = -a;
                Nm[i + j * N] = e;
                Nm[(Hc.nx + i) + (Hc.nx + j) * N] = e;
            }
            M[m2 + j * N] = Hc.C[j];
            M[m2 + (Hc.nx + j) * N] = Hc.C[j];
            M[j + m2 * N] = Hc.B[j];
            M[(Hc.nx + j) + m2 * N] = Hc.B[j];
        }
        st = ctrl__eig_pencil_finite(M, Nm, N, ev, &nf, ar);
        if (st) FAIL(st);
        for (i = 0; i < nf; ++i) {
            double re = ev[i].re, im = ev[i].im, mag = hypot(re, im), w, ah;
            if (im < 0.0 || mag <= t0 || fabs(re) > 1e-6 * mag) continue;
            w = disc ? 2.0 * atan(mag) / ts : mag;
            st = resp_at(&H, &L, w, ar);
            if (st) FAIL(st);
            ah = hypot(H.re, H.im);
            if (!(ah < HUGE_VAL) || !(H.re < 0.0) || fabs(H.im) > 1e-6 * ah) continue;
            for (j = k0; j < mg->ngm; ++j)
                if (fabs(mg->wgm[j] - w) <= 1e-8 * w) break;
            if (j < mg->ngm) continue;
            mg->wgm[mg->ngm] = w;
            mg->gm[mg->ngm++] = 1.0 / ah;
        }
        /* sort the crossings by frequency (with their margins) */
        for (i = k0 + 1; i < mg->ngm; ++i) {
            double tw = mg->wgm[i], tg = mg->gm[i];
            j = i - 1;
            while (j >= k0 && mg->wgm[j] > tw) {
                mg->wgm[j + 1] = mg->wgm[j];
                mg->gm[j + 1] = mg->gm[j];
                --j;
            }
            mg->wgm[j + 1] = tw;
            mg->gm[j + 1] = tg;
        }
    }
    /* limit at w = Inf (discrete: the Nyquist frequency) */
    if (K != 0.0) {
        r = h.np[0] - h.nz[0];
        if (quarter((K < 0.0 ? 2 : 0) - (int)r) == 2) {
            mg->wgm[mg->ngm] = disc ? PI_ / ts : HUGE_VAL;
            mg->gm[mg->ngm++] = r > 0 ? HUGE_VAL : (r < 0 ? 0.0 : 1.0 / fabs(K));
        }
    }

    /* ---- phase and delay margins at the gain crossovers */
    wc = ctrl_arena_doubles(ar, cap);
    if (!wc) FAIL(CTRL_E_NOMEM);
    st = ctrl_ss_gaincross(wc, &nc, &L, 1.0, ar);
    if (st) FAIL(st);
    for (i = 0; i < nc && mg->npm < cap - 1; ++i) {
        double ph, pm, lag;
        if (wc[i] > 0.0 && wc[i] < 1e-6) {
            /* |G(0)| = 1: the crossing found at a rounding-level frequency
             * is w = 0 (MATLAB lists it there, PM -180, DM Inf) */
            ctrl_cplx H0;
            st = resp_at(&H0, &L, 0.0, ar);
            if (st) FAIL(st);
            if (fabs(hypot(H0.re, H0.im) - 1.0) <= 1e-9) wc[i] = 0.0;
        }
        st = resp_at(&H, &L, wc[i], ar);
        if (st) FAIL(st);
        /* the response of a real model is real at w = 0 and at Nyquist:
         * a rounding-level imaginary part would turn PM = -180 into 180 */
        if (wc[i] == 0.0 || (disc && wc[i] >= PI_ / ts * (1.0 - 1e-12))) H.im = 0.0;
        ph = atan2(H.im, H.re) * 180.0 / PI_;
        pm = fmod(ph + 360.0, 360.0) - 180.0;
        lag = (pm >= 0.0 ? pm : pm + 360.0) * PI_ / 180.0;
        mg->wpm[mg->npm] = wc[i];
        mg->pm[mg->npm++] = pm;
        mg->wdm[mg->ndm] = wc[i];
        mg->dm[mg->ndm++] = wc[i] > 0.0 ? lag / wc[i] / (disc ? ts : 1.0) : HUGE_VAL;
    }
    /* |G(Inf)| > 1: any delay destabilizes (MATLAB: 0 at w = Inf, also for
     * discrete models, where G(Inf) is the feedthrough) */
    if (disc) {
        ctrl_zpk hd;
        st = ctrl_ss_to_zpk(&hd, &L, ar);
        if (st) FAIL(st);
        r = hd.np[0] - hd.nz[0];
        hinf = r < 0 ? HUGE_VAL : (r == 0 ? fabs(hd.k[0]) : 0.0);
    } else {
        r = h.np[0] - h.nz[0];
        hinf = r < 0 ? HUGE_VAL : (r == 0 ? fabs(K) : 0.0);
    }
    if (hinf > 1.0 && stable_full) {
        /* only for a stable closed loop (probe: no entry when unstable) */
        mg->wdm[mg->ndm] = HUGE_VAL;
        mg->dm[mg->ndm++] = 0.0;
    } else if (disc && stable_full) {
        /* MATLAB adds one sample at the Nyquist frequency when a delay of
         * one sample destabilizes the loop */
        int st1;
        st = closed_stable(&st1, &L, 1, ar);
        if (st) FAIL(st);
        if (!st1) {
            mg->wdm[mg->ndm] = PI_ / ts;
            mg->dm[mg->ndm++] = 1.0;
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
