/*
 * ctrl_hinf.c - peak gain of the frequency response (L-infinity norm):
 * norm(sys, Inf), getPeakGain.
 *
 * Bruinsma & Steinbuch (Systems & Control Letters 14, 1990): gamma is a
 * singular value of G(jw) exactly when jw is an eigenvalue of the
 * Hamiltonian H(gamma). Starting from a lower bound, the algorithm tests
 * gamma = (1 + 2 tol) * lower bound; the imaginary eigenvalues bound the
 * frequency intervals where sigma_max > gamma, and their midpoints give a
 * new lower bound. It stops when H(gamma) has no imaginary eigenvalue.
 * The peak frequency is then polished by a golden-section search.
 * Discrete models are mapped to continuous time with the bilinear
 * transform z = (1 + s)/(1 - s), which keeps the gain (w_d = 2 atan(w_c)/Ts).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

/* largest singular value of the n-by-m real matrix X */
static int smax_real(double *g, ctrl_int r, ctrl_int c, const double *X, ctrl_arena *ar)
{
    ctrl_lint lr = r, lc = c, one = 1, lwork = 5 * (r + c) + 64, info = 0;
    ctrl_int ns = r < c ? r : c;
    double *W, *S, *work, dummy = 0.0;
    size_t mark = ctrl_arena_mark(ar);
    *g = 0.0;
    if (ns == 0) return CTRL_OK;
    W = ctrl_arena_doubles(ar, r * c);
    S = ctrl_arena_doubles(ar, ns);
    work = ctrl_arena_doubles(ar, lwork);
    if (!W || !S || !work) FAIL(CTRL_E_NOMEM);
    memcpy(W, X, (size_t)(r * c) * sizeof(double));
    CTRL_F77(dgesvd)("N", "N", &lr, &lc, W, &lr, S, &dummy, &one, &dummy, &one, work, &lwork,
                     &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    *g = S[0];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* sigma_max(G(jw)) of the continuous explicit model s; w = Inf gives D */
static int smax_at(double *g, const ctrl_ss *s, double w, ctrl_arena *ar)
{
    ctrl_int ns = s->ny < s->nu ? s->ny : s->nu;
    double *sv;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (w == HUGE_VAL || s->nx == 0) return smax_real(g, s->ny, s->nu, s->D, ar);
    *g = 0.0;
    if (ns == 0) return CTRL_OK;
    sv = ctrl_arena_doubles(ar, ns);
    if (!sv) FAIL(CTRL_E_NOMEM);
    st = ctrl_ss_sigma(sv, s, 1, &w, 0, ar);
    if (st) FAIL(st);
    *g = sv[0];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* frequencies w >= 0 where jw is an eigenvalue of H(g) (sorted ascending);
 * s continuous and explicit, wl: room for 2 nx. CTRL_E_SINGULAR when g is
 * a singular value of D (ctrl_internal.h) */
int ctrl__ham_imag(double *wl, ctrl_int *nw, const ctrl_ss *s, double g, ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, N = 2 * n, i, j;
    double *R, *Sm, *RB, *RDC, *SC, *H, g2 = g * g, hn = 0.0;
    ctrl_cplx *ev;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *nw = 0;
    if (n == 0) return CTRL_OK;
    R = ctrl_arena_doubles(ar, m * m + 1);
    Sm = ctrl_arena_doubles(ar, p * p + 1);
    RB = ctrl_arena_doubles(ar, m * n + 1);      /* R \ B'      (m-by-n) */
    RDC = ctrl_arena_doubles(ar, m * n + 1);     /* R \ (D' C)  (m-by-n) */
    SC = ctrl_arena_doubles(ar, p * n + 1);      /* S \ C       (p-by-n) */
    H = ctrl_arena_doubles(ar, N * N);
    ev = ctrl_arena_cplx(ar, N);
    if (!R || !Sm || !RB || !RDC || !SC || !H || !ev) FAIL(CTRL_E_NOMEM);
    /* R = D'D - g^2 I, S = DD' - g^2 I */
    if (m > 0) {
        if (p > 0) ctrl__gemm("T", "N", m, m, p, 1.0, s->D, p, s->D, p, 0.0, R, m);
        else ctrl__mzero(m, m, R, m);
        for (i = 0; i < m; ++i) R[i + i * m] -= g2;
        for (j = 0; j < n; ++j)
            for (i = 0; i < m; ++i) RB[i + j * m] = s->B[j + i * n];
        if (p > 0) ctrl__gemm("T", "N", m, n, p, 1.0, s->D, p, s->C, p, 0.0, RDC, m);
        else ctrl__mzero(m, n, RDC, m);
        {
            double *R2 = ctrl_arena_doubles(ar, m * m);
            if (!R2) FAIL(CTRL_E_NOMEM);
            memcpy(R2, R, (size_t)(m * m) * sizeof(double));
            st = ctrl__solve(m, n, R, m, RB, m, ar);
            if (!st) st = ctrl__solve(m, n, R2, m, RDC, m, ar);
            if (st) FAIL(st);
        }
    }
    if (p > 0) {
        if (m > 0) ctrl__gemm("N", "T", p, p, m, 1.0, s->D, p, s->D, p, 0.0, Sm, p);
        else ctrl__mzero(p, p, Sm, p);
        for (i = 0; i < p; ++i) Sm[i + i * p] -= g2;
        memcpy(SC, s->C, (size_t)(p * n) * sizeof(double));
        st = ctrl__solve(p, n, Sm, p, SC, p, ar);
        if (st) FAIL(st);
    }
    /* H = [A - B R\D'C, -g B (R\B'); g C' (S\C), -A' + C'D (R\B')] */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            H[i + j * N] = s->A[i + j * n];
            H[(n + i) + (n + j) * N] = -s->A[j + i * n];
            H[i + (n + j) * N] = 0.0;
            H[(n + i) + j * N] = 0.0;
        }
    if (m > 0) {
        ctrl__gemm("N", "N", n, n, m, -1.0, s->B, n, RDC, m, 1.0, H, N);
        ctrl__gemm("N", "N", n, n, m, -g, s->B, n, RB, m, 1.0, H + n * N, N);
        if (p > 0) {
            double *CD = ctrl_arena_doubles(ar, n * m);   /* C'D (n-by-m) */
            if (!CD) FAIL(CTRL_E_NOMEM);
            ctrl__gemm("T", "N", n, m, p, 1.0, s->C, p, s->D, p, 0.0, CD, n);
            ctrl__gemm("N", "N", n, n, m, 1.0, CD, n, RB, m, 1.0, H + n + n * N, N);
        }
    }
    if (p > 0) ctrl__gemm("T", "N", n, n, p, g, s->C, p, SC, p, 1.0, H + n, N);
    for (j = 0; j < N; ++j) {
        double c = 0.0;
        for (i = 0; i < N; ++i) c += fabs(H[i + j * N]);
        if (c > hn) hn = c;
    }
    st = ctrl__eig(H, N, ev, ar);
    if (st) FAIL(st);
    for (i = 0; i < N; ++i) {
        double mag = hypot(ev[i].re, ev[i].im);
        if (ev[i].im >= 0.0 && fabs(ev[i].re) <= 1e-8 * (mag + 1e-6 * hn))
            wl[(*nw)++] = ev[i].im;
    }
    for (i = 1; i < *nw; ++i) {                 /* insertion sort */
        double t = wl[i];
        j = i - 1;
        while (j >= 0 && wl[j] > t) { wl[j + 1] = wl[j]; --j; }
        wl[j + 1] = t;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static double map_back(double wc, double Ts)
{
    double ts = Ts > 0.0 ? Ts : 1.0;
    if (Ts == 0.0) return wc;
    if (wc == HUGE_VAL) return 3.141592653589793 / ts;
    return 2.0 * atan(wc) / ts;
}

/* continuous explicit equivalent of s. Continuous descriptor models are
 * made explicit (ctrl_ss_explicit; CTRL_E_IMPROPER for improper models).
 * Discrete models use the bilinear map z = (1 + s)/(1 - s) on the pencil,
 * which also covers a singular E (z = Inf maps to s = 1):
 *   F = A + E, Ac = F\(A - E), Bc = sqrt2 F\B, Cc = sqrt2 C F^-1 E,
 *   Dc = D - C F\B.
 * *onaxis = 1 if a pole lies on the stability boundary (wax: the lowest
 * such continuous frequency; F singular: a pole at z = -1, wax = Inf). */
int ctrl__to_continuous(ctrl_ss *c, int *onaxis, double *wax, const ctrl_ss *s,
                        ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, i, j;
    ctrl_cplx *pl;
    int st;
    *c = *s;
    *onaxis = 0;
    *wax = 0.0;
    if (n == 0) { c->E = NULL; return CTRL_OK; }
    if (s->Ts == 0.0) {
        CTRL_TRY(ctrl_ss_explicit(c, s, ar));
        n = c->nx;
    } else {
        double *F = ctrl_arena_doubles(ar, n * n), *X = ctrl_arena_doubles(ar, n * (n + m) + 1);
        double *Ct = ctrl_arena_doubles(ar, n * p + 1), *Ft = ctrl_arena_doubles(ar, n * n);
        double *Ac = ctrl_arena_doubles(ar, n * n), *Bc = ctrl_arena_doubles(ar, n * m + 1);
        double *Cc = ctrl_arena_doubles(ar, p * n + 1), *Dc = ctrl_arena_doubles(ar, p * m + 1);
        double r2 = sqrt(2.0);
        if (!F || !X || !Ct || !Ft || !Ac || !Bc || !Cc || !Dc) return CTRL_E_NOMEM;
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                double e = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
                F[i + j * n] = s->A[i + j * n] + e;
                Ft[j + i * n] = F[i + j * n];
                X[i + j * n] = s->A[i + j * n] - e;
            }
        if (m > 0) ctrl__mcopy(n, m, s->B, n, X + n * n, n);
        st = ctrl__solve(n, n + m, F, n, X, n, ar);
        if (st == CTRL_E_SINGULAR) { *onaxis = 1; *wax = HUGE_VAL; return CTRL_OK; }   /* z = -1 */
        if (st) return st;
        /* (C F^-1)' = F' \ C' */
        for (j = 0; j < p; ++j)
            for (i = 0; i < n; ++i) Ct[i + j * n] = s->C[j + i * p];
        if (p > 0) {
            st = ctrl__solve(n, p, Ft, n, Ct, n, ar);
            if (st) return st;
        }
        /* Cc = sqrt2 (C F^-1) E */
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) {
                ctrl_int q;
                double v = 0.0;
                if (!s->E) v = Ct[j + i * n];
                else for (q = 0; q < n; ++q) v += Ct[q + i * n] * s->E[q + j * n];
                Cc[i + j * p] = r2 * v;
            }
        memcpy(Ac, X, (size_t)(n * n) * sizeof(double));
        for (i = 0; i < n * m; ++i) Bc[i] = r2 * X[n * n + i];
        memcpy(Dc, s->D, (size_t)(p * m) * sizeof(double));
        if (p > 0 && m > 0)
            ctrl__gemm("N", "N", p, m, n, -1.0, s->C, p, X + n * n, n, 1.0, Dc, p);
        c->A = Ac; c->B = Bc; c->C = Cc; c->D = Dc; c->E = NULL; c->Ts = 0.0;
    }
    if (n == 0) return CTRL_OK;
    pl = ctrl_arena_cplx(ar, n);
    if (!pl) return CTRL_E_NOMEM;
    CTRL_TRY(ctrl__eig(c->A, n, pl, ar));
    for (i = 0; i < n; ++i) {
        double mag = hypot(pl[i].re, pl[i].im);
        if (fabs(pl[i].re) <= 1e-12 * (1.0 + mag)) {
            double w = fabs(pl[i].im);
            if (!*onaxis || w < *wax) *wax = w;
            *onaxis = 1;
        }
    }
    return CTRL_OK;
}

/* MATLAB evaluates the response at the frequencies of poles on the
 * stability boundary: the result is Inf or a huge rounding-level value.
 * gain at the original model's frequency wd (rad/s; discrete: rad/s with Ts) */
static int onaxis_peak(double *gpk, double *fpk, const ctrl_ss *s, const ctrl_ss *c,
                       double lo, double hi, ctrl_arena *ar)
{
    ctrl_int n = c->nx, ns = s->ny < s->nu ? s->ny : s->nu, i;
    ctrl_cplx *pl;
    double *sv, best = -1.0, wb = 0.0;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    pl = ctrl_arena_cplx(ar, n + 1);
    sv = ctrl_arena_doubles(ar, ns + 1);
    if (!pl || !sv) FAIL(CTRL_E_NOMEM);
    st = ctrl__eig(c->A, n, pl, ar);
    if (st) FAIL(st);
    for (i = 0; i < n; ++i) {
        double mag = hypot(pl[i].re, pl[i].im), w, wd, g;
        if (!(fabs(pl[i].re) <= 1e-12 * (1.0 + mag)) || pl[i].im < 0.0) continue;
        w = fabs(pl[i].im);
        if (w < lo || w > hi) continue;
        wd = map_back(w, s->Ts);
        if (ns == 0) {
            g = 0.0;
        } else {
            st = ctrl_ss_sigma(sv, s, 1, &wd, 0, ar);
            if (st) FAIL(st);
            g = sv[0];
        }
        if (g > best) { best = g; wb = wd; }
    }
    *gpk = best < 0.0 ? HUGE_VAL : best;
    *fpk = wb;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}


/* peak gain of a continuous improper (descriptor) model over the finite
 * band [lo, hi]: the gain is evaluated on a logarithmic grid of the band
 * with its edges and the frequencies of the finite poles, and the best
 * point is polished by golden-section search between its neighbours */
#define IB_NGRID 400
static int improper_band_peak(double *gpk, double *fpk, const ctrl_ss *s, double lo, double hi,
                              ctrl_arena *ar)
{
    ctrl_int n = s->nx, nf = 0, k = 0, i, j, ib = 0, it;
    double *w, *g, a, b, x1, x2, f1, f2, r = 0.6180339887498949, w0;
    ctrl_cplx *ev;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (!(hi >= lo)) return CTRL_E_ARG;
    w = ctrl_arena_doubles(ar, IB_NGRID + n + 4);
    g = ctrl_arena_doubles(ar, IB_NGRID + n + 4);
    ev = ctrl_arena_cplx(ar, n + 1);
    if (!w || !g || !ev) FAIL(CTRL_E_NOMEM);
    w[k++] = lo;
    if (hi > lo) {
        w0 = lo > 0.0 ? lo : hi * 1e-8;
        for (i = 1; i < IB_NGRID; ++i) {
            double v = w0 * pow(hi / w0, (double)i / (IB_NGRID - 1));
            if (v > lo && v < hi) w[k++] = v;
        }
        w[k++] = hi;
    }
    if (n > 0 && s->E) {
        st = ctrl__eig_pencil_finite(s->A, s->E, n, ev, &nf, ar);
        if (st) FAIL(st);
        for (i = 0; i < nf; ++i) {
            double v = fabs(ev[i].im);
            if (v > lo && v < hi) w[k++] = v;
        }
    }
    for (i = 1; i < k; ++i) {                /* sort ascending */
        double t = w[i];
        j = i - 1;
        while (j >= 0 && w[j] > t) { w[j + 1] = w[j]; --j; }
        w[j + 1] = t;
    }
    for (i = 0; i < k; ++i) {
        st = smax_at(&g[i], s, w[i], ar);
        if (st) FAIL(st);
        if (g[i] > g[ib]) ib = i;
    }
    *gpk = g[ib];
    *fpk = w[ib];
    if (g[ib] < HUGE_VAL && k > 2) {
        a = ib > 0 ? w[ib - 1] : w[ib];
        b = ib + 1 < k ? w[ib + 1] : w[ib];
        x1 = b - r * (b - a); x2 = a + r * (b - a);
        st = smax_at(&f1, s, x1, ar); if (st) FAIL(st);
        st = smax_at(&f2, s, x2, ar); if (st) FAIL(st);
        for (it = 0; it < 120 && b - a > 1e-15 * (b > 1.0 ? b : 1.0); ++it) {
            if (f1 >= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - r * (b - a); st = smax_at(&f1, s, x1, ar); }
            else          { a = x1; x1 = x2; f1 = f2; x2 = a + r * (b - a); st = smax_at(&f2, s, x2, ar); }
            if (st) FAIL(st);
        }
        if (f1 > *gpk) { *gpk = f1; *fpk = x1; }
        if (f2 > *gpk) { *gpk = f2; *fpk = x2; }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_peakgain(double *gpk, double *fpk, const ctrl_ss *s, double tol,
                     const double *band, ctrl_arena *ar)
{
    ctrl_ss c;
    ctrl_int n, i, k, nw, it;
    int onaxis, st;
    double wax, lo = 0.0, hi = HUGE_VAL, glb = -1.0, wbest = 0.0, g, *wl, *cand;
    ctrl_cplx *pl;
    size_t mark = ctrl_arena_mark(ar);
    if (tol <= 0.0 || !(tol == tol)) tol = 1e-2;
    if (tol > 1e-6) tol = 1e-6;           /* polished below anyway */
    st = ctrl__to_continuous(&c, &onaxis, &wax, s, ar);
    if (st == CTRL_E_IMPROPER) {
        if (band && band[1] < HUGE_VAL) {    /* finite band: the peak inside it */
            st = improper_band_peak(gpk, fpk, s, band[0] > 0.0 ? band[0] : 0.0, band[1], ar);
            ctrl_arena_release(ar, mark);
            return st;
        }
        *gpk = HUGE_VAL;                     /* continuous improper: Inf at Inf */
        *fpk = HUGE_VAL;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (st) FAIL(st);
    if (band) {
        lo = band[0]; hi = band[1];
        if (s->Ts != 0.0) {
            double ts = s->Ts > 0.0 ? s->Ts : 1.0, ny = 3.141592653589793 / ts;
            lo = lo >= ny ? HUGE_VAL : tan(0.5 * lo * ts);
            hi = hi >= ny ? HUGE_VAL : tan(0.5 * hi * ts);
        }
        if (lo < 0.0) lo = 0.0;
        if (hi < lo) FAIL(CTRL_E_ARG);
    }
    if (onaxis && wax == HUGE_VAL && hi == HUGE_VAL) {   /* discrete pole at z = -1 */
        double wd = map_back(HUGE_VAL, s->Ts), *sv;
        ctrl_int ns = s->ny < s->nu ? s->ny : s->nu;
        sv = ctrl_arena_doubles(ar, ns + 1);
        if (!sv) FAIL(CTRL_E_NOMEM);
        *gpk = HUGE_VAL;
        if (ns > 0) {
            st = ctrl_ss_sigma(sv, s, 1, &wd, 0, ar);
            if (st) FAIL(st);
            *gpk = sv[0];
        }
        *fpk = wd;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (onaxis && wax != HUGE_VAL) {
        double g0 = 0.0, f0 = 0.0;
        st = onaxis_peak(&g0, &f0, s, &c, lo, hi, ar);
        if (st) FAIL(st);
        if (f0 >= 0.0 && g0 >= 0.0 && (wax >= lo && wax <= hi)) {
            *gpk = g0;
            *fpk = f0;
            ctrl_arena_release(ar, mark);
            return CTRL_OK;
        }
    }
    n = c.nx;
    wl = ctrl_arena_doubles(ar, 2 * n + 8);
    cand = ctrl_arena_doubles(ar, 2 * n + 8);
    pl = ctrl_arena_cplx(ar, n + 1);
    if (!wl || !cand || !pl) FAIL(CTRL_E_NOMEM);
    /* initial lower bound: band edges, 0, Inf and the pole frequencies */
    k = 0;
    cand[k++] = lo;
    cand[k++] = hi;
    if (n > 0) {
        st = ctrl__eig(c.A, n, pl, ar);
        if (st) FAIL(st);
        for (i = 0; i < n; ++i) {
            double w = fabs(pl[i].im), mag = hypot(pl[i].re, pl[i].im);
            if (pl[i].im < 0.0) continue;
            if (w > 0.0) {
                /* resonance of a complex pole: |p| sqrt(1 - 2 zeta^2) */
                double z = -pl[i].re / mag, f = 1.0 - 2.0 * z * z;
                cand[k++] = f > 0.25 ? mag * sqrt(f) : w;
            } else {
                cand[k++] = mag;
            }
        }
    }
    for (i = 0; i < k; ++i) {
        double w = cand[i];
        if (w < lo || w > hi) continue;
        st = smax_at(&g, &c, w, ar);
        if (st) FAIL(st);
        if (g > glb) { glb = g; wbest = w; }
    }
    if (n > 0 && glb > 0.0) {
        for (it = 0; it < 60; ++it) {
            double gam = (1.0 + 2.0 * tol) * glb, prev;
            int improved = 0;
            st = ctrl__ham_imag(wl, &nw, &c, gam, ar);
            if (st == CTRL_E_SINGULAR) {
                /* gamma is a singular value of D: nudge it */
                st = ctrl__ham_imag(wl, &nw, &c, gam * (1.0 + 1e-9), ar);
            }
            if (st) FAIL(st);
            /* interval boundaries: crossings inside the band plus the edges */
            k = 0;
            cand[k++] = lo;
            for (i = 0; i < nw; ++i) if (wl[i] > lo && wl[i] < hi) cand[k++] = wl[i];
            if (hi != HUGE_VAL) cand[k++] = hi;
            if (nw == 0) break;
            prev = glb;
            for (i = 0; i + 1 < k; ++i) {
                double w = 0.5 * (cand[i] + cand[i + 1]);
                st = smax_at(&g, &c, w, ar);
                if (st) FAIL(st);
                if (g > glb) { glb = g; wbest = w; improved = 1; }
            }
            if (!improved || glb <= prev) break;
        }
        /* golden-section polish around wbest */
        if (wbest > 0.0 && wbest != HUGE_VAL) {
            double a = wbest * 0.98, b = wbest * 1.02, r = 0.6180339887498949, x1, x2, f1, f2;
            if (a < lo) a = lo;
            if (b > hi) b = hi;
            x1 = b - r * (b - a); x2 = a + r * (b - a);
            st = smax_at(&f1, &c, x1, ar); if (st) FAIL(st);
            st = smax_at(&f2, &c, x2, ar); if (st) FAIL(st);
            for (it = 0; it < 90 && b - a > 1e-15 * wbest; ++it) {
                if (f1 >= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - r * (b - a); st = smax_at(&f1, &c, x1, ar); }
                else          { a = x1; x1 = x2; f1 = f2; x2 = a + r * (b - a); st = smax_at(&f2, &c, x2, ar); }
                if (st) FAIL(st);
            }
            if (f1 > glb) { glb = f1; wbest = x1; }
            if (f2 > glb) { glb = f2; wbest = x2; }
        }
    }
    if (glb < 0.0) glb = 0.0;
    *gpk = glb;
    *fpk = map_back(wbest, s->Ts);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
