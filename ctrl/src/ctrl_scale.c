/* ctrl_scale.c - prescale: diagonal state scaling for frequency-domain accuracy
 *
 * Explicit models: one state scaling d (powers of 2), A -> A(i,j) d(j)/d(i),
 * B -> B(i,:)/d(i), C -> C(:,j) d(j); SR = d, SL = 1/d as in MATLAB.  The
 * scaling is the LAPACK dgebal iteration (radix 2, 2-norms, step accepted
 * when it lowers c + r below 0.95 of its value) run on the states of the
 * augmented matrix [A B; 2C 0], without the diagonal of A.  This is the
 * rule of this family closest to MATLAB's round-5 data: it gives MATLAB's
 * SL/SR exactly in 3 of the 5 explicit cases and within one power of 2
 * otherwise (MATLAB's own rule is measured by the round-6 probe).
 *
 * Descriptor models: left and right scalings (powers of 2) that bring the
 * 2-norms of the rows of [A E B] and the columns of [A; E; C] to about 1,
 * applied alternately until they no longer change.  MATLAB's SL/SR differ.
 *
 * Accuracy report: Freqs are the decades of the focus band (the band ends
 * included; MATLAB's grid in the round-5 band cases).  Without a band:
 * 1e-5, 1e-4, ..., 1e3, 2e4 as MATLAB in 4 of the 5 continuous cases
 * (capped at pi/Ts for discrete models); RelAcc(w) = eps cond1(jwE - A) |C|_1 |X|_1 / |H|_1 with
 * X = (jwE - A)^-1 B, H = C X + D: an estimate, not MATLAB's numbers. */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define SC_FACTOR 0.95
#define SC_WC     2.0    /* weight of C in the explicit balancing */
#define SC_MAXIT  200

/* power of 2 nearest to 1/v (v > 0) */
static double inv_pow2(double v)
{
    int e;
    /* v = f 2^e, f in [0.5, 1): the nearest power of 2 to v is 2^e if
     * f >= sqrt(1/2), else 2^(e-1) */
    if (frexp(v, &e) < 0.70710678118654752) --e;
    return ldexp(1.0, -e);
}

static void scale_explicit(double *d, const ctrl_ss *s, double *A, double *B, double *C)
{
    ctrl_int n = s->nx, p = s->ny, m = s->nu, i, k;
    int it, noconv;
    for (i = 0; i < n; ++i) d[i] = 1.0;
    for (it = 0; it < SC_MAXIT; ++it) {
        noconv = 0;
        for (i = 0; i < n; ++i) {
            double c = 0.0, r = 0.0, f = 1.0, g, sum;
            for (k = 0; k < n; ++k)
                if (k != i) {
                    c += A[k + n * i] * A[k + n * i];
                    r += A[i + n * k] * A[i + n * k];
                }
            for (k = 0; k < p; ++k) c += SC_WC * SC_WC * C[k + p * i] * C[k + p * i];
            for (k = 0; k < m; ++k) r += B[i + n * k] * B[i + n * k];
            c = sqrt(c);
            r = sqrt(r);
            if (c == 0.0 || r == 0.0) continue;
            sum = c + r;
            g = r / 2.0;
            while (c < g && f < 1e300) {
                f *= 2.0; c *= 2.0; r /= 2.0; g /= 2.0;
            }
            g = c / 2.0;
            while (g >= r && f > 1e-300) {
                f /= 2.0; c /= 2.0; g /= 2.0; r *= 2.0;
            }
            if (c + r >= SC_FACTOR * sum) continue;
            d[i] *= f;
            for (k = 0; k < n; ++k) {
                A[i + n * k] /= f;
                A[k + n * i] *= f;
            }
            for (k = 0; k < m; ++k) B[i + n * k] /= f;
            for (k = 0; k < p; ++k) C[k + p * i] *= f;
            noconv = 1;
        }
        if (!noconv) break;
    }
}

static void scale_descriptor(double *l, double *rr, const ctrl_ss *s, double *A, double *E,
                             double *B, double *C)
{
    ctrl_int n = s->nx, p = s->ny, m = s->nu, i, k;
    int it, changed;
    for (i = 0; i < n; ++i) l[i] = rr[i] = 1.0;
    for (it = 0; it < SC_MAXIT; ++it) {
        changed = 0;
        for (i = 0; i < n; ++i) {         /* rows of [A E B] */
            double v = 0.0, f;
            for (k = 0; k < n; ++k) v += A[i + n * k] * A[i + n * k] + E[i + n * k] * E[i + n * k];
            for (k = 0; k < m; ++k) v += B[i + n * k] * B[i + n * k];
            if (v == 0.0) continue;
            f = inv_pow2(sqrt(v));
            if (f == 1.0) continue;
            l[i] *= f;
            for (k = 0; k < n; ++k) {
                A[i + n * k] *= f;
                E[i + n * k] *= f;
            }
            for (k = 0; k < m; ++k) B[i + n * k] *= f;
            changed = 1;
        }
        for (i = 0; i < n; ++i) {         /* columns of [A; E; C] */
            double v = 0.0, f;
            for (k = 0; k < n; ++k) v += A[k + n * i] * A[k + n * i] + E[k + n * i] * E[k + n * i];
            for (k = 0; k < p; ++k) v += C[k + p * i] * C[k + p * i];
            if (v == 0.0) continue;
            f = inv_pow2(sqrt(v));
            if (f == 1.0) continue;
            rr[i] *= f;
            for (k = 0; k < n; ++k) {
                A[k + n * i] *= f;
                E[k + n * i] *= f;
            }
            for (k = 0; k < p; ++k) C[k + p * i] *= f;
            changed = 1;
        }
        if (!changed) break;
    }
}

int ctrl_ss_prescale(ctrl_ss *out, double *SL, double *SR, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int n, i;
    int st;
    if (!out || !s || !ar || (s->nx > 0 && (!SL || !SR))) return CTRL_E_ARG;
    n = s->nx;
    st = ctrl_ss_copy(out, s, ar);
    if (st) return st;
    if (n == 0) return CTRL_OK;
    if (n == 1) {
        /* MATLAB leaves a first-order model as it is (round-7 probe2) */
        SL[0] = 1.0;
        SR[0] = 1.0;
        return CTRL_OK;
    }
    if (!s->E) {
        scale_explicit(SR, out, out->A, out->B, out->C);
        for (i = 0; i < n; ++i) SL[i] = 1.0 / SR[i];
    } else {
        scale_descriptor(SL, SR, out, out->A, out->E, out->B, out->C);
    }
    return CTRL_OK;
}

int ctrl_ss_prescale_freqs(double *w, ctrl_int *nw, ctrl_int maxw, const ctrl_ss *s,
                           const double *band, ctrl_arena *ar)
{
    double lo, hi, a;
    (void)ar;
    if (!w || !nw || !s || maxw < 2) return CTRL_E_ARG;
    *nw = 0;
    if (band) {
        lo = band[0];
        hi = band[1];
        if (!(lo >= 0.0) || !(hi >= lo)) return CTRL_E_ARG;
        if (lo == 0.0) lo = hi > 0.0 ? hi * 1e-5 : 1.0;
    } else {
        /* MATLAB's default report grid in 4 of the 5 round-5 cases */
        lo = 1e-5;
        hi = 2e4;
    }
    if (s->Ts > 0.0) {
        double wn = 3.14159265358979323846 / s->Ts;
        if (hi > wn) hi = wn;
        if (lo > hi) lo = hi;
    }
    w[(*nw)++] = lo;
    a = pow(10.0, floor(log10(lo) + 1e-9) + 1.0);
    while (a <= hi / 3.0 && *nw < maxw - 1) {   /* MATLAB: 1e3 then 2e4 */
        if (a > lo * (1.0 + 1e-12)) w[(*nw)++] = a;
        a *= 10.0;
    }
    if (hi > lo * (1.0 + 1e-12)) w[(*nw)++] = hi;
    return CTRL_OK;
}

int ctrl_ss_relacc(double *relacc, const ctrl_ss *s, ctrl_int nw, const double *w,
                   ctrl_arena *ar)
{
    ctrl_int n = s->nx, p = s->ny, m = s->nu, i, j, k, q;
    size_t mark = ctrl_arena_mark(ar);
    ctrl_cplx *M, *Mi, *X;
    double *rs;
    if (!relacc || !s || (nw > 0 && !w)) return CTRL_E_ARG;
    if (n == 0) {
        for (q = 0; q < nw; ++q) relacc[q] = DBL_EPSILON;
        return CTRL_OK;
    }
    M = ctrl_arena_cplx(ar, n * n);
    Mi = ctrl_arena_cplx(ar, n * n);
    X = ctrl_arena_cplx(ar, n * (m > 0 ? m : 1));
    rs = ctrl_arena_doubles(ar, n + p + m + 1);
    if (!M || !Mi || !X || !rs) FAIL(CTRL_E_NOMEM);
    for (q = 0; q < nw; ++q) {
        ctrl_cplx z;
        double nM = 0.0, nMi = 0.0, nC = 0.0, nX = 0.0, nH = 0.0;
        int st;
        if (s->Ts > 0.0) {
            z.re = cos(w[q] * s->Ts);
            z.im = sin(w[q] * s->Ts);
        } else {
            z.re = 0.0;
            z.im = w[q];
        }
        /* M = z E - A */
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                double e = s->E ? s->E[i + n * j] : (i == j ? 1.0 : 0.0);
                M[i + n * j].re = z.re * e - s->A[i + n * j];
                M[i + n * j].im = z.im * e;
            }
        for (j = 0; j < n; ++j) {
            double cs = 0.0;
            for (i = 0; i < n; ++i) cs += hypot(M[i + n * j].re, M[i + n * j].im);
            if (cs > nM) nM = cs;
        }
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                Mi[i + n * j].re = (i == j) ? 1.0 : 0.0;
                Mi[i + n * j].im = 0.0;
            }
        st = ctrl__zsolve(n, n, M, n, Mi, n, ar);
        if (st == CTRL_E_SINGULAR) {
            relacc[q] = HUGE_VAL;
            continue;
        }
        if (st) FAIL(st);
        for (j = 0; j < n; ++j) {
            double cs = 0.0;
            for (i = 0; i < n; ++i) cs += hypot(Mi[i + n * j].re, Mi[i + n * j].im);
            if (cs > nMi) nMi = cs;
        }
        /* X = Mi B */
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) {
                double re = 0.0, im = 0.0;
                for (k = 0; k < n; ++k) {
                    re += Mi[i + n * k].re * s->B[k + n * j];
                    im += Mi[i + n * k].im * s->B[k + n * j];
                }
                X[i + n * j].re = re;
                X[i + n * j].im = im;
            }
        for (j = 0; j < n; ++j) {
            double cs = 0.0;
            for (i = 0; i < p; ++i) cs += fabs(s->C[i + p * j]);
            if (cs > nC) nC = cs;
        }
        for (j = 0; j < m; ++j) {
            double cs = 0.0, hs = 0.0;
            for (i = 0; i < n; ++i) cs += hypot(X[i + n * j].re, X[i + n * j].im);
            if (cs > nX) nX = cs;
            for (i = 0; i < p; ++i) {
                double re = s->D[i + p * j], im = 0.0;
                for (k = 0; k < n; ++k) {
                    re += s->C[i + p * k] * X[k + n * j].re;
                    im += s->C[i + p * k] * X[k + n * j].im;
                }
                hs += hypot(re, im);
            }
            if (hs > nH) nH = hs;
        }
        relacc[q] = nH > 0.0 ? DBL_EPSILON * nM * nMi * nC * nX / nH : HUGE_VAL;
        if (relacc[q] < DBL_EPSILON * 1e-300) relacc[q] = 0.0;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
