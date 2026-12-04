/* ctrl_scale.c - prescale: diagonal state scaling for frequency-domain accuracy
 *
 * MATLAB's own rule is not public and could not be recovered from the
 * reference data (rounds 5-7). C uses a frequency-focused scaling chosen
 * for accurate frequency analysis (stability margins, Nyquist) in the band
 * of interest, as asked for this project:
 *
 *   The frequency response H(z) = C (zE - A)^-1 B + D (z = jw, or e^(jwTs))
 *   is computed by a solver that is backward stable in norm, so its error
 *   for the scaled data (A^, B^, C^, E^) = (TL A TR, TL B, C TR, TL E TR)
 *   is bounded to first order by eps times
 *       rho(w) = ( |C^ R^| |zE^ - A^| |X^| + |C^ R^| |B^| + |C^| |X^| ) / |H|
 *   with R^ = (zE^ - A^)^-1, X^ = R^ B^ (Frobenius norms; |H| does not
 *   depend on the scaling). TL = diag(SL), TR = diag(SR) are powers of 2
 *   (SL = 1./SR for explicit models) that minimize
 *       J = sum_w log rho(w)^2
 *   over test frequencies w of the focus band (SC_PPD per decade, ends
 *   included): the band {fmin, fmax} when given, otherwise one decade
 *   beyond the slowest and the fastest nonzero pole. J is minus twice the
 *   number of correct digits summed over the band, so every frequency
 *   counts alike (a worst-case objective gave up many digits elsewhere for
 *   a pessimistic bound). In the logarithms of SL and SR, rho is a sum of
 *   square roots of sums of monomials, so J is convex; it is
 *   minimized by coordinate descent in steps of a factor 2 from a balanced
 *   start (the dgebal loop on [A B; 2C 0] in the manner of SLICOT TB01ID
 *   for explicit models; rows of [A E B] and columns of [A; E; C] to norm 1
 *   for descriptor models, in the manner of TG01AD). Each trial step costs
 *   O(n + number of frequencies). The scaled model has the same G(s).
 *
 * First-order models are left as they are (SL = SR = 1, as MATLAB).
 *
 * Accuracy report: Freqs are the decades of the focus band (the band ends
 * included; MATLAB's grid in the round-5 band cases). Without a band:
 * 1e-5, 1e-4, ..., 1e3, 2e4 as MATLAB in 4 of the 5 continuous cases
 * (capped at pi/Ts for discrete models). RelAcc(w) = eps rho(w) of the
 * scaled model (C's bound, not MATLAB's numbers). */
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define SC_FACTOR 0.95
#define SC_WC     2.0    /* weight of C in the explicit balancing */
#define SC_MAXIT  200
#define SC_PPD    4      /* test frequencies per decade of the focus band */
#define SC_MAXW   96     /* at most this many test frequencies */
#define SC_MAXE   400    /* |log2| of a scaling factor relative to the start */
#define SC_SWEEPS 200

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

/* ---------------------------------------------------------------------- */
/* frequency-focused scaling: data of the cost J (see the top of the file) */
typedef struct {
    ctrl_int n, nw;
    const double *A, *E;          /* start model (E: identity if explicit) */
    double *l2, *r2;              /* squared scalings relative to the start */
    double *RA, *CA, *RE, *CE, *RX, *CX;   /* row / column sums of w A^2, w E^2, w A.E */
    double SA, SE, SX;            /* their totals (w_ij = l2_i r2_j) */
    double *uu, *xx;              /* nw x n: sum_k |u_kj|^2, sum_k |x_ik|^2 */
    double *bb, *cc;              /* row norms^2 of B, column norms^2 of C */
    double *U, *X;                /* nw: sum uu_j / l2_j, sum xx_i / r2_i */
    double Bn, Cn;                /* sum l2_i bb_i, sum r2_j cc_j */
    double *zr, *z2, *h2;         /* nw: Re z, |z|^2, |H|^2 */
} fw_data;

static void fw_sums(fw_data *f)
{
    ctrl_int n = f->n, i, j, q;
    f->SA = f->SE = f->SX = 0.0;
    for (i = 0; i < n; ++i) f->RA[i] = f->CA[i] = f->RE[i] = f->CE[i] = f->RX[i] = f->CX[i] = 0.0;
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double w = f->l2[i] * f->r2[j], a = f->A[i + n * j], e = f->E[i + n * j];
            double va = w * a * a, ve = w * e * e, vx = w * a * e;
            f->RA[i] += va; f->CA[j] += va;
            f->RE[i] += ve; f->CE[j] += ve;
            f->RX[i] += vx; f->CX[j] += vx;
        }
    for (i = 0; i < n; ++i) { f->SA += f->RA[i]; f->SE += f->RE[i]; f->SX += f->RX[i]; }
    f->Bn = f->Cn = 0.0;
    for (i = 0; i < n; ++i) { f->Bn += f->l2[i] * f->bb[i]; f->Cn += f->r2[i] * f->cc[i]; }
    for (q = 0; q < f->nw; ++q) {
        double u = 0.0, x = 0.0;
        for (i = 0; i < n; ++i) {
            u += f->uu[q * n + i] / f->l2[i];
            x += f->xx[q * n + i] / f->r2[i];
        }
        f->U[q] = u;
        f->X[q] = x;
    }
}

/* J after multiplying l2_k by g and r2_k by h (g = h = 1: the current J) */
static double fw_cost(const fw_data *f, ctrl_int k, double g, double h)
{
    ctrl_int n = f->n, q;
    double a = f->A[k + n * k], e = f->E[k + n * k], wkk = f->l2[k] * f->r2[k];
    double gh = (g - 1.0) * (h - 1.0) * wkk;
    double SA = f->SA + (g - 1.0) * f->RA[k] + (h - 1.0) * f->CA[k] + gh * a * a;
    double SE = f->SE + (g - 1.0) * f->RE[k] + (h - 1.0) * f->CE[k] + gh * e * e;
    double SX = f->SX + (g - 1.0) * f->RX[k] + (h - 1.0) * f->CX[k] + gh * a * e;
    double Bn = f->Bn + (g - 1.0) * f->l2[k] * f->bb[k];
    double Cn = f->Cn + (h - 1.0) * f->r2[k] * f->cc[k];
    double sum = 0.0;
    for (q = 0; q < f->nw; ++q) {
        double U = f->U[q] + (1.0 / g - 1.0) * f->uu[q * n + k] / f->l2[k];
        double X = f->X[q] + (1.0 / h - 1.0) * f->xx[q * n + k] / f->r2[k];
        double An = SA + f->z2[q] * SE - 2.0 * f->zr[q] * SX, num;
        if (An < 0.0) An = 0.0;
        if (U < 0.0) U = 0.0;
        if (X < 0.0) X = 0.0;
        num = sqrt(U * An * X) + sqrt(U * (Bn > 0.0 ? Bn : 0.0)) + sqrt((Cn > 0.0 ? Cn : 0.0) * X);
        if (!(num > 0.0)) return -HUGE_VAL;
        sum += log(num * num / f->h2[q]);
    }
    return sum;
}

/* apply l2_k *= g, r2_k *= h and update the sums (O(n + nw)) */
static void fw_apply(fw_data *f, ctrl_int k, double g, double h)
{
    ctrl_int n = f->n, i, q;
    if (g != 1.0) {                    /* row k */
        for (i = 0; i < n; ++i) {
            double w = f->l2[k] * f->r2[i], a = f->A[k + n * i], e = f->E[k + n * i];
            f->CA[i] += (g - 1.0) * w * a * a;
            f->CE[i] += (g - 1.0) * w * e * e;
            f->CX[i] += (g - 1.0) * w * a * e;
        }
        f->SA += (g - 1.0) * f->RA[k]; f->RA[k] *= g;
        f->SE += (g - 1.0) * f->RE[k]; f->RE[k] *= g;
        f->SX += (g - 1.0) * f->RX[k]; f->RX[k] *= g;
        f->Bn += (g - 1.0) * f->l2[k] * f->bb[k];
        for (q = 0; q < f->nw; ++q) f->U[q] += (1.0 / g - 1.0) * f->uu[q * n + k] / f->l2[k];
        f->l2[k] *= g;
    }
    if (h != 1.0) {                    /* column k */
        for (i = 0; i < n; ++i) {
            double w = f->l2[i] * f->r2[k], a = f->A[i + n * k], e = f->E[i + n * k];
            f->RA[i] += (h - 1.0) * w * a * a;
            f->RE[i] += (h - 1.0) * w * e * e;
            f->RX[i] += (h - 1.0) * w * a * e;
        }
        f->SA += (h - 1.0) * f->CA[k]; f->CA[k] *= h;
        f->SE += (h - 1.0) * f->CE[k]; f->CE[k] *= h;
        f->SX += (h - 1.0) * f->CX[k]; f->CX[k] *= h;
        f->Cn += (h - 1.0) * f->r2[k] * f->cc[k];
        for (q = 0; q < f->nw; ++q) f->X[q] += (1.0 / h - 1.0) * f->xx[q * n + k] / f->r2[k];
        f->r2[k] *= h;
    }
}

/* test frequencies of the focus band (rad/TimeUnit) */
static int fw_freqs(double *w, ctrl_int *nw, const ctrl_ss *s, const double *band,
                    ctrl_arena *ar)
{
    double lo = 0.0, hi = 0.0, wn = s->Ts > 0.0 ? 3.14159265358979323846 / s->Ts : HUGE_VAL;
    ctrl_int i, np = 0, npt;
    *nw = 0;
    if (band) {
        lo = band[0];
        hi = band[1];
        if (lo <= 0.0) lo = hi > 0.0 ? hi * 1e-5 : 1.0;
    } else {
        size_t mark = ctrl_arena_mark(ar);
        ctrl_cplx *p = ctrl_arena_cplx(ar, s->nx);
        int st;
        if (!p) return CTRL_E_NOMEM;
        st = ctrl_ss_pole(p, &np, s, ar);
        if (st) { ctrl_arena_release(ar, mark); return st; }
        lo = HUGE_VAL;
        for (i = 0; i < np; ++i) {
            double r;
            if (s->Ts > 0.0) {
                double m = hypot(p[i].re, p[i].im);
                r = m > 0.0 ? hypot(log(m), atan2(p[i].im, p[i].re)) / s->Ts : 0.0;
            } else {
                r = hypot(p[i].re, p[i].im);
            }
            if (r > 1e-12 * (1.0 + hi) && r < HUGE_VAL) {
                if (r < lo) lo = r;
                if (r > hi) hi = r;
            }
        }
        ctrl_arena_release(ar, mark);
        if (!(lo < HUGE_VAL)) {
            lo = s->Ts > 0.0 ? 1e-3 * wn : 0.1;
            hi = s->Ts > 0.0 ? wn : 10.0;
        } else {
            lo /= 10.0;
            hi *= 10.0;
        }
    }
    if (hi > wn) hi = wn;
    if (lo > hi) lo = hi;
    if (!(lo > 0.0)) return CTRL_OK;
    npt = (ctrl_int)ceil(SC_PPD * log10(hi / lo) - 1e-9) + 1;
    if (npt < 1) npt = 1;
    if (npt > SC_MAXW) npt = SC_MAXW;
    if (npt == 1) {
        w[0] = lo;
        *nw = 1;
        return CTRL_OK;
    }
    for (i = 0; i < npt; ++i) w[i] = lo * pow(hi / lo, (double)i / (double)(npt - 1));
    *nw = npt;
    return CTRL_OK;
}

/* frequency-focused scaling of the balanced model b (in place): l2, r2 are
 * the squared scalings found relative to b (powers of 4) */
static int fw_scale(double *l2, double *r2, const ctrl_ss *b, const double *band, int expl,
                    ctrl_arena *ar)
{
    ctrl_int n = b->nx, p = b->ny, m = b->nu, i, j, k, q, nw = 0, nf = 0;
    size_t mark = ctrl_arena_mark(ar);
    fw_data f;
    double *w, *E, J;
    ctrl_cplx *M, *Mt, *X, *Y;
    int *ex, *ey, st, sweep;
    for (i = 0; i < n; ++i) l2[i] = r2[i] = 1.0;
    w = ctrl_arena_doubles(ar, SC_MAXW);
    E = ctrl_arena_doubles(ar, n * n);
    M = ctrl_arena_cplx(ar, n * n);
    Mt = ctrl_arena_cplx(ar, n * n);
    X = ctrl_arena_cplx(ar, n * (m > 0 ? m : 1));
    Y = ctrl_arena_cplx(ar, n * (p > 0 ? p : 1));
    f.RA = ctrl_arena_doubles(ar, 6 * n);
    f.uu = ctrl_arena_doubles(ar, SC_MAXW * n);
    f.xx = ctrl_arena_doubles(ar, SC_MAXW * n);
    f.bb = ctrl_arena_doubles(ar, 2 * n);
    f.U = ctrl_arena_doubles(ar, 5 * SC_MAXW);
    ex = (int *)ctrl_arena_alloc(ar, (size_t)n * sizeof(int));
    ey = (int *)ctrl_arena_alloc(ar, (size_t)n * sizeof(int));
    if (!w || !E || !M || !Mt || !X || !Y || !f.RA || !f.uu || !f.xx || !f.bb || !f.U || !ex || !ey)
        FAIL(CTRL_E_NOMEM);
    f.CA = f.RA + n; f.RE = f.RA + 2 * n; f.CE = f.RA + 3 * n; f.RX = f.RA + 4 * n; f.CX = f.RA + 5 * n;
    f.cc = f.bb + n;
    f.X = f.U + SC_MAXW; f.zr = f.U + 2 * SC_MAXW; f.z2 = f.U + 3 * SC_MAXW; f.h2 = f.U + 4 * SC_MAXW;
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) E[i + n * j] = b->E ? b->E[i + n * j] : (i == j ? 1.0 : 0.0);
    st = fw_freqs(w, &nw, b, band, ar);
    if (st) FAIL(st);
    /* u(w) = C (zE - A)^-1, x(w) = (zE - A)^-1 B at each test frequency */
    for (q = 0; q < nw; ++q) {
        ctrl_cplx z;
        double h2 = 0.0;
        if (b->Ts > 0.0) { z.re = cos(w[q] * b->Ts); z.im = sin(w[q] * b->Ts); }
        else { z.re = 0.0; z.im = w[q]; }
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                M[i + n * j].re = z.re * E[i + n * j] - b->A[i + n * j];
                M[i + n * j].im = z.im * E[i + n * j];
                Mt[j + n * i] = M[i + n * j];
            }
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) { X[i + n * j].re = b->B[i + n * j]; X[i + n * j].im = 0.0; }
        for (j = 0; j < p; ++j)
            for (i = 0; i < n; ++i) { Y[i + n * j].re = b->C[j + p * i]; Y[i + n * j].im = 0.0; }
        st = ctrl__zsolve(n, m, M, n, X, n, ar);
        if (st == CTRL_E_SINGULAR) continue;          /* a pole on the axis */
        if (st) FAIL(st);
        st = ctrl__zsolve(n, p, Mt, n, Y, n, ar);
        if (st == CTRL_E_SINGULAR) continue;
        if (st) FAIL(st);
        for (j = 0; j < m; ++j)
            for (i = 0; i < p; ++i) {
                double re = b->D[i + p * j], im = 0.0;
                for (k = 0; k < n; ++k) {
                    re += b->C[i + p * k] * X[k + n * j].re;
                    im += b->C[i + p * k] * X[k + n * j].im;
                }
                h2 += re * re + im * im;
            }
        if (!(h2 > 0.0) || !(h2 < HUGE_VAL)) continue;
        for (i = 0; i < n; ++i) {
            double su = 0.0, sx = 0.0;
            for (k = 0; k < p; ++k) su += Y[i + n * k].re * Y[i + n * k].re + Y[i + n * k].im * Y[i + n * k].im;
            for (k = 0; k < m; ++k) sx += X[i + n * k].re * X[i + n * k].re + X[i + n * k].im * X[i + n * k].im;
            f.uu[nf * n + i] = su;
            f.xx[nf * n + i] = sx;
        }
        f.zr[nf] = z.re;
        f.z2[nf] = z.re * z.re + z.im * z.im;
        f.h2[nf] = h2;
        ++nf;
    }
    if (nf == 0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    for (i = 0; i < n; ++i) {
        double sb = 0.0, sc = 0.0;
        for (k = 0; k < m; ++k) sb += b->B[i + n * k] * b->B[i + n * k];
        for (k = 0; k < p; ++k) sc += b->C[k + p * i] * b->C[k + p * i];
        f.bb[i] = sb;
        f.cc[i] = sc;
        ex[i] = ey[i] = 0;
    }
    f.n = n; f.nw = nf; f.A = b->A; f.E = E; f.l2 = l2; f.r2 = r2;
    fw_sums(&f);
    J = fw_cost(&f, 0, 1.0, 1.0);
    if (!(J > -HUGE_VAL && J < HUGE_VAL)) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    for (sweep = 0; sweep < SC_SWEEPS; ++sweep) {
        int improved = 0, side;
        fw_sums(&f);                               /* no drift of the sums */
        J = fw_cost(&f, 0, 1.0, 1.0);
        for (k = 0; k < n; ++k)
            for (side = 0; side < (expl ? 1 : 2); ++side) {
                int dir, *e = side ? ey : ex;
                for (dir = 1; dir >= -1; dir -= 2) {
                    int moved = 0;
                    double g, h;
                    /* explicit: SR_k *= 2^dir, SL_k /= 2^dir; descriptor:
                     * SL_k (side 0) or SR_k (side 1) *= 2^dir */
                    double fct = dir > 0 ? 4.0 : 0.25;
                    if (expl) { g = 1.0 / fct; h = fct; }
                    else if (side == 0) { g = fct; h = 1.0; }
                    else { g = 1.0; h = fct; }
                    while (abs(e[k] + dir) <= SC_MAXE) {
                        double Jt = fw_cost(&f, k, g, h);
                        if (!(Jt < J - 1e-12 * (1.0 + fabs(J)))) break;
                        fw_apply(&f, k, g, h);
                        J = Jt;
                        e[k] += dir;
                        moved = improved = 1;
                    }
                    if (moved) break;
                }
            }
        if (!improved) break;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_prescale(ctrl_ss *out, double *SL, double *SR, const ctrl_ss *s,
                     const double *band, ctrl_arena *ar)
{
    ctrl_int n, p, m, i, k;
    size_t mark;
    double *l2, *r2;
    int st;
    if (!out || !s || !ar || (s->nx > 0 && (!SL || !SR))) return CTRL_E_ARG;
    if (band && (!(band[0] >= 0.0) || !(band[1] >= band[0]))) return CTRL_E_ARG;
    n = s->nx;
    p = s->ny;
    m = s->nu;
    st = ctrl_ss_copy(out, s, ar);
    if (st) return st;
    if (n == 0) return CTRL_OK;
    if (n == 1) {
        /* MATLAB leaves a first-order model as it is (round-7 probe2) */
        SL[0] = 1.0;
        SR[0] = 1.0;
        return CTRL_OK;
    }
    /* balanced start (in place on out) */
    if (!s->E) {
        scale_explicit(SR, out, out->A, out->B, out->C);
        for (i = 0; i < n; ++i) SL[i] = 1.0 / SR[i];
    } else {
        scale_descriptor(SL, SR, out, out->A, out->E, out->B, out->C);
    }
    /* frequency-focused refinement; the scalings are powers of 2, so the
     * scaled matrices are exact */
    mark = ctrl_arena_mark(ar);
    l2 = ctrl_arena_doubles(ar, n);
    r2 = ctrl_arena_doubles(ar, n);
    if (!l2 || !r2) FAIL(CTRL_E_NOMEM);
    st = fw_scale(l2, r2, out, band, !s->E, ar);
    if (st) FAIL(st);
    for (i = 0; i < n; ++i) {
        double fl = sqrt(l2[i]), fr = sqrt(r2[i]);
        if (!s->E) fl = 1.0 / fr;               /* exact: powers of 2 */
        SL[i] *= fl;
        SR[i] *= fr;
        for (k = 0; k < n; ++k) {
            out->A[i + n * k] *= fl;
            out->A[k + n * i] *= fr;
            if (out->E) {
                out->E[i + n * k] *= fl;
                out->E[k + n * i] *= fr;
            }
        }
        for (k = 0; k < m; ++k) out->B[i + n * k] *= fl;
        for (k = 0; k < p; ++k) out->C[k + p * i] *= fr;
    }
    ctrl_arena_release(ar, mark);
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
    ctrl_int n = s ? s->nx : 0, p, m, i, j, k, q;
    size_t mark;
    ctrl_cplx *M, *Mt, *X, *Y;
    double nB = 0.0, nC = 0.0;
    if (!relacc || !s || !ar || (nw > 0 && !w)) return CTRL_E_ARG;
    p = s->ny;
    m = s->nu;
    if (n == 0) {
        for (q = 0; q < nw; ++q) relacc[q] = DBL_EPSILON;
        return CTRL_OK;
    }
    mark = ctrl_arena_mark(ar);
    M = ctrl_arena_cplx(ar, n * n);
    Mt = ctrl_arena_cplx(ar, n * n);
    X = ctrl_arena_cplx(ar, n * (m > 0 ? m : 1));
    Y = ctrl_arena_cplx(ar, n * (p > 0 ? p : 1));
    if (!M || !Mt || !X || !Y) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < n * m; ++i) nB += s->B[i] * s->B[i];
    for (i = 0; i < n * p; ++i) nC += s->C[i] * s->C[i];
    nB = sqrt(nB);
    nC = sqrt(nC);
    for (q = 0; q < nw; ++q) {
        ctrl_cplx z;
        double nM = 0.0, nU = 0.0, nX = 0.0, nH = 0.0;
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
                Mt[j + n * i] = M[i + n * j];
                nM += M[i + n * j].re * M[i + n * j].re + M[i + n * j].im * M[i + n * j].im;
            }
        nM = sqrt(nM);
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) { X[i + n * j].re = s->B[i + n * j]; X[i + n * j].im = 0.0; }
        for (j = 0; j < p; ++j)
            for (i = 0; i < n; ++i) { Y[i + n * j].re = s->C[j + p * i]; Y[i + n * j].im = 0.0; }
        st = ctrl__zsolve(n, m, M, n, X, n, ar);
        if (!st) st = ctrl__zsolve(n, p, Mt, n, Y, n, ar);
        if (st == CTRL_E_SINGULAR) {
            relacc[q] = HUGE_VAL;
            continue;
        }
        if (st) FAIL(st);
        for (i = 0; i < n * m; ++i) nX += X[i].re * X[i].re + X[i].im * X[i].im;
        for (i = 0; i < n * p; ++i) nU += Y[i].re * Y[i].re + Y[i].im * Y[i].im;
        for (j = 0; j < m; ++j)
            for (i = 0; i < p; ++i) {
                double re = s->D[i + p * j], im = 0.0;
                for (k = 0; k < n; ++k) {
                    re += s->C[i + p * k] * X[k + n * j].re;
                    im += s->C[i + p * k] * X[k + n * j].im;
                }
                nH += re * re + im * im;
            }
        nX = sqrt(nX);
        nU = sqrt(nU);
        nH = sqrt(nH);
        relacc[q] = nH > 0.0 ? DBL_EPSILON * (nU * nM * nX + nU * nB + nC * nX) / nH : HUGE_VAL;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
