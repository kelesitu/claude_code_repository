/*
 * ctrl_time.c - step response and its characteristics (step, stepinfo).
 *
 * Response: the model is made explicit, a continuous model is discretized
 * with a zero-order hold at the time step (exact for a step input), and
 * x(k+1) = A x(k) + B, y(k) = C x(k) + D from x(0) = 0, one column per
 * input.
 *
 * Time grid of step(sys) and step(sys, Tf) (measured from MATLAB):
 *   - modes: eigenvalues of the explicit model with the size of their
 *     step-response residue |(C v)_i| |(w B)_j| / |lambda| in each channel
 *     (i, j); a mode is significant if in some channel its residue is at
 *     least RES_REL (0.1) times the largest residue of the stable modes of
 *     that channel (a fast stable mode of an unstable model, or of a weak
 *     channel, counts). Round 9 fixes the threshold to 0.1: 0.12 counts,
 *     and a modal ss model with a ratio of exactly 0.1 counts the mode,
 *     while ratios of 0.1 in tf models (eigenvectors with rounding) fell
 *     just below it. A ratio within RES_TIE of 0.1 is such a tie, decided
 *     by rounding in MATLAB; C does not count it (as MATLAB's tf models);
 *   - T = ln(100)/sigma_min, sigma_min the slowest |Re| of a significant
 *     mode that is not undamped (unstable ones included); 100 T with
 *     undamped modes (integrators, j*w poles);
 *   - dt = min(T/100, ln(100)/(50 sigma_max), pi/(10 w_max)), sigma_max
 *     the fastest significant |Re|, w_max the largest |lambda| of a
 *     significant lightly damped complex mode (damping ratio below
 *     ZETA_OSC: used at 0, 0.05 and 0.1, not at 0.291 in the data;
 *     undamped ones included);
 *     step(sys, Tf): dt = Tf/n, n = round(Tf/min(Tf/100, that bound)),
 *     at most 5e4 intervals;
 *   - static models: dt = 0.01 and 50 samples (discrete: one time unit,
 *     2 samples at least); a defective eigenvector
 *     basis (repeated poles): dt = 0.01 (or the bound above if smaller);
 *     only undamped modes: dt = pi/(10 w_max) or 0.01, 5000 steps;
 *   - with undamped modes the horizon is T (5000 steps at most); discrete:
 *     1e5 steps; unstable models (provisional): the time in which the
 *     fastest unstable mode grows by GROWTH (data: 10^25.2 and 10^25.7);
 *   - stable models (measured structure, round 8): the response is
 *     followed in blocks of 10 samples up to the block kb in which it
 *     settles; step returns floor(1.15 * 10 kb) steps (at least 100;
 *     discrete: 20) and stepinfo works on 10 max(ceil(4 kb/3), kb + 5)
 *     samples. Every lattice length and every stepinfo horizon of the
 *     data has this form. The settling test is provisional: the last
 *     sample at which a channel is outside HOR_TOL (0.008) times its
 *     largest error, HOR_TOL1 (5e-4) when the largest residue of a channel
 *     of a continuous model belongs to a real mode and the others are
 *     small: below LONE_SAME (0.045) times it for a real mode whose error
 *     term has the same sign, below LONE_OPP (0.015) for the opposite sign
 *     or a complex mode (round-9 sweeps: lone at 0.04 and short at 0.05
 *     with the same sign, lone at 0.0127 and short at 0.0169 with the
 *     opposite sign). MATLAB follows such responses much longer. No test
 *     on the output, on block maxima, on block ends or on the states of
 *     MATLAB's realization explains the measured k with one tolerance (a
 *     damping sweep moves k from 14 to 9 between zeta = 0.58 and 0.59);
 *     the rule reproduces 103 of the 186 measured continuous horizons
 *     (142 within one block).
 *
 * stepinfo (measured): rise from y(1) to yfinal with linear interpolation
 * (discrete: the first sample at the level); settling: the last sample
 * with |y - yfinal| > ST max|y - yfinal|, interpolated to the band
 * (discrete: the next sample); overshoot and undershoot relative to 0
 * and yfinal; SettlingMin/Max over the samples from the end of the rise;
 * peak max|y| at its first sample. Unstable models: NaN, peak Inf. This
 * is ctrl_ss_stepinfo_grid; ctrl_ss_stepinfo (ctrl_stepinfo.c) gives the
 * characteristics of the exact response instead.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define RES_REL   0.1      /* significant mode: residue >= RES_REL * largest */
#define RES_TIE   1e-9     /* a ratio within it of RES_REL is a tie: not significant */
#define ZETA_OSC  0.2      /* lightly damped mode (damping below it) bounds dt */
#define COND_DEF  1e8      /* eigenvector condition above it: defective */
#define HOR_TOL   0.008    /* provisional: settling tolerance of the horizon */
#define HOR_TOL1  5e-4     /* provisional: the same for a lone real mode */
#define LONE_SAME 0.045    /* lone mode: other real modes of the same sign below it */
#define LONE_OPP  0.015    /* ... of the opposite sign (and complex ones) below it */
#define HOR_BLK   10       /* the horizon grows in blocks of 10 samples */
#define HOR_EXT   1.15     /* step horizon: 1.15 times the settling blocks */
#define GROWTH    1e25     /* provisional: unstable horizon growth */
#define MAXSTEP_C 5000
#define MAXINT_TF 50000.0  /* step(sys, Tf): at most 5e4 intervals */
#define MAXSTEP_D 100000

static double nan_val(void)
{
    volatile double z = 0.0;
    return z / z;
}

static double cabs2(ctrl_cplx a) { return hypot(a.re, a.im); }

/* discrete-time recursion model of s at step dt (explicit; continuous
 * models discretized with ZOH) */
static int stepper(ctrl_ss *d, const ctrl_ss *s, double dt, ctrl_arena *ar)
{
    ctrl_ss e;
    CTRL_TRY(ctrl_ss_explicit(&e, s, ar));
    if (e.Ts == 0.0 && e.nx > 0) {
        if (!(dt > 0.0)) return CTRL_E_ARG;
        return ctrl_ss_c2d(d, &e, dt, CTRL_C2D_ZOH, 0.0, ar);
    }
    *d = e;
    return CTRL_OK;
}

/* run the recursion of d for nt samples: y (nt*ny*nu), x (nt*nx*nu or NULL) */
static int recur(double *y, double *x, const ctrl_ss *d, ctrl_int nt, ctrl_arena *ar)
{
    ctrl_int n = d->nx, p = d->ny, m = d->nu, k, i, j;
    double *X, *Xn, *Y, *t;
    size_t mark = ctrl_arena_mark(ar);
    X = ctrl_arena_doubles(ar, n * m + 1);
    Xn = ctrl_arena_doubles(ar, n * m + 1);
    Y = ctrl_arena_doubles(ar, p * m + 1);
    if (!X || !Xn || !Y) FAIL(CTRL_E_NOMEM);
    ctrl__mzero(n, m, X, CTRL_LD(n));
    for (k = 0; k < nt; ++k) {
        ctrl__mcopy(p, m, d->D, CTRL_LD(p), Y, CTRL_LD(p));
        ctrl__gemm("N", "N", p, m, n, 1.0, d->C, CTRL_LD(p), X, CTRL_LD(n), 1.0, Y, CTRL_LD(p));
        for (j = 0; j < m; ++j)
            for (i = 0; i < p; ++i) y[k + nt * (i + p * j)] = Y[i + p * j];
        if (x)
            for (j = 0; j < m; ++j)
                for (i = 0; i < n; ++i) x[k + nt * (i + n * j)] = X[i + n * j];
        if (k + 1 < nt && n > 0) {
            ctrl__mcopy(n, m, d->B, n, Xn, n);
            ctrl__gemm("N", "N", n, m, n, 1.0, d->A, n, X, n, 1.0, Xn, n);
            t = X; X = Xn; Xn = t;
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_step(double *y, double *x, const ctrl_ss *s, double dt, ctrl_int nt, ctrl_arena *ar)
{
    ctrl_ss d;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (!s || !y || nt < 0) return CTRL_E_ARG;
    st = stepper(&d, s, dt, ar);
    if (st) FAIL(st);
    st = recur(y, x, &d, nt, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

/* minimum-norm least-squares solution of M x = r (n-by-n), by the SVD
 * (singular values below n eps s_max dropped) */
static int pinv_solve(double *x, const double *M, const double *r, ctrl_int n, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lint ln = n, lw = 5 * n + 64, info = 0;
    double *W = ctrl_arena_doubles(ar, n * n + 1), *U = ctrl_arena_doubles(ar, n * n + 1),
           *Vt = ctrl_arena_doubles(ar, n * n + 1), *sv = ctrl_arena_doubles(ar, n + 1),
           *wk = ctrl_arena_doubles(ar, (ctrl_int)lw), *c = ctrl_arena_doubles(ar, n + 1), tol;
    ctrl_int i, k;
    if (!W || !U || !Vt || !sv || !wk || !c) FAIL(CTRL_E_NOMEM);
    memcpy(W, M, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dgesvd)("A", "A", &ln, &ln, W, &ln, sv, U, &ln, Vt, &ln, wk, &lw, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    tol = (double)n * DBL_EPSILON * (n > 0 ? sv[0] : 0.0);
    for (k = 0; k < n; ++k) {
        double a = 0.0;
        for (i = 0; i < n; ++i) a += U[i + k * n] * r[i];
        c[k] = sv[k] > tol ? a / sv[k] : 0.0;
    }
    for (i = 0; i < n; ++i) {
        double a = 0.0;
        for (k = 0; k < n; ++k) a += Vt[k + i * n] * c[k];
        x[i] = a;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_step_cfg(double *y, double *x, const ctrl_ss *s, double dt, ctrl_int nt,
                     const double *U, const double *dU, double Td, const double *x0,
                     ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss e, d, d1, d2;
    ctrl_int n, p, m, k, i, j, ksw = -1;
    double *X, *Xn, *xs, *u0, *u1, *uk, tau1 = 0.0;
    int st, disc, split = 0;
    if (!s || !y || nt < 0 || !(Td >= 0.0)) return CTRL_E_ARG;
    st = ctrl_ss_explicit(&e, s, ar);
    if (st) FAIL(st);
    n = e.nx;
    p = e.ny;
    m = e.nu;
    if (x0 && n != s->nx) FAIL(CTRL_E_NOTIMPL);    /* states changed by the reduction */
    disc = e.Ts != 0.0;
    d = e;
    if (!disc && n > 0) {
        if (!(dt > 0.0)) FAIL(CTRL_E_ARG);
        st = ctrl_ss_c2d(&d, &e, dt, CTRL_C2D_ZOH, 0.0, ar);
        if (st) FAIL(st);
    }
    /* the sample at which the input changes, and the split of the interval
     * before it when Td is between samples (continuous) */
    {
        double T = disc ? (e.Ts > 0.0 ? e.Ts : 1.0) : dt;
        double q = T > 0.0 ? Td / T : 0.0;
        ctrl_int kc = (ctrl_int)ceil(q - 1e-9);
        ksw = kc;
        if (!disc && n > 0 && fabs(q - floor(q + 0.5)) > 1e-9 && Td > 0.0) {
            split = 1;
            tau1 = Td - floor(q) * dt;
            st = ctrl_ss_c2d(&d1, &e, tau1, CTRL_C2D_ZOH, 0.0, ar);
            if (!st) st = ctrl_ss_c2d(&d2, &e, dt - tau1, CTRL_C2D_ZOH, 0.0, ar);
            if (st) FAIL(st);
        }
    }
    X = ctrl_arena_doubles(ar, n + 1);
    Xn = ctrl_arena_doubles(ar, n + 1);
    xs = ctrl_arena_doubles(ar, n + 1);
    u0 = ctrl_arena_doubles(ar, m + 1);
    u1 = ctrl_arena_doubles(ar, m + 1);
    if (!X || !Xn || !xs || !u0 || !u1) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < m; ++i) u0[i] = U ? U[i] : 0.0;
    /* x(0): given, or the steady state for the bias */
    if (x0) memcpy(xs, x0, (size_t)n * sizeof(double));
    else if (n > 0) {
        double *M = ctrl_arena_doubles(ar, n * n), *r = ctrl_arena_doubles(ar, n);
        int nz = 0;
        if (!M || !r) FAIL(CTRL_E_NOMEM);
        for (i = 0; i < m; ++i) nz |= u0[i] != 0.0;
        for (i = 0; i < n; ++i) {
            double a = 0.0;
            for (j = 0; j < m; ++j) a += e.B[i + j * n] * u0[j];
            r[i] = disc ? a : -a;
        }
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i)
                M[i + j * n] = (disc ? (i == j ? 1.0 : 0.0) - e.A[i + j * n] : e.A[i + j * n]);
        if (!nz) for (i = 0; i < n; ++i) xs[i] = 0.0;
        else {
            st = pinv_solve(xs, M, r, n, ar);
            if (st) FAIL(st);
        }
    }
    for (j = 0; j < m; ++j) {
        for (i = 0; i < m; ++i) u1[i] = u0[i];
        u1[j] += dU ? dU[j] : 1.0;
        memcpy(X, xs, (size_t)n * sizeof(double));
        for (k = 0; k < nt; ++k) {
            uk = k >= ksw ? u1 : u0;
            for (i = 0; i < p; ++i) {
                double a = 0.0;
                ctrl_int q;
                for (q = 0; q < n; ++q) a += e.C[i + q * p] * X[q];
                for (q = 0; q < m; ++q) a += e.D[i + q * p] * uk[q];
                y[k + nt * (i + p * j)] = a;
            }
            if (x)
                for (i = 0; i < n; ++i) x[k + nt * (i + n * j)] = X[i];
            if (k + 1 < nt && n > 0) {
                const ctrl_ss *sd = &d;
                double *t;
                ctrl_int q;
                if (split && k + 1 == ksw) {
                    /* Td inside (t_k, t_k+1): tau1 at u0, then the rest at u1 */
                    for (i = 0; i < n; ++i) {
                        double a = 0.0;
                        for (q = 0; q < n; ++q) a += d1.A[i + q * n] * X[q];
                        for (q = 0; q < m; ++q) a += d1.B[i + q * n] * u0[q];
                        Xn[i] = a;
                    }
                    t = X; X = Xn; Xn = t;
                    sd = &d2;
                    uk = u1;
                }
                for (i = 0; i < n; ++i) {
                    double a = 0.0;
                    for (q = 0; q < n; ++q) a += sd->A[i + q * n] * X[q];
                    for (q = 0; q < m; ++q) a += sd->B[i + q * n] * uk[q];
                    Xn[i] = a;
                }
                t = X; X = Xn; Xn = t;
            }
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_step_nx(ctrl_int *nx, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_ss e;
    size_t mark = ctrl_arena_mark(ar);
    int st = ctrl_ss_explicit(&e, s, ar);
    *nx = st ? 0 : e.nx;
    ctrl_arena_release(ar, mark);
    return st;
}

/* modes of the explicit model e: ev (n), step residue sizes per channel
 * res[k + n (i + p j)] = |(C v_k)_i| |(w_k B)_j| / |lambda_k| (discrete:
 * / |1 - lambda_k|; 0 for a zero divisor), their signs sgn (+-1 for a real
 * mode, 0 for a complex one) and the 1-norm condition of the eigenvector
 * basis (Inf if singular) */
int ctrl__step_modes(ctrl_cplx *ev, double *res, signed char *sgn, double *cond, const ctrl_ss *e,
                     int discrete, ctrl_arena *ar)
{
    ctrl_int n = e->nx, p = e->ny, m = e->nu, i, j, k, q;
    ctrl_lint ln = n, lwork = 8 * n + 64, info = 0, one = 1;
    double *W, *wr, *wi, *VR, *work, *cv, *wb, *cr, *br, dummy = 0.0, nv = 0.0, ni = 0.0;
    ctrl_cplx *V, *Vi;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    W = ctrl_arena_doubles(ar, n * n);
    wr = ctrl_arena_doubles(ar, n);
    wi = ctrl_arena_doubles(ar, n);
    VR = ctrl_arena_doubles(ar, n * n);
    work = ctrl_arena_doubles(ar, lwork);
    cv = ctrl_arena_doubles(ar, p + 1);
    wb = ctrl_arena_doubles(ar, m + 1);
    cr = ctrl_arena_doubles(ar, p + 1);
    br = ctrl_arena_doubles(ar, m + 1);
    V = ctrl_arena_cplx(ar, n * n);
    Vi = ctrl_arena_cplx(ar, n * n);
    if (!W || !wr || !wi || !VR || !work || !cv || !wb || !cr || !br || !V || !Vi)
        FAIL(CTRL_E_NOMEM);
    memcpy(W, e->A, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dgeev)("N", "V", &ln, W, &ln, wr, wi, &dummy, &one, VR, &ln,
                    work, &lwork, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    for (j = 0; j < n; ++j) {
        ev[j].re = wr[j];
        ev[j].im = wi[j];
        if (wi[j] != 0.0 && j + 1 < n) {
            for (i = 0; i < n; ++i) {
                V[i + j * n].re = VR[i + j * n];
                V[i + j * n].im = VR[i + (j + 1) * n];
                V[i + (j + 1) * n].re = VR[i + j * n];
                V[i + (j + 1) * n].im = -VR[i + (j + 1) * n];
            }
            ev[j + 1].re = wr[j + 1];
            ev[j + 1].im = wi[j + 1];
            ++j;
        } else {
            for (i = 0; i < n; ++i) {
                V[i + j * n].re = VR[i + j * n];
                V[i + j * n].im = 0.0;
            }
        }
    }
    for (j = 0; j < n; ++j) {
        double cs = 0.0;
        for (i = 0; i < n; ++i) cs += cabs2(V[i + j * n]);
        if (cs > nv) nv = cs;
    }
    /* Vi = inv(V) (V copied into W's place) */
    {
        ctrl_cplx *Vc = ctrl_arena_cplx(ar, n * n);
        if (!Vc) FAIL(CTRL_E_NOMEM);
        memcpy(Vc, V, (size_t)(n * n) * sizeof(ctrl_cplx));
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                Vi[i + j * n].re = (i == j) ? 1.0 : 0.0;
                Vi[i + j * n].im = 0.0;
            }
        st = ctrl__zsolve(n, n, Vc, n, Vi, n, ar);
        if (st == CTRL_E_SINGULAR) {
            *cond = HUGE_VAL;
            for (i = 0; i < n * p * m; ++i) {
                res[i] = 0.0;
                sgn[i] = 0;
            }
            ctrl_arena_release(ar, mark);
            return CTRL_OK;
        }
        if (st) FAIL(st);
    }
    for (j = 0; j < n; ++j) {
        double cs = 0.0;
        for (i = 0; i < n; ++i) cs += cabs2(Vi[i + j * n]);
        if (cs > ni) ni = cs;
    }
    *cond = nv * ni;
    for (k = 0; k < n; ++k) {
        double lam = discrete ? hypot(1.0 - ev[k].re, ev[k].im) : cabs2(ev[k]);
        for (i = 0; i < p; ++i) {          /* |(C v_k)_i| */
            double re = 0.0, im = 0.0;
            for (q = 0; q < n; ++q) {
                re += e->C[i + p * q] * V[q + k * n].re;
                im += e->C[i + p * q] * V[q + k * n].im;
            }
            cv[i] = hypot(re, im);
            cr[i] = re;
        }
        for (j = 0; j < m; ++j) {          /* |(w_k B)_j|, w_k = row k of inv(V) */
            double re = 0.0, im = 0.0;
            for (q = 0; q < n; ++q) {
                re += Vi[k + q * n].re * e->B[q + n * j];
                im += Vi[k + q * n].im * e->B[q + n * j];
            }
            wb[j] = hypot(re, im);
            br[j] = re;
        }
        for (j = 0; j < m; ++j)
            for (i = 0; i < p; ++i) {
                double sr = cr[i] * br[j] * ev[k].re;
                res[k + n * (i + p * j)] = lam > 0.0 ? cv[i] * wb[j] / lam : 0.0;
                sgn[k + n * (i + p * j)] = (signed char)(ev[k].im != 0.0 ? 0 : (sr > 0.0) - (sr < 0.0));
            }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* modal estimates of a continuous explicit model:
 *   *T      ln(100)/sigma_min over the significant modes that are not
 *           undamped (stable and unstable), times 100 with undamped modes;
 *           0 if there is none;
 *   *sfast  largest significant |Re| (0 if none);
 *   *wosc   largest |lambda| of a significant lightly damped complex mode
 *           (damping ratio below ZETA_OSC, undamped ones included; 0 if
 *           none);
 *   *sunst  largest Re of an unstable mode;
 *   *undamped, *unstable, *defective;
 *   lone[ch] 1 if the largest residue of channel ch belongs to a real
 *           mode and every other residue is below LONE_SAME (a real mode
 *           with a residue of the same sign) or LONE_OPP (opposite sign or
 *           complex) times it (no defective basis).
 * A mode is significant if in some channel its residue is at least
 * RES_REL times the largest residue of the stable modes of that channel
 * (of all modes that are not undamped when the channel has no stable
 * mode; undamped modes are compared with all modes of the channel). */
static int estimates(double *T, double *sfast, double *wosc, double *sunst, int *undamped,
                     int *unstable, int *defective, char *lone, const ctrl_ss *e,
                     ctrl_arena *ar)
{
    ctrl_int n = e->nx, nch = e->ny * e->nu, i, ch;
    ctrl_cplx *ev;
    double *res, *rst, *rall, *rnd, cond, smin = HUGE_VAL, scale = 0.0;
    char *kind, *sig;   /* kind: 0 stable, 1 unstable, 2 undamped */
    signed char *sgn;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *T = 0.0;
    *sfast = 0.0;
    *wosc = 0.0;
    *sunst = 0.0;
    *undamped = *unstable = *defective = 0;
    ev = ctrl_arena_cplx(ar, n);
    res = ctrl_arena_doubles(ar, n * nch + 1);
    rst = ctrl_arena_doubles(ar, nch + 1);
    rall = ctrl_arena_doubles(ar, nch + 1);
    rnd = ctrl_arena_doubles(ar, nch + 1);
    kind = (char *)ctrl_arena_alloc(ar, (size_t)n + 1);
    sig = (char *)ctrl_arena_alloc(ar, (size_t)n + 1);
    sgn = (signed char *)ctrl_arena_alloc(ar, (size_t)(n * nch) + 1);
    if (!ev || !res || !rst || !rall || !rnd || !kind || !sig || !sgn) FAIL(CTRL_E_NOMEM);
    st = ctrl__step_modes(ev, res, sgn, &cond, e, 0, ar);
    if (st) FAIL(st);
    for (i = 0; i < n; ++i)
        if (cabs2(ev[i]) > scale) scale = cabs2(ev[i]);
    *defective = !(cond < COND_DEF);
    for (i = 0; i < n; ++i) {
        double sg = fabs(ev[i].re);
        if (sg <= 1e-9 * (1.0 + scale)) {
            kind[i] = 2;
            *undamped = 1;
        } else if (ev[i].re > 0.0) {
            kind[i] = 1;
            *unstable = 1;
            if (ev[i].re > *sunst) *sunst = ev[i].re;
        } else {
            kind[i] = 0;
        }
    }
    for (ch = 0; ch < nch; ++ch) {
        rst[ch] = rnd[ch] = rall[ch] = 0.0;
        for (i = 0; i < n; ++i) {
            double r = res[i + n * ch];
            if (kind[i] == 0 && r > rst[ch]) rst[ch] = r;
            if (kind[i] != 2 && r > rnd[ch]) rnd[ch] = r;
            if (r > rall[ch]) rall[ch] = r;
        }
    }
    for (i = 0; i < n; ++i) {
        sig[i] = (char)*defective;
        for (ch = 0; ch < nch && !sig[i]; ++ch) {
            double r = res[i + n * ch], ref;
            if (kind[i] == 2) ref = rall[ch];
            else ref = rst[ch] > 0.0 ? rst[ch] : rnd[ch];
            if (ref > 0.0 && r >= RES_REL * (1.0 + RES_TIE) * ref) sig[i] = 1;
        }
    }
    for (ch = 0; ch < nch; ++ch) {
        ctrl_int i0 = -1;
        int ok;
        for (i = 0; i < n; ++i)
            if (rall[ch] > 0.0 && res[i + n * ch] == rall[ch]) {
                i0 = i;
                break;
            }
        ok = !*defective && i0 >= 0 && ev[i0].im == 0.0;
        for (i = 0; i < n && ok; ++i) {
            double lim;
            if (i == i0) continue;
            lim = (sgn[i + n * ch] != 0 && sgn[i + n * ch] == sgn[i0 + n * ch]) ? LONE_SAME : LONE_OPP;
            if (res[i + n * ch] >= lim * rall[ch]) ok = 0;
        }
        lone[ch] = (char)ok;
    }
    for (i = 0; i < n; ++i) {
        double sg = fabs(ev[i].re);
        if (!sig[i]) continue;
        if (ev[i].im != 0.0 && sg < ZETA_OSC * cabs2(ev[i]) && cabs2(ev[i]) > *wosc)
            *wosc = cabs2(ev[i]);
        if (kind[i] == 2) continue;
        if (sg > *sfast) *sfast = sg;
        if (sg < smin) smin = sg;
    }
    if (smin < HUGE_VAL) *T = log(100.0) / smin * (*undamped ? 100.0 : 1.0);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* settling of a stable model: *ns = the number of steps after which every
 * channel ch stays within htol[ch] times its largest error (simulated over
 * nmax samples) */
static int settle_steps(ctrl_int *ns, const ctrl_ss *d, const double *yf, const double *htol,
                        ctrl_int nmax, ctrl_arena *ar)
{
    ctrl_int p = d->ny, m = d->nu, ch, k, last = 0;
    double *y;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    y = ctrl_arena_doubles(ar, nmax * p * m + 1);
    if (!y) FAIL(CTRL_E_NOMEM);
    st = recur(y, NULL, d, nmax, ar);
    if (st) FAIL(st);
    for (ch = 0; ch < p * m; ++ch) {
        const double *c = y + (size_t)nmax * ch;
        double emax = 0.0, tol;
        for (k = 0; k < nmax; ++k)
            if (fabs(c[k] - yf[ch]) > emax) emax = fabs(c[k] - yf[ch]);
        tol = htol[ch] * emax;
        for (k = nmax - 1; k > last; --k)
            if (fabs(c[k] - yf[ch]) > tol) { last = k; break; }
    }
    *ns = last + 1;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* stable with a margin: poles within 1e-9 of the stability boundary
 * (a discrete integrator computed as 1 - eps) count as unstable */
int ctrl__stable_margin(int *stable, const ctrl_ss *s, ctrl_arena *ar)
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
        double r = cabs2(p[i]);
        if (s->Ts == 0.0 ? !(p[i].re < -1e-9 * (r > 1.0 ? r : 1.0)) : !(r < 1.0 - 1e-9))
            *stable = 0;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_stepgrid(double *dt, ctrl_int *nt, ctrl_int *ninfo, const ctrl_ss *s,
                     double tfinal, ctrl_arena *ar)
{
    ctrl_ss e, d;
    ctrl_int nset = 0, nmin, nmax, nch, ch, kb, mb;
    double T, sfast, sunst, *yf, *htol;
    char *lone;
    int undamped, unstable, defective, st;
    size_t mark = ctrl_arena_mark(ar);
    st = ctrl_ss_explicit(&e, s, ar);
    if (st) FAIL(st);
    nch = e.ny * e.nu;
    htol = ctrl_arena_doubles(ar, nch + 1);
    lone = (char *)ctrl_arena_alloc(ar, (size_t)nch + 1);
    if (!htol || !lone) FAIL(CTRL_E_NOMEM);
    for (ch = 0; ch < nch; ++ch) lone[ch] = 0;
    if (e.Ts != 0.0) {
        /* discrete: the sample time */
        double Ts = e.Ts > 0.0 ? e.Ts : 1.0;
        int stable;
        *dt = Ts;
        if (tfinal > 0.0) {
            *nt = (ctrl_int)floor(tfinal / Ts * (1.0 + 4.0 * DBL_EPSILON)) + 1;
            *ninfo = *nt;
            FAIL(CTRL_OK);
        }
        if (e.nx == 0) {
            /* static: one time unit (data: Ts = 0.1 and 1), 2 samples at least */
            double nr = floor(1.0 / Ts * (1.0 + 4.0 * DBL_EPSILON)) + 1.0;
            *nt = *ninfo = nr < 2.0 ? 2 : (nr > (double)MAXSTEP_D ? MAXSTEP_D : (ctrl_int)nr);
            FAIL(CTRL_OK);
        }
        st = ctrl__stable_margin(&stable, &e, ar);
        if (st) FAIL(st);
        if (!stable) {
            /* undamped: 1e5 steps; unstable: growth by GROWTH (provisional) */
            double rmax = 0.0;
            ctrl_cplx *pz = ctrl_arena_cplx(ar, e.nx);
            ctrl_int np, i;
            if (!pz) FAIL(CTRL_E_NOMEM);
            st = ctrl_ss_pole(pz, &np, &e, ar);
            if (st) FAIL(st);
            for (i = 0; i < np; ++i)
                if (cabs2(pz[i]) > rmax) rmax = cabs2(pz[i]);
            if (rmax > 1.0 + 1e-9) {
                double k = ceil(log(GROWTH) / log(rmax));
                *nt = *ninfo = (k < (double)MAXSTEP_D ? (ctrl_int)k : MAXSTEP_D) + 1;
            } else {
                *nt = *ninfo = MAXSTEP_D + 1;
            }
            FAIL(CTRL_OK);
        }
        nmin = 20;
        nmax = 200;
        d = e;
    } else {
        double dtf, dto, wosc;
        if (e.nx == 0) {
            if (tfinal > 0.0) { *dt = tfinal / 100.0; *nt = *ninfo = 101; }
            else { *dt = 0.01; *nt = *ninfo = 50; }
            FAIL(CTRL_OK);
        }
        st = estimates(&T, &sfast, &wosc, &sunst, &undamped, &unstable, &defective, lone, &e,
                       ar);
        if (st) FAIL(st);
        dtf = sfast > 0.0 ? log(100.0) / (50.0 * sfast) : HUGE_VAL;
        dto = wosc > 0.0 ? 3.14159265358979323846 / (10.0 * wosc) : HUGE_VAL;
        if (dto < dtf) dtf = dto;
        if (tfinal > 0.0) {
            double d0 = tfinal / 100.0 < dtf ? tfinal / 100.0 : dtf;
            double nr = floor(tfinal / d0 + 0.5);
            ctrl_int n;
            if (nr > MAXINT_TF) nr = MAXINT_TF;       /* 5e4 intervals at most */
            n = (ctrl_int)nr;
            if (n < 1) n = 1;
            *dt = tfinal / (double)n;
            *nt = *ninfo = n + 1;
            FAIL(CTRL_OK);
        }
        if (defective) {
            *dt = 0.01 < dtf ? 0.01 : dtf;            /* repeated poles */
        } else if (T > 0.0) {
            *dt = T / 100.0 < dtf ? T / 100.0 : dtf;
        } else {
            /* only undamped modes: the oscillation (or 0.01) */
            *dt = dtf < HUGE_VAL ? dtf : 0.01;
        }
        if (undamped || unstable) {
            /* undamped: horizon T, 5000 steps at most (only undamped modes:
             * 5000 steps); unstable: growth by GROWTH (provisional) */
            double hz;
            ctrl_int n;
            if (undamped) hz = T > 0.0 ? T : (double)MAXSTEP_C * *dt;
            else hz = log(GROWTH) / sunst;
            n = (ctrl_int)floor(hz / *dt + 0.5);
            if (undamped && n > MAXSTEP_C) { n = MAXSTEP_C; *dt = hz / (double)n; }
            if (n < 1) n = 1;
            *nt = *ninfo = n + 1;
            FAIL(CTRL_OK);
        }
        if (!(T > 0.0)) T = 100.0 * *dt;
        nmin = 100;
        nmax = (ctrl_int)ceil(20.0 * T / *dt) + 2;
        if (nmax < 400) nmax = 400;
        if (nmax > 20 * MAXSTEP_C) nmax = 20 * MAXSTEP_C;
        st = ctrl_ss_c2d(&d, &e, *dt, CTRL_C2D_ZOH, 0.0, ar);
        if (st) FAIL(st);
    }
    /* stable: settling in blocks of HOR_BLK samples (tolerance provisional),
     * step horizon floor(HOR_EXT * HOR_BLK * kb) samples, stepinfo horizon
     * HOR_BLK * max(ceil(4 kb/3), kb + 5) samples */
    yf = ctrl_arena_doubles(ar, nch + 1);
    if (!yf) FAIL(CTRL_E_NOMEM);
    st = ctrl_ss_dcgain(yf, &e, ar);
    if (st) FAIL(st);
    for (ch = 0; ch < nch; ++ch) htol[ch] = lone[ch] ? HOR_TOL1 : HOR_TOL;
    for (;;) {
        st = settle_steps(&nset, &d, yf, htol, nmax, ar);
        if (st) FAIL(st);
        if (nset < nmax - 1 || nmax >= MAXSTEP_D) break;
        nmax *= 4;
    }
    kb = (nset + HOR_BLK - 1) / HOR_BLK;
    if (kb < 1) kb = 1;
    while (e.Ts == 0.0 && floor(HOR_EXT * (double)(HOR_BLK * kb)) < (double)nmin) ++kb;
    *nt = (ctrl_int)floor(HOR_EXT * (double)(HOR_BLK * kb));
    if (*nt < nmin) *nt = nmin;
    *nt += 1;
    mb = (4 * kb + 2) / 3;
    if (mb < kb + 5) mb = kb + 5;
    *ninfo = HOR_BLK * mb;
    if (*ninfo < *nt) *ninfo = *nt;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* settling time of the band tol: the last sample outside it, interpolated
 * (continuous) or the next sample (discrete); none: 0 (classes/stepinfo/
 * double: MATLAB 0 for stepinfo(2.5), t = 1); the last sample: NaN */
static double si_band(const double *y, const double *t, ctrl_int ns, double yf, double tol,
                      int discrete)
{
    ctrl_int k, kout = -1;
    for (k = ns - 1; k >= 0; --k)
        if (fabs(y[k] - yf) > tol) { kout = k; break; }
    if (kout < 0) return 0.0;
    if (kout == ns - 1) return nan_val();
    if (discrete) return t[kout + 1];
    {
        double e0 = fabs(y[kout] - yf), e1 = fabs(y[kout + 1] - yf);
        return t[kout] + (e0 - tol) / (e0 - e1) * (t[kout + 1] - t[kout]);
    }
}

void ctrl_stepinfo_data(ctrl_stepinfo *si, const double *y, const double *t, ctrl_int ns,
                        double yf, double stt, const double rt[2], int discrete)
{
    ctrl_stepinfo_data_v(si, y, t, ns, yf, 0.0, stt, rt, discrete, CTRL_SI_PRE2021B);
}

void ctrl_stepinfo_data_v(ctrl_stepinfo *si, const double *y, const double *t, ctrl_int ns,
                          double yf, double yi, double stt, const double rt[2], int discrete,
                          int mode)
{
    ctrl_int k, ip = 0, i10 = -1, i90 = -1;
    double nan = nan_val(), peak = -1.0, emax = 0.0, y0, dy, sg, ymax, ymin, base;
    double t10, t90;
    int data = (mode & CTRL_SI_DATA) != 0;
    mode &= ~CTRL_SI_DATA;
    if (mode != CTRL_SI_R2021B) yi = 0.0;
    if (ns <= 0 || !(yf == yf) || fabs(yf) == HUGE_VAL || !(yi == yi) || fabs(yi) == HUGE_VAL) {
        si->rise = si->settle = si->trans = si->smin = si->smax = nan;
        si->overshoot = si->undershoot = nan;
        si->peak = si->tpeak = HUGE_VAL;
        return;
    }
    /* peak: of |y| (of |y - yinit| from R2021b) */
    for (k = 0; k < ns; ++k)
        if (fabs(y[k] - yi) > peak) { peak = fabs(y[k] - yi); ip = k; }
    si->peak = peak;
    si->tpeak = t[ip];
    /* overshoot / undershoot of (y - yinit)/(yfinal - yinit) (MATLAB max/min
     * ignore NaN) */
    ymax = -HUGE_VAL;
    ymin = HUGE_VAL;
    for (k = 0; k < ns; ++k) {
        double r = (y[k] - yi) / (yf - yi);
        if (r == r) {
            if (r > ymax) ymax = r;
            if (r < ymin) ymin = r;
        }
    }
    si->overshoot = (ymax > -HUGE_VAL && ymax - 1.0 > 0.0) ? 100.0 * (ymax - 1.0) : 0.0;
    si->undershoot = (ymin < HUGE_VAL && ymin < 0.0) ? -100.0 * ymin : -0.0;
    /* settling: band ST max|y - yf| (TransientTime from R2021b); from
     * R2021b SettlingTime has the band ST |yf - yinit| */
    for (k = 0; k < ns; ++k)
        if (fabs(y[k] - yf) > emax) emax = fabs(y[k] - yf);
    si->trans = si_band(y, t, ns, yf, stt * emax, discrete);
    if (mode == CTRL_SI_R2021B)
        si->settle = si_band(y, t, ns, yf, stt * fabs(yf - yi), discrete);
    else
        si->settle = si->trans;
    /* rise from y(1) (yinit from R2021b) to yf */
    base = mode == CTRL_SI_R2021B ? yi : y[0];
    y0 = base;
    dy = yf - y0;
    sg = dy > 0.0 ? 1.0 : (dy < 0.0 ? -1.0 : 0.0);
    if (dy == 0.0 && data) {
        /* data form, no rise (MATLAB: RiseTime NaN for stepinfo(2.5)); the
         * settling range from the start */
        si->rise = nan;
        si->smin = HUGE_VAL;
        si->smax = -HUGE_VAL;
        for (k = 0; k < ns; ++k) {
            if (y[k] < si->smin) si->smin = y[k];
            if (y[k] > si->smax) si->smax = y[k];
        }
        return;
    }
    for (k = 0; k < ns && (i10 < 0 || i90 < 0); ++k) {
        double z = (y[k] - y0) * sg;
        if (i10 < 0 && z >= rt[0] * fabs(dy)) i10 = k;
        if (i90 < 0 && z >= rt[1] * fabs(dy)) i90 = k;
    }
    if (i10 < 0 || i90 < 0) {
        si->rise = si->smin = si->smax = nan;
        return;
    }
    {
        double l10 = rt[0] * fabs(dy), l90 = rt[1] * fabs(dy);
        if (i10 == 0 || discrete) t10 = t[i10];
        else {
            double za = (y[i10 - 1] - y0) * sg, zb = (y[i10] - y0) * sg;
            t10 = t[i10 - 1] + (l10 - za) / (zb - za) * (t[i10] - t[i10 - 1]);
        }
        if (i90 == 0 || discrete) t90 = t[i90];
        else {
            double za = (y[i90 - 1] - y0) * sg, zb = (y[i90] - y0) * sg;
            t90 = t[i90 - 1] + (l90 - za) / (zb - za) * (t[i90] - t[i90 - 1]);
        }
    }
    si->rise = t90 - t10;
    si->smin = HUGE_VAL;
    si->smax = -HUGE_VAL;
    for (k = i90; k < ns; ++k) {
        if (y[k] < si->smin) si->smin = y[k];
        if (y[k] > si->smax) si->smax = y[k];
    }
}

int ctrl_ss_stepinfo_grid(ctrl_stepinfo *si, const ctrl_ss *s, double stt, const double rt[2],
                          ctrl_arena *ar)
{
    return ctrl_ss_stepinfo_grid_v(si, s, stt, rt, CTRL_SI_PRE2021B, ar);
}

int ctrl_ss_stepinfo_grid_v(ctrl_stepinfo *si, const ctrl_ss *s, double stt, const double rt[2],
                            int mode, ctrl_arena *ar)
{
    ctrl_int p = s->ny, m = s->nu, ch, k, nt, ninfo;
    double dt, *y, *t, *yf;
    int stable, st;
    size_t mark = ctrl_arena_mark(ar);
    st = ctrl__stable_margin(&stable, s, ar);
    if (st) FAIL(st);
    if (!stable) {
        double nan = nan_val();
        for (ch = 0; ch < p * m; ++ch) {
            si[ch].rise = si[ch].settle = si[ch].trans = si[ch].smin = si[ch].smax = nan;
            si[ch].overshoot = si[ch].undershoot = nan;
            si[ch].peak = si[ch].tpeak = HUGE_VAL;
        }
        FAIL(CTRL_OK);
    }
    st = ctrl_ss_stepgrid(&dt, &nt, &ninfo, s, 0.0, ar);
    if (st) FAIL(st);
    y = ctrl_arena_doubles(ar, ninfo * p * m + 1);
    t = ctrl_arena_doubles(ar, ninfo);
    yf = ctrl_arena_doubles(ar, p * m + 1);
    if (!y || !t || !yf) FAIL(CTRL_E_NOMEM);
    st = ctrl_ss_step(y, NULL, s, dt, ninfo, ar);
    if (st) FAIL(st);
    st = ctrl_ss_dcgain(yf, s, ar);
    if (st) FAIL(st);
    for (k = 0; k < ninfo; ++k) t[k] = (double)k * dt;
    for (ch = 0; ch < p * m; ++ch)
        ctrl_stepinfo_data_v(&si[ch], y + (size_t)ninfo * ch, t, ninfo, yf[ch], 0.0, stt, rt,
                             s->Ts != 0.0, mode);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
