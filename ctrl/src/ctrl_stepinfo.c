/*
 * ctrl_stepinfo.c - stepinfo(sys) of the exact step response.
 *
 * MATLAB's stepinfo(sys) reads the characteristics off the samples of
 * step(sys): one time grid for all channels, sized by the significant
 * modes, and a horizon that ends where the response has settled to its own
 * tolerance (ctrl_ss_stepinfo_grid in ctrl_time.c). Channels of very
 * different bandwidth suffer: a fast channel gets few samples per rise
 * (rise, settling and peak are off by a fraction of the grid step) and a
 * slow one may not settle within the horizon (NaN), its peak read at the
 * last sample.
 *
 * Here the characteristics are those of the response itself, the limit of
 * an infinitely fine grid and an infinite horizon:
 *   - each input column is followed separately, on a grid of steps h0 2^s
 *     that adapts to the modes alive in that column. Mode k with step
 *     residue r = |(C v_k)_i| |(w_k B)_j| / |lambda_k| in channel (i, j) is
 *     alive while r exp(-sigma_k t) > SI_ALIVE S_ij for some output i
 *     (S_ij: the largest residue of the channel or |yfinal - D|, whichever
 *     is larger, divided by cond(V)/n when the residues of an
 *     ill-conditioned eigenvector basis V cancel); the step is at most SI_RES/|lambda| of every live mode
 *     (about 60 samples per period of an oscillation), and the response is
 *     followed until no mode is alive. A defective eigenvector basis keeps
 *     every mode alive for (60 + 2n)/sigma_k. The transitions are exact,
 *     expm([A B; 0 0] h) for each step size, computed block by block in a
 *     block-diagonal form of A (real Schur form, groups of modes apart in
 *     |lambda| by more than SI_SPLIT decoupled by Sylvester equations, as
 *     bdschur): expm of a stiff A at a step of the slow modes scales the
 *     whole matrix by the fast ones and loses about 1e-11 per step;
 *   - the points of an output are the samples and its extrema: a change of
 *     sign of dy/dt = C (A x + B) between two samples is located by halving
 *     the step SI_NB times, so between two points the output is monotone;
 *   - peak, overshoot, undershoot and max|y - yfinal| come from the
 *     points; the first crossings of the rise levels and the last exit
 *     from the settling band are located by halving as well;
 *   - the limit t -> Inf counts as a point: yfinal belongs to SettlingMin
 *     and SettlingMax, and a response whose largest |y| stays below
 *     |yfinal| has Peak = |yfinal| at PeakTime = Inf (MATLAB gives the
 *     last sample of its horizon there; Inf is ctrl's chosen form).
 *     Points after a channel's own modes have died (all within SI_ALIVE
 *     of its scale) are part of that limit for the peak, overshoot,
 *     undershoot and SettlingMin/Max.
 * The definitions are MATLAB's (ctrl_stepinfo_data_v), by release:
 * before R2021b rise from y(0) to yfinal and settling band ST max|y -
 * yfinal|; from R2021b (CTRL_SI_R2021B) rise from yinit = 0, SettlingTime
 * of the band ST |yfinal| and TransientTime of the band ST max|y -
 * yfinal| (the earlier SettlingTime). Overshoot and undershoot relative
 * to yfinal and 0, SettlingMin/Max from the end of the rise, in both.
 * Differences below SI_NOISE times the channel scale (the larger of
 * max|y - yfinal| and |yfinal|) are rounding: no overshoot or undershoot
 * of that size, and a peak within it of |yfinal| is the limit.
 *
 * Discrete models: the response is its samples (MATLAB's discrete
 * semantics), followed until no mode is alive (r |z|^k with r = |C v||w B|
 * / |1 - z|), plus n samples.
 *
 * Static models, unstable ones and responses that would need more than
 * SI_CAP samples per input (damping ratio below about 1e-5) use the grid of
 * MATLAB (ctrl_ss_stepinfo_grid).
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define SI_RES    0.1        /* grid step: SI_RES / |lambda| of every live mode */
#define SI_RESMAX 0.8        /* coarsest grid tried before the fallback */
#define SI_ALIVE  1e-10      /* alive above SI_ALIVE times the channel scale */
#define SI_COND   1e8        /* eigenvector condition above it: defective */
#define SI_NB     45         /* halvings of a step when locating a point */
#define SI_CAP    2000000.0  /* samples per input */
#define SI_NOISE  1e-12      /* rounding level relative to the channel scale */
#define SI_SPLIT  2.0        /* block form: groups of modes apart by this factor in |lambda| */
#define SI_BDX    1e5        /* ... decoupled while the coupling solution stays below it */

static double si_nan(void)
{
    volatile double z = 0.0;
    return z / z;
}

/* transitions expm([A B; 0 0] h0 2^e), computed when first needed */
typedef struct {
    ctrl_int n, m, nb;
    const ctrl_int *b0;      /* block starts, b0[nb] = n */
    const double *A, *B;     /* block-diagonal A, B in its coordinates */
    double h0;
    int emin, emax;
    double **Phi, **Gam;
    ctrl_arena *ar;
} si_cache;

static int si_get(const double **Phi, const double **Gam, si_cache *c, int e)
{
    ctrl_int n = c->n, m = c->m, i, j, b;
    int k = e - c->emin, st;
    if (e < c->emin || e > c->emax) return CTRL_E_ARG;
    if (!c->Phi[k]) {
        double h = ldexp(c->h0, e), *M, *F, *P, *G;
        size_t mk;
        P = ctrl_arena_doubles(c->ar, n * n);
        G = ctrl_arena_doubles(c->ar, n * m + 1);
        if (!P || !G) return CTRL_E_NOMEM;
        for (i = 0; i < n * n; ++i) P[i] = 0.0;
        for (b = 0; b < c->nb; ++b) {
            ctrl_int r0 = c->b0[b], nk = c->b0[b + 1] - r0, N = nk + m;
            mk = ctrl_arena_mark(c->ar);
            M = ctrl_arena_doubles(c->ar, N * N);
            F = ctrl_arena_doubles(c->ar, N * N);
            if (!M || !F) {
                ctrl_arena_release(c->ar, mk);
                return CTRL_E_NOMEM;
            }
            for (i = 0; i < N * N; ++i) M[i] = 0.0;
            for (j = 0; j < nk; ++j)
                for (i = 0; i < nk; ++i) M[i + N * j] = c->A[(r0 + i) + n * (r0 + j)] * h;
            for (j = 0; j < m; ++j)
                for (i = 0; i < nk; ++i) M[i + N * (nk + j)] = c->B[(r0 + i) + n * j] * h;
            st = ctrl_expm(F, N, M, c->ar);
            if (st) {
                ctrl_arena_release(c->ar, mk);
                return st;
            }
            for (j = 0; j < nk; ++j)
                for (i = 0; i < nk; ++i) P[(r0 + i) + n * (r0 + j)] = F[i + N * j];
            for (j = 0; j < m; ++j)
                for (i = 0; i < nk; ++i) G[(r0 + i) + n * j] = F[i + N * (nk + j)];
            ctrl_arena_release(c->ar, mk);
        }
        c->Phi[k] = P;
        c->Gam[k] = G;
    }
    *Phi = c->Phi[k];
    *Gam = c->Gam[k];
    return CTRL_OK;
}

/* xo = P x + g (n; P block diagonal with blocks b0) */
static void si_step(double *xo, const double *P, const double *g, const double *x, ctrl_int n,
                    const ctrl_int *b0, ctrl_int nb)
{
    ctrl_int r, q, b;
    for (r = 0; r < n; ++r) xo[r] = g[r];
    for (b = 0; b < nb; ++b)
        for (q = b0[b]; q < b0[b + 1]; ++q) {
            double v = x[q];
            if (v != 0.0)
                for (r = b0[b]; r < b0[b + 1]; ++r) xo[r] += P[r + n * q] * v;
        }
}

/* block-diagonal form A = W blkdiag(T) W^-1, W = U S (U the Schur vectors,
 * S unit block upper triangular): T (n-by-n, zero outside the blocks),
 * Bz = W^-1 B, Cz = C W, block starts b0 (nb blocks, b0[nb] = n). The
 * modes are grouped by |lambda| (fastest first), a new group where the
 * next smaller |lambda| is SI_SPLIT times smaller; a group is decoupled
 * from the slower ones when the Sylvester solution X stays below SI_BDX
 * (else merged with the next group). Any failure leaves one block
 * (T = A). */
static int si_blocks(double *T, double *Bz, double *Cz, ctrl_int *b0, ctrl_int *nb,
                     const ctrl_ss *e, ctrl_arena *ar)
{
    ctrl_int n = e->nx, m = e->nu, p = e->ny, i, j, k, ng = 0, r0, r1;
    ctrl_lint ln = n, lwork = 8 * n + 64, sdim = 0, info = 0, msel = 0, liwork = 1;
    double *U, *wr, *wi, *work, *mag, *thr, *X, dum = 0.0;
    ctrl_lint *bwork, *sel, iwork = 0;
    ctrl_int *split;
    size_t mark = ctrl_arena_mark(ar);
    memcpy(T, e->A, (size_t)(n * n) * sizeof(double));
    memcpy(Bz, e->B, (size_t)(n * m) * sizeof(double));
    memcpy(Cz, e->C, (size_t)(p * n) * sizeof(double));
    b0[0] = 0;
    b0[1] = n;
    *nb = 1;
    U = ctrl_arena_doubles(ar, n * n);
    wr = ctrl_arena_doubles(ar, n);
    wi = ctrl_arena_doubles(ar, n);
    mag = ctrl_arena_doubles(ar, n);
    thr = ctrl_arena_doubles(ar, n + 1);
    work = ctrl_arena_doubles(ar, lwork);
    X = ctrl_arena_doubles(ar, n * n);
    bwork = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    sel = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    split = (ctrl_int *)ctrl_arena_alloc(ar, (size_t)(n + 1) * sizeof(ctrl_int));
    if (!U || !wr || !wi || !mag || !thr || !work || !X || !bwork || !sel || !split) {
        ctrl_arena_release(ar, mark);
        return CTRL_E_NOMEM;
    }
    if (n < 2) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    CTRL_F77(dgees)("V", "N", NULL, &ln, T, &ln, &sdim, wr, wi, U, &ln, work, &lwork, bwork,
                    &info CTRL_SL2);
    if (info != 0) goto trivial;
    /* group thresholds: sorted magnitudes (descending), a gap > SI_SPLIT */
    for (i = 0; i < n; ++i) mag[i] = hypot(wr[i], wi[i]);
    for (i = 1; i < n; ++i) {           /* insertion sort, descending */
        double v = mag[i];
        for (k = i; k > 0 && mag[k - 1] < v; --k) mag[k] = mag[k - 1];
        mag[k] = v;
    }
    for (i = 1; i < n; ++i)
        if (mag[i - 1] > SI_SPLIT * mag[i]) thr[ng++] = sqrt(mag[i - 1] * mag[i]);
    if (ng == 0) goto trivial;
    /* order: the modes above each threshold lead (dtrsen keeps the order of
     * the selected ones) */
    for (k = 0; k < ng; ++k) {
        for (i = 0; i < n; ++i) sel[i] = hypot(wr[i], wi[i]) > thr[k] ? 1 : 0;
        CTRL_F77(dtrsen)("N", "V", sel, &ln, T, &ln, U, &ln, wr, wi, &msel, &dum, &dum, work,
                         &lwork, &iwork, &liwork, &info CTRL_SL2);
        if (info != 0) goto trivial;
        split[k] = (ctrl_int)msel;
    }
    /* Bz = U' B, Cz = C U */
    ctrl__gemm("T", "N", n, m, n, 1.0, U, n, e->B, CTRL_LD(n), 0.0, Bz, CTRL_LD(n));
    ctrl__gemm("N", "N", p, n, n, 1.0, e->C, CTRL_LD(p), U, n, 0.0, Cz, CTRL_LD(p));
    /* decouple: T11 X - X T22 = -T12 for the rows r0..r1-1 against r1..n-1 */
    *nb = 0;
    r0 = 0;
    for (k = 0; k < ng; ++k) {
        ctrl_lint lm, lr, isgn = -1;
        double scale = 1.0, xmax = 0.0;
        r1 = split[k];
        if (r1 <= r0 || r1 >= n) continue;
        lm = r1 - r0;
        lr = n - r1;
        for (j = 0; j < n - r1; ++j)
            for (i = 0; i < r1 - r0; ++i) X[i + (r1 - r0) * j] = -T[(r0 + i) + n * (r1 + j)];
        CTRL_F77(dtrsyl)("N", "N", &isgn, &lm, &lr, T + r0 + n * r0, &ln, T + r1 + n * r1, &ln,
                         X, &lm, &scale, &info CTRL_SL2);
        if (info != 0 || !(scale > 0.0)) continue;
        for (i = 0; i < (r1 - r0) * (n - r1); ++i) {
            X[i] /= scale;
            if (fabs(X[i]) > xmax) xmax = fabs(X[i]);
        }
        if (!(xmax <= SI_BDX)) continue;
        /* Cz(:, r1:) += Cz(:, r0:r1) X; Bz(r0:r1, :) -= X Bz(r1:, :) */
        ctrl__gemm("N", "N", p, n - r1, r1 - r0, 1.0, Cz + p * r0, CTRL_LD(p), X, r1 - r0, 1.0,
                   Cz + p * r1, CTRL_LD(p));
        ctrl__gemm("N", "N", r1 - r0, m, n - r1, -1.0, X, r1 - r0, Bz + r1, n, 1.0, Bz + r0, n);
        for (j = r1; j < n; ++j)
            for (i = r0; i < r1; ++i) T[i + n * j] = 0.0;
        b0[(*nb)++] = r0;
        r0 = r1;
    }
    b0[(*nb)++] = r0;
    b0[*nb] = n;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
trivial:
    memcpy(T, e->A, (size_t)(n * n) * sizeof(double));
    memcpy(Bz, e->B, (size_t)(n * m) * sizeof(double));
    memcpy(Cz, e->C, (size_t)(p * n) * sizeof(double));
    b0[0] = 0;
    b0[1] = n;
    *nb = 1;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static double si_dot(const double *c, ctrl_int ldc, const double *x, ctrl_int n)
{
    double s = 0.0;
    ctrl_int q;
    for (q = 0; q < n; ++q) s += c[ldc * q] * x[q];
    return s;
}

/* one output of the column being followed */
typedef struct {
    double yf, d, y0, dy, sg, lev[2], noise, tdead;
    int got[2];
    double tc[2];
    double pk, tpk, ypk, ymx, ymn;
    double emax, tol;
    int hx, xend, sx;      /* last point outside the band: seen, no step after it, */
    double tx, side, *xx;  /* the step exponent of its interval, time, side, state */
    int after;
    double smn, smx;
    double tol2;           /* R2021b SettlingTime: fixed band ST |yfinal| ... */
    int hx2, xend2, sx2;   /* ... its last point outside: as hx, xend, sx, */
    double tx2, side2, *xx2; /* tx, side, xx */
    double gp;             /* dy/dt at the previous sample */
    int fir;               /* discrete: only modes at z = 0 (reaches yfinal) */
} si_out;

/* what is being followed: the column j of the model, its transitions and
 * the previous sample (xl at tl, step exponent s to the current one) */
typedef struct {
    si_cache *c;
    const double *C, *CA, *cb;  /* C (p-by-n), C A, column j of C B */
    ctrl_int p, n, j;
    const double *xl;
    double tl, stt, rt1;
    int s, discrete, mode;
    double *xs, *xt;            /* work states of the searches */
} si_ctx;

#define SK_EXT   0   /* keep while dy/dt has the sign of the previous sample */
#define SK_CROSS 1   /* keep while below the rise level (stop: before the extremum) */
#define SK_EXIT  2   /* keep while outside the settling band */
#define SK_EXIT2 3   /* keep while outside the band ST |yfinal| (R2021b) */

static int si_keep(const si_ctx *cx, const si_out *o, ctrl_int i, int kind, int k, int stop,
                   const double *x)
{
    double y, g;
    switch (kind) {
    case SK_EXT:
        g = si_dot(cx->CA + i, cx->p, x, cx->n) + cx->cb[i];
        return g * o->gp > 0.0;
    case SK_CROSS:
        y = si_dot(cx->C + i, cx->p, x, cx->n) + o->d;
        if (!((y - o->y0) * o->sg < o->lev[k])) return 0;
        if (stop) {
            g = si_dot(cx->CA + i, cx->p, x, cx->n) + cx->cb[i];
            return g * o->gp > 0.0;
        }
        return 1;
    case SK_EXIT2:
        y = si_dot(cx->C + i, cx->p, x, cx->n) + o->d;
        return o->side2 * (y - o->yf) > o->tol2;
    default:
        y = si_dot(cx->C + i, cx->p, x, cx->n) + o->d;
        return o->side * (y - o->yf) > o->tol;
    }
}

/* from the state x0 (time 0 of an interval of step h0 2^s) advance by the
 * halved steps h0 2^(s-1), ..., h0 2^(s-SI_NB), keeping each one after
 * which the predicate still holds: *tau the time advanced, the result in
 * cx->xs */
static int si_search(double *tau, const si_ctx *cx, const si_out *o, ctrl_int i, int kind,
                     int k, int stop, const double *x0, int s)
{
    ctrl_int n = cx->n;
    double t = 0.0;
    int q, st;
    memcpy(cx->xs, x0, (size_t)n * sizeof(double));
    for (q = 1; q <= SI_NB; ++q) {
        const double *P, *G;
        st = si_get(&P, &G, cx->c, s - q);
        if (st) return st;
        si_step(cx->xt, P, G + n * cx->j, cx->xs, n, cx->c->b0, cx->c->nb);
        if (si_keep(cx, o, i, kind, k, stop, cx->xt)) {
            memcpy(cx->xs, cx->xt, (size_t)n * sizeof(double));
            t += ldexp(cx->c->h0, s - q);
        }
    }
    *tau = t;
    return CTRL_OK;
}

/* one point of output i: time t, value y, state x; sx the step exponent of
 * the interval that starts at (or contains) the point, last: no step
 * follows it; ext: an extremum between the previous sample and the current
 * one */
static int si_point(si_out *o, const si_ctx *cx, ctrl_int i, double t, double y, const double *x,
                    int sx, int last, int ext)
{
    double e = y - o->yf, ae = fabs(e);
    int k, live = t <= o->tdead, st;
    if (live) {
        if (fabs(y) > o->pk) {
            o->pk = fabs(y);
            o->tpk = t;
            o->ypk = y;
        }
        if (y > o->ymx) o->ymx = y;
        if (y < o->ymn) o->ymn = y;
    }
    if (ae > o->emax) {
        o->emax = ae;
        o->tol = cx->stt * ae;
    }
    if (ae > o->tol) {
        o->hx = 1;
        o->tx = t;
        o->side = e > 0.0 ? 1.0 : -1.0;
        o->sx = sx;
        o->xend = last;
        memcpy(o->xx, x, (size_t)cx->n * sizeof(double));
    }
    if (cx->mode == CTRL_SI_R2021B && ae > o->tol2) {
        o->hx2 = 1;
        o->tx2 = t;
        o->side2 = e > 0.0 ? 1.0 : -1.0;
        o->sx2 = sx;
        o->xend2 = last;
        memcpy(o->xx2, x, (size_t)cx->n * sizeof(double));
    }
    for (k = 0; k < 2; ++k) {
        if (o->got[k] || !((y - o->y0) * o->sg >= o->lev[k])) continue;
        o->got[k] = 1;
        if (t == 0.0 || cx->discrete) {
            o->tc[k] = t;
        } else {
            double tau;
            st = si_search(&tau, cx, o, i, SK_CROSS, k, ext, cx->xl, cx->s);
            if (st) return st;
            o->tc[k] = cx->tl + tau + ldexp(cx->c->h0, cx->s - SI_NB - 1);
        }
        if (k == 1) {
            o->after = 1;
            o->smn = o->smx = (t == 0.0 || cx->discrete) ? y : o->y0 + cx->rt1 * o->dy;
        }
    }
    if (o->after && live) {
        if (y < o->smn) o->smn = y;
        if (y > o->smx) o->smx = y;
    }
    return CTRL_OK;
}

/* the characteristics of output o once followed to its end; Ts: discrete
 * sample time (0: continuous) */
static int si_final(ctrl_stepinfo *si, si_out *o, si_ctx *cx, ctrl_int i, double Ts)
{
    double nan = si_nan(), ayf = fabs(o->yf), ex, un;
    int st;
    /* rounding level: of the largest of the excursion and yfinal (the
     * residues of a defective basis say nothing) */
    o->noise = SI_NOISE * (o->emax > ayf ? o->emax : ayf);
    /* peak: the largest |y| reached, or the limit |yfinal| */
    if (o->pk > ayf + o->noise ||
        (o->pk >= ayf - o->noise &&
         (o->tpk == 0.0 || fabs(o->ypk - o->yf) > o->noise || o->fir))) {
        si->peak = o->pk;
        si->tpeak = o->tpk;
    } else {
        si->peak = ayf;
        si->tpeak = HUGE_VAL;
    }
    /* overshoot and undershoot (the limit yfinal itself adds nothing) */
    if (o->yf > 0.0) {
        ex = o->ymx - o->yf;
        un = -o->ymn;
    } else if (o->yf < 0.0) {
        ex = o->yf - o->ymn;
        un = o->ymx;
    } else {
        ex = un = 0.0;
    }
    if (o->yf != 0.0) {
        si->overshoot = ex > o->noise ? 100.0 * ex / ayf : 0.0;
        si->undershoot = un > o->noise ? 100.0 * un / ayf : -0.0;
    } else {
        si->overshoot = o->ymx > o->noise ? HUGE_VAL : 0.0;
        si->undershoot = o->ymn < -o->noise ? HUGE_VAL : -0.0;
    }
    /* settling: the last exit from the band ST max|y - yfinal| (MATLAB's
     * SettlingTime before R2021b, TransientTime from R2021b) */
    if (!o->hx) {
        si->trans = 0.0;
    } else if (o->xend) {
        si->trans = nan;
    } else if (Ts > 0.0) {
        si->trans = o->tx + Ts;
    } else {
        double tau;
        st = si_search(&tau, cx, o, i, SK_EXIT, 0, 0, o->xx, o->sx);
        if (st) return st;
        si->trans = o->tx + tau + ldexp(cx->c->h0, o->sx - SI_NB - 1);
    }
    si->settle = si->trans;
    /* R2021b SettlingTime: the last exit from the band ST |yfinal| */
    if (cx->mode == CTRL_SI_R2021B) {
        if (!o->hx2) {
            si->settle = 0.0;
        } else if (o->xend2) {
            si->settle = nan;
        } else if (Ts > 0.0) {
            si->settle = o->tx2 + Ts;
        } else {
            double tau;
            st = si_search(&tau, cx, o, i, SK_EXIT2, 0, 0, o->xx2, o->sx2);
            if (st) return st;
            si->settle = o->tx2 + tau + ldexp(cx->c->h0, o->sx2 - SI_NB - 1);
        }
    }
    /* rise, SettlingMin/Max (with the limit) */
    if (o->got[0] && o->got[1]) {
        si->rise = o->tc[1] - o->tc[0];
        si->smin = o->smn < o->yf ? o->smn : o->yf;
        si->smax = o->smx > o->yf ? o->smx : o->yf;
    } else {
        si->rise = si->smin = si->smax = nan;
    }
    return CTRL_OK;
}

/* first step exponent at time t: the smallest of the live modes (-1: none) */
static int si_snext(const double *T, const int *sk, ctrl_int n, double t)
{
    ctrl_int k;
    int s = -1;
    for (k = 0; k < n; ++k)
        if (T[k] > t && (s < 0 || sk[k] < s)) s = sk[k];
    return s;
}

/* number of samples of a column (stops counting above SI_CAP) */
static double si_count(const double *T, const int *sk, ctrl_int n, double h0)
{
    double t = 0.0, cnt = 0.0;
    for (;;) {
        double tc = HUGE_VAL, h, c;
        ctrl_int k;
        int s = si_snext(T, sk, n, t);
        if (s < 0) break;
        for (k = 0; k < n; ++k)
            if (T[k] > t && T[k] < tc) tc = T[k];
        h = ldexp(h0, s);
        c = ceil((tc - t) / h);
        if (c < 1.0) c = 1.0;
        cnt += c;
        t += c * h;
        if (cnt > SI_CAP) break;
    }
    return cnt;
}

int ctrl_ss_stepinfo(ctrl_stepinfo *si, const ctrl_ss *s, double stt, const double rt[2],
                     ctrl_arena *ar)
{
    return ctrl_ss_stepinfo_v(si, s, stt, rt, CTRL_SI_PRE2021B, ar);
}

int ctrl_ss_stepinfo_v(ctrl_stepinfo *si, const ctrl_ss *s, double stt, const double rt[2],
                       int mode, ctrl_arena *ar)
{
    ctrl_ss e;
    ctrl_int n, p, m, i, j, k, ch;
    ctrl_cplx *ev;
    double *res, *yf, *S, *T, *Tc, *CA, *cb, *x, *xl, *xe, cond, cf, h0 = 0.0, Ts = 0.0, wmax = 0.0;
    double *Ab, *Bb, *Cb;
    ctrl_int *b0, nb = 1;
    double *yv, *gv;
    signed char *sgn;
    int *sk, stable, defective, discrete, st, smax = 0, tries;
    si_out *out;
    si_cache cache;
    si_ctx cx;
    size_t mark = ctrl_arena_mark(ar);

    st = ctrl__stable_margin(&stable, s, ar);
    if (st) FAIL(st);
    if (s->nx == 0 || !stable) {
        st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
        FAIL(st);
    }
    st = ctrl_ss_explicit(&e, s, ar);
    if (st) FAIL(st);
    n = e.nx;
    p = e.ny;
    m = e.nu;
    if (n == 0) {
        st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
        FAIL(st);
    }
    discrete = e.Ts != 0.0;
    if (discrete) Ts = e.Ts > 0.0 ? e.Ts : 1.0;
    ev = ctrl_arena_cplx(ar, n);
    res = ctrl_arena_doubles(ar, n * p * m + 1);
    sgn = (signed char *)ctrl_arena_alloc(ar, (size_t)(n * p * m) + 1);
    yf = ctrl_arena_doubles(ar, p * m + 1);
    S = ctrl_arena_doubles(ar, p * m + 1);
    T = ctrl_arena_doubles(ar, n * m + 1);
    Tc = ctrl_arena_doubles(ar, p * m + 1);
    sk = (int *)ctrl_arena_alloc(ar, (size_t)n * sizeof(int) + 1);
    CA = ctrl_arena_doubles(ar, p * n + 1);
    cb = ctrl_arena_doubles(ar, p * m + 1);
    x = ctrl_arena_doubles(ar, n);
    xl = ctrl_arena_doubles(ar, n);
    xe = ctrl_arena_doubles(ar, n);
    yv = ctrl_arena_doubles(ar, p + 1);
    gv = ctrl_arena_doubles(ar, p + 1);
    out = (si_out *)ctrl_arena_alloc(ar, (size_t)(p + 1) * sizeof(si_out));
    cx.xs = ctrl_arena_doubles(ar, n);
    cx.xt = ctrl_arena_doubles(ar, n);
    Ab = ctrl_arena_doubles(ar, n * n);
    Bb = ctrl_arena_doubles(ar, n * m + 1);
    Cb = ctrl_arena_doubles(ar, p * n + 1);
    b0 = (ctrl_int *)ctrl_arena_alloc(ar, (size_t)(n + 2) * sizeof(ctrl_int));
    if (!Ab || !Bb || !Cb || !b0) FAIL(CTRL_E_NOMEM);
    if (!ev || !res || !sgn || !yf || !S || !T || !Tc || !sk || !CA || !cb || !x || !xl || !xe ||
        !yv || !gv || !out || !cx.xs || !cx.xt)
        FAIL(CTRL_E_NOMEM);
    for (i = 0; i < p; ++i) {
        out[i].xx = ctrl_arena_doubles(ar, n);
        out[i].xx2 = ctrl_arena_doubles(ar, n);
        if (!out[i].xx || !out[i].xx2) FAIL(CTRL_E_NOMEM);
    }
    st = ctrl__step_modes(ev, res, sgn, &cond, &e, discrete, ar);
    if (st) FAIL(st);
    st = ctrl_ss_dcgain(yf, &e, ar);
    if (st) FAIL(st);
    defective = !(cond < SI_COND);
    /* residues of an ill-conditioned basis cancel: alive relative to the
     * scale divided by the excess condition (cond / n, at least 1) */
    cf = cond / (double)n;
    if (!(cf > 1.0)) cf = 1.0;
    if (cf > SI_COND) cf = SI_COND;
    for (ch = 0; ch < p * m; ++ch) {
        if (!(yf[ch] == yf[ch]) || fabs(yf[ch]) == HUGE_VAL) {
            st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
            FAIL(st);
        }
        S[ch] = fabs(yf[ch] - e.D[ch]);
        for (k = 0; k < n; ++k)
            if (res[k + n * ch] > S[ch]) S[ch] = res[k + n * ch];
    }
    /* decay rates; continuous ones must be positive */
    for (k = 0; k < n; ++k) {
        double a = hypot(ev[k].re, ev[k].im);
        if (discrete ? !(a < 1.0) : !(ev[k].re < 0.0)) {
            st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
            FAIL(st);
        }
    }
    /* alive times: T[k + n j] for the column, Tc[ch] for the channel
     * (discrete: in samples) */
    for (ch = 0; ch < p * m; ++ch) Tc[ch] = 0.0;
    for (j = 0; j < m; ++j)
        for (k = 0; k < n; ++k) {
            double rate = discrete ? -log(hypot(ev[k].re, ev[k].im)) : -ev[k].re, tk = 0.0;
            for (i = 0; i < p; ++i) {
                double tki;
                ch = i + p * j;
                if (defective) {
                    tki = rate == HUGE_VAL ? (double)n : (60.0 + 2.0 * (double)n) / rate;
                    if (discrete) tki += (double)n;
                } else if (res[k + n * ch] > SI_ALIVE * S[ch] / cf) {
                    tki = rate == HUGE_VAL ? 1.0
                                           : log(res[k + n * ch] * cf / (SI_ALIVE * S[ch])) / rate;
                } else {
                    tki = 0.0;
                }
                if (tki > tk) tk = tki;
                if (tki > Tc[ch]) Tc[ch] = tki;
            }
            T[k + n * j] = tk;
        }
    /* the coordinates followed: block-diagonal form (continuous), the
     * model itself (discrete); C A and C B in them */
    if (!discrete) {
        st = si_blocks(Ab, Bb, Cb, b0, &nb, &e, ar);
        if (st) FAIL(st);
    } else {
        memcpy(Ab, e.A, (size_t)(n * n) * sizeof(double));
        memcpy(Bb, e.B, (size_t)(n * m) * sizeof(double));
        memcpy(Cb, e.C, (size_t)(p * n) * sizeof(double));
        b0[0] = 0;
        b0[1] = n;
        nb = 1;
    }
    ctrl__gemm("N", "N", p, n, n, 1.0, Cb, CTRL_LD(p), Ab, CTRL_LD(n), 0.0, CA, CTRL_LD(p));
    ctrl__gemm("N", "N", p, m, n, 1.0, Cb, CTRL_LD(p), Bb, CTRL_LD(n), 0.0, cb, CTRL_LD(p));

    if (!discrete) {
        /* grid: h0 from the fastest mode alive at t = 0, exponents of the
         * others; coarser (up to SI_RESMAX) if a column needs too many
         * samples */
        double res0 = SI_RES;
        for (k = 0; k < n; ++k) {
            int al = 0;
            for (j = 0; j < m; ++j)
                if (T[k + n * j] > 0.0) al = 1;
            if (al && hypot(ev[k].re, ev[k].im) > wmax) wmax = hypot(ev[k].re, ev[k].im);
        }
        for (tries = 0;; ++tries) {
            double worst = 0.0;
            h0 = wmax > 0.0 ? res0 / wmax : 1.0;
            smax = 0;
            for (k = 0; k < n; ++k) {
                double a = hypot(ev[k].re, ev[k].im), r = a > 0.0 ? (res0 / a) / h0 : 1.0;
                int sv = r > 1.0 ? (int)floor(log(r) / log(2.0) + 1e-12) : 0;
                if (sv > 2000) sv = 2000;
                while (sv > 0 && ldexp(h0, sv) > (res0 / a) * (1.0 + 1e-12)) --sv;
                sk[k] = sv;
            }
            for (j = 0; j < m; ++j) {
                double c = si_count(T + n * j, sk, n, h0);
                if (c > worst) worst = c;
                for (k = 0; k < n; ++k)
                    if (T[k + n * j] > 0.0 && sk[k] > smax) smax = sk[k];
            }
            if (worst <= SI_CAP) break;
            if (res0 * 2.0 > SI_RESMAX) {
                st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
                FAIL(st);
            }
            res0 *= 2.0;
        }
        cache.n = n;
        cache.m = m;
        cache.nb = nb;
        cache.b0 = b0;
        cache.A = Ab;
        cache.B = Bb;
        cache.h0 = h0;
        cache.emin = -SI_NB - 1;
        cache.emax = smax;
        cache.ar = ar;
        cache.Phi = (double **)ctrl_arena_alloc(ar, (size_t)(smax + SI_NB + 2) * sizeof(double *));
        cache.Gam = (double **)ctrl_arena_alloc(ar, (size_t)(smax + SI_NB + 2) * sizeof(double *));
        if (!cache.Phi || !cache.Gam) FAIL(CTRL_E_NOMEM);
        for (k = 0; k < smax + SI_NB + 2; ++k) cache.Phi[k] = cache.Gam[k] = NULL;
    } else {
        for (j = 0; j < m; ++j)
            for (k = 0; k < n; ++k)
                if (T[k + n * j] > SI_CAP) {
                    st = ctrl_ss_stepinfo_grid_v(si, s, stt, rt, mode, ar);
                    FAIL(st);
                }
        cache.n = n;
        cache.m = m;
        cache.nb = nb;
        cache.b0 = b0;
        cache.A = Ab;
        cache.B = Bb;
        cache.h0 = 1.0;
        cache.emin = cache.emax = 0;
        cache.ar = ar;
        cache.Phi = cache.Gam = NULL;
    }
    cx.c = &cache;
    cx.C = Cb;
    cx.CA = CA;
    cx.p = p;
    cx.n = n;
    cx.stt = stt;
    cx.rt1 = rt[1];
    cx.discrete = discrete;
    cx.mode = mode;
    cx.xl = xl;

    for (j = 0; j < m; ++j) {
        const double *Tj = T + n * j;
        int sc;
        cx.j = j;
        cx.cb = cb + p * j;
        /* outputs: limits, levels, scales */
        for (i = 0; i < p; ++i) {
            si_out *o = &out[i];
            ch = i + p * j;
            o->yf = yf[ch];
            o->d = e.D[ch];
            o->y0 = mode == CTRL_SI_R2021B ? 0.0 : o->d;   /* rise from yinit = 0 */
            o->dy = o->yf - o->y0;
            o->sg = o->dy > 0.0 ? 1.0 : (o->dy < 0.0 ? -1.0 : 0.0);
            o->lev[0] = rt[0] * fabs(o->dy);
            o->lev[1] = rt[1] * fabs(o->dy);
            o->noise = 0.0;
            o->tdead = discrete ? ceil(Tc[ch]) * Ts : Tc[ch];
            o->got[0] = o->got[1] = 0;
            o->tc[0] = o->tc[1] = 0.0;
            o->pk = -1.0;
            o->tpk = o->ypk = 0.0;
            o->ymx = -HUGE_VAL;
            o->ymn = HUGE_VAL;
            o->emax = o->tol = 0.0;
            o->hx = o->xend = o->sx = 0;
            o->tx = o->side = 0.0;
            o->tol2 = stt * fabs(o->yf);
            o->hx2 = o->xend2 = o->sx2 = 0;
            o->tx2 = o->side2 = 0.0;
            o->after = 0;
            o->smn = o->smx = 0.0;
            o->gp = cx.cb[i];
            o->fir = 0;
            if (discrete) {
                o->fir = 1;
                for (k = 0; k < n; ++k)
                    if ((defective || res[k + n * ch] > 0.0) &&
                        hypot(ev[k].re, ev[k].im) > SI_NOISE)
                        o->fir = 0;
            }
        }
        for (k = 0; k < n; ++k) x[k] = 0.0;
        if (discrete) {
            /* the samples up to the last live one, plus n */
            double kmax = 0.0;
            ctrl_int nk, kk;
            for (k = 0; k < n; ++k)
                if (Tj[k] > kmax) kmax = Tj[k];
            nk = (ctrl_int)ceil(kmax) + n;
            cx.s = 0;
            for (i = 0; i < p; ++i) {
                st = si_point(&out[i], &cx, i, 0.0, out[i].d, x, 0, nk == 0, 0);
                if (st) FAIL(st);
            }
            for (kk = 1; kk <= nk; ++kk) {
                double t = (double)kk * Ts;
                memcpy(xl, x, (size_t)n * sizeof(double));
                si_step(x, Ab, Bb + n * j, xl, n, b0, nb);
                for (i = 0; i < p; ++i) {
                    double y = si_dot(Cb + i, p, x, n) + out[i].d;
                    st = si_point(&out[i], &cx, i, t, y, x, 0, kk == nk, 0);
                    if (st) FAIL(st);
                }
            }
        } else {
            double t = 0.0, tb = 0.0, h, cnt = 0.0, total = 0.0;
            sc = si_snext(Tj, sk, n, 0.0);
            for (i = 0; i < p; ++i) {
                cx.s = sc;
                cx.tl = 0.0;
                st = si_point(&out[i], &cx, i, 0.0, out[i].d, x, sc, sc < 0, 0);
                if (st) FAIL(st);
            }
            h = sc >= 0 ? ldexp(h0, sc) : 0.0;
            while (sc >= 0) {
                const double *P, *G;
                int sn;
                st = si_get(&P, &G, &cache, sc);
                if (st) FAIL(st);
                memcpy(xl, x, (size_t)n * sizeof(double));
                si_step(x, P, G + n * j, xl, n, b0, nb);
                cx.tl = t;
                cx.s = sc;
                cnt += 1.0;
                t = tb + cnt * h;
                sn = si_snext(Tj, sk, n, t);
                for (i = 0; i < p; ++i) {
                    si_out *o = &out[i];
                    double y = si_dot(Cb + i, p, x, n) + o->d;
                    double g = si_dot(CA + i, p, x, n) + cx.cb[i];
                    if (o->gp * g < 0.0) {
                        /* an extremum between the samples */
                        double tau, ye;
                        st = si_search(&tau, &cx, o, i, SK_EXT, 0, 0, xl, sc);
                        if (st) FAIL(st);
                        memcpy(xe, cx.xs, (size_t)n * sizeof(double));
                        ye = si_dot(Cb + i, p, xe, n) + o->d;
                        st = si_point(o, &cx, i, cx.tl + tau, ye, xe, sc, 0, 1);
                        if (st) FAIL(st);
                    }
                    st = si_point(o, &cx, i, t, y, x, sn >= 0 ? sn : sc, sn < 0, 0);
                    if (st) FAIL(st);
                    o->gp = g;
                }
                if (sn != sc) {
                    tb = t;
                    cnt = 0.0;
                    sc = sn;
                    if (sc >= 0) h = ldexp(h0, sc);
                }
                total += 1.0;
                if (total > 2.0 * SI_CAP) {
                    /* cannot happen (counted before); keep the result defined */
                    for (i = 0; i < p; ++i) out[i].xend = out[i].hx;
                    break;
                }
            }
        }
        for (i = 0; i < p; ++i) {
            st = si_final(&si[i + p * j], &out[i], &cx, i, discrete ? Ts : 0.0);
            if (st) FAIL(st);
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
