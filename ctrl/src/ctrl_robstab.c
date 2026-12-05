/*
 * ctrl_robstab.c - disk margins (MATLAB diskmargin) and robust stability of
 * uncertain models with ultidyn blocks (robstab), on one mu frequency
 * sweep (see ctrl/ctrl_robust.h).
 *
 * mu sweep (mu_peak): frequency grid = MATLAB's sigma grid of the
 * closed-loop poles (ctrl_freqgrid) plus every pole's natural and damped
 * frequency, 0 and the Nyquist frequency (discrete) or infinity
 * (continuous). The points are visited in decreasing sigma_max order;
 * sigma_max >= mu, so the sweep stops at the first point whose sigma_max
 * is below the largest mu upper bound found. The best points are refined
 * by Brent's method between their grid neighbours (log frequency),
 * and the bounds and the destabilizing perturbation are computed at the
 * refined peak. The upper bound is AB13MD's D-scaling bound (ctrl_mussv),
 * which equals mu for up to three complex blocks; MATLAB's
 * LowerBound (1/mu upper bound) is conservative by a few 0.1 % on the
 * reference cases (frequency intervals), ours is the bound at the peak.
 *
 * Disk margins (Seiler, Packard, Gahinet, "An introduction to disk
 * margins", 2020): skew sigma, a = (1-sigma)/2, b = (1+sigma)/2. G maps
 * injections to the loop signals after the injection points (S for a loop
 * L, ctrl_lft_loopio for P,C); alpha = 1 / peak mu(G - a I) over complex
 * scalar perturbations (one per channel), or 1 / ||G_ii - a||_inf for one
 * channel (exact, ctrl_ss_peakgain). Gains [g1 g2], g1 = (1 - a alpha) /
 * (1 + b alpha), g2 = (1 + a alpha) / (1 - b alpha) (Inf when b alpha >=
 * 1); phase margin acos((1 + g1 g2) / (g1 + g2)) (verified against the
 * round-12 reference data, sigma = 0 and 0.5).
 *
 * Worst-case ultidyn perturbation (wcu): the destabilizing complex block
 * delta = s x y^H at the critical frequency w0 is interpolated by
 * s X(s) Y(s)^T with first-order all-pass entries, X_j(jw0) = x_j,
 * Y_k(jw0) = conj(y_k); |X_j|, |Y_k| are constant, so ||Delta||_inf = s
 * and Delta(jw0) = delta (MATLAB returns another realization with the
 * same value at w0).
 */
#include <float.h>
#include <math.h>
#include <string.h>

#include "ctrl/ctrl_robust.h"
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_lapack.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

typedef ctrl_cplx cx;

static const double PI_ = 3.14159265358979323846;

/* ======================================================================
 * mu sweep
 * ==================================================================== */
typedef struct {
    double ub, lb;      /* mu bounds at the peak                        */
    double w;           /* peak frequency (HUGE_VAL: infinity)          */
} mupk;

static double nyq(double Ts)
{
    return PI_ / (Ts > 0.0 ? Ts : 1.0);
}

/* mu bounds of G at w (HUGE_VAL: G(inf) = D). VD (nc-by-nr) optional:
 * the destabilizing perturbation of the lower bound. */
static int mu_at(double *ub, double *lb, cx *VD, const ctrl_ss *G, const ctrl_mublk *b,
                 double w, unsigned opt, ctrl_muwarm *warm, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int i, n = b->nr * b->nc;
    cx *H = ctrl_arena_cplx(ar, n + 1);
    ctrl_muinfo mi;
    int st;
    mi.dvec = ctrl_arena_doubles(ar, b->nd + 1);
    mi.gvec = ctrl_arena_doubles(ar, b->ng + 1);
    mi.pvec = ctrl_arena_cplx(ar, b->np + 1);
    mi.sens = ctrl_arena_doubles(ar, b->nblk + 1);
    if (!H || !mi.dvec || !mi.gvec || !mi.pvec || !mi.sens) FAIL(CTRL_E_NOMEM);
    if (w == HUGE_VAL) {
        for (i = 0; i < n; ++i) { H[i].re = G->D[i]; H[i].im = 0.0; }
    } else {
        st = ctrl_ss_freqresp(H, G, 1, &w, ar);
        if (st) FAIL(st);
    }
    for (i = 0; i < n; ++i)
        if (!isfinite(H[i].re) || !isfinite(H[i].im)) {
            *ub = HUGE_VAL;
            *lb = HUGE_VAL;
            if (VD) for (i = 0; i < n; ++i) { VD[i].re = 0.0; VD[i].im = 0.0; }
            ctrl_arena_release(ar, mark);
            return CTRL_OK;
        }
    st = ctrl_mussv(&mi, H, b, opt, warm, ar);
    if (st) FAIL(st);
    *ub = mi.bnds[0];
    *lb = mi.bnds[1];
    if (VD) {
        st = ctrl_mussvextract(VD, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, b,
                               mi.bnds[0], mi.dvec, mi.gvec, mi.pvec);
        if (st) FAIL(st);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static void sort_up(double *v, ctrl_int n)
{
    ctrl_int i, j;
    for (i = 1; i < n; ++i) {
        double x = v[i];
        for (j = i; j > 0 && v[j - 1] > x; --j) v[j] = v[j - 1];
        v[j] = x;
    }
}

/* frequency grid of the sweep (ascending, unique, finite) */
static int mu_grid(double **wout, ctrl_int *nwout, const ctrl_ss *G, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double Ts = G->Ts, wN = nyq(Ts), *g = NULL, *w;
    ctrl_int np = 0, ng = 0, n = 0, k;
    cx *p = ctrl_arena_cplx(ar, G->nx + 1);
    int st;
    if (!p) FAIL(CTRL_E_NOMEM);
    if (G->nx > 0) {
        st = ctrl_ss_pole(p, &np, G, ar);
        if (st) FAIL(st);
    }
    if (np > 0) {
        st = ctrl_freqgrid(&g, &ng, p, np, Ts, NULL, NULL, NULL, 0, ar);
        if (st) FAIL(st);
    }
    w = ctrl_arena_doubles(ar, ng + 2 * np + 3);
    if (!w) FAIL(CTRL_E_NOMEM);
    for (k = 0; k < ng; ++k)
        if (isfinite(g[k]) && g[k] >= 0.0 && (Ts == 0.0 || g[k] <= wN)) w[n++] = g[k];
    for (k = 0; k < np; ++k) {
        double wn, wd;
        if (Ts == 0.0) {
            wn = hypot(p[k].re, p[k].im);
            wd = fabs(p[k].im);
        } else {
            double m = hypot(p[k].re, p[k].im), Tx = Ts > 0.0 ? Ts : 1.0;
            if (m == 0.0) continue;
            wd = fabs(atan2(p[k].im, p[k].re)) / Tx;
            wn = hypot(log(m), atan2(p[k].im, p[k].re)) / Tx;
            if (wn > wN) wn = wN;
        }
        if (isfinite(wn) && wn > 0.0) w[n++] = wn;
        if (isfinite(wd) && wd > 0.0) w[n++] = wd;
    }
    w[n++] = 0.0;
    if (Ts != 0.0) w[n++] = wN;
    sort_up(w, n);
    {
        ctrl_int m = 0;
        for (k = 0; k < n; ++k)
            if (m == 0 || w[k] > w[m - 1] * (1.0 + 1e-12)) w[m++] = w[k];
        n = m;
    }
    ctrl_arena_release(ar, mark);
    *wout = ctrl_arena_doubles(ar, n);
    if (!*wout) return CTRL_E_NOMEM;
    memmove(*wout, w, (size_t)n * sizeof(double));
    *nwout = n;
    return CTRL_OK;
}

/* maximization of the mu upper bound on [lo, hi] (log frequency when
 * lo > 0) by Brent's method: parabolic steps through the best three
 * points, golden-section steps when a parabola is not acceptable; stops
 * when the bracket is within 1e-8 (+ sqrt(eps)|x|) of the best point.
 * in/out: the best point so far. */
static int mu_refine(double *wbest, double *mbest, const ctrl_ss *G, const ctrl_mublk *b,
                     double lo, double hi, ctrl_muwarm *warm, ctrl_arena *ar)
{
    const double cg = 0.3819660112501051, sqeps = 1.4901161193847656e-08;
    int lg = lo > 0.0, it;
    double a = lg ? log(lo) : lo, c = lg ? log(hi) : hi, x, w, v, fx, fw, fv, d = 0.0, e = 0.0,
           u, fu, dum;
    x = w = v = a + cg * (c - a);
    CTRL_TRY(mu_at(&fx, &dum, NULL, G, b, lg ? exp(x) : x, CTRL_MU_OPT_UPPER, warm, ar));
    fx = -fx;
    fw = fv = fx;
    for (it = 0; it < 100; ++it) {
        double xm = 0.5 * (a + c), tol1 = sqeps * fabs(x) + (lg ? 1e-8 : 1e-8 * (fabs(lo) + fabs(hi))) / 3.0,
               tol2 = 2.0 * tol1;
        if (fabs(x - xm) <= tol2 - 0.5 * (c - a)) break;
        if (fabs(e) > tol1) {
            /* parabola through x, w, v */
            double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), pp = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) pp = -pp; else q = -q;
            r = e;
            e = d;
            if (fabs(pp) >= fabs(0.5 * q * r) || pp <= q * (a - x) || pp >= q * (c - x)) {
                e = (x >= xm ? a : c) - x;
                d = cg * e;
            } else {
                d = pp / q;
                u = x + d;
                if (u - a < tol2 || c - u < tol2) d = xm >= x ? tol1 : -tol1;
            }
        } else {
            e = (x >= xm ? a : c) - x;
            d = cg * e;
        }
        u = fabs(d) >= tol1 ? x + d : x + (d > 0.0 ? tol1 : -tol1);
        CTRL_TRY(mu_at(&fu, &dum, NULL, G, b, lg ? exp(u) : u, CTRL_MU_OPT_UPPER, warm, ar));
        fu = -fu;
        if (fu <= fx) {
            if (u >= x) a = x; else c = x;
            v = w; fv = fw;
            w = x; fw = fx;
            x = u; fx = fu;
        } else {
            if (u < x) a = u; else c = u;
            if (fu <= fw || w == x) {
                v = w; fv = fw;
                w = u; fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u; fv = fu;
            }
        }
    }
    if (-fx > *mbest) { *mbest = -fx; *wbest = lg ? exp(x) : x; }
    return CTRL_OK;
}

/* peak over frequency of mu(G(jw)) for the block structure b; G stable.
 * VD (nc-by-nr, optional): the destabilizing perturbation at the peak. */
static int mu_peak(mupk *pk, cx *VD, const ctrl_ss *G, const ctrl_mublk *b, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double *w, *sv, *mu, best = 0.0, wbest = 0.0, dum;
    ctrl_int nw, ns = b->nr < b->nc ? b->nr : b->nc, k, i, *ord, ncand = 0, cand[3];
    ctrl_muwarm warm;
    int st;
    pk->ub = 0.0;
    pk->lb = 0.0;
    pk->w = NAN;
    st = mu_grid(&w, &nw, G, ar);
    if (st) FAIL(st);
    sv = ctrl_arena_doubles(ar, (ns > 0 ? ns : 1) * nw + 1);
    mu = ctrl_arena_doubles(ar, nw + 1);
    ord = ctrl_arena_ints(ar, nw + 1);
    warm.a = ctrl_arena_cplx(ar, b->nc + 1);
    warm.have = 0;
    if (!sv || !mu || !ord || !warm.a) FAIL(CTRL_E_NOMEM);
    if (ns == 0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    st = ctrl_ss_sigma(sv, G, nw, w, 0, ar);
    if (st) FAIL(st);
    /* visit order: decreasing sigma_max */
    for (k = 0; k < nw; ++k) {
        double x = sv[k * ns];
        if (!(x == x)) x = HUGE_VAL;
        ord[k] = k;
        mu[k] = -1.0;
        for (i = k; i > 0 && sv[ord[i - 1] * ns] < x; --i) ord[i] = ord[i - 1];
        ord[i] = k;
    }
    for (i = 0; i < nw; ++i) {
        k = ord[i];
        if (sv[k * ns] <= best * (1.0 + 1e-9)) break;
        st = mu_at(&mu[k], &dum, NULL, G, b, w[k], CTRL_MU_OPT_UPPER, &warm, ar);
        if (st) FAIL(st);
        if (mu[k] > best) { best = mu[k]; wbest = w[k]; }
    }
    if (G->Ts == 0.0) {
        /* infinite frequency */
        double minf;
        st = mu_at(&minf, &dum, NULL, G, b, HUGE_VAL, CTRL_MU_OPT_UPPER, &warm, ar);
        if (st) FAIL(st);
        if (minf > best) { best = minf; wbest = HUGE_VAL; }
    }
    if (best == HUGE_VAL) {
        pk->ub = pk->lb = HUGE_VAL;
        pk->w = wbest;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (best <= 0.0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    /* refine the best local maxima of the grid (at most 3, within 2 %; an
     * unvisited neighbour counts with its sigma_max >= mu) */
    while (ncand < 3) {
        ctrl_int kb = -1;
        for (k = 0; k < nw; ++k) {
            int near = 0, lm = 1;
            ctrl_int q, nb2[2];
            if (mu[k] < 0.98 * best || (kb >= 0 && mu[k] <= mu[kb])) continue;
            for (q = 0; q < ncand; ++q)
                if (k >= cand[q] - 1 && k <= cand[q] + 1) near = 1;
            nb2[0] = k - 1;
            nb2[1] = k + 1;
            for (q = 0; q < 2 && ncand > 0; ++q) {
                double nbv;
                if (nb2[q] < 0 || nb2[q] >= nw) continue;
                nbv = mu[nb2[q]] >= 0.0 ? mu[nb2[q]] : sv[nb2[q] * ns];
                if (nbv > mu[k] * (1.0 + 1e-9)) lm = 0;
            }
            if (!near && lm) kb = k;
        }
        if (kb < 0) break;
        cand[ncand++] = kb;
    }
    for (i = 0; i < ncand; ++i) {
        k = cand[i];
        if (nw < 2) break;
        st = mu_refine(&wbest, &best, G, b, w[k > 0 ? k - 1 : 0], w[k < nw - 1 ? k + 1 : nw - 1],
                       &warm, ar);
        if (st) FAIL(st);
    }
    {
        double ub, lb;
        warm.have = 0;
        st = mu_at(&ub, &lb, VD, G, b, wbest, 0u, &warm, ar);
        if (st) FAIL(st);
        pk->ub = ub > best ? ub : best;
        pk->lb = lb;
        pk->w = wbest;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* the model with D - a*I (square) */
static int shift_d(ctrl_ss *out, const ctrl_ss *G, double a, ctrl_arena *ar)
{
    ctrl_int i;
    CTRL_TRY(ctrl_ss_create_dss(out, G->nx, G->ny, G->nu, G->A, G->B, G->C, G->D, G->E, G->Ts, ar));
    for (i = 0; i < G->ny && i < G->nu; ++i) out->D[i + i * G->ny] -= a;
    return CTRL_OK;
}

static int scalar_blocks(ctrl_mublk *b, ctrl_int n, ctrl_arena *ar)
{
    double *blk = ctrl_arena_doubles(ar, 2 * n);
    ctrl_int i;
    if (!blk) return CTRL_E_NOMEM;
    for (i = 0; i < 2 * n; ++i) blk[i] = 1.0;
    return ctrl_mublk_init(b, blk, n, ar);
}

/* ======================================================================
 * disk margins
 * ==================================================================== */
void ctrl_diskm_fill(ctrl_diskm *r, double alpha, double sigma)
{
    double a = 0.5 * (1.0 - sigma), b = 0.5 * (1.0 + sigma), g1, g2s, c, gmax;
    r->DiskMargin = alpha;
    if (alpha == 0.0) {
        r->GainMargin[0] = 1.0;
        r->GainMargin[1] = 1.0;
        r->PhaseMargin[0] = -0.0;
        r->PhaseMargin[1] = 0.0;
        return;
    }
    if (alpha == HUGE_VAL) {
        g1 = b > 0.0 ? -a / b : -HUGE_VAL;
        g2s = g1;
        gmax = HUGE_VAL;
    } else {
        g1 = (1.0 - a * alpha) / (1.0 + b * alpha);
        g2s = 1.0 - b * alpha != 0.0 ? (1.0 + a * alpha) / (1.0 - b * alpha) : HUGE_VAL;
        gmax = b * alpha < 1.0 ? g2s : HUGE_VAL;
    }
    if (g2s == HUGE_VAL) c = g1;
    else if (g1 == -HUGE_VAL || g1 + g2s == 0.0) c = -1.0;
    else c = (1.0 + g1 * g2s) / (g1 + g2s);
    if (c > 1.0) c = 1.0;
    if (c < -1.0) c = -1.0;
    r->GainMargin[0] = g1 > 0.0 ? g1 : 0.0;
    r->GainMargin[1] = gmax;
    r->PhaseMargin[1] = acos(c) * 180.0 / PI_;
    r->PhaseMargin[0] = -r->PhaseMargin[1];
}

static void dm_unstable(ctrl_diskm *r)
{
    ctrl_diskm_fill(r, 0.0, 0.0);
    r->LowerBound = 0.0;
    r->UpperBound = 0.0;
    r->Frequency = NAN;
}

/* multiloop margin of G (injections -> loop signals), G stable */
static int dm_multi(ctrl_diskm *r, const ctrl_ss *G, double sigma, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss Gs;
    ctrl_mublk b;
    mupk pk;
    int st;
    st = shift_d(&Gs, G, 0.5 * (1.0 - sigma), ar);
    if (!st) st = scalar_blocks(&b, G->ny, ar);
    if (!st) st = mu_peak(&pk, NULL, &Gs, &b, ar);
    if (st) FAIL(st);
    r->LowerBound = pk.ub > 0.0 ? 1.0 / pk.ub : HUGE_VAL;
    r->UpperBound = pk.lb > 0.0 ? 1.0 / pk.lb : HUGE_VAL;
    if (r->UpperBound < r->LowerBound) r->UpperBound = r->LowerBound;
    ctrl_diskm_fill(r, r->LowerBound, sigma);
    r->LowerBound = r->DiskMargin;
    r->Frequency = pk.w;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* one channel: alpha = 1 / ||G_ii - a||_inf */
static int dm_single(ctrl_diskm *r, const ctrl_ss *G, ctrl_int i, double sigma, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss Gi;
    double g = 0.0, f = 0.0, alpha;
    int st;
    st = ctrl_ss_create_dss(&Gi, G->nx, 1, 1, G->A, NULL, NULL, NULL, G->E, G->Ts, ar);
    if (st) FAIL(st);
    {
        ctrl_int k;
        for (k = 0; k < G->nx; ++k) {
            Gi.B[k] = G->B[k + i * G->nx];
            Gi.C[k] = G->C[i + k * G->ny];
        }
        Gi.D[0] = G->D[i + i * G->ny] - 0.5 * (1.0 - sigma);
    }
    st = ctrl_ss_peakgain(&g, &f, &Gi, 1e-6, NULL, ar);
    if (st) FAIL(st);
    alpha = g > 0.0 ? 1.0 / g : HUGE_VAL;
    ctrl_diskm_fill(r, alpha, sigma);
    r->LowerBound = alpha;
    r->UpperBound = alpha;
    r->Frequency = f;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static int as_lft(ctrl_lft *l, const ctrl_ss *s, ctrl_arena *ar)
{
    return ctrl_lft_from_ss(l, s, ar);
}

int ctrl_diskmargin(ctrl_diskm *dm, ctrl_diskm *mm, const ctrl_ss *L, double sigma,
                    ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lft lp, lc, out[6];
    ctrl_ss I, S;
    ctrl_int n = L->ny, i;
    double *eye;
    int st, stable;
    if (L->ny != L->nu) return CTRL_E_DIM;
    eye = ctrl_arena_doubles(ar, n * n + 1);
    if (!eye) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < n * n; ++i) eye[i] = 0.0;
    for (i = 0; i < n; ++i) eye[i + i * n] = 1.0;
    st = ctrl_ss_static(&I, n, n, eye, L->Ts, ar);
    if (!st) st = as_lft(&lp, L, ar);
    if (!st) st = as_lft(&lc, &I, ar);
    if (!st) st = ctrl_lft_loopsens(out, &lp, &lc, ar);
    if (!st) st = ctrl_lft_value(&S, &out[0], ar);     /* S = (I + L)^-1 */
    if (!st) st = ctrl_ss_isstable(&stable, &S, ar);
    if (st) FAIL(st);
    if (!stable) {
        if (dm) for (i = 0; i < n; ++i) dm_unstable(&dm[i]);
        if (mm) dm_unstable(mm);
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (dm)
        for (i = 0; i < n; ++i) {
            st = dm_single(&dm[i], &S, i, sigma, ar);
            if (st) FAIL(st);
        }
    if (mm) {
        if (n == 1 && dm) *mm = dm[0];
        else if (n == 1) st = dm_single(mm, &S, 0, sigma, ar);
        else st = dm_multi(mm, &S, sigma, ar);
        if (st) FAIL(st);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_diskmargin_io(ctrl_diskm *mmio, const ctrl_ss *P, const ctrl_ss *C, double sigma,
                       ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lft lp, lc, g;
    ctrl_ss G;
    int st, stable;
    if (C->ny != P->nu || C->nu != P->ny) return CTRL_E_DIM;
    st = as_lft(&lp, P, ar);
    if (!st) st = as_lft(&lc, C, ar);
    if (!st) st = ctrl_lft_loopio(&g, &lp, &lc, ar);
    if (!st) st = ctrl_lft_value(&G, &g, ar);
    if (!st) st = ctrl_ss_isstable(&stable, &G, ar);
    if (st) FAIL(st);
    if (!stable) dm_unstable(mmio);
    else st = dm_multi(mmio, &G, sigma, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

/* ======================================================================
 * robstab
 * ==================================================================== */

/* first-order all-pass section with phase th at w0 (rad/TimeUnit):
 * g = sg*(s - al)/(s + al) (continuous) or sg*(1 - al z)/(z - al)
 * (discrete); *stat = 1: static sg (th = 0 or pi, or w0 at 0 / Nyquist /
 * infinity). (A, B, C, D) of the section. */
static void allpass(double *A, double *B, double *C, double *D, int *stat, double th,
                    double w0, double Ts)
{
    double tiny = 1e-12;
    th = atan2(sin(th), cos(th));                      /* (-pi, pi] */
    *stat = 0;
    if (fabs(th) < tiny || fabs(fabs(th) - PI_) < tiny || !(w0 > 0.0) || w0 == HUGE_VAL ||
        (Ts != 0.0 && w0 >= nyq(Ts) * (1.0 - 1e-12))) {
        *stat = 1;
        *D = cos(th) >= 0.0 ? 1.0 : -1.0;
        *A = *B = *C = 0.0;
        return;
    }
    if (Ts == 0.0) {
        double sg, al;
        if (th > 0.0) { sg = 1.0; al = w0 / tan(0.5 * (PI_ - th)); }
        else { sg = -1.0; al = w0 / tan(-0.5 * th); }
        /* sg*(s - al)/(s + al) = sg*(1 - 2 al/(s + al)) */
        *A = -al;
        *B = 1.0;
        *C = -2.0 * al * sg;
        *D = sg;
    } else {
        double W = w0 * (Ts > 0.0 ? Ts : 1.0), sg, t, psi, al;
        if (th < 0.0) { sg = 1.0; t = th; } else { sg = -1.0; t = th - PI_; }
        psi = 0.5 * (t + W);
        al = tan(psi) / (tan(psi) * cos(W) - sin(W));
        /* sg*(1 - al z)/(z - al) = sg*(-al + (1 - al^2)/(z - al)) */
        *A = al;
        *B = 1.0;
        *C = sg * (1.0 - al * al);
        *D = -sg * al;
    }
}

/* Delta(s) with Delta(jw0) = d (ny-by-nu complex; its largest singular
 * triple s x y^H is used) and ||Delta||_inf = s: Delta = s X(s) Y(s)^T,
 * states [Y part; X part] */
static int interp_block(ctrl_ss *out, const cx *d, ctrl_int ny, ctrl_int nu, double w0,
                        double Ts, ctrl_arena *ar)
{
    size_t mark;
    ctrl_lint m = ny, n = nu, k = ny < nu ? ny : nu, lw, info = 0;
    cx *T, *U, *VT, *work;
    double *s, *rw, *Ax, *Bx, *Cx, *Dx, *Ay, *By, *Cy, *Dy, sv;
    int *sx, *sy;
    ctrl_int i, j, nx, nyst = 0, nxst = 0, *ty, *tx;
    if (ny == 0 || nu == 0) return ctrl_ss_static(out, ny, nu, NULL, Ts, ar);
    CTRL_TRY(ctrl_ss_alloc(out, ny + nu, ny, nu, Ts, ar));    /* room for every state */
    mark = ctrl_arena_mark(ar);
    lw = 2 * (m + n) + 64;
    T = ctrl_arena_cplx(ar, ny * nu);
    U = ctrl_arena_cplx(ar, ny * ny);
    VT = ctrl_arena_cplx(ar, nu * nu);
    work = ctrl_arena_cplx(ar, (ctrl_int)lw);
    s = ctrl_arena_doubles(ar, (ctrl_int)k);
    rw = ctrl_arena_doubles(ar, 5 * (ctrl_int)k + 5);
    Ax = ctrl_arena_doubles(ar, 4 * ny + 1);
    Ay = ctrl_arena_doubles(ar, 4 * nu + 1);
    sx = (int *)ctrl_arena_alloc(ar, (size_t)(ny + nu) * sizeof(int));
    ty = ctrl_arena_ints(ar, ny + nu);
    if (!T || !U || !VT || !work || !s || !rw || !Ax || !Ay || !sx || !ty) FAIL(CTRL_E_NOMEM);
    Bx = Ax + ny; Cx = Bx + ny; Dx = Cx + ny;
    By = Ay + nu; Cy = By + nu; Dy = Cy + nu;
    sy = sx + ny;
    tx = ty + nu;
    memcpy(T, d, (size_t)(ny * nu) * sizeof(cx));
    for (i = 0; i < ny * nu; ++i)
        if (!isfinite(T[i].re) || !isfinite(T[i].im)) FAIL(CTRL_E_ARG);
    CTRL_F77(zgesvd)("A", "A", &m, &n, T, &m, s, U, &m, VT, &n, work, &lw, rw, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    sv = s[0];
    /* x = U(:,1), y^H = VT(1,:); common phase: the largest |x_j| real */
    {
        ctrl_int jm = 0;
        double big = -1.0, c0, s0, ph;
        for (j = 0; j < ny; ++j) {
            double a = hypot(U[j].re, U[j].im);
            if (a > big) { big = a; jm = j; }
        }
        ph = atan2(U[jm].im, U[jm].re);
        c0 = cos(ph); s0 = sin(ph);
        for (j = 0; j < ny; ++j) {        /* x *= e^{-j ph} */
            double re = U[j].re * c0 + U[j].im * s0, im = U[j].im * c0 - U[j].re * s0;
            U[j].re = re; U[j].im = im;
        }
        for (j = 0; j < nu; ++j) {        /* y^H *= e^{j ph} */
            double re = VT[j * nu].re * c0 - VT[j * nu].im * s0;
            double im = VT[j * nu].im * c0 + VT[j * nu].re * s0;
            VT[j * nu].re = re; VT[j * nu].im = im;
        }
    }
    for (j = 0; j < ny; ++j) {            /* X_j(jw0) = x_j */
        double mag = hypot(U[j].re, U[j].im);
        allpass(&Ax[j], &Bx[j], &Cx[j], &Dx[j], &sx[j], atan2(U[j].im, U[j].re), w0, Ts);
        Cx[j] *= mag;
        Dx[j] *= mag;
    }
    for (j = 0; j < nu; ++j) {            /* Y_j(jw0) = conj(y_j) = (y^H)_j */
        double re = VT[j * nu].re, im = VT[j * nu].im, mag = hypot(re, im);
        allpass(&Ay[j], &By[j], &Cy[j], &Dy[j], &sy[j], atan2(im, re), w0, Ts);
        Cy[j] *= mag;
        Dy[j] *= mag;
    }
    for (j = 0; j < nu; ++j) ty[j] = sy[j] ? -1 : nyst++;
    for (j = 0; j < ny; ++j) tx[j] = sx[j] ? -1 : nyst + nxst++;
    nx = nyst + nxst;
    {
        double *A = out->A, *B = out->B, *C = out->C, *D = out->D;
        ctrl_int L = nx > 0 ? nx : 1, q;
        /* r = sum_j Y_j z_j: y states t = ty[j] */
        for (j = 0; j < nu; ++j)
            if (ty[j] >= 0) {
                A[ty[j] + ty[j] * L] = Ay[j];
                B[ty[j] + j * L] = By[j];
            }
        for (i = 0; i < ny; ++i) {
            /* x state of X_i: input r */
            if (tx[i] >= 0) {
                A[tx[i] + tx[i] * L] = Ax[i];
                for (j = 0; j < nu; ++j) {
                    if (ty[j] >= 0) A[tx[i] + ty[j] * L] += Bx[i] * Cy[j];
                    B[tx[i] + j * L] += Bx[i] * Dy[j];
                }
                C[i + tx[i] * ny] = sv * Cx[i];
            }
            /* Delta_i = sv (Cx_i x_i + Dx_i r) */
            for (j = 0; j < nu; ++j) {
                if (ty[j] >= 0) C[i + ty[j] * ny] += sv * Dx[i] * Cy[j];
                D[i + j * ny] = sv * Dx[i] * Dy[j];
            }
        }
        (void)q;
        out->nx = nx;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_robstab(ctrl_stabmarg *sm, ctrl_ss *wcu, const ctrl_lft *g, const double *bound,
                 ctrl_arena *ar)
{
    size_t mark;
    ctrl_int q, b, i, j, NW = ctrl_lft_nw(g), NZ = ctrl_lft_nz(g), nu = g->nu, ny = g->ny;
    ctrl_int *cnt, wo, ofs;
    double *blk, *sc;
    ctrl_ss Gs;
    ctrl_mublk mb;
    mupk pk;
    cx *VD, *dall;
    int st, stable;
    sm->LowerBound = sm->UpperBound = 0.0;
    sm->CriticalFrequency = NAN;
    for (b = 0; b < g->nblk; ++b)
        if (g->blk[b].type != CTRL_BLK_ULTIDYN) return CTRL_E_NOTIMPL;
    mark = ctrl_arena_mark(ar);
    cnt = ctrl_arena_ints(ar, g->nblk + 1);
    if (!cnt) FAIL(CTRL_E_NOMEM);
    for (b = 0; b < g->nblk; ++b) cnt[b] = 0;
    for (q = 0; q < g->nocc; ++q)
        if (++cnt[g->occ[q]] > 1) FAIL(CTRL_E_NOTIMPL);    /* repeated block */
    ctrl_arena_release(ar, mark);
    /* results that stay: the worst perturbation (zero until found) and the
     * destabilizing block values */
    if (wcu)
        for (b = 0; b < g->nblk; ++b)
            CTRL_TRY(ctrl_ss_static(&wcu[b], g->blk[b].ny, g->blk[b].nu, NULL, g->M.Ts, ar));
    dall = ctrl_arena_cplx(ar, NW * NZ + 1);
    if (!dall) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    st = ctrl_ss_isstable(&stable, &g->M, ar);
    if (st) FAIL(st);
    if (!stable || g->nocc == 0) {
        if (stable) sm->LowerBound = sm->UpperBound = HUGE_VAL;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    /* Gs: z <- w part of M, w channels scaled by the block bounds */
    st = ctrl_ss_create_dss(&Gs, g->M.nx, NZ, NW, g->M.A, NULL, NULL, NULL, g->M.E, g->M.Ts, ar);
    blk = ctrl_arena_doubles(ar, 2 * g->nocc);
    sc = ctrl_arena_doubles(ar, NW + 1);
    VD = ctrl_arena_cplx(ar, NW * NZ + 1);
    if (st || !blk || !sc || !VD) FAIL(st ? st : CTRL_E_NOMEM);
    wo = 0;
    for (q = 0; q < g->nocc; ++q) {
        const ctrl_block *x = &g->blk[g->occ[q]];
        double bd = bound ? bound[g->occ[q]] : 1.0;
        blk[q] = (double)x->ny;
        blk[q + g->nocc] = (double)x->nu;
        for (i = 0; i < x->ny; ++i) sc[wo + i] = bd;
        wo += x->ny;
    }
    for (j = 0; j < NW; ++j)
        for (i = 0; i < g->M.nx; ++i)
            Gs.B[i + j * g->M.nx] = sc[j] * g->M.B[i + (nu + j) * g->M.nx];
    for (j = 0; j < g->M.nx; ++j)
        for (i = 0; i < NZ; ++i)
            Gs.C[i + j * NZ] = g->M.C[(ny + i) + j * (ny + NZ)];
    for (j = 0; j < NW; ++j)
        for (i = 0; i < NZ; ++i)
            Gs.D[i + j * NZ] = sc[j] * g->M.D[(ny + i) + (nu + j) * (ny + NZ)];
    st = ctrl_mublk_init(&mb, blk, g->nocc, ar);
    if (!st) st = mu_peak(&pk, VD, &Gs, &mb, ar);
    if (st) FAIL(st);
    if (!(pk.ub > 0.0)) {
        sm->LowerBound = sm->UpperBound = HUGE_VAL;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    sm->LowerBound = 1.0 / pk.ub;
    sm->UpperBound = pk.lb > 0.0 ? 1.0 / pk.lb : HUGE_VAL;
    if (sm->UpperBound < sm->LowerBound) sm->UpperBound = sm->LowerBound;
    sm->CriticalFrequency = pk.w;
    /* block q of VD: rows co[q].. (its w channels), columns ro[q].. (z),
     * times the bound; stored by block in dall */
    ofs = 0;
    for (q = 0; q < g->nocc; ++q) {
        const ctrl_block *x = &g->blk[g->occ[q]];
        double bd = bound ? bound[g->occ[q]] : 1.0;
        for (j = 0; j < x->nu; ++j)
            for (i = 0; i < x->ny; ++i) {
                cx v = VD[(mb.co[q] + i) + (mb.ro[q] + j) * NW];
                dall[ofs + i + j * x->ny].re = bd * v.re;
                dall[ofs + i + j * x->ny].im = bd * v.im;
            }
        ofs += x->ny * x->nu;
    }
    ctrl_arena_release(ar, mark);
    if (wcu && pk.lb > 0.0 && pk.lb != HUGE_VAL) {
        ofs = 0;
        for (q = 0; q < g->nocc; ++q) {
            const ctrl_block *x = &g->blk[g->occ[q]];
            CTRL_TRY(interp_block(&wcu[g->occ[q]], dall + ofs, x->ny, x->nu, pk.w, g->M.Ts, ar));
            ofs += x->ny * x->nu;
        }
    }
    return CTRL_OK;
}
