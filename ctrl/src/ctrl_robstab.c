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
 * which equals mu for up to three complex blocks.
 *
 * Frequency certificate (mu_cert, complex blocks): a sweep can miss a
 * peak between its points. With gam = peak (1 + CERT_EPS) the whole axis
 * (discrete models through the bilinear map nu = tan(w Ts / 2), covered
 * in t = nu / (1 + nu) in [0, 1]) is covered by open intervals on which
 * a constant D-scaled gain sigma_max(D G D^-1) < gam (so mu < gam): first
 * D = I, then the mu scaling at points in the gaps; the crossings
 * sigma_max = gam are the imaginary eigenvalues of the Bruinsma-Steinbuch
 * Hamiltonian (ctrl__ham_imag). A point whose mu bound exceeds the peak
 * is a missed peak: refined, gam raised. LowerBound = 1/gam when the
 * cover closes (cert = 1), else 1/peak (cert = 0). MATLAB's LowerBound is
 * conservative by 0.1-0.2 % on the reference cases; ours by at most
 * CERT_EPS = 1e-4.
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
#include "ctrl/ctrl_sys.h"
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
    double ubc;         /* certified: mu(G(jw)) <= ubc at every w       */
    int cert;           /* 1: ubc certified (mu_cert), 0: ubc = ub only  */
    ctrl_int npts;      /* points the certificate needed (statistics)   */
} mupk;

static double nyq(double Ts)
{
    return PI_ / (Ts > 0.0 ? Ts : 1.0);
}

/* mu bounds of G at w (HUGE_VAL: G(inf) = D). VD (nc-by-nr) optional:
 * the destabilizing perturbation of the lower bound. */
static int mu_at_d(double *ub, double *lb, cx *VD, double *dl, double *dr, const ctrl_ss *G,
                   const ctrl_mublk *b, double w, unsigned opt, ctrl_muwarm *warm,
                   ctrl_arena *ar);

static int mu_at(double *ub, double *lb, cx *VD, const ctrl_ss *G, const ctrl_mublk *b,
                 double w, unsigned opt, ctrl_muwarm *warm, ctrl_arena *ar)
{
    return mu_at_d(ub, lb, VD, NULL, NULL, G, b, w, opt, warm, ar);
}

/* mu_at; dl (nr), dr (nc) optional: the diagonal scalings of the upper
 * bound (complex structures: sigma(diag(dl) M diag(dr)^-1) = ub/(1+5e-7)) */
static int mu_at_d(double *ub, double *lb, cx *VD, double *dl, double *dr, const ctrl_ss *G,
                   const ctrl_mublk *b, double w, unsigned opt, ctrl_muwarm *warm,
                   ctrl_arena *ar)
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
            if (dl) for (i = 0; i < b->nr; ++i) dl[i] = 1.0;
            if (dr) for (i = 0; i < b->nc; ++i) dr[i] = 1.0;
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
    if (dl && dr) {
        double *DL = ctrl_arena_doubles(ar, b->nr * b->nr + 1);
        double *DR = ctrl_arena_doubles(ar, b->nc * b->nc + 1);
        if (!DL || !DR) FAIL(CTRL_E_NOMEM);
        st = ctrl_mussvextract(NULL, DL, DR, NULL, NULL, NULL, NULL, NULL, NULL, NULL, b,
                               mi.bnds[0], mi.dvec, mi.gvec, mi.pvec);
        if (st) FAIL(st);
        for (i = 0; i < b->nr; ++i) dl[i] = DL[i + i * b->nr];
        for (i = 0; i < b->nc; ++i) dr[i] = DR[i + i * b->nc];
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

/* frequency grid of the sweep (ascending, unique, finite); band (NULL:
 * all) keeps the points in [band[0], band[1]] and adds its finite ends */
static int mu_grid(double **wout, ctrl_int *nwout, const ctrl_ss *G, const double *band,
                   ctrl_arena *ar)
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
    w = ctrl_arena_doubles(ar, ng + 2 * np + 5);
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
    if (band) {
        ctrl_int m = 0;
        for (k = 0; k < n; ++k)
            if (w[k] >= band[0] && w[k] <= band[1]) w[m++] = w[k];
        n = m;
        if (isfinite(band[0]) && (Ts == 0.0 || band[0] <= wN)) w[n++] = band[0];
        if (isfinite(band[1]) && (Ts == 0.0 || band[1] <= wN)) w[n++] = band[1];
    }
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
    CTRL_TRY(mu_at(&fx, &dum, NULL, G, b, lg ? exp(x) : x, CTRL_MU_OPT_NOLB, warm, ar));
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
        CTRL_TRY(mu_at(&fu, &dum, NULL, G, b, lg ? exp(u) : u, CTRL_MU_OPT_NOLB, warm, ar));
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

/* ======================================================================
 * guaranteed peak (frequency-interval certificate)
 *
 * sup_w mu(G(jw)) <= gam is certified by covering the whole frequency
 * axis, [0, Inf] (discrete: [0, pi/Ts] through the bilinear map, nu =
 * tan(w Ts/2), on the continuous equivalent), with intervals on which
 * sigma(Dl G Dr^-1) < gam for one constant scaling (Dl, Dr) that commutes
 * with the structure, so that mu <= sigma(Dl G Dr^-1) < gam there. An
 * interval is the component, around a point where the scaled gain is below
 * gam, of the set where no singular value of the scaled model equals gam;
 * those frequencies are the imaginary-axis eigenvalues of the scaled
 * model's Hamiltonian (Bruinsma-Steinbuch, as in norm(sys, Inf)). The
 * unscaled model covers every frequency with sigma(G) < gam in one test;
 * the remaining gaps get points with the mu upper bound's own scaling (the
 * peak first, then gap midpoints in log frequency). A point whose bound
 * exceeds the peak found so far is a missed peak: it is refined and gam
 * raised (intervals certified for a smaller gam stay valid).
 * gam = (1 + CERT_EPS) * peak: the certified bound is at most 1e-4 above
 * the bound at the peak frequency.
 * ==================================================================== */
#ifndef CERT_EPS
#define CERT_EPS 1e-4
#endif
#define CERT_MAXPTS 400

typedef struct { double lo, hi; } civ;   /* open interval in t = nu/(1+nu);
                                            lo < 0 covers nu = 0, hi > 1
                                            covers nu = Inf */

static double t_nu(double nu) { return nu == HUGE_VAL ? 1.0 : nu / (1.0 + nu); }
static double nu_t(double t) { return t >= 1.0 ? HUGE_VAL : (t <= 0.0 ? 0.0 : t / (1.0 - t)); }

/* original frequency (rad/TimeUnit) of the continuous-equivalent nu */
static double w_nu(double nu, double Ts)
{
    if (Ts == 0.0) return nu;
    if (nu == HUGE_VAL) return nyq(Ts);
    return 2.0 * atan(nu) / (Ts > 0.0 ? Ts : 1.0);
}

static double nu_w(double w, double Ts)
{
    if (Ts == 0.0) return w;
    if (w == HUGE_VAL || w >= nyq(Ts) * (1.0 - 1e-15)) return HUGE_VAL;
    return tan(0.5 * w * (Ts > 0.0 ? Ts : 1.0));
}

/* sigma_max of the continuous explicit model c at nu (HUGE_VAL: D) */
static int smax_nu(double *s, const ctrl_ss *c, double nu, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int ns = c->ny < c->nu ? c->ny : c->nu;
    ctrl_ss v = *c;
    double w = nu, *sv;
    int st;
    *s = 0.0;
    if (ns == 0) return CTRL_OK;
    sv = ctrl_arena_doubles(ar, ns);
    if (!sv) return CTRL_E_NOMEM;
    if (nu == HUGE_VAL) { v.nx = 0; w = 0.0; }
    st = ctrl_ss_sigma(sv, &v, 1, &w, 0, ar);
    if (st) FAIL(st);
    *s = sv[0];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* the first point of [0, 1] (t) that no interval covers: [*g0, *g1] is the
 * gap up to the next interval; 0 when everything is covered */
static int first_gap(double *g0, double *g1, const civ *iv, ctrl_int n)
{
    double pos = 0.0;
    ctrl_int i;
    int moved = 1;
    while (moved) {
        moved = 0;
        for (i = 0; i < n; ++i)
            if (iv[i].lo < pos && iv[i].hi > pos) { pos = iv[i].hi; moved = 1; }
    }
    if (pos > 1.0) return 0;
    *g0 = pos;
    *g1 = 1.0;
    for (i = 0; i < n; ++i)
        if (iv[i].lo >= pos && iv[i].lo < *g1) *g1 = iv[i].lo;
    return 1;
}

/* the intervals of the scaled model cs (continuous) for gam: around the
 * point nu_p (at which its gain is below gam) when nu_p >= 0, else (nu_p
 * < 0, unscaled model) every component whose gain is below gam.
 * Crossings within 1e-12 of nu_p are not crossings (every singular value
 * is below gam there). CTRL_E_SINGULAR: gam is a singular value of D. */
static int add_ivl(civ *iv, ctrl_int *niv, const ctrl_ss *cs, double gam, double nu_p,
                   double *wl, ctrl_arena *ar)
{
    ctrl_int nw = 0, i;
    double sinf;
    int st, infok;
    if (cs->nx > 0) {
        st = ctrl__ham_imag(wl, &nw, cs, gam, ar);
        if (st) return st;
    }
    CTRL_TRY(smax_nu(&sinf, cs, HUGE_VAL, ar));
    infok = sinf < gam;
    if (nu_p >= 0.0) {
        double lo = -1.0, hi = -1.0;
        for (i = 0; i < nw; ++i) {
            double x = wl[i];
            if (nu_p != HUGE_VAL && fabs(x - nu_p) <= 1e-12 * (nu_p > 1.0 ? nu_p : 1.0)) continue;
            if (x < nu_p) { if (x > lo) lo = x; }
            else if (hi < 0.0 || x < hi) hi = x;
        }
        iv[*niv].lo = lo < 0.0 ? -1.0 : t_nu(lo);
        iv[*niv].hi = nu_p == HUGE_VAL ? 2.0 : (hi < 0.0 ? (infok ? 2.0 : 1.0) : t_nu(hi));
        ++*niv;
        return CTRL_OK;
    }
    /* components between consecutive crossings (and 0, Inf) */
    for (i = 0; i <= nw; ++i) {
        double a = i == 0 ? 0.0 : wl[i - 1], b = i == nw ? HUGE_VAL : wl[i], rep, g;
        if (!(b > a)) continue;
        if (b == HUGE_VAL) rep = a > 0.0 ? 2.0 * a : 1.0;
        else if (a == 0.0) rep = 0.5 * b;
        else rep = sqrt(a * b);
        CTRL_TRY(smax_nu(&g, cs, rep, ar));
        if (!(g < gam)) continue;
        iv[*niv].lo = i == 0 ? -1.0 : t_nu(a);
        iv[*niv].hi = b == HUGE_VAL ? (infok ? 2.0 : 1.0) : t_nu(b);
        ++*niv;
    }
    return CTRL_OK;
}

/* certify the peak pk (from the sweep) of mu(G(jw)), complex blocks only;
 * may move the peak (pk->ub, pk->w) when the sweep missed one. band (NULL:
 * all): only the frequencies in [band[0], band[1]] are covered. */
static int mu_cert(mupk *pk, const ctrl_ss *G, const ctrl_mublk *b, ctrl_muwarm *warm,
                   const double *band, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss c, cs;
    ctrl_int nx, ny = G->ny, nu = G->nu, niv = 0, npt = 0, i, j;
    double wax, gam, *wl, *dl, *dr, *pts;
    civ *iv;
    int onaxis, st, peak_tried = 0;
    pk->cert = 0;
    pk->ubc = pk->ub;
    pk->npts = 0;
    if (b->nreal > 0 || !(pk->ub > 0.0) || pk->ub == HUGE_VAL) return CTRL_OK;
    st = ctrl__to_continuous(&c, &onaxis, &wax, G, ar);
    if (st == CTRL_E_IMPROPER || (!st && (onaxis || c.Ts != 0.0))) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (st) FAIL(st);
    nx = c.nx;
    cs = c;
    cs.B = ctrl_arena_doubles(ar, nx * nu + 1);
    cs.C = ctrl_arena_doubles(ar, ny * nx + 1);
    cs.D = ctrl_arena_doubles(ar, ny * nu + 1);
    wl = ctrl_arena_doubles(ar, 2 * nx + 2);
    dl = ctrl_arena_doubles(ar, ny + 1);
    dr = ctrl_arena_doubles(ar, nu + 1);
    pts = ctrl_arena_doubles(ar, CERT_MAXPTS + 1);
    iv = (civ *)ctrl_arena_alloc(ar, (size_t)(CERT_MAXPTS + 2 * nx + 6) * sizeof(civ));
    if (!cs.B || !cs.C || !cs.D || !wl || !dl || !dr || !pts || !iv) FAIL(CTRL_E_NOMEM);
    gam = pk->ub * (1.0 + CERT_EPS);
    /* 1. the unscaled model */
    for (;;) {
        st = add_ivl(iv, &niv, &c, gam, -1.0, wl, ar);
        if (st != CTRL_E_SINGULAR) break;
        gam *= 1.0 + 1e-9;
    }
    if (st) FAIL(st);
    /* outside the band: nothing to cover */
    if (band) {
        if (band[0] > 0.0) {
            iv[niv].lo = -1.0;
            iv[niv].hi = t_nu(nu_w(band[0], G->Ts));
            ++niv;
        }
        if (band[1] != HUGE_VAL && !(G->Ts != 0.0 && band[1] >= nyq(G->Ts))) {
            iv[niv].lo = t_nu(nu_w(band[1], G->Ts));
            iv[niv].hi = 2.0;
            ++niv;
        }
    }
    /* 2. points with their own scaling in the gaps */
    while (npt < CERT_MAXPTS) {
        double g0, g1, nup, wp, ubp, lbp, sp, nupk = nu_w(pk->w, G->Ts);
        if (!first_gap(&g0, &g1, iv, niv)) { pk->cert = 1; break; }
        if (!peak_tried && t_nu(nupk) >= g0 && t_nu(nupk) <= g1) {
            nup = nupk;
            peak_tried = 1;
        } else if (g0 <= 0.0) {
            nup = 0.0;
        } else if (g1 >= 1.0) {
            nup = HUGE_VAL;
            for (i = 0; i < npt; ++i) if (pts[i] == HUGE_VAL) break;
            if (i < npt) {                       /* Inf done: inside the gap */
                double a = nu_t(g0);
                nup = g0 >= 1.0 ? HUGE_VAL : 4.0 * a;
            }
        } else {
            double a = nu_t(g0), bb = nu_t(g1);
            nup = bb > a * (1.0 + 1e-12) ? sqrt(a * bb) : a;
        }
        for (i = 0; i < npt; ++i)
            if (pts[i] == nup || (nup != HUGE_VAL && fabs(pts[i] - nup) <= 1e-13 * nup)) break;
        if (i < npt) break;                      /* no progress: not certified */
        pts[npt++] = nup;
        wp = w_nu(nup, G->Ts);
        if (G->Ts == 0.0 && nup == HUGE_VAL) wp = HUGE_VAL;
        st = mu_at_d(&ubp, &lbp, NULL, dl, dr, G, b, wp, CTRL_MU_OPT_NOLB, warm, ar);
        if (st) FAIL(st);
        if (ubp == HUGE_VAL) break;
        if (ubp > pk->ub) {
            /* a peak the sweep missed: refine it between the gap's ends */
            pk->ub = ubp;
            pk->w = wp;
            if (wp != HUGE_VAL) {
                double lo = w_nu(nu_t(g0), G->Ts), hi = g1 >= 1.0 ? 4.0 * wp + 1.0 : w_nu(nu_t(g1), G->Ts);
                if (G->Ts != 0.0 && hi > nyq(G->Ts)) hi = nyq(G->Ts);
                if (band && lo < band[0]) lo = band[0];
                if (band && hi > band[1]) hi = band[1];
                if (hi > lo) {
                    st = mu_refine(&pk->w, &pk->ub, G, b, lo, hi, warm, ar);
                    if (st) FAIL(st);
                }
            }
            if (pk->ub * (1.0 + CERT_EPS) > gam) gam = pk->ub * (1.0 + CERT_EPS);
        }
        /* the scaled continuous model */
        for (j = 0; j < nu; ++j)
            for (i = 0; i < nx; ++i) cs.B[i + j * nx] = c.B[i + j * nx] / dr[j];
        for (j = 0; j < nx; ++j)
            for (i = 0; i < ny; ++i) cs.C[i + j * ny] = dl[i] * c.C[i + j * ny];
        for (j = 0; j < nu; ++j)
            for (i = 0; i < ny; ++i) cs.D[i + j * ny] = dl[i] * c.D[i + j * ny] / dr[j];
        st = smax_nu(&sp, &cs, nup, ar);
        if (st) FAIL(st);
        if (!(sp < gam)) break;                  /* rounding: not certified */
        for (;;) {
            st = add_ivl(iv, &niv, &cs, gam, nup, wl, ar);
            if (st != CTRL_E_SINGULAR) break;
            gam *= 1.0 + 1e-9;
        }
        if (st) FAIL(st);
    }
    pk->npts = npt;
    if (pk->cert) pk->ubc = gam;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* peak over frequency (band: [band[0], band[1]] only; NULL: all) of
 * mu(G(jw)) for the block structure b; G stable. VD (nc-by-nr, optional):
 * the destabilizing perturbation at the peak. */
static int mu_peak(mupk *pk, cx *VD, const ctrl_ss *G, const ctrl_mublk *b, const double *band,
                   ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double *w, *sv, *mu, best = 0.0, wbest = 0.0, dum;
    ctrl_int nw, ns = b->nr < b->nc ? b->nr : b->nc, k, i, *ord, ncand = 0, cand[3];
    ctrl_muwarm warm;
    int st;
    pk->ub = 0.0;
    pk->lb = 0.0;
    pk->w = NAN;
    pk->ubc = 0.0;
    pk->cert = 0;
    pk->npts = 0;
    st = mu_grid(&w, &nw, G, band, ar);
    if (st) FAIL(st);
    sv = ctrl_arena_doubles(ar, (ns > 0 ? ns : 1) * nw + 1);
    mu = ctrl_arena_doubles(ar, nw + 1);
    ord = ctrl_arena_ints(ar, nw + 1);
    warm.a = ctrl_arena_cplx(ar, b->nc + 1);
    warm.have = 0;
    if (!sv || !mu || !ord || !warm.a) FAIL(CTRL_E_NOMEM);
    if (ns == 0) { pk->cert = 1; ctrl_arena_release(ar, mark); return CTRL_OK; }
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
        st = mu_at(&mu[k], &dum, NULL, G, b, w[k], CTRL_MU_OPT_NOLB, &warm, ar);
        if (st) FAIL(st);
        if (mu[k] > best) { best = mu[k]; wbest = w[k]; }
    }
    if (G->Ts == 0.0 && (!band || band[1] == HUGE_VAL)) {
        /* infinite frequency */
        double minf;
        st = mu_at(&minf, &dum, NULL, G, b, HUGE_VAL, CTRL_MU_OPT_NOLB, &warm, ar);
        if (st) FAIL(st);
        if (minf > best) { best = minf; wbest = HUGE_VAL; }
    }
    if (best == HUGE_VAL) {
        pk->ub = pk->lb = pk->ubc = HUGE_VAL;
        pk->cert = 1;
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
    /* the certificate over every frequency (it may find a missed peak) */
    pk->ub = best;
    pk->w = wbest;
#ifndef CTRL_NO_MUCERT
    st = mu_cert(pk, G, b, &warm, band, ar);
    if (st) FAIL(st);
#endif
    best = pk->ub;
    wbest = pk->w;
    {
        double ub, lb;
        warm.have = 0;
        st = mu_at(&ub, &lb, VD, G, b, wbest, 0u, &warm, ar);
        if (st) FAIL(st);
        pk->ub = ub > best ? ub : best;
        pk->lb = lb;
        pk->w = wbest;
        if (!pk->cert || pk->ubc < pk->ub) pk->ubc = pk->ub;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* sup over frequency of mu(G(jw)) (mussv of a model, ctrl extension) */
int ctrl_mussv_peak(ctrl_mupeak *r, ctrl_cplx *VDelta, const ctrl_ss *G, const ctrl_mublk *b,
                    ctrl_arena *ar)
{
    size_t mark;
    ctrl_ss x;
    mupk pk;
    int st;
    if (!r || !G || !b || !ar) return CTRL_E_ARG;
    if (G->ny != b->nr || G->nu != b->nc) return CTRL_E_DIM;
    mark = ctrl_arena_mark(ar);
    x = *G;
    if (G->E) {
        st = ctrl_ss_explicit(&x, G, ar);
        if (st) FAIL(st);
    }
    st = mu_peak(&pk, VDelta, &x, b, NULL, ar);
    if (st) FAIL(st);
    r->bnds[0] = pk.ubc;
    r->bnds[1] = pk.lb;
    r->Frequency = pk.w;
    r->cert = pk.cert;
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
    r->cert = 1;
}

/* *ok = 1 when sigma(G(jw)) < g at every frequency (Hamiltonian level set
 * of the continuous equivalent: no crossing and below at infinity) */
static int below_everywhere(int *ok, const ctrl_ss *G, double g, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss c;
    ctrl_int nw = 0;
    double wax, sinf, *wl;
    int onaxis, st;
    *ok = 0;
    st = ctrl__to_continuous(&c, &onaxis, &wax, G, ar);
    if (st == CTRL_E_IMPROPER || (!st && (onaxis || c.Ts != 0.0))) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (st) FAIL(st);
    wl = ctrl_arena_doubles(ar, 2 * c.nx + 2);
    if (!wl) FAIL(CTRL_E_NOMEM);
    if (c.nx > 0) {
        st = ctrl__ham_imag(wl, &nw, &c, g, ar);
        if (st == CTRL_E_SINGULAR) { ctrl_arena_release(ar, mark); return CTRL_OK; }
        if (st) FAIL(st);
    }
    st = smax_nu(&sinf, &c, HUGE_VAL, ar);
    if (st) FAIL(st);
    *ok = nw == 0 && sinf < g;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* multiloop margin of G (injections -> loop signals), G stable. dl
 * (optional, G->ny): the destabilizing disk perturbation per channel at
 * the critical frequency (det(I - (G - aI) diag(dl)) = 0, |dl| =
 * UpperBound; 0 when there is none) */
static int dm_multi(ctrl_diskm *r, cx *dl, const ctrl_ss *G, double sigma, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss Gs;
    ctrl_mublk b;
    mupk pk;
    ctrl_int n = G->ny, j;
    cx *VD = ctrl_arena_cplx(ar, n * n + 1);
    int st;
    if (!VD) FAIL(CTRL_E_NOMEM);
    st = shift_d(&Gs, G, 0.5 * (1.0 - sigma), ar);
    if (!st) st = scalar_blocks(&b, G->ny, ar);
    if (!st) st = mu_peak(&pk, VD, &Gs, &b, NULL, ar);
    if (st) FAIL(st);
    if (dl)
        for (j = 0; j < n; ++j) {
            int ok = pk.lb > 0.0 && pk.lb != HUGE_VAL;
            dl[j].re = ok ? VD[b.co[j] + b.ro[j] * n].re : 0.0;
            dl[j].im = ok ? VD[b.co[j] + b.ro[j] * n].im : 0.0;
        }
    r->cert = pk.cert;
    r->LowerBound = pk.ubc > 0.0 ? 1.0 / pk.ubc : HUGE_VAL;
    r->UpperBound = pk.lb > 0.0 ? 1.0 / pk.lb : HUGE_VAL;
    if (r->UpperBound < r->LowerBound) r->UpperBound = r->LowerBound;
    ctrl_diskm_fill(r, r->LowerBound, sigma);
    r->LowerBound = r->DiskMargin;
    r->Frequency = pk.w;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* one channel: alpha = 1 / ||G_ii - a||_inf; dl (optional): the
 * destabilizing disk perturbation 1 / (G_ii - a) at the critical
 * frequency (0 when there is none) */
static int dm_single(ctrl_diskm *r, cx *dl, const ctrl_ss *G, ctrl_int i, double sigma,
                     ctrl_arena *ar)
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
    /* the peak is certified: no gain above g (1 + eps) anywhere, eps =
     * 1e-9, else 1e-6, else CERT_EPS (a peak at infinity approached within
     * rounding, D = I, can leave spurious crossings just above 1e-9) */
    r->cert = 1;
    if (g > 0.0 && g != HUGE_VAL) {
        static const double lev[3] = {1e-9, 1e-6, CERT_EPS};
        int q;
        for (q = 0; q < 3; ++q) {
            st = below_everywhere(&r->cert, &Gi, g * (1.0 + lev[q]), ar);
            if (st) FAIL(st);
            if (r->cert) break;
        }
    }
    r->LowerBound = alpha;
    r->UpperBound = alpha;
    r->Frequency = f;
    if (dl) {
        dl->re = dl->im = 0.0;
        if (g > 0.0 && g != HUGE_VAL) {
            cx h;
            if (f == HUGE_VAL) { h.re = Gi.D[0]; h.im = 0.0; }
            else {
                st = ctrl_ss_freqresp(&h, &Gi, 1, &f, ar);
                if (st) FAIL(st);
            }
            {
                double m = h.re * h.re + h.im * h.im;
                if (m > 0.0 && isfinite(m)) { dl->re = h.re / m; dl->im = -h.im / m; }
            }
        }
    }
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
    return ctrl_diskmargin_ex(dm, mm, NULL, NULL, L, sigma, ar);
}

int ctrl_diskmargin_ex(ctrl_diskm *dm, ctrl_diskm *mm, ctrl_cplx *ddm, ctrl_cplx *dmm,
                       const ctrl_ss *L, double sigma, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lft lp, lc, out[6];
    ctrl_ss I, S;
    ctrl_int n = L->ny, i;
    double *eye;
    int st, stable;
    if (L->ny != L->nu) return CTRL_E_DIM;
    for (i = 0; i < n; ++i) {
        if (ddm) ddm[i].re = ddm[i].im = 0.0;
        if (dmm) dmm[i].re = dmm[i].im = 0.0;
    }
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
            st = dm_single(&dm[i], ddm ? &ddm[i] : NULL, &S, i, sigma, ar);
            if (st) FAIL(st);
        }
    if (mm) {
        if (n == 1 && dm) {
            *mm = dm[0];
            if (dmm && ddm) dmm[0] = ddm[0];
            else if (dmm) st = dm_single(mm, dmm, &S, 0, sigma, ar);
        } else if (n == 1) st = dm_single(mm, dmm, &S, 0, sigma, ar);
        else st = dm_multi(mm, dmm, &S, sigma, ar);
        if (st) FAIL(st);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_diskmargin_io(ctrl_diskm *mmio, const ctrl_ss *P, const ctrl_ss *C, double sigma,
                       ctrl_arena *ar)
{
    return ctrl_diskmargin_io_ex(mmio, NULL, P, C, sigma, ar);
}

int ctrl_diskmargin_io_ex(ctrl_diskm *mmio, ctrl_cplx *dio, const ctrl_ss *P, const ctrl_ss *C,
                          double sigma, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lft lp, lc, g;
    ctrl_ss G;
    ctrl_int i;
    int st, stable;
    if (C->ny != P->nu || C->nu != P->ny) return CTRL_E_DIM;
    if (dio) for (i = 0; i < P->nu + P->ny; ++i) dio[i].re = dio[i].im = 0.0;
    st = as_lft(&lp, P, ar);
    if (!st) st = as_lft(&lc, C, ar);
    if (!st) st = ctrl_lft_loopio(&g, &lp, &lc, ar);
    if (!st) st = ctrl_lft_value(&G, &g, ar);
    if (!st) st = ctrl_ss_isstable(&stable, &G, ar);
    if (st) FAIL(st);
    if (!stable) dm_unstable(mmio);
    else if (G.ny == 1) st = dm_single(mmio, dio, &G, 0, sigma, ar);
    else st = dm_multi(mmio, dio, &G, sigma, ar);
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
        if (!(al > 1e-12 * w0 && al < HUGE_VAL)) {
            *stat = 1;                                 /* see below */
            *D = cos(th) >= 0.0 ? 1.0 : -1.0;
            *A = *B = *C = 0.0;
            return;
        }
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
        if (!(fabs(al) < 1.0 - 1e-9)) {
            /* a phase this close to 0 or pi at a frequency this close to
             * 0 or Nyquist needs a pole on the circle: the sign instead */
            *stat = 1;
            *D = cos(th) >= 0.0 ? 1.0 : -1.0;
            *A = *B = *C = 0.0;
            return;
        }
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

/* the uncertain part of g as a mu problem: tunable and analysis-point
 * blocks folded at their current value (ctrl_lft_fold_known), the
 * z <- w part of the folded model with the w channels scaled by the
 * bounds */
typedef struct {
    ctrl_lft u;         /* folded model: the ultidyn blocks of g, in order */
    ctrl_int *orig;     /* u.blk[k] is g->blk[orig[k]]                     */
    ctrl_ss Gs;         /* scaled z <- w model (u.nocc > 0)                 */
    ctrl_mublk mb;      /* one full complex block per occurrence            */
    int stable;         /* nominal stability (tunable blocks at their value) */
} rsys;

/* bound of folded block k: bound[orig[k]] times scale[orig[k]] (NULL: 1) */
static double rs_bound(const rsys *r, const double *bound, const double *scale, ctrl_int k)
{
    double bd = bound ? bound[r->orig[k]] : 1.0;
    if (scale) bd *= scale[r->orig[k]];
    return bd;
}

static int rs_init(rsys *r, const ctrl_lft *g, const double *bound, const double *scale,
                   ctrl_arena *ar)
{
    ctrl_int q, b, i, j, k, NW, NZ, nu = g->nu, ny = g->ny, wo, *cnt;
    double *blk, *sc;
    if (ctrl_lft_has_delay(g)) return CTRL_E_DELAY;   /* rational M only */
    CTRL_TRY(ctrl_lft_fold_known(&r->u, g, ar));
    r->orig = ctrl_arena_ints(ar, r->u.nblk + 1);
    cnt = ctrl_arena_ints(ar, r->u.nblk + 1);
    if (!r->orig || !cnt) return CTRL_E_NOMEM;
    for (b = 0, k = 0; b < g->nblk; ++b)
        if (g->blk[b].type == CTRL_BLK_ULTIDYN) r->orig[k++] = b;
    for (b = 0; b < r->u.nblk; ++b) cnt[b] = 0;
    for (q = 0; q < r->u.nocc; ++q)
        if (++cnt[r->u.occ[q]] > 1) return CTRL_E_NOTIMPL;    /* repeated block */
    CTRL_TRY(ctrl_ss_isstable(&r->stable, &r->u.M, ar));
    if (r->u.nocc == 0) return CTRL_OK;
    NW = ctrl_lft_nw(&r->u);
    NZ = ctrl_lft_nz(&r->u);
    CTRL_TRY(ctrl_ss_create_dss(&r->Gs, r->u.M.nx, NZ, NW, r->u.M.A, NULL, NULL, NULL, r->u.M.E,
                                r->u.M.Ts, ar));
    blk = ctrl_arena_doubles(ar, 2 * r->u.nocc);
    sc = ctrl_arena_doubles(ar, NW + 1);
    if (!blk || !sc) return CTRL_E_NOMEM;
    wo = 0;
    for (q = 0; q < r->u.nocc; ++q) {
        const ctrl_block *x = &r->u.blk[r->u.occ[q]];
        double bd = rs_bound(r, bound, scale, r->u.occ[q]);
        blk[q] = (double)x->ny;
        blk[q + r->u.nocc] = (double)x->nu;
        for (i = 0; i < x->ny; ++i) sc[wo + i] = bd;
        wo += x->ny;
    }
    for (j = 0; j < NW; ++j)
        for (i = 0; i < r->u.M.nx; ++i)
            r->Gs.B[i + j * r->u.M.nx] = sc[j] * r->u.M.B[i + (nu + j) * r->u.M.nx];
    for (j = 0; j < r->u.M.nx; ++j)
        for (i = 0; i < NZ; ++i)
            r->Gs.C[i + j * NZ] = r->u.M.C[(ny + i) + j * (ny + NZ)];
    for (j = 0; j < NW; ++j)
        for (i = 0; i < NZ; ++i)
            r->Gs.D[i + j * NZ] = sc[j] * r->u.M.D[(ny + i) + (nu + j) * (ny + NZ)];
    return ctrl_mublk_init(&r->mb, blk, r->u.nocc, ar);
}

/* the destabilizing block values of VD (nc-by-nr of r->mb) times their
 * bounds, by occurrence, into d */
static void rs_blocks(cx *d, const rsys *r, const cx *VD, const double *bound,
                      const double *scale)
{
    ctrl_int q, i, j, ofs = 0, NW = r->mb.nc;
    for (q = 0; q < r->u.nocc; ++q) {
        const ctrl_block *x = &r->u.blk[r->u.occ[q]];
        double bd = rs_bound(r, bound, scale, r->u.occ[q]);
        for (j = 0; j < x->nu; ++j)
            for (i = 0; i < x->ny; ++i) {
                cx v = VD[(r->mb.co[q] + i) + (r->mb.ro[q] + j) * NW];
                d[ofs + i + j * x->ny].re = bd * v.re;
                d[ofs + i + j * x->ny].im = bd * v.im;
            }
        ofs += x->ny * x->nu;
    }
}

/* wcu[g block] for the blocks of r: interpolants of d (rs_blocks) at w0.
 * Discrete: w0 beyond the Nyquist frequency is the point e^(j w0 Ts) of
 * the unit circle, i.e. |theta| / Ts with theta = w0 Ts wrapped to
 * (-pi, pi] (the conjugate values for theta < 0). */
static int rs_wcu(ctrl_ss *wcu, const ctrl_lft *u, const ctrl_int *orig, const cx *d, double w0,
                  ctrl_arena *ar)
{
    ctrl_int q, i, ofs = 0;
    double Ts = u->M.Ts;
    int cj = 0;
    if (Ts != 0.0 && w0 != HUGE_VAL && w0 > nyq(Ts)) {
        double T = Ts > 0.0 ? Ts : 1.0, th = fmod(w0 * T, 2.0 * PI_);
        if (th > PI_) { th = 2.0 * PI_ - th; cj = 1; }
        w0 = th / T;
    }
    for (q = 0; q < u->nocc; ++q) {
        const ctrl_block *x = &u->blk[u->occ[q]];
        ctrl_int n = x->ny * x->nu;
        cx *dq = (cx *)d + ofs;
        if (cj) {
            dq = ctrl_arena_cplx(ar, n + 1);
            if (!dq) return CTRL_E_NOMEM;
            for (i = 0; i < n; ++i) { dq[i].re = d[ofs + i].re; dq[i].im = -d[ofs + i].im; }
        }
        CTRL_TRY(interp_block(&wcu[orig[u->occ[q]]], dq, x->ny, x->nu, w0, Ts, ar));
        ofs += n;
    }
    return CTRL_OK;
}

int ctrl_robstab_interp(ctrl_ss *out, const ctrl_cplx *d, ctrl_int ny, ctrl_int nu, double w0,
                        double Ts, ctrl_arena *ar)
{
    ctrl_lft u;
    ctrl_block b;
    ctrl_int occ = 0, orig = 0;
    double v = 0.0;
    /* one block through rs_wcu (frequency folding of discrete models) */
    b.type = CTRL_BLK_ULTIDYN; b.id = 0; b.ny = ny; b.nu = nu; b.value = &v; b.offset = NULL;
    memset(&u, 0, sizeof u);
    u.M.Ts = Ts;
    u.nblk = 1; u.blk = &b;
    u.nocc = 1; u.occ = &occ;
    return rs_wcu(out, &u, &orig, d, w0, ar);
}

/* wcu[b] = static zero of block b's size (no destabilizing value) */
static int rs_zero_wcu(ctrl_ss *wcu, const ctrl_lft *g, ctrl_arena *ar)
{
    ctrl_int b;
    if (!wcu) return CTRL_OK;
    for (b = 0; b < g->nblk; ++b)
        CTRL_TRY(ctrl_ss_static(&wcu[b], g->blk[b].ny, g->blk[b].nu, NULL, g->M.Ts, ar));
    return CTRL_OK;
}

/* entries of the destabilizing values (sum ny*nu over the ultidyn
 * occurrences of g) */
static ctrl_int rs_dsize(const ctrl_lft *g)
{
    ctrl_int q, n = 0;
    for (q = 0; q < g->nocc; ++q)
        if (g->blk[g->occ[q]].type == CTRL_BLK_ULTIDYN)
            n += g->blk[g->occ[q]].ny * g->blk[g->occ[q]].nu;
    return n;
}

/* g with only its ultidyn occurrences (in order; the order of the folded
 * model's occurrences) and the identity block map: for rs_wcu once the
 * folded model is released */
static int rs_ulist(ctrl_lft *u, ctrl_int **orig, const ctrl_lft *g, ctrl_arena *ar)
{
    ctrl_int b, q, n = 0;
    *u = *g;
    *orig = ctrl_arena_ints(ar, g->nblk + 1);
    u->occ = ctrl_arena_ints(ar, g->nocc + 1);
    if (!*orig || !u->occ) return CTRL_E_NOMEM;
    for (b = 0; b < g->nblk; ++b) (*orig)[b] = b;
    for (q = 0; q < g->nocc; ++q)
        if (g->blk[g->occ[q]].type == CTRL_BLK_ULTIDYN) u->occ[n++] = g->occ[q];
    u->nocc = n;
    return CTRL_OK;
}

int ctrl_robstab_ex(ctrl_stabmarg *sm, ctrl_ss *wcu, const ctrl_lft *g, const double *bound,
                    const double *scale, const double *band, ctrl_arena *ar)
{
    size_t mark;
    rsys r;
    mupk pk;
    cx *VD, *dall;
    ctrl_int *orig;
    ctrl_lft u;
    sm->LowerBound = sm->UpperBound = 0.0;
    sm->CriticalFrequency = NAN;
    sm->cert = 1;
    if (band && !(band[0] >= 0.0 && band[1] >= band[0])) return CTRL_E_ARG;
    /* results that stay: the worst perturbation (zero until found) and the
     * destabilizing block values */
    CTRL_TRY(rs_zero_wcu(wcu, g, ar));
    CTRL_TRY(rs_ulist(&u, &orig, g, ar));
    dall = ctrl_arena_cplx(ar, rs_dsize(g) + 1);
    if (!dall) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    {
        int st = rs_init(&r, g, bound, scale, ar);
        if (st) FAIL(st);
    }
    /* stable for every perturbation: infinite margins, CriticalFrequency 0
     * (MATLAB); no uncertain block (classes/robstab/ss ...): infinite
     * margins, NaN; nominally unstable: zero margins, NaN */
    if (!r.stable || r.u.nocc == 0) {
        if (r.stable) {
            sm->LowerBound = sm->UpperBound = HUGE_VAL;
            sm->CriticalFrequency = r.u.nocc == 0 ? NAN : 0.0;
        }
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    VD = ctrl_arena_cplx(ar, r.mb.nc * r.mb.nr + 1);
    if (!VD) FAIL(CTRL_E_NOMEM);
    {
        int st = mu_peak(&pk, VD, &r.Gs, &r.mb, band, ar);
        if (st) FAIL(st);
    }
    if (!(pk.ub > 0.0)) {
        sm->LowerBound = sm->UpperBound = HUGE_VAL;
        sm->CriticalFrequency = 0.0;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    sm->LowerBound = 1.0 / pk.ubc;
    sm->cert = pk.cert;
    sm->UpperBound = pk.lb > 0.0 ? 1.0 / pk.lb : HUGE_VAL;
    if (sm->UpperBound < sm->LowerBound) sm->UpperBound = sm->LowerBound;
    sm->CriticalFrequency = pk.w;
    rs_blocks(dall, &r, VD, bound, scale);
    ctrl_arena_release(ar, mark);
    if (wcu && pk.lb > 0.0 && pk.lb != HUGE_VAL) return rs_wcu(wcu, &u, orig, dall, pk.w, ar);
    return CTRL_OK;
}

int ctrl_robstab(ctrl_stabmarg *sm, ctrl_ss *wcu, const ctrl_lft *g, const double *bound,
                 ctrl_arena *ar)
{
    return ctrl_robstab_ex(sm, wcu, g, bound, NULL, NULL, ar);
}

int ctrl_robstab_freq(double *lbw, double *ubw, ctrl_ss *wcu, int *stable, const ctrl_lft *g,
                      const double *bound, const double *scale, const double *w, ctrl_int nw,
                      ctrl_arena *ar)
{
    size_t mark;
    rsys r;
    cx *VD, *dall;
    ctrl_int k, nd = rs_dsize(g), *orig;
    ctrl_lft u;
    ctrl_muwarm warm;
    int st;
    if (stable) *stable = 0;
    for (k = 0; k < nw; ++k) {
        if (!(w[k] >= 0.0)) return CTRL_E_ARG;
        lbw[k] = ubw[k] = 0.0;
    }
    if (wcu)
        for (k = 0; k < nw; ++k) CTRL_TRY(rs_zero_wcu(wcu + k * g->nblk, g, ar));
    CTRL_TRY(rs_ulist(&u, &orig, g, ar));
    dall = ctrl_arena_cplx(ar, nd * (nw > 0 ? nw : 1) + 1);
    if (!dall) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    st = rs_init(&r, g, bound, scale, ar);
    if (st) FAIL(st);
    if (stable) *stable = r.stable;
    if (r.u.nocc == 0) {
        for (k = 0; k < nw; ++k) lbw[k] = ubw[k] = HUGE_VAL;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    VD = ctrl_arena_cplx(ar, r.mb.nc * r.mb.nr + 1);
    warm.a = ctrl_arena_cplx(ar, r.mb.nc + 1);
    warm.have = 0;
    if (!VD || !warm.a) FAIL(CTRL_E_NOMEM);
    for (k = 0; k < nw; ++k) {
        double ub, lb;
        st = mu_at(&ub, &lb, VD, &r.Gs, &r.mb, w[k], 0u, &warm, ar);
        if (st) FAIL(st);
        lbw[k] = ub > 0.0 ? 1.0 / ub : HUGE_VAL;
        ubw[k] = lb > 0.0 ? 1.0 / lb : HUGE_VAL;
        if (ubw[k] < lbw[k]) ubw[k] = lbw[k];
        if (lb > 0.0 && lb != HUGE_VAL) rs_blocks(dall + k * nd, &r, VD, bound, scale);
        else {
            ctrl_int i;
            for (i = 0; i < nd; ++i) dall[k * nd + i].re = dall[k * nd + i].im = 0.0;
        }
    }
    ctrl_arena_release(ar, mark);
    if (wcu)
        for (k = 0; k < nw; ++k)
            if (ubw[k] != HUGE_VAL && ubw[k] > 0.0)
                CTRL_TRY(rs_wcu(wcu + k * g->nblk, &u, orig, dall + k * nd, w[k], ar));
    return CTRL_OK;
}

int ctrl_robstab_grid(double **w, ctrl_int *nw, const ctrl_lft *g, const ctrl_stabmarg *sm,
                      const double *band, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_ss v;
    ctrl_sys x;
    double *wg, *out, wc = sm ? sm->CriticalFrequency : NAN;
    ctrl_int ng, n = 0, k;
    int st;
    *w = NULL;
    *nw = 0;
    st = ctrl_lft_value(&v, g, ar);
    if (st) FAIL(st);
    ctrl_sys_wrap_ss(&x, &v);
    st = ctrl_sys_freqgrid(&wg, &ng, &x, band, CTRL_FG_SIGMA, ar);
    if (st) FAIL(st);
    out = ctrl_arena_doubles(ar, ng + 1);
    if (!out) FAIL(CTRL_E_NOMEM);
    for (k = 0; k < ng; ++k)
        if (!band || (wg[k] >= band[0] && wg[k] <= band[1])) out[n++] = wg[k];
    if (isfinite(wc) && (!band || (wc >= band[0] && wc <= band[1]))) {
        for (k = 0; k < n && out[k] < wc; ++k) ;
        if (!(k < n && out[k] == wc)) {
            memmove(out + k + 1, out + k, (size_t)(n - k) * sizeof(double));
            out[k] = wc;
            ++n;
        }
    }
    ctrl_arena_release(ar, mark);
    *w = ctrl_arena_doubles(ar, n + 1);
    if (!*w) return CTRL_E_NOMEM;
    memmove(*w, out, (size_t)n * sizeof(double));
    *nw = n;
    return CTRL_OK;
}

int ctrl_robstab_sens(double *sens, const ctrl_lft *g, const double *bound, const double *band,
                      const double *w, ctrl_int nw, double pct, double m0, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double *scale, *lbw = NULL, *ubw = NULL;
    ctrl_int b, k;
    int st;
    if (!(pct > 0.0)) return CTRL_E_ARG;
    scale = ctrl_arena_doubles(ar, g->nblk + 1);
    if (w) {
        lbw = ctrl_arena_doubles(ar, nw + 1);
        ubw = ctrl_arena_doubles(ar, nw + 1);
    }
    if (!scale || (w && (!lbw || !ubw))) FAIL(CTRL_E_NOMEM);
    for (b = 0; b < g->nblk; ++b) scale[b] = 1.0;
    for (b = 0; b < g->nblk; ++b) {
        double m2;
        sens[b] = NAN;
        if (g->blk[b].type != CTRL_BLK_ULTIDYN) continue;
        scale[b] = 1.0 + pct / 100.0;
        if (w) {
            st = ctrl_robstab_freq(lbw, ubw, NULL, NULL, g, bound, scale, w, nw, ar);
            if (st) FAIL(st);
            m2 = HUGE_VAL;
            for (k = 0; k < nw; ++k) if (lbw[k] < m2) m2 = lbw[k];
        } else {
            ctrl_stabmarg s2;
            st = ctrl_robstab_ex(&s2, NULL, g, bound, scale, band, ar);
            if (st) FAIL(st);
            m2 = s2.LowerBound;
        }
        scale[b] = 1.0;
        if (m0 == HUGE_VAL) sens[b] = m2 == HUGE_VAL ? 0.0 : NAN;
        else if (m0 > 0.0) sens[b] = 100.0 * (m0 - m2) / m0 / (pct / 100.0);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * disk-margin worst perturbation (MATLAB R2020a WorstPerturbation)
 * ==================================================================== */
int ctrl_diskm_wp(ctrl_ss *F, const ctrl_cplx *dl, ctrl_int n, double w0, double sigma,
                  double Ts, ctrl_arena *ar)
{
    size_t mark;
    double b = 0.5 * (1.0 + sigma);
    ctrl_ss *f;
    ctrl_int j, nx = 0, ox, i, k;
    f = (ctrl_ss *)ctrl_arena_alloc(ar, (size_t)(n + 1) * sizeof(ctrl_ss));
    if (!f) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    for (j = 0; j < n; ++j) {
        ctrl_ss d;
        double one = 1.0, q;
        int zero = !(dl[j].re != 0.0 || dl[j].im != 0.0) || !isfinite(w0 == HUGE_VAL ? 0.0 : w0) ||
                   w0 != w0;
        if (!zero) {
            int st = interp_block(&d, &dl[j], 1, 1, w0, Ts, ar);
            if (st) FAIL(st);
            q = 1.0 - b * d.D[0];
            if (fabs(q) < 1e-12) zero = 1;
        }
        if (zero) {
            int st = ctrl_ss_static(&f[j], 1, 1, &one, Ts, ar);
            if (st) FAIL(st);
            continue;
        }
        /* f = 1 + d / (1 - b d) */
        {
            int st = ctrl_ss_alloc(&f[j], d.nx, 1, 1, Ts, ar);
            if (st) FAIL(st);
        }
        for (k = 0; k < d.nx; ++k) {
            for (i = 0; i < d.nx; ++i)
                f[j].A[i + k * d.nx] = d.A[i + k * d.nx] + b * d.B[i] * d.C[k] / q;
            f[j].B[k] = d.B[k] / q;
            f[j].C[k] = d.C[k] / q;
        }
        f[j].D[0] = 1.0 + d.D[0] / q;
        nx += d.nx;
    }
    /* F = blkdiag(f_j): the result follows the scratch (kept) */
    {
        int st = ctrl_ss_alloc(F, nx, n, n, Ts, ar);
        if (st) FAIL(st);
    }
    ox = 0;
    for (j = 0; j < n; ++j) {
        ctrl_int m = f[j].nx;
        for (k = 0; k < m; ++k) {
            for (i = 0; i < m; ++i) F->A[(ox + i) + (ox + k) * nx] = f[j].A[i + k * m];
            F->B[(ox + k) + j * nx] = f[j].B[k];
            F->C[j + (ox + k) * n] = f[j].C[k];
        }
        F->D[j + j * n] = f[j].D[0];
        ox += m;
    }
    return CTRL_OK;
}

void ctrl_diskm_gmin(ctrl_diskm *r, double sigma)
{
    double a = 0.5 * (1.0 - sigma), b = 0.5 * (1.0 + sigma), al = r->DiskMargin;
    if (al == 0.0) return;
    if (al == HUGE_VAL) r->GainMargin[0] = b > 0.0 ? -a / b : -HUGE_VAL;
    else r->GainMargin[0] = (1.0 - a * al) / (1.0 + b * al);
}
