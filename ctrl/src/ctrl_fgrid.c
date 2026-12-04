/* ctrl_fgrid.c - MATLAB's automatic frequency grid: freqresp(sys), sigma(sys)
 * and sigma(sys, {wmin, wmax}) (measured: round-5 freq/freqresp_auto and
 * freq/sigma_auto, round-6 probe/freqgrid, round-7 probe2/freqgrid,
 * round-8 probe3/cfreq and probe3/dfreq).
 *
 * Dynamics: sigma of an ss model uses its poles and invariant zeros;
 * sigma of tf/zpk and freqresp of any model the zeros and poles of every
 * I/O pair (ss: zpk(sys)). A root r gives a mode s = r (discrete:
 * s = log(r)/Ts) with natural frequency wn = |s| and damping zeta =
 * -Re(s)/wn; roots at s = 0 (integrators, differentiators), z = 0 and
 * infinity are not modes. Discrete modes faster than the Nyquist
 * frequency wN = pi/Ts count at wN.
 *
 * Automatic grid (continuous):
 *   base     10.^linspace(log10(wmin/50), log10(50 wmax), n),
 *            n = ceil(15 * decades) (15 points per decade)
 *   focus    tf/zpk models: for every I/O pair G (gain aside) the band
 *            from the first frequency where |G(jw)/Glf(jw) - 1| > 0.0548
 *            to the last where |G(jw)/Ghf(jw) - 1| > 0.0548 (Glf, Ghf: the
 *            low- and high-frequency asymptotes c (jw)^k), and at least
 *            from the power of 10 strictly below the smallest root to the
 *            one strictly above the largest; ss models: each mode covers
 *            the band where
 *            the phase of its factor is more than 3 degrees (T = tan 3 deg)
 *            from both asymptotes: real wn T ... wn / T, complex pair
 *            wn u ... wn / u with u = (sqrt(zeta^2 + T^2) - |zeta|) / T.
 *            The hull of the bands is rounded out to powers of 10, base
 *            points outside it are dropped and every power of 10 inside
 *            it is added. Roots (modes) beyond the first gap of 4 decades
 *            or more between consecutive natural frequencies leave the
 *            focus (the base grid keeps them)
 *   gap      a gap of more than 3.5 decades between consecutive modes
 *            (lower one w1): the base points within 0.3257 decades of
 *            w1*10^1.75 go, w1*10^1.5 and w1*10^2 come
 *   resonance (complex mode with |zeta| < 0.5): the peak frequency wr =
 *            wn sqrt(1 - 2 zeta^2) (discrete: the peak of 1/|(z - r)(z -
 *            r')| on the unit circle, acos((1 + |r|^2)/(2|r|) cos(angle
 *            r))/Ts) and wr*10^(+-d_k), d_k = sum of increments a q^(i-1),
 *            a = 0.7 sqrt(|zeta|)/N, q = 1 + (1 - 0.7 sqrt(|zeta|))/
 *            (0.30103 N) (N = 15 points per decade; |zeta| at least 0.005),
 *            as long as d_k <= 0.3257 (denser range grids: as long as d_k
 *            stays within the last offset for N = 15); base points
 *            within d_max of wr are dropped; a point wr*10^(+-d_k) of one resonance is dropped
 *            where another resonance (centre wr2) is denser: the step
 *            d2_l - d2_(l-1) of its interval d2_(l-1) <= |log10(wr*10^(+-
 *            d_k)/wr2)| < d2_l is below 0.99 (d_k - d_(k-1)) (the centre
 *            wr: below 0.99 d_1); the centre of an undamped mode (|zeta|
 *            < sqrt(eps)) is wr*10^-sqrt(eps)
 *   freqresp of a continuous SISO model: the frequencies where the phase
 *            is stationary, and those of roots on the imaginary axis (Re r
 *            = 0) unless the rest of the phase is flat, are added
 *   no modes [0.1, 10] with 40 points, and 1
 * Range {wmin, wmax}: 10.^linspace(log10 wmin, log10 wmax, ceil(N *
 * decades)), N = max(15, min(40, ceil(40 / decades))) points per decade,
 * and the resonance points (with this N) that fall inside the range, the
 * centre too outside it (the ends of the range stay); no decades.
 * Discrete (Nyquist frequency wN; a root r gives the mode log(r)/Ts; a
 * real mode faster than wN counts as wN): 10.^linspace(log10(wmin/50),
 * log10(wN/2), ceil(N * decades)), N = max(15, min(40, ceil(40 / decades
 * from wmin/50 to wN))), then wN 2^(-k/5), k = 4..0; focus from the power
 * of 10 below lo, lo = the first frequency where an I/O pair leaves G(1)
 * by more than 0.0548 (|G(e^jwTs)/G(1) - 1|, roots at z = 1 aside; ss
 * models too; without a focus: the low end of the mode bands), at most
 * the power of 10 below wN/100, to the power of 10 above sqrt(10) wmax, or
 * to wN when that one is within a decade of wN (the points above it go);
 * resonance points with this N as long as d_k <= 0.3257, none above wN; wN
 * itself stays.
 * Models without modes (static, integrator, delay) are provisional.
 *
 * The data fix the constants to: 0.0548 in 0.0542 ... 0.0554, 0.99 in
 * 0.989 ... 0.991, 0.3257 in [0.32536, 0.32612), the root margin in
 * (0, 0.26] decades, the gap thresholds in (3.477, 3.699] and (3.996, 4]
 * decades.
 * Provisional: discrete models without modes (static, integrator, delay:
 * MATLAB gives a few powers of 10 there), discrete models whose only mode
 * lies beyond the Nyquist frequency (a lone real pole in -0.6 ... 0:
 * MATLAB's base starts at 0.1 rad/s with 20 points per decade), an
 * integrator next to a slow discrete mode (MATLAB's base starts about
 * 0.11 decades lower), the gap rules for discrete models, and one discrete
 * ss model (ss1: MATLAB's focus starts a decade higher and keeps wN/2
 * inside a resonance). */
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_sys.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define FG_DENS     15.0   /* base grid: points per decade */
#define FG_EXT      50.0   /* base grid: wmin/50 ... 50 wmax */
#define FG_PHTOL    (3.14159265358979323846 / 60.0)  /* focus: 3 degrees of phase */
#define FG_ZETA_RES 0.5    /* resonance refinement below this damping */
#define FG_ZETA_MIN 0.005  /* damping floor of the refinement points */
#define FG_RES_HALF 0.3257 /* half width of the refinement (decades) */
#define FG_MINPTS   40.0   /* range grids (points, at most per decade), static model */
#define FG_LTOL     1e-12  /* equal frequencies (log10) */
#define FG_MERGE    0.0    /* grid points merged (log10): only equal ones */
#define FG_DEVTOL   0.0548 /* focus of tf/zpk: deviation from the asymptotes */
#define FG_DHI      0.5    /* discrete focus: to the decade above sqrt(10) wmax */
#define FG_ROOTW    1e-9   /* focus of tf/zpk: the decades strictly beyond the roots */
#define FG_GAPWIN   3.5    /* a gap of more than this (decades) between modes ... */
#define FG_GAPC     1.75   /* ... gets a sparse window this far above its lower mode */
#define FG_GAPPT    0.25   /* ... with points this far from its centre */
#define FG_GAPCUT   4.0    /* modes beyond a gap of this many decades leave the focus */
#define FG_DENSER   0.99   /* refinement point dropped for a denser resonance */
#define FG_SQRTEPS  1.4901161193847656e-08  /* sqrt(eps) */

typedef struct {
    double wn, zeta, wr;   /* wr: resonance (peak) frequency, 0 if none */
    int cplx;
} fg_mode;

static int dcmp(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return x < y ? -1 : (x > y ? 1 : 0);
}

/* MATLAB's linspace(d1, d2, n) */
static void linsp(double *y, double d1, double d2, ctrl_int n)
{
    ctrl_int k;
    if (n == 1) { y[0] = d2; return; }
    for (k = 0; k < n; ++k) y[k] = d1 + (double)k * (d2 - d1) / (double)(n - 1);
    y[0] = d1;
    y[n - 1] = d2;
}

/* refinement offsets (decades) of a resonance with damping zeta; d room for
 * FG_MAXREF entries; returns the count */
#define FG_MAXREF 400
static ctrl_int ref_steps(double *d, double zeta, double N, double lim)
{
    double a, q, s = 0.0, inc;
    ctrl_int m = 0;
    a = 0.7 * sqrt(zeta) / N;
    q = 1.0 + (1.0 - 0.7 * sqrt(zeta)) / (0.30103 * N);
    inc = a;
    if (!(a > 0.0) || !(q > 1.0)) return 0;
    while (m < FG_MAXREF && s + inc <= lim) {
        s += inc;
        if (d) d[m] = s;
        ++m;
        inc *= q;
    }
    return m;
}

static ctrl_int ref_offsets(double *d, double zeta, double N, int range)
{
    double last[FG_MAXREF];
    ctrl_int m;
    zeta = fabs(zeta);
    if (zeta < FG_ZETA_MIN) zeta = FG_ZETA_MIN;
    if (N <= FG_DENS || !range) return ref_steps(d, zeta, N, FG_RES_HALF);
    /* denser range grids: the extent of the 15-point refinement */
    m = ref_steps(last, zeta, FG_DENS, FG_RES_HALF);
    if (m == 0) return 0;
    return ref_steps(d, zeta, N, last[m - 1] * (1.0 + 1e-12));
}

/* the modes beyond the first gap of FG_GAPCUT decades or more between
 * consecutive natural frequencies (log10 in lw, any order) leave the focus:
 * returns the log10 of the largest frequency kept (HUGE_VAL: all kept) */
static double gap_cut(double *lw, ctrl_int n)
{
    ctrl_int i;
    qsort(lw, (size_t)n, sizeof(double), dcmp);
    for (i = 0; i + 1 < n; ++i)
        if (lw[i + 1] - lw[i] >= FG_GAPCUT - FG_LTOL) return lw[i];
    return HUGE_VAL;
}

/* log10 of the resonance frequency of mode md (clipped to the Nyquist
 * frequency); 0 if the mode has no refinement points */
static int res_centre(double *p, const fg_mode *md, int disc, double lwN)
{
    if (!(md->wr > 0.0)) return 0;
    *p = log10(md->wr);
    if (disc && *p > lwN) *p = lwN;
    return 1;
}

int ctrl_freqgrid(double **wout, ctrl_int *nw, const ctrl_cplx *r, ctrl_int nr, double Ts,
                  const double *range, const double *focus, const double *xw, ctrl_int nxw,
                  ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    int disc = Ts != 0.0;
    double ts = Ts > 0.0 ? Ts : 1.0, wN = disc ? 3.14159265358979323846 / ts : HUGE_VAL;
    double lwN = disc ? log10(wN) : HUGE_VAL;
    double wmin = HUGE_VAL, wmax = 0.0, scale = 0.0, lo, hi, L0, L1, Nref, cut = HUGE_VAL;
    double *lw;
    fg_mode *md;
    ctrl_int nm = 0, i, k, nb, cap, np = 0, nref = 0;
    double *pts, *base, *off, *off2, *res;
    int *isdec;
    *wout = NULL;
    *nw = 0;
    md = (fg_mode *)ctrl_arena_alloc(ar, (size_t)(nr + 1) * sizeof(fg_mode));
    lw = ctrl_arena_doubles(ar, nr + 1);
    off = ctrl_arena_doubles(ar, FG_MAXREF);
    off2 = ctrl_arena_doubles(ar, FG_MAXREF);
    if (!md || !lw || !off || !off2) FAIL(CTRL_E_NOMEM);
    /* ---- modes */
    for (i = 0; i < nr; ++i) {
        double re = r[i].re, im = r[i].im, wn;
        if (!(fabs(re) < HUGE_VAL) || !(fabs(im) < HUGE_VAL)) continue;
        if (disc) {
            double m = hypot(re, im);
            if (m == 0.0) continue;
            re = log(m) / ts;
            im = atan2(im, r[i].re) / ts;
        }
        wn = hypot(re, im);
        if (wn > scale) scale = wn;
    }
    for (i = 0; i < nr; ++i) {
        double re = r[i].re, im = r[i].im, wn;
        if (!(fabs(re) < HUGE_VAL) || !(fabs(im) < HUGE_VAL)) continue;
        if (disc) {
            double m = hypot(re, im);
            if (m == 0.0) continue;
            re = log(m) / ts;
            im = atan2(im, r[i].re) / ts;
        }
        if (im < 0.0) continue;                 /* one member of a pair */
        wn = hypot(re, im);
        if (!(wn > 1e3 * DBL_EPSILON * (scale > 1.0 ? scale : 1.0))) continue;
        md[nm].zeta = -re / wn;
        md[nm].cplx = im != 0.0;
        md[nm].wr = 0.0;
        /* (MATLAB: a discretized zeta = 0.5 lands on either side within
         * 1e-15; the side follows these data) */
        if (md[nm].cplx && fabs(md[nm].zeta) < FG_ZETA_RES - 1e-15) {
            if (disc) {
                /* peak of 1/|(z - r)(z - conj(r))| on the unit circle */
                double m = hypot(r[i].re, r[i].im);
                double c = (1.0 + m * m) / (2.0 * m) * (r[i].re / m);
                c = c > 1.0 ? 1.0 : (c < -1.0 ? -1.0 : c);
                md[nm].wr = acos(c) / ts;
            } else if (1.0 - 2.0 * md[nm].zeta * md[nm].zeta > 0.0) {
                md[nm].wr = wn * sqrt(1.0 - 2.0 * md[nm].zeta * md[nm].zeta);
            }
        }
        if (disc && !md[nm].cplx && wn > wN) wn = wN;
        md[nm].wn = wn;
        if (wn < wmin) wmin = wn;
        if (wn > wmax) wmax = wn;
        lw[nm] = log10(wn);
        ++nm;
    }
    /* continuous: modes beyond a gap of FG_GAPCUT decades leave the focus */
    if (!disc && nm > 1) cut = gap_cut(lw, nm);
    /* ---- base grid and its limits */
    if (range) {
        if (!(range[0] > 0.0) || !(range[1] > range[0])) FAIL(CTRL_E_ARG);
        L0 = log10(range[0]);
        L1 = log10(disc && range[1] > wN ? wN : range[1]);
        if (!(L1 > L0)) FAIL(CTRL_E_ARG);
        /* N = max(15, min(40, ceil(40/decades))) points per decade */
        Nref = ceil(FG_MINPTS / (L1 - L0) - 1e-9);
        if (Nref > FG_MINPTS) Nref = FG_MINPTS;
        if (Nref < FG_DENS) Nref = FG_DENS;
        nb = (ctrl_int)ceil(Nref * (L1 - L0) - 1e-9);
        if (nb < 2) nb = 2;
        lo = L0;
        hi = L1;
    } else if (nm == 0) {
        L0 = -1.0;
        L1 = 1.0;
        if (disc && L1 > lwN) L1 = lwN;
        if (!(L1 > L0)) L0 = L1 - 2.0;
        nb = (ctrl_int)FG_MINPTS;
        Nref = FG_DENS;
        lo = L0;
        hi = L1;
    } else if (disc) {
        /* wmin/50 ... wN/2 with N = max(15, min(40, ceil(40/decades to
         * wN))) points per decade; focus from the decade below wmin/50 to
         * the one above sqrt(10) wmax, or to wN if that is within a decade
         * of it */
        L0 = log10(wmin / FG_EXT);
        L1 = lwN - log10(2.0);
        if (!(L1 > L0)) L0 = L1 - 1.0 / FG_DENS;
        Nref = ceil(FG_MINPTS / (lwN - L0) - 1e-9);
        if (Nref > FG_MINPTS) Nref = FG_MINPTS;
        if (Nref < FG_DENS) Nref = FG_DENS;
        nb = (ctrl_int)ceil(Nref * (L1 - L0) - 1e-9);
        if (nb < 2) nb = 2;
        if (focus) {
            lo = focus[0];
        } else {
            /* the low ends of the mode bands (see below) */
            lo = HUGE_VAL;
            for (i = 0; i < nm; ++i) {
                double T = tan(FG_PHTOL), u, l;
                if (md[i].cplx) {
                    double z = fabs(md[i].zeta);
                    u = (sqrt(z * z + T * T) - z) / T;
                } else {
                    u = T;
                }
                l = log10(md[i].wn * u);
                if (l < lo) lo = l;
            }
        }
        lo = floor(lo + FG_LTOL);
        if (lo > floor(lwN - 2.0 + FG_LTOL)) lo = floor(lwN - 2.0 + FG_LTOL);
        hi = ceil(log10(wmax) + FG_DHI - FG_LTOL);
        if (hi > lwN - 1.0) hi = lwN;
    } else {
        L0 = log10(wmin / FG_EXT);
        L1 = log10(FG_EXT * wmax);
        if (!(L1 > L0)) L1 = L0 + 1.0 / FG_DENS;
        nb = (ctrl_int)ceil(FG_DENS * (L1 - L0));
        if (nb < 2) nb = 2;
        Nref = FG_DENS;
        lo = HUGE_VAL;
        hi = -HUGE_VAL;
        if (focus) {
            lo = focus[0];
            hi = focus[1];
        }
        for (i = 0; i < nm && !focus; ++i) {
            /* where the phase of the mode's factor is FG_PHTOL from its
             * low- and high-frequency asymptotes: wn u ... wn / u */
            double T = tan(FG_PHTOL), u, l, h;
            if (log10(md[i].wn) > cut + FG_LTOL) continue;
            if (md[i].cplx) {
                double z = fabs(md[i].zeta);
                u = (sqrt(z * z + T * T) - z) / T;
            } else {
                u = T;
            }
            l = log10(md[i].wn * u);
            h = log10(md[i].wn / u);
            if (l < lo) lo = l;
            if (h > hi) hi = h;
        }
        /* the focus is the hull rounded out to powers of 10 */
        lo = floor(lo + FG_LTOL);
        hi = ceil(hi - FG_LTOL);
    }
    /* ---- room: base, Nyquist points, decades, refinement */
    for (i = 0; i < nm; ++i)
        if (md[i].wr > 0.0) nref += 2 * ref_offsets(off, md[i].zeta, Nref, range != NULL) + 1;
    cap = nb + 8 + (ctrl_int)(hi - lo + 4.0) + nref + (nxw > 0 ? nxw : 0) + 2 * nm;
    pts = ctrl_arena_doubles(ar, cap);
    isdec = (int *)ctrl_arena_alloc(ar, (size_t)cap * sizeof(int));
    base = ctrl_arena_doubles(ar, nb);
    if (!pts || !isdec || !base) FAIL(CTRL_E_NOMEM);
    linsp(base, L0, L1, nb);
    for (k = 0; k < nb; ++k)
        if (base[k] >= lo - FG_LTOL && base[k] <= hi + FG_LTOL) {
            /* the ends of a range grid stay next to a resonance */
            isdec[np] = range && (k == 0 || k == nb - 1) ? 3 : 0;
            pts[np++] = base[k];
        }
    if (disc && !range && nm > 0 && L1 >= lwN - log10(2.0) - FG_LTOL)
        for (k = 4; k >= 0; --k) {
            double x = lwN - (double)k * log10(2.0) / 5.0;
            if (x >= lo - FG_LTOL && x <= hi + FG_LTOL) {
                isdec[np] = k == 0 ? 3 : 0;     /* wN itself stays */
                pts[np++] = x;
            }
        }
    /* ---- continuous: a gap of more than FG_GAPWIN decades between
     * consecutive modes (lw is sorted) gets a sparse window centred
     * FG_GAPC above its lower mode: the base points within FG_RES_HALF of
     * the centre go, the centre +- FG_GAPPT come */
    if (!disc && !range)
        for (i = 0; i + 1 < nm; ++i) {
            double c, x;
            ctrl_int j, n2 = 0, sd;
            if (!(lw[i + 1] - lw[i] > FG_GAPWIN + FG_LTOL)) continue;
            c = lw[i] + FG_GAPC;
            for (j = 0; j < np; ++j)
                if (isdec[j] != 0 || !(fabs(pts[j] - c) <= FG_RES_HALF + FG_LTOL)) {
                    isdec[n2] = isdec[j];
                    pts[n2++] = pts[j];
                }
            np = n2;
            for (sd = -1; sd <= 1; sd += 2) {
                x = c + (double)sd * FG_GAPPT;
                if (x >= lo - FG_LTOL && x <= hi + FG_LTOL && np < cap) {
                    isdec[np] = 2;
                    pts[np++] = x;
                }
            }
        }
    /* ---- resonances: drop the base points they cover, add their points */
    for (i = 0; i < nm; ++i) {
        double z = md[i].zeta, p, S;
        ctrl_int m, j, n2 = 0, sd;
        if (!res_centre(&p, &md[i], disc, lwN)) continue;
        m = ref_offsets(off, z, Nref, range != NULL);
        S = m > 0 ? off[m - 1] : 0.0;
        /* the base points it covers go */
        for (j = 0; j < np; ++j)
            if (isdec[j] != 0 || !(fabs(pts[j] - p) <= S + FG_LTOL) || S == 0.0) {
                isdec[n2] = isdec[j];
                pts[n2++] = pts[j];
            }
        np = n2;
        for (j = -1; j < m; ++j)
            for (sd = -1; sd <= 1; sd += 2) {
                /* j = -1: the centre (its own step is the first offset);
                 * an undamped mode's centre moves sqrt(eps) decades down,
                 * off the pole */
                double x = j < 0 ? p : p + (double)sd * off[j];
                double own = j > 0 ? off[j] - off[j - 1] : (m > 0 ? off[0] : 0.0);
                ctrl_int l, t, mt;
                int keep = 1;
                if (j < 0 && sd > 0) continue;
                if (j < 0 && fabs(z) < FG_SQRTEPS) x -= FG_SQRTEPS;
                if (disc && sd > 0 && x > lwN + FG_LTOL) continue;
                /* where another resonance places its points more densely
                 * (its step at |x - pl| below FG_DENSER times this point's
                 * own step), this point goes */
                for (l = 0; l < nm && keep; ++l) {
                    double pl, e, prev = 0.0;
                    if (l == i || !res_centre(&pl, &md[l], disc, lwN)) continue;
                    mt = ref_offsets(off2, md[l].zeta, Nref, range != NULL);
                    e = fabs(x - pl);
                    for (t = 0; t < mt; ++t) {
                        if (e < off2[t]) {
                            if (off2[t] - prev < FG_DENSER * own) keep = 0;
                            break;
                        }
                        prev = off2[t];
                    }
                }
                /* range grids: only the points inside the range */
                if (range && (x < lo - FG_LTOL || x > hi + FG_LTOL)) keep = 0;
                if (keep) {
                    isdec[np] = 2;
                    pts[np++] = x;
                }
            }
    }
    /* ---- extra frequencies of the caller (freqresp: phase extrema) */
    if (!range)
        for (k = 0; k < nxw; ++k) {
            double x;
            if (!(xw[k] > 0.0) || !(xw[k] < HUGE_VAL)) continue;
            x = log10(xw[k]);
            if (x >= lo - FG_LTOL && x <= hi + FG_LTOL) {
                isdec[np] = 2;
                pts[np++] = x;
            }
        }
    for (k = 0; k < np; ++k) isdec[k] = 0;
    /* ---- decades of the focus */
    if (!range) {
        double d0 = floor(lo + FG_LTOL), d1 = ceil(hi - FG_LTOL), d;
        for (d = d0; d <= d1 + 0.5 && np < cap; d += 1.0) {
            if (disc && d > lwN + FG_LTOL) break;
            isdec[np] = 1;
            pts[np++] = d;
        }
    }
    /* ---- sort, merge equal frequencies (a power of 10 wins), w = 10.^x */
    {
        double *tmp = ctrl_arena_doubles(ar, 2 * np);
        ctrl_int n2 = 0;
        if (!tmp) FAIL(CTRL_E_NOMEM);
        for (k = 0; k < np; ++k) {
            tmp[2 * k] = pts[k];
            tmp[2 * k + 1] = (double)isdec[k];
        }
        qsort(tmp, (size_t)np, 2 * sizeof(double), dcmp);
        res = pts;
        for (k = 0; k < np; ++k) {
            double x = tmp[2 * k];
            int dec = tmp[2 * k + 1] != 0.0;
            if (n2 > 0 && x - res[n2 - 1] <= FG_MERGE) {
                if (dec) res[n2 - 1] = x;
                continue;
            }
            res[n2++] = x;
        }
        for (k = 0; k < n2; ++k) res[k] = pow(10.0, res[k]);
        if (disc)
            for (k = 0; k < n2; ++k)
                if (res[k] > wN) res[k] = wN;
        np = n2;
    }
    /* ---- result at the start of the released work space */
    ctrl_arena_release(ar, mark);
    {
        double *w = ctrl_arena_doubles(ar, np);
        if (!w) FAIL(CTRL_E_NOMEM);
        memmove(w, res, (size_t)np * sizeof(double));
        *wout = w;
        *nw = np;
    }
    return CTRL_OK;
}

/* a root on the imaginary axis (MATLAB finds the phase extrema
 * numerically: a root just off the axis gives two extrema close to its
 * frequency, one on the axis a single one at it) */
static int undamped(const ctrl_cplx *q)
{
    return q->re == 0.0;
}

/* d/dw of the phase of prod(jw - z) / prod(jw - p): each root a + jb adds
 * -a / (a^2 + (w - b)^2) (zeros) or subtracts it (poles); roots on the
 * imaginary axis add nothing away from their frequency */
static double dphase(double w, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p, ctrl_int np)
{
    double f = 0.0, d;
    ctrl_int i;
    for (i = 0; i < nz; ++i) {
        if (undamped(&z[i])) continue;
        d = w - z[i].im;
        f -= z[i].re / (z[i].re * z[i].re + d * d);
    }
    for (i = 0; i < np; ++i) {
        if (undamped(&p[i])) continue;
        d = w - p[i].im;
        f += p[i].re / (p[i].re * p[i].re + d * d);
    }
    return f;
}

/* frequencies w > 0 where the phase of one continuous I/O pair is
 * stationary (sign changes of dphase), and the frequencies of its roots on
 * the imaginary axis where the rest of the phase is not flat (the phase
 * steps there), appended to out[*no] (room cap) */
static int phase_extrema(double *out, ctrl_int *no, ctrl_int cap, const ctrl_cplx *z, ctrl_int nz,
                         const ctrl_cplx *p, ctrl_int np, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double rmin = HUGE_VAL, rmax = 0.0, l0, l1, *ws, *fs;
    static const double tt[] = { -6.0, -4.0, -3.0, -2.0, -1.5, -1.0, -0.6, -0.3, 0.0,
                                 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0 };
    const ctrl_int ntt = (ctrl_int)(sizeof(tt) / sizeof(tt[0]));
    ctrl_int i, k, ng, n = 0, nr = nz + np;
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        double m = hypot(q->re, q->im);
        if (undamped(q) || !(m < HUGE_VAL)) continue;
        if (m < rmin) rmin = m;
        if (m > rmax) rmax = m;
    }
    if (!(rmax > 0.0)) return CTRL_OK;
    l0 = log10(rmin) - 3.0;
    l1 = log10(rmax) + 3.0;
    ng = (ctrl_int)ceil(100.0 * (l1 - l0)) + 1;
    ws = ctrl_arena_doubles(ar, ng + nr * ntt + 1);
    if (!ws) FAIL(CTRL_E_NOMEM);
    /* a log grid, refined around the lightly damped roots */
    for (k = 0; k < ng; ++k) ws[n++] = pow(10.0, l0 + (l1 - l0) * (double)k / (double)(ng - 1));
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        if (undamped(q) || !(q->im > 0.0) || !(q->im < HUGE_VAL)) continue;
        for (k = 0; k < ntt; ++k) {
            double w = q->im + fabs(q->re) * tt[k];
            if (w > 0.0) ws[n++] = w;
        }
    }
    qsort(ws, (size_t)n, sizeof(double), dcmp);
    fs = ctrl_arena_doubles(ar, n);
    if (!fs) FAIL(CTRL_E_NOMEM);
    for (k = 0; k < n; ++k) fs[k] = dphase(ws[k], z, nz, p, np);
    for (k = 0; k + 1 < n; ++k) {
        double a = ws[k], b = ws[k + 1], fa = fs[k], fb = fs[k + 1];
        int it;
        if (!(fa != 0.0 && fb != 0.0 && (fa < 0.0) != (fb < 0.0))) {
            if (fa == 0.0 && k > 0 && fs[k - 1] != 0.0 && fb != 0.0 &&
                (fs[k - 1] < 0.0) != (fb < 0.0) && *no < cap)
                out[(*no)++] = a;                 /* exact zero on the grid */
            continue;
        }
        for (it = 0; it < 200; ++it) {
            double m = 0.5 * (a + b), fm;
            if (!(m > a && m < b)) break;
            fm = dphase(m, z, nz, p, np);
            if (fm == 0.0) { a = b = m; break; }
            if ((fm < 0.0) == (fa < 0.0)) { a = m; fa = fm; } else { b = m; }
        }
        if (*no < cap) out[(*no)++] = 0.5 * (a + b);
    }
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        if (!undamped(q) || !(q->im > 0.0) || !(q->im < HUGE_VAL)) continue;
        if (dphase(q->im, z, nz, p, np) != 0.0 && *no < cap) out[(*no)++] = q->im;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* |G(jw)/Ga(jw) - 1| for G = prod(s - z)/prod(s - p) over the roots with
 * use[i] != 0 (z first, then p) and Ga its low- (hf = 0) or high-frequency
 * (hf = 1) asymptote: the factors are 1 - jw/r (hf = 0) or 1 - r/(jw) */
static double asym_dev(double w, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p, ctrl_int np,
                       const unsigned char *use, int hf)
{
    double lr = 0.0, li = 0.0, re, im, e;
    ctrl_int i;
    for (i = 0; i < nz + np; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        double a, b, m2, fr, fi, sg = i < nz ? 1.0 : -1.0;
        if (!use[i]) continue;
        m2 = q->re * q->re + q->im * q->im;
        if (!hf) {
            /* 1 - jw/r = 1 - jw conj(r)/|r|^2 */
            a = q->re;
            b = q->im;
            fr = 1.0 - w * b / m2;
            fi = -w * a / m2;
        } else {
            /* 1 - r/(jw) = 1 + j r/w */
            fr = 1.0 - q->im / w;
            fi = q->re / w;
        }
        lr += sg * 0.5 * log(fr * fr + fi * fi);
        li += sg * atan2(fi, fr);
    }
    if (lr != lr || li != li) return HUGE_VAL;
    if (lr > 700.0) return HUGE_VAL;
    /* exp(lr + j li) - 1 without cancellation */
    e = sin(0.5 * li);
    re = expm1(lr) * cos(li) - 2.0 * e * e;
    im = exp(lr) * sin(li);
    return hypot(re, im);
}

int ctrl_freqfocus(double *f, int *found, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p,
                   ctrl_int np, double scale, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    unsigned char *use;
    double rmin = HUGE_VAL, rmax = 0.0, l0, l1, x, a, b;
    ctrl_int i, k, ng, nr = nz + np;
    int hf;
    *found = 0;
    use = (unsigned char *)ctrl_arena_alloc(ar, (size_t)(nr + 1));
    if (!use) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        double m = hypot(q->re, q->im);
        if (m > scale) scale = m;
    }
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        double m = hypot(q->re, q->im);
        /* roots at 0 or infinity belong to the asymptotes */
        use[i] = (unsigned char)(m < HUGE_VAL && m > 1e3 * DBL_EPSILON * (scale > 1.0 ? scale : 1.0));
        if (!use[i]) continue;
        if (m < rmin) rmin = m;
        if (m > rmax) rmax = m;
    }
    if (!(rmax > 0.0)) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    *found = 1;
    f[0] = log10(rmin) - FG_ROOTW;
    f[1] = log10(rmax) + FG_ROOTW;
    /* scan (100 points per decade) for the outermost frequencies where the
     * response leaves its asymptotes, then bisect */
    l0 = log10(rmin) - 8.0;
    l1 = log10(rmax) + 8.0;
    ng = (ctrl_int)ceil(100.0 * (l1 - l0));
    for (hf = 0; hf <= 1; ++hf) {
        for (k = 1; k <= ng; ++k) {
            x = hf ? l1 - (l1 - l0) * (double)k / (double)ng : l0 + (l1 - l0) * (double)k / (double)ng;
            if (asym_dev(pow(10.0, x), z, nz, p, np, use, hf) > FG_DEVTOL) break;
        }
        if (k > ng) continue;                       /* never leaves them */
        /* a: last frequency inside the asymptote, b: first outside */
        a = hf ? l1 - (l1 - l0) * (double)(k - 1) / (double)ng : l0 + (l1 - l0) * (double)(k - 1) / (double)ng;
        b = x;
        for (i = 0; i < 200 && fabs(b - a) > 1e-13; ++i) {
            double m = 0.5 * (a + b);
            if (asym_dev(pow(10.0, m), z, nz, p, np, use, hf) > FG_DEVTOL) b = m;
            else a = m;
        }
        if (!hf && b < f[0]) f[0] = b;
        if (hf && b > f[1]) f[1] = b;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* discrete: |G(e^jt)/G(1) - 1| over the roots in use (roots at z = 1 are
 * the low-frequency asymptote) */
static double asym_dev_d(double t, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p, ctrl_int np,
                         const unsigned char *use)
{
    double lr = 0.0, li = 0.0, c = cos(t), sn = sin(t), re, im, e;
    ctrl_int i;
    for (i = 0; i < nz + np; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        double nr, ni, dr, di, d2, fr, fi, sg = i < nz ? 1.0 : -1.0;
        if (!use[i]) continue;
        /* (e^jt - r) / (1 - r) */
        nr = c - q->re;
        ni = sn - q->im;
        dr = 1.0 - q->re;
        di = -q->im;
        d2 = dr * dr + di * di;
        fr = (nr * dr + ni * di) / d2;
        fi = (ni * dr - nr * di) / d2;
        lr += sg * 0.5 * log(fr * fr + fi * fi);
        li += sg * atan2(fi, fr);
    }
    if (lr != lr || li != li) return HUGE_VAL;
    if (lr > 700.0) return HUGE_VAL;
    e = sin(0.5 * li);
    re = expm1(lr) * cos(li) - 2.0 * e * e;
    im = exp(lr) * sin(li);
    return hypot(re, im);
}

int ctrl_freqfocus_d(double *lo, int *found, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p,
                     ctrl_int np, double Ts, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    unsigned char *use;
    double l0 = -12.0, l1 = log10(3.14159265358979323846), x = 0.0, a, b;
    ctrl_int i, k, ng, nr = nz + np, nu = 0;
    *found = 0;
    if (!(Ts > 0.0)) return CTRL_E_ARG;
    use = (unsigned char *)ctrl_arena_alloc(ar, (size_t)(nr + 1));
    if (!use) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < nr; ++i) {
        const ctrl_cplx *q = i < nz ? &z[i] : &p[i - nz];
        use[i] = (unsigned char)(fabs(q->re) < HUGE_VAL && fabs(q->im) < HUGE_VAL &&
                                 hypot(q->re - 1.0, q->im) > 1e3 * DBL_EPSILON);
        nu += use[i];
    }
    if (nu == 0) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    ng = (ctrl_int)ceil(100.0 * (l1 - l0));
    for (k = 0; k <= ng; ++k) {
        x = l0 + (l1 - l0) * (double)k / (double)ng;
        if (asym_dev_d(pow(10.0, x), z, nz, p, np, use) > FG_DEVTOL) break;
    }
    if (k <= ng) {
        a = k > 0 ? l0 + (l1 - l0) * (double)(k - 1) / (double)ng : l0 - 1.0;
        b = x;
        for (i = 0; i < 200 && fabs(b - a) > 1e-13; ++i) {
            double m = 0.5 * (a + b);
            if (asym_dev_d(pow(10.0, m), z, nz, p, np, use) > FG_DEVTOL) b = m;
            else a = m;
        }
        *lo = b - log10(Ts);
        *found = 1;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_sys_freqgrid(double **w, ctrl_int *nw, const ctrl_sys *x, const double *range, int kind,
                      ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_cplx *r = NULL;
    ctrl_int nr = 0, nx = 0;
    double Ts, *xw = NULL, focus[2], *fp = NULL;
    int st;
    double *wr;
    *w = NULL;
    *nw = 0;
    if (x->cls == CTRL_CLS_SS && kind != CTRL_FG_FREQRESP) {
        /* sigma of a state-space model: poles and invariant zeros */
        const ctrl_ss *s = &x->ss;
        ctrl_int np = 0, nz = 0;
        r = ctrl_arena_cplx(ar, 2 * s->nx + 1);
        if (!r) FAIL(CTRL_E_NOMEM);
        if (s->nx > 0) {
            st = ctrl_ss_pole(r, &np, s, ar);
            if (st) FAIL(st);
            st = ctrl_ss_tzero(r + np, &nz, NULL, s, ar);
            if (st == CTRL_E_NOTIMPL) nz = 0;
            else if (st) FAIL(st);
        }
        nr = np + nz;
        Ts = s->Ts;
        if (Ts > 0.0) {
            /* discrete: the focus from the I/O pairs, as for tf/zpk */
            ctrl_zpk hz;
            ctrl_int e;
            st = ctrl_ss_to_zpk(&hz, s, ar);
            if (st) FAIL(st);
            focus[0] = HUGE_VAL;
            for (e = 0; e < hz.ny * hz.nu; ++e) {
                double fl;
                int found;
                if (hz.k[e] == 0.0) continue;
                st = ctrl_freqfocus_d(&fl, &found, hz.z + hz.zoff[e], hz.nz[e], hz.p + hz.poff[e],
                                      hz.np[e], Ts, ar);
                if (st) FAIL(st);
                if (found && fl < focus[0]) {
                    focus[0] = fl;
                    fp = focus;
                }
            }
        }
    } else {
        /* zeros and poles of every I/O pair (freqresp; sigma of tf/zpk) */
        ctrl_zpk hz;
        const ctrl_zpk *h;
        ctrl_int e, ne, j;
        ctrl_cplx *fz = NULL;
        double cutw = HUGE_VAL;
        if (x->cls == CTRL_CLS_TF) {
            st = ctrl_tf_to_zpk(&hz, &x->tf, ar);
            if (st) FAIL(st);
            h = &hz;
        } else if (x->cls == CTRL_CLS_SS) {
            st = ctrl_ss_to_zpk(&hz, &x->ss, ar);
            if (st) FAIL(st);
            h = &hz;
        } else {
            h = &x->zpk;
        }
        ne = h->ny * h->nu;
        for (e = 0; e < ne; ++e) nr += h->nz[e] + h->np[e];
        r = ctrl_arena_cplx(ar, nr + 1);
        if (!r) FAIL(CTRL_E_NOMEM);
        Ts = h->Ts;
        if (kind == CTRL_FG_FREQRESP && Ts == 0.0 && ne == 1) {
            xw = ctrl_arena_doubles(ar, 3 * nr + ne + 1);
            if (!xw) FAIL(CTRL_E_NOMEM);
        }
        nr = 0;
        focus[0] = HUGE_VAL;
        focus[1] = -HUGE_VAL;
        if (x->cls != CTRL_CLS_SS && Ts == 0.0) {
            /* the roots beyond a gap of FG_GAPCUT decades leave the focus */
            double sc = 0.0, *lw;
            ctrl_int n = 0, ntot = 0;
            for (e = 0; e < ne; ++e) ntot += h->nz[e] + h->np[e];
            lw = ctrl_arena_doubles(ar, ntot + 1);
            fz = ctrl_arena_cplx(ar, ntot + 1);
            if (!lw || !fz) FAIL(CTRL_E_NOMEM);
            for (e = 0; e < ne; ++e) {
                if (h->k[e] == 0.0) continue;
                for (j = 0; j < h->nz[e] + h->np[e]; ++j) {
                    const ctrl_cplx *q = j < h->nz[e] ? &h->z[h->zoff[e] + j]
                                                      : &h->p[h->poff[e] + j - h->nz[e]];
                    double m = hypot(q->re, q->im);
                    if (m < HUGE_VAL && m > sc) sc = m;
                }
            }
            for (e = 0; e < ne; ++e) {
                if (h->k[e] == 0.0) continue;
                for (j = 0; j < h->nz[e] + h->np[e]; ++j) {
                    const ctrl_cplx *q = j < h->nz[e] ? &h->z[h->zoff[e] + j]
                                                      : &h->p[h->poff[e] + j - h->nz[e]];
                    double m = hypot(q->re, q->im);
                    if (m < HUGE_VAL && m > 1e3 * DBL_EPSILON * (sc > 1.0 ? sc : 1.0))
                        lw[n++] = log10(m);
                }
            }
            cutw = n > 1 ? gap_cut(lw, n) : HUGE_VAL;
        }
        for (e = 0; e < ne; ++e) {
            if (h->k[e] == 0.0) continue;         /* a zero entry has no dynamics */
            for (j = 0; j < h->nz[e]; ++j) r[nr++] = h->z[h->zoff[e] + j];
            for (j = 0; j < h->np[e]; ++j) r[nr++] = h->p[h->poff[e] + j];
            if (x->cls != CTRL_CLS_SS && Ts == 0.0) {
                /* tf/zpk: where each pair leaves its asymptotes */
                double fe[2];
                int found;
                ctrl_int fnz = 0, fnp = 0;
                /* the pair's roots up to the cut (zeros first, then poles) */
                for (j = 0; j < h->nz[e]; ++j) {
                    const ctrl_cplx *q = &h->z[h->zoff[e] + j];
                    double m = hypot(q->re, q->im);
                    if (!(m > 0.0 && m < HUGE_VAL) || log10(m) <= cutw + FG_LTOL) fz[fnz++] = *q;
                }
                for (j = 0; j < h->np[e]; ++j) {
                    const ctrl_cplx *q = &h->p[h->poff[e] + j];
                    double m = hypot(q->re, q->im);
                    if (!(m > 0.0 && m < HUGE_VAL) || log10(m) <= cutw + FG_LTOL) fz[fnz + fnp++] = *q;
                }
                st = ctrl_freqfocus(fe, &found, fz, fnz, fz + fnz, fnp, 0.0, ar);
                if (st) FAIL(st);
                if (found) {
                    if (fe[0] < focus[0]) focus[0] = fe[0];
                    if (fe[1] > focus[1]) focus[1] = fe[1];
                    fp = focus;
                }
            } else if (Ts > 0.0) {
                /* discrete: where each pair leaves G(1) */
                double fl;
                int found;
                st = ctrl_freqfocus_d(&fl, &found, h->z + h->zoff[e], h->nz[e], h->p + h->poff[e],
                                      h->np[e], Ts, ar);
                if (st) FAIL(st);
                if (found && fl < focus[0]) {
                    focus[0] = fl;
                    fp = focus;
                }
            }
            if (xw) {
                st = phase_extrema(xw, &nx, 3 * (h->nz[e] + h->np[e]) + nx + 1, h->z + h->zoff[e],
                                   h->nz[e], h->p + h->poff[e], h->np[e], ar);
                if (st) FAIL(st);
            }
        }
    }
    st = ctrl_freqgrid(&wr, nw, r, nr, Ts, range, fp, xw, nx, ar);
    if (st) FAIL(st);
    /* move the grid down to the caller's mark */
    ctrl_arena_release(ar, mark);
    *w = ctrl_arena_doubles(ar, *nw);
    if (!*w) FAIL(CTRL_E_NOMEM);
    memmove(*w, wr, (size_t)*nw * sizeof(double));
    return CTRL_OK;
}

/*
 * Frequency grid of mussv(sys) (measured: round-12 robust/mussv/ss; the
 * range rule is provisional, one continuous and one discrete case):
 *   continuous  [0, 1e-7, logspace(lo, hi, 40), 1e7]
 *   discrete    [1e-8, logspace(lo, hi, 40) below pi/Ts, pi/Ts]
 * lo, hi: powers of 10 around the dynamics. Continuous: the hull of the
 * pole bands (ctrl_freqgrid with the poles), rounded out to decades.
 * Discrete: lo from the sigma grid, hi = ceil(log10(pi/Ts)).
 */
int ctrl_sys_mugrid(double **w, ctrl_int *nw, const ctrl_sys *x, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double Ts = ctrl_sys_ts(x), lo, hi, *g, *lg, *out;
    ctrl_int ng = 0, k, n = 0;
    int st;
    *w = NULL;
    *nw = 0;
    if (Ts == 0.0) {
        ctrl_sys s;
        ctrl_cplx *p;
        ctrl_int np = 0;
        st = ctrl_sys_convert(&s, x, CTRL_CLS_SS, ar);
        if (st) FAIL(st);
        p = ctrl_arena_cplx(ar, s.ss.nx + 1);
        if (!p) FAIL(CTRL_E_NOMEM);
        if (s.ss.nx > 0) {
            st = ctrl_ss_pole(p, &np, &s.ss, ar);
            if (st) FAIL(st);
        }
        st = ctrl_freqgrid(&g, &ng, p, np, 0.0, NULL, NULL, NULL, 0, ar);
        if (st) FAIL(st);
        lo = floor(log10(g[0]) + 1e-9);
        hi = ceil(log10(g[ng - 1]) - 1e-9);
    } else {
        double wN = 3.14159265358979323846 / (Ts > 0.0 ? Ts : 1.0);
        st = ctrl_sys_freqgrid(&g, &ng, x, NULL, CTRL_FG_SIGMA, ar);
        if (st) FAIL(st);
        lo = floor(log10(g[0]) + 1e-9);
        hi = ceil(log10(wN) - 1e-9);
        if (!(hi > lo)) lo = hi - 1.0;
    }
    if (!(hi > lo)) hi = lo + 1.0;
    lg = ctrl_arena_doubles(ar, 40);
    out = ctrl_arena_doubles(ar, 43);
    if (!lg || !out) FAIL(CTRL_E_NOMEM);
    linsp(lg, lo, hi, 40);
    if (Ts == 0.0) {
        out[n++] = 0.0;
        out[n++] = 1e-7;
        for (k = 0; k < 40; ++k) out[n++] = pow(10.0, lg[k]);
        out[n++] = 1e7;
    } else {
        double wN = 3.14159265358979323846 / (Ts > 0.0 ? Ts : 1.0);
        out[n++] = 1e-8;
        for (k = 0; k < 40; ++k) {
            double v = pow(10.0, lg[k]);
            if (v < wN * (1.0 - 1e-12)) out[n++] = v;
        }
        out[n++] = wN;
    }
    ctrl_arena_release(ar, mark);
    *w = ctrl_arena_doubles(ar, n);
    if (!*w) return CTRL_E_NOMEM;
    memmove(*w, out, (size_t)n * sizeof(double));
    *nw = n;
    return CTRL_OK;
}
