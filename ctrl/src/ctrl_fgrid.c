/* ctrl_fgrid.c - MATLAB's automatic frequency grid: freqresp(sys), sigma(sys)
 * and sigma(sys, {wmin, wmax}) (measured: round-5 freq/freqresp_auto and
 * freq/sigma_auto, round-6 probe/freqgrid, round-7 probe2/freqgrid).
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
 *   focus    each mode covers the band where the phase of its factor is
 *            more than 3 degrees (T = tan 3 deg) from both asymptotes:
 *            real wn T ... wn / T, complex pair wn u ... wn / u with
 *            u = (sqrt(zeta^2 + T^2) - |zeta|) / T; the hull of these
 *            bands is rounded out to powers of 10, base points outside
 *            it are dropped and every power of 10 inside it is added
 *   resonance (complex mode with |zeta| < 0.5): the peak frequency wr =
 *            wn sqrt(1 - 2 zeta^2) (discrete: the peak of 1/|(z - r)(z -
 *            r')| on the unit circle, acos((1 + |r|^2)/(2|r|) cos(angle
 *            r))/Ts) and wr*10^(+-d_k), d_k = sum of increments a q^(i-1),
 *            a = 0.7 sqrt(|zeta|)/N, q = 1 + (1 - 0.7 sqrt(|zeta|))/
 *            (0.30103 N) (N = 15 points per decade; |zeta| at least 0.005),
 *            as long as d_k <= 1/3; base points within d_max of wr are
 *            dropped
 *   freqresp of a continuous SISO model: the frequencies where the phase
 *            is stationary are added
 *   no modes [0.1, 10] with 40 points, and 1
 * Range {wmin, wmax}: 10.^linspace(log10 wmin, log10 wmax, max(40, 15 *
 * decades)) and the resonance points with N = points per decade; no
 * decades.
 * Discrete (provisional, most measured cases differ): the base grid ends
 * at wN/2, followed by wN 2^(-k/5), k = 4..0; the focus and the decades
 * end at wN; refinement points above wN are dropped.
 *
 * Not yet measured (round-7 probe): two resonances close together (MATLAB
 * drops some refinement points of one of them; C keeps both sets), the
 * focus of an improper model (MATLAB's is narrower) and of a model with a
 * fast mode of small weight (two_far: MATLAB stops at 10^-0.5), the point
 * count of range grids, and discrete grids (density of short grids,
 * Nyquist refinement, static or integrating models). */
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
#define FG_RES_HALF (1.0 / 3.0)  /* half width of the refinement (decades) */
#define FG_MINPTS   40.0   /* range grids, and the grid of a static model */
#define FG_LTOL     1e-12  /* equal frequencies (log10) */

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
static ctrl_int ref_offsets(double *d, double zeta, double N)
{
    double a, q, s = 0.0, inc;
    ctrl_int m = 0;
    zeta = fabs(zeta);
    if (zeta < FG_ZETA_MIN) zeta = FG_ZETA_MIN;
    a = 0.7 * sqrt(zeta) / N;
    q = 1.0 + (1.0 - 0.7 * sqrt(zeta)) / (0.30103 * N);
    inc = a;
    if (!(a > 0.0) || !(q > 1.0)) return 0;
    while (m < FG_MAXREF && s + inc <= FG_RES_HALF) {
        s += inc;
        d[m++] = s;
        inc *= q;
    }
    return m;
}

int ctrl_freqgrid(double **wout, ctrl_int *nw, const ctrl_cplx *r, ctrl_int nr, double Ts,
                  const double *range, const double *xw, ctrl_int nxw, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    int disc = Ts != 0.0;
    double ts = Ts > 0.0 ? Ts : 1.0, wN = disc ? 3.14159265358979323846 / ts : HUGE_VAL;
    double lwN = disc ? log10(wN) : HUGE_VAL;
    double wmin = HUGE_VAL, wmax = 0.0, scale = 0.0, lo, hi, L0, L1, Nref;
    fg_mode *md;
    ctrl_int nm = 0, i, k, nb, cap, np = 0, nref = 0;
    double *pts, *base, *off, *res;
    int *isdec;
    *wout = NULL;
    *nw = 0;
    md = (fg_mode *)ctrl_arena_alloc(ar, (size_t)(nr + 1) * sizeof(fg_mode));
    off = ctrl_arena_doubles(ar, FG_MAXREF);
    if (!md || !off) FAIL(CTRL_E_NOMEM);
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
        if (md[nm].cplx && fabs(md[nm].zeta) < FG_ZETA_RES) {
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
        if (disc && wn > wN) wn = wN;
        md[nm].wn = wn;
        if (wn < wmin) wmin = wn;
        if (wn > wmax) wmax = wn;
        ++nm;
    }
    /* ---- base grid and its limits */
    if (range) {
        if (!(range[0] > 0.0) || !(range[1] > range[0])) FAIL(CTRL_E_ARG);
        L0 = log10(range[0]);
        L1 = log10(disc && range[1] > wN ? wN : range[1]);
        if (!(L1 > L0)) FAIL(CTRL_E_ARG);
        nb = (ctrl_int)ceil(FG_DENS * (L1 - L0) - 1e-9);
        if (nb < (ctrl_int)FG_MINPTS) nb = (ctrl_int)FG_MINPTS;
        Nref = (double)nb / (L1 - L0);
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
    } else {
        L0 = log10(wmin / FG_EXT);
        L1 = log10(FG_EXT * wmax);
        if (disc && L1 > lwN - log10(2.0)) L1 = lwN - log10(2.0);
        if (!(L1 > L0)) L1 = L0 + 1.0 / FG_DENS;
        nb = (ctrl_int)ceil(FG_DENS * (L1 - L0));
        if (nb < 2) nb = 2;
        Nref = FG_DENS;
        lo = HUGE_VAL;
        hi = -HUGE_VAL;
        for (i = 0; i < nm; ++i) {
            /* where the phase of the mode's factor is FG_PHTOL from its
             * low- and high-frequency asymptotes: wn u ... wn / u */
            double T = tan(FG_PHTOL), u, l, h;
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
        if (disc && hi > lwN) hi = lwN;
    }
    /* ---- room: base, Nyquist points, decades, refinement */
    for (i = 0; i < nm; ++i)
        if (md[i].wr > 0.0) nref += 2 * ref_offsets(off, md[i].zeta, Nref) + 1;
    cap = nb + 8 + (ctrl_int)(hi - lo + 4.0) + nref + (nxw > 0 ? nxw : 0);
    pts = ctrl_arena_doubles(ar, cap);
    isdec = (int *)ctrl_arena_alloc(ar, (size_t)cap * sizeof(int));
    base = ctrl_arena_doubles(ar, nb);
    if (!pts || !isdec || !base) FAIL(CTRL_E_NOMEM);
    linsp(base, L0, L1, nb);
    for (k = 0; k < nb; ++k)
        if (base[k] >= lo - FG_LTOL && base[k] <= hi + FG_LTOL) {
            isdec[np] = 0;
            pts[np++] = base[k];
        }
    if (disc && !range && nm > 0 && L1 >= lwN - log10(2.0) - FG_LTOL)
        for (k = 4; k >= 0; --k) {
            double x = lwN - (double)k * log10(2.0) / 5.0;
            if (x >= lo - FG_LTOL && x <= hi + FG_LTOL) {
                isdec[np] = 0;
                pts[np++] = x;
            }
        }
    /* ---- resonances: drop the base points they cover, add their points */
    for (i = 0; i < nm; ++i) {
        double z = md[i].zeta, p, S;
        ctrl_int m, j, n2 = 0;
        if (!(md[i].wr > 0.0)) continue;
        p = log10(md[i].wr);
        if (range && (p < lo - FG_LTOL || p > hi + FG_LTOL)) continue;
        if (disc && p > lwN) p = lwN;
        m = ref_offsets(off, z, Nref);
        S = m > 0 ? off[m - 1] : 0.0;
        /* the base points it covers go; points of other resonances stay
         * (provisional: MATLAB drops some of them, rule not yet known) */
        for (j = 0; j < np; ++j)
            if (isdec[j] != 0 || !(fabs(pts[j] - p) <= S + FG_LTOL) || S == 0.0) {
                isdec[n2] = isdec[j];
                pts[n2++] = pts[j];
            }
        np = n2;
        isdec[np] = 2;
        pts[np++] = p;
        for (j = 0; j < m; ++j) {
            isdec[np] = 2;
            pts[np++] = p - off[j];
            if (!disc || p + off[j] <= lwN + FG_LTOL) {
                isdec[np] = 2;
                pts[np++] = p + off[j];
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
            if (n2 > 0 && x - res[n2 - 1] <= FG_LTOL) {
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

/* d/dw of the phase of prod(jw - z) / prod(jw - p): each root a + jb adds
 * -a / (a^2 + (w - b)^2) (zeros) or subtracts it (poles); roots on the
 * imaginary axis add nothing away from their frequency */
static double dphase(double w, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p, ctrl_int np)
{
    double f = 0.0, d;
    ctrl_int i;
    for (i = 0; i < nz; ++i) {
        if (z[i].re == 0.0) continue;
        d = w - z[i].im;
        f -= z[i].re / (z[i].re * z[i].re + d * d);
    }
    for (i = 0; i < np; ++i) {
        if (p[i].re == 0.0) continue;
        d = w - p[i].im;
        f += p[i].re / (p[i].re * p[i].re + d * d);
    }
    return f;
}

/* frequencies w > 0 where the phase of one continuous I/O pair is
 * stationary (sign changes of dphase), appended to out[*no] (room cap) */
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
        if (q->re == 0.0 || !(m < HUGE_VAL)) continue;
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
        if (q->re == 0.0 || !(q->im > 0.0) || !(q->im < HUGE_VAL)) continue;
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
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_sys_freqgrid(double **w, ctrl_int *nw, const ctrl_sys *x, const double *range, int kind,
                      ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_cplx *r = NULL;
    ctrl_int nr = 0, nx = 0;
    double Ts, *xw = NULL;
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
    } else {
        /* zeros and poles of every I/O pair (freqresp; sigma of tf/zpk) */
        ctrl_zpk hz;
        const ctrl_zpk *h;
        ctrl_int e, ne, j;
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
            xw = ctrl_arena_doubles(ar, 2 * nr + ne + 1);
            if (!xw) FAIL(CTRL_E_NOMEM);
        }
        nr = 0;
        for (e = 0; e < ne; ++e) {
            if (h->k[e] == 0.0) continue;         /* a zero entry has no dynamics */
            for (j = 0; j < h->nz[e]; ++j) r[nr++] = h->z[h->zoff[e] + j];
            for (j = 0; j < h->np[e]; ++j) r[nr++] = h->p[h->poff[e] + j];
            if (xw) {
                st = phase_extrema(xw, &nx, 2 * (h->nz[e] + h->np[e]) + nx + 1, h->z + h->zoff[e],
                                   h->nz[e], h->p + h->poff[e], h->np[e], ar);
                if (st) FAIL(st);
            }
        }
    }
    st = ctrl_freqgrid(&wr, nw, r, nr, Ts, range, xw, nx, ar);
    if (st) FAIL(st);
    /* move the grid down to the caller's mark */
    ctrl_arena_release(ar, mark);
    *w = ctrl_arena_doubles(ar, *nw);
    if (!*w) FAIL(CTRL_E_NOMEM);
    memmove(*w, wr, (size_t)*nw * sizeof(double));
    return CTRL_OK;
}
