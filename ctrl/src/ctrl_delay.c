/*
 * ctrl_delay.c - models with time delays (see ctrl_delay.h)
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_delay.h"
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_lapack.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

void ctrl_dsys_wrap(ctrl_dsys *d, const ctrl_sys *s)
{
    memset(d, 0, sizeof *d);
    d->s = *s;
    d->ny = ctrl_sys_ny(s);
    d->nu = ctrl_sys_nu(s);
}

static int any_nz(const double *v, ctrl_int n)
{
    ctrl_int i;
    if (!v) return 0;
    for (i = 0; i < n; ++i)
        if (v[i] != 0.0) return 1;
    return 0;
}

int ctrl_dsys_has_internal(const ctrl_dsys *d)
{
    return d->nint > 0;
}

int ctrl_dsys_has(const ctrl_dsys *d)
{
    return d->nint > 0 || any_nz(d->Ti, d->nu) || any_nz(d->To, d->ny) ||
           any_nz(d->Tio, d->ny * d->nu);
}

double ctrl_dsys_ts(const ctrl_dsys *d)
{
    return ctrl_sys_ts(&d->s);
}

static int bad_delay(double t, int disc)
{
    return !(t >= 0.0) || !isfinite(t) || (disc && t != floor(t));
}

int ctrl_dsys_check(const ctrl_dsys *d)
{
    ctrl_int i;
    int disc = ctrl_dsys_ts(d) != 0.0;
    ctrl_int sny = ctrl_sys_ny(&d->s), snu = ctrl_sys_nu(&d->s);
    if (d->nint < 0 || sny != d->ny + d->nint || snu != d->nu + d->nint) return CTRL_E_DIM;
    if (d->nint > 0 && (d->s.cls != CTRL_CLS_SS || d->Tio)) return CTRL_E_ARG;
    for (i = 0; i < d->nu; ++i)
        if (d->Ti && bad_delay(d->Ti[i], disc)) return CTRL_E_ARG;
    for (i = 0; i < d->ny; ++i)
        if (d->To && bad_delay(d->To[i], disc)) return CTRL_E_ARG;
    for (i = 0; i < d->ny * d->nu; ++i)
        if (d->Tio && bad_delay(d->Tio[i], disc)) return CTRL_E_ARG;
    for (i = 0; i < d->nint; ++i)
        if (bad_delay(d->tau[i], disc)) return CTRL_E_ARG;
    return CTRL_OK;
}

void ctrl_dsys_totaldelay(double *T, const ctrl_dsys *d)
{
    ctrl_int i, j;
    for (j = 0; j < d->nu; ++j)
        for (i = 0; i < d->ny; ++i)
            T[i + d->ny * j] = (d->To ? d->To[i] : 0.0) + (d->Ti ? d->Ti[j] : 0.0) +
                               (d->Tio ? d->Tio[i + d->ny * j] : 0.0);
}

/* ---- evaluation ----------------------------------------------------------- */

/* product; exact zero parts contribute nothing (Inf * (1 + 0i) stays
 * Inf + 0i, not Inf + NaN i: the response at a pole on the axis) */
static double tmul(double x, double y)
{
    return (x == 0.0 || y == 0.0) ? 0.0 : x * y;
}

static ctrl_cplx cmul(ctrl_cplx a, ctrl_cplx b)
{
    ctrl_cplx r;
    r.re = tmul(a.re, b.re) - tmul(a.im, b.im);
    r.im = tmul(a.re, b.im) + tmul(a.im, b.re);
    return r;
}

static ctrl_cplx cdiv(ctrl_cplx a, ctrl_cplx b)
{
    /* Smith's algorithm */
    ctrl_cplx r;
    if (fabs(b.re) >= fabs(b.im)) {
        double t = b.im / b.re, den = b.re + b.im * t;
        r.re = (a.re + a.im * t) / den;
        r.im = (a.im - a.re * t) / den;
    } else {
        double t = b.re / b.im, den = b.re * t + b.im;
        r.re = (a.re * t + a.im) / den;
        r.im = (a.im * t - a.re) / den;
    }
    return r;
}

static ctrl_cplx polyval_c(const double *c, ctrl_int n, ctrl_cplx s)
{
    ctrl_cplx v = {0.0, 0.0};
    ctrl_int k;
    for (k = 0; k < n; ++k) {
        v = cmul(v, s);
        v.re += c[k];
    }
    return v;
}

/* the factor of a delay T at the point s: exp(-s T), discrete z^-T */
static ctrl_cplx dfac(ctrl_cplx s, double T, int disc)
{
    ctrl_cplx r;
    if (T == 0.0) {
        r.re = 1.0; r.im = 0.0;
    } else if (!disc) {
        double m = exp(-s.re * T);
        r.re = m * cos(s.im * T);
        r.im = -m * sin(s.im * T);
    } else {
        /* z^-T = exp(-T log z) */
        double lr = log(hypot(s.re, s.im)), th = atan2(s.im, s.re);
        double m = exp(-T * lr);
        r.re = m * cos(T * th);
        r.im = -m * sin(T * th);
    }
    return r;
}

/* delay-free response of a tf / zpk / ss at s, ny-by-nu (column-major);
 * fk: the prepared kernel of the ss (NULL: prepared here) */
static int eval_sys(ctrl_cplx *H, const ctrl_sys *x, ctrl__frk *fk, ctrl_cplx s,
                    ctrl_arena *ar)
{
    ctrl_int i, j, q;
    if (x->cls == CTRL_CLS_SS)
        return fk ? ctrl__frk_eval(H, fk, s) : ctrl_ss_evalfr(H, &x->ss, s, ar);
    if (x->cls == CTRL_CLS_TF) {
        const ctrl_tf *g = &x->tf;
        for (j = 0; j < g->nu; ++j)
            for (i = 0; i < g->ny; ++i) {
                const double *nm, *dn;
                ctrl_int n = ctrl_tf_entry(g, i, j, &nm, &dn);
                ctrl_cplx a = polyval_c(nm, n, s), b = polyval_c(dn, n, s);
                if (b.re == 0.0 && b.im == 0.0) {
                    H[i + g->ny * j].re = (a.re == 0.0 && a.im == 0.0) ? 0.0 : HUGE_VAL;
                    H[i + g->ny * j].im = 0.0;
                } else {
                    H[i + g->ny * j] = cdiv(a, b);
                }
            }
        return CTRL_OK;
    }
    {
        const ctrl_zpk *h = &x->zpk;
        for (j = 0; j < h->nu; ++j)
            for (i = 0; i < h->ny; ++i) {
                ctrl_int e = i + h->ny * j;
                ctrl_cplx v;
                v.re = h->k[e]; v.im = 0.0;
                for (q = 0; q < h->nz[e]; ++q) {
                    ctrl_cplx f;
                    f.re = s.re - h->z[h->zoff[e] + q].re;
                    f.im = s.im - h->z[h->zoff[e] + q].im;
                    v = cmul(v, f);
                }
                for (q = 0; q < h->np[e]; ++q) {
                    ctrl_cplx f;
                    f.re = s.re - h->p[h->poff[e] + q].re;
                    f.im = s.im - h->p[h->poff[e] + q].im;
                    if (f.re == 0.0 && f.im == 0.0) {
                        v.re = HUGE_VAL; v.im = 0.0;
                        break;
                    }
                    v = cdiv(v, f);
                }
                H[e] = v;
            }
        return CTRL_OK;
    }
}

static int dsys_eval(ctrl_cplx *H, const ctrl_dsys *d, ctrl__frk *fk, ctrl_cplx s,
                     ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int ny = d->ny, nu = d->nu, n = d->nint, i, j, k;
    int disc = ctrl_dsys_ts(d) != 0.0, st;
    if (n == 0) {
        st = eval_sys(H, &d->s, fk, s, ar);
        if (st != CTRL_OK && st != CTRL_E_SINGULAR) FAIL(st);
    } else {
        /* G = H11 + H12 D (I - H22 D)^-1 H21, D = diag(f(tau)) */
        ctrl_int N = ny + n, M = nu + n;
        ctrl_cplx *F = ctrl_arena_cplx(ar, N * M), *W = ctrl_arena_cplx(ar, n * n);
        ctrl_cplx *R = ctrl_arena_cplx(ar, n * nu), *f = ctrl_arena_cplx(ar, n);
        if (!F || !W || !R || !f) FAIL(CTRL_E_NOMEM);
        st = eval_sys(F, &d->s, fk, s, ar);
        if (st != CTRL_OK) FAIL(st);
        for (k = 0; k < n; ++k) f[k] = dfac(s, d->tau[k], disc);
        /* W = I - H22 D */
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                ctrl_cplx h = cmul(F[(ny + i) + N * (nu + j)], f[j]);
                W[i + n * j].re = (i == j ? 1.0 : 0.0) - h.re;
                W[i + n * j].im = -h.im;
            }
        for (j = 0; j < nu; ++j)
            for (i = 0; i < n; ++i) R[i + n * j] = F[(ny + i) + N * j];
        if (ctrl__zsolve_small(n, nu, W, n, R, n) != CTRL_OK) FAIL(CTRL_E_SINGULAR);
        for (j = 0; j < nu; ++j)
            for (i = 0; i < ny; ++i) {
                ctrl_cplx g = F[i + N * j];
                for (k = 0; k < n; ++k) {
                    ctrl_cplx t = cmul(cmul(F[i + N * (nu + k)], f[k]), R[k + n * j]);
                    g.re += t.re;
                    g.im += t.im;
                }
                H[i + ny * j] = g;
            }
    }
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            double T = (d->To ? d->To[i] : 0.0) + (d->Ti ? d->Ti[j] : 0.0) +
                       (d->Tio ? d->Tio[i + ny * j] : 0.0);
            if (T != 0.0) H[i + ny * j] = cmul(H[i + ny * j], dfac(s, T, disc));
        }
    ctrl_arena_release(ar, mark);
    return st == CTRL_E_SINGULAR ? st : CTRL_OK;
}

int ctrl_dsys_evalfr(ctrl_cplx *H, const ctrl_dsys *d, ctrl_cplx s, ctrl_arena *ar)
{
    return dsys_eval(H, d, NULL, s, ar);
}

int ctrl_dsys_freqresp(ctrl_cplx *H, const ctrl_dsys *d, ctrl_int nw, const double *w,
                       ctrl_arena *ar)
{
    ctrl_int k, blk = d->ny * d->nu;
    double Ts = ctrl_dsys_ts(d);
    ctrl__frk fk, *pk = NULL;
    size_t mark = ctrl_arena_mark(ar);
    int st, ret = CTRL_OK;
    if (d->s.cls == CTRL_CLS_SS) {
        st = ctrl__frk_init(&fk, &d->s.ss, ar);
        if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
        pk = &fk;
    }
    for (k = 0; k < nw; ++k) {
        ctrl_cplx s;
        if (Ts == 0.0) {
            s.re = 0.0; s.im = w[k];
        } else {
            double ts = Ts > 0.0 ? Ts : 1.0;
            s.re = cos(w[k] * ts); s.im = sin(w[k] * ts);
        }
        st = dsys_eval(H + k * blk, d, pk, s, ar);
        if (st == CTRL_E_SINGULAR) ret = st;
        else if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    }
    ctrl_arena_release(ar, mark);
    return ret;
}

/* ---- loop transfer of square models: crossings and winding ---------------- */

/* L at w for channel k (dloop in ctrl_eval.m); Hw: ny*nu, W: (ny-1)^2,
 * r: ny-1 work */
static int dloop_at(ctrl_cplx *L, const ctrl_dsys *d, ctrl__frk *fk, ctrl_int k, double w,
                    ctrl_cplx *Hw, ctrl_cplx *W, ctrl_cplx *r, ctrl_arena *ar)
{
    ctrl_int n = d->ny, i, j, ii, jj;
    double Ts = ctrl_dsys_ts(d);
    ctrl_cplx s;
    int st;
    if (Ts == 0.0) {
        s.re = 0.0; s.im = w;
    } else {
        double ts = Ts > 0.0 ? Ts : 1.0;
        s.re = cos(w * ts); s.im = sin(w * ts);
    }
    st = dsys_eval(Hw, d, fk, s, ar);
    if (st != CTRL_OK && st != CTRL_E_SINGULAR) return st;
    if (n == 1) {
        *L = Hw[0];
        return CTRL_OK;
    }
    /* W = I + H(o,o), r = H(o,k), L = H(k,k) - H(k,o) (W \ r) */
    for (jj = 0, j = 0; j < n; ++j) {
        if (j == k) continue;
        for (ii = 0, i = 0; i < n; ++i) {
            if (i == k) continue;
            W[ii + (n - 1) * jj] = Hw[i + n * j];
            if (ii == jj) W[ii + (n - 1) * jj].re += 1.0;
            ++ii;
        }
        r[jj] = Hw[j + n * k];
        ++jj;
    }
    if (ctrl__zsolve_small(n - 1, 1, W, n - 1, r, n - 1) != CTRL_OK) {
        L->re = NAN; L->im = NAN;
        return CTRL_OK;
    }
    *L = Hw[k + n * k];
    for (jj = 0, j = 0; j < n; ++j) {
        ctrl_cplx h;
        if (j == k) continue;
        h = Hw[k + n * j];
        L->re -= h.re * r[jj].re - h.im * r[jj].im;
        L->im -= h.re * r[jj].im + h.im * r[jj].re;
        ++jj;
    }
    return CTRL_OK;
}

/* MATLAB sign: NaN for NaN */
static double msign(double x)
{
    return x > 0.0 ? 1.0 : (x < 0.0 ? -1.0 : (x == 0.0 ? 0.0 : x));
}

/* MATLAB eps(x) */
static double meps(double x)
{
    int e;
    x = fabs(x);
    if (!(x <= DBL_MAX)) return NAN;
    if (x < DBL_MIN) return ldexp(1.0, -1074);
    (void)frexp(x, &e);
    return ldexp(1.0, e - 53);
}

static double cross_f(const ctrl_cplx *L, int kind)
{
    return kind == 1 ? L->im : hypot(L->re, L->im) - 1.0;
}

int ctrl_dsys_loopcross(double *root, const ctrl_dsys *d, ctrl_int k, int kind,
                        ctrl_int nb, const double *lo, const double *hi, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int n = d->ny, b, it;
    ctrl__frk fk, *pk = NULL;
    ctrl_cplx *Hw, *W, *r, L;
    int st;
    if (d->ny != d->nu || k < 0 || k >= n || (kind != 1 && kind != 2)) return CTRL_E_ARG;
    Hw = ctrl_arena_cplx(ar, n * n);
    W = ctrl_arena_cplx(ar, n * n);
    r = ctrl_arena_cplx(ar, n);
    if (!Hw || !W || !r) FAIL(CTRL_E_NOMEM);
    if (d->s.cls == CTRL_CLS_SS) {
        st = ctrl__frk_init(&fk, &d->s.ss, ar);
        if (st != CTRL_OK) FAIL(st);
        pk = &fk;
    }
    for (b = 0; b < nb; ++b) {
        double a = lo[b], c = hi[b], x, fa, fx = 1.0;
        st = dloop_at(&L, d, pk, k, a, Hw, W, r, ar);
        if (st != CTRL_OK) FAIL(st);
        fa = cross_f(&L, kind);
        if (fa == 0.0) {
            root[b] = a;
            continue;
        }
        x = 0.0;
        for (it = 0; it < 200; ++it) {
            x = (a + c) / 2.0;
            st = dloop_at(&L, d, pk, k, x, Hw, W, r, ar);
            if (st != CTRL_OK) FAIL(st);
            fx = cross_f(&L, kind);
            if (fx == 0.0) break;
            if (msign(fx) == msign(fa)) {
                a = x;
                fa = fx;
            } else {
                c = x;
            }
            if (c - a <= 4.0 * meps(c)) break;
        }
        root[b] = fx == 0.0 ? x : (a + c) / 2.0;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_dsys_winding(double *D1, const ctrl_dsys *d, ctrl_int nw, const double *w,
                      ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_cplx *H;
    ctrl_int i;
    double sum = 0.0;
    int st;
    if (d->ny != 1 || d->nu != 1) return CTRL_E_DIM;
    *D1 = 0.0;
    if (nw < 2) return CTRL_OK;
    H = ctrl_arena_cplx(ar, nw);
    if (!H) FAIL(CTRL_E_NOMEM);
    st = ctrl_dsys_freqresp(H, d, nw, w, ar);
    if (st != CTRL_OK && st != CTRL_E_SINGULAR) FAIL(st);
    for (i = 0; i + 1 < nw; ++i) {
        ctrl_cplx g0, g1, q;
        g0.re = 1.0 + H[i].re; g0.im = H[i].im;
        g1.re = 1.0 + H[i + 1].re; g1.im = H[i + 1].im;
        q = cdiv(g1, g0);
        sum += atan2(q.im, q.re);
    }
    *D1 = sum;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ---- delays set to zero / Pade --------------------------------------------- */

/* diag(f_1, ..., f_n) as an ss: f_k = P(T_k) of order N_k (T_k = 0 or
 * N_k < 0 with T_k = 0: 1; N_k = 0: 1 as well) */
static int pade_diag(ctrl_ss *out, ctrl_int n, const double *T, const double *N, double Ts,
                     ctrl_arena *ar)
{
    ctrl_int k;
    int st;
    for (k = 0; k < n; ++k) {
        ctrl_ss b, r;
        if (T[k] == 0.0) {
            double one = 1.0;
            st = ctrl_ss_static(&b, 1, 1, &one, Ts, ar);
        } else {
            ctrl_int ord = (ctrl_int)N[k];
            double *nm = ctrl_arena_doubles(ar, ord + 1), *dn = ctrl_arena_doubles(ar, ord + 1);
            ctrl_tf g;
            ctrl_int len = ord + 1;
            if (!nm || !dn) return CTRL_E_NOMEM;
            st = ctrl_pade(nm, dn, T[k], ord);
            if (!st) st = ctrl_tf_create(&g, 1, 1, &len, nm, &len, dn, Ts, ar);
            if (!st) st = ctrl_tf_to_ss(&b, &g, ar);
        }
        if (st) return st;
        if (k == 0) {
            *out = b;
        } else {
            st = ctrl_ss_append(&r, out, &b, ar);
            if (st) return st;
            *out = r;
        }
    }
    return CTRL_OK;
}

int ctrl_dsys_nodelay(ctrl_sys *out, const ctrl_dsys *d, ctrl_arena *ar)
{
    ctrl_ss I, r;
    ctrl_int k;
    double *one;
    int st;
    if (d->nint == 0) {
        *out = d->s;
        return CTRL_OK;
    }
    one = ctrl_arena_doubles(ar, d->nint * d->nint);
    if (!one) return CTRL_E_NOMEM;
    memset(one, 0, (size_t)(d->nint * d->nint) * sizeof(double));
    for (k = 0; k < d->nint; ++k) one[k + d->nint * k] = 1.0;
    st = ctrl_ss_static(&I, d->nint, d->nint, one, d->s.ss.Ts, ar);
    if (!st) st = ctrl_ss_lft(&r, &d->s.ss, &I, d->nint, d->nint, ar);
    if (st) return st;
    ctrl_sys_wrap_ss(out, &r);
    return CTRL_OK;
}

/* polynomial product c = a * b */
static void pmul(double *c, const double *a, ctrl_int na, const double *b, ctrl_int nb)
{
    ctrl_int i, j;
    for (i = 0; i < na + nb - 1; ++i) c[i] = 0.0;
    for (i = 0; i < na; ++i)
        for (j = 0; j < nb; ++j) c[i + j] += a[i] * b[j];
}

/* tf/zpk with every (nonzero) delay of d replaced; d->nint = 0 */
static int pade_tfzpk(ctrl_sys *out, const ctrl_dsys *d, const double *Ni, const double *No,
                      const double *Nx, ctrl_arena *ar)
{
    ctrl_int ny = d->ny, nu = d->nu, i, j, q;
    double Ts = ctrl_dsys_ts(d);
    int st;
    if (d->s.cls == CTRL_CLS_TF) {
        const ctrl_tf *g = &d->s.tf;
        ctrl_int ne = ny * nu, tot = 0, e;
        ctrl_int *len = ctrl_arena_ints(ar, ne + 1);
        double *nc, *dc;
        /* lengths: entry length + sum of orders of its nonzero delays */
        if (!len) return CTRL_E_NOMEM;
        for (j = 0; j < nu; ++j)
            for (i = 0; i < ny; ++i) {
                const double *nm, *dn;
                e = i + ny * j;
                len[e] = ctrl_tf_entry(g, i, j, &nm, &dn);
                if (d->To && d->To[i] != 0.0) len[e] += (ctrl_int)No[i];
                if (d->Tio && d->Tio[e] != 0.0) len[e] += (ctrl_int)Nx[e];
                if (d->Ti && d->Ti[j] != 0.0) len[e] += (ctrl_int)Ni[j];
                tot += len[e];
            }
        nc = ctrl_arena_doubles(ar, tot + 1);
        dc = ctrl_arena_doubles(ar, tot + 1);
        if (!nc || !dc) return CTRL_E_NOMEM;
        tot = 0;
        for (j = 0; j < nu; ++j)
            for (i = 0; i < ny; ++i) {
                const double *nm, *dn;
                double T3[3], N3[3];
                ctrl_int L = ctrl_tf_entry(g, i, j, &nm, &dn);
                e = i + ny * j;
                memcpy(nc + tot, nm, (size_t)L * sizeof(double));
                memcpy(dc + tot, dn, (size_t)L * sizeof(double));
                T3[0] = d->To ? d->To[i] : 0.0;   N3[0] = No ? No[i] : 0.0;
                T3[1] = d->Tio ? d->Tio[e] : 0.0; N3[1] = Nx ? Nx[e] : 0.0;
                T3[2] = d->Ti ? d->Ti[j] : 0.0;   N3[2] = Ni ? Ni[j] : 0.0;
                for (q = 0; q < 3; ++q) {
                    ctrl_int o = (ctrl_int)N3[q];
                    double *pn, *pd, *tn, *td;
                    size_t mk;
                    if (T3[q] == 0.0) continue;
                    mk = ctrl_arena_mark(ar);
                    pn = ctrl_arena_doubles(ar, o + 1);
                    pd = ctrl_arena_doubles(ar, o + 1);
                    tn = ctrl_arena_doubles(ar, L + o);
                    td = ctrl_arena_doubles(ar, L + o);
                    if (!pn || !pd || !tn || !td) return CTRL_E_NOMEM;
                    st = ctrl_pade(pn, pd, T3[q], o);
                    if (st) return st;
                    pmul(tn, nc + tot, L, pn, o + 1);
                    pmul(td, dc + tot, L, pd, o + 1);
                    L += o;
                    memcpy(nc + tot, tn, (size_t)L * sizeof(double));
                    memcpy(dc + tot, td, (size_t)L * sizeof(double));
                    ctrl_arena_release(ar, mk);
                }
                tot += L;
            }
        {
            ctrl_tf r;
            st = ctrl_tf_create(&r, ny, nu, len, nc, len, dc, Ts, ar);
            if (st) return st;
            ctrl_sys_wrap_tf(out, &r);
        }
        return CTRL_OK;
    }
    if (d->s.cls == CTRL_CLS_ZPK) {
        const ctrl_zpk *h = &d->s.zpk;
        ctrl_int ne = ny * nu, e, totz = 0, totp = 0;
        ctrl_int *nz = ctrl_arena_ints(ar, ne + 1), *np = ctrl_arena_ints(ar, ne + 1);
        double *k = ctrl_arena_doubles(ar, ne + 1);
        ctrl_cplx *z, *p;
        if (!nz || !np || !k) return CTRL_E_NOMEM;
        for (e = 0; e < ne; ++e) {
            ctrl_int add = 0;
            i = e % ny; j = e / ny;
            if (d->To && d->To[i] != 0.0) add += (ctrl_int)No[i];
            if (d->Tio && d->Tio[e] != 0.0) add += (ctrl_int)Nx[e];
            if (d->Ti && d->Ti[j] != 0.0) add += (ctrl_int)Ni[j];
            nz[e] = h->nz[e] + add;
            np[e] = h->np[e] + add;
            totz += nz[e];
            totp += np[e];
        }
        z = ctrl_arena_cplx(ar, totz + 1);
        p = ctrl_arena_cplx(ar, totp + 1);
        if (!z || !p) return CTRL_E_NOMEM;
        totz = totp = 0;
        for (e = 0; e < ne; ++e) {
            double T3[3], N3[3];
            ctrl_int cz = h->nz[e], cp = h->np[e];
            i = e % ny; j = e / ny;
            memcpy(z + totz, h->z + h->zoff[e], (size_t)cz * sizeof(ctrl_cplx));
            memcpy(p + totp, h->p + h->poff[e], (size_t)cp * sizeof(ctrl_cplx));
            k[e] = h->k[e];
            T3[0] = d->To ? d->To[i] : 0.0;   N3[0] = No ? No[i] : 0.0;
            T3[1] = d->Tio ? d->Tio[e] : 0.0; N3[1] = Nx ? Nx[e] : 0.0;
            T3[2] = d->Ti ? d->Ti[j] : 0.0;   N3[2] = Ni ? Ni[j] : 0.0;
            for (q = 0; q < 3; ++q) {
                ctrl_int o = (ctrl_int)N3[q], nr;
                double *pn, *pd;
                size_t mk;
                if (T3[q] == 0.0) continue;
                mk = ctrl_arena_mark(ar);
                pn = ctrl_arena_doubles(ar, o + 1);
                pd = ctrl_arena_doubles(ar, o + 1);
                if (!pn || !pd) return CTRL_E_NOMEM;
                st = ctrl_pade(pn, pd, T3[q], o);
                if (!st) st = ctrl_roots(pn, o + 1, z + totz + cz, &nr, ar);
                if (!st) {
                    cz += nr;
                    st = ctrl_roots(pd, o + 1, p + totp + cp, &nr, ar);
                    cp += nr;
                }
                if (st) return st;
                k[e] *= pn[0] / pd[0];
                ctrl_arena_release(ar, mk);
            }
            nz[e] = cz;
            np[e] = cp;
            totz += cz;
            totp += cp;
        }
        {
            ctrl_zpk r;
            st = ctrl_zpk_create(&r, ny, nu, nz, z, np, p, k, Ts, ar);
            if (st) return st;
            ctrl_sys_wrap_zpk(out, &r);
        }
        return CTRL_OK;
    }
    return CTRL_E_ARG;
}

/* copy of v (n) with the entries whose order is negative (kept) or
 * nonnegative (approximated) set to 0; NULL when v is NULL */
static double *mask(const double *v, const double *N, ctrl_int n, int kept, ctrl_arena *ar)
{
    ctrl_int k;
    double *r;
    if (!v) return NULL;
    r = ctrl_arena_doubles(ar, n > 0 ? n : 1);
    if (!r) return NULL;
    for (k = 0; k < n; ++k) {
        int keep = !N || N[k] < 0.0;
        r[k] = (keep == kept) ? v[k] : 0.0;
    }
    return r;
}

int ctrl_dsys_pade(ctrl_dsys *out, const ctrl_dsys *d, const double *Ni, const double *No,
                   const double *Nx, ctrl_arena *ar)
{
    ctrl_int ny = d->ny, nu = d->nu, ne = ny * nu, k;
    double Ts = ctrl_dsys_ts(d);
    double *Tia, *Toa, *Tioa;
    int st = ctrl_dsys_check(d);
    if (st) return st;
    *out = *d;
    if (!ctrl_dsys_has(d)) return CTRL_OK;
    if (Ts != 0.0) return CTRL_E_TS;
    Tia = mask(d->Ti, Ni, nu, 0, ar);
    Toa = mask(d->To, No, ny, 0, ar);
    Tioa = mask(d->Tio, Nx, ne, 0, ar);
    out->Ti = mask(d->Ti, Ni, nu, 1, ar);
    out->To = mask(d->To, No, ny, 1, ar);
    out->Tio = mask(d->Tio, Nx, ne, 1, ar);
    if ((d->Ti && (!Tia || !out->Ti)) || (d->To && (!Toa || !out->To)) ||
        (d->Tio && (!Tioa || !out->Tio)))
        return CTRL_E_NOMEM;
    if (d->s.cls != CTRL_CLS_SS) {
        ctrl_dsys a = *d;
        a.Ti = Tia; a.To = Toa; a.Tio = Tioa; a.nint = 0; a.tau = NULL;
        return pade_tfzpk(&out->s, &a, Ni, No, Nx, ar);
    }
    {
        /* ss: diag(P(To)) * lft(H, diag(P(tau))) * diag(P(Ti)); the kept
         * internal delays stay the last channels, in their order */
        ctrl_ss G = d->s.ss, P, r;
        ctrl_int nk = 0, na = 0, nint = d->nint;
        double *Te, *Ne;
        if (nint > 0) {
            ctrl_int *rows = ctrl_arena_ints(ar, ny + nint), *cols = ctrl_arena_ints(ar, nu + nint);
            double *ta = ctrl_arena_doubles(ar, nint), *na_ = ctrl_arena_doubles(ar, nint);
            double *tk = ctrl_arena_doubles(ar, nint);
            if (!rows || !cols || !ta || !na_ || !tk) return CTRL_E_NOMEM;
            for (k = 0; k < ny; ++k) rows[k] = k;
            for (k = 0; k < nu; ++k) cols[k] = k;
            for (k = 0; k < nint; ++k)
                if (!Nx || Nx[k] < 0.0) {
                    rows[ny + nk] = ny + k; cols[nu + nk] = nu + k;
                    tk[nk++] = d->tau[k];
                }
            for (k = 0; k < nint; ++k)
                if (Nx && Nx[k] >= 0.0) {
                    rows[ny + nk + na] = ny + k; cols[nu + nk + na] = nu + k;
                    ta[na] = d->tau[k]; na_[na++] = Nx[k];
                }
            if (na > 0) {
                st = ctrl_ss_subsys(&r, &G, ny + nint, rows, nu + nint, cols, ar);
                if (!st) st = pade_diag(&P, na, ta, na_, Ts, ar);
                if (!st) st = ctrl_ss_lft(&G, &r, &P, na, na, ar);
                if (st) return st;
            }
            out->nint = nk;
            out->tau = nk ? tk : NULL;
        }
        /* I/O factors, identity on the kept internal channels */
        Te = ctrl_arena_doubles(ar, (nu > ny ? nu : ny) + nk + 1);
        Ne = ctrl_arena_doubles(ar, (nu > ny ? nu : ny) + nk + 1);
        if (!Te || !Ne) return CTRL_E_NOMEM;
        if (any_nz(Tia, nu)) {
            for (k = 0; k < nu + nk; ++k) {
                Te[k] = k < nu ? Tia[k] : 0.0;
                Ne[k] = k < nu ? Ni[k] : 0.0;
            }
            st = pade_diag(&P, nu + nk, Te, Ne, Ts, ar);
            if (!st) st = ctrl_ss_mtimes(&r, &G, &P, ar);
            if (st) return st;
            G = r;
        }
        if (any_nz(Toa, ny)) {
            for (k = 0; k < ny + nk; ++k) {
                Te[k] = k < ny ? Toa[k] : 0.0;
                Ne[k] = k < ny ? No[k] : 0.0;
            }
            st = pade_diag(&P, ny + nk, Te, Ne, Ts, ar);
            if (!st) st = ctrl_ss_mtimes(&r, &P, &G, ar);
            if (st) return st;
            G = r;
        }
        ctrl_sys_wrap_ss(&out->s, &G);
        return CTRL_OK;
    }
}
