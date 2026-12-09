/*
 * ctrl_sys.c - tf / zpk operations and the class-dispatching layer
 * (see ctrl/ctrl_sys.h for the rules).
 *
 * Memory: intermediate polynomials stay in the arena (results are created
 * above them); the caller resets the arena between evaluations.
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_sys.h"
#include "ctrl_internal.h"

/* ======================================================================
 * polynomial helpers (descending powers)
 * ==================================================================== */

static double *pconv(ctrl_arena *ar, const double *a, ctrl_int la, const double *b, ctrl_int lb,
                     ctrl_int *lo)
{
    ctrl_int i, j, n = la + lb - 1;
    double *c;
    *lo = 0;
    c = ctrl_arena_doubles(ar, n);
    if (!c) return NULL;
    for (i = 0; i < n; ++i) c[i] = 0.0;
    for (i = 0; i < la; ++i)
        for (j = 0; j < lb; ++j)
            c[i + j] += a[i] * b[j];
    *lo = n;
    return c;
}

/* sa*a + sb*b, right aligned */
static double *padd(ctrl_arena *ar, const double *a, ctrl_int la, double sa, const double *b,
                    ctrl_int lb, double sb, ctrl_int *lo)
{
    ctrl_int i, n = la > lb ? la : lb;
    double *c;
    *lo = 0;
    c = ctrl_arena_doubles(ar, n);
    if (!c) return NULL;
    for (i = 0; i < n; ++i) c[i] = 0.0;
    for (i = 0; i < la; ++i) c[n - la + i] += sa * a[i];
    for (i = 0; i < lb; ++i) c[n - lb + i] += sb * b[i];
    *lo = n;
    return c;
}

static double *preal_from_roots(ctrl_arena *ar, const ctrl_cplx *r, ctrl_int n, double scale)
{
    ctrl_int i, j;
    ctrl_cplx *w = ctrl_arena_cplx(ar, n + 1);
    double *out = ctrl_arena_doubles(ar, n + 1);
    if (!w || !out) return NULL;
    w[0].re = 1.0; w[0].im = 0.0;
    for (i = 1; i <= n; ++i) { w[i].re = 0.0; w[i].im = 0.0; }
    for (i = 0; i < n; ++i)
        for (j = i + 1; j >= 1; --j) {
            double re = w[j].re - (r[i].re * w[j - 1].re - r[i].im * w[j - 1].im);
            double im = w[j].im - (r[i].re * w[j - 1].im + r[i].im * w[j - 1].re);
            w[j].re = re; w[j].im = im;
        }
    for (i = 0; i <= n; ++i) out[i] = scale * w[i].re;
    return out;
}

/* ======================================================================
 * tf entries
 * ==================================================================== */

typedef struct {
    ctrl_int ny, nu;
    double Ts;
    ctrl_int *nl, *dl;
    const double **num, **den;
} tfb;

static int tfb_init(tfb *b, ctrl_int ny, ctrl_int nu, double Ts, ctrl_arena *ar)
{
    ctrl_int ne = ny * nu;
    b->ny = ny; b->nu = nu; b->Ts = Ts;
    b->nl = ctrl_arena_ints(ar, ne);
    b->dl = ctrl_arena_ints(ar, ne);
    b->num = (const double **)ctrl_arena_alloc(ar, (size_t)(ne > 0 ? ne : 1) * sizeof(double *));
    b->den = (const double **)ctrl_arena_alloc(ar, (size_t)(ne > 0 ? ne : 1) * sizeof(double *));
    return (b->nl && b->dl && b->num && b->den) ? CTRL_OK : CTRL_E_NOMEM;
}

static const double k_zero = 0.0, k_one = 1.0;

static void tfb_set(tfb *b, ctrl_int i, ctrl_int j, const double *n, ctrl_int ln,
                    const double *d, ctrl_int ld)
{
    ctrl_int k = i + j * b->ny;
    b->num[k] = n; b->nl[k] = ln; b->den[k] = d; b->dl[k] = ld;
}

static void tfb_set_zero(tfb *b, ctrl_int i, ctrl_int j)
{
    tfb_set(b, i, j, &k_zero, 1, &k_one, 1);
}

static int tfb_finish(ctrl_tf *out, const tfb *b, ctrl_arena *ar)
{
    ctrl_int ne = b->ny * b->nu, k, tn = 0, td = 0, pn = 0, pd = 0;
    double *nc, *dc;
    for (k = 0; k < ne; ++k) { tn += b->nl[k]; td += b->dl[k]; }
    nc = ctrl_arena_doubles(ar, tn);
    dc = ctrl_arena_doubles(ar, td);
    if (!nc || !dc) return CTRL_E_NOMEM;
    for (k = 0; k < ne; ++k) {
        memcpy(nc + pn, b->num[k], (size_t)b->nl[k] * sizeof(double));
        memcpy(dc + pd, b->den[k], (size_t)b->dl[k] * sizeof(double));
        pn += b->nl[k]; pd += b->dl[k];
    }
    return ctrl_tf_create(out, b->ny, b->nu, b->nl, nc, b->dl, dc, b->Ts, ar);
}

static int tf_is_static(const ctrl_tf *g)
{
    ctrl_int k;
    for (k = 0; k < g->ny * g->nu; ++k) {
        const double *d = g->den + g->off[k];
        ctrl_int L = g->len[k], f = 0;
        while (f < L - 1 && d[f] == 0.0) ++f;
        if (L - f > 1) return 0;
    }
    return 1;
}

static int tf_num_zero(const ctrl_tf *g, ctrl_int k)
{
    ctrl_int i;
    for (i = 0; i < g->len[k]; ++i) if (g->num[g->off[k] + i] != 0.0) return 0;
    return 1;
}

/* entry k: pointers and common length */
#define TFN(g, k) ((g)->num + (g)->off[k])
#define TFD(g, k) ((g)->den + (g)->off[k])

/* a + sg*b for single entries */
static int tf_entry_plus(const double *n1, const double *d1, ctrl_int l1,
                         const double *n2, const double *d2, ctrl_int l2, double sg,
                         const double **no, ctrl_int *lno, const double **dno, ctrl_int *ldo,
                         ctrl_arena *ar)
{
    ctrl_int la = 0, lb = 0;
    double *x = pconv(ar, n1, l1, d2, l2, &la), *y = pconv(ar, n2, l2, d1, l1, &lb);
    double *num, *den;
    if (!x || !y) return CTRL_E_NOMEM;
    num = padd(ar, x, la, 1.0, y, lb, sg, lno);
    den = pconv(ar, d1, l1, d2, l2, ldo);
    if (!num || !den) return CTRL_E_NOMEM;
    *no = num; *dno = den;
    return CTRL_OK;
}

static int tf_entry_times(const double *n1, const double *d1, ctrl_int l1,
                          const double *n2, const double *d2, ctrl_int l2,
                          const double **no, ctrl_int *lno, const double **dno, ctrl_int *ldo,
                          ctrl_arena *ar)
{
    double *num = pconv(ar, n1, l1, n2, l2, lno), *den = pconv(ar, d1, l1, d2, l2, ldo);
    if (!num || !den) return CTRL_E_NOMEM;
    *no = num; *dno = den;
    return CTRL_OK;
}

static int tf_ts(const ctrl_tf *a, const ctrl_tf *b, double *ts)
{
    return ctrl_ts_combine(a->Ts, tf_is_static(a), b->Ts, tf_is_static(b), ts);
}

static int tf_plus(ctrl_tf *out, const ctrl_tf *a, const ctrl_tf *b, double sg, ctrl_arena *ar)
{
    ctrl_int ny, nu, i, j;
    int ea = 0, eb = 0;
    double ts;
    tfb B;
    if (a->ny == b->ny && a->nu == b->nu) { ny = a->ny; nu = a->nu; }
    else if (a->ny * a->nu == 1) { ea = 1; ny = b->ny; nu = b->nu; }
    else if (b->ny * b->nu == 1) { eb = 1; ny = a->ny; nu = a->nu; }
    else return CTRL_E_DIM;
    CTRL_TRY(tf_ts(a, b, &ts));
    CTRL_TRY(tfb_init(&B, ny, nu, ts, ar));
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            ctrl_int ka = ea ? 0 : i + j * a->ny, kb = eb ? 0 : i + j * b->ny;
            const double *no, *dno;
            ctrl_int lno, ldo;
            CTRL_TRY(tf_entry_plus(TFN(a, ka), TFD(a, ka), a->len[ka], TFN(b, kb), TFD(b, kb),
                                   b->len[kb], sg, &no, &lno, &dno, &ldo, ar));
            {   /* MATLAB: a zero sum entry becomes 0/1 */
                ctrl_int q = 0;
                while (q < lno && no[q] == 0.0) ++q;
                if (q == lno) { tfb_set_zero(&B, i, j); continue; }
            }
            tfb_set(&B, i, j, no, lno, dno, ldo);
        }
    return tfb_finish(out, &B, ar);
}

static int tf_mtimes(ctrl_tf *out, const ctrl_tf *a, const ctrl_tf *b, ctrl_arena *ar)
{
    ctrl_int ny, nu, i, j, q;
    double ts;
    tfb B;
    CTRL_TRY(tf_ts(a, b, &ts));
    if (a->nu != b->ny) {
        /* SISO scalar expansion, entry-wise */
        const ctrl_tf *s, *m;
        if (a->ny * a->nu == 1) { s = a; m = b; }
        else if (b->ny * b->nu == 1) { s = b; m = a; }
        else return CTRL_E_DIM;
        CTRL_TRY(tfb_init(&B, m->ny, m->nu, ts, ar));
        for (j = 0; j < m->nu; ++j)
            for (i = 0; i < m->ny; ++i) {
                ctrl_int k = i + j * m->ny;
                const double *no, *dno;
                ctrl_int lno, ldo;
                if (s == a) {
                    CTRL_TRY(tf_entry_times(TFN(s, 0), TFD(s, 0), s->len[0], TFN(m, k), TFD(m, k),
                                            m->len[k], &no, &lno, &dno, &ldo, ar));
                } else {
                    CTRL_TRY(tf_entry_times(TFN(m, k), TFD(m, k), m->len[k], TFN(s, 0), TFD(s, 0),
                                            s->len[0], &no, &lno, &dno, &ldo, ar));
                }
                tfb_set(&B, i, j, no, lno, dno, ldo);
            }
        return tfb_finish(out, &B, ar);
    }
    ny = a->ny; nu = b->nu;
    CTRL_TRY(tfb_init(&B, ny, nu, ts, ar));
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            const double *an = NULL, *ad = NULL;
            ctrl_int al = 0, adl = 0;
            if (a->nu == 0) { tfb_set_zero(&B, i, j); continue; }
            for (q = 0; q < a->nu; ++q) {
                ctrl_int ka = i + q * a->ny, kb = q + j * b->ny;
                const double *pn, *pd;
                ctrl_int lpn, lpd;
                CTRL_TRY(tf_entry_times(TFN(a, ka), TFD(a, ka), a->len[ka], TFN(b, kb), TFD(b, kb),
                                        b->len[kb], &pn, &lpn, &pd, &lpd, ar));
                if (q == 0) { an = pn; al = lpn; ad = pd; adl = lpd; }
                else {
                    /* entries are padded to equal length per polynomial pair */
                    ctrl_int la = 0, lb = 0;
                    double *x = pconv(ar, an, al, pd, lpd, &la), *y = pconv(ar, pn, lpn, ad, adl, &lb);
                    double *nn, *dd;
                    ctrl_int ln2 = 0, ld2 = 0;
                    if (!x || !y) return CTRL_E_NOMEM;
                    nn = padd(ar, x, la, 1.0, y, lb, 1.0, &ln2);
                    dd = pconv(ar, ad, adl, pd, lpd, &ld2);
                    if (!nn || !dd) return CTRL_E_NOMEM;
                    an = nn; al = ln2; ad = dd; adl = ld2;
                }
            }
            tfb_set(&B, i, j, an, al, ad, adl);
        }
    return tfb_finish(out, &B, ar);
}

static int tf_map(ctrl_tf *out, const ctrl_tf *a, int op, ctrl_arena *ar)
{
    /* op 0: uminus; op 1: SISO inverse */
    ctrl_int i, j;
    tfb B;
    CTRL_TRY(tfb_init(&B, a->ny, a->nu, a->Ts, ar));
    for (j = 0; j < a->nu; ++j)
        for (i = 0; i < a->ny; ++i) {
            ctrl_int k = i + j * a->ny, L = a->len[k], q;
            if (op == 0) {
                double *n = ctrl_arena_doubles(ar, L);
                if (!n) return CTRL_E_NOMEM;
                for (q = 0; q < L; ++q) n[q] = -TFN(a, k)[q];
                tfb_set(&B, i, j, n, L, TFD(a, k), L);
            } else {
                if (tf_num_zero(a, k)) return CTRL_E_SINGULAR;
                tfb_set(&B, i, j, TFD(a, k), L, TFN(a, k), L);
            }
        }
    return tfb_finish(out, &B, ar);
}

static int tf_concat(ctrl_tf *out, const ctrl_tf *a, const ctrl_tf *b, int mode, ctrl_arena *ar)
{
    /* mode 0: horzcat, 1: vertcat, 2: append */
    ctrl_int ny, nu, i, j;
    double ts;
    tfb B;
    CTRL_TRY(tf_ts(a, b, &ts));
    if (mode == 0) { if (a->ny != b->ny) return CTRL_E_DIM; ny = a->ny; nu = a->nu + b->nu; }
    else if (mode == 1) { if (a->nu != b->nu) return CTRL_E_DIM; ny = a->ny + b->ny; nu = a->nu; }
    else { ny = a->ny + b->ny; nu = a->nu + b->nu; }
    CTRL_TRY(tfb_init(&B, ny, nu, ts, ar));
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            const ctrl_tf *s = NULL;
            ctrl_int ii = i, jj = j, k;
            if (mode == 0) { if (j < a->nu) s = a; else { s = b; jj = j - a->nu; } }
            else if (mode == 1) { if (i < a->ny) s = a; else { s = b; ii = i - a->ny; } }
            else {
                if (i < a->ny && j < a->nu) s = a;
                else if (i >= a->ny && j >= a->nu) { s = b; ii = i - a->ny; jj = j - a->nu; }
            }
            if (!s) { tfb_set_zero(&B, i, j); continue; }
            k = ii + jj * s->ny;
            tfb_set(&B, i, j, TFN(s, k), s->len[k], TFD(s, k), s->len[k]);
        }
    return tfb_finish(out, &B, ar);
}

static int tf_subsys(ctrl_tf *out, const ctrl_tf *a, ctrl_int nr, const ctrl_int *rows,
                     ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    ctrl_int i, j;
    tfb B;
    for (i = 0; i < nr; ++i) if (rows[i] < 0 || rows[i] >= a->ny) return CTRL_E_INDEX;
    for (j = 0; j < nc; ++j) if (cols[j] < 0 || cols[j] >= a->nu) return CTRL_E_INDEX;
    CTRL_TRY(tfb_init(&B, nr, nc, a->Ts, ar));
    for (j = 0; j < nc; ++j)
        for (i = 0; i < nr; ++i) {
            ctrl_int k = rows[i] + cols[j] * a->ny;
            tfb_set(&B, i, j, TFN(a, k), a->len[k], TFD(a, k), a->len[k]);
        }
    return tfb_finish(out, &B, ar);
}

static int tf_feedback_siso(ctrl_tf *out, const ctrl_tf *a, const ctrl_tf *b, double sign,
                            ctrl_arena *ar)
{
    /* n1*d2 / (d1*d2 - sign*n1*n2) */
    ctrl_int l1 = a->len[0], l2 = b->len[0], ln = 0, la = 0, lb = 0, ld = 0;
    double ts, *num, *x, *y, *den;
    tfb B;
    CTRL_TRY(tf_ts(a, b, &ts));
    num = pconv(ar, TFN(a, 0), l1, TFD(b, 0), l2, &ln);
    x = pconv(ar, TFD(a, 0), l1, TFD(b, 0), l2, &la);
    y = pconv(ar, TFN(a, 0), l1, TFN(b, 0), l2, &lb);
    if (!num || !x || !y) return CTRL_E_NOMEM;
    den = padd(ar, x, la, 1.0, y, lb, -sign, &ld);
    if (!den) return CTRL_E_NOMEM;
    CTRL_TRY(tfb_init(&B, 1, 1, ts, ar));
    tfb_set(&B, 0, 0, num, ln, den, ld);
    return tfb_finish(out, &B, ar);
}

/* ======================================================================
 * zpk entries
 * ==================================================================== */

typedef struct {
    ctrl_int ny, nu;
    double Ts;
    ctrl_int *nz, *np;
    const ctrl_cplx **z, **p;
    double *k;
} zpkb;

static int zpkb_init(zpkb *b, ctrl_int ny, ctrl_int nu, double Ts, ctrl_arena *ar)
{
    ctrl_int ne = ny * nu;
    b->ny = ny; b->nu = nu; b->Ts = Ts;
    b->nz = ctrl_arena_ints(ar, ne);
    b->np = ctrl_arena_ints(ar, ne);
    b->z = (const ctrl_cplx **)ctrl_arena_alloc(ar, (size_t)(ne > 0 ? ne : 1) * sizeof(void *));
    b->p = (const ctrl_cplx **)ctrl_arena_alloc(ar, (size_t)(ne > 0 ? ne : 1) * sizeof(void *));
    b->k = ctrl_arena_doubles(ar, ne);
    return (b->nz && b->np && b->z && b->p && b->k) ? CTRL_OK : CTRL_E_NOMEM;
}

static void zpkb_set(zpkb *b, ctrl_int i, ctrl_int j, const ctrl_cplx *z, ctrl_int nz,
                     const ctrl_cplx *p, ctrl_int np, double k)
{
    ctrl_int e = i + j * b->ny;
    b->z[e] = z; b->nz[e] = nz; b->p[e] = p; b->np[e] = np; b->k[e] = k;
}

static int zpkb_finish(ctrl_zpk *out, const zpkb *b, ctrl_arena *ar)
{
    ctrl_int ne = b->ny * b->nu, e, tz = 0, tp = 0, pz = 0, pp = 0;
    ctrl_cplx *zc, *pc;
    for (e = 0; e < ne; ++e) { tz += b->nz[e]; tp += b->np[e]; }
    zc = ctrl_arena_cplx(ar, tz);
    pc = ctrl_arena_cplx(ar, tp);
    if (!zc || !pc) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) {
        if (b->nz[e]) memcpy(zc + pz, b->z[e], (size_t)b->nz[e] * sizeof(ctrl_cplx));
        if (b->np[e]) memcpy(pc + pp, b->p[e], (size_t)b->np[e] * sizeof(ctrl_cplx));
        pz += b->nz[e]; pp += b->np[e];
    }
    return ctrl_zpk_create(out, b->ny, b->nu, b->nz, zc, b->np, pc, b->k, b->Ts, ar);
}

#define ZZ(h, e) ((h)->z + (h)->zoff[e])
#define ZP(h, e) ((h)->p + (h)->poff[e])

static int zpk_is_static(const ctrl_zpk *h)
{
    ctrl_int e;
    for (e = 0; e < h->ny * h->nu; ++e) if (h->np[e] > 0) return 0;
    return 1;
}

static int zpk_ts(const ctrl_zpk *a, const ctrl_zpk *b, double *ts)
{
    return ctrl_ts_combine(a->Ts, zpk_is_static(a), b->Ts, zpk_is_static(b), ts);
}

static ctrl_cplx *ccat(ctrl_arena *ar, const ctrl_cplx *a, ctrl_int na, const ctrl_cplx *b,
                       ctrl_int nb)
{
    ctrl_cplx *c = ctrl_arena_cplx(ar, na + nb);
    if (!c) return NULL;
    if (na) memcpy(c, a, (size_t)na * sizeof(ctrl_cplx));
    if (nb) memcpy(c + na, b, (size_t)nb * sizeof(ctrl_cplx));
    return c;
}

/* entry product */
static int zpk_entry_times(const ctrl_cplx *z1, ctrl_int nz1, const ctrl_cplx *p1, ctrl_int np1,
                           double k1, const ctrl_cplx *z2, ctrl_int nz2, const ctrl_cplx *p2,
                           ctrl_int np2, double k2, const ctrl_cplx **z, ctrl_int *nz,
                           const ctrl_cplx **p, ctrl_int *np, double *k, ctrl_arena *ar)
{
    *k = k1 * k2;
    *p = ccat(ar, p1, np1, p2, np2);
    *np = np1 + np2;
    if (*k == 0.0) { *z = *p; *nz = 0; }
    else { *z = ccat(ar, z1, nz1, z2, nz2); *nz = nz1 + nz2; }
    return (*p && *z) ? CTRL_OK : CTRL_E_NOMEM;
}

/* entry sum a + sg*b */
static int zpk_entry_plus(const ctrl_cplx *z1, ctrl_int nz1, const ctrl_cplx *p1, ctrl_int np1,
                          double k1, const ctrl_cplx *z2, ctrl_int nz2, const ctrl_cplx *p2,
                          ctrl_int np2, double k2, double sg, const ctrl_cplx **z, ctrl_int *nz,
                          const ctrl_cplx **p, ctrl_int *np, double *k, ctrl_arena *ar)
{
    double *a, *b, *c, *x, *y, *N;
    ctrl_int la = 0, lb = 0, lN = 0, f;
    ctrl_cplx *zr;
    if (k2 == 0.0) { *z = z1; *nz = nz1; *p = p1; *np = np1; *k = k1; return CTRL_OK; }
    if (k1 == 0.0) { *z = z2; *nz = nz2; *p = p2; *np = np2; *k = sg * k2; return CTRL_OK; }
    *p = ccat(ar, p1, np1, p2, np2);
    *np = np1 + np2;
    a = preal_from_roots(ar, z1, nz1, k1);
    b = preal_from_roots(ar, p2, np2, 1.0);
    c = preal_from_roots(ar, z2, nz2, sg * k2);
    y = preal_from_roots(ar, p1, np1, 1.0);
    if (!*p || !a || !b || !c || !y) return CTRL_E_NOMEM;
    x = pconv(ar, a, nz1 + 1, b, np2 + 1, &la);
    y = pconv(ar, c, nz2 + 1, y, np1 + 1, &lb);
    if (!x || !y) return CTRL_E_NOMEM;
    N = padd(ar, x, la, 1.0, y, lb, 1.0, &lN);
    if (!N) return CTRL_E_NOMEM;
    f = 0;
    while (f < lN && N[f] == 0.0) ++f;
    if (f == lN) { *z = *p; *nz = 0; *k = 0.0; return CTRL_OK; }
    *k = N[f];
    zr = ctrl_arena_cplx(ar, lN);
    if (!zr) return CTRL_E_NOMEM;
    CTRL_TRY(ctrl_roots(N, lN, zr, nz, ar));
    *z = zr;
    return CTRL_OK;
}

static int zpk_plus(ctrl_zpk *out, const ctrl_zpk *a, const ctrl_zpk *b, double sg, ctrl_arena *ar)
{
    ctrl_int ny, nu, i, j;
    int ea = 0, eb = 0;
    double ts;
    zpkb B;
    if (a->ny == b->ny && a->nu == b->nu) { ny = a->ny; nu = a->nu; }
    else if (a->ny * a->nu == 1) { ea = 1; ny = b->ny; nu = b->nu; }
    else if (b->ny * b->nu == 1) { eb = 1; ny = a->ny; nu = a->nu; }
    else return CTRL_E_DIM;
    CTRL_TRY(zpk_ts(a, b, &ts));
    CTRL_TRY(zpkb_init(&B, ny, nu, ts, ar));
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            ctrl_int ka = ea ? 0 : i + j * a->ny, kb = eb ? 0 : i + j * b->ny, nz, np;
            const ctrl_cplx *z, *p;
            double k;
            CTRL_TRY(zpk_entry_plus(ZZ(a, ka), a->nz[ka], ZP(a, ka), a->np[ka], a->k[ka],
                                    ZZ(b, kb), b->nz[kb], ZP(b, kb), b->np[kb], b->k[kb], sg,
                                    &z, &nz, &p, &np, &k, ar));
            zpkb_set(&B, i, j, z, nz, p, np, k);
        }
    return zpkb_finish(out, &B, ar);
}

static int zpk_mtimes(ctrl_zpk *out, const ctrl_zpk *a, const ctrl_zpk *b, ctrl_arena *ar)
{
    ctrl_int i, j, q;
    double ts;
    zpkb B;
    CTRL_TRY(zpk_ts(a, b, &ts));
    if (a->nu != b->ny) {
        const ctrl_zpk *s, *m;
        if (a->ny * a->nu == 1) { s = a; m = b; }
        else if (b->ny * b->nu == 1) { s = b; m = a; }
        else return CTRL_E_DIM;
        CTRL_TRY(zpkb_init(&B, m->ny, m->nu, ts, ar));
        for (j = 0; j < m->nu; ++j)
            for (i = 0; i < m->ny; ++i) {
                ctrl_int e = i + j * m->ny, nz, np;
                const ctrl_cplx *z, *p;
                double k;
                if (s == a)
                    CTRL_TRY(zpk_entry_times(ZZ(s, 0), s->nz[0], ZP(s, 0), s->np[0], s->k[0],
                                             ZZ(m, e), m->nz[e], ZP(m, e), m->np[e], m->k[e],
                                             &z, &nz, &p, &np, &k, ar));
                else
                    CTRL_TRY(zpk_entry_times(ZZ(m, e), m->nz[e], ZP(m, e), m->np[e], m->k[e],
                                             ZZ(s, 0), s->nz[0], ZP(s, 0), s->np[0], s->k[0],
                                             &z, &nz, &p, &np, &k, ar));
                zpkb_set(&B, i, j, z, nz, p, np, k);
            }
        return zpkb_finish(out, &B, ar);
    }
    CTRL_TRY(zpkb_init(&B, a->ny, b->nu, ts, ar));
    for (j = 0; j < b->nu; ++j)
        for (i = 0; i < a->ny; ++i) {
            const ctrl_cplx *az = NULL, *ap = NULL;
            ctrl_int anz = 0, anp = 0;
            double ak = 0.0;
            for (q = 0; q < a->nu; ++q) {
                ctrl_int ka = i + q * a->ny, kb = q + j * b->ny, nz, np;
                const ctrl_cplx *z, *p;
                double k;
                CTRL_TRY(zpk_entry_times(ZZ(a, ka), a->nz[ka], ZP(a, ka), a->np[ka], a->k[ka],
                                         ZZ(b, kb), b->nz[kb], ZP(b, kb), b->np[kb], b->k[kb],
                                         &z, &nz, &p, &np, &k, ar));
                if (q == 0) { az = z; anz = nz; ap = p; anp = np; ak = k; }
                else {
                    const ctrl_cplx *z2, *p2;
                    ctrl_int nz2, np2;
                    double k2;
                    CTRL_TRY(zpk_entry_plus(az, anz, ap, anp, ak, z, nz, p, np, k, 1.0,
                                            &z2, &nz2, &p2, &np2, &k2, ar));
                    az = z2; anz = nz2; ap = p2; anp = np2; ak = k2;
                }
            }
            zpkb_set(&B, i, j, az, anz, ap, anp, ak);
        }
    return zpkb_finish(out, &B, ar);
}

static int zpk_map(ctrl_zpk *out, const ctrl_zpk *a, int op, ctrl_arena *ar)
{
    /* op 0: uminus; op 1: SISO inverse */
    ctrl_int i, j;
    zpkb B;
    CTRL_TRY(zpkb_init(&B, a->ny, a->nu, a->Ts, ar));
    for (j = 0; j < a->nu; ++j)
        for (i = 0; i < a->ny; ++i) {
            ctrl_int e = i + j * a->ny;
            if (op == 0) zpkb_set(&B, i, j, ZZ(a, e), a->nz[e], ZP(a, e), a->np[e], -a->k[e]);
            else {
                if (a->k[e] == 0.0) return CTRL_E_SINGULAR;
                zpkb_set(&B, i, j, ZP(a, e), a->np[e], ZZ(a, e), a->nz[e], 1.0 / a->k[e]);
            }
        }
    return zpkb_finish(out, &B, ar);
}

static int zpk_concat(ctrl_zpk *out, const ctrl_zpk *a, const ctrl_zpk *b, int mode, ctrl_arena *ar)
{
    ctrl_int ny, nu, i, j;
    double ts;
    zpkb B;
    CTRL_TRY(zpk_ts(a, b, &ts));
    if (mode == 0) { if (a->ny != b->ny) return CTRL_E_DIM; ny = a->ny; nu = a->nu + b->nu; }
    else if (mode == 1) { if (a->nu != b->nu) return CTRL_E_DIM; ny = a->ny + b->ny; nu = a->nu; }
    else { ny = a->ny + b->ny; nu = a->nu + b->nu; }
    CTRL_TRY(zpkb_init(&B, ny, nu, ts, ar));
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            const ctrl_zpk *s = NULL;
            ctrl_int ii = i, jj = j, e;
            if (mode == 0) { if (j < a->nu) s = a; else { s = b; jj = j - a->nu; } }
            else if (mode == 1) { if (i < a->ny) s = a; else { s = b; ii = i - a->ny; } }
            else {
                if (i < a->ny && j < a->nu) s = a;
                else if (i >= a->ny && j >= a->nu) { s = b; ii = i - a->ny; jj = j - a->nu; }
            }
            if (!s) { zpkb_set(&B, i, j, NULL, 0, NULL, 0, 0.0); continue; }
            e = ii + jj * s->ny;
            zpkb_set(&B, i, j, ZZ(s, e), s->nz[e], ZP(s, e), s->np[e], s->k[e]);
        }
    return zpkb_finish(out, &B, ar);
}

static int zpk_subsys(ctrl_zpk *out, const ctrl_zpk *a, ctrl_int nr, const ctrl_int *rows,
                      ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    ctrl_int i, j;
    zpkb B;
    for (i = 0; i < nr; ++i) if (rows[i] < 0 || rows[i] >= a->ny) return CTRL_E_INDEX;
    for (j = 0; j < nc; ++j) if (cols[j] < 0 || cols[j] >= a->nu) return CTRL_E_INDEX;
    CTRL_TRY(zpkb_init(&B, nr, nc, a->Ts, ar));
    for (j = 0; j < nc; ++j)
        for (i = 0; i < nr; ++i) {
            ctrl_int e = rows[i] + cols[j] * a->ny;
            zpkb_set(&B, i, j, ZZ(a, e), a->nz[e], ZP(a, e), a->np[e], a->k[e]);
        }
    return zpkb_finish(out, &B, ar);
}

static int zpk_feedback_siso(ctrl_zpk *out, const ctrl_zpk *a, const ctrl_zpk *b, double sign,
                             ctrl_arena *ar)
{
    /* Z = [Z1; P2], P = roots(P1*P2 - sign*K1*K2*Z1*Z2), K = K1 / lead */
    double ts, *x, *y, *u, *v, *den, lead;
    ctrl_int la = 0, lb = 0, ld = 0, f, np = 0;
    ctrl_cplx *z, *p;
    zpkb B;
    CTRL_TRY(zpk_ts(a, b, &ts));
    u = preal_from_roots(ar, ZP(a, 0), a->np[0], 1.0);
    v = preal_from_roots(ar, ZP(b, 0), b->np[0], 1.0);
    if (!u || !v) return CTRL_E_NOMEM;
    x = pconv(ar, u, a->np[0] + 1, v, b->np[0] + 1, &la);
    u = preal_from_roots(ar, ZZ(a, 0), a->nz[0], a->k[0] * b->k[0]);
    v = preal_from_roots(ar, ZZ(b, 0), b->nz[0], 1.0);
    if (!x || !u || !v) return CTRL_E_NOMEM;
    y = pconv(ar, u, a->nz[0] + 1, v, b->nz[0] + 1, &lb);
    if (!y) return CTRL_E_NOMEM;
    den = padd(ar, x, la, 1.0, y, lb, -sign, &ld);
    if (!den) return CTRL_E_NOMEM;
    f = 0;
    while (f < ld && den[f] == 0.0) ++f;
    if (f == ld) return CTRL_E_SINGULAR;
    lead = den[f];
    p = ctrl_arena_cplx(ar, ld);
    z = ccat(ar, ZZ(a, 0), a->nz[0], ZP(b, 0), b->np[0]);
    if (!p || !z) return CTRL_E_NOMEM;
    CTRL_TRY(ctrl_roots(den, ld, p, &np, ar));
    CTRL_TRY(zpkb_init(&B, 1, 1, ts, ar));
    if (a->k[0] == 0.0) zpkb_set(&B, 0, 0, z, 0, p, np, 0.0);
    else zpkb_set(&B, 0, 0, z, a->nz[0] + b->np[0], p, np, a->k[0] / lead);
    return zpkb_finish(out, &B, ar);
}

/* ======================================================================
 * dispatch
 * ==================================================================== */

void ctrl_sys_wrap_ss(ctrl_sys *s, const ctrl_ss *m) { s->cls = CTRL_CLS_SS; s->ss = *m; }
void ctrl_sys_wrap_tf(ctrl_sys *s, const ctrl_tf *m) { s->cls = CTRL_CLS_TF; s->tf = *m; }
void ctrl_sys_wrap_zpk(ctrl_sys *s, const ctrl_zpk *m) { s->cls = CTRL_CLS_ZPK; s->zpk = *m; }

ctrl_int ctrl_sys_ny(const ctrl_sys *s)
{
    return s->cls == CTRL_CLS_SS ? s->ss.ny : s->cls == CTRL_CLS_TF ? s->tf.ny : s->zpk.ny;
}

ctrl_int ctrl_sys_nu(const ctrl_sys *s)
{
    return s->cls == CTRL_CLS_SS ? s->ss.nu : s->cls == CTRL_CLS_TF ? s->tf.nu : s->zpk.nu;
}

double ctrl_sys_ts(const ctrl_sys *s)
{
    return s->cls == CTRL_CLS_SS ? s->ss.Ts : s->cls == CTRL_CLS_TF ? s->tf.Ts : s->zpk.Ts;
}

int ctrl_sys_static(ctrl_sys *out, ctrl_class cls, ctrl_int ny, ctrl_int nu, const double *D,
                    double Ts, ctrl_arena *ar)
{
    ctrl_int ne = ny * nu, e, *ones, *zeros;
    out->cls = cls;
    if (cls == CTRL_CLS_SS) return ctrl_ss_static(&out->ss, ny, nu, D, Ts, ar);
    ones = ctrl_arena_ints(ar, ne);
    zeros = ctrl_arena_ints(ar, ne);
    if (!ones || !zeros) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) { ones[e] = 1; zeros[e] = 0; }
    if (cls == CTRL_CLS_TF) {
        double *den = ctrl_arena_doubles(ar, ne);
        if (!den) return CTRL_E_NOMEM;
        for (e = 0; e < ne; ++e) den[e] = 1.0;
        return ctrl_tf_create(&out->tf, ny, nu, ones, D, ones, den, Ts, ar);
    }
    return ctrl_zpk_create(&out->zpk, ny, nu, zeros, NULL, zeros, NULL, D, Ts, ar);
}

int ctrl_sys_convert(ctrl_sys *out, const ctrl_sys *a, ctrl_class cls, ctrl_arena *ar)
{
    if (a->cls == cls) { *out = *a; return CTRL_OK; }
    out->cls = cls;
    switch (cls) {
    case CTRL_CLS_SS:
        return a->cls == CTRL_CLS_TF ? ctrl_tf_to_ss(&out->ss, &a->tf, ar)
                                     : ctrl_zpk_to_ss(&out->ss, &a->zpk, ar);
    case CTRL_CLS_ZPK:
        return a->cls == CTRL_CLS_TF ? ctrl_tf_to_zpk(&out->zpk, &a->tf, ar)
                                     : ctrl_ss_to_zpk(&out->zpk, &a->ss, ar);
    case CTRL_CLS_TF:
    default:
        return a->cls == CTRL_CLS_ZPK ? ctrl_zpk_to_tf(&out->tf, &a->zpk, ar)
                                      : ctrl_ss_to_tf(&out->tf, &a->ss, ar);
    }
}

static int both(ctrl_sys *x, ctrl_sys *y, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    ctrl_class c = a->cls > b->cls ? a->cls : b->cls;
    CTRL_TRY(ctrl_sys_convert(x, a, c, ar));
    return ctrl_sys_convert(y, b, c, ar);
}

static int pm(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, double sg, ctrl_arena *ar)
{
    ctrl_sys x, y;
    CTRL_TRY(both(&x, &y, a, b, ar));
    out->cls = x.cls;
    if (x.cls == CTRL_CLS_SS)
        return sg > 0 ? ctrl_ss_plus(&out->ss, &x.ss, &y.ss, ar) : ctrl_ss_minus(&out->ss, &x.ss, &y.ss, ar);
    if (x.cls == CTRL_CLS_ZPK) return zpk_plus(&out->zpk, &x.zpk, &y.zpk, sg, ar);
    return tf_plus(&out->tf, &x.tf, &y.tf, sg, ar);
}

int ctrl_sys_plus(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return pm(out, a, b, 1.0, ar);
}

int ctrl_sys_minus(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return pm(out, a, b, -1.0, ar);
}

int ctrl_sys_mtimes(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    ctrl_sys x, y;
    CTRL_TRY(both(&x, &y, a, b, ar));
    out->cls = x.cls;
    if (x.cls == CTRL_CLS_SS) return ctrl_ss_mtimes(&out->ss, &x.ss, &y.ss, ar);
    if (x.cls == CTRL_CLS_ZPK) return zpk_mtimes(&out->zpk, &x.zpk, &y.zpk, ar);
    return tf_mtimes(&out->tf, &x.tf, &y.tf, ar);
}

int ctrl_sys_uminus(ctrl_sys *out, const ctrl_sys *a, ctrl_arena *ar)
{
    out->cls = a->cls;
    if (a->cls == CTRL_CLS_SS) return ctrl_ss_uminus(&out->ss, &a->ss, ar);
    if (a->cls == CTRL_CLS_ZPK) return zpk_map(&out->zpk, &a->zpk, 0, ar);
    return tf_map(&out->tf, &a->tf, 0, ar);
}

/* MIMO tf/zpk operations through ss and back */
static int via_ss1(ctrl_sys *out, const ctrl_sys *a, int op, ctrl_arena *ar)
{
    ctrl_sys s, r;
    CTRL_TRY(ctrl_sys_convert(&s, a, CTRL_CLS_SS, ar));
    r.cls = CTRL_CLS_SS;
    if (op == 0) { CTRL_TRY(ctrl_ss_inv(&r.ss, &s.ss, ar)); }
    else return CTRL_E_ARG;
    return ctrl_sys_convert(out, &r, a->cls, ar);
}

int ctrl_sys_inv(ctrl_sys *out, const ctrl_sys *a, ctrl_arena *ar)
{
    out->cls = a->cls;
    if (a->cls == CTRL_CLS_SS) return ctrl_ss_inv(&out->ss, &a->ss, ar);
    if (ctrl_sys_ny(a) != ctrl_sys_nu(a)) return CTRL_E_DIM;
    if (ctrl_sys_ny(a) != 1) return via_ss1(out, a, 0, ar);
    if (a->cls == CTRL_CLS_ZPK) return zpk_map(&out->zpk, &a->zpk, 1, ar);
    return tf_map(&out->tf, &a->tf, 1, ar);
}

int ctrl_sys_mpower(ctrl_sys *out, const ctrl_sys *a, int k, ctrl_arena *ar)
{
    ctrl_sys acc, tmp;
    ctrl_int n = ctrl_sys_ny(a), i;
    int q, kk = k < 0 ? -k : k;
    if (a->cls == CTRL_CLS_SS) { out->cls = CTRL_CLS_SS; return ctrl_ss_mpower(&out->ss, &a->ss, k, ar); }
    if (n != ctrl_sys_nu(a)) return CTRL_E_DIM;
    if (k == 0) {
        double *I = ctrl_arena_doubles(ar, n * n);
        if (!I) return CTRL_E_NOMEM;
        for (i = 0; i < n * n; ++i) I[i] = 0.0;
        for (i = 0; i < n; ++i) I[i + i * n] = 1.0;
        return ctrl_sys_static(out, a->cls, n, n, I, ctrl_sys_ts(a), ar);
    }
    acc = *a;
    for (q = 2; q <= kk; ++q) {
        CTRL_TRY(ctrl_sys_mtimes(&tmp, &acc, a, ar));
        acc = tmp;
    }
    if (k < 0) return ctrl_sys_inv(out, &acc, ar);
    *out = acc;
    return CTRL_OK;
}

static int cat3(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, int mode, ctrl_arena *ar)
{
    ctrl_sys x, y;
    CTRL_TRY(both(&x, &y, a, b, ar));
    out->cls = x.cls;
    if (x.cls == CTRL_CLS_SS) {
        if (mode == 0) return ctrl_ss_horzcat(&out->ss, &x.ss, &y.ss, ar);
        if (mode == 1) return ctrl_ss_vertcat(&out->ss, &x.ss, &y.ss, ar);
        return ctrl_ss_append(&out->ss, &x.ss, &y.ss, ar);
    }
    if (x.cls == CTRL_CLS_ZPK) return zpk_concat(&out->zpk, &x.zpk, &y.zpk, mode, ar);
    return tf_concat(&out->tf, &x.tf, &y.tf, mode, ar);
}

int ctrl_sys_horzcat(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return cat3(out, a, b, 0, ar);
}

int ctrl_sys_vertcat(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return cat3(out, a, b, 1, ar);
}

int ctrl_sys_append(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return cat3(out, a, b, 2, ar);
}

int ctrl_sys_subsys(ctrl_sys *out, const ctrl_sys *a, ctrl_int nr, const ctrl_int *rows,
                    ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    out->cls = a->cls;
    if (a->cls == CTRL_CLS_SS) return ctrl_ss_subsys(&out->ss, &a->ss, nr, rows, nc, cols, ar);
    if (a->cls == CTRL_CLS_ZPK) return zpk_subsys(&out->zpk, &a->zpk, nr, rows, nc, cols, ar);
    return tf_subsys(&out->tf, &a->tf, nr, rows, nc, cols, ar);
}

int ctrl_sys_feedback(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, double sign,
                      ctrl_arena *ar)
{
    ctrl_sys x, y;
    CTRL_TRY(both(&x, &y, a, b, ar));
    out->cls = x.cls;
    if (x.cls == CTRL_CLS_SS)
        return ctrl_ss_feedback(&out->ss, &x.ss, &y.ss, 0, NULL, 0, NULL, sign, ar);
    if (ctrl_sys_ny(&x) * ctrl_sys_nu(&x) == 1 && ctrl_sys_ny(&y) * ctrl_sys_nu(&y) == 1) {
        if (x.cls == CTRL_CLS_ZPK) return zpk_feedback_siso(&out->zpk, &x.zpk, &y.zpk, sign, ar);
        return tf_feedback_siso(&out->tf, &x.tf, &y.tf, sign, ar);
    }
    {
        ctrl_sys sx, sy, r;
        CTRL_TRY(ctrl_sys_convert(&sx, &x, CTRL_CLS_SS, ar));
        CTRL_TRY(ctrl_sys_convert(&sy, &y, CTRL_CLS_SS, ar));
        r.cls = CTRL_CLS_SS;
        CTRL_TRY(ctrl_ss_feedback(&r.ss, &sx.ss, &sy.ss, 0, NULL, 0, NULL, sign, ar));
        return ctrl_sys_convert(out, &r, x.cls, ar);
    }
}

int ctrl_sys_series(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return ctrl_sys_mtimes(out, b, a, ar);
}

int ctrl_sys_parallel(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar)
{
    return ctrl_sys_plus(out, a, b, ar);
}

ctrl_int ctrl_sys_order(const ctrl_sys *s, ctrl_arena *ar)
{
    ctrl_int n = -1;
    size_t mark = ctrl_arena_mark(ar);
    if (s->cls == CTRL_CLS_SS) return s->ss.nx;
    if (s->cls == CTRL_CLS_TF) return ctrl_tf_order_ar(&s->tf, ar);
    {
        ctrl_ss r;
        if (ctrl_zpk_to_ss(&r, &s->zpk, ar) == CTRL_OK) n = r.nx;
    }
    ctrl_arena_release(ar, mark);
    return n;
}

int ctrl_sys_isproper(const ctrl_sys *s, ctrl_arena *ar)
{
    if (s->cls == CTRL_CLS_TF) return !ctrl_tf_is_improper(&s->tf);
    if (s->cls == CTRL_CLS_ZPK) return !ctrl_zpk_is_improper(&s->zpk);
    if (!s->ss.E) return 1;
    {
        /* proper iff every entry's transfer function is proper */
        ctrl_zpk h;
        size_t mark = ctrl_arena_mark(ar);
        int r = (ctrl_ss_to_zpk(&h, &s->ss, ar) == CTRL_OK) ? !ctrl_zpk_is_improper(&h) : 0;
        ctrl_arena_release(ar, mark);
        return r;
    }
}
