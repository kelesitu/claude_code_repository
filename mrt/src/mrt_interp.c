/*
 * mrt_interp.c - one- and two-dimensional interpolation: spline, pchip,
 * ppval, interp1, interp2.
 *
 *   spline   not-a-knot (or clamped) cubic spline; the slopes s solve
 *            s*c = b with c the tridiagonal matrix of de Boor's
 *            formulation, factored as c and solved transposed
 *            (xGTTRF/xGTTRS), which is how b/c rounds in MATLAB
 *   pchip    Fritsch-Carlson slopes (harmonic means, one-sided
 *            three-point ends)
 *   makima   modified Akima slopes
 *   pp form  coefficients from the slopes as MATLAB's pwch builds them;
 *            evaluation by nested multiplication in local coordinates
 *   interp1  'linear' as (1-t)*v(k) + t*v(k+1); 'nearest' (ties to the
 *            upper point), 'next', 'previous', 'pchip', 'cubic' (= pchip,
 *            with MATLAB's warning), 'spline', 'makima'
 *   interp2  'linear', 'nearest', 'cubic' (cubic convolution), 'spline'
 *            on a rectangular grid
 */
#include "mrt_linalg.h"

#include <stdlib.h>
#include <string.h>

static void *xcalloc(mrt_ctx *c, size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1u, sz);
    if (!p) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return p;
}

static int numeric_in(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int sgn(double v)
{
    return v > 0 ? 1 : v < 0 ? -1 : 0;
}

/* ---- piecewise polynomials ---------------------------------------------- */
/* real pp: npc pieces of the given order; co column-major npc x order;
   blk: the block br and co live in when the pp owns it (NULL otherwise) */
typedef struct {
    mrt_int nb;
    double *br;
    mrt_int npc;
    int order;
    double *co;
    double *blk;
} pp1;

/* doubles of workspace make_pp needs for n points: breaks n, coefficients
   4n, slopes n, temporaries 7n + 8 (spline's six vectors and pivots) */
#define PP_WS(n) (13 * (size_t)(n) + 8)

static void pp_free(pp1 *p)
{
    free(p->blk);
    p->br = p->co = p->blk = NULL;
}

static double pp_eval(const pp1 *p, double xq)
{
    mrt_int lo = 0, hi = p->nb - 1, k;
    double s, r;
    int j;
    if (xq != xq) {
        return xq;
    }
    /* piece k: br[k] <= xq < br[k+1], clamped to the end pieces */
    if (xq < p->br[1] || p->npc == 1) {
        k = 0;
    } else if (xq >= p->br[p->nb - 2]) {
        k = p->npc - 1;
    } else {
        lo = 1;
        hi = p->nb - 2;
        while (hi - lo > 1) {
            mrt_int mid = (lo + hi) / 2;
            if (xq >= p->br[mid]) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        k = lo;
    }
    s = xq - p->br[k];
    r = p->co[k];
    for (j = 1; j < p->order; j++) {
        r = s * r + p->co[k + j * p->npc];
    }
    return r;
}

/* coefficients of the cubic Hermite pieces (MATLAB's pwch) into p->br, p->co */
static void pwch(const double *x, const double *y, const double *d, mrt_int n, pp1 *p)
{
    mrt_int k, m = n - 1;
    p->nb = n;
    p->npc = m;
    p->order = 4;
    memcpy(p->br, x, (size_t)n * sizeof(double));
    for (k = 0; k < m; k++) {
        double h = x[k + 1] - x[k], dd = (y[k + 1] - y[k]) / h;
        double zz = (dd - d[k]) / h, zx = (d[k + 1] - dd) / h;
        p->co[k] = (zx - zz) / h;
        p->co[k + m] = 2 * zz - zx;
        p->co[k + 2 * m] = d[k];
        p->co[k + 3 * m] = y[k];
    }
}

static double pchip_end(double h1, double h2, double d1, double d2)
{
    double d = ((2 * h1 + h2) * d1 - h1 * d2) / (h1 + h2);
    if (sgn(d) != sgn(d1)) {
        d = 0.0;
    } else if (sgn(d1) != sgn(d2) && fabs(d) > fabs(3 * d1)) {
        d = 3 * d1;
    }
    return d;
}

/* t: 2n doubles of workspace */
static void slopes_pchip(const double *x, const double *y, mrt_int n, double *d, double *t)
{
    double *h = t, *de = t + n;
    mrt_int k;
    for (k = 0; k < n - 1; k++) {
        h[k] = x[k + 1] - x[k];
        de[k] = (y[k + 1] - y[k]) / h[k];
    }
    if (n == 2) {
        d[0] = d[1] = de[0];
    } else {
        for (k = 1; k < n - 1; k++) {
            d[k] = 0.0;
            if (sgn(de[k - 1]) * sgn(de[k]) > 0) {
                double w1 = 2 * h[k] + h[k - 1], w2 = h[k] + 2 * h[k - 1];
                d[k] = (w1 + w2) / (w1 / de[k - 1] + w2 / de[k]);
            }
        }
        d[0] = pchip_end(h[0], h[1], de[0], de[1]);
        d[n - 1] = pchip_end(h[n - 2], h[n - 3], de[n - 2], de[n - 3]);
    }
}

/* t: n + 4 doubles of workspace */
static void slopes_makima(const double *x, const double *y, mrt_int n, double *d, double *t)
{
    double *e = t;
    mrt_int k;
    /* e[2..n] = slopes, two extrapolated slopes at each end */
    for (k = 0; k < n - 1; k++) {
        e[k + 2] = (y[k + 1] - y[k]) / (x[k + 1] - x[k]);
    }
    if (n == 2) {
        d[0] = d[1] = e[2];
        return;
    }
    e[1] = 2 * e[2] - e[3];
    e[0] = 2 * e[1] - e[2];
    e[n + 1] = 2 * e[n] - e[n - 1];
    e[n + 2] = 2 * e[n + 1] - e[n];
    for (k = 0; k < n; k++) {
        double dm2 = e[k], dm1 = e[k + 1], d0 = e[k + 2], dp1 = e[k + 3];
        double w1 = fabs(dp1 - d0) + fabs(dp1 + d0) / 2, w2 = fabs(dm1 - dm2) + fabs(dm1 + dm2) / 2;
        d[k] = w1 + w2 == 0 ? 0.0 : (w1 * dm1 + w2 * d0) / (w1 + w2);
    }
}

/* spline slopes for n >= 2 (n >= 4 for not-a-knot): s*c = b solved with
   c's factorisation, transposed; t: 7n doubles of workspace */
static void slopes_spline(const double *x, const double *y, mrt_int n, int clamped, double s1, double sn, double *s,
                          double *t)
{
    double *dx = t, *dd = t + n, *dl = t + 2 * n, *dm = t + 3 * n, *du = t + 4 * n, *du2 = t + 5 * n;
    mrt_lint *ipiv = (mrt_lint *)(t + 6 * n), nn = n, one = 1, info = 0;
    mrt_int k;
    for (k = 0; k < n - 1; k++) {
        dx[k] = x[k + 1] - x[k];
        dd[k] = (y[k + 1] - y[k]) / dx[k];
    }
    /* rows of the equations A*s' = b' (A = c'); c's sub/superdiagonals
       are A's super/subdiagonals */
    for (k = 1; k < n - 1; k++) {
        s[k] = 3 * (dx[k] * dd[k - 1] + dx[k - 1] * dd[k]);
        du[k - 1] = dx[k];                     /* c(k-1,k) = A(k,k-1) */
        dm[k] = 2 * (dx[k] + dx[k - 1]);
        dl[k] = dx[k - 1];                     /* c(k+1,k) = A(k,k+1) */
    }
    if (clamped) {
        dm[0] = 1.0;
        dl[0] = 0.0;
        s[0] = s1;
        dm[n - 1] = 1.0;
        du[n - 2] = 0.0;
        s[n - 1] = sn;
    } else {
        double x31 = x[2] - x[0], xn = x[n - 1] - x[n - 3];
        dm[0] = dx[1];
        dl[0] = x31;
        s[0] = ((dx[0] + 2 * x31) * dx[1] * dd[0] + dx[0] * dx[0] * dd[1]) / x31;
        du[n - 2] = xn;
        dm[n - 1] = dx[n - 3];
        s[n - 1] = (dx[n - 2] * dx[n - 2] * dd[n - 3] + (2 * xn + dx[n - 2]) * dx[n - 3] * dd[n - 2]) / xn;
    }
    MRT_F77(dgttrf)(&nn, dl, dm, du, du2, ipiv, &info);
    if (info == 0) {
        MRT_F77(dgttrs)("T", &nn, &one, dl, dm, du, du2, ipiv, s, &nn, &info MRT_SL1);
    } else {
        for (k = 0; k < n; k++) {
            s[k] = NAN;
        }
    }
}

enum { M_LINEAR, M_NEAREST, M_NEXT, M_PREVIOUS, M_PCHIP, M_CUBIC, M_SPLINE, M_MAKIMA, M_V5CUBIC };

/* pp of one real data vector for the cubic methods; ws: PP_WS(n) doubles
   the pp then lives in (NULL: the pp gets a block of its own) */
static int make_pp(mrt_ctx *c, int method, const double *x, const double *y, mrt_int n, int clamped, double s1,
                   double sn, pp1 *p, double *ws)
{
    double *d, *t;
    p->br = p->co = p->blk = NULL;
    if (!ws) {
        ws = p->blk = (double *)malloc(PP_WS(n) * sizeof(double));
        if (!ws) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
    }
    p->br = ws;
    p->co = ws + n;
    if (method == M_SPLINE && !clamped && n <= 3) {
        /* line (n = 2) or parabola (n = 3) */
        double d1 = (y[1] - y[0]) / (x[1] - x[0]);
        p->nb = 2;
        p->npc = 1;
        p->br[0] = x[0];
        p->br[1] = x[n - 1];
        if (n == 2) {
            p->order = 2;
            p->co[0] = d1;
            p->co[1] = y[0];
        } else {
            double d2 = (y[2] - y[1]) / (x[2] - x[1]), c2 = (d2 - d1) / (x[2] - x[0]);
            p->order = 3;
            p->co[0] = c2;
            p->co[1] = d1 - c2 * (x[1] - x[0]);
            p->co[2] = y[0];
        }
        return 0;
    }
    d = ws + 5 * n;
    t = ws + 6 * n;
    if (method == M_SPLINE) {
        slopes_spline(x, y, n, clamped, s1, sn, d, t);
    } else if (method == M_MAKIMA) {
        slopes_makima(x, y, n, d, t);
    } else {
        slopes_pchip(x, y, n, d, t);
    }
    pwch(x, y, d, n, p);
    return 0;
}

/* ---- argument helpers ------------------------------------------------------- */
static int get_reals(mrt_ctx *c, const mrt_val *v, double **re, double **im, int *cx)
{
    mrt_int k;
    *re = (double *)xcalloc(c, (size_t)v->n + 1, sizeof(double));
    *im = (double *)xcalloc(c, (size_t)v->n + 1, sizeof(double));
    if (!*re || !*im) {
        free(*re);
        free(*im);
        *re = *im = NULL;
        return MRT_ERR;
    }
    *cx = v->cls == MRT_DOUBLE && v->cplx;
    for (k = 0; k < v->n; k++) {
        (*re)[k] = mrt__getd(v, k);
        (*im)[k] = *cx ? mrt__geti(v, k) : 0.0;
    }
    return 0;
}

static mrt_val *out_val(mrt_ctx *c, const double *re, const double *im, int cx, int nd, const mrt_int *dim)
{
    mrt_val *y = mrt_new(c, MRT_DOUBLE, cx, nd, dim);
    mrt_int k;
    if (!y) {
        return NULL;
    }
    for (k = 0; k < y->n; k++) {
        if (cx) {
            mrt_cx(y)[2 * k] = re[k];
            mrt_cx(y)[2 * k + 1] = im[k];
        } else {
            mrt_re(y)[k] = re[k];
        }
    }
    if (cx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

/* pp struct value from one or two (re/im) real pps */
static mrt_val *pp_struct(mrt_ctx *c, const pp1 *pr, const pp1 *pi, int cx)
{
    static const char *const names[6] = { "form", "breaks", "coefs", "pieces", "order", "dim" };
    mrt_int one[2] = { 1, 1 }, cd[2], bd[2];
    mrt_val *S = mrt_new_struct(c, 2, one, 6, names), *v[6];
    int k;
    if (!S) {
        return NULL;
    }
    cd[0] = pr->npc;
    cd[1] = pr->order;
    bd[0] = 1;
    bd[1] = pr->nb;
    v[0] = mrt_str(c, "pp");
    v[1] = out_val(c, pr->br, pr->br, 0, 2, bd);
    v[2] = out_val(c, pr->co, cx ? pi->co : pr->co, cx, 2, cd);
    v[3] = mrt_scalar(c, (double)pr->npc);
    v[4] = mrt_scalar(c, (double)pr->order);
    v[5] = mrt_scalar(c, 1.0);
    for (k = 0; k < 6; k++) {
        if (!v[k] || mrt_field_set(c, &S, names[k], v[k])) {
            int j;
            for (j = 0; j < 6; j++) {
                mrt_free(v[j]);
            }
            mrt_free(S);
            return NULL;
        }
    }
    for (k = 0; k < 6; k++) {
        mrt_free(v[k]);
    }
    return S;
}

/* real double data used in place, anything else copied to re/im arrays */
static int is_real_double(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx;
}

/* x vector, y vector of length n (or n + 2: clamped) for spline/pchip */
static int pp_from_args(mrt_ctx *c, const char *fn, int method, const mrt_val *xv, const mrt_val *yv, pp1 *pr,
                        pp1 *pim, int *cx)
{
    double *xa = NULL, *xi = NULL, *ya = NULL, *yi = NULL;
    const double *x, *yr;
    mrt_int n = xv->n, k;
    int xcx, clamped = 0, rc = MRT_ERR;
    pr->br = pr->co = pr->blk = pim->br = pim->co = pim->blk = NULL;
    if (!numeric_in(xv) || !numeric_in(yv)) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.",
                         fn, mrt_class_name(numeric_in(xv) ? yv : xv));
    }
    if (!mrt_is_vector(yv)) {
        return mrt_error(c, "mrt:notImplemented", "%s with vector-valued data is not implemented yet.", fn);
    }
    if (n < 2) {
        return mrt_error(c, "MATLAB:chckxy:NotEnoughPts", "There should be at least two data points.");
    }
    if (method == M_SPLINE && yv->n == n + 2) {
        clamped = 1;
    } else if (yv->n != n) {
        return mrt_error(c, "MATLAB:chckxy:NumSitesMismatchValues",
                         "The number of sites, %d, is incompatible with the number of values, %d.", (int)n,
                         (int)yv->n);
    }
    if (is_real_double(xv)) {
        x = mrt_re(xv);
    } else if (get_reals(c, xv, &xa, &xi, &xcx)) {
        goto done;
    } else {
        x = xa;
    }
    if (is_real_double(yv)) {
        yr = mrt_re(yv);
        *cx = 0;
    } else if (get_reals(c, yv, &ya, &yi, cx)) {
        goto done;
    } else {
        yr = ya;
    }
    for (k = 1; k < n; k++) {
        if (!(x[k] > x[k - 1])) {
            mrt_error(c, "MATLAB:chckxy:IndepNotDistinct", "The data sites should be distinct.");
            goto done;
        }
    }
    if (clamped) {
        if (make_pp(c, method, x, yr + 1, n, 1, yr[0], yr[n + 1], pr, NULL) ||
            (*cx && make_pp(c, method, x, yi + 1, n, 1, yi[0], yi[n + 1], pim, NULL))) {
            goto done;
        }
    } else if (make_pp(c, method, x, yr, n, 0, 0, 0, pr, NULL) ||
               (*cx && make_pp(c, method, x, yi, n, 0, 0, 0, pim, NULL))) {
        goto done;
    }
    rc = 0;
done:
    if (rc) {
        pp_free(pr);
        pp_free(pim);
    }
    free(xa);
    free(xi);
    free(ya);
    free(yi);
    return rc;
}

static int pp_values(mrt_ctx *c, const pp1 *pr, const pp1 *pim, int cx, const mrt_val *xq, mrt_val **out)
{
    double *r, *i;
    mrt_int k;
    if (!cx) {
        /* real: straight into the result */
        mrt_val *y = mrt_new(c, MRT_DOUBLE, 0, xq->nd, xq->dim);
        if (!y) {
            return MRT_ERR;
        }
        r = mrt_re(y);
        if (is_real_double(xq)) {
            const double *q = mrt_re(xq);
            for (k = 0; k < xq->n; k++) {
                r[k] = pp_eval(pr, q[k]);
            }
        } else {
            for (k = 0; k < xq->n; k++) {
                r[k] = pp_eval(pr, mrt__getd(xq, k));
            }
        }
        *out = y;
        return 0;
    }
    r = (double *)xcalloc(c, 2 * (size_t)xq->n + 1, sizeof(double));
    if (!r) {
        return MRT_ERR;
    }
    i = r + xq->n;
    for (k = 0; k < xq->n; k++) {
        double v = mrt__getd(xq, k);
        r[k] = pp_eval(pr, v);
        i[k] = pp_eval(pim, v);
    }
    *out = out_val(c, r, i, cx, xq->nd, xq->dim);
    free(r);
    return *out ? 0 : MRT_ERR;
}

static int spline_pchip(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int method,
                        const char *fn)
{
    pp1 pr, pim;
    int cx = 0, rc;
    mrt_val *y = NULL;
    MRT_ARGS(2, 3, 1);
    if (pp_from_args(c, fn, method, in[0], in[1], &pr, &pim, &cx)) {
        return MRT_ERR;
    }
    if (nin == 2) {
        y = pp_struct(c, &pr, &pim, cx);
        rc = y ? 0 : MRT_ERR;
    } else {
        rc = pp_values(c, &pr, &pim, cx, in[2], &y);
    }
    pp_free(&pr);
    pp_free(&pim);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_spline(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return spline_pchip(c, nout, out, nin, in, M_SPLINE, "spline");
}

int mrt_bi_pchip(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return spline_pchip(c, nout, out, nin, in, M_PCHIP, "pchip");
}

int mrt_bi_ppval(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s = in[0], *f;
    pp1 pr, pim;
    int fb, fc, fo, fd, cx, rc;
    mrt_val *y = NULL;
    mrt_int k;
    MRT_ARGS(2, 2, 1);
    if (s->cls != MRT_STRUCT || s->n != 1) {
        return mrt_error(c, "mrt:notImplemented", "ppval needs a pp structure.");
    }
    fb = mrt__field_index(s, "breaks");
    fc = mrt__field_index(s, "coefs");
    fo = mrt__field_index(s, "order");
    fd = mrt__field_index(s, "dim");
    if (fb < 0 || fc < 0 || fo < 0) {
        return mrt_error(c, "MATLAB:ppval:invalidPP", "Input is not a valid pp structure.");
    }
    if (fd >= 0 && mrt__getd(mrt_cells(s)[fd], 0) != 1.0) {
        return mrt_error(c, "mrt:notImplemented", "ppval with vector-valued pieces is not implemented yet.");
    }
    f = mrt_cells(s)[fc];
    pr.nb = pim.nb = mrt_cells(s)[fb]->n;
    pr.order = pim.order = (int)mrt__getd(mrt_cells(s)[fo], 0);
    pr.npc = pim.npc = pr.nb - 1;
    if (pr.npc < 1 || f->n != pr.npc * pr.order) {
        return mrt_error(c, "MATLAB:ppval:invalidPP", "Input is not a valid pp structure.");
    }
    cx = f->cls == MRT_DOUBLE && f->cplx;
    pr.blk = pim.blk = NULL;
    pr.br = (double *)xcalloc(c, (size_t)pr.nb, sizeof(double));
    pr.co = (double *)xcalloc(c, (size_t)f->n, sizeof(double));
    pim.co = (double *)xcalloc(c, (size_t)f->n, sizeof(double));
    pim.br = pr.br;
    if (!pr.br || !pr.co || !pim.co) {
        free(pr.br);
        free(pr.co);
        free(pim.co);
        return MRT_ERR;
    }
    for (k = 0; k < pr.nb; k++) {
        pr.br[k] = mrt__getd(mrt_cells(s)[fb], k);
    }
    for (k = 0; k < f->n; k++) {
        pr.co[k] = mrt__getd(f, k);
        pim.co[k] = cx ? mrt__geti(f, k) : 0.0;
    }
    rc = pp_values(c, &pr, &pim, cx, in[1], &y);
    free(pr.br);
    free(pr.co);
    free(pim.co);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- interp1 -------------------------------------------------------------------- */
static int method_of(const mrt_val *v, int *m)
{
    static const char *const names[] = { "linear", "nearest", "next", "previous", "pchip", "cubic", "spline",
                                         "makima", "v5cubic" };
    int k;
    for (k = 0; k < 9; k++) {
        if (mrt_is_string(v, names[k])) {
            *m = k;
            return 1;
        }
    }
    if (mrt_is_string(v, "*linear")) {
        *m = M_LINEAR;
        return 1;
    }
    return 0;
}

typedef struct {
    mrt_int i;
    double x;
} xord;

static int by_x(const void *a, const void *b)
{
    const xord *p = (const xord *)a, *q = (const xord *)b;
    if (p->x < q->x) {
        return -1;
    }
    if (p->x > q->x) {
        return 1;
    }
    return p->i < q->i ? -1 : p->i > q->i;
}

/* segment k with x[k] <= v < x[k+1], clamped to 0..n-2 */
static mrt_int segment(const double *x, mrt_int n, double v)
{
    mrt_int lo = 0, hi = n - 1;
    if (v < x[1]) {
        return 0;
    }
    if (v >= x[n - 2]) {
        return n - 2;
    }
    while (hi - lo > 1) {
        mrt_int mid = (lo + hi) / 2;
        if (v >= x[mid]) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static double keys(double s);

/* equally spaced breaks (v5cubic uses cubic convolution there, spline otherwise) */
static int uniform(const double *x, mrt_int n)
{
    mrt_int k;
    double h = x[1] - x[0], tol = 4.0 * 2.220446049250313e-16 * fmax(fabs(x[0]), fabs(x[n - 1]));
    for (k = 1; k + 1 < n; k++) {
        if (fabs((x[k + 1] - x[k]) - h) > tol) {
            return 0;
        }
    }
    return 1;
}

/* y at node j with Keys' boundary extension one node beyond each end */
static double yext(const double *y, mrt_int n, mrt_int j)
{
    if (j < 0) {
        return 3 * y[0] - 3 * y[1] + y[2];
    }
    if (j >= n) {
        return 3 * y[n - 1] - 3 * y[n - 2] + y[n - 3];
    }
    return y[j];
}

/* one real column: y (n) at the queries q (nq) into r; ws: PP_WS(n)
   doubles for the cubic methods */
static void interp_col(mrt_ctx *c, int method, int extrap, double xval, const double *x, const double *y, mrt_int n,
                       const double *q, mrt_int nq, double *r, double *ws)
{
    pp1 p;
    mrt_int k;
    p.br = p.co = p.blk = NULL;
    if (method == M_V5CUBIC && (n < 3 || !uniform(x, n))) {
        method = M_SPLINE;
    }
    if (method == M_PCHIP || method == M_CUBIC || method == M_SPLINE || method == M_MAKIMA) {
        (void)make_pp(c, method == M_CUBIC ? M_PCHIP : method, x, y, n, 0, 0, 0, &p, ws);
    }
    for (k = 0; k < nq; k++) {
        double v = q[k], res;
        int inside = v >= x[0] && v <= x[n - 1];
        mrt_int s;
        if (v != v) {
            r[k] = v;
            continue;
        }
        if (!inside && extrap == 0) {
            r[k] = xval;
            continue;
        }
        switch (method) {
        case M_LINEAR: {
            double t;
            s = segment(x, n, v);
            t = (v - x[s]) / (x[s + 1] - x[s]);
            res = (1 - t) * y[s] + t * y[s + 1];
            break;
        }
        case M_NEAREST:
            if (v < x[0]) {
                res = y[0];
            } else if (v > x[n - 1]) {
                res = y[n - 1];
            } else {
                s = segment(x, n, v);
                res = (v - x[s]) < (x[s + 1] - v) ? y[s] : y[s + 1];
            }
            break;
        case M_NEXT:
            if (v < x[0]) {
                res = y[0];
            } else if (v > x[n - 1]) {
                res = NAN;
            } else {
                s = segment(x, n, v);
                res = v == x[s] ? y[s] : y[s + 1];
            }
            break;
        case M_PREVIOUS:
            if (v < x[0]) {
                res = NAN;
            } else if (v > x[n - 1]) {
                res = y[n - 1];
            } else {
                s = segment(x, n, v);
                res = v == x[s + 1] ? y[s + 1] : y[s];
            }
            break;
        case M_V5CUBIC: {
            double t, acc = 0.0;
            mrt_int j;
            s = segment(x, n, v);
            t = (v - x[s]) / (x[s + 1] - x[s]);
            for (j = -1; j <= 2; j++) {
                acc += keys(t - j) * yext(y, n, s + j);
            }
            res = acc;
            break;
        }
        default:
            res = pp_eval(&p, v);
            break;
        }
        r[k] = res;
    }
}

int mrt_bi_interp1(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *xv = NULL, *vv, *qv;
    int method = M_LINEAR, extrap = -1, vcx = 0, xcx, rc = MRT_ERR, k, nopt, sorted, cubic;
    double xval = NAN, stk[512];
    const double *x, *q, *vr;
    double *va = NULL, *vi = NULL, *qa = NULL, *qi = NULL, *blk = NULL, *ws, *xs = NULL, *cr = NULL, *ci = NULL,
           *outr = NULL, *outi = NULL, *pw = NULL;
    mrt_int n, m, nq, i, j, dim[MRT_MAXND + 1];
    size_t need, nxo;
    int nd;
    xord *ord = NULL;
    mrt_val *y = NULL;
    MRT_ARGS(2, 5, 1);
    if (nin == 2 || (nin >= 3 && in[2]->cls == MRT_CHAR)) {
        vv = in[0];
        qv = in[1];
        nopt = 2;
    } else {
        xv = in[0];
        vv = in[1];
        qv = in[2];
        nopt = 3;
    }
    for (k = nopt; k < nin; k++) {
        if (in[k]->cls == MRT_CHAR) {
            if (mrt_is_string(in[k], "extrap")) {
                extrap = 1;
            } else if (!method_of(in[k], &method)) {
                return mrt_error(c, "MATLAB:interp1:InvalidMethod", "Invalid method.");
            }
        } else {
            if (mrt_get_double(c, in[k], &xval)) {
                return MRT_ERR;
            }
            extrap = 0;
        }
    }
    cubic = method == M_PCHIP || method == M_CUBIC || method == M_SPLINE || method == M_MAKIMA;
    if (extrap < 0) {
        extrap = cubic ? 1 : 0;
    }
    if (!numeric_in(vv) || !numeric_in(qv) || (xv && !numeric_in(xv))) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function 'interp1' for input arguments of type '%s'.",
                         mrt_class_name(!numeric_in(vv) ? vv : !numeric_in(qv) ? qv : xv));
    }
    if (mrt_is_vector(vv) || vv->n == 0) {
        n = vv->n;
        m = 1;
    } else {
        n = vv->dim[0];
        m = vv->n / (n ? n : 1);
    }
    if (xv && xv->n != n && mrt_is_vector(vv)) {
        return mrt_error(c, "MATLAB:interp1:YVectorInvalidNumRows", "X and V must be of the same length.");
    }
    if (xv && xv->n != n) {
        return mrt_error(c, "MATLAB:interp1:YInvalidNumRows",
                         "The number of rows in V must equal the length of X when V is a matrix.");
    }
    if (n < 2) {
        return mrt_error(c, "MATLAB:griddedInterpolant:DegenerateGridErrId",
                         "Interpolation requires at least two sample points in each dimension.");
    }
    /* data and queries: real doubles in place */
    if (is_real_double(vv)) {
        vr = mrt_re(vv);
    } else if (get_reals(c, vv, &va, &vi, &vcx)) {
        goto done;
    } else {
        vr = va;
    }
    if (is_real_double(qv)) {
        q = mrt_re(qv);
    } else if (get_reals(c, qv, &qa, &qi, &xcx)) {
        goto done;
    } else {
        q = qa;
    }
    nq = qv->n;
    /* sample points: a strictly increasing real double x in place,
       anything else sorted (with the data rows) into xs */
    sorted = 0;
    x = NULL;
    if (xv && is_real_double(xv)) {
        const double *xr = mrt_re(xv);
        for (i = 1; i < n && xr[i] > xr[i - 1]; i++) {
        }
        if (i == n) {
            sorted = 1;
            x = xr;
        }
    } else if (!xv) {
        sorted = 2;
    }
    /* one workspace: xs n, ord, columns 2n, complex results 2*nq*m, pp */
    nxo = sorted ? 0 : ((size_t)n * sizeof(xord) + sizeof(double) - 1) / sizeof(double);
    need = (sorted == 1 ? 0 : (size_t)n) + nxo + (sorted ? 0 : 2 * (size_t)n) + (vcx ? 2 * (size_t)nq * m : 0) +
           (cubic || method == M_V5CUBIC ? PP_WS(n) : 0) + 1;
    if (need <= sizeof stk / sizeof stk[0]) {
        ws = stk;
    } else {
        ws = blk = (double *)xcalloc(c, need, sizeof(double));
        if (!blk) {
            goto done;
        }
    }
    if (sorted != 1) {
        xs = ws;
        ws += n;
        x = xs;
    }
    if (!sorted) {
        ord = (xord *)ws;
        ws += nxo;
        cr = ws;
        ci = ws + n;
        ws += 2 * n;
    }
    if (vcx) {
        outr = ws;
        outi = ws + nq * m;
        ws += 2 * nq * m;
    }
    if (cubic || method == M_V5CUBIC) {
        pw = ws;
    }
    if (sorted == 2) {
        for (i = 0; i < n; i++) {
            xs[i] = (double)(i + 1);
        }
    } else if (!sorted) {
        for (i = 0; i < n; i++) {
            ord[i].i = i;
            ord[i].x = mrt__getd(xv, i);
        }
        qsort(ord, (size_t)n, sizeof(xord), by_x);
        for (i = 0; i < n; i++) {
            xs[i] = ord[i].x;
            if (i > 0 && xs[i] == xs[i - 1]) {
                mrt_error(c, "MATLAB:griddedInterpolant:NonUniqueCompVecsPtsErrId",
                          "The grid vectors must contain unique points.");
                goto done;
            }
        }
    }
    if (method == M_V5CUBIC && n >= 3 && !uniform(x, n)) {
        mrt_warning(c, "MATLAB:griddedInterpolant:CubicUniformOnlyWarnId",
                    "The 'cubic' method requires the grid to have a uniform spacing.\n"
                    "Switching the method from 'cubic' to 'spline' because this condition is not met.");
    }
    /* output size: size(xq) for vector V; [numel(xq) m] or [size(xq) m] */
    if (m == 1 && (mrt_is_vector(vv))) {
        nd = qv->nd;
        for (k = 0; k < nd; k++) {
            dim[k] = qv->dim[k];
        }
    } else if (mrt_is_vector(qv)) {
        nd = 2;
        dim[0] = nq;
        dim[1] = m;
    } else {
        nd = qv->nd;
        for (k = 0; k < nd; k++) {
            dim[k] = qv->dim[k];
        }
        if (nd < MRT_MAXND) {
            dim[nd++] = m;
        }
    }
    if (!vcx) {
        y = mrt_new(c, MRT_DOUBLE, 0, nd, dim);
        if (!y) {
            goto done;
        }
        outr = mrt_re(y);
    }
    for (j = 0; j < m; j++) {
        const double *colr, *coli = NULL;
        if (sorted) {
            colr = vr + j * n;
            if (vcx) {
                coli = vi + j * n;
            }
        } else {
            for (i = 0; i < n; i++) {
                cr[i] = vr[ord[i].i + j * n];
                ci[i] = vcx ? vi[ord[i].i + j * n] : 0.0;
            }
            colr = cr;
            coli = ci;
        }
        interp_col(c, method, extrap, xval, x, colr, n, q, nq, outr + j * nq, pw);
        if (vcx) {
            double *oi = outi + j * nq;
            interp_col(c, method, extrap, xval, x, coli, n, q, nq, oi, pw);
            /* an extrapolation value replaces the whole complex number */
            if (extrap == 0) {
                for (i = 0; i < nq; i++) {
                    if (q[i] == q[i] && (q[i] < x[0] || q[i] > x[n - 1])) {
                        oi[i] = 0.0;
                    }
                }
            }
        }
    }
    if (method == M_CUBIC) {
        mrt_warning(c, "MATLAB:interp1:UsePCHIP",
                    "INTERP1(...,'CUBIC') will change in a future release. Use INTERP1(...,'PCHIP') instead.");
    }
    if (vcx) {
        y = out_val(c, outr, outi, vcx, nd, dim);
    }
    if (y) {
        rc = 0;
    }
done:
    free(blk);
    free(va);
    free(vi);
    free(qa);
    free(qi);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- interp2 ---------------------------------------------------------------------- */
/* grid vector from a vector or a meshgrid matrix (rows: along dim 1 of X) */
static int grid_vec(mrt_ctx *c, const mrt_val *v, int isx, mrt_int want, double **g)
{
    mrt_int k;
    *g = (double *)xcalloc(c, (size_t)want + 1, sizeof(double));
    if (!*g) {
        return MRT_ERR;
    }
    if (mrt_is_vector(v)) {
        if (v->n != want) {
            free(*g);
            *g = NULL;
            return mrt_error(c, "MATLAB:interp2:XYLengthMismatch",
                             "The lengths of X and Y must match the size of V.");
        }
        for (k = 0; k < want; k++) {
            (*g)[k] = mrt__getd(v, k);
        }
    } else {
        mrt_int r = v->dim[0];
        for (k = 0; k < want; k++) {
            (*g)[k] = isx ? mrt__getd(v, k * r) : mrt__getd(v, k);
        }
    }
    for (k = 1; k < want; k++) {
        if (!((*g)[k] > (*g)[k - 1])) {
            free(*g);
            *g = NULL;
            return mrt_error(c, "MATLAB:griddedInterpolant:NonMonotonicCompVecsErrId",
                             "Grid vectors must be strictly monotonic increasing.");
        }
    }
    return 0;
}

static double keys(double s)
{
    double a = -0.5;
    s = fabs(s);
    if (s <= 1) {
        return (a + 2) * s * s * s - (a + 3) * s * s + 1;
    }
    if (s < 2) {
        return a * s * s * s - 5 * a * s * s + 8 * a * s - 4 * a;
    }
    return 0.0;
}

/* value of the grid function z (ny x nx, column-major) at node (i, j),
   with Keys' boundary extension one node beyond each edge */
static double zext(const double *z, mrt_int ny, mrt_int nx, mrt_int i, mrt_int j)
{
    if (j < 0) {
        return 3 * zext(z, ny, nx, i, 0) - 3 * zext(z, ny, nx, i, 1) + zext(z, ny, nx, i, 2);
    }
    if (j >= nx) {
        return 3 * zext(z, ny, nx, i, nx - 1) - 3 * zext(z, ny, nx, i, nx - 2) + zext(z, ny, nx, i, nx - 3);
    }
    if (i < 0) {
        return 3 * z[0 + j * ny] - 3 * z[1 + j * ny] + z[2 + j * ny];
    }
    if (i >= ny) {
        return 3 * z[ny - 1 + j * ny] - 3 * z[ny - 2 + j * ny] + z[ny - 3 + j * ny];
    }
    return z[i + j * ny];
}

static int interp2_real(mrt_ctx *c, int method, double xval, const double *gx, mrt_int nx, const double *gy, mrt_int ny,
                        const double *z, const double *qx, const double *qy, mrt_int nq, double *r)
{
    mrt_int k, i, j;
    double *col = NULL, *tmp = NULL;
    if (method == M_SPLINE) {
        col = (double *)xcalloc(c, (size_t)ny + 1, sizeof(double));
        tmp = (double *)xcalloc(c, (size_t)nx + 1, sizeof(double));
        if (!col || !tmp) {
            free(col);
            free(tmp);
            return MRT_ERR;
        }
    }
    for (k = 0; k < nq; k++) {
        double u = qx[k], v = qy[k];
        int inside = u >= gx[0] && u <= gx[nx - 1] && v >= gy[0] && v <= gy[ny - 1];
        if (u != u || v != v) {
            r[k] = NAN;
            continue;
        }
        if (!inside && method != M_SPLINE) {
            r[k] = xval;
            continue;
        }
        if (method == M_LINEAR) {
            mrt_int sx = segment(gx, nx, u), sy = segment(gy, ny, v);
            double tx = (u - gx[sx]) / (gx[sx + 1] - gx[sx]), ty = (v - gy[sy]) / (gy[sy + 1] - gy[sy]);
            double z0 = (1 - tx) * z[sy + sx * ny] + tx * z[sy + (sx + 1) * ny];
            double z1 = (1 - tx) * z[sy + 1 + sx * ny] + tx * z[sy + 1 + (sx + 1) * ny];
            r[k] = (1 - ty) * z0 + ty * z1;
        } else if (method == M_NEAREST) {
            mrt_int sx = segment(gx, nx, u), sy = segment(gy, ny, v);
            mrt_int ix = (u - gx[sx]) < (gx[sx + 1] - u) ? sx : sx + 1;
            mrt_int iy = (v - gy[sy]) < (gy[sy + 1] - v) ? sy : sy + 1;
            r[k] = z[iy + ix * ny];
        } else if (method == M_CUBIC) {
            mrt_int sx = segment(gx, nx, u), sy = segment(gy, ny, v);
            double tx = (u - gx[sx]) / (gx[sx + 1] - gx[sx]), ty = (v - gy[sy]) / (gy[sy + 1] - gy[sy]), s = 0.0;
            for (j = -1; j <= 2; j++) {
                double wx = keys(tx - j), acc = 0.0;
                for (i = -1; i <= 2; i++) {
                    acc += keys(ty - i) * zext(z, ny, nx, sy + i, sx + j);
                }
                s += wx * acc;
            }
            r[k] = s;
        } else {
            /* spline along y in every grid column, then along x */
            pp1 p;
            for (j = 0; j < nx; j++) {
                for (i = 0; i < ny; i++) {
                    col[i] = z[i + j * ny];
                }
                if (make_pp(c, M_SPLINE, gy, col, ny, 0, 0, 0, &p, NULL)) {
                    free(col);
                    free(tmp);
                    return MRT_ERR;
                }
                tmp[j] = pp_eval(&p, v);
                pp_free(&p);
            }
            if (make_pp(c, M_SPLINE, gx, tmp, nx, 0, 0, 0, &p, NULL)) {
                free(col);
                free(tmp);
                return MRT_ERR;
            }
            r[k] = pp_eval(&p, u);
            pp_free(&p);
        }
    }
    free(col);
    free(tmp);
    return 0;
}

int mrt_bi_interp2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *X = NULL, *Y = NULL, *V, *Xq, *Yq;
    int method = M_LINEAR, k, nopt, vcx, d1, rc = MRT_ERR;
    double xval = NAN, *gx = NULL, *gy = NULL, *zr = NULL, *zi = NULL, *qx = NULL, *qy = NULL, *rr = NULL, *ri = NULL;
    mrt_int nx, ny, nq, i, j, dim[2];
    mrt_val *y = NULL;
    MRT_ARGS(3, 7, 1);
    if (nin >= 5 && in[3]->cls != MRT_CHAR) {
        X = in[0];
        Y = in[1];
        V = in[2];
        Xq = in[3];
        Yq = in[4];
        nopt = 5;
    } else {
        V = in[0];
        Xq = in[1];
        Yq = in[2];
        nopt = 3;
    }
    for (k = nopt; k < nin; k++) {
        if (in[k]->cls == MRT_CHAR) {
            if (!method_of(in[k], &method) || method == M_NEXT || method == M_PREVIOUS || method == M_PCHIP) {
                return mrt_error(c, "MATLAB:interp2:InvalidMethod", "Invalid interpolation method.");
            }
        } else if (mrt_get_double(c, in[k], &xval)) {
            return MRT_ERR;
        }
    }
    if (method == M_MAKIMA) {
        return mrt_error(c, "mrt:notImplemented", "interp2 'makima' is not implemented yet.");
    }
    if (V->nd != 2) {
        return mrt_error(c, "MATLAB:interp2:InvalidV", "V must be a 2-D matrix.");
    }
    ny = V->dim[0];
    nx = V->dim[1];
    if (nx < 2 || ny < 2) {
        return mrt_error(c, "MATLAB:griddedInterpolant:DegenerateGridErrId",
                         "Interpolation requires at least two sample points in each dimension.");
    }
    if (X) {
        if (grid_vec(c, X, 1, nx, &gx) || grid_vec(c, Y, 0, ny, &gy)) {
            goto done;
        }
    } else {
        gx = (double *)xcalloc(c, (size_t)nx, sizeof(double));
        gy = (double *)xcalloc(c, (size_t)ny, sizeof(double));
        if (!gx || !gy) {
            goto done;
        }
        for (i = 0; i < nx; i++) {
            gx[i] = (double)(i + 1);
        }
        for (i = 0; i < ny; i++) {
            gy[i] = (double)(i + 1);
        }
    }
    if (method == M_CUBIC && (nx < 3 || ny < 3)) {
        method = M_LINEAR;
    }
    if (get_reals(c, V, &zr, &zi, &vcx)) {
        goto done;
    }
    /* queries: same size, or grid vectors (meshgrid) */
    d1 = mrt_same_size(Xq, Yq);
    if (d1) {
        nq = Xq->n;
        dim[0] = 0;
    } else if (mrt_is_vector(Xq) && mrt_is_vector(Yq)) {
        nq = Xq->n * Yq->n;
        dim[0] = Yq->n;
        dim[1] = Xq->n;
    } else {
        mrt_error(c, "MATLAB:interp2:XqYqMismatch", "Xq and Yq must be the same size or vectors.");
        goto done;
    }
    qx = (double *)xcalloc(c, (size_t)nq + 1, sizeof(double));
    qy = (double *)xcalloc(c, (size_t)nq + 1, sizeof(double));
    rr = (double *)xcalloc(c, (size_t)nq + 1, sizeof(double));
    ri = (double *)xcalloc(c, (size_t)nq + 1, sizeof(double));
    if (!qx || !qy || !rr || !ri) {
        goto done;
    }
    if (d1) {
        for (i = 0; i < nq; i++) {
            qx[i] = mrt__getd(Xq, i);
            qy[i] = mrt__getd(Yq, i);
        }
    } else {
        for (j = 0; j < Xq->n; j++) {
            for (i = 0; i < Yq->n; i++) {
                qx[i + j * Yq->n] = mrt__getd(Xq, j);
                qy[i + j * Yq->n] = mrt__getd(Yq, i);
            }
        }
    }
    if (method == M_CUBIC) {
        /* cubic convolution needs a uniform grid; otherwise the spline */
        for (i = 2; i < nx && method == M_CUBIC; i++) {
            if (fabs((gx[i] - gx[i - 1]) - (gx[1] - gx[0])) > 1e-12 * fabs(gx[1] - gx[0]) * nx) {
                method = M_SPLINE;
            }
        }
        for (i = 2; i < ny && method == M_CUBIC; i++) {
            if (fabs((gy[i] - gy[i - 1]) - (gy[1] - gy[0])) > 1e-12 * fabs(gy[1] - gy[0]) * ny) {
                method = M_SPLINE;
            }
        }
    }
    if (interp2_real(c, method, xval, gx, nx, gy, ny, zr, qx, qy, nq, rr) ||
        (vcx && interp2_real(c, method, xval, gx, nx, gy, ny, zi, qx, qy, nq, ri))) {
        goto done;
    }
    if (d1) {
        y = out_val(c, rr, ri, vcx, Xq->nd, Xq->dim);
    } else {
        y = out_val(c, rr, ri, vcx, 2, dim);
    }
    if (y) {
        rc = 0;
    }
done:
    free(gx);
    free(gy);
    free(zr);
    free(zi);
    free(qx);
    free(qy);
    free(rr);
    free(ri);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}
