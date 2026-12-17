/*
 * mrt_ode.c - ode45 and ode23 as builtins.
 *
 * The steps of the library files matlab/faz1/kutuphane/ipcl_ode45.m and
 * ipcl_ode23.m, written in C operation for operation: every element is
 * computed with the same expression in the same order (the same scalar
 * kernels, the same dgemm calls), so the results are the bits the
 * converted library file gives. What the C code saves is the value
 * traffic of the generic code: the work arrays are made once per call,
 * the arguments of the derivative calls are refilled in place when the
 * callee kept no reference, and results are copied out at once.
 *
 * Inputs the C code does not take (tspan, y0 or an option that is not
 * real double, an unusual option value) run the library file instead,
 * before any derivative call. A derivative value that is not a real
 * double with numel(y0) elements (complex, single, wrong size) runs the
 * library file from the start: the random stream is put back as it was,
 * so random numbers repeat; other side effects of the derivative calls
 * made so far (printed output, warnings) happen again.
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include "mrt_lapack.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define ODE_LIB MRT_LIB

/* ---- derivative calls ------------------------------------------------------- */
typedef struct {
    mrt_ctx *c;
    mrt_val *fcn;
    mrt_val *tb, *yb;     /* argument values, reused while only we hold them */
    mrt_int neq;
} ode_call;

/* the data of a y argument value to fill (unshared) */
static double *ode_yarg(ode_call *k)
{
    if (k->yb && k->yb->refs == 1) {
        return mrt_re(k->yb);
    }
    mrt_free(k->yb);
    k->yb = mrt_new2(k->c, MRT_DOUBLE, 0, k->neq, 1);
    return k->yb ? mrt_re(k->yb) : NULL;
}

/* dst = feval(fcn, t, <y argument>)(:): 0, MRT_ERR, or ODE_LIB when the
   value is not a real double with neq elements */
static int ode_eval(ode_call *k, double t, double *dst)
{
    mrt_val *A[3], *r = NULL;
    if (k->tb && k->tb->refs == 1) {
        mrt_re(k->tb)[0] = t;
    } else {
        mrt_free(k->tb);
        k->tb = mrt_scalar(k->c, t);
        if (!k->tb) {
            return MRT_ERR;
        }
    }
    A[0] = k->fcn;
    A[1] = k->tb;
    A[2] = k->yb;
    if (mrt_g_bi(k->c, mrt_bi_feval, 1, &r, 3, A)) {
        return MRT_ERR;
    }
    if (!r || r->cls != MRT_DOUBLE || r->cplx || r->n != k->neq) {
        mrt_free(r);
        return ODE_LIB;
    }
    memcpy(dst, mrt_re(r), (size_t)k->neq * sizeof(double));
    mrt_free(r);
    return 0;
}

/* ---- output arrays ---------------------------------------------------------- */
typedef struct {
    double *t, *y;        /* tout (n), yout (neq-by-n) */
    mrt_int n, cap, neq;
} ode_out;

static int out_room(mrt_ctx *c, ode_out *o, mrt_int add)
{
    mrt_int cap;
    double *t, *y;
    if (o->n + add <= o->cap) {
        return 0;
    }
    cap = o->cap ? o->cap : 64;
    while (cap < o->n + add) {
        cap *= 2;
    }
    t = (double *)realloc(o->t, (size_t)cap * sizeof(double));
    if (t) {
        o->t = t;
    }
    y = t ? (double *)realloc(o->y, (size_t)cap * (size_t)o->neq * sizeof(double)) : NULL;
    if (!t || !y) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    o->y = y;
    o->cap = cap;
    return 0;
}

/* append (t, y); room made by out_room */
static void out_put(ode_out *o, double t, const double *y)
{
    o->t[o->n] = t;
    memcpy(o->y + (size_t)o->n * (size_t)o->neq, y, (size_t)o->neq * sizeof(double));
    o->n++;
}

/* tout(:) and yout.' */
static int out_ret(mrt_ctx *c, ode_out *o, int nout, mrt_val **out)
{
    mrt_val *T = mrt_new2(c, MRT_DOUBLE, 0, o->n, 1), *Y;
    mrt_int i, j;
    if (!T) {
        return MRT_ERR;
    }
    if (o->n) {
        memcpy(mrt_re(T), o->t, (size_t)o->n * sizeof(double));
    }
    out[0] = T;
    if (nout < 2) {
        return 0;
    }
    Y = mrt_new2(c, MRT_DOUBLE, 0, o->n, o->neq);
    if (!Y) {
        mrt_free(T);
        out[0] = NULL;
        return MRT_ERR;
    }
    for (j = 0; j < o->neq; j++) {
        double *d = mrt_re(Y) + (size_t)j * (size_t)o->n;
        for (i = 0; i < o->n; i++) {
            d[i] = o->y[(size_t)i * (size_t)o->neq + (size_t)j];
        }
    }
    out[1] = Y;
    return 0;
}

/* ---- helpers ------------------------------------------------------------------ */
/* norm(v, inf) of a vector (mrt_decomp.c: NaN if an element is NaN) */
static double ninf(const double *v, mrt_int n)
{
    double mx = 0.0, x;
    mrt_int i;
    int nan = 0;
    for (i = 0; i < n; i++) {
        x = fabs(v[i]);
        if (x != x) {
            nan = 1;
        } else if (x > mx) {
            mx = x;
        }
    }
    return nan ? NAN : mx;
}

static int ci_eq(const char *a, const char *b)
{
    for (; *a && *b; a++, b++) {
        int x = (unsigned char)*a, y = (unsigned char)*b;
        if (x >= 'A' && x <= 'Z') {
            x += 'a' - 'A';
        }
        if (y >= 'A' && y <= 'Z') {
            y += 'a' - 'A';
        }
        if (x != y) {
            return 0;
        }
    }
    return *a == *b;
}

/* odeget(o, name): the value, or NULL for the default (mrt_struct.c's
   option_get: the first field whose name matches ignoring case; empty
   means the default) */
const mrt_val *mrt__opt_get(const mrt_val *o, const char *name)
{
    int j;
    if (o->cls == MRT_STRUCT && o->n > 0) {
        for (j = 0; j < o->nf; j++) {
            if (ci_eq(o->fn[j], name)) {
                const mrt_val *w = mrt_cells(o)[j];
                return w->n == 0 ? NULL : w;
            }
        }
    }
    return NULL;
}

static int real_double(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx;
}

/* a real double scalar option: 0 (*x set), 1 (not one) */
static int opt_scalar(const mrt_val *o, const char *name, double def, double *x)
{
    const mrt_val *v = mrt__opt_get(o, name);
    if (!v) {
        *x = def;
        return 0;
    }
    if (!real_double(v) || v->n != 1) {
        return 1;
    }
    *x = mrt_re(v)[0];
    return 0;
}

static int ode_warn(mrt_ctx *c, const char *id, const char *fmt, int nx, const double *x)
{
    mrt_val *A[4] = { NULL, NULL, NULL, NULL }, *o = NULL;
    int k, rc = MRT_ERR;
    A[0] = mrt_str(c, id);
    A[1] = mrt_str(c, fmt);
    for (k = 0; k < nx; k++) {
        A[2 + k] = mrt_scalar(c, x[k]);
    }
    for (k = 0; k < 2 + nx; k++) {
        if (!A[k]) {
            goto done;
        }
    }
    rc = mrt_g_bi(c, mrt_bi_warning, 0, &o, 2 + nx, A);
    mrt_free(o);
done:
    for (k = 0; k < 4; k++) {
        mrt_free(A[k]);
    }
    return rc ? MRT_ERR : 0;
}

/* the library file (from the start) */
int mrt__lib_call(mrt_ctx *c, const char *name, const char *lib, int nout, mrt_val **out, int nin,
                  mrt_val *const *in)
{
    mrt_fn fn = c->ufind ? c->ufind(lib) : NULL;
    int k;
    if (!fn) {
        return mrt_error(c, "mrt:notImplemented",
                         "%s: these inputs need the library function %s, which is not in the converted code.",
                         name, lib);
    }
    for (k = 0; k < (nout > 1 ? nout : 1); k++) {
        out[k] = NULL;
    }
    return fn(c, nout, out, nin, in);
}

int mrt__rng_mark(mrt_ctx *c, mrt_rng_mark *m)
{
    m->rng = NULL;
    m->used = c->rng_used;
    m->prev = (mrt_rng_mark *)c->rng_mark;
    c->rng_mark = m;
    return 0;
}

/* the stream is about to change: the pending marks without a copy (the
   innermost ones; an enclosing mark with a copy has its older state) take
   the state as it is now */
int mrt__rng_save(mrt_ctx *c)
{
    mrt_rng_mark *m;
    for (m = (mrt_rng_mark *)c->rng_mark; m && !m->rng; m = m->prev) {
        m->rng = (mrt_rng *)malloc(sizeof(mrt_rng));
        if (!m->rng) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        *m->rng = c->rng;
    }
    return 0;
}

/* end the mark; restore: the stream as at the mark (a host's stream is
   read again when it had not been read then) */
void mrt__rng_back(mrt_ctx *c, mrt_rng_mark *m, int restore)
{
    c->rng_mark = m->prev;
    if (restore && m->rng) {
        c->rng = *m->rng;
        c->rng_used = m->used;
    }
    free(m->rng);
    m->rng = NULL;
}

/* ---- the two methods ----------------------------------------------------------- */
typedef struct {
    const char *name, *lib, *failid;
    int nf;               /* columns of f */
    double pow, shrink, refine;
} ode_method;

static const ode_method M45 = { "ode45", "ipcl_ode45", "MATLAB:ode45:IntegrationTolNotMet", 7, 1.0 / 5.0, 0.1, 4.0 };
static const ode_method M23 = { "ode23", "ipcl_ode23", "MATLAB:ode23:IntegrationTolNotMet", 4, 1.0 / 3.0, 0.5, 1.0 };

/* the state of one integration */
typedef struct {
    const ode_method *m;
    mrt_ctx *c;
    ode_call k;
    mrt_int neq, nth;
    double *y, *ynew, *F, *thr, *w, *w2;   /* w, w2: work (neq-by-max(3, nS)) */
    double t, tfinal, tdir, h, absh, rtol, hmin;
    int done;
} ode_st;

/* threshold element i */
#define THR(s, i) ((s)->nth == 1 ? (s)->thr[0] : (s)->thr[i])

/* err of the step after the attempt (both methods):
   absh * norm(fE ./ max(max(abs(y), abs(ynew)), threshold), inf) with fE in w */
static double step_err(ode_st *s)
{
    mrt_int i;
    for (i = 0; i < s->neq; i++) {
        s->w[i] = s->w[i] / mrt_k_max(mrt_k_max(fabs(s->y[i]), fabs(s->ynew[i])), THR(s, i));
    }
    return s->absh * ninf(s->w, s->neq);
}

/* ode45: one attempt from (t, y) with step h; tnew, ynew, f(:, 2:7), err */
static int attempt45(ode_st *s, double *tnew, double *err)
{
    static const double a2 = 1.0 / 5, a3 = 3.0 / 10, a4 = 4.0 / 5, a5 = 8.0 / 9;
    static const double b11 = 1.0 / 5, b21 = 3.0 / 40, b31 = 44.0 / 45, b41 = 19372.0 / 6561,
                        b51 = 9017.0 / 3168, b61 = 35.0 / 384, b22 = 9.0 / 40, b32 = -56.0 / 15,
                        b42 = -25360.0 / 2187, b52 = -355.0 / 33, b33 = 32.0 / 9, b43 = 64448.0 / 6561,
                        b53 = 46732.0 / 5247, b63 = 500.0 / 1113, b44 = -212.0 / 729, b54 = 49.0 / 176,
                        b64 = 125.0 / 192, b55 = -5103.0 / 18656, b65 = -2187.0 / 6784, b66 = 11.0 / 84;
    static const double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200,
                        e6 = 22.0 / 525, e7 = -1.0 / 40;
    const mrt_int n = s->neq;
    const double *y = s->y, t = s->t;
    double *f1 = s->F, *f2 = f1 + n, *f3 = f2 + n, *f4 = f3 + n, *f5 = f4 + n, *f6 = f5 + n, *f7 = f6 + n;
    double h = s->h, *a;
    mrt_int i;
    int rc;
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        a[i] = y[i] + h * (b11 * f1[i]);
    }
    if ((rc = ode_eval(&s->k, t + h * a2, f2)) != 0) {
        return rc;
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        a[i] = y[i] + h * (b21 * f1[i] + b22 * f2[i]);
    }
    if ((rc = ode_eval(&s->k, t + h * a3, f3)) != 0) {
        return rc;
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        a[i] = y[i] + h * (b31 * f1[i] + b32 * f2[i] + b33 * f3[i]);
    }
    if ((rc = ode_eval(&s->k, t + h * a4, f4)) != 0) {
        return rc;
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        a[i] = y[i] + h * (b41 * f1[i] + b42 * f2[i] + b43 * f3[i] + b44 * f4[i]);
    }
    if ((rc = ode_eval(&s->k, t + h * a5, f5)) != 0) {
        return rc;
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    for (i = 0; i < n; i++) {
        a[i] = y[i] + h * (b51 * f1[i] + b52 * f2[i] + b53 * f3[i] + b54 * f4[i] + b55 * f5[i]);
    }
    if ((rc = ode_eval(&s->k, t + h, f6)) != 0) {
        return rc;
    }
    *tnew = t + h;
    if (s->done) {
        *tnew = s->tfinal;
    }
    h = *tnew - t;
    s->h = h;
    for (i = 0; i < n; i++) {
        s->ynew[i] = y[i] + h * (b61 * f1[i] + b63 * f3[i] + b64 * f4[i] + b65 * f5[i] + b66 * f6[i]);
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    memcpy(a, s->ynew, (size_t)n * sizeof(double));
    if ((rc = ode_eval(&s->k, *tnew, f7)) != 0) {
        return rc;
    }
    for (i = 0; i < n; i++) {
        s->w[i] = f1[i] * e1 + f3[i] * e3 + f4[i] * e4 + f5[i] * e5 + f6[i] * e6 + f7[i] * e7;
    }
    *err = step_err(s);
    return 0;
}

/* ode45's o45_ntrp at one point tq: into yq */
static void ntrp45(const ode_st *s, double tq, double *yq)
{
    static const double bi12 = -183.0 / 64, bi13 = 37.0 / 12, bi14 = -145.0 / 128, bi32 = 1500.0 / 371,
                        bi33 = -1000.0 / 159, bi34 = 1000.0 / 371, bi42 = -125.0 / 32, bi43 = 125.0 / 12,
                        bi44 = -375.0 / 64, bi52 = 9477.0 / 3392, bi53 = -729.0 / 106, bi54 = 25515.0 / 6784,
                        bi62 = -11.0 / 7, bi63 = 11.0 / 3, bi64 = -55.0 / 28, bi72 = 3.0 / 2, bi73 = -4.0,
                        bi74 = 5.0 / 2;
    const mrt_int n = s->neq;
    const double *f1 = s->F, *f3 = f1 + 2 * n, *f4 = f3 + n, *f5 = f4 + n, *f6 = f5 + n, *f7 = f6 + n;
    const double h = s->h;
    double sj = (tq - s->t) / h, sj2 = sj * sj;
    double bs1 = (sj + sj2 * (bi12 + sj * (bi13 + bi14 * sj)));
    double bs3 = (sj2 * (bi32 + sj * (bi33 + bi34 * sj)));
    double bs4 = (sj2 * (bi42 + sj * (bi43 + bi44 * sj)));
    double bs5 = (sj2 * (bi52 + sj * (bi53 + bi54 * sj)));
    double bs6 = (sj2 * (bi62 + sj * (bi63 + bi64 * sj)));
    double bs7 = (sj2 * (bi72 + sj * (bi73 + bi74 * sj)));
    mrt_int i;
    for (i = 0; i < n; i++) {
        yq[i] = s->y[i] + h * (f1[i] * bs1 + f3[i] * bs3 + f4[i] * bs4 + f5[i] * bs5 + f6[i] * bs6 + f7[i] * bs7);
    }
}

/* C = A (m-by-k) * B (k-by-n): mtimes' dgemm call for real double matrices */
static void mm(mrt_lint m, mrt_lint n, mrt_lint k, const double *A, const double *B, double *C)
{
    double one = 1.0, zero = 0.0;
    if (m > 0 && n > 0 && k > 0) {
        MRT_F77(dgemm)("N", "N", &m, &n, &k, &one, (double *)A, &m, (double *)B, &k, &zero, C, &m MRT_SL2);
    }
}

/* ode23: one attempt */
static int attempt23(ode_st *s, double *tnew, double *err)
{
    static const double A[3] = { 1.0 / 2, 3.0 / 4, 1.0 };
    /* B (4-by-3), E (4-by-1), column-major */
    static const double B[12] = { 1.0 / 2, 0, 0, 0, 0, 3.0 / 4, 0, 0, 2.0 / 9, 1.0 / 3, 4.0 / 9, 0 };
    static const double E[4] = { -5.0 / 72, 1.0 / 12, 1.0 / 9, -1.0 / 8 };
    const mrt_int n = s->neq;
    const double *y = s->y, t = s->t;
    double *F = s->F, hA[3], hB[12], h = s->h, *a;
    mrt_int i;
    int j, rc;
    for (j = 0; j < 3; j++) {
        hA[j] = h * A[j];
    }
    for (j = 0; j < 12; j++) {
        hB[j] = h * B[j];
    }
    for (j = 0; j < 2; j++) {
        mm(n, 1, 4, F, hB + 4 * j, s->w);
        if (!(a = ode_yarg(&s->k))) {
            return MRT_ERR;
        }
        for (i = 0; i < n; i++) {
            a[i] = y[i] + s->w[i];
        }
        if ((rc = ode_eval(&s->k, t + hA[j], F + (j + 1) * n)) != 0) {
            return rc;
        }
    }
    *tnew = t + hA[2];
    if (s->done) {
        *tnew = s->tfinal;
    }
    s->h = *tnew - t;
    mm(n, 1, 4, F, hB + 8, s->w);
    for (i = 0; i < n; i++) {
        s->ynew[i] = y[i] + s->w[i];
    }
    if (!(a = ode_yarg(&s->k))) {
        return MRT_ERR;
    }
    memcpy(a, s->ynew, (size_t)n * sizeof(double));
    if ((rc = ode_eval(&s->k, *tnew, F + 3 * n)) != 0) {
        return rc;
    }
    mm(n, 1, 4, F, E, s->w);
    *err = step_err(s);
    return 0;
}

/* ode23's o23_ntrp at the points tq[0..nq-1]: into yq (neq-by-nq);
   one dgemm pair for the whole list, as the library file */
static void ntrp23(ode_st *s, const double *tq, mrt_int nq, double *yq)
{
    static const double BI[12] = { 1, 0, 0, 0, -4.0 / 3, 1, 4.0 / 3, -1, 5.0 / 9, -2.0 / 3, -8.0 / 9, 1 };
    const mrt_int n = s->neq;
    double hBI[12], *P = s->w, *Q = s->w2;
    mrt_int i, j;
    for (j = 0; j < 12; j++) {
        hBI[j] = s->h * BI[j];
    }
    /* cumprod([sv; sv; sv]) with sv = (tq - t) / h */
    for (j = 0; j < nq; j++) {
        double sv = (tq[j] - s->t) / s->h;
        Q[3 * j] = sv;
        Q[3 * j + 1] = sv * sv;
        Q[3 * j + 2] = Q[3 * j + 1] * sv;
    }
    mm(n, 3, 4, s->F, hBI, P);
    mm(n, nq, 3, P, Q, yq);
    for (j = 0; j < nq; j++) {
        for (i = 0; i < n; i++) {
            yq[j * n + i] = s->y[i] + yq[j * n + i];
        }
    }
}

/* ---- the driver ------------------------------------------------------------------ */
static int ode_run(const ode_method *m, mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *ts, *y0, *opt;
    const double *tsp;
    mrt_int ntspan, neq, nS = 0, next = 2, i, j;
    double rtol, hmax, htry = 0.0, refine, atol1, htspan, t0, tf, err = 0.0, tnew = 0.0;
    const mrt_val *av, *hv;
    int has_htry = 0, outputAt, nofailed, rc = 0;
    mrt_rng_mark mark;
    ode_st s;
    ode_out o;
    double *S = NULL, *mem = NULL;

    if (nin < 3 || nin > 4 || nout > 2) {
        return mrt__lib_call(c, m->name, m->lib, nout, out, nin, in);
    }
    ts = in[1];
    y0 = in[2];
    opt = nin > 3 ? in[3] : mrt_empty();
    if (!real_double(ts)) {
        return mrt__lib_call(c, m->name, m->lib, nout, out, nin, in);
    }
    ntspan = ts->n;
    if (ntspan < 2) {
        return mrt_error(c, "MATLAB:odearguments:SizeTspan", "The vector tspan must have at least 2 elements.");
    }
    tsp = mrt_re(ts);
    t0 = tsp[0];
    tf = tsp[ntspan - 1];
    if (t0 == tf) {
        return mrt_error(c, "MATLAB:odearguments:TspanEndpointsNotDistinct",
                         "The last entry in tspan must be different from the first entry.");
    }
    if (!real_double(y0) || y0->n == 0) {
        return mrt__lib_call(c, m->name, m->lib, nout, out, nin, in);
    }
    neq = y0->n;
    /* the options (no side effects): those the C code does not take go
       to the library file now */
    av = mrt__opt_get(opt, "AbsTol");
    hv = mrt__opt_get(opt, "InitialStep");
    if (opt_scalar(opt, "RelTol", 1e-3, &rtol) || opt_scalar(opt, "MaxStep", 0.1 * fabs(tf - t0), &hmax) ||
        opt_scalar(opt, "Refine", m->refine, &refine) || (av && (!real_double(av) || (av->n != 1 && av->n != neq))) ||
        (hv && (!real_double(hv) || hv->n != 1)) || hmax < 0) {
        return mrt__lib_call(c, m->name, m->lib, nout, out, nin, in);
    }
    refine = mrt_k_max(1.0, refine);
    if (ntspan > 2) {
        outputAt = 1;
    } else if (refine <= 1) {
        outputAt = 2;
    } else {
        outputAt = 3;
        if (refine != floor(refine) || refine > 1e6) {
            return mrt__lib_call(c, m->name, m->lib, nout, out, nin, in);
        }
        nS = (mrt_int)refine - 1;
    }
    if (hv) {
        has_htry = 1;
        htry = fabs(mrt_re(hv)[0]);
    }
    atol1 = av ? mrt_re(av)[0] : 1e-6;

    memset(&s, 0, sizeof s);
    memset(&o, 0, sizeof o);
    s.m = m;
    s.c = c;
    s.neq = neq;
    s.nth = av ? av->n : 1;
    s.k.c = c;
    s.k.fcn = in[0];
    s.k.neq = neq;
    o.neq = neq;
    /* y, ynew, F, thr, w (neq-by-max(3, nS)), w2 (3-by-max(1, nS)), S */
    {
        mrt_int nw = nS > 3 ? nS : 3, nq = nS > 1 ? nS : 1;
        size_t tot = (size_t)neq * (2 + (size_t)m->nf + (size_t)nw) + (size_t)s.nth + 3 * (size_t)nq + (size_t)nS;
        mem = (double *)calloc(tot, sizeof(double));
        if (!mem) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        if (mrt__rng_mark(c, &mark)) {
            free(mem);
            return MRT_ERR;
        }
        s.y = mem;
        s.ynew = s.y + neq;
        s.F = s.ynew + neq;
        s.w = s.F + (size_t)neq * (size_t)m->nf;
        s.thr = s.w + (size_t)neq * (size_t)nw;
        s.w2 = s.thr + s.nth;
        S = s.w2 + 3 * (size_t)nq;
    }

    /* f0 = feval(odeFcn, t0, y0(:)) */
    {
        double *a = ode_yarg(&s.k);
        if (!a) {
            rc = MRT_ERR;
            goto done;
        }
        memcpy(a, mrt_re(y0), (size_t)neq * sizeof(double));
        if ((rc = ode_eval(&s.k, t0, s.F)) != 0) {
            goto done;
        }
    }
    if (rtol < 100 * DBL_EPSILON) {
        rtol = 100 * DBL_EPSILON;
        if ((rc = ode_warn(c, "MATLAB:odearguments:RelTolIncrease", "RelTol has been increased to %g.", 1, &rtol)) != 0) {
            goto done;
        }
    }
    s.rtol = rtol;
    for (i = 0; i < s.nth; i++) {
        s.thr[i] = (av ? mrt_re(av)[i] : atol1) / rtol;
    }
    htspan = fabs(tsp[1] - tsp[0]);
    for (j = 0; j < nS; j++) {
        S[j] = (double)(j + 1) / refine;
    }
    s.t = t0;
    s.tfinal = tf;
    s.tdir = mrt_k_sign(tf - t0);
    memcpy(s.y, mrt_re(y0), (size_t)neq * sizeof(double));
    if ((rc = out_room(c, &o, 1)) != 0) {
        goto done;
    }
    out_put(&o, s.t, s.y);
    s.hmin = 16 * mrt_k_eps(s.t);
    if (!has_htry) {
        double rh, p;
        s.absh = mrt_k_min(hmax, htspan);
        for (i = 0; i < neq; i++) {
            s.w[i] = s.F[i] / mrt_k_max(fabs(s.y[i]), THR(&s, i));
        }
        if (!mrt_k_rpow(rtol, m->pow, &p)) {
            rc = ODE_LIB;
            goto done;
        }
        rh = ninf(s.w, neq) / (0.8 * p);
        if (s.absh * rh > 1) {
            s.absh = 1 / rh;
        }
        s.absh = mrt_k_max(s.absh, s.hmin);
    } else {
        s.absh = mrt_k_min(hmax, mrt_k_max(s.hmin, htry));
    }
    s.done = 0;
    while (!s.done) {
        s.hmin = 16 * mrt_k_eps(s.t);
        s.absh = mrt_k_min(hmax, mrt_k_max(s.hmin, s.absh));
        s.h = s.tdir * s.absh;
        if (1.1 * s.absh >= fabs(tf - s.t)) {
            s.h = tf - s.t;
            s.absh = fabs(s.h);
            s.done = 1;
        }
        nofailed = 1;
        for (;;) {
            rc = m == &M45 ? attempt45(&s, &tnew, &err) : attempt23(&s, &tnew, &err);
            if (rc) {
                goto done;
            }
            if (err > rtol) {
                if (s.absh <= s.hmin) {
                    double x[2];
                    x[0] = s.t;
                    x[1] = s.hmin;
                    if ((rc = ode_warn(c, m->failid,
                                       "Failure at t=%e.  Unable to meet integration tolerances without reducing the step size below the smallest value allowed (%e) at time t.",
                                       2, x)) != 0) {
                        goto done;
                    }
                    goto finish;
                }
                if (nofailed) {
                    double p;
                    nofailed = 0;
                    if (!mrt_k_rpow(rtol / err, m->pow, &p)) {
                        rc = ODE_LIB;
                        goto done;
                    }
                    s.absh = mrt_k_max(s.hmin, s.absh * mrt_k_max(m->shrink, 0.8 * p));
                } else {
                    s.absh = mrt_k_max(s.hmin, 0.5 * s.absh);
                }
                s.h = s.tdir * s.absh;
                s.done = 0;
            } else {
                break;
            }
        }
        if (outputAt == 2) {
            if ((rc = out_room(c, &o, 1)) != 0) {
                goto done;
            }
            out_put(&o, tnew, s.ynew);
        } else if (outputAt == 3) {
            mrt_int base;
            if ((rc = out_room(c, &o, nS + 1)) != 0) {
                goto done;
            }
            base = o.n;
            for (j = 0; j < nS; j++) {
                o.t[base + j] = s.t + (tnew - s.t) * S[j];
            }
            if (m == &M45) {
                for (j = 0; j < nS; j++) {
                    ntrp45(&s, o.t[base + j], o.y + (size_t)(base + j) * (size_t)neq);
                }
            } else {
                ntrp23(&s, o.t + base, nS, o.y + (size_t)base * (size_t)neq);
            }
            o.n += nS;
            out_put(&o, tnew, s.ynew);
        } else {
            while (next <= ntspan) {
                double tq = tsp[next - 1];
                if (s.tdir * (tnew - tq) < 0) {
                    break;
                }
                if ((rc = out_room(c, &o, 1)) != 0) {
                    goto done;
                }
                if (tq == tnew) {
                    out_put(&o, tq, s.ynew);
                } else {
                    double *yq = o.y + (size_t)o.n * (size_t)neq;
                    if (m == &M45) {
                        ntrp45(&s, tq, yq);
                    } else {
                        ntrp23(&s, &tq, 1, yq);
                    }
                    o.t[o.n++] = tq;
                }
                next++;
            }
        }
        if (s.done) {
            break;
        }
        if (nofailed) {
            double p, temp;
            if (!mrt_k_rpow(err / rtol, m->pow, &p)) {
                rc = ODE_LIB;
                goto done;
            }
            temp = 1.25 * p;
            if (temp > 0.2) {
                s.absh = s.absh / temp;
            } else {
                s.absh = 5.0 * s.absh;
            }
        }
        s.t = tnew;
        memcpy(s.y, s.ynew, (size_t)neq * sizeof(double));
        memcpy(s.F, s.F + (size_t)(m->nf - 1) * (size_t)neq, (size_t)neq * sizeof(double));
    }
finish:
    rc = out_ret(c, &o, nout, out);
done:
    mrt_free(s.k.tb);
    mrt_free(s.k.yb);
    free(o.t);
    free(o.y);
    free(mem);
    /* ODE_LIB: from the start in the library file, with the random
       stream as it was */
    mrt__rng_back(c, &mark, rc == ODE_LIB);
    return rc == ODE_LIB ? mrt__lib_call(c, m->name, m->lib, nout, out, nin, in) : rc;
}

int mrt_bi_ode45(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return ode_run(&M45, c, nout, out, nin, in);
}

int mrt_bi_ode23(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return ode_run(&M23, c, nout, out, nin, in);
}
