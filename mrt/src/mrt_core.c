/*
 * mrt_core.c - contexts, errors, values (allocation, reference counts,
 * copies) and small helpers.
 */
#include "mrt_internal.h"

#include <ctype.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- context ------------------------------------------------------------ */
void mrt_ctx_init(mrt_ctx *c)
{
    memset(c, 0, sizeof(*c));
    mrt_rng_init(&c->rng);
}

static void copy_str(char *dst, size_t size, const char *src)
{
    size_t n = strlen(src);
    if (n >= size) {
        n = size - 1;
    }
    memcpy(dst, src, n);
    dst[n] = '\0';
}

int mrt_error(mrt_ctx *c, const char *id, const char *fmt, ...)
{
    va_list ap;
    copy_str(c->errid, sizeof(c->errid), id ? id : "");
    va_start(ap, fmt);
    vsnprintf(c->errmsg, sizeof(c->errmsg), fmt, ap);
    va_end(ap);
    return MRT_ERR;
}

void mrt_warning(mrt_ctx *c, const char *id, const char *fmt, ...)
{
    va_list ap;
    copy_str(c->warnid, sizeof(c->warnid), id ? id : "");
    va_start(ap, fmt);
    vsnprintf(c->warnmsg, sizeof(c->warnmsg), fmt, ap);
    va_end(ap);
    c->nwarn++;
    if (c->warn_display && c->warn_cb) {
        c->warn_cb(c, c->warnid, c->warnmsg);
    }
}

void mrt_clear_error(mrt_ctx *c)
{
    c->errid[0] = '\0';
    c->errmsg[0] = '\0';
}

/* ---- values ------------------------------------------------------------- */
#define MRT_MAXNUMEL ((mrt_int)1 << 48)

static size_t elem_size(mrt_cls cls, int cplx)
{
    switch (cls) {
    case MRT_DOUBLE:
        return cplx ? 2 * sizeof(double) : sizeof(double);
    case MRT_LOGICAL:
        return sizeof(mrt_bool);
    case MRT_CHAR:
        return sizeof(mrt_char);
    case MRT_CELL:
        return sizeof(mrt_val *);
    default:
        return 0;
    }
}

/* normalized size: nd >= 2, negative -> 0, trailing singletons dropped */
int mrt__norm_dims(mrt_ctx *c, int nd, const mrt_int *dim, int *ndo, mrt_int *dimo, mrt_int *n)
{
    int k;
    double prod = 1.0;
    mrt_int p = 1;
    if (nd > MRT_MAXND) {
        for (k = MRT_MAXND; k < nd; k++) {
            if (dim[k] != 1) {
                return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
            }
        }
        nd = MRT_MAXND;
    }
    for (k = 0; k < MRT_MAXND; k++) {
        dimo[k] = 1;
    }
    for (k = 0; k < nd; k++) {
        dimo[k] = dim[k] < 0 ? 0 : dim[k];
    }
    if (nd < 2) {
        if (nd == 1) {
            dimo[1] = 1;
        } else {
            dimo[0] = 0;
            dimo[1] = 0;
        }
        nd = 2;
    }
    while (nd > 2 && dimo[nd - 1] == 1) {
        nd--;
    }
    for (k = 0; k < nd; k++) {
        prod *= (double)dimo[k];
        p *= dimo[k];
    }
    if (prod > (double)MRT_MAXNUMEL) {
        return mrt_error(c, "MATLAB:pmaxsize", "Requested array exceeds the maximum possible variable size.");
    }
    *ndo = nd;
    *n = p;
    return 0;
}

mrt_val *mrt_new(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim)
{
    mrt_val *v;
    size_t es, bytes;
    int ndo;
    mrt_int d[MRT_MAXND], n;
    if (mrt__norm_dims(c, nd, dim, &ndo, d, &n)) {
        return NULL;
    }
    v = (mrt_val *)calloc(1, sizeof(mrt_val));
    if (!v) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    v->refs = 1;
    v->cls = cls;
    v->cplx = (cls == MRT_DOUBLE) ? (cplx != 0) : 0;
    v->nd = ndo;
    v->n = n;
    memcpy(v->dim, d, sizeof(d));
    if (cls == MRT_FUNC) {
        v->data = calloc(1, sizeof(mrt_fhandle));
        if (!v->data) {
            free(v);
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        return v;
    }
    if (cls == MRT_STRUCT) {
        return v;   /* mrt_new_struct allocates the field storage */
    }
    es = elem_size(cls, v->cplx);
    bytes = (size_t)(n > 0 ? n : 1) * es;
    v->data = calloc(1, bytes);
    if (!v->data) {
        free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    return v;
}

mrt_val *mrt_new2(mrt_ctx *c, mrt_cls cls, int cplx, mrt_int m, mrt_int n)
{
    mrt_int d[2];
    d[0] = m;
    d[1] = n;
    return mrt_new(c, cls, cplx, 2, d);
}

mrt_val *mrt_scalar(mrt_ctx *c, double x)
{
    mrt_val *v = mrt_new2(c, MRT_DOUBLE, 0, 1, 1);
    if (v) {
        mrt_re(v)[0] = x;
    }
    return v;
}

mrt_val *mrt_cscalar(mrt_ctx *c, double re, double im)
{
    mrt_val *v = mrt_new2(c, MRT_DOUBLE, 1, 1, 1);
    if (v) {
        mrt_cx(v)[0] = re;
        mrt_cx(v)[1] = im;
    }
    return v;
}

mrt_val *mrt_bool_scalar(mrt_ctx *c, int b)
{
    mrt_val *v = mrt_new2(c, MRT_LOGICAL, 0, 1, 1);
    if (v) {
        mrt_lg(v)[0] = (mrt_bool)(b != 0);
    }
    return v;
}

mrt_val *mrt_str(mrt_ctx *c, const char *s)
{
    size_t n = strlen(s), k;
    mrt_val *v = n ? mrt_new2(c, MRT_CHAR, 0, 1, (mrt_int)n) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
    if (v) {
        for (k = 0; k < n; k++) {
            mrt_ch(v)[k] = (mrt_char)(unsigned char)s[k];
        }
    }
    return v;
}

static char *dup_str(const char *s)
{
    size_t n = strlen(s);
    char *d = (char *)malloc(n + 1);
    if (d) {
        memcpy(d, s, n + 1);
    }
    return d;
}

mrt_val *mrt_new_struct(mrt_ctx *c, int nd, const mrt_int *dim, int nf, const char *const *names)
{
    int j;
    mrt_val *v = mrt_new(c, MRT_STRUCT, 0, nd, dim);
    if (!v) {
        return NULL;
    }
    v->nf = nf;
    v->fn = (char **)calloc((size_t)(nf > 0 ? nf : 1), sizeof(char *));
    v->data = calloc((size_t)(v->n * nf > 0 ? v->n * nf : 1), sizeof(mrt_val *));
    if (!v->fn || !v->data) {
        mrt_free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    for (j = 0; j < nf; j++) {
        v->fn[j] = dup_str(names[j]);
        if (!v->fn[j]) {
            mrt_free(v);
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
    }
    return v;
}

mrt_val *mrt_new_func(mrt_ctx *c, const char *name)
{
    mrt_val *v = mrt_new2(c, MRT_FUNC, 0, 1, 1);
    mrt_fhandle *h;
    if (!v) {
        return NULL;
    }
    h = (mrt_fhandle *)v->data;
    h->name = dup_str(name);
    h->fn = mrt_lookup(name);
    if (!h->name) {
        mrt_free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    return v;
}

mrt_val *mrt_ref(mrt_val *v)
{
    if (v && v->refs > 0) {
        v->refs++;
    }
    return v;
}

void mrt_make_immortal(mrt_val *v)
{
    if (v) {
        v->refs = -1;
    }
}

static void free_contents(mrt_val *v)
{
    mrt_int k;
    if (v->cls == MRT_CELL && v->data) {
        mrt_val **p = (mrt_val **)v->data;
        for (k = 0; k < v->n; k++) {
            mrt_free(p[k]);
        }
    } else if (v->cls == MRT_STRUCT) {
        if (v->data) {
            mrt_val **p = (mrt_val **)v->data;
            for (k = 0; k < v->n * v->nf; k++) {
                mrt_free(p[k]);
            }
        }
        if (v->fn) {
            int j;
            for (j = 0; j < v->nf; j++) {
                free(v->fn[j]);
            }
            free(v->fn);
        }
    } else if (v->cls == MRT_FUNC && v->data) {
        mrt_fhandle *h = (mrt_fhandle *)v->data;
        int j;
        free(h->name);
        for (j = 0; j < h->ncap; j++) {
            mrt_free(h->cap[j]);
        }
        free(h->cap);
    }
    free(v->data);
}

void mrt_free(mrt_val *v)
{
    if (!v || v->refs < 0) {
        return;
    }
    if (--v->refs > 0) {
        return;
    }
    free_contents(v);
    free(v);
}

mrt_val *mrt_copy(mrt_ctx *c, const mrt_val *v)
{
    mrt_val *w;
    mrt_int k;
    if (v->cls == MRT_STRUCT) {
        w = mrt_new_struct(c, v->nd, v->dim, v->nf, (const char *const *)v->fn);
        if (!w) {
            return NULL;
        }
        for (k = 0; k < v->n * v->nf; k++) {
            ((mrt_val **)w->data)[k] = mrt_ref(((mrt_val **)v->data)[k]);
        }
        return w;
    }
    if (v->cls == MRT_FUNC) {
        const mrt_fhandle *h = (const mrt_fhandle *)v->data;
        mrt_fhandle *g;
        int j;
        w = mrt_new_func(c, h->name);
        if (!w) {
            return NULL;
        }
        g = (mrt_fhandle *)w->data;
        g->fn = h->fn;
        g->anon = h->anon;
        if (h->ncap) {
            g->cap = (mrt_val **)calloc((size_t)h->ncap, sizeof(mrt_val *));
            if (!g->cap) {
                mrt_free(w);
                mrt_error(c, "MATLAB:nomem", "Out of memory.");
                return NULL;
            }
            g->ncap = h->ncap;
            for (j = 0; j < h->ncap; j++) {
                g->cap[j] = mrt_ref(h->cap[j]);
            }
        }
        return w;
    }
    w = mrt_new(c, v->cls, v->cplx, v->nd, v->dim);
    if (!w) {
        return NULL;
    }
    if (v->cls == MRT_CELL) {
        for (k = 0; k < v->n; k++) {
            ((mrt_val **)w->data)[k] = mrt_ref(((mrt_val **)v->data)[k]);
        }
    } else if (v->n > 0) {
        memcpy(w->data, v->data, (size_t)v->n * elem_size(v->cls, v->cplx));
    }
    return w;
}

int mrt_unshare(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    if ((*v)->refs == 1) {
        return 0;
    }
    w = mrt_copy(c, *v);
    if (!w) {
        return MRT_ERR;
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

/* ---- access ---------------------------------------------------------------- */
double *mrt_re(const mrt_val *v) { return (double *)v->data; }
double *mrt_cx(const mrt_val *v) { return (double *)v->data; }
mrt_bool *mrt_lg(const mrt_val *v) { return (mrt_bool *)v->data; }
mrt_char *mrt_ch(const mrt_val *v) { return (mrt_char *)v->data; }
mrt_val **mrt_cells(const mrt_val *v) { return (mrt_val **)v->data; }

int mrt_is_empty(const mrt_val *v) { return v->n == 0; }
int mrt_is_scalar(const mrt_val *v) { return v->n == 1; }

int mrt_is_vector(const mrt_val *v)
{
    return v->nd == 2 && (v->dim[0] == 1 || v->dim[1] == 1);
}

int mrt_same_size(const mrt_val *a, const mrt_val *b)
{
    int k;
    if (a->nd != b->nd) {
        return 0;
    }
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != b->dim[k]) {
            return 0;
        }
    }
    return 1;
}

mrt_int mrt_rows(const mrt_val *v) { return v->dim[0]; }

mrt_int mrt_cols(const mrt_val *v)
{
    return v->dim[0] ? v->n / v->dim[0] : mrt__prod(v->dim + 1, v->nd - 1);
}

mrt_int mrt__prod(const mrt_int *d, int n)
{
    mrt_int p = 1;
    int k;
    for (k = 0; k < n; k++) {
        p *= d[k];
    }
    return p;
}

const char *mrt_class_name(const mrt_val *v)
{
    switch (v->cls) {
    case MRT_DOUBLE: return "double";
    case MRT_LOGICAL: return "logical";
    case MRT_CHAR: return "char";
    case MRT_CELL: return "cell";
    case MRT_STRUCT: return "struct";
    case MRT_FUNC: return "function_handle";
    }
    return "";
}

int mrt_is_numeric(const mrt_val *v) { return v->cls == MRT_DOUBLE; }
int mrt_is_real(const mrt_val *v) { return !v->cplx; }

int mrt_clean_complex(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    mrt_int k;
    const double *z;
    if ((*v)->cls != MRT_DOUBLE || !(*v)->cplx) {
        return 0;
    }
    z = mrt_cx(*v);
    for (k = 0; k < (*v)->n; k++) {
        if (z[2 * k + 1] != 0.0) {
            return 0;
        }
    }
    w = mrt_new(c, MRT_DOUBLE, 0, (*v)->nd, (*v)->dim);
    if (!w) {
        return MRT_ERR;
    }
    for (k = 0; k < w->n; k++) {
        mrt_re(w)[k] = z[2 * k];
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

int mrt_to_complex(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    mrt_int k;
    if ((*v)->cplx) {
        return 0;
    }
    w = mrt_new(c, MRT_DOUBLE, 1, (*v)->nd, (*v)->dim);
    if (!w) {
        return MRT_ERR;
    }
    for (k = 0; k < w->n; k++) {
        mrt_cx(w)[2 * k] = mrt__getd(*v, k);
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

/* element k of a double/logical/char value as a double (real part) */
double mrt__getd(const mrt_val *v, mrt_int k)
{
    switch (v->cls) {
    case MRT_DOUBLE:
        return v->cplx ? mrt_cx(v)[2 * k] : mrt_re(v)[k];
    case MRT_LOGICAL:
        return (double)mrt_lg(v)[k];
    case MRT_CHAR:
        return (double)mrt_ch(v)[k];
    default:
        return 0.0;
    }
}

double mrt__geti(const mrt_val *v, mrt_int k)
{
    return (v->cls == MRT_DOUBLE && v->cplx) ? mrt_cx(v)[2 * k + 1] : 0.0;
}

int mrt_get_double(mrt_ctx *c, const mrt_val *v, double *x)
{
    if ((v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) || v->n < 1) {
        return mrt_error(c, "mrt:notScalar", "Expected a numeric scalar.");
    }
    *x = mrt__getd(v, 0);
    return 0;
}

int mrt_get_string(mrt_ctx *c, const mrt_val *v, char *buf, size_t size)
{
    mrt_int k;
    if (v->cls != MRT_CHAR || (v->n > 0 && v->dim[0] != 1) || (size_t)v->n >= size) {
        return mrt_error(c, "mrt:notString", "Expected a character vector.");
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        buf[k] = (char)(ch < 128 ? ch : '?');
    }
    buf[v->n] = '\0';
    return 0;
}

int mrt_is_string(const mrt_val *v, const char *s)
{
    mrt_int k, n = (mrt_int)strlen(s);
    if (v->cls != MRT_CHAR || v->n != n || (n > 0 && v->dim[0] != 1)) {
        return 0;
    }
    for (k = 0; k < n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch >= 128 || tolower((int)ch) != tolower((unsigned char)s[k])) {
            return 0;
        }
    }
    return 1;
}
