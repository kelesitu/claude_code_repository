/*
 * mrt_sort.c - sorting and set functions: sort, sortrows, issorted, unique,
 * ismember, intersect, union, setdiff, setxor.
 *
 * Every sort is stable (equal keys keep their original order, also when
 * descending). Order rules measured against MATLAB:
 *  - real: NaN last ascending, first descending; 0 and -0 are equal;
 *  - complex: abs, then the phase angle. Ascending counts an imaginary part
 *    of -0 as +0 (-1-0i ties with -1+0i), descending uses atan2 as is
 *    (-1-0i has angle -pi and comes last among values of modulus 1);
 *    two values of infinite modulus are ordered by their real parts
 *    (0+Inf*i before Inf-1i); a value with a NaN part counts as NaN;
 *  - 'ComparisonMethod','real': real part, then imaginary part;
 *  - cell arrays of character vectors: by character codes, a prefix first.
 * The set functions treat each NaN as a distinct value and return the first
 * occurrence (lowest index) unless 'last' is asked for.
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int num_like(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int undefined_for(mrt_ctx *c, const char *fn, const mrt_val *x)
{
    return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.", fn,
                     mrt_class_name(x));
}

static int nomem(mrt_ctx *c)
{
    return mrt_error(c, "MATLAB:nomem", "Out of memory.");
}

static mrt_z zget(const mrt_val *x, mrt_int k)
{
    return mrt_z_make(mrt__getd(x, k), mrt__geti(x, k));
}

static int zisnan(mrt_z v)
{
    return isnan(v.re) || isnan(v.im);
}

static int is_row(const mrt_val *x)
{
    return x->nd == 2 && x->dim[0] == 1;
}

static int imag_all_zero(const mrt_val *x)
{
    mrt_int k;
    if (!x->cplx) {
        return 1;
    }
    for (k = 0; k < x->n; k++) {
        if (mrt_cx(x)[2 * k + 1] != 0.0) {
            return 0;
        }
    }
    return 1;
}

/* ---- the complex order (shared with mrt_reduce.c) ---------------------------------------- */
/* > 0 when a is larger; raw: descending order's angle (atan2 as is), else -0 imag counts as +0 */
int mrt__zcmp(mrt_z a, mrt_z b, int cplx, int raw)
{
    double fa, fb;
    if (!cplx) {
        return a.re > b.re ? 1 : a.re < b.re ? -1 : 0;
    }
    fa = mrt_fd_hypot(a.re, a.im);
    fb = mrt_fd_hypot(b.re, b.im);
    if (fa != fb) {
        return fa > fb ? 1 : -1;
    }
    if (isinf(fa) && a.re != b.re) {
        return a.re > b.re ? 1 : -1;
    }
    if (raw) {
        fa = mrt_fd_atan2(a.im, a.re);
        fb = mrt_fd_atan2(b.im, b.re);
    } else {
        fa = mrt_fd_atan2(a.im == 0.0 ? 0.0 : a.im, a.re);
        fb = mrt_fd_atan2(b.im == 0.0 ? 0.0 : b.im, b.re);
    }
    return fa > fb ? 1 : fa < fb ? -1 : 0;
}

/* ---- stable merge sort of indices -------------------------------------------------------- */
typedef int (*lessfn)(const void *ctx, mrt_int a, mrt_int b);

static int msort(mrt_ctx *c, mrt_int *idx, mrt_int n, lessfn less, const void *ctx)
{
    mrt_int *tmp, w, lo;
    if (n < 2) {
        return 0;
    }
    tmp = (mrt_int *)malloc((size_t)n * sizeof(mrt_int));
    if (!tmp) {
        return nomem(c);
    }
    /* insertion sort of runs of 8, then merges */
    for (lo = 0; lo < n; lo += 8) {
        mrt_int hi = lo + 8 < n ? lo + 8 : n, k, j;
        for (k = lo + 1; k < hi; k++) {
            mrt_int v = idx[k];
            for (j = k; j > lo && less(ctx, v, idx[j - 1]); j--) {
                idx[j] = idx[j - 1];
            }
            idx[j] = v;
        }
    }
    for (w = 8; w < n; w *= 2) {
        for (lo = 0; lo < n; lo += 2 * w) {
            mrt_int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
            mrt_int p = lo, r = mid, t = lo;
            while (p < mid && r < hi) {
                tmp[t++] = less(ctx, idx[r], idx[p]) ? idx[r++] : idx[p++];
            }
            while (p < mid) {
                tmp[t++] = idx[p++];
            }
            while (r < hi) {
                tmp[t++] = idx[r++];
            }
        }
        memcpy(idx, tmp, (size_t)n * sizeof(mrt_int));
    }
    free(tmp);
    return 0;
}

/* ---- keys: numbers, strings or matrix rows ----------------------------------------------- */
enum { K_NUM, K_STR, K_ROW };
enum { M_AUTO, M_REAL, M_ABS };

typedef struct {
    int kind;
    int desc;          /* K_NUM / K_STR: descending */
    int cplx;          /* compare numbers as complex (abs / angle) */
    int method;        /* M_REAL: real part then imaginary part */
    /* K_NUM */
    mrt_z *v;
    /* K_STR: character vectors */
    const mrt_val **s;
    /* K_ROW: rows of m[0] (indices < split) and m[1] (the rest) */
    const mrt_val *m[2];
    mrt_int split;
    int ncol;
    const int *cols;   /* signed 1-based column numbers: < 0 descending */
} keys;

static mrt_z key_rowel(const keys *k, mrt_int r, int col)
{
    const mrt_val *m = r < k->split ? k->m[0] : k->m[1];
    mrt_int rr = r < k->split ? r : r - k->split;
    return zget(m, rr + (mrt_int)col * m->dim[0]);
}

/* -1: a first, 1: b first, 0: tie, for two non-NaN numbers */
static int numcmp(const keys *k, mrt_z u, mrt_z w, int desc)
{
    int s;
    if (k->method == M_REAL) {
        s = u.re > w.re ? 1 : u.re < w.re ? -1 : 0;
        if (s == 0 && k->cplx) {
            s = u.im > w.im ? 1 : u.im < w.im ? -1 : 0;
        }
    } else {
        s = mrt__zcmp(u, w, 1, desc);
    }
    return desc ? -s : s;
}

static int strcmp16(const mrt_val *a, const mrt_val *b)
{
    mrt_int n = a->n < b->n ? a->n : b->n, j;
    const mrt_char *p = mrt_ch(a), *q = mrt_ch(b);
    for (j = 0; j < n; j++) {
        if (p[j] != q[j]) {
            return p[j] < q[j] ? -1 : 1;
        }
    }
    return a->n < b->n ? -1 : a->n > b->n ? 1 : 0;
}

static int key_cmp(const keys *k, mrt_int a, mrt_int b)
{
    if (k->kind == K_NUM) {
        mrt_z u = k->v[a], w = k->v[b];
        int un = zisnan(u), wn = zisnan(w);
        if (un || wn) {
            if (un && wn) {
                return 0;
            }
            return k->desc ? (un ? -1 : 1) : (un ? 1 : -1);
        }
        return numcmp(k, u, w, k->desc);
    }
    if (k->kind == K_STR) {
        int s = strcmp16(k->s[a], k->s[b]);
        return k->desc ? -s : s;
    }
    {
        int j;
        for (j = 0; j < k->ncol; j++) {
            int col = k->cols[j], desc = col < 0, s;
            mrt_z u = key_rowel(k, a, (col < 0 ? -col : col) - 1), w = key_rowel(k, b, (col < 0 ? -col : col) - 1);
            int un = zisnan(u), wn = zisnan(w);
            if (un || wn) {
                if (un && wn) {
                    continue;
                }
                return desc ? (un ? -1 : 1) : (un ? 1 : -1);
            }
            s = numcmp(k, u, w, desc);
            if (s) {
                return s;
            }
        }
        return 0;
    }
}

static int key_less(const void *ctx, mrt_int a, mrt_int b)
{
    return key_cmp((const keys *)ctx, a, b) < 0;
}

/* msort with key_less, the comparison inlined for real numeric keys (the
 * same merge sort, so the same order) */
#define RL_ASC(a, b) (isnan(v[a].re) ? 0 : (isnan(v[b].re) ? 1 : v[a].re < v[b].re))
#define RL_DESC(a, b) (isnan(v[a].re) ? !isnan(v[b].re) : (isnan(v[b].re) ? 0 : v[a].re > v[b].re))
#define MSORT_BODY(LESS)                                                                     \
    for (lo = 0; lo < n; lo += 8) {                                                          \
        mrt_int hi = lo + 8 < n ? lo + 8 : n, k, j;                                          \
        for (k = lo + 1; k < hi; k++) {                                                      \
            mrt_int u = idx[k];                                                              \
            for (j = k; j > lo && LESS(u, idx[j - 1]); j--) {                                \
                idx[j] = idx[j - 1];                                                         \
            }                                                                                \
            idx[j] = u;                                                                      \
        }                                                                                    \
    }                                                                                        \
    for (w = 8; w < n; w *= 2) {                                                             \
        for (lo = 0; lo < n; lo += 2 * w) {                                                  \
            mrt_int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;     \
            mrt_int p = lo, r = mid, t = lo;                                                 \
            while (p < mid && r < hi) {                                                      \
                tmp[t++] = LESS(idx[r], idx[p]) ? idx[r++] : idx[p++];                       \
            }                                                                                \
            while (p < mid) {                                                                \
                tmp[t++] = idx[p++];                                                         \
            }                                                                                \
            while (r < hi) {                                                                 \
                tmp[t++] = idx[r++];                                                         \
            }                                                                                \
        }                                                                                    \
        memcpy(idx, tmp, (size_t)n * sizeof(mrt_int));                                      \
    }

static int ksort(mrt_ctx *c, mrt_int *idx, mrt_int n, const keys *k)
{
    const mrt_z *v = k->v;
    mrt_int *tmp, w, lo;
    if (k->kind != K_NUM || k->method != M_REAL || k->cplx) {
        return msort(c, idx, n, key_less, k);
    }
    if (n < 2) {
        return 0;
    }
    tmp = (mrt_int *)malloc((size_t)n * sizeof(mrt_int));
    if (!tmp) {
        return nomem(c);
    }
    if (k->desc) {
        MSORT_BODY(RL_DESC)
    } else {
        MSORT_BODY(RL_ASC)
    }
    free(tmp);
    return 0;
}
#undef MSORT_BODY

/* equal values (NaN never equals anything) */
static int key_equal(const keys *k, mrt_int a, mrt_int b)
{
    if (k->kind == K_NUM) {
        return k->v[a].re == k->v[b].re && k->v[a].im == k->v[b].im;
    }
    if (k->kind == K_STR) {
        return k->s[a]->n == k->s[b]->n && strcmp16(k->s[a], k->s[b]) == 0;
    }
    {
        int j;
        for (j = 0; j < k->ncol; j++) {
            int col = (k->cols[j] < 0 ? -k->cols[j] : k->cols[j]) - 1;
            mrt_z u = key_rowel(k, a, col), w = key_rowel(k, b, col);
            if (!(u.re == w.re && u.im == w.im)) {
                return 0;
            }
        }
        return 1;
    }
}

/* cell array of character vectors? */
static int is_cellstr(const mrt_val *x)
{
    mrt_int k;
    if (x->cls != MRT_CELL) {
        return 0;
    }
    for (k = 0; k < x->n; k++) {
        const mrt_val *e = mrt_cells(x)[k];
        if (e->cls != MRT_CHAR || !(e->n == 0 || (e->nd == 2 && e->dim[0] == 1))) {
            return 0;
        }
    }
    return 1;
}

/* 'ComparisonMethod': 'real' compares real then imaginary parts, 'abs' (the default for complex
 * values) abs then angle; real values default to their natural order */
static void set_method(keys *k, int cplx, int method)
{
    if (method == M_REAL || (method == M_AUTO && !cplx)) {
        k->method = M_REAL;
        k->cplx = cplx;
    } else {
        k->method = M_ABS;
        k->cplx = 1;
    }
}

/* ---- sort ------------------------------------------------------------------------------ */
static int dir_word(const mrt_val *v, int *desc)
{
    if (mrt_is_string(v, "ascend")) {
        *desc = 0;
        return 1;
    }
    if (mrt_is_string(v, "descend")) {
        *desc = 1;
        return 1;
    }
    return 0;
}

static int method_word(mrt_ctx *c, const mrt_val *v, int *method)
{
    if (mrt_is_string(v, "auto")) {
        *method = M_AUTO;
    } else if (mrt_is_string(v, "real")) {
        *method = M_REAL;
    } else if (mrt_is_string(v, "abs")) {
        *method = M_ABS;
    } else {
        return mrt_error(c, "MATLAB:sort:InvalidComparisonMethod",
                         "Comparison method must be 'auto', 'real', or 'abs'.");
    }
    return 0;
}

static int sort_dim(const mrt_val *x)
{
    int k;
    for (k = 0; k < x->nd; k++) {
        if (x->dim[k] != 1) {
            return k;
        }
    }
    return 0;
}

static int dim_arg(mrt_ctx *c, const mrt_val *d, int *dim)
{
    double x;
    if (!mrt__is_intscalar(d) || (x = mrt__getd(d, 0)) < 1) {
        return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                         "Dimension argument must be a positive integer scalar within indexing range.");
    }
    *dim = x > 64 ? 64 : (int)x - 1;
    return 0;
}

/* the order of key_cmp for real doubles: u before w */
static int dless(double u, double w, int desc)
{
    int un = isnan(u), wn = isnan(w);
    if (un || wn) {
        return desc ? un && !wn : wn && !un;
    }
    return desc ? u > w : u < w;
}

/* sort of a real double vector of at most 64 elements: the same stable
   order as msort (insertion sort, no work arrays) */
static int sort_small(mrt_ctx *c, int nout, mrt_val **out, const mrt_val *x, mrt_int len, int desc)
{
    mrt_int idx[64], k, j;
    const double *p = (const double *)x->data;
    mrt_val *y, *ix = NULL;
    for (k = 0; k < len; k++) {
        for (j = k; j > 0 && dless(p[k], p[idx[j - 1]], desc); j--) {
            idx[j] = idx[j - 1];
        }
        idx[j] = k;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    if (nout > 1) {
        ix = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    }
    if (!y || (nout > 1 && !ix)) {
        mrt_free(y);
        mrt_free(ix);
        return MRT_ERR;
    }
    for (k = 0; k < len; k++) {
        mrt_re(y)[k] = p[idx[k]];
        if (ix) {
            mrt_re(ix)[k] = (double)(idx[k] + 1);
        }
    }
    out[0] = y;
    if (nout > 1) {
        out[1] = ix;
    }
    return 0;
}

int mrt_bi_sort(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    int dim = -1, desc = 0, method = M_AUTO, k, cplx;
    mrt_int inner = 1, len, outer = 1, i, q, j, *idx = NULL;
    mrt_val *y = NULL, *ix = NULL;
    keys kk;
    MRT_ARGS(1, 5, 2);
    x = in[0];
    if (x->cls == MRT_CELL) {
        if (nin > 1) {
            return mrt_error(c, "MATLAB:sort:TooManyInputs", "Only one input argument is supported for cell arrays.");
        }
        if (!is_cellstr(x)) {
            return mrt_error(c, "MATLAB:sort:InputType", "Only cell arrays of character vectors are supported.");
        }
    } else if (!num_like(x)) {
        return undefined_for(c, "sort", x);
    }
    for (k = 1; k < nin; k++) {
        const mrt_val *a = in[k];
        if (a->cls != MRT_CHAR) {
            if (k != 1) {
                return mrt_error(c, "MATLAB:sort:sortDirection", "Sorting direction must be 'ascend' or 'descend'.");
            }
            if (dim_arg(c, a, &dim)) {
                return MRT_ERR;
            }
        } else if (dir_word(a, &desc)) {
        } else if (mrt_is_string(a, "ComparisonMethod") && k + 1 < nin) {
            if (method_word(c, in[++k], &method)) {
                return MRT_ERR;
            }
        } else {
            return mrt_error(c, "MATLAB:sort:sortDirection", "Sorting direction must be 'ascend' or 'descend'.");
        }
    }
    if (dim < 0) {
        dim = sort_dim(x);
    }
    for (k = 0; k < x->nd; k++) {
        if (k < dim) {
            inner *= x->dim[k];
        } else if (k > dim) {
            outer *= x->dim[k];
        }
    }
    len = dim < x->nd ? x->dim[dim] : 1;
    if (x->cls == MRT_DOUBLE && !x->cplx && method != M_ABS && inner == 1 && outer == 1 && len <= 64) {
        return sort_small(c, nout, out, x, len, desc);
    }
    cplx = x->cplx;
    y = mrt__new_as(c, x, cplx, x->nd, x->dim);
    if (nout > 1) {
        ix = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    }
    memset(&kk, 0, sizeof(kk));
    kk.kind = x->cls == MRT_CELL ? K_STR : K_NUM;
    kk.desc = desc;
    set_method(&kk, cplx, method);
    idx = (mrt_int *)malloc((size_t)(len > 0 ? len : 1) * sizeof(mrt_int));
    if (kk.kind == K_NUM) {
        kk.v = (mrt_z *)malloc((size_t)(len > 0 ? len : 1) * sizeof(mrt_z));
    } else {
        kk.s = (const mrt_val **)malloc((size_t)(len > 0 ? len : 1) * sizeof(mrt_val *));
    }
    if (!y || (nout > 1 && !ix) || !idx || (kk.kind == K_NUM ? !kk.v : !kk.s)) {
        mrt_free(y);
        mrt_free(ix);
        free(idx);
        free(kk.v);
        free((void *)kk.s);
        return nomem(c);
    }
    for (q = 0; q < outer; q++) {
        for (i = 0; i < inner; i++) {
            mrt_int base = i + q * inner * len;
            for (j = 0; j < len; j++) {
                idx[j] = j;
                if (kk.kind == K_NUM) {
                    kk.v[j] = zget(x, base + j * inner);
                } else {
                    kk.s[j] = mrt_cells(x)[base + j * inner];
                }
            }
            if (ksort(c, idx, len, &kk)) {
                mrt_free(y);
                mrt_free(ix);
                free(idx);
                free(kk.v);
                free((void *)kk.s);
                return MRT_ERR;
            }
            for (j = 0; j < len; j++) {
                mrt__elcpy(y, base + j * inner, x, base + idx[j] * inner, 1);
                if (ix) {
                    mrt_re(ix)[base + j * inner] = (double)(idx[j] + 1);
                }
            }
        }
    }
    free(idx);
    free(kk.v);
    free((void *)kk.s);
    out[0] = y;
    if (nout > 1) {
        out[1] = ix;
    }
    return 0;
}

/* ---- sortrows ----------------------------------------------------------------------------- */
/* column list from a numeric vector (signed) or all columns; desc flips them */
static int col_list(mrt_ctx *c, const char *fn, const mrt_val *spec, mrt_int ncol, int desc, int **cols, int *nc)
{
    mrt_int k;
    if (spec && spec->n > 0) {
        *cols = (int *)malloc((size_t)spec->n * sizeof(int));
        if (!*cols) {
            return nomem(c);
        }
        for (k = 0; k < spec->n; k++) {
            double v = mrt__getd(spec, k);
            if (v != floor(v) || v == 0 || fabs(v) > (double)ncol) {
                free(*cols);
                *cols = NULL;
                return mrt_error(c, "MATLAB:sortrows:ColNotIndexVec",
                                 "Column sorting vector must contain integers with absolute value between 1 and the number of columns in the first argument.");
            }
            (*cols)[k] = (int)(desc ? -v : v);
        }
        *nc = (int)spec->n;
    } else {
        *cols = (int *)malloc((size_t)(ncol > 0 ? ncol : 1) * sizeof(int));
        if (!*cols) {
            return nomem(c);
        }
        for (k = 0; k < ncol; k++) {
            (*cols)[k] = (int)(desc ? -(k + 1) : k + 1);
        }
        *nc = (int)ncol;
    }
    (void)fn;
    return 0;
}

/* rows of a 2-D cell array of character vectors, compared column by column */
typedef struct {
    const mrt_val *x;
    const int *cols;
    int ncol;
} cellrows;

static int cellrow_less(const void *ctx, mrt_int a, mrt_int b)
{
    const cellrows *t = (const cellrows *)ctx;
    mrt_int m = t->x->dim[0];
    int j;
    for (j = 0; j < t->ncol; j++) {
        int col = (t->cols[j] < 0 ? -t->cols[j] : t->cols[j]) - 1;
        int s = strcmp16(mrt_cells(t->x)[a + col * m], mrt_cells(t->x)[b + col * m]);
        if (s) {
            return t->cols[j] < 0 ? s > 0 : s < 0;
        }
    }
    return 0;
}

int mrt_bi_sortrows(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x, *spec = NULL;
    int desc = 0, method = M_AUTO, *cols = NULL, nc = 0, k;
    mrt_int m, ncol, r, j, *idx;
    mrt_val *y, *ix = NULL;
    MRT_ARGS(1, 5, 2);
    x = in[0];
    if (x->cls == MRT_CELL ? !is_cellstr(x) : !num_like(x)) {
        return undefined_for(c, "sortrows", x);
    }
    if (x->nd > 2) {
        return mrt_error(c, "MATLAB:sortrows:inputDimensionMismatch", "Input must be a 2-D matrix.");
    }
    for (k = 1; k < nin; k++) {
        const mrt_val *a = in[k];
        if (a->cls != MRT_CHAR) {
            if (k != 1) {
                return mrt_error(c, "MATLAB:sortrows:DIRnotRecognized", "Sorting direction must be 'ascend' or 'descend'.");
            }
            spec = a;
        } else if (dir_word(a, &desc)) {
        } else if (mrt_is_string(a, "ComparisonMethod") && k + 1 < nin) {
            if (method_word(c, in[++k], &method)) {
                return MRT_ERR;
            }
        } else {
            return mrt_error(c, "MATLAB:sortrows:DIRnotRecognized", "Sorting direction must be 'ascend' or 'descend'.");
        }
    }
    m = x->dim[0];
    ncol = x->dim[1];
    if (col_list(c, "sortrows", spec, ncol, desc, &cols, &nc)) {
        return MRT_ERR;
    }
    idx = (mrt_int *)malloc((size_t)(m > 0 ? m : 1) * sizeof(mrt_int));
    y = mrt__new_as(c, x, x->cplx, x->nd, x->dim);
    if (nout > 1) {
        ix = mrt_new2(c, MRT_DOUBLE, 0, m, 1);
    }
    if (!idx || !y || (nout > 1 && !ix)) {
        free(cols);
        free(idx);
        mrt_free(y);
        mrt_free(ix);
        return nomem(c);
    }
    for (r = 0; r < m; r++) {
        idx[r] = r;
    }
    {
        int rc;
        if (x->cls == MRT_CELL) {
            cellrows t;
            t.x = x;
            t.cols = cols;
            t.ncol = nc;
            rc = msort(c, idx, m, cellrow_less, &t);
        } else {
            keys kk;
            memset(&kk, 0, sizeof(kk));
            kk.kind = K_ROW;
            set_method(&kk, x->cplx, method);
            kk.m[0] = x;
            kk.m[1] = x;
            kk.split = m;
            kk.ncol = nc;
            kk.cols = cols;
            rc = ksort(c, idx, m, &kk);
        }
        if (rc) {
            free(cols);
            free(idx);
            mrt_free(y);
            mrt_free(ix);
            return MRT_ERR;
        }
    }
    for (r = 0; r < m; r++) {
        for (j = 0; j < ncol; j++) {
            mrt__elcpy(y, r + j * m, x, idx[r] + j * m, 1);
        }
        if (ix) {
            mrt_re(ix)[r] = (double)(idx[r] + 1);
        }
    }
    free(cols);
    free(idx);
    out[0] = y;
    if (nout > 1) {
        out[1] = ix;
    }
    return 0;
}

/* ---- issorted ---------------------------------------------------------------------------- */
int mrt_bi_issorted(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    int dim = -1, k, mode = 0, rows = 0, ok = 1;   /* mode: 0 ascend 1 descend 2 monotonic; +4 strict */
    mrt_int inner = 1, len, outer = 1, i, q, j;
    keys kk;
    MRT_ARGS(1, 3, 1);
    x = in[0];
    if (x->cls == MRT_CELL ? !is_cellstr(x) : !num_like(x)) {
        return undefined_for(c, "issorted", x);
    }
    for (k = 1; k < nin; k++) {
        const mrt_val *a = in[k];
        if (a->cls != MRT_CHAR) {
            if (dim_arg(c, a, &dim)) {
                return MRT_ERR;
            }
        } else if (mrt_is_string(a, "rows")) {
            rows = 1;
        } else if (mrt_is_string(a, "ascend")) {
            mode = 0;
        } else if (mrt_is_string(a, "descend")) {
            mode = 1;
        } else if (mrt_is_string(a, "monotonic")) {
            mode = 2;
        } else if (mrt_is_string(a, "strictascend")) {
            mode = 4;
        } else if (mrt_is_string(a, "strictdescend")) {
            mode = 5;
        } else if (mrt_is_string(a, "strictmonotonic")) {
            mode = 6;
        } else {
            return mrt_error(c, "MATLAB:issorted:UnknownOption", "Invalid sorting direction.");
        }
    }
    memset(&kk, 0, sizeof(kk));
    if (rows && x->cls != MRT_CELL) {
        int *cols = NULL, nc = 0, pass;
        mrt_int m = x->dim[0];
        if (col_list(c, "issorted", NULL, x->nd > 1 ? x->dim[1] : 1, 0, &cols, &nc)) {
            return MRT_ERR;
        }
        kk.kind = K_ROW;
        set_method(&kk, x->cplx, M_AUTO);
        kk.m[0] = x;
        kk.m[1] = x;
        kk.split = m;
        kk.ncol = nc;
        kk.cols = cols;
        for (pass = 0; pass < 2; pass++) {
            int want = (mode & 3) == 2 ? pass : (mode & 3);
            ok = 1;
            for (j = 0; j + 1 < m && ok; j++) {
                int s = key_cmp(&kk, j, j + 1);
                ok = want ? (mode & 4 ? s > 0 : s >= 0) : (mode & 4 ? s < 0 : s <= 0);
            }
            if (ok || (mode & 3) != 2) {
                break;
            }
        }
        free(cols);
        return mrt__ret(out, mrt_bool_scalar(c, ok));
    }
    if (dim < 0) {
        dim = sort_dim(x);
    }
    for (k = 0; k < x->nd; k++) {
        if (k < dim) {
            inner *= x->dim[k];
        } else if (k > dim) {
            outer *= x->dim[k];
        }
    }
    len = dim < x->nd ? x->dim[dim] : 1;
    kk.kind = x->cls == MRT_CELL ? K_STR : K_NUM;
    set_method(&kk, x->cplx, M_AUTO);
    if (kk.kind == K_NUM) {
        kk.v = (mrt_z *)malloc((size_t)(len > 0 ? len : 1) * sizeof(mrt_z));
    } else {
        kk.s = (const mrt_val **)malloc((size_t)(len > 0 ? len : 1) * sizeof(mrt_val *));
    }
    if (kk.kind == K_NUM ? !kk.v : !kk.s) {
        return nomem(c);
    }
    for (q = 0; q < outer && ok; q++) {
        for (i = 0; i < inner && ok; i++) {
            int pass;
            mrt_int base = i + q * inner * len;
            for (j = 0; j < len; j++) {
                if (kk.kind == K_NUM) {
                    kk.v[j] = zget(x, base + j * inner);
                } else {
                    kk.s[j] = mrt_cells(x)[base + j * inner];
                }
            }
            for (pass = 0; pass < 2; pass++) {
                int want = (mode & 3) == 2 ? pass : (mode & 3);
                kk.desc = want;
                ok = 1;
                for (j = 0; j + 1 < len && ok; j++) {
                    int s = key_cmp(&kk, j, j + 1);
                    ok = (mode & 4) ? s < 0 : s <= 0;
                }
                if (ok || (mode & 3) != 2) {
                    break;
                }
            }
        }
    }
    free(kk.v);
    free((void *)kk.s);
    return mrt__ret(out, mrt_bool_scalar(c, ok));
}

/* ---- shared set machinery -------------------------------------------------------------------- */
/* the elements (or rows) of a and b as one key list: a's first, then b's */
typedef struct {
    keys k;
    mrt_int na, nb;
    const mrt_val *a, *b;     /* sources (cellstr from a char row: the char value itself) */
    int strmode;              /* cells of character vectors */
    int rows;
    mrt_val *own;             /* temporary cell built from a char argument */
    mrt_val *ownb;
    mrt_cls cls;              /* class of the result */
    int cplx;                 /* result has complex storage */
} setin;

static void setin_free(setin *t)
{
    free(t->k.v);
    free((void *)t->k.s);
    free((void *)t->k.cols);
    mrt_free(t->own);
    mrt_free(t->ownb);
}

/* char argument next to a cell: one character vector */
static mrt_val *as_cellstr(mrt_ctx *c, const mrt_val *x)
{
    mrt_val *cell = mrt_new2(c, MRT_CELL, 0, 1, 1);
    if (cell) {
        mrt_cells(cell)[0] = mrt_ref((mrt_val *)x);
    }
    return cell;
}

static int set_prepare(mrt_ctx *c, const char *fn, const mrt_val *a, const mrt_val *b, int rows, setin *t)
{
    mrt_int k, n;
    memset(t, 0, sizeof(*t));
    t->rows = rows;
    if (!b) {
        /* unique: a alone */
        b = mrt_empty();
        if (a->cls == MRT_CELL) {
            t->strmode = 1;
            t->rows = rows = 0;
            t->cls = MRT_CELL;
        } else {
            t->cls = a->cls;
            t->cplx = !imag_all_zero(a);
        }
    } else if (a->cls == MRT_CELL || b->cls == MRT_CELL) {
        if (a->cls == MRT_CHAR) {
            a = t->own = as_cellstr(c, a);
        }
        if (b->cls == MRT_CHAR) {
            b = t->ownb = as_cellstr(c, b);
        }
        if (!a || !b) {
            setin_free(t);
            return MRT_ERR;
        }
        if (!is_cellstr(a) || !is_cellstr(b)) {
            char id[64];
            setin_free(t);
            sprintf(id, "MATLAB:%s:InputClass", fn);
            return mrt_error(c, id, "Input A and input B must be cell arrays of character vectors, unless one is a character vector.");
        }
        t->strmode = 1;
        t->rows = 0;
        t->cls = MRT_CELL;
    } else if (!num_like(a) || !num_like(b)) {
        return undefined_for(c, fn, !num_like(a) ? a : b);
    } else {
        t->cls = (a->cls == b->cls) ? a->cls : MRT_DOUBLE;
        t->cplx = !imag_all_zero(a) || !imag_all_zero(b);
    }
    t->a = a;
    t->b = b;
    if (t->rows) {
        if (a->nd > 2 || b->nd > 2) {
            setin_free(t);
            return mrt_error(c, "MATLAB:ISMEMBER:InputDimensionMismatch", "Inputs must be 2-D.");
        }
        if (b->n > 0 && a->n > 0 && a->dim[1] != b->dim[1]) {
            char id[64];
            setin_free(t);
            sprintf(id, "MATLAB:%s:AandBColnumAgree", fn);
            return mrt_error(c, id, "Inputs A and B must have the same number of columns in the 'rows' case.");
        }
        t->na = a->dim[0];
        t->nb = b->dim[0];
        t->k.kind = K_ROW;
        set_method(&t->k, t->cplx, M_AUTO);
        t->k.m[0] = a;
        t->k.m[1] = b;
        t->k.split = t->na;
        t->k.ncol = (int)(a->n > 0 ? a->dim[1] : b->dim[1]);
        {
            int *cols = (int *)malloc((size_t)(t->k.ncol > 0 ? t->k.ncol : 1) * sizeof(int)), j;
            if (!cols) {
                setin_free(t);
                return nomem(c);
            }
            for (j = 0; j < t->k.ncol; j++) {
                cols[j] = j + 1;
            }
            t->k.cols = cols;
        }
        return 0;
    }
    t->na = a->n;
    t->nb = b->n;
    n = t->na + t->nb;
    if (t->strmode) {
        t->k.kind = K_STR;
        t->k.s = (const mrt_val **)malloc((size_t)(n > 0 ? n : 1) * sizeof(mrt_val *));
        if (!t->k.s) {
            setin_free(t);
            return nomem(c);
        }
        for (k = 0; k < t->na; k++) {
            t->k.s[k] = mrt_cells(a)[k];
        }
        for (k = 0; k < t->nb; k++) {
            t->k.s[t->na + k] = mrt_cells(b)[k];
        }
    } else {
        t->k.kind = K_NUM;
        set_method(&t->k, t->cplx, M_AUTO);
        t->k.v = (mrt_z *)malloc((size_t)(n > 0 ? n : 1) * sizeof(mrt_z));
        if (!t->k.v) {
            setin_free(t);
            return nomem(c);
        }
        for (k = 0; k < t->na; k++) {
            t->k.v[k] = zget(a, k);
            if (!t->cplx) {
                t->k.v[k].im = 0.0;
            }
        }
        for (k = 0; k < t->nb; k++) {
            t->k.v[t->na + k] = zget(b, k);
            if (!t->cplx) {
                t->k.v[t->na + k].im = 0.0;
            }
        }
    }
    return 0;
}

/* groups of equal keys in sorted order over the first n keys */
typedef struct {
    mrt_int first_a, first_b;   /* lowest index from a / from b (b: offset by na), -1 if none */
    mrt_int last_a;
    mrt_int start;              /* position in the sorted list */
} sgroup;

static int set_groups(mrt_ctx *c, setin *t, mrt_int n, mrt_int **sorted, sgroup **grp, mrt_int **gof, mrt_int *ng)
{
    mrt_int *idx, k, g = -1;
    sgroup *gr;
    mrt_int *of;
    idx = (mrt_int *)malloc((size_t)(n > 0 ? n : 1) * sizeof(mrt_int));
    gr = (sgroup *)malloc((size_t)(n > 0 ? n : 1) * sizeof(sgroup));
    of = (mrt_int *)malloc((size_t)(n > 0 ? n : 1) * sizeof(mrt_int));
    if (!idx || !gr || !of) {
        free(idx);
        free(gr);
        free(of);
        return nomem(c);
    }
    for (k = 0; k < n; k++) {
        idx[k] = k;
    }
    if (ksort(c, idx, n, &t->k)) {
        free(idx);
        free(gr);
        free(of);
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        mrt_int e = idx[k];
        if (k == 0 || !key_equal(&t->k, idx[k - 1], e)) {
            g++;
            gr[g].first_a = -1;
            gr[g].first_b = -1;
            gr[g].last_a = -1;
            gr[g].start = k;
        }
        if (e < t->na) {
            if (gr[g].first_a < 0) {
                gr[g].first_a = e;
            }
            gr[g].last_a = e;
        } else if (gr[g].first_b < 0) {
            gr[g].first_b = e;
        }
        of[e] = g;
    }
    *sorted = idx;
    *grp = gr;
    *gof = of;
    *ng = g + 1;
    return 0;
}

/* the result vector (or matrix of rows) holding the keys sel[0..m-1] */
static mrt_val *set_values(mrt_ctx *c, const setin *t, const mrt_int *sel, mrt_int m, int row)
{
    mrt_val *y;
    mrt_int j;
    if (t->rows) {
        mrt_int ncol = t->k.ncol;
        int col;
        y = mrt_new2(c, t->cls, t->cplx, m, ncol);
        if (!y) {
            return NULL;
        }
        for (j = 0; j < m; j++) {
            for (col = 0; col < ncol; col++) {
                mrt_z v = key_rowel(&t->k, sel[j], col);
                mrt_int d = j + (mrt_int)col * m;
                if (t->cls == MRT_LOGICAL) {
                    mrt_lg(y)[d] = (mrt_bool)(v.re != 0.0);
                } else if (t->cls == MRT_CHAR) {
                    mrt_ch(y)[d] = (mrt_char)v.re;
                } else if (t->cplx) {
                    mrt_cx(y)[2 * d] = v.re;
                    mrt_cx(y)[2 * d + 1] = v.im;
                } else {
                    mrt_re(y)[d] = v.re;
                }
            }
        }
    } else {
        y = row ? mrt_new2(c, t->cls, t->cplx, 1, m) : mrt_new2(c, t->cls, t->cplx, m, 1);
        if (!y) {
            return NULL;
        }
        for (j = 0; j < m; j++) {
            mrt_int e = sel[j];
            if (t->strmode) {
                mrt_cells(y)[j] = mrt_ref((mrt_val *)t->k.s[e]);
            } else {
                mrt_z v = t->k.v[e];
                if (t->cls == MRT_LOGICAL) {
                    mrt_lg(y)[j] = (mrt_bool)(v.re != 0.0);
                } else if (t->cls == MRT_CHAR) {
                    mrt_ch(y)[j] = (mrt_char)v.re;
                } else if (t->cplx) {
                    mrt_cx(y)[2 * j] = v.re;
                    mrt_cx(y)[2 * j + 1] = v.im;
                } else {
                    mrt_re(y)[j] = v.re;
                }
            }
        }
    }
    if (y->cplx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

static mrt_val *index_col(mrt_ctx *c, const mrt_int *v, mrt_int m, mrt_int off)
{
    mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, m, 1);
    mrt_int j;
    if (y) {
        for (j = 0; j < m; j++) {
            mrt_re(y)[j] = (double)(v[j] - off + 1);
        }
    }
    return y;
}

/* option words of the set functions */
typedef struct {
    int rows, stable, last;
} setopt;

static int set_flags(mrt_ctx *c, const char *fn, int nin, mrt_val *const *in, int first, setopt *o, int allow_occ)
{
    int k;
    o->rows = 0;
    o->stable = 0;
    o->last = 0;
    for (k = first; k < nin; k++) {
        const mrt_val *v = in[k];
        if (v->cls == MRT_CHAR && mrt_is_string(v, "rows")) {
            o->rows = 1;
        } else if (v->cls == MRT_CHAR && mrt_is_string(v, "stable")) {
            o->stable = 1;
        } else if (v->cls == MRT_CHAR && mrt_is_string(v, "sorted")) {
            o->stable = 0;
        } else if (allow_occ && v->cls == MRT_CHAR && mrt_is_string(v, "first")) {
            o->last = 0;
        } else if (allow_occ && v->cls == MRT_CHAR && mrt_is_string(v, "last")) {
            o->last = 1;
        } else if (v->cls == MRT_CHAR && mrt_is_string(v, "legacy")) {
            return mrt_error(c, "mrt:notImplemented", "The 'legacy' flag is not implemented.");
        } else {
            char id[64];
            sprintf(id, "MATLAB:%s:UnknownInput", fn);
            return mrt_error(c, id, "Unknown input.");
        }
    }
    return 0;
}

/* order of the chosen groups: sorted, or by an index (stable) */
typedef struct {
    const mrt_int *key;
} byidx;

static int byidx_less(const void *ctx, mrt_int a, mrt_int b)
{
    const byidx *t = (const byidx *)ctx;
    return t->key[a] < t->key[b];
}

/* ---- unique ------------------------------------------------------------------------------------ */
int mrt_bi_unique(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    setopt o;
    setin t;
    mrt_int *sorted = NULL, *gof = NULL, ng = 0, g, *rep = NULL, *pos = NULL, *ord = NULL, k, n;
    sgroup *grp = NULL;
    mrt_val *C = NULL, *ia = NULL, *ic = NULL;
    MRT_ARGS(1, 5, 3);
    x = in[0];
    if (set_flags(c, "unique", nin, in, 1, &o, 1)) {
        return MRT_ERR;
    }
    if (x->cls == MRT_CELL) {
        if (!is_cellstr(x)) {
            return mrt_error(c, "MATLAB:UNIQUE:InputClass", "Input A must be a cell array of character vectors.");
        }
        o.rows = 0;
    }
    if (o.rows && x->nd > 2) {
        return mrt_error(c, "MATLAB:UNIQUE:ANotAMatrix", "A must be a 2-D matrix when 'rows' is specified.");
    }
    if (set_prepare(c, "unique", x, NULL, o.rows, &t)) {
        return MRT_ERR;
    }
    n = t.na;
    if (set_groups(c, &t, n, &sorted, &grp, &gof, &ng)) {
        setin_free(&t);
        return MRT_ERR;
    }
    rep = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    pos = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    ord = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    if (!rep || !pos || !ord) {
        free(sorted);
        free(grp);
        free(gof);
        free(rep);
        free(pos);
        free(ord);
        setin_free(&t);
        return nomem(c);
    }
    for (g = 0; g < ng; g++) {
        rep[g] = o.last ? grp[g].last_a : grp[g].first_a;
        ord[g] = g;
    }
    if (o.stable) {
        byidx bi;
        bi.key = rep;
        if (msort(c, ord, ng, byidx_less, &bi)) {
            free(sorted);
            free(grp);
            free(gof);
            free(rep);
            free(pos);
            free(ord);
            setin_free(&t);
            return MRT_ERR;
        }
    }
    for (g = 0; g < ng; g++) {
        pos[ord[g]] = g;
    }
    {
        mrt_int *sel = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
        if (!sel) {
            C = NULL;
        } else {
            for (g = 0; g < ng; g++) {
                sel[g] = rep[ord[g]];
            }
            C = set_values(c, &t, sel, ng, !o.rows && is_row(x));
            if (C && nout > 1) {
                ia = index_col(c, sel, ng, 0);
            }
            free(sel);
        }
    }
    if (C && nout > 2) {
        ic = mrt_new2(c, MRT_DOUBLE, 0, n, 1);
        if (ic) {
            for (k = 0; k < n; k++) {
                mrt_re(ic)[k] = (double)(pos[gof[k]] + 1);
            }
        }
    }
    free(sorted);
    free(grp);
    free(gof);
    free(rep);
    free(pos);
    free(ord);
    setin_free(&t);
    if (!C || (nout > 1 && !ia) || (nout > 2 && !ic)) {
        mrt_free(C);
        mrt_free(ia);
        mrt_free(ic);
        return MRT_ERR;
    }
    out[0] = C;
    if (nout > 1) {
        out[1] = ia;
    }
    if (nout > 2) {
        out[2] = ic;
    }
    return 0;
}

/* ---- ismember --------------------------------------------------------------------------------- */
int mrt_bi_ismember(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a, *s;
    setopt o;
    setin t;
    mrt_int *idx = NULL, k, nq;
    mrt_val *tf = NULL, *loc = NULL;
    MRT_ARGS(2, 3, 2);
    a = in[0];
    s = in[1];
    if (set_flags(c, "ismember", nin, in, 2, &o, 0)) {
        return MRT_ERR;
    }
    if (set_prepare(c, "ismember", a, s, o.rows, &t)) {
        return MRT_ERR;
    }
    idx = (mrt_int *)malloc((size_t)(t.nb > 0 ? t.nb : 1) * sizeof(mrt_int));
    if (!idx) {
        setin_free(&t);
        return nomem(c);
    }
    for (k = 0; k < t.nb; k++) {
        idx[k] = t.na + k;
    }
    if (ksort(c, idx, t.nb, &t.k)) {
        free(idx);
        setin_free(&t);
        return MRT_ERR;
    }
    nq = t.na;
    if (t.rows) {
        tf = mrt_new2(c, MRT_LOGICAL, 0, nq, 1);
        loc = mrt_new2(c, MRT_DOUBLE, 0, nq, 1);
    } else {
        tf = mrt_new(c, MRT_LOGICAL, 0, t.a->nd, t.a->dim);
        loc = mrt_new(c, MRT_DOUBLE, 0, t.a->nd, t.a->dim);
    }
    if (!tf || !loc) {
        free(idx);
        setin_free(&t);
        mrt_free(tf);
        mrt_free(loc);
        return MRT_ERR;
    }
    for (k = 0; k < nq; k++) {
        mrt_int lo = 0, hi = t.nb, found = -1;
        while (lo < hi) {
            mrt_int mid = lo + (hi - lo) / 2;
            if (key_cmp(&t.k, idx[mid], k) < 0) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        for (; lo < t.nb && key_cmp(&t.k, k, idx[lo]) >= 0; lo++) {
            if (key_equal(&t.k, k, idx[lo])) {
                found = idx[lo] - t.na;
                break;
            }
        }
        mrt_lg(tf)[k] = (mrt_bool)(found >= 0);
        mrt_re(loc)[k] = (double)(found + 1);
    }
    free(idx);
    setin_free(&t);
    out[0] = tf;
    if (nout > 1) {
        out[1] = loc;
    } else {
        mrt_free(loc);
    }
    return 0;
}

/* ---- intersect / union / setdiff / setxor -------------------------------------------------- */
enum { S_INTERSECT, S_UNION, S_SETDIFF, S_SETXOR };

static int setop(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int op)
{
    static const char *const names[] = { "intersect", "union", "setdiff", "setxor" };
    const char *fn = names[op];
    const mrt_val *a, *b;
    setopt o;
    setin t;
    mrt_int *sorted = NULL, *gof = NULL, ng = 0, g, m = 0, j, ma = 0, mb = 0;
    mrt_int *selg = NULL, *keyg = NULL, *sel = NULL, *ia = NULL, *ib = NULL;
    sgroup *grp = NULL;
    mrt_val *C = NULL, *IA = NULL, *IB = NULL;
    int row;
    MRT_ARGS(2, 4, op == S_SETDIFF ? 2 : 3);
    a = in[0];
    b = in[1];
    if (set_flags(c, fn, nin, in, 2, &o, 0)) {
        return MRT_ERR;
    }
    if (set_prepare(c, fn, a, b, o.rows, &t)) {
        return MRT_ERR;
    }
    /* a row vector result: setdiff when a is a row, the others when both are */
    row = op == S_SETDIFF ? is_row(t.a) : (is_row(t.a) && is_row(t.b));
    if (set_groups(c, &t, t.na + t.nb, &sorted, &grp, &gof, &ng)) {
        setin_free(&t);
        return MRT_ERR;
    }
    selg = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    keyg = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    sel = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    ia = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    ib = (mrt_int *)malloc((size_t)(ng > 0 ? ng : 1) * sizeof(mrt_int));
    if (!selg || !keyg || !sel || !ia || !ib) {
        free(sorted);
        free(grp);
        free(gof);
        free(selg);
        free(keyg);
        free(sel);
        free(ia);
        free(ib);
        setin_free(&t);
        return nomem(c);
    }
    for (g = 0; g < ng; g++) {
        int ha = grp[g].first_a >= 0, hb = grp[g].first_b >= 0, take;
        switch (op) {
        case S_INTERSECT:
            take = ha && hb;
            break;
        case S_UNION:
            take = 1;
            break;
        case S_SETDIFF:
            take = ha && !hb;
            break;
        default:
            take = ha != hb;
            break;
        }
        if (take) {
            selg[m] = g;
            /* stable order: a's first occurrences, then b's (offset past every a index) */
            keyg[m] = ha ? grp[g].first_a : grp[g].first_b + t.na;
            m++;
        }
    }
    if (o.stable) {
        mrt_int *ord = (mrt_int *)malloc((size_t)(m > 0 ? m : 1) * sizeof(mrt_int)), *tmp;
        byidx bi;
        if (!ord) {
            free(sorted);
            free(grp);
            free(gof);
            free(selg);
            free(keyg);
            free(sel);
            free(ia);
            free(ib);
            setin_free(&t);
            return nomem(c);
        }
        for (j = 0; j < m; j++) {
            ord[j] = j;
        }
        bi.key = keyg;
        msort(c, ord, m, byidx_less, &bi);
        tmp = (mrt_int *)malloc((size_t)(m > 0 ? m : 1) * sizeof(mrt_int));
        if (tmp) {
            for (j = 0; j < m; j++) {
                tmp[j] = selg[ord[j]];
            }
            memcpy(selg, tmp, (size_t)m * sizeof(mrt_int));
            free(tmp);
        }
        free(ord);
    }
    for (j = 0; j < m; j++) {
        sgroup *gr = &grp[selg[j]];
        if (gr->first_a >= 0) {
            sel[j] = gr->first_a;
            ia[ma++] = gr->first_a;
            if (op == S_INTERSECT) {
                ib[mb++] = gr->first_b;
            }
        } else {
            sel[j] = gr->first_b;
            ib[mb++] = gr->first_b;
        }
    }
    C = set_values(c, &t, sel, m, row);
    if (C && nout > 1) {
        IA = index_col(c, ia, ma, 0);
    }
    if (C && nout > 2) {
        IB = index_col(c, ib, mb, t.na);
    }
    free(sorted);
    free(grp);
    free(gof);
    free(selg);
    free(keyg);
    free(sel);
    free(ia);
    free(ib);
    setin_free(&t);
    if (!C || (nout > 1 && !IA) || (nout > 2 && !IB)) {
        mrt_free(C);
        mrt_free(IA);
        mrt_free(IB);
        return MRT_ERR;
    }
    out[0] = C;
    if (nout > 1) {
        out[1] = IA;
    }
    if (nout > 2) {
        out[2] = IB;
    }
    return 0;
}

int mrt_bi_intersect(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return setop(c, nout, out, nin, in, S_INTERSECT);
}

int mrt_bi_union(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return setop(c, nout, out, nin, in, S_UNION);
}

int mrt_bi_setdiff(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return setop(c, nout, out, nin, in, S_SETDIFF);
}

int mrt_bi_setxor(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return setop(c, nout, out, nin, in, S_SETXOR);
}
