/*
 * mrt_index.c - MATLAB indexing: A(I,J,...), A{...} and s.name, as
 * values and as assignment targets (growth, deletion, class rules), and
 * the subsref / subsasgn builtins built on them.
 *
 * Subscripts follow MATLAB: ':' (the char), logical masks (their true
 * positions) or positive integer doubles (chars count as their codes).
 * With fewer subscripts than dimensions the last one runs over the
 * remaining dimensions folded together; extra subscripts must be 1.
 */
#include "mrt_internal.h"

#include <stdlib.h>
#include <string.h>

typedef struct {
    int colon;
    int logical;
    mrt_int n;                 /* number of selected positions (':' -> extent) */
    mrt_int *ix;               /* 0-based positions; NULL for ':' */
    mrt_int top;               /* 1 + largest position, 0 if none */
    int nd;
    mrt_int dim[MRT_MAXND];    /* shape of the subscript */
} sub_t;

static void subs_free(sub_t *s, int ns)
{
    int k;
    for (k = 0; k < ns; k++) {
        free(s[k].ix);
        s[k].ix = NULL;
    }
}

/* shape of find(x) when it finds k elements */
void mrt__find_shape(const mrt_val *x, mrt_int k, mrt_int *d)
{
    if (x->nd == 2 && x->dim[0] == 1 && x->dim[1] != 1) {
        d[0] = 1;
        d[1] = k;
    } else if (x->n == 1 || (x->nd == 2 && x->dim[0] == 0 && x->dim[1] == 0)) {
        d[0] = k ? 1 : 0;
        d[1] = k ? 1 : 0;
    } else {
        d[0] = k;
        d[1] = 1;
    }
}

static int bad_index(mrt_ctx *c, int pos, int ns)
{
    if (ns > 1) {
        return mrt_error(c, "MATLAB:badsubscript",
                         "Index in position %d is invalid. Array indices must be positive integers or logical values.",
                         pos + 1);
    }
    return mrt_error(c, "MATLAB:badsubscript", "Array indices must be positive integers or logical values.");
}

static int sub_make(mrt_ctx *c, const mrt_val *v, int pos, int ns, sub_t *o)
{
    mrt_int k, m = 0;
    memset(o, 0, sizeof(*o));
    if (v->cls == MRT_CHAR && v->n == 1 && mrt_ch(v)[0] == ':') {
        o->colon = 1;
        return 0;
    }
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Function 'subsindex' is not defined for values of class '%s'.", mrt_class_name(v));
    }
    if (v->cls == MRT_LOGICAL) {
        const mrt_bool *b = mrt_lg(v);
        for (k = 0; k < v->n; k++) {
            m += b[k] != 0;
        }
        o->ix = (mrt_int *)malloc((size_t)(m > 0 ? m : 1) * sizeof(mrt_int));
        if (!o->ix) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        m = 0;
        for (k = 0; k < v->n; k++) {
            if (b[k]) {
                o->ix[m++] = k;
                o->top = k + 1;
            }
        }
        o->n = m;
        o->logical = 1;
        o->nd = 2;
        mrt__find_shape(v, m, o->dim);
        return 0;
    }
    o->ix = (mrt_int *)malloc((size_t)(v->n > 0 ? v->n : 1) * sizeof(mrt_int));
    if (!o->ix) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (k = 0; k < v->n; k++) {
        double x = mrt__getd(v, k);
        if (mrt__geti(v, k) != 0.0 || !(x >= 1.0) || x != floor(x) || x > 9007199254740992.0) {
            free(o->ix);
            o->ix = NULL;
            return bad_index(c, pos, ns);
        }
        o->ix[k] = (mrt_int)x - 1;
        if (o->ix[k] + 1 > o->top) {
            o->top = o->ix[k] + 1;
        }
    }
    o->n = v->n;
    o->nd = v->nd;
    memcpy(o->dim, v->dim, sizeof(o->dim));
    return 0;
}

static int subs_make(mrt_ctx *c, int ns, mrt_val *const *s, sub_t *sb)
{
    int k;
    if (ns > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "More than %d subscripts are not supported.", MRT_MAXND);
    }
    for (k = 0; k < ns; k++) {
        if (sub_make(c, s[k], k, ns, &sb[k])) {
            subs_free(sb, k);
            return MRT_ERR;
        }
    }
    return 0;
}

/* sizes the subscripts index: the first ns-1 dimensions, then the rest
   folded together */
static void eff_dims(const mrt_val *a, int ns, mrt_int *e)
{
    int k;
    for (k = 0; k < ns; k++) {
        e[k] = k < a->nd ? a->dim[k] : 1;
    }
    for (k = ns; k < a->nd; k++) {
        e[ns - 1] *= a->dim[k];
    }
}

static int range_error(mrt_ctx *c, const sub_t *s, int pos, int ns, mrt_int ext)
{
    if (ns == 1) {
        if (s->logical) {
            return mrt_error(c, "MATLAB:badsubscript",
                             "The logical indices contain a true value outside of the array bounds.");
        }
        return mrt_error(c, "MATLAB:badsubscript", "Index exceeds the number of array elements (%ld).", (long)ext);
    }
    return mrt_error(c, "MATLAB:badsubscript", "Index in position %d exceeds array bounds (must not exceed %ld).",
                     pos + 1, (long)ext);
}

/* linear positions of the selected elements in column-major order of the
   subscripts; stride[k] is the step of subscript k */
static mrt_int *positions(mrt_ctx *c, int ns, const sub_t *sb, const mrt_int *cnt, const mrt_int *stride,
                          mrt_int total)
{
    mrt_int *p = (mrt_int *)malloc((size_t)(total > 0 ? total : 1) * sizeof(mrt_int));
    mrt_int i[MRT_MAXND], t;
    int k;
    if (!p) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    for (k = 0; k < ns; k++) {
        i[k] = 0;
    }
    for (t = 0; t < total; t++) {
        mrt_int q = 0;
        for (k = 0; k < ns; k++) {
            q += (sb[k].colon ? i[k] : sb[k].ix[i[k]]) * stride[k];
        }
        p[t] = q;
        for (k = 0; k < ns; k++) {
            if (++i[k] < cnt[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return p;
}

static mrt_val *gather(mrt_ctx *c, const mrt_val *a, int nd, const mrt_int *dim, const mrt_int *pos)
{
    mrt_val *y = mrt__new_as(c, a, a->cplx, nd, dim);
    mrt_int t;
    if (!y) {
        return NULL;
    }
    for (t = 0; t < y->n; t++) {
        mrt__elcpy(y, t, a, pos ? pos[t] : t, 1);
    }
    if (y->cplx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

static int is_vec(int nd, const mrt_int *d)
{
    return nd == 2 && (d[0] == 1 || d[1] == 1);
}

/* ---- fast paths: a real double array with one or two scalar / ':' subscripts */
/* subscript v of an extent ext: its 0-based position, -1 for ':', -2 for
   anything else (other classes, out of range: the general code) */
static mrt_int fast_sub(const mrt_val *v, mrt_int ext)
{
    if (v->n != 1) {
        return -2;
    }
    if (v->cls == MRT_CHAR) {
        return mrt_ch(v)[0] == ':' ? -1 : -2;
    }
    if (v->cls == MRT_DOUBLE && !v->cplx) {
        double x = ((const double *)v->data)[0];
        if (x >= 1.0 && x <= (double)ext && x == floor(x)) {
            return (mrt_int)x - 1;
        }
    }
    return -2;
}

/* the extents of a for ns (1 or 2) subscripts */
static void fast_ext(const mrt_val *a, int ns, mrt_int *e0, mrt_int *e1)
{
    int k;
    if (ns == 1) {
        *e0 = a->n;
        *e1 = 1;
        return;
    }
    *e0 = a->dim[0];
    *e1 = 1;
    for (k = 1; k < a->nd; k++) {
        *e1 *= a->dim[k];
    }
}

/* the selected block: first position, count and step; 1 when the general
   code handles it */
static int fast_sel(const mrt_val *a, int ns, mrt_val *const *s, mrt_int *at, mrt_int *cnt, mrt_int *step,
                    int *row)
{
    mrt_int e0, e1, i, j;
    if (ns < 1 || ns > 2 || a->cls != MRT_DOUBLE || a->cplx) {
        return 1;
    }
    fast_ext(a, ns, &e0, &e1);
    i = fast_sub(s[0], e0);
    j = ns == 2 ? fast_sub(s[1], e1) : 0;
    *row = 0;
    if (i == -2 || j == -2 || (ns == 1 && i < 0) || (i < 0 && j < 0)) {
        return 1;
    }
    if (i >= 0 && j >= 0) {
        *at = i + j * e0;
        *cnt = 1;
        *step = 1;
    } else if (i < 0) {
        *at = j * e0;          /* a(:, j) */
        *cnt = e0;
        *step = 1;
    } else {
        *at = i;               /* a(i, :) */
        *cnt = e1;
        *step = e0;
        *row = 1;
    }
    return 0;
}

/* subscript v of extent ext for paren_gather: ':' (*ix NULL, *n ext) or a
   non-empty real double matrix of integers 1..ext (*ix its values); 1 for
   anything else (the general code) */
static int gather_sub(const mrt_val *v, mrt_int ext, const double **ix, mrt_int *n)
{
    mrt_int k;
    if (v->cls == MRT_CHAR && v->n == 1 && mrt_ch(v)[0] == ':') {
        *ix = NULL;
        *n = ext;
        return 0;
    }
    if (v->cls != MRT_DOUBLE || v->cplx || v->n < 1 || v->nd != 2) {
        return 1;
    }
    *ix = (const double *)v->data;
    for (k = 0; k < v->n; k++) {
        double x = (*ix)[k];
        if (!(x >= 1.0 && x <= (double)ext && x == floor(x))) {
            return 1;
        }
    }
    *n = v->n;
    return 0;
}

/* a(I), a(I, J) of a real double array with subscripts of gather_sub
   (index vectors, sort orders, ...): the elements gathered without the
   general code's index lists; 1 when the general code handles it */
static int paren_gather(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out)
{
    const double *i0, *i1 = NULL;
    mrt_int e0, e1, n0, n1 = 1, i, j, d[2];
    const double *p = (const double *)a->data;
    double *q;
    mrt_val *y;
    if (ns < 1 || ns > 2 || a->cls != MRT_DOUBLE || a->cplx) {
        return 1;
    }
    fast_ext(a, ns, &e0, &e1);
    if (gather_sub(s[0], e0, &i0, &n0) || (ns == 2 && gather_sub(s[1], e1, &i1, &n1))) {
        return 1;
    }
    if (ns == 2) {
        d[0] = n0;
        d[1] = n1;
    } else if (!i0) {
        d[0] = a->n;
        d[1] = 1;
    } else if (is_vec(a->nd, a->dim) && a->n != 1 && is_vec(s[0]->nd, s[0]->dim)) {
        d[0] = a->dim[0] == 1 ? 1 : n0;
        d[1] = a->dim[0] == 1 ? n0 : 1;
    } else {
        d[0] = s[0]->dim[0];
        d[1] = s[0]->dim[1];
    }
    y = mrt_new(c, MRT_DOUBLE, 0, 2, d);
    if (!y) {
        return MRT_ERR;
    }
    q = (double *)y->data;
    for (j = 0; j < n1; j++) {
        const double *col = p + (i1 ? (mrt_int)i1[j] - 1 : j) * e0;
        if (i0) {
            for (i = 0; i < n0; i++) {
                q[i] = col[(mrt_int)i0[i] - 1];
            }
        } else if (n0) {
            memcpy(q, col, (size_t)n0 * sizeof(double));
        }
        q += n0;
    }
    *out = y;
    return 0;
}

static int paren_fast(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out)
{
    mrt_int at, cnt, step, k;
    int row;
    mrt_val *y;
    const double *p;
    double *q;
    if (fast_sel(a, ns, s, &at, &cnt, &step, &row)) {
        return paren_gather(c, a, ns, s, out);
    }
    y = row ? mrt_new2(c, MRT_DOUBLE, 0, 1, cnt) : mrt_new2(c, MRT_DOUBLE, 0, cnt, 1);
    if (!y) {
        return MRT_ERR;
    }
    p = (const double *)a->data + at;
    q = (double *)y->data;
    for (k = 0; k < cnt; k++) {
        q[k] = p[k * step];
    }
    *out = y;
    return 0;
}

/* ---- A(subs) ---------------------------------------------------------------- */
int mrt_index_paren(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out)
{
    sub_t sb[MRT_MAXND];
    mrt_int e[MRT_MAXND] = { 0 }, cnt[MRT_MAXND] = { 0 }, stride[MRT_MAXND] = { 0 }, d[MRT_MAXND] = { 0 };
    mrt_int *pos = NULL, total = 1;
    int k, nd = 2;
    *out = NULL;
    if (ns == 0) {
        *out = mrt_ref((mrt_val *)a);
        return 0;
    }
    if (a->cls == MRT_FUNC) {
        return mrt_error(c, "mrt:funcIndex", "Function handles are called, not indexed.");
    }
    if (a->cls == MRT_OBJECT) {
        return mrt__obj_index(c, a, ns, s, out);
    }
    if (ns == 1 && a->nd == 2 && a->dim[1] == 1 && s[0]->cls == MRT_CHAR && s[0]->n == 1 &&
        mrt_ch(s[0])[0] == ':') {
        /* x(:) of a column (or an empty n-by-1): the same value */
        *out = mrt_ref((mrt_val *)a);
        return 0;
    }
    k = paren_fast(c, a, ns, s, out);
    if (k != 1) {
        return k;
    }
    if (subs_make(c, ns, s, sb)) {
        return MRT_ERR;
    }
    if (ns == 1) {
        if (sb[0].colon) {
            d[0] = a->n;
            d[1] = 1;
            *out = gather(c, a, 2, d, NULL);
            return *out ? 0 : MRT_ERR;
        }
        if (sb[0].top > a->n) {
            range_error(c, &sb[0], 0, 1, a->n);
            subs_free(sb, 1);
            return MRT_ERR;
        }
        if (is_vec(a->nd, a->dim) && a->n != 1 && is_vec(sb[0].nd, sb[0].dim)) {
            d[0] = a->dim[0] == 1 ? 1 : sb[0].n;
            d[1] = a->dim[0] == 1 ? sb[0].n : 1;
        } else {
            nd = sb[0].nd;
            memcpy(d, sb[0].dim, sizeof(d));
        }
        *out = gather(c, a, nd, d, sb[0].ix);
        subs_free(sb, 1);
        return *out ? 0 : MRT_ERR;
    }
    eff_dims(a, ns, e);
    for (k = 0; k < ns; k++) {
        if (!sb[k].colon && sb[k].top > e[k]) {
            range_error(c, &sb[k], k, ns, e[k]);
            subs_free(sb, ns);
            return MRT_ERR;
        }
        cnt[k] = sb[k].colon ? e[k] : sb[k].n;
        stride[k] = k ? stride[k - 1] * e[k - 1] : 1;
        total *= cnt[k];
    }
    pos = positions(c, ns, sb, cnt, stride, total);
    if (pos) {
        *out = gather(c, a, ns, cnt, pos);
    }
    free(pos);
    subs_free(sb, ns);
    return *out ? 0 : MRT_ERR;
}

/* ---- class of an assignment ------------------------------------------------- */
/* exact name equality, inline (field names are short; most differ in the
   first characters) */
static int name_eq(const char *a, const char *b)
{
    while (*a && *a == *b) {
        a++;
        b++;
    }
    return *a == *b;
}

static int field_index(const mrt_val *s, const char *name)
{
    int j;
    for (j = 0; j < s->nf; j++) {
        if (name_eq(s->fn[j], name)) {
            return j;
        }
    }
    return -1;
}

int mrt__field_index(const mrt_val *s, const char *name)
{
    return s->cls == MRT_STRUCT ? field_index(s, name) : -1;
}

/* b with its fields in the order of a's (same set required) */
static int struct_like(mrt_ctx *c, const mrt_val *a, const mrt_val *b, mrt_val **out)
{
    int j, same = a->nf == b->nf;
    mrt_val *y;
    mrt_int i;
    *out = NULL;
    for (j = 0; same && j < a->nf; j++) {
        if (field_index(b, a->fn[j]) < 0) {
            same = 0;
        }
    }
    if (!same) {
        return mrt_error(c, "MATLAB:heterogeneousStrucAssignment", "Subscripted assignment between dissimilar structures.");
    }
    for (j = 0; j < a->nf && strcmp(a->fn[j], b->fn[j]) == 0; j++) {
    }
    if (j == a->nf) {
        *out = mrt_ref((mrt_val *)b);
        return 0;
    }
    y = mrt_new_struct(c, b->nd, b->dim, a->nf, (const char *const *)a->fn);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < b->n; i++) {
        for (j = 0; j < a->nf; j++) {
            mrt_val **src = (mrt_val **)b->data + i * b->nf + field_index(b, a->fn[j]);
            ((mrt_val **)y->data)[i * a->nf + j] = mrt_ref(*src);
        }
    }
    *out = y;
    return 0;
}

static int is_e00(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && v->nd == 2 && v->dim[0] == 0 && v->dim[1] == 0;
}

static int class_mismatch(mrt_ctx *c, const mrt_val *A, const mrt_val *b)
{
    if (A->cls == MRT_STRUCT) {
        return mrt_error(c, "MATLAB:invalidConversion", "Assignment between unlike types is not allowed.");
    }
    return mrt_error(c, "MATLAB:invalidConversion", "Conversion to %s from %s is not possible.", mrt_class_name(A),
                     mrt_class_name(b));
}

/* bring *a and b to a common class for a(...) = b: *bb receives b
   converted to the class of *a (which may change: [] takes the class of a
   cell/struct right side, a double array becomes complex). */
static int asgn_classes(mrt_ctx *c, mrt_val **a, const mrt_val *b, mrt_val **bb)
{
    mrt_val *A = *a;
    *bb = NULL;
    if (A->cls == MRT_DOUBLE && A->n == 0 && (b->cls == MRT_CELL || b->cls == MRT_STRUCT || b->cls == MRT_FUNC)) {
        mrt_val *e = mrt__new_as(c, b, 0, A->nd, A->dim);
        if (!e) {
            return MRT_ERR;
        }
        mrt_free(*a);
        *a = A = e;
    }
    if (A->cls == MRT_CELL || A->cls == MRT_STRUCT || A->cls == MRT_FUNC ||
        b->cls == MRT_CELL || b->cls == MRT_STRUCT || b->cls == MRT_FUNC) {
        if (A->cls != b->cls && A->cls != MRT_STRUCT && is_e00(b)) {
            /* a [] value into a cell or handle: the sizes decide (MATLAB's size error) */
            *bb = mrt_ref((mrt_val *)b);
            return 0;
        }
        if (A->cls != b->cls) {
            return class_mismatch(c, A, b);
        }
        if (A->cls == MRT_STRUCT) {
            if (A->n == 0 && A->nf == 0) {
                mrt_val *e = mrt__new_as(c, b, 0, A->nd, A->dim);
                if (!e) {
                    return MRT_ERR;
                }
                mrt_free(*a);
                *a = e;
                *bb = mrt_ref((mrt_val *)b);
                return 0;
            }
            return struct_like(c, A, b, bb);
        }
        if (A->cls == MRT_FUNC) {
            return mrt_error(c, "mrt:funcArray", "Arrays of function handles are not supported.");
        }
        *bb = mrt_ref((mrt_val *)b);
        return 0;
    }
    if ((A->cls == MRT_DOUBLE || A->cls == MRT_SINGLE) && b->cplx && !A->cplx) {
        if (A->cls == MRT_DOUBLE) {
            if (mrt_unshare(c, a) || mrt_to_complex(c, a)) {
                return MRT_ERR;
            }
        } else {
            mrt_val *w;
            if (mrt__convert(c, A, MRT_SINGLE, 1, &w)) {
                return MRT_ERR;
            }
            mrt_free(*a);
            *a = w;
        }
        A = *a;
    }
    if (A->cls == MRT_LOGICAL && b->cls == MRT_CHAR) {
        /* a(...) = 'text' of a logical a: the codes as logicals (MATLAB) */
        mrt_val *y = mrt_new(c, MRT_LOGICAL, 0, b->nd, b->dim);
        mrt_int k;
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < b->n; k++) {
            mrt_lg(y)[k] = (mrt_bool)(mrt_ch(b)[k] != 0);
        }
        *bb = y;
        return 0;
    }
    return mrt__convert(c, b, A->cls, A->cplx, bb);
}

/* the class check of a(...) = b made before the subscripts are checked
   (MATLAB reports a class mismatch first) */
static int asgn_class_check(mrt_ctx *c, const mrt_val *A, const mrt_val *b)
{
    if (A->cls == MRT_DOUBLE && A->n == 0) {
        return 0;
    }
    if ((A->cls == MRT_CELL || A->cls == MRT_STRUCT || A->cls == MRT_FUNC ||
         b->cls == MRT_CELL || b->cls == MRT_STRUCT || b->cls == MRT_FUNC) && A->cls != b->cls &&
        (A->cls == MRT_STRUCT || !is_e00(b))) {
        return class_mismatch(c, A, b);
    }
    return 0;
}

/* copy of a with size nd/dim, the old elements at the same subscripts */
static mrt_val *grow(mrt_ctx *c, const mrt_val *a, int nd, const mrt_int *dim)
{
    mrt_val *y = mrt__new_as(c, a, a->cplx, nd, dim);
    mrt_int i[MRT_MAXND], t, stride[MRT_MAXND];
    int k;
    if (!y || a->n == 0) {
        return y;
    }
    for (k = 0; k < y->nd; k++) {
        stride[k] = k ? stride[k - 1] * y->dim[k - 1] : 1;
        i[k] = 0;
    }
    for (t = 0; t < a->n; t++) {
        mrt_int q = 0;
        for (k = 0; k < a->nd; k++) {
            q += i[k] * stride[k];
        }
        mrt__elcpy(y, q, a, t, 1);
        for (k = 0; k < a->nd; k++) {
            if (++i[k] < a->dim[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return y;
}

static int grow_error(mrt_ctx *c)
{
    return mrt_error(c, "MATLAB:indexed_matrix_cannot_be_resized", "Attempt to grow array along ambiguous dimension.");
}

static int squeeze_dims(int nd, const mrt_int *d, mrt_int *o)
{
    int k, m = 0;
    for (k = 0; k < nd; k++) {
        if (d[k] != 1) {
            o[m++] = d[k];
        }
    }
    return m;
}

/* a(subs) = b (b not the deleting []) */
static int assign(mrt_ctx *c, mrt_val **a, int ns, sub_t *sb, const mrt_val *b0)
{
    mrt_val *b = NULL, *A;
    mrt_int e[MRT_MAXND] = { 0 }, cnt[MRT_MAXND] = { 0 }, top[MRT_MAXND] = { 0 };
    mrt_int stride[MRT_MAXND] = { 0 }, nd2[MRT_MAXND] = { 0 };
    mrt_int *pos = NULL, total = 1, t;
    int k, grows = 0, rc = MRT_ERR;
    if (asgn_classes(c, a, b0, &b)) {
        return MRT_ERR;
    }
    A = *a;
    if (ns == 1) {
        cnt[0] = sb[0].colon ? A->n : sb[0].n;
        top[0] = sb[0].colon ? A->n : sb[0].top;
        if (b->n != 1 && b->n != cnt[0]) {
            mrt_error(c, "MATLAB:matrix:singleSubscriptNumelMismatch",
                      "Unable to perform assignment because the left and right sides have a different number of elements.");
            goto done;
        }
        if (top[0] > A->n) {
            if (A->nd == 2 && A->dim[0] == 0 && A->dim[1] == 0) {
                nd2[0] = 1;
                nd2[1] = top[0];
            } else if (A->nd == 2 && A->dim[0] == 1) {
                nd2[0] = 1;
                nd2[1] = top[0];
            } else if (A->nd == 2 && A->dim[1] == 1) {
                nd2[0] = top[0];
                nd2[1] = 1;
            } else {
                grow_error(c);
                goto done;
            }
            grows = 1;
        }
        if (grows && mrt__grow_lin(a, 2, nd2) == 0) {
            A = *a;
        } else if (grows) {
            mrt_val *g = grow(c, A, 2, nd2);
            if (!g) {
                goto done;
            }
            mrt_free(*a);
            *a = A = g;
        } else if (mrt_unshare(c, a)) {
            goto done;
        }
        A = *a;
        for (t = 0; t < cnt[0]; t++) {
            mrt__elcpy(A, sb[0].colon ? t : sb[0].ix[t], b, b->n == 1 ? 0 : t, 1);
        }
        rc = 0;
        goto done;
    }
    eff_dims(A, ns, e);
    for (k = 0; k < ns; k++) {
        if (sb[k].colon) {
            cnt[k] = e[k];
            if (e[k] == 0 && A->n == 0) {
                cnt[k] = b->n == 1 ? 1 : (k < b->nd ? b->dim[k] : 1);
            }
            top[k] = cnt[k];
        } else {
            cnt[k] = sb[k].n;
            top[k] = sb[k].top;
        }
        total *= cnt[k];
        if (top[k] > e[k]) {
            grows = 1;
        }
    }
    if (b->n != 1) {
        mrt_int q1[MRT_MAXND] = { 0 }, q2[MRT_MAXND] = { 0 };
        int m1 = squeeze_dims(ns, cnt, q1), m2 = squeeze_dims(b->nd, b->dim, q2), same = m1 == m2;
        for (k = 0; same && k < m1; k++) {
            same = q1[k] == q2[k];
        }
        if (!same) {
            char l[256], r[256];
            mrt__size_str(l, sizeof(l), ns, cnt);
            mrt__size_str(r, sizeof(r), b->nd, b->dim);
            mrt_error(c, "MATLAB:subsassigndimmismatch",
                      "Unable to perform assignment because the size of the left side is %s and the size of the right side is %s.",
                      l, r);
            goto done;
        }
    }
    if (grows) {
        int ndn;
        mrt_int dn[MRT_MAXND];
        if (ns < A->nd) {
            if (top[ns - 1] > e[ns - 1]) {
                grow_error(c);
                goto done;
            }
            ndn = A->nd;
            for (k = 0; k < A->nd; k++) {
                dn[k] = A->dim[k];
            }
            for (k = 0; k < ns - 1; k++) {
                if (top[k] > dn[k]) {
                    dn[k] = top[k];
                }
            }
        } else {
            ndn = ns;
            for (k = 0; k < ns; k++) {
                dn[k] = e[k] > top[k] ? e[k] : top[k];
            }
        }
        if (mrt__grow_lin(a, ndn, dn) == 0) {
            A = *a;
        } else {
            mrt_val *g = grow(c, A, ndn, dn);
            if (!g) {
                goto done;
            }
            mrt_free(*a);
            *a = A = g;
        }
        eff_dims(A, ns, e);
    } else if (mrt_unshare(c, a)) {
        goto done;
    }
    A = *a;
    for (k = 0; k < ns; k++) {
        stride[k] = k ? stride[k - 1] * e[k - 1] : 1;
    }
    pos = positions(c, ns, sb, cnt, stride, total);
    if (!pos) {
        goto done;
    }
    for (t = 0; t < total; t++) {
        mrt__elcpy(A, pos[t], b, b->n == 1 ? 0 : t, 1);
    }
    rc = 0;
done:
    free(pos);
    mrt_free(b);
    if (rc == 0 && (*a)->cplx) {
        rc = mrt_clean_complex(c, a);
    }
    return rc;
}

/* a(subs) = [] */
static int delete_elems(mrt_ctx *c, mrt_val **a, int ns, sub_t *sb)
{
    mrt_val *A = *a, *y;
    mrt_int e[MRT_MAXND], d[MRT_MAXND], i, t, m;
    char *del = NULL;
    int k, which = -1, nd;
    if (ns == 1) {
        if (sb[0].colon) {
            d[0] = 0;
            d[1] = 0;
            y = mrt__new_as(c, A, A->cplx, 2, d);
            if (!y) {
                return MRT_ERR;
            }
            mrt_free(*a);
            *a = y;
            return 0;
        }
        if (sb[0].top > A->n) {
            return range_error(c, &sb[0], 0, 1, A->n);
        }
        if (sb[0].n == 0) {
            return 0;
        }
        del = (char *)calloc((size_t)(A->n > 0 ? A->n : 1), 1);
        if (!del) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (t = 0; t < sb[0].n; t++) {
            del[sb[0].ix[t]] = 1;
        }
        for (m = 0, t = 0; t < A->n; t++) {
            m += !del[t];
        }
        if (A->nd == 2 && A->dim[1] == 1 && A->dim[0] != 1) {
            d[0] = m;
            d[1] = 1;
        } else {
            d[0] = 1;
            d[1] = m;
        }
        y = mrt__new_as(c, A, A->cplx, 2, d);
        if (y) {
            for (m = 0, t = 0; t < A->n; t++) {
                if (!del[t]) {
                    mrt__elcpy(y, m++, A, t, 1);
                }
            }
        }
        free(del);
        if (!y) {
            return MRT_ERR;
        }
        mrt_free(*a);
        *a = y;
        return 0;
    }
    eff_dims(A, ns, e);
    for (k = 0; k < ns; k++) {
        int full = sb[k].colon;
        if (!full && sb[k].top <= e[k] && sb[k].n >= e[k]) {
            char *seen = (char *)calloc((size_t)(e[k] > 0 ? e[k] : 1), 1);
            mrt_int cov = 0;
            if (!seen) {
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            for (t = 0; t < sb[k].n; t++) {
                if (!seen[sb[k].ix[t]]) {
                    seen[sb[k].ix[t]] = 1;
                    cov++;
                }
            }
            free(seen);
            full = cov == e[k];
        }
        if (!full) {
            if (which >= 0) {
                return mrt_error(c, "MATLAB:badnullassign", "A null assignment can have only one non-colon index.");
            }
            which = k;
        }
    }
    if (which < 0) {
        for (k = 0; k < ns && sb[k].colon; k++) {
        }
        which = k < ns ? k : 0;
    }
    if (!sb[which].colon && sb[which].top > e[which]) {
        return range_error(c, &sb[which], which, ns, e[which]);
    }
    del = (char *)calloc((size_t)(e[which] > 0 ? e[which] : 1), 1);
    if (!del) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (sb[which].colon) {
        memset(del, 1, (size_t)e[which]);
    } else {
        for (t = 0; t < sb[which].n; t++) {
            del[sb[which].ix[t]] = 1;
        }
    }
    for (m = 0, t = 0; t < e[which]; t++) {
        m += !del[t];
    }
    /* result size: the folded view, or the full dims when nothing folds
       into the reduced dimension */
    if (ns >= A->nd || which == ns - 1) {
        nd = ns;
        for (k = 0; k < ns; k++) {
            d[k] = e[k];
        }
        d[which] = m;
    } else {
        nd = A->nd;
        for (k = 0; k < A->nd; k++) {
            d[k] = A->dim[k];
        }
        d[which] = m;
    }
    y = mrt__new_as(c, A, A->cplx, nd, d);
    if (y) {
        mrt_int below = 1, above = 1, j, q = 0;
        for (k = 0; k < which; k++) {
            below *= e[k];
        }
        for (k = which + 1; k < ns; k++) {
            above *= e[k];
        }
        for (i = 0; i < above; i++) {
            for (j = 0; j < e[which]; j++) {
                if (!del[j]) {
                    mrt__elcpy(y, q, A, (i * e[which] + j) * below, below);
                    q += below;
                }
            }
        }
    }
    free(del);
    if (!y) {
        return MRT_ERR;
    }
    mrt_free(*a);
    *a = y;
    return 0;
}

int mrt_index_paren_asgn(mrt_ctx *c, mrt_val **a, int ns, mrt_val *const *s, const mrt_val *b)
{
    sub_t sb[MRT_MAXND];
    int rc;
    if (ns == 0) {
        return mrt_error(c, "mrt:noSubscripts", "Assignment with no subscripts.");
    }
    if ((*a)->cls == MRT_OBJECT || b->cls == MRT_OBJECT) {
        return mrt_error(c, "ctrl:unsupported", "Indexed assignment of models is not supported.");
    }
    if (b->cls == MRT_DOUBLE && !b->cplx && b->n >= 1) {
        /* a real double scalar or vector into a block of a real double
           array inside its bounds: in place */
        mrt_int at, cnt, step, k;
        int row;
        if (!fast_sel(*a, ns, s, &at, &cnt, &step, &row) &&
            (b->n == 1 || (b->n == cnt && b->nd == 2 && (b->dim[0] == 1 || b->dim[1] == 1)))) {
            const double *p = (const double *)b->data;
            double *q;
            if ((*a)->refs != 1 && mrt_unshare(c, a)) {
                return MRT_ERR;
            }
            q = (double *)(*a)->data + at;
            for (k = 0; k < cnt; k++) {
                q[k * step] = p[b->n == 1 ? 0 : k];
            }
            return 0;
        }
    }
    if (b != mrt_null() && asgn_class_check(c, *a, b)) {
        return MRT_ERR;
    }
    if (subs_make(c, ns, s, sb)) {
        return MRT_ERR;
    }
    if (b == mrt_null()) {
        rc = delete_elems(c, a, ns, sb);
    } else {
        rc = assign(c, a, ns, sb, b);
    }
    subs_free(sb, ns);
    return rc;
}

/* ---- A{subs} ---------------------------------------------------------------- */
/* the contents a{subs} selects, as a comma-separated list (a new 1-by-n cell) */
int mrt_index_brace(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **list)
{
    mrt_val *y;
    *list = NULL;
    if (a->cls != MRT_CELL) {
        return mrt_error(c, "MATLAB:cellRefFromNonCell", "Brace indexing is not supported for variables of this type.");
    }
    if (mrt_index_paren(c, a, ns, s, &y)) {
        return MRT_ERR;
    }
    if (mrt_unshare(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    y->nd = 2;
    y->dim[0] = 1;
    y->dim[1] = y->n;
    {
        int k;
        for (k = 2; k < MRT_MAXND; k++) {
            y->dim[k] = 1;
        }
    }
    *list = y;
    return 0;
}

int mrt_index_brace_asgn(mrt_ctx *c, mrt_val **a, int ns, mrt_val *const *s, const mrt_val *b)
{
    mrt_val *w;
    int rc;
    if ((*a)->cls != MRT_CELL) {
        if ((*a)->cls == MRT_DOUBLE && (*a)->n == 0) {
            mrt_val *e = mrt_new(c, MRT_CELL, 0, (*a)->nd, (*a)->dim);
            if (!e) {
                return MRT_ERR;
            }
            mrt_free(*a);
            *a = e;
        } else {
            return mrt_error(c, "MATLAB:cellAssToNonCell",
                             "Unable to perform assignment because brace indexing is not supported for variables of this type.");
        }
    }
    w = mrt_new2(c, MRT_CELL, 0, 1, 1);
    if (!w) {
        return MRT_ERR;
    }
    mrt_cells(w)[0] = mrt_ref((mrt_val *)b);
    rc = mrt_index_paren_asgn(c, a, ns, s, w);
    mrt_free(w);
    return rc;
}

/* ---- s.name ----------------------------------------------------------------- */
int mrt_field_list(mrt_ctx *c, const mrt_val *a, const char *name, mrt_val **list)
{
    int j;
    mrt_int i;
    mrt_val *y;
    *list = NULL;
    if (a->cls == MRT_OBJECT) {
        mrt_val *v;
        if (mrt__obj_get(c, a, name, &v)) {
            return MRT_ERR;
        }
        y = mrt_new2(c, MRT_CELL, 0, 1, 1);
        if (!y) {
            mrt_free(v);
            return MRT_ERR;
        }
        mrt_cells(y)[0] = v;
        *list = y;
        return 0;
    }
    if (a->cls != MRT_STRUCT) {
        return mrt_error(c, "MATLAB:structRefFromNonStruct", "Dot indexing is not supported for variables of this type.");
    }
    j = field_index(a, name);
    if (j < 0) {
        return mrt_error(c, "MATLAB:nonExistentField", "Reference to non-existent field '%s'.", name);
    }
    y = mrt_new2(c, MRT_CELL, 0, 1, a->n);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < a->n; i++) {
        mrt_cells(y)[i] = mrt_ref(((mrt_val **)a->data)[i * a->nf + j]);
    }
    *list = y;
    return 0;
}

int mrt_field_set(mrt_ctx *c, mrt_val **a, const char *name, const mrt_val *b)
{
    mrt_val *A = *a;
    int j;
    if (A->cls == MRT_OBJECT) {
        return mrt__obj_set(c, a, name, b);
    }
    if (A->cls != MRT_STRUCT) {
        mrt_int one[2];
        if (A->cls != MRT_DOUBLE || A->n != 0) {
            return mrt_error(c, "MATLAB:structAssToNonStruct",
                             "Unable to perform assignment because dot indexing is not supported for variables of this type.");
        }
        one[0] = 1;
        one[1] = 1;
        A = mrt_new_struct(c, 2, one, 0, NULL);
        if (!A) {
            return MRT_ERR;
        }
        mrt_free(*a);
        *a = A;
    }
    if (A->n != 1) {
        if (A->n == 0) {
            mrt_int one[2];
            mrt_val *y;
            one[0] = 1;
            one[1] = 1;
            y = mrt_new_struct(c, 2, one, A->nf, (const char *const *)A->fn);
            if (!y) {
                return MRT_ERR;
            }
            mrt_free(*a);
            *a = A = y;
        } else {
            return mrt_error(c, "MATLAB:index:scalarStructRequired", "Scalar structure required for this assignment.");
        }
    }
    j = field_index(A, name);
    if (j < 0 && A->refs == 1 && b != A) {
        /* a new field of an unshared scalar struct: grown in place (no copy
           of the other fields; o.a = ..; o.b = ..; stays linear) */
        size_t ln = strlen(name);
        char **fn;
        mrt_val **d;
        char *nm;
        if (A->nf + 1 > A->fcap) {
            /* room for more fields than this one (doubling) */
            int cap = A->nf < 4 ? 8 : 2 * A->nf;
            fn = (char **)realloc(A->fn, (size_t)cap * sizeof(char *));
            if (!fn) {
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            A->fn = fn;
            d = (mrt_val **)realloc(A->data, (size_t)cap * sizeof(mrt_val *));
            if (!d) {
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            A->data = d;
            A->fcap = cap;
        }
        fn = A->fn;
        d = (mrt_val **)A->data;
        nm = (char *)malloc(ln + 1);
        if (!nm) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        memcpy(nm, name, ln + 1);
        fn[A->nf] = nm;
        d[A->nf] = mrt_ref((mrt_val *)b);
        A->nf++;
        return 0;
    }
    {
        /* b is held before *a is released or copied: b may be *a itself
           (x.f = x stores the old x; holding it first also makes
           mrt_unshare copy *a, so x does not end up holding itself) */
        mrt_val *t = mrt_ref((mrt_val *)b);
        mrt_val **slot;
        if (j < 0) {
            const char **names = (const char **)malloc((size_t)(A->nf + 1) * sizeof(char *));
            mrt_val *y;
            int k;
            if (!names) {
                mrt_free(t);
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            for (k = 0; k < A->nf; k++) {
                names[k] = A->fn[k];
            }
            names[A->nf] = name;
            y = mrt_new_struct(c, A->nd, A->dim, A->nf + 1, names);
            free(names);
            if (!y) {
                mrt_free(t);
                return MRT_ERR;
            }
            for (k = 0; k < A->nf; k++) {
                ((mrt_val **)y->data)[k] = mrt_ref(((mrt_val **)A->data)[k]);
            }
            mrt_free(*a);
            *a = A = y;
            j = A->nf - 1;
        } else if (mrt_unshare(c, a)) {
            mrt_free(t);
            return MRT_ERR;
        }
        A = *a;
        slot = (mrt_val **)A->data + j;
        mrt_free(*slot);
        *slot = t;
    }
    return 0;
}

/* ---- chains: a(...){...}.name ... -------------------------------------------- */
static int one_value(mrt_ctx *c, mrt_val *list, mrt_val **out)
{
    if (list->n != 1) {
        mrt_error(c, "MATLAB:index:expected_one_output_from_expression",
                  "Expected one output from a curly brace or dot indexing expression, but there were %ld results.",
                  (long)list->n);
        mrt_free(list);
        return MRT_ERR;
    }
    *out = mrt_ref(mrt_cells(list)[0]);
    mrt_free(list);
    return 0;
}

/* all values the level selects, as a 1-by-n cell */
static int level_ref(mrt_ctx *c, const mrt_val *a, const mrt_level *lv, mrt_val **list)
{
    if (lv->kind == MRT_LV_PAREN) {
        mrt_val *y, *w;
        if (mrt_index_paren(c, a, lv->ns, lv->s, &y)) {
            return MRT_ERR;
        }
        w = mrt_new2(c, MRT_CELL, 0, 1, 1);
        if (!w) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_cells(w)[0] = y;
        *list = w;
        return 0;
    }
    if (lv->kind == MRT_LV_BRACE) {
        return mrt_index_brace(c, a, lv->ns, lv->s, list);
    }
    return mrt_field_list(c, a, lv->field, list);
}

int mrt_subsref_chain(mrt_ctx *c, const mrt_val *a, int nlev, const mrt_level *lev, mrt_val **list)
{
    mrt_val *cur = mrt_ref((mrt_val *)a), *l = NULL;
    int i;
    *list = NULL;
    for (i = 0; i < nlev; i++) {
        int rc = level_ref(c, cur, &lev[i], &l);
        mrt_free(cur);
        if (rc) {
            return MRT_ERR;
        }
        if (i == nlev - 1) {
            *list = l;
            return 0;
        }
        if (one_value(c, l, &cur)) {
            return MRT_ERR;
        }
    }
    *list = mrt_new2(c, MRT_CELL, 0, 1, 1);
    if (!*list) {
        mrt_free(cur);
        return MRT_ERR;
    }
    mrt_cells(*list)[0] = cur;
    return 0;
}

/* the value at the level when it exists, else the starting value of a new
   element ([] or, for a struct array, a struct with its fields) */
static int level_get_or_new(mrt_ctx *c, const mrt_val *a, const mrt_level *lv, mrt_val **out)
{
    *out = NULL;
    if (lv->kind == MRT_LV_PAREN) {
        sub_t sb[MRT_MAXND];
        mrt_int e[MRT_MAXND];
        int k, inside = 1;
        if (subs_make(c, lv->ns, lv->s, sb)) {
            return MRT_ERR;
        }
        if (lv->ns == 1) {
            inside = sb[0].colon || sb[0].top <= a->n;
        } else {
            eff_dims(a, lv->ns, e);
            for (k = 0; k < lv->ns; k++) {
                if (!sb[k].colon && sb[k].top > e[k]) {
                    inside = 0;
                }
            }
        }
        subs_free(sb, lv->ns);
        if (inside) {
            return mrt_index_paren(c, a, lv->ns, lv->s, out);
        }
        if (a->cls == MRT_STRUCT) {
            mrt_int one[2];
            one[0] = 1;
            one[1] = 1;
            *out = mrt_new_struct(c, 2, one, a->nf, (const char *const *)a->fn);
            return *out ? 0 : MRT_ERR;
        }
        *out = mrt_empty();
        return 0;
    }
    if (lv->kind == MRT_LV_BRACE) {
        mrt_val *l;
        sub_t sb[MRT_MAXND];
        mrt_int e[MRT_MAXND];
        int k, inside = 1;
        if (a->cls != MRT_CELL) {
            *out = mrt_empty();
            return 0;
        }
        if (subs_make(c, lv->ns, lv->s, sb)) {
            return MRT_ERR;
        }
        if (lv->ns == 1) {
            inside = sb[0].colon || sb[0].top <= a->n;
        } else {
            eff_dims(a, lv->ns, e);
            for (k = 0; k < lv->ns; k++) {
                if (!sb[k].colon && sb[k].top > e[k]) {
                    inside = 0;
                }
            }
        }
        subs_free(sb, lv->ns);
        if (!inside) {
            *out = mrt_empty();
            return 0;
        }
        if (mrt_index_brace(c, a, lv->ns, lv->s, &l)) {
            return MRT_ERR;
        }
        return one_value(c, l, out);
    }
    if (a->cls == MRT_OBJECT) {
        return mrt__obj_get(c, a, lv->field, out);
    }
    if (a->cls == MRT_STRUCT && a->n == 1) {
        int j = field_index(a, lv->field);
        *out = j >= 0 ? mrt_ref(((mrt_val **)a->data)[j]) : mrt_empty();
        return 0;
    }
    if (a->cls == MRT_STRUCT && a->n != 1 && a->n != 0) {
        return mrt_error(c, "MATLAB:index:scalarStructRequired", "Scalar structure required for this assignment.");
    }
    *out = mrt_empty();
    return 0;
}

static int level_set(mrt_ctx *c, mrt_val **a, const mrt_level *lv, const mrt_val *b)
{
    if (lv->kind == MRT_LV_PAREN) {
        return mrt_index_paren_asgn(c, a, lv->ns, lv->s, b);
    }
    if (lv->kind == MRT_LV_BRACE) {
        return mrt_index_brace_asgn(c, a, lv->ns, lv->s, b);
    }
    return mrt_field_set(c, a, lv->field, b);
}

/* a(i).f = v with a new field f: the field is added to every element of a
   first (with [] values), as MATLAB does */
static int add_new_fields(mrt_ctx *c, mrt_val **a, const mrt_val *b)
{
    mrt_val *A = *a, *y;
    const char **names;
    int j, nf, nnew = 0;
    mrt_int i;
    if (A->cls != MRT_STRUCT || b->cls != MRT_STRUCT) {
        return 0;
    }
    for (j = 0; j < b->nf; j++) {
        nnew += field_index(A, b->fn[j]) < 0;
    }
    if (nnew == 0) {
        return 0;
    }
    names = (const char **)malloc((size_t)(A->nf + nnew) * sizeof(char *));
    if (!names) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (j = 0; j < A->nf; j++) {
        names[j] = A->fn[j];
    }
    nf = A->nf;
    for (j = 0; j < b->nf; j++) {
        if (field_index(A, b->fn[j]) < 0) {
            names[nf++] = b->fn[j];
        }
    }
    y = mrt_new_struct(c, A->nd, A->dim, nf, names);
    free((void *)names);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < A->n; i++) {
        for (j = 0; j < A->nf; j++) {
            ((mrt_val **)y->data)[i * nf + j] = mrt_ref(((mrt_val **)A->data)[i * A->nf + j]);
        }
    }
    mrt_free(*a);
    *a = y;
    return 0;
}

int mrt_subsasgn_chain(mrt_ctx *c, mrt_val **a, int nlev, const mrt_level *lev, const mrt_val *b)
{
    mrt_val *inner;
    int rc;
    if (nlev < 1) {
        return mrt_error(c, "mrt:noSubscripts", "Assignment with no subscripts.");
    }
    if (nlev == 1) {
        return level_set(c, a, &lev[0], b);
    }
    if (level_get_or_new(c, *a, &lev[0], &inner)) {
        return MRT_ERR;
    }
    if (inner->n != 1 && lev[0].kind == MRT_LV_PAREN && lev[1].kind == MRT_LV_FIELD && inner->n > 1) {
        mrt_free(inner);
        return mrt_error(c, "MATLAB:index:scalarStructRequired", "Scalar structure required for this assignment.");
    }
    rc = mrt_subsasgn_chain(c, &inner, nlev - 1, lev + 1, b);
    if (rc == 0 && lev[0].kind == MRT_LV_PAREN) {
        rc = add_new_fields(c, a, inner);
    }
    if (rc == 0) {
        rc = level_set(c, a, &lev[0], inner);
    }
    mrt_free(inner);
    return rc;
}

/* number of values the lhs chain a...lev[nlev-1] takes in [..] = f(...):
   the elements a brace level addresses, the elements of a struct array
   under a field level, else 1 (a: NULL when the variable is undefined) */
int mrt__lhs_count(mrt_ctx *c, const mrt_val *a, int nlev, const mrt_level *lev, mrt_int *n)
{
    mrt_val *p;
    const mrt_level *lv = &lev[nlev - 1];
    int i;
    *n = 1;
    if (lv->kind == MRT_LV_PAREN) {
        return 0;
    }
    p = a ? mrt_ref((mrt_val *)a) : mrt_empty();
    for (i = 0; i + 1 < nlev; i++) {
        mrt_val *q;
        if (level_get_or_new(c, p, &lev[i], &q)) {
            mrt_free(p);
            return MRT_ERR;
        }
        mrt_free(p);
        p = q;
    }
    if (lv->kind == MRT_LV_FIELD) {
        if (p->cls == MRT_STRUCT) {
            *n = p->n;
        }
    } else {
        sub_t sb[MRT_MAXND];
        mrt_int e[MRT_MAXND], m = 1;
        int k;
        if (subs_make(c, lv->ns, lv->s, sb)) {
            mrt_free(p);
            return MRT_ERR;
        }
        if (lv->ns == 1) {
            m = sb[0].colon ? p->n : sb[0].n;
        } else {
            eff_dims(p, lv->ns, e);
            for (k = 0; k < lv->ns; k++) {
                m *= sb[k].colon ? e[k] : sb[k].n;
            }
        }
        subs_free(sb, lv->ns);
        *n = m;
    }
    mrt_free(p);
    return 0;
}

/* ---- subsref / subsasgn builtins ---------------------------------------------- */
/* S (substruct) -> levels; *store keeps the field names alive */
static int parse_S(mrt_ctx *c, const mrt_val *S, mrt_level **lev, char **store, int *nlev)
{
    int jt, js;
    mrt_int i;
    size_t need = 0;
    char *at;
    *lev = NULL;
    *store = NULL;
    if (S->cls != MRT_STRUCT || (jt = field_index(S, "type")) < 0 || (js = field_index(S, "subs")) < 0) {
        return mrt_error(c, "MATLAB:subsArgNotStruc", "Second argument must be a structure with fields 'type' and 'subs'.");
    }
    for (i = 0; i < S->n; i++) {
        mrt_val *sub = ((mrt_val **)S->data)[i * S->nf + js];
        need += (size_t)sub->n + 1;
    }
    *lev = (mrt_level *)calloc((size_t)(S->n > 0 ? S->n : 1), sizeof(mrt_level));
    *store = (char *)malloc(need + 1);
    if (!*lev || !*store) {
        free(*lev);
        free(*store);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    at = *store;
    for (i = 0; i < S->n; i++) {
        mrt_val *ty = ((mrt_val **)S->data)[i * S->nf + jt];
        mrt_val *sub = ((mrt_val **)S->data)[i * S->nf + js];
        mrt_level *lv = &(*lev)[i];
        if (mrt__streq(ty, "()") || mrt__streq(ty, "{}")) {
            lv->kind = mrt__streq(ty, "()") ? MRT_LV_PAREN : MRT_LV_BRACE;
            if (sub->cls != MRT_CELL) {
                free(*lev);
                free(*store);
                return mrt_error(c, "MATLAB:subsMustBeCell", "Subscript indices must be a cell array.");
            }
            lv->ns = (int)sub->n;
            lv->s = mrt_cells(sub);
        } else if (mrt__streq(ty, ".")) {
            lv->kind = MRT_LV_FIELD;
            if (mrt_get_string(c, sub, at, (size_t)sub->n + 1)) {
                free(*lev);
                free(*store);
                return mrt_error(c, "MATLAB:subsFieldNotChar", "Field name must be a character vector.");
            }
            lv->field = at;
            at += sub->n + 1;
        } else {
            free(*lev);
            free(*store);
            return mrt_error(c, "MATLAB:subsTypeMustBeSquigglyOrSmooth", "Subscript type must be '()', '{}', or '.'.");
        }
    }
    *nlev = (int)S->n;
    return 0;
}

int mrt_bi_subsref(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_level *lev;
    char *store;
    mrt_val *list;
    int nlev, k, want = nout > 1 ? nout : 1, rc;
    MRT_ARGS(2, 2, -1);
    if (parse_S(c, in[1], &lev, &store, &nlev)) {
        return MRT_ERR;
    }
    rc = mrt_subsref_chain(c, in[0], nlev, lev, &list);
    free(lev);
    free(store);
    if (rc) {
        return MRT_ERR;
    }
    if (list->n < want) {
        mrt_free(list);
        return mrt_error(c, "MATLAB:needMoreRhsOutputs",
                         "Insufficient number of outputs from right hand side of equal sign to satisfy assignment.");
    }
    for (k = 0; k < want; k++) {
        out[k] = mrt_ref(mrt_cells(list)[k]);
    }
    mrt_free(list);
    return 0;
}

int mrt_bi_subsasgn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_level *lev;
    char *store;
    mrt_val *a;
    int nlev, rc;
    MRT_ARGS(3, 3, 1);
    if (parse_S(c, in[1], &lev, &store, &nlev)) {
        return MRT_ERR;
    }
    a = mrt_ref(in[0]);
    /* subsasgn(a, S, []) deletes, as the indexed assignment with [] does */
    rc = mrt_subsasgn_chain(c, &a, nlev, lev, is_e00(in[2]) ? mrt_null() : in[2]);
    free(lev);
    free(store);
    if (rc) {
        mrt_free(a);
        return MRT_ERR;
    }
    out[0] = a;
    return 0;
}
