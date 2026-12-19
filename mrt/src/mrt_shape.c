/*
 * mrt_shape.c - functions that rearrange elements: transpose, reshape,
 * permute, squeeze, flip, rot90, circshift, diag, tril/triu, find,
 * sub2ind/ind2sub, meshgrid/ndgrid, isequal, accumarray.
 */
#include "mrt_internal.h"

#include <stdlib.h>
#include <string.h>

static int num_like(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
}

static int int_arg(mrt_ctx *c, const mrt_val *v, double *x, const char *id, const char *msg)
{
    if (!mrt__is_intscalar(v)) {
        return mrt_error(c, id, "%s", msg);
    }
    *x = mrt__getd(v, 0);
    return 0;
}

/* classes whose elements are plain bytes (no references to copy) */
static int flat_cls(const mrt_val *a)
{
    return a->cls != MRT_CELL && a->cls != MRT_STRUCT && a->cls != MRT_OBJECT && a->cls != MRT_FUNC;
}

/* n elements of es bytes: d[t] = s[t * ss] (ss in elements, may be negative) */
static void copy_strided(char *d, const char *s, mrt_int n, mrt_int ss, size_t es)
{
    mrt_int t;
    switch (es) {
    case 8: {
        double *dd = (double *)d;
        const double *sd = (const double *)s;
        for (t = 0; t < n; t++) {
            dd[t] = sd[t * ss];
        }
        return;
    }
    case 16: {
        double *dd = (double *)d;
        const double *sd = (const double *)s;
        for (t = 0; t < n; t++) {
            dd[2 * t] = sd[2 * t * ss];
            dd[2 * t + 1] = sd[2 * t * ss + 1];
        }
        return;
    }
    default:
        if (ss == 1) {
            memcpy(d, s, (size_t)n * es);
            return;
        }
        for (t = 0; t < n; t++) {
            memcpy(d + (size_t)t * es, s + (ptrdiff_t)(t * ss) * (ptrdiff_t)es, es);
        }
    }
}

/* y element t <- a element pos(t) for a permutation of the axes:
   out dims od, source strides st (per output axis) */
static mrt_val *remap(mrt_ctx *c, const mrt_val *a, int nd, const mrt_int *od, const mrt_int *st,
                      const mrt_int *base, const mrt_int *step)
{
    mrt_val *y = flat_cls(a) ? mrt__new_nz(c, a->cls, a->cplx, nd, od) : mrt__new_as(c, a, a->cplx, nd, od);
    mrt_int i[MRT_MAXND] = { 0 }, t;
    int k;
    if (!y) {
        return NULL;
    }
    if (flat_cls(a) && nd >= 1 && od[0] > 0) {
        /* runs along the first output axis, the other axes counted per run */
        size_t es = mrt__esize(y);
        mrt_int run = od[0], s0 = st[0] * (base ? step[0] : 1);
        for (t = 0; t < y->n; t += run) {
            mrt_int q = 0;
            for (k = 0; k < nd; k++) {
                mrt_int j = base ? base[k] + step[k] * i[k] : i[k];
                q += j * st[k];
            }
            copy_strided((char *)y->data + (size_t)t * es, (const char *)a->data + (size_t)q * es, run, s0, es);
            for (k = 1; k < nd; k++) {
                if (++i[k] < od[k]) {
                    break;
                }
                i[k] = 0;
            }
        }
        return y;
    }
    for (t = 0; t < y->n; t++) {
        mrt_int q = 0;
        for (k = 0; k < nd; k++) {
            mrt_int j = base ? base[k] + step[k] * i[k] : i[k];
            q += j * st[k];
        }
        mrt__elcpy(y, t, a, q, 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < od[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return y;
}

static void strides(const mrt_val *a, int nd, mrt_int *st)
{
    int k;
    for (k = 0; k < nd; k++) {
        st[k] = k ? st[k - 1] * (k - 1 < a->nd ? a->dim[k - 1] : 1) : 1;
    }
}

/* ---- transpose ------------------------------------------------------------- */
static int transpose(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int conj)
{
    const mrt_val *a;
    mrt_val *y;
    mrt_int od[2], st[2];
    MRT_ARGS(1, 1, 1);
    a = in[0];
    if (a->nd > 2) {
        return mrt_error(c, "MATLAB:transpose:NDArray", "Transpose on ND array is not defined. Use PERMUTE instead.");
    }
    if (a->cls == MRT_FUNC) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function 'transpose' for input arguments of type 'function_handle'.");
    }
    od[0] = a->dim[1];
    od[1] = a->dim[0];
    if (a->cls == MRT_DOUBLE) {
        /* double matrices: a direct copy loop */
        mrt_int m = a->dim[0], n = a->dim[1], i, j;
        y = mrt_new(c, MRT_DOUBLE, a->cplx, 2, od);
        if (!y) {
            return MRT_ERR;
        }
        if (!a->cplx) {
            const double *x = mrt_re(a);
            double *z = mrt_re(y);
            if (m == 1 || n == 1) {
                memcpy(z, x, (size_t)a->n * sizeof(double));
            } else {
                for (j = 0; j < n; j++) {
                    for (i = 0; i < m; i++) {
                        z[j + i * n] = x[i + j * m];
                    }
                }
            }
        } else {
            const double *x = mrt_cx(a);
            double *z = mrt_cx(y);
            for (j = 0; j < n; j++) {
                for (i = 0; i < m; i++) {
                    double im = x[2 * (i + j * m) + 1];
                    z[2 * (j + i * n)] = x[2 * (i + j * m)];
                    /* conj: an imaginary part of +-0 becomes +0 (as below) */
                    z[2 * (j + i * n) + 1] = conj ? (im == 0.0 ? 0.0 : -im) : im;
                }
            }
        }
        return mrt__ret(out, y);
    }
    st[0] = a->dim[0];
    st[1] = 1;
    y = remap(c, a, 2, od, st, NULL, NULL);
    if (y && conj && y->cplx) {
        mrt_int k;
        /* conj: an imaginary part of +-0 becomes +0 (MATLAB computes such
           elements as real numbers) */
        if (y->cls == MRT_SINGLE) {
            float *z = (float *)y->data;
            for (k = 0; k < y->n; k++) {
                z[2 * k + 1] = z[2 * k + 1] == 0.0f ? 0.0f : -z[2 * k + 1];
            }
        } else {
            for (k = 0; k < y->n; k++) {
                double im = mrt_cx(y)[2 * k + 1];
                mrt_cx(y)[2 * k + 1] = im == 0.0 ? 0.0 : -im;
            }
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_transpose(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return transpose(c, nout, out, nin, in, 0);
}

int mrt_bi_ctranspose(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return transpose(c, nout, out, nin, in, 1);
}

/* ---- reshape --------------------------------------------------------------- */
int mrt_bi_reshape(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_int d[MRT_MAXND * 4], known = 1;
    int k, nd = 0, unknown = -1, ndo;
    mrt_val *y;
    MRT_ARGS(2, -1, 1);
    a = in[0];
    if (nin == 2) {
        const mrt_val *s = in[1];
        if (!num_like(s) || s->n < 2) {
            return mrt_error(c, "MATLAB:getReshapeDims:sizeVector", "Size vector must have at least two elements.");
        }
        if (s->n > MRT_MAXND * 4) {
            return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
        }
        nd = (int)s->n;
        for (k = 0; k < nd; k++) {
            double x = mrt__getd(s, k);
            if (x != floor(x) || !(x >= 0)) {
                return mrt_error(c, "MATLAB:getReshapeDims:notRealInt", "Size arguments must be real integers.");
            }
            d[k] = (mrt_int)x;
        }
    } else {
        nd = nin - 1;
        if (nd > MRT_MAXND * 4) {
            return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
        }
        for (k = 0; k < nd; k++) {
            const mrt_val *s = in[k + 1];
            if (s->n == 0) {
                if (unknown >= 0) {
                    return mrt_error(c, "MATLAB:getReshapeDims:unknownDim", "Size can only have one unknown dimension.");
                }
                unknown = k;
                d[k] = 1;
                continue;
            }
            if (!num_like(s) || s->n != 1) {
                return mrt_error(c, "MATLAB:getReshapeDims:notRealInt", "Size arguments must be real integers.");
            }
            {
                double x = mrt__getd(s, 0);
                if (x != floor(x) || !(x >= 0)) {
                    return mrt_error(c, "MATLAB:getReshapeDims:notRealInt", "Size arguments must be real integers.");
                }
                d[k] = (mrt_int)x;
            }
        }
    }
    for (k = 0; k < nd; k++) {
        if (k != unknown) {
            known *= d[k];
        }
    }
    if (unknown >= 0) {
        if (known == 0 || a->n % known != 0) {
            return mrt_error(c, "MATLAB:getReshapeDims:notDivisible",
                             "Product of known dimensions, %ld, not divisible into total number of elements, %ld.",
                             (long)known, (long)a->n);
        }
        d[unknown] = a->n / known;
    } else if (known != a->n) {
        return mrt_error(c, "MATLAB:getReshapeDims:notSameNumel",
                         "Number of elements must not change. Use [] as one of the size inputs to automatically "
                         "calculate the appropriate size for that dimension.");
    }
    y = mrt_copy(c, a);
    if (!y) {
        return MRT_ERR;
    }
    {
        mrt_int n;
        if (mrt__norm_dims(c, nd, d, &ndo, y->dim, &n)) {
            mrt_free(y);
            return MRT_ERR;
        }
        y->nd = ndo;
    }
    return mrt__ret(out, y);
}

/* ---- permute / ipermute ---------------------------------------------------- */
static int perm_arg(mrt_ctx *c, const mrt_val *a, const mrt_val *p, int *ord, int *n)
{
    int k, j;
    if (!num_like(p) || p->n > MRT_MAXND) {
        return mrt_error(c, "MATLAB:permute:badIndex", "ORDER contains an invalid permutation index.");
    }
    *n = (int)p->n;
    if (*n < a->nd) {
        return mrt_error(c, "MATLAB:permute:tooFewIndices", "ORDER must have at least N elements for an N-D array.");
    }
    for (k = 0; k < *n; k++) {
        double x = mrt__getd(p, k);
        if (x != floor(x) || x < 1 || x > *n) {
            return mrt_error(c, "MATLAB:permute:badIndex", "ORDER contains an invalid permutation index.");
        }
        ord[k] = (int)x - 1;
    }
    for (k = 0; k < *n; k++) {
        for (j = k + 1; j < *n; j++) {
            if (ord[j] == ord[k]) {
                return mrt_error(c, "MATLAB:permute:repeatedIndex", "ORDER cannot contain repeated permutation indices.");
            }
        }
    }
    return 0;
}

static int do_permute(mrt_ctx *c, mrt_val **out, const mrt_val *a, const int *ord, int n)
{
    mrt_int sa[MRT_MAXND] = { 0 }, od[MRT_MAXND] = { 0 }, st[MRT_MAXND] = { 0 };
    int k;
    strides(a, n, sa);
    for (k = 0; k < n; k++) {
        od[k] = ord[k] < a->nd ? a->dim[ord[k]] : 1;
        st[k] = sa[ord[k]];
    }
    return mrt__ret(out, remap(c, a, n < 2 ? 2 : n, od, st, NULL, NULL));
}

int mrt_bi_permute(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int ord[MRT_MAXND], n;
    MRT_ARGS(2, 2, 1);
    if (perm_arg(c, in[0], in[1], ord, &n)) {
        return MRT_ERR;
    }
    return do_permute(c, out, in[0], ord, n);
}

int mrt_bi_ipermute(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int ord[MRT_MAXND], inv[MRT_MAXND], n, k;
    MRT_ARGS(2, 2, 1);
    if (perm_arg(c, in[0], in[1], ord, &n)) {
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        inv[ord[k]] = k;
    }
    return do_permute(c, out, in[0], inv, n);
}

/* ---- squeeze ---------------------------------------------------------------- */
int mrt_bi_squeeze(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_val *y;
    mrt_int d[MRT_MAXND], n;
    int k, m = 0, ndo;
    MRT_ARGS(1, 1, 1);
    a = in[0];
    if (a->nd <= 2) {
        return mrt__ret(out, mrt_ref(in[0]));
    }
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != 1) {
            d[m++] = a->dim[k];
        }
    }
    if (m < 2) {
        d[m] = 1;
        if (m == 0) {
            d[1] = 1;
        }
        m = 2;
    }
    y = mrt_copy(c, a);
    if (!y) {
        return MRT_ERR;
    }
    mrt__norm_dims(c, m, d, &ndo, y->dim, &n);
    y->nd = ndo;
    return mrt__ret(out, y);
}

/* ---- flip / fliplr / flipud / rot90 / circshift ---------------------------- */
static int first_nonsingleton(const mrt_val *a)
{
    int k;
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != 1) {
            return k;
        }
    }
    return 0;
}

/* the result of an M-file function that indexes: complex storage with
   all-zero imaginary parts is dropped, as A(I) does */
static mrt_val *cleaned(mrt_ctx *c, mrt_val *y)
{
    if (y && y->cplx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return NULL;
    }
    return y;
}

static mrt_val *flip_dim(mrt_ctx *c, const mrt_val *a, int dim)
{
    mrt_int st[MRT_MAXND] = { 0 }, base[MRT_MAXND] = { 0 }, step[MRT_MAXND] = { 0 };
    int k;
    if (dim >= a->nd) {
        return cleaned(c, mrt_copy(c, a));
    }
    strides(a, a->nd, st);
    for (k = 0; k < a->nd; k++) {
        base[k] = 0;
        step[k] = 1;
    }
    base[dim] = a->dim[dim] - 1;
    step[dim] = -1;
    return cleaned(c, remap(c, a, a->nd, a->dim, st, base, step));
}

static int dim_arg(mrt_ctx *c, const mrt_val *v, int *dim)
{
    double x;
    if (!mrt__is_intscalar(v) || (x = mrt__getd(v, 0)) < 1) {
        return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                         "Dimension argument must be a positive integer scalar within indexing range.");
    }
    *dim = x > 1e6 ? 1000000 : (int)x - 1;
    return 0;
}

int mrt_bi_flip(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int dim = 0;
    MRT_ARGS(1, 2, 1);
    if (nin == 2) {
        if (dim_arg(c, in[1], &dim)) {
            return MRT_ERR;
        }
    } else {
        dim = first_nonsingleton(in[0]);
    }
    return mrt__ret(out, flip_dim(c, in[0], dim));
}

int mrt_bi_fliplr(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, flip_dim(c, in[0], 1));
}

int mrt_bi_flipud(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, flip_dim(c, in[0], 0));
}

int mrt_bi_rot90(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_int od[MRT_MAXND] = { 0 }, st[MRT_MAXND] = { 0 }, sa[MRT_MAXND] = { 0 };
    mrt_int base[MRT_MAXND] = { 0 }, step[MRT_MAXND] = { 0 };
    double kk = 1;
    int k, r, nd;
    MRT_ARGS(1, 2, 1);
    a = in[0];
    if (nin == 2 && int_arg(c, in[1], &kk, "MATLAB:rot90:kNonInteger", "K must be an integer scalar.")) {
        return MRT_ERR;
    }
    r = (int)fmod(kk, 4.0);
    if (r < 0) {
        r += 4;
    }
    nd = a->nd;
    strides(a, nd, sa);
    for (k = 0; k < nd; k++) {
        od[k] = a->dim[k];
        st[k] = sa[k];
        base[k] = 0;
        step[k] = 1;
    }
    /* out(i,j) = A(...) per page */
    if (r == 1) {          /* out(i,j) = A(j, n-1-i) */
        od[0] = a->dim[1];
        od[1] = a->dim[0];
        st[0] = sa[1];
        base[0] = a->dim[1] - 1;
        step[0] = -1;
        st[1] = sa[0];
    } else if (r == 2) {   /* out(i,j) = A(m-1-i, n-1-j) */
        base[0] = a->dim[0] - 1;
        step[0] = -1;
        base[1] = a->dim[1] - 1;
        step[1] = -1;
    } else if (r == 3) {   /* out(i,j) = A(m-1-j, i) */
        od[0] = a->dim[1];
        od[1] = a->dim[0];
        st[0] = sa[1];
        st[1] = sa[0];
        base[1] = a->dim[0] - 1;
        step[1] = -1;
    }
    if (r == 0) {
        return mrt__ret(out, mrt_ref(in[0]));
    }
    return mrt__ret(out, cleaned(c, remap(c, a, nd, od, st, base, step)));
}

int mrt_bi_circshift(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a, *K;
    mrt_int sh[MRT_MAXND] = { 0 }, st[MRT_MAXND] = { 0 }, i[MRT_MAXND] = { 0 }, t;
    mrt_val *y;
    int k, nd;
    MRT_ARGS(2, 3, 1);
    a = in[0];
    K = in[1];
    if (!num_like(K)) {
        return mrt_error(c, "MATLAB:circshift:InvalidShiftType", "Invalid shift type: must be a real, integer vector.");
    }
    for (k = 0; k < (int)K->n; k++) {
        double x = mrt__getd(K, k);
        if (x != floor(x)) {
            return mrt_error(c, "MATLAB:circshift:InvalidShiftType", "Invalid shift type: must be a real, integer vector.");
        }
    }
    if (nin == 3) {
        int dim = 0;
        if (K->n != 1) {
            return mrt_error(c, "MATLAB:circshift:InvalidShiftDimCombo", "Invalid shift and dimension combination.");
        }
        if (dim_arg(c, in[2], &dim)) {
            return MRT_ERR;
        }
        if (dim < MRT_MAXND) {
            sh[dim] = (mrt_int)mrt__getd(K, 0);
        }
    } else if (K->n == 1) {
        sh[first_nonsingleton(a)] = (mrt_int)mrt__getd(K, 0);
    } else {
        for (k = 0; k < (int)K->n && k < MRT_MAXND; k++) {
            sh[k] = (mrt_int)mrt__getd(K, k);
        }
    }
    nd = a->nd;
    y = flat_cls(a) ? mrt__new_nz(c, a->cls, a->cplx, nd, a->dim) : mrt__new_as(c, a, a->cplx, nd, a->dim);
    if (!y) {
        return MRT_ERR;
    }
    strides(a, nd, st);
    if (flat_cls(a) && a->n > 0) {
        /* rotate runs along the first non-singleton axis p (stride 1),
           the axes after it counted per run */
        size_t es = mrt__esize(y);
        int p = 0;
        mrt_int m, s0;
        while (p < nd - 1 && a->dim[p] == 1) {
            p++;
        }
        m = a->dim[p];
        s0 = sh[p] % m;
        if (s0 < 0) {
            s0 += m;
        }
        for (t = 0; t < a->n; t += m) {
            mrt_int q = 0;
            const char *src = (const char *)a->data + (size_t)t * es;
            char *dst;
            for (k = p + 1; k < nd; k++) {
                mrt_int n = a->dim[k], j = (i[k] + sh[k]) % n;
                if (j < 0) {
                    j += n;
                }
                q += j * st[k];
            }
            dst = (char *)y->data + (size_t)q * es;
            memcpy(dst + (size_t)s0 * es, src, (size_t)(m - s0) * es);
            memcpy(dst, src + (size_t)(m - s0) * es, (size_t)s0 * es);
            for (k = p + 1; k < nd; k++) {
                if (++i[k] < a->dim[k]) {
                    break;
                }
                i[k] = 0;
            }
        }
        return mrt__ret(out, y);
    }
    for (t = 0; t < a->n; t++) {
        mrt_int q = 0;
        for (k = 0; k < nd; k++) {
            mrt_int n = a->dim[k], j = n ? (i[k] + sh[k]) % n : 0;
            if (j < 0) {
                j += n;
            }
            q += j * st[k];
        }
        mrt__elcpy(y, q, a, t, 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < a->dim[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return mrt__ret(out, y);
}

/* ---- diag / tril / triu ------------------------------------------------------ */
int mrt_bi_diag(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    double kd = 0;
    mrt_int k, j, m, n;
    mrt_val *y;
    MRT_ARGS(1, 2, 1);
    a = in[0];
    if (nin == 2 && int_arg(c, in[1], &kd, "MATLAB:diag:kthDiagInputNotInteger", "K-th diagonal input must be an integer scalar.")) {
        return MRT_ERR;
    }
    if (a->cls == MRT_CELL || a->cls == MRT_STRUCT || a->cls == MRT_FUNC) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function 'diag' for input arguments of type '%s'.",
                         mrt_class_name(a));
    }
    if (a->nd > 2) {
        return mrt_error(c, "MATLAB:diag:firstInputMustBe2D", "First input must be 2-D.");
    }
    k = (mrt_int)kd;
    if (a->dim[0] == 0 && a->dim[1] == 0) {
        y = mrt__new_as(c, a, a->cplx, 2, a->dim);
        return mrt__ret(out, y);
    }
    if (a->dim[0] == 1 || a->dim[1] == 1) {
        mrt_int s = a->n + (k < 0 ? -k : k);
        y = mrt_new2(c, a->cls, a->cplx, s, s);
        if (!y) {
            return MRT_ERR;
        }
        for (j = 0; j < a->n; j++) {
            mrt_int r = k >= 0 ? j : j - k, q = k >= 0 ? j + k : j;
            mrt__elcpy(y, r + q * s, a, j, 1);
        }
        return mrt__ret(out, y);
    }
    m = a->dim[0];
    n = a->dim[1];
    {
        mrt_int r0 = k >= 0 ? 0 : -k, c0 = k >= 0 ? k : 0, len = 0;
        if (r0 < m && c0 < n) {
            len = (m - r0) < (n - c0) ? (m - r0) : (n - c0);
        }
        y = mrt_new2(c, a->cls, a->cplx, len, 1);
        if (!y) {
            return MRT_ERR;
        }
        for (j = 0; j < len; j++) {
            mrt__elcpy(y, j, a, (r0 + j) + (c0 + j) * m, 1);
        }
    }
    return mrt__ret(out, y);
}

static int tri(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int lower)
{
    const mrt_val *a;
    double kd = 0;
    mrt_int k, i, j;
    mrt_val *y;
    MRT_ARGS(1, 2, 1);
    a = in[0];
    if (nin == 2 && int_arg(c, in[1], &kd, lower ? "MATLAB:tril:kthDiagInputNotInteger" : "MATLAB:triu:kthDiagInputNotInteger",
                            "K-th diagonal input must be an integer scalar.")) {
        return MRT_ERR;
    }
    if (!num_like(a)) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.",
                         lower ? "tril" : "triu", mrt_class_name(a));
    }
    if (a->nd > 2) {
        return mrt_error(c, lower ? "MATLAB:tril:firstInputMustBe2D" : "MATLAB:triu:firstInputMustBe2D",
                         "First input must be 2D.");
    }
    k = (mrt_int)kd;
    y = mrt_new(c, a->cls, a->cplx, 2, a->dim);
    if (!y) {
        return MRT_ERR;
    }
    for (j = 0; j < a->dim[1]; j++) {
        for (i = 0; i < a->dim[0]; i++) {
            int keep = lower ? (j - i <= k) : (j - i >= k);
            if (keep) {
                mrt__elcpy(y, i + j * a->dim[0], a, i + j * a->dim[0], 1);
            }
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_tril(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return tri(c, nout, out, nin, in, 1);
}

int mrt_bi_triu(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return tri(c, nout, out, nin, in, 0);
}

/* ---- find ---------------------------------------------------------------------- */
int mrt_bi_find(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_int lim = -1, cnt = 0, k, *pos = NULL, d[2], rows;
    int last = 0, j;
    MRT_ARGS(1, 3, 3);
    x = in[0];
    if (!num_like(x) && !MRT_IS_NUM(x->cls)) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function 'find' for input arguments of type '%s'.",
                         mrt_class_name(x));
    }
    if (nin >= 2) {
        double v;
        if (!mrt__is_intscalar(in[1]) || (v = mrt__getd(in[1], 0)) < 1) {
            return mrt_error(c, "MATLAB:find:NotScalarInt", "Second argument must be a positive scalar integer.");
        }
        lim = v > 9e15 ? (mrt_int)9e15 : (mrt_int)v;
    }
    if (nin == 3) {
        if (mrt_is_string(in[2], "last")) {
            last = 1;
        } else if (!mrt_is_string(in[2], "first")) {
            return mrt_error(c, "MATLAB:find:InvalidDirection", "Invalid search direction. Must be 'first' or 'last'.");
        }
    }
    pos = (mrt_int *)malloc((size_t)(x->n > 0 ? x->n : 1) * sizeof(mrt_int));
    if (!pos) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (!last) {
        for (k = 0; k < x->n && (lim < 0 || cnt < lim); k++) {
            if (mrt__getd(x, k) != 0.0 || mrt__geti(x, k) != 0.0) {
                pos[cnt++] = k;
            }
        }
    } else {
        for (k = x->n - 1; k >= 0 && cnt < lim; k--) {
            if (mrt__getd(x, k) != 0.0 || mrt__geti(x, k) != 0.0) {
                pos[cnt++] = k;
            }
        }
        for (k = 0; k < cnt / 2; k++) {
            mrt_int t = pos[k];
            pos[k] = pos[cnt - 1 - k];
            pos[cnt - 1 - k] = t;
        }
    }
    mrt__find_shape(x, cnt, d);
    rows = x->dim[0] ? x->dim[0] : 1;
    for (j = 0; j < (nout > 1 ? nout : 1); j++) {
        mrt_val *y = j < 2 ? mrt_new2(c, MRT_DOUBLE, 0, d[0], d[1]) : mrt_new2(c, x->cls, x->cplx, d[0], d[1]);
        if (!y) {
            free(pos);
            return MRT_ERR;
        }
        for (k = 0; k < cnt; k++) {
            if (j == 0) {
                mrt_re(y)[k] = nout > 1 ? (double)(pos[k] % rows + 1) : (double)(pos[k] + 1);
            } else if (j == 1) {
                mrt_re(y)[k] = (double)(pos[k] / rows + 1);
            } else {
                mrt__elcpy(y, k, x, pos[k], 1);
            }
        }
        out[j] = y;
    }
    free(pos);
    return 0;
}

/* ---- sub2ind / ind2sub ----------------------------------------------------------- */
static int size_vec(mrt_ctx *c, const mrt_val *s, mrt_int *d, int *n)
{
    int k;
    if (!num_like(s) || s->n < 1 || s->n > MRT_MAXND) {
        return mrt_error(c, "MATLAB:sub2ind:InvalidSize", "Size vector must have at least 2 elements.");
    }
    *n = (int)s->n;
    for (k = 0; k < *n; k++) {
        d[k] = (mrt_int)mrt__getd(s, k);
    }
    return 0;
}

int mrt_bi_sub2ind(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int d[MRT_MAXND] = { 0 }, e[MRT_MAXND] = { 0 }, t;
    int nd = 0, ns, k;
    mrt_val *y;
    MRT_ARGS(2, -1, 1);
    if (size_vec(c, in[0], d, &nd)) {
        return MRT_ERR;
    }
    if (nd < 2) {
        return mrt_error(c, "MATLAB:sub2ind:InvalidSize", "Size vector must have at least 2 elements.");
    }
    ns = nin - 1;
    if (ns > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    for (k = 0; k < ns; k++) {
        e[k] = k < nd ? d[k] : 1;
    }
    for (k = ns; k < nd; k++) {
        e[ns - 1] *= d[k];
    }
    for (k = 1; k < ns; k++) {
        if (!mrt_same_size(in[k + 1], in[1])) {
            return mrt_error(c, "MATLAB:sub2ind:SubscriptVectorSize", "The subscript vectors must all be of the same size.");
        }
    }
    y = mrt_new(c, MRT_DOUBLE, 0, in[1]->nd, in[1]->dim);
    if (!y) {
        return MRT_ERR;
    }
    for (t = 0; t < y->n; t++) {
        double q = 0, st = 1;
        for (k = 0; k < ns; k++) {
            double v = mrt__getd(in[k + 1], t);
            if (!(v >= 1) || v > (double)e[k] || v != floor(v)) {
                mrt_free(y);
                return mrt_error(c, "MATLAB:sub2ind:IndexOutOfRange", "Out of range subscript.");
            }
            q += (v - 1) * st;
            st *= (double)e[k];
        }
        mrt_re(y)[t] = q + 1;
    }
    return mrt__ret(out, y);
}

int mrt_bi_ind2sub(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int d[MRT_MAXND] = { 0 }, e[MRT_MAXND] = { 0 }, t;
    int nd = 0, no, k;
    const mrt_val *ix;
    MRT_ARGS(2, 2, -1);
    if (size_vec(c, in[0], d, &nd)) {
        return MRT_ERR;
    }
    ix = in[1];
    no = nout > 1 ? nout : 1;
    if (no > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    if (no == 1) {
        mrt_val *y = mrt_new(c, MRT_DOUBLE, 0, ix->nd, ix->dim);
        if (!y) {
            return MRT_ERR;
        }
        for (t = 0; t < y->n; t++) {
            mrt_re(y)[t] = mrt__getd(ix, t);
        }
        return mrt__ret(out, y);
    }
    for (k = 0; k < no; k++) {
        e[k] = k < nd ? d[k] : 1;
    }
    for (k = no; k < nd; k++) {
        e[no - 1] *= d[k];
    }
    for (k = 0; k < no; k++) {
        out[k] = mrt_new(c, MRT_DOUBLE, 0, ix->nd, ix->dim);
        if (!out[k]) {
            return MRT_ERR;
        }
    }
    for (t = 0; t < ix->n; t++) {
        double v = mrt__getd(ix, t) - 1;
        for (k = 0; k < no - 1; k++) {
            double q = floor(v / (double)e[k]);
            mrt_re(out[k])[t] = v - q * (double)e[k] + 1;
            v = q;
        }
        mrt_re(out[no - 1])[t] = v + 1;
    }
    return 0;
}

/* ---- meshgrid / ndgrid ------------------------------------------------------------ */
/* output j of a grid: size d (nd), element (i_0, i_1, ...) = x[i_ax] */
static mrt_val *grid_out(mrt_ctx *c, const mrt_val *x, int nd, const mrt_int *d, int ax)
{
    int fast = x->cls == MRT_DOUBLE && !x->cplx && nd == 2 && ax < 2;
    mrt_val *y = fast ? mrt__new_nz(c, MRT_DOUBLE, 0, nd, d) : mrt__new_as(c, x, x->cplx, nd, d);
    mrt_int i[MRT_MAXND] = { 0 }, t;
    int k;
    if (!y) {
        return NULL;
    }
    if (fast) {
        /* real double grids: whole columns */
        const double *xs = (const double *)x->data;
        double *o = (double *)y->data;
        mrt_int r, q;
        for (q = 0; q < d[1]; q++) {
            if (ax == 0) {
                memcpy(o + q * d[0], xs, (size_t)d[0] * sizeof(double));
            } else {
                for (r = 0; r < d[0]; r++) {
                    o[r + q * d[0]] = xs[q];
                }
            }
        }
        return y;
    }
    for (t = 0; t < y->n; t++) {
        mrt__elcpy(y, t, x, i[ax], 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < d[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return y;
}

int mrt_bi_meshgrid(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *v[3];
    mrt_int d[3];
    int k, three, no = nout > 1 ? nout : 1;
    MRT_ARGS(1, 3, 3);
    v[0] = in[0];
    v[1] = nin >= 2 ? in[1] : in[0];
    v[2] = nin >= 3 ? in[2] : in[0];
    three = nin == 3 || (nin == 1 && no == 3);
    if (nin == 2 && no == 3) {
        return mrt_error(c, "MATLAB:meshgrid:NotEnoughInputs", "Not enough input arguments.");
    }
    d[0] = v[1]->n;
    d[1] = v[0]->n;
    d[2] = v[2]->n;
    for (k = 0; k < no; k++) {
        /* X varies along columns, Y along rows, Z along pages */
        out[k] = grid_out(c, v[k], three ? 3 : 2, d, k == 0 ? 1 : k == 1 ? 0 : 2);
        if (!out[k]) {
            return MRT_ERR;
        }
    }
    return 0;
}

int mrt_bi_ndgrid(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int d[MRT_MAXND];
    int k, no = nout > 1 ? nout : 1, nd;
    MRT_ARGS(1, -1, -1);
    nd = nin == 1 ? no : nin;
    if (nd > MRT_MAXND || no > nd) {
        return mrt_error(c, nd > MRT_MAXND ? "mrt:maxdims" : "MATLAB:TooManyOutputs",
                         nd > MRT_MAXND ? "Too many dimensions." : "Too many output arguments.");
    }
    for (k = 0; k < nd; k++) {
        d[k] = in[nin == 1 ? 0 : k]->n;
    }
    if (nd == 1) {
        d[1] = 1;
    }
    for (k = 0; k < no; k++) {
        out[k] = grid_out(c, in[nin == 1 ? 0 : k], nd < 2 ? 2 : nd, d, k);
        if (!out[k]) {
            return MRT_ERR;
        }
    }
    return 0;
}

/* ---- isequal / isequaln ------------------------------------------------------------- */
int mrt__isequal(const mrt_val *a, const mrt_val *b, int nan_equal)
{
    mrt_int k;
    if (!mrt_same_size(a, b)) {
        return 0;
    }
    if (num_like(a) && num_like(b)) {
        for (k = 0; k < a->n; k++) {
            double ar = mrt__getd(a, k), br = mrt__getd(b, k), ai = mrt__geti(a, k), bi = mrt__geti(b, k);
            if (nan_equal && isnan(ar) && isnan(br)) {
                ar = br = 0;
            }
            if (nan_equal && isnan(ai) && isnan(bi)) {
                ai = bi = 0;
            }
            if (ar != br || ai != bi) {
                return 0;
            }
        }
        return 1;
    }
    if (a->cls != b->cls) {
        return 0;
    }
    if (a->cls == MRT_CELL) {
        for (k = 0; k < a->n; k++) {
            if (!mrt__isequal(mrt_cells(a)[k], mrt_cells(b)[k], nan_equal)) {
                return 0;
            }
        }
        return 1;
    }
    if (a->cls == MRT_STRUCT) {
        int j;
        if (a->nf != b->nf) {
            return 0;
        }
        for (j = 0; j < a->nf; j++) {
            int f = mrt__field_index(b, a->fn[j]);
            if (f < 0) {
                return 0;
            }
            for (k = 0; k < a->n; k++) {
                if (!mrt__isequal(((mrt_val **)a->data)[k * a->nf + j], ((mrt_val **)b->data)[k * b->nf + f], nan_equal)) {
                    return 0;
                }
            }
        }
        return 1;
    }
    if (a->cls == MRT_FUNC) {
        const mrt_fhandle *ha = (const mrt_fhandle *)a->data, *hb = (const mrt_fhandle *)b->data;
        return !ha->anon && !hb->anon && strcmp(ha->name, hb->name) == 0;
    }
    if (a->cls == MRT_OBJECT) {
        /* same class, data and properties */
        const mrt_object *oa = (const mrt_object *)a->data, *ob = (const mrt_object *)b->data;
        return strcmp(oa->cls, ob->cls) == 0 && mrt__isequal(oa->p, ob->p, nan_equal) &&
               mrt__isequal(oa->meta, ob->meta, nan_equal);
    }
    return 0;
}

static int isequal_bi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int nan_equal)
{
    int k, r = 1;
    MRT_ARGS(2, -1, 1);
    for (k = 1; k < nin && r; k++) {
        r = mrt__isequal(in[0], in[k], nan_equal);
    }
    return mrt__ret(out, mrt_bool_scalar(c, r));
}

int mrt_bi_isequal(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return isequal_bi(c, nout, out, nin, in, 0);
}

int mrt_bi_isequaln(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return isequal_bi(c, nout, out, nin, in, 1);
}

/* ---- accumarray(subs, val, sz, fun, fillval) --------------------------------------------- */
int mrt_bi_accumarray(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *S, *V;
    const mrt_val *fun = NULL;
    mrt_int n, nc, d[MRT_MAXND] = { 0 }, *lin = NULL, t, k;
    double fill = 0;
    int nd, j, rc = MRT_ERR;
    mrt_val *y = NULL;
    MRT_ARGS(2, 6, 1);
    S = in[0];
    V = in[1];
    if (!num_like(S) || S->nd > 2) {
        return mrt_error(c, "MATLAB:accumarray:InvalidSubs", "First input SUBS must contain positive integer subscripts.");
    }
    if (S->dim[1] == 1) {
        n = S->n;
        nc = 1;
    } else {
        n = S->dim[0];
        nc = S->dim[1];
    }
    if (nc > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    if (!num_like(V) || (V->n != 1 && V->n != n)) {
        return mrt_error(c, "MATLAB:accumarray:ValLen", "Second input VAL must be a vector with one element for each row in SUBS, or a scalar.");
    }
    for (j = 0; j < nc; j++) {
        d[j] = 0;
    }
    for (t = 0; t < n; t++) {
        for (j = 0; j < nc; j++) {
            double v = mrt__getd(S, t + j * n);
            if (!(v >= 1) || v != floor(v)) {
                return mrt_error(c, "MATLAB:accumarray:InvalidSubs", "First input SUBS must contain positive integer subscripts.");
            }
            if ((mrt_int)v > d[j]) {
                d[j] = (mrt_int)v;
            }
        }
    }
    nd = nc < 2 ? 2 : (int)nc;
    if (nc == 1) {
        d[1] = 1;
    }
    if (nin >= 3 && in[2]->n > 0) {
        const mrt_val *z = in[2];
        if (!num_like(z) || z->n < 2 || z->n < nc || z->n > MRT_MAXND) {
            return mrt_error(c, "MATLAB:accumarray:InvalidSz", "Third input SZ must be a full row vector with one element for each column of SUBS.");
        }
        for (j = 0; j < (int)z->n; j++) {
            mrt_int v = (mrt_int)mrt__getd(z, j);
            if (j < nc && v < d[j]) {
                return mrt_error(c, "MATLAB:accumarray:BadSz", "Third input SZ must be a full row vector with one element for each column of SUBS.");
            }
            d[j] = v;
        }
        nd = (int)z->n;
    }
    if (nin >= 4 && in[3]->n > 0) {
        if (in[3]->cls != MRT_FUNC) {
            return mrt_error(c, "MATLAB:accumarray:InvalidFun", "Fourth input FUN must be a function handle.");
        }
        fun = in[3];
    }
    if (nin >= 5) {
        if (in[4]->n != 1 || !num_like(in[4])) {
            return mrt_error(c, "MATLAB:accumarray:InvalidFillval", "Fifth input FILLVAL must be a scalar.");
        }
        fill = mrt__getd(in[4], 0);
    }
    lin = (mrt_int *)malloc((size_t)(n > 0 ? n : 1) * sizeof(mrt_int));
    if (!lin) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (t = 0; t < n; t++) {
        mrt_int q = 0, st = 1;
        for (j = 0; j < nc; j++) {
            q += ((mrt_int)mrt__getd(S, t + j * n) - 1) * st;
            st *= d[j];
        }
        lin[t] = q;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd, d);
    if (!y) {
        goto done;
    }
    if (!fun) {
        char *hit = (char *)calloc((size_t)(y->n > 0 ? y->n : 1), 1);
        if (!hit) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            goto done;
        }
        for (t = 0; t < n; t++) {
            mrt_re(y)[lin[t]] += mrt__getd(V, V->n == 1 ? 0 : t);
            hit[lin[t]] = 1;
        }
        for (k = 0; k < y->n; k++) {
            if (!hit[k]) {
                mrt_re(y)[k] = fill;
            }
        }
        free(hit);
    } else {
        /* fun applied to the values of each cell, in order of appearance */
        for (k = 0; k < y->n; k++) {
            mrt_int m = 0, q = 0;
            mrt_val *col, *r = NULL;
            for (t = 0; t < n; t++) {
                m += lin[t] == k;
            }
            if (!m) {
                mrt_re(y)[k] = fill;
                continue;
            }
            col = mrt_new2(c, MRT_DOUBLE, 0, m, 1);
            if (!col) {
                goto done;
            }
            for (t = 0; t < n; t++) {
                if (lin[t] == k) {
                    mrt_re(col)[q++] = mrt__getd(V, V->n == 1 ? 0 : t);
                }
            }
            if (mrt_feval(c, fun, 1, &r, 1, &col)) {
                mrt_free(col);
                goto done;
            }
            mrt_free(col);
            if (!r || r->n != 1 || !num_like(r)) {
                mrt_free(r);
                mrt_error(c, "MATLAB:accumarray:FunReturnSize", "The function FUN must return a scalar.");
                goto done;
            }
            mrt_re(y)[k] = mrt__getd(r, 0);
            mrt_free(r);
        }
    }
    rc = 0;
done:
    free(lin);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}
