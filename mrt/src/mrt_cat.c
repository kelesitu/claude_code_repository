/*
 * mrt_cat.c - concatenation ([a, b], [a; b], cat) with MATLAB's class
 * and empty-array rules; repmat, kron, blkdiag.
 */
#include "mrt_internal.h"

#include <stdlib.h>
#include <string.h>

static int is_e00(const mrt_val *v)
{
    return v->nd == 2 && v->dim[0] == 0 && v->dim[1] == 0;
}

/* an empty array MATLAB drops without a word when its size does not fit
   (0x0, 0x1, 1x0, ...): every dimension 0 or 1 */
static int quiet_empty(const mrt_val *v)
{
    int k;
    if (v->n != 0) {
        return 0;
    }
    for (k = 0; k < v->nd; k++) {
        if (v->dim[k] > 1) {
            return 0;
        }
    }
    return 1;
}

/* struct b with the fields of proto in proto's order */
static int struct_fields_as(mrt_ctx *c, const mrt_val *proto, const mrt_val *b, mrt_val **out)
{
    int j, same = proto->nf == b->nf, ordered = 1;
    mrt_int i;
    mrt_val *y;
    *out = NULL;
    for (j = 0; same && j < proto->nf; j++) {
        int f = mrt__field_index(b, proto->fn[j]);
        same = f >= 0;
        ordered = ordered && f == j;
    }
    if (!same) {
        return mrt_error(c, "MATLAB:catenate:structFieldBad",
                         "Names of fields in structure arrays being concatenated do not match. Concatenation of "
                         "structure arrays requires that these arrays have the same set of fields.");
    }
    if (ordered) {
        *out = mrt_ref((mrt_val *)b);
        return 0;
    }
    y = mrt_new_struct(c, b->nd, b->dim, proto->nf, (const char *const *)proto->fn);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < b->n; i++) {
        for (j = 0; j < proto->nf; j++) {
            mrt_val *v = ((mrt_val **)b->data)[i * b->nf + mrt__field_index(b, proto->fn[j])];
            ((mrt_val **)y->data)[i * proto->nf + j] = mrt_ref(v);
        }
    }
    *out = y;
    return 0;
}

int mrt_cat(mrt_ctx *c, int dim, int n, mrt_val *const *in, mrt_val **out)
{
    int has_cell = 0, has_struct = 0, has_char = 0, has_logical = 0, has_double = 0, has_func = 0, cplx = 0;
    int has_single = 0;
    mrt_cls intcls = MRT_DOUBLE;   /* leftmost integer class, if any */
    int i, k, nd = 2, m = 0, ref = -1, rc = MRT_ERR;
    mrt_cls cls;
    mrt_val **v = NULL, *y = NULL;
    const mrt_val *proto = NULL;
    mrt_int d[MRT_MAXND], inner, outer, at, o;
    *out = NULL;
    if (dim < 0 || dim >= MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    for (i = 0; i < n; i++) {
        const mrt_val *x = in[i];
        if (x->cls == MRT_DOUBLE && is_e00(x)) {
            continue;   /* [] takes no part */
        }
        switch (x->cls) {
        case MRT_CELL: has_cell = 1; break;
        case MRT_STRUCT: has_struct = 1; if (!proto) { proto = x; } break;
        case MRT_CHAR: has_char = 1; break;
        case MRT_LOGICAL: has_logical = 1; break;
        case MRT_FUNC: has_func = 1; break;
        default:
            if (MRT_IS_INT(x->cls) && intcls == MRT_DOUBLE) {
                intcls = x->cls;
            } else if (x->cls == MRT_SINGLE) {
                has_single = 1;
            }
            has_double = 1;
            cplx |= x->cplx;
            break;
        }
    }
    if (has_func) {
        return mrt_error(c, "MATLAB:concatenation:functionHandle",
                         "Nonscalar arrays of function handles are not allowed; use cell arrays instead.");
    }
    /* MATLAB: char over integer over single over double; the leftmost
       integer class wins */
    cls = has_cell ? MRT_CELL : has_struct ? MRT_STRUCT : has_char ? MRT_CHAR : intcls != MRT_DOUBLE ? intcls :
          has_single ? MRT_SINGLE : has_double ? MRT_DOUBLE : has_logical ? MRT_LOGICAL : MRT_DOUBLE;
    if (cls == MRT_CHAR && has_logical) {
        return mrt_error(c, "MATLAB:UnableToConvert",
                         "The following error occurred converting from logical to char:\n"
                         "Conversion to char from logical is not possible.");
    }
    v = (mrt_val **)calloc((size_t)(n > 0 ? n : 1), sizeof(mrt_val *));
    if (!v) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    /* each input in the result class; [] (and, next to cells, any empty
       non-cell) is left out */
    for (i = 0; i < n; i++) {
        const mrt_val *x = in[i];
        if (x->cls == MRT_DOUBLE && is_e00(x)) {
            continue;
        }
        if (cls == MRT_CELL && x->cls != MRT_CELL) {
            if (x->n == 0) {
                continue;
            }
            v[m] = mrt_new2(c, MRT_CELL, 0, 1, 1);
            if (!v[m]) {
                goto done;
            }
            mrt_cells(v[m])[0] = mrt_ref((mrt_val *)x);
            m++;
            continue;
        }
        if (cls == MRT_STRUCT) {
            if (x->cls != MRT_STRUCT) {
                mrt_error(c, "MATLAB:invalidConversion", "Conversion to struct from %s is not possible.",
                          mrt_class_name(x));
                goto done;
            }
            if (struct_fields_as(c, proto, x, &v[m])) {
                goto done;
            }
            m++;
            continue;
        }
        if (cls == MRT_CELL) {
            v[m++] = mrt_ref((mrt_val *)x);
            continue;
        }
        if (mrt__convert(c, x, cls, cplx, &v[m])) {
            goto done;
        }
        m++;
    }
    for (i = 0; i < m; i++) {
        if (v[i]->nd > nd) {
            nd = v[i]->nd;
        }
        if (ref < 0 && v[i]->n > 0) {
            ref = i;
        }
    }
    if (dim + 1 > nd) {
        nd = dim + 1;
    }
    if (ref < 0) {
        /* all empty: the first one that is not a quiet empty sets the size */
        for (i = 0; i < m && quiet_empty(v[i]); i++) {
        }
        ref = i < m ? i : (m ? 0 : -1);
    }
    if (ref < 0) {
        /* nothing left: [] of the result class */
        mrt_int z[2];
        z[0] = 0;
        z[1] = 0;
        if (cls == MRT_STRUCT) {
            y = mrt_new_struct(c, 2, z, proto->nf, (const char *const *)proto->fn);
        } else {
            y = mrt_new(c, cls, cplx, 2, z);
        }
        rc = y ? 0 : MRT_ERR;
        goto done;
    }
    mrt__dims(v[ref], nd, d);
    d[dim] = 0;
    for (i = 0; i < m; i++) {
        mrt_int e[MRT_MAXND];
        int fits = 1;
        mrt__dims(v[i], nd, e);
        for (k = 0; k < nd; k++) {
            if (k != dim && e[k] != d[k]) {
                fits = 0;
            }
        }
        if (!fits) {
            if (v[i]->n != 0) {
                mrt_error(c, "MATLAB:catenate:dimensionMismatch",
                          "Dimensions of arrays being concatenated are not consistent.");
                goto done;
            }
            if (!quiet_empty(v[i])) {
                mrt_warning(c, "MATLAB:catenate:DimensionMismatch",
                            "Concatenation involving an empty array with an incorrect number of %s is ill-advised. "
                            "This may not be supported in a future release.", dim == 1 ? "rows" : "columns");
            }
            mrt_free(v[i]);
            v[i] = NULL;
            continue;
        }
        d[dim] += e[dim];
    }
    if (cls == MRT_STRUCT) {
        y = mrt_new_struct(c, nd, d, proto->nf, (const char *const *)proto->fn);
    } else {
        y = mrt_new(c, cls, cplx, nd, d);
    }
    if (!y) {
        goto done;
    }
    inner = 1;
    for (k = 0; k < dim; k++) {
        inner *= d[k];
    }
    outer = 1;
    for (k = dim + 1; k < nd; k++) {
        outer *= d[k];
    }
    at = 0;
    for (o = 0; o < outer; o++) {
        for (i = 0; i < m; i++) {
            mrt_int e[MRT_MAXND], chunk;
            if (!v[i]) {
                continue;
            }
            mrt__dims(v[i], nd, e);
            chunk = inner * e[dim];
            mrt__elcpy(y, at, v[i], o * chunk, chunk);
            at += chunk;
        }
    }
    rc = 0;
done:
    for (i = 0; i < n; i++) {
        mrt_free(v[i]);
    }
    free(v);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    *out = y;
    return 0;
}

int mrt_bi_horzcat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(0, -1, 1);
    return mrt_cat(c, 1, nin, in, out);
}

int mrt_bi_vertcat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(0, -1, 1);
    return mrt_cat(c, 0, nin, in, out);
}

int mrt_bi_cat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double d;
    MRT_ARGS(1, -1, 1);
    if (!mrt__is_intscalar(in[0]) || (d = mrt__getd(in[0], 0)) < 1) {
        return mrt_error(c, "MATLAB:catenate:invalidDimension", "Dimension for concatenation must be a positive integer.");
    }
    if (d > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    return mrt_cat(c, (int)d - 1, nin - 1, in + 1, out);
}

/* ---- repmat ------------------------------------------------------------------ */
int mrt_bi_repmat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_int r[MRT_MAXND], ad[MRT_MAXND], d[MRT_MAXND], i[MRT_MAXND], t;
    int k, nr, nd;
    mrt_val *y;
    MRT_ARGS(2, -1, 1);
    a = in[0];
    for (k = 0; k < MRT_MAXND; k++) {
        r[k] = 1;
    }
    if (nin == 2) {
        const mrt_val *s = in[1];
        if (s->cls != MRT_DOUBLE && s->cls != MRT_LOGICAL && s->cls != MRT_CHAR) {
            return mrt_error(c, "MATLAB:repmat:invalidReplications", "Replication factors must be a row vector of integers or integer scalars.");
        }
        if (s->n > MRT_MAXND) {
            return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
        }
        if (s->n == 1) {
            r[0] = r[1] = (mrt_int)mrt__getd(s, 0);
            nr = 2;
        } else {
            nr = (int)s->n;
            for (k = 0; k < nr; k++) {
                r[k] = (mrt_int)mrt__getd(s, k);
            }
        }
    } else {
        nr = nin - 1;
        if (nr > MRT_MAXND) {
            return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
        }
        for (k = 0; k < nr; k++) {
            if (in[k + 1]->n != 1) {
                return mrt_error(c, "MATLAB:repmat:invalidReplications",
                                 "Replication factors must be a row vector of integers or integer scalars.");
            }
            r[k] = (mrt_int)mrt__getd(in[k + 1], 0);
        }
    }
    for (k = 0; k < MRT_MAXND; k++) {
        if (r[k] < 0) {
            r[k] = 0;
        }
    }
    nd = a->nd > nr ? a->nd : nr;
    mrt__dims(a, nd, ad);
    for (k = 0; k < nd; k++) {
        d[k] = ad[k] * r[k];
        i[k] = 0;
    }
    if (a->cls != MRT_CELL && a->cls != MRT_STRUCT && a->cls != MRT_OBJECT && a->cls != MRT_FUNC) {
        y = mrt__new_nz(c, a->cls, a->cplx, nd, d);
    } else {
        y = mrt__new_as(c, a, a->cplx, nd, d);
    }
    if (!y) {
        return MRT_ERR;
    }
    if (a->cls != MRT_CELL && a->cls != MRT_STRUCT && a->cls != MRT_OBJECT && a->cls != MRT_FUNC &&
        y->n > 0) {
        /* plain data: each output column is the source column r[0] times */
        size_t es = mrt__esize(y), cb = (size_t)ad[0] * es;
        mrt_int j;
        for (t = 0; t < y->n; t += d[0]) {
            mrt_int q = 0, st = ad[0];
            char *dst = (char *)y->data + (size_t)t * es;
            const char *src;
            for (k = 1; k < nd; k++) {
                q += (i[k] % ad[k]) * st;
                st *= ad[k];
            }
            src = (const char *)a->data + (size_t)q * es;
            if (ad[0] == 1 && es == 8) {
                double v = *(const double *)src;
                for (j = 0; j < r[0]; j++) {
                    ((double *)dst)[j] = v;
                }
            } else {
                for (j = 0; j < r[0]; j++) {
                    memcpy(dst + (size_t)j * cb, src, cb);
                }
            }
            for (k = 1; k < nd; k++) {
                if (++i[k] < d[k]) {
                    break;
                }
                i[k] = 0;
            }
        }
        return mrt__ret(out, y);
    }
    for (t = 0; t < y->n; t++) {
        mrt_int q = 0, st = 1;
        for (k = 0; k < nd; k++) {
            q += (i[k] % ad[k]) * st;
            st *= ad[k];
        }
        mrt__elcpy(y, t, a, q, 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < d[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return mrt__ret(out, y);
}

/* ---- kron: reshape(reshape(A,[1 ma 1 na]) .* reshape(B,[mb 1 nb 1]), ma*mb, na*nb) */
static mrt_val *reshaped(mrt_ctx *c, const mrt_val *a, int nd, const mrt_int *d)
{
    mrt_val *y = mrt_copy(c, a);
    int k, ndo;
    mrt_int n;
    if (!y) {
        return NULL;
    }
    if (mrt__norm_dims(c, nd, d, &ndo, y->dim, &n)) {
        mrt_free(y);
        return NULL;
    }
    y->nd = ndo;
    for (k = ndo; k < MRT_MAXND; k++) {
        y->dim[k] = 1;
    }
    return y;
}

int mrt_bi_kron(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *A, *B;
    mrt_val *a = NULL, *b = NULL, *p[2], *k = NULL;
    mrt_int da[4], db[4], dk[2];
    int rc = MRT_ERR;
    MRT_ARGS(2, 2, 1);
    A = in[0];
    B = in[1];
    if (A->nd > 2 || B->nd > 2) {
        return mrt_error(c, "MATLAB:kron:TwoDInput", "Inputs must be 2-D.");
    }
    da[0] = 1;
    da[1] = A->dim[0];
    da[2] = 1;
    da[3] = A->dim[1];
    db[0] = B->dim[0];
    db[1] = 1;
    db[2] = B->dim[1];
    db[3] = 1;
    a = reshaped(c, A, 4, da);
    b = reshaped(c, B, 4, db);
    if (a && b) {
        p[0] = a;
        p[1] = b;
        if (mrt_call(c, "times", 1, &k, 2, p) == 0) {
            mrt_val *r;
            dk[0] = A->dim[0] * B->dim[0];
            dk[1] = A->dim[1] * B->dim[1];
            r = reshaped(c, k, 2, dk);
            if (r) {
                out[0] = r;
                rc = 0;
            }
        }
    }
    mrt_free(a);
    mrt_free(b);
    mrt_free(k);
    return rc;
}

/* ---- blkdiag ------------------------------------------------------------------ */
int mrt_bi_blkdiag(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int r = 0, q = 0, r0 = 0, c0 = 0;
    int i, cplx = 0, all_logical = 1;
    mrt_val *y;
    MRT_ARGS(0, -1, 1);
    if (nin == 1) {
        return mrt__ret(out, mrt_ref(in[0]));
    }
    for (i = 0; i < nin; i++) {
        const mrt_val *x = in[i];
        if (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) {
            return mrt_error(c, "MATLAB:blkdiag:invalidInput", "Inputs must be numeric or logical.");
        }
        if (x->nd > 2) {
            return mrt_error(c, "MATLAB:blkdiag:ndArray", "Inputs must be 2-D.");
        }
        cplx |= x->cplx;
        all_logical &= x->cls == MRT_LOGICAL;
        r += x->dim[0];
        q += x->dim[1];
    }
    y = mrt_new2(c, (nin > 0 && all_logical) ? MRT_LOGICAL : MRT_DOUBLE, cplx, r, q);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < nin; i++) {
        const mrt_val *x = in[i];
        mrt_int a, b;
        for (b = 0; b < x->dim[1]; b++) {
            for (a = 0; a < x->dim[0]; a++) {
                mrt_int s = a + b * x->dim[0], t = (r0 + a) + (c0 + b) * r;
                if (y->cls == MRT_LOGICAL) {
                    mrt_lg(y)[t] = mrt_lg(x)[s];
                } else if (cplx) {
                    mrt_cx(y)[2 * t] = mrt__getd(x, s);
                    mrt_cx(y)[2 * t + 1] = mrt__geti(x, s);
                } else {
                    mrt_re(y)[t] = mrt__getd(x, s);
                }
            }
        }
        r0 += x->dim[0];
        c0 += x->dim[1];
    }
    return mrt__ret(out, y);
}

/* ---- repelem ------------------------------------------------------------------ */
/* source index of each output position along one dimension of length len;
   r: scalar count or one count per element */
static mrt_int *repelem_map(mrt_ctx *c, const mrt_val *r, mrt_int len, mrt_int *outlen)
{
    mrt_int k, j, t = 0, *map;
    if (r->cls != MRT_DOUBLE && r->cls != MRT_LOGICAL && r->cls != MRT_CHAR) {
        mrt_error(c, "MATLAB:repelem:invalidReplications", "Replication factors must be a row vector of integers or integer scalars.");
        return NULL;
    }
    if (r->n != 1 && r->n != len) {
        mrt_error(c, "MATLAB:repelem:mismatchedReplications",
                  "Replication vector must have the same length as the dimension being replicated.");
        return NULL;
    }
    for (k = 0; k < r->n; k++) {
        double v = mrt__getd(r, k);
        if (!(v >= 0) || v != floor(v)) {
            mrt_error(c, "MATLAB:repelem:invalidReplications", "Replication factors must be a row vector of integers or integer scalars.");
            return NULL;
        }
        t += (mrt_int)v * (r->n == 1 ? len : 1);
    }
    map = (mrt_int *)malloc(sizeof(mrt_int) * (size_t)(t > 0 ? t : 1));
    if (!map) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    t = 0;
    for (k = 0; k < len; k++) {
        mrt_int cnt = (mrt_int)mrt__getd(r, r->n == 1 ? 0 : k);
        for (j = 0; j < cnt; j++) {
            map[t++] = k;
        }
    }
    *outlen = t;
    return map;
}

int mrt_bi_repelem(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_int *map[MRT_MAXND], ad[MRT_MAXND], d[MRT_MAXND], i[MRT_MAXND], t;
    int k, nd, nr, rc = MRT_ERR;
    mrt_val *y = NULL;
    MRT_ARGS(2, -1, 1);
    a = in[0];
    for (k = 0; k < MRT_MAXND; k++) {
        map[k] = NULL;
    }
    if (nin == 2) {
        mrt_int len;
        int vd;
        if (a->nd > 2 || (a->dim[0] != 1 && a->dim[1] != 1)) {
            return mrt_error(c, "MATLAB:repelem:invalidInputsVector",
                             "The first input must be a vector when using two input arguments.");
        }
        vd = (a->dim[0] != 1) ? 0 : 1;   /* column vector: along rows; row or scalar: along columns */
        map[vd] = repelem_map(c, in[1], a->n, &len);
        if (!map[vd]) {
            return MRT_ERR;
        }
        nd = 2;
        d[0] = vd == 0 ? len : 1;
        d[1] = vd == 1 ? len : 1;
        ad[0] = a->dim[0];
        ad[1] = a->dim[1];
    } else {
        nr = nin - 1;
        if (nr > MRT_MAXND) {
            return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
        }
        nd = a->nd > nr ? a->nd : nr;
        mrt__dims(a, nd, ad);
        for (k = 0; k < nd; k++) {
            if (k < nr) {
                map[k] = repelem_map(c, in[k + 1], ad[k], &d[k]);
                if (!map[k]) {
                    goto done;
                }
            } else {
                d[k] = ad[k];
            }
        }
    }
    y = mrt__new_as(c, a, a->cplx, nd, d);
    if (!y) {
        goto done;
    }
    for (k = 0; k < nd; k++) {
        i[k] = 0;
    }
    for (t = 0; t < y->n; t++) {
        mrt_int q = 0, st = 1;
        for (k = 0; k < nd; k++) {
            q += (map[k] ? map[k][i[k]] : i[k]) * st;
            st *= ad[k];
        }
        mrt__elcpy(y, t, a, q, 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < d[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    rc = 0;
done:
    for (k = 0; k < MRT_MAXND; k++) {
        free(map[k]);
    }
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- bsxfun: both inputs expanded to the common size, then one call ---------- */
static mrt_val *expand_to(mrt_ctx *c, const mrt_val *a, int nd, const mrt_int *d)
{
    mrt_int ad[MRT_MAXND], i[MRT_MAXND], t;
    int k;
    mrt_val *y;
    mrt__dims(a, nd, ad);
    y = mrt__new_as(c, a, a->cplx, nd, d);
    if (!y) {
        return NULL;
    }
    for (k = 0; k < nd; k++) {
        i[k] = 0;
    }
    for (t = 0; t < y->n; t++) {
        mrt_int q = 0, st = 1;
        for (k = 0; k < nd; k++) {
            q += (ad[k] == 1 ? 0 : i[k]) * st;
            st *= ad[k];
        }
        mrt__elcpy(y, t, a, q, 1);
        for (k = 0; k < nd; k++) {
            if (++i[k] < d[k]) {
                break;
            }
            i[k] = 0;
        }
    }
    return y;
}

int mrt_bi_bsxfun(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int ad[MRT_MAXND], bd[MRT_MAXND], d[MRT_MAXND];
    mrt_val *x[2] = {NULL, NULL};
    int k, nd, rc;
    MRT_ARGS(3, 3, 1);
    if (in[0]->cls != MRT_FUNC) {
        return mrt_error(c, "MATLAB:bsxfun:invalidFunctionHandle", "First argument must be a function handle.");
    }
    nd = in[1]->nd > in[2]->nd ? in[1]->nd : in[2]->nd;
    mrt__dims(in[1], nd, ad);
    mrt__dims(in[2], nd, bd);
    for (k = 0; k < nd; k++) {
        if (ad[k] != bd[k] && ad[k] != 1 && bd[k] != 1) {
            return mrt_error(c, "MATLAB:bsxfun:arrayDimensionsMustMatch",
                             "Non-singleton dimensions of the two input arrays must match each other.");
        }
        d[k] = ad[k] == 1 ? bd[k] : ad[k];
    }
    x[0] = expand_to(c, in[1], nd, d);
    x[1] = x[0] ? expand_to(c, in[2], nd, d) : NULL;
    rc = x[1] ? mrt_feval(c, in[0], 1, out, 2, x) : MRT_ERR;
    mrt_free(x[0]);
    mrt_free(x[1]);
    return rc;
}

/* [lower, upper] = bandwidth(A), bandwidth(A, 'lower' | 'upper'): the
   lower and upper bandwidth of a 2-D matrix (models go to the Control
   layer through the object dispatch) */
int mrt_bi_bandwidth(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_int m, n, i, j, lo = 0, up = 0;
    int which = 0;                   /* 0 both, 1 lower, 2 upper */
    char t[8];
    MRT_ARGS(1, 2, nin == 2 ? 1 : 2);
    a = in[0];
    if ((a->cls != MRT_DOUBLE && a->cls != MRT_LOGICAL && a->cls != MRT_CHAR) || a->nd > 2) {
        return mrt_error(c, "MATLAB:bandwidth:inputMustBe2DNumeric",
                         "First input must be a 2-D numeric or logical matrix.");
    }
    if (nin == 2) {
        if (in[1]->cls != MRT_CHAR || mrt_get_string(c, in[1], t, sizeof t) ||
            (strcmp(t, "lower") != 0 && strcmp(t, "upper") != 0)) {
            mrt_clear_error(c);
            return mrt_error(c, "MATLAB:bandwidth:invalidType",
                             "Second input must be 'lower' or 'upper'.");
        }
        which = t[0] == 'l' ? 1 : 2;
    }
    m = a->dim[0];
    n = a->n > 0 ? a->n / m : 0;
    for (j = 0; j < n; j++) {
        for (i = 0; i < m; i++) {
            mrt_int k = i + j * m;
            int nz = a->cplx ? (((const mrt_z *)a->data)[k].re != 0 || ((const mrt_z *)a->data)[k].im != 0)
                             : mrt__getd(a, k) != 0;
            if (nz) {
                if (i - j > lo) lo = i - j;
                if (j - i > up) up = j - i;
            }
        }
    }
    if (which) {
        return mrt__ret(out, mrt_scalar(c, (double)(which == 1 ? lo : up)));
    }
    if (mrt__ret(out, mrt_scalar(c, (double)lo))) {
        return MRT_ERR;
    }
    if (nout > 1 && mrt__ret(out + 1, mrt_scalar(c, (double)up))) {
        mrt_free(out[0]);
        out[0] = NULL;
        return MRT_ERR;
    }
    return 0;
}
