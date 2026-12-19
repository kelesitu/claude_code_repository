/*
 * mrt_query.c - size and class queries and class conversions: size,
 * numel, length, ndims, is* tests, class, double, logical, char, nnz.
 */
#include "mrt_internal.h"

#include <stdlib.h>

#include <string.h>

static int ret_bool(mrt_val **out, mrt_ctx *c, int b)
{
    return mrt__ret(out, mrt_bool_scalar(c, b));
}

static int ret_num(mrt_val **out, mrt_ctx *c, double x)
{
    return mrt__ret(out, mrt_scalar(c, x));
}

/* size(x), size(x, dim), size(x, [d1 d2 ...]), [m, n, ...] = size(x) */
int mrt_bi_size(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_int k;
    MRT_ARGS(1, 2, -1);
    x = in[0];
    if (nin == 2) {
        const mrt_val *d = in[1];
        mrt_val *y;
        if (nout > 1) {
            return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
        }
        for (k = 0; k < d->n; k++) {
            double v = mrt__getd(d, k);
            if (d->cplx || v < 1 || v != floor(v) || (d->cls != MRT_DOUBLE && d->cls != MRT_LOGICAL)) {
                return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                                 "Dimension argument must be a positive integer scalar or a vector of positive integers.");
            }
        }
        if (d->n == 0 || !mrt_is_vector(d)) {
            return mrt_error(c, "MATLAB:getdimarg:dimensionMustBePositiveInteger",
                             "Dimension argument must be a positive integer scalar or a vector of positive integers.");
        }
        y = mrt_new2(c, MRT_DOUBLE, 0, 1, d->n);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < d->n; k++) {
            double v = mrt__getd(d, k);
            mrt_re(y)[k] = v <= x->nd ? (double)x->dim[(int)v - 1] : 1.0;
        }
        return mrt__ret(out, y);
    }
    if (nout <= 1) {
        mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, 1, x->nd);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < x->nd; k++) {
            mrt_re(y)[k] = (double)x->dim[k];
        }
        return mrt__ret(out, y);
    }
    for (k = 0; k < nout; k++) {
        double v;
        if (k < nout - 1) {
            v = k < x->nd ? (double)x->dim[k] : 1.0;
        } else {
            int j;
            v = 1.0;
            for (j = (int)k; j < x->nd; j++) {
                v *= (double)x->dim[j];
            }
        }
        out[k] = mrt_scalar(c, v);
        if (!out[k]) {
            return MRT_ERR;
        }
    }
    return 0;
}

int mrt_bi_numel(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double n = 1.0;
    int k;
    MRT_ARGS(1, -1, 1);
    if (nin == 1) {
        return ret_num(out, c, (double)in[0]->n);
    }
    /* numel(A, index1, ...): the number of elements A(index1, ...) would
       select (':' the extent of its dimension, the last one taking the
       rest) */
    for (k = 1; k < nin; k++) {
        const mrt_val *x = in[k];
        if (x->cls == MRT_CHAR && x->n == 1 && ((const mrt_char *)x->data)[0] == ':') {
            int d;
            if (k < nin - 1) {
                n *= (double)(k - 1 < in[0]->nd ? in[0]->dim[k - 1] : 1);
            } else {
                for (d = k - 1; d < in[0]->nd; d++) {
                    n *= (double)in[0]->dim[d];
                }
            }
        } else {
            n *= (double)x->n;
        }
    }
    return ret_num(out, c, n);
}

int mrt_bi_length(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int m = 0;
    int k;
    MRT_ARGS(1, 1, 1);
    if (in[0]->n > 0) {
        for (k = 0; k < in[0]->nd; k++) {
            if (in[0]->dim[k] > m) {
                m = in[0]->dim[k];
            }
        }
    }
    return ret_num(out, c, (double)m);
}

int mrt_bi_ndims(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_num(out, c, (double)in[0]->nd);
}

int mrt_bi_isempty(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_bool(out, c, in[0]->n == 0);
}

int mrt_bi_isscalar(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_bool(out, c, in[0]->n == 1);
}

int mrt_bi_isvector(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    return ret_bool(out, c, x->nd == 2 && (x->dim[0] == 1 || x->dim[1] == 1));
}

int mrt_bi_isrow(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_bool(out, c, in[0]->nd == 2 && in[0]->dim[0] == 1);
}

int mrt_bi_iscolumn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_bool(out, c, in[0]->nd == 2 && in[0]->dim[1] == 1);
}

int mrt_bi_ismatrix(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return ret_bool(out, c, in[0]->nd == 2);
}

#define CLASS_TEST(cname, expr) \
    int cname(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in) \
    { \
        const mrt_val *x; \
        MRT_ARGS(1, 1, 1); \
        x = in[0]; \
        return ret_bool(out, c, (expr)); \
    }

CLASS_TEST(mrt_bi_iscell, x->cls == MRT_CELL)
CLASS_TEST(mrt_bi_ischar, x->cls == MRT_CHAR)
CLASS_TEST(mrt_bi_isfloat, x->cls == MRT_DOUBLE || x->cls == MRT_SINGLE)
CLASS_TEST(mrt_bi_isnumeric, MRT_IS_NUM(x->cls))
CLASS_TEST(mrt_bi_islogical, x->cls == MRT_LOGICAL)
CLASS_TEST(mrt_bi_isstruct, x->cls == MRT_STRUCT)
CLASS_TEST(mrt_bi_isreal, !x->cplx && x->cls != MRT_CELL && x->cls != MRT_STRUCT && x->cls != MRT_FUNC)

int mrt_bi_class(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, mrt_str(c, mrt_class_name(in[0])));
}

static int conv_error(mrt_ctx *c, const char *to, const mrt_val *x)
{
    return mrt_error(c, "MATLAB:invalidConversion", "Conversion to %s from %s is not possible.", to,
                     mrt_class_name(x));
}

int mrt_bi_double(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls == MRT_DOUBLE) {
        if (!x->cplx) {
            return mrt__ret(out, mrt_ref((mrt_val *)x));
        }
        y = mrt_copy(c, x);
        if (!y || mrt_clean_complex(c, &y)) {
            mrt_free(y);
            return MRT_ERR;
        }
        return mrt__ret(out, y);
    }
    if (x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) {
        return conv_error(c, "double", x);
    }
    y = mrt__like(c, x, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        mrt_re(y)[k] = mrt__getd(x, k);
    }
    return mrt__ret(out, y);
}

int mrt_bi_logical(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls == MRT_LOGICAL) {
        return mrt__ret(out, mrt_ref((mrt_val *)x));
    }
    if (x->cls != MRT_DOUBLE && x->cls != MRT_CHAR) {
        return conv_error(c, "logical", x);
    }
    if (x->cplx) {
        return mrt_error(c, "MATLAB:nologicalcomplex", "Complex values cannot be converted to logicals.");
    }
    y = mrt__like(c, x, MRT_LOGICAL, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k);
        if (isnan(v)) {
            mrt_free(y);
            return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
        }
        mrt_lg(y)[k] = (mrt_bool)(v != 0.0);
    }
    return mrt__ret(out, y);
}

/* char(x) for one numeric or char array (cell / multi-argument forms are
   in the string functions) */
/* rows of one char() input: char matrices give their rows, numbers are
   converted, a cell gives the rows of each element; an empty input gives
   one blank row (several inputs only) */
static int char_rows(mrt_ctx *c, const mrt_val *x, int multi, mrt_val ***rows, mrt_int *nr, mrt_int *cap)
{
    mrt_val *cx = NULL;
    mrt_int r, m, w, k;
    if (x->cls == MRT_CELL) {
        for (k = 0; k < x->n; k++) {
            const mrt_val *e = mrt_cells(x)[k];
            if (e->cls != MRT_CHAR) {
                return mrt_error(c, "MATLAB:character:CellsMustContainChars", "Cell elements must be character arrays.");
            }
            if (char_rows(c, e, 1, rows, nr, cap)) {
                return MRT_ERR;
            }
        }
        return 0;
    }
    if (x->nd > 2) {
        return mrt_error(c, "MATLAB:char:invalidInputDims", "Inputs must be 2-D.");
    }
    if (x->cls == MRT_CHAR) {
        cx = mrt_ref((mrt_val *)x);
    } else if (mrt_bi_char(c, 1, &cx, 1, (mrt_val *const *)&x)) {
        return MRT_ERR;
    }
    m = cx->dim[0];
    w = cx->dim[1];
    if (cx->n == 0 && multi) {
        m = 1;
        w = 0;
    }
    for (r = 0; r < m; r++) {
        mrt_val *row;
        if (*nr == *cap) {
            mrt_int nc = *cap ? 2 * *cap : 8;
            mrt_val **t = (mrt_val **)realloc(*rows, (size_t)nc * sizeof(mrt_val *));
            if (!t) {
                mrt_free(cx);
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            *rows = t;
            *cap = nc;
        }
        row = mrt_new2(c, MRT_CHAR, 0, 1, w);
        if (!row) {
            mrt_free(cx);
            return MRT_ERR;
        }
        for (k = 0; k < w; k++) {
            mrt_ch(row)[k] = mrt_ch(cx)[r + k * cx->dim[0]];
        }
        (*rows)[(*nr)++] = row;
    }
    mrt_free(cx);
    return 0;
}

int mrt_bi_char(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, -1, 1);
    x = in[0];
    if (nin > 1 || x->cls == MRT_CELL) {
        mrt_val **rows = NULL;
        mrt_int nr = 0, cap = 0, w = 0, r;
        int j, rc = 0;
        for (j = 0; j < nin && !rc; j++) {
            if (in[j]->cls != MRT_CHAR && in[j]->cls != MRT_DOUBLE && in[j]->cls != MRT_CELL) {
                rc = conv_error(c, "char", in[j]);
            } else {
                rc = char_rows(c, in[j], nin > 1, &rows, &nr, &cap);
            }
        }
        y = NULL;
        if (!rc) {
            for (r = 0; r < nr; r++) {
                if (rows[r]->n > w) {
                    w = rows[r]->n;
                }
            }
            y = nr == 0 ? mrt_new2(c, MRT_CHAR, 0, 0, 0) : mrt_new2(c, MRT_CHAR, 0, nr, w);
            if (y) {
                for (r = 0; r < nr; r++) {
                    for (k = 0; k < w; k++) {
                        mrt_ch(y)[r + k * nr] = k < rows[r]->n ? mrt_ch(rows[r])[k] : (mrt_char)' ';
                    }
                }
            }
        }
        for (r = 0; r < nr; r++) {
            mrt_free(rows[r]);
        }
        free(rows);
        if (rc || !y) {
            return MRT_ERR;
        }
        return mrt__ret(out, y);
    }
    if (x->cls == MRT_CHAR) {
        return mrt__ret(out, mrt_ref((mrt_val *)x));
    }
    if (x->cls != MRT_DOUBLE) {
        return conv_error(c, "char", x);
    }
    if (x->cplx) {
        return mrt_error(c, "MATLAB:noConversionComplexToChar", "Complex values cannot be converted to chars");
    }
    y = mrt__like(c, x, MRT_CHAR, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt_re(x)[k];
        if (isnan(v) || v < 0) {
            v = 0;
        } else if (v > 65535) {
            v = 65535;
        }
        mrt_ch(y)[k] = (mrt_char)v;
    }
    return mrt__ret(out, y);
}

int mrt_bi_nnz(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_int k, n = 0;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Undefined function 'nnz' for input arguments of type '%s'.", mrt_class_name(x));
    }
    for (k = 0; k < x->n; k++) {
        if (mrt__getd(x, k) != 0.0 || mrt__geti(x, k) != 0.0) {
            n++;
        }
    }
    return ret_num(out, c, (double)n);
}
