/*
 * mrt_query.c - size and class queries and class conversions: size,
 * numel, length, ndims, is* tests, class, double, logical, char, nnz.
 */
#include "mrt_internal.h"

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
    MRT_ARGS(1, 1, 1);
    return ret_num(out, c, (double)in[0]->n);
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
CLASS_TEST(mrt_bi_isfloat, x->cls == MRT_DOUBLE)
CLASS_TEST(mrt_bi_isnumeric, x->cls == MRT_DOUBLE)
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
int mrt_bi_char(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, -1, 1);
    x = in[0];
    if (nin > 1) {
        return mrt_error(c, "mrt:notImplemented", "char with several inputs is not implemented yet.");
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
