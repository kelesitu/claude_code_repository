/*
 * mrt_conv2.c - conv2 as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_conv2.m in C.
 * The library file adds B(i,j)*A into a block of the full result for
 * each (i,j), j outer, i inner, starting from zeros; every element of the
 * result therefore gets its terms in that order, one addition per term.
 * The C code adds the same terms in the same order, but only into the
 * part of the full result that the shape keeps, so the results are the
 * bits the converted library file gives. It takes real double 2-D
 * arguments that are not empty and the shapes 'full', 'same' and
 * 'valid'; other inputs run the library file (conv2 calls no function,
 * so nothing has happened by then).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include <stdlib.h>
#include <string.h>

enum { S_FULL, S_SAME, S_VALID };

#define LIB() mrt__lib_call(c, "conv2", "ipcl_conv2", nout, out, nin, in)

static int real_double2(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx && v->nd == 2;
}

/* the shape as lower(s) and strcmp see it; -1: not one of the three */
static int shape_of(const mrt_val *v)
{
    char buf[8];
    mrt_int k;
    if (v->nd != 2 || v->dim[0] != 1 || v->n < 4 || v->n > 5) {
        return -1;
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch > 127) {
            return -1;
        }
        buf[k] = (char)(ch >= 'A' && ch <= 'Z' ? ch + ('a' - 'A') : ch);
    }
    buf[v->n] = '\0';
    if (strcmp(buf, "full") == 0) {
        return S_FULL;
    }
    if (strcmp(buf, "same") == 0) {
        return S_SAME;
    }
    if (strcmp(buf, "valid") == 0) {
        return S_VALID;
    }
    return -1;
}

/* size of conv2(A, B, shape) for A ma-by-na and B mb-by-nb (none 0) and
   the row and column of the full result where it starts */
static void out_size(int shape, mrt_int ma, mrt_int na, mrt_int mb, mrt_int nb,
                     mrt_int *mo, mrt_int *no, mrt_int *r0, mrt_int *c0)
{
    if (shape == S_FULL) {
        *mo = ma + mb - 1;
        *no = na + nb - 1;
        *r0 = 0;
        *c0 = 0;
    } else if (shape == S_SAME) {
        *mo = ma;
        *no = na;
        *r0 = mb / 2;
        *c0 = nb / 2;
    } else {
        *mo = ma - mb + 1 > 0 ? ma - mb + 1 : 0;
        *no = na - nb + 1 > 0 ? na - nb + 1 : 0;
        *r0 = mb - 1;
        *c0 = nb - 1;
    }
}

/* the window [r0, r0+mo) x [c0, c0+no) of the full convolution of A and B
   into C (mo*no, set here) */
static void conv_window(const double *A, mrt_int ma, mrt_int na, const double *B, mrt_int mb, mrt_int nb,
                        double *C, mrt_int mo, mrt_int no, mrt_int r0, mrt_int c0)
{
    mrt_int i, j, rr, cc;
    memset(C, 0, (size_t)mo * (size_t)no * sizeof(double));
    for (j = 0; j < nb; j++) {
        mrt_int clo = j > c0 ? j : c0;
        mrt_int chi = j + na < c0 + no ? j + na : c0 + no;
        if (clo >= chi) {
            continue;
        }
        for (i = 0; i < mb; i++) {
            double bij = B[i + j * mb];
            mrt_int rlo = i > r0 ? i : r0;
            mrt_int rhi = i + ma < r0 + mo ? i + ma : r0 + mo;
            if (rlo >= rhi) {
                continue;
            }
            for (cc = clo; cc < chi; cc++) {
                double *o = C + (cc - c0) * mo - r0;
                const double *a = A + (cc - j) * ma - i;
                for (rr = rlo; rr < rhi; rr++) {
                    o[rr] = o[rr] + bij * a[rr];
                }
            }
        }
    }
}

/* conv2(A, B, shape) of real double data; NULL with an error set */
static mrt_val *conv_real(mrt_ctx *c, const double *A, mrt_int ma, mrt_int na,
                          const double *B, mrt_int mb, mrt_int nb, int shape)
{
    mrt_int mo, no, r0, c0;
    mrt_val *C;
    out_size(shape, ma, na, mb, nb, &mo, &no, &r0, &c0);
    C = mrt_new2(c, MRT_DOUBLE, 0, mo, no);
    if (!C) {
        return NULL;
    }
    if (mo > 0 && no > 0) {
        conv_window(A, ma, na, B, mb, nb, mrt_re(C), mo, no, r0, c0);
    }
    return C;
}

int mrt_bi_conv2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int shape = S_FULL, m = nin;
    mrt_val *R;
    if (nin < 2 || nin > 4 || nout > 1) {
        return LIB();
    }
    if (in[nin - 1]->cls == MRT_CHAR) {
        shape = shape_of(in[nin - 1]);
        if (shape < 0) {
            return LIB();
        }
        m = nin - 1;
    }
    if (m == 2) {
        const mrt_val *A = in[0], *B = in[1];
        if (!real_double2(A) || !real_double2(B) || A->n == 0 || B->n == 0) {
            return LIB();
        }
        R = conv_real(c, mrt_re(A), A->dim[0], A->dim[1], mrt_re(B), B->dim[0], B->dim[1], shape);
    } else if (m == 3) {
        /* separable: columns with u(:), then rows with v(:).' */
        const mrt_val *u = in[0], *v = in[1], *A = in[2];
        mrt_val *T;
        if (u->cls != MRT_DOUBLE || u->cplx || v->cls != MRT_DOUBLE || v->cplx || !real_double2(A)
            || u->n == 0 || v->n == 0 || A->n == 0) {
            return LIB();
        }
        T = conv_real(c, mrt_re(A), A->dim[0], A->dim[1], mrt_re(u), u->n, 1, shape);
        if (!T) {
            return MRT_ERR;
        }
        if (T->n == 0) {
            mrt_free(T);
            return LIB();
        }
        R = conv_real(c, mrt_re(T), T->dim[0], T->dim[1], mrt_re(v), 1, v->n, shape);
        mrt_free(T);
    } else {
        return LIB();
    }
    if (!R) {
        return MRT_ERR;
    }
    out[0] = R;
    return 0;
}
