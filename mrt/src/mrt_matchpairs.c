/*
 * mrt_matchpairs.c - matchpairs as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_matchpairs.m
 * in C: the same (m+n)-by-(m+n) cost matrix (the bound for forbidden
 * pairs computed with the same sums), the same shortest augmenting path
 * (Hungarian) iterations with the same scalar operations and comparisons,
 * the same pair list, order and unmatched lists. The results are the
 * bits of the converted library file.
 *
 * Inputs the C code does not take run the library file instead (it calls
 * no function, so nothing has happened by then): a cost that is not a
 * real double 2-D matrix or is empty, an unmatched cost that is not a
 * finite real double scalar, a goal that is not 'min' or 'max' as a char
 * row, other argument counts, more than three outputs, a bound that is
 * not finite, and an augmenting step that finds no column (the library
 * file gives the error then).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define LIB() mrt__lib_call(c, "matchpairs", "ipcl_matchpairs", nout, out, nin, in)

/* lower(v) is "min" (0), "max" (1); -1: something else */
static int goal_of(const mrt_val *v)
{
    char b[4];
    mrt_int k;
    if (v->cls != MRT_CHAR || v->nd != 2 || v->dim[0] != 1 || v->n != 3) {
        return -1;
    }
    for (k = 0; k < 3; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch > 127) {
            return -1;
        }
        b[k] = (char)(ch >= 'A' && ch <= 'Z' ? ch + ('a' - 'A') : ch);
    }
    b[3] = '\0';
    return strcmp(b, "min") == 0 ? 0 : (strcmp(b, "max") == 0 ? 1 : -1);
}

/* col = hungarian(K) of the library file for the N-by-N matrix K
   (column-major); col[i] is the 1-based column of row i. Returns 0, or 1
   when a step finds no column (the library file errors there). The
   arrays of the library file are 1-based with an extra first column; here
   index j is the library file's j */
static int hungarian(const double *K, mrt_int N, mrt_int *col, double *u, double *v, double *minv,
                     mrt_int *p, mrt_int *way, char *used)
{
    mrt_int i, j, j0, j1, i0;
    for (j = 0; j <= N; j++) {
        u[j] = 0.0;
        v[j] = 0.0;
        p[j] = 0;
        way[j] = 0;
    }
    /* (u, v, p, way: the library file's u(j), v(j), ... are u[j - 1], ...) */
    for (i = 1; i <= N; i++) {
        p[0] = i;
        j0 = 1;
        for (j = 0; j <= N; j++) {
            minv[j] = INFINITY;
            used[j] = 0;
        }
        for (;;) {
            double delta = INFINITY;
            used[j0 - 1] = 1;
            i0 = p[j0 - 1];
            j1 = 0;
            for (j = 2; j <= N + 1; j++) {
                if (!used[j - 1]) {
                    double cur = K[(i0 - 1) + (j - 2) * N] - u[i0] - v[j - 1];
                    if (cur < minv[j - 1]) {
                        minv[j - 1] = cur;
                        way[j - 1] = j0;
                    }
                    if (minv[j - 1] < delta) {
                        delta = minv[j - 1];
                        j1 = j;
                    }
                }
            }
            for (j = 1; j <= N + 1; j++) {
                if (used[j - 1]) {
                    u[p[j - 1]] = u[p[j - 1]] + delta;
                    v[j - 1] = v[j - 1] - delta;
                } else {
                    minv[j - 1] = minv[j - 1] - delta;
                }
            }
            if (j1 == 0) {
                return 1;      /* p(0): the library file's index error */
            }
            j0 = j1;
            if (p[j0 - 1] == 0) {
                break;
            }
        }
        for (;;) {
            j1 = way[j0 - 1];
            p[j0 - 1] = p[j1 - 1];
            j0 = j1;
            if (j0 == 1) {
                break;
            }
        }
    }
    for (i = 0; i < N; i++) {
        col[i] = 0;
    }
    for (j = 2; j <= N + 1; j++) {
        if (p[j - 1] > 0) {
            col[p[j - 1] - 1] = j - 1;
        }
    }
    return 0;
}

/* setdiff((1:k)', taken): the indices not taken, ascending; a column, or
   a row when k is 1 ((1:1)' is a row: setdiff keeps the shape of a row A) */
static mrt_val *unmatched(mrt_ctx *c, mrt_int k, const char *taken)
{
    mrt_int i, cnt = 0;
    mrt_val *r;
    for (i = 0; i < k; i++) {
        cnt += !taken[i];
    }
    r = k == 1 ? mrt_new2(c, MRT_DOUBLE, 0, 1, cnt) : mrt_new2(c, MRT_DOUBLE, 0, cnt, 1);
    if (!r) {
        return NULL;
    }
    cnt = 0;
    for (i = 0; i < k; i++) {
        if (!taken[i]) {
            mrt_re(r)[cnt++] = (double)(i + 1);
        }
    }
    return r;
}

int mrt_bi_matchpairs(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *C0;
    double cu, big, s;
    mrt_int m, n, N, i, j, k, npair = 0;
    int goal = 0, first, rc = MRT_ERR;
    double *Cost = NULL, *K = NULL, *u, *v, *minv;
    char *fin = NULL, *used, *rtak, *ctak;
    mrt_int *col = NULL, *p, *way, *rowof;
    mrt_val *M = NULL, *uR = NULL, *uC = NULL;

    if (nin < 2 || nin > 3 || nout > 3) {
        return LIB();
    }
    C0 = in[0];
    if (C0->cls != MRT_DOUBLE || C0->cplx || C0->nd != 2 || C0->n == 0 || !(in[1]->cls == MRT_DOUBLE) ||
        in[1]->cplx || in[1]->n != 1 || !isfinite(mrt_re(in[1])[0])) {
        return LIB();
    }
    if (nin == 3 && (goal = goal_of(in[2])) < 0) {
        return LIB();
    }
    m = C0->dim[0];
    n = C0->dim[1];
    N = m + n;
    cu = mrt_re(in[1])[0];
    Cost = (double *)malloc((size_t)(m * n) * sizeof(double));
    fin = (char *)malloc((size_t)(m * n) + 3 * (size_t)(N + 1));
    K = (double *)malloc(((size_t)N * (size_t)N + 4 * (size_t)(N + 1)) * sizeof(double));
    col = (mrt_int *)malloc((size_t)(4 * N + 4) * sizeof(mrt_int));
    if (!Cost || !fin || !K || !col) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        goto done;
    }
    used = fin + m * n;
    rtak = used + (N + 1);
    ctak = rtak + (N + 1);
    u = K + (size_t)N * (size_t)N;
    v = u + (N + 1);
    minv = v + (N + 1);
    p = col + N;
    way = p + (N + 1);
    rowof = way + (N + 1);
    /* 'max': Cost = -Cost, costUnmatched = -costUnmatched; NaN costs are
       Inf; fin = isfinite(Cost) */
    for (k = 0; k < m * n; k++) {
        double x = mrt_re(C0)[k];
        if (goal == 1) {
            x = -x;
        }
        if (isnan(x)) {
            x = INFINITY;
        }
        Cost[k] = x;
        fin[k] = (char)(isfinite(x) != 0);
    }
    if (goal == 1) {
        cu = -cu;
    }
    /* big = 2 * (sum(abs(Cost(fin))) + abs(costUnmatched) * N) + 1 */
    s = 0.0;
    first = 1;
    for (k = 0; k < m * n; k++) {
        if (fin[k]) {
            if (first) {
                s = fabs(Cost[k]);
                first = 0;
            } else {
                s += fabs(Cost[k]);
            }
        }
    }
    big = 2.0 * (s + fabs(cu) * (double)N) + 1.0;
    if (!isfinite(big)) {
        rc = MRT_LIB;
        goto done;
    }
    /* K = [Cost (forbidden: big), unmatched rows; unmatched columns, 0] */
    for (k = 0; k < N * N; k++) {
        K[k] = big;
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i < m; i++) {
            K[i + j * N] = fin[i + j * m] ? Cost[i + j * m] : big;
        }
    }
    for (i = 0; i < m; i++) {
        K[i + (n + i) * N] = cu;
    }
    for (j = 0; j < n; j++) {
        K[(m + j) + j * N] = cu;
    }
    for (j = n; j < N; j++) {
        for (i = m; i < N; i++) {
            K[i + j * N] = 0.0;
        }
    }
    if (hungarian(K, N, col, u, v, minv, p, way, used)) {
        rc = MRT_LIB;
        goto done;
    }
    /* the pairs (i, col(i)) with a real cost; sorted by column (the
       columns differ), so rowof[j] is the row of column j, or 0 */
    for (j = 0; j <= n; j++) {
        rowof[j] = 0;
    }
    for (i = 0; i < m; i++) {
        j = col[i];
        if (j < 1) {
            rc = MRT_LIB;      /* (a perfect assignment has none) */
            goto done;
        }
        if (j <= n && fin[i + (j - 1) * m] && K[i + (j - 1) * N] < big) {
            rowof[j] = i + 1;
            npair++;
        }
    }
    memset(rtak, 0, (size_t)(N + 1));
    memset(ctak, 0, (size_t)(N + 1));
    M = mrt_new2(c, MRT_DOUBLE, 0, npair, 2);
    if (!M) {
        goto done;
    }
    k = 0;
    for (j = 1; j <= n; j++) {
        if (rowof[j]) {
            mrt_re(M)[k] = (double)rowof[j];
            mrt_re(M)[k + npair] = (double)j;
            rtak[rowof[j] - 1] = 1;
            ctak[j - 1] = 1;
            k++;
        }
    }
    if (nout > 1) {
        uR = unmatched(c, m, rtak);
        if (!uR) {
            goto done;
        }
    }
    if (nout > 2) {
        uC = unmatched(c, n, ctak);
        if (!uC) {
            goto done;
        }
    }
    out[0] = M;
    M = NULL;
    if (nout > 1) {
        out[1] = uR;
        uR = NULL;
    }
    if (nout > 2) {
        out[2] = uC;
        uC = NULL;
    }
    rc = 0;
done:
    mrt_free(M);
    mrt_free(uR);
    mrt_free(uC);
    free(Cost);
    free(fin);
    free(K);
    free(col);
    return rc == MRT_LIB ? LIB() : rc;
}
