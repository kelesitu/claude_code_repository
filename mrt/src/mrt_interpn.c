/*
 * mrt_interpn.c - interpn as a builtin.
 *
 * The steps of the library file matlab/faz1/kutuphane/ipcl_interpn.m in
 * C: the same segment search, the same weights and the same expressions
 * in the same order ('linear', 'nearest', and Keys' cubic convolution
 * with its extension beyond the edges), so the results are the bits the
 * converted library file gives. The C code takes real double grid
 * vectors, values, queries and extrapolation value; other inputs, and
 * inputs for which the library file stops with an error (too few grid
 * points, too few values or query elements, 'cubic' in other than 2 or
 * 3 dimensions), run the library file, which nothing here has changed
 * by then.
 */
#include "mrt_internal.h"
#include "mrt_gen.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NDMAX 32
enum { M_LIN, M_NEAR, M_CUB };

typedef struct {
    int nd;
    const double *g[NDMAX];
    mrt_int sz[NDMAX];
    const double *V;
    mrt_int s[NDMAX];      /* segments, from 1 */
    double t[NDMAX];
} grid;

static int real_double(const mrt_val *v)
{
    return v->cls == MRT_DOUBLE && !v->cplx;
}

/* seg of the library file: the segment of v (from 1) */
static mrt_int seg(const double *g, mrt_int n, double v)
{
    mrt_int lo, hi;
    if (v < g[1]) {
        return 1;
    }
    if (v >= g[n - 2]) {
        return n - 1;
    }
    lo = 1;
    hi = n;
    while (hi - lo > 1) {
        mrt_int mid = (lo + hi) / 2;
        if (v >= g[mid - 1]) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

/* V(lind(sz, p)) for subscripts p from 1 inside the grid */
static double at(const grid *G, const mrt_int *p)
{
    mrt_int li = p[0], m = 1;
    int k;
    for (k = 1; k < G->nd; k++) {
        m = m * G->sz[k - 1];
        li = li + (p[k] - 1) * m;
    }
    return G->V[li - 1];
}

/* lin of the library file: dimension d after the lower ones; off holds
   the offsets of the dimensions above d (those below are 0) */
static double lin(const grid *G, int d, mrt_int *off)
{
    double r0, r1, t;
    if (d == 0) {
        mrt_int p[NDMAX];
        int k;
        p[0] = G->s[0] + off[0];
        for (k = 1; k < G->nd; k++) {
            p[k] = G->s[k] + off[k];
        }
        return at(G, p);
    }
    r0 = lin(G, d - 1, off);
    off[d - 1] = 1;
    r1 = lin(G, d - 1, off);
    off[d - 1] = 0;
    t = G->t[d - 1];
    return (1 - t) * r0 + t * r1;
}

static double lin2(const double *V, mrt_int n1, mrt_int s1, mrt_int s2, double t1, double t2)
{
    mrt_int b = s1 + (s2 - 1) * n1;
    double r0 = (1 - t1) * V[b - 1] + t1 * V[b];
    double r1 = (1 - t1) * V[b + n1 - 1] + t1 * V[b + n1];
    return (1 - t2) * r0 + t2 * r1;
}

static double lin3(const double *V, mrt_int n1, mrt_int n2, mrt_int s1, mrt_int s2, mrt_int s3, double t1,
                   double t2, double t3)
{
    mrt_int m = n1 * n2;
    mrt_int b = s1 + (s2 - 1) * n1 + (s3 - 1) * m;
    double r00 = (1 - t1) * V[b - 1] + t1 * V[b];
    double r01 = (1 - t1) * V[b + n1 - 1] + t1 * V[b + n1];
    double r0 = (1 - t2) * r00 + t2 * r01;
    double r10 = (1 - t1) * V[b + m - 1] + t1 * V[b + m];
    double r11 = (1 - t1) * V[b + m + n1 - 1] + t1 * V[b + m + n1];
    double r1 = (1 - t2) * r10 + t2 * r11;
    return (1 - t3) * r0 + t3 * r1;
}

/* Keys' kernel, a = -0.5 */
static double keys(double s)
{
    const double a = -0.5;
    s = fabs(s);
    if (s <= 1) {
        return (a + 2) * s * s * s - (a + 3) * s * s + 1;
    }
    if (s < 2) {
        return a * s * s * s - 5 * a * s * s + 8 * a * s - 4 * a;
    }
    return 0;
}

/* vext of the library file: the grid value at p with the extension one
   node beyond each edge, the last dimension outside the grid first */
static double vext(const grid *G, const mrt_int *p)
{
    int k;
    for (k = G->nd - 1; k >= 0; k--) {
        mrt_int p0[NDMAX], p1[NDMAX], p2[NDMAX];
        if (p[k] < 1 || p[k] > G->sz[k]) {
            memcpy(p0, p, (size_t)G->nd * sizeof(mrt_int));
            memcpy(p1, p, (size_t)G->nd * sizeof(mrt_int));
            memcpy(p2, p, (size_t)G->nd * sizeof(mrt_int));
            if (p[k] < 1) {
                p0[k] = 1;
                p1[k] = 2;
                p2[k] = 3;
            } else {
                p0[k] = G->sz[k];
                p1[k] = G->sz[k] - 1;
                p2[k] = G->sz[k] - 2;
            }
            return 3 * vext(G, p0) - 3 * vext(G, p1) + vext(G, p2);
        }
    }
    return at(G, p);
}

static double cub2(const grid *G)
{
    mrt_int n1 = G->sz[0], n2 = G->sz[1];
    double r = 0;
    int i, j;
    for (j = -1; j <= 2; j++) {
        double wx = keys(G->t[1] - j);
        mrt_int jj = G->s[1] + j;
        double acc = 0;
        for (i = -1; i <= 2; i++) {
            mrt_int ii = G->s[0] + i;
            double v;
            if (ii >= 1 && ii <= n1 && jj >= 1 && jj <= n2) {
                v = G->V[ii + (jj - 1) * n1 - 1];
            } else {
                mrt_int p[2];
                p[0] = ii;
                p[1] = jj;
                v = vext(G, p);
            }
            acc = acc + keys(G->t[0] - i) * v;
        }
        r = r + wx * acc;
    }
    return r;
}

static double cub3(const grid *G)
{
    mrt_int n1 = G->sz[0], n2 = G->sz[1], n3 = G->sz[2];
    double r = 0;
    int i, j, l;
    for (l = -1; l <= 2; l++) {
        double wz = keys(G->t[2] - l);
        mrt_int ll = G->s[2] + l;
        double accz = 0;
        for (j = -1; j <= 2; j++) {
            double wx = keys(G->t[1] - j);
            mrt_int jj = G->s[1] + j;
            double acc = 0;
            for (i = -1; i <= 2; i++) {
                mrt_int ii = G->s[0] + i;
                double v;
                if (ii >= 1 && ii <= n1 && jj >= 1 && jj <= n2 && ll >= 1 && ll <= n3) {
                    v = G->V[ii + (jj - 1) * n1 + (ll - 1) * (n1 * n2) - 1];
                } else {
                    mrt_int p[3];
                    p[0] = ii;
                    p[1] = jj;
                    p[2] = ll;
                    v = vext(G, p);
                }
                acc = acc + keys(G->t[0] - i) * v;
            }
            accz = accz + wx * acc;
        }
        r = r + wz * accz;
    }
    return r;
}

/* the method text, lower case: M_*, or -1 (not plain ASCII text) */
static int method_of(const mrt_val *v)
{
    char buf[8];
    mrt_int k;
    if (v->n > 7 || v->nd != 2 || v->dim[0] != 1) {
        /* not 'nearest' or 'cubic' as strcmp sees it ('' too) */
        for (k = 0; k < v->n; k++) {
            if (mrt_ch(v)[k] > 127) {
                return -1;
            }
        }
        return M_LIN;
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch > 127) {
            return -1;
        }
        buf[k] = (char)(ch >= 'A' && ch <= 'Z' ? ch + ('a' - 'A') : ch);
    }
    buf[v->n] = '\0';
    if (strcmp(buf, "nearest") == 0) {
        return M_NEAR;
    }
    if (strcmp(buf, "cubic") == 0) {
        return M_CUB;
    }
    return M_LIN;
}

#define LIB() mrt__lib_call(c, "interpn", "ipcl_interpn", nout, out, nin, in)

int mrt_bi_interpn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int m = nin + 1, base, nd, method = M_LIN, d;
    double xval = NAN;
    mrt_int nq, k, prod = 1;
    grid G;
    mrt_val *Vq;
    double *vq;
    const double *q[NDMAX];
    if (nout > 1) {
        return LIB();
    }
    for (k = 0; k < nin; k++) {
        if (in[k]->cls == MRT_CHAR) {
            m = (int)k + 1;
            break;
        }
    }
    base = m - 1;
    if (nin > base + 1 && in[nin - 1]->cls != MRT_CHAR) {
        if (!real_double(in[nin - 1]) || in[nin - 1]->n != 1) {
            return LIB();
        }
        xval = mrt_re(in[nin - 1])[0];
    } else if (m <= nin && nin > m) {
        return LIB();
    }
    if (base == 1 || base % 2 == 0 || base < 1) {
        return LIB();
    }
    nd = (base - 1) / 2;
    if (nd > NDMAX) {
        return LIB();
    }
    if (m <= nin) {
        method = method_of(in[m - 1]);
        if (method < 0) {
            return LIB();
        }
    }
    if (method == M_CUB && nd != 2 && nd != 3) {
        return LIB();
    }
    for (k = 0; k < base; k++) {
        if (!real_double(in[k])) {
            return LIB();
        }
    }
    G.nd = nd;
    for (d = 0; d < nd; d++) {
        G.g[d] = mrt_re(in[d]);
        G.sz[d] = in[d]->n;
        if (G.sz[d] < (method == M_CUB ? 3 : 2)) {
            return LIB();
        }
        if (prod > in[nd]->n / G.sz[d]) {
            return LIB();
        }
        prod *= G.sz[d];
    }
    G.V = mrt_re(in[nd]);
    nq = in[nd + 1]->n;
    for (d = 0; d < nd; d++) {
        q[d] = mrt_re(in[nd + 1 + d]);
        if (in[nd + 1 + d]->n < nq) {
            return LIB();
        }
    }
    Vq = mrt_new(c, MRT_DOUBLE, 0, in[nd + 1]->nd, in[nd + 1]->dim);
    if (!Vq) {
        return MRT_ERR;
    }
    vq = mrt_re(Vq);
    for (k = 0; k < nq; k++) {
        int outside = 0;
        for (d = 0; d < nd; d++) {
            double v = q[d][k];
            const double *gd = G.g[d];
            mrt_int n = G.sz[d], s;
            if (isnan(v) || v < gd[0] || v > gd[n - 1]) {
                outside = 1;
            }
            s = seg(gd, n, v);
            G.s[d] = s;
            G.t[d] = (v - gd[s - 1]) / (gd[s] - gd[s - 1]);
        }
        if (outside) {
            vq[k] = xval;
            continue;
        }
        if (method == M_NEAR) {
            mrt_int idx[NDMAX];
            for (d = 0; d < nd; d++) {
                double v = q[d][k];
                const double *gd = G.g[d];
                mrt_int s = G.s[d];
                idx[d] = (v - gd[s - 1]) < (gd[s] - v) ? s : s + 1;
            }
            vq[k] = at(&G, idx);
        } else if (method == M_CUB) {
            vq[k] = nd == 2 ? cub2(&G) : cub3(&G);
        } else if (nd == 2) {
            vq[k] = lin2(G.V, G.sz[0], G.s[0], G.s[1], G.t[0], G.t[1]);
        } else if (nd == 3) {
            vq[k] = lin3(G.V, G.sz[0], G.sz[1], G.s[0], G.s[1], G.s[2], G.t[0], G.t[1], G.t[2]);
        } else {
            mrt_int off[NDMAX];
            memset(off, 0, sizeof off);
            vq[k] = lin(&G, nd, off);
        }
    }
    out[0] = Vq;
    return 0;
}
