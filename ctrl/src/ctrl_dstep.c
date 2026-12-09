/*
 * ctrl_dstep.c - step response of a continuous ss model with time delays
 * (input, output and internal delays) at arbitrary times.
 *
 * The model is diag(e^{-s To}) lft(H, diag(e^{-s tau})) diag(e^{-s Ti})
 * with H = [A, B1 B2; C1, D11 D12; C2, D21 D22] (inputs [u; w], outputs
 * [y; z], w(t) = z(t - tau) channel by channel). A unit step on input j at
 * t = 0 gives, with zero initial conditions,
 *   x' = A x + B1 e_j + B2 w,   y = C1 x + D11 e_j + D12 w,
 *   z = C2 x + D21 e_j + D22 w,   w_i(t) = z_i(t - tau_i)  (0 for t < tau_i),
 * and the input and output delays shift the result: y_ij(t) is the above
 * output i at t - Ti_j - To_i, the states at t - Ti_j.
 *
 * Method: nodes t_k = k h with h = tau_min / N, so that t - tau_i never
 * reaches past the last computed node. On each node interval the history
 * z(t - tau_i) is the cubic Hermite interpolant of the stored values and
 * slopes of z (left and right limits at the nodes, so that the jumps a
 * feedthrough D21 or D22 carries along the delays are kept exactly); a
 * step is split where t - tau_i crosses a node, and on each piece the
 * linear part is integrated exactly for this cubic input (exponential
 * integrator: expm of [A I 0 0 0; 0 0 I 0 0; 0 0 0 I 0; 0 0 0 0 I; 0] L
 * gives e^{AL} and the integrals of e^{A(L-s)} s^k / k!). The error is
 * that of the Hermite interpolation, O((h |lambda|)^4); h is at most
 * tau_min / 16, Tend / 2000 and 0.05 / |A|_1 (but at least Tend / 2e5).
 * At a jump the value is the right limit (MATLAB: y(T) after a step that
 * reaches the output at T).
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_delay.h"
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

typedef struct {
    ctrl_int n, nu, ny, m;              /* states, external u / y, delays  */
    const double *A, *B, *C, *D;        /* H (explicit), B: n x (nu + m)   */
    const double *tau;
    double h;
    ctrl_int N;                         /* nodes 0..N-1                    */
    double *X;                          /* N x n (row k: x(t_k))           */
    double *zL, *zR, *dL, *dR;          /* N x m: z and z' limits          */
    ctrl_int j;                         /* input column                    */
    /* the regular step pattern: nsub pieces of lengths sub[] */
    ctrl_int nsub;
    double sub[64];
    double *Phi[64], *P0[64], *Q[64];   /* e^{AL} (n x n), Gamma0 B1 (n x nu),
                                           [G0 G1 2G2 6G3] B2 (n x 4m) */
} dstep;

#define SNAP 1e-9

/* e^{AL}, Gamma0 B1, [Gamma0 1!Gamma1 2!Gamma2 3!Gamma3] B2 for length L */
static int pieces(double *Phi, double *P0, double *Q, const dstep *w, double L, ctrl_arena *ar)
{
    ctrl_int n = w->n, N5 = 5 * n, i, k, nB = w->nu + w->m;
    size_t mark = ctrl_arena_mark(ar);
    double *M = ctrl_arena_doubles(ar, N5 * N5), *F = ctrl_arena_doubles(ar, N5 * N5);
    static const double fact[4] = {1.0, 1.0, 2.0, 6.0};
    int st;
    if (n == 0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    if (!M || !F) return CTRL_E_NOMEM;
    memset(M, 0, (size_t)(N5 * N5) * sizeof(double));
    for (k = 0; k < n; ++k)
        for (i = 0; i < n; ++i) M[i + k * N5] = w->A[i + k * n] * L;
    for (k = 0; k < 4; ++k)
        for (i = 0; i < n; ++i) M[(k * n + i) + ((k + 1) * n + i) * N5] = L;
    st = ctrl_expm(F, N5, M, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    ctrl__mcopy(n, n, F, N5, Phi, n);
    /* P0 = Gamma0 B1 */
    ctrl__gemm("N", "N", n, w->nu, n, 1.0, F + n * N5, N5, w->B, n, 0.0, P0, n);
    for (k = 0; k < 4 && w->m > 0; ++k)
        ctrl__gemm("N", "N", n, w->m, n, fact[k], F + (k + 1) * n * N5, N5,
                   w->B + w->nu * n, n, 0.0, Q + k * n * w->m, n);
    (void)nB;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* Hermite cubic of channel i on the node interval [t_k, t_{k+1}], as
 * coefficients a[0..3] in theta = t - t_k */
static void hermite(double a[4], const dstep *w, ctrl_int i, ctrl_int k)
{
    double h = w->h, p0, p1, m0, m1;
    ctrl_int m = w->m;
    if (k < 0) { a[0] = a[1] = a[2] = a[3] = 0.0; return; }
    p0 = w->zR[k * m + i]; m0 = w->dR[k * m + i];
    p1 = w->zL[(k + 1) * m + i]; m1 = w->dL[(k + 1) * m + i];
    a[0] = p0;
    a[1] = m0;
    a[2] = 3.0 * (p1 - p0) / (h * h) - (2.0 * m0 + m1) / h;
    a[3] = 2.0 * (p0 - p1) / (h * h * h) + (m0 + m1) / (h * h);
}

/* z_i and z_i' at the past time s; side 0: left limit, 1: right limit */
static void hist(double *v, double *dv, const dstep *w, ctrl_int i, double s, int side)
{
    double q = s / w->h, a[4], th;
    ctrl_int r = (ctrl_int)floor(q + 0.5), m = w->m;
    if (fabs(q - (double)r) <= SNAP * (1.0 + fabs(q))) {
        if (r < 0) { *v = *dv = 0.0; return; }
        *v = side ? w->zR[r * m + i] : w->zL[r * m + i];
        *dv = side ? w->dR[r * m + i] : w->dL[r * m + i];
        return;
    }
    if (s < 0.0) { *v = *dv = 0.0; return; }
    r = (ctrl_int)floor(q);
    hermite(a, w, i, r);
    th = s - (double)r * w->h;
    *v = a[0] + th * (a[1] + th * (a[2] + th * a[3]));
    *dv = a[1] + th * (2.0 * a[2] + th * 3.0 * a[3]);
}

/* the history input on a piece [t0, t0 + L]: c[k*m + i] the coefficient
 * of sigma^k of w_i(t0 + sigma) */
static void piece_input(double *c, const dstep *w, double t0, double L)
{
    ctrl_int i, m = w->m;
    for (i = 0; i < m; ++i) {
        double smid = t0 + 0.5 * L - w->tau[i], a[4], th;
        ctrl_int r;
        if (smid < 0.0) {
            c[i] = c[m + i] = c[2 * m + i] = c[3 * m + i] = 0.0;
            continue;
        }
        r = (ctrl_int)floor(smid / w->h);
        hermite(a, w, i, r);
        th = t0 - w->tau[i] - (double)r * w->h;
        c[i] = a[0] + th * (a[1] + th * (a[2] + th * a[3]));
        c[m + i] = a[1] + th * (2.0 * a[2] + th * 3.0 * a[3]);
        c[2 * m + i] = a[2] + 3.0 * a[3] * th;
        c[3 * m + i] = a[3];
    }
}

/* x <- Phi x + P0 e_j + Q c */
static void advance(double *x, const double *Phi, const double *P0, const double *Q,
                    const double *c, const dstep *w, double *tmp)
{
    ctrl_int n = w->n, i;
    ctrl__gemm("N", "N", n, 1, n, 1.0, Phi, n, x, n, 0.0, tmp, n);
    for (i = 0; i < n; ++i) tmp[i] += P0[i + w->j * n];
    if (w->m > 0) ctrl__gemm("N", "N", n, 1, 4 * w->m, 1.0, Q, n, c, 4 * w->m, 1.0, tmp, n);
    memcpy(x, tmp, (size_t)n * sizeof(double));
}

/* split points of [0, L] (relative to the node t_k): where t - tau_i is
 * a node; returns the sorted piece ends (last = L) */
static ctrl_int split(double *ends, const dstep *w, double L)
{
    ctrl_int i, ne = 0, a, b;
    for (i = 0; i < w->m; ++i) {
        double f = w->tau[i] / w->h;
        f -= floor(f);
        if (f > SNAP && f < 1.0 - SNAP && f * w->h < L * (1.0 - SNAP)) ends[ne++] = f * w->h;
    }
    ends[ne++] = L;
    for (a = 1; a < ne; ++a)                    /* insertion sort, unique */
        for (b = a; b > 0 && ends[b] < ends[b - 1]; --b) {
            double t = ends[b]; ends[b] = ends[b - 1]; ends[b - 1] = t;
        }
    for (a = 0, b = 0; a < ne; ++a)
        if (b == 0 || ends[a] > ends[b - 1] * (1.0 + SNAP)) ends[b++] = ends[a];
    return b;
}

/* node values at t_k from x = X[k] */
static void node(dstep *w, ctrl_int k)
{
    ctrl_int n = w->n, m = w->m, i, r, side;
    double t = (double)k * w->h;
    const double *x = w->X + k * n;
    for (side = 0; side < 2; ++side) {
        double *z = (side ? w->zR : w->zL) + k * m, *dz = (side ? w->dR : w->dL) + k * m;
        double u = (k > 0 || side) ? 1.0 : 0.0;
        double wv[64], dw[64], xd[256];
        for (i = 0; i < m; ++i) hist(&wv[i], &dw[i], w, i, t - w->tau[i], side);
        /* x' = A x + B1 u e_j + B2 w */
        for (r = 0; r < n; ++r) {
            double s = u * w->B[r + w->j * n];
            ctrl_int c;
            for (c = 0; c < n; ++c) s += w->A[r + c * n] * x[c];
            for (c = 0; c < m; ++c) s += w->B[r + (w->nu + c) * n] * wv[c];
            xd[r] = s;
        }
        for (r = 0; r < m; ++r) {
            ctrl_int row = w->ny + r, c, p = w->ny + m;
            double s = u * w->D[row + w->j * p], ds = 0.0;
            for (c = 0; c < n; ++c) {
                s += w->C[row + c * p] * x[c];
                ds += w->C[row + c * p] * xd[c];
            }
            for (c = 0; c < m; ++c) {
                s += w->D[row + (w->nu + c) * p] * wv[c];
                ds += w->D[row + (w->nu + c) * p] * dw[c];
            }
            z[r] = s;
            dz[r] = ds;
        }
    }
}

/* state at the time s >= 0 (between nodes: partial step from the node
 * below) and the right-limit delayed input there */
static int state_at(double *x, double *wv, const dstep *w, double s, ctrl_arena *ar)
{
    ctrl_int n = w->n, m = w->m, k, i, np;
    double q = s / w->h, ends[66], t0, dv;
    k = (ctrl_int)floor(q + 0.5);
    if (fabs(q - (double)k) <= SNAP * (1.0 + fabs(q)) && k < w->N) {
        memcpy(x, w->X + k * n, (size_t)n * sizeof(double));
    } else {
        size_t mark = ctrl_arena_mark(ar);
        double *Phi, *P0, *Q, *c, *tmp, a = 0.0;
        k = (ctrl_int)floor(q);
        if (k >= w->N - 1) k = w->N - 1;
        Phi = ctrl_arena_doubles(ar, n * n + 1);
        P0 = ctrl_arena_doubles(ar, n * w->nu + 1);
        Q = ctrl_arena_doubles(ar, 4 * n * m + 1);
        c = ctrl_arena_doubles(ar, 4 * m + 1);
        tmp = ctrl_arena_doubles(ar, n + 1);
        if (!Phi || !P0 || !Q || !c || !tmp) return CTRL_E_NOMEM;
        memcpy(x, w->X + k * n, (size_t)n * sizeof(double));
        t0 = (double)k * w->h;
        np = split(ends, w, s - t0);
        for (i = 0; i < np; ++i) {
            double L = ends[i] - a;
            int st = pieces(Phi, P0, Q, w, L, ar);
            if (st) { ctrl_arena_release(ar, mark); return st; }
            piece_input(c, w, t0 + a, L);
            advance(x, Phi, P0, Q, c, w, tmp);
            a = ends[i];
        }
        ctrl_arena_release(ar, mark);
    }
    for (i = 0; i < m; ++i) hist(&wv[i], &dv, w, i, s - w->tau[i], 1);
    return CTRL_OK;
}

int ctrl_dsys_step(double *y, double *x, const ctrl_dsys *d, const double *t, ctrl_int nt,
                   ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    const ctrl_ss *H;
    ctrl_ss e;
    dstep w;
    ctrl_int ny = d->ny, nu = d->nu, n, m = d->nint, i, k, j, q;
    double Tend = 0.0, tmin, h0, nrm = 0.0, *c, *tmp, *xs, *wv;
    int st;
#define FAILR(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)
    if (d->s.cls != CTRL_CLS_SS || ctrl_dsys_ts(d) != 0.0) return CTRL_E_ARG;
    if (m > 64) return CTRL_E_NOTIMPL;
    H = &d->s.ss;
    if (H->E) {
        ctrl_int nx0 = H->nx;
        st = ctrl_ss_explicit(&e, H, ar);
        if (st) FAILR(st);
        if (x && e.nx != nx0) FAILR(CTRL_E_NOTIMPL);
        H = &e;
    }
    n = H->nx;
    if (n > 256) FAILR(CTRL_E_NOTIMPL);
    memset(&w, 0, sizeof(w));
    w.n = n; w.nu = nu; w.ny = ny; w.m = m;
    w.A = H->A; w.B = H->B; w.C = H->C; w.D = H->D; w.tau = d->tau;
    for (k = 0; k < nt; ++k)
        if (t[k] > Tend) Tend = t[k];
    if (Tend <= 0.0) Tend = 1.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i < n; ++i) s += fabs(H->A[i + j * n]);
        if (s > nrm) nrm = s;
    }
    tmin = HUGE_VAL;
    for (i = 0; i < m; ++i) {
        if (!(d->tau[i] > 0.0)) FAILR(CTRL_E_ARG);
        if (d->tau[i] < tmin) tmin = d->tau[i];
    }
    h0 = Tend / 2000.0;
    if (m > 0 && tmin / 16.0 < h0) h0 = tmin / 16.0;
    if (nrm > 0.0 && 0.05 / nrm < h0) h0 = 0.05 / nrm;
    if (h0 < Tend / 2e5) h0 = Tend / 2e5;
    if (m > 0) {
        if (h0 > tmin) h0 = tmin;
        w.h = tmin / ceil(tmin / h0 - SNAP);
    } else {
        w.h = h0;
    }
    w.N = (ctrl_int)ceil(Tend / w.h) + 2;
    w.X = ctrl_arena_doubles(ar, w.N * n + 1);
    w.zL = ctrl_arena_doubles(ar, w.N * m + 1);
    w.zR = ctrl_arena_doubles(ar, w.N * m + 1);
    w.dL = ctrl_arena_doubles(ar, w.N * m + 1);
    w.dR = ctrl_arena_doubles(ar, w.N * m + 1);
    c = ctrl_arena_doubles(ar, 4 * m + 1);
    tmp = ctrl_arena_doubles(ar, n + 1);
    xs = ctrl_arena_doubles(ar, n + 1);
    wv = ctrl_arena_doubles(ar, m + 1);
    if (!w.X || !w.zL || !w.zR || !w.dL || !w.dR || !c || !tmp || !xs || !wv) FAILR(CTRL_E_NOMEM);
    {
        double ends[66], a = 0.0;
        w.nsub = split(ends, &w, w.h);
        for (i = 0; i < w.nsub; ++i) {
            w.sub[i] = ends[i] - a;
            a = ends[i];
            w.Phi[i] = ctrl_arena_doubles(ar, n * n + 1);
            w.P0[i] = ctrl_arena_doubles(ar, n * nu + 1);
            w.Q[i] = ctrl_arena_doubles(ar, 4 * n * m + 1);
            if (!w.Phi[i] || !w.P0[i] || !w.Q[i]) FAILR(CTRL_E_NOMEM);
            st = pieces(w.Phi[i], w.P0[i], w.Q[i], &w, w.sub[i], ar);
            if (st) FAILR(st);
        }
    }
    for (j = 0; j < nu; ++j) {
        double Tj = d->Ti ? d->Ti[j] : 0.0;
        w.j = j;
        memset(w.X, 0, (size_t)n * sizeof(double));
        node(&w, 0);
        for (k = 0; k + 1 < w.N; ++k) {
            double a = 0.0, t0 = (double)k * w.h;
            memcpy(w.X + (k + 1) * n, w.X + k * n, (size_t)n * sizeof(double));
            for (i = 0; i < w.nsub; ++i) {
                piece_input(c, &w, t0 + a, w.sub[i]);
                advance(w.X + (k + 1) * n, w.Phi[i], w.P0[i], w.Q[i], c, &w, tmp);
                a += w.sub[i];
            }
            node(&w, k + 1);
        }
        for (q = 0; q < nt; ++q) {
            /* outputs: each at its own shifted time */
            for (i = 0; i < ny; ++i) {
                double s = t[q] - Tj - (d->To ? d->To[i] : 0.0), v;
                ctrl_int p = ny + m, cc;
                if (s < 0.0 && -s > SNAP * (w.h + fabs(t[q]))) {
                    y[q + nt * (i + ny * j)] = 0.0;
                    continue;
                }
                if (s < 0.0) s = 0.0;
                st = state_at(xs, wv, &w, s, ar);
                if (st) FAILR(st);
                v = H->D[i + j * p];
                for (cc = 0; cc < n; ++cc) v += H->C[i + cc * p] * xs[cc];
                for (cc = 0; cc < m; ++cc) v += H->D[i + (nu + cc) * p] * wv[cc];
                y[q + nt * (i + ny * j)] = v;
            }
            if (x) {
                double s = t[q] - Tj;
                if (s < 0.0 && -s > SNAP * (w.h + fabs(t[q]))) {
                    for (i = 0; i < n; ++i) x[q + nt * (i + n * j)] = 0.0;
                } else {
                    st = state_at(xs, wv, &w, s < 0.0 ? 0.0 : s, ar);
                    if (st) FAILR(st);
                    for (i = 0; i < n; ++i) x[q + nt * (i + n * j)] = xs[i];
                }
            }
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
#undef FAILR
}
