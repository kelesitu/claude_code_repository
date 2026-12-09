/*
 * ctrl_dc2d.c - c2d with zoh / foh of a continuous ss model whose delays
 * are not multiples of the sample time (exact, as MATLAB).
 *
 * Each delay T is k + f samples (k integer, 0 <= f < 1; within 1e4 eps of
 * an integer counts as that integer). The integer parts stay delays of the
 * discrete model; the fractional parts are discretized exactly for the
 * hold of the method (zoh: piecewise constant, foh: piecewise linear
 * through the samples):
 *
 *   input j, f > 0 : the delayed input changes inside the sample interval;
 *                    x[k+1] = Phi x[k] + N-1 u[k-1] + N0 u[k] + N1 u[k+1]
 *                    (N1 = 0 for zoh), one extra state u_j[k-1] per such
 *                    input, InputDelay k (round-16 reference: ss_in,
 *                    ss_2x2_inout, ss_int_io at Ts = 0.07: order + 1 each)
 *   output i, g > 0: y_i[k] = y_i(kT - gT) from the state at (k-1)T;
 *                    zoh: the row from x[k-1], u[k-1] (u[k-2] for the
 *                    fractional inputs), OutputDelay k + 1, no extra state;
 *                    foh: y also depends on u[k], one extra state per
 *                    output, OutputDelay k (reference: ss_2x2_inout)
 *   internal tau   : the fraction on the z side (an output of H), the w
 *                    inputs held; zoh: tau = k + 1, no extra state
 *                    (reference: ss_int, ss_int2, tf_fb_int at Ts = 0.07)
 *
 * The states: x - N1 u, then the extra input states, then (foh) the extra
 * output states.
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_delay.h"
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

void ctrl_delay_split(double T, double Ts, double *k, double *f)
{
    double x = T / Ts, r = floor(x + 0.5);
    if (fabs(x - r) <= 1e4 * 2.220446049250313e-16 * (x > 1.0 ? x : 1.0)) {
        *k = r;
        *f = 0.0;
    } else {
        *k = floor(x);
        *f = x - *k;
    }
}

/* e^{AL} and, for the input column b, g0 = int_0^L e^{A(L-s)} b (1 - s/L) ds,
 * g1 = int_0^L e^{A(L-s)} b s/L ds (expm of [A b 0; 0 0 1; 0 0 0] L) */
static int seg(double *E, double *g0, double *g1, const double *A, ctrl_int n, const double *b,
               double L, ctrl_arena *ar)
{
    ctrl_int N = n + 2, i, k;
    size_t mark = ctrl_arena_mark(ar);
    double *M, *F;
    int st;
    if (L <= 0.0) {
        for (k = 0; k < n * n; ++k) E[k] = 0.0;
        for (k = 0; k < n; ++k) { E[k + k * n] = 1.0; g0[k] = g1[k] = 0.0; }
        return CTRL_OK;
    }
    M = ctrl_arena_doubles(ar, N * N);
    F = ctrl_arena_doubles(ar, N * N);
    if (!M || !F) return CTRL_E_NOMEM;
    memset(M, 0, (size_t)(N * N) * sizeof(double));
    for (k = 0; k < n; ++k)
        for (i = 0; i < n; ++i) M[i + k * N] = A[i + k * n] * L;
    for (i = 0; i < n; ++i) M[i + n * N] = b[i] * L;
    M[n + (n + 1) * N] = L;
    st = ctrl_expm(F, N, M, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    ctrl__mcopy(n, n, F, N, E, n);
    for (i = 0; i < n; ++i) {
        double G1 = F[i + n * N], G2 = F[i + (n + 1) * N] / L;
        g0[i] = G1 - G2;
        g1[i] = G2;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* weights of u[k-1], u[k], u[k+1] in the held, delayed (by f samples) input
 * at time t in [0, T] of the interval [kT, (k+1)T]; left: the limit from
 * the left (zoh jumps at t = f T) */
static void coef(double c[3], int foh, double f, double t, double T, int left)
{
    /* t within 1e4 eps of the jump counts as the jump (delays such as
     * 3 * 0.1 s are rounded): the held value from there is the new one */
    double bp = f * T, tol = 1e4 * 2.220446049250313e-16 * T;
    c[0] = c[1] = c[2] = 0.0;
    if (!foh) {
        if (f > 0.0 && (t < bp - tol || (left && t <= bp + tol))) c[0] = 1.0;
        else c[1] = 1.0;
        return;
    }
    if (f > 0.0 && t <= bp) {
        double a = t / T - f + 1.0;
        c[0] = 1.0 - a;
        c[1] = a;
    } else {
        double a = t / T - f;
        c[1] = 1.0 - a;
        c[2] = a;
    }
}

/* S[m] (n each, m = 0, 1, 2 for u[k-1], u[k], u[k+1]): the contribution of
 * input column b to x(kT + Lend), x(kT) = 0 */
static int prop(double *S, const double *A, ctrl_int n, const double *b, int foh, double f,
                double T, double Lend, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double *E = ctrl_arena_doubles(ar, n * n + 1), *g0 = ctrl_arena_doubles(ar, n + 1);
    double *g1 = ctrl_arena_doubles(ar, n + 1), *t = ctrl_arena_doubles(ar, n + 1);
    double pts[3], cL[3], cR[3];
    ctrl_int np = 0, s, m, i;
    if (!E || !g0 || !g1 || !t) return CTRL_E_NOMEM;
    memset(S, 0, (size_t)(3 * n) * sizeof(double));
    pts[np++] = 0.0;
    if (f > 0.0 && f * T < Lend - 1e4 * 2.220446049250313e-16 * T) pts[np++] = f * T;
    pts[np++] = Lend;
    for (s = 0; s + 1 < np; ++s) {
        double t0 = pts[s], t1 = pts[s + 1];
        int st;
        coef(cL, foh, f, t0, T, 0);
        coef(cR, foh, f, t1, T, 1);
        if (!foh) memcpy(cR, cL, sizeof cL);
        st = seg(E, g0, g1, A, n, b, t1 - t0, ar);
        if (st) { ctrl_arena_release(ar, mark); return st; }
        for (m = 0; m < 3; ++m) {
            ctrl__gemm("N", "N", n, 1, n, 1.0, E, n, S + m * n, n, 0.0, t, n);
            for (i = 0; i < n; ++i) S[i + m * n] = t[i] + g0[i] * cL[m] + g1[i] * cR[m];
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_dsys_c2d_frac(ctrl_dsys *out, const ctrl_dsys *d, double T, int foh, ctrl_arena *ar)
{
    ctrl_ss H, R;
    ctrl_int n, m, p, nu, ny, nint, i, j, r, nxi = 0, neta = 0, N;
    double *fin, *kin, *fout, *kout, *Nm, *Es, *Q, *Phi, *row, *tmp;
    ctrl_int *xi, *eta;
    if (d->s.cls != CTRL_CLS_SS) return CTRL_E_ARG;
    if (ctrl_dsys_ts(d) != 0.0 || !(T > 0.0)) return CTRL_E_TS;
    CTRL_TRY(ctrl_dsys_check(d));
    CTRL_TRY(ctrl_ss_explicit(&H, &d->s.ss, ar));
    n = H.nx; m = H.nu; p = H.ny;
    nu = d->nu; ny = d->ny; nint = d->nint;
    fin = ctrl_arena_doubles(ar, m + 1);
    kin = ctrl_arena_doubles(ar, m + 1);
    fout = ctrl_arena_doubles(ar, p + 1);
    kout = ctrl_arena_doubles(ar, p + 1);
    xi = ctrl_arena_ints(ar, m + 1);
    eta = ctrl_arena_ints(ar, p + 1);
    if (!fin || !kin || !fout || !kout || !xi || !eta) return CTRL_E_NOMEM;
    for (j = 0; j < m; ++j) {
        fin[j] = kin[j] = 0.0;
        if (j < nu && d->Ti) ctrl_delay_split(d->Ti[j], T, &kin[j], &fin[j]);
        xi[j] = fin[j] > 0.0 ? n + nxi++ : -1;
    }
    for (i = 0; i < p; ++i) {
        double Tv = i < ny ? (d->To ? d->To[i] : 0.0) : d->tau[i - ny];
        ctrl_delay_split(Tv, T, &kout[i], &fout[i]);
    }
    for (i = 0; i < p; ++i) eta[i] = (foh && fout[i] > 0.0) ? n + nxi + neta++ : -1;
    N = n + nxi + neta;
    CTRL_TRY(ctrl_ss_alloc(&R, N, p, m, T, ar));
    Nm = ctrl_arena_doubles(ar, 3 * n * m + 1);     /* N-1, N0, N1 per input */
    Q = ctrl_arena_doubles(ar, 3 * n * m + 1);
    Phi = ctrl_arena_doubles(ar, n * n + 1);
    Es = ctrl_arena_doubles(ar, n * n + 1);
    row = ctrl_arena_doubles(ar, n + 1);
    tmp = ctrl_arena_doubles(ar, n + 1);
    if (!Nm || !Q || !Phi || !Es || !row || !tmp) return CTRL_E_NOMEM;
    if (n > 0) {
        double *b0 = ctrl_arena_doubles(ar, n);
        if (!b0) return CTRL_E_NOMEM;
        memset(b0, 0, (size_t)n * sizeof(double));
        CTRL_TRY(seg(Phi, tmp, row, H.A, n, b0, T, ar));
    }
    for (j = 0; j < m; ++j)
        if (n > 0) CTRL_TRY(prop(Nm + 3 * n * j, H.A, n, H.B + n * j, foh, fin[j], T, T, ar));
    /* the state x - N1 u and the extra input states */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) R.A[i + j * N] = Phi[i + j * n];
    for (j = 0; j < m; ++j) {
        const double *Nj = Nm + 3 * n * j;
        if (n > 0) ctrl__gemm("N", "N", n, 1, n, 1.0, Phi, n, Nj + 2 * n, n, 0.0, tmp, n);
        for (i = 0; i < n; ++i) R.B[i + j * N] = tmp[i] + Nj[n + i];
        if (xi[j] >= 0) {
            for (i = 0; i < n; ++i) R.A[i + xi[j] * N] = Nj[i];
            R.B[xi[j] + j * N] = 1.0;
        }
    }
    /* outputs */
    for (r = 0; r < p; ++r) {
        const double *Cr = H.C + r;     /* stride p */
        if (fout[r] == 0.0) {
            for (i = 0; i < n; ++i) R.C[r + i * p] = Cr[i * p];
            for (j = 0; j < m; ++j) {
                const double *Nj = Nm + 3 * n * j;
                double c[3], v = 0.0, Drj = H.D[r + j * p];
                coef(c, foh, fin[j], 0.0, T, 0);
                for (i = 0; i < n; ++i) v += Cr[i * p] * Nj[2 * n + i];
                R.D[r + j * p] = v + Drj * c[1];
                if (xi[j] >= 0) R.C[r + xi[j] * p] += Drj * c[0];
            }
        } else {
            double s = (1.0 - fout[r]) * T;
            if (n > 0) {
                double *b0 = ctrl_arena_doubles(ar, n), *g1 = ctrl_arena_doubles(ar, n);
                if (!b0 || !g1) return CTRL_E_NOMEM;
                memset(b0, 0, (size_t)n * sizeof(double));
                CTRL_TRY(seg(Es, tmp, g1, H.A, n, b0, s, ar));
            }
            for (i = 0; i < n; ++i) {           /* a = C_r e^{As} */
                double v = 0.0;
                ctrl_int k;
                for (k = 0; k < n; ++k) v += Cr[k * p] * Es[k + i * n];
                row[i] = v;
            }
            if (!foh) {
                for (i = 0; i < n; ++i) R.C[r + i * p] = row[i];
            } else {
                for (i = 0; i < n; ++i) R.A[eta[r] + i * N] = row[i];
                R.C[r + eta[r] * p] = 1.0;
            }
            for (j = 0; j < m; ++j) {
                const double *Nj = Nm + 3 * n * j;
                double c[3], w[3], Drj = H.D[r + j * p], aN1 = 0.0;
                ctrl_int k, q;
                if (n > 0) CTRL_TRY(prop(Q, H.A, n, H.B + n * j, foh, fin[j], T, s, ar));
                coef(c, foh, fin[j], s, T, 0);
                for (q = 0; q < 3; ++q) {
                    double v = 0.0;
                    for (k = 0; k < n; ++k) v += Cr[k * p] * Q[k + q * n];
                    w[q] = v + Drj * c[q];
                }
                for (k = 0; k < n; ++k) aN1 += row[k] * Nj[2 * n + k];
                if (!foh) {
                    /* y_r[k+1] = a x[k] + w0 u[k-1] + w1 u[k] (w2 = 0) */
                    R.D[r + j * p] = w[1];
                    if (xi[j] >= 0) R.C[r + xi[j] * p] = w[0];
                } else {
                    R.B[eta[r] + j * N] = aN1 + w[1];
                    if (xi[j] >= 0) R.A[eta[r] + xi[j] * N] = w[0];
                    R.D[r + j * p] = w[2];
                }
            }
            if (!foh) kout[r] += 1.0;
        }
    }
    memset(out, 0, sizeof *out);
    ctrl_sys_wrap_ss(&out->s, &R);
    out->ny = ny;
    out->nu = nu;
    out->nint = nint;
    out->Ti = ctrl_arena_doubles(ar, nu + 1);
    out->To = ctrl_arena_doubles(ar, ny + 1);
    out->tau = ctrl_arena_doubles(ar, nint + 1);
    if (!out->Ti || !out->To || !out->tau) return CTRL_E_NOMEM;
    for (j = 0; j < nu; ++j) out->Ti[j] = kin[j];
    for (i = 0; i < ny; ++i) out->To[i] = kout[i];
    for (i = 0; i < nint; ++i) out->tau[i] = kout[ny + i];
    if (nint == 0) out->tau = NULL;
    return CTRL_OK;
}
