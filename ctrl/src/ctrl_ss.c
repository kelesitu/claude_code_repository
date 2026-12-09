/*
 * ctrl_ss.c - state-space models (explicit and descriptor): construction,
 * arithmetic, concatenation, indexing, interconnection, sminreal,
 * evaluation.
 *
 * State ordering follows MATLAB: states of the first operand first.
 * Descriptor models carry E (nx-by-nx); E == NULL means E = I (explicit).
 * When an explicit and a descriptor model are combined, the explicit
 * part contributes an identity block to E.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_ss.h"
#include "ctrl_internal.h"

#define LDX(s) ((s)->nx > 0 ? (s)->nx : 1)
#define LDY(s) ((s)->ny > 0 ? (s)->ny : 1)

/* ======================================================================
 * construction
 * ==================================================================== */

int ctrl_ss_alloc_e(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu, double Ts,
                    int has_e, ctrl_arena *ar)
{
    if (!s || !ar || nx < 0 || ny < 0 || nu < 0) return CTRL_E_ARG;
    s->nx = nx; s->ny = ny; s->nu = nu; s->Ts = Ts;
    s->A = ctrl_arena_doubles(ar, nx * nx);
    s->B = ctrl_arena_doubles(ar, nx * nu);
    s->C = ctrl_arena_doubles(ar, ny * nx);
    s->D = ctrl_arena_doubles(ar, ny * nu);
    s->E = has_e ? ctrl_arena_doubles(ar, nx * nx) : NULL;
    if (!s->A || !s->B || !s->C || !s->D || (has_e && !s->E)) return CTRL_E_NOMEM;
    memset(s->A, 0, (size_t)(nx * nx) * sizeof(double));
    memset(s->B, 0, (size_t)(nx * nu) * sizeof(double));
    memset(s->C, 0, (size_t)(ny * nx) * sizeof(double));
    memset(s->D, 0, (size_t)(ny * nu) * sizeof(double));
    if (s->E) memset(s->E, 0, (size_t)(nx * nx) * sizeof(double));
    return CTRL_OK;
}

int ctrl_ss_alloc(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu, double Ts,
                  ctrl_arena *ar)
{
    return ctrl_ss_alloc_e(s, nx, ny, nu, Ts, 0, ar);
}

int ctrl_ss_create_dss(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu,
                       const double *A, const double *B, const double *C,
                       const double *D, const double *E, double Ts, ctrl_arena *ar)
{
    CTRL_TRY(ctrl_ss_alloc_e(s, nx, ny, nu, Ts, E != NULL, ar));
    if (A) memcpy(s->A, A, (size_t)(nx * nx) * sizeof(double));
    if (B) memcpy(s->B, B, (size_t)(nx * nu) * sizeof(double));
    if (C) memcpy(s->C, C, (size_t)(ny * nx) * sizeof(double));
    if (D) memcpy(s->D, D, (size_t)(ny * nu) * sizeof(double));
    if (E) memcpy(s->E, E, (size_t)(nx * nx) * sizeof(double));
    return CTRL_OK;
}

int ctrl_ss_create(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu,
                   const double *A, const double *B, const double *C,
                   const double *D, double Ts, ctrl_arena *ar)
{
    return ctrl_ss_create_dss(s, nx, ny, nu, A, B, C, D, NULL, Ts, ar);
}

int ctrl_ss_static(ctrl_ss *s, ctrl_int ny, ctrl_int nu, const double *D,
                   double Ts, ctrl_arena *ar)
{
    return ctrl_ss_create(s, 0, ny, nu, NULL, NULL, NULL, D, Ts, ar);
}

int ctrl_ss_copy(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar)
{
    return ctrl_ss_create_dss(out, a->nx, a->ny, a->nu, a->A, a->B, a->C, a->D, a->E,
                              a->Ts, ar);
}

int ctrl_ss_is_static(const ctrl_ss *s)
{
    return s->nx == 0;
}

int ctrl_ss_is_descriptor(const ctrl_ss *s)
{
    return s->E != NULL;
}

static int ts2(const ctrl_ss *a, const ctrl_ss *b, double *ts)
{
    return ctrl_ts_combine(a->Ts, a->nx == 0, b->Ts, b->nx == 0, ts);
}

static int has_e2(const ctrl_ss *a, const ctrl_ss *b)
{
    return a->E != NULL || b->E != NULL;
}

/* write E (or I) of a into the square block of dst at offset off */
static void put_E(double *dst, ctrl_int ld, ctrl_int off, const ctrl_ss *a)
{
    ctrl_int n = a->nx, i, j;
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i)
            dst[(off + i) + (off + j) * ld] =
                a->E ? a->E[i + j * n] : (i == j ? 1.0 : 0.0);
}

/* out->E = blkdiag(E_a, E_b) when out has E */
static void E_blkdiag(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b)
{
    if (!out->E) return;
    memset(out->E, 0, (size_t)(out->nx * out->nx) * sizeof(double));
    put_E(out->E, out->nx, 0, a);
    put_E(out->E, out->nx, a->nx, b);
}

static int mtimes_into(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b);

/* ======================================================================
 * arithmetic
 * ==================================================================== */

int ctrl_ss_expand_ones(ctrl_ss *out, const ctrl_ss *a, ctrl_int p, ctrl_int m,
                        ctrl_arena *ar)
{
    /* SISO a -> p-by-m model a*ones(p,m) with shared states (MATLAB's
     * scalar expansion in plus/minus): B*ones(1,m), ones(p,1)*C, D*ones */
    ctrl_int n = a->nx, i, j;
    if (a->ny != 1 || a->nu != 1) return CTRL_E_DIM;
    if (p < 0 || m < 0) return CTRL_E_ARG;
    CTRL_TRY(ctrl_ss_alloc_e(out, n, p, m, a->Ts, a->E != NULL, ar));
    memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
    if (a->E) memcpy(out->E, a->E, (size_t)(n * n) * sizeof(double));
    for (j = 0; j < m; ++j)
        for (i = 0; i < n; ++i) out->B[i + j * n] = a->B[i];
    for (j = 0; j < n; ++j)
        for (i = 0; i < p; ++i) out->C[i + j * p] = a->C[j];
    for (i = 0; i < p * m; ++i) out->D[i] = a->D[0];
    return CTRL_OK;
}

int ctrl_ss_expand_diag(ctrl_ss *out, const ctrl_ss *a, ctrl_int k, ctrl_arena *ar)
{
    /* SISO a -> a*eye(k) as k copies on the diagonal (MATLAB's scalar
     * expansion in mtimes): states [x_1; ...; x_k] */
    ctrl_int n = a->nx, N, c, i, j;
    if (a->ny != 1 || a->nu != 1) return CTRL_E_DIM;
    if (k < 0) return CTRL_E_ARG;
    N = n * k;
    CTRL_TRY(ctrl_ss_alloc_e(out, N, k, k, a->Ts, a->E != NULL, ar));
    for (c = 0; c < k; ++c) {
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i)
                out->A[(c * n + i) + (c * n + j) * N] = a->A[i + j * n];
        if (out->E) put_E(out->E, N, c * n, a);
        for (i = 0; i < n; ++i) out->B[(c * n + i) + c * N] = a->B[i];
        for (j = 0; j < n; ++j) out->C[c + (c * n + j) * k] = a->C[j];
        out->D[c + c * k] = a->D[0];
    }
    return CTRL_OK;
}

static int is_siso(const ctrl_ss *s) { return s->ny == 1 && s->nu == 1; }

/* fill a preallocated out (nx = na+nb, same ny/nu as a and b) */
static void plus_minus_into(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, double sb)
{
    /* A = blkdiag(Aa, Ab), B = [Ba; Bb], C = [Ca, sb*Cb], D = Da + sb*Db */
    ctrl_int na = a->nx, nb = b->nx, n = na + nb, ny = a->ny, nu = a->nu, i;
    ctrl__mcopy(na, na, a->A, na, out->A, n);
    ctrl__mcopy(nb, nb, b->A, nb, out->A + na + na * n, n);
    ctrl__mcopy(na, nu, a->B, na, out->B, n);
    ctrl__mcopy(nb, nu, b->B, nb, out->B + na, n);
    ctrl__mcopy(ny, na, a->C, ny, out->C, ny);
    ctrl__mcopy_scaled(ny, nb, sb, b->C, ny, out->C + na * ny, ny);
    for (i = 0; i < ny * nu; ++i) out->D[i] = a->D[i] + sb * b->D[i];
    E_blkdiag(out, a, b);
}

static int plus_minus(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, double sb,
                      ctrl_arena *ar)
{
    double ts;
    ctrl_ss e;
    size_t mark;
    int st = CTRL_OK, expand_a, expand_b, he = has_e2(a, b);
    expand_a = is_siso(a) && !is_siso(b);
    expand_b = is_siso(b) && !is_siso(a);
    if (!expand_a && !expand_b && (a->ny != b->ny || a->nu != b->nu)) return CTRL_E_DIM;
    CTRL_TRY(ts2(a, b, &ts));
    if (expand_a) {
        CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, b->ny, b->nu, ts, he, ar));
        mark = ctrl_arena_mark(ar);
        st = ctrl_ss_expand_ones(&e, a, b->ny, b->nu, ar);
        if (st == CTRL_OK) plus_minus_into(out, &e, b, sb);
        ctrl_arena_release(ar, mark);
        return st;
    }
    if (expand_b) {
        CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, a->ny, a->nu, ts, he, ar));
        mark = ctrl_arena_mark(ar);
        st = ctrl_ss_expand_ones(&e, b, a->ny, a->nu, ar);
        if (st == CTRL_OK) plus_minus_into(out, a, &e, sb);
        ctrl_arena_release(ar, mark);
        return st;
    }
    CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, a->ny, a->nu, ts, he, ar));
    plus_minus_into(out, a, b, sb);
    return CTRL_OK;
}

int ctrl_ss_plus(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    return plus_minus(out, a, b, 1.0, ar);
}

int ctrl_ss_minus(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    return plus_minus(out, a, b, -1.0, ar);
}

int ctrl_ss_uminus(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar)
{
    ctrl_int i;
    CTRL_TRY(ctrl_ss_copy(out, a, ar));
    for (i = 0; i < a->ny * a->nx; ++i) out->C[i] = -out->C[i];
    for (i = 0; i < a->ny * a->nu; ++i) out->D[i] = -out->D[i];
    return CTRL_OK;
}

int ctrl_ss_mtimes(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    /* MATLAB scalar expansion: a SISO factor that does not conform is
     * replaced by k copies of itself on the diagonal (a*eye(k)). */
    ctrl_ss e;
    size_t mark;
    int st, he = has_e2(a, b);
    double ts;
    CTRL_TRY(ts2(a, b, &ts));
    if (a->nu == b->ny) {
        CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, a->ny, b->nu, ts, he, ar));
        return mtimes_into(out, a, b);
    }
    if (is_siso(a)) {
        CTRL_TRY(ctrl_ss_alloc_e(out, a->nx * b->ny + b->nx, b->ny, b->nu, ts, he, ar));
        mark = ctrl_arena_mark(ar);
        st = ctrl_ss_expand_diag(&e, a, b->ny, ar);
        if (st == CTRL_OK) st = mtimes_into(out, &e, b);
        ctrl_arena_release(ar, mark);
        return st;
    }
    if (is_siso(b)) {
        CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx * a->nu, a->ny, a->nu, ts, he, ar));
        mark = ctrl_arena_mark(ar);
        st = ctrl_ss_expand_diag(&e, b, a->nu, ar);
        if (st == CTRL_OK) st = mtimes_into(out, a, &e);
        ctrl_arena_release(ar, mark);
        return st;
    }
    return CTRL_E_DIM;
}

static int mtimes_into(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b)
{
    /* a*b: u -> b -> a -> y, states [xa; xb]
     *   A = [Aa, Ba*Cb; 0, Ab]   B = [Ba*Db; Bb]   E = blkdiag(Ea, Eb)
     *   C = [Ca, Da*Cb]          D = Da*Db                               */
    ctrl_int na = a->nx, nb = b->nx, n = na + nb, ny = a->ny, nu = b->nu, nk = a->nu;
    ctrl__mcopy(na, na, a->A, na, out->A, n);
    ctrl__gemm("N", "N", na, nb, nk, 1.0, a->B, LDX(a), b->C, LDY(b), 0.0,
               out->A + na * n, n);
    ctrl__mcopy(nb, nb, b->A, nb, out->A + na + na * n, n);
    ctrl__gemm("N", "N", na, nu, nk, 1.0, a->B, LDX(a), b->D, LDY(b), 0.0, out->B, n);
    ctrl__mcopy(nb, nu, b->B, nb, out->B + na, n);
    ctrl__mcopy(ny, na, a->C, ny, out->C, ny);
    ctrl__gemm("N", "N", ny, nb, nk, 1.0, a->D, LDY(a), b->C, LDY(b), 0.0,
               out->C + na * ny, LDY(out));
    ctrl__gemm("N", "N", ny, nu, nk, 1.0, a->D, LDY(a), b->D, LDY(b), 0.0,
               out->D, LDY(out));
    E_blkdiag(out, a, b);
    return CTRL_OK;
}

int ctrl_ss_scale_left(ctrl_ss *out, double k, const ctrl_ss *a, ctrl_arena *ar)
{
    ctrl_int i;
    CTRL_TRY(ctrl_ss_copy(out, a, ar));
    for (i = 0; i < a->ny * a->nx; ++i) out->C[i] *= k;
    for (i = 0; i < a->ny * a->nu; ++i) out->D[i] *= k;
    return CTRL_OK;
}

int ctrl_ss_scale_right(ctrl_ss *out, const ctrl_ss *a, double k, ctrl_arena *ar)
{
    ctrl_int i;
    CTRL_TRY(ctrl_ss_copy(out, a, ar));
    for (i = 0; i < a->nx * a->nu; ++i) out->B[i] *= k;
    for (i = 0; i < a->ny * a->nu; ++i) out->D[i] *= k;
    return CTRL_OK;
}

int ctrl_ss_lmul(ctrl_ss *out, ctrl_int p, const double *M, const ctrl_ss *a,
                 ctrl_arena *ar)
{
    /* M*a: C = M*Ca, D = M*Da */
    ctrl_int n = a->nx;
    if (p < 0 || !M) return CTRL_E_ARG;
    CTRL_TRY(ctrl_ss_alloc_e(out, n, p, a->nu, a->Ts, a->E != NULL, ar));
    memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
    memcpy(out->B, a->B, (size_t)(n * a->nu) * sizeof(double));
    if (a->E) memcpy(out->E, a->E, (size_t)(n * n) * sizeof(double));
    ctrl__gemm("N", "N", p, n, a->ny, 1.0, M, CTRL_LD(p), a->C, LDY(a),
               0.0, out->C, CTRL_LD(p));
    ctrl__gemm("N", "N", p, a->nu, a->ny, 1.0, M, CTRL_LD(p), a->D, LDY(a),
               0.0, out->D, CTRL_LD(p));
    return CTRL_OK;
}

int ctrl_ss_rmul(ctrl_ss *out, const ctrl_ss *a, ctrl_int q, const double *M,
                 ctrl_arena *ar)
{
    /* a*M: B = Ba*M, D = Da*M; M is a.nu-by-q */
    ctrl_int n = a->nx;
    if (q < 0 || !M) return CTRL_E_ARG;
    CTRL_TRY(ctrl_ss_alloc_e(out, n, a->ny, q, a->Ts, a->E != NULL, ar));
    memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
    memcpy(out->C, a->C, (size_t)(a->ny * n) * sizeof(double));
    if (a->E) memcpy(out->E, a->E, (size_t)(n * n) * sizeof(double));
    ctrl__gemm("N", "N", n, q, a->nu, 1.0, a->B, LDX(a), M, CTRL_LD(a->nu), 0.0,
               out->B, LDX(out));
    ctrl__gemm("N", "N", a->ny, q, a->nu, 1.0, a->D, LDY(a), M, CTRL_LD(a->nu), 0.0,
               out->D, LDY(out));
    return CTRL_OK;
}

/* reciprocal condition number (1-norm) of D from its LU factors */
static double d_rcond(ctrl_int m, double *LU, const double *D, int *exact_singular,
                      ctrl_arena *ar)
{
    ctrl_lint lm = m, info = 0, *ipiv, *iw;
    double anorm, rc = 0.0, *work;
    size_t mark = ctrl_arena_mark(ar);
    *exact_singular = 0;
    ipiv = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)m * sizeof(ctrl_lint));
    iw = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)m * sizeof(ctrl_lint));
    work = ctrl_arena_doubles(ar, 4 * m);
    if (!ipiv || !iw || !work) { ctrl_arena_release(ar, mark); return -1.0; }
    anorm = CTRL_F77(dlange)("1", &lm, &lm, D, &lm, work CTRL_SL1);
    memcpy(LU, D, (size_t)(m * m) * sizeof(double));
    CTRL_F77(dgetrf)(&lm, &lm, LU, &lm, ipiv, &info);
    if (info > 0) {
        *exact_singular = 1;
    } else if (info == 0) {
        CTRL_F77(dgecon)("1", &lm, LU, &lm, &anorm, &rc, work, iw, &info CTRL_SL1);
    }
    ctrl_arena_release(ar, mark);
    return rc;
}

/* inverse of an explicit model whose D has rank 0 < r < m (classes/inv/
 * ss_2x2: MATLAB order n + m - r). D = U S V': with u = V1 v1 + V2 v2,
 * v1 = S1^-1 U1' (y - C x) is eliminated and v2 stays as m - r
 * algebraic states:
 *   x' = (A - B V1 S1^-1 U1' C) x + B V2 v2 + B V1 S1^-1 U1' y
 *   0  = -U2' C x + U2' y
 *   u  = -V1 S1^-1 U1' C x + V2 v2 + V1 S1^-1 U1' y
 * Returns 1 (not done) when D has full rank or rank 0. */
static int inv_partial(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar)
{
    ctrl_int n = a->nx, m = a->ny, i, j, k, r = 0, N;
    ctrl_lint lm = m, info = 0, lw = -1;
    double *W, *sv, *U, *Vt, *G, *GC, q, *work, tol;
    size_t mark = ctrl_arena_mark(ar);
    W = ctrl_arena_doubles(ar, m * m);
    sv = ctrl_arena_doubles(ar, m);
    U = ctrl_arena_doubles(ar, m * m);
    Vt = ctrl_arena_doubles(ar, m * m);
    if (!W || !sv || !U || !Vt) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memcpy(W, a->D, (size_t)(m * m) * sizeof(double));
    CTRL_F77(dgesvd)("A", "A", &lm, &lm, W, &lm, sv, U, &lm, Vt, &lm, &q, &lw, &info
                     CTRL_SL2);
    lw = (ctrl_lint)q;
    work = ctrl_arena_doubles(ar, (ctrl_int)lw + 1);
    if (!work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    CTRL_F77(dgesvd)("A", "A", &lm, &lm, W, &lm, sv, U, &lm, Vt, &lm, work, &lw, &info
                     CTRL_SL2);
    if (info != 0) { ctrl_arena_release(ar, mark); return 1; }
    tol = (double)m * DBL_EPSILON * sv[0];
    for (k = 0; k < m; ++k) if (sv[k] > tol) ++r;
    if (r == 0 || r == m) { ctrl_arena_release(ar, mark); return 1; }
    N = n + m - r;
    /* G = V1 S1^-1 U1' (m x m), GC = G C (m x n) */
    G = ctrl_arena_doubles(ar, m * m);
    GC = ctrl_arena_doubles(ar, m * n + 1);
    if (!G || !GC) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (j = 0; j < m; ++j)
        for (i = 0; i < m; ++i) {
            double acc = 0.0;
            for (k = 0; k < r; ++k) acc += Vt[k + i * m] * U[j + k * m] / sv[k];
            G[i + j * m] = acc;
        }
    if (n > 0)
        ctrl__gemm("N", "N", m, n, m, 1.0, G, CTRL_LD(m), a->C, LDY(a), 0.0, GC, CTRL_LD(m));
    {
        int st = ctrl_ss_alloc_e(out, N, m, m, a->Ts, 1, ar);
        if (st) return st;
    }
    for (i = 0; i < n; ++i) out->E[i + i * N] = 1.0;
    /* A' */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) out->A[i + j * N] = a->A[i + j * n];
    if (n > 0)
        ctrl__gemm("N", "N", n, n, m, -1.0, a->B, LDX(a), GC, CTRL_LD(m), 1.0, out->A,
                   CTRL_LD(N));
    for (k = 0; k < m - r; ++k) {
        /* B V2(:, k) */
        for (i = 0; i < n; ++i) {
            double acc = 0.0;
            for (j = 0; j < m; ++j) acc += a->B[i + j * n] * Vt[(r + k) + j * m];
            out->A[i + (n + k) * N] = acc;
        }
        /* -U2(:, k)' C */
        for (j = 0; j < n; ++j) {
            double acc = 0.0;
            for (i = 0; i < m; ++i) acc += U[i + (r + k) * m] * a->C[i + j * m];
            out->A[(n + k) + j * N] = -acc;
        }
    }
    /* B' = [B G; U2'] */
    if (n > 0)
        ctrl__gemm("N", "N", n, m, m, 1.0, a->B, LDX(a), G, CTRL_LD(m), 0.0, out->B,
                   CTRL_LD(N));
    for (k = 0; k < m - r; ++k)
        for (j = 0; j < m; ++j) out->B[(n + k) + j * N] = U[j + (r + k) * m];
    /* C' = [-G C, V2], D' = G */
    for (j = 0; j < n; ++j)
        for (i = 0; i < m; ++i) out->C[i + j * m] = -GC[i + j * m];
    for (k = 0; k < m - r; ++k)
        for (i = 0; i < m; ++i) out->C[i + (n + k) * m] = Vt[(r + k) + i * m];
    memcpy(out->D, G, (size_t)(m * m) * sizeof(double));
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_inv(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar)
{
    /* D invertible:  A' = A - B*Di*C; B' = B*Di; C' = -Di*C; D' = Di; E' = E
     * D singular (MATLAB returns a descriptor model):
     *   A' = [A B; C D], E' = blkdiag(E, 0), B' = [0; -I], C' = [0 I], D' = 0 */
    ctrl_int n = a->nx, m = a->ny, i, j;
    double *LU, *Di, *DiC, rc;
    size_t mark;
    int st, exact;
    if (a->ny != a->nu) return CTRL_E_DIM;
    mark = ctrl_arena_mark(ar);
    LU = ctrl_arena_doubles(ar, m * m);
    if (!LU) return CTRL_E_NOMEM;
    rc = d_rcond(m, LU, a->D, &exact, ar);
    ctrl_arena_release(ar, mark);
    if (rc < 0.0) return CTRL_E_NOMEM;
    /* MATLAB uses the augmented descriptor form when D is singular and
     * whenever the model already is a descriptor model */
    if (m > 1 && a->E == NULL && (exact || rc < DBL_EPSILON)) {
        int st = inv_partial(out, a, ar);
        if (st <= 0) return st;
    }
    if (m > 0 && (a->E != NULL || exact || rc < DBL_EPSILON)) {
        ctrl_int N = n + m;
        CTRL_TRY(ctrl_ss_alloc_e(out, N, m, m, a->Ts, 1, ar));
        ctrl__mcopy(n, n, a->A, n, out->A, N);
        ctrl__mcopy(n, m, a->B, n, out->A + n * N, N);
        ctrl__mcopy(m, n, a->C, m, out->A + n, N);
        ctrl__mcopy(m, m, a->D, m, out->A + n + n * N, N);
        put_E(out->E, N, 0, a);
        for (i = 0; i < m; ++i) {
            out->B[(n + i) + i * N] = -1.0;
            out->C[i + (n + i) * m] = 1.0;
        }
        return CTRL_OK;
    }
    CTRL_TRY(ctrl_ss_alloc_e(out, n, m, m, a->Ts, a->E != NULL, ar));
    if (a->E) memcpy(out->E, a->E, (size_t)(n * n) * sizeof(double));
    mark = ctrl_arena_mark(ar);
    LU = ctrl_arena_doubles(ar, m * m);
    if (!LU) return CTRL_E_NOMEM;
    memcpy(LU, a->D, (size_t)(m * m) * sizeof(double));
    Di = out->D;
    for (j = 0; j < m; ++j)
        for (i = 0; i < m; ++i)
            Di[i + j * m] = (i == j) ? 1.0 : 0.0;
    st = ctrl__solve(m, m, LU, m, Di, m, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    DiC = ctrl_arena_doubles(ar, m * n);
    if (!DiC) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    ctrl__gemm("N", "N", m, n, m, 1.0, Di, CTRL_LD(m), a->C, LDY(a), 0.0, DiC, CTRL_LD(m));
    memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
    ctrl__gemm("N", "N", n, n, m, -1.0, a->B, LDX(a), DiC, CTRL_LD(m), 1.0,
               out->A, LDX(out));
    ctrl__gemm("N", "N", n, m, m, 1.0, a->B, LDX(a), Di, CTRL_LD(m), 0.0, out->B, LDX(out));
    for (i = 0; i < m * n; ++i) out->C[i] = -DiC[i];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_mpower(ctrl_ss *out, const ctrl_ss *a, int k, ctrl_arena *ar)
{
    /* MATLAB: sys^k = ((sys*sys)*sys)*...  and  sys^-k = inv(sys^k) */
    ctrl_ss acc, tmp;
    ctrl_int i;
    int p, kk;
    if (a->ny != a->nu) return CTRL_E_DIM;
    if (k == 0) {
        CTRL_TRY(ctrl_ss_alloc(out, 0, a->ny, a->nu, a->Ts, ar));
        for (i = 0; i < a->ny; ++i) out->D[i + i * a->ny] = 1.0;
        return CTRL_OK;
    }
    kk = k < 0 ? -k : k;
    if (kk == 1)
        return k < 0 ? ctrl_ss_inv(out, a, ar) : ctrl_ss_copy(out, a, ar);
    acc = *a;
    for (p = 2; p <= kk; ++p) {
        if (p == kk && k > 0) {
            CTRL_TRY(ctrl_ss_mtimes(out, &acc, a, ar));
        } else {
            CTRL_TRY(ctrl_ss_mtimes(&tmp, &acc, a, ar));
            acc = tmp;
        }
    }
    if (k < 0) return ctrl_ss_inv(out, &acc, ar);
    return CTRL_OK;
}

/* ======================================================================
 * concatenation and indexing
 * ==================================================================== */

int ctrl_ss_append(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    double ts;
    ctrl_int na = a->nx, nb = b->nx, n = na + nb, ny = a->ny + b->ny, nu = a->nu + b->nu;
    CTRL_TRY(ts2(a, b, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, n, ny, nu, ts, has_e2(a, b), ar));
    ctrl__mcopy(na, na, a->A, na, out->A, n);
    ctrl__mcopy(nb, nb, b->A, nb, out->A + na + na * n, n);
    ctrl__mcopy(na, a->nu, a->B, na, out->B, n);
    ctrl__mcopy(nb, b->nu, b->B, nb, out->B + na + a->nu * n, n);
    ctrl__mcopy(a->ny, na, a->C, a->ny, out->C, ny);
    ctrl__mcopy(b->ny, nb, b->C, b->ny, out->C + a->ny + na * ny, ny);
    ctrl__mcopy(a->ny, a->nu, a->D, a->ny, out->D, ny);
    ctrl__mcopy(b->ny, b->nu, b->D, b->ny, out->D + a->ny + a->nu * ny, ny);
    E_blkdiag(out, a, b);
    return CTRL_OK;
}

int ctrl_ss_horzcat(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    /* [a, b]: same outputs; B = blkdiag(Ba, Bb), C = [Ca, Cb], D = [Da, Db] */
    double ts;
    ctrl_int na = a->nx, nb = b->nx, n = na + nb, ny = a->ny, nu = a->nu + b->nu;
    if (a->ny != b->ny) return CTRL_E_DIM;
    CTRL_TRY(ts2(a, b, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, n, ny, nu, ts, has_e2(a, b), ar));
    ctrl__mcopy(na, na, a->A, na, out->A, n);
    ctrl__mcopy(nb, nb, b->A, nb, out->A + na + na * n, n);
    ctrl__mcopy(na, a->nu, a->B, na, out->B, n);
    ctrl__mcopy(nb, b->nu, b->B, nb, out->B + na + a->nu * n, n);
    ctrl__mcopy(ny, na, a->C, ny, out->C, ny);
    ctrl__mcopy(ny, nb, b->C, ny, out->C + na * ny, ny);
    ctrl__mcopy(ny, a->nu, a->D, ny, out->D, ny);
    ctrl__mcopy(ny, b->nu, b->D, ny, out->D + a->nu * ny, ny);
    E_blkdiag(out, a, b);
    return CTRL_OK;
}

int ctrl_ss_vertcat(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar)
{
    /* [a; b]: same inputs; B = [Ba; Bb], C = blkdiag(Ca, Cb), D = [Da; Db] */
    double ts;
    ctrl_int na = a->nx, nb = b->nx, n = na + nb, ny = a->ny + b->ny, nu = a->nu;
    if (a->nu != b->nu) return CTRL_E_DIM;
    CTRL_TRY(ts2(a, b, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, n, ny, nu, ts, has_e2(a, b), ar));
    ctrl__mcopy(na, na, a->A, na, out->A, n);
    ctrl__mcopy(nb, nb, b->A, nb, out->A + na + na * n, n);
    ctrl__mcopy(na, nu, a->B, na, out->B, n);
    ctrl__mcopy(nb, nu, b->B, nb, out->B + na, n);
    ctrl__mcopy(a->ny, na, a->C, a->ny, out->C, ny);
    ctrl__mcopy(b->ny, nb, b->C, b->ny, out->C + a->ny + na * ny, ny);
    ctrl__mcopy(a->ny, nu, a->D, a->ny, out->D, ny);
    ctrl__mcopy(b->ny, nu, b->D, b->ny, out->D + a->ny, ny);
    E_blkdiag(out, a, b);
    return CTRL_OK;
}

int ctrl_ss_subsys(ctrl_ss *out, const ctrl_ss *a, ctrl_int nr, const ctrl_int *rows,
                   ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    ctrl_int i, j, n = a->nx;
    if (nr < 0 || nc < 0 || (nr > 0 && !rows) || (nc > 0 && !cols)) return CTRL_E_ARG;
    for (i = 0; i < nr; ++i) if (rows[i] < 0 || rows[i] >= a->ny) return CTRL_E_INDEX;
    for (j = 0; j < nc; ++j) if (cols[j] < 0 || cols[j] >= a->nu) return CTRL_E_INDEX;
    CTRL_TRY(ctrl_ss_alloc_e(out, n, nr, nc, a->Ts, a->E != NULL, ar));
    memcpy(out->A, a->A, (size_t)(n * n) * sizeof(double));
    if (a->E) memcpy(out->E, a->E, (size_t)(n * n) * sizeof(double));
    for (j = 0; j < nc; ++j)
        for (i = 0; i < n; ++i)
            out->B[i + j * n] = a->B[i + cols[j] * n];
    for (j = 0; j < n; ++j)
        for (i = 0; i < nr; ++i)
            out->C[i + j * nr] = a->C[rows[i] + j * a->ny];
    for (j = 0; j < nc; ++j)
        for (i = 0; i < nr; ++i)
            out->D[i + j * nr] = a->D[rows[i] + cols[j] * a->ny];
    return CTRL_OK;
}

/* ======================================================================
 * interconnection
 * ==================================================================== */

/* Core of the interconnection; out must be allocated with nx = P->nx,
 * ny = nz, nu = nv and with E iff P has E. Scratch is released. */
static int icon_into(ctrl_ss *out, const ctrl_ss *P, ctrl_int nv, ctrl_int nz,
                     const double *M, const double *N, const double *Q,
                     const double *R, ctrl_arena *ar)
{
    /*  uP = M yP + N v,  z = Q yP + R v,  yP = C x + D uP
     *  F = I - M D;  X = F \ [M C, N] = [Xc, Xv]
     *  A' = A + B Xc;  B' = B Xv;  C' = Q (C + D Xc);  D' = Q D Xv + R;  E' = E */
    ctrl_int n = P->nx, mu = P->nu, py = P->ny, i, j, nrhs = n + nv;
    ctrl_int ldm = CTRL_LD(mu), ldp = CTRL_LD(py), ldz = CTRL_LD(nz);
    double *F, *X, *Y;
    size_t mark;
    int st;
    if (out->E) put_E(out->E, n, 0, P);
    mark = ctrl_arena_mark(ar);
    F = ctrl_arena_doubles(ar, mu * mu);
    X = ctrl_arena_doubles(ar, ldm * nrhs);
    Y = ctrl_arena_doubles(ar, ldp * nrhs);   /* [C + D Xc, D Xv] */
    if (!F || !X || !Y) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }

    /* F = I - M*D */
    for (j = 0; j < mu; ++j)
        for (i = 0; i < mu; ++i)
            F[i + j * mu] = (i == j) ? 1.0 : 0.0;
    if (M) ctrl__gemm("N", "N", mu, mu, py, -1.0, M, ldm, P->D, LDY(P), 1.0, F, ldm);
    /* X = [M*C, N] */
    ctrl__mzero(mu, nrhs, X, ldm);
    if (M) ctrl__gemm("N", "N", mu, n, py, 1.0, M, ldm, P->C, LDY(P), 0.0, X, ldm);
    if (N) ctrl__mcopy(mu, nv, N, ldm, X + n * ldm, ldm);
    st = ctrl__solve(mu, nrhs, F, ldm, X, ldm, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }

    /* A' = A + B Xc ; B' = B Xv */
    memcpy(out->A, P->A, (size_t)(n * n) * sizeof(double));
    ctrl__gemm("N", "N", n, n, mu, 1.0, P->B, LDX(P), X, ldm, 1.0, out->A, LDX(out));
    ctrl__gemm("N", "N", n, nv, mu, 1.0, P->B, LDX(P), X + n * ldm, ldm, 0.0,
               out->B, LDX(out));
    /* Y = [C, 0] + D X */
    ctrl__mzero(py, nrhs, Y, ldp);
    ctrl__mcopy(py, n, P->C, LDY(P), Y, ldp);
    ctrl__gemm("N", "N", py, nrhs, mu, 1.0, P->D, LDY(P), X, ldm, 1.0, Y, ldp);
    /* C' = Q Y(:,1:n), D' = Q Y(:,n+1:end) + R */
    if (Q) {
        ctrl__gemm("N", "N", nz, n, py, 1.0, Q, ldz, Y, ldp, 0.0, out->C, LDY(out));
        ctrl__gemm("N", "N", nz, nv, py, 1.0, Q, ldz, Y + n * ldp, ldp, 0.0,
                   out->D, LDY(out));
    } else {
        ctrl__mzero(nz, n, out->C, LDY(out));
        ctrl__mzero(nz, nv, out->D, LDY(out));
    }
    if (R)
        for (i = 0; i < nz * nv; ++i) out->D[i] += R[i];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_icon(ctrl_ss *out, const ctrl_ss *P, ctrl_int nv, ctrl_int nz,
                 const double *M, const double *N, const double *Q, const double *R,
                 ctrl_arena *ar)
{
    if (nv < 0 || nz < 0) return CTRL_E_ARG;
    CTRL_TRY(ctrl_ss_alloc_e(out, P->nx, nz, nv, P->Ts, P->E != NULL, ar));
    return icon_into(out, P, nv, nz, M, N, Q, R, ar);
}

/* scratch matrix helper: zeroed r-by-c */
static double *zmat(ctrl_arena *ar, ctrl_int r, ctrl_int c)
{
    double *p = ctrl_arena_doubles(ar, CTRL_LD(r) * c);
    if (p) ctrl__mzero(r, c, p, CTRL_LD(r));
    return p;
}

int ctrl_ss_feedback(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                     ctrl_int nfin, const ctrl_int *feedin,
                     ctrl_int nfout, const ctrl_int *feedout, double sign,
                     ctrl_arena *ar)
{
    /* P = append(a, b): inputs [u1; u2], outputs [y1; y2]
     *   u1(feedin(i)) += sign * y2(i)    (i = 1..ny2)
     *   u2(i) = y1(feedout(i))           (i = 1..nu2)
     * external inputs v -> u1, external outputs z = y1; states [xa; xb] */
    ctrl_ss P;
    double *M, *N, *Q, ts;
    ctrl_int mu, py, i, nu1 = a->nu, ny1 = a->ny;
    size_t mark;
    int st;
    if (!feedin) nfin = nu1;
    if (!feedout) nfout = ny1;
    if (nfin != b->ny || nfout != b->nu) return CTRL_E_DIM;
    for (i = 0; i < nfin; ++i)
        if (feedin && (feedin[i] < 0 || feedin[i] >= nu1)) return CTRL_E_INDEX;
    for (i = 0; i < nfout; ++i)
        if (feedout && (feedout[i] < 0 || feedout[i] >= ny1)) return CTRL_E_INDEX;
    CTRL_TRY(ts2(a, b, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, ny1, nu1, ts, has_e2(a, b), ar));
    mark = ctrl_arena_mark(ar);
    st = ctrl_ss_append(&P, a, b, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    mu = P.nu; py = P.ny;
    M = zmat(ar, mu, py);
    N = zmat(ar, mu, nu1);
    Q = zmat(ar, ny1, py);
    if (!M || !N || !Q) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (i = 0; i < nfin; ++i) {
        ctrl_int r = feedin ? feedin[i] : i;
        M[r + (ny1 + i) * CTRL_LD(mu)] += sign;
    }
    for (i = 0; i < nfout; ++i) {
        ctrl_int c = feedout ? feedout[i] : i;
        M[(nu1 + i) + c * CTRL_LD(mu)] += 1.0;
    }
    for (i = 0; i < nu1; ++i) N[i + i * CTRL_LD(mu)] = 1.0;
    for (i = 0; i < ny1; ++i) Q[i + i * CTRL_LD(ny1)] = 1.0;
    st = icon_into(out, &P, nu1, ny1, M, N, Q, NULL, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

int ctrl_ss_series(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                   ctrl_int n, const ctrl_int *outputs1, const ctrl_int *inputs2,
                   ctrl_arena *ar)
{
    /* series(a, b, o1, i2) = b(:, i2) * a(o1, :) ; states [xb; xa] */
    ctrl_ss as, bs;
    ctrl_int *allb, *alla, i;
    size_t mark;
    int st;
    double ts;
    if (!outputs1 || !inputs2)
        return ctrl_ss_mtimes(out, b, a, ar);
    if (n < 0) return CTRL_E_ARG;
    CTRL_TRY(ts2(b, a, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, b->ny, a->nu, ts, has_e2(a, b), ar));
    mark = ctrl_arena_mark(ar);
    allb = ctrl_arena_ints(ar, b->ny);
    alla = ctrl_arena_ints(ar, a->nu);
    if (!allb || !alla) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (i = 0; i < b->ny; ++i) allb[i] = i;
    for (i = 0; i < a->nu; ++i) alla[i] = i;
    st = ctrl_ss_subsys(&bs, b, b->ny, allb, n, inputs2, ar);
    if (st == CTRL_OK) st = ctrl_ss_subsys(&as, a, n, outputs1, a->nu, alla, ar);
    if (st == CTRL_OK) st = mtimes_into(out, &bs, &as);
    ctrl_arena_release(ar, mark);
    return st;
}

/* flag[k] = 1 if k appears in idx[0..n-1] */
static int mark_used(ctrl_int total, ctrl_int n, const ctrl_int *idx, ctrl_int *flag)
{
    ctrl_int i;
    for (i = 0; i < total; ++i) flag[i] = 0;
    for (i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= total) return CTRL_E_INDEX;
        flag[idx[i]] = 1;
    }
    return CTRL_OK;
}

int ctrl_ss_parallel(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                     ctrl_int nin, const ctrl_int *in1, const ctrl_int *in2,
                     ctrl_int nout, const ctrl_int *out1, const ctrl_int *out2,
                     ctrl_arena *ar)
{
    /* inputs  v = [v1 (unused inputs of a); vc (nin common); v2 (unused of b)]
     * outputs z = [z1 (unused outputs of a); zc (nout sums); z2 (unused of b)]
     * states [xa; xb]                                                     */
    ctrl_ss P;
    ctrl_int *fa_in, *fb_in, *fa_out, *fb_out;
    ctrl_int nv, nz, i, k, mu, py;
    ctrl_int na_free_in = 0, nb_free_in = 0, na_free_out = 0, nb_free_out = 0;
    double *N, *Q, ts;
    size_t mark;
    int st;
    if (!in1 || !in2 || !out1 || !out2) {
        if (in1 || in2 || out1 || out2) return CTRL_E_ARG;
        return ctrl_ss_plus(out, a, b, ar);
    }
    if (nin < 0 || nout < 0) return CTRL_E_ARG;
    CTRL_TRY(ts2(a, b, &ts));
    /* count free channels */
    mark = ctrl_arena_mark(ar);
    fa_in = ctrl_arena_ints(ar, a->nu);
    fb_in = ctrl_arena_ints(ar, b->nu);
    fa_out = ctrl_arena_ints(ar, a->ny);
    fb_out = ctrl_arena_ints(ar, b->ny);
    st = (fa_in && fb_in && fa_out && fb_out) ? CTRL_OK : CTRL_E_NOMEM;
    if (st == CTRL_OK) st = mark_used(a->nu, nin, in1, fa_in);
    if (st == CTRL_OK) st = mark_used(b->nu, nin, in2, fb_in);
    if (st == CTRL_OK) st = mark_used(a->ny, nout, out1, fa_out);
    if (st == CTRL_OK) st = mark_used(b->ny, nout, out2, fb_out);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    for (i = 0; i < a->nu; ++i) na_free_in += !fa_in[i];
    for (i = 0; i < b->nu; ++i) nb_free_in += !fb_in[i];
    for (i = 0; i < a->ny; ++i) na_free_out += !fa_out[i];
    for (i = 0; i < b->ny; ++i) nb_free_out += !fb_out[i];
    nv = na_free_in + nin + nb_free_in;
    nz = na_free_out + nout + nb_free_out;
    ctrl_arena_release(ar, mark);

    CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, nz, nv, ts, has_e2(a, b), ar));
    mark = ctrl_arena_mark(ar);
    fa_in = ctrl_arena_ints(ar, a->nu);
    fb_in = ctrl_arena_ints(ar, b->nu);
    fa_out = ctrl_arena_ints(ar, a->ny);
    fb_out = ctrl_arena_ints(ar, b->ny);
    st = (fa_in && fb_in && fa_out && fb_out) ? CTRL_OK : CTRL_E_NOMEM;
    if (st == CTRL_OK) st = mark_used(a->nu, nin, in1, fa_in);
    if (st == CTRL_OK) st = mark_used(b->nu, nin, in2, fb_in);
    if (st == CTRL_OK) st = mark_used(a->ny, nout, out1, fa_out);
    if (st == CTRL_OK) st = mark_used(b->ny, nout, out2, fb_out);
    if (st == CTRL_OK) st = ctrl_ss_append(&P, a, b, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    mu = P.nu; py = P.ny;
    N = zmat(ar, mu, nv);
    Q = zmat(ar, nz, py);
    if (!N || !Q) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    k = 0;
    for (i = 0; i < a->nu; ++i) if (!fa_in[i]) { N[i + k * CTRL_LD(mu)] = 1.0; ++k; }
    for (i = 0; i < nin; ++i) {
        N[in1[i] + k * CTRL_LD(mu)] += 1.0;
        N[(a->nu + in2[i]) + k * CTRL_LD(mu)] += 1.0;
        ++k;
    }
    for (i = 0; i < b->nu; ++i) if (!fb_in[i]) { N[(a->nu + i) + k * CTRL_LD(mu)] = 1.0; ++k; }
    k = 0;
    for (i = 0; i < a->ny; ++i) if (!fa_out[i]) { Q[k + i * CTRL_LD(nz)] = 1.0; ++k; }
    for (i = 0; i < nout; ++i) {
        Q[k + out1[i] * CTRL_LD(nz)] += 1.0;
        Q[k + (a->ny + out2[i]) * CTRL_LD(nz)] += 1.0;
        ++k;
    }
    for (i = 0; i < b->ny; ++i) if (!fb_out[i]) { Q[k + (a->ny + i) * CTRL_LD(nz)] = 1.0; ++k; }
    st = icon_into(out, &P, nv, nz, NULL, N, Q, NULL, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

int ctrl_ss_lft(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                ctrl_int nu, ctrl_int ny, ctrl_arena *ar)
{
    /* a: inputs [w1; u], outputs [z1; y]  (u: nu, y: ny)
     * b: inputs [y; w2], outputs [u; z2]
     * result: inputs [w1; w2], outputs [z1; z2], states [xa; xb]          */
    ctrl_ss P;
    ctrl_int nw1, nz1, nw2, nz2, nv, nz, mu, py, i;
    double *M, *N, *Q, ts;
    size_t mark;
    int st;
    if (nu < 0 || ny < 0) {
        if (b->ny <= a->nu && b->nu <= a->ny) { nu = b->ny; ny = b->nu; }  /* lower */
        else { nu = a->nu; ny = a->ny; }                                    /* upper */
    }
    if (nu > a->nu || nu > b->ny || ny > a->ny || ny > b->nu) return CTRL_E_DIM;
    nw1 = a->nu - nu; nz1 = a->ny - ny; nw2 = b->nu - ny; nz2 = b->ny - nu;
    nv = nw1 + nw2; nz = nz1 + nz2;
    CTRL_TRY(ts2(a, b, &ts));
    CTRL_TRY(ctrl_ss_alloc_e(out, a->nx + b->nx, nz, nv, ts, has_e2(a, b), ar));
    mark = ctrl_arena_mark(ar);
    st = ctrl_ss_append(&P, a, b, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    mu = P.nu; py = P.ny;
    M = zmat(ar, mu, py);
    N = zmat(ar, mu, nv);
    Q = zmat(ar, nz, py);
    if (!M || !N || !Q) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (i = 0; i < nu; ++i) M[(nw1 + i) + (a->ny + i) * CTRL_LD(mu)] = 1.0;
    for (i = 0; i < ny; ++i) M[(a->nu + i) + (nz1 + i) * CTRL_LD(mu)] = 1.0;
    for (i = 0; i < nw1; ++i) N[i + i * CTRL_LD(mu)] = 1.0;
    for (i = 0; i < nw2; ++i) N[(a->nu + ny + i) + (nw1 + i) * CTRL_LD(mu)] = 1.0;
    for (i = 0; i < nz1; ++i) Q[i + i * CTRL_LD(nz)] = 1.0;
    for (i = 0; i < nz2; ++i) Q[(nz1 + i) + (a->ny + nu + i) * CTRL_LD(nz)] = 1.0;
    st = icon_into(out, &P, nv, nz, M, N, Q, NULL, ar);
    ctrl_arena_release(ar, mark);
    return st;
}

/* ======================================================================
 * structure
 * ==================================================================== */

/* reach[i]: state i structurally reachable from the inputs,
 * obs[i]:   state i structurally observable at the outputs.
 * State i influences state k when A(k,i) ~= 0 or E(k,i) ~= 0. */
static void structural_sets(const ctrl_ss *a, ctrl_int *reach, ctrl_int *obs)
{
    ctrl_int n = a->nx, i, j, k;
    int changed;
    for (i = 0; i < n; ++i) {
        reach[i] = 0; obs[i] = 0;
        for (j = 0; j < a->nu; ++j) if (a->B[i + j * n] != 0.0) { reach[i] = 1; break; }
        for (j = 0; j < a->ny; ++j) if (a->C[j + i * a->ny] != 0.0) { obs[i] = 1; break; }
    }
    do {
        changed = 0;
        for (i = 0; i < n; ++i)
            for (k = 0; k < n; ++k)
                if (a->A[k + i * n] != 0.0 || (a->E && a->E[k + i * n] != 0.0)) {
                    if (reach[i] && !reach[k]) { reach[k] = 1; changed = 1; }
                    if (obs[k] && !obs[i]) { obs[i] = 1; changed = 1; }
                }
    } while (changed);
}

int ctrl_ss_sminreal(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar)
{
    ctrl_int n = a->nx, i, j, k, keep = 0, *reach, *obs, *idx;
    size_t mark;
    mark = ctrl_arena_mark(ar);
    reach = ctrl_arena_ints(ar, n);
    obs = ctrl_arena_ints(ar, n);
    if (!reach || !obs) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    structural_sets(a, reach, obs);
    for (i = 0; i < n; ++i) keep += (reach[i] && obs[i]);
    ctrl_arena_release(ar, mark);

    CTRL_TRY(ctrl_ss_alloc_e(out, keep, a->ny, a->nu, a->Ts, a->E != NULL, ar));
    mark = ctrl_arena_mark(ar);
    idx = ctrl_arena_ints(ar, n);
    reach = ctrl_arena_ints(ar, n);
    obs = ctrl_arena_ints(ar, n);
    if (!idx || !reach || !obs) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    structural_sets(a, reach, obs);
    k = 0;
    for (i = 0; i < n; ++i) if (reach[i] && obs[i]) idx[k++] = i;
    for (j = 0; j < keep; ++j)
        for (i = 0; i < keep; ++i) {
            out->A[i + j * keep] = a->A[idx[i] + idx[j] * n];
            if (a->E) out->E[i + j * keep] = a->E[idx[i] + idx[j] * n];
        }
    for (j = 0; j < a->nu; ++j)
        for (i = 0; i < keep; ++i)
            out->B[i + j * keep] = a->B[idx[i] + j * n];
    for (j = 0; j < keep; ++j)
        for (i = 0; i < a->ny; ++i)
            out->C[i + j * a->ny] = a->C[i + idx[j] * a->ny];
    memcpy(out->D, a->D, (size_t)(a->ny * a->nu) * sizeof(double));
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * evaluation
 * ==================================================================== */

int ctrl_ss_evalfr(ctrl_cplx *H, const ctrl_ss *a, ctrl_cplx s, ctrl_arena *ar)
{
    /* H = D + C (s E - A)^-1 B */
    ctrl_int n = a->nx, ny = a->ny, nu = a->nu, i, j, k;
    ctrl_cplx *M, *X;
    size_t mark;
    int st;
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            H[i + j * ny].re = a->D[i + j * ny];
            H[i + j * ny].im = 0.0;
        }
    if (n == 0 || nu == 0 || ny == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    M = ctrl_arena_cplx(ar, n * n);
    X = ctrl_arena_cplx(ar, n * nu);
    if (!M || !X) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double e = a->E ? a->E[i + j * n] : (i == j ? 1.0 : 0.0);
            M[i + j * n].re = s.re * e - a->A[i + j * n];
            M[i + j * n].im = s.im * e;
        }
    for (j = 0; j < nu; ++j)
        for (i = 0; i < n; ++i) {
            X[i + j * n].re = a->B[i + j * n];
            X[i + j * n].im = 0.0;
        }
    st = ctrl__zsolve(n, nu, M, n, X, n, ar);
    if (st == CTRL_E_SINGULAR) {
        for (i = 0; i < ny * nu; ++i) { H[i].re = HUGE_VAL; H[i].im = 0.0; }
        ctrl_arena_release(ar, mark);
        return st;
    }
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i)
            for (k = 0; k < n; ++k) {
                double c = a->C[i + k * ny];
                H[i + j * ny].re += c * X[k + j * n].re;
                H[i + j * ny].im += c * X[k + j * n].im;
            }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_ss_freqresp(ctrl_cplx *H, const ctrl_ss *a, ctrl_int nw, const double *w,
                     ctrl_arena *ar)
{
    ctrl_int k, blk = a->ny * a->nu;
    int st, ret = CTRL_OK;
    for (k = 0; k < nw; ++k) {
        ctrl_cplx s;
        if (a->Ts == 0.0) {
            s.re = 0.0; s.im = w[k];
        } else {
            double ts = a->Ts > 0.0 ? a->Ts : 1.0;
            s.re = cos(w[k] * ts); s.im = sin(w[k] * ts);
        }
        st = ctrl_ss_evalfr(H + k * blk, a, s, ar);
        if (st == CTRL_E_SINGULAR) ret = st;
        else if (st != CTRL_OK) return st;
    }
    return ret;
}
