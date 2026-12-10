/*
 * ctrl_mu.c - structured singular value: mussv, mussvextract.
 *
 * Upper bound
 *   C port of SLICOT AB13MD (BSD-3-Clause; P.Hr. Petkov, F. Delebecque,
 *   D.W. Gu, M.M. Konstantinov, S. Steer, V. Sima): the mixed-mu upper bound
 *   of Fan, Tits and Doyle (IEEE TAC 36, 1991) by the method of centers on
 *       Z'*D^2*Z + j*(G*Z - Z'*G) - beta^2*D^2 <= 0.
 *   The algorithm, constants and iteration structure are those of AB13MD.
 *   Differences: every eigenvalue problem in it is Hermitian, so zheev is
 *   used instead of zgees (real eigenvalues, inverse from the eigenvectors
 *   instead of zgetri); D and G are returned for the x at which the bound
 *   was evaluated (AB13MD returns them for the x after its last line search);
 *   iteration counts are capped (the best bound so far is returned).
 *   AB13MD needs square blocks and non-repeated real scalars: full r-by-c
 *   blocks are padded to max(r,c) (mu is unchanged by zero padding).
 *   Every structure is first pre-scaled, Z <- S Z S^-1 with a repeated
 *   Osborne balance (osborne_p), so that the bounds do not depend on the
 *   input's own diagonal scaling (it misled AB13MD's start and the fast
 *   path: 1e+-6 similarity, 8 scalar blocks, bounds 3.6% / 1e3 times high).
 *
 *   Structures without real blocks (complex scalars and full blocks) take
 *   a fast path first: Osborne's scaling, then BFGS on the convex function
 *   sigma(e^Y Z e^-Y) of the block log-scalings (Sezginer-Overton). The
 *   gradient from a top singular pair is a subgradient, so a (relative)
 *   gradient <= 1e-6 certifies the minimum. At a kink (sigma_1 = ... =
 *   sigma_k to 1e-8, k <= 8; usual at the minimum with many blocks or mu <
 *   bound) the minimum-norm element of the subdifferential (kink_cert;
 *   k = 2 exactly on the Bloch ball, k >= 3 on the spectraplex) certifies
 *   it the same way. A stalled line search takes one steepest-descent step
 *   of the cluster (minus that element) and restarts BFGS; at most 200
 *   iterations, log scalings within +-300. Otherwise (slow progress along
 *   a kink, k > 8) AB13MD runs and its scaling is polished, the smaller
 *   bound winning. One complex
 *   block: sigma_max. On the round-12 reference the fast path gives the
 *   AB13MD bound (or below) 4-6x faster; at kinks about as fast as AB13MD.
 *
 *   MATLAB reports the upper bound multiplied by (1 + 5e-7) (measured on
 *   every complex structure of round 12: ub = (1+5e-7)*sigma(D M D^-1) with
 *   its own D); ctrl does the same.
 *
 * Lower bound (always certified: pvec holds Delta with det(I - M*Delta) = 0
 * and max sigma(Delta_i) = 1/lower)
 *   complex blocks: power iteration of Packard and Doyle; for any vector a
 *     with b = M*a, Delta_i = a_i*b_i'/|b_i|^2 gives M*Delta*b = b, so
 *     lower = min_i |b_i|/|a_i| is valid at every iterate. It has local
 *     maxima: while a gap to the upper bound remains it is restarted from
 *     the next singular vectors of the scaled matrix, the eigenvectors of M
 *     and fixed pseudo-random vectors (lb_restarts; round-12 c1x8 case).
 *     Scalar complex blocks: at most MU_PL_SHORT (40) power steps, then the
 *     phase ascent (phase_lb) while a gap of 1e-6 remains; the power
 *     iteration alone crawled (500 steps at half of the sample loop's
 *     frequencies; mussv 1.4-2.2x faster, bounds within 1e-6 as before).
 *   real scalar blocks: for sign patterns S of the real scalars, the largest
 *     s for which the complex part of the LFT F(t) = M_cc + M_cr*t*S*
 *     (I - M_rr*t*S)^-1*M_rc, t = 1/s, has a power-iteration lower bound >= s
 *     (scan and bisection); with no complex blocks, the largest real
 *     eigenvalue of M*S. A heuristic: valid, but can be below MATLAB's.
 *
 * muinfo (MATLAB layout, measured round 12): dvec/gvec/pvec list real
 * blocks first; real-block scalings convert from the AB13MD form by
 *   g = G/(bnds(1)*D^2),  dvec = D*(1+g^2)^(1/4)
 * so that mussvextract's VLmi (Dr = d^2/sqrt(1+g^2), Grc = bnds(1)*Dr*g)
 * gives back D^2 and G. sens_i = sigma(Ms(rows_i, other columns)) +
 * sigma(Ms(other rows, columns_i)), Ms = DL*M/DR (1 for one block).
 */
#include <float.h>
#include <math.h>
#include <string.h>

#include "ctrl/ctrl_robust.h"
#include "ctrl/ctrl_lapack.h"
#include "ctrl_internal.h"

#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

typedef ctrl_cplx cx;

#define MU_UB_INFLATE 5e-7

/* ======================================================================
 * small complex helpers
 * ==================================================================== */
static double cnorm2(ctrl_int n, const cx *x, ctrl_int inc)
{
    double s = 0.0, t = 0.0, a;
    ctrl_int i;
    for (i = 0; i < n; ++i) {
        a = fabs(x[i * inc].re);
        if (a > t) { s = 1.0 + s * (t / a) * (t / a); t = a; }
        else if (a > 0.0) s += (a / t) * (a / t);
        a = fabs(x[i * inc].im);
        if (a > t) { s = 1.0 + s * (t / a) * (t / a); t = a; }
        else if (a > 0.0) s += (a / t) * (a / t);
    }
    return t * sqrt(s);
}

/* y = M*x (M m-by-n) */
static void zmv(ctrl_int m, ctrl_int n, const cx *M, ctrl_int ldm, const cx *x, cx *y)
{
    ctrl_int i, j;
    for (i = 0; i < m; ++i) { y[i].re = 0.0; y[i].im = 0.0; }
    for (j = 0; j < n; ++j) {
        double xr = x[j].re, xi = x[j].im;
        const cx *col = M + j * ldm;
        if (xr == 0.0 && xi == 0.0) continue;
        for (i = 0; i < m; ++i) {
            y[i].re += col[i].re * xr - col[i].im * xi;
            y[i].im += col[i].re * xi + col[i].im * xr;
        }
    }
}

/* y = M'*x (M m-by-n, ' = conjugate transpose) */
static void zmhv(ctrl_int m, ctrl_int n, const cx *M, ctrl_int ldm, const cx *x, cx *y)
{
    ctrl_int i, j;
    for (j = 0; j < n; ++j) {
        double sr = 0.0, si = 0.0;
        const cx *col = M + j * ldm;
        for (i = 0; i < m; ++i) {
            sr += col[i].re * x[i].re + col[i].im * x[i].im;
            si += col[i].re * x[i].im - col[i].im * x[i].re;
        }
        y[j].re = sr;
        y[j].im = si;
    }
}

/* Hermitian eigenvalues (ascending) of A (upper triangle used); with vecs,
 * A is overwritten by the orthonormal eigenvectors */
static int heig(ctrl_int n, cx *A, double *w, int vecs, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lint ln = n, lwork = 34 * (n > 1 ? n : 1), info = 0;
    cx *work;
    double *rwork;
    if (n == 0) return CTRL_OK;
    work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
    rwork = ctrl_arena_doubles(ar, 3 * n);
    if (!work || !rwork) FAIL(CTRL_E_NOMEM);
    CTRL_F77(zheev)(vecs ? "V" : "N", "U", &ln, A, &ln, w, work, &lwork, rwork, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* singular values (descending, min(r,c) of them) of the r-by-c block at A;
 * with u/v (may be NULL): first left/right singular vectors */
static int zsvd(double *s, cx *u, cx *v, ctrl_int r, ctrl_int c, const cx *A,
                ctrl_int lda, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int k = r < c ? r : c, i, j;
    ctrl_lint lr = r, lc = c, lk = k, one = 1, lwork, info = 0;
    cx *T, *U = NULL, *VT = NULL, *work, dummy;
    double *rwork;
    if (k == 0) return CTRL_OK;
    /* a non-finite matrix (overflowed scaling) has "infinite" singular
     * values; LAPACK may not return on NaN input */
    for (j = 0; j < c; ++j)
        for (i = 0; i < r; ++i)
            if (!isfinite(A[i + j * lda].re) || !isfinite(A[i + j * lda].im)) {
                for (i = 0; i < k; ++i) s[i] = HUGE_VAL;
                if (u) for (i = 0; i < r; ++i) { u[i].re = i == 0 ? 1.0 : 0.0; u[i].im = 0.0; }
                if (v) for (i = 0; i < c; ++i) { v[i].re = i == 0 ? 1.0 : 0.0; v[i].im = 0.0; }
                return CTRL_OK;
            }
    lwork = 2 * k + (r > c ? r : c) + 32 * (r + c);
    T = ctrl_arena_cplx(ar, r * c);
    work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
    rwork = ctrl_arena_doubles(ar, 5 * k + 5);
    if (!T || !work || !rwork) FAIL(CTRL_E_NOMEM);
    for (j = 0; j < c; ++j)
        for (i = 0; i < r; ++i) T[i + j * r] = A[i + j * lda];
    if (u || v) {
        U = ctrl_arena_cplx(ar, r * k);
        VT = ctrl_arena_cplx(ar, k * c);
        if (!U || !VT) FAIL(CTRL_E_NOMEM);
        CTRL_F77(zgesvd)("S", "S", &lr, &lc, T, &lr, s, U, &lr, VT, &lk, work, &lwork,
                         rwork, &info CTRL_SL2);
    } else {
        CTRL_F77(zgesvd)("N", "N", &lr, &lc, T, &lr, s, &dummy, &one, &dummy, &one, work,
                         &lwork, rwork, &info CTRL_SL2);
    }
    if (info != 0) FAIL(CTRL_E_LAPACK);
    if (u) for (i = 0; i < r; ++i) u[i] = U[i];
    if (v) for (j = 0; j < c; ++j) { v[j].re = VT[j * k].re; v[j].im = -VT[j * k].im; }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* singular values (descending) and the first nv right singular vectors
 * (columns of V, c-by-nv, nv <= min(r,c)) of the r-by-c matrix A */
static int zsvd_v(double *s, cx *V, ctrl_int nv, ctrl_int r, ctrl_int c, const cx *A,
                  ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int k = r < c ? r : c, i, j;
    ctrl_lint lr = r, lc = c, lk = k, one = 1, lwork, info = 0;
    cx *T, *VT, *work, dummy;
    double *rwork;
    if (k == 0) return CTRL_OK;
    for (j = 0; j < r * c; ++j)
        if (!isfinite(A[j].re) || !isfinite(A[j].im)) return CTRL_E_ARG;
    lwork = 2 * k + (r > c ? r : c) + 32 * (r + c);
    T = ctrl_arena_cplx(ar, r * c);
    VT = ctrl_arena_cplx(ar, k * c);
    work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
    rwork = ctrl_arena_doubles(ar, 5 * k + 5);
    if (!T || !VT || !work || !rwork) FAIL(CTRL_E_NOMEM);
    memcpy(T, A, (size_t)(r * c) * sizeof(cx));
    CTRL_F77(zgesvd)("N", "S", &lr, &lc, T, &lr, s, &dummy, &one, VT, &lk, work, &lwork,
                     rwork, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    for (i = 0; i < nv && i < k; ++i)
        for (j = 0; j < c; ++j) {
            V[j + i * c].re = VT[i + j * k].re;
            V[j + i * c].im = -VT[i + j * k].im;
        }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static int zsmax(double *smax, ctrl_int r, ctrl_int c, const cx *A, ctrl_int lda,
                 ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int k = r < c ? r : c;
    double *s;
    int st;
    *smax = 0.0;
    if (k == 0) return CTRL_OK;
    s = ctrl_arena_doubles(ar, k);
    if (!s) FAIL(CTRL_E_NOMEM);
    st = zsvd(s, NULL, NULL, r, c, A, lda, ar);
    if (st) FAIL(st);
    *smax = s[0];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * block structure
 * ==================================================================== */
int ctrl_mublk_init(ctrl_mublk *b, const double *blk, ctrl_int nblk, ctrl_arena *ar)
{
    ctrl_int i, k, nr = 0, nc = 0, np = 0;
    if (!b || !blk || nblk < 1) return CTRL_E_ARG;
    memset(b, 0, sizeof(*b));
    b->nblk = nblk;
    b->kind = ctrl_arena_ints(ar, nblk);
    b->r = ctrl_arena_ints(ar, nblk);
    b->c = ctrl_arena_ints(ar, nblk);
    b->ro = ctrl_arena_ints(ar, nblk);
    b->co = ctrl_arena_ints(ar, nblk);
    b->perm = ctrl_arena_ints(ar, nblk);
    b->poff = ctrl_arena_ints(ar, nblk);
    if (!b->kind || !b->r || !b->c || !b->ro || !b->co || !b->perm || !b->poff)
        return CTRL_E_NOMEM;
    for (i = 0; i < nblk; ++i) {
        double r = blk[i], c = blk[i + nblk];
        if (!(fabs(r) < 1e9) || !(fabs(c) < 1e9) || r != floor(r) || c != floor(c))
            return CTRL_E_ARG;
        if (c == 0.0) {
            if (r == 0.0) return CTRL_E_ARG;
            if (fabs(r) != 1.0) return CTRL_E_NOTIMPL;   /* repeated scalars k > 1 */
            b->kind[i] = r < 0 ? CTRL_MU_REAL : CTRL_MU_CSCALAR;
            b->r[i] = b->c[i] = 1;
        } else if (r > 0.0 && c > 0.0) {
            b->kind[i] = CTRL_MU_FULL;
            b->r[i] = (ctrl_int)r;
            b->c[i] = (ctrl_int)c;
        } else {
            return CTRL_E_ARG;
        }
        b->ro[i] = nr;
        b->co[i] = nc;
        nr += b->c[i];
        nc += b->r[i];
        if (b->kind[i] == CTRL_MU_REAL) b->nreal++;
    }
    b->nr = nr;
    b->nc = nc;
    k = 0;
    for (i = 0; i < nblk; ++i)
        if (b->kind[i] == CTRL_MU_REAL) b->perm[k++] = i;
    for (i = 0; i < nblk; ++i)
        if (b->kind[i] != CTRL_MU_REAL) b->perm[k++] = i;
    for (k = 0; k < nblk; ++k) {
        i = b->perm[k];
        b->poff[k] = np;
        np += b->kind[i] == CTRL_MU_FULL ? b->r[i] * b->c[i] : 1;
    }
    b->nd = nblk;
    b->ng = b->nreal;
    b->np = np;
    return CTRL_OK;
}

/* ======================================================================
 * SLICOT AB13MD (port)
 * ==================================================================== */
#define AB_ALPHA 100.0
#define AB_BETA  1.0e-2
#define AB_THETA 1.0e-2
#define AB_C1 1.0e-3
#define AB_C2 1.0e-2
#define AB_C3 0.25
#define AB_C4 0.9
#define AB_C5 1.5
#define AB_C6 1.0e1
#define AB_C7 1.0e2
#define AB_C8 1.0e3
#define AB_C9 1.0e4
/* Osborne balance used only as a start (pre-scaling and the BFGS seed of
 * the complex path): sweeps stop when OSB_STALL of them no longer halve
 * the residual (squared: 0.25) */
/* BFGS steps of the phase ascent (lower bound, scalar complex blocks) */
#ifndef PH_MAXIT
#define PH_MAXIT 100
#endif
#ifndef OSB_STALL
#define OSB_STALL 50
#endif

typedef struct {
    ctrl_int n, m, mr, mt, nn;
    const ctrl_int *nb, *it, *off;
    cx *A0, *AA;          /* nn, nn*mt                 */
    double *B0d, *BBd;    /* n, n*(m-1)                */
    double tau;
    cx *A, *W;            /* nn scratch                */
    double *B, *ev;       /* n                         */
    ctrl_arena *ar;
} abc;

static void ab_A(const abc *c, cx *A, const double *x)
{
    ctrl_int i, k;
    for (i = 0; i < c->nn; ++i) A[i] = c->A0[i];
    for (k = 0; k < c->mt; ++k) {
        const cx *ak = c->AA + k * c->nn;
        double xk = x[k];
        if (xk == 0.0) continue;
        for (i = 0; i < c->nn; ++i) {
            A[i].re += xk * ak[i].re;
            A[i].im += xk * ak[i].im;
        }
    }
}

static void ab_B(const abc *c, double *B, const double *x)
{
    ctrl_int i, k;
    for (i = 0; i < c->n; ++i) B[i] = c->B0d[i];
    for (k = 0; k < c->m - 1; ++k)
        for (i = 0; i < c->n; ++i) B[i] += c->BBd[i + k * c->n] * x[k];
}

/* eigenvalues (ascending, c->ev) of lam*diag(B(x)) - A(x); B(x) in c->B;
 * V != NULL: eigenvectors into V */
static int ab_F(abc *c, double lam, const double *x, cx *V)
{
    ctrl_int i, j, n = c->n;
    cx *T = V ? V : c->W;
    ab_A(c, c->A, x);
    ab_B(c, c->B, x);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            T[i + j * n].re = -c->A[i + j * n].re;
            T[i + j * n].im = -c->A[i + j * n].im;
        }
    for (i = 0; i < n; ++i) T[i + i * n].re += lam * c->B[i];
    return heig(n, T, c->ev, V != NULL, c->ar);
}

/* largest eigenvalue of diag(B(x))^-1 * A(x) */
static int ab_E(abc *c, double *e, const double *x)
{
    ctrl_int i, j, n = c->n;
    int st;
    ab_A(c, c->A, x);
    ab_B(c, c->B, x);
    for (i = 0; i < n; ++i) c->ev[i] = 1.0 / sqrt(c->B[i]);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double s = c->ev[i] * c->ev[j];
            c->W[i + j * n].re = s * c->A[i + j * n].re;
            c->W[i + j * n].im = s * c->A[i + j * n].im;
        }
    st = heig(n, c->W, c->ev, 0, c->ar);
    if (st) return st;
    *e = c->ev[n - 1];
    return CTRL_OK;
}

/* sum of logs of the box slacks; *minv = smallest slack */
static double ab_box(const abc *c, const double *x, double *minv)
{
    ctrl_int i;
    double s = 0.0, mn = HUGE_VAL, t;
    for (i = 0; i < c->m - 1; ++i) {
        t = x[i] - AB_BETA;
        if (t < mn) mn = t;
        if (t > 0.0) s += log(t);
        t = AB_ALPHA - x[i];
        if (t < mn) mn = t;
        if (t > 0.0) s += log(t);
    }
    for (i = 0; i < c->mr; ++i) {
        t = x[c->m - 1 + i] + c->tau;
        if (t < mn) mn = t;
        if (t > 0.0) s += log(t);
        t = c->tau - x[c->m - 1 + i];
        if (t < mn) mn = t;
        if (t > 0.0) s += log(t);
    }
    *minv = mn;
    return s;
}

/* first derivative of the box barrier -log(slacks) w.r.t. x_k (without
 * sign, as AB13MD's DWORK(IW26)) and its second derivative */
static void ab_bar(const abc *c, const double *x, double *d1, double *d2)
{
    ctrl_int i;
    for (i = 0; i < c->m - 1; ++i) {
        double a = x[i] - AB_BETA, b = AB_ALPHA - x[i];
        if (d1) d1[i] = 1.0 / a - 1.0 / b;
        if (d2) d2[i] = 1.0 / (a * a) + 1.0 / (b * b);
    }
    for (i = 0; i < c->mr; ++i) {
        double a = x[c->m - 1 + i] + c->tau, b = c->tau - x[c->m - 1 + i];
        if (d1) d1[c->m - 1 + i] = 1.0 / a - 1.0 / b;
        if (d2) d2[c->m - 1 + i] = 1.0 / (a * a) + 1.0 / (b * b);
    }
}

/* log det of F from c->ev as AB13MD: max(det, eps) */
static double ab_logdet(const abc *c)
{
    ctrl_int i;
    double s = 0.0;
    if (c->ev[0] <= 0.0) return log(DBL_EPSILON);
    for (i = 0; i < c->n; ++i) s += log(c->ev[i]);
    return s < log(DBL_EPSILON) ? log(DBL_EPSILON) : s;
}

/* Fi = V diag(1/ev) V' */
static void ab_finv(const abc *c, const cx *V, cx *Fi)
{
    ctrl_int i, j, k, n = c->n;
    for (j = 0; j < n; ++j)
        for (i = 0; i <= j; ++i) {
            double sr = 0.0, si = 0.0;
            for (k = 0; k < n; ++k) {
                const cx a = V[i + k * n], b = V[j + k * n];
                double w = 1.0 / c->ev[k];
                /* a * conj(b) */
                sr += w * (a.re * b.re + a.im * b.im);
                si += w * (a.im * b.re - a.re * b.im);
            }
            Fi[i + j * n].re = sr;
            Fi[i + j * n].im = si;
            Fi[j + i * n].re = sr;
            Fi[j + i * n].im = -si;
        }
}

/* T_k = Fi*(lam*BB_k - AA_k), k = 0..mt-1 */
static void ab_T(const abc *c, cx *T, const cx *Fi, double lam)
{
    ctrl_int i, j, l, k, n = c->n, nn = c->nn;
    for (k = 0; k < c->mt; ++k) {
        const cx *ak = c->AA + k * nn;
        cx *tk = T + k * nn;
        for (j = 0; j < n; ++j) {
            for (i = 0; i < n; ++i) {
                double sr = 0.0, si = 0.0;
                for (l = 0; l < n; ++l) {
                    const cx f = Fi[i + l * n], a = ak[l + j * n];
                    sr -= f.re * a.re - f.im * a.im;
                    si -= f.re * a.im + f.im * a.re;
                }
                tk[i + j * n].re = sr;
                tk[i + j * n].im = si;
            }
            if (k < c->m - 1) {
                double bb = c->BBd[j + k * n];
                if (bb != 0.0)
                    for (i = 0; i < n; ++i) {
                        tk[i + j * n].re += lam * bb * Fi[i + j * n].re;
                        tk[i + j * n].im += lam * bb * Fi[i + j * n].im;
                    }
            }
        }
    }
}

/* solve the mt-by-mt symmetric system H*h = g (copy of H), rcond of H */
static int ab_solve(double *h, double *rcond, ctrl_int mt, const double *H, const double *g,
                    ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_lint lm = mt, one = 1, info = 0, *ipiv, *iw;
    double *L, *work, anorm = 0.0;
    ctrl_int i, j;
    L = ctrl_arena_doubles(ar, mt * mt);
    work = ctrl_arena_doubles(ar, 4 * mt + 4);
    ipiv = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)(mt + 1) * sizeof(ctrl_lint));
    iw = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)(mt + 1) * sizeof(ctrl_lint));
    if (!L || !work || !ipiv || !iw) FAIL(CTRL_E_NOMEM);
    for (j = 0; j < mt; ++j) {
        double s = 0.0;
        for (i = 0; i < mt; ++i) {
            L[i + j * mt] = H[i + j * mt];
            s += fabs(H[i + j * mt]);
        }
        if (s > anorm) anorm = s;
    }
    CTRL_F77(dgetrf)(&lm, &lm, L, &lm, ipiv, &info);
    if (info != 0) FAIL(CTRL_E_SINGULAR);
    if (rcond) {
        CTRL_F77(dgecon)("1", &lm, L, &lm, &anorm, rcond, work, iw, &info CTRL_SL1);
        if (info != 0) FAIL(CTRL_E_LAPACK);
    }
    if (h) {
        for (i = 0; i < mt; ++i) h[i] = g[i];
        CTRL_F77(dgetrs)("N", &lm, &one, L, &lm, ipiv, h, &lm, &info CTRL_SL1);
        if (info != 0) FAIL(CTRL_E_LAPACK);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* y = (lam, x) feasible: lam*B(x) - A(x) > 0 and inside the box */
static int ab_pos(abc *c, int *pos, const double *y)
{
    double mn;
    int st = ab_F(c, y[0], y + 1, NULL);
    if (st) return st;
    ab_box(c, y + 1, &mn);
    *pos = !(mn <= 0.0 || c->ev[0] <= 0.0);
    return CTRL_OK;
}

static double vdist(ctrl_int n, const double *a, const double *b)
{
    double s = 0.0;
    ctrl_int i;
    for (i = 0; i < n; ++i) s += (a[i] - b[i]) * (a[i] - b[i]);
    return sqrt(s);
}

/*
 * AB13MD: bound, D (n) and G (n) for the square n-by-n Z, m blocks of sizes
 * nb[] and types it[] (1 real, 2 complex). X (m+mr-1): warm start if fact,
 * on exit the information for a warm start. tol: AB13MD's TOL (convergence
 * of the centers' lambda); tol <= 0 gives AB13MD's 100*sqrt(eps).
 */
static int ab13md(double *bound, double *D, double *G, double *X, int fact, ctrl_int n,
                  const cx *Z, ctrl_int m, const ctrl_int *nb, const ctrl_int *it,
                  double tol, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    const double eps = DBL_EPSILON;
    const double tol2 = AB_C9 * eps, tol3 = AB_C6 * eps, tol4 = AB_C1, tol5 = AB_C1;
    const double regpar = AB_C8 * eps;
    abc c;
    ctrl_int i, j, k, l, mr = 0, mt, nn = n * n, nsum = 0, iter, *off;
    ctrl_int K, newton, guard;
    double znorm, svlam, cc, dlambd = 0.0, e = 0.0, emin, mn, phi, stsize, temp, pp, delta;
    double *dsc, *Wos, *rat, *x, *xE, *y, *yf, *yw, *y1, *y2, *xs, *xf, *xn;
    double *g, *h, *H, *d1, *d2, *h1;
    double eE;
    cx *Zs, *V, *Fi, *T;
    int st, pos;

    *bound = 0.0;
    if (tol <= 0.0) tol = AB_C7 * sqrt(eps);
    for (i = 0; i < m; ++i) {
        if (nb[i] < 1) return CTRL_E_ARG;
        if (it[i] == 1 && nb[i] > 1) return CTRL_E_ARG;
        if (it[i] != 1 && it[i] != 2) return CTRL_E_ARG;
        nsum += nb[i];
        if (it[i] == 1) ++mr;
    }
    if (nsum != n || m < 1) return CTRL_E_DIM;
    mt = m + mr - 1;
    for (i = 0; i < n; ++i) { D[i] = 1.0; G[i] = 0.0; }

    znorm = cnorm2(nn, Z, 1);
    if (znorm == 0.0) return CTRL_OK;
    if (nb[0] == n) {
        if (it[0] == 1) {
            *bound = Z[0].im != 0.0 ? 0.0 : fabs(Z[0].re);
            return CTRL_OK;
        }
        return zsmax(bound, n, n, Z, n, ar);
    }

    off = ctrl_arena_ints(ar, m + 1);
    dsc = ctrl_arena_doubles(ar, m);
    Wos = ctrl_arena_doubles(ar, m * m);
    rat = ctrl_arena_doubles(ar, m);
    Zs = ctrl_arena_cplx(ar, nn);
    if (!off || !dsc || !Wos || !rat || !Zs) FAIL(CTRL_E_NOMEM);
    off[0] = 0;
    for (i = 0; i < m; ++i) off[i + 1] = off[i] + nb[i];

    /* Osborne scaling (or the scaling of the previous call) */
    if (!fact) {
        for (i = 0; i < m * m; ++i) Wos[i] = 0.0;
        for (i = 0; i < m; ++i) { dsc[i] = 1.0; rat[i] = 0.0; }
        for (j = 0; j < m; ++j)
            for (i = 0; i < m; ++i)
                if (i != j) {
                    double s;
                    st = zsmax(&s, nb[i], nb[j], Z + off[i] + off[j] * n, n, ar);
                    if (st) FAIL(st);
                    Wos[i + j * m] = s + znorm * tol2;
                }
        for (guard = 0; guard < 10000; ++guard) {
            double hn = 0.0;
            for (i = 0; i < m; ++i) hn += (rat[i] - 1.0) * (rat[i] - 1.0);
            if (sqrt(hn) <= tol2) break;
            for (k = 0; k < m; ++k) {
                double cs = 0.0, rs = 0.0, r;
                for (i = 0; i < m; ++i) cs += Wos[i + k * m];
                for (j = 0; j < m; ++j) rs += Wos[k + j * m];
                r = sqrt(cs / rs);
                rat[k] = r;
                for (i = 0; i < m; ++i) Wos[i + k * m] /= r;
                for (j = 0; j < m; ++j) Wos[k + j * m] *= r;
                dsc[k] *= r;
            }
        }
        temp = 1.0 / dsc[0];
        for (i = 0; i < m; ++i) dsc[i] *= temp;
    } else {
        dsc[0] = 1.0;
        for (i = 1; i < m; ++i) dsc[i] = sqrt(X[i - 1]);
    }
    for (j = 0; j < m; ++j)
        for (i = 0; i < m; ++i) {
            double s = dsc[i] / dsc[j];
            ctrl_int p, q;
            for (q = off[j]; q < off[j + 1]; ++q)
                for (p = off[i]; p < off[i + 1]; ++p) {
                    Zs[p + q * n].re = Z[p + q * n].re * s;
                    Zs[p + q * n].im = Z[p + q * n].im * s;
                }
        }
    st = zsmax(&znorm, n, n, Zs, n, ar);
    if (st) FAIL(st);
    if (znorm == 0.0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    for (i = 0; i < nn; ++i) { Zs[i].re /= znorm; Zs[i].im /= znorm; }

    /* A0 = Z'*P1*Z, AA(:,k-1) = Z'*Pk*Z, AA(:,m-1+l) = j*(Pk*Z - Z'*Pk) */
    memset(&c, 0, sizeof(c));
    c.n = n; c.m = m; c.mr = mr; c.mt = mt; c.nn = nn; c.nb = nb; c.it = it; c.off = off;
    c.ar = ar;
    c.A0 = ctrl_arena_cplx(ar, nn);
    c.AA = ctrl_arena_cplx(ar, nn * (mt > 0 ? mt : 1));
    c.B0d = ctrl_arena_doubles(ar, n);
    c.BBd = ctrl_arena_doubles(ar, n * (m > 1 ? m - 1 : 1));
    c.A = ctrl_arena_cplx(ar, nn);
    c.W = ctrl_arena_cplx(ar, nn);
    c.B = ctrl_arena_doubles(ar, n);
    c.ev = ctrl_arena_doubles(ar, n);
    if (!c.A0 || !c.AA || !c.B0d || !c.BBd || !c.A || !c.W || !c.B || !c.ev) FAIL(CTRL_E_NOMEM);
    for (k = 0; k < m; ++k) {
        cx *dst = k == 0 ? c.A0 : c.AA + (k - 1) * nn;
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) {
                double sr = 0.0, si = 0.0;
                ctrl_int p;
                for (p = off[k]; p < off[k + 1]; ++p) {
                    const cx a = Zs[p + i * n], b = Zs[p + j * n];
                    sr += a.re * b.re + a.im * b.im;
                    si += a.re * b.im - a.im * b.re;
                }
                dst[i + j * n].re = sr;
                dst[i + j * n].im = si;
            }
        for (i = 0; i < n; ++i) {
            double pv = (i >= off[k] && i < off[k + 1]) ? 1.0 : 0.0;
            if (k == 0) c.B0d[i] = pv;
            else c.BBd[i + (k - 1) * n] = pv;
        }
    }
    l = 0;
    for (k = 0; k < m; ++k) {
        if (it[k] != 1) continue;
        {
            cx *dst = c.AA + (m - 1 + l) * nn;
            for (j = 0; j < n; ++j)
                for (i = 0; i < n; ++i) {
                    /* t = j*(P*Z - Z'*P): (P*Z)_ij = p_i Z_ij, (Z'*P)_ij = conj(Z_ji) p_j */
                    double pi = (i >= off[k] && i < off[k + 1]) ? 1.0 : 0.0;
                    double pj = (j >= off[k] && j < off[k + 1]) ? 1.0 : 0.0;
                    double dr = pi * Zs[i + j * n].re - pj * Zs[j + i * n].re;
                    double di = pi * Zs[i + j * n].im + pj * Zs[j + i * n].im;
                    dst[i + j * n].re = -di;
                    dst[i + j * n].im = dr;
                }
        }
        ++l;
    }

    x = ctrl_arena_doubles(ar, mt + 1);
    xE = ctrl_arena_doubles(ar, mt + 1);
    xs = ctrl_arena_doubles(ar, mt + 1);
    xf = ctrl_arena_doubles(ar, mt + 1);
    xn = ctrl_arena_doubles(ar, mt + 1);
    y = ctrl_arena_doubles(ar, mt + 1);
    yf = ctrl_arena_doubles(ar, mt + 1);
    yw = ctrl_arena_doubles(ar, mt + 1);
    y1 = ctrl_arena_doubles(ar, mt + 1);
    y2 = ctrl_arena_doubles(ar, mt + 1);
    g = ctrl_arena_doubles(ar, mt + 1);
    h = ctrl_arena_doubles(ar, mt + 1);
    h1 = ctrl_arena_doubles(ar, mt + 1);
    d1 = ctrl_arena_doubles(ar, mt + 1);
    d2 = ctrl_arena_doubles(ar, mt + 1);
    H = ctrl_arena_doubles(ar, mt * mt + 1);
    V = ctrl_arena_cplx(ar, nn);
    Fi = ctrl_arena_cplx(ar, nn);
    T = ctrl_arena_cplx(ar, nn * (mt > 0 ? mt : 1));
    if (!x || !xE || !xs || !xf || !xn || !y || !yf || !yw || !y1 || !y2 || !g || !h || !h1
        || !d1 || !d2 || !H || !V || !Fi || !T)
        FAIL(CTRL_E_NOMEM);

    for (i = 0; i < m - 1; ++i) x[i] = 1.0;
    if (mr > 0) {
        if (!fact) {
            for (i = 0; i < mr; ++i) x[m - 1 + i] = 0.0;
        } else {
            l = 0;
            for (k = 0; k < m; ++k)
                if (it[k] == 1) {
                    x[m - 1 + l] = X[m - 1 + l] / (dsc[k] * dsc[k]);
                    ++l;
                }
        }
    }
    svlam = 1.0 / eps;
    cc = 1.0;
    for (i = 0; i < mt * mt; ++i) H[i] = 0.0;
    for (i = 0; i < mt; ++i) H[i + i * mt] = 1.0;
    for (i = 0; i <= mt; ++i) yf[i] = 0.0;
    c.tau = 0.0;
    eE = HUGE_VAL;

    for (iter = 0; iter < 400; ++iter) {
        /* E = max eig(Binv*A) at x */
        st = ab_E(&c, &e, x);
        if (st) FAIL(st);
        if (e < eE) {
            eE = e;
            for (i = 0; i < mt; ++i) xE[i] = x[i];
        }
        if (mr > 0) {
            double snorm = 0.0;
            for (i = m - 1; i < mt; ++i)
                if (fabs(x[i]) > snorm) snorm = fabs(x[i]);
            c.tau = snorm > 40.0 ? AB_C7 : snorm > 8.0 ? 50.0 : snorm > 4.0 ? 10.0
                    : snorm > 1.0 ? 5.0 : 2.0;
        }
        if (iter == 0) {
            dlambd = e + AB_C1;
        } else {
            double ye = e;   /* y(1) */
            dlambd = (1.0 - AB_THETA) * ye + AB_THETA * yf[0];
            for (i = 0; i < mt; ++i) { xs[i] = x[i]; xf[i] = yf[i + 1]; }
            for (l = 0; l < 64; ++l) {
                double w = AB_THETA / pow(2.0, (double)l), cdiag;
                for (i = 0; i < mt; ++i) x[i] = (1.0 - w) * xs[i] + w * xf[i];
                /* W = A(x) - dlambd*B(x) + c*I: max eig <= 0 */
                cdiag = AB_THETA * AB_BETA * (yf[0] - ye) / 2.0;
                st = ab_F(&c, dlambd, x, NULL);
                if (st) FAIL(st);
                /* eig(W) = -eig(F) + cdiag */
                if (-c.ev[0] + cdiag <= 0.0) break;
            }
            if (l == 64) break;   /* no admissible point: keep the best bound */
        }
        y[0] = dlambd;
        for (i = 0; i < mt; ++i) y[i + 1] = x[i];
        if (svlam - dlambd < tol) break;
        svlam = dlambd;

        /* damped steps with the previous Hessian */
        for (K = 0; K < m; ++K) {
            double ld, phib, bx;
            st = ab_F(&c, dlambd, x, V);
            if (st) FAIL(st);
            ld = ab_logdet(&c);
            ab_finv(&c, V, Fi);
            bx = ab_box(&c, x, &mn);
            phi = -ld - bx;
            ab_T(&c, T, Fi, dlambd);
            ab_bar(&c, x, d1, NULL);
            for (k = 0; k < mt; ++k) {
                double tr = 0.0;
                for (i = 0; i < n; ++i) tr += T[k * nn + i + i * n].re;
                g[k] = -tr - d1[k];
            }
            st = ab_solve(h, NULL, mt, H, g, ar);
            if (st) FAIL(st == CTRL_E_SINGULAR ? CTRL_E_LAPACK : st);
            stsize = 1.0;
            {
                int lpos = 0, lneg = 0;
                double tpos = 0.0, tneg = 0.0;
                for (i = 0; i < m - 1; ++i) {
                    if (h[i] > 0.0) {
                        temp = (x[i] - AB_BETA) / h[i];
                        tpos = lpos++ ? (temp < tpos ? temp : tpos) : temp;
                    }
                }
                if (lpos) stsize = stsize < tpos ? stsize : tpos;
                for (i = 0; i < m - 1; ++i) {
                    if (h[i] < 0.0) {
                        temp = (AB_ALPHA - x[i]) / (-h[i]);
                        tneg = lneg++ ? (temp < tneg ? temp : tneg) : temp;
                    }
                }
                if (lneg) stsize = stsize < tneg ? stsize : tneg;
                if (mr > 0) {
                    lpos = lneg = 0;
                    for (i = 0; i < mr; ++i) {
                        double hg = h[m - 1 + i], xg = x[m - 1 + i];
                        if (hg > 0.0) {
                            temp = (xg + c.tau) / hg;
                            tpos = lpos++ ? (temp < tpos ? temp : tpos) : temp;
                        }
                    }
                    if (lpos) stsize = stsize < tpos ? stsize : tpos;
                    for (i = 0; i < mr; ++i) {
                        double hg = h[m - 1 + i], xg = x[m - 1 + i];
                        if (hg < 0.0) {
                            temp = (c.tau - xg) / (-hg);
                            tneg = lneg++ ? (temp < tneg ? temp : tneg) : temp;
                        }
                    }
                    if (lneg) stsize = stsize < tneg ? stsize : tneg;
                }
            }
            stsize *= AB_C4;
            if (stsize >= tol4) {
                for (i = 0; i < mt; ++i) xn[i] = x[i] - stsize * h[i];
                st = ab_F(&c, dlambd, xn, NULL);
                if (st) FAIL(st);
                bx = ab_box(&c, xn, &mn);
                emin = c.ev[0];
                if (emin <= 0.0 || mn <= 0.0) {
                    stsize /= 10.0;
                } else {
                    double s = 0.0;
                    for (i = 0; i < n; ++i) s += log(c.ev[i]);
                    phib = -(s + bx);
                    if (phib >= phi) stsize /= 10.0;
                    else for (i = 0; i < mt; ++i) x[i] = xn[i];
                }
            }
            if (stsize < tol4) break;
        }

        /* Newton's method for the analytic center */
        for (newton = 0; newton < 200; ++newton) {
            double ld, bx, rcond, hnorm;
            int gtest;
            st = ab_F(&c, dlambd, x, V);
            if (st) FAIL(st);
            ld = ab_logdet(&c);
            ab_finv(&c, V, Fi);
            bx = ab_box(&c, x, &mn);
            phi = -ld - bx;
            ab_T(&c, T, Fi, dlambd);
            ab_bar(&c, x, d1, d2);
            for (k = 0; k < mt; ++k) {
                double tr = 0.0;
                for (i = 0; i < n; ++i) tr += T[k * nn + i + i * n].re;
                g[k] = -tr - d1[k];
            }
            for (k = 0; k < mt; ++k)
                for (j = 0; j <= k; ++j) {
                    const cx *tk = T + k * nn, *tj = T + j * nn;
                    double s = 0.0;
                    ctrl_int a, bb;
                    for (bb = 0; bb < n; ++bb)
                        for (a = 0; a < n; ++a)
                            s += tk[a + bb * n].re * tj[bb + a * n].re
                                 - tk[a + bb * n].im * tj[bb + a * n].im;
                    H[k + j * mt] = s;
                    H[j + k * mt] = s;
                }
            for (k = 0; k < mt; ++k) H[k + k * mt] += d2[k];
            hnorm = 0.0;
            for (i = 0; i < mt * mt; ++i) hnorm += H[i] * H[i];
            hnorm = sqrt(hnorm);
            for (guard = 0; guard < 60; ++guard) {
                st = ab_solve(NULL, &rcond, mt, H, g, ar);
                if (st == CTRL_E_SINGULAR) rcond = 0.0;
                else if (st) FAIL(st);
                if (rcond >= tol3) break;
                for (i = 0; i < mt; ++i) H[i + i * mt] += hnorm * regpar;
                hnorm = 0.0;
                for (i = 0; i < mt * mt; ++i) hnorm += H[i] * H[i];
                hnorm = sqrt(hnorm);
            }
            st = ab_solve(h, NULL, mt, H, g, ar);
            if (st) FAIL(st == CTRL_E_SINGULAR ? CTRL_E_LAPACK : st);
            /* Goldstein test on x - h */
            gtest = 0;
            for (i = 0; i < mt; ++i) xn[i] = x[i] - h[i];
            st = ab_F(&c, dlambd, xn, NULL);
            if (st) FAIL(st);
            bx = ab_box(&c, xn, &mn);
            pp = 0.0;
            for (i = 0; i < mt; ++i) pp += g[i] * h[i];
            if (!(c.ev[0] <= 0.0 || mn <= 0.0)) {
                double s = 0.0, t1;
                for (i = 0; i < n; ++i) s += log(c.ev[i]);
                t1 = -(s + bx);
                if (t1 >= phi - AB_C4 * pp && t1 < phi - AB_C2 * pp) gtest = 1;
            }
            delta = sqrt(pp > 0.0 ? pp : 0.0);
            if (gtest || delta <= AB_C3)
                for (i = 0; i < mt; ++i) x[i] -= h[i];
            else
                for (i = 0; i < mt; ++i) x[i] -= h[i] / (1.0 + delta);
            if (delta < tol5) break;
        }

        /* yf = (lambda, x): analytic center; tangent to the path of centers */
        yf[0] = dlambd;
        for (i = 0; i < mt; ++i) yf[i + 1] = x[i];
        for (i = 0; i <= mt; ++i) yw[i] = yf[i];
        /* c.B holds B at the last Goldstein trial point, as in AB13MD */
        for (k = 0; k < mt; ++k) {
            const cx *tk = T + k * nn;
            double s = 0.0;
            for (j = 0; j < n; ++j)
                for (i = 0; i < n; ++i) {
                    /* conj(T_k(i,j)) * B_i * Fi(i,j) */
                    const cx t = tk[i + j * n], f = Fi[i + j * n];
                    s += c.B[i] * (t.re * f.re + t.im * f.im);
                }
            h1[k] = s;
        }
        st = ab_solve(h, NULL, mt, H, h1, ar);
        if (st) FAIL(st == CTRL_E_SINGULAR ? CTRL_E_LAPACK : st);
        {
            double hn = 0.0;
            for (i = 0; i < mt; ++i) hn += h[i] * h[i];
            hn = sqrt(hn);
            if (!(hn > 0.0)) break;
            y[0] = dlambd - cc / hn;
            for (i = 0; i < mt; ++i) y[i + 1] = x[i] + cc * h[i] / hn;
        }
        st = ab_pos(&c, &pos, y);
        if (st) FAIL(st);
        for (guard = 0; pos && guard < 200; ++guard) {
            for (i = 0; i <= mt; ++i) {
                y2[i] = y[i];
                y[i] = y[i] + AB_C5 * (y[i] - yw[i]);
            }
            for (i = 0; i <= mt; ++i) yw[i] = y2[i];
            st = ab_pos(&c, &pos, y);
            if (st) FAIL(st);
        }
        for (guard = 0; guard < 200; ++guard) {
            for (i = 0; i <= mt; ++i) y1[i] = (y[i] + yw[i]) / 2.0;
            st = ab_pos(&c, &pos, y1);
            if (st) FAIL(st);
            if (pos) for (i = 0; i <= mt; ++i) yw[i] = y1[i];
            else for (i = 0; i <= mt; ++i) y[i] = y1[i];
            if (vdist(mt + 1, y, yw) < vdist(mt + 1, y, yf) * AB_THETA) break;
        }
        cc = vdist(mt + 1, yw, yf);
        for (i = 0; i < mt; ++i) x[i] = yw[i + 1];
    }

    /* bound, D and G at the x of the best E */
    *bound = sqrt(eE > 0.0 ? eE : 0.0) * znorm;
    for (i = 0; i < m - 1; ++i) xE[i] *= dsc[i + 1] * dsc[i + 1];
    for (k = 1; k < m; ++k) {
        double d = sqrt(xE[k - 1]);
        for (i = off[k]; i < off[k + 1]; ++i) D[i] = d;
    }
    l = 0;
    for (k = 0; k < m; ++k)
        if (it[k] == 1) {
            xE[m - 1 + l] *= dsc[k] * dsc[k];
            G[off[k + 1] - 1] = xE[m - 1 + l] * znorm;
            ++l;
        }
    if (X)
        for (i = 0; i < mt; ++i) X[i] = xE[i];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * Osborne scaling (AB13MD's; the 'f' option with real blocks, and the
 * start of the complex fast path)
 * ==================================================================== */
/*
 * The block norms are regularized by tol2 * |Z|_F (AB13MD's; it keeps
 * reducible matrices balanced). With a badly scaled Z (S M S^-1, S spread
 * over 1e+-6) that term swamps the small blocks and the balance is far off
 * (measured: a bound 1e5 times mu). passes > 1 repeats the balance with the
 * term taken from the balanced matrix's norm until that norm settles: the
 * result is then (nearly) invariant under diagonal similarity.
 */
static int osborne_p(double *dsc, ctrl_int n, const cx *Z, ctrl_int m, const ctrl_int *off,
                     int passes, int stall, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    double *W, *Nb, *Fb, *rat, znorm = 0.0, zprev = 0.0, tol2 = AB_C9 * DBL_EPSILON, t;
    double amax = 0.0;
    ctrl_int i, j, k, guard;
    int st, pass;
    W = ctrl_arena_doubles(ar, m * m);
    Nb = ctrl_arena_doubles(ar, m * m);
    Fb = ctrl_arena_doubles(ar, m * m);
    rat = ctrl_arena_doubles(ar, m);
    if (!W || !Nb || !Fb || !rat) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < m; ++i) dsc[i] = 1.0;
    for (i = 0; i < n * n; ++i) {
        double a = fabs(Z[i].re) > fabs(Z[i].im) ? fabs(Z[i].re) : fabs(Z[i].im);
        if (a > amax) amax = a;
    }
    if (m == 1 || !(amax > 0.0)) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    /* block 2-norms and squared Frobenius norms (of Z / amax: only the
     * ratios count, and the squares cannot overflow) */
    for (j = 0; j < m; ++j)
        for (i = 0; i < m; ++i) {
            double s = 0.0, fr = 0.0;
            ctrl_int p, q;
            for (q = off[j]; q < off[j + 1]; ++q)
                for (p = off[i]; p < off[i + 1]; ++p) {
                    double re = Z[p + q * n].re / amax, im = Z[p + q * n].im / amax;
                    fr += re * re + im * im;
                }
            if (i != j && fr > 0.0) {
                st = zsmax(&s, off[i + 1] - off[i], off[j + 1] - off[j],
                           Z + off[i] + off[j] * n, n, ar);
                if (st) FAIL(st);
            }
            Nb[i + j * m] = s / amax;
            Fb[i + j * m] = fr;
        }
    for (pass = 0; pass < passes; ++pass) {
        double hold = HUGE_VAL;
        /* |diag(dsc) Z diag(dsc)^-1|_F */
        double z2 = 0.0;
        for (j = 0; j < m; ++j)
            for (i = 0; i < m; ++i) {
                double f = dsc[i] / dsc[j];
                z2 += f * f * Fb[i + j * m];
            }
        znorm = sqrt(z2);
        if (znorm == 0.0 || !isfinite(znorm)) break;
        if (pass > 0 && fabs(log(znorm / zprev)) < 1e-2) break;
        zprev = znorm;
        for (j = 0; j < m; ++j)
            for (i = 0; i < m; ++i)
                W[i + j * m] = i == j ? 0.0 : Nb[i + j * m] * dsc[i] / dsc[j] + znorm * tol2;
        for (i = 0; i < m; ++i) rat[i] = 0.0;
        for (guard = 0; guard < 10000; ++guard) {
            double hn = 0.0;
            for (i = 0; i < m; ++i) hn += (rat[i] - 1.0) * (rat[i] - 1.0);
            if (sqrt(hn) <= tol2) break;
            if (stall && guard % OSB_STALL == 0) {
                /* a start only: stop once 50 sweeps no longer halve the
                 * residual (a nearly decoupled block drifts slowly for
                 * the whole guard; measured 6 scalar blocks, 3 ms of 4) */
                if (hn > 0.25 * hold) break;
                hold = hn;
            }
            for (k = 0; k < m; ++k) {
                double cs = 0.0, rs = 0.0, r;
                for (i = 0; i < m; ++i) cs += W[i + k * m];
                for (j = 0; j < m; ++j) rs += W[k + j * m];
                r = sqrt(cs / rs);
                rat[k] = r;
                for (i = 0; i < m; ++i) W[i + k * m] /= r;
                for (j = 0; j < m; ++j) W[k + j * m] *= r;
                dsc[k] *= r;
            }
        }
        t = 1.0 / dsc[0];
        for (i = 0; i < m; ++i) dsc[i] *= t;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static int osborne(double *dsc, ctrl_int n, const cx *Z, ctrl_int m, const ctrl_int *off,
                   ctrl_arena *ar)
{
    return osborne_p(dsc, n, Z, m, off, 1, 0, ar);
}

/* Zs = diag(d) Z diag(d)^-1, d constant on the blocks (off) */
static void block_similar(cx *Zs, ctrl_int n, const cx *Z, ctrl_int m, const ctrl_int *off,
                          const double *d)
{
    ctrl_int i, j, bi, bj;
    for (bj = 0; bj < m; ++bj)
        for (bi = 0; bi < m; ++bi) {
            double f = d[bi] / d[bj];
            for (j = off[bj]; j < off[bj + 1]; ++j)
                for (i = off[bi]; i < off[bi + 1]; ++i) {
                    Zs[i + j * n].re = f * Z[i + j * n].re;
                    Zs[i + j * n].im = f * Z[i + j * n].im;
                }
        }
}

/* sigma_max(diag(d) Z diag(d)^-1), d constant on the blocks (off) */
static int scaled_smax(double *s, cx *u, cx *v, ctrl_int n, const cx *Z, ctrl_int m,
                       const ctrl_int *off, const double *d, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    cx *T = ctrl_arena_cplx(ar, n * n);
    double *sv = ctrl_arena_doubles(ar, n);
    ctrl_int i, j, bi, bj;
    int st;
    if (!T || !sv) FAIL(CTRL_E_NOMEM);
    for (bj = 0; bj < m; ++bj)
        for (bi = 0; bi < m; ++bi) {
            double f = d[bi] / d[bj];
            for (j = off[bj]; j < off[bj + 1]; ++j)
                for (i = off[bi]; i < off[bi + 1]; ++i) {
                    T[i + j * n].re = f * Z[i + j * n].re;
                    T[i + j * n].im = f * Z[i + j * n].im;
                }
        }
    st = zsvd(sv, u, v, n, n, T, n, ar);
    if (st) FAIL(st);
    *s = sv[0];
    if (n > 1 && u) s[1] = sv[1];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ---- minimum-norm element over the spectraplex ----------------------------
 * For Hermitian k-by-k A_i (i < p) find X >= 0, tr X = 1, minimizing
 * sum_i (tr X A_i)^2. Real coordinates: X = sum_l x_l B_l with the basis
 * B_l orthonormal under Re tr(XY): E_aa, (E_ab + E_ba)/sqrt2 and
 * i(E_ab - E_ba)/sqrt2 (a < b); tr(X A_i) = (C x)_i. */
#define SPLX_KMAX 8
#define SPLX_SQRT2 1.41421356237309504880

static void herm_coef(double *C, ctrl_int p, ctrl_int k, const cx *A)
{
    ctrl_int i, a, b, l;
    for (i = 0; i < p; ++i) {
        const cx *Ai = A + i * k * k;
        l = 0;
        for (a = 0; a < k; ++a) C[i + (l++) * p] = Ai[a + a * k].re;
        for (b = 1; b < k; ++b)
            for (a = 0; a < b; ++a) {
                C[i + (l++) * p] = SPLX_SQRT2 * Ai[a + b * k].re;
                C[i + (l++) * p] = SPLX_SQRT2 * Ai[a + b * k].im;
            }
    }
}

static void x_to_herm(cx *X, const double *x, ctrl_int k)
{
    ctrl_int a, b, l = 0;
    for (a = 0; a < k; ++a) { X[a + a * k].re = x[l++]; X[a + a * k].im = 0.0; }
    for (b = 1; b < k; ++b)
        for (a = 0; a < b; ++a) {
            double sr = x[l++] / SPLX_SQRT2, si = x[l++] / SPLX_SQRT2;
            X[a + b * k].re = sr;
            X[a + b * k].im = si;
            X[b + a * k].re = sr;
            X[b + a * k].im = -si;
        }
}

static void herm_to_x(double *x, const cx *X, ctrl_int k)
{
    ctrl_int a, b, l = 0;
    for (a = 0; a < k; ++a) x[l++] = X[a + a * k].re;
    for (b = 1; b < k; ++b)
        for (a = 0; a < b; ++a) {
            x[l++] = SPLX_SQRT2 * 0.5 * (X[a + b * k].re + X[b + a * k].re);
            x[l++] = SPLX_SQRT2 * 0.5 * (X[a + b * k].im - X[b + a * k].im);
        }
}

/* Euclidean projection of v (r entries) onto the unit simplex */
static void simplex_proj(double *v, ctrl_int r)
{
    double u[SPLX_KMAX], cs = 0.0, th = 0.0;
    ctrl_int i, j;
    for (i = 0; i < r; ++i) u[i] = v[i];
    for (i = 1; i < r; ++i) {               /* descending */
        double t = u[i];
        for (j = i; j > 0 && u[j - 1] < t; --j) u[j] = u[j - 1];
        u[j] = t;
    }
    for (i = 0; i < r; ++i) {
        cs += u[i];
        if (u[i] - (cs - 1.0) / (double)(i + 1) > 0.0) th = (cs - 1.0) / (double)(i + 1);
    }
    for (i = 0; i < r; ++i) v[i] = v[i] > th ? v[i] - th : 0.0;
}

/* x <- projection of x onto the spectraplex (k-by-k) */
static int splx_proj(double *x, ctrl_int k, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    cx *X = ctrl_arena_cplx(ar, k * k), *Y = ctrl_arena_cplx(ar, k * k);
    double ev[SPLX_KMAX];
    ctrl_int a, b, j;
    int st;
    if (!X || !Y) FAIL(CTRL_E_NOMEM);
    x_to_herm(X, x, k);
    st = heig(k, X, ev, 1, ar);
    if (st) FAIL(st);
    simplex_proj(ev, k);
    for (b = 0; b < k; ++b)
        for (a = 0; a < k; ++a) {
            double re = 0.0, im = 0.0;
            for (j = 0; j < k; ++j) {
                cx qa = X[a + j * k], qb = X[b + j * k];
                /* ev_j q_a conj(q_b) */
                re += ev[j] * (qa.re * qb.re + qa.im * qb.im);
                im += ev[j] * (qa.im * qb.re - qa.re * qb.im);
            }
            Y[a + b * k].re = re;
            Y[a + b * k].im = im;
        }
    herm_to_x(x, Y, k);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static double cx_norm(const double *C, ctrl_int p, ctrl_int K, const double *x, double *r)
{
    double s = 0.0;
    ctrl_int i, l;
    for (i = 0; i < p; ++i) {
        double t = 0.0;
        for (l = 0; l < K; ++l) t += C[i + l * p] * x[l];
        if (r) r[i] = t;
        s += t * t;
    }
    return sqrt(s);
}

/* min |C x| on the affine set tr X = 1 (no X >= 0), closest to I/k:
 * x = I/k + z, z = -(C P)^+ C x0 with P the projector on tr X = 0 */
static int splx_affine(double *x, const double *C, ctrl_int p, ctrl_int k, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int K = k * k, i, j, l;
    ctrl_lint lK = K, lw = 3 * K + 64, info = 0;
    double *CP = ctrl_arena_doubles(ar, p * K), *G = ctrl_arena_doubles(ar, K * K);
    double *ev = ctrl_arena_doubles(ar, K), *w = ctrl_arena_doubles(ar, (ctrl_int)lw);
    double *bq = ctrl_arena_doubles(ar, K), *b = ctrl_arena_doubles(ar, p + 1), emax;
    if (!CP || !G || !ev || !w || !bq || !b) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < p; ++i) {
        double m = 0.0;
        for (l = 0; l < k; ++l) m += C[i + l * p];
        m /= (double)k;
        b[i] = m;                                   /* C x0 */
        for (l = 0; l < K; ++l) CP[i + l * p] = C[i + l * p] - (l < k ? m : 0.0);
    }
    for (j = 0; j < K; ++j)
        for (l = 0; l < K; ++l) {
            double t = 0.0;
            for (i = 0; i < p; ++i) t += CP[i + l * p] * CP[i + j * p];
            G[l + j * K] = t;
        }
    CTRL_F77(dsyev)("V", "U", &lK, G, &lK, ev, w, &lw, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    emax = ev[K - 1] > 0.0 ? ev[K - 1] : 0.0;
    /* bq = Q' (CP)' b */
    for (j = 0; j < K; ++j) {
        double t = 0.0;
        for (l = 0; l < K; ++l) {
            double cb = 0.0;
            for (i = 0; i < p; ++i) cb += CP[i + l * p] * b[i];
            t += G[l + j * K] * cb;
        }
        bq[j] = ev[j] > 1e-12 * emax && ev[j] > 0.0 ? t / ev[j] : 0.0;
    }
    for (l = 0; l < K; ++l) {
        double t = 0.0;
        for (j = 0; j < K; ++j) t += G[l + j * K] * bq[j];
        x[l] = (l < k ? 1.0 / (double)k : 0.0) - t;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* the smallest eigenvalue of X(x) */
static int splx_minev(double *emin, const double *x, ctrl_int k, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    cx *X = ctrl_arena_cplx(ar, k * k);
    double ev[SPLX_KMAX];
    int st;
    if (!X) FAIL(CTRL_E_NOMEM);
    x_to_herm(X, x, k);
    st = heig(k, X, ev, 1, ar);
    if (st) FAIL(st);
    *emin = ev[0];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/*
 * min |(tr X A_i)_i| over the spectraplex, k <= SPLX_KMAX: the affine
 * least-squares solution when it is positive semidefinite (then optimal);
 * else accelerated projected gradient (FISTA with restarts) and a
 * least-squares polish on the face of its final point (its range). Any X
 * returned is feasible, so res bounds the minimum from above. x: k*k.
 */
static int splx_minnorm(double *res, double *x, const cx *A, ctrl_int p, ctrl_int k,
                        ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int K = k * k, i, l, it;
    double *C = ctrl_arena_doubles(ar, p * K), *xs = ctrl_arena_doubles(ar, K);
    double *yv = ctrl_arena_doubles(ar, K), *xo = ctrl_arena_doubles(ar, K);
    double *gr = ctrl_arena_doubles(ar, K), *r = ctrl_arena_doubles(ar, p + 1);
    double best, emin, Lc = 0.0, t = 1.0, fo;
    int st;
    if (!C || !xs || !yv || !xo || !gr || !r) FAIL(CTRL_E_NOMEM);
    herm_coef(C, p, k, A);
    st = splx_affine(xs, C, p, k, ar);
    if (st) FAIL(st);
    st = splx_minev(&emin, xs, k, ar);
    if (st) FAIL(st);
    if (emin >= -1e-14) {
        memcpy(x, xs, (size_t)K * sizeof(double));
        *res = cx_norm(C, p, K, x, NULL);
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    /* FISTA from I/k; L = |C|_F^2 >= lambda_max(C'C) */
    for (i = 0; i < p * K; ++i) Lc += C[i] * C[i];
    for (l = 0; l < K; ++l) x[l] = yv[l] = l < k ? 1.0 / (double)k : 0.0;
    best = fo = cx_norm(C, p, K, x, NULL);
    if (Lc > 0.0) {
        for (it = 0; it < 400 && best > 1e-9; ++it) {
            double tn, fn;
            cx_norm(C, p, K, yv, r);
            for (l = 0; l < K; ++l) {
                double s = 0.0;
                for (i = 0; i < p; ++i) s += C[i + l * p] * r[i];
                gr[l] = s;
            }
            memcpy(xo, x, (size_t)K * sizeof(double));
            for (l = 0; l < K; ++l) x[l] = yv[l] - gr[l] / Lc;
            st = splx_proj(x, k, ar);
            if (st) FAIL(st);
            fn = cx_norm(C, p, K, x, NULL);
            if (fn > fo) {                        /* restart */
                t = 1.0;
                memcpy(yv, x, (size_t)K * sizeof(double));
            } else {
                tn = 0.5 * (1.0 + sqrt(1.0 + 4.0 * t * t));
                for (l = 0; l < K; ++l) yv[l] = x[l] + (t - 1.0) / tn * (x[l] - xo[l]);
                t = tn;
            }
            fo = fn;
            if (fn < best) best = fn;
        }
    }
    best = cx_norm(C, p, K, x, NULL);
    /* polish on the face X = Q Y Q^H of the final point */
    {
        cx *Xc = ctrl_arena_cplx(ar, K), *Ar = ctrl_arena_cplx(ar, p * K + 1);
        cx *Yc = ctrl_arena_cplx(ar, K), *Xn = ctrl_arena_cplx(ar, K);
        double ev[SPLX_KMAX], *xr = ctrl_arena_doubles(ar, K), *Cr = ctrl_arena_doubles(ar, p * K);
        double *xn = ctrl_arena_doubles(ar, K);
        ctrl_int rk = 0, j0, a, b, c, e;
        if (!Xc || !Ar || !Yc || !Xn || !xr || !Cr || !xn) FAIL(CTRL_E_NOMEM);
        x_to_herm(Xc, x, k);
        st = heig(k, Xc, ev, 1, ar);
        if (st) FAIL(st);
        for (j0 = 0; j0 < k && ev[j0] <= 1e-10 * ev[k - 1]; ++j0) {}
        rk = k - j0;                            /* Q = columns j0..k-1 */
        if (rk >= 1 && rk < k) {
            /* A'_i = Q^H A_i Q (rk-by-rk) */
            for (i = 0; i < p; ++i) {
                const cx *Ai = A + i * K;
                cx *Bi = Ar + i * rk * rk;
                for (b = 0; b < rk; ++b)
                    for (a = 0; a < rk; ++a) {
                        double re = 0.0, im = 0.0;
                        const cx *qa = Xc + (j0 + a) * k, *qb = Xc + (j0 + b) * k;
                        for (e = 0; e < k; ++e) {
                            double tr = 0.0, ti = 0.0;      /* (A_i q_b)_e */
                            for (c = 0; c < k; ++c) {
                                cx av = Ai[e + c * k], qv = qb[c];
                                tr += av.re * qv.re - av.im * qv.im;
                                ti += av.re * qv.im + av.im * qv.re;
                            }
                            re += qa[e].re * tr + qa[e].im * ti;   /* conj(qa_e) * . */
                            im += qa[e].re * ti - qa[e].im * tr;
                        }
                        Bi[a + b * rk].re = re;
                        Bi[a + b * rk].im = im;
                    }
            }
            herm_coef(Cr, p, rk, Ar);
            st = splx_affine(xr, Cr, p, rk, ar);
            if (st) FAIL(st);
            st = splx_minev(&emin, xr, rk, ar);
            if (st) FAIL(st);
            if (emin >= -1e-14) {
                double fr = cx_norm(Cr, p, rk * rk, xr, NULL);
                if (fr < best) {
                    /* X = Q Y Q^H */
                    x_to_herm(Yc, xr, rk);
                    for (b = 0; b < k; ++b)
                        for (a = 0; a < k; ++a) {
                            double re = 0.0, im = 0.0;
                            ctrl_int u, v;
                            for (v = 0; v < rk; ++v)
                                for (u = 0; u < rk; ++u) {
                                    cx qa = Xc[a + (j0 + u) * k], qb = Xc[b + (j0 + v) * k];
                                    cx y = Yc[u + v * rk];
                                    /* qa * y * conj(qb) */
                                    double tr = qa.re * y.re - qa.im * y.im;
                                    double ti = qa.re * y.im + qa.im * y.re;
                                    re += tr * qb.re + ti * qb.im;
                                    im += ti * qb.re - tr * qb.im;
                                }
                            Xn[a + b * k].re = re;
                            Xn[a + b * k].im = im;
                        }
                    herm_to_x(xn, Xn, k);
                    memcpy(x, xn, (size_t)K * sizeof(double));
                    best = cx_norm(C, p, K, x, NULL);
                }
            }
        }
    }
    *res = best;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/*
 * Kink certificate of the complex D-scaled bound at the scalings d. Where
 * sigma_1 = sigma_2 for S = diag(d) Z diag(d)^-1 (the usual case at the
 * minimum when mu < the bound, or with many blocks) f = sigma_max has no
 * gradient and the smooth test never passes. Its subdifferential is
 *   { f * (Re tr(X A_i))_i : X >= 0 Hermitian 2x2, tr X = 1 },
 *   A_i = U_i^H U_i - V_i^H V_i  (rows of block i, i >= 1; block 0 fixed)
 * with U, V the two top singular vector pairs. X = (I + w1 sx + w2 sy +
 * w3 sz)/2, |w| <= 1 (Pauli matrices) makes an element g0 + G w, linear in
 * w; res = min over the ball of |g0 + G w| / f, a ball-constrained least
 * squares problem (3x3 eigenproblem and a secular equation). res ~ 0
 * certifies the minimum as the smooth test does (with k = 1 it is that
 * test). Multiplicity k (sigma_k >= f (1 - tol)) up to SPLX_KMAX: X is
 * k-by-k (spectraplex) and the minimum-norm element comes from
 * splx_minnorm. gs (optional, m - 1): that element (the steepest-descent
 * direction of the cluster is -gs).
 */
static int kink_cert(double *res, double *gs, ctrl_int n, const cx *Z, ctrl_int m,
                     const ctrl_int *off, const double *d, double tol, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int p = m - 1, i, j, it, k;
    ctrl_lint ln = n, lwork, info = 0, three = 3, lw3 = 64;
    cx *T, *U, *VT, *work;
    double *sv, *rwork, *g0, *G, H[9], b[3], ev[3], wk[64], c[3], w[3], f, bn, emax;
    *res = HUGE_VAL;
    if (n < 2 || m < 2) return CTRL_OK;
    lwork = 3 * n + 64 * n;
    T = ctrl_arena_cplx(ar, n * n);
    U = ctrl_arena_cplx(ar, n * n);
    VT = ctrl_arena_cplx(ar, n * n);
    work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
    sv = ctrl_arena_doubles(ar, n);
    rwork = ctrl_arena_doubles(ar, 5 * n + 5);
    g0 = ctrl_arena_doubles(ar, p);
    G = ctrl_arena_doubles(ar, 3 * p);
    if (!T || !U || !VT || !work || !sv || !rwork || !g0 || !G) FAIL(CTRL_E_NOMEM);
    {
        ctrl_int bi, bj;
        for (bj = 0; bj < m; ++bj)
            for (bi = 0; bi < m; ++bi) {
                double s = d[bi] / d[bj];
                for (j = off[bj]; j < off[bj + 1]; ++j)
                    for (i = off[bi]; i < off[bi + 1]; ++i) {
                        T[i + j * n].re = s * Z[i + j * n].re;
                        T[i + j * n].im = s * Z[i + j * n].im;
                    }
            }
    }
    for (i = 0; i < n * n; ++i)
        if (!isfinite(T[i].re) || !isfinite(T[i].im)) {
            ctrl_arena_release(ar, mark);
            return CTRL_OK;
        }
    CTRL_F77(zgesvd)("S", "S", &ln, &ln, T, &ln, sv, U, &ln, VT, &ln, work, &lwork, rwork,
                     &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    f = sv[0];
    if (!(f > 0.0)) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    for (k = 1; k < n && k < SPLX_KMAX && sv[k] >= f * (1.0 - tol); ++k) {}
    if (k == 1) {
        /* smooth: the gradient f (|u_i|^2 - |v_i|^2) */
        double r2 = 0.0;
        for (i = 0; i < p; ++i) {
            double gi = 0.0;
            for (j = off[i + 1]; j < off[i + 2]; ++j)
                gi += U[j].re * U[j].re + U[j].im * U[j].im
                      - VT[j * n].re * VT[j * n].re - VT[j * n].im * VT[j * n].im;
            gi *= f;
            if (gs) gs[i] = gi;
            r2 += gi * gi;
        }
        *res = sqrt(r2) / f;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    if (k >= 3) {
        /* A_i = U_i^H U_i - V_i^H V_i (k-by-k), spectraplex */
        cx *A = ctrl_arena_cplx(ar, p * k * k), *X = ctrl_arena_cplx(ar, k * k);
        double *x = ctrl_arena_doubles(ar, k * k), r;
        ctrl_int a, bb, st;
        if (!A || !X || !x) FAIL(CTRL_E_NOMEM);
        for (i = 0; i < p; ++i) {
            cx *Ai = A + i * k * k;
            for (bb = 0; bb < k; ++bb)
                for (a = 0; a < k; ++a) {
                    double re = 0.0, im = 0.0;
                    for (j = off[i + 1]; j < off[i + 2]; ++j) {
                        cx ua = U[j + a * n], ub = U[j + bb * n];
                        cx va, vb;
                        va.re = VT[a + j * n].re;  va.im = -VT[a + j * n].im;
                        vb.re = VT[bb + j * n].re; vb.im = -VT[bb + j * n].im;
                        /* conj(ua) ub - conj(va) vb */
                        re += ua.re * ub.re + ua.im * ub.im - (va.re * vb.re + va.im * vb.im);
                        im += ua.re * ub.im - ua.im * ub.re - (va.re * vb.im - va.im * vb.re);
                    }
                    Ai[a + bb * k].re = re;
                    Ai[a + bb * k].im = im;
                }
        }
        st = splx_minnorm(&r, x, A, p, k, ar);
        if (st) FAIL(st);
        if (gs) {
            x_to_herm(X, x, k);
            for (i = 0; i < p; ++i) {
                const cx *Ai = A + i * k * k;
                double t = 0.0;
                for (bb = 0; bb < k; ++bb)
                    for (a = 0; a < k; ++a)   /* Re X_ab A_ba */
                        t += X[a + bb * k].re * Ai[bb + a * k].re
                             - X[a + bb * k].im * Ai[bb + a * k].im;
                gs[i] = f * t;
            }
        }
        *res = r;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    /* k = 2: g0 + G w; right vectors v_l(j) = conj(VT(l, j)) */
    for (i = 0; i < p; ++i) {
        double pu = 0.0, ru = 0.0, qre = 0.0, qim = 0.0;
        for (j = off[i + 1]; j < off[i + 2]; ++j) {
            cx u1 = U[j], u2 = U[j + n];
            cx v1, v2;
            v1.re = VT[j * n].re;     v1.im = -VT[j * n].im;
            v2.re = VT[1 + j * n].re; v2.im = -VT[1 + j * n].im;
            pu += u1.re * u1.re + u1.im * u1.im - v1.re * v1.re - v1.im * v1.im;
            ru += u2.re * u2.re + u2.im * u2.im - v2.re * v2.re - v2.im * v2.im;
            /* conj(u1)*u2 - conj(v1)*v2 */
            qre += u1.re * u2.re + u1.im * u2.im - (v1.re * v2.re + v1.im * v2.im);
            qim += u1.re * u2.im - u1.im * u2.re - (v1.re * v2.im - v1.im * v2.re);
        }
        g0[i] = f * 0.5 * (pu + ru);
        G[i] = f * qre;
        G[i + p] = -f * qim;
        G[i + 2 * p] = f * 0.5 * (pu - ru);
    }
    /* min |g0 + G w|, |w| <= 1: H = G'G = Q diag(ev) Q', b = -G'g0 */
    for (j = 0; j < 3; ++j) {
        double s = 0.0;
        for (i = 0; i < p; ++i) s -= G[i + j * p] * g0[i];
        b[j] = s;
        for (it = 0; it < 3; ++it) {
            double h = 0.0;
            for (i = 0; i < p; ++i) h += G[i + j * p] * G[i + it * p];
            H[j + it * 3] = h;
        }
    }
    CTRL_F77(dsyev)("V", "U", &three, H, &three, ev, wk, &lw3, &info CTRL_SL2);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    emax = ev[2] > 0.0 ? ev[2] : 0.0;
    bn = 0.0;
    for (j = 0; j < 3; ++j) {
        c[j] = H[0 + j * 3] * b[0] + H[1 + j * 3] * b[1] + H[2 + j * 3] * b[2];
        bn += b[j] * b[j];
    }
    bn = sqrt(bn);
    {
        /* w(lambda) = sum_j c_j / (ev_j + lambda) q_j; lambda = 0 with the
         * pseudo-inverse, else the root of |w(lambda)| = 1 (decreasing) */
        double lo = 0.0, hi = bn > 0.0 ? bn : 1.0, lam = 0.0, nw;
#define KINK_W(L, NW)                                                            \
        do {                                                                     \
            ctrl_int q_;                                                         \
            w[0] = w[1] = w[2] = 0.0;                                            \
            for (q_ = 0; q_ < 3; ++q_) {                                         \
                double e_ = ev[q_] + (L);                                        \
                if (e_ > 1e-13 * emax && e_ > 0.0) {                             \
                    double a_ = c[q_] / e_;                                      \
                    w[0] += a_ * H[0 + q_ * 3];                                  \
                    w[1] += a_ * H[1 + q_ * 3];                                  \
                    w[2] += a_ * H[2 + q_ * 3];                                  \
                }                                                                \
            }                                                                    \
            NW = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);                  \
        } while (0)
        KINK_W(0.0, nw);
        if (nw > 1.0) {
            for (it = 0; it < 200 && hi - lo > 1e-15 * hi; ++it) {
                lam = 0.5 * (lo + hi);
                KINK_W(lam, nw);
                if (nw > 1.0) lo = lam;
                else hi = lam;
            }
            KINK_W(hi, nw);
            if (nw > 1.0) { w[0] /= nw; w[1] /= nw; w[2] /= nw; }
        }
#undef KINK_W
    }
    {
        double r2 = 0.0;
        for (i = 0; i < p; ++i) {
            double gi = g0[i] + G[i] * w[0] + G[i + p] * w[1] + G[i + 2 * p] * w[2];
            if (gs) gs[i] = gi;
            r2 += gi * gi;
        }
        *res = sqrt(r2) / f;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* BFGS iterations of polish_complex; cluster of its stall step */
#ifndef POL_MAXIT
#define POL_MAXIT 200
#endif
#ifndef POL_CLU
#define POL_CLU 1e-6
#endif
/* |log scaling| bound (scaling ratios stay below e^600) */
#define POL_YMAX 300.0

/*
 * Polish the complex D-scaling bound: minimize f(y) = sigma(e^Y Z e^-Y),
 * y = block log-scalings (block 0 fixed), by BFGS with the exact gradient
 * df/dy_i = f*(|u_i|^2 - |v_i|^2), Armijo backtracking. f only decreases,
 * so the result is always a valid bound; d (m) in/out. grel (optional):
 * |gradient| / f at the final point. The gradient from any top singular
 * pair is a subgradient of the convex f, so grel ~ 0 certifies the
 * minimum (f - min f <= |g| |y - y*|).
 */
static int polish_complex(double *ub, double *d, ctrl_int n, const cx *Z, ctrl_int m,
                          const ctrl_int *off, double *grel, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int p = m - 1, i, j, k, it, ls;
    double *y, *yt, *gr, *grt, *Hi, *dir, *dt, *dk, *sv2, *gk, f, ft, slope, step, s2, kres;
    cx *u, *v, *ut, *vt;
    int st;
    if (grel) *grel = 0.0;
    if (m < 2 || *ub == 0.0) return CTRL_OK;
    gk = ctrl_arena_doubles(ar, p);
    y = ctrl_arena_doubles(ar, p);
    yt = ctrl_arena_doubles(ar, p);
    gr = ctrl_arena_doubles(ar, p);
    grt = ctrl_arena_doubles(ar, p);
    dir = ctrl_arena_doubles(ar, p);
    Hi = ctrl_arena_doubles(ar, p * p);
    dt = ctrl_arena_doubles(ar, m);
    dk = ctrl_arena_doubles(ar, m);
    sv2 = ctrl_arena_doubles(ar, 2);
    u = ctrl_arena_cplx(ar, n);
    v = ctrl_arena_cplx(ar, n);
    ut = ctrl_arena_cplx(ar, n);
    vt = ctrl_arena_cplx(ar, n);
    if (!y || !yt || !gr || !grt || !dir || !Hi || !dt || !dk || !sv2 || !u || !v || !ut ||
        !vt || !gk)
        FAIL(CTRL_E_NOMEM);
    for (i = 0; i < p; ++i) y[i] = log(d[i + 1] / d[0]);
#define POL_EVAL(yy, ff, uu, vv, gg)                                              \
    do {                                                                          \
        dt[0] = 1.0;                                                              \
        for (i = 0; i < p; ++i) dt[i + 1] = exp(yy[i]);                           \
        st = scaled_smax(sv2, uu, vv, n, Z, m, off, dt, ar);                      \
        if (st) FAIL(st);                                                         \
        ff = sv2[0];                                                              \
        for (k = 1; k < m; ++k) {                                                 \
            double su = 0.0, sw = 0.0;                                            \
            for (j = off[k]; j < off[k + 1]; ++j) {                               \
                su += uu[j].re * uu[j].re + uu[j].im * uu[j].im;                  \
                sw += vv[j].re * vv[j].re + vv[j].im * vv[j].im;                  \
            }                                                                     \
            gg[k - 1] = ff * (su - sw);                                           \
        }                                                                         \
    } while (0)
    POL_EVAL(y, f, u, v, gr);
    s2 = sv2[1];
    kres = HUGE_VAL;
    if (f > *ub) f = *ub;   /* the AB13MD point itself is the start */
    for (i = 0; i < p * p; ++i) Hi[i] = 0.0;
    for (i = 0; i < p; ++i) Hi[i + i * p] = 1.0 / (f > 0.0 ? f : 1.0);
    for (it = 0; it < POL_MAXIT; ++it) {
        double gn = 0.0;
        for (i = 0; i < p; ++i) gn += gr[i] * gr[i];
        /* the gradient's rounding floor is ~sqrt(eps) f; at 1e-7 f a
         * smooth minimum is reached to ~1e-14 f */
        if (sqrt(gn) <= 1e-7 * f) break;
        /* sigma_1 = sigma_2 (to 1e-8): a kink, certified by kink_cert */
        if (s2 >= f * (1.0 - 1e-8)) {
            dk[0] = 1.0;
            for (i = 0; i < p; ++i) dk[i + 1] = exp(y[i]);
            st = kink_cert(&kres, gk, n, Z, m, off, dk, 1e-8, ar);
            if (st) FAIL(st);
            if (kres <= 1e-6) break;   /* the caller certifies at 1e-6 */
        }
        for (i = 0; i < p; ++i) {
            double s = 0.0;
            for (j = 0; j < p; ++j) s -= Hi[i + j * p] * gr[j];
            dir[i] = s;
        }
        slope = 0.0;
        for (i = 0; i < p; ++i) slope += dir[i] * gr[i];
        if (!(slope < 0.0)) {
            for (i = 0; i < p; ++i) dir[i] = -gr[i] / f;
            slope = 0.0;
            for (i = 0; i < p; ++i) slope += dir[i] * gr[i];
            for (i = 0; i < p * p; ++i) Hi[i] = 0.0;
            for (i = 0; i < p; ++i) Hi[i + i * p] = 1.0 / f;
        }
        step = 1.0;
        {
            /* at most a factor e^8 per scaling and step */
            double dm = 0.0;
            for (i = 0; i < p; ++i) if (fabs(dir[i]) > dm) dm = fabs(dir[i]);
            if (dm > 8.0) step = 8.0 / dm;
        }
        /* (POL_EVAL uses k: the line search counts with ls) */
        for (ls = 0; ls < 40; ++ls) {
            int out = 0;
            for (i = 0; i < p; ++i) {
                yt[i] = y[i] + step * dir[i];
                if (fabs(yt[i]) > POL_YMAX) out = 1;
            }
            if (!out) {
                POL_EVAL(yt, ft, ut, vt, grt);
                if (ft <= f + 1e-4 * step * slope) break;
            }
            step *= 0.5;
        }
        if (ls == 40 || !(ft < f)) {
            /* stalled, usually at a kink the top-pair gradient does not
             * see: one steepest-descent step of the cluster sigma_i >=
             * f (1 - POL_CLU), along -gs (minimum-norm element; its
             * directional derivative is <= -|gs|^2 for every singular
             * value of the cluster), then BFGS from scratch */
            double gn2 = 0.0;
            dk[0] = 1.0;
            for (i = 0; i < p; ++i) dk[i + 1] = exp(y[i]);
            st = kink_cert(&ft, gk, n, Z, m, off, dk, POL_CLU, ar);
            if (st) FAIL(st);
            for (i = 0; i < p; ++i) gn2 += gk[i] * gk[i];
            if (!(gn2 > 0.0) || !(ft < HUGE_VAL)) break;
            for (i = 0; i < p; ++i) dir[i] = -gk[i] / f;
            slope = -gn2 / f;
            step = 1.0;
            {
                double dm = 0.0;
                for (i = 0; i < p; ++i) if (fabs(dir[i]) > dm) dm = fabs(dir[i]);
                if (dm > 8.0) step = 8.0 / dm;
            }
            for (ls = 0; ls < 40; ++ls) {
                int out = 0;
                for (i = 0; i < p; ++i) {
                    yt[i] = y[i] + step * dir[i];
                    if (fabs(yt[i]) > POL_YMAX) out = 1;
                }
                if (!out) {
                    POL_EVAL(yt, ft, ut, vt, grt);
                    if (ft <= f + 1e-4 * step * slope) break;
                }
                step *= 0.5;
            }
            if (ls == 40 || !(ft < f)) break;
            for (i = 0; i < p; ++i) { y[i] = yt[i]; gr[i] = grt[i]; }
            f = ft;
            s2 = sv2[1];
            for (i = 0; i < p * p; ++i) Hi[i] = 0.0;
            for (i = 0; i < p; ++i) Hi[i + i * p] = 1.0 / f;
            continue;
        }
        {
            /* BFGS update of the inverse Hessian */
            double sy = 0.0, yHy = 0.0, *s_ = dir, *Hy = yt;
            for (i = 0; i < p; ++i) { s_[i] *= step; grt[i] -= gr[i]; }
            /* now s_ = step*dir, grt = y_k (gradient change) ... keep new gradient */
            for (i = 0; i < p; ++i) sy += s_[i] * grt[i];
            for (i = 0; i < p; ++i) {
                double s = 0.0;
                for (j = 0; j < p; ++j) s += Hi[i + j * p] * grt[j];
                Hy[i] = s;
            }
            for (i = 0; i < p; ++i) yHy += grt[i] * Hy[i];
            for (i = 0; i < p; ++i) y[i] += s_[i];
            f = ft;
            s2 = sv2[1];   /* the accepted trial was the last evaluation */
            for (i = 0; i < p; ++i) gr[i] += grt[i];   /* new gradient */
            if (sy > 1e-300) {
                double a = (1.0 + yHy / sy) / sy;
                for (j = 0; j < p; ++j)
                    for (i = 0; i < p; ++i)
                        Hi[i + j * p] += a * s_[i] * s_[j]
                                         - (Hy[i] * s_[j] + s_[i] * Hy[j]) / sy;
            }
        }
    }
#undef POL_EVAL
    if (grel) {
        double gn = 0.0;
        for (i = 0; i < p; ++i) gn += gr[i] * gr[i];
        *grel = f > 0.0 ? sqrt(gn) / f : 0.0;
        if (kres < *grel) *grel = kres;
    }
    if (f < *ub) {
        *ub = f;
        d[0] = 1.0;
        for (i = 0; i < p; ++i) d[i + 1] = exp(y[i]);
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * lower bounds
 * ==================================================================== */
typedef struct {
    ctrl_int nb;
    const ctrl_int *ro, *rn;   /* b-side (rows of M)    */
    const ctrl_int *co, *cn;   /* a-side (columns of M) */
} bpart;

/* certified lower bound from a: b = M*a, min_i |b_i|/|a_i| */
static double lb_of(const cx *M, ctrl_int nr, ctrl_int nc, const bpart *p, const cx *a,
                    cx *bv)
{
    ctrl_int i;
    double lb = HUGE_VAL;
    zmv(nr, nc, M, nr, a, bv);
    for (i = 0; i < p->nb; ++i) {
        double na = cnorm2(p->cn[i], a + p->co[i], 1), nbv = cnorm2(p->rn[i], bv + p->ro[i], 1);
        if (na == 0.0) continue;
        if (nbv == 0.0) return 0.0;
        if (nbv / na < lb) lb = nbv / na;
    }
    return lb == HUGE_VAL ? 0.0 : lb;
}

/* Delta (nc-by-nr, ld nc) from a: Delta_i = a_i b_i' / |b_i|^2 scaled to
 * sigma = 1/lb where |b_i|/|a_i| = lb (other blocks keep sigma <= 1/lb) */
static void delta_of(cx *Dl, const cx *M, ctrl_int nr, ctrl_int nc, const bpart *p,
                     const cx *a, cx *bv)
{
    ctrl_int i, q, r;
    zmv(nr, nc, M, nr, a, bv);
    for (i = 0; i < nc * nr; ++i) { Dl[i].re = 0.0; Dl[i].im = 0.0; }
    for (i = 0; i < p->nb; ++i) {
        double nbv = cnorm2(p->rn[i], bv + p->ro[i], 1);
        if (nbv == 0.0) continue;
        nbv = 1.0 / (nbv * nbv);
        for (q = 0; q < p->rn[i]; ++q) {
            const cx bq = bv[p->ro[i] + q];
            for (r = 0; r < p->cn[i]; ++r) {
                const cx ar_ = a[p->co[i] + r];
                cx *t = Dl + (p->co[i] + r) + (p->ro[i] + q) * nc;
                /* a_r * conj(b_q) */
                t->re = nbv * (ar_.re * bq.re + ar_.im * bq.im);
                t->im = nbv * (ar_.im * bq.re - ar_.re * bq.im);
            }
        }
    }
}

/* Packard-Doyle power iteration for complex full blocks; a (nc) in: start,
 * out: best vector found; returns its certified bound in *lb */
#ifndef MU_PL_SHORT
#define MU_PL_SHORT 40
#endif
static int power_lb(double *lb, cx *a, const cx *M, ctrl_int nr, ctrl_int nc, const bpart *p,
                    int maxit, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    cx *bv, *z, *w, *wn, *at, *best;
    ctrl_int i, q, itr;
    double lbb, lbt, prev = -1.0, s;
    int calm = 0;
    bv = ctrl_arena_cplx(ar, nr);
    z = ctrl_arena_cplx(ar, nr);
    w = ctrl_arena_cplx(ar, nc);
    wn = ctrl_arena_cplx(ar, nc);
    at = ctrl_arena_cplx(ar, nc);
    best = ctrl_arena_cplx(ar, nc);
    if (!bv || !z || !w || !wn || !at || !best) FAIL(CTRL_E_NOMEM);
    s = cnorm2(nc, a, 1);
    if (s == 0.0) {
        for (i = 0; i < nc; ++i) { a[i].re = 1.0; a[i].im = 0.0; }
        s = sqrt((double)nc);
    }
    for (i = 0; i < nc; ++i) { a[i].re /= s; a[i].im /= s; at[i] = a[i]; w[i] = a[i]; best[i] = a[i]; }
    lbb = lb_of(M, nr, nc, p, at, bv);
    for (itr = 0; itr < maxit; ++itr) {
        zmv(nr, nc, M, nr, at, bv);
        for (i = 0; i < p->nb; ++i) {
            double nbv = cnorm2(p->rn[i], bv + p->ro[i], 1);
            double nw = cnorm2(p->cn[i], w + p->co[i], 1);
            double f = nbv > 0.0 ? nw / nbv : 0.0;
            for (q = 0; q < p->rn[i]; ++q) {
                z[p->ro[i] + q].re = f * bv[p->ro[i] + q].re;
                z[p->ro[i] + q].im = f * bv[p->ro[i] + q].im;
            }
        }
        zmhv(nr, nc, M, nr, z, wn);
        for (i = 0; i < p->nb; ++i) {
            double nbv = cnorm2(p->rn[i], bv + p->ro[i], 1);
            double nw = cnorm2(p->cn[i], wn + p->co[i], 1);
            double f = nw > 0.0 ? nbv / nw : 0.0;
            for (q = 0; q < p->cn[i]; ++q) {
                at[p->co[i] + q].re = f * wn[p->co[i] + q].re;
                at[p->co[i] + q].im = f * wn[p->co[i] + q].im;
            }
        }
        s = cnorm2(nc, at, 1);
        if (s == 0.0) break;
        for (i = 0; i < nc; ++i) { at[i].re /= s; at[i].im /= s; }
        s = cnorm2(nc, wn, 1);
        if (s == 0.0) break;
        for (i = 0; i < nc; ++i) { w[i].re = wn[i].re / s; w[i].im = wn[i].im / s; }
        lbt = lb_of(M, nr, nc, p, at, bv);
        if (lbt > lbb) {
            lbb = lbt;
            for (i = 0; i < nc; ++i) best[i] = at[i];
        }
        if (prev >= 0.0 && fabs(lbt - prev) <= 1e-15 * (lbt > 0.0 ? lbt : 1.0)) {
            if (++calm >= 3) break;
        } else {
            calm = 0;
        }
        prev = lbt;
    }
    for (i = 0; i < nc; ++i) a[i] = best[i];
    *lb = lbb;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* complex sub-structure of M: the non-real blocks (rows/cols compacted) */
typedef struct {
    ctrl_int nb, nr, nc;
    ctrl_int *blk;           /* block index in the full structure */
    ctrl_int *ro, *rn, *co, *cn;
    ctrl_int *rmap, *cmap;   /* row/col of M for each compact row/col */
} csub;

static int csub_init(csub *s, const ctrl_mublk *b, ctrl_arena *ar)
{
    ctrl_int i, k = 0, rr = 0, cc = 0, q;
    s->nb = b->nblk - b->nreal;
    s->blk = ctrl_arena_ints(ar, s->nb + 1);
    s->ro = ctrl_arena_ints(ar, s->nb + 1);
    s->rn = ctrl_arena_ints(ar, s->nb + 1);
    s->co = ctrl_arena_ints(ar, s->nb + 1);
    s->cn = ctrl_arena_ints(ar, s->nb + 1);
    s->rmap = ctrl_arena_ints(ar, b->nr + 1);
    s->cmap = ctrl_arena_ints(ar, b->nc + 1);
    if (!s->blk || !s->ro || !s->rn || !s->co || !s->cn || !s->rmap || !s->cmap)
        return CTRL_E_NOMEM;
    for (i = 0; i < b->nblk; ++i) {
        if (b->kind[i] == CTRL_MU_REAL) continue;
        s->blk[k] = i;
        s->ro[k] = rr;
        s->rn[k] = b->c[i];
        s->co[k] = cc;
        s->cn[k] = b->r[i];
        for (q = 0; q < b->c[i]; ++q) s->rmap[rr++] = b->ro[i] + q;
        for (q = 0; q < b->r[i]; ++q) s->cmap[cc++] = b->co[i] + q;
        ++k;
    }
    s->nr = rr;
    s->nc = cc;
    return CTRL_OK;
}

/* ----------------------------------------------------------------------
 * Real-only lower bound. det(I - M*diag(delta)) is multi-affine in delta:
 * with all but two or three coordinates fixed it reduces (Schur
 * complement) to det(I - Mf*diag(delta_f)) of a 2x2 / 3x3 Mf, whose
 * coefficients are its principal minors. For a pair the real solutions
 * are the roots of a quadratic; for a triple, the third coordinate s
 * parameterizes the solution curve. Coordinate descent on max|delta_i|.
 * ------------------------------------------------------------------- */
static cx cmul(cx a, cx b) { cx r; r.re = a.re * b.re - a.im * b.im; r.im = a.re * b.im + a.im * b.re; return r; }
static cx csubc(cx a, cx b) { cx r; r.re = a.re - b.re; r.im = a.im - b.im; return r; }

/* real (x, y) with c0 + c1 x + c2 y + c3 x y = 0 and the smallest
 * max(|x|, |y|, floor); HUGE_VAL if none */
static double pair_min(cx c0, cx c1, cx c2, cx c3, double floor_, double *xo, double *yo)
{
    /* y = -(c0 + c1 x)/(c2 + c3 x) real: Im((c0 + c1 x) conj(c2 + c3 x)) = 0 */
    double a0 = c0.im * c2.re - c0.re * c2.im;
    double a1 = (c1.im * c2.re - c1.re * c2.im) + (c0.im * c3.re - c0.re * c3.im);
    double a2 = c1.im * c3.re - c1.re * c3.im;
    double r[2], best = HUGE_VAL, sc;
    int nroot = 0, k;
    sc = fabs(a0) + fabs(a1) + fabs(a2);
    if (!(sc > 0.0)) return HUGE_VAL;    /* identically real: not handled here */
    if (fabs(a2) <= 1e-14 * sc) {
        if (fabs(a1) > 1e-14 * sc) r[nroot++] = -a0 / a1;
    } else {
        double disc = a1 * a1 - 4.0 * a2 * a0;
        if (disc >= 0.0) {
            double qd = -0.5 * (a1 + (a1 >= 0.0 ? 1.0 : -1.0) * sqrt(disc));
            r[nroot++] = qd / a2;
            if (qd != 0.0) r[nroot++] = a0 / qd;
        }
    }
    for (k = 0; k < nroot; ++k) {
        double x = r[k], nr_, dr, di, y, v;
        cx num, den;
        num.re = c0.re + c1.re * x; num.im = c0.im + c1.im * x;
        den.re = c2.re + c3.re * x; den.im = c2.im + c3.im * x;
        dr = den.re * den.re + den.im * den.im;
        if (!(dr > 0.0)) continue;
        nr_ = num.re * den.re + num.im * den.im;
        di = num.im * den.re - num.re * den.im;
        if (fabs(di) > 1e-8 * sqrt((num.re * num.re + num.im * num.im) * dr)) continue;
        y = -nr_ / dr;
        v = fabs(x) > fabs(y) ? fabs(x) : fabs(y);
        if (floor_ > v) v = floor_;
        if (v < best) { best = v; *xo = x; *yo = y; }
    }
    return best;
}

/* principal-minor coefficients of det(I - Mf diag(d)) for a 3x3 Mf (k=3)
 * or 2x2 (k=2); index order of roles p, q, r */
static double triple_min(const cx *Mf, ctrl_int k, ctrl_int p, ctrl_int q, ctrl_int r,
                         double C, double R, double *dp, double *dq, double *dr)
{
    cx one, cp, cq, cr, cpq, cpr, cqr, cpqr, c0, c1, c2, c3;
    double best = HUGE_VAL, x, y, v, sbest = 0.0, lo, hi;
    ctrl_int i, z, K = 48, zoom;
    one.re = 1.0; one.im = 0.0;
#define MF(i_, j_) Mf[(i_) + (j_) * k]
    cp.re = -MF(p, p).re; cp.im = -MF(p, p).im;
    cq.re = -MF(q, q).re; cq.im = -MF(q, q).im;
    cpq = csubc(cmul(MF(p, p), MF(q, q)), cmul(MF(p, q), MF(q, p)));
    if (k == 2) {
        v = pair_min(one, cp, cq, cpq, C, &x, &y);
        if (v < HUGE_VAL) { *dp = x; *dq = y; }
        return v;
    }
    cr.re = -MF(r, r).re; cr.im = -MF(r, r).im;
    cpr = csubc(cmul(MF(p, p), MF(r, r)), cmul(MF(p, r), MF(r, p)));
    cqr = csubc(cmul(MF(q, q), MF(r, r)), cmul(MF(q, r), MF(r, q)));
    {
        /* det of the 3x3 (expansion along the first row) */
        cx t1 = csubc(cmul(MF(1, 1), MF(2, 2)), cmul(MF(1, 2), MF(2, 1)));
        cx t2 = csubc(cmul(MF(1, 0), MF(2, 2)), cmul(MF(1, 2), MF(2, 0)));
        cx t3 = csubc(cmul(MF(1, 0), MF(2, 1)), cmul(MF(1, 1), MF(2, 0)));
        cx d3 = csubc(cmul(MF(0, 0), t1), cmul(MF(0, 1), t2));
        cx e3 = cmul(MF(0, 2), t3);
        cpqr.re = -(d3.re + e3.re);
        cpqr.im = -(d3.im + e3.im);
    }
#undef MF
    lo = -R;
    hi = R;
    for (zoom = 0; zoom < 5; ++zoom) {
        double s0 = sbest;
        int found = 0;
        for (z = -K; z <= K; ++z) {
            double sv;
            if (zoom == 0) sv = R * sinh(6.0 * (double)z / (double)K) / sinh(6.0);
            else sv = lo + (hi - lo) * (double)(z + K) / (double)(2 * K);
            if (fabs(sv) >= best) continue;
            c0.re = 1.0 + cr.re * sv; c0.im = cr.im * sv;
            c1.re = cp.re + cpr.re * sv; c1.im = cp.im + cpr.im * sv;
            c2.re = cq.re + cqr.re * sv; c2.im = cq.im + cqr.im * sv;
            c3.re = cpq.re + cpqr.re * sv; c3.im = cpq.im + cpqr.im * sv;
            v = pair_min(c0, c1, c2, c3, fabs(sv) > C ? fabs(sv) : C, &x, &y);
            if (v < best) { best = v; sbest = sv; *dp = x; *dq = y; *dr = sv; found = 1; }
        }
        if (best == HUGE_VAL) break;
        {
            /* zoom on a neighbourhood of the best s */
            double w = zoom == 0 ? R * 0.05 + fabs(sbest) * 0.2 : (hi - lo) / (double)K;
            lo = sbest - w;
            hi = sbest + w;
        }
        (void)s0;
        (void)found;
    }
    (void)i;
    return best;
}

/* Mf = M_ff + M_fo D_o (I - M_oo D_o)^-1 M_of for the free set f (k), the
 * others at delta; returns CTRL_E_SINGULAR when I - M_oo D_o is singular */
static int eff_matrix(cx *Mf, const cx *M, ctrl_int n, const ctrl_int *f, ctrl_int k,
                      const double *delta, ctrl_int *o, cx *L, cx *R, ctrl_arena *ar)
{
    ctrl_int i, j, l, no = 0;
    int st, nz = 0;
    for (i = 0; i < n; ++i) {
        int in = 0;
        for (j = 0; j < k; ++j) if (f[j] == i) in = 1;
        if (!in) { o[no++] = i; if (delta[i] != 0.0) nz = 1; }
    }
    for (j = 0; j < k; ++j)
        for (i = 0; i < k; ++i) Mf[i + j * k] = M[f[i] + f[j] * n];
    if (!nz || no == 0) return CTRL_OK;
    for (j = 0; j < no; ++j)
        for (i = 0; i < no; ++i) {
            const cx mm = M[o[i] + o[j] * n];
            L[i + j * no].re = (i == j ? 1.0 : 0.0) - mm.re * delta[o[j]];
            L[i + j * no].im = -mm.im * delta[o[j]];
        }
    for (j = 0; j < k; ++j)
        for (i = 0; i < no; ++i) R[i + j * no] = M[o[i] + f[j] * n];
    st = ctrl__zsolve(no, k, L, no, R, no, ar);
    if (st) return st;
    for (j = 0; j < k; ++j)
        for (i = 0; i < k; ++i)
            for (l = 0; l < no; ++l) {
                const cx a = M[f[i] + o[l] * n], b = R[l + j * no];
                double dl = delta[o[l]];
                Mf[i + j * k].re += dl * (a.re * b.re - a.im * b.im);
                Mf[i + j * k].im += dl * (a.re * b.im + a.im * b.re);
            }
    return CTRL_OK;
}

/* best (smallest max|delta|) singular real delta; *norm in/out (HUGE_VAL:
 * none yet), delta in/out. R0: search range when none is known. */
static int lb_real_search(double *norm, double *delta, const cx *M, ctrl_int n, double R0,
                          ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int i, j, l, f[3], *o, sweep, role;
    double *dt, C, v, dp = 0.0, dq = 0.0, dr = 0.0;
    cx *Mf, *L, *R;
    int st, improved;
    o = ctrl_arena_ints(ar, n);
    dt = ctrl_arena_doubles(ar, n);
    Mf = ctrl_arena_cplx(ar, 9);
    L = ctrl_arena_cplx(ar, n * n);
    R = ctrl_arena_cplx(ar, 3 * n);
    if (!o || !dt || !Mf || !L || !R) FAIL(CTRL_E_NOMEM);
    if (n == 1) {
        if (fabs(M[0].im) <= 1e-14 * fabs(M[0].re) && M[0].re != 0.0 && 1.0 / fabs(M[0].re) < *norm) {
            *norm = 1.0 / fabs(M[0].re);
            delta[0] = 1.0 / M[0].re;
        }
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    for (sweep = 0; sweep < 40; ++sweep) {
        int have = *norm < HUGE_VAL;
        improved = 0;
        /* pairs */
        for (i = 0; i < n; ++i)
            for (j = i + 1; j < n; ++j) {
                for (l = 0; l < n; ++l) dt[l] = sweep > 0 ? delta[l] : 0.0;
                C = 0.0;
                for (l = 0; l < n; ++l) if (l != i && l != j && fabs(dt[l]) > C) C = fabs(dt[l]);
                if (C >= *norm) continue;
                f[0] = i; f[1] = j;
                st = eff_matrix(Mf, M, n, f, 2, dt, o, L, R, ar);
                if (st == CTRL_E_SINGULAR) continue;
                if (st) FAIL(st);
                v = triple_min(Mf, 2, 0, 1, 2, C, 0.0, &dp, &dq, &dr);
                if (v < *norm * (1.0 - 1e-12)) {
                    *norm = v;
                    for (l = 0; l < n; ++l) delta[l] = dt[l];
                    delta[i] = dp; delta[j] = dq;
                    improved = 1;
                }
            }
        /* triples */
        if (n >= 3) {
            ctrl_int t;
            for (i = 0; i < n; ++i)
                for (j = i + 1; j < n; ++j)
                    for (t = j + 1; t < n; ++t) {
                        for (l = 0; l < n; ++l) dt[l] = sweep > 0 ? delta[l] : 0.0;
                        C = 0.0;
                        for (l = 0; l < n; ++l)
                            if (l != i && l != j && l != t && fabs(dt[l]) > C) C = fabs(dt[l]);
                        if (C >= *norm) continue;
                        f[0] = i; f[1] = j; f[2] = t;
                        st = eff_matrix(Mf, M, n, f, 3, dt, o, L, R, ar);
                        if (st == CTRL_E_SINGULAR) continue;
                        if (st) FAIL(st);
                        for (role = 0; role < 3; ++role) {
                            ctrl_int pp = role == 0 ? 1 : 0, qq = role == 2 ? 1 : 2;
                            double Rr = *norm < HUGE_VAL ? *norm : R0;
                            v = triple_min(Mf, 3, pp, qq, role, C, Rr, &dp, &dq, &dr);
                            if (v < *norm * (1.0 - 1e-12)) {
                                *norm = v;
                                for (l = 0; l < n; ++l) delta[l] = dt[l];
                                delta[f[pp]] = dp; delta[f[qq]] = dq; delta[f[role]] = dr;
                                improved = 1;
                            }
                        }
                    }
        }
        if (!improved && (sweep > 0 || !have)) break;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/*
 * Refine a singular Delta: with each block's direction fixed (Delta_i =
 * t_i u_i w_i', rank one; real blocks u = w = 1), det(I - M Delta) =
 * det(I - Mt diag(t)) with Mt = W' M U (nblk-by-nblk), multi-affine in the
 * real magnitudes t; lb_real_search lowers max|t_i| on that set.
 * best (= 1/max|t|) and Dl in/out; only improvements are taken.
 */
static int refine_shapes(double *best, cx *Dl, const cx *M, const ctrl_mublk *b,
                         ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int nb = b->nblk, nr = b->nr, nc = b->nc, i, j, p, q;
    cx *U, *W, *Mt, *blkm, *uu, *vv;
    double *t, *sv, nrm, nrm0 = 0.0;
    int st;
    if (!(*best > 0.0) || nb < 2) return CTRL_OK;
    U = ctrl_arena_cplx(ar, nc);       /* u_i stacked (rows co)  */
    W = ctrl_arena_cplx(ar, nr);       /* w_i stacked (rows ro)  */
    Mt = ctrl_arena_cplx(ar, nb * nb);
    t = ctrl_arena_doubles(ar, nb);
    blkm = ctrl_arena_cplx(ar, nr * nc);
    uu = ctrl_arena_cplx(ar, nc);
    vv = ctrl_arena_cplx(ar, nr);
    sv = ctrl_arena_doubles(ar, nr + nc);
    if (!U || !W || !Mt || !t || !blkm || !uu || !vv || !sv) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < nb; ++i) {
        ctrl_int r = b->r[i], c = b->c[i];
        if (b->kind[i] == CTRL_MU_REAL) {
            t[i] = Dl[b->co[i] + b->ro[i] * nc].re;
            U[b->co[i]].re = 1.0; U[b->co[i]].im = 0.0;
            W[b->ro[i]].re = 1.0; W[b->ro[i]].im = 0.0;
        } else {
            /* Delta_i (r-by-c) = sigma u w' */
            for (q = 0; q < c; ++q)
                for (p = 0; p < r; ++p) blkm[p + q * r] = Dl[b->co[i] + p + (b->ro[i] + q) * nc];
            st = zsvd(sv, uu, vv, r, c, blkm, r, ar);
            if (st) FAIL(st);
            if (sv[0] > 0.0) {
                t[i] = sv[0];
                for (p = 0; p < r; ++p) U[b->co[i] + p] = uu[p];
                for (q = 0; q < c; ++q) W[b->ro[i] + q] = vv[q];
            } else {
                t[i] = 0.0;
                for (p = 0; p < r; ++p) { U[b->co[i] + p].re = p == 0; U[b->co[i] + p].im = 0.0; }
                for (q = 0; q < c; ++q) { W[b->ro[i] + q].re = q == 0; W[b->ro[i] + q].im = 0.0; }
            }
        }
        if (fabs(t[i]) > nrm0) nrm0 = fabs(t[i]);
    }
    /* Mt(i,j) = w_i' M(rows_i, cols_j) u_j */
    for (j = 0; j < nb; ++j)
        for (i = 0; i < nb; ++i) {
            double sr = 0.0, si = 0.0;
            for (p = 0; p < b->c[i]; ++p) {
                double tr = 0.0, ti = 0.0;
                const cx w = W[b->ro[i] + p];
                for (q = 0; q < b->r[j]; ++q) {
                    const cx m_ = M[b->ro[i] + p + (b->co[j] + q) * nr], u = U[b->co[j] + q];
                    tr += m_.re * u.re - m_.im * u.im;
                    ti += m_.re * u.im + m_.im * u.re;
                }
                sr += w.re * tr + w.im * ti;
                si += w.re * ti - w.im * tr;
            }
            Mt[i + j * nb].re = sr;
            Mt[i + j * nb].im = si;
        }
    nrm = nrm0;
    st = lb_real_search(&nrm, t, Mt, nb, nrm0, ar);
    if (st) FAIL(st);
    if (nrm < nrm0 * (1.0 - 1e-12) && nrm > 0.0) {
        /* verify the singularity on the full matrix before accepting */
        cx *T = ctrl_arena_cplx(ar, nr * nr), *Dn = ctrl_arena_cplx(ar, nc * nr);
        double smin;
        if (!T || !Dn) FAIL(CTRL_E_NOMEM);
        for (i = 0; i < nc * nr; ++i) { Dn[i].re = 0.0; Dn[i].im = 0.0; }
        for (i = 0; i < nb; ++i)
            for (q = 0; q < b->c[i]; ++q)
                for (p = 0; p < b->r[i]; ++p) {
                    const cx u = U[b->co[i] + p], w = W[b->ro[i] + q];
                    Dn[b->co[i] + p + (b->ro[i] + q) * nc].re = t[i] * (u.re * w.re + u.im * w.im);
                    Dn[b->co[i] + p + (b->ro[i] + q) * nc].im = t[i] * (u.im * w.re - u.re * w.im);
                }
        for (j = 0; j < nr; ++j)
            for (i = 0; i < nr; ++i) {
                double sr = i == j ? 1.0 : 0.0, si = 0.0;
                for (p = 0; p < nc; ++p) {
                    const cx a = M[i + p * nr], d = Dn[p + j * nc];
                    sr -= a.re * d.re - a.im * d.im;
                    si -= a.re * d.im + a.im * d.re;
                }
                T[i + j * nr].re = sr;
                T[i + j * nr].im = si;
            }
        st = zsvd(sv, NULL, NULL, nr, nr, T, nr, ar);
        if (st) FAIL(st);
        smin = sv[nr - 1];
        if (smin <= 1e-9 * (sv[0] > 1.0 ? sv[0] : 1.0)) {
            for (i = 0; i < nc * nr; ++i) Dl[i] = Dn[i];
            *best = 1.0 / nrm;
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/*
 * Mixed lower bound (real scalars present). For a real direction x
 * (|x_i| <= 1) and t = 1/s: F = M_cc + M_cr*t*X*(I - M_rr*t*X)^-1*M_rc;
 * the largest s with lb_c(F) >= s gives Delta = diag(X/s, Delta_c(F)),
 * sigma(Delta) <= 1/s. x runs over the sign patterns, then a coordinate
 * search moves single x_i inside [-1, 1]. With no complex blocks: the
 * real eigenvalues of M*S and the multi-affine search (lb_real_search).
 * Dl (nc-by-nr) receives the certifying Delta.
 */
typedef struct {
    ctrl_int nre;
    csub cs;
    bpart bp;
    cx *Mrr, *Mrc, *Mcr, *Mcc, *Fm, *L, *R, *u, *v, *ag;
    double *sv;
    ctrl_arena *ar;
} mixc;

static int mix_F(mixc *c, const double *x, double t)
{
    ctrl_int i, j, l, nre = c->nre, nr = c->cs.nr, nc = c->cs.nc;
    int st;
    for (j = 0; j < nre; ++j)
        for (i = 0; i < nre; ++i) {
            c->L[i + j * nre].re = (i == j ? 1.0 : 0.0) - c->Mrr[i + j * nre].re * t * x[j];
            c->L[i + j * nre].im = -c->Mrr[i + j * nre].im * t * x[j];
        }
    for (i = 0; i < nre * nc; ++i) c->R[i] = c->Mrc[i];
    st = ctrl__zsolve(nre, nc, c->L, nre, c->R, nre, c->ar);
    if (st) return st;
    for (j = 0; j < nc; ++j)
        for (i = 0; i < nr; ++i) {
            double sr = c->Mcc[i + j * nr].re, si = c->Mcc[i + j * nr].im;
            for (l = 0; l < nre; ++l) {
                const cx mc = c->Mcr[i + l * nr], r = c->R[l + j * nre];
                double f = t * x[l];
                sr += f * (mc.re * r.re - mc.im * r.im);
                si += f * (mc.re * r.im + mc.im * r.re);
            }
            c->Fm[i + j * nr].re = sr;
            c->Fm[i + j * nr].im = si;
        }
    return CTRL_OK;
}

/* lb_c(F(x/s)) (HUGE_VAL when the real part alone is singular); a in/out */
static int mix_lc(mixc *c, double *lc, cx *a, const double *x, double s, int svdstart)
{
    ctrl_int i;
    int st = mix_F(c, x, 1.0 / s);
    if (st == CTRL_E_SINGULAR) { *lc = HUGE_VAL; return CTRL_OK; }
    if (st) return st;
    if (svdstart) {
        st = zsvd(c->sv, c->u, c->v, c->cs.nr, c->cs.nc, c->Fm, c->cs.nr, c->ar);
        if (st) return st;
        if (c->sv[0] > 0.0) for (i = 0; i < c->cs.nc; ++i) a[i] = c->v[i];
    }
    return power_lb(lc, a, c->Fm, c->cs.nr, c->cs.nc, &c->bp, 200, c->ar);
}

/* largest s in [slo, hi] with lb_c(F(x/s)) >= s: K geometric scan points
 * from hi, then bisection; *sf = 0 if none. a: start in (svdstart = 0),
 * certifying vector out (when found). */
static int mix_cross(mixc *c, double *sf, cx *a, const double *x, double hi, double slo,
                     ctrl_int K, int svdstart)
{
    ctrl_int q, i, bi, nc = c->cs.nc;
    double sprev = -1.0, lc;
    int st;
    *sf = 0.0;
    if (!(hi > slo) || !(slo > 0.0)) return CTRL_OK;
    for (q = 0; q <= K; ++q) {
        double s = hi * pow(slo / hi, (double)q / (double)K);
        st = mix_lc(c, &lc, a, x, s, svdstart && q == 0);
        if (st) return st;
        if (lc >= s) {
            double lo_s = s, hi_s = sprev > 0.0 ? sprev : s;
            for (i = 0; i < nc; ++i) c->ag[i] = a[i];
            for (bi = 0; bi < 40 && hi_s > lo_s * (1.0 + 1e-13); ++bi) {
                double sm = sqrt(lo_s * hi_s), lm;
                for (i = 0; i < nc; ++i) a[i] = c->ag[i];
                st = mix_lc(c, &lm, a, x, sm, 0);
                if (st) return st;
                if (lm >= sm) { lo_s = sm; for (i = 0; i < nc; ++i) c->ag[i] = a[i]; }
                else hi_s = sm;
            }
            for (i = 0; i < nc; ++i) a[i] = c->ag[i];
            *sf = lo_s;
            return CTRL_OK;
        }
        sprev = s;
    }
    return CTRL_OK;
}

static int lb_mixed(double *lb, cx *Dl, const cx *M, const ctrl_mublk *b, double hi,
                    ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int nr = b->nr, nc = b->nc, nre = b->nreal, i, j, k, pat, npat, sweep, lev, z;
    ctrl_int *ri, *ci;
    mixc c;
    cx *a, *abest, *bv, *ev, *work, *Dc, *Lr, dummy;
    double *rw, best = 0.0, sbest = 0.0, *S, *xb, *xt, *dbest = NULL, sf;
    ctrl_lint ln, lwork, info, one = 1;
    int st, cand = 0;   /* 0 none, 1 complex part alone, 2 real direction xb */

    *lb = 0.0;
    for (i = 0; i < nc * nr; ++i) { Dl[i].re = 0.0; Dl[i].im = 0.0; }
    memset(&c, 0, sizeof(c));
    c.nre = nre;
    c.ar = ar;
    st = csub_init(&c.cs, b, ar);
    if (st) FAIL(st);
    ri = ctrl_arena_ints(ar, nre + 1);
    ci = ctrl_arena_ints(ar, nre + 1);
    S = ctrl_arena_doubles(ar, nre + 1);
    xb = ctrl_arena_doubles(ar, nre + 1);
    xt = ctrl_arena_doubles(ar, nre + 1);
    if (!ri || !ci || !S || !xb || !xt) FAIL(CTRL_E_NOMEM);
    k = 0;
    for (i = 0; i < b->nblk; ++i)
        if (b->kind[i] == CTRL_MU_REAL) { ri[k] = b->ro[i]; ci[k] = b->co[i]; ++k; }
    c.Mrr = ctrl_arena_cplx(ar, nre * nre + 1);
    c.Mrc = ctrl_arena_cplx(ar, nre * c.cs.nc + 1);
    c.Mcr = ctrl_arena_cplx(ar, c.cs.nr * nre + 1);
    c.Mcc = ctrl_arena_cplx(ar, c.cs.nr * c.cs.nc + 1);
    c.Fm = ctrl_arena_cplx(ar, c.cs.nr * c.cs.nc + 1);
    c.L = ctrl_arena_cplx(ar, nre * nre + 1);
    c.R = ctrl_arena_cplx(ar, nre * (c.cs.nc > 0 ? c.cs.nc : 1) + 1);
    c.u = ctrl_arena_cplx(ar, c.cs.nr + 1);
    c.v = ctrl_arena_cplx(ar, c.cs.nc + 1);
    c.ag = ctrl_arena_cplx(ar, c.cs.nc + 1);
    c.sv = ctrl_arena_doubles(ar, c.cs.nr + c.cs.nc + 1);
    a = ctrl_arena_cplx(ar, c.cs.nc + 1);
    abest = ctrl_arena_cplx(ar, c.cs.nc + 1);
    bv = ctrl_arena_cplx(ar, c.cs.nr + 1);
    ev = ctrl_arena_cplx(ar, nre + 1);
    Lr = ctrl_arena_cplx(ar, nre * nre + 1);
    lwork = 4 * (nre + 1) + 64;
    work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
    rw = ctrl_arena_doubles(ar, 2 * nre + 2);
    Dc = ctrl_arena_cplx(ar, c.cs.nc * c.cs.nr + 1);
    if (!c.Mrr || !c.Mrc || !c.Mcr || !c.Mcc || !c.Fm || !c.L || !c.R || !c.u || !c.v || !c.ag
        || !c.sv || !a || !abest || !bv || !ev || !Lr || !work || !rw || !Dc)
        FAIL(CTRL_E_NOMEM);
    for (j = 0; j < nre; ++j)
        for (i = 0; i < nre; ++i) c.Mrr[i + j * nre] = M[ri[i] + ci[j] * nr];
    for (j = 0; j < c.cs.nc; ++j)
        for (i = 0; i < nre; ++i) c.Mrc[i + j * nre] = M[ri[i] + c.cs.cmap[j] * nr];
    for (j = 0; j < nre; ++j)
        for (i = 0; i < c.cs.nr; ++i) c.Mcr[i + j * c.cs.nr] = M[c.cs.rmap[i] + ci[j] * nr];
    for (j = 0; j < c.cs.nc; ++j)
        for (i = 0; i < c.cs.nr; ++i) c.Mcc[i + j * c.cs.nr] = M[c.cs.rmap[i] + c.cs.cmap[j] * nr];
    c.bp.nb = c.cs.nb;
    c.bp.ro = c.cs.ro;
    c.bp.rn = c.cs.rn;
    c.bp.co = c.cs.co;
    c.bp.cn = c.cs.cn;
    npat = nre <= 10 ? ((ctrl_int)1 << nre) : 1;

    if (c.cs.nb == 0) {
        /* all real: real eigenvalues of M*S, then the multi-affine search */
        double nrm;
        dbest = ctrl_arena_doubles(ar, nre);
        if (!dbest) FAIL(CTRL_E_NOMEM);
        for (pat = 0; pat < npat; ++pat) {
            if (pat >= npat / 2 && npat > 1) break;   /* -S gives -lambda */
            for (i = 0; i < nre; ++i) S[i] = ((pat >> i) & 1) ? -1.0 : 1.0;
            for (j = 0; j < nre; ++j)
                for (i = 0; i < nre; ++i) {
                    Lr[i + j * nre].re = c.Mrr[i + j * nre].re * S[j];
                    Lr[i + j * nre].im = c.Mrr[i + j * nre].im * S[j];
                }
            ln = nre;
            info = 0;
            CTRL_F77(zgeev)("N", "N", &ln, Lr, &ln, ev, &dummy, &one, &dummy, &one, work,
                            &lwork, rw, &info CTRL_SL2);
            if (info != 0) FAIL(CTRL_E_LAPACK);
            for (i = 0; i < nre; ++i) {
                double lr = ev[i].re, li = ev[i].im;
                if (fabs(li) <= 1e-13 * (fabs(lr) > 1.0 ? fabs(lr) : 1.0) && fabs(lr) > best) {
                    best = fabs(lr);
                    for (j = 0; j < nre; ++j) dbest[j] = S[j] / lr;
                }
            }
        }
        nrm = best > 0.0 ? 1.0 / best : HUGE_VAL;
        if (best == 0.0) for (i = 0; i < nre; ++i) dbest[i] = 0.0;
        st = lb_real_search(&nrm, dbest, c.Mrr, nre, hi > 0.0 ? 1e4 / hi : 1.0, ar);
        if (st) FAIL(st);
        if (nrm < HUGE_VAL && 1.0 / nrm > best) best = 1.0 / nrm;
        if (best > 0.0)
            for (i = 0; i < nre; ++i) {
                Dl[ci[i] + ri[i] * nc].re = dbest[i];
                Dl[ci[i] + ri[i] * nc].im = 0.0;
            }
        *lb = best;
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }

    /* candidate: complex part alone (real Delta = 0) */
    {
        double l0;
        for (i = 0; i < c.cs.nc; ++i) { a[i].re = 1.0; a[i].im = 0.0; }
        st = zsvd(c.sv, c.u, c.v, c.cs.nr, c.cs.nc, c.Mcc, c.cs.nr, ar);
        if (st) FAIL(st);
        if (c.sv[0] > 0.0) for (i = 0; i < c.cs.nc; ++i) a[i] = c.v[i];
        st = power_lb(&l0, a, c.Mcc, c.cs.nr, c.cs.nc, &c.bp, 300, ar);
        if (st) FAIL(st);
        if (l0 > best) {
            best = l0;
            cand = 1;
            for (i = 0; i < c.cs.nc; ++i) abest[i] = a[i];
        }
    }
    /* sign patterns */
    for (pat = 0; pat < npat; ++pat) {
        for (i = 0; i < nre; ++i) S[i] = ((pat >> i) & 1) ? -1.0 : 1.0;
        st = mix_cross(&c, &sf, a, S, hi, best > 0.0 ? best : hi * 1e-3, 24, 1);
        if (st) FAIL(st);
        if (sf > best) {
            best = sf;
            sbest = sf;
            cand = 2;
            for (i = 0; i < nre; ++i) xb[i] = S[i];
            for (i = 0; i < c.cs.nc; ++i) abest[i] = a[i];
        }
    }
    /* coordinate search: one x_i at a time inside [-1, 1] */
    if (cand > 0 && nre <= 16) {
        if (cand == 1) for (i = 0; i < nre; ++i) xb[i] = 0.0;
        for (sweep = 0; sweep < 4; ++sweep) {
            int improved = 0;
            for (k = 0; k < nre; ++k) {
                double cen = 0.0, wid = 1.0;
                for (lev = 0; lev < 3; ++lev) {
                    double bestv = xb[k];
                    for (z = -10; z <= 10; ++z) {
                        /* |x_i| <= 1: sigma(X/s) <= 1/s, the complex part
                         * may carry the norm alone */
                        double v = cen + wid * (double)z / 10.0;
                        if (v < -1.0 || v > 1.0 || v == xb[k]) continue;
                        for (i = 0; i < nre; ++i) xt[i] = xb[i];
                        xt[k] = v;
                        for (i = 0; i < c.cs.nc; ++i) a[i] = abest[i];
                        st = mix_cross(&c, &sf, a, xt, hi, best * (1.0 + 1e-12), 6, 0);
                        if (st) FAIL(st);
                        if (sf > best) {
                            best = sf;
                            sbest = sf;
                            cand = 2;
                            for (i = 0; i < nre; ++i) xb[i] = xt[i];
                            for (i = 0; i < c.cs.nc; ++i) abest[i] = a[i];
                            bestv = xb[k];
                            improved = 1;
                        }
                    }
                    cen = bestv;
                    wid /= 10.0;
                }
            }
            if (!improved) break;
        }
    }

    /* certifying Delta */
    if (cand == 2) {
        st = mix_F(&c, xb, 1.0 / sbest);
        if (st == CTRL_E_SINGULAR) {
            for (i = 0; i < c.cs.nr * c.cs.nc; ++i) { c.Fm[i].re = 0.0; c.Fm[i].im = 0.0; }
        } else if (st) {
            FAIL(st);
        }
        for (i = 0; i < nre; ++i) {
            Dl[ci[i] + ri[i] * nc].re = xb[i] / sbest;
            Dl[ci[i] + ri[i] * nc].im = 0.0;
        }
        if (st == CTRL_E_SINGULAR) {
            for (i = 0; i < c.cs.nc * c.cs.nr; ++i) { Dc[i].re = 0.0; Dc[i].im = 0.0; }
        } else {
            delta_of(Dc, c.Fm, c.cs.nr, c.cs.nc, &c.bp, abest, bv);
        }
    } else if (cand == 1) {
        delta_of(Dc, c.Mcc, c.cs.nr, c.cs.nc, &c.bp, abest, bv);
    }
    if (cand > 0) {
        for (j = 0; j < c.cs.nr; ++j)
            for (i = 0; i < c.cs.nc; ++i)
                Dl[c.cs.cmap[i] + c.cs.rmap[j] * nc] = Dc[i + j * c.cs.nc];
        st = refine_shapes(&best, Dl, M, b, ar);
        if (st) FAIL(st);
    }
    *lb = best;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * mussv
 * ==================================================================== */
/*
 * Complex lower bound with a gap to the upper bound: the power iteration
 * has local maxima, so restart it from more vectors while the gap stays:
 * the next right singular vectors of the scaled Ms (as DR^-1 v), the
 * eigenvectors of M (square M, largest |lambda| first) and fixed
 * pseudo-random vectors (a local generator: reproducible, thread safe).
 * lb, a in/out (a: the best vector).
 */
/* ---------------------------------------------------------------------
 * phase ascent (lower bound, scalar complex blocks only): with
 * Q(theta) = the structured Delta of unit-modulus entries exp(i theta_k),
 * rho(M Q) <= mu(M) for every theta (det(I - M Q / lambda) = 0 with
 * ||Q / lambda|| = 1 / rho). rho is maximized by BFGS on theta with the
 * eigenvalue derivative d lambda / d theta_k = i exp(i theta_k)
 * (y^H M)_{co_k} x_{ro_k} / (y^H x) (x, y the right / left eigenvectors).
 * The power iteration can stall well below mu where sigma_1 and sigma_2 of
 * the scaled matrix nearly tie (measured on a 6-loop sensitivity: 0.3%
 * below mu after 16 restarts; the ascent closes it to the upper bound in
 * about 20 steps). The result is returned as a = Q x, so that b = M a =
 * lambda x and delta_of / lb_of give Delta = Q / lambda and rho exactly.
 * ------------------------------------------------------------------- */
typedef struct {
    const cx *M;
    const bpart *p;
    ctrl_int n;
    cx *A, *VL, *VR, *ev, *work, *x;
    double *rwork;
    ctrl_lint lwork;
} phc;

static int ph_eval(phc *c, double *f, double *g, const double *th)
{
    ctrl_int n = c->n, i, j, k, ke = 0;
    ctrl_lint ln = n, info = 0;
    double best = -1.0, den;
    cx lam, yx = {0.0, 0.0};
    const cx *y;
    for (j = 0; j < n * n; ++j) { c->A[j].re = 0.0; c->A[j].im = 0.0; }
    for (k = 0; k < c->p->nb; ++k) {
        /* column ro_k of A = M Q is M(:, co_k) exp(i theta_k) */
        double cs = cos(th[k]), sn = sin(th[k]);
        const cx *mc = c->M + c->p->co[k] * n;
        cx *ac = c->A + c->p->ro[k] * n;
        for (i = 0; i < n; ++i) {
            ac[i].re = mc[i].re * cs - mc[i].im * sn;
            ac[i].im = mc[i].re * sn + mc[i].im * cs;
        }
    }
    CTRL_F77(zgeev)("V", "V", &ln, c->A, &ln, c->ev, c->VL, &ln, c->VR, &ln, c->work, &c->lwork,
                    c->rwork, &info CTRL_SL2);
    if (info != 0) return CTRL_E_LAPACK;
    for (j = 0; j < n; ++j) {
        double a = hypot(c->ev[j].re, c->ev[j].im);
        if (a > best) { best = a; ke = j; }
    }
    lam = c->ev[ke];
    *f = best;
    for (i = 0; i < n; ++i) c->x[i] = c->VR[i + ke * n];
    if (!g) return CTRL_OK;
    y = c->VL + ke * n;
    for (i = 0; i < n; ++i) {
        yx.re += y[i].re * c->x[i].re + y[i].im * c->x[i].im;
        yx.im += y[i].re * c->x[i].im - y[i].im * c->x[i].re;
    }
    for (k = 0; k < c->p->nb; ++k) g[k] = 0.0;
    den = yx.re * yx.re + yx.im * yx.im;
    if (best == 0.0 || den < 1e-20) return CTRL_OK;   /* defective: no gradient */
    for (k = 0; k < c->p->nb; ++k) {
        const cx *mc = c->M + c->p->co[k] * n, xr = c->x[c->p->ro[k]];
        double cs = cos(th[k]), sn = sin(th[k]);
        cx w = {0.0, 0.0}, t, d;
        for (i = 0; i < n; ++i) {          /* w = (y^H M)_{co_k} */
            w.re += y[i].re * mc[i].re + y[i].im * mc[i].im;
            w.im += y[i].re * mc[i].im - y[i].im * mc[i].re;
        }
        t.re = w.re * xr.re - w.im * xr.im;          /* t = w x_{ro_k} */
        t.im = w.re * xr.im + w.im * xr.re;
        d.re = -(cs * t.im + sn * t.re);            /* d = i e^{i theta} t */
        d.im = cs * t.re - sn * t.im;
        t.re = (d.re * yx.re + d.im * yx.im) / den;  /* t = d / (y^H x) */
        t.im = (d.im * yx.re - d.re * yx.im) / den;
        g[k] = (lam.re * t.re + lam.im * t.im) / best;   /* Re(conj(lam) t) / |lam| */
    }
    return CTRL_OK;
}

/* raise *lb (and a) by BFGS phase ascent from Delta of the current a;
 * stops at goal. Scalar complex blocks with nr = nc = nb only. */
static int phase_lb(double *lb, cx *a, const cx *M, ctrl_int n, const bpart *p, double goal,
                    ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    phc c;
    ctrl_int m = p->nb, i, j, it;
    double *th, *g, *thn, *gn, *H, *dir, *sv, *yv, f, fn, lbn;
    cx *bv, *an;
    int st;
    c.M = M; c.p = p; c.n = n;
    c.lwork = 4 * n + 64;
    c.A = ctrl_arena_cplx(ar, n * n);
    c.VL = ctrl_arena_cplx(ar, n * n);
    c.VR = ctrl_arena_cplx(ar, n * n);
    c.ev = ctrl_arena_cplx(ar, n);
    c.x = ctrl_arena_cplx(ar, n);
    c.work = ctrl_arena_cplx(ar, (ctrl_int)c.lwork);
    c.rwork = ctrl_arena_doubles(ar, 2 * n);
    th = ctrl_arena_doubles(ar, 7 * m + m * m);
    bv = ctrl_arena_cplx(ar, n);
    an = ctrl_arena_cplx(ar, n);
    if (!c.A || !c.VL || !c.VR || !c.ev || !c.x || !c.work || !c.rwork || !th || !bv || !an)
        FAIL(CTRL_E_NOMEM);
    g = th + m; thn = g + m; gn = thn + m; dir = gn + m; sv = dir + m; yv = sv + m; H = yv + m;
    /* start: the phases of Delta = a ./ (M a) (zero where undefined) */
    zmv(n, n, M, n, a, bv);
    for (i = 0; i < m; ++i) {
        const cx ai = a[p->co[i]], bi = bv[p->ro[i]];
        /* angle of a_i conj(b_i) */
        double re = ai.re * bi.re + ai.im * bi.im, im = ai.im * bi.re - ai.re * bi.im;
        th[i] = (re != 0.0 || im != 0.0) ? atan2(im, re) : 0.0;
    }
    st = ph_eval(&c, &f, g, th);
    if (st == CTRL_E_LAPACK) goto give_up;   /* the bound stays as it was */
    if (st) FAIL(st);
    for (i = 0; i < m * m; ++i) H[i] = 0.0;
    for (i = 0; i < m; ++i) H[i + i * m] = 1.0;
    for (it = 0; it < PH_MAXIT && f < goal; ++it) {
        double slope = 0.0, step = 1.0, gn2 = 0.0, sy = 0.0;
        int ok = 0, q;
        for (i = 0; i < m; ++i) gn2 += g[i] * g[i];
        if (sqrt(gn2) <= 1e-13 * f) break;
        /* ascent direction H g */
        for (i = 0; i < m; ++i) {
            double t = 0.0;
            for (j = 0; j < m; ++j) t += H[i + j * m] * g[j];
            dir[i] = t;
            slope += t * g[i];
        }
        if (!(slope > 0.0)) {                 /* reset to the gradient */
            for (i = 0; i < m * m; ++i) H[i] = 0.0;
            for (i = 0; i < m; ++i) { H[i + i * m] = 1.0; dir[i] = g[i]; }
            slope = gn2;
        }
        /* cap the first trial at a phase change of 1 rad */
        {
            double dm = 0.0;
            for (i = 0; i < m; ++i) if (fabs(dir[i]) > dm) dm = fabs(dir[i]);
            if (dm > 1.0) step = 1.0 / dm;
        }
        for (q = 0; q < 40; ++q, step *= 0.5) {
            for (i = 0; i < m; ++i) thn[i] = th[i] + step * dir[i];
            st = ph_eval(&c, &fn, gn, thn);
            if (st == CTRL_E_LAPACK) goto give_up;
            if (st) FAIL(st);
            if (fn >= f + 1e-4 * step * slope) { ok = 1; break; }
        }
        if (!ok || !(fn > f)) break;
        for (i = 0; i < m; ++i) {
            sv[i] = thn[i] - th[i];
            yv[i] = -(gn[i] - g[i]);            /* minimizing -f */
            sy += sv[i] * yv[i];
        }
        if (sy > 1e-300) {
            /* BFGS update of the inverse Hessian of -f */
            double yHy = 0.0;
            for (i = 0; i < m; ++i) {
                double t = 0.0;
                for (j = 0; j < m; ++j) t += H[i + j * m] * yv[j];
                dir[i] = t;                      /* H y */
                yHy += yv[i] * t;
            }
            for (j = 0; j < m; ++j)
                for (i = 0; i < m; ++i)
                    H[i + j * m] += ((sy + yHy) * sv[i] * sv[j]) / (sy * sy)
                                    - (dir[i] * sv[j] + sv[i] * dir[j]) / sy;
        }
        for (i = 0; i < m; ++i) { th[i] = thn[i]; g[i] = gn[i]; }
        f = fn;
    }
    /* a = Q x of the final theta (x: its eigenvector) */
    st = ph_eval(&c, &f, NULL, th);
    if (st == CTRL_E_LAPACK) goto give_up;
    if (st) FAIL(st);
    for (i = 0; i < n; ++i) { an[i].re = 0.0; an[i].im = 0.0; }
    for (i = 0; i < m; ++i) {
        double cs = cos(th[i]), sn = sin(th[i]);
        const cx xr = c.x[p->ro[i]];
        an[p->co[i]].re = xr.re * cs - xr.im * sn;
        an[p->co[i]].im = xr.re * sn + xr.im * cs;
    }
    {
        double s = cnorm2(n, an, 1);
        if (s > 0.0) for (i = 0; i < n; ++i) { an[i].re /= s; an[i].im /= s; }
    }
    lbn = lb_of(M, n, n, p, an, bv);
    if (lbn > *lb) {
        *lb = lbn;
        for (i = 0; i < n; ++i) a[i] = an[i];
    }
give_up:
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static int lb_restarts(double *lb, cx *a, const cx *M, const cx *Ms, ctrl_int nr, ctrl_int nc,
                       const bpart *bp, const double *dm, const ctrl_mublk *b, double ub,
                       int maxit, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int k2 = nr < nc ? nr : nc, nv = k2 < 4 ? k2 : 4, ne = 0, nrand = 8, i, j, q, t;
    cx *V = ctrl_arena_cplx(ar, nc * (nv > 0 ? nv : 1)), *E = NULL, *v = ctrl_arena_cplx(ar, nc);
    double *s2 = ctrl_arena_doubles(ar, k2 + 1), goal = ub * (1.0 - 1e-6), lw;
    ctrl_int *eo = NULL;
    unsigned long seed = 12345UL;
    int st;
    if (!V || !v || !s2) FAIL(CTRL_E_NOMEM);
    st = zsvd_v(s2, V, nv, nr, nc, Ms, ar);
    if (st) FAIL(st);
    if (nr == nc) {
        /* eigenvectors of M */
        ctrl_lint ln = nr, one = 1, lwork = 4 * nr + 64, info = 0;
        cx *T = ctrl_arena_cplx(ar, nr * nr), *ev = ctrl_arena_cplx(ar, nr), dummy;
        cx *work = ctrl_arena_cplx(ar, (ctrl_int)lwork);
        double *rwork = ctrl_arena_doubles(ar, 2 * nr);
        E = ctrl_arena_cplx(ar, nr * nr);
        eo = ctrl_arena_ints(ar, nr);
        if (!T || !ev || !work || !rwork || !E || !eo) FAIL(CTRL_E_NOMEM);
        memcpy(T, M, (size_t)(nr * nr) * sizeof(cx));
        CTRL_F77(zgeev)("N", "V", &ln, T, &ln, ev, &dummy, &one, E, &ln, work, &lwork, rwork,
                        &info CTRL_SL2);
        if (info == 0) {
            ne = nr < 4 ? nr : 4;
            for (i = 0; i < nr; ++i) eo[i] = i;
            for (i = 1; i < nr; ++i)
                for (j = i; j > 0 && hypot(ev[eo[j]].re, ev[eo[j]].im) >
                                      hypot(ev[eo[j - 1]].re, ev[eo[j - 1]].im); --j) {
                    ctrl_int x = eo[j]; eo[j] = eo[j - 1]; eo[j - 1] = x;
                }
        }
    }
    for (t = 1; t < nv + ne + nrand && *lb < goal; ++t) {
        if (t < nv) {
            for (j = 0; j < b->nblk; ++j)
                for (q = 0; q < b->r[j]; ++q) {
                    v[b->co[j] + q].re = V[b->co[j] + q + t * nc].re / dm[j];
                    v[b->co[j] + q].im = V[b->co[j] + q + t * nc].im / dm[j];
                }
        } else if (t < nv + ne) {
            for (i = 0; i < nc; ++i) v[i] = E[i + eo[t - nv] * nr];
        } else {
            for (i = 0; i < nc; ++i) {
                seed = (seed * 1103515245UL + 12345UL) & 0xffffffffUL;
                v[i].re = (double)(seed >> 8) / 8388608.0 - 1.0;
                seed = (seed * 1103515245UL + 12345UL) & 0xffffffffUL;
                v[i].im = (double)(seed >> 8) / 8388608.0 - 1.0;
            }
        }
        st = power_lb(&lw, v, M, nr, nc, bp, maxit, ar);
        if (st) FAIL(st);
        if (lw > *lb) {
            *lb = lw;
            for (i = 0; i < nc; ++i) a[i] = v[i];
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_mussv(ctrl_muinfo *info, const cx *M, const ctrl_mublk *b, unsigned opt,
               ctrl_muwarm *warm, ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int nr, nc, nb, N = 0, i, j, k, p, q, *s, *po, *it, *offp;
    double ub = 0.0, lb = 0.0, b0, *Dz, *Gz, *dm, *gm, *dab, scale, *X, *dpre;
    cx *Z, *Ms, *Dl, *a, *bv;
    int st, allzero = 1;

    if (!info || !M || !b) return CTRL_E_ARG;
    nr = b->nr;
    nc = b->nc;
    nb = b->nblk;
    for (i = 0; i < nr * nc; ++i)
        if (M[i].re != 0.0 || M[i].im != 0.0) { allzero = 0; break; }
    if (!(nr > 0 && nc > 0) || allzero) {
        info->bnds[0] = info->bnds[1] = 0.0;
        for (i = 0; i < b->nd; ++i) info->dvec[i] = 1.0;
        for (i = 0; i < b->ng; ++i) info->gvec[i] = 0.0;
        for (i = 0; i < b->np; ++i) { info->pvec[i].re = 0.0; info->pvec[i].im = 0.0; }
        for (i = 0; i < nb; ++i) info->sens[i] = nb == 1 ? 1.0 : 0.0;
        return CTRL_OK;
    }
    for (i = 0; i < nr * nc; ++i)
        if (!(fabs(M[i].re) <= DBL_MAX) || !(fabs(M[i].im) <= DBL_MAX)) {
            /* Inf/NaN entries (a frequency on a pole): unbounded */
            info->bnds[0] = info->bnds[1] = HUGE_VAL;
            for (k = 0; k < b->nd; ++k) info->dvec[k] = 1.0;
            for (k = 0; k < b->ng; ++k) info->gvec[k] = 0.0;
            for (k = 0; k < b->np; ++k) { info->pvec[k].re = 0.0; info->pvec[k].im = 0.0; }
            for (k = 0; k < nb; ++k) info->sens[k] = 0.0;
            return CTRL_OK;
        }

    s = ctrl_arena_ints(ar, nb);
    po = ctrl_arena_ints(ar, nb + 1);
    it = ctrl_arena_ints(ar, nb);
    if (!s || !po || !it) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < nb; ++i) {
        s[i] = b->r[i] > b->c[i] ? b->r[i] : b->c[i];
        po[i] = N;
        N += s[i];
        it[i] = b->kind[i] == CTRL_MU_REAL ? 1 : 2;
    }
    po[nb] = N;
    offp = po;
    Z = ctrl_arena_cplx(ar, N * N);
    Dz = ctrl_arena_doubles(ar, N);
    Gz = ctrl_arena_doubles(ar, N);
    dab = ctrl_arena_doubles(ar, nb);
    dm = ctrl_arena_doubles(ar, nb);
    gm = ctrl_arena_doubles(ar, nb);
    X = ctrl_arena_doubles(ar, 2 * nb + 1);
    if (!Z || !Dz || !Gz || !dab || !dm || !gm || !X) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < N * N; ++i) { Z[i].re = 0.0; Z[i].im = 0.0; }
    for (j = 0; j < nb; ++j)
        for (i = 0; i < nb; ++i)
            for (q = 0; q < b->r[j]; ++q)
                for (p = 0; p < b->c[i]; ++p)
                    Z[po[i] + p + (po[j] + q) * N] = M[b->ro[i] + p + (b->co[j] + q) * nr];
    /* pre-scaling: the upper bound runs on Z <- S Z S^-1, S = an Osborne
     * balance repeated until its regularization settles (osborne_p); mu and
     * every scaled bound are invariant under such a similarity (S is
     * constant on each block), so this only removes the input's own
     * diagonal scaling, which otherwise misleads AB13MD's start and the
     * fast path (measured: 1e+-6 similarity, 8 scalar blocks, bounds 3.6%
     * and 1e3 times high). The D and G found are mapped back below. */
    dpre = ctrl_arena_doubles(ar, nb);
    {
        cx *Z0 = ctrl_arena_cplx(ar, N * N);
        if (!dpre || !Z0) FAIL(CTRL_E_NOMEM);
        st = osborne_p(dpre, N, Z, nb, offp, 8, 1, ar);
        if (st) FAIL(st);
        for (i = 0; i < N * N; ++i) Z0[i] = Z[i];
        block_similar(Z, N, Z0, nb, offp, dpre);
    }

    /* upper bound */
    if ((opt & CTRL_MU_OPT_FAST) && b->nreal > 0) {
        /* 'f' with real blocks: Osborne's scaling only (complex structures
         * take the default path, which is fast there: user decision,
         * round 12) */
        st = osborne(dab, N, Z, nb, offp, ar);
        if (st) FAIL(st);
        st = scaled_smax(&ub, NULL, NULL, N, Z, nb, offp, dab, ar);
        if (st) FAIL(st);
        for (i = 0; i < N; ++i) Gz[i] = 0.0;
        for (i = 0; i < nb; ++i) for (p = po[i]; p < po[i + 1]; ++p) Dz[p] = dab[i];
    } else {
        int done = 0;
        if (b->nreal == 0 && nb == 1) {
            /* one complex block: mu = sigma_max */
            dab[0] = 1.0;
            st = scaled_smax(&ub, NULL, NULL, N, Z, nb, offp, dab, ar);
            if (st) FAIL(st);
            done = 1;
        } else if (b->nreal == 0) {
            /* complex blocks: Osborne scaling polished by BFGS; a (sub)gradient
             * ~ 0 certifies the minimum of the convex D-scaled bound, else
             * AB13MD below (the smaller bound wins) */
            double grel;
            st = osborne_p(dab, N, Z, nb, offp, 1, 1, ar);
            if (st) FAIL(st);
            st = scaled_smax(&ub, NULL, NULL, N, Z, nb, offp, dab, ar);
            if (st) FAIL(st);
            st = polish_complex(&ub, dab, N, Z, nb, offp, &grel, ar);
            if (st) FAIL(st);
            done = grel <= 1e-6;
        }
        if (!done) {
            double ubf = ub, *dabf = ctrl_arena_doubles(ar, nb);
            int havef = b->nreal == 0 && nb > 1;
            if (!dabf) FAIL(CTRL_E_NOMEM);
            if (havef) for (i = 0; i < nb; ++i) dabf[i] = dab[i];
            st = ab13md(&ub, Dz, Gz, X, 0, N, Z, nb, s, it, 0.0, ar);
            if (st) FAIL(st);
            for (i = 0; i < nb; ++i) dab[i] = Dz[po[i]];
            if (b->nreal == 0) {
                st = polish_complex(&ub, dab, N, Z, nb, offp, NULL, ar);
                if (st) FAIL(st);
                if (havef && ubf < ub) {
                    ub = ubf;
                    for (i = 0; i < nb; ++i) dab[i] = dabf[i];
                }
            }
        }
        if (b->nreal == 0) {
            for (i = 0; i < N; ++i) Gz[i] = 0.0;
        } else {
            /* AB13MD keeps the D ratios and G in a box around its starting
             * scaling: restart from the result while the bound improves */
            double *Dz2 = ctrl_arena_doubles(ar, N), *Gz2 = ctrl_arena_doubles(ar, N);
            double *X2 = ctrl_arena_doubles(ar, 2 * nb + 1), ub2;
            int rep;
            if (!Dz2 || !Gz2 || !X2) FAIL(CTRL_E_NOMEM);
            for (rep = 0; rep < 8; ++rep) {
                for (i = 0; i < 2 * nb + 1; ++i) X2[i] = X[i];
                st = ab13md(&ub2, Dz2, Gz2, X2, 1, N, Z, nb, s, it, 0.0, ar);
                if (st) FAIL(st);
                if (!(ub2 < ub * (1.0 - 1e-10))) break;
                ub = ub2;
                for (i = 0; i < N; ++i) { Dz[i] = Dz2[i]; Gz[i] = Gz2[i]; }
                for (i = 0; i < 2 * nb + 1; ++i) X[i] = X2[i];
            }
            for (i = 0; i < nb; ++i) dab[i] = Dz[po[i]];
        }
    }
    /* back to the input's scaling: d -> d S, G -> G S^2 (MATLAB's g =
     * G / (b0 d^2) is unchanged) */
    for (i = 0; i < nb; ++i) {
        dab[i] *= dpre[i];
        for (p = po[i]; p < po[i + 1]; ++p) Gz[p] *= dpre[i] * dpre[i];
    }
    b0 = ub * (1.0 + MU_UB_INFLATE);

    /* MATLAB D and G */
    for (i = 0; i < nb; ++i) {
        double g = 0.0, d = dab[i];
        if (b->kind[i] == CTRL_MU_REAL && b0 > 0.0) g = Gz[po[i]] / (b0 * d * d);
        gm[i] = g;
        dm[i] = d * pow(1.0 + g * g, 0.25);
    }
    scale = 1.0 / dm[b->perm[0]];
    for (k = 0; k < nb; ++k) info->dvec[k] = dm[b->perm[k]] * scale;
    for (k = 0; k < b->nreal; ++k) info->gvec[k] = gm[b->perm[k]];

    /* sens */
    Ms = ctrl_arena_cplx(ar, nr * nc);
    if (!Ms) FAIL(CTRL_E_NOMEM);
    for (j = 0; j < nb; ++j)
        for (i = 0; i < nb; ++i) {
            double f = dm[i] / dm[j];
            for (q = 0; q < b->r[j]; ++q)
                for (p = 0; p < b->c[i]; ++p) {
                    const cx m_ = M[b->ro[i] + p + (b->co[j] + q) * nr];
                    Ms[b->ro[i] + p + (b->co[j] + q) * nr].re = f * m_.re;
                    Ms[b->ro[i] + p + (b->co[j] + q) * nr].im = f * m_.im;
                }
        }
    if (nb == 1) {
        info->sens[0] = 1.0;
    } else {
        cx *T = ctrl_arena_cplx(ar, nr * nc);
        if (!T) FAIL(CTRL_E_NOMEM);
        for (i = 0; i < nb; ++i) {
            double s1, s2;
            ctrl_int cols = 0, rows = 0;
            /* Ms(rows_i, other columns) */
            for (j = 0; j < nb; ++j) {
                if (j == i) continue;
                for (q = 0; q < b->r[j]; ++q, ++cols)
                    for (p = 0; p < b->c[i]; ++p)
                        T[p + cols * b->c[i]] = Ms[b->ro[i] + p + (b->co[j] + q) * nr];
            }
            st = zsmax(&s1, b->c[i], cols, T, b->c[i], ar);
            if (st) FAIL(st);
            /* Ms(other rows, columns_i) */
            for (j = 0; j < nb; ++j) {
                if (j == i) continue;
                rows += b->c[j];
            }
            {
                ctrl_int r0 = 0;
                for (j = 0; j < nb; ++j) {
                    if (j == i) continue;
                    for (p = 0; p < b->c[j]; ++p, ++r0)
                        for (q = 0; q < b->r[i]; ++q)
                            T[r0 + q * rows] = Ms[b->ro[j] + p + (b->co[i] + q) * nr];
                }
            }
            st = zsmax(&s2, rows, b->r[i], T, rows, ar);
            if (st) FAIL(st);
            info->sens[i] = s1 + s2;
        }
    }

    /* lower bound and Delta */
    Dl = ctrl_arena_cplx(ar, nc * nr);
    a = ctrl_arena_cplx(ar, nc);
    bv = ctrl_arena_cplx(ar, nr);
    if (!Dl || !a || !bv) FAIL(CTRL_E_NOMEM);
    if (b->nreal == 0) {
        bpart bp;
        ctrl_int *ro = ctrl_arena_ints(ar, nb), *rn = ctrl_arena_ints(ar, nb);
        ctrl_int *co = ctrl_arena_ints(ar, nb), *cn = ctrl_arena_ints(ar, nb);
        if (!ro || !rn || !co || !cn) FAIL(CTRL_E_NOMEM);
        for (i = 0; i < nb; ++i) { ro[i] = b->ro[i]; rn[i] = b->c[i]; co[i] = b->co[i]; cn[i] = b->r[i]; }
        bp.nb = nb; bp.ro = ro; bp.rn = rn; bp.co = co; bp.cn = cn;
        {
            /* start: the scaled matrix's singular vector a = DR^-1 v (and,
             * in a sweep, the previous frequency's vector: the better wins) */
            cx *u = ctrl_arena_cplx(ar, nr), *v = ctrl_arena_cplx(ar, nc);
            double *sv = ctrl_arena_doubles(ar, nr + nc);
            /* 'U': MATLAB's cheap lower bound does not depend on how the
             * upper bound was found (same with 'U' and 'Uf'): the power
             * iteration still runs (from the scaled singular vector, which
             * with 'f' is only Osborne's), only the restarts are skipped */
            int maxit = (opt & CTRL_MU_OPT_NOLB) ? 0 : 500;
            int restart = !(opt & (CTRL_MU_OPT_UPPER | CTRL_MU_OPT_NOLB));
            if (!u || !v || !sv) FAIL(CTRL_E_NOMEM);
            st = zsvd(sv, u, v, nr, nc, Ms, nr, ar);
            if (st) FAIL(st);
            for (j = 0; j < nb; ++j)
                for (q = 0; q < b->r[j]; ++q) {
                    a[b->co[j] + q].re = v[b->co[j] + q].re / dm[j];
                    a[b->co[j] + q].im = v[b->co[j] + q].im / dm[j];
                }
            {
                /* scalar complex blocks: a short power iteration, then the
                 * phase ascent below where a gap remains (the power
                 * iteration crawls there: it used its 500 steps at half
                 * of the sample-loop frequencies) */
                int scal0 = restart && nb > 1 && nr == nb && nc == nb, mi = maxit;
                for (i = 0; scal0 && i < nb; ++i) scal0 = b->r[i] == 1 && b->c[i] == 1;
                if (scal0 && mi > MU_PL_SHORT) mi = MU_PL_SHORT;
                st = power_lb(&lb, a, M, nr, nc, &bp, mi, ar);
                if (st) FAIL(st);
            }
            /* a caller's warm start: one more start vector (ctrl_mussv_pages
             * no longer passes one, see there) */
            if (warm && warm->have && warm->a && maxit > 0 && lb < ub * (1.0 - 1e-6)) {
                double lw;
                for (i = 0; i < nc; ++i) v[i] = warm->a[i];
                st = power_lb(&lw, v, M, nr, nc, &bp, maxit, ar);
                if (st) FAIL(st);
                if (lw > lb) {
                    lb = lw;
                    for (i = 0; i < nc; ++i) a[i] = v[i];
                }
            }
            if (restart && nb > 1 && lb < ub * (1.0 - 1e-6)) {
                /* scalar complex blocks: phase ascent first, restarts (and a
                 * second ascent from their best point) only if still short */
                int scal = nr == nb && nc == nb;
                for (i = 0; scal && i < nb; ++i) scal = b->r[i] == 1 && b->c[i] == 1;
                if (scal) {
                    st = phase_lb(&lb, a, M, nr, &bp, ub * (1.0 - 1e-6), ar);
                    if (st) FAIL(st);
                }
                if (lb < ub * (1.0 - 1e-6)) {
                    double lb0 = lb;
                    st = lb_restarts(&lb, a, M, Ms, nr, nc, &bp, dm, b, ub, maxit, ar);
                    if (st) FAIL(st);
                    if (scal && lb > lb0 && lb < ub * (1.0 - 1e-6)) {
                        st = phase_lb(&lb, a, M, nr, &bp, ub * (1.0 - 1e-6), ar);
                        if (st) FAIL(st);
                    }
                }
            }
        }
        if (warm && warm->a) {
            for (i = 0; i < nc; ++i) warm->a[i] = a[i];
            warm->have = 1;
        }
        if (lb > 0.0) delta_of(Dl, M, nr, nc, &bp, a, bv);
        else for (i = 0; i < nc * nr; ++i) { Dl[i].re = 0.0; Dl[i].im = 0.0; }
    } else {
        /* on the pre-scaled M (as the upper bound): Delta is the same for
         * S M S^-1 (S constant on each block), the search is not; this
         * makes the lower bound invariant under the input's scaling too */
        cx *Mp = ctrl_arena_cplx(ar, nr * nc);
        if (!Mp) FAIL(CTRL_E_NOMEM);
        for (j = 0; j < nb; ++j)
            for (i = 0; i < nb; ++i) {
                double f = dpre[i] / dpre[j];
                for (q = 0; q < b->r[j]; ++q)
                    for (p = 0; p < b->c[i]; ++p) {
                        const cx m_ = M[b->ro[i] + p + (b->co[j] + q) * nr];
                        Mp[b->ro[i] + p + (b->co[j] + q) * nr].re = f * m_.re;
                        Mp[b->ro[i] + p + (b->co[j] + q) * nr].im = f * m_.im;
                    }
            }
        st = lb_mixed(&lb, Dl, Mp, b, ub * (1.0 + 1e-9), ar);
        if (st) FAIL(st);
    }
    if (lb > ub) ub = lb;   /* cannot happen beyond rounding */
    info->bnds[0] = ub * (1.0 + MU_UB_INFLATE);
    info->bnds[1] = lb;

    /* pvec (stored order; full blocks column-major) */
    for (k = 0; k < nb; ++k) {
        ctrl_int blk_ = b->perm[k], o = b->poff[k];
        if (b->kind[blk_] == CTRL_MU_FULL) {
            for (q = 0; q < b->c[blk_]; ++q)
                for (p = 0; p < b->r[blk_]; ++p)
                    info->pvec[o + p + q * b->r[blk_]] = Dl[b->co[blk_] + p + (b->ro[blk_] + q) * nc];
        } else {
            info->pvec[o] = Dl[b->co[blk_] + b->ro[blk_] * nc];
        }
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * mussv over a stack of matrices (frequency responses)
 * ==================================================================== */
int ctrl_mussv_pages(double *bnds, double *dvec, double *gvec, ctrl_cplx *pvec, double *sens,
                     const ctrl_cplx *M, ctrl_int npage, const ctrl_mublk *b, unsigned opt,
                     ctrl_arena *ar)
{
    size_t mark = ctrl_arena_mark(ar);
    ctrl_int k, nm = b->nr * b->nc;
    ctrl_muinfo mi;
    int st;
    /* no warm start from page to page: with the phase ascent and the
     * restarts it never raised a lower bound by more than 2e-7 (sample
     * loop Si/So/Ti/To, 1700 frequencies) and made sweeps 30-50% slower */
    for (k = 0; k < npage; ++k) {
        mi.dvec = dvec + k * b->nd;
        mi.gvec = gvec + k * b->ng;
        mi.pvec = pvec + k * b->np;
        mi.sens = sens + k * b->nblk;
        st = ctrl_mussv(&mi, M + k * nm, b, opt, NULL, ar);
        if (st) FAIL(st);
        bnds[2 * k] = mi.bnds[0];
        bnds[2 * k + 1] = mi.bnds[1];
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * mussvextract (one frequency)
 * ==================================================================== */
int ctrl_mussvextract(cx *VDelta, double *DL, double *DR, double *GL, double *GM, double *GR,
                      double *Dr, double *Dc, double *Grc, double *Gcr, const ctrl_mublk *b,
                      double bnd1, const double *dvec, const double *gvec, const cx *pvec)
{
    ctrl_int nr, nc, k, i, p, q;
    if (!b || !dvec || !pvec || (b->ng > 0 && !gvec)) return CTRL_E_ARG;
    nr = b->nr;
    nc = b->nc;
    if (VDelta) for (i = 0; i < nc * nr; ++i) { VDelta[i].re = 0.0; VDelta[i].im = 0.0; }
#define ZERO_(X, n) do { if (X) for (i = 0; i < (n); ++i) (X)[i] = 0.0; } while (0)
    ZERO_(DL, nr * nr); ZERO_(DR, nc * nc); ZERO_(GL, nr * nr); ZERO_(GM, nr * nc);
    ZERO_(GR, nc * nc); ZERO_(Dr, nr * nr); ZERO_(Dc, nc * nc); ZERO_(Grc, nr * nc);
    ZERO_(Gcr, nc * nr);
#undef ZERO_
    for (k = 0; k < b->nblk; ++k) {
        ctrl_int j = b->perm[k], o = b->poff[k];
        double d = dvec[k], g = k < b->nreal ? gvec[k] : 0.0;
        double w = 1.0 / sqrt(1.0 + g * g), d2 = d * d * w;
        if (VDelta) {
            if (b->kind[j] == CTRL_MU_FULL) {
                for (q = 0; q < b->c[j]; ++q)
                    for (p = 0; p < b->r[j]; ++p)
                        VDelta[b->co[j] + p + (b->ro[j] + q) * nc] = pvec[o + p + q * b->r[j]];
            } else {
                VDelta[b->co[j] + b->ro[j] * nc] = pvec[o];
            }
        }
        for (p = 0; p < b->c[j]; ++p) {
            ctrl_int r = b->ro[j] + p;
            if (DL) DL[r + r * nr] = d;
            if (Dr) Dr[r + r * nr] = d2;
            if (GL) GL[r + r * nr] = g;
        }
        for (q = 0; q < b->r[j]; ++q) {
            ctrl_int cI = b->co[j] + q;
            if (DR) DR[cI + cI * nc] = d;
            if (Dc) Dc[cI + cI * nc] = d2;
            if (GR) GR[cI + cI * nc] = g;
        }
        if (b->kind[j] == CTRL_MU_REAL) {
            ctrl_int r = b->ro[j], cI = b->co[j];
            if (GM) GM[r + cI * nr] = g;
            if (Grc) Grc[r + cI * nr] = bnd1 * d2 * g;
            if (Gcr) Gcr[cI + r * nc] = bnd1 * d2 * g;
        }
    }
    return CTRL_OK;
}
