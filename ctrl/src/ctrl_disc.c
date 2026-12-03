/*
 * ctrl_disc.c - matrix logarithm, d2c, d2d and the matched method
 * (see ctrl/ctrl_analysis.h). c2d (zoh, foh, impulse, tustin) is in
 * ctrl_analysis.c.
 *
 * Rules taken from MATLAB R2019b results (round-5 reference data):
 *
 *  d2c zoh   L = logm([A B; 0 I]) / Ts. A real logarithm needs every
 *            negative real pole to come in pairs, so MATLAB appends a
 *            state for each negative real eigenvalue lambda of A (1x1
 *            block of the real Schur form of A balanced by scaling,
 *            dgebal 'S', no permutation) with value lambda, coupled to
 *            the Schur vector u of that block by
 *                [lambda*I  d u ; -d u'  lambda],  d = 10 sqrt(eps)|lambda|
 *            in balanced coordinates. The pair then is lambda +- i d and
 *            has a real logarithm. The new states are not observed
 *            (C = [C 0]). The logarithm of such a pair is ill conditioned
 *            (about pi/d), so results agree with MATLAB's to about 1e-9
 *            in the frequency response, not element by element.
 *  d2d zoh   integer ratio q = Ts2/Ts1: [A B; 0 I]^q (as MATLAB, element
 *            by element); otherwise expm(r logm(M)) with the same
 *            augmentation.
 *  tustin    closed forms (element by element as MATLAB, explicit and
 *            descriptor models; see the functions).
 *  matched   SISO zpk: roots mapped by z = exp(s Ts) / s = log(z)/Ts; the
 *            gain matched at s = 0 (z = 1), or at the real point
 *            s0 = 1e-3/Ts when a root lies there; c2d adds
 *            max(0, np - nz - 1) zeros at z = -1.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl_internal.h"

#define ALLOC_D(p, n) do { (p) = ctrl_arena_doubles(ar, (n)); if (!(p)) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; } } while (0)
#define ALLOC_Z(p, n) do { (p) = ctrl_arena_cplx(ar, (n)); if (!(p)) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; } } while (0)
#define FAIL(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

#define M_PI_ 3.14159265358979323846

static void set_why(int *why, int v)
{
    if (why) *why = v;
}

/* ======================================================================
 * complex helpers (MSVC C: no _Complex)
 * ==================================================================== */

static ctrl_cplx cmk(double re, double im)
{
    ctrl_cplx r;
    r.re = re;
    r.im = im;
    return r;
}

static ctrl_cplx cadd(ctrl_cplx a, ctrl_cplx b) { return cmk(a.re + b.re, a.im + b.im); }
static ctrl_cplx csub(ctrl_cplx a, ctrl_cplx b) { return cmk(a.re - b.re, a.im - b.im); }
static ctrl_cplx cmul(ctrl_cplx a, ctrl_cplx b)
{
    return cmk(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
static ctrl_cplx cscale(double s, ctrl_cplx a) { return cmk(s * a.re, s * a.im); }
static ctrl_cplx cconj(ctrl_cplx a) { return cmk(a.re, -a.im); }
static double cabs_(ctrl_cplx a) { return hypot(a.re, a.im); }

static ctrl_cplx cdiv(ctrl_cplx a, ctrl_cplx b)
{
    double t, q;
    if (fabs(b.re) >= fabs(b.im)) {
        t = b.im / b.re;
        q = b.re + b.im * t;
        return cmk((a.re + a.im * t) / q, (a.im - a.re * t) / q);
    }
    t = b.re / b.im;
    q = b.im + b.re * t;
    return cmk((a.re * t + a.im) / q, (a.im * t - a.re) / q);
}

/* principal square root */
static ctrl_cplx csqrt_(ctrl_cplx a)
{
    double r = cabs_(a), t;
    if (r == 0.0) return cmk(0.0, 0.0);
    if (a.re >= 0.0) {
        t = sqrt(0.5 * (r + a.re));
        return cmk(t, a.im / (2.0 * t));
    }
    t = sqrt(0.5 * (r - a.re));
    if (a.im < 0.0) t = -t;
    return cmk(a.im / (2.0 * t), t);
}

/* principal logarithm */
static ctrl_cplx clog_(ctrl_cplx a)
{
    return cmk(log(cabs_(a)), atan2(a.im, a.re));
}

static ctrl_cplx cexp_(ctrl_cplx a)
{
    double e = exp(a.re);
    return cmk(e * cos(a.im), e * sin(a.im));
}

/* ======================================================================
 * real Schur form and its complex triangular form
 * ==================================================================== */

/* A = U T U' (dgees, no ordering); T holds A on entry */
static int rschur(ctrl_int n, double *T, double *U, double *wr, double *wi, ctrl_arena *ar)
{
    ctrl_lint ln = n, lwork = 8 * n + 64, sdim = 0, info = 0;
    double *work;
    ctrl_lint *bwork;
    size_t mark = ctrl_arena_mark(ar);
    if (n == 0) return CTRL_OK;
    work = ctrl_arena_doubles(ar, lwork);
    bwork = (ctrl_lint *)ctrl_arena_alloc(ar, (size_t)n * sizeof(ctrl_lint));
    if (!work || !bwork) FAIL(CTRL_E_NOMEM);
    CTRL_F77(dgees)("V", "N", NULL, &ln, T, &ln, &sdim, wr, wi, U, &ln, work, &lwork,
                    bwork, &info CTRL_SL2);
    ctrl_arena_release(ar, mark);
    return info == 0 ? CTRL_OK : CTRL_E_LAPACK;
}

/* MATLAB rsf2csf: real Schur (T, U) -> complex upper triangular Z and
 * unitary Q with U T U' = Q Z Q^H. Z, Q n-by-n complex. */
static void rsf2csf(ctrl_int n, const double *T, const double *U, ctrl_cplx *Z, ctrl_cplx *Q)
{
    ctrl_int i, j, m;
    for (i = 0; i < n * n; ++i) {
        Z[i] = cmk(T[i], 0.0);
        Q[i] = cmk(U[i], 0.0);
    }
    for (m = n - 1; m >= 1; --m) {
        ctrl_cplx a, d, mu, c;
        double b, e, s, r, h, disc;
        if (Z[m + (m - 1) * n].re == 0.0) continue;
        /* eigenvalue of the 2x2 block (positive imaginary part) minus Z(m,m) */
        a = Z[(m - 1) + (m - 1) * n];
        b = Z[(m - 1) + m * n].re;
        e = Z[m + (m - 1) * n].re;
        d = Z[m + m * n];
        h = 0.5 * (a.re - d.re);
        disc = h * h + b * e;
        if (disc < 0.0) mu = cmk(0.5 * (a.re + d.re), sqrt(-disc));
        else mu = cmk(0.5 * (a.re + d.re) + sqrt(disc), 0.0);
        mu = csub(mu, d);
        r = hypot(cabs_(mu), e);
        c = cscale(1.0 / r, mu);
        s = e / r;
        /* rows m-1, m, columns m-1..n-1: G = [conj(c) s; -s c] */
        for (j = m - 1; j < n; ++j) {
            ctrl_cplx x = Z[(m - 1) + j * n], y = Z[m + j * n];
            Z[(m - 1) + j * n] = cadd(cmul(cconj(c), x), cscale(s, y));
            Z[m + j * n] = cadd(cscale(-s, x), cmul(c, y));
        }
        /* columns m-1, m times G^H = [c -s; s conj(c)] */
        for (i = 0; i <= m; ++i) {
            ctrl_cplx x = Z[i + (m - 1) * n], y = Z[i + m * n];
            Z[i + (m - 1) * n] = cadd(cmul(x, c), cscale(s, y));
            Z[i + m * n] = cadd(cscale(-s, x), cmul(y, cconj(c)));
        }
        for (i = 0; i < n; ++i) {
            ctrl_cplx x = Q[i + (m - 1) * n], y = Q[i + m * n];
            Q[i + (m - 1) * n] = cadd(cmul(x, c), cscale(s, y));
            Q[i + m * n] = cadd(cscale(-s, x), cmul(y, cconj(c)));
        }
        Z[m + (m - 1) * n] = cmk(0.0, 0.0);
    }
}

/* ======================================================================
 * matrix logarithm: inverse scaling and squaring on the complex Schur
 * form (Higham, Functions of Matrices, Alg. 11.10), Pade degree 8 as a
 * Gauss-Legendre quadrature of log(I + X) = int_0^1 X (I + t X)^-1 dt
 * ==================================================================== */

/* R = sqrtm(Z), Z upper triangular (in place) */
static void tri_sqrtm(ctrl_int n, ctrl_cplx *Z, ctrl_cplx *R)
{
    ctrl_int i, j, k;
    for (j = 0; j < n; ++j) {
        R[j + j * n] = csqrt_(Z[j + j * n]);
        for (i = j - 1; i >= 0; --i) {
            ctrl_cplx s = Z[i + j * n];
            for (k = i + 1; k < j; ++k) s = csub(s, cmul(R[i + k * n], R[k + j * n]));
            R[i + j * n] = cdiv(s, cadd(R[i + i * n], R[j + j * n]));
        }
        for (i = j + 1; i < n; ++i) R[i + j * n] = cmk(0.0, 0.0);
    }
    memcpy(Z, R, (size_t)(n * n) * sizeof(ctrl_cplx));
}

static double tri_dist_eye(ctrl_int n, const ctrl_cplx *Z)
{
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i <= j; ++i) {
            ctrl_cplx v = Z[i + j * n];
            if (i == j) v.re -= 1.0;
            s += cabs_(v);
        }
        if (s > best) best = s;
    }
    return best;
}

int ctrl_logm(double *L, ctrl_int n, const double *A, ctrl_arena *ar)
{
    /* Gauss-Legendre, 8 nodes on [0, 1] */
    static const double gx[8] = {
        0.019855071751231856, 0.10166676129318664, 0.23723379504183550,
        0.40828267875217511, 0.59171732124782489, 0.76276620495816450,
        0.89833323870681336, 0.98014492824876814};
    static const double gw[8] = {
        0.050614268145188129, 0.11119051722668724, 0.15685332293894364,
        0.18134189168918099, 0.18134189168918099, 0.15685332293894364,
        0.11119051722668724, 0.050614268145188129};
    double *T, *U, *wr, *wi;
    ctrl_cplx *Z, *Q, *R, *X, *Y, *S, *W, *d0;
    ctrl_int i, j, k, q, nn = n * n, s = 0;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    if (n == 0) return CTRL_OK;
    ALLOC_D(T, nn);
    ALLOC_D(U, nn);
    ALLOC_D(wr, n);
    ALLOC_D(wi, n);
    ALLOC_Z(Z, nn);
    ALLOC_Z(Q, nn);
    ALLOC_Z(R, nn);
    ALLOC_Z(X, nn);
    ALLOC_Z(Y, nn);
    ALLOC_Z(S, nn);
    ALLOC_Z(W, nn);
    ALLOC_Z(d0, n);
    memcpy(T, A, (size_t)nn * sizeof(double));
    st = rschur(n, T, U, wr, wi, ar);
    if (st) FAIL(st);
    for (i = 0; i < n; ++i)
        if (wr[i] == 0.0 && wi[i] == 0.0) FAIL(CTRL_E_SINGULAR);
    rsf2csf(n, T, U, Z, Q);
    for (i = 0; i < n; ++i) d0[i] = Z[i + i * n];
    while (tri_dist_eye(n, Z) > 0.25 && s < 100) {
        tri_sqrtm(n, Z, R);
        ++s;
    }
    /* X = Z - I; S = sum_k w_k X (I + x_k X)^-1 (triangular solves) */
    for (i = 0; i < nn; ++i) {
        X[i] = Z[i];
        S[i] = cmk(0.0, 0.0);
    }
    for (i = 0; i < n; ++i) X[i + i * n].re -= 1.0;
    for (q = 0; q < 8; ++q) {
        double t = gx[q];
        /* (I + t X) Y = X, column by column, back substitution */
        for (j = 0; j < n; ++j) {
            for (i = j; i >= 0; --i) {
                ctrl_cplx v = X[i + j * n];
                for (k = i + 1; k <= j; ++k) v = csub(v, cscale(t, cmul(X[i + k * n], Y[k + j * n])));
                Y[i + j * n] = cdiv(v, cadd(cmk(1.0, 0.0), cscale(t, X[i + i * n])));
            }
            for (i = j + 1; i < n; ++i) Y[i + j * n] = cmk(0.0, 0.0);
        }
        for (i = 0; i < nn; ++i) S[i] = cadd(S[i], cscale(gw[q], Y[i]));
    }
    for (i = 0; i < nn; ++i) S[i] = cscale(ldexp(1.0, (int)s), S[i]);
    /* the diagonal directly from the eigenvalues */
    for (i = 0; i < n; ++i) S[i + i * n] = clog_(d0[i]);
    /* L = Re(Q S Q^H); W = S Q^H with S upper triangular:
     * W(i,j) = sum_{k>=i} S(i,k) conj(Q(j,k)) */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            ctrl_cplx v = cmk(0.0, 0.0);
            for (k = i; k < n; ++k) v = cadd(v, cmul(S[i + k * n], cconj(Q[j + k * n])));
            W[i + j * n] = v;
        }
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double v = 0.0;
            for (k = 0; k < n; ++k) {
                ctrl_cplx p = cmul(Q[i + k * n], W[k + j * n]);
                v += p.re;
            }
            L[i + j * n] = v;
        }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * d2c / d2d, zoh: the augmented matrix [A B; 0 I] with MATLAB's handling
 * of negative real poles
 * ==================================================================== */

static double norm1_(ctrl_int m, ctrl_int n, const double *A)
{
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i < m; ++i) s += fabs(A[i + j * m]);
        if (s > best) best = s;
    }
    return best;
}

/* Count (*k) and, if M != NULL, build the N-by-N matrix, N = n + k + m:
 *   [A + coupling   B]
 *   [0              I]
 * with one appended state per negative real eigenvalue of A.
 * *why = CTRL_DISC_POLE_Z0 with CTRL_E_ARG for a pole at z = 0. */
static int zoh_augment(double *M, ctrl_int *k, const double *A, const double *B, ctrl_int n,
                       ctrl_int m, int *why, ctrl_arena *ar)
{
    double *Ab, *S, *U, *wr, *wi, *t, tol;
    ctrl_lint ln = n, ilo = 0, ihi = 0, info = 0;
    ctrl_int i, j, p, na, N, cnt = 0;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *k = 0;
    if (n == 0) {
        if (M) {
            ctrl__mzero(m, m, M, m);
            for (i = 0; i < m; ++i) M[i + i * m] = 1.0;
        }
        return CTRL_OK;
    }
    ALLOC_D(Ab, n * n);
    ALLOC_D(S, n * n);
    ALLOC_D(U, n * n);
    ALLOC_D(wr, n);
    ALLOC_D(wi, n);
    ALLOC_D(t, n);
    memcpy(Ab, A, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dgebal)("S", &ln, Ab, &ln, &ilo, &ihi, t, &info CTRL_SL1);
    if (info != 0) FAIL(CTRL_E_LAPACK);
    memcpy(S, Ab, (size_t)(n * n) * sizeof(double));
    st = rschur(n, S, U, wr, wi, ar);
    if (st) FAIL(st);
    tol = 100.0 * DBL_EPSILON * (norm1_(n, n, A) > 1.0 ? norm1_(n, n, A) : 1.0);
    for (i = 0; i < n; ++i)
        if (hypot(wr[i], wi[i]) <= tol) {
            set_why(why, CTRL_DISC_POLE_Z0);
            FAIL(CTRL_E_ARG);
        }
    /* 1x1 blocks with a negative eigenvalue */
    for (p = 0; p < n; ++p) {
        int one = (p == n - 1 || S[(p + 1) + p * n] == 0.0) && (p == 0 || S[p + (p - 1) * n] == 0.0);
        if (one && S[p + p * n] < 0.0) ++cnt;
    }
    *k = cnt;
    if (!M) {
        ctrl_arena_release(ar, mark);
        return CTRL_OK;
    }
    na = n + cnt;
    N = na + m;
    ctrl__mzero(N, N, M, N);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) M[i + j * N] = A[i + j * n];
    for (j = 0; j < m; ++j)
        for (i = 0; i < n; ++i) M[i + (na + j) * N] = B[i + j * n];
    for (i = 0; i < m; ++i) M[(na + i) + (na + i) * N] = 1.0;
    j = n;
    for (p = 0; p < n; ++p) {
        int one = (p == n - 1 || S[(p + 1) + p * n] == 0.0) && (p == 0 || S[p + (p - 1) * n] == 0.0);
        double lam = S[p + p * n], d;
        if (!one || !(lam < 0.0)) continue;
        d = 10.0 * sqrt(DBL_EPSILON) * fabs(lam);
        M[j + j * N] = lam;
        /* balanced coordinates: x = D xb, D = diag(t) */
        for (i = 0; i < n; ++i) {
            double u = U[i + p * n];
            M[i + j * N] = d * t[i] * u;
            M[j + i * N] = -d * u / t[i];
        }
        ++j;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* explicit copy of a discrete model for the zoh rules */
static int explicit_of(ctrl_ss *x, const ctrl_ss *s, ctrl_arena *ar)
{
    return ctrl_ss_explicit(x, s, ar);
}

static int d2c_zoh(ctrl_ss *out, const ctrl_ss *s, int *why, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n, m = s->nu, p = s->ny, k, na, N, i, j;
    double *M, *L, Ts = s->Ts;
    size_t mark;
    int st;
    mark = ctrl_arena_mark(ar);
    st = explicit_of(&x, s, ar);
    if (st) FAIL(st);
    n = x.nx;
    st = zoh_augment(NULL, &k, x.A, x.B, n, m, why, ar);
    if (st) FAIL(st);
    na = n + k;
    N = na + m;
    st = ctrl_ss_alloc(out, na, p, m, 0.0, ar);
    if (st) FAIL(st);
    ALLOC_D(M, N * N);
    ALLOC_D(L, N * N);
    st = zoh_augment(M, &k, x.A, x.B, n, m, why, ar);
    if (st) FAIL(st);
    st = ctrl_logm(L, N, M, ar);
    if (st) FAIL(st == CTRL_E_SINGULAR ? (set_why(why, CTRL_DISC_POLE_Z0), CTRL_E_ARG) : st);
    for (j = 0; j < na; ++j)
        for (i = 0; i < na; ++i) out->A[i + j * na] = L[i + j * N] / Ts;
    for (j = 0; j < m; ++j)
        for (i = 0; i < na; ++i) out->B[i + j * na] = L[i + (na + j) * N] / Ts;
    ctrl__mzero(p, na, out->C, CTRL_LD(p));
    for (j = 0; j < n; ++j)
        for (i = 0; i < p; ++i) out->C[i + j * p] = x.C[i + j * p];
    memcpy(out->D, x.D, (size_t)(p * m) * sizeof(double));
    /* out lies above the scratch; keep both */
    return CTRL_OK;
}

static int d2d_zoh(ctrl_ss *out, const ctrl_ss *s, double Ts, int *why, ctrl_arena *ar)
{
    ctrl_ss x;
    ctrl_int n, m = s->nu, p = s->ny, k = 0, na, N, i, j;
    double *M, *F, *T2, r = Ts / s->Ts, q = floor(r + 0.5);
    int integer = (q >= 1.0 && fabs(r - q) <= 1e-9 * (r > 1.0 ? r : 1.0));
    size_t mark;
    int st;
    mark = ctrl_arena_mark(ar);
    st = explicit_of(&x, s, ar);
    if (st) FAIL(st);
    n = x.nx;
    if (!integer) {
        st = zoh_augment(NULL, &k, x.A, x.B, n, m, why, ar);
        if (st) FAIL(st);
    }
    na = n + k;
    N = na + m;
    st = ctrl_ss_alloc(out, na, p, m, Ts, ar);
    if (st) FAIL(st);
    ALLOC_D(M, N * N);
    ALLOC_D(F, N * N);
    ALLOC_D(T2, N * N);
    if (integer) {
        ctrl_int e = (ctrl_int)q, b;
        double *P = T2, *W;
        ALLOC_D(W, N * N);
        ctrl__mzero(N, N, M, N);
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) M[i + j * N] = x.A[i + j * n];
        for (j = 0; j < m; ++j)
            for (i = 0; i < n; ++i) M[i + (n + j) * N] = x.B[i + j * n];
        for (i = 0; i < m; ++i) M[(n + i) + (n + i) * N] = 1.0;
        /* F = M^e by binary powering */
        ctrl__mzero(N, N, F, N);
        for (i = 0; i < N; ++i) F[i + i * N] = 1.0;
        memcpy(P, M, (size_t)(N * N) * sizeof(double));
        for (b = e; b > 0; b >>= 1) {
            if (b & 1) {
                ctrl__gemm("N", "N", N, N, N, 1.0, F, N, P, N, 0.0, W, N);
                memcpy(F, W, (size_t)(N * N) * sizeof(double));
            }
            if (b > 1) {
                ctrl__gemm("N", "N", N, N, N, 1.0, P, N, P, N, 0.0, W, N);
                memcpy(P, W, (size_t)(N * N) * sizeof(double));
            }
        }
    } else {
        st = zoh_augment(M, &k, x.A, x.B, n, m, why, ar);
        if (st) FAIL(st);
        st = ctrl_logm(T2, N, M, ar);
        if (st) FAIL(st == CTRL_E_SINGULAR ? (set_why(why, CTRL_DISC_POLE_Z0), CTRL_E_ARG) : st);
        for (i = 0; i < N * N; ++i) T2[i] *= r;
        st = ctrl_expm(F, N, T2, ar);
        if (st) FAIL(st);
    }
    for (j = 0; j < na; ++j)
        for (i = 0; i < na; ++i) out->A[i + j * na] = F[i + j * N];
    for (j = 0; j < m; ++j)
        for (i = 0; i < na; ++i) out->B[i + j * na] = F[i + (na + j) * N];
    ctrl__mzero(p, na, out->C, CTRL_LD(p));
    for (j = 0; j < n; ++j)
        for (i = 0; i < p; ++i) out->C[i + j * p] = x.C[i + j * p];
    memcpy(out->D, x.D, (size_t)(p * m) * sizeof(double));
    return CTRL_OK;
}

/* ======================================================================
 * Tustin
 * ==================================================================== */

static double tustin_c(double Ts, double prewarp)
{
    return (prewarp > 0.0) ? prewarp / tan(prewarp * Ts / 2.0) : 2.0 / Ts;
}

/* d2c tustin, c = 2/Ts or w0/tan(w0 Ts/2):
 *   explicit:   Ac = c (I+A)\(A-I), Bc = c (I+A)\B, Cc = 2 C (I+A)^-1,
 *               Dc = D - C (I+A)\B
 *   descriptor: Ec = (E+A)/2, Ac = c (A-E)/2, Bc = c E (E+A)\B, Cc = C,
 *               Dc = D - C (E+A)\B
 * (MATLAB R2019b, element by element) */
static int d2c_tustin(ctrl_ss *out, const ctrl_ss *s, double prewarp, ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, i, j;
    double c = tustin_c(s->Ts, prewarp);
    double *P, *X, *Ct, *Pt;
    size_t mark;
    int st;
    st = s->E ? ctrl_ss_alloc_e(out, n, p, m, 0.0, 1, ar) : ctrl_ss_alloc(out, n, p, m, 0.0, ar);
    if (st) return st;
    memcpy(out->D, s->D, (size_t)(p * m) * sizeof(double));
    if (n == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    ALLOC_D(P, n * n);
    ALLOC_D(Pt, n * n);
    ALLOC_D(X, n * (n + m) + 1);
    ALLOC_D(Ct, n * p + 1);
    /* P = E + A, X = P \ [A - E, B] */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double e = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
            P[i + j * n] = e + s->A[i + j * n];
            X[i + j * n] = s->A[i + j * n] - e;
        }
    ctrl__mcopy(n, m, s->B, n, X + n * n, n);
    for (i = 0; i < n * n; ++i) Pt[i] = P[i];
    st = ctrl__solve(n, n + m, Pt, n, X, n, ar);
    if (st) FAIL(st);
    if (!s->E) {
        for (i = 0; i < n * n; ++i) out->A[i] = c * X[i];
        for (i = 0; i < n * m; ++i) out->B[i] = c * X[n * n + i];
        /* Cc = 2 C P^-1 = 2 (P' \ C')' */
        for (j = 0; j < n; ++j)
            for (i = 0; i < n; ++i) Pt[i + j * n] = P[j + i * n];
        for (j = 0; j < p; ++j)
            for (i = 0; i < n; ++i) Ct[i + j * n] = s->C[j + i * p];
        st = ctrl__solve(n, p, Pt, n, Ct, n, ar);
        if (st) FAIL(st);
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) out->C[i + j * p] = 2.0 * Ct[j + i * n];
    } else {
        for (i = 0; i < n * n; ++i) {
            out->E[i] = 0.5 * P[i];
            out->A[i] = 0.5 * c * (s->A[i] - s->E[i]);
        }
        if (m > 0) ctrl__gemm("N", "N", n, m, n, c, s->E, n, X + n * n, n, 0.0, out->B, n);
        memcpy(out->C, s->C, (size_t)(p * n) * sizeof(double));
    }
    if (p > 0 && m > 0) ctrl__gemm("N", "N", p, m, n, -1.0, s->C, p, X + n * n, n, 1.0, out->D, p);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* d2d tustin, rho = (c1 - c2)/(c1 + c2), k = sqrt(1 - rho^2):
 *   explicit:   P = I - rho A; Ad = P\(A - rho I), Bd = k P\B,
 *               Cd = k C P^-1, Dd = D + rho C P\B
 *   descriptor: Ed = E - rho A, Ad = A - rho E, Bd = k B,
 *               Cd = k C Ed^-1 E, Dd = D + rho C Ed\B
 * (MATLAB R2019b, element by element) */
static int d2d_tustin(ctrl_ss *out, const ctrl_ss *s, double Ts, double prewarp, ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, i, j;
    double c1 = tustin_c(s->Ts, prewarp), c2 = tustin_c(Ts, prewarp);
    double rho = (c1 - c2) / (c1 + c2), k = sqrt(1.0 - rho * rho);
    double *P, *X, *Ct, *Pt;
    size_t mark;
    int st;
    st = s->E ? ctrl_ss_alloc_e(out, n, p, m, Ts, 1, ar) : ctrl_ss_alloc(out, n, p, m, Ts, ar);
    if (st) return st;
    memcpy(out->D, s->D, (size_t)(p * m) * sizeof(double));
    if (n == 0) return CTRL_OK;
    mark = ctrl_arena_mark(ar);
    ALLOC_D(P, n * n);
    ALLOC_D(Pt, n * n);
    ALLOC_D(X, n * (n + m) + 1);
    ALLOC_D(Ct, n * p + 1);
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double e = s->E ? s->E[i + j * n] : (i == j ? 1.0 : 0.0);
            P[i + j * n] = e - rho * s->A[i + j * n];
            X[i + j * n] = s->A[i + j * n] - rho * e;
        }
    ctrl__mcopy(n, m, s->B, n, X + n * n, n);
    if (s->E) {
        memcpy(out->E, P, (size_t)(n * n) * sizeof(double));
        memcpy(out->A, X, (size_t)(n * n) * sizeof(double));
        for (i = 0; i < n * m; ++i) out->B[i] = k * s->B[i];
    }
    for (i = 0; i < n * n; ++i) Pt[i] = P[i];
    st = ctrl__solve(n, n + m, Pt, n, X, n, ar);
    if (st) FAIL(st);
    if (!s->E) {
        memcpy(out->A, X, (size_t)(n * n) * sizeof(double));
        for (i = 0; i < n * m; ++i) out->B[i] = k * X[n * n + i];
    }
    /* C P^-1 = (P' \ C')' */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) Pt[i + j * n] = P[j + i * n];
    for (j = 0; j < p; ++j)
        for (i = 0; i < n; ++i) Ct[i + j * n] = s->C[j + i * p];
    st = ctrl__solve(n, p, Pt, n, Ct, n, ar);
    if (st) FAIL(st);
    if (!s->E) {
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) out->C[i + j * p] = k * Ct[j + i * n];
    } else {
        /* Cd = k (C P^-1) E */
        for (j = 0; j < n; ++j)
            for (i = 0; i < p; ++i) {
                ctrl_int q;
                double v = 0.0;
                for (q = 0; q < n; ++q) v += Ct[q + i * n] * s->E[q + j * n];
                out->C[i + j * p] = k * v;
            }
    }
    if (p > 0 && m > 0) ctrl__gemm("N", "N", p, m, n, rho, s->C, p, X + n * n, n, 1.0, out->D, p);
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * public: ss d2c / d2d
 * ==================================================================== */

int ctrl_ss_d2c(ctrl_ss *out, const ctrl_ss *s, ctrl_c2d_method method, double prewarp,
                int *why, ctrl_arena *ar)
{
    set_why(why, 0);
    if (!(s->Ts > 0.0)) return CTRL_E_TS;
    if (method == CTRL_C2D_ZOH) return d2c_zoh(out, s, why, ar);
    if (method == CTRL_C2D_TUSTIN) return d2c_tustin(out, s, prewarp, ar);
    return CTRL_E_ARG;
}

int ctrl_ss_d2d(ctrl_ss *out, const ctrl_ss *s, double Ts, ctrl_c2d_method method,
                double prewarp, int *why, ctrl_arena *ar)
{
    set_why(why, 0);
    if (!(s->Ts > 0.0) || !(Ts > 0.0)) return CTRL_E_TS;
    if (method == CTRL_C2D_ZOH) return d2d_zoh(out, s, Ts, why, ar);
    if (method == CTRL_C2D_TUSTIN) return d2d_tustin(out, s, Ts, prewarp, ar);
    return CTRL_E_ARG;
}

/* ======================================================================
 * zpk: Tustin d2c / d2d (roots mapped) and the matched method
 * ==================================================================== */

/* c (v - 1)/(v + 1); *inf = 1 when v == -1 */
static ctrl_cplx ibilin(double c, ctrl_cplx v, int *inf)
{
    ctrl_cplx d = cmk(v.re + 1.0, v.im);
    *inf = (d.re == 0.0 && d.im == 0.0);
    if (*inf) return cmk(0.0, 0.0);
    return cscale(c, cdiv(cmk(v.re - 1.0, v.im), d));
}

int ctrl_zpk_d2c_tustin(ctrl_zpk *out, const ctrl_zpk *h, double prewarp, ctrl_arena *ar)
{
    /* z - zi = (1 + zi)(s - si)/(c - s); a root at z = -1 gives 2c/(c - s).
     * Excess poles (zeros at z = inf) become zeros at s = c. */
    ctrl_int ne = h->ny * h->nu, e, i, tz = 0, tp = 0, oz = 0, op = 0;
    ctrl_int *nz, *np;
    ctrl_cplx *z, *p;
    double *k, c;
    size_t mark;
    int st;
    if (!(h->Ts > 0.0)) return CTRL_E_TS;
    c = tustin_c(h->Ts, prewarp);
    for (e = 0; e < ne; ++e) {
        tz += h->nz[e] + h->np[e];
        tp += h->np[e] + h->nz[e];
    }
    mark = ctrl_arena_mark(ar);
    nz = ctrl_arena_ints(ar, ne + 1);
    np = ctrl_arena_ints(ar, ne + 1);
    z = ctrl_arena_cplx(ar, tz + 1);
    p = ctrl_arena_cplx(ar, tp + 1);
    k = ctrl_arena_doubles(ar, ne + 1);
    if (!nz || !np || !z || !p || !k) FAIL(CTRL_E_NOMEM);
    for (e = 0; e < ne; ++e) {
        const ctrl_cplx *ze = h->z + h->zoff[e], *pe = h->p + h->poff[e];
        ctrl_cplx g = cmk(h->k[e], 0.0);
        ctrl_int z0 = oz, p0 = op, d = 0;   /* d: power of (c - s) */
        int inf;
        for (i = 0; i < h->nz[e]; ++i) {
            ctrl_cplx v = ibilin(c, ze[i], &inf);
            if (inf) g = cscale(2.0 * c, g);
            else { z[oz++] = v; g = cmul(g, cmk(1.0 + ze[i].re, ze[i].im)); }
            --d;
        }
        for (i = 0; i < h->np[e]; ++i) {
            ctrl_cplx v = ibilin(c, pe[i], &inf);
            if (inf) g = cscale(1.0 / (2.0 * c), g);
            else { p[op++] = v; g = cdiv(g, cmk(1.0 + pe[i].re, pe[i].im)); }
            ++d;
        }
        /* (c - s)^d = (-1)^d (s - c)^d */
        for (i = 0; i < d; ++i) { z[oz++] = cmk(c, 0.0); g = cscale(-1.0, g); }
        for (i = 0; i < -d; ++i) { p[op++] = cmk(c, 0.0); g = cscale(-1.0, g); }
        nz[e] = oz - z0;
        np[e] = op - p0;
        k[e] = h->k[e] == 0.0 ? 0.0 : g.re;
        if (h->k[e] == 0.0) { oz = z0; op = p0; nz[e] = np[e] = 0; }
    }
    st = ctrl_zpk_create(out, h->ny, h->nu, nz, z, np, p, k, 0.0, ar);
    if (st) FAIL(st);
    return CTRL_OK;
}

int ctrl_zpk_d2d_tustin(ctrl_zpk *out, const ctrl_zpk *h, double Ts, double prewarp,
                        ctrl_arena *ar)
{
    ctrl_zpk hc;
    int st;
    if (!(h->Ts > 0.0) || !(Ts > 0.0)) return CTRL_E_TS;
    st = ctrl_zpk_d2c_tustin(&hc, h, prewarp, ar);
    if (st) return st;
    return ctrl_zpk_c2d_tustin(out, &hc, Ts, prewarp, ar);
}

/* matched: negative real roots of a discrete model must have even
 * multiplicity; pairs map to log|r|/Ts +- i pi/Ts. Writes the mapped
 * roots to dst (count *nd). Returns 0, or 1 if some negative real root
 * has odd multiplicity. */
static int map_log(ctrl_cplx *dst, ctrl_int *nd, const ctrl_cplx *src, ctrl_int ns, double Ts,
                   int *used)
{
    ctrl_int i, j, o = 0;
    for (i = 0; i < ns; ++i) used[i] = 0;
    for (i = 0; i < ns; ++i) {
        if (used[i]) continue;
        if (src[i].im == 0.0 && src[i].re < 0.0) {
            /* find a partner with the same value */
            ctrl_int mate = -1;
            for (j = i + 1; j < ns; ++j)
                if (!used[j] && src[j].im == 0.0 &&
                    fabs(src[j].re - src[i].re) <= 1e-8 * fabs(src[i].re)) {
                    mate = j;
                    break;
                }
            if (mate < 0) return 1;
            used[i] = used[mate] = 1;
            dst[o++] = cmk(log(-src[i].re) / Ts, M_PI_ / Ts);
            dst[o++] = cmk(log(-src[mate].re) / Ts, -M_PI_ / Ts);
            continue;
        }
        used[i] = 1;
        dst[o++] = cscale(1.0 / Ts, clog_(src[i]));
    }
    *nd = o;
    return 0;
}

int ctrl_zpk_d2c_matched(ctrl_zpk *out, const ctrl_zpk *h, int *why, ctrl_arena *ar)
{
    ctrl_int i, nzc = 0, npc = 0, nzin, npin;
    const ctrl_cplx *ze, *pe;
    ctrl_cplx *z, *p, hd, hc, s0, z0;
    double Ts = h->Ts, kc, tol = 1e3 * DBL_EPSILON;
    int *used, one = 0;
    size_t mark;
    int st;
    set_why(why, 0);
    if (!(Ts > 0.0)) return CTRL_E_TS;
    if (h->ny != 1 || h->nu != 1) {
        set_why(why, CTRL_DISC_SISO);
        return CTRL_E_ARG;
    }
    nzin = h->nz[0];
    npin = h->np[0];
    ze = h->z + h->zoff[0];
    pe = h->p + h->poff[0];
    for (i = 0; i < nzin; ++i)
        if (cabs_(ze[i]) <= tol) { set_why(why, CTRL_DISC_MATCH_Z0); return CTRL_E_ARG; }
    for (i = 0; i < npin; ++i)
        if (cabs_(pe[i]) <= tol) { set_why(why, CTRL_DISC_MATCH_Z0); return CTRL_E_ARG; }
    mark = ctrl_arena_mark(ar);
    z = ctrl_arena_cplx(ar, nzin + 1);
    p = ctrl_arena_cplx(ar, npin + 1);
    used = (int *)ctrl_arena_alloc(ar, (size_t)(nzin + npin + 1) * sizeof(int));
    if (!z || !p || !used) FAIL(CTRL_E_NOMEM);
    if (map_log(z, &nzc, ze, nzin, Ts, used)) { set_why(why, CTRL_DISC_MATCH_NEGZERO); FAIL(CTRL_E_ARG); }
    if (map_log(p, &npc, pe, npin, Ts, used)) { set_why(why, CTRL_DISC_MATCH_NEGPOLE); FAIL(CTRL_E_ARG); }
    /* gain: match at z = 1 (s = 0), or at s0 = 1e-3/Ts if a root is there */
    for (i = 0; i < nzin; ++i) if (cabs_(csub(ze[i], cmk(1.0, 0.0))) <= tol) one = 1;
    for (i = 0; i < npin; ++i) if (cabs_(csub(pe[i], cmk(1.0, 0.0))) <= tol) one = 1;
    s0 = cmk(one ? 1e-3 / Ts : 0.0, 0.0);
    z0 = cexp_(cscale(Ts, s0));
    hd = cmk(h->k[0], 0.0);
    for (i = 0; i < nzin; ++i) hd = cmul(hd, csub(z0, ze[i]));
    for (i = 0; i < npin; ++i) hd = cdiv(hd, csub(z0, pe[i]));
    hc = cmk(1.0, 0.0);
    for (i = 0; i < nzc; ++i) hc = cmul(hc, csub(s0, z[i]));
    for (i = 0; i < npc; ++i) hc = cdiv(hc, csub(s0, p[i]));
    kc = cdiv(hd, hc).re;
    st = ctrl_zpk_create(out, 1, 1, &nzc, z, &npc, p, &kc, 0.0, ar);
    if (st) FAIL(st);
    return CTRL_OK;
}

int ctrl_zpk_c2d_matched(ctrl_zpk *out, const ctrl_zpk *h, double Ts, int *why,
                         ctrl_arena *ar)
{
    ctrl_int i, nzin, npin, nzd, npd, extra;
    const ctrl_cplx *ze, *pe;
    ctrl_cplx *z, *p, hd, hc, s0, z0;
    double kd, tol = 1e3 * DBL_EPSILON;
    int one = 0;
    size_t mark;
    int st;
    set_why(why, 0);
    if (h->Ts != 0.0 || !(Ts > 0.0)) return CTRL_E_TS;
    if (h->ny != 1 || h->nu != 1) {
        set_why(why, CTRL_DISC_SISO);
        return CTRL_E_ARG;
    }
    nzin = h->nz[0];
    npin = h->np[0];
    ze = h->z + h->zoff[0];
    pe = h->p + h->poff[0];
    extra = npin - nzin - 1;
    if (extra < 0) extra = 0;
    mark = ctrl_arena_mark(ar);
    z = ctrl_arena_cplx(ar, nzin + extra + 1);
    p = ctrl_arena_cplx(ar, npin + 1);
    if (!z || !p) FAIL(CTRL_E_NOMEM);
    for (i = 0; i < nzin; ++i) z[i] = cexp_(cscale(Ts, ze[i]));
    for (i = 0; i < extra; ++i) z[nzin + i] = cmk(-1.0, 0.0);
    for (i = 0; i < npin; ++i) p[i] = cexp_(cscale(Ts, pe[i]));
    /* conjugate pairs must stay exact conjugates */
    for (i = 0; i < nzin; ++i) if (ze[i].im == 0.0) z[i].im = 0.0;
    for (i = 0; i < npin; ++i) if (pe[i].im == 0.0) p[i].im = 0.0;
    nzd = nzin + extra;
    npd = npin;
    for (i = 0; i < nzin; ++i) if (cabs_(ze[i]) <= tol) one = 1;
    for (i = 0; i < npin; ++i) if (cabs_(pe[i]) <= tol) one = 1;
    s0 = cmk(one ? 1e-3 / Ts : 0.0, 0.0);
    z0 = cexp_(cscale(Ts, s0));
    hc = cmk(h->k[0], 0.0);
    for (i = 0; i < nzin; ++i) hc = cmul(hc, csub(s0, ze[i]));
    for (i = 0; i < npin; ++i) hc = cdiv(hc, csub(s0, pe[i]));
    hd = cmk(1.0, 0.0);
    for (i = 0; i < nzd; ++i) hd = cmul(hd, csub(z0, z[i]));
    for (i = 0; i < npd; ++i) hd = cdiv(hd, csub(z0, p[i]));
    kd = cdiv(hc, hd).re;
    st = ctrl_zpk_create(out, 1, 1, &nzd, z, &npd, p, &kd, Ts, ar);
    if (st) FAIL(st);
    return CTRL_OK;
}
