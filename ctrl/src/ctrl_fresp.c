/*
 * ctrl_fresp.c - frequency response kernel of state-space models.
 *
 *   H(s) = D + C (s E - A)^-1 B   (E = I for explicit models)
 *
 * The model is reduced once by orthogonal transformations: explicit
 * models to Q' A Q upper Hessenberg (Householder reflections, as LAPACK's
 * dgehd2), descriptor models to Q' A Z upper Hessenberg with Q' E Z upper
 * triangular (QR of E, then Givens rotations as LAPACK's dgghrd). Each
 * point s then costs one LU factorization of the upper Hessenberg matrix
 * s E - A with partial pivoting (O(n^2) instead of O(n^3)). There are no
 * BLAS or LAPACK calls (their per-call overhead dominates for the small
 * models of control design), so the results are the same on every
 * platform.
 */
#include <math.h>
#include <string.h>
#include "ctrl_internal.h"

/* |re| + |im| (LAPACK's pivot measure) */
static double cabs1(ctrl_cplx a)
{
    return fabs(a.re) + fabs(a.im);
}

/* 1 / b (b != 0): one division in the safe range, Smith's scaling
 * outside it */
static ctrl_cplx zrecip(ctrl_cplx b)
{
    ctrl_cplx r;
    double m = fabs(b.re) + fabs(b.im);
    if (m > 1e-150 && m < 1e150) {
        double d = 1.0 / (b.re * b.re + b.im * b.im);
        r.re = b.re * d;
        r.im = -b.im * d;
    } else if (fabs(b.re) >= fabs(b.im)) {
        double t = b.im / b.re, d = 1.0 / (b.re + b.im * t);
        r.re = d;
        r.im = -t * d;
    } else {
        double t = b.re / b.im, d = 1.0 / (b.re * t + b.im);
        r.re = t * d;
        r.im = -d;
    }
    return r;
}

/* Householder reflector (LAPACK dlarfg) on x(0:m-1): on exit x(0) = beta,
 * x(1:m-1) = v(1:m-1) (v(0) = 1); returns tau (0: identity) */
static double house(double *x, ctrl_int m)
{
    double alpha, xnorm, beta, scale = 0.0, ssq = 0.0, tau, r;
    ctrl_int i;
    if (m <= 1) return 0.0;
    for (i = 1; i < m; ++i) {
        double t = fabs(x[i]);
        if (t > scale) scale = t;
    }
    if (scale == 0.0) return 0.0;
    for (i = 1; i < m; ++i) {
        double t = x[i] / scale;
        ssq += t * t;
    }
    xnorm = scale * sqrt(ssq);
    alpha = x[0];
    beta = hypot(alpha, xnorm);
    if (!signbit(alpha)) beta = -beta;
    tau = (beta - alpha) / beta;
    r = 1.0 / (alpha - beta);
    for (i = 1; i < m; ++i) x[i] *= r;
    x[0] = beta;
    return tau;
}

/* rows r0..r0+m-1 of the nc columns X(:, 0:nc-1) (leading dimension ld)
 * times (I - tau v v'), v(0) = 1, v(1:m-1) = v1 */
static void refl_left(double *X, ctrl_int ld, ctrl_int r0, ctrl_int m, ctrl_int nc,
                      const double *v1, double tau)
{
    ctrl_int i, j;
    if (tau == 0.0) return;
    for (j = 0; j < nc; ++j) {
        double *x = X + r0 + j * ld, w = x[0];
        for (i = 1; i < m; ++i) w += v1[i - 1] * x[i];
        w *= tau;
        x[0] -= w;
        for (i = 1; i < m; ++i) x[i] -= v1[i - 1] * w;
    }
}

/* columns c0..c0+m-1 of the rows 0..nr-1 of X (leading dimension ld)
 * times (I - tau v v'); wk: nr doubles */
static void refl_right(double *X, ctrl_int ld, ctrl_int c0, ctrl_int m, ctrl_int nr,
                       const double *v1, double tau, double *wk)
{
    ctrl_int i, j;
    if (tau == 0.0) return;
    for (i = 0; i < nr; ++i) wk[i] = X[i + c0 * ld];
    for (j = 1; j < m; ++j) {
        const double *x = X + (c0 + j) * ld;
        double v = v1[j - 1];
        for (i = 0; i < nr; ++i) wk[i] += x[i] * v;
    }
    for (i = 0; i < nr; ++i) wk[i] *= tau;
    for (i = 0; i < nr; ++i) X[i + c0 * ld] -= wk[i];
    for (j = 1; j < m; ++j) {
        double *x = X + (c0 + j) * ld, v = v1[j - 1];
        for (i = 0; i < nr; ++i) x[i] -= wk[i] * v;
    }
}

/* plane rotation (LAPACK dlartg): [c s; -s c] [f; g] = [r; 0] */
static void givens(double f, double g, double *c, double *s, double *r)
{
    if (g == 0.0) {
        *c = 1.0; *s = 0.0; *r = f;
    } else if (f == 0.0) {
        *c = 0.0; *s = g > 0.0 ? 1.0 : -1.0; *r = fabs(g);
    } else {
        double d = hypot(f, g), rr = f > 0.0 ? d : -d;
        *c = fabs(f) / d;
        *s = g / rr;
        *r = rr;
    }
}

/* x' = c x + s y, y' = c y - s x on n elements with strides */
static void rot(ctrl_int n, double *x, ctrl_int ix, double *y, ctrl_int iy, double c, double s)
{
    ctrl_int k;
    for (k = 0; k < n; ++k) {
        double a = x[k * ix], b = y[k * iy];
        x[k * ix] = c * a + s * b;
        y[k * iy] = c * b - s * a;
    }
}

int ctrl__frk_init(ctrl__frk *f, const ctrl_ss *a, ctrl_arena *ar)
{
    ctrl_int n = a->nx, ny = a->ny, nu = a->nu, k, j, i;
    memset(f, 0, sizeof *f);
    f->n = n; f->ny = ny; f->nu = nu;
    f->D = a->D;
    if (n == 0 || ny == 0 || nu == 0) return CTRL_OK;
    f->A = ctrl_arena_doubles(ar, n * n);
    f->B = ctrl_arena_doubles(ar, n * nu);
    f->C = ctrl_arena_doubles(ar, ny * n);
    f->M = ctrl_arena_cplx(ar, n * n);
    f->X = ctrl_arena_cplx(ar, n * nu);
    f->R = ctrl_arena_cplx(ar, n);
    f->wk = ctrl_arena_doubles(ar, n > ny ? n : ny);
    if (a->E) f->E = ctrl_arena_doubles(ar, n * n);
    if (!f->A || !f->B || !f->C || !f->M || !f->X || !f->R || !f->wk || (a->E && !f->E))
        return CTRL_E_NOMEM;
    memcpy(f->A, a->A, (size_t)(n * n) * sizeof(double));
    memcpy(f->B, a->B, (size_t)(n * nu) * sizeof(double));
    memcpy(f->C, a->C, (size_t)(ny * n) * sizeof(double));
    if (!a->E) {
        /* Q' A Q upper Hessenberg (dgehd2), B <- Q' B, C <- C Q */
        double *A = f->A;
        for (k = 0; k + 2 < n; ++k) {
            double *x = A + (k + 1) + k * n, tau, beta;
            tau = house(x, n - k - 1);
            if (tau == 0.0) continue;
            beta = x[0];
            x[0] = 1.0;
            refl_right(A, n, k + 1, n - k - 1, n, x + 1, tau, f->wk);
            refl_left(A + (k + 1) * n, n, k + 1, n - k - 1, n - k - 1, x + 1, tau);
            refl_left(f->B, n, k + 1, n - k - 1, nu, x + 1, tau);
            refl_right(f->C, ny, k + 1, n - k - 1, ny, x + 1, tau, f->wk);
            x[0] = beta;
            for (i = 1; i < n - k - 1; ++i) x[i] = 0.0;
        }
        return CTRL_OK;
    }
    {
        /* descriptor: E = Q0 R (Householder), A <- Q0' A, B <- Q0' B;
         * then Givens rotations (dgghrd) to Q' A Z Hessenberg, Q' E Z
         * triangular, B <- Q' B, C <- C Z */
        double *A = f->A, *E = f->E, *B = f->B, *C = f->C;
        memcpy(E, a->E, (size_t)(n * n) * sizeof(double));
        for (k = 0; k + 1 < n; ++k) {
            double *x = E + k + k * n, tau, beta;
            tau = house(x, n - k);
            if (tau == 0.0) continue;
            beta = x[0];
            x[0] = 1.0;
            refl_left(E + (k + 1) * n, n, k, n - k, n - k - 1, x + 1, tau);
            refl_left(A, n, k, n - k, n, x + 1, tau);
            refl_left(B, n, k, n - k, nu, x + 1, tau);
            x[0] = beta;
            for (i = 1; i < n - k; ++i) x[i] = 0.0;
        }
        for (j = 0; j + 2 < n; ++j)
            for (i = n - 1; i >= j + 2; --i) {
                double c, s, r;
                /* rows i-1, i: zero A(i, j) */
                givens(A[(i - 1) + j * n], A[i + j * n], &c, &s, &r);
                A[(i - 1) + j * n] = r;
                A[i + j * n] = 0.0;
                rot(n - j - 1, A + (i - 1) + (j + 1) * n, n, A + i + (j + 1) * n, n, c, s);
                rot(n - i + 1, E + (i - 1) + (i - 1) * n, n, E + i + (i - 1) * n, n, c, s);
                rot(nu, B + (i - 1), n, B + i, n, c, s);
                /* columns i, i-1: zero E(i, i-1) */
                givens(E[i + i * n], E[i + (i - 1) * n], &c, &s, &r);
                E[i + i * n] = r;
                E[i + (i - 1) * n] = 0.0;
                rot(n, A + i * n, 1, A + (i - 1) * n, 1, c, s);
                rot(i, E + i * n, 1, E + (i - 1) * n, 1, c, s);
                rot(ny, C + i * ny, 1, C + (i - 1) * ny, 1, c, s);
            }
        return CTRL_OK;
    }
}

int ctrl__frk_eval(ctrl_cplx *H, ctrl__frk *f, ctrl_cplx s)
{
    ctrl_int n = f->n, ny = f->ny, nu = f->nu, i, j, k, r;
    ctrl_cplx *M = f->M, *X = f->X, *R = f->R;
    const double *A = f->A, *E = f->E;
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            H[i + j * ny].re = f->D[i + j * ny];
            H[i + j * ny].im = 0.0;
        }
    if (n == 0 || nu == 0 || ny == 0) return CTRL_OK;
    /* M = s E - A on and above the subdiagonal */
    if (E) {
        for (j = 0; j < n; ++j) {
            ctrl_int ie = j + 1 < n ? j + 1 : n - 1;
            for (i = 0; i <= ie; ++i) {
                double e = E[i + j * n];
                M[i + j * n].re = s.re * e - A[i + j * n];
                M[i + j * n].im = s.im * e;
            }
        }
    } else {
        for (j = 0; j < n; ++j) {
            ctrl_int ie = j + 1 < n ? j + 1 : n - 1;
            for (i = 0; i <= ie; ++i) {
                M[i + j * n].re = -A[i + j * n];
                M[i + j * n].im = 0.0;
            }
            M[j + j * n].re = s.re - A[j + j * n];
            M[j + j * n].im = s.im;
        }
    }
    for (j = 0; j < nu; ++j)
        for (i = 0; i < n; ++i) {
            X[i + j * n].re = f->B[i + j * n];
            X[i + j * n].im = 0.0;
        }
    /* LU with partial pivoting of the Hessenberg M, applied to X;
     * R(k) = 1 / U(k, k) */
    for (k = 0; k < n; ++k) {
        ctrl_cplx *mk = M + k + k * n, l, q;
        if (k + 1 < n && cabs1(mk[1]) > cabs1(mk[0])) {
            for (j = k; j < n; ++j) {
                ctrl_cplx t = M[k + j * n];
                M[k + j * n] = M[(k + 1) + j * n];
                M[(k + 1) + j * n] = t;
            }
            for (r = 0; r < nu; ++r) {
                ctrl_cplx t = X[k + r * n];
                X[k + r * n] = X[(k + 1) + r * n];
                X[(k + 1) + r * n] = t;
            }
        }
        if (mk[0].re == 0.0 && mk[0].im == 0.0) {
            for (i = 0; i < ny * nu; ++i) { H[i].re = HUGE_VAL; H[i].im = 0.0; }
            return CTRL_E_SINGULAR;
        }
        q = R[k] = zrecip(mk[0]);
        if (k + 1 == n) break;
        l.re = mk[1].re * q.re - mk[1].im * q.im;
        l.im = mk[1].re * q.im + mk[1].im * q.re;
        if (l.re == 0.0 && l.im == 0.0) continue;
        for (j = k + 1; j < n; ++j) {
            ctrl_cplx u = M[k + j * n], *m = M + (k + 1) + j * n;
            m->re -= l.re * u.re - l.im * u.im;
            m->im -= l.re * u.im + l.im * u.re;
        }
        for (r = 0; r < nu; ++r) {
            ctrl_cplx u = X[k + r * n], *x = X + (k + 1) + r * n;
            x->re -= l.re * u.re - l.im * u.im;
            x->im -= l.re * u.im + l.im * u.re;
        }
    }
    /* back substitution (column oriented) */
    for (r = 0; r < nu; ++r) {
        ctrl_cplx *x = X + r * n;
        for (k = n - 1; k >= 0; --k) {
            const ctrl_cplx *u = M + k * n;
            ctrl_cplx t;
            if (x[k].re == 0.0 && x[k].im == 0.0) continue;
            t.re = x[k].re * R[k].re - x[k].im * R[k].im;
            t.im = x[k].re * R[k].im + x[k].im * R[k].re;
            x[k] = t;
            for (i = 0; i < k; ++i) {
                x[i].re -= t.re * u[i].re - t.im * u[i].im;
                x[i].im -= t.re * u[i].im + t.im * u[i].re;
            }
        }
    }
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) {
            double hr = H[i + j * ny].re, hi = H[i + j * ny].im;
            const ctrl_cplx *x = X + j * n;
            for (k = 0; k < n; ++k) {
                double c = f->C[i + k * ny];
                hr += c * x[k].re;
                hi += c * x[k].im;
            }
            H[i + j * ny].re = hr;
            H[i + j * ny].im = hi;
        }
    return CTRL_OK;
}

int ctrl__zsolve_small(ctrl_int n, ctrl_int nrhs, ctrl_cplx *A, ctrl_int lda,
                       ctrl_cplx *B, ctrl_int ldb)
{
    /* dense LU with partial pivoting (first largest |re| + |im|), then
     * forward and back substitution; reciprocal pivots kept on the
     * diagonal */
    ctrl_int i, j, k, r, p;
    for (k = 0; k < n; ++k) {
        double best = cabs1(A[k + k * lda]);
        ctrl_cplx q;
        p = k;
        for (i = k + 1; i < n; ++i) {
            double t = cabs1(A[i + k * lda]);
            if (t > best) { best = t; p = i; }
        }
        if (best == 0.0) return CTRL_E_SINGULAR;
        if (p != k) {
            for (j = 0; j < n; ++j) {
                ctrl_cplx t = A[k + j * lda];
                A[k + j * lda] = A[p + j * lda];
                A[p + j * lda] = t;
            }
            for (r = 0; r < nrhs; ++r) {
                ctrl_cplx t = B[k + r * ldb];
                B[k + r * ldb] = B[p + r * ldb];
                B[p + r * ldb] = t;
            }
        }
        q = zrecip(A[k + k * lda]);
        A[k + k * lda] = q;
        for (i = k + 1; i < n; ++i) {
            ctrl_cplx a = A[i + k * lda], l;
            if (a.re == 0.0 && a.im == 0.0) continue;
            l.re = a.re * q.re - a.im * q.im;
            l.im = a.re * q.im + a.im * q.re;
            for (j = k + 1; j < n; ++j) {
                ctrl_cplx u = A[k + j * lda], *m = A + i + j * lda;
                m->re -= l.re * u.re - l.im * u.im;
                m->im -= l.re * u.im + l.im * u.re;
            }
            for (r = 0; r < nrhs; ++r) {
                ctrl_cplx u = B[k + r * ldb], *x = B + i + r * ldb;
                x->re -= l.re * u.re - l.im * u.im;
                x->im -= l.re * u.im + l.im * u.re;
            }
        }
    }
    for (r = 0; r < nrhs; ++r) {
        ctrl_cplx *x = B + r * ldb;
        for (k = n - 1; k >= 0; --k) {
            const ctrl_cplx *u = A + k * lda;
            ctrl_cplx t;
            if (x[k].re == 0.0 && x[k].im == 0.0) continue;
            t.re = x[k].re * u[k].re - x[k].im * u[k].im;
            t.im = x[k].re * u[k].im + x[k].im * u[k].re;
            x[k] = t;
            for (i = 0; i < k; ++i) {
                x[i].re -= t.re * u[i].re - t.im * u[i].im;
                x[i].im -= t.re * u[i].im + t.im * u[i].re;
            }
        }
    }
    return CTRL_OK;
}
