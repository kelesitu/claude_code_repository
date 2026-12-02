/*
 * ctrl_zeros.c - invariant zeros (tzero) and damping (damp).
 *
 * tzero: Emami-Naeini & Van Dooren (Automatica 18, 1982). The system pencil
 *   [A - lambda I, B; C, D] is reduced with orthogonal transformations
 *   (SVD rank decisions) to one with D of full row rank, then the dual
 *   (transposed) system is reduced the same way, which leaves D square and
 *   invertible (its size is the normal rank of the transfer matrix). A
 *   final column compression of [C D] gives a square pencil whose finite
 *   generalized eigenvalues are the invariant zeros.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

/* working system: A n-by-n, B n-by-m, C p-by-n, D p-by-m (column-major,
 * leading dimension = row count) */
typedef struct {
    ctrl_int n, m, p;
    double *A, *B, *C, *D;
} zsys;

static int zsys_alloc(zsys *s, ctrl_int n, ctrl_int m, ctrl_int p, ctrl_arena *ar)
{
    s->n = n; s->m = m; s->p = p;
    s->A = ctrl_arena_doubles(ar, n * n + 1);
    s->B = ctrl_arena_doubles(ar, n * m + 1);
    s->C = ctrl_arena_doubles(ar, p * n + 1);
    s->D = ctrl_arena_doubles(ar, p * m + 1);
    return (s->A && s->B && s->C && s->D) ? CTRL_OK : CTRL_E_NOMEM;
}

/* SVD X = U S V' of an r-by-c matrix (copied). U r-by-r and/or Vt c-by-c
 * (full) when non-NULL; returns the number of singular values > tol. */
static int svd_rank(ctrl_int r, ctrl_int c, const double *X, double tol, double *U,
                    double *Vt, ctrl_int *rank, ctrl_arena *ar)
{
    ctrl_lint lr = r, lc = c, ldu = r > 0 ? r : 1, ldv = c > 0 ? c : 1, lwork, info = 0;
    ctrl_int k, ns = r < c ? r : c;
    double *W, *S, *work, dummy = 0.0;
    size_t mark = ctrl_arena_mark(ar);
    *rank = 0;
    if (r == 0 || c == 0) {
        if (U) { ctrl__mzero(r, r, U, r); for (k = 0; k < r; ++k) U[k + k * r] = 1.0; }
        if (Vt) { ctrl__mzero(c, c, Vt, c); for (k = 0; k < c; ++k) Vt[k + k * c] = 1.0; }
        return CTRL_OK;
    }
    lwork = 5 * (r + c) + 64 + (r > c ? r : c) * 4;
    W = ctrl_arena_doubles(ar, r * c);
    S = ctrl_arena_doubles(ar, ns);
    work = ctrl_arena_doubles(ar, lwork);
    if (!W || !S || !work) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memcpy(W, X, (size_t)(r * c) * sizeof(double));
    CTRL_F77(dgesvd)(U ? "A" : "N", Vt ? "A" : "N", &lr, &lc, W, &lr, S,
                     U ? U : &dummy, &ldu, Vt ? Vt : &dummy, &ldv, work, &lwork, &info CTRL_SL2);
    if (info != 0) { ctrl_arena_release(ar, mark); return CTRL_E_LAPACK; }
    for (k = 0; k < ns; ++k) if (S[k] > tol) ++*rank;
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* Reduce s in place (new arrays from the arena) until D has full row rank,
 * keeping the finite invariant zeros. */
static int reduce(zsys *s, double tol, ctrl_arena *ar)
{
    for (;;) {
        ctrl_int n = s->n, m = s->m, p = s->p, rho, mu, q, i, j, nn, pz;
        double *U, *Vt, *T, *W;
        zsys t;
        if (p == 0) return CTRL_OK;
        /* row compression of D: W D = [0; Dhat] */
        U = ctrl_arena_doubles(ar, p * p);
        W = ctrl_arena_doubles(ar, p * p);
        if (!U || !W) return CTRL_E_NOMEM;
        CTRL_TRY(svd_rank(p, m, s->D, tol, U, NULL, &rho, ar));
        pz = p - rho;
        for (j = 0; j < p; ++j)                  /* W = [U(:,rho:) U(:,:rho)]' */
            for (i = 0; i < p; ++i) {
                ctrl_int col = i < pz ? rho + i : i - pz;
                W[i + j * p] = U[j + col * p];
            }
        T = ctrl_arena_doubles(ar, p * (n > m ? n : m) + 1);
        if (!T) return CTRL_E_NOMEM;
        if (n > 0) {
            ctrl__gemm("N", "N", p, n, p, 1.0, W, p, s->C, p, 0.0, T, p);
            memcpy(s->C, T, (size_t)(p * n) * sizeof(double));
        }
        if (m > 0) {
            ctrl__gemm("N", "N", p, m, p, 1.0, W, p, s->D, p, 0.0, T, p);
            memcpy(s->D, T, (size_t)(p * m) * sizeof(double));
            for (j = 0; j < m; ++j) for (i = 0; i < pz; ++i) s->D[i + j * p] = 0.0;
        }
        if (rho == p) return CTRL_OK;
        /* column compression of C1 = C(0:pz-1, :): C1 V = [0, Ctilde] */
        mu = 0;
        Vt = NULL;
        if (n > 0) {
            double *C1 = ctrl_arena_doubles(ar, pz * n);
            Vt = ctrl_arena_doubles(ar, n * n);
            if (!C1 || !Vt) return CTRL_E_NOMEM;
            ctrl__mcopy(pz, n, s->C, p, C1, pz);
            CTRL_TRY(svd_rank(pz, n, C1, tol, NULL, Vt, &mu, ar));
        }
        if (mu == 0) {
            /* the first pz outputs are identically zero: drop them */
            CTRL_TRY(zsys_alloc(&t, n, m, rho, ar));
            memcpy(t.A, s->A, (size_t)(n * n) * sizeof(double));
            memcpy(t.B, s->B, (size_t)(n * m) * sizeof(double));
            ctrl__mcopy(rho, n, s->C + pz, p, t.C, rho);
            ctrl__mcopy(rho, m, s->D + pz, p, t.D, rho);
            *s = t;
            return CTRL_OK;
        }
        {
            /* V = [V1(:, mu:) V1(:, :mu)]; V1 = Vt' */
            double *V = ctrl_arena_doubles(ar, n * n), *AV, *VAV, *VB, *CV;
            if (!V) return CTRL_E_NOMEM;
            for (j = 0; j < n; ++j) {
                ctrl_int col = j < n - mu ? mu + j : j - (n - mu);
                for (i = 0; i < n; ++i) V[i + j * n] = Vt[col + i * n];
            }
            AV = ctrl_arena_doubles(ar, n * n);
            VAV = ctrl_arena_doubles(ar, n * n);
            VB = ctrl_arena_doubles(ar, n * m + 1);
            CV = ctrl_arena_doubles(ar, p * n);
            if (!AV || !VAV || !VB || !CV) return CTRL_E_NOMEM;
            ctrl__gemm("N", "N", n, n, n, 1.0, s->A, n, V, n, 0.0, AV, n);
            ctrl__gemm("T", "N", n, n, n, 1.0, V, n, AV, n, 0.0, VAV, n);
            if (m > 0) ctrl__gemm("T", "N", n, m, n, 1.0, V, n, s->B, n, 0.0, VB, n);
            ctrl__gemm("N", "N", p, n, n, 1.0, s->C, p, V, n, 0.0, CV, p);
            nn = n - mu;
            q = mu + rho;
            CTRL_TRY(zsys_alloc(&t, nn, m, q, ar));
            ctrl__mcopy(nn, nn, VAV, n, t.A, nn);
            if (m > 0) ctrl__mcopy(nn, m, VB, n, t.B, nn);
            /* C = [A21; C21], D = [B2; Dhat] */
            ctrl__mcopy(mu, nn, VAV + nn, n, t.C, q);
            ctrl__mcopy(rho, nn, CV + pz, p, t.C + mu, q);
            if (m > 0) {
                ctrl__mcopy(mu, m, VB + nn, n, t.D, q);
                ctrl__mcopy(rho, m, s->D + pz, p, t.D + mu, q);
            }
            *s = t;
        }
    }
}

static void zsys_dual(zsys *d, const zsys *s, ctrl_arena *ar, int *st)
{
    ctrl_int i, j;
    *st = zsys_alloc(d, s->n, s->p, s->m, ar);
    if (*st) return;
    for (j = 0; j < s->n; ++j)
        for (i = 0; i < s->n; ++i) d->A[i + j * s->n] = s->A[j + i * s->n];
    for (j = 0; j < s->p; ++j)                 /* B_d = C' (n-by-p) */
        for (i = 0; i < s->n; ++i) d->B[i + j * s->n] = s->C[j + i * s->p];
    for (j = 0; j < s->n; ++j)                 /* C_d = B' (m-by-n) */
        for (i = 0; i < s->m; ++i) d->C[i + j * s->m] = s->B[j + i * s->n];
    for (j = 0; j < s->p; ++j)                 /* D_d = D' (m-by-p) */
        for (i = 0; i < s->m; ++i) d->D[i + j * s->m] = s->D[j + i * s->p];
}

int ctrl_ss_tzero(ctrl_cplx *z, ctrl_int *nz, ctrl_int *nrank, const ctrl_ss *s,
                  ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, i, j, nf, nu;
    zsys w, d;
    double nrm = 0.0, tol;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *nz = 0;
    if (nrank) *nrank = 0;
    if (s->E) {
        /* descriptor: invertible E -> explicit; otherwise the square pencil */
        ctrl_ss x;
        double *W, *AB;
        int ok;
        W = ctrl_arena_doubles(ar, n * n + 1);
        AB = ctrl_arena_doubles(ar, n * (n + m) + 1);
        if (!W || !AB) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
        memcpy(W, s->E, (size_t)(n * n) * sizeof(double));
        ctrl__mcopy(n, n, s->A, n, AB, n);
        if (m > 0) ctrl__mcopy(n, m, s->B, n, AB + n * n, n);
        ok = n == 0 || ctrl__solve(n, n + m, W, n, AB, n, ar) == CTRL_OK;
        if (ok) {
            /* keep E\A only if E is well conditioned enough to be trusted */
            x = *s;
            x.A = AB; x.B = AB + n * n; x.E = NULL;
            st = ctrl_ss_tzero(z, nz, nrank, &x, ar);
            ctrl_arena_release(ar, mark);
            return st;
        }
        if (p != m) { ctrl_arena_release(ar, mark); return CTRL_E_NOTIMPL; }
        {
            ctrl_int N = n + p;
            double *M = ctrl_arena_doubles(ar, N * N), *Nm = ctrl_arena_doubles(ar, N * N);
            if (!M || !Nm) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
            ctrl__mzero(N, N, M, N);
            ctrl__mzero(N, N, Nm, N);
            ctrl__mcopy(n, n, s->A, n, M, N);
            ctrl__mcopy(n, m, s->B, n, M + n * N, N);
            ctrl__mcopy(p, n, s->C, p, M + n, N);
            ctrl__mcopy(p, m, s->D, p, M + n + n * N, N);
            ctrl__mcopy(n, n, s->E, n, Nm, N);
            st = ctrl__eig_pencil_finite(M, Nm, N, z, nz, ar);
            if (nrank) *nrank = p;
            ctrl_arena_release(ar, mark);
            return st;
        }
    }
    st = zsys_alloc(&w, n, m, p, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    memcpy(w.A, s->A, (size_t)(n * n) * sizeof(double));
    memcpy(w.B, s->B, (size_t)(n * m) * sizeof(double));
    memcpy(w.C, s->C, (size_t)(p * n) * sizeof(double));
    memcpy(w.D, s->D, (size_t)(p * m) * sizeof(double));
    for (i = 0; i < n * n; ++i) nrm += w.A[i] * w.A[i];
    for (i = 0; i < n * m; ++i) nrm += w.B[i] * w.B[i];
    for (i = 0; i < p * n; ++i) nrm += w.C[i] * w.C[i];
    for (i = 0; i < p * m; ++i) nrm += w.D[i] * w.D[i];
    nrm = sqrt(nrm);
    tol = (double)((n + p) > (n + m) ? (n + p) : (n + m)) * DBL_EPSILON * (nrm > 0.0 ? nrm : 1.0);
    st = reduce(&w, tol, ar);
    if (!st) zsys_dual(&d, &w, ar, &st);
    if (!st) st = reduce(&d, tol, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    /* d is the dual of the final system: D_f = d.D' (nu-by-nu) */
    nf = d.n;
    nu = d.p;
    if (nrank) *nrank = nu;
    if (d.m != nu) { ctrl_arena_release(ar, mark); return CTRL_E_NOTIMPL; }
    if (nf == 0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    {
        /* final system Af = d.A', Bf = d.C', Cf = d.B', Df = d.D'.
         * [Cf Df] V = [0 Dt]; zeros = eig of the first nf columns of
         * ([Af Bf] V, [I 0] V). */
        ctrl_int N = nf + nu;
        double *CD = ctrl_arena_doubles(ar, nu * N + 1), *Vt = ctrl_arena_doubles(ar, N * N);
        double *V = ctrl_arena_doubles(ar, N * N), *AB = ctrl_arena_doubles(ar, nf * N);
        double *IZ = ctrl_arena_doubles(ar, nf * N), *Ab = ctrl_arena_doubles(ar, nf * nf);
        double *Eb = ctrl_arena_doubles(ar, nf * nf);
        ctrl_int r;
        if (!CD || !Vt || !V || !AB || !IZ || !Ab || !Eb) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
        for (j = 0; j < nf; ++j)                     /* Cf = d.B' (nu-by-nf) */
            for (i = 0; i < nu; ++i) CD[i + j * nu] = d.B[j + i * nf];
        for (j = 0; j < nu; ++j)                     /* Df = d.D' */
            for (i = 0; i < nu; ++i) CD[i + (nf + j) * nu] = d.D[j + i * nu];
        st = svd_rank(nu, N, CD, tol, NULL, Vt, &r, ar);
        if (st) { ctrl_arena_release(ar, mark); return st; }
        for (j = 0; j < N; ++j) {                    /* V = [V1(:, nu:) V1(:, :nu)] */
            ctrl_int col = j < nf ? nu + j : j - nf;
            for (i = 0; i < N; ++i) V[i + j * N] = Vt[col + i * N];
        }
        for (j = 0; j < nf; ++j)                     /* [Af Bf]: Af = d.A', Bf = d.C' */
            for (i = 0; i < nf; ++i) AB[i + j * nf] = d.A[j + i * nf];
        for (j = 0; j < nu; ++j)
            for (i = 0; i < nf; ++i) AB[i + (nf + j) * nf] = d.C[j + i * nu];
        ctrl__mzero(nf, N, IZ, nf);
        for (i = 0; i < nf; ++i) IZ[i + i * nf] = 1.0;
        ctrl__gemm("N", "N", nf, nf, N, 1.0, AB, nf, V, N, 0.0, Ab, nf);
        ctrl__gemm("N", "N", nf, nf, N, 1.0, IZ, nf, V, N, 0.0, Eb, nf);
        st = ctrl__eig_pencil_finite(Ab, Eb, nf, z, nz, ar);
    }
    ctrl_arena_release(ar, mark);
    return st;
}

/* ======================================================================
 * damp
 * ==================================================================== */

int ctrl_ss_damp(double *wn, double *zeta, ctrl_cplx *p, ctrl_int *np, const ctrl_ss *s,
                 ctrl_arena *ar)
{
    ctrl_int i, j, k;
    double ts = s->Ts > 0.0 ? s->Ts : 1.0;
    CTRL_TRY(ctrl_ss_pole(p, np, s, ar));
    k = *np;
    for (i = 0; i < k; ++i) {
        double re = p[i].re, im = p[i].im, w, a;
        if (s->Ts != 0.0) {                          /* s = log(z)/Ts */
            double r = hypot(re, im);
            a = atan2(im, re);
            re = log(r) / ts;
            im = a / ts;
        }
        w = hypot(re, im);
        wn[i] = w;
        zeta[i] = w == 0.0 ? -1.0 : -re / w;
        if (!(w == w)) zeta[i] = w;                  /* NaN */
        if (w == HUGE_VAL) zeta[i] = 1.0;            /* z = 0 */
    }
    /* stable insertion sort by natural frequency */
    for (i = 1; i < k; ++i) {
        double tw = wn[i], tz = zeta[i];
        ctrl_cplx tp = p[i];
        j = i - 1;
        while (j >= 0 && wn[j] > tw) {
            wn[j + 1] = wn[j]; zeta[j + 1] = zeta[j]; p[j + 1] = p[j];
            --j;
        }
        wn[j + 1] = tw; zeta[j + 1] = tz; p[j + 1] = tp;
    }
    return CTRL_OK;
}
