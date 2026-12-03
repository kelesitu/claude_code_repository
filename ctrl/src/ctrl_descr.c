/*
 * ctrl_descr.c - descriptor models with a singular E matrix
 * (see ctrl_ss_explicit in ctrl/ctrl_analysis.h).
 *
 * E invertible: A <- E\A, B <- E\B (MATLAB's explicit form; C and D are
 * shared with the input).
 *
 * E singular (smallest singular value below 100 n eps max(|A|_F, |E|_F)):
 * Wong sequences give the finite and infinite deflating subspaces with
 * SVD rank decisions, which stay reliable for higher index (nilpotent
 * chains), unlike the eigenvalues of QZ; see ctrl_ss_explicit below.
 */
#include <math.h>
#include <float.h>
#include <string.h>
#include "ctrl/ctrl_analysis.h"
#include "ctrl_internal.h"

#define FAILR(code) do { ctrl_arena_release(ar, mark); return (code); } while (0)

static double mnorm1(ctrl_int m, ctrl_int n, const double *X, ctrl_int ld)
{
    ctrl_int i, j;
    double best = 0.0;
    for (j = 0; j < n; ++j) {
        double s = 0.0;
        for (i = 0; i < m; ++i) s += fabs(X[i + j * ld]);
        if (s > best) best = s;
    }
    return best;
}

/* E invertible: x->A = E\A, x->B = E\B (new arrays), C and D shared */
static int inv_explicit(ctrl_ss *x, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu;
    double *W, *AB;
    size_t mark;
    int st;
    AB = ctrl_arena_doubles(ar, n * (n + m));
    if (!AB) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    W = ctrl_arena_doubles(ar, n * n);
    if (!W) FAILR(CTRL_E_NOMEM);
    memcpy(W, s->E, (size_t)(n * n) * sizeof(double));
    ctrl__mcopy(n, n, s->A, n, AB, n);
    if (m > 0) ctrl__mcopy(n, m, s->B, n, AB + n * n, n);
    st = ctrl__solve(n, n + m, W, n, AB, n, ar);
    ctrl_arena_release(ar, mark);
    if (st) return st;
    *x = *s;
    x->A = AB;
    x->B = AB + n * n;
    x->E = NULL;
    return CTRL_OK;
}

/* SVD of the r-by-c matrix M (copied): singular values sv (min(r,c)),
 * full U (r-by-r, may be NULL) and V (c-by-c, V not V'; may be NULL) */
static int svd_full(ctrl_int r, ctrl_int c, const double *M, ctrl_int ldm, double *sv,
                    double *U, double *V, ctrl_arena *ar)
{
    ctrl_lint lr = r, lc = c, one = 1, info = 0, lwork = 5 * (r + c) + 8 * (r > c ? r : c) + 64;
    double *W, *Vt, *work, dummy = 0.0;
    ctrl_int i, j;
    size_t mark = ctrl_arena_mark(ar);
    if (r == 0 || c == 0) {
        if (U) { ctrl__mzero(r, r, U, r); for (i = 0; i < r; ++i) U[i + i * r] = 1.0; }
        if (V) { ctrl__mzero(c, c, V, c); for (i = 0; i < c; ++i) V[i + i * c] = 1.0; }
        return CTRL_OK;
    }
    W = ctrl_arena_doubles(ar, r * c);
    Vt = ctrl_arena_doubles(ar, c * c);
    work = ctrl_arena_doubles(ar, lwork);
    if (!W || !Vt || !work) FAILR(CTRL_E_NOMEM);
    ctrl__mcopy(r, c, M, ldm, W, r);
    CTRL_F77(dgesvd)(U ? "A" : "N", V ? "A" : "N", &lr, &lc, W, &lr, sv, U ? U : &dummy,
                     U ? &lr : &one, V ? Vt : &dummy, V ? &lc : &one, work, &lwork,
                     &info CTRL_SL2);
    if (info != 0) FAILR(CTRL_E_LAPACK);
    if (V)
        for (j = 0; j < c; ++j)
            for (i = 0; i < c; ++i) V[i + j * c] = Vt[j + i * c];
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* numerical rank of the singular values sv (k of them) */
static ctrl_int nrank(ctrl_int k, const double *sv, double tol)
{
    ctrl_int r = 0;
    while (r < k && sv[r] > tol) ++r;
    return r;
}

/* null space of Pt' M (Pt: n-by-q orthonormal, NULL = identity with q = n;
 * M n-by-n): basis written to Nb (n-by-*k) */
static int proj_null(ctrl_int n, const double *Pt, ctrl_int q, const double *M, double tol,
                     double *Nb, ctrl_int *k, ctrl_arena *ar)
{
    double *PM, *sv, *V;
    ctrl_int r, mn = q < n ? q : n;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    PM = ctrl_arena_doubles(ar, q * n + 1);
    sv = ctrl_arena_doubles(ar, mn + 1);
    V = ctrl_arena_doubles(ar, n * n);
    if (!PM || !sv || !V) FAILR(CTRL_E_NOMEM);
    if (q > 0) {
        if (Pt) ctrl__gemm("T", "N", q, n, n, 1.0, Pt, n, M, n, 0.0, PM, q);
        else ctrl__mcopy(n, n, M, n, PM, n);
    }
    st = svd_full(q, n, PM, q, sv, NULL, V, ar);
    if (st) FAILR(st);
    r = q > 0 ? nrank(mn, sv, tol) : 0;
    *k = n - r;
    if (*k > 0) memcpy(Nb, V + r * n, (size_t)(n * *k) * sizeof(double));
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* orthonormal complement of range(X) (X n-by-c): Qp n-by-*q */
static int range_compl(ctrl_int n, ctrl_int c, const double *X, double tol, double *Qp,
                       ctrl_int *q, ctrl_arena *ar)
{
    double *U, *sv;
    ctrl_int r, mn = c < n ? c : n;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    U = ctrl_arena_doubles(ar, n * n);
    sv = ctrl_arena_doubles(ar, mn + 1);
    if (!U || !sv) FAILR(CTRL_E_NOMEM);
    st = svd_full(n, c, X, n, sv, U, NULL, ar);
    if (st) FAILR(st);
    r = c > 0 ? nrank(mn, sv, tol) : 0;
    *q = n - r;
    if (*q > 0) memcpy(Qp, U + r * n, (size_t)(n * *q) * sizeof(double));
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/*
 * E singular: Wong sequences of the regular pencil sE - A
 *   V_0 = R^n, V_{i+1} = {x : A x in E V_i}   -> V* (finite eigenvalues)
 *   W_0 = {0}, W_{i+1} = {x : E x in A W_i}   -> W* (infinite eigenvalues)
 * With orthonormal bases Vb (n-by-nf), Wb (n-by-ni) and S = [E Vb, A Wb]:
 *   S^-1 (sE - A) [Vb Wb] = blkdiag(sI - Af, sN - I),  N nilpotent,
 * so G(s) = Cf (sI - Af)^-1 Bf + D - sum_k s^k Ci N^k Bi (k >= 0). The
 * model is proper when Ci N^k Bi = 0 for k >= 1 (checked relative to
 * |Ci| |N|^k |Bi|); then D <- D - Ci Bi. Rank decisions by SVD with the
 * tolerance 100 n eps max(|A|_F, |E|_F).
 */
int ctrl_ss_explicit(ctrl_ss *x, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int n = s->nx, m = s->nu, p = s->ny, nf, ni, k, i, j, it, q;
    double *Vb, *Wb, *Tm, *Qp, *S, *R, *Ci, *Y, *T2, *Nm, *oA, *oB, *oC, *oD;
    double na = 0.0, ne = 0.0, tol;
    int st, sing;
    size_t mark;
    *x = *s;
    if (!s->E || n == 0) { x->E = NULL; return CTRL_OK; }
    for (i = 0; i < n * n; ++i) {
        na += s->A[i] * s->A[i];
        ne += s->E[i] * s->E[i];
    }
    tol = 100.0 * (double)n * DBL_EPSILON * sqrt(na > ne ? na : ne);
    {
        /* E is singular when its smallest singular value is below tol */
        double *sv = ctrl_arena_doubles(ar, n);
        size_t m0 = ctrl_arena_mark(ar);
        if (!sv) return CTRL_E_NOMEM;
        st = svd_full(n, n, s->E, n, sv, NULL, NULL, ar);
        sing = st == CTRL_OK && sv[n - 1] <= tol;
        ctrl_arena_release(ar, m0);
        if (st) return st;
        if (!sing) return inv_explicit(x, s, ar);
    }

    oA = ctrl_arena_doubles(ar, n * n + 1);
    oB = ctrl_arena_doubles(ar, n * m + 1);
    oC = ctrl_arena_doubles(ar, p * n + 1);
    oD = ctrl_arena_doubles(ar, p * m + 1);
    if (!oA || !oB || !oC || !oD) return CTRL_E_NOMEM;
    mark = ctrl_arena_mark(ar);
    Vb = ctrl_arena_doubles(ar, n * n);
    Wb = ctrl_arena_doubles(ar, n * n);
    Tm = ctrl_arena_doubles(ar, n * n);
    Qp = ctrl_arena_doubles(ar, n * n);
    if (!Vb || !Wb || !Tm || !Qp) FAILR(CTRL_E_NOMEM);

    /* V*: decreasing sequence */
    nf = n;
    ctrl__mzero(n, n, Vb, n);
    for (i = 0; i < n; ++i) Vb[i + i * n] = 1.0;
    for (it = 0; it <= n; ++it) {
        ctrl_int kk;
        ctrl__gemm("N", "N", n, nf, n, 1.0, s->E, n, Vb, n, 0.0, Tm, n);     /* E V */
        st = range_compl(n, nf, Tm, tol, Qp, &q, ar);
        if (st) FAILR(st);
        st = proj_null(n, Qp, q, s->A, tol, Tm, &kk, ar);
        if (st) FAILR(st);
        memcpy(Vb, Tm, (size_t)(n * kk) * sizeof(double));
        if (kk == nf) break;
        nf = kk;
    }
    /* W*: increasing sequence, W_1 = ker E */
    ni = 0;
    for (it = 0; it <= n; ++it) {
        ctrl_int kk;
        if (ni > 0) {
            ctrl__gemm("N", "N", n, ni, n, 1.0, s->A, n, Wb, n, 0.0, Tm, n);  /* A W */
            st = range_compl(n, ni, Tm, tol, Qp, &q, ar);
            if (st) FAILR(st);
            st = proj_null(n, Qp, q, s->E, tol, Tm, &kk, ar);
        } else {
            st = proj_null(n, NULL, n, s->E, tol, Tm, &kk, ar);
        }
        if (st) FAILR(st);
        memcpy(Wb, Tm, (size_t)(n * kk) * sizeof(double));
        if (kk == ni) break;
        ni = kk;
    }
    if (nf + ni != n) FAILR(CTRL_E_SINGULAR);         /* singular pencil */

    /* S = [E Vb, A Wb]; R = S \ [A Vb, B, E Wb] */
    S = ctrl_arena_doubles(ar, n * n);
    R = ctrl_arena_doubles(ar, n * (nf + m + ni) + 1);
    if (!S || !R) FAILR(CTRL_E_NOMEM);
    if (nf > 0) ctrl__gemm("N", "N", n, nf, n, 1.0, s->E, n, Vb, n, 0.0, S, n);
    if (ni > 0) ctrl__gemm("N", "N", n, ni, n, 1.0, s->A, n, Wb, n, 0.0, S + nf * n, n);
    if (nf > 0) ctrl__gemm("N", "N", n, nf, n, 1.0, s->A, n, Vb, n, 0.0, R, n);
    if (m > 0) ctrl__mcopy(n, m, s->B, n, R + nf * n, n);
    if (ni > 0) ctrl__gemm("N", "N", n, ni, n, 1.0, s->E, n, Wb, n, 0.0, R + (nf + m) * n, n);
    st = ctrl__solve(n, nf + m + ni, S, n, R, n, ar);
    if (st) FAILR(st == CTRL_E_SINGULAR ? CTRL_E_LAPACK : st);

    /* infinite part: N = R(nf:, nf+m:), Bi = R(nf:, nf:nf+m), Ci = C Wb */
    Ci = ctrl_arena_doubles(ar, p * ni + 1);
    Nm = ctrl_arena_doubles(ar, ni * ni + 1);
    Y = ctrl_arena_doubles(ar, ni * m + 1);
    T2 = ctrl_arena_doubles(ar, ni * m + p * m + 1);
    if (!Ci || !Nm || !Y || !T2) FAILR(CTRL_E_NOMEM);
    if (p > 0 && ni > 0) ctrl__gemm("N", "N", p, ni, n, 1.0, s->C, p, Wb, n, 0.0, Ci, p);
    {
        double nmax = 0.0;
        for (j = 0; j < ni; ++j)
            for (i = 0; i < ni; ++i) {
                double v = R[(nf + i) + (nf + m + j) * n];
                Nm[i + j * ni] = v;
                if (fabs(v) > nmax) nmax = fabs(v);
            }
        /* N is exactly zero for index 1: entries at rounding level are dropped */
        for (i = 0; i < ni * ni; ++i)
            if (fabs(Nm[i]) <= 1e3 * DBL_EPSILON * (1.0 + nmax) && nmax < 1e-8) Nm[i] = 0.0;
    }
    ctrl__mcopy(ni, m, R + nf + nf * n, n, Y, ni);                         /* Bi */
    memcpy(oD, s->D, (size_t)(p * m) * sizeof(double));
    if (p > 0 && m > 0 && ni > 0) {
        double nc = mnorm1(p, ni, Ci, p), nn = mnorm1(ni, ni, Nm, ni);
        double bound = nc * mnorm1(ni, m, Y, ni);
        double *Pm = T2 + ni * m;
        ctrl__gemm("N", "N", p, m, ni, -1.0, Ci, p, Y, ni, 1.0, oD, p);
        for (k = 1; k < ni; ++k) {
            ctrl__gemm("N", "N", ni, m, ni, 1.0, Nm, ni, Y, ni, 0.0, T2, ni);
            memcpy(Y, T2, (size_t)(ni * m) * sizeof(double));
            bound *= nn;
            if (!(bound > 0.0)) break;
            ctrl__gemm("N", "N", p, m, ni, 1.0, Ci, p, Y, ni, 0.0, Pm, p);
            if (mnorm1(p, m, Pm, p) > 1e-6 * bound) FAILR(CTRL_E_IMPROPER);
        }
    }

    /* finite part: Af = R(1:nf, 1:nf), Bf = R(1:nf, nf+1:nf+m), Cf = C Vb */
    if (nf > 0) {
        ctrl__mcopy(nf, nf, R, n, oA, nf);
        if (m > 0) ctrl__mcopy(nf, m, R + nf * n, n, oB, nf);
        if (p > 0) ctrl__gemm("N", "N", p, nf, n, 1.0, s->C, p, Vb, n, 0.0, oC, p);
    }
    ctrl_arena_release(ar, mark);
    x->nx = nf;
    x->A = oA;
    x->B = oB;
    x->C = oC;
    x->D = oD;
    x->E = NULL;
    return CTRL_OK;
}

int ctrl_ss_singular_e(int *singular, const ctrl_ss *s, ctrl_arena *ar)
{
    ctrl_int n = s->nx, np = 0;
    ctrl_cplx *p;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    *singular = 0;
    if (!s->E || n == 0) return CTRL_OK;
    p = ctrl_arena_cplx(ar, n);
    if (!p) return CTRL_E_NOMEM;
    st = ctrl__eig_pencil_finite(s->A, s->E, n, p, &np, ar);
    ctrl_arena_release(ar, mark);
    if (st) return st;
    *singular = np < n;
    return CTRL_OK;
}
