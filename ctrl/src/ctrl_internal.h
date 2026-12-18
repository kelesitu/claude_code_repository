/*
 * ctrl_internal.h - helpers shared by the ctrl sources (not public API).
 */
#ifndef CTRL_INTERNAL_H
#define CTRL_INTERNAL_H

#include "ctrl/ctrl.h"
#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_lapack.h"

/* leading dimension for a matrix with r rows (LAPACK needs >= 1) */
#define CTRL_LD(r) ((ctrl_lint)((r) > 0 ? (r) : 1))

#define CTRL_TRY(expr) do { int st__ = (expr); if (st__ != CTRL_OK) return st__; } while (0)

/* dst(0:m-1, 0:n-1) = src(0:m-1, 0:n-1) */
void ctrl__mcopy(ctrl_int m, ctrl_int n, const double *src, ctrl_int lds,
                 double *dst, ctrl_int ldd);
/* dst(0:m-1, 0:n-1) = alpha * src */
void ctrl__mcopy_scaled(ctrl_int m, ctrl_int n, double alpha, const double *src,
                        ctrl_int lds, double *dst, ctrl_int ldd);
void ctrl__mzero(ctrl_int m, ctrl_int n, double *dst, ctrl_int ldd);
/* C = alpha*op(A)*op(B) + beta*C, quick returns for empty sizes */
void ctrl__gemm(const char *ta, const char *tb, ctrl_int m, ctrl_int n, ctrl_int k,
                double alpha, const double *A, ctrl_int lda,
                const double *B, ctrl_int ldb, double beta, double *C, ctrl_int ldc);
/* Solve A X = B in place (A n-by-n overwritten by its LU factors,
 * B n-by-nrhs overwritten by X). CTRL_E_SINGULAR if A is exactly singular. */
int ctrl__solve(ctrl_int n, ctrl_int nrhs, double *A, ctrl_int lda, double *B,
                ctrl_int ldb, ctrl_arena *ar);
/* Complex version (ctrl_cplx arrays). */
int ctrl__zsolve(ctrl_int n, ctrl_int nrhs, ctrl_cplx *A, ctrl_int lda,
                 ctrl_cplx *B, ctrl_int ldb, ctrl_arena *ar);

/* frequency response kernel (ctrl_fresp.c): the model reduced once to
 * Hessenberg (descriptor: Hessenberg-triangular) form, then
 * H = D + C (s E - A)^-1 B at any point s in O(n^2) (no BLAS/LAPACK).
 * The kernel keeps a pointer to a->D; its work arrays come from ar.
 * ctrl__frk_eval: CTRL_E_SINGULAR (H = Inf) when s E - A is singular. */
typedef struct {
    ctrl_int n, ny, nu;
    double *A, *E, *B, *C;  /* transformed model (E NULL: identity) */
    const double *D;
    ctrl_cplx *M, *X, *R;   /* per-point work */
    double *wk;
} ctrl__frk;
int ctrl__frk_init(ctrl__frk *f, const ctrl_ss *a, ctrl_arena *ar);
int ctrl__frk_eval(ctrl_cplx *H, ctrl__frk *f, ctrl_cplx s);
/* A X = B for a small dense complex A (n-by-n, overwritten), B overwritten
 * by X; no BLAS/LAPACK (ctrl_fresp.c). CTRL_E_SINGULAR: exactly singular */
int ctrl__zsolve_small(ctrl_int n, ctrl_int nrhs, ctrl_cplx *A, ctrl_int lda,
                       ctrl_cplx *B, ctrl_int ldb);

/* eigenvalues of A (dgeev, LAPACK order) / finite eigenvalues of (A, E)
 * (dggev; *nf = count). Inputs are copied. (ctrl_conv.c) */
int ctrl__eig(const double *A, ctrl_int n, ctrl_cplx *ev, ctrl_arena *ar);
int ctrl__eig_pencil_finite(const double *A, const double *E, ctrl_int n, ctrl_cplx *ev,
                            ctrl_int *nf, ctrl_arena *ar);

/* continuous explicit equivalent of s (ctrl_hinf.c): continuous models are
 * made explicit; discrete ones are mapped by z = (1 + s)/(1 - s), which
 * keeps the gain (w_d = 2 atan(w_c)/Ts). *onaxis: a pole on the stability
 * boundary (wax: its lowest continuous frequency). A pole at z = -1 leaves
 * c = s (c->Ts != 0) with *wax = Inf. */
int ctrl__to_continuous(ctrl_ss *c, int *onaxis, double *wax, const ctrl_ss *s,
                        ctrl_arena *ar);
/* Bruinsma-Steinbuch level-set test (ctrl_hinf.c): the frequencies w >= 0
 * (ascending) where jw is an eigenvalue of the Hamiltonian H(g) of the
 * continuous explicit model s, i.e. where some singular value of s(jw)
 * equals g (|Re| <= 1e-8 (|lambda| + 1e-6 |H|_1) counts as imaginary).
 * wl: room for 2*nx. CTRL_E_SINGULAR when g is a singular value of D. */
int ctrl__ham_imag(double *wl, ctrl_int *nw, const ctrl_ss *s, double g, ctrl_arena *ar);


/* step response helpers (ctrl_time.c): modes of the explicit model e with
 * step residue sizes per channel res[k + n (i + p j)] =
 * |(C v_k)_i| |(w_k B)_j| / |lambda_k| (discrete != 0: / |1 - lambda_k|),
 * their signs (real modes) and the condition of the eigenvector basis;
 * stability with a 1e-9 margin */
int ctrl__step_modes(ctrl_cplx *ev, double *res, signed char *sgn, double *cond,
                     const ctrl_ss *e, int discrete, ctrl_arena *ar);
int ctrl__stable_margin(int *stable, const ctrl_ss *s, ctrl_arena *ar);

#endif
