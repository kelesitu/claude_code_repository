/*
 * ctrl_ss.h - state-space models (MATLAB ss) in the ctrl library.
 *
 *   x' = A x + B u   (continuous)      x[k+1] = A x[k] + B u[k] (discrete)
 *   y  = C x + D u
 *
 * State ordering of results follows MATLAB: when two models are combined
 * (plus, mtimes, append, concatenation, feedback, lft, ...) the states
 * of the first argument come first. For mtimes(a, b) = a*b this means
 * the states of a (the model nearer the output) come first.
 *
 * All results are allocated in the arena passed to the function; inputs
 * are never modified. An output may not alias an input.
 */
#ifndef CTRL_SS_H
#define CTRL_SS_H

#include "ctrl/ctrl.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    ctrl_int nx, ny, nu;   /* states, outputs, inputs                       */
    double Ts;             /* sample time (see ctrl.h)                      */
    double *A;             /* nx-by-nx                                      */
    double *B;             /* nx-by-nu                                      */
    double *C;             /* ny-by-nx                                      */
    double *D;             /* ny-by-nu                                      */
    double *E;             /* nx-by-nx descriptor matrix (MATLAB dss);
                              NULL means E = I (explicit model, MATLAB E=[]) */
} ctrl_ss;

/* ---- construction ------------------------------------------------------ */
/* Allocate an nx/ny/nu model with all matrices set to zero (explicit). */
int ctrl_ss_alloc(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu, double Ts,
                  ctrl_arena *ar);
/* Same, with a zero E matrix when has_e is nonzero (descriptor). */
int ctrl_ss_alloc_e(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu, double Ts,
                    int has_e, ctrl_arena *ar);
/* dss(A,B,C,D,E,Ts); E == NULL gives an explicit model. */
int ctrl_ss_create_dss(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu,
                       const double *A, const double *B, const double *C,
                       const double *D, const double *E, double Ts, ctrl_arena *ar);
int ctrl_ss_is_descriptor(const ctrl_ss *s);
/* ss(A,B,C,D,Ts): copy matrices (any of them may be NULL = zeros). */
int ctrl_ss_create(ctrl_ss *s, ctrl_int nx, ctrl_int ny, ctrl_int nu,
                   const double *A, const double *B, const double *C,
                   const double *D, double Ts, ctrl_arena *ar);
/* ss(D): static gain */
int ctrl_ss_static(ctrl_ss *s, ctrl_int ny, ctrl_int nu, const double *D,
                   double Ts, ctrl_arena *ar);
int ctrl_ss_copy(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar);
int ctrl_ss_is_static(const ctrl_ss *s);

/* ---- arithmetic -------------------------------------------------------
 * MATLAB scalar expansion of a SISO operand that does not conform:
 *   plus/minus : SISO -> SISO*ones(p,m), states shared   (expand_ones)
 *   mtimes     : SISO -> SISO*eye(k), k copies of states (expand_diag)
 * sys^-k is computed as inv(sys^k), as in MATLAB. inv() of a descriptor
 * model, or of a model whose D is singular (rcond(D) < eps), returns
 * MATLAB's augmented descriptor form
 *   A' = [A B; C D], E' = blkdiag(E, 0), B' = [0; -I], C' = [0 I], D' = 0.
 * Descriptor operands give descriptor results: E is block diagonal in the
 * same state order as A; interconnections keep E unchanged. */
int ctrl_ss_expand_ones(ctrl_ss *out, const ctrl_ss *a, ctrl_int p, ctrl_int m,
                        ctrl_arena *ar);
int ctrl_ss_expand_diag(ctrl_ss *out, const ctrl_ss *a, ctrl_int k, ctrl_arena *ar);
int ctrl_ss_plus  (ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
int ctrl_ss_minus (ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
int ctrl_ss_uminus(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar);
int ctrl_ss_mtimes(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
/* k*a (scales C, D) and a*k (scales B, D) with a scalar k, as the
 * products with a static gain k*I */
int ctrl_ss_scale_left (ctrl_ss *out, double k, const ctrl_ss *a, ctrl_arena *ar);
int ctrl_ss_scale_right(ctrl_ss *out, const ctrl_ss *a, double k, ctrl_arena *ar);
/* M*a (left, M is p-by-a.ny) and a*M (right, M is a.nu-by-q) */
int ctrl_ss_lmul  (ctrl_ss *out, ctrl_int p, const double *M, const ctrl_ss *a, ctrl_arena *ar);
int ctrl_ss_rmul  (ctrl_ss *out, const ctrl_ss *a, ctrl_int q, const double *M, ctrl_arena *ar);
int ctrl_ss_inv   (ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar);
int ctrl_ss_mpower(ctrl_ss *out, const ctrl_ss *a, int k, ctrl_arena *ar);

/* ---- concatenation and indexing ---------------------------------------- */
int ctrl_ss_append (ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
int ctrl_ss_horzcat(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
int ctrl_ss_vertcat(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b, ctrl_arena *ar);
/* a(rows, cols); indices are 0-based and may repeat. All states are kept. */
int ctrl_ss_subsys (ctrl_ss *out, const ctrl_ss *a, ctrl_int nr, const ctrl_int *rows,
                    ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar);

/* ---- interconnection ----------------------------------------------------
 * Generic static interconnection of a model P (usually an append of
 * blocks):
 *     uP = M*yP + N*v          (M: nuP-by-nyP, N: nuP-by-nv)
 *     z  = Q*yP + R*v          (Q: nz-by-nyP,  R: nz-by-nv)
 * The result has inputs v, outputs z and the states of P (same order).
 * Fails with CTRL_E_SINGULAR if I - M*D is singular (algebraic loop).
 */
int ctrl_ss_icon(ctrl_ss *out, const ctrl_ss *P, ctrl_int nv, ctrl_int nz,
                 const double *M, const double *N, const double *Q, const double *R,
                 ctrl_arena *ar);

/* feedback(a, b, feedin, feedout, sign); feedin/feedout are 0-based index
 * lists into a's inputs / outputs. NULL index lists mean "all". */
int ctrl_ss_feedback(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                     ctrl_int nfin, const ctrl_int *feedin,
                     ctrl_int nfout, const ctrl_int *feedout, double sign,
                     ctrl_arena *ar);
/* series(a, b, outputs1, inputs2) = b(:, inputs2) * a(outputs1, :) */
int ctrl_ss_series(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                   ctrl_int n, const ctrl_int *outputs1, const ctrl_int *inputs2,
                   ctrl_arena *ar);
/* parallel(a, b, in1, in2, out1, out2); NULL lists = default a + b */
int ctrl_ss_parallel(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                     ctrl_int nin, const ctrl_int *in1, const ctrl_int *in2,
                     ctrl_int nout, const ctrl_int *out1, const ctrl_int *out2,
                     ctrl_arena *ar);
/* lft(a, b, nu, ny): the last nu inputs of a are fed by the first nu
 * outputs of b, the last ny outputs of a feed the first ny inputs of b.
 * nu < 0 or ny < 0 selects MATLAB's default (lower or upper LFT). */
int ctrl_ss_lft(ctrl_ss *out, const ctrl_ss *a, const ctrl_ss *b,
                ctrl_int nu, ctrl_int ny, ctrl_arena *ar);

/* ---- structure ---------------------------------------------------------- */
/* sminreal: remove states that are structurally (exact zeros) unreachable
 * from the inputs or unobservable from the outputs; order is kept. */
int ctrl_ss_sminreal(ctrl_ss *out, const ctrl_ss *a, ctrl_arena *ar);

/* ---- evaluation ---------------------------------------------------------- */
/* H = D + C (s E - A)^-1 B at one complex point; H is ny-by-nu complex. */
int ctrl_ss_evalfr(ctrl_cplx *H, const ctrl_ss *a, ctrl_cplx s, ctrl_arena *ar);
/* freqresp at nw frequencies (rad/s or rad/sample * 1/Ts as in MATLAB);
 * H is ny-by-nu-by-nw. */
int ctrl_ss_freqresp(ctrl_cplx *H, const ctrl_ss *a, ctrl_int nw, const double *w,
                     ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_SS_H */
