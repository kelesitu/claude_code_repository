/*
 * ctrl_delay.h - models with time delays, in MATLAB's representation:
 *
 *   tf / zpk : G(s) with InputDelay Ti (nu), OutputDelay To (ny) and
 *              IODelay Tio (ny-by-nu): entry (i, j) is
 *              G_ij(s) exp(-s (To_i + Tio_ij + Ti_j))
 *   ss       : InputDelay, OutputDelay and internal delays tau (nint):
 *              diag(exp(-s To)) lft(H, diag(exp(-s tau))) diag(exp(-s Ti)),
 *              H with inputs [u; w] and outputs [y; z] (MATLAB's
 *              getDelayModel / setDelayModel form; w and z the last nint
 *              inputs and outputs)
 *
 * Discrete models: delays in samples (integers), exp(-s T) -> z^-T.
 */
#ifndef CTRL_DELAY_H
#define CTRL_DELAY_H

#include "ctrl/ctrl_sys.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    ctrl_sys s;         /* delay-free part (ss with internal delays: H)   */
    ctrl_int ny, nu;    /* external outputs / inputs                      */
    double *Ti;         /* nu input delays, NULL = none                   */
    double *To;         /* ny output delays, NULL = none                  */
    double *Tio;        /* ny*nu I/O delays (tf/zpk), NULL = none         */
    ctrl_int nint;      /* internal delays (ss)                           */
    double *tau;        /* nint                                           */
} ctrl_dsys;

/* a delay-free model as ctrl_dsys (shared data) */
void ctrl_dsys_wrap(ctrl_dsys *d, const ctrl_sys *s);
/* any delay (hasdelay); internal delays only (hasInternalDelay) */
int ctrl_dsys_has(const ctrl_dsys *d);
int ctrl_dsys_has_internal(const ctrl_dsys *d);
double ctrl_dsys_ts(const ctrl_dsys *d);

/* checks: sizes, nonnegative finite delays (integers when discrete) */
int ctrl_dsys_check(const ctrl_dsys *d);

/* totaldelay: ny-by-nu, To_i + Tio_ij + Ti_j (internal delays excluded,
 * as MATLAB) */
void ctrl_dsys_totaldelay(double *T, const ctrl_dsys *d);

/* frequency response with the exact delays: H ny-by-nu at the point s
 * (continuous: s, discrete: z) / ny-by-nu-by-nw at the frequencies w */
int ctrl_dsys_evalfr(ctrl_cplx *H, const ctrl_dsys *d, ctrl_cplx s, ctrl_arena *ar);
int ctrl_dsys_freqresp(ctrl_cplx *H, const ctrl_dsys *d, ctrl_int nw, const double *w,
                       ctrl_arena *ar);

/* the delay-free model with every delay set to zero (exp(-s T) -> 1):
 * for ss lft(H, I) */
int ctrl_dsys_nodelay(ctrl_sys *out, const ctrl_dsys *d, ctrl_arena *ar);

/* pade(sys, Ni, No, Nx): each delay with a nonnegative order replaced by
 * its Pade approximation of that order (Ni: nu, No: ny, Nx: ny*nu for
 * tf/zpk, nint for ss); a negative order, or a NULL list, keeps the delay
 * (MATLAB's Inf). Continuous models only (discrete: CTRL_E_TS). out->s has
 * the class of the delay-free part, the kept delays are in out (its arrays
 * are new; kept internal delays stay the last channels of H, in order):
 *   tf  : entry (i, j) times P(To_i) P(Tio_ij) P(Ti_j) (polynomial products)
 *   zpk : the zeros and poles of these factors appended, gain scaled
 *   ss  : diag(P(To)) * lft(H, diag(P(tau))) * diag(P(Ti)) with ctrl's ss
 *         products (MATLAB's state order: output blocks, H, internal
 *         blocks, input blocks; round-14 reference). */
int ctrl_dsys_pade(ctrl_dsys *out, const ctrl_dsys *d, const double *Ni, const double *No,
                   const double *Nx, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif
