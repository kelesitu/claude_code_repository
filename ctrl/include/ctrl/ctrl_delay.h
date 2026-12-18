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

/* margins of square models with delays (ctrl_eval.m dmargins/dstable):
 * the loop transfer of channel k (0-based) with the other loops closed by
 * negative unity feedback, L = H(k,k) - H(k,o) (I + H(o,o))^-1 H(o,k), at
 * the frequency w (as ctrl_dsys_freqresp).
 * loopcross: for each bracket [lo[i], hi[i]] the root of f(w) = Im L
 * (kind 1) or |L| - 1 (kind 2) by bisection to rounding (the steps of
 * dbisect in ctrl_eval.m) into root[i].
 * winding: SISO, D1 = sum over i of angle(g(i+1) / g(i)), g = 1 + L(jw). */
int ctrl_dsys_loopcross(double *root, const ctrl_dsys *d, ctrl_int k, int kind,
                        ctrl_int nb, const double *lo, const double *hi, ctrl_arena *ar);
int ctrl_dsys_winding(double *D1, const ctrl_dsys *d, ctrl_int nw, const double *w,
                      ctrl_arena *ar);

/* step response of a continuous ss model with delays (ctrl_dstep.c) at
 * the times t[0..nt-1] (any order, >= 0): unit step on each input at
 * t = 0, zero initial conditions; y[k + nt (i + ny j)], x (NULL: not
 * wanted) [k + nt (i + nx j)] the states of H. Internal delays by an
 * exponential integrator with Hermite history (error O((h |lambda|)^4),
 * h <= tau_min / 16); right limits at jumps. */
int ctrl_dsys_step(double *y, double *x, const ctrl_dsys *d, const double *t, ctrl_int nt,
                   ctrl_arena *ar);

/* T = (k + f) Ts: k integer, 0 <= f < 1 (f = 0 within 1e4 eps of an
 * integer) */
void ctrl_delay_split(double T, double Ts, double *k, double *f);

/* c2d(sys, Ts) with zoh (foh = 0) or foh (foh = 1) of a continuous ss
 * model, exact for delays that are not multiples of Ts (ctrl_dc2d.c):
 * the integer parts stay delays (zoh: + 1 sample for a fractional output
 * or internal delay), the fractions are discretized into H (one state per
 * fractional input; foh also one per fractional output or internal
 * delay). */
int ctrl_dsys_c2d_frac(ctrl_dsys *out, const ctrl_dsys *d, double Ts, int foh,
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

/* ---- conversion and interconnection (ctrl_dsys_ops.c) -------------------
 * MATLAB's placement of the delays (round-14 reference data):
 *   ss(tf/zpk)  : output delays stay; R = IODelay + InputDelay: column
 *                 minimum -> InputDelay, row minimum of the rest added to
 *                 OutputDelay, every remaining entry an internal delay
 *   tf/zpk(ss)  : internal delays: CTRL_E_DELAY (continuous), discrete ones
 *                 become states (absorbDelay of the internal delays)
 *   mtimes      : a SISO static gain k exp(-sT) adds T to the other
 *                 operand's output (left factor) or input (right) delays;
 *                 tf/zpk stay when each entry gets one delay (OutputDelay
 *                 of a, InputDelay of b, the rest IODelay); ss: a's output
 *                 and b's input delays stay, a.Ti(k) + b.To(k) one internal
 *                 delay per channel (order: a's, between, b's)
 *   plus/minus  : tf/zpk stay when the total delays are equal entry by
 *                 entry (common output/input minimum kept, rest IODelay);
 *                 ss: common minimum of the output and input delays kept,
 *                 the rest of each operand internal (a's, then b's; each:
 *                 existing, outputs, inputs)
 *   append      : all delays kept (tf: IODelay block diagonal)
 *   horzcat     : common minimum of the output delays kept; the rest to
 *                 IODelay (tf/zpk) or internal (ss); vertcat the same for
 *                 the input delays
 *   feedback    : every I/O delay internal; lft: the delays met on each
 *                 connection add up to one internal delay per channel
 * Results that MATLAB returns as ss (feedback, plus/mtimes that tf cannot
 * express) are ss. */
/* order(sys): states of the ss conversion (delayed tf/zpk: see colwise) */
ctrl_int ctrl_dsys_order(const ctrl_dsys *d, ctrl_arena *ar);
int ctrl_dsys_to_ss(ctrl_dsys *out, const ctrl_dsys *d, ctrl_arena *ar);
int ctrl_dsys_convert(ctrl_dsys *out, const ctrl_dsys *d, ctrl_class cls, ctrl_arena *ar);
/* discrete: delays replaced by shift registers (absorbDelay); internal_only
 * keeps the I/O delays */
int ctrl_dsys_absorb(ctrl_dsys *out, const ctrl_dsys *d, int internal_only, ctrl_arena *ar);
/* ss: internal delays equal to 0 closed (MATLAB drops them after c2d
 * rounding: lft of H with the identity on their channels) */
int ctrl_dsys_dropzero(ctrl_dsys *out, const ctrl_dsys *d, ctrl_arena *ar);
int ctrl_dsys_mtimes(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar);
int ctrl_dsys_plus(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, double sign,
                   ctrl_arena *ar);
int ctrl_dsys_append(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar);
int ctrl_dsys_horzcat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar);
int ctrl_dsys_vertcat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar);
/* feedin/feedout NULL: all channels */
int ctrl_dsys_feedback(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b,
                       ctrl_int nfin, const ctrl_int *feedin, ctrl_int nfout,
                       const ctrl_int *feedout, double sign, ctrl_arena *ar);
/* nu/ny < 0: MATLAB's default */
int ctrl_dsys_lft(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_int nu,
                  ctrl_int ny, ctrl_arena *ar);
int ctrl_dsys_uminus(ctrl_dsys *out, const ctrl_dsys *a, ctrl_arena *ar);
/* 0-based indices; internal delays are kept */
int ctrl_dsys_subsys(ctrl_dsys *out, const ctrl_dsys *a, ctrl_int nr, const ctrl_int *rows,
                     ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif
