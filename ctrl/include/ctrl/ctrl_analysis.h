/*
 * ctrl_analysis.h - model analysis for Faz0b (toolbox functions on ss).
 *
 * All functions take explicit or descriptor ss models; tf/zpk models are
 * converted to ss by the caller (ctrl_sys_convert), as MATLAB does for
 * these functions. Outputs are written to caller-provided arrays unless
 * stated otherwise; work space comes from the arena and is released.
 *
 *   ctrl_ss_pole       pole(sys): eig(A) / finite eig(A, E)
 *   ctrl_ss_isstable   isstable(sys)
 *   ctrl_ss_dcgain     dcgain(sys)
 *   ctrl_ss_ctrb/obsv  ctrb(sys), obsv(sys)
 *   ctrl_ss_sigma      sigma(sys, w[, type])
 *   ctrl_lyap          lyap / dlyap (Bartels-Stewart, real Schur form)
 *   ctrl_ss_gram       gram(sys, 'c'|'o'|'cf'|'of')
 *   ctrl_ss_norm2      norm(sys) = norm(sys, 2)
 *   ctrl_lqr           lqr / dlqr (Riccati via ordered Schur / QZ)
 *   ctrl_expm          expm (scaling and squaring, Pade 13; Higham 2005)
 *   ctrl_ss_c2d        c2d: zoh, foh, impulse, tustin (prewarp)
 *   ctrl_zpk_c2d_tustin c2d(zpk, Ts, 'tustin'): zeros and poles mapped
 *   ctrl_ss_tzero      tzero(sys): invariant zeros, normal rank (ctrl_zeros.c)
 *   ctrl_ss_damp       damp(sys) (ctrl_zeros.c)
 *   ctrl_ss_peakgain   norm(sys, Inf), getPeakGain (ctrl_hinf.c)
 *   ctrl_ss_explicit   explicit model of a descriptor model (ctrl_descr.c)
 *   ctrl_ss_gaincross  getGainCrossover (ctrl_margin.c)
 *   ctrl_ss_gaincross_all  getGainCrossover(sys, g, 'all'), ctrl extension
 *   ctrl_ss_bandwidth  bandwidth (ctrl_margin.c)
 *   ctrl_ss_allmargin  allmargin, margin (ctrl_margin.c)
 *   ctrl_ss_step       step response on a uniform grid (ctrl_time.c)
 *   ctrl_ss_stepgrid   MATLAB's time grid of step(sys) and step(sys, Tf)
 *   ctrl_stepinfo_data stepinfo(y, t, yfinal); ctrl_ss_stepinfo_grid
 *                      stepinfo(sys) on MATLAB's grid; ctrl_ss_stepinfo
 *                      stepinfo(sys) of the exact response (ctrl_stepinfo.c)
 *   ctrl_ss_prescale   prescale: diagonal state scaling (ctrl_scale.c)
 *   ctrl_freqgrid      MATLAB's automatic frequency grid (ctrl_fgrid.c;
 *                      ctrl_sys_freqgrid in ctrl_sys.h)
 */
#ifndef CTRL_ANALYSIS_H
#define CTRL_ANALYSIS_H

#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_zpk.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Explicit model with the same transfer function. E invertible:
 * A = E\A, B = E\B (C, D shared with s). E singular: the infinite
 * (nondynamic) part is eliminated (Wong sequences with SVD rank
 * decisions, ctrl_descr.c), x->nx is the number of finite poles;
 * CTRL_E_IMPROPER if the model is improper.
 * Explicit input models are returned as they are (shared). */
int ctrl_ss_explicit(ctrl_ss *x, const ctrl_ss *s, ctrl_arena *ar);

/* *singular = 1 when s has an E matrix with infinite eigenvalues of (A, E) */
int ctrl_ss_singular_e(int *singular, const ctrl_ss *s, ctrl_arena *ar);

/* p: room for nx entries; *np = number of finite poles */
int ctrl_ss_pole(ctrl_cplx *p, ctrl_int *np, const ctrl_ss *s, ctrl_arena *ar);

/* *stable = 1 if every finite pole is in the open left half plane
 * (continuous) or the open unit disk (discrete) */
int ctrl_ss_isstable(int *stable, const ctrl_ss *s, ctrl_arena *ar);

/* G: ny-by-nu. Entries with a pole at s = 0 (z = 1) that is not
 * cancelled are +-Inf. */
int ctrl_ss_dcgain(double *G, const ctrl_ss *s, ctrl_arena *ar);

/* Co = [B AB ... A^(n-1)B] (nx-by-nx*nu); Ob = [C; CA; ...] (nx*ny-by-nx).
 * Descriptor models use E\A, E\B (CTRL_E_SINGULAR if E is singular). */
int ctrl_ss_ctrb(double *Co, const ctrl_ss *s, ctrl_arena *ar);
int ctrl_ss_obsv(double *Ob, const ctrl_ss *s, ctrl_arena *ar);

/* singular values, min(ny,nu)-by-nw, descending per column.
 * type 0: H, 1: inv(H), 2: I + H, 3: I + inv(H) (1-3 need ny == nu).
 * Frequencies at a pole give Inf. */
int ctrl_ss_sigma(double *sv, const ctrl_ss *s, ctrl_int nw, const double *w, int type,
                  ctrl_arena *ar);

/* Continuous: A X + X A' + Q = 0.  Discrete: A X A' - X + Q = 0.
 * A, Q, X n-by-n; Q symmetric. CTRL_E_SINGULAR if the equation has no
 * unique solution. */
int ctrl_lyap(double *X, ctrl_int n, const double *A, const double *Q, int discrete,
              ctrl_arena *ar);

/* type: 'c' controllability, 'o' observability, 'C' Cholesky factor of
 * the controllability Gramian ('cf'), 'O' of the observability one
 * ('of'); factors are upper triangular R with W = R'*R.
 * W: nx-by-nx. CTRL_E_ARG if the model is unstable. */
int ctrl_ss_gram(double *W, const ctrl_ss *s, int type, ctrl_arena *ar);

/* H2 norm; Inf for unstable models and for continuous models with D ~= 0 */
int ctrl_ss_norm2(double *nrm, const ctrl_ss *s, ctrl_arena *ar);

/* lqr / dlqr. A n-by-n, B n-by-m, Q n-by-n, R m-by-m, N n-by-m (NULL = 0).
 * K m-by-n, S n-by-n, e n closed-loop eigenvalues eig(A - B K).
 * Any of K, S, e may be NULL. CTRL_E_SINGULAR if there is no stabilizing
 * solution. */
int ctrl_lqr(double *K, double *S, ctrl_cplx *e, ctrl_int n, ctrl_int m, const double *A,
             const double *B, const double *Q, const double *R, const double *N,
             int discrete, ctrl_arena *ar);

/* F = expm(A), n-by-n */
int ctrl_expm(double *F, ctrl_int n, const double *A, ctrl_arena *ar);

/* [num, den] = pade(T, N): N-th order Pade approximation of exp(-s T),
 * coefficients in descending powers (N+1 each, den monic), computed in
 * the order of MATLAB's pade.m. T > 0, N >= 0. ([A,B,C,D] = pade(T, N) is
 * the ss realization of this tf, ctrl_tf_to_ss.) */
int ctrl_pade(double *num, double *den, double T, ctrl_int N);

typedef enum {
    CTRL_C2D_ZOH = 0,
    CTRL_C2D_FOH = 1,
    CTRL_C2D_IMPULSE = 2,
    CTRL_C2D_TUSTIN = 3,
    CTRL_C2D_MATCHED = 4    /* zpk SISO only: ctrl_zpk_c2d_matched */
} ctrl_c2d_method;

/* Reasons given through *why with CTRL_E_ARG (MATLAB error ids):
 *   CTRL_DISC_POLE_Z0        zoh d2c/d2d: pole at z = 0 (ZOHConversion1)
 *   CTRL_DISC_SISO           matched: MIMO model
 *                            (MatchedMethodRequiresSISOModel)
 *   CTRL_DISC_MATCH_Z0       d2c matched: pole or zero at z = 0 (d2c05)
 *   CTRL_DISC_MATCH_NEGPOLE  d2c matched: negative real pole with odd
 *                            multiplicity (d2c04)
 *   CTRL_DISC_MATCH_NEGZERO  d2c matched: the same for a zero (d2c10);
 *                            zeros are checked before poles, as MATLAB */
#define CTRL_DISC_POLE_Z0 1
#define CTRL_DISC_SISO 2
#define CTRL_DISC_MATCH_Z0 3
#define CTRL_DISC_MATCH_NEGPOLE 4
#define CTRL_DISC_MATCH_NEGZERO 5

/* L = logm(A), real principal logarithm (inverse scaling and squaring on
 * the complex Schur form; the real part is returned). CTRL_E_SINGULAR if
 * A has a zero eigenvalue. (ctrl_disc.c) */
int ctrl_logm(double *L, ctrl_int n, const double *A, ctrl_arena *ar);

/* d2c (method ZOH or TUSTIN, prewarp > 0: Tustin with prewarping) and
 * d2d to sample time Ts. why may be NULL. Rules: see ctrl_disc.c. zoh
 * makes descriptor models explicit; Tustin keeps E. */
int ctrl_ss_d2c(ctrl_ss *out, const ctrl_ss *s, ctrl_c2d_method method, double prewarp,
                int *why, ctrl_arena *ar);
int ctrl_ss_d2d(ctrl_ss *out, const ctrl_ss *s, double Ts, ctrl_c2d_method method,
                double prewarp, int *why, ctrl_arena *ar);

/* Tustin d2c / d2d of zpk models: zeros and poles mapped (as MATLAB);
 * excess poles of the discrete model give zeros at s = c. */
int ctrl_zpk_d2c_tustin(ctrl_zpk *out, const ctrl_zpk *h, double prewarp, ctrl_arena *ar);
int ctrl_zpk_d2d_tustin(ctrl_zpk *out, const ctrl_zpk *h, double Ts, double prewarp,
                        ctrl_arena *ar);

/* matched pole-zero method (SISO zpk): roots mapped by z = exp(s Ts)
 * (c2d) or s = log(z)/Ts (d2c); c2d adds max(0, np - nz - 1) zeros at
 * z = -1; the gain matches at s = 0, or at s = 1e-3/Ts when a root is at
 * s = 0 (z = 1). */
int ctrl_zpk_c2d_matched(ctrl_zpk *out, const ctrl_zpk *h, double Ts, int *why,
                         ctrl_arena *ar);
int ctrl_zpk_d2c_matched(ctrl_zpk *out, const ctrl_zpk *h, int *why, ctrl_arena *ar);

/* Discretize a continuous model with sample time Ts. prewarp > 0 gives
 * Tustin with frequency prewarping at that frequency (rad/s). Descriptor
 * models with an invertible E are made explicit first. */
int ctrl_ss_c2d(ctrl_ss *out, const ctrl_ss *s, double Ts, ctrl_c2d_method method,
                double prewarp, ctrl_arena *ar);

/* c2d of a zpk model with Tustin (prewarp > 0: prewarping), as MATLAB:
 * every zero and pole is mapped by z = (c + s)/(c - s), c = 2/Ts or
 * prewarp/tan(prewarp*Ts/2), in the given order; np - nz zeros (or
 * nz - np poles) at z = -1 are appended; k <- k prod(c - z)/prod(c - p). */
int ctrl_zpk_c2d_tustin(ctrl_zpk *out, const ctrl_zpk *h, double Ts, double prewarp,
                        ctrl_arena *ar);

/* Invariant zeros (finite values where the system pencil loses rank below
 * its normal rank). z: room for nx entries; *nz count; *nrank normal rank
 * of the transfer matrix (NULL allowed). Descriptor models with singular E
 * are supported for square systems only (CTRL_E_NOTIMPL otherwise). */
int ctrl_ss_tzero(ctrl_cplx *z, ctrl_int *nz, ctrl_int *nrank, const ctrl_ss *s,
                  ctrl_arena *ar);

/* Natural frequency wn, damping zeta and poles p (nx entries each), sorted
 * by increasing wn. Discrete poles use s = log(z)/Ts (Ts = 1 if
 * unspecified). */
int ctrl_ss_damp(double *wn, double *zeta, ctrl_cplx *p, ctrl_int *np, const ctrl_ss *s,
                 ctrl_arena *ar);

/* Peak gain of the frequency response over all frequencies, or over
 * band = [wmin, wmax] (rad/TimeUnit; NULL = all), and a frequency where it
 * is attained (Inf: at infinite frequency). tol: relative accuracy of the
 * search (the result is polished to near machine precision); <= 0 gives
 * MATLAB's default 0.01. A pole on the stability boundary gives Inf at its
 * frequency. Unstable models give the L-infinity norm, as MATLAB does.
 * Descriptor models need an invertible E (CTRL_E_NOTIMPL otherwise). */
int ctrl_ss_peakgain(double *gpk, double *fpk, const ctrl_ss *s, double tol,
                     const double *band, ctrl_arena *ar);

/* Frequencies (rad/TimeUnit, ascending; discrete: up to pi/Ts) where the
 * largest singular value of the frequency response crosses g > 0, as
 * getGainCrossover; a frequency where several singular values tied with
 * the largest equal g is listed once for each, as MATLAB lists it. wc: room
 * for 2*nx + ny + nu entries. Descriptor and improper models are
 * supported. */
int ctrl_ss_gaincross(double *wc, ctrl_int *nc, const ctrl_ss *s, double g, ctrl_arena *ar);
/* ctrl extension, getGainCrossover(sys, g, 'all'): the frequencies where any
 * singular value of the frequency response equals g > 0 (ascending; at
 * equal frequencies by index), ks[i] the 1-based index of that singular
 * value (1: the largest). A frequency where two singular values equal g is
 * listed once for each. wc, ks: room for 2*nx + ny + nu entries. */
int ctrl_ss_gaincross_all(double *wc, ctrl_int *ks, ctrl_int *nc, const ctrl_ss *s, double g,
                          ctrl_arena *ar);

/* bandwidth(sys, drop) of a SISO model (CTRL_E_DIM otherwise): the first
 * frequency where the gain falls drop dB (drop < 0) below the DC gain; Inf
 * if it never does, NaN for an infinite (or zero) DC gain. */
int ctrl_ss_bandwidth(double *fb, const ctrl_ss *s, double drop, ctrl_arena *ar);

/* allmargin of one feedback loop (negative unity feedback). s square; for
 * MIMO models loop k is broken with the other loops closed (MATLAB's
 * loop-at-a-time margins). Arrays (row vectors in MATLAB) are allocated in
 * the arena and stay valid after the call:
 *   gm/wgm  gain margins and their frequencies (phase crossings, and the
 *           limits w -> 0 and w -> Inf / Nyquist where the phase tends to
 *           -180 mod 360)
 *   pm/wpm  phase margins (degrees, in [-180, 180)) at the gain crossovers
 *   dm/wdm  delay margins (time units; discrete: sample periods), plus
 *           MATLAB's extra entries: 0 at Inf if |G(Inf)| > 1; discrete:
 *           1 at pi/Ts when one sample of delay destabilizes the loop
 *   stable  closed loop feedback(s, eye) stable
 * Discrete models with a pole at z = -1: CTRL_E_NOTIMPL. */
typedef struct {
    ctrl_int ngm, npm, ndm;
    double *gm, *wgm, *pm, *wpm, *dm, *wdm;
    int stable;
} ctrl_margins;

int ctrl_ss_allmargin(ctrl_margins *m, const ctrl_ss *s, ctrl_int loop, ctrl_arena *ar);

/* Step response at t_k = k dt, k = 0..nt-1 (unit step on each input at
 * t = 0, zero initial state). Continuous models: exact (ZOH at dt);
 * discrete: dt is not used (one sample per step). y: nt*ny*nu,
 * y[k + nt*(i + ny*j)]; x (NULL: not wanted): nt*nx*nu states of the
 * explicit model, nx from ctrl_ss_step_nx (a descriptor model with a
 * singular E has its reduced explicit state). CTRL_E_IMPROPER for
 * improper models. */
int ctrl_ss_step(double *y, double *x, const ctrl_ss *s, double dt, ctrl_int nt,
                 ctrl_arena *ar);
int ctrl_ss_step_nx(ctrl_int *nx, const ctrl_ss *s, ctrl_arena *ar);
/* Step response with a response configuration (stepDataOptions
 * InputOffset / StepAmplitude, RespConfig and the R2026b name-value
 * arguments Bias / Amplitude / Delay / InitialState-InitialCondition):
 * the response of input channel j to u(t) = U for t < Td and U + dU_j e_j
 * for t >= Td (U, dU: nu values; NULL: 0 and 1), from x(0) = x0 (nx
 * values of the explicit model; CTRL_E_NOTIMPL when making the model
 * explicit removed states) or, x0 NULL, from the steady state for the
 * bias (A x + B U = 0, discrete x = A x + B U; minimum-norm least squares
 * when singular). Continuous: exact for this piecewise-constant input
 * (the interval that contains Td is split); discrete: the input changes
 * at the first sample k Ts >= Td. Layout of y and x as ctrl_ss_step. */
int ctrl_ss_step_cfg(double *y, double *x, const ctrl_ss *s, double dt, ctrl_int nt,
                     const double *U, const double *dU, double Td, const double *x0,
                     ctrl_arena *ar);

/* MATLAB's time grid t = (0:nt-1)*dt of step(sys) (tfinal <= 0) or
 * step(sys, tfinal); *ninfo is the number of samples stepinfo(sys) uses.
 * The time step and the Tfinal grid follow MATLAB; the automatic horizon
 * of stable models is provisional (see ctrl_time.c). */
int ctrl_ss_stepgrid(double *dt, ctrl_int *nt, ctrl_int *ninfo, const ctrl_ss *s,
                     double tfinal, ctrl_arena *ar);

/* stepinfo characteristics of one response. trans is the settling time
 * of the peak-error band (ST max|y - yfinal|): MATLAB's SettlingTime
 * before R2021b, its TransientTime from R2021b on. */
typedef struct {
    double rise, settle, smin, smax, overshoot, undershoot, peak, tpeak;
    double trans;
} ctrl_stepinfo;

/* definitions of the characteristics (MATLAB's, by release):
 * CTRL_SI_PRE2021B  rise from y(0) to yfinal, SettlingTime of the band
 *                   ST max|y - yfinal|, Peak max|y|;
 * CTRL_SI_R2021B    rise from yinit to yfinal, SettlingTime of the band
 *                   ST |yfinal - yinit| (NaN when yfinal = yinit and
 *                   the response does not end there),
 *                   TransientTime of the band ST max|y - yfinal|, Peak
 *                   max|y - yinit|, overshoot and undershoot of
 *                   (y - yinit)/(yfinal - yinit). yinit = 0 for models. */
#define CTRL_SI_PRE2021B 0
#define CTRL_SI_R2021B   1
/* flag added to the mode for the data form stepinfo(y, ...): a response
 * with yfinal equal to its base (y(1) before R2021b) has RiseTime NaN and
 * the settling range of all samples; stepinfo(sys) of a static model has
 * RiseTime 0 (MATLAB R2019b) */
#define CTRL_SI_DATA     2

/* stepinfo(y, t, yfinal, 'SettlingTimeThreshold', st, 'RiseTimeLimits', rt)
 * for one response of ns samples; discrete != 0: staircase (no
 * interpolation), as stepinfo(sys) for discrete models. A non-finite
 * yfinal gives NaN and an infinite peak. */
void ctrl_stepinfo_data(ctrl_stepinfo *si, const double *y, const double *t, ctrl_int ns,
                        double yfinal, double st, const double rt[2], int discrete);
/* the same with yinit and the definitions of mode (CTRL_SI_*); with
 * CTRL_SI_PRE2021B yinit is not used */
void ctrl_stepinfo_data_v(ctrl_stepinfo *si, const double *y, const double *t, ctrl_int ns,
                          double yfinal, double yinit, double st, const double rt[2],
                          int discrete, int mode);

/* stepinfo(sys) as MATLAB computes it: the samples of its automatic time
 * grid (ctrl_ss_stepgrid) through ctrl_stepinfo_data. si[i + ny*j] for
 * each I/O pair; unstable models give NaN and an infinite peak. */
int ctrl_ss_stepinfo_grid(ctrl_stepinfo *si, const ctrl_ss *s, double st, const double rt[2],
                          ctrl_arena *ar);
int ctrl_ss_stepinfo_grid_v(ctrl_stepinfo *si, const ctrl_ss *s, double st, const double rt[2],
                            int mode, ctrl_arena *ar);

/* stepinfo(sys) of the exact step response, independent of any time grid
 * (ctrl_stepinfo.c): the characteristics are those of the continuous
 * response itself, followed until every mode has died out, on a grid that
 * adapts to the live modes of each input (fast channels at their own
 * resolution, slow ones to their end); extrema, the rise crossings and the
 * settling exit are located to rounding. Discrete models: their samples,
 * as MATLAB, followed to the end. A response that approaches its final
 * value without exceeding it has its peak |yfinal| at PeakTime = Inf.
 * Unstable models give NaN and an infinite peak; static models and modes
 * too lightly damped to follow (more than SI_CAP samples) fall back to
 * ctrl_ss_stepinfo_grid. */
int ctrl_ss_stepinfo(ctrl_stepinfo *si, const ctrl_ss *s, double st, const double rt[2],
                     ctrl_arena *ar);
/* the same with the definitions of mode (CTRL_SI_*) */
int ctrl_ss_stepinfo_v(ctrl_stepinfo *si, const ctrl_ss *s, double st, const double rt[2],
                       int mode, ctrl_arena *ar);

/* prescale: scaled model *out and its scalings (powers of 2, nx each):
 * out = (diag(SL) A diag(SR), diag(SL) B, C diag(SR), D, diag(SL) E diag(SR));
 * SL = 1 ./ SR for explicit models. band = {fmin, fmax} (rad/TimeUnit) is
 * the focus of the accuracy, NULL for the band of the poles. The rule (a
 * frequency-focused scaling that minimizes an error bound of the frequency
 * response, not MATLAB's) is in ctrl_scale.c. */
int ctrl_ss_prescale(ctrl_ss *out, double *SL, double *SR, const ctrl_ss *s,
                     const double *band, ctrl_arena *ar);
/* frequencies of the accuracy report: decades of band = {fmin, fmax} (ends
 * included); band NULL: 1e-5 ... 1e3, 2e4 (pi/Ts at most); at most maxw */
int ctrl_ss_prescale_freqs(double *w, ctrl_int *nw, ctrl_int maxw, const ctrl_ss *s,
                           const double *band, ctrl_arena *ar);
/* relative accuracy bound of the frequency response at w (rad/TimeUnit):
 * eps (|C R| |zE - A| |X| + |C R| |B| + |C| |X|) / |H| (Frobenius norms),
 * R = (zE - A)^-1, X = R B, H = C X + D; Inf at a pole */
int ctrl_ss_relacc(double *relacc, const ctrl_ss *s, ctrl_int nw, const double *w,
                   ctrl_arena *ar);

/* MATLAB's automatic frequency grid (rad/TimeUnit, increasing) of
 * freqresp(sys) and sigma(sys) (range NULL) or sigma(sys, {wmin, wmax})
 * (range = {wmin, wmax}) for a model with the nr poles and zeros r (both
 * members of complex pairs) and sample time Ts. focus: {lo, hi} (log10,
 * before rounding out to powers of 10) of a continuous automatic grid
 * (discrete: only lo is used), or NULL for the hull of the mode bands (ss
 * models). xw[0..nxw-1]: further
 * frequencies of the automatic grid (freqresp: the phase extrema; NULL/0
 * for none), kept inside its focus. *w is allocated from the arena (the
 * work space above it is released). ctrl_fgrid.c lists the measured rules
 * and the provisional ones. */
int ctrl_freqgrid(double **w, ctrl_int *nw, const ctrl_cplx *r, ctrl_int nr, double Ts,
                  const double *range, const double *focus, const double *xw, ctrl_int nxw,
                  ctrl_arena *ar);
/* focus of one continuous I/O pair of a tf/zpk model, G = prod(s - z) /
 * prod(s - p) (log10 rad/TimeUnit, not rounded): f[0] = min(first w where
 * |G(jw)/Glf(jw) - 1| > 0.0548, rmin/sqrt(10)), f[1] = max(last w where
 * |G(jw)/Ghf(jw) - 1| > 0.0548, rmax sqrt(10)); Glf, Ghf: the low- and
 * high-frequency asymptotes; rmin, rmax: the smallest and largest root
 * magnitudes. Roots at 0 (below 1e3 eps max(1, scale, |roots|)) or
 * infinity belong to the asymptotes; *found = 0 if no root is left. */
int ctrl_freqfocus(double *f, int *found, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p,
                   ctrl_int np, double scale, ctrl_arena *ar);
/* low end of the focus of one discrete I/O pair (sample time Ts) of a
 * tf/zpk model, G = prod(z - zk) / prod(z - pk): *lo = log10(t / Ts) for
 * the first t in (0, pi] where |G(e^jt)/G(1) - 1| > 0.0548 (roots at z = 1
 * are part of G's low-frequency asymptote); *found = 0 if there is none. */
int ctrl_freqfocus_d(double *lo, int *found, const ctrl_cplx *z, ctrl_int nz, const ctrl_cplx *p,
                     ctrl_int np, double Ts, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_ANALYSIS_H */
