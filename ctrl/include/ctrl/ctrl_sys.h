/*
 * ctrl_sys.h - class-dispatching layer over ss, tf and zpk models
 * (MATLAB precedence: tf < zpk < ss; the lower-class operand is converted
 * to the higher class before the operation).
 *
 * Rules implemented for tf and zpk (from the R2019b reference data):
 *   tf  plus/minus : n1*d2 +- n2*d1 over d1*d2 (no cancellation)
 *   tf  mtimes     : n1*n2 over d1*d2; MIMO entries summed with plus
 *   zpk mtimes     : Z = [Z1; Z2], P = [P1; P2], K = K1*K2
 *   zpk plus/minus : P = [P1; P2], Z = roots of the summed numerator,
 *                    K = its leading coefficient (zero order may differ
 *                    from MATLAB's)
 *   feedback (SISO): tf  n1*d2 / (d1*d2 - sign*n1*n2)
 *                    zpk Z = [Z1; P2], P = roots(...), K = K1
 *   inv (SISO)     : swap numerator / denominator (zeros / poles)
 *   MIMO feedback, MIMO inv and lft of tf/zpk go through ss and back.
 * A SISO operand that does not conform is expanded entry-wise (tf/zpk)
 * or as described in ctrl_ss.h (ss).
 */
#ifndef CTRL_SYS_H
#define CTRL_SYS_H

#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_tf.h"
#include "ctrl/ctrl_zpk.h"
#include "ctrl/ctrl_conv.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CTRL_CLS_TF = 1, CTRL_CLS_ZPK = 2, CTRL_CLS_SS = 3 } ctrl_class;

typedef struct {
    ctrl_class cls;   /* which member is valid */
    ctrl_ss ss;
    ctrl_tf tf;
    ctrl_zpk zpk;
} ctrl_sys;

void ctrl_sys_wrap_ss(ctrl_sys *s, const ctrl_ss *m);
void ctrl_sys_wrap_tf(ctrl_sys *s, const ctrl_tf *m);
void ctrl_sys_wrap_zpk(ctrl_sys *s, const ctrl_zpk *m);
ctrl_int ctrl_sys_ny(const ctrl_sys *s);
ctrl_int ctrl_sys_nu(const ctrl_sys *s);
double ctrl_sys_ts(const ctrl_sys *s);

/* static gain D (ny-by-nu) as a model of class cls */
int ctrl_sys_static(ctrl_sys *out, ctrl_class cls, ctrl_int ny, ctrl_int nu, const double *D,
                    double Ts, ctrl_arena *ar);
/* conversion to a class (ss(), tf(), zpk()) */
int ctrl_sys_convert(ctrl_sys *out, const ctrl_sys *a, ctrl_class cls, ctrl_arena *ar);

int ctrl_sys_plus  (ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_minus (ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_mtimes(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_uminus(ctrl_sys *out, const ctrl_sys *a, ctrl_arena *ar);
int ctrl_sys_inv   (ctrl_sys *out, const ctrl_sys *a, ctrl_arena *ar);
int ctrl_sys_mpower(ctrl_sys *out, const ctrl_sys *a, int k, ctrl_arena *ar);
int ctrl_sys_horzcat(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_vertcat(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_append (ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);
int ctrl_sys_subsys (ctrl_sys *out, const ctrl_sys *a, ctrl_int nr, const ctrl_int *rows,
                     ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar);
/* feedback(a, b, sign) with all channels (index forms: use ss) */
int ctrl_sys_feedback(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, double sign,
                      ctrl_arena *ar);
int ctrl_sys_series  (ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);

/* order(sys): number of states of MATLAB's state-space realization */
ctrl_int ctrl_sys_order(const ctrl_sys *s, ctrl_arena *ar);
/* isproper(sys) for tf/zpk (no entry with more zeros than poles); explicit
 * ss models are proper; descriptor models: 1 if the realization has no
 * polynomial part (finite gain at infinity) */
int ctrl_sys_isproper(const ctrl_sys *s, ctrl_arena *ar);
int ctrl_sys_parallel(ctrl_sys *out, const ctrl_sys *a, const ctrl_sys *b, ctrl_arena *ar);

/* ctrl_freqgrid (ctrl_analysis.h) for a model (ctrl_fgrid.c). kind
 * CTRL_FG_SIGMA: ss models use their poles and invariant zeros, tf/zpk the
 * zeros and poles of every I/O pair; CTRL_FG_FREQRESP: the zeros and poles
 * of every I/O pair (ss: zpk(sys)) and, for a continuous model, the
 * frequencies where the phase of a pair is stationary */
#define CTRL_FG_SIGMA    0
#define CTRL_FG_FREQRESP 1
int ctrl_sys_freqgrid(double **w, ctrl_int *nw, const ctrl_sys *x, const double *range, int kind,
                      ctrl_arena *ar);
/* frequency grid of mussv(sys) (rad/TimeUnit, ascending; ctrl_fgrid.c) */
int ctrl_sys_mugrid(double **w, ctrl_int *nw, const ctrl_sys *x, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_SYS_H */
