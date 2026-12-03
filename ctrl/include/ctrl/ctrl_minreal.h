/*
 * ctrl_minreal.h - minreal for ss, tf and zpk (MATLAB semantics).
 *
 * tol < 0 selects MATLAB's default sqrt(eps).
 *   zpk: in every entry each zero (in order) cancels the closest remaining
 *        pole with |z - p| <= tol*max(1,|p|); remaining zeros and poles keep
 *        their order; the gain is unchanged.
 *   tf : through zpk (roots), then back to tf (k*poly(z) / poly(p)).
 *   ss : PBH test per eigenvalue cluster (unobservable modes first, then
 *        the uncontrollable ones of the rest) with the threshold
 *        10*tol*(norm(A,1)+norm(B,1)) (dually for C), fitted to MATLAB's
 *        decisions; removal by orthogonal projection. The model is
 *        returned unchanged when nothing is removed (as MATLAB); otherwise
 *        the realization differs from MATLAB's, the I/O agrees.
 * Descriptor (dss) models: CTRL_E_IMPROPER (MATLAB errors for improper
 * state-space models); improper tf/zpk are fine (pole-zero cancellation).
 */
#ifndef CTRL_MINREAL_H
#define CTRL_MINREAL_H

#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_tf.h"
#include "ctrl/ctrl_zpk.h"

#ifdef __cplusplus
extern "C" {
#endif

int ctrl_ss_minreal(ctrl_ss *out, const ctrl_ss *a, double tol, ctrl_arena *ar);
int ctrl_zpk_minreal(ctrl_zpk *out, const ctrl_zpk *h, double tol, ctrl_arena *ar);
int ctrl_tf_minreal(ctrl_tf *out, const ctrl_tf *g, double tol, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_MINREAL_H */
