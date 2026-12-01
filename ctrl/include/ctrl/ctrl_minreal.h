/*
 * ctrl_minreal.h - minreal for ss, tf and zpk (MATLAB semantics).
 *
 * tol < 0 selects MATLAB's default sqrt(eps).
 *   zpk: in every entry each zero (in order) cancels the closest remaining
 *        pole with |z - p| <= tol*max(1,|p|); remaining zeros and poles keep
 *        their order; the gain is unchanged.
 *   tf : through zpk (roots), then back to tf (k*poly(z) / poly(p)).
 *   ss : orthogonal controllability then observability staircase with rank
 *        threshold tol*norm([A B],1) (resp. tol*norm([A' C'],1)); the
 *        realization differs from MATLAB's, the order and I/O agree except
 *        for modes within a few orders of magnitude of the threshold.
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
