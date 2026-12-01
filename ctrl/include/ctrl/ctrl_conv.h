/*
 * ctrl_conv.h - conversions between ss, tf and zpk (MATLAB semantics).
 *
 *   ctrl_roots      MATLAB roots(c): eigenvalues of the companion matrix
 *                   (LAPACK dgeev, balanced), zero roots appended last.
 *   ctrl_tf_to_zpk  zpk(tf):  z = roots(num), p = roots(den),
 *                   k = num(first nonzero) / den(first nonzero).
 *   ctrl_ss_to_zpk  zpk(ss):  per I/O pair, structurally minimal
 *                   subsystem (sminreal); p = eig(A) (or finite eig(A,E)),
 *                   z = finite transmission zeros, k from the first
 *                   nonzero Markov parameter (explicit) or by evaluation
 *                   (descriptor).
 *   ctrl_ss_to_tf   tf(ss):   per entry k*poly(z) / poly(p).
 * Pole/zero order may differ from MATLAB's in the last digits and, for
 * zeros, in order; coefficients agree to working precision.
 */
#ifndef CTRL_CONV_H
#define CTRL_CONV_H

#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_tf.h"
#include "ctrl/ctrl_zpk.h"

#ifdef __cplusplus
extern "C" {
#endif

/* r must hold len-1 values; *nr receives the number of roots */
int ctrl_roots(const double *c, ctrl_int len, ctrl_cplx *r, ctrl_int *nr, ctrl_arena *ar);

int ctrl_tf_to_zpk(ctrl_zpk *h, const ctrl_tf *g, ctrl_arena *ar);
int ctrl_ss_to_zpk(ctrl_zpk *h, const ctrl_ss *s, ctrl_arena *ar);
int ctrl_ss_to_tf(ctrl_tf *g, const ctrl_ss *s, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_CONV_H */
