/*
 * ctrl_zpk.h - zero-pole-gain models (MATLAB zpk) in the ctrl library.
 *
 * Storage follows MATLAB: zeros and poles of every entry are kept in the
 * order given; k is the gain matrix.
 */
#ifndef CTRL_ZPK_H
#define CTRL_ZPK_H

#include "ctrl/ctrl.h"
#include "ctrl/ctrl_ss.h"
#include "ctrl/ctrl_tf.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    ctrl_int ny, nu;       /* outputs, inputs                                 */
    double Ts;             /* sample time                                     */
    ctrl_int *nz, *np;     /* ny*nu (column-major): zeros / poles per entry   */
    ctrl_int *zoff, *poff; /* ny*nu: offsets into z / p                       */
    ctrl_cplx *z, *p;      /* all zeros, all poles                            */
    double *k;             /* ny*nu gains                                     */
} ctrl_zpk;

/* Create from per-entry lists (entries in column-major order). Complex
 * values must come in conjugate pairs (CTRL_E_ARG otherwise). */
int ctrl_zpk_create(ctrl_zpk *h, ctrl_int ny, ctrl_int nu,
                    const ctrl_int *nz, const ctrl_cplx *z,
                    const ctrl_int *np, const ctrl_cplx *p,
                    const double *k, double Ts, ctrl_arena *ar);

/* tf(sys): num = k*poly(z), den = poly(p) for every entry */
int ctrl_zpk_to_tf(ctrl_tf *g, const ctrl_zpk *h, ctrl_arena *ar);

/* 1 if some entry with nonzero gain has more zeros than poles */
int ctrl_zpk_is_improper(const ctrl_zpk *h);

/* ss(sys), MATLAB R2019b realization.
 *  - SISO entries: element-wise identical to MATLAB (cascade of first- and
 *    second-order sections; see ctrl_zpk.c).
 *  - MIMO: realized column by column (or row by row, as for tf); entries
 *    with distinct pole sets are element-wise identical to MATLAB. Entries
 *    of a column that share an identical pole set share states (same
 *    order as MATLAB, same I/O behaviour) but MATLAB's state scaling for
 *    such groups is not reproduced yet.
 *  - Improper models: descriptor model with MATLAB's order and I/O
 *    (through the tf form). */
int ctrl_zpk_to_ss(ctrl_ss *out, const ctrl_zpk *h, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_ZPK_H */
