/*
 * ctrl_tf.h - transfer function models (MATLAB tf) in the ctrl library.
 *
 * Storage follows MATLAB: every entry (i,j) has a numerator and a
 * denominator of the same length (descending powers of s or z); leading
 * zeros of the denominator are removed and the shorter polynomial is
 * padded with leading zeros. Coefficients are not normalized.
 */
#ifndef CTRL_TF_H
#define CTRL_TF_H

#include "ctrl/ctrl.h"
#include "ctrl/ctrl_ss.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    ctrl_int ny, nu;     /* outputs, inputs                                   */
    double Ts;           /* sample time                                       */
    ctrl_int *len;       /* ny*nu (column-major): coefficients per entry      */
    ctrl_int *off;       /* ny*nu: offset of each entry in num/den            */
    double *num;         /* all numerators, entry by entry                    */
    double *den;         /* all denominators, same layout                     */
} ctrl_tf;

/* Create from per-entry coefficient lists (entries in column-major order):
 * numlen[k], denlen[k] coefficients of entry k, taken consecutively from
 * numc / denc. Applies MATLAB's normalization of the storage.
 * CTRL_E_ARG if a denominator is identically zero. */
int ctrl_tf_create(ctrl_tf *g, ctrl_int ny, ctrl_int nu,
                   const ctrl_int *numlen, const double *numc,
                   const ctrl_int *denlen, const double *denc,
                   double Ts, ctrl_arena *ar);

/* coefficient pointers of entry (i,j) and their common length */
ctrl_int ctrl_tf_entry(const ctrl_tf *g, ctrl_int i, ctrl_int j,
                       const double **num, const double **den);

/* 1 if some entry has a numerator of higher degree than its denominator */
int ctrl_tf_is_improper(const ctrl_tf *g);

/* Number of states of MATLAB's realization (order(sys)), -1 on error.
 * ctrl_tf_order uses a 32 KB stack buffer as scratch; ctrl_tf_order_ar
 * takes the scratch from an arena (large models). */
ctrl_int ctrl_tf_order(const ctrl_tf *g);
ctrl_int ctrl_tf_order_ar(const ctrl_tf *g, ctrl_arena *ar);

/* ss(sys): MATLAB R2019b realization, element-wise identical for proper
 * models (companion blocks per column - or per row when every row shares
 * one denominator and that gives fewer states - balanced by LAPACK dgebal
 * and a power-of-2 B/C shift). Improper models give a descriptor model
 * with MATLAB's order and I/O behaviour (proper part as above plus one
 * nilpotent chain per column for the polynomial part). */
int ctrl_tf_to_ss(ctrl_ss *out, const ctrl_tf *g, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_TF_H */
