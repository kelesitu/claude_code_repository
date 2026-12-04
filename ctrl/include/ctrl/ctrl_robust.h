/*
 * ctrl_robust.h - Robust Control Toolbox functions (Faz0b rows 66-70):
 * structured singular value (mussv, mussvextract), loop sensitivities,
 * disk margins and robust stability.
 *
 * Block structure (MATLAB blk, nblk-by-2):
 *   [r c], c > 0   full complex block Delta_i, r-by-c
 *   [k 0], k > 0   repeated complex scalar delta*I_k (only k = 1 so far)
 *   [-k 0]         repeated real scalar (only k = 1 so far)
 * M is (sum of c) by (sum of r); Delta = blkdiag(Delta_i) is its transpose
 * size, and mu(M) = 1 / min{ max_i sigma(Delta_i) : det(I - M*Delta) = 0 }.
 *
 * muinfo storage follows MATLAB (measured, round 12): dvec, gvec and pvec
 * list the real blocks first and then the complex blocks (each group in
 * blk order); sens is in blk order.
 */
#ifndef CTRL_ROBUST_H
#define CTRL_ROBUST_H

#include "ctrl.h"

#ifdef __cplusplus
extern "C" {
#endif

enum { CTRL_MU_REAL = 0, CTRL_MU_CSCALAR = 1, CTRL_MU_FULL = 2 };

typedef struct {
    ctrl_int nblk;
    ctrl_int nr, nc;        /* M is nr-by-nc                                  */
    ctrl_int nd, ng, np;    /* lengths of dvec, gvec, pvec (one frequency)     */
    ctrl_int nreal;         /* number of real blocks                           */
    ctrl_int *kind;         /* CTRL_MU_REAL / CTRL_MU_CSCALAR / CTRL_MU_FULL   */
    ctrl_int *r, *c;        /* Delta_i is r-by-c                               */
    ctrl_int *ro, *co;      /* first row (grouped by c) / column (by r) in M   */
    ctrl_int *perm;         /* storage order: perm[k] = block index            */
    ctrl_int *poff;         /* offset of block perm[k] in pvec (by k)          */
} ctrl_mublk;

/* parse and validate blk (nblk-by-2, column-major doubles). Repeated
 * scalars with k > 1 give CTRL_E_NOTIMPL. */
int ctrl_mublk_init(ctrl_mublk *b, const double *blk, ctrl_int nblk, ctrl_arena *ar);

/* muinfo for one matrix; the caller provides the arrays (sizes from b) */
typedef struct {
    double bnds[2];     /* [upper lower]                         */
    double *dvec;       /* nd: D scaling per block (stored order) */
    double *gvec;       /* ng: G scaling per real block           */
    ctrl_cplx *pvec;    /* np: destabilizing Delta, block entries */
    double *sens;       /* nblk, blk order                        */
} ctrl_muinfo;

/* options (MATLAB option letters) */
#define CTRL_MU_OPT_FAST   1u   /* 'f': Osborne scaling only, no optimization */
#define CTRL_MU_OPT_UPPER  2u   /* 'U': lower bound from the upper bound's
                                       singular vectors only (no iteration)   */

/* Warm start between neighbouring matrices (frequency sweeps); pass NULL
 * for none. a: nc entries; set have = 0 before the first call. */
typedef struct {
    ctrl_cplx *a;
    int have;
} ctrl_muwarm;

/* mu bounds of the complex nr-by-nc matrix M (column-major) and muinfo.
 * Upper bound: SLICOT AB13MD (Fan-Tits-Doyle D-G scaling) on M padded to
 * square blocks, polished for complex structures; reported as MATLAB does,
 * multiplied by (1 + 5e-7). Lower bound: power iteration (complex blocks)
 * and a real-direction crossing search (real blocks); always certified by
 * the returned Delta (pvec): det(I - M*Delta) = 0, sigma(Delta) = 1/lower. */
int ctrl_mussv(ctrl_muinfo *info, const ctrl_cplx *M, const ctrl_mublk *b,
               unsigned opt, ctrl_muwarm *warm, ctrl_arena *ar);

/* ctrl_mussv for npage matrices M (nr-by-nc-by-npage) with a warm start
 * from page to page; outputs per page, contiguous (MATLAB's 1-by-k-by-N
 * arrays): bnds 2*npage, dvec nd*npage, gvec ng*npage, pvec np*npage,
 * sens nblk*npage. */
int ctrl_mussv_pages(double *bnds, double *dvec, double *gvec, ctrl_cplx *pvec, double *sens,
                     const ctrl_cplx *M, ctrl_int npage, const ctrl_mublk *b, unsigned opt,
                     ctrl_arena *ar);

/* mussvextract for one frequency.
 *   VDelta: nc-by-nr; DL nr-by-nr, DR nc-by-nc, GL nr-by-nr, GM nr-by-nc,
 *   GR nc-by-nc; Dr nr-by-nr, Dc nc-by-nc, Grc nr-by-nc, Gcr nc-by-nr.
 * Any output may be NULL. bnd1 is bnds(1) (used in Grc/Gcr). */
int ctrl_mussvextract(ctrl_cplx *VDelta, double *DL, double *DR, double *GL,
                      double *GM, double *GR, double *Dr, double *Dc,
                      double *Grc, double *Gcr, const ctrl_mublk *b, double bnd1,
                      const double *dvec, const double *gvec, const ctrl_cplx *pvec);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_ROBUST_H */
