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
#include "ctrl/ctrl_lft.h"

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
#define CTRL_MU_OPT_FAST   1u   /* 'f': with real blocks Osborne scaling only,
                                       no optimization; complex structures
                                       use the default (fast) path        */
#define CTRL_MU_OPT_UPPER  2u   /* 'U': power-iteration lower bound without
                                       restarts (MATLAB: cheap lower bound)   */
#define CTRL_MU_OPT_NOLB   4u   /* internal (frequency sweeps): no lower-bound
                                       iteration; the lower bound is only
                                       that of the scaled singular vector     */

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

/* ---- mussv of a model (ctrl_robstab.c; ctrl extension) -------------------
 * Peak over all frequencies of mu(G(jw)) for the block structure b
 * (G: ny = b->nr, nu = b->nc; continuous or discrete; stable or not; a
 * descriptor model must be proper). MATLAB's mussv(sys, blk) gives the
 * bounds at the points of its frequency grid only; this function is the
 * guaranteed version of their maximum:
 *   bnds[0]: mu(G(jw)) <= bnds[0] at every frequency, w = Inf included,
 *            when cert = 1 (complex blocks; Hamiltonian level sets of a
 *            constant D-scaled gain cover the whole axis, at a cost of at
 *            most 1e-4 against the bound at Frequency). With real blocks,
 *            poles on the axis or when the cover fails: cert = 0 and
 *            bnds[0] is the peak of the sweep (grid + local refinement).
 *   bnds[1]: lower bound of mu at Frequency (so bnds[1] <= sup mu).
 * VDelta (optional, nc-by-nr): the destabilizing perturbation at
 * Frequency, sigma_max(VDelta) = 1/bnds[1]. */
typedef struct {
    double bnds[2];
    double Frequency;   /* rad/TimeUnit; Inf: the infinite frequency; NaN when mu = 0 */
    int cert;
} ctrl_mupeak;

int ctrl_mussv_peak(ctrl_mupeak *r, ctrl_cplx *VDelta, const ctrl_ss *G, const ctrl_mublk *b,
                    ctrl_arena *ar);

/* loopsens(P, C) (ctrl_lft.c): out[0..5] = Si, Ti, So, To, PSi, CSo of
 * the negative-feedback loop of P (ny-by-nu) and C (nu-by-ny):
 *   Si = (I + CP)^-1, Ti = CP(I + CP)^-1, So = (I + PC)^-1,
 *   To = PC(I + PC)^-1, PSi = P Si, CSo = C So.
 * Every output is the full closed loop (states [xP; xC], MATLAB's order
 * and realization; blocks of P then C); plain inputs give plain outputs.
 * Li = C*P and Lo = P*C are ordinary products (ctrl_sys_mtimes /
 * ctrl_lft_mtimes). */
int ctrl_lft_loopsens(ctrl_lft *out, const ctrl_lft *P, const ctrl_lft *C, ctrl_arena *ar);
/* the same loop: [uP; uC] (the signals after the injection points) for
 * the injections [di; do] at the plant input and output,
 * [[Si, -CSo]; [PSi, So]] (ctrl_lft.c) */
int ctrl_lft_loopio(ctrl_lft *out, const ctrl_lft *P, const ctrl_lft *C, ctrl_arena *ar);

/* ---- disk margins (ctrl_robstab.c) ---------------------------------------
 * MATLAB diskmargin, skew sigma (MATLAB's second argument; 0 = balanced).
 * Fields as MATLAB's struct: GainMargin [gmin gmax], PhaseMargin [-pm pm]
 * (degrees), DiskMargin (= LowerBound), LowerBound / UpperBound (equal
 * for one channel; mu bounds for several), Frequency (rad/TimeUnit; NaN
 * when the closed loop is unstable: margins 0). */
typedef struct {
    double GainMargin[2];
    double PhaseMargin[2];
    double DiskMargin, LowerBound, UpperBound, Frequency;
    int cert;   /* ctrl extension: 1 when LowerBound holds at every
                   frequency (frequency-interval certificate; one channel:
                   Hamiltonian check of the peak gain to 1e-9), 0 when it
                   only holds on the frequencies examined */
} ctrl_diskm;

/* GainMargin, PhaseMargin and DiskMargin of the disk with size alpha */
void ctrl_diskm_fill(ctrl_diskm *r, double alpha, double sigma);

/* [DM, MM] = diskmargin(L, sigma): L square (n-by-n), negative feedback
 * u = -L u. dm: n loop-at-a-time margins (others closed), mm: all
 * channels at once (= dm[0] for n = 1). Either may be NULL. */
int ctrl_diskmargin(ctrl_diskm *dm, ctrl_diskm *mm, const ctrl_ss *L, double sigma,
                    ctrl_arena *ar);
/* MMIO = diskmargin(P, C, sigma): independent disk perturbations at all
 * plant inputs and outputs at once */
int ctrl_diskmargin_io(ctrl_diskm *mmio, const ctrl_ss *P, const ctrl_ss *C, double sigma,
                       ctrl_arena *ar);
/* the same with the destabilizing disk perturbations (complex, at the
 * margin's Frequency; 0 when there is none): ddm[i] (optional, n) of loop
 * i alone, dmm (optional, n) of all loops at once, dio (optional, nu + ny:
 * plant inputs, then outputs). With S the injection-to-loop-signal map,
 * det(I - (S - aI) diag(d)) = 0, a = (1 - sigma)/2; |d| = UpperBound. */
int ctrl_diskmargin_ex(ctrl_diskm *dm, ctrl_diskm *mm, ctrl_cplx *ddm, ctrl_cplx *dmm,
                       const ctrl_ss *L, double sigma, ctrl_arena *ar);
int ctrl_diskmargin_io_ex(ctrl_diskm *mmio, ctrl_cplx *dio, const ctrl_ss *P, const ctrl_ss *C,
                          double sigma, ctrl_arena *ar);
/* WorstPerturbation (MATLAB R2020a): F = diag(f_1, ..., f_n) with
 * f_j(jw0) = (1 + a d_j) / (1 - b d_j), a = (1 - sigma)/2, b = (1 +
 * sigma)/2, realized as f_j = 1 + delta_j / (1 - b delta_j) with delta_j
 * the first-order all-pass interpolant of d_j (|delta_j| = |d_j|, as
 * robstab's wcu); f_j = 1 when d_j = 0. The loop with F inserted has a
 * pole at jw0 (e^(j w0 Ts)). */
int ctrl_diskm_wp(ctrl_ss *F, const ctrl_cplx *d, ctrl_int n, double w0, double sigma,
                  double Ts, ctrl_arena *ar);
/* robstab's worst-case value of one ultidyn block: Delta(s) with
 * Delta(jw0) = d (ny-by-nu complex, column-major; its largest singular
 * triple) and ||Delta||_inf = ||d||; zero when d = 0 */
int ctrl_robstab_interp(ctrl_ss *out, const ctrl_cplx *d, ctrl_int ny, ctrl_int nu, double w0,
                        double Ts, ctrl_arena *ar);
/* R2020a GainMargin: gmin = (1 - a alpha) / (1 + b alpha), negative when
 * the loop tolerates a sign change (ctrl_diskm_fill keeps R2019b's
 * max(gmin, 0)) */
void ctrl_diskm_gmin(ctrl_diskm *r, double sigma);

/* ---- robstab (ctrl_robstab.c) ---------------------------------------------
 * Robust stability margin of an uncertain model g (uss or genss). Tunable
 * and analysis-point blocks are folded at their current value (MATLAB:
 * "robstab uses the current value of any tunable blocks and folds them
 * into the known part of the model"); the ultidyn blocks are the
 * uncertainty (each occurring once; repeated: CTRL_E_NOTIMPL). bound[b]:
 * the Bound of block b (g->blk order, entries of other blocks unused;
 * NULL = 1). The margin is the largest
 * factor k such that the loop is stable for all ||Delta_b||_inf < k
 * bound_b: LowerBound = 1/peak mu upper bound, UpperBound = 1/mu lower
 * bound at CriticalFrequency (0, 0, NaN for an unstable nominal model;
 * Inf when no perturbation destabilizes). LowerBound is certified over all
 * frequencies (cert = 1): the whole axis is covered by intervals on which
 * a constant D-scaled gain stays below 1/LowerBound (Hamiltonian level
 * sets); it costs at most 1e-4 against the bound at the critical
 * frequency. wcu (optional, g->nblk models):
 * a destabilizing perturbation of size UpperBound*bound_b, stable, with
 * the value at CriticalFrequency that makes the loop singular (static 0
 * when there is none). */
typedef struct {
    double LowerBound, UpperBound, CriticalFrequency;
    int cert;   /* ctrl extension: 1 when LowerBound holds at every
                   frequency (see ctrl_diskm) */
} ctrl_stabmarg;

int ctrl_robstab(ctrl_stabmarg *sm, ctrl_ss *wcu, const ctrl_lft *g, const double *bound,
                 ctrl_arena *ar);
/* robstab with options. scale (NULL = 1): factors on the bounds (g->blk
 * order; the Sensitivity option enlarges one block's uncertainty). band
 * (NULL: every frequency): robstab(usys, {wmin, wmax}), the margin over
 * 0 <= wmin <= w <= wmax (Inf allowed; CTRL_E_ARG otherwise), certified on
 * that interval. wcu entries of blocks that are not ultidyn: static 0. */
int ctrl_robstab_ex(ctrl_stabmarg *sm, ctrl_ss *wcu, const ctrl_lft *g, const double *bound,
                    const double *scale, const double *band, ctrl_arena *ar);
/* margins at the frequencies w[0..nw-1] (rad/TimeUnit, >= 0; robstab(usys,
 * w) = robstab(ufrd(usys, w)) and the VaryFrequency grid): lbw[k] <=
 * margin at w[k] <= ubw[k] (1 / the mu bounds; Inf without uncertainty).
 * No stability test enters the bounds (MATLAB assumes a nominally stable
 * frequency-response model); *stable (optional) reports it. wcu
 * (optional, nw * g->nblk models, frequency k at wcu + k * g->nblk): the
 * destabilizing perturbation at each frequency (static 0 when there is
 * none). */
int ctrl_robstab_freq(double *lbw, double *ubw, ctrl_ss *wcu, int *stable, const ctrl_lft *g,
                      const double *bound, const double *scale, const double *w, ctrl_int nw,
                      ctrl_arena *ar);
/* the VaryFrequency grid (robOptions): MATLAB's automatic sigma grid of
 * the nominal model (band: within [band[0], band[1]]) with the critical
 * frequency sm->CriticalFrequency (when finite; sm may be NULL) added;
 * ascending, from the arena. The grid points are provisional (MATLAB
 * picks its own; it guarantees only that the critical frequency is one). */
int ctrl_robstab_grid(double **w, ctrl_int *nw, const ctrl_lft *g, const ctrl_stabmarg *sm,
                      const double *band, ctrl_arena *ar);
/* the Sensitivity option: sens[b] (g->blk order; NaN for blocks that are
 * not ultidyn) = 100 (m0 - m_b) / m0 / (pct / 100), m_b the margin with
 * block b's bound enlarged by pct percent (robOptions SensitivityPercent,
 * MATLAB default 25): the lower bound of ctrl_robstab_ex (band) or, with
 * w (nw points), the smallest lower bound of ctrl_robstab_freq. m0: the
 * margin without enlargement (Inf: 0 when m_b is Inf too; 0: NaN). The
 * use of the lower bound is provisional (MATLAB does not document it). */
int ctrl_robstab_sens(double *sens, const ctrl_lft *g, const double *bound, const double *band,
                      const double *w, ctrl_int nw, double pct, double m0, ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_ROBUST_H */
