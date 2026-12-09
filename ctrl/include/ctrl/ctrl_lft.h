/*
 * ctrl_lft.h - generalized and uncertain models (MATLAB genss, uss) as
 * linear fractional transformations, and connect.
 *
 *   model = lft(M, Delta),  Delta = blkdiag(value_b - offset_b) over the
 *   block occurrences, M: inputs [u; w], outputs [y; z]
 *
 * offset_b is the block value already folded into M (MATLAB's
 * getLFTModel returns H at the current values, so a model rebuilt from it
 * has offset = current value; models built here have offset = 0).
 * Blocks with the same id are the same block (MATLAB: same name); every
 * appearance is an occurrence with its own channels.
 *
 * Block values used by ctrl_lft_value (getValue):
 *   tunableGain: its gain; AnalysisPoint (closed): identity;
 *   ultidyn: nominal value 0 (getValue of uss = NominalValue).
 *
 * Class rule (as MATLAB): any tunable or analysis-point block -> genss;
 * otherwise any uncertain block -> uss; models without blocks keep the
 * class they were given.
 */
#ifndef CTRL_LFT_H
#define CTRL_LFT_H

#include "ctrl/ctrl_ss.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    CTRL_BLK_GAIN = 1,      /* tunableGain   */
    CTRL_BLK_AP = 2,        /* AnalysisPoint */
    CTRL_BLK_ULTIDYN = 3,   /* ultidyn       */
    CTRL_BLK_REALP = 4,     /* realp         */
    CTRL_BLK_DELAY = 5      /* time delay e^{-s tau} (z^{-tau}): 1x1, value =
                               tau; a fixed part of the model (genss/uss with
                               time delays), never tunable or uncertain;
                               delay blocks are the same block when their
                               values are equal (the id is not used)        */
} ctrl_blktype;

typedef struct {
    ctrl_blktype type;
    ctrl_int id;            /* identity (names are resolved by the converter) */
    ctrl_int ny, nu;        /* block output / input sizes                     */
    double *value;          /* ny*nu current value                            */
    double *offset;         /* ny*nu value folded into M, NULL = 0            */
} ctrl_block;

typedef struct {
    ctrl_ss M;              /* inputs [u; w], outputs [y; z]                  */
    ctrl_int ny, nu;        /* external outputs / inputs                      */
    ctrl_int nblk;          /* distinct blocks                                */
    ctrl_block *blk;
    ctrl_int nocc;          /* occurrences, in channel order                  */
    ctrl_int *occ;          /* block index of each occurrence                 */
    int kind;               /* class floor: 0 plain, CTRL_LFT_USS, CTRL_LFT_GENSS
                               (MATLAB keeps genss(ss) a genss without blocks) */
} ctrl_lft;

#define CTRL_LFT_USS 1
#define CTRL_LFT_GENSS 2

/* effective class: max(kind, genss if tunable/AP blocks, uss if uncertain) */
int ctrl_lft_class(const ctrl_lft *g);

int ctrl_lft_from_ss(ctrl_lft *out, const ctrl_ss *s, ctrl_arena *ar);
/* a lone block (tunableGain, AnalysisPoint, ultidyn, realp) */
int ctrl_lft_block(ctrl_lft *out, ctrl_blktype type, ctrl_int id, ctrl_int ny, ctrl_int nu,
                   const double *value, double Ts, ctrl_arena *ar);
/* from MATLAB getLFTModel data: H, and nocc occurrence blocks. MATLAB
 * folds tunable blocks (tunableGain, realp) at their current values into H
 * (offset = value); analysis points and uncertain blocks are not folded
 * (offset = 0). */
int ctrl_lft_from_H(ctrl_lft *out, const ctrl_ss *H, ctrl_int nocc, const ctrl_block *occ_blocks,
                    ctrl_arena *ar);

ctrl_int ctrl_lft_nz(const ctrl_lft *g);   /* total block-input channels  */
ctrl_int ctrl_lft_nw(const ctrl_lft *g);   /* total block-output channels */
int ctrl_lft_has_tunable(const ctrl_lft *g);
int ctrl_lft_has_uncertain(const ctrl_lft *g);

/* getValue / NominalValue: close all channels with the block values */
int ctrl_lft_value(ctrl_ss *out, const ctrl_lft *g, ctrl_arena *ar);
/* any delay block */
int ctrl_lft_has_delay(const ctrl_lft *g);
/* value with the delay blocks kept: every other block folded in at its
 * value (ultidyn 0); out has only delay blocks, kind 0 (with no delay
 * blocks out->M is the value). ctrl_lft_value returns CTRL_E_DELAY for a
 * model with delay blocks. */
int ctrl_lft_value_delay(ctrl_lft *out, const ctrl_lft *g, ctrl_arena *ar);
/* the uncertain part of g: every tunable and analysis-point block closed
 * at its current value (MATLAB robstab and wcgain fold them into the known
 * part); the ultidyn blocks stay, in their order. Without tunable blocks
 * *out = *g (shared data). */
int ctrl_lft_fold_known(ctrl_lft *out, const ctrl_lft *g, ctrl_arena *ar);
/* setBlockValue: copy of g with block id set to value (vny-by-vnu, which
 * must be the block size: CTRL_E_DIM otherwise, MATLAB
 * Control:lftmodel:setValue2; CTRL_E_INDEX if no block has that id) */
int ctrl_lft_set_value(ctrl_lft *out, const ctrl_lft *g, ctrl_int id, ctrl_int vny, ctrl_int vnu,
                       const double *value, ctrl_arena *ar);

int ctrl_lft_plus  (ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_minus (ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_mtimes(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_uminus(ctrl_lft *out, const ctrl_lft *a, ctrl_arena *ar);
int ctrl_lft_append(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_horzcat(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_vertcat(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar);
int ctrl_lft_feedback(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, double sign,
                      ctrl_arena *ar);
int ctrl_lft_subsys(ctrl_lft *out, const ctrl_lft *a, ctrl_int nr, const ctrl_int *rows,
                    ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar);

/* ---- analysis-point transfers ----------------------------------------------
 * getIOTransfer, getLoopTransfer, getSensitivity, getCompSensitivity.
 *
 * Channel c of an AnalysisPoint block has input z_c (from the model) and
 * output w_c (into the model). The signal at the point is
 *     w_c = (closed_c ? z_c : 0) + (injections at c)
 * A signal is
 *   CTRL_SIG_EXT  external input / output channel ch
 *   CTRL_SIG_W    AP block blk, channel ch: as input an injection added at
 *                 w_c, as output w_c
 *   CTRL_SIG_Z    (outputs only) z_c, the signal before the point
 * blk is an index into g->blk; an AP block used here must occur once.
 *
 * open : AP channels whose block value becomes 0 (MATLAB Open = true):
 *        the loop is cut there
 * loop : AP channels marked Open in the block whose loop is nevertheless
 *        kept closed inside M (MATLAB's getSensitivity form)
 * Every output is scaled by out_gain. The result keeps all blocks,
 * occurrences and states of g (MATLAB: a genss with the same blocks). */
#define CTRL_SIG_EXT 0
#define CTRL_SIG_W 1
#define CTRL_SIG_Z 2

typedef struct {
    int kind;               /* CTRL_SIG_*                         */
    ctrl_int blk;           /* AP block index (CTRL_SIG_W / _Z)   */
    ctrl_int ch;            /* channel                            */
} ctrl_sig;

int ctrl_lft_transfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nin, const ctrl_sig *in,
                      ctrl_int nout, const ctrl_sig *outs, double out_gain, ctrl_int nopen,
                      const ctrl_sig *open, ctrl_int nloop, const ctrl_sig *loop, ctrl_arena *ar);

/* getIOTransfer(T, in, out, openings): injections at w, measurements at
 * analysis points take z (CTRL_SIG_Z: the signal arriving at the point) */
int ctrl_lft_iotransfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nin, const ctrl_sig *in,
                        ctrl_int nout, const ctrl_sig *outs, ctrl_int nopen, const ctrl_sig *open,
                        ctrl_arena *ar);
/* getLoopTransfer(T, locs, sign, openings): the points are opened, d is
 * injected at w and z is measured, times sign (+1: L = d -> z) */
int ctrl_lft_looptransfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nloc, const ctrl_sig *locs,
                          double sign, ctrl_int nopen, const ctrl_sig *open, ctrl_arena *ar);
/* getSensitivity (comp = 0: d -> w = (I - L)^-1) and getCompSensitivity
 * (comp = 1: d -> z = S - I) at locs; the points are marked Open with the
 * loop closed inside M, as MATLAB does */
int ctrl_lft_sensitivity(ctrl_lft *out, const ctrl_lft *g, ctrl_int nloc, const ctrl_sig *locs,
                         int comp, ctrl_int nopen, const ctrl_sig *open, ctrl_arena *ar);

/* ---- connect --------------------------------------------------------------
 * Blocks are appended in the given order (states in that order), their
 * external channels are interconnected and MATLAB's simplification
 * (structural elimination, sminreal) is applied when simplify != 0.
 *   in_src[i]  for each block input channel i (blocks in order): source
 *              j >= 0 = block output channel j (blocks in order),
 *              CTRL_SRC_EXT(k) = external input k, CTRL_SRC_NONE = 0
 *   out_src[o] for each external output o: block output channel j >= 0 or
 *              CTRL_SRC_EXT(k)
 * Names are resolved to these indices by the converter (MATLAB side).
 * Analysis points requested through connect's APs argument are passed as
 * explicit AnalysisPoint blocks. */
#define CTRL_SRC_NONE (-1)
#define CTRL_SRC_EXT(k) (-2 - (k))

int ctrl_lft_connect(ctrl_lft *out, ctrl_int nb, const ctrl_lft *blocks, ctrl_int nv,
                     const ctrl_int *in_src, ctrl_int nz, const ctrl_int *out_src, int simplify,
                     ctrl_arena *ar);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_LFT_H */
