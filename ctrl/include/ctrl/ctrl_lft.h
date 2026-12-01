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
    CTRL_BLK_REALP = 4      /* realp         */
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
/* setBlockValue: copy of g with block id set to value (ny*nu) */
int ctrl_lft_set_value(ctrl_lft *out, const ctrl_lft *g, ctrl_int id, const double *value,
                       ctrl_arena *ar);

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
