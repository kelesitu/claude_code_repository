/*
 * mrt_ctrlglue_stub.c - stand-in for the Control glue module.
 *
 * The real module (mrt_ctrlglue.c, entry points mrtc_*) is matlab/ctrl
 * converted to C by matlab/faz1/ipc_ctrlglue.m when mrt is built (CMake
 * with Octave, ipc_build with MATLAB). This stub is linked when neither
 * is available: values of the Control classes (ss, tf, ...) cannot be
 * made, and the Control functions raise ctrl:noglue.
 */
#include "mrt_internal.h"

static int noglue(mrt_ctx *c)
{
    return mrt_error(c, "ctrl:noglue",
                     "Control System Toolbox models are not available: the Control glue "
                     "(mrt_ctrlglue.c) was not generated (build with Octave or ipc_build).");
}

int mrtc_ctrl_method(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return noglue(c);
}

int mrtc_ctrl_oget(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return noglue(c);
}

int mrtc_ctrl_oset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return noglue(c);
}
