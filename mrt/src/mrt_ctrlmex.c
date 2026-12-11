/*
 * mrt_ctrlmex.c - ctrl_mex as an mrt builtin.
 *
 * The ctrl gateway (mex/ctrl/ctrl_mex.c) compiled on the matrix API shim
 * (mrt_mxshim.h): converted code calls ctrl_mex(op, ...) with the same
 * data as MATLAB's ctrl_mex MEX file and gets the same results.
 */
#define CTRL_MX_SHIM 1
#include "mrt_mxshim.h"
#include "mrt_internal.h"

#define mexFunction mrt__ctrl_mexfn
static void mrt__ctrl_mexfn(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
#include "../../mex/ctrl/ctrl_mex.c"
#undef mexFunction

int mrt_bi_ctrl_mex(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return mrt_mx_call(c, mrt__ctrl_mexfn, nout > 1 ? nout : 1, out, nin, in);
}
