/*
 * mrt_mxshim.h - the part of MATLAB's C matrix API (-R2018a) used by
 * mex/ctrl/ctrl_mex.c, implemented on mrt values.
 *
 * With it the ctrl gateway is compiled a second time into the mrt library
 * (mrt_ctrlmex.c) and runs on mrt values: converted code calls ctrl_mex
 * like MATLAB does, without MATLAB.
 *
 *   - mxArray is mrt_val. Every name is a macro for an mrt_mx_* function,
 *     so the shim links into a MATLAB MEX file next to the real libmx.
 *   - A call runs inside mrt_mx_call. Values created by the gateway and
 *     memory from mxMalloc/mxCalloc are tracked and released when the
 *     call returns (MATLAB frees them at the end of a MEX call); the
 *     outputs are kept. mxSetCell/mxSetField take a reference, so a value
 *     can be both tracked and stored in a container.
 *   - mexErrMsgIdAndTxt sets the error of the mrt context and jumps back
 *     to mrt_mx_call (longjmp), which releases everything and returns
 *     MRT_ERR. The current call is thread-local: one per thread, as the
 *     mrt context.
 */
#ifndef MRT_MXSHIM_H
#define MRT_MXSHIM_H

#include <stddef.h>
#include "mrt/mrt.h"

typedef struct mrt_val mxArray;
typedef size_t mwSize;
typedef size_t mwIndex;
typedef ptrdiff_t mwSignedIndex;
typedef mrt_bool mxLogical;
typedef mrt_char mxChar;
typedef struct {
    double real;
    double imag;
} mxComplexDouble;
typedef enum { mxREAL = 0, mxCOMPLEX = 1 } mxComplexity;
typedef enum {
    mxUNKNOWN_CLASS = 0,
    mxCELL_CLASS = 1,
    mxSTRUCT_CLASS = 2,
    mxLOGICAL_CLASS = 3,
    mxCHAR_CLASS = 4,
    mxVOID_CLASS = 5,
    mxDOUBLE_CLASS = 6
} mxClassID;

/* gateway signature (mexFunction) */
typedef void (*mrt_mx_gateway)(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);

/* run a gateway on mrt values: in are borrowed, out[0..nout-1] new
   references (NULL where the gateway set none) */
int mrt_mx_call(mrt_ctx *c, mrt_mx_gateway gw, int nout, mrt_val **out, int nin, mrt_val *const *in);

/* errors and warnings */
void mrt_mx_ErrMsgIdAndTxt(const char *id, const char *fmt, ...);
void mrt_mx_ErrMsgTxt(const char *msg);
void mrt_mx_WarnMsgIdAndTxt(const char *id, const char *fmt, ...);

/* memory */
void *mrt_mx_Malloc(size_t n);
void *mrt_mx_Calloc(size_t n, size_t size);
void  mrt_mx_Free(void *p);
void  mrt_mx_DestroyArray(mxArray *a);

/* creation */
mxArray *mrt_mx_CreateDoubleMatrix(size_t m, size_t n, mxComplexity cplx);
mxArray *mrt_mx_CreateDoubleScalar(double x);
mxArray *mrt_mx_CreateLogicalScalar(mxLogical b);
mxArray *mrt_mx_CreateNumericArray(size_t nd, const mwSize *dims, mxClassID cls, mxComplexity cplx);
mxArray *mrt_mx_CreateString(const char *s);
mxArray *mrt_mx_CreateCellMatrix(size_t m, size_t n);
mxArray *mrt_mx_CreateStructMatrix(size_t m, size_t n, int nf, const char **names);
mxArray *mrt_mx_DuplicateArray(const mxArray *a);

/* queries */
int     mrt_mx_IsDouble(const mxArray *a);
int     mrt_mx_IsLogical(const mxArray *a);
int     mrt_mx_IsChar(const mxArray *a);
int     mrt_mx_IsCell(const mxArray *a);
int     mrt_mx_IsStruct(const mxArray *a);
int     mrt_mx_IsNumeric(const mxArray *a);
int     mrt_mx_IsComplex(const mxArray *a);
int     mrt_mx_IsSparse(const mxArray *a);
int     mrt_mx_IsEmpty(const mxArray *a);
int     mrt_mx_IsInf(double x);
size_t  mrt_mx_GetM(const mxArray *a);
size_t  mrt_mx_GetN(const mxArray *a);
size_t  mrt_mx_GetNumberOfElements(const mxArray *a);
size_t  mrt_mx_GetNumberOfDimensions(const mxArray *a);
const mwSize *mrt_mx_GetDimensions(const mxArray *a);
mxClassID mrt_mx_GetClassID(const mxArray *a);

/* data */
double *mrt_mx_GetDoubles(const mxArray *a);
double *mrt_mx_GetPr(const mxArray *a);
mxComplexDouble *mrt_mx_GetComplexDoubles(const mxArray *a);
mxLogical *mrt_mx_GetLogicals(const mxArray *a);
double  mrt_mx_GetScalar(const mxArray *a);
int     mrt_mx_GetString(const mxArray *a, char *buf, size_t len);

/* cells and structs */
mxArray *mrt_mx_GetCell(const mxArray *a, size_t i);
void     mrt_mx_SetCell(mxArray *a, size_t i, mxArray *v);
mxArray *mrt_mx_GetField(const mxArray *a, size_t i, const char *name);
void     mrt_mx_SetField(mxArray *a, size_t i, const char *name, mxArray *v);
int      mrt_mx_AddField(mxArray *a, const char *name);
int      mrt_mx_GetNumberOfFields(const mxArray *a);
const char *mrt_mx_GetFieldNameByNumber(const mxArray *a, int k);
int      mrt_mx_GetFieldNumber(const mxArray *a, const char *name);

#define mexErrMsgIdAndTxt       mrt_mx_ErrMsgIdAndTxt
#define mexErrMsgTxt            mrt_mx_ErrMsgTxt
#define mexWarnMsgIdAndTxt      mrt_mx_WarnMsgIdAndTxt
#define mxMalloc                mrt_mx_Malloc
#define mxCalloc                mrt_mx_Calloc
#define mxFree                  mrt_mx_Free
#define mxDestroyArray          mrt_mx_DestroyArray
#define mxCreateDoubleMatrix    mrt_mx_CreateDoubleMatrix
#define mxCreateDoubleScalar    mrt_mx_CreateDoubleScalar
#define mxCreateLogicalScalar   mrt_mx_CreateLogicalScalar
#define mxCreateNumericArray    mrt_mx_CreateNumericArray
#define mxCreateString          mrt_mx_CreateString
#define mxCreateCellMatrix      mrt_mx_CreateCellMatrix
#define mxCreateStructMatrix    mrt_mx_CreateStructMatrix
#define mxDuplicateArray        mrt_mx_DuplicateArray
#define mxIsDouble              mrt_mx_IsDouble
#define mxIsLogical             mrt_mx_IsLogical
#define mxIsChar                mrt_mx_IsChar
#define mxIsCell                mrt_mx_IsCell
#define mxIsStruct              mrt_mx_IsStruct
#define mxIsNumeric             mrt_mx_IsNumeric
#define mxIsComplex             mrt_mx_IsComplex
#define mxIsSparse              mrt_mx_IsSparse
#define mxIsEmpty               mrt_mx_IsEmpty
#define mxIsInf                 mrt_mx_IsInf
#define mxGetM                  mrt_mx_GetM
#define mxGetN                  mrt_mx_GetN
#define mxGetNumberOfElements   mrt_mx_GetNumberOfElements
#define mxGetNumberOfDimensions mrt_mx_GetNumberOfDimensions
#define mxGetDimensions         mrt_mx_GetDimensions
#define mxGetClassID            mrt_mx_GetClassID
#define mxGetDoubles            mrt_mx_GetDoubles
#define mxGetPr                 mrt_mx_GetPr
#define mxGetComplexDoubles     mrt_mx_GetComplexDoubles
#define mxGetLogicals           mrt_mx_GetLogicals
#define mxGetScalar             mrt_mx_GetScalar
#define mxGetString             mrt_mx_GetString
#define mxGetCell               mrt_mx_GetCell
#define mxSetCell               mrt_mx_SetCell
#define mxGetField              mrt_mx_GetField
#define mxSetField              mrt_mx_SetField
#define mxAddField              mrt_mx_AddField
#define mxGetNumberOfFields     mrt_mx_GetNumberOfFields
#define mxGetFieldNameByNumber  mrt_mx_GetFieldNameByNumber
#define mxGetFieldNumber        mrt_mx_GetFieldNumber

#endif
