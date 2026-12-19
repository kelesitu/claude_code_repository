/*
 * ipc_mex.c - MEX gateway of a function converted by ipc_c (Faz1).
 *
 * Built by matlab/faz1/ipc_build.m once per converted main function:
 *
 *   mex -R2018a -DIPC_ENTRY=ipc_<name> [-DIPC_RNG] [-DIPC_CTRL] ipc_mex.c
 *       <generated>.o <mrt, ctrl and glue objects> -lmwlapack -lmwblas
 *       -output <name>_c
 *
 * The MEX file takes and returns the same MATLAB values as the original
 * function: double (real or complex), logical, char, cell and struct
 * arrays of any size, single and the integer classes (real; single also
 * complex), function handles to named functions and the
 * Control models ss, tf, zpk, frd, genss, uss, tunableGain,
 * AnalysisPoint, ultidyn and realp (also inside cells and structs). Other
 * classes (complex integers, sparse, other objects) give an error naming
 * the class. nargout is passed through, so nargout, varargout and "ans"
 * behave as in MATLAB.
 *
 * Models cross the boundary through matlab/faz1/ipc_obj.m (on the MATLAB
 * path): ipc_obj('in', x) gives the ctrl data and properties of the mrt
 * object, ipc_obj('out', S) builds the MATLAB model of an mrt object
 * (matlab/ctrl: ctrl_pack / ctrl_unpack). With IPC_CTRL (the code uses
 * the Control layer) the MATLAB release (ctrl_release, read once per
 * session) and the mode ctrl_uyum ('kesin' / 'matlab') are passed to it
 * when a call first reaches the Control layer.
 *
 * MATLAB state:
 *   - errors of the converted code are MATLAB errors with the same
 *     identifier and message;
 *   - warnings go to mexWarnMsgIdAndTxt (MATLAB's warning state and
 *     lastwarn apply); warning('off', id) inside the converted code lasts
 *     for the call, as it starts from MATLAB's defaults of the context;
 *   - fprintf/disp output goes to the command window;
 *   - with IPC_RNG (the code uses random numbers) the generator state is
 *     read from MATLAB's global stream when the call first reaches a
 *     random number function and written back after the call, so
 *     rand/randn/... continue MATLAB's own sequence; calls that use no
 *     random numbers do not touch MATLAB's generator (no cost). For the
 *     default generator the state moves as the State property of
 *     RandStream.getGlobalStream (microseconds), checked against rng once
 *     per session; otherwise through rng (hundreds of microseconds).
 *
 * Thread safety: no global state but timing statistics; the context is
 * allocated per call.
 *
 * Timing: <name>_c('__ipc_prof__') returns and resets the time spent per
 * part of the calls since the last such call (input conversion, the
 * converted code, MATLAB's random stream, output conversion, values
 * created); <name>_c('__ipc_bench__') times malloc/free and small mrt
 * values on this machine; <name>_c('__ipc_fprof__', true/false) starts
 * (cleared) / stops the time per MATLAB function the converted code
 * calls, <name>_c('__ipc_fprof__') returns it (mrt_prof.c: MATLAB and
 * Control function names only).
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L      /* clock_gettime */
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mex.h"
#include "mrt/mrt.h"
#include "mrt_gen.h"

#ifndef IPC_ENTRY
#error "IPC_ENTRY (the converted entry point, ipc_<name>) must be defined"
#endif

int IPC_ENTRY(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);

#define STR2(x) #x
#define STR(x) STR2(x)

/* ---- timing statistics ------------------------------------------------------ */
#ifdef _WIN32
__declspec(dllimport) int __stdcall QueryPerformanceCounter(long long *c);
__declspec(dllimport) int __stdcall QueryPerformanceFrequency(long long *f);
static double now_us(void)
{
    long long c = 0, f = 1;
    QueryPerformanceFrequency(&f);
    QueryPerformanceCounter(&c);
    return (double)c * 1e6 / (double)f;
}
#else
#include <time.h>
static double now_us(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec * 1e6 + (double)t.tv_nsec * 1e-3;
}
#endif
extern long long mrt__nnew;          /* values created (mrt_core.c) */
/* calls, total, input, code, rng, output, values created, failed calls;
   the random stream exchange: reads and writes of MATLAB's state through
   the global stream's properties (fast) and through rng (slow), the
   exchange mode (1 fast, -1 rng only, 0 not yet checked) and the reason
   of the last fall back to rng (RNG_WHY_*) */
#define PROF_N 14
static double g_prof[PROF_N];
static const char *const PROF_NAMES[PROF_N] = { "calls", "total_us", "in_us", "run_us", "rng_us",
                                                "out_us", "values", "errors", "rng_pull_fast",
                                                "rng_pull_slow", "rng_push_fast", "rng_push_slow",
                                                "rng_mode", "rng_why" };
static int g_rng_mode = 0;          /* 0: not yet checked, 1: checked, -1: rng only */
static int g_rng_why = 0;
/* how the State of the global stream is written: 0 mxSetProperty, 1 the
   assignment s.State = u (subsasgn, which runs the property's set method)
   when MATLAB does not show the first */
static int g_rng_setter = 0;

static int prof_request(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    char buf[16];
    int k;
    if (nrhs < 1 || nrhs > 2 || !mxIsChar(prhs[0]) || mxGetNumberOfElements(prhs[0]) >= sizeof buf ||
        mxGetString(prhs[0], buf, sizeof buf)) {
        return 0;
    }
    if (!strcmp(buf, "__ipc_fprof__")) {
        /* per MATLAB function time: ('__ipc_fprof__', true) clears and
           starts, ('__ipc_fprof__', false) stops; ('__ipc_fprof__')
           returns ad / sayi / sure_us (slowest first) and keeps going */
        static const char *const fn[3] = { "ad", "sayi", "sure_us" };
        int n, i;
        if (nrhs == 2) {
            mrt_fprof_set(mxIsLogicalScalarTrue(prhs[1]) ||
                          (mxIsNumeric(prhs[1]) && mxGetNumberOfElements(prhs[1]) == 1 && mxGetScalar(prhs[1]) != 0));
            return 1;
        }
        n = mrt_fprof_count();
        plhs[0] = mxCreateStructMatrix((mwSize)n, 1, 3, (const char **)fn);
        for (i = 0; i < n; i++) {
            double calls = 0, us = 0;
            const char *name = mrt_fprof_get(i, &calls, &us);
            mxSetField(plhs[0], (mwIndex)i, "ad", mxCreateString(name ? name : "?"));
            mxSetField(plhs[0], (mwIndex)i, "sayi", mxCreateDoubleScalar(calls));
            mxSetField(plhs[0], (mwIndex)i, "sure_us", mxCreateDoubleScalar(us));
        }
        return 1;
    }
    if (nrhs != 1) {
        return 0;
    }
    if (!strcmp(buf, "__ipc_prof__")) {
        g_prof[12] = (double)(g_rng_mode == 1 && g_rng_setter ? 2 : g_rng_mode); /* 2: fast, by s.State = u */
        g_prof[13] = (double)g_rng_why;
        plhs[0] = mxCreateStructMatrix(1, 1, PROF_N, (const char **)PROF_NAMES);
        for (k = 0; k < PROF_N; k++) {
            mxSetField(plhs[0], 0, PROF_NAMES[k], mxCreateDoubleScalar(g_prof[k]));
            g_prof[k] = 0.0;
        }
        return 1;
    }
    if (!strcmp(buf, "__ipc_bench__")) {
        static const char *const nm[4] = { "malloc_free_ns", "mrt_scalar_ns", "mrt_new_100_ns", "clock_ns" };
        double t0, t[4];
        int i, n = 100000;
        mrt_ctx *c = (mrt_ctx *)malloc(sizeof(mrt_ctx));
        volatile void *keep;
        if (!c) {
            return 0;
        }
        mrt_ctx_init(c);
        t0 = now_us();
        for (i = 0; i < n; i++) {
            void *q = malloc(200);
            keep = q;
            free(q);
        }
        t[0] = (now_us() - t0) * 1e3 / n;
        t0 = now_us();
        for (i = 0; i < n; i++) {
            mrt_val *v = mrt_scalar(c, (double)i);
            keep = v;
            mrt_free(v);
        }
        t[1] = (now_us() - t0) * 1e3 / n;
        t0 = now_us();
        for (i = 0; i < n; i++) {
            mrt_val *v = mrt_new2(c, MRT_DOUBLE, 0, 10, 10);
            keep = v;
            mrt_free(v);
        }
        t[2] = (now_us() - t0) * 1e3 / n;
        t0 = now_us();
        for (i = 0; i < n; i++) {
            (void)now_us();
        }
        t[3] = (now_us() - t0) * 1e3 / n;
        (void)keep;
        free(c);
        plhs[0] = mxCreateStructMatrix(1, 1, 4, (const char **)nm);
        for (k = 0; k < 4; k++) {
            mxSetField(plhs[0], 0, nm[k], mxCreateDoubleScalar(t[k]));
        }
        return 1;
    }
    (void)nlhs;
    return 0;
}

/* MATLAB function call that returns nonzero instead of throwing */
static int callml(int nlhs, mxArray **plhs, int nrhs, mxArray **prhs, const char *fn)
{
    mxArray *ex = mexCallMATLABWithTrap(nlhs, plhs, nrhs, prhs, fn);
    if (ex) {
        mxDestroyArray(ex);
        return 1;
    }
    return 0;
}

/* MATLAB function call; on an error the context gets its identifier and
   message (MRT_ERR) */
static int callml_err(mrt_ctx *c, int nlhs, mxArray **plhs, int nrhs, mxArray **prhs, const char *fn)
{
    mxArray *ex = mexCallMATLABWithTrap(nlhs, plhs, nrhs, prhs, fn);
    char id[128], msg[1024];
    mxArray *f;
    if (!ex) {
        return 0;
    }
    id[0] = msg[0] = '\0';
    f = mxGetProperty(ex, 0, "identifier");
    if (f) {
        mxGetString(f, id, sizeof id);
        mxDestroyArray(f);
    }
    f = mxGetProperty(ex, 0, "message");
    if (f) {
        mxGetString(f, msg, sizeof msg);
        mxDestroyArray(f);
    }
    mxDestroyArray(ex);
    if (!strcmp(id, "MATLAB:UndefinedFunction") && strstr(msg, "ipc_obj")) {
        return mrt_error(c, "ipc:mex:path",
                         "Control models need matlab/faz1 (ipc_obj) on the MATLAB path.");
    }
    return mrt_error(c, id[0] ? id : "ipc:mex:call", "%s", msg[0] ? msg : "MATLAB call failed.");
}

/* ipc_obj(op, x): its result, or an error of the context with the
   identifier and message of the MATLAB error (ipc_obj returns errors as
   struct('ipc_error_', {{identifier, message}})) */
static int call_ipc_obj(mrt_ctx *c, const char *op, mxArray *x, mxArray **r)
{
    mxArray *in[2];
    const mxArray *e;
    int rc;
    *r = NULL;
    in[0] = mxCreateString(op);
    in[1] = x;
    if (!in[0]) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    rc = callml_err(c, 1, r, 2, in, "ipc_obj");
    mxDestroyArray(in[0]);
    if (rc) {
        return MRT_ERR;
    }
    if (!*r) {
        return mrt_error(c, "ipc:mex:call", "ipc_obj returned nothing.");
    }
    if (mxIsStruct(*r) && (e = mxGetField(*r, 0, "ipc_error_")) != NULL && mxIsCell(e) &&
        mxGetNumberOfElements(e) == 2) {
        char id[128], msg[1024];
        const mxArray *a = mxGetCell(e, 0), *b = mxGetCell(e, 1);
        id[0] = msg[0] = '\0';
        if (a && mxIsChar(a)) {
            mxGetString(a, id, sizeof id);
        }
        if (b && mxIsChar(b)) {
            mxGetString(b, msg, sizeof msg);
        }
        mxDestroyArray(*r);
        *r = NULL;
        return mrt_error(c, id[0] ? id : "ipc:mex:object", "%s", msg);
    }
    return 0;
}

/* ---- callbacks ------------------------------------------------------------ */
static void cb_warning(mrt_ctx *c, const char *id, const char *msg)
{
    (void)c;
    if (id && strchr(id, ':')) {
        mexWarnMsgIdAndTxt(id, "%s", msg);
    } else {
        mexWarnMsgTxt(msg);
    }
}

static void cb_output(mrt_ctx *c, int fid, const char *s, size_t n)
{
    char buf[1024];
    (void)c;
    (void)fid;
    while (n > 0) {
        size_t k = n < sizeof buf - 1 ? n : sizeof buf - 1;
        memcpy(buf, s, k);
        buf[k] = '\0';
        mexPrintf("%s", buf);
        s += k;
        n -= k;
    }
}

/* ---- MATLAB -> mrt ---------------------------------------------------------- */
static int unsupported(mrt_ctx *c, const mxArray *a)
{
    return mrt_error(c, "ipc:mex:class", "Values of class '%s'%s are not supported by the converted code.",
                     mxGetClassName(a), mxIsSparse(a) ? " (sparse)" : "");
}

static int dims_in(mrt_ctx *c, const mxArray *a, int *nd, mrt_int *d)
{
    mwSize k, n = mxGetNumberOfDimensions(a);
    const mwSize *md = mxGetDimensions(a);
    if (n > MRT_MAXND) {
        return mrt_error(c, "ipc:mex:dims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
    }
    for (k = 0; k < n; k++) {
        d[k] = (mrt_int)md[k];
    }
    *nd = (int)n;
    return 0;
}

static int from_mx(mrt_ctx *c, const mxArray *a, mrt_val **out);

static int handle_from_mx(mrt_ctx *c, const mxArray *a, mrt_val **out)
{
    mxArray *in[1], *txt = NULL;
    char name[256];
    in[0] = (mxArray *)a;
    if (callml(1, &txt, 1, in, "func2str") || !txt ||
        mxGetString(txt, name, sizeof name) != 0) {
        if (txt) {
            mxDestroyArray(txt);
        }
        return mrt_error(c, "ipc:mex:handle", "Could not read a function handle argument.");
    }
    mxDestroyArray(txt);
    if (name[0] == '@') {
        return mrt_error(c, "ipc:mex:anonymous",
                         "Anonymous functions made in MATLAB cannot be passed to the converted code; "
                         "pass a handle to a named function.");
    }
    /* looked up by name when it is called: converted functions, then mrt */
    return mrt_g_fhandle(c, name, NULL, out);
}

/* Control model classes (ipc_obj.m) */
static int is_model(const char *cls)
{
    static const char *const names[] = { "ss", "tf", "zpk", "frd", "genss", "uss", "tunableGain",
                                         "AnalysisPoint", "ultidyn", "realp", NULL };
    int i;
    for (i = 0; names[i]; i++) {
        if (!strcmp(cls, names[i])) {
            return 1;
        }
    }
    return 0;
}

/* model -> mrt object: ipc_obj('in', a) gives its class, ctrl data and
   properties (models inside them are converted the same way) */
static int obj_from_mx(mrt_ctx *c, const mxArray *a, mrt_val **out)
{
    mxArray *S = NULL;
    const mxArray *f;
    mrt_val *p = NULL, *meta = NULL;
    char cls[32];
    int rc;
    if (call_ipc_obj(c, "in", (mxArray *)a, &S)) {
        return MRT_ERR;
    }
    f = mxIsStruct(S) ? mxGetField(S, 0, "mrt_object_") : NULL;
    if (!f || mxGetString(f, cls, sizeof cls) != 0) {
        mxDestroyArray(S);
        return mrt_error(c, "ipc:mex:object", "Could not convert a '%s' argument.", mxGetClassName(a));
    }
    rc = from_mx(c, mxGetField(S, 0, "p"), &p);
    if (!rc) {
        rc = from_mx(c, mxGetField(S, 0, "meta"), &meta);
    }
    mxDestroyArray(S);
    if (rc) {
        mrt_free(p);
        return MRT_ERR;
    }
    if (!strcmp(cls, "tunableGain") || !strcmp(cls, "AnalysisPoint") || !strcmp(cls, "ultidyn") ||
        !strcmp(cls, "realp")) {
        /* a lone block keeps its value as ss data (ctrl_mex getValue) */
        mrt_val *args[2], *val = NULL;
        args[0] = mrt_str(c, "getValue");
        args[1] = p;
        rc = !args[0] || mrt_call(c, "ctrl_mex", 1, &val, 2, args);
        mrt_free(args[0]);
        if (!rc) {
            rc = mrt_field_set(c, &p, "value", val);
        }
        mrt_free(val);
        if (rc) {
            mrt_free(p);
            mrt_free(meta);
            return MRT_ERR;
        }
    }
    *out = mrt_new_object(c, cls, p, meta);
    return *out ? 0 : MRT_ERR;
}

/* single and integer classes: mrt class of a MATLAB class (-1: none) */
static int xnum_cls(mxClassID id)
{
    switch (id) {
    case mxSINGLE_CLASS: return MRT_SINGLE;
    case mxINT8_CLASS: return MRT_INT8;
    case mxUINT8_CLASS: return MRT_UINT8;
    case mxINT16_CLASS: return MRT_INT16;
    case mxUINT16_CLASS: return MRT_UINT16;
    case mxINT32_CLASS: return MRT_INT32;
    case mxUINT32_CLASS: return MRT_UINT32;
    case mxINT64_CLASS: return MRT_INT64;
    case mxUINT64_CLASS: return MRT_UINT64;
    default: return -1;
    }
}

/* bytes of one real element of a single/integer class */
static size_t xnum_size(mrt_cls cls)
{
    switch (cls) {
    case MRT_INT8: case MRT_UINT8: return 1;
    case MRT_INT16: case MRT_UINT16: return 2;
    case MRT_SINGLE: case MRT_INT32: case MRT_UINT32: return 4;
    default: return 8;
    }
}

static mxClassID mx_of(mrt_cls cls)
{
    switch (cls) {
    case MRT_SINGLE: return mxSINGLE_CLASS;
    case MRT_INT8: return mxINT8_CLASS;
    case MRT_UINT8: return mxUINT8_CLASS;
    case MRT_INT16: return mxINT16_CLASS;
    case MRT_UINT16: return mxUINT16_CLASS;
    case MRT_INT32: return mxINT32_CLASS;
    case MRT_UINT32: return mxUINT32_CLASS;
    case MRT_INT64: return mxINT64_CLASS;
    default: return mxUINT64_CLASS;
    }
}

static int from_mx(mrt_ctx *c, const mxArray *a, mrt_val **out)
{
    mrt_int d[MRT_MAXND];
    int nd;
    mrt_val *v;
    *out = NULL;
    if (is_model(mxGetClassName(a))) {
        return obj_from_mx(c, a, out);
    }
    if (mxIsSparse(a)) {
        return unsupported(c, a);
    }
    if (xnum_cls(mxGetClassID(a)) >= 0) {
        mrt_cls cls = (mrt_cls)xnum_cls(mxGetClassID(a));
        int cplx = mxIsComplex(a) ? 1 : 0;
        if (cplx && cls != MRT_SINGLE) {
            return unsupported(c, a);
        }
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        v = mrt_new(c, cls, cplx, nd, d);
        if (!v) {
            return MRT_ERR;
        }
        if (v->n > 0) {
            const void *src = cplx ? (const void *)mxGetComplexSingles(a) : mxGetData(a);
            memcpy(v->data, src, (size_t)v->n * xnum_size(cls) * (cplx ? 2 : 1));
        }
        *out = v;
        return 0;
    }
    switch (mxGetClassID(a)) {
    case mxDOUBLE_CLASS:
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        v = mrt_new(c, MRT_DOUBLE, mxIsComplex(a) ? 1 : 0, nd, d);
        if (!v) {
            return MRT_ERR;
        }
        if (v->n > 0) {
            if (mxIsComplex(a)) {
                memcpy(mrt_cx(v), mxGetComplexDoubles(a), (size_t)v->n * 2 * sizeof(double));
            } else {
                memcpy(mrt_re(v), mxGetDoubles(a), (size_t)v->n * sizeof(double));
            }
        }
        break;
    case mxLOGICAL_CLASS:
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        v = mrt_new(c, MRT_LOGICAL, 0, nd, d);
        if (!v) {
            return MRT_ERR;
        }
        if (v->n > 0) {
            const mxLogical *p = mxGetLogicals(a);
            mrt_int k;
            for (k = 0; k < v->n; k++) {
                mrt_lg(v)[k] = p[k] ? 1 : 0;
            }
        }
        break;
    case mxCHAR_CLASS:
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        v = mrt_new(c, MRT_CHAR, 0, nd, d);
        if (!v) {
            return MRT_ERR;
        }
        if (v->n > 0) {
            const mxChar *p = mxGetChars(a);
            mrt_int k;
            for (k = 0; k < v->n; k++) {
                mrt_ch(v)[k] = (mrt_char)p[k];
            }
        }
        break;
    case mxCELL_CLASS: {
        mrt_int k;
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        v = mrt_new(c, MRT_CELL, 0, nd, d);
        if (!v) {
            return MRT_ERR;
        }
        for (k = 0; k < v->n; k++) {
            const mxArray *e = mxGetCell(a, (mwIndex)k);
            mrt_val *ev;
            if (!e) {
                continue;   /* new cells hold [] */
            }
            if (from_mx(c, e, &ev)) {
                mrt_free(v);
                return MRT_ERR;
            }
            mrt_free(mrt_cells(v)[k]);
            mrt_cells(v)[k] = ev;
        }
        break;
    }
    case mxSTRUCT_CLASS: {
        int j, nf = mxGetNumberOfFields(a);
        const char **names;
        mrt_int k;
        if (strcmp(mxGetClassName(a), "struct") != 0) {
            return unsupported(c, a);
        }
        if (dims_in(c, a, &nd, d)) {
            return MRT_ERR;
        }
        names = (const char **)malloc((size_t)(nf > 0 ? nf : 1) * sizeof(char *));
        if (!names) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (j = 0; j < nf; j++) {
            names[j] = mxGetFieldNameByNumber(a, j);
        }
        v = mrt_new_struct(c, nd, d, nf, names);
        free((void *)names);
        if (!v) {
            return MRT_ERR;
        }
        for (k = 0; k < v->n; k++) {
            for (j = 0; j < nf; j++) {
                const mxArray *e = mxGetFieldByNumber(a, (mwIndex)k, j);
                mrt_val *ev;
                if (!e) {
                    continue;
                }
                if (from_mx(c, e, &ev)) {
                    mrt_free(v);
                    return MRT_ERR;
                }
                mrt_free(mrt_cells(v)[k * nf + j]);
                mrt_cells(v)[k * nf + j] = ev;
            }
        }
        break;
    }
    case mxFUNCTION_CLASS:
        return handle_from_mx(c, a, out);
    default:
        return unsupported(c, a);
    }
    *out = v;
    return 0;
}

/* ---- mrt -> MATLAB ---------------------------------------------------------- */
static int to_mx(mrt_ctx *c, const mrt_val *v, mxArray **out);

static int dims_out(const mrt_val *v, mwSize *d)
{
    int k;
    for (k = 0; k < v->nd; k++) {
        d[k] = (mwSize)v->dim[k];
    }
    return v->nd;
}

static int to_mx(mrt_ctx *c, const mrt_val *v, mxArray **out)
{
    mwSize d[MRT_MAXND];
    int nd = dims_out(v, d);
    mxArray *a = NULL;
    mrt_int k;
    *out = NULL;
    if (MRT_IS_XNUM(v->cls)) {
        a = mxCreateNumericArray((mwSize)nd, d, mx_of(v->cls), v->cplx ? mxCOMPLEX : mxREAL);
        if (a && v->n > 0) {
            void *dst = v->cplx ? (void *)mxGetComplexSingles(a) : mxGetData(a);
            memcpy(dst, v->data, (size_t)v->n * xnum_size(v->cls) * (v->cplx ? 2 : 1));
        }
        if (!a) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        *out = a;
        return 0;
    }
    switch (v->cls) {
    case MRT_DOUBLE:
        a = mxCreateNumericArray((mwSize)nd, d, mxDOUBLE_CLASS, v->cplx ? mxCOMPLEX : mxREAL);
        if (a && v->n > 0) {
            if (v->cplx) {
                memcpy(mxGetComplexDoubles(a), mrt_cx(v), (size_t)v->n * 2 * sizeof(double));
            } else {
                memcpy(mxGetDoubles(a), mrt_re(v), (size_t)v->n * sizeof(double));
            }
        }
        break;
    case MRT_LOGICAL:
        a = mxCreateLogicalArray((mwSize)nd, d);
        if (a) {
            mxLogical *p = mxGetLogicals(a);
            for (k = 0; k < v->n; k++) {
                p[k] = mrt_lg(v)[k] ? 1 : 0;
            }
        }
        break;
    case MRT_CHAR:
        a = mxCreateCharArray((mwSize)nd, d);
        if (a) {
            mxChar *p = mxGetChars(a);
            for (k = 0; k < v->n; k++) {
                p[k] = (mxChar)mrt_ch(v)[k];
            }
        }
        break;
    case MRT_CELL:
        a = mxCreateCellArray((mwSize)nd, d);
        if (a) {
            for (k = 0; k < v->n; k++) {
                mxArray *e;
                if (to_mx(c, mrt_cells(v)[k], &e)) {
                    mxDestroyArray(a);
                    return MRT_ERR;
                }
                mxSetCell(a, (mwIndex)k, e);
            }
        }
        break;
    case MRT_STRUCT: {
        int j;
        a = mxCreateStructArray((mwSize)nd, d, v->nf, (const char **)v->fn);
        if (a) {
            for (k = 0; k < v->n; k++) {
                for (j = 0; j < v->nf; j++) {
                    mxArray *e;
                    if (to_mx(c, mrt_cells(v)[k * v->nf + j], &e)) {
                        mxDestroyArray(a);
                        return MRT_ERR;
                    }
                    mxSetFieldByNumber(a, (mwIndex)k, j, e);
                }
            }
        }
        break;
    }
    case MRT_FUNC: {
        const mrt_fhandle *h = (const mrt_fhandle *)v->data;
        mxArray *in[1], *r = NULL;
        if (h->anon) {
            return mrt_error(c, "ipc:mex:anonymousOut",
                             "An anonymous function made by the converted code cannot be returned to MATLAB.");
        }
        in[0] = mxCreateString(h->name);
        if (!in[0] || callml(1, &r, 1, in, "str2func")) {
            if (in[0]) {
                mxDestroyArray(in[0]);
            }
            return mrt_error(c, "ipc:mex:handle", "Could not return a function handle.");
        }
        mxDestroyArray(in[0]);
        a = r;
        break;
    }
    case MRT_OBJECT: {
        /* mrt object -> model: ipc_obj('out', S) with S.mrt_object_ (class),
           S.p and S.meta (models inside them already converted) */
        const mrt_object *o = (const mrt_object *)v->data;
        static const char *fields[3] = { "mrt_object_", "p", "meta" };
        mxArray *S, *e, *r = NULL;
        int rc;
        S = mxCreateStructMatrix(1, 1, 3, fields);
        if (!S) {
            break;
        }
        mxSetFieldByNumber(S, 0, 0, mxCreateString(o->cls));
        if (to_mx(c, o->p, &e)) {
            mxDestroyArray(S);
            return MRT_ERR;
        }
        mxSetFieldByNumber(S, 0, 1, e);
        if (to_mx(c, o->meta, &e)) {
            mxDestroyArray(S);
            return MRT_ERR;
        }
        mxSetFieldByNumber(S, 0, 2, e);
        rc = call_ipc_obj(c, "out", S, &r);
        mxDestroyArray(S);
        if (rc) {
            return MRT_ERR;
        }
        a = r;
        break;
    }
    default:
        return mrt_error(c, "ipc:mex:class", "Unknown value class.");
    }
    if (!a) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    *out = a;
    return 0;
}

/* ---- random generator state shared with MATLAB ---------------------------- */
#ifdef IPC_RNG
/* MATLAB's rng settings (Seed and State uint32) <-> mrt's (double) */
static mxArray *num_to_double(const mxArray *a)
{
    mxArray *in[1], *r = NULL;
    in[0] = (mxArray *)a;
    if (callml(1, &r, 1, in, "double")) {
        return NULL;
    }
    return r;
}

/* Fast exchange for the default generator. MATLAB's rng function takes a
   few hundred microseconds per call, so when the global stream is rng's
   'twister' (mt19937ar, Ziggurat normals, no antithetic or reduced
   precision draws) its Seed and State are read as properties of
   RandStream.getGlobalStream and the State is written back the same way
   (a changed Seed through reset(stream, seed)). The first write of a
   session is read back from a fresh getGlobalStream; if MATLAB does not
   show it, or a step is not available in this release, the gateway uses
   rng from then on. Other generators and a call that changes the
   generator type always go through rng. */
#define RNG_MT_WORDS 625
/* why the exchange went through rng (g_rng_why) */
enum {
    RNG_WHY_PULL_STREAM = 1,  /* getGlobalStream not callable */
    RNG_WHY_PULL_PROPS,       /* not the default generator, or Seed/State not readable */
    RNG_WHY_PULL_CHECK,       /* first read: the stream's State is not rng's */
    RNG_WHY_PUSH_STREAM,      /* write: stream not readable or not the default generator */
    RNG_WHY_PUSH_TYPE,        /* write: the code left another generator */
    RNG_WHY_PUSH_RESET,       /* write: reset(stream, seed) failed */
    RNG_WHY_PUSH_CHECK        /* first write: MATLAB does not show the written State */
};
static mxArray *g_rng_gs = NULL;    /* the global stream read in this call */
static double g_rng_seed = 0.0;     /* its Seed */

static int prop_is_char(const mxArray *p, const char *val)
{
    char b[32];
    return mxIsChar(p) && !mxGetString(p, b, sizeof b) && !strcmp(b, val);
}

static int prop_is(const mxArray *o, const char *name, const char *val)
{
    mxArray *p = mxGetProperty(o, 0, name);
    int r = p && prop_is_char(p, val);
    if (p) {
        mxDestroyArray(p);
    }
    return r;
}

static int prop_flag(const mxArray *o, const char *name, int val)
{
    mxArray *p = mxGetProperty(o, 0, name);
    int r = p && mxIsLogical(p) && mxGetNumberOfElements(p) == 1 && (*mxGetLogicals(p) != 0) == val;
    if (p) {
        mxDestroyArray(p);
    }
    return r;
}

/* Seed (uint32 scalar) and State (625 uint32) of a twister stream; 0 if
   they cannot be read */
static int mt_props(const mxArray *gs, mxArray **seed, mxArray **state)
{
    *seed = mxGetProperty(gs, 0, "Seed");
    *state = mxGetProperty(gs, 0, "State");
    if (*seed && *state && mxIsUint32(*seed) && mxGetNumberOfElements(*seed) == 1 && mxIsUint32(*state)
        && mxGetNumberOfElements(*state) == RNG_MT_WORDS) {
        return 1;
    }
    if (*seed) {
        mxDestroyArray(*seed);
    }
    if (*state) {
        mxDestroyArray(*state);
    }
    *seed = *state = NULL;
    return 0;
}

/* RandStream.getGlobalStream (directly, or through feval where the
   release does not call a static method by name); NULL if neither works */
static mxArray *global_stream(void)
{
    mxArray *gs = NULL, *in[1];
    if (!callml(1, &gs, 0, NULL, "RandStream.getGlobalStream") && gs) {
        return gs;
    }
    gs = NULL;
    in[0] = mxCreateString("RandStream.getGlobalStream");
    if (in[0] && (callml(1, &gs, 1, in, "feval") || !gs)) {
        gs = NULL;
    }
    if (in[0]) {
        mxDestroyArray(in[0]);
    }
    return gs;
}

/* 0: state read, 1: not handled here (use rng), MRT_ERR: error */
static int rng_pull_fast(mrt_ctx *c)
{
    static const char *const fn[3] = { "Type", "Seed", "State" };
    mxArray *gs = NULL, *sd = NULL, *st = NULL, *t, *d;
    mrt_val *v = NULL, *in[1];
    const unsigned int *w;
    double *x;
    int k, rc;
    if (g_rng_mode < 0) {
        return 1;
    }
    gs = global_stream();
    if (!gs) {
        g_rng_mode = -1;
        g_rng_why = RNG_WHY_PULL_STREAM;
        return 1;
    }
    if (!prop_is(gs, "Type", "mt19937ar") || !prop_is(gs, "NormalTransform", "Ziggurat")
        || !prop_flag(gs, "Antithetic", 0) || !prop_flag(gs, "FullPrecision", 1) || !mt_props(gs, &sd, &st)) {
        mxDestroyArray(gs);
        g_rng_why = RNG_WHY_PULL_PROPS;
        return 1;
    }
    if (g_rng_mode == 0) {
        /* first read of the session: the same as rng's settings? */
        mxArray *r = NULL, *f, *g;
        int same = 0;
        if (!callml(1, &r, 0, NULL, "rng") && r && mxIsStruct(r)) {
            f = mxGetField(r, 0, "Type");
            g = mxGetField(r, 0, "State");
            same = f && prop_is_char(f, "twister") && g && mxIsUint32(g)
                   && mxGetNumberOfElements(g) == RNG_MT_WORDS
                   && !memcmp(mxGetData(g), mxGetData(st), RNG_MT_WORDS * sizeof(unsigned int));
        }
        if (r) {
            mxDestroyArray(r);
        }
        if (!same) {
            g_rng_mode = -1;
            g_rng_why = RNG_WHY_PULL_CHECK;
            mxDestroyArray(sd);
            mxDestroyArray(st);
            mxDestroyArray(gs);
            return 1;
        }
    }
    t = mxCreateStructMatrix(1, 1, 3, (const char **)fn);
    d = mxCreateDoubleMatrix(RNG_MT_WORDS, 1, mxREAL);
    if (!t || !d) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    w = (const unsigned int *)mxGetData(st);
    x = mxGetDoubles(d);
    for (k = 0; k < RNG_MT_WORDS; k++) {
        x[k] = (double)w[k];
    }
    g_rng_seed = (double)*(const unsigned int *)mxGetData(sd);
    mxSetField(t, 0, "Type", mxCreateString("twister"));
    mxSetField(t, 0, "Seed", mxCreateDoubleScalar(g_rng_seed));
    mxSetField(t, 0, "State", d);
    mxDestroyArray(sd);
    mxDestroyArray(st);
    rc = from_mx(c, t, &v);
    mxDestroyArray(t);
    if (rc) {
        mxDestroyArray(gs);
        return MRT_ERR;
    }
    in[0] = v;
    rc = mrt_call(c, "rng", 0, NULL, 1, in);
    mrt_free(v);
    if (rc) {
        mxDestroyArray(gs);
        return MRT_ERR;
    }
    g_rng_gs = gs;
    return 0;
}

/* 0: written, 1: failed */
static int rng_set_state(mxArray *gs, mxArray *u)
{
    mxArray *in[3], *out = NULL;
    static const char *const fn[2] = { "type", "subs" };
    int bad;
    if (g_rng_setter == 0) {
        mxSetProperty(gs, 0, "State", u);
        return 0;
    }
    in[0] = gs;
    in[1] = mxCreateStructMatrix(1, 1, 2, fn);
    in[2] = u;
    if (!in[1]) {
        return 1;
    }
    mxSetField(in[1], 0, "type", mxCreateString("."));
    mxSetField(in[1], 0, "subs", mxCreateString("State"));
    bad = callml(1, &out, 3, in, "subsasgn");
    if (out) {
        mxDestroyArray(out);
    }
    mxDestroyArray(in[1]);
    return bad;
}

/* does MATLAB's global stream now have this Seed and State? */
static int rng_state_shown(double seed, const mxArray *u)
{
    mxArray *g2 = global_stream(), *sd = NULL, *st = NULL;
    int same = 0;
    if (g2 && mt_props(g2, &sd, &st)) {
        same = *(const unsigned int *)mxGetData(sd) == (unsigned int)seed
               && !memcmp(mxGetData(st), mxGetData(u), RNG_MT_WORDS * sizeof(unsigned int));
        mxDestroyArray(sd);
        mxDestroyArray(st);
    }
    if (g2) {
        mxDestroyArray(g2);
    }
    return same;
}

/* 0: written, 1: not handled here (use rng), MRT_ERR: error */
static int rng_push_fast(mrt_ctx *c)
{
    mrt_val *s = NULL;
    mxArray *a = NULL, *f, *u = NULL, *gs = g_rng_gs;
    char ty[32];
    double seed;
    const double *x;
    unsigned int *w;
    int k, ok = 1;
    g_rng_gs = NULL;
    if (!gs && g_rng_mode >= 0) {
        /* the code set the whole state (rng(seed, type), ...) without
           reading MATLAB's: the global stream and its Seed now */
        mxArray *sd = NULL;
        gs = global_stream();
        if (gs && (!prop_is(gs, "Type", "mt19937ar") || !prop_is(gs, "NormalTransform", "Ziggurat") ||
                   !prop_flag(gs, "Antithetic", 0) || !prop_flag(gs, "FullPrecision", 1))) {
            mxDestroyArray(gs);
            gs = NULL;
        }
        if (gs) {
            sd = mxGetProperty(gs, 0, "Seed");
            if (!sd || !mxIsUint32(sd) || mxGetNumberOfElements(sd) != 1) {
                mxDestroyArray(gs);
                gs = NULL;
            } else {
                g_rng_seed = (double)*(const unsigned int *)mxGetData(sd);
            }
        }
        if (sd) {
            mxDestroyArray(sd);
        }
    }
    if (!gs) {
        if (g_rng_mode >= 0) {
            g_rng_why = RNG_WHY_PUSH_STREAM;
        }
        return 1;
    }
    if (mrt_call(c, "rng", 1, &s, 0, NULL) || to_mx(c, s, &a)) {
        mrt_free(s);
        mxDestroyArray(gs);
        return MRT_ERR;
    }
    mrt_free(s);
    f = mxGetField(a, 0, "Type");
    if (!f || mxGetString(f, ty, sizeof ty) || strcmp(ty, "twister")) {
        ok = 0;
        g_rng_why = RNG_WHY_PUSH_TYPE;
    }
    f = mxGetField(a, 0, "Seed");
    if (!f || !mxIsDouble(f) || mxGetNumberOfElements(f) != 1) {
        ok = 0;
    }
    seed = ok ? *mxGetDoubles(f) : 0.0;
    f = mxGetField(a, 0, "State");
    if (!f || !mxIsDouble(f) || mxGetNumberOfElements(f) != RNG_MT_WORDS) {
        ok = 0;
    }
    if (ok) {
        u = mxCreateNumericMatrix(RNG_MT_WORDS, 1, mxUINT32_CLASS, mxREAL);
        if (!u) {
            ok = 0;
        }
    }
    if (ok) {
        x = mxGetDoubles(f);
        w = (unsigned int *)mxGetData(u);
        for (k = 0; k < RNG_MT_WORDS; k++) {
            w[k] = (unsigned int)x[k];
        }
    }
    mxDestroyArray(a);
    if (ok && seed != g_rng_seed) {
        /* rng(seed) inside the call: the stream starts over from that seed */
        mxArray *in[2];
        in[0] = gs;
        in[1] = mxCreateNumericMatrix(1, 1, mxUINT32_CLASS, mxREAL);
        if (!in[1]) {
            ok = 0;
        } else {
            *(unsigned int *)mxGetData(in[1]) = (unsigned int)seed;
            ok = !callml(0, NULL, 2, in, "reset");
            mxDestroyArray(in[1]);
            if (!ok) {
                g_rng_why = RNG_WHY_PUSH_RESET;
            }
        }
    }
    if (ok && rng_set_state(gs, u)) {
        ok = 0;
        g_rng_why = RNG_WHY_PUSH_CHECK;
    }
    if (ok && g_rng_mode == 0) {
        /* first write of the session: does MATLAB's global stream show it?
           If not, the assignment s.State = u once more */
        int same = rng_state_shown(seed, u);
        if (!same && g_rng_setter == 0) {
            g_rng_setter = 1;
            same = !rng_set_state(gs, u) && rng_state_shown(seed, u);
        }
        g_rng_mode = same ? 1 : -1;
        ok = same;
        if (!same) {
            g_rng_why = RNG_WHY_PUSH_CHECK;
        }
    }
    if (u) {
        mxDestroyArray(u);
    }
    mxDestroyArray(gs);
    return ok ? 0 : 1;
}

static int rng_from_matlab(mrt_ctx *c)
{
    mxArray *s = NULL, *t;
    mrt_val *v = NULL, *in[1];
    int rc, j;
    static const char *const conv[2] = { "Seed", "State" };
    rc = rng_pull_fast(c);
    if (rc != 1) {
        g_prof[8] += rc == 0;
        return rc;
    }
    g_prof[9] += 1.0;
    if (callml(1, &s, 0, NULL, "rng") || !s) {
        return mrt_error(c, "ipc:mex:rng", "Could not read MATLAB's random number generator settings.");
    }
    t = mxDuplicateArray(s);
    mxDestroyArray(s);
    for (j = 0; j < 2 && t; j++) {
        mxArray *f = mxGetField(t, 0, conv[j]);
        if (f && !mxIsDouble(f)) {
            mxArray *d = num_to_double(f);
            if (!d) {
                mxDestroyArray(t);
                return mrt_error(c, "ipc:mex:rng", "Could not read MATLAB's random number generator settings.");
            }
            mxSetField(t, 0, conv[j], d);
            mxDestroyArray(f);
        }
    }
    if (!t) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    rc = from_mx(c, t, &v);
    mxDestroyArray(t);
    if (rc) {
        return MRT_ERR;
    }
    in[0] = v;
    rc = mrt_call(c, "rng", 0, NULL, 1, in);
    mrt_free(v);
    return rc;
}

static int rng_to_matlab(mrt_ctx *c)
{
    mrt_val *s = NULL;
    mxArray *a = NULL, *in[1];
    int j;
    static const char *const conv[2] = { "Seed", "State" };
    j = rng_push_fast(c);
    if (j != 1) {
        g_prof[10] += j == 0;
        return j;
    }
    g_prof[11] += 1.0;
    if (mrt_call(c, "rng", 1, &s, 0, NULL)) {
        return MRT_ERR;
    }
    if (to_mx(c, s, &a)) {
        mrt_free(s);
        return MRT_ERR;
    }
    mrt_free(s);
    for (j = 0; j < 2; j++) {
        mxArray *f = mxGetField(a, 0, conv[j]), *u = NULL, *x[1];
        if (!f) {
            continue;
        }
        x[0] = f;
        if (callml(1, &u, 1, x, "uint32") || !u) {
            mxDestroyArray(a);
            return mrt_error(c, "ipc:mex:rng", "Could not set MATLAB's random number generator settings.");
        }
        mxSetField(a, 0, conv[j], u);
        mxDestroyArray(f);
    }
    in[0] = a;
    if (callml(0, NULL, 1, in, "rng")) {
        mxDestroyArray(a);
        return mrt_error(c, "ipc:mex:rng", "Could not set MATLAB's random number generator settings.");
    }
    mxDestroyArray(a);
    return 0;
}
#endif

#ifdef IPC_CTRL
/* the MATLAB release (version('-release'), '2019b' -> 2019.5) for the
   Control layer, whose definitions follow it (ctrl_release) */
static void set_release(mrt_ctx *c)
{
    static double cached = 0.0;      /* the release does not change in a session */
    mxArray *in[1], *r = NULL;
    char buf[16];
    int year = 0;
    char half = 'a';
    if (cached > 0.0) {
        c->release = cached;
        return;
    }
    in[0] = mxCreateString("-release");
    if (!in[0]) {
        return;
    }
    if (!callml(1, &r, 1, in, "version") && r && mxGetString(r, buf, sizeof buf) == 0 &&
        sscanf(buf, "%d%c", &year, &half) >= 1 && year >= 2000) {
        c->release = year + (half == 'b' ? 0.5 : 0.0);
        cached = c->release;
    }
    if (r) {
        mxDestroyArray(r);
    }
    mxDestroyArray(in[0]);
}

/* ctrl_uyum of the MATLAB session ('kesin' or 'matlab'; matlab/ctrl):
   'matlab' makes the Control layer follow MATLAB's procedure where it
   would otherwise give a more accurate result (stepinfo grid) */
static void set_mode(mrt_ctx *c)
{
    mxArray *r = NULL;
    char buf[16];
    if (!callml(1, &r, 0, NULL, "ctrl_uyum") && r && mxGetString(r, buf, sizeof buf) == 0) {
        c->ctrl_mode = strcmp(buf, "matlab") == 0;
    }
    if (r) {
        mxDestroyArray(r);
    }
}

/* both, when the Control layer first reads them */
static void ctrl_from_matlab(mrt_ctx *c)
{
    set_release(c);
    set_mode(c);
}
#endif

/* ---- gateway ---------------------------------------------------------------- */
typedef struct {
    mrt_ctx *c;
    mrt_val **in, **out;
    int nin, nout;
} call_t;

static void call_free(call_t *k)
{
    int i;
    if (k->in) {
        for (i = 0; i < k->nin; i++) {
            mrt_free(k->in[i]);
        }
        free(k->in);
    }
    if (k->out) {
        for (i = 0; i < k->nout; i++) {
            mrt_free(k->out[i]);
        }
        free(k->out);
    }
    free(k->c);
}

/* MATLAB error with the context's identifier and message (frees first) */
static void fail(call_t *k)
{
    char id[128], msg[1024];
    g_prof[7] += 1.0;
    strcpy(id, k->c ? k->c->errid : "MATLAB:nomem");
    strcpy(msg, k->c ? k->c->errmsg : "Out of memory.");
    call_free(k);
    if (id[0] && strchr(id, ':')) {
        mexErrMsgIdAndTxt(id, "%s", msg);
    }
    mexErrMsgTxt(msg);
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    call_t k;
    int i, rc, nslot;
    double t0, t1, t2;
    long long n0 = mrt__nnew;
    if ((nrhs == 1 || nrhs == 2) && mxIsChar(prhs[0]) && prof_request(nlhs, plhs, nrhs, prhs)) {
        return;
    }
    mexAtExit(mrt_pool_trim);       /* free the small-value pool at unload */
    t0 = now_us();
    g_prof[0] += 1.0;
    memset(&k, 0, sizeof k);
    k.c = (mrt_ctx *)malloc(sizeof(mrt_ctx));
    if (!k.c) {
        fail(&k);
    }
    mrt_ctx_init(k.c);
    k.c->warn_display = 1;
    k.c->warn_cb = cb_warning;
    k.c->out_cb = cb_output;
#ifdef IPC_CTRL
    k.c->ctrl_pull = ctrl_from_matlab;
#endif
    k.nin = nrhs;
    nslot = nlhs > 1 ? nlhs : 1;
    k.in = (mrt_val **)calloc((size_t)(nrhs > 0 ? nrhs : 1), sizeof(mrt_val *));
    k.out = (mrt_val **)calloc((size_t)nslot, sizeof(mrt_val *));
    k.nout = nslot;
    if (!k.in || !k.out) {
        mrt_error(k.c, "MATLAB:nomem", "Out of memory.");
        fail(&k);
    }
    for (i = 0; i < nrhs; i++) {
        if (from_mx(k.c, prhs[i], &k.in[i])) {
            fail(&k);
        }
    }
#ifdef IPC_RNG
    /* MATLAB's generator state is read only when the code reaches a
       random number function (rand, randn, randi, randperm, rng), and
       written back only then */
    k.c->rng_pull = rng_from_matlab;
    g_rng_gs = NULL;
#endif
    t1 = now_us();
    g_prof[2] += t1 - t0;
    rc = IPC_ENTRY(k.c, nlhs, k.out, nrhs, k.in);
    t2 = now_us();
    g_prof[3] += t2 - t1;
#ifdef IPC_RNG
    if (k.c->rng_used) {
        /* the stream advances even when the call fails */
        char id[128], msg[1024];
        strcpy(id, k.c->errid);
        strcpy(msg, k.c->errmsg);
        mrt_clear_error(k.c);
        if (rng_to_matlab(k.c)) {
            fail(&k);
        }
        strcpy(k.c->errid, id);
        strcpy(k.c->errmsg, msg);
    }
#endif
    t1 = now_us();
    g_prof[4] += t1 - t2;
    if (rc) {
        g_prof[1] += t1 - t0;
        fail(&k);
    }
    for (i = 0; i < nslot; i++) {
        if (!k.out[i]) {
            if (i < nlhs) {
                mrt_error(k.c, "MATLAB:unassignedOutputs", "One or more output arguments not assigned during call to '%s'.",
                          STR(IPC_ENTRY) + 4);
                break;
            }
            continue;
        }
        if (to_mx(k.c, k.out[i], &plhs[i])) {
            break;
        }
    }
    if (i < nslot) {
        int j;
        for (j = 0; j < i; j++) {
            if (plhs[j]) {
                mxDestroyArray(plhs[j]);
                plhs[j] = NULL;
            }
        }
        fail(&k);
    }
    call_free(&k);
    t2 = now_us();
    g_prof[5] += t2 - t1;
    g_prof[1] += t2 - t0;
    g_prof[6] += (double)(mrt__nnew - n0);
}
