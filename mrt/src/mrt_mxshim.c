/*
 * mrt_mxshim.c - MATLAB's C matrix API on mrt values (see mrt_mxshim.h).
 */
#include "mrt_mxshim.h"
#include "mrt_internal.h"

#include <math.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_MSC_VER)
#define MRT_TLS __declspec(thread)
#else
#define MRT_TLS __thread
#endif

#define MAXOUT 32

typedef struct mx_frame {
    mrt_ctx *c;
    jmp_buf jb;
    mrt_val **made;          /* values created by the gateway (one reference each) */
    size_t nmade, capmade;
    void **mem;              /* mxMalloc / mxCalloc blocks */
    size_t nmem, capmem;
    struct mx_frame *prev;   /* enclosing call (a gateway calling mrt code calling a gateway) */
} mx_frame;

static MRT_TLS mx_frame *g_cur = NULL;

static void release(mx_frame *f)
{
    size_t k;
    for (k = 0; k < f->nmade; k++) {
        mrt_free(f->made[k]);
    }
    for (k = 0; k < f->nmem; k++) {
        free(f->mem[k]);
    }
    free(f->made);
    free(f->mem);
}

int mrt_mx_call(mrt_ctx *c, mrt_mx_gateway gw, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mx_frame *f;
    mxArray *plhs[MAXOUT];
    int k, rc;
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (nout > MAXOUT) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    f = (mx_frame *)calloc(1, sizeof(mx_frame));
    if (!f) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (k = 0; k < MAXOUT; k++) {
        plhs[k] = NULL;
    }
    f->c = c;
    f->prev = g_cur;
    g_cur = f;
    if (setjmp(f->jb) == 0) {
        gw(nout, plhs, nin, (const mxArray **)in);
        for (k = 0; k < nout; k++) {
            out[k] = mrt_ref(plhs[k]);
        }
        if (nout == 0 && plhs[0]) {
            /* MATLAB keeps out[0] for ans; nothing to return here */
        }
        rc = 0;
    } else {
        for (k = 0; k < nout; k++) {
            mrt_free(out[k]);
            out[k] = NULL;
        }
        rc = MRT_ERR;
    }
    g_cur = f->prev;
    release(f);
    free(f);
    return rc;
}

static mx_frame *cur(void)
{
    /* outside mrt_mx_call: a programming error; abort rather than corrupt */
    if (!g_cur) {
        fprintf(stderr, "mrt_mxshim: MATLAB API call outside mrt_mx_call\n");
        abort();
    }
    return g_cur;
}

static void fail(const char *id, const char *msg)
{
    mx_frame *f = cur();
    mrt_error(f->c, id, "%s", msg);
    longjmp(f->jb, 1);
}

static void nomem(void)
{
    fail("MATLAB:nomem", "Out of memory.");
}

/* ---- errors -------------------------------------------------------------- */
void mrt_mx_ErrMsgIdAndTxt(const char *id, const char *fmt, ...)
{
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    fail(id ? id : "", msg);
}

void mrt_mx_ErrMsgTxt(const char *msg)
{
    fail("", msg);
}

void mrt_mx_WarnMsgIdAndTxt(const char *id, const char *fmt, ...)
{
    char msg[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    mrt_warning(cur()->c, id ? id : "", "%s", msg);
}

/* ---- tracking ------------------------------------------------------------ */
static mrt_val *track(mrt_val *v)
{
    mx_frame *f = cur();
    if (!v) {
        longjmp(f->jb, 1);           /* mrt_new set the error */
    }
    if (f->nmade == f->capmade) {
        size_t cap = f->capmade ? 2 * f->capmade : 64;
        mrt_val **p = (mrt_val **)realloc(f->made, cap * sizeof(mrt_val *));
        if (!p) {
            mrt_free(v);
            nomem();
        }
        f->made = p;
        f->capmade = cap;
    }
    f->made[f->nmade++] = v;
    return v;
}

static void *track_mem(void *p)
{
    mx_frame *f = cur();
    if (!p) {
        nomem();
    }
    if (f->nmem == f->capmem) {
        size_t cap = f->capmem ? 2 * f->capmem : 16;
        void **q = (void **)realloc(f->mem, cap * sizeof(void *));
        if (!q) {
            free(p);
            nomem();
        }
        f->mem = q;
        f->capmem = cap;
    }
    f->mem[f->nmem++] = p;
    return p;
}

void *mrt_mx_Malloc(size_t n)
{
    return track_mem(malloc(n ? n : 1));
}

void *mrt_mx_Calloc(size_t n, size_t size)
{
    return track_mem(calloc(n ? n : 1, size ? size : 1));
}

void mrt_mx_Free(void *p)
{
    mx_frame *f = cur();
    size_t k = f->nmem;
    if (!p) {
        return;
    }
    while (k-- > 0) {
        if (f->mem[k] == p) {
            f->mem[k] = f->mem[--f->nmem];
            free(p);
            return;
        }
    }
}

void mrt_mx_DestroyArray(mxArray *a)
{
    mx_frame *f = cur();
    size_t k = f->nmade;
    if (!a) {
        return;
    }
    while (k-- > 0) {
        if (f->made[k] == a) {
            f->made[k] = f->made[--f->nmade];
            mrt_free(a);
            return;
        }
    }
}

/* ---- creation ------------------------------------------------------------ */
mxArray *mrt_mx_CreateDoubleMatrix(size_t m, size_t n, mxComplexity cplx)
{
    return track(mrt_new2(cur()->c, MRT_DOUBLE, cplx == mxCOMPLEX, (mrt_int)m, (mrt_int)n));
}

mxArray *mrt_mx_CreateDoubleScalar(double x)
{
    return track(mrt_scalar(cur()->c, x));
}

mxArray *mrt_mx_CreateLogicalScalar(mxLogical b)
{
    return track(mrt_bool_scalar(cur()->c, b != 0));
}

mxArray *mrt_mx_CreateNumericArray(size_t nd, const mwSize *dims, mxClassID cls, mxComplexity cplx)
{
    mrt_int d[MRT_MAXND];
    size_t k;
    if (nd > MRT_MAXND) {
        fail("mrt:mx", "too many dimensions");
    }
    for (k = 0; k < nd; k++) {
        d[k] = (mrt_int)dims[k];
    }
    if (cls == mxDOUBLE_CLASS) {
        return track(mrt_new(cur()->c, MRT_DOUBLE, cplx == mxCOMPLEX, (int)nd, d));
    }
    if (cls == mxLOGICAL_CLASS) {
        return track(mrt_new(cur()->c, MRT_LOGICAL, 0, (int)nd, d));
    }
    fail("mrt:mx", "mxCreateNumericArray: class not supported");
    return NULL;
}

mxArray *mrt_mx_CreateString(const char *s)
{
    return track(mrt_str(cur()->c, s ? s : ""));
}

mxArray *mrt_mx_CreateCellMatrix(size_t m, size_t n)
{
    return track(mrt_new2(cur()->c, MRT_CELL, 0, (mrt_int)m, (mrt_int)n));
}

mxArray *mrt_mx_CreateStructMatrix(size_t m, size_t n, int nf, const char **names)
{
    mrt_int d[2];
    d[0] = (mrt_int)m;
    d[1] = (mrt_int)n;
    return track(mrt_new_struct(cur()->c, 2, d, nf, (const char *const *)names));
}

mxArray *mrt_mx_DuplicateArray(const mxArray *a)
{
    /* top-level copy: contents of cells and structs stay shared */
    return track(mrt_copy(cur()->c, a));
}

/* ---- queries ------------------------------------------------------------- */
int mrt_mx_IsDouble(const mxArray *a) { return a->cls == MRT_DOUBLE; }
int mrt_mx_IsLogical(const mxArray *a) { return a->cls == MRT_LOGICAL; }
int mrt_mx_IsChar(const mxArray *a) { return a->cls == MRT_CHAR; }
int mrt_mx_IsCell(const mxArray *a) { return a->cls == MRT_CELL; }
int mrt_mx_IsStruct(const mxArray *a) { return a->cls == MRT_STRUCT; }
int mrt_mx_IsNumeric(const mxArray *a) { return a->cls == MRT_DOUBLE; }
int mrt_mx_IsComplex(const mxArray *a) { return a->cls == MRT_DOUBLE && a->cplx; }
int mrt_mx_IsSparse(const mxArray *a) { (void)a; return 0; }
int mrt_mx_IsEmpty(const mxArray *a) { return a->n == 0; }
int mrt_mx_IsInf(double x) { return x == HUGE_VAL || x == -HUGE_VAL; }
size_t mrt_mx_GetM(const mxArray *a) { return (size_t)a->dim[0]; }
size_t mrt_mx_GetN(const mxArray *a) { return (size_t)mrt_cols(a); }
size_t mrt_mx_GetNumberOfElements(const mxArray *a) { return (size_t)a->n; }
size_t mrt_mx_GetNumberOfDimensions(const mxArray *a) { return (size_t)a->nd; }
const mwSize *mrt_mx_GetDimensions(const mxArray *a) { return (const mwSize *)a->dim; }

mxClassID mrt_mx_GetClassID(const mxArray *a)
{
    switch (a->cls) {
    case MRT_DOUBLE: return mxDOUBLE_CLASS;
    case MRT_LOGICAL: return mxLOGICAL_CLASS;
    case MRT_CHAR: return mxCHAR_CLASS;
    case MRT_CELL: return mxCELL_CLASS;
    case MRT_STRUCT: return mxSTRUCT_CLASS;
    default: return mxUNKNOWN_CLASS;
    }
}

/* ---- data ---------------------------------------------------------------- */
double *mrt_mx_GetDoubles(const mxArray *a)
{
    return (a->cls == MRT_DOUBLE && !a->cplx) ? (double *)a->data : NULL;
}

double *mrt_mx_GetPr(const mxArray *a)
{
    return a->cls == MRT_DOUBLE ? (double *)a->data : NULL;
}

mxComplexDouble *mrt_mx_GetComplexDoubles(const mxArray *a)
{
    return (a->cls == MRT_DOUBLE && a->cplx) ? (mxComplexDouble *)a->data : NULL;
}

mxLogical *mrt_mx_GetLogicals(const mxArray *a)
{
    return a->cls == MRT_LOGICAL ? (mxLogical *)a->data : NULL;
}

double mrt_mx_GetScalar(const mxArray *a)
{
    return a->n > 0 ? mrt__getd(a, 0) : 0.0;
}

int mrt_mx_GetString(const mxArray *a, char *buf, size_t len)
{
    mrt_int k, n;
    if (len == 0) {
        return 1;
    }
    buf[0] = '\0';
    if (a->cls != MRT_CHAR) {
        return 1;
    }
    n = a->n;
    for (k = 0; k < n && (size_t)k + 1 < len; k++) {
        mrt_char ch = mrt_ch(a)[k];
        buf[k] = (char)(ch < 128 ? ch : '?');
    }
    buf[k] = '\0';
    return k < n ? 1 : 0;
}

/* ---- cells and structs --------------------------------------------------- */
mxArray *mrt_mx_GetCell(const mxArray *a, size_t i)
{
    if (a->cls != MRT_CELL || (mrt_int)i >= a->n) {
        return NULL;
    }
    return mrt_cells(a)[i];
}

void mrt_mx_SetCell(mxArray *a, size_t i, mxArray *v)
{
    mrt_val **p;
    if (a->cls != MRT_CELL || (mrt_int)i >= a->n) {
        fail("mrt:mx", "mxSetCell: index out of range");
    }
    p = mrt_cells(a) + i;
    mrt_free(*p);
    *p = v ? mrt_ref(v) : mrt_empty();
}

static int field_of(const mxArray *a, const char *name)
{
    int j;
    if (a->cls != MRT_STRUCT) {
        return -1;
    }
    for (j = 0; j < a->nf; j++) {
        if (strcmp(a->fn[j], name) == 0) {
            return j;
        }
    }
    return -1;
}

mxArray *mrt_mx_GetField(const mxArray *a, size_t i, const char *name)
{
    int j = field_of(a, name);
    if (j < 0 || (mrt_int)i >= a->n) {
        return NULL;
    }
    return ((mrt_val **)a->data)[(mrt_int)i * a->nf + j];
}

void mrt_mx_SetField(mxArray *a, size_t i, const char *name, mxArray *v)
{
    int j = field_of(a, name);
    mrt_val **p;
    if (j < 0 || (mrt_int)i >= a->n) {
        fail("mrt:mx", "mxSetField: no such field or index out of range");
    }
    p = (mrt_val **)a->data + ((mrt_int)i * a->nf + j);
    mrt_free(*p);
    *p = v ? mrt_ref(v) : mrt_empty();
}

int mrt_mx_AddField(mxArray *a, const char *name)
{
    int j = field_of(a, name), nf;
    char **fn, *s;
    mrt_val **d;
    mrt_int i;
    if (a->cls != MRT_STRUCT) {
        return -1;
    }
    if (j >= 0) {
        return j;
    }
    nf = a->nf + 1;
    fn = (char **)malloc((size_t)nf * sizeof(char *));
    d = (mrt_val **)malloc((size_t)(a->n * nf > 0 ? a->n * nf : 1) * sizeof(mrt_val *));
    s = (char *)malloc(strlen(name) + 1);
    if (!fn || !d || !s) {
        free(fn);
        free(d);
        free(s);
        nomem();
    }
    strcpy(s, name);
    for (j = 0; j < a->nf; j++) {
        fn[j] = a->fn[j];
    }
    fn[a->nf] = s;
    for (i = 0; i < a->n; i++) {
        for (j = 0; j < a->nf; j++) {
            d[i * nf + j] = ((mrt_val **)a->data)[i * a->nf + j];
        }
        d[i * nf + a->nf] = mrt_empty();
    }
    free(a->fn);
    free(a->data);
    a->fn = fn;
    a->data = d;
    a->nf = nf;
    a->fcap = a->n == 1 ? nf : 0;
    return nf - 1;
}

int mrt_mx_GetNumberOfFields(const mxArray *a)
{
    return a->cls == MRT_STRUCT ? a->nf : 0;
}

const char *mrt_mx_GetFieldNameByNumber(const mxArray *a, int k)
{
    return (a->cls == MRT_STRUCT && k >= 0 && k < a->nf) ? a->fn[k] : NULL;
}

int mrt_mx_GetFieldNumber(const mxArray *a, const char *name)
{
    return field_of(a, name);
}
