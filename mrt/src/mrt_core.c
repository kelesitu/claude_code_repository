/*
 * mrt_core.c - contexts, errors, values (allocation, reference counts,
 * copies) and small helpers.
 */
#include "mrt_internal.h"

#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#if defined(_MSC_VER) || defined(__GLIBC__)
#include <malloc.h>
#endif

/* ---- context ------------------------------------------------------------ */
void mrt_ctx_init(mrt_ctx *c)
{
    memset(c, 0, sizeof(*c));
    mrt_rng_init(&c->rng);
}

static void copy_str(char *dst, size_t size, const char *src)
{
    size_t n = strlen(src);
    if (n >= size) {
        n = size - 1;
    }
    memcpy(dst, src, n);
    dst[n] = '\0';
}

int mrt_error(mrt_ctx *c, const char *id, const char *fmt, ...)
{
    va_list ap;
    if (id && c->bi_cur && id[0] == 'M' && strncmp(id, "MATLAB:TooMany", 14) == 0 &&
        mrt__is_mlbuiltin(c->bi_cur)) {
        /* a function MATLAB builds in (not a .m file) */
        if (strcmp(id + 14, "Outputs") == 0) {
            id = "MATLAB:maxlhs";
        } else if (strcmp(id + 14, "Inputs") == 0) {
            id = "MATLAB:maxrhs";
        }
    }
    copy_str(c->errid, sizeof(c->errid), id ? id : "");
    va_start(ap, fmt);
    vsnprintf(c->errmsg, sizeof(c->errmsg), fmt, ap);
    va_end(ap);
    return MRT_ERR;
}

void mrt_warning(mrt_ctx *c, const char *id, const char *fmt, ...)
{
    va_list ap;
    copy_str(c->warnid, sizeof(c->warnid), id ? id : "");
    va_start(ap, fmt);
    vsnprintf(c->warnmsg, sizeof(c->warnmsg), fmt, ap);
    va_end(ap);
    c->nwarn++;
    /* a disabled warning still updates lastwarn (MATLAB does the same) */
    if (c->warn_display && c->warn_cb && mrt__warning_enabled(c, c->warnid)) {
        c->warn_cb(c, c->warnid, c->warnmsg);
    }
}

int mrt__warning_enabled(const mrt_ctx *c, const char *id)
{
    int k;
    if (c->warn_all_off) {
        /* 'off','all' then 'on',id: the list holds the enabled ids */
        for (k = 0; k < c->nwarn_off; k++) {
            if (strcmp(c->warn_off[k], id) == 0) {
                return 1;
            }
        }
        return 0;
    }
    for (k = 0; k < c->nwarn_off; k++) {
        if (strcmp(c->warn_off[k], id) == 0) {
            return 0;
        }
    }
    return 1;
}

void mrt_clear_error(mrt_ctx *c)
{
    c->errid[0] = '\0';
    c->errmsg[0] = '\0';
}

/* ---- values ------------------------------------------------------------- */
#define MRT_MAXNUMEL ((mrt_int)1 << 48)

/* the shared [] (0x0 double): immortal, never written; new cells and
   struct fields start out holding it */
static mrt_val g_empty = { -1, MRT_DOUBLE, 0, 2, 0, { 0, 0, 1, 1, 1, 1, 1, 1 }, NULL, 0, 0, NULL, 0 };

mrt_val *mrt_empty(void)
{
    return &g_empty;
}

/* the literal [] on the right of x(...) = []: MATLAB deletes elements only
   for that syntax (a variable holding [] is assigned, a size error) */
static mrt_val g_null = { -1, MRT_DOUBLE, 0, 2, 0, { 0, 0, 1, 1, 1, 1, 1, 1 }, NULL, 0, 0, NULL, 0 };

mrt_val *mrt_null(void)
{
    return &g_null;
}

static size_t elem_size(mrt_cls cls, int cplx)
{
    switch (cls) {
    case MRT_DOUBLE:
        return cplx ? 2 * sizeof(double) : sizeof(double);
    case MRT_LOGICAL:
        return sizeof(mrt_bool);
    case MRT_CHAR:
        return sizeof(mrt_char);
    case MRT_CELL:
        return sizeof(mrt_val *);
    case MRT_SINGLE:
        return cplx ? 2 * sizeof(float) : sizeof(float);
    case MRT_INT8:
    case MRT_UINT8:
        return 1;
    case MRT_INT16:
    case MRT_UINT16:
        return 2;
    case MRT_INT32:
    case MRT_UINT32:
        return 4;
    case MRT_INT64:
    case MRT_UINT64:
        return 8;
    default:
        return 0;
    }
}

/* normalized size: nd >= 2, negative -> 0, trailing singletons dropped */
int mrt__norm_dims(mrt_ctx *c, int nd, const mrt_int *dim, int *ndo, mrt_int *dimo, mrt_int *n)
{
    int k;
    double prod = 1.0;
    mrt_int p = 1;
    if (nd > MRT_MAXND) {
        for (k = MRT_MAXND; k < nd; k++) {
            if (dim[k] != 1) {
                return mrt_error(c, "mrt:maxdims", "Arrays with more than %d dimensions are not supported.", MRT_MAXND);
            }
        }
        nd = MRT_MAXND;
    }
    for (k = 0; k < MRT_MAXND; k++) {
        dimo[k] = 1;
    }
    for (k = 0; k < nd; k++) {
        dimo[k] = dim[k] < 0 ? 0 : dim[k];
    }
    if (nd < 2) {
        if (nd == 1) {
            dimo[1] = 1;
        } else {
            dimo[0] = 0;
            dimo[1] = 0;
        }
        nd = 2;
    }
    while (nd > 2 && dimo[nd - 1] == 1) {
        nd--;
    }
    for (k = 0; k < nd; k++) {
        prod *= (double)dimo[k];
        p *= dimo[k];
    }
    if (prod > (double)MRT_MAXNUMEL) {
        return mrt_error(c, "MATLAB:pmaxsize", "Requested array exceeds the maximum possible variable size.");
    }
    *ndo = nd;
    *n = p;
    return 0;
}

/* size of the header in front of data stored in the same block (a
   multiple of 16, so the data is aligned for any element type) */
#define HDR ((sizeof(mrt_val) + 15u) & ~(size_t)15u)

/* small-value pool: blocks of POOL_SZ bytes (a header and up to 64 bytes
   of data: 8 doubles, 4 complex, 8 cell elements, 64 chars), kept in a
   per-thread list of at most POOL_MAX blocks. Without it every scalar is a
   malloc/free pair, which costs 3-10 times more on Windows' heap. */
#define POOL_SZ (HDR + 64u)
#define POOL_MAX 4096
/* pools for larger values (classes 2-4: up to 512 bytes of data, an 8x8
   double matrix or a 64-element vector; 4 KB, a 22x22 matrix; 32 KB, a
   64x64 matrix), which otherwise go to the heap at every step of a loop
   (on Windows a heap block of 1 KB costs about ten times a pool block);
   at most POOLK_MAX[k] blocks of class k are kept per thread (about 1.7 MB
   in all for classes 2-4) */
#define NPOOLK 5
static const size_t POOLK_SZ[NPOOLK] = { 0, HDR + 64u, HDR + 512u, HDR + 4096u, HDR + 32768u };
static const int POOLK_MAX[NPOOLK] = { 0, 4096, 1024, 128, 16 };
#if defined(__SANITIZE_ADDRESS__) || defined(MRT_NO_POOL)
#define USE_POOL 0
#else
#define USE_POOL 1
#endif
#if defined(_MSC_VER)
#define MRT_TLS __declspec(thread)
#else
#define MRT_TLS __thread
#endif
static MRT_TLS void *g_pool = NULL;
static MRT_TLS int g_npool = 0;
/* struct field names up to NAME_SZ - 1 characters: blocks of a per-thread
   list (a struct of 50 fields is 50 names; on Windows' heap each
   malloc/free pair costs ~40 ns) */
#define NAME_SZ 32u
#define NAME_MAX_POOL 8192
static MRT_TLS void *g_names = NULL;
static MRT_TLS int g_nnames = 0;
static MRT_TLS void *g_poolk[NPOOLK];
static MRT_TLS int g_npoolk[NPOOLK];

static mrt_val *pool_get(void)
{
    void *b = g_pool;
    if (b) {
        g_pool = *(void **)b;
        g_npool--;
        return (mrt_val *)b;
    }
    return (mrt_val *)malloc(POOL_SZ);
}

/* a block of pool class k (2-4) */
static mrt_val *poolk_get(int k)
{
    void *b = g_poolk[k];
    if (b) {
        g_poolk[k] = *(void **)b;
        g_npoolk[k]--;
        return (mrt_val *)b;
    }
    return (mrt_val *)malloc(POOLK_SZ[k]);
}

/* a block back to its pool (v->pool: its class, 1 the small values) */
static void pool_put(mrt_val *v)
{
    if (v->pool > 1) {
        int k = v->pool;
        if (g_npoolk[k] >= POOLK_MAX[k]) {
            free(v);
            return;
        }
        *(void **)v = g_poolk[k];
        g_poolk[k] = v;
        g_npoolk[k]++;
        return;
    }
    if (g_npool >= POOL_MAX) {
        free(v);
        return;
    }
    *(void **)v = g_pool;
    g_pool = v;
    g_npool++;
}

char *mrt__name_dup(const char *s)
{
    size_t n = strlen(s);
    char *d;
    if (USE_POOL && n < NAME_SZ) {
        d = (char *)g_names;
        if (d) {
            g_names = *(void **)d;
            g_nnames--;
        } else {
            d = (char *)malloc(NAME_SZ);
        }
    } else {
        d = (char *)malloc(n + 1);
    }
    if (d) {
        memcpy(d, s, n + 1);
    }
    return d;
}

void mrt__name_free(char *s)
{
    if (!s) {
        return;
    }
    if (USE_POOL && strlen(s) < NAME_SZ && g_nnames < NAME_MAX_POOL) {
        *(void **)s = g_names;
        g_names = s;
        g_nnames++;
        return;
    }
    free(s);
}

void mrt_pool_trim(void)
{
    while (g_names) {
        void *b = g_names;
        g_names = *(void **)b;
        free(b);
    }
    g_nnames = 0;
    int k;
    while (g_pool) {
        void *b = g_pool;
        g_pool = *(void **)b;
        free(b);
    }
    g_npool = 0;
    for (k = 2; k < NPOOLK; k++) {
        while (g_poolk[k]) {
            void *b = g_poolk[k];
            g_poolk[k] = *(void **)b;
            free(b);
        }
        g_npoolk[k] = 0;
    }
}

/* usable size of a malloc block (0: unknown, then every growth asks
   realloc) */
#if defined(_MSC_VER)
#define BLOCK_CAP(p) _msize(p)
#elif defined(__GLIBC__)
#define BLOCK_CAP(p) malloc_usable_size(p)
#else
#define BLOCK_CAP(p) ((size_t)0)
#endif

/* growth in place of an unshared numeric, logical or char array whose
   elements keep their linear positions (a vector that gets longer, an
   array that gets more columns, an empty array): the block grows by half
   again when it is full, so that a loop of x(end + 1) = v or x = [x, v]
   copies each element O(1) times. 0 done (*a has size dim, the new
   elements zero), 1 not possible (*a unchanged) */
int mrt__grow_lin(mrt_val **a, int nd, const mrt_int *dim)
{
    mrt_val *v = *a;
    mrt_int n0, n1;
    size_t es, need, old;
    if (!v || v->refs != 1 || nd != 2 || dim[0] < 0 || dim[1] < 0 || v->cls == MRT_FUNC ||
        v->cls == MRT_STRUCT || v->cls == MRT_OBJECT || v->cls == MRT_CELL ||
        v->data != (void *)((char *)v + HDR)) {
        return 1;
    }
    n0 = v->n;
    if (dim[1] != 0 && dim[0] > PTRDIFF_MAX / dim[1]) {
        return 1;
    }
    n1 = dim[0] * dim[1];
    if (n1 < n0 || (n0 > 0 && !(v->nd == 2 && (v->dim[0] == dim[0] || (v->dim[1] == 1 && dim[1] == 1))))) {
        return 1;
    }
    es = elem_size(v->cls, v->cplx);
    if ((size_t)n1 > ((size_t)-1 - HDR) / 2 / es) {
        return 1;
    }
    need = HDR + (size_t)(n1 > 0 ? n1 : 1) * es;
    old = HDR + (size_t)(n0 > 0 ? n0 : 1) * es;
    if (v->pool) {
        if (need > POOLK_SZ[v->pool]) {
            mrt_val *w = (mrt_val *)malloc(need + need / 2);
            if (!w) {
                return 1;
            }
            memcpy(w, v, old);
            pool_put(v);
            v = w;
            v->pool = 0;
            v->fcap = need + need / 2 <= INT_MAX ? (int)(need + need / 2) : 0;
        }
    } else if (need > (v->fcap > 0 ? (size_t)v->fcap : BLOCK_CAP(v))) {
        /* (fcap of a numeric value: the bytes of a block grown here) */
        mrt_val *w = (mrt_val *)realloc(v, need + need / 2);
        if (!w) {
            return 1;
        }
        v = w;
        v->fcap = need + need / 2 <= INT_MAX ? (int)(need + need / 2) : 0;
    }
    v->data = (char *)v + HDR;
    if (n1 > n0) {
        memset((char *)v->data + (size_t)n0 * es, 0, (size_t)(n1 - n0) * es);
    }
    v->nd = 2;
    v->dim[0] = dim[0];
    v->dim[1] = dim[1];
    v->n = n1;
    *a = v;
    return 0;
}

/* number of values created (statistics of the MEX gateway) */
long long mrt__nnew = 0;

/* mrt_new for the common case: a 2-D numeric, logical or char array whose
   header and data fit a pool block (no dims normalisation, no memset of
   the header) */
static mrt_val *new_small2(mrt_cls cls, int cx, mrt_int m, mrt_int n2)
{
    mrt_int n = m * n2;
    size_t nb = (size_t)(n > 0 ? n : 1) * elem_size(cls, cx);
    mrt_val *v;
    if (HDR + nb > POOL_SZ) {
        return NULL;
    }
    v = pool_get();
    if (!v) {
        return NULL;
    }
    v->refs = 1;
    v->cls = cls;
    v->cplx = cx;
    v->nd = 2;
    v->n = n;
    v->dim[0] = m;
    v->dim[1] = n2;
    v->dim[2] = 1;
    v->dim[3] = 1;
    v->dim[4] = 1;
    v->dim[5] = 1;
    v->dim[6] = 1;
    v->dim[7] = 1;
    v->data = (char *)v + HDR;
    v->nf = 0;
    v->pool = 1;
    v->fn = NULL;
    v->fcap = 0;
    /* the block always holds POOL_SZ bytes: clearing all of its data part
       with a constant size compiles to a few stores */
    memset(v->data, 0, POOL_SZ - HDR);
    return v;
}

static mrt_val *new_general(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim, int zero);

mrt_val *mrt_new(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim)
{
    mrt__nnew++;
    if (USE_POOL && nd == 2 && dim[0] >= 0 && dim[1] >= 0 && dim[0] <= 64 && dim[1] <= 64 &&
        cls != MRT_FUNC && cls != MRT_STRUCT && cls != MRT_OBJECT && cls != MRT_CELL) {
        mrt_val *v = new_small2(cls, (cls == MRT_DOUBLE || cls == MRT_SINGLE) ? (cplx != 0) : 0,
                                dim[0], dim[1]);
        if (v) {
            return v;
        }
    }
    return new_general(c, cls, cplx, nd, dim, 1);
}

/* mrt_new for a numeric, logical or char value whose elements the caller
   writes in full: a large value's data is not zero-filled first */
mrt_val *mrt__new_nz(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim)
{
    if (cls == MRT_FUNC || cls == MRT_STRUCT || cls == MRT_OBJECT || cls == MRT_CELL ||
        (nd == 2 && dim[0] >= 0 && dim[1] >= 0 && dim[0] <= 64 && dim[1] <= 64)) {
        return mrt_new(c, cls, cplx, nd, dim);
    }
    mrt__nnew++;
    return new_general(c, cls, cplx, nd, dim, 0);
}

/* the general case of mrt_new, kept out of line so that the small-value
   path above needs no stack frame of its own */
#if defined(__GNUC__)
#define MRT_NOINL __attribute__((noinline))
#elif defined(_MSC_VER)
#define MRT_NOINL __declspec(noinline)
#else
#define MRT_NOINL
#endif
static MRT_NOINL mrt_val *new_general(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim, int zero)
{
    mrt_val *v;
    size_t es, bytes;
    int ndo;
    mrt_int d[MRT_MAXND], n;
    if (mrt__norm_dims(c, nd, dim, &ndo, d, &n)) {
        return NULL;
    }
    if (cls != MRT_FUNC && cls != MRT_STRUCT && cls != MRT_OBJECT) {
        /* numeric, logical, char and cell values: header and data in one
           block (one allocation per value) */
        int cx = (cls == MRT_DOUBLE || cls == MRT_SINGLE) ? (cplx != 0) : 0;
        size_t nb = (size_t)(n > 0 ? n : 1) * elem_size(cls, cx);
        if (n > 0 && nb / (size_t)n != elem_size(cls, cx)) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        int k = 1;
        while (USE_POOL && k < NPOOLK && HDR + nb > POOLK_SZ[k]) {
            k++;
        }
        if (cls == MRT_CELL) {
            zero = 1;
        }
        if (USE_POOL && k < NPOOLK) {
            v = k == 1 ? pool_get() : poolk_get(k);
            if (v) {
                memset(v, 0, zero ? HDR + nb : HDR);
                v->pool = k;
            }
        } else if (zero) {
            v = (mrt_val *)calloc(1, HDR + nb);
        } else {
            v = (mrt_val *)malloc(HDR + nb);
            if (v) {
                memset(v, 0, HDR);
            }
        }
        if (!v) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        v->refs = 1;
        v->cls = cls;
        v->cplx = cx;
        v->nd = ndo;
        v->n = n;
        memcpy(v->dim, d, sizeof(d));
        v->data = (char *)v + HDR;
        if (cls == MRT_CELL) {
            mrt_int k;
            for (k = 0; k < n; k++) {
                ((mrt_val **)v->data)[k] = &g_empty;
            }
        }
        return v;
    }
    v = (mrt_val *)calloc(1, sizeof(mrt_val));
    if (!v) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    v->refs = 1;
    v->cls = cls;
    v->cplx = (cls == MRT_DOUBLE || cls == MRT_SINGLE) ? (cplx != 0) : 0;
    v->nd = ndo;
    v->n = n;
    memcpy(v->dim, d, sizeof(d));
    if (cls == MRT_FUNC) {
        v->data = calloc(1, sizeof(mrt_fhandle));
        if (!v->data) {
            free(v);
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        return v;
    }
    if (cls == MRT_STRUCT) {
        return v;   /* mrt_new_struct allocates the field storage */
    }
    if (cls == MRT_OBJECT) {
        mrt_object *o = (mrt_object *)calloc(1, sizeof(mrt_object));
        if (!o) {
            free(v);
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        o->p = mrt_empty();
        o->meta = mrt_empty();
        v->data = o;
        return v;
    }
    es = elem_size(cls, v->cplx);
    bytes = (size_t)(n > 0 ? n : 1) * es;
    v->data = calloc(1, bytes);
    if (!v->data) {
        free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    if (cls == MRT_CELL) {
        mrt_int k;
        for (k = 0; k < n; k++) {
            ((mrt_val **)v->data)[k] = &g_empty;
        }
    }
    return v;
}

mrt_val *mrt_new2(mrt_ctx *c, mrt_cls cls, int cplx, mrt_int m, mrt_int n)
{
    mrt_int d[2];
    d[0] = m;
    d[1] = n;
    return mrt_new(c, cls, cplx, 2, d);
}

mrt_val *mrt_scalar(mrt_ctx *c, double x)
{
    mrt_val *v = mrt_new2(c, MRT_DOUBLE, 0, 1, 1);
    if (v) {
        mrt_re(v)[0] = x;
    }
    return v;
}

mrt_val *mrt_cscalar(mrt_ctx *c, double re, double im)
{
    mrt_val *v = mrt_new2(c, MRT_DOUBLE, 1, 1, 1);
    if (v) {
        mrt_cx(v)[0] = re;
        mrt_cx(v)[1] = im;
    }
    return v;
}

mrt_val *mrt_bool_scalar(mrt_ctx *c, int b)
{
    mrt_val *v = mrt_new2(c, MRT_LOGICAL, 0, 1, 1);
    if (v) {
        mrt_lg(v)[0] = (mrt_bool)(b != 0);
    }
    return v;
}

mrt_val *mrt_str(mrt_ctx *c, const char *s)
{
    size_t n = strlen(s), k;
    mrt_val *v = n ? mrt_new2(c, MRT_CHAR, 0, 1, (mrt_int)n) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
    if (v) {
        for (k = 0; k < n; k++) {
            mrt_ch(v)[k] = (mrt_char)(unsigned char)s[k];
        }
    }
    return v;
}

static char *dup_str(const char *s)
{
    size_t n = strlen(s);
    char *d = (char *)malloc(n + 1);
    if (d) {
        memcpy(d, s, n + 1);
    }
    return d;
}

mrt_val *mrt_new_struct(mrt_ctx *c, int nd, const mrt_int *dim, int nf, const char *const *names)
{
    int j;
    mrt_val *v = mrt_new(c, MRT_STRUCT, 0, nd, dim);
    if (!v) {
        return NULL;
    }
    v->nf = nf;
    v->fn = (char **)calloc((size_t)(nf > 0 ? nf : 1), sizeof(char *));
    v->data = calloc((size_t)(v->n * nf > 0 ? v->n * nf : 1), sizeof(mrt_val *));
    v->fcap = v->n == 1 && nf > 0 ? nf : (v->n == 1 ? 1 : 0);
    if (!v->fn || !v->data) {
        mrt_free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    {
        mrt_int k;
        for (k = 0; k < v->n * nf; k++) {
            ((mrt_val **)v->data)[k] = &g_empty;
        }
    }
    for (j = 0; j < nf; j++) {
        v->fn[j] = mrt__name_dup(names[j]);
        if (!v->fn[j]) {
            mrt_free(v);
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
    }
    return v;
}

mrt_val *mrt_new_func(mrt_ctx *c, const char *name)
{
    mrt_val *v = mrt_new2(c, MRT_FUNC, 0, 1, 1);
    mrt_fhandle *h;
    if (!v) {
        return NULL;
    }
    h = (mrt_fhandle *)v->data;
    h->name = dup_str(name);
    h->fn = mrt_lookup(name);
    if (!h->name) {
        mrt_free(v);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    return v;
}

mrt_val *mrt_new_object(mrt_ctx *c, const char *cls, mrt_val *p, mrt_val *meta)
{
    mrt_val *v = mrt_new2(c, MRT_OBJECT, 0, 1, 1);
    mrt_object *o;
    if (!v) {
        mrt_free(p);
        mrt_free(meta);
        return NULL;
    }
    o = (mrt_object *)v->data;
    snprintf(o->cls, sizeof o->cls, "%s", cls);
    o->p = p ? p : mrt_empty();
    o->meta = meta ? meta : mrt_empty();
    return v;
}

mrt_val *mrt_ref(mrt_val *v)
{
    if (v && v->refs > 0) {
        v->refs++;
    }
    return v;
}

void mrt_make_immortal(mrt_val *v)
{
    if (v) {
        v->refs = -1;
    }
}

static void free_contents(mrt_val *v)
{
    mrt_int k;
    if (v->cls == MRT_CELL && v->data) {
        mrt_val **p = (mrt_val **)v->data;
        for (k = 0; k < v->n; k++) {
            mrt_free(p[k]);
        }
    } else if (v->cls == MRT_STRUCT) {
        if (v->data) {
            mrt_val **p = (mrt_val **)v->data;
            for (k = 0; k < v->n * v->nf; k++) {
                mrt_free(p[k]);
            }
        }
        if (v->fn) {
            int j;
            for (j = 0; j < v->nf; j++) {
                mrt__name_free(v->fn[j]);
            }
            free(v->fn);
        }
    } else if (v->cls == MRT_OBJECT && v->data) {
        mrt_object *o = (mrt_object *)v->data;
        mrt_free(o->p);
        mrt_free(o->meta);
    } else if (v->cls == MRT_FUNC && v->data) {
        mrt_fhandle *h = (mrt_fhandle *)v->data;
        int j;
        free(h->name);
        for (j = 0; j < h->ncap; j++) {
            mrt_free(h->cap[j]);
        }
        free(h->cap);
    }
    if (v->data != (void *)((char *)v + HDR)) {
        free(v->data);       /* not stored with the header */
    }
}

void mrt_free(mrt_val *v)
{
    if (!v || v->refs < 0) {
        return;
    }
    if (--v->refs > 0) {
        return;
    }
    free_contents(v);
    if (v->pool) {
        pool_put(v);
    } else {
        free(v);
    }
}

mrt_val *mrt_copy(mrt_ctx *c, const mrt_val *v)
{
    mrt_val *w;
    mrt_int k;
    if (v->cls == MRT_STRUCT) {
        w = mrt_new_struct(c, v->nd, v->dim, v->nf, (const char *const *)v->fn);
        if (!w) {
            return NULL;
        }
        for (k = 0; k < v->n * v->nf; k++) {
            ((mrt_val **)w->data)[k] = mrt_ref(((mrt_val **)v->data)[k]);
        }
        return w;
    }
    if (v->cls == MRT_OBJECT) {
        const mrt_object *o = (const mrt_object *)v->data;
        return mrt_new_object(c, o->cls, mrt_ref(o->p), mrt_ref(o->meta));
    }
    if (v->cls == MRT_FUNC) {
        const mrt_fhandle *h = (const mrt_fhandle *)v->data;
        mrt_fhandle *g;
        int j;
        w = mrt_new_func(c, h->name);
        if (!w) {
            return NULL;
        }
        g = (mrt_fhandle *)w->data;
        g->fn = h->fn;
        g->anon = h->anon;
        if (h->ncap) {
            g->cap = (mrt_val **)calloc((size_t)h->ncap, sizeof(mrt_val *));
            if (!g->cap) {
                mrt_free(w);
                mrt_error(c, "MATLAB:nomem", "Out of memory.");
                return NULL;
            }
            g->ncap = h->ncap;
            for (j = 0; j < h->ncap; j++) {
                g->cap[j] = mrt_ref(h->cap[j]);
            }
        }
        return w;
    }
    w = mrt_new(c, v->cls, v->cplx, v->nd, v->dim);
    if (!w) {
        return NULL;
    }
    if (v->cls == MRT_CELL) {
        for (k = 0; k < v->n; k++) {
            ((mrt_val **)w->data)[k] = mrt_ref(((mrt_val **)v->data)[k]);
        }
    } else if (v->n > 0) {
        memcpy(w->data, v->data, (size_t)v->n * elem_size(v->cls, v->cplx));
    }
    return w;
}

int mrt_unshare(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    if ((*v)->refs == 1) {
        return 0;
    }
    w = mrt_copy(c, *v);
    if (!w) {
        return MRT_ERR;
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

/* ---- access ---------------------------------------------------------------- */
double *mrt_re(const mrt_val *v) { return (double *)v->data; }
double *mrt_cx(const mrt_val *v) { return (double *)v->data; }
mrt_bool *mrt_lg(const mrt_val *v) { return (mrt_bool *)v->data; }
mrt_char *mrt_ch(const mrt_val *v) { return (mrt_char *)v->data; }
mrt_val **mrt_cells(const mrt_val *v) { return (mrt_val **)v->data; }

int mrt_is_empty(const mrt_val *v) { return v->n == 0; }
int mrt_is_scalar(const mrt_val *v) { return v->n == 1; }

int mrt_is_vector(const mrt_val *v)
{
    return v->nd == 2 && (v->dim[0] == 1 || v->dim[1] == 1);
}

int mrt_same_size(const mrt_val *a, const mrt_val *b)
{
    int k;
    if (a->nd != b->nd) {
        return 0;
    }
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != b->dim[k]) {
            return 0;
        }
    }
    return 1;
}

mrt_int mrt_rows(const mrt_val *v) { return v->dim[0]; }

mrt_int mrt_cols(const mrt_val *v)
{
    return v->dim[0] ? v->n / v->dim[0] : mrt__prod(v->dim + 1, v->nd - 1);
}

mrt_int mrt__prod(const mrt_int *d, int n)
{
    mrt_int p = 1;
    int k;
    for (k = 0; k < n; k++) {
        p *= d[k];
    }
    return p;
}

const char *mrt_class_name(const mrt_val *v)
{
    switch (v->cls) {
    case MRT_DOUBLE: return "double";
    case MRT_LOGICAL: return "logical";
    case MRT_CHAR: return "char";
    case MRT_CELL: return "cell";
    case MRT_STRUCT: return "struct";
    case MRT_FUNC: return "function_handle";
    case MRT_OBJECT: return ((const mrt_object *)v->data)->cls;
    default: return mrt__cls_name(v->cls);
    }
}

const char *mrt__cls_name(mrt_cls cls)
{
    static const char *const names[] = {
        "double", "logical", "char", "cell", "struct", "function_handle", "object",
        "single", "int8", "uint8", "int16", "uint16", "int32", "uint32", "int64", "uint64"
    };
    return ((int)cls >= 0 && (int)cls <= (int)MRT_UINT64) ? names[cls] : "";
}

int mrt_is_numeric(const mrt_val *v) { return MRT_IS_NUM(v->cls); }
int mrt_is_real(const mrt_val *v) { return !v->cplx; }

int mrt_clean_complex(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    mrt_int k;
    const double *z;
    if ((*v)->cls != MRT_DOUBLE || !(*v)->cplx) {
        return 0;
    }
    z = mrt_cx(*v);
    for (k = 0; k < (*v)->n; k++) {
        if (z[2 * k + 1] != 0.0) {
            return 0;
        }
    }
    w = mrt_new(c, MRT_DOUBLE, 0, (*v)->nd, (*v)->dim);
    if (!w) {
        return MRT_ERR;
    }
    for (k = 0; k < w->n; k++) {
        mrt_re(w)[k] = z[2 * k];
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

int mrt_to_complex(mrt_ctx *c, mrt_val **v)
{
    mrt_val *w;
    mrt_int k;
    if ((*v)->cplx) {
        return 0;
    }
    w = mrt_new(c, MRT_DOUBLE, 1, (*v)->nd, (*v)->dim);
    if (!w) {
        return MRT_ERR;
    }
    for (k = 0; k < w->n; k++) {
        mrt_cx(w)[2 * k] = mrt__getd(*v, k);
    }
    mrt_free(*v);
    *v = w;
    return 0;
}

/* element k of a double/logical/char value as a double (real part) */
double mrt__getd_g(const mrt_val *v, mrt_int k)
{
    switch (v->cls) {
    case MRT_DOUBLE:
        return v->cplx ? mrt_cx(v)[2 * k] : mrt_re(v)[k];
    case MRT_LOGICAL:
        return (double)mrt_lg(v)[k];
    case MRT_CHAR:
        return (double)mrt_ch(v)[k];
    case MRT_SINGLE:
        return (double)((const float *)v->data)[v->cplx ? 2 * k : k];
    case MRT_INT8: return (double)((const int8_t *)v->data)[k];
    case MRT_UINT8: return (double)((const uint8_t *)v->data)[k];
    case MRT_INT16: return (double)((const int16_t *)v->data)[k];
    case MRT_UINT16: return (double)((const uint16_t *)v->data)[k];
    case MRT_INT32: return (double)((const int32_t *)v->data)[k];
    case MRT_UINT32: return (double)((const uint32_t *)v->data)[k];
    case MRT_INT64: return (double)((const int64_t *)v->data)[k];
    case MRT_UINT64: return (double)((const uint64_t *)v->data)[k];
    default:
        return 0.0;
    }
}

/* element k <- x (and imaginary part xi when v is complex), with MATLAB's
   conversion: integers round half away from zero and saturate, NaN -> 0;
   single rounds to nearest; logical: x != 0; char: saturates to 0..65535 */
void mrt__setd_g(mrt_val *v, mrt_int k, double x, double xi)
{
    switch (v->cls) {
    case MRT_DOUBLE:
        if (v->cplx) {
            mrt_cx(v)[2 * k] = x;
            mrt_cx(v)[2 * k + 1] = xi;
        } else {
            mrt_re(v)[k] = x;
        }
        return;
    case MRT_SINGLE:
        if (v->cplx) {
            ((float *)v->data)[2 * k] = (float)x;
            ((float *)v->data)[2 * k + 1] = (float)xi;
        } else {
            ((float *)v->data)[k] = (float)x;
        }
        return;
    case MRT_LOGICAL:
        mrt_lg(v)[k] = (mrt_bool)(x != 0.0);
        return;
    case MRT_CHAR:
        mrt_ch(v)[k] = (mrt_char)(isnan(x) || x < 0 ? 0 : x > 65535 ? 65535 : x);
        return;
    default:
        break;
    }
    if (MRT_IS_INT(v->cls)) {
        mrt__set_i(v, k, x);
    }
}

/* round half away from zero (x - floor(x) is exact for doubles) */
double mrt__round_away(double x)
{
    double a = fabs(x), r = floor(a);
    if (a - r >= 0.5) {
        r += 1.0;
    }
    return x < 0 ? -r : r;
}

/* limits of an integer class as doubles */
void mrt__int_range(mrt_cls cls, double *lo, double *hi)
{
    switch (cls) {
    case MRT_INT8: *lo = -128.0; *hi = 127.0; break;
    case MRT_UINT8: *lo = 0.0; *hi = 255.0; break;
    case MRT_INT16: *lo = -32768.0; *hi = 32767.0; break;
    case MRT_UINT16: *lo = 0.0; *hi = 65535.0; break;
    case MRT_INT32: *lo = -2147483648.0; *hi = 2147483647.0; break;
    case MRT_UINT32: *lo = 0.0; *hi = 4294967295.0; break;
    case MRT_INT64: *lo = -9223372036854775808.0; *hi = 9223372036854775807.0; break;
    default: *lo = 0.0; *hi = 18446744073709551615.0; break;
    }
}

/* integer element k <- double x (round half away, saturate, NaN -> 0) */
void mrt__set_i(mrt_val *v, mrt_int k, double x)
{
    double lo, hi, r;
    if (isnan(x)) {
        x = 0.0;
    }
    r = mrt__round_away(x);
    mrt__int_range(v->cls, &lo, &hi);
    switch (v->cls) {
    case MRT_INT8: ((int8_t *)v->data)[k] = (int8_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_UINT8: ((uint8_t *)v->data)[k] = (uint8_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_INT16: ((int16_t *)v->data)[k] = (int16_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_UINT16: ((uint16_t *)v->data)[k] = (uint16_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_INT32: ((int32_t *)v->data)[k] = (int32_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_UINT32: ((uint32_t *)v->data)[k] = (uint32_t)(r < lo ? lo : r > hi ? hi : r); break;
    case MRT_INT64:
        /* hi rounds up to 2^63 in double: anything >= it saturates */
        ((int64_t *)v->data)[k] = r >= hi ? INT64_MAX : r <= lo ? INT64_MIN : (int64_t)r;
        break;
    case MRT_UINT64:
        ((uint64_t *)v->data)[k] = r >= hi ? UINT64_MAX : r <= 0 ? 0 : (uint64_t)r;
        break;
    default:
        break;
    }
}

/* integer element k as int64 / uint64 (exact; other classes through double) */
int64_t mrt__get_i64(const mrt_val *v, mrt_int k)
{
    switch (v->cls) {
    case MRT_INT64: return ((const int64_t *)v->data)[k];
    case MRT_UINT64: {
        uint64_t u = ((const uint64_t *)v->data)[k];
        return u > (uint64_t)INT64_MAX ? INT64_MAX : (int64_t)u;
    }
    default: break;
    }
    {
        double x = mrt__getd(v, k);
        return x >= 9223372036854775807.0 ? INT64_MAX : x <= -9223372036854775808.0 ? INT64_MIN :
               isnan(x) ? 0 : (int64_t)mrt__round_away(x);
    }
}

uint64_t mrt__get_u64(const mrt_val *v, mrt_int k)
{
    switch (v->cls) {
    case MRT_UINT64: return ((const uint64_t *)v->data)[k];
    case MRT_INT64: {
        int64_t i = ((const int64_t *)v->data)[k];
        return i < 0 ? 0 : (uint64_t)i;
    }
    default: break;
    }
    {
        double x = mrt__getd(v, k);
        return x >= 18446744073709551615.0 ? UINT64_MAX : (x <= 0 || isnan(x)) ? 0 : (uint64_t)mrt__round_away(x);
    }
}

int mrt_get_double(mrt_ctx *c, const mrt_val *v, double *x)
{
    if ((v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) || v->n < 1) {
        return mrt_error(c, "mrt:notScalar", "Expected a numeric scalar.");
    }
    *x = mrt__getd(v, 0);
    return 0;
}

int mrt_get_string(mrt_ctx *c, const mrt_val *v, char *buf, size_t size)
{
    mrt_int k;
    if (v->cls != MRT_CHAR || (v->n > 0 && v->dim[0] != 1) || (size_t)v->n >= size) {
        return mrt_error(c, "mrt:notString", "Expected a character vector.");
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        buf[k] = (char)(ch < 128 ? ch : '?');
    }
    buf[v->n] = '\0';
    return 0;
}

int mrt_is_string(const mrt_val *v, const char *s)
{
    mrt_int k, n = (mrt_int)strlen(s);
    if (v->cls != MRT_CHAR || v->n != n || (n > 0 && v->dim[0] != 1)) {
        return 0;
    }
    for (k = 0; k < n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch >= 128 || tolower((int)ch) != tolower((unsigned char)s[k])) {
            return 0;
        }
    }
    return 1;
}

/* ---- element copies and conversions ---------------------------------------- */
size_t mrt__esize(const mrt_val *v)
{
    if (v->cls == MRT_STRUCT) {
        return (size_t)v->nf * sizeof(mrt_val *);
    }
    return elem_size(v->cls, v->cplx);
}

/* dst elements j.. <- src elements k.. (cnt of them); same class, complex
   flag and (struct) field order. Cell/struct: the old values of dst are
   released and the copied ones referenced. */
void mrt__elcpy_g(mrt_val *dst, mrt_int j, const mrt_val *src, mrt_int k, mrt_int cnt)
{
    if (cnt <= 0) {
        return;
    }
    if (dst->cls == MRT_CELL || dst->cls == MRT_STRUCT) {
        mrt_int w = dst->cls == MRT_CELL ? 1 : dst->nf, i;
        mrt_val **d = (mrt_val **)dst->data + j * w;
        mrt_val **s = (mrt_val **)src->data + k * w;
        for (i = 0; i < cnt * w; i++) {
            mrt_val *t = mrt_ref(s[i]);
            mrt_free(d[i]);
            d[i] = t;
        }
        return;
    }
    {
        size_t es = elem_size(dst->cls, dst->cplx);
        memmove((char *)dst->data + (size_t)j * es, (const char *)src->data + (size_t)k * es, (size_t)cnt * es);
    }
}

/* new value of the class (and fields) of proto with the given size; every
   element holds the default (0, false, char 0, [] contents) */
mrt_val *mrt__new_as(mrt_ctx *c, const mrt_val *proto, int cplx, int nd, const mrt_int *dim)
{
    if (proto->cls == MRT_STRUCT) {
        return mrt_new_struct(c, nd, dim, proto->nf, (const char *const *)proto->fn);
    }
    return mrt_new(c, proto->cls, (proto->cls == MRT_DOUBLE || proto->cls == MRT_SINGLE) ? cplx : 0, nd, dim);
}

/* "2-by-3-by-4" */
void mrt__size_str(char *buf, size_t size, int nd, const mrt_int *d)
{
    int k;
    size_t at = 0;
    buf[0] = '\0';
    for (k = 0; k < nd && at + 32 < size; k++) {
        at += (size_t)sprintf(buf + at, k ? "-by-%ld" : "%ld", (long)d[k]);
    }
}

/* x converted to class cls (double / logical / char) and, for double, to
   complex storage when cplx; MATLAB's conversion rules and errors. *out
   is a new reference (x itself when nothing changes). */
int mrt__convert(mrt_ctx *c, const mrt_val *x, mrt_cls cls, int cplx, mrt_val **out)
{
    mrt_val *y;
    mrt_int k;
    int xok, cok;
    *out = NULL;
    if (x->cls == cls && ((cls != MRT_DOUBLE && cls != MRT_SINGLE) || x->cplx == (cplx != 0))) {
        *out = mrt_ref((mrt_val *)x);
        return 0;
    }
    xok = MRT_IS_NUM(x->cls) || x->cls == MRT_LOGICAL || x->cls == MRT_CHAR;
    cok = MRT_IS_NUM(cls) || cls == MRT_LOGICAL || cls == MRT_CHAR;
    if (!xok || !cok) {
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to %s from %s is not possible.",
                         cls == MRT_FUNC ? "function_handle" : mrt__cls_name(cls), mrt_class_name(x));
    }
    if (cls == MRT_LOGICAL && x->cplx) {
        for (k = 0; k < x->n; k++) {
            if (mrt__geti(x, k) != 0.0) {
                return mrt_error(c, "MATLAB:nologicalcomplex", "Complex values cannot be converted to logicals.");
            }
        }
    }
    if (cls == MRT_CHAR && x->cplx) {
        return mrt_error(c, "MATLAB:noConversionComplexToChar", "Complex values cannot be converted to chars");
    }
    if (cls == MRT_CHAR && x->cls == MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to char from logical is not possible.");
    }
    if (cls == MRT_LOGICAL && x->cls == MRT_CHAR) {
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to logical from char is not possible.");
    }
    if (MRT_IS_INT(cls) && x->cplx) {
        return mrt_error(c, "mrt:complexInteger", "Complex integer values are not supported.");
    }
    y = mrt_new(c, cls, cplx || (x->cplx && cls == MRT_SINGLE), x->nd, x->dim);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k);
        if (cls == MRT_LOGICAL && isnan(v)) {
            mrt_free(y);
            return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
        }
        if (cls == MRT_INT64 && MRT_IS_INT(x->cls)) {
            ((int64_t *)y->data)[k] = mrt__get_i64(x, k);
        } else if (cls == MRT_UINT64 && MRT_IS_INT(x->cls)) {
            ((uint64_t *)y->data)[k] = mrt__get_u64(x, k);
        } else {
            mrt__setd(y, k, v, mrt__geti(x, k));
        }
    }
    *out = y;
    return 0;
}
