/*
 * mrt_internal.h - helpers shared by the mrt sources.
 */
#ifndef MRT_INTERNAL_H
#define MRT_INTERNAL_H

#include "mrt/mrt.h"

#include <stdint.h>

#include <float.h>
#include <math.h>

#include "mrt_fdlibm.h"

/* inline functions in C: MSVC's C compiler knows only __inline */
#if defined(_MSC_VER) && !defined(__cplusplus)
#define MRT_INLINE __inline
#else
#define MRT_INLINE inline
#endif

#include <stdlib.h>
#include <string.h>

/* calloc by malloc and memset: glibc's calloc bypasses the per-thread
   cache that malloc uses for small blocks (the many short-lived work
   arrays of the linear algebra) */
static MRT_INLINE void *mrt__zmalloc(size_t n, size_t sz)
{
    size_t b;
    void *p;
    if (n == 0) {
        n = 1;
    }
    if (sz == 0 || n > (size_t)-1 / sz) {
        return NULL;
    }
    b = n * sz;
    p = malloc(b);
    if (p) {
        memset(p, 0, b);
    }
    return p;
}

/* MATLAB's NaN has the sign bit set (0xFFF8000000000000, the x86 default
   NaN; MSVC's NAN macro gives the same). glibc's NAN has it clear, so
   num2hex/typecast of a NaN constant differed on Linux. Use MATLAB's. */
static MRT_INLINE double mrt_nan_matlab(void)
{
    union {
        uint64_t u;
        double d;
    } v;
    v.u = 0xFFF8000000000000ULL;
    return v.d;
}
#undef NAN
#define NAN (mrt_nan_matlab())

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_LN2
#define M_LN2 0.69314718055994530942
#endif
#ifndef M_LN10
#define M_LN10 2.30258509299404568402
#endif

typedef struct {
    double re;
    double im;
} mrt_z;

/* core */
int     mrt__norm_dims(mrt_ctx *c, int nd, const mrt_int *dim, int *ndo, mrt_int *dimo, mrt_int *n);
mrt_int mrt__prod(const mrt_int *d, int n);
/* element k as a double (complex: the real part) and the imaginary part of
   element k; double values inline, other classes in mrt__getd_g */
double  mrt__getd_g(const mrt_val *v, mrt_int k);
static MRT_INLINE double mrt__getd(const mrt_val *v, mrt_int k)
{
    if (v->cls == MRT_DOUBLE) {
        return v->cplx ? ((const double *)v->data)[2 * k] : ((const double *)v->data)[k];
    }
    return mrt__getd_g(v, k);
}
static MRT_INLINE double mrt__geti(const mrt_val *v, mrt_int k)
{
    if (!v->cplx) {
        return 0.0;
    }
    return v->cls == MRT_SINGLE ? (double)((const float *)v->data)[2 * k + 1] : ((const double *)v->data)[2 * k + 1];
}
/* single and integer classes (mrt_core.c): element k <- x (+ i*xi) with
   MATLAB's conversion (integers: round half away, saturate, NaN -> 0),
   exact 64-bit integer reads, class limits, class names */
void    mrt__setd_g(mrt_val *v, mrt_int k, double x, double xi);
static MRT_INLINE void mrt__setd(mrt_val *v, mrt_int k, double x, double xi)
{
    if (v->cls == MRT_DOUBLE) {
        if (v->cplx) {
            ((double *)v->data)[2 * k] = x;
            ((double *)v->data)[2 * k + 1] = xi;
        } else {
            ((double *)v->data)[k] = x;
        }
        return;
    }
    mrt__setd_g(v, k, x, xi);
}
void    mrt__set_i(mrt_val *v, mrt_int k, double x);
int64_t  mrt__get_i64(const mrt_val *v, mrt_int k);
uint64_t mrt__get_u64(const mrt_val *v, mrt_int k);
void    mrt__int_range(mrt_cls cls, double *lo, double *hi);
double  mrt__round_away(double x);
const char *mrt__cls_name(mrt_cls cls);
/* mrt_num.c: calls with a single or integer input (NULL fn: by name) */
int     mrt__num_call(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin,
                      mrt_val *const *in);
void    mrt_rng_init(mrt_rng *r);
/* warning state: is a warning with this id displayed (mrt_core.c) */
int     mrt__warning_enabled(const mrt_ctx *c, const char *id);

/* element copies (cell/struct: references), values shaped like a
   prototype, conversions between double/logical/char (mrt_core.c) */
size_t   mrt__esize(const mrt_val *v);
void     mrt__elcpy_g(mrt_val *dst, mrt_int j, const mrt_val *src, mrt_int k, mrt_int cnt);
/* (src has dst's class and complexity) */
static MRT_INLINE void mrt__elcpy(mrt_val *dst, mrt_int j, const mrt_val *src, mrt_int k, mrt_int cnt)
{
    if (cnt == 1 && dst->cls == MRT_DOUBLE && !dst->cplx) {
        ((double *)dst->data)[j] = ((const double *)src->data)[k];
        return;
    }
    mrt__elcpy_g(dst, j, src, k, cnt);
}
mrt_val *mrt__new_as(mrt_ctx *c, const mrt_val *proto, int cplx, int nd, const mrt_int *dim);
/* mrt_new whose data the caller writes in full (a large value is not
   zero-filled; cells, structs, objects and handles as mrt_new) */
mrt_val *mrt__new_nz(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim);
/* in-place growth of an unshared array whose elements keep their linear
   positions (0 done, 1 not possible; mrt_core.c) */
int mrt__grow_lin(mrt_val **a, int nd, const mrt_int *dim);
void     mrt__size_str(char *buf, size_t size, int nd, const mrt_int *d);
int      mrt__convert(mrt_ctx *c, const mrt_val *x, mrt_cls cls, int cplx, mrt_val **out);

/* shape of find(x) with k hits; field position in a struct (-1) (mrt_index.c) */
void mrt__find_shape(const mrt_val *x, mrt_int k, mrt_int *d);
int  mrt__field_index(const mrt_val *s, const char *name);
/* MATLAB's order of two numbers (mrt_sort.c): > 0 when a is larger; complex values by abs,
   then angle (raw: descending sort's angle convention) */
int  mrt__zcmp(mrt_z a, mrt_z b, int cplx, int raw);
/* isequal / isequaln of two values (mrt_shape.c) */
int  mrt__isequal(const mrt_val *a, const mrt_val *b, int nan_equal);

/* argument checks with MATLAB's identifiers */
int mrt__nargchk(mrt_ctx *c, int nin, int lo, int hi, int nout, int nouthi);
#define MRT_ARGS(lo, hi, nouthi) \
    do { if (mrt__nargchk(c, nin, (lo), (hi), nout, (nouthi))) return MRT_ERR; } while (0)

/* new value with the size of v */
mrt_val *mrt__like(mrt_ctx *c, const mrt_val *v, mrt_cls cls, int cplx);
/* output slot helper: stores v in out[0] (v may be NULL after an error) */
int mrt__ret(mrt_val **out, mrt_val *v);
/* dims of v padded to nd entries */
void mrt__dims(const mrt_val *v, int nd, mrt_int *d);
/* is v a real double/logical/char scalar with an integer value */
int mrt__is_intscalar(const mrt_val *v);
/* is v the char row s (case-sensitive) */
int mrt__streq(const mrt_val *v, const char *s);

/* implicit expansion (mrt_elem.c): output size of a two-input
   element-wise operation (MATLAB:dimagree on mismatch), and an iterator
   giving the source indices ia/ib of each output element */
int mrt__expand_dims(mrt_ctx *c, const mrt_val *a, const mrt_val *b, int *nd, mrt_int *d);
typedef struct {
    int nd;
    mrt_int d[MRT_MAXND];
    mrt_int sa[MRT_MAXND], sb[MRT_MAXND];   /* strides (0 for expanded dims) */
    mrt_int cnt[MRT_MAXND];
    mrt_int ia, ib;
} mrt__iter;
void mrt__iter_init(mrt__iter *it, int nd, const mrt_int *d, const mrt_val *a, const mrt_val *b);
void mrt__iter_next(mrt__iter *it);

/* size arguments of zeros/ones/...: (), (n), (m,n,...), ([m n ...]),
   followed by an optional class name or 'like', p (mrt_create.c).
   cls and cplx receive the class/complexity asked for ('like'), defaulting to
   defcls/real. like_ok: classes 'like' accepts (bit per mrt_cls);
   badlike_id/msg: error for others. */
/* a' * b without a's transposed copy (real double vectors a); 1: not done */
int mrt__tmtimes_fast(mrt_ctx *c, const mrt_val *a, const mrt_val *b, mrt_val **out);
/* one size input (zeros, ones, ...): an integer, negative taken as 0 */
int mrt__size_value(mrt_ctx *c, double x, mrt_int *d);
int mrt__size_args(mrt_ctx *c, int nin, mrt_val *const *in, mrt_cls defcls, unsigned like_ok,
                   const char *badlike_id, const char *badlike_msg, int *nd, mrt_int *dim,
                   mrt_cls *cls, int *cplx);

/* a:d:b on doubles (mrt_create.c) */
/* a:d:b as doubles without the array: see mrt__colon_q */
typedef struct {
    double a, d, ce, mid;
    mrt_int m;
} mrt_crange;
int mrt__colon_q(mrt_ctx *c, double a, double d, double b, mrt_crange *q);
int mrt__colon_val(mrt_ctx *c, const mrt_crange *q, mrt_val **out);
int mrt__colon(mrt_ctx *c, double a, double d, double b, mrt_val **out);
/* element k (0 <= k <= q->m) of the range q, as mrt__colon stores it */
static MRT_INLINE double mrt__colon_el(const mrt_crange *q, mrt_int k)
{
    mrt_int t = 2 * k - q->m;
    return t < 0 ? q->a + (double)k * q->d : t > 0 ? q->ce - (double)(q->m - k) * q->d : q->mid;
}
/* values an lhs chain takes in a multiple assignment (mrt_index.c) */
int mrt__lhs_count(mrt_ctx *c, const mrt_val *a, int nlev, const mrt_level *lev, mrt_int *n);

/* MT19937 (mrt_rand.c) */
void mrt__mt_seed(mrt_rng *r, unsigned int s);
unsigned int mrt__mt_next(mrt_rng *r);
double mrt__mt_double(mrt_rng *r);

/* complex arithmetic (mrt_cmath.c) */
mrt_z mrt_z_make(double re, double im);
mrt_z mrt_z_mul(mrt_z a, mrt_z b);
mrt_z mrt__zmul(mrt_z x, mrt_z y);   /* MATLAB's element-wise product (times, prod) */
/* mrt__zmul before its NaN rules: an operand with a zero imaginary part is
   real, one with a zero real part and a nonzero imaginary part imaginary;
   the zero part of such an operand only gives signed zeros (a zero with
   the signs multiplied, whatever the other factor) */
static MRT_INLINE double mrt__szero(double p, double q)
{
    return (signbit(p) != 0) != (signbit(q) != 0) ? -0.0 : 0.0;
}
static MRT_INLINE mrt_z mrt__zmul_raw(mrt_z x, mrt_z y)
{
    double a = x.re, b = x.im, c = y.re, d = y.im, ac, bd, ad, bc;
    int kx = b == 0.0 ? 0 : (a == 0.0 ? 1 : 2);
    int ky = d == 0.0 ? 0 : (c == 0.0 ? 1 : 2);
    mrt_z z;
    if (kx == 0 && ky == 0) {
        z.re = a * c;
        z.im = 0.0;
        return z;
    }
    ac = (kx == 1 || ky == 1) ? mrt__szero(a, c) : a * c;
    bd = (kx == 0 || ky == 0) ? mrt__szero(b, d) : b * d;
    ad = (kx == 1 || ky == 0) ? mrt__szero(a, d) : a * d;
    bc = (kx == 0 || ky == 1) ? mrt__szero(b, c) : b * c;
    z.re = ac - bd;
    z.im = ad + bc;
    return z;
}
mrt_z mrt_z_div(mrt_z a, mrt_z b);
/* mrt_z_div, inline: a / b as MATLAB's rdivide forms it (R2019b, temel2
   karmasik/rdivide_* and the temel3 grids of Inf, NaN and signed zeros;
   the same steps as the C of MATLAB Coder): a real divisor divides the
   parts (a real or imaginary dividend keeps its zero part +0); an
   imaginary divisor i*d gives (im/d, -(re/d)), an imaginary or zero
   dividend imaginary part +0, a real dividend real part +0; otherwise
   Smith's algorithm on the larger part of b, and for parts of equal size
   the conjugate product with the signs of b halved, over |re b| (Inf
   parts give signed zeros) */
static MRT_INLINE mrt_z mrt__zdiv(mrt_z a, mrt_z b)
{
    double r, d, br = fabs(b.re), bi = fabs(b.im);
    mrt_z z;
    if (b.im == 0.0) {
        if (a.im == 0.0) {
            z.re = a.re / b.re;
            z.im = 0.0;
        } else if (a.re == 0.0) {
            z.re = 0.0;
            z.im = a.im / b.re;
        } else {
            z.re = a.re / b.re;
            z.im = a.im / b.re;
        }
        return z;
    }
    if (b.re == 0.0) {
        if (a.re == 0.0) {
            z.re = a.im / b.im;
            z.im = 0.0;
        } else if (a.im == 0.0) {
            z.re = 0.0;
            z.im = -(a.re / b.im);
        } else {
            z.re = a.im / b.im;
            z.im = -(a.re / b.im);
        }
        return z;
    }
    if (br > bi) {
        r = b.im / b.re;
        d = b.re + r * b.im;
        z.re = (a.re + r * a.im) / d;
        z.im = (a.im - r * a.re) / d;
        return z;
    }
    if (br == bi) {
        double sr = b.re > 0.0 ? 0.5 : -0.5, si = b.im > 0.0 ? 0.5 : -0.5;
        z.re = (a.re * sr + a.im * si) / br;
        z.im = (a.im * sr - a.re * si) / br;
        return z;
    }
    r = b.re / b.im;
    d = b.im + r * b.re;
    z.re = (r * a.re + a.im) / d;
    z.im = (r * a.im - a.re) / d;
    return z;
}
double mrt_z_abs(mrt_z a);
double mrt__hypot(double x, double y);
double mrt__atan2(double y, double x);
/* log2 of a positive double as MATLAB rounds it */
double mrt__log2(double x);
/* the thresholds of Kahan's complex functions ("Branch cuts for complex
   elementary functions"): theta = sqrt(DBL_MAX)/4, rho = 1/theta */
#define KAHAN_THETA (sqrt(DBL_MAX) / 4.0)
#define KAHAN_RHO (1.0 / KAHAN_THETA)
int mrt__pow_real(double x, double y, double *r);
mrt_z mrt_z_exp(mrt_z a);
mrt_z mrt_z_log(mrt_z a);
mrt_z mrt_z_sqrt(mrt_z a);
mrt_z mrt_z_pow(mrt_z a, mrt_z b);
mrt_z mrt_z_sin(mrt_z a);
mrt_z mrt_z_cos(mrt_z a);
mrt_z mrt_z_tan(mrt_z a);
mrt_z mrt_z_sinh(mrt_z a);
mrt_z mrt_z_cosh(mrt_z a);
mrt_z mrt_z_tanh(mrt_z a);
mrt_z mrt_z_asin(mrt_z a);
mrt_z mrt_z_acos(mrt_z a);
mrt_z mrt_z_atan(mrt_z a);
mrt_z mrt_z_asinh(mrt_z a);
mrt_z mrt_z_acosh(mrt_z a);
mrt_z mrt_z_atanh(mrt_z a);

/* growable UTF-16 text (mrt_fmt.c) */
typedef struct {
    mrt_char *s;
    size_t n, cap;
    int oom;
} mrt__sbuf;
void     mrt__sb_putc(mrt__sbuf *b, mrt_char ch);
void     mrt__sb_puts(mrt__sbuf *b, const char *s);
void     mrt__sb_free(mrt__sbuf *b);
mrt_val *mrt__sb_val(mrt_ctx *c, mrt__sbuf *b);       /* 1-by-n char; frees b */
/* one number in C printf syntax ("%8.3f"), MATLAB's Inf/NaN words, exact digits */
void     mrt__fmt_double(mrt__sbuf *b, const char *spec, double v);
/* sprintf(fmt, args...) appended to b */
int      mrt__sprintf(mrt_ctx *c, const mrt_val *fmt, int na, mrt_val *const *args, mrt__sbuf *b);

/* simple Unicode case mapping of one UTF-16 code unit (mrt_str.c) */
mrt_char mrt__lower(mrt_char ch);
mrt_char mrt__upper(mrt_char ch);

/* builtins: declarations of every mrt_bi_<name> and mrt_bi_c_<name> */
#define MRT_BUILTIN(name, cfn) int cfn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);
#include "mrt_builtins.h"
#undef MRT_BUILTIN
#define MRT_CTRLFN(name) int mrt_bi_c_##name(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);
#include "mrt_ctrlfns.h"
#undef MRT_CTRLFN

/* model objects (mrt_obj.c) */
int mrt__obj_isa(const mrt_val *x, const char *name);
int mrt__has_object(int nin, mrt_val *const *in);
int mrt__has_xnum(int nin, mrt_val *const *in);      /* a single or integer input (mrt_num.c) */
int mrt__obj_method(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin,
                    mrt_val *const *in);
int mrt__ctrl_fn(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in);
int mrt__obj_get(mrt_ctx *c, const mrt_val *a, const char *prop, mrt_val **out);
int mrt__obj_set(mrt_ctx *c, mrt_val **a, const char *prop, const mrt_val *b);
int mrt__obj_index(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out);
int mrt__obj_end(mrt_ctx *c, const mrt_val *a, int k, int n, mrt_val **out);
void mrt__ctrl_settings(mrt_ctx *c);   /* the host's release / ctrl_uyum, once */
/* Control functions in C without the Control glue (mrt_ctrlfast.c):
   MRT_CF_NO = not a form it takes (nothing done, the glue runs) */
#define MRT_CF_NO (-2)
extern int mrt__ctrlfast_on;
int mrt__ctrl_fast(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in);
int mrt__ctrl_fast_get(mrt_ctx *c, const mrt_val *a, const char *prop, mrt_val **out);
/* name of a builtin by its function (NULL: not a builtin) */
const char *mrt__builtin_of(mrt_fn fn);
/* 1: MATLAB builds the function in (exist 5; mrt_mlbuiltin.h) */
int mrt__is_mlbuiltin(mrt_fn fn);
/* struct field names: allocated and freed only through these (pooled) */
char *mrt__name_dup(const char *s);
void mrt__name_free(char *s);
/* per-function timing (mrt_prof.c): on, depth of timed builtins, time of
   converted code called back from inside the timed builtin */
extern int mrt__fprof_on;
extern int mrt__fprof_depth;
extern double mrt__fprof_cb;
double mrt__fprof_now(void);
void mrt__fprof_add(mrt_fn fn, double us);
int mrt__table_check(void);   /* 0: builtin tables sorted (self test) */

/* builtins written in C after a library file (mrt_ode.c, mrt_optim.c):
   the file runs the inputs the C code does not take */
#define MRT_LIB 1   /* return code: run the library file */
/* odeget/optimget(o, name): the value, NULL for the default */
const mrt_val *mrt__opt_get(const mrt_val *o, const char *name);
/* call the library function lib (converted code) for builtin name */
int mrt__lib_call(mrt_ctx *c, const char *name, const char *lib, int nout, mrt_val **out, int nin,
                  mrt_val *const *in);
/* the random stream before a call that may be run again from the start.
   A mark is pending from mrt__rng_mark to mrt__rng_back (marks nest); the
   state is copied into it only when the stream changes in between
   (mrt__rng_save, called by the generator before every change) */
typedef struct mrt_rng_mark {
    mrt_rng *rng;                 /* the stream at the mark; NULL: unchanged since */
    int used;
    struct mrt_rng_mark *prev;    /* the enclosing pending mark */
} mrt_rng_mark;
int mrt__rng_mark(mrt_ctx *c, mrt_rng_mark *m);
void mrt__rng_back(mrt_ctx *c, mrt_rng_mark *m, int restore);   /* ends the mark */
int mrt__rng_save(mrt_ctx *c);

#endif
