/*
 * mrt.h - MATLAB value runtime (Faz1).
 *
 * The C side of the MATLAB -> C converter: MATLAB values (class, size,
 * complex flag, data) and MATLAB's core functions on them, with MATLAB's
 * semantics (docs/faz1_temel_liste.md).
 *
 * Design rules:
 *   - Same C subset as the ctrl library (compiles with MSVC 2017 and gcc):
 *     no VLAs, no C99 _Complex, no designated initializers.
 *   - No global mutable state. Everything a computation needs (error and
 *     warning state, random generator) lives in an mrt_ctx; one context
 *     per thread.
 *   - Values are reference counted and copy-on-write. A value with
 *     refs < 0 is immortal (shared constants: safe to read from several
 *     threads, never freed by mrt_free).
 *   - Numeric data is column-major. Complex doubles are interleaved
 *     (re, im), the layout of MATLAB's mxComplexDouble (-R2018a API).
 *   - Functions return 0 on success or MRT_ERR after setting the error
 *     identifier and message in the context (the identifiers are
 *     MATLAB's, e.g. "MATLAB:dimagree").
 */
#ifndef MRT_H
#define MRT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef ptrdiff_t mrt_int;
typedef unsigned short mrt_char;   /* UTF-16 code unit, like mxChar */
typedef unsigned char mrt_bool;

#define MRT_ERR (-1)
#define MRT_MAXND 8

typedef enum {
    MRT_DOUBLE = 0,
    MRT_LOGICAL = 1,
    MRT_CHAR = 2,
    MRT_CELL = 3,
    MRT_STRUCT = 4,
    MRT_FUNC = 5,
    MRT_OBJECT = 6,    /* a model of the Control layer (ss, tf, zpk, genss, ...) */
    MRT_SINGLE = 7,    /* float[n] or float[2n] (complex)                        */
    MRT_INT8 = 8,      /* integer classes: native C types, no complex storage    */
    MRT_UINT8 = 9,
    MRT_INT16 = 10,
    MRT_UINT16 = 11,
    MRT_INT32 = 12,
    MRT_UINT32 = 13,
    MRT_INT64 = 14,
    MRT_UINT64 = 15
} mrt_cls;

#define MRT_IS_INT(cls)   ((cls) >= MRT_INT8 && (cls) <= MRT_UINT64)
/* double, single or an integer class */
#define MRT_IS_NUM(cls)   ((cls) == MRT_DOUBLE || (cls) == MRT_SINGLE || MRT_IS_INT(cls))
/* single or an integer class: values that mrt_num.c handles */
#define MRT_IS_XNUM(cls)  ((cls) == MRT_SINGLE || MRT_IS_INT(cls))

typedef struct mrt_val mrt_val;
typedef struct mrt_ctx mrt_ctx;

/* builtin calling convention (like a MEX gateway): nout output slots,
   nin inputs; outputs are new references */
typedef int (*mrt_fn)(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);

/* function handle payload */
typedef struct {
    char *name;        /* named handle: @sin -> "sin"; anonymous: its text */
    mrt_fn fn;         /* implementation (builtin or generated)           */
    int ncap;          /* captured values of an anonymous function         */
    mrt_val **cap;
    int anon;
} mrt_fhandle;

/* object payload (MRT_OBJECT, a 1-by-1 value): class name, the ctrl data
   of the model (the form ctrl_pack gives, matlab/ctrl/mrt) and a scalar
   struct with its other properties (names, ...). Operations on objects
   are those of the Control layer (mrt_obj.c). */
typedef struct {
    char cls[32];
    mrt_val *p;
    mrt_val *meta;
} mrt_object;

struct mrt_val {
    long refs;         /* reference count; < 0 immortal */
    mrt_cls cls;
    int cplx;          /* MRT_DOUBLE / MRT_SINGLE only: complex storage */
    int nd;            /* >= 2 */
    mrt_int n;         /* number of elements */
    mrt_int dim[MRT_MAXND];
    void *data;        /* double[n] / double[2n] / mrt_bool[n] / mrt_char[n] /
                          float[n] / float[2n] / int8_t..uint64_t[n] /
                          mrt_val*[n] (cell) / mrt_val*[n*nf] (struct,
                          element-major: element i field j at i*nf + j) /
                          mrt_fhandle (func) / mrt_object (object) */
    int nf;            /* struct: number of fields */
    int pool;          /* 1-4: the block comes from the value pool of that size class */
    char **fn;         /* struct: field names (owned) */
    int fcap;          /* struct: slots allocated in fn, and in data when n == 1
                          (a scalar struct grows by doubling, not field by field) */
};

/* random stream state (mrt_rand.c) */
typedef struct {
    int type;              /* generator, index into mrt_rand.c's table (0 'twister') */
    int normal;            /* 0 Ziggurat, 1 Polar, 2 Inversion */
    double seed;
    unsigned int mt[625];  /* mt19937ar: 624 words + index, MATLAB's State layout */
    unsigned int w[1024];  /* state words of the other generators */
    double dw[64];         /* double-valued state (legacy generators) */
} mrt_rng;

struct mrt_ctx {
    char errid[128];
    char errmsg[1024];
    char warnid[128];      /* lastwarn */
    char warnmsg[1024];
    int nwarn;             /* warnings issued since the context was made */
    int warn_display;      /* nonzero: report warnings through warn_cb */
    void (*warn_cb)(mrt_ctx *c, const char *id, const char *msg);
    mrt_rng rng;
    void *user;
    /* converted code (mrt_gen.c): user functions by name (feval, str2func),
       printed output (fid 1 or 2; NULL: stdout/stderr), disabled warnings */
    mrt_fn (*ufind)(const char *name);
    void (*out_cb)(mrt_ctx *c, int fid, const char *s, size_t n);
    int warn_all_off;
    int nwarn_off;
    char warn_off[32][96];
    /* MATLAB release whose definitions the Control layer follows
       (ctrl_release: year + 0 or 0.5; 0 = R2019b) and the depth of
       Control calls in progress */
    double release;
    int ctrl_depth;
    /* ctrl_uyum: 0 = the Control layer's own results (exact stepinfo),
       1 = MATLAB's procedure where the two differ (stepinfo on MATLAB's
       time grid) */
    int ctrl_mode;
    /* the host's release and ctrl_uyum (the MEX gateway): ctrl_pull is
       called once, when the Control layer first reads them */
    void (*ctrl_pull)(mrt_ctx *c);
    /* random numbers shared with a host (the MEX gateway): rng_pull is
       called once, before the first use of the generator in the context
       (rand, randn, randi, randperm, rng); rng_used tells the host whether
       the state must be written back */
    int (*rng_pull)(mrt_ctx *c);
    int rng_used;
    /* the innermost pending mark of a builtin that may run its library
       file from the start (mrt__rng_mark); the stream is copied into the
       marks when it is first changed after them */
    void *rng_mark;
    /* the builtin being called (mrt_call, mrt_feval, converted code's
       builtin calls; NULL while converted code runs): too many outputs or
       inputs of a function MATLAB builds in are MATLAB:maxlhs / maxrhs */
    mrt_fn bi_cur;
};

/* ---- small-value pool ---------------------------------------------------
   Values whose header and data fit in a small block are recycled through a
   per-thread list instead of malloc/free; mrt_pool_trim frees the list (the
   MEX gateway calls it at unload). */
void mrt_pool_trim(void);

/* ---- context ----------------------------------------------------------- */
void mrt_ctx_init(mrt_ctx *c);
int  mrt_error(mrt_ctx *c, const char *id, const char *fmt, ...);
void mrt_warning(mrt_ctx *c, const char *id, const char *fmt, ...);
void mrt_clear_error(mrt_ctx *c);

/* ---- values ------------------------------------------------------------ */
/* new value with the given class and size (data zeroed); NULL + error on
   failure. Negative sizes count as 0, trailing singleton dims (beyond 2)
   are dropped. */
mrt_val *mrt_new(mrt_ctx *c, mrt_cls cls, int cplx, int nd, const mrt_int *dim);
mrt_val *mrt_new2(mrt_ctx *c, mrt_cls cls, int cplx, mrt_int m, mrt_int n);
mrt_val *mrt_scalar(mrt_ctx *c, double x);
mrt_val *mrt_cscalar(mrt_ctx *c, double re, double im);
mrt_val *mrt_bool_scalar(mrt_ctx *c, int b);
mrt_val *mrt_str(mrt_ctx *c, const char *s);          /* 1-by-n char (or 0x0 for "") */
mrt_val *mrt_new_struct(mrt_ctx *c, int nd, const mrt_int *dim, int nf, const char *const *names);
mrt_val *mrt_new_func(mrt_ctx *c, const char *name);  /* handle to a builtin */
/* object of class cls with data p and properties meta (references taken) */
mrt_val *mrt_new_object(mrt_ctx *c, const char *cls, mrt_val *p, mrt_val *meta);
/* the shared [] (0x0 double, immortal). New cells and struct fields hold
   it, so cell and struct elements are never NULL. */
mrt_val *mrt_empty(void);
mrt_val *mrt_null(void);   /* the literal [] of x(...) = [] (deletion) */

mrt_val *mrt_ref(mrt_val *v);       /* +1 reference (immortal: no-op) */
void     mrt_free(mrt_val *v);      /* -1 reference, frees at 0 (NULL ok) */
mrt_val *mrt_copy(mrt_ctx *c, const mrt_val *v);       /* deep copy of the top level */
int      mrt_unshare(mrt_ctx *c, mrt_val **v);          /* copy if shared */
void     mrt_make_immortal(mrt_val *v);

/* data access */
double   *mrt_re(const mrt_val *v);   /* real double data (cplx == 0) */
double   *mrt_cx(const mrt_val *v);   /* interleaved complex data     */
mrt_bool *mrt_lg(const mrt_val *v);
mrt_char *mrt_ch(const mrt_val *v);
mrt_val **mrt_cells(const mrt_val *v);

/* size helpers */
int  mrt_is_empty(const mrt_val *v);
int  mrt_is_scalar(const mrt_val *v);
int  mrt_is_vector(const mrt_val *v);
int  mrt_same_size(const mrt_val *a, const mrt_val *b);
mrt_int mrt_rows(const mrt_val *v);
mrt_int mrt_cols(const mrt_val *v);           /* product of dims 2.. */
const char *mrt_class_name(const mrt_val *v);
int  mrt_is_numeric(const mrt_val *v);        /* double */
int  mrt_is_real(const mrt_val *v);           /* not complex storage */
/* drop the complex storage when every imaginary part is +-0 (the clean
   up MATLAB applies to computed results) */
int  mrt_clean_complex(mrt_ctx *c, mrt_val **v);
int  mrt_to_complex(mrt_ctx *c, mrt_val **v); /* give a double value complex storage */

/* value of a scalar / integer argument (errors with MATLAB ids) */
int mrt_get_double(mrt_ctx *c, const mrt_val *v, double *x);
int mrt_get_string(mrt_ctx *c, const mrt_val *v, char *buf, size_t size);
int mrt_is_string(const mrt_val *v, const char *s);   /* char row equal to s, case-insensitive */

/* ---- indexing (mrt_index.c) ---------------------------------------------
   Subscripts are MATLAB values: ':' (char), logical masks, positive
   integers. a, b and subscripts are borrowed; *list / *out are new
   references; assignments replace *a (copy-on-write). */
int mrt_index_paren(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out);
/* a(s...) = b; b a 0x0 double deletes */
int mrt_index_paren_asgn(mrt_ctx *c, mrt_val **a, int ns, mrt_val *const *s, const mrt_val *b);
/* a{s...} as a comma-separated list: a new 1-by-n cell of the contents */
int mrt_index_brace(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **list);
int mrt_index_brace_asgn(mrt_ctx *c, mrt_val **a, int ns, mrt_val *const *s, const mrt_val *b);
/* a.name over a struct array (1-by-numel cell); a.name = b on a scalar struct */
int mrt_field_list(mrt_ctx *c, const mrt_val *a, const char *name, mrt_val **list);
int mrt_field_set(mrt_ctx *c, mrt_val **a, const char *name, const mrt_val *b);

/* concatenation along dim (0-based): [a, b] is dim 1, [a; b] dim 0 */
int mrt_cat(mrt_ctx *c, int dim, int n, mrt_val *const *in, mrt_val **out);

/* chained indexing a(...).name{...}: one level per subscript group */
enum { MRT_LV_PAREN = 0, MRT_LV_BRACE = 1, MRT_LV_FIELD = 2 };
typedef struct {
    int kind;             /* MRT_LV_* */
    int ns;               /* paren / brace: subscripts */
    mrt_val *const *s;
    const char *field;    /* field name */
} mrt_level;
/* every value the chain selects, as a 1-by-n cell */
int mrt_subsref_chain(mrt_ctx *c, const mrt_val *a, int nlev, const mrt_level *lev, mrt_val **list);
int mrt_subsasgn_chain(mrt_ctx *c, mrt_val **a, int nlev, const mrt_level *lev, const mrt_val *b);

/* ---- calling builtins by name ------------------------------------------ */
mrt_fn mrt_lookup(const char *name);
int    mrt_call(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in);
/* call a function handle (anonymous: captured values come first) */
int    mrt_feval(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in);
/* name of the i-th builtin (NULL past the end) */
const char *mrt_builtin_name(int i);
/* the common forms of the Control functions in C without the Control glue
   (mrt_ctrlfast.c; on by default, the same results): 0 turns them off */
void mrt_ctrlfast_set(int on);
/* time per MATLAB function of converted code (mrt_prof.c, a diagnostic):
   mrt_fprof_set(1) clears and starts, mrt_fprof_set(0) clears and stops;
   mrt_fprof_get(i, ...) gives the i-th slowest function's name, calls and
   microseconds (NULL for i >= mrt_fprof_count()) */
void mrt_fprof_set(int on);
int mrt_fprof_count(void);
const char *mrt_fprof_get(int i, double *calls, double *us);

#ifdef __cplusplus
}
#endif

#endif /* MRT_H */
