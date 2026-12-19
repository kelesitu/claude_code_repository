/*
 * mrt_call.c - builtin table, calls by name, argument checks.
 */
#include "mrt_internal.h"

#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *name;
    mrt_fn fn;
} mrt_entry;

/* two runs, each sorted by name in strcmp order (binary search) */
static const mrt_entry BI[] = {
#define MRT_BUILTIN(name, cfn) { #name, cfn },
#include "mrt_builtins.h"
#undef MRT_BUILTIN
};
static const mrt_entry CF[] = {
#define MRT_CTRLFN(name) { #name, mrt_bi_c_##name },
#include "mrt_ctrlfns.h"
#undef MRT_CTRLFN
};
#define NBI ((int)(sizeof BI / sizeof BI[0]))
#define NCF ((int)(sizeof CF / sizeof CF[0]))

const char *mrt__builtin_of(mrt_fn fn)
{
    int k;
    for (k = 0; k < NBI; k++) {
        if (BI[k].fn == fn) {
            return BI[k].name;
        }
    }
    for (k = 0; k < NCF; k++) {
        if (CF[k].fn == fn) {
            return CF[k].name;
        }
    }
    return NULL;
}

#include "mrt_mlbuiltin.h"

int mrt__is_mlbuiltin(mrt_fn fn)
{
    const char *name = mrt__builtin_of(fn);
    int lo = 0, hi = (int)(sizeof MRT_MLBUILTIN / sizeof MRT_MLBUILTIN[0]) - 1;
    /* error, assert and rethrow raise the caller's own identifier */
    if (name && (!strcmp(name, "error") || !strcmp(name, "assert") || !strcmp(name, "rethrow"))) {
        return 0;
    }
    while (name && lo <= hi) {
        int mid = (lo + hi) / 2;
        int r = strcmp(name, MRT_MLBUILTIN[mid]);
        if (r == 0) {
            return 1;
        }
        if (r < 0) {
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    return 0;
}

static mrt_fn search(const mrt_entry *t, int n, const char *name)
{
    int lo = 0, hi = n - 1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2;
        int r = strcmp(name, t[mid].name);
        if (r == 0) {
            return t[mid].fn;
        }
        if (r < 0) {
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    return NULL;
}

mrt_fn mrt_lookup(const char *name)
{
    mrt_fn f = search(BI, NBI, name);
    return f ? f : search(CF, NCF, name);
}

/* 0 when both tables are in strcmp order (a self test of the build);
   otherwise the index (1-based) of the first entry out of order */
int mrt__table_check(void)
{
    int k;
    for (k = 1; k < NBI; k++) {
        if (strcmp(BI[k - 1].name, BI[k].name) >= 0) {
            return k + 1;
        }
    }
    for (k = 1; k < NCF; k++) {
        if (strcmp(CF[k - 1].name, CF[k].name) >= 0) {
            return NBI + k + 1;
        }
    }
    return 0;
}

const char *mrt_builtin_name(int i)
{
    if (i >= 0 && i < NBI) {
        return BI[i].name;
    }
    i -= NBI;
    return (i >= 0 && i < NCF) ? CF[i].name : NULL;
}

int mrt_call(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_fn f = mrt_lookup(name), sv = c->bi_cur;
    int k, rc;
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (!f) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Unrecognized function or variable '%s'.", name);
    }
    c->bi_cur = f;
    rc = mrt__has_object(nin, in) ? mrt__obj_method(c, name, f, nout, out, nin, in) :
         mrt__has_xnum(nin, in) ? mrt__num_call(c, name, f, nout, out, nin, in) : f(c, nout, out, nin, in);
    c->bi_cur = sv;
    if (rc) {
        for (k = 0; k < nout; k++) {
            mrt_free(out[k]);
            out[k] = NULL;
        }
        return MRT_ERR;
    }
    return 0;
}

/* call a function handle: named handles call their builtin; anonymous
   functions get their captured values ahead of the arguments */
static int feval1(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in);

static int feval0(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in);

int mrt_feval(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    /* the builtin a named handle calls (NULL: converted code runs) */
    mrt_fn sv = c->bi_cur;
    int rc;
    c->bi_cur = (f->cls == MRT_FUNC && !((const mrt_fhandle *)f->data)->anon) ?
                ((const mrt_fhandle *)f->data)->fn : NULL;
    rc = feval0(c, f, nout, out, nin, in);
    c->bi_cur = sv;
    return rc;
}

static int feval0(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    if (mrt__fprof_on && mrt__fprof_depth && !c->ctrl_depth && f->cls == MRT_FUNC) {
        /* (inside the Control layer its own converted functions are part of
           the Control function's time) */
        const mrt_fhandle *h = (const mrt_fhandle *)f->data;
        if (h->anon || !h->fn || !mrt__builtin_of(h->fn)) {
            /* converted code called back from inside a timed builtin
               (ode45's function, ...): timed where it spends its time,
               taken out of the builtin's */
            int d = mrt__fprof_depth, rc;
            double t0 = mrt__fprof_now();
            mrt__fprof_depth = 0;
            rc = feval1(c, f, nout, out, nin, in);
            mrt__fprof_depth = d;
            mrt__fprof_cb += mrt__fprof_now() - t0;
            return rc;
        }
    }
    return feval1(c, f, nout, out, nin, in);
}

static int feval1(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_fhandle *h;
    mrt_val **args;
    int k, rc;
    if (f->cls != MRT_FUNC) {
        return mrt_error(c, "MATLAB:feval:argMustBeFunctionHandle", "Argument must contain a function handle.");
    }
    h = (const mrt_fhandle *)f->data;
    if (!h->fn) {
        /* a handle to a function of converted code, made by name */
        mrt_fn fn = (!h->anon && h->name && c->ufind) ? c->ufind(h->name) : NULL;
        if (!fn) {
            return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s'.", h->name ? h->name : "");
        }
        for (k = 0; k < nout; k++) {
            out[k] = NULL;
        }
        return fn(c, nout, out, nin, in);
    }
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (!h->anon && mrt__has_object(nin, in) && mrt__builtin_of(h->fn)) {
        /* a builtin called with a model object: its method */
        rc = mrt__obj_method(c, mrt__builtin_of(h->fn), h->fn, nout, out, nin, in);
    } else if (!h->anon && mrt__has_xnum(nin, in) && mrt__builtin_of(h->fn)) {
        rc = mrt__num_call(c, mrt__builtin_of(h->fn), h->fn, nout, out, nin, in);
    } else if (!h->anon || h->ncap == 0) {
        rc = h->fn(c, nout, out, nin, in);
    } else {
        /* captured values, then the arguments (on the stack for the usual
           few: an anonymous function is often called in a loop) */
        mrt_val *buf[16];
        args = h->ncap + nin <= 16 ? buf : (mrt_val **)malloc((size_t)(h->ncap + nin) * sizeof(mrt_val *));
        if (!args) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (k = 0; k < h->ncap; k++) {
            args[k] = h->cap[k];
        }
        for (k = 0; k < nin; k++) {
            args[h->ncap + k] = in[k];
        }
        rc = h->fn(c, nout, out, h->ncap + nin, args);
        if (args != buf) {
            free(args);
        }
    }
    if (rc) {
        for (k = 0; k < nout; k++) {
            mrt_free(out[k]);
            out[k] = NULL;
        }
        return MRT_ERR;
    }
    return 0;
}

int mrt__nargchk(mrt_ctx *c, int nin, int lo, int hi, int nout, int nouthi)
{
    if (nin < lo) {
        return mrt_error(c, "MATLAB:minrhs", "Not enough input arguments.");
    }
    if (hi >= 0 && nin > hi) {
        return mrt_error(c, "MATLAB:TooManyInputs", "Too many input arguments.");
    }
    if (nouthi >= 0 && nout > (nouthi > 0 ? nouthi : 1)) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    return 0;
}

mrt_val *mrt__like(mrt_ctx *c, const mrt_val *v, mrt_cls cls, int cplx)
{
    return mrt_new(c, cls, cplx, v->nd, v->dim);
}

int mrt__ret(mrt_val **out, mrt_val *v)
{
    out[0] = v;
    return v ? 0 : MRT_ERR;
}

void mrt__dims(const mrt_val *v, int nd, mrt_int *d)
{
    int k;
    for (k = 0; k < nd; k++) {
        d[k] = k < v->nd ? v->dim[k] : 1;
    }
}

int mrt__is_intscalar(const mrt_val *v)
{
    double x;
    if (v->n != 1 || (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR)) {
        return 0;
    }
    if (v->cls == MRT_DOUBLE && v->cplx && mrt_cx(v)[1] != 0.0) {
        return 0;
    }
    x = mrt__getd(v, 0);
    return x == floor(x) && fabs(x) < 9007199254740992.0;
}

int mrt__streq(const mrt_val *v, const char *s)
{
    mrt_int k, n = (mrt_int)strlen(s);
    if (v->cls != MRT_CHAR || v->n != n || (n > 0 && v->dim[0] != 1)) {
        return 0;
    }
    for (k = 0; k < n; k++) {
        if (mrt_ch(v)[k] != (mrt_char)(unsigned char)s[k]) {
            return 0;
        }
    }
    return 1;
}
