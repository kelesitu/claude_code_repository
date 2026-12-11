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

static const mrt_entry TABLE[] = {
#define MRT_BUILTIN(name, cfn) { #name, cfn },
#include "mrt_builtins.h"
#undef MRT_BUILTIN
#define MRT_CTRLFN(name) { #name, mrt_bi_c_##name },
#include "mrt_ctrlfns.h"
#undef MRT_CTRLFN
    { NULL, NULL }
};

const char *mrt__builtin_of(mrt_fn fn)
{
    int k;
    for (k = 0; TABLE[k].name; k++) {
        if (TABLE[k].fn == fn) {
            return TABLE[k].name;
        }
    }
    return NULL;
}

mrt_fn mrt_lookup(const char *name)
{
    int k;
    for (k = 0; TABLE[k].name; k++) {
        if (strcmp(TABLE[k].name, name) == 0) {
            return TABLE[k].fn;
        }
    }
    return NULL;
}

const char *mrt_builtin_name(int i)
{
    int n = (int)(sizeof(TABLE) / sizeof(TABLE[0])) - 1;
    return (i >= 0 && i < n) ? TABLE[i].name : NULL;
}

int mrt_call(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_fn f = mrt_lookup(name);
    int k;
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (!f) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Unrecognized function or variable '%s'.", name);
    }
    if (mrt__has_object(nin, in) ? mrt__obj_method(c, name, f, nout, out, nin, in) :
        mrt__has_xnum(nin, in) ? mrt__num_call(c, name, f, nout, out, nin, in) : f(c, nout, out, nin, in)) {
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
int mrt_feval(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in)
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
        args = (mrt_val **)malloc((size_t)(h->ncap + nin) * sizeof(mrt_val *));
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
        free(args);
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
