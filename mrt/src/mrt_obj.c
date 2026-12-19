/*
 * mrt_obj.c - model objects (MRT_OBJECT) and the Control layer.
 *
 * An object is a 1-by-1 value with a class name, the ctrl data of the
 * model (the form of ctrl_pack) and a scalar struct of its other
 * properties (mrt.h, mrt_object). Everything an object does is written in
 * MATLAB (the files of matlab/ctrl and matlab/ctrl/mrt) and converted to C with
 * ipc_c into the "Control glue" module (entry points mrtc_*):
 *
 *   ctrl_method(op, args...)   a function called with an object argument,
 *                              and the Control functions (feedback, ss,
 *                              ...): ctrl_call plus name propagation
 *   ctrl_oget(x, name)         x.name
 *   ctrl_oset(x, name, v)      x.name = v
 *
 * This file has the hooks the runtime calls (indexing, dot access, calls
 * of builtins with object arguments) and the native helpers the glue uses:
 * ctrl_onew / ctrl_odata (make an object, read its parts),
 * ctrl_mlrelease, and core functions the glue needs (isobject, isstring,
 * full, cellstr, nchoosek, regexptranslate).
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* entry points of the Control glue module (generated, mrt_ctrlglue.c) */
int mrtc_ctrl_method(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);
int mrtc_ctrl_oget(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);
int mrtc_ctrl_oset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);

#define MAX_DEPTH 64

/* ---- class hierarchy ------------------------------------------------------ */
typedef struct {
    const char *cls;
    const char *const *super;
} cls_info;

static const char *const S_NUMLTI[] = { "lti", "DynamicSystem", "InputOutputModel", NULL };
static const char *const S_SS[] = { "StateSpaceModel", "lti", "DynamicSystem", "InputOutputModel", NULL };
static const char *const S_GENSS[] = { "StateSpaceModel", "DynamicSystem", "InputOutputModel", NULL };
static const char *const S_USS[] = { "UncertainModel", "StateSpaceModel", "DynamicSystem",
                                     "InputOutputModel", NULL };
static const char *const S_TUNABLE[] = { "ControlDesignBlock", "TunableBlock", "DynamicSystem",
                                         "InputOutputModel", NULL };
static const char *const S_UNC[] = { "ControlDesignBlock", "UncertainBlock", "DynamicSystem",
                                     "InputOutputModel", NULL };
static const char *const S_REALP[] = { "ControlDesignBlock", "TunableBlock", "StaticModel",
                                       "InputOutputModel", NULL };
static const char *const S_AP[] = { "ControlDesignBlock", "DynamicSystem", "InputOutputModel", NULL };
static const char *const S_FRD[] = { "FRDModel", "lti", "DynamicSystem", "InputOutputModel", NULL };

static const cls_info CLASSES[] = {
    { "ss", S_SS },
    { "tf", S_NUMLTI },
    { "zpk", S_NUMLTI },
    { "frd", S_FRD },
    { "genss", S_GENSS },
    { "uss", S_USS },
    { "tunableGain", S_TUNABLE },
    { "ultidyn", S_UNC },
    { "realp", S_REALP },
    { "AnalysisPoint", S_AP },
    { NULL, NULL }
};

int mrt__obj_isa(const mrt_val *x, const char *name)
{
    const char *cls = mrt_class_name(x);
    int k, j;
    if (strcmp(cls, name) == 0) {
        return 1;
    }
    for (k = 0; CLASSES[k].cls; k++) {
        if (strcmp(CLASSES[k].cls, cls) == 0) {
            for (j = 0; CLASSES[k].super[j]; j++) {
                if (strcmp(CLASSES[k].super[j], name) == 0) {
                    return 1;
                }
            }
        }
    }
    return 0;
}

/* ---- calls into the glue ---------------------------------------------------- */
static int glue(mrt_ctx *c, int (*fn)(mrt_ctx *, int, mrt_val **, int, mrt_val *const *),
                int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_fn sv = c->bi_cur;
    int rc;
    if (c->ctrl_depth >= MAX_DEPTH) {
        return mrt_error(c, "ctrl:recursion", "Control operations nested too deeply.");
    }
    c->ctrl_depth++;
    c->bi_cur = NULL;   /* converted code */
    rc = fn(c, nout, out, nin, in);
    c->bi_cur = sv;
    c->ctrl_depth--;
    return rc;
}

/* ctrl_method(name, in...) */
int mrt__ctrl_fn(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val **args;
    int k, rc;
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (mrt__ctrlfast_on && !c->ctrl_depth) {
        /* the common forms in C (mrt_ctrlfast.c), the same results */
        rc = mrt__ctrl_fast(c, name, nout, out, nin, in);
        if (rc != MRT_CF_NO) {
            return rc;
        }
    }
    args = (mrt_val **)malloc((size_t)(nin + 1) * sizeof(mrt_val *));
    if (!args) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    args[0] = mrt_str(c, name);
    if (!args[0]) {
        free(args);
        return MRT_ERR;
    }
    for (k = 0; k < nin; k++) {
        args[k + 1] = in[k];
    }
    rc = glue(c, mrtc_ctrl_method, nout, out, nin + 1, args);
    mrt_free(args[0]);
    free(args);
    return rc;
}

/* builtins that take objects as plain values (no method) */
static const char *const NATIVE[] = {
    "class", "isa", "isobject", "isstruct", "iscell", "ischar", "iscellstr", "isnumeric",
    "islogical", "isfloat", "isinteger", "isstring", "isfield", "isequal", "isequaln",
    "isscalar", "isvector", "ismatrix", "isrow", "iscolumn", "is_function_handle",
    "feval", "cellfun", "arrayfun", "deal", "struct", "cell", "func2str", "strcmp", "strcmpi",
    "strncmp", "strncmpi", "subsref", "subsasgn", "ctrl_onew", "ctrl_odata", "ctrl_mex",
    "error", "warning", "num2cell", "repmat", "isempty_value", "ode45", "ode23", "fminsearch", "interpn", "fzero", "fminbnd", "filter", "conv2", "quadgk", "matchpairs", "optimset",
    "odeset", NULL
};

static int is_native(const char *name)
{
    int k;
    for (k = 0; NATIVE[k]; k++) {
        if (strcmp(NATIVE[k], name) == 0) {
            return 1;
        }
    }
    return 0;
}

/* a builtin called with an object argument: its method, or the builtin
   itself for the functions above */
int mrt__obj_method(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin,
                    mrt_val *const *in)
{
    if (is_native(name)) {
        return fn(c, nout, out, nin, in);
    }
    return mrt__ctrl_fn(c, name, nout, out, nin, in);
}

int mrt__has_object(int nin, mrt_val *const *in)
{
    int k;
    for (k = 0; k < nin; k++) {
        if (in[k] && in[k]->cls == MRT_OBJECT) {
            return 1;
        }
    }
    return 0;
}

/* ---- hooks of the indexing code --------------------------------------------- */
int mrt__obj_get(mrt_ctx *c, const mrt_val *a, const char *prop, mrt_val **out)
{
    mrt_val *in[2];
    int rc;
    *out = NULL;
    if (mrt__ctrlfast_on && !c->ctrl_depth) {
        rc = mrt__ctrl_fast_get(c, a, prop, out);
        if (rc != MRT_CF_NO) {
            return rc;
        }
    }
    in[0] = (mrt_val *)a;
    in[1] = mrt_str(c, prop);
    if (!in[1]) {
        return MRT_ERR;
    }
    rc = glue(c, mrtc_ctrl_oget, 1, out, 2, in);
    mrt_free(in[1]);
    return rc;
}

int mrt__obj_set(mrt_ctx *c, mrt_val **a, const char *prop, const mrt_val *b)
{
    mrt_val *in[3], *y = NULL;
    int rc;
    in[0] = *a;
    in[1] = mrt_str(c, prop);
    in[2] = (mrt_val *)b;
    if (!in[1]) {
        return MRT_ERR;
    }
    rc = glue(c, mrtc_ctrl_oset, 1, &y, 3, in);
    mrt_free(in[1]);
    if (rc) {
        return MRT_ERR;
    }
    mrt_free(*a);
    *a = y;
    return 0;
}

/* sys(i, j, ...): the method 'index' */
int mrt__obj_index(mrt_ctx *c, const mrt_val *a, int ns, mrt_val *const *s, mrt_val **out)
{
    mrt_val **args;
    int k, rc;
    *out = NULL;
    args = (mrt_val **)malloc((size_t)(ns + 1) * sizeof(mrt_val *));
    if (!args) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    args[0] = (mrt_val *)a;
    for (k = 0; k < ns; k++) {
        args[k + 1] = s[k];
    }
    rc = mrt__ctrl_fn(c, "index", 1, out, ns + 1, args);
    free(args);
    return rc;
}

/* end in sys(..., end, ...): size(sys, k) (the last subscript: the product
   of the remaining dimensions) */
int mrt__obj_end(mrt_ctx *c, const mrt_val *a, int k, int n, mrt_val **out)
{
    mrt_val *sz = NULL, *in[1];
    double e = 1.0;
    int j;
    *out = NULL;
    in[0] = (mrt_val *)a;
    if (mrt__ctrl_fn(c, "size", 1, &sz, 1, in)) {
        return MRT_ERR;
    }
    if (sz->cls != MRT_DOUBLE || sz->cplx) {
        mrt_free(sz);
        return mrt_error(c, "ctrl:arg", "size of the model is not numeric");
    }
    if (n <= 1) {
        for (j = 0; j < sz->n; j++) {
            e *= mrt_re(sz)[j];
        }
    } else if (k < n - 1) {
        e = k < sz->n ? mrt_re(sz)[k] : 1.0;
    } else {
        for (j = k; j < sz->n; j++) {
            e *= mrt_re(sz)[j];
        }
    }
    mrt_free(sz);
    *out = mrt_scalar(c, e);
    return *out ? 0 : MRT_ERR;
}

/* ---- Control functions as builtins (mrt_ctrlfns.h) -------------------------- */
#define MRT_CTRLFN(name)                                                                       \
    int mrt_bi_c_##name(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)     \
    {                                                                                          \
        return mrt__ctrl_fn(c, #name, nout, out, nin, in);                                     \
    }
#include "mrt_ctrlfns.h"
#undef MRT_CTRLFN

/* ---- native helpers of the glue ------------------------------------------------ */
/* x = ctrl_onew(cls, p, meta) */
int mrt_bi_ctrl_onew(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char cls[32];
    MRT_ARGS(2, 3, 1);
    if (mrt_get_string(c, in[0], cls, sizeof cls)) {
        return MRT_ERR;
    }
    if (nin == 3 && in[2]->cls != MRT_STRUCT && !(in[2]->cls == MRT_DOUBLE && in[2]->n == 0)) {
        return mrt_error(c, "ctrl:arg", "ctrl_onew: the properties must be a struct");
    }
    return mrt__ret(out, mrt_new_object(c, cls, mrt_ref(in[1]), nin == 3 ? mrt_ref(in[2]) : NULL));
}

/* [p, meta] = ctrl_odata(x) */
int mrt_bi_ctrl_odata(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_object *o;
    MRT_ARGS(1, 1, 2);
    if (in[0]->cls != MRT_OBJECT) {
        return mrt_error(c, "ctrl:arg", "ctrl_odata: not a model object");
    }
    o = (const mrt_object *)in[0]->data;
    out[0] = mrt_ref(o->p);
    if (nout > 1) {
        if (o->meta->cls == MRT_STRUCT) {
            out[1] = mrt_ref(o->meta);
        } else {
            mrt_int one[2];
            one[0] = 1;
            one[1] = 1;
            out[1] = mrt_new_struct(c, 2, one, 0, NULL);
            if (!out[1]) {
                mrt_free(out[0]);
                out[0] = NULL;
                return MRT_ERR;
            }
        }
    }
    return 0;
}

/* the host's settings, read the first time the Control layer needs them */
void mrt__ctrl_settings(mrt_ctx *c)
{
    if (c->ctrl_pull) {
        void (*f)(mrt_ctx *) = c->ctrl_pull;
        c->ctrl_pull = NULL;
        f(c);
    }
}

/* r = ctrl_mlrelease()  /  ctrl_mlrelease(r): the release the Control layer
   follows (ctrl_release; 0 or [] = the default, R2019b) */
int mrt_bi_ctrl_mlrelease(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(0, 1, 1);
    mrt__ctrl_settings(c);
    if (nin == 1) {
        double r = 0.0;
        if (in[0]->n > 0 && mrt_get_double(c, in[0], &r)) {
            return MRT_ERR;
        }
        c->release = r;
    }
    return mrt__ret(out, mrt_scalar(c, c->release >= 2019.5 ? c->release : 2019.5));
}

/* m = ctrl_mluyum()  /  ctrl_mluyum(m): 0 = the Control layer's own
   results, 1 = MATLAB's procedure (ctrl_uyum) */
int mrt_bi_ctrl_mluyum(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(0, 1, 1);
    mrt__ctrl_settings(c);
    if (nin == 1) {
        double m = 0.0;
        if (in[0]->n > 0 && mrt_get_double(c, in[0], &m)) {
            return MRT_ERR;
        }
        c->ctrl_mode = m != 0.0;
    }
    return mrt__ret(out, mrt_scalar(c, (double)c->ctrl_mode));
}

/* ---- core functions --------------------------------------------------------------- */
int mrt_bi_isobject(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, mrt_bool_scalar(c, in[0]->cls == MRT_OBJECT));
}

/* no string class in mrt: "..." literals are not converted */
int mrt_bi_isstring(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, mrt_bool_scalar(c, 0));
}

/* no sparse matrices in mrt: full is the identity on numeric values */
int mrt_bi_full(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    /* numeric (double, single, integer), logical and char: as it is */
    if (in[0]->cls != MRT_DOUBLE && in[0]->cls != MRT_LOGICAL && in[0]->cls != MRT_CHAR &&
        in[0]->cls < MRT_SINGLE) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Undefined function 'full' for input arguments of type '%s'.", mrt_class_name(in[0]));
    }
    return mrt__ret(out, mrt_ref(in[0]));
}

/* cellstr(x): rows of a char matrix without trailing white space, or a
   cell of character vectors as it is */
int mrt_bi_cellstr(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int m, n, i, j, len;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls == MRT_CELL) {
        for (i = 0; i < x->n; i++) {
            const mrt_val *e = mrt_cells(x)[i];
            if (e->cls != MRT_CHAR || (e->n > 0 && (e->nd > 2 || e->dim[0] != 1))) {
                return mrt_error(c, "MATLAB:cellstr:InputClass",
                                 "Input must be a string array, a character array, or a cell array of character vectors.");
            }
        }
        return mrt__ret(out, mrt_ref((mrt_val *)x));
    }
    if (x->cls != MRT_CHAR || x->nd > 2) {
        return mrt_error(c, "MATLAB:cellstr:InputClass",
                         "Input must be a string array, a character array, or a cell array of character vectors.");
    }
    m = x->dim[0];
    n = x->dim[1];
    if (x->n == 0 && m == 0) {
        y = mrt_new2(c, MRT_CELL, 0, 1, 1);
        if (!y) {
            return MRT_ERR;
        }
        mrt_cells(y)[0] = mrt_new2(c, MRT_CHAR, 0, 0, 0);
        return mrt_cells(y)[0] ? mrt__ret(out, y) : (mrt_free(y), MRT_ERR);
    }
    y = mrt_new2(c, MRT_CELL, 0, m, 1);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < m; i++) {
        mrt_val *r;
        len = n;
        while (len > 0) {
            mrt_char ch = mrt_ch(x)[i + (len - 1) * m];
            if (ch == ' ' || ch == '\t' || ch == '\n' || ch == '\r' || ch == '\v' || ch == '\f' || ch == 0) {
                len--;
            } else {
                break;
            }
        }
        r = len > 0 ? mrt_new2(c, MRT_CHAR, 0, 1, len) : mrt_new2(c, MRT_CHAR, 0, 1, 0);
        if (!r) {
            mrt_free(y);
            return MRT_ERR;
        }
        for (j = 0; j < len; j++) {
            mrt_ch(r)[j] = mrt_ch(x)[i + j * m];
        }
        mrt_cells(y)[i] = r;
    }
    return mrt__ret(out, y);
}

/* regexptranslate('escape' | 'wildcard', s) */
int mrt_bi_regexptranslate(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt__sbuf b;
    mrt_int k;
    int wild;
    MRT_ARGS(2, 2, 1);
    s = in[1];
    if (mrt_is_string(in[0], "escape")) {
        wild = 0;
    } else if (mrt_is_string(in[0], "wildcard")) {
        wild = 1;
    } else {
        return mrt_error(c, "MATLAB:regexptranslate:UnknownOperation",
                         "Operation must be 'escape', 'wildcard' or 'flexible'.");
    }
    if (s->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:regexptranslate:InvalidInput",
                         "Input must be a character vector or string scalar.");
    }
    memset(&b, 0, sizeof b);
    for (k = 0; k < s->n; k++) {
        mrt_char ch = mrt_ch(s)[k];
        if (wild) {
            if (ch == '*') {
                mrt__sb_puts(&b, ".*");
                continue;
            }
            if (ch == '?') {
                mrt__sb_putc(&b, '.');
                continue;
            }
            if (ch == '.') {
                mrt__sb_puts(&b, "\\.");
                continue;
            }
            mrt__sb_putc(&b, ch);
            continue;
        }
        if (ch < 128 && strchr("\\^$.|?*+()[]{}", (int)ch) && ch != 0) {
            mrt__sb_putc(&b, '\\');
        }
        mrt__sb_putc(&b, ch);
    }
    return mrt__ret(out, mrt__sb_val(c, &b));
}

/* nchoosek(n, k): binomial coefficient (scalar n) or the k-element
   combinations of the vector n (rows, in order) */
int mrt_bi_nchoosek(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *v = in[0];
    double k;
    MRT_ARGS(2, 2, 1);
    if (!mrt__is_intscalar(in[1]) || mrt__getd(in[1], 0) < 0) {
        return mrt_error(c, "MATLAB:nchoosek:InvalidArg2", "K must be an integer between 0 and N.");
    }
    k = mrt__getd(in[1], 0);
    if (v->n == 1) {
        double n = mrt__getd(v, 0), r = 1.0, j;
        if (!mrt__is_intscalar(v) || n < 0) {
            return mrt_error(c, "MATLAB:nchoosek:InvalidArg1", "N must be a nonnegative integer.");
        }
        if (k > n) {
            return mrt_error(c, "MATLAB:nchoosek:KOutOfRange", "K must be an integer between 0 and N.");
        }
        if (k > n - k) {
            k = n - k;
        }
        for (j = 1; j <= k; j++) {
            r = r * (n - k + j) / j;
            r = floor(r + 0.5);
        }
        if (r > 9007199254740992.0) {
            mrt_warning(c, "MATLAB:nchoosek:LargeCoefficient",
                        "Result may not be exact. Coefficient is greater than 9.007199e+15 and is only accurate to 15 digits");
        }
        return mrt__ret(out, mrt_scalar(c, r));
    }
    {
        mrt_int n = v->n, kk = (mrt_int)k, rows = 1, r, j, *idx;
        mrt_val *y;
        double cnt = 1.0;
        if (kk > n) {
            mrt_int d0[2];
            d0[0] = 0;
            d0[1] = kk;
            return mrt__ret(out, mrt__new_as(c, v, v->cplx, 2, d0));
        }
        for (j = 1; j <= kk; j++) {
            cnt = floor(cnt * (double)(n - kk + j) / (double)j + 0.5);
        }
        rows = (mrt_int)cnt;
        {
            mrt_int d[2];
            d[0] = rows;
            d[1] = kk;
            y = mrt__new_as(c, v, v->cplx, 2, d);
        }
        if (!y) {
            return MRT_ERR;
        }
        idx = (mrt_int *)malloc((size_t)(kk > 0 ? kk : 1) * sizeof(mrt_int));
        if (!idx) {
            mrt_free(y);
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (j = 0; j < kk; j++) {
            idx[j] = j;
        }
        for (r = 0; r < rows; r++) {
            for (j = 0; j < kk; j++) {
                mrt__elcpy(y, r + j * rows, v, idx[j], 1);
            }
            /* next combination */
            j = kk - 1;
            while (j >= 0 && idx[j] == n - kk + j) {
                j--;
            }
            if (j < 0) {
                break;
            }
            idx[j]++;
            for (j = j + 1; j < kk; j++) {
                idx[j] = idx[j - 1] + 1;
            }
        }
        free(idx);
        return mrt__ret(out, y);
    }
}
