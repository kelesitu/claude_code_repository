/*
 * mrt_gen.c - language support for converted MATLAB code (mrt_gen.h) and
 * the builtins that belong to the language rather than to the numeric
 * library: error, warning, lastwarn, assert, MException, rethrow, throw,
 * getReport, feval, func2str, str2func, disp, display, fprintf.
 */
#include "mrt_gen.h"

#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int m_error(mrt_ctx *c, const char *id, const char *msg);

/* ---- argument lists ------------------------------------------------------ */

void mrt_g_list_init(mrt_g_list *l)
{
    l->n = 0;
    l->cap = 8;
    l->v = l->fix;
}

static int list_grow(mrt_ctx *c, mrt_g_list *l, int need)
{
    mrt_val **nv;
    int cap = l->cap;
    if (need <= cap) {
        return 0;
    }
    while (cap < need) {
        cap *= 2;
    }
    nv = (mrt_val **)malloc((size_t)cap * sizeof(mrt_val *));
    if (!nv) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    memcpy(nv, l->v, (size_t)l->n * sizeof(mrt_val *));
    if (l->v != l->fix) {
        free(l->v);
    }
    l->v = nv;
    l->cap = cap;
    return 0;
}

int mrt_g_list_add(mrt_ctx *c, mrt_g_list *l, mrt_val *v)
{
    if (!v) {
        return MRT_ERR;
    }
    if (list_grow(c, l, l->n + 1)) {
        mrt_free(v);
        return MRT_ERR;
    }
    l->v[l->n++] = v;
    return 0;
}

int mrt_g_list_addcs(mrt_ctx *c, mrt_g_list *l, mrt_val *cs)
{
    mrt_int k;
    if (!cs) {
        return MRT_ERR;
    }
    if (list_grow(c, l, l->n + (int)cs->n)) {
        mrt_free(cs);
        return MRT_ERR;
    }
    for (k = 0; k < cs->n; k++) {
        l->v[l->n++] = mrt_ref(mrt_cells(cs)[k]);
    }
    mrt_free(cs);
    return 0;
}

int mrt_g_list_slots(mrt_ctx *c, mrt_g_list *l, int n)
{
    int k;
    if (list_grow(c, l, l->n + n)) {
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        l->v[l->n + k] = NULL;
    }
    l->n += n;
    return 0;
}

int mrt_g_lhs_count(mrt_ctx *c, const mrt_val *a, int nlev, const mrt_level *lev, int *n)
{
    mrt_int m;
    if (mrt__lhs_count(c, a, nlev, lev, &m)) {
        return MRT_ERR;
    }
    if (m > 1000000) {
        return mrt_error(c, "mrt:tooManyOutputs", "Too many values on the left side of the assignment.");
    }
    *n = (int)m;
    return 0;
}

int mrt_g_asgn_cs(mrt_ctx *c, mrt_val **a, int nlev, const mrt_level *lev, int m, mrt_val *const *vals)
{
    const mrt_level *lv = &lev[nlev - 1];
    mrt_level *L2;
    mrt_val *b;
    int k, rc = 0;
    if (lv->kind == MRT_LV_PAREN || (m == 1 && lv->kind == MRT_LV_FIELD)) {
        return m == 1 ? mrt_subsasgn_chain(c, a, nlev, lev, vals[0]) : 0;
    }
    if (m == 0) {
        return 0;
    }
    L2 = (mrt_level *)malloc((size_t)(nlev + 1) * sizeof *L2);
    if (!L2) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    memcpy(L2, lev, (size_t)nlev * sizeof *L2);
    if (lv->kind == MRT_LV_BRACE) {
        /* a{i} = v1, v2, ...  as  a(i) = {v1, v2, ...} shaped like the index */
        mrt_int d[MRT_MAXND];
        int nd = 2, j;
        if (lv->ns == 1) {
            d[0] = 1;
            d[1] = m;
        } else {
            nd = lv->ns;
            for (j = 0; j < lv->ns; j++) {
                const mrt_val *s = lv->s[j];
                if (s->cls == MRT_CHAR && s->n == 1 && mrt_ch(s)[0] == ':') {
                    d[j] = -1;
                } else if (s->cls == MRT_LOGICAL) {
                    mrt_int t, q = 0;
                    for (t = 0; t < s->n; t++) {
                        q += mrt_lg(s)[t] != 0;
                    }
                    d[j] = q;
                } else {
                    d[j] = s->n;
                }
            }
            /* a ':' takes what the others leave */
            for (j = 0; j < nd; j++) {
                if (d[j] < 0) {
                    mrt_int q = 1;
                    int t;
                    for (t = 0; t < nd; t++) {
                        if (t != j && d[t] >= 0) {
                            q *= d[t];
                        }
                    }
                    d[j] = q ? m / q : 0;
                    break;
                }
            }
            for (j = 0; j < nd; j++) {
                if (d[j] < 0) {
                    d[j] = 1;
                }
            }
        }
        b = mrt_new(c, MRT_CELL, 0, nd, d);
        if (!b) {
            free(L2);
            return MRT_ERR;
        }
        if (b->n != m) {
            mrt_free(b);
            b = mrt_new2(c, MRT_CELL, 0, 1, m);
            if (!b) {
                free(L2);
                return MRT_ERR;
            }
        }
        for (k = 0; k < m; k++) {
            mrt_cells(b)[k] = mrt_ref(vals[k]);
        }
        L2[nlev - 1].kind = MRT_LV_PAREN;
        rc = mrt_subsasgn_chain(c, a, nlev, L2, b);
        mrt_free(b);
    } else {
        /* [s.f] = v1, v2, ...  as  s(k).f = vk */
        for (k = 0; k < m && rc == 0; k++) {
            mrt_val *ix = mrt_scalar(c, (double)(k + 1));
            mrt_val *sv[1];
            if (!ix) {
                rc = MRT_ERR;
                break;
            }
            sv[0] = ix;
            L2[nlev - 1].kind = MRT_LV_PAREN;
            L2[nlev - 1].ns = 1;
            L2[nlev - 1].s = sv;
            L2[nlev - 1].field = NULL;
            L2[nlev] = *lv;
            rc = mrt_subsasgn_chain(c, a, nlev + 1, L2, vals[k]);
            mrt_free(ix);
        }
    }
    free(L2);
    return rc;
}

void mrt_g_list_free(mrt_g_list *l)
{
    int k;
    for (k = 0; k < l->n; k++) {
        mrt_free(l->v[k]);
    }
    if (l->v != l->fix) {
        free(l->v);
    }
    l->n = 0;
    l->cap = 8;
    l->v = l->fix;
}

void mrt_g_free_temps(mrt_val **t, int n)
{
    int k;
    for (k = 0; k < n; k++) {
        mrt_free(t[k]);
        t[k] = NULL;
    }
}

/* ---- literals, varargin / varargout, cell rows ----------------------------- */

double mrt_g_bits(unsigned long long b)
{
    double x;
    memcpy(&x, &b, sizeof x);
    return x;
}

int mrt_g_varargin(mrt_ctx *c, int nin, mrt_val *const *in, int nfix, mrt_val **out)
{
    int n = nin > nfix ? nin - nfix : 0, k;
    mrt_val *v = mrt_new2(c, MRT_CELL, 0, 1, n);
    *out = NULL;
    if (!v) {
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        mrt_free(mrt_cells(v)[k]);
        mrt_cells(v)[k] = mrt_ref(in[nfix + k]);
    }
    *out = v;
    return 0;
}

int mrt_g_varargout(mrt_ctx *c, int nout, mrt_val **out, int nfix, const mrt_val *vout)
{
    int want = nout - nfix, k;
    if (nout == 0 && nfix == 0) {
        /* a statement call: the first value, if any, becomes ans */
        if (vout && vout->cls == MRT_CELL && vout->n > 0) {
            out[0] = mrt_ref(mrt_cells(vout)[0]);
        }
        return 0;
    }
    if (want <= 0) {
        return 0;
    }
    if (!vout) {
        return mrt_error(c, "MATLAB:unassignedOutputs",
                         "Output argument \"varargout\" (and maybe others) not assigned during call.");
    }
    if (vout->cls != MRT_CELL) {
        return mrt_error(c, "MATLAB:varargoutNotCell", "varargout must be a cell array.");
    }
    if (vout->n < want) {
        return m_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    for (k = 0; k < want; k++) {
        out[nfix + k] = mrt_ref(mrt_cells(vout)[k]);
    }
    return 0;
}

int mrt_g_cellrow(mrt_ctx *c, int n, mrt_val *const *v, mrt_val **out)
{
    mrt_val *y = n ? mrt_new2(c, MRT_CELL, 0, 1, n) : mrt_new2(c, MRT_CELL, 0, 0, 0);
    int k;
    *out = NULL;
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        mrt_free(mrt_cells(y)[k]);
        mrt_cells(y)[k] = mrt_ref(v[k]);
    }
    *out = y;
    return 0;
}

static int chk_bounds(mrt_ctx *c, const mrt_val *lo, const mrt_val *hi, double *a, double *b)
{
    if (mrt_get_double(c, lo, a) || mrt_get_double(c, hi, b)) {
        return MRT_ERR;
    }
    return 0;
}

int mrt_g_narginchk(mrt_ctx *c, int n, const mrt_val *lo, const mrt_val *hi)
{
    double a, b;
    if (chk_bounds(c, lo, hi, &a, &b)) {
        return MRT_ERR;
    }
    if ((double)n < a) {
        return mrt_error(c, "MATLAB:narginchk:notEnoughInputs", "Not enough input arguments.");
    }
    if ((double)n > b) {
        return mrt_error(c, "MATLAB:narginchk:tooManyInputs", "Too many input arguments.");
    }
    return 0;
}

int mrt_g_nargoutchk(mrt_ctx *c, int n, const mrt_val *lo, const mrt_val *hi)
{
    double a, b;
    if (chk_bounds(c, lo, hi, &a, &b)) {
        return MRT_ERR;
    }
    if ((double)n < a) {
        return mrt_error(c, "MATLAB:nargoutchk:notEnoughOutputs", "Not enough output arguments.");
    }
    if ((double)n > b) {
        return mrt_error(c, "MATLAB:nargoutchk:tooManyOutputs", "Too many output arguments.");
    }
    return 0;
}

/* ---- language errors ------------------------------------------------------ */

int mrt_g_undefined(mrt_ctx *c, const char *name)
{
    return mrt_error(c, "MATLAB:UndefinedFunction", "Unrecognized function or variable '%s'.", name);
}

int mrt_g_notenough(mrt_ctx *c)
{
    return mrt_error(c, "MATLAB:minrhs", "Not enough input arguments.");
}

/* an error of converted code itself: never renamed as a builtin's
   (MATLAB:maxlhs / maxrhs), whatever builtin called the code */
static int m_error(mrt_ctx *c, const char *id, const char *msg)
{
    mrt_fn sv = c->bi_cur;
    int rc;
    c->bi_cur = NULL;
    rc = mrt_error(c, id, "%s", msg);
    c->bi_cur = sv;
    return rc;
}

int mrt_g_nargchk(mrt_ctx *c, int nin, int maxin, int nout, int maxout)
{
    if (maxin >= 0 && nin > maxin) {
        return m_error(c, "MATLAB:TooManyInputs", "Too many input arguments.");
    }
    if (maxout >= 0 && nout > maxout && nout > 1) {
        return m_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    return 0;
}

int mrt_g_unassigned(mrt_ctx *c, const char *outname, const char *fname)
{
    return mrt_error(c, "MATLAB:unassignedOutputs",
                     "Output argument \"%s\" (and maybe others) not assigned during call to \"%s\".",
                     outname, fname);
}

/* a' * b (t: ' or .', the same for real values) */
int mrt_g_tmtimes(mrt_ctx *c, int conj, mrt_val *a, mrt_val *b, mrt_val **out)
{
    mrt_val *A[2], *T[1] = { NULL }, *O[1] = { NULL };
    int rc = mrt__tmtimes_fast(c, a, b, out);
    if (rc <= 0) {
        return rc;
    }
    A[0] = a;
    if (mrt_g_bi(c, conj ? mrt_bi_ctranspose : mrt_bi_transpose, 1, T, 1, A)) {
        return MRT_ERR;
    }
    A[0] = T[0];
    A[1] = b;
    rc = mrt_g_bi(c, mrt_bi_mtimes, 1, O, 2, A);
    mrt_free(T[0]);
    if (rc) {
        return MRT_ERR;
    }
    *out = O[0];
    return 0;
}

/* the one value of a.name (a new reference): a 1-by-1 struct's field
   directly, else the field list and its one value (objects, errors) */
int mrt_g_field1(mrt_ctx *c, const mrt_val *a, const char *name, mrt_val **out)
{
    mrt_val *cs;
    if (a->cls == MRT_STRUCT && a->n == 1) {
        int j = mrt__field_index(a, name);
        if (j >= 0) {
            *out = mrt_ref(((mrt_val **)a->data)[j]);
            return 0;
        }
    }
    *out = NULL;
    if (mrt_field_list(c, a, name, &cs)) {
        return MRT_ERR;
    }
    return mrt_g_one(c, cs, out);
}

int mrt_g_one(mrt_ctx *c, mrt_val *cs, mrt_val **out)
{
    *out = NULL;
    if (!cs) {
        return MRT_ERR;
    }
    if (cs->n == 0) {
        mrt_free(cs);
        return mrt_error(c, "MATLAB:index:expected_one_output_from_expression",
                         "Expected one output from a curly brace or dot indexing expression, but there were 0 results.");
    }
    if (cs->n > 1) {
        mrt_int n = cs->n;
        mrt_free(cs);
        return mrt_error(c, "MATLAB:index:expected_one_output_from_expression",
                         "Expected one output from a curly brace or dot indexing expression, but there were %ld results.",
                         (long)n);
    }
    *out = mrt_ref(mrt_cells(cs)[0]);
    mrt_free(cs);
    return 0;
}

/* ---- end, conditions, loops, switch ---------------------------------------- */

int mrt_g_end(mrt_ctx *c, const mrt_val *a, int k, int n, mrt_val **out)
{
    double e;
    if (a->cls == MRT_OBJECT) {
        return mrt__obj_end(c, a, k, n, out);
    }
    if (n <= 1) {
        e = (double)a->n;
    } else if (k < n - 1) {
        e = k < a->nd ? (double)a->dim[k] : 1.0;
    } else {
        int j;
        e = 1.0;
        for (j = k; j < a->nd; j++) {
            e *= (double)a->dim[j];
        }
    }
    *out = mrt_scalar(c, e);
    return *out ? 0 : MRT_ERR;
}

static int logical_test(mrt_ctx *c, const mrt_val *v, int *t)
{
    mrt_int k;
    switch (v->cls) {
    case MRT_DOUBLE:
        if (v->cplx) {
            const double *z = mrt_cx(v);
            for (k = 0; k < v->n; k++) {
                if (z[2 * k] != z[2 * k] || z[2 * k + 1] != z[2 * k + 1]) {
                    return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
                }
            }
            *t = 1;
            for (k = 0; k < v->n; k++) {
                if (z[2 * k] == 0.0 && z[2 * k + 1] == 0.0) {
                    *t = 0;
                    break;
                }
            }
        } else {
            const double *x = mrt_re(v);
            for (k = 0; k < v->n; k++) {
                if (x[k] != x[k]) {
                    return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
                }
            }
            *t = 1;
            for (k = 0; k < v->n; k++) {
                if (x[k] == 0.0) {
                    *t = 0;
                    break;
                }
            }
        }
        return 0;
    case MRT_LOGICAL:
        *t = 1;
        for (k = 0; k < v->n; k++) {
            if (!mrt_lg(v)[k]) {
                *t = 0;
                break;
            }
        }
        return 0;
    case MRT_CHAR:
        *t = 1;
        for (k = 0; k < v->n; k++) {
            if (!mrt_ch(v)[k]) {
                *t = 0;
                break;
            }
        }
        return 0;
    default:
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to logical from %s is not possible.",
                         mrt_class_name(v));
    }
}

int mrt_g_cond(mrt_ctx *c, const mrt_val *v, int *t)
{
    *t = 0;
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL && v->cls != MRT_CHAR) {
        return logical_test(c, v, t);
    }
    if (v->n == 0) {
        return 0;
    }
    return logical_test(c, v, t);
}

int mrt_g_sccond(mrt_ctx *c, const mrt_val *v, int *t)
{
    *t = 0;
    if ((v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR) && v->n != 1) {
        return mrt_error(c, "MATLAB:nonLogicalConditional",
                         "Operands to the || and && operators must be convertible to logical scalar values.");
    }
    return logical_test(c, v, t);
}

int mrt_g_for_n(mrt_ctx *c, const mrt_val *r, mrt_int *n)
{
    int k;
    mrt_int cols = 1;
    (void)c;
    for (k = 1; k < r->nd; k++) {
        cols *= r->dim[k];
    }
    *n = cols;
    return 0;
}

int mrt_g_for_item(mrt_ctx *c, const mrt_val *r, mrt_int j, mrt_val **v)
{
    mrt_int m = r->dim[0];
    mrt_val *y;
    if (r->cls == MRT_DOUBLE && !r->cplx && m == 1) {
        *v = mrt_scalar(c, mrt_re(r)[j]);
        return *v ? 0 : MRT_ERR;
    }
    if (r->cls == MRT_STRUCT) {
        mrt_int d[2];
        mrt_int k;
        int f;
        d[0] = m;
        d[1] = 1;
        y = mrt_new_struct(c, 2, d, r->nf, (const char *const *)r->fn);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < m; k++) {
            for (f = 0; f < r->nf; f++) {
                mrt_val **dst = &((mrt_val **)y->data)[k * r->nf + f];
                mrt_free(*dst);
                *dst = mrt_ref(((mrt_val **)r->data)[(j * m + k) * r->nf + f]);
            }
        }
        *v = y;
        return 0;
    }
    y = mrt_new2(c, r->cls, r->cplx, m, 1);
    if (!y) {
        return MRT_ERR;
    }
    if (r->cls == MRT_CELL) {
        mrt_int k;
        for (k = 0; k < m; k++) {
            mrt_free(mrt_cells(y)[k]);
            mrt_cells(y)[k] = mrt_ref(mrt_cells(r)[j * m + k]);
        }
    } else if (r->cls == MRT_FUNC) {
        mrt_free(y);
        *v = mrt_copy(c, r);
        return *v ? 0 : MRT_ERR;
    } else {
        mrt__elcpy(y, 0, r, j * m, m);
    }
    *v = y;
    return 0;
}

int mrt_g_for_empty(mrt_ctx *c, const mrt_val *r, mrt_val **v)
{
    mrt_int d[2] = { 0, 0 };
    if (r->cls == MRT_STRUCT) {
        *v = mrt_new_struct(c, 2, d, r->nf, (const char *const *)r->fn);
    } else {
        /* an empty cell leaves [] (MATLAB) */
        *v = mrt_new(c, (r->cls == MRT_FUNC || r->cls == MRT_CELL) ? MRT_DOUBLE : r->cls, 0, 2, d);
    }
    return *v ? 0 : MRT_ERR;
}

static int is_text(const mrt_val *v)
{
    return v->cls == MRT_CHAR && (v->nd == 2 && (v->dim[0] == 1 || v->n == 0));
}

int mrt_g_switch_check(mrt_ctx *c, const mrt_val *x)
{
    if (is_text(x)) {
        return 0;
    }
    if ((x->cls == MRT_DOUBLE || x->cls == MRT_LOGICAL || x->cls == MRT_CHAR) && x->n == 1) {
        return 0;
    }
    return mrt_error(c, "MATLAB:badSwitchExpression",
                     "SWITCH expression must be a scalar or a character vector.");
}

static int case_one(mrt_ctx *c, const mrt_val *x, const mrt_val *cv, int *match)
{
    /* MATLAB: char against char compares the text; otherwise the values
       are compared as isequal does ('a' matches 97, a non-scalar case
       matches nothing) */
    mrt_int k;
    (void)c;
    *match = 0;
    if (is_text(x) && is_text(cv)) {
        *match = x->n == cv->n &&
                 (x->n == 0 || memcmp(mrt_ch(x), mrt_ch(cv), (size_t)x->n * sizeof(mrt_char)) == 0);
        return 0;
    }
    if ((cv->cls != MRT_DOUBLE && cv->cls != MRT_LOGICAL && cv->cls != MRT_CHAR) ||
        (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) || x->n != cv->n ||
        x->nd != cv->nd || cv->n == 0) {
        return 0;
    }
    for (k = 0; k < x->nd; k++) {
        if (x->dim[k] != cv->dim[k]) {
            return 0;
        }
    }
    for (k = 0; k < x->n; k++) {
        double xr = x->cplx ? mrt_cx(x)[2 * k] : mrt__getd(x, k), xi = x->cplx ? mrt_cx(x)[2 * k + 1] : 0.0;
        double cr = cv->cplx ? mrt_cx(cv)[2 * k] : mrt__getd(cv, k), ci = cv->cplx ? mrt_cx(cv)[2 * k + 1] : 0.0;
        if (!(xr == cr && xi == ci)) {
            return 0;
        }
    }
    *match = 1;
    return 0;
}

int mrt_g_case(mrt_ctx *c, const mrt_val *x, const mrt_val *cv, int *match)
{
    *match = 0;
    if (cv->cls == MRT_CELL) {
        mrt_int k;
        for (k = 0; k < cv->n; k++) {
            if (case_one(c, x, mrt_cells(cv)[k], match)) {
                return MRT_ERR;
            }
            if (*match) {
                return 0;
            }
        }
        return 0;
    }
    return case_one(c, x, cv, match);
}

/* ---- errors as values --------------------------------------------------------- */

static mrt_val *err_struct(mrt_ctx *c, const char *id, const char *msg)
{
    static const char *const names[4] = { "identifier", "message", "stack", "cause" };
    static const char *const snames[3] = { "file", "name", "line" };
    mrt_int one[2] = { 1, 1 }, z1[2] = { 0, 1 };
    mrt_val *s = mrt_new_struct(c, 2, one, 4, names), *v;
    if (!s) {
        return NULL;
    }
    v = mrt_str(c, id);
    if (!v || mrt_field_set(c, &s, "identifier", v)) {
        goto fail;
    }
    mrt_free(v);
    v = mrt_str(c, msg);
    if (!v || mrt_field_set(c, &s, "message", v)) {
        goto fail;
    }
    mrt_free(v);
    v = mrt_new_struct(c, 2, z1, 3, snames);
    if (!v || mrt_field_set(c, &s, "stack", v)) {
        goto fail;
    }
    mrt_free(v);
    v = mrt_new2(c, MRT_CELL, 0, 0, 0);
    if (!v || mrt_field_set(c, &s, "cause", v)) {
        goto fail;
    }
    mrt_free(v);
    return s;
fail:
    mrt_free(v);
    mrt_free(s);
    return NULL;
}

int mrt_g_catch(mrt_ctx *c, mrt_val **err)
{
    char id[sizeof(c->errid)], msg[sizeof(c->errmsg)];
    strcpy(id, c->errid);
    strcpy(msg, c->errmsg);
    mrt_clear_error(c);
    *err = err_struct(c, id, msg);
    return *err ? 0 : MRT_ERR;
}

/* ---- function handles ------------------------------------------------------- */

int mrt_g_fhandle(mrt_ctx *c, const char *name, mrt_fn fn, mrt_val **out)
{
    mrt_val *v = mrt_new_func(c, name);
    if (!v) {
        *out = NULL;
        return MRT_ERR;
    }
    if (fn) {
        ((mrt_fhandle *)v->data)->fn = fn;
    }
    *out = v;
    return 0;
}

int mrt_g_anon(mrt_ctx *c, const char *text, mrt_fn fn, int ncap, mrt_val *const *cap, mrt_val **out)
{
    mrt_val *v = mrt_new_func(c, text);
    mrt_fhandle *h;
    int k;
    *out = NULL;
    if (!v) {
        return MRT_ERR;
    }
    h = (mrt_fhandle *)v->data;
    h->fn = fn;
    h->anon = 1;
    if (ncap > 0) {
        h->cap = (mrt_val **)calloc((size_t)ncap, sizeof(mrt_val *));
        if (!h->cap) {
            mrt_free(v);
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        h->ncap = ncap;
        for (k = 0; k < ncap; k++) {
            /* a name that was not defined when the handle was made is
               resolved when it is called (as MATLAB does: an error then) */
            h->cap[k] = cap[k] ? mrt_ref(cap[k]) : NULL;
        }
    }
    *out = v;
    return 0;
}

/* the ':' of a subscript: one shared value that is never freed */
static mrt_char g_colon_ch[1] = { ':' };
static mrt_val g_colon = { -1, MRT_CHAR, 0, 2, 1, { 1, 1, 1, 1, 1, 1, 1, 1 }, g_colon_ch, 0, 0, NULL, 0 };

int mrt_g_paren(mrt_ctx *c, const mrt_val *a, int nout, mrt_val **out, int ns, mrt_val *const *s)
{
    if (a->cls == MRT_FUNC) {
        int k;
        for (k = 0; k < ns; k++) {
            if (s[k] == &g_colon) {
                /* f(:) of a function handle (MATLAB) */
                return mrt_error(c, "mrt:colonInput", "Input arguments to function include colon operator. "
                                 "To input the colon character, use ':' instead.");
            }
        }
        return mrt_feval(c, a, nout, out, ns, s);
    }
    if (nout > 1) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    return mrt_index_paren(c, a, ns, s, out);
}

static mrt_fn find_fn(mrt_ctx *c, const char *name)
{
    mrt_fn f = NULL;
    if (c->ufind) {
        f = c->ufind(name);
    }
    if (!f) {
        f = mrt_lookup(name);
    }
    return f;
}

static int g_bi(mrt_ctx *c, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in);

int mrt_g_bi(mrt_ctx *c, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_fn sv = c->bi_cur;
    int rc;
    c->bi_cur = fn;
    if (mrt__fprof_on && !mrt__fprof_depth && fn != mrt_bi_feval) {
        /* per-function timing: this builtin's own time (feval is not
           timed: what it calls is) */
        double t0, cb = mrt__fprof_cb;
        mrt__fprof_cb = 0.0;
        mrt__fprof_depth = 1;
        t0 = mrt__fprof_now();
        rc = g_bi(c, fn, nout, out, nin, in);
        mrt__fprof_add(fn, mrt__fprof_now() - t0 - mrt__fprof_cb);
        mrt__fprof_depth = 0;
        mrt__fprof_cb = cb;
    } else {
        rc = g_bi(c, fn, nout, out, nin, in);
    }
    c->bi_cur = sv;
    return rc;
}

static int g_bi(mrt_ctx *c, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int k;
    if (fn == mrt_bi_feval && nin >= 1 && in[0]->cls == MRT_FUNC) {
        /* feval(handle, ...): feval takes objects, single and integer
           arguments as they are, so this is mrt_bi_feval without the
           argument scans */
        return mrt_feval(c, in[0], nout, out, nin - 1, in + 1);
    }
    for (k = 0; k < nin; k++) {
        if (in[k]->cls == MRT_OBJECT) {
            const char *name = mrt__builtin_of(fn);
            if (name) {
                return mrt__obj_method(c, name, fn, nout, out, nin, in);
            }
            break;
        }
    }
    if (mrt__has_xnum(nin, in) && mrt__builtin_of(fn)) {
        return mrt__num_call(c, mrt__builtin_of(fn), fn, nout, out, nin, in);
    }
    return fn(c, nout, out, nin, in);
}

/* int64(<literal>) / uint64(<literal>): the decimal digits read exactly,
   saturating */
mrt_val *mrt_g_int64_lit(mrt_ctx *c, const char *digits, int neg, int uns)
{
    uint64_t u = 0;
    int sat = 0;
    mrt_int d[2] = { 1, 1 };
    mrt_val *y = mrt_new(c, uns ? MRT_UINT64 : MRT_INT64, 0, 2, d);
    if (!y) {
        return NULL;
    }
    for (; *digits; digits++) {
        unsigned dg = (unsigned)(*digits - '0');
        if (u > (UINT64_MAX - dg) / 10u) {
            sat = 1;
            break;
        }
        u = u * 10u + dg;
    }
    if (uns) {
        ((uint64_t *)y->data)[0] = neg ? 0 : sat ? UINT64_MAX : u;
    } else if (neg) {
        ((int64_t *)y->data)[0] = (sat || u >= (uint64_t)INT64_MAX + 1u) ? INT64_MIN : -(int64_t)u;
    } else {
        ((int64_t *)y->data)[0] = (sat || u > (uint64_t)INT64_MAX) ? INT64_MAX : (int64_t)u;
    }
    return y;
}

int mrt_g_callname(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_fn fn = find_fn(c, name);
    int k;
    if (!fn) {
        return mrt_g_undefined(c, name);
    }
    for (k = 0; k < nout; k++) {
        out[k] = NULL;
    }
    if (mrt__has_xnum(nin, in) && mrt__builtin_of(fn)) {
        return mrt__num_call(c, mrt__builtin_of(fn), fn, nout, out, nin, in);
    }
    return fn(c, nout, out, nin, in);
}

int mrt_g_feval(mrt_ctx *c, const mrt_val *f, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    if (f->cls == MRT_FUNC) {
        return mrt_feval(c, f, nout, out, nin, in);
    }
    if (is_text(f)) {
        char name[128];
        mrt_fn fn;
        int k;
        if (mrt_get_string(c, f, name, sizeof name)) {
            return MRT_ERR;
        }
        fn = find_fn(c, name);
        if (!fn) {
            return mrt_error(c, "MATLAB:UndefinedFunction", "Unrecognized function or variable '%s'.", name);
        }
        for (k = 0; k < nout; k++) {
            out[k] = NULL;
        }
        {
            mrt_fn sv = c->bi_cur;
            int rc;
            c->bi_cur = fn;
            rc = fn(c, nout, out, nin, in);
            c->bi_cur = sv;
            return rc;
        }
    }
    return mrt_error(c, "MATLAB:feval:argMustBeStringOrHandle",
                     "Argument must contain a character vector or function handle.");
}

/* ---- output ------------------------------------------------------------------- */

void mrt_g_print(mrt_ctx *c, int fid, const char *s, size_t n)
{
    if (c->out_cb) {
        c->out_cb(c, fid, s, n);
    } else {
        fwrite(s, 1, n, fid == 2 ? stderr : stdout);
    }
}

/* UTF-16 text of a char value to UTF-8 */
static void put_utf8(mrt__sbuf *b, mrt_char ch)
{
    if (ch < 0x80) {
        mrt__sb_putc(b, ch);
    } else if (ch < 0x800) {
        mrt__sb_putc(b, (mrt_char)(0xC0 | (ch >> 6)));
        mrt__sb_putc(b, (mrt_char)(0x80 | (ch & 0x3F)));
    } else {
        mrt__sb_putc(b, (mrt_char)(0xE0 | (ch >> 12)));
        mrt__sb_putc(b, (mrt_char)(0x80 | ((ch >> 6) & 0x3F)));
        mrt__sb_putc(b, (mrt_char)(0x80 | (ch & 0x3F)));
    }
}

static void print_sbuf(mrt_ctx *c, int fid, mrt__sbuf *b)
{
    size_t k;
    char *s = (char *)malloc(b->n * 3 + 1);
    size_t m = 0;
    if (!s) {
        return;
    }
    for (k = 0; k < b->n; k++) {
        mrt_char ch = b->s[k];
        if (ch < 0x80) {
            s[m++] = (char)ch;
        } else {
            mrt__sbuf t;
            size_t j;
            memset(&t, 0, sizeof t);
            put_utf8(&t, ch);
            for (j = 0; j < t.n; j++) {
                s[m++] = (char)t.s[j];
            }
            mrt__sb_free(&t);
        }
    }
    mrt_g_print(c, fid, s, m);
    free(s);
}

mrt_val *mrt_g_chars(mrt_ctx *c, const mrt_char *s, mrt_int n)
{
    mrt_val *v = n ? mrt_new2(c, MRT_CHAR, 0, 1, n) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
    if (v && n) {
        memcpy(mrt_ch(v), s, (size_t)n * sizeof(mrt_char));
    }
    return v;
}

/* value as text lines (the body of disp; approximate 'format short') */
static int value_text(mrt_ctx *c, const mrt_val *v, mrt__sbuf *b)
{
    mrt_int i, j, m, n;
    if (v->cls == MRT_CHAR) {
        m = v->dim[0];
        n = m ? v->n / m : 0;
        for (i = 0; i < m; i++) {
            for (j = 0; j < n; j++) {
                mrt__sb_putc(b, mrt_ch(v)[i + j * m]);
            }
            mrt__sb_putc(b, '\n');
        }
        return 0;
    }
    if (v->cls == MRT_DOUBLE || v->cls == MRT_LOGICAL) {
        mrt_val *in[1], *o[1] = { NULL };
        in[0] = (mrt_val *)v;
        if (v->n == 0) {
            return 0;
        }
        if (v->nd > 2) {
            return mrt_error(c, "mrt:notImplemented", "Display of N-D arrays is not implemented yet.");
        }
        if (mrt_call(c, "num2str", 1, o, 1, in)) {
            return MRT_ERR;
        }
        m = o[0]->dim[0];
        n = m ? o[0]->n / m : 0;
        for (i = 0; i < m; i++) {
            mrt__sb_puts(b, "    ");
            for (j = 0; j < n; j++) {
                mrt__sb_putc(b, mrt_ch(o[0])[i + j * m]);
            }
            mrt__sb_putc(b, '\n');
        }
        mrt_free(o[0]);
        return 0;
    }
    if (v->cls == MRT_FUNC) {
        const mrt_fhandle *h = (const mrt_fhandle *)v->data;
        mrt__sb_puts(b, "    ");
        if (!h->anon) {
            mrt__sb_putc(b, '@');
        }
        mrt__sb_puts(b, h->name ? h->name : "");
        mrt__sb_putc(b, '\n');
        return 0;
    }
    if (v->cls == MRT_STRUCT && v->n == 1) {
        int f;
        for (f = 0; f < v->nf; f++) {
            const mrt_val *x = ((mrt_val **)v->data)[f];
            char sz[64];
            mrt__sb_puts(b, "    ");
            mrt__sb_puts(b, v->fn[f]);
            mrt__sb_puts(b, ": ");
            if ((x->cls == MRT_DOUBLE || x->cls == MRT_LOGICAL) && x->n == 1 && !x->cplx) {
                mrt__fmt_double(b, "%.5g", mrt__getd(x, 0));
            } else if (is_text(x)) {
                mrt_int k;
                mrt__sb_putc(b, '\'');
                for (k = 0; k < x->n; k++) {
                    mrt__sb_putc(b, mrt_ch(x)[k]);
                }
                mrt__sb_putc(b, '\'');
            } else {
                mrt__size_str(sz, sizeof sz, x->nd, x->dim);
                mrt__sb_putc(b, '[');
                mrt__sb_puts(b, sz);
                mrt__sb_putc(b, ' ');
                mrt__sb_puts(b, mrt_class_name(x));
                mrt__sb_putc(b, ']');
            }
            mrt__sb_putc(b, '\n');
        }
        return 0;
    }
    {
        char sz[64];
        mrt__size_str(sz, sizeof sz, v->nd, v->dim);
        mrt__sb_puts(b, "  ");
        mrt__sb_puts(b, sz);
        mrt__sb_putc(b, ' ');
        mrt__sb_puts(b, mrt_class_name(v));
        mrt__sb_puts(b, v->cls == MRT_CELL ? " array\n" : " array\n");
    }
    return 0;
}

int mrt_g_display(mrt_ctx *c, const char *name, const mrt_val *v)
{
    mrt__sbuf b;
    memset(&b, 0, sizeof b);
    mrt__sb_puts(&b, name);
    if (v->n == 0 && (v->cls == MRT_DOUBLE || v->cls == MRT_CHAR || v->cls == MRT_LOGICAL)) {
        mrt__sb_puts(&b, " =\n\n     []\n\n");
    } else {
        mrt__sb_puts(&b, " =\n\n");
        if (value_text(c, v, &b)) {
            mrt__sb_free(&b);
            return MRT_ERR;
        }
        mrt__sb_putc(&b, '\n');
    }
    print_sbuf(c, 1, &b);
    mrt__sb_free(&b);
    return 0;
}

int mrt_bi_disp(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt__sbuf b;
    MRT_ARGS(1, 1, 0);
    memset(&b, 0, sizeof b);
    if (value_text(c, in[0], &b)) {
        mrt__sb_free(&b);
        return MRT_ERR;
    }
    print_sbuf(c, 1, &b);
    mrt__sb_free(&b);
    return 0;
}

int mrt_bi_display(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 2, 0);
    return mrt_g_display(c, "ans", in[0]);
}

int mrt_bi_fprintf(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt__sbuf b;
    int fid = 1, first = 0;
    MRT_ARGS(1, -1, 1);
    if (in[0]->cls == MRT_DOUBLE && in[0]->n == 1 && !in[0]->cplx && nin >= 2) {
        double f = mrt_re(in[0])[0];
        if (f != 1.0 && f != 2.0) {
            return mrt_error(c, "mrt:notImplemented", "fprintf to files is not supported; use fid 1 or 2.");
        }
        fid = (int)f;
        first = 1;
    }
    memset(&b, 0, sizeof b);
    if (mrt__sprintf(c, in[first], nin - first - 1, in + first + 1, &b)) {
        mrt__sb_free(&b);
        return MRT_ERR;
    }
    print_sbuf(c, fid, &b);
    if (nout >= 1) {
        size_t n = b.n;
        mrt__sb_free(&b);
        return mrt__ret(out, mrt_scalar(c, (double)n));
    }
    mrt__sb_free(&b);
    return 0;
}

/* ---- error / warning ----------------------------------------------------------- */

static int is_ident(const mrt_val *v)
{
    mrt_int k;
    int colon = 0, start = 1;
    if (!is_text(v) || v->n == 0) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        if (ch == ':') {
            if (start) {
                return 0;
            }
            colon = 1;
            start = 1;
            continue;
        }
        if (start) {
            if (!((ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z'))) {
                return 0;
            }
            start = 0;
            continue;
        }
        if (!((ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9') || ch == '_' ||
              ch == '-')) {
            return 0;
        }
    }
    return colon && !start;
}

static void sbuf_to_ascii(const mrt__sbuf *b, char *dst, size_t size)
{
    size_t k, m = 0;
    for (k = 0; k < b->n && m + 1 < size; k++) {
        mrt_char ch = b->s[k];
        dst[m++] = (char)(ch < 256 ? ch : '?');
    }
    dst[m] = '\0';
}

static void val_to_ascii(const mrt_val *v, char *dst, size_t size)
{
    mrt_int k;
    size_t m = 0;
    for (k = 0; k < v->n && m + 1 < size; k++) {
        mrt_char ch = mrt_ch(v)[k];
        dst[m++] = (char)(ch < 256 ? ch : '?');
    }
    dst[m] = '\0';
}

/* message and identifier of error / warning / assert / MException
   arguments: (msg), (fmt, args...), (id, fmt, args...) */
static int message_args(mrt_ctx *c, int nin, mrt_val *const *in, int id_needs_fmt, char *id, size_t idsize,
                        char *msg, size_t msgsize)
{
    int first = 0;
    id[0] = '\0';
    msg[0] = '\0';
    if (nin == 0) {
        return 0;
    }
    if (nin >= 2 && is_ident(in[0]) && (id_needs_fmt || is_text(in[1]))) {
        val_to_ascii(in[0], id, idsize);
        first = 1;
    }
    if (!is_text(in[first]) && !(in[first]->cls == MRT_CHAR && in[first]->n == 0)) {
        return mrt_error(c, "MATLAB:error:invalidInput", "The message must be a character vector.");
    }
    if (nin - first == 1 && first == 0) {
        val_to_ascii(in[0], msg, msgsize);
        return 0;
    }
    {
        mrt__sbuf b;
        memset(&b, 0, sizeof b);
        if (mrt__sprintf(c, in[first], nin - first - 1, in + first + 1, &b)) {
            mrt__sb_free(&b);
            return MRT_ERR;
        }
        sbuf_to_ascii(&b, msg, msgsize);
        mrt__sb_free(&b);
    }
    return 0;
}

static int struct_text_field(const mrt_val *s, const char *name, char *dst, size_t size)
{
    int f = mrt__field_index(s, name);
    dst[0] = '\0';
    if (f < 0 || s->n < 1) {
        return 0;
    }
    if (((mrt_val **)s->data)[f]->cls == MRT_CHAR) {
        val_to_ascii(((mrt_val **)s->data)[f], dst, size);
    }
    return 1;
}

/* text of the form comp:comp[:comp...], each component a letter followed
   by letters, digits, '_' or '-' (a message identifier) */
static int looks_like_id(const mrt_val *v)
{
    mrt_int k;
    int ncomp = 0, start = 1;
    if (v->n == 0) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        int alpha = (ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z');
        int other = (ch >= '0' && ch <= '9') || ch == '_' || ch == '-';
        if (start) {
            if (!alpha) {
                return 0;
            }
            start = 0;
            ncomp++;
        } else if (ch == ':') {
            start = 1;
        } else if (!alpha && !other) {
            return 0;
        }
    }
    return !start && ncomp >= 2;
}

int mrt_bi_error(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char id[sizeof(c->errid)], msg[sizeof(c->errmsg)];
    MRT_ARGS(1, -1, 0);
    if (in[0]->cls == MRT_STRUCT) {
        if (in[0]->n == 0) {
            return 0;
        }
        struct_text_field(in[0], "identifier", id, sizeof id);
        struct_text_field(in[0], "message", msg, sizeof msg);
        if (!msg[0]) {
            return 0;
        }
        return mrt_error(c, id, "%s", msg);
    }
    if (nin == 1 && is_text(in[0]) && looks_like_id(in[0])) {
        return mrt_error(c, "MATLAB:error:missingMessageArgument",
                         "If you specify a message identifier argument, you must specify the message text argument.");
    }
    if (message_args(c, nin, in, 1, id, sizeof id, msg, sizeof msg)) {
        return MRT_ERR;
    }
    if (!msg[0] && nin == 1) {
        return 0;
    }
    return mrt_error(c, id, "%s", msg);
}

static int warn_state_struct(mrt_ctx *c, const char *id, mrt_val **out)
{
    static const char *const names[2] = { "identifier", "state" };
    mrt_int one[2] = { 1, 1 };
    mrt_val *s = mrt_new_struct(c, 2, one, 2, names), *v;
    int on;
    if (!s) {
        return MRT_ERR;
    }
    if (strcmp(id, "all") == 0) {
        on = !c->warn_all_off;
    } else {
        on = mrt__warning_enabled(c, id);
    }
    v = mrt_str(c, id);
    if (!v || mrt_field_set(c, &s, "identifier", v)) {
        mrt_free(v);
        mrt_free(s);
        return MRT_ERR;
    }
    mrt_free(v);
    v = mrt_str(c, on ? "on" : "off");
    if (!v || mrt_field_set(c, &s, "state", v)) {
        mrt_free(v);
        mrt_free(s);
        return MRT_ERR;
    }
    mrt_free(v);
    *out = s;
    return 0;
}

static void warn_list_remove(mrt_ctx *c, const char *id)
{
    int k;
    for (k = 0; k < c->nwarn_off; k++) {
        if (strcmp(c->warn_off[k], id) == 0) {
            memmove(c->warn_off[k], c->warn_off[k + 1], (size_t)(c->nwarn_off - k - 1) * sizeof(c->warn_off[0]));
            c->nwarn_off--;
            return;
        }
    }
}

static void warn_list_add(mrt_ctx *c, const char *id)
{
    warn_list_remove(c, id);
    if (c->nwarn_off < (int)(sizeof(c->warn_off) / sizeof(c->warn_off[0])) && strlen(id) < sizeof(c->warn_off[0])) {
        strcpy(c->warn_off[c->nwarn_off++], id);
    }
}

/* warning('on'|'off', id) */
static void warn_set(mrt_ctx *c, int on, const char *id)
{
    if (strcmp(id, "all") == 0) {
        c->warn_all_off = !on;
        c->nwarn_off = 0;
        return;
    }
    /* the list holds exceptions to the 'all' state */
    if (on == !c->warn_all_off) {
        warn_list_remove(c, id);
    } else {
        warn_list_add(c, id);
    }
}

int mrt_bi_warning(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char id[sizeof(c->warnid)], msg[sizeof(c->warnmsg)];
    MRT_ARGS(0, -1, 1);
    if (nin == 0) {
        return nout >= 1 ? warn_state_struct(c, "all", out) : 0;
    }
    if (in[0]->cls == MRT_STRUCT) {
        mrt_int k;
        int fi = mrt__field_index(in[0], "identifier"), fs = mrt__field_index(in[0], "state");
        if (fi < 0 || fs < 0) {
            if (mrt__field_index(in[0], "message") >= 0) {
                struct_text_field(in[0], "identifier", id, sizeof id);
                struct_text_field(in[0], "message", msg, sizeof msg);
                if (msg[0]) {
                    mrt_warning(c, id, "%s", msg);
                }
                return 0;
            }
            return mrt_error(c, "MATLAB:warning:invalidInput", "Invalid warning state structure.");
        }
        for (k = 0; k < in[0]->n; k++) {
            const mrt_val *vi = ((mrt_val **)in[0]->data)[k * in[0]->nf + fi];
            const mrt_val *vs = ((mrt_val **)in[0]->data)[k * in[0]->nf + fs];
            if (vi->cls == MRT_CHAR && vs->cls == MRT_CHAR) {
                val_to_ascii(vi, id, sizeof id);
                if (mrt_is_string(vs, "on") || mrt_is_string(vs, "off")) {
                    warn_set(c, mrt_is_string(vs, "on"), id);
                }
            }
        }
        return 0;
    }
    if (is_text(in[0]) && (mrt_is_string(in[0], "on") || mrt_is_string(in[0], "off") ||
                           mrt_is_string(in[0], "query"))) {
        const char *which = "all";
        int on = mrt_is_string(in[0], "on");
        if (nin >= 2) {
            if (!is_text(in[1])) {
                return mrt_error(c, "MATLAB:warning:invalidInput", "The message identifier must be a character vector.");
            }
            val_to_ascii(in[1], id, sizeof id);
            which = id;
        }
        if (nout >= 1 && warn_state_struct(c, which, out)) {
            return MRT_ERR;
        }
        if (mrt_is_string(in[0], "query")) {
            if (nout < 1) {
                /* query without an output prints the state; nothing to do */
            }
            return 0;
        }
        if (strcmp(which, "backtrace") == 0 || strcmp(which, "verbose") == 0) {
            return 0;
        }
        warn_set(c, on, which);
        return 0;
    }
    if (message_args(c, nin, in, 1, id, sizeof id, msg, sizeof msg)) {
        return MRT_ERR;
    }
    if (msg[0]) {
        mrt_warning(c, id, "%s", msg);
    }
    return 0;
}

int mrt_bi_lastwarn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char msg[sizeof(c->warnmsg)], id[sizeof(c->warnid)];
    MRT_ARGS(0, 2, 2);
    strcpy(msg, c->warnmsg);
    strcpy(id, c->warnid);
    if (nin >= 1) {
        if (!is_text(in[0]) && in[0]->n != 0) {
            return mrt_error(c, "MATLAB:lastwarn:invalidInput", "The message must be a character vector.");
        }
        val_to_ascii(in[0], c->warnmsg, sizeof c->warnmsg);
        c->warnid[0] = '\0';
        if (nin == 2) {
            val_to_ascii(in[1], c->warnid, sizeof c->warnid);
        }
    }
    if (nout >= 1 || nin == 0) {
        out[0] = msg[0] ? mrt_str(c, msg) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
        if (!out[0]) {
            return MRT_ERR;
        }
    }
    if (nout >= 2) {
        out[1] = id[0] ? mrt_str(c, id) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
        if (!out[1]) {
            return MRT_ERR;
        }
    }
    return 0;
}

int mrt_bi_assert(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char id[sizeof(c->errid)], msg[sizeof(c->errmsg)];
    int t;
    mrt_int k;
    const mrt_val *v;
    MRT_ARGS(1, -1, 0);
    v = in[0];
    if (v->cls != MRT_DOUBLE && v->cls != MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:assertion:LogicalScalar", "Assertion condition must be a logical scalar.");
    }
    t = 1;
    for (k = 0; k < v->n; k++) {
        double x = v->cplx ? mrt_cx(v)[2 * k] : mrt__getd(v, k);
        if (x == 0.0) {
            t = 0;
            break;
        }
    }
    if (v->n == 0) {
        t = 0;
    }
    if (t) {
        return 0;
    }
    if (nin == 1) {
        return mrt_error(c, "MATLAB:assertion:failed", "Assertion failed.");
    }
    if (message_args(c, nin - 1, in + 1, 1, id, sizeof id, msg, sizeof msg)) {
        return MRT_ERR;
    }
    return mrt_error(c, id, "%s", msg);
}

int mrt_bi_MException(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char id[sizeof(c->errid)], msg[sizeof(c->errmsg)];
    mrt__sbuf b;
    MRT_ARGS(2, -1, 1);
    if (!is_text(in[0]) && in[0]->n != 0) {
        return mrt_error(c, "MATLAB:MException:invalidIdentifier", "The identifier must be a character vector.");
    }
    val_to_ascii(in[0], id, sizeof id);
    memset(&b, 0, sizeof b);
    if (mrt__sprintf(c, in[1], nin - 2, in + 2, &b)) {
        mrt__sb_free(&b);
        return MRT_ERR;
    }
    sbuf_to_ascii(&b, msg, sizeof msg);
    mrt__sb_free(&b);
    return mrt__ret(out, err_struct(c, id, msg));
}

static int throw_struct(mrt_ctx *c, const mrt_val *s)
{
    char id[sizeof(c->errid)], msg[sizeof(c->errmsg)];
    if (s->cls != MRT_STRUCT || s->n != 1 || !struct_text_field(s, "message", msg, sizeof msg)) {
        return mrt_error(c, "MATLAB:rethrow:invalidInput", "Input must be an MException object.");
    }
    struct_text_field(s, "identifier", id, sizeof id);
    return mrt_error(c, id, "%s", msg);
}

int mrt_bi_rethrow(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 0);
    return throw_struct(c, in[0]);
}

int mrt_bi_throw(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 0);
    return throw_struct(c, in[0]);
}

int mrt_bi_getReport(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char msg[sizeof(c->errmsg)];
    MRT_ARGS(1, -1, 1);
    if (in[0]->cls != MRT_STRUCT || !struct_text_field(in[0], "message", msg, sizeof msg)) {
        return mrt_error(c, "MATLAB:getReport:invalidInput", "Input must be an MException object.");
    }
    return mrt__ret(out, msg[0] ? mrt_str(c, msg) : mrt_new2(c, MRT_CHAR, 0, 0, 0));
}

/* ---- feval / handles ------------------------------------------------------------ */

int mrt_bi_feval(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, -1, -1);
    return mrt_g_feval(c, in[0], nout, out, nin - 1, in + 1);
}

int mrt_bi_func2str(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_fhandle *h;
    MRT_ARGS(1, 1, 1);
    if (in[0]->cls != MRT_FUNC) {
        return mrt_error(c, "MATLAB:func2str:InputArgMustBeFunctionHandle",
                         "Input must be a function handle.");
    }
    h = (const mrt_fhandle *)in[0]->data;
    return mrt__ret(out, mrt_str(c, h->name ? h->name : ""));
}

int mrt_bi_str2func(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char name[128];
    mrt_val *v;
    MRT_ARGS(1, 2, 1);
    if (!is_text(in[0]) || in[0]->n == 0) {
        return mrt_error(c, "MATLAB:str2func:InvalidInput",
                         "Input must be a character vector or string scalar.");
    }
    if (mrt_ch(in[0])[0] == '@') {
        return mrt_error(c, "mrt:notImplemented",
                         "str2func of anonymous function text is not supported in converted code.");
    }
    if (mrt_get_string(c, in[0], name, sizeof name)) {
        return MRT_ERR;
    }
    v = mrt_new_func(c, name);
    if (v) {
        ((mrt_fhandle *)v->data)->fn = find_fn(c, name);
    }
    return mrt__ret(out, v);
}

/* ---- typed code ------------------------------------------------------------- */

int mrt_g_unbox_d(mrt_ctx *c, const mrt_val *v, double *x)
{
    if (v && v->cls == MRT_DOUBLE && !v->cplx && v->n == 1) {
        *x = ((const double *)v->data)[0];
        return 0;
    }
    return mrt_error(c, "mrt:internal", "Internal error of the converted code: a double scalar was expected.");
}

int mrt_g_unbox_b(mrt_ctx *c, const mrt_val *v, int *b)
{
    if (v && v->cls == MRT_LOGICAL && v->n == 1) {
        *b = mrt_lg(v)[0] != 0;
        return 0;
    }
    return mrt_error(c, "mrt:internal", "Internal error of the converted code: a logical scalar was expected.");
}

int mrt_g_query_slow(mrt_ctx *c, int q, const mrt_val *a, double k, double *x)
{
    static const mrt_fn fns[5] = { mrt_bi_numel, mrt_bi_length, mrt_bi_ndims, mrt_bi_isempty, mrt_bi_size };
    mrt_val *in[2], *y = NULL;
    int nin = 1, rc, b = 0;
    in[0] = (mrt_val *)a;
    in[1] = NULL;
    if (q == 4) {
        in[1] = mrt_scalar(c, k);
        if (!in[1]) {
            return MRT_ERR;
        }
        nin = 2;
    }
    rc = mrt_g_bi(c, fns[q], 1, &y, nin, in);
    mrt_free(in[1]);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    if (!y) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    if (q == 3) {
        rc = mrt_g_unbox_b(c, y, &b);
        *x = b;
    } else {
        rc = mrt_g_unbox_d(c, y, x);
    }
    mrt_free(y);
    return rc;
}

int mrt_g_nanlog(mrt_ctx *c)
{
    return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
}

static int get_slow(mrt_ctx *c, const mrt_val *a, int ns, const double *k, double *x)
{
    mrt_val *s[3] = { NULL, NULL, NULL }, *y = NULL;
    int j, rc;
    for (j = 0; j < ns; j++) {
        s[j] = mrt_scalar(c, k[j]);
        if (!s[j]) {
            mrt_free(s[0]);
            mrt_free(s[1]);
            return MRT_ERR;
        }
    }
    rc = mrt_g_paren(c, a, 1, &y, ns, s);
    for (j = 0; j < ns; j++) {
        mrt_free(s[j]);
    }
    if (rc) {
        return MRT_ERR;
    }
    rc = mrt_g_unbox_d(c, y, x);
    mrt_free(y);
    return rc;
}

int mrt_g_get1_slow(mrt_ctx *c, const mrt_val *a, double k, double *x)
{
    return get_slow(c, a, 1, &k, x);
}

int mrt_g_get2_slow(mrt_ctx *c, const mrt_val *a, double i, double j, double *x)
{
    double k[2];
    k[0] = i;
    k[1] = j;
    return get_slow(c, a, 2, k, x);
}

int mrt_g_get3_slow(mrt_ctx *c, const mrt_val *a, double i, double j, double k, double *x)
{
    double q[3];
    q[0] = i;
    q[1] = j;
    q[2] = k;
    return get_slow(c, a, 3, q, x);
}

static int getz_slow(mrt_ctx *c, const mrt_val *a, int ns, const double *k, mrt_z *x)
{
    mrt_val *s[2] = { NULL, NULL }, *y = NULL;
    int j, rc;
    for (j = 0; j < ns; j++) {
        s[j] = mrt_scalar(c, k[j]);
        if (!s[j]) {
            mrt_free(s[0]);
            return MRT_ERR;
        }
    }
    rc = mrt_g_paren(c, a, 1, &y, ns, s);
    for (j = 0; j < ns; j++) {
        mrt_free(s[j]);
    }
    if (rc) {
        return MRT_ERR;
    }
    if (y->cls == MRT_DOUBLE && y->n == 1 && y->cplx) {
        *x = mrt_gz(mrt_cx(y)[0], mrt_cx(y)[1]);
    } else {
        rc = mrt_g_unbox_d(c, y, &x->re);
        x->im = 0.0;
    }
    mrt_free(y);
    return rc;
}

int mrt_g_get1z_slow(mrt_ctx *c, const mrt_val *a, double k, mrt_z *x)
{
    return getz_slow(c, a, 1, &k, x);
}

int mrt_g_get2z_slow(mrt_ctx *c, const mrt_val *a, double i, double j, mrt_z *x)
{
    double k[2];
    k[0] = i;
    k[1] = j;
    return getz_slow(c, a, 2, k, x);
}

int mrt_g_setz_at(mrt_ctx *c, mrt_val **a, mrt_int p, mrt_z x)
{
    double *q;
    if (!(*a)->cplx) {
        if (x.im == 0.0) {
            ((double *)(*a)->data)[p] = x.re;
            return 0;
        }
        if (mrt_to_complex(c, a)) {
            return MRT_ERR;
        }
    }
    q = (double *)(*a)->data + 2 * p;
    q[0] = x.re;
    q[1] = x.im == 0.0 ? 0.0 : x.im;
    return x.im == 0.0 ? mrt_clean_complex(c, a) : 0;
}

int mrt_g_setz_slow(mrt_ctx *c, mrt_val **a, int ns, double i, double j, mrt_z x)
{
    mrt_val *s[2] = { NULL, NULL }, *b;
    mrt_level lv;
    int t, rc;
    double k[2];
    if (x.im == 0.0) {
        return ns == 1 ? mrt_g_set1_slow(c, a, i, x.re) : mrt_g_set2_slow(c, a, i, j, x.re);
    }
    if (*a && (*a)->refs != 1 && (*a)->cls == MRT_DOUBLE) {
        /* a shared double array, the element within its bounds: copied (as
           the assignment would copy it), then set in place */
        mrt_val *v = *a;
        mrt_int p = -1;
        if (ns == 1) {
            if (i >= 1.0 && i <= (double)v->n && i == floor(i)) {
                p = (mrt_int)i - 1;
            }
        } else {
            mrt_int d0 = v->dim[0], d1 = v->n / (d0 > 0 ? d0 : 1);
            if (i >= 1.0 && j >= 1.0 && i <= (double)d0 && j <= (double)d1 && i == floor(i) && j == floor(j)) {
                p = ((mrt_int)i - 1) + ((mrt_int)j - 1) * d0;
            }
        }
        if (p >= 0) {
            if (mrt_unshare(c, a)) {
                return MRT_ERR;
            }
            return mrt_g_setz_at(c, a, p, x);
        }
    }
    if (!*a) {
        *a = mrt_empty();
    }
    b = mrt_cscalar(c, x.re, x.im);
    if (!b) {
        return MRT_ERR;
    }
    k[0] = i;
    k[1] = j;
    for (t = 0; t < ns; t++) {
        s[t] = mrt_scalar(c, k[t]);
        if (!s[t]) {
            mrt_free(s[0]);
            mrt_free(b);
            return MRT_ERR;
        }
    }
    lv.kind = MRT_LV_PAREN;
    lv.ns = ns;
    lv.s = s;
    lv.field = NULL;
    rc = mrt_subsasgn_chain(c, a, 1, &lv, b);
    for (t = 0; t < ns; t++) {
        mrt_free(s[t]);
    }
    mrt_free(b);
    return rc;
}

static int set_slow(mrt_ctx *c, mrt_val **a, int ns, const double *k, double x)
{
    mrt_val *s[3] = { NULL, NULL, NULL }, *b, *v = *a;
    mrt_level lv;
    int j, rc;
    if (ns == 1 && k[0] == 1.0 &&
        (!v || (v->n == 0 && v->cls == MRT_DOUBLE && !v->cplx && v->nd == 2 && v->dim[0] <= 1 && v->dim[1] == 0))) {
        /* y(1) = x of an undefined y, [] or a 1-by-0 */
        mrt_val *w = mrt_new2(c, MRT_DOUBLE, 0, 1, 1);
        if (!w) {
            return MRT_ERR;
        }
        ((double *)w->data)[0] = x;
        mrt_free(v);
        *a = w;
        return 0;
    }
    if (ns == 1 && v && v->refs == 1 && v->cls == MRT_DOUBLE && !v->cplx && v->nd == 2 && k[0] == (double)v->n + 1.0 &&
        (v->dim[0] == 1 || v->dim[1] == 1)) {
        /* y(end + 1) = x of a row, a column, [] or a 1-by-0: the block
           grows in place (by half again when full) */
        mrt_int n = v->n, d[2];
        d[0] = v->dim[0] != 1 ? n + 1 : 1;
        d[1] = v->dim[0] != 1 ? 1 : n + 1;
        if (mrt__grow_lin(a, 2, d) == 0) {
            ((double *)(*a)->data)[n] = x;
            return 0;
        }
    }
    if (v && v->refs != 1 && v->cls == MRT_DOUBLE && !v->cplx) {
        /* a shared real double array, the element within its bounds: copied
           (as the assignment would copy it), then set in place */
        mrt_int p = -1;
        if (ns == 1) {
            if (k[0] >= 1.0 && k[0] <= (double)v->n && k[0] == floor(k[0])) {
                p = (mrt_int)k[0] - 1;
            }
        } else {
            mrt_int d0 = v->dim[0], d1 = ns == 2 ? v->n / (d0 > 0 ? d0 : 1) : v->dim[1];
            mrt_int d2 = ns == 3 ? v->n / (d0 * d1 > 0 ? d0 * d1 : 1) : 1;
            double k2 = ns == 3 ? k[2] : 1.0;
            if (k[0] >= 1.0 && k[1] >= 1.0 && k2 >= 1.0 && k[0] <= (double)d0 && k[1] <= (double)d1 &&
                k2 <= (double)d2 && k[0] == floor(k[0]) && k[1] == floor(k[1]) && k2 == floor(k2)) {
                p = ((mrt_int)k[0] - 1) + ((mrt_int)k[1] - 1) * d0 + ((mrt_int)k2 - 1) * d0 * d1;
            }
        }
        if (p >= 0) {
            if (mrt_unshare(c, a)) {
                return MRT_ERR;
            }
            ((double *)(*a)->data)[p] = x;
            return 0;
        }
    }
    if (!*a) {
        *a = mrt_empty();
    }
    b = mrt_scalar(c, x);
    if (!b) {
        return MRT_ERR;
    }
    for (j = 0; j < ns; j++) {
        s[j] = mrt_scalar(c, k[j]);
        if (!s[j]) {
            mrt_free(s[0]);
            mrt_free(s[1]);
            mrt_free(b);
            return MRT_ERR;
        }
    }
    lv.kind = MRT_LV_PAREN;
    lv.ns = ns;
    lv.s = s;
    lv.field = NULL;
    rc = mrt_subsasgn_chain(c, a, 1, &lv, b);
    for (j = 0; j < ns; j++) {
        mrt_free(s[j]);
    }
    mrt_free(b);
    return rc;
}

int mrt_g_set1_slow(mrt_ctx *c, mrt_val **a, double k, double x)
{
    return set_slow(c, a, 1, &k, x);
}

int mrt_g_set2_slow(mrt_ctx *c, mrt_val **a, double i, double j, double x)
{
    double k[2];
    k[0] = i;
    k[1] = j;
    return set_slow(c, a, 2, k, x);
}

int mrt_g_set3_slow(mrt_ctx *c, mrt_val **a, double i, double j, double k, double x)
{
    double q[3];
    q[0] = i;
    q[1] = j;
    q[2] = k;
    return set_slow(c, a, 3, q, x);
}

double mrt_g_endd(const mrt_val *a, int k, int n)
{
    double e;
    if (n <= 1) {
        e = (double)a->n;
    } else if (k < n - 1) {
        e = k < a->nd ? (double)a->dim[k] : 1.0;
    } else {
        int j;
        e = 1.0;
        for (j = k; j < a->nd; j++) {
            e *= (double)a->dim[j];
        }
    }
    return e;
}

int mrt_g_colon_d(mrt_ctx *c, double a, double s, double b, mrt_val **out)
{
    return mrt__colon(c, a, s, b, out);
}

/* for v = a:s:b: MATLAB's loop takes the values a + k*s (k = 0 .. m, the
   count by the colon rules), not the elements the colon operator stores
   (computed from both ends). Typed loops use q (mrt_g_range_el) without an
   array; the array of the loop values is made only for the generic code */
int mrt_g_range_slow(mrt_ctx *c, double a, double s, double b, mrt_crange *q)
{
    return mrt__colon_q(c, a, s, b, q);
}

static int loop_vals(mrt_ctx *c, const mrt_crange *q, mrt_val **out)
{
    mrt_int k;
    mrt_val *y = mrt_new2(c, MRT_DOUBLE, 0, 1, q->m + 1);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k <= q->m; k++) {
        mrt_re(y)[k] = mrt_g_range_el(q, k);
    }
    *out = y;
    return 0;
}

int mrt_g_range_val(mrt_ctx *c, const mrt_crange *q, mrt_val **out)
{
    if (*out) {
        return 0;
    }
    return loop_vals(c, q, out);
}

int mrt_g_for_range_d(mrt_ctx *c, double a, double s, double b, mrt_val **out)
{
    mrt_crange q;
    if (mrt__colon_q(c, a, s, b, &q)) {
        return MRT_ERR;
    }
    return loop_vals(c, &q, out);
}

/* the loop values of for v = in[0]:in[1]:in[2] (or in[0]:in[1]) on boxed
   operands: real double scalars as mrt_g_for_range_d, anything else as
   the colon operator gives it */
int mrt_g_for_range(mrt_ctx *c, int nin, mrt_val *const *in, mrt_val **out)
{
    int k;
    for (k = 0; k < nin; k++) {
        if (in[k]->cls != MRT_DOUBLE || in[k]->cplx || in[k]->n != 1) {
            return mrt_bi_colon(c, 1, out, nin, in);
        }
    }
    return mrt_g_for_range_d(c, mrt_re(in[0])[0], nin == 3 ? mrt_re(in[1])[0] : 1.0, mrt_re(in[nin - 1])[0],
                             out);
}

/* zeros / ones (val) of the size inputs d[0..nd-1] (C doubles; one input:
   square), as the builtins */
int mrt_g_fill(mrt_ctx *c, double val, int nd, const double *d, mrt_val **out)
{
    mrt_int dim[MRT_MAXND], k;
    mrt_val *y;
    if (nd > MRT_MAXND) {
        return mrt_error(c, "mrt:maxdims", "More than %d dimensions are not supported.", MRT_MAXND);
    }
    for (k = 0; k < nd; k++) {
        if (mrt__size_value(c, d[k], &dim[k])) {
            return MRT_ERR;
        }
    }
    if (nd == 1) {
        dim[1] = dim[0];
        nd = 2;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    if (val != 0.0 || signbit(val)) {
        double *p = mrt_re(y);
        for (k = 0; k < y->n; k++) {
            p[k] = val;
        }
    }
    *out = y;
    return 0;
}

/* zeros(size(a)) / ones(size(a)): the size of a value; an object's size
   by its method */
int mrt_g_fill_sz(mrt_ctx *c, double val, const mrt_val *a, mrt_val **out)
{
    mrt_val *y;
    if (a->cls == MRT_OBJECT) {
        mrt_val *A[1], *S[1] = { NULL }, *Z[1] = { NULL };
        int rc;
        A[0] = (mrt_val *)a;
        if (mrt_g_bi(c, mrt_bi_size, 1, S, 1, A)) {
            return MRT_ERR;
        }
        rc = mrt_g_bi(c, val == 0.0 ? mrt_bi_zeros : mrt_bi_ones, 1, Z, 1, S);
        mrt_free(S[0]);
        if (rc) {
            return MRT_ERR;
        }
        *out = Z[0];
        return 0;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, a->nd, a->dim);
    if (!y) {
        return MRT_ERR;
    }
    if (val != 0.0) {
        double *p = mrt_re(y);
        mrt_int k;
        for (k = 0; k < y->n; k++) {
            p[k] = val;
        }
    }
    *out = y;
    return 0;
}

/* the loop variable after a loop over an empty double range: [] */
int mrt_g_for_empty_d(mrt_ctx *c, mrt_val **v)
{
    mrt_int d[2] = { 0, 0 };
    mrt_free(*v);
    *v = mrt_new(c, MRT_DOUBLE, 0, 2, d);
    return *v ? 0 : MRT_ERR;
}

/* a and b have the same dimensions (a loop: nd is small, mostly 2) */
static int same_size(const mrt_val *a, const mrt_val *b)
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

int mrt_g_ew(mrt_ctx *c, mrt_val **r, mrt_val *dst, unsigned req, int n, ...)
{
    va_list ap;
    const mrt_val *sh = NULL;
    int i, rc = 0;
    va_start(ap, n);
    for (i = 0; i < n; i++) {
        const mrt_val *v = va_arg(ap, const mrt_val *);
        if (v->cls != MRT_DOUBLE || v->cplx || ((req >> i) & 1u && v->n != 1)) {
            rc = 1;
            break;
        }
        if (!sh) {
            sh = v;
        } else if (v->n != 1 && (sh->n == 1 || !same_size(v, sh))) {
            if (sh->n != 1) {
                rc = 1;
                break;
            }
            sh = v;
        }
    }
    va_end(ap);
    if (rc) {
        return 1;
    }
    /* x = <element-wise expression>: the result goes into x's storage when
       only x holds it and it has the result's class and size (each element
       of the result reads only the same element of x) */
    if (dst && dst->refs == 1 && dst->cls == MRT_DOUBLE && !dst->cplx && same_size(dst, sh)) {
        dst->refs++;
        *r = dst;
        return 0;
    }
    *r = mrt__new_nz(c, MRT_DOUBLE, 0, sh->nd, sh->dim);   /* (the loop writes every element) */
    return *r ? 0 : MRT_ERR;
}

/* the operands of a fused loop whose operands may be complex: 0 and *shp
   the one that gives the size (*cx: one of them is complex), 1 when one is
   not a double array or the sizes do not fit */
static int ewz_scan(unsigned req, int n, va_list ap, const mrt_val **shp, int *cx)
{
    const mrt_val *sh = NULL;
    int i;
    *cx = 0;
    for (i = 0; i < n; i++) {
        const mrt_val *v = va_arg(ap, const mrt_val *);
        if (v->cls != MRT_DOUBLE || ((req >> i) & 1u && v->n != 1)) {
            return 1;
        }
        *cx |= v->cplx != 0;
        if (!sh) {
            sh = v;
        } else if (v->n != 1 && (sh->n == 1 || !same_size(v, sh))) {
            if (sh->n != 1) {
                return 1;
            }
            sh = v;
        }
    }
    *shp = sh;
    return sh ? 0 : 1;
}

int mrt_g_ewz(mrt_ctx *c, mrt_val **r, mrt_val *dst, unsigned req, int zcx, int rcx, int n, ...)
{
    va_list ap;
    const mrt_val *sh = NULL;
    int rc, cx = 0;
    va_start(ap, n);
    rc = ewz_scan(req, n, ap, &sh, &cx);
    va_end(ap);
    if (rc) {
        return 1;
    }
    if (!cx && !zcx) {
        if (dst && dst->refs == 1 && dst->cls == MRT_DOUBLE && !dst->cplx && same_size(dst, sh)) {
            dst->refs++;
            *r = dst;
            return 0;
        }
        *r = mrt_new(c, MRT_DOUBLE, 0, sh->nd, sh->dim);
        return *r ? 0 : MRT_ERR;
    }
    if (rcx < 0) {
        return 1;   /* no complex loop: the builtins */
    }
    /* (not into dst's storage: the builtins may still need the operands) */
    *r = mrt_new(c, MRT_DOUBLE, rcx != 0, sh->nd, sh->dim);
    return *r ? 2 : MRT_ERR;
}

int mrt_g_ewvz(mrt_ctx *c, mrt_int *len, unsigned req, int zcx, int n, ...)
{
    va_list ap;
    const mrt_val *sh = NULL;
    int rc, cx = 0;
    (void)c;
    va_start(ap, n);
    rc = ewz_scan(req, n, ap, &sh, &cx);
    va_end(ap);
    if (rc || sh->nd != 2 || (sh->dim[0] != 1 && sh->dim[1] != 1) || sh->n < 1) {
        return 1;
    }
    *len = sh->n;
    return cx || zcx ? 2 : 0;
}

int mrt_g_ewz_end(mrt_ctx *c, mrt_val **r, int ok)
{
    if (!ok) {
        mrt_free(*r);
        *r = NULL;
        return 1;
    }
    if ((*r)->cplx && mrt_clean_complex(c, r)) {
        return MRT_ERR;
    }
    return 0;
}

/* the checks of mrt_g_ewv: the operand that gives the size (*shp), 0;
   else 1 */
static int ewv_check(const mrt_val **shp, unsigned req, int n, va_list ap)
{
    const mrt_val *sh = NULL;
    int i;
    for (i = 0; i < n; i++) {
        const mrt_val *v = va_arg(ap, const mrt_val *);
        if (v->cls != MRT_DOUBLE || v->cplx || ((req >> i) & 1u && v->n != 1)) {
            return 1;
        }
        if (!sh) {
            sh = v;
        } else if (v->n != 1 && (sh->n == 1 || !same_size(v, sh))) {
            if (sh->n != 1) {
                return 1;
            }
            sh = v;
        }
    }
    if (!sh || sh->nd != 2 || (sh->dim[0] != 1 && sh->dim[1] != 1) || sh->n < 1) {
        return 1;
    }
    *shp = sh;
    return 0;
}

int mrt_g_ewv(mrt_ctx *c, mrt_int *len, unsigned req, int n, ...)
{
    va_list ap;
    const mrt_val *sh = NULL;
    int rc;
    (void)c;
    va_start(ap, n);
    rc = ewv_check(&sh, req, n, ap);
    va_end(ap);
    if (rc) {
        return 1;
    }
    *len = sh->n;
    return 0;
}

int mrt_g_ewvs(mrt_ctx *c, mrt_int *len, int *shape, unsigned req, int n, ...)
{
    va_list ap;
    const mrt_val *sh = NULL;
    int rc;
    (void)c;
    va_start(ap, n);
    rc = ewv_check(&sh, req, n, ap);
    va_end(ap);
    if (rc) {
        return 1;
    }
    *len = sh->n;
    *shape = sh->n == 1 ? 0 : sh->dim[0] == 1 ? 1 : 2;
    return 0;
}

mrt_val *mrt_g_find1(mrt_ctx *c, mrt_int k, int shape)
{
    if (k >= 0) {
        return mrt_scalar(c, (double)(k + 1));
    }
    /* find's empty result (mrt__find_shape with no element) */
    return mrt_new2(c, MRT_DOUBLE, 0, shape == 2 ? 0 : shape, shape == 2 ? 1 : 0);
}

/* x = [x, a1, ..., an] with x defined: the new columns go at the end of
   x's storage (which grows in place) when x is an unshared non-empty
   numeric, logical or char matrix and every ai is a matrix of its class
   and number of rows; else the builtin horzcat */
int mrt_g_hcat_to(mrt_ctx *c, mrt_val **x, int n, ...)
{
    va_list ap;
    mrt_val *in[MRT_G_HCAT_MAX + 1], *X = *x, *out = NULL;
    mrt_int cols, dn[2];
    int i, fast;
    if (n < 1 || n > MRT_G_HCAT_MAX) {
        return mrt_error(c, "mrt:internal", "mrt_g_hcat_to: bad argument count.");
    }
    in[0] = X;
    va_start(ap, n);
    for (i = 1; i <= n; i++) {
        in[i] = va_arg(ap, mrt_val *);
    }
    va_end(ap);
    fast = X->refs == 1 && X->nd == 2 && X->n > 0 && X->cls != MRT_CELL && X->cls != MRT_STRUCT &&
           X->cls != MRT_FUNC && X->cls != MRT_OBJECT;
    cols = X->dim[1];
    for (i = 1; fast && i <= n; i++) {
        const mrt_val *a = in[i];
        fast = a != X && a->nd == 2 && a->cls == X->cls && a->cplx == X->cplx && a->dim[0] == X->dim[0];
        cols += a->dim[1];
    }
    if (fast) {
        mrt_int at = X->n;
        dn[0] = X->dim[0];
        dn[1] = cols;
        if (mrt__grow_lin(x, 2, dn) == 0) {
            X = *x;
            for (i = 1; i <= n; i++) {
                if (in[i]->n > 0) {
                    mrt__elcpy(X, at, in[i], 0, in[i]->n);
                    at += in[i]->n;
                }
            }
            return 0;
        }
    }
    if (mrt_g_bi(c, mrt_bi_horzcat, 1, &out, n + 1, in)) {
        return MRT_ERR;
    }
    mrt_free(*x);
    *x = out;
    return 0;
}


mrt_val *mrt_g_colon(void)
{
    return &g_colon;
}

/* a:b or a:s:b written as a subscript of the value x (NULL: not known).
   MATLAB rounds the elements to the nearest integers when an operand is
   not an integer, with the warning MATLAB:colon:nonIntegerIndex (x(1.5:3)
   is x(2:3)); a range given to a function handle x is passed as is */
int mrt_g_icolon(mrt_ctx *c, const mrt_val *x, int nin, mrt_val *const *in, mrt_val **out)
{
    mrt_val *y;
    mrt_int k;
    int frac = 0;
    if (mrt_g_bi(c, mrt_bi_colon, 1, out, nin, in)) {
        return MRT_ERR;
    }
    if (x && x->cls == MRT_FUNC) {
        return 0;
    }
    for (k = 0; k < nin; k++) {
        const mrt_val *v = in[k];
        if ((v->cls == MRT_DOUBLE || v->cls == MRT_SINGLE) && v->n > 0) {
            double a = mrt__getd(v, 0);
            if (isfinite(a) && a != floor(a)) {
                frac = 1;
            }
        }
    }
    y = *out;
    if (!frac || !(y->cls == MRT_DOUBLE || y->cls == MRT_SINGLE) || y->cplx) {
        return 0;
    }
    mrt_warning(c, "MATLAB:colon:nonIntegerIndex", "Integer operands are required for colon operator when used as index.");
    if (y->refs != 1) {
        mrt_val *z = mrt__like(c, y, y->cls, 0);
        if (!z) {
            return MRT_ERR;
        }
        mrt__elcpy(z, 0, y, 0, y->n);
        mrt_free(y);
        *out = y = z;
    }
    for (k = 0; k < y->n; k++) {
        if (y->cls == MRT_DOUBLE) {
            mrt_re(y)[k] = round(mrt_re(y)[k]);
        } else {
            ((float *)y->data)[k] = (float)round((double)((float *)y->data)[k]);
        }
    }
    return 0;
}

static int slice_subs(mrt_ctx *c, const mrt_val *x, int ns, unsigned col, unsigned rng, const double *ab,
                      mrt_val **s);

/* x(s1) or x(s1, s2) where each subscript is ':' (bit k of col) or the
   integers a..b of ab[2k], ab[2k + 1] (bit k of rng: written as the range
   a:b, else as the scalar a == b). A real numeric, logical or char matrix
   with every subscript within its bounds and a <= b: the elements are
   copied (no subscript values, no generic indexing). Anything else: the
   subscripts as the values the code would have made (colon(a, b), a
   scalar, ':') and the generic indexing, which also gives MATLAB's
   errors */
int mrt_g_slice(mrt_ctx *c, const mrt_val *x, int ns, unsigned col, unsigned rng, const double *ab,
                mrt_val **out)
{
    mrt_val *s[2] = { NULL, NULL }, *y;
    mrt_int lo[2] = { 0, 0 }, cnt[2] = { 0, 0 }, d[2], j;
    int k, rc, fast;
    fast = (ns == 1 || ns == 2) && x->cls != MRT_CELL && x->cls != MRT_STRUCT && x->cls != MRT_FUNC &&
           x->cls != MRT_OBJECT && !x->cplx && x->nd == 2;
    for (k = 0; fast && k < ns; k++) {
        mrt_int ext = ns == 1 ? x->n : x->dim[k];
        double a = ab[2 * k], b = ab[2 * k + 1];
        if ((col >> k) & 1u) {
            lo[k] = 0;
            cnt[k] = ext;
        } else if (a >= 1.0 && a <= b && b <= (double)ext && a == floor(a) && b == floor(b)) {
            lo[k] = (mrt_int)a - 1;
            cnt[k] = (mrt_int)(b - a) + 1;
        } else {
            fast = 0;
        }
    }
    if (fast) {
        if (ns == 2) {
            d[0] = cnt[0];
            d[1] = cnt[1];
        } else if (col & 1u) {
            d[0] = x->n;
            d[1] = 1;
        } else if (x->dim[1] == 1 && x->dim[0] != 1) {
            /* a column: the elements as a column */
            d[0] = cnt[0];
            d[1] = 1;
        } else {
            /* a row or a matrix: the shape of the subscript (a row) */
            d[0] = 1;
            d[1] = cnt[0];
        }
        if (d[0] == x->dim[0] && d[1] == x->dim[1]) {
            /* all of x, in its shape: x itself */
            *out = mrt_ref((mrt_val *)x);
            return 0;
        }
        y = mrt_new(c, x->cls, 0, 2, d);
        if (!y) {
            return MRT_ERR;
        }
        if (ns == 1) {
            mrt__elcpy(y, 0, x, lo[0], cnt[0]);
        } else if (cnt[0] == x->dim[0]) {
            mrt__elcpy(y, 0, x, lo[1] * x->dim[0], cnt[0] * cnt[1]);
        } else {
            for (j = 0; j < cnt[1]; j++) {
                mrt__elcpy(y, j * cnt[0], x, lo[0] + (lo[1] + j) * x->dim[0], cnt[0]);
            }
        }
        *out = y;
        return 0;
    }
    rc = slice_subs(c, x, ns, col, rng, ab, s);
    if (!rc) {
        rc = mrt_g_paren(c, x, 1, out, ns, s);
    }
    mrt_free(s[0]);
    mrt_free(s[1]);
    return rc;
}

/* x(a:s:b) with C values a, s, b (one subscript with a step, e.g.
   x(end:-1:1)): a matrix of plain elements and the integers a, a + s, ...,
   (at least one) all within its bounds: the elements are gathered (no index
   values, no generic indexing). Anything else as the code would have done
   it: colon(a, s, b) as an index (mrt_g_icolon, its warning) and the
   generic indexing, with MATLAB's errors and empty shapes */
int mrt_g_slice3(mrt_ctx *c, const mrt_val *x, double a, double s, double b, mrt_val **out)
{
    mrt_val *in[3] = { NULL, NULL, NULL }, *ix = NULL, *y;
    int k, rc = MRT_ERR;
    if (x->cls != MRT_CELL && x->cls != MRT_STRUCT && x->cls != MRT_FUNC && x->cls != MRT_OBJECT &&
        x->nd == 2 && s != 0.0 && a == floor(a) && s == floor(s) && b == floor(b) && fabs(a) < 4e15 &&
        fabs(s) < 4e15 && fabs(b) < 4e15) {
        long long ia = (long long)a, is = (long long)s, df = (long long)b - ia, cnt, last;
        cnt = df == 0 ? 1 : ((df > 0) == (is > 0) ? df / is + 1 : 0);
        last = ia + (cnt - 1) * is;
        if (cnt >= 1 && ia >= 1 && ia <= (long long)x->n && last >= 1 && last <= (long long)x->n) {
            mrt_int d[2], t, n = (mrt_int)cnt, st = (mrt_int)is;
            size_t es = mrt__esize(x);
            const char *src = (const char *)x->data + (size_t)(ia - 1) * es;
            if (x->dim[1] == 1 && x->dim[0] != 1) {
                d[0] = n;   /* a column: the elements as a column */
                d[1] = 1;
            } else {
                d[0] = 1;   /* a row or a matrix: the shape of the subscript */
                d[1] = n;
            }
            if (st == 1 && d[0] == x->dim[0] && d[1] == x->dim[1]) {
                *out = mrt_ref((mrt_val *)x);
                return 0;
            }
            y = mrt__new_nz(c, x->cls, x->cplx, 2, d);
            if (!y) {
                return MRT_ERR;
            }
            if (es == 8) {
                const double *p = (const double *)src;
                double *o = (double *)y->data;
                for (t = 0; t < n; t++) {
                    o[t] = p[t * st];
                }
            } else if (es == 16) {
                const double *p = (const double *)src;
                double *o = (double *)y->data;
                for (t = 0; t < n; t++) {
                    o[2 * t] = p[2 * t * st];
                    o[2 * t + 1] = p[2 * t * st + 1];
                }
            } else {
                char *o = (char *)y->data;
                for (t = 0; t < n; t++) {
                    memcpy(o + (size_t)t * es, src + (ptrdiff_t)t * st * (ptrdiff_t)es, es);
                }
            }
            *out = y;
            return 0;
        }
    }
    in[0] = mrt_scalar(c, a);
    in[1] = mrt_scalar(c, s);
    in[2] = mrt_scalar(c, b);
    for (k = 0; k < 3; k++) {
        if (!in[k]) {
            goto done;
        }
    }
    if (mrt_g_icolon(c, x, 3, in, &ix)) {
        goto done;
    }
    rc = mrt_g_paren(c, x, 1, out, 1, &ix);
done:
    for (k = 0; k < 3; k++) {
        mrt_free(in[k]);
    }
    mrt_free(ix);
    return rc;
}

int mrt_g_slice_view(mrt_ctx *c, const mrt_val *x, int ns, unsigned col, unsigned rng, const double *ab,
                     mrt_val *vw, mrt_val **tmp, mrt_val **out)
{
    mrt_int lo[2] = { 0, 0 }, cnt[2] = { 0, 0 }, d[2], off;
    int k, ok;
    ok = (ns == 1 || ns == 2) && x->cls == MRT_DOUBLE && !x->cplx && x->nd == 2;
    for (k = 0; ok && k < ns; k++) {
        mrt_int ext = ns == 1 ? x->n : x->dim[k];
        double a = ab[2 * k], b = ab[2 * k + 1];
        if ((col >> k) & 1u) {
            lo[k] = 0;
            cnt[k] = ext;
        } else if (a >= 1.0 && a <= b && b <= (double)ext && a == floor(a) && b == floor(b)) {
            lo[k] = (mrt_int)a - 1;
            cnt[k] = (mrt_int)(b - a) + 1;
        } else {
            ok = 0;
        }
    }
    if (ok) {
        /* the shape of the selection, as mrt_g_slice gives it */
        if (ns == 2) {
            d[0] = cnt[0];
            d[1] = cnt[1];
            off = lo[0] + lo[1] * x->dim[0];
            /* one run of memory: whole columns, or part of one column */
            ok = cnt[0] == x->dim[0] || cnt[1] == 1;
        } else {
            if (col & 1u) {
                d[0] = x->n;
                d[1] = 1;
            } else if (x->dim[1] == 1 && x->dim[0] != 1) {
                d[0] = cnt[0];
                d[1] = 1;
            } else {
                d[0] = 1;
                d[1] = cnt[0];
            }
            off = lo[0];
        }
        /* more than one element (a one-element operand is read by every
           element of the loop, which may write into x) and not all of x */
        ok = ok && d[0] * d[1] > 1 && !(d[0] == x->dim[0] && d[1] == x->dim[1]);
    }
    if (!ok) {
        if (mrt_g_slice(c, x, ns, col, rng, ab, tmp)) {
            return MRT_ERR;
        }
        *out = *tmp;
        return 0;
    }
    memset(vw, 0, sizeof *vw);
    vw->refs = -1;
    vw->cls = MRT_DOUBLE;
    vw->nd = 2;
    vw->dim[0] = d[0];
    vw->dim[1] = d[1];
    for (k = 2; k < MRT_MAXND; k++) {
        vw->dim[k] = 1;
    }
    vw->n = d[0] * d[1];
    vw->data = (double *)x->data + off;
    *out = vw;
    return 0;
}

int mrt_g_unview(mrt_ctx *c, mrt_val *vw, mrt_val **tmp, mrt_val **out)
{
    mrt_val *y;
    if (*out != vw) {
        return 0;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, 2, vw->dim);
    if (!y) {
        return MRT_ERR;
    }
    memcpy(y->data, vw->data, (size_t)vw->n * sizeof(double));
    *tmp = y;
    *out = y;
    return 0;
}

/* the subscripts of mrt_g_slice as values: s[k] for k < ns */
static int slice_subs(mrt_ctx *c, const mrt_val *x, int ns, unsigned col, unsigned rng, const double *ab,
                      mrt_val **s)
{
    int k;
    for (k = 0; k < ns; k++) {
        if ((col >> k) & 1u) {
            s[k] = mrt_g_colon();
        } else if ((rng >> k) & 1u) {
            mrt_val *e[2];
            int rc;
            e[0] = mrt_scalar(c, ab[2 * k]);
            e[1] = mrt_scalar(c, ab[2 * k + 1]);
            rc = !e[0] || !e[1] || mrt_g_icolon(c, x, 2, e, &s[k]);
            mrt_free(e[0]);
            mrt_free(e[1]);
            if (rc) {
                return MRT_ERR;
            }
        } else {
            s[k] = mrt_scalar(c, ab[2 * k]);
            if (!s[k]) {
                return MRT_ERR;
            }
        }
    }
    return 0;
}

/* x(s1) = v or x(s1, s2) = v with the subscripts of mrt_g_slice: the
   elements stored in place (x copied first when shared) when x is a real
   double matrix, v a
   real double scalar or the selection's size (a vector for a vector
   selection) and every subscript within the bounds; else the generic
   assignment on the subscripts as values (growth, deletion, conversions,
   MATLAB's errors) */
int mrt_g_slice_set(mrt_ctx *c, mrt_val **x, int ns, unsigned col, unsigned rng, const double *ab,
                    const mrt_val *v)
{
    mrt_val *X = *x, *s[2] = { NULL, NULL };
    mrt_level lv;
    mrt_int lo[2] = { 0, 0 }, cnt[2] = { 1, 1 }, j, i;
    int k, rc, fast;
    fast = X && (ns == 1 || ns == 2) && X->cls == MRT_DOUBLE && !X->cplx && X->nd == 2 &&
           v->cls == MRT_DOUBLE && !v->cplx && v->nd == 2;
    for (k = 0; fast && k < ns; k++) {
        mrt_int ext = ns == 1 ? X->n : X->dim[k];
        double a = ab[2 * k], b = ab[2 * k + 1];
        if ((col >> k) & 1u) {
            lo[k] = 0;
            cnt[k] = ext;
        } else if (a >= 1.0 && a <= b && b <= (double)ext && a == floor(a) && b == floor(b)) {
            lo[k] = (mrt_int)a - 1;
            cnt[k] = (mrt_int)(b - a) + 1;
        } else {
            fast = 0;
        }
    }
    if (fast) {
        mrt_int n = cnt[0] * cnt[1];
        int vvec = v->dim[0] == 1 || v->dim[1] == 1;
        int svec = ns == 1 || cnt[0] == 1 || cnt[1] == 1;
        fast = n > 0 && (v->n == 1 || (v->n == n && ((svec && vvec) ||
                                                    (ns == 2 && v->dim[0] == cnt[0] && v->dim[1] == cnt[1]))));
    }
    if (fast && X->refs != 1) {
        /* shared: copied first, as the assignment would copy it (v may be
           X's old storage: it stays alive while v refers to it) */
        if (mrt_unshare(c, x)) {
            return MRT_ERR;
        }
        X = *x;
    }
    if (fast) {
        double *d = (double *)X->data;
        const double *p = (const double *)v->data;
        mrt_int st = v->n == 1 ? 0 : 1, q = 0;
        if (ns == 1) {
            for (i = 0; i < cnt[0]; i++, q += st) {
                d[lo[0] + i] = p[q];
            }
        } else {
            for (j = 0; j < cnt[1]; j++) {
                double *dc = d + (lo[1] + j) * X->dim[0] + lo[0];
                for (i = 0; i < cnt[0]; i++, q += st) {
                    dc[i] = p[q];
                }
            }
        }
        return 0;
    }
    if (!X) {
        *x = mrt_empty();
    }
    rc = slice_subs(c, X ? X : *x, ns, col, rng, ab, s);
    if (!rc) {
        lv.kind = MRT_LV_PAREN;
        lv.ns = ns;
        lv.s = s;
        lv.field = NULL;
        rc = mrt_subsasgn_chain(c, x, 1, &lv, (mrt_val *)v);
    }
    mrt_free(s[0]);
    mrt_free(s[1]);
    return rc;
}
