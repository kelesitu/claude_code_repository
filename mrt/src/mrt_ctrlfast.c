/*
 * mrt_ctrlfast.c - the common forms of the Control functions in C.
 *
 * mrt__ctrl_fn runs a Control function through the converted Control
 * layer: ctrl_method -> ctrl_call -> ctrl_eval -> ctrl_mex -> ctrl_unpack
 * (matlab/ctrl, mrt_ctrlglue.c). For the forms below that layer only
 * checks the arguments, packs the operands (the ctrl data of an object as
 * it is, a real double matrix as it is), calls the ctrl gateway and gives
 * a model result the I/O names of its operands (ctrl_method io_names);
 * mrt__ctrl_fast does the same here, so the result is the same value as
 * the layer's (data, class, properties), without the layer's cost (about
 * 85 % of a call for small models). mrt__ctrl_fast_get does x.prop for
 * the matrices and the sample time.
 *
 * A form is taken only when nothing in it needs the layer: model operands
 * are ss/tf/zpk objects without time delays, numeric operands real double
 * matrices, other arguments those listed per function. Everything else
 * returns MRT_CF_NO and the layer runs as before (genss/uss and blocks,
 * delays, options, other classes, every error case the layer reports).
 *
 *   ss(A,B,C,D[,Ts])  tf(num,den[,Ts])  zpk(z,p,k[,Ts])
 *   ss(sys)  tf(sys)  zpk(sys)
 *   plus minus mtimes horzcat vertcat append blkdiag, feedback(s1,s2[,sign]),
 *   series(s1,s2), parallel(s1,s2), uminus, inv, mpower(sys,k), sys(i,j),
 *   minreal(sys[,tol]), c2d(sys,Ts[,method]), d2c(sys[,method])
 *   freqresp(sys,w)  evalfr(sys,s)  sigma(sys,w[,type])  pole  zero  tzero
 *   damp  isstable  dcgain  order  isproper  size  length  numel  ndims
 *   isempty  norm(sys[,2])  norm(sys,Inf[,tol])  getPeakGain(sys[,tol[,band]])
 *   allmargin(sys)  margin(sys)  bandwidth(sys[,drop])
 *   getGainCrossover(sys,g[,'all'])  stepinfo(sys)  step(sys[,t])
 *   ssdata  tfdata(sys[,'v'])  zpkdata(sys[,'v'])
 *
 * mrt_ctrlfast_set(0) turns the forms off (the tests compare both).
 */
#include "mrt_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "mrt_fdlibm.h"

int mrt_bi_ctrl_mex(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in);

int mrt__ctrlfast_on = 1;

void mrt_ctrlfast_set(int on)
{
    mrt__ctrlfast_on = on != 0;
}

/* ---- arguments -------------------------------------------------------------- */
static int is_rdbl(const mrt_val *v)
{
    return v && v->cls == MRT_DOUBLE && !v->cplx && v->nd == 2;
}

static int is_rscalar(const mrt_val *v)
{
    return is_rdbl(v) && v->n == 1;
}

static int all_finite(const mrt_val *v)
{
    mrt_int k;
    const double *x = mrt_re(v);
    for (k = 0; k < v->n; k++) {
        if (!isfinite(x[k])) {
            return 0;
        }
    }
    return 1;
}

static mrt_val *sfield(const mrt_val *s, const char *name)
{
    int j;
    if (!s || s->cls != MRT_STRUCT || s->n != 1) {
        return NULL;
    }
    j = mrt__field_index(s, name);
    return j < 0 ? NULL : ((mrt_val **)s->data)[j];
}

static int ci_equal(const char *a, const char *b)
{
    for (; *a && *b; a++, b++) {
        char x = *a >= 'A' && *a <= 'Z' ? (char)(*a + 32) : *a;
        char y = *b >= 'A' && *b <= 'Z' ? (char)(*b + 32) : *b;
        if (x != y) {
            return 0;
        }
    }
    return *a == *b;
}

/* class of a model object: 1 ss, 2 tf, 3 zpk, 0 other */
static int model_kind(const mrt_val *v)
{
    const mrt_object *o;
    if (!v || v->cls != MRT_OBJECT) {
        return 0;
    }
    o = (const mrt_object *)v->data;
    if (!strcmp(o->cls, "ss")) {
        return 1;
    }
    if (!strcmp(o->cls, "tf")) {
        return 2;
    }
    if (!strcmp(o->cls, "zpk")) {
        return 3;
    }
    return 0;
}

/* I/O names as ctrl_oset stores them: a cell of character arrays */
static int names_ok(const mrt_val *f)
{
    mrt_int i;
    if (!f) {
        return 1;
    }
    if (f->cls != MRT_CELL) {
        return 0;
    }
    for (i = 0; i < f->n; i++) {
        if (mrt_cells(f)[i]->cls != MRT_CHAR) {
            return 0;
        }
    }
    return 1;
}

/* the ctrl data of an ss/tf/zpk object without time delays (NULL
   otherwise): what the layer packs */
static mrt_val *model_data(const mrt_val *v)
{
    const mrt_object *o;
    if (!model_kind(v)) {
        return NULL;
    }
    o = (const mrt_object *)v->data;
    if (!o->p || o->p->cls != MRT_STRUCT || o->p->n != 1 || mrt__field_index(o->p, "delay") >= 0) {
        return NULL;
    }
    if (o->meta && o->meta->cls == MRT_STRUCT &&
        (!names_ok(sfield(o->meta, "InputName")) || !names_ok(sfield(o->meta, "OutputName")))) {
        return NULL;
    }
    return o->p;
}

/* an operand of a model operation: a model's data or a real double
   matrix (ctrl_pack gives both as they are) */
static mrt_val *operand(const mrt_val *v)
{
    if (is_rdbl(v)) {
        return (mrt_val *)v;
    }
    return model_data(v);
}

/* ny, nu of model data or of a matrix (ctrl_dims, no delays) */
static void data_dims(const mrt_val *p, mrt_int *ny, mrt_int *nu)
{
    const mrt_val *x = p;
    if (p->cls == MRT_STRUCT) {
        x = sfield(p, "D");
        if (!x) {
            x = sfield(p, "num");
        }
        if (!x) {
            x = sfield(p, "z");
        }
    }
    *ny = x ? x->dim[0] : -1;
    *nu = x ? mrt_cols(x) : -1;
}

/* ---- I/O names of a model result (ctrl_method io_names) ------------------------ */
/* a list of names: v[i] the name's value, NULL for '' (repmat({''}, n, 1)) */
typedef struct {
    mrt_int n;
    const mrt_val **v;
} nlist;

static int nl_alloc(mrt_ctx *c, nlist *L, mrt_int n)
{
    L->n = n;
    L->v = (const mrt_val **)calloc((size_t)(n > 0 ? n : 1), sizeof(const mrt_val *));
    return L->v ? 0 : mrt_error(c, "MATLAB:nomem", "Out of memory.");
}

static void nl_free(nlist *L)
{
    free((void *)L->v);
    L->v = NULL;
    L->n = 0;
}

static int nl_empty(const mrt_val *v)
{
    return !v || v->n == 0;
}

/* inn(x, n) / outn(x, n): the names of an operand (a matrix: none), all ''
   when their number is not n (n < 0: any) */
static int nl_get(mrt_ctx *c, const mrt_val *x, int input, mrt_int n, nlist *L)
{
    mrt_int ny, nu, cnt, i;
    const mrt_val *f = NULL;
    if (model_kind(x)) {
        const mrt_object *o = (const mrt_object *)x->data;
        data_dims(o->p, &ny, &nu);
        cnt = input ? nu : ny;
        f = sfield(o->meta, input ? "InputName" : "OutputName");
        if (f && f->n != cnt) {
            f = NULL;
        }
    } else {
        cnt = input ? mrt_cols(x) : x->dim[0];
    }
    if (n >= 0 && cnt != n) {
        cnt = n;
        f = NULL;
    }
    if (nl_alloc(c, L, cnt)) {
        return MRT_ERR;
    }
    for (i = 0; f && i < cnt; i++) {
        L->v[i] = mrt_cells(f)[i];
    }
    return 0;
}

static int mrt_chars_equal(const mrt_val *a, const mrt_val *b)
{
    int k;
    if (a->nd != b->nd || a->n != b->n) {
        return 0;
    }
    for (k = 0; k < a->nd; k++) {
        if (a->dim[k] != b->dim[k]) {
            return 0;
        }
    }
    return a->n == 0 || !memcmp(a->data, b->data, (size_t)a->n * sizeof(mrt_char));
}

/* merge(a, b): names that agree, or are set on one side only; else '' */
static void nl_merge(nlist *a, const nlist *b)
{
    mrt_int i;
    for (i = 0; i < a->n && i < b->n; i++) {
        if (nl_empty(a->v[i])) {
            a->v[i] = b->v[i];
        } else if (!nl_empty(b->v[i]) && !mrt_chars_equal(a->v[i], b->v[i])) {
            a->v[i] = NULL;
        }
    }
}

/* [a; b] (takes b) */
static int nl_cat(mrt_ctx *c, nlist *a, nlist *b)
{
    nlist r;
    mrt_int i;
    if (nl_alloc(c, &r, a->n + b->n)) {
        nl_free(b);
        return MRT_ERR;
    }
    for (i = 0; i < a->n; i++) {
        r.v[i] = a->v[i];
    }
    for (i = 0; i < b->n; i++) {
        r.v[a->n + i] = b->v[i];
    }
    nl_free(a);
    nl_free(b);
    *a = r;
    return 0;
}

static int nl_any(const nlist *L)
{
    mrt_int i;
    for (i = 0; i < L->n; i++) {
        if (!nl_empty(L->v[i])) {
            return 1;
        }
    }
    return 0;
}

static mrt_val *nl_cell(mrt_ctx *c, const nlist *L)
{
    mrt_val *x = mrt_new2(c, MRT_CELL, 0, L->n, 1);
    mrt_int i;
    for (i = 0; x && i < L->n; i++) {
        mrt_val *e = L->v[i] ? mrt_ref((mrt_val *)L->v[i]) : mrt_str(c, "");
        if (!e) {
            mrt_free(x);
            return NULL;
        }
        mrt_cells(x)[i] = e;
    }
    return x;
}

/* the channels a subscript selects (':' or 1-based indices checked by
   the caller): L(k) */
static int nl_select(mrt_ctx *c, nlist *L, const mrt_val *s)
{
    nlist r;
    mrt_int i;
    if (s->cls == MRT_CHAR) {
        return 0;   /* ':' */
    }
    if (nl_alloc(c, &r, s->n)) {
        return MRT_ERR;
    }
    for (i = 0; i < s->n; i++) {
        r.v[i] = L->v[(mrt_int)mrt_re(s)[i] - 1];
    }
    nl_free(L);
    *L = r;
    return 0;
}

/* in / out names of the result of op (ny-by-nu) from its arguments a */
static int result_names(mrt_ctx *c, const char *op, int nin, mrt_val *const *a, mrt_int ny,
                        mrt_int nu, nlist *in, nlist *out)
{
    nlist t;
    int k;
    in->v = out->v = NULL;
    in->n = out->n = 0;
    if (!strcmp(op, "plus") || !strcmp(op, "minus") || !strcmp(op, "parallel")) {
        if (nl_get(c, a[0], 1, nu, in) || nl_get(c, a[0], 0, ny, out)) {
            return MRT_ERR;
        }
        if (nl_get(c, a[1], 1, nu, &t)) {
            return MRT_ERR;
        }
        nl_merge(in, &t);
        nl_free(&t);
        if (nl_get(c, a[1], 0, ny, &t)) {
            return MRT_ERR;
        }
        nl_merge(out, &t);
        nl_free(&t);
        return 0;
    }
    if (!strcmp(op, "mtimes")) {
        return nl_get(c, a[1], 1, nu, in) || nl_get(c, a[0], 0, ny, out) ? MRT_ERR : 0;
    }
    if (!strcmp(op, "series")) {
        return nl_get(c, a[0], 1, nu, in) || nl_get(c, a[1], 0, ny, out) ? MRT_ERR : 0;
    }
    if (!strcmp(op, "horzcat") || !strcmp(op, "vertcat") || !strcmp(op, "append") ||
        !strcmp(op, "blkdiag")) {
        int hz = op[0] == 'h', vt = op[0] == 'v';
        /* concatenated side: cat_names; other side (horzcat / vertcat): merged */
        if (nl_get(c, a[0], 1, vt ? nu : -1, in) || nl_get(c, a[0], 0, hz ? ny : -1, out)) {
            return MRT_ERR;
        }
        for (k = 1; k < nin; k++) {
            if (nl_get(c, a[k], 1, vt ? nu : -1, &t)) {
                return MRT_ERR;
            }
            if (vt) {
                nl_merge(in, &t);
                nl_free(&t);
            } else if (nl_cat(c, in, &t)) {
                return MRT_ERR;
            }
            if (nl_get(c, a[k], 0, hz ? ny : -1, &t)) {
                return MRT_ERR;
            }
            if (hz) {
                nl_merge(out, &t);
                nl_free(&t);
            } else if (nl_cat(c, out, &t)) {
                return MRT_ERR;
            }
        }
        return 0;
    }
    if (!strcmp(op, "inv")) {
        return nl_get(c, a[0], 0, nu, in) || nl_get(c, a[0], 1, ny, out) ? MRT_ERR : 0;
    }
    if (!strcmp(op, "index")) {
        if (nl_get(c, a[0], 0, -1, out) || nl_get(c, a[0], 1, -1, in)) {
            return MRT_ERR;
        }
        return nl_select(c, out, a[1]) || nl_select(c, in, a[2]) ? MRT_ERR : 0;
    }
    /* conversions, feedback, minreal, c2d, uminus, ...: the first model's */
    for (k = 0; k < nin; k++) {
        if (model_kind(a[k])) {
            return nl_get(c, a[k], 1, nu, in) || nl_get(c, a[k], 0, ny, out) ? MRT_ERR : 0;
        }
    }
    return 0;
}

/* ---- the gateway and the result ---------------------------------------------- */
static int gw(mrt_ctx *c, const char *op, int nout, mrt_val **out, int nin, mrt_val *const *args)
{
    mrt_val *in[8];
    int k, rc;
    in[0] = mrt_str(c, op);
    if (!in[0]) {
        return MRT_ERR;
    }
    for (k = 0; k < nin; k++) {
        in[k + 1] = args[k];
    }
    rc = mrt_bi_ctrl_mex(c, nout, out, nin + 1, in);
    mrt_free(in[0]);
    return rc;
}

/* ctrl data of an ss/tf/zpk result -> the object (ctrl_unpack: no delay
   field for these operations, no properties) with the I/O names op gives
   it from its arguments a (nin = 0: none); takes Rs */
static int wrap(mrt_ctx *c, mrt_val *Rs, const char *op, int nin, mrt_val *const *a, mrt_val **out)
{
    mrt_val *cv = sfield(Rs, "cls"), *meta = NULL;
    char cls[8];
    mrt_int one[2] = { 1, 1 }, ny, nu;
    nlist in, on;
    if (!cv || mrt_get_string(c, cv, cls, sizeof cls) ||
        (strcmp(cls, "ss") && strcmp(cls, "tf") && strcmp(cls, "zpk")) ||
        mrt__field_index(Rs, "delay") >= 0) {
        mrt_free(Rs);
        mrt_clear_error(c);
        return mrt_error(c, "ctrl:internal", "unexpected ctrl data of a model result");
    }
    in.v = on.v = NULL;
    in.n = on.n = 0;
    if (nin > 0) {
        data_dims(Rs, &ny, &nu);
        if (result_names(c, op, nin, a, ny, nu, &in, &on)) {
            nl_free(&in);
            nl_free(&on);
            mrt_free(Rs);
            return MRT_ERR;
        }
    }
    {
        const char *names[2];
        mrt_val *vals[2];
        int nf = 0, ok = 1;
        if (in.v && in.n == nu && nl_any(&in)) {
            names[nf] = "InputName";
            vals[nf] = nl_cell(c, &in);
            ok = ok && vals[nf];
            nf++;
        }
        if (on.v && on.n == ny && nl_any(&on)) {
            names[nf] = "OutputName";
            vals[nf] = nl_cell(c, &on);
            ok = ok && vals[nf];
            nf++;
        }
        nl_free(&in);
        nl_free(&on);
        if (ok) {
            meta = mrt_new_struct(c, 2, one, nf, names);
        }
        if (!meta) {
            while (nf > 0) {
                mrt_free(vals[--nf]);
            }
            mrt_free(Rs);
            return MRT_ERR;
        }
        while (nf > 0) {
            nf--;
            ((mrt_val **)meta->data)[nf] = vals[nf];
        }
    }
    *out = mrt_new_object(c, cls, Rs, meta);
    return *out ? 0 : MRT_ERR;
}

/* ctrl_mex(gop, args...) -> model result with the names op gives it */
static int gw_named(mrt_ctx *c, const char *gop, mrt_val **out, int nargs, mrt_val *const *args,
                    const char *op, int nin, mrt_val *const *in)
{
    mrt_val *Rs = NULL;
    if (gw(c, gop, 1, &Rs, nargs, args)) {
        return MRT_ERR;
    }
    return wrap(c, Rs, op, nin, in, out);
}

/* constructors: no names */
static int gw_model(mrt_ctx *c, const char *op, mrt_val **out, int nargs, mrt_val *const *args)
{
    return gw_named(c, op, out, nargs, args, op, 0, NULL);
}

/* scalar struct with these fields (values taken) */
static mrt_val *mkstruct(mrt_ctx *c, int nf, const char *const *names, mrt_val **vals)
{
    mrt_int one[2] = { 1, 1 };
    mrt_val *s = mrt_new_struct(c, 2, one, nf, names);
    int k;
    if (!s) {
        for (k = 0; k < nf; k++) {
            mrt_free(vals[k]);
        }
        return NULL;
    }
    for (k = 0; k < nf; k++) {
        ((mrt_val **)s->data)[k] = vals[k];
    }
    return s;
}

static mrt_val *cell1(mrt_ctx *c, mrt_val *v)
{
    mrt_val *x = v ? mrt_new2(c, MRT_CELL, 0, 1, 1) : NULL;
    if (!x) {
        mrt_free(v);
        return NULL;
    }
    mrt_cells(x)[0] = v;
    return x;
}

/* copy of a double array as m-by-n (same elements) */
static mrt_val *reshaped(mrt_ctx *c, const mrt_val *v, mrt_int m, mrt_int n)
{
    mrt_val *x = mrt_new2(c, MRT_DOUBLE, v->cplx, m, n);
    if (x && v->n) {
        memcpy(x->data, v->data, (size_t)v->n * (v->cplx ? 2 : 1) * sizeof(double));
    }
    return x;
}

/* real_if: complex values whose imaginary parts are all zero -> real
   (~any(imag(v(:))); any ignores NaN) */
static int real_if(mrt_ctx *c, mrt_val **v)
{
    const double *h;
    mrt_val *r;
    mrt_int i;
    if ((*v)->cls != MRT_DOUBLE || !(*v)->cplx) {
        return 0;
    }
    h = mrt_cx(*v);
    for (i = 0; i < (*v)->n; i++) {
        if (h[2 * i + 1] != 0.0 && !isnan(h[2 * i + 1])) {
            return 0;
        }
    }
    r = mrt_new(c, MRT_DOUBLE, 0, (*v)->nd, (*v)->dim);
    if (!r) {
        return MRT_ERR;
    }
    for (i = 0; i < r->n; i++) {
        mrt_re(r)[i] = h[2 * i];
    }
    mrt_free(*v);
    *v = r;
    return 0;
}

/* element k of a cell result of the gateway (new reference) */
static mrt_val *cell_at(const mrt_val *r, mrt_int k)
{
    return r->cls == MRT_CELL && k < r->n ? mrt_ref(mrt_cells(r)[k]) : NULL;
}

/* hand out the cell elements of a gateway result: out[k] = r{k + 1} */
static int cell_outs(mrt_ctx *c, mrt_val *r, int nout, mrt_val **out)
{
    int k;
    if (r->cls != MRT_CELL || r->n < nout) {
        mrt_free(r);
        return mrt_error(c, "ctrl:internal", "unexpected ctrl result");
    }
    for (k = 0; k < nout; k++) {
        out[k] = cell_at(r, k);
    }
    mrt_free(r);
    return 0;
}

/* index subscript s (':' or real double integers in 1..n) as the row the
   layer gives the gateway (subs); NULL + *no = 1 when not such a subscript */
static mrt_val *subs_row(mrt_ctx *c, const mrt_val *s, mrt_int n, int *no)
{
    mrt_val *r;
    mrt_int i;
    *no = 0;
    if (s->cls == MRT_CHAR && s->n == 1 && mrt_ch(s)[0] == ':') {
        r = mrt_new2(c, MRT_DOUBLE, 0, 1, n);
        for (i = 0; r && i < n; i++) {
            mrt_re(r)[i] = (double)(i + 1);
        }
        return r;
    }
    if (s->cls != MRT_DOUBLE || s->cplx) {
        *no = 1;
        return NULL;
    }
    for (i = 0; i < s->n; i++) {
        double v = mrt_re(s)[i];
        if (!(v >= 1.0 && v <= (double)n && v == floor(v))) {
            *no = 1;
            return NULL;
        }
    }
    return reshaped(c, s, 1, s->n);
}


/* ---- constructors ------------------------------------------------------------- */
/* ss(A, B, C, D[, Ts]) of real finite double matrices (ctor/ctor_num) */
static int f_ss_ctor(mrt_ctx *c, mrt_val **out, int nin, mrt_val *const *in)
{
    static const char *const F[] = { "cls", "A", "B", "C", "D", "E", "Ts" };
    const mrt_val *A = in[0], *B = in[1], *C = in[2], *D = in[3];
    mrt_val *v[7], *s;
    mrt_int nx, nu, ny, k;
    int rc;
    for (k = 0; k < 4; k++) {
        if (!is_rdbl(in[k]) || !in[k]->n || !all_finite(in[k])) {
            return MRT_CF_NO;
        }
    }
    if (nin == 5 && !is_rscalar(in[4])) {
        return MRT_CF_NO;
    }
    nx = A->dim[0];
    nu = B->dim[1];
    ny = C->dim[0];
    if (A->dim[1] != nx || B->dim[0] != nx || C->dim[1] != nx ||
        !((D->dim[0] == ny && D->dim[1] == nu) || D->n == 1)) {
        return MRT_CF_NO;
    }
    v[0] = mrt_str(c, "ss");
    v[1] = mrt_ref((mrt_val *)A);
    v[2] = mrt_ref((mrt_val *)B);
    v[3] = mrt_ref((mrt_val *)C);
    if (D->dim[0] == ny && D->dim[1] == nu) {
        v[4] = mrt_ref((mrt_val *)D);
    } else {
        /* D * ones(ny, nu) */
        v[4] = mrt_new2(c, MRT_DOUBLE, 0, ny, nu);
        for (k = 0; v[4] && k < v[4]->n; k++) {
            mrt_re(v[4])[k] = mrt_re(D)[0];
        }
    }
    v[5] = mrt_ref(mrt_empty());
    v[6] = nin == 5 ? mrt_ref(in[4]) : mrt_scalar(c, 0.0);
    if (!v[0] || !v[4] || !v[6]) {
        for (k = 0; k < 7; k++) {
            mrt_free(v[k]);
        }
        return MRT_ERR;
    }
    s = mkstruct(c, 7, F, v);
    if (!s) {
        return MRT_ERR;
    }
    rc = gw_model(c, "ss", out, 1, &s);
    mrt_free(s);
    return rc;
}

/* tf(num, den[, Ts]) of real double vectors, finite denominator */
static int f_tf_ctor(mrt_ctx *c, mrt_val **out, int nin, mrt_val *const *in)
{
    static const char *const F[] = { "cls", "num", "den", "Ts" };
    mrt_val *v[4], *s;
    int k, rc;
    if (in[0]->cls != MRT_DOUBLE || in[0]->cplx || in[1]->cls != MRT_DOUBLE || in[1]->cplx ||
        !all_finite(in[1]) || (nin == 3 && !is_rscalar(in[2]))) {
        return MRT_CF_NO;
    }
    v[0] = mrt_str(c, "tf");
    v[1] = cell1(c, reshaped(c, in[0], 1, in[0]->n));
    v[2] = cell1(c, reshaped(c, in[1], 1, in[1]->n));
    v[3] = nin == 3 ? mrt_ref(in[2]) : mrt_scalar(c, 0.0);
    if (!v[0] || !v[1] || !v[2] || !v[3]) {
        for (k = 0; k < 4; k++) {
            mrt_free(v[k]);
        }
        return MRT_ERR;
    }
    s = mkstruct(c, 4, F, v);
    if (!s) {
        return MRT_ERR;
    }
    rc = gw_model(c, "tf", out, 1, &s);
    mrt_free(s);
    return rc;
}

/* zeros / poles in complex conjugate pairs (ctrl_eval conj_pairs) */
static int conj_pairs(mrt_ctx *c, const mrt_val *v, int *ok)
{
    mrt_int n = v->n, j, k;
    const double *z;
    char *used;
    *ok = 1;
    if (!v->cplx) {
        return 0;
    }
    z = mrt_cx(v);
    used = (char *)calloc((size_t)(n > 0 ? n : 1), 1);
    if (!used) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (j = 0; j < n && *ok; j++) {
        if (z[2 * j + 1] == 0.0 || used[j]) {
            continue;
        }
        for (k = 0; k < n; k++) {
            if (!used[k] && k != j && z[2 * k] == z[2 * j] && z[2 * k + 1] == -z[2 * j + 1]) {
                break;
            }
        }
        if (k == n) {
            *ok = 0;
        } else {
            used[j] = used[k] = 1;
        }
    }
    free(used);
    return 0;
}

/* zpk(z, p, k[, Ts]): z, p double vectors (complex ones in conjugate
   pairs), k a real double scalar */
static int f_zpk_ctor(mrt_ctx *c, mrt_val **out, int nin, mrt_val *const *in)
{
    static const char *const F[] = { "cls", "z", "p", "k", "Ts" };
    mrt_val *v[5], *s;
    int k, rc, okz, okp;
    if (in[0]->cls != MRT_DOUBLE || in[1]->cls != MRT_DOUBLE || !is_rscalar(in[2]) ||
        (nin == 4 && !is_rscalar(in[3]))) {
        return MRT_CF_NO;
    }
    if (conj_pairs(c, in[0], &okz) || conj_pairs(c, in[1], &okp)) {
        return MRT_ERR;
    }
    if (!okz || !okp) {
        return MRT_CF_NO;
    }
    v[0] = mrt_str(c, "zpk");
    v[1] = cell1(c, reshaped(c, in[0], in[0]->n, 1));
    v[2] = cell1(c, reshaped(c, in[1], in[1]->n, 1));
    v[3] = mrt_ref(in[2]);
    v[4] = nin == 4 ? mrt_ref(in[3]) : mrt_scalar(c, 0.0);
    if (!v[0] || !v[1] || !v[2] || !v[4]) {
        for (k = 0; k < 5; k++) {
            mrt_free(v[k]);
        }
        return MRT_ERR;
    }
    s = mkstruct(c, 5, F, v);
    if (!s) {
        return MRT_ERR;
    }
    rc = gw_model(c, "zpk", out, 1, &s);
    mrt_free(s);
    return rc;
}

/* ---- margin: the entry with the smallest key ------------------------------------ */
/* min(key) as MATLAB: NaN skipped, the first on ties, index 1 if all NaN */
static mrt_int argmin(const double *key, mrt_int n)
{
    mrt_int i, best = -1;
    for (i = 0; i < n; i++) {
        if (!isnan(key[i]) && (best < 0 || key[i] < key[best])) {
            best = i;
        }
    }
    return best < 0 ? 0 : best;
}

static int pick(mrt_ctx *c, const mrt_val *S, const char *vname, const char *fname, int gain,
                mrt_val **v, mrt_val **w)
{
    const mrt_val *vals = sfield(S, vname), *fr = sfield(S, fname);
    double *key;
    mrt_int i, n;
    if (!vals || !fr || !is_rdbl(vals) || !is_rdbl(fr) || fr->n < vals->n) {
        return mrt_error(c, "ctrl:internal", "unexpected allmargin result");
    }
    n = vals->n;
    if (n == 0) {
        *v = mrt_scalar(c, INFINITY);
        *w = mrt_scalar(c, NAN);
        return *v && *w ? 0 : MRT_ERR;
    }
    key = (double *)malloc((size_t)n * sizeof(double));
    if (!key) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (i = 0; i < n; i++) {
        double x = mrt_re(vals)[i];
        if (!gain) {
            key[i] = fabs(x);
        } else if (x < 0.0) {
            key[i] = mrt__hypot(mrt_fd_log(-x), M_PI);    /* abs(log(x)), x < 0 */
        } else {
            key[i] = fabs(mrt_fd_log(x));
        }
    }
    i = argmin(key, n);
    free(key);
    *v = mrt_scalar(c, mrt_re(vals)[i]);
    *w = mrt_scalar(c, mrt_re(fr)[i]);
    return *v && *w ? 0 : MRT_ERR;
}

/* ---- x.prop ---------------------------------------------------------------------- */
/* the matrices and the sample time of an ss/tf/zpk object (ctrl_oget:
   the stored data; names as ctrl_props matches them, any letter case) */
int mrt__ctrl_fast_get(mrt_ctx *c, const mrt_val *a, const char *prop, mrt_val **out)
{
    static const char *const SS[] = { "A", "B", "C", "D", "E", NULL };
    static const char *const TF[] = { "Numerator", "Denominator", NULL };
    static const char *const TFA[] = { "num", "Numerator", "den", "Denominator", NULL };
    static const char *const ZPK[] = { "Z", "P", "K", NULL };
    const mrt_object *o;
    const char *const *list;
    const char *field = NULL;
    mrt_val *v;
    int kind = model_kind(a), k;
    (void)c;
    if (!kind) {
        return MRT_CF_NO;
    }
    o = (const mrt_object *)a->data;
    if (!o->p || o->p->cls != MRT_STRUCT || o->p->n != 1) {
        return MRT_CF_NO;
    }
    if (ci_equal(prop, "Ts")) {
        field = "Ts";
    } else {
        list = kind == 1 ? SS : (kind == 2 ? TF : ZPK);
        for (k = 0; list[k]; k++) {
            if (ci_equal(prop, list[k])) {
                field = list[k];
                break;
            }
        }
        for (k = 0; !field && kind == 2 && TFA[k]; k += 2) {
            if (ci_equal(prop, TFA[k])) {
                field = TFA[k + 1];
            }
        }
        if (!field || (kind == 1 && mrt__field_index(o->p, "delay") >= 0)) {
            return MRT_CF_NO;   /* other properties; channels of internal delays */
        }
        if (kind == 1 && field[0] == 'E') {
            field = "E";
        }
    }
    {
        static const char *const SSF[] = { "A", "B", "C", "D", "E" };
        static const char *const ZF[] = { "z", "p", "k" };
        const char *f = field;
        if (kind == 2 && !strcmp(field, "Numerator")) {
            f = "num";
        } else if (kind == 2 && !strcmp(field, "Denominator")) {
            f = "den";
        } else if (kind == 3 && strcmp(field, "Ts")) {
            f = ZF[field[0] == 'Z' ? 0 : (field[0] == 'P' ? 1 : 2)];
        } else if (kind == 1 && strcmp(field, "Ts")) {
            f = SSF[field[0] - 'A'];
        }
        v = sfield(o->p, f);
    }
    if (!v) {
        return MRT_CF_NO;
    }
    *out = mrt_ref(v);
    return 0;
}

/* ---- functions of one model whose result is not a model ------------------------- */
static int f_size(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in,
                  const mrt_val *p)
{
    mrt_int ny, nu;
    int k;
    data_dims(p, &ny, &nu);
    if (!strcmp(name, "size")) {
        if (nin == 1 && nout >= 2) {
            for (k = 0; k < nout; k++) {
                out[k] = mrt_scalar(c, k == 0 ? (double)ny : (k == 1 ? (double)nu : 1.0));
                if (!out[k]) {
                    return MRT_ERR;
                }
            }
            return 0;
        }
        if (nout != 1) {
            return MRT_CF_NO;
        }
        if (nin == 1) {
            out[0] = mrt_new2(c, MRT_DOUBLE, 0, 1, 2);
            if (!out[0]) {
                return MRT_ERR;
            }
            mrt_re(out[0])[0] = (double)ny;
            mrt_re(out[0])[1] = (double)nu;
            return 0;
        }
        if (nin == 2 && is_rscalar(in[1])) {
            double d = mrt_re(in[1])[0];
            if (!(d >= 1.0) || d != floor(d)) {
                return MRT_CF_NO;
            }
            out[0] = mrt_scalar(c, d == 1.0 ? (double)ny : (d == 2.0 ? (double)nu : 1.0));
            return out[0] ? 0 : MRT_ERR;
        }
        return MRT_CF_NO;
    }
    if (nin != 1 || nout != 1) {
        return MRT_CF_NO;
    }
    if (!strcmp(name, "length")) {
        out[0] = mrt_scalar(c, ny == 0 || nu == 0 ? 0.0 : (double)(ny > nu ? ny : nu));
    } else if (!strcmp(name, "numel")) {
        out[0] = mrt_scalar(c, 1.0);
    } else if (!strcmp(name, "ndims")) {
        out[0] = mrt_scalar(c, 2.0);
    } else {
        out[0] = mrt_bool_scalar(c, ny == 0 || nu == 0);
    }
    return out[0] ? 0 : MRT_ERR;
}

static int one_cell(mrt_ctx *c, const char *gop, int nargs, mrt_val *const *args, mrt_val **r)
{
    *r = NULL;
    if (gw(c, gop, 1, r, nargs, args)) {
        return MRT_ERR;
    }
    if ((*r)->cls != MRT_CELL) {
        mrt_free(*r);
        *r = NULL;
        return mrt_error(c, "ctrl:internal", "unexpected ctrl result");
    }
    return 0;
}

/* zero(sys): SISO zeros and gain of zpk(sys); MIMO invariant zeros */
static int f_zero(mrt_ctx *c, int nout, mrt_val **out, mrt_val *p)
{
    mrt_int ny, nu;
    data_dims(p, &ny, &nu);
    if (nout > 2 || (nout == 2 && !(ny == 1 && nu == 1))) {
        return MRT_CF_NO;
    }
    if (ny == 1 && nu == 1) {
        mrt_val *h = NULL, *z, *k;
        if (gw(c, "zpk", 1, &h, 1, &p)) {
            return MRT_ERR;
        }
        z = sfield(h, "z");
        k = sfield(h, "k");
        if (!z || z->cls != MRT_CELL || z->n < 1 || !k) {
            mrt_free(h);
            return mrt_error(c, "ctrl:internal", "unexpected ctrl result");
        }
        out[0] = mrt_ref(mrt_cells(z)[0]);
        if (nout == 2) {
            out[1] = mrt_ref(k);
        }
        mrt_free(h);
        return 0;
    } else {
        mrt_val *r;
        if (one_cell(c, "tzero", 1, &p, &r)) {
            return MRT_ERR;
        }
        out[0] = cell_at(r, 0);
        mrt_free(r);
        if (!out[0]) {
            return mrt_error(c, "ctrl:internal", "unexpected ctrl result");
        }
        return real_if(c, &out[0]);
    }
}

/* c2d(sys, Ts[, method]) / d2c(sys[, method]) without options */
static int f_disc(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in,
                  mrt_val *p)
{
    static const char *const M[] = { "zoh", "foh", "impulse", "tustin", "matched" };
    int c2d = name[0] == 'c', nfix = c2d ? 2 : 1, code = 0, k, rc;
    mrt_val *a[4], *Rs = NULL, *pc;
    char buf[16];
    if (nout != 1 || nin < nfix || nin > nfix + 1 || (c2d && !is_rscalar(in[1]))) {
        return MRT_CF_NO;
    }
    if (nin == nfix + 1) {
        if (in[nfix]->cls != MRT_CHAR || in[nfix]->n == 0 || in[nfix]->n >= (mrt_int)sizeof buf ||
            mrt_get_string(c, in[nfix], buf, sizeof buf)) {
            mrt_clear_error(c);
            return MRT_CF_NO;
        }
        for (code = 0; code < 5; code++) {
            if (ci_equal(buf, M[code])) {
                break;
            }
        }
        /* d2c: zoh, tustin, matched */
        if (code == 5 || (!c2d && (code == 1 || code == 2))) {
            return MRT_CF_NO;
        }
    }
    a[0] = p;
    k = 1;
    if (c2d) {
        a[k++] = in[1];
    }
    a[k] = mrt_scalar(c, (double)code);
    a[k + 1] = mrt_scalar(c, 0.0);
    rc = a[k] && a[k + 1] ? gw(c, name, 1, &Rs, k + 2, a) : MRT_ERR;
    mrt_free(a[k]);
    mrt_free(a[k + 1]);
    if (rc) {
        return MRT_ERR;
    }
    /* the result has the input class */
    pc = sfield(p, "cls");
    {
        mrt_val *rc_ = sfield(Rs, "cls");
        if (pc && rc_ && !mrt_chars_equal(pc, rc_)) {
            mrt_val *R2 = NULL;
            char cls[8];
            if (mrt_get_string(c, pc, cls, sizeof cls) || gw(c, cls, 1, &R2, 1, &Rs)) {
                mrt_free(Rs);
                return MRT_ERR;
            }
            mrt_free(Rs);
            Rs = R2;
        }
    }
    return wrap(c, Rs, name, nin, in, out);
}

/* step(sys[, t]) -> [y, t, x] */
static int f_step(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, mrt_val *p, int ss)
{
    mrt_val *a[3], *r;
    int rc;
    if (nout > 3 || (nout >= 3 && !ss) || nin > 2 || (nin == 2 && (in[1]->cls != MRT_DOUBLE || in[1]->cplx))) {
        return MRT_CF_NO;
    }
    a[0] = p;
    a[1] = nin == 2 ? reshaped(c, in[1], in[1]->n, 1) : mrt_ref(mrt_empty());
    a[2] = mrt_scalar(c, nout >= 3 ? 1.0 : 0.0);
    rc = a[1] && a[2] ? one_cell(c, "step", 3, a, &r) : MRT_ERR;
    mrt_free(a[1]);
    mrt_free(a[2]);
    if (rc) {
        return MRT_ERR;
    }
    return cell_outs(c, r, nout, out);
}

/* ssdata / tfdata(sys[, 'v']) / zpkdata(sys[, 'v']) */
static int f_data(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in,
                  mrt_val *p)
{
    static const char *const SSF[] = { "A", "B", "C", "D", "Ts" };
    static const char *const TFF[] = { "num", "den", "Ts" };
    static const char *const ZF[] = { "z", "p", "k", "Ts" };
    const char *const *F;
    int nf, v = 0, k;
    mrt_val *s = NULL;
    if (name[0] == 's') {
        F = SSF;
        nf = 5;
        if (nin != 1) {
            return MRT_CF_NO;
        }
    } else {
        F = name[0] == 't' ? TFF : ZF;
        nf = name[0] == 't' ? 3 : 4;
        if (nin == 2) {
            /* strcmp(a{2}, 'v') */
            if (in[1]->cls != MRT_CHAR || in[1]->n != 1 || in[1]->dim[0] != 1 || mrt_ch(in[1])[0] != 'v') {
                return MRT_CF_NO;
            }
            v = 1;
        } else if (nin != 1) {
            return MRT_CF_NO;
        }
    }
    if (nout > nf) {
        return MRT_CF_NO;
    }
    if (gw(c, name[0] == 's' ? "ss" : (name[0] == 't' ? "tf" : "zpk"), 1, &s, 1, &p)) {
        return MRT_ERR;
    }
    if (name[0] == 's') {
        const mrt_val *E = sfield(s, "E");
        if (!E || E->n) {
            mrt_free(s);       /* descriptor: the explicit form (the layer) */
            return MRT_CF_NO;
        }
    }
    for (k = 0; k < nf; k++) {
        if (!sfield(s, F[k])) {
            mrt_free(s);
            return mrt_error(c, "ctrl:internal", "unexpected ctrl result");
        }
    }
    if (v) {
        const mrt_val *z = sfield(s, F[0]), *q = sfield(s, F[1]);
        if (z->cls != MRT_CELL || z->n != 1 || q->cls != MRT_CELL || q->n != 1) {
            mrt_free(s);
            return MRT_CF_NO;     /* 'v' needs a SISO model: the layer's error */
        }
    }
    for (k = 0; k < nout; k++) {
        const mrt_val *x = sfield(s, F[k]);
        out[k] = mrt_ref(v && k < 2 ? mrt_cells(x)[0] : (mrt_val *)x);
    }
    mrt_free(s);
    return 0;
}

/* ---- dispatch ---------------------------------------------------------------------- */
int mrt__ctrl_fast(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *p = NULL, *a[4];
    int k;
    if (nout < 1 || nin < 1 || nin > 6) {
        return MRT_CF_NO;
    }
    switch (name[0]) {
    case 's':
        if (!strcmp(name, "ss")) {
            if (nout != 1) {
                return MRT_CF_NO;
            }
            if (nin == 4 || nin == 5) {
                return f_ss_ctor(c, out, nin, in);
            }
            goto convert;
        }
        if (!strcmp(name, "series")) {
            goto binary;
        }
        if (!strcmp(name, "size")) {
            goto sizes;
        }
        if (!strcmp(name, "ssdata")) {
            goto data;
        }
        if (!strcmp(name, "sigma")) {
            mrt_val *w;
            int rc;
            if (nin < 2 || nin > 3 || nout > 2 || !(p = model_data(in[0])) || in[1]->cls != MRT_DOUBLE ||
                in[1]->cplx || in[1]->n == 0 || (nin == 3 && !is_rscalar(in[2]))) {
                return MRT_CF_NO;
            }
            a[0] = p;
            a[1] = reshaped(c, in[1], 1, in[1]->n);
            a[2] = nin == 3 ? mrt_ref(in[2]) : mrt_scalar(c, 0.0);
            rc = a[1] && a[2] ? gw(c, "sigma", 1, out, 3, a) : MRT_ERR;
            w = a[1];
            mrt_free(a[2]);
            if (rc || nout < 2) {
                mrt_free(w);
                return rc;
            }
            out[1] = reshaped(c, w, w->n, 1);
            mrt_free(w);
            return out[1] ? 0 : MRT_ERR;
        }
        if (!strcmp(name, "stepinfo")) {
            double rel;
            if (nin != 1 || nout != 1 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            mrt__ctrl_settings(c);
            rel = c->release >= 2019.5 ? c->release : 2019.5;
            a[0] = p;
            a[1] = mrt_scalar(c, 0.02);
            a[2] = mrt_new2(c, MRT_DOUBLE, 0, 1, 2);
            a[3] = mrt_scalar(c, rel >= 2021.5 ? 1.0 : 0.0);
            if (a[1] && a[2] && a[3]) {
                mrt_re(a[2])[0] = 0.1;
                mrt_re(a[2])[1] = 0.9;
                k = gw(c, c->ctrl_mode ? "stepinfo_grid" : "stepinfo", 1, out, 4, a);
            } else {
                k = MRT_ERR;
            }
            mrt_free(a[1]);
            mrt_free(a[2]);
            mrt_free(a[3]);
            return k;
        }
        if (!strcmp(name, "step")) {
            if (!(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            return f_step(c, nout, out, nin, in, p, model_kind(in[0]) == 1);
        }
        return MRT_CF_NO;
    case 't':
        if (!strcmp(name, "tf")) {
            if (nout != 1) {
                return MRT_CF_NO;
            }
            if (nin == 2 || nin == 3) {
                return f_tf_ctor(c, out, nin, in);
            }
            goto convert;
        }
        if (!strcmp(name, "tzero")) {
            mrt_val *r;
            if (nin != 1 || nout > 2 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            if (one_cell(c, "tzero", 1, &p, &r)) {
                return MRT_ERR;
            }
            if (cell_outs(c, r, nout, out)) {
                return MRT_ERR;
            }
            return real_if(c, &out[0]);
        }
        if (!strcmp(name, "tfdata")) {
            goto data;
        }
        return MRT_CF_NO;
    case 'z':
        if (!strcmp(name, "zpk")) {
            if (nout != 1) {
                return MRT_CF_NO;
            }
            if (nin == 3 || nin == 4) {
                return f_zpk_ctor(c, out, nin, in);
            }
            goto convert;
        }
        if (!strcmp(name, "zero")) {
            if (nin != 1 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            return f_zero(c, nout, out, p);
        }
        if (!strcmp(name, "zpkdata")) {
            goto data;
        }
        return MRT_CF_NO;
    case 'p':
        if (!strcmp(name, "plus") || !strcmp(name, "parallel")) {
            goto binary;
        }
        if (!strcmp(name, "pole")) {
            goto unary_data;
        }
        return MRT_CF_NO;
    case 'm':
        if (!strcmp(name, "minus") || !strcmp(name, "mtimes")) {
            goto binary;
        }
        if (!strcmp(name, "mpower")) {
            double kk;
            if (nin != 2 || nout != 1 || !(p = model_data(in[0])) || !is_rscalar(in[1])) {
                return MRT_CF_NO;
            }
            kk = mrt_re(in[1])[0];
            if (!(fabs(kk) < 2147483647.0) || kk != floor(kk)) {
                return MRT_CF_NO;
            }
            a[0] = p;
            a[1] = in[1];
            return gw_named(c, "mpower", out, 2, a, name, nin, in);
        }
        if (!strcmp(name, "minreal")) {
            if (nin > 2 || nout != 1 || !(p = model_data(in[0])) ||
                (nin == 2 && (in[1]->cls != MRT_DOUBLE || in[1]->cplx))) {
                return MRT_CF_NO;
            }
            a[0] = p;
            if (nin == 2) {
                a[1] = in[1];
            }
            return gw_named(c, "minreal", out, nin, a, name, nin, in);
        }
        if (!strcmp(name, "margin")) {
            mrt_val *S = NULL, *gm = NULL, *wg = NULL, *pm = NULL, *wp = NULL;
            mrt_int ny, nu;
            if (nin != 1 || nout > 4 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            data_dims(p, &ny, &nu);
            if (ny != 1 || nu != 1) {
                return MRT_CF_NO;
            }
            if (gw(c, "allmargin", 1, &S, 1, &p)) {
                return MRT_ERR;
            }
            if (pick(c, S, "GainMargin", "GMFrequency", 1, &gm, &wg) ||
                pick(c, S, "PhaseMargin", "PMFrequency", 0, &pm, &wp)) {
                mrt_free(S);
                mrt_free(gm);
                mrt_free(wg);
                mrt_free(pm);
                mrt_free(wp);
                return MRT_ERR;
            }
            mrt_free(S);
            out[0] = gm;
            a[0] = pm;
            a[1] = wg;
            a[2] = wp;
            for (k = 1; k < 4; k++) {
                if (k < nout) {
                    out[k] = a[k - 1];
                } else {
                    mrt_free(a[k - 1]);
                }
            }
            return 0;
        }
        return MRT_CF_NO;
    case 'h':
        if (!strcmp(name, "horzcat")) {
            goto concat;
        }
        return MRT_CF_NO;
    case 'v':
        if (!strcmp(name, "vertcat")) {
            goto concat;
        }
        return MRT_CF_NO;
    case 'a':
        if (!strcmp(name, "append")) {
            goto concat;
        }
        if (!strcmp(name, "allmargin")) {
            if (nin != 1 || nout != 1 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            return gw(c, "allmargin", 1, out, 1, &p);
        }
        return MRT_CF_NO;
    case 'b':
        if (!strcmp(name, "blkdiag")) {
            goto concat;
        }
        if (!strcmp(name, "bandwidth")) {
            mrt_int ny, nu;
            int rc;
            if (nin > 2 || nout != 1 || !(p = model_data(in[0])) ||
                (nin == 2 && !(is_rscalar(in[1]) && mrt_re(in[1])[0] < 0.0))) {
                return MRT_CF_NO;
            }
            data_dims(p, &ny, &nu);
            if (ny != 1 || nu != 1) {
                return MRT_CF_NO;
            }
            a[0] = p;
            a[1] = nin == 2 ? mrt_ref(in[1]) : mrt_scalar(c, -3.0);
            rc = a[1] ? gw(c, "bandwidth", 1, out, 2, a) : MRT_ERR;
            mrt_free(a[1]);
            return rc;
        }
        return MRT_CF_NO;
    case 'c':
        if (!strcmp(name, "c2d")) {
            if (!(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            return f_disc(c, name, nout, out, nin, in, p);
        }
        return MRT_CF_NO;
    case 'f':
        if (!strcmp(name, "feedback")) {
            if (nout != 1 || (nin != 2 && nin != 3) || (nin == 3 && !is_rscalar(in[2]))) {
                return MRT_CF_NO;
            }
            if (!(a[0] = operand(in[0])) || !(a[1] = operand(in[1])) ||
                (!model_kind(in[0]) && !model_kind(in[1]))) {
                return MRT_CF_NO;
            }
            if (nin == 3) {
                a[2] = in[2];
            }
            return gw_named(c, "feedback", out, nin, a, name, nin, in);
        }
        if (!strcmp(name, "freqresp")) {
            mrt_val *w;
            int rc;
            if (nin != 2 || nout > 2 || !(p = model_data(in[0])) || in[1]->cls != MRT_DOUBLE ||
                in[1]->cplx || in[1]->n == 0) {
                return MRT_CF_NO;
            }
            a[0] = p;
            a[1] = in[1];
            rc = gw(c, "freqresp", 1, out, 2, a);
            if (rc || nout < 2) {
                return rc;
            }
            w = reshaped(c, in[1], in[1]->n, 1);
            if (!w) {
                mrt_free(out[0]);
                out[0] = NULL;
                return MRT_ERR;
            }
            out[1] = w;
            return 0;
        }
        return MRT_CF_NO;
    case 'e':
        if (!strcmp(name, "evalfr")) {
            const double *z;
            int rc;
            if (nin != 2 || nout != 1 || !(p = model_data(in[0])) || in[1]->cls != MRT_DOUBLE ||
                in[1]->n != 1) {
                return MRT_CF_NO;
            }
            z = (const double *)in[1]->data;
            a[0] = p;
            a[1] = mrt_scalar(c, z[0]);
            a[2] = mrt_scalar(c, in[1]->cplx ? z[1] : 0.0);
            rc = a[1] && a[2] ? gw(c, "evalfr", 1, out, 3, a) : MRT_ERR;
            mrt_free(a[1]);
            mrt_free(a[2]);
            /* if ~any(imag(Rs(:))), Rs = real(Rs) */
            return rc ? rc : real_if(c, &out[0]);
        }
        return MRT_CF_NO;
    case 'i':
        if (!strcmp(name, "isstable") || !strcmp(name, "isproper")) {
            goto unary_data;
        }
        if (!strcmp(name, "inv")) {
            goto unary_model;
        }
        if (!strcmp(name, "index")) {
            mrt_val *rows, *cols;
            mrt_int ny, nu;
            int no1, no2, rc;
            if (nin != 3 || nout != 1 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            data_dims(p, &ny, &nu);
            rows = subs_row(c, in[1], ny, &no1);
            cols = subs_row(c, in[2], nu, &no2);
            if (no1 || no2 || !rows || !cols) {
                mrt_free(rows);
                mrt_free(cols);
                return no1 || no2 ? MRT_CF_NO : MRT_ERR;
            }
            a[0] = p;
            a[1] = rows;
            a[2] = cols;
            rc = gw_named(c, "subsys", out, 3, a, name, nin, in);
            mrt_free(rows);
            mrt_free(cols);
            return rc;
        }
        if (!strcmp(name, "isempty")) {
            goto sizes;
        }
        return MRT_CF_NO;
    case 'u':
        if (!strcmp(name, "uminus")) {
            goto unary_model;
        }
        return MRT_CF_NO;
    case 'd':
        if (!strcmp(name, "dcgain")) {
            goto unary_data;
        }
        if (!strcmp(name, "d2c")) {
            if (!(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            return f_disc(c, name, nout, out, nin, in, p);
        }
        if (!strcmp(name, "damp")) {
            mrt_val *r;
            if (nin != 1 || nout > 3 || !(p = model_data(in[0]))) {
                return MRT_CF_NO;
            }
            if (one_cell(c, "damp", 1, &p, &r)) {
                return MRT_ERR;
            }
            if (cell_outs(c, r, nout, out)) {
                return MRT_ERR;
            }
            return nout >= 3 ? real_if(c, &out[2]) : 0;
        }
        return MRT_CF_NO;
    case 'l':
        if (!strcmp(name, "length")) {
            goto sizes;
        }
        return MRT_CF_NO;
    case 'n':
        if (!strcmp(name, "numel") || !strcmp(name, "ndims")) {
            goto sizes;
        }
        if (!strcmp(name, "norm")) {
            if (!(p = model_data(in[0])) || nin > 3) {
                return MRT_CF_NO;
            }
            if (nin == 1 || (nin == 2 && is_rscalar(in[1]) && mrt_re(in[1])[0] == 2.0)) {
                if (nout != 1) {
                    return MRT_CF_NO;
                }
                return gw(c, "norm2", 1, out, 1, &p);
            }
            if (nout > 2 || !((is_rscalar(in[1]) && mrt_re(in[1])[0] == INFINITY) ||
                              mrt_is_string(in[1], "inf")) ||
                (nin == 3 && !is_rscalar(in[2]))) {
                return MRT_CF_NO;
            }
            a[1] = nin == 3 ? mrt_ref(in[2]) : mrt_scalar(c, 1e-2);
            goto peak;
        }
        return MRT_CF_NO;
    case 'o':
        if (!strcmp(name, "order")) {
            goto unary_data;
        }
        return MRT_CF_NO;
    case 'g':
        if (!strcmp(name, "getPeakGain")) {
            if (!(p = model_data(in[0])) || nin > 3 || nout > 2) {
                return MRT_CF_NO;
            }
            if (nin >= 2 && !(is_rscalar(in[1]) || (is_rdbl(in[1]) && in[1]->n == 0))) {
                return MRT_CF_NO;
            }
            if (nin == 3 && (!is_rdbl(in[2]) || in[2]->n != 2)) {
                return MRT_CF_NO;
            }
            a[1] = nin >= 2 && in[1]->n ? mrt_ref(in[1]) : mrt_scalar(c, 1e-2);
            goto peak;
        }
        if (!strcmp(name, "getGainCrossover")) {
            mrt_val *r;
            int all = nin == 3 && mrt_is_string(in[2], "all");
            if (!(p = model_data(in[0])) || !(nin == 2 || all) || !is_rscalar(in[1]) ||
                nout > (all ? 2 : 1)) {
                return MRT_CF_NO;
            }
            a[0] = p;
            a[1] = in[1];
            if (!all) {
                return gw(c, "gaincross", 1, out, 2, a);
            }
            a[2] = mrt_scalar(c, 1.0);
            k = a[2] ? one_cell(c, "gaincross", 3, a, &r) : MRT_ERR;
            mrt_free(a[2]);
            return k ? MRT_ERR : cell_outs(c, r, nout, out);
        }
        return MRT_CF_NO;
    default:
        return MRT_CF_NO;
    }

convert:
    /* ss(sys), tf(sys), zpk(sys) */
    if (nin != 1 || !(p = model_data(in[0]))) {
        return MRT_CF_NO;
    }
    return gw_named(c, name, out, 1, &p, name, nin, in);

binary:
    /* two operands, one of them a model: ctrl_mex(op, P1, P2) */
    if (nin != 2 || nout != 1 || !(a[0] = operand(in[0])) || !(a[1] = operand(in[1])) ||
        (!model_kind(in[0]) && !model_kind(in[1]))) {
        return MRT_CF_NO;
    }
    return gw_named(c, name, out, 2, a, name, nin, in);

concat: {
    /* [s1, s2, ...], append / blkdiag: ctrl_mex(op, ...) pairwise */
    mrt_val *R = NULL, *x[2];
    const char *mop = !strcmp(name, "blkdiag") ? "append" : name;
    int any_model = 0;
    if (nin < 2 || nout != 1) {
        return MRT_CF_NO;
    }
    for (k = 0; k < nin; k++) {
        if (!operand(in[k])) {
            return MRT_CF_NO;
        }
        any_model |= model_kind(in[k]) != 0;
    }
    if (!any_model) {
        return MRT_CF_NO;
    }
    x[0] = operand(in[0]);
    x[1] = operand(in[1]);
    if (gw(c, mop, 1, &R, 2, x)) {
        return MRT_ERR;
    }
    for (k = 2; k < nin; k++) {
        mrt_val *R2 = NULL;
        x[0] = R;
        x[1] = operand(in[k]);
        if (gw(c, mop, 1, &R2, 2, x)) {
            mrt_free(R);
            return MRT_ERR;
        }
        mrt_free(R);
        R = R2;
    }
    return wrap(c, R, name, nin, in, out);
}

unary_model:
    if (nin != 1 || nout != 1 || !(p = model_data(in[0]))) {
        return MRT_CF_NO;
    }
    return gw_named(c, name, out, 1, &p, name, nin, in);

unary_data:
    if (nin != 1 || nout != 1 || !(p = model_data(in[0]))) {
        return MRT_CF_NO;
    }
    return gw(c, name, 1, out, 1, &p);

sizes:
    if (!(p = model_data(in[0]))) {
        return MRT_CF_NO;
    }
    return f_size(c, name, nout, out, nin, in, p);

data:
    if (!(p = model_data(in[0]))) {
        return MRT_CF_NO;
    }
    return f_data(c, name, nout, out, nin, in, p);

peak: {
    /* r = ctrl_mex('peakgain', p, tol, band); [r{1}, r{2}] */
    mrt_val *r = NULL;
    int rc;
    a[0] = p;
    a[2] = nin == 3 && !strcmp(name, "getPeakGain") ? in[2] : mrt_empty();
    if (!a[1]) {
        return MRT_ERR;
    }
    rc = one_cell(c, "peakgain", 3, a, &r);
    mrt_free(a[1]);
    if (rc) {
        return MRT_ERR;
    }
    return cell_outs(c, r, nout, out);
}
}
