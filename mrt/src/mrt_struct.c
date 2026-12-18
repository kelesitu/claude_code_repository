/*
 * mrt_struct.c - structures, cell arrays and functions applied over them:
 * struct, cell, fieldnames, isfield, getfield, setfield, rmfield,
 * orderfields, struct2cell, cell2struct, num2cell, cell2mat, deal,
 * cellfun, arrayfun, structfun, isa, cast, iscellstr, optimget, odeget,
 * optimset, odeset.
 */
#include "mrt_internal.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NAMELEN 256

static void *xcalloc(mrt_ctx *c, size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1u, sz);
    if (!p) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    return p;
}

static int is_charrow(const mrt_val *v)
{
    return v->cls == MRT_CHAR && v->nd == 2 && (v->dim[0] == 1 || v->n == 0);
}

/* text of a char row (ASCII; other code units become '?') */
static void text_of(const mrt_val *v, char *buf, size_t size)
{
    mrt_int k, n = v->n;
    if ((size_t)n >= size) {
        n = (mrt_int)size - 1;
    }
    for (k = 0; k < n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        buf[k] = ch < 128 ? (char)ch : '?';
    }
    buf[n] = 0;
}

static int valid_name(const char *s)
{
    size_t k, n = strlen(s);
    if (n == 0 || n > 63 || !((s[0] >= 'a' && s[0] <= 'z') || (s[0] >= 'A' && s[0] <= 'Z'))) {
        return 0;
    }
    for (k = 1; k < n; k++) {
        char ch = s[k];
        if (!((ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') || (ch >= '0' && ch <= '9') || ch == '_')) {
            return 0;
        }
    }
    return 1;
}

/* struct with s's fields reordered / reduced: field j of the result is
   field map[j] of s */
static mrt_val *struct_remap(mrt_ctx *c, const mrt_val *s, int nf, const int *map)
{
    const char **names = (const char **)xcalloc(c, (size_t)nf + 1, sizeof(char *));
    mrt_val *y;
    mrt_int i;
    int j;
    if (!names) {
        return NULL;
    }
    for (j = 0; j < nf; j++) {
        names[j] = s->fn[map[j]];
    }
    y = mrt_new_struct(c, s->nd, s->dim, nf, names);
    free(names);
    if (!y) {
        return NULL;
    }
    for (i = 0; i < s->n; i++) {
        for (j = 0; j < nf; j++) {
            mrt_val **d = (mrt_val **)y->data + i * nf + j;
            mrt_val *t = mrt_ref(((mrt_val **)s->data)[i * s->nf + map[j]]);
            mrt_free(*d);
            *d = t;
        }
    }
    return y;
}

/* ---- struct ------------------------------------------------------------------ */
int mrt_bi_struct(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nf, j, k, ref = -1, rc = MRT_ERR, nd = 2;
    mrt_int dim[MRT_MAXND], i;
    char **names = NULL;
    mrt_val *y = NULL;
    MRT_ARGS(0, -1, 1);
    dim[0] = dim[1] = 1;
    if (nin == 0) {
        return mrt__ret(out, mrt_new_struct(c, 2, dim, 0, NULL));
    }
    if (nin == 1) {
        if (in[0]->cls == MRT_STRUCT) {
            return mrt__ret(out, mrt_ref((mrt_val *)in[0]));
        }
        if (in[0]->cls == MRT_DOUBLE && in[0]->n == 0 && in[0]->nd == 2 && in[0]->dim[0] == 0 && in[0]->dim[1] == 0) {
            dim[0] = dim[1] = 0;
            return mrt__ret(out, mrt_new_struct(c, 2, dim, 0, NULL));
        }
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to struct from %s is not possible.",
                         mrt_class_name(in[0]));
    }
    if (nin % 2) {
        return mrt_error(c, "MATLAB:struct:fieldValuePairs", "Field and value input arguments must come in pairs.");
    }
    nf = nin / 2;
    names = (char **)xcalloc(c, (size_t)nf, sizeof(char *));
    if (!names) {
        return MRT_ERR;
    }
    for (j = 0; j < nf; j++) {
        const mrt_val *v = in[2 * j + 1];
        names[j] = (char *)xcalloc(c, NAMELEN, 1);
        if (!names[j]) {
            goto done;
        }
        if (!is_charrow(in[2 * j])) {
            mrt_error(c, "MATLAB:Cell2Struct:NonStringFieldNames", "Field names must be non-empty character vectors or a string scalars.");
            goto done;
        }
        text_of(in[2 * j], names[j], NAMELEN);
        if (!valid_name(names[j])) {
            mrt_error(c, "MATLAB:Cell2Struct:InvalidFieldName", "Invalid field name \"%s\".", names[j]);
            goto done;
        }
        for (k = 0; k < j; k++) {
            if (strcmp(names[k], names[j]) == 0) {
                mrt_error(c, "MATLAB:DuplicateFieldName", "Duplicate field name \"%s\"", names[j]);
                goto done;
            }
        }
        if (v->cls == MRT_CELL && v->n != 1) {
            if (ref < 0) {
                ref = j;
                nd = v->nd;
                for (k = 0; k < nd; k++) {
                    dim[k] = v->dim[k];
                }
            } else if (!mrt_same_size(v, in[2 * ref + 1])) {
                mrt_error(c, "MATLAB:StructConversion:DimensionMismatch",
                          "Array dimensions of input '%d' must match those of input '%d', or be scalar.", 2 * j + 2,
                          2 * ref + 2);
                goto done;
            }
        }
    }
    y = mrt_new_struct(c, nd, dim, nf, (const char *const *)names);
    if (!y) {
        goto done;
    }
    for (i = 0; i < y->n; i++) {
        for (j = 0; j < nf; j++) {
            const mrt_val *v = in[2 * j + 1];
            mrt_val **d = (mrt_val **)y->data + i * nf + j;
            mrt_val *t;
            if (v->cls == MRT_CELL) {
                t = mrt_ref(mrt_cells(v)[v->n == 1 ? 0 : i]);
            } else {
                t = mrt_ref((mrt_val *)v);
            }
            mrt_free(*d);
            *d = t;
        }
    }
    rc = 0;
done:
    if (names) {
        for (j = 0; j < nf; j++) {
            free(names[j]);
        }
        free(names);
    }
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- cell ----------------------------------------------------------------------- */
int mrt_bi_cell(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int nd, k, cplx;
    mrt_int dim[MRT_MAXND];
    mrt_cls cls;
    MRT_ARGS(0, -1, 1);
    for (k = 0; k < nin; k++) {
        if (!MRT_IS_NUM(in[k]->cls) && in[k]->cls != MRT_LOGICAL) {
            return mrt_error(c, "MATLAB:cell:invalidInput", "Input must be a numeric scalar or vector.");
        }
    }
    if (mrt__size_args(c, nin, in, MRT_DOUBLE, 0, "", "", &nd, dim, &cls, &cplx)) {
        return MRT_ERR;
    }
    return mrt__ret(out, mrt_new(c, MRT_CELL, 0, nd, dim));
}

/* ---- field queries ---------------------------------------------------------------- */
int mrt_bi_fieldnames(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    int j;
    MRT_ARGS(1, 2, 1);
    s = in[0];
    if (s->cls != MRT_STRUCT) {
        return mrt_error(c, "MATLAB:fieldnames:InvalidInput",
                         "Invalid input argument of type '%s'. Input must be a structure or a Java or COM object.",
                         mrt_class_name(s));
    }
    y = mrt_new2(c, MRT_CELL, 0, s->nf, 1);
    if (!y) {
        return MRT_ERR;
    }
    for (j = 0; j < s->nf; j++) {
        mrt_val *t = mrt_str(c, s->fn[j]);
        if (!t) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_free(mrt_cells(y)[j]);
        mrt_cells(y)[j] = t;
    }
    return mrt__ret(out, y);
}

int mrt_bi_isfield(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s, *f;
    char name[NAMELEN];
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(2, 2, 1);
    s = in[0];
    f = in[1];
    if (s->cls != MRT_STRUCT || (f->cls != MRT_CHAR && f->cls != MRT_CELL)) {
        return mrt__ret(out, mrt_bool_scalar(c, 0));
    }
    if (f->cls == MRT_CHAR) {
        if (!is_charrow(f)) {
            return mrt__ret(out, mrt_bool_scalar(c, 0));
        }
        text_of(f, name, sizeof name);
        return mrt__ret(out, mrt_bool_scalar(c, mrt__field_index(s, name) >= 0));
    }
    y = mrt__like(c, f, MRT_LOGICAL, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < f->n; k++) {
        const mrt_val *e = mrt_cells(f)[k];
        int hit = 0;
        if (is_charrow(e)) {
            text_of(e, name, sizeof name);
            hit = mrt__field_index(s, name) >= 0;
        }
        mrt_lg(y)[k] = (mrt_bool)hit;
    }
    return mrt__ret(out, y);
}

/* levels of getfield/setfield: names and {subscripts} */
static int field_levels(mrt_ctx *c, int n, mrt_val *const *a, mrt_level *lev, char (*names)[NAMELEN])
{
    int k;
    for (k = 0; k < n; k++) {
        if (a[k]->cls == MRT_CELL) {
            lev[k].kind = MRT_LV_PAREN;
            lev[k].ns = (int)a[k]->n;
            lev[k].s = mrt_cells(a[k]);
            lev[k].field = NULL;
        } else if (is_charrow(a[k])) {
            text_of(a[k], names[k], NAMELEN);
            lev[k].kind = MRT_LV_FIELD;
            lev[k].ns = 0;
            lev[k].s = NULL;
            lev[k].field = names[k];
        } else {
            return mrt_error(c, "MATLAB:getfield:InvalidFieldName",
                             "Field names must be character vectors or string scalars.");
        }
    }
    return 0;
}

int mrt_bi_getfield(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_level *lev;
    char (*names)[NAMELEN];
    mrt_val *list = NULL, *y = NULL;
    int rc;
    MRT_ARGS(2, -1, 1);
    lev = (mrt_level *)xcalloc(c, (size_t)nin, sizeof(mrt_level));
    names = (char (*)[NAMELEN])xcalloc(c, (size_t)nin, NAMELEN);
    if (!lev || !names) {
        free(lev);
        free(names);
        return MRT_ERR;
    }
    rc = field_levels(c, nin - 1, in + 1, lev, names);
    if (!rc) {
        rc = mrt_subsref_chain(c, in[0], nin - 1, lev, &list);
    }
    if (!rc) {
        if (list->n == 0) {
            rc = mrt_error(c, "MATLAB:needMoreRhsOutputs", "Insufficient number of outputs from right hand side of "
                                                           "equal sign to satisfy assignment.");
        } else {
            y = mrt_ref(mrt_cells(list)[0]);
        }
    }
    mrt_free(list);
    free(lev);
    free(names);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_setfield(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_level *lev;
    char (*names)[NAMELEN];
    mrt_val *y;
    int rc;
    MRT_ARGS(3, -1, 1);
    lev = (mrt_level *)xcalloc(c, (size_t)nin, sizeof(mrt_level));
    names = (char (*)[NAMELEN])xcalloc(c, (size_t)nin, NAMELEN);
    if (!lev || !names) {
        free(lev);
        free(names);
        return MRT_ERR;
    }
    y = mrt_ref((mrt_val *)in[0]);
    rc = field_levels(c, nin - 2, in + 1, lev, names);
    if (!rc) {
        rc = mrt_subsasgn_chain(c, &y, nin - 2, lev, in[nin - 1]);
    }
    free(lev);
    free(names);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_rmfield(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s, *f;
    int *drop = NULL, *map = NULL, j, nk = 0, rc = MRT_ERR;
    char name[NAMELEN];
    mrt_int k, nn;
    mrt_val *y = NULL;
    MRT_ARGS(2, 2, 1);
    s = in[0];
    f = in[1];
    if (s->cls != MRT_STRUCT) {
        return mrt_error(c, "MATLAB:rmfield:Arg1NotStructArray", "First argument must be a structure array.");
    }
    if (!is_charrow(f) && f->cls != MRT_CELL) {
        return mrt_error(c, "MATLAB:rmfield:InvalidFieldname",
                         "Field names must be specified as character vectors or a cell array of character vectors.");
    }
    drop = (int *)xcalloc(c, (size_t)s->nf + 1, sizeof(int));
    map = (int *)xcalloc(c, (size_t)s->nf + 1, sizeof(int));
    if (!drop || !map) {
        goto done;
    }
    nn = f->cls == MRT_CELL ? f->n : 1;
    for (k = 0; k < nn; k++) {
        const mrt_val *e = f->cls == MRT_CELL ? mrt_cells(f)[k] : f;
        if (!is_charrow(e)) {
            mrt_error(c, "MATLAB:rmfield:InvalidFieldname",
                      "Field names must be specified as character vectors or a cell array of character vectors.");
            goto done;
        }
        text_of(e, name, sizeof name);
        j = mrt__field_index(s, name);
        if (j < 0) {
            mrt_error(c, "MATLAB:rmfield:InvalidFieldname", "A field named '%s' doesn't exist.", name);
            goto done;
        }
        drop[j] = 1;
    }
    for (j = 0; j < s->nf; j++) {
        if (!drop[j]) {
            map[nk++] = j;
        }
    }
    y = struct_remap(c, s, nk, map);
    if (y) {
        rc = 0;
    }
done:
    free(drop);
    free(map);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* field order by code unit (a stable insertion sort; thread-safe) */
static void sort_names(const mrt_val *s, int *map)
{
    int i, j;
    for (i = 1; i < s->nf; i++) {
        int t = map[i];
        for (j = i; j > 0 && strcmp(s->fn[map[j - 1]], s->fn[t]) > 0; j--) {
            map[j] = map[j - 1];
        }
        map[j] = t;
    }
}

int mrt_bi_orderfields(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    int *map, j, rc = MRT_ERR;
    char name[NAMELEN];
    mrt_val *y = NULL, *p = NULL;
    MRT_ARGS(1, 2, 2);
    s = in[0];
    if (s->cls != MRT_STRUCT) {
        return mrt_error(c, "MATLAB:orderfields:arg1NotStruct", "First argument must be a struct.");
    }
    map = (int *)xcalloc(c, (size_t)s->nf + 1, sizeof(int));
    if (!map) {
        return MRT_ERR;
    }
    for (j = 0; j < s->nf; j++) {
        map[j] = j;
    }
    if (nin == 1) {
        sort_names(s, map);
    } else {
        const mrt_val *o = in[1];
        int ok = 1;
        mrt_int n = o->cls == MRT_STRUCT ? o->nf : o->n;
        if (n != s->nf) {
            ok = 0;
        }
        for (j = 0; ok && j < s->nf; j++) {
            int src = -1;
            if (o->cls == MRT_STRUCT) {
                src = mrt__field_index(s, o->fn[j]);
            } else if (o->cls == MRT_CELL) {
                if (is_charrow(mrt_cells(o)[j])) {
                    text_of(mrt_cells(o)[j], name, sizeof name);
                    src = mrt__field_index(s, name);
                }
            } else if (o->cls == MRT_DOUBLE && !o->cplx) {
                double v = mrt_re(o)[j];
                if (v == floor(v) && v >= 1 && v <= s->nf) {
                    src = (int)v - 1;
                }
            }
            if (src < 0) {
                ok = 0;
            } else {
                int t;
                for (t = 0; t < j; t++) {
                    if (map[t] == src) {
                        ok = 0;
                    }
                }
                map[j] = src;
            }
        }
        if (!ok) {
            mrt_error(c, "MATLAB:orderfields:InvalidInput",
                      "Second argument must be a struct, a cell array of character vectors, or a permutation vector "
                      "matching the fields of the first argument.");
            goto done;
        }
    }
    y = struct_remap(c, s, s->nf, map);
    if (!y) {
        goto done;
    }
    if (nout >= 2) {
        p = mrt_new2(c, MRT_DOUBLE, 0, s->nf, 1);
        if (!p) {
            goto done;
        }
        for (j = 0; j < s->nf; j++) {
            mrt_re(p)[j] = map[j] + 1;
        }
        out[1] = p;
        p = NULL;
    }
    rc = 0;
done:
    free(map);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- conversions between structs and cells ---------------------------------------------- */
int mrt_bi_struct2cell(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_int dim[MRT_MAXND], i;
    int k, nd, j;
    mrt_val *y;
    MRT_ARGS(1, 1, 1);
    s = in[0];
    if (s->cls != MRT_STRUCT) {
        return mrt_error(c, "MATLAB:struct2cell:InvalidInput", "Input must be a structure.");
    }
    nd = s->nd + 1;
    if (nd > MRT_MAXND) {
        return mrt_error(c, "mrt:notImplemented", "struct2cell beyond %d dimensions is not implemented.",
                         MRT_MAXND - 1);
    }
    dim[0] = s->nf;
    for (k = 0; k < s->nd; k++) {
        dim[k + 1] = s->dim[k];
    }
    y = mrt_new(c, MRT_CELL, 0, nd, dim);
    if (!y) {
        return MRT_ERR;
    }
    for (i = 0; i < s->n; i++) {
        for (j = 0; j < s->nf; j++) {
            mrt_val **d = mrt_cells(y) + i * s->nf + j;
            mrt_val *t = mrt_ref(((mrt_val **)s->data)[i * s->nf + j]);
            mrt_free(*d);
            *d = t;
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_cell2struct(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *cv, *f;
    double dd = 1;
    int dm, nf = 0, j, k, ndc, nro = 0, rc = MRT_ERR;
    char **names = NULL;
    mrt_int dimc[MRT_MAXND + 1], dimo[MRT_MAXND], i;
    mrt_val *y = NULL;
    MRT_ARGS(2, 3, 1);
    cv = in[0];
    f = in[1];
    if (cv->cls != MRT_CELL) {
        return mrt_error(c, "MATLAB:cell2struct:ArgNotCellArray", "First argument must be a cell array.");
    }
    if (nin == 3 && (mrt_get_double(c, in[2], &dd) || dd != floor(dd) || dd < 1 || dd > MRT_MAXND)) {
        return mrt_error(c, "MATLAB:cell2struct:InvalidDim", "Dimension must be a positive integer scalar.");
    }
    dm = (int)dd - 1;
    ndc = cv->nd > dm + 1 ? cv->nd : dm + 1;
    mrt__dims(cv, ndc, dimc);
    /* field names: char row/matrix (one per row) or cell of char rows */
    if (f->cls == MRT_CHAR) {
        nf = f->n ? (int)f->dim[0] : 0;
    } else if (f->cls == MRT_CELL) {
        nf = (int)f->n;
    } else {
        return mrt_error(c, "MATLAB:Cell2Struct:NonStringFieldNames",
                         "Field names must be non-empty character vectors or a string scalars.");
    }
    names = (char **)xcalloc(c, (size_t)nf + 1, sizeof(char *));
    if (!names) {
        return MRT_ERR;
    }
    for (j = 0; j < nf; j++) {
        names[j] = (char *)xcalloc(c, NAMELEN, 1);
        if (!names[j]) {
            goto done;
        }
        if (f->cls == MRT_CHAR) {
            mrt_int w = f->n / f->dim[0], q;
            for (q = 0; q < w && q < NAMELEN - 1; q++) {
                mrt_char ch = mrt_ch(f)[j + q * f->dim[0]];
                names[j][q] = ch < 128 ? (char)ch : '?';
            }
            names[j][q] = 0;
            for (q = (mrt_int)strlen(names[j]); q > 0 && names[j][q - 1] == ' '; q--) {
                names[j][q - 1] = 0;
            }
        } else {
            if (!is_charrow(mrt_cells(f)[j])) {
                mrt_error(c, "MATLAB:Cell2Struct:NonStringFieldNames",
                          "Field names must be non-empty character vectors or a string scalars.");
                goto done;
            }
            text_of(mrt_cells(f)[j], names[j], NAMELEN);
        }
        if (!valid_name(names[j])) {
            mrt_error(c, "MATLAB:Cell2Struct:InvalidFieldName", "Invalid field name \"%s\".", names[j]);
            goto done;
        }
    }
    if (dimc[dm] != nf) {
        mrt_error(c, "MATLAB:Cell2Struct:NumberOfNamesMismatch",
                  "Number of field names must match number of fields in new structure.");
        goto done;
    }
    for (k = 0; k < ndc; k++) {
        if (k != dm) {
            dimo[nro++] = dimc[k];
        }
    }
    while (nro > 1 && dimo[nro - 1] == 1) {
        nro--;
    }
    if (nro == 0) {
        dimo[nro++] = 1;
    }
    if (nro == 1) {
        dimo[nro++] = 1;
    }
    y = mrt_new_struct(c, nro, dimo, nf, (const char *const *)names);
    if (!y) {
        goto done;
    }
    for (i = 0; i < cv->n; i++) {
        /* subscript along dm and the linear index over the other dims */
        mrt_int r = i, o = 0, mul = 1, sub = 0;
        for (k = 0; k < ndc; k++) {
            mrt_int s = r % dimc[k];
            r /= dimc[k];
            if (k == dm) {
                sub = s;
            } else {
                o += s * mul;
                mul *= dimc[k];
            }
        }
        {
            mrt_val **d = (mrt_val **)y->data + o * nf + sub;
            mrt_val *t = mrt_ref(mrt_cells(cv)[i]);
            mrt_free(*d);
            *d = t;
        }
    }
    rc = 0;
done:
    for (j = 0; j < nf; j++) {
        free(names[j]);
    }
    free(names);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* one element of a (as a 1x1 value of its class; cells: a 1x1 cell) */
static mrt_val *element(mrt_ctx *c, const mrt_val *a, mrt_int k)
{
    mrt_int one[2] = { 1, 1 };
    mrt_val *y;
    if (a->cls == MRT_FUNC) {
        return mrt_ref((mrt_val *)a);
    }
    y = mrt__new_as(c, a, a->cplx, 2, one);
    if (!y) {
        return NULL;
    }
    mrt__elcpy(y, 0, a, k, 1);
    return y;
}

int mrt_bi_num2cell(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 2, 1);
    a = in[0];
    if (nin == 2) {
        int keep[MRT_MAXND], nd, j, cplx = a->cls == MRT_DOUBLE && a->cplx;
        mrt_int da[MRT_MAXND], dy[MRT_MAXND], db[MRT_MAXND], i;
        const mrt_val *dv = in[1];
        for (j = 0; j < MRT_MAXND; j++) {
            keep[j] = 0;
        }
        nd = a->nd;
        for (k = 0; k < dv->n; k++) {
            double v = mrt__getd(dv, k);
            if (dv->cls == MRT_CHAR || v != floor(v) || v < 1 || v > MRT_MAXND) {
                return mrt_error(c, "MATLAB:num2cell:InvalidDimensions", "Dimensions must be positive integers.");
            }
            keep[(int)v - 1] = 1;
            if ((int)v > nd) {
                nd = (int)v;
            }
        }
        mrt__dims(a, nd, da);
        for (j = 0; j < nd; j++) {
            dy[j] = keep[j] ? 1 : da[j];
            db[j] = keep[j] ? da[j] : 1;
        }
        y = mrt_new(c, MRT_CELL, 0, nd, dy);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < y->n; k++) {
            mrt_val *b = mrt__new_as(c, a, cplx, nd, db);
            mrt_int sy[MRT_MAXND], r = k;
            if (!b) {
                mrt_free(y);
                return MRT_ERR;
            }
            for (j = 0; j < nd; j++) {
                sy[j] = r % dy[j];
                r /= dy[j];
            }
            for (i = 0; i < b->n; i++) {
                /* subscripts: block index along kept dims, cell index along the others */
                mrt_int rb = i, src = 0, mul = 1;
                for (j = 0; j < nd; j++) {
                    mrt_int s = keep[j] ? rb % db[j] : sy[j];
                    if (keep[j]) {
                        rb /= db[j];
                    }
                    src += s * mul;
                    mul *= da[j];
                }
                mrt__elcpy(b, i, a, src, 1);
            }
            mrt_free(mrt_cells(y)[k]);
            mrt_cells(y)[k] = b;
        }
        return mrt__ret(out, y);
    }
    y = mrt__like(c, a, MRT_CELL, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < a->n; k++) {
        mrt_val *e = element(c, a, k);
        if (!e) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_free(mrt_cells(y)[k]);
        mrt_cells(y)[k] = e;
    }
    return mrt__ret(out, y);
}

/* cell2mat: concatenate the contents along the last cell dimension
   first, then the earlier ones */
int mrt_bi_cell2mat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *cv;
    mrt_val **cur = NULL, **nxt = NULL, *y = NULL;
    mrt_int dim[MRT_MAXND], n, k, i;
    int nd, d, rc = MRT_ERR;
    MRT_ARGS(1, 1, 1);
    cv = in[0];
    if (cv->cls != MRT_CELL) {
        return mrt_error(c, "MATLAB:cellRefFromNonCell", "Brace indexing is not supported for variables of this type.");
    }
    if (cv->n == 0) {
        mrt_int z[2] = { 0, 0 };
        return mrt__ret(out, mrt_new(c, MRT_DOUBLE, 0, 2, z));
    }
    for (k = 0; k < cv->n; k++) {
        const mrt_val *e = mrt_cells(cv)[k];
        if (e->cls == MRT_CELL || e->cls == MRT_FUNC) {
            return mrt_error(c, "MATLAB:cell2mat:UnsupportedCellContent",
                             "CELL2MAT does not support cell arrays containing cell arrays or objects.");
        }
        if (e->cls != mrt_cells(cv)[0]->cls) {
            return mrt_error(c, "MATLAB:cell2mat:MixedDataTypes",
                             "All contents of the input cell array must be of the same data type.");
        }
    }
    if (cv->n == 1) {
        return mrt__ret(out, mrt_ref(mrt_cells(cv)[0]));
    }
    nd = cv->nd;
    for (d = 0; d < nd; d++) {
        dim[d] = cv->dim[d];
    }
    n = cv->n;
    cur = (mrt_val **)xcalloc(c, (size_t)n, sizeof(mrt_val *));
    nxt = (mrt_val **)xcalloc(c, (size_t)n, sizeof(mrt_val *));
    if (!cur || !nxt) {
        goto done;
    }
    for (k = 0; k < n; k++) {
        cur[k] = mrt_ref(mrt_cells(cv)[k]);
    }
    for (d = nd - 1; d >= 0; d--) {
        /* collapse dimension d: blocks with equal subscripts in the
           earlier dims, gathered along d */
        mrt_int inner = 1, cnt = dim[d], m;
        mrt_val **grp = (mrt_val **)xcalloc(c, (size_t)cnt, sizeof(mrt_val *));
        if (!grp) {
            goto done;
        }
        for (k = 0; k < d; k++) {
            inner *= dim[k];
        }
        m = n / cnt;
        for (k = 0; k < m; k++) {
            mrt_int lo = k % inner, hi = k / inner;
            for (i = 0; i < cnt; i++) {
                grp[i] = cur[lo + i * inner + hi * inner * cnt];
            }
            if (mrt_cat(c, d, (int)cnt, grp, &nxt[k])) {
                free(grp);
                goto done;
            }
        }
        free(grp);
        for (k = 0; k < n; k++) {
            mrt_free(cur[k]);
            cur[k] = NULL;
        }
        for (k = 0; k < m; k++) {
            cur[k] = nxt[k];
            nxt[k] = NULL;
        }
        n = m;
        dim[d] = 1;
    }
    y = cur[0];
    cur[0] = NULL;
    rc = 0;
done:
    if (cur) {
        for (k = 0; k < cv->n; k++) {
            mrt_free(cur[k]);
        }
    }
    if (nxt) {
        for (k = 0; k < cv->n; k++) {
            mrt_free(nxt[k]);
        }
    }
    free(cur);
    free(nxt);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_deal(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int k, no = nout > 0 ? nout : 1;
    MRT_ARGS(1, -1, -1);
    if (nin != 1 && nin != no) {
        return mrt_error(c, "MATLAB:deal:narginNargoutMismatch",
                         "The number of outputs should match the number of inputs.");
    }
    for (k = 0; k < no; k++) {
        out[k] = mrt_ref((mrt_val *)in[nin == 1 ? 0 : k]);
    }
    return 0;
}

/* ---- optimget, odeget --------------------------------------------------------------- */
/* is the field name fn equal to the name argument v, ignoring case, as
   strcmpi(fn, v) in a condition: a char row, or any other value through
   strcmpi (true when the result is non-empty and all true) */
static int option_name_is(mrt_ctx *c, const char *fn, const mrt_val *v, int *hit)
{
    mrt_val *args[2], *r = NULL;
    mrt_int k;
    int rc;
    *hit = 0;
    if (v->cls == MRT_CHAR && v->nd == 2 && v->dim[0] == 1) {
        size_t n = strlen(fn);
        if ((size_t)v->n != n) {
            return 0;
        }
        for (k = 0; k < v->n; k++) {
            mrt_char ch = mrt_ch(v)[k];
            int a = (unsigned char)fn[k];
            if (ch >= 128 || tolower(a) != tolower((int)ch)) {
                return 0;
            }
        }
        *hit = 1;
        return 0;
    }
    args[0] = mrt_str(c, fn);
    if (!args[0]) {
        return MRT_ERR;
    }
    args[1] = (mrt_val *)v;
    rc = mrt_bi_strcmpi(c, 1, &r, 2, args);
    mrt_free(args[0]);
    if (rc) {
        return MRT_ERR;
    }
    *hit = r->n > 0;
    for (k = 0; k < r->n; k++) {
        if (!mrt_lg(r)[k]) {
            *hit = 0;
        }
    }
    mrt_free(r);
    return 0;
}

/* v = optimget(o, name, def): the first field of the structure o whose
   name is name ignoring case, unless it is empty; else def ([] if
   omitted). Not a structure, or empty (as MATLAB's []): def. A
   structure array gives its first element's field, as MATLAB's
   value = o.(name) does. */
static int option_get(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *o;
    mrt_val *def;
    int j, hit;
    MRT_ARGS(2, 3, 1);
    o = in[0];
    def = nin > 2 ? in[2] : mrt_empty();
    if (o->cls == MRT_STRUCT && o->n > 0) {
        for (j = 0; j < o->nf; j++) {
            if (option_name_is(c, o->fn[j], in[1], &hit)) {
                return MRT_ERR;
            }
            if (hit) {
                /* MATLAB reads value = options.(name): the first element
                   of a structure array */
                const mrt_val *w = mrt_cells(o)[j];
                return mrt__ret(out, mrt_ref((mrt_val *)(w->n == 0 ? def : w)));
            }
        }
    }
    return mrt__ret(out, mrt_ref(def));
}

int mrt_bi_optimget(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return option_get(c, nout, out, nin, in);
}

int mrt_bi_odeget(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return option_get(c, nout, out, nin, in);
}

/* o = optimset(...) / odeset(...) as MATLAB's optimset.m (with the
   Optimization Toolbox installed) and odeset.m. o is a 1-by-1 structure
   with every option name in MATLAB's order, values []. The leading
   arguments up to the first char one are structures (or empty values):
   each sets the options that are its field names in the same case (other
   fields are passed over) to the values of its first element that are
   not empty. Then name-value pairs: a name is a char row naming one
   option ignoring case, or the start of one name (an exact name wins over
   longer ones). optimset makes a char value lower case without trailing
   blanks and checks the values of MATLAB's own options (Display, TolX,
   ...); optimset(name) with one char or function handle argument gives
   that function's default options. The library files (ipcl_optimset.m,
   ipcl_odeset.m) run when a model object is an argument or a value. */
static const char *const OPTIMSET_NAMES[] = {
    "Display", "MaxFunEvals", "MaxIter", "TolFun", "TolX", "FunValCheck", "OutputFcn", "PlotFcns",
    "ActiveConstrTol", "Algorithm", "AlwaysHonorConstraints", "DerivativeCheck", "Diagnostics",
    "DiffMaxChange", "DiffMinChange", "FinDiffRelStep", "FinDiffType", "GoalsExactAchieve", "GradConstr",
    "GradObj", "HessFcn", "Hessian", "HessMult", "HessPattern", "HessUpdate", "InitBarrierParam",
    "InitTrustRegionRadius", "Jacobian", "JacobMult", "JacobPattern", "LargeScale", "MaxNodes", "MaxPCGIter",
    "MaxProjCGIter", "MaxSQPIter", "MaxTime", "MeritFunction", "MinAbsMax", "NoStopIfFlatInfeas",
    "ObjectiveLimit", "PhaseOneTotalScaling", "Preconditioner", "PrecondBandWidth", "RelLineSrchBnd",
    "RelLineSrchBndDuration", "ScaleProblem", "SubproblemAlgorithm", "TolCon", "TolConSQP", "TolGradCon",
    "TolPCG", "TolProjCG", "TolProjCGAbs", "TypicalX", "UseParallel"
};
static const char *const ODESET_NAMES[] = {
    "AbsTol", "BDF", "Events", "InitialStep", "Jacobian", "JConstant", "JPattern", "Mass", "MassSingular",
    "MaxOrder", "MaxStep", "NonNegative", "NormControl", "OutputFcn", "OutputSel", "Refine", "RelTol",
    "Stats", "Vectorized", "MStateDependence", "MvPattern", "InitialSlope"
};
#define OPTSET_MAXN 64

/* the option a char row names (MATLAB's strmatch on the lower-case
   names): its index, or -1 with no match, -2 with several (hit[0..nh-1]) */
static int optset_match(const char *const *names, int nn, const mrt_val *v, int *hit, int *nh)
{
    int j, exact = -1, nexact = 0;
    mrt_int k;
    *nh = 0;
    for (j = 0; j < nn; j++) {
        const char *p = names[j];
        if ((mrt_int)strlen(p) < v->n) {
            continue;
        }
        for (k = 0; k < v->n; k++) {
            mrt_char ch = mrt_ch(v)[k];
            if (ch >= 128 || tolower((unsigned char)p[k]) != tolower((int)ch)) {
                break;
            }
        }
        if (k == v->n) {
            hit[(*nh)++] = j;
            if ((mrt_int)strlen(p) == v->n) {
                exact = j;
                nexact++;
            }
        }
    }
    if (*nh == 1) {
        return hit[0];
    }
    if (*nh == 0) {
        return -1;
    }
    return nexact == 1 ? exact : -2;
}

/* the char row s (n code units, ASCII) equals the C text t */
static int chars_are(const mrt_val *v, const char *t)
{
    mrt_int k;
    if (v->cls != MRT_CHAR || v->nd != 2 || v->dim[0] != 1 || v->n != (mrt_int)strlen(t)) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        if (mrt_ch(v)[k] != (mrt_char)(unsigned char)t[k]) {
            return 0;
        }
    }
    return 1;
}

/* optimset's checks of the values of MATLAB's own options (an empty
   value is always taken). The other options are the toolbox's: taken. */
static int optimset_check(mrt_ctx *c, const char *f, const mrt_val *v)
{
    static const char *const DISP[] = { "off", "on", "iter", "notify", "final", "none", "iter-detailed",
                                        "notify-detailed", "final-detailed" };
    int ok, real, isnum;
    double x = 0.0;
    size_t k;
    if (v->n == 0) {
        return 0;
    }
    isnum = MRT_IS_NUM(v->cls) || v->cls == MRT_LOGICAL || v->cls == MRT_CHAR;
    real = isnum && !v->cplx;
    if (real && v->n == 1) {
        x = mrt__getd(v, 0);
    }
    if (strcmp(f, "TolFun") == 0 || strcmp(f, "TolX") == 0) {
        ok = (real && v->n == 1 && x >= 0) || (f[3] == 'X' && chars_are(v, "10*eps*norm(c,1)*length(c)"));
        if (!ok) {
            return v->cls == MRT_CHAR
                       ? mrt_error(c, "MATLAB:optimset:nonNegRealStringType",
                                   "Invalid value for OPTIONS parameter %s: must be a real non-negative scalar (not a character vector).", f)
                       : mrt_error(c, "MATLAB:optimset:notAnonNegReal",
                                   "Invalid value for OPTIONS parameter %s: must be a real non-negative scalar.", f);
        }
    } else if (strcmp(f, "MaxFunEvals") == 0 || strcmp(f, "MaxIter") == 0) {
        ok = (real && v->n == 1 && x >= 0 && x == floor(x)) || chars_are(v, "200*numberofvariables");
        if (!ok) {
            return v->cls == MRT_CHAR
                       ? mrt_error(c, "MATLAB:optimset:nonNegIntegerStringType",
                                   "Invalid value for OPTIONS parameter %s: must be a real non-negative integer (not a character vector).", f)
                       : mrt_error(c, "MATLAB:optimset:notANonNegInteger",
                                   "Invalid value for OPTIONS parameter %s: must be a real non-negative integer.", f);
        }
    } else if (strcmp(f, "Display") == 0) {
        ok = 0;
        for (k = 0; k < sizeof DISP / sizeof DISP[0]; k++) {
            ok = ok || chars_are(v, DISP[k]);
        }
        if (!ok) {
            return mrt_error(c, "MATLAB:optimset:notADisplayType",
                             "Invalid value for OPTIONS parameter %s: must be 'off', 'on', 'iter', 'iter-detailed', 'notify', 'notify-detailed', 'final', or 'final-detailed'.", f);
        }
    } else if (strcmp(f, "FunValCheck") == 0) {
        if (!chars_are(v, "on") && !chars_are(v, "off")) {
            return mrt_error(c, "MATLAB:optimset:notOnOffType",
                             "Invalid value for OPTIONS parameter %s: must be 'off' or 'on'.", f);
        }
    } else if (strcmp(f, "OutputFcn") == 0 || strcmp(f, "PlotFcns") == 0) {
        if (v->cls != MRT_CHAR && v->cls != MRT_FUNC && v->cls != MRT_CELL) {
            return mrt_error(c, "MATLAB:optimset:notAFunctionOrCellArray",
                             "Invalid value for OPTIONS parameter %s: must be a function or a cell array of functions.", f);
        }
    }
    return 0;
}

/* option j of o takes the value v: optimset makes a char value lower case
   without trailing blanks (deblank, lower) and checks it */
static int optset_put(mrt_ctx *c, mrt_val *o, const char *const *names, int j, mrt_val *v, int ode)
{
    mrt_val **slot = (mrt_val **)o->data, *a = NULL, *b = NULL;
    if (!ode && v->cls == MRT_CHAR) {
        if (mrt_call(c, "deblank", 1, &a, 1, &v)) {
            return MRT_ERR;
        }
        if (mrt_call(c, "lower", 1, &b, 1, &a)) {
            mrt_free(a);
            return MRT_ERR;
        }
        mrt_free(a);
    } else {
        b = mrt_ref(v);
    }
    if (!ode && optimset_check(c, names[j], b)) {
        mrt_free(b);
        return MRT_ERR;
    }
    mrt_free(slot[j]);
    slot[j] = b;
    return 0;
}

/* optimset(name): the default options of the function name (lower case)
   or of a function handle, as MATLAB's fminsearch('defaults') etc. */
static int optimset_defaults(mrt_ctx *c, mrt_val *o, const mrt_val *a)
{
    char nm[NAMELEN];
    mrt_val *s = NULL, *v;
    int rc = 0, i;
    const char *d[16];
    double num[16];
    int nd = 0;
    if (a->cls == MRT_FUNC) {
        mrt_val *in1 = (mrt_val *)a;
        if (mrt_call(c, "func2str", 1, &s, 1, &in1)) {
            return MRT_ERR;
        }
        text_of(s, nm, sizeof nm);
        mrt_free(s);
    } else {
        mrt_int k;
        text_of(a, nm, sizeof nm);
        for (k = 0; nm[k]; k++) {
            nm[k] = (char)tolower((unsigned char)nm[k]);
        }
    }
    /* name, value: a text value, or "" with the number in num */
#define OPTDEF_T(n_, t_) (d[nd] = (n_), d[nd + 1] = (t_), num[nd / 2] = 0.0, nd += 2)
#define OPTDEF_N(n_, x_) (d[nd] = (n_), d[nd + 1] = "", num[nd / 2] = (x_), nd += 2)
    if (strcmp(nm, "fminsearch") == 0) {
        OPTDEF_T("Display", "notify");
        OPTDEF_T("MaxFunEvals", "200*numberofvariables");
        OPTDEF_T("MaxIter", "200*numberofvariables");
        OPTDEF_N("TolFun", 1e-4);
        OPTDEF_N("TolX", 1e-4);
        OPTDEF_T("FunValCheck", "off");
    } else if (strcmp(nm, "fzero") == 0) {
        OPTDEF_T("Display", "notify");
        OPTDEF_N("TolX", DBL_EPSILON);
        OPTDEF_T("FunValCheck", "off");
    } else if (strcmp(nm, "fminbnd") == 0) {
        OPTDEF_T("Display", "notify");
        OPTDEF_N("MaxFunEvals", 500.0);
        OPTDEF_N("MaxIter", 500.0);
        OPTDEF_N("TolX", 1e-4);
        OPTDEF_T("FunValCheck", "off");
    } else if (strcmp(nm, "lsqnonneg") == 0) {
        OPTDEF_T("Display", "notify");
        OPTDEF_T("TolX", "10*eps*norm(c,1)*length(c)");
    } else if (a->cls == MRT_CHAR && !mrt_lookup(nm)) {
        return mrt_error(c, "MATLAB:optimset:FcnNotFoundOnPath",
                         "No default options available: the function '%s' does not exist on the path.", nm);
    } else {
        return mrt_error(c, "MATLAB:optimset:NoDefaultsForFcn", "No default options available for the function '%s'.",
                         nm);
    }
#undef OPTDEF_T
#undef OPTDEF_N
    for (i = 0; i < nd && rc == 0; i += 2) {
        int hit[OPTSET_MAXN], nh, j;
        mrt_val *key = mrt_str(c, d[i]);
        if (!key) {
            return MRT_ERR;
        }
        j = optset_match(OPTIMSET_NAMES, (int)(sizeof OPTIMSET_NAMES / sizeof OPTIMSET_NAMES[0]), key, hit, &nh);
        mrt_free(key);
        v = d[i + 1][0] ? mrt_str(c, d[i + 1]) : mrt_scalar(c, num[i / 2]);
        if (!v) {
            return MRT_ERR;
        }
        rc = optset_put(c, o, OPTIMSET_NAMES, j, v, 0);
        mrt_free(v);
    }
    return rc;
}

static int optset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int ode)
{
    const char *const *names = ode ? ODESET_NAMES : OPTIMSET_NAMES;
    int nn = ode ? (int)(sizeof ODESET_NAMES / sizeof ODESET_NAMES[0])
                 : (int)(sizeof OPTIMSET_NAMES / sizeof OPTIMSET_NAMES[0]);
    const char *lib = ode ? "ipcl_odeset" : "ipcl_optimset";
    const char *name = ode ? "odeset" : "optimset";
    const char *pre = ode ? "MATLAB:odeset:" : "MATLAB:optimset:";
    char id[64];
    mrt_int d[2] = { 1, 1 };
    mrt_val *o;
    int i, j, k, hit[OPTSET_MAXN], nh;
    if (nout > 1) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    for (i = 0; i < nin; i++) {
        const mrt_val *a = in[i];
        if (a->cls == MRT_OBJECT) {
            return mrt__lib_call(c, name, lib, nout, out, nin, in);
        }
        if (a->cls == MRT_STRUCT) {
            for (k = 0; k < a->nf * (a->n > 0); k++) {
                if (mrt_cells(a)[k]->cls == MRT_OBJECT) {
                    return mrt__lib_call(c, name, lib, nout, out, nin, in);
                }
            }
        }
    }
    o = mrt_new_struct(c, 2, d, nn, names);
    if (!o) {
        return MRT_ERR;
    }
    if (!ode && nin == 1 && (in[0]->cls == MRT_CHAR || in[0]->cls == MRT_FUNC)) {
        if (optimset_defaults(c, o, in[0])) {
            mrt_free(o);
            return MRT_ERR;
        }
        out[0] = o;
        return 0;
    }
    /* leading structures */
    for (i = 0; i < nin && in[i]->cls != MRT_CHAR; i++) {
        const mrt_val *a = in[i];
        if (a->n == 0) {
            continue;
        }
        if (a->cls != MRT_STRUCT) {
            mrt_free(o);
            snprintf(id, sizeof id, "%s%s", pre, ode ? "NoPropNameOrStruct" : "NoParamNameOrStruct");
            return ode ? mrt_error(c, id, "Expected argument %d to be a string property name or an options structure\ncreated with ODESET.", i + 1)
                       : mrt_error(c, id, "Expected argument %d to be a string parameter name or a structure\ncreated with OPTIMSET.", i + 1);
        }
        for (j = 0; j < nn; j++) {
            for (k = 0; k < a->nf; k++) {
                if (strcmp(a->fn[k], names[j]) == 0) {
                    break;
                }
            }
            if (k < a->nf && mrt_cells(a)[k]->n != 0 && optset_put(c, o, names, j, mrt_cells(a)[k], ode)) {
                mrt_free(o);
                return MRT_ERR;
            }
        }
    }
    if ((nin - i) % 2 != 0) {
        mrt_free(o);
        snprintf(id, sizeof id, "%sArgNameValueMismatch", pre);
        return mrt_error(c, id, "Arguments must occur in name-value pairs.");
    }
    for (; i < nin; i += 2) {
        const mrt_val *a = in[i];
        char txt[NAMELEN];
        if (a->cls != MRT_CHAR) {
            mrt_free(o);
            snprintf(id, sizeof id, "%s%s", pre, ode ? "NoPropName" : "ParamNotString");
            return ode ? mrt_error(c, id, "Expected argument %d to be a string property name.", i + 1)
                       : mrt_error(c, id, "Expected argument %d to be a string parameter name.", i + 1);
        }
        if (!is_charrow(a)) {
            mrt_free(o);
            return mrt_error(c, "MATLAB:string:MustBeCharCellArrayOrString",
                             "First argument must be a string array, character vector, or cell array of character vectors.");
        }
        text_of(a, txt, sizeof txt);
        j = optset_match(names, nn, a, hit, &nh);
        if (j == -1) {
            mrt_free(o);
            return ode ? mrt_error(c, "MATLAB:odeset:InvalidPropName", "Unrecognized property name '%s'.", txt)
                       : mrt_error(c, "MATLAB:optimset:InvalidParamNameWithLink",
                                   "Unrecognized parameter name '%s'. Please see the options table in the documentation for a list of acceptable options.",
                                   txt);
        }
        if (j == -2) {
            char all[OPTSET_MAXN * 32];
            size_t len = 0;
            for (k = 0; k < nh && len + 40 < sizeof all; k++) {
                len += (size_t)snprintf(all + len, sizeof all - len, "%s%s", k ? ", " : "", names[hit[k]]);
            }
            mrt_free(o);
            return ode ? mrt_error(c, "MATLAB:odeset:AmbiguousPropName", "Ambiguous property name abbreviation '%s' (%s).", txt, all)
                       : mrt_error(c, "MATLAB:optimset:AmbiguousParamName", "Ambiguous parameter name '%s' (%s).", txt, all);
        }
        if (optset_put(c, o, names, j, in[i + 1], ode)) {
            mrt_free(o);
            return MRT_ERR;
        }
    }
    out[0] = o;
    return 0;
}

int mrt_bi_optimset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return optset(c, nout, out, nin, in, 0);
}

int mrt_bi_odeset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return optset(c, nout, out, nin, in, 1);
}

/* ---- class queries and conversions ------------------------------------------------- */
int mrt_bi_isa(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    char name[64];
    int r;
    MRT_ARGS(2, 2, 1);
    x = in[0];
    if (!is_charrow(in[1])) {
        return mrt_error(c, "MATLAB:string:MustBeStringScalarOrCharacterVector", "Must be a string scalar or character vector.");
    }
    text_of(in[1], name, sizeof name);
    if (strcmp(name, "numeric") == 0) {
        r = MRT_IS_NUM(x->cls);
    } else if (strcmp(name, "float") == 0) {
        r = x->cls == MRT_DOUBLE || x->cls == MRT_SINGLE;
    } else if (strcmp(name, "integer") == 0) {
        r = MRT_IS_INT(x->cls);
    } else if (x->cls == MRT_OBJECT) {
        r = mrt__obj_isa(x, name);
    } else {
        r = strcmp(name, mrt_class_name(x)) == 0;
    }
    return mrt__ret(out, mrt_bool_scalar(c, r));
}

int mrt_bi_cast(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    char name[64];
    MRT_ARGS(2, 3, 1);
    if (nin == 3) {
        if (!mrt_is_string(in[1], "like")) {
            return mrt_error(c, "MATLAB:cast:InvalidLikeSyntax", "The second input must be 'like'.");
        }
        snprintf(name, sizeof name, "%s", mrt_class_name(in[2]));
    } else {
        if (!is_charrow(in[1])) {
            return mrt_error(c, "MATLAB:cast:UnsupportedClass", "Unsupported data type for conversion.");
        }
        text_of(in[1], name, sizeof name);
    }
    if (strcmp(name, "double") == 0 || strcmp(name, "logical") == 0 || strcmp(name, "char") == 0 ||
        strcmp(name, "single") == 0 || strcmp(name, "int8") == 0 || strcmp(name, "uint8") == 0 ||
        strcmp(name, "int16") == 0 || strcmp(name, "uint16") == 0 || strcmp(name, "int32") == 0 ||
        strcmp(name, "uint32") == 0 || strcmp(name, "int64") == 0 || strcmp(name, "uint64") == 0) {
        return mrt_call(c, name, 1, out, 1, in);
    }
    if (strcmp(name, "cell") == 0 || strcmp(name, "struct") == 0 || strcmp(name, "function_handle") == 0) {
        if (strcmp(name, mrt_class_name(in[0])) == 0) {
            return mrt__ret(out, mrt_ref((mrt_val *)in[0]));
        }
    }
    return mrt_error(c, "MATLAB:cast:UnsupportedClass", "Unsupported data type for conversion: '%s'.", name);
}

int mrt_bi_iscellstr(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_int k;
    int r = 1;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls != MRT_CELL) {
        r = 0;
    }
    for (k = 0; r && k < x->n; k++) {
        if (mrt_cells(x)[k]->cls != MRT_CHAR) {
            r = 0;
        }
    }
    return mrt__ret(out, mrt_bool_scalar(c, r));
}

/* ---- cellfun / arrayfun / structfun ------------------------------------------------- */
enum { L_NONE, L_ISEMPTY, L_ISLOGICAL, L_ISREAL, L_LENGTH, L_NDIMS, L_PRODOFSIZE, L_SIZE, L_ISCLASS };

typedef struct {
    const char *who;      /* "cellfun" / "arrayfun" / "structfun" */
    mrt_val *fn;          /* handle (owned) */
    int legacy;
    double legacy_k;
    char legacy_cls[64];
    int uniform;
    mrt_val *handler;     /* error handler (owned) or NULL */
} applyopt;

/* prefix of an option name (case-insensitive) */
static int opt_is(const mrt_val *v, const char *name)
{
    char buf[64];
    size_t k, n;
    if (!is_charrow(v) || v->n == 0 || v->n >= (mrt_int)sizeof buf) {
        return 0;
    }
    text_of(v, buf, sizeof buf);
    n = strlen(buf);
    if (n > strlen(name)) {
        return 0;
    }
    for (k = 0; k < n; k++) {
        char a = buf[k], b = name[k];
        if (a >= 'A' && a <= 'Z') {
            a = (char)(a - 'A' + 'a');
        }
        if (b >= 'A' && b <= 'Z') {
            b = (char)(b - 'A' + 'a');
        }
        if (a != b) {
            return 0;
        }
    }
    return 1;
}

static int legacy_eval(mrt_ctx *c, const applyopt *o, const mrt_val *x, double *r)
{
    int k;
    switch (o->legacy) {
    case L_ISEMPTY:
        *r = x->n == 0;
        break;
    case L_ISLOGICAL:
        *r = x->cls == MRT_LOGICAL;
        break;
    case L_ISREAL:
        *r = x->cls != MRT_CELL && x->cls != MRT_STRUCT && x->cls != MRT_FUNC && !x->cplx;
        break;
    case L_LENGTH: {
        mrt_int m = 0;
        for (k = 0; k < x->nd && x->n; k++) {
            if (x->dim[k] > m) {
                m = x->dim[k];
            }
        }
        *r = (double)m;
        break;
    }
    case L_NDIMS:
        *r = x->nd;
        break;
    case L_PRODOFSIZE:
        *r = (double)x->n;
        break;
    case L_SIZE:
        k = (int)o->legacy_k - 1;
        *r = k < x->nd ? (double)x->dim[k] : 1.0;
        break;
    case L_ISCLASS:
        *r = strcmp(o->legacy_cls, mrt_class_name(x)) == 0;
        break;
    default:
        return mrt_error(c, "MATLAB:cellfun:InvalidFunction", "Invalid function.");
    }
    return 0;
}

/* error handler input: struct with message, identifier, index */
static int call_handler(mrt_ctx *c, const applyopt *o, mrt_int idx, int no, mrt_val **res, int na, mrt_val **args)
{
    static const char *const names[3] = { "message", "identifier", "index" };
    mrt_int one[2] = { 1, 1 };
    mrt_val *S, *v[3], **hin;
    char id[128], msg[1024];
    int k, rc;
    snprintf(id, sizeof id, "%s", c->errid);
    snprintf(msg, sizeof msg, "%s", c->errmsg);
    mrt_clear_error(c);
    S = mrt_new_struct(c, 2, one, 3, names);
    v[0] = mrt_str(c, msg);
    v[1] = mrt_str(c, id);
    v[2] = mrt_scalar(c, (double)(idx + 1));
    hin = (mrt_val **)xcalloc(c, (size_t)na + 1, sizeof(mrt_val *));
    rc = !S || !v[0] || !v[1] || !v[2] || !hin ? MRT_ERR : 0;
    for (k = 0; !rc && k < 3; k++) {
        rc = mrt_field_set(c, &S, names[k], v[k]);
    }
    if (!rc) {
        hin[0] = S;
        for (k = 0; k < na; k++) {
            hin[k + 1] = args[k];
        }
        rc = mrt_feval(c, o->handler, no, res, na + 1, hin);
    }
    for (k = 0; k < 3; k++) {
        mrt_free(v[k]);
    }
    mrt_free(S);
    free(hin);
    return rc;
}

/* apply over n positions; arg(j, i) gives input j at position i (new ref) */
typedef mrt_val *(*argfn)(mrt_ctx *c, const mrt_val *a, mrt_int i);

static mrt_val *cell_arg(mrt_ctx *c, const mrt_val *a, mrt_int i)
{
    return mrt_ref(mrt_cells(a)[i]);
}

static int apply_core(mrt_ctx *c, const applyopt *o, int nd, const mrt_int *dim, mrt_int n, int na,
                      mrt_val *const *data, argfn get, int nout, mrt_val **out)
{
    int no = nout > 0 ? nout : 1, j, rc = MRT_ERR;
    mrt_val **args = NULL, **res = NULL, **acc = NULL;
    mrt_int i;
    args = (mrt_val **)xcalloc(c, (size_t)na + 1, sizeof(mrt_val *));
    res = (mrt_val **)xcalloc(c, (size_t)no, sizeof(mrt_val *));
    acc = (mrt_val **)xcalloc(c, (size_t)no, sizeof(mrt_val *));
    if (!args || !res || !acc) {
        goto done;
    }
    if (n == 0 || !o->uniform || o->legacy) {
        for (j = 0; j < no; j++) {
            acc[j] = mrt_new(c, o->uniform ? (o->legacy && o->legacy != L_LENGTH && o->legacy != L_NDIMS &&
                                                      o->legacy != L_PRODOFSIZE && o->legacy != L_SIZE
                                                  ? MRT_LOGICAL
                                                  : MRT_DOUBLE)
                                           : MRT_CELL,
                             0, nd, dim);
            if (!acc[j]) {
                goto done;
            }
        }
    }
    for (i = 0; i < n; i++) {
        int k, failed;
        for (k = 0; k < na; k++) {
            args[k] = get(c, data[k], i);
            if (!args[k]) {
                goto done;
            }
        }
        if (o->legacy) {
            double r = 0.0;
            failed = legacy_eval(c, o, args[0], &r);
            if (!failed) {
                if (acc[0]->cls == MRT_LOGICAL) {
                    mrt_lg(acc[0])[i] = (mrt_bool)(r != 0);
                } else {
                    mrt_re(acc[0])[i] = r;
                }
            }
            for (k = 0; k < na; k++) {
                mrt_free(args[k]);
                args[k] = NULL;
            }
            if (failed) {
                goto done;
            }
            continue;
        }
        failed = mrt_feval(c, o->fn, no, res, na, args);
        if (failed && o->handler) {
            failed = call_handler(c, o, i, no, res, na, args);
        }
        for (k = 0; k < na; k++) {
            mrt_free(args[k]);
            args[k] = NULL;
        }
        if (failed) {
            goto done;
        }
        for (j = 0; j < no; j++) {
            mrt_val *r = res[j];
            if (!r) {
                mrt_error(c, "MATLAB:maxlhs", "Too many output arguments.");
                goto done;
            }
            if (!o->uniform) {
                mrt_free(mrt_cells(acc[j])[i]);
                mrt_cells(acc[j])[i] = r;
                res[j] = NULL;
                continue;
            }
            if (r->n != 1 || (!MRT_IS_NUM(r->cls) && r->cls != MRT_LOGICAL && r->cls != MRT_CHAR &&
                              r->cls != MRT_CELL)) {
                mrt_error(c, o->who[0] == 'c'   ? "MATLAB:cellfun:NotAScalarOutput"
                             : o->who[0] == 'a' ? "MATLAB:arrayfun:NotAScalarOutput"
                                                : "MATLAB:structfun:NotAScalarOutput",
                          "Non-scalar in Uniform output, at index %d, output %d.\nSet 'UniformOutput' to false.",
                          (int)(i + 1), j + 1);
                goto done;
            }
            if (!acc[j]) {
                acc[j] = mrt_new(c, r->cls, r->cplx, nd, dim);
                if (!acc[j]) {
                    goto done;
                }
            } else if (acc[j]->cls != r->cls) {
                mrt_error(c, o->who[0] == 'c'   ? "MATLAB:cellfun:MismatchInOutputTypes"
                             : o->who[0] == 'a' ? "MATLAB:arrayfun:MismatchInOutputTypes"
                                                : "MATLAB:structfun:MismatchInOutputTypes",
                          "Mismatch in type of outputs, at index %d, output %d (%s versus %s).\nSet 'UniformOutput' "
                          "to false.",
                          (int)(i + 1), j + 1, mrt_class_name(r), mrt_class_name(acc[j]));
                goto done;
            }
            if (r->cplx && !acc[j]->cplx && mrt_to_complex(c, &acc[j])) {
                goto done;
            }
            if (acc[j]->cplx) {
                mrt__setd(acc[j], i, mrt__getd(r, 0), mrt__geti(r, 0));
            } else {
                mrt__elcpy(acc[j], i, r, 0, 1);
            }
            mrt_free(r);
            res[j] = NULL;
        }
    }
    for (j = 0; j < no; j++) {
        out[j] = acc[j];
        acc[j] = NULL;
    }
    rc = 0;
done:
    if (args) {
        for (j = 0; j < na; j++) {
            mrt_free(args[j]);
        }
    }
    for (j = 0; res && j < no; j++) {
        mrt_free(res[j]);
    }
    for (j = 0; acc && j < no; j++) {
        mrt_free(acc[j]);
    }
    free(args);
    free(res);
    free(acc);
    return rc;
}

/* function argument and trailing options; returns the number of data
   inputs (they follow in[0]) or -1 */
static int apply_args(mrt_ctx *c, applyopt *o, int nin, mrt_val *const *in, int legacy_ok)
{
    int k, nd = 0;
    char name[64];
    o->fn = NULL;
    o->handler = NULL;
    o->legacy = L_NONE;
    o->uniform = 1;
    if (in[0]->cls == MRT_FUNC) {
        o->fn = mrt_ref(in[0]);
    } else if (is_charrow(in[0])) {
        static const char *const leg[] = { "isempty", "islogical", "isreal", "length", "ndims", "prodofsize",
                                           "size", "isclass" };
        text_of(in[0], name, sizeof name);
        for (k = 0; legacy_ok && k < 8; k++) {
            if (strcmp(name, leg[k]) == 0) {
                o->legacy = k + 1;
            }
        }
        if (!o->legacy) {
            if (!mrt_lookup(name)) {
                mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s'.", name);
                return -1;
            }
            o->fn = mrt_new_func(c, name);
            if (!o->fn) {
                return -1;
            }
        }
    } else {
        mrt_error(c, legacy_ok ? "MATLAB:cellfun:InvalidFirstInput" : "MATLAB:arrayfun:InvalidFirstInput",
                  "First input must be a function handle.");
        return -1;
    }
    if (o->legacy == L_SIZE || o->legacy == L_ISCLASS) {
        if (nin != 3) {
            mrt_error(c, "MATLAB:cellfun:NotEnoughInputs", "Not enough input arguments.");
            return -1;
        }
        if (o->legacy == L_SIZE) {
            if (mrt_get_double(c, in[2], &o->legacy_k) || o->legacy_k < 1 || o->legacy_k != floor(o->legacy_k)) {
                return -1;
            }
        } else {
            text_of(in[2], o->legacy_cls, sizeof o->legacy_cls);
        }
        return 1;
    }
    for (k = 1; k < nin; k++) {
        if (nd > 0 && k + 1 < nin && opt_is(in[k], "UniformOutput")) {
            double v;
            if (mrt_get_double(c, in[k + 1], &v)) {
                return -1;
            }
            o->uniform = v != 0;
            k++;
        } else if (nd > 0 && k + 1 < nin && opt_is(in[k], "ErrorHandler")) {
            if (in[k + 1]->cls != MRT_FUNC) {
                mrt_error(c, "MATLAB:cellfun:ErrorHandlerNotFunctionHandle",
                          "The ErrorHandler value must be a function handle.");
                return -1;
            }
            mrt_free(o->handler);
            o->handler = mrt_ref(in[k + 1]);
            k++;
        } else {
            if (k != nd + 1) {
                mrt_error(c, "MATLAB:cellfun:InvalidInput", "Data inputs must come before the options.");
                return -1;
            }
            nd++;
        }
    }
    if (o->legacy && nd != 1) {
        mrt_error(c, "MATLAB:cellfun:TooManyInputs", "Too many input arguments.");
        return -1;
    }
    if (nd == 0) {
        mrt_error(c, "MATLAB:minrhs", "Not enough input arguments.");
        return -1;
    }
    return nd;
}

static int same_size_check(mrt_ctx *c, const char *who, int nd, mrt_val *const *data)
{
    int j, k;
    for (j = 1; j < nd; j++) {
        if (!mrt_same_size(data[0], data[j])) {
            mrt_int d0[MRT_MAXND], dj[MRT_MAXND];
            int m = data[0]->nd > data[j]->nd ? data[0]->nd : data[j]->nd;
            mrt__dims(data[0], m, d0);
            mrt__dims(data[j], m, dj);
            for (k = 0; k < m && d0[k] == dj[k]; k++) {
            }
            return mrt_error(c, strcmp(who, "cellfun") == 0 ? "MATLAB:cellfun:UnequalSize"
                                                             : "MATLAB:arrayfun:UnequalSize",
                             "All of the input arguments must be of the same size and shape.\nPrevious inputs had "
                             "size %d in dimension %d. Input #%d has size %d",
                             (int)d0[k], k + 1, j + 2, (int)dj[k]);
        }
    }
    return 0;
}

int mrt_bi_cellfun(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    applyopt o;
    int nd, j, rc;
    MRT_ARGS(2, -1, -1);
    o.who = "cellfun";
    nd = apply_args(c, &o, nin, in, 1);
    if (nd < 0) {
        mrt_free(o.fn);
        mrt_free(o.handler);
        return MRT_ERR;
    }
    for (j = 0; j < nd; j++) {
        if (in[1 + j]->cls != MRT_CELL) {
            mrt_free(o.fn);
            mrt_free(o.handler);
            return mrt_error(c, "MATLAB:cellfun:NotACell", "Input #%d expected to be a cell array, was %s instead.",
                             j + 2, mrt_class_name(in[1 + j]));
        }
    }
    rc = same_size_check(c, "cellfun", nd, in + 1);
    if (!rc) {
        rc = apply_core(c, &o, in[1]->nd, in[1]->dim, in[1]->n, nd, in + 1, cell_arg, nout, out);
    }
    mrt_free(o.fn);
    mrt_free(o.handler);
    return rc;
}

int mrt_bi_arrayfun(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    applyopt o;
    int nd, rc;
    MRT_ARGS(2, -1, -1);
    o.who = "arrayfun";
    nd = apply_args(c, &o, nin, in, 0);
    if (nd < 0) {
        mrt_free(o.fn);
        mrt_free(o.handler);
        return MRT_ERR;
    }
    rc = same_size_check(c, "arrayfun", nd, in + 1);
    if (!rc) {
        rc = apply_core(c, &o, in[1]->nd, in[1]->dim, in[1]->n, nd, in + 1, element, nout, out);
    }
    mrt_free(o.fn);
    mrt_free(o.handler);
    return rc;
}

int mrt_bi_structfun(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    applyopt o;
    int nd, rc, j, k, no = nout > 0 ? nout : 1;
    mrt_val *vals = NULL;
    mrt_int dim[2];
    const mrt_val *s;
    MRT_ARGS(2, -1, -1);
    o.who = "structfun";
    nd = apply_args(c, &o, nin, in, 0);
    if (nd < 0) {
        mrt_free(o.fn);
        mrt_free(o.handler);
        return MRT_ERR;
    }
    s = in[1];
    if (nd != 1 || s->cls != MRT_STRUCT || s->n != 1) {
        mrt_free(o.fn);
        mrt_free(o.handler);
        return mrt_error(c, "MATLAB:structfun:NonStruct", "Inputs to STRUCTFUN must be scalar structures.");
    }
    dim[0] = s->nf;
    dim[1] = 1;
    vals = mrt_new(c, MRT_CELL, 0, 2, dim);
    rc = vals ? 0 : MRT_ERR;
    for (j = 0; !rc && j < s->nf; j++) {
        mrt_free(mrt_cells(vals)[j]);
        mrt_cells(vals)[j] = mrt_ref(((mrt_val **)s->data)[j]);
    }
    if (!rc) {
        rc = apply_core(c, &o, 2, dim, s->nf, 1, &vals, cell_arg, nout, out);
    }
    if (!rc && !o.uniform) {
        /* each output: a struct with the input's fields */
        for (k = 0; k < no && !rc; k++) {
            mrt_val *t = mrt_ref((mrt_val *)s);
            for (j = 0; j < s->nf && !rc; j++) {
                rc = mrt_field_set(c, &t, s->fn[j], mrt_cells(out[k])[j]);
            }
            mrt_free(out[k]);
            out[k] = t;
            if (rc) {
                for (j = 0; j < no; j++) {
                    mrt_free(out[j]);
                    out[j] = NULL;
                }
            }
        }
    }
    mrt_free(vals);
    mrt_free(o.fn);
    mrt_free(o.handler);
    return rc;
}
