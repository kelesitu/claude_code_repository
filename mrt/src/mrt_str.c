/*
 * mrt_str.c - character arrays and cell arrays of character vectors:
 * blanks, deblank, strtrim, isspace, isletter, lower, upper, strcmp,
 * strcmpi, strncmp, strncmpi, strcat, strrep, strsplit, strjoin, strfind,
 * contains, startsWith, endsWith, str2double.
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- character classes and case --------------------------------------------- */
static int ws_trim(mrt_char ch)        /* whitespace strtrim/deblank remove */
{
    return ch == ' ' || (ch >= 9 && ch <= 13);
}

static int ws_any(mrt_char ch)         /* isspace */
{
    /* MATLAB: no-break space (A0) and next line (85) are not white space */
    return ws_trim(ch) || ch == 0x1680 || (ch >= 0x2000 && ch <= 0x200A) ||
           ch == 0x2028 || ch == 0x2029 || ch == 0x202F || ch == 0x205F || ch == 0x3000;
}

static int is_alpha(mrt_char ch)
{
    if ((ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z')) {
        return 1;
    }
    if (ch < 0xAA) {
        return 0;
    }
    if (ch == 0xAA || ch == 0xB5 || ch == 0xBA) {
        return 1;
    }
    if (ch >= 0xC0 && ch <= 0x24F) {
        return ch != 0xD7 && ch != 0xF7;
    }
    return (ch >= 0x370 && ch <= 0x3FF && ch != 0x37E && ch != 0x387) || (ch >= 0x400 && ch <= 0x52F) ||
           (ch >= 0x5D0 && ch <= 0x5EA) || (ch >= 0x620 && ch <= 0x64A) || (ch >= 0x3040 && ch <= 0x30FF) ||
           (ch >= 0x4E00 && ch <= 0x9FFF) || (ch >= 0xAC00 && ch <= 0xD7A3);
}

mrt_char mrt__lower(mrt_char ch)
{
    if (ch < 128) {
        return ch >= 'A' && ch <= 'Z' ? (mrt_char)(ch + 32) : ch;
    }
    if ((ch >= 0xC0 && ch <= 0xDE && ch != 0xD7) || (ch >= 0x391 && ch <= 0x3AB && ch != 0x3A2) ||
        (ch >= 0x410 && ch <= 0x42F)) {
        return (mrt_char)(ch + 32);
    }
    if (ch >= 0x400 && ch <= 0x40F) {
        return (mrt_char)(ch + 80);
    }
    if (ch == 0x178) {
        return 0xFF;
    }
    if (ch == 0x130) {
        return 'i';
    }
    if (ch == 0x1E9E) {
        return 0xDF;    /* capital sharp s */
    }
    if ((ch >= 0x100 && ch <= 0x137 && ch != 0x131) || (ch >= 0x14A && ch <= 0x177)) {
        return (mrt_char)(ch | 1);
    }
    if ((ch >= 0x139 && ch <= 0x148) || (ch >= 0x179 && ch <= 0x17E)) {
        return (mrt_char)((ch & 1) ? ch + 1 : ch);
    }
    return ch;
}

mrt_char mrt__upper(mrt_char ch)
{
    if (ch < 128) {
        return ch >= 'a' && ch <= 'z' ? (mrt_char)(ch - 32) : ch;
    }
    if ((ch >= 0xE0 && ch <= 0xFE && ch != 0xF7) || (ch >= 0x3B1 && ch <= 0x3CB && ch != 0x3C2) ||
        (ch >= 0x430 && ch <= 0x44F)) {
        return (mrt_char)(ch - 32);
    }
    if (ch >= 0x450 && ch <= 0x45F) {
        return (mrt_char)(ch - 80);
    }
    if (ch == 0xFF) {
        return 0x178;
    }
    if (ch == 0x131) {
        return 'I';
    }
    if (ch == 0x3C2) {
        return 0x3A3;
    }
    if (ch == 0xB5) {
        return 0x39C;
    }
    if ((ch >= 0x100 && ch <= 0x137 && ch != 0x130) || (ch >= 0x14A && ch <= 0x177)) {
        return (mrt_char)(ch & ~1u);
    }
    if ((ch >= 0x139 && ch <= 0x148) || (ch >= 0x179 && ch <= 0x17E)) {
        return (mrt_char)((ch & 1) ? ch : ch - 1);
    }
    return ch;
}

/* ---- helpers ---------------------------------------------------------------------- */
static int is_text(const mrt_val *v)        /* char row (or empty char) */
{
    return v->cls == MRT_CHAR && v->nd == 2 && (v->dim[0] == 1 || v->n == 0);
}

static int is_cellstr(const mrt_val *v)
{
    mrt_int k;
    if (v->cls != MRT_CELL) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        if (mrt_cells(v)[k]->cls != MRT_CHAR) {
            return 0;
        }
    }
    return 1;
}

static mrt_val *new_text(mrt_ctx *c, const mrt_char *s, mrt_int n)
{
    mrt_val *y = mrt_new2(c, MRT_CHAR, 0, 1, n);
    if (y && n) {
        memcpy(mrt_ch(y), s, (size_t)n * sizeof(mrt_char));
    }
    return y;
}

/* cell of the same size as v with f applied to each element */
typedef int (*textfn)(mrt_ctx *c, const mrt_val *x, mrt_val **y, const void *arg);

static int map_cell(mrt_ctx *c, const mrt_val *v, textfn f, const void *arg, mrt_val **out)
{
    mrt_val *y = mrt__like(c, v, MRT_CELL, 0);
    mrt_int k;
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < v->n; k++) {
        mrt_val *e = NULL;
        if (f(c, mrt_cells(v)[k], &e, arg)) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_free(mrt_cells(y)[k]);
        mrt_cells(y)[k] = e;
    }
    *out = y;
    return 0;
}

/* columns lo..hi-1 of a char matrix */
static mrt_val *char_cols(mrt_ctx *c, const mrt_val *x, mrt_int lo, mrt_int hi)
{
    mrt_int m = x->dim[0], k, i;
    mrt_val *y = mrt_new2(c, MRT_CHAR, 0, m, hi - lo);
    if (!y) {
        return NULL;
    }
    for (k = lo; k < hi; k++) {
        for (i = 0; i < m; i++) {
            mrt_ch(y)[i + (k - lo) * m] = mrt_ch(x)[i + k * m];
        }
    }
    return y;
}

static int col_blank(const mrt_val *x, mrt_int k, int nul)
{
    mrt_int m = x->dim[0], i;
    for (i = 0; i < m; i++) {
        mrt_char ch = mrt_ch(x)[i + k * m];
        if (!ws_trim(ch) && !(nul && ch == 0)) {
            return 0;
        }
    }
    return 1;
}

/* trim a char matrix: lead (strtrim) and/or trail */
static int trim_char(mrt_ctx *c, const mrt_val *x, mrt_val **y, const void *arg)
{
    int lead = *(const int *)arg;
    mrt_int w, lo = 0, hi;
    if (x->cls != MRT_CHAR) {
        return mrt_error(c, lead ? "MATLAB:strtrim:InputClass" : "MATLAB:deblank:NonStringInput",
                         lead ? "Input should be a string, character array, or cell array of character arrays."
                              : "Input must be a string, character array, or cell array of character vectors.");
    }
    if (x->nd > 2) {
        return mrt_error(c, "mrt:notImplemented", "Trimming N-D character arrays is not implemented.");
    }
    if (x->n == 0) {
        *y = mrt_ref((mrt_val *)x);
        return 0;
    }
    w = x->dim[1];
    hi = w;
    while (hi > 0 && col_blank(x, hi - 1, 1)) {
        hi--;
    }
    if (lead) {
        while (lo < hi && col_blank(x, lo, 0)) {
            lo++;
        }
    }
    *y = char_cols(c, x, lo, hi);
    return *y ? 0 : MRT_ERR;
}

static int trim_any(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int lead)
{
    mrt_val *y = NULL;
    MRT_ARGS(1, 1, 1);
    if (in[0]->cls == MRT_CELL) {
        if (map_cell(c, in[0], trim_char, &lead, &y)) {
            return MRT_ERR;
        }
    } else if (!lead && in[0]->cls != MRT_CHAR) {
        mrt_warning(c, "MATLAB:deblank:NonStringInput",
                    "Input should be a string, character array, or cell array of character arrays.");
        return mrt__ret(out, mrt_ref((mrt_val *)in[0]));
    } else if (trim_char(c, in[0], &y, &lead)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_strtrim(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return trim_any(c, nout, out, nin, in, 1);
}

int mrt_bi_deblank(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return trim_any(c, nout, out, nin, in, 0);
}

int mrt_bi_blanks(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double n;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    if (mrt_get_double(c, in[0], &n)) {
        return MRT_ERR;
    }
    if (n != floor(n) || n < 0) {
        return mrt_error(c, "MATLAB:blanks:InvalidInput", "N must be a non-negative integer.");
    }
    y = mrt_new2(c, MRT_CHAR, 0, 1, (mrt_int)n);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < y->n; k++) {
        mrt_ch(y)[k] = ' ';
    }
    return mrt__ret(out, y);
}

static int char_test(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int (*t)(mrt_char))
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    y = mrt__like(c, x, MRT_LOGICAL, 0);
    if (!y) {
        return MRT_ERR;
    }
    if (x->cls == MRT_CHAR) {
        for (k = 0; k < x->n; k++) {
            mrt_lg(y)[k] = (mrt_bool)(t(mrt_ch(x)[k]) != 0);
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_isspace(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return char_test(c, nout, out, nin, in, ws_any);
}

int mrt_bi_isletter(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return char_test(c, nout, out, nin, in, is_alpha);
}

/* isstrprop categories (ASCII exact; letters and white space as isletter
   and isspace) */
static int sp_digit(mrt_char ch) { return ch >= '0' && ch <= '9'; }
static int sp_alnum(mrt_char ch) { return is_alpha(ch) || sp_digit(ch); }
static int sp_cntrl(mrt_char ch) { return ch < 32 || (ch >= 127 && ch < 160); }
static int sp_graph(mrt_char ch) { return !sp_cntrl(ch) && !ws_any(ch); }
static int sp_print(mrt_char ch) { return sp_graph(ch) || ch == ' '; }
static int sp_punct(mrt_char ch) { return ch < 128 ? sp_graph(ch) && !sp_alnum(ch) : 0; }
static int sp_upper(mrt_char ch) { return is_alpha(ch) && mrt__lower(ch) != ch; }
static int sp_lower(mrt_char ch) { return is_alpha(ch) && mrt__upper(ch) != ch; }
static int sp_xdigit(mrt_char ch)
{
    return sp_digit(ch) || (ch >= 'a' && ch <= 'f') || (ch >= 'A' && ch <= 'F');
}

static int strprop_one(mrt_ctx *c, const mrt_val *x, int (*t)(mrt_char), mrt_val **y)
{
    mrt_int k;
    if (x->cls != MRT_CHAR && x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:isstrprop:InvalidInputType",
                         "Input must be a character vector, cell array of character vectors, or numeric array.");
    }
    *y = mrt__like(c, x, MRT_LOGICAL, 0);
    if (!*y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v;
        if (x->cls == MRT_CHAR) {
            mrt_lg(*y)[k] = (mrt_bool)(t(mrt_ch(x)[k]) != 0);
            continue;
        }
        v = x->cls == MRT_DOUBLE ? mrt_re(x)[k] : (double)mrt_lg(x)[k];
        mrt_lg(*y)[k] = (mrt_bool)(v >= 0 && v <= 65535 && v == floor(v) && t((mrt_char)v) != 0);
    }
    return 0;
}

int mrt_bi_isstrprop(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    static const struct { const char *name; int (*t)(mrt_char); } cat[] = {
        { "alpha", is_alpha }, { "alphanum", sp_alnum }, { "cntrl", sp_cntrl },
        { "digit", sp_digit }, { "graphic", sp_graph }, { "lower", sp_lower },
        { "print", sp_print }, { "punct", sp_punct }, { "wspace", ws_any },
        { "upper", sp_upper }, { "xdigit", sp_xdigit } };
    char name[16];
    int (*t)(mrt_char) = NULL;
    int force = 0;
    size_t i;
    mrt_val *y;
    MRT_ARGS(2, 4, 1);
    if (in[1]->cls != MRT_CHAR || mrt_get_string(c, in[1], name, sizeof name)) {
        mrt_clear_error(c);
        name[0] = 0;
    }
    for (i = 0; i < sizeof cat / sizeof cat[0]; i++) {
        if (strcmp(name, cat[i].name) == 0) {
            t = cat[i].t;
        }
    }
    if (!t) {
        return mrt_error(c, "MATLAB:isstrprop:InvalidCategory",
                         "Unrecognized character category. Valid categories are 'alpha', 'alphanum', "
                         "'cntrl', 'digit', 'graphic', 'lower', 'print', 'punct', 'wspace', 'upper', and 'xdigit'.");
    }
    if (nin == 4) {
        double f;
        if (!mrt_is_string(in[2], "ForceCellOutput")) {
            return mrt_error(c, "MATLAB:isstrprop:InvalidOption", "Unrecognized option.");
        }
        if (mrt_get_double(c, in[3], &f)) {
            return MRT_ERR;
        }
        force = f != 0;
    } else if (nin == 3) {
        return mrt_error(c, "MATLAB:isstrprop:InvalidOption", "Unrecognized option.");
    }
    if (in[0]->cls == MRT_CELL) {
        mrt_int k;
        y = mrt__like(c, in[0], MRT_CELL, 0);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < in[0]->n; k++) {
            mrt_val *e;
            if (strprop_one(c, mrt_cells(in[0])[k], t, &e)) {
                mrt_free(y);
                return MRT_ERR;
            }
            mrt_free(mrt_cells(y)[k]);
            mrt_cells(y)[k] = e;
        }
        return mrt__ret(out, y);
    }
    if (strprop_one(c, in[0], t, &y)) {
        return MRT_ERR;
    }
    if (force) {
        mrt_val *w = mrt_new2(c, MRT_CELL, 0, 1, 1);
        if (!w) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_free(mrt_cells(w)[0]);
        mrt_cells(w)[0] = y;
        y = w;
    }
    return mrt__ret(out, y);
}

static int case_char(mrt_ctx *c, const mrt_val *x, mrt_val **y, const void *arg)
{
    int up = *(const int *)arg;
    mrt_int k;
    if (x->cls != MRT_CHAR) {
        *y = mrt_ref((mrt_val *)x);
        return 0;
    }
    *y = mrt_copy(c, x);
    if (!*y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        mrt_ch(*y)[k] = up ? mrt__upper(mrt_ch(x)[k]) : mrt__lower(mrt_ch(x)[k]);
    }
    return 0;
}

static int case_any(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int up)
{
    mrt_val *y = NULL;
    MRT_ARGS(1, 1, 1);
    if (in[0]->cls == MRT_CELL) {
        if (!is_cellstr(in[0])) {
            return mrt_error(c, up ? "MATLAB:upper:InputClass" : "MATLAB:lower:InputClass",
                             "Cell elements must be character arrays.");
        }
        if (map_cell(c, in[0], case_char, &up, &y)) {
            return MRT_ERR;
        }
    } else if (case_char(c, in[0], &y, &up)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_upper(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return case_any(c, nout, out, nin, in, 1);
}

int mrt_bi_lower(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return case_any(c, nout, out, nin, in, 0);
}

/* ---- comparisons ---------------------------------------------------------------------- */
/* n < 0: whole strings */
static int text_eq(const mrt_val *a, const mrt_val *b, int icase, double n)
{
    mrt_int k, m;
    if (a->cls != MRT_CHAR || b->cls != MRT_CHAR) {
        return 0;
    }
    if (n < 0) {
        if (!mrt_same_size(a, b)) {     /* '' (0x0) differs from 1x0 */
            return 0;
        }
        m = a->n;
    } else {
        if (a->n < n || b->n < n) {
            if (a->n != b->n) {
                return 0;
            }
            m = a->n;
        } else {
            m = (mrt_int)n;
        }
    }
    for (k = 0; k < m; k++) {
        mrt_char x = mrt_ch(a)[k], y = mrt_ch(b)[k];
        if (icase) {
            x = mrt__lower(x);
            y = mrt__lower(y);
        }
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

static int str_compare(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int icase, int withn,
                       const char *who)
{
    const mrt_val *a, *b;
    double n = -1;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(withn ? 3 : 2, withn ? 3 : 2, 1);
    a = in[0];
    b = in[1];
    if (withn) {
        if (mrt_get_double(c, in[2], &n)) {
            return MRT_ERR;
        }
        if (n < 0 || n != n) {
            return mrt_error(c, "MATLAB:strncmp:InvalidLength", "N must be a nonnegative integer.");
        }
        if (n != floor(n)) {
            mrt_warning(c, "MATLAB:strcmp:SizeMustBeInt", "The number of characters to match must be an integer.");
            n = floor(n);
        }
    }
    if (a->cls != MRT_CELL && b->cls != MRT_CELL) {
        return mrt__ret(out, mrt_bool_scalar(c, text_eq(a, b, icase, n)));
    }
    if (a->cls == MRT_CELL && b->cls == MRT_CELL) {
        const mrt_val *big = a->n == 1 ? b : a;
        if (!mrt_same_size(a, b) && a->n != 1 && b->n != 1) {
            return mrt_error(c, "MATLAB:strcmp:InputsSizeMismatch",
                             "Inputs must be the same size or either one can be a scalar.");
        }
        y = mrt__like(c, big, MRT_LOGICAL, 0);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < y->n; k++) {
            mrt_lg(y)[k] = (mrt_bool)text_eq(mrt_cells(a)[a->n == 1 ? 0 : k], mrt_cells(b)[b->n == 1 ? 0 : k],
                                             icase, n);
        }
        return mrt__ret(out, y);
    }
    {
        const mrt_val *cl = a->cls == MRT_CELL ? a : b, *t = a->cls == MRT_CELL ? b : a;
        (void)who;
        y = mrt__like(c, cl, MRT_LOGICAL, 0);
        if (!y) {
            return MRT_ERR;
        }
        if (t->cls == MRT_CHAR && t->nd == 2 && t->dim[0] > 1 && t->dim[0] == cl->n) {
            /* char matrix: row k against cell k */
            mrt_int m = t->dim[0], w = t->dim[1], q;
            mrt_val *row = mrt_new2(c, MRT_CHAR, 0, 1, w);
            if (!row) {
                mrt_free(y);
                return MRT_ERR;
            }
            for (k = 0; k < y->n; k++) {
                for (q = 0; q < w; q++) {
                    mrt_ch(row)[q] = mrt_ch(t)[k + q * m];
                }
                mrt_lg(y)[k] = (mrt_bool)text_eq(mrt_cells(cl)[k], row, icase, n);
            }
            mrt_free(row);
            return mrt__ret(out, y);
        }
        for (k = 0; k < y->n; k++) {
            mrt_lg(y)[k] = (mrt_bool)text_eq(mrt_cells(cl)[k], t, icase, n);
        }
    }
    return mrt__ret(out, y);
}

int mrt_bi_strcmp(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return str_compare(c, nout, out, nin, in, 0, 0, "strcmp");
}

int mrt_bi_strcmpi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return str_compare(c, nout, out, nin, in, 1, 0, "strcmpi");
}

int mrt_bi_strncmp(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return str_compare(c, nout, out, nin, in, 0, 1, "strncmp");
}

int mrt_bi_strncmpi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return str_compare(c, nout, out, nin, in, 1, 1, "strncmpi");
}

/* ---- strcat ------------------------------------------------------------------------------- */
int mrt_bi_strcat(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int j, anycell = 0, rc = MRT_ERR;
    mrt_val **parts = NULL, *y = NULL;
    MRT_ARGS(1, -1, 1);
    for (j = 0; j < nin; j++) {
        if (in[j]->cls == MRT_CELL) {
            anycell = 1;
        } else if (in[j]->cls == MRT_STRUCT || in[j]->cls == MRT_FUNC) {
            return mrt_error(c, "MATLAB:strcat:InvalidInputType",
                             "Inputs must be character arrays or cell arrays of character vectors.");
        }
    }
    parts = (mrt_val **)calloc(nin > 0 ? (size_t)nin : 1u, sizeof(mrt_val *));
    if (!parts) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    /* char versions of the inputs (cells kept) */
    for (j = 0; j < nin; j++) {
        if (in[j]->cls == MRT_CELL) {
            parts[j] = mrt_ref((mrt_val *)in[j]);
        } else if (in[j]->cls == MRT_CHAR) {
            parts[j] = mrt_ref((mrt_val *)in[j]);
        } else if (mrt_call(c, "char", 1, &parts[j], 1, &in[j])) {
            goto done;
        }
    }
    if (!anycell) {
        /* each row: the inputs' rows without trailing whitespace, then
           the rows padded to a char matrix */
        mrt_int rows = -1, w = 0, i, k;
        mrt__sbuf *rb;
        for (j = 0; j < nin; j++) {
            const mrt_val *p = parts[j];
            if (p->n == 0) {
                continue;
            }
            if (p->nd > 2) {
                mrt_error(c, "MATLAB:strcat:InvalidInputSize", "Inputs must be 2-D.");
                goto done;
            }
            if (p->dim[0] != 1) {
                if (rows > 1 && rows != p->dim[0]) {
                    mrt_error(c, "MATLAB:strcat:NumberOfInputRowsMustMatch",
                              "All the inputs must have the same number of rows or a single row.");
                    goto done;
                }
                rows = p->dim[0];
            } else if (rows < 0) {
                rows = 1;
            }
        }
        if (rows < 0) {
            y = mrt_new2(c, MRT_CHAR, 0, 0, 0);
            rc = y ? 0 : MRT_ERR;
            goto done;
        }
        rb = (mrt__sbuf *)calloc((size_t)rows, sizeof(mrt__sbuf));
        if (!rb) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            goto done;
        }
        for (i = 0; i < rows; i++) {
            for (j = 0; j < nin; j++) {
                const mrt_val *p = parts[j];
                mrt_int pr, pw, r, len;
                if (p->n == 0) {
                    continue;
                }
                pr = p->dim[0];
                pw = p->n / pr;
                r = pr == 1 ? 0 : i;
                for (len = pw; len > 0 && ws_trim(mrt_ch(p)[r + (len - 1) * pr]); len--) {
                }
                for (k = 0; k < len; k++) {
                    mrt__sb_putc(&rb[i], mrt_ch(p)[r + k * pr]);
                }
            }
            if ((mrt_int)rb[i].n > w) {
                w = (mrt_int)rb[i].n;
            }
        }
        y = mrt_new2(c, MRT_CHAR, 0, rows, w);
        for (i = 0; i < rows; i++) {
            if (rb[i].oom && y) {
                mrt_free(y);
                y = NULL;
                mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            for (k = 0; y && k < w; k++) {
                mrt_ch(y)[i + k * rows] = k < (mrt_int)rb[i].n ? rb[i].s[k] : (mrt_char)' ';
            }
            mrt__sb_free(&rb[i]);
        }
        free(rb);
        rc = y ? 0 : MRT_ERR;
        goto done;
    }
    {
        /* cell result: elementwise over the cells, char rows broadcast */
        const mrt_val *shape = NULL;
        mrt_int k;
        for (j = 0; j < nin; j++) {
            if (parts[j]->cls == MRT_CELL && parts[j]->n != 1) {
                if (shape && !mrt_same_size(shape, parts[j])) {
                    mrt_error(c, "MATLAB:strcat:InvalidInputSize",
                              "Inputs must be the same size or scalars.");
                    goto done;
                }
                shape = parts[j];
            }
        }
        if (!shape) {
            for (j = 0; j < nin && !shape; j++) {
                if (parts[j]->cls == MRT_CELL) {
                    shape = parts[j];
                }
            }
        }
        y = mrt__like(c, shape, MRT_CELL, 0);
        if (!y) {
            goto done;
        }
        for (k = 0; k < y->n; k++) {
            mrt__sbuf b;
            mrt_val *e;
            memset(&b, 0, sizeof b);
            for (j = 0; j < nin; j++) {
                const mrt_val *p = parts[j];
                mrt_int q;
                if (p->cls == MRT_CELL) {
                    p = mrt_cells(p)[p->n == 1 ? 0 : k];
                    if (p->cls != MRT_CHAR) {
                        mrt__sb_free(&b);
                        mrt_error(c, "MATLAB:strcat:InvalidInputType",
                                  "Inputs must be character arrays or cell arrays of character vectors.");
                        goto done;
                    }
                }
                for (q = 0; q < p->n; q++) {
                    mrt__sb_putc(&b, mrt_ch(p)[q]);
                }
            }
            e = mrt__sb_val(c, &b);
            if (!e) {
                goto done;
            }
            mrt_free(mrt_cells(y)[k]);
            mrt_cells(y)[k] = e;
        }
        rc = 0;
    }
done:
    for (j = 0; j < nin; j++) {
        mrt_free(parts[j]);
    }
    free(parts);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- searching and replacing ---------------------------------------------------------- */
static int match_at(const mrt_char *s, mrt_int n, mrt_int at, const mrt_char *p, mrt_int m, int icase)
{
    mrt_int k;
    if (at + m > n) {
        return 0;
    }
    for (k = 0; k < m; k++) {
        mrt_char x = s[at + k], y = p[k];
        if (icase) {
            x = mrt__lower(x);
            y = mrt__lower(y);
        }
        if (x != y) {
            return 0;
        }
    }
    return 1;
}

typedef struct {
    const mrt_val *old, *rep;
} repargs;

static int rep_one(mrt_ctx *c, const mrt_val *x, mrt_val **y, const void *arg)
{
    const repargs *r = (const repargs *)arg;
    mrt_int n = x->n, m = r->old->n, i, covered = 0, q;
    const mrt_char *s = mrt_ch(x), *p = mrt_ch(r->old);
    mrt__sbuf b;
    if (x->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:strrep:InvalidInputType",
                         "Input strings must be character arrays or cell arrays of character vectors.");
    }
    if (m == 0 || n < m) {
        *y = mrt_ref((mrt_val *)x);
        return 0;
    }
    memset(&b, 0, sizeof b);
    /* every (overlapping) match is replaced; other characters are kept
       unless a match covers them */
    for (i = 0; i < n; i++) {
        if (match_at(s, n, i, p, m, 0)) {
            for (q = 0; q < r->rep->n; q++) {
                mrt__sb_putc(&b, mrt_ch(r->rep)[q]);
            }
            covered = i + m;
        } else if (i >= covered) {
            mrt__sb_putc(&b, s[i]);
        }
    }
    *y = mrt__sb_val(c, &b);
    return *y ? 0 : MRT_ERR;
}

int mrt_bi_strrep(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    repargs r;
    mrt_val *y = NULL;
    MRT_ARGS(3, 3, 1);
    if (!is_text(in[1]) || !is_text(in[2])) {
        return mrt_error(c, "mrt:notImplemented", "strrep with cell patterns is not implemented yet.");
    }
    r.old = in[1];
    r.rep = in[2];
    if (in[0]->cls != MRT_CELL && in[0]->cls != MRT_CHAR) {
        /* MATLAB warns and gives the input back */
        mrt_warning(c, "MATLAB:strrep:InvalidInputType",
                    "Inputs must be character vectors, cell arrays of character vectors, or string arrays.");
        return mrt__ret(out, mrt_ref((mrt_val *)in[0]));
    }
    if (in[0]->cls == MRT_CELL) {
        if (map_cell(c, in[0], rep_one, &r, &y)) {
            return MRT_ERR;
        }
    } else if (rep_one(c, in[0], &y, &r)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

static int find_one(mrt_ctx *c, const mrt_val *x, mrt_val **y, const void *arg)
{
    const mrt_val *p = (const mrt_val *)arg;
    mrt_int n = x->n, m = p->n, i, cnt = 0;
    if (x->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:strfind:InvalidInputType",
                         "Inputs must be character vectors or cell arrays of character vectors.");
    }
    for (i = 0; m && i + m <= n; i++) {
        cnt += match_at(mrt_ch(x), n, i, mrt_ch(p), m, 0);
    }
    if (cnt == 0) {
        *y = mrt_new2(c, MRT_DOUBLE, 0, 0, 0);
        return *y ? 0 : MRT_ERR;
    }
    *y = mrt_new2(c, MRT_DOUBLE, 0, 1, cnt);
    if (!*y) {
        return MRT_ERR;
    }
    cnt = 0;
    for (i = 0; i + m <= n; i++) {
        if (match_at(mrt_ch(x), n, i, mrt_ch(p), m, 0)) {
            mrt_re(*y)[cnt++] = (double)(i + 1);
        }
    }
    return 0;
}

int mrt_bi_strfind(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *y = NULL;
    int force = 0;
    MRT_ARGS(2, 4, 1);
    if (nin == 4) {
        double v;
        if (!mrt_is_string(in[2], "ForceCellOutput") || mrt_get_double(c, in[3], &v)) {
            return mrt_error(c, "MATLAB:strfind:UnknownParameter", "Unknown parameter name.");
        }
        force = v != 0;
    }
    if (in[1]->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:strfind:InvalidInputType",
                         "Inputs must be character vectors or cell arrays of character vectors.");
    }
    if (in[0]->cls == MRT_DOUBLE || in[0]->cls == MRT_LOGICAL) {
        /* MATLAB finds nothing in a number */
        return mrt__ret(out, mrt_new2(c, MRT_DOUBLE, 0, 0, 0));
    }
    if (in[0]->cls == MRT_CELL) {
        if (map_cell(c, in[0], find_one, in[1], &y)) {
            return MRT_ERR;
        }
    } else {
        if (find_one(c, in[0], &y, in[1])) {
            return MRT_ERR;
        }
        if (force) {
            mrt_val *cl = mrt_new2(c, MRT_CELL, 0, 1, 1);
            if (!cl) {
                mrt_free(y);
                return MRT_ERR;
            }
            mrt_free(mrt_cells(cl)[0]);
            mrt_cells(cl)[0] = y;
            y = cl;
        }
    }
    return mrt__ret(out, y);
}

/* contains / startsWith / endsWith: mode 0, 1, 2 */
static int pattern_test(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int mode)
{
    const mrt_val *s = in[0], *p = in[1];
    int icase = 0, k;
    mrt_int i, j, np;
    mrt_val *y;
    MRT_ARGS(2, 4, 1);
    for (k = 2; k + 1 < nin; k += 2) {
        double v;
        if (!mrt_is_string(in[k], "IgnoreCase")) {
            return mrt_error(c, "MATLAB:contains:ParameterName", "Unrecognized parameter name.");
        }
        if (mrt_get_double(c, in[k + 1], &v)) {
            return MRT_ERR;
        }
        icase = v != 0;
    }
    if (nin == 3) {
        return mrt_error(c, "MATLAB:minrhs", "Not enough input arguments.");
    }
    if (!is_text(s) && !is_cellstr(s)) {
        return mrt_error(c, "MATLAB:string:MustBeCharCellArrayOrString",
                         "First argument must be a string array, character vector, or cell array of character vectors.");
    }
    if (!is_text(p) && !is_cellstr(p)) {
        return mrt_error(c, "MATLAB:string:MustBeCharCellArrayOrString",
                         "Search term must be a string array, character vector, or cell array of character vectors.");
    }
    y = s->cls == MRT_CELL ? mrt__like(c, s, MRT_LOGICAL, 0) : mrt_bool_scalar(c, 0);
    if (!y) {
        return MRT_ERR;
    }
    np = p->cls == MRT_CELL ? p->n : 1;
    for (i = 0; i < (s->cls == MRT_CELL ? s->n : 1); i++) {
        const mrt_val *t = s->cls == MRT_CELL ? mrt_cells(s)[i] : s;
        int hit = 0;
        for (j = 0; j < np && !hit; j++) {
            const mrt_val *q = p->cls == MRT_CELL ? mrt_cells(p)[j] : p;
            mrt_int at;
            if (mode == 1) {
                hit = match_at(mrt_ch(t), t->n, 0, mrt_ch(q), q->n, icase);
            } else if (mode == 2) {
                hit = t->n >= q->n && match_at(mrt_ch(t), t->n, t->n - q->n, mrt_ch(q), q->n, icase);
            } else {
                for (at = 0; at + q->n <= t->n && !hit; at++) {
                    hit = match_at(mrt_ch(t), t->n, at, mrt_ch(q), q->n, icase);
                }
            }
        }
        mrt_lg(y)[i] = (mrt_bool)hit;
    }
    return mrt__ret(out, y);
}

int mrt_bi_contains(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return pattern_test(c, nout, out, nin, in, 0);
}

int mrt_bi_startsWith(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return pattern_test(c, nout, out, nin, in, 1);
}

int mrt_bi_endsWith(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return pattern_test(c, nout, out, nin, in, 2);
}

/* ---- strsplit / strjoin ------------------------------------------------------------------ */
/* escape sequences of a delimiter (as sprintf reads them) */
static mrt_val *unescape_val(mrt_ctx *c, const mrt_val *d)
{
    mrt__sbuf b;
    mrt_val *pct, *y, *args[1];
    mrt_int k;
    int rc;
    /* "%" must stay a percent sign: double it before formatting */
    memset(&b, 0, sizeof b);
    for (k = 0; k < d->n; k++) {
        mrt__sb_putc(&b, mrt_ch(d)[k]);
        if (mrt_ch(d)[k] == '%') {
            mrt__sb_putc(&b, '%');
        }
    }
    pct = mrt__sb_val(c, &b);
    if (!pct) {
        return NULL;
    }
    memset(&b, 0, sizeof b);
    args[0] = NULL;
    rc = mrt__sprintf(c, pct, 0, args, &b);
    mrt_free(pct);
    if (rc) {
        mrt__sb_free(&b);
        return NULL;
    }
    y = mrt__sb_val(c, &b);
    return y;
}

int mrt_bi_strsplit(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val **del = NULL, *y = NULL, *mt = NULL;
    int nd = 0, collapse = 1, k, rc = MRT_ERR, j;
    mrt_int i, start, npc = 0, cap = 8, nm = 0;
    mrt_int *ps = NULL, *pe = NULL, *ms = NULL, *me = NULL;
    static const char ws[] = { ' ', '\f', '\n', '\r', '\t', '\v' };
    MRT_ARGS(1, -1, 2);
    s = in[0];
    if (!is_text(s)) {
        return mrt_error(c, "MATLAB:strsplit:InvalidStringType",
                         "First input must be either a character vector or a string scalar.");
    }
    k = 1;
    if (nin >= 2 && !(nin >= 3 && (mrt_is_string(in[1], "CollapseDelimiters") ||
                                   mrt_is_string(in[1], "DelimiterType")))) {
        const mrt_val *d = in[1];
        mrt_int nd0 = d->cls == MRT_CELL ? d->n : 1;
        if (!is_text(d) && !is_cellstr(d)) {
            return mrt_error(c, "MATLAB:strsplit:InvalidDelimiterType",
                             "Delimiter must be a character vector, a string, or a cell array of character "
                             "vectors.");
        }
        del = (mrt_val **)calloc((size_t)nd0 + 1, sizeof(mrt_val *));
        if (!del) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (i = 0; i < nd0; i++) {
            del[i] = unescape_val(c, d->cls == MRT_CELL ? mrt_cells(d)[i] : d);
            if (!del[i]) {
                goto done;
            }
            nd++;
        }
        k = 2;
    } else {
        del = (mrt_val **)calloc(6, sizeof(mrt_val *));
        if (!del) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (j = 0; j < 6; j++) {
            del[j] = mrt_new2(c, MRT_CHAR, 0, 1, 1);
            if (!del[j]) {
                goto done;
            }
            mrt_ch(del[j])[0] = (mrt_char)ws[j];
            nd++;
        }
    }
    for (; k + 1 < nin; k += 2) {
        if (mrt_is_string(in[k], "CollapseDelimiters")) {
            double v;
            if (mrt_get_double(c, in[k + 1], &v)) {
                goto done;
            }
            collapse = v != 0;
        } else if (mrt_is_string(in[k], "DelimiterType")) {
            if (!mrt_is_string(in[k + 1], "Simple")) {
                mrt_error(c, "mrt:notImplemented", "strsplit with regular expressions is not implemented yet.");
                goto done;
            }
        } else {
            mrt_error(c, "MATLAB:strsplit:InvalidParameter", "Invalid parameter name.");
            goto done;
        }
    }
    if (k < nin) {
        mrt_error(c, "MATLAB:strsplit:InvalidParameter", "Parameter names and values must come in pairs.");
        goto done;
    }
    /* longest delimiters first */
    for (j = 1; j < nd; j++) {
        mrt_val *t = del[j];
        int q = j;
        while (q > 0 && del[q - 1]->n < t->n) {
            del[q] = del[q - 1];
            q--;
        }
        del[q] = t;
    }
    ps = (mrt_int *)malloc((size_t)cap * sizeof(mrt_int));
    pe = (mrt_int *)malloc((size_t)cap * sizeof(mrt_int));
    ms = (mrt_int *)malloc((size_t)cap * sizeof(mrt_int));
    me = (mrt_int *)malloc((size_t)cap * sizeof(mrt_int));
    if (!ps || !pe || !ms || !me) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        goto done;
    }
    start = 0;
    i = 0;
    while (i <= s->n) {
        mrt_int len = 0;
        if (i < s->n) {
            for (j = 0; j < nd && !len; j++) {
                if (del[j]->n && match_at(mrt_ch(s), s->n, i, mrt_ch(del[j]), del[j]->n, 0)) {
                    len = del[j]->n;
                }
            }
        }
        if (i == s->n || len) {
            mrt_int dend = i + len;
            if (npc + 1 >= cap) {
                mrt_int *t1, *t2, *t3, *t4;
                cap *= 2;
                t1 = (mrt_int *)realloc(ps, (size_t)cap * sizeof(mrt_int));
                if (t1) {
                    ps = t1;
                }
                t2 = (mrt_int *)realloc(pe, (size_t)cap * sizeof(mrt_int));
                if (t2) {
                    pe = t2;
                }
                t3 = (mrt_int *)realloc(ms, (size_t)cap * sizeof(mrt_int));
                if (t3) {
                    ms = t3;
                }
                t4 = (mrt_int *)realloc(me, (size_t)cap * sizeof(mrt_int));
                if (t4) {
                    me = t4;
                }
                if (!t1 || !t2 || !t3 || !t4) {
                    mrt_error(c, "MATLAB:nomem", "Out of memory.");
                    goto done;
                }
            }
            ps[npc] = start;
            pe[npc] = i;
            npc++;
            if (i == s->n) {
                break;
            }
            /* collapse: further delimiters right after this one */
            while (collapse && dend < s->n) {
                mrt_int l2 = 0;
                for (j = 0; j < nd && !l2; j++) {
                    if (del[j]->n && match_at(mrt_ch(s), s->n, dend, mrt_ch(del[j]), del[j]->n, 0)) {
                        l2 = del[j]->n;
                    }
                }
                if (!l2) {
                    break;
                }
                dend += l2;
            }
            ms[nm] = i;
            me[nm] = dend;
            nm++;
            start = dend;
            i = dend;
            continue;
        }
        i++;
    }
    y = mrt_new2(c, MRT_CELL, 0, 1, npc);
    mt = nout >= 2 ? mrt_new2(c, MRT_CELL, 0, 1, nm) : NULL;
    if (!y || (nout >= 2 && !mt)) {
        goto done;
    }
    for (i = 0; i < npc; i++) {
        /* empty pieces are '' (0x0) as in MATLAB */
        mrt_val *e = pe[i] > ps[i] ? new_text(c, mrt_ch(s) + ps[i], pe[i] - ps[i]) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
        if (!e) {
            goto done;
        }
        mrt_free(mrt_cells(y)[i]);
        mrt_cells(y)[i] = e;
    }
    for (i = 0; mt && i < nm; i++) {
        mrt_val *e = new_text(c, mrt_ch(s) + ms[i], me[i] - ms[i]);
        if (!e) {
            goto done;
        }
        mrt_free(mrt_cells(mt)[i]);
        mrt_cells(mt)[i] = e;
    }
    rc = 0;
done:
    if (del) {
        for (j = 0; j < nd; j++) {
            mrt_free(del[j]);
        }
        free(del);
    }
    free(ps);
    free(pe);
    free(ms);
    free(me);
    if (rc) {
        mrt_free(y);
        mrt_free(mt);
        return MRT_ERR;
    }
    if (nout >= 2) {
        out[1] = mt;
    }
    return mrt__ret(out, y);
}

int mrt_bi_strjoin(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *cs = in[0];
    mrt_val *d = NULL;
    mrt__sbuf b;
    mrt_int k, q;
    MRT_ARGS(1, 2, 1);
    if (!is_cellstr(cs) || (cs->n && !mrt_is_vector(cs))) {
        return mrt_error(c, "MATLAB:strjoin:InvalidCellType",
                         "First input must be a 1xN cell array of character vectors.");
    }
    if (cs->n == 0 && nin == 1) {
        return mrt__ret(out, mrt_new2(c, MRT_CHAR, 0, 0, 0));    /* '' (0x0) */
    }
    if (nin == 2) {
        if (in[1]->cls == MRT_CELL) {
            if (!is_cellstr(in[1]) || in[1]->n != (cs->n ? cs->n - 1 : 0)) {
                return mrt_error(c, "MATLAB:strjoin:WrongNumberOfDelimiterElements",
                                 "Delimiter cell array must have one fewer element than the input cell array.");
            }
            d = mrt_ref((mrt_val *)in[1]);
        } else if (is_text(in[1])) {
            d = unescape_val(c, in[1]);
            if (!d) {
                return MRT_ERR;
            }
        } else {
            return mrt_error(c, "MATLAB:strjoin:InvalidDelimiterType",
                             "Delimiter must be a character vector or a cell array of character vectors.");
        }
    } else {
        d = mrt_str(c, " ");
        if (!d) {
            return MRT_ERR;
        }
    }
    memset(&b, 0, sizeof b);
    for (k = 0; k < cs->n; k++) {
        const mrt_val *e = mrt_cells(cs)[k];
        if (k) {
            const mrt_val *dd = d->cls == MRT_CELL ? mrt_cells(d)[k - 1] : d;
            for (q = 0; q < dd->n; q++) {
                mrt__sb_putc(&b, mrt_ch(dd)[q]);
            }
        }
        for (q = 0; q < e->n; q++) {
            mrt__sb_putc(&b, mrt_ch(e)[q]);
        }
    }
    mrt_free(d);
    return mrt__ret(out, mrt__sb_val(c, &b));
}

/* ---- str2double --------------------------------------------------------------------------- */
/* parse a real number at s[*i]: digits with thousands commas, point,
   exponent, or Inf/NaN; returns 1 and advances */
static int parse_real(const mrt_char *s, mrt_int n, mrt_int *i, double *v)
{
    char buf[512];
    int j = 0, digits = 0;
    mrt_int k = *i;
    if (k < n && (s[k] == '+' || s[k] == '-')) {
        buf[j++] = (char)s[k++];
    }
    if (k + 2 < n + 0 && (s[k] == 'I' || s[k] == 'i') && (s[k + 1] == 'n' || s[k + 1] == 'N') &&
        (s[k + 2] == 'f' || s[k + 2] == 'F')) {
        k += 3;
        *v = j && buf[0] == '-' ? -HUGE_VAL : HUGE_VAL;
        *i = k;
        return 1;
    }
    if (k + 2 < n + 0 && (s[k] == 'N' || s[k] == 'n') && (s[k + 1] == 'a' || s[k + 1] == 'A') &&
        (s[k + 2] == 'N' || s[k + 2] == 'n')) {
        k += 3;
        *v = NAN;
        *i = k;
        return 1;
    }
    while (k < n && j < 500 && ((s[k] >= '0' && s[k] <= '9') || s[k] == ',')) {   /* commas anywhere are dropped */
        if (s[k] != ',') {
            buf[j++] = (char)s[k];
            digits++;
        }
        k++;
    }
    if (k < n && s[k] == '.') {
        buf[j++] = '.';
        k++;
        while (k < n && j < 500 && s[k] >= '0' && s[k] <= '9') {
            buf[j++] = (char)s[k++];
            digits++;
        }
    }
    if (!digits) {
        return 0;
    }
    if (k < n && (s[k] == 'e' || s[k] == 'E')) {
        mrt_int k2 = k + 1;
        int j2 = j;
        char tmp[512];
        memcpy(tmp, buf, (size_t)j);
        tmp[j2++] = 'e';
        if (k2 < n && (s[k2] == '+' || s[k2] == '-')) {
            tmp[j2++] = (char)s[k2++];
        }
        if (k2 < n && s[k2] >= '0' && s[k2] <= '9') {
            while (k2 < n && j2 < 500 && s[k2] >= '0' && s[k2] <= '9') {
                tmp[j2++] = (char)s[k2++];
            }
            memcpy(buf, tmp, (size_t)j2);
            j = j2;
            k = k2;
        }
    }
    buf[j] = 0;
    *v = strtod(buf, NULL);
    *i = k;
    return 1;
}

static void skip_ws(const mrt_char *s, mrt_int n, mrt_int *i)
{
    while (*i < n && ws_any(s[*i])) {
        (*i)++;
    }
}

static int is_imag_unit(mrt_char ch)
{
    return ch == 'i' || ch == 'j' || ch == 'I' || ch == 'J';
}

/* text -> number (NaN when it is not one number) */
static void parse_number(const mrt_char *s, mrt_int n, double *re, double *im)
{
    mrt_int i = 0;
    double a = 0, b = 0;
    int neg;
    *re = NAN;
    *im = 0;
    skip_ws(s, n, &i);
    /* first term: real, or imaginary (number? [*] i) */
    {
        mrt_int k = i;
        neg = k < n && s[k] == '-';
        if (k < n && (s[k] == '+' || s[k] == '-') && k + 1 < n && is_imag_unit(s[k + 1]) &&
            !(k + 2 < n && (s[k + 2] == 'n' || s[k + 2] == 'N'))) {
            b = neg ? -1 : 1;
            a = neg ? -0.0 : 0.0;   /* MATLAB: '-j' is -0 - 1i */
            i = k + 2;
            goto tail;
        }
        if (k < n && is_imag_unit(s[k]) && !(k + 1 < n && (s[k + 1] == 'n' || s[k + 1] == 'N'))) {
            b = 1;
            i = k + 1;
            goto tail;
        }
        if (!parse_real(s, n, &i, &a)) {
            return;
        }
        if (i < n && s[i] == '*' && i + 1 < n && is_imag_unit(s[i + 1])) {
            b = a;
            a = neg ? -0.0 : 0.0;
            i += 2;
            goto tail;
        }
        if (i < n && is_imag_unit(s[i])) {
            b = a;
            a = neg ? -0.0 : 0.0;
            i++;
            goto tail;
        }
    }
    skip_ws(s, n, &i);
    if (i < n && (s[i] == '+' || s[i] == '-')) {
        int sg = s[i] == '-' ? -1 : 1;
        double t;
        i++;
        skip_ws(s, n, &i);
        if (i < n && is_imag_unit(s[i])) {
            b = sg;
            i++;
        } else {
            if (i < n && (s[i] == '+' || s[i] == '-')) {
                return;
            }
            if (!parse_real(s, n, &i, &t)) {
                return;
            }
            if (i < n && s[i] == '*') {
                i++;
            }
            if (!(i < n && is_imag_unit(s[i]))) {
                return;
            }
            i++;
            b = sg * t;
        }
    }
tail:
    skip_ws(s, n, &i);
    if (i != n) {
        return;
    }
    *re = a;
    *im = b;
}

int mrt_bi_str2double(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    mrt_val *y;
    mrt_int k, n;
    int cx = 0;
    double *re, *im;
    MRT_ARGS(1, 1, 1);
    if (x->cls == MRT_CELL) {
        n = x->n;
    } else {
        n = 1;
    }
    re = (double *)malloc(((size_t)n + 1) * sizeof(double));
    im = (double *)malloc(((size_t)n + 1) * sizeof(double));
    if (!re || !im) {
        free(re);
        free(im);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (k = 0; k < n; k++) {
        const mrt_val *t = x->cls == MRT_CELL ? mrt_cells(x)[k] : x;
        re[k] = NAN;
        im[k] = 0;
        if (t->cls == MRT_CHAR) {
            /* a char matrix is read as its characters in column order */
            parse_number(mrt_ch(t), t->n, &re[k], &im[k]);
            if (im[k] != 0) {
                cx = 1;
            }
        }
    }
    y = x->cls == MRT_CELL ? mrt_new(c, MRT_DOUBLE, cx, x->nd, x->dim) : mrt_new2(c, MRT_DOUBLE, cx, 1, 1);
    if (y) {
        for (k = 0; k < n; k++) {
            if (cx) {
                mrt_cx(y)[2 * k] = re[k];
                mrt_cx(y)[2 * k + 1] = im[k];
            } else {
                mrt_re(y)[k] = re[k];
            }
        }
    }
    free(re);
    free(im);
    if (!y) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}
