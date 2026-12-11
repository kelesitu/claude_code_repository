/*
 * mrt_regex.c - regular expressions: regexp, regexpi, regexprep.
 *
 * MATLAB's dialect (Perl-like): . (matches newline by default) [] [^]
 * \d \D \w \W \s \S, escapes \a \b(backspace) \f \n \r \t \v \e \xN
 * \x{N} \oN \o{N}, word anchors \< \>, ^ $, groups ( ) (?: ) (?<name> ),
 * look-around (?= ) (?! ) (?<= ) (?<! ), atomic (?> ), comments (?# ),
 * (?i) (?-i), quantifiers * + ? {n} {n,} {n,m} with lazy (?) and
 * possessive (+) forms, back references \N \k<name>.
 *
 * The pattern is compiled to a small program run by a backtracking
 * machine with an explicit stack (no recursion on the subject length).
 * Empty matches are skipped unless 'emptymatch' is given, as MATLAB does.
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- program ------------------------------------------------------------------- */
enum {
    I_CHAR, I_ANY, I_ANYNL, I_CLASS, I_SPLIT, I_JMP, I_SAVE, I_MATCH, I_BOL, I_EOL, I_WSTART, I_WEND,
    I_BACKREF, I_LOOK, I_ATOMIC, I_MARK, I_CHECK, I_ENDAT
};

typedef struct {
    int op;
    int x, y;          /* jump targets / slot / sub-program start */
    int neg, behind;   /* look-around */
    mrt_char ch;
} inst;

typedef struct {
    int neg;
    int nr;
    mrt_char *lo, *hi;
    unsigned esc;      /* bit 0..5: \d \D \w \W \s \S */
} cclass;

/* parse tree */
enum { N_EMPTY, N_CHAR, N_ANY, N_CLASS, N_CAT, N_ALT, N_REP, N_GROUP, N_BOL, N_EOL, N_WSTART, N_WEND, N_BACKREF,
       N_LOOK, N_ATOMIC };

typedef struct {
    int type;
    int a, b;          /* children (node indices) */
    int min, max;      /* N_REP; max < 0: unbounded */
    int greedy, poss;
    int group;         /* N_GROUP: capture index (0: none); N_BACKREF */
    int neg, behind;
    int icase;
    mrt_char ch;
    int cls;
} node;

typedef struct {
    mrt_ctx *c;
    const mrt_char *p;
    mrt_int np, at;
    node *nd;
    int nn, capn;
    cclass *cl;
    int ncl, capcl;
    inst *code;
    int ncode, capcode;
    int ngroup;
    char **names;      /* names[k]: name of group k+1 or NULL */
    int nloop;
    int icase, dotall, lineanch;
    int err;
    int unopen; /* failed on an unclosed ( */
} rx;

static int rx_fail(rx *r, const char *id, const char *msg)
{
    if (!r->err) {
        mrt_error(r->c, id, "%s", msg);
    }
    r->err = 1;
    if (strncmp(msg, "Unmatched (", 11) == 0) {
        r->unopen = 1;
    }
    return -1;
}

static int new_node(rx *r, int type)
{
    if (r->nn == r->capn) {
        int nc = r->capn ? 2 * r->capn : 32;
        node *t = (node *)realloc(r->nd, (size_t)nc * sizeof(node));
        if (!t) {
            return rx_fail(r, "MATLAB:nomem", "Out of memory.");
        }
        r->nd = t;
        r->capn = nc;
    }
    memset(&r->nd[r->nn], 0, sizeof(node));
    r->nd[r->nn].type = type;
    r->nd[r->nn].a = r->nd[r->nn].b = -1;
    r->nd[r->nn].icase = r->icase;
    return r->nn++;
}

static int emit(rx *r, int op)
{
    if (r->ncode == r->capcode) {
        int nc = r->capcode ? 2 * r->capcode : 64;
        inst *t;
        if (nc > 200000) {
            return rx_fail(r, "MATLAB:regexp:tooComplex", "The regular expression is too complex.");
        }
        t = (inst *)realloc(r->code, (size_t)nc * sizeof(inst));
        if (!t) {
            return rx_fail(r, "MATLAB:nomem", "Out of memory.");
        }
        r->code = t;
        r->capcode = nc;
    }
    memset(&r->code[r->ncode], 0, sizeof(inst));
    r->code[r->ncode].op = op;
    return r->ncode++;
}

/* ---- parser ---------------------------------------------------------------------- */
static int peek(rx *r)
{
    return r->at < r->np ? (int)r->p[r->at] : -1;
}

static int hexval(mrt_char h)
{
    return h >= '0' && h <= '9' ? h - '0' : h >= 'a' && h <= 'f' ? h - 'a' + 10 : h >= 'A' && h <= 'F' ? h - 'A' + 10 : -1;
}

/* numeric escape after \x or \o: returns the code */
static mrt_char num_escape(rx *r, int base)
{
    unsigned v = 0;
    int brace = peek(r) == '{', nd = 0;
    if (brace) {
        r->at++;
    }
    while (r->at < r->np) {
        int d = base == 16 ? hexval(r->p[r->at]) : (r->p[r->at] >= '0' && r->p[r->at] <= '7' ? r->p[r->at] - '0' : -1);
        if (d < 0 || (!brace && nd >= (base == 16 ? 4 : 6))) {
            break;
        }
        v = v * (unsigned)base + (unsigned)d;
        nd++;
        r->at++;
    }
    if (brace && peek(r) == '}') {
        r->at++;
    }
    return (mrt_char)v;
}

/* escape (after the backslash) that stands for one character, or -1 */
static int simple_escape(rx *r, mrt_char e)
{
    switch (e) {
    case 'a': return 7;
    case 'b': return 8;
    case 'f': return 12;
    case 'n': return 10;
    case 'r': return 13;
    case 't': return 9;
    case 'v': return 11;
    case 'e': return 27;
    case 'x': return num_escape(r, 16);
    case 'o': return num_escape(r, 8);
    default: return -1;
    }
}

static int esc_bit(mrt_char e)
{
    const char *s = "dDwWsS";
    const char *q = e < 128 ? strchr(s, (int)e) : NULL;
    return q && e ? 1 << (int)(q - s) : 0;
}

static int add_range(rx *r, cclass *k, mrt_char lo, mrt_char hi)
{
    mrt_char *a = (mrt_char *)realloc(k->lo, (size_t)(k->nr + 1) * sizeof(mrt_char));
    mrt_char *b;
    if (!a) {
        return rx_fail(r, "MATLAB:nomem", "Out of memory.");
    }
    k->lo = a;
    b = (mrt_char *)realloc(k->hi, (size_t)(k->nr + 1) * sizeof(mrt_char));
    if (!b) {
        return rx_fail(r, "MATLAB:nomem", "Out of memory.");
    }
    k->hi = b;
    k->lo[k->nr] = lo;
    k->hi[k->nr] = hi;
    k->nr++;
    return 0;
}

static int new_class(rx *r)
{
    if (r->ncl == r->capcl) {
        int nc = r->capcl ? 2 * r->capcl : 8;
        cclass *t = (cclass *)realloc(r->cl, (size_t)nc * sizeof(cclass));
        if (!t) {
            return rx_fail(r, "MATLAB:nomem", "Out of memory.");
        }
        r->cl = t;
        r->capcl = nc;
    }
    memset(&r->cl[r->ncl], 0, sizeof(cclass));
    return r->ncl++;
}

static int parse_class(rx *r)
{
    int ci = new_class(r), first = 1, n;
    if (ci < 0) {
        return -1;
    }
    if (peek(r) == '^') {
        r->cl[ci].neg = 1;
        r->at++;
    }
    for (;;) {
        int ch = peek(r), lo;
        if (ch < 0) {
            return rx_fail(r, "MATLAB:regexp:UnmatchedBracket", "Unmatched [ in the expression.");
        }
        if (ch == ']' && !first) {
            r->at++;
            break;
        }
        first = 0;
        r->at++;
        if (ch == '\\' && r->at < r->np) {
            mrt_char e = r->p[r->at++];
            int bit = esc_bit(e), sv;
            if (bit) {
                r->cl[ci].esc |= (unsigned)bit;
                continue;
            }
            sv = simple_escape(r, e);
            lo = sv >= 0 ? sv : e;
        } else {
            lo = ch;
        }
        if (peek(r) == '-' && r->at + 1 < r->np && r->p[r->at + 1] != ']') {
            int hi;
            r->at++;
            hi = r->p[r->at++];
            if (hi == '\\' && r->at < r->np) {
                mrt_char e = r->p[r->at++];
                int sv = simple_escape(r, e);
                hi = sv >= 0 ? sv : e;
            }
            if (hi < lo) {
                return rx_fail(r, "MATLAB:regexp:InvalidRange", "Invalid range in a character class.");
            }
            if (add_range(r, &r->cl[ci], (mrt_char)lo, (mrt_char)hi)) {
                return -1;
            }
        } else if (add_range(r, &r->cl[ci], (mrt_char)lo, (mrt_char)lo)) {
            return -1;
        }
    }
    n = new_node(r, N_CLASS);
    if (n >= 0) {
        r->nd[n].cls = ci;
    }
    return n;
}

static int parse_alt(rx *r);

static int cat2(rx *r, int a, int b)
{
    int n;
    if (a < 0) {
        return b;
    }
    if (b < 0) {
        return a;
    }
    n = new_node(r, N_CAT);
    if (n >= 0) {
        r->nd[n].a = a;
        r->nd[n].b = b;
    }
    return n;
}

static int parse_group(rx *r)
{
    int n, inner, kind = N_GROUP, neg = 0, behind = 0, cap = 1, save_icase = r->icase;
    char name[64];
    name[0] = 0;
    if (peek(r) == '?') {
        int ch;
        r->at++;
        ch = peek(r);
        r->at++;
        cap = 0;
        if (ch == ':') {
            kind = N_GROUP;
        } else if (ch == '=' || ch == '!') {
            kind = N_LOOK;
            neg = ch == '!';
        } else if (ch == '>') {
            kind = N_ATOMIC;
        } else if (ch == '#') {
            while (peek(r) >= 0 && peek(r) != ')') {
                r->at++;
            }
            if (peek(r) != ')') {
                return rx_fail(r, "MATLAB:regexp:UnmatchedParen", "Unmatched ( in the expression.");
            }
            r->at++;
            return new_node(r, N_EMPTY);
        } else if (ch == '<' && (peek(r) == '=' || peek(r) == '!')) {
            kind = N_LOOK;
            behind = 1;
            neg = peek(r) == '!';
            r->at++;
        } else if (ch == '<') {
            int k = 0;
            while (peek(r) >= 0 && peek(r) != '>' && k < 63) {
                name[k++] = (char)r->p[r->at++];
            }
            name[k] = 0;
            if (peek(r) != '>' || k == 0) {
                return rx_fail(r, "MATLAB:regexp:InvalidName", "Invalid group name.");
            }
            r->at++;
            cap = 1;
        } else if (ch == 'i' || ch == '-') {
            /* (?i) (?-i) (?i:...) */
            int on = ch == 'i';
            if (ch == '-') {
                if (peek(r) != 'i') {
                    return rx_fail(r, "mrt:notImplemented", "This regular expression mode is not implemented.");
                }
                r->at++;
            }
            if (peek(r) == ')') {
                r->at++;
                r->icase = on;
                return new_node(r, N_EMPTY);
            }
            if (peek(r) != ':') {
                return rx_fail(r, "mrt:notImplemented", "This regular expression mode is not implemented.");
            }
            r->at++;
            r->icase = on;
        } else {
            return rx_fail(r, "mrt:notImplemented", "This regular expression construct is not implemented.");
        }
    }
    {
        int gi = 0;
        if (cap) {
            char **t = (char **)realloc(r->names, (size_t)(r->ngroup + 1) * sizeof(char *));
            if (!t) {
                return rx_fail(r, "MATLAB:nomem", "Out of memory.");
            }
            r->names = t;
            r->names[r->ngroup] = NULL;
            if (name[0]) {
                r->names[r->ngroup] = (char *)malloc(strlen(name) + 1);
                if (!r->names[r->ngroup]) {
                    return rx_fail(r, "MATLAB:nomem", "Out of memory.");
                }
                strcpy(r->names[r->ngroup], name);
            }
            gi = ++r->ngroup;
        }
        inner = parse_alt(r);
        if (r->err) {
            return -1;
        }
        if (peek(r) != ')') {
            return rx_fail(r, "MATLAB:regexp:UnmatchedParen", "Unmatched ( in the expression.");
        }
        r->at++;
        r->icase = save_icase;
        n = new_node(r, kind);
        if (n < 0) {
            return -1;
        }
        r->nd[n].a = inner;
        r->nd[n].group = gi;
        r->nd[n].neg = neg;
        r->nd[n].behind = behind;
    }
    return n;
}

static int parse_atom(rx *r)
{
    int ch = peek(r), n;
    r->at++;
    switch (ch) {
    case '.':
        return new_node(r, N_ANY);
    case '^':
        return new_node(r, N_BOL);
    case '$':
        return new_node(r, N_EOL);
    case '[':
        return parse_class(r);
    case '(':
        return parse_group(r);
    case '\\': {
        mrt_char e;
        int bit, sv;
        if (r->at >= r->np) {
            n = new_node(r, N_CHAR);
            if (n >= 0) {
                r->nd[n].ch = '\\';
            }
            return n;
        }
        e = r->p[r->at++];
        bit = esc_bit(e);
        if (bit) {
            int ci = new_class(r);
            if (ci < 0) {
                return -1;
            }
            r->cl[ci].esc = (unsigned)bit;
            n = new_node(r, N_CLASS);
            if (n >= 0) {
                r->nd[n].cls = ci;
            }
            return n;
        }
        if (e == '<') {
            return new_node(r, N_WSTART);
        }
        if (e == '>') {
            return new_node(r, N_WEND);
        }
        if (e >= '1' && e <= '9') {
            int g = e - '0';
            while (r->at < r->np && r->p[r->at] >= '0' && r->p[r->at] <= '9' && g * 10 + (r->p[r->at] - '0') <= r->ngroup) {
                g = g * 10 + (r->p[r->at++] - '0');
            }
            n = new_node(r, N_BACKREF);
            if (n >= 0) {
                r->nd[n].group = g;
            }
            return n;
        }
        if (e == 'k' && peek(r) == '<') {
            char name[64];
            int k = 0, g;
            r->at++;
            while (peek(r) >= 0 && peek(r) != '>' && k < 63) {
                name[k++] = (char)r->p[r->at++];
            }
            name[k] = 0;
            if (peek(r) == '>') {
                r->at++;
            }
            for (g = 0; g < r->ngroup; g++) {
                if (r->names[g] && strcmp(r->names[g], name) == 0) {
                    break;
                }
            }
            if (g == r->ngroup) {
                return rx_fail(r, "MATLAB:regexp:InvalidName", "Reference to an unknown group name.");
            }
            n = new_node(r, N_BACKREF);
            if (n >= 0) {
                r->nd[n].group = g + 1;
            }
            return n;
        }
        sv = simple_escape(r, e);
        n = new_node(r, N_CHAR);
        if (n >= 0) {
            r->nd[n].ch = (mrt_char)(sv >= 0 ? sv : e);
        }
        return n;
    }
    default:
        n = new_node(r, N_CHAR);
        if (n >= 0) {
            r->nd[n].ch = (mrt_char)ch;
        }
        return n;
    }
}

/* {n}, {n,}, {n,m} at r->at (after '{'); 0 if not a quantifier */
static int parse_braces(rx *r, int *mn, int *mx)
{
    mrt_int k = r->at;
    long a = 0, b = -1;
    int da = 0, db = 0;
    while (k < r->np && r->p[k] >= '0' && r->p[k] <= '9' && a < 100000) {
        a = a * 10 + (r->p[k++] - '0');
        da++;
    }
    if (!da) {
        return 0;
    }
    if (k < r->np && r->p[k] == ',') {
        k++;
        b = 0;
        while (k < r->np && r->p[k] >= '0' && r->p[k] <= '9' && b < 100000) {
            b = b * 10 + (r->p[k++] - '0');
            db++;
        }
        if (!db) {
            b = -1;
        }
    } else {
        b = a;
    }
    if (k >= r->np || r->p[k] != '}') {
        return 0;
    }
    if (b >= 0 && b < a) {
        return 0;
    }
    r->at = k + 1;
    *mn = (int)a;
    *mx = (int)b;
    return 1;
}

static int parse_seq(rx *r)
{
    int seq = -1;
    for (;;) {
        int ch = peek(r), atom, mn, mx;
        if (ch < 0 || ch == '|' || ch == ')') {
            break;
        }
        if (ch == '*' || ch == '+' || ch == '?') {
            return rx_fail(r, "MATLAB:regexp:NothingToRepeat", "Quantifier without anything to repeat.");
        }
        atom = parse_atom(r);
        if (r->err) {
            return -1;
        }
        for (;;) {
            ch = peek(r);
            if (ch == '*') {
                mn = 0;
                mx = -1;
                r->at++;
            } else if (ch == '+') {
                mn = 1;
                mx = -1;
                r->at++;
            } else if (ch == '?') {
                mn = 0;
                mx = 1;
                r->at++;
            } else if (ch == '{') {
                r->at++;
                if (!parse_braces(r, &mn, &mx)) {
                    r->at--;
                    break;
                }
            } else {
                break;
            }
            {
                int n = new_node(r, N_REP);
                if (n < 0) {
                    return -1;
                }
                r->nd[n].a = atom;
                r->nd[n].min = mn;
                r->nd[n].max = mx;
                r->nd[n].greedy = 1;
                if (peek(r) == '?') {
                    r->nd[n].greedy = 0;
                    r->at++;
                } else if (peek(r) == '+') {
                    r->nd[n].poss = 1;
                    r->at++;
                }
                atom = n;
            }
        }
        seq = cat2(r, seq, atom);
        if (r->err) {
            return -1;
        }
    }
    if (seq < 0) {
        seq = new_node(r, N_EMPTY);
    }
    return seq;
}

static int parse_alt(rx *r)
{
    int left = parse_seq(r);
    while (!r->err && peek(r) == '|') {
        int right, n;
        r->at++;
        right = parse_seq(r);
        if (r->err) {
            return -1;
        }
        n = new_node(r, N_ALT);
        if (n < 0) {
            return -1;
        }
        r->nd[n].a = left;
        r->nd[n].b = right;
        left = n;
    }
    return left;
}

/* ---- code generation ------------------------------------------------------------------ */
static void gen(rx *r, int n);

static void gen_sub(rx *r, int n, int *start, int behind)
{
    /* a sub-program after the main code: jump over it */
    int j = emit(r, I_JMP), s;
    if (j < 0) {
        return;
    }
    s = r->ncode;
    gen(r, n);
    if (behind) {
        emit(r, I_ENDAT);
    }
    emit(r, I_MATCH);
    if (r->err) {
        return;
    }
    r->code[j].x = r->ncode;
    *start = s;
}

static void gen(rx *r, int n)
{
    node *d;
    int k;
    if (r->err || n < 0) {
        return;
    }
    d = &r->nd[n];
    switch (d->type) {
    case N_EMPTY:
        break;
    case N_CHAR:
        k = emit(r, I_CHAR);
        if (k >= 0) {
            r->code[k].ch = d->ch;
            r->code[k].neg = d->icase;
        }
        break;
    case N_ANY:
        emit(r, r->dotall ? I_ANY : I_ANYNL);
        break;
    case N_CLASS:
        k = emit(r, I_CLASS);
        if (k >= 0) {
            r->code[k].x = d->cls;
            r->code[k].neg = d->icase;
        }
        break;
    case N_BOL:
        emit(r, I_BOL);
        break;
    case N_EOL:
        emit(r, I_EOL);
        break;
    case N_WSTART:
        emit(r, I_WSTART);
        break;
    case N_WEND:
        emit(r, I_WEND);
        break;
    case N_BACKREF:
        k = emit(r, I_BACKREF);
        if (k >= 0) {
            r->code[k].x = d->group;
            r->code[k].neg = d->icase;
        }
        break;
    case N_CAT:
        gen(r, d->a);
        gen(r, r->nd[n].b);
        break;
    case N_ALT: {
        int s = emit(r, I_SPLIT), j;
        if (s < 0) {
            return;
        }
        r->code[s].x = r->ncode;
        gen(r, r->nd[n].a);
        j = emit(r, I_JMP);
        if (j < 0) {
            return;
        }
        r->code[s].y = r->ncode;
        gen(r, r->nd[n].b);
        if (!r->err) {
            r->code[j].x = r->ncode;
        }
        break;
    }
    case N_GROUP: {
        int g = d->group;
        if (g) {
            k = emit(r, I_SAVE);
            if (k >= 0) {
                r->code[k].x = 2 * g;
            }
        }
        gen(r, r->nd[n].a);
        if (g) {
            k = emit(r, I_SAVE);
            if (k >= 0) {
                r->code[k].x = 2 * g + 1;
            }
        }
        break;
    }
    case N_LOOK:
    case N_ATOMIC: {
        int start = 0, type = d->type, neg = d->neg, behind = d->behind, a = d->a;
        k = emit(r, type == N_LOOK ? I_LOOK : I_ATOMIC);
        if (k < 0) {
            return;
        }
        gen_sub(r, a, &start, type == N_LOOK && behind);
        if (!r->err) {
            r->code[k].x = start;
            r->code[k].neg = neg;
            r->code[k].behind = behind;
        }
        break;
    }
    case N_REP: {
        int a = d->a, mn = d->min, mx = d->max, greedy = d->greedy, poss = d->poss, i;
        if (poss) {
            int start = 0;
            /* possessive: an atomic group around the greedy loop */
            r->nd[n].poss = 0;
            k = emit(r, I_ATOMIC);
            if (k < 0) {
                return;
            }
            gen_sub(r, n, &start, 0);
            r->nd[n].poss = 1;
            if (!r->err) {
                r->code[k].x = start;
            }
            break;
        }
        for (i = 0; i < mn && !r->err; i++) {
            gen(r, a);
        }
        if (mx < 0) {
            int loop = r->nloop++, top = emit(r, I_SPLIT), m, j;
            if (top < 0) {
                return;
            }
            m = emit(r, I_MARK);
            if (m < 0) {
                return;
            }
            r->code[m].x = loop;
            gen(r, a);
            k = emit(r, I_CHECK);
            j = emit(r, I_JMP);
            if (k < 0 || j < 0) {
                return;
            }
            r->code[k].x = loop;
            r->code[k].y = r->ncode;
            r->code[j].x = top;
            if (greedy) {
                r->code[top].x = top + 1;
                r->code[top].y = r->ncode;
            } else {
                r->code[top].x = r->ncode;
                r->code[top].y = top + 1;
            }
        } else {
            int *fix = (int *)malloc((size_t)(mx - mn + 1) * sizeof(int)), nf = 0;
            if (!fix) {
                rx_fail(r, "MATLAB:nomem", "Out of memory.");
                return;
            }
            for (i = mn; i < mx && !r->err; i++) {
                int s = emit(r, I_SPLIT);
                if (s < 0) {
                    break;
                }
                fix[nf++] = s;
                if (greedy) {
                    r->code[s].x = s + 1;
                } else {
                    r->code[s].y = s + 1;
                }
                gen(r, a);
            }
            for (i = 0; i < nf && !r->err; i++) {
                if (greedy) {
                    r->code[fix[i]].y = r->ncode;
                } else {
                    r->code[fix[i]].x = r->ncode;
                }
            }
            free(fix);
        }
        break;
    }
    default:
        break;
    }
}

static void rx_free(rx *r)
{
    int k;
    for (k = 0; k < r->ncl; k++) {
        free(r->cl[k].lo);
        free(r->cl[k].hi);
    }
    for (k = 0; k < r->ngroup && r->names; k++) {
        free(r->names[k]);
    }
    free(r->names);
    free(r->cl);
    free(r->nd);
    free(r->code);
    memset(r, 0, sizeof *r);
}

static int rx_compile(mrt_ctx *c, rx *r, const mrt_val *pat, int icase, int dotall, int lineanch)
{
    int root;
    memset(r, 0, sizeof *r);
    r->c = c;
    r->p = mrt_ch(pat);
    r->np = pat->n;
    r->icase = icase;
    r->dotall = dotall;
    r->lineanch = lineanch;
    root = parse_alt(r);
    if (!r->err && r->at < r->np) {
        rx_fail(r, "MATLAB:regexp:UnmatchedParen", "Unmatched ) in the expression.");
    }
    if (!r->err) {
        gen(r, root);
        emit(r, I_MATCH);
    }
    if (r->err) {
        int un = r->unopen;
        rx_free(r);
        if (un) {
            /* MATLAB: an unclosed ( matches nothing, without an error */
            mrt_clear_error(c);
            memset(r, 0, sizeof *r);
            r->c = c;
            r->unopen = 1;
        }
        return MRT_ERR;
    }
    return 0;
}

/* ---- machine ------------------------------------------------------------------------- */
static int is_word(mrt_char ch)
{
    return (ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') || (ch >= '0' && ch <= '9') || ch == '_' ||
           (ch >= 0xC0 && ch != 0xD7 && ch != 0xF7);
}

static int is_space(mrt_char ch)
{
    return ch == ' ' || (ch >= 9 && ch <= 13);
}

static int class_has1(const cclass *k, mrt_char ch)
{
    int i;
    unsigned e = k->esc;
    for (i = 0; i < k->nr; i++) {
        if (ch >= k->lo[i] && ch <= k->hi[i]) {
            return 1;
        }
    }
    if (((e & 1u) && ch >= '0' && ch <= '9') || ((e & 2u) && !(ch >= '0' && ch <= '9')) ||
        ((e & 4u) && is_word(ch)) || ((e & 8u) && !is_word(ch)) || ((e & 16u) && is_space(ch)) ||
        ((e & 32u) && !is_space(ch))) {
        return 1;
    }
    return 0;
}

static int class_has(const cclass *k, mrt_char ch, int icase)
{
    int in = class_has1(k, ch);
    if (!in && icase) {
        in = class_has1(k, mrt__lower(ch)) || class_has1(k, mrt__upper(ch));
    }
    return k->neg ? !in : in;
}

static int ch_eq(mrt_char a, mrt_char b, int icase)
{
    return a == b || (icase && mrt__lower(a) == mrt__lower(b));
}

typedef struct {
    int kind;          /* 0 branch, 1 restore slot */
    int pc;
    mrt_int sp;
    int slot;
    mrt_int old;
} frame;

typedef struct {
    const rx *r;
    const mrt_char *s;
    mrt_int n;
    int nslot;         /* 2*(ngroup+1) + nloop */
    long budget;
    int notempty;
    frame *st;
    int nst, capst;
    int err;
} vm;

static int push(vm *m, int kind, int pc, mrt_int sp, int slot, mrt_int old)
{
    if (m->nst == m->capst) {
        int nc = m->capst ? 2 * m->capst : 64;
        frame *t = (frame *)realloc(m->st, (size_t)nc * sizeof(frame));
        if (!t) {
            m->err = 1;
            return -1;
        }
        m->st = t;
        m->capst = nc;
    }
    m->st[m->nst].kind = kind;
    m->st[m->nst].pc = pc;
    m->st[m->nst].sp = sp;
    m->st[m->nst].slot = slot;
    m->st[m->nst].old = old;
    m->nst++;
    return 0;
}

/* run from pc at sp; slots updated on success. start: where the overall
   attempt began (for notempty); target >= 0: I_ENDAT position */
static int run(vm *m, int pc0, mrt_int sp0, mrt_int *slot, mrt_int start, mrt_int target, int top)
{
    int base = m->nst, pc = pc0;
    mrt_int sp = sp0;
    const rx *r = m->r;
    if (push(m, 0, pc0, sp0, 0, 0)) {
        return 0;
    }
    while (m->nst > base) {
        frame f = m->st[--m->nst];
        if (f.kind == 1) {
            slot[f.slot] = f.old;
            continue;
        }
        pc = f.pc;
        sp = f.sp;
        for (;;) {
            const inst *in = &r->code[pc];
            if (--m->budget < 0) {
                m->err = 2;
                m->nst = base;
                return 0;
            }
            switch (in->op) {
            case I_CHAR:
                if (sp < m->n && ch_eq(m->s[sp], in->ch, in->neg)) {
                    sp++;
                    pc++;
                    continue;
                }
                goto fail;
            case I_ANY:
                if (sp < m->n) {
                    sp++;
                    pc++;
                    continue;
                }
                goto fail;
            case I_ANYNL:
                if (sp < m->n && m->s[sp] != '\n') {
                    sp++;
                    pc++;
                    continue;
                }
                goto fail;
            case I_CLASS:
                if (sp < m->n && class_has(&r->cl[in->x], m->s[sp], in->neg)) {
                    sp++;
                    pc++;
                    continue;
                }
                goto fail;
            case I_SPLIT:
                if (push(m, 0, in->y, sp, 0, 0)) {
                    goto fail;
                }
                pc = in->x;
                continue;
            case I_JMP:
                pc = in->x;
                continue;
            case I_SAVE:
            case I_MARK: {
                int k = in->op == I_SAVE ? in->x : 2 * (r->ngroup + 1) + in->x;
                if (push(m, 1, 0, 0, k, slot[k])) {
                    goto fail;
                }
                slot[k] = sp;
                pc++;
                continue;
            }
            case I_CHECK:
                /* an iteration that matched the empty string ends the loop
                   (its captures are kept), as in Perl */
                pc = slot[2 * (r->ngroup + 1) + in->x] == sp ? in->y : pc + 1;
                continue;
            case I_BOL:
                if (sp == 0 || (r->lineanch && m->s[sp - 1] == '\n')) {
                    pc++;
                    continue;
                }
                goto fail;
            case I_EOL:
                if (sp == m->n || (r->lineanch && m->s[sp] == '\n')) {
                    pc++;
                    continue;
                }
                goto fail;
            case I_WSTART:
                if (sp < m->n && is_word(m->s[sp]) && (sp == 0 || !is_word(m->s[sp - 1]))) {
                    pc++;
                    continue;
                }
                goto fail;
            case I_WEND:
                if (sp > 0 && is_word(m->s[sp - 1]) && (sp == m->n || !is_word(m->s[sp]))) {
                    pc++;
                    continue;
                }
                goto fail;
            case I_BACKREF: {
                mrt_int a = slot[2 * in->x], b = slot[2 * in->x + 1], k;
                if (a < 0 || b < a) {
                    pc++;      /* an unset group matches the empty string */
                    continue;
                }
                if (sp + (b - a) > m->n) {
                    goto fail;
                }
                for (k = 0; k < b - a; k++) {
                    if (!ch_eq(m->s[sp + k], m->s[a + k], in->neg)) {
                        goto fail;
                    }
                }
                sp += b - a;
                pc++;
                continue;
            }
            case I_ENDAT:
                if (sp == target) {
                    pc++;
                    continue;
                }
                goto fail;
            case I_LOOK:
            case I_ATOMIC: {
                mrt_int *cp = (mrt_int *)malloc((size_t)m->nslot * sizeof(mrt_int));
                int ok = 0, k;
                mrt_int endp = -1;
                if (!cp) {
                    m->err = 1;
                    goto fail;
                }
                memcpy(cp, slot, (size_t)m->nslot * sizeof(mrt_int));
                if (in->op == I_LOOK && in->behind) {
                    mrt_int b0;
                    for (b0 = sp; b0 >= 0 && !ok && !m->err; b0--) {
                        ok = run(m, in->x, b0, cp, -1, sp, 0);
                        if (!ok) {
                            memcpy(cp, slot, (size_t)m->nslot * sizeof(mrt_int));
                        }
                    }
                } else {
                    ok = run(m, in->x, sp, cp, -1, -1, 0);
                    endp = cp[1];
                }
                if (m->err) {
                    free(cp);
                    goto fail;
                }
                if (in->op == I_LOOK && in->neg) {
                    ok = !ok;
                } else if (ok) {
                    /* keep the captures (restorable on backtracking) */
                    for (k = 2; k < m->nslot; k++) {
                        if (cp[k] != slot[k]) {
                            if (push(m, 1, 0, 0, k, slot[k])) {
                                break;
                            }
                            slot[k] = cp[k];
                        }
                    }
                    if (in->op == I_ATOMIC) {
                        sp = endp;
                    }
                }
                free(cp);
                if (!ok) {
                    goto fail;
                }
                pc++;
                continue;
            }
            case I_MATCH:
                if (top && m->notempty && sp == start) {
                    goto fail;
                }
                slot[1] = sp;
                /* drop the remaining choices (restore frames stay undone:
                   the slots hold the match) */
                m->nst = base;
                return 1;
            default:
                goto fail;
            }
        }
    fail:;
        if (m->err) {
            m->nst = base;
            return 0;
        }
    }
    return 0;
}

/* first match starting at or after from; slots[0..2*ngroup+1] filled */
static int rx_search(mrt_ctx *c, const rx *r, const mrt_char *s, mrt_int n, mrt_int from, int notempty,
                     mrt_int *slots, int nslot)
{
    vm m;
    mrt_int pos;
    int k, rc = 0;
    memset(&m, 0, sizeof m);
    m.r = r;
    m.s = s;
    m.n = n;
    m.nslot = nslot;
    m.budget = 20000000L;
    m.notempty = notempty;
    for (pos = from; pos <= n && !rc; pos++) {
        for (k = 0; k < nslot; k++) {
            slots[k] = -1;
        }
        slots[0] = pos;
        rc = run(&m, 0, pos, slots, pos, -1, 1);
        if (m.err) {
            break;
        }
    }
    free(m.st);
    if (m.err == 1) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return -1;
    }
    if (m.err == 2) {
        mrt_error(c, "MATLAB:regexp:complexity", "The regular expression is too complex for this text.");
        return -1;
    }
    return rc;
}

/* ---- options ---------------------------------------------------------------------------- */
enum { K_START, K_END, K_TE, K_MATCH, K_TOKENS, K_NAMES, K_SPLIT, K_NKEYS };

typedef struct {
    int keys[K_NKEYS + 8], nkeys;
    int once, icase, emptymatch, dotall, lineanch, nth;
} rxopt;

/* MATLAB's error for a non-text STRING, EXPRESSION or REPLACE input */
static int bad_input(mrt_ctx *c, const char *which)
{
    return mrt_error(c, "MATLAB:REGEXP:invalidInputs", "The \'%s\' input must be either a char row vector, a cell array of char row vectors, or a string array.", which);
}

static int parse_opts(mrt_ctx *c, int nin, mrt_val *const *in, int first, rxopt *o, int is_rep)
{
    static const char *const keyn[K_NKEYS] = { "start", "end", "tokenExtents", "match", "tokens", "names", "split" };
    int k, j;
    for (k = first; k < nin; k++) {
        const mrt_val *v = in[k];
        int done = 0;
        if (is_rep && v->cls != MRT_CHAR) {
            double d;
            if (mrt_get_double(c, v, &d)) {
                return MRT_ERR;
            }
            o->nth = (int)d;
            continue;
        }
        if (v->cls != MRT_CHAR) {
            return mrt_error(c, "MATLAB:regexp:InvalidOption", "Options must be character vectors.");
        }
        for (j = 0; j < K_NKEYS && !is_rep; j++) {
            if (mrt_is_string(v, keyn[j])) {
                if (o->nkeys < K_NKEYS + 8) {
                    o->keys[o->nkeys++] = j;
                }
                done = 1;
            }
        }
        if (done) {
            continue;
        }
        if (mrt_is_string(v, "once")) {
            o->once = 1;
        } else if (mrt_is_string(v, "ignorecase")) {
            o->icase = 1;
        } else if (mrt_is_string(v, "matchcase")) {
            o->icase = 0;
        } else if (mrt_is_string(v, "emptymatch")) {
            o->emptymatch = 1;
        } else if (mrt_is_string(v, "noemptymatch")) {
            o->emptymatch = 0;
        } else if (mrt_is_string(v, "dotall")) {
            o->dotall = 1;
        } else if (mrt_is_string(v, "dotexceptnewline")) {
            o->dotall = 0;
        } else if (mrt_is_string(v, "lineanchors")) {
            o->lineanch = 1;
        } else if (mrt_is_string(v, "stringanchors")) {
            o->lineanch = 0;
        } else if (mrt_is_string(v, "literalspacing") || mrt_is_string(v, "warnings") ||
                   mrt_is_string(v, "forceCellOutput")) {
            /* nothing to do */
        } else if (mrt_is_string(v, "freespacing") || (is_rep && mrt_is_string(v, "preservecase"))) {
            return mrt_error(c, "mrt:notImplemented", "This regular expression option is not implemented yet.");
        } else {
            char t[64];
            mrt_get_string(c, v, t, sizeof t);
            return mrt_error(c, "MATLAB:REGEXP:invalidOptions", "Invalid option for %s: %s.", is_rep ? "regexprep" : "regexp", t);
        }
    }
    return 0;
}

/* ---- regexp on one text --------------------------------------------------------------------- */
typedef struct {
    mrt_int *st, *en;   /* matches [st, en) */
    mrt_int *tok;       /* per match: 2*ngroup slots */
    int nm, cap;
} mlist;

static int find_all(mrt_ctx *c, const rx *r, const mrt_val *t, const rxopt *o, mlist *L)
{
    int nslot = 2 * (r->ngroup + 1) + r->nloop, k;
    mrt_int *slots = (mrt_int *)malloc((size_t)nslot * sizeof(mrt_int)), from = 0;
    memset(L, 0, sizeof *L);
    if (!slots) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    while (from <= t->n) {
        int rc = rx_search(c, r, mrt_ch(t), t->n, from, !o->emptymatch, slots, nslot);
        if (rc < 0) {
            free(slots);
            return MRT_ERR;
        }
        if (!rc) {
            break;
        }
        if (L->nm == L->cap) {
            int nc = L->cap ? 2 * L->cap : 8;
            mrt_int *a = (mrt_int *)realloc(L->st, (size_t)nc * sizeof(mrt_int));
            mrt_int *b = a ? (mrt_int *)realloc(L->en, (size_t)nc * sizeof(mrt_int)) : NULL;
            mrt_int *d = b ? (mrt_int *)realloc(L->tok, (size_t)nc * (size_t)(2 * r->ngroup + 1) * sizeof(mrt_int)) : NULL;
            if (a) {
                L->st = a;
            }
            if (b) {
                L->en = b;
            }
            if (d) {
                L->tok = d;
            }
            if (!a || !b || !d) {
                free(slots);
                return mrt_error(c, "MATLAB:nomem", "Out of memory.");
            }
            L->cap = nc;
        }
        L->st[L->nm] = slots[0];
        L->en[L->nm] = slots[1];
        for (k = 0; k < 2 * r->ngroup; k++) {
            L->tok[(size_t)L->nm * (size_t)(2 * r->ngroup + 1) + (size_t)k] = slots[2 + k];
        }
        L->nm++;
        if (o->once) {
            break;
        }
        from = slots[1] > slots[0] ? slots[1] : slots[0] + 1;
    }
    free(slots);
    return 0;
}

static void mlist_free(mlist *L)
{
    free(L->st);
    free(L->en);
    free(L->tok);
}

static mrt_val *sub_text(mrt_ctx *c, const mrt_val *t, mrt_int a, mrt_int b)
{
    mrt_val *y;
    if (a < 0 || b <= a) {
        /* MATLAB gives '' (0x0) for every empty piece */
        return mrt_new2(c, MRT_CHAR, 0, 0, 0);
    }
    y = mrt_new2(c, MRT_CHAR, 0, 1, b - a);
    if (y && b > a) {
        memcpy(mrt_ch(y), mrt_ch(t) + a, (size_t)(b - a) * sizeof(mrt_char));
    }
    return y;
}

static int set_cell(mrt_val *cl, mrt_int k, mrt_val *v)
{
    if (!v) {
        return MRT_ERR;
    }
    mrt_free(mrt_cells(cl)[k]);
    mrt_cells(cl)[k] = v;
    return 0;
}

/* one output of regexp for the text t */
static mrt_val *rx_output(mrt_ctx *c, const rx *r, const mrt_val *t, const rxopt *o, const mlist *L, int key)
{
    int ng = r->ngroup, k, once = o->once;
    mrt_int i, w = 2 * ng + 1;
    mrt_val *y = NULL;
    switch (key) {
    case K_START:
    case K_END:
        if (once) {
            return L->nm ? mrt_scalar(c, (double)(key == K_START ? L->st[0] + 1 : L->en[0]))
                         : mrt_new2(c, MRT_DOUBLE, 0, 0, 0);
        }
        /* no match: [] (0x0) */
        y = mrt_new2(c, MRT_DOUBLE, 0, L->nm ? 1 : 0, L->nm);
        for (i = 0; y && i < L->nm; i++) {
            mrt_re(y)[i] = (double)(key == K_START ? L->st[i] + 1 : L->en[i]);
        }
        return y;
    case K_MATCH:
        if (once) {
            return L->nm ? sub_text(c, t, L->st[0], L->en[0]) : mrt_new2(c, MRT_CHAR, 0, 0, 0);
        }
        y = mrt_new2(c, MRT_CELL, 0, L->nm ? 1 : 0, L->nm);
        for (i = 0; y && i < L->nm; i++) {
            if (set_cell(y, i, sub_text(c, t, L->st[i], L->en[i]))) {
                mrt_free(y);
                return NULL;
            }
        }
        return y;
    case K_TOKENS:
    case K_TE: {
        mrt_int nm = once ? (L->nm ? 1 : 0) : L->nm;
        if (once && !L->nm) {
            return mrt_new2(c, key == K_TOKENS ? MRT_CELL : MRT_DOUBLE, 0, 0, 0);
        }
        y = once ? NULL : mrt_new2(c, MRT_CELL, 0, nm ? 1 : 0, nm);
        if (!once && !y) {
            return NULL;
        }
        for (i = 0; i < nm; i++) {
            int nt = ng;
            mrt_val *e;
            /* without groups each match has no tokens: {} (1x0), [] (0x0) */
            if (key == K_TOKENS) {
                e = mrt_new2(c, MRT_CELL, 0, 1, nt);
                for (k = 0; e && k < nt; k++) {
                    mrt_int a = ng ? L->tok[i * w + 2 * k] : L->st[i], b = ng ? L->tok[i * w + 2 * k + 1] : L->en[i];
                    if (set_cell(e, k, sub_text(c, t, a, b))) {
                        mrt_free(e);
                        e = NULL;
                    }
                }
            } else {
                e = nt ? mrt_new2(c, MRT_DOUBLE, 0, nt, 2) : mrt_new2(c, MRT_DOUBLE, 0, 0, 0);
                for (k = 0; e && k < nt; k++) {
                    mrt_int a = ng ? L->tok[i * w + 2 * k] : L->st[i], b = ng ? L->tok[i * w + 2 * k + 1] : L->en[i];
                    if (a < 0) {
                        a = L->st[i];
                        b = a - 1 + 1;
                        mrt_re(e)[k] = (double)(a + 1);
                        mrt_re(e)[k + nt] = (double)a;
                    } else {
                        mrt_re(e)[k] = (double)(a + 1);
                        mrt_re(e)[k + nt] = (double)b;
                    }
                }
            }
            if (!e) {
                mrt_free(y);
                return NULL;
            }
            if (once) {
                return e;
            }
            set_cell(y, i, e);
        }
        return y;
    }
    case K_NAMES: {
        const char **nm = (const char **)calloc((size_t)ng + 1, sizeof(char *));
        int nn = 0;
        mrt_int dim[2], cnt;
        if (!nm) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        for (k = 0; k < ng; k++) {
            if (r->names[k]) {
                nm[nn++] = r->names[k];
            }
        }
        cnt = nn == 0 ? 1 : once ? 1 : L->nm;
        dim[0] = 1;
        dim[1] = cnt;
        if (L->nm == 0) {
            dim[0] = 0;
            dim[1] = 0;
            cnt = 0;
        }
        y = mrt_new_struct(c, 2, dim, nn, nm);
        free(nm);
        if (!y || nn == 0) {
            return y;
        }
        for (i = 0; i < cnt; i++) {
            int f = 0;
            for (k = 0; k < ng; k++) {
                mrt_val *v;
                if (!r->names[k]) {
                    continue;
                }
                v = i < L->nm ? sub_text(c, t, L->tok[i * w + 2 * k], L->tok[i * w + 2 * k + 1])
                              : mrt_new2(c, MRT_CHAR, 0, 0, 0);
                if (!v) {
                    mrt_free(y);
                    return NULL;
                }
                mrt_free(((mrt_val **)y->data)[i * nn + f]);
                ((mrt_val **)y->data)[i * nn + f] = v;
                f++;
            }
        }
        return y;
    }
    case K_SPLIT: {
        mrt_int nm = L->nm, prev = 0;
        y = mrt_new2(c, MRT_CELL, 0, 1, nm + 1);
        for (i = 0; y && i <= nm; i++) {
            mrt_int a = prev, b = i < nm ? L->st[i] : t->n;
            if (set_cell(y, i, sub_text(c, t, a, b))) {
                mrt_free(y);
                return NULL;
            }
            if (i < nm) {
                prev = L->en[i];
            }
        }
        return y;
    }
    default:
        return NULL;
    }
}

static int regexp_core(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int icase)
{
    rxopt o;
    int order[K_NKEYS + 8], no, k, j, used[K_NKEYS], rc = MRT_ERR;
    const mrt_val *S, *E;
    mrt_int ncase, i;
    int cellout;
    MRT_ARGS(2, -1, -1);
    memset(&o, 0, sizeof o);
    o.icase = icase;
    o.dotall = 1;
    if (parse_opts(c, nin, in, 2, &o, 0)) {
        return MRT_ERR;
    }
    S = in[0];
    E = in[1];
    if (!(S->cls == MRT_CHAR || S->cls == MRT_CELL) || !(E->cls == MRT_CHAR || E->cls == MRT_CELL)) {
        return bad_input(c, (S->cls == MRT_CHAR || S->cls == MRT_CELL) ? "EXPRESSION" : "STRING");
    }
    no = nout > 0 ? nout : 1;
    /* output order: the keys given, then the rest in default order */
    memset(used, 0, sizeof used);
    for (k = 0; k < o.nkeys && k < no; k++) {
        order[k] = o.keys[k];
        used[o.keys[k]] = 1;
    }
    for (j = 0; k < no && j < K_NKEYS; j++) {
        if (!used[j]) {
            order[k++] = j;
        }
    }
    if (k < no) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    for (k = 0; k < no; k++) {
        out[k] = NULL;
    }
    cellout = S->cls == MRT_CELL || E->cls == MRT_CELL;
    if (S->cls == MRT_CELL && E->cls == MRT_CELL && !mrt_same_size(S, E) && S->n != 1 && E->n != 1) {
        return mrt_error(c, "MATLAB:regexp:CellArraySizeMismatch", "Cell arrays must be the same size.");
    }
    ncase = cellout ? (S->cls == MRT_CELL && S->n != 1 ? S->n : E->cls == MRT_CELL ? E->n : S->n) : 1;
    if (cellout) {
        const mrt_val *shape = S->cls == MRT_CELL && (S->n != 1 || E->cls != MRT_CELL) ? S : E;
        for (k = 0; k < no; k++) {
            out[k] = mrt__like(c, shape, MRT_CELL, 0);
            if (!out[k]) {
                goto done;
            }
        }
    }
    for (i = 0; i < ncase; i++) {
        const mrt_val *t = S->cls == MRT_CELL ? mrt_cells(S)[S->n == 1 ? 0 : i] : S;
        const mrt_val *p = E->cls == MRT_CELL ? mrt_cells(E)[E->n == 1 ? 0 : i] : E;
        rx r;
        mlist L;
        if (t->cls != MRT_CHAR || p->cls != MRT_CHAR) {
            bad_input(c, t->cls != MRT_CHAR ? "STRING" : "EXPRESSION");
            goto done;
        }
        if (rx_compile(c, &r, p, o.icase, o.dotall, o.lineanch)) {
            if (!r.unopen) {
                goto done;
            }
            memset(&L, 0, sizeof L);
        } else if (find_all(c, &r, t, &o, &L)) {
            rx_free(&r);
            goto done;
        }
        for (k = 0; k < no; k++) {
            mrt_val *v = rx_output(c, &r, t, &o, &L, order[k]);
            if (!v) {
                mlist_free(&L);
                rx_free(&r);
                goto done;
            }
            if (cellout) {
                set_cell(out[k], i, v);
            } else {
                out[k] = v;
            }
        }
        mlist_free(&L);
        rx_free(&r);
    }
    rc = 0;
done:
    if (rc) {
        for (k = 0; k < no; k++) {
            mrt_free(out[k]);
            out[k] = NULL;
        }
    }
    return rc;
}

int mrt_bi_regexp(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return regexp_core(c, nout, out, nin, in, 0);
}

int mrt_bi_regexpi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return regexp_core(c, nout, out, nin, in, 1);
}

/* ---- regexprep --------------------------------------------------------------------------------- */
/* replacement text for one match: $0, $N, ${N}, $<name>, escapes */
static void expand_rep(const rx *r, const mrt_val *t, const mrt_val *rep, const mlist *L, mrt_int mi,
                       mrt__sbuf *b)
{
    const mrt_char *s = mrt_ch(rep);
    mrt_int n = rep->n, k, w = 2 * r->ngroup + 1;
    for (k = 0; k < n; k++) {
        mrt_char ch = s[k];
        if (ch == '$' && k + 1 < n) {
            int g = -1;
            mrt_int k2 = k + 1;
            if (s[k2] >= '0' && s[k2] <= '9') {
                /* a group the expression does not have stays as text */
                if (s[k2] - '0' <= r->ngroup) {
                    g = s[k2] - '0';
                    k = k2;
                }
            } else if (s[k2] == '{') {
                int v = 0, nd = 0;
                k2++;
                while (k2 < n && s[k2] >= '0' && s[k2] <= '9') {
                    v = v * 10 + (s[k2++] - '0');
                    nd++;
                }
                if (nd && k2 < n && s[k2] == '}') {
                    g = v;
                    k = k2;
                }
            } else if (s[k2] == '<') {
                char name[64];
                int q = 0, gi;
                k2++;
                while (k2 < n && s[k2] != '>' && q < 63) {
                    name[q++] = (char)s[k2++];
                }
                name[q] = 0;
                for (gi = 0; k2 < n && gi < r->ngroup; gi++) {
                    if (r->names[gi] && strcmp(r->names[gi], name) == 0) {
                        g = gi + 1;
                        k = k2;
                        break;
                    }
                }
            }
            if (g >= 0) {
                mrt_int a, e, q;
                if (g == 0) {
                    a = L->st[mi];
                    e = L->en[mi];
                } else if (g <= r->ngroup) {
                    a = L->tok[mi * w + 2 * (g - 1)];
                    e = L->tok[mi * w + 2 * (g - 1) + 1];
                } else {
                    a = e = -1;
                }
                for (q = a; q >= 0 && q < e; q++) {
                    mrt__sb_putc(b, mrt_ch(t)[q]);
                }
                continue;
            }
        }
        if (ch == '\\' && k + 1 < n) {
            mrt_char e = s[++k];
            switch (e) {
            case 'n': mrt__sb_putc(b, 10); break;
            case 't': mrt__sb_putc(b, 9); break;
            case 'r': mrt__sb_putc(b, 13); break;
            case 'a': mrt__sb_putc(b, 7); break;
            case 'b': mrt__sb_putc(b, 8); break;
            case 'f': mrt__sb_putc(b, 12); break;
            case 'v': mrt__sb_putc(b, 11); break;
            default: mrt__sb_putc(b, e); break;
            }
            continue;
        }
        mrt__sb_putc(b, ch);
    }
}

static int rep_one(mrt_ctx *c, const mrt_val *t, const mrt_val *pat, const mrt_val *rep, const rxopt *o,
                   mrt_val **y)
{
    rx r;
    mlist L;
    mrt__sbuf b;
    mrt_int i, prev = 0, q;
    if (rx_compile(c, &r, pat, o->icase, o->dotall, o->lineanch)) {
        if (r.unopen) {
            *y = mrt_ref((mrt_val *)t);
            return 0;
        }
        return MRT_ERR;
    }
    if (find_all(c, &r, t, o, &L)) {
        rx_free(&r);
        return MRT_ERR;
    }
    if (L.nm == 0 || (o->nth > 0 && o->nth > L.nm)) {
        /* nothing replaced: the text as it was */
        mlist_free(&L);
        rx_free(&r);
        *y = mrt_ref((mrt_val *)t);
        return 0;
    }
    memset(&b, 0, sizeof b);
    for (i = 0; i < L.nm; i++) {
        if (o->nth > 0 && i + 1 != o->nth) {
            continue;
        }
        for (q = prev; q < L.st[i]; q++) {
            mrt__sb_putc(&b, mrt_ch(t)[q]);
        }
        expand_rep(&r, t, rep, &L, i, &b);
        prev = L.en[i];
    }
    for (q = prev; q < t->n; q++) {
        mrt__sb_putc(&b, mrt_ch(t)[q]);
    }
    mlist_free(&L);
    rx_free(&r);
    *y = mrt__sb_val(c, &b);
    return *y ? 0 : MRT_ERR;
}

/* every pattern/replacement pair in turn on one text */
static int rep_text(mrt_ctx *c, const mrt_val *t, const mrt_val *P, const mrt_val *R, const rxopt *o, mrt_val **y)
{
    mrt_int np = P->cls == MRT_CELL ? P->n : 1, k;
    mrt_val *cur = mrt_ref((mrt_val *)t);
    if (R->cls == MRT_CELL && R->n != 1 && R->n != np) {
        mrt_free(cur);
        return mrt_error(c, "MATLAB:regexprep:CellArraySizeMismatch",
                         "The number of replacements must be one or the number of expressions.");
    }
    for (k = 0; k < np; k++) {
        const mrt_val *p = P->cls == MRT_CELL ? mrt_cells(P)[k] : P;
        const mrt_val *rp = R->cls == MRT_CELL ? mrt_cells(R)[R->n == 1 ? 0 : k] : R;
        mrt_val *nx = NULL;
        if (p->cls != MRT_CHAR || rp->cls != MRT_CHAR) {
            mrt_free(cur);
            return bad_input(c, p->cls != MRT_CHAR ? "EXPRESSION" : "REPLACE");
        }
        if (rep_one(c, cur, p, rp, o, &nx)) {
            mrt_free(cur);
            return MRT_ERR;
        }
        mrt_free(cur);
        cur = nx;
    }
    *y = cur;
    return 0;
}

int mrt_bi_regexprep(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    rxopt o;
    const mrt_val *S;
    mrt_val *y = NULL;
    mrt_int i;
    MRT_ARGS(3, -1, 1);
    memset(&o, 0, sizeof o);
    o.dotall = 1;
    if (parse_opts(c, nin, in, 3, &o, 1)) {
        return MRT_ERR;
    }
    if (o.once) {
        o.nth = 1;
    }
    S = in[0];
    if (S->cls == MRT_CELL) {
        y = mrt__like(c, S, MRT_CELL, 0);
        if (!y) {
            return MRT_ERR;
        }
        for (i = 0; i < S->n; i++) {
            mrt_val *e = NULL;
            if (mrt_cells(S)[i]->cls != MRT_CHAR) {
                mrt_free(y);
                return bad_input(c, "STRING");
            }
            if (rep_text(c, mrt_cells(S)[i], in[1], in[2], &o, &e)) {
                mrt_free(y);
                return MRT_ERR;
            }
            set_cell(y, i, e);
        }
        return mrt__ret(out, y);
    }
    if (S->cls != MRT_CHAR) {
        return bad_input(c, "STRING");
    }
    if (rep_text(c, S, in[1], in[2], &o, &y)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}
