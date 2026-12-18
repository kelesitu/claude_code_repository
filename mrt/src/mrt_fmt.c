/*
 * mrt_fmt.c - number formatting: sprintf, num2str, int2str, mat2str.
 *
 * Numbers are converted with their exact decimal expansion (big-integer
 * arithmetic on the binary value), so the digits do not depend on the C
 * runtime's printf: rounding to the requested digits is to nearest,
 * exact ties to even. The conversions follow C's rules for flags, width
 * and precision, with MATLAB's changes: Inf/NaN print as Inf, -Inf, NaN;
 * an integer conversion (%d %i %u %x %o %c) of a non-integer value is
 * printed with %e; %s of a number prints the character with that code
 * (non-integers with %e); the format is reused while data remains, and
 * output stops at the first conversion that has no data left.
 */
#include "mrt_internal.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- output buffer ------------------------------------------------------------ */
void mrt__sb_putc(mrt__sbuf *b, mrt_char ch)
{
    if (b->oom) {
        return;
    }
    if (b->n == b->cap) {
        size_t nc = b->cap ? 2 * b->cap : 64;
        mrt_char *t = (mrt_char *)realloc(b->s, nc * sizeof(mrt_char));
        if (!t) {
            b->oom = 1;
            return;
        }
        b->s = t;
        b->cap = nc;
    }
    b->s[b->n++] = ch;
}

void mrt__sb_puts(mrt__sbuf *b, const char *s)
{
    while (*s) {
        mrt__sb_putc(b, (mrt_char)(unsigned char)*s++);
    }
}

void mrt__sb_free(mrt__sbuf *b)
{
    free(b->s);
    b->s = NULL;
    b->n = b->cap = 0;
}

/* 1-by-n char of the buffer (frees it) */
mrt_val *mrt__sb_val(mrt_ctx *c, mrt__sbuf *b)
{
    mrt_val *y;
    if (b->oom) {
        mrt__sb_free(b);
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    y = mrt_new2(c, MRT_CHAR, 0, 1, (mrt_int)b->n);
    if (y && b->n) {
        memcpy(mrt_ch(y), b->s, b->n * sizeof(mrt_char));
    }
    mrt__sb_free(b);
    return y;
}

/* ---- exact decimal digits ------------------------------------------------------- */
#define NLIMB 100
#define BASE 1000000000u

/* |v| (finite, nonzero) = D[0].D[1]...D[L-1] x 10^E; D has no trailing
   zeros. Returns L. */
static int exact_digits(double v, char *D, int *E)
{
    unsigned int L[NLIMB];
    int nl = 0, e, k, L0, j;
    unsigned long long m;
    double f = frexp(fabs(v), &e);
    char tmp[16];
    m = (unsigned long long)ldexp(f, 53);
    e -= 53;
    while (!(m & 1u)) {
        m >>= 1;
        e++;
    }
    while (m) {
        L[nl++] = (unsigned int)(m % BASE);
        m /= BASE;
    }
    if (e > 0) {
        int left = e;
        while (left > 0) {
            int s = left > 29 ? 29 : left;
            unsigned long long carry = 0;
            for (k = 0; k < nl; k++) {
                unsigned long long t = ((unsigned long long)L[k] << s) + carry;
                L[k] = (unsigned int)(t % BASE);
                carry = t / BASE;
            }
            while (carry) {
                L[nl++] = (unsigned int)(carry % BASE);
                carry /= BASE;
            }
            left -= s;
        }
    } else if (e < 0) {
        int left = -e;
        while (left > 0) {
            int s = left > 13 ? 13 : left;
            unsigned long long mul = 1, carry = 0;
            for (k = 0; k < s; k++) {
                mul *= 5u;
            }
            for (k = 0; k < nl; k++) {
                unsigned long long t = (unsigned long long)L[k] * mul + carry;
                L[k] = (unsigned int)(t % BASE);
                carry = t / BASE;
            }
            while (carry) {
                L[nl++] = (unsigned int)(carry % BASE);
                carry /= BASE;
            }
            left -= s;
        }
    }
    /* digits, most significant limb first */
    sprintf(tmp, "%u", L[nl - 1]);
    L0 = (int)strlen(tmp);
    memcpy(D, tmp, (size_t)L0);
    j = L0;
    for (k = nl - 2; k >= 0; k--) {
        sprintf(D + j, "%09u", L[k]);
        j += 9;
    }
    *E = j - 1 + (e < 0 ? e : 0);
    while (j > 1 && D[j - 1] == '0') {
        j--;
    }
    D[j] = 0;
    return j;
}

/* round to N significant digits (N may be <= 0): R gets the kept digits
   (returns their count, 0 for a zero result), *Eo the exponent of R[0] */
static int round_sig(const char *D, int L, int E, int N, char *R, int *Eo)
{
    int k, up;
    if (N <= 0) {
        /* MATLAB rounds halves away from zero */
        up = N == 0 && D[0] >= '5';
        if (up) {
            R[0] = '1';
            *Eo = E + 1;
            return 1;
        }
        *Eo = E;
        return 0;
    }
    for (k = 0; k < N; k++) {
        R[k] = k < L ? D[k] : '0';
    }
    *Eo = E;
    if (L <= N) {
        return N;
    }
    up = D[N] >= '5';
    if (up) {
        for (k = N - 1; k >= 0; k--) {
            if (R[k] == '9') {
                R[k] = '0';
            } else {
                R[k]++;
                break;
            }
        }
        if (k < 0) {
            R[0] = '1';
            for (k = 1; k < N; k++) {
                R[k] = '0';
            }
            *Eo = E + 1;
        }
    }
    return N;
}

/* digit of R (n digits, R[0] at 10^Eo) at place 10^p */
static char place(const char *R, int n, int Eo, int p)
{
    int i = Eo - p;
    return i >= 0 && i < n ? R[i] : '0';
}

/* ---- one conversion ----------------------------------------------------------------- */
typedef struct {
    int minus, plus, space, zero, hash;
    int width;      /* -1: none */
    int prec;       /* -1: none */
    char conv;
} fspec;

#define DBUF 1200

/* sign + body padded to the width; zero padding goes after the sign */
static void emit(mrt__sbuf *b, const fspec *f, const char *sign, const char *body, int zero_ok)
{
    int len = (int)(strlen(sign) + strlen(body)), pad = f->width > len ? f->width - len : 0, k;
    if (f->minus) {
        mrt__sb_puts(b, sign);
        mrt__sb_puts(b, body);
        for (k = 0; k < pad; k++) {
            mrt__sb_putc(b, ' ');
        }
    } else if (f->zero && zero_ok) {
        mrt__sb_puts(b, sign);
        for (k = 0; k < pad; k++) {
            mrt__sb_putc(b, '0');
        }
        mrt__sb_puts(b, body);
    } else {
        for (k = 0; k < pad; k++) {
            mrt__sb_putc(b, ' ');
        }
        mrt__sb_puts(b, sign);
        mrt__sb_puts(b, body);
    }
}

static const char *sign_of(const fspec *f, int neg)
{
    return neg ? "-" : f->plus ? "+" : f->space ? " " : "";
}

static void put_exp(char *s, int e, int upper)
{
    sprintf(s, "%c%c%02d", upper ? 'E' : 'e', e < 0 ? '-' : '+', e < 0 ? -e : e);
}

/* body of |v| in e/f style with prec digits after the point */
static void body_e(char *out, const char *D, int L, int E, int prec, int hash, int upper, int zero)
{
    char R[DBUF];
    int n, Eo, k, j = 0;
    if (zero) {
        Eo = 0;
        n = 0;
    } else {
        n = round_sig(D, L, E, prec + 1, R, &Eo);
    }
    out[j++] = n ? R[0] : '0';
    if (prec > 0 || hash) {
        out[j++] = '.';
    }
    for (k = 1; k <= prec; k++) {
        out[j++] = k < n ? R[k] : '0';
    }
    put_exp(out + j, zero ? 0 : Eo, upper);
}

static void body_f(char *out, const char *D, int L, int E, int prec, int hash, int zero)
{
    char R[DBUF];
    int n = 0, Eo = 0, p, j = 0;
    if (!zero) {
        n = round_sig(D, L, E, E + 1 + prec, R, &Eo);
    }
    if (n == 0 || Eo < 0) {
        out[j++] = '0';
    } else {
        for (p = Eo; p >= 0; p--) {
            out[j++] = place(R, n, Eo, p);
        }
    }
    if (prec > 0 || hash) {
        out[j++] = '.';
    }
    for (p = -1; p >= -prec; p--) {
        out[j++] = n ? place(R, n, Eo, p) : '0';
    }
    out[j] = 0;
}

/* %g: P significant digits, trailing zeros removed unless '#' */
static void body_g(char *out, const char *D, int L, int E, int P, int hash, int upper, int zero)
{
    char R[DBUF];
    int X = 0, n;
    if (P == 0) {
        P = 1;
    }
    if (!zero) {
        n = round_sig(D, L, E, P, R, &X);
        (void)n;
    }
    if (X < -4 || X >= P) {
        body_e(out, D, L, E, P - 1, hash, upper, zero);
        if (!hash) {
            /* strip zeros (and the point) before the exponent */
            char ex[16], *ep = strchr(out, upper ? 'E' : 'e'), *q = ep;
            strcpy(ex, ep);
            if (memchr(out, '.', (size_t)(ep - out))) {
                while (q[-1] == '0') {
                    q--;
                }
                if (q[-1] == '.') {
                    q--;
                }
            }
            strcpy(q, ex);
        }
    } else {
        body_f(out, D, L, E, P - 1 - X, hash, zero);
        if (!hash && strchr(out, '.')) {
            size_t k = strlen(out);
            while (k > 0 && out[k - 1] == '0') {
                out[--k] = 0;
            }
            if (k > 0 && out[k - 1] == '.') {
                out[--k] = 0;
            }
        }
    }
}

static int is_intval(double v)
{
    return isfinite(v) && v == floor(v);
}

/* a floating conversion (e E f F g G) of v */
static void conv_float(mrt__sbuf *b, const fspec *f, double v)
{
    char D[DBUF], body[DBUF + 64];
    int L = 1, E = 0, zero = v == 0, prec = f->prec < 0 ? 6 : f->prec, neg = signbit(v) != 0;
    char cv = f->conv;
    if (isnan(v)) {
        emit(b, f, sign_of(f, 0), "NaN", 0);
        return;
    }
    if (isinf(v)) {
        emit(b, f, sign_of(f, v < 0), "Inf", 0);
        return;
    }
    if (!zero) {
        L = exact_digits(v, D, &E);
    } else {
        D[0] = '0';
        D[1] = 0;
    }
    if (cv == 'e' || cv == 'E') {
        body_e(body, D, L, E, prec, f->hash, cv == 'E', zero);
    } else if (cv == 'f' || cv == 'F') {
        body_f(body, D, L, E, prec, f->hash, zero);
    } else {
        body_g(body, D, L, E, prec, f->hash, cv == 'G', zero);
    }
    emit(b, f, sign_of(f, neg), body, 1);
}

/* integer-valued v with d/i/u/x/X/o */
static void conv_int(mrt__sbuf *b, const fspec *f, double v)
{
    char D[DBUF], body[DBUF + 64];
    int neg = v < 0, k, n;
    double a = fabs(v);
    if (f->conv == 'x' || f->conv == 'X' || f->conv == 'o') {
        unsigned long long u = (unsigned long long)a;
        const char *pre = "";
        if (f->prec == 0 && u == 0) {
            D[0] = 0;
        } else if (f->conv == 'o') {
            sprintf(D, "%llo", u);
        } else {
            sprintf(D, f->conv == 'x' ? "%llx" : "%llX", u);
            pre = f->hash && u ? (f->conv == 'x' ? "0x" : "0X") : "";
        }
        n = (int)strlen(D);
        k = 0;
        for (; f->prec > n; n++) {
            body[k++] = '0';
        }
        /* '#' with %o: the first digit is a zero */
        if (f->conv == 'o' && f->hash && (k == 0 && D[0] != '0')) {
            body[k++] = '0';
        }
        strcpy(body + k, D);
        emit(b, f, pre, body, f->prec < 0);
        return;
    }
    if (a == 0) {
        D[0] = f->prec == 0 ? 0 : '0';
        D[1] = 0;
        n = (int)strlen(D);
    } else {
        int E, L = exact_digits(a, D, &E);
        for (k = L; k <= E; k++) {
            D[k] = '0';
        }
        n = E + 1;
        D[n] = 0;
    }
    k = 0;
    for (; f->prec > n; n++) {
        body[k++] = '0';
    }
    strcpy(body + k, D);
    emit(b, f, sign_of(f, neg), body, f->prec < 0);
}

/* format one number with the spec (integer conversions of non-integer
   values switch to %e) */
static void conv_number(mrt__sbuf *b, const fspec *f, double v)
{
    fspec g = *f;
    switch (f->conv) {
    case 'd':
    case 'i':
    case 'u':
        /* integers in the 64-bit range of the conversion; others as %e */
        if (!isfinite(v)) {
            g.conv = 'f';
            conv_float(b, &g, v);
        } else if (is_intval(v) && (f->conv == 'u' ? v >= 0 && v < 18446744073709551616.0
                                                     : v >= -9223372036854775808.0 && v < 9223372036854775808.0)) {
            conv_int(b, f, v);
        } else {
            g.conv = 'e';
            conv_float(b, &g, v);
        }
        return;
    case 'x':
    case 'X':
    case 'o':
        if (!isfinite(v)) {
            g.conv = 'f';
            conv_float(b, &g, v);
        } else if (is_intval(v) && v >= 0 && v < 18446744073709551616.0) {
            conv_int(b, f, v);
        } else {
            g.conv = 'e';
            conv_float(b, &g, v);
        }
        return;
    case 'c':
        if (is_intval(v) && v >= 0 && v <= 65535) {
            int k, pad = f->width > 1 ? f->width - 1 : 0;
            if (!f->minus) {
                for (k = 0; k < pad; k++) {
                    mrt__sb_putc(b, ' ');
                }
            }
            mrt__sb_putc(b, (mrt_char)v);
            if (f->minus) {
                for (k = 0; k < pad; k++) {
                    mrt__sb_putc(b, ' ');
                }
            }
        } else {
            g.conv = 'e';
            conv_float(b, &g, v);
        }
        return;
    default:
        conv_float(b, f, v);
        return;
    }
}

/* public helper for the other string functions: "%<spec>" of v, where
   spec is flags/width/precision/conversion in C syntax */
void mrt__fmt_double(mrt__sbuf *b, const char *spec, double v)
{
    fspec f;
    const char *p = spec;
    memset(&f, 0, sizeof f);
    f.width = f.prec = -1;
    if (*p == '%') {
        p++;
    }
    for (;; p++) {
        if (*p == '-') {
            f.minus = 1;
        } else if (*p == '+') {
            f.plus = 1;
        } else if (*p == ' ') {
            f.space = 1;
        } else if (*p == '0') {
            f.zero = 1;
        } else if (*p == '#') {
            f.hash = 1;
        } else {
            break;
        }
    }
    if (*p >= '0' && *p <= '9') {
        f.width = (int)strtol(p, (char **)&p, 10);
    }
    if (*p == '.') {
        p++;
        f.prec = (int)strtol(p, (char **)&p, 10);
    }
    f.conv = *p ? *p : 'g';
    conv_number(b, &f, v);
}

/* ---- sprintf -------------------------------------------------------------------------- */
/* format text with MATLAB's escapes applied */
static int unescape(mrt_ctx *c, const mrt_val *fmt, mrt_char **out, mrt_int *n)
{
    mrt_int k, j = 0, m = fmt->n;
    const mrt_char *s = mrt_ch(fmt);
    mrt_char *t = (mrt_char *)malloc(((size_t)m + 1) * sizeof(mrt_char));
    if (!t) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (k = 0; k < m; k++) {
        mrt_char ch = s[k];
        if (ch != '\\' || k + 1 >= m) {
            t[j++] = ch;
            continue;
        }
        ch = s[++k];
        switch (ch) {
        case 'n': t[j++] = 10; break;
        case 't': t[j++] = 9; break;
        case 'r': t[j++] = 13; break;
        case 'a': t[j++] = 7; break;
        case 'b': t[j++] = 8; break;
        case 'f': t[j++] = 12; break;
        case 'v': t[j++] = 11; break;
        case '\\': t[j++] = '\\'; break;
        case 'x': {
            unsigned v = 0;
            int nd = 0, brace = k + 1 < m && s[k + 1] == '{';
            if (brace) {
                k++;
            }
            while (k + 1 < m) {
                mrt_char h = s[k + 1];
                int d = h >= '0' && h <= '9' ? h - '0' : h >= 'a' && h <= 'f' ? h - 'a' + 10 : h >= 'A' && h <= 'F' ? h - 'A' + 10 : -1;
                if (d < 0) {
                    break;
                }
                v = v * 16 + (unsigned)d;
                nd++;
                k++;
            }
            if (brace && k + 1 < m && s[k + 1] == '}') {
                k++;
            }
            t[j++] = (mrt_char)(nd ? v : 'x');
            break;
        }
        default:
            if (ch >= '0' && ch <= '7') {
                unsigned v = 0;
                int nd = 0;
                k--;
                while (k + 1 < m && nd < 3 && s[k + 1] >= '0' && s[k + 1] <= '7') {
                    v = v * 8 + (unsigned)(s[k + 1] - '0');
                    k++;
                    nd++;
                }
                t[j++] = (mrt_char)v;
            } else if (ch == '"' || ch == '\'' || ch == '?') {
                t[j++] = ch;
            } else {
                /* MATLAB drops an unknown escape and warns */
                mrt_warning(c, "MATLAB:printf:BadEscapeSequenceInFormat",
                            "Escaped character '\\%c' is not valid. See 'doc sprintf' for supported special characters.",
                            ch < 128 ? (char)ch : '?');
            }
            break;
        }
    }
    *out = t;
    *n = j;
    return 0;
}

typedef struct {
    mrt_val *const *a;
    int na, ai;
    mrt_int k;
} astream;

static int as_has(astream *s)
{
    while (s->ai < s->na && s->k >= s->a[s->ai]->n) {
        s->ai++;
        s->k = 0;
    }
    return s->ai < s->na;
}

static double as_num(astream *s)
{
    return mrt__getd(s->a[s->ai], s->k++);
}

int mrt__sprintf(mrt_ctx *c, const mrt_val *fmt, int na, mrt_val *const *args, mrt__sbuf *b)
{
    mrt_char *f = NULL;
    mrt_int nf = 0, k;
    astream st;
    int any = 0, j;
    if (fmt->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:badformat_mx", "Invalid format.");
    }
    for (j = 0; j < na; j++) {
        const mrt_val *a = args[j];
        if (a->cls == MRT_CELL || a->cls == MRT_STRUCT || a->cls == MRT_FUNC) {
            return mrt_error(c, "MATLAB:printf:invalidInputType", "Function is not defined for '%s' inputs.",
                             mrt_class_name(a));
        }
        if (a->n) {
            any = 1;
        }
    }
    if (unescape(c, fmt, &f, &nf)) {
        return MRT_ERR;
    }
    st.a = args;
    st.na = na;
    st.ai = 0;
    st.k = 0;
    for (;;) {
        int used = 0;
        for (k = 0; k < nf; k++) {
            fspec sp;
            mrt_int k0 = k;
            if (f[k] != '%') {
                mrt__sb_putc(b, f[k]);
                continue;
            }
            if (k + 1 < nf && f[k + 1] == '%') {
                mrt__sb_putc(b, '%');
                k++;
                continue;
            }
            memset(&sp, 0, sizeof sp);
            sp.width = sp.prec = -1;
            for (k++; k < nf; k++) {
                if (f[k] == '-') {
                    sp.minus = 1;
                } else if (f[k] == '+') {
                    sp.plus = 1;
                } else if (f[k] == ' ') {
                    sp.space = 1;
                } else if (f[k] == '0') {
                    sp.zero = 1;
                } else if (f[k] == '#') {
                    sp.hash = 1;
                } else {
                    break;
                }
            }
            if (k < nf && f[k] == '*') {
                if (any && !as_has(&st)) {
                    goto finish;
                }
                sp.width = any ? (int)as_num(&st) : -1;
                if (sp.width < 0 && any) {
                    sp.width = -sp.width;     /* MATLAB: still right-justified */
                }
                k++;
            } else {
                while (k < nf && f[k] >= '0' && f[k] <= '9') {
                    sp.width = (sp.width < 0 ? 0 : sp.width * 10) + (f[k] - '0');
                    k++;
                }
            }
            if (k < nf && f[k] == '.') {
                k++;
                sp.prec = 0;
                if (k < nf && f[k] == '*') {
                    if (any && !as_has(&st)) {
                        goto finish;
                    }
                    sp.prec = any ? (int)as_num(&st) : 0;
                    k++;
                } else {
                    while (k < nf && f[k] >= '0' && f[k] <= '9') {
                        sp.prec = sp.prec * 10 + (f[k] - '0');
                        k++;
                    }
                }
            }
            if (k < nf && (f[k] == 'l' || f[k] == 'h')) {
                k++;
                if (k < nf && !strchr("diouxX", (int)(f[k] < 128 ? f[k] : 'Q'))) {
                    goto finish;
                }
            }
            (void)k0;
            if (k >= nf || !strchr("diouxXfFeEgGcs", (int)(f[k] < 128 ? f[k] : 'Q'))) {
                /* MATLAB: an invalid conversion ends the output */
                goto finish;
            }
            sp.conv = (char)f[k];
            if (!any) {
                continue;     /* no data: conversions print nothing */
            }
            if (!as_has(&st)) {
                goto finish;
            }
            used = 1;
            if (sp.conv == 's' || sp.conv == 'c') {
                const mrt_val *a = st.a[st.ai];
                if (a->cls == MRT_CHAR) {
                    mrt_int from = st.k, to = sp.conv == 'c' ? st.k + 1 : a->n, len, q;
                    int pad;
                    if (sp.conv == 's' && sp.prec >= 0 && to - from > sp.prec) {
                        to = from + sp.prec;
                    }
                    len = to - from;
                    pad = sp.width > len ? sp.width - (int)len : 0;
                    if (!sp.minus) {
                        for (j = 0; j < pad; j++) {
                            mrt__sb_putc(b, sp.zero ? '0' : ' ');
                        }
                    }
                    for (q = from; q < to; q++) {
                        mrt__sb_putc(b, mrt_ch(a)[q]);
                    }
                    if (sp.minus) {
                        for (j = 0; j < pad; j++) {
                            mrt__sb_putc(b, ' ');
                        }
                    }
                    if (sp.conv == 's') {
                        st.ai++;
                        st.k = 0;
                    } else {
                        st.k++;
                    }
                    continue;
                }
                if (sp.conv == 's') {
                    double v = as_num(&st);
                    if (is_intval(v) && v >= 0 && v <= 65535) {
                        sp.conv = 'c';
                        sp.prec = -1;
                    } else {
                        sp.conv = 'e';
                        sp.prec = -1;
                    }
                    conv_number(b, &sp, v);
                    continue;
                }
            }
            conv_number(b, &sp, as_num(&st));
        }
        if (!any || !as_has(&st) || !used) {
            break;
        }
    }
finish:
    free(f);
    return 0;
}

int mrt_bi_sprintf(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt__sbuf b;
    MRT_ARGS(1, -1, 2);
    memset(&b, 0, sizeof b);
    if (mrt__sprintf(c, in[0], nin - 1, in + 1, &b)) {
        mrt__sb_free(&b);
        return MRT_ERR;
    }
    if (nout >= 2) {
        out[1] = mrt_new2(c, MRT_CHAR, 0, 1, 0);
        if (!out[1]) {
            mrt__sb_free(&b);
            return MRT_ERR;
        }
    }
    return mrt__ret(out, mrt__sb_val(c, &b));
}

/* ---- num2str / int2str ------------------------------------------------------------------ */
/* char matrix from rows (each a buffer), padded with blanks; blank
   columns common to all rows are removed at both ends */
static mrt_val *rows_to_char(mrt_ctx *c, mrt__sbuf *rows, mrt_int m, int trim)
{
    mrt_int w = 0, i, k, lo, hi;
    mrt_val *y;
    for (i = 0; i < m; i++) {
        if (rows[i].oom) {
            mrt_error(c, "MATLAB:nomem", "Out of memory.");
            return NULL;
        }
        if ((mrt_int)rows[i].n > w) {
            w = (mrt_int)rows[i].n;
        }
    }
    lo = 0;
    hi = w;
    if (trim) {
        for (lo = 0; lo < w; lo++) {
            for (i = 0; i < m; i++) {
                if (lo < (mrt_int)rows[i].n && rows[i].s[lo] != ' ') {
                    break;
                }
            }
            if (i < m) {
                break;
            }
        }
        for (hi = w; hi > lo; hi--) {
            for (i = 0; i < m; i++) {
                if (hi - 1 < (mrt_int)rows[i].n && rows[i].s[hi - 1] != ' ') {
                    break;
                }
            }
            if (i < m) {
                break;
            }
        }
    }
    y = mrt_new2(c, MRT_CHAR, 0, m, hi - lo);
    if (!y) {
        return NULL;
    }
    for (i = 0; i < m; i++) {
        for (k = lo; k < hi; k++) {
            mrt_ch(y)[i + (k - lo) * m] = k < (mrt_int)rows[i].n ? rows[i].s[k] : (mrt_char)' ';
        }
    }
    return y;
}

static void pad_left(mrt__sbuf *b, const mrt__sbuf *t, int w, int left)
{
    int k, pad = w > (int)t->n ? w - (int)t->n : 0;
    if (!left) {
        for (k = 0; k < pad; k++) {
            mrt__sb_putc(b, ' ');
        }
    }
    for (k = 0; k < (int)t->n; k++) {
        mrt__sb_putc(b, t->s[k]);
    }
    if (left) {
        for (k = 0; k < pad; k++) {
            mrt__sb_putc(b, ' ');
        }
    }
}

/* num2str of a numeric array: prec < 0 picks the precision */
static int num2str_num(mrt_ctx *c, const mrt_val *x, int prec_in, mrt_val **out)
{
    mrt_int m, ncol, i, j;
    int cx = x->cls == MRT_DOUBLE && x->cplx, isint = 1, negre = 0, negim = 0, nonfin = 0, prec, wr, wi, digits;
    double amax = 0;
    char spec[32], spec_im[32];
    mrt__sbuf *rows;
    m = x->dim[0];
    ncol = m ? x->n / m : 0;
    if (cx) {
        /* no nonzero imaginary part: shown as real */
        for (i = 0; i < x->n && mrt__geti(x, i) == 0; i++) {
        }
        cx = i < x->n;
    }
    for (i = 0; i < x->n; i++) {
        double r = mrt__getd(x, i), im = cx ? mrt__geti(x, i) : 0.0;
        double p[2];
        int q;
        p[0] = r;
        p[1] = im;
        for (q = 0; q < (cx ? 2 : 1); q++) {
            if (!isfinite(p[q])) {
                nonfin = 1;
                if (isinf(p[q]) && p[q] < 0) {
                    if (q) {
                        negim = 1;
                    } else {
                        negre = 1;
                    }
                }
                continue;
            }
            if (p[q] != floor(p[q])) {
                isint = 0;
            }
            if (fabs(p[q]) > amax) {
                amax = fabs(p[q]);
            }
            if (p[q] < 0) {
                if (q) {
                    negim = 1;
                } else {
                    negre = 1;
                }
            }
        }
    }
    if (prec_in >= 0) {
        isint = 0;
        prec = prec_in;
    } else {
        prec = amax > 0 ? (int)floor(mrt_fd_log10(amax)) + 5 : 5;
        if (prec < 5) {
            prec = 5;
        }
    }
    if (isint) {
        digits = amax > 0 ? (int)floor(mrt_fd_log10(amax)) + 1 : 1;
        if (nonfin && digits < 3) {
            digits = 3;
        }
        wr = digits + 2;
        wi = digits + 3;
        /* beyond 16 digits MATLAB shows the integer in %g style */
        if (digits > 16) {
            sprintf(spec, "%%%d.16g", wr);
            sprintf(spec_im, "%%+.16g");
        } else {
            sprintf(spec, "%%%dd", wr);
            sprintf(spec_im, "%%+d");
        }
    } else if (!cx) {
        /* MATLAB's column width: precision + 7, two more with NaN/Inf */
        wr = prec + 7 + (nonfin ? 2 : 0);
        wi = 0;
        sprintf(spec, "%%%d.%dg", wr, prec);
        sprintf(spec_im, "%%+.%dg", prec);
    } else {
        wr = prec + 6 + negre;
        wi = prec + 7 + negre;
        (void)negim;
        sprintf(spec, "%%%d.%dg", wr, prec);
        sprintf(spec_im, "%%+.%dg", prec);
    }
    rows = (mrt__sbuf *)calloc((size_t)(m ? m : 1), sizeof(mrt__sbuf));
    if (!rows) {
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    for (i = 0; i < m; i++) {
        for (j = 0; j < ncol; j++) {
            double r = mrt__getd(x, i + j * m) + 0.0;
            mrt__fmt_double(&rows[i], spec, r);
            if (cx) {
                mrt__sbuf t;
                memset(&t, 0, sizeof t);
                mrt__fmt_double(&t, spec_im, mrt__geti(x, i + j * m) + 0.0);
                mrt__sb_putc(&t, 'i');
                pad_left(&rows[i], &t, wi, 1);
                if (t.oom) {
                    rows[i].oom = 1;
                }
                mrt__sb_free(&t);
            }
        }
    }
    *out = rows_to_char(c, rows, m, 1);
    for (i = 0; i < m; i++) {
        mrt__sb_free(&rows[i]);
    }
    free(rows);
    return *out ? 0 : MRT_ERR;
}

int mrt_bi_num2str(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y = NULL;
    MRT_ARGS(1, 2, 1);
    x = in[0];
    if (x->cls == MRT_CHAR) {
        return mrt__ret(out, mrt_ref((mrt_val *)x));
    }
    if (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:num2str:nonNumericInput", "Input to num2str must be numeric.");
    }
    if (x->n == 0) {
        return mrt__ret(out, mrt_new2(c, MRT_CHAR, 0, 0, 0));
    }
    if (nin == 2 && in[1]->cls == MRT_CHAR) {
        mrt_int q;
        for (q = 0; q < in[1]->n && mrt_ch(in[1])[q] != '%'; q++) {
        }
        if (q == in[1]->n) {
            char t[64];
            mrt_get_string(c, in[1], t, sizeof t);
            return mrt_error(c, "MATLAB:num2str:fmtInvalid", "'%s' is an invalid format.", t);
        }
    }
    if (nin == 2 && in[1]->cls == MRT_CHAR) {
        /* format applied to each row */
        mrt_int m = x->dim[0], ncol = x->n / m, i, j;
        mrt__sbuf *rows = (mrt__sbuf *)calloc((size_t)m, sizeof(mrt__sbuf));
        mrt_val *rv = NULL;
        int rc = 0;
        if (!rows) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        for (i = 0; i < m && !rc; i++) {
            mrt_int one[2];
            one[0] = 1;
            one[1] = ncol;
            rv = mrt_new(c, MRT_DOUBLE, x->cls == MRT_DOUBLE && x->cplx, 2, one);
            if (!rv) {
                rc = MRT_ERR;
                break;
            }
            for (j = 0; j < ncol; j++) {
                if (rv->cplx) {
                    mrt_cx(rv)[2 * j] = mrt__getd(x, i + j * m);
                    mrt_cx(rv)[2 * j + 1] = mrt__geti(x, i + j * m);
                } else {
                    mrt_re(rv)[j] = mrt__getd(x, i + j * m);
                }
            }
            rc = mrt__sprintf(c, in[1], 1, &rv, &rows[i]);
            mrt_free(rv);
        }
        if (!rc) {
            y = rows_to_char(c, rows, m, 1);
        }
        for (i = 0; i < m; i++) {
            mrt__sb_free(&rows[i]);
        }
        free(rows);
        if (rc || !y) {
            return MRT_ERR;
        }
        return mrt__ret(out, y);
    }
    if (nin == 2) {
        double p;
        if (mrt_get_double(c, in[1], &p)) {
            return MRT_ERR;
        }
        if (p != floor(p) || p < 0) {
            return mrt_error(c, "MATLAB:num2str:invalidSecondArgument",
                             "Second argument must be a positive integer or a format.");
        }
        if (num2str_num(c, x, (int)p, &y)) {
            return MRT_ERR;
        }
        return mrt__ret(out, y);
    }
    if (num2str_num(c, x, -1, &y)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_int2str(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *r, *y = NULL;
    mrt_int k;
    int rc;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (x->cls == MRT_CELL || x->cls == MRT_STRUCT || x->cls == MRT_FUNC) {
        return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function 'real' for input arguments of type '%s'.",
                         mrt_class_name(x));
    }
    if (x->n == 0) {
        return mrt__ret(out, mrt_new2(c, MRT_CHAR, 0, 0, 0));
    }
    if (x->nd > 2) {
        return mrt_error(c, "mrt:notImplemented", "int2str of N-D arrays is not implemented yet.");
    }
    /* MATLAB rounds the real part */
    r = mrt_new(c, MRT_DOUBLE, 0, x->nd, x->dim);
    if (!r) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double a = mrt__getd(x, k), b = mrt__geti(x, k);
        a = a < 0 ? -floor(-a + 0.5) : floor(a + 0.5);
        b = b < 0 ? -floor(-b + 0.5) : floor(b + 0.5);
        if (r->cplx) {
            mrt_cx(r)[2 * k] = a;
            mrt_cx(r)[2 * k + 1] = b;
        } else {
            mrt_re(r)[k] = a;
        }
    }
    rc = num2str_num(c, r, -1, &y);
    mrt_free(r);
    if (rc) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* ---- mat2str ------------------------------------------------------------------------------ */
int mrt_bi_mat2str(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt__sbuf b;
    int prec = 15, k, cls = 0;
    mrt_int m, n, i, j;
    char spec[16], spec_im[16];
    MRT_ARGS(1, 3, 1);
    x = in[0];
    for (k = 1; k < nin; k++) {
        if (in[k]->cls == MRT_CHAR) {
            if (!mrt_is_string(in[k], "class")) {
                return mrt_error(c, "MATLAB:mat2str:InvalidOptionString", "Invalid option string.");
            }
            cls = 1;
        } else {
            double p;
            if (mrt_get_double(c, in[k], &p)) {
                return MRT_ERR;
            }
            prec = (int)p;
        }
    }
    if (x->nd > 2) {
        return mrt_error(c, "MATLAB:mat2str:TwoDInput", "Input matrix must be 2-D.");
    }
    if (x->cls == MRT_CELL || x->cls == MRT_STRUCT || x->cls == MRT_FUNC) {
        return mrt_error(c, "MATLAB:mat2str:NumericInput", "Input matrix must be numeric, character, or logical.");
    }
    memset(&b, 0, sizeof b);
    m = x->dim[0];
    n = x->dim[1];
    sprintf(spec, "%%.%dg", prec);
    sprintf(spec_im, "%%+.%dg", prec);
    if (cls && x->cls == MRT_DOUBLE) {
        mrt__sb_puts(&b, "double(");
    } else if (cls && x->cls == MRT_LOGICAL) {
        mrt__sb_puts(&b, "logical(");
    }
    if (x->n == 0 && x->cls != MRT_CHAR) {
        char t[64];
        if (m == 0 && n == 0) {
            strcpy(t, "[]");
        } else {
            sprintf(t, "zeros(%ld,%ld)", (long)m, (long)n);
        }
        mrt__sb_puts(&b, t);
    } else if (x->cls == MRT_CHAR && x->n == 0) {
        mrt__sb_puts(&b, "''");
    } else if (x->cls == MRT_CHAR) {
        /* control characters are written as char(N) between quoted pieces */
        int br = m != 1;
        for (k = 0; k < x->n && !br; k++) {
            br = mrt_ch(x)[k] < 32;
        }
        if (br) {
            mrt__sb_putc(&b, '[');
        }
        for (i = 0; i < m; i++) {
            int inq = 0;
            if (i) {
                mrt__sb_putc(&b, ';');
            }
            for (j = 0; j < n; j++) {
                mrt_char ch = mrt_ch(x)[i + j * m];
                if (ch < 32) {
                    char t[24];
                    if (inq) {
                        mrt__sb_putc(&b, '\'');
                        inq = 0;
                    }
                    sprintf(t, "%schar(%d)", j ? " " : "", (int)ch);
                    mrt__sb_puts(&b, t);
                    continue;
                }
                if (!inq) {
                    if (j) {
                        mrt__sb_putc(&b, ' ');
                    }
                    mrt__sb_putc(&b, '\'');
                    inq = 1;
                }
                mrt__sb_putc(&b, ch);
                if (ch == '\'') {
                    mrt__sb_putc(&b, '\'');
                }
            }
            if (inq) {
                mrt__sb_putc(&b, '\'');
            }
        }
        if (br) {
            mrt__sb_putc(&b, ']');
        }
    } else {
        int br = x->n != 1;
        if (br) {
            mrt__sb_putc(&b, '[');
        }
        for (i = 0; i < m; i++) {
            if (i) {
                mrt__sb_putc(&b, ';');
            }
            for (j = 0; j < n; j++) {
                mrt_int q = i + j * m;
                if (j) {
                    mrt__sb_putc(&b, ' ');
                }
                if (x->cls == MRT_LOGICAL) {
                    mrt__sb_puts(&b, mrt_lg(x)[q] ? "true" : "false");
                } else {
                    mrt__fmt_double(&b, spec, mrt__getd(x, q) + 0.0);     /* -0 shown as 0 */
                    if (x->cplx && mrt__geti(x, q) != 0) {
                        mrt__fmt_double(&b, spec_im, mrt__geti(x, q));
                        mrt__sb_putc(&b, 'i');
                    }
                }
            }
        }
        if (br) {
            mrt__sb_putc(&b, ']');
        }
    }
    if (cls && (x->cls == MRT_DOUBLE || x->cls == MRT_LOGICAL)) {
        mrt__sb_putc(&b, ')');
    }
    return mrt__ret(out, mrt__sb_val(c, &b));
}
