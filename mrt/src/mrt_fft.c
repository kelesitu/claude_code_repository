/*
 * mrt_fft.c - fft, ifft, fft2, ifft2, fftn, ifftn.
 *
 * Mixed-radix decimation in time on the smallest prime factor, with a
 * direct transform for each prime factor. Twiddle factors come from an
 * argument reduced to [-pi/4, pi/4]. As in MATLAB: a real input gives an
 * exactly conjugate-symmetric result; ifft of conjugate-symmetric vectors
 * gives a real result. MATLAB uses FFTW, so values can differ in the last
 * bits; the structure of the result (class, size, real/complex) is the
 * same.
 */
#include "mrt_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double re, im;
} cpx;

/* cos(pi*t), sin(pi*t) with t reduced so that the argument is at most pi/4 */
static void cs_pi(double t, double *co, double *si)
{
    double n, r, c0, s0;
    int m;
    t = fmod(t, 2.0);
    n = floor(2.0 * t + 0.5);            /* t = n/2 + r/pi, |r| <= pi/4 */
    r = (t - 0.5 * n) * M_PI;
    c0 = cos(r);
    s0 = r == 0.0 ? 0.0 : sin(r);
    m = (int)fmod(fmod(n, 4.0) + 4.0, 4.0);
    switch (m) {
    case 0: *co = c0; *si = s0; break;
    case 1: *co = -s0; *si = c0; break;
    case 2: *co = -c0; *si = -s0; break;
    default: *co = s0; *si = -c0; break;
    }
}

static mrt_int smallest_factor(mrt_int n)
{
    mrt_int p;
    if (n % 4 == 0 && n != 8) {
        return 4;
    }
    if (n % 2 == 0) {
        return 2;
    }
    for (p = 3; p * p <= n; p += 2) {
        if (n % p == 0) {
            return p;
        }
    }
    return n;
}

static cpx cmul(cpx a, cpx b)
{
    cpx r;
    r.re = a.re * b.re - a.im * b.im;
    r.im = a.re * b.im + a.im * b.re;
    return r;
}

/* p-point DFT of t into Y (stride m) with the transform's sign; exact
   butterflies for 2, 3, 4 and 5 points as in FFTW's codelets */
static void small_dft(const cpx *t, mrt_int p, cpx *Y, mrt_int m, int sign, const cpx *w, mrt_int N)
{
    mrt_int q, r;
    if (p == 2) {
        Y[0].re = t[0].re + t[1].re;
        Y[0].im = t[0].im + t[1].im;
        Y[m].re = t[0].re - t[1].re;
        Y[m].im = t[0].im - t[1].im;
    } else if (p == 3) {
        const double K = 0.866025403784438646763723170752936183471402627;
        double sr = t[1].re + t[2].re, si = t[1].im + t[2].im;
        double dr = t[1].re - t[2].re, di = t[1].im - t[2].im;
        double mr = t[0].re - 0.5 * sr, mi = t[0].im - 0.5 * si;
        Y[0].re = t[0].re + sr;
        Y[0].im = t[0].im + si;
        /* forward: Y1 = m - i K d, Y2 = m + i K d */
        Y[m].re = mr - sign * K * di;
        Y[m].im = mi + sign * K * dr;
        Y[2 * m].re = mr + sign * K * di;
        Y[2 * m].im = mi - sign * K * dr;
    } else if (p == 4) {
        double ar = t[0].re + t[2].re, ai = t[0].im + t[2].im;
        double br = t[0].re - t[2].re, bi = t[0].im - t[2].im;
        double cr = t[1].re + t[3].re, ci = t[1].im + t[3].im;
        double dr = t[1].re - t[3].re, di = t[1].im - t[3].im;
        Y[0].re = ar + cr;
        Y[0].im = ai + ci;
        Y[2 * m].re = ar - cr;
        Y[2 * m].im = ai - ci;
        /* forward: Y1 = b - i d, Y3 = b + i d */
        Y[m].re = br - sign * di;
        Y[m].im = bi + sign * dr;
        Y[3 * m].re = br + sign * di;
        Y[3 * m].im = bi - sign * dr;
    } else if (p == 5) {
        const double KP951056516 = 0.951056516295153572116439333379382143405698634;
        const double KP587785252 = 0.587785252292473129168705954639072768597652438;
        const double KP559016994 = 0.559016994374947424102293417182819058860154590;
        const double KP250000000 = 0.25;
        double s1r = t[1].re + t[4].re, s1i = t[1].im + t[4].im;
        double d1r = t[1].re - t[4].re, d1i = t[1].im - t[4].im;
        double s2r = t[2].re + t[3].re, s2i = t[2].im + t[3].im;
        double d2r = t[2].re - t[3].re, d2i = t[2].im - t[3].im;
        double sr = s1r + s2r, si = s1i + s2i;
        double er = KP559016994 * (s1r - s2r), ei = KP559016994 * (s1i - s2i);
        double cr = t[0].re - KP250000000 * sr, ci = t[0].im - KP250000000 * si;
        double a1r = cr + er, a1i = ci + ei, a2r = cr - er, a2i = ci - ei;
        double b1r = KP951056516 * d1r + KP587785252 * d2r, b1i = KP951056516 * d1i + KP587785252 * d2i;
        double b2r = KP587785252 * d1r - KP951056516 * d2r, b2i = KP587785252 * d1i - KP951056516 * d2i;
        Y[0].re = t[0].re + sr;
        Y[0].im = t[0].im + si;
        /* forward: Y1 = a1 - i b1, Y4 = a1 + i b1, Y2 = a2 - i b2, Y3 = a2 + i b2 */
        Y[m].re = a1r - sign * b1i;
        Y[m].im = a1i + sign * b1r;
        Y[4 * m].re = a1r + sign * b1i;
        Y[4 * m].im = a1i - sign * b1r;
        Y[2 * m].re = a2r - sign * b2i;
        Y[2 * m].im = a2i + sign * b2r;
        Y[3 * m].re = a2r + sign * b2i;
        Y[3 * m].im = a2i - sign * b2r;
    } else {
        for (q = 0; q < p; q++) {
            double sr = 0.0, si = 0.0;
            for (r = 0; r < p; r++) {
                cpx z = r * q % p == 0 ? t[r] : cmul(t[r], w[(r * q % p) * (N / p)]);
                sr += z.re;
                si += z.im;
            }
            Y[q * m].re = sr;
            Y[q * m].im = si;
        }
    }
}

/* y[0..n) = DFT of x[0], x[s], x[2s], ...; w: the N roots of unity with
   the transform's sign; wstep = N/n */
static void fft_rec(const cpx *x, mrt_int n, mrt_int s, cpx *y, cpx *tmp, const cpx *w, mrt_int N, mrt_int wstep,
                    int sign)
{
    mrt_int p, m, r, k;
    cpx t[64], *tt;
    if (n == 1) {
        y[0] = x[0];
        return;
    }
    p = smallest_factor(n);
    m = n / p;
    if (m == 1) {
        for (r = 0; r < p; r++) {
            y[r] = x[r * s];
        }
    } else {
        for (r = 0; r < p; r++) {
            fft_rec(x + r * s, m, s * p, y + r * m, tmp, w, N, wstep * p, sign);
        }
    }
    tt = p <= 64 ? t : (cpx *)malloc((size_t)p * sizeof(cpx));
    if (!tt) {
        return;
    }
    /* twiddle, then a p-point DFT: Y[k + q m] = sum_r (W_n^(r k) y_r[k]) W_p^(r q) */
    for (k = 0; k < m; k++) {
        for (r = 0; r < p; r++) {
            cpx a = y[r * m + k];
            mrt_int e = r * k;      /* < n: r < p, k < m */
            tt[r] = e == 0 ? a : cmul(a, w[e * wstep]);
        }
        small_dft(tt, p, tmp + k, m, sign, w, N);
    }
    if (tt != t) {
        free(tt);
    }
    memcpy(y, tmp, (size_t)n * sizeof(cpx));
}

/* work space for transforms of length n: the n roots of unity with the
   transform's sign and two buffers. The roots of the last few lengths are
   kept per thread (the same values, computed once), so repeated
   transforms of one length do not compute them again. */
typedef struct {
    mrt_int n;
    cpx *w, *y, *tmp;
    int owned;
} fft_plan;

#if defined(_MSC_VER)
#define FFT_TLS __declspec(thread)
#else
#define FFT_TLS __thread
#endif
#define PLAN_SLOTS 4
#define PLAN_MAXN 4096
typedef struct {
    mrt_int n, cap;
    int sign;
    cpx *buf;
} plan_slot;
static FFT_TLS plan_slot g_plan[PLAN_SLOTS];
static FFT_TLS int g_plan_next = 0;

static void roots(cpx *w, mrt_int n, int sign)
{
    mrt_int j;
    for (j = 0; j < n; j++) {
        double co, si;
        cs_pi(2.0 * (double)j / (double)n, &co, &si);
        w[j].re = co;
        w[j].im = sign * si;
    }
}

static int plan_make(mrt_ctx *c, fft_plan *P, mrt_int n, int sign)
{
    cpx *buf;
    P->n = n;
    P->w = P->y = P->tmp = NULL;
    P->owned = 0;
    if (n <= 1) {
        return 0;
    }
    if (n <= PLAN_MAXN) {
        int k;
        plan_slot *S;
        for (k = 0; k < PLAN_SLOTS; k++) {
            if (g_plan[k].buf && g_plan[k].n == n && g_plan[k].sign == sign) {
                break;
            }
        }
        if (k == PLAN_SLOTS) {
            k = g_plan_next;
            g_plan_next = (g_plan_next + 1) % PLAN_SLOTS;
            S = &g_plan[k];
            if (S->cap < 3 * n) {
                buf = (cpx *)realloc(S->buf, (size_t)3 * (size_t)n * sizeof(cpx));
                if (!buf) {
                    return mrt_error(c, "MATLAB:nomem", "Out of memory.");
                }
                S->buf = buf;
                S->cap = 3 * n;
            }
            S->n = 0;
            roots(S->buf, n, sign);
            S->n = n;
            S->sign = sign;
        }
        buf = g_plan[k].buf;
    } else {
        buf = (cpx *)malloc((size_t)3 * (size_t)n * sizeof(cpx));
        if (!buf) {
            return mrt_error(c, "MATLAB:nomem", "Out of memory.");
        }
        roots(buf, n, sign);
        P->owned = 1;
    }
    P->w = buf;
    P->y = buf + n;
    P->tmp = P->y + n;
    return 0;
}

static void plan_done(fft_plan *P)
{
    if (P->owned) {
        free(P->w);
    }
}

/* transform of one vector of length P->n in place; sign -1 forward, +1 inverse */
static void fft_vec(const fft_plan *P, cpx *v, int sign)
{
    if (P->n <= 1) {
        return;
    }
    fft_rec(v, P->n, 1, P->y, P->tmp, P->w, P->n, 1, sign);
    memcpy(v, P->y, (size_t)P->n * sizeof(cpx));
}

/* complex double copy of x (any numeric class through double) */
static cpx *to_cpx(mrt_ctx *c, const mrt_val *x)
{
    cpx *z = (cpx *)calloc((size_t)(x->n ? x->n : 1), sizeof(cpx));
    mrt_int k;
    if (!z) {
        mrt_error(c, "MATLAB:nomem", "Out of memory.");
        return NULL;
    }
    if (x->cls == MRT_DOUBLE && !x->cplx) {
        const double *xr = mrt_re(x);
        for (k = 0; k < x->n; k++) {
            z[k].re = xr[k];
        }
        return z;
    }
    for (k = 0; k < x->n; k++) {
        if (x->cplx && x->cls == MRT_DOUBLE) {
            z[k].re = mrt_cx(x)[2 * k];
            z[k].im = mrt_cx(x)[2 * k + 1];
        } else {
            z[k].re = mrt__getd(x, k);
        }
    }
    return z;
}

/* one transform along dim (0-based) with length n (pad/truncate);
   in: data with dims d[0..nd); out: new data, d updated */
static int along(mrt_ctx *c, cpx **data, int *pnd, mrt_int *d, int dim, mrt_int n, int sign, int *allsym)
{
    mrt_int inner = 1, outer = 1, len, i, o, k, total;
    int nd = *pnd, j;
    cpx *src = *data, *dst, *v;
    fft_plan P;
    while (nd <= dim) {
        d[nd++] = 1;
    }
    *pnd = nd;
    len = d[dim];
    for (j = 0; j < dim; j++) {
        inner *= d[j];
    }
    for (j = dim + 1; j < nd; j++) {
        outer *= d[j];
    }
    total = inner * n * outer;
    dst = (cpx *)calloc((size_t)(total ? total : 1), sizeof(cpx));
    v = (cpx *)calloc((size_t)(n ? n : 1), sizeof(cpx));
    if (!dst || !v) {
        free(dst);
        free(v);
        return mrt_error(c, "MATLAB:nomem", "Out of memory.");
    }
    if (plan_make(c, &P, n, sign)) {
        free(dst);
        free(v);
        return MRT_ERR;
    }
    for (o = 0; o < outer; o++) {
        for (i = 0; i < inner; i++) {
            int real_in = 1;
            for (k = 0; k < n; k++) {
                if (k < len) {
                    v[k] = src[i + k * inner + o * inner * len];
                } else {
                    v[k].re = v[k].im = 0.0;
                }
                if (v[k].im != 0.0) {
                    real_in = 0;
                }
            }
            if (sign > 0 && allsym) {
                /* conjugate symmetric: v[k] == conj(v[n-k]) */
                int sym = v[0].im == 0.0;
                for (k = 1; sym && k < n; k++) {
                    if (v[k].re != v[n - k].re || v[k].im != -v[n - k].im) {
                        sym = 0;
                    }
                }
                if (!sym) {
                    *allsym = 0;
                }
            }
            fft_vec(&P, v, sign);
            if (real_in && n > 1) {
                /* real data: exact conjugate symmetry of the transform */
                v[0].im = 0.0;
                for (k = 1; k < n - k; k++) {
                    v[n - k].re = v[k].re;
                    v[n - k].im = -v[k].im;
                }
                if (n % 2 == 0) {
                    v[n / 2].im = 0.0;
                }
            }
            for (k = 0; k < n; k++) {
                if (sign > 0) {
                    v[k].re /= (double)n;
                    v[k].im /= (double)n;
                }
                dst[i + k * inner + o * inner * n] = v[k];
            }
        }
    }
    plan_done(&P);
    free(v);
    free(src);
    d[dim] = n;
    *data = dst;
    return 0;
}

static int first_nonsingleton(const mrt_val *x)
{
    int j;
    for (j = 0; j < x->nd; j++) {
        if (x->dim[j] != 1) {
            return j;
        }
    }
    return 0;
}

static int is_empty_arg(const mrt_val *v)
{
    return v->n == 0 && v->cls == MRT_DOUBLE;
}

static int get_len(mrt_ctx *c, const char *fn, const mrt_val *v, mrt_int *n)
{
    double t;
    if (v->n != 1 || v->cplx) {
        return mrt_error(c, "MATLAB:fftfcn:lengthNotScalar", "Transform length must be a scalar.");
    }
    t = mrt__getd(v, 0);
    if (t != floor(t) || t < 0 || !isfinite(t)) {
        return mrt_error(c, "MATLAB:fftfcn:lengthNotNonNegInt",
                         "Transform length must be a nonnegative integer scalar.");
    }
    (void)fn;
    *n = (mrt_int)t;
    return 0;
}

static int get_dim(mrt_ctx *c, const mrt_val *v, int *dim)
{
    double t;
    if (v->n != 1 || v->cplx) {
        return mrt_error(c, "MATLAB:fftfcn:dimNotScalar", "Dimension must be a positive integer scalar.");
    }
    t = mrt__getd(v, 0);
    if (t != floor(t) || t < 1 || t > MRT_MAXND) {
        return mrt_error(c, "MATLAB:fftfcn:dimMustBePosInt", "Dimension must be a positive integer scalar.");
    }
    *dim = (int)t - 1;
    return 0;
}

static int numeric_ok(mrt_ctx *c, const mrt_val *x)
{
    if (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:fftfcn:invalidInput", "Input must be numeric.");
    }
    return 0;
}

/* result value from data; real when every transformed vector was
   conjugate symmetric (inverse transforms) */
static int finish(mrt_ctx *c, cpx *z, int nd, const mrt_int *d, int real, mrt_val **out)
{
    mrt_val *y = mrt_new(c, MRT_DOUBLE, !real, nd, d);
    mrt_int k;
    if (!y) {
        free(z);
        return MRT_ERR;
    }
    for (k = 0; k < y->n; k++) {
        if (real) {
            mrt_re(y)[k] = z[k].re;
        } else {
            mrt_cx(y)[2 * k] = z[k].re;
            mrt_cx(y)[2 * k + 1] = z[k].im;
        }
    }
    free(z);
    return mrt__ret(out, y);
}

static int fft_1(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int sign)
{
    const mrt_val *x;
    mrt_int d[MRT_MAXND + 1], n = 0;
    int nd, dim = 0, j, sym = 1;
    cpx *z;
    MRT_ARGS(1, 4, 1);
    x = in[0];
    if (numeric_ok(c, x)) {
        return MRT_ERR;
    }
    if (nin >= 3 && !is_empty_arg(in[2]) && in[2]->cls != MRT_CHAR) {
        if (get_dim(c, in[2], &dim)) {
            return MRT_ERR;
        }
    } else {
        dim = first_nonsingleton(x);
    }
    nd = x->nd;
    for (j = 0; j < nd; j++) {
        d[j] = x->dim[j];
    }
    if (nin >= 2 && !is_empty_arg(in[1]) && in[1]->cls != MRT_CHAR) {
        if (get_len(c, "fft", in[1], &n)) {
            return MRT_ERR;
        }
    } else {
        n = dim < nd ? d[dim] : 1;
    }
    if (nin >= 2 && in[nin - 1]->cls == MRT_CHAR && !mrt_is_string(in[nin - 1], "nonsymmetric")) {
        if (sign > 0 && mrt_is_string(in[nin - 1], "symmetric")) {
            sym = 2;     /* treat as symmetric: real part of the result */
        } else {
            return mrt_error(c, "MATLAB:fftfcn:invalidOption", "Unrecognized option.");
        }
    }
    z = to_cpx(c, x);
    if (!z) {
        return MRT_ERR;
    }
    if (along(c, &z, &nd, d, dim, n, sign, sign > 0 ? &sym : NULL)) {
        free(z);
        return MRT_ERR;
    }
    if (sign > 0 && mrt_is_string(in[nin - 1], "nonsymmetric")) {
        sym = 0;
    }
    return finish(c, z, nd, d, sign > 0 && sym, out);
}

int mrt_bi_fft(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_1(c, nout, out, nin, in, -1);
}

int mrt_bi_ifft(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_1(c, nout, out, nin, in, 1);
}

/* conjugate symmetry of the whole N-D array (ifft2/ifftn real result) */
static int nd_symmetric(const cpx *z, int nd, const mrt_int *d)
{
    mrt_int total = 1, k;
    int j;
    for (j = 0; j < nd; j++) {
        total *= d[j];
    }
    for (k = 0; k < total; k++) {
        mrt_int rem = k, m = 0, stride = 1;
        for (j = 0; j < nd; j++) {
            mrt_int i = rem % d[j];
            rem /= d[j];
            m += ((d[j] - i) % d[j]) * stride;
            stride *= d[j];
        }
        if (z[k].re != z[m].re || z[k].im != -z[m].im) {
            return 0;
        }
    }
    return 1;
}

/* fft2/ifft2 (ndims = 2) and fftn/ifftn (ndims = 0: every dimension) */
static int fft_multi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in, int sign, int two)
{
    const mrt_val *x;
    mrt_int d[MRT_MAXND + 1], len[MRT_MAXND];
    int nd, j, ndo, sym = 0;
    cpx *z;
    MRT_ARGS(1, two ? 4 : 3, 1);
    x = in[0];
    if (numeric_ok(c, x)) {
        return MRT_ERR;
    }
    nd = x->nd;
    for (j = 0; j < nd; j++) {
        d[j] = x->dim[j];
    }
    ndo = two ? 2 : nd;
    for (j = 0; j < ndo; j++) {
        len[j] = j < nd ? d[j] : 1;
    }
    if (two && nin >= 3 && in[1]->cls != MRT_CHAR) {
        if (get_len(c, "fft2", in[1], &len[0]) || get_len(c, "fft2", in[2], &len[1])) {
            return MRT_ERR;
        }
    } else if (!two && nin >= 2 && in[1]->cls != MRT_CHAR) {
        const mrt_val *s = in[1];
        if (s->n < nd) {
            return mrt_error(c, "MATLAB:fftn:sizeVectorTooShort",
                             "Size vector must have at least as many elements as the input has dimensions.");
        }
        ndo = (int)s->n;
        for (j = 0; j < ndo && j < MRT_MAXND; j++) {
            len[j] = (mrt_int)mrt__getd(s, j);
        }
    }
    z = to_cpx(c, x);
    if (!z) {
        return MRT_ERR;
    }
    for (j = 0; j < ndo; j++) {
        if (along(c, &z, &nd, d, j, len[j], sign, NULL)) {
            free(z);
            return MRT_ERR;
        }
    }
    if (sign < 0 && !x->cplx) {
        /* real input: exact N-D conjugate symmetry, as an r2c transform gives */
        mrt_int total = 1, k;
        for (j = 0; j < nd; j++) {
            total *= d[j];
        }
        for (k = 0; k < total; k++) {
            mrt_int rem = k, mm = 0, stride = 1;
            for (j = 0; j < nd; j++) {
                mrt_int i = rem % d[j];
                rem /= d[j];
                mm += ((d[j] - i) % d[j]) * stride;
                stride *= d[j];
            }
            if (mm == k) {
                z[k].im = 0.0;
            } else if (mm > k) {
                z[mm].re = z[k].re;
                z[mm].im = -z[k].im;
            }
        }
    }
    if (sign > 0) {
        /* the input decides: real result when it is conjugate symmetric */
        cpx *zi = to_cpx(c, x);
        if (!zi) {
            free(z);
            return MRT_ERR;
        }
        if (x->nd == nd) {
            int same = 1;
            for (j = 0; j < nd; j++) {
                same = same && x->dim[j] == d[j];
            }
            sym = same && nd_symmetric(zi, nd, d);
        }
        free(zi);
        if (nin >= 2 && in[nin - 1]->cls == MRT_CHAR && mrt_is_string(in[nin - 1], "symmetric")) {
            sym = 1;
        }
    }
    while (nd > 2 && d[nd - 1] == 1) {
        nd--;
    }
    return finish(c, z, nd, d, sym, out);
}

int mrt_bi_fft2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_multi(c, nout, out, nin, in, -1, 1);
}

int mrt_bi_ifft2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_multi(c, nout, out, nin, in, 1, 1);
}

int mrt_bi_fftn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_multi(c, nout, out, nin, in, -1, 0);
}

int mrt_bi_ifftn(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return fft_multi(c, nout, out, nin, in, 1, 0);
}
