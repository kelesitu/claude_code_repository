/*
 * mrt_cmath.c - complex elementary functions (principal values, C99
 * Annex G branch cuts with signed zeros; Kahan's formulas for the
 * inverse functions), on fdlibm and in the order MATLAB rounds them.
 */
#include "mrt_internal.h"

#include <string.h>

mrt_z mrt_z_make(double re, double im)
{
    mrt_z z;
    z.re = re;
    z.im = im;
    return z;
}

mrt_z mrt_z_mul(mrt_z a, mrt_z b)
{
    return mrt_z_make(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

/* the product of a zero part that is there only because its operand is
   real or imaginary: a zero with the signs multiplied, whatever the
   other factor (so Inf times it makes no NaN) */
static double szero(double p, double q)
{
    return (signbit(p) != 0) != (signbit(q) != 0) ? -0.0 : 0.0;
}

static double zbox(double x)
{
    return copysign(isinf(x) ? 1.0 : 0.0, x);
}

/* element-wise complex product as MATLAB's times, prod and cumprod form
   it (R2019b, measured on Inf, NaN and signed-zero operands, temel2 and
   temel3):
   - an operand with a zero imaginary part is real, one with a zero real
     part and a nonzero imaginary part is imaginary; the zero part of
     such an operand only gives signed zeros (szero);
   - two real operands multiply as reals, imaginary part +0;
   - a NaN part from Inf * 0 or Inf - Inf is the limit of the product when
     the infinite parts grow alike (and zero parts shrink alike), with no
     NaN operand: two complex operands that both have an infinite part
     give the infinite direction of their unit-boxed product (zbox); an
     operand whose two parts are infinite times a finite one with two
     nonzero parts gives the direction of the boxed operand times the
     other, and times a zero (both parts zero) gives 0 where the boxed
     signs cancel and NaN elsewhere;
   - otherwise a NaN in either part makes both parts NaN. */
mrt_z mrt__zmul(mrt_z x, mrt_z y)
{
    double a = x.re, b = x.im, c = y.re, d = y.im, ac, bd, ad, bc, re, im;
    int kx = b == 0.0 ? 0 : (a == 0.0 ? 1 : 2);
    int ky = d == 0.0 ? 0 : (c == 0.0 ? 1 : 2);
    if (kx == 0 && ky == 0) {
        return mrt_z_make(a * c, 0.0);
    }
    ac = (kx == 1 || ky == 1) ? szero(a, c) : a * c;
    bd = (kx == 0 || ky == 0) ? szero(b, d) : b * d;
    ad = (kx == 1 || ky == 0) ? szero(a, d) : a * d;
    bc = (kx == 0 || ky == 1) ? szero(b, c) : b * c;
    re = ac - bd;
    im = ad + bc;
    if (isnan(re) || isnan(im)) {
        int nn = isnan(a) || isnan(b) || isnan(c) || isnan(d);
        int xinf = isinf(a) || isinf(b), yinf = isinf(c) || isinf(d);
        int xall = isinf(a) && isinf(b), yall = isinf(c) && isinf(d);
        if (!nn && kx == 2 && ky == 2 && xinf && yinf) {
            double A = zbox(a), B = zbox(b), C = zbox(c), D = zbox(d);
            re = A * C - B * D;
            im = A * D + B * C;
            re = re == 0.0 ? re : copysign(HUGE_VAL, re);
            im = im == 0.0 ? im : copysign(HUGE_VAL, im);
        } else if (!nn && (xall || yall) && !(xinf && yinf)) {
            /* the operand with two infinite parts boxed to signs, times
               the finite one (p + iq) */
            double A = copysign(1.0, xall ? a : c), B = copysign(1.0, xall ? b : d);
            double p = xall ? c : a, q = xall ? d : b;
            if (p == 0.0 && q == 0.0) {
                double P = copysign(1.0, p), Q = copysign(1.0, q);
                re = A * P - B * Q == 0.0 ? 0.0 : NAN;
                im = A * Q + B * P == 0.0 ? 0.0 : NAN;
            } else if (p != 0.0 && q != 0.0) {
                re = A * p - B * q;
                im = A * q + B * p;
                re = re == 0.0 ? re : copysign(HUGE_VAL, re);
                im = im == 0.0 ? im : copysign(HUGE_VAL, im);
            } else {
                re = NAN;
                im = NAN;
            }
        } else {
            re = NAN;
            im = NAN;
        }
    }
    return mrt_z_make(re, im);
}

/* a / b as MATLAB's rdivide forms it (R2019b, temel2 karmasik/rdivide_*
   and the temel3 grids of Inf, NaN and signed zeros; the same steps as
   the C of MATLAB Coder): a real divisor divides the parts (a real or
   imaginary dividend keeps its zero part +0); an imaginary divisor i*d
   gives (im/d, -(re/d)), an imaginary or zero dividend imaginary part +0,
   a real dividend real part +0; otherwise Smith's algorithm on the
   larger part of b, and for parts of equal size the conjugate product
   with the signs of b halved, over |re b| (Inf parts give signed zeros) */
mrt_z mrt_z_div(mrt_z a, mrt_z b)
{
    double r, d, br = fabs(b.re), bi = fabs(b.im);
    if (b.im == 0.0) {
        if (a.im == 0.0) {
            return mrt_z_make(a.re / b.re, 0.0);
        }
        if (a.re == 0.0) {
            return mrt_z_make(0.0, a.im / b.re);
        }
        return mrt_z_make(a.re / b.re, a.im / b.re);
    }
    if (b.re == 0.0) {
        if (a.re == 0.0) {
            return mrt_z_make(a.im / b.im, 0.0);
        }
        if (a.im == 0.0) {
            return mrt_z_make(0.0, -(a.re / b.im));
        }
        return mrt_z_make(a.im / b.im, -(a.re / b.im));
    }
    if (br > bi) {
        r = b.im / b.re;
        d = b.re + r * b.im;
        return mrt_z_make((a.re + r * a.im) / d, (a.im - r * a.re) / d);
    }
    if (br == bi) {
        double sr = b.re > 0.0 ? 0.5 : -0.5, si = b.im > 0.0 ? 0.5 : -0.5;
        return mrt_z_make((a.re * sr + a.im * si) / br, (a.im * sr - a.re * si) / br);
    }
    r = b.re / b.im;
    d = b.im + r * b.re;
    return mrt_z_make((r * a.re + a.im) / d, (r * a.im - a.re) / d);
}

/* sqrt(x^2 + y^2) as MATLAB's abs and hypot round: fdlibm's hypot (an
   Inf part gives Inf, otherwise a NaN part NaN) */
double mrt__hypot(double x, double y)
{
    if (isnan(x) || isnan(y)) {
        return NAN;              /* MATLAB: hypot(Inf, NaN) and abs(NaN + Inf i) are NaN */
    }
    return mrt_fd_hypot(x, y);
}

/* atan2 as MATLAB's angle and atan2 round: fdlibm's */
double mrt__atan2(double y, double x)
{
    return mrt_fd_atan2(y, x);
}

double mrt_z_abs(mrt_z a)
{
    return mrt__hypot(a.re, a.im);
}

mrt_z mrt_z_exp(mrt_z a)
{
    double e;
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_exp(a.re), a.im);
    }
    if (a.re == -INFINITY && !isnan(a.im)) {
        /* MATLAB: exp(-Inf + y i) = 0 + 0i for every non-NaN y, Inf too
           (temel3: y = +-1, +-0.5, +-Inf all give +0, +0) */
        return mrt_z_make(0.0, 0.0);
    }
    e = mrt_fd_exp(a.re);
    return mrt_z_make(e * mrt_fd_cos(a.im), e * mrt_fd_sin(a.im));
}

mrt_z mrt_z_log(mrt_z z)
{
    double x = fabs(z.re), y = fabs(z.im), a, b, h;
    if (z.im == 0.0) {
        return mrt_z_make(mrt_fd_log(x), z.re < 0.0 ? M_PI : 0.0);
    }
    if (isnan(z.re) || isnan(z.im)) {
        /* a NaN part makes both parts NaN, even beside an Inf (temel3) */
        return mrt_z_make(NAN, NAN);
    }
    if (x > DBL_MAX / 2.0 || y > DBL_MAX / 2.0) {
        return mrt_z_make(mrt_fd_log(mrt_fd_hypot(z.re / 2.0, z.im / 2.0)) + M_LN2, mrt_fd_atan2(z.im, z.re));
    }
    h = mrt_fd_hypot(z.re, z.im);
    if (h > 0.875 && h < 1.125) {
        /* |z| near 1: log|z| = log1p((a^2 - 1) + b^2) / 2 with a the larger
           part, formed as -((1 - a^2) - b^2) (-0 on |z| = 1: MATLAB's
           log(1i) = -0 + pi/2 i). The band 7/8 < |z| < 9/8 is MATLAB's,
           measured on the temel3 polar grid (|z| = 0.875 and 1.125 take
           log(hypot), 0.875+ulp and 1.12 take log1p) */
        a = x > y ? x : y;
        b = x > y ? y : x;
        return mrt_z_make(0.5 * mrt_fd_log1p(-((1.0 - a * a) - b * b)), mrt_fd_atan2(z.im, z.re));
    }
    return mrt_z_make(mrt_fd_log(h), mrt_fd_atan2(z.im, z.re));
}

mrt_z mrt_z_sqrt(mrt_z a)
{
    double t;
    if (a.re == 0.0 && a.im == 0.0) {
        return mrt_z_make(0.0, a.im);
    }
    if (isnan(a.re) || isnan(a.im)) {
        return mrt_z_make(NAN, NAN);     /* also sqrt(NaN + Inf i) (temel3) */
    }
    if (isinf(a.im)) {
        return mrt_z_make(INFINITY, a.im);
    }
    if (isinf(a.re)) {
        if (a.re > 0) {
            return mrt_z_make(a.re, copysign(0.0, a.im));
        }
        return mrt_z_make(0.0, copysign(INFINITY, a.im));
    }
    if (a.re == 0.0) {
        /* purely imaginary: both parts are sqrt(|b|/2) */
        t = sqrt(fabs(a.im) * 0.5);
        return mrt_z_make(t, copysign(t, a.im));
    }
    t = sqrt((fabs(a.re) + mrt_fd_hypot(a.re, a.im)) * 0.5);
    if (a.re >= 0.0) {
        return mrt_z_make(t, a.im / (2.0 * t));
    }
    return mrt_z_make(fabs(a.im) / (2.0 * t), copysign(t, a.im));
}

mrt_z mrt_z_pow(mrt_z a, mrt_z b)
{
    if (b.re == 0.0 && b.im == 0.0) {
        return mrt_z_make(1.0, 0.0);
    }
    if (a.re == 0.0 && a.im == 0.0) {
        if (b.im == 0.0 && b.re > 0.0) {
            return mrt_z_make(0.0, 0.0);
        }
    }
    return mrt_z_exp(mrt_z_mul(b, mrt_z_log(a)));
}

mrt_z mrt_z_sin(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_sin(a.re), a.im * mrt_fd_cos(a.re));
    }
    if (a.re == 0.0) {
        return mrt_z_make(a.re, mrt_fd_sinh(a.im));
    }
    return mrt_z_make(mrt_fd_sin(a.re) * mrt_fd_cosh(a.im), mrt_fd_cos(a.re) * mrt_fd_sinh(a.im));
}

mrt_z mrt_z_cos(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_cos(a.re), -mrt_fd_sin(a.re) * a.im);
    }
    if (a.re == 0.0) {
        return mrt_z_make(mrt_fd_cosh(a.im), 0.0);
    }
    return mrt_z_make(mrt_fd_cos(a.re) * mrt_fd_cosh(a.im), -mrt_fd_sin(a.re) * mrt_fd_sinh(a.im));
}

/* (ar + i ai) / (1 + i bi) as MATLAB's tan and tanh divide (Smith's
   algorithm on a denominator of real part 1) */
static mrt_z div_one(double ar, double ai, double bi)
{
    double b, d;
    if (bi == 0.0) {
        if (ai == 0.0) {
            return mrt_z_make(ar, 0.0);
        }
        if (ar == 0.0) {
            return mrt_z_make(0.0, ai);
        }
        return mrt_z_make(ar, ai);
    }
    b = fabs(bi);
    if (b < 1.0) {
        d = bi * bi + 1.0;
        return mrt_z_make((ar + bi * ai) / d, (ai - bi * ar) / d);
    }
    if (b == 1.0) {
        b = bi > 0.0 ? 0.5 : -0.5;
        return mrt_z_make(ar * 0.5 + ai * b, ai * 0.5 - ar * b);
    }
    b = 1.0 / bi;
    d = bi + b;
    return mrt_z_make((b * ar + ai) / d, (b * ai - ar) / d);
}

/* tan(x + iy) = (tan x + i tanh y) / (1 - i tan x tanh y) */
mrt_z mrt_z_tan(mrt_z a)
{
    double t, h;
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_tan(a.re), 0.0);
    }
    t = mrt_fd_tan(a.re);
    h = mrt_fd_tanh(a.im);
    return div_one(t, h, -t * h);
}

mrt_z mrt_z_sinh(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_sinh(a.re), a.im);
    }
    return mrt_z_make(mrt_fd_sinh(a.re) * mrt_fd_cos(a.im), mrt_fd_cosh(a.re) * mrt_fd_sin(a.im));
}

mrt_z mrt_z_cosh(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_cosh(a.re), a.im * mrt_fd_sinh(a.re));
    }
    return mrt_z_make(mrt_fd_cosh(a.re) * mrt_fd_cos(a.im), mrt_fd_sinh(a.re) * mrt_fd_sin(a.im));
}

/* tanh(x + iy) = (tanh x + i tan y) / (1 + i tanh x tan y) */
mrt_z mrt_z_tanh(mrt_z a)
{
    double h, t;
    if (a.im == 0.0) {
        return mrt_z_make(mrt_fd_tanh(a.re), 0.0);
    }
    h = mrt_fd_tanh(a.re);
    t = mrt_fd_tan(a.im);
    return div_one(h, t, h * t);
}

/* asinh at infinite arguments (C99 Annex G values, as MATLAB gives) */
static int asinh_inf(mrt_z z, mrt_z *w)
{
    if (isinf(z.re)) {
        if (isinf(z.im)) {
            *w = mrt_z_make(z.re, copysign(M_PI / 4.0, z.im));
        } else {
            *w = mrt_z_make(z.re, isnan(z.im) ? z.im : copysign(0.0, z.im));
        }
        return 1;
    }
    if (isinf(z.im)) {
        if (isnan(z.re)) {
            *w = mrt_z_make(INFINITY, NAN);
        } else {
            *w = mrt_z_make(copysign(INFINITY, z.re), copysign(M_PI / 2.0, z.im));
        }
        return 1;
    }
    return 0;
}

/* Kahan, "Branch cuts for complex elementary functions" (1987) */
mrt_z mrt_z_asin(mrt_z z)
{
    mrt_z s1, s2, w;
    if (asinh_inf(mrt_z_make(-z.im, z.re), &w)) {
        return mrt_z_make(w.im, -w.re);      /* asin(z) = -i asinh(iz) */
    }
    s1 = mrt_z_sqrt(mrt_z_make(1.0 - z.re, -z.im));
    s2 = mrt_z_sqrt(mrt_z_make(1.0 + z.re, z.im));
    return mrt_z_make(mrt_fd_atan2(z.re, s1.re * s2.re - s1.im * s2.im),
                      mrt_fd_asinh(s1.re * s2.im - s1.im * s2.re));
}

mrt_z mrt_z_acos(mrt_z z)
{
    mrt_z s1, s2, w;
    if (isinf(z.re) || isinf(z.im)) {
        w = mrt_z_asin(z);
        return mrt_z_make(M_PI / 2.0 - w.re, -w.im);
    }
    s1 = mrt_z_sqrt(mrt_z_make(1.0 - z.re, -z.im));
    s2 = mrt_z_sqrt(mrt_z_make(1.0 + z.re, z.im));
    return mrt_z_make(2.0 * mrt_fd_atan2(s1.re, s2.re),
                      mrt_fd_asinh(s2.re * s1.im - s2.im * s1.re));
}

/* asinh(z) = -i asin(iz) */
mrt_z mrt_z_asinh(mrt_z z)
{
    mrt_z w;
    if (asinh_inf(z, &w)) {
        return w;
    }
    w = mrt_z_asin(mrt_z_make(-z.im, z.re));
    return mrt_z_make(w.im, -w.re);
}

mrt_z mrt_z_acosh(mrt_z z)
{
    mrt_z s1 = mrt_z_sqrt(mrt_z_make(z.re - 1.0, z.im));
    mrt_z s2 = mrt_z_sqrt(mrt_z_make(z.re + 1.0, z.im));
    return mrt_z_make(mrt_fd_asinh(s1.re * s2.re + s1.im * s2.im),
                      2.0 * mrt_fd_atan2(s1.im, s2.re));
}

/* atanh as MATLAB computes it: Kahan's algorithm ("Branch cuts for
   complex elementary functions"), the real function on [-1, 1] */
mrt_z mrt_z_atanh(mrt_z z)
{
    double xr = fabs(z.re), xi = fabs(z.im), t;
    if (z.im == 0.0 && !(xr > 1.0)) {
        return mrt_z_make(mrt_fd_atanh(z.re), 0.0);
    }
    if (xr > KAHAN_THETA || xi > KAHAN_THETA) {
        /* atanh(z) = 1/z + i pi/2 sign(im z) to working precision */
        if (xi == 0.0) {
            xr = 1.0 / xr;
        } else if (xr == 0.0) {
            xr = 0.0;
        } else if (xr > xi) {
            t = xi / xr;
            xr = 1.0 / (xr + t * xi);
        } else if (xi == xr) {
            xr = 0.5 / xr;
        } else {
            t = xr / xi;
            xr = t / (xi + t * xr);
        }
        xi = M_PI / 2.0;
    } else if (xr == 1.0) {
        xr = mrt_fd_log(sqrt(sqrt(xi * xi + 4.0)) / sqrt(xi + KAHAN_RHO));
        xi = (mrt_fd_atan((xi + KAHAN_RHO) / 2.0) + M_PI / 2.0) / 2.0;
    } else {
        t = xi + KAHAN_RHO;
        xi = mrt_fd_atan2(2.0 * xi, (1.0 - xr) * (xr + 1.0) - t * t) / 2.0;
        t = 4.0 * (xr / ((1.0 - xr) * (1.0 - xr) + t * t));
        if (fabs(t) > 4503599627370496.0 || !isfinite(t)) {
            t = mrt_fd_log(t + 1.0);
        } else if (!(fabs(t) < DBL_EPSILON)) {
            t = mrt_fd_log1p(t);
        }
        xr = t / 4.0;
    }
    if (z.re < 0.0) {
        xr = -xr;
    }
    if (z.im < 0.0 || (z.im == 0.0 && z.re < -1.0)) {
        xi = -xi;
    }
    return mrt_z_make(xr, xi);
}

/* atan(z) = -i atanh(iz) */
mrt_z mrt_z_atan(mrt_z z)
{
    mrt_z w = mrt_z_atanh(mrt_z_make(-z.im, z.re));
    return mrt_z_make(w.im, -w.re);
}
