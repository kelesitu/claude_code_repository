/*
 * mrt_cmath.c - complex elementary functions (principal values, C99
 * Annex G branch cuts with signed zeros; Kahan's formulas for the
 * inverse functions).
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

/* Smith's algorithm */
mrt_z mrt_z_div(mrt_z a, mrt_z b)
{
    double r, d;
    if (b.im == 0.0) {
        return mrt_z_make(a.re / b.re, a.im / b.re);
    }
    if (b.re == 0.0) {
        return mrt_z_make(a.im / b.im, -a.re / b.im);
    }
    if (fabs(b.re) >= fabs(b.im)) {
        r = b.im / b.re;
        d = b.re + b.im * r;
        return mrt_z_make((a.re + a.im * r) / d, (a.im - a.re * r) / d);
    }
    r = b.re / b.im;
    d = b.im + b.re * r;
    return mrt_z_make((a.re * r + a.im) / d, (a.im * r - a.re) / d);
}

/* a with the low 32 bits of its significand cleared (exact split) */
static double hi_part(double a)
{
    uint64_t u;
    memcpy(&u, &a, sizeof u);
    u &= (uint64_t)0xFFFFFFFF00000000u;
    memcpy(&a, &u, sizeof a);
    return a;
}

/* sqrt(x^2 + y^2) the way MATLAB's abs rounds: the classic fdlibm
   arrangement, which splits the larger operand so that x^2 + y^2 is
   formed almost exactly before the square root */
double mrt__hypot(double x, double y)
{
    double a = fabs(x), b = fabs(y), w, t1, t2, r;
    int ea, eb, k = 0;
    if (isinf(a) || isinf(b)) {
        return INFINITY;
    }
    if (isnan(a) || isnan(b)) {
        return NAN;
    }
    if (b > a) {
        w = a;
        a = b;
        b = w;
    }
    if (b == 0.0) {
        return a;
    }
    frexp(a, &ea);
    frexp(b, &eb);
    if (ea - eb > 60) {
        return a + b;                       /* b is below half an ulp of a */
    }
    if (ea > 500) {                         /* squares would overflow */
        a = ldexp(a, -600);
        b = ldexp(b, -600);
        k = 600;
    } else if (eb < -500) {                 /* squares would underflow */
        a = ldexp(a, 600);
        b = ldexp(b, 600);
        k = -600;
    }
    w = a - b;
    if (w > b) {
        t1 = hi_part(a);
        t2 = a - t1;
        r = sqrt(t1 * t1 - (b * (-b) - t2 * (a + t1)));
    } else {
        double y1 = hi_part(b), y2 = b - y1, a2 = a + a;
        t1 = hi_part(a2);
        t2 = a2 - t1;
        r = sqrt(t1 * y1 - (w * (-w) - (t1 * y2 + t2 * b)));
    }
    return k ? ldexp(r, k) : r;
}

/* atan2 in the classic fdlibm arrangement (atan(|y/x|), then the
   quadrant from pi with its low part), which is how MATLAB's angle and
   atan2 round */
double mrt__atan2(double y, double x)
{
    static const double pi_lo = 1.2246467991473531772e-16;
    double z;
    int ex, ey;
    if (isnan(x) || isnan(y) || y == 0.0 || x == 0.0 || isinf(x) || isinf(y)) {
        return atan2(y, x);
    }
    frexp(x, &ex);
    frexp(y, &ey);
    if (ey - ex > 60) {
        z = 0.5 * M_PI + 0.5 * pi_lo;
    } else if (x < 0.0 && ey - ex < -60) {
        z = 0.0;
    } else {
        z = atan(fabs(y / x));
    }
    if (x > 0.0) {
        return y < 0.0 ? -z : z;
    }
    return y < 0.0 ? (z - pi_lo) - M_PI : M_PI - (z - pi_lo);
}

double mrt_z_abs(mrt_z a)
{
    return mrt__hypot(a.re, a.im);
}

mrt_z mrt_z_exp(mrt_z a)
{
    double e;
    if (a.im == 0.0) {
        return mrt_z_make(exp(a.re), a.im);
    }
    e = exp(a.re);
    return mrt_z_make(e * cos(a.im), e * sin(a.im));
}

mrt_z mrt_z_log(mrt_z a)
{
    double x = fabs(a.re), y = fabs(a.im), t;
    if (x < y) {
        t = x;
        x = y;
        y = t;
    }
    if (x > 0.5 && x < 2.0 && isfinite(y)) {
        /* |z| near 1: log|z| = log1p((x-1)(x+1) + y^2)/2 keeps the
           digits that log(hypot()) loses */
        return mrt_z_make(0.5 * log1p((x - 1.0) * (x + 1.0) + y * y), atan2(a.im, a.re));
    }
    return mrt_z_make(log(hypot(a.re, a.im)), atan2(a.im, a.re));
}

mrt_z mrt_z_sqrt(mrt_z a)
{
    double t;
    if (a.re == 0.0 && a.im == 0.0) {
        return mrt_z_make(0.0, a.im);
    }
    if (isinf(a.im)) {
        return mrt_z_make(INFINITY, a.im);
    }
    if (isnan(a.re) || isnan(a.im)) {
        return mrt_z_make(NAN, NAN);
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
    t = sqrt((fabs(a.re) + hypot(a.re, a.im)) * 0.5);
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
        return mrt_z_make(sin(a.re), a.im * cos(a.re));
    }
    if (a.re == 0.0) {
        return mrt_z_make(a.re, sinh(a.im));
    }
    return mrt_z_make(sin(a.re) * cosh(a.im), cos(a.re) * sinh(a.im));
}

mrt_z mrt_z_cos(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(cos(a.re), -sin(a.re) * a.im);
    }
    if (a.re == 0.0) {
        return mrt_z_make(cosh(a.im), 0.0);
    }
    return mrt_z_make(cos(a.re) * cosh(a.im), -sin(a.re) * sinh(a.im));
}

mrt_z mrt_z_tan(mrt_z a)
{
    double d;
    if (a.im == 0.0) {
        return mrt_z_make(tan(a.re), a.im);
    }
    if (a.re == 0.0) {
        return mrt_z_make(a.re, tanh(a.im));
    }
    if (fabs(a.im) > 20.0) {
        /* tan(x + iy) -> +-i as |y| -> inf */
        double e = exp(-2.0 * fabs(a.im));
        return mrt_z_make(4.0 * sin(a.re) * cos(a.re) * e, copysign(1.0, a.im));
    }
    d = cos(2.0 * a.re) + cosh(2.0 * a.im);
    return mrt_z_make(sin(2.0 * a.re) / d, sinh(2.0 * a.im) / d);
}

mrt_z mrt_z_sinh(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(sinh(a.re), a.im);
    }
    return mrt_z_make(sinh(a.re) * cos(a.im), cosh(a.re) * sin(a.im));
}

mrt_z mrt_z_cosh(mrt_z a)
{
    if (a.im == 0.0) {
        return mrt_z_make(cosh(a.re), a.im * sinh(a.re));
    }
    return mrt_z_make(cosh(a.re) * cos(a.im), sinh(a.re) * sin(a.im));
}

mrt_z mrt_z_tanh(mrt_z a)
{
    double d;
    if (a.im == 0.0) {
        return mrt_z_make(tanh(a.re), a.im);
    }
    if (fabs(a.re) > 20.0) {
        /* tanh(x + iy) -> +-1 as |x| -> inf */
        double e = exp(-2.0 * fabs(a.re));
        return mrt_z_make(copysign(1.0, a.re), 4.0 * sin(a.im) * cos(a.im) * e);
    }
    d = cosh(2.0 * a.re) + cos(2.0 * a.im);
    return mrt_z_make(sinh(2.0 * a.re) / d, sin(2.0 * a.im) / d);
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
    return mrt_z_make(atan2(z.re, s1.re * s2.re - s1.im * s2.im),
                      asinh(s1.re * s2.im - s1.im * s2.re));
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
    return mrt_z_make(2.0 * atan2(s1.re, s2.re),
                      asinh(s2.re * s1.im - s2.im * s1.re));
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
    return mrt_z_make(asinh(s1.re * s2.re + s1.im * s2.im),
                      2.0 * atan2(s1.im, s2.re));
}

/* atanh(z) = (log(1+z) - log(1-z)) / 2 */
mrt_z mrt_z_atanh(mrt_z z)
{
    mrt_z a, b;
    if (isinf(z.re) || isinf(z.im)) {
        return mrt_z_make(isnan(z.re) ? 0.0 : copysign(0.0, z.re),
                          isnan(z.im) ? z.im : copysign(M_PI / 2.0, z.im));
    }
    a = mrt_z_log(mrt_z_make(1.0 + z.re, z.im));
    b = mrt_z_log(mrt_z_make(1.0 - z.re, -z.im));
    /* real part log(|1+z|^2 / |1-z|^2) / 4 = log1p(4x / ((1-x)^2 + y^2)) / 4,
       without the cancellation of the difference of the logarithms */
    {
        double d = (1.0 - z.re) * (1.0 - z.re) + z.im * z.im;
        double u = (d > 0.0 && !isinf(d)) ? 4.0 * z.re / d : NAN;
        double re = fabs(u) <= 0.5 ? 0.25 * log1p(u) : 0.5 * (a.re - b.re);
        return mrt_z_make(re + 0.0, 0.5 * (a.im - b.im));   /* +0 like the difference */
    }
}

/* atan(z) = -i atanh(iz) */
mrt_z mrt_z_atan(mrt_z z)
{
    mrt_z w = mrt_z_atanh(mrt_z_make(-z.im, z.re));
    return mrt_z_make(w.im, -w.re);
}
