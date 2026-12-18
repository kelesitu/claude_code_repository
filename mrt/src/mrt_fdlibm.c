/*
 * mrt_fdlibm.c - the elementary functions of fdlibm 5.3 for mrt.
 *
 * MATLAB's values of exp, log, log10, log1p, expm1, power, sin, cos, tan,
 * asin, acos, atan, atan2, sinh, cosh, tanh and hypot on doubles are the
 * values of fdlibm (Sun's freely distributable libm), as Java's StrictMath
 * is: measured on the MATLAB reference data (every element agrees with
 * StrictMath; the C libraries disagree in the last bit for a few percent
 * of them). This file computes the functions with fdlibm's algorithms,
 * constants and order of operations, so the results are the same bits on
 * every compiler and platform (IEEE double arithmetic, round to nearest,
 * no fused multiply-add). asinh, acosh and atanh are fdlibm's too.
 *
 * Only the function values: MATLAB's rules around them (complex results
 * for real arguments, atan2(+-0, -0), hypot with Inf and NaN, power of
 * NaN, ...) are applied by the callers.
 *
 * The algorithms and constants are those of fdlibm, which carries this
 * notice:
 *
 * ====================================================
 * Copyright (C) 1993-2004 by Sun Microsystems, Inc. All rights reserved.
 *
 * Developed at SunSoft, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 */
#include "mrt_internal.h"
#include "mrt_fdlibm.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

/* ---- words of a double ---------------------------------------------- */

static MRT_INLINE uint64_t fd_bits(double x)
{
    uint64_t u;
    memcpy(&u, &x, sizeof u);
    return u;
}

static MRT_INLINE double fd_dbl(uint64_t u)
{
    double x;
    memcpy(&x, &u, sizeof x);
    return x;
}

/* high word (sign, exponent, top 20 fraction bits) and low word */
static MRT_INLINE int32_t fd_hi(double x)
{
    return (int32_t)(uint32_t)(fd_bits(x) >> 32);
}

static MRT_INLINE uint32_t fd_lo(double x)
{
    return (uint32_t)fd_bits(x);
}

static MRT_INLINE double fd_make(int32_t hi, uint32_t lo)
{
    return fd_dbl(((uint64_t)(uint32_t)hi << 32) | lo);
}

/* x with the high word hi */
static MRT_INLINE double fd_sethi(double x, int32_t hi)
{
    return fd_make(hi, fd_lo(x));
}

/* x with the low word cleared */
static MRT_INLINE double fd_zlo(double x)
{
    return fd_dbl(fd_bits(x) & 0xFFFFFFFF00000000ULL);
}

static MRT_INLINE double fd_inf(void)
{
    return fd_dbl(0x7FF0000000000000ULL);
}

static MRT_INLINE double fd_copysign(double x, double s)
{
    return fd_dbl((fd_bits(x) & 0x7FFFFFFFFFFFFFFFULL) | (fd_bits(s) & 0x8000000000000000ULL));
}

/* x * 2^n (fdlibm's scalbn: one rounding, for a subnormal result) */
static double fd_scalbn(double x, int n)
{
    static const double two54 = 1.80143985094819840000e+16, twom54 = 5.55111512312578270212e-17,
                        huge = 1.0e+300, tiny = 1.0e-300;
    int32_t k, hx;
    uint32_t lx;

    hx = fd_hi(x);
    lx = fd_lo(x);
    k = (hx & 0x7ff00000) >> 20;
    if (k == 0) {                                /* 0 or subnormal x */
        if ((lx | (uint32_t)(hx & 0x7fffffff)) == 0)
            return x;
        x *= two54;
        hx = fd_hi(x);
        k = ((hx & 0x7ff00000) >> 20) - 54;
        if (n < -50000)
            return tiny * x;
    }
    if (k == 0x7ff)
        return x + x;                            /* NaN or Inf */
    k = k + n;
    if (k > 0x7fe)
        return huge * fd_copysign(huge, x);      /* overflow */
    if (k > 0)
        return fd_sethi(x, (hx & (int32_t)0x800fffff) | (k << 20));
    if (k <= -54) {
        if (n > 50000)
            return huge * fd_copysign(huge, x);
        return tiny * fd_copysign(tiny, x);      /* underflow */
    }
    k += 54;                                     /* subnormal result */
    x = fd_sethi(x, (hx & (int32_t)0x800fffff) | (k << 20));
    return x * twom54;
}

/* ---- exp ------------------------------------------------------------- */

static const double ln2HI[2] = {6.93147180369123816490e-01, -6.93147180369123816490e-01},
                    ln2LO[2] = {1.90821492927058770002e-10, -1.90821492927058770002e-10},
                    halF[2] = {0.5, -0.5};
static const double fd_huge = 1.0e+300, fd_tiny = 1.0e-300, twom1000 = 9.33263618503218878990e-302,
                    o_threshold = 7.09782712893383973096e+02, u_threshold = -7.45133219101941108420e+02,
                    invln2 = 1.44269504088896338700e+00, ln2_hi = 6.93147180369123816490e-01,
                    ln2_lo = 1.90821492927058770002e-10, two54 = 1.80143985094819840000e+16;
static const double P1 = 1.66666666666666019037e-01, P2 = -2.77777777770155933842e-03,
                    P3 = 6.61375632143793436117e-05, P4 = -1.65339022054652515390e-06,
                    P5 = 4.13813679705723846039e-08;

double mrt_fd_exp(double x)
{
    double y, hi = 0.0, lo = 0.0, c, t;
    int32_t k = 0, xsb;
    uint32_t hx;

    hx = (uint32_t)fd_hi(x);
    xsb = (int32_t)((hx >> 31) & 1);
    hx &= 0x7fffffff;

    if (hx >= 0x40862E42) {                      /* |x| >= 709.78... */
        if (hx >= 0x7ff00000) {
            if (((hx & 0xfffff) | fd_lo(x)) != 0)
                return x + x;                    /* NaN */
            return xsb == 0 ? x : 0.0;           /* exp(+-Inf) = {Inf, 0} */
        }
        if (x > o_threshold)
            return fd_huge * fd_huge;            /* overflow */
        if (x < u_threshold)
            return twom1000 * twom1000;          /* underflow */
    }

    /* argument reduction */
    if (hx > 0x3fd62e42) {                       /* |x| > 0.5 ln2 */
        if (hx < 0x3FF0A2B2) {                   /* and |x| < 1.5 ln2 */
            hi = x - ln2HI[xsb];
            lo = ln2LO[xsb];
            k = 1 - xsb - xsb;
        } else {
            k = (int32_t)(invln2 * x + halF[xsb]);
            t = k;
            hi = x - t * ln2HI[0];               /* t*ln2HI is exact here */
            lo = t * ln2LO[0];
        }
        x = hi - lo;
    } else if (hx < 0x3e300000) {                /* |x| < 2^-28 */
        return 1.0 + x;
    } else {
        k = 0;
    }

    /* x is now in the primary range */
    t = x * x;
    c = x - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    if (k == 0)
        return 1.0 - ((x * c) / (c - 2.0) - x);
    y = 1.0 - ((lo - (x * c) / (2.0 - c)) - hi);
    if (k >= -1021)
        return fd_sethi(y, fd_hi(y) + k * 0x100000);
    y = fd_sethi(y, fd_hi(y) + (k + 1000) * 0x100000);
    return y * twom1000;
}

/* ---- expm1 ----------------------------------------------------------- */

static const double Q1 = -3.33333333333331316428e-02, Q2 = 1.58730158725481460165e-03,
                    Q3 = -7.93650757867487942473e-05, Q4 = 4.00821782732936239552e-06,
                    Q5 = -2.01099218183624371326e-07;

double mrt_fd_expm1(double x)
{
    double y, hi, lo, c = 0.0, t, e, hxs, hfx, r1;
    int32_t k, xsb;
    uint32_t hx;

    hx = (uint32_t)fd_hi(x);
    xsb = (int32_t)(hx & 0x80000000);
    hx &= 0x7fffffff;

    /* huge and non-finite arguments */
    if (hx >= 0x4043687A) {                      /* |x| >= 56 ln2 */
        if (hx >= 0x40862E42) {                  /* |x| >= 709.78... */
            if (hx >= 0x7ff00000) {
                if (((hx & 0xfffff) | fd_lo(x)) != 0)
                    return x + x;                /* NaN */
                return xsb == 0 ? x : -1.0;      /* expm1(+-Inf) = {Inf, -1} */
            }
            if (x > o_threshold)
                return fd_huge * fd_huge;        /* overflow */
        }
        if (xsb != 0)                            /* x < -56 ln2: -1 */
            return fd_tiny - 1.0;
    }

    /* argument reduction */
    if (hx > 0x3fd62e42) {                       /* |x| > 0.5 ln2 */
        if (hx < 0x3FF0A2B2) {                   /* and |x| < 1.5 ln2 */
            if (xsb == 0) {
                hi = x - ln2_hi;
                lo = ln2_lo;
                k = 1;
            } else {
                hi = x + ln2_hi;
                lo = -ln2_lo;
                k = -1;
            }
        } else {
            k = (int32_t)(invln2 * x + (xsb == 0 ? 0.5 : -0.5));
            t = k;
            hi = x - t * ln2_hi;                 /* t*ln2_hi is exact here */
            lo = t * ln2_lo;
        }
        x = hi - lo;
        c = (hi - x) - lo;
    } else if (hx < 0x3c900000) {                /* |x| < 2^-54: x */
        return x;
    } else {
        k = 0;
    }

    /* x is now in the primary range */
    hfx = 0.5 * x;
    hxs = x * hfx;
    r1 = 1.0 + hxs * (Q1 + hxs * (Q2 + hxs * (Q3 + hxs * (Q4 + hxs * Q5))));
    t = 3.0 - r1 * hfx;
    e = hxs * ((r1 - t) / (6.0 - x * t));
    if (k == 0)
        return x - (x * e - hxs);                /* c is 0 */
    e = (x * (e - c) - c);
    e -= hxs;
    if (k == -1)
        return 0.5 * (x - e) - 0.5;
    if (k == 1) {
        if (x < -0.25)
            return -2.0 * (e - (x + 0.5));
        return 1.0 + 2.0 * (x - e);
    }
    if (k <= -2 || k > 56) {                     /* exp(x) - 1 is enough */
        y = 1.0 - (e - x);
        y = fd_sethi(y, fd_hi(y) + k * 0x100000);
        return y - 1.0;
    }
    if (k < 20) {
        t = fd_make(0x3ff00000 - (0x200000 >> k), 0);    /* 1 - 2^-k */
        y = t - (e - x);
        y = fd_sethi(y, fd_hi(y) + k * 0x100000);
    } else {
        t = fd_make((0x3ff - k) << 20, 0);               /* 2^-k */
        y = x - (e + t);
        y += 1.0;
        y = fd_sethi(y, fd_hi(y) + k * 0x100000);
    }
    return y;
}

/* ---- log, log10, log1p ----------------------------------------------- */

static const double Lg1 = 6.666666666666735130e-01, Lg2 = 3.999999999940941908e-01,
                    Lg3 = 2.857142874366239149e-01, Lg4 = 2.222219843214978396e-01,
                    Lg5 = 1.818357216161805012e-01, Lg6 = 1.531383769920937332e-01,
                    Lg7 = 1.479819860511658591e-01;

double mrt_fd_log(double x)
{
    double hfsq, f, s, z, R, w, t1, t2, dk;
    int32_t k, hx, i, j;
    uint32_t lx;

    hx = fd_hi(x);
    lx = fd_lo(x);

    k = 0;
    if (hx < 0x00100000) {                       /* x < 2^-1022 */
        if (((uint32_t)(hx & 0x7fffffff) | lx) == 0)
            return -fd_inf();                    /* log(+-0) = -Inf */
        if (hx < 0)
            return NAN;                          /* log(-#) = NaN */
        k -= 54;
        x *= two54;                              /* subnormal: scale up */
        hx = fd_hi(x);
    }
    if (hx >= 0x7ff00000)
        return x + x;
    k += (hx >> 20) - 1023;
    hx &= 0x000fffff;
    i = (hx + 0x95f64) & 0x100000;
    x = fd_sethi(x, hx | (i ^ 0x3ff00000));      /* normalize x or x/2 */
    k += (i >> 20);
    f = x - 1.0;
    if ((0x000fffff & (2 + hx)) < 3) {           /* |f| < 2^-20 */
        if (f == 0.0) {
            if (k == 0)
                return 0.0;
            dk = (double)k;
            return dk * ln2_hi + dk * ln2_lo;
        }
        R = f * f * (0.5 - 0.33333333333333333 * f);
        if (k == 0)
            return f - R;
        dk = (double)k;
        return dk * ln2_hi - ((R - dk * ln2_lo) - f);
    }
    s = f / (2.0 + f);
    dk = (double)k;
    z = s * s;
    i = hx - 0x6147a;
    w = z * z;
    j = 0x6b851 - hx;
    t1 = w * (Lg2 + w * (Lg4 + w * Lg6));
    t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)));
    i |= j;
    R = t2 + t1;
    if (i > 0) {
        hfsq = 0.5 * f * f;
        if (k == 0)
            return f - (hfsq - s * (hfsq + R));
        return dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f);
    }
    if (k == 0)
        return f - s * (f - R);
    return dk * ln2_hi - ((s * (f - R) - dk * ln2_lo) - f);
}

double mrt_fd_log10(double x)
{
    static const double ivln10 = 4.34294481903251816668e-01, log10_2hi = 3.01029995663611771306e-01,
                        log10_2lo = 3.69423907715893078616e-13;
    double y, z;
    int32_t i, k, hx;
    uint32_t lx;

    hx = fd_hi(x);
    lx = fd_lo(x);

    k = 0;
    if (hx < 0x00100000) {                       /* x < 2^-1022 */
        if (((uint32_t)(hx & 0x7fffffff) | lx) == 0)
            return -fd_inf();                    /* log10(+-0) = -Inf */
        if (hx < 0)
            return NAN;                          /* log10(-#) = NaN */
        k -= 54;
        x *= two54;                              /* subnormal: scale up */
        hx = fd_hi(x);
    }
    if (hx >= 0x7ff00000)
        return x + x;
    k += (hx >> 20) - 1023;
    i = (int32_t)(((uint32_t)k & 0x80000000u) >> 31);
    hx = (hx & 0x000fffff) | ((0x3ff - i) << 20);
    y = (double)(k + i);
    x = fd_sethi(x, hx);
    z = y * log10_2lo + ivln10 * mrt_fd_log(x);
    return z + y * log10_2hi;
}

double mrt_fd_log1p(double x)
{
    double hfsq, f = 0.0, c = 0.0, s, z, R, u;
    int32_t k, hx, hu = 0, ax;

    hx = fd_hi(x);
    ax = hx & 0x7fffffff;

    k = 1;
    if (hx < 0x3FDA827A) {                       /* x < 0.41422 */
        if (ax >= 0x3ff00000) {                  /* x <= -1.0 */
            if (x == -1.0)
                return -fd_inf();                /* log1p(-1) = -Inf */
            return NAN;                          /* log1p(x < -1) = NaN */
        }
        if (ax < 0x3e200000) {                   /* |x| < 2^-29 */
            if (ax < 0x3c900000)                 /* |x| < 2^-54 */
                return x;
            return x - x * x * 0.5;
        }
        if (hx > 0 || hx <= (int32_t)0xbfd2bec3) {   /* -0.2929 < x < 0.41422 */
            k = 0;
            f = x;
            hu = 1;
        }
    }
    if (hx >= 0x7ff00000)
        return x + x;
    if (k != 0) {
        if (hx < 0x43400000) {
            u = 1.0 + x;
            hu = fd_hi(u);
            k = (hu >> 20) - 1023;
            c = (k > 0) ? 1.0 - (u - x) : x - (u - 1.0);     /* correction term */
            c /= u;
        } else {
            u = x;
            hu = fd_hi(u);
            k = (hu >> 20) - 1023;
            c = 0;
        }
        hu &= 0x000fffff;
        if (hu < 0x6a09e) {
            u = fd_sethi(u, hu | 0x3ff00000);    /* normalize u */
        } else {
            k += 1;
            u = fd_sethi(u, hu | 0x3fe00000);    /* normalize u/2 */
            hu = (0x00100000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    hfsq = 0.5 * f * f;
    if (hu == 0) {                               /* |f| < 2^-20 */
        if (f == 0.0) {
            if (k == 0)
                return 0.0;
            c += k * ln2_lo;
            return k * ln2_hi + c;
        }
        R = hfsq * (1.0 - 0.66666666666666666 * f);
        if (k == 0)
            return f - R;
        return k * ln2_hi - ((R - (k * ln2_lo + c)) - f);
    }
    s = f / (2.0 + f);
    z = s * s;
    R = z * (Lg1 + z * (Lg2 + z * (Lg3 + z * (Lg4 + z * (Lg5 + z * (Lg6 + z * Lg7))))));
    if (k == 0)
        return f - (hfsq - s * (hfsq + R));
    return k * ln2_hi - ((hfsq - (s * (hfsq + R) + (k * ln2_lo + c))) - f);
}

/* ---- pow ------------------------------------------------------------- */

static const double bp[2] = {1.0, 1.5}, dp_h[2] = {0.0, 5.84962487220764160156e-01},
                    dp_l[2] = {0.0, 1.35003920212974897128e-08};
static const double two53 = 9007199254740992.0, L1 = 5.99999999999994648725e-01,
                    L2 = 4.28571428578550184252e-01, L3 = 3.33333329818377432918e-01,
                    L4 = 2.72728123808534006489e-01, L5 = 2.30660745775561754067e-01,
                    L6 = 2.06975017800338417784e-01, lg2 = 6.93147180559945286227e-01,
                    lg2_h = 6.93147182464599609375e-01, lg2_l = -1.90465429995776804525e-09,
                    ovt = 8.0085662595372944372e-17, cp = 9.61796693925975554329e-01,
                    cp_h = 9.61796700954437255859e-01, cp_l = -7.02846165095275826516e-09,
                    ivln2 = 1.44269504088896338700e+00, ivln2_h = 1.44269502162933349609e+00,
                    ivln2_l = 1.92596299112661746887e-08;

double mrt_fd_pow(double x, double y)
{
    double z, ax, z_h, z_l, p_h, p_l;
    double y1, t1, t2, r, s, t, u, v, w;
    int32_t i, j, k, yisint, n;
    int32_t hx, hy, ix, iy;
    uint32_t lx, ly;

    hx = fd_hi(x);
    lx = fd_lo(x);
    hy = fd_hi(y);
    ly = fd_lo(y);
    ix = hx & 0x7fffffff;
    iy = hy & 0x7fffffff;

    /* y == 0: x^0 = 1 */
    if (((uint32_t)iy | ly) == 0)
        return 1.0;

    /* NaN */
    if (ix > 0x7ff00000 || (ix == 0x7ff00000 && lx != 0) || iy > 0x7ff00000 ||
        (iy == 0x7ff00000 && ly != 0))
        return x + y;

    /* x < 0: yisint 0 (y not an integer), 1 (odd), 2 (even) */
    yisint = 0;
    if (hx < 0) {
        if (iy >= 0x43400000) {
            yisint = 2;                          /* even integer y */
        } else if (iy >= 0x3ff00000) {
            k = (iy >> 20) - 0x3ff;              /* exponent */
            if (k > 20) {
                uint32_t jj = ly >> (52 - k);
                if ((jj << (52 - k)) == ly)
                    yisint = 2 - (int32_t)(jj & 1);
            } else if (ly == 0) {
                j = iy >> (20 - k);
                if ((j << (20 - k)) == iy)
                    yisint = 2 - (j & 1);
            }
        }
    }

    /* special values of y */
    if (ly == 0) {
        if (iy == 0x7ff00000) {                  /* y is +-Inf */
            if ((((uint32_t)ix - 0x3ff00000u) | lx) == 0)
                return y - y;                    /* (+-1)^+-Inf is NaN */
            if (ix >= 0x3ff00000)                /* (|x| > 1)^+-Inf = Inf, 0 */
                return hy >= 0 ? y : 0.0;
            return hy < 0 ? -y : 0.0;            /* (|x| < 1)^-,+Inf = Inf, 0 */
        }
        if (iy == 0x3ff00000) {                  /* y is +-1 */
            if (hy < 0)
                return 1.0 / x;
            return x;
        }
        if (hy == 0x40000000)
            return x * x;                        /* y is 2 */
        if (hy == 0x3fe00000) {                  /* y is 0.5 */
            if (hx >= 0)                         /* x >= +0 */
                return sqrt(x);
        }
    }

    ax = fabs(x);
    /* special values of x */
    if (lx == 0) {
        if (ix == 0x7ff00000 || ix == 0 || ix == 0x3ff00000) {
            z = ax;                              /* x is +-0, +-Inf, +-1 */
            if (hy < 0)
                z = 1.0 / z;                     /* z = 1/|x| */
            if (hx < 0) {
                if (((ix - 0x3ff00000) | yisint) == 0)
                    z = NAN;                     /* (-1)^non-integer is NaN */
                else if (yisint == 1)
                    z = -z;                      /* (x<0)^odd = -(|x|^odd) */
            }
            return z;
        }
    }

    n = hx < 0 ? 0 : 1;

    /* (x<0)^(non-integer) is NaN */
    if ((n | yisint) == 0)
        return NAN;

    s = 1.0;                                     /* sign of the result */
    if ((n | (yisint - 1)) == 0)
        s = -1.0;                                /* (-ve)^(odd integer) */

    if (iy > 0x41e00000) {                       /* |y| > 2^31 */
        if (iy > 0x43f00000) {                   /* |y| > 2^64: over- or underflow */
            if (ix <= 0x3fefffff)
                return hy < 0 ? fd_huge * fd_huge : fd_tiny * fd_tiny;
            if (ix >= 0x3ff00000)
                return hy > 0 ? fd_huge * fd_huge : fd_tiny * fd_tiny;
        }
        /* over- or underflow if x is not close to one */
        if (ix < 0x3fefffff)
            return hy < 0 ? s * fd_huge * fd_huge : s * fd_tiny * fd_tiny;
        if (ix > 0x3ff00000)
            return hy > 0 ? s * fd_huge * fd_huge : s * fd_tiny * fd_tiny;
        /* |1-x| <= 2^-20: log(x) by x - x^2/2 + x^3/3 - x^4/4 */
        t = ax - 1.0;                            /* t has 20 trailing zeros */
        w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
        u = ivln2_h * t;                         /* ivln2_h has 21 significant bits */
        v = t * ivln2_l - w * ivln2;
        t1 = fd_zlo(u + v);
        t2 = v - (t1 - u);
    } else {
        double ss, s2, s_h, s_l, t_h, t_l;
        n = 0;
        /* subnormal x */
        if (ix < 0x00100000) {
            ax *= two53;
            n -= 53;
            ix = fd_hi(ax);
        }
        n += ((ix) >> 20) - 0x3ff;
        j = ix & 0x000fffff;
        /* the interval */
        ix = j | 0x3ff00000;                     /* normalize ix */
        if (j <= 0x3988E) {
            k = 0;                               /* |x| < sqrt(3/2) */
        } else if (j < 0xBB67A) {
            k = 1;                               /* |x| < sqrt(3) */
        } else {
            k = 0;
            n += 1;
            ix -= 0x00100000;
        }
        ax = fd_sethi(ax, ix);

        /* ss = s_h + s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5) */
        u = ax - bp[k];
        v = 1.0 / (ax + bp[k]);
        ss = u * v;
        s_h = fd_zlo(ss);
        /* t_h = ax + bp[k], high part */
        t_h = fd_make(((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18), 0);
        t_l = ax - (t_h - bp[k]);
        s_l = v * ((u - s_h * t_h) - s_h * t_l);
        /* log(ax) */
        s2 = ss * ss;
        r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        t_h = fd_zlo(3.0 + s2 + r);
        t_l = r - ((t_h - 3.0) - s2);
        /* u + v = ss*(1 + ...) */
        u = s_h * t_h;
        v = s_l * t_h + t_l * ss;
        /* 2/(3 log2) * (ss + ...) */
        p_h = fd_zlo(u + v);
        p_l = v - (p_h - u);
        z_h = cp_h * p_h;                        /* cp_h + cp_l = 2/(3 log2) */
        z_l = cp_l * p_h + p_l * cp + dp_l[k];
        /* log2(ax) = (ss + ...)*2/(3 log2) = n + dp_h + z_h + z_l */
        t = (double)n;
        t1 = fd_zlo(((z_h + z_l) + dp_h[k]) + t);
        t2 = z_l - (((t1 - t) - dp_h[k]) - z_h);
    }

    /* split y into y1 + y2 and compute (y1 + y2)*(t1 + t2) */
    y1 = fd_zlo(y);
    p_l = (y - y1) * t1 + y * t2;
    p_h = y1 * t1;
    z = p_l + p_h;
    j = fd_hi(z);
    i = (int32_t)fd_lo(z);
    if (j >= 0x40900000) {                       /* z >= 1024 */
        if (((j - 0x40900000) | i) != 0)         /* z > 1024 */
            return s * fd_huge * fd_huge;        /* overflow */
        if (p_l + ovt > z - p_h)
            return s * fd_huge * fd_huge;        /* overflow */
    } else if ((j & 0x7fffffff) >= 0x4090cc00) { /* z <= -1075 */
        if (((j - (int32_t)0xc090cc00) | i) != 0)    /* z < -1075 */
            return s * fd_tiny * fd_tiny;        /* underflow */
        if (p_l <= z - p_h)
            return s * fd_tiny * fd_tiny;        /* underflow */
    }

    /* 2^(p_h + p_l) */
    i = j & 0x7fffffff;
    k = (i >> 20) - 0x3ff;
    n = 0;
    if (i > 0x3fe00000) {                        /* |z| > 0.5: n = [z + 0.5] */
        n = j + (0x00100000 >> (k + 1));
        k = ((n & 0x7fffffff) >> 20) - 0x3ff;    /* new k for n */
        t = fd_make(n & ~(0x000fffff >> k), 0);
        n = ((n & 0x000fffff) | 0x00100000) >> (20 - k);
        if (j < 0)
            n = -n;
        p_h -= t;
    }
    t = fd_zlo(p_l + p_h);
    u = t * lg2_h;
    v = (p_l - (t - p_h)) * lg2 + t * lg2_l;
    z = u + v;
    w = v - (z - u);
    t = z * z;
    t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    r = (z * t1) / (t1 - 2.0) - (w + z * w);
    z = 1.0 - (r - z);
    j = fd_hi(z);
    j += n * 0x100000;
    if ((j >> 20) <= 0)
        z = fd_scalbn(z, n);                     /* subnormal result */
    else
        z = fd_sethi(z, fd_hi(z) + n * 0x100000);
    return s * z;
}

/* ---- sin, cos, tan: kernels on [-pi/4, pi/4] ------------------------- */

static const double S1 = -1.66666666666666324348e-01, S2 = 8.33333333332248946124e-03,
                    S3 = -1.98412698298579493134e-04, S4 = 2.75573137070700676789e-06,
                    S5 = -2.50507602534068634195e-08, S6 = 1.58969099521155010221e-10;

/* sin(x + y), |x| <= pi/4, y the tail of x; iy = 0 when y is 0 */
static MRT_INLINE double k_sin(double x, double y, int iy)
{
    double z, r, v;
    int32_t ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix < 0x3e400000) {                       /* |x| < 2^-27 */
        if ((int)x == 0)
            return x;
    }
    z = x * x;
    v = z * x;
    r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)));
    if (iy == 0)
        return x + v * (S1 + z * r);
    return x - ((z * (0.5 * y - v * r) - y) - v * S1);
}

static const double C1 = 4.16666666666666019037e-02, C2 = -1.38888888888741095749e-03,
                    C3 = 2.48015872894767294178e-05, C4 = -2.75573143513906633035e-07,
                    C5 = 2.08757232129817482790e-09, C6 = -1.13596475577881948265e-11;

/* cos(x + y), |x| <= pi/4 */
static MRT_INLINE double k_cos(double x, double y)
{
    double a, hz, z, r, qx;
    int32_t ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix < 0x3e400000) {                       /* |x| < 2^-27 */
        if (((int)x) == 0)
            return 1.0;
    }
    z = x * x;
    r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))));
    if (ix < 0x3FD33333)                         /* |x| < 0.3 */
        return 1.0 - (0.5 * z - (z * r - x * y));
    if (ix > 0x3fe90000)                         /* |x| > 0.78125 */
        qx = 0.28125;
    else
        qx = fd_make(ix - 0x00200000, 0);        /* x/4 */
    hz = 0.5 * z - qx;
    a = 1.0 - qx;
    return a - (hz - (z * r - x * y));
}

static const double T[13] = {
    3.33333333333334091986e-01, 1.33333333333201242699e-01, 5.39682539762260521377e-02,
    2.18694882948595424599e-02, 8.86323982359930005737e-03, 3.59207910759131235356e-03,
    1.45620945432529025516e-03, 5.88041240820264096874e-04, 2.46463134818469906812e-04,
    7.81794442939557092300e-05, 7.14072491382608190305e-05, -1.85586374855275456654e-05,
    2.59073051863633712884e-05};
static const double pio4 = 7.85398163397448278999e-01, pio4lo = 3.06161699786838301793e-17;

/* tan(x + y) (iy = 1) or -1/tan(x + y) (iy = -1), |x| <= pi/4 */
static double k_tan(double x, double y, int iy)
{
    double z, r, v, w, s;
    int32_t ix, hx;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix < 0x3e300000) {                       /* |x| < 2^-28 */
        if ((int)x == 0) {
            if ((((uint32_t)ix | fd_lo(x)) | (uint32_t)(iy + 1)) == 0)
                return 1.0 / fabs(x);
            if (iy == 1)
                return x;
            {                                    /* -1/(x + y) carefully */
                double a, t;
                z = w = x + y;
                z = fd_zlo(z);
                v = y - (z - x);
                t = a = -1.0 / w;
                t = fd_zlo(t);
                s = 1.0 + t * z;
                return t + a * (s + t * v);
            }
        }
    }
    if (ix >= 0x3FE59428) {                      /* |x| >= 0.6744 */
        if (hx < 0) {
            x = -x;
            y = -y;
        }
        z = pio4 - x;
        w = pio4lo - y;
        x = z + w;
        y = 0.0;
    }
    z = x * x;
    w = z * z;
    /* x^5*(T[1] + x^2*T[2] + ...) split in the odd and even terms */
    r = T[1] + w * (T[3] + w * (T[5] + w * (T[7] + w * (T[9] + w * T[11]))));
    v = z * (T[2] + w * (T[4] + w * (T[6] + w * (T[8] + w * (T[10] + w * T[12])))));
    s = z * x;
    r = y + z * (s * (r + v) + y);
    r += T[0] * s;
    w = x + r;
    if (ix >= 0x3FE59428) {
        v = (double)iy;
        return (double)(1 - ((hx >> 30) & 2)) * (v - 2.0 * (x - (w * w / (w + v) - r)));
    }
    if (iy == 1)
        return w;
    {                                            /* -1/(x + r) accurately */
        double a, t;
        z = fd_zlo(w);
        v = r - (z - x);                         /* z + v = r + x */
        t = a = -1.0 / w;
        t = fd_zlo(t);
        s = 1.0 + t * z;
        return t + a * (s + t * v);
    }
}

/* ---- argument reduction: x = n*pi/2 + y[0] + y[1] -------------------- */

/* 2/pi in 24-bit pieces */
static const int32_t two_over_pi[66] = {
    0xA2F983, 0x6E4E44, 0x1529FC, 0x2757D1, 0xF534DD, 0xC0DB62, 0x95993C, 0x439041, 0xFE5163,
    0xABDEBB, 0xC561B7, 0x246E3A, 0x424DD2, 0xE00649, 0x2EEA09, 0xD1921C, 0xFE1DEB, 0x1CB129,
    0xA73EE8, 0x8235F5, 0x2EBB44, 0x84E99C, 0x7026B4, 0x5F7E41, 0x3991D6, 0x398353, 0x39F49C,
    0x845F8B, 0xBDF928, 0x3B1FF8, 0x97FFDE, 0x05980F, 0xEF2F11, 0x8B5A0A, 0x6D1F6D, 0x367ECF,
    0x27CB09, 0xB74F46, 0x3F669E, 0x5FEA2D, 0x7527BA, 0xC7EBE5, 0xF17B3D, 0x0739F7, 0x8A5292,
    0xEA6BFB, 0x5FB11F, 0x8D5D08, 0x560330, 0x46FC7B, 0x6BABF0, 0xCFBC20, 0x9AF436, 0x1DA9E3,
    0x91615E, 0xE61B08, 0x659985, 0x5F14A0, 0x68408D, 0xFFD880, 0x4D7327, 0x310606, 0x1556CA,
    0x73A8C9, 0x60E27B, 0xC08C6B};

/* high words of n*pi/2, n = 1..32 */
static const int32_t npio2_hw[32] = {
    0x3FF921FB, 0x400921FB, 0x4012D97C, 0x401921FB, 0x401F6A7A, 0x4022D97C, 0x4025FDBB, 0x402921FB,
    0x402C463A, 0x402F6A7A, 0x4031475C, 0x4032D97C, 0x40346B9C, 0x4035FDBB, 0x40378FDB, 0x403921FB,
    0x403AB41B, 0x403C463A, 0x403DD85A, 0x403F6A7A, 0x40407E4C, 0x4041475C, 0x4042106C, 0x4042D97C,
    0x4043A28C, 0x40446B9C, 0x404534AC, 0x4045FDBB, 0x4046C6CB, 0x40478FDB, 0x404858EB, 0x404921FB};

/* pi/2 in 24-bit pieces */
static const double PIo2[8] = {
    1.57079625129699707031e+00, 7.54978941586159635335e-08, 5.39030252995776476554e-15,
    3.28200341580791294123e-22, 1.27065575308067607349e-29, 1.22933308981111328932e-36,
    2.73370053816464559624e-44, 2.16741683877804819444e-51};

static const double two24 = 1.67772160000000000000e+07, twon24 = 5.96046447753906250000e-08;

/* Payne-Hanek reduction of a large argument given in 24-bit pieces
   x[0..nx-1] * 2^(e0 - 24*i); y[0] + y[1] the remainder, n mod 8 the
   quadrant (fdlibm's __kernel_rem_pio2 for double precision, prec 2) */
static int k_rem_pio2(const double *x, double *y, int e0, int nx)
{
    int jz, jx, jv, jp, jk, carry, n, iq[20], i, j, k, m, q0, ih;
    double z, fw, f[20], fq[20], q[20];

    jk = 4;                                      /* init_jk[2] */
    jp = jk;

    /* jx, jv, q0 (q0 < 3) */
    jx = nx - 1;
    jv = (e0 - 3) / 24;
    if (jv < 0)
        jv = 0;
    q0 = e0 - 24 * (jv + 1);

    /* f[0..jx+jk], f[jx+jk] = two_over_pi[jv+jk] */
    j = jv - jx;
    m = jx + jk;
    for (i = 0; i <= m; i++, j++)
        f[i] = (j < 0) ? 0.0 : (double)two_over_pi[j];

    /* q[0..jk] */
    for (i = 0; i <= jk; i++) {
        for (j = 0, fw = 0.0; j <= jx; j++)
            fw += x[j] * f[jx + i - j];
        q[i] = fw;
    }

    jz = jk;
    for (;;) {
        /* distill q[] into iq[] reversingly */
        for (i = 0, j = jz, z = q[jz]; j > 0; i++, j--) {
            fw = (double)((int)(twon24 * z));
            iq[i] = (int)(z - two24 * fw);
            z = q[j - 1] + fw;
        }

        /* n */
        z = fd_scalbn(z, q0);                    /* actual value of z */
        z -= 8.0 * floor(z * 0.125);             /* trim off integer >= 8 */
        n = (int)z;
        z -= (double)n;
        ih = 0;
        if (q0 > 0) {                            /* iq[jz-1] determines n */
            i = (iq[jz - 1] >> (24 - q0));
            n += i;
            iq[jz - 1] -= i << (24 - q0);
            ih = iq[jz - 1] >> (23 - q0);
        } else if (q0 == 0) {
            ih = iq[jz - 1] >> 23;
        } else if (z >= 0.5) {
            ih = 2;
        }

        if (ih > 0) {                            /* q > 0.5 */
            n += 1;
            carry = 0;
            for (i = 0; i < jz; i++) {           /* 1 - q */
                j = iq[i];
                if (carry == 0) {
                    if (j != 0) {
                        carry = 1;
                        iq[i] = 0x1000000 - j;
                    }
                } else {
                    iq[i] = 0xffffff - j;
                }
            }
            if (q0 > 0) {                        /* rare case: chance is 1 in 12 */
                switch (q0) {
                case 1:
                    iq[jz - 1] &= 0x7fffff;
                    break;
                case 2:
                    iq[jz - 1] &= 0x3fffff;
                    break;
                }
            }
            if (ih == 2) {
                z = 1.0 - z;
                if (carry != 0)
                    z -= fd_scalbn(1.0, q0);
            }
        }

        /* recomputation needed? */
        if (z == 0.0) {
            j = 0;
            for (i = jz - 1; i >= jk; i--)
                j |= iq[i];
            if (j == 0) {
                for (k = 1; iq[jk - k] == 0; k++)
                    ;                            /* k = number of terms needed */
                for (i = jz + 1; i <= jz + k; i++) {     /* add q[jz+1] to q[jz+k] */
                    f[jx + i] = (double)two_over_pi[jv + i];
                    for (j = 0, fw = 0.0; j <= jx; j++)
                        fw += x[j] * f[jx + i - j];
                    q[i] = fw;
                }
                jz += k;
                continue;
            }
        }
        break;
    }

    /* chop off zero terms */
    if (z == 0.0) {
        jz -= 1;
        q0 -= 24;
        while (iq[jz] == 0) {
            jz--;
            q0 -= 24;
        }
    } else {                                     /* break z into 24-bit pieces */
        z = fd_scalbn(z, -q0);
        if (z >= two24) {
            fw = (double)((int)(twon24 * z));
            iq[jz] = (int)(z - two24 * fw);
            jz += 1;
            q0 += 24;
            iq[jz] = (int)fw;
        } else {
            iq[jz] = (int)z;
        }
    }

    /* the integer pieces as doubles */
    fw = fd_scalbn(1.0, q0);
    for (i = jz; i >= 0; i--) {
        q[i] = fw * (double)iq[i];
        fw *= twon24;
    }

    /* PIo2[0..jp] * q[jz..0] */
    fq[0] = 0.0;
    for (i = jz; i >= 0; i--) {
        for (fw = 0.0, k = 0; k <= jp && k <= jz - i; k++)
            fw += PIo2[k] * q[i + k];
        fq[jz - i] = fw;
    }

    /* compress fq[] into y[] */
    fw = 0.0;
    for (i = jz; i >= 0; i--)
        fw += fq[i];
    y[0] = (ih == 0) ? fw : -fw;
    fw = fq[0] - fw;
    for (i = 1; i <= jz; i++)
        fw += fq[i];
    y[1] = (ih == 0) ? fw : -fw;
    return n & 7;
}

static const double invpio2 = 6.36619772367581382433e-01, pio2_1 = 1.57079632673412561417e+00,
                    pio2_1t = 6.07710050650619224932e-11, pio2_2 = 6.07710050630396597660e-11,
                    pio2_2t = 2.02226624879595063154e-21, pio2_3 = 2.02226624871116645580e-21,
                    pio2_3t = 8.47842766036889956997e-32;

/* x = n*pi/2 + y[0] + y[1], |y[0] + y[1]| <= pi/4; returns n */
static int rem_pio2(double x, double *y)
{
    double z, w, t, r, fn;
    double tx[3];
    int32_t e0, i, j, nx, n, ix, hx;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix <= 0x3fe921fb) {                      /* |x| <= pi/4: no reduction */
        y[0] = x;
        y[1] = 0;
        return 0;
    }
    if (ix < 0x4002d97c) {                       /* |x| < 3pi/4: n = +-1 */
        if (hx > 0) {
            z = x - pio2_1;
            if (ix != 0x3ff921fb) {              /* 33+53 bit pi is good enough */
                y[0] = z - pio2_1t;
                y[1] = (z - y[0]) - pio2_1t;
            } else {                             /* near pi/2: 33+33+53 bit pi */
                z -= pio2_2;
                y[0] = z - pio2_2t;
                y[1] = (z - y[0]) - pio2_2t;
            }
            return 1;
        }
        z = x + pio2_1;
        if (ix != 0x3ff921fb) {
            y[0] = z + pio2_1t;
            y[1] = (z - y[0]) + pio2_1t;
        } else {
            z += pio2_2;
            y[0] = z + pio2_2t;
            y[1] = (z - y[0]) + pio2_2t;
        }
        return -1;
    }
    if (ix <= 0x413921fb) {                      /* |x| <= 2^19*(pi/2), medium size */
        t = fabs(x);
        n = (int32_t)(t * invpio2 + 0.5);
        fn = (double)n;
        r = t - fn * pio2_1;
        w = fn * pio2_1t;                        /* 1st round good to 85 bits */
        if (n < 32 && ix != npio2_hw[n - 1]) {
            y[0] = r - w;                        /* quick check: no cancellation */
        } else {
            j = ix >> 20;
            y[0] = r - w;
            i = j - ((fd_hi(y[0]) >> 20) & 0x7ff);
            if (i > 16) {                        /* 2nd iteration, good to 118 bits */
                t = r;
                w = fn * pio2_2;
                r = t - w;
                w = fn * pio2_2t - ((t - r) - w);
                y[0] = r - w;
                i = j - ((fd_hi(y[0]) >> 20) & 0x7ff);
                if (i > 49) {                    /* 3rd iteration, 151 bits */
                    t = r;
                    w = fn * pio2_3;
                    r = t - w;
                    w = fn * pio2_3t - ((t - r) - w);
                    y[0] = r - w;
                }
            }
        }
        y[1] = (r - y[0]) - w;
        if (hx < 0) {
            y[0] = -y[0];
            y[1] = -y[1];
            return -n;
        }
        return n;
    }
    /* all other (large) arguments */
    if (ix >= 0x7ff00000) {                      /* Inf or NaN */
        y[0] = y[1] = x - x;
        return 0;
    }
    /* z = scalbn(|x|, ilogb(x) - 23) */
    e0 = (ix >> 20) - 1046;                      /* e0 = ilogb(z) - 23 */
    z = fd_make(ix - e0 * 0x100000, fd_lo(x));
    for (i = 0; i < 2; i++) {
        tx[i] = (double)((int32_t)(z));
        z = (z - tx[i]) * two24;
    }
    tx[2] = z;
    nx = 3;
    while (tx[nx - 1] == 0.0)
        nx--;                                    /* skip zero terms */
    n = k_rem_pio2(tx, y, e0, nx);
    if (hx < 0) {
        y[0] = -y[0];
        y[1] = -y[1];
        return -n;
    }
    return n;
}

/* ---- sin, cos, tan --------------------------------------------------- */

double mrt_fd_sin(double x)
{
    double y[2];
    int32_t n, ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb)
        return k_sin(x, 0.0, 0);
    if (ix >= 0x7ff00000)
        return x - x;                            /* NaN */
    n = rem_pio2(x, y);
    switch (n & 3) {
    case 0:
        return k_sin(y[0], y[1], 1);
    case 1:
        return k_cos(y[0], y[1]);
    case 2:
        return -k_sin(y[0], y[1], 1);
    default:
        return -k_cos(y[0], y[1]);
    }
}

double mrt_fd_cos(double x)
{
    double y[2];
    int32_t n, ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb)
        return k_cos(x, 0.0);
    if (ix >= 0x7ff00000)
        return x - x;                            /* NaN */
    n = rem_pio2(x, y);
    switch (n & 3) {
    case 0:
        return k_cos(y[0], y[1]);
    case 1:
        return -k_sin(y[0], y[1], 1);
    case 2:
        return -k_cos(y[0], y[1]);
    default:
        return k_sin(y[0], y[1], 1);
    }
}

/* sin(pi r) and cos(pi r) for |r| <= 1/4: the product pi r is carried
   as a double-double (Dekker's exact product with pi's tail), so the
   kernels see the argument to about 2^-100 and the rounding of pi r adds
   no error (sinpi, cospi) */
void mrt_fd_sincospi(double r, double *s, double *c)
{
    static const double pih = 3.141592653589793116, pil = 1.2246467991473532072e-16;
    static const double ph = 3.1415926814079285, pl = -2.781813535079891e-08;   /* pih = ph + pl, Veltkamp's split */
    double t = 134217729.0 * r, rh = t - (t - r), rl = r - rh;
    double p = r * pih;
    double e = (((rh * ph - p) + rh * pl + rl * ph) + rl * pl) + r * pil;
    double hi = p + e, lo = e - (hi - p);
    *s = k_sin(hi, lo, 1);
    *c = k_cos(hi, lo);
}

void mrt_fd_sincos(double x, double *s, double *c)
{
    double y[2];
    int32_t n, ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb) {
        *s = k_sin(x, 0.0, 0);
        *c = k_cos(x, 0.0);
        return;
    }
    if (ix >= 0x7ff00000) {
        *s = *c = x - x;                         /* NaN */
        return;
    }
    n = rem_pio2(x, y);
    switch (n & 3) {
    case 0:
        *s = k_sin(y[0], y[1], 1);
        *c = k_cos(y[0], y[1]);
        break;
    case 1:
        *s = k_cos(y[0], y[1]);
        *c = -k_sin(y[0], y[1], 1);
        break;
    case 2:
        *s = -k_sin(y[0], y[1], 1);
        *c = -k_cos(y[0], y[1]);
        break;
    default:
        *s = -k_cos(y[0], y[1]);
        *c = k_sin(y[0], y[1], 1);
        break;
    }
}

double mrt_fd_tan(double x)
{
    double y[2];
    int32_t n, ix;

    ix = fd_hi(x) & 0x7fffffff;
    if (ix <= 0x3fe921fb)
        return k_tan(x, 0.0, 1);
    if (ix >= 0x7ff00000)
        return x - x;                            /* NaN */
    n = rem_pio2(x, y);
    return k_tan(y[0], y[1], 1 - ((n & 1) << 1));    /* 1: n even, -1: n odd */
}

/* ---- asin, acos ------------------------------------------------------ */

static const double pio2_hi = 1.57079632679489655800e+00, pio2_lo = 6.12323399573676603587e-17,
                    pio4_hi = 7.85398163397448278999e-01, fd_pi = 3.14159265358979311600e+00;
static const double pS0 = 1.66666666666666657415e-01, pS1 = -3.25565818622400915405e-01,
                    pS2 = 2.01212532134862925881e-01, pS3 = -4.00555345006794114027e-02,
                    pS4 = 7.91534994289814532176e-04, pS5 = 3.47933107596021167570e-05,
                    qS1 = -2.40339491173441421878e+00, qS2 = 2.02094576023350569471e+00,
                    qS3 = -6.88283971605453293030e-01, qS4 = 7.70381505559019352791e-02;

double mrt_fd_asin(double x)
{
    double t, w, p, q, c, r, s;
    int32_t hx, ix;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {                      /* |x| >= 1 */
        if (((uint32_t)(ix - 0x3ff00000) | fd_lo(x)) == 0)
            return x * pio2_hi + x * pio2_lo;    /* asin(+-1) = +-pi/2 */
        return NAN;                              /* asin(|x| > 1) is NaN */
    }
    if (ix < 0x3fe00000) {                       /* |x| < 0.5 */
        if (ix < 0x3e400000)                     /* |x| < 2^-27 */
            return x;
        t = x * x;
        p = t * (pS0 + t * (pS1 + t * (pS2 + t * (pS3 + t * (pS4 + t * pS5)))));
        q = 1.0 + t * (qS1 + t * (qS2 + t * (qS3 + t * qS4)));
        w = p / q;
        return x + x * w;
    }
    /* 1 > |x| >= 0.5 */
    w = 1.0 - fabs(x);
    t = w * 0.5;
    p = t * (pS0 + t * (pS1 + t * (pS2 + t * (pS3 + t * (pS4 + t * pS5)))));
    q = 1.0 + t * (qS1 + t * (qS2 + t * (qS3 + t * qS4)));
    s = sqrt(t);
    if (ix >= 0x3FEF3333) {                      /* |x| > 0.975 */
        w = p / q;
        t = pio2_hi - (2.0 * (s + s * w) - pio2_lo);
    } else {
        w = fd_zlo(s);
        c = (t - w * w) / (s + w);
        r = p / q;
        p = 2.0 * s * r - (pio2_lo - 2.0 * c);
        q = pio4_hi - 2.0 * w;
        t = pio4_hi - (p - q);
    }
    return hx > 0 ? t : -t;
}

double mrt_fd_acos(double x)
{
    double z, p, q, r, w, s, c, df;
    int32_t hx, ix;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix >= 0x3ff00000) {                      /* |x| >= 1 */
        if (((uint32_t)(ix - 0x3ff00000) | fd_lo(x)) == 0) {   /* |x| == 1 */
            if (hx > 0)
                return 0.0;                      /* acos(1) = 0 */
            return fd_pi + 2.0 * pio2_lo;        /* acos(-1) = pi */
        }
        return NAN;                              /* acos(|x| > 1) is NaN */
    }
    if (ix < 0x3fe00000) {                       /* |x| < 0.5 */
        if (ix <= 0x3c600000)
            return pio2_hi + pio2_lo;            /* |x| < 2^-57 */
        z = x * x;
        p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))));
        q = 1.0 + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)));
        r = p / q;
        return pio2_hi - (x - (pio2_lo - x * r));
    }
    if (hx < 0) {                                /* x < -0.5 */
        z = (1.0 + x) * 0.5;
        p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))));
        q = 1.0 + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)));
        s = sqrt(z);
        r = p / q;
        w = r * s - pio2_lo;
        return fd_pi - 2.0 * (s + w);
    }
    /* x > 0.5 */
    z = (1.0 - x) * 0.5;
    s = sqrt(z);
    df = fd_zlo(s);
    c = (z - df * df) / (s + df);
    p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))));
    q = 1.0 + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)));
    r = p / q;
    w = r * s + c;
    return 2.0 * (df + w);
}

/* ---- atan, atan2 ----------------------------------------------------- */

static const double atanhi[4] = {4.63647609000806093515e-01, 7.85398163397448278999e-01,
                                 9.82793723247329054082e-01, 1.57079632679489655800e+00};
static const double atanlo[4] = {2.26987774529616870924e-17, 3.06161699786838301793e-17,
                                 1.39033110312309984516e-17, 6.12323399573676603587e-17};
static const double aT[11] = {
    3.33333333333329318027e-01, -1.99999999998764832476e-01, 1.42857142725034663711e-01,
    -1.11111104054623557880e-01, 9.09088713343650656196e-02, -7.69187620504482999495e-02,
    6.66107313738753120669e-02, -5.83357013379057348645e-02, 4.97687799461593236017e-02,
    -3.65315727442169155270e-02, 1.62858201153657823623e-02};

double mrt_fd_atan(double x)
{
    double w, s1, s2, z;
    int32_t ix, hx, id;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix >= 0x44100000) {                      /* |x| >= 2^66 */
        if (ix > 0x7ff00000 || (ix == 0x7ff00000 && (fd_lo(x) != 0)))
            return x + x;                        /* NaN */
        if (hx > 0)
            return atanhi[3] + atanlo[3];
        return -atanhi[3] - atanlo[3];
    }
    if (ix < 0x3fdc0000) {                       /* |x| < 0.4375 */
        if (ix < 0x3e200000)                     /* |x| < 2^-29 */
            return x;
        id = -1;
    } else {
        x = fabs(x);
        if (ix < 0x3ff30000) {                   /* |x| < 1.1875 */
            if (ix < 0x3fe60000) {               /* 7/16 <= |x| < 11/16 */
                id = 0;
                x = (2.0 * x - 1.0) / (2.0 + x);
            } else {                             /* 11/16 <= |x| < 19/16 */
                id = 1;
                x = (x - 1.0) / (x + 1.0);
            }
        } else {
            if (ix < 0x40038000) {               /* |x| < 2.4375 */
                id = 2;
                x = (x - 1.5) / (1.0 + 1.5 * x);
            } else {                             /* 2.4375 <= |x| < 2^66 */
                id = 3;
                x = -1.0 / x;
            }
        }
    }
    /* end of argument reduction */
    z = x * x;
    w = z * z;
    /* the sum of aT[i] z^(i+1), i = 0..10, as odd and even polynomials */
    s1 = z * (aT[0] + w * (aT[2] + w * (aT[4] + w * (aT[6] + w * (aT[8] + w * aT[10])))));
    s2 = w * (aT[1] + w * (aT[3] + w * (aT[5] + w * (aT[7] + w * aT[9]))));
    if (id < 0)
        return x - x * (s1 + s2);
    z = atanhi[id] - ((x * (s1 + s2) - atanlo[id]) - x);
    return hx < 0 ? -z : z;
}

double mrt_fd_atan2(double y, double x)
{
    static const double pi_o_4 = 7.8539816339744827900E-01, pi_o_2 = 1.5707963267948965580E+00,
                        pi_lo = 1.2246467991473531772E-16;
    double z;
    int32_t k, m, hx, hy, ix, iy;
    uint32_t lx, ly;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    lx = fd_lo(x);
    hy = fd_hi(y);
    iy = hy & 0x7fffffff;
    ly = fd_lo(y);
    if (x != x || y != y)                        /* x or y is NaN */
        return x + y;
    if (((uint32_t)(hx - 0x3ff00000) | lx) == 0)
        return mrt_fd_atan(y);                   /* x = 1.0 */
    m = ((hy >> 31) & 1) | ((hx >> 30) & 2);     /* 2*sign(x) + sign(y) */

    /* y = 0 */
    if (((uint32_t)iy | ly) == 0) {
        switch (m) {
        case 0:
        case 1:
            return y;                            /* atan(+-0, +anything) = +-0 */
        case 2:
            return fd_pi;                        /* atan(+0, -anything) = pi */
        default:
            return -fd_pi;                       /* atan(-0, -anything) = -pi */
        }
    }
    /* x = 0 */
    if (((uint32_t)ix | lx) == 0)
        return hy < 0 ? -pi_o_2 : pi_o_2;

    /* x is Inf */
    if (ix == 0x7ff00000) {
        if (iy == 0x7ff00000) {
            switch (m) {
            case 0:
                return pi_o_4;                   /* atan(+Inf, +Inf) */
            case 1:
                return -pi_o_4;                  /* atan(-Inf, +Inf) */
            case 2:
                return 3.0 * pi_o_4;             /* atan(+Inf, -Inf) */
            default:
                return -3.0 * pi_o_4;            /* atan(-Inf, -Inf) */
            }
        }
        switch (m) {
        case 0:
            return 0.0;                          /* atan(+..., +Inf) */
        case 1:
            return -0.0;                         /* atan(-..., +Inf) */
        case 2:
            return fd_pi;                        /* atan(+..., -Inf) */
        default:
            return -fd_pi;                       /* atan(-..., -Inf) */
        }
    }
    /* y is Inf */
    if (iy == 0x7ff00000)
        return hy < 0 ? -pi_o_2 : pi_o_2;

    /* y/x */
    k = (iy - ix) >> 20;
    if (k > 60)
        z = pi_o_2 + 0.5 * pi_lo;                /* |y/x| > 2^60 */
    else if (hx < 0 && k < -60)
        z = 0.0;                                 /* |y|/x < -2^60 */
    else
        z = mrt_fd_atan(fabs(y / x));            /* safe to do y/x */
    switch (m) {
    case 0:
        return z;                                /* atan(+, +) */
    case 1:
        return -z;                               /* atan(-, +) */
    case 2:
        return fd_pi - (z - pi_lo);              /* atan(+, -) */
    default:
        return (z - pi_lo) - fd_pi;              /* atan(-, -) */
    }
}

/* ---- sinh, cosh, tanh ------------------------------------------------ */

double mrt_fd_sinh(double x)
{
    static const double shuge = 1.0e307;
    double t, w, h;
    int32_t ix, jx;
    uint32_t lx;

    jx = fd_hi(x);
    ix = jx & 0x7fffffff;

    if (ix >= 0x7ff00000)
        return x + x;                            /* Inf or NaN */

    h = 0.5;
    if (jx < 0)
        h = -h;
    /* |x| in [0, 22]: sign(x)*0.5*(E + E/(E + 1)) */
    if (ix < 0x40360000) {                       /* |x| < 22 */
        if (ix < 0x3e300000)                     /* |x| < 2^-28 */
            return x;
        t = mrt_fd_expm1(fabs(x));
        if (ix < 0x3ff00000)
            return h * (2.0 * t - t * t / (t + 1.0));
        return h * (t + t / (t + 1.0));
    }

    /* |x| in [22, log(maxdouble)]: 0.5*exp(|x|) */
    if (ix < 0x40862E42)
        return h * mrt_fd_exp(fabs(x));

    /* |x| in [log(maxdouble), overflow threshold] */
    lx = fd_lo(x);
    if (ix < 0x408633CE || (ix == 0x408633ce && lx <= 0x8fb9f87du)) {
        w = mrt_fd_exp(0.5 * fabs(x));
        t = h * w;
        return t * w;
    }

    /* |x| > overflow threshold: overflow */
    return x * shuge;
}

double mrt_fd_cosh(double x)
{
    double t, w;
    int32_t ix;
    uint32_t lx;

    ix = fd_hi(x) & 0x7fffffff;

    if (ix >= 0x7ff00000)
        return x * x;                            /* Inf or NaN */

    /* |x| in [0, 0.5 ln2]: 1 + expm1(|x|)^2/(2 exp(|x|)) */
    if (ix < 0x3fd62e43) {
        t = mrt_fd_expm1(fabs(x));
        w = 1.0 + t;
        if (ix < 0x3c800000)
            return w;                            /* cosh(tiny) = 1 */
        return 1.0 + (t * t) / (w + w);
    }

    /* |x| in [0.5 ln2, 22]: (exp(|x|) + 1/exp(|x|))/2 */
    if (ix < 0x40360000) {
        t = mrt_fd_exp(fabs(x));
        return 0.5 * t + 0.5 / t;
    }

    /* |x| in [22, log(maxdouble)]: 0.5*exp(|x|) */
    if (ix < 0x40862E42)
        return 0.5 * mrt_fd_exp(fabs(x));

    /* |x| in [log(maxdouble), overflow threshold] */
    lx = fd_lo(x);
    if (ix < 0x408633CE || (ix == 0x408633ce && lx <= 0x8fb9f87du)) {
        w = mrt_fd_exp(0.5 * fabs(x));
        t = 0.5 * w;
        return t * w;
    }

    /* |x| > overflow threshold: overflow */
    return fd_huge * fd_huge;
}

double mrt_fd_tanh(double x)
{
    double t, z;
    int32_t jx, ix;

    jx = fd_hi(x);
    ix = jx & 0x7fffffff;

    if (ix >= 0x7ff00000) {                      /* Inf or NaN */
        if (jx >= 0)
            return 1.0 / x + 1.0;                /* tanh(+Inf) = 1 */
        return 1.0 / x - 1.0;                    /* tanh(-Inf) = -1, NaN */
    }

    if (ix < 0x40360000) {                       /* |x| < 22 */
        if (ix < 0x3c800000)                     /* |x| < 2^-55 */
            return x * (1.0 + x);
        if (ix >= 0x3ff00000) {                  /* |x| >= 1 */
            t = mrt_fd_expm1(2.0 * fabs(x));
            z = 1.0 - 2.0 / (t + 2.0);
        } else {
            t = mrt_fd_expm1(-2.0 * fabs(x));
            z = -t / (t + 2.0);
        }
    } else {                                     /* |x| >= 22: +-1 */
        z = 1.0 - fd_tiny;
    }
    return jx >= 0 ? z : -z;
}

/* ---- asinh, acosh, atanh --------------------------------------------- */

double mrt_fd_asinh(double x)
{
    double t, w;
    int32_t hx, ix;

    hx = fd_hi(x);
    ix = hx & 0x7fffffff;
    if (ix >= 0x7ff00000)
        return x + x;                            /* Inf or NaN */
    if (ix < 0x3e300000)                         /* |x| < 2^-28 */
        return x;
    if (ix > 0x41b00000) {                       /* |x| > 2^28 */
        w = mrt_fd_log(fabs(x)) + lg2;
    } else if (ix > 0x40000000) {                /* 2^28 > |x| > 2.0 */
        t = fabs(x);
        w = mrt_fd_log(2.0 * t + 1.0 / (sqrt(x * x + 1.0) + t));
    } else {                                     /* 2.0 > |x| > 2^-28 */
        t = x * x;
        w = mrt_fd_log1p(fabs(x) + t / (1.0 + sqrt(1.0 + t)));
    }
    return hx > 0 ? w : -w;
}

double mrt_fd_acosh(double x)
{
    double t;
    int32_t hx;

    hx = fd_hi(x);
    if (hx < 0x3ff00000)                         /* x < 1 */
        return NAN;
    if (hx >= 0x41b00000) {                      /* x > 2^28 */
        if (hx >= 0x7ff00000)
            return x + x;                        /* Inf or NaN */
        return mrt_fd_log(x) + lg2;              /* acosh(huge) = log(2x) */
    }
    if (((uint32_t)(hx - 0x3ff00000) | fd_lo(x)) == 0)
        return 0.0;                              /* acosh(1) = 0 */
    if (hx > 0x40000000) {                       /* 2^28 > x > 2 */
        t = x * x;
        return mrt_fd_log(2.0 * x - 1.0 / (x + sqrt(t - 1.0)));
    }
    t = x - 1.0;                                 /* 1 < x < 2 */
    return mrt_fd_log1p(t + sqrt(2.0 * t + t * t));
}

double mrt_fd_atanh(double x)
{
    double t;
    int32_t hx, ix;
    uint32_t lx;

    hx = fd_hi(x);
    lx = fd_lo(x);
    ix = hx & 0x7fffffff;
    if (x != x)
        return x + x;                            /* NaN */
    if (ix > 0x3ff00000 || (ix == 0x3ff00000 && lx != 0))
        return NAN;                              /* |x| > 1 */
    if (ix == 0x3ff00000)
        return hx < 0 ? -fd_inf() : fd_inf();    /* atanh(+-1) = +-Inf */
    if (ix < 0x3e300000)
        return x;                                /* |x| < 2^-28 */
    x = fabs(x);
    if (ix < 0x3fe00000) {                       /* |x| < 0.5 */
        t = x + x;
        t = 0.5 * mrt_fd_log1p(t + t * x / (1.0 - x));
    } else {
        t = 0.5 * mrt_fd_log1p((x + x) / (1.0 - x));
    }
    return hx >= 0 ? t : -t;
}

/* ---- hypot ----------------------------------------------------------- */

double mrt_fd_hypot(double x, double y)
{
    double a, b, t1, t2, y1, y2, w;
    int32_t j, k, ha, hb;

    ha = fd_hi(x) & 0x7fffffff;
    hb = fd_hi(y) & 0x7fffffff;
    if (hb > ha) {
        a = y;
        b = x;
        j = ha;
        ha = hb;
        hb = j;
    } else {
        a = x;
        b = y;
    }
    a = fd_sethi(a, ha);                         /* a <- |a| */
    b = fd_sethi(b, hb);                         /* b <- |b| */
    if ((ha - hb) > 0x3c00000)
        return a + b;                            /* x/y > 2^60 */
    k = 0;
    if (ha > 0x5f300000) {                       /* a > 2^500 */
        if (ha >= 0x7ff00000) {                  /* Inf or NaN */
            w = a + b;
            if (((uint32_t)(ha & 0xfffff) | fd_lo(a)) == 0)
                w = a;
            if (((uint32_t)(hb ^ 0x7ff00000) | fd_lo(b)) == 0)
                w = b;
            return w;
        }
        /* scale a and b by 2^-600 */
        ha -= 0x25800000;
        hb -= 0x25800000;
        k += 600;
        a = fd_sethi(a, ha);
        b = fd_sethi(b, hb);
    }
    if (hb < 0x20b00000) {                       /* b < 2^-500 */
        if (hb <= 0x000fffff) {                  /* subnormal b or 0 */
            if (((uint32_t)hb | fd_lo(b)) == 0)
                return a;
            t1 = fd_make(0x7fd00000, 0);         /* 2^1022 */
            b *= t1;
            a *= t1;
            k -= 1022;
        } else {                                 /* scale a and b by 2^600 */
            ha += 0x25800000;
            hb += 0x25800000;
            k -= 600;
            a = fd_sethi(a, ha);
            b = fd_sethi(b, hb);
        }
    }
    /* medium size a and b */
    w = a - b;
    if (w > b) {
        t1 = fd_make(ha, 0);
        t2 = a - t1;
        w = sqrt(t1 * t1 - (b * (-b) - t2 * (a + t1)));
    } else {
        a = a + a;
        y1 = fd_make(hb, 0);
        y2 = b - y1;
        t1 = fd_make(ha + 0x00100000, 0);
        t2 = a - t1;
        w = sqrt(t1 * y1 - (w * (-w) - (t1 * y2 + t2 * b)));
    }
    if (k != 0) {
        t1 = fd_make(0x3ff00000 + k * 0x100000, 0);
        return t1 * w;
    }
    return w;
}
