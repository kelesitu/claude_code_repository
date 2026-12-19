/*
 * mrt_elem.c - element-wise functions: one-input math (abs, sqrt, sin,
 * ...), two-input arithmetic and relational operators with implicit
 * expansion (plus, times, power, eq, and, ...), complex(), nthroot, gcd,
 * lcm.
 *
 * Class rules (measured, ref_temel): double/logical/char inputs give
 * double results for arithmetic; most transcendental functions reject
 * logical and char (MATLAB:UndefinedFunction); comparisons and logical
 * operators give logical. Complex results whose imaginary parts are all
 * zero become real (MATLAB's clean-up of computed results).
 */
#include "mrt_internal.h"
#include "mrt_gen.h"

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- helpers ---------------------------------------------------------- */
static int undefined_for(mrt_ctx *c, const char *fname, const mrt_val *x)
{
    return mrt_error(c, "MATLAB:UndefinedFunction",
                     "Undefined function '%s' for input arguments of type '%s'.", fname,
                     mrt_class_name(x));
}

static int is_numlike(const mrt_val *x)
{
    return x->cls == MRT_DOUBLE || x->cls == MRT_LOGICAL || x->cls == MRT_CHAR;
}

/* ---- one-input functions ---------------------------------------------- */
enum {
    U_ABS, U_SIGN, U_SQRT, U_REALSQRT, U_EXP, U_EXPM1, U_LOG, U_LOG1P, U_LOG2, U_LOG10,
    U_REALLOG, U_POW2, U_NEXTPOW2, U_SIN, U_COS, U_TAN, U_SEC, U_CSC, U_COT, U_ASIN,
    U_ACOS, U_ATAN, U_SINH, U_COSH, U_TANH, U_ASINH, U_ACOSH, U_ATANH, U_SIND, U_COSD,
    U_TAND, U_ASIND, U_ACOSD, U_ATAND, U_DEG2RAD, U_RAD2DEG, U_REAL, U_IMAG, U_CONJ,
    U_ANGLE, U_ROUND, U_FIX, U_FLOOR, U_CEIL, U_GAMMA, U_UMINUS, U_UPLUS, U_SINPI, U_COSPI
};

typedef struct {
    const char *name;
    int numlike;     /* logical/char accepted */
} uinfo;

static const uinfo UINFO[] = {
    { "abs", 1 }, { "sign", 1 }, { "sqrt", 0 }, { "realsqrt", 0 }, { "exp", 0 },
    { "expm1", 0 }, { "log", 0 }, { "log1p", 0 }, { "log2", 0 }, { "log10", 0 },
    { "reallog", 0 }, { "pow2", 0 }, { "nextpow2", 1 }, { "sin", 0 }, { "cos", 0 },
    { "tan", 0 }, { "sec", 0 }, { "csc", 0 }, { "cot", 0 }, { "asin", 0 },
    { "acos", 0 }, { "atan", 0 }, { "sinh", 0 }, { "cosh", 0 }, { "tanh", 0 },
    { "asinh", 0 }, { "acosh", 0 }, { "atanh", 0 }, { "sind", 0 }, { "cosd", 0 },
    { "tand", 0 }, { "asind", 0 }, { "acosd", 0 }, { "atand", 0 }, { "deg2rad", 0 },
    { "rad2deg", 0 }, { "real", 1 }, { "imag", 1 }, { "conj", 0 }, { "angle", 1 },
    { "round", 1 }, { "fix", 1 }, { "floor", 1 }, { "ceil", 1 }, { "gamma", 0 },
    { "uminus", 1 }, { "uplus", 1 }, { "sinpi", 0 }, { "cospi", 0 }
};

/* sin/cos of pi*x with exact results at multiples of 1/2 */
static double sinpix_r(double x, int cosine)
{
    double n, r, y, s, co;
    int m;
    if (!isfinite(x)) {
        return NAN;
    }
    y = fmod(x, 2.0);
    n = floor(2.0 * y + 0.5);
    r = y - 0.5 * n;             /* exact, |r| <= 1/4 */
    m = (int)fmod(fmod(n, 4.0) + 4.0 + (cosine ? 1.0 : 0.0), 4.0);
    if (r == 0.0 && (m == 0 || m == 2)) {
        /* MATLAB: sinpi(-1) = -0, sinpi(1) = +0: the zero has x's sign;
           cospi's zeros are +0 */
        return cosine ? 0.0 : copysign(0.0, x);
    }
    mrt_fd_sincospi(r, &s, &co);
    switch (m) {
    case 0: return s;
    case 1: return co;
    case 2: return -s;
    default: return -co;
    }
}

/* sin/cos of x degrees with exact results at multiples of 90 */
static double sind_r(double x)
{
    double n, r;
    int m;
    if (!isfinite(x)) {
        return NAN;
    }
    x = fmod(x, 360.0);
    n = floor(x / 90.0 + 0.5);
    r = (x - 90.0 * n) * (M_PI / 180.0);
    m = (int)fmod(fmod(n, 4.0) + 4.0, 4.0);
    switch (m) {
    case 0: return r == 0.0 ? copysign(0.0, x) : mrt_fd_sin(r);
    case 1: return mrt_fd_cos(r);
    case 2: return r == 0.0 ? copysign(0.0, x) : -mrt_fd_sin(r);   /* MATLAB: sind(-540) = -0 */
    default: return -mrt_fd_cos(r);
    }
}

static double cosd_r(double x)
{
    double n, r;
    int m;
    if (!isfinite(x)) {
        return NAN;
    }
    x = fmod(x, 360.0);
    n = floor(x / 90.0 + 0.5);
    r = (x - 90.0 * n) * (M_PI / 180.0);
    m = (int)fmod(fmod(n, 4.0) + 4.0, 4.0);
    switch (m) {
    case 0: return mrt_fd_cos(r);
    case 1: return r == 0.0 ? 0.0 : -mrt_fd_sin(r);
    case 2: return -mrt_fd_cos(r);
    default: return r == 0.0 ? 0.0 : mrt_fd_sin(r);
    }
}

static double tand_r(double x)
{
    double s, co;
    if (!isfinite(x)) {
        return NAN;
    }
    s = sind_r(x);
    co = cosd_r(x);
    if (co == 0.0) {
        return s > 0 ? INFINITY : -INFINITY;
    }
    return s / co;
}

static double sinpi_r(double t);

/* gamma(x): W. J. Cody's algorithm (specfun, the one MATLAB documents),
   with the reflection for x <= 0 using sin(pi*t) on the exact reduced
   argument. Bit-identical to MATLAB R2019b on the measured inputs. */
static double gamma1(double x)
{
    static const double P[8] = {
        -1.71618513886549492533811e+0, 2.47656508055759199108314e+1,
        -3.79804256470945635097577e+2, 6.29331155312818442661052e+2,
        8.66966202790413211295064e+2, -3.14512729688483675254357e+4,
        -3.61444134186911729807069e+4, 6.64561438202405440627855e+4 };
    static const double Q[8] = {
        -3.08402300119738975254353e+1, 3.15350626979604161529144e+2,
        -1.01515636749021914166146e+3, -3.10777167157231109440444e+3,
        2.25381184209801510330112e+4, 4.75584627752788110767815e+3,
        -1.34659959864969306392456e+5, -1.15132259675553483497211e+5 };
    static const double C[7] = {
        -1.910444077728e-03, 8.4171387781295e-04, -5.952379913043012e-04,
        7.93650793500350248e-04, -2.777777777777681622553e-03,
        8.333333333333333331554247e-02, 5.7083835261e-03 };
    const double lnsqrt2pi = 0.9189385332046727417803297, xbig = 171.624;
    double y = x, res, fact = 1.0, z, y1;
    int parity = 0, i, n = 0;
    if (isnan(x)) {
        return x;
    }
    if (isinf(x)) {
        return INFINITY;          /* MATLAB: gamma(-Inf) is Inf */
    }
    if (y <= 0.0) {
        y = -x;
        y1 = trunc(y);
        res = y - y1;
        if (res == 0.0) {
            return INFINITY;      /* poles, and gamma(-0) */
        }
        if (y1 != trunc(y1 * 0.5) * 2.0) {
            parity = 1;
        }
        fact = -M_PI / sinpi_r(res);
        y = y + 1.0;
    }
    if (y < DBL_EPSILON) {
        if (y >= DBL_MIN) {
            res = 1.0 / y;
        } else {
            return INFINITY;
        }
    } else if (y < 12.0) {
        double xnum = 0.0, xden = 1.0;
        y1 = y;
        if (y < 1.0) {
            z = y;
            y = y + 1.0;
        } else {
            n = (int)y - 1;
            y = y - (double)n;
            z = y - 1.0;
        }
        for (i = 0; i < 8; i++) {
            xnum = (xnum + P[i]) * z;
            xden = xden * z + Q[i];
        }
        res = xnum / xden + 1.0;
        if (y1 < y) {
            res = res / y1;
        } else if (y1 > y) {
            for (i = 0; i < n; i++) {
                res = res * y;
                y = y + 1.0;
            }
        }
    } else if (y <= xbig) {
        double ysq = y * y, sum = C[6];
        for (i = 0; i < 6; i++) {
            sum = sum / ysq + C[i];
        }
        sum = sum / y - y + lnsqrt2pi;
        sum = sum + (y - 0.5) * mrt_fd_log(y);
        res = mrt_fd_exp(sum);
    } else {
        return INFINITY;
    }
    if (parity) {
        res = -res;
    }
    if (fact != 1.0) {
        res = fact / res;
    }
    return res;
}

static double nextpow2_r(double x)
{
    int e;
    double f;
    x = fabs(x);
    if (x == 0.0) {
        return 0.0;
    }
    if (!isfinite(x)) {
        return x;
    }
    f = frexp(x, &e);
    if (f == 0.5) {
        e--;
    }
    return (double)e;
}

static double sign_r(double x)
{
    if (x > 0.0) {
        return 1.0;
    }
    if (x < 0.0) {
        return -1.0;
    }
    return x == 0.0 ? 0.0 : x;   /* 0 (also for -0) and NaN */
}

/* log2(x), x > 0, as MATLAB rounds it (measured): with [f, e] = log2(x),
   log(f)/log(2) + e, and log(x)/log(2) for x in [1, 2) */
static double log2_r(double x)
{
    int e;
    double t;
    if (x == 0.0) {
        return -INFINITY;
    }
    if (!isfinite(x)) {
        return mrt_fd_log(x);    /* Inf, NaN */
    }
    /* MATLAB: x = t 2^e, log(t)/log(2) + e; a power of 2 exactly, and
       log(x)/log(2) on [1, 1.5) */
    t = frexp(x, &e);
    if (t == 0.5) {
        return (double)e - 1.0;
    }
    if (e == 1 && t < 0.75) {
        return mrt_fd_log(2.0 * t) / M_LN2;
    }
    return mrt_fd_log(t) / M_LN2 + (double)e;
}
double mrt__log2(double x)
{
    return log2_r(x);
}

/* real function value; *cx set when the result leaves the real line
   (then *zr is the complex value) */
static double ureal(int op, double x, int *cx, mrt_z *zr)
{
    *cx = 0;
    switch (op) {
    case U_ABS: return fabs(x);
    case U_SIGN: return sign_r(x);
    case U_SQRT:
        if (x < 0.0) {
            *cx = 1;
            *zr = mrt_z_make(0.0, sqrt(-x));
            return 0.0;
        }
        return x == 0.0 ? 0.0 : sqrt(x);      /* sqrt(-0) is +0 in MATLAB */
    case U_REALSQRT: return x == 0.0 ? 0.0 : sqrt(x);
    case U_EXP: return mrt_fd_exp(x);
    case U_EXPM1: return mrt_fd_expm1(x);
    case U_LOG:
    case U_LOG2:
    case U_LOG10:
        if (x < 0.0) {
            double l = mrt_fd_log(-x);
            *cx = 1;
            if (op == U_LOG) {
                *zr = mrt_z_make(l, M_PI);
            } else if (op == U_LOG2) {
                *zr = mrt_z_make(log2_r(-x), M_PI / M_LN2);
            } else {
                *zr = mrt_z_make(mrt_fd_log10(-x), M_PI / M_LN10);
            }
            return 0.0;
        }
        return op == U_LOG ? mrt_fd_log(x) : (op == U_LOG2 ? log2_r(x) : mrt_fd_log10(x));
    case U_LOG1P:
        if (x < -1.0) {
            *cx = 1;
            *zr = mrt_z_make(mrt_fd_log(-(1.0 + x)), M_PI);
            return 0.0;
        }
        return mrt_fd_log1p(x);
    case U_REALLOG: return mrt_fd_log(x);
    case U_POW2: return mrt_fd_pow(2.0, x);
    case U_NEXTPOW2: return nextpow2_r(x);
    case U_SIN: return mrt_fd_sin(x);
    case U_COS: return mrt_fd_cos(x);
    case U_TAN: return mrt_fd_tan(x);
    case U_SEC: return 1.0 / mrt_fd_cos(x);
    case U_CSC: return 1.0 / mrt_fd_sin(x);
    case U_COT: return 1.0 / mrt_fd_tan(x);
    case U_ASIN:
    case U_ASIND:
    case U_ACOS:
    case U_ACOSD:
        if (fabs(x) > 1.0) {
            /* MATLAB (measured, Kahan's complex asin on the cut): asin(x) =
               sign(x)*pi/2 - i*sign(x)*asinh(sqrt(|x|-1)*sqrt(|x|+1)) for
               |x| > 1; acos = pi/2 - asin */
            double a = fabs(x), s = x > 0 ? 1.0 : -1.0;
            double h = mrt_fd_asinh(sqrt(a - 1.0) * sqrt(a + 1.0));
            mrt_z w = mrt_z_make(s * (M_PI / 2.0), -s * h);
            if (op == U_ACOS || op == U_ACOSD) {
                w = mrt_z_make(M_PI / 2.0 - w.re, -w.im);
            }
            if (op == U_ASIND || op == U_ACOSD) {
                w.re *= 180.0 / M_PI;
                w.im *= 180.0 / M_PI;
            }
            *cx = 1;
            *zr = w;
            return 0.0;
        }
        if (op == U_ASIN) {
            return mrt_fd_asin(x);
        }
        if (op == U_ACOS) {
            return mrt_fd_acos(x);
        }
        return (op == U_ASIND ? mrt_fd_asin(x) : mrt_fd_acos(x)) * (180.0 / M_PI);
    case U_ATAN: return mrt_fd_atan(x);
    case U_SINH: return mrt_fd_sinh(x);
    case U_COSH: return mrt_fd_cosh(x);
    case U_TANH: return mrt_fd_tanh(x);
    case U_ASINH: return mrt_fd_asinh(x);
    case U_ACOSH:
        if (x < 1.0) {
            /* MATLAB (measured): Kahan's complex acosh on the cut,
               asinh(Re(conj(sqrt(x-1))*sqrt(x+1))) +
               2i*atan2(Im(sqrt(x-1)), Re(sqrt(x+1))) */
            *cx = 1;
            if (x >= -1.0) {
                *zr = mrt_z_make(0.0, 2.0 * mrt_fd_atan2(sqrt(1.0 - x), sqrt(1.0 + x)));
            } else {
                *zr = mrt_z_make(mrt_fd_asinh(sqrt(1.0 - x) * sqrt(-1.0 - x)), M_PI);
            }
            return 0.0;
        }
        return mrt_fd_acosh(x);
    case U_ATANH:
        if (fabs(x) > 1.0) {
            /* MATLAB (measured): Kahan's complex atanh, real part
               log1p(4|x|/((1-|x|)^2 + rho^2))/4 with the sign of x,
               imaginary part sign(x)*pi/2 */
            *cx = 1;
            *zr = mrt_z_atanh(mrt_z_make(x, 0.0));
            return 0.0;
        }
        return mrt_fd_atanh(x);
    case U_SIND: return sind_r(x);
    case U_SINPI: return sinpix_r(x, 0);
    case U_COSPI: return sinpix_r(x, 1);
    case U_COSD: return cosd_r(x);
    case U_TAND: return tand_r(x);
    case U_ATAND: return mrt_fd_atan(x) * (180.0 / M_PI);
    case U_DEG2RAD: return x * (M_PI / 180.0);
    case U_RAD2DEG: return x * (180.0 / M_PI);
    case U_REAL: return x;
    case U_IMAG: return 0.0;
    case U_CONJ: return x;
    case U_ANGLE: return isnan(x) ? x : (x < 0.0 ? M_PI : 0.0);
    case U_ROUND: return round(x);
    case U_FIX: return trunc(x);
    case U_FLOOR: return floor(x);
    case U_CEIL: return ceil(x);
    case U_GAMMA: return gamma1(x);
    case U_UMINUS: return -x;
    case U_UPLUS: return x;
    }
    return NAN;
}

/* complex function value; *isr set when the result is real (stored in
   the real part) */
static mrt_z ucplx(int op, mrt_z z, int *isr)
{
    const double d2r = M_PI / 180.0, r2d = 180.0 / M_PI;
    mrt_z w;
    *isr = 0;
    switch (op) {
    case U_ABS: *isr = 1; return mrt_z_make(mrt__hypot(z.re, z.im), 0.0);
    case U_SIGN: {
        double a = mrt_fd_hypot(z.re, z.im);
        if (a == 0.0) {
            return mrt_z_make(0.0, 0.0);
        }
        return mrt_z_make(z.re / a, z.im / a);
    }
    case U_SQRT: return mrt_z_sqrt(z);
    case U_EXP: return mrt_z_exp(z);
    case U_EXPM1: {
        /* exp(z) - 1 without cancellation for small |z| */
        double sh = mrt_fd_sin(0.5 * z.im);
        return mrt_z_make(mrt_fd_expm1(z.re) * mrt_fd_cos(z.im) - 2.0 * sh * sh, mrt_fd_exp(z.re) * mrt_fd_sin(z.im));
    }
    case U_LOG: return mrt_z_log(z);
    case U_LOG2:
    case U_LOG10: {
        /* log|z| / log(b) + i angle(z) / log(b), |z| halved near overflow */
        double h, k = op == U_LOG2 ? M_LN2 : M_LN10;
        if (z.im == 0.0) {
            h = fabs(z.re);
            return mrt_z_make(op == U_LOG2 ? log2_r(h) : mrt_fd_log10(h), z.re < 0.0 ? M_PI / k : 0.0);
        }
        if (fabs(z.re) > DBL_MAX / 2.0 || fabs(z.im) > DBL_MAX / 2.0) {
            h = mrt_fd_hypot(z.re / 2.0, z.im / 2.0);
            return mrt_z_make(op == U_LOG2 ? log2_r(h) + 1.0 : mrt_fd_log10(h) + 0.30102999566398120,
                              mrt_fd_atan2(z.im, z.re) / k);
        }
        h = mrt_fd_hypot(z.re, z.im);
        return mrt_z_make(op == U_LOG2 ? log2_r(h) : mrt_fd_log10(h), mrt_fd_atan2(z.im, z.re) / k);
    }
    case U_LOG1P: {
        /* MATLAB (measured): log|1+z| = log1p(x^2 + 2x + y^2)/2 when
           |x| < 1/2, otherwise log(1+z) (temel3 log1p grid: |x| <= 0.48
           takes log1p, |x| = 0.5 and beyond log(1+z), 2259 points exact) */
        if (z.im == 0.0 && z.re >= -1.0) {
            return mrt_z_make(mrt_fd_log1p(z.re), 0.0);
        }
        if (fabs(z.re) < 0.5) {
            double t = (z.re * z.re + 2.0 * z.re) + z.im * z.im;
            if (isfinite(t)) {
                return mrt_z_make(0.5 * mrt_fd_log1p(t), mrt_fd_atan2(z.im, 1.0 + z.re));
            }
        }
        return mrt_z_log(mrt_z_make(1.0 + z.re, z.im));
    }
    case U_POW2: return mrt_z_exp(mrt_z_make(M_LN2 * z.re, M_LN2 * z.im));
    case U_NEXTPOW2: *isr = 1; return mrt_z_make(nextpow2_r(mrt_fd_hypot(z.re, z.im)), 0.0);
    case U_SIN: return mrt_z_sin(z);
    case U_COS: return mrt_z_cos(z);
    case U_TAN: return mrt_z_tan(z);
    case U_SEC: return mrt_z_div(mrt_z_make(1.0, 0.0), mrt_z_cos(z));
    case U_CSC: return mrt_z_div(mrt_z_make(1.0, 0.0), mrt_z_sin(z));
    case U_COT: return mrt_z_div(mrt_z_make(1.0, 0.0), mrt_z_tan(z));
    case U_ASIN: return mrt_z_asin(z);
    case U_ACOS: return mrt_z_acos(z);
    case U_ATAN:
    case U_ATAND: {
        /* atan(z) = -i atanh(iz), with atanh's real rule when iz is real
           (MATLAB: atan(0 + Inf i) = -pi/2) */
        mrt_z iz = mrt_z_make(-z.im, z.re);
        if (iz.im == 0.0) {
            int cx = 0;
            mrt_z zr = { 0.0, 0.0 };
            double v = ureal(U_ATANH, iz.re, &cx, &zr);
            w = cx ? zr : mrt_z_make(v, 0.0);
        } else {
            w = mrt_z_atanh(iz);
        }
        w = mrt_z_make(w.im, -w.re);
        if (op == U_ATAND) {
            w.re *= r2d;
            w.im *= r2d;
        }
        return w;
    }
    case U_SINH: return mrt_z_sinh(z);
    case U_COSH: return mrt_z_cosh(z);
    case U_TANH: return mrt_z_tanh(z);
    case U_ASINH: return mrt_z_asinh(z);
    case U_ACOSH: return mrt_z_acosh(z);
    case U_ATANH: return mrt_z_atanh(z);
    case U_SIND: return mrt_z_sin(mrt_z_make(z.re * d2r, z.im * d2r));
    case U_SINPI: return mrt_z_sin(mrt_z_make(z.re * M_PI, z.im * M_PI));
    case U_COSPI: return mrt_z_cos(mrt_z_make(z.re * M_PI, z.im * M_PI));
    case U_COSD: return mrt_z_cos(mrt_z_make(z.re * d2r, z.im * d2r));
    case U_TAND: return mrt_z_tan(mrt_z_make(z.re * d2r, z.im * d2r));
    case U_ASIND: w = mrt_z_asin(z); return mrt_z_make(w.re * r2d, w.im * r2d);
    case U_ACOSD: w = mrt_z_acos(z); return mrt_z_make(w.re * r2d, w.im * r2d);
    case U_DEG2RAD:
    case U_RAD2DEG: {
        /* a NaN part makes the whole element NaN (measured) */
        double k = op == U_DEG2RAD ? d2r : r2d;
        if (isnan(z.re) || isnan(z.im)) {
            return mrt_z_make(NAN, NAN);
        }
        return mrt_z_make(z.re * k, z.im * k);
    }
    case U_REAL: *isr = 1; return mrt_z_make(z.re, 0.0);
    case U_IMAG: *isr = 1; return mrt_z_make(z.im, 0.0);
    case U_CONJ: return mrt_z_make(z.re, -z.im);
    case U_ANGLE:
        *isr = 1;
        return mrt_z_make((z.re == 0.0 && z.im == 0.0) ? 0.0 : mrt__atan2(z.im, z.re), 0.0);
    case U_ROUND: return mrt_z_make(round(z.re), round(z.im));
    case U_FIX: return mrt_z_make(trunc(z.re), trunc(z.im));
    case U_FLOOR: return mrt_z_make(floor(z.re), floor(z.im));
    case U_CEIL: return mrt_z_make(ceil(z.re), ceil(z.im));
    case U_UMINUS: return mrt_z_make(-z.re, -z.im);
    case U_UPLUS: return z;
    }
    return mrt_z_make(NAN, NAN);
}

static int unary(mrt_ctx *c, int op, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k, n;
    int anycx = 0;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (!is_numlike(x) || (!UINFO[op].numlike && x->cls != MRT_DOUBLE)) {
        return undefined_for(c, UINFO[op].name, x);
    }
    if (op == U_UPLUS && x->cls == MRT_DOUBLE && !x->cplx) {
        return mrt__ret(out, mrt_ref((mrt_val *)x));
    }
    n = x->n;
    if (op == U_DEG2RAD || op == U_RAD2DEG) {
        /* only floating-point inputs (checked above) */
    }
    if (x->cls == MRT_DOUBLE && x->cplx) {
        const double *z = mrt_cx(x);
        int allreal = 1;
        if (op == U_REALSQRT) {
            return mrt_error(c, "MATLAB:realsqrt:complexResult", "Realsqrt produced complex result.");
        }
        if (op == U_REALLOG) {
            return mrt_error(c, "MATLAB:reallog:complexResult", "Reallog produced complex result.");
        }
        if (op == U_GAMMA) {
            return mrt_error(c, "MATLAB:gamma:notFullReal", "Input must be full and real.");
        }
        y = mrt__like(c, x, MRT_DOUBLE, 1);
        if (!y) {
            return MRT_ERR;
        }
        /* MATLAB computes an element whose imaginary part is (+-)0 with
           the real function (imaginary part +0), except for the
           component-wise functions round/fix/floor/ceil/uplus and angle */
        for (k = 0; k < n; k++) {
            int isr = 0, cx = 0;
            mrt_z w, zr = { 0.0, 0.0 };
            if (z[2 * k + 1] == 0.0 && op != U_ROUND && op != U_FIX && op != U_FLOOR &&
                op != U_CEIL && op != U_UPLUS && op != U_ANGLE && op != U_IMAG) {
                double v = ureal(op, z[2 * k], &cx, &zr);
                w = cx ? zr : mrt_z_make(v, 0.0);
            } else {
                w = ucplx(op, mrt_z_make(z[2 * k], z[2 * k + 1]), &isr);
                if (isr) {
                    w.im = 0.0;
                } else {
                    allreal = 0;
                }
            }
            mrt_cx(y)[2 * k] = w.re;
            mrt_cx(y)[2 * k + 1] = w.im;
        }
        (void)allreal;
        if (mrt_clean_complex(c, &y)) {
            mrt_free(y);
            return MRT_ERR;
        }
        return mrt__ret(out, y);
    }
    /* real input */
    y = mrt__like(c, x, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    {
        double *re = mrt_re(y);
        int cx = 0;
        mrt_z zr = { 0.0, 0.0 };
        k = 0;
        if (x->cls == MRT_DOUBLE) {
            /* real double input: read directly, and the common functions
               without the per-element dispatch (the calls and rules of
               ureal; a loop stops where ureal leaves the real line) */
            const double *xs = (const double *)x->data;
            switch (op) {
            case U_ABS:
                for (; k < n; k++) {
                    re[k] = fabs(xs[k]);
                }
                break;
            case U_EXP:
                for (; k < n; k++) {
                    re[k] = mrt_fd_exp(xs[k]);
                }
                break;
            case U_SIN:
                for (; k < n; k++) {
                    re[k] = mrt_fd_sin(xs[k]);
                }
                break;
            case U_COS:
                for (; k < n; k++) {
                    re[k] = mrt_fd_cos(xs[k]);
                }
                break;
            case U_LOG:
                for (; k < n && !(xs[k] < 0.0); k++) {
                    re[k] = mrt_fd_log(xs[k]);
                }
                break;
            case U_SQRT:
                for (; k < n && !(xs[k] < 0.0); k++) {
                    re[k] = xs[k] == 0.0 ? 0.0 : sqrt(xs[k]);
                }
                break;
            default:
                for (; k < n; k++) {
                    double v = ureal(op, xs[k], &cx, &zr);
                    if (cx) {
                        break;
                    }
                    re[k] = v;
                }
                break;
            }
        } else {
            for (; k < n; k++) {
                double v = ureal(op, mrt__getd(x, k), &cx, &zr);
                if (cx) {
                    break;
                }
                re[k] = v;
            }
        }
        if (k < n && op != U_REALSQRT && op != U_REALLOG) {
            /* the result leaves the real line: complex storage from here */
            double *z;
            if (mrt_to_complex(c, &y)) {
                mrt_free(y);
                return MRT_ERR;
            }
            anycx = 1;
            z = mrt_cx(y);
            for (; k < n; k++) {
                double v = ureal(op, mrt__getd(x, k), &cx, &zr);
                z[2 * k] = cx ? zr.re : v;
                z[2 * k + 1] = cx ? zr.im : 0.0;
            }
        }
    }
    if (op == U_REALSQRT || op == U_REALLOG) {
        for (k = 0; k < n; k++) {
            if (mrt__getd(x, k) < 0.0) {
                mrt_free(y);
                if (op == U_REALSQRT) {
                    return mrt_error(c, "MATLAB:realsqrt:complexResult", "Realsqrt produced complex result.");
                }
                return mrt_error(c, "MATLAB:reallog:complexResult", "Reallog produced complex result.");
            }
        }
    }
    if (anycx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

#define UNARY(cname, op) \
    int cname(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in) \
    { return unary(c, op, nout, out, nin, in); }

UNARY(mrt_bi_abs, U_ABS)
UNARY(mrt_bi_sign, U_SIGN)
UNARY(mrt_bi_sqrt, U_SQRT)
UNARY(mrt_bi_realsqrt, U_REALSQRT)
UNARY(mrt_bi_exp, U_EXP)
UNARY(mrt_bi_expm1, U_EXPM1)
UNARY(mrt_bi_log, U_LOG)
UNARY(mrt_bi_log1p, U_LOG1P)
UNARY(mrt_bi_log10, U_LOG10)
UNARY(mrt_bi_reallog, U_REALLOG)
UNARY(mrt_bi_nextpow2, U_NEXTPOW2)
UNARY(mrt_bi_sin, U_SIN)
UNARY(mrt_bi_cos, U_COS)
UNARY(mrt_bi_tan, U_TAN)
UNARY(mrt_bi_sec, U_SEC)
UNARY(mrt_bi_csc, U_CSC)
UNARY(mrt_bi_cot, U_COT)
UNARY(mrt_bi_asin, U_ASIN)
UNARY(mrt_bi_acos, U_ACOS)
UNARY(mrt_bi_atan, U_ATAN)
UNARY(mrt_bi_sinh, U_SINH)
UNARY(mrt_bi_cosh, U_COSH)
UNARY(mrt_bi_tanh, U_TANH)
UNARY(mrt_bi_asinh, U_ASINH)
UNARY(mrt_bi_acosh, U_ACOSH)
UNARY(mrt_bi_atanh, U_ATANH)
UNARY(mrt_bi_sind, U_SIND)
UNARY(mrt_bi_sinpi, U_SINPI)
UNARY(mrt_bi_cospi, U_COSPI)
UNARY(mrt_bi_cosd, U_COSD)
UNARY(mrt_bi_tand, U_TAND)
UNARY(mrt_bi_asind, U_ASIND)
UNARY(mrt_bi_acosd, U_ACOSD)
UNARY(mrt_bi_atand, U_ATAND)
UNARY(mrt_bi_real, U_REAL)
UNARY(mrt_bi_imag, U_IMAG)
UNARY(mrt_bi_angle, U_ANGLE)
static UNARY(mrt_bi_round1, U_ROUND)
UNARY(mrt_bi_fix, U_FIX)
UNARY(mrt_bi_floor, U_FLOOR)
UNARY(mrt_bi_ceil, U_CEIL)
UNARY(mrt_bi_gamma, U_GAMMA)
UNARY(mrt_bi_uminus, U_UMINUS)
UNARY(mrt_bi_uplus, U_UPLUS)

int mrt_bi_conj(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    if (in[0]->cls == MRT_CHAR) {
        mrt_val *y = mrt__like(c, in[0], MRT_DOUBLE, 0);
        mrt_int k;
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < y->n; k++) {
            mrt_re(y)[k] = (double)mrt_ch(in[0])[k];
        }
        return mrt__ret(out, y);
    }
    return unary(c, U_CONJ, nout, out, nin, in);
}

static int float_only(mrt_ctx *c, const char *fname, const mrt_val *x)
{
    if (x->cls != MRT_DOUBLE) {
        return mrt_error(c, fname[0] == 'd' ? "MATLAB:deg2rad:nonFloatInput" : "MATLAB:rad2deg:nonFloatInput",
                         "Input must be floating point, such as single or double.");
    }
    return 0;
}

int mrt_bi_deg2rad(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    if (float_only(c, "deg2rad", in[0])) {
        return MRT_ERR;
    }
    return unary(c, U_DEG2RAD, nout, out, nin, in);
}

int mrt_bi_rad2deg(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    if (float_only(c, "rad2deg", in[0])) {
        return MRT_ERR;
    }
    return unary(c, U_RAD2DEG, nout, out, nin, in);
}

/* ---- logical-valued tests ---------------------------------------------- */
enum { T_ISNAN, T_ISINF, T_ISFINITE };

static int test(mrt_ctx *c, int op, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (!is_numlike(x)) {
        return undefined_for(c, op == T_ISNAN ? "isnan" : (op == T_ISINF ? "isinf" : "isfinite"), x);
    }
    y = mrt__like(c, x, MRT_LOGICAL, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double re = mrt__getd(x, k), im = mrt__geti(x, k);
        int r;
        if (op == T_ISNAN) {
            r = isnan(re) || isnan(im);
        } else if (op == T_ISINF) {
            r = isinf(re) || isinf(im);
        } else {
            r = isfinite(re) && isfinite(im);
        }
        mrt_lg(y)[k] = (mrt_bool)r;
    }
    return mrt__ret(out, y);
}

int mrt_bi_isnan(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return test(c, T_ISNAN, nout, out, nin, in); }
int mrt_bi_isinf(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return test(c, T_ISINF, nout, out, nin, in); }
int mrt_bi_isfinite(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return test(c, T_ISFINITE, nout, out, nin, in); }

/* logical value of element k; error for NaN / complex */
static int to_bool(mrt_ctx *c, const mrt_val *x, mrt_int k, int *b, const char *cplxid)
{
    double v;
    if (x->cls == MRT_LOGICAL) {
        *b = mrt_lg(x)[k] != 0;
        return 0;
    }
    v = mrt__getd(x, k);
    if (isnan(v)) {
        return mrt_error(c, "MATLAB:nologicalnan", "NaN's cannot be converted to logicals.");
    }
    (void)cplxid;
    *b = v != 0.0;
    return 0;
}

int mrt_bi_not(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    if (!is_numlike(x)) {
        return undefined_for(c, "not", x);
    }
    if (x->cplx) {
        return mrt_error(c, "MATLAB:Not:operandsNotReal", "Operands must be real.");
    }
    y = mrt__like(c, x, MRT_LOGICAL, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        int b = 0;
        if (to_bool(c, x, k, &b, NULL)) {
            mrt_free(y);
            return MRT_ERR;
        }
        mrt_lg(y)[k] = (mrt_bool)!b;
    }
    return mrt__ret(out, y);
}

/* ---- two-input element-wise operators ----------------------------------- */
enum {
    B_PLUS, B_MINUS, B_TIMES, B_RDIVIDE, B_LDIVIDE, B_POWER, B_ATAN2, B_HYPOT, B_MOD,
    B_REM, B_EQ, B_NE, B_LT, B_LE, B_GT, B_GE, B_AND, B_OR, B_XOR
};

static const char *const BNAME[] = {
    "plus", "minus", "times", "rdivide", "ldivide", "power", "atan2", "hypot", "mod",
    "rem", "eq", "ne", "lt", "le", "gt", "ge", "and", "or", "xor"
};

/* output size of an implicit-expansion operation */
int mrt__expand_dims(mrt_ctx *c, const mrt_val *a, const mrt_val *b, int *nd, mrt_int *d)
{
    int k, n = a->nd > b->nd ? a->nd : b->nd;
    mrt_int da[MRT_MAXND], db[MRT_MAXND];
    mrt__dims(a, n, da);
    mrt__dims(b, n, db);
    for (k = 0; k < n; k++) {
        if (da[k] == db[k]) {
            d[k] = da[k];
        } else if (da[k] == 1) {
            d[k] = db[k];
        } else if (db[k] == 1) {
            d[k] = da[k];
        } else {
            return mrt_error(c, "MATLAB:dimagree", "Matrix dimensions must agree.");
        }
    }
    *nd = n;
    return 0;
}

void mrt__iter_init(mrt__iter *it, int nd, const mrt_int *d, const mrt_val *a, const mrt_val *b)
{
    int k;
    mrt_int pa = 1, pb = 1, da[MRT_MAXND], db[MRT_MAXND];
    mrt__dims(a, nd, da);
    mrt__dims(b, nd, db);
    it->nd = nd;
    for (k = 0; k < nd; k++) {
        it->d[k] = d[k];
        it->sa[k] = da[k] == 1 ? 0 : pa;
        it->sb[k] = db[k] == 1 ? 0 : pb;
        pa *= da[k];
        pb *= db[k];
        it->cnt[k] = 0;
    }
    it->ia = 0;
    it->ib = 0;
}

void mrt__iter_next(mrt__iter *it)
{
    int k;
    for (k = 0; k < it->nd; k++) {
        it->cnt[k]++;
        it->ia += it->sa[k];
        it->ib += it->sb[k];
        if (it->cnt[k] < it->d[k]) {
            return;
        }
        it->ia -= it->sa[k] * it->cnt[k];
        it->ib -= it->sb[k] * it->cnt[k];
        it->cnt[k] = 0;
    }
}

/* mod and rem as MATLAB computes them (measured): x - floor(x./y).*y and
   x - fix(x./y).*y, so that a quotient within round-off of an integer
   gives an exact 0; a zero result takes the sign of y (mod) or x (rem) */
static double mod_r(double x, double y)
{
    double r;
    if (y == 0.0 && isinf(x)) {
        return x;                /* mod(+-Inf, 0) = +-Inf */
    }
    if (isnan(x) || isnan(y) || isinf(x)) {
        return NAN;
    }
    if (y == 0.0) {
        r = x;
    } else if (isinf(y)) {
        r = (x == 0.0 || (x > 0) == (y > 0)) ? x : y;
    } else {
        double q = x / y;
        if (q == floor(q) && fabs(q) < 9007199254740992.0) {
            r = 0.0;             /* quotient within round-off of an integer */
        } else {
            r = fmod(x, y);      /* exact remainder */
            if (r != 0.0 && (r < 0) != (y < 0)) {
                r += y;
            }
        }
    }
    if (r == 0.0) {
        r = copysign(0.0, y);
    }
    return r;
}

static double rem_r(double x, double y)
{
    double r;
    if (y == 0.0 || isnan(x) || isnan(y) || isinf(x)) {
        return NAN;
    }
    if (isinf(y)) {
        r = x;
    } else {
        double q = x / y;
        r = (q == floor(q) && fabs(q) < 9007199254740992.0) ? 0.0 : fmod(x, y);
    }
    if (r == 0.0) {
        r = copysign(0.0, x);
    }
    return r;
}

/* sin(pi*t) and cos(pi*t) with exact zeros and ones at multiples of 1/2 */
static double sinpi_r(double t)
{
    double n, r;
    int m;
    if (!isfinite(t)) {
        return NAN;
    }
    t = fmod(t, 2.0);
    n = floor(2.0 * t + 0.5);
    r = (t - 0.5 * n) * M_PI;
    m = (int)fmod(fmod(n, 4.0) + 4.0, 4.0);
    switch (m) {
    case 0: return mrt_fd_sin(r);
    case 1: return mrt_fd_cos(r);
    case 2: return r == 0.0 ? 0.0 : -mrt_fd_sin(r);
    default: return -mrt_fd_cos(r);
    }
}

/* real x.^y; *cx set (and *zr filled) for a negative base with a
   non-integer exponent: |x|^y * (cos(pi y) + i sin(pi y)) */
static double pow_r(double x, double y, int *cx, mrt_z *zr)
{
    *cx = 0;
    if (isnan(x) || isnan(y)) {
        return NAN;              /* MATLAB: 1^NaN and NaN^0 are NaN */
    }
    if (isinf(y) && fabs(x) == 1.0) {
        return 1.0;              /* MATLAB: (+-1)^(+-Inf) is 1 (fdlibm: NaN) */
    }
    if (x < 0.0 && isfinite(y) && y != floor(y)) {
        /* MATLAB: exp(y*log(x)) on the complex plane (sqrt for y = 0.5) */
        *cx = 1;
        *zr = y == 0.5 ? mrt_z_sqrt(mrt_z_make(x, 0.0)) : mrt_z_pow(mrt_z_make(x, 0.0), mrt_z_make(y, 0.0));
        return 0.0;
    }
    if (y == 0.5 && x > 0.0) {
        return sqrt(x);          /* MATLAB: x^0.5 is sqrt(x) ((-0)^0.5 is +0) */
    }
    if (y == 2.0) {
        return x * x;            /* MATLAB (and Coder): x^2 is x*x */
    }
    return mrt_fd_pow(x, y);
}

static double atan2_r(double y, double x)
{
    if (y == 0.0 && x == 0.0) {
        return 0.0;              /* MATLAB: atan2(+-0, +-0) = +0 */
    }
    return mrt__atan2(y, x);
}

static double hypot_r(double x, double y)
{
    if (isnan(x) || isnan(y)) {
        return NAN;              /* MATLAB: hypot(Inf, NaN) is NaN */
    }
    return mrt__hypot(x, y);
}

static double breal(int op, double x, double y)
{
    switch (op) {
    case B_PLUS: return x + y;
    case B_MINUS: return x - y;
    case B_TIMES: return x * y;
    case B_RDIVIDE: return x / y;
    case B_LDIVIDE: return y / x;
    case B_ATAN2: return atan2_r(x, y);
    case B_HYPOT: return hypot_r(x, y);
    case B_MOD: return mod_r(x, y);
    case B_REM: return rem_r(x, y);
    }
    return NAN;
}

/* the kernels for the converter's typed code (mrt_gen.h) */
double mrt_k_pow(double x, double y)
{
    int cx = 0;
    mrt_z zr = { 0.0, 0.0 };
    double v = pow_r(x, y, &cx, &zr);
    return cx ? NAN : v;
}

/* x^y of real doubles when the result is real (0: complex) */
int mrt__pow_real(double x, double y, double *r)
{
    int cx = 0;
    mrt_z zr = { 0.0, 0.0 };
    *r = pow_r(x, y, &cx, &zr);
    return !cx;
}

int mrt_k_rpow(double x, double y, double *r)
{
    return mrt__pow_real(x, y, r);
}

int mrt_k_real1(int op, double x, double *r)
{
    static const int u[] = { U_SQRT, U_LOG, U_LOG2, U_LOG10, U_LOG1P, U_ASIN, U_ACOS, U_ACOSH, U_ATANH };
    int cx = 0;
    mrt_z zr = { 0.0, 0.0 };
    *r = ureal(u[op], x, &cx, &zr);
    return !cx;
}

/* the typed code's complex double scalars (mrt_gen.h): a function of one
   argument as unary() computes it for a scalar (a zero imaginary part: the
   real function, which may leave the real line), the result real when
   its imaginary part is zero */
static const int GZ_U[] = { U_ABS, U_SIGN, U_SQRT, U_EXP, U_LOG, U_LOG2, U_LOG10, U_SIN, U_COS, U_TAN, U_SINH,
                            U_COSH, U_TANH, U_ASIN, U_ACOS, U_ATAN, U_ASINH, U_ACOSH, U_ATANH, U_ANGLE,
                            U_ROUND, U_FIX, U_FLOOR, U_CEIL, U_UMINUS, U_CONJ, U_LOG1P, U_EXPM1 };

mrt_z mrt_gz_fn(int op, mrt_z a)
{
    const int *u = GZ_U;
    mrt_z w;
    if (a.im == 0.0) {
        int cx = 0;
        mrt_z zr = { 0.0, 0.0 };
        double v = ureal(u[op], a.re, &cx, &zr);
        w = cx ? zr : mrt_z_make(v, 0.0);
    } else {
        int isr = 0;
        w = ucplx(u[op], a, &isr);
        if (isr) {
            w.im = 0.0;
        }
    }
    if (w.im == 0.0) {
        w.im = 0.0;
    }
    return w;
}

/* an element of a fused loop's array, complex (cx) or real: unary()'s
   rules for each (no narrowing) */
mrt_z mrt_gz_fna(int op, mrt_z a, int cx)
{
    int u = GZ_U[op];
    mrt_z w;
    if (!cx || (a.im == 0.0 && u != U_ROUND && u != U_FIX && u != U_FLOOR && u != U_CEIL && u != U_ANGLE)) {
        int k = 0;
        mrt_z zr = { 0.0, 0.0 };
        double v = ureal(u, a.re, &k, &zr);
        return k ? zr : mrt_z_make(v, 0.0);
    } else {
        int isr = 0;
        w = ucplx(u, a, &isr);
        if (isr) {
            w.im = 0.0;
        }
    }
    return w;
}

double mrt_k_mod(double x, double y) { return mod_r(x, y); }
double mrt_k_rem(double x, double y) { return rem_r(x, y); }
double mrt_k_atan2(double y, double x) { return atan2_r(y, x); }
double mrt_k_hypot(double x, double y) { return hypot_r(x, y); }
double mrt_k_sign(double x) { return sign_r(x); }

/* integer power by repeated squaring with MATLAB's element-wise product
   (MATLAB's result for small integer exponents of complex bases) */
static mrt_z zpow_int(mrt_z a, double e)
{
    mrt_z r = mrt_z_make(1.0, 0.0);
    double n = fabs(e);
    while (n > 0) {
        if (fmod(n, 2.0) == 1.0) {
            r = mrt__zmul(r, a);
        }
        n = floor(n / 2.0);
        if (n > 0) {
            a = mrt__zmul(a, a);
        }
    }
    if (e < 0) {
        /* the reciprocal as MATLAB forms it: Smith's quotient of 1 - 0i, so
           1/(Inf + 1i) = 0 - 0i and 1/(1 - Inf i) = 0 + 0i (temel3 power/eksi1) */
        r = mrt_z_div(mrt_z_make(1.0, -0.0), r);
    }
    return r;
}

static mrt_z bcplx(int op, mrt_z x, mrt_z y)
{
    switch (op) {
    case B_PLUS: return mrt_z_make(x.re + y.re, x.im + y.im);
    case B_MINUS: return mrt_z_make(x.re - y.re, x.im - y.im);
    case B_TIMES: return mrt__zmul(x, y);
    case B_RDIVIDE: return mrt_z_div(x, y);
    case B_LDIVIDE: return mrt_z_div(y, x);
    case B_POWER:
        if (x.im == 0.0 && y.im == 0.0 && y.re == 0.5 && x.re < 0.0) {
            /* a real base: the sign of a zero imaginary part does not
               choose the branch (MATLAB: complex(-1, -0) .^ 0.5 = 1i) */
            return mrt_z_sqrt(mrt_z_make(x.re, 0.0));
        }
        if (x.im == 0.0 && y.im == 0.0) {
            int cx = 0;
            mrt_z zr = { 0.0, 0.0 };
            double v = pow_r(x.re, y.re, &cx, &zr);
            return cx ? zr : mrt_z_make(v, 0.0);
        }
        if (y.im == 0.0 && y.re == 0.5) {
            if (x.re == INFINITY && isfinite(x.im)) {
                /* MATLAB: (Inf - 1i) .^ 0.5 = Inf + 0i, while sqrt(Inf - 1i)
                   = Inf - 0i (temel3 power/yarim and sqrt) */
                return mrt_z_make(INFINITY, 0.0);
            }
            return mrt_z_sqrt(x);
        }
        if (y.im == 0.0 && y.re == floor(y.re) && fabs(y.re) <= 1024.0) {
            return zpow_int(x, y.re);
        }
        return mrt_z_pow(x, y);
    }
    return mrt_z_make(NAN, NAN);
}

static int is_rel(int op) { return op >= B_EQ && op <= B_GE; }
static int is_logic(int op) { return op >= B_AND && op <= B_XOR; }

/* real double arrays of one size (or a scalar and an array): the
   arithmetic and relational operators without the general iteration;
   1 when the general code handles it */
static int binary_fast(mrt_ctx *c, int op, mrt_val **out, const mrt_val *a, const mrt_val *b)
{
    const mrt_val *sh;
    const double *p, *q;
    mrt_val *y;
    mrt_int k, n, sa, sb;
    if (a->cls != MRT_DOUBLE || b->cls != MRT_DOUBLE || a->cplx || b->cplx || is_logic(op)) {
        return 1;
    }
    if (op == B_POWER) {
        /* a real scalar power with a real result (x >= 0 or an integer
           exponent): the general code otherwise */
        double r;
        if (a->n != 1 || b->n != 1 || a->nd != 2 || b->nd != 2 ||
            !mrt__pow_real(((const double *)a->data)[0], ((const double *)b->data)[0], &r)) {
            return 1;
        }
        return mrt__ret(out, mrt_scalar(c, r));
    }
    if (a->n == 1) {
        sh = b;
    } else if (b->n == 1) {
        sh = a;
    } else if (a->nd == b->nd && memcmp(a->dim, b->dim, (size_t)a->nd * sizeof(mrt_int)) == 0) {
        sh = a;
    } else {
        return 1;
    }
    y = mrt_new(c, is_rel(op) ? MRT_LOGICAL : MRT_DOUBLE, 0, sh->nd, sh->dim);
    if (!y) {
        return MRT_ERR;
    }
    p = (const double *)a->data;
    q = (const double *)b->data;
    sa = a->n != 1;
    sb = b->n != 1;
    n = y->n;
    if (is_rel(op)) {
        mrt_bool *r = mrt_lg(y);
        for (k = 0; k < n; k++) {
            double x = p[k * sa], z = q[k * sb];
            int v = 0;
            switch (op) {
            case B_EQ: v = x == z; break;
            case B_NE: v = !(x == z); break;
            case B_LT: v = x < z; break;
            case B_LE: v = x <= z; break;
            case B_GT: v = x > z; break;
            case B_GE: v = x >= z; break;
            }
            r[k] = (mrt_bool)v;
        }
    } else {
        double *r = mrt_re(y);
        for (k = 0; k < n; k++) {
            r[k] = breal(op, p[k * sa], q[k * sb]);
        }
    }
    *out = y;
    return 0;
}

static int binary(mrt_ctx *c, int op, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a, *b;
    mrt_val *y;
    int nd, cx;
    mrt_int d[MRT_MAXND], k;
    mrt__iter it;
    MRT_ARGS(2, 2, 1);
    a = in[0];
    b = in[1];
    k = binary_fast(c, op, out, a, b);
    if (k != 1) {
        return (int)k;
    }
    if (!is_numlike(a) || !is_numlike(b)) {
        return undefined_for(c, BNAME[op], is_numlike(a) ? b : a);
    }
    if (op == B_ATAN2 || op == B_HYPOT) {
        /* char, or no double at all: no such method; one logical next to
           a double: the function's own type error (measured) */
        if (a->cls == MRT_CHAR || b->cls == MRT_CHAR || (a->cls != MRT_DOUBLE && b->cls != MRT_DOUBLE)) {
            return undefined_for(c, BNAME[op], a->cls != MRT_DOUBLE ? a : b);
        }
        if (a->cls != MRT_DOUBLE || b->cls != MRT_DOUBLE) {
            return op == B_ATAN2 ? mrt_error(c, "MATLAB:atan2:inputType", "Inputs must be single or double.")
                                 : mrt_error(c, "MATLAB:hypot:inputType", "Arguments must be single or double.");
        }
        if (a->cplx || b->cplx) {
            if (op == B_ATAN2) {
                return mrt_error(c, "MATLAB:atan2:complexArgument", "Inputs must be real.");
            }
        }
    }
    if ((op == B_MOD || op == B_REM) && (a->cplx || b->cplx)) {
        return mrt_error(c, op == B_MOD ? "MATLAB:mod:complexArgument" : "MATLAB:rem:complexArgument",
                         "Arguments must be real.");
    }
    if (is_logic(op) && (a->cplx || b->cplx)) {
        return mrt_error(c, "MATLAB:andOrXor:operandsNotReal", "Operands to AND, OR, and XOR must be real.");
    }
    if (mrt__expand_dims(c, a, b, &nd, d)) {
        return MRT_ERR;
    }
    if (is_rel(op) || is_logic(op)) {
        y = mrt_new(c, MRT_LOGICAL, 0, nd, d);
        if (!y) {
            return MRT_ERR;
        }
        mrt__iter_init(&it, nd, y->dim, a, b);
        for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
            double xr = mrt__getd(a, it.ia), yr = mrt__getd(b, it.ib);
            int r = 0;
            if (is_logic(op)) {
                int p = 0, q = 0;
                if (to_bool(c, a, it.ia, &p, NULL) || to_bool(c, b, it.ib, &q, NULL)) {
                    mrt_free(y);
                    return MRT_ERR;
                }
                r = op == B_AND ? (p && q) : (op == B_OR ? (p || q) : (p != q));
            } else {
                double xi = mrt__geti(a, it.ia), yi = mrt__geti(b, it.ib);
                switch (op) {
                case B_EQ: r = xr == yr && xi == yi; break;
                case B_NE: r = !(xr == yr && xi == yi); break;
                case B_LT: r = xr < yr; break;
                case B_LE: r = xr <= yr; break;
                case B_GT: r = xr > yr; break;
                case B_GE: r = xr >= yr; break;
                }
            }
            mrt_lg(y)[k] = (mrt_bool)r;
        }
        return mrt__ret(out, y);
    }
    cx = a->cplx || b->cplx;
    y = mrt_new(c, MRT_DOUBLE, cx, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, y->dim, a, b);
    if (!cx) {
        int needcx = 0;
        for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
            double xr = mrt__getd(a, it.ia), yr = mrt__getd(b, it.ib);
            if (op == B_POWER) {
                int pcx = 0;
                mrt_z zr = { 0.0, 0.0 };
                double v = pow_r(xr, yr, &pcx, &zr);
                if (pcx) {
                    needcx = 1;
                    break;
                }
                mrt_re(y)[k] = v;
                continue;
            }
            mrt_re(y)[k] = breal(op, xr, yr);
        }
        if (!needcx) {
            return mrt__ret(out, y);
        }
        mrt_free(y);
        y = mrt_new(c, MRT_DOUBLE, 1, nd, d);
        if (!y) {
            return MRT_ERR;
        }
        cx = 1;
        mrt__iter_init(&it, nd, y->dim, a, b);
    }
    for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
        mrt_z x = mrt_z_make(mrt__getd(a, it.ia), mrt__geti(a, it.ia));
        mrt_z z = mrt_z_make(mrt__getd(b, it.ib), mrt__geti(b, it.ib));
        mrt_z w;
        if (op == B_HYPOT) {
            w = mrt_z_make(hypot_r(hypot_r(x.re, x.im), hypot_r(z.re, z.im)), 0.0);
        } else {
            w = bcplx(op, x, z);
        }
        mrt_cx(y)[2 * k] = w.re;
        mrt_cx(y)[2 * k + 1] = w.im;
    }
    if (mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* a .^ b of the typed code's complex double scalars (mrt_gen.h), as
   binary() computes it, the result real when its imaginary part is zero */
mrt_z mrt_gz_pow(mrt_z a, mrt_z b)
{
    mrt_z w = bcplx(B_POWER, a, b);
    if (w.im == 0.0) {
        w.im = 0.0;
    }
    return w;
}

#define BINARY(cname, op) \
    int cname(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in) \
    { return binary(c, op, nout, out, nin, in); }

BINARY(mrt_bi_plus, B_PLUS)
BINARY(mrt_bi_minus, B_MINUS)
BINARY(mrt_bi_times, B_TIMES)
BINARY(mrt_bi_rdivide, B_RDIVIDE)
BINARY(mrt_bi_ldivide, B_LDIVIDE)
BINARY(mrt_bi_power, B_POWER)
BINARY(mrt_bi_atan2, B_ATAN2)
BINARY(mrt_bi_hypot, B_HYPOT)
BINARY(mrt_bi_mod, B_MOD)
BINARY(mrt_bi_rem, B_REM)
BINARY(mrt_bi_eq, B_EQ)
BINARY(mrt_bi_ne, B_NE)
BINARY(mrt_bi_lt, B_LT)
BINARY(mrt_bi_le, B_LE)
BINARY(mrt_bi_gt, B_GT)
BINARY(mrt_bi_ge, B_GE)
BINARY(mrt_bi_and, B_AND)
BINARY(mrt_bi_or, B_OR)
BINARY(mrt_bi_xor, B_XOR)

/* round x to n decimals (sig == 0) or n significant digits (sig == 1),
   half away from zero, on the shortest decimal form of x: MATLAB gives
   round(1.005, 2) = 1.01 although the double is 1.00499999999999989...
   (measured) */
static double round_dec(double x, double n, int sig)
{
    char buf[64], dig[24];
    int p, e, keep, i, len;
    double r;
    if (!isfinite(x) || x == 0.0 || fabs(n) > 400.0) {
        return (fabs(n) > 400.0 && n < 0 && isfinite(x)) ? copysign(0.0, x) : x;
    }
    /* shortest digit string that reads back as x */
    for (p = 1; p <= 17; p++) {
        snprintf(buf, sizeof(buf), "%.*e", p - 1, fabs(x));
        if (strtod(buf, NULL) == fabs(x)) {
            break;
        }
    }
    if (p > 17) {
        p = 17;
        snprintf(buf, sizeof(buf), "%.*e", p - 1, fabs(x));
    }
    /* buf = d.ddd...e+XX */
    len = 0;
    dig[len++] = '0';                       /* room for a carry */
    for (i = 0; buf[i] && buf[i] != 'e'; i++) {
        if (buf[i] >= '0' && buf[i] <= '9') {
            dig[len++] = buf[i];
        }
    }
    e = atoi(strchr(buf, 'e') + 1);         /* x = 0.d1d2... * 10^(e+1) */
    keep = sig ? (int)n : (int)n + e + 1;  /* digits kept after the carry slot */
    if (keep >= len - 1) {
        return x;
    }
    if (keep < 0) {
        return copysign(0.0, x);
    }
    if (dig[keep + 1] >= '5') {
        for (i = keep; i >= 0; i--) {
            if (dig[i] == '9') {
                dig[i] = '0';
            } else {
                dig[i]++;
                break;
            }
        }
    }
    for (i = keep + 1; i < len; i++) {
        dig[i] = '0';
    }
    /* value = 0.dig[0]dig[1]... * 10^(e+2) */
    dig[len] = 0;
    snprintf(buf, sizeof(buf), "0.%se%d", dig, e + 2);
    r = strtod(buf, NULL);
    return copysign(r, x);
}

/* round(x), round(x, n), round(x, n, 'significant' | 'decimals') */
int mrt_bi_round(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double nd = 0.0;
    int sig = 0;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 3, 1);
    if (nin == 1) {
        return mrt_bi_round1(c, nout, out, nin, in);
    }
    if (!mrt__is_intscalar(in[1])) {
        return mrt_error(c, "MATLAB:round:NMustBeInteger", "N must be an integer scalar.");
    }
    nd = mrt__getd(in[1], 0);
    if (nin == 3) {
        if (mrt_is_string(in[2], "significant")) {
            sig = 1;
        } else if (!mrt_is_string(in[2], "decimals")) {
            return mrt_error(c, "MATLAB:round:InvalidRoundingType", "Rounding type must be 'decimals' or 'significant'.");
        }
    }
    if (!is_numlike(in[0])) {
        return undefined_for(c, "round", in[0]);
    }
    y = mrt__like(c, in[0], MRT_DOUBLE, in[0]->cplx);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n * (in[0]->cplx ? 2 : 1); k++) {
        double x = in[0]->cplx ? mrt_cx(in[0])[k] : mrt__getd(in[0], k);
        ((double *)y->data)[k] = round_dec(x, nd, sig);
    }
    if (mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

/* pow2(x) = 2.^x, pow2(f, e) = f .* 2.^e */
int mrt_bi_pow2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 2, 1);
    if (nin == 1) {
        return unary(c, U_POW2, nout, out, nin, in);
    } else {
        mrt_val *two = mrt_scalar(c, 2.0), *p, *args[2];
        int rc;
        if (!two) {
            return MRT_ERR;
        }
        if (in[0]->cls != MRT_DOUBLE || in[1]->cls != MRT_DOUBLE) {
            mrt_free(two);
            return undefined_for(c, "pow2", in[0]->cls != MRT_DOUBLE ? in[0] : in[1]);
        }
        args[0] = two;
        args[1] = in[1];
        rc = binary(c, B_POWER, 1, &p, 2, args);
        mrt_free(two);
        if (rc) {
            return MRT_ERR;
        }
        args[0] = in[0];
        args[1] = p;
        rc = binary(c, B_TIMES, nout, out, 2, args);
        mrt_free(p);
        return rc;
    }
}

/* [f, e] = log2(x) and log2(x) */
int mrt_bi_log2(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *f, *e;
    mrt_int k;
    MRT_ARGS(1, 1, 2);
    if (nout < 2) {
        return unary(c, U_LOG2, nout, out, nin, in);
    }
    x = in[0];
    if (x->cls != MRT_DOUBLE) {
        return undefined_for(c, "log2", x);
    }
    f = mrt__like(c, x, MRT_DOUBLE, 0);
    e = mrt__like(c, x, MRT_DOUBLE, 0);
    if (!f || !e) {
        mrt_free(f);
        mrt_free(e);
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k);
        int ex = 0;
        if (isfinite(v)) {
            mrt_re(f)[k] = frexp(v, &ex);
            mrt_re(e)[k] = (double)ex;
        } else {
            mrt_re(f)[k] = v;
            mrt_re(e)[k] = 0.0;
        }
    }
    out[0] = f;
    out[1] = e;
    return 0;
}

/* complex(a), complex(a, b) */
int mrt_bi_complex(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a, *b;
    mrt_val *y;
    mrt_int k, n;
    MRT_ARGS(1, 2, 1);
    a = in[0];
    if (a->cls != MRT_DOUBLE) {
        return mrt_error(c, "MATLAB:complex:invalidRealPartInput",
                         "Real input A must be numeric, real, and full.");
    }
    if (nin == 1) {
        y = mrt__like(c, a, MRT_DOUBLE, 1);
        if (!y) {
            return MRT_ERR;
        }
        for (k = 0; k < a->n; k++) {
            mrt_cx(y)[2 * k] = mrt__getd(a, k);
            mrt_cx(y)[2 * k + 1] = mrt__geti(a, k);
        }
        return mrt__ret(out, y);
    }
    b = in[1];
    if (a->cplx) {
        return mrt_error(c, "MATLAB:complex:invalidRealPartInput",
                         "Real input A must be numeric, real, and full.");
    }
    if (b->cls != MRT_DOUBLE || b->cplx) {
        return mrt_error(c, "MATLAB:complex:invalidImagPartInput",
                         "Imaginary input B must be numeric, real, and full.");
    }
    if (!mrt_same_size(a, b) && a->n != 1 && b->n != 1) {
        return mrt_error(c, "MATLAB:complex:inputSizeMismatch", "Input sizes must match.");
    }
    y = (a->n == 1 && b->n != 1) ? mrt__like(c, b, MRT_DOUBLE, 1) : mrt__like(c, a, MRT_DOUBLE, 1);
    if (!y) {
        return MRT_ERR;
    }
    n = y->n;
    for (k = 0; k < n; k++) {
        mrt_cx(y)[2 * k] = mrt__getd(a, a->n == 1 ? 0 : k);
        mrt_cx(y)[2 * k + 1] = mrt__getd(b, b->n == 1 ? 0 : k);
    }
    return mrt__ret(out, y);
}

/* nthroot(x, n): real n-th root */
int mrt_bi_nthroot(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x, *n;
    mrt_val *y;
    int nd;
    mrt_int d[MRT_MAXND], k;
    mrt__iter it;
    MRT_ARGS(2, 2, 1);
    x = in[0];
    n = in[1];
    if (x->cplx || n->cplx) {
        return mrt_error(c, "MATLAB:nthroot:ComplexInput", "Both X and N must be real.");
    }
    if (mrt__expand_dims(c, x, n, &nd, d)) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, x, n);
    for (k = 0; k < mrt__prod(d, nd); k++, mrt__iter_next(&it)) {
        double nn = mrt__getd(n, it.ib);
        if (mrt__getd(x, it.ia) < 0.0 && fmod(nn, 2.0) != 1.0 && fmod(nn, 2.0) != -1.0) {
            return mrt_error(c, "MATLAB:nthroot:NegXNotOddIntegerN",
                             "If X is negative, N must be an odd integer.");
        }
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, y->dim, x, n);
    for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
        double xv = mrt__getd(x, it.ia), nv = mrt__getd(n, it.ib), r;
        r = mrt_fd_pow(fabs(xv), 1.0 / nv);
        if (xv < 0.0) {
            r = -r;
        }
        /* one Newton correction, as MATLAB does, where it helps */
        if (isfinite(r) && r != 0.0 && isfinite(xv)) {
            double p = mrt_fd_pow(r, nv);
            if (isfinite(p) && p != 0.0) {
                r = r - (p - xv) / (nv * p / r);
            }
        }
        mrt_re(y)[k] = r;
    }
    return mrt__ret(out, y);
}

static double gcd_r(double a, double b)
{
    a = fabs(a);
    b = fabs(b);
    while (b > 0) {
        double t = fmod(a, b);
        a = b;
        b = t;
    }
    return a;
}

static int gcdlcm(mrt_ctx *c, int lcm, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *a, *b;
    mrt_val *y;
    int nd;
    mrt_int d[MRT_MAXND], k;
    mrt__iter it;
    MRT_ARGS(2, 2, lcm ? 1 : 3);
    a = in[0];
    b = in[1];
    for (k = 0; k < a->n + b->n; k++) {
        const mrt_val *v = k < a->n ? a : b;
        double x = mrt__getd(v, k < a->n ? k : k - a->n);
        if (v->cplx || x != floor(x) || !isfinite(x) || (lcm && x < 0)) {
            return mrt_error(c, lcm ? "MATLAB:lcm:NonIntInputs" : "MATLAB:gcd:NonIntInputs",
                             lcm ? "Input arguments must contain positive integers." :
                                   "Input arguments must contain only integers.");
        }
    }
    if (mrt__expand_dims(c, a, b, &nd, d)) {
        return MRT_ERR;
    }
    y = mrt_new(c, MRT_DOUBLE, 0, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    if (nout >= 2) {
        /* [g, u, v] = gcd(a, b): extended Euclid on |a|, |b| as in gcd.m,
           g = u.*a + v.*b */
        mrt_val *yu = mrt_new(c, MRT_DOUBLE, 0, nd, d), *yv = mrt_new(c, MRT_DOUBLE, 0, nd, d);
        if (!yu || !yv) {
            mrt_free(y);
            mrt_free(yu);
            mrt_free(yv);
            return MRT_ERR;
        }
        mrt__iter_init(&it, nd, y->dim, a, b);
        for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
            double x = mrt__getd(a, it.ia), z = mrt__getd(b, it.ib);
            double u[3] = { 1.0, 0.0, fabs(x) }, v[3] = { 0.0, 1.0, fabs(z) };
            while (v[2] != 0.0) {
                double q = floor(u[2] / v[2]), t[3];
                int j;
                for (j = 0; j < 3; j++) {
                    t[j] = u[j] - v[j] * q;
                    u[j] = v[j];
                    v[j] = t[j];
                }
            }
            mrt_re(yu)[k] = u[0] * (x > 0 ? 1.0 : (x < 0 ? -1.0 : 0.0));
            mrt_re(yv)[k] = u[1] * (z > 0 ? 1.0 : (z < 0 ? -1.0 : 0.0));
            mrt_re(y)[k] = u[2];
        }
        out[0] = y;
        out[1] = yu;
        if (nout >= 3) {
            out[2] = yv;
        } else {
            mrt_free(yv);
        }
        return 0;
    }
    mrt__iter_init(&it, nd, y->dim, a, b);
    for (k = 0; k < y->n; k++, mrt__iter_next(&it)) {
        double x = mrt__getd(a, it.ia), z = mrt__getd(b, it.ib), g = gcd_r(x, z);
        mrt_re(y)[k] = lcm ? (g == 0.0 ? 0.0 : fabs(x * (z / g))) : g;
    }
    return mrt__ret(out, y);
}

int mrt_bi_gcd(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return gcdlcm(c, 0, nout, out, nin, in); }
int mrt_bi_lcm(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return gcdlcm(c, 1, nout, out, nin, in); }

/* factorial(n) */
int mrt_bi_factorial(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    x = in[0];
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k);
        if (x->cplx || v < 0 || v != floor(v) || !is_numlike(x)) {
            return mrt_error(c, "MATLAB:factorial:NNegativeInt", "N must be an array of real non-negative integers.");
        }
    }
    y = mrt__like(c, x, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k), f = 1.0, j;
        if (v > 170) {
            f = INFINITY;
        } else {
            for (j = 2; j <= v; j++) {
                f *= j;
            }
        }
        mrt_re(y)[k] = f;
    }
    return mrt__ret(out, y);
}
