/* mrt_specfun.c - special functions: erf family, gammaln, psi,
   gammainc/gammaincinv, beta/betaln/betainc/betaincinv, ellipke.

   The operation order follows MATLAB's own algorithms so results agree to
   the last bits where possible:
   - erf/erfc: FDLIBM rational approximations (Sun Microsystems, freely
     redistributable; see notice below).
   - erfinv/erfcinv: rational first guess + Newton (Halley form) steps.
   - erfcx, gammaln: W. J. Cody's rational approximations.
   - gammainc: Temme / Loader saddle-point form with series and continued
     fractions; betainc: continued fraction with normal/gamma limits.

   ====================================================================
   Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
   Developed at SunSoft, a Sun Microsystems, Inc. business.
   Permission to use, copy, modify, and distribute this software is
   freely granted, provided that this notice is preserved.
   ==================================================================== */
#include "mrt_internal.h"
#include <math.h>
#include <string.h>

#define EPS 2.2204460492503131E-16
#define REALMIN 2.2250738585072014E-308
#define REALMAX 1.7976931348623157E+308

/* ---- small helpers -------------------------------------------------------- */

static double eps_of(double x)
{
    int e;
    x = fabs(x);
    if (!isfinite(x)) {
        return NAN;
    }
    if (x <= REALMIN) {
        return 4.94065645841247E-324;
    }
    frexp(x, &e);
    return ldexp(1.0, e - 53);
}

/* 0.5 * P(t) * t * exp(-z*z) with t = c/(z+c): Chebyshev form of erfc(z)
   for z >= 0 used inside gammainc/betainc */
static double erfc_cheb(double z)
{
    static const double P[23] = {
        0.0012710976495261409, 0.00011931402283834095, -0.0039638509736051354,
        -0.00087077963531729586, 0.0077367252831352668, 0.0038333512626488732,
        -0.012722381378212275, -0.013382364453346007, 0.016131532973325226,
        0.039097684558848406, 0.0024936720005350331, -0.0838864557023002,
        -0.11946395996432542, 0.016620792496936737, 0.35752427444953105,
        0.80527640875291062, 1.1890298290927332, 1.3704021768233816,
        1.313146538310231, 1.0792551515585667, 0.77436819911953858,
        0.49016508058531844, 0.27537474159737679
    };
    double t = 3.97886080735226 / (fabs(z) + 3.97886080735226);
    double u = t - 0.5, p = P[0] * u + P[1];
    int i;
    for (i = 2; i < 23; i++) {
        p = p * u + P[i];
    }
    return 0.5 * p * t * exp(-z * z);
}

/* log(1-x) computed so that small x keeps its accuracy */
static double log1m(double x)
{
    if (1.0 - x != 1.0) {
        return log(1.0 - x) * (-x / ((1.0 - x) - 1.0));
    }
    return -x;
}

/* ---- erf, erfc (FDLIBM) --------------------------------------------------- */

static double erf_pp(double s)
{
    return s * (s * (s * (s * -2.3763016656650163E-5 + -0.0057702702964894416) +
                     -0.02848174957559851) + -0.3250421072470015) + 0.12837916709551256;
}

static double erf_qq(double s)
{
    return s * (s * (s * (s * (s * -3.9602282787753681E-6 + 0.00013249473800432164) +
                          0.0050813062818757656) + 0.0650222499887673) +
                0.39791722395915535) + 1.0;
}

static void erf_pq_mid(double ax, double *P, double *Q)
{
    double s = ax - 1.0;
    *P = s * (s * (s * (s * (s * (s * -0.0021663755948687908 + 0.035478304325618236) +
                             -0.11089469428239668) + 0.31834661990116175) +
                   -0.37220787603570132) + 0.41485611868374833) + -0.0023621185607526594;
    *Q = s * (s * (s * (s * (s * (s * 0.011984499846799107 + 0.013637083912029051) +
                             0.12617121980876164) + 0.071828654414196266) +
                   0.540397917702171) + 0.10642088040084423) + 1.0;
}

/* exp(-x^2-0.5625)*exp(R/S) part of erfc for |x| >= 1.25; split is the
   |x| boundary of the two rational fits */
static double erf_tail(double ax, double split)
{
    double s = 1.0 / (ax * ax), R, S, z;
    int e;
    if (ax < split) {
        R = s * (s * (s * (s * (s * (s * (s * -9.8143293441691455 + -81.2874355063066) +
                                         -184.60509290671104) + -162.39666946257347) +
                               -62.375332450326006) + -10.558626225323291) +
                 -0.69385857270718176) + -0.0098649440348471482;
        S = s * (s * (s * (s * (s * (s * (s * (s * -0.0604244152148581 + 6.5702497703192817) +
                                              108.63500554177944) + 429.00814002756783) +
                                    645.38727173326788) + 434.56587747522923) +
                          137.65775414351904) + 19.651271667439257) + 1.0;
    } else {
        R = s * (s * (s * (s * (s * (s * -483.5191916086514 + -1025.0951316110772) +
                               -637.56644336838963) + -160.63638485582192) +
                     -17.757954917754752) + -0.799283237680523) + -0.0098649429247001;
        S = s * (s * (s * (s * (s * (s * (s * -22.440952446585818 + 474.52854120695537) +
                                         2553.0504064331644) + 3199.8582195085955) +
                               1536.729586084437) + 325.79251299657392) +
                     30.338060743482458) + 1.0;
    }
    /* z: ax with the low 32 bits of the significand cleared */
    z = frexp(ax, &e);
    z = floor(z * 2097152.0) / 2097152.0 * ldexp(1.0, e);
    return exp(-z * z - 0.5625) * exp((z - ax) * (z + ax) + R / S) / ax;
}

static double erf_r(double x)
{
    double ax = fabs(x), s, P, Q, y;
    if (isnan(x)) {
        return x;
    }
    if (isinf(x)) {
        return x < 0.0 ? -1.0 : 1.0;
    }
    if (ax < 0.84375) {
        if (ax < 3.7252902984619141E-9) {
            if (ax < 2.8480945388892178E-306) {
                return 0.125 * (8.0 * x + 1.0270333367641007 * x);
            }
            return x + 0.12837916709551259 * x;
        }
        s = x * x;
        return x + x * (erf_pp(s) / erf_qq(s));
    }
    if (ax < 1.25) {
        erf_pq_mid(ax, &P, &Q);
        return x >= 0.0 ? P / Q + 0.84506291151046753 : -0.84506291151046753 - P / Q;
    }
    if (ax > 6.0) {
        return x < 0.0 ? -1.0 : 1.0;
    }
    y = erf_tail(ax, 2.8571434020996094);
    return x < 0.0 ? y - 1.0 : 1.0 - y;
}

static double erfc_r(double x)
{
    double ax = fabs(x), s, P, Q, y;
    if (isnan(x)) {
        return x;
    }
    if (isinf(x)) {
        return x < 0.0 ? 2.0 : 0.0;
    }
    if (ax < 0.84375) {
        if (ax < 1.3877787807814457E-17) {
            return 1.0 - x;
        }
        s = x * x;
        y = erf_pp(s) / erf_qq(s);
        if (x < 0.25) {
            return 1.0 - (x + x * y);
        }
        return 0.5 - (x * y + (x - 0.5));
    }
    if (ax < 1.25) {
        erf_pq_mid(ax, &P, &Q);
        return x >= 0.0 ? 0.15493708848953247 - P / Q : (P / Q + 0.84506291151046753) + 1.0;
    }
    if (x < -6.0) {
        return 2.0;
    }
    if (x >= 28.0) {
        return 0.0;
    }
    y = erf_tail(ax, 2.8571414947509766);
    return x < 0.0 ? 2.0 - y : y;
}

/* ---- erfinv, erfcinv --------------------------------------------------------- */

static double inv_tail(double z)
{
    return (((1.641345311 * z + 3.429567803) * z + -1.624906493) * z + -1.970840454) /
           ((1.6370678 * z + 3.5438892) * z + 1.0);
}

static double inv_center(double x, double z)
{
    return x * (((-0.140543331 * z + 0.914624893) * z + -1.645349621) * z + 0.886226899) /
           ((((0.012229801 * z + -0.329097515) * z + 1.442710462) * z + -2.118377725) * z + 1.0);
}

#define TWO_OVER_SQRTPI 1.1283791670955126

static double erfinv_r(double x)
{
    double y, z;
    int k;
    if (x > 1.0 || x < -1.0 || isnan(x)) {
        return NAN;
    }
    if (x == 1.0) {
        return INFINITY;
    }
    if (x == -1.0) {
        return -INFINITY;
    }
    if (x < -0.7) {
        y = -inv_tail(sqrt(-log((x + 1.0) / 2.0)));
    } else if (x > 0.7) {
        y = inv_tail(sqrt(-log((1.0 - x) / 2.0)));
    } else {
        y = inv_center(x, x * x);
    }
    for (k = 0; k < 2; k++) {
        if (x > 0.5) {
            z = -(erfc_r(y) - (1.0 - x)) / (TWO_OVER_SQRTPI * exp(-y * y));
        } else if (x < -0.5) {
            z = (erfc_r(-y) - (x + 1.0)) / (TWO_OVER_SQRTPI * exp(-y * y));
        } else {
            z = (erf_r(y) - x) / (TWO_OVER_SQRTPI * exp(-y * y));
        }
        y -= z / (y * z + 1.0);
    }
    return y;
}

static double erfcinv_r(double x)
{
    double y, z;
    int k, nit = 1;
    if (x > 2.0 || x < 0.0 || isnan(x)) {
        return NAN;
    }
    if (x == 0.0) {
        return INFINITY;
    }
    if (x == 2.0) {
        return -INFINITY;
    }
    if (x < 0.3) {
        z = sqrt(0.69314718055994529 - log(x));
        if (x < 1.0947644252537633E-47) {
            nit = x < 7.7532508072625747E-267 ? 3 : 2;
        }
        y = inv_tail(z);
        for (k = 0; k <= nit; k++) {
            z = -(erfc_r(y) - x) / (TWO_OVER_SQRTPI * exp(-y * y));
            y -= z / (y * z + 1.0);
        }
        return y;
    }
    if (x > 1.7) {
        y = -inv_tail(sqrt(-log((2.0 - x) / 2.0)));
        for (k = 0; k < 2; k++) {
            z = (erfc_r(-y) - (2.0 - x)) / (TWO_OVER_SQRTPI * exp(-y * y));
            y -= z / (y * z + 1.0);
        }
        return y;
    }
    y = inv_center(1.0 - x, (1.0 - x) * (1.0 - x));
    for (k = 0; k < 2; k++) {
        z = (erf_r(y) - (1.0 - x)) / (TWO_OVER_SQRTPI * exp(-y * y));
        y -= z / (y * z + 1.0);
    }
    return y;
}

/* ---- erfcx (Cody) ------------------------------------------------------------ */

static double erfcx_r(double x)
{
    static const double A[9] = { 0.56418849698867013, 8.8831497943883768, 66.119190637141628,
        298.63513819740012, 881.952221241769, 1712.0476126340707, 2051.0783778260716,
        1230.3393547979972, 2.1531153547440383E-8 };
    static const double B[8] = { 15.744926110709835, 117.6939508913125, 537.18110186200988,
        1621.3895745666903, 3290.7992357334597, 4362.6190901432474, 3439.3676741437216,
        1230.3393548037495 };
    static const double C[5] = { 0.30532663496123236, 0.36034489994980445,
        0.12578172611122926, 0.016083785148742275, 0.00065874916152983782 };
    static const double D[5] = { 2.5685201922898222, 1.8729528499234604,
        0.52790510295142845, 0.060518341312441319, 0.0023352049762686918 };
    double ax = fabs(x), r = 0.0, s, num, den, t;
    int i;
    if (isnan(x)) {
        return NAN;
    }
    if (ax <= 0.46875) {
        s = ax > 1.11E-16 ? ax * ax : 0.0;
        return (1.0 - x * (((((0.18577770618460315 * s + 3.1611237438705655) * s +
                              113.86415415105016) * s + 377.485237685302) * s +
                            3209.3775891384694) /
                           ((((s + 23.601290952344122) * s + 244.02463793444417) * s +
                             1282.6165260773723) * s + 2844.2368334391708))) * exp(s);
    }
    if (ax <= 4.0) {
        num = 2.1531153547440383E-8;
        den = 1.0;
        for (i = 0; i < 8; i++) {
            num = num * ax + A[i];
            den = den * ax + B[i];
        }
        r = num / den;
    } else if (!(ax >= 2.53E+307)) {
        if (ax >= 6.71E+7) {
            r = 0.56418958354775628 / ax;
        } else {
            s = 1.0 / (ax * ax);
            num = 0.016315387137302097;
            den = 1.0;
            for (i = 0; i < 5; i++) {
                num = num * s + C[i];
                den = den * s + D[i];
            }
            r = (0.56418958354775628 - s * (num / den)) / ax;
        }
    }
    if (x < 0.0) {
        if (x < -26.628) {
            return INFINITY;
        }
        t = trunc(x * 16.0) / 16.0;
        t = exp(t * t) * exp((x - t) * (x + t));
        r = (t + t) - r;
    }
    return r;
}

/* ---- gammaln (Cody) ---------------------------------------------------------- */

static const double LGTAB[100] = { 0.0, 0.0, 0.69314718055994529,
    1.791759469228055, 3.1780538303479458, 4.7874917427820458,
    6.5792512120101012, 8.5251613610654147, 10.604602902745251,
    12.801827480081469, 15.104412573075516, 17.502307845873887,
    19.987214495661885, 22.552163853123425, 25.19122118273868, 27.89927138384089,
    30.671860106080672, 33.505073450136891, 36.395445208033053,
    39.339884187199495, 42.335616460753485, 45.380138898476908,
    48.471181351835227, 51.606675567764377, 54.784729398112319,
    58.003605222980518, 61.261701761002, 64.557538627006338, 67.88974313718154,
    71.257038967168015, 74.658236348830158, 78.0922235533153, 81.557959456115043,
    85.054467017581516, 88.580827542197682, 92.1361756036871, 95.7196945421432,
    99.330612454787428, 102.96819861451381, 106.63176026064346,
    110.32063971475739, 114.03421178146171, 117.77188139974507,
    121.53308151543864, 125.3172711493569, 129.12393363912722,
    132.95257503561632, 136.80272263732635, 140.67392364823425,
    144.5657439463449, 148.47776695177302, 152.40959258449735, 156.3608363030788,
    160.3311282166309, 164.32011226319517, 168.32744544842765,
    172.35279713916279, 176.39584840699735, 180.45629141754378,
    184.53382886144948, 188.6281734236716, 192.7390472878449, 196.86618167289,
    201.00931639928152, 205.1681994826412, 209.34258675253685,
    213.53224149456327, 217.73693411395422, 221.95644181913033,
    226.1905483237276, 230.43904356577696, 234.70172344281826,
    238.97838956183432, 243.26884900298271, 247.57291409618688,
    251.89040220972319, 256.22113555000954, 260.56494097186322,
    264.92164979855278, 269.29109765101981, 273.67312428569369,
    278.06757344036612, 282.4742926876304, 286.893133295427, 291.32395009427029,
    295.76660135076065, 300.22094864701415, 304.68685676566872,
    309.1641935801469, 313.65282994987905, 318.1526396202093, 322.66349912672615,
    327.1852877037752, 331.71788719692847, 336.26118197919845, 340.815058870799,
    345.37940706226686, 349.95411804077025, 354.53908551944079,
    359.1342053695754 };

static double gammaln_r(double x)
{
    static const double p1[8] = { 4.9452353592967269, 201.8112620856775,
        2290.8383738313464, 11319.672059033808, 28557.246356716354,
        38484.962284437934, 26377.487876241954, 7225.8139797002877 };
    static const double p2[8] = { 4.974607845568932, 542.4138599891071,
        15506.938649783649, 184793.29044456323, 1.0882047694688288E+6,
        3.33815296798703E+6, 5.1066616789273527E+6, 3.0741090548505397E+6 };
    static const double q1[8] = { 67.482125503037778, 1113.3323938571993,
        7738.7570569353984, 27639.870744033407, 54993.102062261576,
        61611.221800660023, 36351.2759150194, 8785.5363024310136 };
    static const double q2[8] = { 183.03283993705926, 7765.0493214450062,
        133190.38279660742, 1.1367058213219696E+6, 5.2679641174379466E+6,
        1.3467014543111017E+7, 1.7827365303532742E+7, 9.5330955918443538E+6 };
    static const double p4[8] = { 14745.0216605994, 2.4268133694867045E+6,
        1.2147555740450932E+8, 2.6634324496309772E+9, 2.9403789566345539E+10,
        1.7026657377653989E+11, 4.926125793377431E+11, 5.6062518562239514E+11 };
    static const double q4[8] = { 2690.5301758708993, 639388.56543000927,
        4.1355999302413881E+7, 1.120872109616148E+9, 1.4886137286788137E+10,
        1.0168035862724382E+11, 3.4174763455073773E+11, 4.4631581874197131E+11 };
    static const double cs[6] = { -0.001910444077728, 0.00084171387781295,
        -0.00059523799130430121, 0.0007936507935003503, -0.0027777777777776816,
        0.083333333333333329 };
    double r, t, y;
    int i;
    if (isnan(x) || x < 0.0) {
        return x < 0.0 ? INFINITY : x;
    }
    if (x > 2.55E+305) {
        return INFINITY;
    }
    if (x <= EPS) {
        return -log(x);
    }
    if (x <= 0.5) {
        t = 1.0;
        r = 0.0;
        for (i = 0; i < 8; i++) {
            r = r * x + p1[i];
            t = t * x + q1[i];
        }
        return -log(x) + x * (x * (r / t) + -0.57721566490153287);
    }
    if (x <= 0.6796875) {
        y = (x - 0.5) - 0.5;
        t = 1.0;
        r = 0.0;
        for (i = 0; i < 8; i++) {
            r = r * y + p2[i];
            t = t * y + q2[i];
        }
        return -log(x) + y * (y * (r / t) + 0.42278433509846713);
    }
    if (x == floor(x) && x <= 100.0) {
        return LGTAB[(int)x - 1];
    }
    if (x <= 1.5) {
        y = (x - 0.5) - 0.5;
        t = 1.0;
        r = 0.0;
        for (i = 0; i < 8; i++) {
            r = r * y + p1[i];
            t = t * y + q1[i];
        }
        return y * (y * (r / t) + -0.57721566490153287);
    }
    if (x <= 4.0) {
        y = x - 2.0;
        t = 1.0;
        r = 0.0;
        for (i = 0; i < 8; i++) {
            r = r * y + p2[i];
            t = t * y + q2[i];
        }
        return y * (y * (r / t) + 0.42278433509846713);
    }
    if (x <= 12.0) {
        y = x - 4.0;
        t = -1.0;
        r = 0.0;
        for (i = 0; i < 8; i++) {
            r = r * y + p4[i];
            t = t * y + q4[i];
        }
        return y * (r / t) + 1.791759469228055;
    }
    if (x <= 2.25E+76) {
        r = 0.0057083835261;
        t = 1.0 / (x * x);
        for (i = 0; i < 6; i++) {
            r = r * t + cs[i];
        }
        r /= x;
    } else {
        r = 0.0;
    }
    t = log(x);
    return ((r + 0.91893853320467278) - 0.5 * t) + x * (t - 1.0);
}

/* ---- psi (polygamma) ---------------------------------------------------------- */

static const double BERN[22] = { 1.0, -0.5, 0.16666666666666666, -0.033333333333333333,
    0.023809523809523808, -0.033333333333333333, 0.07575757575757576,
    -0.2531135531135531, 1.1666666666666667, -7.0921568627450977,
    54.971177944862156, -529.12424242424242, 6192.123188405797,
    -86580.253113553117, 1.4255171666666667E+6, -2.7298231067816094E+7,
    6.015808739006424E+8, -1.5116315767092157E+10, 4.2961464306116669E+11,
    -1.3711655205088332E+13, 4.8833231897359319E+14, -1.9296579341940068E+16 };

/* asymptotic sum of the scaled polygamma function of order n at x >= xmin */
static double psi_asym(double x, double xln, int n)
{
    double tt = 0.5 / x, tst = EPS * tt, rx2 = 1.0 / (x * x), t, s, tk = 2.0, trm;
    int k;
    t = (double)(n + 1) * (0.5 * rx2);
    if (n == 0) {
        t = 0.5 * rx2;
    }
    s = t / 6.0;
    if (s >= tst) {
        for (k = 0; k < 19; k++) {
            t = t * (((tk + n) + 1.0) / (tk + 1.0)) * ((tk + n) / (tk + 2.0)) * rx2;
            trm = t * BERN[k + 3];
            if (fabs(trm) < tst) {
                break;
            }
            s += trm;
            tk += 2.0;
        }
    }
    if (n == 0) {
        return (s + tt) * exp(-(0.0 * xln));
    }
    return (s + (tt + 1.0 / n)) * exp(-((double)n * xln));
}

static double psi0_r(double x0)
{
    double x = x0, xln, s;
    int inc = 0, k;
    if (x < 0.0 || isnan(x)) {
        return NAN;
    }
    if (x == 0.0) {
        return -INFINITY;
    }
    if (isinf(x)) {
        return INFINITY;
    }
    if (x < EPS) {
        return -(1.0 / x);
    }
    xln = log(x);
    if (x < 9.0) {
        inc = 9 - (int)floor(x);
        x += (double)inc;
        xln = log(x);
    }
    s = psi_asym(x, xln, 0);
    for (k = 0; k < inc; k++) {
        s += 1.0 / (x0 + (double)((inc - k) - 1));
    }
    return -(s - xln);
}

static double psi1_r(double x0)
{
    double x = x0, xln, s, xt;
    int j, k;
    if (x < 0.0 || isnan(x)) {
        return NAN;
    }
    if (x == 0.0 || isinf(x)) {
        return INFINITY;
    }
    if (x < EPS) {
        return pow(x, -2.0);
    }
    xln = log(x);
    xt = exp(-36.727465650979688 - fmin(0.0, xln));
    xt = x * (1.0 - xt) / xt;
    if (10.0 - x > 7.0 && xt < 15.0) {
        s = exp(-(2.0 * xln));
        j = (int)(xt + 1.0);
        for (k = 0; k < j; k++) {
            x++;
            s += pow(x, -2.0);
        }
        return s;
    }
    j = 0;
    if (x < 10.0) {
        j = 10 - (int)floor(x);
        x += (double)j;
        xln = log(x);
    }
    s = psi_asym(x, xln, 1);
    for (k = 0; k < j; k++) {
        s += pow(x0 + (double)(j - 1 - k), -2.0);
    }
    return s;
}

/* order n >= 2: (-1)^(n+1) n! sum (x+k)^-(n+1) via shift to x >= 10 + n
   and the asymptotic expansion */
static double psin_r(int n, double x0)
{
    double x = x0, xln, s, fact = 1.0;
    int j = 0, k;
    if (x < 0.0 || isnan(x)) {
        return NAN;
    }
    for (k = 2; k <= n; k++) {
        fact *= k;
    }
    if (x == 0.0) {
        return (n % 2) ? INFINITY : -INFINITY;
    }
    if (isinf(x)) {
        return 0.0;
    }
    if (x < 10.0 + n) {
        j = (int)(10 + n) - (int)floor(x);
        x += (double)j;
    }
    xln = log(x);
    s = psi_asym(x, xln, n);
    for (k = 0; k < j; k++) {
        s += pow(x0 + (double)(j - 1 - k), -(double)(n + 1));
    }
    s *= fact;
    return (n % 2) ? s : -s;
}

/* ---- gammainc --------------------------------------------------------------- */

static const double STIRLERR[31] = { 0.0, 0.15342640972002736, 0.081061466795327261,
    0.054814121051917651, 0.0413406959554093, 0.033162873519936291,
    0.027677925684998338, 0.023746163656297496, 0.020790672103765093,
    0.018488450532673187, 0.016644691189821193, 0.015134973221917378,
    0.013876128823070748, 0.012810465242920227, 0.01189670994589177,
    0.011104559758206917, 0.010411265261972096, 0.0097994161261588039,
    0.0092554621827127329, 0.0087687001341393862, 0.00833056343336287,
    0.00793411456431402, 0.0075736754879518406, 0.007244554301320383,
    0.00694284010720953, 0.0066652470327076821, 0.0064089941880042071,
    0.0061717122630394576, 0.0059513701127588475, 0.0057462165130101155,
    0.0055547335519628011 };

static double exp_times(double logpax, double f)
{
    if (logpax < 709.782712893384) {
        return exp(logpax) * f;
    }
    return exp(logpax + log(f));
}

/* regularized incomplete gamma P(x,a) (upper == 0) or Q(x,a), x >= 0.
   la = log(a), lgap1 = gammaln(a+1) */
static double gammainc_k(double x, double a, double la, double lgap1, int upper)
{
    double st, d, s, D0, logpax, r;
    if (!(a > 0.0)) {
        if (a == 0.0) {
            return x == x ? (upper ? 0.0 : 1.0) : NAN;
        }
        return NAN;
    }
    if (!(x > 0.0)) {
        return x == 0.0 ? (upper ? 1.0 : 0.0) : NAN;
    }
    if (isinf(a)) {
        return isinf(x) ? NAN : (upper ? 1.0 : 0.0);
    }
    if (isinf(x)) {
        return upper ? 0.0 : 1.0;
    }
    /* Stirling error term */
    if (a <= 15.0) {
        double a2 = 2.0 * a;
        if (a2 == floor(a2)) {
            st = STIRLERR[(int)(a2 + 1.0) - 1];
        } else {
            st = ((lgap1 - (a + 0.5) * la) + a) - 0.91893853320467267;
        }
    } else {
        double a2 = a * a;
        st = ((((0.00084175084175084171 / a2 + -0.00059523809523809529) / a2 +
                0.00079365079365079365) / a2 + -0.0027777777777777779) / a2 +
              0.083333333333333329) / a;
    }
    /* D0 = a*log(a/x) + x - a, with a series near x = a */
    d = a - x;
    s = a + x;
    if (fabs(d) > 0.1 * s) {
        if (a < REALMIN * x) {
            D0 = x;
        } else if (x < 1.0 && a > REALMAX * x) {
            D0 = (a * la - a * log(x)) - a;
        } else {
            D0 = (a * log(a / x) + x) - a;
        }
    } else {
        double t = x / a, v = (1.0 - t) / (t + 1.0), vsq = v * v, old, term, dj = 3.0;
        D0 = d * v;
        old = D0;
        term = 2.0 * (a * v);
        for (;;) {
            term *= vsq;
            D0 += term / dj;
            if (D0 == old) {
                break;
            }
            old = D0;
            dj += 2.0;
        }
    }
    logpax = (-0.5 * (la + 1.8378770664093453) - st) - D0;
    if (x > 1.0E+6) {
        double sx = sqrt(x), t = fabs(d - 1.0) / sx, t2 = t * t, c0, c1, c2, c3, f;
        if (t < 15.0) {
            c0 = erfc_cheb(0.70710678118654746 * t) * 2.5066282746310002 * exp(0.5 * t2);
            c1 = (c0 * ((t2 - 3.0) * t) - (t2 - 4.0)) / 6.0;
            c2 = (c0 * ((t2 * t2 - 9.0) * t2 + 6.0) - ((t2 - 1.0) * t2 - 6.0) * t) / 72.0;
            c3 = (c0 * (((((5.0 * t2 + 45.0) * t2 - 81.0) * t2 - 315.0) * t2 + 270.0) * t) -
                  ((((5.0 * t2 + 40.0) * t2 - 111.0) * t2 - 174.0) * t2 + 192.0)) / 6480.0;
        } else {
            c0 = (((3.0 - 15.0 / t2) / t2 + -1.0) / t2 + 1.0) / t;
            c1 = (((25.0 - 210.0 / t2) / t2 + -4.0) / t2 + 1.0) / t2;
            c2 = (((130.0 - 1750.0 / t2) / t2 + -11.0) / t2 + 1.0) / (t2 * t);
            c3 = (((546.0 - 11368.0 / t2) / t2 + -26.0) / t2 + 1.0) / (t2 * t2);
        }
        if (x < a - 1.0) {
            f = a * (((c0 / sx - c1 / x) + c2 / (x * sx)) - c3 / (x * x));
            r = exp_times(logpax, f);
            return upper ? 1.0 - r : r;
        }
        f = a * (((c0 / sx + c1 / x) + c2 / (x * sx)) + c3 / (x * x));
        r = exp_times(logpax, f);
        return upper ? r : 1.0 - r;
    }
    if (upper && x < 1.0 && a < 1.0) {
        /* Q via the series of P without cancellation */
        double fac = a * -x, sum, n = 2.0, term, lx, ex;
        sum = fac / (a + 1.0);
        for (;;) {
            fac = -x * fac / n;
            term = fac / (a + n);
            sum += term;
            if (fabs(term) <= fabs(sum) * EPS) {
                break;
            }
            n++;
        }
        lx = a * log(x) - lgap1;
        ex = exp(lx);
        if (!(ex == 1.0)) {
            if (ex - 1.0 == -1.0) {
                lx = -1.0;
            } else {
                lx = (ex - 1.0) * lx / log(ex);
            }
        }
        r = -((sum + lx) + sum * lx);
        return r < 0.0 ? 0.0 : r;
    }
    if (x < a || x < 1.0) {
        /* power series for P */
        double n = 1.0, fac, sum = 0.0;
        int i, cnt;
        if (!(x < a) && a < REALMIN && x > REALMAX * a) {
            return upper ? 0.0 : 1.0;
        }
        if (x > EPS * a) {
            fac = x / a;
            n = 2.0;
            for (;;) {
                fac = x * fac / (a + (n - 1.0));
                if (fac < EPS) {
                    break;
                }
                n++;
            }
        }
        cnt = (int)(((-1.0 - (n - 1.0)) + 1.0) / -1.0);
        for (i = 0; i < cnt; i++) {
            sum = x * (sum + 1.0) / (a + ((n - 1.0) + -(double)i));
        }
        sum++;
        r = exp_times(logpax, sum);
        if (r > 1.0) {
            r = 1.0;
        }
        return upper ? 1.0 - r : r;
    }
    {
        /* Q by an asymptotic series or a continued fraction */
        double fac = 1.0, n = 1.0, sum, af;
        int i, ia, cnt, conv = 0;
        int lim = (int)floor(s);
        for (;;) {
            ia = (int)n;
            if (ia > lim) {
                break;
            }
            fac = (a - n) * fac / x;
            if (fabs(fac) < EPS) {
                conv = 1;
                break;
            }
            n++;
        }
        if (conv) {
            sum = 1.0;
        } else {
            ia = (int)floor(a);
            af = a - (double)ia;
            if (af == 0.0) {
                sum = 1.0;
                n = ia;
            } else if (af == 0.5) {
                double z = 0.70710678118654746 * sqrt(2.0 * x);
                sum = sqrt(3.1415926535897931 * x) * exp(x) * (2.0 * erfc_cheb(z));
                n = (double)ia + 1.0;
            } else {
                double A0 = 1.0, A1 = x, B0 = 0.0, B1 = 1.0, rb = 1.0 / x, k = 1.0, g, gold = 0.0;
                g = rb;
                while (fabs(g - gold) > EPS * g) {
                    double tmp;
                    gold = g;
                    tmp = k - af;
                    A0 = (A1 + A0 * tmp) * rb;
                    B0 = (B1 + B0 * tmp) * rb;
                    tmp = k * rb;
                    A1 = x * A0 + tmp * A1;
                    B1 = x * B0 + tmp * B1;
                    rb = 1.0 / A1;
                    g = B1 * rb;
                    k++;
                }
                sum = g * x;
                n = (double)ia + 1.0;
            }
        }
        cnt = (int)(((-1.0 - (n - 1.0)) + 1.0) / -1.0);
        for (i = 0; i < cnt; i++) {
            sum = (a - ((n - 1.0) + -(double)i)) * sum / x + 1.0;
        }
        sum = sum * a / x;
        r = exp_times(logpax, sum);
        if (r > 1.0) {
            r = 1.0;
        }
        return upper ? r : 1.0 - r;
    }
}

/* ---- gammaincinv ------------------------------------------------------------- */

/* inverse of the standard normal cdf (Wichura AS241) */
static double norminv_as241(double p)
{
    double q = p - 0.5, r;
    if (p <= 0.0) {
        return p == 0.0 ? -INFINITY : NAN;
    }
    if (p >= 1.0) {
        return p == 1.0 ? INFINITY : NAN;
    }
    if (fabs(q) <= 0.425) {
        r = 0.180625 - q * q;
        return q * (((((((2509.0809287301227 * r + 33430.575583588128) * r +
                         67265.7709270087) * r + 45921.95393154987) * r +
                       13731.693765509461) * r + 1971.5909503065513) * r +
                     133.14166789178438) * r + 3.3871328727963665) /
               (((((((5226.4952788528544 * r + 28729.085735721943) * r +
                     39307.895800092709) * r + 21213.794301586597) * r +
                   5394.1960214247511) * r + 687.18700749205789) * r +
                 42.313330701600911) * r + 1.0);
    }
    r = q < 0.0 ? sqrt(-log(p)) : sqrt(-log(1.0 - p));
    if (r <= 5.0) {
        r -= 1.6;
        r = (((((((0.00077454501427834139 * r + 0.022723844989269184) * r +
                  0.24178072517745061) * r + 1.2704582524523684) * r +
                3.6478483247632045) * r + 5.769497221460691) * r +
              4.6303378461565456) * r + 1.4234371107496835) /
            (((((((1.0507500716444169E-9 * r + 0.00054759380849953455) * r +
                  0.015198666563616457) * r + 0.14810397642748008) * r +
                0.6897673349851) * r + 1.6763848301838038) * r +
              2.053191626637759) * r + 1.0);
    } else {
        r -= 5.0;
        r = (((((((2.0103343992922881E-7 * r + 2.7115555687434876E-5) * r +
                  0.0012426609473880784) * r + 0.026532189526576124) * r +
                0.29656057182850487) * r + 1.7848265399172913) * r +
              5.4637849111641144) * r + 6.6579046435011033) /
            (((((((2.0442631033899397E-15 * r + 1.4215117583164459E-7) * r +
                  1.8463183175100548E-5) * r + 0.00078686913114561329) * r +
                0.014875361290850615) * r + 0.13692988092273581) * r +
              0.599832206555888) * r + 1.0);
    }
    return q < 0.0 ? -r : r;
}

static double gammaincinv_k(double p, double a, int upper)
{
    double la, lga, lgap1, nu, pl, l1mp, z, fold, f, tol, lo = 0.0, hi = REALMAX, zold;
    int sgn, i;
    if (!(a > 0.0)) {
        return (a == 0.0 && p >= 0.0 && p <= 1.0) ? 0.0 : NAN;
    }
    if (!(0.0 < p && p < 1.0)) {
        if (p == 0.0) {
            return upper ? INFINITY : 0.0;
        }
        if (p == 1.0) {
            return upper ? 0.0 : INFINITY;
        }
        return NAN;
    }
    if (isinf(a)) {
        return INFINITY;
    }
    la = log(a);
    lga = gammaln_r(a);
    lgap1 = gammaln_r(a + 1.0);
    if (isinf(lga)) {
        return a;
    }
    nu = 2.0 * a;
    if (p > 0.5) {
        p = 1.0 - p;
        upper = !upper;
    }
    if (upper) {
        pl = 1.0 - p;
        if (pl == 1.0) {
            pl = 0.9999999999999778;
        }
        l1mp = log(p);
    } else {
        pl = p;
        l1mp = log1m(p);
    }
    /* starting value */
    if (nu < -1.24 * log(pl)) {
        z = pow(pl * exp(lgap1 + a * 0.693147180559945), 1.0 / a);
        if (z < 2.2250738585072014E-306) {
            z = 2.2250738585072014E-306;
        }
    } else if (nu <= 0.32) {
        z = 0.4;
        for (i = 0; i < 200; i++) {
            double p1, r;
            zold = z;
            p1 = z * (z + 4.67) + 1.0;
            r = z * (z * (z + 6.66) + 6.73);
            z -= (1.0 - exp(((l1mp + lga) + 0.5 * z) + (a - 1.0) * 0.693147180559945) * r / p1) /
                 (((2.0 * z + 4.67) / p1 + -0.5) - (z * (3.0 * z + 13.32) + 6.73) / r);
            if (fabs(zold - z) < 0.01 * z) {
                break;
            }
        }
    } else {
        double c = 0.222222 / nu, r = norminv_as241(pl);
        z = (r * sqrt(c) + 1.0) - c;
        z *= nu * z * z;
        if (z > 2.2 * nu + 6.0) {
            z = -2.0 * ((l1mp - (a - 1.0) * log(0.5 * z)) + lga);
        }
    }
    z = 0.5 * z;
    /* safeguarded Newton */
    fold = INFINITY;
    zold = INFINITY;
    tol = p > 1.0021E-294 ? 2.2204460492503131E-14 * p : 2.2251089859537388E-308;
    sgn = upper ? -1 : 1;
    for (i = 0; i < 1000;) {
        f = (double)sgn * (gammainc_k(z, a, la, lgap1, upper) - p);
        if (f * fold < 0.0 && fabs(fold) <= fabs(f)) {
            z = 0.5 * z + 0.5 * zold;
            f = (double)sgn * (gammainc_k(z, a, la, lgap1, upper) - p);
        }
        if (f > 0.0) {
            hi = z;
        } else {
            lo = z;
        }
        if (fabs(f) < tol || fabs(z - zold) < EPS * z + REALMIN) {
            break;
        }
        zold = z;
        fold = f;
        if (i < 500) {
            z *= 1.0 - f / (z * exp(((a - 1.0) * log(z) - z) - lga) + f * ((z + 1.0) - a) / 2.0);
            if (z <= lo) {
                if (lo == 0.0) {
                    if (fabs((double)upper - p) <
                        fabs(gammainc_k(REALMIN, a, la, lgap1, upper) - p)) {
                        z = 0.0;
                        break;
                    }
                    lo = REALMIN;
                }
                z = 0.99 * lo + 0.01 * hi;
            } else if (z >= hi) {
                z = 0.01 * lo + 0.99 * hi;
            }
            i++;
        } else {
            if (1.0E+8 * lo < hi) {
                double zt = 1.0E+8 * lo, ft;
                ft = (double)sgn * (gammainc_k(zt, a, la, lgap1, upper) - p);
                if (ft > 0.0) {
                    hi = zt;
                } else {
                    lo = zt;
                }
            }
            z = 0.5 * lo + 0.5 * hi;
            i++;
        }
    }
    return z;
}

/* ---- betainc, betaincinv ---------------------------------------------------- */

static double betainc_cf(double x, double a, double b)
{
    double apb = a + b, C = 1.0, Dinv = 1.0 - apb * x / (a + 1.0), y, yold, d, dt;
    int m;
    y = 1.0 / Dinv;
    for (m = 0; m < 1000; m++) {
        int twom = (m + 1) << 1;
        yold = y;
        dt = a + (double)twom;
        d = ((double)m + 1.0) * (b - ((double)m + 1.0)) * x / (((a - 1.0) + (double)twom) * dt);
        C = d / C + 1.0;
        Dinv = d / Dinv + 1.0;
        y *= C / Dinv;
        d = -(a + ((double)m + 1.0)) * (apb + ((double)m + 1.0)) * x / (dt * ((a + 1.0) + (double)twom));
        C = d / C + 1.0;
        Dinv = d / Dinv + 1.0;
        y *= C / Dinv;
        if (fabs(y - yold) < 2.2204460492503131E-15) {
            return y;
        }
    }
    return NAN;
}

static double betainc_k(double x, double a, double b, double lbeta, int upper)
{
    double r, lx, l1x, w1, w2, z;
    int nanr = 0;
    if (!(a >= 0.0) || !(b >= 0.0)) {
        return NAN;
    }
    if (!(0.0 < x && x < 1.0)) {
        if (x == 0.0) {
            return upper;
        }
        if (x == 1.0) {
            return 1.0 - upper;
        }
        return NAN;
    }
    if (a == 0.0) {
        return b > 0.0 ? 1.0 - upper : NAN;
    }
    if (b == 0.0) {
        return upper;
    }
    if (isinf(a)) {
        return isinf(b) ? NAN : upper;
    }
    if (isinf(b)) {
        return 1.0 - upper;
    }
    if (a + b < 1.0E+7) {
        lx = log(x);
        l1x = log1m(x);
        if (x < (a + 1.0) / ((a + b) + 2.0)) {
            r = exp(((a * lx + b * l1x) - log(a)) - lbeta) * betainc_cf(x, a, b);
            if (upper) {
                r = 1.0 - r;
            }
        } else {
            r = exp(((a * lx + b * l1x) - log(b)) - lbeta) * betainc_cf(1.0 - x, b, a);
            if (!upper) {
                r = 1.0 - r;
            }
        }
        if (r == r) {
            return r;
        }
        nanr = 1;
    }
    (void)nanr;
    w1 = pow(b * x, 0.33333333333333331);
    w2 = pow(a * (1.0 - x), 0.33333333333333331);
    if (((a + b) - 1.0) * (1.0 - x) > 0.8) {
        z = 3.0 * ((1.0 - 1.0 / (9.0 * b)) * w1 - (1.0 - 1.0 / (9.0 * a)) * w2) /
            sqrt(w1 * w1 / b + w2 * w2 / a);
        z = 0.70710678118654746 * (upper ? z : -z);
        r = erfc_cheb(z);
        if (z < 0.0) {
            r = 1.0 - r;
        }
        return r;
    }
    return gammainc_k(0.5 * (((a + b) - 1.0) * (3.0 - x) - (b - 1.0)) * (1.0 - x), b, log(b),
                      gammaln_r(b), !upper);
}

static double betaincinv_k(double p, double a, double b, int upper)
{
    double lbeta, pl, r, y, t, h, z, fold, zold, tol, lo, hi, f;
    int sgn, i;
    if (!(a >= 0.0) || !(b >= 0.0)) {
        return NAN;
    }
    if (!(0.0 < p && p < 1.0)) {
        if (p == 0.0) {
            return upper ? 1.0 : 0.0;
        }
        if (p == 1.0) {
            return upper ? 0.0 : 1.0;
        }
        return NAN;
    }
    if (p > 0.5) {
        p = 1.0 - p;
        upper = !upper;
    }
    if (a == 0.0) {
        return b > 0.0 ? 0.0 : NAN;
    }
    if (b == 0.0) {
        return 1.0;
    }
    if (isinf(a)) {
        return isinf(b) ? NAN : 1.0;
    }
    if (isinf(b)) {
        return 0.0;
    }
    lbeta = (gammaln_r(a) + gammaln_r(b)) - gammaln_r(a + b);
    if (upper) {
        pl = 1.0 - p;
        if (pl == 1.0) {
            pl = 0.9999999999999778;
        }
    } else {
        pl = p;
    }
    /* starting value (AS 109) */
    r = sqrt(-2.0 * log(pl));
    y = r - (0.27061 * r + 2.30753) / ((0.04481 * r + 0.99229) * r + 1.0);
    if (a > 1.0 && b > 1.0) {
        double s1, s2;
        r = (y * y - 3.0) / 6.0;
        s1 = 1.0 / (2.0 * a - 1.0);
        s2 = 1.0 / (2.0 * b - 1.0);
        h = 2.0 / (s1 + s2);
        z = a / (a + b * exp(2.0 * (y * sqrt(h + r) / h -
                                    (s2 - s1) * ((r + 0.83333333333333337) - 2.0 / (3.0 * h)))));
    } else {
        r = 2.0 * b;
        t = 1.0 / (9.0 * b);
        t = (1.0 - t) + y * sqrt(t);
        t *= r * t * t;
        if (t > 0.0) {
            t = ((4.0 * a + r) - 2.0) / t;
            if (t > 1.0) {
                z = 1.0 - 2.0 / (t + 1.0);
            } else {
                z = exp((log(pl * a) + lbeta) / a);
            }
        } else {
            z = 1.0 - exp((log((1.0 - pl) * b) + lbeta) / b);
        }
    }
    z = fmin(fmax(z, 0.0001), 0.9999);
    fold = INFINITY;
    zold = INFINITY;
    tol = p > 1.0021E-294 ? 2.2204460492503131E-14 * p : 2.2251089859537388E-308;
    sgn = upper ? -1 : 1;
    lo = 0.0;
    hi = 1.0;
    for (i = 0; i < 1000;) {
        f = (double)sgn * (betainc_k(z, a, b, lbeta, upper) - p);
        if (f * fold < 0.0 && fabs(fold) <= fabs(f)) {
            z = 0.5 * (z + zold);
            f = (double)sgn * (betainc_k(z, a, b, lbeta, upper) - p);
        }
        if (f > 0.0) {
            hi = z;
        } else {
            lo = z;
        }
        if (fabs(f) < tol || fabs(z - zold) < EPS * z + REALMIN) {
            break;
        }
        if (i < 200) {
            zold = z;
            fold = f;
            z -= f / exp(((a - 1.0) * log(z) + (b - 1.0) * log1m(z)) - lbeta);
            if (z <= lo) {
                if (lo == 0.0) {
                    if (fabs((double)upper - p) < fabs(betainc_k(REALMIN, a, b, lbeta, upper) - p)) {
                        z = 0.0;
                        break;
                    }
                    lo = REALMIN;
                }
                z = 0.99 * lo + 0.01 * hi;
            } else if (z >= hi) {
                if (hi == 1.0) {
                    if (fabs((1.0 - (double)upper) - p) <
                        fabs(betainc_k(0.99999999999999989, a, b, lbeta, upper) - p)) {
                        z = 1.0;
                        break;
                    }
                    hi = 0.99999999999999989;
                }
                z = 0.01 * lo + 0.99 * hi;
            }
        } else {
            z = 0.5 * (lo + hi);
        }
        i++;
    }
    return z;
}

/* ---- ellipke ------------------------------------------------------------------ */

static void ellipke_r(double m, double *K, double *E)
{
    double s0 = m, a0, b0, a1 = 1.0, b1, c1, w1 = 1.0, i1 = 0.0;
    if (m == 1.0) {
        *K = INFINITY;
        *E = 1.0;
        return;
    }
    if (!(m >= 0.0 && m <= 1.0)) {
        *K = NAN;
        *E = NAN;
        return;
    }
    a0 = 1.0;
    b0 = sqrt(1.0 - m);
    while (w1 > EPS) {
        a1 = (a0 + b0) / 2.0;
        b1 = sqrt(a0 * b0);
        c1 = (a0 - b0) / 2.0;
        i1++;
        w1 = pow(2.0, i1) * c1 * c1;
        s0 += w1;
        a0 = a1;
        b0 = b1;
    }
    *K = 3.1415926535897931 / (2.0 * a1);
    *E = *K * (1.0 - s0 / 2.0);
}

/* ---- MATLAB entry points --------------------------------------------------- */

static int need_real_double(mrt_ctx *c, const char *fn, const mrt_val *x)
{
    if (x->cls != MRT_DOUBLE && x->cls != MRT_LOGICAL && x->cls != MRT_CHAR) {
        return mrt_error(c, "MATLAB:UndefinedFunction",
                         "Undefined function '%s' for input arguments of this type.", fn);
    }
    if (x->cls == MRT_DOUBLE && x->cplx) {
        (void)fn;
        return mrt_error(c, "MATLAB:specfun:notFullReal", "Input must be real and full.");
    }
    return 0;
}

typedef double (*fn1)(double);

static int ew1(mrt_ctx *c, const char *name, fn1 f, int nout, mrt_val **out, int nin,
               mrt_val *const *in)
{
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    if (need_real_double(c, name, in[0])) {
        return MRT_ERR;
    }
    y = mrt__like(c, in[0], MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n; k++) {
        mrt_re(y)[k] = f(mrt__getd(in[0], k));
    }
    return mrt__ret(out, y);
}

int mrt_bi_erf(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return ew1(c, "erf", erf_r, nout, out, nin, in); }
int mrt_bi_erfc(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return ew1(c, "erfc", erfc_r, nout, out, nin, in); }
int mrt_bi_erfcx(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return ew1(c, "erfcx", erfcx_r, nout, out, nin, in); }
int mrt_bi_erfinv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return ew1(c, "erfinv", erfinv_r, nout, out, nin, in); }
int mrt_bi_erfcinv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return ew1(c, "erfcinv", erfcinv_r, nout, out, nin, in); }

int mrt_bi_gammaln(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_int k;
    MRT_ARGS(1, 1, 1);
    if (need_real_double(c, "gammaln", in[0])) {
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n; k++) {
        if (mrt__getd(in[0], k) < 0.0) {
            return mrt_error(c, "MATLAB:gammaln:NegativeArg", "Input must be nonnegative.");
        }
    }
    return ew1(c, "gammaln", gammaln_r, nout, out, nin, in);
}

/* common size of element-wise inputs: equal sizes or scalars */
static const mrt_val *common_shape(mrt_ctx *c, const char *id, int n, mrt_val *const *v)
{
    const mrt_val *s = v[0];
    int i, j;
    for (i = 0; i < n; i++) {
        if (v[i]->n != 1) {
            s = v[i];
            break;
        }
    }
    for (i = 0; i < n; i++) {
        if (v[i]->n == 1) {
            continue;
        }
        if (v[i]->nd != s->nd) {
            goto bad;
        }
        for (j = 0; j < s->nd; j++) {
            if (v[i]->dim[j] != s->dim[j]) {
                goto bad;
            }
        }
    }
    return s;
bad:
    mrt_error(c, id, "Inputs must be real, full, and the same size or scalars.");
    return NULL;
}

static double elt(const mrt_val *v, mrt_int k)
{
    return mrt__getd(v, v->n == 1 ? 0 : k);
}

static int is_word(const mrt_val *v, const char *w)
{
    char buf[16];
    mrt_int k;
    if (v->cls != MRT_CHAR || v->n >= (mrt_int)sizeof(buf)) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        char ch = (char)((mrt_char *)v->data)[k];
        buf[k] = (char)(ch >= 'A' && ch <= 'Z' ? ch - 'A' + 'a' : ch);
    }
    buf[v->n] = 0;
    return strcmp(buf, w) == 0;
}

/* trailing 'lower'/'upper' option: returns 0/1, -1 when absent */
static int tail_opt(mrt_ctx *c, const char *fn, int *nin, mrt_val *const *in, int minargs)
{
    const mrt_val *v;
    if (*nin <= minargs) {
        return -1;
    }
    v = in[*nin - 1];
    if (v->cls != MRT_CHAR) {
        return -1;
    }
    (*nin)--;
    if (is_word(v, "upper")) {
        return 1;
    }
    if (is_word(v, "lower")) {
        return 0;
    }
    mrt_error(c, "MATLAB:gammainc:InvalidTailArg", "Tail must be 'lower' or 'upper'.");
    (void)fn;
    return -2;
}

int mrt_bi_psi(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x;
    mrt_val *y;
    mrt_int k;
    int order = 0;
    MRT_ARGS(1, 2, 1);
    x = in[nin - 1];
    if (nin == 2) {
        double kk;
        if (in[0]->n != 1 || need_real_double(c, "psi", in[0])) {
            return mrt_error(c, "MATLAB:psi:kMustBeScalar", "K must be a nonnegative integer scalar.");
        }
        kk = mrt__getd(in[0], 0);
        if (!(kk >= 0.0) || kk != floor(kk)) {
            return mrt_error(c, "MATLAB:psi:kMustBeScalar", "K must be a nonnegative integer scalar.");
        }
        order = (int)kk;
    }
    if (need_real_double(c, "psi", x)) {
        return MRT_ERR;
    }
    y = mrt__like(c, x, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        double v = mrt__getd(x, k);
        mrt_re(y)[k] = order == 0 ? psi0_r(v) : order == 1 ? psi1_r(v) : psin_r(order, v);
    }
    return mrt__ret(out, y);
}

/* cos(pi a), sin(pi a) exact at multiples of 1/2 */
static void cs_pi(double a, double *cr, double *sr)
{
    double r = fmod(a, 2.0);
    if (r == floor(r * 2.0) / 2.0) {
        static const double C4[4] = { 1.0, 0.0, -1.0, 0.0 };
        static const double S4[4] = { 0.0, 1.0, 0.0, -1.0 };
        int q = (int)floor(fmod(r * 2.0 + 4.0, 4.0));
        *cr = C4[q];
        *sr = S4[q];
        return;
    }
    *cr = cos(3.1415926535897931 * r);
    *sr = sin(3.1415926535897931 * r);
}

int mrt_bi_gammainc(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    mrt_int k, n;
    int upper, anycx = 0;
    MRT_ARGS(2, 3, 1);
    upper = tail_opt(c, "gammainc", &nin, in, 2);
    if (upper == -2) {
        return MRT_ERR;
    }
    upper = upper == 1;
    if (need_real_double(c, "gammainc", in[0]) || need_real_double(c, "gammainc", in[1])) {
        return MRT_ERR;
    }
    s = common_shape(c, "MATLAB:gammainc:XAMismatch", 2, in);
    if (!s) {
        return MRT_ERR;
    }
    n = s->n;
    for (k = 0; k < n; k++) {
        if (elt(in[0], k) < 0.0) {
            anycx = 1;
        }
    }
    y = mrt__like(c, s, MRT_DOUBLE, anycx);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < n; k++) {
        double x = elt(in[0], k), a = elt(in[1], k), lgap1 = gammaln_r(a + 1.0), re, im = 0.0;
        if (!(x < 0.0)) {
            re = gammainc_k(x, a, log(a), lgap1, upper);
        } else if (x == -INFINITY || !(a > 0.0) || a == INFINITY) {
            re = NAN;
            im = NAN;
        } else {
            /* x < 0: P = (-x)^a e^-x / Gamma(a+1) * e^(i pi a) * sum x^k / (a+1)_k */
            double m = exp((-x + a * log(-x)) - lgap1), pr, pi_, cr, sr, term = 1.0, sum = 1.0, i = 1.0, as;
            if (a == 1.0) {
                pr = -m;
                pi_ = 0.0;
            } else {
                cs_pi(a, &cr, &sr);
                pr = m * cr;
                pi_ = m * sr;
            }
            for (;;) {
                term = term * x / (a + i);
                sum += term;
                as = fabs(sum);
                if (fabs(term) <= EPS * as) {
                    break;
                }
                i++;
            }
            if (upper) {
                re = 1.0 - as * pr;
                im = pi_ == 0.0 ? 0.0 : -(pi_ * as);
                if (pi_ == 0.0) {
                    im = 0.0;
                } else {
                    im = 0.0 - pi_ * as;
                }
            } else {
                re = as * pr;
                im = pi_ == 0.0 ? 0.0 : as * pi_;
            }
        }
        if (anycx) {
            mrt_cx(y)[2 * k] = re;
            mrt_cx(y)[2 * k + 1] = im;
        } else {
            mrt_re(y)[k] = re;
        }
    }
    if (anycx && mrt_clean_complex(c, &y)) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_gammaincinv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    mrt_int k;
    int upper;
    MRT_ARGS(2, 3, 1);
    upper = tail_opt(c, "gammaincinv", &nin, in, 2);
    if (upper == -2) {
        return MRT_ERR;
    }
    upper = upper == 1;
    if (need_real_double(c, "gammaincinv", in[0]) || need_real_double(c, "gammaincinv", in[1])) {
        return MRT_ERR;
    }
    s = common_shape(c, "MATLAB:gammaincinv:YAMismatch", 2, in);
    if (!s) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        double p = elt(in[0], k);
        if (!(p >= 0.0 && p <= 1.0)) {
            return mrt_error(c, "MATLAB:gammaincinv:InvalidY",
                             "Y must be in the closed interval [0,1].");
        }
    }
    y = mrt__like(c, s, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        mrt_re(y)[k] = gammaincinv_k(elt(in[0], k), elt(in[1], k), upper);
    }
    return mrt__ret(out, y);
}

static int beta_common(mrt_ctx *c, int ln, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    mrt_int k;
    const char *fn = ln ? "betaln" : "beta";
    MRT_ARGS(2, 2, 1);
    if (need_real_double(c, fn, in[0]) || need_real_double(c, fn, in[1])) {
        return MRT_ERR;
    }
    s = common_shape(c, "MATLAB:beta:ZWMismatch", 2, in);
    if (!s) {
        return MRT_ERR;
    }
    y = mrt__like(c, s, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        double a = elt(in[0], k), b = elt(in[1], k);
        double v = (gammaln_r(a) + gammaln_r(b)) - gammaln_r(a + b);
        mrt_re(y)[k] = ln ? v : exp(v);
    }
    return mrt__ret(out, y);
}

int mrt_bi_beta(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return beta_common(c, 0, nout, out, nin, in); }
int mrt_bi_betaln(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{ return beta_common(c, 1, nout, out, nin, in); }

int mrt_bi_betainc(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    mrt_int k;
    int upper, i;
    MRT_ARGS(3, 4, 1);
    upper = tail_opt(c, "betainc", &nin, in, 3);
    if (upper == -2) {
        return MRT_ERR;
    }
    upper = upper == 1;
    for (i = 0; i < 3; i++) {
        if (need_real_double(c, "betainc", in[i])) {
            return MRT_ERR;
        }
    }
    s = common_shape(c, "MATLAB:betainc:XAAndBSizeMismatch", 3, in);
    if (!s) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        double x = elt(in[0], k);
        if (x < 0.0 || x > 1.0) {
            return mrt_error(c, "MATLAB:betainc:XOutOfRange", "X must be in the interval [0,1].");
        }
    }
    y = mrt__like(c, s, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        double x = elt(in[0], k), a = elt(in[1], k), b = elt(in[2], k);
        double lbeta = (gammaln_r(a) + gammaln_r(b)) - gammaln_r(a + b);
        mrt_re(y)[k] = betainc_k(x, a, b, lbeta, upper);
    }
    return mrt__ret(out, y);
}

int mrt_bi_betaincinv(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *s;
    mrt_val *y;
    mrt_int k;
    int upper, i;
    MRT_ARGS(3, 4, 1);
    upper = tail_opt(c, "betaincinv", &nin, in, 3);
    if (upper == -2) {
        return MRT_ERR;
    }
    upper = upper == 1;
    for (i = 0; i < 3; i++) {
        if (need_real_double(c, "betaincinv", in[i])) {
            return MRT_ERR;
        }
    }
    s = common_shape(c, "MATLAB:betaincinv:XAAndBSizeMismatch", 3, in);
    if (!s) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        double p = elt(in[0], k);
        if (!(p >= 0.0 && p <= 1.0)) {
            return mrt_error(c, "MATLAB:betaincinv:InvalidY",
                             "Y must be in the closed interval [0,1].");
        }
    }
    y = mrt__like(c, s, MRT_DOUBLE, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < s->n; k++) {
        mrt_re(y)[k] = betaincinv_k(elt(in[0], k), elt(in[1], k), elt(in[2], k), upper);
    }
    return mrt__ret(out, y);
}

int mrt_bi_ellipke(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *K, *E;
    mrt_int k;
    MRT_ARGS(1, 2, 2);
    if (need_real_double(c, "ellipke", in[0])) {
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n; k++) {
        double m = mrt__getd(in[0], k);
        if (m < 0.0 || m > 1.0) {
            return mrt_error(c, "MATLAB:ellipke:MOutOfRange", "M must be in the range 0 <= M <= 1.");
        }
    }
    K = mrt__like(c, in[0], MRT_DOUBLE, 0);
    E = mrt__like(c, in[0], MRT_DOUBLE, 0);
    if (!K || !E) {
        mrt_free(K);
        mrt_free(E);
        return MRT_ERR;
    }
    for (k = 0; k < in[0]->n; k++) {
        ellipke_r(mrt__getd(in[0], k), &mrt_re(K)[k], &mrt_re(E)[k]);
    }
    out[0] = K;
    if (nout > 1) {
        out[1] = E;
    } else {
        mrt_free(E);
    }
    return 0;
}

/* eps of a value, used by library code (expint) */
double mrt__eps_of(double x)
{
    return eps_of(x);
}
