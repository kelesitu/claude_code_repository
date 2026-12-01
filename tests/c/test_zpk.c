/*
 * test_zpk.c - unit tests for ctrl_zpk (I/O of the realization against a
 * direct evaluation of k*prod(s-z)/prod(s-p); exact MATLAB agreement is
 * checked by tests/py/ref_check.py).
 */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "ctrl/ctrl_zpk.h"

static int g_fail = 0, g_checks = 0;
#define CHECK(cond, ...) do { ++g_checks; if (!(cond)) { ++g_fail; \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)
#define OK(expr) do { int st_ = (expr); ++g_checks; if (st_ != CTRL_OK) { ++g_fail; \
    printf("FAIL %s:%d: %s -> %s\n", __FILE__, __LINE__, #expr, ctrl_status_str(st_)); } } while (0)

static unsigned char g_buf[1 << 20];

static ctrl_cplx cx(double re, double im) { ctrl_cplx c; c.re = re; c.im = im; return c; }
static ctrl_cplx cmul(ctrl_cplx a, ctrl_cplx b) { return cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static ctrl_cplx cdiv(ctrl_cplx a, ctrl_cplx b) { double d = b.re * b.re + b.im * b.im;
    return cx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); }

/* k*prod(s - z)/prod(s - p) */
static ctrl_cplx zpk_eval(const ctrl_cplx *z, int nz, const ctrl_cplx *p, int np, double k, ctrl_cplx s)
{
    ctrl_cplx num = cx(k, 0), den = cx(1, 0);
    int i;
    for (i = 0; i < nz; ++i) num = cmul(num, cx(s.re - z[i].re, s.im - z[i].im));
    for (i = 0; i < np; ++i) den = cmul(den, cx(s.re - p[i].re, s.im - p[i].im));
    return cdiv(num, den);
}

static void check_siso(const char *name, const ctrl_cplx *z, int nz, const ctrl_cplx *p, int np,
                       double k, int expect_order, ctrl_arena *ar)
{
    ctrl_zpk h; ctrl_ss s; ctrl_int nzl[1], npl[1]; double kk[1];
    int t;
    nzl[0] = nz; npl[0] = np; kk[0] = k;
    OK(ctrl_zpk_create(&h, 1, 1, nzl, z, npl, p, kk, 0.0, ar));
    OK(ctrl_zpk_to_ss(&s, &h, ar));
    CHECK(s.nx == expect_order, "%s: order %ld, expected %d", name, (long)s.nx, expect_order);
    for (t = 0; t < 4; ++t) {
        ctrl_cplx sv = cx(0.1 * t, 0.37 + 1.3 * t), H, ref;
        ctrl_ss_evalfr(&H, &s, sv, ar);
        ref = zpk_eval(z, nz, p, np, k, sv);
        CHECK(hypot(H.re - ref.re, H.im - ref.im) < 1e-11 * (1 + hypot(ref.re, ref.im)),
              "%s: I/O mismatch at point %d", name, t);
    }
}

int main(void)
{
    ctrl_arena ar;
    ctrl_arena_init(&ar, g_buf, sizeof g_buf);
    {   /* real poles, no zeros: MATLAB cascade [-0.5 1 0; 0 -2 1; 0 0 -7] */
        ctrl_cplx p[3]; ctrl_zpk h; ctrl_ss s; ctrl_int nz[1] = {0}, np[1] = {3}; double k[1] = {1.5};
        p[0] = cx(-7, 0); p[1] = cx(-0.5, 0); p[2] = cx(-2, 0);
        OK(ctrl_zpk_create(&h, 1, 1, nz, NULL, np, p, k, 0.0, &ar));
        OK(ctrl_zpk_to_ss(&s, &h, &ar));
        CHECK(s.A[0] == -0.5 && s.A[4] == -2 && s.A[8] == -7 && s.A[3] == 1 && s.A[7] == 1,
              "sorted cascade of real poles");
        CHECK(s.B[2] == 1 && s.C[0] == 1.5, "B into the input section, gain on C");
    }
    {
        ctrl_cplx z[4], p[4];
        z[0] = cx(-3, 0); z[1] = cx(1.5, 0); z[2] = cx(-2, 1); z[3] = cx(-2, -1);
        p[0] = cx(-0.5, 0); p[1] = cx(-2, 0); p[2] = cx(-1, 2); p[3] = cx(-1, -2);
        check_siso("biproper mixed", z, 4, p, 4, -0.25, 4, &ar);
        check_siso("complex pair, no zero", NULL, 0, p + 2, 2, 1.5, 2, &ar);
        check_siso("complex pair, real zero", z, 1, p + 2, 2, 1.5, 2, &ar);
        check_siso("complex pair, complex zeros", z + 2, 2, p + 2, 2, 1.5, 2, &ar);
    }
    {   /* first-fit by magnitude strands a complex zero pair (N4 finding):
         * poles c(0.29), c(0.52), r(0.85); zeros r(0.36), c(1.77), c(5.7) */
        ctrl_cplx p[5], z[5];
        p[0] = cx(0.2676, 0.1141); p[1] = cx(0.2676, -0.1141);
        p[2] = cx(-0.3218, 0.4091); p[3] = cx(-0.3218, -0.4091); p[4] = cx(-0.8511, 0);
        z[0] = cx(0.3586, 0); z[1] = cx(-1.3332, 1.1629); z[2] = cx(-1.3332, -1.1629);
        z[3] = cx(3.5704, 4.4400); z[4] = cx(3.5704, -4.4400);
        check_siso("stranded complex zero pair", z, 5, p, 5, -0.022, 5, &ar);
        check_siso("stranded, strictly proper", z, 3, p, 5, 0.7, 5, &ar);
    }
    {   /* complex zeros on two real poles -> real-pair section */
        ctrl_cplx z[2], p[4];
        z[0] = cx(-2, 1); z[1] = cx(-2, -1);
        p[0] = cx(-2, 0); p[1] = cx(-1, 2); p[2] = cx(-1, -2); p[3] = cx(-7, 0);
        check_siso("real pair with complex zeros", z, 2, p, 4, 1.5, 4, &ar);
    }
    {   /* small omega uses the [s 1; -w^2 s] form */
        ctrl_cplx p[2]; p[0] = cx(-1.2, 0.66); p[1] = cx(-1.2, -0.66);
        check_siso("small omega", NULL, 0, p, 2, 2.0, 2, &ar);
    }
    {   /* zero gain -> static zero */
        ctrl_cplx p[2]; p[0] = cx(-1, 0); p[1] = cx(-3, 0);
        check_siso("zero gain", NULL, 0, p, 2, 0.0, 0, &ar);
    }
    {   /* unpaired complex value rejected */
        ctrl_cplx p[1]; ctrl_zpk h; ctrl_int nz[1] = {0}, np[1] = {1}; double k[1] = {1};
        p[0] = cx(-1, 2);
        CHECK(ctrl_zpk_create(&h, 1, 1, nz, NULL, np, p, k, 0.0, &ar) == CTRL_E_ARG, "conjugate check");
    }
    {   /* 2x1 column with shared poles: 2 states (shared), I/O of each row */
        ctrl_cplx z[1], p[4]; ctrl_zpk h; ctrl_ss s; ctrl_int nz[2] = {0, 1}, np[2] = {2, 2};
        double k[2] = {-1.3, 0.7}; int t;
        z[0] = cx(-0.2, 0); p[0] = cx(-3, 0); p[1] = cx(-0.2205, 0); p[2] = p[0]; p[3] = p[1];
        OK(ctrl_zpk_create(&h, 2, 1, nz, z, np, p, k, 0.0, &ar));
        OK(ctrl_zpk_to_ss(&s, &h, &ar));
        CHECK(s.nx == 2, "shared poles share states (nx=%ld)", (long)s.nx);
        for (t = 0; t < 3; ++t) {
            ctrl_cplx sv = cx(0.2, 0.5 + t), H[2], r0, r1;
            ctrl_ss_evalfr(H, &s, sv, &ar);
            r0 = zpk_eval(NULL, 0, p, 2, k[0], sv);
            r1 = zpk_eval(z, 1, p + 2, 2, k[1], sv);
            CHECK(hypot(H[0].re - r0.re, H[0].im - r0.im) < 1e-12 &&
                  hypot(H[1].re - r1.re, H[1].im - r1.im) < 1e-12, "shared-pole group I/O");
        }
    }
    printf("test_zpk: %d checks, %d failures\n", g_checks, g_fail);
    return g_fail ? 1 : 0;
}
