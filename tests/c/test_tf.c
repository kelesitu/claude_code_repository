/*
 * test_tf.c - unit tests for ctrl_tf (storage normalization and the
 * MATLAB-compatible realization). Exact MATLAB agreement is checked by
 * tests/py/ref_check.py against the R2019b reference data.
 */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "ctrl/ctrl_tf.h"

static int g_fail = 0, g_checks = 0;
#define CHECK(cond, ...) do { ++g_checks; if (!(cond)) { ++g_fail; \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)
#define OK(expr) do { int st_ = (expr); ++g_checks; if (st_ != CTRL_OK) { ++g_fail; \
    printf("FAIL %s:%d: %s -> %s\n", __FILE__, __LINE__, #expr, ctrl_status_str(st_)); } } while (0)

static unsigned char g_buf[1 << 20];

static void test_storage(ctrl_arena *ar)
{
    ctrl_tf g;
    const double *n, *d;
    ctrl_int L;
    /* num [1 0], den [0 1 3 2] -> num [0 1 0], den [1 3 2] */
    {
        ctrl_int nl[1] = {2}, dl[1] = {4};
        double nc[2] = {1, 0}, dc[4] = {0, 1, 3, 2};
        OK(ctrl_tf_create(&g, 1, 1, nl, nc, dl, dc, 0.0, ar));
        L = ctrl_tf_entry(&g, 0, 0, &n, &d);
        CHECK(L == 3 && n[0] == 0 && n[1] == 1 && n[2] == 0 && d[0] == 1 && d[2] == 2,
              "strip den leading zeros, pad num");
    }
    /* improper: num [1 2 3 4], den [1 2] -> den [0 0 1 2] */
    {
        ctrl_int nl[1] = {4}, dl[1] = {2};
        double nc[4] = {1, 2, 3, 4}, dc[2] = {1, 2};
        OK(ctrl_tf_create(&g, 1, 1, nl, nc, dl, dc, 0.0, ar));
        L = ctrl_tf_entry(&g, 0, 0, &n, &d);
        CHECK(L == 4 && d[0] == 0 && d[1] == 0 && d[2] == 1 && d[3] == 2, "pad den of improper tf");
        CHECK(ctrl_tf_is_improper(&g), "improper detected");
        CHECK(ctrl_tf_order(&g) == 4, "order of improper tf (MATLAB: 4)");
        {
            ctrl_ss s; ctrl_cplx z, H; int t;
            OK(ctrl_tf_to_ss(&s, &g, ar));
            CHECK(s.nx == 4 && s.E != NULL, "improper -> descriptor of order 4");
            for (t = 0; t < 3; ++t) {
                double w = 0.4 + t, re, im, dre, dim, den;
                z.re = 0.1; z.im = w;
                ctrl_ss_evalfr(&H, &s, z, ar);
                /* (s^3+2s^2+3s+4)/(s+2) at s = 0.1 + jw */
                {
                    double sr = 0.1, si = w, s2r = sr*sr - si*si, s2i = 2*sr*si,
                           s3r = s2r*sr - s2i*si, s3i = s2r*si + s2i*sr;
                    re = s3r + 2*s2r + 3*sr + 4; im = s3i + 2*s2i + 3*si;
                    dre = sr + 2; dim = si; den = dre*dre + dim*dim;
                    CHECK(fabs(H.re - (re*dre + im*dim)/den) < 1e-10 &&
                          fabs(H.im - (im*dre - re*dim)/den) < 1e-10, "improper I/O");
                }
            }
        }
    }
    /* zero numerator: tf(0,[1 1]) -> num [0 0] */
    {
        ctrl_int nl[1] = {1}, dl[1] = {2};
        double nc[1] = {0}, dc[2] = {1, 1};
        OK(ctrl_tf_create(&g, 1, 1, nl, nc, dl, dc, 0.0, ar));
        L = ctrl_tf_entry(&g, 0, 0, &n, &d);
        CHECK(L == 2 && n[0] == 0 && n[1] == 0, "zero numerator padded");
        CHECK(ctrl_tf_order(&g) == 0, "zero entry has no states");
    }
    /* zero denominator rejected */
    {
        ctrl_int nl[1] = {1}, dl[1] = {2};
        double nc[1] = {1}, dc[2] = {0, 0};
        CHECK(ctrl_tf_create(&g, 1, 1, nl, nc, dl, dc, 0.0, ar) == CTRL_E_ARG, "zero den");
    }
}

static void test_realization(ctrl_arena *ar)
{
    ctrl_tf g;
    ctrl_ss s;
    ctrl_int k;
    /* tf(1,[1 2 3]): MATLAB gives A = [-2 -1.5; 2 0] */
    {
        ctrl_int nl[1] = {1}, dl[1] = {3};
        double nc[1] = {1}, dc[3] = {1, 2, 3};
        OK(ctrl_tf_create(&g, 1, 1, nl, nc, dl, dc, 0.0, ar));
        OK(ctrl_tf_to_ss(&s, &g, ar));
        CHECK(s.nx == 2 && s.A[0] == -2 && s.A[2] == -1.5 && s.A[1] == 2 && s.A[3] == 0,
              "tf(1,[1 2 3]) realization");
        for (k = 0; k < 3; ++k) {
            ctrl_cplx z, H; double w = 0.3 + k;
            z.re = 0; z.im = w;
            ctrl_ss_evalfr(&H, &s, z, ar);
            {   /* 1/(s^2+2s+3) at s = jw */
                double re = 3 - w * w, im = 2 * w, den = re * re + im * im;
                CHECK(fabs(H.re - re / den) < 1e-14 && fabs(H.im + im / den) < 1e-14, "I/O");
            }
        }
    }
    /* 1x2 with a common denominator: row-wise realization with 2 states */
    {
        ctrl_int nl[2] = {1, 2}, dl[2] = {3, 3};
        double nc[3] = {1, 1, 2}, dc[6] = {1, 3, 2, 1, 3, 2};
        OK(ctrl_tf_create(&g, 1, 2, nl, nc, dl, dc, 0.0, ar));
        CHECK(ctrl_tf_order(&g) == 2, "row-wise order 2");
        OK(ctrl_tf_to_ss(&s, &g, ar));
        CHECK(s.nx == 2 && s.C[0] == 0, "row-wise: C = [0 c]");
    }
    /* 2x1 with different denominators: two blocks */
    {
        ctrl_int nl[2] = {1, 1}, dl[2] = {2, 3};
        double nc[2] = {1, 1}, dc[5] = {1, 1, 1, 2, 5};
        OK(ctrl_tf_create(&g, 2, 1, nl, nc, dl, dc, 0.1, ar));
        OK(ctrl_tf_to_ss(&s, &g, ar));
        CHECK(s.nx == 3 && s.Ts == 0.1, "column blocks 1 + 2 states");
    }
}

int main(void)
{
    ctrl_arena ar;
    ctrl_arena_init(&ar, g_buf, sizeof g_buf);
    test_storage(&ar);
    test_realization(&ar);
    printf("test_tf: %d checks, %d failures\n", g_checks, g_fail);
    return g_fail ? 1 : 0;
}
