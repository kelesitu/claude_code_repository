/*
 * bench.c - time the converted b_*.m kernels of Aşama 2c (Matrices and
 * Arrays, operators, loops and conditionals) against plain C versions of
 * the same computation.
 *
 *   build.sh converts the kernels and builds this driver; run:
 *   bench <gen.so> [n] [reps] [kernel]
 *
 * Prints per call: converted (us), plain C (us), ratio, and checks that
 * both give the same number (relative 1e-12). Linux only.
 */
#include "mrt/mrt.h"

#include <dlfcn.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int (*ipc_fn)(mrt_ctx *, int, mrt_val **, int, mrt_val *const *);

static double now_us(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec * 1e6 + (double)t.tv_nsec * 1e-3;
}

static mrt_ctx C;
static double sink;

static mrt_val *mat(mrt_int m, mrt_int n, const double *v)
{
    mrt_val *a = mrt_new2(&C, MRT_DOUBLE, 0, m, n);
    memcpy(mrt_re(a), v, (size_t)(m * n) * sizeof(double));
    return a;
}

/* ---- plain C versions --------------------------------------------------- */
static double c_mask(const double *x, int n, double t)
{
    double s = 0;
    int c = 0, k = 0, i, neg = 0;
    for (i = 0; i < n; i++) {
        if (x[i] > t) {
            s += x[i];
            c++;
        }
        if (!k && x[i] > 2 * t) {
            k = i + 1;
        }
        neg |= x[i] < 0;
    }
    return neg || c == n ? -1 : s + c + k;
}

static double c_cumdiff(const double *x, int n)
{
    double c = 0, m = 0, p = 1;
    int i;
    for (i = 0; i + 1 < n; i++) {
        double d = x[i + 1] - x[i];
        c += d * d;
        m = fmax(m, fabs(d));
        if (i < 3) {
            p *= 1 + d;
        }
    }
    return c + m + p;
}

static double c_build(const double *x, int n)
{
    /* y = [x; 0]' repeated twice, flattened column-major: y(2j-1) = y(2j) = v(j) */
    int m = 2 * (n + 1), i;
    double s = 0;
    for (i = 0; i < m; i++) {
        double yi = i / 2 < n ? x[i / 2] : 0.0;
        int fi = m - 1 - i, ci = (i + m - 1) % m;
        double yf = fi / 2 < n ? x[fi / 2] : 0.0, yc = ci / 2 < n ? x[ci / 2] : 0.0;
        (void)yi;
        s += yf + yc;
    }
    return s + 5 + n;
}

static int cmp_desc(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return x < y ? 1 : (x > y ? -1 : 0);
}

static double c_sortu(const double *x, int n)
{
    double s0 = -HUGE_VAL, *r = (double *)malloc((size_t)n * sizeof(double));
    int i0 = 0, i, nu = 0, tf = 0;
    for (i = 0; i < n; i++) {
        if (x[i] > s0) {
            s0 = x[i];
            i0 = i + 1;
        }
        r[i] = round(x[i]);
        tf += r[i] == 1 || r[i] == 2 || r[i] == 3;
    }
    qsort(r, (size_t)n, sizeof(double), cmp_desc);
    for (i = 0; i < n; i++) {
        nu += i == 0 || r[i] != r[i - 1];
    }
    free(r);
    return s0 + i0 + nu + tf;
}

static double c_grid(const double *x, int n)
{
    /* G(i,j) = x(j) * w(i) + 1, G is n x n */
    double tot = 0, mr = -HUGE_VAL;
    int i, j;
    for (i = 0; i < n; i++) {
        double wi = pow(10.0, n > 1 ? -1.0 + 2.0 * i / (n - 1) : 1.0), r = 0;
        for (j = 0; j < n; j++) {
            r += x[j] * wi + 1;
        }
        tot += r;
        mr = fmax(mr, r);
    }
    return tot + mr;
}

static double c_loopif(const double *x, int n, double t)
{
    double f = 0, lo = 0, hi = 10;
    int k;
    for (k = 1; k <= n; k++) {
        double v = x[k - 1];
        if (v > t && k % 2 == 0) {
            f += floor(v);
        } else if (v < t / 2) {
            f -= v;
        } else {
            f += k % 3;
        }
    }
    while (hi - lo > 1e-9) {
        double mid = (lo + hi) / 2;
        if (mid * mid > t + fabs(f) / 100) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return f + lo;
}

static double c_slice(const double *x, int n)
{
    double s = 0;
    int i, k = 2 * (n - 1) - 1 + 1;   /* sub2ind([2 n], 2, n-1) */
    for (i = 0; i + 1 < n; i++) {
        s += (x[i + 1] - x[i]) * x[n - 1 - i];
    }
    return s + ((k - 1) % 2 + 1) + ((k - 1) / 2 + 1);
}

static double c_minidx(const double *x, int n, double t)
{
    double m = HUGE_VAL, M = -HUGE_VAL;
    int k = 0, K = 0, i;
    for (i = 0; i < n; i++) {
        double a = fabs(x[i] - t);
        if (a < m) {
            m = a;
            k = i + 1;
        }
        if (x[i] > M) {
            M = x[i];
            K = i + 1;
        }
    }
    return m + k + M + K;
}

/* ---- driver ------------------------------------------------------------ */
typedef struct {
    const char *name;
    int nin;
    mrt_val *in[2];
} kcase;

int main(int argc, char **argv)
{
    void *h;
    int n = argc > 2 ? atoi(argv[2]) : 10, reps = argc > 3 ? atoi(argv[3]) : 20000, i, k;
    double *x, t = 1.0, tm, tc, vm = 0, vc = 0;
    mrt_val *X, *T;
    if (argc < 2) {
        fprintf(stderr, "usage: bench gen.so [n] [reps] [kernel]\n");
        return 2;
    }
    if (n < 4) {
        fprintf(stderr, "n must be at least 4\n");
        return 2;
    }
    h = dlopen(argv[1], RTLD_NOW);
    if (!h) {
        fprintf(stderr, "%s\n", dlerror());
        return 1;
    }
    mrt_ctx_init(&C);
    x = (double *)malloc((size_t)n * sizeof(double));
    for (i = 0; i < n; i++) {
        /* 0.1 .. 10, not monotone */
        x[i] = 0.1 + 9.9 * fmod(0.618033988749895 * (i + 1), 1.0);
    }
    X = mat(n, 1, x);
    T = mat(1, 1, &t);
    {
        kcase ks[] = {
            { "b_mask", 2, { X, T } }, { "b_cumdiff", 1, { X } }, { "b_build", 1, { X } },
            { "b_sortu", 1, { X } },   { "b_grid", 1, { X } },    { "b_loopif", 2, { X, T } },
            { "b_slice", 1, { X } },   { "b_minidx", 2, { X, T } },
        };
        int nk = (int)(sizeof ks / sizeof ks[0]);
        double sm = 0, sc = 0;
        printf("n = %d, %d calls each; times per call in microseconds\n", n, reps);
        printf("%-10s %10s %10s %7s  %s\n", "kernel", "converted", "plain C", "ratio", "check");
        for (k = 0; k < nk; k++) {
            char sym[64];
            ipc_fn f;
            mrt_val *out[1];
            int r;
            if (argc > 4 && strcmp(argv[4], ks[k].name)) {
                continue;
            }
            snprintf(sym, sizeof sym, "ipc_%s", ks[k].name);
            f = (ipc_fn)dlsym(h, sym);
            if (!f) {
                printf("%-10s missing\n", ks[k].name);
                continue;
            }
            out[0] = NULL;
            if (f(&C, 1, out, ks[k].nin, ks[k].in)) {
                printf("%-10s error: %s\n", ks[k].name, C.errmsg);
                mrt_clear_error(&C);
                continue;
            }
            vm = out[0]->n ? mrt_re(out[0])[0] : NAN;
            mrt_free(out[0]);
            tm = now_us();
            for (r = 0; r < reps; r++) {
                out[0] = NULL;
                f(&C, 1, out, ks[k].nin, ks[k].in);
                mrt_free(out[0]);
            }
            tm = (now_us() - tm) / reps;
            tc = now_us();
            for (r = 0; r < reps; r++) {
                switch (k) {
                case 0: vc = c_mask(x, n, t); break;
                case 1: vc = c_cumdiff(x, n); break;
                case 2: vc = c_build(x, n); break;
                case 3: vc = c_sortu(x, n); break;
                case 4: vc = c_grid(x, n); break;
                case 5: vc = c_loopif(x, n, t); break;
                case 6: vc = c_slice(x, n); break;
                default: vc = c_minidx(x, n, t); break;
                }
                sink += vc;
            }
            tc = (now_us() - tc) / reps;
            sm += tm;
            sc += tc;
            printf("%-10s %10.3f %10.3f %7.1f  %s\n", ks[k].name, tm, tc, tm / tc,
                   fabs(vm - vc) <= 1e-12 * (1 + fabs(vc)) ? "ok" : "DIFF");
            if (!(fabs(vm - vc) <= 1e-12 * (1 + fabs(vc)))) {
                printf("           converted %.17g, plain C %.17g\n", vm, vc);
            }
        }
        printf("%-10s %10.3f %10.3f %7.1f\n", "total", sm, sc, sm / sc);
    }
    free(x);
    return sink == 12345.0;
}
