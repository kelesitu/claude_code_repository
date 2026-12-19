/*
 * bench.c - time the converted b_*.m kernels against plain C versions of
 * the same computation (what Coder-like generated code costs).
 *
 *   build.sh converts the kernels and builds this driver; run:
 *   bench <gen.so> [n] [reps]
 *
 * Prints per call: converted (us), plain C (us), ratio, and checks that
 * both give the same numbers.
 */
#include "mrt/mrt.h"

#include <dlfcn.h>
#include <math.h>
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
static double c_loopdot(const double *x, const double *w, int n)
{
    double s = 0;
    int i;
    for (i = 0; i < n; i++) {
        s += x[i] * x[i] * w[i];
    }
    return s;
}

static double c_resid(const double *A, const double *x, const double *b, int m, int n)
{
    double *r = (double *)malloc((size_t)m * sizeof(double)), f = 0;
    int i, j;
    for (i = 0; i < m; i++) {
        r[i] = -b[i];
    }
    for (j = 0; j < n; j++) {
        for (i = 0; i < m; i++) {
            r[i] += A[i + j * m] * x[j];
        }
    }
    for (i = 0; i < m; i++) {
        f += r[i] * r[i];
    }
    free(r);
    return f;
}

static double c_ew(const double *x, int n)
{
    double *y = (double *)malloc((size_t)n * sizeof(double)), f = 0;
    int i;
    for (i = 0; i < n; i++) {
        y[i] = exp(-(x[i] * x[i]) / 2) * cos(3 * x[i]);
    }
    for (i = 0; i < n; i++) {
        f += y[i];
    }
    free(y);
    return f;
}

static double c_recur(const double *x, int n)
{
    double *y = (double *)malloc((size_t)n * sizeof(double)), f;
    int i;
    y[0] = x[0];
    for (i = 1; i < n; i++) {
        y[i] = 0.5 * y[i - 1] + x[i];
    }
    f = y[n - 1];
    free(y);
    return f;
}

static double c_ridge(const double *A, const double *b, double lam, int m, int n)
{
    double *K = (double *)malloc((size_t)(n * n + n) * sizeof(double)), *z = K + n * n, f;
    int i, j, k;
    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) {
            double s = 0;
            for (k = 0; k < m; k++) {
                s += A[k + i * m] * A[k + j * m];
            }
            K[i + j * n] = s + (i == j ? lam : 0);
        }
        z[j] = 0;
        for (k = 0; k < m; k++) {
            z[j] += A[k + j * m] * b[k];
        }
    }
    /* Gaussian elimination with partial pivoting */
    for (k = 0; k < n; k++) {
        int p = k;
        for (i = k + 1; i < n; i++) {
            if (fabs(K[i + k * n]) > fabs(K[p + k * n])) {
                p = i;
            }
        }
        if (p != k) {
            for (j = 0; j < n; j++) {
                double t = K[k + j * n];
                K[k + j * n] = K[p + j * n];
                K[p + j * n] = t;
            }
            {
                double t = z[k];
                z[k] = z[p];
                z[p] = t;
            }
        }
        for (i = k + 1; i < n; i++) {
            double l = K[i + k * n] / K[k + k * n];
            for (j = k; j < n; j++) {
                K[i + j * n] -= l * K[k + j * n];
            }
            z[i] -= l * z[k];
        }
    }
    for (k = n - 1; k >= 0; k--) {
        for (j = k + 1; j < n; j++) {
            z[k] -= K[k + j * n] * z[j];
        }
        z[k] /= K[k + k * n];
    }
    f = z[0];
    free(K);
    return f;
}

static double c_param(const double *x, const double *pc, const double *pw, double mu, int n)
{
    double s = 0, a = 0;
    int i;
    for (i = 0; i < n; i++) {
        double d = x[i] - pc[i];
        s += d * d * pw[i];
        a += fabs(x[i]);
    }
    return s + mu * a;
}

static double c_localfn(const double *x, int n)
{
    double f = 0;
    int i;
    for (i = 0; i < n; i++) {
        f += pow(x[i], 2) / (1 + x[i] * x[i]);
    }
    return f;
}

static double c_matloop(const double *A, int m, int n)
{
    double s = 0;
    int i, j;
    for (j = 0; j < n; j++) {
        for (i = 0; i < m; i++) {
            s += A[i + j * m] * (i + 1) / (j + 1);
        }
    }
    return s;
}

static double c_grow(const double *x, int n)
{
    double *y = NULL, f = 0;
    int k = 0, cap = 0, i;
    for (i = 0; i < n; i++) {
        if (x[i] > 0) {
            if (k == cap) {
                cap = cap ? 2 * cap : 4;
                y = (double *)realloc(y, (size_t)cap * sizeof(double));
            }
            y[k++] = x[i] * x[i];
        }
    }
    if (k) {
        f = y[k - 1];
    }
    free(y);
    return f;
}

static double c_window(const double *x, int n, int k)
{
    double *y = (double *)malloc((size_t)n * sizeof(double)), f;
    int kb = (k % 2 == 1) ? (k - 1) / 2 : k / 2, j, t;
    for (j = 0; j < n; j++) {
        int lo = j - kb < 0 ? 0 : j - kb, hi = j + kb > n - 1 ? n - 1 : j + kb;
        double s = 0;
        for (t = lo; t <= hi; t++) {
            s += x[t];
        }
        y[j] = s;
    }
    f = y[n - 1];
    free(y);
    return f;
}

static double c_vecops(const double *x, const double *cc, int n)
{
    double *d = (double *)malloc(2 * (size_t)n * sizeof(double)), *g = d + n, f = 0, a = 0;
    int i;
    for (i = 0; i < n; i++) {
        d[i] = x[i] - cc[i];
    }
    for (i = 0; i < n; i++) {
        f += d[i] * d[i];
        a += fabs(d[i]);
    }
    for (i = 0; i < n; i++) {
        g[i] = d[i] + (d[i] > 0 ? 1.0 : d[i] < 0 ? -1.0 : 0.0);
    }
    f = 0.5 * f + a + g[0] * 0;
    free(d);
    return f;
}

/* ---- driver ------------------------------------------------------------ */
typedef struct {
    const char *name;
    int nin;
    mrt_val *in[3];
    int nout;
} kcase;

static double first(const mrt_val *v)
{
    return v->n ? mrt_re(v)[0] : NAN;
}

static double last(const mrt_val *v)
{
    return v->n ? mrt_re(v)[v->n - 1] : NAN;
}

int main(int argc, char **argv)
{
    void *h;
    int n = argc > 2 ? atoi(argv[2]) : 10, reps = argc > 3 ? atoi(argv[3]) : 20000, i, k, m;
    double *x, *w, *A, *b, *cc, tm, tc, vm = 0, vc = 0;
    mrt_val *X, *W, *AM, *Bv, *P, *LAM, *K3;
    static const char *const pn[3] = { "c", "w", "mu" };
    mrt_int one[2] = { 1, 1 };
    if (argc < 2) {
        fprintf(stderr, "usage: bench gen.so [n] [reps] [kernel]\n");
        return 2;
    }
    h = dlopen(argv[1], RTLD_NOW);
    if (!h) {
        fprintf(stderr, "%s\n", dlerror());
        return 1;
    }
    mrt_ctx_init(&C);
    m = n + 3;
    x = (double *)malloc((size_t)n * sizeof(double));
    w = (double *)malloc((size_t)n * sizeof(double));
    cc = (double *)malloc((size_t)n * sizeof(double));
    b = (double *)malloc((size_t)m * sizeof(double));
    A = (double *)malloc((size_t)(m * n) * sizeof(double));
    for (i = 0; i < n; i++) {
        x[i] = sin(1.3 * i + 0.2);
        w[i] = 1.0 + 0.1 * i;
        cc[i] = 0.3 * cos(0.7 * i);
    }
    for (i = 0; i < m; i++) {
        b[i] = cos(0.9 * i);
    }
    for (i = 0; i < m * n; i++) {
        A[i] = sin(0.37 * i + 1.0) + (i % (m + 1) == 0 ? 2.0 : 0.0);
    }
    X = mat(n, 1, x);
    W = mat(n, 1, w);
    AM = mat(m, n, A);
    Bv = mat(m, 1, b);
    LAM = mrt_scalar(&C, 0.1);
    K3 = mrt_scalar(&C, 3.0);
    P = mrt_new_struct(&C, 2, one, 3, pn);
    {
        mrt_val *t1 = mat(n, 1, cc), *t2 = mat(n, 1, w), *t3 = mrt_scalar(&C, 0.05);
        mrt_field_set(&C, &P, "c", t1);
        mrt_field_set(&C, &P, "w", t2);
        mrt_field_set(&C, &P, "mu", t3);
        mrt_free(t1);
        mrt_free(t2);
        mrt_free(t3);
    }
    {
        kcase ks[] = {
            { "b_loopdot", 2, { X, W }, 1 },   { "b_resid", 3, { AM, X, Bv }, 1 }, { "b_ew", 1, { X }, 1 },
            { "b_recur", 1, { X }, 1 },         { "b_ridge", 3, { AM, Bv, LAM }, 1 }, { "b_param", 2, { X, P }, 1 },
            { "b_localfn", 1, { X }, 1 },       { "b_matloop", 1, { AM }, 1 },      { "b_grow", 1, { X }, 1 },
            { "b_window", 2, { X, K3 }, 1 },    { "b_vecops", 2, { X, W }, 2 },
        };
        int nk = (int)(sizeof ks / sizeof ks[0]);
        double sm = 0, sc = 0;
        printf("n = %d, %d calls each; times per call in microseconds\n", n, reps);
        printf("%-10s %10s %10s %7s  %s\n", "kernel", "converted", "plain C", "ratio", "check");
        for (k = 0; k < nk; k++) {
            char sym[64];
            ipc_fn f;
            mrt_val *out[2];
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
            /* warm up and value check */
            out[0] = out[1] = NULL;
            if (f(&C, ks[k].nout, out, ks[k].nin, ks[k].in)) {
                printf("%-10s error: %s\n", ks[k].name, C.errmsg);
                mrt_clear_error(&C);
                continue;
            }
            vm = (!strcmp(ks[k].name, "b_ridge") || !strcmp(ks[k].name, "b_param") || !strcmp(ks[k].name, "b_vecops"))
                     ? first(out[0])
                     : last(out[0]);
            mrt_free(out[0]);
            mrt_free(out[1]);
            tm = now_us();
            for (r = 0; r < reps; r++) {
                out[0] = out[1] = NULL;
                f(&C, ks[k].nout, out, ks[k].nin, ks[k].in);
                mrt_free(out[0]);
                mrt_free(out[1]);
            }
            tm = (now_us() - tm) / reps;
            tc = now_us();
            for (r = 0; r < reps; r++) {
                switch (k) {
                case 0: vc = c_loopdot(x, w, n); break;
                case 1: vc = c_resid(A, x, b, m, n); break;
                case 2: vc = c_ew(x, n); break;
                case 3: vc = c_recur(x, n); break;
                case 4: vc = c_ridge(A, b, 0.1, m, n); break;
                case 5: vc = c_param(x, cc, w, 0.05, n); break;
                case 6: vc = c_localfn(x, n); break;
                case 7: vc = c_matloop(A, m, n); break;
                case 8: vc = c_grow(x, n); break;
                case 9: vc = c_window(x, n, 3); break;
                default: vc = c_vecops(x, w, n); break;
                }
                sink += vc;
            }
            tc = (now_us() - tc) / reps;
            sm += tm;
            sc += tc;
            printf("%-10s %10.3f %10.3f %7.1f  %s\n", ks[k].name, tm, tc, tm / tc,
                   fabs(vm - vc) <= 1e-12 * (1 + fabs(vc)) ? "ok" : "DIFF");
        }
        printf("%-10s %10.3f %10.3f %7.1f\n", "total", sm, sc, sm / sc);
    }
    return sink == 12345.0;
}
