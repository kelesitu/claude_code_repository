/*
 * bench.c - time the converted b_*.m kernels of Aşama 2b (complex double
 * values inside real-valued objectives) against plain C versions of the
 * same computation.
 *
 *   build.sh converts the kernels and builds this driver; run:
 *   bench <gen.so> [n] [reps] [kernel]
 *
 * Prints per call: converted (us), plain C (us), ratio, and checks that
 * both give the same numbers. Linux only (C99 complex in the plain C).
 */
#include "mrt/mrt.h"

#include <complex.h>
#include <dlfcn.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int (*ipc_fn)(mrt_ctx *, int, mrt_val **, int, mrt_val *const *);
typedef int64_t bint;
void dgeev_(const char *, const char *, const bint *, double *, const bint *, double *, double *, double *,
            const bint *, double *, const bint *, double *, const bint *, bint *, size_t, size_t);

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
static double complex hpoly(const double *p, int np, double complex s)
{
    double complex y = p[0];
    int i;
    for (i = 1; i < np; i++) {
        y = s * y + p[i];
    }
    return y;
}

static double c_tfgrid(const double *w, int n, const double *num, int nn, const double *den, int nd)
{
    double f = -HUGE_VAL;
    int i;
    for (i = 0; i < n; i++) {
        double complex s = I * w[i];
        double a = cabs(hpoly(num, nn, s) / hpoly(den, nd, s));
        f = a > f ? a : f;
    }
    return f;
}

static double c_cloop(const double *w, int n)
{
    double f = 0;
    int k;
    for (k = 0; k < n; k++) {
        double complex s = I * w[k];
        double complex g = 1.0 / (s * s + 0.6 * s + 1.0);
        double a = cabs(g);
        f += a * a;
    }
    return f;
}

static double c_cew(const double *w, int n)
{
    double sm = 0, sp = 0;
    int i;
    for (i = 0; i < n; i++) {
        double complex s = I * w[i];
        double complex g = (2.0 + s) / (s * (s + 1.0) * (0.1 * s + 1.0));
        double m = 20.0 * log10(cabs(g));
        sm += m * m;
        sp += carg(g) * 180.0 / 3.14159265358979323846;
    }
    return sm + sp;
}

static double c_cindex(const double *w, int n)
{
    double complex *z = (double complex *)malloc((size_t)n * sizeof(double complex));
    double sr = 0, si = 0;
    int k;
    for (k = 0; k < n; k++) {
        z[k] = cexp(-I * w[k] * 0.1) / (1.0 + I * w[k]);
    }
    for (k = 0; k < n; k++) {
        sr += creal(z[k]);
        si += cimag(z[k]) * cimag(z[k]);
    }
    free(z);
    return sr + si;
}

static double c_croots(const double *c, int nc)
{
    bint n = nc - 1, lw = 64, info, one = 1;
    double a[64], wr[8], wi[8], work[64], vl[1], vr[1], mr = -HUGE_VAL, ma = HUGE_VAL;
    int i, j;
    for (i = 0; i < n * n; i++) {
        a[i] = 0;
    }
    for (j = 0; j < n; j++) {
        a[0 + j * n] = -c[j + 1] / c[0];
    }
    for (i = 1; i < n; i++) {
        a[i + (i - 1) * n] = 1.0;
    }
    dgeev_("N", "N", &n, a, &n, wr, wi, vl, &one, vr, &one, work, &lw, &info, 1, 1);
    for (i = 0; i < n; i++) {
        double r = wr[i], m = hypot(wr[i], wi[i]);
        mr = r > mr ? r : mr;
        ma = m < ma ? m : ma;
    }
    return mr + ma;
}

static double c_cfresp(const double *A, const double *B, const double *Cm, int n, const double *w, int nw)
{
    double complex M[16], x[4];
    double f = 0;
    int k, i, j, p;
    for (k = 0; k < nw; k++) {
        for (j = 0; j < n; j++) {
            for (i = 0; i < n; i++) {
                M[i + j * n] = (i == j ? I * w[k] : 0) - A[i + j * n];
            }
            x[j] = B[j];
        }
        for (p = 0; p < n; p++) {
            int r = p;
            for (i = p + 1; i < n; i++) {
                if (cabs(M[i + p * n]) > cabs(M[r + p * n])) {
                    r = i;
                }
            }
            if (r != p) {
                for (j = 0; j < n; j++) {
                    double complex t = M[p + j * n];
                    M[p + j * n] = M[r + j * n];
                    M[r + j * n] = t;
                }
                {
                    double complex t = x[p];
                    x[p] = x[r];
                    x[r] = t;
                }
            }
            for (i = p + 1; i < n; i++) {
                double complex l = M[i + p * n] / M[p + p * n];
                for (j = p + 1; j < n; j++) {
                    M[i + j * n] -= l * M[p + j * n];
                }
                x[i] -= l * x[p];
            }
        }
        for (i = n - 1; i >= 0; i--) {
            for (j = i + 1; j < n; j++) {
                x[i] -= M[i + j * n] * x[j];
            }
            x[i] /= M[i + i * n];
        }
        {
            double complex h = 0;
            for (i = 0; i < n; i++) {
                h += Cm[i] * x[i];
            }
            f = fmax(f, cabs(h));
        }
    }
    return f;
}

/* ---- driver ------------------------------------------------------------ */
typedef struct {
    const char *name;
    int nin;
    mrt_val *in[4];
} kcase;

int main(int argc, char **argv)
{
    void *h;
    int n = argc > 2 ? atoi(argv[2]) : 10, reps = argc > 3 ? atoi(argv[3]) : 20000, i, k;
    double *w, tm, tc, vm = 0, vc = 0;
    static const double num[2] = { 1, 2 }, den[4] = { 1, 0.6, 1, 0.1 }, pc[5] = { 1, 3, 4, 2, 0.5 };
    static const double A[16] = { -1, 0, 0, -1, 1, -2, 0, 0, 0, 1, -3, 0, 0, 0, 1, -4 };
    static const double B[4] = { 0, 0, 0, 1 }, Cm[4] = { 1, 0, 0, 0 };
    mrt_val *W, *NUM, *DEN, *PC, *AM, *BM, *CM;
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
    w = (double *)malloc((size_t)n * sizeof(double));
    for (i = 0; i < n; i++) {
        w[i] = pow(10.0, n > 1 ? -1.0 + 2.0 * i / (n - 1) : 0.0);
    }
    W = mat(n, 1, w);
    NUM = mat(1, 2, num);
    DEN = mat(1, 4, den);
    PC = mat(1, 5, pc);
    AM = mat(4, 4, A);
    BM = mat(4, 1, B);
    CM = mat(1, 4, Cm);
    {
        kcase ks[] = {
            { "b_tfgrid", 3, { W, NUM, DEN } }, { "b_cloop", 1, { W } },  { "b_cew", 1, { W } },
            { "b_cindex", 1, { W } },           { "b_croots", 1, { PC } }, { "b_cfresp", 4, { AM, BM, CM, W } },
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
                case 0: vc = c_tfgrid(w, n, num, 2, den, 4); break;
                case 1: vc = c_cloop(w, n); break;
                case 2: vc = c_cew(w, n); break;
                case 3: vc = c_cindex(w, n); break;
                case 4: vc = c_croots(pc, 5); break;
                default: vc = c_cfresp(A, B, Cm, 4, w, n); break;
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
