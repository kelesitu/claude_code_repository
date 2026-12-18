/*
 * mrt_prof.c - time per MATLAB function in converted code (a diagnostic).
 *
 * While mrt__fprof_on is set (the MEX gateway sets it for
 * <name>_c('__ipc_fprof__', true)), every builtin the converted code calls
 * through mrt_g_bi is timed: its calls and microseconds add up under its
 * MATLAB name (the C library's tables, so only MATLAB and Control function
 * names ever appear). A builtin's time is its own: builtins it calls
 * itself are part of it, and converted code it calls back (ode45's or
 * fminsearch's function, cellfun's anonymous function) is taken out of it
 * and counted where that code spends it. What the converted code does
 * inline (typed loops, indexing, element-wise loops) is the rest of the
 * run time; the gateway reports it.
 *
 * The statistics are process-wide (one table, no locks): collect them
 * from one thread. With profiling off the cost is one test per builtin
 * call.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L      /* clock_gettime */
#endif
#include "mrt_internal.h"

#include <string.h>

#ifdef _WIN32
typedef union {
    struct {
        unsigned long lo;
        long hi;
    } s;
    long long q;
} prof_li;
__declspec(dllimport) int __stdcall QueryPerformanceCounter(prof_li *c);
__declspec(dllimport) int __stdcall QueryPerformanceFrequency(prof_li *f);
#else
#include <time.h>
#endif

int mrt__fprof_on;
int mrt__fprof_depth;
double mrt__fprof_cb;

#define FPROF_N 1024     /* a power of 2, more than the builtin tables */
static struct {
    mrt_fn fn;
    double calls, us;
} tab[FPROF_N];
static int used;

double mrt__fprof_now(void)
{
#ifdef _WIN32
    static double scale = 0.0;
    prof_li c;
    if (scale == 0.0) {
        prof_li f;
        QueryPerformanceFrequency(&f);
        scale = 1e6 / (double)f.q;
    }
    QueryPerformanceCounter(&c);
    return (double)c.q * scale;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e6 + (double)ts.tv_nsec * 1e-3;
#endif
}

void mrt__fprof_add(mrt_fn fn, double us)
{
    size_t h = ((size_t)fn >> 4) * 2654435761u;
    int k, i;
    for (k = 0; k < FPROF_N; k++) {
        i = (int)((h + (size_t)k) & (FPROF_N - 1));
        if (tab[i].fn == fn) {
            break;
        }
        if (!tab[i].fn) {
            tab[i].fn = fn;
            used++;
            break;
        }
    }
    if (k < FPROF_N) {
        tab[i].calls += 1.0;
        tab[i].us += us;
    }
}

void mrt_fprof_set(int on)
{
    memset(tab, 0, sizeof tab);
    used = 0;
    mrt__fprof_depth = 0;
    mrt__fprof_cb = 0.0;
    mrt__fprof_on = on != 0;
}

/* the i-th function timed (0 <= i < count), slowest first; NULL past the
   end. Functions the tables do not name (none, normally) are "?" */
int mrt_fprof_count(void)
{
    return used;
}

const char *mrt_fprof_get(int i, double *calls, double *us)
{
    int k, n = 0, j, ord[FPROF_N];
    const char *name;
    for (k = 0; k < FPROF_N; k++) {
        if (tab[k].fn) {
            /* insertion by time, descending */
            for (j = n; j > 0 && tab[ord[j - 1]].us < tab[k].us; j--) {
                ord[j] = ord[j - 1];
            }
            ord[j] = k;
            n++;
        }
    }
    if (i < 0 || i >= n) {
        return NULL;
    }
    k = ord[i];
    *calls = tab[k].calls;
    *us = tab[k].us;
    name = mrt__builtin_of(tab[k].fn);
    return name ? name : "?";
}
