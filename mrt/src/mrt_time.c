/*
 * mrt_time.c - pause, tic and toc.
 *
 * tic without an output starts this thread's timer (parfor workers each
 * have their own); t = tic returns a uint64 count of microseconds that
 * toc(t) measures from. pause(n) sleeps n seconds; pause with no argument
 * does not wait for a key (there is no keyboard in a MEX call) and returns
 * at once; pause('on'/'off') switches later pauses on or off for the
 * thread.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L
#endif
#include "mrt_gen.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifdef _WIN32
#define MRT_TLS __declspec(thread)
typedef union {
    struct {
        unsigned long lo;
        long hi;
    } s;
    long long q;
} mrt_li;
__declspec(dllimport) int __stdcall QueryPerformanceCounter(mrt_li *c);
__declspec(dllimport) int __stdcall QueryPerformanceFrequency(mrt_li *f);
__declspec(dllimport) void __stdcall Sleep(unsigned long ms);
#else
#define MRT_TLS __thread
#include <time.h>
#endif

static MRT_TLS unsigned long long t_tic;
static MRT_TLS int t_have_tic;
static MRT_TLS int t_pause_off;

/* microseconds of a monotonic clock */
static unsigned long long now_us(void)
{
#ifdef _WIN32
    mrt_li c, f;
    QueryPerformanceCounter(&c);
    QueryPerformanceFrequency(&f);
    return (unsigned long long)((double)c.q / (double)f.q * 1e6);
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (unsigned long long)ts.tv_sec * 1000000ULL + (unsigned long long)(ts.tv_nsec / 1000);
#endif
}

int mrt_bi_tic(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    unsigned long long t;
    MRT_ARGS(0, 0, 1);
    (void)in;
    t = now_us();
    if (nout >= 1) {
        mrt_val *v = mrt_new2(c, MRT_UINT64, 0, 1, 1);
        if (!v) {
            return 1;
        }
        *(unsigned long long *)v->data = t;
        return mrt__ret(out, v);
    }
    t_tic = t;
    t_have_tic = 1;
    return 0;
}

int mrt_bi_toc(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    unsigned long long t0, t = now_us();
    double s;
    MRT_ARGS(0, 1, 1);
    if (nin == 1) {
        if (in[0]->cls != MRT_UINT64 || in[0]->n != 1 || in[0]->cplx) {
            return mrt_error(c, "MATLAB:toc:invalidInputType",
                             "Input argument must be a scalar uint64 value from a previous call to tic.");
        }
        t0 = *(const unsigned long long *)in[0]->data;
    } else {
        if (!t_have_tic) {
            return mrt_error(c, "MATLAB:toc:callTicFirst", "You must call TIC without an output argument before calling TOC without an input argument.");
        }
        t0 = t_tic;
    }
    s = (double)(t - t0) * 1e-6;
    if (nout >= 1) {
        return mrt__ret(out, mrt_scalar(c, s));
    }
    {
        char buf[96];
        int n = snprintf(buf, sizeof buf, "Elapsed time is %f seconds.\n", s);
        mrt_g_print(c, 1, buf, (size_t)n);
    }
    return 0;
}

int mrt_bi_pause(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    double s;
    MRT_ARGS(0, 1, 1);
    if (nin == 0) {
        return 0;
    }
    if (in[0]->cls == MRT_CHAR) {
        if (mrt_is_string(in[0], "on") || mrt_is_string(in[0], "off")) {
            int prev = !t_pause_off;
            t_pause_off = mrt_is_string(in[0], "off");
            if (nout >= 1) {
                mrt_val *r = mrt_str(c, prev ? "on" : "off");
                return r ? mrt__ret(out, r) : 1;
            }
            return 0;
        }
        if (mrt_is_string(in[0], "query")) {
            mrt_val *r = mrt_str(c, t_pause_off ? "off" : "on");
            return r ? mrt__ret(out, r) : 1;
        }
        return mrt_error(c, "MATLAB:pause:InvalidInputType", "Input must be a nonnegative real number or 'on', 'off', or 'query'.");
    }
    if (nout >= 1) {
        return mrt_error(c, "MATLAB:TooManyOutputs", "Too many output arguments.");
    }
    if (!MRT_IS_NUM(in[0]->cls) || in[0]->n != 1 || in[0]->cplx) {
        return mrt_error(c, "MATLAB:pause:InvalidInputType", "Input must be a nonnegative real number or 'on', 'off', or 'query'.");
    }
    s = mrt__getd(in[0], 0);
    if (!(s >= 0) && !isnan(s)) {
        return mrt_error(c, "MATLAB:pause:NegativeInput", "Input must be a nonnegative real number.");
    }
    if (t_pause_off || isnan(s) || s == 0) {
        return 0;
    }
    if (isinf(s)) {
        return 0;   /* no keyboard to end an endless pause */
    }
#ifdef _WIN32
    Sleep((unsigned long)(s * 1000.0 + 0.5));
#else
    {
        struct timespec ts;
        ts.tv_sec = (time_t)s;
        ts.tv_nsec = (long)((s - (double)ts.tv_sec) * 1e9);
        while (nanosleep(&ts, &ts) != 0) {
        }
    }
#endif
    return 0;
}
