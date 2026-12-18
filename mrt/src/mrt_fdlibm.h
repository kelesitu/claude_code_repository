/*
 * mrt_fdlibm.h - the elementary functions of fdlibm 5.3 (see mrt_fdlibm.c).
 *
 * MATLAB computes exp, log, the trigonometric and hyperbolic functions,
 * power and hypot of doubles with fdlibm: its values are these functions'
 * bits (Java's StrictMath has the same ones), not the C library's, which
 * differ in the last bit for a few percent of the arguments (glibc on
 * Linux, the UCRT on Windows). mrt uses these everywhere MATLAB would.
 *
 * Only the functions themselves: MATLAB's own rules around them (complex
 * results, atan2(0, -0), hypot(Inf, NaN), NaN powers, ...) are the
 * callers'.
 */
#ifndef MRT_FDLIBM_H
#define MRT_FDLIBM_H

double mrt_fd_exp(double x);
double mrt_fd_expm1(double x);
double mrt_fd_log(double x);
double mrt_fd_log10(double x);
double mrt_fd_log1p(double x);
double mrt_fd_pow(double x, double y);
double mrt_fd_sin(double x);
double mrt_fd_cos(double x);
double mrt_fd_tan(double x);
/* sin(x) and cos(x) with one argument reduction (the same bits as
   mrt_fd_sin and mrt_fd_cos) */
void mrt_fd_sincos(double x, double *s, double *c);
/* sin(pi r) and cos(pi r) for |r| <= 1/4, pi r as a double-double */
void mrt_fd_sincospi(double r, double *s, double *c);
double mrt_fd_asin(double x);
double mrt_fd_acos(double x);
double mrt_fd_atan(double x);
double mrt_fd_atan2(double y, double x);
double mrt_fd_sinh(double x);
double mrt_fd_cosh(double x);
double mrt_fd_tanh(double x);
double mrt_fd_asinh(double x);
double mrt_fd_acosh(double x);
double mrt_fd_atanh(double x);
double mrt_fd_hypot(double x, double y);

#endif
