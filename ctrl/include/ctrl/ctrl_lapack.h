/*
 * ctrl_lapack.h - LAPACK/BLAS bindings used by the ctrl library.
 *
 * Integer model: 64-bit (ptrdiff_t), the same as MATLAB's libmwlapack /
 * libmwblas (-R2018a / -largeArrayDims) and ILP64 OpenBLAS on Linux.
 *
 * Symbol names:
 *   - MATLAB on Windows exports plain names (dgeev),
 *   - MATLAB on Linux/macOS and gfortran-built libraries use a trailing
 *     underscore (dgeev_).
 *
 * Hidden Fortran string-length arguments:
 *   - MATLAB (MKL) does not need them; MATLAB's own lapack.h omits them.
 *   - gfortran-built LAPACK (OpenBLAS, reference LAPACK) expects them at
 *     the end of the argument list. Define CTRL_F77_STRLEN to pass them.
 *
 * Build switches:
 *   CTRL_F77_NOUNDERSCORE  force plain names (default on _WIN32)
 *   CTRL_F77_UNDERSCORE    force trailing underscore
 *   CTRL_F77_STRLEN        append hidden string lengths (gfortran builds)
 */
#ifndef CTRL_LAPACK_H
#define CTRL_LAPACK_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef ptrdiff_t ctrl_lint;   /* LAPACK/BLAS integer */

#if defined(CTRL_F77_UNDERSCORE)
#  define CTRL_F77(name) name##_
#elif defined(CTRL_F77_NOUNDERSCORE) || defined(_WIN32)
#  define CTRL_F77(name) name
#else
#  define CTRL_F77(name) name##_
#endif

#ifdef CTRL_F77_STRLEN
#  define CTRL_SL_DECL1 , size_t
#  define CTRL_SL_DECL2 , size_t, size_t
#  define CTRL_SL_DECL3 , size_t, size_t, size_t
#  define CTRL_SL_DECL4 , size_t, size_t, size_t, size_t
#  define CTRL_SL1 , (size_t)1
#  define CTRL_SL2 , (size_t)1, (size_t)1
#  define CTRL_SL3 , (size_t)1, (size_t)1, (size_t)1
#  define CTRL_SL4 , (size_t)1, (size_t)1, (size_t)1, (size_t)1
#else
#  define CTRL_SL_DECL1
#  define CTRL_SL_DECL2
#  define CTRL_SL_DECL3
#  define CTRL_SL_DECL4
#  define CTRL_SL1
#  define CTRL_SL2
#  define CTRL_SL3
#  define CTRL_SL4
#endif

/* ---- BLAS ---------------------------------------------------------- */
void CTRL_F77(dgemm)(const char *transa, const char *transb,
                     const ctrl_lint *m, const ctrl_lint *n, const ctrl_lint *k,
                     const double *alpha, const double *a, const ctrl_lint *lda,
                     const double *b, const ctrl_lint *ldb,
                     const double *beta, double *c, const ctrl_lint *ldc
                     CTRL_SL_DECL2);

/* ---- LAPACK -------------------------------------------------------- */
void CTRL_F77(dgeev)(const char *jobvl, const char *jobvr, const ctrl_lint *n,
                     double *a, const ctrl_lint *lda, double *wr, double *wi,
                     double *vl, const ctrl_lint *ldvl, double *vr,
                     const ctrl_lint *ldvr, double *work, const ctrl_lint *lwork,
                     ctrl_lint *info CTRL_SL_DECL2);

void CTRL_F77(dgetrf)(const ctrl_lint *m, const ctrl_lint *n, double *a,
                      const ctrl_lint *lda, ctrl_lint *ipiv, ctrl_lint *info);

void CTRL_F77(dgetrs)(const char *trans, const ctrl_lint *n,
                      const ctrl_lint *nrhs, const double *a,
                      const ctrl_lint *lda, const ctrl_lint *ipiv, double *b,
                      const ctrl_lint *ldb, ctrl_lint *info CTRL_SL_DECL1);

void CTRL_F77(dgecon)(const char *norm, const ctrl_lint *n, const double *a,
                      const ctrl_lint *lda, const double *anorm, double *rcond,
                      double *work, ctrl_lint *iwork, ctrl_lint *info
                      CTRL_SL_DECL1);

double CTRL_F77(dlange)(const char *norm, const ctrl_lint *m,
                        const ctrl_lint *n, const double *a,
                        const ctrl_lint *lda, double *work CTRL_SL_DECL1);

void CTRL_F77(dgebal)(const char *job, const ctrl_lint *n, double *a,
                      const ctrl_lint *lda, ctrl_lint *ilo, ctrl_lint *ihi,
                      double *scale, ctrl_lint *info CTRL_SL_DECL1);

void CTRL_F77(dggev)(const char *jobvl, const char *jobvr, const ctrl_lint *n,
                     double *a, const ctrl_lint *lda, double *b, const ctrl_lint *ldb,
                     double *alphar, double *alphai, double *beta,
                     double *vl, const ctrl_lint *ldvl, double *vr,
                     const ctrl_lint *ldvr, double *work, const ctrl_lint *lwork,
                     ctrl_lint *info CTRL_SL_DECL2);

void CTRL_F77(dgesvd)(const char *jobu, const char *jobvt, const ctrl_lint *m,
                      const ctrl_lint *n, double *a, const ctrl_lint *lda, double *s,
                      double *u, const ctrl_lint *ldu, double *vt, const ctrl_lint *ldvt,
                      double *work, const ctrl_lint *lwork, ctrl_lint *info CTRL_SL_DECL2);

/* complex*16 routines; ctrl_cplx is layout compatible with COMPLEX*16 */
void CTRL_F77(zgetrf)(const ctrl_lint *m, const ctrl_lint *n, void *a,
                      const ctrl_lint *lda, ctrl_lint *ipiv, ctrl_lint *info);

void CTRL_F77(zgetrs)(const char *trans, const ctrl_lint *n,
                      const ctrl_lint *nrhs, const void *a,
                      const ctrl_lint *lda, const ctrl_lint *ipiv, void *b,
                      const ctrl_lint *ldb, ctrl_lint *info CTRL_SL_DECL1);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_LAPACK_H */
