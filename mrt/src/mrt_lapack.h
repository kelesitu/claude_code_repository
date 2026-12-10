/*
 * mrt_lapack.h - LAPACK/BLAS routines used by mrt's linear algebra.
 *
 * Same binding scheme as ctrl/include/ctrl/ctrl_lapack.h:
 *   - 64-bit integers (ptrdiff_t): MATLAB's libmwlapack/libmwblas
 *     (-R2018a / -largeArrayDims) and ILP64 OpenBLAS on Linux;
 *   - plain names on Windows (MATLAB), trailing underscore elsewhere;
 *   - hidden Fortran string lengths only for gfortran-built libraries
 *     (define MRT_F77_STRLEN; MATLAB's MKL does not take them).
 * Complex*16 arrays are interleaved (re, im) doubles, the layout of
 * mrt's complex data, passed as void*.
 *
 * Build switches: MRT_F77_UNDERSCORE / MRT_F77_NOUNDERSCORE force the
 * symbol style, MRT_F77_STRLEN appends string lengths.
 */
#ifndef MRT_LAPACK_H
#define MRT_LAPACK_H

#include <stddef.h>

typedef ptrdiff_t mrt_lint;

#if defined(MRT_F77_UNDERSCORE)
#  define MRT_F77(name) name##_
#elif defined(MRT_F77_NOUNDERSCORE) || defined(_WIN32)
#  define MRT_F77(name) name
#else
#  define MRT_F77(name) name##_
#endif

#ifdef MRT_F77_STRLEN
#  define MRT_SLD1 , size_t
#  define MRT_SLD2 , size_t, size_t
#  define MRT_SLD3 , size_t, size_t, size_t
#  define MRT_SLD4 , size_t, size_t, size_t, size_t
#  define MRT_SL1 , (size_t)1
#  define MRT_SL2 , (size_t)1, (size_t)1
#  define MRT_SL3 , (size_t)1, (size_t)1, (size_t)1
#  define MRT_SL4 , (size_t)1, (size_t)1, (size_t)1, (size_t)1
#else
#  define MRT_SLD1
#  define MRT_SLD2
#  define MRT_SLD3
#  define MRT_SLD4
#  define MRT_SL1
#  define MRT_SL2
#  define MRT_SL3
#  define MRT_SL4
#endif

typedef const char *mrt_cs;
typedef const mrt_lint *mrt_ci;

/* ---- BLAS ------------------------------------------------------------- */
void MRT_F77(dgemm)(mrt_cs ta, mrt_cs tb, mrt_ci m, mrt_ci n, mrt_ci k, const double *alpha,
                    const double *a, mrt_ci lda, const double *b, mrt_ci ldb, const double *beta,
                    double *c, mrt_ci ldc MRT_SLD2);
void MRT_F77(zgemm)(mrt_cs ta, mrt_cs tb, mrt_ci m, mrt_ci n, mrt_ci k, const void *alpha,
                    const void *a, mrt_ci lda, const void *b, mrt_ci ldb, const void *beta,
                    void *c, mrt_ci ldc MRT_SLD2);
void MRT_F77(dtrsm)(mrt_cs side, mrt_cs uplo, mrt_cs ta, mrt_cs diag, mrt_ci m, mrt_ci n,
                    const double *alpha, const double *a, mrt_ci lda, double *b, mrt_ci ldb MRT_SLD4);
void MRT_F77(ztrsm)(mrt_cs side, mrt_cs uplo, mrt_cs ta, mrt_cs diag, mrt_ci m, mrt_ci n,
                    const void *alpha, const void *a, mrt_ci lda, void *b, mrt_ci ldb MRT_SLD4);

/* ---- LU --------------------------------------------------------------- */
void MRT_F77(dgetrf)(mrt_ci m, mrt_ci n, double *a, mrt_ci lda, mrt_lint *ipiv, mrt_lint *info);
void MRT_F77(zgetrf)(mrt_ci m, mrt_ci n, void *a, mrt_ci lda, mrt_lint *ipiv, mrt_lint *info);
void MRT_F77(dgetrs)(mrt_cs tr, mrt_ci n, mrt_ci nrhs, const double *a, mrt_ci lda, const mrt_lint *ipiv,
                     double *b, mrt_ci ldb, mrt_lint *info MRT_SLD1);
void MRT_F77(zgetrs)(mrt_cs tr, mrt_ci n, mrt_ci nrhs, const void *a, mrt_ci lda, const mrt_lint *ipiv,
                     void *b, mrt_ci ldb, mrt_lint *info MRT_SLD1);
void MRT_F77(dgetri)(mrt_ci n, double *a, mrt_ci lda, const mrt_lint *ipiv, double *work, mrt_ci lwork,
                     mrt_lint *info);
void MRT_F77(zgetri)(mrt_ci n, void *a, mrt_ci lda, const mrt_lint *ipiv, void *work, mrt_ci lwork,
                     mrt_lint *info);
void MRT_F77(dgecon)(mrt_cs nrm, mrt_ci n, const double *a, mrt_ci lda, const double *anorm, double *rcond,
                     double *work, mrt_lint *iwork, mrt_lint *info MRT_SLD1);
void MRT_F77(zgecon)(mrt_cs nrm, mrt_ci n, const void *a, mrt_ci lda, const double *anorm, double *rcond,
                     void *work, double *rwork, mrt_lint *info MRT_SLD1);
double MRT_F77(dlange)(mrt_cs nrm, mrt_ci m, mrt_ci n, const double *a, mrt_ci lda, double *work MRT_SLD1);
double MRT_F77(zlange)(mrt_cs nrm, mrt_ci m, mrt_ci n, const void *a, mrt_ci lda, double *work MRT_SLD1);

/* ---- triangular ------------------------------------------------------- */
void MRT_F77(dtrcon)(mrt_cs nrm, mrt_cs uplo, mrt_cs diag, mrt_ci n, const double *a, mrt_ci lda,
                     double *rcond, double *work, mrt_lint *iwork, mrt_lint *info MRT_SLD3);
void MRT_F77(ztrcon)(mrt_cs nrm, mrt_cs uplo, mrt_cs diag, mrt_ci n, const void *a, mrt_ci lda,
                     double *rcond, void *work, double *rwork, mrt_lint *info MRT_SLD3);

/* ---- Cholesky / LDL' -------------------------------------------------- */
void MRT_F77(dpotrf)(mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, mrt_lint *info MRT_SLD1);
void MRT_F77(zpotrf)(mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, mrt_lint *info MRT_SLD1);
void MRT_F77(dpotrs)(mrt_cs uplo, mrt_ci n, mrt_ci nrhs, const double *a, mrt_ci lda, double *b, mrt_ci ldb,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(zpotrs)(mrt_cs uplo, mrt_ci n, mrt_ci nrhs, const void *a, mrt_ci lda, void *b, mrt_ci ldb,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(dpocon)(mrt_cs uplo, mrt_ci n, const double *a, mrt_ci lda, const double *anorm, double *rcond,
                     double *work, mrt_lint *iwork, mrt_lint *info MRT_SLD1);
void MRT_F77(zpocon)(mrt_cs uplo, mrt_ci n, const void *a, mrt_ci lda, const double *anorm, double *rcond,
                     void *work, double *rwork, mrt_lint *info MRT_SLD1);
double MRT_F77(dlansy)(mrt_cs nrm, mrt_cs uplo, mrt_ci n, const double *a, mrt_ci lda, double *work MRT_SLD2);
double MRT_F77(zlanhe)(mrt_cs nrm, mrt_cs uplo, mrt_ci n, const void *a, mrt_ci lda, double *work MRT_SLD2);
void MRT_F77(dsytrf)(mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, mrt_lint *ipiv, double *work, mrt_ci lwork,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(zhetrf)(mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, mrt_lint *ipiv, void *work, mrt_ci lwork,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(dsytrs)(mrt_cs uplo, mrt_ci n, mrt_ci nrhs, const double *a, mrt_ci lda, const mrt_lint *ipiv,
                     double *b, mrt_ci ldb, mrt_lint *info MRT_SLD1);
void MRT_F77(zhetrs)(mrt_cs uplo, mrt_ci n, mrt_ci nrhs, const void *a, mrt_ci lda, const mrt_lint *ipiv,
                     void *b, mrt_ci ldb, mrt_lint *info MRT_SLD1);
void MRT_F77(dsycon)(mrt_cs uplo, mrt_ci n, const double *a, mrt_ci lda, const mrt_lint *ipiv,
                     const double *anorm, double *rcond, double *work, mrt_lint *iwork, mrt_lint *info MRT_SLD1);
void MRT_F77(zhecon)(mrt_cs uplo, mrt_ci n, const void *a, mrt_ci lda, const mrt_lint *ipiv,
                     const double *anorm, double *rcond, void *work, mrt_lint *info MRT_SLD1);
void MRT_F77(dsytri)(mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, const mrt_lint *ipiv, double *work,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(zhetri)(mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, const mrt_lint *ipiv, void *work,
                     mrt_lint *info MRT_SLD1);

/* ---- QR --------------------------------------------------------------- */
void MRT_F77(dgeqp3)(mrt_ci m, mrt_ci n, double *a, mrt_ci lda, mrt_lint *jpvt, double *tau, double *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(zgeqp3)(mrt_ci m, mrt_ci n, void *a, mrt_ci lda, mrt_lint *jpvt, void *tau, void *work,
                     mrt_ci lwork, double *rwork, mrt_lint *info);
void MRT_F77(dgeqrf)(mrt_ci m, mrt_ci n, double *a, mrt_ci lda, double *tau, double *work, mrt_ci lwork,
                     mrt_lint *info);
void MRT_F77(zgeqrf)(mrt_ci m, mrt_ci n, void *a, mrt_ci lda, void *tau, void *work, mrt_ci lwork,
                     mrt_lint *info);
void MRT_F77(dorgqr)(mrt_ci m, mrt_ci n, mrt_ci k, double *a, mrt_ci lda, const double *tau, double *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(zungqr)(mrt_ci m, mrt_ci n, mrt_ci k, void *a, mrt_ci lda, const void *tau, void *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(dormqr)(mrt_cs side, mrt_cs tr, mrt_ci m, mrt_ci n, mrt_ci k, const double *a, mrt_ci lda,
                     const double *tau, double *c, mrt_ci ldc, double *work, mrt_ci lwork,
                     mrt_lint *info MRT_SLD2);
void MRT_F77(zunmqr)(mrt_cs side, mrt_cs tr, mrt_ci m, mrt_ci n, mrt_ci k, const void *a, mrt_ci lda,
                     const void *tau, void *c, mrt_ci ldc, void *work, mrt_ci lwork, mrt_lint *info MRT_SLD2);

/* ---- SVD -------------------------------------------------------------- */
void MRT_F77(dgesvd)(mrt_cs ju, mrt_cs jvt, mrt_ci m, mrt_ci n, double *a, mrt_ci lda, double *s,
                     double *u, mrt_ci ldu, double *vt, mrt_ci ldvt, double *work, mrt_ci lwork,
                     mrt_lint *info MRT_SLD2);
void MRT_F77(zgesvd)(mrt_cs ju, mrt_cs jvt, mrt_ci m, mrt_ci n, void *a, mrt_ci lda, double *s,
                     void *u, mrt_ci ldu, void *vt, mrt_ci ldvt, void *work, mrt_ci lwork, double *rwork,
                     mrt_lint *info MRT_SLD2);
void MRT_F77(dgesdd)(mrt_cs jz, mrt_ci m, mrt_ci n, double *a, mrt_ci lda, double *s, double *u, mrt_ci ldu,
                     double *vt, mrt_ci ldvt, double *work, mrt_ci lwork, mrt_lint *iwork,
                     mrt_lint *info MRT_SLD1);
void MRT_F77(zgesdd)(mrt_cs jz, mrt_ci m, mrt_ci n, void *a, mrt_ci lda, double *s, void *u, mrt_ci ldu,
                     void *vt, mrt_ci ldvt, void *work, mrt_ci lwork, double *rwork, mrt_lint *iwork,
                     mrt_lint *info MRT_SLD1);

/* ---- eigenvalues ------------------------------------------------------ */
void MRT_F77(dsyev)(mrt_cs jz, mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, double *w, double *work,
                    mrt_ci lwork, mrt_lint *info MRT_SLD2);
void MRT_F77(zheev)(mrt_cs jz, mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, double *w, void *work,
                    mrt_ci lwork, double *rwork, mrt_lint *info MRT_SLD2);
void MRT_F77(dgeev)(mrt_cs jl, mrt_cs jr, mrt_ci n, double *a, mrt_ci lda, double *wr, double *wi,
                    double *vl, mrt_ci ldvl, double *vr, mrt_ci ldvr, double *work, mrt_ci lwork,
                    mrt_lint *info MRT_SLD2);
void MRT_F77(zgeev)(mrt_cs jl, mrt_cs jr, mrt_ci n, void *a, mrt_ci lda, void *w, void *vl, mrt_ci ldvl,
                    void *vr, mrt_ci ldvr, void *work, mrt_ci lwork, double *rwork, mrt_lint *info MRT_SLD2);
void MRT_F77(dgeevx)(mrt_cs bal, mrt_cs jl, mrt_cs jr, mrt_cs sense, mrt_ci n, double *a, mrt_ci lda,
                     double *wr, double *wi, double *vl, mrt_ci ldvl, double *vr, mrt_ci ldvr, mrt_lint *ilo,
                     mrt_lint *ihi, double *scale, double *abnrm, double *rconde, double *rcondv,
                     double *work, mrt_ci lwork, mrt_lint *iwork, mrt_lint *info MRT_SLD4);
void MRT_F77(zgeevx)(mrt_cs bal, mrt_cs jl, mrt_cs jr, mrt_cs sense, mrt_ci n, void *a, mrt_ci lda,
                     void *w, void *vl, mrt_ci ldvl, void *vr, mrt_ci ldvr, mrt_lint *ilo, mrt_lint *ihi,
                     double *scale, double *abnrm, double *rconde, double *rcondv, void *work,
                     mrt_ci lwork, double *rwork, mrt_lint *info MRT_SLD4);
void MRT_F77(dggev)(mrt_cs jl, mrt_cs jr, mrt_ci n, double *a, mrt_ci lda, double *b, mrt_ci ldb,
                    double *alphar, double *alphai, double *beta, double *vl, mrt_ci ldvl, double *vr,
                    mrt_ci ldvr, double *work, mrt_ci lwork, mrt_lint *info MRT_SLD2);
void MRT_F77(zggev)(mrt_cs jl, mrt_cs jr, mrt_ci n, void *a, mrt_ci lda, void *b, mrt_ci ldb, void *alpha,
                    void *beta, void *vl, mrt_ci ldvl, void *vr, mrt_ci ldvr, void *work, mrt_ci lwork,
                    double *rwork, mrt_lint *info MRT_SLD2);
void MRT_F77(dsygv)(mrt_ci itype, mrt_cs jz, mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, double *b,
                    mrt_ci ldb, double *w, double *work, mrt_ci lwork, mrt_lint *info MRT_SLD2);
void MRT_F77(zhegv)(mrt_ci itype, mrt_cs jz, mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, void *b,
                    mrt_ci ldb, double *w, void *work, mrt_ci lwork, double *rwork, mrt_lint *info MRT_SLD2);

/* ---- balancing, Hessenberg, Schur ------------------------------------- */
void MRT_F77(dgebal)(mrt_cs job, mrt_ci n, double *a, mrt_ci lda, mrt_lint *ilo, mrt_lint *ihi,
                     double *scale, mrt_lint *info MRT_SLD1);
void MRT_F77(zgebal)(mrt_cs job, mrt_ci n, void *a, mrt_ci lda, mrt_lint *ilo, mrt_lint *ihi,
                     double *scale, mrt_lint *info MRT_SLD1);
void MRT_F77(dgehrd)(mrt_ci n, mrt_ci ilo, mrt_ci ihi, double *a, mrt_ci lda, double *tau, double *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(zgehrd)(mrt_ci n, mrt_ci ilo, mrt_ci ihi, void *a, mrt_ci lda, void *tau, void *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(dorghr)(mrt_ci n, mrt_ci ilo, mrt_ci ihi, double *a, mrt_ci lda, const double *tau,
                     double *work, mrt_ci lwork, mrt_lint *info);
void MRT_F77(zunghr)(mrt_ci n, mrt_ci ilo, mrt_ci ihi, void *a, mrt_ci lda, const void *tau, void *work,
                     mrt_ci lwork, mrt_lint *info);
void MRT_F77(dsytrd)(mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, double *d, double *e, double *tau,
                     double *work, mrt_ci lwork, mrt_lint *info MRT_SLD1);
void MRT_F77(zhetrd)(mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, double *d, double *e, void *tau,
                     void *work, mrt_ci lwork, mrt_lint *info MRT_SLD1);
void MRT_F77(dorgtr)(mrt_cs uplo, mrt_ci n, double *a, mrt_ci lda, const double *tau, double *work,
                     mrt_ci lwork, mrt_lint *info MRT_SLD1);
void MRT_F77(zungtr)(mrt_cs uplo, mrt_ci n, void *a, mrt_ci lda, const void *tau, void *work,
                     mrt_ci lwork, mrt_lint *info MRT_SLD1);
/* sort = 'N' only (select unused); bwork: LOGICAL array (LAPACK integer) */
void MRT_F77(dgees)(mrt_cs jvs, mrt_cs sort, void *select, mrt_ci n, double *a, mrt_ci lda, mrt_lint *sdim,
                    double *wr, double *wi, double *vs, mrt_ci ldvs, double *work, mrt_ci lwork,
                    mrt_lint *bwork, mrt_lint *info MRT_SLD2);
void MRT_F77(zgees)(mrt_cs jvs, mrt_cs sort, void *select, mrt_ci n, void *a, mrt_ci lda, mrt_lint *sdim,
                    void *w, void *vs, mrt_ci ldvs, void *work, mrt_ci lwork, double *rwork,
                    mrt_lint *bwork, mrt_lint *info MRT_SLD2);

/* Hessenberg QR: job 'E'/'S', compz 'N'/'I'/'V' */
void MRT_F77(dhseqr)(mrt_cs job, mrt_cs compz, mrt_ci n, mrt_ci ilo, mrt_ci ihi, double *h, mrt_ci ldh,
                     double *wr, double *wi, double *z, mrt_ci ldz, double *work, mrt_ci lwork,
                     mrt_lint *info MRT_SLD2);
void MRT_F77(zhseqr)(mrt_cs job, mrt_cs compz, mrt_ci n, mrt_ci ilo, mrt_ci ihi, void *h, mrt_ci ldh,
                     void *w, void *z, mrt_ci ldz, void *work, mrt_ci lwork, mrt_lint *info MRT_SLD2);

/* tridiagonal LU (dl, d, du, du2, ipiv) and solve */
void MRT_F77(dgttrf)(mrt_ci n, double *dl, double *d, double *du, double *du2, mrt_lint *ipiv, mrt_lint *info);
void MRT_F77(dgttrs)(mrt_cs trans, mrt_ci n, mrt_ci nrhs, const double *dl, const double *d, const double *du,
                     const double *du2, const mrt_lint *ipiv, double *b, mrt_ci ldb, mrt_lint *info MRT_SLD1);

#endif
