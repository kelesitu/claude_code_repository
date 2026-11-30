/*
 * n0_toolchain_mex.c - Faz0 Nesne / N0: toolchain test.
 *
 * Tests on the user's machine (Windows, MSVC 2017, MATLAB R2019b+):
 *   1. -R2018a MEX API (interleaved complex, mxGetDoubles).
 *   2. Linking to MATLAB's LAPACK/BLAS with 64-bit (ptrdiff_t) integers,
 *      through the library's own binding header ctrl/ctrl_lapack.h.
 *   3. OpenMP (MSVC: OpenMP 2.0) with per-thread workspace.
 *   4. Determinism: the same task gives bitwise identical results
 *      whatever thread runs it.
 *
 * Usage (from ip_n0_run.m):
 *   R = n0_toolchain_mex(A, K, nthreads)
 *     A        : n-by-n real double
 *     K        : number of independent tasks (task k uses A*(1+k/K))
 *     nthreads : 0 -> serial code path (no OpenMP region),
 *                >0 -> OpenMP region with that many threads
 *   R : struct with fields
 *     eig          n-by-K complex, eigenvalues in LAPACK order
 *     gemm_maxerr  max |dgemm(A,A) - naive A*A| over tasks
 *     info         max LAPACK info over tasks (0 = all ok)
 *     threads_used number of distinct threads that executed tasks
 *     omp          _OPENMP value (0 if compiled without OpenMP)
 *     msc_ver      _MSC_VER (0 if not MSVC)
 *     gcc_ver      __GNUC__*100+__GNUC_MINOR__ (0 if not gcc)
 *     ptrdiff_bytes sizeof(ptrdiff_t)
 *     interleaved  1 if built with the interleaved complex API
 *
 * Rules demonstrated here and used by the whole library:
 *   - no mx* call inside a parallel region (mxMalloc is not thread safe),
 *   - worker threads use malloc/free or caller-provided workspace,
 *   - no global or static mutable state.
 */
#include "mex.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "ctrl/ctrl_lapack.h"

#define N0_MAX_THREADS 256

/* One task: eigenvalues of Ak = s*A, s = 1 + k/K, and a dgemm check.
 * Returns LAPACK info; writes n eigenvalues (re, im interleaved). */
static ctrl_lint n0_task(const double *A, ctrl_lint n, double s,
                         double *eig_out, double *gemm_err)
{
    ctrl_lint nn = n * n, lwork, info = 0, i, j, l, one = 1;
    double *Ak, *wr, *wi, *work, *C, *Cref, wq, alpha = 1.0, beta = 0.0, err;
    double dummy = 0.0;

    /* documented minimum for JOBVL=JOBVR='N' is 3*n; add room for blocking */
    lwork = 8 * (n > 1 ? n : 1) + 64;
    Ak   = (double *)malloc((size_t)(nn > 0 ? nn : 1) * sizeof(double));
    wr   = (double *)malloc((size_t)(n > 0 ? n : 1) * sizeof(double));
    wi   = (double *)malloc((size_t)(n > 0 ? n : 1) * sizeof(double));
    work = (double *)malloc((size_t)lwork * sizeof(double));
    C    = (double *)malloc((size_t)(nn > 0 ? nn : 1) * sizeof(double));
    Cref = (double *)malloc((size_t)(nn > 0 ? nn : 1) * sizeof(double));
    if (!Ak || !wr || !wi || !work || !C || !Cref) {
        free(Ak); free(wr); free(wi); free(work); free(C); free(Cref);
        *gemm_err = HUGE_VAL;
        return -1000;
    }
    for (i = 0; i < nn; ++i) Ak[i] = s * A[i];

    /* BLAS: C = Ak*Ak, compared with a naive triple loop */
    CTRL_F77(dgemm)("N", "N", &n, &n, &n, &alpha, Ak, &n, Ak, &n, &beta, C, &n
                    CTRL_SL2);
    err = 0.0;
    for (j = 0; j < n; ++j) {
        for (i = 0; i < n; ++i) {
            wq = 0.0;
            for (l = 0; l < n; ++l) wq += Ak[i + l * n] * Ak[l + j * n];
            Cref[i + j * n] = wq;
            wq = fabs(wq - C[i + j * n]);
            if (wq > err) err = wq;
        }
    }
    *gemm_err = err;

    /* LAPACK with character arguments */
    CTRL_F77(dgeev)("N", "N", &n, Ak, &n, wr, wi, &dummy, &one, &dummy, &one,
                    work, &lwork, &info CTRL_SL2);
    for (i = 0; i < n; ++i) {
        eig_out[2 * i]     = wr[i];
        eig_out[2 * i + 1] = wi[i];
    }
    free(Ak); free(wr); free(wi); free(work); free(C); free(Cref);
    return info;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const char *fields[] = {"eig", "gemm_maxerr", "info", "threads_used",
                            "omp", "msc_ver", "gcc_ver", "ptrdiff_bytes",
                            "interleaved"};
    const double *A;
    ctrl_lint n, maxinfo = 0;
    int K, k, nthreads, nused = 0, t;
    double maxerr = 0.0;
    double *eigbuf, *errbuf;
    ctrl_lint *infobuf;
    int *tid_used;
    mxArray *E;
    double *pe;
    mxComplexDouble *pc;
    ctrl_lint i;

    (void)nlhs;
    if (nrhs != 3)
        mexErrMsgIdAndTxt("n0:nargin", "Usage: R = n0_toolchain_mex(A, K, nthreads)");
    if (!mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]) ||
        mxGetM(prhs[0]) != mxGetN(prhs[0]))
        mexErrMsgIdAndTxt("n0:A", "A must be a real, full, square double matrix.");
    A = mxGetDoubles(prhs[0]);
    n = (ctrl_lint)mxGetM(prhs[0]);
    K = (int)mxGetScalar(prhs[1]);
    nthreads = (int)mxGetScalar(prhs[2]);
    if (K < 1) mexErrMsgIdAndTxt("n0:K", "K must be >= 1.");
    if (nthreads < 0 || nthreads > N0_MAX_THREADS)
        mexErrMsgIdAndTxt("n0:nthreads", "nthreads must be in 0..256.");

    /* All allocations happen here, outside the parallel region. */
    eigbuf   = (double *)mxCalloc((size_t)(2 * n * K + 1), sizeof(double));
    errbuf   = (double *)mxCalloc((size_t)K, sizeof(double));
    infobuf  = (ctrl_lint *)mxCalloc((size_t)K, sizeof(ctrl_lint));
    tid_used = (int *)mxCalloc(N0_MAX_THREADS, sizeof(int));

    if (nthreads == 0) {
        for (k = 0; k < K; ++k)
            infobuf[k] = n0_task(A, n, 1.0 + (double)k / K, eigbuf + 2 * n * k,
                                 errbuf + k);
        tid_used[0] = 1;
    } else {
#ifdef _OPENMP
        #pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
        for (k = 0; k < K; ++k) {
            int me = omp_get_thread_num();
            infobuf[k] = n0_task(A, n, 1.0 + (double)k / K, eigbuf + 2 * n * k,
                                 errbuf + k);
            if (me >= 0 && me < N0_MAX_THREADS) tid_used[me] = 1;
        }
#else
        for (k = 0; k < K; ++k)
            infobuf[k] = n0_task(A, n, 1.0 + (double)k / K, eigbuf + 2 * n * k,
                                 errbuf + k);
        tid_used[0] = 1;
#endif
    }

    for (k = 0; k < K; ++k) {
        if (errbuf[k] > maxerr) maxerr = errbuf[k];
        if (infobuf[k] != 0 && (maxinfo == 0 || infobuf[k] < 0)) maxinfo = infobuf[k];
    }
    for (t = 0; t < N0_MAX_THREADS; ++t) nused += tid_used[t];

    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    E = mxCreateDoubleMatrix((mwSize)n, (mwSize)K, mxCOMPLEX);
#if MX_HAS_INTERLEAVED_COMPLEX
    pc = mxGetComplexDoubles(E);
    for (i = 0; i < n * K; ++i) {
        pc[i].real = eigbuf[2 * i];
        pc[i].imag = eigbuf[2 * i + 1];
    }
    (void)pe;
#else
    pe = mxGetPr(E);
    for (i = 0; i < n * K; ++i) pe[i] = eigbuf[2 * i];
    pe = mxGetPi(E);
    for (i = 0; i < n * K; ++i) pe[i] = eigbuf[2 * i + 1];
    (void)pc;
#endif
    mxSetField(plhs[0], 0, "eig", E);
    mxSetField(plhs[0], 0, "gemm_maxerr", mxCreateDoubleScalar(maxerr));
    mxSetField(plhs[0], 0, "info", mxCreateDoubleScalar((double)maxinfo));
    mxSetField(plhs[0], 0, "threads_used", mxCreateDoubleScalar((double)nused));
#ifdef _OPENMP
    mxSetField(plhs[0], 0, "omp", mxCreateDoubleScalar((double)_OPENMP));
#else
    mxSetField(plhs[0], 0, "omp", mxCreateDoubleScalar(0.0));
#endif
#ifdef _MSC_VER
    mxSetField(plhs[0], 0, "msc_ver", mxCreateDoubleScalar((double)_MSC_VER));
#else
    mxSetField(plhs[0], 0, "msc_ver", mxCreateDoubleScalar(0.0));
#endif
#if defined(__GNUC__) && !defined(__clang__)
    mxSetField(plhs[0], 0, "gcc_ver",
               mxCreateDoubleScalar((double)(__GNUC__ * 100 + __GNUC_MINOR__)));
#else
    mxSetField(plhs[0], 0, "gcc_ver", mxCreateDoubleScalar(0.0));
#endif
    mxSetField(plhs[0], 0, "ptrdiff_bytes",
               mxCreateDoubleScalar((double)sizeof(ptrdiff_t)));
    mxSetField(plhs[0], 0, "interleaved",
               mxCreateDoubleScalar((double)MX_HAS_INTERLEAVED_COMPLEX));

    mxFree(eigbuf);
    mxFree(errbuf);
    mxFree(infobuf);
    mxFree(tid_used);
}
