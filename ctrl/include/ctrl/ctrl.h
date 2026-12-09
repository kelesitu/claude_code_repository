/*
 * ctrl.h - core types of the ctrl library (Faz0 Nesne).
 *
 * Design rules (see docs/faz0_nesne_spesifikasyon.md):
 *   - C89/C99 subset that compiles with MSVC 2017 and gcc/clang:
 *     no VLAs, no C99 _Complex, no designated initializers.
 *   - No global or static mutable state: every function is reentrant and
 *     safe to call from OpenMP threads and parfor workers.
 *   - No malloc in the library: all memory comes from a caller-provided
 *     arena (ctrl_arena). Results stay valid until the arena is reset.
 *   - Matrices are column-major doubles with leading dimension = number
 *     of rows (the "packed" layout MATLAB uses).
 *   - Functions return a ctrl_status (0 = success, < 0 = error).
 */
#ifndef CTRL_H
#define CTRL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef ptrdiff_t ctrl_int;

/* Layout compatible with MATLAB's mxComplexDouble and Fortran COMPLEX*16 */
typedef struct {
    double re;
    double im;
} ctrl_cplx;

typedef enum {
    CTRL_OK          =  0,
    CTRL_E_ARG       = -1,  /* invalid argument (NULL, negative size, ...) */
    CTRL_E_DIM       = -2,  /* incompatible dimensions                     */
    CTRL_E_TS        = -3,  /* incompatible sample times                   */
    CTRL_E_NOMEM     = -4,  /* arena too small                             */
    CTRL_E_SINGULAR  = -5,  /* singular matrix / algebraic loop            */
    CTRL_E_LAPACK    = -6,  /* LAPACK reported an error                    */
    CTRL_E_IMPROPER  = -7,  /* operation needs a proper/biproper model     */
    CTRL_E_NOTIMPL   = -8,  /* not implemented yet                         */
    CTRL_E_INDEX     = -9,  /* index out of range                          */
    CTRL_E_DELAY     = -10  /* not possible with (internal) time delays    */
} ctrl_status;

/* Short English description of a status code (static, thread safe). */
const char *ctrl_status_str(int status);

/* ---- arena: bump allocator over caller memory ------------------------- */
typedef struct {
    unsigned char *base;
    size_t size;    /* bytes available                          */
    size_t used;    /* bytes in use                             */
    size_t peak;    /* high-water mark (for sizing workspaces)  */
} ctrl_arena;

void   ctrl_arena_init(ctrl_arena *a, void *buf, size_t size);
void  *ctrl_arena_alloc(ctrl_arena *a, size_t bytes); /* 16-byte aligned, NULL if full */
double *ctrl_arena_doubles(ctrl_arena *a, ctrl_int n);
ctrl_int *ctrl_arena_ints(ctrl_arena *a, ctrl_int n);
ctrl_cplx *ctrl_arena_cplx(ctrl_arena *a, ctrl_int n);
size_t ctrl_arena_mark(const ctrl_arena *a);
void   ctrl_arena_release(ctrl_arena *a, size_t mark);
void   ctrl_arena_reset(ctrl_arena *a);

/* ---- sample time rules (MATLAB conventions) ----------------------------
 * Ts > 0 : discrete with that sample time
 * Ts = 0 : continuous
 * Ts = -1: discrete, unspecified sample time
 * A static gain (no states) with Ts = 0 combines with any sample time.
 */
int ctrl_ts_combine(double ts1, int static1, double ts2, int static2, double *ts);

#ifdef __cplusplus
}
#endif

#endif /* CTRL_H */
