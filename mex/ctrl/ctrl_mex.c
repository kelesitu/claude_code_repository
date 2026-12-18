/*
 * ctrl_mex.c - MATLAB gateway to the ctrl object layer (Faz0 Nesne / N4).
 *
 *   R = ctrl_mex(op, arg1, arg2, ...)
 *
 * Models are passed as plain structs (built by matlab/ctrl/ctrl_pack.m):
 *   ss : cls='ss',  A, B, C, D, E ([] = explicit), Ts
 *   tf : cls='tf',  num, den (ny-by-nu cells of row vectors), Ts
 *   zpk: cls='zpk', z, p (cells of column vectors), k, Ts
 *   lft: cls='genss'|'uss' (or a lone block: 'tunableGain', 'AnalysisPoint',
 *        'ultidyn', 'realp'), M (ss struct), blk (struct array: type, id,
 *        ny, nu, value, offset), occ (1-based block index per occurrence),
 *        kind
 * Numeric arrays are static gains. Results come back in the same form;
 * lft results also carry 'value' (getValue as an ss struct).
 *
 * Operations
 *   unary : copy (read and write back) ss tf zpk uminus inv minreal(tol)
 *           sminreal order isproper getValue nominal mpower(k)
 *           subsys(rows,cols) freqresp(w)
 *   binary: plus minus mtimes horzcat vertcat append series parallel
 *           feedback(sign) | feedback(feedin,feedout,sign) (ss)
 *           series(outputs1,inputs2) | parallel(in1,in2,out1,out2) (ss)
 *           lft(nu,ny) (ss)
 *   Index lists are 1-based (MATLAB).
 *   setBlockValue(lft, id, value)
 *   getIOTransfer(lft, IN, OUT, OPEN) | getLoopTransfer(lft, LOCS, sign, OPEN)
 *   | getSensitivity / getCompSensitivity(lft, LOCS, OPEN): signal lists are
 *   n-by-3 [kind blockid ch], kind 0 external / 1 w / 2 z, ch 1-based
 *   Faz0b: pole isstable dcgain ctrb obsv norm2 | sigma(w[,type]) |
 *          evalfr(re, im) | gram(type: 'c' 'o' 'C' 'O') | c2d(Ts, method, prewarp)
 *          | d2c(method, prewarp) | d2d(Ts, method, prewarp)
 *          | explicit (ss(sys, 'explicit'))
 *          (method 0 zoh 1 foh 2 impulse 3 tustin 4 matched; matched and
 *          tustin of zpk return zpk) | expm(A) | logm(A) |
 *          lqr(A, B, Q, R, N, discrete) -> {K, S, e} | tzero -> {z, nrank} |
 *          damp -> {wn, zeta, p} | peakgain(tol, band) -> {gpeak, fpeak} |
 *          pade(T, N) -> {num, den} | gaincross(g[, all]) -> column
 *          (all: {wc, k}) |
 *          bandwidth(drop) | allmargin -> ny-by-1 struct array |
 *          step(mode, wantx[, U, dU, Td, x0]) -> {y, t, x}: mode []
 *          automatic grid, scalar Tfinal, vector t (uniform, from 0); U
 *          bias, dU amplitude (nu values), Td delay, x0 initial state
 *          ([]: steady state for U) | stepinfo(st, rt[, mode]) -> ny-by-nu
 *          struct (exact response; stepinfo_grid: on MATLAB's grid; mode
 *          CTRL_SI_*: 1 = R2021b definitions, TransientTime field) |
 *          stepinfo_data(Y, t, yfinal, st, rt, disc[, yinit, mode]) (Y ns-by-K,
 *          t ns or [] for 1:ns, yfinal and yinit K) -> 1-by-K struct |
 *          prescale(band or []) -> {ss, SL, SR, Freqs, RelAcc} | mugrid
 *   Robust: mussv(H, blk, opt) -> {bnds, dvec, gvec, pvec, sens} |
 *           mussvextract(blk, bnds, dvec, gvec, pvec) -> {VDelta, DL, DR,
 *           GL, GM, GR, Dr, Dc, Grc, Gcr} (arrays 1-by-k[-by-N]) |
 *           loopsens(P, C) -> {Si, Ti, So, To, PSi, CSo, Poles, Stable}
 *           (ss, or genss/uss data when an operand has blocks) |
 *           diskmargin(L, sigma[, r2020a]) -> {DM n-by-1 struct, MM struct} |
 *           diskmargin_io(P, C, sigma[, r2020a]) -> MMIO struct (r2020a:
 *           WorstPerturbation fields, ss data; negative gmin) |
 *           mupeak(sys, blk) -> {[ub lb], Frequency, cert} (ctrl ext.) |
 *           robstab(sys, bounds[, band, w, vary, sensp]) -> {LowerBound,
 *           UpperBound, CriticalFrequency, {wcu ss per block}, Frequency,
 *           Bounds, {worst perturbations per frequency}, Sensitivity,
 *           nominally stable} (uss/genss/plain; ultidyn uncertainty)
 *   Delays (models with the field delay, ctrl_pack(x, reg, true)):
 *           dfreqresp(w) | devalfr(re, im) | dpade(Ni, No, Nx) (negative:
 *           kept) | totaldelay | hasdelay | nodelay (delays set to 0) |
 *           dcross(k, kind, lo, hi) | dwind(w) (margin helpers)
 *   connect(blocks_cell, nv, in_src, out_src, simplify)   (0-based plan,
 *           CTRL_SRC_EXT(k) = -2-k, unconnected = -1)
 *
 * Thread safety: no global state; the arena is allocated per call with
 * mxMalloc (never inside a parallel region).
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#ifndef CTRL_MX_SHIM            /* else: compiled into the mrt library by */
#include "mex.h"                /* mrt_ctrlmex.c on its matrix API shim    */
#endif
#include "ctrl/ctrl_sys.h"
#include "ctrl/ctrl_lft.h"
#include "ctrl/ctrl_minreal.h"
#include "ctrl/ctrl_conv.h"
#include "ctrl/ctrl_analysis.h"
#include "ctrl/ctrl_robust.h"
#include "ctrl/ctrl_delay.h"

#define TRY(x) do { int st_ = (x); if (st_ != CTRL_OK) return st_; } while (0)

typedef struct {
    int kind;          /* 0 numeric, 1 sys, 2 lft */
    ctrl_sys s;
    ctrl_lft l;
    ctrl_int r, c;     /* numeric size */
    double *num;
} obj;

static void fail(int st, const char *where)
{
    char msg[256];
    sprintf(msg, "%s: %s", where, ctrl_status_str(st));
    mexErrMsgIdAndTxt("ctrl:status", "%s", msg);
}

/* ---------------------------------------------------------------- read --- */

static const mxArray *fld(const mxArray *s, const char *name)
{
    const mxArray *f = mxGetField(s, 0, name);
    if (!f) mexErrMsgIdAndTxt("ctrl:arg", "model struct has no field '%s'", name);
    return f;
}

static double scalar(const mxArray *a)
{
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) < 1)
        mexErrMsgIdAndTxt("ctrl:arg", "expected a real double scalar");
    return mxGetScalar(a);
}

/* data of a real, full double array (NULL when empty); errors otherwise */
static double *dvals(const mxArray *a, const char *what)
{
    if (!a || !mxIsDouble(a) || mxIsComplex(a) || mxIsSparse(a))
        mexErrMsgIdAndTxt("ctrl:arg", "%s must be a real full double array", what);
    return mxGetNumberOfElements(a) ? mxGetDoubles(a) : NULL;
}

static int read_ss(const mxArray *s, ctrl_ss *out, ctrl_arena *ar)
{
    const mxArray *A = fld(s, "A"), *B = fld(s, "B"), *C = fld(s, "C"), *D = fld(s, "D");
    const mxArray *E = mxGetField(s, 0, "E");
    ctrl_int nx = (ctrl_int)mxGetM(A), ny = (ctrl_int)mxGetM(D), nu = (ctrl_int)mxGetN(D);
    double *a = dvals(A, "A"), *b = dvals(B, "B"), *c = dvals(C, "C"), *d = dvals(D, "D"), *e = NULL;
    if (mxGetNumberOfElements(A) == 0) nx = 0;
    if (nx > 0 && ((ctrl_int)mxGetN(A) != nx || (ctrl_int)mxGetM(B) != nx || (ctrl_int)mxGetN(B) != nu ||
                   (ctrl_int)mxGetM(C) != ny || (ctrl_int)mxGetN(C) != nx))
        mexErrMsgIdAndTxt("ctrl:arg", "inconsistent ss matrices");
    if (E && mxGetNumberOfElements(E) > 0) {
        e = dvals(E, "E");
        if ((ctrl_int)mxGetM(E) != nx || (ctrl_int)mxGetN(E) != nx)
            mexErrMsgIdAndTxt("ctrl:arg", "inconsistent ss matrices (E)");
    }
    return ctrl_ss_create_dss(out, nx, ny, nu, nx ? a : NULL, nx ? b : NULL, nx ? c : NULL, d, e,
                              scalar(fld(s, "Ts")), ar);
}

static int read_tf(const mxArray *s, ctrl_tf *out, ctrl_arena *ar)
{
    const mxArray *num = fld(s, "num"), *den = fld(s, "den");
    ctrl_int ny = (ctrl_int)mxGetM(num), nu = (ctrl_int)mxGetN(num), ne = ny * nu, e, tn = 0, td = 0;
    ctrl_int *nl, *dl;
    double *nc, *dc;
    if (!mxIsCell(num) || !mxIsCell(den) || mxGetM(den) != mxGetM(num) || mxGetN(den) != mxGetN(num))
        mexErrMsgIdAndTxt("ctrl:arg", "tf num/den must be cells of the same size");
    nl = ctrl_arena_ints(ar, ne); dl = ctrl_arena_ints(ar, ne);
    if (!nl || !dl) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) {
        nl[e] = (ctrl_int)mxGetNumberOfElements(mxGetCell(num, e));
        dl[e] = (ctrl_int)mxGetNumberOfElements(mxGetCell(den, e));
        tn += nl[e]; td += dl[e];
    }
    nc = ctrl_arena_doubles(ar, tn); dc = ctrl_arena_doubles(ar, td);
    if (!nc || !dc) return CTRL_E_NOMEM;
    tn = 0; td = 0;
    for (e = 0; e < ne; ++e) {
        if (nl[e]) memcpy(nc + tn, dvals(mxGetCell(num, e), "tf numerator"), (size_t)nl[e] * sizeof(double));
        if (dl[e]) memcpy(dc + td, dvals(mxGetCell(den, e), "tf denominator"), (size_t)dl[e] * sizeof(double));
        tn += nl[e]; td += dl[e];
    }
    return ctrl_tf_create(out, ny, nu, nl, nc, dl, dc, scalar(fld(s, "Ts")), ar);
}

static void copy_cplx(const mxArray *a, ctrl_cplx *dst)
{
    ctrl_int n = (ctrl_int)mxGetNumberOfElements(a), i;
    if (n == 0) return;
    if (!mxIsDouble(a) || mxIsSparse(a)) mexErrMsgIdAndTxt("ctrl:arg", "zpk zeros/poles must be double");
    if (mxIsComplex(a)) {
        mxComplexDouble *v = mxGetComplexDoubles(a);
        for (i = 0; i < n; ++i) { dst[i].re = v[i].real; dst[i].im = v[i].imag; }
    } else {
        double *v = mxGetDoubles(a);
        for (i = 0; i < n; ++i) { dst[i].re = v[i]; dst[i].im = 0.0; }
    }
}

static int read_zpk(const mxArray *s, ctrl_zpk *out, ctrl_arena *ar)
{
    const mxArray *z = fld(s, "z"), *p = fld(s, "p"), *k = fld(s, "k");
    ctrl_int ny = (ctrl_int)mxGetM(z), nu = (ctrl_int)mxGetN(z), ne = ny * nu, e, tz = 0, tp = 0;
    ctrl_int *nz, *np;
    ctrl_cplx *zc, *pc;
    if (!mxIsCell(z) || !mxIsCell(p) || mxGetM(p) != mxGetM(z) || mxGetN(p) != mxGetN(z) ||
        (ctrl_int)mxGetNumberOfElements(k) != ne)
        mexErrMsgIdAndTxt("ctrl:arg", "zpk z/p must be cells and k a matrix of the same size");
    nz = ctrl_arena_ints(ar, ne); np = ctrl_arena_ints(ar, ne);
    if (!nz || !np) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) {
        nz[e] = (ctrl_int)mxGetNumberOfElements(mxGetCell(z, e));
        np[e] = (ctrl_int)mxGetNumberOfElements(mxGetCell(p, e));
        tz += nz[e]; tp += np[e];
    }
    zc = ctrl_arena_cplx(ar, tz); pc = ctrl_arena_cplx(ar, tp);
    if (!zc || !pc) return CTRL_E_NOMEM;
    tz = 0; tp = 0;
    for (e = 0; e < ne; ++e) {
        copy_cplx(mxGetCell(z, e), zc + tz);
        copy_cplx(mxGetCell(p, e), pc + tp);
        tz += nz[e]; tp += np[e];
    }
    return ctrl_zpk_create(out, ny, nu, nz, zc, np, pc, dvals(k, "zpk gain"), scalar(fld(s, "Ts")), ar);
}

static int read_lft(const mxArray *s, ctrl_lft *out, ctrl_arena *ar)
{
    const mxArray *blk = fld(s, "blk"), *occ = fld(s, "occ");
    ctrl_int nb = (ctrl_int)mxGetNumberOfElements(blk), no = (ctrl_int)mxGetNumberOfElements(occ), b, q;
    ctrl_ss M;
    ctrl_block *occb;
    TRY(read_ss(fld(s, "M"), &M, ar));
    if (no > 0) dvals(occ, "lft occ");
    if (nb > 0 && !mxIsStruct(blk)) mexErrMsgIdAndTxt("ctrl:arg", "lft blk must be a struct array");
    occb = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(no > 0 ? no : 1) * sizeof(ctrl_block));
    if (!occb) return CTRL_E_NOMEM;
    for (q = 0; q < no; ++q) {
        const mxArray *off;
        b = (ctrl_int)mxGetDoubles(occ)[q] - 1;
        if (b < 0 || b >= nb) mexErrMsgIdAndTxt("ctrl:arg", "lft occ index out of range");
        occb[q].type = (ctrl_blktype)(int)mxGetScalar(mxGetField(blk, b, "type"));
        occb[q].id = (ctrl_int)mxGetScalar(mxGetField(blk, b, "id"));
        occb[q].ny = (ctrl_int)mxGetScalar(mxGetField(blk, b, "ny"));
        occb[q].nu = (ctrl_int)mxGetScalar(mxGetField(blk, b, "nu"));
        occb[q].value = dvals(mxGetField(blk, b, "value"), "block value");
        if ((ctrl_int)mxGetNumberOfElements(mxGetField(blk, b, "value")) != occb[q].ny * occb[q].nu)
            mexErrMsgIdAndTxt("ctrl:arg", "block value size does not match ny-by-nu");
        off = mxGetField(blk, b, "offset");
        occb[q].offset = NULL;
        if (off && mxGetNumberOfElements(off) > 0) {
            occb[q].offset = dvals(off, "block offset");
            if ((ctrl_int)mxGetNumberOfElements(off) != occb[q].ny * occb[q].nu)
                mexErrMsgIdAndTxt("ctrl:arg", "block offset size does not match ny-by-nu");
        }
    }
    /* from_H folds offsets only for tunable blocks; pass offsets as given */
    {
        ctrl_int k;
        int st;
        st = ctrl_lft_from_H(out, &M, no, occb, ar);
        if (st != CTRL_OK) return st;
        for (k = 0; k < out->nblk; ++k) {
            /* use the offsets exactly as packed by MATLAB */
            for (q = 0; q < no; ++q)
                if (occb[q].id == out->blk[k].id) {
                    if (occb[q].offset) {
                        ctrl_int n = occb[q].ny * occb[q].nu;
                        out->blk[k].offset = ctrl_arena_doubles(ar, n);
                        if (!out->blk[k].offset) return CTRL_E_NOMEM;
                        memcpy(out->blk[k].offset, occb[q].offset, (size_t)n * sizeof(double));
                    } else {
                        out->blk[k].offset = NULL;
                    }
                    break;
                }
        }
    }
    out->kind = (int)scalar(fld(s, "kind"));
    return CTRL_OK;
}

static int read_obj0(const mxArray *a, obj *o, ctrl_arena *ar);

static int read_obj(const mxArray *a, obj *o, ctrl_arena *ar)
{
    if (mxIsStruct(a) && mxGetField(a, 0, "delay"))
        mexErrMsgIdAndTxt("ctrl:unsupported", "this operation does not support time delays");
    return read_obj0(a, o, ar);
}

static int read_obj0(const mxArray *a, obj *o, ctrl_arena *ar)
{
    char cls[16];
    const mxArray *c;
    memset(o, 0, sizeof *o);
    if (!mxIsStruct(a)) {
        if (!mxIsDouble(a) || mxIsComplex(a)) mexErrMsgIdAndTxt("ctrl:arg", "unsupported argument");
        o->kind = 0;
        o->r = (ctrl_int)mxGetM(a); o->c = (ctrl_int)mxGetN(a);
        o->num = mxGetDoubles(a);
        return CTRL_OK;
    }
    c = fld(a, "cls");
    mxGetString(c, cls, sizeof cls);
    if (!strcmp(cls, "ss")) { o->kind = 1; o->s.cls = CTRL_CLS_SS; return read_ss(a, &o->s.ss, ar); }
    if (!strcmp(cls, "tf")) { o->kind = 1; o->s.cls = CTRL_CLS_TF; return read_tf(a, &o->s.tf, ar); }
    if (!strcmp(cls, "zpk")) { o->kind = 1; o->s.cls = CTRL_CLS_ZPK; return read_zpk(a, &o->s.zpk, ar); }
    if (!strcmp(cls, "genss") || !strcmp(cls, "uss") || !strcmp(cls, "tunableGain") ||
        !strcmp(cls, "AnalysisPoint") || !strcmp(cls, "ultidyn") || !strcmp(cls, "realp")) {
        o->kind = 2;                    /* lone blocks are LFT data too */
        return read_lft(a, &o->l, ar);
    }
    mexErrMsgIdAndTxt("ctrl:arg", "unknown model class '%s'", cls);
    return CTRL_E_ARG;
}

/* a model with time delays: ss/tf/zpk data (ss with internal delays: H of
 * getDelayModel) and the field delay = struct(Ti, To, Tio, tau); numeric
 * data and models without the field have no delays. */
static double *delay_vec(const mxArray *dl, const char *name, ctrl_int n, ctrl_arena *ar)
{
    const mxArray *f = mxGetField(dl, 0, name);
    double *v;
    if (!f || mxGetNumberOfElements(f) == 0) return NULL;
    if ((ctrl_int)mxGetNumberOfElements(f) != n)
        mexErrMsgIdAndTxt("ctrl:arg", "delay %s: expected %d values", name, (int)n);
    v = ctrl_arena_doubles(ar, n);
    if (v) memcpy(v, dvals(f, name), (size_t)n * sizeof(double));
    return v;
}

static int read_dsys(const mxArray *a, ctrl_dsys *d, ctrl_arena *ar)
{
    obj o;
    const mxArray *dl = mxIsStruct(a) ? mxGetField(a, 0, "delay") : NULL;
    const mxArray *tau;
    ctrl_int nint;
    TRY(read_obj0(a, &o, ar));
    if (o.kind == 2) mexErrMsgIdAndTxt("ctrl:unsupported", "genss/uss models with time delays are not supported");
    if (o.kind == 0) TRY(ctrl_sys_static(&o.s, CTRL_CLS_SS, o.r, o.c, o.num, 0.0, ar));
    ctrl_dsys_wrap(d, &o.s);
    if (!dl) return CTRL_OK;
    tau = mxGetField(dl, 0, "tau");
    nint = tau ? (ctrl_int)mxGetNumberOfElements(tau) : 0;
    if (nint > 0) {
        if (o.s.cls != CTRL_CLS_SS) mexErrMsgIdAndTxt("ctrl:arg", "internal delays need ss data");
        d->nint = nint;
        d->ny -= nint;
        d->nu -= nint;
        if (d->ny < 0 || d->nu < 0) mexErrMsgIdAndTxt("ctrl:arg", "internal delays: H too small");
        d->tau = delay_vec(dl, "tau", nint, ar);
    }
    d->Ti = delay_vec(dl, "Ti", d->nu, ar);
    d->To = delay_vec(dl, "To", d->ny, ar);
    if (o.s.cls != CTRL_CLS_SS) d->Tio = delay_vec(dl, "Tio", d->ny * d->nu, ar);
    return ctrl_dsys_check(d);
}

/* --------------------------------------------------------------- write --- */

static mxArray *dmat(ctrl_int r, ctrl_int c, const double *v)
{
    mxArray *m = mxCreateDoubleMatrix((mwSize)r, (mwSize)c, mxREAL);
    if (r * c > 0) memcpy(mxGetDoubles(m), v, (size_t)(r * c) * sizeof(double));
    return m;
}

static mxArray *cmat(ctrl_int n, const ctrl_cplx *v)
{
    ctrl_int i, anyc = 0;
    mxArray *m;
    for (i = 0; i < n; ++i) if (v[i].im != 0.0) anyc = 1;
    m = mxCreateDoubleMatrix((mwSize)n, 1, anyc ? mxCOMPLEX : mxREAL);
    if (anyc) {
        mxComplexDouble *d = mxGetComplexDoubles(m);
        for (i = 0; i < n; ++i) { d[i].real = v[i].re; d[i].imag = v[i].im; }
    } else {
        double *d = mxGetDoubles(m);
        for (i = 0; i < n; ++i) d[i] = v[i].re;
    }
    return m;
}

static mxArray *write_ss(const ctrl_ss *s)
{
    const char *f[] = {"cls", "A", "B", "C", "D", "E", "Ts"};
    mxArray *r = mxCreateStructMatrix(1, 1, 7, f);
    mxSetField(r, 0, "cls", mxCreateString("ss"));
    mxSetField(r, 0, "A", dmat(s->nx, s->nx, s->A));
    mxSetField(r, 0, "B", dmat(s->nx, s->nu, s->B));
    mxSetField(r, 0, "C", dmat(s->ny, s->nx, s->C));
    mxSetField(r, 0, "D", dmat(s->ny, s->nu, s->D));
    mxSetField(r, 0, "E", s->E ? dmat(s->nx, s->nx, s->E) : mxCreateDoubleMatrix(0, 0, mxREAL));
    mxSetField(r, 0, "Ts", mxCreateDoubleScalar(s->Ts));
    return r;
}

static mxArray *write_tf(const ctrl_tf *g)
{
    const char *f[] = {"cls", "num", "den", "Ts"};
    mxArray *r = mxCreateStructMatrix(1, 1, 4, f), *num, *den;
    ctrl_int e, ne = g->ny * g->nu;
    num = mxCreateCellMatrix((mwSize)g->ny, (mwSize)g->nu);
    den = mxCreateCellMatrix((mwSize)g->ny, (mwSize)g->nu);
    for (e = 0; e < ne; ++e) {
        mxSetCell(num, e, dmat(1, g->len[e], g->num + g->off[e]));
        mxSetCell(den, e, dmat(1, g->len[e], g->den + g->off[e]));
    }
    mxSetField(r, 0, "cls", mxCreateString("tf"));
    mxSetField(r, 0, "num", num);
    mxSetField(r, 0, "den", den);
    mxSetField(r, 0, "Ts", mxCreateDoubleScalar(g->Ts));
    return r;
}

static mxArray *write_zpk(const ctrl_zpk *h)
{
    const char *f[] = {"cls", "z", "p", "k", "Ts"};
    mxArray *r = mxCreateStructMatrix(1, 1, 5, f), *z, *p;
    ctrl_int e, ne = h->ny * h->nu;
    z = mxCreateCellMatrix((mwSize)h->ny, (mwSize)h->nu);
    p = mxCreateCellMatrix((mwSize)h->ny, (mwSize)h->nu);
    for (e = 0; e < ne; ++e) {
        mxSetCell(z, e, cmat(h->nz[e], h->z + h->zoff[e]));
        mxSetCell(p, e, cmat(h->np[e], h->p + h->poff[e]));
    }
    mxSetField(r, 0, "cls", mxCreateString("zpk"));
    mxSetField(r, 0, "z", z);
    mxSetField(r, 0, "p", p);
    mxSetField(r, 0, "k", dmat(h->ny, h->nu, h->k));
    mxSetField(r, 0, "Ts", mxCreateDoubleScalar(h->Ts));
    return r;
}

static mxArray *write_sys(const ctrl_sys *s)
{
    if (s->cls == CTRL_CLS_SS) return write_ss(&s->ss);
    if (s->cls == CTRL_CLS_TF) return write_tf(&s->tf);
    return write_zpk(&s->zpk);
}

/* inverse of read_dsys (the field delay only when d has delays) */
static mxArray *write_dsys(const ctrl_dsys *d)
{
    mxArray *r = write_sys(&d->s), *dl;
    const char *f[] = {"Ti", "To", "Tio", "tau"};
    ctrl_int k;
    double *v;
    if (!ctrl_dsys_has(d)) return r;
    dl = mxCreateStructMatrix(1, 1, 4, f);
    mxSetField(dl, 0, "Ti", mxCreateDoubleMatrix((mwSize)d->nu, 1, mxREAL));
    mxSetField(dl, 0, "To", mxCreateDoubleMatrix((mwSize)d->ny, 1, mxREAL));
    mxSetField(dl, 0, "Tio", mxCreateDoubleMatrix(d->s.cls == CTRL_CLS_SS ? 0 : (mwSize)d->ny,
                                                  d->s.cls == CTRL_CLS_SS ? 0 : (mwSize)d->nu, mxREAL));
    mxSetField(dl, 0, "tau", dmat(d->nint, 1, d->tau));
    v = mxGetDoubles(mxGetField(dl, 0, "Ti"));
    for (k = 0; k < d->nu; ++k) v[k] = d->Ti ? d->Ti[k] : 0.0;
    v = mxGetDoubles(mxGetField(dl, 0, "To"));
    for (k = 0; k < d->ny; ++k) v[k] = d->To ? d->To[k] : 0.0;
    if (d->s.cls != CTRL_CLS_SS) {
        v = mxGetDoubles(mxGetField(dl, 0, "Tio"));
        for (k = 0; k < d->ny * d->nu; ++k) v[k] = d->Tio ? d->Tio[k] : 0.0;
    }
    mxAddField(r, "delay");
    mxSetField(r, 0, "delay", dl);
    return r;
}

/* the value of an LFT with the delay blocks kept (ctrl_lft_value_delay):
 * ss data, with the field delay (tau: H = M, delay channels last) when it
 * has delays */
static mxArray *write_lft_dvalue(const ctrl_lft *g, ctrl_arena *ar)
{
    ctrl_lft v;
    ctrl_dsys d;
    ctrl_sys s;
    ctrl_int q;
    int st = ctrl_lft_value_delay(&v, g, ar);
    if (st != CTRL_OK) fail(st, "getValue");
    ctrl_sys_wrap_ss(&s, &v.M);
    ctrl_dsys_wrap(&d, &s);
    if (v.nocc > 0) {
        d.ny = v.ny;
        d.nu = v.nu;
        d.nint = v.nocc;
        d.tau = ctrl_arena_doubles(ar, v.nocc);
        if (!d.tau) fail(CTRL_E_NOMEM, "getValue");
        for (q = 0; q < v.nocc; ++q) d.tau[q] = v.blk[v.occ[q]].value[0];
    }
    return write_dsys(&d);
}

static mxArray *write_lft(const ctrl_lft *g, ctrl_arena *ar)
{
    const char *f[] = {"cls", "M", "blk", "occ", "kind", "value"};
    const char *bf[] = {"type", "id", "ny", "nu", "value", "offset"};
    mxArray *r = mxCreateStructMatrix(1, 1, 6, f), *blk, *occ;
    ctrl_int b, q;
    ctrl_ss v;
    int st, k = ctrl_lft_class(g);
    if (k == 0 && ctrl_lft_has_delay(g)) {
        mxDestroyArray(r);
        return write_lft_dvalue(g, ar);
    }
    if (k == 0) {                       /* no blocks, no class floor: ss */
        st = ctrl_lft_value(&v, g, ar);
        if (st != CTRL_OK) fail(st, "getValue");
        mxDestroyArray(r);
        return write_ss(&v);
    }
    blk = mxCreateStructMatrix(1, (mwSize)g->nblk, 6, bf);
    for (b = 0; b < g->nblk; ++b) {
        const ctrl_block *x = &g->blk[b];
        mxSetField(blk, b, "type", mxCreateDoubleScalar((double)x->type));
        mxSetField(blk, b, "id", mxCreateDoubleScalar((double)x->id));
        mxSetField(blk, b, "ny", mxCreateDoubleScalar((double)x->ny));
        mxSetField(blk, b, "nu", mxCreateDoubleScalar((double)x->nu));
        mxSetField(blk, b, "value", dmat(x->ny, x->nu, x->value));
        mxSetField(blk, b, "offset", x->offset ? dmat(x->ny, x->nu, x->offset) : mxCreateDoubleMatrix(0, 0, mxREAL));
    }
    occ = mxCreateDoubleMatrix(1, (mwSize)g->nocc, mxREAL);
    for (q = 0; q < g->nocc; ++q) mxGetDoubles(occ)[q] = (double)(g->occ[q] + 1);
    mxSetField(r, 0, "cls", mxCreateString(k == CTRL_LFT_USS ? "uss" : (k == CTRL_LFT_GENSS ? "genss" : "ss")));
    mxSetField(r, 0, "M", write_ss(&g->M));
    mxSetField(r, 0, "blk", blk);
    mxSetField(r, 0, "occ", occ);
    mxSetField(r, 0, "kind", mxCreateDoubleScalar((double)g->kind));
    if (ctrl_lft_has_delay(g)) {
        mxSetField(r, 0, "value", write_lft_dvalue(g, ar));
        return r;
    }
    st = ctrl_lft_value(&v, g, ar);
    if (st != CTRL_OK) fail(st, "getValue");
    mxSetField(r, 0, "value", write_ss(&v));
    return r;
}

/* a plain LFT (no blocks) as ss */
static mxArray *write_lft_value(const ctrl_lft *g, ctrl_arena *ar)
{
    ctrl_ss v;
    int st = ctrl_lft_value(&v, g, ar);
    if (st != CTRL_OK) fail(st, "getValue");
    return write_ss(&v);
}

/* --------------------------------------------------------------- ops ----- */

static int to_lft(ctrl_lft *out, obj *o, ctrl_arena *ar)
{
    if (o->kind == 2) { *out = o->l; return CTRL_OK; }
    if (o->kind == 0) {
        ctrl_ss s;
        TRY(ctrl_ss_static(&s, o->r, o->c, o->num, 0.0, ar));
        return ctrl_lft_from_ss(out, &s, ar);
    }
    {
        ctrl_sys s;
        TRY(ctrl_sys_convert(&s, &o->s, CTRL_CLS_SS, ar));
        return ctrl_lft_from_ss(out, &s.ss, ar);
    }
}

static int to_sys(ctrl_sys *out, obj *o, ctrl_class hint, ctrl_arena *ar)
{
    if (o->kind == 1) { *out = o->s; return CTRL_OK; }
    if (o->kind == 0) return ctrl_sys_static(out, hint, o->r, o->c, o->num, 0.0, ar);
    return CTRL_E_ARG;
}

/* any model (numeric, ss/tf/zpk, genss/uss current value) as an ss */
static int to_ss_value(ctrl_ss *out, obj *o, ctrl_arena *ar)
{
    ctrl_sys x, r;
    if (o->kind == 2) return ctrl_lft_value(out, &o->l, ar);
    TRY(to_sys(&x, o, CTRL_CLS_SS, ar));
    TRY(ctrl_sys_convert(&r, &x, CTRL_CLS_SS, ar));
    *out = r.ss;
    return CTRL_OK;
}

/* MATLAB's error for a reason reported by the discretization functions */
static void disc_error(int why, const char *cmd)
{
    switch (why) {
    case CTRL_DISC_POLE_Z0:
        mexErrMsgIdAndTxt("Control:transformation:ZOHConversion1",
                          "The \"zoh\" and \"foh\" methods cannot be used for discrete models with poles near z=0.");
        break;
    case CTRL_DISC_SISO:
        mexErrMsgIdAndTxt("Control:transformation:MatchedMethodRequiresSISOModel",
                          "The \"matched\" method of the \"%s\" command requires a SISO model.", cmd);
        break;
    case CTRL_DISC_MATCH_Z0:
        mexErrMsgIdAndTxt("Control:transformation:d2c05",
                          "The \"matched\" method of the \"d2c\" command cannot be used for models with poles or zeros at z=0.");
        break;
    case CTRL_DISC_MATCH_NEGPOLE:
        mexErrMsgIdAndTxt("Control:transformation:d2c04",
                          "The \"matched\" method of the \"d2c\" command cannot be used for models with negative real poles with odd multiplicity.");
        break;
    case CTRL_DISC_MATCH_NEGZERO:
        mexErrMsgIdAndTxt("Control:transformation:d2c10",
                          "The \"matched\" method of the \"d2c\" command cannot be used for models with negative real zeros with odd multiplicity.");
        break;
    default:
        break;
    }
}

/* c2d(sys, Ts, 4 = matched), d2c(sys, method, prewarp),
 * d2d(sys, Ts, method, prewarp); methods 0 zoh, 3 tustin, 4 matched.
 * zpk models with tustin and every matched call work on zeros and poles
 * (result zpk; the caller converts back to the input class); the others
 * on the ss realization. Returns -1000 for other calls. */
static int run_disc(const char *op, int nargs, const mxArray **args, obj *a, mxArray **res,
                    ctrl_arena *ar)
{
    int c2d = !strcmp(op, "c2d"), d2d = !strcmp(op, "d2d"), method, why = 0, st;
    double Ts = 0.0, w0;
    ctrl_sys x;
    if (!c2d && !d2d && strcmp(op, "d2c")) return -1000;
    if (c2d && (nargs < 3 || (int)scalar(args[2]) != (int)CTRL_C2D_MATCHED)) return -1000;
    if (nargs < (d2d ? 3 : 2)) mexErrMsgIdAndTxt("ctrl:arg", "%s: missing arguments", op);
    if (c2d || d2d) Ts = scalar(args[1]);
    method = (int)scalar(args[(c2d || d2d) ? 2 : 1]);
    w0 = nargs > ((c2d || d2d) ? 3 : 2) ? scalar(args[(c2d || d2d) ? 3 : 2]) : 0.0;
    if (method == (int)CTRL_C2D_MATCHED ||
        (method == (int)CTRL_C2D_TUSTIN && a->kind == 1 && a->s.cls == CTRL_CLS_ZPK)) {
        ctrl_zpk r;
        ctrl_sys z;
        TRY(to_sys(&z, a, CTRL_CLS_ZPK, ar));
        TRY(ctrl_sys_convert(&x, &z, CTRL_CLS_ZPK, ar));
        if (method == (int)CTRL_C2D_MATCHED) {
            st = c2d ? ctrl_zpk_c2d_matched(&r, &x.zpk, Ts, &why, ar)
                     : (d2d ? CTRL_E_ARG : ctrl_zpk_d2c_matched(&r, &x.zpk, &why, ar));
        } else {
            st = d2d ? ctrl_zpk_d2d_tustin(&r, &x.zpk, Ts, w0, ar)
                     : ctrl_zpk_d2c_tustin(&r, &x.zpk, w0, ar);
        }
        if (st == CTRL_E_ARG) disc_error(why, c2d ? "c2d" : "d2c");
        TRY(st);
        *res = write_zpk(&r);
        return CTRL_OK;
    }
    if (a->kind == 1 && a->s.cls != CTRL_CLS_SS && ctrl_sys_ny(&a->s) * ctrl_sys_nu(&a->s) > 1) {
        /* MIMO tf/zpk: entry by entry (SISO ss realization of each entry,
         * result in the input class), as MATLAB: the entries stay
         * independent (no shared states between them) */
        ctrl_int ny = ctrl_sys_ny(&a->s), nu = ctrl_sys_nu(&a->s), i, j;
        ctrl_sys acc, col, e, es, ed, ec, t;
        for (j = 0; j < nu; ++j) {
            for (i = 0; i < ny; ++i) {
                ctrl_ss r;
                TRY(ctrl_sys_subsys(&e, &a->s, 1, &i, 1, &j, ar));
                TRY(ctrl_sys_convert(&es, &e, CTRL_CLS_SS, ar));
                st = d2d ? ctrl_ss_d2d(&r, &es.ss, Ts, (ctrl_c2d_method)method, w0, &why, ar)
                         : ctrl_ss_d2c(&r, &es.ss, (ctrl_c2d_method)method, w0, &why, ar);
                if (st == CTRL_E_ARG) disc_error(why, op);
                TRY(st);
                ctrl_sys_wrap_ss(&ed, &r);
                TRY(ctrl_sys_convert(&ec, &ed, a->s.cls, ar));
                if (i == 0) col = ec;
                else { TRY(ctrl_sys_vertcat(&t, &col, &ec, ar)); col = t; }
            }
            if (j == 0) acc = col;
            else { TRY(ctrl_sys_horzcat(&t, &acc, &col, ar)); acc = t; }
        }
        *res = write_sys(&acc);
        return CTRL_OK;
    }
    {
        ctrl_ss s, r;
        TRY(to_ss_value(&s, a, ar));
        st = d2d ? ctrl_ss_d2d(&r, &s, Ts, (ctrl_c2d_method)method, w0, &why, ar)
                 : ctrl_ss_d2c(&r, &s, (ctrl_c2d_method)method, w0, &why, ar);
        if (st == CTRL_E_ARG) disc_error(why, op);
        if (st == CTRL_E_IMPROPER)
            mexErrMsgIdAndTxt("Control:transformation:NotSupportedImproperIZF",
                              "The \"zoh\", \"foh\", and \"impulse\" methods cannot be used for improper (non-causal) models.");
        TRY(st);
        *res = write_ss(&r);
        return CTRL_OK;
    }
}

/* stepinfo struct array (r-by-c) from si[r*c]; mode CTRL_SI_R2021B adds
 * TransientTime after RiseTime (MATLAB R2021b and later) */
static mxArray *stepinfo_struct(ctrl_int r, ctrl_int c, const ctrl_stepinfo *si, int mode)
{
    static const char *f0[8] = {"RiseTime", "SettlingTime", "SettlingMin", "SettlingMax",
                                "Overshoot", "Undershoot", "Peak", "PeakTime"};
    static const char *f1[9] = {"RiseTime", "TransientTime", "SettlingTime", "SettlingMin",
                                "SettlingMax", "Overshoot", "Undershoot", "Peak", "PeakTime"};
    int nf = mode == CTRL_SI_R2021B ? 9 : 8, q;
    const char **fn = mode == CTRL_SI_R2021B ? f1 : f0;
    mxArray *S = mxCreateStructMatrix((mwSize)r, (mwSize)c, nf, fn);
    ctrl_int k;
    for (k = 0; k < r * c; ++k) {
        double v[9];
        v[0] = si[k].rise;
        q = 1;
        if (mode == CTRL_SI_R2021B) v[q++] = si[k].trans;
        v[q++] = si[k].settle;
        v[q++] = si[k].smin;
        v[q++] = si[k].smax;
        v[q++] = si[k].overshoot;
        v[q++] = si[k].undershoot;
        v[q++] = si[k].peak;
        v[q++] = si[k].tpeak;
        for (q = 0; q < nf; ++q) mxSetField(S, (mwIndex)k, fn[q], mxCreateDoubleScalar(v[q]));
    }
    return S;
}

/* Faz0b analysis operations; returns -1000 when op is not one of them */
static int run_analysis(const char *op, int nargs, const mxArray **args, obj *a,
                        mxArray **res, ctrl_arena *ar)
{
    ctrl_ss x;
    int st;
    if (a) {
        st = run_disc(op, nargs, args, a, res, ar);
        if (st != -1000) return st;
    }
    if (!strcmp(op, "lqr")) {
        /* lqr(A, B, Q, R, N, discrete) -> {K, S, e} */
        ctrl_int n = (ctrl_int)mxGetM(args[0]), m = (ctrl_int)mxGetN(args[1]);
        double *K = ctrl_arena_doubles(ar, m * n), *S = ctrl_arena_doubles(ar, n * n);
        ctrl_cplx *e = ctrl_arena_cplx(ar, n);
        const double *N = mxGetNumberOfElements(args[4]) ? dvals(args[4], "N") : NULL;
        mxArray *c;
        if (!K || !S || !e) return CTRL_E_NOMEM;
        if ((ctrl_int)mxGetN(args[0]) != n || (ctrl_int)mxGetM(args[1]) != n ||
            (ctrl_int)mxGetM(args[2]) != n || (ctrl_int)mxGetN(args[2]) != n ||
            (ctrl_int)mxGetM(args[3]) != m || (ctrl_int)mxGetN(args[3]) != m ||
            (N && ((ctrl_int)mxGetM(args[4]) != n || (ctrl_int)mxGetN(args[4]) != m)))
            return CTRL_E_DIM;
        st = ctrl_lqr(K, S, e, n, m, dvals(args[0], "A"), dvals(args[1], "B"),
                      dvals(args[2], "Q"), dvals(args[3], "R"), N, scalar(args[5]) != 0.0, ar);
        if (st) return st;
        c = mxCreateCellMatrix(1, 3);
        mxSetCell(c, 0, dmat(m, n, K));
        mxSetCell(c, 1, dmat(n, n, S));
        mxSetCell(c, 2, cmat(n, e));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "pade")) {
        /* pade(T, N) -> {num, den} */
        ctrl_int N = (ctrl_int)scalar(args[1]);
        double *nm, *dn;
        mxArray *c;
        if (N < 0 || (double)N != scalar(args[1])) return CTRL_E_ARG;
        nm = ctrl_arena_doubles(ar, N + 1);
        dn = ctrl_arena_doubles(ar, N + 1);
        if (!nm || !dn) return CTRL_E_NOMEM;
        TRY(ctrl_pade(nm, dn, scalar(args[0]), N));
        c = mxCreateCellMatrix(1, 2);
        mxSetCell(c, 0, dmat(1, N + 1, nm));
        mxSetCell(c, 1, dmat(1, N + 1, dn));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "logm")) {
        ctrl_int n = (ctrl_int)mxGetM(args[0]);
        double *F = ctrl_arena_doubles(ar, n * n + 1);
        if (!F) return CTRL_E_NOMEM;
        if ((ctrl_int)mxGetN(args[0]) != n) return CTRL_E_DIM;
        TRY(ctrl_logm(F, n, dvals(args[0], "A"), ar));
        *res = dmat(n, n, F);
        return CTRL_OK;
    }
    if (!strcmp(op, "stepinfo_data")) {
        /* stepinfo_data(Y, t, yfinal, st, rt, disc[, yinit, mode]) -> 1-by-K
         * struct; yinit K values ([] = 0) */
        ctrl_int ns = (ctrl_int)mxGetM(args[0]), K = (ctrl_int)mxGetN(args[0]), k;
        const double *Y = dvals(args[0], "y"), *tv = dvals(args[1], "t");
        const double *yf = dvals(args[2], "yfinal"), *rt = dvals(args[4], "RiseTimeLimits");
        const double *yi = nargs >= 7 && mxGetNumberOfElements(args[6]) ? dvals(args[6], "yinit") : NULL;
        int mode = nargs >= 8 ? (int)scalar(args[7]) : CTRL_SI_PRE2021B;
        double *t = ctrl_arena_doubles(ar, ns + 1);
        ctrl_stepinfo *si = (ctrl_stepinfo *)ctrl_arena_alloc(ar, (size_t)(K + 1) * sizeof(ctrl_stepinfo));
        if (!t || !si) return CTRL_E_NOMEM;
        if ((ctrl_int)mxGetNumberOfElements(args[2]) != K || mxGetNumberOfElements(args[4]) != 2 ||
            (tv && (ctrl_int)mxGetNumberOfElements(args[1]) != ns) ||
            (yi && (ctrl_int)mxGetNumberOfElements(args[6]) != K))
            return CTRL_E_DIM;
        for (k = 0; k < ns; ++k) t[k] = tv ? tv[k] : (double)(k + 1);
        for (k = 0; k < K; ++k)
            ctrl_stepinfo_data_v(&si[k], Y + (size_t)ns * k, t, ns, yf[k], yi ? yi[k] : 0.0,
                                 scalar(args[3]), rt, scalar(args[5]) != 0.0, mode);
        *res = stepinfo_struct(1, K, si, mode & ~CTRL_SI_DATA);
        return CTRL_OK;
    }
    if (!strcmp(op, "expm")) {
        ctrl_int n = (ctrl_int)mxGetM(args[0]);
        double *F = ctrl_arena_doubles(ar, n * n);
        if (!F) return CTRL_E_NOMEM;
        if ((ctrl_int)mxGetN(args[0]) != n) return CTRL_E_DIM;
        TRY(ctrl_expm(F, n, dvals(args[0], "A"), ar));
        *res = dmat(n, n, F);
        return CTRL_OK;
    }
    if (strcmp(op, "pole") && strcmp(op, "isstable") && strcmp(op, "dcgain") &&
        strcmp(op, "ctrb") && strcmp(op, "obsv") && strcmp(op, "sigma") &&
        strcmp(op, "gram") && strcmp(op, "norm2") && strcmp(op, "c2d") &&
        strcmp(op, "evalfr") && strcmp(op, "tzero") && strcmp(op, "damp") &&
        strcmp(op, "peakgain") && strcmp(op, "explicit") && strcmp(op, "gaincross") &&
        strcmp(op, "bandwidth") && strcmp(op, "allmargin") && strcmp(op, "step") &&
        strcmp(op, "stepinfo") && strcmp(op, "stepinfo_grid") && strcmp(op, "prescale"))
        return -1000;
    if (!strcmp(op, "c2d") && a->kind == 1 && a->s.cls == CTRL_CLS_ZPK &&
        (int)scalar(args[2]) == (int)CTRL_C2D_TUSTIN) {
        /* MATLAB maps the zeros and poles of a zpk model directly */
        ctrl_zpk r;
        TRY(ctrl_zpk_c2d_tustin(&r, &a->s.zpk, scalar(args[1]),
                                nargs >= 4 ? scalar(args[3]) : 0.0, ar));
        *res = write_zpk(&r);
        return CTRL_OK;
    }
    TRY(to_ss_value(&x, a, ar));
    if (!strcmp(op, "pole")) {
        ctrl_cplx *p = ctrl_arena_cplx(ar, x.nx > 0 ? x.nx : 1);
        ctrl_int np;
        if (!p) return CTRL_E_NOMEM;
        TRY(ctrl_ss_pole(p, &np, &x, ar));
        *res = cmat(np, p);
        return CTRL_OK;
    }
    if (!strcmp(op, "prescale")) {
        /* prescale(sys, band or []) -> {scaled ss, SL, SR, Freqs, RelAcc} */
        ctrl_ss r;
        ctrl_int n = x.nx, nw = 0;
        double *SL = ctrl_arena_doubles(ar, n + 1), *SR = ctrl_arena_doubles(ar, n + 1);
        double *w = ctrl_arena_doubles(ar, 64), *ra = ctrl_arena_doubles(ar, 64), band[2];
        const double *bp = NULL;
        mxArray *c;
        if (!SL || !SR || !w || !ra) return CTRL_E_NOMEM;
        if (nargs >= 2 && mxGetNumberOfElements(args[1]) > 0) {
            if (mxGetNumberOfElements(args[1]) != 2) return CTRL_E_DIM;
            band[0] = dvals(args[1], "band")[0];
            band[1] = dvals(args[1], "band")[1];
            bp = band;
        }
        TRY(ctrl_ss_prescale(&r, SL, SR, &x, bp, ar));
        if (n > 1)              /* MATLAB reports no frequencies for n <= 1 */
            TRY(ctrl_ss_prescale_freqs(w, &nw, 64, &x, bp, ar));
        TRY(ctrl_ss_relacc(ra, &r, nw, w, ar));
        c = mxCreateCellMatrix(1, 5);
        mxSetCell(c, 0, write_ss(&r));
        mxSetCell(c, 1, dmat(n, 1, SL));
        mxSetCell(c, 2, dmat(n, 1, SR));
        mxSetCell(c, 3, dmat(nw, 1, w));
        mxSetCell(c, 4, dmat(nw, 1, ra));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "explicit")) {
        /* ss(sys, 'explicit'): explicit model of a descriptor model */
        ctrl_ss xe;
        st = ctrl_ss_explicit(&xe, &x, ar);
        if (st == CTRL_E_IMPROPER)
            mexErrMsgIdAndTxt("Control:ltiobject:ssExplicit",
                              "Cannot compute an explicit realization because the model is improper.");
        TRY(st);
        *res = write_ss(&xe);
        return CTRL_OK;
    }
    if (!strcmp(op, "isstable")) {
        int stable;
        TRY(ctrl_ss_isstable(&stable, &x, ar));
        *res = mxCreateLogicalScalar((mxLogical)(stable ? 1 : 0));
        return CTRL_OK;
    }
    if (!strcmp(op, "dcgain")) {
        double *G = ctrl_arena_doubles(ar, x.ny * x.nu > 0 ? x.ny * x.nu : 1);
        if (!G) return CTRL_E_NOMEM;
        TRY(ctrl_ss_dcgain(G, &x, ar));
        *res = dmat(x.ny, x.nu, G);
        return CTRL_OK;
    }
    if ((!strcmp(op, "ctrb") || !strcmp(op, "obsv") || !strcmp(op, "gram")) && x.E) {
        /* singular E: the explicit model after elimination (MATLAB size) */
        ctrl_ss xe;
        TRY(ctrl_ss_explicit(&xe, &x, ar));
        x = xe;
    }
    if (!strcmp(op, "ctrb") || !strcmp(op, "obsv")) {
        /* MATLAB: n-by-(m*max(n,1)) and (p*max(n,1))-by-n */
        int c = op[0] == 'c';
        ctrl_int n1 = x.nx > 0 ? x.nx : 1;
        ctrl_int r = c ? x.nx : n1 * x.ny, k = c ? n1 * x.nu : x.nx;
        double *M = ctrl_arena_doubles(ar, r * k > 0 ? r * k : 1);
        if (!M) return CTRL_E_NOMEM;
        TRY(c ? ctrl_ss_ctrb(M, &x, ar) : ctrl_ss_obsv(M, &x, ar));
        *res = dmat(r, k, M);
        return CTRL_OK;
    }
    if (!strcmp(op, "sigma")) {
        /* sigma(sys, w, type) -> min(ny,nu)-by-nw */
        ctrl_int nw = (ctrl_int)mxGetNumberOfElements(args[1]);
        ctrl_int ns = x.ny < x.nu ? x.ny : x.nu;
        int type = nargs >= 3 ? (int)scalar(args[2]) : 0;
        double *sv = ctrl_arena_doubles(ar, ns * nw > 0 ? ns * nw : 1);
        if (!sv) return CTRL_E_NOMEM;
        TRY(ctrl_ss_sigma(sv, &x, nw, nw ? dvals(args[1], "frequency vector") : NULL, type, ar));
        *res = dmat(ns, nw, sv);
        return CTRL_OK;
    }
    if (!strcmp(op, "evalfr")) {
        /* evalfr(sys, s) with complex s */
        ctrl_cplx z, *H = ctrl_arena_cplx(ar, x.ny * x.nu > 0 ? x.ny * x.nu : 1);
        mxArray *m;
        ctrl_int i;
        if (!H) return CTRL_E_NOMEM;
        /* the point as two real scalars (re, im) */
        if (nargs < 3) mexErrMsgIdAndTxt("ctrl:arg", "evalfr: usage evalfr(sys, re, im)");
        z.re = scalar(args[1]);
        z.im = scalar(args[2]);
        st = ctrl_ss_evalfr(H, &x, z, ar);
        if (st && st != CTRL_E_SINGULAR) return st;
        m = mxCreateDoubleMatrix((mwSize)x.ny, (mwSize)x.nu, mxCOMPLEX);
        for (i = 0; i < x.ny * x.nu; ++i) {
            mxGetComplexDoubles(m)[i].real = H[i].re;
            mxGetComplexDoubles(m)[i].imag = H[i].im;
        }
        *res = m;
        return CTRL_OK;
    }
    if (!strcmp(op, "gram")) {
        /* gram(sys, type) with type one of 'c' 'o' 'C' (cf) 'O' (of) */
        char t[4];
        double *W = ctrl_arena_doubles(ar, x.nx * x.nx > 0 ? x.nx * x.nx : 1);
        if (!W) return CTRL_E_NOMEM;
        mxGetString(args[1], t, sizeof t);
        TRY(ctrl_ss_gram(W, &x, t[0], ar));
        *res = dmat(x.nx, x.nx, W);
        return CTRL_OK;
    }
    if (!strcmp(op, "norm2")) {
        double v;
        st = ctrl_ss_norm2(&v, &x, ar);
        if (st == CTRL_E_IMPROPER)
            mexErrMsgIdAndTxt("Control:analysis:norm3",
                              "The \"norm\" command cannot compute the H2 norm of improper discrete-time models.");
        TRY(st);
        *res = mxCreateDoubleScalar(v);
        return CTRL_OK;
    }
    if (!strcmp(op, "tzero")) {
        /* tzero(sys) -> {z, nrank} */
        ctrl_cplx *z = ctrl_arena_cplx(ar, x.nx > 0 ? x.nx : 1);
        ctrl_int nz, nr;
        mxArray *c;
        if (!z) return CTRL_E_NOMEM;
        TRY(ctrl_ss_tzero(z, &nz, &nr, &x, ar));
        c = mxCreateCellMatrix(1, 2);
        mxSetCell(c, 0, cmat(nz, z));
        mxSetCell(c, 1, mxCreateDoubleScalar((double)nr));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "damp")) {
        /* damp(sys) -> {wn, zeta, p} */
        ctrl_int k = x.nx > 0 ? x.nx : 1, np;
        double *wn = ctrl_arena_doubles(ar, k), *ze = ctrl_arena_doubles(ar, k);
        ctrl_cplx *pl = ctrl_arena_cplx(ar, k);
        mxArray *c;
        if (!wn || !ze || !pl) return CTRL_E_NOMEM;
        TRY(ctrl_ss_damp(wn, ze, pl, &np, &x, ar));
        c = mxCreateCellMatrix(1, 3);
        mxSetCell(c, 0, dmat(np, 1, wn));
        mxSetCell(c, 1, dmat(np, 1, ze));
        mxSetCell(c, 2, cmat(np, pl));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "gaincross")) {
        /* getGainCrossover(sys, g) -> column vector; with a nonzero third
         * argument every singular value: {wc, k} (k: 1-based index) */
        ctrl_int nc, cap = 2 * x.nx + x.ny + x.nu + 1, i;
        double *wc = ctrl_arena_doubles(ar, cap);
        if (!wc) return CTRL_E_NOMEM;
        if (nargs >= 3 && scalar(args[2]) != 0.0) {
            ctrl_int *ks = (ctrl_int *)ctrl_arena_alloc(ar, (size_t)cap * sizeof(ctrl_int));
            double *kd = ctrl_arena_doubles(ar, cap);
            mxArray *c;
            if (!ks || !kd) return CTRL_E_NOMEM;
            TRY(ctrl_ss_gaincross_all(wc, ks, &nc, &x, scalar(args[1]), ar));
            for (i = 0; i < nc; ++i) kd[i] = (double)ks[i];
            c = mxCreateCellMatrix(1, 2);
            mxSetCell(c, 0, dmat(nc, 1, wc));
            mxSetCell(c, 1, dmat(nc, 1, kd));
            *res = c;
            return CTRL_OK;
        }
        TRY(ctrl_ss_gaincross(wc, &nc, &x, scalar(args[1]), ar));
        *res = dmat(nc, 1, wc);
        return CTRL_OK;
    }
    if (!strcmp(op, "bandwidth")) {
        double fb;
        if (x.ny != 1 || x.nu != 1)
            mexErrMsgIdAndTxt("Control:general:FirstArgSISOModel",
                              "The first input argument of the \"bandwidth\" command must be a SISO model.");
        TRY(ctrl_ss_bandwidth(&fb, &x, nargs >= 2 ? scalar(args[1]) : -3.0, ar));
        *res = mxCreateDoubleScalar(fb);
        return CTRL_OK;
    }
    if (!strcmp(op, "allmargin")) {
        /* ny-by-1 struct array (loop-at-a-time margins for MIMO models) */
        static const char *fn[7] = {"GainMargin", "GMFrequency", "PhaseMargin", "PMFrequency",
                                    "DelayMargin", "DMFrequency", "Stable"};
        ctrl_int k;
        mxArray *S;
        if (x.ny != x.nu)
            mexErrMsgIdAndTxt("Control:analysis:allmargin1",
                              "ALLMARGIN requires a nonempty linear model with as many inputs as outputs.");
        S = mxCreateStructMatrix((mwSize)x.ny, 1, 7, fn);
        for (k = 0; k < x.ny; ++k) {
            ctrl_margins mg;
            size_t mk = ctrl_arena_mark(ar);
            st = ctrl_ss_allmargin(&mg, &x, k, ar);
            if (st) { mxDestroyArray(S); return st; }
            mxSetField(S, (mwIndex)k, "GainMargin", dmat(1, mg.ngm, mg.gm));
            mxSetField(S, (mwIndex)k, "GMFrequency", dmat(1, mg.ngm, mg.wgm));
            mxSetField(S, (mwIndex)k, "PhaseMargin", dmat(1, mg.npm, mg.pm));
            mxSetField(S, (mwIndex)k, "PMFrequency", dmat(1, mg.npm, mg.wpm));
            mxSetField(S, (mwIndex)k, "DelayMargin", dmat(1, mg.ndm, mg.dm));
            mxSetField(S, (mwIndex)k, "DMFrequency", dmat(1, mg.ndm, mg.wdm));
            mxSetField(S, (mwIndex)k, "Stable", mxCreateLogicalScalar((mxLogical)(mg.stable ? 1 : 0)));
            ctrl_arena_release(ar, mk);
        }
        *res = S;
        return CTRL_OK;
    }
    if (!strcmp(op, "step")) {
        /* step(sys, mode, wantx[, U, dU, Td, x0]) -> {y, t, x}; U, dU, x0
         * empty: defaults (0, 1, steady state for U) */
        ctrl_int nt, ninfo, nx = 0, k;
        double dt = 0.0, Ts = x.Ts > 0.0 ? x.Ts : 1.0, *y, *xs = NULL, *t, Td = 0.0;
        const double *U = NULL, *dU = NULL, *x0 = NULL;
        size_t nm = nargs >= 2 ? mxGetNumberOfElements(args[1]) : 0;
        int wantx = nargs >= 3 && scalar(args[2]) != 0.0, cfg = nargs >= 4;
        mwSize dims[3];
        mxArray *c, *Y, *X;
        if (cfg) {
            if (!mxIsEmpty(args[3])) {
                if (mxGetNumberOfElements(args[3]) != (size_t)x.nu)
                    mexErrMsgIdAndTxt("ctrl:arg", "step: Bias must have one value per input");
                U = dvals(args[3], "Bias");
            }
            if (nargs >= 5 && !mxIsEmpty(args[4])) {
                if (mxGetNumberOfElements(args[4]) != (size_t)x.nu)
                    mexErrMsgIdAndTxt("ctrl:arg", "step: Amplitude must have one value per input");
                dU = dvals(args[4], "Amplitude");
            }
            if (nargs >= 6 && !mxIsEmpty(args[5])) Td = scalar(args[5]);
            if (!(Td >= 0.0) || mxIsInf(Td))
                mexErrMsgIdAndTxt("ctrl:arg", "step: Delay must be a nonnegative finite scalar");
            if (nargs >= 7 && !mxIsEmpty(args[6])) x0 = dvals(args[6], "InitialState");
        }
        if (nm <= 1) {
            TRY(ctrl_ss_stepgrid(&dt, &nt, &ninfo, &x, nm ? scalar(args[1]) : 0.0, ar));
            /* automatic horizon: also the delay of the step (provisional) */
            if (!nm && Td > 0.0 && dt > 0.0) nt += (ctrl_int)ceil(Td / dt - 1e-9);
        } else {
            const double *tv = dvals(args[1], "t");
            dt = tv[1] - tv[0];
            nt = (ctrl_int)nm;
            if (tv[0] != 0.0)
                mexErrMsgIdAndTxt("ctrl:unsupported", "step: the time vector must start at 0");
            for (k = 1; k < nt; ++k)
                if (!(fabs(tv[k] - tv[k - 1] - dt) <= 1e-6 * fabs(dt)) || !(dt > 0.0))
                    mexErrMsgIdAndTxt("ctrl:arg",
                                      "The time vector must be real, finite, and must contain monotonically increasing and evenly spaced time samples.");
            if (x.Ts != 0.0 && fabs(dt - Ts) > 1e-4 * Ts)
                mexErrMsgIdAndTxt("ctrl:arg",
                                  "For discrete-time models, the time vector must contain multiples of the sample time.");
        }
        TRY(ctrl_ss_step_nx(&nx, &x, ar));
        if (x0 && (mxGetNumberOfElements(args[6]) != (size_t)x.nx || nx != x.nx))
            mexErrMsgIdAndTxt("ctrl:arg", nx != x.nx ?
                              "step: InitialState needs a model whose state is explicit (E invertible)" :
                              "step: InitialState must have one value per state");
        y = ctrl_arena_doubles(ar, nt * x.ny * x.nu + 1);
        t = ctrl_arena_doubles(ar, nt + 1);
        if (wantx) xs = ctrl_arena_doubles(ar, nt * nx * x.nu + 1);
        if (!y || !t || (wantx && !xs)) return CTRL_E_NOMEM;
        if (cfg && (U || dU || Td > 0.0 || x0))
            TRY(ctrl_ss_step_cfg(y, xs, &x, dt, nt, U, dU, Td, x0, ar));
        else
            TRY(ctrl_ss_step(y, xs, &x, dt, nt, ar));
        if (nm > 1) memcpy(t, dvals(args[1], "t"), (size_t)nt * sizeof(double));
        else for (k = 0; k < nt; ++k) t[k] = (double)k * dt;
        dims[0] = (mwSize)nt; dims[1] = (mwSize)x.ny; dims[2] = (mwSize)x.nu;
        Y = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
        if (nt * x.ny * x.nu > 0) memcpy(mxGetDoubles(Y), y, (size_t)(nt * x.ny * x.nu) * sizeof(double));
        c = mxCreateCellMatrix(1, 3);
        mxSetCell(c, 0, Y);
        mxSetCell(c, 1, dmat(nt, 1, t));
        if (wantx) {
            dims[1] = (mwSize)nx;
            X = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
            if (nt * nx * x.nu > 0) memcpy(mxGetDoubles(X), xs, (size_t)(nt * nx * x.nu) * sizeof(double));
            mxSetCell(c, 2, X);
        }
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "stepinfo") || !strcmp(op, "stepinfo_grid")) {
        /* stepinfo(sys, st, rt[, mode]) -> ny-by-nu struct: of the exact
         * response; stepinfo_grid: on MATLAB's time grid; mode CTRL_SI_* */
        double rt[2] = {0.1, 0.9};
        int mode = nargs >= 4 ? (int)scalar(args[3]) : CTRL_SI_PRE2021B;
        ctrl_stepinfo *si = (ctrl_stepinfo *)ctrl_arena_alloc(ar, (size_t)(x.ny * x.nu + 1) * sizeof(ctrl_stepinfo));
        if (!si) return CTRL_E_NOMEM;
        if (nargs >= 3 && mxGetNumberOfElements(args[2]) == 2) {
            rt[0] = dvals(args[2], "rt")[0];
            rt[1] = dvals(args[2], "rt")[1];
        }
        if (op[8] == '_')
            TRY(ctrl_ss_stepinfo_grid_v(si, &x, nargs >= 2 ? scalar(args[1]) : 0.02, rt, mode, ar));
        else
            TRY(ctrl_ss_stepinfo_v(si, &x, nargs >= 2 ? scalar(args[1]) : 0.02, rt, mode, ar));
        *res = stepinfo_struct(x.ny, x.nu, si, mode);
        return CTRL_OK;
    }
    if (!strcmp(op, "peakgain")) {
        /* peakgain(sys, tol, band) -> {gpeak, fpeak}; band [] = all */
        double g, f, band[2];
        const double *bp = NULL;
        mxArray *c;
        if (nargs >= 3 && mxGetNumberOfElements(args[2]) == 2) {
            band[0] = dvals(args[2], "band")[0];
            band[1] = dvals(args[2], "band")[1];
            bp = band;
        }
        TRY(ctrl_ss_peakgain(&g, &f, &x, nargs >= 2 ? scalar(args[1]) : 0.01, bp, ar));
        c = mxCreateCellMatrix(1, 2);
        mxSetCell(c, 0, mxCreateDoubleScalar(g));
        mxSetCell(c, 1, mxCreateDoubleScalar(f));
        *res = c;
        return CTRL_OK;
    }
    {
        /* c2d(sys, Ts, method, prewarp) -> ss */
        ctrl_ss r;
        st = ctrl_ss_c2d(&r, &x, scalar(args[1]), (ctrl_c2d_method)(int)scalar(args[2]),
                         nargs >= 4 ? scalar(args[3]) : 0.0, ar);
        if (st == CTRL_E_IMPROPER)
            mexErrMsgIdAndTxt("Control:transformation:NotSupportedImproperIZF",
                              "The \"zoh\", \"foh\", and \"impulse\" methods cannot be used for improper (non-causal) models.");
        TRY(st);
        *res = write_ss(&r);
        return CTRL_OK;
    }
}

static ctrl_int *idx_list(const mxArray *a, ctrl_int *n, int one_based, ctrl_arena *ar)
{
    ctrl_int i, m = (ctrl_int)mxGetNumberOfElements(a);
    ctrl_int *v = ctrl_arena_ints(ar, m);
    const double *d = dvals(a, "index list");
    if (!v) return NULL;
    for (i = 0; i < m; ++i) {
        if (d[i] != (double)(ctrl_int)d[i]) mexErrMsgIdAndTxt("ctrl:arg", "index lists must be integers");
        v[i] = (ctrl_int)d[i] - (one_based ? 1 : 0);
    }
    *n = m;
    return v;
}

/* returns status; *res receives the MATLAB result */
/* n-by-3 signal list [kind blockid ch] -> ctrl_sig (block id -> index) */
static ctrl_sig *sig_list(const mxArray *m, const ctrl_lft *g, ctrl_int *n, ctrl_arena *ar)
{
    ctrl_int i, k, rows = (ctrl_int)mxGetM(m);
    const double *v;
    ctrl_sig *s;
    if (mxGetNumberOfElements(m) == 0) rows = 0;
    else if (mxGetN(m) != 3) mexErrMsgIdAndTxt("ctrl:arg", "signal lists must be n-by-3");
    s = (ctrl_sig *)ctrl_arena_alloc(ar, (size_t)(rows > 0 ? rows : 1) * sizeof(ctrl_sig));
    if (!s) return NULL;
    v = rows ? dvals(m, "signal list") : NULL;
    for (i = 0; i < rows; ++i) {
        s[i].kind = (int)v[i];
        s[i].ch = (ctrl_int)v[i + 2 * rows] - 1;
        s[i].blk = -1;
        if (s[i].kind != CTRL_SIG_EXT) {
            for (k = 0; k < g->nblk; ++k)
                if (g->blk[k].id == (ctrl_int)v[i + rows]) s[i].blk = k;
            if (s[i].blk < 0) mexErrMsgIdAndTxt("ctrl:arg", "signal list: no block with id %d", (int)v[i + rows]);
        }
    }
    *n = rows;
    return s;
}

/* ------------------------------------------------------------- robust --- */

/* 1-by-k-by-nw (nd3 = 0: 1-by-k) real / complex arrays */
static mxArray *dnd(ctrl_int r, ctrl_int c, ctrl_int nw, int nd3, const double *v)
{
    mwSize dims[3];
    mxArray *m;
    dims[0] = (mwSize)r; dims[1] = (mwSize)c; dims[2] = (mwSize)nw;
    m = mxCreateNumericArray(nd3 ? 3 : 2, dims, mxDOUBLE_CLASS, mxREAL);
    if (r * c * nw > 0) memcpy(mxGetDoubles(m), v, (size_t)(r * c * nw) * sizeof(double));
    return m;
}

static mxArray *cnd(ctrl_int r, ctrl_int c, ctrl_int nw, int nd3, const ctrl_cplx *v)
{
    mwSize dims[3];
    mxArray *m;
    ctrl_int i, n = r * c * nw;
    int anyc = 0;
    dims[0] = (mwSize)r; dims[1] = (mwSize)c; dims[2] = (mwSize)nw;
    for (i = 0; i < n; ++i) if (v[i].im != 0.0) anyc = 1;
    m = mxCreateNumericArray(nd3 ? 3 : 2, dims, mxDOUBLE_CLASS, anyc ? mxCOMPLEX : mxREAL);
    if (anyc) {
        mxComplexDouble *d = mxGetComplexDoubles(m);
        for (i = 0; i < n; ++i) { d[i].real = v[i].re; d[i].imag = v[i].im; }
    } else {
        double *d = mxGetDoubles(m);
        for (i = 0; i < n; ++i) d[i] = v[i].re;
    }
    return m;
}

static int read_blk(ctrl_mublk *b, const mxArray *a, ctrl_arena *ar)
{
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetN(a) != 2 || mxGetM(a) < 1)
        mexErrMsgIdAndTxt("ctrl:arg", "block structure must be a real n-by-2 matrix");
    return ctrl_mublk_init(b, mxGetDoubles(a), (ctrl_int)mxGetM(a), ar);
}

/* number of pages of a 1-by-k-by-N / k-by-l-by-N array */
static ctrl_int pages(const mxArray *a)
{
    mwSize nd = mxGetNumberOfDimensions(a);
    const mwSize *d = mxGetDimensions(a);
    return nd >= 3 ? (ctrl_int)d[2] : 1;
}

/*
 *   mussv(H, blk, opt) -> {bnds, dvec, gvec, pvec, sens}
 *       H nr-by-nc[-by-N] (real or complex); outputs 1-by-k[-by-N]
 *       opt: 'f' fast upper bound (real blocks; complex: default),
 *       'U' cheap lower bound (no restarts)
 *   mussvextract(blk, bnds, dvec, gvec, pvec) -> {VDelta, DL, DR, GL, GM,
 *       GR, Dr, Dc, Grc, Gcr} (k-by-l[-by-N])
 */
/* n-by-1 MATLAB struct array of disk margins */
/* the margin's LowerBound could not be certified over every frequency
 * (ctrl extension: MATLAB has no such check; the value then holds at the
 * computed frequency points only, as in MATLAB) */
static void warn_uncert(const char *fn)
{
    mexWarnMsgIdAndTxt("ctrl:robust:notCertified",
                       "%s: LowerBound is not certified over all frequencies; "
                       "it holds at the computed frequency points only.", fn);
}

/* DM / MM / MMIO structs; wp (NULL: R2019b fields only): the
 * WorstPerturbation field of each element (R2020a) */
static mxArray *diskm_struct(const ctrl_diskm *d, ctrl_int n, mxArray **wp)
{
    const char *f[] = {"GainMargin", "PhaseMargin", "DiskMargin", "LowerBound", "UpperBound",
                       "Frequency", "WorstPerturbation"};
    mxArray *r = mxCreateStructMatrix((mwSize)n, 1, wp ? 7 : 6, f);
    ctrl_int i;
    for (i = 0; i < n; ++i) {
        if (wp) mxSetField(r, (mwIndex)i, "WorstPerturbation", wp[i]);
        mxSetField(r, (mwIndex)i, "GainMargin", dmat(1, 2, d[i].GainMargin));
        mxSetField(r, (mwIndex)i, "PhaseMargin", dmat(1, 2, d[i].PhaseMargin));
        mxSetField(r, (mwIndex)i, "DiskMargin", mxCreateDoubleScalar(d[i].DiskMargin));
        mxSetField(r, (mwIndex)i, "LowerBound", mxCreateDoubleScalar(d[i].LowerBound));
        mxSetField(r, (mwIndex)i, "UpperBound", mxCreateDoubleScalar(d[i].UpperBound));
        mxSetField(r, (mwIndex)i, "Frequency", mxCreateDoubleScalar(d[i].Frequency));
    }
    return r;
}

/* explicit ss of a plain operand; a numeric operand gets sample time Ts */
static int plain_ss(ctrl_ss *out, const mxArray *a, double Ts, ctrl_arena *ar)
{
    obj o;
    TRY(read_obj(a, &o, ar));
    if (o.kind == 2) mexErrMsgIdAndTxt("ctrl:arg", "a genss/uss model is not supported here");
    if (o.kind == 0) return ctrl_ss_static(out, o.r, o.c, o.num, Ts, ar);
    return to_ss_value(out, &o, ar);
}

static int run_robust(const char *op, int nargs, const mxArray **args, mxArray **res,
                      ctrl_arena *ar)
{
    ctrl_mublk b;
    ctrl_int nw, i;
    int nd3;
    if (!strcmp(op, "mussv")) {
        const mxArray *H = args[0];
        unsigned opt = 0;
        char obuf[64];
        double *bn, *dv, *gv, *sv;
        ctrl_cplx *pv, *M;
        mxArray *c;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "mussv: missing arguments");
        TRY(read_blk(&b, args[1], ar));
        if (nargs >= 3 && mxIsChar(args[2]) && !mxGetString(args[2], obuf, sizeof obuf)) {
            if (strchr(obuf, 'f')) opt |= CTRL_MU_OPT_FAST;
            if (strchr(obuf, 'U')) opt |= CTRL_MU_OPT_UPPER;
        }
        if (!mxIsDouble(H) || mxIsSparse(H) || mxGetNumberOfDimensions(H) > 3)
            mexErrMsgIdAndTxt("ctrl:arg", "mussv: the matrix must be a full double array");
        nw = pages(H);
        nd3 = mxGetNumberOfDimensions(H) >= 3;
        if ((ctrl_int)mxGetM(H) != b.nr || (ctrl_int)(mxGetDimensions(H)[1]) != b.nc)
            return CTRL_E_DIM;
        M = ctrl_arena_cplx(ar, b.nr * b.nc * nw + 1);
        bn = ctrl_arena_doubles(ar, 2 * nw + 1);
        dv = ctrl_arena_doubles(ar, b.nd * nw + 1);
        gv = ctrl_arena_doubles(ar, b.ng * nw + 1);
        sv = ctrl_arena_doubles(ar, b.nblk * nw + 1);
        pv = ctrl_arena_cplx(ar, b.np * nw + 1);
        if (!M || !bn || !dv || !gv || !sv || !pv) return CTRL_E_NOMEM;
        copy_cplx(H, M);
        TRY(ctrl_mussv_pages(bn, dv, gv, pv, sv, M, nw, &b, opt, ar));
        c = mxCreateCellMatrix(1, 5);
        mxSetCell(c, 0, dnd(1, 2, nw, nd3, bn));
        mxSetCell(c, 1, dnd(1, b.nd, nw, nd3, dv));
        mxSetCell(c, 2, dnd(1, b.ng, nw, nd3, gv));
        mxSetCell(c, 3, cnd(1, b.np, nw, nd3, pv));
        mxSetCell(c, 4, dnd(1, b.nblk, nw, nd3, sv));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "mupeak")) {
        /* mupeak(sys, blk) -> {[ub lb], Frequency, cert}: peak over all
         * frequencies of mu(sys(jw)) (ctrl extension of mussv) */
        ctrl_ss G;
        ctrl_mupeak pk;
        mxArray *c;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "mupeak: missing arguments");
        TRY(read_blk(&b, args[1], ar));
        TRY(plain_ss(&G, args[0], 0.0, ar));
        if (G.ny != b.nr || G.nu != b.nc)
            mexErrMsgIdAndTxt("Robust:analysis:Mussvcalc2IncomBlk",
                              "The dimensions of matrix are incompatible with the BLK dimensions.");
        TRY(ctrl_mussv_peak(&pk, NULL, &G, &b, ar));
        c = mxCreateCellMatrix(1, 3);
        mxSetCell(c, 0, dmat(1, 2, pk.bnds));
        mxSetCell(c, 1, mxCreateDoubleScalar(pk.Frequency));
        mxSetCell(c, 2, mxCreateLogicalScalar(pk.cert != 0));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "mussvextract")) {
        const mxArray *Bn, *Dv, *Gv, *Pv;
        ctrl_int nr, nc, k;
        ctrl_cplx *pv, *VD;
        double *outs[9], *bn, *dv, *gv;
        ctrl_int rr[9], cc[9];
        mxArray *c;
        if (nargs < 5) mexErrMsgIdAndTxt("ctrl:arg", "mussvextract: missing arguments");
        TRY(read_blk(&b, args[0], ar));
        Bn = args[1]; Dv = args[2]; Gv = args[3]; Pv = args[4];
        nw = pages(Bn);
        nd3 = mxGetNumberOfDimensions(Bn) >= 3;
        if ((ctrl_int)mxGetNumberOfElements(Bn) != 2 * nw ||
            (ctrl_int)mxGetNumberOfElements(Dv) != b.nd * nw ||
            (ctrl_int)mxGetNumberOfElements(Gv) != b.ng * nw ||
            (ctrl_int)mxGetNumberOfElements(Pv) != b.np * nw)
            return CTRL_E_DIM;
        bn = dvals(Bn, "bnds");
        dv = dvals(Dv, "dvec");
        gv = b.ng ? dvals(Gv, "gvec") : NULL;
        pv = ctrl_arena_cplx(ar, b.np * nw + 1);
        if (!pv) return CTRL_E_NOMEM;
        copy_cplx(Pv, pv);
        nr = b.nr;
        nc = b.nc;
        rr[0] = nr; cc[0] = nr;   /* DL  */
        rr[1] = nc; cc[1] = nc;   /* DR  */
        rr[2] = nr; cc[2] = nr;   /* GL  */
        rr[3] = nr; cc[3] = nc;   /* GM  */
        rr[4] = nc; cc[4] = nc;   /* GR  */
        rr[5] = nr; cc[5] = nr;   /* Dr  */
        rr[6] = nc; cc[6] = nc;   /* Dc  */
        rr[7] = nr; cc[7] = nc;   /* Grc */
        rr[8] = nc; cc[8] = nr;   /* Gcr */
        VD = ctrl_arena_cplx(ar, nc * nr * nw + 1);
        if (!VD) return CTRL_E_NOMEM;
        for (k = 0; k < 9; ++k) {
            outs[k] = ctrl_arena_doubles(ar, rr[k] * cc[k] * nw + 1);
            if (!outs[k]) return CTRL_E_NOMEM;
        }
        for (i = 0; i < nw; ++i) {
            double *o[9];
            for (k = 0; k < 9; ++k) o[k] = outs[k] + i * rr[k] * cc[k];
            TRY(ctrl_mussvextract(VD + i * nc * nr, o[0], o[1], o[2], o[3], o[4], o[5], o[6],
                                  o[7], o[8], &b, bn[2 * i], dv + i * b.nd,
                                  gv ? gv + i * b.ng : NULL, pv + i * b.np));
        }
        c = mxCreateCellMatrix(1, 10);
        mxSetCell(c, 0, cnd(nc, nr, nw, nd3, VD));
        for (k = 0; k < 9; ++k) mxSetCell(c, 1 + k, dnd(rr[k], cc[k], nw, nd3, outs[k]));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "rsinterp")) {
        /* rsinterp(d, w0, Ts) -> robstab's worst-case ultidyn value (ss
         * data) with value d (ny-by-nu complex) at w0 */
        ctrl_int ny, nu, k, n;
        ctrl_cplx *d;
        ctrl_ss F;
        if (nargs < 3 || !mxIsDouble(args[0])) mexErrMsgIdAndTxt("ctrl:arg", "rsinterp: usage rsinterp(d, w0, Ts)");
        ny = (ctrl_int)mxGetM(args[0]);
        nu = (ctrl_int)mxGetN(args[0]);
        n = ny * nu;
        d = ctrl_arena_cplx(ar, n + 1);
        if (!d) return CTRL_E_NOMEM;
        for (k = 0; k < n; ++k) {
            if (mxIsComplex(args[0])) {
                d[k].re = mxGetComplexDoubles(args[0])[k].real;
                d[k].im = mxGetComplexDoubles(args[0])[k].imag;
            } else {
                d[k].re = mxGetDoubles(args[0])[k];
                d[k].im = 0.0;
            }
        }
        TRY(ctrl_robstab_interp(&F, d, ny, nu, scalar(args[1]), scalar(args[2]), ar));
        *res = write_ss(&F);
        return CTRL_OK;
    }
    if (!strcmp(op, "diskmwp")) {
        /* diskmwp(d, w0, sigma, Ts) -> WorstPerturbation (ss data) for
         * the disk perturbations d (complex n-vector) at w0 */
        ctrl_int n, k;
        ctrl_cplx *d;
        ctrl_ss F;
        if (nargs < 4) mexErrMsgIdAndTxt("ctrl:arg", "diskmwp: usage diskmwp(d, w0, sigma, Ts)");
        n = (ctrl_int)mxGetNumberOfElements(args[0]);
        d = ctrl_arena_cplx(ar, n + 1);
        if (!d) return CTRL_E_NOMEM;
        if (!mxIsDouble(args[0])) mexErrMsgIdAndTxt("ctrl:arg", "diskmwp: d must be double");
        if (mxIsComplex(args[0])) {
            for (k = 0; k < n; ++k) {
                d[k].re = mxGetComplexDoubles(args[0])[k].real;
                d[k].im = mxGetComplexDoubles(args[0])[k].imag;
            }
        } else {
            for (k = 0; k < n; ++k) d[k].re = mxGetDoubles(args[0])[k];
        }
        TRY(ctrl_diskm_wp(&F, d, n, scalar(args[1]), scalar(args[2]), scalar(args[3]), ar));
        *res = write_ss(&F);
        return CTRL_OK;
    }
    if (!strcmp(op, "diskmargin")) {
        /* diskmargin(L[, sigma, r2020a]) -> {DM (n-by-1 struct), MM
         * (struct)}; L: any model (genss/uss: current / nominal value).
         * r2020a: WorstPerturbation fields (ss data) and negative gmin */
        ctrl_ss L;
        ctrl_diskm *dm, mm;
        ctrl_cplx *ddm, *dmm;
        double sg = nargs >= 2 ? scalar(args[1]) : 0.0;
        int r20 = nargs >= 3 && scalar(args[2]) != 0.0;
        mxArray *c, **wd = NULL, *wm = NULL;
        obj o;
        ctrl_int k, n;
        TRY(read_obj(args[0], &o, ar));
        if (o.kind == 0) TRY(ctrl_ss_static(&L, o.r, o.c, o.num, 0.0, ar));
        else TRY(to_ss_value(&L, &o, ar));
        if (L.ny != L.nu)
            mexErrMsgIdAndTxt("Robust:analysis:diskmargin1",
                              "The open-loop response L must be square.");
        n = L.ny;
        dm = (ctrl_diskm *)ctrl_arena_alloc(ar, (size_t)(n + 1) * sizeof(ctrl_diskm));
        ddm = ctrl_arena_cplx(ar, n + 1);
        dmm = ctrl_arena_cplx(ar, n + 1);
        if (!dm || !ddm || !dmm) return CTRL_E_NOMEM;
        TRY(ctrl_diskmargin_ex(dm, &mm, ddm, dmm, &L, sg, ar));
        {
            int allc = mm.cert;
            for (k = 0; k < n; ++k) allc = allc && dm[k].cert;
            if (!allc) warn_uncert("diskmargin");
        }
        if (r20) {
            ctrl_cplx *d1 = ctrl_arena_cplx(ar, n + 1);
            ctrl_ss F;
            ctrl_int j;
            wd = (mxArray **)mxCalloc((size_t)(n + 1), sizeof(mxArray *));
            if (!d1) return CTRL_E_NOMEM;
            for (k = 0; k < n; ++k) {
                for (j = 0; j < n; ++j) d1[j].re = d1[j].im = 0.0;
                d1[k] = ddm[k];
                TRY(ctrl_diskm_wp(&F, d1, n, dm[k].Frequency, sg, L.Ts, ar));
                wd[k] = write_ss(&F);
                ctrl_diskm_gmin(&dm[k], sg);
            }
            TRY(ctrl_diskm_wp(&F, dmm, n, mm.Frequency, sg, L.Ts, ar));
            wm = write_ss(&F);
            ctrl_diskm_gmin(&mm, sg);
        }
        c = mxCreateCellMatrix(1, 2);
        mxSetCell(c, 0, diskm_struct(dm, n, wd));
        mxSetCell(c, 1, diskm_struct(&mm, 1, r20 ? &wm : NULL));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "diskmargin_io")) {
        /* diskmargin(P, C[, sigma, r2020a]) -> MMIO (struct); r2020a:
         * WorstPerturbation = struct(Input, Output) (ss data), negative
         * gmin. P, C: any model (genss/uss: current / nominal value). */
        ctrl_ss X[2];
        ctrl_diskm mm;
        ctrl_cplx *dio;
        double sg = nargs >= 3 ? scalar(args[2]) : 0.0, Ts = 0.0;
        int r20 = nargs >= 4 && scalar(args[3]) != 0.0;
        obj o[2];
        int k;
        mxArray *wp = NULL;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "diskmargin: missing arguments");
        for (k = 0; k < 2; ++k) {
            TRY(read_obj(args[k], &o[k], ar));
            if (o[k].kind == 1) Ts = ctrl_sys_ts(&o[k].s);
            else if (o[k].kind == 2) Ts = o[k].l.M.Ts;
        }
        for (k = 0; k < 2; ++k) {
            if (o[k].kind == 0) TRY(ctrl_ss_static(&X[k], o[k].r, o[k].c, o[k].num, Ts, ar));
            else TRY(to_ss_value(&X[k], &o[k], ar));
        }
        dio = ctrl_arena_cplx(ar, X[0].nu + X[0].ny + 1);
        if (!dio) return CTRL_E_NOMEM;
        TRY(ctrl_diskmargin_io_ex(&mm, dio, &X[0], &X[1], sg, ar));
        if (!mm.cert) warn_uncert("diskmargin");
        if (r20) {
            const char *f[] = {"Input", "Output"};
            ctrl_ss F;
            wp = mxCreateStructMatrix(1, 1, 2, f);
            TRY(ctrl_diskm_wp(&F, dio, X[0].nu, mm.Frequency, sg, Ts, ar));
            mxSetField(wp, 0, "Input", write_ss(&F));
            TRY(ctrl_diskm_wp(&F, dio + X[0].nu, X[0].ny, mm.Frequency, sg, Ts, ar));
            mxSetField(wp, 0, "Output", write_ss(&F));
            ctrl_diskm_gmin(&mm, sg);
        }
        *res = diskm_struct(&mm, 1, r20 ? &wp : NULL);
        return CTRL_OK;
    }
    if (!strcmp(op, "robstab")) {
        /* robstab(sys, bounds[, band, w, vary, sensp]) -> {LowerBound,
         * UpperBound, CriticalFrequency, {wcu per block (blk order)},
         * Frequency (column), Bounds (nf-by-2), {nf-by-nblk worst
         * perturbations}, Sensitivity (1-by-nblk; [] when sensp = 0),
         * nominally stable}. sys: uss/genss data or a plain model (tunable
         * and analysis-point blocks fold at their value). band: [] or
         * [wmin wmax]; w: [] or the frequency vector (robstab(usys, w));
         * vary: VaryFrequency; sensp: SensitivityPercent (0: off). */
        obj o;
        ctrl_lft g;
        ctrl_stabmarg sm;
        ctrl_ss *wcu, *wcf = NULL;
        ctrl_int k, b, nf = 0, nb;
        const double *bd = NULL, *wv = NULL;
        double band[2], *bp = NULL, *fw = NULL, *lbw = NULL, *ubw = NULL, *sens = NULL, sensp = 0.0;
        int vary = 0, stable = 1;
        mxArray *c, *w, *B;
        TRY(read_obj(args[0], &o, ar));
        TRY(to_lft(&g, &o, ar));
        nb = g.nblk;
        if (nargs >= 2 && mxGetNumberOfElements(args[1]) > 0) {
            if ((ctrl_int)mxGetNumberOfElements(args[1]) != nb) return CTRL_E_DIM;
            bd = dvals(args[1], "bounds");
        }
        if (nargs >= 3 && mxGetNumberOfElements(args[2]) > 0) {
            if (mxGetNumberOfElements(args[2]) != 2) return CTRL_E_DIM;
            band[0] = dvals(args[2], "band")[0];
            band[1] = dvals(args[2], "band")[1];
            bp = band;
        }
        if (nargs >= 4 && mxGetNumberOfElements(args[3]) > 0) {
            nf = (ctrl_int)mxGetNumberOfElements(args[3]);
            wv = dvals(args[3], "w");
        }
        if (nargs >= 5) vary = dvals(args[4], "vary")[0] != 0.0;
        if (nargs >= 6) sensp = dvals(args[5], "sensp")[0];
        wcu = (ctrl_ss *)ctrl_arena_alloc(ar, (size_t)(nb + 1) * sizeof(ctrl_ss));
        if (!wcu) return CTRL_E_NOMEM;
        if (wv) {
            /* robstab(usys, w): frequency by frequency (ufrd) */
            ctrl_int kc = -1;
            lbw = ctrl_arena_doubles(ar, nf + 1);
            ubw = ctrl_arena_doubles(ar, nf + 1);
            wcf = (ctrl_ss *)ctrl_arena_alloc(ar, (size_t)(nf * nb + 1) * sizeof(ctrl_ss));
            if (!lbw || !ubw || !wcf) return CTRL_E_NOMEM;
            TRY(ctrl_robstab_freq(lbw, ubw, wcf, &stable, &g, bd, NULL, wv, nf, ar));
            fw = (double *)wv;
            sm.LowerBound = sm.UpperBound = HUGE_VAL;
            sm.CriticalFrequency = NAN;
            sm.cert = 0;
            for (k = 0; k < nf; ++k) {
                if (lbw[k] < sm.LowerBound) sm.LowerBound = lbw[k];
                if (ubw[k] < sm.UpperBound || (kc < 0 && ubw[k] == sm.UpperBound)) {
                    sm.UpperBound = ubw[k];
                    kc = k;
                }
            }
            if (kc >= 0 && sm.UpperBound != HUGE_VAL) {
                sm.CriticalFrequency = wv[kc];
                for (b = 0; b < nb; ++b) wcu[b] = wcf[kc * nb + b];
            } else {
                for (b = 0; b < nb; ++b) wcu[b] = wcf[b];
            }
            if (!stable) mexWarnMsgIdAndTxt("ctrl:robstab:unstable",
                "robstab: the nominal model is unstable; the margins at the given frequencies "
                "assume a nominally stable model (MATLAB: robstab(usys, w) = robstab(ufrd(usys, w)))");
        } else {
            TRY(ctrl_robstab_ex(&sm, wcu, &g, bd, NULL, bp, ar));
            if (!sm.cert) warn_uncert("robstab");
            stable = !(sm.LowerBound == 0.0 && sm.UpperBound == 0.0 && sm.CriticalFrequency != sm.CriticalFrequency);
            if (vary) {
                ctrl_int kc = -1;
                TRY(ctrl_robstab_grid(&fw, &nf, &g, &sm, bp, ar));
                lbw = ctrl_arena_doubles(ar, nf + 1);
                ubw = ctrl_arena_doubles(ar, nf + 1);
                wcf = (ctrl_ss *)ctrl_arena_alloc(ar, (size_t)(nf * nb + 1) * sizeof(ctrl_ss));
                if (!lbw || !ubw || !wcf) return CTRL_E_NOMEM;
                TRY(ctrl_robstab_freq(lbw, ubw, wcf, NULL, &g, bd, NULL, fw, nf, ar));
                if (!stable)
                    for (k = 0; k < nf; ++k) {
                        lbw[k] = ubw[k] = 0.0;
                        for (b = 0; b < nb; ++b) wcf[k * nb + b] = wcu[b];
                    }
                for (k = 0; k < nf; ++k) if (fw[k] == sm.CriticalFrequency) kc = k;
                if (kc >= 0) {
                    /* the critical point: the margin's own bounds */
                    lbw[kc] = sm.LowerBound;
                    ubw[kc] = sm.UpperBound;
                    for (b = 0; b < nb; ++b) wcf[kc * nb + b] = wcu[b];
                }
            }
        }
        if (sensp > 0.0) {
            sens = ctrl_arena_doubles(ar, nb + 1);
            if (!sens) return CTRL_E_NOMEM;
            TRY(ctrl_robstab_sens(sens, &g, bd, bp, wv, nf, sensp, sm.LowerBound, ar));
        }
        c = mxCreateCellMatrix(1, 9);
        mxSetCell(c, 0, mxCreateDoubleScalar(sm.LowerBound));
        mxSetCell(c, 1, mxCreateDoubleScalar(sm.UpperBound));
        mxSetCell(c, 2, mxCreateDoubleScalar(sm.CriticalFrequency));
        w = mxCreateCellMatrix(1, (mwSize)nb);
        for (b = 0; b < nb; ++b) mxSetCell(w, (mwIndex)b, write_ss(&wcu[b]));
        mxSetCell(c, 3, w);
        if (fw) {
            mxArray *F = mxCreateDoubleMatrix((mwSize)nf, 1, mxREAL);
            double *pb;
            B = mxCreateDoubleMatrix((mwSize)nf, 2, mxREAL);
            pb = mxGetPr(B);
            for (k = 0; k < nf; ++k) {
                mxGetPr(F)[k] = fw[k];
                pb[k] = lbw[k];
                pb[k + nf] = ubw[k];
            }
            mxSetCell(c, 4, F);
            mxSetCell(c, 5, B);
            w = mxCreateCellMatrix((mwSize)nf, (mwSize)nb);
            for (k = 0; k < nf; ++k)
                for (b = 0; b < nb; ++b)
                    mxSetCell(w, (mwIndex)(k + b * nf), write_ss(&wcf[k * nb + b]));
            mxSetCell(c, 6, w);
        } else {
            mxSetCell(c, 4, mxCreateDoubleScalar(sm.CriticalFrequency));
            B = mxCreateDoubleMatrix(1, 2, mxREAL);
            mxGetPr(B)[0] = sm.LowerBound;
            mxGetPr(B)[1] = sm.UpperBound;
            mxSetCell(c, 5, B);
            w = mxCreateCellMatrix(1, (mwSize)nb);
            for (b = 0; b < nb; ++b) mxSetCell(w, (mwIndex)b, write_ss(&wcu[b]));
            mxSetCell(c, 6, w);
        }
        if (sens) {
            mxArray *S = mxCreateDoubleMatrix(1, (mwSize)nb, mxREAL);
            for (b = 0; b < nb; ++b) mxGetPr(S)[b] = sens[b];
            mxSetCell(c, 7, S);
        } else {
            mxSetCell(c, 7, mxCreateDoubleMatrix(0, 0, mxREAL));
        }
        mxSetCell(c, 8, mxCreateLogicalScalar((mxLogical)(stable ? 1 : 0)));
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "loopsens")) {
        /* loopsens(P, C) -> {Si, Ti, So, To, PSi, CSo, Poles, Stable} */
        obj o[2];
        ctrl_lft L[2], out[6];
        ctrl_ss v;
        ctrl_cplx *p;
        ctrl_int np;
        int k, stable;
        double Ts = 0.0;
        mxArray *c;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "loopsens: missing arguments");
        for (k = 0; k < 2; ++k) TRY(read_obj(args[k], &o[k], ar));
        for (k = 0; k < 2; ++k)
            if (o[k].kind == 1) Ts = ctrl_sys_ts(&o[k].s);
            else if (o[k].kind == 2) Ts = o[k].l.M.Ts;
        for (k = 0; k < 2; ++k) {
            if (o[k].kind == 0) {       /* static gain: the loop's sample time */
                TRY(ctrl_ss_static(&v, o[k].r, o[k].c, o[k].num, Ts, ar));
                TRY(ctrl_lft_from_ss(&L[k], &v, ar));
            } else {
                TRY(to_lft(&L[k], &o[k], ar));
            }
        }
        TRY(ctrl_lft_loopsens(out, &L[0], &L[1], ar));
        TRY(ctrl_lft_value(&v, &out[0], ar));
        p = ctrl_arena_cplx(ar, v.nx > 0 ? v.nx : 1);
        if (!p) return CTRL_E_NOMEM;
        TRY(ctrl_ss_pole(p, &np, &v, ar));
        TRY(ctrl_ss_isstable(&stable, &v, ar));
        c = mxCreateCellMatrix(1, 8);
        for (k = 0; k < 6; ++k)
            mxSetCell(c, k, ctrl_lft_class(&out[k]) == 0 ? write_lft_value(&out[k], ar)
                                                         : write_lft(&out[k], ar));
        mxSetCell(c, 6, cmat(np, p));
        mxSetCell(c, 7, mxCreateDoubleScalar(stable ? 1.0 : 0.0));
        *res = c;
        return CTRL_OK;
    }
    return -1000;
}

/* operations on models with time delays (ctrl_delay.c):
 *   dfreqresp(sys, w) -> ny-by-nu-by-nw | devalfr(sys, re, im) |
 *   dcross(sys, k, kind, lo, hi) | dwind(sys, w) (margins, see ctrl_delay.h) |
 *   dpade(sys, Ni, No, Nx) (negative order: delay kept) |
 *   totaldelay(sys) -> ny-by-nu | hasdelay(sys) | nodelay(sys) */
static int run_delay(const char *op, int nargs, const mxArray **args, mxArray **res,
                     ctrl_arena *ar)
{
    ctrl_dsys d;
    ctrl_int i;
    if (strcmp(op, "dfreqresp") && strcmp(op, "devalfr") && strcmp(op, "dpade") &&
        strcmp(op, "totaldelay") && strcmp(op, "hasdelay") && strcmp(op, "nodelay") &&
        strcmp(op, "dstep") && strcmp(op, "dc2dfrac") && strcmp(op, "dcross") &&
        strcmp(op, "dwind"))
        return -1000;
    TRY(read_dsys(args[0], &d, ar));
    if (!strcmp(op, "dcross")) {
        /* dcross(sys, k, kind, lo, hi) -> 1-by-nb roots of Im L (kind 1) or
         * |L| - 1 (kind 2) in [lo(i), hi(i)], L the loop transfer of channel k */
        ctrl_int nb;
        mxArray *R;
        if (nargs < 5) mexErrMsgIdAndTxt("ctrl:arg", "dcross: usage dcross(sys, k, kind, lo, hi)");
        nb = (ctrl_int)mxGetNumberOfElements(args[3]);
        if ((ctrl_int)mxGetNumberOfElements(args[4]) != nb)
            mexErrMsgIdAndTxt("ctrl:arg", "dcross: lo and hi must have the same length");
        R = mxCreateDoubleMatrix(1, (mwSize)nb, mxREAL);
        if (nb > 0) {
            int st = ctrl_dsys_loopcross(mxGetDoubles(R), &d, (ctrl_int)scalar(args[1]) - 1,
                                         (int)scalar(args[2]), nb, dvals(args[3], "lo"),
                                         dvals(args[4], "hi"), ar);
            if (st) { mxDestroyArray(R); return st; }
        }
        *res = R;
        return CTRL_OK;
    }
    if (!strcmp(op, "dwind")) {
        /* dwind(sys, w) -> sum of angle(g(i+1)/g(i)), g = 1 + L(jw), SISO */
        double D1 = 0.0;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "dwind: usage dwind(sys, w)");
        TRY(ctrl_dsys_winding(&D1, &d, (ctrl_int)mxGetNumberOfElements(args[1]),
                              dvals(args[1], "frequency vector"), ar));
        *res = mxCreateDoubleScalar(D1);
        return CTRL_OK;
    }
    if (!strcmp(op, "dc2dfrac")) {
        /* dc2dfrac(ss, Ts, foh): c2d zoh / foh with fractional delays */
        ctrl_dsys r;
        int st;
        if (nargs < 3) mexErrMsgIdAndTxt("ctrl:arg", "dc2dfrac: usage dc2dfrac(sys, Ts, foh)");
        if (d.s.cls != CTRL_CLS_SS) mexErrMsgIdAndTxt("ctrl:arg", "dc2dfrac: ss model expected");
        st = ctrl_dsys_c2d_frac(&r, &d, scalar(args[1]), scalar(args[2]) != 0.0, ar);
        if (st == CTRL_E_IMPROPER)
            mexErrMsgIdAndTxt("Control:transformation:NotSupportedImproperIZF",
                              "The \"zoh\", \"foh\", and \"impulse\" methods cannot be used for improper (non-causal) models.");
        TRY(st);
        *res = write_dsys(&r);
        return CTRL_OK;
    }
    if (!strcmp(op, "dstep")) {
        /* dstep(ss, t, wantx) -> {y nt-by-ny-by-nu, x nt-by-nx-by-nu} */
        ctrl_int nt, nx;
        int wantx = nargs >= 3 && scalar(args[2]) != 0.0;
        mwSize dims[3];
        mxArray *c, *Y, *X;
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "dstep: usage dstep(sys, t[, wantx])");
        if (d.s.cls != CTRL_CLS_SS) mexErrMsgIdAndTxt("ctrl:arg", "dstep: ss model expected");
        nt = (ctrl_int)mxGetNumberOfElements(args[1]);
        nx = d.s.ss.nx;
        dims[0] = (mwSize)nt; dims[1] = (mwSize)d.ny; dims[2] = (mwSize)d.nu;
        Y = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
        dims[1] = (mwSize)(wantx ? nx : 0);
        X = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
        if (nt > 0 && d.ny * d.nu > 0) {
            int st = ctrl_dsys_step(mxGetDoubles(Y), wantx ? mxGetDoubles(X) : NULL, &d,
                                    dvals(args[1], "time vector"), nt, ar);
            if (st) { mxDestroyArray(Y); mxDestroyArray(X); return st; }
        }
        c = mxCreateCellMatrix(1, 2);
        mxSetCell(c, 0, Y);
        mxSetCell(c, 1, X);
        *res = c;
        return CTRL_OK;
    }
    if (!strcmp(op, "dfreqresp") || !strcmp(op, "devalfr")) {
        ctrl_int nw;
        mwSize dims[3];
        mxArray *H;
        ctrl_cplx *h;
        int st;
        if (nargs < (op[1] == 'f' ? 2 : 3)) mexErrMsgIdAndTxt("ctrl:arg", "%s: missing arguments", op);
        nw = op[1] == 'f' ? (ctrl_int)mxGetNumberOfElements(args[1]) : 1;
        h = ctrl_arena_cplx(ar, d.ny * d.nu * nw + 1);
        if (!h) return CTRL_E_NOMEM;
        if (op[1] == 'f') {
            st = ctrl_dsys_freqresp(h, &d, nw, dvals(args[1], "frequency vector"), ar);
        } else {
            ctrl_cplx z;
            z.re = scalar(args[1]);
            z.im = scalar(args[2]);
            st = ctrl_dsys_evalfr(h, &d, z, ar);
        }
        if (st && st != CTRL_E_SINGULAR) return st;
        dims[0] = (mwSize)d.ny; dims[1] = (mwSize)d.nu; dims[2] = (mwSize)nw;
        H = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxCOMPLEX);
        for (i = 0; i < d.ny * d.nu * nw; ++i) {
            mxGetComplexDoubles(H)[i].real = h[i].re;
            mxGetComplexDoubles(H)[i].imag = h[i].im;
        }
        *res = H;
        return CTRL_OK;
    }
    if (!strcmp(op, "dpade")) {
        ctrl_dsys r;
        const double *N[3] = {NULL, NULL, NULL};
        ctrl_int want[3];
        int k;
        want[0] = d.nu; want[1] = d.ny; want[2] = d.s.cls == CTRL_CLS_SS ? d.nint : d.ny * d.nu;
        for (k = 0; k < 3; ++k) {
            if (nargs < 2 + k) mexErrMsgIdAndTxt("ctrl:arg", "dpade: usage dpade(sys, Ni, No, Nx)");
            if ((ctrl_int)mxGetNumberOfElements(args[1 + k]) != want[k])
                mexErrMsgIdAndTxt("ctrl:arg", "dpade: order list %d has the wrong length", k + 1);
            N[k] = dvals(args[1 + k], "pade orders");
        }
        TRY(ctrl_dsys_pade(&r, &d, N[0], N[1], N[2], ar));
        *res = write_dsys(&r);
        return CTRL_OK;
    }
    if (!strcmp(op, "totaldelay")) {
        mxArray *m = mxCreateDoubleMatrix((mwSize)d.ny, (mwSize)d.nu, mxREAL);
        if (d.ny * d.nu > 0) ctrl_dsys_totaldelay(mxGetDoubles(m), &d);
        *res = m;
        return CTRL_OK;
    }
    if (!strcmp(op, "hasdelay")) {
        *res = mxCreateLogicalScalar((mxLogical)(ctrl_dsys_has(&d) ? 1 : 0));
        return CTRL_OK;
    }
    {
        ctrl_sys r;
        TRY(ctrl_dsys_nodelay(&r, &d, ar));
        *res = write_sys(&r);
        return CTRL_OK;
    }
}

/* delay algebra: operands may carry a delay field; a numeric operand takes
 * the class of the other operand (MATLAB) */
static int read_dsys_like(const mxArray *a, const mxArray *other, ctrl_dsys *d, ctrl_arena *ar)
{
    TRY(read_dsys(a, d, ar));
    if (mxIsNumeric(a) || mxIsLogical(a)) {
        ctrl_dsys o;
        TRY(read_dsys(other, &o, ar));
        if (o.s.cls != CTRL_CLS_SS) {
            ctrl_dsys c;
            double Ts = o.s.cls == CTRL_CLS_TF ? o.s.tf.Ts : o.s.zpk.Ts;
            TRY(ctrl_dsys_convert(&c, d, o.s.cls, ar));
            if (c.s.cls == CTRL_CLS_TF) c.s.tf.Ts = Ts; else c.s.zpk.Ts = Ts;
            *d = c;
        } else {
            d->s.ss.Ts = o.s.ss.Ts;
        }
    }
    return CTRL_OK;
}

static int run_dalg(const char *op, int nargs, const mxArray **args, mxArray **res,
                    ctrl_arena *ar)
{
    static const char *ops[] = {"dmtimes", "dplus", "dappend", "dhorzcat", "dvertcat",
                                "dfeedback", "dlft", "duminus", "dsubsys", "dconvert",
                                "dabsorb", "dorder", "ddropzero", NULL};
    ctrl_dsys a, b, r;
    int k, bin;
    for (k = 0; ops[k]; ++k) if (!strcmp(op, ops[k])) break;
    if (!ops[k]) return -1000;
    bin = k <= 6;
    if (bin) {
        if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "%s needs two operands", op);
        TRY(read_dsys_like(args[0], args[1], &a, ar));
        TRY(read_dsys_like(args[1], args[0], &b, ar));
    } else {
        TRY(read_dsys(args[0], &a, ar));
    }
    switch (k) {
    case 0: TRY(ctrl_dsys_mtimes(&r, &a, &b, ar)); break;
    case 1: TRY(ctrl_dsys_plus(&r, &a, &b, nargs > 2 ? scalar(args[2]) : 1.0, ar)); break;
    case 2: TRY(ctrl_dsys_append(&r, &a, &b, ar)); break;
    case 3: TRY(ctrl_dsys_horzcat(&r, &a, &b, ar)); break;
    case 4: TRY(ctrl_dsys_vertcat(&r, &a, &b, ar)); break;
    case 5: {
        /* dfeedback(a, b, sign[, feedin, feedout]) (1-based indices) */
        ctrl_int nfi = 0, nfo = 0, *fi = NULL, *fo = NULL;
        double sg = nargs > 2 ? scalar(args[2]) : -1.0;
        if (nargs > 4) {
            fi = idx_list(args[3], &nfi, 1, ar);
            fo = idx_list(args[4], &nfo, 1, ar);
            if (!fi || !fo) return CTRL_E_NOMEM;
        }
        TRY(ctrl_dsys_feedback(&r, &a, &b, nfi, fi, nfo, fo, sg, ar));
        break;
    }
    case 6:
        TRY(ctrl_dsys_lft(&r, &a, &b, nargs > 3 ? (ctrl_int)scalar(args[2]) : -1,
                          nargs > 3 ? (ctrl_int)scalar(args[3]) : -1, ar));
        break;
    case 7: TRY(ctrl_dsys_uminus(&r, &a, ar)); break;
    case 8: {
        ctrl_int nr, nc, *ri, *ci;
        if (nargs < 3) mexErrMsgIdAndTxt("ctrl:arg", "dsubsys(sys, rows, cols)");
        ri = idx_list(args[1], &nr, 1, ar);
        ci = idx_list(args[2], &nc, 1, ar);
        if (!ri || !ci) return CTRL_E_NOMEM;
        TRY(ctrl_dsys_subsys(&r, &a, nr, ri, nc, ci, ar));
        break;
    }
    case 9: {
        char c[8];
        ctrl_class cls;
        if (nargs < 2 || mxGetString(args[1], c, sizeof c)) mexErrMsgIdAndTxt("ctrl:arg", "dconvert(sys, cls)");
        cls = !strcmp(c, "ss") ? CTRL_CLS_SS : (!strcmp(c, "tf") ? CTRL_CLS_TF : CTRL_CLS_ZPK);
        TRY(ctrl_dsys_convert(&r, &a, cls, ar));
        break;
    }
    case 10: TRY(ctrl_dsys_absorb(&r, &a, nargs > 1 && scalar(args[1]) != 0.0, ar)); break;
    case 12: TRY(ctrl_dsys_dropzero(&r, &a, ar)); break;
    default: {
        ctrl_int n = ctrl_dsys_order(&a, ar);
        if (n < 0) return CTRL_E_NOMEM;
        *res = mxCreateDoubleScalar((double)n);
        return CTRL_OK;
    }
    }
    *res = write_dsys(&r);
    return CTRL_OK;
}

static int run(const char *op, int nrhs, const mxArray *prhs[], mxArray **res, ctrl_arena *ar)
{
    obj a, b;
    int st = CTRL_OK;
    int nargs = nrhs - 1;
    const mxArray **args = prhs + 1;

    if (!strcmp(op, "connect")) {
        const mxArray *cells = args[0];
        ctrl_int nb = (ctrl_int)mxGetNumberOfElements(cells), k, nin, nout;
        ctrl_lft *bl = (ctrl_lft *)ctrl_arena_alloc(ar, (size_t)(nb > 0 ? nb : 1) * sizeof(ctrl_lft));
        ctrl_int *in_src, *out_src;
        ctrl_lft out;
        if (!bl) return CTRL_E_NOMEM;
        for (k = 0; k < nb; ++k) {
            obj o;
            TRY(read_obj(mxGetCell(cells, k), &o, ar));
            TRY(to_lft(&bl[k], &o, ar));
        }
        in_src = idx_list(args[2], &nin, 0, ar);
        out_src = idx_list(args[3], &nout, 0, ar);
        if (!in_src || !out_src) return CTRL_E_NOMEM;
        st = ctrl_lft_connect(&out, nb, bl, (ctrl_int)scalar(args[1]), in_src, nout, out_src,
                              (int)scalar(args[4]), ar);
        if (st) return st;
        /* plain result: ss (with delays: the delay blocks' channels, H) */
        *res = write_lft(&out, ar);
        return CTRL_OK;
    }
    if (nargs < 1) mexErrMsgIdAndTxt("ctrl:arg", "missing model argument");
    st = run_delay(op, nargs, args, res, ar);
    if (st != -1000) return st;
    st = run_dalg(op, nargs, args, res, ar);
    if (st != -1000) return st;
    st = CTRL_OK;
    if (!strcmp(op, "stepinfo_data")) {
        if (nargs < 6) mexErrMsgIdAndTxt("ctrl:arg", "stepinfo_data: missing arguments");
        return run_analysis(op, nargs, args, NULL, res, ar);
    }
    if (!strcmp(op, "mussv") || !strcmp(op, "mussvextract") || !strcmp(op, "loopsens") ||
        !strcmp(op, "mupeak") ||
        !strcmp(op, "diskmargin") || !strcmp(op, "diskmargin_io") || !strcmp(op, "robstab") ||
        !strcmp(op, "diskmwp") || !strcmp(op, "rsinterp"))
        return run_robust(op, nargs, args, res, ar);
    if (!strcmp(op, "lqr") || !strcmp(op, "expm") || !strcmp(op, "logm") || !strcmp(op, "pade")) {
        if (nargs < (!strcmp(op, "lqr") ? 6 : (op[0] == 'p' ? 2 : 1)))
            mexErrMsgIdAndTxt("ctrl:arg", "%s: missing arguments", op);
        return run_analysis(op, nargs, args, NULL, res, ar);
    }
    TRY(read_obj(args[0], &a, ar));
    st = run_analysis(op, nargs, args, &a, res, ar);
    if (st != -1000) return st;
    st = CTRL_OK;

    if (!strcmp(op, "copy")) {          /* read + write back (normalized) */
        if (a.kind == 0) *res = dmat(a.r, a.c, a.num);
        else if (a.kind == 1) *res = write_sys(&a.s);
        else *res = write_lft(&a.l, ar);
        return CTRL_OK;
    }

    /* ---- unary ---- */
    if (!strcmp(op, "ss") || !strcmp(op, "tf") || !strcmp(op, "zpk")) {
        ctrl_sys r, x;
        ctrl_class c = op[0] == 's' ? CTRL_CLS_SS : (op[0] == 't' ? CTRL_CLS_TF : CTRL_CLS_ZPK);
        if (a.kind == 2) {
            ctrl_ss v;
            TRY(ctrl_lft_value(&v, &a.l, ar));
            ctrl_sys_wrap_ss(&x, &v);
        } else {
            TRY(to_sys(&x, &a, c, ar));
        }
        TRY(ctrl_sys_convert(&r, &x, c, ar));
        *res = write_sys(&r);
        return CTRL_OK;
    }
    if (!strcmp(op, "getValue") || !strcmp(op, "nominal")) {
        ctrl_lft g;
        ctrl_ss v;
        TRY(to_lft(&g, &a, ar));
        if (ctrl_lft_has_delay(&g)) {
            *res = write_lft_dvalue(&g, ar);
            return CTRL_OK;
        }
        TRY(ctrl_lft_value(&v, &g, ar));
        *res = write_ss(&v);
        return CTRL_OK;
    }
    if (!strcmp(op, "setBlockValue")) {
        ctrl_lft r;
        ctrl_int id, k;
        if (a.kind != 2 || nargs < 3) return CTRL_E_ARG;
        id = (ctrl_int)scalar(args[1]);
        for (k = 0; k < a.l.nblk; ++k)
            if (a.l.blk[k].id == id) break;
        if (k == a.l.nblk) mexErrMsgIdAndTxt("ctrl:arg", "setBlockValue: no block with id %d", (int)id);
        st = ctrl_lft_set_value(&r, &a.l, id, (ctrl_int)mxGetM(args[2]), (ctrl_int)mxGetN(args[2]),
                                dvals(args[2], "block value"), ar);
        if (st == CTRL_E_DIM)
            mexErrMsgIdAndTxt("Control:lftmodel:setValue2",
                              "I/O size of specified value for block does not match block I/O size.");
        if (st) return st;
        *res = write_lft(&r, ar);
        return CTRL_OK;
    }
    if (!strcmp(op, "getIOTransfer") || !strcmp(op, "getLoopTransfer") ||
        !strcmp(op, "getSensitivity") || !strcmp(op, "getCompSensitivity")) {
        /* signals: n-by-3 [kind blockid ch] (kind 0 external, 1 w, 2 z;
         * block id as in blk.id, channel 1-based)
         *   getIOTransfer(lft, IN, OUT, OPEN)
         *   getLoopTransfer(lft, LOCS, sign, OPEN)
         *   getSensitivity / getCompSensitivity(lft, LOCS, OPEN) */
        ctrl_lft r;
        ctrl_sig *s1, *s2, *s3;
        ctrl_int n1, n2 = 0, n3;
        if (a.kind != 2 || nargs < 3) return CTRL_E_ARG;
        s1 = sig_list(args[1], &a.l, &n1, ar);
        if (!strcmp(op, "getIOTransfer")) {
            if (nargs < 4) return CTRL_E_ARG;
            s2 = sig_list(args[2], &a.l, &n2, ar);
            s3 = sig_list(args[3], &a.l, &n3, ar);
            if (!s1 || !s2 || !s3) return CTRL_E_NOMEM;
            st = ctrl_lft_iotransfer(&r, &a.l, n1, s1, n2, s2, n3, s3, ar);
        } else if (!strcmp(op, "getLoopTransfer")) {
            if (nargs < 4) return CTRL_E_ARG;
            s3 = sig_list(args[3], &a.l, &n3, ar);
            if (!s1 || !s3) return CTRL_E_NOMEM;
            st = ctrl_lft_looptransfer(&r, &a.l, n1, s1, scalar(args[2]), n3, s3, ar);
        } else {
            s3 = sig_list(args[2], &a.l, &n3, ar);
            if (!s1 || !s3) return CTRL_E_NOMEM;
            st = ctrl_lft_sensitivity(&r, &a.l, n1, s1, op[3] == 'C', n3, s3, ar);
        }
        if (st) return st;
        *res = write_lft(&r, ar);
        return CTRL_OK;
    }
    if (a.kind == 2 || (nargs >= 2 && mxIsStruct(args[1]) && mxGetField(args[1], 0, "M"))) {
        /* LFT operations */
        ctrl_lft x, y, r;
        TRY(to_lft(&x, &a, ar));
        if (!strcmp(op, "uminus")) { TRY(ctrl_lft_uminus(&r, &x, ar)); *res = write_lft(&r, ar); return 0; }
        if (!strcmp(op, "subsys")) {
            ctrl_int nr, nc, *rows = idx_list(args[1], &nr, 1, ar), *cols = idx_list(args[2], &nc, 1, ar);
            TRY(ctrl_lft_subsys(&r, &x, nr, rows, nc, cols, ar));
            *res = write_lft(&r, ar);
            return CTRL_OK;
        }
        if (!strcmp(op, "order")) { *res = mxCreateDoubleScalar((double)x.M.nx); return CTRL_OK; }
        if (nargs < 2) return CTRL_E_ARG;
        TRY(read_obj(args[1], &b, ar));
        TRY(to_lft(&y, &b, ar));
        if (!strcmp(op, "plus")) st = ctrl_lft_plus(&r, &x, &y, ar);
        else if (!strcmp(op, "minus")) st = ctrl_lft_minus(&r, &x, &y, ar);
        else if (!strcmp(op, "mtimes")) st = ctrl_lft_mtimes(&r, &x, &y, ar);
        else if (!strcmp(op, "horzcat")) st = ctrl_lft_horzcat(&r, &x, &y, ar);
        else if (!strcmp(op, "vertcat")) st = ctrl_lft_vertcat(&r, &x, &y, ar);
        else if (!strcmp(op, "append")) st = ctrl_lft_append(&r, &x, &y, ar);
        else if (!strcmp(op, "series")) st = ctrl_lft_mtimes(&r, &y, &x, ar);
        else if (!strcmp(op, "parallel")) st = ctrl_lft_plus(&r, &x, &y, ar);
        else if (!strcmp(op, "feedback"))
            st = ctrl_lft_feedback(&r, &x, &y, nargs >= 3 ? scalar(args[2]) : -1.0, ar);
        else mexErrMsgIdAndTxt("ctrl:op", "operation '%s' not available for genss/uss", op);
        if (st) return st;
        *res = write_lft(&r, ar);
        return CTRL_OK;
    }
    if (!strcmp(op, "uminus") || !strcmp(op, "inv") || !strcmp(op, "mpower") || !strcmp(op, "subsys") ||
        !strcmp(op, "minreal") || !strcmp(op, "sminreal") || !strcmp(op, "order") ||
        !strcmp(op, "isproper") || !strcmp(op, "freqresp") || !strcmp(op, "freqgrid") ||
        !strcmp(op, "mugrid")) {
        ctrl_sys x, r;
        TRY(to_sys(&x, &a, CTRL_CLS_SS, ar));
        if (!strcmp(op, "uminus")) st = ctrl_sys_uminus(&r, &x, ar);
        else if (!strcmp(op, "inv")) st = ctrl_sys_inv(&r, &x, ar);
        else if (!strcmp(op, "mpower")) st = ctrl_sys_mpower(&r, &x, (int)scalar(args[1]), ar);
        else if (!strcmp(op, "subsys")) {
            ctrl_int nr, nc, *rows = idx_list(args[1], &nr, 1, ar), *cols = idx_list(args[2], &nc, 1, ar);
            st = ctrl_sys_subsys(&r, &x, nr, rows, nc, cols, ar);
        } else if (!strcmp(op, "order")) {
            *res = mxCreateDoubleScalar((double)ctrl_sys_order(&x, ar));
            return CTRL_OK;
        } else if (!strcmp(op, "isproper")) {
            *res = mxCreateLogicalScalar((mxLogical)(ctrl_sys_isproper(&x, ar) ? 1 : 0));
            return CTRL_OK;
        } else if (!strcmp(op, "mugrid")) {
            /* mugrid(sys): frequency grid of mussv(sys) (column) */
            double *w;
            ctrl_int nw;
            TRY(ctrl_sys_mugrid(&w, &nw, &x, ar));
            *res = dmat(nw, 1, w);
            return CTRL_OK;
        } else if (!strcmp(op, "freqgrid")) {
            /* freqgrid(sys, [] | [wmin wmax], 'sigma' | 'freqresp') -> MATLAB's
             * automatic grid (column) */
            double *w, rg[2];
            ctrl_int nw;
            const double *rp = NULL;
            int kind = CTRL_FG_SIGMA;
            char kbuf[16];
            if (nargs >= 2 && mxGetNumberOfElements(args[1]) > 0) {
                if (mxGetNumberOfElements(args[1]) != 2) return CTRL_E_DIM;
                rg[0] = dvals(args[1], "range")[0];
                rg[1] = dvals(args[1], "range")[1];
                rp = rg;
            }
            if (nargs >= 3) {
                if (!mxIsChar(args[2]) || mxGetString(args[2], kbuf, sizeof(kbuf))) return CTRL_E_ARG;
                if (!strcmp(kbuf, "freqresp")) kind = CTRL_FG_FREQRESP;
                else if (strcmp(kbuf, "sigma")) return CTRL_E_ARG;
            }
            TRY(ctrl_sys_freqgrid(&w, &nw, &x, rp, kind, ar));
            *res = dmat(nw, 1, w);
            return CTRL_OK;
        } else if (!strcmp(op, "freqresp")) {
            ctrl_sys s;
            ctrl_int nw = (ctrl_int)mxGetNumberOfElements(args[1]), i;
            mwSize dims[3];
            mxArray *H;
            ctrl_cplx *h;
            TRY(ctrl_sys_convert(&s, &x, CTRL_CLS_SS, ar));
            dims[0] = (mwSize)s.ss.ny; dims[1] = (mwSize)s.ss.nu; dims[2] = (mwSize)nw;
            H = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxCOMPLEX);
            h = ctrl_arena_cplx(ar, s.ss.ny * s.ss.nu * nw);
            if (!h) return CTRL_E_NOMEM;
            st = ctrl_ss_freqresp(h, &s.ss, nw, dvals(args[1], "frequency vector"), ar);
            if (st && st != CTRL_E_SINGULAR) return st;
            for (i = 0; i < s.ss.ny * s.ss.nu * nw; ++i) {
                mxGetComplexDoubles(H)[i].real = h[i].re;
                mxGetComplexDoubles(H)[i].imag = h[i].im;
            }
            *res = H;
            return CTRL_OK;
        } else {
            double tol = (nargs >= 2 && mxGetNumberOfElements(args[1]) > 0) ? scalar(args[1]) : -1.0;
            r.cls = x.cls;
            if (!strcmp(op, "sminreal")) {
                if (x.cls != CTRL_CLS_SS) return CTRL_E_ARG;
                st = ctrl_ss_sminreal(&r.ss, &x.ss, ar);
            } else if (x.cls == CTRL_CLS_SS) st = ctrl_ss_minreal(&r.ss, &x.ss, tol, ar);
            else if (x.cls == CTRL_CLS_TF) st = ctrl_tf_minreal(&r.tf, &x.tf, tol, ar);
            else st = ctrl_zpk_minreal(&r.zpk, &x.zpk, tol, ar);
        }
        if (st) return st;
        *res = write_sys(&r);
        return CTRL_OK;
    }
    /* ---- binary (ss/tf/zpk/numeric) ---- */
    if (nargs < 2) mexErrMsgIdAndTxt("ctrl:arg", "operation '%s' needs two models", op);
    TRY(read_obj(args[1], &b, ar));
    {
        ctrl_sys x, y, r;
        ctrl_class hint = (a.kind == 1 ? a.s.cls : CTRL_CLS_TF);
        if (b.kind == 1 && (a.kind != 1 || b.s.cls > hint)) hint = b.s.cls;
        TRY(to_sys(&x, &a, hint, ar));
        TRY(to_sys(&y, &b, hint, ar));
        if (!strcmp(op, "plus")) st = ctrl_sys_plus(&r, &x, &y, ar);
        else if (!strcmp(op, "minus")) st = ctrl_sys_minus(&r, &x, &y, ar);
        else if (!strcmp(op, "mtimes")) st = ctrl_sys_mtimes(&r, &x, &y, ar);
        else if (!strcmp(op, "horzcat")) st = ctrl_sys_horzcat(&r, &x, &y, ar);
        else if (!strcmp(op, "vertcat")) st = ctrl_sys_vertcat(&r, &x, &y, ar);
        else if (!strcmp(op, "append")) st = ctrl_sys_append(&r, &x, &y, ar);
        else if (!strcmp(op, "series") && nargs >= 4) {
            /* series(a, b, outputs1, inputs2): ss only */
            ctrl_sys sx, sy;
            ctrl_int n1, n2, *o1 = idx_list(args[2], &n1, 1, ar), *i2 = idx_list(args[3], &n2, 1, ar);
            if (!o1 || !i2) return CTRL_E_NOMEM;
            if (n1 != n2) return CTRL_E_DIM;
            TRY(ctrl_sys_convert(&sx, &x, CTRL_CLS_SS, ar));
            TRY(ctrl_sys_convert(&sy, &y, CTRL_CLS_SS, ar));
            r.cls = CTRL_CLS_SS;
            st = ctrl_ss_series(&r.ss, &sx.ss, &sy.ss, n1, o1, i2, ar);
        } else if (!strcmp(op, "parallel") && nargs >= 6) {
            /* parallel(a, b, in1, in2, out1, out2): ss only */
            ctrl_sys sx, sy;
            ctrl_int na, nb, nc, nd;
            ctrl_int *i1 = idx_list(args[2], &na, 1, ar), *i2 = idx_list(args[3], &nb, 1, ar);
            ctrl_int *o1 = idx_list(args[4], &nc, 1, ar), *o2 = idx_list(args[5], &nd, 1, ar);
            if (!i1 || !i2 || !o1 || !o2) return CTRL_E_NOMEM;
            if (na != nb || nc != nd) return CTRL_E_DIM;
            TRY(ctrl_sys_convert(&sx, &x, CTRL_CLS_SS, ar));
            TRY(ctrl_sys_convert(&sy, &y, CTRL_CLS_SS, ar));
            r.cls = CTRL_CLS_SS;
            st = ctrl_ss_parallel(&r.ss, &sx.ss, &sy.ss, na, i1, i2, nc, o1, o2, ar);
        }
        else if (!strcmp(op, "series")) st = ctrl_sys_series(&r, &x, &y, ar);
        else if (!strcmp(op, "parallel")) st = ctrl_sys_parallel(&r, &x, &y, ar);
        else if (!strcmp(op, "feedback")) {
            if (nargs >= 4) {
                /* index form: ss only */
                ctrl_sys sx, sy;
                ctrl_int nfi, nfo, *fi = idx_list(args[2], &nfi, 1, ar), *fo = idx_list(args[3], &nfo, 1, ar);
                TRY(ctrl_sys_convert(&sx, &x, CTRL_CLS_SS, ar));
                TRY(ctrl_sys_convert(&sy, &y, CTRL_CLS_SS, ar));
                r.cls = CTRL_CLS_SS;
                st = ctrl_ss_feedback(&r.ss, &sx.ss, &sy.ss, nfi, fi, nfo, fo,
                                      nargs >= 5 ? scalar(args[4]) : -1.0, ar);
            } else {
                st = ctrl_sys_feedback(&r, &x, &y, nargs >= 3 ? scalar(args[2]) : -1.0, ar);
            }
        } else if (!strcmp(op, "lft")) {
            ctrl_sys sx, sy;
            TRY(ctrl_sys_convert(&sx, &x, CTRL_CLS_SS, ar));
            TRY(ctrl_sys_convert(&sy, &y, CTRL_CLS_SS, ar));
            r.cls = CTRL_CLS_SS;
            st = ctrl_ss_lft(&r.ss, &sx.ss, &sy.ss, nargs >= 4 ? (ctrl_int)scalar(args[2]) : -1,
                             nargs >= 4 ? (ctrl_int)scalar(args[3]) : -1, ar);
        } else {
            mexErrMsgIdAndTxt("ctrl:op", "unknown operation '%s'", op);
            return CTRL_E_ARG;
        }
        if (st) return st;
        *res = write_sys(&r);
        return CTRL_OK;
    }
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    char op[64];
    size_t size = (size_t)1 << 22;
    int st = CTRL_E_NOMEM;
    (void)nlhs;
    if (nrhs < 1 || !mxIsChar(prhs[0]))
        mexErrMsgIdAndTxt("ctrl:arg", "usage: R = ctrl_mex(op, args...)");
    mxGetString(prhs[0], op, sizeof op);
    while (st == CTRL_E_NOMEM && size <= ((size_t)1 << 30)) {
        void *buf = mxMalloc(size);
        ctrl_arena ar;
        mxArray *res = NULL;
        ctrl_arena_init(&ar, buf, size);
        st = run(op, nrhs, prhs, &res, &ar);
        mxFree(buf);
        if (st == CTRL_OK) { plhs[0] = res; return; }
        if (res) mxDestroyArray(res);
        size *= 4;
    }
    fail(st, op);
}
