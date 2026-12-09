/*
 * ctrl_dsys_ops.c - arithmetic and interconnection of models with time
 * delays, following MATLAB's placement of the delays (round-14 reference
 * data, delay/make, delay/ic, delay/conv; see ctrl_delay.h).
 *
 * ss form: H with inputs [u; w] and outputs [y; z] (the last nint channels
 * are the internal delays), input delays Ti and output delays To. Every
 * interconnection is an append of the operands' H followed by a static
 * interconnection (ctrl_ss_icon), so the states are those of the operands
 * in operand order.
 *
 * tf/zpk stay tf/zpk where MATLAB keeps them (I/O delays can express the
 * result); otherwise the operands go to the ss form.
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_delay.h"
#include "ctrl_internal.h"

#define VG(v, k) ((v) ? (v)[k] : 0.0)

static double *dzeros(ctrl_int n, ctrl_arena *ar)
{
    double *p = ctrl_arena_doubles(ar, n > 0 ? n : 1);
    if (p) memset(p, 0, (size_t)(n > 0 ? n : 1) * sizeof(double));
    return p;
}

static double *dcopy(const double *v, ctrl_int n, ctrl_arena *ar)
{
    double *p = dzeros(n, ar);
    if (p && v && n > 0) memcpy(p, v, (size_t)n * sizeof(double));
    return p;
}

/* a model without any delay as ctrl_dsys whose arrays are allocated zeros */
static int full_arrays(ctrl_dsys *d, ctrl_arena *ar)
{
    double *Ti = dcopy(d->Ti, d->nu, ar), *To = dcopy(d->To, d->ny, ar);
    if (!Ti || !To) return CTRL_E_NOMEM;
    d->Ti = Ti;
    d->To = To;
    if (d->s.cls != CTRL_CLS_SS) {
        double *Tio = dcopy(d->Tio, d->ny * d->nu, ar);
        if (!Tio) return CTRL_E_NOMEM;
        d->Tio = Tio;
    } else {
        d->Tio = NULL;
    }
    return CTRL_OK;
}

static int is_siso(const ctrl_dsys *d)
{
    return d->ny == 1 && d->nu == 1;
}

/* SISO without states and without internal delays (a gain, possibly with a
 * delay: exp(-T*s), 2, ...) */
static int static_siso(const ctrl_dsys *d, ctrl_arena *ar)
{
    size_t mk;
    ctrl_int n;
    if (!is_siso(d) || d->nint > 0) return 0;
    mk = ctrl_arena_mark(ar);
    n = ctrl_sys_order(&d->s, ar);
    ctrl_arena_release(ar, mk);
    return n == 0;
}

static double total1(const ctrl_dsys *d)
{
    return VG(d->To, 0) + VG(d->Ti, 0) + VG(d->Tio, 0);
}

/* ======================================================================
 * ss form
 * ==================================================================== */

/* states reachable from input j of (A, B) (column-wise blocks) or
 * observable from output i (row-wise), marked in mark[] (nx) */
static void reach(const ctrl_ss *s, int obs, ctrl_int k, char *mark)
{
    ctrl_int n = s->nx, i, j, changed = 1;
    memset(mark, 0, (size_t)(n > 0 ? n : 1));
    for (i = 0; i < n; ++i) {
        double v = obs ? s->C[k + CTRL_LD(s->ny) * i] : s->B[i + CTRL_LD(n) * k];
        if (v != 0.0) mark[i] = 1;
    }
    while (changed) {
        changed = 0;
        for (i = 0; i < n; ++i) {
            if (mark[i]) continue;
            for (j = 0; j < n; ++j) {
                /* reach: x_i depends on a marked x_j (A(i,j) != 0, or E);
                 * obs: a marked x_j depends on x_i (A(j,i) != 0) */
                double a = obs ? s->A[j + CTRL_LD(n) * i] : s->A[i + CTRL_LD(n) * j];
                double e = s->E ? (obs ? s->E[j + CTRL_LD(n) * i] : s->E[i + CTRL_LD(n) * j]) : 0.0;
                if (mark[j] && (a != 0.0 || (e != 0.0 && i != j))) {
                    mark[i] = 1;
                    changed = 1;
                    break;
                }
            }
        }
    }
}

/* disjoint reachable (obs = 0, from inputs) or observable (obs = 1, from
 * outputs) state sets */
static int disjoint_sets(const ctrl_ss *s, int obs, ctrl_arena *ar)
{
    ctrl_int m = obs ? s->ny : s->nu, n = s->nx, a, b, i;
    char *ma, *mb;
    size_t mk = ctrl_arena_mark(ar);
    int ok = 1;
    ma = (char *)ctrl_arena_alloc(ar, (size_t)(n > 0 ? n : 1));
    mb = (char *)ctrl_arena_alloc(ar, (size_t)(n > 0 ? n : 1));
    if (!ma || !mb) { ctrl_arena_release(ar, mk); return 0; }
    for (a = 0; a < m && ok; ++a) {
        reach(s, obs, a, ma);
        for (b = a + 1; b < m && ok; ++b) {
            reach(s, obs, b, mb);
            for (i = 0; i < n; ++i)
                if (ma[i] && mb[i]) { ok = 0; break; }
        }
    }
    ctrl_arena_release(ar, mk);
    return ok;
}

/* MATLAB's ss() of a tf/zpk with delays: the output delays stay; of the
 * rest R(i,j) = IODelay(i,j) + InputDelay(j), the column minimum becomes
 * the input delay, the row minimum of what remains is added to the output
 * delay, and every entry with a remainder gets an internal delay (column
 * by column). The delay-free part is MATLAB's realization; a remainder is
 * routed on the output side of its column's states (column-wise
 * realization) or the input side of its row's states (row-wise). */
static int tfzpk_to_ss(ctrl_dsys *out, const ctrl_dsys *d, ctrl_arena *ar)
{
    ctrl_int ny = d->ny, nu = d->nu, i, j, n3 = 0, c;
    double *R, *Ti, *To, *tau;
    ctrl_sys g;
    ctrl_ss G, H;
    int st, colwise;
    R = dzeros(ny * nu, ar);
    Ti = dzeros(nu, ar);
    To = dcopy(d->To, ny, ar);
    if (!R || !Ti || !To) return CTRL_E_NOMEM;
    for (j = 0; j < nu; ++j)
        for (i = 0; i < ny; ++i) R[i + ny * j] = VG(d->Tio, i + ny * j) + VG(d->Ti, j);
    for (j = 0; j < nu; ++j) {
        double m = ny > 0 ? R[ny * j] : 0.0;
        for (i = 1; i < ny; ++i) if (R[i + ny * j] < m) m = R[i + ny * j];
        Ti[j] = m;
        for (i = 0; i < ny; ++i) R[i + ny * j] -= m;
    }
    for (i = 0; i < ny; ++i) {
        double m = nu > 0 ? R[i] : 0.0;
        for (j = 1; j < nu; ++j) if (R[i + ny * j] < m) m = R[i + ny * j];
        To[i] += m;
        for (j = 0; j < nu; ++j) R[i + ny * j] -= m;
    }
    for (j = 0; j < ny * nu; ++j) if (R[j] != 0.0) ++n3;
    st = ctrl_sys_convert(&g, &d->s, CTRL_CLS_SS, ar);
    if (st) return st;
    G = g.ss;
    memset(out, 0, sizeof *out);
    out->ny = ny;
    out->nu = nu;
    out->Ti = Ti;
    out->To = To;
    if (n3 == 0) {
        ctrl_sys_wrap_ss(&out->s, &G);
        return CTRL_OK;
    }
    colwise = disjoint_sets(&G, 0, ar);
    if (!colwise && !disjoint_sets(&G, 1, ar)) return CTRL_E_NOTIMPL;
    tau = dzeros(n3, ar);
    if (!tau) return CTRL_E_NOMEM;
    st = ctrl_ss_alloc_e(&H, G.nx, ny + n3, nu + n3, G.Ts, G.E != NULL, ar);
    if (st) return st;
    {
        ctrl_int n = G.nx, ldh = CTRL_LD(H.ny), ldg = CTRL_LD(ny), k;
        char *mk = (char *)ctrl_arena_alloc(ar, (size_t)(n > 0 ? n : 1));
        if (!mk) return CTRL_E_NOMEM;
        ctrl__mcopy(n, n, G.A, n, H.A, n);
        if (G.E) ctrl__mcopy(n, n, G.E, n, H.E, n);
        ctrl__mcopy(n, nu, G.B, n, H.B, n);
        ctrl__mcopy(ny, n, G.C, ny, H.C, H.ny);
        ctrl__mcopy(ny, nu, G.D, ny, H.D, H.ny);
        c = 0;
        for (j = 0; j < nu; ++j)
            for (i = 0; i < ny; ++i) {
                if (R[i + ny * j] == 0.0) continue;
                tau[c] = R[i + ny * j];
                if (colwise) {
                    /* z = C(i, S_j) x + D(i,j) u_j ; y_i gets w instead */
                    reach(&G, 0, j, mk);
                    for (k = 0; k < n; ++k)
                        if (mk[k]) {
                            H.C[(ny + c) + ldh * k] = G.C[i + ldg * k];
                            H.C[i + ldh * k] = 0.0;
                        }
                    H.D[(ny + c) + ldh * j] = G.D[i + ldg * j];
                    H.D[i + ldh * j] = 0.0;
                    H.D[i + ldh * (nu + c)] = 1.0;
                } else {
                    /* z = u_j ; the states of row i and D(i,j) take w */
                    reach(&G, 1, i, mk);
                    for (k = 0; k < n; ++k)
                        if (mk[k]) {
                            H.B[k + CTRL_LD(n) * (nu + c)] = G.B[k + CTRL_LD(n) * j];
                            H.B[k + CTRL_LD(n) * j] = 0.0;
                        }
                    H.D[i + ldh * (nu + c)] = G.D[i + ldg * j];
                    H.D[i + ldh * j] = 0.0;
                    H.D[(ny + c) + ldh * j] = 1.0;
                }
                ++c;
            }
    }
    ctrl_sys_wrap_ss(&out->s, &H);
    out->nint = n3;
    out->tau = tau;
    return CTRL_OK;
}

int ctrl_dsys_to_ss(ctrl_dsys *out, const ctrl_dsys *d, ctrl_arena *ar)
{
    int st = ctrl_dsys_check(d);
    if (st) return st;
    if (d->s.cls == CTRL_CLS_SS) {
        *out = *d;
        return full_arrays(out, ar);
    }
    return tfzpk_to_ss(out, d, ar);
}

/* the last nint channels closed through delay blocks z^-tau (discrete):
 * shift registers appended (states of H first) */
static int shift_block(ctrl_ss *out, ctrl_int k, double Ts, ctrl_arena *ar)
{
    /* z^-k as ss: x+ = S x + e1 u, y = e_k' x */
    ctrl_int i;
    int st = ctrl_ss_alloc(out, k, 1, 1, Ts, ar);
    if (st) return st;
    if (k == 0) {
        out->D[0] = 1.0;
        return CTRL_OK;
    }
    for (i = 1; i < k; ++i) out->A[i + k * (i - 1)] = 1.0;
    out->B[0] = 1.0;
    out->C[k - 1] = 1.0;
    return CTRL_OK;
}

static int shift_diag(ctrl_ss *out, ctrl_int n, const double *T, double Ts, ctrl_arena *ar)
{
    ctrl_int k;
    for (k = 0; k < n; ++k) {
        ctrl_ss b, r;
        CTRL_TRY(shift_block(&b, (ctrl_int)T[k], Ts, ar));
        if (k == 0) {
            *out = b;
        } else {
            CTRL_TRY(ctrl_ss_append(&r, out, &b, ar));
            *out = r;
        }
    }
    return CTRL_OK;
}

int ctrl_dsys_dropzero(ctrl_dsys *out, const ctrl_dsys *d, ctrl_arena *ar)
{
    ctrl_int nz = 0, nk = 0, k, m, nin, nout;
    ctrl_int *ri, *ci;
    double *tau, *zero;
    ctrl_ss G, P, r;
    *out = *d;
    if (d->s.cls != CTRL_CLS_SS || d->nint == 0) return CTRL_OK;
    for (k = 0; k < d->nint; ++k) nz += d->tau[k] == 0.0;
    if (nz == 0) return CTRL_OK;
    nk = d->nint - nz;
    nin = d->nu + d->nint;
    nout = d->ny + d->nint;
    ri = (ctrl_int *)ctrl_arena_alloc(ar, (size_t)nout * sizeof(ctrl_int));
    ci = (ctrl_int *)ctrl_arena_alloc(ar, (size_t)nin * sizeof(ctrl_int));
    tau = (double *)ctrl_arena_alloc(ar, (size_t)(nk > 0 ? nk : 1) * sizeof(double));
    zero = (double *)ctrl_arena_alloc(ar, (size_t)nz * sizeof(double));
    if (!ri || !ci || !tau || !zero) return CTRL_E_NOMEM;
    /* channels: external, the kept internal delays (in order), the zero ones */
    for (k = 0; k < d->ny; ++k) ri[k] = k;
    for (k = 0; k < d->nu; ++k) ci[k] = k;
    m = 0;
    for (k = 0; k < d->nint; ++k)
        if (d->tau[k] != 0.0) {
            ri[d->ny + m] = d->ny + k;
            ci[d->nu + m] = d->nu + k;
            tau[m++] = d->tau[k];
        }
    for (k = 0; k < d->nint; ++k)
        if (d->tau[k] == 0.0) {
            ri[d->ny + m] = d->ny + k;
            ci[d->nu + m] = d->nu + k;
            ++m;
        }
    for (k = 0; k < nz; ++k) zero[k] = 0.0;
    CTRL_TRY(ctrl_ss_subsys(&G, &d->s.ss, nout, ri, nin, ci, ar));
    CTRL_TRY(shift_diag(&P, nz, zero, ctrl_dsys_ts(d), ar));
    CTRL_TRY(ctrl_ss_lft(&r, &G, &P, nz, nz, ar));
    ctrl_sys_wrap_ss(&out->s, &r);
    out->nint = nk;
    out->tau = nk > 0 ? tau : NULL;
    return CTRL_OK;
}

int ctrl_dsys_absorb(ctrl_dsys *out, const ctrl_dsys *d, int internal_only, ctrl_arena *ar)
{
    double Ts = ctrl_dsys_ts(d);
    ctrl_ss G, P, r;
    if (Ts == 0.0) return CTRL_E_TS;
    if (d->s.cls != CTRL_CLS_SS) {
        if (internal_only) { *out = *d; return CTRL_OK; }
        /* tf/zpk: every entry times z^-(total delay), in its own class */
        {
            ctrl_dsys q;
            int st;
            CTRL_TRY(tfzpk_to_ss(&q, d, ar));
            st = ctrl_dsys_absorb(&q, &q, 0, ar);
            if (st) return st;
            memset(out, 0, sizeof *out);
            out->ny = d->ny;
            out->nu = d->nu;
            return ctrl_sys_convert(&out->s, &q.s, d->s.cls, ar);
        }
    }
    CTRL_TRY(ctrl_dsys_check(d));
    G = d->s.ss;
    if (d->nint > 0) {
        CTRL_TRY(shift_diag(&P, d->nint, d->tau, Ts, ar));
        CTRL_TRY(ctrl_ss_lft(&r, &G, &P, d->nint, d->nint, ar));
        G = r;
    }
    *out = *d;
    out->nint = 0;
    out->tau = NULL;
    if (!internal_only) {
        if (d->Ti) {
            CTRL_TRY(shift_diag(&P, d->nu, d->Ti, Ts, ar));
            CTRL_TRY(ctrl_ss_mtimes(&r, &G, &P, ar));
            G = r;
        }
        if (d->To) {
            CTRL_TRY(shift_diag(&P, d->ny, d->To, Ts, ar));
            CTRL_TRY(ctrl_ss_mtimes(&r, &P, &G, ar));
            G = r;
        }
        out->Ti = out->To = NULL;
    }
    ctrl_sys_wrap_ss(&out->s, &G);
    return CTRL_OK;
}

int ctrl_dsys_convert(ctrl_dsys *out, const ctrl_dsys *d, ctrl_class cls, ctrl_arena *ar)
{
    CTRL_TRY(ctrl_dsys_check(d));
    if (cls == CTRL_CLS_SS) return ctrl_dsys_to_ss(out, d, ar);
    if (d->s.cls == CTRL_CLS_SS && d->nint > 0) {
        /* tf/zpk cannot hold internal delays; discrete ones become states */
        ctrl_dsys a;
        if (ctrl_dsys_ts(d) == 0.0) return CTRL_E_DELAY;
        CTRL_TRY(ctrl_dsys_absorb(&a, d, 1, ar));
        return ctrl_dsys_convert(out, &a, cls, ar);
    }
    *out = *d;
    CTRL_TRY(ctrl_sys_convert(&out->s, &d->s, cls, ar));
    CTRL_TRY(full_arrays(out, ar));
    return CTRL_OK;
}

/* ======================================================================
 * ss-form helpers
 * ==================================================================== */

/* the delay-free H of an ss form and its channel counts */
#define HNY(d) ((d)->ny + (d)->nint)
#define HNU(d) ((d)->nu + (d)->nint)

typedef struct {
    ctrl_int nuP, nyP, nv, nz;
    double *M, *N, *Q, *R;
} wiring;

static int wiring_init(wiring *w, ctrl_int nuP, ctrl_int nyP, ctrl_int nv, ctrl_int nz,
                       ctrl_arena *ar)
{
    w->nuP = nuP; w->nyP = nyP; w->nv = nv; w->nz = nz;
    w->M = dzeros(CTRL_LD(nuP) * (nyP > 0 ? nyP : 1), ar);
    w->N = dzeros(CTRL_LD(nuP) * (nv > 0 ? nv : 1), ar);
    w->Q = dzeros(CTRL_LD(nz) * (nyP > 0 ? nyP : 1), ar);
    w->R = dzeros(CTRL_LD(nz) * (nv > 0 ? nv : 1), ar);
    return (w->M && w->N && w->Q && w->R) ? CTRL_OK : CTRL_E_NOMEM;
}

#define WM(w, i, j) (w).M[(i) + CTRL_LD((w).nuP) * (j)]
#define WN(w, i, j) (w).N[(i) + CTRL_LD((w).nuP) * (j)]
#define WQ(w, i, j) (w).Q[(i) + CTRL_LD((w).nz) * (j)]
#define WR(w, i, j) (w).R[(i) + CTRL_LD((w).nz) * (j)]

static int wiring_apply(ctrl_ss *out, const ctrl_ss *P, const wiring *w, ctrl_arena *ar)
{
    return ctrl_ss_icon(out, P, w->nv, w->nz, w->M, w->N, w->Q, w->R, ar);
}

/* move dOut(i) of output delay i and dIn(j) of input delay j into internal
 * delays appended after the existing ones (outputs, then inputs, each by
 * index); dOut/dIn NULL = nothing */
static int internalize(ctrl_dsys *out, const ctrl_dsys *a, const double *dOut,
                       const double *dIn, ctrl_arena *ar)
{
    ctrl_int ny = a->ny, nu = a->nu, ni = a->nint, no = 0, nn = 0, i, c;
    ctrl_int nv, nz;
    wiring w;
    ctrl_ss H;
    double *tau, *Ti, *To;
    for (i = 0; i < ny; ++i) if (VG(dOut, i) != 0.0) ++no;
    for (i = 0; i < nu; ++i) if (VG(dIn, i) != 0.0) ++nn;
    if (no + nn == 0) { *out = *a; return CTRL_OK; }
    nv = nu + ni + no + nn;
    nz = ny + ni + no + nn;
    CTRL_TRY(wiring_init(&w, HNU(a), HNY(a), nv, nz, ar));
    tau = dzeros(ni + no + nn, ar);
    Ti = dcopy(a->Ti, nu, ar);
    To = dcopy(a->To, ny, ar);
    if (!tau || !Ti || !To) return CTRL_E_NOMEM;
    for (i = 0; i < ni; ++i) {
        tau[i] = a->tau[i];
        WN(w, nu + i, nu + i) = 1.0;            /* w -> H's w      */
        WQ(w, ny + i, ny + i) = 1.0;            /* H's z -> z      */
    }
    c = ni;
    for (i = 0; i < ny; ++i) {
        if (VG(dOut, i) != 0.0) {
            tau[c] = dOut[i];
            To[i] -= dOut[i];
            WQ(w, ny + c, i) = 1.0;             /* z_c = H's y_i   */
            WR(w, i, nu + c) = 1.0;             /* y_i = w_c       */
            ++c;
        } else {
            WQ(w, i, i) = 1.0;
        }
    }
    for (i = 0; i < nu; ++i) {
        if (VG(dIn, i) != 0.0) {
            tau[c] = dIn[i];
            Ti[i] -= dIn[i];
            WR(w, ny + c, i) = 1.0;             /* z_c = u_i       */
            WN(w, i, nu + c) = 1.0;             /* H's u_i = w_c   */
            ++c;
        } else {
            WN(w, i, i) = 1.0;
        }
    }
    CTRL_TRY(wiring_apply(&H, &a->s.ss, &w, ar));
    memset(out, 0, sizeof *out);
    ctrl_sys_wrap_ss(&out->s, &H);
    out->ny = ny;
    out->nu = nu;
    out->Ti = Ti;
    out->To = To;
    out->nint = c;
    out->tau = tau;
    return CTRL_OK;
}

static int internalize_all(ctrl_dsys *out, const ctrl_dsys *a, ctrl_arena *ar)
{
    return internalize(out, a, a->To, a->Ti, ar);
}

/* append of two H's: P inputs [uA; wA; uB; wB], outputs [yA; zA; yB; zB] */
static int append_h(ctrl_ss *P, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    return ctrl_ss_append(P, &a->s.ss, &b->s.ss, ar);
}

static int finish(ctrl_dsys *out, const ctrl_ss *H, ctrl_int ny, ctrl_int nu, double *Ti,
                  double *To, ctrl_int nint, double *tau)
{
    memset(out, 0, sizeof *out);
    ctrl_sys_wrap_ss(&out->s, H);
    out->ny = ny;
    out->nu = nu;
    out->Ti = Ti;
    out->To = To;
    out->nint = nint;
    out->tau = nint ? tau : NULL;
    return CTRL_OK;
}

static int cat_tau(double **tau, const double *a, ctrl_int na, const double *m, ctrl_int nm,
                   const double *b, ctrl_int nb, ctrl_arena *ar)
{
    double *t = dzeros(na + nm + nb, ar);
    if (!t) return CTRL_E_NOMEM;
    if (na) memcpy(t, a, (size_t)na * sizeof(double));
    if (nm) memcpy(t + na, m, (size_t)nm * sizeof(double));
    if (nb) memcpy(t + na + nm, b, (size_t)nb * sizeof(double));
    *tau = t;
    return CTRL_OK;
}

/* ---- ss-form operations (operands already in ss form) ------------------ */

/* a*b: output delays of a, input delays of b; the delays met in between
 * (a.Ti(k) + b.To(k)) become one internal delay per channel.
 * Internal order: a's, between (by channel), b's. */
static int ss_mtimes(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    ctrl_int nk = a->nu, nA = a->nint, nB = b->nint, nm = 0, k, q, c, nv, nz;
    ctrl_int oA = 0, oB, iuA = 0, iwA, iuB, iwB;       /* P input offsets  */
    ctrl_int yA = 0, zA, yB, zB;                        /* P output offsets */
    double *mid, *tau;
    wiring w;
    ctrl_ss P, H;
    if (nk != b->ny) return CTRL_E_DIM;
    (void)oA;
    mid = dzeros(nk, ar);
    if (!mid) return CTRL_E_NOMEM;
    for (k = 0; k < nk; ++k)
        if (VG(a->Ti, k) + VG(b->To, k) != 0.0) mid[nm++] = VG(a->Ti, k) + VG(b->To, k);
    CTRL_TRY(append_h(&P, a, b, ar));
    iwA = a->nu; iuB = HNU(a); iwB = iuB + b->nu; oB = 0;
    zA = a->ny; yB = HNY(a); zB = yB + b->ny;
    (void)oB;
    nv = b->nu + nA + nm + nB;
    nz = a->ny + nA + nm + nB;
    CTRL_TRY(wiring_init(&w, P.nu, P.ny, nv, nz, ar));
    c = 0;
    for (k = 0; k < nk; ++k) {
        if (VG(a->Ti, k) + VG(b->To, k) != 0.0) {
            WN(w, iuA + k, b->nu + nA + c) = 1.0;       /* uA_k = w_m      */
            WQ(w, a->ny + nA + c, yB + k) = 1.0;        /* z_m = yB_k      */
            ++c;
        } else {
            WM(w, iuA + k, yB + k) = 1.0;
        }
    }
    for (q = 0; q < nA; ++q) {
        WN(w, iwA + q, b->nu + q) = 1.0;
        WQ(w, a->ny + q, zA + q) = 1.0;
    }
    for (k = 0; k < b->nu; ++k) WN(w, iuB + k, k) = 1.0;
    for (q = 0; q < nB; ++q) {
        WN(w, iwB + q, b->nu + nA + nm + q) = 1.0;
        WQ(w, a->ny + nA + nm + q, zB + q) = 1.0;
    }
    for (k = 0; k < a->ny; ++k) WQ(w, k, yA + k) = 1.0;
    CTRL_TRY(wiring_apply(&H, &P, &w, ar));
    CTRL_TRY(cat_tau(&tau, a->tau, nA, mid, nm, b->tau, nB, ar));
    {
        double *Ti = dcopy(b->Ti, b->nu, ar), *To = dcopy(a->To, a->ny, ar);
        if (!Ti || !To) return CTRL_E_NOMEM;
        return finish(out, &H, a->ny, b->nu, Ti, To, nA + nm + nB, tau);
    }
}

/* a + sign*b: the common (smallest) output and input delays stay, the
 * rest of each operand's I/O delays become internal delays */
static int ss_plus(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, double sign,
                   ctrl_arena *ar)
{
    ctrl_int ny = a->ny, nu = a->nu, i, q, nv, nz;
    double *To, *Ti, *dA, *dB, *eA, *eB, *tau;
    ctrl_dsys a2, b2;
    wiring w;
    ctrl_ss P, H;
    if (b->ny != ny || b->nu != nu) return CTRL_E_DIM;
    To = dzeros(ny, ar); Ti = dzeros(nu, ar);
    dA = dzeros(ny, ar); dB = dzeros(ny, ar); eA = dzeros(nu, ar); eB = dzeros(nu, ar);
    if (!To || !Ti || !dA || !dB || !eA || !eB) return CTRL_E_NOMEM;
    for (i = 0; i < ny; ++i) {
        To[i] = VG(a->To, i) < VG(b->To, i) ? VG(a->To, i) : VG(b->To, i);
        dA[i] = VG(a->To, i) - To[i];
        dB[i] = VG(b->To, i) - To[i];
    }
    for (i = 0; i < nu; ++i) {
        Ti[i] = VG(a->Ti, i) < VG(b->Ti, i) ? VG(a->Ti, i) : VG(b->Ti, i);
        eA[i] = VG(a->Ti, i) - Ti[i];
        eB[i] = VG(b->Ti, i) - Ti[i];
    }
    CTRL_TRY(internalize(&a2, a, dA, eA, ar));
    CTRL_TRY(internalize(&b2, b, dB, eB, ar));
    CTRL_TRY(append_h(&P, &a2, &b2, ar));
    nv = nu + a2.nint + b2.nint;
    nz = ny + a2.nint + b2.nint;
    CTRL_TRY(wiring_init(&w, P.nu, P.ny, nv, nz, ar));
    for (i = 0; i < nu; ++i) {
        WN(w, i, i) = 1.0;
        WN(w, HNU(&a2) + i, i) = 1.0;
    }
    for (i = 0; i < ny; ++i) {
        WQ(w, i, i) = 1.0;
        WQ(w, i, HNY(&a2) + i) = sign;
    }
    for (q = 0; q < a2.nint; ++q) {
        WN(w, nu + q, nu + q) = 1.0;
        WQ(w, ny + q, ny + q) = 1.0;
    }
    for (q = 0; q < b2.nint; ++q) {
        WN(w, HNU(&a2) + nu + q, nu + a2.nint + q) = 1.0;
        WQ(w, ny + a2.nint + q, HNY(&a2) + ny + q) = 1.0;
    }
    CTRL_TRY(wiring_apply(&H, &P, &w, ar));
    CTRL_TRY(cat_tau(&tau, a2.tau, a2.nint, NULL, 0, b2.tau, b2.nint, ar));
    return finish(out, &H, ny, nu, Ti, To, a2.nint + b2.nint, tau);
}

/* append / horzcat / vertcat. kind 0: append (all delays kept); 1: [a, b]
 * (common output delays kept, the rest internal); 2: [a; b] (common input
 * delays kept, the rest internal) */
static int ss_cat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, int kind,
                  ctrl_arena *ar)
{
    ctrl_int ny, nu, i, q, nv, nz;
    double *To, *Ti, *dA = NULL, *dB = NULL, *eA = NULL, *eB = NULL, *tau;
    ctrl_dsys a2 = *a, b2 = *b;
    wiring w;
    ctrl_ss P, H;
    if (kind == 1 && a->ny != b->ny) return CTRL_E_DIM;
    if (kind == 2 && a->nu != b->nu) return CTRL_E_DIM;
    ny = kind == 1 ? a->ny : a->ny + b->ny;
    nu = kind == 2 ? a->nu : a->nu + b->nu;
    To = dzeros(ny, ar);
    Ti = dzeros(nu, ar);
    if (!To || !Ti) return CTRL_E_NOMEM;
    if (kind == 1) {
        dA = dzeros(ny, ar); dB = dzeros(ny, ar);
        if (!dA || !dB) return CTRL_E_NOMEM;
        for (i = 0; i < ny; ++i) {
            To[i] = VG(a->To, i) < VG(b->To, i) ? VG(a->To, i) : VG(b->To, i);
            dA[i] = VG(a->To, i) - To[i];
            dB[i] = VG(b->To, i) - To[i];
        }
        for (i = 0; i < a->nu; ++i) Ti[i] = VG(a->Ti, i);
        for (i = 0; i < b->nu; ++i) Ti[a->nu + i] = VG(b->Ti, i);
    } else if (kind == 2) {
        eA = dzeros(nu, ar); eB = dzeros(nu, ar);
        if (!eA || !eB) return CTRL_E_NOMEM;
        for (i = 0; i < nu; ++i) {
            Ti[i] = VG(a->Ti, i) < VG(b->Ti, i) ? VG(a->Ti, i) : VG(b->Ti, i);
            eA[i] = VG(a->Ti, i) - Ti[i];
            eB[i] = VG(b->Ti, i) - Ti[i];
        }
        for (i = 0; i < a->ny; ++i) To[i] = VG(a->To, i);
        for (i = 0; i < b->ny; ++i) To[a->ny + i] = VG(b->To, i);
    } else {
        for (i = 0; i < a->nu; ++i) Ti[i] = VG(a->Ti, i);
        for (i = 0; i < b->nu; ++i) Ti[a->nu + i] = VG(b->Ti, i);
        for (i = 0; i < a->ny; ++i) To[i] = VG(a->To, i);
        for (i = 0; i < b->ny; ++i) To[a->ny + i] = VG(b->To, i);
    }
    if (kind) {
        CTRL_TRY(internalize(&a2, a, dA, eA, ar));
        CTRL_TRY(internalize(&b2, b, dB, eB, ar));
    }
    CTRL_TRY(append_h(&P, &a2, &b2, ar));
    nv = nu + a2.nint + b2.nint;
    nz = ny + a2.nint + b2.nint;
    CTRL_TRY(wiring_init(&w, P.nu, P.ny, nv, nz, ar));
    /* inputs */
    for (i = 0; i < a2.nu; ++i) WN(w, i, i) = 1.0;
    for (i = 0; i < b2.nu; ++i) WN(w, HNU(&a2) + i, kind == 2 ? i : a2.nu + i) = 1.0;
    /* outputs */
    for (i = 0; i < a2.ny; ++i) WQ(w, i, i) = 1.0;
    for (i = 0; i < b2.ny; ++i) WQ(w, kind == 1 ? i : a2.ny + i, HNY(&a2) + i) = 1.0;
    for (q = 0; q < a2.nint; ++q) {
        WN(w, a2.nu + q, nu + q) = 1.0;
        WQ(w, ny + q, a2.ny + q) = 1.0;
    }
    for (q = 0; q < b2.nint; ++q) {
        WN(w, HNU(&a2) + b2.nu + q, nu + a2.nint + q) = 1.0;
        WQ(w, ny + a2.nint + q, HNY(&a2) + b2.ny + q) = 1.0;
    }
    CTRL_TRY(wiring_apply(&H, &P, &w, ar));
    CTRL_TRY(cat_tau(&tau, a2.tau, a2.nint, NULL, 0, b2.tau, b2.nint, ar));
    return finish(out, &H, ny, nu, Ti, To, a2.nint + b2.nint, tau);
}

/* feedback(a, b, feedin, feedout, sign): every I/O delay of both operands
 * becomes internal (a's, then b's; each: existing, outputs, inputs) */
static int ss_feedback(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b,
                       ctrl_int nfin, const ctrl_int *feedin, ctrl_int nfout,
                       const ctrl_int *feedout, double sign, ctrl_arena *ar)
{
    ctrl_dsys a2, b2;
    ctrl_int ny = a->ny, nu = a->nu, i, q, nv, nz;
    wiring w;
    ctrl_ss P, H;
    double *tau, *Ti, *To;
    if (b->nu != nfout || b->ny != nfin) return CTRL_E_DIM;
    CTRL_TRY(internalize_all(&a2, a, ar));
    CTRL_TRY(internalize_all(&b2, b, ar));
    CTRL_TRY(append_h(&P, &a2, &b2, ar));
    nv = nu + a2.nint + b2.nint;
    nz = ny + a2.nint + b2.nint;
    CTRL_TRY(wiring_init(&w, P.nu, P.ny, nv, nz, ar));
    for (i = 0; i < nu; ++i) WN(w, i, i) = 1.0;
    for (i = 0; i < nfin; ++i) {
        ctrl_int r = feedin ? feedin[i] : i;
        if (r < 0 || r >= nu) return CTRL_E_INDEX;
        WM(w, r, HNY(&a2) + i) += sign;
    }
    for (i = 0; i < nfout; ++i) {
        ctrl_int c = feedout ? feedout[i] : i;
        if (c < 0 || c >= ny) return CTRL_E_INDEX;
        WM(w, HNU(&a2) + i, c) = 1.0;
    }
    for (i = 0; i < ny; ++i) WQ(w, i, i) = 1.0;
    for (q = 0; q < a2.nint; ++q) {
        WN(w, nu + q, nu + q) = 1.0;
        WQ(w, ny + q, ny + q) = 1.0;
    }
    for (q = 0; q < b2.nint; ++q) {
        WN(w, HNU(&a2) + b2.nu + q, nu + a2.nint + q) = 1.0;
        WQ(w, ny + a2.nint + q, HNY(&a2) + b2.ny + q) = 1.0;
    }
    CTRL_TRY(wiring_apply(&H, &P, &w, ar));
    CTRL_TRY(cat_tau(&tau, a2.tau, a2.nint, NULL, 0, b2.tau, b2.nint, ar));
    Ti = dzeros(nu, ar);
    To = dzeros(ny, ar);
    if (!Ti || !To) return CTRL_E_NOMEM;
    return finish(out, &H, ny, nu, Ti, To, a2.nint + b2.nint, tau);
}

/* lft(a, b, nu, ny): the delays met on each connection add up to one
 * internal delay per channel; internal order: a's, a's inputs side, a's
 * outputs side, b's */
static int ss_lft(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_int nc1,
                  ctrl_int nc2, ctrl_arena *ar)
{
    ctrl_int pA = a->ny, mA = a->nu, pB = b->ny, mB = b->nu, nA = a->nint, nB = b->nint;
    ctrl_int mu1 = mA - nc1, py1 = pA - nc2, mu2 = mB - nc2, py2 = pB - nc1;
    ctrl_int n1 = 0, n2 = 0, k, q, c, nv, nz, nu, ny;
    ctrl_int iwA = mA, iuB = HNU(a), iwB = HNU(a) + mB;
    ctrl_int zA = pA, yB = HNY(a), zB = HNY(a) + pB;
    double *d1, *d2, *tau, *Ti, *To;
    wiring w;
    ctrl_ss P, H;
    if (nc1 < 0 || nc2 < 0 || mu1 < 0 || py1 < 0 || mu2 < 0 || py2 < 0) return CTRL_E_DIM;
    d1 = dzeros(nc1, ar);
    d2 = dzeros(nc2, ar);
    if (!d1 || !d2) return CTRL_E_NOMEM;
    for (k = 0; k < nc1; ++k) {
        double t = VG(a->Ti, mu1 + k) + VG(b->To, k);
        if (t != 0.0) d1[n1++] = t;
    }
    for (k = 0; k < nc2; ++k) {
        double t = VG(a->To, py1 + k) + VG(b->Ti, k);
        if (t != 0.0) d2[n2++] = t;
    }
    nu = mu1 + mu2;
    ny = py1 + py2;
    CTRL_TRY(append_h(&P, a, b, ar));
    nv = nu + nA + n1 + n2 + nB;
    nz = ny + nA + n1 + n2 + nB;
    CTRL_TRY(wiring_init(&w, P.nu, P.ny, nv, nz, ar));
    for (k = 0; k < mu1; ++k) WN(w, k, k) = 1.0;
    for (k = 0; k < mu2; ++k) WN(w, iuB + nc2 + k, mu1 + k) = 1.0;
    for (k = 0; k < py1; ++k) WQ(w, k, k) = 1.0;
    for (k = 0; k < py2; ++k) WQ(w, py1 + k, yB + nc1 + k) = 1.0;
    for (q = 0; q < nA; ++q) {
        WN(w, iwA + q, nu + q) = 1.0;
        WQ(w, ny + q, zA + q) = 1.0;
    }
    c = 0;
    for (k = 0; k < nc1; ++k) {
        if (VG(a->Ti, mu1 + k) + VG(b->To, k) != 0.0) {
            WN(w, mu1 + k, nu + nA + c) = 1.0;
            WQ(w, ny + nA + c, yB + k) = 1.0;
            ++c;
        } else {
            WM(w, mu1 + k, yB + k) = 1.0;
        }
    }
    c = 0;
    for (k = 0; k < nc2; ++k) {
        if (VG(a->To, py1 + k) + VG(b->Ti, k) != 0.0) {
            WN(w, iuB + k, nu + nA + n1 + c) = 1.0;
            WQ(w, ny + nA + n1 + c, py1 + k) = 1.0;
            ++c;
        } else {
            WM(w, iuB + k, py1 + k) = 1.0;
        }
    }
    for (q = 0; q < nB; ++q) {
        WN(w, iwB + q, nu + nA + n1 + n2 + q) = 1.0;
        WQ(w, ny + nA + n1 + n2 + q, zB + q) = 1.0;
    }
    CTRL_TRY(wiring_apply(&H, &P, &w, ar));
    tau = dzeros(nA + n1 + n2 + nB, ar);
    Ti = dzeros(nu, ar);
    To = dzeros(ny, ar);
    if (!tau || !Ti || !To) return CTRL_E_NOMEM;
    if (nA) memcpy(tau, a->tau, (size_t)nA * sizeof(double));
    if (n1) memcpy(tau + nA, d1, (size_t)n1 * sizeof(double));
    if (n2) memcpy(tau + nA + n1, d2, (size_t)n2 * sizeof(double));
    if (nB) memcpy(tau + nA + n1 + n2, b->tau, (size_t)nB * sizeof(double));
    for (k = 0; k < mu1; ++k) Ti[k] = VG(a->Ti, k);
    for (k = 0; k < mu2; ++k) Ti[mu1 + k] = VG(b->Ti, nc2 + k);
    for (k = 0; k < py1; ++k) To[k] = VG(a->To, k);
    for (k = 0; k < py2; ++k) To[py1 + k] = VG(b->To, nc1 + k);
    return finish(out, &H, ny, nu, Ti, To, nA + n1 + n2 + nB, tau);
}

/* ======================================================================
 * public operations
 * ==================================================================== */

static ctrl_class top_class(const ctrl_dsys *a, const ctrl_dsys *b)
{
    if (a->s.cls == CTRL_CLS_SS || b->s.cls == CTRL_CLS_SS) return CTRL_CLS_SS;
    if (a->s.cls == CTRL_CLS_ZPK || b->s.cls == CTRL_CLS_ZPK) return CTRL_CLS_ZPK;
    return CTRL_CLS_TF;
}

static int both_ss(ctrl_dsys *a2, ctrl_dsys *b2, const ctrl_dsys *a, const ctrl_dsys *b,
                   ctrl_arena *ar)
{
    CTRL_TRY(ctrl_dsys_to_ss(a2, a, ar));
    CTRL_TRY(ctrl_dsys_to_ss(b2, b, ar));
    return CTRL_OK;
}


/* SISO a scaled into k copies on the diagonal (mtimes scalar expansion) */
static int expand_diag(ctrl_dsys *out, const ctrl_dsys *a, ctrl_int k, ctrl_arena *ar)
{
    ctrl_int i;
    ctrl_dsys r = *a;
    for (i = 1; i < k; ++i) {
        ctrl_dsys t;
        CTRL_TRY(ctrl_dsys_append(&t, &r, a, ar));
        r = t;
    }
    *out = r;
    return CTRL_OK;
}

/* k*m (left) or m*k (right) for a SISO static gain k with delay T: the
 * delay is added to m's output (left) or input (right) delays; the
 * internal channels of m are not scaled */
static int scalar_gain(ctrl_dsys *out, const ctrl_dsys *g, const ctrl_dsys *m, int left,
                       ctrl_arena *ar)
{
    double T = total1(g), k;
    ctrl_sys gs;
    ctrl_dsys g0 = *g;
    ctrl_int i, j;
    g0.Ti = g0.To = g0.Tio = NULL;
    CTRL_TRY(ctrl_sys_convert(&gs, &g->s, CTRL_CLS_SS, ar));
    if (gs.ss.nx != 0 || gs.ss.ny != 1 || gs.ss.nu != 1) return CTRL_E_ARG;
    k = gs.ss.D[0];
    if (m->s.cls != CTRL_CLS_SS && g->s.cls != CTRL_CLS_SS) {
        ctrl_sys r;
        if (left) { CTRL_TRY(ctrl_sys_mtimes(&r, &g0.s, &m->s, ar)); }
        else { CTRL_TRY(ctrl_sys_mtimes(&r, &m->s, &g0.s, ar)); }
        *out = *m;
        out->s = r;
        CTRL_TRY(full_arrays(out, ar));
    } else {
        ctrl_dsys q;
        ctrl_ss H;
        double Ts = ctrl_sys_ts(&m->s);
        CTRL_TRY(ctrl_dsys_to_ss(&q, m, ar));
        if (gs.ss.Ts != Ts && gs.ss.Ts != -1.0 && Ts != -1.0 && gs.ss.Ts != 0.0)
            return CTRL_E_TS;
        CTRL_TRY(ctrl_ss_copy(&H, &q.s.ss, ar));
        if (left) {
            for (i = 0; i < q.ny; ++i) {
                for (j = 0; j < H.nx; ++j) H.C[i + CTRL_LD(H.ny) * j] *= k;
                for (j = 0; j < H.nu; ++j) H.D[i + CTRL_LD(H.ny) * j] *= k;
            }
        } else {
            for (j = 0; j < q.nu; ++j) {
                for (i = 0; i < H.nx; ++i) H.B[i + CTRL_LD(H.nx) * j] *= k;
                for (i = 0; i < H.ny; ++i) H.D[i + CTRL_LD(H.ny) * j] *= k;
            }
        }
        *out = q;
        ctrl_sys_wrap_ss(&out->s, &H);
    }
    if (left) {
        for (i = 0; i < out->ny; ++i) out->To[i] += T;
    } else {
        for (j = 0; j < out->nu; ++j) out->Ti[j] += T;
    }
    return CTRL_OK;
}

/* a delay-free static gain (no states): M (ny-by-nu) */
static int static_gain(const ctrl_dsys *d, ctrl_ss *M, ctrl_arena *ar)
{
    ctrl_sys s;
    if (ctrl_dsys_has(d)) return 0;
    if (ctrl_sys_convert(&s, &d->s, CTRL_CLS_SS, ar) != CTRL_OK) return 0;
    if (s.ss.nx != 0 || s.ss.E) return 0;
    *M = s.ss;
    return 1;
}

/* ss model times a delay-free static gain, the delays commuted through the
 * gain (MATLAB: loopsens(P, eye(2)) keeps Lo = P*eye(2) with P's
 * InputDelay, round-14 reference): right factor, each column of M only
 * touching inputs with one input delay (that delay becomes the column's);
 * left factor, each row only touching outputs with one output delay.
 * Returns 1 when done, 0 when the delays do not commute. */
static int commute_gain(ctrl_dsys *out, const ctrl_dsys *g, const ctrl_ss *M, int left,
                        int *st, ctrl_arena *ar)
{
    ctrl_dsys q;
    ctrl_ss H, R;
    const double *Td;
    double *Tn;
    ctrl_int i, j, k, n, ne, nk, nm;
    *st = ctrl_dsys_to_ss(&q, g, ar);
    if (*st) return 1;
    H = q.s.ss;
    if (H.E) return 0;
    nk = left ? q.ny : q.nu;             /* channels the gain meets */
    nm = left ? M->ny : M->nu;           /* new channels */
    Td = left ? q.To : q.Ti;
    Tn = dzeros(nm + 1, ar);
    if (!Tn) { *st = CTRL_E_NOMEM; return 1; }
    for (k = 0; k < nm; ++k) {
        int have = 0;
        for (j = 0; j < nk; ++j) {
            double m = left ? M->D[k + CTRL_LD(M->ny) * j] : M->D[j + CTRL_LD(M->ny) * k];
            double t = Td ? Td[j] : 0.0;
            if (m == 0.0) continue;
            if (!have) { Tn[k] = t; have = 1; }
            else if (t != Tn[k]) return 0;
        }
    }
    n = H.nx;
    ne = q.nint;
    if (left) {
        /* outputs [M y; z]: C, D rows of y replaced by M times them */
        *st = ctrl_ss_alloc(&R, n, M->ny + ne, H.nu, H.Ts, ar);
        if (*st) return 1;
        ctrl__mcopy(n, n, H.A, CTRL_LD(n), R.A, CTRL_LD(n));
        ctrl__mcopy(n, H.nu, H.B, CTRL_LD(n), R.B, CTRL_LD(n));
        for (i = 0; i < M->ny; ++i) {
            for (k = 0; k < n; ++k) {
                double v = 0.0;
                for (j = 0; j < q.ny; ++j) v += M->D[i + CTRL_LD(M->ny) * j] * H.C[j + CTRL_LD(H.ny) * k];
                R.C[i + CTRL_LD(R.ny) * k] = v;
            }
            for (k = 0; k < H.nu; ++k) {
                double v = 0.0;
                for (j = 0; j < q.ny; ++j) v += M->D[i + CTRL_LD(M->ny) * j] * H.D[j + CTRL_LD(H.ny) * k];
                R.D[i + CTRL_LD(R.ny) * k] = v;
            }
        }
        for (i = 0; i < ne; ++i) {
            for (k = 0; k < n; ++k) R.C[M->ny + i + CTRL_LD(R.ny) * k] = H.C[q.ny + i + CTRL_LD(H.ny) * k];
            for (k = 0; k < H.nu; ++k) R.D[M->ny + i + CTRL_LD(R.ny) * k] = H.D[q.ny + i + CTRL_LD(H.ny) * k];
        }
    } else {
        /* inputs [u; w] with B, D columns of u replaced by them times M */
        *st = ctrl_ss_alloc(&R, n, H.ny, M->nu + ne, H.Ts, ar);
        if (*st) return 1;
        ctrl__mcopy(n, n, H.A, CTRL_LD(n), R.A, CTRL_LD(n));
        ctrl__mcopy(H.ny, n, H.C, CTRL_LD(H.ny), R.C, CTRL_LD(H.ny));
        for (k = 0; k < M->nu; ++k) {
            for (i = 0; i < n; ++i) {
                double v = 0.0;
                for (j = 0; j < q.nu; ++j) v += H.B[i + CTRL_LD(n) * j] * M->D[j + CTRL_LD(M->ny) * k];
                R.B[i + CTRL_LD(n) * k] = v;
            }
            for (i = 0; i < H.ny; ++i) {
                double v = 0.0;
                for (j = 0; j < q.nu; ++j) v += H.D[i + CTRL_LD(H.ny) * j] * M->D[j + CTRL_LD(M->ny) * k];
                R.D[i + CTRL_LD(H.ny) * k] = v;
            }
        }
        for (k = 0; k < ne; ++k) {
            for (i = 0; i < n; ++i) R.B[i + CTRL_LD(n) * (M->nu + k)] = H.B[i + CTRL_LD(n) * (q.nu + k)];
            for (i = 0; i < H.ny; ++i) R.D[i + CTRL_LD(H.ny) * (M->nu + k)] = H.D[i + CTRL_LD(H.ny) * (q.nu + k)];
        }
    }
    *out = q;
    ctrl_sys_wrap_ss(&out->s, &R);
    if (left) {
        out->ny = M->ny;
        out->To = Tn;
    } else {
        out->nu = M->nu;
        out->Ti = Tn;
    }
    *st = CTRL_OK;
    return 1;
}

int ctrl_dsys_mtimes(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    ctrl_class cls = top_class(a, b);
    ctrl_int i, j, k;
    CTRL_TRY(ctrl_dsys_check(a));
    CTRL_TRY(ctrl_dsys_check(b));
    /* a scalar gain with a delay (exp(-T*s), 2, ...): its delay goes to the
     * other operand's outputs (left factor) or inputs (right factor) */
    if (static_siso(a, ar) || static_siso(b, ar)) {
        int left = static_siso(a, ar);
        const ctrl_dsys *g = left ? a : b, *m = left ? b : a;
        return scalar_gain(out, g, m, left, ar);
    }
    if (is_siso(a) && a->nu != b->ny) {
        ctrl_dsys e;
        CTRL_TRY(expand_diag(&e, a, b->ny, ar));
        return ctrl_dsys_mtimes(out, &e, b, ar);
    }
    if (is_siso(b) && a->nu != b->ny) {
        ctrl_dsys e;
        CTRL_TRY(expand_diag(&e, b, a->nu, ar));
        return ctrl_dsys_mtimes(out, a, &e, ar);
    }
    if (a->nu != b->ny) return CTRL_E_DIM;
    if (cls == CTRL_CLS_SS) {
        ctrl_ss M;
        int st;
        if (static_gain(b, &M, ar) && ctrl_dsys_has(a) && commute_gain(out, a, &M, 0, &st, ar))
            return st;
        if (static_gain(a, &M, ar) && ctrl_dsys_has(b) && commute_gain(out, b, &M, 1, &st, ar))
            return st;
    }
    if (cls != CTRL_CLS_SS) {
        /* stays tf/zpk when every entry gets one delay: a.Ti(k) + a.Tio(i,k)
         * + b.To(k) + b.Tio(k,j) equal over the k with nonzero terms */
        ctrl_int ny = a->ny, nu = b->nu, nk = a->nu;
        double *Tio = dzeros(ny * nu, ar);
        int ok = 1;
        ctrl_sys r, za, zb;
        if (!Tio) return CTRL_E_NOMEM;
        CTRL_TRY(ctrl_sys_convert(&za, &a->s, CTRL_CLS_TF, ar));
        CTRL_TRY(ctrl_sys_convert(&zb, &b->s, CTRL_CLS_TF, ar));
        for (j = 0; j < nu && ok; ++j)
            for (i = 0; i < ny && ok; ++i) {
                int have = 0;
                double t0 = 0.0;
                for (k = 0; k < nk; ++k) {
                    const double *n1, *d1, *n2, *d2;
                    ctrl_int L1 = ctrl_tf_entry(&za.tf, i, k, &n1, &d1), L2 = ctrl_tf_entry(&zb.tf, k, j, &n2, &d2), q;
                    int nz1 = 0, nz2 = 0;
                    double t;
                    for (q = 0; q < L1; ++q) if (n1[q] != 0.0) nz1 = 1;
                    for (q = 0; q < L2; ++q) if (n2[q] != 0.0) nz2 = 1;
                    if (!nz1 || !nz2) continue;
                    t = VG(a->Ti, k) + VG(a->Tio, i + ny * k) + VG(b->To, k) + VG(b->Tio, k + nk * j);
                    if (!have) { t0 = t; have = 1; }
                    else if (t != t0) ok = 0;
                }
                Tio[i + ny * j] = t0;
            }
        if (ok) {
            CTRL_TRY(ctrl_sys_mtimes(&r, &a->s, &b->s, ar));
            memset(out, 0, sizeof *out);
            out->s = r;
            out->ny = ny;
            out->nu = nu;
            out->To = dcopy(a->To, ny, ar);
            out->Ti = dcopy(b->Ti, nu, ar);
            out->Tio = Tio;
            if (!out->To || !out->Ti) return CTRL_E_NOMEM;
            return CTRL_OK;
        }
    }
    {
        ctrl_dsys a2, b2;
        CTRL_TRY(both_ss(&a2, &b2, a, b, ar));
        return ss_mtimes(out, &a2, &b2, ar);
    }
}

/* MATLAB scalar expansion for plus: SISO -> SISO*ones(p, m) */
static int expand_ones(ctrl_dsys *out, const ctrl_dsys *a, ctrl_int p, ctrl_int m,
                       ctrl_arena *ar)
{
    ctrl_dsys r = *a;
    ctrl_int i;
    for (i = 1; i < m; ++i) {
        ctrl_dsys t;
        CTRL_TRY(ctrl_dsys_horzcat(&t, &r, a, ar));
        r = t;
    }
    {
        ctrl_dsys row = r;
        for (i = 1; i < p; ++i) {
            ctrl_dsys t;
            CTRL_TRY(ctrl_dsys_vertcat(&t, &r, &row, ar));
            r = t;
        }
    }
    *out = r;
    return CTRL_OK;
}

int ctrl_dsys_plus(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, double sign,
                   ctrl_arena *ar)
{
    ctrl_class cls = top_class(a, b);
    ctrl_int ny = a->ny, nu = a->nu, i, j;
    CTRL_TRY(ctrl_dsys_check(a));
    CTRL_TRY(ctrl_dsys_check(b));
    if (is_siso(a) && (b->ny != 1 || b->nu != 1) && ctrl_dsys_has(a)) {
        ctrl_dsys e;
        CTRL_TRY(expand_ones(&e, a, b->ny, b->nu, ar));
        return ctrl_dsys_plus(out, &e, b, sign, ar);
    }
    if (is_siso(b) && (a->ny != 1 || a->nu != 1) && ctrl_dsys_has(b)) {
        ctrl_dsys e;
        CTRL_TRY(expand_ones(&e, b, a->ny, a->nu, ar));
        return ctrl_dsys_plus(out, a, &e, sign, ar);
    }
    if (!ctrl_dsys_has(a) && !ctrl_dsys_has(b) && (cls != CTRL_CLS_SS || 1)) {
        ctrl_sys r;
        CTRL_TRY(sign > 0 ? ctrl_sys_plus(&r, &a->s, &b->s, ar) : ctrl_sys_minus(&r, &a->s, &b->s, ar));
        ctrl_dsys_wrap(out, &r);
        return CTRL_OK;
    }
    if (is_siso(a) && !is_siso(b)) { ny = b->ny; nu = b->nu; }
    if (cls != CTRL_CLS_SS && a->ny == b->ny && a->nu == b->nu) {
        /* stays tf/zpk when every entry has the same total delay */
        double *Ta = dzeros(ny * nu, ar), *Tb = dzeros(ny * nu, ar);
        int ok = 1;
        if (!Ta || !Tb) return CTRL_E_NOMEM;
        ctrl_dsys_totaldelay(Ta, a);
        ctrl_dsys_totaldelay(Tb, b);
        for (i = 0; i < ny * nu; ++i) if (Ta[i] != Tb[i]) ok = 0;
        if (ok) {
            ctrl_sys r;
            double *To = dzeros(ny, ar), *Ti = dzeros(nu, ar), *Tio = dzeros(ny * nu, ar);
            if (!To || !Ti || !Tio) return CTRL_E_NOMEM;
            CTRL_TRY(sign > 0 ? ctrl_sys_plus(&r, &a->s, &b->s, ar) : ctrl_sys_minus(&r, &a->s, &b->s, ar));
            for (i = 0; i < ny; ++i) To[i] = VG(a->To, i) < VG(b->To, i) ? VG(a->To, i) : VG(b->To, i);
            for (j = 0; j < nu; ++j) Ti[j] = VG(a->Ti, j) < VG(b->Ti, j) ? VG(a->Ti, j) : VG(b->Ti, j);
            for (j = 0; j < nu; ++j)
                for (i = 0; i < ny; ++i) Tio[i + ny * j] = Ta[i + ny * j] - To[i] - Ti[j];
            memset(out, 0, sizeof *out);
            out->s = r;
            out->ny = ny;
            out->nu = nu;
            out->Ti = Ti;
            out->To = To;
            out->Tio = Tio;
            return CTRL_OK;
        }
    }
    {
        ctrl_dsys a2, b2;
        CTRL_TRY(both_ss(&a2, &b2, a, b, ar));
        if (ctrl_dsys_ts(&a2) != ctrl_dsys_ts(&b2)) {
            ctrl_sys r;   /* sample time rules of the plain operation */
            CTRL_TRY(ctrl_sys_plus(&r, &a2.s, &b2.s, ar));
        }
        return ss_plus(out, &a2, &b2, sign, ar);
    }
}

/* kind 0 append, 1 horzcat, 2 vertcat */
static int dcat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, int kind, ctrl_arena *ar)
{
    ctrl_class cls = top_class(a, b);
    ctrl_sys r;
    CTRL_TRY(ctrl_dsys_check(a));
    CTRL_TRY(ctrl_dsys_check(b));
    if (kind == 1 && a->ny != b->ny) return CTRL_E_DIM;
    if (kind == 2 && a->nu != b->nu) return CTRL_E_DIM;
    if (!ctrl_dsys_has(a) && !ctrl_dsys_has(b)) {
        CTRL_TRY(kind == 0 ? ctrl_sys_append(&r, &a->s, &b->s, ar) :
                 kind == 1 ? ctrl_sys_horzcat(&r, &a->s, &b->s, ar) :
                             ctrl_sys_vertcat(&r, &a->s, &b->s, ar));
        ctrl_dsys_wrap(out, &r);
        return CTRL_OK;
    }
    if (cls != CTRL_CLS_SS) {
        /* tf/zpk: the delays that cannot stay on the shared side go to
         * IODelay */
        ctrl_int ny = kind == 1 ? a->ny : a->ny + b->ny, nu = kind == 2 ? a->nu : a->nu + b->nu;
        ctrl_int i, j, ra = kind == 2 ? 0 : 0;
        double *To = dzeros(ny, ar), *Ti = dzeros(nu, ar), *Tio = dzeros(ny * nu, ar);
        (void)ra;
        if (!To || !Ti || !Tio) return CTRL_E_NOMEM;
        CTRL_TRY(kind == 0 ? ctrl_sys_append(&r, &a->s, &b->s, ar) :
                 kind == 1 ? ctrl_sys_horzcat(&r, &a->s, &b->s, ar) :
                             ctrl_sys_vertcat(&r, &a->s, &b->s, ar));
        if (kind == 1) {
            for (i = 0; i < ny; ++i) To[i] = VG(a->To, i) < VG(b->To, i) ? VG(a->To, i) : VG(b->To, i);
            for (j = 0; j < a->nu; ++j) Ti[j] = VG(a->Ti, j);
            for (j = 0; j < b->nu; ++j) Ti[a->nu + j] = VG(b->Ti, j);
            for (j = 0; j < a->nu; ++j)
                for (i = 0; i < ny; ++i)
                    Tio[i + ny * j] = VG(a->Tio, i + ny * j) + VG(a->To, i) - To[i];
            for (j = 0; j < b->nu; ++j)
                for (i = 0; i < ny; ++i)
                    Tio[i + ny * (a->nu + j)] = VG(b->Tio, i + ny * j) + VG(b->To, i) - To[i];
        } else if (kind == 2) {
            for (j = 0; j < nu; ++j) Ti[j] = VG(a->Ti, j) < VG(b->Ti, j) ? VG(a->Ti, j) : VG(b->Ti, j);
            for (i = 0; i < a->ny; ++i) To[i] = VG(a->To, i);
            for (i = 0; i < b->ny; ++i) To[a->ny + i] = VG(b->To, i);
            for (j = 0; j < nu; ++j) {
                for (i = 0; i < a->ny; ++i)
                    Tio[i + ny * j] = VG(a->Tio, i + a->ny * j) + VG(a->Ti, j) - Ti[j];
                for (i = 0; i < b->ny; ++i)
                    Tio[a->ny + i + ny * j] = VG(b->Tio, i + b->ny * j) + VG(b->Ti, j) - Ti[j];
            }
        } else {
            for (i = 0; i < a->ny; ++i) To[i] = VG(a->To, i);
            for (i = 0; i < b->ny; ++i) To[a->ny + i] = VG(b->To, i);
            for (j = 0; j < a->nu; ++j) Ti[j] = VG(a->Ti, j);
            for (j = 0; j < b->nu; ++j) Ti[a->nu + j] = VG(b->Ti, j);
            for (j = 0; j < a->nu; ++j)
                for (i = 0; i < a->ny; ++i) Tio[i + ny * j] = VG(a->Tio, i + a->ny * j);
            for (j = 0; j < b->nu; ++j)
                for (i = 0; i < b->ny; ++i)
                    Tio[a->ny + i + ny * (a->nu + j)] = VG(b->Tio, i + b->ny * j);
        }
        memset(out, 0, sizeof *out);
        out->s = r;
        out->ny = ny;
        out->nu = nu;
        out->Ti = Ti;
        out->To = To;
        out->Tio = Tio;
        return CTRL_OK;
    }
    {
        ctrl_dsys a2, b2;
        CTRL_TRY(both_ss(&a2, &b2, a, b, ar));
        return ss_cat(out, &a2, &b2, kind, ar);
    }
}

int ctrl_dsys_append(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    return dcat(out, a, b, 0, ar);
}

int ctrl_dsys_horzcat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    return dcat(out, a, b, 1, ar);
}

int ctrl_dsys_vertcat(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_arena *ar)
{
    return dcat(out, a, b, 2, ar);
}

int ctrl_dsys_feedback(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b,
                       ctrl_int nfin, const ctrl_int *feedin, ctrl_int nfout,
                       const ctrl_int *feedout, double sign, ctrl_arena *ar)
{
    ctrl_dsys a2, b2;
    CTRL_TRY(ctrl_dsys_check(a));
    CTRL_TRY(ctrl_dsys_check(b));
    if (!feedin) nfin = a->nu;
    if (!feedout) nfout = a->ny;
    if (is_siso(b) && (nfin != 1 || nfout != 1)) {
        ctrl_dsys e;
        if (nfin != nfout) return CTRL_E_DIM;
        CTRL_TRY(expand_diag(&e, b, nfin, ar));
        return ctrl_dsys_feedback(out, a, &e, nfin, feedin, nfout, feedout, sign, ar);
    }
    CTRL_TRY(both_ss(&a2, &b2, a, b, ar));
    if (ctrl_dsys_ts(&a2) != ctrl_dsys_ts(&b2) && ctrl_dsys_ts(&b2) != -1.0 &&
        ctrl_dsys_ts(&a2) != -1.0 && !(ctrl_ss_is_static(&b2.s.ss) && b2.nint == 0))
        return CTRL_E_TS;
    if (ctrl_ss_is_static(&b2.s.ss) && b2.s.ss.Ts != a2.s.ss.Ts) b2.s.ss.Ts = a2.s.ss.Ts;
    return ss_feedback(out, &a2, &b2, nfin, feedin, nfout, feedout, sign, ar);
}

int ctrl_dsys_lft(ctrl_dsys *out, const ctrl_dsys *a, const ctrl_dsys *b, ctrl_int nu,
                  ctrl_int ny, ctrl_arena *ar)
{
    ctrl_dsys a2, b2, r;
    CTRL_TRY(ctrl_dsys_check(a));
    CTRL_TRY(ctrl_dsys_check(b));
    if (nu < 0 || ny < 0) {
        /* MATLAB's default: lower LFT if b is smaller, else upper */
        if (b->nu <= a->ny && b->ny <= a->nu) { nu = b->ny; ny = b->nu; }
        else { nu = a->ny; ny = a->nu; }
    }
    CTRL_TRY(both_ss(&a2, &b2, a, b, ar));
    if (ctrl_ss_is_static(&b2.s.ss) && b2.nint == 0) b2.s.ss.Ts = a2.s.ss.Ts;
    if (ctrl_ss_is_static(&a2.s.ss) && a2.nint == 0) a2.s.ss.Ts = b2.s.ss.Ts;
    if (a2.s.ss.Ts != b2.s.ss.Ts) return CTRL_E_TS;
    CTRL_TRY(ss_lft(&r, &a2, &b2, nu, ny, ar));
    if ((r.ny == 0 || r.nu == 0) && top_class(a, b) != CTRL_CLS_SS) {
        /* no I/O left: MATLAB returns an empty tf/zpk (no delays) */
        ctrl_ss E;
        CTRL_TRY(ctrl_ss_alloc(&E, 0, r.ny, r.nu, r.s.ss.Ts, ar));
        memset(&r, 0, sizeof r);
        r.ny = E.ny;
        r.nu = E.nu;
        ctrl_sys_wrap_ss(&r.s, &E);
    }
    /* tf/zpk operands: back to their class when no internal delay is left */
    if (r.nint == 0 && top_class(a, b) != CTRL_CLS_SS) return ctrl_dsys_convert(out, &r, top_class(a, b), ar);
    *out = r;
    return CTRL_OK;
}

int ctrl_dsys_uminus(ctrl_dsys *out, const ctrl_dsys *a, ctrl_arena *ar)
{
    ctrl_int i, j;
    CTRL_TRY(ctrl_dsys_check(a));
    *out = *a;
    if (a->s.cls != CTRL_CLS_SS || a->nint == 0) {
        CTRL_TRY(ctrl_sys_uminus(&out->s, &a->s, ar));
        return CTRL_OK;
    } else {
        ctrl_ss H;
        CTRL_TRY(ctrl_ss_copy(&H, &a->s.ss, ar));
        for (i = 0; i < a->ny; ++i) {
            for (j = 0; j < H.nx; ++j) H.C[i + CTRL_LD(H.ny) * j] = -H.C[i + CTRL_LD(H.ny) * j];
            for (j = 0; j < H.nu; ++j) H.D[i + CTRL_LD(H.ny) * j] = -H.D[i + CTRL_LD(H.ny) * j];
        }
        ctrl_sys_wrap_ss(&out->s, &H);
    }
    return CTRL_OK;
}

int ctrl_dsys_subsys(ctrl_dsys *out, const ctrl_dsys *a, ctrl_int nr, const ctrl_int *rows,
                     ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    ctrl_int i, j, ni = a->nint;
    ctrl_int *r2 = ctrl_arena_ints(ar, nr + ni + 1), *c2 = ctrl_arena_ints(ar, nc + ni + 1);
    double *Ti = dzeros(nc, ar), *To = dzeros(nr, ar), *Tio = NULL;
    CTRL_TRY(ctrl_dsys_check(a));
    if (!r2 || !c2 || !Ti || !To) return CTRL_E_NOMEM;
    for (i = 0; i < nr; ++i) {
        if (rows[i] < 0 || rows[i] >= a->ny) return CTRL_E_INDEX;
        r2[i] = rows[i];
        To[i] = VG(a->To, rows[i]);
    }
    for (j = 0; j < nc; ++j) {
        if (cols[j] < 0 || cols[j] >= a->nu) return CTRL_E_INDEX;
        c2[j] = cols[j];
        Ti[j] = VG(a->Ti, cols[j]);
    }
    for (i = 0; i < ni; ++i) {
        r2[nr + i] = a->ny + i;
        c2[nc + i] = a->nu + i;
    }
    if (a->s.cls != CTRL_CLS_SS) {
        Tio = dzeros(nr * nc, ar);
        if (!Tio) return CTRL_E_NOMEM;
        for (j = 0; j < nc; ++j)
            for (i = 0; i < nr; ++i) Tio[i + nr * j] = VG(a->Tio, rows[i] + a->ny * cols[j]);
    }
    *out = *a;
    CTRL_TRY(ctrl_sys_subsys(&out->s, &a->s, nr + ni, r2, nc + ni, c2, ar));
    out->ny = nr;
    out->nu = nc;
    out->Ti = Ti;
    out->To = To;
    out->Tio = Tio;
    return CTRL_OK;
}

ctrl_int ctrl_dsys_order(const ctrl_dsys *d, ctrl_arena *ar)
{
    ctrl_int n = -1;
    size_t mark = ctrl_arena_mark(ar);
    ctrl_dsys q;
    if (d->s.cls == CTRL_CLS_SS) return d->s.ss.nx;
    if (ctrl_dsys_to_ss(&q, d, ar) == CTRL_OK) n = q.s.ss.nx;
    ctrl_arena_release(ar, mark);
    return n;
}
