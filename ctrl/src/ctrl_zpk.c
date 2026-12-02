/*
 * ctrl_zpk.c - zero-pole-gain models: storage and the MATLAB R2019b
 * state-space realization (ss(zpk)).
 *
 * SISO realization (reverse-engineered from R2019b reference data,
 * element-wise identical on all 136 proper SISO reference cases):
 *   1. Poles and zeros are grouped into entities (a real value, or a
 *      complex conjugate pair sigma +- j*omega) and sorted by magnitude
 *      (stable sort).
 *   2. Pole entities are visited in that order and each forms a section
 *      that takes zeros from the front of the sorted zero list:
 *      - a real pole takes the first zero if it is real; if it is a
 *        complex pair, the pole joins the next unvisited real pole in a
 *        second-order "real pair" section holding that pair; with no such
 *        pole it waits (deferred) until the front zero is real again, and
 *        the deferred sections are served first, in order, as soon as it is;
 *      - a complex pole pair takes the first zero after which the rest can
 *        still be placed (complex pairs need a complex pole or two real
 *        poles); after a real zero it takes a second one (the first real
 *        zero left) only when the rest would not fit otherwise.
 *   3. Sections, in the order they were formed, make a cascade from the
 *      output (first states) to the input (last state):
 *        real p:        A = p
 *        complex pair:  A = [s w; -w s] (w >= 1) or [s 1; -w^2 s] (w < 1)
 *        real pair:     A = [p1 1; 0 p2]
 *      B = [0 .. 0 b]', C = c0 / b with b = sqrt(norm(c0)), where c0 is
 *      the output row that gives the section's numerator for b = 1 and D
 *      is 1 when the section has as many zeros as poles, else 0.
 *   4. The gain k multiplies C and D; finally B and C are balanced by
 *      2^c, c = round(log2(norm(B,1)/norm(C,1))/2). A zero gain gives a
 *      static zero model.
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_zpk.h"
#include "ctrl/ctrl_tf.h"
#include "ctrl_internal.h"

/* ======================================================================
 * storage
 * ==================================================================== */

static int conj_paired(const ctrl_cplx *v, ctrl_int n, ctrl_arena *ar)
{
    ctrl_int i, j, *used;
    size_t mark = ctrl_arena_mark(ar);
    used = ctrl_arena_ints(ar, n);
    if (!used) return CTRL_E_NOMEM;
    for (i = 0; i < n; ++i) used[i] = 0;
    for (i = 0; i < n; ++i) {
        double tol;
        if (used[i] || v[i].im == 0.0) continue;
        used[i] = 1;
        tol = 1e3 * 2.220446049250313e-16 * (fabs(v[i].re) + fabs(v[i].im));
        for (j = 0; j < n; ++j)
            if (!used[j] && fabs(v[j].re - v[i].re) <= tol && fabs(v[j].im + v[i].im) <= tol)
                break;
        if (j == n) { ctrl_arena_release(ar, mark); return CTRL_E_ARG; }
        used[j] = 1;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

int ctrl_zpk_create(ctrl_zpk *h, ctrl_int ny, ctrl_int nu,
                    const ctrl_int *nz, const ctrl_cplx *z,
                    const ctrl_int *np, const ctrl_cplx *p,
                    const double *k, double Ts, ctrl_arena *ar)
{
    ctrl_int ne = ny * nu, e, tz = 0, tp = 0;
    if (!h || ny < 0 || nu < 0 || (ne > 0 && (!nz || !np || !k))) return CTRL_E_ARG;
    h->ny = ny; h->nu = nu; h->Ts = Ts;
    h->nz = ctrl_arena_ints(ar, ne);
    h->np = ctrl_arena_ints(ar, ne);
    h->zoff = ctrl_arena_ints(ar, ne);
    h->poff = ctrl_arena_ints(ar, ne);
    h->k = ctrl_arena_doubles(ar, ne);
    if (!h->nz || !h->np || !h->zoff || !h->poff || !h->k) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) {
        if (nz[e] < 0 || np[e] < 0) return CTRL_E_ARG;
        h->nz[e] = nz[e]; h->np[e] = np[e];
        h->zoff[e] = tz; h->poff[e] = tp;
        tz += nz[e]; tp += np[e];
        h->k[e] = k[e];
    }
    h->z = ctrl_arena_cplx(ar, tz);
    h->p = ctrl_arena_cplx(ar, tp);
    if (!h->z || !h->p) return CTRL_E_NOMEM;
    if (tz) memcpy(h->z, z, (size_t)tz * sizeof(ctrl_cplx));
    if (tp) memcpy(h->p, p, (size_t)tp * sizeof(ctrl_cplx));
    for (e = 0; e < ne; ++e) {
        CTRL_TRY(conj_paired(h->z + h->zoff[e], h->nz[e], ar));
        CTRL_TRY(conj_paired(h->p + h->poff[e], h->np[e], ar));
    }
    return CTRL_OK;
}

int ctrl_zpk_is_improper(const ctrl_zpk *h)
{
    ctrl_int e;
    for (e = 0; e < h->ny * h->nu; ++e)
        if (h->k[e] != 0.0 && h->nz[e] > h->np[e]) return 1;
    return 0;
}

/* ======================================================================
 * SISO realization
 * ==================================================================== */

typedef struct {
    int cplx;          /* 0: real value re; 1: pair re +- j*im (im > 0) */
    double re, im;
} zent;

/* entities in input order: complex values matched with the remaining
 * complex value closest to their conjugate */
static ctrl_int entities(const ctrl_cplx *v, ctrl_int n, zent *out, ctrl_int *used)
{
    ctrl_int i, j, best, m = 0;
    for (i = 0; i < n; ++i) used[i] = 0;
    for (i = 0; i < n; ++i) {
        if (used[i]) continue;
        used[i] = 1;
        if (v[i].im != 0.0) {
            double bd = HUGE_VAL;
            best = -1;
            for (j = 0; j < n; ++j) {
                double d;
                if (used[j] || v[j].im == 0.0) continue;
                d = hypot(v[j].re - v[i].re, v[j].im + v[i].im);
                if (d < bd) { bd = d; best = j; }
            }
            if (best >= 0) used[best] = 1;
            out[m].cplx = 1; out[m].re = v[i].re; out[m].im = fabs(v[i].im);
        } else {
            out[m].cplx = 0; out[m].re = v[i].re; out[m].im = 0.0;
        }
        ++m;
    }
    return m;
}

static double ent_mag(const zent *e)
{
    return e->cplx ? hypot(e->re, e->im) : fabs(e->re);
}

/* stable insertion sort by magnitude */
static void sort_ents(zent *e, ctrl_int m)
{
    ctrl_int i, j;
    for (i = 1; i < m; ++i) {
        zent t = e[i];
        double mt = ent_mag(&t);
        j = i - 1;
        while (j >= 0 && ent_mag(&e[j]) > mt) { e[j + 1] = e[j]; --j; }
        e[j + 1] = t;
    }
}

/* one cascade section: n = 1 or 2 states */
typedef struct {
    ctrl_int n;
    double A[4];       /* column-major n-by-n */
    double B[2], C[2], D;
} zsec;

static void finish_section(zsec *s, const double *c0)
{
    double nrm = s->n == 1 ? fabs(c0[0]) : hypot(c0[0], c0[1]);
    double b = sqrt(nrm);
    ctrl_int i;
    if (b == 0.0) b = 1.0;
    for (i = 0; i < s->n; ++i) { s->B[i] = 0.0; s->C[i] = c0[i] / b; }
    s->B[s->n - 1] = b;
}

static void sec_real(zsec *s, double p, int nzero, double z)
{
    double c0[1];
    s->n = 1;
    s->A[0] = p;
    if (nzero == 0) { c0[0] = 1.0; s->D = 0.0; }
    else            { c0[0] = p - z; s->D = 1.0; }
    finish_section(s, c0);
}

/* zero data for a second-order section: count 0, 1 (real z1) or 2 (z1,z2
 * real, or the pair z1 +- j*z2im when cplx) */
typedef struct { int count, cplx; double z1, z2, im; } zdat;

static void quad_from_zeros(const zdat *zd, double *n1, double *n0)
{
    if (zd->cplx) { *n1 = -(zd->z1 + zd->z1); *n0 = zd->z1 * zd->z1 + zd->im * zd->im; }
    else          { *n1 = -(zd->z1 + zd->z2); *n0 = zd->z1 * zd->z2; }
}

static void sec_complex(zsec *s, double sg, double w, const zdat *zd)
{
    int small = w < 1.0;
    double c0[2];
    s->n = 2;
    if (small) { s->A[0] = sg; s->A[1] = -w * w; s->A[2] = 1.0; s->A[3] = sg; }
    else       { s->A[0] = sg; s->A[1] = -w;     s->A[2] = w;   s->A[3] = sg; }
    if (zd->count == 0) {
        c0[0] = small ? 1.0 : 1.0 / w; c0[1] = 0.0; s->D = 0.0;
    } else if (zd->count == 1) {
        c0[0] = small ? (sg - zd->z1) : (sg - zd->z1) / w; c0[1] = 1.0; s->D = 0.0;
    } else {
        double n1, n0, r1, r0;
        quad_from_zeros(zd, &n1, &n0);
        r1 = n1 - (-2.0 * sg);
        r0 = n0 - (sg * sg + w * w);
        c0[0] = small ? (r0 + sg * r1) : (r0 + sg * r1) / w;
        c0[1] = r1;
        s->D = 1.0;
    }
    finish_section(s, c0);
}

static void sec_realpair(zsec *s, double p1, double p2, const zdat *zd)
{
    double n1, n0, r1, r0, c0[2];
    s->n = 2;
    s->A[0] = p1; s->A[1] = 0.0; s->A[2] = 1.0; s->A[3] = p2;
    quad_from_zeros(zd, &n1, &n0);
    r1 = n1 - (-(p1 + p2));
    r0 = n0 - p1 * p2;
    c0[0] = r0 + p1 * r1;
    c0[1] = r1;
    s->D = 1.0;
    finish_section(s, c0);
}

static double matlab_round(double x)
{
    return x >= 0.0 ? floor(x + 0.5) : -floor(-x + 0.5);
}

/* ---- section plan (step 2) ---------------------------------------- */

typedef struct {
    const zent *pe, *ze;
    ctrl_int mp, mz;
    ctrl_int *zused, *pused, *partner, *seqs, *defq;
    ctrl_int ns, dq0, ndq;     /* sections formed; deferred queue [dq0, ndq) */
    zdat *att;
} zplan;

/* can nc complex zero pairs and nr real zeros be placed on cf free complex
 * poles, c1 complex sections with one real slot left and rf real poles? */
static int zfit(ctrl_int nc, ctrl_int nr, ctrl_int cf, ctrl_int c1, ctrl_int rf)
{
    ctrl_int x;
    for (x = 0; x <= nc && x <= cf; ++x) {
        ctrl_int pairs = nc - x;
        if (2 * pairs > rf) continue;
        if (nr <= 2 * (cf - x) + c1 + (rf - 2 * pairs)) return 1;
    }
    return 0;
}

/* do the unused zeros (except skipz) fit on the unvisited and deferred
 * poles plus c1 single real slots? */
static int rest_fit(const zplan *P, ctrl_int skipz, ctrl_int c1)
{
    ctrl_int q, i, nc = 0, nr = 0, cf = 0, rf = P->ndq - P->dq0;
    for (q = 0; q < P->mz; ++q) {
        if (P->zused[q] || q == skipz) continue;
        if (P->ze[q].cplx) ++nc; else ++nr;
    }
    for (i = 0; i < P->mp; ++i) {
        if (P->pused[i]) continue;
        if (P->pe[i].cplx) ++cf; else ++rf;
    }
    return zfit(nc, nr, cf, c1, rf);
}

static void attach(zdat *a, const zent *z)
{
    if (z->cplx)            { a->count = 2; a->cplx = 1; a->z1 = z->re; a->im = z->im; }
    else if (a->count == 0) { a->count = 1; a->z1 = z->re; }
    else                    { a->count = 2; a->z2 = z->re; }
}

/* first unused zero (real ones only if real_only); -1 if none */
static ctrl_int zfront(const zplan *P, int real_only)
{
    ctrl_int q;
    for (q = 0; q < P->mz; ++q)
        if (!P->zused[q] && (!real_only || !P->ze[q].cplx)) return q;
    return -1;
}

/* section for pole i with zero q (-1: none) */
static void take(zplan *P, ctrl_int i, ctrl_int q)
{
    if (q >= 0) { P->zused[q] = 1; attach(&P->att[i], &P->ze[q]); }
    P->seqs[P->ns++] = i;
}

static void serve_deferred(zplan *P)
{
    while (P->dq0 < P->ndq) {
        ctrl_int q = zfront(P, 0);
        if (q >= 0 && P->ze[q].cplx) return;
        take(P, P->defq[P->dq0++], q);
    }
}

static void zplan_run(zplan *P)
{
    ctrl_int i, j, q;
    for (i = 0; i < P->mp; ++i) {
        if (P->pused[i]) continue;
        P->pused[i] = 1;
        if (!P->pe[i].cplx) {
            q = zfront(P, 0);
            if (q >= 0 && P->ze[q].cplx) {
                for (j = i + 1; j < P->mp; ++j)
                    if (!P->pused[j] && !P->pe[j].cplx) break;
                if (j == P->mp) { P->defq[P->ndq++] = i; continue; }
                P->pused[j] = 1;
                P->partner[i] = j;
            }
            take(P, i, q);
        } else {
            ctrl_int pick = -1;
            for (q = 0; q < P->mz && pick < 0; ++q)
                if (!P->zused[q] && rest_fit(P, q, P->ze[q].cplx ? 0 : 1)) pick = q;
            if (pick >= 0) {
                P->zused[pick] = 1;
                attach(&P->att[i], &P->ze[pick]);
                if (!P->ze[pick].cplx && !rest_fit(P, -1, 0)) {
                    q = zfront(P, 1);
                    if (q >= 0) { P->zused[q] = 1; attach(&P->att[i], &P->ze[q]); }
                }
            }
            P->seqs[P->ns++] = i;
        }
        serve_deferred(P);
    }
    while (P->dq0 < P->ndq) take(P, P->defq[P->dq0++], zfront(P, 1));
}

/* Realize entry e of h as an explicit ss (allocated in ar). */
static int zpk_siso(ctrl_ss *out, const ctrl_zpk *h, ctrl_int e, ctrl_arena *ar)
{
    ctrl_int nzv = h->nz[e], npv = h->np[e], mp, mz, i, q, K, n, off;
    const ctrl_cplx *zv = h->z + h->zoff[e], *pv = h->p + h->poff[e];
    zent *pe, *ze;
    ctrl_int *used, *zused, *pused, *partner, *defq, *seqs;
    zdat *att;
    zsec *secs;
    zplan P;
    double k = h->k[e], nb, nc, c, sc, prodD;
    size_t mark;
    int st = CTRL_OK;

    if (k == 0.0) return ctrl_ss_alloc(out, 0, 1, 1, h->Ts, ar);   /* D = 0 */
    if (nzv > npv) return CTRL_E_NOTIMPL;
    mark = ctrl_arena_mark(ar);
    pe = (zent *)ctrl_arena_alloc(ar, (size_t)(npv + 1) * sizeof(zent));
    ze = (zent *)ctrl_arena_alloc(ar, (size_t)(nzv + 1) * sizeof(zent));
    used = ctrl_arena_ints(ar, npv + nzv + 1);
    zused = ctrl_arena_ints(ar, nzv + 1);
    pused = ctrl_arena_ints(ar, npv + 1);
    partner = ctrl_arena_ints(ar, npv + 1);   /* -1 none, else real pair partner */
    defq = ctrl_arena_ints(ar, npv + 1);
    seqs = ctrl_arena_ints(ar, npv + 1);
    att = (zdat *)ctrl_arena_alloc(ar, (size_t)(npv + 1) * sizeof(zdat));
    secs = (zsec *)ctrl_arena_alloc(ar, (size_t)(npv + 1) * sizeof(zsec));
    if (!pe || !ze || !used || !zused || !pused || !partner || !defq || !seqs || !att || !secs) {
        ctrl_arena_release(ar, mark);
        return CTRL_E_NOMEM;
    }
    mp = entities(pv, npv, pe, used);
    mz = entities(zv, nzv, ze, used);
    sort_ents(pe, mp);
    sort_ents(ze, mz);
    for (i = 0; i < mp; ++i) {
        pused[i] = 0;
        partner[i] = -1;
        att[i].count = 0; att[i].cplx = 0; att[i].z1 = att[i].z2 = att[i].im = 0.0;
    }
    for (q = 0; q < mz; ++q) zused[q] = 0;
    P.pe = pe; P.ze = ze; P.mp = mp; P.mz = mz;
    P.zused = zused; P.pused = pused; P.partner = partner; P.seqs = seqs; P.defq = defq;
    P.ns = 0; P.dq0 = 0; P.ndq = 0; P.att = att;
    zplan_run(&P);
    for (q = 0; q < mz; ++q)
        if (!zused[q]) { ctrl_arena_release(ar, mark); return CTRL_E_NOTIMPL; }
    K = P.ns;
    n = 0;
    for (q = 0; q < K; ++q) {
        i = seqs[q];
        if (partner[i] >= 0) {
            sec_realpair(&secs[q], pe[i].re, pe[partner[i]].re, &att[i]);
        } else if (!pe[i].cplx) {
            sec_real(&secs[q], pe[i].re, att[i].count, att[i].z1);
        } else {
            sec_complex(&secs[q], pe[i].re, pe[i].im, &att[i]);
        }
        n += secs[q].n;
    }
    st = ctrl_ss_alloc(out, n, 1, 1, h->Ts, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    /* cascade: sections top (output) .. bottom (input) */
    off = 0;
    for (q = 0; q < K; ++q) {
        zsec *s = &secs[q];
        ctrl_int r, cc, offj = off + s->n, jj;
        for (cc = 0; cc < s->n; ++cc)
            for (r = 0; r < s->n; ++r)
                out->A[(off + r) + (off + cc) * n] = s->A[r + cc * s->n];
        prodD = 1.0;
        for (jj = q + 1; jj < K; ++jj) {
            zsec *t = &secs[jj];
            for (cc = 0; cc < t->n; ++cc)
                for (r = 0; r < s->n; ++r)
                    out->A[(off + r) + (offj + cc) * n] = s->B[r] * t->C[cc] * prodD;
            prodD *= t->D;
            offj += t->n;
        }
        for (r = 0; r < s->n; ++r) out->B[off + r] = s->B[r] * prodD;
        off += s->n;
    }
    prodD = 1.0;
    off = 0;
    for (q = 0; q < K; ++q) {
        ctrl_int r;
        for (r = 0; r < secs[q].n; ++r) out->C[off + r] = prodD * secs[q].C[r];
        prodD *= secs[q].D;
        off += secs[q].n;
    }
    out->D[0] = prodD;
    /* gain and final power-of-2 balance of B and C */
    nb = 0.0; nc = 0.0;
    for (i = 0; i < n; ++i) { out->C[i] *= k; nb += fabs(out->B[i]); nc += fabs(out->C[i]); }
    out->D[0] *= k;
    c = (nc == 0.0 || n == 0) ? 0.0 : matlab_round(0.5 * log2(nb / nc));
    sc = ldexp(1.0, (int)c);
    for (i = 0; i < n; ++i) { out->B[i] /= sc; out->C[i] *= sc; }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

/* ======================================================================
 * MIMO realization
 * ==================================================================== */

static int same_poles(const ctrl_zpk *h, ctrl_int e1, ctrl_int e2)
{
    ctrl_int i;
    const ctrl_cplx *a = h->p + h->poff[e1], *b = h->p + h->poff[e2];
    if (h->np[e1] != h->np[e2]) return 0;
    for (i = 0; i < h->np[e1]; ++i)
        if (a[i].re != b[i].re || a[i].im != b[i].im) return 0;
    return 1;
}

/* real polynomial (descending) from roots; out has n+1 entries */
static void poly_from_roots(const ctrl_cplx *r, ctrl_int n, double scale, double *out,
                            ctrl_cplx *work)
{
    ctrl_int i, j;
    work[0].re = 1.0; work[0].im = 0.0;
    for (i = 1; i <= n; ++i) { work[i].re = 0.0; work[i].im = 0.0; }
    for (i = 0; i < n; ++i)
        for (j = i + 1; j >= 1; --j) {
            double re = work[j].re - (r[i].re * work[j - 1].re - r[i].im * work[j - 1].im);
            double im = work[j].im - (r[i].re * work[j - 1].im + r[i].im * work[j - 1].re);
            work[j].re = re; work[j].im = im;
        }
    for (i = 0; i <= n; ++i) out[i] = scale * work[i].re;
}

/* "lines" = columns (rowwise = 0) or rows (rowwise = 1) of h. In a line,
 * entries with nonzero gain and identical pole lists form a group. */
static ctrl_int line_groups(const ctrl_zpk *h, ctrl_int line, int rowwise, ctrl_int *grp,
                            ctrl_int *states)
{
    ctrl_int nmem = rowwise ? h->nu : h->ny, r, q, ng = 0;
    ctrl_int rep[256];
    *states = 0;
    if (nmem > 256) return -1;
    for (r = 0; r < nmem; ++r) {
        ctrl_int e = rowwise ? (line + r * h->ny) : (r + line * h->ny);
        grp[r] = -1;
        if (h->k[e] == 0.0) continue;
        for (q = 0; q < ng; ++q) if (same_poles(h, rep[q], e)) break;
        if (q == ng) { rep[ng++] = e; *states += h->np[e]; }
        grp[r] = q;
    }
    return ng;
}

/* copy a block model (ny_b x nu_b) into out at state offset off, mapping
 * its outputs/inputs to rows[] / cols[] of out */
static void place(ctrl_ss *out, const ctrl_ss *b, ctrl_int off, const ctrl_int *rows,
                  const ctrl_int *cols)
{
    ctrl_int i, j, N = out->nx, n = b->nx;
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i)
            out->A[(off + i) + (off + j) * N] = b->A[i + j * n];
    for (j = 0; j < b->nu; ++j)
        for (i = 0; i < n; ++i)
            out->B[(off + i) + cols[j] * N] = b->B[i + j * n];
    for (j = 0; j < n; ++j)
        for (i = 0; i < b->ny; ++i)
            out->C[rows[i] + (off + j) * out->ny] = b->C[i + j * b->ny];
    for (j = 0; j < b->nu; ++j)
        for (i = 0; i < b->ny; ++i)
            out->D[rows[i] + cols[j] * out->ny] = b->D[i + j * b->ny];
}

int ctrl_zpk_to_tf(ctrl_tf *g, const ctrl_zpk *h, ctrl_arena *ar)
{
    /* tf(zpk): num = k*poly(z), den = poly(p) per entry */
    ctrl_int ne = h->ny * h->nu, e, tn = 0, td = 0, mx = 0, pn = 0, pd = 0;
    ctrl_int *nl, *dl;
    double *nc, *dc;
    ctrl_cplx *wk;
    for (e = 0; e < ne; ++e) {
        tn += h->nz[e] + 1; td += h->np[e] + 1;
        if (h->nz[e] > mx) mx = h->nz[e];
        if (h->np[e] > mx) mx = h->np[e];
    }
    nl = ctrl_arena_ints(ar, ne);
    dl = ctrl_arena_ints(ar, ne);
    nc = ctrl_arena_doubles(ar, tn);
    dc = ctrl_arena_doubles(ar, td);
    wk = ctrl_arena_cplx(ar, mx + 1);
    if (!nl || !dl || !nc || !dc || !wk) return CTRL_E_NOMEM;
    for (e = 0; e < ne; ++e) {
        nl[e] = h->nz[e] + 1;
        dl[e] = h->np[e] + 1;
        poly_from_roots(h->z + h->zoff[e], h->nz[e], h->k[e], nc + pn, wk);
        poly_from_roots(h->p + h->poff[e], h->np[e], 1.0, dc + pd, wk);
        pn += nl[e]; pd += dl[e];
    }
    return ctrl_tf_create(g, h->ny, h->nu, nl, nc, dl, dc, h->Ts, ar);
}

int ctrl_zpk_to_ss(ctrl_ss *out, const ctrl_zpk *h, ctrl_arena *ar)
{
    ctrl_int ny = h->ny, nu = h->nu, oc = 0, orow = 0, s, ng, l, q, r, off = 0;
    ctrl_int grp[256], rows[256], cols[256];
    int rows_common = 1, rowwise, st = CTRL_OK;
    size_t mark;
    if (ny > 256 || nu > 256) return CTRL_E_ARG;
    if (ctrl_zpk_is_improper(h)) {
        /* descriptor result: only order and I/O must match MATLAB, so go
         * through the tf form (proper part + polynomial chains). The tf is
         * built twice so that the result can be allocated below the
         * scratch memory. */
        ctrl_tf g;
        ctrl_ss tmp;
        ctrl_int order;
        mark = ctrl_arena_mark(ar);
        st = ctrl_zpk_to_tf(&g, h, ar);
        order = (st == CTRL_OK) ? ctrl_tf_order_ar(&g, ar) : -1;
        ctrl_arena_release(ar, mark);
        if (order < 0) return st != CTRL_OK ? st : CTRL_E_NOMEM;
        CTRL_TRY(ctrl_ss_alloc_e(out, order, ny, nu, h->Ts, 1, ar));
        mark = ctrl_arena_mark(ar);
        st = ctrl_zpk_to_tf(&g, h, ar);
        if (st == CTRL_OK) st = ctrl_tf_to_ss(&tmp, &g, ar);
        if (st == CTRL_OK && tmp.nx == order) {
            ctrl_int n = order;
            memcpy(out->A, tmp.A, (size_t)(n * n) * sizeof(double));
            memcpy(out->E, tmp.E, (size_t)(n * n) * sizeof(double));
            memcpy(out->B, tmp.B, (size_t)(n * nu) * sizeof(double));
            memcpy(out->C, tmp.C, (size_t)(ny * n) * sizeof(double));
            memcpy(out->D, tmp.D, (size_t)(ny * nu) * sizeof(double));
        } else if (st == CTRL_OK) {
            st = CTRL_E_DIM;
        }
        ctrl_arena_release(ar, mark);
        return st;
    }
    for (l = 0; l < nu; ++l) { if (line_groups(h, l, 0, grp, &s) < 0) return CTRL_E_ARG; oc += s; }
    for (l = 0; l < ny; ++l) {
        ng = line_groups(h, l, 1, grp, &s);
        if (ng < 0) return CTRL_E_ARG;
        if (ng > 1) rows_common = 0;
        orow += s;
    }
    rowwise = rows_common && orow < oc;
    CTRL_TRY(ctrl_ss_alloc(out, rowwise ? orow : oc, ny, nu, h->Ts, ar));
    for (l = 0; l < (rowwise ? ny : nu) && st == CTRL_OK; ++l) {
        ng = line_groups(h, l, rowwise, grp, &s);
        for (q = 0; q < ng && st == CTRL_OK; ++q) {
            ctrl_int nm = 0, mem[256] = {0};
            ctrl_ss b;
            for (r = 0; r < (rowwise ? nu : ny); ++r) if (grp[r] == q) mem[nm++] = r;
            mark = ctrl_arena_mark(ar);
            if (nm == 1) {
                ctrl_int e = rowwise ? (l + mem[0] * ny) : (mem[0] + l * ny);
                st = zpk_siso(&b, h, e, ar);
                rows[0] = rowwise ? l : mem[0];
                cols[0] = rowwise ? mem[0] : l;
            } else {
                /* shared poles: realize the group through its tf form
                 * (same order and I/O as MATLAB; scaling may differ) */
                ctrl_tf g;
                ctrl_int *nl, *dl, m, e0, i;
                double *nc, *dc;
                ctrl_cplx *wk;
                e0 = rowwise ? (l + mem[0] * ny) : (mem[0] + l * ny);
                m = h->np[e0];
                nl = ctrl_arena_ints(ar, nm);
                dl = ctrl_arena_ints(ar, nm);
                nc = ctrl_arena_doubles(ar, nm * (m + 1));
                dc = ctrl_arena_doubles(ar, nm * (m + 1));
                wk = ctrl_arena_cplx(ar, m + 1);
                if (!nl || !dl || !nc || !dc || !wk) { st = CTRL_E_NOMEM; break; }
                for (i = 0; i < nm; ++i) {
                    ctrl_int e = rowwise ? (l + mem[i] * ny) : (mem[i] + l * ny);
                    nl[i] = h->nz[e] + 1;
                    dl[i] = m + 1;
                    poly_from_roots(h->z + h->zoff[e], h->nz[e], h->k[e], nc + i * (m + 1), wk);
                    poly_from_roots(h->p + h->poff[e], m, 1.0, dc + i * (m + 1), wk);
                }
                /* compact the numerators (lengths differ) */
                {
                    ctrl_int pos = 0;
                    for (i = 0; i < nm; ++i) {
                        memmove(nc + pos, nc + i * (m + 1), (size_t)nl[i] * sizeof(double));
                        pos += nl[i];
                    }
                }
                st = ctrl_tf_create(&g, rowwise ? 1 : nm, rowwise ? nm : 1, nl, nc, dl, dc,
                                    h->Ts, ar);
                if (st == CTRL_OK) st = ctrl_tf_to_ss(&b, &g, ar);
                for (i = 0; i < nm; ++i) {
                    rows[i] = rowwise ? l : mem[i];
                    cols[i] = rowwise ? mem[i] : l;
                }
                if (rowwise) { ctrl_int one = l; rows[0] = one; }
                else { cols[0] = l; }
            }
            if (st == CTRL_OK) {
                place(out, &b, off, rows, cols);
                off += b.nx;
            }
            ctrl_arena_release(ar, mark);
        }
    }
    return st;
}
