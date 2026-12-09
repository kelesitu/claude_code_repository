/*
 * ctrl_lft.c - genss / uss as LFTs, block values and connect
 * (see ctrl/ctrl_lft.h).
 *
 * Every operation is a "link": the M matrices of the operands are
 * appended (states in operand order, as MATLAB), their external channels
 * are connected by static selection matrices and the block channels pass
 * through unchanged.
 */
#include <string.h>
#include "ctrl/ctrl_lft.h"
#include "ctrl/ctrl_robust.h"
#include "ctrl_internal.h"

ctrl_int ctrl_lft_nz(const ctrl_lft *g)
{
    ctrl_int q, n = 0;
    for (q = 0; q < g->nocc; ++q) n += g->blk[g->occ[q]].nu;
    return n;
}

ctrl_int ctrl_lft_nw(const ctrl_lft *g)
{
    ctrl_int q, n = 0;
    for (q = 0; q < g->nocc; ++q) n += g->blk[g->occ[q]].ny;
    return n;
}

int ctrl_lft_has_tunable(const ctrl_lft *g)
{
    ctrl_int b;
    for (b = 0; b < g->nblk; ++b)
        if (g->blk[b].type != CTRL_BLK_ULTIDYN && g->blk[b].type != CTRL_BLK_DELAY) return 1;
    return 0;
}

int ctrl_lft_has_delay(const ctrl_lft *g)
{
    ctrl_int b;
    for (b = 0; b < g->nblk; ++b)
        if (g->blk[b].type == CTRL_BLK_DELAY) return 1;
    return 0;
}

/* the same block: equal ids; delay blocks: equal delays */
static int same_block(const ctrl_block *a, const ctrl_block *b)
{
    if (a->type == CTRL_BLK_DELAY || b->type == CTRL_BLK_DELAY)
        return a->type == b->type && a->value[0] == b->value[0];
    return a->id == b->id;
}

int ctrl_lft_has_uncertain(const ctrl_lft *g)
{
    ctrl_int b;
    for (b = 0; b < g->nblk; ++b)
        if (g->blk[b].type == CTRL_BLK_ULTIDYN) return 1;
    return 0;
}

int ctrl_lft_class(const ctrl_lft *g)
{
    int k = g->kind;
    if (ctrl_lft_has_tunable(g)) k = CTRL_LFT_GENSS;
    else if (ctrl_lft_has_uncertain(g) && k < CTRL_LFT_USS) k = CTRL_LFT_USS;
    return k;
}

int ctrl_lft_from_ss(ctrl_lft *out, const ctrl_ss *s, ctrl_arena *ar)
{
    CTRL_TRY(ctrl_ss_copy(&out->M, s, ar));
    out->ny = s->ny; out->nu = s->nu;
    out->nblk = 0; out->blk = NULL;
    out->nocc = 0; out->occ = NULL;
    out->kind = 0;
    return CTRL_OK;
}

static int copy_block(ctrl_block *dst, const ctrl_block *src, ctrl_arena *ar)
{
    ctrl_int n = src->ny * src->nu;
    *dst = *src;
    dst->value = ctrl_arena_doubles(ar, n);
    if (!dst->value) return CTRL_E_NOMEM;
    memcpy(dst->value, src->value, (size_t)n * sizeof(double));
    if (src->offset) {
        dst->offset = ctrl_arena_doubles(ar, n);
        if (!dst->offset) return CTRL_E_NOMEM;
        memcpy(dst->offset, src->offset, (size_t)n * sizeof(double));
    }
    return CTRL_OK;
}

int ctrl_lft_block(ctrl_lft *out, ctrl_blktype type, ctrl_int id, ctrl_int ny, ctrl_int nu,
                   const double *value, double Ts, ctrl_arena *ar)
{
    /* M: [y; z] = [0 I_ny; I_nu 0] [u; w] */
    ctrl_int i, P = ny + nu, Q = nu + ny;
    ctrl_block b;
    double *v;
    if (ny < 0 || nu < 0) return CTRL_E_ARG;
    CTRL_TRY(ctrl_ss_alloc(&out->M, 0, P, Q, Ts, ar));
    for (i = 0; i < ny; ++i) out->M.D[i + (nu + i) * P] = 1.0;
    for (i = 0; i < nu; ++i) out->M.D[(ny + i) + i * P] = 1.0;
    out->ny = ny; out->nu = nu;
    v = ctrl_arena_doubles(ar, ny * nu);
    if (!v) return CTRL_E_NOMEM;
    if (value) memcpy(v, value, (size_t)(ny * nu) * sizeof(double));
    else {
        memset(v, 0, (size_t)(ny * nu) * sizeof(double));
        if (type == CTRL_BLK_AP) for (i = 0; i < ny && i < nu; ++i) v[i + i * ny] = 1.0;
    }
    b.type = type; b.id = id; b.ny = ny; b.nu = nu; b.value = v; b.offset = NULL;
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, sizeof(ctrl_block));
    out->occ = ctrl_arena_ints(ar, 1);
    if (!out->blk || !out->occ) return CTRL_E_NOMEM;
    out->blk[0] = b;
    out->nblk = 1;
    out->occ[0] = 0;
    out->nocc = 1;
    out->kind = type == CTRL_BLK_ULTIDYN ? CTRL_LFT_USS : CTRL_LFT_GENSS;
    return CTRL_OK;
}

/* union of blocks by id; occ_map gets the union index of each source
 * occurrence (sources in order) */
static int merge_blocks(ctrl_lft *out, ctrl_int n, const ctrl_lft *items, ctrl_arena *ar)
{
    ctrl_int b, q, i, tb = 0, to = 0, k;
    for (b = 0; b < n; ++b) { tb += items[b].nblk; to += items[b].nocc; }
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(tb > 0 ? tb : 1) * sizeof(ctrl_block));
    out->occ = ctrl_arena_ints(ar, to);
    if (!out->blk || !out->occ) return CTRL_E_NOMEM;
    out->nblk = 0;
    out->nocc = 0;
    for (b = 0; b < n; ++b)
        for (q = 0; q < items[b].nocc; ++q) {
            const ctrl_block *src = &items[b].blk[items[b].occ[q]];
            for (k = 0; k < out->nblk; ++k)
                if (same_block(&out->blk[k], src)) break;
            if (k == out->nblk) {
                CTRL_TRY(copy_block(&out->blk[k], src, ar));
                ++out->nblk;
            } else {
                const ctrl_block *u = &out->blk[k];
                if (u->type != src->type || u->ny != src->ny || u->nu != src->nu) return CTRL_E_ARG;
                for (i = 0; i < u->ny * u->nu; ++i)
                    if (u->value[i] != src->value[i]) return CTRL_E_ARG;   /* same name, different value */
            }
            out->occ[out->nocc++] = k;
        }
    return CTRL_OK;
}

/* Generic link of n LFTs (see file comment). Matrices act on the external
 * channels only: Mx (mu-by-py), Nx (mu-by-nv), Qx (nzo-by-py),
 * Rx (nzo-by-nv) where mu/py are the summed external input/output sizes.
 * NULL matrices are zero. */
static int lft_link(ctrl_lft *out, ctrl_int n, const ctrl_lft *items, ctrl_int nv, ctrl_int nzo,
                    const double *Mx, const double *Nx, const double *Qx, const double *Rx,
                    int simplify, ctrl_arena *ar)
{
    ctrl_int b, i, j, mu = 0, py = 0, NW = 0, NZ = 0, mP, pP, nin, nout;
    ctrl_int *pu, *pw, *py_, *pz, *eu, *ey, wofs, zofs;
    double *M, *N, *Q, *R;
    ctrl_ss P, res;
    size_t mark;
    int st;
    for (b = 0; b < n; ++b) {
        mu += items[b].nu; py += items[b].ny;
        NW += ctrl_lft_nw(&items[b]); NZ += ctrl_lft_nz(&items[b]);
    }
    mP = mu + NW; pP = py + NZ;
    nin = nv + NW; nout = nzo + NZ;
    CTRL_TRY(merge_blocks(out, n, items, ar));
    mark = ctrl_arena_mark(ar);
    pu = ctrl_arena_ints(ar, n); pw = ctrl_arena_ints(ar, n);
    py_ = ctrl_arena_ints(ar, n); pz = ctrl_arena_ints(ar, n);
    eu = ctrl_arena_ints(ar, n); ey = ctrl_arena_ints(ar, n);
    M = ctrl_arena_doubles(ar, CTRL_LD(mP) * pP);
    N = ctrl_arena_doubles(ar, CTRL_LD(mP) * nin);
    Q = ctrl_arena_doubles(ar, CTRL_LD(nout) * pP);
    R = ctrl_arena_doubles(ar, CTRL_LD(nout) * nin);
    if (!pu || !pw || !py_ || !pz || !eu || !ey || !M || !N || !Q || !R) {
        ctrl_arena_release(ar, mark);
        return CTRL_E_NOMEM;
    }
    ctrl__mzero(mP, pP, M, CTRL_LD(mP));
    ctrl__mzero(mP, nin, N, CTRL_LD(mP));
    ctrl__mzero(nout, pP, Q, CTRL_LD(nout));
    ctrl__mzero(nout, nin, R, CTRL_LD(nout));
    /* offsets of every item's channels in P (append order) and in the
     * external numbering */
    {
        ctrl_int oi = 0, oo = 0, ei = 0, eo = 0;
        for (b = 0; b < n; ++b) {
            ctrl_int nw = ctrl_lft_nw(&items[b]), nz = ctrl_lft_nz(&items[b]);
            pu[b] = oi; pw[b] = oi + items[b].nu; oi += items[b].nu + nw;
            py_[b] = oo; pz[b] = oo + items[b].ny; oo += items[b].ny + nz;
            eu[b] = ei; ey[b] = eo; ei += items[b].nu; eo += items[b].ny;
        }
    }
    /* external part */
    for (b = 0; b < n; ++b)
        for (i = 0; i < items[b].nu; ++i) {
            ctrl_int row = pu[b] + i, er = eu[b] + i, c;
            if (Mx)
                for (c = 0; c < n; ++c)
                    for (j = 0; j < items[c].ny; ++j)
                        M[row + (py_[c] + j) * CTRL_LD(mP)] = Mx[er + (ey[c] + j) * CTRL_LD(mu)];
            if (Nx)
                for (j = 0; j < nv; ++j) N[row + j * CTRL_LD(mP)] = Nx[er + j * CTRL_LD(mu)];
        }
    for (i = 0; i < nzo; ++i) {
        ctrl_int c;
        if (Qx)
            for (c = 0; c < n; ++c)
                for (j = 0; j < items[c].ny; ++j)
                    Q[i + (py_[c] + j) * CTRL_LD(nout)] = Qx[i + (ey[c] + j) * CTRL_LD(nzo)];
        if (Rx)
            for (j = 0; j < nv; ++j) R[i + j * CTRL_LD(nout)] = Rx[i + j * CTRL_LD(nzo)];
    }
    /* block channels pass through */
    wofs = 0; zofs = 0;
    for (b = 0; b < n; ++b) {
        ctrl_int nw = ctrl_lft_nw(&items[b]), nz = ctrl_lft_nz(&items[b]);
        for (i = 0; i < nw; ++i) N[(pw[b] + i) + (nv + wofs + i) * CTRL_LD(mP)] = 1.0;
        for (i = 0; i < nz; ++i) Q[(nzo + zofs + i) + (pz[b] + i) * CTRL_LD(nout)] = 1.0;
        wofs += nw; zofs += nz;
    }
    /* P = append of the M's */
    P = items[0].M;
    for (b = 1; b < n; ++b) {
        ctrl_ss t;
        st = ctrl_ss_append(&t, &P, &items[b].M, ar);
        if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
        P = t;
    }
    st = ctrl_ss_icon(&res, &P, nin, nout, M, N, Q, R, ar);
    if (st == CTRL_OK && simplify) {
        ctrl_ss r2;
        st = ctrl_ss_sminreal(&r2, &res, ar);
        res = r2;
    }
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    /* move the result below the scratch region */
    ctrl_arena_release(ar, mark);
    {
        /* the scratch was released, so res may overlap the copy target:
         * copy through a temporary that is allocated after the target */
        ctrl_ss tmp = res;
        ctrl_int nx = tmp.nx;
        size_t bytes = (size_t)(nx * nx * (tmp.E ? 2 : 1) + nx * nin + nout * nx + nout * nin) * sizeof(double);
        double *save = (double *)ctrl_arena_alloc(ar, bytes + 64);
        double *p;
        if (!save) return CTRL_E_NOMEM;
        /* save may overlap tmp; use memmove into save, then allocate out */
        p = save;
        memmove(p, tmp.A, (size_t)(nx * nx) * sizeof(double)); tmp.A = p; p += nx * nx;
        memmove(p, tmp.B, (size_t)(nx * nin) * sizeof(double)); tmp.B = p; p += nx * nin;
        memmove(p, tmp.C, (size_t)(nout * nx) * sizeof(double)); tmp.C = p; p += nout * nx;
        memmove(p, tmp.D, (size_t)(nout * nin) * sizeof(double)); tmp.D = p; p += nout * nin;
        if (tmp.E) { memmove(p, tmp.E, (size_t)(nx * nx) * sizeof(double)); tmp.E = p; }
        out->M = tmp;
    }
    out->ny = nzo;
    out->nu = nv;
    out->kind = 0;
    for (b = 0; b < n; ++b)
        if (ctrl_lft_class(&items[b]) > out->kind) out->kind = ctrl_lft_class(&items[b]);
    return CTRL_OK;
}

int ctrl_lft_from_H(ctrl_lft *out, const ctrl_ss *H, ctrl_int nocc, const ctrl_block *occ_blocks,
                    ctrl_arena *ar)
{
    ctrl_lft one;
    ctrl_int q, k, nz = 0, nw = 0;
    CTRL_TRY(ctrl_ss_copy(&out->M, H, ar));
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(nocc > 0 ? nocc : 1) * sizeof(ctrl_block));
    out->occ = ctrl_arena_ints(ar, nocc);
    if (!out->blk || !out->occ) return CTRL_E_NOMEM;
    out->nblk = 0; out->nocc = 0;
    for (q = 0; q < nocc; ++q) {
        const ctrl_block *src = &occ_blocks[q];
        for (k = 0; k < out->nblk; ++k) if (same_block(&out->blk[k], src)) break;
        if (k == out->nblk) {
            ctrl_block b = *src;
            CTRL_TRY(copy_block(&out->blk[k], &b, ar));
            if (!out->blk[k].offset && (b.type == CTRL_BLK_GAIN || b.type == CTRL_BLK_REALP)) {
                out->blk[k].offset = ctrl_arena_doubles(ar, b.ny * b.nu);
                if (!out->blk[k].offset) return CTRL_E_NOMEM;
                memcpy(out->blk[k].offset, b.value, (size_t)(b.ny * b.nu) * sizeof(double));
            }
            ++out->nblk;
        }
        out->occ[out->nocc++] = k;
        nz += src->nu; nw += src->ny;
    }
    if (nz > H->ny || nw > H->nu) return CTRL_E_DIM;
    out->ny = H->ny - nz;
    out->nu = H->nu - nw;
    out->kind = 0;
    (void)one;
    return CTRL_OK;
}

int ctrl_lft_value(ctrl_ss *out, const ctrl_lft *g, ctrl_arena *ar)
{
    ctrl_int NW = ctrl_lft_nw(g), NZ = ctrl_lft_nz(g), q, i, j, rw = 0, cz = 0;
    ctrl_ss Dl;
    size_t mark;
    int st;
    if (g->nocc == 0) return ctrl_ss_copy(out, &g->M, ar);
    if (ctrl_lft_has_delay(g)) return CTRL_E_DELAY;
    /* allocate the result first, then build Delta in scratch */
    CTRL_TRY(ctrl_ss_alloc_e(out, g->M.nx, g->ny, g->nu, g->M.Ts, g->M.E != NULL, ar));
    mark = ctrl_arena_mark(ar);
    st = ctrl_ss_alloc(&Dl, 0, NW, NZ, g->M.Ts, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    for (q = 0; q < g->nocc; ++q) {
        const ctrl_block *b = &g->blk[g->occ[q]];
        for (j = 0; j < b->nu; ++j)
            for (i = 0; i < b->ny; ++i) {
                double v = b->type == CTRL_BLK_ULTIDYN ? 0.0 : b->value[i + j * b->ny];
                if (b->offset) v -= b->offset[i + j * b->ny];
                Dl.D[(rw + i) + (cz + j) * NW] = v;
            }
        rw += b->ny; cz += b->nu;
    }
    {
        ctrl_ss r;
        st = ctrl_ss_lft(&r, &g->M, &Dl, NW, NZ, ar);
        if (st == CTRL_OK) {
            ctrl_int n = r.nx;
            memcpy(out->A, r.A, (size_t)(n * n) * sizeof(double));
            memcpy(out->B, r.B, (size_t)(n * g->nu) * sizeof(double));
            memcpy(out->C, r.C, (size_t)(g->ny * n) * sizeof(double));
            memcpy(out->D, r.D, (size_t)(g->ny * g->nu) * sizeof(double));
            if (r.E && out->E) memcpy(out->E, r.E, (size_t)(n * n) * sizeof(double));
        }
    }
    ctrl_arena_release(ar, mark);
    return st;
}

/* fold the blocks b with folded(b) into M at their values (ultidyn: 0);
 * the others are kept in their order */
static int folded(const ctrl_block *b, int all)
{
    if (b->type == CTRL_BLK_DELAY) return 0;
    return all || b->type != CTRL_BLK_ULTIDYN;
}

static int lft_fold(ctrl_lft *out, const ctrl_lft *g, int all, ctrl_arena *ar)
{
    ctrl_int NW = ctrl_lft_nw(g), NZ = ctrl_lft_nz(g), q, i, j, nr = 0, nc = 0, nwk = 0, nzk = 0;
    ctrl_int *rows, *cols, *map, nbu = 0, nocu = 0, ro, co, pass;
    ctrl_ss Mp, Dk;
    size_t mark;
    int st;
    for (q = 0; q < g->nocc; ++q)
        if (folded(&g->blk[g->occ[q]], all)) {
            nwk += g->blk[g->occ[q]].ny;
            nzk += g->blk[g->occ[q]].nu;
        }
    /* result blocks: the uncertain ones, in their order */
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(g->nblk + 1) * sizeof(ctrl_block));
    out->occ = ctrl_arena_ints(ar, g->nocc + 1);
    map = ctrl_arena_ints(ar, g->nblk + 1);
    if (!out->blk || !out->occ || !map) return CTRL_E_NOMEM;
    for (i = 0; i < g->nblk; ++i) {
        map[i] = -1;
        if (!folded(&g->blk[i], all)) {
            CTRL_TRY(copy_block(&out->blk[nbu], &g->blk[i], ar));
            map[i] = nbu++;
        }
    }
    for (q = 0; q < g->nocc; ++q)
        if (map[g->occ[q]] >= 0) out->occ[nocu++] = map[g->occ[q]];
    mark = ctrl_arena_mark(ar);
    /* M with channels [y; z unc; z known] x [u; w unc; w known] */
    rows = ctrl_arena_ints(ar, g->ny + NZ + 1);
    cols = ctrl_arena_ints(ar, g->nu + NW + 1);
    if (!rows || !cols) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (i = 0; i < g->ny; ++i) rows[nr++] = i;
    for (j = 0; j < g->nu; ++j) cols[nc++] = j;
    for (pass = 0; pass < 2; ++pass) {
        ro = g->ny;
        co = g->nu;
        for (q = 0; q < g->nocc; ++q) {
            const ctrl_block *b = &g->blk[g->occ[q]];
            int known = folded(b, all);
            if (known == pass) {
                for (i = 0; i < b->nu; ++i) rows[nr++] = ro + i;
                for (j = 0; j < b->ny; ++j) cols[nc++] = co + j;
            }
            ro += b->nu;
            co += b->ny;
        }
    }
    st = ctrl_ss_subsys(&Mp, &g->M, nr, rows, nc, cols, ar);
    if (!st) st = ctrl_ss_alloc(&Dk, 0, nwk, nzk, g->M.Ts, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    ro = co = 0;
    for (q = 0; q < g->nocc; ++q) {
        const ctrl_block *b = &g->blk[g->occ[q]];
        if (!folded(b, all)) continue;
        for (j = 0; j < b->nu; ++j)
            for (i = 0; i < b->ny; ++i) {
                double v = b->type == CTRL_BLK_ULTIDYN ? 0.0 : b->value[i + j * b->ny];
                if (b->offset) v -= b->offset[i + j * b->ny];
                Dk.D[(ro + i) + (co + j) * nwk] = v;
            }
        ro += b->ny;
        co += b->nu;
    }
    /* the scratch above stays allocated (small): the result follows it */
    st = ctrl_ss_lft(&out->M, &Mp, &Dk, nwk, nzk, ar);
    if (st) { ctrl_arena_release(ar, mark); return st; }
    out->ny = g->ny;
    out->nu = g->nu;
    out->nblk = nbu;
    out->nocc = nocu;
    out->kind = all ? 0 : CTRL_LFT_USS;
    return CTRL_OK;
}

int ctrl_lft_fold_known(ctrl_lft *out, const ctrl_lft *g, ctrl_arena *ar)
{
    if (!ctrl_lft_has_tunable(g)) { *out = *g; return CTRL_OK; }
    return lft_fold(out, g, 0, ar);
}

int ctrl_lft_value_delay(ctrl_lft *out, const ctrl_lft *g, ctrl_arena *ar)
{
    if (!ctrl_lft_has_delay(g)) {
        CTRL_TRY(ctrl_lft_value(&out->M, g, ar));
        out->ny = g->ny; out->nu = g->nu;
        out->nblk = 0; out->blk = NULL; out->nocc = 0; out->occ = NULL;
        out->kind = 0;
        return CTRL_OK;
    }
    return lft_fold(out, g, 1, ar);
}


int ctrl_lft_set_value(ctrl_lft *out, const ctrl_lft *g, ctrl_int id, ctrl_int vny, ctrl_int vnu,
                       const double *value, ctrl_arena *ar)
{
    ctrl_int b, found = 0;
    for (b = 0; b < g->nblk; ++b)
        if (g->blk[b].id == id && (g->blk[b].ny != vny || g->blk[b].nu != vnu)) return CTRL_E_DIM;
    *out = *g;
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(g->nblk > 0 ? g->nblk : 1) * sizeof(ctrl_block));
    if (!out->blk) return CTRL_E_NOMEM;
    for (b = 0; b < g->nblk; ++b) {
        CTRL_TRY(copy_block(&out->blk[b], &g->blk[b], ar));
        if (g->blk[b].id == id) {
            memcpy(out->blk[b].value, value, (size_t)(g->blk[b].ny * g->blk[b].nu) * sizeof(double));
            found = 1;
        }
    }
    return found ? CTRL_OK : CTRL_E_INDEX;
}

/* ---- operations ---------------------------------------------------------- */

static double *zeros(ctrl_arena *ar, ctrl_int r, ctrl_int c)
{
    double *p = ctrl_arena_doubles(ar, CTRL_LD(r) * c);
    if (p) ctrl__mzero(r, c, p, CTRL_LD(r));
    return p;
}

static int lft_pm(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, double sg, ctrl_arena *ar)
{
    ctrl_lft it[2];
    ctrl_int i, nu = a->nu, ny = a->ny, mu, py;
    double *Nx, *Qx;
    if (a->ny != b->ny || a->nu != b->nu) return CTRL_E_DIM;
    it[0] = *a; it[1] = *b;
    mu = 2 * nu; py = 2 * ny;
    Nx = zeros(ar, mu, nu); Qx = zeros(ar, ny, py);
    if (!Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < nu; ++i) { Nx[i + i * CTRL_LD(mu)] = 1.0; Nx[(nu + i) + i * CTRL_LD(mu)] = 1.0; }
    for (i = 0; i < ny; ++i) { Qx[i + i * CTRL_LD(ny)] = 1.0; Qx[i + (ny + i) * CTRL_LD(ny)] = sg; }
    return lft_link(out, 2, it, nu, ny, NULL, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_plus(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    return lft_pm(out, a, b, 1.0, ar);
}

int ctrl_lft_minus(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    return lft_pm(out, a, b, -1.0, ar);
}

/* SISO a -> a*eye(k): k copies (same blocks, repeated occurrences) */
static int lft_expand_diag(ctrl_lft *out, const ctrl_lft *a, ctrl_int k, ctrl_arena *ar)
{
    ctrl_lft *it;
    ctrl_int i;
    double *Nx, *Qx;
    it = (ctrl_lft *)ctrl_arena_alloc(ar, (size_t)(k > 0 ? k : 1) * sizeof(ctrl_lft));
    Nx = zeros(ar, k, k); Qx = zeros(ar, k, k);
    if (!it || !Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < k; ++i) {
        it[i] = *a;
        Nx[i + i * CTRL_LD(k)] = 1.0;
        Qx[i + i * CTRL_LD(k)] = 1.0;
    }
    return lft_link(out, k, it, k, k, NULL, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_mtimes(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    ctrl_lft it[2], e;
    ctrl_int i, mu, py;
    double *Mx, *Nx, *Qx;
    if (a->nu != b->ny) {
        if (a->ny == 1 && a->nu == 1) {
            CTRL_TRY(lft_expand_diag(&e, a, b->ny, ar));
            return ctrl_lft_mtimes(out, &e, b, ar);
        }
        if (b->ny == 1 && b->nu == 1) {
            CTRL_TRY(lft_expand_diag(&e, b, a->nu, ar));
            return ctrl_lft_mtimes(out, a, &e, ar);
        }
        return CTRL_E_DIM;
    }
    it[0] = *a; it[1] = *b;
    mu = a->nu + b->nu; py = a->ny + b->ny;
    Mx = zeros(ar, mu, py); Nx = zeros(ar, mu, b->nu); Qx = zeros(ar, a->ny, py);
    if (!Mx || !Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < a->nu; ++i) Mx[i + (a->ny + i) * CTRL_LD(mu)] = 1.0;     /* u_a <- y_b */
    for (i = 0; i < b->nu; ++i) Nx[(a->nu + i) + i * CTRL_LD(mu)] = 1.0;     /* u_b <- v   */
    for (i = 0; i < a->ny; ++i) Qx[i + i * CTRL_LD(a->ny)] = 1.0;            /* z <- y_a   */
    return lft_link(out, 2, it, b->nu, a->ny, Mx, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_uminus(ctrl_lft *out, const ctrl_lft *a, ctrl_arena *ar)
{
    ctrl_int i;
    double *Nx = zeros(ar, a->nu, a->nu), *Qx = zeros(ar, a->ny, a->ny);
    if (!Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < a->nu; ++i) Nx[i + i * CTRL_LD(a->nu)] = 1.0;
    for (i = 0; i < a->ny; ++i) Qx[i + i * CTRL_LD(a->ny)] = -1.0;
    return lft_link(out, 1, a, a->nu, a->ny, NULL, Nx, Qx, NULL, 0, ar);
}

static int lft_cat(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, int mode, ctrl_arena *ar)
{
    /* mode 0 horzcat, 1 vertcat, 2 append */
    ctrl_lft it[2];
    ctrl_int i, mu = a->nu + b->nu, py = a->ny + b->ny, nv, nz;
    double *Nx, *Qx;
    it[0] = *a; it[1] = *b;
    if (mode == 0) { if (a->ny != b->ny) return CTRL_E_DIM; nv = mu; nz = a->ny; }
    else if (mode == 1) { if (a->nu != b->nu) return CTRL_E_DIM; nv = a->nu; nz = py; }
    else { nv = mu; nz = py; }
    Nx = zeros(ar, mu, nv); Qx = zeros(ar, nz, py);
    if (!Nx || !Qx) return CTRL_E_NOMEM;
    if (mode == 1) {
        for (i = 0; i < a->nu; ++i) { Nx[i + i * CTRL_LD(mu)] = 1.0; Nx[(a->nu + i) + i * CTRL_LD(mu)] = 1.0; }
    } else {
        for (i = 0; i < mu; ++i) Nx[i + i * CTRL_LD(mu)] = 1.0;
    }
    if (mode == 0) {
        for (i = 0; i < a->ny; ++i) { Qx[i + i * CTRL_LD(nz)] = 1.0; Qx[i + (a->ny + i) * CTRL_LD(nz)] = 1.0; }
    } else {
        for (i = 0; i < py; ++i) Qx[i + i * CTRL_LD(nz)] = 1.0;
    }
    return lft_link(out, 2, it, nv, nz, NULL, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_horzcat(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    return lft_cat(out, a, b, 0, ar);
}

int ctrl_lft_vertcat(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    return lft_cat(out, a, b, 1, ar);
}

int ctrl_lft_append(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, ctrl_arena *ar)
{
    return lft_cat(out, a, b, 2, ar);
}

int ctrl_lft_feedback(ctrl_lft *out, const ctrl_lft *a, const ctrl_lft *b, double sign,
                      ctrl_arena *ar)
{
    ctrl_lft it[2];
    ctrl_int i, mu = a->nu + b->nu, py = a->ny + b->ny;
    double *Mx, *Nx, *Qx;
    if (b->ny != a->nu || b->nu != a->ny) return CTRL_E_DIM;
    it[0] = *a; it[1] = *b;
    Mx = zeros(ar, mu, py); Nx = zeros(ar, mu, a->nu); Qx = zeros(ar, a->ny, py);
    if (!Mx || !Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < a->nu; ++i) {
        Mx[i + (a->ny + i) * CTRL_LD(mu)] = sign;    /* u_a += sign*y_b */
        Nx[i + i * CTRL_LD(mu)] = 1.0;               /* u_a += v        */
    }
    for (i = 0; i < b->nu; ++i) Mx[(a->nu + i) + i * CTRL_LD(mu)] = 1.0;   /* u_b <- y_a */
    for (i = 0; i < a->ny; ++i) Qx[i + i * CTRL_LD(a->ny)] = 1.0;
    return lft_link(out, 2, it, a->nu, a->ny, Mx, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_subsys(ctrl_lft *out, const ctrl_lft *a, ctrl_int nr, const ctrl_int *rows,
                    ctrl_int nc, const ctrl_int *cols, ctrl_arena *ar)
{
    ctrl_int i;
    double *Nx, *Qx;
    for (i = 0; i < nr; ++i) if (rows[i] < 0 || rows[i] >= a->ny) return CTRL_E_INDEX;
    for (i = 0; i < nc; ++i) if (cols[i] < 0 || cols[i] >= a->nu) return CTRL_E_INDEX;
    Nx = zeros(ar, a->nu, nc); Qx = zeros(ar, nr, a->ny);
    if (!Nx || !Qx) return CTRL_E_NOMEM;
    for (i = 0; i < nc; ++i) Nx[cols[i] + i * CTRL_LD(a->nu)] = 1.0;
    for (i = 0; i < nr; ++i) Qx[i + rows[i] * CTRL_LD(nr)] = 1.0;
    return lft_link(out, 1, a, nc, nr, NULL, Nx, Qx, NULL, 0, ar);
}

int ctrl_lft_connect(ctrl_lft *out, ctrl_int nb, const ctrl_lft *blocks, ctrl_int nv,
                     const ctrl_int *in_src, ctrl_int nz, const ctrl_int *out_src, int simplify,
                     ctrl_arena *ar)
{
    ctrl_int b, i, mu = 0, py = 0;
    double *Mx, *Nx, *Qx, *Rx;
    if (nb < 1) return CTRL_E_ARG;
    for (b = 0; b < nb; ++b) { mu += blocks[b].nu; py += blocks[b].ny; }
    Mx = zeros(ar, mu, py); Nx = zeros(ar, mu, nv); Qx = zeros(ar, nz, py); Rx = zeros(ar, nz, nv);
    if (!Mx || !Nx || !Qx || !Rx) return CTRL_E_NOMEM;
    for (i = 0; i < mu; ++i) {
        ctrl_int s = in_src[i];
        if (s >= 0) {
            if (s >= py) return CTRL_E_INDEX;
            Mx[i + s * CTRL_LD(mu)] = 1.0;
        } else if (s <= -2) {
            ctrl_int k = -2 - s;
            if (k >= nv) return CTRL_E_INDEX;
            Nx[i + k * CTRL_LD(mu)] = 1.0;
        }
    }
    for (i = 0; i < nz; ++i) {
        ctrl_int s = out_src[i];
        if (s >= 0) {
            if (s >= py) return CTRL_E_INDEX;
            Qx[i + s * CTRL_LD(nz)] = 1.0;
        } else if (s <= -2) {
            ctrl_int k = -2 - s;
            if (k >= nv) return CTRL_E_INDEX;
            Rx[i + k * CTRL_LD(nz)] = 1.0;
        } else {
            return CTRL_E_ARG;
        }
    }
    return lft_link(out, nb, blocks, nv, nz, Mx, Nx, Qx, Rx, simplify, ar);
}

/* ---- analysis-point transfers --------------------------------------------- */

/* global w / z channel index of AP channel (blk, ch); the block must be an
 * analysis point that occurs exactly once */
static int ap_channel(const ctrl_lft *g, const ctrl_sig *s, ctrl_int *wi, ctrl_int *zi)
{
    ctrl_int q, nw = 0, nz = 0, hits = 0;
    const ctrl_block *b;
    if (s->blk < 0 || s->blk >= g->nblk) return CTRL_E_INDEX;
    b = &g->blk[s->blk];
    if (b->type != CTRL_BLK_AP || b->ny != b->nu) return CTRL_E_ARG;
    if (s->ch < 0 || s->ch >= b->ny) return CTRL_E_INDEX;
    for (q = 0; q < g->nocc; ++q) {
        const ctrl_block *o = &g->blk[g->occ[q]];
        if (g->occ[q] == s->blk) {
            if (hits++ == 0) { *wi = nw + s->ch; *zi = nz + s->ch; }
        }
        nw += o->ny; nz += o->nu;
    }
    return hits == 1 ? CTRL_OK : CTRL_E_ARG;
}

int ctrl_lft_transfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nin, const ctrl_sig *in,
                      ctrl_int nout, const ctrl_sig *outs, double out_gain, ctrl_int nopen,
                      const ctrl_sig *open, ctrl_int nloop, const ctrl_sig *loop, ctrl_arena *ar)
{
    ctrl_int NW = ctrl_lft_nw(g), NZ = ctrl_lft_nz(g), nuP = g->nu + NW, nyP = g->ny + NZ;
    ctrl_int nv = nin + NW, nz = nout + NZ, i, j, b, wi, zi;
    ctrl_int *z_of_w, *closed, *inw;
    double *Mx, *Nx, *Qx, *Rx;
    ctrl_ss res;
    size_t mark;
    int st;
    if (nin < 0 || nout < 0 || nopen < 0 || nloop < 0) return CTRL_E_ARG;
    /* result: same blocks (AP values updated below), same occurrences */
    *out = *g;
    out->blk = (ctrl_block *)ctrl_arena_alloc(ar, (size_t)(g->nblk > 0 ? g->nblk : 1) * sizeof(ctrl_block));
    if (!out->blk) return CTRL_E_NOMEM;
    for (b = 0; b < g->nblk; ++b) CTRL_TRY(copy_block(&out->blk[b], &g->blk[b], ar));
    out->occ = ctrl_arena_ints(ar, g->nocc);
    if (!out->occ) return CTRL_E_NOMEM;
    for (i = 0; i < g->nocc; ++i) out->occ[i] = g->occ[i];
    CTRL_TRY(ctrl_ss_alloc_e(&out->M, g->M.nx, nz, nv, g->M.Ts, g->M.E != NULL, ar));
    out->ny = nout;
    out->nu = nin;
    out->kind = ctrl_lft_class(g);

    mark = ctrl_arena_mark(ar);
    z_of_w = ctrl_arena_ints(ar, NW);
    closed = ctrl_arena_ints(ar, NW);    /* 0 cut, 1 closed by the block, 2 closed in M */
    inw = ctrl_arena_ints(ar, nin);      /* w index of each injection, -1 otherwise */
    Mx = zeros(ar, nuP, nyP);
    Nx = zeros(ar, nuP, nv);
    Qx = zeros(ar, nz, nyP);
    Rx = zeros(ar, nz, nv);
    st = (!z_of_w || !closed || !inw || !Mx || !Nx || !Qx || !Rx) ? CTRL_E_NOMEM : CTRL_OK;
    if (st != CTRL_OK) goto done;
    {
        /* w channel -> z channel of the same occurrence (AP: same offset) */
        ctrl_int q, w0 = 0, z0 = 0;
        for (q = 0; q < g->nocc; ++q) {
            const ctrl_block *o = &g->blk[g->occ[q]];
            for (i = 0; i < o->ny; ++i) {
                z_of_w[w0 + i] = (o->type == CTRL_BLK_AP && i < o->nu) ? z0 + i : -1;
                closed[w0 + i] = 1;
            }
            w0 += o->ny; z0 += o->nu;
        }
    }
    /* block values: loop and open points become 0 (Open) */
    for (i = 0; i < nloop + nopen; ++i) {
        const ctrl_sig *s = i < nloop ? &loop[i] : &open[i - nloop];
        ctrl_block *ob;
        st = ap_channel(g, s, &wi, &zi);
        if (st != CTRL_OK) goto done;
        ob = &out->blk[s->blk];
        ob->value[s->ch + s->ch * ob->ny] = 0.0;
    }
    /* state of every AP channel: open points cut, loop points closed in M,
     * other channels as their (current) block value says */
    {
        ctrl_int q, w0 = 0;
        for (q = 0; q < g->nocc; ++q) {
            const ctrl_block *o = &out->blk[g->occ[q]];
            if (o->type == CTRL_BLK_AP)
                for (i = 0; i < o->ny && i < o->nu; ++i)
                    closed[w0 + i] = o->value[i + i * o->ny] != 0.0 ? 1 : 0;
            w0 += o->ny;
        }
    }
    for (i = 0; i < nloop; ++i) {
        ap_channel(g, &loop[i], &wi, &zi);
        closed[wi] = 2;
    }
    for (i = 0; i < nopen; ++i) {
        ap_channel(g, &open[i], &wi, &zi);
        closed[wi] = 0;
    }
    /* loops kept closed inside M: w_c <- z_c */
    for (j = 0; j < NW; ++j)
        if (closed[j] == 2) Mx[(g->nu + j) + (g->ny + z_of_w[j]) * CTRL_LD(nuP)] = 1.0;
    /* inputs */
    for (i = 0; i < nin; ++i) {
        inw[i] = -1;
        if (in[i].kind == CTRL_SIG_EXT) {
            if (in[i].ch < 0 || in[i].ch >= g->nu) { st = CTRL_E_INDEX; goto done; }
            Nx[in[i].ch + i * CTRL_LD(nuP)] = 1.0;
        } else if (in[i].kind == CTRL_SIG_W) {
            st = ap_channel(g, &in[i], &wi, &zi);
            if (st != CTRL_OK) goto done;
            Nx[(g->nu + wi) + i * CTRL_LD(nuP)] = 1.0;
            inw[i] = wi;
        } else {
            st = CTRL_E_ARG;
            goto done;
        }
    }
    /* block outputs pass through (a cut channel has block value 0) */
    for (j = 0; j < NW; ++j) Nx[(g->nu + j) + (nin + j) * CTRL_LD(nuP)] = 1.0;
    /* outputs */
    for (i = 0; i < nout; ++i) {
        const ctrl_sig *s = &outs[i];
        if (s->kind == CTRL_SIG_EXT) {
            if (s->ch < 0 || s->ch >= g->ny) { st = CTRL_E_INDEX; goto done; }
            Qx[i + s->ch * CTRL_LD(nz)] = out_gain;
            continue;
        }
        if (s->kind != CTRL_SIG_W && s->kind != CTRL_SIG_Z) { st = CTRL_E_ARG; goto done; }
        st = ap_channel(g, s, &wi, &zi);
        if (st != CTRL_OK) goto done;
        if (s->kind == CTRL_SIG_Z || closed[wi]) Qx[i + (g->ny + zi) * CTRL_LD(nz)] = out_gain;
        if (s->kind == CTRL_SIG_W)
            for (j = 0; j < nin; ++j)
                if (inw[j] == wi) Rx[i + j * CTRL_LD(nz)] += out_gain;
    }
    /* block inputs pass through */
    for (j = 0; j < NZ; ++j) Qx[(nout + j) + (g->ny + j) * CTRL_LD(nz)] = 1.0;
    st = ctrl_ss_icon(&res, &g->M, nv, nz, Mx, Nx, Qx, Rx, ar);
    if (st == CTRL_OK) {
        ctrl_int n = res.nx;
        if (n != out->M.nx) { st = CTRL_E_DIM; goto done; }
        memcpy(out->M.A, res.A, (size_t)(n * n) * sizeof(double));
        memcpy(out->M.B, res.B, (size_t)(n * nv) * sizeof(double));
        memcpy(out->M.C, res.C, (size_t)(nz * n) * sizeof(double));
        memcpy(out->M.D, res.D, (size_t)(nz * nv) * sizeof(double));
        if (res.E && out->M.E) memcpy(out->M.E, res.E, (size_t)(n * n) * sizeof(double));
    }
done:
    ctrl_arena_release(ar, mark);
    return st;
}

int ctrl_lft_iotransfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nin, const ctrl_sig *in,
                        ctrl_int nout, const ctrl_sig *outs, ctrl_int nopen, const ctrl_sig *open,
                        ctrl_arena *ar)
{
    return ctrl_lft_transfer(out, g, nin, in, nout, outs, 1.0, nopen, open, 0, NULL, ar);
}

/* locs as kind k, followed (optionally) by the openings */
static ctrl_sig *sig_list(ctrl_int nloc, const ctrl_sig *locs, int k, ctrl_int nopen,
                          const ctrl_sig *open, ctrl_arena *ar)
{
    ctrl_int i, n = nloc + nopen;
    ctrl_sig *s = (ctrl_sig *)ctrl_arena_alloc(ar, (size_t)(n > 0 ? n : 1) * sizeof(ctrl_sig));
    if (!s) return NULL;
    for (i = 0; i < nloc; ++i) { s[i] = locs[i]; s[i].kind = k; }
    for (i = 0; i < nopen; ++i) s[nloc + i] = open[i];
    return s;
}

int ctrl_lft_looptransfer(ctrl_lft *out, const ctrl_lft *g, ctrl_int nloc, const ctrl_sig *locs,
                          double sign, ctrl_int nopen, const ctrl_sig *open, ctrl_arena *ar)
{
    ctrl_sig *in, *zs, *op;
    if (nloc < 1 || nopen < 0) return CTRL_E_ARG;
    in = sig_list(nloc, locs, CTRL_SIG_W, 0, NULL, ar);
    zs = sig_list(nloc, locs, CTRL_SIG_Z, 0, NULL, ar);
    op = sig_list(nloc, locs, CTRL_SIG_W, nopen, open, ar);
    if (!in || !zs || !op) return CTRL_E_NOMEM;
    return ctrl_lft_transfer(out, g, nloc, in, nloc, zs, sign, nloc + nopen, op, 0, NULL, ar);
}

int ctrl_lft_sensitivity(ctrl_lft *out, const ctrl_lft *g, ctrl_int nloc, const ctrl_sig *locs,
                         int comp, ctrl_int nopen, const ctrl_sig *open, ctrl_arena *ar)
{
    ctrl_sig *in, *ms;
    if (nloc < 1 || nopen < 0) return CTRL_E_ARG;
    in = sig_list(nloc, locs, CTRL_SIG_W, 0, NULL, ar);
    ms = sig_list(nloc, locs, comp ? CTRL_SIG_Z : CTRL_SIG_W, 0, NULL, ar);
    if (!in || !ms) return CTRL_E_NOMEM;
    return ctrl_lft_transfer(out, g, nloc, in, nloc, ms, 1.0, nopen, open, nloc, in, ar);
}

/* ---- loopsens ------------------------------------------------------------
 * Closed loop of P (ny-by-nu) and C (nu-by-ny), negative feedback, states
 * [xP; xC] (as MATLAB's loopsens, measured round 12):
 *   uP = di - yC,  uC = yP + do
 * T: outputs [uP; yC; uC; -yP] for inputs [di; do]. */
static int loop_link(ctrl_lft *T, const ctrl_lft *P, const ctrl_lft *C, ctrl_arena *ar)
{
    ctrl_lft it[2];
    ctrl_int nu = P->nu, ny = P->ny, mu, py, nv, nz, i;
    double *Mx, *Nx, *Qx, *Rx;
    if (C->nu != ny || C->ny != nu) return CTRL_E_DIM;
    it[0] = *P;
    it[1] = *C;
    mu = nu + ny;
    py = ny + nu;
    nv = nu + ny;
    nz = 2 * nu + 2 * ny;
    Mx = zeros(ar, mu, py); Nx = zeros(ar, mu, nv);
    Qx = zeros(ar, nz, py); Rx = zeros(ar, nz, nv);
    if (!Mx || !Nx || !Qx || !Rx) return CTRL_E_NOMEM;
    for (i = 0; i < nu; ++i) {
        Mx[i + (ny + i) * CTRL_LD(mu)] = -1.0;          /* uP = di - yC */
        Nx[i + i * CTRL_LD(mu)] = 1.0;
        Qx[i + (ny + i) * CTRL_LD(nz)] = -1.0;          /* z: uP        */
        Rx[i + i * CTRL_LD(nz)] = 1.0;
        Qx[(nu + i) + (ny + i) * CTRL_LD(nz)] = 1.0;    /* z: yC        */
    }
    for (i = 0; i < ny; ++i) {
        Mx[(nu + i) + i * CTRL_LD(mu)] = 1.0;           /* uC = yP + do */
        Nx[(nu + i) + (nu + i) * CTRL_LD(mu)] = 1.0;
        Qx[(2 * nu + i) + i * CTRL_LD(nz)] = 1.0;       /* z: uC        */
        Rx[(2 * nu + i) + (nu + i) * CTRL_LD(nz)] = 1.0;
        Qx[(2 * nu + ny + i) + i * CTRL_LD(nz)] = -1.0; /* z: -yP       */
    }
    return lft_link(T, 2, it, nv, nz, Mx, Nx, Qx, Rx, 0, ar);
}

int ctrl_lft_loopsens(ctrl_lft *out, const ctrl_lft *P, const ctrl_lft *C, ctrl_arena *ar)
{
    ctrl_lft T;
    ctrl_int nu = P->nu, ny = P->ny, i, k;
    ctrl_int *idx;
    /* [row offset, row count, col offset, col count] of Si Ti So To PSi CSo */
    ctrl_int sel[6][4];
    CTRL_TRY(loop_link(&T, P, C, ar));
    idx = ctrl_arena_ints(ar, 2 * (nu + ny) + 1);
    if (!idx) return CTRL_E_NOMEM;
    sel[0][0] = 0;            sel[0][1] = nu; sel[0][2] = 0;  sel[0][3] = nu;   /* Si  */
    sel[1][0] = nu;           sel[1][1] = nu; sel[1][2] = 0;  sel[1][3] = nu;   /* Ti  */
    sel[2][0] = 2 * nu;       sel[2][1] = ny; sel[2][2] = nu; sel[2][3] = ny;   /* So  */
    sel[3][0] = 2 * nu + ny;  sel[3][1] = ny; sel[3][2] = nu; sel[3][3] = ny;   /* To  */
    sel[4][0] = 2 * nu;       sel[4][1] = ny; sel[4][2] = 0;  sel[4][3] = nu;   /* PSi */
    sel[5][0] = nu;           sel[5][1] = nu; sel[5][2] = nu; sel[5][3] = ny;   /* CSo */
    for (k = 0; k < 6; ++k) {
        ctrl_int *rows = idx, *cols = idx + sel[k][1];
        for (i = 0; i < sel[k][1]; ++i) rows[i] = sel[k][0] + i;
        for (i = 0; i < sel[k][3]; ++i) cols[i] = sel[k][2] + i;
        CTRL_TRY(ctrl_lft_subsys(&out[k], &T, sel[k][1], rows, sel[k][3], cols, ar));
    }
    return CTRL_OK;
}

int ctrl_lft_loopio(ctrl_lft *out, const ctrl_lft *P, const ctrl_lft *C, ctrl_arena *ar)
{
    ctrl_lft T;
    ctrl_int nu = P->nu, ny = P->ny, i;
    ctrl_int *rows, *cols;
    CTRL_TRY(loop_link(&T, P, C, ar));
    rows = ctrl_arena_ints(ar, nu + ny + 1);
    cols = ctrl_arena_ints(ar, nu + ny + 1);
    if (!rows || !cols) return CTRL_E_NOMEM;
    for (i = 0; i < nu; ++i) rows[i] = i;                  /* uP */
    for (i = 0; i < ny; ++i) rows[nu + i] = 2 * nu + i;    /* uC */
    for (i = 0; i < nu + ny; ++i) cols[i] = i;
    return ctrl_lft_subsys(out, &T, nu + ny, rows, nu + ny, cols, ar);
}
