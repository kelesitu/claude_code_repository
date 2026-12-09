/*
 * ctrl_tf.c - transfer function models: MATLAB-compatible storage and the
 * MATLAB R2019b state-space realization (ss(tf)).
 *
 * Realization (reverse-engineered from R2019b reference data, element-wise
 * identical on all proper cases):
 *   - Column-wise: in every column, entries whose monic denominators are
 *     exactly equal share one controllable companion block
 *         A0 = [-a1 .. -an; I 0],  B0 = e1,  C0(r,:) = b_r(2:end) - b_r(1)*a(2:end)
 *     (b_r = num_r / leading coefficient of den_r). Zero numerators add no
 *     states. Blocks are ordered by column, then by first row.
 *   - Row-wise (used only when every row has one common denominator and it
 *     gives fewer states): one observable companion block per row
 *         A0 = [0 .. -an; I -a(n-1..1)],  C0 = e_n',  B0(:,c) = reversed(...)
 *   - Scaling of each block: D_A = dgebal('S', A0); c = round(log2(r)/2)
 *     with r = norm(B,1)/norm(C,1) (column blocks) or
 *     norm(B.',1)/norm(C.',1) (row blocks), MATLAB norm semantics (vector
 *     norm when one dimension is 1); T = 2^c D_A; A = T\A0*T, B = T\B0,
 *     C = C0*T.
 */
#include <math.h>
#include <string.h>
#include "ctrl/ctrl_tf.h"
#include "ctrl_internal.h"

/* ======================================================================
 * storage
 * ==================================================================== */

int ctrl_tf_create(ctrl_tf *g, ctrl_int ny, ctrl_int nu,
                   const ctrl_int *numlen, const double *numc,
                   const ctrl_int *denlen, const double *denc,
                   double Ts, ctrl_arena *ar)
{
    ctrl_int ne = ny * nu, k, total = 0, pn = 0, pd = 0, i;
    if (!g || ny < 0 || nu < 0 || (ne > 0 && (!numlen || !denlen || !numc || !denc)))
        return CTRL_E_ARG;
    g->ny = ny; g->nu = nu; g->Ts = Ts;
    g->len = ctrl_arena_ints(ar, ne);
    g->off = ctrl_arena_ints(ar, ne);
    if (!g->len || !g->off) return CTRL_E_NOMEM;
    /* pass 1: lengths after normalization */
    for (k = 0; k < ne; ++k) {
        ctrl_int fn = 0, fd = 0, ln, ld;
        if (numlen[k] < 1 || denlen[k] < 1) return CTRL_E_ARG;
        while (fd < denlen[k] && denc[pd + fd] == 0.0) ++fd;
        if (fd == denlen[k]) return CTRL_E_ARG;              /* zero denominator */
        while (fn < numlen[k] - 1 && numc[pn + fn] == 0.0) ++fn;
        ln = numlen[k] - fn;
        ld = denlen[k] - fd;
        g->len[k] = ln > ld ? ln : ld;
        g->off[k] = total;
        total += g->len[k];
        pn += numlen[k];
        pd += denlen[k];
    }
    g->num = ctrl_arena_doubles(ar, total);
    g->den = ctrl_arena_doubles(ar, total);
    if (!g->num || !g->den) return CTRL_E_NOMEM;
    memset(g->num, 0, (size_t)total * sizeof(double));
    memset(g->den, 0, (size_t)total * sizeof(double));
    /* pass 2: copy, right-aligned (leading zeros as padding) */
    pn = 0; pd = 0;
    for (k = 0; k < ne; ++k) {
        ctrl_int fn = 0, fd = 0, ln, ld, L = g->len[k];
        double *nd = g->num + g->off[k], *dd = g->den + g->off[k];
        while (fd < denlen[k] && denc[pd + fd] == 0.0) ++fd;
        while (fn < numlen[k] - 1 && numc[pn + fn] == 0.0) ++fn;
        ln = numlen[k] - fn;
        ld = denlen[k] - fd;
        for (i = 0; i < ln; ++i) nd[L - ln + i] = numc[pn + fn + i];
        for (i = 0; i < ld; ++i) dd[L - ld + i] = denc[pd + fd + i];
        pn += numlen[k];
        pd += denlen[k];
    }
    return CTRL_OK;
}

ctrl_int ctrl_tf_entry(const ctrl_tf *g, ctrl_int i, ctrl_int j,
                       const double **num, const double **den)
{
    ctrl_int k = i + j * g->ny;
    if (num) *num = g->num + g->off[k];
    if (den) *den = g->den + g->off[k];
    return g->len[k];
}

/* first nonzero index of a polynomial of length L (L-1 if all zero) */
static ctrl_int first_nz(const double *p, ctrl_int L)
{
    ctrl_int f = 0;
    while (f < L - 1 && p[f] == 0.0) ++f;
    return f;
}

static int num_is_zero(const double *num, ctrl_int L)
{
    ctrl_int i;
    for (i = 0; i < L; ++i) if (num[i] != 0.0) return 0;
    return 1;
}

int ctrl_tf_is_improper(const ctrl_tf *g)
{
    ctrl_int k, ne = g->ny * g->nu;
    for (k = 0; k < ne; ++k) {
        const double *n = g->num + g->off[k], *d = g->den + g->off[k];
        ctrl_int L = g->len[k];
        if (!num_is_zero(n, L) && first_nz(n, L) < first_nz(d, L)) return 1;
    }
    return 0;
}

/* ======================================================================
 * grouping of entries with identical monic denominators
 * ==================================================================== */

/* Entry (i,j) of g, or of g.' when tr is set. */
static ctrl_int entry_k(const ctrl_tf *g, ctrl_int i, ctrl_int j, int tr)
{
    return tr ? (j + i * g->ny) : (i + j * g->ny);
}

/* monic denominator of entry k: writes deg+1 coefficients to out */
static ctrl_int monic_den(const ctrl_tf *g, ctrl_int k, double *out)
{
    const double *d = g->den + g->off[k];
    ctrl_int L = g->len[k], f = first_nz(d, L), n = L - f, i;
    for (i = 0; i < n; ++i) out[i] = d[f + i] / d[f];
    return n;
}

static int same_poly(const double *a, ctrl_int na, const double *b, ctrl_int nb)
{
    ctrl_int i;
    if (na != nb) return 0;
    for (i = 0; i < na; ++i) if (a[i] != b[i]) return 0;
    return 1;
}

/* Group the nonzero entries of "column" j (column of g, or of g.' when
 * tr). grp[r] = group index of row r (-1 for zero numerator); returns the
 * number of groups and the total number of states of the column. */
static ctrl_int group_column(const ctrl_tf *g, ctrl_int j, int tr, ctrl_int *grp,
                             ctrl_int *states, ctrl_arena *ar)
{
    ctrl_int nrows = tr ? g->nu : g->ny, r, q, ng = 0, maxlen = 1, k;
    ctrl_int *glen, *grep;
    double *gpoly, *tmp;
    size_t mark = ctrl_arena_mark(ar);
    for (r = 0; r < nrows; ++r) {
        k = entry_k(g, r, j, tr);
        if (g->len[k] > maxlen) maxlen = g->len[k];
    }
    glen = ctrl_arena_ints(ar, nrows);
    grep = ctrl_arena_ints(ar, nrows);
    gpoly = ctrl_arena_doubles(ar, nrows * maxlen);
    tmp = ctrl_arena_doubles(ar, maxlen);
    *states = 0;
    if (!glen || !grep || !gpoly || !tmp) { ctrl_arena_release(ar, mark); return -1; }
    for (r = 0; r < nrows; ++r) {
        ctrl_int n;
        k = entry_k(g, r, j, tr);
        grp[r] = -1;
        if (num_is_zero(g->num + g->off[k], g->len[k])) continue;
        n = monic_den(g, k, tmp);
        for (q = 0; q < ng; ++q)
            if (same_poly(gpoly + q * maxlen, glen[q], tmp, n)) break;
        if (q == ng) {
            memcpy(gpoly + q * maxlen, tmp, (size_t)n * sizeof(double));
            glen[q] = n;
            grep[q] = r;
            *states += n - 1;
            ++ng;
        }
        grp[r] = q;
    }
    if (ng > 1) {
        /* MATLAB shares states only when every nonzero entry of the
         * column has the same denominator; otherwise each entry is
         * realized on its own (ref data: 107 MIMO tf orders) */
        *states = 0;
        ng = 0;
        for (r = 0; r < nrows; ++r) {
            if (grp[r] < 0) continue;
            *states += monic_den(g, entry_k(g, r, j, tr), tmp) - 1;
            grp[r] = ng++;
        }
    }
    ctrl_arena_release(ar, mark);
    return ng;
}

/* choose the realization: returns 1 for row-wise, 0 for column-wise and
 * the order in *order; -1 on memory error */
static int choose(const ctrl_tf *g, ctrl_int *order, ctrl_arena *ar)
{
    ctrl_int j, i, oc = 0, orow = 0, s, *grp;
    size_t mark = ctrl_arena_mark(ar);
    grp = ctrl_arena_ints(ar, g->ny > g->nu ? g->ny : g->nu);
    if (!grp) return -1;
    for (j = 0; j < g->nu; ++j) {
        if (group_column(g, j, 0, grp, &s, ar) < 0) { ctrl_arena_release(ar, mark); return -1; }
        oc += s;
    }
    for (i = 0; i < g->ny; ++i) {
        if (group_column(g, i, 1, grp, &s, ar) < 0) { ctrl_arena_release(ar, mark); return -1; }
        orow += s;
    }
    ctrl_arena_release(ar, mark);
    if (orow < oc) { *order = orow; return 1; }
    *order = oc;
    return 0;
}

static int split_improper(const ctrl_tf *g, ctrl_tf *gp, double **poly, ctrl_int *rmax_out,
                          ctrl_int *rcol, ctrl_arena *ar);

ctrl_int ctrl_tf_order_ar(const ctrl_tf *g, ctrl_arena *ar)
{
    ctrl_int order = -1, j, extra = 0, rmax;
    size_t mark = ctrl_arena_mark(ar);
    if (!ctrl_tf_is_improper(g)) {
        if (choose(g, &order, ar) < 0) order = -1;
    } else {
        ctrl_tf gp;
        double *poly;
        ctrl_int *rcol = ctrl_arena_ints(ar, g->nu);
        if (rcol && split_improper(g, &gp, &poly, &rmax, rcol, ar) == CTRL_OK &&
            choose(&gp, &order, ar) >= 0) {
            for (j = 0; j < g->nu; ++j) if (rcol[j] > 0) extra += rcol[j] + 1;
            order += extra;
        } else {
            order = -1;
        }
    }
    ctrl_arena_release(ar, mark);
    return order;
}

ctrl_int ctrl_tf_order(const ctrl_tf *g)
{
    /* convenience: scratch from a local buffer (typical model sizes) */
    unsigned char buf[32768];
    ctrl_arena ar;
    ctrl_arena_init(&ar, buf, sizeof buf);
    return ctrl_tf_order_ar(g, &ar);
}

/* ======================================================================
 * realization
 * ==================================================================== */

static double matlab_round(double x)
{
    return x >= 0.0 ? floor(x + 0.5) : -floor(-x + 0.5);
}

/* MATLAB norm(M,1) for an r-by-c matrix (column-major, ld = r) */
static double mnorm1(const double *M, ctrl_int r, ctrl_int c)
{
    ctrl_int i, j;
    double s, best = 0.0;
    if (r == 1 || c == 1) {
        s = 0.0;
        for (i = 0; i < r * c; ++i) s += fabs(M[i]);
        return s;
    }
    for (j = 0; j < c; ++j) {
        s = 0.0;
        for (i = 0; i < r; ++i) s += fabs(M[i + j * r]);
        if (s > best) best = s;
    }
    return best;
}

/* dgebal('S') scaling of the n-by-n matrix A0 (copied) */
static int balance_scale(const double *A0, ctrl_int n, double *scale, ctrl_arena *ar)
{
    ctrl_lint ln = n, ilo = 0, ihi = 0, info = 0;
    double *W;
    size_t mark = ctrl_arena_mark(ar);
    W = ctrl_arena_doubles(ar, n * n);
    if (!W) return CTRL_E_NOMEM;
    memcpy(W, A0, (size_t)(n * n) * sizeof(double));
    CTRL_F77(dgebal)("S", &ln, W, &ln, &ilo, &ihi, scale, &info CTRL_SL1);
    ctrl_arena_release(ar, mark);
    return info == 0 ? CTRL_OK : CTRL_E_LAPACK;
}

/* Build one block. members: list of (row, col) entries of g sharing a
 * monic denominator (taken from members[0]). rowwise selects the
 * observable form. Writes the block into out at state offset off. */
static int build_block(ctrl_ss *out, const ctrl_tf *g, ctrl_int nm,
                       const ctrl_int *mi, const ctrl_int *mj, int rowwise,
                       ctrl_int off, ctrl_arena *ar)
{
    ctrl_int k0 = mi[0] + mj[0] * g->ny, n, q, i, j, N = out->nx;
    double *a, *A0, *X0, *sa, *Xs, *t, nb, nc, c;
    size_t mark = ctrl_arena_mark(ar);
    int st;
    a = ctrl_arena_doubles(ar, g->len[k0]);
    if (!a) return CTRL_E_NOMEM;
    n = monic_den(g, k0, a) - 1;
    /* D entries and X0 = numerator part (C0 rows or B0 columns) */
    X0 = ctrl_arena_doubles(ar, nm * (n > 0 ? n : 1));
    if (!X0) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (q = 0; q < nm; ++q) {
        ctrl_int k = mi[q] + mj[q] * g->ny, L = g->len[k];
        const double *num = g->num + g->off[k], *den = g->den + g->off[k];
        double lead = den[first_nz(den, L)], b0;
        /* numerator padded/truncated to n+1 coefficients (proper entry) */
        const double *nn = num + (L - (n + 1));
        b0 = nn[0] / lead;
        out->D[mi[q] + mj[q] * out->ny] = b0;
        for (i = 0; i < n; ++i) {
            double v = nn[i + 1] / lead - b0 * a[i + 1];
            if (rowwise) X0[(n - 1 - i) + q * n] = v;      /* B0(:,q) reversed */
            else X0[q + i * nm] = v;                        /* C0(q,:)          */
        }
    }
    if (n == 0) { ctrl_arena_release(ar, mark); return CTRL_OK; }
    A0 = ctrl_arena_doubles(ar, n * n);
    sa = ctrl_arena_doubles(ar, n);
    t = ctrl_arena_doubles(ar, n);
    Xs = ctrl_arena_doubles(ar, nm * n);
    if (!A0 || !sa || !t || !Xs) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    memset(A0, 0, (size_t)(n * n) * sizeof(double));
    if (rowwise) {
        for (i = 0; i < n; ++i) A0[i + (n - 1) * n] = -a[n - i];
        for (i = 0; i + 1 < n; ++i) A0[(i + 1) + i * n] = 1.0;
    } else {
        for (j = 0; j < n; ++j) A0[0 + j * n] = -a[j + 1];
        for (i = 0; i + 1 < n; ++i) A0[(i + 1) + i * n] = 1.0;
    }
    st = balance_scale(A0, n, sa, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    if (rowwise) {
        /* nb = norm(Bs.',1) with Bs = B0 ./ sa (n-by-nm); nc = norm(Cs.',1) */
        for (q = 0; q < nm; ++q)
            for (i = 0; i < n; ++i)
                Xs[q + i * nm] = X0[i + q * n] / sa[i];       /* Bs.' (nm-by-n) */
        nb = mnorm1(Xs, nm, n);
        nc = fabs(sa[n - 1]);
        c = (nb == 0.0) ? 0.0 : matlab_round(0.5 * log2(nb / nc));
    } else {
        /* nb = norm(Bs,1) = 1/sa(1); nc = norm(Cs,1) with Cs = C0 .* sa */
        for (i = 0; i < n; ++i)
            for (q = 0; q < nm; ++q)
                Xs[q + i * nm] = X0[q + i * nm] * sa[i];
        nb = fabs(1.0 / sa[0]);
        nc = mnorm1(Xs, nm, n);
        c = (nc == 0.0) ? 0.0 : matlab_round(0.5 * log2(nb / nc));
    }
    for (i = 0; i < n; ++i) t[i] = sa[i] * ldexp(1.0, (int)c);
    /* A = A0 .* (t_j / t_i) */
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i)
            out->A[(off + i) + (off + j) * N] = A0[i + j * n] * (t[j] / t[i]);
    if (rowwise) {
        /* B(:, cols) = B0 ./ t ; C(row, :) = e_n' .* t */
        for (q = 0; q < nm; ++q)
            for (i = 0; i < n; ++i)
                out->B[(off + i) + mj[q] * N] = X0[i + q * n] / t[i];
        out->C[mi[0] + (off + n - 1) * out->ny] = t[n - 1];
    } else {
        /* B(:, col) = e1 ./ t ; C(rows, :) = C0 .* t */
        out->B[off + mj[0] * N] = 1.0 / t[0];
        for (q = 0; q < nm; ++q)
            for (i = 0; i < n; ++i)
                out->C[mi[q] + (off + i) * out->ny] = X0[q + i * nm] * t[i];
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}

static int tf_to_ss_proper(ctrl_ss *out, const ctrl_tf *g, ctrl_arena *ar)
{
    ctrl_int order, j, i, q, nrows, ncols, *grp, *mi, *mj, off = 0, s, ng;
    int rowwise, st = CTRL_OK, tr;
    size_t mark;
    rowwise = choose(g, &order, ar);
    if (rowwise < 0) return CTRL_E_NOMEM;
    CTRL_TRY(ctrl_ss_alloc(out, order, g->ny, g->nu, g->Ts, ar));
    mark = ctrl_arena_mark(ar);
    tr = rowwise;
    nrows = tr ? g->nu : g->ny;      /* entries in one "column" of the problem */
    ncols = tr ? g->ny : g->nu;
    grp = ctrl_arena_ints(ar, nrows);
    mi = ctrl_arena_ints(ar, nrows);
    mj = ctrl_arena_ints(ar, nrows);
    if (!grp || !mi || !mj) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    for (j = 0; j < ncols && st == CTRL_OK; ++j) {
        ng = group_column(g, j, tr, grp, &s, ar);
        if (ng < 0) { st = CTRL_E_NOMEM; break; }
        for (q = 0; q < ng && st == CTRL_OK; ++q) {
            ctrl_int nm = 0, deg;
            for (i = 0; i < nrows; ++i)
                if (grp[i] == q) {
                    mi[nm] = tr ? j : i;     /* output index */
                    mj[nm] = tr ? i : j;     /* input index  */
                    ++nm;
                }
            {
                ctrl_int k0 = mi[0] + mj[0] * g->ny;
                deg = g->len[k0] - first_nz(g->den + g->off[k0], g->len[k0]) - 1;
            }
            st = build_block(out, g, nm, mi, mj, rowwise, off, ar);
            off += deg;
        }
    }
    ctrl_arena_release(ar, mark);
    return st;
}

/* ======================================================================
 * improper models: proper part + polynomial part (descriptor chains)
 *
 * MATLAB's state count for an improper tf is (order of the proper part) +
 * sum over columns of (highest polynomial degree in the column + 1); the
 * polynomial part of a column is realized here by one nilpotent chain of
 * that length (E = shift, A = I). The realization itself is not MATLAB's
 * (only class, size, order and I/O are required for descriptor results).
 * ==================================================================== */

/* gp: proper part (remainders r/den of improper entries, other entries
 * unchanged); poly: ny*nu*(rmax+1) polynomial coefficients, entry k holds
 * P_m (coefficient of s^m) at poly[k*(rmax+1) + m], m = 0..rmax;
 * rcol[j]: highest polynomial degree in column j (0 if none). */
static int split_improper(const ctrl_tf *g, ctrl_tf *gp, double **poly, ctrl_int *rmax_out,
                          ctrl_int *rcol, ctrl_arena *ar)
{
    ctrl_int ne = g->ny * g->nu, k, rmax = 0, tot = 0, m, i, j;
    ctrl_int *nl, *dl;
    double *nc, *dc, *P, *rem;
    for (k = 0; k < ne; ++k) {
        const double *n = g->num + g->off[k], *d = g->den + g->off[k];
        ctrl_int L = g->len[k], fn = first_nz(n, L), fd = first_nz(d, L);
        if (!num_is_zero(n, L) && fn < fd && fd - fn > rmax) rmax = fd - fn;
        tot += L;
    }
    nl = ctrl_arena_ints(ar, ne);
    dl = ctrl_arena_ints(ar, ne);
    nc = ctrl_arena_doubles(ar, tot);
    dc = ctrl_arena_doubles(ar, tot);
    P = ctrl_arena_doubles(ar, ne * (rmax + 1));
    rem = ctrl_arena_doubles(ar, tot > 0 ? tot : 1);
    if (!nl || !dl || !nc || !dc || !P || !rem) return CTRL_E_NOMEM;
    memset(P, 0, (size_t)(ne * (rmax + 1)) * sizeof(double));
    for (j = 0; j < g->nu; ++j) rcol[j] = 0;
    {
        ctrl_int pn = 0, pd = 0;
        for (j = 0; j < g->nu; ++j)
            for (i = 0; i < g->ny; ++i) {
                k = i + j * g->ny;
                {
                    const double *n = g->num + g->off[k], *d = g->den + g->off[k];
                    ctrl_int L = g->len[k], fn = first_nz(n, L), fd = first_nz(d, L);
                    ctrl_int a = L - fn, b = L - fd, r = fd - fn, t2;
                    if (num_is_zero(n, L) || r <= 0) {
                        nl[k] = L; dl[k] = L;
                        memcpy(nc + pn, n, (size_t)L * sizeof(double));
                        memcpy(dc + pd, d, (size_t)L * sizeof(double));
                        pn += L; pd += L;
                        continue;
                    }
                    /* long division of n(fn..) by d(fd..) */
                    memcpy(rem, n + fn, (size_t)a * sizeof(double));
                    for (m = 0; m <= r; ++m) {
                        double qm = rem[m] / d[fd];
                        for (t2 = 0; t2 < b; ++t2) rem[m + t2] -= qm * d[fd + t2];
                        P[k * (rmax + 1) + (r - m)] = qm;      /* coefficient of s^(r-m) */
                    }
                    if (r > rcol[j]) rcol[j] = r;
                    /* proper part: remainder (degree < deg den) over den */
                    if (b > 1) {
                        nl[k] = b - 1;
                        memcpy(nc + pn, rem + (a - (b - 1)), (size_t)(b - 1) * sizeof(double));
                    } else {
                        nl[k] = 1;
                        nc[pn] = 0.0;
                    }
                    dl[k] = b;
                    memcpy(dc + pd, d + fd, (size_t)b * sizeof(double));
                    pn += nl[k]; pd += dl[k];
                }
            }
    }
    *poly = P;
    *rmax_out = rmax;
    return ctrl_tf_create(gp, g->ny, g->nu, nl, nc, dl, dc, g->Ts, ar);
}

int ctrl_tf_to_ss(ctrl_ss *out, const ctrl_tf *g, ctrl_arena *ar)
{
    ctrl_tf gp;
    ctrl_ss sp;
    double *P;
    ctrl_int *rcol, rmax, extra = 0, j, i, m, N, np, off;
    size_t mark;
    int st;
    if (!ctrl_tf_is_improper(g)) return tf_to_ss_proper(out, g, ar);
    /* sizes first, so the result is allocated below the scratch */
    {
        ctrl_int order = ctrl_tf_order_ar(g, ar);
        if (order < 0) return CTRL_E_NOMEM;
        CTRL_TRY(ctrl_ss_alloc_e(out, order, g->ny, g->nu, g->Ts, 1, ar));
    }
    mark = ctrl_arena_mark(ar);
    rcol = ctrl_arena_ints(ar, g->nu);
    if (!rcol) { ctrl_arena_release(ar, mark); return CTRL_E_NOMEM; }
    st = split_improper(g, &gp, &P, &rmax, rcol, ar);
    if (st == CTRL_OK) st = tf_to_ss_proper(&sp, &gp, ar);
    if (st != CTRL_OK) { ctrl_arena_release(ar, mark); return st; }
    N = out->nx;
    np = sp.nx;
    for (j = 0; j < g->nu; ++j) if (rcol[j] > 0) extra += rcol[j] + 1;
    if (np + extra != N) { ctrl_arena_release(ar, mark); return CTRL_E_DIM; }
    /* proper part: E = I */
    for (j = 0; j < np; ++j) {
        for (i = 0; i < np; ++i) out->A[i + j * N] = sp.A[i + j * np];
        out->E[j + j * N] = 1.0;
    }
    for (j = 0; j < g->nu; ++j)
        for (i = 0; i < np; ++i) out->B[i + j * N] = sp.B[i + j * np];
    for (j = 0; j < np; ++j)
        for (i = 0; i < g->ny; ++i) out->C[i + j * g->ny] = sp.C[i + j * g->ny];
    memcpy(out->D, sp.D, (size_t)(g->ny * g->nu) * sizeof(double));
    /* polynomial chains, one per column with an improper entry */
    off = np;
    for (j = 0; j < g->nu; ++j) {
        ctrl_int L = rcol[j] + 1;
        for (i = 0; i < g->ny; ++i) out->D[i + j * g->ny] += P[(i + j * g->ny) * (rmax + 1)];
        if (rcol[j] == 0) continue;
        for (m = 0; m < L; ++m) {
            out->A[(off + m) + (off + m) * N] = 1.0;
            if (m + 1 < L) out->E[(off + m) + (off + m + 1) * N] = 1.0;
        }
        out->B[(off + L - 1) + j * N] = 1.0;
        for (i = 0; i < g->ny; ++i)
            for (m = 1; m <= rcol[j]; ++m)
                out->C[i + (off + L - 1 - m) * g->ny] = -P[(i + j * g->ny) * (rmax + 1) + m];
        off += L;
    }
    ctrl_arena_release(ar, mark);
    return CTRL_OK;
}
