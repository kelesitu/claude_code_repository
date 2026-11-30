/*
 * test_ss.c - unit tests for ctrl_ss (Linux, gcc/clang; ASan/TSan builds).
 *
 * Strategy: every operation is checked through its input-output
 * behaviour. The frequency response of the result at random complex
 * points is compared with the same composition done directly on the
 * operands' responses (complex matrix algebra written here, independent
 * of the library). State ordering is checked on small explicit examples.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include "ctrl/ctrl_ss.h"

static int g_fail = 0, g_checks = 0;
#define CHECK(cond, ...) do { ++g_checks; if (!(cond)) { ++g_fail; \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)
#define OK(expr) do { int st_ = (expr); ++g_checks; if (st_ != CTRL_OK) { ++g_fail; \
    printf("FAIL %s:%d: %s -> %s\n", __FILE__, __LINE__, #expr, ctrl_status_str(st_)); } } while (0)

/* ---- deterministic random numbers (test-local state) ------------------- */
static unsigned long long rng_state = 88172645463325252ULL;
static double urand(void)
{
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / 9007199254740992.0;
}
static double nrand(void)
{
    double u1 = urand() + 1e-300, u2 = urand();
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}

/* ---- complex matrix helpers (column-major) ------------------------------- */
typedef ctrl_cplx cx;
static cx cadd(cx a, cx b) { cx r; r.re = a.re + b.re; r.im = a.im + b.im; return r; }
static cx csub(cx a, cx b) { cx r; r.re = a.re - b.re; r.im = a.im - b.im; return r; }
static cx cmul(cx a, cx b) { cx r; r.re = a.re * b.re - a.im * b.im; r.im = a.re * b.im + a.im * b.re; return r; }
static cx cdiv(cx a, cx b) { double d = b.re * b.re + b.im * b.im; cx r;
    r.re = (a.re * b.re + a.im * b.im) / d; r.im = (a.im * b.re - a.re * b.im) / d; return r; }
static double cabs_(cx a) { return hypot(a.re, a.im); }

typedef struct { int r, c; cx *v; } cmat;
static cmat cm_new(int r, int c) { cmat m; m.r = r; m.c = c; m.v = (cx *)calloc((size_t)(r * c + 1), sizeof(cx)); return m; }
static void cm_free(cmat *m) { free(m->v); m->v = NULL; }
#define AT(m, i, j) ((m).v[(i) + (j) * (m).r])
static cmat cm_mul(cmat a, cmat b) { cmat r = cm_new(a.r, b.c); int i, j, k;
    for (i = 0; i < a.r; ++i) for (j = 0; j < b.c; ++j) for (k = 0; k < a.c; ++k) {
        AT(r, i, j) = cadd(AT(r, i, j), cmul(AT(a, i, k), AT(b, k, j))); }
    return r; }
static cmat cm_add(cmat a, cmat b, double sb) { cmat r = cm_new(a.r, a.c); int i;
    for (i = 0; i < a.r * a.c; ++i) { r.v[i].re = a.v[i].re + sb * b.v[i].re; r.v[i].im = a.v[i].im + sb * b.v[i].im; } return r; }
static cmat cm_eye(int n) { cmat r = cm_new(n, n); int i; for (i = 0; i < n; ++i) AT(r, i, i).re = 1.0; return r; }
/* inverse by Gauss-Jordan with partial pivoting */
static cmat cm_inv(cmat a) { int n = a.r, i, j, k; cmat m = cm_new(n, n), r = cm_eye(n);
    memcpy(m.v, a.v, sizeof(cx) * (size_t)(n * n));
    for (k = 0; k < n; ++k)
      { int p = k; double best = cabs_(AT(m, k, k));
        for (i = k + 1; i < n; ++i) if (cabs_(AT(m, i, k)) > best) { best = cabs_(AT(m, i, k)); p = i; }
        if (p != k) for (j = 0; j < n; ++j) { cx t = AT(m, k, j); AT(m, k, j) = AT(m, p, j); AT(m, p, j) = t;
            t = AT(r, k, j); AT(r, k, j) = AT(r, p, j); AT(r, p, j) = t; }
        { cx piv = AT(m, k, k);
          for (j = 0; j < n; ++j) { AT(m, k, j) = cdiv(AT(m, k, j), piv); AT(r, k, j) = cdiv(AT(r, k, j), piv); } }
        for (i = 0; i < n; ++i) if (i != k) { cx f = AT(m, i, k);
            for (j = 0; j < n; ++j) { AT(m, i, j) = csub(AT(m, i, j), cmul(f, AT(m, k, j)));
                                      AT(r, i, j) = csub(AT(r, i, j), cmul(f, AT(r, k, j))); } } }
    cm_free(&m); return r; }
static cmat cm_sel(cmat a, int nr, const ctrl_int *rows, int nc, const ctrl_int *cols) {
    cmat r = cm_new(nr, nc); int i, j;
    for (i = 0; i < nr; ++i) for (j = 0; j < nc; ++j) { AT(r, i, j) = AT(a, rows[i], cols[j]); }
    return r; }
static double cm_maxdiff(cmat a, cmat b) { double d = 0, s = 1; int i;
    if (a.r != b.r || a.c != b.c) return HUGE_VAL;
    for (i = 0; i < a.r * a.c; ++i) { double e = cabs_(csub(a.v[i], b.v[i])); if (e > d) d = e;
        if (cabs_(b.v[i]) > s) s = cabs_(b.v[i]); }
    return d / s; }

/* ---- model helpers ----------------------------------------------------------- */
static unsigned char g_buf[1 << 22];

static ctrl_ss rand_ss(ctrl_arena *ar, ctrl_int nx, ctrl_int ny, ctrl_int nu, double Ts)
{
    ctrl_ss s; ctrl_int i;
    ctrl_ss_alloc(&s, nx, ny, nu, Ts, ar);
    for (i = 0; i < nx * nx; ++i) s.A[i] = nrand();
    for (i = 0; i < nx; ++i) s.A[i + i * nx] -= 3.0;
    for (i = 0; i < nx * nu; ++i) s.B[i] = nrand();
    for (i = 0; i < ny * nx; ++i) s.C[i] = nrand();
    for (i = 0; i < ny * nu; ++i) s.D[i] = nrand();
    return s;
}

static cmat resp(const ctrl_ss *s, cx z, ctrl_arena *ar)
{
    cmat H = cm_new((int)s->ny, (int)s->nu);
    int st = ctrl_ss_evalfr(H.v, s, z, ar);
    if (st != CTRL_OK) { ++g_fail; printf("evalfr failed: %s\n", ctrl_status_str(st)); }
    return H;
}

/* compare a result's response with an expected response at points z */
#define NPTS 3
static cx g_pts[NPTS];
static void init_pts(void) { g_pts[0].re = 0.0; g_pts[0].im = 0.7; g_pts[1].re = 0.3; g_pts[1].im = 2.1;
                             g_pts[2].re = -0.2; g_pts[2].im = 13.0; }

static void expect_resp(const char *name, const ctrl_ss *res, cmat (*expected)(cx, void *), void *ctx,
                        ctrl_arena *ar)
{
    int k;
    for (k = 0; k < NPTS; ++k) {
        cmat H = resp(res, g_pts[k], ar), E = expected(g_pts[k], ctx);
        double d = cm_maxdiff(H, E);
        CHECK(d < 1e-10, "%s: response mismatch %.3e at point %d", name, d, k);
        cm_free(&H); cm_free(&E);
    }
}

/* ---- contexts for expected responses --------------------------------------- */
typedef struct { const ctrl_ss *a, *b; ctrl_arena *ar; double k; int nr, nc;
                 const ctrl_int *rows, *cols, *r2, *c2; int n2; } ctx2;

static cmat e_plus(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_add(A, B, c->k); cm_free(&A); cm_free(&B); return R; }
static cmat e_mtimes(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_mul(A, B); cm_free(&A); cm_free(&B); return R; }
static cmat e_scale(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar); int i;
    for (i = 0; i < A.r * A.c; ++i) { A.v[i].re *= c->k; A.v[i].im *= c->k; } return A; }
static cmat e_inv(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), R = cm_inv(A);
    cm_free(&A); return R; }
static cmat e_append(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_new(A.r + B.r, A.c + B.c); int i, j;
    for (i = 0; i < A.r; ++i) for (j = 0; j < A.c; ++j) AT(R, i, j) = AT(A, i, j);
    for (i = 0; i < B.r; ++i) for (j = 0; j < B.c; ++j) AT(R, A.r + i, A.c + j) = AT(B, i, j);
    cm_free(&A); cm_free(&B); return R; }
static cmat e_horz(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_new(A.r, A.c + B.c); int i, j;
    for (i = 0; i < A.r; ++i) { for (j = 0; j < A.c; ++j) AT(R, i, j) = AT(A, i, j);
                                for (j = 0; j < B.c; ++j) AT(R, i, A.c + j) = AT(B, i, j); }
    cm_free(&A); cm_free(&B); return R; }
static cmat e_vert(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_new(A.r + B.r, A.c); int i, j;
    for (j = 0; j < A.c; ++j) { for (i = 0; i < A.r; ++i) AT(R, i, j) = AT(A, i, j);
                                for (i = 0; i < B.r; ++i) AT(R, A.r + i, j) = AT(B, i, j); }
    cm_free(&A); cm_free(&B); return R; }
static cmat e_sub(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar);
    cmat R = cm_sel(A, c->nr, c->rows, c->nc, c->cols); cm_free(&A); return R; }
/* feedback: y1 = (I - s Ha F Hb G)^-1 Ha v, F: nu1 x ny2 (rows feedin), G: nu2 x ny1 */
static cmat e_feedback(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    int nu1 = A.c, ny1 = A.r, i; cmat F = cm_new(nu1, B.r), G = cm_new(B.c, ny1), T1, T2, T3, I, K, R;
    for (i = 0; i < B.r; ++i) AT(F, c->rows ? (int)c->rows[i] : i, i).re = 1.0;
    for (i = 0; i < B.c; ++i) AT(G, i, c->cols ? (int)c->cols[i] : i).re = 1.0;
    T1 = cm_mul(A, F); T2 = cm_mul(T1, B); T3 = cm_mul(T2, G); I = cm_eye(ny1);
    K = cm_add(I, T3, -c->k); cm_free(&I); I = cm_inv(K); R = cm_mul(I, A);
    cm_free(&A); cm_free(&B); cm_free(&F); cm_free(&G); cm_free(&T1); cm_free(&T2); cm_free(&T3);
    cm_free(&I); cm_free(&K); return R; }
/* lower lft: a = [a11 a12; a21 a22] (a22: ny x nu), Fl = a11 + a12 b (I - a22 b)^-1 a21 */
static cmat e_lft(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    int nu = B.r, ny = B.c, p1 = A.r - ny, m1 = A.c - nu, i, j;
    cmat a11 = cm_new(p1, m1), a12 = cm_new(p1, nu), a21 = cm_new(ny, m1), a22 = cm_new(ny, nu), T, I, K, Ki, X, Y, R;
    for (i = 0; i < A.r; ++i) for (j = 0; j < A.c; ++j) {
        if (i < p1 && j < m1) AT(a11, i, j) = AT(A, i, j);
        else if (i < p1) AT(a12, i, j - m1) = AT(A, i, j);
        else if (j < m1) AT(a21, i - p1, j) = AT(A, i, j);
        else AT(a22, i - p1, j - m1) = AT(A, i, j); }
    T = cm_mul(a22, B); I = cm_eye(ny); K = cm_add(I, T, -1.0); Ki = cm_inv(K);
    X = cm_mul(B, Ki); Y = cm_mul(a12, X); cm_free(&X); X = cm_mul(Y, a21); R = cm_add(a11, X, 1.0);
    cm_free(&A); cm_free(&B); cm_free(&a11); cm_free(&a12); cm_free(&a21); cm_free(&a22); cm_free(&T);
    cm_free(&I); cm_free(&K); cm_free(&Ki); cm_free(&X); cm_free(&Y); return R; }

/* ======================================================================== */

static void test_state_order(ctrl_arena *ar)
{
    double a1 = -1, b1 = 1, c1 = 1, d1 = 0, a2 = -2, b2 = 1, c2 = 1, d2 = 0;
    ctrl_ss s1, s2, r;
    OK(ctrl_ss_create(&s1, 1, 1, 1, &a1, &b1, &c1, &d1, 0.0, ar));
    OK(ctrl_ss_create(&s2, 1, 1, 1, &a2, &b2, &c2, &d2, 0.0, ar));
    OK(ctrl_ss_mtimes(&r, &s1, &s2, ar));
    CHECK(r.nx == 2 && r.A[0] == -1 && r.A[1] == 0 && r.A[2] == 1 && r.A[3] == -2,
          "mtimes state order [x1;x2], A = [-1 1; 0 -2]");
    OK(ctrl_ss_plus(&r, &s1, &s2, ar));
    CHECK(r.A[0] == -1 && r.A[3] == -2 && r.A[1] == 0 && r.A[2] == 0, "plus blkdiag order");
    OK(ctrl_ss_feedback(&r, &s1, &s2, 0, NULL, 0, NULL, -1.0, ar));
    /* closed loop: x1' = -x1 + (v - x2), x2' = -2 x2 + x1 -> A = [-1 -1; 1 -2] */
    CHECK(r.A[0] == -1 && r.A[1] == 1 && r.A[2] == -1 && r.A[3] == -2,
          "feedback A = [-1 -1; 1 -2] got [%g %g; %g %g]", r.A[0], r.A[2], r.A[1], r.A[3]);
    OK(ctrl_ss_series(&r, &s1, &s2, 0, NULL, NULL, ar));
    CHECK(r.A[0] == -2 && r.A[3] == -1 && r.A[2] == 1, "series(s1,s2) = s2*s1 -> states [x2;x1]");
}

static void test_arith(ctrl_arena *ar)
{
    ctrl_ss a, b, r, t;
    ctx2 c;
    double M[6] = {1, -2, 0.5, 3, 2, -1};
    memset(&c, 0, sizeof c); c.ar = ar;
    a = rand_ss(ar, 3, 2, 2, 0.0); b = rand_ss(ar, 2, 2, 2, 0.0);
    c.a = &a; c.b = &b;
    OK(ctrl_ss_plus(&r, &a, &b, ar));  c.k = 1.0;  expect_resp("plus", &r, e_plus, &c, ar);
    OK(ctrl_ss_minus(&r, &a, &b, ar)); c.k = -1.0; expect_resp("minus", &r, e_plus, &c, ar);
    OK(ctrl_ss_uminus(&r, &a, ar));    c.k = -1.0; expect_resp("uminus", &r, e_scale, &c, ar);
    OK(ctrl_ss_scale_left(&r, 2.5, &a, ar)); c.k = 2.5; expect_resp("scale_left", &r, e_scale, &c, ar);
    OK(ctrl_ss_scale_right(&r, &a, -0.5, ar)); c.k = -0.5; expect_resp("scale_right", &r, e_scale, &c, ar);
    OK(ctrl_ss_mtimes(&r, &a, &b, ar)); expect_resp("mtimes", &r, e_mtimes, &c, ar);
    OK(ctrl_ss_inv(&r, &a, ar)); expect_resp("inv", &r, e_inv, &c, ar);
    OK(ctrl_ss_mpower(&r, &a, 3, ar));
    OK(ctrl_ss_mtimes(&t, &a, &a, ar)); c.a = &t; c.b = &a; expect_resp("mpower3", &r, e_mtimes, &c, ar);
    CHECK(r.nx == 9, "mpower(3) order 9, got %ld", (long)r.nx);
    OK(ctrl_ss_mpower(&r, &a, -1, ar)); c.a = &a; expect_resp("mpower-1", &r, e_inv, &c, ar);
    OK(ctrl_ss_mpower(&r, &a, 0, ar));
    CHECK(r.nx == 0 && r.D[0] == 1 && r.D[1] == 0 && r.D[3] == 1, "mpower(0) = identity");
    /* matrix products: M is 3x2 (left) */
    {
        ctrl_ss sM; ctrl_ss_static(&sM, 3, 2, M, 0.0, ar);
        OK(ctrl_ss_lmul(&r, 3, M, &a, ar)); c.a = &sM; c.b = &a; expect_resp("lmul", &r, e_mtimes, &c, ar);
    }
    {
        ctrl_ss sM; ctrl_ss_static(&sM, 2, 3, M, 0.0, ar);
        OK(ctrl_ss_rmul(&r, &a, 3, M, ar)); c.a = &a; c.b = &sM; expect_resp("rmul", &r, e_mtimes, &c, ar);
    }
    /* errors */
    {
        ctrl_ss d = rand_ss(ar, 1, 3, 2, 0.0);
        CHECK(ctrl_ss_plus(&r, &a, &d, ar) == CTRL_E_DIM, "plus dim error");
        CHECK(ctrl_ss_mtimes(&r, &d, &d, ar) == CTRL_E_DIM, "mtimes dim error");
        d = rand_ss(ar, 1, 2, 2, 0.0); memset(d.D, 0, sizeof(double) * 4);
        OK(ctrl_ss_inv(&r, &d, ar));
        CHECK(r.E != NULL && r.nx == 3, "inv singular D -> descriptor of order nx+ny");
    }
}

/* scalar (SISO) expansion: response of s*ones(p,m) + M and s*M */
static cmat e_plus_exp(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_new(B.r, B.c); int i; for (i = 0; i < B.r * B.c; ++i) R.v[i] = cadd(A.v[0], B.v[i]);
    cm_free(&A); cm_free(&B); return R; }
static cmat e_times_exp(cx z, void *p) { ctx2 *c = (ctx2 *)p; cmat A = resp(c->a, z, c->ar), B = resp(c->b, z, c->ar);
    cmat R = cm_new(B.r, B.c); int i; for (i = 0; i < B.r * B.c; ++i) R.v[i] = cmul(A.v[0], B.v[i]);
    cm_free(&A); cm_free(&B); return R; }

static void test_expand(ctrl_arena *ar)
{
    ctrl_ss s = rand_ss(ar, 2, 1, 1, 0.0), m = rand_ss(ar, 3, 2, 3, 0.0), r, sq, ref;
    ctx2 c; ctrl_int i;
    memset(&c, 0, sizeof c); c.ar = ar; c.a = &s; c.b = &m;
    OK(ctrl_ss_plus(&r, &s, &m, ar)); expect_resp("siso+mimo", &r, e_plus_exp, &c, ar);
    CHECK(r.nx == 5 && r.ny == 2 && r.nu == 3, "siso+mimo shares states (order 5)");
    OK(ctrl_ss_plus(&r, &m, &s, ar)); expect_resp("mimo+siso", &r, e_plus_exp, &c, ar);
    OK(ctrl_ss_mtimes(&r, &s, &m, ar)); expect_resp("siso*mimo", &r, e_times_exp, &c, ar);
    CHECK(r.nx == 2 * 2 + 3, "siso*mimo copies states per output (order 7)");
    OK(ctrl_ss_mtimes(&r, &m, &s, ar)); expect_resp("mimo*siso", &r, e_times_exp, &c, ar);
    CHECK(r.nx == 3 + 2 * 3, "mimo*siso copies states per input (order 9)");
    /* sys^-2 == inv(sys^2), element-wise */
    {
        ctrl_ss a = rand_ss(ar, 2, 2, 2, 0.0);
        OK(ctrl_ss_mpower(&r, &a, -2, ar));
        OK(ctrl_ss_mtimes(&sq, &a, &a, ar));
        OK(ctrl_ss_inv(&ref, &sq, ar));
        for (i = 0; i < r.nx * r.nx; ++i) CHECK(r.A[i] == ref.A[i], "mpower(-2) == inv(a^2)");
    }
}

/* ---- descriptor models -------------------------------------------------- */
/* independent evaluation: H = D + C inv(zE - A) B with the test's own inverse */
static cmat resp_ref(const ctrl_ss *s, cx z)
{
    int n = (int)s->nx, i, j; cmat M = cm_new(n, n), Mi, Bm = cm_new(n, (int)s->nu),
        Cm = cm_new((int)s->ny, n), T, H = cm_new((int)s->ny, (int)s->nu);
    for (i = 0; i < n; ++i) for (j = 0; j < n; ++j) {
        double e = s->E ? s->E[i + j * n] : (i == j);
        AT(M, i, j).re = z.re * e - s->A[i + j * n]; AT(M, i, j).im = z.im * e; }
    for (i = 0; i < n; ++i) for (j = 0; j < s->nu; ++j) AT(Bm, i, j).re = s->B[i + j * n];
    for (i = 0; i < s->ny; ++i) for (j = 0; j < n; ++j) AT(Cm, i, j).re = s->C[i + j * s->ny];
    { cmat MB; Mi = cm_inv(M); MB = cm_mul(Mi, Bm); T = cm_mul(Cm, MB); cm_free(&MB); }
    for (i = 0; i < s->ny; ++i) for (j = 0; j < s->nu; ++j) {
        AT(H, i, j) = AT(T, i, j); AT(H, i, j).re += s->D[i + j * s->ny]; }
    cm_free(&M); cm_free(&Mi); cm_free(&Bm); cm_free(&Cm); cm_free(&T);
    return H;
}

/* random regular descriptor: nf finite modes, ninf infinite modes (nilpotent
 * shift block -> improper when ninf >= 2), hidden by similarities */
static ctrl_ss rand_dss(ctrl_arena *ar, ctrl_int nf, ctrl_int ninf, ctrl_int ny, ctrl_int nu)
{
    ctrl_int n = nf + ninf, i, j, k;
    double *Ew = (double *)calloc((size_t)(n * n), sizeof(double)),
           *Aw = (double *)calloc((size_t)(n * n), sizeof(double)),
           *T = (double *)malloc(sizeof(double) * (size_t)(n * n)),
           *S = (double *)malloc(sizeof(double) * (size_t)(n * n)),
           *tmp = (double *)calloc((size_t)(n * n), sizeof(double));
    ctrl_ss s;
    for (i = 0; i < nf; ++i) { Ew[i + i * n] = 1.0; for (j = 0; j < nf; ++j) Aw[i + j * n] = 0.3 * nrand(); Aw[i + i * n] -= 2.0; }
    for (i = 0; i < ninf; ++i) { Aw[(nf + i) * (n + 1)] = 1.0; if (i + 1 < ninf) Ew[(nf + i) + (nf + i + 1) * n] = 1.0; }
    for (i = 0; i < n * n; ++i) { T[i] = 0.5 * nrand(); S[i] = 0.5 * nrand(); }
    for (i = 0; i < n; ++i) { T[i * (n + 1)] += 3.0; S[i * (n + 1)] += 3.0; }
    ctrl_ss_alloc_e(&s, n, ny, nu, 0.0, 1, ar);
    /* E = T*Ew*S, A = T*Aw*S */
    for (k = 0; k < 2; ++k) {
        double *W = k ? Aw : Ew, *O = k ? s.A : s.E; int a, b, c;
        memset(tmp, 0, sizeof(double) * (size_t)(n * n));
        for (a = 0; a < n; ++a) for (b = 0; b < n; ++b) for (c = 0; c < n; ++c) tmp[a + b * n] += T[a + c * n] * W[c + b * n];
        for (a = 0; a < n; ++a) for (b = 0; b < n; ++b) { O[a + b * n] = 0; for (c = 0; c < n; ++c) O[a + b * n] += tmp[a + c * n] * S[c + b * n]; }
    }
    for (i = 0; i < n * nu; ++i) s.B[i] = nrand();
    for (i = 0; i < ny * n; ++i) s.C[i] = nrand();
    for (i = 0; i < ny * nu; ++i) s.D[i] = nrand();
    free(Ew); free(Aw); free(T); free(S); free(tmp);
    return s;
}

static void check_ref(const char *name, const ctrl_ss *s, ctrl_arena *ar)
{
    int k;
    for (k = 0; k < NPTS; ++k) {
        cmat H = resp(s, g_pts[k], ar), R = resp_ref(s, g_pts[k]);
        double d = cm_maxdiff(H, R);
        CHECK(d < 1e-10, "%s: evalfr vs independent %.3e", name, d);
        cm_free(&H); cm_free(&R);
    }
}

static void test_descriptor(ctrl_arena *ar)
{
    ctrl_ss pd, d1, d2, s1, M, r, t;
    ctx2 c;
    int k;
    double A[4] = {1, 0, 0, 1}, E[4] = {0, 0, 1, 0}, B[2] = {0, -1}, C[2] = {1, 0}, D = 0.5;
    memset(&c, 0, sizeof c); c.ar = ar;
    /* H(s) = 0.5 + s */
    OK(ctrl_ss_create_dss(&pd, 2, 1, 1, A, B, C, &D, E, 0.0, ar));
    for (k = 0; k < NPTS; ++k) {
        cmat H = resp(&pd, g_pts[k], ar);
        cx want = g_pts[k]; want.re += 0.5;
        CHECK(cabs_(csub(H.v[0], want)) < 1e-12, "PD descriptor response 0.5 + s");
        cm_free(&H);
    }
    d1 = rand_dss(ar, 2, 2, 1, 1);      /* improper */
    d2 = rand_dss(ar, 2, 1, 1, 1);      /* index 1 */
    s1 = rand_ss(ar, 2, 1, 1, 0.0);
    M = rand_ss(ar, 3, 2, 2, 0.0);
    check_ref("evalfr improper", &d1, ar);
    check_ref("evalfr index1", &d2, ar);
    c.a = &d1; c.b = &s1;
    OK(ctrl_ss_plus(&r, &d1, &s1, ar)); c.k = 1.0; expect_resp("dss+ss", &r, e_plus, &c, ar);
    CHECK(r.E && r.E[4 + 4 * 6] == 1.0 && r.E[5 + 5 * 6] == 1.0 && r.E[4 + 5 * 6] == 0.0, "dss+ss: identity block for ss part");
    OK(ctrl_ss_mtimes(&r, &d1, &s1, ar)); expect_resp("dss*ss", &r, e_mtimes, &c, ar);
    c.a = &s1; c.b = &d1;
    OK(ctrl_ss_mtimes(&r, &s1, &d1, ar)); expect_resp("ss*dss", &r, e_mtimes, &c, ar);
    c.a = &d1; c.b = &d2; c.k = -1.0;
    OK(ctrl_ss_feedback(&r, &d1, &d2, 0, NULL, 0, NULL, -1.0, ar)); expect_resp("feedback dss", &r, e_feedback, &c, ar);
    check_ref("feedback dss (indep.)", &r, ar);
    c.a = &d1; c.b = &M;
    OK(ctrl_ss_append(&r, &d1, &M, ar)); expect_resp("append dss", &r, e_append, &c, ar);
    OK(ctrl_ss_plus(&r, &d1, &M, ar)); expect_resp("siso dss + mimo", &r, e_plus_exp, &c, ar);
    OK(ctrl_ss_mtimes(&r, &d1, &M, ar)); expect_resp("siso dss * mimo", &r, e_times_exp, &c, ar);
    c.a = &d1;
    OK(ctrl_ss_inv(&r, &d1, ar)); expect_resp("inv dss (D invertible)", &r, e_inv, &c, ar);
    CHECK(r.nx == d1.nx + 1, "inv of a descriptor model uses the augmented form");
    /* inverse of a strictly proper model is a descriptor model */
    {
        ctrl_ss sp = rand_ss(ar, 3, 1, 1, 0.0);
        sp.D[0] = 0.0;
        OK(ctrl_ss_inv(&r, &sp, ar));
        CHECK(r.E && r.nx == 4, "inv strictly proper -> descriptor of order 4");
        c.a = &sp; expect_resp("inv strictly proper", &r, e_inv, &c, ar);
        check_ref("inv strictly proper (indep.)", &r, ar);
    }
    /* lft with an improper controller */
    {
        ctrl_ss P = rand_ss(ar, 3, 2, 2, 0.0);
        P.D[3] = 0.0;   /* P22 = 0: well-posed with improper K */
        c.a = &P; c.b = &d1;
        OK(ctrl_ss_lft(&r, &P, &d1, -1, -1, ar)); expect_resp("lft improper K", &r, e_lft, &c, ar);
        check_ref("lft improper K (indep.)", &r, ar);
    }
    /* sminreal keeps E consistent */
    OK(ctrl_ss_append(&t, &d1, &s1, ar));
    {
        ctrl_int rows[1] = {0}, cols[1] = {0};
        ctrl_ss sub;
        OK(ctrl_ss_subsys(&sub, &t, 1, rows, 1, cols, ar));
        OK(ctrl_ss_sminreal(&r, &sub, ar));
        CHECK(r.nx == 4 && r.E != NULL, "sminreal drops the unrelated ss block (nx=%ld)", (long)r.nx);
        c.a = &d1; c.k = 1.0; expect_resp("sminreal dss", &r, e_scale, &c, ar);
    }
}

static void test_ts(ctrl_arena *ar)
{
    ctrl_ss c1 = rand_ss(ar, 2, 1, 1, 0.0), d1 = rand_ss(ar, 2, 1, 1, 0.1),
            d2 = rand_ss(ar, 2, 1, 1, 0.2), u1 = rand_ss(ar, 2, 1, 1, -1.0), r, k;
    double two = 2.0;
    CHECK(ctrl_ss_plus(&r, &c1, &d1, ar) == CTRL_E_TS, "cont + disc -> Ts error");
    CHECK(ctrl_ss_plus(&r, &d1, &d2, ar) == CTRL_E_TS, "Ts mismatch error");
    OK(ctrl_ss_plus(&r, &u1, &d1, ar)); CHECK(r.Ts == 0.1, "unspecified + 0.1 -> 0.1");
    CHECK(ctrl_ss_plus(&r, &c1, &u1, ar) == CTRL_E_TS, "cont + unspecified -> error");
    ctrl_ss_static(&k, 1, 1, &two, 0.0, ar);
    OK(ctrl_ss_mtimes(&r, &k, &d1, ar)); CHECK(r.Ts == 0.1, "static(Ts=0) * disc -> disc");
}

static void test_concat(ctrl_arena *ar)
{
    ctrl_ss a = rand_ss(ar, 2, 2, 3, 0.0), b = rand_ss(ar, 3, 2, 1, 0.0), d = rand_ss(ar, 1, 1, 3, 0.0), r;
    ctx2 c; ctrl_int rows[3] = {1, 0, 1}, cols[2] = {2, 0};
    memset(&c, 0, sizeof c); c.ar = ar; c.a = &a; c.b = &b;
    OK(ctrl_ss_append(&r, &a, &b, ar)); expect_resp("append", &r, e_append, &c, ar);
    OK(ctrl_ss_horzcat(&r, &a, &b, ar)); expect_resp("horzcat", &r, e_horz, &c, ar);
    c.b = &d;
    OK(ctrl_ss_vertcat(&r, &a, &d, ar)); expect_resp("vertcat", &r, e_vert, &c, ar);
    CHECK(ctrl_ss_horzcat(&r, &a, &d, ar) == CTRL_E_DIM, "horzcat dim error");
    c.nr = 3; c.rows = rows; c.nc = 2; c.cols = cols;
    OK(ctrl_ss_subsys(&r, &a, 3, rows, 2, cols, ar)); expect_resp("subsys", &r, e_sub, &c, ar);
    CHECK(r.nx == a.nx, "subsys keeps all states");
    rows[0] = 5;
    CHECK(ctrl_ss_subsys(&r, &a, 3, rows, 2, cols, ar) == CTRL_E_INDEX, "subsys index error");
}

static void test_intercon(ctrl_arena *ar)
{
    ctrl_ss a = rand_ss(ar, 3, 2, 2, 0.0), b = rand_ss(ar, 2, 2, 2, 0.0), r;
    ctrl_ss g = rand_ss(ar, 4, 3, 2, 0.0), k = rand_ss(ar, 1, 1, 1, 0.0);
    ctx2 c; ctrl_int fin[1] = {1}, fout[1] = {2};
    memset(&c, 0, sizeof c); c.ar = ar;
    c.a = &a; c.b = &b; c.k = -1.0;
    OK(ctrl_ss_feedback(&r, &a, &b, 0, NULL, 0, NULL, -1.0, ar)); expect_resp("feedback", &r, e_feedback, &c, ar);
    c.k = 1.0;
    OK(ctrl_ss_feedback(&r, &a, &b, 0, NULL, 0, NULL, 1.0, ar)); expect_resp("feedback+", &r, e_feedback, &c, ar);
    c.a = &g; c.b = &k; c.k = -1.0; c.rows = fin; c.cols = fout;
    OK(ctrl_ss_feedback(&r, &g, &k, 1, fin, 1, fout, -1.0, ar)); expect_resp("feedback idx", &r, e_feedback, &c, ar);
    CHECK(r.ny == 3 && r.nu == 2 && r.nx == 5, "feedback idx dims");
    /* lft: lower, P is 3x3 with 1x1 controller */
    {
        ctrl_ss P = rand_ss(ar, 4, 3, 3, 0.0), K = rand_ss(ar, 2, 1, 1, 0.0);
        c.a = &P; c.b = &K; c.rows = NULL; c.cols = NULL;
        OK(ctrl_ss_lft(&r, &P, &K, -1, -1, ar)); expect_resp("lft", &r, e_lft, &c, ar);
        CHECK(r.ny == 2 && r.nu == 2 && r.nx == 6, "lft dims");
        K = rand_ss(ar, 1, 2, 2, 0.0); c.b = &K;
        OK(ctrl_ss_lft(&r, &P, &K, 2, 2, ar)); expect_resp("lft nu ny", &r, e_lft, &c, ar);
    }
    /* parallel default equals plus; general form dims */
    {
        ctrl_int i1[1] = {0}, i2[1] = {1}, o1[1] = {2}, o2[1] = {0};
        ctrl_ss G2 = rand_ss(ar, 2, 2, 2, 0.0);
        c.a = &a; c.b = &b; c.k = 1.0;
        OK(ctrl_ss_parallel(&r, &a, &b, 0, NULL, NULL, 0, NULL, NULL, ar)); expect_resp("parallel", &r, e_plus, &c, ar);
        OK(ctrl_ss_parallel(&r, &g, &G2, 1, i1, i2, 1, o1, o2, ar));
        CHECK(r.nu == 1 + 1 + 1 && r.ny == 2 + 1 + 1, "parallel general dims %ldx%ld", (long)r.ny, (long)r.nu);
    }
    /* series with indices = b(:,i2) * a(o1,:) */
    {
        ctrl_int o1[2] = {0, 2}, i2[2] = {1, 0};
        ctrl_ss bs, as; ctrl_int ab[2] = {0, 1}, aa[2] = {0, 1};
        OK(ctrl_ss_series(&r, &g, &b, 2, o1, i2, ar));
        ctrl_ss_subsys(&bs, &b, 2, ab, 2, i2, ar);
        ctrl_ss_subsys(&as, &g, 2, o1, 2, aa, ar);
        c.a = &bs; c.b = &as; expect_resp("series idx", &r, e_mtimes, &c, ar);
    }
    /* algebraic loop that is singular: D1 = 1, D2 = 1, positive feedback */
    {
        double one = 1.0; ctrl_ss s1, s2;
        ctrl_ss_static(&s1, 1, 1, &one, 0.0, ar); ctrl_ss_static(&s2, 1, 1, &one, 0.0, ar);
        CHECK(ctrl_ss_feedback(&r, &s1, &s2, 0, NULL, 0, NULL, 1.0, ar) == CTRL_E_SINGULAR,
              "singular algebraic loop");
    }
}

static void test_sminreal(ctrl_arena *ar)
{
    ctrl_ss a = rand_ss(ar, 5, 1, 1, 0.0), r;
    ctx2 c; int i;
    /* states 3,4 (0-based) not reachable from u: B(3:4)=0 and A(3:4,0:2)=0 */
    for (i = 0; i < 3; ++i) { a.A[3 + i * 5] = 0; a.A[4 + i * 5] = 0; }
    a.B[3] = 0; a.B[4] = 0;
    OK(ctrl_ss_sminreal(&r, &a, ar));
    CHECK(r.nx == 3, "sminreal removes 2 states, got nx=%ld", (long)r.nx);
    memset(&c, 0, sizeof c); c.ar = ar; c.a = &a; c.k = 1.0;
    expect_resp("sminreal", &r, e_scale, &c, ar);
}

static void test_arena(void)
{
    unsigned char small[256];
    ctrl_arena ar; ctrl_ss s;
    ctrl_arena_init(&ar, small, sizeof small);
    CHECK(ctrl_ss_alloc(&s, 10, 10, 10, 0.0, &ar) == CTRL_E_NOMEM, "arena too small -> NOMEM");
    ctrl_arena_reset(&ar);
    OK(ctrl_ss_alloc(&s, 1, 1, 1, 0.0, &ar));
    CHECK(((size_t)s.A & 15) == 0, "arena alignment");
}

/* ---- threads: same work in parallel gives bitwise identical results ---- */
typedef struct { unsigned char *buf; size_t n; double out[64]; int st; } tjob;
static void *thread_work(void *p)
{
    tjob *j = (tjob *)p; ctrl_arena ar; ctrl_ss a, b, r; int i, rep;
    double A[9] = {-1, 0.2, 0, 0.1, -2, 0.3, 0, 0.4, -3}, B[6] = {1, 0, 1, 0, 1, 1},
           C[6] = {1, 0, 0, 1, 1, 1}, D[4] = {0.1, 0, 0, 0.2};
    ctrl_arena_init(&ar, j->buf, j->n);
    j->st = CTRL_OK;
    for (rep = 0; rep < 200; ++rep) {
        ctrl_arena_reset(&ar);
        ctrl_ss_create(&a, 3, 2, 2, A, B, C, D, 0.0, &ar);
        ctrl_ss_create(&b, 3, 2, 2, A, B, C, D, 0.0, &ar);
        if ((j->st = ctrl_ss_feedback(&r, &a, &b, 0, NULL, 0, NULL, -1.0, &ar)) != CTRL_OK) break;
        if ((j->st = ctrl_ss_inv(&b, &r, &ar)) != CTRL_OK) break;
    }
    for (i = 0; i < 36 && i < (int)(b.nx * b.nx); ++i) j->out[i] = b.A[i];
    return NULL;
}

static void test_threads(void)
{
    enum { NT = 8 };
    pthread_t th[NT]; tjob jobs[NT]; int t, i;
    for (t = 0; t < NT; ++t) { jobs[t].n = 1 << 16; jobs[t].buf = (unsigned char *)malloc(jobs[t].n);
                               memset(jobs[t].out, 0, sizeof jobs[t].out); }
    for (t = 0; t < NT; ++t) pthread_create(&th[t], NULL, thread_work, &jobs[t]);
    for (t = 0; t < NT; ++t) pthread_join(th[t], NULL);
    for (t = 0; t < NT; ++t) {
        CHECK(jobs[t].st == CTRL_OK, "thread %d status %d", t, jobs[t].st);
        for (i = 0; i < 36; ++i)
            CHECK(memcmp(&jobs[t].out[i], &jobs[0].out[i], sizeof(double)) == 0,
                  "thread %d result differs at %d", t, i);
        free(jobs[t].buf);
    }
}

int main(void)
{
    ctrl_arena ar;
    init_pts();
    ctrl_arena_init(&ar, g_buf, sizeof g_buf);
    test_state_order(&ar);
    test_arith(&ar);
    test_ts(&ar);
    test_expand(&ar);
    test_descriptor(&ar);
    test_concat(&ar);
    test_intercon(&ar);
    test_sminreal(&ar);
    test_arena();
    test_threads();
    printf("test_ss: %d checks, %d failures, arena peak %lu bytes\n", g_checks, g_fail,
           (unsigned long)ar.peak);
    return g_fail ? 1 : 0;
}
