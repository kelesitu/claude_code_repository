#!/usr/bin/env python3
"""
test_robust.py - check the Robust Control functions (ctrl_mu.c: mussv /
mussvextract, ctrl_lft.c: loopsens, ctrl_robstab.c: diskmargin / robstab)
against independent NumPy / SciPy computations on random systems
(MATLAB comparison is done by N4).

References:
  mu of a rank-one M = u v^H with scalar complex blocks: sum |u_i| |v_i|;
  one full block: sigma_max(M); up to three complex blocks (scalar or
  full): mu = inf_D sigma_max(D M D^-1) (exact), minimized here with SciPy.
  Disk margins: alpha = 1 / sup_w mu(S - aI), S = (I + L)^-1, on a dense
  grid refined by bounded scalar optimization.

    python3 tests/py/test_robust.py [--lib build/libctrl.so]
"""
import argparse
import ctypes as ct
import os
import sys

import numpy as np
import scipy.optimize as so

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ref_check import SS, Arena  # noqa: E402
from ref_lft import BLOCK, LFT  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
P = ct.POINTER
DP = P(ct.c_double)
IP = P(ct.c_ssize_t)


class MuBlk(ct.Structure):
    _fields_ = [(n, ct.c_ssize_t) for n in ("nblk", "nr", "nc", "nd", "ng", "np", "nreal")] + \
               [(n, IP) for n in ("kind", "r", "c", "ro", "co", "perm", "poff")]


class MuInfo(ct.Structure):
    _fields_ = [("bnds", ct.c_double * 2), ("dvec", DP), ("gvec", DP), ("pvec", DP), ("sens", DP)]


class DiskM(ct.Structure):
    _fields_ = [("GainMargin", ct.c_double * 2), ("PhaseMargin", ct.c_double * 2),
                ("DiskMargin", ct.c_double), ("LowerBound", ct.c_double),
                ("UpperBound", ct.c_double), ("Frequency", ct.c_double), ("cert", ct.c_int)]


class StabMarg(ct.Structure):
    _fields_ = [("LowerBound", ct.c_double), ("UpperBound", ct.c_double),
                ("CriticalFrequency", ct.c_double), ("cert", ct.c_int)]


class MuPeak(ct.Structure):
    _fields_ = [("bnds", ct.c_double * 2), ("Frequency", ct.c_double), ("cert", ct.c_int)]


def fptr(a):
    return a.ctypes.data_as(DP)


class Lib:
    def __init__(self, path):
        self.L = ct.CDLL(path)
        self.buf = ct.create_string_buffer(1 << 26)
        self.ar = Arena()
        self.L.ctrl_arena_init(ct.byref(self.ar), self.buf, ct.c_size_t(1 << 26))
        self.keep = []

    def reset(self):
        self.L.ctrl_arena_reset(ct.byref(self.ar))
        self.keep = []

    def mk(self, A, B, C, D, Ts=0.0):
        s = SS()
        A, B, C, D = (np.asfortranarray(np.atleast_2d(X), float) for X in (A, B, C, D))
        s.nx, s.ny, s.nu, s.Ts = A.shape[0], D.shape[0], D.shape[1], Ts
        for nm, M in (("A", A), ("B", B), ("C", C), ("D", D)):
            self.keep.append(M)
            setattr(s, nm, fptr(M))
        s.E = None
        return s


def ss_np(s):
    """numpy (A, B, C, D) of a C ctrl_ss (explicit models only)"""
    nx, ny, nu = s.nx, s.ny, s.nu

    def get(p, r, c):
        if r * c == 0:
            return np.zeros((r, c))
        return np.ctypeslib.as_array(p, shape=(r * c,)).reshape((r, c), order="F").copy()
    assert not s.E, "descriptor output"
    return get(s.A, nx, nx), get(s.B, nx, nu), get(s.C, ny, nx), get(s.D, ny, nu)


def fr(sys_, s):
    A, B, C, D = sys_
    if A.shape[0] == 0:
        return D.astype(complex)
    return C @ np.linalg.solve(s * np.eye(A.shape[0]) - A, B) + D


def pt(w, Ts):
    return 1j * w if Ts == 0 else np.exp(1j * w * Ts)


def rss(rng, n, p, m, Ts=0.0):
    A = rng.standard_normal((n, n))
    if Ts == 0:
        A -= (max(np.linalg.eigvals(A).real) + 0.3) * np.eye(n)
    else:
        A *= 0.9 / max(abs(np.linalg.eigvals(A)))
    return A, rng.standard_normal((n, m)), rng.standard_normal((p, n)), rng.standard_normal((p, m))


def rel(a, b):
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


class Checker:
    def __init__(self):
        self.n = 0
        self.fails = []

    def __call__(self, name, ok, msg=""):
        self.n += 1
        if not ok:
            self.fails.append(f"{name}: {msg}")
        return ok


# ---- mu references -------------------------------------------------------

def mu_dscale(M, sizes):
    """inf_D sigma_max(D M D^-1) for square full complex blocks of the
    given sizes (exact mu for up to three blocks)"""
    nb = len(sizes)
    if nb == 1:
        return np.linalg.norm(M, 2)
    idx = np.repeat(np.arange(nb), sizes)

    def f(x):
        d = np.exp(np.concatenate(([0.0], x)))[idx]
        return np.linalg.norm((d[:, None] * M) / d[None, :], 2)
    # sigma_max(D M D^-1) is convex in log d: one start suffices
    r = so.minimize(f, np.zeros(nb - 1), method="Nelder-Mead",
                    options=dict(xatol=1e-12, fatol=1e-15, maxiter=20000, maxfev=40000))
    return r.fun


def mussv(lib, M, blk, opt=0):
    """C mussv and mussvextract VDelta of one matrix: ub, lb, VDelta"""
    L = lib.L
    lib.reset()
    blk = np.asfortranarray(np.atleast_2d(np.asarray(blk, float)))
    lib.keep.append(blk)
    b = MuBlk()
    st = L.ctrl_mublk_init(ct.byref(b), fptr(blk), ct.c_ssize_t(blk.shape[0]), ct.byref(lib.ar))
    assert st == 0, st
    M = np.asfortranarray(np.asarray(M, complex))
    Mc = np.zeros(2 * M.size)
    Mc[0::2], Mc[1::2] = M.real.ravel(order="F"), M.imag.ravel(order="F")
    d, g = np.zeros(max(b.nd, 1)), np.zeros(max(b.ng, 1))
    p, s = np.zeros(2 * max(b.np, 1)), np.zeros(b.nblk)
    info = MuInfo()
    info.dvec, info.gvec, info.pvec, info.sens = fptr(d), fptr(g), fptr(p), fptr(s)
    st = L.ctrl_mussv(ct.byref(info), fptr(Mc), ct.byref(b), ct.c_uint(opt), None, ct.byref(lib.ar))
    assert st == 0, st
    ub, lb = info.bnds[0], info.bnds[1]
    VD = np.zeros(2 * b.nr * b.nc)
    st = L.ctrl_mussvextract(fptr(VD), *([None] * 9), ct.byref(b), ct.c_double(ub),
                             fptr(d), fptr(g), fptr(p))
    assert st == 0, st
    return ub, lb, (VD[0::2] + 1j * VD[1::2]).reshape((b.nc, b.nr), order="F")


def cert(M, VD, lb):
    """lower-bound certificate error: sigma_min(I - M VD) and | ||VD|| lb - 1 |"""
    n = M.shape[0]
    e1 = np.linalg.svd(np.eye(n) - M @ VD, compute_uv=False)[-1] / max(1.0, np.linalg.norm(M, 2) * np.linalg.norm(VD, 2))
    e2 = abs(np.linalg.norm(VD, 2) * lb - 1)
    return max(e1, e2)


def check_mussv(lib, rng, ck):
    cplx = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)  # noqa: E731
    for t in range(20):
        n = 2 + t % 4
        u, v = cplx(n), cplx(n)
        mu = np.sum(abs(u) * abs(v))
        ub, lb, VD = mussv(lib, np.outer(u, v.conj()), np.ones((n, 2)))
        ck(f"mussv rank-one {t}", rel(ub, mu) < 2e-6 and rel(lb, mu) < 2e-6,
           f"[{ub:.10g} {lb:.10g}] exact {mu:.10g}")
        ck(f"mussv rank-one cert {t}", cert(np.outer(u, v.conj()), VD, lb) < 1e-8)
    for t in range(10):
        n = 1 + t % 4
        M = cplx(n, n)
        s = np.linalg.norm(M, 2)
        ub, lb, VD = mussv(lib, M, [[n, n]])
        ck(f"mussv full {t}", rel(ub, s) < 2e-6 and rel(lb, s) < 2e-6, f"[{ub} {lb}] {s}")
    for t in range(30):
        sizes = [[1, 1, 1], [1, 2], [2, 1, 1], [1, 1], [3, 1]][t % 5]
        n = sum(sizes)
        M = cplx(n, n)
        blk = [[k, 1 if k == 1 and t % 2 else k] for k in sizes]
        mu = mu_dscale(M, sizes)
        ub, lb, VD = mussv(lib, M, blk)
        ck(f"mussv 3blk ub {t}", ub >= mu * (1 - 1e-7) and rel(ub, mu) < 1e-5, f"ub {ub:.10g} mu {mu:.10g}")
        ck(f"mussv 3blk lb {t}", lb <= mu * (1 + 1e-7) and lb >= mu * (1 - 1e-3), f"lb {lb:.10g} mu {mu:.10g}")
        ck(f"mussv 3blk cert {t}", cert(M, VD, lb) < 1e-8, f"{cert(M, VD, lb):.1e}")
    for t in range(12):
        # many scalar blocks, real or complex M: the D-scaling optimum is
        # often a kink (sigma_1 = sigma_2), certified by kink_cert without
        # AB13MD; the bound must still be the minimum (Nelder-Mead from
        # three starts as the reference: C is never above it)
        n = [5, 6, 8][t % 3]
        M = rng.standard_normal((n, n)) if t % 2 else cplx(n, n)
        ub, lb, VD = mussv(lib, M, np.ones((n, 2)))
        idx = np.arange(n)
        ref = np.inf
        for s0 in range(3):
            x0 = np.zeros(n - 1) if s0 == 0 else 0.3 * rng.standard_normal(n - 1)
            r = so.minimize(lambda x: np.linalg.norm(
                (np.exp(np.concatenate(([0.0], x)))[idx, None] * M)
                / np.exp(np.concatenate(([0.0], x)))[None, idx], 2), x0, method="Nelder-Mead",
                options=dict(xatol=1e-12, fatol=1e-15, maxiter=40000, maxfev=80000))
            ref = min(ref, r.fun)
        # ub is reported as MATLAB does, times (1 + 5e-7)
        ck(f"mussv {n} scalar blocks ub {t}", ub / (1 + 5e-7) <= ref * (1 + 1e-9) and lb <= ub,
           f"ub/(1+5e-7) {ub / (1 + 5e-7):.12g} reference {ref:.12g} lb {lb:.10g}")
        ck(f"mussv {n} scalar blocks cert {t}", lb == 0 or cert(M, VD, lb) < 1e-8)
    for t in range(10):
        # [1 0] (repeated complex scalar, k = 1) is the [1 1] block
        n = 2 + t % 3
        M = cplx(n, n)
        r0 = mussv(lib, M, np.tile([1.0, 0.0], (n, 1)))
        r1 = mussv(lib, M, np.ones((n, 2)))
        ck(f"mussv [1 0] = [1 1] {t}", r0[0] == r1[0] and r0[1] == r1[1] and np.array_equal(r0[2], r1[2]))
        # real scalars [-1 0]: real mu <= complex mu, real certificate
        ub, lb, VD = mussv(lib, M, np.tile([-1.0, 0.0], (n, 1)))
        ok = lb <= ub * (1 + 1e-12) and ub <= r1[0] * (1 + 1e-6)
        ck(f"mussv real {t}", ok, f"[{ub} {lb}] complex ub {r1[0]}")
        if lb > 0:
            ck(f"mussv real cert {t}", cert(M, VD, lb) < 1e-8 and np.max(abs(VD.imag)) == 0,
               f"{cert(M, VD, lb):.1e}")
    check_mussv_phase(lib, np.random.default_rng(20261209), ck)
    check_mussv_classes(lib, np.random.default_rng(20261206), ck)   # own stream: the later tests keep theirs


def check_mussv_phase(lib, rng, ck):
    """scalar complex blocks near a unitary matrix (sigma_1 ~ sigma_2: the
    power iteration stalls below mu there): the lower bound is a local
    maximum of rho(M Q) over unit-modulus diagonal Q (an independent BFGS
    on the phases from C's Delta cannot raise it) and VDelta certifies it"""
    def rho(M, th):
        A = M * np.exp(1j * th)[None, :]
        lam, X = np.linalg.eig(A)
        k = np.argmax(abs(lam))
        lL, Y = np.linalg.eig(A.conj().T)
        y, x, l_ = Y[:, np.argmin(abs(lL - lam[k].conj()))], X[:, k], lam[k]
        dl = 1j * (y.conj() @ M) * np.exp(1j * th) * x / (y.conj() @ x)
        return abs(l_), np.real(np.conj(l_) * dl) / abs(l_)
    for t in range(24):
        n = [4, 6, 8][t % 3]
        eps = [1e-1, 1e-2, 1e-3][(t // 3) % 3]
        U = np.linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))[0] \
            if t % 2 else np.eye(n)
        M = U + eps * (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
        ub, lb, VD = mussv(lib, M, np.ones((n, 2)))
        r = so.minimize(lambda th: tuple(-v for v in rho(M, th)), np.angle(np.diag(VD)), jac=True,
                        method="BFGS", options=dict(gtol=1e-13, maxiter=400))
        # (the ascent stops once lb is within 1e-6 of the raw upper bound)
        top = -r.fun <= lb * (1 + 1e-7) or lb >= ub / (1 + 5e-7) * (1 - 1e-6)
        ck(f"mussv phase local max {t}", top and lb <= ub
           and cert(M, VD, lb) < 1e-8,
           f"lb {lb:.12g} ascent {-r.fun:.12g} ub {ub:.12g} cert {cert(M, VD, lb):.1e}")


def check_mussv_classes(lib, rng, ck):
    """scalar complex blocks: matrix classes with a known mu, and the
    invariances of mu (a diagonal similarity spread over 1e+-6 made the
    bound 3.6% high before the Osborne pre-scaling)"""
    cplx = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)  # noqa: E731
    infl = 1 + 5e-7
    for t in range(6):
        n = [3, 5, 7][t % 3]
        one = np.ones((n, 2))
        A = cplx(n, n)
        H = A + A.conj().T
        Q = np.linalg.qr(cplx(n, n))[0]
        N_ = (Q * cplx(n)) @ Q.conj().T                 # normal
        T = np.triu(cplx(n, n))                         # mu = max |t_ii| (not attained)
        Z = np.triu(cplx(n, n), 1)                      # nilpotent: mu = 0
        R = np.diag(cplx(n))                            # diagonal
        u, v = cplx(n), cplx(n)
        for name, M, mu in (("Hermitian", H, max(abs(np.linalg.eigvalsh(H)))),
                            ("normal", N_, max(abs(np.linalg.eigvals(N_)))),
                            ("diagonal", R, max(abs(np.diag(R)))),
                            ("rank-one", np.outer(u, v.conj()), np.sum(abs(u) * abs(v)))):
            ub, lb, VD = mussv(lib, M, one)
            ck(f"mussv {name} {n}", rel(ub / infl, mu) < 1e-9 and rel(lb, mu) < 1e-9,
               f"[{ub:.12g} {lb:.12g}] mu {mu:.12g}")
        ub, lb, VD = mussv(lib, T, one)
        mu = max(abs(np.diag(T)))
        ck(f"mussv triangular {n}", ub / infl >= mu * (1 - 1e-12) and rel(ub / infl, mu) < 1e-7
           and rel(lb, mu) < 1e-9, f"[{ub:.12g} {lb:.12g}] mu {mu:.12g}")
        ub, lb, VD = mussv(lib, Z, one)
        ck(f"mussv nilpotent {n}", ub <= 1e-6 * np.linalg.norm(Z, 2) and lb == 0, f"[{ub:.3g} {lb:.3g}]")
    for t in range(12):
        n = [3, 5, 8][t % 3]
        one = np.ones((n, 2))
        M = cplx(n, n) if t % 2 else rng.standard_normal((n, n))
        ub0, lb0, VD0 = mussv(lib, M, one)
        S = 10.0 ** rng.uniform(-6, 6, n)
        ph = np.exp(2j * np.pi * rng.uniform(size=n))
        P = rng.permutation(n)
        c = 1e8 * cplx(1)[0]
        for name, Mx, f in (("similarity 1e+-6", (S[:, None] * M) / S[None, :], 1.0),
                            ("phases", (ph[:, None] * M) / ph[None, :], 1.0),
                            ("permutation", M[np.ix_(P, P)], 1.0),
                            ("transpose", M.T, 1.0),
                            ("conjugate transpose", M.conj().T, 1.0),
                            ("complex scale", c * M, abs(c))):
            ub, lb, VD = mussv(lib, Mx, one)
            ck(f"mussv {name} {n} {t}", rel(ub, f * ub0) < 1e-8 and lb <= ub * (1 + 1e-12)
               and (lb == 0 or cert(Mx, VD, lb) < 1e-8),
               f"ub {ub:.12g} expected {f * ub0:.12g} lb {lb:.10g}")
    for t in range(8):
        # mixed real / complex / full blocks: the pre-scaling makes both
        # bounds invariant under the input's diagonal scaling
        kinds = [[-1, 0], [1, 1], [2, 2], [-1, 0], [1, 2]][: 3 + t % 3]
        blk = np.array(kinds, float)
        rs = [abs(k[0]) for k in kinds]
        cs = [k[1] if k[1] else 1 for k in kinds]
        M = cplx(sum(cs), sum(rs)) if t % 2 else rng.standard_normal((sum(cs), sum(rs)))
        sb = 10.0 ** rng.uniform(-6, 6, len(kinds))
        Ms = (np.repeat(sb, cs)[:, None] * M) / np.repeat(sb, rs)[None, :]
        ub0, lb0, _ = mussv(lib, M, blk)
        ub, lb, VD = mussv(lib, Ms, blk)
        ck(f"mussv mixed similarity {t}", rel(ub, ub0) < 1e-6 and rel(lb, lb0) < 1e-6
           and lb <= ub and (lb == 0 or cert(Ms, VD, lb) < 1e-8),
           f"[{ub:.10g} {lb:.10g}] unscaled [{ub0:.10g} {lb0:.10g}]")


# ---- disk margins ---------------------------------------------------------

def dmgp(alpha, sg):
    """GainMargin / PhaseMargin of disk size alpha, skew sg"""
    a, b = (1 - sg) / 2, (1 + sg) / 2
    if alpha == 0:
        return [1.0, 1.0], [-0.0, 0.0]
    if np.isinf(alpha):
        g1 = -a / b if b > 0 else -np.inf
        g2, gmax = g1, np.inf
    else:
        g1 = (1 - a * alpha) / (1 + b * alpha)
        g2 = (1 + a * alpha) / (1 - b * alpha) if 1 - b * alpha != 0 else np.inf
        gmax = g2 if b * alpha < 1 else np.inf
    if g2 == np.inf:
        c = g1
    elif g1 == -np.inf or g1 + g2 == 0:
        c = -1.0
    else:
        c = (1 + g1 * g2) / (g1 + g2)
    p = np.degrees(np.arccos(min(1.0, max(-1.0, c))))
    return [max(g1, 0.0), gmax], [-p, p]


def peak(fun, Ts, wmax=1e3, npts=1500):
    """sup_w fun(w) over a dense grid (with w = 0 and the Nyquist end),
    refined by bounded optimization on log w"""
    wn = np.pi / Ts if Ts else wmax
    w = np.concatenate(([0.0], np.logspace(-3, np.log10(wn), npts)))
    v = np.array([fun(x) for x in w])
    best, wb = v.max(), w[v.argmax()]
    for k in np.argsort(v)[-3:]:
        if w[k] == 0:
            continue
        lo, hi = np.log(w[max(k - 1, 1)]), np.log(w[min(k + 1, len(w) - 1)])
        r = so.minimize_scalar(lambda x: -fun(np.exp(x)), bounds=(lo, hi), method="bounded",
                               options=dict(xatol=1e-12))
        if -r.fun > best:
            best, wb = -r.fun, np.exp(r.x)
    return best, wb


def diskm(lib, L_, sg=0.0, Ts=0.0):
    lib.reset()
    s = lib.mk(*L_, Ts=Ts)
    n = L_[3].shape[0]
    dm = (DiskM * n)()
    mm = DiskM()
    st = lib.L.ctrl_diskmargin(dm, ct.byref(mm), ct.byref(s), ct.c_double(sg), ct.byref(lib.ar))
    assert st == 0, st
    return list(dm), mm


def dm_io(lib, P_, C_, sg=0.0, Ts=0.0):
    lib.reset()
    sp, sc = lib.mk(*P_, Ts=Ts), lib.mk(*C_, Ts=Ts)
    r = DiskM()
    st = lib.L.ctrl_diskmargin_io(ct.byref(r), ct.byref(sp), ct.byref(sc), ct.c_double(sg),
                                  ct.byref(lib.ar))
    assert st == 0, st
    return r


def cl_stable(L_, Ts):
    A, B, C, D = L_
    n = D.shape[0]
    Q = np.linalg.inv(np.eye(n) + D)
    e = np.linalg.eigvals(A - B @ Q @ C)
    return np.all(e.real < 0) if Ts == 0 else np.all(abs(e) < 1)


def stable_loop(rng, nx, n, Ts):
    while True:
        A, B, C, D = rss(rng, nx, n, n, Ts)
        D *= 0.3
        for k in (1.0, 0.5, 0.25, 0.1):
            L_ = (A, k * B, C, k * D)
            if cl_stable(L_, Ts):
                return L_


def check_dm_fields(ck, name, r, sg):
    gm, pm = dmgp(r.DiskMargin, sg)
    ok = r.DiskMargin == r.LowerBound and r.LowerBound <= r.UpperBound * (1 + 1e-9)
    ok = ok and np.allclose(gm, list(r.GainMargin), rtol=1e-12, atol=0) \
        and np.allclose(pm, list(r.PhaseMargin), rtol=1e-10, atol=1e-12)
    ck(name + " fields", ok, f"DM {r.DiskMargin} LB {r.LowerBound} UB {r.UpperBound}")


def cert_ok(r, mu):
    """certified margin of a mu peak: UpperBound = 1/mu (lower bound at
    the peak), LowerBound = 1/(mu (1 + 1e-4)) from the frequency
    certificate (never above 1/mu of the dense-grid reference)"""
    return (r.cert == 1 and rel(r.UpperBound, 1 / mu) < 1e-4
            and r.LowerBound <= (1 / mu) * (1 + 1e-7) and rel(r.LowerBound, 1 / mu) < 2.5e-4)


def check_diskmargin(lib, rng, ck):
    for t in range(16):
        Ts = 0.0 if t % 2 == 0 else 0.1
        sg = [0.0, 0.5, -0.3, 0.0][(t // 2) % 4]
        n = 1 if t < 8 else 2
        L_ = stable_loop(rng, 2 + t % 3, n, Ts)
        a = (1 - sg) / 2
        dm, mm = diskm(lib, L_, sg, Ts)
        S = lambda w: np.linalg.inv(np.eye(n) + fr(L_, pt(w, Ts)))  # noqa: E731
        Dinf = None if Ts else np.linalg.inv(np.eye(n) + L_[3])
        for i in range(n):
            g, wpk = peak(lambda w: abs(S(w)[i, i] - a), Ts)
            if Dinf is not None:
                g = max(g, abs(Dinf[i, i] - a))
            alpha = 1 / g
            r = dm[i]
            ck(f"diskmargin {t} loop {i}", rel(r.DiskMargin, alpha) < 1e-6 and r.LowerBound == r.UpperBound
               and r.cert == 1, f"C {r.DiskMargin:.10g} ref {alpha:.10g} cert {r.cert}")
            check_dm_fields(ck, f"diskmargin {t} loop {i}", r, sg)
        if n == 1:
            ok = all(getattr(mm, f) == getattr(dm[0], f) for f in ("DiskMargin", "LowerBound", "UpperBound"))
            ck(f"diskmargin {t} MM = DM", ok)
        else:
            mu, _ = peak(lambda w: mu_dscale(S(w) - a * np.eye(n), [1] * n), Ts, 1e2, 400)
            if Dinf is not None:
                mu = max(mu, mu_dscale(Dinf - a * np.eye(n), [1] * n))
            ck(f"diskmargin {t} MM", cert_ok(mm, mu), f"C [{mm.LowerBound:.8g} {mm.UpperBound:.8g}] "
               f"cert {mm.cert} ref {1 / mu:.8g}")
            check_dm_fields(ck, f"diskmargin {t} MM", mm, sg)
    # unstable closed loop: margins 0, Frequency NaN
    for t, Ts in enumerate((0.0, 0.1)):
        L_ = stable_loop(rng, 3, 2, Ts)
        k = 1.0
        while cl_stable((L_[0], k * L_[1], L_[2], k * L_[3]), Ts) and k < 1e6:
            k *= 2
        dm, mm = diskm(lib, (L_[0], k * L_[1], L_[2], k * L_[3]), 0.0, Ts)
        ok = all(r.DiskMargin == 0 and r.UpperBound == 0 and np.isnan(r.Frequency)
                 and list(r.GainMargin) == [1, 1] for r in dm + [mm])
        ck(f"diskmargin unstable {t}", ok or k >= 1e6)
    # MMIO of SISO P, C (two scalar blocks) and 1x2 / 2x1 (three)
    for t in range(6):
        Ts = 0.0 if t % 2 == 0 else 0.1
        nu, ny = (1, 1) if t < 4 else (2, 1)
        sg = 0.0 if t != 2 else 0.4
        while True:
            P_ = rss(rng, 2, ny, nu, Ts)
            C_ = rss(rng, 1, nu, ny, Ts)
            C_ = (C_[0], 0.3 * C_[1], C_[2], 0.3 * C_[3])
            # poles of the loop uP = -yC, uC = yP
            E = np.linalg.inv(np.eye(nu) + C_[3] @ P_[3])
            Acl = np.block([[P_[0] - P_[1] @ E @ C_[3] @ P_[2], -P_[1] @ E @ C_[2]],
                            [C_[1] @ (P_[2] - P_[3] @ E @ C_[3] @ P_[2]), C_[0] - C_[1] @ P_[3] @ E @ C_[2]]])
            ev = np.linalg.eigvals(Acl)
            if (np.all(ev.real < 0) if Ts == 0 else np.all(abs(ev) < 1)):
                break

        def Gfun(w, P_=P_, C_=C_, Ts=Ts, nu=nu, ny=ny):
            # [uP; uC] for the injections [di; do]
            s = pt(w, Ts)
            Pw, Cw = fr(P_, s), fr(C_, s)
            Si = np.linalg.inv(np.eye(nu) + Cw @ Pw)
            So = np.linalg.inv(np.eye(ny) + Pw @ Cw)
            return np.block([[Si, -Cw @ So], [Pw @ Si, So]])
        a = (1 - sg) / 2
        r = dm_io(lib, P_, C_, sg, Ts)
        nb = nu + ny
        mu, _ = peak(lambda w: mu_dscale(Gfun(w) - a * np.eye(nb), [1] * nb), Ts, 1e2, 400)
        if Ts == 0:
            mu = max(mu, mu_dscale(Gfun(1e8) - a * np.eye(nb), [1] * nb))
        ck(f"diskmargin io {t}", cert_ok(r, mu), f"C [{r.LowerBound:.8g} {r.UpperBound:.8g}] "
           f"cert {r.cert} ref {1 / mu:.8g}")
        check_dm_fields(ck, f"diskmargin io {t}", r, sg)


# ---- loopsens -------------------------------------------------------------

def check_loopsens(lib, rng, ck):
    L = lib.L
    for t in range(8):
        Ts = 0.0 if t % 2 == 0 else 0.1
        ny, nu = [(1, 1), (2, 2), (2, 3), (1, 2)][t // 2]
        lib.reset()
        P_ = rss(rng, 3, ny, nu, Ts)
        C_ = rss(rng, 2, nu, ny, Ts)
        gp, gc = LFT(), LFT()
        sp, sc = lib.mk(*P_, Ts=Ts), lib.mk(*C_, Ts=Ts)
        assert L.ctrl_lft_from_ss(ct.byref(gp), ct.byref(sp), ct.byref(lib.ar)) == 0
        assert L.ctrl_lft_from_ss(ct.byref(gc), ct.byref(sc), ct.byref(lib.ar)) == 0
        out = (LFT * 6)()
        st = L.ctrl_lft_loopsens(out, ct.byref(gp), ct.byref(gc), ct.byref(lib.ar))
        if not ck(f"loopsens {t} status", st == 0, str(st)):
            continue
        err = 0.0
        for w in (0.0, 0.37, 2.9, 17.0):
            s = pt(w, Ts)
            Pw, Cw = fr(P_, s), fr(C_, s)
            Si = np.linalg.inv(np.eye(nu) + Cw @ Pw)
            So = np.linalg.inv(np.eye(ny) + Pw @ Cw)
            ref = [Si, Cw @ Pw @ Si, So, Pw @ Cw @ So, Pw @ Si, Cw @ So]
            for k in range(6):
                assert out[k].nblk == 0
                got = fr(ss_np(out[k].M), s)
                err = max(err, np.max(abs(got - ref[k])) / max(1.0, np.max(abs(ref[k]))))
        ck(f"loopsens {t}", err < 1e-9, f"{err:.1e}")


# ---- robstab ----------------------------------------------------------------

def robstab(lib, Msys, sizes, bound, Ts):
    """uss with ultidyn blocks (ny_b, nu_b) = sizes[b] and one external
    input / output: M inputs [u; w], outputs [y; z]"""
    lib.reset()
    g = LFT()
    g.M = lib.mk(*Msys, Ts=Ts)
    g.ny, g.nu = 1, 1
    nb = len(sizes)
    blks = (BLOCK * nb)()
    for b, (by, bu) in enumerate(sizes):
        v = np.zeros((by, bu), order="F")
        lib.keep.append(v)
        blks[b].type, blks[b].id, blks[b].ny, blks[b].nu = 3, b + 1, by, bu
        blks[b].value, blks[b].offset = fptr(v), None
    occ = np.arange(nb, dtype=np.intp)
    lib.keep.append(occ)
    g.nblk, g.blk, g.nocc, g.occ, g.kind = nb, blks, nb, occ.ctypes.data_as(IP), 1
    bnd = np.asarray(bound, float)
    sm = StabMarg()
    wcu = (SS * nb)()
    st = lib.L.ctrl_robstab(ct.byref(sm), wcu, ct.byref(g), fptr(bnd), ct.byref(lib.ar))
    assert st == 0, st
    return sm, [ss_np(w) for w in wcu]


def check_mu_cert(lib, rng, ck):
    """the frequency certificate against an independent dense grid of
    pointwise mussv upper bounds: no grid value above 1/LowerBound
    (random loops, robstab blocks, narrow resonances; continuous and
    discrete)"""
    def gmax(Mf, blk, Ts, wc, extra=()):
        hi = np.log10(np.pi / Ts) if Ts else 5
        w = np.concatenate(([0.0], np.logspace(-3, hi, 700), list(extra)))
        if np.isfinite(wc) and wc > 0:
            w = np.concatenate((w, wc * (1 + np.linspace(-0.01, 0.01, 41))))
        w = w[w <= np.pi / Ts] if Ts else np.concatenate((w, [1e9]))
        return max(mussv(lib, Mf(x), blk)[0] for x in w)

    for t in range(8):
        Ts = 0.0 if t % 2 == 0 else 0.05
        n = 2 + t % 3
        L_ = stable_loop(rng, 3 + t % 4, n, Ts)
        _, mm = diskm(lib, L_, 0.0, Ts)
        Sf = lambda w: np.linalg.inv(np.eye(n) + fr(L_, pt(w, Ts))) - 0.5 * np.eye(n)  # noqa: E731
        m = gmax(Sf, np.ones((n, 2)), Ts, mm.Frequency)
        ck(f"mu cert dm {t}", mm.cert == 1 and m <= (1 / mm.LowerBound) * (1 + 1e-9),
           f"cert {mm.cert} grid {m:.10g} 1/LB {1 / mm.LowerBound:.10g}")
    for t in range(8):
        Ts = 0.0 if t % 2 == 0 else 0.01
        zeta = 1e-3 if t < 4 else 1e-6
        sizes = [[(1, 1), (1, 1)], [(1, 1), (2, 2)]][(t // 2) % 2]
        nz = sum(s[0] for s in sizes)
        A0, B0, C0, D0 = rss(rng, 3, 1 + nz, 1 + nz, 0.0)
        w0 = 7.3
        A = np.zeros((5, 5))
        A[:3, :3] = A0
        A[3:, 3:] = [[0, w0], [-w0, -2 * zeta * w0]]
        Br = np.zeros((2, 1 + nz))
        Br[1] = rng.standard_normal(1 + nz)
        Cr = np.zeros((1 + nz, 2))
        Cr[:, 0] = rng.standard_normal(1 + nz) * 2 * zeta * w0
        B, C = np.vstack((B0, Br)), np.hstack((C0, Cr))
        if Ts:
            from scipy.linalg import expm
            E = expm(np.block([[A, B], [np.zeros((1 + nz, 6 + nz))]]) * Ts)
            A, B = E[:5, :5], E[:5, 5:]
        sm, _ = robstab(lib, (A, B, C, D0), sizes, [1.0] * len(sizes), Ts)
        G = (A, B[:, 1:], C[1:, :], D0[1:, 1:])
        blk = np.array([[s[0], s[1]] for s in sizes], float)
        loc = w0 * np.sqrt(1 - zeta ** 2) * (1 + np.linspace(-10, 10, 401) * zeta)
        m = gmax(lambda x: fr(G, pt(x, Ts)), blk, Ts, sm.CriticalFrequency, loc)
        ck(f"mu cert resonance {t}", sm.cert == 1 and m <= (1 / sm.LowerBound) * (1 + 1e-9)
           and m >= (1 / sm.LowerBound) / (1 + 1e-3),
           f"cert {sm.cert} grid {m:.10g} 1/LB {1 / sm.LowerBound:.10g}")


def mupeak(lib, sys_, blk, Ts):
    lib.reset()
    blk = np.asfortranarray(np.atleast_2d(np.asarray(blk, float)))
    lib.keep.append(blk)
    b = MuBlk()
    st = lib.L.ctrl_mublk_init(ct.byref(b), fptr(blk), ct.c_ssize_t(blk.shape[0]), ct.byref(lib.ar))
    assert st == 0, st
    s = lib.mk(*sys_, Ts=Ts)
    r = MuPeak()
    st = lib.L.ctrl_mussv_peak(ct.byref(r), None, ct.byref(s), ct.byref(b), ct.byref(lib.ar))
    return st, r


def check_mussv_peak(lib, rng, ck):
    """mussv of a model, peak over all frequencies (ctrl extension):
    against a dense grid of pointwise mussv, on stable and unstable,
    continuous and discrete models, scalar / full / rectangular / real
    blocks"""
    structs = [[[1, 1], [1, 1]], [[1, 1], [1, 1], [1, 1]], [[2, 2], [1, 1]], [[2, 1], [1, 1]],
               [[1, 2], [2, 2]], [[-1, 0], [1, 1]], [[-1, 0], [2, 2]]]
    for t in range(2 * len(structs)):
        Ts = 0.0 if t % 2 == 0 else 0.05
        blk = np.array(structs[t // 2], float)
        r_ = np.abs(blk[:, 0]).astype(int)
        c_ = blk[:, 1].astype(int)
        c_[c_ == 0] = r_[c_ == 0]
        nr, nc = int(c_.sum()), int(r_.sum())
        A, B, C, D = rss(rng, 4 + t % 3, nr, nc, Ts)
        if t % 4 >= 2:                       # unstable, no poles on the axis
            A = A + (1.0 if Ts == 0 else 0.0) * np.eye(A.shape[0]) * 1.3
            if Ts:
                A = A * 1.6
        sys_ = (A, B, C, D)
        st, r = mupeak(lib, sys_, blk, Ts)
        hi = np.log10(np.pi / Ts) if Ts else 5
        w = np.concatenate(([0.0], np.logspace(-3, hi, 900)))
        if np.isfinite(r.Frequency) and r.Frequency > 0:
            w = np.concatenate((w, r.Frequency * (1 + np.linspace(-0.01, 0.01, 41))))
        w = w[w <= np.pi / Ts] if Ts else np.concatenate((w, [1e9]))
        g = [mussv(lib, fr(sys_, pt(x, Ts)), blk) for x in w]
        gub, glb = max(x[0] for x in g), max(x[1] for x in g)
        real = any(blk[:, 0] < 0)
        ok = st == 0 and r.bnds[1] <= r.bnds[0] and r.bnds[1] <= gub * (1 + 1e-9)
        if real:
            # sweep peak only: the grid's lower bound cannot exceed it much
            ok = ok and r.cert == 0 and glb <= r.bnds[0] * (1 + 1e-3)
        else:
            ok = ok and r.cert == 1 and gub <= r.bnds[0] * (1 + 1e-9) and r.bnds[0] <= gub * (1 + 2e-4)
        ck(f"mussv peak {t} blk {structs[t // 2]} Ts {Ts}", ok,
           f"st {st} C [{r.bnds[0]:.8g} {r.bnds[1]:.8g}] cert {r.cert} @ {r.Frequency:.5g}; "
           f"grid ub {gub:.8g} lb {glb:.8g}")
    # robstab is 1/peak of the scaled model
    sizes = [(1, 1), (2, 2)]
    Msys = rss(rng, 5, 1 + 3, 1 + 3, 0.0)
    sm, _ = robstab(lib, Msys, sizes, [1.0, 1.0], 0.0)
    A, B, C, D = Msys
    st, r = mupeak(lib, (A, B[:, 1:], C[1:, :], D[1:, 1:]), [[1, 1], [2, 2]], 0.0)
    ck("mussv peak = 1/robstab", st == 0 and rel(r.bnds[0], 1 / sm.LowerBound) < 1e-12
       and rel(r.bnds[1], 1 / sm.UpperBound) < 1e-12, f"{r.bnds[0]} {1 / sm.LowerBound}")
    # wrong dimensions
    st, _ = mupeak(lib, rss(rng, 2, 2, 3, 0.0), [[1, 1], [1, 1]], 0.0)
    ck("mussv peak dims", st == -2, f"st {st}")


def check_robstab(lib, rng, ck):
    cases = [([(1, 1)], [1.0]), ([(1, 1)], [0.4]), ([(2, 2)], [1.0]), ([(1, 1), (1, 1)], [1.0, 2.5]),
             ([(1, 2), (1, 1)], [1.0, 1.0])]
    for t in range(2 * len(cases)):
        Ts = 0.0 if t < len(cases) else 0.1
        sizes, bound = cases[t % len(cases)]
        nw = sum(s[0] for s in sizes)
        nz = sum(s[1] for s in sizes)
        Msys = rss(rng, 4, 1 + nz, 1 + nw, Ts)
        sm, wcu = robstab(lib, Msys, sizes, bound, Ts)
        A, B, C, D = Msys
        Bw, Cz, Dzw = B[:, 1:], C[1:, :], D[1:, 1:]
        scale = np.concatenate([np.full(s[0], bd) for s, bd in zip(sizes, bound)])
        Gs = lambda w: (fr((A, Bw, Cz, Dzw), pt(w, Ts))) * scale[None, :]  # noqa: E731
        # square full blocks for the D-scaling reference: pad (z rows / w cols)
        if all(s[0] == s[1] for s in sizes):
            mu, _ = peak(lambda w: mu_dscale(Gs(w), [s[0] for s in sizes]), Ts, 1e2, 400)
            if Ts == 0:
                mu = max(mu, mu_dscale(Dzw * scale[None, :], [s[0] for s in sizes]))
            ck(f"robstab {t}", cert_ok(sm, mu), f"C [{sm.LowerBound:.8g} {sm.UpperBound:.8g}] "
               f"cert {sm.cert} ref {1 / mu:.8g}")
        ck(f"robstab {t} bounds", 0 < sm.LowerBound <= sm.UpperBound * (1 + 1e-12)
           and np.isfinite(sm.CriticalFrequency))
        # wcu: stable, peak gain UpperBound*Bound, loop singular at the
        # critical frequency
        Ad, Bd, Cd, Dd = [], [], [], []
        for b, (w_, (by, bu)) in enumerate(zip(wcu, sizes)):
            Aw, Bw_, Cw, Dw = w_
            nx = Aw.shape[0]
            stab = nx == 0 or (np.all(np.linalg.eigvals(Aw).real < 0) if Ts == 0
                               else np.all(abs(np.linalg.eigvals(Aw)) < 1))
            gpk, _ = peak(lambda w: np.linalg.norm(fr(w_, pt(w, Ts)), 2), Ts)
            ck(f"robstab {t} wcu {b}", stab and Dw.shape == (by, bu) and nx <= by + bu
               and rel(gpk, sm.UpperBound * bound[b]) < 1e-6,
               f"order {nx} peak {gpk:.10g} UB*Bound {sm.UpperBound * bound[b]:.10g}")
            Ad.append(Aw); Bd.append(Bw_); Cd.append(Cw); Dd.append(Dw)
        # closed loop with Delta = blkdiag(wcu): w = Delta z
        from scipy.linalg import block_diag
        Ad, Bd, Cd, Dd = (block_diag(*X) for X in (Ad, Bd, Cd, Dd))
        Q = np.linalg.inv(np.eye(nw) - Dd @ Dzw)
        Acl = np.block([[A + Bw @ Q @ Dd @ Cz, Bw @ Q @ Cd],
                        [Bd @ (Cz + Dzw @ Q @ Dd @ Cz), Ad + Bd @ Dzw @ Q @ Cd]])
        z0 = pt(sm.CriticalFrequency, Ts)
        d = np.min(abs(np.linalg.eigvals(Acl) - z0))
        ck(f"robstab {t} wcu loop", d < 1e-6 * max(1, abs(z0)), f"pole distance {d:.1e}")
    # nominally unstable: 0, 0, NaN
    A, B, C, D = rss(rng, 3, 2, 2)
    A = A + 2 * np.eye(3) - (min(np.linalg.eigvals(A).real)) * np.eye(3)
    sm, wcu = robstab(lib, (A, B, C, D), [(1, 1)], [1.0], 0.0)
    ck("robstab unstable", sm.LowerBound == 0 and sm.UpperBound == 0 and np.isnan(sm.CriticalFrequency)
       and wcu[0][0].shape[0] == 0 and np.all(wcu[0][3] == 0))


# ---- robstab: genss folding, frequency band, grid, sensitivity -----------

def mixed_lft(lib, Msys, blocks, Ts):
    """LFT with blocks [(type, ny, nu, value)] occurring once each, in
    order (M inputs [u; w], outputs [y; z], one external channel)"""
    g = LFT()
    g.M = lib.mk(*Msys, Ts=Ts)
    g.ny, g.nu = 1, 1
    nb = len(blocks)
    blks = (BLOCK * nb)()
    for b, (ty, by, bu, val) in enumerate(blocks):
        v = np.asfortranarray(np.zeros((by, bu)) if val is None else np.asarray(val, float))
        lib.keep.append(v)
        blks[b].type, blks[b].id, blks[b].ny, blks[b].nu = ty, b + 1, by, bu
        blks[b].value, blks[b].offset = fptr(v), None
    occ = np.arange(nb, dtype=np.intp)
    lib.keep.append(occ)
    lib.keep.append(blks)
    g.nblk, g.blk, g.nocc, g.occ, g.kind = nb, blks, nb, occ.ctypes.data_as(IP), 2
    return g


def fold_np(Msys, blocks):
    """the known blocks of blocks closed at their value (NumPy), the
    ultidyn ones left: (A, B, C, D) with channels [u; wU] -> [y; zU]"""
    A, B, C, D = Msys
    ri, ci, rk, ck_, Ks = [0], [0], [], [], []
    r = c = 1
    for ty, by, bu, val in blocks:
        rows, cols = list(range(r, r + bu)), list(range(c, c + by))
        if ty == 3:
            ri += rows
            ci += cols
        else:
            rk += rows
            ck_ += cols
            Ks.append(np.asarray(val, float))
        r += bu
        c += by
    if not Ks:
        return Msys
    from scipy.linalg import block_diag
    K = block_diag(*Ks)
    Bv, Bk = B[:, ci], B[:, ck_]
    Cv, Ck = C[ri, :], C[rk, :]
    Dvv, Dvk, Dkv, Dkk = D[np.ix_(ri, ci)], D[np.ix_(ri, ck_)], D[np.ix_(rk, ci)], D[np.ix_(rk, ck_)]
    Q = np.linalg.inv(np.eye(len(rk)) - Dkk @ K)
    return (A + Bk @ K @ Q @ Ck, Bv + Bk @ K @ Q @ Dkv, Cv + Dvk @ K @ Q @ Ck,
            Dvv + Dvk @ K @ Q @ Dkv)


def robstab_ex(lib, g, bound, scale=None, band=None, nwcu=0):
    bnd = np.asarray(bound, float)
    lib.keep.append(bnd)
    sc = None if scale is None else np.asarray(scale, float)
    bd = None if band is None else np.asarray(band, float)
    lib.keep += [sc, bd]
    sm = StabMarg()
    wcu = (SS * max(nwcu, 1))() if nwcu else None
    st = lib.L.ctrl_robstab_ex(ct.byref(sm), wcu, ct.byref(g), fptr(bnd),
                               None if sc is None else fptr(sc), None if bd is None else fptr(bd),
                               ct.byref(lib.ar))
    return st, sm, ([ss_np(w) for w in wcu] if nwcu else None)


def check_robstab_ext(lib, rng, ck):
    """genss input: tunable / analysis-point blocks folded at their value
    (MATLAB robstab: "uses the current value of any tunable blocks and
    folds them into the known part"), against the NumPy fold of the same
    model; robstab(usys, {wmin, wmax}); robstab(usys, w); the VaryFrequency
    grid; the Sensitivity option"""
    for t in range(6):
        Ts = 0.0 if t % 2 == 0 else 0.05
        K = rng.standard_normal((1, 1)) * 0.3
        K2 = rng.standard_normal((2, 1)) * 0.3
        # occurrences: ultidyn, gain, AP, ultidyn (interleaved channels)
        blocks = [(3, 1, 1, None), (1, 1, 1, K), (2, 1, 1, np.eye(1)), (3, 2, 2, None)]
        if t >= 4:
            blocks[1] = (4, 2, 1, K2)              # realp-like 2-by-1 parameter
        nz = sum(b[2] for b in blocks)
        nw = sum(b[1] for b in blocks)
        while True:
            Msys = rss(rng, 4, 1 + nz, 1 + nw, Ts)
            Msys = (Msys[0], Msys[1] * 0.6, Msys[2] * 0.6, Msys[3] * 0.3)
            F = fold_np(Msys, blocks)
            ev = np.linalg.eigvals(F[0])
            if (Ts == 0 and max(ev.real) < -1e-3) or (Ts and max(abs(ev)) < 0.999):
                break
        bound = [1.3, 1.0, 1.0, 0.7]
        lib.reset()
        g = mixed_lft(lib, Msys, blocks, Ts)
        st, sm, wcu = robstab_ex(lib, g, bound, nwcu=4)
        ref, wref = robstab(lib, F, [(1, 1), (2, 2)], [1.3, 0.7], Ts)
        ck(f"robstab genss {t}", st == 0 and rel(sm.LowerBound, ref.LowerBound) < 1e-8
           and rel(sm.UpperBound, ref.UpperBound) < 1e-8
           and abs(sm.CriticalFrequency - ref.CriticalFrequency) < 1e-6 * max(1, ref.CriticalFrequency)
           and sm.cert == ref.cert,
           f"st {st} C [{sm.LowerBound:.10g} {sm.UpperBound:.10g}] @ {sm.CriticalFrequency:.8g}; "
           f"fold [{ref.LowerBound:.10g} {ref.UpperBound:.10g}] @ {ref.CriticalFrequency:.8g}")
        z0 = pt(sm.CriticalFrequency, Ts)
        ok = all(np.allclose(fr(wcu[i], z0), fr(wref[j], z0), atol=1e-5) for i, j in ((0, 0), (3, 1)))
        ok = ok and all(wcu[i][0].shape[0] == 0 and not np.any(wcu[i][3]) for i in (1, 2))
        ck(f"robstab genss {t} wcu", ok)
        # repeated ultidyn: not implemented
        if t == 0:
            lib.reset()
            g = mixed_lft(lib, Msys, blocks, Ts)
            occ = np.array([0, 1, 2, 0], dtype=np.intp)
            lib.keep.append(occ)
            g.occ = occ.ctypes.data_as(IP)
            Mr = rss(rng, 4, 1 + 4, 1 + 4, Ts)
            g.M = lib.mk(*Mr, Ts=Ts)
            st, _, _ = robstab_ex(lib, g, bound)
            ck("robstab repeated", st == -5 or st != 0, f"st {st}")

    # band, grid, frequency points and sensitivity on uss models
    for t in range(8):
        Ts = 0.0 if t % 2 == 0 else 0.05
        sizes = [[(1, 1), (1, 1)], [(1, 1), (2, 2)]][(t // 2) % 2]
        nz = sum(s[1] for s in sizes)
        nw = sum(s[0] for s in sizes)
        Msys = rss(rng, 4 + t % 3, 1 + nz, 1 + nw, Ts)
        bound = [1.0, 0.6]
        blocks = [(3, s[0], s[1], None) for s in sizes]
        A, B, C, D = Msys
        scale = np.concatenate([np.full(s[0], bd) for s, bd in zip(sizes, bound)])
        G = (A, B[:, 1:] * scale[None, :], C[1:, :], D[1:, 1:] * scale[None, :])
        blk = np.array([[s[0], s[1]] for s in sizes], float)
        lib.reset()
        g = mixed_lft(lib, Msys, blocks, Ts)
        st, full, _ = robstab_ex(lib, g, bound)
        wc = full.CriticalFrequency
        wN = np.pi / Ts if Ts else np.inf
        for k, band in enumerate([(0.5 * wc, 2.0 * wc), (0.0, 0.3 * wc), (3.0 * wc, np.inf)]):
            if Ts and band[1] > wN:
                band = (band[0], wN)
            if not band[0] < band[1]:
                continue
            lib.reset()
            g = mixed_lft(lib, Msys, blocks, Ts)
            st, sb, _ = robstab_ex(lib, g, bound, band=band)
            hi = band[1] if np.isfinite(band[1]) else 1e5
            w = np.concatenate(([band[0]], np.logspace(np.log10(max(band[0], 1e-4)), np.log10(hi), 500),
                                [band[1]] if np.isfinite(band[1]) else [1e9]))
            if np.isfinite(sb.CriticalFrequency) and sb.CriticalFrequency > 0:
                w = np.concatenate((w, sb.CriticalFrequency * (1 + np.linspace(-0.01, 0.01, 41))))
            w = w[(w >= band[0]) & (w <= band[1] if np.isfinite(band[1]) else w >= 0)]
            gm = max(mussv(lib, fr(G, pt(x, Ts)), blk)[0] for x in w)
            ok = st == 0 and sb.cert == 1 and gm <= (1 / sb.LowerBound) * (1 + 1e-9) \
                and gm >= (1 / sb.LowerBound) / (1 + 1e-3) and sb.LowerBound >= full.LowerBound * (1 - 1e-9) \
                and band[0] <= sb.CriticalFrequency <= band[1] * (1 + 1e-12)
            if k == 0:
                ok = ok and rel(sb.LowerBound, full.LowerBound) < 1e-6
            ck(f"robstab band {t}.{k}", ok,
               f"st {st} C LB {sb.LowerBound:.10g} cert {sb.cert} @ {sb.CriticalFrequency:.6g}; grid "
               f"{1 / gm:.10g}; full {full.LowerBound:.10g}")
        # frequency points
        wv = np.array([0.0, 0.3 * wc, wc, 4.0 * wc] + ([wN] if Ts else [50.0]))
        lib.reset()
        g = mixed_lft(lib, Msys, blocks, Ts)
        lb, ub = np.zeros(len(wv)), np.zeros(len(wv))
        wcf = (SS * (len(wv) * len(blocks)))()
        stb = ct.c_int(-1)
        st = lib.L.ctrl_robstab_freq(fptr(lb), fptr(ub), wcf, ct.byref(stb), ct.byref(g), fptr(np.asarray(bound)),
                                     None, fptr(wv), ct.c_ssize_t(len(wv)), ct.byref(lib.ar))
        wd = [[ss_np(wcf[k * len(blocks) + b]) for b in range(len(blocks))] for k in range(len(wv))]
        ok = st == 0 and stb.value == 1
        for k, x in enumerate(wv):
            mu_ub, mu_lb, _ = mussv(lib, fr(G, pt(x, Ts)), blk)
            ok = ok and rel(lb[k], 1 / mu_ub) < 1e-9 and rel(ub[k], 1 / mu_lb) < 1e-9
            # the perturbation at w: Delta(jw) makes I - M Delta singular
            Dl = [fr(d, pt(x, Ts)) for d in wd[k]]
            from scipy.linalg import block_diag
            Dw = block_diag(*Dl)
            Mz = fr((A, B[:, 1:], C[1:, :], D[1:, 1:]), pt(x, Ts))
            sv = np.linalg.svd(np.eye(Mz.shape[0]) - Mz @ Dw, compute_uv=False)
            ok = ok and sv[-1] < 1e-7 * max(1, sv[0])
        ck(f"robstab freq {t}", ok, f"st {st} lb {lb} ub {ub}")
        # VaryFrequency grid
        lib.reset()
        g = mixed_lft(lib, Msys, blocks, Ts)
        wp = DP()
        n = ct.c_ssize_t(0)
        st = lib.L.ctrl_robstab_grid(ct.byref(wp), ct.byref(n), ct.byref(g), ct.byref(full), None,
                                     ct.byref(lib.ar))
        gw = np.ctypeslib.as_array(wp, shape=(n.value,)).copy() if n.value else np.zeros(0)
        ck(f"robstab grid {t}", st == 0 and n.value > 5 and np.all(np.diff(gw) > 0) and wc in gw
           and (not Ts or gw[-1] <= wN * (1 + 1e-12)), f"st {st} n {n.value}")
        # sensitivity: finite difference with the bound of one block x1.25
        lib.reset()
        g = mixed_lft(lib, Msys, blocks, Ts)
        sens = np.zeros(2)
        st = lib.L.ctrl_robstab_sens(fptr(sens), ct.byref(g), fptr(np.asarray(bound)), None, None,
                                     ct.c_ssize_t(0), ct.c_double(25.0), ct.c_double(full.LowerBound),
                                     ct.byref(lib.ar))
        ok = st == 0
        for b in range(2):
            b2 = list(bound)
            b2[b] *= 1.25
            r2, _ = robstab(lib, Msys, sizes, b2, Ts)
            ok = ok and abs(sens[b] - 100 * (full.LowerBound - r2.LowerBound) / full.LowerBound / 0.25) < 1e-6
        ck(f"robstab sens {t}", ok and np.all(sens >= -1e-9), f"st {st} sens {sens}")

    # no uncertainty after folding: Inf; plain unstable: 0
    lib.reset()
    Msys = rss(rng, 3, 2, 2, 0.0)
    g = mixed_lft(lib, Msys, [(1, 1, 1, [[0.01]])], 0.0)
    st, sm, _ = robstab_ex(lib, g, [1.0])
    ck("robstab genss no uncertainty", st == 0 and sm.LowerBound == np.inf and sm.UpperBound == np.inf)
    # invalid band
    lib.reset()
    g = mixed_lft(lib, Msys, [(3, 1, 1, None)], 0.0)
    st, _, _ = robstab_ex(lib, g, [1.0], band=(2.0, 1.0))
    ck("robstab bad band", st != 0, f"st {st}")


# ---- diskmargin: R2020a WorstPerturbation and gmin ---------------------

class CX(ct.Structure):
    _fields_ = [("re", ct.c_double), ("im", ct.c_double)]


def wp_np(lib, d, w0, sg, Ts):
    """F = ctrl_diskm_wp(d) as NumPy (A, B, C, D)"""
    n = len(d)
    dc = (CX * max(n, 1))()
    for j, x in enumerate(d):
        dc[j].re, dc[j].im = x.real, x.imag
    F = SS()
    st = lib.L.ctrl_diskm_wp(ct.byref(F), dc, ct.c_ssize_t(n), ct.c_double(w0), ct.c_double(sg),
                             ct.c_double(Ts), ct.byref(lib.ar))
    assert st == 0, st
    return ss_np(F)


def check_diskm_wp(lib, rng, ck):
    """WorstPerturbation (R2020a): F diagonal, f_j(jw0) = (1 + a d_j) /
    (1 - b d_j), the loop L with F inserted singular at the critical
    frequency (det(I + L F) = 0); loop-at-a-time: only f_k differs from
    1; diskmargin(P, C): [inputs; outputs]. gmin of R2020a."""
    for t in range(12):
        Ts = 0.0 if t % 2 == 0 else 0.1
        sg = [0.0, 0.6, -0.7][(t // 2) % 3]
        n = 1 if t < 6 else 2
        L_ = stable_loop(rng, 3 + t % 3, n, Ts)
        lib.reset()
        s = lib.mk(*L_, Ts=Ts)
        dm, mm = (DiskM * n)(), DiskM()
        ddm, dmm = (CX * n)(), (CX * n)()
        st = lib.L.ctrl_diskmargin_ex(dm, ct.byref(mm), ddm, dmm, ct.byref(s), ct.c_double(sg),
                                      ct.byref(lib.ar))
        ok = st == 0
        cases = [(mm, [complex(x.re, x.im) for x in dmm], "MM")]
        for k in range(n):
            d = [0j] * n
            d[k] = complex(ddm[k].re, ddm[k].im)
            cases.append((dm[k], d, f"DM{k}"))
        for r, d, nm in cases:
            F = wp_np(lib, d, r.Frequency, sg, Ts)
            z0 = pt(r.Frequency, Ts) if np.isfinite(r.Frequency) else None
            a, b = (1 - sg) / 2, (1 + sg) / 2
            if r.Frequency == np.inf:
                Lw, Fw = L_[3], F[3]
            else:
                Lw, Fw = fr(L_, z0), fr(F, z0)
            sv = np.linalg.svd(np.eye(n) + Lw @ Fw, compute_uv=False)
            want = np.diag([(1 + a * x) / (1 - b * x) for x in d])
            okc = np.allclose(Fw, want, atol=1e-8 * max(1, np.max(abs(want)))) and \
                np.allclose(Fw - np.diag(np.diag(Fw)), 0)
            okc = okc and sv[-1] < 1e-7 * max(1, sv[0])
            okc = okc and all(abs(abs(x) - r.UpperBound) < 1e-6 * r.UpperBound for x in d if x != 0)
            if nm.startswith("DM"):
                k = int(nm[2:])
                okc = okc and all(abs(Fw[j, j] - 1) < 1e-12 for j in range(n) if j != k)
            ck(f"diskmargin wp {t} {nm}", ok and okc, f"st {st} smin {sv[-1]:.2e} F {np.diag(Fw)} want "
               f"{np.diag(want)} @ {r.Frequency}")
        # R2020a gmin
        r = DiskM()
        ct.memmove(ct.byref(r), ct.byref(mm), ct.sizeof(DiskM))
        lib.L.ctrl_diskm_gmin(ct.byref(r), ct.c_double(sg))
        a, b = (1 - sg) / 2, (1 + sg) / 2
        g1 = (1 - a * mm.DiskMargin) / (1 + b * mm.DiskMargin)
        ck(f"diskmargin gmin {t}", abs(r.GainMargin[0] - g1) < 1e-14 and
           mm.GainMargin[0] == max(g1, 0.0), f"{r.GainMargin[0]} {g1} {mm.GainMargin[0]}")
    # diskmargin(P, C): F = blkdiag(Fi, Fo) on [plant inputs; outputs]
    for t in range(4):
        Ts = 0.0 if t % 2 == 0 else 0.1
        nu, ny = 1 + t % 2, 2 - t % 2
        while True:
            P_ = rss(rng, 3, ny, nu, Ts)
            C_ = rss(rng, 2, nu, ny, Ts)
            C_ = (C_[0], 0.3 * C_[1], 0.3 * C_[2], 0.2 * C_[3])
            # closed loop of P and C (negative feedback): stable?
            L_ = (np.block([[P_[0], P_[1] @ C_[2]], [np.zeros((2, 3)), C_[0]]]),
                  np.vstack((P_[1] @ C_[3], C_[1])), np.hstack((P_[2], P_[3] @ C_[2])), P_[3] @ C_[3])
            if cl_stable(L_, Ts):
                break
        lib.reset()
        sp, sc = lib.mk(*P_, Ts=Ts), lib.mk(*C_, Ts=Ts)
        r = DiskM()
        dio = (CX * (nu + ny))()
        st = lib.L.ctrl_diskmargin_io_ex(ct.byref(r), dio, ct.byref(sp), ct.byref(sc), ct.c_double(0.0),
                                         ct.byref(lib.ar))
        d = [complex(x.re, x.im) for x in dio]
        Fi = wp_np(lib, d[:nu], r.Frequency, 0.0, Ts)
        Fo = wp_np(lib, d[nu:], r.Frequency, 0.0, Ts)
        z0 = pt(r.Frequency, Ts)
        Pw, Cw = fr(P_, z0), fr(C_, z0)
        # u = Fi uc, uc = -C y, y = Fo P u: singular I + Fi C Fo P
        M = np.eye(nu) + fr(Fi, z0) @ Cw @ fr(Fo, z0) @ Pw
        sv = np.linalg.svd(M, compute_uv=False)
        ck(f"diskmargin io wp {t}", st == 0 and sv[-1] < 1e-7 * max(1, sv[0]), f"st {st} smin {sv[-1]:.2e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    lib = Lib(ap.parse_args().lib)
    rng = np.random.default_rng(66)
    ck = Checker()
    check_mussv(lib, rng, ck)
    check_loopsens(lib, rng, ck)
    check_diskmargin(lib, rng, ck)
    check_robstab(lib, rng, ck)
    check_robstab_ext(lib, np.random.default_rng(20261209), ck)
    check_diskm_wp(lib, np.random.default_rng(20261210), ck)
    check_mu_cert(lib, np.random.default_rng(20261207), ck)
    check_mussv_peak(lib, np.random.default_rng(20261208), ck)
    for f in ck.fails:
        print("FAIL", f)
    print(f"test_robust: {ck.n} checks, {len(ck.fails)} failures")
    return 1 if ck.fails else 0


if __name__ == "__main__":
    sys.exit(main())
