#!/usr/bin/env python3
"""Models with time delays (ctrl_delay.c) against independent formulas:
frequency response with exp(-s T) / z^-T for input, output, I/O and
internal delays (closed loops written out by hand), Pade replacement,
delays set to zero, totaldelay and the argument checks."""
import argparse
import ctypes as ct
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ref_check import SS, TF, ZPK, SYS, Arena, Cplx  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
DP = ct.POINTER(ct.c_double)
IP = ct.POINTER(ct.c_ssize_t)
CLS_TF, CLS_ZPK, CLS_SS = 1, 2, 3


class DSYS(ct.Structure):
    _fields_ = [("s", SYS), ("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t),
                ("Ti", DP), ("To", DP), ("Tio", DP),
                ("nint", ct.c_ssize_t), ("tau", DP)]


class Lib:
    def __init__(self, path):
        self.L = ct.CDLL(path)
        self.buf = ct.create_string_buffer(1 << 25)
        self.ar = Arena()
        self.L.ctrl_arena_init(ct.byref(self.ar), self.buf, ct.c_size_t(len(self.buf)))
        self.keep = []

    def reset(self):
        self.L.ctrl_arena_reset(ct.byref(self.ar))
        self.keep = []

    def arr(self, x, dtype=float):
        a = np.ascontiguousarray(np.asarray(x, dtype).ravel(order="F"))
        self.keep.append(a)
        return a

    def ptr(self, x):
        if x is None:
            return None
        a = self.arr(x)
        return a.ctypes.data_as(DP)

    def ss(self, A, B, C, D, Ts=0.0):
        s = SS()
        A, B, C, D = (np.atleast_2d(np.asarray(M, float)) for M in (A, B, C, D))
        s.nx, s.ny, s.nu, s.Ts = A.shape[0], D.shape[0], D.shape[1], Ts
        s.A, s.B, s.C, s.D = (self.ptr(M) for M in (A, B, C, D))
        y = SYS()
        y.cls = CLS_SS
        y.ss = s
        return y

    def tf(self, nums, dens, Ts=0.0):
        """nums/dens: ny-by-nu lists of coefficient lists (padded here)"""
        ny, nu = len(nums), len(nums[0])
        nl, dl, nc, dc = [], [], [], []
        for j in range(nu):
            for i in range(ny):
                n, d = list(nums[i][j]), list(dens[i][j])
                L = max(len(n), len(d))
                n = [0.0] * (L - len(n)) + n
                d = [0.0] * (L - len(d)) + d
                nl.append(L); dl.append(L); nc += n; dc += d
        g = TF()
        nla = self.arr(nl, np.int64 if ct.sizeof(ct.c_ssize_t) == 8 else np.int32)
        dla = self.arr(dl, np.int64 if ct.sizeof(ct.c_ssize_t) == 8 else np.int32)
        st = self.L.ctrl_tf_create(ct.byref(g), ct.c_ssize_t(ny), ct.c_ssize_t(nu),
                                   nla.ctypes.data_as(IP), self.ptr(nc),
                                   dla.ctypes.data_as(IP), self.ptr(dc), ct.c_double(Ts),
                                   ct.byref(self.ar))
        assert st == 0, st
        y = SYS()
        y.cls = CLS_TF
        y.tf = g
        return y

    def zpk(self, z, p, k, Ts=0.0):
        """SISO zpk"""
        h = ZPK()
        it = np.int64 if ct.sizeof(ct.c_ssize_t) == 8 else np.int32
        za = (Cplx * max(len(z), 1))(*[Cplx(v.real, v.imag) for v in z])
        pa = (Cplx * max(len(p), 1))(*[Cplx(v.real, v.imag) for v in p])
        self.keep += [za, pa]
        nz = self.arr([len(z)], it); np_ = self.arr([len(p)], it)
        st = self.L.ctrl_zpk_create(ct.byref(h), ct.c_ssize_t(1), ct.c_ssize_t(1),
                                    nz.ctypes.data_as(IP), za, np_.ctypes.data_as(IP), pa,
                                    self.ptr([k]), ct.c_double(Ts), ct.byref(self.ar))
        assert st == 0, st
        y = SYS()
        y.cls = CLS_ZPK
        y.zpk = h
        return y

    def dsys(self, s, ny, nu, Ti=None, To=None, Tio=None, tau=None):
        d = DSYS()
        d.s = s
        d.ny, d.nu = ny, nu
        d.Ti, d.To, d.Tio = self.ptr(Ti), self.ptr(To), self.ptr(Tio)
        d.nint = 0 if tau is None else len(tau)
        d.tau = self.ptr(tau)
        return d

    def freqresp(self, d, w):
        H = (Cplx * (d.ny * d.nu * len(w)))()
        st = self.L.ctrl_dsys_freqresp(H, ct.byref(d), ct.c_ssize_t(len(w)), self.ptr(w),
                                       ct.byref(self.ar))
        out = np.array([complex(h.re, h.im) for h in H]).reshape((d.ny, d.nu, len(w)), order="F")
        return st, out

    def pade(self, d, Ni, No, Nx):
        o = DSYS()
        st = self.L.ctrl_dsys_pade(ct.byref(o), ct.byref(d), self.ptr(Ni), self.ptr(No),
                                   self.ptr(Nx), ct.byref(self.ar))
        return st, (o.s if st == 0 and not self.L.ctrl_dsys_has(ct.byref(o)) else o)

    def sys_freqresp(self, y, ny, nu, w):
        return self.freqresp(self.dsys(y, ny, nu), w)[1]


def check(name, got, want, tol, fails):
    got = np.asarray(got); want = np.asarray(want)
    err = np.max(np.abs(got - want)) / max(1.0, np.max(np.abs(want))) if want.size else 0.0
    if not err <= tol:
        fails.append(f"{name}: rel err {err:.2e}")
    return 1


def rand_ss(rng, n, p, m):
    A = rng.standard_normal((n, n))
    A -= (max(np.linalg.eigvals(A).real) + 0.5) * np.eye(n)
    return A, rng.standard_normal((n, m)), rng.standard_normal((p, n)), rng.standard_normal((p, m))


def ss_resp(A, B, C, D, s):
    n = A.shape[0]
    return C @ np.linalg.solve(s * np.eye(n) - A, B) + D


def pade_np(T, N):
    """MATLAB pade.m coefficients, written out independently"""
    from math import factorial
    a = np.array([factorial(2 * N - k) * factorial(N) / (factorial(2 * N) * factorial(k) * factorial(N - k))
                  * T ** k for k in range(N + 1)])
    den = a[::-1].copy()           # sum a_k (sT)^k, descending
    num = (a * (-1.0) ** np.arange(N + 1))[::-1].copy()
    return num / den[0], den / den[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    lib = Lib(ap.parse_args().lib)
    L = lib.L
    rng = np.random.default_rng(20261214)
    fails, n = [], 0
    w = np.array([0.0, 0.03, 0.4, 1.0, 2.7, 9.0, 40.0])

    # 1. tf MIMO with input, output and I/O delays
    for trial in range(10):
        lib.reset()
        ny, nu = 1 + trial % 2, 1 + (trial // 2) % 2
        nums = [[list(rng.standard_normal(2)) for _ in range(nu)] for _ in range(ny)]
        dens = [[list(np.poly(-0.3 - 3 * rng.random(2))) for _ in range(nu)] for _ in range(ny)]
        Ti, To, Tio = rng.random(nu) * 0.5, rng.random(ny) * 0.4, rng.random((ny, nu)) * 0.3
        Ti[0] = 0.0
        d = lib.dsys(lib.tf(nums, dens), ny, nu, Ti, To, Tio)
        st, H = lib.freqresp(d, w)
        want = np.zeros_like(H)
        for k, wk in enumerate(w):
            s = 1j * wk
            for i in range(ny):
                for j in range(nu):
                    want[i, j, k] = (np.polyval(nums[i][j], s) / np.polyval(dens[i][j], s)
                                     * np.exp(-s * (Ti[j] + To[i] + Tio[i, j])))
        n += check(f"tf delays {trial}", H, want, 1e-13, fails)
        T = np.zeros(ny * nu)
        L.ctrl_dsys_totaldelay(T.ctypes.data_as(DP), ct.byref(d))
        n += check(f"totaldelay {trial}", T.reshape((ny, nu), order="F"),
                   To[:, None] + Ti[None, :] + Tio, 1e-15, fails)
        # Pade: each delay factor replaced (orders per delay)
        Ni, No, Nx = 1 + np.arange(nu) % 3, 2 + np.arange(ny), 1 + (np.arange(ny * nu) % 2)
        st, out = lib.pade(d, Ni, No, Nx)
        assert st == 0 and out.cls == CLS_TF, st
        Hp = lib.sys_freqresp(out, ny, nu, w)
        want = np.zeros_like(Hp)
        Nxm = Nx.reshape((ny, nu), order="F")
        for k, wk in enumerate(w):
            s = 1j * wk
            for i in range(ny):
                for j in range(nu):
                    f = np.polyval(nums[i][j], s) / np.polyval(dens[i][j], s)
                    for Tq, Nq in ((To[i], No[i]), (Tio[i, j], Nxm[i, j]), (Ti[j], Ni[j])):
                        if Tq:
                            a, b = pade_np(Tq, Nq)
                            f *= np.polyval(a, s) / np.polyval(b, s)
                    want[i, j, k] = f
        n += check(f"tf pade {trial}", Hp, want, 1e-11, fails)

    # 2. zpk SISO
    for trial in range(6):
        lib.reset()
        z = [complex(-1.0 - trial, 0.0)]
        p = [complex(-0.5, 1.2), complex(-0.5, -1.2), complex(-2.0 - trial, 0.0)]
        k = 1.5
        d = lib.dsys(lib.zpk(z, p, k), 1, 1, [0.2], [0.05 * trial], [0.1])
        st, H = lib.freqresp(d, w)
        want = np.array([k * np.prod([1j * x - zz for zz in z]) / np.prod([1j * x - pp for pp in p])
                         * np.exp(-1j * x * (0.3 + 0.05 * trial)) for x in w])
        n += check(f"zpk delays {trial}", H.ravel(), want, 1e-13, fails)
        st, out = lib.pade(d, [3], [2], [1])
        assert st == 0 and out.cls == CLS_ZPK
        Hp = lib.sys_freqresp(out, 1, 1, w).ravel()
        f = np.array([k * np.prod([1j * x - zz for zz in z]) / np.prod([1j * x - pp for pp in p]) for x in w])
        for Tq, Nq in ((0.2, 3), (0.05 * trial, 2), (0.1, 1)):
            if Tq:
                a, b = pade_np(Tq, Nq)
                f = f * np.polyval(a, 1j * w) / np.polyval(b, 1j * w)
        n += check(f"zpk pade {trial}", Hp, f, 1e-11, fails)

    # 3. ss with internal delays: feedback(G exp(-tau s), 1) by hand, and a
    #    random H against the LFT formula
    for trial in range(8):
        lib.reset()
        nx = 1 + trial % 3
        A, B, C, D = rand_ss(rng, nx, 1, 1)
        D[:] = 0.0
        tau = 0.1 + 0.3 * rng.random()
        # H: inputs [u; w], outputs [y; z]; y = G w, z = u - G w
        Hb = np.hstack([np.zeros((nx, 1)), B])
        Hc = np.vstack([C, -C])
        Hd = np.array([[0.0, D[0, 0]], [1.0, -D[0, 0]]])
        Ti, To = [0.05 * (trial % 2)], [0.02 * trial]
        d = lib.dsys(lib.ss(A, Hb, Hc, Hd), 1, 1, Ti, To, None, [tau])
        st, H = lib.freqresp(d, w)
        want = []
        for x in w:
            g = ss_resp(A, B, C, D, 1j * x)[0, 0] * np.exp(-1j * x * tau)
            want.append(g / (1 + g) * np.exp(-1j * x * (Ti[0] + To[0])))
        n += check(f"internal feedback {trial}", H.ravel(), np.array(want), 1e-12, fails)
        # random MIMO H with two internal delays
        p, m, ni = 2, 2, 2
        A2, B2, C2, D2 = rand_ss(rng, 3, p + ni, m + ni)
        D2[p:, m:] *= 0.3
        taus = 0.1 + rng.random(ni)
        d2 = lib.dsys(lib.ss(A2, B2, C2, D2), p, m, None, None, None, taus)
        st, H2 = lib.freqresp(d2, w)
        want = np.zeros_like(H2)
        for k, x in enumerate(w):
            F = ss_resp(A2, B2, C2, D2, 1j * x)
            Dl = np.diag(np.exp(-1j * x * taus))
            want[:, :, k] = F[:p, :m] + F[:p, m:] @ Dl @ np.linalg.solve(np.eye(ni) - F[p:, m:] @ Dl, F[p:, :m])
        n += check(f"internal mimo {trial}", H2, want, 1e-12, fails)
        # delays set to zero: lft(H, I)
        out = SYS()
        assert L.ctrl_dsys_nodelay(ct.byref(out), ct.byref(d2), ct.byref(lib.ar)) == 0
        H0 = lib.sys_freqresp(out, p, m, w)
        want0 = np.zeros_like(H0)
        for k, x in enumerate(w):
            F = ss_resp(A2, B2, C2, D2, 1j * x)
            want0[:, :, k] = F[:p, :m] + F[:p, m:] @ np.linalg.solve(np.eye(ni) - F[p:, m:], F[p:, :m])
        n += check(f"nodelay {trial}", H0, want0, 1e-12, fails)
        # Pade of internal + I/O delays
        d3 = lib.dsys(lib.ss(A2, B2, C2, D2), p, m, [0.1, 0.0], [0.0, 0.2], None, taus)
        st, out = lib.pade(d3, [1, 1], [2, 2], [2, 3])
        assert st == 0
        assert out.cls == CLS_SS
        assert out.ss.nx == 3 + 2 + 3 + 1 + 2, out.ss.nx
        Hp = lib.sys_freqresp(out, p, m, w)
        wantp = np.zeros_like(Hp)
        for k, x in enumerate(w):
            s = 1j * x
            P = lambda T, N: np.polyval(*pade_np(T, N)[:1], s) / np.polyval(pade_np(T, N)[1], s)  # noqa: E731
            F = ss_resp(A2, B2, C2, D2, s)
            Dl = np.diag([P(taus[0], 2), P(taus[1], 3)])
            G = F[:p, :m] + F[:p, m:] @ Dl @ np.linalg.solve(np.eye(ni) - F[p:, m:] @ Dl, F[p:, :m])
            wantp[:, :, k] = np.diag([1.0, P(0.2, 2)]) @ G @ np.diag([P(0.1, 1), 1.0])
        n += check(f"ss pade {trial}", Hp, wantp, 1e-10, fails)

    # 4. discrete: z^-T (samples)
    for trial in range(5):
        lib.reset()
        Ts = 0.1
        A = np.array([[0.5, 0.2], [-0.1, 0.3]]); B = np.array([[1.0], [0.5]])
        C = np.array([[1.0, -1.0]]); D = np.array([[0.2]])
        d = lib.dsys(lib.ss(A, B, C, D, Ts), 1, 1, [float(trial)], [1.0], None, None)
        st, H = lib.freqresp(d, w)
        want = [ss_resp(A, B, C, D, np.exp(1j * x * Ts))[0, 0] * np.exp(1j * x * Ts) ** -(trial + 1)
                for x in w]
        n += check(f"discrete delays {trial}", H.ravel(), np.array(want), 1e-13, fails)
        st, out = lib.pade(d, [1], [1], None)
        if st != -3:
            fails.append(f"discrete pade: status {st}, expected CTRL_E_TS")
        n += 1

    # 5. argument checks
    lib.reset()
    A, B, C, D = rand_ss(rng, 2, 1, 1)
    for Ti, Ts, want in (([-0.1], 0.0, -1), ([np.inf], 0.0, -1), ([0.5], 0.1, -1), ([2.0], 0.1, 0),
                         ([0.3], 0.0, 0)):
        d = lib.dsys(lib.ss(A, B, C, D, Ts), 1, 1, Ti)
        st = L.ctrl_dsys_check(ct.byref(d))
        if st != want:
            fails.append(f"check Ti={Ti} Ts={Ts}: {st} (want {want})")
        n += 1
    # 6. partial Pade: negative orders keep the delay (exact factor stays)
    def P(T, N, s):
        a, b = pade_np(T, N)
        return np.polyval(a, s) / np.polyval(b, s)

    for trial in range(8):
        lib.reset()
        ny, nu = 2, 2
        nums = [[list(rng.standard_normal(2)) for _ in range(nu)] for _ in range(ny)]
        dens = [[list(np.poly(-0.3 - 3 * rng.random(2))) for _ in range(nu)] for _ in range(ny)]
        Ti, To, Tio = 0.1 + rng.random(nu) * 0.5, 0.1 + rng.random(ny) * 0.4, rng.random((ny, nu)) * 0.3
        Ni = [2 if (trial >> 0) & 1 else -1, 1]
        No = [-1, 3 if (trial >> 1) & 1 else -1]
        Nx = [(1 if (trial >> 2) & 1 else -1), 2, -1, 1]
        d = lib.dsys(lib.tf(nums, dens), ny, nu, Ti, To, Tio)
        st, out = lib.pade(d, Ni, No, Nx)
        assert st == 0
        if isinstance(out, SYS):
            out = lib.dsys(out, ny, nu)
        st, Hp = lib.freqresp(out, w)
        want = np.zeros_like(Hp)
        Nxm = np.reshape(Nx, (ny, nu), order="F")
        for k, x in enumerate(w):
            s_ = 1j * x
            for i in range(ny):
                for j in range(nu):
                    f = np.polyval(nums[i][j], s_) / np.polyval(dens[i][j], s_)
                    for Tq, Nq in ((To[i], No[i]), (Tio[i, j], Nxm[i, j]), (Ti[j], Ni[j])):
                        f *= np.exp(-s_ * Tq) if Nq < 0 else P(Tq, Nq, s_)
                    want[i, j, k] = f
        n += check(f"tf partial pade {trial}", Hp, want, 1e-11, fails)
        # ss: two internal delays, one kept, plus I/O delays
        p, m, ni = 2, 2, 2
        A2, B2, C2, D2 = rand_ss(rng, 3, p + ni, m + ni)
        D2[p:, m:] *= 0.3
        taus = 0.1 + rng.random(ni)
        Nt = [[2, -1], [-1, 3], [1, 2], [-1, -1]][trial % 4]
        d3 = lib.dsys(lib.ss(A2, B2, C2, D2), p, m, [0.1, 0.0], [0.0, 0.2], None, taus)
        st, out = lib.pade(d3, Ni, No, Nt)
        assert st == 0
        kept = [q for q in range(ni) if Nt[q] < 0]
        if isinstance(out, SYS):
            assert not kept and No[1] >= 0 and Ni[0] >= 0
            out = lib.dsys(out, p, m)
        elif out.nint != len(kept):
            fails.append(f"ss partial pade {trial}: nint {out.nint}")
        st, Hp = lib.freqresp(out, w)
        want = np.zeros_like(Hp)
        for k, x in enumerate(w):
            s_ = 1j * x
            F = ss_resp(A2, B2, C2, D2, s_)
            Dl = np.diag([np.exp(-s_ * taus[q]) if Nt[q] < 0 else P(taus[q], Nt[q], s_) for q in range(ni)])
            G = F[:p, :m] + F[:p, m:] @ Dl @ np.linalg.solve(np.eye(ni) - F[p:, m:] @ Dl, F[p:, :m])
            fo = np.exp(-s_ * 0.2) if No[1] < 0 else P(0.2, No[1], s_)
            fi = np.exp(-s_ * 0.1) if Ni[0] < 0 else P(0.1, Ni[0], s_)
            want[:, :, k] = np.diag([1.0, fo]) @ G @ np.diag([fi, 1.0])
        n += check(f"ss partial pade {trial}", Hp, want, 1e-10, fails)

    # ---- step responses (ctrl_dstep.c) against closed forms
    from scipy.linalg import expm as _expm

    def dstep(d, t, wantx=False, nx=0):
        t = np.asarray(t, float)
        y = np.zeros(len(t) * d.ny * d.nu)
        x = np.zeros(max(1, len(t) * nx * d.nu))
        st = L.ctrl_dsys_step(y.ctypes.data_as(DP), x.ctypes.data_as(DP) if wantx else None,
                              ct.byref(d), lib.ptr(t), ct.c_ssize_t(len(t)), ct.byref(lib.ar))
        assert st == 0, st
        return (y.reshape((len(t), d.ny, d.nu), order="F"),
                x[:len(t) * nx * d.nu].reshape((len(t), nx, d.nu), order="F"))

    def lti_step(A, B, C, D, t):
        """step response of a delay-free SISO model at t >= 0 (expm)"""
        A, B, C = np.atleast_2d(A), np.reshape(B, (-1, 1)), np.atleast_2d(C)
        nn = A.shape[0]
        out = []
        for ti in t:
            if ti < 0:
                out.append(0.0); continue
            M = np.zeros((nn + 1, nn + 1)); M[:nn, :nn] = A; M[:nn, nn:] = B
            xs = (_expm(M * ti) @ np.r_[np.zeros(nn), 1.0])[:nn]
            out.append(float((C @ xs).ravel()[0]) + D)
        return np.array(out)

    # (1) feedback(G1 e^{-0.3 s}, 1): exact by the method of steps
    Ag = np.array([[-3.0, -2.0], [1.0, 0.0]]); Bg = np.array([[2.0], [0.0]]); Cg = np.array([[0.0, 1.0]])
    tau = 0.3

    def fb_exact(t):
        if t < tau:
            return 0.0, np.zeros(2)
        K = int(np.floor(t / tau + 1e-12)); s_ = t - K * tau
        ends = []

        def prop(Kc, ss_):
            N = 2 * Kc + 1; M = np.zeros((N, N))
            for jj in range(Kc):
                r = 2 * jj; M[r:r + 2, r:r + 2] = Ag; M[r:r + 2, N - 1:N] = Bg
                if jj < Kc - 1:
                    M[r:r + 2, r + 2:r + 4] = -Bg @ Cg
            X0 = np.zeros(N); X0[-1] = 1
            for jj in range(Kc):
                idx = Kc - jj - 1
                X0[2 * jj:2 * jj + 2] = ends[idx - 1] if idx >= 1 else 0
            return _expm(M * ss_) @ X0
        for k in range(1, K):
            ends.append(prop(k, tau)[0:2])
        X = prop(K, s_)
        return float((Cg @ X[0:2])[0]), X[0:2]
    Hb = lib.ss(Ag, np.c_[np.zeros((2, 1)), Bg], np.r_[Cg, -Cg], [[0.0, 0.0], [1.0, 0.0]])
    d1 = lib.dsys(Hb, 1, 1, None, None, None, [tau])
    tq = np.r_[0.0, 0.1, 0.29, 0.3, 0.3001, np.linspace(0.31, 3.0, 97), 1.2345, 2.9999]
    y1, x1 = dstep(d1, tq, True, 2)
    ref = np.array([fb_exact(t_)[0] for t_ in tq]); xref = np.array([fb_exact(t_)[1] for t_ in tq])
    n += check("dstep feedback internal delay", y1[:, 0, 0], ref, 1e-9, fails)
    n += check("dstep feedback states", x1[:, :, 0], xref, 1e-9, fails)

    # (2) jumps through D21 / D22: z = u + 0.5 w, y = x, x' = -x + w, w(t) = z(t - tau)
    tau2 = 0.25
    H2 = lib.ss([[-1.0]], [[0.0, 1.0]], [[1.0], [0.0]], [[0.0, 0.0], [1.0, 0.5]])
    d2 = lib.dsys(H2, 1, 1, None, None, None, [tau2])
    tq2 = np.r_[np.arange(0, 41) * 0.05, 0.25, 0.5, 0.75, 1.0, 0.2501, 0.7499]
    y2, _ = dstep(d2, tq2)
    ref2 = [sum(0.5 ** (k - 1) * (1 - np.exp(-(t_ - k * tau2))) for k in range(1, 40)
                if k * tau2 <= t_ + 1e-12) for t_ in tq2]
    n += check("dstep D22 staircase filtered", y2[:, 0, 0], ref2, 1e-9, fails)
    # static: y = w, z = u + 0.5 w (right limits at the jumps)
    H3 = lib.ss(np.zeros((0, 0)), np.zeros((0, 2)), np.zeros((2, 0)), [[0.0, 1.0], [1.0, 0.5]])
    d3s = lib.dsys(H3, 1, 1, None, None, None, [tau2])
    tq3 = np.r_[0.0, 0.2, 0.25, 0.3, 0.5, 0.74, 0.75, 1.0, 1.6]
    y3, _ = dstep(d3s, tq3)
    ref3 = [2 * (1 - 0.5 ** np.floor(t_ / tau2 + 1e-12)) for t_ in tq3]
    n += check("dstep D22 staircase static", y3[:, 0, 0], ref3, 1e-12, fails)

    # (3) two incommensurate delays: x' = -2 x + w1 + 0.5 w2, z1 = z2 = u
    ta, tb = 0.3, 0.1 * np.sqrt(2)
    H4 = lib.ss([[-2.0]], [[0.0, 1.0, 0.5]], [[1.0], [0.0], [0.0]],
                [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    d4 = lib.dsys(H4, 1, 1, None, None, None, [ta, tb])
    tq4 = np.linspace(0, 2, 77)
    y4, _ = dstep(d4, tq4)
    ref4 = [(0.5 * (1 - np.exp(-2 * (t_ - ta))) if t_ >= ta else 0) +
            (0.25 * (1 - np.exp(-2 * (t_ - tb))) if t_ >= tb else 0) for t_ in tq4]
    n += check("dstep two delays", y4[:, 0, 0], ref4, 1e-9, fails)

    # (4) input and output delays only (2x2), against shifted expm responses
    A5 = np.array([[-1.0, 0.5], [0.0, -3.0]]); B5 = np.array([[1.0, 0.0], [0.5, 2.0]])
    C5 = np.array([[1.0, 0.0], [1.0, 1.0]]); D5 = np.array([[0.0, 0.3], [0.0, 0.0]])
    Ti5, To5 = [0.13, 0.0], [0.0, 0.07]
    d5 = lib.dsys(lib.ss(A5, B5, C5, D5), 2, 2, Ti5, To5)
    tq5 = np.r_[np.linspace(0, 1.5, 31), 0.13, 0.07, 0.2]
    y5, x5 = dstep(d5, tq5, True, 2)
    for i_ in range(2):
        for j_ in range(2):
            want5 = lti_step(A5, B5[:, j_], C5[i_], D5[i_, j_], tq5 - Ti5[j_] - To5[i_])
            n += check(f"dstep io delays {i_}{j_}", y5[:, i_, j_], want5, 1e-11, fails)
    print(f"test_delay: {n} checks, {len(fails)} failures")
    for f in fails[:30]:
        print("  FAIL", f)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
