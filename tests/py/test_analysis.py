#!/usr/bin/env python3
"""
test_analysis.py - check the Faz0b analysis functions (ctrl_analysis.c,
ctrl_zeros.c, ctrl_hinf.c) against SciPy / NumPy on random systems
(independent implementations; MATLAB comparison is done by N4).

    python3 tests/py/test_analysis.py [--lib build/libctrl.so]
"""
import argparse
import ctypes as ct
import os
import sys

import numpy as np
import scipy.linalg as sl
import scipy.signal as ss

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ref_check import SS, Arena, Cplx  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
DP = ct.POINTER(ct.c_double)


class Lib:
    def __init__(self, path):
        self.L = ct.CDLL(path)
        self.buf = ct.create_string_buffer(1 << 26)
        self.ar = Arena()
        self.L.ctrl_arena_init(ct.byref(self.ar), self.buf, ct.c_size_t(1 << 26))

    def reset(self):
        self.L.ctrl_arena_reset(ct.byref(self.ar))

    def mk(self, A, B, C, D, Ts=0.0, E=None):
        self.keep = getattr(self, "keep", [])
        s = SS()
        A = np.asfortranarray(A, float); B = np.asfortranarray(B, float)
        C = np.asfortranarray(C, float); D = np.asfortranarray(D, float)
        s.nx, s.ny, s.nu, s.Ts = A.shape[0], D.shape[0], D.shape[1], Ts
        for nm, M in (("A", A), ("B", B), ("C", C), ("D", D)):
            self.keep.append(M)
            setattr(s, nm, M.ctypes.data_as(DP))
        if E is not None:
            E = np.asfortranarray(E, float)
            self.keep.append(E)
            s.E = E.ctypes.data_as(DP)
        return s


def arr(n):
    return np.zeros(n, order="F")


def ptr(x):
    return x.ctypes.data_as(DP)


def rss(rng, n, p, m, Ts=0.0):
    A = rng.standard_normal((n, n))
    if Ts == 0:
        A -= (max(np.linalg.eigvals(A).real) + 0.5) * np.eye(n)
    else:
        A *= 0.9 / max(abs(np.linalg.eigvals(A)))
    return A, rng.standard_normal((n, m)), rng.standard_normal((p, n)), rng.standard_normal((p, m))


def check(name, got, want, tol, fails):
    got = np.asarray(got); want = np.asarray(want)
    err = np.max(np.abs(got - want)) / max(1.0, np.max(np.abs(want))) if want.size else 0.0
    ok = err <= tol
    if not ok:
        fails.append(f"{name}: rel err {err:.2e}")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    a = ap.parse_args()
    lib = Lib(a.lib)
    L = lib.L
    rng = np.random.default_rng(7)
    fails = []
    n_checks = 0

    for trial in range(30):
        n = 1 + trial % 7
        p = 1 + trial % 3
        m = 1 + (trial // 3) % 3
        for Ts in (0.0, 0.1):
            lib.reset()
            A, B, C, D = rss(rng, n, p, m, Ts)
            s = lib.mk(A, B, C, D, Ts)
            # pole
            pp = (Cplx * n)(); npl = ct.c_ssize_t()
            assert L.ctrl_ss_pole(pp, ct.byref(npl), ct.byref(s), ct.byref(lib.ar)) == 0
            got = np.sort_complex(np.array([complex(z.re, z.im) for z in pp][:npl.value]))
            check(f"pole n{n}", got, np.sort_complex(np.linalg.eigvals(A)), 1e-10, fails); n_checks += 1
            # dcgain
            G = arr(p * m)
            assert L.ctrl_ss_dcgain(ptr(G), ct.byref(s), ct.byref(lib.ar)) == 0
            s0 = 0.0 if Ts == 0 else 1.0
            want = D + C @ np.linalg.solve(s0 * np.eye(n) - A, B)
            check("dcgain", G.reshape((p, m), order="F"), want, 1e-10, fails); n_checks += 1
            # ctrb / obsv
            Co = arr(n * n * m)
            assert L.ctrl_ss_ctrb(ptr(Co), ct.byref(s), ct.byref(lib.ar)) == 0
            want = np.hstack([np.linalg.matrix_power(A, k) @ B for k in range(n)])
            check("ctrb", Co.reshape((n, n * m), order="F"), want, 1e-12, fails); n_checks += 1
            Ob = arr(n * p * n)
            assert L.ctrl_ss_obsv(ptr(Ob), ct.byref(s), ct.byref(lib.ar)) == 0
            want = np.vstack([C @ np.linalg.matrix_power(A, k) for k in range(n)])
            check("obsv", Ob.reshape((n * p, n), order="F"), want, 1e-12, fails); n_checks += 1
            # sigma
            w = np.logspace(-2, 1.4, 9)
            ns = min(p, m)
            sv = arr(ns * len(w))
            assert L.ctrl_ss_sigma(ptr(sv), ct.byref(s), len(w), ptr(w), 0, ct.byref(lib.ar)) == 0
            zz = 1j * w if Ts == 0 else np.exp(1j * w * Ts)
            want = np.array([np.linalg.svd(D + C @ np.linalg.solve(z * np.eye(n) - A, B),
                                           compute_uv=False) for z in zz]).T
            check("sigma", sv.reshape((ns, len(w)), order="F"), want, 1e-10, fails); n_checks += 1
            if p == m:
                for typ in (1, 2, 3):
                    assert L.ctrl_ss_sigma(ptr(sv), ct.byref(s), len(w), ptr(w), typ, ct.byref(lib.ar)) == 0
                    Hs = [D + C @ np.linalg.solve(z * np.eye(n) - A, B) for z in zz]
                    f = {1: lambda H: np.linalg.inv(H), 2: lambda H: np.eye(p) + H,
                         3: lambda H: np.eye(p) + np.linalg.inv(H)}[typ]
                    want = np.array([np.linalg.svd(f(H), compute_uv=False) for H in Hs]).T
                    check(f"sigma type{typ}", sv.reshape((ns, len(w)), order="F"), want, 1e-9, fails)
                    n_checks += 1
            # gram
            for t, rhs in (("c", B @ B.T), ("o", C.T @ C)):
                W = arr(n * n)
                assert L.ctrl_ss_gram(ptr(W), ct.byref(s), ct.c_int(ord(t)), ct.byref(lib.ar)) == 0
                AA = A if t == "c" else A.T
                want = (sl.solve_continuous_lyapunov(AA, -rhs) if Ts == 0
                        else sl.solve_discrete_lyapunov(AA, rhs))
                check(f"gram {t} Ts{Ts}", W.reshape((n, n), order="F"), want, 1e-9, fails); n_checks += 1
                R = arr(n * n)
                assert L.ctrl_ss_gram(ptr(R), ct.byref(s), ct.c_int(ord(t.upper())), ct.byref(lib.ar)) == 0
                R = R.reshape((n, n), order="F")
                check(f"gram {t}f", R.T @ R, want, 1e-8, fails); n_checks += 1
                if np.any(np.tril(R, -1) != 0):
                    fails.append("gram factor not upper triangular")
            # H2 norm
            nr = ct.c_double()
            s2 = lib.mk(A, B, C, np.zeros((p, m)) if Ts == 0 else D, Ts)
            assert L.ctrl_ss_norm2(ct.byref(nr), ct.byref(s2), ct.byref(lib.ar)) == 0
            if Ts == 0:
                Wc = sl.solve_continuous_lyapunov(A, -B @ B.T)
                want = np.sqrt(np.trace(C @ Wc @ C.T))
            else:
                Wc = sl.solve_discrete_lyapunov(A, B @ B.T)
                want = np.sqrt(np.trace(C @ Wc @ C.T + D @ D.T))
            check("norm2", nr.value, want, 1e-9, fails); n_checks += 1
            # lqr / dlqr
            Q = C.T @ C + 0.1 * np.eye(n)
            Rm = np.eye(m) + 0.3 * np.diag(rng.random(m))
            Nm = 0.05 * rng.standard_normal((n, m))
            K = arr(m * n); S = arr(n * n); e = (Cplx * n)()
            st = L.ctrl_lqr(ptr(K), ptr(S), e, n, m, ptr(np.asfortranarray(A)), ptr(np.asfortranarray(B)),
                            ptr(np.asfortranarray(Q)), ptr(np.asfortranarray(Rm)), ptr(np.asfortranarray(Nm)),
                            ct.c_int(Ts != 0), ct.byref(lib.ar))
            assert st == 0, st
            if Ts == 0:
                Sw = sl.solve_continuous_are(A, B, Q, Rm, s=Nm)
                Kw = np.linalg.solve(Rm, B.T @ Sw + Nm.T)
            else:
                Sw = sl.solve_discrete_are(A, B, Q, Rm, s=Nm)
                Kw = np.linalg.solve(Rm + B.T @ Sw @ B, B.T @ Sw @ A + Nm.T)
            check(f"lqr S Ts{Ts}", S.reshape((n, n), order="F"), Sw, 1e-8, fails); n_checks += 1
            check(f"lqr K Ts{Ts}", K.reshape((m, n), order="F"), Kw, 1e-8, fails); n_checks += 1
            ev = np.sort_complex(np.array([complex(z.re, z.im) for z in e]))
            check("lqr e", ev, np.sort_complex(np.linalg.eigvals(A - B @ Kw)), 1e-8, fails); n_checks += 1
            # c2d (continuous only)
            if Ts == 0:
                Mexp = 3 * rng.standard_normal((n, n))
                F = arr(n * n)
                assert L.ctrl_expm(ptr(F), n, ptr(np.asfortranarray(Mexp)), ct.byref(lib.ar)) == 0
                check("expm", F.reshape((n, n), order="F"), sl.expm(Mexp), 1e-11, fails); n_checks += 1
                for meth, code in (("zoh", 0), ("foh", 1), ("impulse", 2), ("bilinear", 3)):
                    out = SS()
                    st = L.ctrl_ss_c2d(ct.byref(out), ct.byref(s), ct.c_double(0.1), ct.c_int(code),
                                       ct.c_double(0.0), ct.byref(lib.ar))
                    assert st == 0, (meth, st)
                    Ad = np.ctypeslib.as_array(out.A, (n * n,)).reshape((n, n), order="F")
                    Bd = np.ctypeslib.as_array(out.B, (n * m,)).reshape((n, m), order="F")
                    Cd = np.ctypeslib.as_array(out.C, (p * n,)).reshape((p, n), order="F")
                    Dd = np.ctypeslib.as_array(out.D, (p * m,)).reshape((p, m), order="F")
                    zz = np.exp(1j * np.array([0.3, 2.0, 11.0]) * 0.1)
                    Hg = [Dd + Cd @ np.linalg.solve(z * np.eye(n) - Ad, Bd) for z in zz]
                    if meth == "impulse":
                        # Ts * sum_k C e^{A k Ts} B z^-k  (+ D)
                        Phi = sl.expm(A * 0.1)
                        Hw = [D + 0.1 * z * C @ np.linalg.solve(z * np.eye(n) - Phi, B) for z in zz]
                    else:
                        sd = ss.cont2discrete((A, B, C, D), 0.1, method=meth)
                        Hw = [sd[3] + sd[2] @ np.linalg.solve(z * np.eye(n) - sd[0], sd[1]) for z in zz]
                    check(f"c2d {meth}", np.array(Hg), np.array(Hw), 1e-9, fails); n_checks += 1

    n_checks += check_zeros_peak(lib, rng, fails)
    print(f"test_analysis: {n_checks} checks, {len(fails)} failures")
    for f in fails[:40]:
        print("  FAIL", f)
    return 1 if fails else 0


def check_zeros_peak(lib, rng, fails):
    """tzero (normal rank, rank drop, square pencil), damp, peak gain"""
    L = lib.L
    nc = 0
    for trial in range(60):
        n = 1 + trial % 6; p = 1 + trial % 3; m = 1 + (trial // 3) % 3
        A = rng.standard_normal((n, n)); B = rng.standard_normal((n, m))
        C = rng.standard_normal((p, n)); D = rng.standard_normal((p, m)) * (trial % 2)
        if trial % 4 == 1 and m >= 2:
            B[:, 1] = B[:, 0]; D[:, 1] = D[:, 0]
        lib.reset()
        s = lib.mk(A, B, C, D)
        z = (Cplx * n)(); nz = ct.c_ssize_t(); nr = ct.c_ssize_t()
        assert L.ctrl_ss_tzero(z, ct.byref(nz), ct.byref(nr), ct.byref(s), ct.byref(lib.ar)) == 0
        lam = complex(rng.standard_normal(), rng.standard_normal())
        G = D + C @ np.linalg.solve(lam * np.eye(n) - A, B)
        r = np.linalg.matrix_rank(G, tol=1e-9 * max(1, np.linalg.norm(G)))
        nc += 1
        if r != nr.value:
            fails.append(f"tzero nrank {nr.value} != {r}")
            continue
        for zz in [complex(v.re, v.im) for v in z][:nz.value]:
            sv = np.linalg.svd(np.block([[A - zz * np.eye(n), B], [C, D]]), compute_uv=False)
            if sv[n + r - 1] > 1e-7 * sv[0]:
                fails.append(f"tzero {zz} is not a zero")
        # damp: sorted natural frequencies of the poles
        wn = arr(n); ze = arr(n); pl = (Cplx * n)(); npl = ct.c_ssize_t()
        assert L.ctrl_ss_damp(ptr(wn), ptr(ze), pl, ct.byref(npl), ct.byref(s), ct.byref(lib.ar)) == 0
        ev = np.linalg.eigvals(A)
        check("damp wn", wn, np.sort(np.abs(ev)), 1e-10, fails); nc += 1
        # peak gain (stable continuous and discrete) against a dense sweep
        for Ts in (0.0, 0.1):
            A2, B2, C2, D2 = rss(rng, n, p, m, Ts)
            lib.reset()
            s2 = lib.mk(A2, B2, C2, D2, Ts)
            g = ct.c_double(); f = ct.c_double()
            assert L.ctrl_ss_peakgain(ct.byref(g), ct.byref(f), ct.byref(s2), ct.c_double(0.01),
                                      None, ct.byref(lib.ar)) == 0
            w = np.logspace(-3, 3, 3000) if Ts == 0 else np.linspace(0, np.pi / Ts, 3000)
            zz = 1j * w if Ts == 0 else np.exp(1j * w * Ts)
            sw = max(np.linalg.svd(D2 + C2 @ np.linalg.solve(x * np.eye(n) - A2, B2),
                                   compute_uv=False)[0] for x in zz)
            if Ts == 0:
                sw = max(sw, np.linalg.svd(D2, compute_uv=False)[0])
            nc += 1
            if not (sw * (1 - 1e-9) <= g.value <= sw * 1.05):
                fails.append(f"peakgain {g.value} vs sweep {sw} (Ts {Ts})")
            if np.isfinite(f.value):
                x = 1j * f.value if Ts == 0 else np.exp(1j * f.value * Ts)
                gf = np.linalg.svd(D2 + C2 @ np.linalg.solve(x * np.eye(n) - A2, B2), compute_uv=False)[0]
                if abs(gf - g.value) > 1e-9 * g.value:
                    fails.append("peakgain not attained at fpeak")
    return nc


if __name__ == "__main__":
    sys.exit(main())
