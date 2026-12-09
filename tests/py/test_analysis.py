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
                        # Ts * sum_k C e^{A k Ts} B z^-k (MATLAB drops the continuous D)
                        Phi = sl.expm(A * 0.1)
                        Hw = [0.1 * z * C @ np.linalg.solve(z * np.eye(n) - Phi, B) for z in zz]
                    else:
                        sd = ss.cont2discrete((A, B, C, D), 0.1, method=meth)
                        Hw = [sd[3] + sd[2] @ np.linalg.solve(z * np.eye(n) - sd[0], sd[1]) for z in zz]
                    check(f"c2d {meth}", np.array(Hg), np.array(Hw), 1e-9, fails); n_checks += 1

    n_checks += check_zeros_peak(lib, rng, fails)
    n_checks += check_descriptor(lib, rng, fails)
    n_checks += check_minreal_zpk(lib, rng, fails)
    n_checks += check_loop(lib, rng, fails)
    n_checks += check_disc(lib, rng, fails)
    n_checks += check_margin(lib, rng, fails)
    n_checks += check_gaincross_all(lib, rng, fails)
    n_checks += check_time(lib, rng, fails)
    n_checks += check_stepinfo_exact(lib, rng, fails)
    n_checks += check_stepinfo_v(lib, rng, fails)
    n_checks += check_scale(lib, rng, fails)
    n_checks += check_fgrid(lib, rng, fails)
    n_checks += check_step_cfg(lib, np.random.default_rng(20261211), fails)
    print(f"test_analysis: {n_checks} checks, {len(fails)} failures")
    for f in fails[:40]:
        print("  FAIL", f)
    return 1 if fails else 0


def rdss(rng, nf, ninf, p, m, nilpotent):
    """random regular descriptor model: nf finite modes, ninf infinite ones
    (a zero block, or a nilpotent shift block when nilpotent), hidden by
    random similarities (as ip_ref_rdss)"""
    Af = rng.standard_normal((nf, nf)) - 2.5 * np.eye(nf)
    N = np.diag(np.ones(ninf - 1), 1) if (nilpotent and ninf > 1) else np.zeros((ninf, ninf))
    n = nf + ninf
    Ew = sl.block_diag(np.eye(nf), N)
    Aw = sl.block_diag(Af, np.eye(ninf))
    T = rng.standard_normal((n, n)) + 3 * np.eye(n)
    S = rng.standard_normal((n, n)) + 3 * np.eye(n)
    return (T @ Aw @ S, T @ rng.standard_normal((n, m)), rng.standard_normal((p, n)) @ S,
            rng.standard_normal((p, m)), T @ Ew @ S)


def ss_out(out):
    n, p, m = out.nx, out.ny, out.nu
    get = lambda P, r, c: (np.ctypeslib.as_array(P, (r * c,)).reshape((r, c), order="F").copy()
                           if r * c > 0 else np.zeros((r, c)))
    E = get(out.E, n, n) if out.E else None
    return get(out.A, n, n), get(out.B, n, m), get(out.C, p, n), get(out.D, p, m), E


def check_descriptor(lib, rng, fails):
    """ctrl_ss_explicit (singular E), c2d / peak gain / H2 of descriptors"""
    L = lib.L
    nc = 0
    for trial in range(40):
        nf = 1 + trial % 4; ninf = 1 + trial % 3; p = 1 + trial % 2; m = 1 + (trial // 2) % 2
        nil = trial % 3 == 2 and ninf > 1
        A, B, C, D, E = rdss(rng, nf, ninf, p, m, nil)
        lib.reset()
        s = lib.mk(A, B, C, D, 0.0, E)
        x = SS()
        st = L.ctrl_ss_explicit(ct.byref(x), ct.byref(s), ct.byref(lib.ar))
        nc += 1
        if nil:
            if st != -7:
                fails.append(f"explicit: improper model not detected (st {st})")
            continue
        if st != 0 or x.nx != nf:
            fails.append(f"explicit: st {st}, nx {x.nx} != {nf}")
            continue
        Ax, Bx, Cx, Dx, _ = ss_out(x)
        for w in (0.0, 0.7, 3.0, 40.0):
            Gd = D + C @ np.linalg.solve(1j * w * E - A, B)
            Gx = Dx + Cx @ np.linalg.solve(1j * w * np.eye(nf) - Ax, Bx)
            check("explicit freq", Gx, Gd, 1e-8, fails)
        # tustin of the descriptor (keeps E) and zoh (reduced)
        for code in (0, 3):
            out = SS()
            st = L.ctrl_ss_c2d(ct.byref(out), ct.byref(s), ct.c_double(0.1), ct.c_int(code),
                               ct.c_double(0.0), ct.byref(lib.ar))
            nc += 1
            if st != 0:
                fails.append(f"c2d dss code {code}: st {st}")
                continue
            Ad, Bd, Cd, Dd, Ed = ss_out(out)
            Ed = np.eye(Ad.shape[0]) if Ed is None else Ed
            for th in (0.05, 0.9, 2.5):
                z = np.exp(1j * th)
                Hd = Dd + Cd @ np.linalg.solve(z * Ed - Ad, Bd)
                if code == 3:
                    sc = 20.0 * (z - 1) / (z + 1)
                    Hw = D + C @ np.linalg.solve(sc * E - A, B)
                else:
                    sd = ss.cont2discrete((Ax, Bx, Cx, Dx), 0.1, method="zoh")
                    Hw = sd[3] + sd[2] @ np.linalg.solve(z * np.eye(nf) - sd[0], sd[1])
                check(f"c2d dss {code}", Hd, Hw, 1e-8, fails)
        # peak gain of the descriptor equals that of the explicit model
        lib.reset()
        s = lib.mk(A, B, C, D, 0.0, E)
        g1 = ct.c_double(); f1 = ct.c_double(); g2 = ct.c_double(); f2 = ct.c_double()
        st1 = L.ctrl_ss_peakgain(ct.byref(g1), ct.byref(f1), ct.byref(s), ct.c_double(1e-6),
                                 None, ct.byref(lib.ar))
        sx = lib.mk(Ax, Bx, Cx, Dx)
        st2 = L.ctrl_ss_peakgain(ct.byref(g2), ct.byref(f2), ct.byref(sx), ct.c_double(1e-6),
                                 None, ct.byref(lib.ar))
        nc += 1
        if st1 or st2 or abs(g1.value - g2.value) > 1e-6 * max(1.0, g2.value):
            fails.append(f"peak dss {g1.value} vs {g2.value} (st {st1},{st2})")
        # discrete descriptor (singular E) through the bilinear pencil
        sdd = lib.mk(A * 0.1, B, C, D, 0.1, E)
        st1 = L.ctrl_ss_peakgain(ct.byref(g1), ct.byref(f1), ct.byref(sdd), ct.c_double(1e-6),
                                 None, ct.byref(lib.ar))
        ww = np.linspace(1e-3, np.pi / 0.1, 4000)
        gs = [np.linalg.svd(D + C @ np.linalg.solve(np.exp(1j * w * 0.1) * E - A * 0.1, B),
                            compute_uv=False)[0] for w in ww]
        nc += 1
        if st1 or g1.value < max(gs) * (1 - 1e-6):
            fails.append(f"peak discrete dss {g1.value} < sweep {max(gs)} (st {st1})")
    # continuous improper: Inf at Inf; discrete improper: finite
    A, B, C, D, E = rdss(rng, 2, 2, 1, 1, True)
    lib.reset()
    s = lib.mk(A, B, C, D, 0.0, E)
    g = ct.c_double(); f = ct.c_double()
    st = L.ctrl_ss_peakgain(ct.byref(g), ct.byref(f), ct.byref(s), ct.c_double(1e-2), None,
                            ct.byref(lib.ar))
    nc += 1
    if st or g.value != np.inf or f.value != np.inf:
        fails.append(f"peak improper continuous: {g.value} @ {f.value} (st {st})")
    sd = lib.mk(A * 0.1, B, C, D, 0.1, E)
    st = L.ctrl_ss_peakgain(ct.byref(g), ct.byref(f), ct.byref(sd), ct.c_double(1e-6), None,
                            ct.byref(lib.ar))
    ww = np.linspace(1e-3, np.pi / 0.1, 4000)
    gs = [abs((D + C @ np.linalg.solve(np.exp(1j * w * 0.1) * E - A * 0.1, B))[0, 0]) for w in ww]
    nc += 1
    if st or not np.isfinite(g.value) or g.value < max(gs) * (1 - 1e-6):
        fails.append(f"peak improper discrete: {g.value} vs sweep {max(gs)} (st {st})")
    return nc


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


def check_minreal_zpk(lib, rng, fails):
    """ss minreal (PBH test per eigenvalue cluster) and c2d tustin of zpk"""
    import ref_check as R
    L = lib.L
    nc = 0
    for trial in range(40):
        Ts = 0.0 if trial % 2 == 0 else 0.1
        nm = 2 + trial % 3; p = 1 + trial % 2; m = 1 + (trial // 2) % 2
        A, B, C, D = rss(rng, nm, p, m, Ts)
        # hidden modes: one uncontrollable and one unobservable state,
        # mixed into all states by an orthogonal similarity
        au = -0.7 if Ts == 0 else 0.3
        ao = -1.3 if Ts == 0 else -0.4
        n = nm + 2
        Af = sl.block_diag(A, [[au]], [[ao]])
        Af[:nm, nm] = rng.standard_normal(nm)          # uncontrollable state feeds the rest
        Af[nm + 1, :nm] = rng.standard_normal(nm)      # unobservable state is driven
        Bf = np.vstack([B, np.zeros((1, m)), rng.standard_normal((1, m))])
        Cf = np.hstack([C, rng.standard_normal((p, 1)), np.zeros((p, 1))])
        Q = np.linalg.qr(rng.standard_normal((n, n)))[0]
        Af, Bf, Cf = Q.T @ Af @ Q, Q.T @ Bf, Cf @ Q
        lib.reset()
        s = lib.mk(Af, Bf, Cf, D, Ts)
        out = SS()
        st = L.ctrl_ss_minreal(ct.byref(out), ct.byref(s), ct.c_double(-1.0), ct.byref(lib.ar))
        nc += 1
        if st != 0 or out.nx != nm:
            fails.append(f"minreal order {out.nx} != {nm} (st {st})")
            continue
        Ar, Br, Cr, Dr, _ = ss_out(out)
        zz = [1j * w if Ts == 0 else np.exp(1j * w * Ts) for w in (0.1, 0.7, 2.3, 9.0)]
        Hg = [Dr + Cr @ np.linalg.solve(z * np.eye(nm) - Ar, Br) for z in zz]
        Hw = [D + C @ np.linalg.solve(z * np.eye(nm) - A, B) for z in zz]
        check("minreal I/O", np.array(Hg), np.array(Hw), 1e-9, fails); nc += 1
        # minimal model: returned unchanged
        lib.reset()
        s = lib.mk(A, B, C, D, Ts)
        out = SS()
        assert L.ctrl_ss_minreal(ct.byref(out), ct.byref(s), ct.c_double(-1.0), ct.byref(lib.ar)) == 0
        Ar, Br, Cr, Dr, _ = ss_out(out)
        nc += 1
        if Ar.shape != A.shape or np.any(Ar != A) or np.any(Br != B) or np.any(Cr != C):
            fails.append("minreal changed a minimal model")
    # zpk tustin: direct zero/pole map against the ss route
    for trial in range(20):
        nzr = trial % 4; npl = nzr + trial % 3
        z = list(rng.standard_normal(nzr) - 1.0); pz = list(-np.abs(rng.standard_normal(npl)) - 0.2)
        if trial % 3 == 0 and npl >= 2:
            pz[0] = complex(-0.5, 2.0); pz[1] = complex(-0.5, -2.0)
        k = rng.standard_normal()
        w0 = 0.0 if trial % 2 == 0 else 3.0
        lib.reset()
        Z = np.empty((1, 1), dtype=object); P = np.empty((1, 1), dtype=object)
        Z[0, 0] = np.array(z, complex); P[0, 0] = np.array(pz, complex)
        h = R.Lib.mk_zpk(lib, Z, P, np.array([[k]]), 0.0)
        out = R.ZPK()
        assert L.ctrl_zpk_c2d_tustin(ct.byref(out), ct.byref(h), ct.c_double(0.1), ct.c_double(w0),
                                     ct.byref(lib.ar)) == 0
        Zd, Pd, Kd = R.get_zpk(out)
        c = 2 / 0.1 if w0 == 0 else w0 / np.tan(w0 * 0.1 / 2)
        for w in (0.3, 2.0, 11.0):
            zq = np.exp(1j * w * 0.1)
            sq = c * (zq - 1) / (zq + 1)
            Hc = k * np.prod(sq - np.array(z, complex)) / np.prod(sq - np.array(pz, complex))
            Hd = Kd[0, 0] * np.prod(zq - Zd[0, 0]) / np.prod(zq - Pd[0, 0])
            nc += 1
            if abs(Hd - Hc) > 1e-10 * max(1, abs(Hc)):
                fails.append(f"zpk tustin {Hd} vs {Hc}")
        if len(Zd[0, 0]) != max(nzr, npl) or len(Pd[0, 0]) != max(nzr, npl):
            fails.append("zpk tustin counts")
    return nc



def check_loop(lib, rng, fails):
    """getLoopTransfer / getSensitivity / getCompSensitivity / getIOTransfer
    on T = feedback(G*X*K, I) (X: analysis point, K: tunable gain) against
    the closed-form transfers: with X opened, z = -K G d (L_raw)"""
    from ref_lft import LFT, SIG
    L = lib.L
    nc = 0
    for trial in range(12):
        lib.reset()
        m = 1 + trial % 3
        Ts = 0.0 if trial % 2 == 0 else 0.1
        A, B, C, D = rss(rng, 3, m, m, Ts)
        D *= 0.3
        Kv = np.asfortranarray(0.2 * rng.standard_normal((m, m)) + 0.5 * np.eye(m))
        g = LFT(); x = LFT(); k = LFT(); gx = LFT(); gxk = LFT(); I = LFT(); T = LFT()
        L.ctrl_lft_from_ss(ct.byref(g), ct.byref(lib.mk(A, B, C, D, Ts)), ct.byref(lib.ar))
        L.ctrl_lft_block(ct.byref(x), ct.c_int(2), ct.c_ssize_t(1), ct.c_ssize_t(m), ct.c_ssize_t(m), None,
                         ct.c_double(Ts), ct.byref(lib.ar))
        L.ctrl_lft_block(ct.byref(k), ct.c_int(1), ct.c_ssize_t(2), ct.c_ssize_t(m), ct.c_ssize_t(m), ptr(Kv),
                         ct.c_double(Ts), ct.byref(lib.ar))
        L.ctrl_lft_mtimes(ct.byref(gx), ct.byref(g), ct.byref(x), ct.byref(lib.ar))
        L.ctrl_lft_mtimes(ct.byref(gxk), ct.byref(gx), ct.byref(k), ct.byref(lib.ar))
        L.ctrl_lft_from_ss(ct.byref(I), ct.byref(lib.mk(np.zeros((0, 0)), np.zeros((0, m)), np.zeros((m, 0)),
                                                         np.eye(m), Ts)), ct.byref(lib.ar))
        st = L.ctrl_lft_feedback(ct.byref(T), ct.byref(gxk), ct.byref(I), ct.c_double(-1.0), ct.byref(lib.ar))
        assert st == 0, st
        xb = [b for b in range(T.nblk) if T.blk[b].type == 2][0]
        locs = (SIG * m)(*[SIG(1, xb, c) for c in range(m)])
        none = (SIG * 1)()
        w = np.array([0.3, 1.1, 2.7])
        zz = np.exp(1j * w * Ts) if Ts else 1j * w

        def resp(lft_obj):
            v = SS()
            assert L.ctrl_lft_value(ct.byref(v), ct.byref(lft_obj), ct.byref(lib.ar)) == 0
            Av, Bv, Cv, Dv, _ = ss_out(v)
            return [Cv @ np.linalg.solve(z * np.eye(Av.shape[0]) - Av, Bv) + Dv if Av.size else Dv for z in zz]

        Gz = [C @ np.linalg.solve(z * np.eye(3) - A, B) + D for z in zz]
        Lraw = [-Kv @ G for G in Gz]
        Sz = [np.linalg.inv(np.eye(m) - Lr) for Lr in Lraw]
        for sign in (1.0, -1.0):
            r = LFT()
            assert L.ctrl_lft_looptransfer(ct.byref(r), ct.byref(T), ct.c_ssize_t(m), locs, ct.c_double(sign),
                                           ct.c_ssize_t(0), none, ct.byref(lib.ar)) == 0
            check("getLoopTransfer", np.array(resp(r)), sign * np.array(Lraw), 1e-9, fails); nc += 1
        for comp in (0, 1):
            r = LFT()
            assert L.ctrl_lft_sensitivity(ct.byref(r), ct.byref(T), ct.c_ssize_t(m), locs, ct.c_int(comp),
                                          ct.c_ssize_t(0), none, ct.byref(lib.ar)) == 0
            want = [S - np.eye(m) if comp else S for S in Sz]
            check("getSensitivity" if comp == 0 else "getCompSensitivity", np.array(resp(r)), np.array(want),
                  1e-9, fails); nc += 1
            # the point is marked Open, the loop stays closed inside M
            opened = all(T.blk[xb].value[c + c * m] == 1.0 for c in range(m)) and \
                all(r.blk[xb].value[c + c * m] == 0.0 for c in range(m))
            if not opened:
                fails.append("getSensitivity: Open flags")
            nc += 1
        # getIOTransfer: external input r -> z at X (closed): (I + K G)^-1 K
        ins = (SIG * m)(*[SIG(0, 0, c) for c in range(m)])
        outs = (SIG * m)(*[SIG(2, xb, c) for c in range(m)])
        r = LFT()
        assert L.ctrl_lft_iotransfer(ct.byref(r), ct.byref(T), ct.c_ssize_t(m), ins, ct.c_ssize_t(m), outs,
                                     ct.c_ssize_t(0), none, ct.byref(lib.ar)) == 0
        want = [np.linalg.solve(np.eye(m) + Kv @ G, Kv) for G in Gz]
        check("getIOTransfer r->X", np.array(resp(r)), np.array(want), 1e-9, fails); nc += 1
        # ... with X opened: K
        r = LFT()
        assert L.ctrl_lft_iotransfer(ct.byref(r), ct.byref(T), ct.c_ssize_t(m), ins, ct.c_ssize_t(m), outs,
                                     ct.c_ssize_t(m), locs, ct.byref(lib.ar)) == 0
        check("getIOTransfer r->X open", np.array(resp(r)), np.array([Kv for _ in Gz]), 1e-9, fails); nc += 1
        # setBlockValue with a wrong size is refused
        r = LFT()
        bad = arr(m * m + 1)
        if L.ctrl_lft_set_value(ct.byref(r), ct.byref(T), ct.c_ssize_t(2), ct.c_ssize_t(m), ct.c_ssize_t(m + 1),
                                ptr(bad), ct.byref(lib.ar)) != -2:
            fails.append("setBlockValue wrong size not refused")
        nc += 1
    return nc


def check_disc(lib, rng, fails):
    """logm, d2c / d2d (zoh, tustin) and the matched method: round trips
    through c2d and closed forms (MATLAB agreement is checked by N4)"""
    import ref_check as R
    L = lib.L
    nc = 0
    # logm against SciPy (including near-defective and rotation-like blocks)
    for trial in range(30):
        n = 1 + trial % 6
        X = rng.standard_normal((n, n)) * (0.2 + trial % 4)
        if trial % 5 == 0 and n >= 2:
            X[0, 1] = 1e3                     # strongly non-normal
        A = sl.expm(X)
        Lm = arr(n * n)
        lib.reset()
        st = L.ctrl_logm(ptr(Lm), ct.c_ssize_t(n), ptr(np.asfortranarray(A)), ct.byref(lib.ar))
        nc += 1
        if st != 0:
            fails.append(f"logm st {st}")
            continue
        check("logm", Lm.reshape((n, n), order="F"), sl.logm(A).real, 1e-10, fails)

    def resp(A, B, C, D, Ts, ws=(0.3, 2.0, 7.0), E=None):
        n = A.shape[0]
        Ee = np.eye(n) if E is None else E
        pts = [1j * w if Ts == 0 else np.exp(1j * w * Ts) for w in ws]
        return np.array([D + C @ np.linalg.solve(z * Ee - A, B) for z in pts])

    def d2c(s, meth, w0=0.0):
        out = SS(); why = ct.c_int(0)
        st = L.ctrl_ss_d2c(ct.byref(out), ct.byref(s), ct.c_int(meth), ct.c_double(w0),
                           ct.byref(why), ct.byref(lib.ar))
        return st, why.value, out

    def c2d(s, Ts, meth, w0=0.0):
        out = SS()
        assert L.ctrl_ss_c2d(ct.byref(out), ct.byref(s), ct.c_double(Ts), ct.c_int(meth),
                             ct.c_double(w0), ct.byref(lib.ar)) == 0
        return out

    for trial in range(30):
        n = 2 + trial % 4; p = 1 + trial % 2; m = 1 + (trial // 2) % 2
        Ts = 0.1
        A, B, C, D = rss(rng, n, p, m, Ts)
        if trial % 3 == 0:
            # a negative real pole: MATLAB's augmentation (one extra state)
            Q = np.linalg.qr(rng.standard_normal((n, n)))[0]
            ev = np.abs(rng.uniform(0.2, 0.8, n)); ev[0] = -0.5
            A = Q @ np.diag(ev) @ Q.T
        nneg = int(np.sum((np.linalg.eigvals(A).real < 0) & (abs(np.linalg.eigvals(A).imag) < 1e-12)))
        lib.reset()
        s = lib.mk(A, B, C, D, Ts)
        # zoh: c2d(d2c(sys)) reproduces sys (the coupling of an appended
        # state changes the response by about its square, 1e-14)
        st, why, sc = d2c(s, 0)
        nc += 1
        if st != 0:
            fails.append(f"d2c zoh st {st} why {why}")
            continue
        if sc.nx != n + nneg:
            fails.append(f"d2c zoh order {sc.nx} != {n + nneg}")
        sd = c2d(sc, Ts, 0)
        Ad, Bd, Cd, Dd, _ = ss_out(sd)
        check("d2c zoh round trip", resp(Ad, Bd, Cd, Dd, Ts), resp(A, B, C, D, Ts), 1e-9, fails); nc += 1
        # tustin (with and without prewarping): exact inverse of c2d
        for w0 in (0.0, 3.0):
            st, why, sc = d2c(s, 3, w0)
            sd = c2d(sc, Ts, 3, w0)
            Ad, Bd, Cd, Dd, _ = ss_out(sd)
            check("d2c tustin round trip", resp(Ad, Bd, Cd, Dd, Ts), resp(A, B, C, D, Ts), 1e-11, fails)
            nc += 1
        # d2d: zoh with integer ratio = M^q; tustin = c2d(d2c)
        for Ts2, meth in ((0.3, 0), (0.05, 0), (0.05, 3), (0.25, 3)):
            out = SS(); why = ct.c_int(0)
            st = L.ctrl_ss_d2d(ct.byref(out), ct.byref(s), ct.c_double(Ts2), ct.c_int(meth), ct.c_double(0.0),
                               ct.byref(why), ct.byref(lib.ar))
            nc += 1
            if st != 0:
                fails.append(f"d2d st {st}")
                continue
            A2, B2, C2, D2, _ = ss_out(out)
            if meth == 0 and abs(Ts2 / Ts - round(Ts2 / Ts)) < 1e-9:
                q = int(round(Ts2 / Ts))
                Mp = np.linalg.matrix_power(np.block([[A, B], [np.zeros((m, n)), np.eye(m)]]), q)
                check("d2d zoh integer", np.hstack([A2, B2]), Mp[:n], 1e-12, fails)
            else:
                st, why, sc = d2c(s, meth)
                sw = c2d(sc, Ts2, meth)
                Aw, Bw, Cw, Dw, _ = ss_out(sw)
                check(f"d2d {meth}", resp(A2, B2, C2, D2, Ts2), resp(Aw, Bw, Cw, Dw, Ts2), 1e-9, fails)
    # descriptor Tustin keeps E
    for trial in range(6):
        A, B, C, D = rss(rng, 3, 1, 1, 0.1)
        E = np.eye(3) + 0.3 * rng.standard_normal((3, 3))
        lib.reset()
        s = lib.mk(E @ A, E @ B, C, D, 0.1, E)
        st, why, sc = d2c(s, 3)
        Ac, Bc, Cc, Dc, Ec = ss_out(sc)
        nc += 1
        if Ec is None:
            fails.append("d2c tustin dropped E")
            continue
        Aw, Bw, Cw, Dw = A, B, C, D
        cc = 2 / 0.1
        ws = (0.3, 2.0, 7.0)
        Hc = [Dc + Cc @ np.linalg.solve(1j * w * Ec - Ac, Bc) for w in ws]
        Hw = [Dw + Cw @ np.linalg.solve(((cc + 1j * w) / (cc - 1j * w)) * np.eye(3) - Aw, Bw) for w in ws]
        check("d2c tustin dss", np.array(Hc), np.array(Hw), 1e-11, fails)
    # zoh errors: pole at z = 0
    lib.reset()
    s = lib.mk(np.array([[0.0]]), np.array([[1.0]]), np.array([[1.0]]), np.array([[0.0]]), 0.1)
    st, why, _ = d2c(s, 0)
    nc += 1
    if st != -1 or why != 1:
        fails.append(f"d2c pole at 0: st {st} why {why}")

    # matched: c2d then d2c gives the model back (no zeros added when
    # np - nz <= 1); errors for MIMO, roots at z = 0, odd negative roots
    def mkz(z, pz, k, Ts):
        Z = np.empty((1, 1), dtype=object); P = np.empty((1, 1), dtype=object)
        Z[0, 0] = np.array(z, complex); P[0, 0] = np.array(pz, complex)
        return R.Lib.mk_zpk(lib, Z, P, np.array([[k]]), Ts)
    for trial in range(12):
        npl = 1 + trial % 4
        nz = npl - (trial % 2)
        z = list(-np.abs(rng.standard_normal(nz)) - 0.3)
        pz = list(-np.abs(rng.standard_normal(npl)) - 0.2)
        if npl >= 2 and trial % 3 == 0:
            pz[0] = complex(-0.4, 2.0); pz[1] = complex(-0.4, -2.0)
        if trial % 4 == 1:
            pz.append(0.0)                     # integrator: gain at s0 = 1e-3/Ts
        k = rng.standard_normal()
        lib.reset()
        h = mkz(z, pz, k, 0.0)
        hd = R.ZPK(); why = ct.c_int(0)
        st = L.ctrl_zpk_c2d_matched(ct.byref(hd), ct.byref(h), ct.c_double(0.1), ct.byref(why), ct.byref(lib.ar))
        nc += 1
        if st != 0:
            fails.append(f"c2d matched st {st}")
            continue
        Zd, Pd, Kd = R.get_zpk(hd)
        check("c2d matched poles", np.sort_complex(Pd[0, 0]), np.sort_complex(np.exp(np.array(pz, complex) * 0.1)),
              1e-14, fails)
        s0 = 1e-3 / 0.1 if trial % 4 == 1 else 0.0
        Hc = k * np.prod(s0 - np.array(z, complex)) / np.prod(s0 - np.array(pz, complex))
        zq = np.exp(s0 * 0.1)
        Hd = Kd[0, 0] * np.prod(zq - Zd[0, 0]) / np.prod(zq - Pd[0, 0])
        check("c2d matched gain", np.array([Hd]), np.array([Hc]), 1e-12, fails); nc += 1
        if trial % 4 == 1:
            continue                           # zeros at z = -1 added: no round trip
        hc = R.ZPK()
        st = L.ctrl_zpk_d2c_matched(ct.byref(hc), ct.byref(hd), ct.byref(why), ct.byref(lib.ar))
        nc += 1
        if st != 0:
            fails.append(f"d2c matched st {st} why {why.value}")
            continue
        Zc, Pc, Kc = R.get_zpk(hc)
        check("matched round trip k", np.array([Kc[0, 0]]), np.array([k]), 1e-10, fails)
        check("matched round trip p", np.sort_complex(Pc[0, 0]), np.sort_complex(np.array(pz, complex)), 1e-10, fails)
    for z, pz, want in (([], [-0.5], 4), ([-0.3], [0.5], 5), ([0.2], [0.0], 3), ([0.2], [-0.5, -0.5], 0)):
        lib.reset()
        h = mkz(z, pz, 1.0, 0.1)
        hc = R.ZPK(); why = ct.c_int(0)
        st = L.ctrl_zpk_d2c_matched(ct.byref(hc), ct.byref(h), ct.byref(why), ct.byref(lib.ar))
        nc += 1
        if why.value != want or (want == 0) != (st == 0):
            fails.append(f"d2c matched reason {why.value} (st {st}) != {want}")
        if want == 0 and st == 0:
            Zc, Pc, Kc = R.get_zpk(hc)
            check("d2c matched pair", np.sort_complex(Pc[0, 0]),
                  np.sort_complex(np.array([complex(np.log(0.5), -np.pi), complex(np.log(0.5), np.pi)]) / 0.1),
                  1e-14, fails)
    # zpk Tustin d2c against the ss route
    for trial in range(10):
        nz = trial % 3; npl = nz + trial % 2 + 1
        z = list(rng.uniform(-0.9, 0.9, nz)); pz = list(rng.uniform(-0.9, 0.9, npl))
        k = rng.standard_normal()
        lib.reset()
        h = mkz(z, pz, k, 0.1)
        hc = R.ZPK()
        assert L.ctrl_zpk_d2c_tustin(ct.byref(hc), ct.byref(h), ct.c_double(0.0), ct.byref(lib.ar)) == 0
        Zc, Pc, Kc = R.get_zpk(hc)
        for w in (0.3, 2.0, 11.0):
            sq = 1j * w
            zq = (20 + sq) / (20 - sq)
            Hd = k * np.prod(zq - np.array(z, complex)) / np.prod(zq - np.array(pz, complex))
            Hc = Kc[0, 0] * np.prod(sq - Zc[0, 0]) / np.prod(sq - Pc[0, 0])
            nc += 1
            if abs(Hd - Hc) > 1e-10 * max(1, abs(Hd)):
                fails.append(f"zpk d2c tustin {Hc} vs {Hd}")
    return nc


class Margins(ct.Structure):
    _fields_ = [("ngm", ct.c_ssize_t), ("npm", ct.c_ssize_t), ("ndm", ct.c_ssize_t)] + \
               [(f, ct.POINTER(ct.c_double)) for f in ("gm", "wgm", "pm", "wpm", "dm", "wdm")] + \
               [("stable", ct.c_int)]


def check_gaincross_all(lib, rng, fails):
    """getGainCrossover(sys, g, 'all') (ctrl_ss_gaincross_all): the crossings
    of every singular value against a dense scan of each sorted sigma_k
    refined by bisection; the k = 1 entries are getGainCrossover's own"""
    from scipy.optimize import brentq
    L = lib.L
    nc_ = 0

    def H(A, B, C, D, Ts, w, E=None):
        n = A.shape[0]
        Ee = np.eye(n) if E is None else E
        z = 1j * w if Ts == 0 else np.exp(1j * w * Ts)
        return D + C @ np.linalg.solve(z * Ee - A, B)

    def run(s, g, cap):
        wc = (ct.c_double * cap)(); ks = (ct.c_ssize_t * cap)(); n = ct.c_ssize_t(0)
        assert L.ctrl_ss_gaincross_all(wc, ks, ct.byref(n), ct.byref(s), ct.c_double(g),
                                       ct.byref(lib.ar)) == 0
        w1 = (ct.c_double * cap)(); n1 = ct.c_ssize_t(0)
        assert L.ctrl_ss_gaincross(w1, ct.byref(n1), ct.byref(s), ct.c_double(g), ct.byref(lib.ar)) == 0
        return np.array(wc[:n.value]), np.array(ks[:n.value]), np.array(w1[:n1.value])

    def scan_all(sv, ns, g, lo, hi, npts=20000):
        w = np.logspace(np.log10(lo), np.log10(hi), npts)
        V = np.array([sv(x) for x in w]) - g
        out = []
        for k in range(ns):
            f = lambda x, k=k: sv(x)[k] - g
            for i in np.where(np.sign(V[:-1, k]) * np.sign(V[1:, k]) < 0)[0]:
                out.append((brentq(f, w[i], w[i + 1], xtol=1e-15, rtol=1e-15), k + 1))
        out.sort()
        return out

    for trial in range(48):
        Ts = 0.0 if trial % 2 == 0 else 0.1
        n = 3 + trial % 5
        p, m = [(2, 2), (3, 2), (2, 3), (3, 3), (1, 1), (4, 2)][trial % 6]
        A, B, C, D = rss(rng, n, p, m, Ts)
        E = None
        if trial % 7 == 3:
            E = np.eye(n) + 0.2 * rng.standard_normal((n, n))
            A, B = E @ A, E @ B
        lib.reset()
        s = lib.mk(A, B, C, D, Ts, E)
        hi = np.pi / Ts * (1 - 1e-12) if Ts else 1e5
        ns = min(p, m)
        sv = lambda w: np.linalg.svd(H(A, B, C, D, Ts, w, E), compute_uv=False)
        grid = np.array([sv(w) for w in np.logspace(-2, np.log10(hi), 40)])
        g = float(np.median(grid))
        want = scan_all(sv, ns, g, 1e-4, hi)
        wc, ks, w1 = run(s, g, 2 * n + p + m + 1)
        nc_ += 1
        if len(wc) != len(want):
            fails.append(f"gaincross all count {len(wc)} != {len(want)} (trial {trial})")
            continue
        for (a_, k_), (b_, kb) in zip(zip(wc, ks), want):
            if k_ != kb:
                fails.append(f"gaincross all index {k_} != {kb} at w {b_} (trial {trial})")
            elif abs(a_ - b_) > 1e-9 * max(1.0, b_) and abs(sv(a_)[k_ - 1] - g) > 1e-13 * g:
                fails.append(f"gaincross all {a_} vs {b_} (residual {sv(a_)[k_ - 1] - g:.1e})")
        if len(wc[ks == 1]) != len(w1) or \
                np.max(np.abs(wc[ks == 1] - w1) / np.maximum(1.0, w1), initial=0.0) > 1e-12:
            fails.append(f"gaincross all: sigma_max entries differ from getGainCrossover (trial {trial})")

    # equal singular values: G = diag(h, h) lists each crossing for k = 1 and 2;
    # a tangential touch of sigma_max (g = the peak gain) is listed once
    A = np.array([[-0.2, 1.0], [-1.0, -0.2]]); B = np.array([[0.0], [1.0]]); C = np.array([[1.0, 0.0]])
    Z = np.zeros((2, 2))
    A2 = np.block([[A, Z], [Z, A]]); B2 = np.block([[B, np.zeros((2, 1))], [np.zeros((2, 1)), B]])
    C2 = np.block([[C, np.zeros((1, 2))], [np.zeros((1, 2)), C]])
    D2 = np.zeros((2, 2))
    h = lambda w: abs((C @ np.linalg.solve(1j * w * np.eye(2) - A, B))[0, 0])
    lib.reset()
    s = lib.mk(A2, B2, C2, D2)
    wpk = brentq(lambda w: (h(w * (1 + 1e-7)) - h(w * (1 - 1e-7))), 0.5, 1.2)
    g = 0.5 * (h(0.0) + h(wpk))
    want = scan_all(lambda w: np.array([h(w), h(w)]), 1, g, 1e-3, 1e3)
    wc, ks, w1 = run(s, g, 16)
    nc_ += 2
    # getGainCrossover lists each frequency once per tied singular value (MATLAB)
    check("gaincross diag(h,h) default", w1, [w_ for w_, _ in want for _k in (1, 2)], 1e-9, fails)
    if len(w1) != 2 * len(want):
        fails.append(f"gaincross diag(h,h) default: {len(w1)} entries != {2 * len(want)}")
    exp_k = [k for w_, _ in want for k in (1, 2)]
    if list(ks) != exp_k:
        fails.append(f"gaincross all diag(h,h): indices {list(ks)} != {exp_k}")
    else:
        check("gaincross all diag(h,h)", wc, [w_ for w_, _ in want for _k in (1, 2)], 1e-9, fails)
    lib.reset()
    s = lib.mk(A, B, C, np.zeros((1, 1)))
    gp = h(wpk)
    wc, ks, w1 = run(s, gp, 8)
    nc_ += 1
    if len(wc) != 1 or ks[0] != 1 or abs(wc[0] - wpk) > 1e-6 * wpk:
        fails.append(f"gaincross all tangential: {list(wc)} {list(ks)} vs {wpk}")
    return nc_


def check_margin(lib, rng, fails):
    """getGainCrossover, bandwidth, allmargin against dense scans refined by
    bisection (independent of the pencil formulations)"""
    from scipy.optimize import brentq
    L = lib.L
    nc_ = 0

    def H(A, B, C, D, Ts, w, E=None):
        n = A.shape[0]
        Ee = np.eye(n) if E is None else E
        z = 1j * w if Ts == 0 else np.exp(1j * w * Ts)
        return D + C @ np.linalg.solve(z * Ee - A, B)

    def scan_roots(f, lo, hi, npts=6000):
        w = np.logspace(np.log10(lo), np.log10(hi), npts)
        v = np.array([f(x) for x in w])
        out = []
        for i in np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]:
            out.append(brentq(f, w[i], w[i + 1], xtol=1e-15, rtol=1e-15))
        return np.array(out)

    def gaincross(s, g):
        wc = (ct.c_double * 256)(); n = ct.c_ssize_t(0)
        assert L.ctrl_ss_gaincross(wc, ct.byref(n), ct.byref(s), ct.c_double(g), ct.byref(lib.ar)) == 0
        return np.array(wc[:n.value])

    for trial in range(40):
        Ts = 0.0 if trial % 2 == 0 else 0.1
        n = 2 + trial % 5
        p = m = 1 + (trial // 10) % 2
        A, B, C, D = rss(rng, n, p, m, Ts)
        E = None
        if trial % 7 == 3:
            E = np.eye(n) + 0.2 * rng.standard_normal((n, n))
            A, B = E @ A, E @ B
        lib.reset()
        s = lib.mk(A, B, C, D, Ts, E)
        hi = np.pi / Ts * (1 - 1e-12) if Ts else 1e4
        smax = lambda w: np.linalg.svd(H(A, B, C, D, Ts, w, E), compute_uv=False)[0]
        g = float(np.median([smax(w) for w in np.logspace(-2, np.log10(hi), 40)]))
        want = scan_roots(lambda w: smax(w) - g, 1e-3, hi)
        got = gaincross(s, g)
        nc_ += 1
        if len(got) != len(want):
            fails.append(f"gaincross count {len(got)} != {len(want)} (trial {trial})")
            continue
        # flat crossings (the gain tends to |D|) are ill-conditioned: accept
        # a rounding-level residual where the frequencies differ
        for a_, b_ in zip(got, want):
            if abs(a_ - b_) > 1e-9 * max(1.0, b_) and abs(smax(a_) - g) > 1e-13 * g:
                fails.append(f"gaincross {a_} vs {b_} (residual {smax(a_) - g:.1e})")
        if p == 1:
            # bandwidth: first crossing of dc * 10^(-3/20)
            dc = abs(H(A, B, C, D, Ts, 0.0, E)[0, 0])
            fb = ct.c_double(0)
            assert L.ctrl_ss_bandwidth(ct.byref(fb), ct.byref(s), ct.c_double(-3.0), ct.byref(lib.ar)) == 0
            w3 = scan_roots(lambda w: abs(H(A, B, C, D, Ts, w, E)[0, 0]) - dc * 10 ** (-3 / 20), 1e-4, hi)
            nc_ += 1
            if len(w3) == 0:
                if fb.value != np.inf:
                    fails.append(f"bandwidth {fb.value} != Inf")
            else:
                check("bandwidth", [fb.value], [w3[0]], 1e-9, fails)

    # allmargin of SISO loops: gain margins at the phase crossings, phase
    # and delay margins at the gain crossovers
    for trial in range(40):
        Ts = 0.0 if trial % 2 == 0 else 0.1
        n = 2 + trial % 4
        A, B, C, D = rss(rng, n, 1, 1, Ts)
        D = D * (0.3 if trial % 3 else 0.0)
        C = C * (2.0 + 3.0 * rng.random())
        lib.reset()
        s = lib.mk(A, B, C, D, Ts)
        mg = Margins()
        assert L.ctrl_ss_allmargin(ct.byref(mg), ct.byref(s), ct.c_ssize_t(0), ct.byref(lib.ar)) == 0
        hi = np.pi / Ts * (1 - 1e-12) if Ts else 1e4
        h = lambda w: H(A, B, C, D, Ts, w)[0, 0]
        wp = [w for w in scan_roots(lambda w: h(w).imag, 1e-4, hi) if h(w).real < 0]
        wg = scan_roots(lambda w: abs(h(w)) - 1.0, 1e-4, hi)
        gm = [(mg.wgm[i], mg.gm[i]) for i in range(mg.ngm) if 0 < mg.wgm[i] < (np.pi / Ts if Ts else np.inf) * (1 - 1e-9)]
        nc_ += 1
        if len(gm) != len(wp):
            fails.append(f"allmargin GM count {len(gm)} != {len(wp)} (trial {trial})")
        else:
            check("allmargin GM freq", [x[0] for x in gm], wp, 1e-9, fails)
            check("allmargin GM", [x[1] for x in gm], [1 / abs(h(w)) for w in wp], 1e-9, fails)
        if mg.npm != len(wg):
            fails.append(f"allmargin PM count {mg.npm} != {len(wg)} (trial {trial})")
        else:
            pm = [(np.degrees(np.angle(h(w))) + 360) % 360 - 180 for w in wg]
            check("allmargin PM", [mg.pm[i] for i in range(mg.npm)], pm, 1e-9, fails)
            dm = [np.radians(x if x >= 0 else x + 360) / w / (Ts if Ts else 1) for x, w in zip(pm, wg)]
            check("allmargin DM", [mg.dm[i] for i in range(len(dm))], dm, 1e-9, fails)
        # limits: H(0) < 0 gives a margin at w = 0, H(-1) < 0 one at Nyquist
        h0 = (D + C @ np.linalg.solve((np.eye(n) if Ts else 0 * np.eye(n)) - A, B))[0, 0]
        has0 = any(mg.wgm[i] == 0.0 for i in range(mg.ngm))
        if has0 != (h0 < 0):
            fails.append(f"allmargin w=0 entry {has0} for H(0) = {h0}")
        Acl = A - B @ C / (1 + D[0, 0])
        ev = np.linalg.eigvals(Acl)
        st = bool(np.all(abs(ev) < 1)) if Ts else bool(np.all(ev.real < 0))
        if bool(mg.stable) != st:
            fails.append("allmargin Stable")
    # integrators: k poles at s = 0 -> phase limit -90 k
    for k, want in ((1, False), (2, True), (3, False)):
        A = np.diag([0.0] * k + [-1.0]) + np.diag([1.0] * k, 1)
        B = np.zeros((k + 1, 1)); B[-1, 0] = 1.0
        C = np.zeros((1, k + 1)); C[0, 0] = 1.0
        lib.reset()
        s = lib.mk(A, B, C, np.zeros((1, 1)), 0.0)
        mg = Margins()
        assert L.ctrl_ss_allmargin(ct.byref(mg), ct.byref(s), ct.c_ssize_t(0), ct.byref(lib.ar)) == 0
        nc_ += 1
        got = mg.ngm > 0 and mg.wgm[0] == 0.0 and mg.gm[0] == 0.0
        if got != want:
            fails.append(f"allmargin integrators k={k}: w=0 entry {got}")
    return nc_

class StepInfo(ct.Structure):
    _fields_ = [(n, ct.c_double) for n in ("rise", "settle", "smin", "smax", "overshoot",
                                            "undershoot", "peak", "tpeak", "trans")]


def stepinfo_ref(y, t, yf, st, rt, disc):
    """stepinfo(y, t, yfinal) as measured from MATLAB (round-5 data)"""
    nan = float("nan")
    ip = int(np.argmax(np.abs(y)))
    r = y / yf
    out = dict(peak=abs(y[ip]), tpeak=t[ip], overshoot=100 * max(0.0, r.max() - 1),
               undershoot=-100 * min(0.0, r.min()))
    e = np.abs(y - yf); tol = st * e.max()
    k = np.nonzero(e > tol)[0]
    if len(k) == 0:
        out["settle"] = t[0]
    elif k[-1] == len(y) - 1:
        out["settle"] = nan
    elif disc:
        out["settle"] = t[k[-1] + 1]
    else:
        k = k[-1]
        out["settle"] = t[k] + (e[k] - tol) / (e[k] - e[k + 1]) * (t[k + 1] - t[k])
    dy = yf - y[0]; z = (y - y[0]) * np.sign(dy)

    def cross(lv):
        i = int(np.nonzero(z >= lv * abs(dy))[0][0])
        if i == 0 or disc:
            return t[i], i
        return t[i - 1] + (lv * abs(dy) - z[i - 1]) / (z[i] - z[i - 1]) * (t[i] - t[i - 1]), i
    t1, _ = cross(rt[0]); t2, i2 = cross(rt[1])
    out.update(rise=t2 - t1, smin=y[i2:].min(), smax=y[i2:].max())
    return out


def stepinfo_ref_v(y, t, yf, yi, st, rt, disc, mode):
    """stepinfo(y, t, yfinal, yinit) with MATLAB's documented definitions:
    mode 0 before R2021b (stepinfo_ref), mode 1 from R2021b (rise from
    yinit, SettlingTime band ST |yf - yinit|, TransientTime band ST
    max|y - yf|, peak of |y - yinit|, overshoot of (y - yi)/(yf - yi))"""
    nan = float("nan")
    out = stepinfo_ref(y, t, yf, st, rt, disc)
    out["trans"] = out["settle"]
    if mode == 0:
        return out
    ip = int(np.argmax(np.abs(y - yi)))
    r = (y - yi) / (yf - yi)
    out.update(peak=abs(y[ip] - yi), tpeak=t[ip], overshoot=100 * max(0.0, r.max() - 1),
               undershoot=-100 * min(0.0, r.min()))
    if True:
        e = np.abs(y - yf); tol = st * abs(yf - yi)
        k = np.nonzero(e > tol)[0]
        if len(k) == 0:
            out["settle"] = t[0]
        elif k[-1] == len(y) - 1:
            out["settle"] = nan
        elif disc:
            out["settle"] = t[k[-1] + 1]
        else:
            k = k[-1]
            out["settle"] = t[k] + (e[k] - tol) / (e[k] - e[k + 1]) * (t[k + 1] - t[k])
    dy = yf - yi; z = (y - yi) * np.sign(dy)

    def cross(lv):
        i = int(np.nonzero(z >= lv * abs(dy))[0][0])
        if i == 0 or disc:
            return t[i], i
        return t[i - 1] + (lv * abs(dy) - z[i - 1]) / (z[i] - z[i - 1]) * (t[i] - t[i - 1]), i
    t1, _ = cross(rt[0]); t2, i2 = cross(rt[1])
    out.update(rise=t2 - t1, smin=y[i2:].min(), smax=y[i2:].max())
    return out


def check_stepinfo_v(lib, rng, fails):
    """stepinfo(y, t, yfinal, yinit) with the R2021b definitions (and the
    earlier ones through the same entry point) against stepinfo_ref_v"""
    L = lib.L
    nc_ = 0
    names = ("rise", "settle", "trans", "smin", "smax", "overshoot", "undershoot", "peak", "tpeak")
    for trial in range(60):
        ns = 200
        t = np.linspace(0, 10, ns)
        w = rng.uniform(0.5, 3); z = rng.uniform(0.1, 0.9)
        yi = rng.uniform(-1, 1) if trial % 3 else 0.0
        yf = yi + rng.uniform(0.5, 2) * (1 if trial % 2 else -1)
        y = yf + (yi - yf) * np.exp(-z * w * t) * np.cos(w * np.sqrt(1 - z * z) * t)
        y[0] += rng.uniform(-0.3, 0.3) * (trial % 4 == 1)
        st_ = 0.02 if trial % 5 else 0.05
        rt_ = (0.1, 0.9) if trial % 7 else (0.05, 0.95)
        disc = trial % 6 == 5
        for mode in (0, 1):
            si = StepInfo()
            L.ctrl_stepinfo_data_v(ct.byref(si), ptr(np.asfortranarray(y)), ptr(np.asfortranarray(t)),
                                   ct.c_ssize_t(ns), ct.c_double(yf), ct.c_double(yi), ct.c_double(st_),
                                   (ct.c_double * 2)(*rt_), ct.c_int(disc), ct.c_int(mode))
            ref = stepinfo_ref_v(y, t, yf, yi, st_, rt_, disc, mode)
            for f in names:
                a, b = getattr(si, f), ref[f]
                if not (a == b or abs(a - b) <= 1e-12 * max(1, abs(b)) or (np.isnan(a) and np.isnan(b))):
                    fails.append(f"stepinfo_data_v mode {mode} {f} trial {trial}: {a} vs {b}")
            nc_ += 1
    # yfinal == yinit, the response away from it at the end: SettlingTime NaN
    y = np.sin(np.linspace(0, 3, 50)); t = np.linspace(0, 3, 50)
    si = StepInfo()
    L.ctrl_stepinfo_data_v(ct.byref(si), ptr(np.asfortranarray(y)), ptr(np.asfortranarray(t)),
                           ct.c_ssize_t(50), ct.c_double(0.0), ct.c_double(0.0), ct.c_double(0.02),
                           (ct.c_double * 2)(0.1, 0.9), ct.c_int(0), ct.c_int(1))
    if not np.isnan(si.settle):
        fails.append(f"stepinfo_data_v yf == yinit: settle {si.settle}")
    return nc_ + 1


def check_time(lib, rng, fails):
    """step response against expm / the recursion, the Tfinal grid rule,
    stepinfo against an independent implementation of the measured rules"""
    import scipy.linalg as sl
    L = lib.L
    nc_ = 0
    for trial in range(30):
        Ts = 0.0 if trial % 2 == 0 else 0.2
        n = 1 + trial % 5
        p, m = 1 + trial % 2, 1 + (trial // 2) % 2
        A, B, C, D = rss(rng, n, p, m, Ts)
        E = None
        if trial % 6 == 4:
            E = np.eye(n) + 0.2 * rng.standard_normal((n, n))
        lib.reset()
        s = lib.mk(E @ A if E is not None else A, E @ B if E is not None else B, C, D, Ts, E)
        dt, nt = (0.05 if Ts == 0 else Ts), 60
        y = arr(nt * p * m); x = arr(nt * n * m)
        st = L.ctrl_ss_step(ptr(y), ptr(x), ct.byref(s), ct.c_double(dt), ct.c_ssize_t(nt), ct.byref(lib.ar))
        Y = y.reshape((nt, p, m), order="F"); X = x.reshape((nt, n, m), order="F")
        Yw = np.zeros_like(Y); Xw = np.zeros_like(X)
        for k in range(nt):
            if Ts == 0:
                tk = k * dt
                # x(t) = int_0^t e^{A tau} B dtau via the augmented exponential
                M = np.zeros((n + m, n + m)); M[:n, :n] = A; M[:n, n:] = np.eye(n) @ B
                Xw[k] = sl.expm(M * tk)[:n, n:]
            else:
                Xw[k] = sum(np.linalg.matrix_power(A, i) @ B for i in range(k)) if k else 0 * B
            Yw[k] = C @ Xw[k] + D
        ok = st == 0
        ok &= check(f"step y Ts={Ts}", Y, Yw, 1e-10, fails)
        ok &= check(f"step x Ts={Ts}", X, Xw, 1e-10, fails)
        nc_ += 2
        # Tfinal grid (continuous): dt = Tf/round(Tf/min(Tf/100, ln(100)/(50 max|Re p|)))
        dtg, ntg, ni = ct.c_double(), ct.c_ssize_t(), ct.c_ssize_t()
        Tf = 3.0
        assert L.ctrl_ss_stepgrid(ct.byref(dtg), ct.byref(ntg), ct.byref(ni), ct.byref(s),
                                  ct.c_double(Tf), ct.byref(lib.ar)) == 0
        if Ts == 0:
            lam, V = np.linalg.eig(A); W = np.linalg.inv(V)
            # residue per channel (i, j); significant in some channel
            R = np.abs(C @ V)[:, :, None] * np.abs(W @ B)[None, :, :] / np.abs(lam)[None, :, None]
            issig = (R >= 0.1 * R.max(axis=1, keepdims=True)).any(axis=(0, 2))
            sig = np.abs(lam.real)[issig].max()
            d0 = min(Tf / 100, np.log(100) / (50 * sig)); k = round(Tf / d0)
            want = (Tf / k, k + 1)
        else:
            want = (Ts, int(np.floor(Tf / Ts + 1e-9)) + 1)
        if abs(dtg.value - want[0]) > 1e-12 or ntg.value != want[1]:
            fails.append(f"stepgrid Tf Ts={Ts}: {dtg.value} {ntg.value} vs {want}")
        nc_ += 1
        # stepinfo of the system on MATLAB's grid: same rules on the C grid
        si = (StepInfo * (p * m))()
        rt = (ct.c_double * 2)(0.1, 0.9)
        assert L.ctrl_ss_stepinfo_grid(si, ct.byref(s), ct.c_double(0.02), rt, ct.byref(lib.ar)) == 0
        assert L.ctrl_ss_stepgrid(ct.byref(dtg), ct.byref(ntg), ct.byref(ni), ct.byref(s),
                                  ct.c_double(0.0), ct.byref(lib.ar)) == 0
        N = ni.value
        y = arr(N * p * m)
        assert L.ctrl_ss_step(ptr(y), None, ct.byref(s), ct.c_double(dtg.value), ct.c_ssize_t(N), ct.byref(lib.ar)) == 0
        Y = y.reshape((N, p, m), order="F")
        tt = np.arange(N) * dtg.value
        yf = (D - C @ np.linalg.solve(A, B)) if Ts == 0 else (D + C @ np.linalg.solve(np.eye(n) - A, B))
        for j in range(m):
            for i in range(p):
                ref = stepinfo_ref(Y[:, i, j], tt, yf[i, j], 0.02, (0.1, 0.9), Ts != 0)
                got = si[i + p * j]
                for f in ref:
                    a, b = getattr(got, f), ref[f]
                    if not ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= 1e-9 * max(1, abs(b))):
                        fails.append(f"stepinfo {f} trial {trial}: {a} vs {b}")
                nc_ += 1
    # data form, with options
    for trial in range(20):
        t = np.linspace(0, 8, 400 + trial)
        z, wn = 0.1 + 0.08 * trial, 1 + 0.2 * trial
        wd = wn * np.sqrt(max(1 - z * z, 1e-9))
        y = 1.3 * (1 - np.exp(-z * wn * t) * (np.cos(wd * t) + z * wn / wd * np.sin(wd * t)))
        y = y + 0.2 * (trial % 3)
        yf = 1.3 + 0.2 * (trial % 3)
        st_, rt_ = (0.02, (0.1, 0.9)) if trial % 2 else (0.05, (0.05, 0.95))
        si = StepInfo()
        L.ctrl_stepinfo_data(ct.byref(si), ptr(np.asfortranarray(y)), ptr(np.asfortranarray(t)),
                             ct.c_ssize_t(len(t)), ct.c_double(yf), ct.c_double(st_),
                             (ct.c_double * 2)(*rt_), ct.c_int(0))
        ref = stepinfo_ref(y, t, yf, st_, rt_, False)
        for f in ref:
            a, b = getattr(si, f), ref[f]
            if not ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= 1e-9 * max(1, abs(b))):
                fails.append(f"stepinfo_data {f} trial {trial}: {a} vs {b}")
        nc_ += 1
    return nc_


def check_step_cfg(lib, rng, fails):
    """step with a response configuration (bias U, amplitudes dU, delay Td,
    x(0)) against closed-form piecewise-constant solutions: the augmented
    exponential from t = 0 and from Td (continuous), the recursion
    (discrete); default x(0) the (minimum-norm) steady state for U"""
    L = lib.L
    nc_ = 0
    for trial in range(36):
        Ts = 0.0 if trial % 3 else 0.25
        n = 1 + trial % 4
        p, m = 1 + trial % 2, 1 + (trial // 2) % 2
        A, B, C, D = rss(rng, n, p, m, Ts)
        if trial % 9 == 4 and Ts == 0:
            A[:, 0] = 0.0                      # singular A: min-norm steady state
        E = None
        if trial % 7 == 5:
            E = np.eye(n) + 0.2 * rng.standard_normal((n, n))
        U = rng.standard_normal(m) if trial % 4 else np.zeros(m)
        dU = rng.standard_normal(m) if trial % 5 else np.ones(m)
        dt = 0.05 if Ts == 0 else Ts
        nt = 50
        Td = [0.0, 0.3, 0.37, 0.5 * dt, 1.0][trial % 5]
        if Ts:
            Td = [0.0, 0.5, 0.6, 1.0, 0.1][trial % 5]
        given = trial % 6 == 1
        x0 = rng.standard_normal(n) if given else None
        lib.reset()
        s = lib.mk(E @ A if E is not None else A, E @ B if E is not None else B, C, D, Ts, E)
        y = arr(nt * p * m); x = arr(nt * n * m)
        Up = np.asfortranarray(U); dUp = np.asfortranarray(dU)
        x0p = np.asfortranarray(x0) if given else None
        st = L.ctrl_ss_step_cfg(ptr(y), ptr(x), ct.byref(s), ct.c_double(dt), ct.c_ssize_t(nt),
                                ptr(Up), ptr(dUp), ct.c_double(Td),
                                ptr(x0p) if given else None, ct.byref(lib.ar))
        if st != 0:
            fails.append(f"step_cfg trial {trial}: status {st}")
            continue
        Y = y.reshape((nt, p, m), order="F"); X = x.reshape((nt, n, m), order="F")
        if given:
            xs = x0
        elif not U.any():
            xs = np.zeros(n)
        elif Ts == 0:
            xs = np.linalg.lstsq(A, -B @ U, rcond=None)[0]
        else:
            xs = np.linalg.solve(np.eye(n) - A, B @ U)
        Yw = np.zeros_like(Y); Xw = np.zeros_like(X)

        def flow(xa, u, h):
            M = np.zeros((n + 1, n + 1)); M[:n, :n] = A; M[:n, n] = B @ u
            F = sl.expm(M * h)
            return F[:n, :n] @ xa + F[:n, n]
        ksw = int(np.ceil(Td / dt - 1e-9))
        for j in range(m):
            u1 = U.copy(); u1[j] += dU[j]
            xk = xs.copy()
            xTd = flow(xs, U, Td) if Ts == 0 else None
            for k in range(nt):
                tk = k * dt
                if Ts == 0:
                    xk = flow(xs, U, tk) if tk < Td - 1e-12 else flow(xTd, u1, tk - Td)
                uk = u1 if k >= ksw else U
                Xw[k, :, j] = xk; Yw[k, :, j] = C @ xk + D @ uk
                if Ts:
                    xk = A @ xk + B @ uk
        check(f"step_cfg y trial {trial}", Y, Yw, 1e-9, fails)
        check(f"step_cfg x trial {trial}", X, Xw, 1e-9, fails)
        nc_ += 2
        # the default configuration is plain step
        if trial % 8 == 0:
            y2 = arr(nt * p * m)
            L.ctrl_ss_step(ptr(y2), None, ct.byref(s), ct.c_double(dt), ct.c_ssize_t(nt), ct.byref(lib.ar))
            y3 = arr(nt * p * m)
            L.ctrl_ss_step_cfg(ptr(y3), None, ct.byref(s), ct.c_double(dt), ct.c_ssize_t(nt),
                               None, None, ct.c_double(0.0), None, ct.byref(lib.ar))
            check(f"step_cfg default trial {trial}", y3, y2, 1e-12, fails)
            nc_ += 1
    return nc_


def modal_sys(rng, units, Ts=0.0):
    """real model with the given modes (real r, or complex (re, im)) in a
    random well-conditioned basis"""
    blocks = []
    for u in units:
        if isinstance(u, tuple):
            a, b = u
            blocks.append(np.array([[a, b], [-b, a]]))
        else:
            blocks.append(np.array([[u]]))
    import scipy.linalg as sl
    Am = sl.block_diag(*blocks)
    n = Am.shape[0]
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    T = Q @ np.diag(10 ** rng.uniform(-0.5, 0.5, n))
    return T @ Am @ np.linalg.inv(T)


def si_exact_cont(A, B, C, D, i, j, st=0.02, rt=(0.1, 0.9), mode=0):
    """exact stepinfo of channel (i, j) of a stable continuous model from the
    closed form y(t) = yf + sum c_k exp(lambda_k t): extrema at the roots of
    y', crossings and the settling exit refined by brentq; the limit t -> Inf
    counts (SettlingMin/Max include yf; Peak |yf| at Inf when no point
    exceeds it). Returns the values and the channel scale."""
    from scipy.optimize import brentq
    lam, V = np.linalg.eig(A); W = np.linalg.inv(V)
    c = (C[i] @ V) * (W @ B[:, j]) / lam
    yf = D[i, j] - np.sum(c).real
    S = max(np.abs(c).max(), abs(yf - D[i, j]))
    if S == 0:   # constant response: as MATLAB's samples of it
        return dict(rise=0.0, settle=0.0, smin=yf, smax=yf, overshoot=0.0, undershoot=0.0,
                    peak=abs(yf), tpeak=0.0), 1.0
    y = lambda t: yf + (c * np.exp(lam * t)).sum().real
    dy_ = lambda t: (c * lam * np.exp(lam * t)).sum().real
    sig = -lam.real
    t = np.unique(np.concatenate([np.linspace(0, 40 / sk, max(4001, int(200 * abs(lk) / sk)))
                                  for sk, lk in zip(sig, lam)]))
    Y = yf + (np.exp(np.outer(t, lam)) @ c).real
    G = (np.exp(np.outer(t, lam)) @ (c * lam)).real
    ext = [brentq(dy_, t[k], t[k + 1], xtol=1e-16, rtol=1e-15)
           for k in np.nonzero(G[:-1] * G[1:] < 0)[0]]
    ye = np.array([y(s) for s in ext])
    P = np.concatenate([t, ext]); o = np.argsort(P, kind="stable"); P = P[o]
    YP = np.concatenate([Y, ye])[o]
    out = {}
    cand_t = np.concatenate([[0.0], ext]); cand_y = np.concatenate([[Y[0]], ye])
    k = int(np.argmax(np.abs(cand_y)))
    d = abs(cand_y[k]) - abs(yf)
    if d > 1e-8 * S:
        out["peak"], out["tpeak"] = abs(cand_y[k]), cand_t[k]
    elif d < -1e-8 * S:
        out["peak"], out["tpeak"] = abs(yf), np.inf
    ymx = max(cand_y.max(), yf); ymn = min(cand_y.min(), yf)
    ex, un = (ymx - yf, -ymn) if yf > 0 else (yf - ymn, ymx)
    out["overshoot"] = 100 * ex / abs(yf) if ex > 0 else 0.0
    out["undershoot"] = 100 * un / abs(yf) if un > 0 else 0.0
    emax = np.abs(cand_y - yf).max(); tol = st * emax
    e = np.abs(YP - yf)
    kk = np.nonzero(e > tol)[0][-1]
    out["settle"] = brentq(lambda s: abs(y(s) - yf) - tol, P[kk], P[kk + 1], xtol=1e-16, rtol=1e-15)
    out["trans"] = out["settle"]
    if mode == 1:
        # R2021b: band ST |yf| (yinit = 0), rise from 0
        tol2 = st * abs(yf)
        kx = np.nonzero(e > tol2)[0]
        if len(kx) == 0:
            out["settle"] = 0.0
        else:
            kx = kx[-1]
            out["settle"] = brentq(lambda s: abs(y(s) - yf) - tol2, P[kx], P[kx + 1], xtol=1e-16, rtol=1e-15)
    y0 = Y[0] if mode == 0 else 0.0
    dyv = yf - y0; sg = np.sign(dyv); z = (YP - y0) * sg

    def cross(lv):
        kc = int(np.nonzero(z >= lv * abs(dyv))[0][0])
        if kc == 0:
            return 0.0
        return brentq(lambda s: (y(s) - y0) * sg - lv * abs(dyv), P[kc - 1], P[kc], xtol=1e-16, rtol=1e-15)
    t10 = cross(rt[0]); t90 = cross(rt[1])
    out["rise"] = t90 - t10
    after = ye[np.array(ext) >= t90] if len(ext) else np.array([])
    lv = y0 + rt[1] * dyv
    if t90 == 0.0:
        lv = Y[0]   # risen at t = 0 (feedthrough beyond the level): y(0) counts
    out["smin"] = min([lv, yf] + list(after)); out["smax"] = max([lv, yf] + list(after))
    return out, S


def si_exact_disc(A, B, C, D, Ts, i, j, st=0.02, rt=(0.1, 0.9)):
    """exact stepinfo of a stable discrete channel: its samples followed
    until they have converged (stepinfo_ref), the limit counting as above"""
    zmax = max(abs(np.linalg.eigvals(A)))
    K = int(np.ceil(np.log(1e-17) / np.log(zmax))) + 20
    x = np.zeros(A.shape[0]); Y = np.empty(K)
    for k in range(K):
        Y[k] = C[i] @ x + D[i, j]; x = A @ x + B[:, j]
    t = np.arange(K) * Ts
    yf = D[i, j] + C[i] @ np.linalg.solve(np.eye(A.shape[0]) - A, B[:, j])
    S = max(np.abs(Y - yf).max(), abs(yf - D[i, j]))
    out = stepinfo_ref(Y, t, yf, st, rt, True)
    out["smin"] = min(out["smin"], yf); out["smax"] = max(out["smax"], yf)
    d = np.abs(Y).max() - abs(yf)
    if d <= 1e-8 * S:
        del out["peak"], out["tpeak"]
        if d < 1e-13 * S:
            out["peak"], out["tpeak"] = abs(yf), np.inf
    return out, S


def check_stepinfo_exact(lib, rng, fails):
    """stepinfo(sys) of the exact response: random modal models (one
    bandwidth, and modes spread over five decades), MIMO models whose
    channels differ in bandwidth by 1e3..1e5, discrete models; static and
    unstable models as on MATLAB's grid"""
    import scipy.linalg as sl
    import scipy.signal as sgn
    L = lib.L
    nc_ = 0
    cases = []
    for trial in range(24):
        n_units = 1 + trial % 4
        spread = (-2.0, 3.0) if trial % 3 == 0 else (-0.5, 0.5)
        units = []
        for _ in range(n_units):
            w = 10 ** rng.uniform(*spread)
            if rng.uniform() < 0.5:
                units.append(-w)
            else:
                z = rng.uniform(0.15, 0.9)
                units.append((-z * w, w * np.sqrt(1 - z * z)))
        A = modal_sys(rng, units)
        n = A.shape[0]; p, m = 1 + trial % 2, 1 + (trial // 2) % 2
        B = rng.standard_normal((n, m)); C = rng.standard_normal((p, n))
        D = rng.standard_normal((p, m)) if trial % 4 == 1 else np.zeros((p, m))
        cases.append((f"rand{trial}", A, B, C, D, 0.0))

    def ssd(*blocks):
        As, Bs, Cs, Ds = [], [], [], []
        for num, den in blocks:
            a, b, c, d = sgn.tf2ss(num, den); As.append(a); Bs.append(b); Cs.append(c); Ds.append(d)
        return sl.block_diag(*As), sl.block_diag(*Bs), sl.block_diag(*Cs), sl.block_diag(*Ds)
    cases.append(("diag_1_1e5",) + ssd(([1], [1, 1]), ([1e5], [1, 1e5])) + (0.0,))
    cases.append(("res_fast",) + ssd(([1], [1, 1]), ([1e4], [1, 20, 1e4])) + (0.0,))
    cases.append(("so_slow_fast",) + ssd(([0.01], [1, 0.06, 0.01]), ([1e6], [1, 1e3, 1e6])) + (0.0,))
    A = np.diag([-1.0, -1000.0]); B = np.array([[1.0, 0.2], [1000.0, 1000.0]])
    C = np.array([[1.0, 0.001], [0.05, 1.0]])
    cases.append(("coupled", A, B, C, np.zeros((2, 2)), 0.0))
    for trial in range(10):
        units = []
        for _ in range(1 + trial % 3):
            r = rng.uniform(0.2, 0.95)
            if rng.uniform() < 0.5:
                units.append(r * (1 if rng.uniform() < 0.8 else -1))
            else:
                th = rng.uniform(0.1, 2.5)
                units.append((r * np.cos(th), r * np.sin(th)))
        A = modal_sys(rng, units)
        n = A.shape[0]; p, m = 1 + trial % 2, 1
        cases.append((f"disc{trial}", A, rng.standard_normal((n, m)), rng.standard_normal((p, n)),
                      rng.standard_normal((p, m)) if trial % 2 else np.zeros((p, m)), 0.2))
    names = ("rise", "settle", "trans", "smin", "smax", "overshoot", "undershoot", "peak", "tpeak")
    rt = (ct.c_double * 2)(0.1, 0.9)
    for (nm, A, B, C, D, Ts), mode in [(c, 0) for c in cases] + [(c, 1) for c in cases if c[5] == 0]:
        lib.reset()
        s = lib.mk(A, B, C, D, Ts)
        p, m = D.shape
        si = (StepInfo * (p * m))()
        st = L.ctrl_ss_stepinfo_v(si, ct.byref(s), ct.c_double(0.02), rt, ct.c_int(mode),
                                  ct.byref(lib.ar))
        if st != 0:
            fails.append(f"stepinfo exact {nm}: status {st}")
            continue
        nm = nm + ("/R2021b" if mode else "")
        for j in range(m):
            for i in range(p):
                if Ts == 0:
                    ref, S = si_exact_cont(A, B, C, D, i, j, mode=mode)
                else:
                    ref, S = si_exact_disc(A, B, C, D, Ts, i, j)
                    ref["trans"] = ref["settle"]
                got = si[i + p * j]
                for f in names:
                    if f not in ref:
                        continue
                    a, b = getattr(got, f), ref[f]
                    if f in ("overshoot", "undershoot"):
                        ok = abs(a - b) <= 1e-6 + 1e-9 * abs(b)
                    elif f in ("smin", "smax", "peak"):
                        ok = abs(a - b) <= 1e-9 * max(abs(b), S)
                    else:
                        ok = (a == b) or abs(a - b) <= 1e-9 * abs(b)
                    if not ok:
                        fails.append(f"stepinfo exact {nm} ({i + 1},{j + 1}) {f}: {a!r} vs {b!r}")
                nc_ += 1
    # repeated pole (defective basis), non-minimum phase: (1 - s)/(s + 1)^2,
    # y = 1 - exp(-t) (1 + 2 t), minimum 1 - 2 exp(-1/2) at t = 1/2
    from scipy.optimize import brentq
    a, b, c, d = sgn.tf2ss([-1, 1], [1, 2, 1])
    lib.reset()
    s = lib.mk(a, b, c, d)
    got = StepInfo()
    L.ctrl_ss_stepinfo(ct.byref(got), ct.byref(s), ct.c_double(0.02), rt, ct.byref(lib.ar))
    f = lambda t: 1 - np.exp(-t) * (1 + 2 * t)
    tol = 0.02 * (1 + (2 * np.exp(-0.5) - 1))
    ref = dict(rise=brentq(lambda t: f(t) - 0.9, 0.5, 20, xtol=1e-15) - brentq(lambda t: f(t) - 0.1, 0.5, 20, xtol=1e-15),
               settle=brentq(lambda t: 1 - f(t) - tol, 0.5, 40, xtol=1e-15), smin=0.9, smax=1.0,
               overshoot=0.0, undershoot=100 * (2 * np.exp(-0.5) - 1), peak=1.0, tpeak=np.inf)
    for k_, v in ref.items():
        a_ = getattr(got, k_)
        if not (a_ == v or abs(a_ - v) <= 1e-9 * max(1.0, abs(v))):
            fails.append(f"stepinfo exact defective {k_}: {a_!r} vs {v!r}")
    nc_ += 1
    # static and unstable models: MATLAB's grid
    for A, B, C, D in ((np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((1, 0)), np.array([[2.0]])),
                       (np.array([[0.5]]), np.array([[1.0]]), np.array([[1.0]]), np.zeros((1, 1)))):
        lib.reset()
        s = lib.mk(A, B, C, D)
        a, b = StepInfo(), StepInfo()
        L.ctrl_ss_stepinfo(ct.byref(a), ct.byref(s), ct.c_double(0.02), rt, ct.byref(lib.ar))
        L.ctrl_ss_stepinfo_grid(ct.byref(b), ct.byref(s), ct.c_double(0.02), rt, ct.byref(lib.ar))
        for f in names:
            u, v = getattr(a, f), getattr(b, f)
            if not (u == v or (np.isnan(u) and np.isnan(v))):
                fails.append(f"stepinfo exact fallback {f}: {u} vs {v}")
        nc_ += 1
    return nc_


def gebal_ref(A, B, C, wc=2.0):
    """reference of the explicit prescale rule: dgebal loop (radix 2, 2-norms,
    0.95) on the states of [A B; wc*C 0] without the diagonal of A"""
    A = A.copy(); B = B.copy(); C = C.copy() * wc; n = A.shape[0]; d = np.ones(n)
    for _ in range(200):
        noconv = False
        for i in range(n):
            c = np.sqrt(np.sum(np.delete(A[:, i], i) ** 2) + np.sum(C[:, i] ** 2))
            r = np.sqrt(np.sum(np.delete(A[i, :], i) ** 2) + np.sum(B[i, :] ** 2))
            if c == 0 or r == 0:
                continue
            g, f, s0 = r / 2, 1.0, c + r
            while c < g:
                f *= 2; c *= 2; r /= 2; g /= 2
            g = c / 2
            while g >= r:
                f /= 2; c /= 2; g /= 2; r *= 2
            if c + r >= 0.95 * s0:
                continue
            d[i] *= f; A[i, :] /= f; B[i, :] /= f; A[:, i] *= f; C[:, i] *= f
            noconv = True
        if not noconv:
            break
    return d


def fw_freqs_ref(A, E, Ts, band):
    """test frequencies of the frequency-focused prescale (4 per decade)"""
    wn = np.pi / Ts if Ts > 0 else np.inf
    if band is not None:
        lo, hi = band
        if lo <= 0:
            lo = hi * 1e-5 if hi > 0 else 1.0
    else:
        ev = np.linalg.eigvals(A) if E is None else sl.eigvals(A, E)
        ev = ev[np.isfinite(ev)]
        if Ts > 0:
            ev = ev[np.abs(ev) > 0]
            r = np.abs(np.log(ev.astype(complex))) / Ts
        else:
            r = np.abs(ev)
        r = r[r > 1e-12]
        if r.size:
            lo, hi = r.min() / 10, r.max() * 10
        else:
            lo, hi = (1e-3 * wn, wn) if Ts > 0 else (0.1, 10.0)
    hi = min(hi, wn)
    lo = min(lo, hi)
    npt = min(96, max(1, int(np.ceil(4 * np.log10(hi / lo) - 1e-9)) + 1))
    return np.array([lo]) if npt == 1 else lo * (hi / lo) ** (np.arange(npt) / (npt - 1))


def fw_cost_ref(A, B, C, D, E, Ts, w):
    """J = sum_w log rho(w)^2 of the prescale rule (Frobenius norms)"""
    n = A.shape[0]
    EE = np.eye(n) if E is None else E
    tot = 0.0
    for wk in w:
        z = 1j * wk if Ts == 0 else np.exp(1j * wk * Ts)
        M = z * EE - A
        X = np.linalg.solve(M, B)
        U = np.linalg.solve(M.T, C.T).T
        H = C @ X + D
        fr = np.linalg.norm
        num = fr(U) * fr(M) * fr(X) + fr(U) * fr(B) + fr(C) * fr(X)
        tot += np.log(num ** 2 / fr(H) ** 2)
    return tot


def check_scale(lib, rng, fails):
    """prescale: the scaled model, the frequency-focused rule (a coordinate
    minimum of the error bound, not worse than the balanced start or no
    scaling), the report grid and the accuracy bound"""
    L = lib.L
    nc_ = 0
    eps = np.finfo(float).eps

    def mats(o, n, p, m):
        g = lambda P, r, c: np.ctypeslib.as_array(P, shape=(r * c,)).reshape((r, c), order="F").copy()
        return g(o.A, n, n), g(o.B, n, m), g(o.C, p, n), g(o.D, p, m), (g(o.E, n, n) if o.E else None)

    for trial in range(40):
        Ts = 0.0 if trial % 3 else 0.1
        n = 2 + trial % 6
        p, m = 1 + trial % 2, 1 + (trial // 2) % 3
        A, B, C, D = rss(rng, n, p, m, Ts)
        T = np.diag(10.0 ** (2 * rng.standard_normal(n)))
        Ti = np.linalg.inv(T)
        A, B, C = Ti @ A @ T, Ti @ B, C @ T
        E = None
        if trial % 5 == 4:
            E = np.diag(10.0 ** rng.standard_normal(n)) @ (np.eye(n) + 0.3 * rng.standard_normal((n, n)))
            A = E @ A; B = E @ B
        band = None if trial % 2 == 0 else (0.05 * (1 + trial % 4), 3.0 * (1 + trial % 3))
        lib.reset()
        s = lib.mk(A, B, C, D, Ts, E)
        o = SS(); SL = arr(n); SR = arr(n)
        bp = (ct.c_double * 2)(*band) if band else None
        assert L.ctrl_ss_prescale(ct.byref(o), ptr(SL), ptr(SR), ct.byref(s), bp, ct.byref(lib.ar)) == 0
        Ao, Bo, Co, Do, Eo = mats(o, n, p, m)
        ok = np.all(np.log2(SL) == np.round(np.log2(SL))) and np.all(np.log2(SR) == np.round(np.log2(SR)))
        ok &= check("prescale A", Ao, np.diag(SL) @ A @ np.diag(SR), 0, fails)
        ok &= check("prescale B", Bo, np.diag(SL) @ B, 0, fails)
        ok &= check("prescale C", Co, C @ np.diag(SR), 0, fails)
        ok &= check("prescale D", Do, D, 0, fails)
        if E is None:
            ok &= Eo is None and np.all(SL * SR == 1.0)
        else:
            ok &= check("prescale E", Eo, np.diag(SL) @ E @ np.diag(SR), 0, fails)
        # the rule: no single factor-2 step lowers J; J not above the
        # balanced start (explicit) or the unscaled model
        w = fw_freqs_ref(Ao, Eo, Ts, band)
        J0 = fw_cost_ref(Ao, Bo, Co, Do, Eo, Ts, w)
        tol = 1e-7 * (1 + abs(J0))
        moves = []
        for k in range(n):
            for f in (2.0, 0.5):
                lr, rr = np.ones(n), np.ones(n)
                if E is None:
                    lr[k], rr[k] = 1 / f, f
                    moves.append((lr, rr))
                else:
                    lr[k] = f
                    moves.append((lr.copy(), rr.copy()))
                    lr[k], rr[k] = 1.0, f
                    moves.append((lr, rr))
        for lr, rr in moves:
            Jm = fw_cost_ref(np.diag(lr) @ Ao @ np.diag(rr), np.diag(lr) @ Bo, Co @ np.diag(rr), Do,
                             None if Eo is None else np.diag(lr) @ Eo @ np.diag(rr), Ts, w)
            if Jm < J0 - tol:
                ok = False
                fails.append(f"prescale trial {trial}: step lowers J {J0} -> {Jm}")
                break
        Jid = fw_cost_ref(A, B, C, D, E, Ts, w)
        if J0 > Jid + tol:
            ok = False
            fails.append(f"prescale trial {trial}: J {J0} above unscaled {Jid}")
        if E is None:
            d = gebal_ref(A, B, C)
            Ab, Bb, Cb = A * d[None, :] / d[:, None], B / d[:, None], C * d[None, :]
            Jb = fw_cost_ref(Ab, Bb, Cb, D, None, Ts, w)
            if J0 > Jb + tol:
                ok = False
                fails.append(f"prescale trial {trial}: J {J0} above balanced {Jb}")
        if not ok:
            fails.append(f"prescale trial {trial}")
        # frequency response unchanged; accuracy bound
        w = np.array([0.3, 2.0])
        EE = np.eye(n) if E is None else E
        EO = np.eye(n) if Eo is None else Eo
        ra = arr(2)
        assert L.ctrl_ss_relacc(ptr(ra), ct.byref(o), ct.c_ssize_t(2), ptr(w), ct.byref(lib.ar)) == 0
        for k, wk in enumerate(w):
            z = 1j * wk if Ts == 0 else np.exp(1j * wk * Ts)
            M = z * EO - Ao
            X = np.linalg.solve(M, Bo)
            U = np.linalg.solve(M.T, Co.T).T
            H = Co @ X + Do
            H0 = C @ np.linalg.solve(z * EE - A, B) + D
            # the badly scaled original is the less accurate side (cond up to ~1e8)
            check("prescale fr", H, H0, 1e-9 * max(1, np.abs(H0).max()), fails)
            fr = np.linalg.norm
            want = eps * (fr(U) * fr(M) * fr(X) + fr(U) * fr(Bo) + fr(Co) * fr(X)) / fr(H)
            check("relacc", ra[k], want, 1e-8 * want, fails)
        nc_ += 3
    # first-order model: not scaled (MATLAB)
    lib.reset()
    s1 = lib.mk(np.array([[-1e3]]), np.array([[1e-3]]), np.array([[1e4]]), np.zeros((1, 1)))
    o = SS(); SL = arr(1); SR = arr(1)
    assert L.ctrl_ss_prescale(ct.byref(o), ptr(SL), ptr(SR), ct.byref(s1), None, ct.byref(lib.ar)) == 0
    if SL[0] != 1.0 or SR[0] != 1.0:
        fails.append("prescale n = 1 scaled")
    nc_ += 1
    # report grids
    lib.reset()
    s = lib.mk(-np.eye(2), np.ones((2, 1)), np.ones((1, 2)), np.zeros((1, 1)))
    for band, want in (((0.1, 100.0), [0.1, 1, 10, 100]), ((0.3, 70.0), [0.3, 1, 10, 70]),
                       ((1e-3, 1e-1), [1e-3, 1e-2, 1e-1]), (None, [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3, 2e4])):
        w = arr(64); nw = ct.c_ssize_t()
        bp = (ct.c_double * 2)(*band) if band else None
        assert L.ctrl_ss_prescale_freqs(ptr(w), ct.byref(nw), ct.c_ssize_t(64), ct.byref(s), bp, ct.byref(lib.ar)) == 0
        check(f"prescale freqs {band}", w[:nw.value], np.array(want, float), 1e-12, fails)
        nc_ += 1
    sd = lib.mk(-0.5 * np.eye(2), np.ones((2, 1)), np.ones((1, 2)), np.zeros((1, 1)), 0.1)
    w = arr(64); nw = ct.c_ssize_t()
    assert L.ctrl_ss_prescale_freqs(ptr(w), ct.byref(nw), ct.c_ssize_t(64), ct.byref(sd), None, ct.byref(lib.ar)) == 0
    check("prescale freqs discrete", w[:nw.value], np.r_[10.0 ** np.arange(-5, 2), np.pi / 0.1], 1e-12, fails)
    return nc_ + 1


def fg_offsets(z):
    """refinement offsets (decades) of a resonance with damping z"""
    za = max(abs(z), 0.005)
    a = 0.7 * np.sqrt(za) / 15; q = 1 + (1 - 0.7 * np.sqrt(za)) / (0.30103 * 15)
    off, acc, inc = [], 0.0, a
    while acc + inc <= 0.3257:
        acc += inc; off.append(acc); inc *= q
    return off


def fg_gap_cut(lw):
    """log10 of the largest mode before the first gap of 4 decades or more"""
    lw = sorted(lw)
    for a, b in zip(lw, lw[1:]):
        if b - a >= 4.0 - 1e-12:
            return a
    return np.inf


def fg_gap_window(pts, lw, lo, hi):
    """a gap of more than 3.5 decades: base points within 0.3257 of
    lower + 1.75 go, lower + 1.75 +- 0.25 come"""
    lw = sorted(lw)
    for a, b in zip(lw, lw[1:]):
        if b - a > 3.5 + 1e-12:
            c = a + 1.75
            pts = [(x, k) for x, k in pts if k != 0 or not abs(x - c) <= 0.3257 + 1e-12]
            pts += [(x, 2) for x in (c - 0.25, c + 0.25) if lo - 1e-12 <= x <= hi + 1e-12]
    return pts


def fgrid_rule(roots, xw=(), focus=None):
    """the documented continuous automatic grid (ctrl_fgrid.c), in Python;
    focus: {lo, hi} before rounding (tf/zpk), None for the mode bands"""
    T = np.tan(np.pi / 60)
    md = []
    for r in roots:
        if r.imag < 0 or abs(r) == 0:
            continue
        wn = abs(r)
        md.append((wn, -r.real / wn, r.imag != 0))
    wmin = min(m[0] for m in md); wmax = max(m[0] for m in md)
    L0, L1 = np.log10(wmin / 50), np.log10(50 * wmax)
    nb = int(np.ceil(15 * (L1 - L0)))
    base = np.linspace(L0, L1, nb)
    lo, hi = np.inf, -np.inf
    lw = [np.log10(m[0]) for m in md]
    cut = fg_gap_cut(lw) if len(md) > 1 else np.inf
    if focus is not None:
        lo, hi = focus
    else:
        for wn, z, c in md:
            if np.log10(wn) > cut + 1e-12:
                continue
            u = (np.sqrt(z * z + T * T) - abs(z)) / T if c else T
            lo = min(lo, np.log10(wn * u)); hi = max(hi, np.log10(wn / u))
    lo, hi = np.floor(lo + 1e-12), np.ceil(hi - 1e-12)
    pts = [(x, 0) for x in base if lo - 1e-12 <= x <= hi + 1e-12]
    pts = fg_gap_window(pts, lw, lo, hi)
    res = [(np.log10(wn * np.sqrt(1 - 2 * z * z)), z) for wn, z, c in md if c and abs(z) < 0.5 - 1e-15]
    for i, (p, z) in enumerate(res):
        off = fg_offsets(z)
        S = off[-1] if off else 0.0
        pts = [(x, k) for x, k in pts if k != 0 or not abs(x - p) <= S + 1e-12 or S == 0]
        cands = [(p - 1.4901161193847656e-08 if abs(z) < 1.4901161193847656e-08 else p,
                  off[0] if off else 0.0)]
        for k, d in enumerate(off):
            own = d - (off[k - 1] if k else 0.0)
            cands += [(p - d, own), (p + d, own)]
        for x, own in cands:
            keep = True
            for l, (pl, zl) in enumerate(res):
                if l == i:
                    continue
                o2, prev, e = fg_offsets(zl), 0.0, abs(x - pl)
                for t in o2:
                    if e < t:
                        keep = keep and not (t - prev < 0.99 * own)
                        break
                    prev = t
            if keep:
                pts.append((x, 2))
    pts += [(np.log10(x), 2) for x in xw if lo - 1e-12 <= np.log10(x) <= hi + 1e-12]
    pts += [(d, 1) for d in np.arange(lo, hi + 0.5)]
    pts.sort(key=lambda t: t[0])
    out = []
    for x, k in pts:
        if out and x - out[-1] <= 1e-12:
            if k == 1:
                out[-1] = x
            continue
        out.append(x)
    return 10.0 ** np.array(out)


def fg_steps(z, N, lim):
    za = max(abs(z), 0.005)
    a = 0.7 * np.sqrt(za) / N; q = 1 + (1 - 0.7 * np.sqrt(za)) / (0.30103 * N)
    off, acc, inc = [], 0.0, a
    while acc + inc <= lim:
        acc += inc; off.append(acc); inc *= q
    return off


def fgrid_rule2(roots, Ts=0.0, rng=None):
    """the documented range grid (rng = (wmin, wmax), continuous) and
    discrete automatic grid (Ts > 0) of ctrl_fgrid.c, in Python"""
    disc = Ts > 0
    wN = np.pi / Ts if disc else np.inf
    lwN = np.log10(wN) if disc else np.inf
    L2 = np.log10(2.0)
    md = []
    for r in roots:
        if disc:
            if abs(r) == 0:
                continue
            r = complex(np.log(abs(r)), np.angle(r)) / Ts
        if r.imag < 0 or abs(r) == 0:
            continue
        wn = abs(r); z = -r.real / wn; c = r.imag != 0
        wr = 0.0
        if c and abs(z) < 0.5 - 1e-15:
            if disc:
                m = np.exp(r.real * Ts); th = r.imag * Ts
                wr = np.arccos(np.clip((1 + m * m) / (2 * m) * np.cos(th), -1, 1)) / Ts
            elif 1 - 2 * z * z > 0:
                wr = wn * np.sqrt(1 - 2 * z * z)
        if disc and not c and wn > wN:
            wn = wN
        md.append((wn, z, wr, c))
    if rng is not None:
        L0, L1 = np.log10(rng[0]), np.log10(rng[1])
        N = max(15, min(40, int(np.ceil(40 / (L1 - L0) - 1e-9))))
        nb = int(np.ceil(N * (L1 - L0) - 1e-9))
        lo, hi = L0, L1
    else:
        wmin = min(m[0] for m in md); wmax = max(m[0] for m in md)
        L0, L1 = np.log10(wmin / 50), lwN - L2
        N = max(15, min(40, int(np.ceil(40 / (lwN - L0) - 1e-9))))
        nb = int(np.ceil(N * (L1 - L0) - 1e-9))
        T = np.tan(np.pi / 60)
        lo = min(np.log10(wn * ((np.sqrt(z * z + T * T) - abs(z)) / T if c else T))
                 for wn, z, wr, c in md)
        lo = min(np.floor(lo + 1e-12), np.floor(lwN - 2 + 1e-12))
        hi = np.ceil(np.log10(wmax) + 0.5 - 1e-12)
        if hi > lwN - 1:
            hi = lwN
    base = np.linspace(L0, L1, nb)
    # kind: 0 base (removable), 3 kept end, 2 refinement, 1 decade
    pts = [(x, 3 if rng is not None and k in (0, nb - 1) else 0)
           for k, x in enumerate(base) if lo - 1e-12 <= x <= hi + 1e-12]
    if rng is None:
        pts += [(lwN - k * L2 / 5, 3 if k == 0 else 0) for k in range(4, -1, -1)
                if lwN - k * L2 / 5 <= hi + 1e-12]

    def offs(z):
        if rng is not None and N > 15:
            o15 = fg_steps(z, 15, 0.3257)
            return fg_steps(z, N, o15[-1] * (1 + 1e-12)) if o15 else []
        return fg_steps(z, N, 0.3257)
    res = [(min(np.log10(wr), lwN), z) for wn, z, wr, c in md if wr > 0]
    for i, (p, z) in enumerate(res):
        off = offs(z)
        S = off[-1] if off else 0.0
        pts = [(x, k) for x, k in pts if k != 0 or not abs(x - p) <= S + 1e-12 or S == 0]
        cands = [(p - 1.4901161193847656e-08 if abs(z) < 1.4901161193847656e-08 else p,
                  off[0] if off else 0.0)]
        for k, d in enumerate(off):
            own = d - (off[k - 1] if k else 0.0)
            cands += [(p - d, own), (p + d, own)]
        for x, own in cands:
            if disc and x > lwN + 1e-12:
                continue
            if rng is not None and not lo - 1e-12 <= x <= hi + 1e-12:
                continue
            keep = True
            for l, (pl, zl) in enumerate(res):
                if l == i:
                    continue
                o2, prev, e = offs(zl), 0.0, abs(x - pl)
                for t in o2:
                    if e < t:
                        keep = keep and not (t - prev < 0.99 * own)
                        break
                    prev = t
            if keep:
                pts.append((x, 2))
    if rng is None:
        pts += [(d, 1) for d in np.arange(lo, np.ceil(hi - 1e-12) + 0.5) if d <= lwN + 1e-12]
    pts.sort(key=lambda t: t[0])
    out = []
    for x, k in pts:
        if out and x - out[-1] <= 0:
            if k == 1:
                out[-1] = x
            continue
        out.append(x)
    w = 10.0 ** np.array(out)
    return np.minimum(w, wN) if disc else w


def ffocus_rule(z, p, tol=0.0548):
    """ctrl_freqfocus in Python: where |G/Glf - 1| and |G/Ghf - 1| exceed tol"""
    w = np.logspace(-8, 8, 160001)
    s = 1j * w
    fl = np.ones_like(s); fh = np.ones_like(s)
    for r in z:
        fl *= 1 - s / r; fh *= 1 - r / s
    for r in p:
        fl /= 1 - s / r; fh /= 1 - r / s
    m = np.abs(np.r_[z, p])
    lo = np.log10(m.min()) - 1e-9; hi = np.log10(m.max()) + 1e-9
    i = np.nonzero(np.abs(fl - 1) > tol)[0]; j = np.nonzero(np.abs(fh - 1) > tol)[0]
    if i.size:
        lo = min(lo, np.log10(w[i[0]]))
    if j.size:
        hi = max(hi, np.log10(w[j[-1]]))
    return lo, hi


def check_fgrid(lib, rng, fails):
    """ctrl_freqgrid against the documented rule (the rule itself is checked
    against MATLAB by N4: freq/*_auto, probe/freqgrid)"""
    L = lib.L
    nc = 0
    cases = [
        [-1.0 + 0j],                                        # fo_a1
        list(np.roots([1, 0.1, 1])),                        # so_z0.05
        [-0.5 + 0j] + list(np.roots([1, 0.2, 4])) + [-3.0 + 0j, -1.0 + 0j],
        list(np.roots([1, -0.1, 2.25])) + [-10.0 + 0j],     # unstable pair (|zeta|)
        list(np.roots([1, 0.5, 1])) + list(np.roots([1, 4, 400])),
        list(np.roots([1, 0.1, 1])) + list(np.roots([1, 0.48, 1.44])),   # close resonances
        list(np.roots([1, 0.4, 1])) + list(np.roots([1, 0.15, 2.25])) + list(np.roots([1, 0.2, 4])),
        [-1.0 + 0j, -1e4 + 0j],                             # far pole: gap window and cut
        [-1.0 + 0j, -100.99 + 0j, -1e6 + 0j],               # gap of 3.996 decades: window only
        [-1.0 + 0j, -5000.5 + 0j, -1e4 + 0j],
    ]
    for k in range(6):
        nr = int(rng.integers(1, 6))
        cases.append(list(np.roots(np.poly(-np.exp(rng.uniform(-3, 3, nr)) *
                                           np.exp(1j * rng.uniform(-1.5, 1.5, nr))).real)))
    for roots in cases:
        roots = [complex(r) for r in roots]
        R = (Cplx * len(roots))(*[Cplx(r.real, r.imag) for r in roots])
        xw = np.array([1.2345, 0.777])
        lib.reset()
        w = DP(); nw = ct.c_ssize_t()
        st = L.ctrl_freqgrid(ct.byref(w), ct.byref(nw), R, ct.c_ssize_t(len(roots)), ct.c_double(0.0),
                             None, None, ptr(xw), ct.c_ssize_t(2), ct.byref(lib.ar))
        if st != 0:
            fails.append(f"freqgrid status {st}")
            continue
        got = np.ctypeslib.as_array(w, (nw.value,)).copy()
        want = fgrid_rule(roots, xw)
        if got.size != want.size:
            fails.append(f"freqgrid size {got.size} / {want.size} ({np.round(roots, 3)})")
        else:
            check("freqgrid", np.log10(got), np.log10(want), 1e-12, fails)
        nc += 1
    # focus of tf/zpk pairs (ctrl_freqfocus), and a grid with that focus
    fcases = [([], [-1.0]), ([complex(r) for r in np.roots([1, 1.4, 1])], [-1.0, -2.0]),
              ([-1.0099], [-1.0, -100.0]), ([-99.02], [-1.0, -100.0]),
              ([complex(r) for r in np.roots([1, 2, 3])], [-2.0]), ([1.0], [-1.0, -10.0]),
              ([], [complex(r) for r in np.roots([1, 0, 4])])]
    for z, p in fcases:
        Z = (Cplx * (len(z) + 1))(*[Cplx(complex(r).real, complex(r).imag) for r in z])
        P = (Cplx * len(p))(*[Cplx(complex(r).real, complex(r).imag) for r in p])
        f = (ct.c_double * 2)(); found = ct.c_int()
        lib.reset()
        st = L.ctrl_freqfocus(f, ct.byref(found), Z, ct.c_ssize_t(len(z)), P, ct.c_ssize_t(len(p)),
                              ct.c_double(0.0), ct.byref(lib.ar))
        want = ffocus_rule(np.array(z, complex), np.array(p, complex))
        if st != 0 or found.value != 1:
            fails.append(f"freqfocus status {st} found {found.value}")
            continue
        # the Python scan has 1e-4 decade steps
        check("freqfocus", np.array(f[:]), np.array(want), 2e-4, fails)
        roots = [complex(r) for r in list(z) + list(p)]
        R = (Cplx * len(roots))(*[Cplx(r.real, r.imag) for r in roots])
        w = DP(); nw = ct.c_ssize_t()
        st = L.ctrl_freqgrid(ct.byref(w), ct.byref(nw), R, ct.c_ssize_t(len(roots)), ct.c_double(0.0),
                             None, f, None, ct.c_ssize_t(0), ct.byref(lib.ar))
        got = np.ctypeslib.as_array(w, (nw.value,)).copy() if st == 0 else np.zeros(0)
        want = fgrid_rule(roots, (), (f[0], f[1]))
        if got.size != want.size:
            fails.append(f"freqgrid(focus) size {got.size} / {want.size}")
        else:
            check("freqgrid(focus)", np.log10(got), np.log10(want), 1e-12, fails)
        nc += 2
    # range grids (continuous) and discrete automatic grids
    rcases = [([-1.0 + 0j], (1.0, 10.0), 0.0), (list(np.roots([1, 0.1, 1])), (1.0, 10.0), 0.0),
              (list(np.roots([1, 0.1, 1])), (0.05, 20.0), 0.0), (list(np.roots([1, 0.1, 1])), (0.3, 30.0), 0.0),
              (list(np.roots([1, 0.1, 1])) + list(np.roots([1, 0.6, 9])), (0.2, 7.0), 0.0),
              ([np.exp(-0.01)], None, 0.01), ([np.exp(-10.0)], None, 1.0), ([0.999 + 0j], None, 0.1),
              ([-0.9 + 0j], None, 0.1), ([0.5 * np.exp(1.5j), 0.5 * np.exp(-1.5j)], None, 0.1),
              ([0.5 * np.exp(2.8j), 0.5 * np.exp(-2.8j)], None, 0.1),
              ([0.95 * np.exp(0.5j), 0.95 * np.exp(-0.5j)], None, 0.1),
              ([0.95 * np.exp(2.8j), 0.95 * np.exp(-2.8j), 0.3 + 0j], None, 0.1),
              ([np.exp(-0.003)], None, 0.001)]
    for k in range(4):
        nr = int(rng.integers(1, 4))
        zr = np.exp(-rng.uniform(0.01, 2, nr)) * np.exp(1j * rng.uniform(0, 3, nr))
        rcases.append((list(zr) + list(np.conj(zr[np.abs(zr.imag) > 0])), None, float(rng.choice([0.01, 0.1, 1.0]))))
    for roots, rg, Ts in rcases:
        roots = [complex(r) for r in roots]
        R = (Cplx * len(roots))(*[Cplx(r.real, r.imag) for r in roots])
        lib.reset()
        w = DP(); nw = ct.c_ssize_t()
        rgc = (ct.c_double * 2)(*rg) if rg is not None else None
        st = L.ctrl_freqgrid(ct.byref(w), ct.byref(nw), R, ct.c_ssize_t(len(roots)), ct.c_double(Ts),
                             rgc, None, None, ct.c_ssize_t(0), ct.byref(lib.ar))
        got = np.ctypeslib.as_array(w, (nw.value,)).copy() if st == 0 else np.zeros(0)
        want = fgrid_rule2(roots, Ts, rg)
        if got.size != want.size:
            fails.append(f"freqgrid(range/disc) size {got.size} / {want.size} (Ts {Ts}, {rg})")
        else:
            check("freqgrid(range/disc)", np.log10(got), np.log10(want), 1e-12, fails)
        nc += 1
    # low end of the focus of discrete pairs (ctrl_freqfocus_d)
    th = np.logspace(-12, np.log10(np.pi), 200001)
    for z, p, Ts in [([], [0.9], 0.1), ([0.6368], [0.2569 + 0.1868j, 0.2569 - 0.1868j], 0.1),
                     ([1.0], [-0.9, 0.5], 1.0), ([-0.5, 2.0], [0.99, 0.3 + 0.4j, 0.3 - 0.4j], 0.01)]:
        Z = (Cplx * (len(z) + 1))(*[Cplx(complex(r).real, complex(r).imag) for r in z])
        P = (Cplx * len(p))(*[Cplx(complex(r).real, complex(r).imag) for r in p])
        lo = ct.c_double(); found = ct.c_int()
        lib.reset()
        st = L.ctrl_freqfocus_d(ct.byref(lo), ct.byref(found), Z, ct.c_ssize_t(len(z)), P,
                                ct.c_ssize_t(len(p)), ct.c_double(Ts), ct.byref(lib.ar))
        e = np.exp(1j * th); R = np.ones_like(e)
        for r in z:
            if abs(r - 1) > 1e-12:
                R *= (e - r) / (1 - r)
        for r in p:
            if abs(r - 1) > 1e-12:
                R /= (e - r) / (1 - r)
        i = np.nonzero(np.abs(R - 1) > 0.0548)[0]
        if st != 0 or found.value != 1 or not i.size:
            fails.append(f"freqfocus_d status {st} found {found.value}")
            continue
        check("freqfocus_d", np.array([lo.value]), np.array([np.log10(th[i[0]] / Ts)]), 1e-4, fails)
        nc += 1
    # no modes: [0.1, 10] with 40 points, and 1
    lib.reset()
    w = DP(); nw = ct.c_ssize_t()
    assert L.ctrl_freqgrid(ct.byref(w), ct.byref(nw), None, ct.c_ssize_t(0), ct.c_double(0.0), None,
                           None, None, ct.c_ssize_t(0), ct.byref(lib.ar)) == 0
    got = np.ctypeslib.as_array(w, (nw.value,)).copy()
    want = np.unique(np.r_[np.logspace(-1, 1, 40), 1.0])
    check("freqgrid static", got, want, 1e-13, fails) if got.size == want.size else \
        fails.append(f"freqgrid static size {got.size}")
    return nc + 1


if __name__ == "__main__":
    sys.exit(main())

