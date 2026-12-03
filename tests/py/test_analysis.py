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


if __name__ == "__main__":
    sys.exit(main())

