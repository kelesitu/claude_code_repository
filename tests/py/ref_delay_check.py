#!/usr/bin/env python3
"""Round-14 reference (matlab/ref/out/ref_delay.mat) against the C delay
algebra (ctrl_dsys_ops.c): for every construction / interconnection /
conversion case MATLAB answered, the C result must have MATLAB's class,
size, input/output/I-O delays, the same internal delays (as a multiset;
the order is reported), the same order and the same frequency response
(with the delays, exactly) at the reference frequencies.

    python3 tests/py/ref_delay_check.py [--lib build/libctrl.so] [-v]
"""
import argparse
import ctypes as ct
import os
import sys

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_delay import DSYS, Lib, CLS_SS, CLS_TF, CLS_ZPK, DP  # noqa: E402
from ref_check import SYS  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
CLS = {"ss": CLS_SS, "tf": CLS_TF, "zpk": CLS_ZPK}
NAME = {CLS_SS: "ss", CLS_TF: "tf", CLS_ZPK: "zpk"}


def vec(x, n):
    v = np.atleast_1d(np.asarray(x, float)).ravel(order="F")
    if v.size == 0:
        return np.zeros(n)
    if v.size == 1 and n > 1:
        return np.full(n, v[0])
    return v


def mat2(x, r, c):
    a = np.asarray(x, float)
    if a.size == 0:
        return np.zeros((r, c))
    return np.reshape(a, (r, c), order="F") if a.ndim < 2 else a


def cells(x, r, c):
    """MATLAB cell array of coefficient rows (squeezed by loadmat)"""
    if not (isinstance(x, np.ndarray) and x.dtype == object):
        return [[np.atleast_1d(np.asarray(x, float))]]
    a = x.reshape((r, c)) if x.ndim != 2 else x
    return [[np.atleast_1d(np.asarray(a[i, j], float)) for j in range(c)] for i in range(r)]


class Builder:
    def __init__(self, lib, models, named=None):
        self.lib = lib
        self.H = models      # (cls, A bytes, tau) -> DelayModel of an output
        self.named = named or {}    # model name -> H (getDelayModel), first choice
        self.name = None

    def dsys(self, x, like=None):
        L = self.lib
        if x.kind == "num":
            v = np.atleast_2d(np.asarray(x.val, float))
            r, c = v.shape
            cls = like.s.cls if like is not None else CLS_TF
            Ts = like.s.ss.Ts if (like is not None and cls == CLS_SS) else (
                like.s.tf.Ts if (like is not None and cls == CLS_TF) else (
                    like.s.zpk.Ts if like is not None else 0.0))
            if cls == CLS_SS:
                s = L.ss(np.zeros((0, 0)), np.zeros((0, c)), np.zeros((r, 0)), v, Ts)
            elif cls == CLS_ZPK and r == 1 and c == 1:
                s = L.zpk([], [], float(v[0, 0]), Ts)
            else:
                s = L.tf([[[v[i, j]] for j in range(c)] for i in range(r)],
                         [[[1.0] for j in range(c)] for i in range(r)], Ts)
            return L.dsys(s, r, c)
        ny, nu = [int(v) for v in np.atleast_1d(x.size)[:2]]
        Ts = float(x.Ts)
        Ti, To = vec(x.InputDelay, nu), vec(x.OutputDelay, ny)
        if x.cls == "ss":
            tau = np.atleast_1d(np.asarray(getattr(x, "InternalDelay", []), float)).ravel()
            if tau.size:
                dm = getattr(x, "DelayModel", None)
                if (dm is None or not hasattr(dm, "A")) and self.name in self.named:
                    Hn = self.named[self.name]
                    s = L.ss(np.atleast_2d(np.asarray(Hn.A, float)), np.atleast_2d(np.asarray(Hn.B, float)),
                             np.atleast_2d(np.asarray(Hn.C, float)), np.atleast_2d(np.asarray(Hn.D, float)), Ts)
                    return L.dsys(s, ny, nu, Ti, To, None, tau)
                if dm is None or not hasattr(dm, "A"):
                    dm = self.H.get(key(x))
                    if dm is None:
                        raise KeyError("no DelayModel for an internal-delay argument")
                nx = int(np.size(dm.A) and np.atleast_2d(dm.A).shape[0])
                ni = tau.size
                A = mat2(dm.A, nx, nx)
                B = np.hstack([mat2(dm.B1, nx, nu), mat2(dm.B2, nx, ni)])
                C = np.vstack([mat2(dm.C1, ny, nx), mat2(dm.C2, ni, nx)])
                D = np.block([[mat2(dm.D11, ny, nu), mat2(dm.D12, ny, ni)],
                              [mat2(dm.D21, ni, nu), mat2(dm.D22, ni, ni)]])
                s = L.ss(A, B, C, D, Ts)
                return L.dsys(s, ny, nu, Ti, To, None, tau)
            nx = int(x.order)
            s = L.ss(mat2(x.A, nx, nx), mat2(x.B, nx, nu), mat2(x.C, ny, nx), mat2(x.D, ny, nu), Ts)
            return L.dsys(s, ny, nu, Ti, To)
        Tio = mat2(x.IODelay, ny, nu) if np.size(x.IODelay) > 1 else np.full((ny, nu), float(np.asarray(x.IODelay).ravel()[0]) if np.size(x.IODelay) else 0.0)
        if x.cls == "tf":
            num, den = cells(x.Numerator, ny, nu), cells(x.Denominator, ny, nu)
            s = L.tf(num, den, Ts)
        else:
            if ny * nu != 1:
                raise NotImplementedError("MIMO zpk argument")
            s = L.zpk(list(np.atleast_1d(x.Z).astype(complex)), list(np.atleast_1d(x.P).astype(complex)),
                      float(np.asarray(x.K).ravel()[0]), Ts)
        return L.dsys(s, ny, nu, Ti, To, Tio.ravel(order="F"))


def key(x):
    return (x.cls, np.atleast_2d(np.asarray(x.A, float)).tobytes(),
            tuple(np.round(np.atleast_1d(np.asarray(x.InternalDelay, float)).ravel(), 12)))


def run_op(L, op, args, B):
    """C result (DSYS) of a reference call, or a status"""
    args = [a for a in args if a.kind in ("lti", "num")] if op != "c2d" else args
    mods = [a for a in args if a.kind == "lti"]
    first = B.dsys(mods[0]) if mods else None
    d = [B.dsys(a, first) if a.kind == "num" else (B.dsys(a) if a.kind == "lti" else None) for a in args]
    o = DSYS()
    f = L.L
    ar = ct.byref(L.ar)
    if op in ("mtimes", "series"):
        x, y = (d[0], d[1]) if op == "mtimes" else (d[1], d[0])
        st = f.ctrl_dsys_mtimes(ct.byref(o), ct.byref(x), ct.byref(y), ar)
    elif op in ("plus", "minus", "parallel"):
        st = f.ctrl_dsys_plus(ct.byref(o), ct.byref(d[0]), ct.byref(d[1]),
                              ct.c_double(-1.0 if op == "minus" else 1.0), ar)
    elif op in ("append", "horzcat", "vertcat"):
        st = getattr(f, "ctrl_dsys_" + op)(ct.byref(o), ct.byref(d[0]), ct.byref(d[1]), ar)
    elif op == "feedback":
        sign = -1.0
        if len(args) > 2:
            sign = float(np.asarray(args[2].val).ravel()[0])
        st = f.ctrl_dsys_feedback(ct.byref(o), ct.byref(d[0]), ct.byref(d[1]), ct.c_ssize_t(0), None,
                                  ct.c_ssize_t(0), None, ct.c_double(sign), ar)
    elif op == "lft":
        st = f.ctrl_dsys_lft(ct.byref(o), ct.byref(d[0]), ct.byref(d[1]), ct.c_ssize_t(-1),
                             ct.c_ssize_t(-1), ar)
    elif op in ("ss", "tf", "zpk"):
        st = f.ctrl_dsys_convert(ct.byref(o), ct.byref(d[0]), ct.c_int(CLS[op]), ar)
    elif op == "uminus":
        st = f.ctrl_dsys_uminus(ct.byref(o), ct.byref(d[0]), ar)
    elif op == "c2d":
        meth = str(args[2].val) if len(args) > 2 else "zoh"
        if d[0].s.cls != CLS_SS or meth not in ("zoh", "foh"):
            return None, "op"
        st = f.ctrl_dsys_c2d_frac(ct.byref(o), ct.byref(d[0]), ct.c_double(float(np.asarray(args[1].val).ravel()[0])),
                                  ct.c_int(meth == "foh"), ar)
    else:
        return None, "op"
    return o, st


def delays_of(o):
    ny, nu, ni = o.ny, o.nu, o.nint
    g = lambda p, n: np.array([p[i] for i in range(n)]) if p else np.zeros(n)  # noqa: E731
    return g(o.Ti, nu), g(o.To, ny), (g(o.Tio, ny * nu).reshape((ny, nu), order="F")
                                      if o.Tio else np.zeros((ny, nu))), g(o.tau, ni)


def ref_delays(x, ny, nu):
    Ti, To = vec(x.InputDelay, nu), vec(x.OutputDelay, ny)
    if x.cls == "ss":
        Tio = np.zeros((ny, nu))
        tau = np.atleast_1d(np.asarray(getattr(x, "InternalDelay", []), float)).ravel()
    else:
        Tio = (mat2(x.IODelay, ny, nu) if np.size(x.IODelay) > 1 else
               np.full((ny, nu), float(np.asarray(x.IODelay).ravel()[0]) if np.size(x.IODelay) else 0.0))
        tau = np.zeros(0)
    return Ti, To, Tio, tau


def order_of(L, o):
    if o.s.cls == CLS_SS:
        return o.s.ss.nx
    return L.L.ctrl_dsys_order(ct.byref(o), ct.byref(L.ar))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    ap.add_argument("--mat", default=os.path.join(ROOT, "matlab", "ref", "out", "ref_delay.mat"))
    ap.add_argument("-v", action="store_true")
    a = ap.parse_args()
    lib = Lib(a.lib)
    lib.L.ctrl_sys_order.restype = ct.c_ssize_t
    lib.L.ctrl_dsys_order.restype = ct.c_ssize_t
    m = sio.loadmat(a.mat, squeeze_me=True, struct_as_record=False)
    cases = m["cases"]
    models = {}
    for c in cases:
        o = c.out
        if c.ok and hasattr(o, "cls") and o.cls == "ss" and hasattr(o, "DelayModel") and hasattr(o.DelayModel, "A"):
            models[key(o)] = o.DelayModel
    named = {}
    for c in cases:
        p = c.id.split("/")
        if c.ok and len(p) == 4 and p[1] == "query" and p[3] == "getDelayModel":
            v = c.out.val
            named[p[2]] = v[0] if isinstance(v, np.ndarray) else v
    ops = ("mtimes", "series", "plus", "minus", "parallel", "append", "horzcat", "vertcat",
           "feedback", "lft", "ss", "tf", "zpk", "uminus", "c2d")
    n = npass = 0
    fails, notes = [], []
    for c in cases:
        if c.op not in ops or not (c.id.startswith("delay/ic") or c.id.startswith("delay/make") or
                                   c.id.startswith("delay/conv") or c.id.startswith("delay/query")):
            continue
        lib.reset()
        args = list(np.atleast_1d(c.args))
        if any(getattr(x, "kind", "") not in ("lti", "num") for x in args) and c.op != "c2d":
            continue        # constructors (ctrl_eval), not the C algebra
        try:
            B = Builder(lib, models, named)
            B.name = c.id.split("/")[2] if c.id.startswith("delay/conv/") else None
            o, st = run_op(lib, c.op, args, B)
        except (KeyError, NotImplementedError) as e:
            notes.append(f"{c.id}: skipped ({e})")
            continue
        if o is None:
            continue
        n += 1
        if not c.ok:
            if st != 0:
                npass += 1
            else:
                fails.append(f"{c.id}: MATLAB errors ({c.errid}), C succeeds")
            continue
        if st != 0:
            fails.append(f"{c.id}: C status {st}")
            continue
        x = c.out
        ny, nu = [int(v) for v in np.atleast_1d(x.size)[:2]]
        why = []
        if NAME[o.s.cls] != x.cls:
            why.append(f"class {NAME[o.s.cls]} / MATLAB {x.cls}")
        if (o.ny, o.nu) != (ny, nu):
            why.append(f"size {o.ny}x{o.nu} / {ny}x{nu}")
        else:
            Ti, To, Tio, tau = delays_of(o)
            rTi, rTo, rTio, rtau = ref_delays(x, ny, nu)
            if np.max(np.abs(Ti - rTi), initial=0) > 1e-12:
                why.append(f"InputDelay {Ti} / {rTi}")
            if np.max(np.abs(To - rTo), initial=0) > 1e-12:
                why.append(f"OutputDelay {To} / {rTo}")
            if np.max(np.abs(Tio - rTio), initial=0) > 1e-12:
                why.append(f"IODelay {Tio.tolist()} / {rTio.tolist()}")
            if len(tau) != len(rtau) or np.max(np.abs(np.sort(tau) - np.sort(rtau)), initial=0) > 1e-12:
                why.append(f"InternalDelay {tau} / {rtau}")
            elif np.max(np.abs(tau - rtau), initial=0) > 1e-12:
                notes.append(f"{c.id}: internal delay order {tau} / MATLAB {rtau}")
            nx = order_of(lib, o)
            if nx != int(x.order):
                why.append(f"order {nx} / {int(x.order)}")
            if hasattr(x, "fr") and np.size(x.fr_w):
                w = np.atleast_1d(np.asarray(x.fr_w, float))
                st2, H = lib.freqresp(o, w)
                R = np.asarray(x.fr).reshape((ny, nu, len(w)), order="F") if np.size(x.fr) else np.zeros((ny, nu, len(w)))
                e = np.max(np.abs(H - R)) / max(1.0, np.max(np.abs(R))) if R.size else 0.0
                if not e < 1e-9:
                    why.append(f"freq resp {e:.2e}")
        if why:
            fails.append(f"{c.id}: " + "; ".join(why))
        else:
            npass += 1
    print(f"ref_delay_check: {n} cases, {npass} pass, {len(fails)} FAIL")
    for f in fails:
        print("  FAIL", f)
    if a.v:
        for s in notes:
            print("  note", s)
    else:
        print(f"  ({len(notes)} notes, -v to list)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
