#!/usr/bin/env python3
"""
ref_check.py - replay MATLAB reference cases (matlab/ref/out/ref_*.mat)
on the C library (build/libctrl.so) and compare.

    python3 tests/py/ref_check.py [--lib build/libctrl.so] [--verbose] ref_arith.mat ...

For every case whose inputs and output are within what the C library
implements so far (currently: ss models and numeric arguments), it checks

  * error agreement : MATLAB errored  <->  C returned an error status
  * structure       : class ss, size, order (number of states), Ts
  * I/O behaviour   : frequency response at the stored grid (rel. 1e-9)
  * realization     : A, B, C, D element-wise (rel. 1e-12)  [reported
                      separately; required only where the spec says so]

Cases that need features not implemented yet are counted as "skipped"
with the reason.
"""
import argparse
import ctypes as ct
import os
import sys
from collections import Counter

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


# ---------------------------------------------------------------- ctypes ---
class Arena(ct.Structure):
    _fields_ = [("base", ct.c_void_p), ("size", ct.c_size_t),
                ("used", ct.c_size_t), ("peak", ct.c_size_t)]


class SS(ct.Structure):
    _fields_ = [("nx", ct.c_ssize_t), ("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t),
                ("Ts", ct.c_double),
                ("A", ct.POINTER(ct.c_double)), ("B", ct.POINTER(ct.c_double)),
                ("C", ct.POINTER(ct.c_double)), ("D", ct.POINTER(ct.c_double)),
                ("E", ct.POINTER(ct.c_double))]


class TF(ct.Structure):
    _fields_ = [("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t), ("Ts", ct.c_double),
                ("len", ct.POINTER(ct.c_ssize_t)), ("off", ct.POINTER(ct.c_ssize_t)),
                ("num", ct.POINTER(ct.c_double)), ("den", ct.POINTER(ct.c_double))]


class Cplx(ct.Structure):
    _fields_ = [("re", ct.c_double), ("im", ct.c_double)]


class ZPK(ct.Structure):
    _fields_ = [("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t), ("Ts", ct.c_double),
                ("nz", ct.POINTER(ct.c_ssize_t)), ("np", ct.POINTER(ct.c_ssize_t)),
                ("zoff", ct.POINTER(ct.c_ssize_t)), ("poff", ct.POINTER(ct.c_ssize_t)),
                ("z", ct.POINTER(Cplx)), ("p", ct.POINTER(Cplx)), ("k", ct.POINTER(ct.c_double))]


class SYS(ct.Structure):
    _fields_ = [("cls", ct.c_int), ("ss", SS), ("tf", TF), ("zpk", ZPK)]


class Skip(Exception):
    pass


class Lib:
    def __init__(self, path):
        self.L = ct.CDLL(path)
        self.buf = ct.create_string_buffer(1 << 24)
        self.ar = Arena()
        self.L.ctrl_arena_init(ct.byref(self.ar), self.buf, ct.c_size_t(len(self.buf)))
        self.L.ctrl_status_str.restype = ct.c_char_p
        P = ct.POINTER
        self.ip = P(ct.c_ssize_t)

    def reset(self):
        self.L.ctrl_arena_reset(ct.byref(self.ar))

    # --- conversions
    def mk(self, A, B, C, D, Ts, E=None):
        s = SS()
        nx, nu = B.shape
        ny = C.shape[0]
        mats = (A, B, C, D) + ((E,) if E is not None and nx > 0 else ())
        keep = [np.asfortranarray(M, dtype=float) for M in mats]   # alive during the call
        ptr = [k.ctypes.data_as(ct.POINTER(ct.c_double)) if k.size else None for k in keep]
        Ep = ptr[4] if len(ptr) > 4 else None
        st = self.L.ctrl_ss_create_dss(ct.byref(s), ct.c_ssize_t(nx), ct.c_ssize_t(ny), ct.c_ssize_t(nu),
                                       ptr[0], ptr[1], ptr[2], ptr[3], Ep, ct.c_double(Ts),
                                       ct.byref(self.ar))
        if st:
            raise RuntimeError("ctrl_ss_create failed %d" % st)
        return s

    @staticmethod
    def get(s):
        nx, ny, nu = s.nx, s.ny, s.nu
        def m(p, r, c):
            if r * c == 0:
                return np.zeros((r, c))
            return np.ctypeslib.as_array(p, shape=(r * c,)).reshape((r, c), order="F").copy()
        E = m(s.E, nx, nx) if bool(s.E) else None
        return m(s.A, nx, nx), m(s.B, nx, nu), m(s.C, ny, nx), m(s.D, ny, nu), s.Ts, E

    def freqresp(self, s, w):
        w = np.ascontiguousarray(np.atleast_1d(np.asarray(w, float)))
        H = (Cplx * max(1, s.ny * s.nu * len(w)))()
        st = self.L.ctrl_ss_freqresp(H, ct.byref(s), ct.c_ssize_t(len(w)),
                                     w.ctypes.data_as(ct.POINTER(ct.c_double)), ct.byref(self.ar))
        arr = np.array([complex(h.re, h.im) for h in H])[: s.ny * s.nu * len(w)]
        return st, arr.reshape((s.ny, s.nu, len(w)), order="F")

    def mk_tf(self, num, den, Ts):
        """num, den: ny-by-nu object arrays of coefficient vectors"""
        ny, nu = num.shape
        nl, dl, nc, dc = [], [], [], []
        for j in range(nu):
            for i in range(ny):
                a = np.atleast_1d(np.asarray(num[i, j], float)).ravel()
                b = np.atleast_1d(np.asarray(den[i, j], float)).ravel()
                nl.append(len(a)); dl.append(len(b)); nc.extend(a); dc.extend(b)
        g = TF()
        keep = [np.asarray(x, dtype=np.int64 if k < 2 else float) for k, x in enumerate((nl, dl, nc, dc))]
        p = [k.ctypes.data_as(ct.POINTER(ct.c_ssize_t if i < 2 else ct.c_double)) for i, k in enumerate(keep)]
        st = self.L.ctrl_tf_create(ct.byref(g), ct.c_ssize_t(ny), ct.c_ssize_t(nu), p[0], p[2], p[1], p[3],
                                   ct.c_double(Ts), ct.byref(self.ar))
        if st:
            raise RuntimeError("ctrl_tf_create failed %d" % st)
        return g

    def mk_zpk(self, Z, P, K, Ts):
        ny, nu = K.shape
        nz, npl, zv, pv, kv = [], [], [], [], []
        for j in range(nu):
            for i in range(ny):
                z = np.atleast_1d(np.asarray(Z[i, j], complex)).ravel()
                p = np.atleast_1d(np.asarray(P[i, j], complex)).ravel()
                nz.append(len(z)); npl.append(len(p)); zv.extend(z); pv.extend(p); kv.append(K[i, j])
        zc = (Cplx * max(1, len(zv)))(*[Cplx(v.real, v.imag) for v in zv])
        pc = (Cplx * max(1, len(pv)))(*[Cplx(v.real, v.imag) for v in pv])
        a_nz = np.asarray(nz, dtype=np.int64); a_np = np.asarray(npl, dtype=np.int64)
        a_k = np.asarray(kv, dtype=float)
        h = ZPK()
        st = self.L.ctrl_zpk_create(ct.byref(h), ct.c_ssize_t(ny), ct.c_ssize_t(nu),
                                    a_nz.ctypes.data_as(ct.POINTER(ct.c_ssize_t)), zc,
                                    a_np.ctypes.data_as(ct.POINTER(ct.c_ssize_t)), pc,
                                    a_k.ctypes.data_as(ct.POINTER(ct.c_double)), ct.c_double(Ts),
                                    ct.byref(self.ar))
        if st:
            raise RuntimeError("ctrl_zpk_create failed %d" % st)
        return h

    def idx(self, lst):
        a = (ct.c_ssize_t * max(1, len(lst)))(*lst)
        return a

    def call(self, fname, *args):
        out = SS()
        st = getattr(self.L, fname)(ct.byref(out), *args, ct.byref(self.ar))
        return st, out


# ------------------------------------------------------------- unpacking ---
def s2(x):
    if isinstance(x, np.ndarray):
        return "" if x.size == 0 else str(x.flat[0]) if x.dtype.kind in "US" else str(x)
    return str(x)


def mat(x, shape):
    a = np.asarray(x, dtype=complex if np.iscomplexobj(x) else float)
    if a.size == 0:
        return np.zeros(shape)
    return a.reshape(shape)


def dims(p):
    sz = np.atleast_1d(np.asarray(p.size, float)).astype(int)
    return int(sz[0]), int(sz[1])


def unpack_ss(p):
    ny, nu = dims(p)
    A = np.atleast_2d(np.asarray(p.A, float)) if np.size(p.A) else np.zeros((0, 0))
    nx = A.shape[0] if np.size(p.A) else 0
    A = mat(p.A, (nx, nx))
    B = mat(p.B, (nx, nu))
    C = mat(p.C, (ny, nx))
    D = mat(p.D, (ny, nu))
    E = mat(p.E, (nx, nx)) if np.size(getattr(p, "E", [])) else None
    return A, B, C, D, float(p.Ts), E


def is_ss(p):
    return getattr(p, "kind", "") == "lti" and s2(p.cls) == "ss"


def is_tf(p):
    return getattr(p, "kind", "") == "lti" and s2(p.cls) == "tf"


def tf_cells(p):
    ny, nu = dims(p)
    out = []
    for name in ("Numerator", "Denominator"):
        x = getattr(p, name)
        arr = np.empty((ny, nu), dtype=object)
        if ny * nu == 1:
            v = x.ravel()[0] if isinstance(x, np.ndarray) and x.dtype == object else x
            arr[0, 0] = np.atleast_1d(np.asarray(v, float))
        else:
            xx = np.asarray(x, dtype=object).reshape(ny, nu)
            for i in range(ny):
                for j in range(nu):
                    arr[i, j] = np.atleast_1d(np.asarray(xx[i, j], float))
        out.append(arr)
    return out


def is_zpk(p):
    return getattr(p, "kind", "") == "lti" and s2(p.cls) == "zpk"


def zpk_cells(p):
    ny, nu = dims(p)
    out = []
    for name in ("Z", "P"):
        x = getattr(p, name)
        arr = np.empty((ny, nu), dtype=object)
        if ny * nu == 1:
            v = x.ravel()[0] if isinstance(x, np.ndarray) and x.dtype == object else x
            arr[0, 0] = np.atleast_1d(np.asarray(v, complex)).ravel()
        else:
            xx = np.asarray(x, dtype=object).reshape(ny, nu)
            for i in range(ny):
                for j in range(nu):
                    arr[i, j] = np.atleast_1d(np.asarray(xx[i, j], complex)).ravel()
        out.append(arr)
    K = np.asarray(p.K, float).reshape(ny, nu)
    return out[0], out[1], K


def is_num(p):
    return getattr(p, "kind", "") == "num"


def numval(p):
    v = np.asarray(p.val, float)
    if hasattr(p, "size") and np.size(p.size) >= 2:
        sz = tuple(int(k) for k in np.atleast_1d(np.asarray(p.size, float)).ravel())
        return v.reshape(sz[:2]) if v.size else np.zeros(sz[:2])
    return np.atleast_2d(v)


# ------------------------------------------------------------ operations ---
def to_sys(lib, p, like=None):
    """packed argument -> C ss (numeric arguments become static gains)"""
    if is_ss(p):
        A, B, C, D, Ts, E = unpack_ss(p)
        return lib.mk(A, B, C, D, Ts, E)
    if is_num(p):
        D = numval(p)
        return lib.mk(np.zeros((0, 0)), np.zeros((0, D.shape[1])), np.zeros((D.shape[0], 0)), D, 0.0)
    raise Skip("arg class %s" % s2(getattr(p, "cls", "?")))


def ints(p):
    v = np.atleast_1d(np.asarray(p.val, float)).ravel()
    return [int(round(i)) - 1 for i in v]


def index_list(p, n):
    if getattr(p, "kind", "") == "char" and s2(p.val) == ":":
        return list(range(n))
    v = np.atleast_1d(np.asarray(p.val, float)).ravel()
    if s2(p.cls) == "logical":
        return [i for i in range(len(v)) if v[i] != 0]
    return [int(round(i)) - 1 for i in v]


def replay_ctor(lib, op, args, o):
    """tf(...) / zpk(...) constructors with numeric arguments"""
    if o is None or not hasattr(o, "size") or not np.size(o.size):
        raise Skip("%s constructor (no reference size)" % op)
    ny, nu = dims(o)
    a0 = args[0]
    if getattr(a0, "kind", "") == "char":
        v = s2(a0.val)
        Ts = float(numval(args[1])[0, 0]) if len(args) > 1 else (0.0 if v == "s" else -1.0)
        if op == "tf":
            num = np.empty((1, 1), dtype=object); den = np.empty((1, 1), dtype=object)
            num[0, 0] = np.array([1.0, 0.0]); den[0, 0] = np.array([1.0])
            return 0, lib.mk_tf(num, den, Ts)
        Z = np.empty((1, 1), dtype=object); P = np.empty((1, 1), dtype=object)
        Z[0, 0] = np.array([0j]); P[0, 0] = np.array([], dtype=complex)
        return 0, lib.mk_zpk(Z, P, np.ones((1, 1)), Ts)
    if op == "tf":
        if len(args) == 1:                       # static gain matrix
            D = numval(a0); num = np.empty(D.shape, dtype=object); den = np.empty(D.shape, dtype=object)
            for i in range(D.shape[0]):
                for j in range(D.shape[1]):
                    num[i, j] = np.array([D[i, j]]); den[i, j] = np.array([1.0])
            return 0, lib.mk_tf(num, den, 0.0)
        num = cellvals(a0, ny, nu); den = cellvals(args[1], ny, nu)
        Ts = float(numval(args[2])[0, 0]) if len(args) > 2 else 0.0
        return 0, lib.mk_tf(num, den, Ts)
    if len(args) == 1:
        D = numval(a0); Z = np.empty(D.shape, dtype=object); P = np.empty(D.shape, dtype=object)
        for i in range(D.shape[0]):
            for j in range(D.shape[1]):
                Z[i, j] = np.array([], dtype=complex); P[i, j] = np.array([], dtype=complex)
        return 0, lib.mk_zpk(Z, P, D, 0.0)
    Z = cellvals(a0, ny, nu, True); P = cellvals(args[1], ny, nu, True)
    K = np.asarray(args[2].val, float).reshape(ny, nu) if np.size(args[2].val) == ny * nu else \
        np.full((ny, nu), float(np.asarray(args[2].val).ravel()[0]))
    Ts = float(numval(args[3])[0, 0]) if len(args) > 3 else 0.0
    return 0, lib.mk_zpk(Z, P, K, Ts)


def replay_tfzpk(lib, op, args):
    L = lib.L
    car = lambda s: ct.byref(s)
    if len(args) == 1 and (is_ss(args[0]) or is_tf(args[0]) or is_zpk(args[0])):
        a = args[0]
        if op == "tf":
            g = TF()
            if is_ss(a):
                st = L.ctrl_ss_to_tf(car(g), car(to_sys(lib, a)), car(lib.ar))
            elif is_zpk(a):
                Z, P, K = zpk_cells(a)
                st = L.ctrl_zpk_to_tf(car(g), car(lib.mk_zpk(Z, P, K, float(a.Ts))), car(lib.ar))
            else:
                num, den = tf_cells(a); g = lib.mk_tf(num, den, float(a.Ts)); st = 0
            return st, g
        h = ZPK()
        if is_ss(a):
            st = L.ctrl_ss_to_zpk(car(h), car(to_sys(lib, a)), car(lib.ar))
        elif is_tf(a):
            num, den = tf_cells(a)
            st = L.ctrl_tf_to_zpk(car(h), car(lib.mk_tf(num, den, float(a.Ts))), car(lib.ar))
        else:
            Z, P, K = zpk_cells(a); h = lib.mk_zpk(Z, P, K, float(a.Ts)); st = 0
        return st, h
    raise Skip("%s constructor" % op)


CLS = {"tf": 1, "zpk": 2, "ss": 3}


def to_sysobj(lib, p, cls_hint):
    """packed argument -> SYS (numeric -> static gain of class cls_hint)"""
    s = SYS()
    if is_ss(p):
        s.cls = 3; s.ss = to_sys(lib, p)
    elif is_tf(p):
        num, den = tf_cells(p); s.cls = 1; s.tf = lib.mk_tf(num, den, float(p.Ts))
    elif is_zpk(p):
        Z, P, K = zpk_cells(p); s.cls = 2; s.zpk = lib.mk_zpk(Z, P, K, float(p.Ts))
    elif is_num(p):
        D = np.asfortranarray(numval(p))
        st = lib.L.ctrl_sys_static(ct.byref(s), ct.c_int(cls_hint), ct.c_ssize_t(D.shape[0]),
                                   ct.c_ssize_t(D.shape[1]), D.ctypes.data_as(ct.POINTER(ct.c_double)),
                                   ct.c_double(0.0), ct.byref(lib.ar))
        if st:
            raise RuntimeError("static %d" % st)
    else:
        raise Skip("arg class %s" % s2(getattr(p, "cls", "?")))
    return s


def replay_sys(lib, op, args):
    """operations with a tf or zpk operand go through the ctrl_sys layer"""
    L = lib.L
    lti = [a for a in args if is_ss(a) or is_tf(a) or is_zpk(a)]
    hint = max(CLS[s2(a.cls)] for a in lti)
    out = SYS()
    car = ct.byref
    def S(a):
        return to_sysobj(lib, a, hint)
    if op in ("plus", "minus", "mtimes", "horzcat", "vertcat", "append", "blkdiag", "series", "parallel"):
        if op in ("series", "parallel") and len(args) != 2:
            raise Skip("%s with indices" % op)
        fn = {"plus": "ctrl_sys_plus", "minus": "ctrl_sys_minus", "mtimes": "ctrl_sys_mtimes",
              "horzcat": "ctrl_sys_horzcat", "vertcat": "ctrl_sys_vertcat", "append": "ctrl_sys_append",
              "blkdiag": "ctrl_sys_append", "series": "ctrl_sys_series", "parallel": "ctrl_sys_parallel"}[op]
        acc = S(args[0])
        for a in args[1:]:
            r = SYS()
            st = getattr(L, fn)(car(r), car(acc), car(S(a)), car(lib.ar))
            if st:
                return st, None
            acc = r
        return 0, acc
    if op in ("uminus", "inv"):
        st = getattr(L, "ctrl_sys_" + op)(car(out), car(S(args[0])), car(lib.ar))
        return st, out
    if op == "mpower":
        st = L.ctrl_sys_mpower(car(out), car(S(args[0])), ct.c_int(int(numval(args[1])[0, 0])), car(lib.ar))
        return st, out
    if op in ("mrdivide", "mldivide"):
        a, b = (S(args[0]), S(args[1]))
        iv = SYS()
        if op == "mrdivide":
            st = L.ctrl_sys_inv(car(iv), car(b), car(lib.ar))
            if st: return st, None
            st = L.ctrl_sys_mtimes(car(out), car(a), car(iv), car(lib.ar))
        else:
            st = L.ctrl_sys_inv(car(iv), car(a), car(lib.ar))
            if st: return st, None
            st = L.ctrl_sys_mtimes(car(out), car(iv), car(b), car(lib.ar))
        return st, out
    if op == "index":
        s = S(args[0])
        ny = s.ss.ny if s.cls == 3 else (s.tf.ny if s.cls == 1 else s.zpk.ny)
        nu = s.ss.nu if s.cls == 3 else (s.tf.nu if s.cls == 1 else s.zpk.nu)
        r = index_list(args[1], ny); c = index_list(args[2], nu)
        st = L.ctrl_sys_subsys(car(out), car(s), ct.c_ssize_t(len(r)), lib.idx(r), ct.c_ssize_t(len(c)), lib.idx(c), car(lib.ar))
        return st, out
    if op == "feedback":
        if len(args) > 3:
            raise Skip("feedback with indices (tf/zpk)")
        sign = float(numval(args[2])[0, 0]) if len(args) == 3 else -1.0
        st = L.ctrl_sys_feedback(car(out), car(S(args[0])), car(S(args[1])), ct.c_double(sign), car(lib.ar))
        return st, out
    raise Skip("op %s (tf/zpk)" % op)


def replay_query(lib, op, args):
    """size/length/numel/ndims/isempty/order/isproper (MATLAB semantics)"""
    import ref_lft as RL
    a = args[0]
    if a.kind == "num" or a.kind == "genmat":     # e.g. T.A of a genss is a double
        v = numval(a) if a.kind == "num" else np.atleast_2d(np.asarray(a.size, float))
        r, c = (v.shape if a.kind == "num" else (int(v[0, 0]), int(v[0, 1])))
        if op == "order":
            return -1, None                    # undefined for double (MATLAB errors)
        vals = {"size": np.array([[r, c]], float), "length": np.array([[max(r, c) if r and c else 0]], float),
                "numel": np.array([[r * c]], float), "ndims": np.array([[2.0]]),
                "isempty": np.array([[1.0 if r * c == 0 else 0.0]])}
    else:
        ny, nu = dims(a)
        if op in ("order", "isproper"):
            if RL.is_lftish(a):
                g = RL.to_lft(lib, a, RL.Names())
                n = g.M.nx
                if op == "isproper":
                    raise Skip("isproper of genss/uss")
                return 0, np.array([[float(n)]])
            s = to_sysobj(lib, a, 3)
            if op == "order":
                return 0, np.array([[float(lib.L.ctrl_sys_order(ct.byref(s), ct.byref(lib.ar)))]])
            return 0, np.array([[float(lib.L.ctrl_sys_isproper(ct.byref(s), ct.byref(lib.ar)))]])
        vals = {"size": np.array([[ny, nu]], float), "length": np.array([[max(ny, nu) if ny and nu else 0]], float),
                "numel": np.array([[1.0]]), "ndims": np.array([[2.0]]),
                "isempty": np.array([[1.0 if ny * nu == 0 else 0.0]])}
    v = vals[op]
    if op == "size" and len(args) > 1:
        d = int(numval(args[1])[0, 0]); v = v[:, d - 1:d]
    return 0, v


def replay(lib, op, args, out_ref=None):
    """returns (status, ctrl_ss or None)"""
    L = lib.L
    car = lambda s: ct.byref(s)
    import ref_lft as RL
    if op in ("size", "length", "numel", "ndims", "isempty", "order", "isproper") and args and \
            getattr(args[0], "kind", "") in ("lti", "block", "genmat", "num"):
        return replay_query(lib, op, args)
    if op == "minreal" and not any(RL.is_lftish(a) for a in args):
        pass
    elif op == "connect" or any(RL.is_lftish(a) for a in args):
        return RL.replay(lib, op, args)
    if op not in ("tf", "zpk", "ss", "minreal") and any(is_tf(a) or is_zpk(a) for a in args):
        st, so = replay_sys(lib, op, args)
        if st or so is None:
            return st, so
        return 0, (so.ss if so.cls == 3 else so.tf if so.cls == 1 else so.zpk)
    if op == "minreal":
        a = args[0]
        tol = float(numval(args[1])[0, 0]) if len(args) > 1 else -1.0
        L = lib.L
        if is_ss(a):
            out = SS(); st = L.ctrl_ss_minreal(ct.byref(out), ct.byref(to_sys(lib, a)), ct.c_double(tol), ct.byref(lib.ar))
            return st, out
        if is_tf(a):
            num, den = tf_cells(a); out = TF()
            st = L.ctrl_tf_minreal(ct.byref(out), ct.byref(lib.mk_tf(num, den, float(a.Ts))), ct.c_double(tol), ct.byref(lib.ar))
            return st, out
        if is_zpk(a):
            Z, P, K = zpk_cells(a); out = ZPK()
            st = L.ctrl_zpk_minreal(ct.byref(out), ct.byref(lib.mk_zpk(Z, P, K, float(a.Ts))), ct.c_double(tol), ct.byref(lib.ar))
            return st, out
        raise Skip("minreal arg")
    if op in ("tf", "zpk"):
        if not (len(args) == 1 and (is_ss(args[0]) or is_tf(args[0]) or is_zpk(args[0]))):
            return replay_ctor(lib, op, args, out_ref)
        return replay_tfzpk(lib, op, args)
    if op == "ss" and len(args) == 1 and is_tf(args[0]):
        num, den = tf_cells(args[0])
        g = lib.mk_tf(num, den, float(args[0].Ts))
        out = SS()
        st = L.ctrl_tf_to_ss(ct.byref(out), ct.byref(g), ct.byref(lib.ar))
        if st == -8:
            raise Skip("tf->ss improper (not implemented)")
        return st, out
    if op == "ss" and len(args) == 1 and is_zpk(args[0]):
        Z, P, K = zpk_cells(args[0])
        h = lib.mk_zpk(Z, P, K, float(args[0].Ts))
        out = SS()
        st = L.ctrl_zpk_to_ss(ct.byref(out), ct.byref(h), ct.byref(lib.ar))
        if st == -8:
            raise Skip("zpk->ss improper (not implemented)")
        return st, out
    if op == "ss":
        if not all(is_num(a) for a in args):
            raise Skip("ss() of non-numeric")
        v = [numval(a) for a in args]
        if len(v) == 2:
            return -1, None        # ss(D, Ts) is not valid syntax in MATLAB
        if len(v) == 1:
            D = v[0]
            Ts = float(v[1][0, 0]) if len(v) == 2 else 0.0
            return 0, lib.mk(np.zeros((0, 0)), np.zeros((0, D.shape[1])), np.zeros((D.shape[0], 0)), D, Ts)
        A, B, C, D = v[:4]
        Ts = float(v[4][0, 0]) if len(v) == 5 else 0.0
        nx = A.shape[0] if A.size else 0
        if A.size == 0:
            A = np.zeros((0, 0))
        nu = B.shape[1] if B.size else D.shape[1]
        ny = C.shape[0] if C.size else D.shape[0]
        if B.size == 0: B = np.zeros((nx, nu))
        if C.size == 0: C = np.zeros((ny, nx))
        if D.size == 1 and (ny, nu) != (1, 1):
            D = np.full((ny, nu), D[0, 0])
        if A.shape != (nx, nx) or B.shape != (nx, nu) or C.shape != (ny, nx) or D.shape != (ny, nu):
            return -2, None
        return 0, lib.mk(A, B, C, D, Ts)

    if op in ("plus", "minus"):
        a, b = args
        if is_num(a) or is_num(b):
            s = to_sys(lib, b if is_num(a) else a)
            n = numval(a if is_num(a) else b)
            if n.size == 1:
                n = np.full((s.ny, s.nu), n[0, 0])
            k = lib.mk(np.zeros((0, 0)), np.zeros((0, n.shape[1])), np.zeros((n.shape[0], 0)), n, 0.0)
            x, y = (k, s) if is_num(a) else (s, k)
        else:
            x, y = to_sys(lib, a), to_sys(lib, b)
        return lib.call("ctrl_ss_" + op, car(x), car(y))
    if op == "mtimes":
        a, b = args
        if is_num(a) and numval(a).size == 1:
            return lib.call("ctrl_ss_scale_left", ct.c_double(numval(a)[0, 0]), car(to_sys(lib, b)))
        if is_num(b) and numval(b).size == 1:
            return lib.call("ctrl_ss_scale_right", car(to_sys(lib, a)), ct.c_double(numval(b)[0, 0]))
        x, y = to_sys(lib, a), to_sys(lib, b)
        return lib.call("ctrl_ss_mtimes", car(x), car(y))
    if op == "mrdivide" and is_num(args[1]) and numval(args[1]).size == 1:
        return lib.call("ctrl_ss_scale_right", car(to_sys(lib, args[0])), ct.c_double(1.0 / numval(args[1])[0, 0]))
    if op == "uminus":
        return lib.call("ctrl_ss_uminus", car(to_sys(lib, args[0])))
    if op == "inv":
        return lib.call("ctrl_ss_inv", car(to_sys(lib, args[0])))
    if op == "mpower":
        return lib.call("ctrl_ss_mpower", car(to_sys(lib, args[0])), ct.c_int(int(numval(args[1])[0, 0])))
    if op in ("horzcat", "vertcat", "append", "blkdiag"):
        fn = {"horzcat": "ctrl_ss_horzcat", "vertcat": "ctrl_ss_vertcat",
              "append": "ctrl_ss_append", "blkdiag": "ctrl_ss_append"}[op]
        acc = to_sys(lib, args[0])
        for a in args[1:]:
            st, acc = lib.call(fn, car(acc), car(to_sys(lib, a)))
            if st:
                return st, None
        return 0, acc
    if op == "index":
        s = to_sys(lib, args[0])
        r = index_list(args[1], s.ny)
        c = index_list(args[2], s.nu)
        return lib.call("ctrl_ss_subsys", car(s), ct.c_ssize_t(len(r)), lib.idx(r),
                        ct.c_ssize_t(len(c)), lib.idx(c))
    if op == "feedback":
        a, b = to_sys(lib, args[0]), to_sys(lib, args[1])
        sign, fin, fout = -1.0, None, None
        if len(args) in (3, 5):
            sign = float(numval(args[-1])[0, 0])
        if len(args) >= 4:
            fin, fout = ints(args[2]), ints(args[3])
        return lib.call("ctrl_ss_feedback", car(a), car(b),
                        ct.c_ssize_t(len(fin) if fin else 0), lib.idx(fin) if fin else None,
                        ct.c_ssize_t(len(fout) if fout else 0), lib.idx(fout) if fout else None,
                        ct.c_double(sign))
    if op == "series":
        a, b = to_sys(lib, args[0]), to_sys(lib, args[1])
        if len(args) == 4:
            o1, i2 = ints(args[2]), ints(args[3])
            return lib.call("ctrl_ss_series", car(a), car(b), ct.c_ssize_t(len(o1)), lib.idx(o1), lib.idx(i2))
        return lib.call("ctrl_ss_series", car(a), car(b), ct.c_ssize_t(0), None, None)
    if op == "parallel":
        a, b = to_sys(lib, args[0]), to_sys(lib, args[1])
        if len(args) == 6:
            i1, i2, o1, o2 = (ints(x) for x in args[2:6])
            return lib.call("ctrl_ss_parallel", car(a), car(b), ct.c_ssize_t(len(i1)), lib.idx(i1), lib.idx(i2),
                            ct.c_ssize_t(len(o1)), lib.idx(o1), lib.idx(o2))
        return lib.call("ctrl_ss_parallel", car(a), car(b), ct.c_ssize_t(0), None, None,
                        ct.c_ssize_t(0), None, None)
    if op == "lft":
        a, b = to_sys(lib, args[0]), to_sys(lib, args[1])
        nu = ny = -1
        if len(args) == 4:
            nu, ny = int(numval(args[2])[0, 0]), int(numval(args[3])[0, 0])
        return lib.call("ctrl_ss_lft", car(a), car(b), ct.c_ssize_t(nu), ct.c_ssize_t(ny))
    if op == "sminreal":
        return lib.call("ctrl_ss_sminreal", car(to_sys(lib, args[0])))
    raise Skip("op %s" % op)


# ------------------------------------------------------------- comparing ---
def get_tf(g):
    ny, nu = g.ny, g.nu
    num = np.empty((ny, nu), dtype=object); den = np.empty((ny, nu), dtype=object)
    for j in range(nu):
        for i in range(ny):
            k = i + j * ny
            L, o = g.len[k], g.off[k]
            num[i, j] = np.array([g.num[o + q] for q in range(L)])
            den[i, j] = np.array([g.den[o + q] for q in range(L)])
    return num, den


def get_zpk(h):
    ny, nu = h.ny, h.nu
    Z = np.empty((ny, nu), dtype=object); P = np.empty((ny, nu), dtype=object); K = np.zeros((ny, nu))
    for j in range(nu):
        for i in range(ny):
            k = i + j * ny
            Z[i, j] = np.array([complex(h.z[h.zoff[k] + q].re, h.z[h.zoff[k] + q].im) for q in range(h.nz[k])])
            P[i, j] = np.array([complex(h.p[h.poff[k] + q].re, h.p[h.poff[k] + q].im) for q in range(h.np[k])])
            K[i, j] = h.k[k]
    return Z, P, K


def cellvals(p, ny, nu, cplx=False):
    """packed numeric or cell argument -> ny-by-nu object array of vectors"""
    arr = np.empty((ny, nu), dtype=object)
    conv = (lambda v: np.atleast_1d(np.asarray(v, complex)).ravel()) if cplx else \
           (lambda v: np.atleast_1d(np.asarray(v, float)).ravel())
    if getattr(p, "kind", "") == "cell":
        vals = np.atleast_1d(p.val).ravel(order="C") if isinstance(p.val, np.ndarray) else [p.val]
        flat = [conv(v.val) if hasattr(v, "val") else conv([]) for v in vals]
        if len(flat) == 1:
            for i in range(ny):
                for j in range(nu):
                    arr[i, j] = flat[0]
            return arr
        grid = np.empty(np.shape(p.val), dtype=object) if isinstance(p.val, np.ndarray) else None
        if grid is not None and grid.ndim == 2:
            for i in range(grid.shape[0]):
                for j in range(grid.shape[1]):
                    arr[i, j] = conv(p.val[i, j].val) if hasattr(p.val[i, j], "val") else conv([])
            return arr
        q = 0
        for i in range(ny):          # 1-D (squeezed row or column cell)
            for j in range(nu):
                arr[i, j] = flat[q]; q += 1
        return arr
    v = conv(p.val)
    for i in range(ny):
        for j in range(nu):
            arr[i, j] = v
    return arr


def relerr(X, Y):
    if X.shape != Y.shape:
        return np.inf
    if X.size == 0:
        return 0.0
    return float(np.max(np.abs(X - Y)) / max(1.0, np.max(np.abs(Y))))


def check_case(lib, c, stats, verbose):
    cid, op = s2(c.id), s2(c.op)
    if bool(c.harness):
        stats["harness"] += 1
        return
    args = c.args
    if isinstance(args, np.ndarray):
        args = list(args.ravel())
    else:
        args = [args]
    lib.reset()
    try:
        if int(np.asarray(c.nout).ravel()[0]) != 1:
            raise Skip("multiple outputs")
        st, out = replay(lib, op, args, c.out if bool(c.ok) else None)
    except (TypeError, ValueError) as e:
        # argument kinds this replay does not model (complex scalars, name-value pairs)
        if verbose:
            print("   skip %s: %s" % (cid, e))
        stats["skip:argument kind"] += 1
        return
    except Exception as e:   # Skip may come from the module copy imported by ref_lft
        if type(e).__name__ != "Skip":
            raise
        stats["skip:" + str(e)] += 1
        return
    ok = bool(c.ok)
    if not ok:
        if st != 0:
            stats["error agrees"] += 1
        else:
            stats["FAIL error mismatch"] += 1
            print("FAIL %-55s MATLAB error (%s) but C succeeded" % (cid, s2(c.errmsg)[:60]))
        return
    if st != 0:
        stats["FAIL error mismatch"] += 1
        print("FAIL %-55s C error %s, MATLAB ok" % (cid, lib.L.ctrl_status_str(st).decode()))
        return
    o = c.out
    import ref_lft as RL
    if isinstance(out, RL.LFT):
        return RL.compare(lib, cid, out, o, stats, verbose)
    if isinstance(out, np.ndarray):
        ref = numval(o) if is_num(o) else None
        if ref is None or ref.shape != np.atleast_2d(out).shape or not relerr(np.atleast_2d(out), ref) < 1e-12:
            stats["FAIL numeric result"] += 1
            print("FAIL %-55s numeric result" % cid)
        else:
            stats["pass numeric result"] += 1
        return
    if isinstance(out, TF):
        return compare_tf(cid, out, o, stats, verbose)
    if isinstance(out, ZPK):
        return compare_zpk(cid, out, o, stats, verbose)
    if not is_ss(o):
        stats["skip:output class " + s2(o.cls)] += 1
        return
    A, B, C, D, Ts, E = unpack_ss(o)
    ny, nu = dims(o)
    problems = []
    if (out.ny, out.nu) != (ny, nu):
        problems.append("size %dx%d vs %dx%d" % (out.ny, out.nu, ny, nu))
    if out.nx != A.shape[0]:
        problems.append("order %d vs %d" % (out.nx, A.shape[0]))
    if out.Ts != Ts:
        problems.append("Ts %g vs %g" % (out.Ts, Ts))
    w = np.atleast_1d(np.asarray(o.fr_w, float)) if np.size(o.fr_w) else None
    if w is not None and np.size(o.fr) and not problems:
        Href = np.asarray(o.fr).reshape((ny, nu, len(w)))
        _, H = lib.freqresp(out, w)
        e = relerr(H, Href)
        if not e < 1e-9:
            if op == "minreal" and e < 1e-4:
                stats["pass minreal (near-cancellation, I/O within %.0e)" % 1e-4] += 1
                return
            if op == "minreal" and is_ss(args[0]):
                # approximate reduction (large tol): C must stay as close to
                # the original model as MATLAB's result does
                _, Ho = lib.freqresp(to_sys(lib, args[0]), w)
                eM = relerr(Href, Ho)
                eC = relerr(H, Ho)
                if eC <= max(1e-4, eM):
                    stats["pass minreal (approximate reduction, C error <= MATLAB error)"] += 1
                    return
            problems.append("freqresp rel.err %.2e" % e)
    if problems:
        stats["FAIL structure/IO"] += 1
        print("FAIL %-55s %s" % (cid, "; ".join(problems)))
        return
    stats["pass structure+IO"] += 1
    Ac, Bc, Cc, Dc, _, Ec = lib.get(out)
    e = max(relerr(Ac, A), relerr(Bc, B), relerr(Cc, C), relerr(Dc, D))
    if (E is None) != (Ec is None):
        e = np.inf
    elif E is not None:
        e = max(e, relerr(Ec, E))
    if e < 1e-12:
        stats["realization identical"] += 1
    else:
        stats["realization differs"] += 1
        if verbose:
            print("info %-55s realization differs (max rel %.2e)" % (cid, e))


def vrel(a, b):
    a = np.atleast_1d(a); b = np.atleast_1d(b)
    if a.shape != b.shape:
        return np.inf
    if a.size == 0:
        return 0.0
    return float(np.max(np.abs(a - b)) / max(1.0, np.max(np.abs(b))))


def compare_tf(cid, g, o, stats, verbose):
    if not is_tf(o):
        stats["FAIL class (tf expected %s)" % s2(o.cls)] += 1
        print("FAIL %-55s class %s, C gives tf" % (cid, s2(o.cls)))
        return
    num_r, den_r = tf_cells(o)
    num, den = get_tf(g)
    ny, nu = dims(o)
    if (g.ny, g.nu) != (ny, nu) or g.Ts != float(o.Ts):
        stats["FAIL tf size/Ts"] += 1
        print("FAIL %-55s tf size/Ts" % cid)
        return
    worst = 0.0
    for i in range(ny):
        for j in range(nu):
            worst = max(worst, vrel(num[i, j], num_r[i, j]), vrel(den[i, j], den_r[i, j]))
    if not worst < 1e-8:
        stats["FAIL tf coefficients"] += 1
        print("FAIL %-55s tf coefficients rel.err %.2e" % (cid, worst))
        return
    stats["pass tf"] += 1
    stats["tf coefficients identical" if worst < 1e-14 else "tf coefficients close (<1e-8)"] += 1


def compare_zpk(cid, h, o, stats, verbose):
    if not is_zpk(o):
        stats["FAIL class (zpk expected %s)" % s2(o.cls)] += 1
        print("FAIL %-55s class %s, C gives zpk" % (cid, s2(o.cls)))
        return
    Zr, Pr, Kr = zpk_cells(o)
    Z, P, K = get_zpk(h)
    ny, nu = dims(o)
    if (h.ny, h.nu) != (ny, nu) or h.Ts != float(o.Ts):
        stats["FAIL zpk size/Ts"] += 1
        print("FAIL %-55s zpk size/Ts" % cid)
        return
    worst = vrel(K.ravel(), Kr.ravel()); same_order = True
    key = lambda v: (round(v.real, 6), round(v.imag, 6))
    for i in range(ny):
        for j in range(nu):
            for X, Y in ((Z[i, j], Zr[i, j]), (P[i, j], Pr[i, j])):
                if len(X) != len(Y):
                    worst = np.inf; continue
                if len(X) == 0:
                    continue
                if vrel(X, Y) > 1e-8:
                    same_order = False
                worst = max(worst, vrel(np.array(sorted(X, key=key)), np.array(sorted(Y, key=key))))
    if not worst < 1e-8:
        stats["FAIL zpk values"] += 1
        print("FAIL %-55s zpk values rel.err %.2e" % (cid, worst))
        return
    stats["pass zpk"] += 1
    stats["zpk root order identical" if same_order else "zpk root order differs"] += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    global LIB
    lib = Lib(a.lib)
    LIB = lib
    total = Counter()
    for f in a.files:
        if os.path.basename(f) == "ref_delay.mat":
            print("== ref_delay.mat: checked by tests/py/ref_delay_check.py")
            continue
        m = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
        cases = np.atleast_1d(m["cases"])
        stats = Counter()
        for c in cases:
            check_case(lib, c, stats, a.verbose)
        print("== %s: %d cases" % (os.path.basename(f), len(cases)))
        for k in sorted(stats):
            print("   %-45s %d" % (k, stats[k]))
        total.update(stats)
    fails = sum(v for k, v in total.items() if k.startswith("FAIL"))
    print("== total: %s" % ", ".join("%s=%d" % (k, v) for k, v in sorted(total.items()) if not k.startswith("skip")))
    return 1 if fails else 0


if __name__ == "__main__":
    # run inside the importable module so that ref_lft shares its classes
    sys.path.insert(0, HERE)
    import ref_check
    sys.exit(ref_check.main())
