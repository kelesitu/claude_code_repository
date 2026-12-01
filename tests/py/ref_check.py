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


def replay(lib, op, args):
    """returns (status, ctrl_ss or None)"""
    L = lib.L
    car = lambda s: ct.byref(s)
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
        st, out = replay(lib, op, args)
    except Skip as e:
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--lib", default=os.path.join(ROOT, "build", "libctrl.so"))
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    lib = Lib(a.lib)
    total = Counter()
    for f in a.files:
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
    sys.exit(main())
