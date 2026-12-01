"""
ref_lft.py - LFT (genss/uss) and connect replay for ref_check.py.

Builds C ctrl_lft objects from packed MATLAB arguments, resolves connect
signal names to the index plan of ctrl_lft_connect (as the converter will
do on the MATLAB side) and compares results with the reference.
"""
import re
import ctypes as ct
import numpy as np

import ref_check as R


class BLOCK(ct.Structure):
    _fields_ = [("type", ct.c_int), ("id", ct.c_ssize_t), ("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t),
                ("value", ct.POINTER(ct.c_double)), ("offset", ct.POINTER(ct.c_double))]


class LFT(ct.Structure):
    _fields_ = [("M", R.SS), ("ny", ct.c_ssize_t), ("nu", ct.c_ssize_t),
                ("nblk", ct.c_ssize_t), ("blk", ct.POINTER(BLOCK)),
                ("nocc", ct.c_ssize_t), ("occ", ct.POINTER(ct.c_ssize_t)), ("kind", ct.c_int)]


BTYPE = {"tunableGain": 1, "AnalysisPoint": 2, "ultidyn": 3, "realp": 4}
LFT_CLASSES = ("genss", "uss", "tunableGain", "AnalysisPoint", "ultidyn")


class Names:
    def __init__(self):
        self.ids = {}

    def id(self, name):
        return self.ids.setdefault(name, len(self.ids) + 1)


def is_lftish(p):
    return getattr(p, "kind", "") in ("lti", "block") and R.s2(p.cls) in LFT_CLASSES


def names(x):
    if isinstance(x, np.ndarray):
        return [R.s2(v) for v in x.ravel()]
    return [R.s2(x)]


def block_value(p):
    c = R.s2(p.cls)
    ny, nu = R.dims(p)
    if c == "tunableGain":
        return np.asarray(p.GainValue, float).reshape(ny, nu)
    if c == "AnalysisPoint":
        return np.eye(ny)
    return np.zeros((ny, nu))


def make_block_struct(lib, p, nm, keep):
    ny, nu = R.dims(p)
    v = np.asfortranarray(block_value(p))
    keep.append(v)
    b = BLOCK()
    b.type = BTYPE[R.s2(p.cls)]; b.id = nm.id(R.s2(p.Name)); b.ny = ny; b.nu = nu
    b.value = v.ctypes.data_as(ct.POINTER(ct.c_double)); b.offset = None
    return b


def to_lft(lib, p, nm):
    L = lib.L
    out = LFT()
    c = R.s2(getattr(p, "cls", ""))
    if c in ("tunableGain", "AnalysisPoint", "ultidyn"):
        ny, nu = R.dims(p)
        v = np.asfortranarray(block_value(p))
        st = L.ctrl_lft_block(ct.byref(out), ct.c_int(BTYPE[c]), ct.c_ssize_t(nm.id(R.s2(p.Name))),
                              ct.c_ssize_t(ny), ct.c_ssize_t(nu), v.ctypes.data_as(ct.POINTER(ct.c_double)),
                              ct.c_double(float(p.Ts)), ct.byref(lib.ar))
        assert st == 0, st
        return out
    if c in ("genss", "uss"):
        Lp = p.lft
        H = R.to_sys(lib, Lp.H)
        Bl = Lp.B if isinstance(Lp.B, np.ndarray) else ([Lp.B] if hasattr(Lp.B, "kind") else [])
        keep = []
        arr = (BLOCK * max(1, len(Bl)))(*[make_block_struct(lib, b, nm, keep) for b in Bl])
        st = L.ctrl_lft_from_H(ct.byref(out), ct.byref(H), ct.c_ssize_t(len(Bl)), arr, ct.byref(lib.ar))
        assert st == 0, st
        out.kind = 2 if c == "genss" else 1
        return out
    if R.is_num(p):
        D = np.asfortranarray(R.numval(p))
        s = R.SS()
        lib.L.ctrl_ss_static(ct.byref(s), ct.c_ssize_t(D.shape[0]), ct.c_ssize_t(D.shape[1]),
                             D.ctypes.data_as(ct.POINTER(ct.c_double)), ct.c_double(0.0), ct.byref(lib.ar))
    else:
        s = R.SYS()
        s = R.to_sysobj(lib, p, 3)
        if s.cls != 3:
            o = R.SYS(); st = L.ctrl_sys_convert(ct.byref(o), ct.byref(s), ct.c_int(3), ct.byref(lib.ar))
            assert st == 0
            s = o
        s = s.ss
    st = L.ctrl_lft_from_ss(ct.byref(out), ct.byref(s), ct.byref(lib.ar))
    assert st == 0
    return out


def lft_class(g):
    import ref_check
    k = ref_check.LIB.L.ctrl_lft_class(ct.byref(g))
    return {2: "genss", 1: "uss"}.get(k)


def value(lib, g):
    s = R.SS()
    st = lib.L.ctrl_lft_value(ct.byref(s), ct.byref(g), ct.byref(lib.ar))
    return st, s


# ---------------------------------------------------------------- connect --
def arg_names(p):
    if p.kind == "char":
        return [R.s2(p.val)]
    vals = p.val.ravel() if isinstance(p.val, np.ndarray) else [p.val]
    return [R.s2(v.val) for v in vals]


def expand(name, universe):
    if name in universe:
        return [name]
    rx = re.compile(re.escape(name) + r"\((\d+)\)$")
    hits = [u for u in universe if rx.match(u)]
    return sorted(hits, key=lambda u: int(rx.match(u).group(1)))


def connect(lib, args, nm):
    blocks = [a for a in args if getattr(a, "kind", "") in ("lti", "block")]
    rest = [a for a in args if getattr(a, "kind", "") not in ("lti", "block")]
    if len(rest) < 2:
        raise R.Skip("connect form")
    ins = [names(b.InputName) for b in blocks]
    outs = [names(b.OutputName) for b in blocks]
    universe = set(n for l in ins + outs for n in l)
    lfts = [to_lft(lib, b, nm) for b in blocks]
    # analysis points: insert an AP block at each named signal
    if len(rest) >= 3:
        for ap in arg_names(rest[2]):
            sig = expand(ap, universe)
            if not sig:
                raise R.Skip("AP name")
            for bi, ol in enumerate(outs):
                outs[bi] = [n + "#ap" if n in sig else n for n in ol]
            g = LFT()
            n = len(sig)
            st = lib.L.ctrl_lft_block(ct.byref(g), ct.c_int(2), ct.c_ssize_t(nm.id(ap)), ct.c_ssize_t(n),
                                      ct.c_ssize_t(n), None, ct.c_double(float(blocks[0].Ts)), ct.byref(lib.ar))
            assert st == 0
            lfts.append(g); ins.append([s + "#ap" for s in sig]); outs.append(list(sig))
    v = [n for x in arg_names(rest[0]) for n in expand(x, universe)]
    z = [n for x in arg_names(rest[1]) for n in expand(x, universe)]
    if not v or not z:
        return -9, None            # unknown signal name (MATLAB errors)
    flat_out = [n for l in outs for n in l]
    in_src = []
    for l in ins:
        for n in l:
            if n in v:
                in_src.append(-2 - v.index(n))
            elif n in flat_out:
                in_src.append(flat_out.index(n))
            else:
                in_src.append(-1)
    out_src = []
    for n in z:
        if n in flat_out:
            out_src.append(flat_out.index(n))
        elif n in v:
            out_src.append(-2 - v.index(n))
        else:
            return -9, None
    arr = (LFT * len(lfts))(*lfts)
    a_in = np.asarray(in_src, dtype=np.int64); a_out = np.asarray(out_src, dtype=np.int64)
    res = LFT()
    st = lib.L.ctrl_lft_connect(ct.byref(res), ct.c_ssize_t(len(lfts)), arr, ct.c_ssize_t(len(v)),
                                a_in.ctypes.data_as(ct.POINTER(ct.c_ssize_t)), ct.c_ssize_t(len(z)),
                                a_out.ctypes.data_as(ct.POINTER(ct.c_ssize_t)), ct.c_int(1), ct.byref(lib.ar))
    return st, res


# ---------------------------------------------------------------- replay ---
def replay(lib, op, args):
    """returns (status, result) where result is LFT, SS or numpy array"""
    nm = Names()
    L = lib.L
    car = ct.byref
    if op == "connect":
        return connect(lib, args, nm)
    if op in ("getValue", "ss", "nominal", "getprop") and is_lftish(args[0]):
        g = to_lft(lib, args[0], nm)
        st, s = value(lib, g)
        if op == "getprop":
            prop = R.s2(args[1].val)
            if st:
                return st, None
            A, B, C, D, _, E = lib.get(s)
            return 0, {"A": A, "B": B, "C": C, "D": D}.get(prop)
        return st, s
    if op in ("setBlockValue", "setgain"):
        g = to_lft(lib, args[0], nm)
        name = R.s2(args[1].val)
        val = np.asfortranarray(R.numval(args[2]))
        out = LFT()
        st = L.ctrl_lft_set_value(car(out), car(g), ct.c_ssize_t(nm.id(name)),
                                  val.ctypes.data_as(ct.POINTER(ct.c_double)), car(lib.ar))
        return st, out
    if op in ("plus", "minus", "mtimes", "blkdiag", "append", "horzcat", "vertcat", "feedback"):
        if op == "feedback" and len(args) > 3:
            raise R.Skip("feedback indices (lft)")
        fn = {"plus": "ctrl_lft_plus", "minus": "ctrl_lft_minus", "mtimes": "ctrl_lft_mtimes",
              "blkdiag": "ctrl_lft_append", "append": "ctrl_lft_append", "horzcat": "ctrl_lft_horzcat",
              "vertcat": "ctrl_lft_vertcat"}.get(op)
        ops = [to_lft(lib, a, nm) for a in (args[:2] if op == "feedback" else args)]
        if op == "feedback":
            sign = float(R.numval(args[2])[0, 0]) if len(args) == 3 else -1.0
            out = LFT()
            st = L.ctrl_lft_feedback(car(out), car(ops[0]), car(ops[1]), ct.c_double(sign), car(lib.ar))
            return st, out
        acc = ops[0]
        for b in ops[1:]:
            r = LFT()
            st = getattr(L, fn)(car(r), car(acc), car(b), car(lib.ar))
            if st:
                return st, None
            acc = r
        return 0, acc
    raise R.Skip("op %s (lft)" % op)


def compare(lib, cid, res, o, stats, verbose):
    """compare an LFT result with a packed genss/uss/ss reference"""
    oc = R.s2(getattr(o, "cls", ""))
    mycls = lft_class(res) or "ss"
    st, val = value(lib, res)
    if st:
        stats["FAIL lft value"] += 1
        print("FAIL %-55s getValue status %d" % (cid, st))
        return
    if oc in ("genss", "uss"):
        ref = o.value if oc == "genss" else getattr(o, "nominal", None)
        if ref is None or not hasattr(ref, "A"):
            stats["skip:no reference value"] += 1
            return
    elif oc == "ss":
        ref = o
    else:
        stats["skip:lft output class " + oc] += 1
        return
    if oc != mycls and not (oc == "ss" and mycls == "ss"):
        stats["FAIL lft class"] += 1
        print("FAIL %-55s class %s vs C %s" % (cid, oc, mycls))
        return
    A, B, C, D, Ts, E = R.unpack_ss(ref)
    Ac, Bc, Cc, Dc, _, Ec = lib.get(val)
    if Ac.shape != A.shape or Dc.shape != D.shape:
        stats["FAIL lft structure"] += 1
        print("FAIL %-55s order/size %s/%s vs %s/%s" % (cid, Ac.shape, Dc.shape, A.shape, D.shape))
        return
    e = max(R.relerr(Ac, A), R.relerr(Bc, B), R.relerr(Cc, C), R.relerr(Dc, D))
    w = np.atleast_1d(np.asarray(getattr(o, "fr_w", []), float))
    if np.size(getattr(o, "fr", [])) and w.size:
        ny, nu = R.dims(o)
        _, H = lib.freqresp(val, w)
        if not R.relerr(H, np.asarray(o.fr).reshape((ny, nu, len(w)))) < 1e-9:
            stats["FAIL lft I/O"] += 1
            print("FAIL %-55s frequency response" % cid)
            return
    stats["pass lft structure+IO"] += 1
    stats["lft value identical" if e < 1e-12 else "lft value differs"] += 1
    if e >= 1e-12 and verbose:
        print("info %-55s lft value differs (max rel %.2e)" % (cid, e))
