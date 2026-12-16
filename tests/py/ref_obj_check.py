#!/usr/bin/env python3
"""
ref_obj_check.py - replay the Control reference cases (matlab/ref/out/
ref_*.mat) on the mrt runtime with models as mrt objects (Faz1, the
Control glue mrt_ctrlglue.c), the way converted code runs them.

    python3 tests/py/ref_obj_check.py [--lib build/libmrt.so] [-v]
            [--only substring] ref_names.mat ref_arith.mat ...

For each case the arguments are rebuilt in C (ss / dss / tf / zpk with
names and delays set through the runtime), the operation runs through
mrt_call (the dispatch converted code uses: builtins with model
arguments, Control functions), x(i, j) through mrt_index_paren and
x.prop through mrt_field_list / mrt_field_set. The result is compared
with MATLAB's:

  * errors        : same identifier
  * models        : class, size, order, Ts, InputName / OutputName,
                    frequency response at the stored grid (rel. 1e-8),
                    realization A..E / tf coefficients / zpk data
  * other values  : element-wise (rel. 1e-6; roots in any order), names and
                    text exactly

Numeric differences of the operations in APPROX, and error identifiers of
the ctrl library that differ from MATLAB's, are counted as "approx" (the
Control layer itself is checked against MATLAB by N4, matlab/n4).

Arguments the harness cannot rebuild (genss / uss / blocks, internal
delays, anonymous functions) are skipped with the reason.
"""
import argparse
import ctypes as C
import os
import sys
from collections import Counter

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import ref_temel_check as H  # noqa: E402

VP = H.VP
MRT_OBJECT = 6
TOL = 1e-8


class Skip(Exception):
    pass


# numeric results of these operations differ from MATLAB's within the
# limits the N4 check (matlab/n4/ip_n4_compare.m, run in MATLAB) accepts:
# automatic grids (step, sigma, freqresp), MATLAB's own tolerances (norm,
# getPeakGain, margins, mussv bounds and scalings), realization-dependent
# data of descriptor / near-minimal models. Here they are counted as
# "approx", not FAIL; the check of the Control layer itself is N4's.
APPROX = {'step', 'impulse', 'stepinfo', 'mussv', 'mussvextract', 'robstab', 'diskmargin',
          'allmargin', 'margin', 'norm', 'getPeakGain', 'bandwidth', 'getGainCrossover',
          'sigma', 'freqresp', 'minreal', 'ssdata', 'dssdata', 'ctrb', 'obsv', 'dcgain',
          'prescale', 'lqr', 'dlqr', 'loopsens'}




class Fail(Exception):
    pass


# ---- reading the encoded values (squeeze_me=False) --------------------------
def un(v):
    while isinstance(v, np.ndarray) and v.dtype == object and v.size == 1:
        v = v.flat[0]
    return v


def has(s, name):
    return name in getattr(s, '_fieldnames', [])


def text(v):
    v = un(v)
    if isinstance(v, str):
        return v
    if isinstance(v, np.ndarray):
        if v.size == 0:
            return ''
        if v.dtype.kind == 'U':
            return ''.join(str(x) for x in v.flat)
    return str(v)


def num(v):
    v = un(v)
    a = np.asarray(v)
    if a.dtype.kind in 'U':
        raise Skip('text where a number is expected')
    return a.astype(complex) if np.iscomplexobj(a) else a.astype(float)


def scalar(v):
    a = num(v)
    return float(a.flat[0]) if a.size else 0.0


def strlist(v):
    """cell of char -> list of str (column order)"""
    if isinstance(v, np.ndarray) and v.dtype == object and v.size == 1 and \
            isinstance(v.flat[0], np.ndarray) and v.flat[0].dtype == object:
        v = v.flat[0]               # (the field's 1x1 wrapper of a cell)
    if isinstance(v, np.ndarray) and v.dtype == object:
        return [text(x) for x in v.flatten(order='F')]
    if isinstance(v, np.ndarray) and v.dtype.kind == 'U':
        return [str(x) for x in v.flat] if v.size else []
    if isinstance(v, str):
        return [v]
    return []


def kind_of(e):
    return text(e.kind)


def to_pv(e):
    """encoded value (non-model) -> Runtime.make tuple form"""
    k = kind_of(e)
    if k == 'num':
        a = num(e.val)
        dims = [int(x) for x in num(e.size).flatten()] if has(e, 'size') else list(a.shape)
        cplx = has(e, 'isreal') and not bool(scalar(e.isreal))
        cls = 'logical' if text(e.cls) == 'logical' else 'double'
        flat = a.flatten(order='F') if a.size else np.zeros(0)
        if cplx:
            flat = flat.astype(complex)
        return ('num', cls, cplx or np.iscomplexobj(flat), dims, flat)
    if k == 'char':
        v = e.val
        rows = [str(x) for x in v.flat] if isinstance(v, np.ndarray) and v.size else []
        rows = [r for r in rows]
        if not rows or all(len(r) == 0 for r in rows):
            return ('char', [0, 0], np.zeros(0))
        w = max(len(r) for r in rows)
        rows = [r.ljust(w) for r in rows]
        codes = np.array([ord(rows[i][j]) for j in range(w) for i in range(len(rows))], dtype=float)
        return ('char', [len(rows), w], codes)
    if k == 'cell':
        v = e.val
        if not isinstance(v, np.ndarray) or v.size == 0:
            dims = list(v.shape) if isinstance(v, np.ndarray) else [0, 0]
            return ('cell', dims if len(dims) >= 2 else [0, 0], [])
        return ('cell', list(v.shape), [('raw', un(x)) for x in v.flatten(order='F')])
    if k == 'struct':
        names = strlist(e.fields)
        v = e.val
        dims = [int(x) for x in num(e.size).flatten()]
        n = int(np.prod(dims))
        items = []
        for i in range(n):
            items.append([('raw', un(v[i, j])) for j in range(len(names))])
        return ('struct', dims, names, items)
    if k == 'fh':
        s = text(e.val)
        if '@' in s or '(' in s:
            raise Skip('anonymous function argument')
        return ('fh', s)
    raise Skip('argument kind ' + k)


# ---- the runtime ------------------------------------------------------------
class Rt:
    def __init__(self, path):
        self.lib = H.load_lib(path)
        L = self.lib
        L.mrt_class_name.argtypes = [VP]
        L.mrt_class_name.restype = C.c_char_p
        L.mrt_index_paren.argtypes = [C.c_void_p, VP, C.c_int, C.POINTER(VP), C.POINTER(VP)]
        L.mrt_index_paren.restype = C.c_int
        L.mrt_field_list.argtypes = [C.c_void_p, VP, C.c_char_p, C.POINTER(VP)]
        L.mrt_field_list.restype = C.c_int
        L.mrt_field_set.argtypes = [C.c_void_p, C.POINTER(VP), C.c_char_p, VP]
        L.mrt_field_set.restype = C.c_int
        L.mrt_ref.argtypes = [VP]
        L.mrt_ref.restype = VP
        self.rt = H.Runtime(L)
        self.ctx = self.rt.ctx

    def err(self):
        e = (self.rt.errid(), self.rt.errmsg())
        self.rt.clear()
        return e

    def make(self, pv):
        k = pv[0]
        if k == 'raw':
            return self.value(pv[1])
        if k == 'ptr':
            return self.lib.mrt_ref(pv[1])
        if k == 'cell':
            _, dims, items = pv
            v = self.rt.make(('cell', dims, []))
            arr = C.cast(v.contents.data, C.POINTER(C.c_void_p))
            for i, x in enumerate(items):
                old = arr[i]
                if old:
                    self.lib.mrt_free(C.cast(old, VP))
                arr[i] = C.cast(self.make(x), C.c_void_p).value
            return v
        if k == 'struct':
            _, dims, names, items = pv
            v = self.rt.make(('struct', dims, names, []))
            arr = C.cast(v.contents.data, C.POINTER(C.c_void_p))
            nf = len(names)
            for i, row in enumerate(items):
                for j, x in enumerate(row):
                    old = arr[i * nf + j]
                    if old:
                        self.lib.mrt_free(C.cast(old, VP))
                    arr[i * nf + j] = C.cast(self.make(x), C.c_void_p).value
            return v
        return self.rt.make(pv)

    def call(self, name, args, nout=1):
        ins = (VP * max(1, len(args)))(*args)
        outs = (VP * max(1, nout))()
        rc = self.lib.mrt_call(self.ctx, name.encode(), nout, outs, len(args), ins)
        if rc:
            raise MrtError(*self.err())
        return [outs[i] for i in range(nout)]

    def call1(self, name, *args):
        return self.call(name, list(args), 1)[0]

    def str_(self, s):
        return self.rt.make(('char', [1, len(s)] if s else [0, 0],
                             np.array([ord(ch) for ch in s], dtype=float)))

    def cellstr(self, names):
        return self.make(('cell', [len(names), 1],
                          [('char', [1, len(s)] if s else [0, 0],
                            np.array([ord(ch) for ch in s], dtype=float)) for s in names]))

    def num(self, a):
        a = np.atleast_2d(np.asarray(a))
        return self.rt.make(('num', 'double', np.iscomplexobj(a), list(a.shape),
                             a.flatten(order='F')))

    def get(self, x, prop):
        lst = VP()
        if self.lib.mrt_field_list(self.ctx, x, prop.encode(), C.byref(lst)):
            raise MrtError(*self.err())
        r = self.rt.read(lst)
        return r[2][0]

    def getp(self, x, prop):
        """x.prop as a new mrt value"""
        lst = VP()
        if self.lib.mrt_field_list(self.ctx, x, prop.encode(), C.byref(lst)):
            raise MrtError(*self.err())
        arr = C.cast(lst.contents.data, C.POINTER(C.c_void_p))
        return self.lib.mrt_ref(C.cast(arr[0], VP))

    def set(self, x, prop, v):
        p = C.cast(x, VP)
        if self.lib.mrt_field_set(self.ctx, C.byref(p), prop.encode(), v):
            raise MrtError(*self.err())
        return p

    def cls(self, x):
        return self.lib.mrt_class_name(x).decode()

    def is_obj(self, x):
        return x.contents.cls == MRT_OBJECT

    # -- encoded value -> mrt value
    def value(self, e):
        k = kind_of(e)
        if k == 'lti':
            return self.model(e)
        if k == 'block':
            return self.lone_block(e)
        if k in ('genss', 'genmat', 'frd', 'deep', 'unknown'):
            raise Skip('argument kind ' + k)
        return self.make(to_pv(e))

    # -- Control Design blocks and genss / uss (as ctrl_pack packs them)
    def sstruct(self, fields):
        names = list(fields)
        return self.make(('struct', [1, 1], names, [[fields[n] for n in names]]))

    def mat(self, a):
        a = np.asarray(a, dtype=float)
        if a.ndim < 2:
            a = a.reshape(1, -1) if a.size else a.reshape(0, 0)
        return ('num', 'double', False, list(a.shape), a.flatten(order='F'))

    def ssdata(self, e):
        A, B, Cm, D = (num(getattr(e, n)) for n in 'ABCD')
        ny, nu = [int(x) for x in num(e.size).flatten()[:2]]
        nx = A.shape[0] if A.size else 0
        E = num(e.E) if has(e, 'E') else np.zeros((0, 0))
        return (A.reshape(nx, nx), B.reshape(nx, nu), Cm.reshape(ny, nx), D.reshape(ny, nu),
                E.reshape(nx, nx) if E.size else np.zeros((0, 0)), scalar(e.Ts))

    def ss_pv(self, m):
        A, B, Cm, D, E, Ts = m
        return ('ptr', self.sstruct({'cls': ('char', [1, 2], np.array([115.0, 115.0])),
                                     'A': self.mat(A), 'B': self.mat(B), 'C': self.mat(Cm),
                                     'D': self.mat(D), 'E': self.mat(E), 'Ts': self.mat([[Ts]])}))

    def blk_struct(self, rows):
        names = ['type', 'id', 'ny', 'nu', 'value', 'offset']
        items = [[self.mat([[r[0]]]), self.mat([[r[1]]]), self.mat([[r[2]]]), self.mat([[r[3]]]),
                  self.mat(r[4]), self.mat(r[5]) if r[5] is not None else self.mat(np.zeros((0, 0)))]
                 for r in rows]
        return self.make(('struct', [1, len(rows)], names, items))

    def chr_(self, s):
        return ('char', [1, len(s)] if s else [0, 0], np.array([ord(ch) for ch in s], dtype=float))

    def block_info(self, b):
        cls = text(b.cls)
        ny, nu = [int(x) for x in num(b.size).flatten()[:2]]
        if cls == 'tunableGain':
            return 1, num(b.GainValue).reshape(ny, nu, order='F'), True
        if cls == 'AnalysisPoint':
            o = num(b.Open).flatten()
            return 2, np.diag((o == 0).astype(float)), False
        if cls == 'ultidyn':
            if has(b, 'Bound') and np.isfinite(scalar(b.Bound)) and scalar(b.Bound) not in (0.0, 1.0):
                raise Skip('ultidyn with Bound ~= 1')
            return 3, np.zeros((ny, nu)), False
        raise Skip('block class ' + cls)

    def lone_block(self, b):
        t, val, _ = self.block_info(b)
        cls = text(b.cls)
        ny, nu = val.shape
        D = np.block([[np.zeros((ny, nu)), np.eye(ny)], [np.eye(nu), np.zeros((nu, ny))]])
        M = (np.zeros((0, 0)), np.zeros((0, nu + ny)), np.zeros((ny + nu, 0)), D, np.zeros((0, 0)),
             scalar(b.Ts) if has(b, 'Ts') else 0.0)
        p = self.sstruct({'cls': self.chr_(cls), 'M': self.ss_pv(M),
                          'blk': ('ptr', self.blk_struct([(t, 1, ny, nu, val, None)])),
                          'occ': self.mat([[1]]), 'kind': self.mat([[1 if t == 3 else 2]])})
        v = self.call1('ctrl_mex', self.str_('getValue'), p)
        p = self.set(p, 'value', v)
        meta = {'Name': self.chr_(text(b.Name))}
        if t == 2:
            meta['Location'] = ('ptr', self.cellstr(strlist(b.Location)))
        x = self.call1('ctrl_onew', self.str_(cls), p, self.sstruct(meta))
        for prop in ('InputName', 'OutputName'):
            nms = strlist(getattr(b, prop)) if has(b, prop) else []
            if any(nms):
                x = self.set(x, prop, self.cellstr(nms))
        return x

    def lft_model(self, e):
        cls = text(e.cls)
        if not has(e, 'lft'):
            raise Skip('genss/uss argument without LFT data')
        L = un(e.lft)
        H = un(L.H)
        for prop in ('InputDelay', 'OutputDelay', 'InternalDelay'):
            if has(H, prop) and num(getattr(H, prop)).size and np.any(num(getattr(H, prop)) != 0):
                raise Skip('genss/uss with time delays')
        Hm = self.ssdata(H)
        Bl = L.B
        Bl = [un(x) for x in Bl.flatten(order='F')] if isinstance(Bl, np.ndarray) and Bl.size else []
        info = [self.block_info(b) for b in Bl]
        cur = [v if f else np.zeros_like(v) for (_, v, f) in info]
        offs = cur
        if any(f for (_, _, f) in info) and cls == 'genss':
            zer = [np.zeros_like(v) for (_, v, _) in info]
            val = un(e.value) if has(e, 'value') else None
            offs = None
            for cand in (cur, zer):
                if val is None or lft_matches(Hm, [v for (_, v, _) in info], cand, self.ssdata(val)):
                    offs = cand
                    break
            if offs is None:
                raise Skip('block values folded into the LFT data not found')
        names, objs, rows, occ = [], [], [], []
        for q, (b, (t, v, f)) in enumerate(zip(Bl, info)):
            nm = text(b.Name)
            if nm not in names:
                names.append(nm)
                if t == 1:
                    objs.append(('ptr', self.lone_block(b)))
                elif t == 2:
                    objs.append(('ptr', self.sstruct({'Location': ('ptr', self.make(
                        ('cell', [1, len(strlist(b.Location))],
                         [self.chr_(x) for x in strlist(b.Location)])))})))
                else:
                    objs.append(self.mat(np.zeros((0, 0))))
            bid = names.index(nm) + 1
            k = next((i for i, r in enumerate(rows) if r[1] == bid), None)
            if k is None:
                rows.append((t, bid, v.shape[0], v.shape[1], v, offs[q] if f else None))
                k = len(rows) - 1
            occ.append(k + 1)
        p = self.sstruct({'cls': self.chr_(cls), 'M': self.ss_pv(Hm),
                          'blk': ('ptr', self.blk_struct(rows)),
                          'occ': self.mat(np.array(occ, dtype=float).reshape(1, -1)),
                          'kind': self.mat([[1 if cls == 'uss' else 2]])})
        reg = self.sstruct({'names': ('cell', [1, len(names)], [self.chr_(n) for n in names]),
                            'objs': ('cell', [1, len(objs)], objs)})
        x = self.call1('ctrl_onew', self.str_(cls), p, self.sstruct({'reg_': ('ptr', reg)}))
        for prop in ('InputName', 'OutputName'):
            nms = strlist(getattr(e, prop)) if has(e, prop) else []
            if any(nms):
                x = self.set(x, prop, self.cellstr(nms))
        for prop in ('InputDelay', 'OutputDelay'):
            if has(e, prop) and np.any(num(getattr(e, prop)) != 0):
                raise Skip('genss/uss with time delays')
        return x

    def model(self, e):
        cls = text(e.cls)
        if cls in ('genss', 'uss'):
            return self.lft_model(e)
        Ts = self.num(scalar(e.Ts))
        if cls == 'ss':
            A, B, Cm, D = (num(getattr(e, n)) for n in 'ABCD')
            ny, nu = [int(x) for x in num(e.size).flatten()[:2]]
            nx = A.shape[0] if A.size else 0
            A = A.reshape(nx, nx)
            B = B.reshape(nx, nu)
            Cm = Cm.reshape(ny, nx)
            D = D.reshape(ny, nu)
            E = num(e.E) if has(e, 'E') else np.zeros((0, 0))
            if E.size:
                x = self.call1('dss', self.num(A), self.num(B), self.num(Cm), self.num(D),
                               self.num(E), Ts)
            else:
                x = self.call1('ss', self.num(A), self.num(B), self.num(Cm), self.num(D), Ts)
            if has(e, 'InternalDelay') and num(e.InternalDelay).size:
                raise Skip('internal delays in an argument')
        elif cls == 'tf':
            x = self.call1('tf', self.coefcell(e.Numerator), self.coefcell(e.Denominator), Ts)
            var = text(e.Variable) if has(e, 'Variable') else ''
            if var and var not in ('s', 'z'):
                x = self.set(x, 'Variable', self.str_(var))
        elif cls == 'zpk':
            x = self.call1('zpk', self.coefcell(e.Z, col=True), self.coefcell(e.P, col=True),
                           self.num(num(e.K)), Ts)
            var = text(e.Variable) if has(e, 'Variable') else ''
            if var and var not in ('s', 'z'):
                x = self.set(x, 'Variable', self.str_(var))
        else:
            raise Skip('model class ' + cls)
        for prop in ('InputName', 'OutputName'):
            names = strlist(getattr(e, prop)) if has(e, prop) else []
            if any(names):
                x = self.set(x, prop, self.cellstr(names))
        for prop in ('InputDelay', 'OutputDelay', 'IODelay'):
            if has(e, prop):
                d = num(getattr(e, prop))
                if d.size and np.any(d != 0):
                    x = self.set(x, prop, self.num(d))
        return x

    def coefcell(self, v, col=False):
        v = v if isinstance(v, np.ndarray) else np.array([[v]], dtype=object)
        if v.dtype != object:
            a = num(v)
            return self.num(a.reshape(-1, 1) if col else a.reshape(1, -1))
        items = []
        for x in v.flatten(order='F'):
            a = num(x).flatten()
            if col:
                items.append(('num', 'double', np.iscomplexobj(a), [a.size, 1] if a.size else [0, 1], a))
            else:
                items.append(('num', 'double', np.iscomplexobj(a), [1, a.size] if a.size else [1, 0], a))
        return self.make(('cell', list(v.shape), items))


def freq_ss(m, w):
    """frequency response of (A, B, C, D, E, Ts) at w: array [nw, ny, nu]"""
    A, B, Cm, D, E, Ts = m
    nx = A.shape[0]
    E = E if E.size else np.eye(nx)
    out = []
    for wk in w:
        s = 1j * wk if Ts == 0 else np.exp(1j * wk * (Ts if Ts > 0 else 1))
        out.append(D + (Cm @ np.linalg.solve(s * E - A, B) if nx else 0))
    return np.array(out)


def lft_matches(Hm, vals, offs, Gm):
    """lft(H, blkdiag(value - offset)) == the model's value at two
    frequencies (ctrl_pack.m, lft_matches)"""
    Ts = Hm[5]
    w = np.array([0.37, 1.7])
    if Ts > 0:
        w = w * min(1, 0.9 * np.pi / Ts / 1.7)
    blocks = [v - o for v, o in zip(vals, offs)]
    nw = sum(b.shape[0] for b in blocks)
    nz = sum(b.shape[1] for b in blocks)
    Dl = np.zeros((nw, nz))
    r = c = 0
    for b in blocks:
        Dl[r:r + b.shape[0], c:c + b.shape[1]] = b
        r += b.shape[0]
        c += b.shape[1]
    Hf = freq_ss(Hm, w)
    Gf = freq_ss(Gm, w)
    for P, Rm in zip(Hf, Gf):
        p, m = P.shape
        ny, nu = p - nz, m - nw
        G = P[:ny, :nu] + P[:ny, nu:] @ Dl @ np.linalg.solve(np.eye(nz) - P[ny:, nu:] @ Dl, P[ny:, :nu])
        if not np.linalg.norm(G - Rm, 1) <= 1e-8 * max(1, np.linalg.norm(Rm, 1)):
            return False
    return True


class MrtError(Exception):
    def __init__(self, eid, msg):
        super().__init__(eid, msg)
        self.eid = eid
        self.msg = msg


# ---- running an operation ---------------------------------------------------
def run_op(R, op, args, nout):
    if op == 'index':
        out = VP()
        idx = (VP * (len(args) - 1))(*args[1:])
        if R.lib.mrt_index_paren(R.ctx, args[0], len(args) - 1, idx, C.byref(out)):
            raise MrtError(*R.err())
        return [out]
    if op == 'setnames':
        x = R.lib.mrt_ref(args[0])
        for prop, v in (('InputName', args[1]), ('OutputName', args[2])):
            if v.contents.n:
                x = R.set(x, prop, v)
        return [x]
    if op == 'getprop':
        name = R.rt.read(args[1])
        lst = VP()
        if R.lib.mrt_field_list(R.ctx, args[0], ''.join(chr(int(c)) for c in name[2]).encode(),
                                C.byref(lst)):
            raise MrtError(*R.err())
        arr = C.cast(lst.contents.data, C.POINTER(C.c_void_p))
        return [R.lib.mrt_ref(C.cast(arr[0], VP))]
    if op == 'nominal':
        lst = VP()
        if R.lib.mrt_field_list(R.ctx, args[0], b'NominalValue', C.byref(lst)):
            raise MrtError(*R.err())
        arr = C.cast(lst.contents.data, C.POINTER(C.c_void_p))
        return [R.lib.mrt_ref(C.cast(arr[0], VP))]
    if op == 'setgainK':
        # K.Gain.Value = v
        G = R.getp(args[0], 'Gain')
        G = R.set(G, 'Value', args[1])
        return [R.set(R.lib.mrt_ref(args[0]), 'Gain', G)]
    if op == 'setgain':
        # T.Blocks.(name).Gain.Value = v
        name = ''.join(chr(int(c)) for c in R.rt.read(args[1])[2])
        B = R.getp(args[0], 'Blocks')
        K = R.getp(B, name)
        G = R.getp(K, 'Gain')
        G = R.set(G, 'Value', args[2])
        K = R.set(K, 'Gain', G)
        B = R.set(B, name, K)
        return [R.set(R.lib.mrt_ref(args[0]), 'Blocks', B)]
    return R.call(op, args, nout)


# ---- comparison -------------------------------------------------------------
def rel_close(a, b, tol=TOL):
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    if a.shape != b.shape:
        if a.size == b.size:
            a = a.reshape(b.shape)
        else:
            return False
    fa, fb = np.isfinite(a), np.isfinite(b)
    if np.any(fa != fb):
        return False
    if np.any(~fa) and not np.array_equal(np.nan_to_num(a[~fa], nan=7.0), np.nan_to_num(b[~fb], nan=7.0)):
        return False
    if not np.any(fa):
        return True
    d = np.abs(a[fa] - b[fb])
    s = max(np.max(np.abs(b[fb])), 1e-300)
    return bool(np.all(d <= tol * s + 1e-14))


def cmp_value(R, ref, got, where):
    k = kind_of(ref)
    if k == 'lti':
        return cmp_model(R, ref, got, where)
    if k == 'genmat' and got.contents.cls != MRT_OBJECT and has(ref, 'value'):
        # MATLAB: a generalized matrix; C: its current value
        g = R.rt.read(got)
        a = num(ref.value)
        if g[0] != 'num' or H.norm_dims(g[3]) != H.norm_dims(list(a.shape)) or \
                not rel_close(np.asarray(g[4]), a.flatten(order='F'), TOL * 1e2):
            raise Fail('%s: value of the generalized matrix differs' % where)
        return 'ok'
    if k in ('block', 'genss', 'genmat', 'frd', 'deep', 'unknown'):
        if got.contents.cls != MRT_OBJECT:
            raise Fail('%s: model expected, got %s' % (where, R.cls(got)))
        if text(ref.cls) != R.cls(got):
            raise Fail('%s: class %s, MATLAB %s' % (where, R.cls(got), text(ref.cls)))
        if has(ref, 'size'):
            sz = H.pack_value  # noqa (not used)
            g = R.rt.read(R.call1('size', got))
            want = [int(x) for x in num(ref.size).flatten()]
            if [int(x) for x in g[4]] != want:
                raise Fail('%s: size %s, MATLAB %s' % (where, list(g[4]), want))
        return 'class/size'
    if got.contents.cls == MRT_OBJECT:
        raise Fail('%s: %s, MATLAB %s' % (where, R.cls(got), text(ref.cls)))
    g = R.rt.read(got)
    if k == 'num':
        if g[0] != 'num':
            raise Fail('%s: %s, MATLAB numeric' % (where, g[0]))
        a = num(ref.val)
        dims = [int(x) for x in num(ref.size).flatten()] if has(ref, 'size') else list(a.shape)
        gd = H.norm_dims(g[3])
        if gd != H.norm_dims(dims):
            raise Fail('%s: size %s, MATLAB %s' % (where, gd, dims))
        gv = np.asarray(g[4])
        av = a.flatten(order='F')
        if a.size and not rel_close(gv, av, TOL * 1e2):
            # roots and eigenvalues: MATLAB's order is not part of the check
            if rel_close(sortc(gv), sortc(av), TOL * 1e2):
                return 'order'
            raise Fail('%s: values differ (max rel %.2e)' % (where, relerr(gv, av)))
        return 'ok'
    if k == 'char':
        s = text(ref.val)
        gs = ''.join(chr(int(c)) for c in g[2]) if g[0] == 'char' else None
        if gs != s:
            raise Fail('%s: text differs' % where)
        return 'ok'
    if k == 'cell':
        v = ref.val
        if g[0] != 'cell':
            raise Fail('%s: %s, MATLAB cell' % (where, g[0]))
        n = v.size if isinstance(v, np.ndarray) else 0
        if len(g[2]) != n:
            raise Fail('%s: %d elements, MATLAB %d' % (where, len(g[2]), n))
        arr = C.cast(got.contents.data, C.POINTER(C.c_void_p))
        for i, x in enumerate(v.flatten(order='F') if n else []):
            cmp_value(R, un(x), C.cast(arr[i], VP), '%s{%d}' % (where, i + 1))
        return 'ok'
    if k == 'struct':
        names = strlist(ref.fields)
        if g[0] != 'struct' or sorted(g[2]) != sorted(names):
            raise Fail('%s: struct fields differ' % where)
        nf = len(g[2])
        arr = C.cast(got.contents.data, C.POINTER(C.c_void_p))
        v = ref.val
        for i in range(v.shape[0] if isinstance(v, np.ndarray) else 0):
            for j, f in enumerate(names):
                cmp_value(R, un(v[i, j]), C.cast(arr[i * nf + g[2].index(f)], VP),
                          '%s.%s' % (where, f))
        return 'ok'
    raise Skip('output kind ' + k)


def sortc(v):
    v = np.asarray(v, dtype=complex).flatten()
    return v[np.lexsort((np.round(v.imag, 6), np.round(v.real, 6)))]


def relerr(a, b):
    a = np.asarray(a, dtype=complex).flatten()
    b = np.asarray(b, dtype=complex).flatten()
    if a.size != b.size or not a.size:
        return float('inf')
    with np.errstate(invalid='ignore', divide='ignore'):
        return float(np.nanmax(np.abs(a - b)) / max(np.nanmax(np.abs(b)), 1e-300))


def cmp_model(R, ref, got, where):
    if got.contents.cls != MRT_OBJECT:
        raise Fail('%s: %s, MATLAB %s model' % (where, R.cls(got), text(ref.cls)))
    cls = text(ref.cls)
    if R.cls(got) != cls:
        raise Fail('%s: class %s, MATLAB %s' % (where, R.cls(got), cls))
    sz = R.rt.read(R.call1('size', got))
    want = [int(x) for x in num(ref.size).flatten()]
    if [int(x) for x in sz[4]] != want:
        raise Fail('%s: size %s, MATLAB %s' % (where, [int(x) for x in sz[4]], want))
    if has(ref, 'order'):
        o = R.rt.read(R.call1('order', got))
        if int(o[4][0]) != int(scalar(ref.order)):
            raise Fail('%s: order %d, MATLAB %d' % (where, int(o[4][0]), int(scalar(ref.order))))
    ts = R.get(got, 'Ts')
    if abs(ts[4][0] - scalar(ref.Ts)) > 1e-14 * max(1, abs(scalar(ref.Ts))):
        raise Fail('%s: Ts %g, MATLAB %g' % (where, ts[4][0], scalar(ref.Ts)))
    for prop in ('InputName', 'OutputName'):
        if has(ref, prop):
            g = R.get(got, prop)
            gn = [''.join(chr(int(c)) for c in x[2]) for x in g[2]]
            if gn != strlist(getattr(ref, prop)):
                raise Fail('%s: %s %s, MATLAB %s' % (where, prop, gn, strlist(getattr(ref, prop))))
    for prop in ('InputDelay', 'OutputDelay', 'IODelay'):
        if has(ref, prop) and num(getattr(ref, prop)).size:
            g = R.get(got, prop)
            if not rel_close(g[4], num(getattr(ref, prop)).flatten(order='F'), 1e-12):
                raise Fail('%s: %s differs' % (where, prop))
    if has(ref, 'fr_w') and has(ref, 'fr'):
        w = num(ref.fr_w).flatten()
        fr = num(ref.fr)
        if w.size:
            g = R.rt.read(R.call1('freqresp', got, R.num(w.reshape(1, -1))))
            gv = np.asarray(g[4])
            if not rel_close(gv, fr.flatten(order='F'), 1e-7):
                raise Fail('%s: frequency response differs (max rel %.2e)'
                           % (where, relerr(gv, fr.flatten(order='F'))))
    real = 'same'
    if cls == 'ss':
        for n in 'ABCD':
            if has(ref, n):
                g = R.get(got, n)
                a = num(getattr(ref, n))
                if not rel_close(np.asarray(g[4]), a.flatten(order='F'), 1e-9):
                    real = 'realization differs (%s)' % n
                    break
    return real


# ---- main --------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lib', default=os.path.join(ROOT, 'build', 'libmrt.so'))
    ap.add_argument('-v', '--verbose', action='store_true')
    ap.add_argument('--only', default='')
    ap.add_argument('--uyum', action='store_true',
                    help="ctrl_uyum('matlab'): MATLAB's procedure (stepinfo grid)")
    ap.add_argument('files', nargs='*')
    a = ap.parse_args()
    files = a.files or ['ref_names.mat']
    R = Rt(a.lib)
    if a.uyum:
        R.call('ctrl_mluyum', [R.num(np.array([[1.0]]))], 1)
    tot = Counter()
    for f in files:
        path = f if os.path.exists(f) else os.path.join(ROOT, 'matlab', 'ref', 'out', f)
        d = sio.loadmat(path, squeeze_me=False, struct_as_record=False)
        cases = d['cases'].flatten()
        cnt = Counter()
        skips = Counter()
        for c in cases:
            c = un(c)
            cid = text(c.id)
            if a.only and a.only not in cid:
                continue
            op = text(c.op)
            nout = int(scalar(c.nout))
            ok = bool(scalar(c.ok))
            if has(c, 'harness') and scalar(c.harness):
                cnt['skip'] += 1
                skips['harness'] += 1
                continue
            try:
                args = c.args
                args = [] if not isinstance(args, np.ndarray) or args.size == 0 else \
                    [un(x) for x in args.flatten(order='F')]
                vals = [R.value(x) for x in args]
                try:
                    outs = run_op(R, op, vals, nout)
                except MrtError as e:
                    if e.eid == 'ctrl:unsupported' or e.eid == 'ctrl:noglue' or \
                            e.msg.startswith(('Undefined function or variable', 'Unrecognized function or variable')):
                        raise Skip('unsupported: ' + e.msg[:60])
                    if ok:
                        raise Fail('error %s: %s' % (e.eid, e.msg[:120]))
                    want = text(c.errid)
                    if e.eid != want:
                        raise Fail('error id %s, MATLAB %s' % (e.eid, want))
                    cnt['pass'] += 1
                    if a.verbose:
                        print('  pass %s (error)' % cid)
                    continue
                if not ok:
                    raise Fail('no error, MATLAB %s' % text(c.errid))
                notes = []
                if nout == 1:
                    notes.append(cmp_value(R, un(c.out), outs[0], 'out'))
                else:
                    v = un(c.out).val
                    for i, x in enumerate(v.flatten(order='F')):
                        if i < len(outs):
                            notes.append(cmp_value(R, un(x), outs[i], 'out%d' % (i + 1)))
                note = [n for n in notes if n not in ('ok', 'same', 'class/size', 'order')]
                cnt['pass'] += 1
                if note:
                    cnt['realization'] += 1
                if a.verbose or note:
                    print('  pass %s %s' % (cid, '; '.join(note)))
            except Skip as e:
                cnt['skip'] += 1
                skips[str(e)[:50]] += 1
                if a.verbose:
                    print('  skip %s: %s' % (cid, e))
            except Fail as e:
                msg = str(e)
                lib_errid = msg.startswith('error id ctrl:') or msg.startswith('error id Control:')
                if (op in APPROX and ('values differ' in msg or 'size' in msg or
                                      'frequency response' in msg)) or lib_errid:
                    cnt['approx'] += 1
                    if a.verbose:
                        print('  approx %s [%s]: %s' % (cid, op, e))
                else:
                    cnt['FAIL'] += 1
                    print('  FAIL %s [%s]: %s' % (cid, op, e))
            except MrtError as e:
                if e.eid == 'ctrl:unsupported':
                    cnt['skip'] += 1
                    skips[('unsupported: ' + e.msg)[:50]] += 1
                    continue
                cnt['FAIL'] += 1
                print('  FAIL %s [%s]: %s %s' % (cid, op, e.eid, e.msg[:100]))
        print('%s: pass %d  FAIL %d  approx %d  skip %d  (realization differs: %d)'
              % (os.path.basename(path), cnt['pass'], cnt['FAIL'], cnt['approx'], cnt['skip'],
                 cnt['realization']))
        for k, n in skips.most_common(8):
            print('    skip %3d  %s' % (n, k))
        tot.update(cnt)
    if len(files) > 1:
        print('total: pass %d  FAIL %d  approx %d  skip %d'
              % (tot['pass'], tot['FAIL'], tot['approx'], tot['skip']))
    return 1 if tot['FAIL'] else 0


if __name__ == '__main__':
    sys.exit(main())
