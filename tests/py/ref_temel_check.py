#!/usr/bin/env python3
"""Replay the MATLAB 'temel' reference cases through the mrt runtime.

    python3 tests/py/ref_temel_check.py [--lib build/libmrt.so]
        [--ref matlab/ref/out/ref_temel.mat] [--only PREFIX ...] [--show N]
        [--ulp K]

Each case of ref_temel.mat (ip_ref_cases_temel.m, recorded in MATLAB
R2019b) is rebuilt as mrt values, run with mrt_call and compared:
  - MATLAB error   -> mrt must fail with the same identifier
  - MATLAB result  -> same class, size, complex flag; logical/char values
                      exact; double values within K ulp (default 2; the
                      math library may differ in the last bits), NaN and
                      the sign of zero exact
  - MATLAB warning -> same last warning identifier
Cases whose function is not in mrt yet are counted as "not implemented".
"""
import argparse
import ctypes as C
import math
import os
import struct
import sys
from collections import Counter, defaultdict

import numpy as np
import scipy.io as sio

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

MRT_DOUBLE, MRT_LOGICAL, MRT_CHAR, MRT_CELL, MRT_STRUCT, MRT_FUNC = range(6)
MAXND = 8


class Val(C.Structure):
    _fields_ = [('refs', C.c_long), ('cls', C.c_int), ('cplx', C.c_int), ('nd', C.c_int),
                ('n', C.c_ssize_t), ('dim', C.c_ssize_t * MAXND), ('data', C.c_void_p),
                ('nf', C.c_int), ('fn', C.POINTER(C.c_char_p))]


VP = C.POINTER(Val)
CTX_SIZE = 65536          # larger than sizeof(mrt_ctx)
OFF_ERRID, OFF_ERRMSG, OFF_WARNID = 0, 128, 128 + 1024


def load_lib(path):
    lib = C.CDLL(path)
    lib.mrt_ctx_init.argtypes = [C.c_void_p]
    lib.mrt_new.argtypes = [C.c_void_p, C.c_int, C.c_int, C.c_int, C.POINTER(C.c_ssize_t)]
    lib.mrt_new.restype = VP
    lib.mrt_new_struct.argtypes = [C.c_void_p, C.c_int, C.POINTER(C.c_ssize_t), C.c_int,
                                   C.POINTER(C.c_char_p)]
    lib.mrt_new_struct.restype = VP
    lib.mrt_free.argtypes = [VP]
    lib.mrt_call.argtypes = [C.c_void_p, C.c_char_p, C.c_int, C.POINTER(VP), C.c_int, C.POINTER(VP)]
    lib.mrt_call.restype = C.c_int
    lib.mrt_lookup.argtypes = [C.c_char_p]
    lib.mrt_lookup.restype = C.c_void_p
    return lib


# ---- reading the reference file ------------------------------------------
def s_(x):
    """char field -> str"""
    if isinstance(x, str):
        return x
    a = np.asarray(x)
    if a.size == 0:
        return ''
    return ''.join(a.ravel(order='F').tolist())


def n_(x):
    return float(np.asarray(x).ravel()[0])


def b_(x):
    a = np.asarray(x)
    return bool(a.size and a.ravel()[0])


def unwrap(p):
    """1x1 MATLAB struct arrays come back as object arrays"""
    while isinstance(p, np.ndarray) and p.dtype == object and p.size == 1:
        p = p.flat[0]
    return p


def pack_kind(p):
    return s_(p.kind)


def pack_value(p):
    """packed MATLAB value -> (cls, cplx, dims, flat column-major data) or
    ('cell', dims, [items]) / ('struct', dims, fields, [items])"""
    p = unwrap(p)
    k = pack_kind(p)
    if k == 'num':
        cls = s_(p.cls)
        dims = [int(v) for v in np.asarray(p.size).ravel()]
        val = np.asarray(p.val)
        cplx = not b_(p.isreal)
        flat = val.ravel(order='F')
        if flat.size != int(np.prod(dims)):
            flat = np.reshape(val, dims, order='F').ravel(order='F')
        return ('num', cls, cplx, dims, flat)
    if k == 'char':
        a = np.asarray(p.val)
        dims = list(a.shape) if a.ndim >= 2 else [1, a.size]
        if a.dtype.kind == 'U':
            codes = np.array([ord(ch) if ch else 0 for ch in a.ravel(order='F')], dtype=np.uint16)
        else:
            codes = a.ravel(order='F').astype(np.uint16)
        return ('char', dims, codes)
    if k == 'cell':
        a = np.asarray(p.val)
        dims = list(a.shape) if a.ndim >= 2 else [1, a.size]
        return ('cell', dims, [pack_value(e) for e in a.ravel(order='F')])
    if k == 'struct':
        dims = [int(v) for v in np.asarray(p.size).ravel()]
        f = np.asarray(p.fields)
        names = [s_(e) for e in f.ravel(order='F')]
        v = np.asarray(p.val)    # numel x nfields cell
        items = []
        n = int(np.prod(dims))
        for i in range(n):
            items.append([pack_value(v[i, j]) for j in range(len(names))])
        return ('struct', dims, names, items)
    if k == 'fh':
        return ('fh', s_(p.val))
    return ('unsupported', k)


# ---- building and reading mrt values ------------------------------------
class Runtime:
    def __init__(self, lib):
        self.lib = lib
        self.ctx = C.create_string_buffer(CTX_SIZE)
        lib.mrt_ctx_init(self.ctx)

    def errid(self):
        return C.string_at(C.addressof(self.ctx) + OFF_ERRID).decode('latin-1')

    def errmsg(self):
        return C.string_at(C.addressof(self.ctx) + OFF_ERRMSG).decode('latin-1')

    def warnid(self):
        return C.string_at(C.addressof(self.ctx) + OFF_WARNID).decode('latin-1')

    def clear(self):
        C.memset(C.addressof(self.ctx) + OFF_ERRID, 0, 128)
        C.memset(C.addressof(self.ctx) + OFF_WARNID, 0, 128)

    def _dims(self, dims):
        d = (C.c_ssize_t * MAXND)()
        for i, v in enumerate(dims[:MAXND]):
            d[i] = v
        return d, max(2, len(dims))

    def make(self, pv):
        kind = pv[0]
        lib = self.lib
        if kind == 'num':
            _, cls, cplx, dims, flat = pv
            c = MRT_LOGICAL if cls == 'logical' else MRT_DOUBLE
            d, nd = self._dims(dims)
            v = lib.mrt_new(self.ctx, c, int(cplx and c == MRT_DOUBLE), nd, d)
            if not v:
                raise RuntimeError('mrt_new failed: ' + self.errid())
            n = v.contents.n
            if n:
                if c == MRT_LOGICAL:
                    buf = np.ascontiguousarray(flat.real != 0, dtype=np.uint8)
                elif cplx:
                    z = np.asarray(flat, dtype=complex)
                    buf = np.empty(2 * n)
                    buf[0::2] = z.real
                    buf[1::2] = z.imag
                else:
                    buf = np.ascontiguousarray(np.real(flat), dtype=np.float64)
                C.memmove(v.contents.data, buf.ctypes.data, buf.nbytes)
            return v
        if kind == 'char':
            _, dims, codes = pv
            d, nd = self._dims(dims)
            v = lib.mrt_new(self.ctx, MRT_CHAR, 0, nd, d)
            if v.contents.n:
                buf = np.ascontiguousarray(codes, dtype=np.uint16)
                C.memmove(v.contents.data, buf.ctypes.data, buf.nbytes)
            return v
        if kind == 'cell':
            _, dims, items = pv
            d, nd = self._dims(dims)
            v = lib.mrt_new(self.ctx, MRT_CELL, 0, nd, d)
            arr = C.cast(v.contents.data, C.POINTER(C.c_void_p))
            for i, e in enumerate(items):
                old = arr[i]
                if old:
                    lib.mrt_free(C.cast(old, VP))
                arr[i] = C.cast(self.make(e), C.c_void_p).value
            return v
        if kind == 'struct':
            _, dims, names, items = pv
            d, nd = self._dims(dims)
            nm = (C.c_char_p * max(1, len(names)))(*[s.encode() for s in names])
            v = lib.mrt_new_struct(self.ctx, nd, d, len(names), nm)
            arr = C.cast(v.contents.data, C.POINTER(C.c_void_p))
            nf = len(names)
            for i, row in enumerate(items):
                for j, e in enumerate(row):
                    old = arr[i * nf + j]
                    if old:
                        lib.mrt_free(C.cast(old, VP))
                    arr[i * nf + j] = C.cast(self.make(e), C.c_void_p).value
            return v
        raise NotImplementedError(kind)

    def read(self, vp):
        """mrt value -> same tuple form as pack_value"""
        v = vp.contents
        dims = [v.dim[i] for i in range(v.nd)]
        n = v.n
        if v.cls in (MRT_DOUBLE, MRT_LOGICAL):
            if v.cls == MRT_LOGICAL:
                flat = np.array(C.cast(v.data, C.POINTER(C.c_uint8))[:n], dtype=float) if n else np.zeros(0)
                return ('num', 'logical', False, dims, flat)
            if v.cplx:
                raw = np.array(C.cast(v.data, C.POINTER(C.c_double))[:2 * n]) if n else np.zeros(0)
                flat = raw[0::2] + 1j * raw[1::2] if n else np.zeros(0, dtype=complex)
                if n:
                    flat = np.empty(n, dtype=complex)
                    flat.real = raw[0::2]
                    flat.imag = raw[1::2]
                return ('num', 'double', True, dims, flat)
            flat = np.array(C.cast(v.data, C.POINTER(C.c_double))[:n]) if n else np.zeros(0)
            return ('num', 'double', False, dims, flat)
        if v.cls == MRT_CHAR:
            codes = np.array(C.cast(v.data, C.POINTER(C.c_uint16))[:n], dtype=np.uint16) if n else \
                np.zeros(0, dtype=np.uint16)
            return ('char', dims, codes)
        if v.cls == MRT_CELL:
            arr = C.cast(v.data, C.POINTER(C.c_void_p))
            return ('cell', dims, [self.read(C.cast(arr[i], VP)) for i in range(n)])
        if v.cls == MRT_STRUCT:
            nf = v.nf
            names = [v.fn[j].decode() for j in range(nf)]
            arr = C.cast(v.data, C.POINTER(C.c_void_p))
            items = [[self.read(C.cast(arr[i * nf + j], VP)) for j in range(nf)] for i in range(n)]
            return ('struct', dims, names, items)
        return ('fh', '?')


# ---- comparison ------------------------------------------------------------
def ulps(a, b):
    """distance in units of the last place between two finite doubles"""
    ia = struct.unpack('<q', struct.pack('<d', a))[0]
    ib = struct.unpack('<q', struct.pack('<d', b))[0]
    if ia < 0:
        ia = -(ia & 0x7fffffffffffffff)
    if ib < 0:
        ib = -(ib & 0x7fffffffffffffff)
    return abs(ia - ib)


def cmp_real(r, m, maxulp):
    """returns (ok, worst ulp, message)"""
    worst = 0
    for i, (x, y) in enumerate(zip(r, m)):
        x = float(x)
        y = float(y)
        if math.isnan(x) or math.isnan(y):
            if math.isnan(x) != math.isnan(y):
                return False, worst, 'element %d: MATLAB %r, C %r' % (i + 1, x, y)
            continue
        if x == y:
            if x == 0 and math.copysign(1, x) != math.copysign(1, y):
                return False, worst, 'element %d: sign of zero (MATLAB %r, C %r)' % (i + 1, x, y)
            continue
        if math.isinf(x) or math.isinf(y):
            return False, worst, 'element %d: MATLAB %r, C %r' % (i + 1, x, y)
        u = ulps(x, y)
        worst = max(worst, u)
        if u > maxulp:
            return False, worst, 'element %d: MATLAB %r, C %r (%d ulp)' % (i + 1, x, y, u)
    return True, worst, ''


def norm_dims(d):
    d = list(d)
    while len(d) > 2 and d[-1] == 1:
        d.pop()
    return d


# complex results of these functions are ill-conditioned (|w log z| of
# a few units): allow this many times the normwise tolerance
COND = {'power': 4}


def compare(ref, got, maxulp, where='out'):
    """ref/got: tuples from pack_value / Runtime.read"""
    if ref[0] != got[0]:
        return False, 0, '%s: kind %s, C %s' % (where, ref[0], got[0])
    kind = ref[0]
    if kind == 'num':
        _, rc, rx, rd, rf = ref
        _, gc, gx, gd, gf = got
        if rc != gc:
            return False, 0, '%s: class %s, C %s' % (where, rc, gc)
        if norm_dims(rd) != norm_dims(gd):
            return False, 0, '%s: size %s, C %s' % (where, rd, gd)
        if rx != gx:
            return False, 0, '%s: complex flag %s, C %s' % (where, rx, gx)
        if rx:
            # complex results: non-finite parts and signed zeros exact,
            # finite elements within 2*maxulp eps of |w| (normwise: the
            # complex functions of two math libraries differ in how they
            # round the smaller part)
            rz = np.asarray(rf, dtype=complex)
            gz = np.asarray(gf, dtype=complex)
            worst = 0
            for i, (w, z) in enumerate(zip(rz, gz)):
                fin = all(math.isfinite(v) for v in (w.real, w.imag, z.real, z.imag))
                if not fin:
                    for part, a, b in (('real', w.real, z.real), ('imag', w.imag, z.imag)):
                        ok, _, msg = cmp_real([a], [b], maxulp)
                        if not ok:
                            return False, 0, '%s (%s part): element %d: %s' % (where, part, i + 1, msg)
                    continue
                for part, a, b in (('real', w.real, z.real), ('imag', w.imag, z.imag)):
                    if a == 0 and b == 0 and math.copysign(1, a) != math.copysign(1, b):
                        return False, 0, '%s (%s part): element %d: sign of zero (MATLAB %r, C %r)' % (
                            where, part, i + 1, a, b)
                if w == z:
                    continue
                err = abs(z - w) / max(abs(w), 2.2250738585072014e-308) / 2.220446049250313e-16
                worst = max(worst, int(math.ceil(err)))
                if err > 2 * maxulp:
                    return False, worst, '%s: element %d: MATLAB %r, C %r (%.1f eps normwise)' % (
                        where, i + 1, w, z, err)
            return True, worst, ''
        ok, w, msg = cmp_real(np.real(rf), gf, maxulp)
        return ok, w, ('%s: %s' % (where, msg)) if msg else ''
    if kind == 'char':
        if norm_dims(ref[1]) != norm_dims(got[1]) and not (np.prod(ref[1]) == 0 == np.prod(got[1])
                                                         and False):
            return False, 0, '%s: char size %s, C %s' % (where, ref[1], got[1])
        if not np.array_equal(ref[2], got[2]):
            return False, 0, '%s: char %r, C %r' % (where, ''.join(map(chr, ref[2])),
                                                     ''.join(map(chr, got[2])))
        return True, 0, ''
    if kind == 'cell':
        if norm_dims(ref[1]) != norm_dims(got[1]):
            return False, 0, '%s: cell size %s, C %s' % (where, ref[1], got[1])
        worst = 0
        for i, (a, b) in enumerate(zip(ref[2], got[2])):
            ok, w, msg = compare(a, b, maxulp, '%s{%d}' % (where, i + 1))
            worst = max(worst, w)
            if not ok:
                return False, worst, msg
        return True, worst, ''
    if kind == 'struct':
        if norm_dims(ref[1]) != norm_dims(got[1]) or ref[2] != got[2]:
            return False, 0, '%s: struct %s %s, C %s %s' % (where, ref[1], ref[2], got[1], got[2])
        worst = 0
        for i, (ra, ga) in enumerate(zip(ref[3], got[3])):
            for j, (a, b) in enumerate(zip(ra, ga)):
                ok, w, msg = compare(a, b, maxulp, '%s(%d).%s' % (where, i + 1, ref[2][j]))
                worst = max(worst, w)
                if not ok:
                    return False, worst, msg
        return True, worst, ''
    return False, 0, '%s: cannot compare kind %s' % (where, kind)


def fmt(p):
    if p is None:
        return 'None'
    if p[0] == 'num':
        v = np.asarray(p[4])
        return '%s%s%s %s' % (p[1], 'x'.join(map(str, p[3])), ' complex' if p[2] else '',
                               np.array2string(v, precision=17, max_line_width=10**6))
    if p[0] == 'char':
        return 'char%s %r' % ('x'.join(map(str, p[1])), ''.join(map(chr, p[2])))
    if p[0] == 'cell':
        return 'cell%s {%s}' % ('x'.join(map(str, p[1])), '; '.join(fmt(e) for e in p[2]))
    return str(p[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lib', default=os.path.join(ROOT, 'build', 'libmrt.so'))
    ap.add_argument('--ref', default=os.path.join(ROOT, 'matlab', 'ref', 'out', 'ref_temel.mat'))
    ap.add_argument('--only', nargs='*', default=[])
    ap.add_argument('--show', type=int, default=40)
    ap.add_argument('--ulp', type=int, default=2)
    ap.add_argument('--strict', action='store_true', help='exit 1 on any FAIL')
    ap.add_argument('--detail', nargs='*', default=[], help='print inputs and both results of these case ids')
    a = ap.parse_args()

    lib = load_lib(a.lib)
    rt = Runtime(lib)
    d = sio.loadmat(a.ref, squeeze_me=False, struct_as_record=False, chars_as_strings=False)
    cases = d['cases'].ravel()

    stat = Counter()
    fails = []
    notimpl = Counter()
    ulp_hist = Counter()
    per_fn = defaultdict(Counter)
    for x in cases:
        cid = s_(x.id)
        if a.only and not any(cid.startswith('temel/' + p) or cid.startswith(p) for p in a.only):
            continue
        op = s_(x.op)
        nout = int(n_(x.nout))
        if b_(x.harness):
            stat['harness'] += 1
            continue
        if not lib.mrt_lookup(op.encode()):
            notimpl[op] += 1
            stat['notimpl'] += 1
            continue
        try:
            args = [pack_value(p) for p in np.asarray(x.args).ravel(order='F')]
        except Exception as e:  # noqa: BLE001
            stat['skip'] += 1
            continue
        if any(p[0] in ('unsupported', 'fh') for p in args):
            stat['skip'] += 1
            continue
        rt.clear()
        ins = [rt.make(p) for p in args]
        inarr = (VP * max(1, len(ins)))(*ins)
        outarr = (VP * max(1, nout))()
        rc = lib.mrt_call(rt.ctx, op.encode(), nout, outarr, len(ins), inarr)
        ok_ref = b_(x.ok)
        verdict, msg, worst = True, '', 0
        if not ok_ref:
            rid = s_(x.errid)
            if rc == 0:
                verdict, msg = False, 'MATLAB error %s, C returned a value' % rid
            elif rt.errid() != rid:
                verdict, msg = False, 'error id: MATLAB %s, C %s (%s)' % (rid, rt.errid(), rt.errmsg())
        else:
            if rc != 0:
                verdict, msg = False, 'C error %s: %s' % (rt.errid(), rt.errmsg())
            else:
                if nout == 1:
                    ref = pack_value(x.out)
                    got = rt.read(outarr[0])
                else:
                    ref = pack_value(x.out)
                    got = ('cell', ref[1], [rt.read(outarr[i]) for i in range(nout)])
                verdict, worst, msg = compare(ref, got, a.ulp * COND.get(op, 1))
                rw = s_(x.warnid)
                if verdict and rw != rt.warnid():
                    verdict, msg = False, 'warning: MATLAB %r, C %r' % (rw, rt.warnid())
        got = None
        if rc == 0:
            try:
                got = rt.read(outarr[0]) if nout == 1 else ('cell', [1, nout], [rt.read(outarr[i]) for i in range(nout)])
            except Exception:  # noqa: BLE001
                got = None
        if rc == 0:
            for i in range(nout):
                if outarr[i]:
                    lib.mrt_free(outarr[i])
        for v in ins:
            lib.mrt_free(v)
        if cid in a.detail or cid[6:] in a.detail:
            print('== %s  %s(nout=%d)' % (cid, op, nout))
            for i, p in enumerate(args):
                print('   in%d: %s' % (i + 1, fmt(p)))
            if ok_ref:
                print('   MATLAB: %s  warn=%r' % (fmt(pack_value(x.out)), s_(x.warnid)))
            else:
                print('   MATLAB error: %s %s' % (s_(x.errid), s_(x.errmsg)))
            print('   C     : %s' % (fmt(got) if (rc == 0 and ok_ref) else 'rc=%d %s %s' % (rc, rt.errid(), rt.errmsg())))
        if verdict:
            stat['pass'] += 1
            per_fn[op]['pass'] += 1
            ulp_hist[min(worst, 99)] += 1
        else:
            stat['FAIL'] += 1
            per_fn[op]['FAIL'] += 1
            fails.append((cid, msg))

    print('cases: pass %d  FAIL %d  not implemented %d  skipped %d  harness %d' % (
        stat['pass'], stat['FAIL'], stat['notimpl'], stat['skip'], stat['harness']))
    print('worst ulp (complex: eps normwise) of passing double results: ' +
          ', '.join('%d:%d' % (k, ulp_hist[k]) for k in sorted(ulp_hist)))
    bad = sorted(((f, c['FAIL'], c['pass']) for f, c in per_fn.items() if c['FAIL']), key=lambda t: -t[1])
    if bad:
        print('functions with FAILs: ' + ', '.join('%s %d/%d' % (f, n, n + p) for f, n, p in bad))
    for cid, msg in fails[:a.show]:
        print('FAIL %s: %s' % (cid, msg))
    if notimpl and not a.only:
        print('not implemented (%d functions): %s' % (len(notimpl), ' '.join(sorted(notimpl))))
    return 1 if (a.strict and stat['FAIL']) else 0


if __name__ == '__main__':
    sys.exit(main())
