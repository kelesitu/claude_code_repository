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
# single and integer classes: mrt class number and numpy type
XNUM = {'single': (7, np.float32), 'int8': (8, np.int8), 'uint8': (9, np.uint8), 'int16': (10, np.int16),
        'uint16': (11, np.uint16), 'int32': (12, np.int32), 'uint32': (13, np.uint32), 'int64': (14, np.int64),
        'uint64': (15, np.uint64)}
XNUM_BY_ID = {v[0]: (k, v[1]) for k, v in XNUM.items()}
MAXND = 8


class Val(C.Structure):
    _fields_ = [('refs', C.c_long), ('cls', C.c_int), ('cplx', C.c_int), ('nd', C.c_int),
                ('n', C.c_ssize_t), ('dim', C.c_ssize_t * MAXND), ('data', C.c_void_p),
                ('nf', C.c_int), ('fn', C.POINTER(C.c_char_p))]


VP = C.POINTER(Val)
CTX_SIZE = 65536          # larger than sizeof(mrt_ctx)
OFF_ERRID, OFF_ERRMSG, OFF_WARNID = 0, 128, 128 + 1024


# OpenBLAS kernel choice: the Sandybridge (AVX, no FMA) kernels round like
# MATLAB's MKL on the small reference matrices (e.g. LU of [1 2 3;4 5 6;7 8 9]
# keeps MATLAB's tiny last pivot, the FMA kernels make it exactly zero).
# Must be set before the library is loaded.
os.environ.setdefault('OPENBLAS_CORETYPE', 'Sandybridge')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')


def load_lib(path):
    lib = C.CDLL(path)
    bad = lib.mrt__table_check()
    if bad:
        raise SystemExit('mrt builtin table out of strcmp order at entry %d (mrt_builtins.h / mrt_ctrlfns.h)' % bad)
    lib.mrt_ctx_init.argtypes = [C.c_void_p]
    lib.mrt_new.argtypes = [C.c_void_p, C.c_int, C.c_int, C.c_int, C.POINTER(C.c_ssize_t)]
    lib.mrt_new.restype = VP
    lib.mrt_new_struct.argtypes = [C.c_void_p, C.c_int, C.POINTER(C.c_ssize_t), C.c_int,
                                   C.POINTER(C.c_char_p)]
    lib.mrt_new_struct.restype = VP
    lib.mrt_free.argtypes = [VP]
    lib.mrt_new_func.argtypes = [C.c_void_p, C.c_char_p]
    lib.mrt_new_func.restype = VP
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

    def warnmsg(self):
        return C.string_at(C.addressof(self.ctx) + OFF_WARNID + 128).decode('latin-1')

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
        if kind == 'num' and pv[1] in XNUM:
            _, cls, cplx, dims, flat = pv
            cid, dt = XNUM[cls]
            d, nd = self._dims(dims)
            v = lib.mrt_new(self.ctx, cid, int(bool(cplx) and cls == 'single'), nd, d)
            if not v:
                raise RuntimeError('mrt_new failed: ' + self.errid())
            n = v.contents.n
            if n:
                if cplx:
                    z = np.asarray(flat, dtype=complex)
                    buf = np.empty(2 * n, dtype=dt)
                    buf[0::2] = z.real
                    buf[1::2] = z.imag
                else:
                    buf = np.ascontiguousarray(np.asarray(flat).real, dtype=dt)
                C.memmove(v.contents.data, buf.ctypes.data, buf.nbytes)
            return v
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
        if kind == 'fh':
            v = lib.mrt_new_func(self.ctx, pv[1].encode())
            if not v:
                raise RuntimeError('mrt_new_func failed: ' + self.errid())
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
                flat = np.zeros(0, dtype=complex)
                if n:
                    flat = np.empty(n, dtype=complex)
                    flat.real = raw[0::2]
                    flat.imag = raw[1::2]
                return ('num', 'double', True, dims, flat)
            flat = np.array(C.cast(v.data, C.POINTER(C.c_double))[:n]) if n else np.zeros(0)
            return ('num', 'double', False, dims, flat)
        if v.cls in XNUM_BY_ID:
            name, dt = XNUM_BY_ID[v.cls]
            m = 2 * n if v.cplx else n
            raw = np.ctypeslib.as_array(C.cast(v.data, C.POINTER(np.ctypeslib.as_ctypes_type(dt))), (m,)).copy() \
                if m else np.zeros(0, dtype=dt)
            if v.cplx:
                flat = raw[0::2].astype(complex) + 1j * raw[1::2].astype(complex)
                return ('num', name, True, dims, flat)
            return ('num', name, False, dims, raw)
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
# a few units): allow this many times the normwise tolerance.
# sinpi/cospi: mrt's are correctly rounded (pi r as a double-double);
# MATLAB's are up to 4 ulp from the true value at doubles next to simple
# fractions (sinpi(1.0833333333333333) is sin(pi/12), not of the double)
COND = {'power': 4, 'sinpi': 2, 'cospi': 2}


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
        if rc in XNUM and rc != 'single':
            # integer classes: exact
            for i, (a, b) in enumerate(zip(np.asarray(rf).ravel(), np.asarray(gf).ravel())):
                if int(a) != int(b):
                    return False, 0, '%s: element %d: MATLAB %d, C %d' % (where, i + 1, int(a), int(b))
            return True, 0, ''
        if rc == 'single' and not rx:
            # single: ulps of float32
            worst = 0
            for i, (a, b) in enumerate(zip(np.asarray(rf, dtype=np.float32), np.asarray(gf, dtype=np.float32))):
                if (np.isnan(a) and np.isnan(b)) or (a == b and np.signbit(a) == np.signbit(b)):
                    continue
                if np.isnan(a) or np.isnan(b) or np.isinf(a) or np.isinf(b) or a == b:
                    return False, worst, '%s: element %d: MATLAB %r, C %r' % (where, i + 1, a, b)
                ia = int(np.array(a).view(np.int32))
                ib = int(np.array(b).view(np.int32))
                ia = ia if ia >= 0 else -(1 << 31) - ia
                ib = ib if ib >= 0 else -(1 << 31) - ib
                u = abs(ia - ib)
                worst = max(worst, u)
                if u > maxulp:
                    return False, worst, '%s: element %d: MATLAB %r, C %r (%d single ulp)' % (where, i + 1, a, b, u)
            return True, worst, ''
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
                err = min(err, 1e18)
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


# ---- linear algebra: LAPACK-based results --------------------------------
# On Linux mrt calls OpenBLAS's LAPACK, MATLAB calls MKL: the same routines,
# but blocked kernels round differently. For these functions a result that
# is not within --ulp is accepted when it is normwise close (non-finite
# pattern, class, size and complex flag still exact). Ill-posed inputs
# (singular / ill-conditioned / defective matrices, or a case where MATLAB
# warned) get a loose tolerance; those passes are counted separately. The
# exact check is the N4 round on the user's machine with MATLAB's LAPACK.
LINALG = set(('mtimes mldivide mrdivide mpower inv det trace rcond cond norm vecnorm '
              'linsolve lu chol qr svd rank null orth pinv eig balance hess schur '
              'expm logm sqrtm poly '
              # algorithms whose rounding differs from MATLAB's below 1e-11
              # (QR/eig based, or griddedInterpolant's own spline forms)
              'polyfit roots residue interp1 interp2 spline').split())
TOL_LIN = 1e-11
TOL_LOOSE = 1e-5
ILL = ('/Sg', '/H8', '/Bad', '/Def', 'tekil', '/hilb', 'defekt', 'rankeksik', '/RD',
       '/Nn', 'sifir', '/nan', 'buyuk')


def close(ref, got, tol, where='out'):
    """normwise comparison: returns (ok, relative error, message)"""
    if ref[0] != got[0]:
        return False, 0.0, '%s: kind %s, C %s' % (where, ref[0], got[0])
    if ref[0] == 'cell':
        if norm_dims(ref[1]) != norm_dims(got[1]):
            return False, 0.0, '%s: cell size %s, C %s' % (where, ref[1], got[1])
        worst = 0.0
        for i, (a, b) in enumerate(zip(ref[2], got[2])):
            ok, e, msg = close(a, b, tol, '%s{%d}' % (where, i + 1))
            worst = max(worst, e)
            if not ok:
                return False, worst, msg
        return True, worst, ''
    if ref[0] == 'struct' and norm_dims(ref[1]) == norm_dims(got[1]) and list(ref[2]) == list(got[2]):
        worst = 0.0
        for k, (ra, ga) in enumerate(zip(ref[3], got[3])):
            for nm, a, b in zip(ref[2], ra, ga):
                ok, e, msg = close(a, b, tol, '%s(%d).%s' % (where, k + 1, nm))
                worst = max(worst, e)
                if not ok:
                    return False, worst, msg
        return True, worst, ''
    if ref[0] != 'num':
        ok, _, msg = compare(ref, got, 0, where)
        return ok, 0.0, msg
    _, rc, rx, rd, rf = ref
    _, gc, gx, gd, gf = got
    if rc != gc or norm_dims(rd) != norm_dims(gd) or rx != gx:
        ok, _, msg = compare(ref, got, 0, where)
        return False, 0.0, msg
    r = np.asarray(rf, dtype=complex if rx else float)
    g = np.asarray(gf, dtype=complex if rx else float)
    for part in ((np.real, np.imag) if rx else (np.real,)):
        pr, pg = part(r), part(g)
        fr, fg = np.isfinite(pr), np.isfinite(pg)
        same = (fr == fg) & (fr | (pr == pg) | (np.isnan(pr) & np.isnan(pg)))
        if not same.all():
            i = int(np.argmin(same))
            return False, 0.0, '%s: element %d non-finite: MATLAB %r, C %r' % (where, i + 1, r[i], g[i])
    fin = np.isfinite(r)
    if not fin.any():
        return True, 0.0, ''
    scale = np.max(np.abs(r[fin]))
    err = np.max(np.abs(r[fin] - g[fin]))
    rel = err / scale if scale > 0 else err
    if rel > tol:
        i = int(np.argmax(np.where(fin, np.abs(r - g), -1)))
        return False, rel, '%s: element %d: MATLAB %r, C %r (normwise %.2g)' % (where, i + 1, r[i], g[i], rel)
    return True, rel, ''


# decompositions whose vectors are unique only up to a unit factor per
# column (sign, or complex phase): MKL and OpenBLAS may choose differently
SIGNOPS = set('svd null orth eig qr schur hess'.split())


def close_cols(ref, got, tol, where='out'):
    """like close(), but each column of a matrix result may differ by a
    unit factor (+-1, or a complex phase)"""
    if ref[0] == 'cell' and got[0] == 'cell' and norm_dims(ref[1]) == norm_dims(got[1]):
        worst = 0.0
        for i, (a, b) in enumerate(zip(ref[2], got[2])):
            ok, e, msg = close_cols(a, b, tol, '%s{%d}' % (where, i + 1))
            worst = max(worst, e)
            if not ok:
                return False, worst, msg
        return True, worst, ''
    ok, e, msg = close(ref, got, tol, where)
    if ok or ref[0] != 'num' or got[0] != 'num':
        return ok, e, msg
    _, rc, rx, rd, rf = ref
    _, gc, gx, gd, gf = got
    if rc != gc or norm_dims(rd) != norm_dims(gd) or rx != gx or len(norm_dims(rd)) != 2:
        return ok, e, msg
    m, n = norm_dims(rd)
    r = np.reshape(np.asarray(rf, dtype=complex if rx else float), (m, n), order='F')
    g = np.reshape(np.asarray(gf, dtype=complex if rx else float), (m, n), order='F')
    if not (np.isfinite(r).all() and np.isfinite(g).all()):
        return ok, e, msg
    scale = max(np.max(np.abs(r)), 1e-300) if r.size else 1.0
    worst = 0.0
    for j in range(n):
        dot = np.vdot(r[:, j], g[:, j])
        u = dot / abs(dot) if abs(dot) > 0 else 1.0
        if not rx:
            u = 1.0 if np.real(u) >= 0 else -1.0
        elif m and abs(np.max(np.abs(r[:, j].real) + np.abs(r[:, j].imag)) - 1) < 1e-12 and \
                abs(np.max(np.abs(g[:, j].real) + np.abs(g[:, j].imag)) - 1) < 1e-12:
            # xGGEV scaling (largest |re|+|im| is 1) depends on the phase
            u = dot / np.vdot(r[:, j], r[:, j])
        err = np.max(np.abs(g[:, j] - u * r[:, j])) / scale if m else 0.0
        worst = max(worst, err)
        if err > tol:
            return False, worst, '%s: column %d differs beyond a unit factor (normwise %.2g)' % (where, j + 1, err)
    return True, worst, ''


def _schur_d(T1, T2, tol):
    """diagonal unitary D with T2 = D' T1 D for upper triangular T1, T2
    (None when there is none)"""
    n = T1.shape[0]
    d = np.ones(n, dtype=complex)
    scale = max(np.max(np.abs(T1)), 1e-300)
    for j in range(1, n):
        i = int(np.argmax(np.abs(T1[:j, j])))
        if abs(T1[i, j]) > tol * scale:
            q = T2[i, j] / T1[i, j]
            d[j] = d[i] * q / abs(q) if abs(q) > 0 else 1.0
    return d


def close_schur(ref, got, tol):
    """complex Schur forms equal up to a diagonal unitary similarity
    (the phases depend on the rounding inside the QR iteration):
    U2 = U1*D, T2 = D'*T1*D"""
    def mat(p):
        _, c, x, dims, flat = p
        m, n = norm_dims(dims)
        return np.reshape(np.asarray(flat, dtype=complex if x else float), (m, n), order='F')
    if ref[0] == 'cell' and got[0] == 'cell' and len(ref[2]) == 2 and len(got[2]) == 2:
        pu, pt, gu, gt = ref[2][0], ref[2][1], got[2][0], got[2][1]
    elif ref[0] == 'num' and got[0] == 'num':
        pu = gu = None
        pt, gt = ref, got
    else:
        return False, 0.0, 'schur: unexpected structure'
    if pt[0] != 'num' or gt[0] != 'num' or not pt[2] or not gt[2] or \
            norm_dims(pt[3]) != norm_dims(gt[3]):
        return False, 0.0, 'schur: not a complex Schur form'
    T1, T2 = mat(pt), mat(gt)
    if not (np.isfinite(T1).all() and np.isfinite(T2).all()):
        return False, 0.0, 'schur: non-finite'
    if pu is not None:
        if pu[0] != 'num' or gu[0] != 'num' or norm_dims(pu[3]) != norm_dims(gu[3]):
            return False, 0.0, 'schur: U differs in shape'
        U1, U2 = mat(pu), mat(gu)
        d = np.array([np.vdot(U1[:, j], U2[:, j]) for j in range(U1.shape[1])])
        d = np.where(np.abs(d) > 0, d / np.where(np.abs(d) > 0, np.abs(d), 1), 1)
        eu = np.max(np.abs(U2 - U1 * d[None, :])) / max(np.max(np.abs(U1)), 1e-300) if U1.size else 0.0
    else:
        d = _schur_d(T1, T2, tol)
        eu = 0.0
    et = np.max(np.abs(T2 - np.conj(d)[:, None] * T1 * d[None, :])) / max(np.max(np.abs(T1)), 1e-300) \
        if T1.size else 0.0
    err = max(eu, et)
    if err > tol:
        return False, err, 'schur: not a unitary diagonal similarity (normwise %.2g)' % err
    return True, err, ''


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
    ap.add_argument('--gen', default='', help='library of converted functions (ipc_c): ops named like '
                    'them call ipc_<op> there')
    ap.add_argument('--noerrid', action='store_true', help='compare only that an error occurred (references '
                    'made with Octave)')
    ap.add_argument('--each', action='store_true', help='a cell output that differs: list every element '
                    'that differs, not only the first')
    a = ap.parse_args()

    lib = load_lib(a.lib)
    rt = Runtime(lib)
    gen = C.CDLL(a.gen) if a.gen else None
    genfn = {}

    def gen_lookup(op):
        if gen is None:
            return None
        if op not in genfn:
            try:
                f = getattr(gen, 'ipc_' + op)
                f.argtypes = [C.c_void_p, C.c_int, C.POINTER(VP), C.c_int, C.POINTER(VP)]
                f.restype = C.c_int
            except AttributeError:
                f = None
            genfn[op] = f
        return genfn[op]
    d = sio.loadmat(a.ref, squeeze_me=False, struct_as_record=False, chars_as_strings=False)
    cases = d['cases'].ravel()

    stat = Counter()
    fails = []
    notimpl = Counter()
    ulp_hist = Counter()
    per_fn = defaultdict(Counter)
    linstat = Counter()
    warntext = []
    linworst = defaultdict(float)
    for x in cases:
        cid = s_(x.id)
        if a.only and not any(cid.startswith('temel/' + p) or cid.startswith(p) for p in a.only):
            continue
        op = s_(x.op)
        nout = int(n_(x.nout))
        if b_(x.harness):
            stat['harness'] += 1
            continue
        gfn = gen_lookup(op)
        if not gfn and not lib.mrt_lookup(op.encode()):
            notimpl[op] += 1
            stat['notimpl'] += 1
            continue
        try:
            args = [pack_value(p) for p in np.asarray(x.args).ravel(order='F')]
        except Exception as e:  # noqa: BLE001
            stat['skip'] += 1
            continue
        # anonymous functions need the converter; named handles are built
        if any(p[0] == 'unsupported' or (p[0] == 'fh' and (p[1].startswith('@') or
                                                          not lib.mrt_lookup(p[1].encode())))
               for p in args):
            stat['skip'] += 1
            continue
        rt.clear()
        ins = [rt.make(p) for p in args]
        inarr = (VP * max(1, len(ins)))(*ins)
        outarr = (VP * max(1, nout))()
        if gfn:
            rc = gfn(rt.ctx, nout, outarr, len(ins), inarr)
        else:
            rc = lib.mrt_call(rt.ctx, op.encode(), nout, outarr, len(ins), inarr)
        ok_ref = b_(x.ok)
        verdict, msg, worst = True, '', 0
        if not ok_ref:
            rid = s_(x.errid)
            if rc == 0:
                verdict, msg = False, 'MATLAB error %s, C returned a value' % rid
            elif rt.errid() != rid and not a.noerrid:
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
                if not verdict and a.each and nout == 1 and ref[0] == 'cell' and got[0] == 'cell' and \
                        len(ref[2]) == len(got[2]):
                    bad = []
                    for i, (r1, g1) in enumerate(zip(ref[2], got[2])):
                        v1, _, m1 = compare(r1, g1, a.ulp * COND.get(op, 1), 'out{%d}' % (i + 1))
                        if not v1:
                            bad.append(m1)
                    msg = '%d elements differ: %s' % (len(bad), ' | '.join(bad))
                if not verdict and op in LINALG:
                    rw = s_(x.warnid)
                    lin = ''
                    ok1, rel, msg1 = close(ref, got, TOL_LIN)
                    if ok1:
                        verdict, worst, lin = True, 0, 'tol'
                    elif rw or any(t in cid for t in ILL):
                        ok2, rel, msg2 = close(ref, got, TOL_LOOSE)
                        if ok2:
                            verdict, worst, lin = True, 0, 'loose'
                        else:
                            msg = msg2
                    else:
                        msg = msg1
                    if not verdict and op in SIGNOPS:
                        tol = TOL_LOOSE if (rw or any(t in cid for t in ILL)) else TOL_LIN
                        ok3, rel, msg3 = close_cols(ref, got, tol)
                        if ok3:
                            verdict, worst, lin = True, 0, 'sign'
                        elif op == 'schur':
                            ok3, rel, msg3 = close_schur(ref, got, tol)
                            if ok3:
                                verdict, worst, lin = True, 0, 'sign'
                    if verdict:
                        linstat[lin] += 1
                        linworst[lin] = max(linworst[lin], rel)
                rw = s_(x.warnid)
                if verdict and rw != rt.warnid():
                    verdict, msg = False, 'warning: MATLAB %r, C %r' % (rw, rt.warnid())
                elif verdict and rw and s_(x.warn) != rt.warnmsg():
                    warntext.append((cid, s_(x.warn), rt.warnmsg()))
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
    if linstat:
        print('linear algebra passes outside --ulp: normwise <= %g: %d (worst %.2g); loose <= %g '
              '(ill-posed input or MATLAB warned): %d (worst %.2g)' % (
                  TOL_LIN, linstat['tol'], linworst['tol'], TOL_LOOSE, linstat['loose'], linworst['loose']))
        if linstat['sign']:
            print('  of which vector columns differ by a sign/phase only: %d (worst %.2g)' % (
                linstat['sign'], linworst['sign']))
    if warntext:
        print('same warning id, different text (not counted as FAIL): %d' % len(warntext))
        for cid, w1, w2 in warntext[:a.show]:
            print('  %s: MATLAB %r, C %r' % (cid, w1, w2))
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
