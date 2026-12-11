#!/usr/bin/env python3
"""Replay the MATLAB 'rasgele' reference cases through the mrt runtime.

    python3 tests/py/ref_rasgele_check.py [--lib build/libmrt.so]
        [--ref matlab/ref/out/ref_rasgele.mat] [--only PREFIX ...] [--show N]

ref_rasgele.mat (ip_ref_cases_rasgele.m, run through ip_ref_rasgele.m)
holds random-number calls from known generator states. Each case is
replayed on one mrt context:
  - generator name + seed -> rng(seed, gen); 'varsayilan' -> rng('default')
  - 'dizi'  -> several calls in a row, results compared one by one
  - 'durum' -> calls, then the stream's Type, Seed and State (all 625 words
               for twister) are compared
  - other   -> one call, the result compared
Random values must be bit-identical (0 ulp); randn of the Inversion
generators (philox, threefry) may differ by up to 4 ulp. RandStream objects ('akis'),
legacy seeding ('eski') and generators mrt does not have yet are counted
as "not implemented".
"""
import argparse
import ctypes as C
import os
import sys
from collections import Counter

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ref_temel_check as T  # noqa: E402

ROOT = T.ROOT


def text(p):
    return ''.join(chr(int(c)) for c in p[2]) if p[0] == 'char' else None


class Replay:
    def __init__(self, lib):
        self.lib = lib
        self.rt = T.Runtime(lib)

    def call(self, fn, args, nout=1):
        rt = self.rt
        ins = [rt.make(p) for p in args]
        inarr = (T.VP * max(1, len(ins)))(*ins)
        outarr = (T.VP * max(1, nout))()
        rc = self.lib.mrt_call(rt.ctx, fn.encode(), nout, outarr, len(ins), inarr)
        if rc != 0:
            return None
        return [rt.read(outarr[i]) for i in range(nout)]

    def seed(self, src, seed):
        if src == 'varsayilan':
            return self.call('rng', [('char', [1, 7], np.array([ord(c) for c in 'default'], np.uint16))], 0)
        name = ('char', [1, len(src)], np.array([ord(c) for c in src], np.uint16))
        return self.call('rng', [seed, name], 0)


# durum reads the RandStream: its Type is the stream algorithm name
STREAM_TYPE = {'mt19937ar': 'twister', 'dsfmt19937': 'simdTwister', 'mrg32k3a': 'combRecursive',
               'mlfg6331_64': 'multFibonacci', 'philox4x32_10': 'philox', 'threefry4x64_20': 'threefry',
               'mcg16807': 'v4', 'swb2712': 'v5uniform', 'shr3cong': 'v5normal'}


# Inversion normals (AS 241 here): MATLAB's central formula differs in the
# last bits on a few percent of the draws; 'v4' (polar method) differs by
# 1-2 ulp on about 0.1% of the draws (MATLAB's log)
INVERSION = ('philox', 'threefry', 'v4')
INV_ULP = 4


def as_double(p):
    """rng settings hold uint32 Seed/State; mrt has no integer classes and
    returns them as double (same values)"""
    if p[0] == 'num' and p[1] != 'double' and p[1] != 'logical':
        return ('num', 'double') + tuple(p[2:])
    if p[0] == 'struct':
        return ('struct', p[1], p[2], [[as_double(v) for v in it] for it in p[3]])
    if p[0] == 'cell':
        return ('cell', p[1], [as_double(v) for v in p[2]])
    return p


def u64_as_double(r, g):
    """A uint64 State (multFibonacci) is N-by-1 uint64 in MATLAB; mrt gives
    the lossless N-by-2 [high low] doubles that ref_rasgele2 also stores.
    ref_rasgele.mat kept double(State) (rounded), so compare in that form."""
    if (g[0] == 'num' and r[0] == 'num' and list(np.ravel(g[3])) == [130, 2]
            and list(np.ravel(r[3])) == [130, 1]):
        v = np.asarray(g[4], dtype=float).reshape(-1)
        hi, lo = v[:130].astype(np.uint64), v[130:].astype(np.uint64)
        d = ((hi << np.uint64(32)) | lo).astype(np.float64)
        return (g[0], g[1], g[2], (130, 1), d)
    return g


def state_fields(p):
    """struct tuple -> dict of fields"""
    return dict(zip(p[2], p[3][0])) if p[0] == 'struct' and p[3] else {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lib', default=os.path.join(ROOT, 'build', 'libmrt.so'))
    ap.add_argument('--ref', default=os.path.join(ROOT, 'matlab', 'ref', 'out', 'ref_rasgele.mat'))
    ap.add_argument('--only', nargs='*', default=[])
    ap.add_argument('--show', type=int, default=40)
    a = ap.parse_args()

    lib = T.load_lib(a.lib)
    R = Replay(lib)
    d = sio.loadmat(a.ref, squeeze_me=False, struct_as_record=False, chars_as_strings=False)
    stat = Counter()
    notimpl = Counter()
    fails = []
    for x in d['cases'].ravel():
        cid = T.s_(x.id)
        if a.only and not any(cid.startswith('rasgele/' + p) or cid.startswith(p) for p in a.only):
            continue
        args = [T.pack_value(p) for p in np.asarray(x.args).ravel(order='F')]
        src = text(args[0])
        if src in ('akis', 'akisc', 'eski', 'eskin'):
            notimpl[src] += 1
            stat['notimpl'] += 1
            continue
        rt = R.rt
        rt.clear()
        lib.mrt_ctx_init(rt.ctx)
        if R.seed(src, args[1]) is None:
            if not T.b_(x.ok) and rt.errid() == T.s_(x.errid):
                ok = rt.errmsg() == T.s_(x.errmsg)
                stat['pass' if ok else 'FAIL'] += 1
                if not ok:
                    fails.append((cid, 'message: MATLAB "%s", C "%s"' % (T.s_(x.errmsg), rt.errmsg())))
                continue
            if rt.errid() == 'mrt:notImplemented':
                notimpl[src] += 1
                stat['notimpl'] += 1
                continue
            fails.append((cid, 'rng: %s %s' % (rt.errid(), rt.errmsg())))
            stat['FAIL'] += 1
            continue
        what = text(args[2])
        ok_ref = T.b_(x.ok)
        if what in ('dizi', 'durum'):
            calls = [(text(c[2][0]), c[2][1:]) for c in args[3:]]
        else:
            calls = [(what, args[3:])]
        got = []
        err = None
        for fn, fa in calls:
            r = R.call(fn, fa, 1)
            if r is None:
                err = (rt.errid(), rt.errmsg())
                break
            got.append(r[0])
        if err and err[0] == 'mrt:notImplemented':
            notimpl[src + ':' + calls[0][0]] += 1
            stat['notimpl'] += 1
            continue
        verdict, msg = True, ''
        if not ok_ref:
            rid = T.s_(x.errid)
            if err is None:
                verdict, msg = False, 'MATLAB error %s, C returned a value' % rid
            elif err[0] != rid:
                verdict, msg = False, 'error id: MATLAB %s, C %s (%s)' % (rid, err[0], err[1])
            elif err[1] != T.s_(x.errmsg):
                verdict, msg = False, 'message: MATLAB "%s", C "%s"' % (T.s_(x.errmsg), err[1])
        elif err:
            verdict, msg = False, 'C error %s: %s' % err
        else:
            ref = T.pack_value(x.out)
            if what == 'dizi':
                for i, (r, g) in enumerate(zip(ref[2], got)):
                    if calls[i][0] == 'rng':
                        r = as_double(r)
                    ok, _, m = T.compare(r, g, 0)
                    if not ok:
                        verdict, msg = False, 'call %d: %s' % (i + 1, m)
                        break
            elif what == 'durum':
                st = R.call('rng', [], 1)
                rf, gf = state_fields(ref), state_fields(st[0]) if st else {}
                for f in ('Type', 'Seed', 'State'):
                    if f not in gf:
                        verdict, msg = False, 'no %s in rng()' % f
                        break
                    r = rf[f]
                    if f == 'Type' and text(r) in STREAM_TYPE:
                        t = STREAM_TYPE[text(r)]
                        r = ('char', [1, len(t)], np.array([ord(ch) for ch in t], np.uint16))
                    g = gf[f]
                    if f == 'State':
                        g = u64_as_double(r, g)
                    ok, _, m = T.compare(r, g, 0)
                    if not ok:
                        verdict, msg = False, '%s: %s' % (f, m)
                        break
            else:
                verdict, _, msg = T.compare(ref, got[0], 0)
                if not verdict and src in INVERSION and what == 'randn':
                    verdict, _, msg = T.compare(ref, got[0], INV_ULP)
                    if verdict:
                        stat['ulp'] += 1
                        continue
        if verdict:
            stat['pass'] += 1
        else:
            stat['FAIL'] += 1
            fails.append((cid, msg))
    for cid, msg in fails[:a.show]:
        print('FAIL %s: %s' % (cid, msg))
    if notimpl:
        print('not implemented:', ', '.join('%s %d' % kv for kv in sorted(notimpl.items())))
    print('pass %d, within %d ulp %d (Inversion/polar randn), FAIL %d, not implemented %d'
          % (stat['pass'], INV_ULP, stat['ulp'], stat['FAIL'], stat['notimpl']))
    return 1 if stat['FAIL'] else 0


if __name__ == '__main__':
    sys.exit(main())
