#!/usr/bin/env python3
"""Run the Language Fundamentals code-generation tests through ipc_c + mrt.

    python3 tests/py/kg_mrt_check.py [--work DIR] [--only kg_matris ...]
        [--ref matlab/code_generation/temel/kg_temel_ref.mat or the zip]
        [--build build] [--show N] [--ulp K]

Each kg_<name>.m in matlab/code_generation/temel is converted to C with
ipc_c (under Octave), built against libmrt and called with the input sets
of kg_temel_ref.mat (recorded in MATLAB R2019b by kg_uret.m). Every field of
the output struct is compared with MATLAB the way ref_temel_check does it
(class, size, complex flag; logical/char exact; double within K ulp).
"""
import argparse
import ctypes as C
import os
import subprocess
import sys
import warnings
import zipfile

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_temel_check as rtc  # noqa: E402

ROOT = rtc.ROOT
TEMEL = os.environ.get('KG_TEMEL') or os.path.join(ROOT, 'matlab', 'code_generation', 'temel')
NAMES = ('kg_matris', 'kg_veri', 'kg_islec', 'kg_dongu')
CLASSES = {'float64': 'double', 'float32': 'single', 'bool': 'logical', 'int8': 'int8', 'uint8': 'uint8',
           'int16': 'int16', 'uint16': 'uint16', 'int32': 'int32', 'uint32': 'uint32', 'int64': 'int64',
           'uint64': 'uint64', 'complex128': 'double', 'complex64': 'single'}


def is_struct(x):
    return isinstance(x, sio.matlab.mat_struct)


def to_pack(v, w):
    """value loaded with mat_dtype (v) and without (w, for complex data) ->
    ref_temel_check pack tuple"""
    if is_struct(v):
        v, w = np.array([[v]], dtype=object), np.array([[w]], dtype=object)
    a, b = np.asarray(v), np.asarray(w)
    dims = list(a.shape) if a.ndim >= 2 else [1, a.size]
    if a.dtype == object:
        items_v, items_w = a.ravel(order='F'), b.ravel(order='F')
        if a.size and all(is_struct(e) for e in items_v):
            names = list(items_v[0]._fieldnames)
            rows = [[to_pack(getattr(e, f), getattr(g, f)) for f in names] for e, g in zip(items_v, items_w)]
            return ('struct', dims, names, rows)
        return ('cell', dims, [to_pack(e, g) for e, g in zip(items_v, items_w)])
    if a.dtype.kind == 'U':
        codes = np.array([ord(ch) if ch else 0 for ch in a.ravel(order='F')], dtype=np.uint16)
        return ('char', dims, codes)
    if np.iscomplexobj(b):
        return ('num', CLASSES[a.dtype.name], True, dims, b.ravel(order='F').astype(complex))
    return ('num', CLASSES[a.dtype.name], False, dims, a.ravel(order='F'))


def load_ref(path, work):
    """path: .mat or .zip; 'file@key1,key2' takes only those keys"""
    if path.endswith('.zip'):
        with zipfile.ZipFile(path) as z:
            mat = [n for n in z.namelist() if n.endswith('_ref.mat')][0]
            z.extract(mat, work)
        path = os.path.join(work, mat)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', np.exceptions.ComplexWarning)
        v = sio.loadmat(path, mat_dtype=True, struct_as_record=False, chars_as_strings=False)
    w = sio.loadmat(path, struct_as_record=False, chars_as_strings=False)
    return v, w


def build(name, work, octave, bdir):
    src = os.path.join(work, name + '_gen.c')
    lib = os.path.join(work, 'lib%s_gen.so' % name)
    m = os.path.join(TEMEL, name + '.m')
    cmd = ("addpath('%s'); try, R = ipc_c({'%s'}, 'Out', '%s'); "
           "fprintf('@missing %%s\\n', strjoin(R.missing, ' ')); catch e, fprintf('@error %%s\\n', e.message); end"
           % (os.path.join(ROOT, 'matlab', 'faz1'), m, src))
    r = subprocess.run([octave, '-q', '--no-gui', '--eval', cmd], capture_output=True, text=True, timeout=900)
    missing = ''
    for line in r.stdout.splitlines():
        if line.startswith('@error'):
            raise RuntimeError('ipc_c: ' + line[7:])
        if line.startswith('@missing'):
            missing = line[9:].strip()
    extra = ['-fsanitize=address'] if 'asan' in os.path.basename(bdir) else []
    r = subprocess.run(['gcc'] + extra + ['-std=c99', '-O1', '-shared', '-fPIC', '-w',
                                          '-I', os.path.join(ROOT, 'mrt', 'include'),
                                          '-I', os.path.join(ROOT, 'mrt', 'src'),
                                          src, '-L', bdir, '-lmrt', '-Wl,-rpath,' + bdir, '-o', lib],
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError('gcc:\n' + r.stderr[-2000:])
    return lib, missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work', default=os.path.join(ROOT, 'build', 'kg_mrt'))
    ap.add_argument('--ref', nargs='+', default=None,
                    help='reference .mat/.zip files; file@k1,k2 takes only those keys (later files win)')
    ap.add_argument('--set', default='kg', choices=['kg', 'km'], help='kg: temel, km: matematik')
    ap.add_argument('--build', default=os.path.join(ROOT, 'build'),
                    help='build directory holding libmrt.so (build-asan: ASan, run with LD_PRELOAD of libasan)')
    ap.add_argument('--octave', default='octave-cli')
    ap.add_argument('--only', nargs='*', default=[])
    ap.add_argument('--show', type=int, default=60)
    ap.add_argument('--ulp', type=int, default=2)
    a = ap.parse_args()
    global TEMEL
    if a.set == 'km':
        TEMEL = os.path.join(ROOT, 'matlab', 'code_generation', 'matematik')
        a.ref = a.ref or [os.path.join(TEMEL, 'out', 'km_matematik_paket.zip')]
        if a.work == os.path.join(ROOT, 'build', 'kg_mrt'):
            a.work = os.path.join(ROOT, 'build', 'km_mrt')
    a.ref = a.ref or [os.path.join(TEMEL, 'kg_temel_paket.zip')]
    os.makedirs(a.work, exist_ok=True)
    refv, refw = {}, {}
    for spec in a.ref:
        path, _, keys = spec.partition('@')
        v, w = load_ref(path, a.work)
        keys = keys.split(',') if keys else [k for k in v if not k.startswith('__')]
        for k in keys:
            refv[k], refw[k] = v[k], w[k]
    lib = rtc.load_lib(os.path.join(a.build, 'libmrt.so'))
    rt = rtc.Runtime(lib)
    total = {'ok': 0, 'FAIL': 0}
    fails = []
    pre = 'kg_' if a.set == 'kg' else 'km_'
    names = [pre + k for k in refv if k != 'surum']
    for name in names:
        if a.only and name not in a.only and name[3:] not in a.only:
            continue
        key = name[3:]
        try:
            so, missing = build(name, a.work, a.octave, os.path.abspath(a.build))
        except Exception as e:  # noqa: BLE001
            print('%-10s %s' % (name, e))
            continue
        fn = getattr(C.CDLL(so), 'ipc_' + name)
        fn.argtypes = [C.c_void_p, C.c_int, C.POINTER(rtc.VP), C.c_int, C.POINTER(rtc.VP)]
        fn.restype = C.c_int
        cnt = {'ok': 0, 'FAIL': 0}
        recs_v, recs_w = refv[key].ravel(order='F'), refw[key].ravel(order='F')
        for k, (rv, rw) in enumerate(zip(recs_v, recs_w)):
            hata = np.asarray(getattr(rw, 'hata', np.zeros(0)))
            hata = ''.join(hata.ravel()) if hata.size else ''
            args = [to_pack(x, y) for x, y in zip(rv.girdi.ravel(order='F'), rw.girdi.ravel(order='F'))]
            rt.clear()
            ins = [rt.make(p) for p in args]
            inarr = (rtc.VP * max(1, len(ins)))(*ins)
            outarr = (rtc.VP * 1)()
            rc = fn(rt.ctx, 1, outarr, len(ins), inarr)
            where = '%s case %d' % (name, k + 1)
            if hata:
                # MATLAB errored on this case: the C code must end in the
                # same error (identifier, and message)
                wid, _, wmsg = hata.partition(' | ')
                if rc == 0:
                    ok, msg = False, 'no error in C, MATLAB %s' % wid
                    lib.mrt_free(outarr[0])
                elif rt.errid() != wid:
                    ok, msg = False, 'error id: MATLAB %s, C %s' % (wid, rt.errid())
                elif rt.errmsg() != wmsg:
                    ok, msg = False, 'error message (%s): MATLAB %r, C %r' % (wid, wmsg, rt.errmsg())
                else:
                    ok, msg = True, ''
                cnt['ok' if ok else 'FAIL'] += 1
                if not ok:
                    fails.append((where, msg))
                for v in ins:
                    lib.mrt_free(v)
                continue
            want = to_pack(rv.cikti[0, 0], rw.cikti[0, 0])
            if rc != 0:
                nf = len(want[2])
                cnt['FAIL'] += nf
                fails.append((where, 'error %s: %s' % (rt.errid(), rt.errmsg())))
                continue
            got = rt.read(outarr[0])
            gmap = dict(zip(got[2], got[3][0])) if got[0] == 'struct' and got[3] else {}
            for f, wv in zip(want[2], want[3][0]):
                if f not in gmap:
                    ok, msg = False, '%s: field missing in C result' % f
                else:
                    ok, _, msg = rtc.compare(wv, gmap[f], a.ulp, f)
                cnt['ok' if ok else 'FAIL'] += 1
                if not ok:
                    fails.append((where, msg))
            lib.mrt_free(outarr[0])
            for v in ins:
                lib.mrt_free(v)
        print('%-10s cases %d  fields ok %d, FAIL %d%s' % (name, len(recs_v), cnt['ok'], cnt['FAIL'],
                                                           ('  (not in mrt: %s)' % missing) if missing else ''))
        for s in total:
            total[s] += cnt[s]
    for where, msg in fails[:a.show]:
        print('FAIL %s: %s' % (where, msg))
    print('total: ok %d, FAIL %d' % (total['ok'], total['FAIL']))
    return 1 if total['FAIL'] else 0


if __name__ == '__main__':
    sys.exit(main())
