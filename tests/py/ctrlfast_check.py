"""Control fast paths (mrt_ctrlfast.c) against the converted glue.

Runs the cf_*.m functions of tests/ctrlfast (built by tests/ctrlfast/build.sh)
on random ss/tf/zpk models with the fast paths on and off and compares the
results bit for bit, objects included (class, data struct, names).

usage: python3 tests/py/ctrlfast_check.py <gen.so> [libmrt.so] [seed] [trials]
"""
import os
import sys, numpy as np, ctypes as C, struct as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ref_temel_check as T
lib = T.load_lib(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'build', 'libmrt.so'))
rt = T.Runtime(lib); gen = C.CDLL(sys.argv[1])
lib.mrt_ctrlfast_set.argtypes = [C.c_int]; lib.mrt_free.argtypes = [T.VP]
class Obj(C.Structure):
    _fields_ = [('cls', C.c_char * 32), ('p', C.c_void_p), ('meta', C.c_void_p)]
def rd(vp):
    v = vp.contents
    if v.cls == 6:
        o = C.cast(v.data, C.POINTER(Obj)).contents
        return ('obj', o.cls.decode(), rd(C.cast(o.p, T.VP)), rd(C.cast(o.meta, T.VP)))
    if v.cls == T.MRT_CELL:
        arr = C.cast(v.data, C.POINTER(C.c_void_p))
        return ('cell', [v.dim[i] for i in range(v.nd)], [rd(C.cast(arr[i], T.VP)) for i in range(v.n)])
    if v.cls == T.MRT_STRUCT:
        nf = v.nf; names = [v.fn[j].decode() for j in range(nf)]
        arr = C.cast(v.data, C.POINTER(C.c_void_p))
        return ('struct', [v.dim[i] for i in range(v.nd)], names,
                [[rd(C.cast(arr[i * nf + j], T.VP)) for j in range(nf)] for i in range(v.n)])
    r = rt.read(vp)
    if r[0] == 'num':   # bit patterns
        a = np.asarray(r[4]); 
        b = a.view(np.uint8).tobytes() if a.size else b''
        return ('num', r[1], r[2], r[3], b)
    if r[0] == 'char':
        return ('char', r[1], bytes(r[2].tobytes()))
    return r
def fn(name):
    f = getattr(gen, 'ipc_' + name); f.argtypes = [C.c_void_p, C.c_int, C.POINTER(T.VP), C.c_int, C.POINTER(T.VP)]
    f.restype = C.c_int; return f
def num(a):
    a = np.asarray(a)
    if np.iscomplexobj(a):
        a = np.atleast_2d(a); return ('num', 'double', True, list(a.shape), a.ravel(order='F'))
    a = np.atleast_2d(np.asarray(a, dtype=float)); return ('num', 'double', False, list(a.shape), a.ravel(order='F'))
def run(name, args, fast):
    lib.mrt_ctrlfast_set(fast); rt.clear()
    ins = [rt.make(a) for a in args]; inarr = (T.VP * len(ins))(*ins); out = (T.VP * 1)()
    rc = fn(name)(rt.ctx, 1, out, len(ins), inarr)
    if rc: return ('ERR', rt.errid())
    r = rd(out[0]); lib.mrt_free(out[0]); return r
def diff(a, b, path=''):
    if type(a) != type(b): return path + ' type'
    if isinstance(a, tuple) or isinstance(a, list):
        if len(a) != len(b): return path + ' len'
        for i, (x, y) in enumerate(zip(a, b)):
            d = diff(x, y, path + '/' + str(i))
            if d: return d
        return None
    return None if a == b else path + ' %r != %r' % (str(a)[:60], str(b)[:60])
rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
nbad = 0; ncase = 0; kinds = {}
for trial in range(int(sys.argv[4]) if len(sys.argv) > 4 else 60):
    nx = int(rng.integers(1, 6)); nu = 1; ny = 1
    if trial % 5 == 4: nu = int(rng.integers(1, 3)); ny = int(rng.integers(1, 3))
    A = rng.standard_normal((nx, nx)) - (2.0 if trial % 3 else 0.0) * np.eye(nx)
    B = rng.standard_normal((nx, nu)); Cm = rng.standard_normal((ny, nx)); D = rng.standard_normal((ny, nu)) * (trial % 2)
    nd = int(rng.integers(1, 4)); den = np.poly(-rng.uniform(0.5, 3, nd)); num_ = rng.standard_normal(int(rng.integers(1, nd + 1)))
    zz = -rng.uniform(0.1, 4, int(rng.integers(0, 3)))
    pc = complex(-rng.uniform(0.2, 2), rng.uniform(0.5, 3)); pp = np.array([pc, pc.conjugate(), -rng.uniform(0.1, 5)])
    if trial % 7 == 3: pp = np.array([pc, pc + 1])   # not in pairs
    kk = rng.standard_normal()
    Ts = [0.0, 0.0, 0.1, -1.0][trial % 4]
    if Ts:
        A = A * 0.2; den = np.poly(rng.uniform(-0.8, 0.8, nd)); pp = pp * 0.2
    w = np.logspace(-1, 1.3, int(rng.integers(1, 9)))
    s = complex(rng.standard_normal(), rng.standard_normal())
    M = rng.standard_normal((1, 1)) if trial % 2 else rng.standard_normal((ny, ny))
    base = [num(A), num(B), num(Cm), num(D), num(num_), num(den), num(zz.reshape(-1, 1) if zz.size else np.zeros((0, 0))), num(pp), num(kk), num(Ts)]
    jobs = [('cf_ctor', base), ('cf_ops', base + [num(M)])] + [('cf_an', base + [num(w), num(np.array([[s]])), num(kd)]) for kd in (1, 2, 3)] + [('cf_more', base + [num(w), num(kd), num(nm)]) for kd in (1, 2, 3) for nm in (0, 1, 2)]
    for name, args in jobs:
        a = run(name, args, 1); b = run(name, args, 0); ncase += 1
        if a[0] == 'cell':
            for i, (x, y) in enumerate(zip(a[2], b[2])):
                key = '%s{%d}' % (name, i + 1)
                kinds.setdefault(key, [0, 0]); kinds[key][0] += 1
                if x[0] == 'char': kinds[key][1] += 1
        d = diff(a, b)
        if d:
            nbad += 1
            if nbad <= 12: print('DIFF trial', trial, name, d)
print('cases', ncase, 'diffs', nbad)
err = {k: v for k, v in kinds.items() if v[1] == v[0]}
print('always-error slots:', sorted(err))
sys.exit(1 if nbad else 0)
