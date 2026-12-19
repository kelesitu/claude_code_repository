"""Reductions of fused element-wise expressions (sum, prod, max, min, any,
all, find(., 1) over arithmetic and comparisons, Aşama 2c): tests/tipz/zt_red.m
returns pairs (fused loop, the builtins on stored arrays) that must agree bit
for bit (NaN payloads normalised), for IPC_TIP=strict and off, on rows,
columns, matrices, scalars and empties; also in anonymous functions.
Usage: red_check.py [seed] [cases] [--work DIR] [--libdir DIR]
"""
import sys, os, ctypes as C, subprocess, random, tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ref_temel_check as rtc
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
T = os.path.join(R, 'tests', 'tipz')
argv = sys.argv[1:]
if '--work' in argv:
    k = argv.index('--work'); W = argv[k + 1]; del argv[k:k + 2]
    os.makedirs(W, exist_ok=True)
else:
    W = tempfile.mkdtemp(prefix='red_')
L = os.path.join(R, 'build')
if '--libdir' in argv:
    k = argv.index('--libdir'); L = os.path.abspath(argv[k + 1]); del argv[k:k + 2]
NOUT, NIN = 40, 3
def build(tip):
    out = os.path.join(W, 'gen_%s.c' % tip)
    env = dict(os.environ, IPC_TIP=tip)
    subprocess.run(['octave-cli', '--no-gui', '-q', '--eval', "addpath('%s/matlab/faz1'); ipc_c({'%s'}, 'Out', '%s');" % (R, os.path.join(T, 'zt_red.m'), out)], check=True, env=env)
    so = out[:-2] + '.so'
    subprocess.run(['gcc', '-O2', '-shared', '-fPIC', '-std=c99', '-Wall', '-Wno-unused-label', '-Wno-unused-variable', '-I%s/mrt/include' % R, '-I%s/mrt/src' % R, out, '-o', so, '-L%s' % L, '-lmrt', '-Wl,-rpath,%s' % L], check=True)
    return C.CDLL(so)
libs = {t: build(t) for t in ('strict', 'off')}
lib = rtc.load_lib(os.path.join(L, 'libmrt.so'))
rt = rtc.Runtime(lib)
def fn(l):
    f = getattr(l, 'ipc_zt_red')
    f.argtypes = [C.c_void_p, C.c_int, C.POINTER(rtc.VP), C.c_int, C.POINTER(rtc.VP)]
    f.restype = C.c_int
    return f
def call(f, args):
    rt.clear()
    ins = [rt.make(('num', 'double', False, list(a.shape), a.ravel(order='F'))) for a in args]
    inarr = (rtc.VP * len(ins))(*ins)
    outarr = (rtc.VP * NOUT)()
    rc = f(rt.ctx, NOUT, outarr, len(ins), inarr)
    if rc:
        return ('ERR', rt.errid())
    res = []
    for k in range(NOUT):
        o = rt.read(outarr[k])
        lib.mrt_free(outarr[k])
        res.append(o)
    return res
def canon(o):
    if isinstance(o, tuple) and o and o[0] == 'num':
        f = np.array(o[4], copy=True)
        if f.dtype == complex:
            re, im = f.real.copy(), f.imag.copy()
            re[np.isnan(re)] = np.nan; im[np.isnan(im)] = np.nan
            return (o[1], o[2], tuple(o[3]), re.tobytes(), im.tobytes())
        f = f.astype(float); f[np.isnan(f)] = np.nan
        return (o[1], o[2], tuple(o[3]), f.tobytes())
    if isinstance(o, list):
        return [canon(e) for e in o]
    return o
vals = [0.0, -0.0, 1.0, -2.5, 3.0, float('inf'), -float('inf'), float('nan'), 1e308, 5e-324, 0.5, 2.0, -1.0]
random.seed(int(argv[0]) if len(argv) > 0 else 1)
N = int(argv[1]) if len(argv) > 1 else 3000
def shape():
    n = random.choice([1, 2, 3, 5, 8])
    return random.choice([(1, n), (1, n), (n, 1), (n, 1), (2, 3), (1, 1), (1, 0), (0, 0), (0, 1)])
def arr(sh, pool):
    return np.array([random.choice(pool) for _ in range(sh[0] * sh[1])], dtype=float).reshape(sh, order='F')
ft, fg = fn(libs['strict']), fn(libs['off'])
nd = 0
nfast = 0
for t in range(N):
    pool = vals if t % 3 else [0.0, -0.0, 1.0, -1.0, 2.0]
    sa = shape()
    sb = sa if random.random() < 0.85 else shape()
    st = (1, 1) if random.random() < 0.8 else (sa if random.random() < 0.5 else shape())
    args = [arr(sa, pool), arr(sb, pool), arr(st, pool)]
    A = call(ft, args)
    B = call(fg, args)
    bad = []
    if canon(A) != canon(B):
        bad.append('strict/off')
    for name, X in (('strict', A), ('off', B)):
        if isinstance(X, list):
            for k in range(0, NOUT, 2):
                if canon(X[k]) != canon(X[k + 1]):
                    bad.append('%s pair %d' % (name, k // 2 + 1))
    if bad:
        nd += 1
        if nd <= 8:
            print('DIFF', bad, [(a.shape, a.ravel(order='F').tolist()) for a in args])
            for name, X in (('strict', A), ('off', B)):
                if isinstance(X, list):
                    for k in range(0, NOUT, 2):
                        if canon(X[k]) != canon(X[k + 1]):
                            print('  ', name, 'pair', k // 2 + 1, X[k], X[k + 1])
                else:
                    print('  ', name, X)
print('zt_red cases', N, 'diffs', nd)
sys.exit(1 if nd else 0)
