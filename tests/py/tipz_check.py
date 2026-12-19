"""Typed vs generic code on complex double arrays, three-subscript indexing and
stepped slices x(a:s:b): the same .m files are
converted with IPC_TIP=strict and IPC_TIP=off and both builds must agree bit
for bit (NaN payloads normalised).  Usage: tipz_check.py [seed] [cases] [--work DIR] [--libdir DIR]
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
    W = tempfile.mkdtemp(prefix='tipz_')
L = os.path.join(R, 'build')
if '--libdir' in argv:
    k = argv.index('--libdir'); L = os.path.abspath(argv[k + 1]); del argv[k:k + 2]
FILES = ('zt_arr.m', 'zt_idx.m', 'zt_sum.m', 'zt_idx3.m', 'zt_slice3.m')
def build(tip):
    out = os.path.join(W, 'gen_%s.c' % tip)
    env = dict(os.environ, IPC_TIP=tip)
    files = ','.join("'%s'" % os.path.join(T, f) for f in FILES)
    subprocess.run(['octave-cli', '--no-gui', '-q', '--eval', "addpath('%s/matlab/faz1'); ipc_c({%s}, 'Out', '%s');" % (R, files, out)], check=True, env=env)
    so = out[:-2] + '.so'
    subprocess.run(['gcc', '-O2', '-shared', '-fPIC', '-std=c99', '-Wall', '-Wno-unused-label', '-Wno-unused-variable', '-I%s/mrt/include' % R, '-I%s/mrt/src' % R, out, '-o', so, '-L%s' % L, '-lmrt', '-Wl,-rpath,%s' % L], check=True)
    return C.CDLL(so)
libs = {t: build(t) for t in ('strict', 'off')}
lib = rtc.load_lib(os.path.join(L, 'libmrt.so'))
rt = rtc.Runtime(lib)
def fn(l, name):
    f = getattr(l, 'ipc_' + name)
    f.argtypes = [C.c_void_p, C.c_int, C.POINTER(rtc.VP), C.c_int, C.POINTER(rtc.VP)]
    f.restype = C.c_int
    return f
def call(f, nout, args):
    rt.clear()
    ins = []
    for x in args:
        a = np.atleast_2d(np.asarray(x, dtype=float))
        ins.append(rt.make(('num', 'double', False, list(a.shape), a.ravel(order='F'))))
    inarr = (rtc.VP * len(ins))(*ins)
    outarr = (rtc.VP * nout)()
    rc = f(rt.ctx, nout, outarr, len(ins), inarr)
    if rc:
        return ('ERR', rt.errid())
    res = []
    for k in range(nout):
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
    if isinstance(o, tuple):
        return tuple(canon(e) for e in o)
    if isinstance(o, np.ndarray):
        return (str(o.dtype), o.shape, o.tobytes())
    return o
vals = [0.0, -0.0, 1.0, -2.5, 3.0, float('inf'), -float('inf'), float('nan'), 1e308, 5e-324, 0.5]
random.seed(int(argv[0]) if len(argv) > 0 else 1)
N = int(argv[1]) if len(argv) > 1 else 3000
tests = [('zt_arr', 9, 3), ('zt_idx', 4, 2), ('zt_sum', 6, 3), ('zt_idx3', 5, 3), ('zt_slice3', 12, 3)]
tot = 0
for name, nout, nin in tests:
    ft, fg = fn(libs['strict'], name), fn(libs['off'], name)
    nd = 0
    for t in range(N):
        n = random.choice([1, 2, 3, 4])
        pool = vals if t % 3 else [0.0, -0.0, 1.0, -1.0]
        args = [[random.choice(pool) for _ in range(n)] for _ in range(nin)]
        A = call(ft, nout, args)
        B = call(fg, nout, args)
        if canon(A) != canon(B):
            nd += 1
            if nd <= 5:
                print(name, 'DIFF', args)
                if isinstance(A, list) and isinstance(B, list):
                    for k, (x, y) in enumerate(zip(A, B)):
                        if canon(x) != canon(y):
                            print('  out', k + 1, 'typed', x, '\n         generic', y)
                else:
                    print('  ', A, B)
    print(name, 'cases', N, 'diffs', nd)
    tot += nd
sys.exit(1 if tot else 0)
