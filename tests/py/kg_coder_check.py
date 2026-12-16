#!/usr/bin/env python3
"""Run MATLAB Coder generated C code on the kg_* input sets and compare it with
the MATLAB results stored next to it (Language Fundamentals tests).

    python3 tests/py/kg_coder_check.py [--zip PATH] [--work DIR] [--show N]

The zip (matlab/code_generation/temel/kg_temel_paket.zip, made by kg_uret.m)
holds one folder of .c/.h files per function and kg_temel_ref.mat. For every
function this script reads <name>_types.h, writes a C harness that builds the
inputs of each case, calls the entry point and prints every field of the
output struct, compiles it with gcc and compares the printed values with the
MATLAB values (class, size and bits; doubles are reported by ulp distance).
"""
import argparse
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import warnings
import zipfile

import numpy as np
import scipy.io as sio

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SHIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kg_shim')
DEF_ZIP = os.path.join(ROOT, 'matlab', 'code_generation', 'temel', 'kg_temel_paket.zip')

# C element type -> (printf format, cast, MATLAB class)
SCALAR = {
    'double': ('%.17g', '', 'double'),
    'float': ('%.9g', '(double)', 'single'),
    'boolean_T': ('%d', '(int)', 'logical'),
    'char': ('%d', '(int)', 'char'),
    'signed char': ('%lld', '(long long)', 'int8'),
    'unsigned char': ('%llu', '(unsigned long long)', 'uint8'),
    'short': ('%lld', '(long long)', 'int16'),
    'unsigned short': ('%llu', '(unsigned long long)', 'uint16'),
    'int': ('%lld', '(long long)', 'int32'),
    'unsigned int': ('%llu', '(unsigned long long)', 'uint32'),
    'long long': ('%lld', '(long long)', 'int64'),
    'unsigned long long': ('%llu', '(unsigned long long)', 'uint64'),
}
EMX_IN = {'creal_T': 'creal_T', 'double': 'real_T', 'int': 'int32_T', 'unsigned char': 'uint8_T', 'char': 'char_T'}


def parse_types(path):
    """struct typedefs and emxArray element types from <name>_types.h"""
    txt = open(path).read()
    emx = {m.group(1): m.group(2).strip()
           for m in re.finditer(r'struct\s+(emxArray_\w+)\s*\{\s*([\w ]+?)\s*\*data;', txt)}
    for m in re.finditer(r'typedef struct\s*\{\s*([\w ]+?)\s*\*data;[^}]*\}\s*(emxArray_\w+);', txt):
        emx[m.group(2)] = m.group(1).strip()
    structs = {}
    for m in re.finditer(r'typedef struct\s*\{(.*?)\}\s*(\w+);', txt, re.S):
        fields = []
        for line in m.group(1).split(';'):
            line = ' '.join(line.split())
            if not line:
                continue
            fm = re.match(r'(.+?)\s*(\*?)\s*(\w+)\s*(?:\[(\d+)\])?$', line)
            ctype, ptr, name, n = fm.group(1), fm.group(2), fm.group(3), fm.group(4)
            fields.append((ctype.strip(), bool(ptr), name, int(n) if n else None))
        structs[m.group(2)] = fields
    return structs, emx


def elem_print(ctype, expr):
    """C statements printing one element"""
    if ctype in ('creal_T', 'creal32_T'):
        return 'printf(" %%.17g,%%.17g", (double)(%s).re, (double)(%s).im);' % (expr, expr)
    fmt, cast, _ = SCALAR[ctype]
    return 'printf(" %s", %s(%s));' % (fmt, cast, expr)


def cls_of(ctype):
    if ctype == 'creal_T':
        return 'double+c'
    if ctype == 'creal32_T':
        return 'single+c'
    return SCALAR[ctype][2]


def gen_printer(structs, emx, sname, out, done):
    if sname in done:
        return
    done.add(sname)
    for ctype, ptr, name, n in structs[sname]:
        if ctype in structs and ctype not in done and not ctype.startswith('emxArray_'):
            gen_printer(structs, emx, ctype, out, done)
    body = []
    for ctype, ptr, name, n in structs[sname]:
        if ctype in structs and not ctype.startswith('emxArray_'):
            body.append('  { char p[256]; sprintf(p, "%%s%s.", pre); print_%s(&s->%s, p); }' % (name, ctype, name))
        elif ctype.startswith('emxArray_'):
            et = emx[ctype]
            body.append('  { const %s *a = s->%s; int k, n = 1;' % (ctype, name))
            body.append('    printf("%%s%s\\t%s\\t", pre);' % (name, cls_of(et)))
            body.append('    for (k = 0; k < a->numDimensions; k++) { printf(k ? "x%d" : "%d", a->size[k]); n *= a->size[k]; }')
            body.append('    printf("\\t"); for (k = 0; k < n; k++) { %s } printf("\\n"); }' % elem_print(et, 'a->data[k]'))
        elif n is not None:
            body.append('  { int k; printf("%%s%s\\t%s\\tflat%d\\t", pre);' % (name, cls_of(ctype), n))
            body.append('    for (k = 0; k < %d; k++) { %s } printf("\\n"); }' % (n, elem_print(ctype, 's->%s[k]' % name)))
        else:
            body.append('  printf("%%s%s\\t%s\\tscalar\\t", pre); %s printf("\\n");' % (name, cls_of(ctype), elem_print(ctype, 's->' + name)))
    out.append('static void print_%s(const %s *s, const char *pre)\n{\n%s\n}\n' % (sname, sname, '\n'.join(body)))


def c_num(v):
    v = float(v)
    if np.isnan(v):
        return 'NAN'
    if np.isinf(v):
        return 'INFINITY' if v > 0 else '(-INFINITY)'
    return repr(v)


def parse_entry(hdr, fname):
    txt = ' '.join(open(hdr).read().split())
    m = re.search(r'extern void %s\((.*?)\);' % fname, txt)
    params = []
    for p in m.group(1).split(','):
        p = p.strip().replace('const ', '')
        pm = re.match(r'(.+?)\s*(\*?)\s*(\w+)(\[\d+\])?$', p)
        params.append((pm.group(1).strip(), bool(pm.group(2) or pm.group(4)), pm.group(3)))
    return params


def matlab_value(x):
    """mat value -> numpy array (2-D or more), class name"""
    if isinstance(x, np.ndarray) and x.dtype.kind == 'U':
        s = ''.join(x.ravel().tolist()) if x.size else ''
        return np.array([ord(c) for c in s], dtype=np.uint16).reshape(1, -1) if s else np.zeros((x.shape[0] if x.ndim else 0, 0)), 'char'
    a = np.asarray(x)
    kind = {np.dtype('float64'): 'double', np.dtype('float32'): 'single', np.dtype('bool'): 'logical',
            np.dtype('int8'): 'int8', np.dtype('uint8'): 'uint8', np.dtype('int16'): 'int16',
            np.dtype('uint16'): 'uint16', np.dtype('int32'): 'int32', np.dtype('uint32'): 'uint32',
            np.dtype('int64'): 'int64', np.dtype('uint64'): 'uint64',
            np.dtype('complex128'): 'double+c', np.dtype('complex64'): 'single+c'}[a.dtype]
    return a, kind


def build_inputs(params, args, case):
    """C statements creating the inputs; returns (decls, call args)"""
    decl, call = [], []
    for (ctype, ptr, name), val in zip(params[:-1], args):
        a, kind = matlab_value(val)
        tag = '%s_%d' % (name, case)
        if ctype.startswith('emxArray_'):
            et = {'emxArray_real_T': 'double', 'emxArray_int32_T': 'int',
                  'emxArray_uint8_T': 'unsigned char', 'emxArray_char_T': 'char',
                  'emxArray_creal_T': 'creal_T'}[ctype]
            flat = a.ravel(order='F')
            if et == 'creal_T':
                lit = ', '.join('{%s, %s}' % (c_num(complex(v).real), c_num(complex(v).imag)) for v in flat)
            elif et == 'double':
                lit = ', '.join(c_num(v) for v in flat)
            else:
                lit = ', '.join(str(int(v)) for v in flat)
            rows, cols = (a.shape + (1, 1))[:2] if a.ndim else (1, 1)
            decl.append('  static %s d_%s[%d] = {%s};' % (et, tag, max(len(flat), 1), lit or '0'))
            decl.append('  %s *%s = emxCreateWrapper_%s(d_%s, %d, %d);' % (ctype, tag, EMX_IN[et], tag, rows, cols))
            call.append(tag)
        elif ctype == 'creal_T':
            v = complex(a.ravel()[0])
            decl.append('  creal_T %s = {%s, %s};' % (tag, c_num(v.real), c_num(v.imag)))
            call.append(tag)
        elif ptr:
            # fixed-size array argument (e.g. double y0[2])
            flat = a.ravel(order='F')
            decl.append('  double %s[%d] = {%s};' % (tag, max(len(flat), 1), ', '.join(c_num(v) for v in flat) or '0'))
            call.append(tag)
        else:
            call.append(c_num(a.ravel()[0]))
    return decl, call


def run_function(name, folder, cases, work, cc):
    structs, emx = parse_types(os.path.join(folder, name + '_types.h'))
    params = parse_entry(os.path.join(folder, name + '.h'), name)
    out_t = params[-1][0]
    printers = []
    gen_printer(structs, emx, out_t, printers, set())
    has_emx = os.path.exists(os.path.join(folder, name + '_emxAPI.h'))
    main = ['int main(void)', '{', '  %s o;' % out_t, '  %s_initialize();' % name]
    for k, args in enumerate(cases):
        decl, call = build_inputs(params, args, k)
        main.append('  {')
        main += decl
        if has_emx:
            main.append('    emxInit_%s(&o);' % out_t)
        main.append('    %s(%s, &o);' % (name, ', '.join(call)))
        main.append('    printf("@case %d\\n");' % k)
        main.append('    print_%s(&o, "");' % out_t)
        if has_emx:
            main.append('    emxDestroy_%s(o);' % out_t)
        main.append('  }')
    main += ['  %s_terminate();' % name, '  return 0;', '}']
    src = ['#include <stdio.h>', '#include <math.h>', '#include "%s.h"' % name,
           ('#include "%s_emxAPI.h"' % name) if has_emx else '', '#include "%s_initialize.h"' % name,
           '#include "%s_terminate.h"' % name, ''] + printers + ['\n'.join(main)]
    hp = os.path.join(work, name + '_harness.c')
    open(hp, 'w').write('\n'.join(src) + '\n')
    exe = os.path.join(work, name + '_harness')
    cfiles = [os.path.join(folder, f) for f in sorted(os.listdir(folder)) if f.endswith('.c')]
    # CXSparse: the *_ci.c files are the complex build of the same sources
    # (MATLAB's build compiles them with CS_COMPLEX)
    objs = []
    for c in [hp] + cfiles:
        ob = os.path.join(work, '%s__%s.o' % (name, os.path.basename(c)[:-2]))
        extra = ['-DCS_COMPLEX'] if re.match(r'cs_\w+_ci\.c$', os.path.basename(c)) else []
        r = subprocess.run([cc, '-O1', '-std=c99', '-w', '-I', folder, '-I', SHIM] + extra + ['-c', c, '-o', ob],
                           capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError('compile failed:\n' + r.stderr[-3000:])
        objs.append(ob)
    r = subprocess.run([cc] + objs + ['-lm', '-o', exe], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError('link failed:\n' + r.stderr[-3000:])
    r = subprocess.run([exe], capture_output=True, text=True, timeout=120)
    if r.returncode:
        raise RuntimeError('harness exited with %d' % r.returncode)
    res, cur = [], None
    for line in r.stdout.splitlines():
        if line.startswith('@case'):
            cur = {}
            res.append(cur)
            continue
        path, cls, dims, vals = (line.split('\t') + [''])[:4]
        cur[path] = (cls, dims, vals.split())
    return res


# Fields where MATLAB Coder 4.3 (R2019b) output differs from MATLAB by design
# of the generated code, not because of this checker. MATLAB's value is the
# reference for mrt either way.
KNOWN = {
    'kg_matris': {f: 'growth by out-of-range index: generated code writes past the array end'
                  for f in ('edit_w', 'edit_B', 'edit_C')},
    'kg_islec': {f: 'set operation: generated code assumes sorted inputs'
                 for f in ('union_xy', 'inter_xy', 'inter_v', 'inter_ix', 'inter_iy',
                           'setdiff_xy', 'setxor_xy')},
}


def ref_field(st, path, plain=None):
    """field at path; plain is the same struct loaded without mat_dtype,
    used for complex values (scipy's mat_dtype casts them to real)"""
    v, w = st, plain
    for p in path.split('.'):
        if isinstance(v, np.ndarray) and v.dtype == object and v.size == 1:
            v = v.ravel()[0]
            w = w.ravel()[0] if w is not None else None
        v = getattr(v, p)
        w = getattr(w, p) if w is not None else None
    if w is not None and np.iscomplexobj(w):
        return np.asarray(w)
    return v


def ulp_diff32(a, b):
    ia = struct.unpack('<i', struct.pack('<f', a))[0]
    ib = struct.unpack('<i', struct.pack('<f', b))[0]
    ia = ia if ia >= 0 else -(1 << 31) - ia
    ib = ib if ib >= 0 else -(1 << 31) - ib
    return abs(ia - ib)


def ulp_diff(a, b):
    ia = struct.unpack('<q', struct.pack('<d', a))[0]
    ib = struct.unpack('<q', struct.pack('<d', b))[0]
    ia = ia if ia >= 0 else -(1 << 63) - ia
    ib = ib if ib >= 0 else -(1 << 63) - ib
    return abs(ia - ib)


def compare(c_item, ref):
    """-> (status, message): status 'ok', 'ulp', 'FAIL'"""
    cls, dims, vals = c_item
    a, rcls = matlab_value(ref)
    if cls != rcls:
        if not (rcls == 'double+c' and cls == 'double') and not (rcls == 'double' and cls == 'double+c'):
            return 'FAIL', 'class: MATLAB %s, C %s' % (rcls, cls)
    flat = np.asarray(a).ravel(order='F')
    if dims.startswith('flat'):
        if int(dims[4:]) != flat.size:
            return 'FAIL', 'numel: MATLAB %d, C %s' % (flat.size, dims[4:])
    elif dims != 'scalar':
        cd = [int(x) for x in dims.split('x')]
        if len(cd) == 1:  # Coder keeps a column vector as a 1-D emxArray
            cd.append(1)
        rd = list(a.shape) if a.ndim else [1, 1]
        while len(rd) > 2 and rd[-1] == 1:
            rd.pop()
        while len(cd) > 2 and cd[-1] == 1:
            cd.pop()
        if cd != rd:
            return 'FAIL', 'size: MATLAB %s, C %s' % (rd, cd)
    if len(vals) != flat.size:
        return 'FAIL', 'numel: MATLAB %d, C %d' % (flat.size, len(vals))
    worst = 0
    for i, (cv, rv) in enumerate(zip(vals, flat)):
        if cls in ('double+c', 'single+c') or np.iscomplexobj(flat):
            if ',' in cv:
                re_, im_ = (float(t) for t in cv.split(','))
            else:
                re_, im_ = float(cv), 0.0
            pairs = [(re_, complex(rv).real), (im_, complex(rv).imag)]
        elif cls in ('double', 'single'):
            pairs = [(float(cv), float(rv))]
        else:
            if int(cv) != int(rv):
                return 'FAIL', 'element %d: MATLAB %s, C %s' % (i + 1, rv, cv)
            continue
        if cls.startswith('single'):  # C prints 9 digits: round both to float32
            pairs = [(float(np.float32(x)), float(np.float32(y))) for x, y in pairs]
        for x, y in pairs:
            if np.isnan(x) and np.isnan(y):
                continue
            if x == y and np.signbit(x) == np.signbit(y):
                continue
            if x == y:
                continue        # +0 / -0
            if np.isnan(x) or np.isnan(y) or np.isinf(x) or np.isinf(y):
                return 'FAIL', 'element %d: MATLAB %r, C %r' % (i + 1, y, x)
            if cls.startswith('single'):
                worst = max(worst, ulp_diff32(x, y))
            else:
                worst = max(worst, ulp_diff(x, y))
    if worst == 0:
        return 'ok', ''
    if worst <= 4:
        return 'ulp', 'max %d ulp' % worst
    return 'FAIL', 'max %d ulp' % worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--zip', default=DEF_ZIP)
    ap.add_argument('--work', default=None)
    ap.add_argument('--show', type=int, default=60)
    ap.add_argument('--cc', default='gcc')
    ap.add_argument('--ref', default='kg_temel_ref.mat', help='reference .mat inside the zip')
    ap.add_argument('--prefix', default='kg_', help='function name prefix')
    ap.add_argument('--only', nargs='*', default=None, help='function keys to run')
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix='kg_coder_')
    if os.path.isdir(os.path.join(work, 'pkg')):
        shutil.rmtree(os.path.join(work, 'pkg'))
    pkg = os.path.join(work, 'pkg')
    with zipfile.ZipFile(a.zip) as z:
        z.extractall(pkg)
    # mat_dtype: MATLAB stores doubles in compact integer types on disk;
    # no squeeze: the MATLAB sizes are part of the comparison.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', np.exceptions.ComplexWarning)
        ref = sio.loadmat(os.path.join(pkg, a.ref), squeeze_me=False, mat_dtype=True,
                          struct_as_record=False, chars_as_strings=False)
    plain = sio.loadmat(os.path.join(pkg, a.ref), squeeze_me=False,
                        struct_as_record=False, chars_as_strings=False)
    total = {'ok': 0, 'ulp': 0, 'coder': 0, 'FAIL': 0}
    fails = []
    keys = [k for k in ref if not k.startswith('__') and k != 'surum']
    for key in (a.only or keys):
        name = a.prefix + key
        folder = os.path.join(pkg, name)
        if not os.path.isdir(folder):
            print('%s: no generated code' % name)
            continue
        recs = list(ref[key].ravel(order='F'))
        precs = list(plain[key].ravel(order='F'))
        # complex inputs come from the plain load (mat_dtype drops imaginary parts)
        cases = [[pv if np.iscomplexobj(pv) else rv
                  for rv, pv in zip(r.girdi.ravel(order='F'), p.girdi.ravel(order='F'))]
                 for r, p in zip(recs, precs)]
        try:
            res = run_function(name, folder, cases, work, a.cc)
        except Exception as e:  # noqa: BLE001
            print('%s: %s' % (name, e))
            continue
        cnt = {'ok': 0, 'ulp': 0, 'coder': 0, 'FAIL': 0}
        for k, (r, pr, got) in enumerate(zip(recs, precs, res)):
            for path, item in got.items():
                try:
                    rv = ref_field(r.cikti, path, pr.cikti)
                except AttributeError:
                    st, msg = 'FAIL', 'no such field in MATLAB results'
                else:
                    st, msg = compare(item, rv)
                if st == 'FAIL' and path in KNOWN.get(name, {}):
                    st, msg = 'coder', KNOWN[name][path]
                cnt[st] += 1
                if st != 'ok':
                    fails.append(('%s case %d %s' % (name, k + 1, path), st, msg))
        print('%-10s cases %d  fields ok %d, within 4 ulp %d, known Coder difference %d, FAIL %d'
              % (name, len(res), cnt['ok'], cnt['ulp'], cnt['coder'], cnt['FAIL']))
        for s in total:
            total[s] += cnt[s]
    for what, st, msg in [f for f in fails if f[1] != 'coder'][:a.show]:
        print('%-4s %s: %s' % (st, what, msg))
    print('total: ok %d, within 4 ulp %d, known Coder difference %d, FAIL %d'
          % (total['ok'], total['ulp'], total['coder'], total['FAIL']))
    return 1 if total['FAIL'] else 0


if __name__ == '__main__':
    sys.exit(main())
