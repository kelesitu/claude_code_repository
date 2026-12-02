"""Python reference of MATLAB R2019b zpk -> ss realization for proper SISO
models (reverse-engineered; exact on all 136 reference cases). Use
zpk2ss_siso(Z, P, k). The C implementation is ctrl/src/ctrl_zpk.c, whose
header describes the section rule (assign() below)."""
import numpy as np, itertools, scipy.linalg as sl
def mround(x): return np.sign(x)*np.floor(np.abs(x)+0.5)

def section(pole, zeros):
    """pole: ('r', p) or ('c', sigma, omega); zeros: list of real or complex (complex as pair).
    returns A,B,C,D (b balanced)"""
    if pole[0] == 'r':
        p = pole[1]
        if len(zeros) == 0:
            A = np.array([[p]]); c0 = np.array([1.0]); D = 0.0
        else:
            z = zeros[0]; A = np.array([[p]]); c0 = np.array([p - z]); D = 1.0
    else:
        s, w = pole[1], pole[2]
        small = w < 1
        A = np.array([[s, 1.0], [-w*w, s]]) if small else np.array([[s, w], [-w, s]])
        if len(zeros) == 0:
            c0 = np.array([1.0, 0.0]) if small else np.array([1.0/w, 0.0]); D = 0.0
        elif len(zeros) == 1:
            z = zeros[0]
            c0 = np.array([s - z, 1.0]) if small else np.array([(s - z)/w, 1.0]); D = 0.0
        else:
            N = np.real(np.poly(zeros)); Dn = np.array([1.0, -2*s, s*s + w*w])
            r1, r0 = N[1] - Dn[1], N[2] - Dn[2]
            c0 = np.array([r0 + s*r1, r1]) if small else np.array([(r0 + s*r1)/w, r1]); D = 1.0
    n = A.shape[0]
    b = np.sqrt(np.linalg.norm(c0))
    if b == 0: b = 1.0
    B = np.zeros((n, 1)); B[-1, 0] = b
    C = (c0 / b).reshape(1, n)
    return A, B, C, D

def cascade(secs):
    """secs ordered top (output) -> bottom (input)"""
    K = len(secs); sizes = [s[0].shape[0] for s in secs]; n = sum(sizes)
    off = np.cumsum([0] + sizes)
    A = np.zeros((n, n)); B = np.zeros((n, 1)); C = np.zeros((1, n))
    Ds = [s[3] for s in secs]
    for k in range(K):
        Ak, Bk, Ck, Dk = secs[k]
        I = slice(off[k], off[k+1])
        A[I, I] = Ak
        for j in range(k+1, K):
            prodD = np.prod(Ds[k+1:j]) if j > k+1 else 1.0
            A[I, off[j]:off[j+1]] = Bk @ secs[j][2] * prodD
        B[I, :] = Bk * (np.prod(Ds[k+1:]) if k+1 < K else 1.0)
        C[:, I] = (np.prod(Ds[:k]) if k > 0 else 1.0) * Ck
    D = np.prod(Ds) if K else 0.0
    return A, B, C, D

def finish(A, B, C, D, k, balanceA=False):
    C = C * k; D = D * k
    n = A.shape[0]
    if n == 0: return A, B, C, D
    if balanceA:
        _, (sa, _) = sl.matrix_balance(A, permute=False, separate=True)
    else:
        sa = np.ones(n)
    Bs = B / sa[:, None]; Cs = C * sa[None, :]
    nb = np.sum(np.abs(Bs)); nc = np.sum(np.abs(Cs))
    c = 0 if nc == 0 else mround(0.5*np.log2(nb/nc))
    t = sa * 2.0**c
    return A*(t[None,:]/t[:,None]), B/t[:,None], C*t[None,:], D

def section_realpair(p1, p2, zeros):
    """two real poles sharing a complex zero pair: A = [p1 1; 0 p2], B = [0; b]"""
    A = np.array([[p1, 1.0], [0.0, p2]])
    N = np.real(np.poly(zeros)); Dn = np.real(np.poly([p1, p2]))
    r1, r0 = N[1] - Dn[1], N[2] - Dn[2]
    c0 = np.array([r0 + p1 * r1, r1])
    b = np.sqrt(np.linalg.norm(c0))
    if b == 0: b = 1.0
    B = np.array([[0.0], [b]]); C = (c0 / b).reshape(1, 2)
    return A, B, C, 1.0

def feasible(zs, poles):
    """zs: list of 'r'/'c' zero entries; poles: list of (type, cap_left, is_fresh_real)"""
    nc = zs.count('c'); nr = zs.count('r')
    cfree = [p for p in poles if p[0] == 'c' and p[1] == 2]
    creal = [p for p in poles if p[0] == 'c' and p[1] == 1]
    rfree = [p for p in poles if p[0] == 'r' and p[1] == 1]
    for x in range(0, min(nc, len(cfree)) + 1):
        pairs = nc - x
        if 2 * pairs > len(rfree): continue
        slots = 2 * (len(cfree) - x) + len(creal) + (len(rfree) - 2 * pairs)
        if nr <= slots: return True
    return False

def assign(pe, ze):
    """returns list of sections in cascade order: (pole idx tuple, zero idx list)"""
    n = len(pe)
    used_z = [False] * len(ze)
    used_p = [False] * n
    out = []
    deferred = []
    def head():
        return next((j for j in range(len(ze)) if not used_z[j]), None)
    def next_real_zero():
        return next((j for j in range(len(ze)) if not used_z[j] and ze[j][0] == 'r'), None)
    def rest_ok(skip_p, extra_used=(), extra_poles=()):
        zs = [ze[j][0] for j in range(len(ze)) if not used_z[j] and j not in extra_used]
        poles = list(extra_poles) + [('r', 1) for _ in deferred]
        for k in range(n):
            if used_p[k] or k in skip_p: continue
            poles.append((pe[k][0], 1 if pe[k][0] == 'r' else 2))
        return feasible(zs, poles)
    def do_real(i):
        h = head()
        if h is None:
            return ('take', ())
        if ze[h][0] == 'r':
            return ('take', (h,))
        j = next((j for j in range(i + 1, n) if not used_p[j] and pe[j][0] == 'r' and j not in deferred), None)
        if j is not None:
            return ('pair', (h,), j)
        return ('defer',)
    def finish_real(i, res):
        if res[0] == 'pair':
            used_p[res[2]] = True
            for h in res[1]: used_z[h] = True
            out.append(((i, res[2]), list(res[1])))
        else:
            for h in res[1]: used_z[h] = True
            out.append(((i,), list(res[1])))
    def retry_deferred():
        while deferred:
            i = deferred[0]
            h = head()
            if h is not None and ze[h][0] == 'c':
                return
            deferred.pop(0)
            finish_real(i, ('take', (h,) if h is not None else ()))
    for i in range(n):
        if used_p[i]: continue
        used_p[i] = True
        if pe[i][0] == 'r':
            res = do_real(i)
            if res[0] == 'defer':
                deferred.append(i)
                continue
            finish_real(i, res)
        else:
            zl = []
            cand = [j for j in range(len(ze)) if not used_z[j]]
            pick = None
            for j in cand:
                if rest_ok({i}, extra_used=(j,), extra_poles=(('c', 1),) if ze[j][0] == 'r' else ()):
                    pick = j; break
            if pick is not None:
                used_z[pick] = True; zl.append(pick)
                if ze[pick][0] == 'r' and not rest_ok({i}):
                    r2 = next_real_zero()
                    if r2 is not None:
                        used_z[r2] = True; zl.append(r2)
            out.append(((i,), zl))
        retry_deferred()
    for i in list(deferred):
        h = next_real_zero()
        finish_real(i, ('take', (h,) if h is not None else ()))
    return out

def zpk2ss_siso(Z, P, k):
    """MATLAB R2019b zpk -> ss (proper SISO), reverse-engineered"""
    Z = np.atleast_1d(np.asarray(Z, complex)).ravel(); P = np.atleast_1d(np.asarray(P, complex)).ravel()
    def ents(V):
        used = [False]*len(V); out = []
        for i, v in enumerate(V):
            if used[i]: continue
            used[i] = True
            if v.imag != 0:
                j = min((j for j in range(len(V)) if not used[j] and V[j].imag != 0),
                        key=lambda j: abs(V[j] - np.conj(v)))
                used[j] = True
                out.append(('c', complex(v.real, abs(v.imag))))
            else:
                out.append(('r', v.real))
        return out
    if k == 0:
        return np.zeros((0,0)), np.zeros((0,1)), np.zeros((1,0)), 0.0
    mag = lambda e: abs(e[1])
    pe = sorted(ents(P), key=mag); ze = sorted(ents(Z), key=mag)          # stable sorts
    secs = []
    for ps, zl in assign(pe, ze):
        zs = []
        for j in zl:
            z = ze[j]
            zs += [z[1], np.conj(z[1])] if z[0] == 'c' else [z[1]]
        if len(ps) == 2:
            secs.append(section_realpair(pe[ps[0]][1], pe[ps[1]][1], zs))
        elif pe[ps[0]][0] == 'r':
            secs.append(section(('r', pe[ps[0]][1]), [np.real(z) for z in zs]))
        else:
            p = pe[ps[0]][1]
            secs.append(section(('c', p.real, p.imag), zs))
    if not secs:
        return np.zeros((0,0)), np.zeros((0,1)), np.zeros((1,0)), float(k)
    return finish(*cascade(secs), k, False)
