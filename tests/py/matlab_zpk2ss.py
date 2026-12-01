"""Python reference of MATLAB R2019b zpk -> ss realization for proper SISO
models (reverse-engineered; exact on all 78 reference cases). Use
zpk2ss_siso(Z, P, k). The C implementation is ctrl/src/ctrl_zpk.c."""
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
    pe = ents(P); ze = ents(Z)
    mag = lambda e: abs(e[1])
    pe = sorted(pe, key=mag); ze = sorted(ze, key=mag)          # stable sorts
    cap = [1 if e[0] == 'r' else 2 for e in pe]
    att = [[] for _ in pe]; partner = [None]*len(pe); order = []
    for z in ze:
        need = 2 if z[0] == 'c' else 1
        for i, p in enumerate(pe):
            if partner[i] == 'taken': continue
            if z[0] == 'c' and p[0] == 'r':
                if cap[i] < 1 or att[i]: continue
                # needs a second free real pole
                j = next((j for j in range(i+1, len(pe)) if pe[j][0] == 'r' and cap[j] == 1 and partner[j] is None and not att[j]), None)
                if j is None: continue
                partner[i] = j; partner[j] = 'taken'; cap[i] = 0; cap[j] = 0
                att[i] += [z[1], np.conj(z[1])]
                if i not in order: order.append(i)
                break
            if cap[i] < need: continue
            att[i] += [z[1], np.conj(z[1])] if z[0] == 'c' else [z[1]]
            cap[i] -= need
            if i not in order: order.append(i)
            break
    rest = [i for i in range(len(pe)) if i not in order and partner[i] != 'taken']
    secs = []
    for i in order + rest:
        p = pe[i]
        if partner[i] is not None and partner[i] != 'taken':
            secs.append(section_realpair(p[1], pe[partner[i]][1], att[i]))
        elif p[0] == 'r':
            secs.append(section(('r', p[1]), [np.real(z) for z in att[i]]))
        else:
            secs.append(section(('c', p[1].real, p[1].imag), att[i]))
    if not secs:
        return np.zeros((0,0)), np.zeros((0,1)), np.zeros((1,0)), float(k)
    return finish(*cascade(secs), k, False)
