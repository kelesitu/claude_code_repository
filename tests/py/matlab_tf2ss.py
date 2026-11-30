"""Python reference of MATLAB R2019b tf -> ss realization (reverse-engineered
from the N2 reference data; matches all 82 proper SISO/MIMO cases exactly).
The C implementation is ctrl/src/ctrl_tf.c."""
import numpy as np, scipy.linalg as sl
def mround(x):  # MATLAB round: half away from zero
    return np.sign(x)*np.floor(np.abs(x)+0.5)
def strip(p):
    p = np.atleast_1d(np.asarray(p, float)).ravel()
    nz = np.nonzero(p)[0]
    return p[nz[0]:] if len(nz) else np.zeros(1)
def mnorm1(M):
    """MATLAB norm(M,1): vector 1-norm for a row/column, else max column sum"""
    M = np.atleast_2d(M)
    if min(M.shape) == 1: return float(np.sum(np.abs(M)))
    return float(np.max(np.sum(np.abs(M), axis=0)))
def is_zero(num):
    return not np.any(np.asarray(num, float))
def simo_block(nums, dens):
    """controllable companion shared by entries whose monic denominators are equal"""
    d0 = strip(dens[0]); a = d0/d0[0]; n = len(a)-1
    p = len(nums)
    D = np.zeros((p,1)); C0 = np.zeros((p,n))
    for i,(num,den) in enumerate(zip(nums, dens)):
        den = strip(den)
        num = strip(num)
        num = np.concatenate([np.zeros(n+1-len(num)), num])
        b = num/den[0]
        D[i,0] = b[0]; C0[i,:] = b[1:] - b[0]*a[1:]
    if n == 0:
        return np.zeros((0,0)), np.zeros((0,1)), np.zeros((p,0)), D
    A0 = np.zeros((n,n)); A0[0,:] = -a[1:]; A0[1:,:-1] += np.eye(n-1)
    B0 = np.zeros((n,1)); B0[0,0] = 1
    _, (sa, _) = sl.matrix_balance(A0, permute=False, separate=True)
    Bs = B0/sa[:,None]; Cs = C0*sa[None,:]
    nb = mnorm1(Bs); nc = mnorm1(Cs)
    c = 0 if nc == 0 else mround(0.5*np.log2(nb/nc))
    t = sa*2.0**c
    return A0*(t[None,:]/t[:,None]), B0/t[:,None], C0*t[None,:], D
def miso_block(nums, dens):
    """observable companion shared by the entries of a row (common den).
    A = [0 .. -a_n; 1 0 .. -a_{n-1}; ...; 0 .. 1 -a_1], C = e_n'"""
    d0 = strip(dens[0]); a = d0/d0[0]; n = len(a)-1
    m = len(nums)
    D = np.zeros((1,m)); B0 = np.zeros((n,m))
    for j,(num,den) in enumerate(zip(nums, dens)):
        den = strip(den); num = strip(num)
        num = np.concatenate([np.zeros(n+1-len(num)), num])
        b = num/den[0]
        D[0,j] = b[0]; B0[:,j] = (b[1:] - b[0]*a[1:])[::-1]
    if n == 0:
        return np.zeros((0,0)), np.zeros((0,m)), np.zeros((1,0)), D
    A0 = np.zeros((n,n)); A0[:,-1] = -a[1:][::-1]; A0[1:,:-1] += np.eye(n-1)
    C0 = np.zeros((1,n)); C0[0,-1] = 1
    _, (sa, _) = sl.matrix_balance(A0, permute=False, separate=True)
    Bs = B0/sa[:,None]; Cs = C0*sa[None,:]
    # balance measured on the transposed (column) problem: norm(B.',1), norm(C.',1)
    nb = mnorm1(Bs.T); nc = mnorm1(Cs.T)
    c = 0 if nb == 0 else mround(0.5*np.log2(nb/nc))
    t = sa*2.0**c
    return A0*(t[None,:]/t[:,None]), B0/t[:,None], C0*t[None,:], D
def tf2ss_row(num, den):
    ny, nu = num.shape
    As=[]; Bs=[]; Cs=[]; D = np.zeros((ny,nu))
    for i in range(ny):
        cols = [j for j in range(nu) if not is_zero(num[i,j])]
        if not cols: continue
        A, B, C, Dg = miso_block([num[i,j] for j in cols], [den[i,j] for j in cols])
        As.append(A); Bs.append((cols, B)); Cs.append((i, C))
        for k,j in enumerate(cols): D[i,j] = Dg[0,k]
    n = sum(A.shape[0] for A in As)
    A = sl.block_diag(*As) if n else np.zeros((0,0)); B = np.zeros((n,nu)); C = np.zeros((ny,n))
    off = 0
    for A_, (cols, B_), (i, C_) in zip(As, Bs, Cs):
        m = A_.shape[0]
        for k,j in enumerate(cols): B[off:off+m, j] = B_[:,k]
        C[i, off:off+m] = C_[0,:]
        off += m
    return A, B, C, D
def groups_of_column(num, den, j):
    ny = num.shape[0]; groups = []; statics = []
    for i in range(ny):
        if is_zero(num[i,j]): continue
        d = strip(den[i,j]); dn = d/d[0]
        for g in groups:
            if len(g[0]) == len(dn) and np.array_equal(g[0], dn): g[1].append(i); break
        else: groups.append((dn, [i]))
    return groups
def order_colwise(num, den):
    return sum(len(g[0])-1 for j in range(num.shape[1]) for g in groups_of_column(num, den, j))
def tf2ss_col(num, den):
    ny, nu = num.shape
    As=[]; Bcols=[]; Crows=[]; D = np.zeros((ny,nu))
    for j in range(nu):
        for (dn, rows) in groups_of_column(num, den, j):
            A, B, C, Dg = simo_block([num[i,j] for i in rows], [den[i,j] for i in rows])
            As.append(A); Bcols.append((j, B)); Crows.append((rows, C))
            for k,i in enumerate(rows): D[i,j] = Dg[k,0]
    n = sum(A.shape[0] for A in As)
    A = sl.block_diag(*As) if n else np.zeros((0,0)); B = np.zeros((n,nu)); C = np.zeros((ny,n))
    off = 0
    for A_, (j, B_), (rows, C_) in zip(As, Bcols, Crows):
        m = A_.shape[0]; B[off:off+m, j] = B_[:,0]
        for k,i in enumerate(rows): C[i, off:off+m] = C_[k,:]
        off += m
    return A, B, C, D
def tf2ss(num, den):
    """MATLAB R2019b tf -> ss for proper models: column-wise realization, or
    the flipped transpose of the column realization of G.' when that has
    fewer states."""
    oc = order_colwise(num, den); orow = order_colwise(num.T, den.T)
    # row-wise only when every row shares one (monic, identical) denominator
    rows_common = all(len(groups_of_column(num.T, den.T, i)) <= 1 for i in range(num.shape[0]))
    if rows_common and orow < oc:
        return tf2ss_row(num, den)
    return tf2ss_col(num, den)
