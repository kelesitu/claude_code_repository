"""Python reference of MATLAB R2019b tf -> ss realization (reverse-engineered
from the N2 reference data; matches all 48 proper SISO/MIMO cases exactly).
Used to validate the C implementation."""
import numpy as np, scipy.linalg as sl
def mround(x):  # MATLAB round: half away from zero
    return np.sign(x)*np.floor(np.abs(x)+0.5)
def strip(p):
    p = np.atleast_1d(np.asarray(p, float)).ravel()
    nz = np.nonzero(p)[0]
    return p[nz[0]:] if len(nz) else np.zeros(1)
def simo_block(nums, den):
    """controllable companion for column-entries sharing den; nums list of padded numerators.
    returns A,B,C,D scaled like MATLAB"""
    den = strip(den); a = den/den[0]; n = len(a)-1
    p = len(nums)
    D = np.zeros((p,1)); C0 = np.zeros((p,n))
    for i,num in enumerate(nums):
        num = strip(num); num = np.concatenate([np.zeros(n+1-len(num)), num]) if len(num) <= n+1 else num
        b = num/den[0]
        D[i,0] = b[0]; C0[i,:] = b[1:] - b[0]*a[1:]
    if n == 0:
        return np.zeros((0,0)), np.zeros((0,1)), np.zeros((p,0)), D
    A0 = np.zeros((n,n)); A0[0,:] = -a[1:]; A0[1:,:-1] += np.eye(n-1)
    B0 = np.zeros((n,1)); B0[0,0] = 1
    _, (sa, _) = sl.matrix_balance(A0, permute=False, separate=True)
    Bs = B0/sa[:,None]; Cs = C0*sa[None,:]
    nb = np.sum(np.abs(Bs)); nc = np.sum(np.abs(Cs))
    c = 0 if nc == 0 else mround(0.5*np.log2(nb/nc))
    t = sa*2.0**c
    return A0*(t[None,:]/t[:,None]), B0/t[:,None], C0*t[None,:], D
def tf2ss(num, den):
    """num, den: 2D object arrays (ny x nu) of coefficient vectors. column-wise realization."""
    ny, nu = num.shape
    blocks = []  # (A, B col index, C rows dict, )
    As=[]; Bcols=[]; Crows=[]; D = np.zeros((ny,nu))
    for j in range(nu):
        groups = []  # list of (den, [rows])
        for i in range(ny):
            d = strip(den[i,j]); dn = d/d[0]
            for g in groups:
                if len(g[0]) == len(dn) and np.array_equal(g[0], dn): g[1].append(i); break
            else: groups.append((dn, [i]))
        for (dn, rows) in groups:
            A, B, C, Dg = simo_block([num[i,j] for i in rows], den[rows[0], j])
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
