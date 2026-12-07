import numpy as np, math, sys
from scipy.stats import special_ortho_group
rng = np.random.default_rng(3)
dh, Kz = 4, 2          # per-head dim, child head count; parent has 2*Kz heads
D = Kz * dh            # child fiber dim (slot dim)
c2, wperp = 1.7, 0.9
eps = np.array([1, -1, -1, 1])  # eps_{ab} = (-1)^{a+b} for children (00,10,01,11)

def blk():  # element of SO(dh)^Kz as block-diagonal D x D
    M = np.zeros((D, D))
    for k in range(Kz): M[k*dh:(k+1)*dh, k*dh:(k+1)*dh] = special_ortho_group.rvs(dh, random_state=rng)
    return M

def E(phiP0, phiP1, phic, U0, U1):
    t1 = sum(np.sum((phiP0 - U0[c] @ phic[c])**2) for c in range(4))
    r = phiP1 - 0.25 * sum(eps[c] * U1[c] @ phic[c] for c in range(4))
    return c2/2 * wperp/4 * t1 + c2/2 * wperp * np.sum(r**2), r

phiP0, phiP1 = rng.normal(size=D), rng.normal(size=D)
phic = [rng.normal(size=D) for _ in range(4)]
U0 = [blk() for _ in range(4)]; U1 = [blk() for _ in range(4)]
E0, r = E(phiP0, phiP1, phic, U0, U1)
# analytic gradients (3.17)-(3.19)
gP0 = c2*wperp/4 * sum(phiP0 - U0[c] @ phic[c] for c in range(4))
gP1 = c2*wperp * r
gc = [-c2*wperp/4 * (U0[c].T @ (phiP0 - U0[c] @ phic[c]) + eps[c] * U1[c].T @ r) for c in range(4)]
skew = lambda X: 0.5*(X - X.T)
def proj_blocks(X):  # project onto block-diag so(dh)^Kz
    Y = np.zeros_like(X)
    for k in range(Kz): Y[k*dh:(k+1)*dh, k*dh:(k+1)*dh] = X[k*dh:(k+1)*dh, k*dh:(k+1)*dh]
    return Y
gU0 = [-c2*wperp/4 * U0[c] @ proj_blocks(skew(U0[c].T @ np.outer(phiP0, phic[c]))) for c in range(4)]
gU1 = [-c2*wperp/4 * eps[c] * U1[c] @ proj_blocks(skew(U1[c].T @ np.outer(r, phic[c]))) for c in range(4)]
# finite differences (4th order central)
h = 1e-3
def fd_vec(f, x):
    g = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = h
        g[i] = (-f(x+2*e) + 8*f(x+e) - 8*f(x-e) + f(x-2*e)) / (12*h)
    return g
err = []
err.append(np.abs(fd_vec(lambda x: E(x, phiP1, phic, U0, U1)[0], phiP0) - gP0).max())
err.append(np.abs(fd_vec(lambda x: E(phiP0, x, phic, U0, U1)[0], phiP1) - gP1).max())
for c in range(4):
    def f(x, c=c):
        pc = list(phic); pc[c] = x; return E(phiP0, phiP1, pc, U0, U1)[0]
    err.append(np.abs(fd_vec(f, phic[c]) - gc[c]).max())
# Riemannian gradient check: directional derivative along U exp(t Omega), Omega block-skew
from scipy.linalg import expm
def rand_omega():
    X = proj_blocks(rng.normal(size=(D, D))); return X - X.T
for slot, (Us, gUs) in enumerate([(U0, gU0), (U1, gU1)]):
    for c in range(4):
        Om = rand_omega()
        def f(t, c=c, Om=Om, slot=slot):
            Uc = [u.copy() for u in Us]; Uc[c] = Us[c] @ expm(t*Om)
            return E(phiP0, phiP1, phic, Uc if slot == 0 else U0, Uc if slot == 1 else U1)[0]
        dd = (-f(2*h) + 8*f(h) - 8*f(-h) + f(-2*h)) / (12*h)
        err.append(abs(dd - np.trace((Us[c] @ Om).T @ gUs[c])))   # <grad, U Omega>_F
print('max |FD - analytic| over all 5 gradient families:', max(err))
# zero frustration on flat fields
phibar = rng.normal(size=D)
Ef, _ = E(phibar, np.zeros(D), [phibar]*4, [np.eye(D)]*4, [np.eye(D)]*4)
print('flat-field energy:', Ef)
# gauge invariance
gP0_, gP1_ = blk(), blk(); gcs = [blk() for _ in range(4)]
Eg, _ = E(gP0_ @ phiP0, gP1_ @ phiP1, [gcs[c] @ phic[c] for c in range(4)],
          [gP0_ @ U0[c] @ gcs[c].T for c in range(4)], [gP1_ @ U1[c] @ gcs[c].T for c in range(4)])
print('|Delta E| under gauge transformation:', abs(Eg - E0))
# CFL-type quadratic bound
bound = c2*wperp*(np.sum(phiP0**2) + np.sum(phiP1**2) + 0.5*sum(np.sum(p**2) for p in phic))
print('E <= bound ?', E0 <= bound, E0, bound)
# naive edge-wise wavelet coupling: mass gap on flat fields
naive = c2/2*wperp*sum(np.sum((np.zeros(D) - eps[c]*phibar)**2) for c in range(4))
print('naive edgewise wavelet coupling energy on flat field (should be >0):', naive)
