import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.stats import ortho_group, special_ortho_group
from complex import build
rng = np.random.default_rng(0)

def conn_laplacian(K, d, U, w):
    V = K['V']; idx = {v: i for i, v in enumerate(V)}; n = len(V)
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for e, (a, b) in enumerate(K['Eh'] + K['Ev']):
        i, j = idx[a], idx[b]
        diag[i] += w[e]; diag[j] += w[e]
        Uij = U[e]           # transports j -> i
        for r in range(d):
            for c in range(d):
                if Uij[r, c] != 0:
                    rows += [i*d+r, j*d+c]; cols += [j*d+c, i*d+r]; vals += [-w[e]*Uij[r, c], -w[e]*Uij[r, c]]
    for i in range(n):
        for r in range(d):
            rows.append(i*d+r); cols.append(i*d+r); vals.append(diag[i])
    Lmat = sp.csr_matrix((vals, (rows, cols)), shape=(n*d, n*d))
    return Lmat, diag

for (X0, Y0, d) in [(16, 16, 6), (64, 64, 4), (33, 20, 6)]:
    K = build(X0, Y0); nE = len(K['Eh']) + len(K['Ev'])
    wmax = 1.0
    # (a) random orthogonal links, random weights
    U = [ortho_group.rvs(d, random_state=rng) for _ in range(nE)]
    w = rng.uniform(0, wmax, nE)
    Lm, diag = conn_laplacian(K, d, U, w)
    lmax = spla.eigsh(Lm, k=1, which='LA', return_eigenvectors=False)[0]
    lmin = spla.eigsh(Lm, k=1, which='SA', return_eigenvectors=False)[0]
    sym_err = abs(Lm - Lm.T).max()
    print(f'{X0}x{Y0} d={d} random O(d), w~U[0,1]: lambda_min={lmin:.3e} lambda_max={lmax:.4f}  2*max_i sum_j w_ij={2*diag.max():.4f}  18*wmax={18*wmax}  symmetric_err={sym_err:.1e}')
    # (b) adversarial: all links = -I, w = wmax  (signless Laplacian)
    U2 = [-np.eye(d) for _ in range(nE)]; w2 = np.full(nE, wmax)
    Lm2, diag2 = conn_laplacian(K, d, U2, w2)
    lmax2 = spla.eigsh(Lm2, k=1, which='LA', return_eigenvectors=False)[0]
    print(f'   links=-I, w=wmax: lambda_max={lmax2:.4f}  2*max deg*wmax={2*diag2.max():.1f}')
