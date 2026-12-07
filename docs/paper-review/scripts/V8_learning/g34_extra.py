import os
"""G34 extras:
 (1) L=128 pyramid with full z=0 pin (is lam_min converging to a positive constant?)
 (2) How many of the lifted (formerly gauge) modes have curvature < lam_gauge?
 (3) Rayleigh quotient of pure gauge directions: stabilizer-type vs broken-type.
"""
import numpy as np
import scipy.sparse.linalg as spla
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, chain, pyramid, so_basis
from g34_funcs import tangential_block, lam_min_sparse

mu, cU = 2.4, 1.1
lam_g = mu / (2 * (cU + 1))

# (1)
for L in (128,):
    V, E, et, el, P, pt, pl, layer, Z = pyramid(L, L)
    w_e = 4.0 ** np.array(el, float); beta_p = 4.0 ** np.array(pl, float)
    pins = list(np.where(layer == 0)[0])
    H = tangential_block(V, E, P, w_e, beta_p, lam_g, pin_soft=pins, kappa=1.0)
    print(f'(1) pyramid L={L} (V={V}), 4^z weights, all z=0 pinned k=1: lam_min = {lam_min_sparse(H):.4e}')
    pins1 = [int(np.where(layer == 0)[0][0])]
    H1 = tangential_block(V, E, P, w_e, beta_p, lam_g, pin_soft=pins1, kappa=1.0)
    print(f'    same, single pinned z=0 vertex: lam_min = {lam_min_sparse(H1):.4e}')

# (2) unpinned chain, d=3: spectrum of anchored Hessian
V = 16; d = 3
H, _ = build_hessian(V, chain(V), [], d, mu=mu, cU=cU)
ev = np.linalg.eigvalsh(H)
gauge_dim = V * d * (d - 1) // 2 - (d - 1) * (d - 2) // 2
print(f'\n(2) chain V={V}, d={d}, R1 anchor, no pin: #zero = {np.sum(ev < 1e-10)}, '
      f'#eigs in (0, lam_g) = {np.sum((ev > 1e-10) & (ev < lam_g - 1e-12))}, gauge-orbit dim = {gauge_dim}')
print('    smallest nonzero eigenvalues:', np.round(ev[(ev > 1e-10)][:6], 5))

# (3) Rayleigh quotients of pure gauge directions on the chain (no pin)
B, idx = so_basis(d)
r0 = 1.0; e0 = np.eye(d)[0]
nphi = V * d
def gauge_vec(xi):  # xi: V x d x d skew
    x = np.zeros(H.shape[0])
    for i in range(V):
        x[i * d:(i + 1) * d] = r0 * xi[i] @ e0
    for e, (i, j) in enumerate(chain(V)):
        Om = xi[i] - xi[j]
        # coordinates in orthonormal basis
        x[nphi + e * len(B): nphi + (e + 1) * len(B)] = [np.sum(Om * Bk) for Bk in B]
    return x
for kind, (a, b) in (('stabilizer so(d-1) generator', (1, 2)), ('broken generator (moves e0)', (0, 1))):
    for kmode in (1, 4, 8):
        xi = np.zeros((V, d, d))
        for i in range(V):
            s = np.cos(np.pi * kmode * (i + 0.5) / V)
            xi[i][a, b] = s; xi[i][b, a] = -s
        x = gauge_vec(xi)
        H0, _ = build_hessian(V, chain(V), [], d, mu=0.0, cU=cU)
        print(f'(3) {kind:30s} k={kmode}: |H_E x| = {np.linalg.norm(H0 @ x):.1e} (gauge dir), '
              f'Rayleigh(H_total) = {x @ H @ x / (x @ x):.4f}  vs lam_g = {lam_g:.4f}')
