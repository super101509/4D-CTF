import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""D14: exact two-grid convergence factor for static / 1-slot / 2-slot prolongators on pi-flux,
with Table-4 smoother: 2 pre + 2 post Richardson/'weighted Jacobi' sweeps x <- x + 0.14 (b - A x)
(caption: rho_bare = (1-0.14*0.01)^4 = 0.99441). Also checks the block-Gram / capture lower bound.
"""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla
from pf import *

np.set_printoptions(precision=5, suppress=True)
rho_bare = (1 - OMEGA * MU) ** 4
print("rho_bare =", rho_bare, " XZ bound with c<=1/2: 1-2(1-rho_bare) =", 1 - 2 * (1 - rho_bare),
      " 1-8*omega*mu =", 1 - 8 * OMEGA * MU)


def analyse(L, scramble, seed=1):
    dh = 4
    g = random_gauge(L, dh, seed=seed) if scramble else None
    K, U = build_K0(L, dh, g)
    n = K.shape[0]
    Kd = K.toarray()
    w, Vec = np.linalg.eigh(Kd)
    lam1 = w[0]
    mult = np.sum(np.abs(w - lam1) < 1e-9)
    A = Kd + (MU - lam1) * np.eye(n)
    wA = w - lam1 + MU
    G = Vec[:, :mult]  # ground space basis (orthonormal)
    # block Gram of ground space on each 2x2 block
    devs = []
    for cs in blocks(L):
        ind = np.concatenate([np.arange(c * dh, c * dh + dh) for c in cs])
        GB = G[ind, :]
        devs.append(np.abs(GB.T @ GB - (4.0 / L**2) * np.eye(mult)).max())
    # A^{1/2}
    Ah = (Vec * np.sqrt(wA)) @ Vec.T
    S2 = np.eye(n) - OMEGA * A
    S2 = S2 @ S2
    res = {}

    def rho_two_grid(P):
        P = P.toarray() if sp.issparse(P) else P
        Z = Ah @ P
        Ac = P.T @ A @ P
        H = np.eye(n) - Z @ np.linalg.solve(Ac, Z.T)
        H = S2 @ H @ S2
        ev = np.linalg.eigvalsh((H + H.T) / 2)
        cap = np.linalg.eigvalsh(G.T @ P @ np.linalg.solve(P.T @ P, P.T @ G))  # capture spectrum over ground space
        return ev.max(), ev.min(), cap

    rng = np.random.default_rng(seed + 100)
    # static, covariant tree transports
    res['static_cov'] = rho_two_grid(static_P(L, U, dh, covariant=True))
    res['static_naive'] = rho_two_grid(static_P(L, U, dh, covariant=False))
    # 1-slot converged: 4 random combos of ground vectors
    V1 = G @ rng.standard_normal((mult, 4))
    res['1slot_converged'] = rho_two_grid(adaptive_P(L, V1, dh))
    # 1-slot from random vectors with Chebyshev-like smoothing (k sweeps of Richardson, then normalize)
    for k in [20, 100, 400]:
        V = rng.standard_normal((n, 4))
        for _ in range(k):
            V = V - (1.0 / 6.0) * (A @ V)
            V /= np.linalg.norm(V, axis=0)
        res[f'1slot_smoothed_k{k}'] = rho_two_grid(adaptive_P(L, V, dh))
    # 2-slot converged (8 ground vectors) for reference
    V2 = G @ rng.standard_normal((mult, 8))
    res['2slot_converged'] = rho_two_grid(adaptive_P(L, V2, dh))
    print(f"\nL={L} scramble={scramble}: lam1={lam1:.6f} (4-2sqrt2={LAM1:.6f}), mult={mult}, "
          f"max|blockGram-(4/L^2)I|={max(devs):.2e}, lambda_max(A0)={wA[-1]:.4f}")
    for k, (rmax, rmin, cap) in res.items():
        bound = 1 - (1 - rho_bare) / (1 - cap.min()) if cap.min() < 1 else float('nan')
        sp_ = np.log(rmax) / np.log(rho_bare)
        print(f"  {k:22s} rho_TG={rmax:.6f}  (min eig {rmin:+.4f})  capture eigs min/mean/max="
              f"{cap.min():.4f}/{cap.mean():.4f}/{cap.max():.4f}  XZ-bound={bound:.5f}  speedup(ln rho/ln rho_bare)={sp_:.3f}")


for L in [8, 16]:
    for scr in [False, True]:
        analyse(L, scr)
