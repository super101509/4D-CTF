import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""A05/D18 support: 2-slot AG-MG two-grid and W-cycle asymptotic rates on uniform / scrambled pi-flux,
Algorithm-2-like hierarchy: level-0 block-QR of 8 test vectors on 2x2 blocks; restrict X <- P^T X;
coarse levels: 2x2 blocks of coarse sites, block-QR of 8 restricted vectors; Galerkin A_{z+1}=P^T A_z P.
Smoother: 2 pre + 2 post Richardson omega=0.14 at every level; W-cycle gamma=2; coarsest exact.
Test vectors: (a) exact ground space (ideal), (b) random vectors + k Richardson/Chebyshev-free smoothing sweeps."""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from pf import *

rho_bare = (1 - OMEGA * MU) ** 4


def coarse_blocks(Lz):
    """2x2 blocks of an Lz x Lz periodic coarse grid of sites."""
    return blocks(Lz)


def blockqr_P(Lz, X, dof):
    """X: (Lz^2*dof) x Nv. Blocks of 2x2 sites -> Nv coarse dofs per block."""
    n, Nv = X.shape
    nb = (Lz // 2) ** 2
    rows, cols, vals = [], [], []
    for b, cs in enumerate(blocks(Lz)):
        ind = np.concatenate([np.arange(c * dof, c * dof + dof) for c in cs])
        Q, R = np.linalg.qr(X[ind, :])
        rows.extend(np.repeat(ind, Nv)); cols.extend(np.tile(b * Nv + np.arange(Nv), len(ind))); vals.extend(Q.ravel())
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, nb * Nv))


def build_hierarchy(L, A0, X, Nv=8, dh=4, coarse_sweeps=0):
    As, Ps = [A0.tocsr()], []
    Lz, dof = L, dh
    while Lz > 2:
        P = blockqr_P(Lz, X, dof)
        Ps.append(P)
        Ac = (P.T @ As[-1] @ P).tocsr()
        As.append(Ac)
        X = P.T @ X
        Lz //= 2
        dof = Nv
        for _ in range(coarse_sweeps):
            X = X - OMEGA * (Ac @ X)
    lu = spla.splu(As[-1].tocsc())
    return As, Ps, lu


def cycle(As, Ps, lu, z, b, x, gamma=2):
    A = As[z]
    if z == len(As) - 1:
        return lu.solve(b)
    for _ in range(2):
        x = x + OMEGA * (b - A @ x)
    r = b - A @ x
    rc = Ps[z].T @ r
    ec = np.zeros_like(rc)
    g = gamma if z + 1 < len(As) - 1 else 1
    for _ in range(g):
        ec = cycle(As, Ps, lu, z + 1, rc, ec, gamma)
    x = x + Ps[z] @ ec
    for _ in range(2):
        x = x + OMEGA * (b - A @ x)
    return x


def rho_power(As, Ps, lu, n, gamma=2, iters=300, seed=0, twogrid=False):
    rng = np.random.default_rng(seed)
    A = As[0]
    e = rng.standard_normal(n)
    rq = None
    for k in range(iters):
        if twogrid:
            # exact coarse solve at level 1
            x = e.copy()
            x = x - OMEGA * (A @ x); x = x - OMEGA * (A @ x)
            Ac = As[1]
            x = x - Ps[0] @ spla.spsolve(Ac.tocsc(), Ps[0].T @ (A @ x))
            x = x - OMEGA * (A @ x); x = x - OMEGA * (A @ x)
            e_new = x
        else:
            e_new = -cycle(As, Ps, lu, 0, np.zeros(n), -e, gamma)  # error propagation: x=-e, b=0
        rq_new = (e_new @ (A @ e)) / (e @ (A @ e))  # A-Rayleigh quotient of A-selfadjoint E
        e = e_new / np.sqrt(e_new @ (A @ e_new))
        if rq is not None and abs(rq_new - rq) < 1e-10:
            rq = rq_new
            break
        rq = rq_new
    return rq, k


if __name__ == '__main__':
    for L in [int(a) for a in sys.argv[1:]] or [8, 16, 32]:
        for scr in [False, True]:
            g = random_gauge(L, 4, seed=5) if scr else None
            K, U = build_K0(L, 4, g)
            n = K.shape[0]
            A0 = (K + (MU - LAM1) * sp.identity(n)).tocsr()
            # ideal ground space via shift-invert Lanczos
            w, G = spla.eigsh(A0, k=8, sigma=0.0, which='LM')
            X = G @ np.random.default_rng(1).standard_normal((8, 8))
            As, Ps, lu = build_hierarchy(L, A0, X)
            r2, k2 = rho_power(As, Ps, lu, n, twogrid=True)
            rW, kW = rho_power(As, Ps, lu, n)
            print(f"L={L} scr={int(scr)} levels={len(As)} eig(A0)[:8]={np.round(np.sort(w),5)} | ideal 2-slot: rho_2G={r2:.4f} (it {k2}), "
                  f"rho_W={rW:.4f} (it {kW}), speedup_W={np.log(rW)/np.log(rho_bare):.1f}x", flush=True)
