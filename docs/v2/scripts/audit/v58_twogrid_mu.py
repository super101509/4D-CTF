"""V5 audit: exact-coarse two-grid rate rho_2G of the ideal 2-slot hierarchy vs L at mu = 1e-2, 1e-4
(uniform pi-flux, Landau gauge): is the W-cycle degradation at xi=100 a two-grid or a recursive effect?
Power iteration on the A-selfadjoint two-grid error operator (factorised coarse solve).
Usage: OMP_NUM_THREADS=1 python3 -I v58_twogrid_mu.py [L ...]   (default 16 32 64)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'paper-review', 'scripts', 'V5_multigrid_speedups'))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from pf import build_K0, LAM1, OMEGA
from a05_wcycle import blockqr_P
def rho2g(A, P, iters=1500, tol=1e-9):
    Ac = (P.T @ A @ P).tocsc(); lu = spla.splu(Ac)
    e = np.random.default_rng(0).standard_normal(A.shape[0]); rq = None
    for k in range(iters):
        x = e - OMEGA * (A @ e); x = x - OMEGA * (A @ x)
        x = x - P @ lu.solve(P.T @ (A @ x))
        x = x - OMEGA * (A @ x); x = x - OMEGA * (A @ x)
        q = (x @ (A @ e)) / (e @ (A @ e)); e = x / np.sqrt(x @ (A @ x))
        if rq is not None and abs(q - rq) < tol:
            return q, k
        rq = q
    return q, k
for L in [int(a) for a in sys.argv[1:]] or [16, 32, 64]:
    K, U = build_K0(L, 4, None); n = K.shape[0]; out = []
    for mu in [1e-2, 1e-4]:
        A0 = (K + (mu - LAM1) * sp.identity(n)).tocsr()
        w, G = spla.eigsh(A0, k=8, sigma=0.0, which='LM')
        P = blockqr_P(L, G, 4)
        r, k = rho2g(A0, P)
        out.append(f"mu={mu:.0e}: rho_2G={r:.4f} (it {k})")
    print(f"L={L}: " + " | ".join(out), flush=True)
