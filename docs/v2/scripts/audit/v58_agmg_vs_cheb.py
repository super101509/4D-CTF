"""V5 audit (D18 / v2.0 Sec.6 'xi=100 beats oracle Chebyshev 4.00x FLOPs'):
Work-normalised comparison of an ideal 2-slot AG-MG W-cycle (exact ground-space test vectors, Algorithm-2-like
block-QR hierarchy, Galerkin, 2+2 smoothing, gamma=2, coarsest exact) against Chebyshev iteration with
oracle spectral bounds, on uniform (Landau) and SO(4)-scrambled pi-flux, at mu=0.01 (xi=10) and mu=1e-4 (xi=100).
Work unit = multiply-adds; vector ops counted. Reads review helpers (pf.py, a05_wcycle.py) read-only.
Usage: OMP_NUM_THREADS=1 python3 -I v58_agmg_vs_cheb.py [L ...]"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'paper-review', 'scripts', 'V5_multigrid_speedups'))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from pf import build_K0, random_gauge, LAM1, OMEGA
from a05_wcycle import build_hierarchy

def make_cycle(As, Ps, lu, coarse='rich', wJ=0.5):
    Dinv = [1.0 / A.diagonal() for A in As]
    def cyc(z, b, x):
        A = As[z]
        if z == len(As) - 1:
            return lu.solve(b)
        if z == 0 or coarse == 'rich':
            sm = lambda x: x + OMEGA * (b - A @ x)
        else:
            sm = lambda x: x + wJ * Dinv[z] * (b - A @ x)
        x = sm(sm(x)); r = b - A @ x; rc = Ps[z].T @ r; ec = np.zeros_like(rc)
        for _ in range(2 if z + 1 < len(As) - 1 else 1):
            ec = cyc(z + 1, rc, ec)
        x = x + Ps[z] @ ec
        return sm(sm(x))
    return cyc

def rho_W(As, Ps, lu, coarse, iters=400, seed=0):
    cyc = make_cycle(As, Ps, lu, coarse); A = As[0]; n = A.shape[0]
    e = np.random.default_rng(seed).standard_normal(n); rq = None
    for k in range(iters):
        en = -cyc(0, np.zeros(n), -e); q = (en @ (A @ e)) / (e @ (A @ e)); e = en / np.sqrt(en @ (A @ en))
        if rq is not None and abs(q - rq) < 1e-10:
            break
        rq = q
    return q

def wcycle_work(As, Ps):
    """multiply-adds per W-cycle: per non-coarsest visit 4 sweeps (nnz+2n each) + residual (nnz+n)
    + restriction nnz(P) + prolongation (nnz(P)+n); coarsest: dense triangular solves ~ n_c^2."""
    Z = len(As); W = 0.0
    for z in range(Z - 1):
        nnz, n = As[z].nnz, As[z].shape[0]
        visit = 4 * (nnz + 2 * n) + (nnz + n) + 2 * Ps[z].nnz + n
        W += 2 ** z * visit
    nc = As[-1].shape[0]
    W += 2 ** (Z - 1) * nc * nc
    return W

def main(Ls):
    tol = 1e-8
    print("cols: L flux mu | lam_min lam_max kappa | rho_W(rich coarse) rho_W(jac coarse) | W-cycle work / fine nnz |"
          " ChebOracle work-to-1e-8 / MG(best) work-to-1e-8  [>1 means MG cheaper]")
    for L in Ls:
        for scr in [False, True]:
            g = random_gauge(L, 4, seed=5) if scr else None
            K, U = build_K0(L, 4, g)
            n = K.shape[0]
            for mu in [1e-2, 1e-4]:
                A0 = (K + (mu - LAM1) * sp.identity(n)).tocsr()
                lam_max = 4 + 2 * np.sqrt(2) - LAM1 + mu
                lam_min = mu
                kappa = lam_max / lam_min
                w, G = spla.eigsh(A0, k=8, sigma=0.0, which='LM')
                X = G @ np.random.default_rng(1).standard_normal((8, 8))
                As, Ps, lu = build_hierarchy(L, A0, X)
                rR = rho_W(As, Ps, lu, 'rich'); rJ = rho_W(As, Ps, lu, 'jac')
                Wc = wcycle_work(As, Ps)
                rbest = min(rR, rJ)
                mg_work = np.log(1 / tol) / -np.log(rbest) * Wc
                sig = (np.sqrt(kappa) - 1) / (np.sqrt(kappa) + 1)
                cheb_it = np.log(2 / tol) / -np.log(sig)
                cheb_work = cheb_it * (A0.nnz + 3 * n)
                rich_bare = (1 - OMEGA * mu) ** 4
                print(f"L={L:3d} {'scr' if scr else 'uni'} mu={mu:.0e} | {lam_min:.0e} {lam_max:.4f} {kappa:9.1f} | "
                      f"{rR:.4f} ({np.log(rR)/np.log(rich_bare):7.1f}x) {rJ:.4f} ({np.log(rJ)/np.log(rich_bare):7.1f}x) | "
                      f"{Wc/A0.nnz:6.2f} | cheb {cheb_it:7.0f} it, work ratio cheb/MG = {cheb_work/mg_work:6.2f}", flush=True)

if __name__ == '__main__':
    main([int(a) for a in sys.argv[1:]] or [32])
