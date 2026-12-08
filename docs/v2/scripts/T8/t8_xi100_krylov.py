"""Chapter 8, Section 8.4 (Proposition 8.13): the xi = 100 comparison (v2.0 §6 / §10.1: AG-MG beats an 'oracle' Chebyshev iteration by
4.00x FLOPs and 1.41x wall clock). Uniform pi-flux, scalar colour (d_h copies identical), delta = 1e-4 (xi = 100).
Solvers for A x = b (b random, x0 = 0, stop at ||r||/||b|| <= 1e-8):
  CHEB-oracle : Chebyshev iteration with the exact spectral interval [delta, delta + 4 sqrt2];
  CG          : unpreconditioned conjugate gradients (no spectral information);
  W-stat      : stationary ideal 2-slot W-cycle (scaled coarse Richardson);
  W-PCG       : CG preconditioned by one W-cycle.
Work = flops counted per operation (matvec 2 nnz, axpy 2n, dot 2n); also expressed in fine-matvec equivalents.
Setup cost of AG-MG is NOT included (ideal, exact test vectors).
Cost models (iteration counts are identical in all three, because a d_h = 4 block-QR hierarchy built from the exact
ground space is gauge-equivalent to the canonical scalar one, Remark 8.8, with covariant scalar
Richardson smoothing on every level):
  canonical : measured flops of this scalar implementation (fine 5 nnz/row; coarse levels 5-point x I_2, Lemma 8.4);
  generic-U : d_h = 4 uniform Landau gauge with a generic block-QR basis: fine 5 nnz/row, coarse dense 8x8 blocks
              (40 nnz/row), P_0 8 nnz/row (model of t8_speedup_defs.py / review script d18_work.py, matvec-only);
  generic-S : as generic-U but SO(4)-scrambled links (fine 17 nnz/row).
Two regimes: (a) fixed xi = 100 (delta = 1e-4) for L = 32..256; (b) critical scaling delta = 1/L^2 (xi = L).
Run: OMP_NUM_THREADS=1 python3 -I t8_xi100_krylov.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
from t8_common import SQ2
from t8_mg import Hierarchy

TOL = 1e-8


def cg(A, b, tol=TOL, prec=None, maxit=100000):
    n = b.size; flops = 0.0
    x = np.zeros(n); r = b.copy(); nb = np.linalg.norm(b)
    z = prec(r) if prec else r
    p = z.copy(); rz = r @ z; flops += 2 * n
    for k in range(1, maxit + 1):
        Ap = A @ p; flops += 2 * A.nnz
        a = rz / (p @ Ap); flops += 2 * n
        x += a * p; r -= a * Ap; flops += 4 * n
        nr = np.linalg.norm(r); flops += 2 * n
        if nr <= tol * nb:
            return k, flops
        z = prec(r) if prec else r
        rz_new = r @ z; flops += 2 * n
        p = z + (rz_new / rz) * p; flops += 2 * n
        rz = rz_new
    return maxit, flops


def chebyshev(A, b, lmin, lmax, tol=TOL, maxit=1000000):
    """Classical Chebyshev iteration (Saad, Alg. 12.1 form) with exact interval."""
    n = b.size; flops = 0.0
    theta, dlt = (lmax + lmin) / 2, (lmax - lmin) / 2
    sigma = theta / dlt
    rho = 1 / sigma
    x = np.zeros(n); r = b.copy(); nb = np.linalg.norm(b)
    d = r / theta; flops += n
    for k in range(1, maxit + 1):
        x += d; r -= A @ d; flops += 2 * A.nnz + 2 * n
        if k % 10 == 0 or k < 10:
            nr = np.linalg.norm(r); flops += 2 * n
            if nr <= tol * nb:
                return k, flops
        rho_new = 1 / (2 * sigma - rho)
        d = rho_new * rho * d + (2 * rho_new / dlt) * r; flops += 3 * n
        rho = rho_new
    return maxit, flops


def wstat(H, b, tol=TOL, maxit=10000):
    A = H.A[0]; n = b.size; x = np.zeros(n); nb = np.linalg.norm(b)
    H.flops = 0.0
    for k in range(1, maxit + 1):
        x = H.cycle(0, b, x)
        r = b - A @ x; H.flops += 2 * A.nnz + n
        if np.linalg.norm(r) <= tol * nb:
            return k, H.flops
    return maxit, H.flops


Ls = [int(a) for a in sys.argv[1:]] or [32, 64, 128, 256]
summary = []
for mode in ('xi=100', 'critical delta=1/L^2'):
    print(f"\n##### regime: {mode} #####")
    for L in Ls:
        delta = 1e-4 if mode == 'xi=100' else 1.0 / L ** 2
        t0 = time.time()
        H = Hierarchy(L, delta, smoother='scaled')
        A = H.A[0]; n = A.shape[0]; mv = 2 * A.nnz
        b = np.random.default_rng(L).standard_normal(n)
        lmin, lmax = delta, delta + 4 * SQ2
        res = {}
        t = time.time(); res['CHEB-oracle'] = chebyshev(A, b, lmin, lmax) + (time.time() - t,)
        t = time.time(); res['CG'] = cg(A, b) + (time.time() - t,)
        t = time.time(); k, f = wstat(H, b); res['W-stat'] = (k, f, time.time() - t)
        H.flops = 0.0

        def prec(r):
            return H.apply(r)
        t = time.time(); k, f = cg(A, b, prec=prec); res['W-PCG'] = (k, f + H.flops, time.time() - t)
        rW = H.rho_W()
        gap = 2 * SQ2 - 2 * np.sqrt(1 + np.cos(2 * np.pi / L) ** 2)
        print(f"\nL={L}: delta={delta:.3e} (xi={delta**-0.5:.0f}), n={n}, levels={H.nlev}, rho_W={rW:.4f}, lambda_9 - lambda_8 = {gap:.5f}"
              f" = {gap/delta:.1f} delta, kappa(A) = {lmax/lmin:.0f}, kappa_eff above cluster = {lmax/(delta+gap):.0f}")
        ref = res['W-stat'][1]
        for kname, (k, f, tt) in res.items():
            print(f"   {kname:12s}: iters={k:6d}  work={f/mv:9.1f} fine matvecs  ratio to W-stat={f/ref:6.2f}  (python wall {tt:6.2f}s)")
        print(f"   oracle-Chebyshev / W-stat = {res['CHEB-oracle'][1]/ref:.2f}x ; CG / W-stat = {res['CG'][1]/ref:.2f}x ;"
              f" CG / W-PCG = {res['CG'][1]/res['W-PCG'][1]:.2f}x ; oracle-Chebyshev / CG = {res['CHEB-oracle'][1]/res['CG'][1]:.2f}x"
              f"  ({time.time()-t0:.1f}s)", flush=True)
        summary.append((mode, L, rW, res['CHEB-oracle'][0], res['CG'][0], res['W-stat'][0], res['W-PCG'][0],
                        res['CHEB-oracle'][1] / mv, res['CG'][1] / mv, res['W-stat'][1] / mv, res['W-PCG'][1] / mv))


def wcycle_work(L, nnz_fine, nnz_coarse=40, nnzP0=8, nnzPc=8, dh=4, nc=8):
    """Multiply-adds per W-cycle / per fine matvec (copy of t8_speedup_defs.wcycle_work, matvec-only model)."""
    Z = int(round(np.log2(L)))
    n = [dh * L * L] + [nc * (L >> z) ** 2 for z in range(1, Z)]
    nnzA = [n[0] * nnz_fine] + [nnz_coarse * n[z] for z in range(1, Z)]
    nnzP = [nnzP0 * n[0]] + [nnzPc * n[z] for z in range(1, Z - 1)]
    visit = [5 * nnzA[z] + 2 * nnzP[z] for z in range(Z - 1)]
    W = sum(2 ** z * visit[z] for z in range(Z - 1)) + 2 ** (Z - 1) * n[Z - 1] ** 2
    return W / nnzA[0]

print("\n##### summary: iterations (work in fine matvecs) #####")
print("  regime                 L    rho_W   Cheb-oracle        CG              W-stat          W-PCG")
for (mode, L, rW, i1, i2, i3, i4, w1, w2, w3, w4) in summary:
    print(f"  {mode:21s} {L:4d}  {rW:.4f}  {i1:6d} ({w1:7.0f})  {i2:5d} ({w2:6.0f})  {i3:5d} ({w3:6.0f})  {i4:4d} ({w4:5.0f})")
print("\n##### work ratios under three cost models (fine-matvec equivalents; vector op on n dofs = 1/nnz_fine matvec) #####")
print("  per iteration: Cheb 1 + 2.6/nnz, CG 1 + 6/nnz, W-stat W_W + 1 + 0.5/nnz, W-PCG W_W + 1 + 6/nnz")
print("  regime                 L  model      W_W   Cheb/W-stat  CG/W-stat  CG/W-PCG  Cheb/CG")
for (mode, L, rW, i1, i2, i3, i4, w1, w2, w3, w4) in summary:
    print(f"  {mode:21s} {L:4d}  canonical  {w3/i3:5.1f}  {w1/w3:10.2f}  {w2/w3:9.2f}  {w2/w4:8.2f}  {w1/w2:6.2f}")
    for name, nz in (("generic-U", 5), ("generic-S", 17)):
        WW = wcycle_work(L, nz)
        c1 = i1 * (1 + 2.6 / nz); c2 = i2 * (1 + 6 / nz); c3 = i3 * (WW + 1 + 0.5 / nz); c4 = i4 * (WW + 1 + 6 / nz)
        print(f"  {'':21s} {L:4d}  {name:9s} {WW:5.1f}  {c1/c3:10.2f}  {c2/c3:9.2f}  {c2/c4:8.2f}  {c1/c2:6.2f}")
