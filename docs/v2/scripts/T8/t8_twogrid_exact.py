"""Chapter 8, Lemma 8.4 / Theorem 8.5 / Corollary 8.6 / Proposition 8.7: exact two-grid factor of the ideal 2-slot AG-MG on uniform pi-flux.

Checks
 (1) closed form  rho_TG(L) = max_{t in T_L} R(t)  against dense / sparse eigen-computations
     (scalar Landau gauge with canonical P; d_h = 4 uniform and SO(4)-scrambled with block-QR P built from random
     combinations of the exact 8-dim ground space, as in the review script d14_twogrid.py);
 (2) block-symbol facts: T(theta)^2 = s^2 I, principal angle psi = phi/2 between coarse space and low band;
 (3) exact Galerkin coarse operator  P^T A P = (delta + Delta_{L/2}/(2 sqrt 2)) (x) I_2   (flat, slot-decoupled);
     for scrambled d_h = 4 with random block-QR basis: same spectrum with multiplicity 8;
 (4) delta-uniform bounds: rho_inf(delta) <= (rho_bare + (1-omega*lam_max)^4)/2 and the XZ / weak-approximation bound;
 (5) weak approximation constant  sup ||(I-PP^T)e||^2 / <Ae,e>  <= 1/(2 sqrt 2).
Run: OMP_NUM_THREADS=1 python3 -I t8_twogrid_exact.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla
from t8_common import *

OMEGA, NU, DELTA = 0.14, 2, 0.01
rho_bare = (1 - OMEGA * DELTA) ** (2 * NU)
np.set_printoptions(precision=6, suppress=True)
rng = np.random.default_rng(2026)


def twogrid_dense(A, P, omega=OMEGA, nu=NU):
    """Exact A-norm of E = S^nu (I - P Ac^{-1} P^T A) S^nu via the generalized symmetric eigenproblem B x = lam A x."""
    A = A.toarray() if sp.issparse(A) else A
    P = P.toarray() if sp.issparse(P) else P
    n = A.shape[0]
    S = np.linalg.matrix_power(np.eye(n) - omega * A, nu)
    AP = A @ P
    Bm = S @ (A - AP @ np.linalg.solve(P.T @ AP, AP.T)) @ S
    Bm = (Bm + Bm.T) / 2
    ev = sla.eigh(Bm, A, eigvals_only=True)
    return ev.max(), ev.min()


def twogrid_sparse(A, P, omega=OMEGA, nu=NU):
    """Largest generalized eigenvalue of (B, A) with B = S^nu (A - A P Ac^{-1} P^T A) S^nu (Lanczos)."""
    A = A.tocsc(); n = A.shape[0]
    Ac = (P.T @ A @ P).tocsc()
    luc = spla.splu(Ac)
    luA = spla.splu(A)

    def Sapply(x):
        for _ in range(nu):
            x = x - omega * (A @ x)
        return x

    def Bmv(x):
        y = Sapply(x)
        Ay = A @ y
        y2 = Ay - A @ (P @ luc.solve(P.T @ Ay))
        return Sapply(y2)

    Bop = spla.LinearOperator((n, n), matvec=Bmv, dtype=float)
    Minv = spla.LinearOperator((n, n), matvec=luA.solve, dtype=float)
    w = spla.eigsh(Bop, k=1, M=A, Minv=Minv, which='LA', tol=1e-11, return_eigenvectors=False)
    return w.max()


def ground_space(A, k):
    w, V = spla.eigsh(A.tocsc(), k=k, sigma=0.0, which='LM')
    o = np.argsort(w)
    return w[o], V[:, o]


print("=== (2) block symbol facts at random block momenta ===")
for _ in range(3):
    th = rng.uniform(-np.pi, np.pi, 2)
    al, be = 1 + np.exp(-1j * th[0]), 1 + np.exp(-1j * th[1])
    T = np.array([[0, al, be, 0], [np.conj(al), 0, 0, -be], [np.conj(be), 0, 0, al], [0, -np.conj(be), np.conj(al), 0]])
    s = 2 * np.sqrt(np.cos(th[0] / 2) ** 2 + np.cos(th[1] / 2) ** 2)
    t = s / (2 * SQ2)
    Pl = (np.eye(4) + T / s) / 2                      # low-band projector of A = (2sqrt2+delta) I - T
    C = np.stack([P1, P2], 1)
    cosang = np.linalg.svd(Pl @ C, compute_uv=False)  # cosines of principal angles between coarse space and low band
    Ahat = (2 * SQ2 + DELTA) * np.eye(4) - T
    Acoarse = C.T @ Ahat @ C
    print(f" theta={np.round(th,3)}: ||T^2 - s^2 I||={np.abs(T@T - s*s*np.eye(4)).max():.1e}, "
          f"cos(psi)={np.round(cosang,6)} vs cos(phi/2)=sqrt((1+t)/2)={np.sqrt((1+t)/2):.6f}, "
          f"coarse symbol eig={np.round(np.linalg.eigvalsh(Acoarse),6)} vs delta+2sqrt2(1-t^2)={DELTA+2*SQ2*(1-t*t):.6f}")

print("\n=== (1) closed form vs dense eigen-computation (delta=0.01, omega=0.14, 2+2 sweeps) ===")
for L in [8, 12, 16]:
    rf, tf = rho_TG_formula(L, DELTA)
    A = A_scalar(L, DELTA)
    r_sc, _ = twogrid_dense(A, P_canonical(L))
    out = f"L={L:3d}: formula {rf:.10f} (t*={tf:.6f}) | scalar canonical P {r_sc:.10f}"
    for scr in [False, True]:
        dh = 4
        A4 = kron_I(A, dh)
        if scr:
            G = blockdiag_gauge(L, dh, rng)
            A4 = (G @ A4 @ G.T).tocsr()
        w, V = ground_space(A4, 9)
        Gs = V[:, :8]
        X = Gs @ rng.standard_normal((8, 8))
        Pq = blockqr_P(X, block_sites(L), dh)
        r4, _ = twogrid_dense(A4, Pq)
        out += f" | d_h=4 {'scrambled' if scr else 'uniform  '} block-QR {r4:.10f} (lam1..8 spread {w[7]-w[0]:.1e}, lam9-lam8={w[8]-w[7]:.6f})"
    print(out, flush=True)

print("\n=== (1b) closed form vs sparse Lanczos (scalar canonical P) ===")
for L in [32, 64, 128]:
    rf, tf = rho_TG_formula(L, DELTA)
    A = A_scalar(L, DELTA)
    rs = twogrid_sparse(A, P_canonical(L))
    print(f"L={L:4d}: formula {rf:.10f} (t*={tf:.6f}) | sparse Lanczos {rs:.10f} | diff {abs(rf-rs):.1e}", flush=True)
L = 32
A4 = kron_I(A_scalar(L, DELTA), 4)
G = blockdiag_gauge(L, 4, rng)
A4 = (G @ A4 @ G.T).tocsr()
w, V = ground_space(A4, 8)
Pq = blockqr_P(V @ rng.standard_normal((8, 8)), block_sites(L), 4)
print(f"L=32 d_h=4 scrambled block-QR (sparse Lanczos): {twogrid_sparse(A4, Pq):.10f}  formula {rho_TG_formula(32, DELTA)[0]:.10f}")
for L in [256, 512, 1024]:
    rf, tf = rho_TG_formula(L, DELTA)
    print(f"L={L:4d}: formula {rf:.10f} (t*={tf:.6f})")
ri, ti = rho_inf_formula(DELTA)
print(f"L=inf : rho_inf(0.01) = {ri:.10f} at t*={ti:.6f}")

print("\n=== (3) exact Galerkin coarse operator ===")
for L in [8, 16, 32]:
    A = A_scalar(L, DELTA)
    P = P_canonical(L)
    Ac = (P.T @ A @ P).toarray()
    target = kron_I(DELTA * sp.identity((L // 2) ** 2) + flat_laplacian(L // 2) / (2 * SQ2), 2).toarray()
    print(f"L={L:3d}: max|P^T A P - (delta + Delta_(L/2)/(2sqrt2)) (x) I_2| = {np.abs(Ac - target).max():.2e}")
for L in [8, 16]:
    A4 = kron_I(A_scalar(L, DELTA), 4)
    G = blockdiag_gauge(L, 4, rng)
    A4 = (G @ A4 @ G.T).tocsr()
    w, V = ground_space(A4, 8)
    Pq = blockqr_P(V @ rng.standard_normal((8, 8)), block_sites(L), 4)
    ev = np.sort(np.linalg.eigvalsh((Pq.T @ A4 @ Pq).toarray()))
    evf = np.sort(np.repeat(DELTA + np.linalg.eigvalsh(flat_laplacian(L // 2).toarray()) / (2 * SQ2), 8))
    print(f"L={L:3d} scrambled d_h=4: max|spec(A_1) - spec((delta + Delta/(2sqrt2)) (x) I_8)| = {np.abs(ev-evf).max():.2e}, "
          f"nnz/row of A_1 = {(Pq.T @ A4 @ Pq).nnz / Pq.shape[1]:.1f}")

print("\n=== (4) delta-uniform bounds (omega=0.14, nu=2) ===")
print(" delta     rho_bare     rho_inf(delta)  t*        bound (rho_bare+(1-w lam_max)^4)/2   XZ-bound 1-2sqrt2(1-(1-w lam_max)^4)/lam_max")
for d in [1.0, 0.1, 0.01, 1e-3, 1e-4, 1e-6, 1e-9]:
    lam_max = d + 4 * SQ2
    ri, ti = rho_inf_formula(d)
    b1 = ((1 - OMEGA * d) ** 4 + (1 - OMEGA * lam_max) ** 4) / 2
    b2 = 1 - 2 * SQ2 * (1 - (1 - OMEGA * lam_max) ** 4) / lam_max
    print(f" {d:8.1e}  {(1-OMEGA*d)**4:.8f}  {ri:.8f}     {ti:.6f}  {b1:.8f}                          {b2:.8f}")
print(f" delta->0+ limit (formula needs delta>0): (1+(1-4sqrt2 omega)^4)/2 = {(1 + (1 - 4*SQ2*OMEGA)**4)/2:.8f}")
# critical scaling delta = c/L^2: exact finite-L values
print(" critical scaling delta = 1/L^2:")
for L in [8, 16, 32, 64, 128, 256, 512, 1024]:
    d = 1.0 / L ** 2
    rf, tf = rho_TG_formula(L, d)
    print(f"   L={L:5d} delta={d:.3e}: rho_TG={rf:.8f}  rho_bare={(1-OMEGA*d)**4:.8f}  kappa_cyc=ln rho_TG/ln rho_bare={np.log(rf)/np.log((1-OMEGA*d)**4):10.1f}")
# other smoother parameters
print(" other (omega, nu):")
for (om, nu) in [(0.10, 1), (0.14, 1), (0.14, 2), (0.17, 2), (0.20, 2), (0.30, 1)]:
    lam_max = DELTA + 4 * SQ2
    ri, ti = rho_inf_formula(DELTA, om, nu)
    r0, _ = rho_inf_formula(1e-9, om, nu)
    print(f"   omega={om:.2f} nu={nu}: rho_inf(0.01)={ri:.6f}, rho_inf(1e-9)={r0:.6f}, omega*lam_max={om*lam_max:.3f}")

print("\n=== (5) weak approximation constant sup ||(I-PP^T)e||^2/<Ae,e> (scalar, canonical P) ===")
for L in [8, 16]:
    for d in [0.01, 1e-8]:
        A = A_scalar(L, d).toarray()
        P = P_canonical(L).toarray()
        Q = np.eye(L * L) - P @ P.T
        ev = sla.eigh(Q, A, eigvals_only=True)
        print(f" L={L:3d} delta={d:.0e}: C_wap = {ev.max():.8f}   (bound 1/(2sqrt2) = {1/(2*SQ2):.8f})")
