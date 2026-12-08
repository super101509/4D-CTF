"""VD-2: v2.0 rule D.4 (MGG shortcuts) on the shared 8x8 scrambled pi-flux SO(4) operator.

Part A (baseline, reproducible): A = K0 + (mu - lambda_1) I, mu = 0.01 (v1.1 Table-4 operator, scripts/V5 pf.py).
  cond(A), coarse nonzero blocks of the 2-slot (n_c = 8 per 2x2 block) Galerkin operator, exact two-grid rate
  (2 pre + 2 post Richardson, omega = 0.14; A-norm of the error operator, as in d14_twogrid.py).
Part B (reconstruction attempt of the MGG numbers; setup NOT given in the outline): add n_sc = 24 shortcut edges
  between uniformly random non-adjacent site pairs, each carrying a Haar SO(4) transport (or identity), weight w.
  Fine operator: A_mgg = A + K_sc (reading 'keep'), or re-shifted so lambda_min = mu (reading 'reshift').
  Prolongator P_0^MGG: 2-slot block-QR of the 8 lowest eigenvectors of A_mgg ("re-trained", converged).
  Reported: cond, nonzero coarse blocks, exact Galerkin two-grid rate, 5-point truncation (relative Frobenius
  error of the coarse operator + resulting two-grid spectral radius), and 'hardware coarse grid ignoring the
  shortcuts' (A_c = P^T A P, with P = P_0^MGG or the pure-2D 2-slot P) -> spectral radius of the error operator.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from pf_copy import build_K0, random_gauge, blocks, adaptive_P, idx, MU, OMEGA

np.set_printoptions(precision=4, suppress=True)
L, dh = 8, 4
n = L * L * dh
nb = (L // 2) ** 2


def block_of_site(s):
    x, y = divmod(s, L)
    return (x // 2) * (L // 2) + (y // 2)


def coarse_nnz_blocks(Ac, nc):
    cnt = 0
    for I in range(nb):
        for J in range(nb):
            if np.abs(Ac[I * nc:(I + 1) * nc, J * nc:(J + 1) * nc]).max() > 1e-10:
                cnt += 1
    return cnt


def five_point_mask(nc):
    M = np.zeros((nb * nc, nb * nc), bool)
    Lc = L // 2
    for X in range(Lc):
        for Y in range(Lc):
            I = X * Lc + Y
            for dx, dy in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]:
                J = ((X + dx) % Lc) * Lc + (Y + dy) % Lc
                M[I * nc:(I + 1) * nc, J * nc:(J + 1) * nc] = True
    return M


def two_grid(A, P, Ac=None):
    """returns (A-norm of the 2+2 two-grid error operator, spectral radius of it)"""
    w, V = np.linalg.eigh(A)
    Ah = (V * np.sqrt(np.maximum(w, 0))) @ V.T
    Ahi = (V / np.sqrt(np.maximum(w, 1e-300))) @ V.T
    S = np.eye(n) - OMEGA * A
    S2 = S @ S
    if Ac is None:
        Ac = P.T @ A @ P
    E = S2 @ (np.eye(n) - P @ np.linalg.solve(Ac, P.T @ A)) @ S2
    EA = Ah @ E @ Ahi
    normA = np.linalg.norm(EA, 2)
    rad = np.max(np.abs(np.linalg.eigvals(E)))
    return normA, rad


def ground_P(A, k=8):
    w, V = np.linalg.eigh(A)
    return adaptive_P(L, V[:, :k], dh).toarray(), w


# ---------------- Part A: baseline ----------------
g = random_gauge(L, dh, seed=1)
K, U = build_K0(L, dh, g)
K = K.toarray()
wK = np.linalg.eigvalsh(K)
lam1 = wK[0]
A = K + (MU - lam1) * np.eye(n)
wA = np.linalg.eigvalsh(A)
print("Part A (8x8 scrambled pi-flux SO(4), mu=0.01)")
print(f"  lambda_min(A)={wA[0]:.6f}  lambda_max(A)={wA[-1]:.6f}  cond={wA[-1] / wA[0]:.4f}  "
      f"closed form (4 sqrt2 + mu)/mu = {(4 * np.sqrt(2) + MU) / MU:.4f}")
P2, _ = ground_P(A, 8)
Ac = P2.T @ A @ P2
print(f"  2-slot Galerkin coarse operator: nonzero 8x8 blocks = {coarse_nnz_blocks(Ac, 8)}/{nb * nb}")
nA, rA = two_grid(A, P2)
print(f"  exact two-grid (2+2 Richardson 0.14): A-norm rate = {nA:.4f}, spectral radius = {rA:.4f}")
print(f"  bare 4-sweep rate (1-0.14*mu)^4 = {(1 - OMEGA * MU) ** 4:.5f}")

# ---------------- Part B: MGG reconstruction attempts ----------------
adj = set()
for s in range(L * L):
    x, y = divmod(s, L)
    for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        adj.add((s, idx(x + dx, y + dy, L)))


def add_shortcuts(A0, nsc, rng, transport='haar', weight=1.0):
    Ks = np.zeros_like(A0)
    pairs = set()
    while len(pairs) < nsc:
        a, b = rng.choice(L * L, 2, replace=False)
        if (a, b) in adj or (min(a, b), max(a, b)) in pairs:
            continue
        pairs.add((min(a, b), max(a, b)))
    for a, b in pairs:
        Ug = special_ortho_group.rvs(dh, random_state=rng) if transport == 'haar' else g[a] @ g[b].T
        ia, ib = slice(a * dh, a * dh + dh), slice(b * dh, b * dh + dh)
        Ks[ia, ia] += weight * np.eye(dh); Ks[ib, ib] += weight * np.eye(dh)
        Ks[ia, ib] -= weight * Ug; Ks[ib, ia] -= weight * Ug.T
    new_pairs = {(min(block_of_site(a), block_of_site(b)), max(block_of_site(a), block_of_site(b)))
                 for a, b in pairs}
    return Ks, pairs, new_pairs


mask5 = five_point_mask(8)
print("\nPart B: 24 random shortcuts (target numbers: cond 39.09, nnz 112/256, rho_2G 0.7353, "
      "5-pt trunc 18.32% / rho 0.7377, ignore-shortcuts rho 2.629)")
for transport in ['haar', 'pure-gauge']:
    for reading in ['keep', 'reshift']:
        rows = []
        for seed in range(12):
            rng = np.random.default_rng(1000 + seed)
            Ks, pairs, bp = add_shortcuts(A, 24, rng, transport=transport)
            Am = A + Ks
            if reading == 'reshift':
                Am = Am + (MU - np.linalg.eigvalsh(Am)[0]) * np.eye(n)
            wm = np.linalg.eigvalsh(Am)
            cond = wm[-1] / wm[0]
            Pm, _ = ground_P(Am, 8)
            Acm = Pm.T @ Am @ Pm
            nnz = coarse_nnz_blocks(Acm, 8)
            nG, rG = two_grid(Am, Pm)
            Ac5 = np.where(mask5, Acm, 0.0)
            err5 = np.linalg.norm(Acm - Ac5) / np.linalg.norm(Acm)
            try:
                n5, r5 = two_grid(Am, Pm, Ac5)
            except np.linalg.LinAlgError:
                n5, r5 = np.nan, np.nan
            Ahw = Pm.T @ A @ Pm          # coarse operator built from the 2D operator (shortcuts ignored), P re-trained
            nh, rh = two_grid(Am, Pm, Ahw)
            nh2, rh2 = two_grid(Am, P2, P2.T @ A @ P2)  # fully 2D coarse space and operator
            rows.append((cond, nnz, nG, err5, r5, rh, rh2, wm[0], wm[-1]))
        R = np.array(rows)
        print(f"\n transport={transport:10s} reading={reading:7s}  (12 seeds; min / median / max)")
        names = ['cond', 'nnz blocks', 'rho_2G (A-norm)', '5pt rel err', 'rho(5pt trunc)', 'rho(ignore sc, P_mgg)',
                 'rho(ignore sc, P_2D)', 'lam_min', 'lam_max']
        for k, nm in enumerate(names):
            print(f"   {nm:24s} {np.min(R[:, k]):9.4f} {np.median(R[:, k]):9.4f} {np.max(R[:, k]):9.4f}")
