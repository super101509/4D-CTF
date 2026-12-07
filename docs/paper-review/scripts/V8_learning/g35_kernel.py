import os
"""G35: nullity of Hess E(x*) (mu_U = 0) vs paper formula (6.5)
   dim ker = V d(d-1)/2 - (d-1)(d-2)/2,
on complexes with/without non-trivial H^1 and with/without beta>0 plaquettes."""
import numpy as np
import sys
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, chain, ring, grid_torus, grid_open, pyramid, betti1


def nullity(V, edges, plaq, d, beta_val=1.0, w=None):
    beta = np.full(len(plaq), beta_val) if len(plaq) else None
    H, _ = build_hessian(V, edges, plaq, d, lam=1.0, alpha=0.0, c2=1.0, w=w, beta=beta, mu=0.0)
    ev = np.linalg.eigvalsh(H)
    return int(np.sum(np.abs(ev) < 1e-8 * max(1, np.abs(ev).max())))


def formula(V, d):
    return V * comb(d, 2) - comb(d - 1, 2)


rows = []
for d in (3, 4):
    # 1) chain (tree), no plaquettes
    V = 6; E = chain(V)
    rows.append((f'chain V={V} (tree), no plaquettes', d, V, len(E), 0, 0, nullity(V, E, [], d), formula(V, d)))
    # 2) filled triangle
    V = 3; E = ring(3); P = [[(0, 1), (1, 1), (2, 1)]]
    rows.append(('triangle, filled plaquette beta>0', d, V, len(E), len(P), betti1(V, E, P), nullity(V, E, P, d), formula(V, d)))
    # 3) unfilled 4-ring
    V = 4; E = ring(4)
    rows.append(('4-ring, NO plaquette (b1=1)', d, V, len(E), 0, betti1(V, E, []), nullity(V, E, [], d), formula(V, d)))
    # 4) filled 4-ring
    P = [[(0, 1), (1, 1), (2, 1), (3, 1)]]
    rows.append(('4-ring, filled plaquette', d, V, len(E), 1, betti1(V, E, P), nullity(V, E, P, d), formula(V, d)))
    # 5) open 3x3 grid, all squares filled
    V, E, P = grid_open(3, 3)
    rows.append(('open 3x3 grid, squares filled', d, V, len(E), len(P), betti1(V, E, P), nullity(V, E, P, d), formula(V, d)))
    # 6) open 3x3 grid, beta = 0 (no YM) -> cycle rank |E|-V+1
    rows.append(('open 3x3 grid, beta=0 (no YM)', d, V, len(E), 0, len(E) - V + 1, nullity(V, E, [], d), formula(V, d)))
    # 7) periodic 3x3 torus, all squares filled (b1 = 2)
    V, E, P = grid_torus(3)
    rows.append(('periodic 3x3 torus, squares filled', d, V, len(E), len(P), betti1(V, E, P), nullity(V, E, P, d), formula(V, d)))
    # 8) pyramid complex of Def. 3.1, X0=Y0=4
    V, E, et, el, P, pt, pl, layer, Z = pyramid(4, 4)
    rows.append((f'pyramid Def3.1 X0=Y0=4 (Z={Z})', d, V, len(E), len(P), betti1(V, E, P), nullity(V, E, P, d), formula(V, d)))

print(f"{'complex':40s} d  V  |E| |P| b1  nullity  (6.5)  excess  b1*C(d-1,2)  |E|*C(d-1,2)")
for (name, d, V, nE, nP, b1, nul, f) in rows:
    print(f"{name:40s} {d}  {V:2d} {nE:3d} {nP:3d} {b1:2d}  {nul:6d}  {f:5d}  {nul - f:5d}   {b1 * comb(d - 1, 2):5d}       {nE * comb(d - 1, 2):5d}")

# b1 of larger pyramids (simple connectivity check at H^1 level)
for L in (2, 3, 4, 5, 6, 8, 12, 16):
    V, E, et, el, P, pt, pl, layer, Z = pyramid(L, L)
    print(f'pyramid L={L:2d}: V={V}, |E|={len(E)}, |P|={len(P)}, b1 = {betti1(V, E, P)}')
for (X0, Y0) in ((5, 3), (7, 4), (6, 9)):
    V, E, et, el, P, pt, pl, layer, Z = pyramid(X0, Y0)
    print(f'pyramid {X0}x{Y0}: V={V}, |E|={len(E)}, |P|={len(P)}, b1 = {betti1(V, E, P)}')
