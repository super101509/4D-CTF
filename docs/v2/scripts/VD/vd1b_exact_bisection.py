"""VD-1b: exact minimum balanced bisection of the MH-FatRG multiscale complex for small L by MILP (scipy/HiGHS).
Edge weight = channel width: horizontal edge at level z -> d_z = 2^z (d_0 = 1); vertical edge child(z) -> parent:
weight vf * d_z (vf = 1: child-side width; vf = 2: two-slot vertical link).
Balance: |A| = floor(V/2) (vertex count).  Compares with the straight dyadic cut.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
from vd1_counts_lib import build, straight_cut


def exact_min_bisection(G, time_limit=120):
    nodes = list(G.nodes)
    idx = {n: i for i, n in enumerate(nodes)}
    edges = list(G.edges(data=True))
    nV, nE = len(nodes), len(edges)
    # variables: x (nV, binary), y (nE, continuous in [0,1])
    c = np.concatenate([np.zeros(nV), np.array([d['weight'] for _, _, d in edges], float)])
    rows, cols, vals = [], [], []
    r = 0
    for k, (u, v, d) in enumerate(edges):
        # y_k - x_u + x_v >= 0 ; y_k + x_u - x_v >= 0
        rows += [r, r, r]; cols += [nV + k, idx[u], idx[v]]; vals += [1, -1, 1]; r += 1
        rows += [r, r, r]; cols += [nV + k, idx[u], idx[v]]; vals += [1, 1, -1]; r += 1
    A1 = sp.csr_matrix((vals, (rows, cols)), shape=(r, nV + nE))
    cons = [LinearConstraint(A1, lb=0, ub=np.inf)]
    bal = np.concatenate([np.ones(nV), np.zeros(nE)])
    half = nV // 2
    cons.append(LinearConstraint(bal[None, :], lb=half, ub=half))
    lb = np.zeros(nV + nE); ub = np.ones(nV + nE)
    # symmetry breaking: apex on side 0
    apex = max(nodes, key=lambda n: n[2])
    ub[idx[apex]] = 0
    integrality = np.concatenate([np.ones(nV), np.zeros(nE)])
    t0 = time.time()
    res = milp(c, constraints=cons, bounds=Bounds(lb, ub), integrality=integrality,
               options={'time_limit': time_limit, 'disp': False, 'mip_rel_gap': 0.0})
    return res, time.time() - t0


for L in [4, 8, 16]:
    for periodic in [False, True]:
        for vf in [1, 2]:
            G, p = build(L, periodic=periodic, d0=1, vert_factor=vf)
            A, cw = straight_cut(G, L)
            res, dt = exact_min_bisection(G, time_limit=150 if L == 16 else 60)
            status = res.message if res is not None else 'none'
            lbd = getattr(res, 'mip_dual_bound', None)
            print(f"L={L:2d} periodic={periodic!s:5} vf={vf}: straight cut={cw:4d}  MILP opt={res.fun if res.x is not None else None}"
                  f"  dual bound={lbd}  ({dt:.1f}s; {status})  L*log2L={L * p}")
