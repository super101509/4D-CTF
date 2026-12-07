import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""D14: finite-cycle average contraction (||e_n||/||e_0||)^(1/n) for static two-grid on pi-flux,
random initial error; compare with asymptotic rho (=rho_bare) and with Table 4's rho_Stat values
(uniform: 0.989, 0.976, 0.965, 0.949 at L=8,16,32,64; scrambled: 0.993, 0.969, 0.955, 0.951).
Also power-iteration estimate of asymptotic rho at L=32, 64 (sparse)."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from pf import *

rho_bare = (1 - OMEGA * MU) ** 4


def setup(L, scramble, which='static', seed=3):
    dh = 4
    g = random_gauge(L, dh, seed=seed) if scramble else None
    K, U = build_K0(L, dh, g)
    n = K.shape[0]
    A = (K + (MU - LAM1) * sp.identity(n)).tocsr()
    if which == 'static':
        P = static_P(L, U, dh, covariant=True)
    elif which == 'static_naive':
        P = static_P(L, U, dh, covariant=False)
    else:
        raise ValueError
    Ac = (P.T @ A @ P).tocsc()
    lu = spla.splu(Ac)

    def sm(e):
        return e - OMEGA * (A @ e)

    def E(e):
        e = sm(sm(e))
        e = e - P @ lu.solve(P.T @ (A @ e))
        return sm(sm(e))
    return A, E, n


def anorm(A, e):
    return np.sqrt(e @ (A @ e))


rng = np.random.default_rng(7)
print("rho_bare=", rho_bare)
for scramble in [False, True]:
    for L in [8, 16, 32, 64]:
        A, E, n = setup(L, scramble)
        out = {}
        for trial in range(3):
            e0 = rng.standard_normal(n)
            e = e0.copy()
            r0 = A @ e0
            hist2, histA, histr = [], [], []
            for k in range(1, 301):
                e = E(e)
                if k in (1, 2, 3, 5, 10, 30, 100, 300):
                    out.setdefault(('2', k), []).append((np.linalg.norm(e) / np.linalg.norm(e0)) ** (1 / k))
                    out.setdefault(('A', k), []).append((anorm(A, e) / anorm(A, e0)) ** (1 / k))
                    out.setdefault(('r', k), []).append((np.linalg.norm(A @ e) / np.linalg.norm(r0)) ** (1 / k))
            # last-step ratio (power-iteration-like) after 300 cycles
            e1 = E(e)
            out.setdefault(('last', 300), []).append(anorm(A, e1) / anorm(A, e))
        s = f"scr={int(scramble)} L={L:3d}: "
        for key in [('r', 1), ('r', 3), ('r', 10), ('r', 30), ('r', 100), ('2', 10), ('2', 30), ('A', 10), ('A', 30), ('A', 100), ('last', 300)]:
            s += f"{key[0]}{key[1]}={np.mean(out[key]):.3f} "
        print(s, flush=True)
