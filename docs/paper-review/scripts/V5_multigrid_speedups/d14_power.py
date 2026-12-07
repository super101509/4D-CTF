import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d14_finite_cycles import setup, anorm
rng = np.random.default_rng(11)
for scramble in [False, True]:
    for L in [8, 16, 32, 64]:
        A, E, n = setup(L, scramble)
        res = {}
        for t in range(4):
            e = rng.standard_normal(n)
            for k in range(1, 201):
                e_new = E(e)
                if k in (10, 20, 30, 50, 100, 200):
                    res.setdefault(('A', k), []).append(anorm(A, e_new) / anorm(A, e))
                    res.setdefault(('2', k), []).append(np.linalg.norm(e_new) / np.linalg.norm(e))
                    res.setdefault(('r', k), []).append(np.linalg.norm(A @ e_new) / np.linalg.norm(A @ e))
                e = e_new / np.linalg.norm(e_new)
        print(f"scr={int(scramble)} L={L:3d} " + " ".join(f"{a}{k}={np.mean(res[(a,k)]):.3f}" for a in 'A2r' for k in (10, 20, 30, 50, 100, 200)), flush=True)
