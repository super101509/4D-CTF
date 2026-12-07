import os
import numpy as np, itertools
from scipy.optimize import minimize
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_F29_wh.py')).read().split("lam, r0, c2w, wc = 20.0")[0])
def solve(prm, wh, fA, fB):
    lam, r0, c2w, wc = prm; rb = rbound(lam, r0)
    z0 = np.concatenate([rb*np.sign(fA), [0.5, 0.0], rb*np.sign(fB), [0.5, 0.0]])
    res = minimize(EG, z0, args=(lam, r0, c2w, wc, wh, fA, fB), jac=True, method='L-BFGS-B', options={'gtol': 1e-13, 'ftol': 1e-16, 'maxiter': 50000})
    z = res.x; gn = np.linalg.norm(EG(z, lam, r0, c2w, wc, wh, fA, fB)[1])
    ch = np.concatenate([z[:4], z[6:10]]); return np.max(np.abs(ch))/rb, gn
lo = np.log([0.1, 0.3, 0.1, 0.1]); hi = np.log([50, 3, 50, 200])
rng = np.random.default_rng(8)
for wh in [0.05, 0.2]:
    best = (0, None)
    for sA in itertools.product([1., -1.], repeat=4):
        if sA[0] != 1: continue
        for sB in [(-1., 1., 1., -1.), (1., -1., -1., 1.), (1., 1., 1., 1.), (-1., -1., 1., 1.)]:
            fA = np.array(sA); fB = np.array(sB)
            def obj(p):
                ratio, gn = solve(np.exp(np.clip(p, lo, hi)), wh, fA, fB)
                return -ratio if gn < 1e-6 else 0.0
            for k in range(2):
                r = minimize(obj, rng.uniform(lo, hi), method='Nelder-Mead', options={'maxiter': 150})
                if -r.fun > best[0]: best = (-r.fun, (np.exp(np.clip(r.x, lo, hi)), sA, sB))
    print(f"wh={wh}: best max|phi|/r_bound = {best[0]:.4f} with params {np.round(best[1][0],3)}, fA={best[1][1]}, fB={best[1][2]}")
