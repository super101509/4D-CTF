import os
"""Try to reproduce the reader's chain numbers (0.133 at V=2 -> 0.0004 at V=64)."""
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, chain
mu, cU = 2.4, 1.1
best = []
for c2 in (0.25, 0.5, 1.0, 2.0):
    for lam, alpha in ((1.0, 0.0), (1.0, 0.5), (2.0, 1.0), (1.0, 0.75)):
        for pin in ('hard', 0.1, 0.25, 0.5, 1.0):
            vals = []
            for V in (2, 64):
                if pin == 'hard':
                    H, _ = build_hessian(V, chain(V), [], 3, lam=lam, alpha=alpha, c2=c2, mu=mu, cU=cU, pins_hard=[0])
                else:
                    H, _ = build_hessian(V, chain(V), [], 3, lam=lam, alpha=alpha, c2=c2, mu=mu, cU=cU, pins_soft=[0], kappa=pin)
                vals.append(np.linalg.eigvalsh(H)[0])
            best.append((abs(vals[0] - 0.133) + abs(vals[1] - 0.0004) * 100, c2, lam, alpha, pin, vals))
best.sort(key=lambda t: t[0])
for b in best[:6]:
    print(f'c2={b[1]}, lam={b[2]}, alpha={b[3]} (r0={np.sqrt(1-b[3]/b[2]):.3f}), pin={b[4]}: lam_min(V=2)={b[5][0]:.4f}, lam_min(V=64)={b[5][1]:.2e}, ratio exponent={np.log(b[5][1]/b[5][0])/np.log(32):.2f}')
