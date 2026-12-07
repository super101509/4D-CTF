import os
import numpy as np, sys, io, contextlib
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    from e20_regimes2 import margin, roots
lam, gam, m = 4.0, 1.5, 1.0
def run_full(n, dir_edges, seed, kappa, c2, h, T):
    sm, s0, sp = roots(h)
    W = np.zeros((n, n)); K = np.zeros((n, n))
    for (u, v) in dir_edges:
        W[u, v] = W[v, u] = 1.0; K[v, u] += kappa; K[u, v] -= kappa
    deg = W.sum(1)
    def f(t, y):
        s, v = y[:n], y[n:]
        a = (c2*(W @ s - deg*s) - lam*(s**2-1)*s + h - gam*v + K @ v)/m
        a[seed] = 0.0
        return np.concatenate([v, a])
    s_init = np.full(n, sm); s_init[seed] = sp
    sol = solve_ivp(f, (0, T), np.concatenate([s_init, np.zeros(n)]), method="DOP853", rtol=1e-9, atol=1e-11)
    return sol.y[:n, -1], np.abs(sol.y[n:, -1]).max(), s0
for (h, c2) in [(0.4, 0.95), (0.4, 1.05), (0.4, 1.15)]:
    print(f"h={h} c2={c2}: (5.2) margin with Delta_max=4: {margin(c2,h,4):+.3f}; D=3: {margin(c2,h,3):+.3f}; D=2: {margin(c2,h,2):+.3f}; s-,s0,s+={np.round(roots(h),3)}")
    for kappa in [0.0, 1.0, 2.0]:
        for L in [12, 40]:
            POS = [(i, i+1) for i in range(L)]
            NEG = [(0,1),(1,2)] + [(k+1, k) for k in range(2, L)]
            sP, vP, s0 = run_full(L+1, POS, 0, kappa, c2, h, 2000.0)
            sN, vN, _ = run_full(L+1, NEG, 0, kappa, c2, h, 2000.0)
            print(f"   kappa={kappa} L={L}: POS #excited={int((sP>s0).sum())}/{L+1}  NEG #excited={int((sN>s0).sum())}/{L+1} (s_2={sN[2]:+.3f}, s_3={sN[3]:+.3f})  max|v| at T: {vP:.1e},{vN:.1e}")
