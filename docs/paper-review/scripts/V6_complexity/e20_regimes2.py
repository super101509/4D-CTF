import numpy as np
from scipy.integrate import solve_ivp
lam, gam, m = 4.0, 1.5, 1.0
def roots(h): return np.sort(np.roots([lam, 0, -lam, -h]).real)
def run(n, dir_edges, seed, kappa, c2, h, T=300.0):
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
    return sol.y[:n, -1] > s0
def margin(c2, h, D):
    sm, s0, sp = roots(h); s = np.linspace(sm, s0, 20001)
    return (c2*(sp + (D-1)*sm - D*s) - lam*(s**2-1)*s + h).min()
found = []
for h in [0.6, 1.0]:
    for c2 in [0.4, 0.8, 1.2, 1.6, 2.0]:
        mD2 = margin(c2, h, 2)
        if mD2 > 0:   # static condition holds for chain degree 2 -> skip (bidirectional by statics)
            continue
        for kappa in [1.0, 2.0, 4.0, 8.0]:
            P = run(13, [(i, i+1) for i in range(12)], 0, kappa, c2, h)
            N = run(3, [(0,1),(2,1)], 0, kappa, c2, h)
            tag = "DIRECTIONAL?" if (P[-1] and not N[2]) else ""
            print(f"h={h} c2={c2} margin(D=2)={mD2:+.3f} kappa={kappa}: POS chain12 excited={P.astype(int).tolist()}  NEG a={int(N[1])} t={int(N[2])} {tag}")
