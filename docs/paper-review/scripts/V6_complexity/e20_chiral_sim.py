# E20: does skew-symmetric chiral gyroscopic flux make the Theorem 5.6 bistable wavefront directional?
# 1D active-axis model of Thm 5.6 + chiral coupling of Prop 5.3(ii):
#   m s_i'' = c^2 sum_j w_ij (s_j - s_i) - lam (s_i^2-1) s_i + h - gamma s_i' + sum_j kappa_ij s_j'
# directed edge u->v :  kappa_vu = +kappa, kappa_uv = -kappa   (paper: kappa_vu = -kappa_uv > 0)
import numpy as np
from scipy.integrate import solve_ivp
lam, h, c2, gam, m = 4.0, 1.42, 3.0, 1.5, 1.0
sm, s0, sp = np.sort(np.roots([lam, 0, -lam, -h]).real)

def run(n, dir_edges, seed, kappa, c2=c2, T=200.0, clamp=True):
    W = np.zeros((n, n)); K = np.zeros((n, n))
    for (u, v) in dir_edges:
        W[u, v] = W[v, u] = 1.0
        K[v, u] += kappa; K[u, v] -= kappa
    assert np.allclose(K, -K.T)
    deg = W.sum(1)
    def f(t, y):
        s, v = y[:n], y[n:]
        F = c2*(W @ s - deg*s) - lam*(s**2-1)*s + h - gam*v + K @ v
        a = F/m
        if clamp:
            a[seed] = 0.0
        return np.concatenate([v, a])
    s_init = np.full(n, sm); s_init[seed] = sp
    y0 = np.concatenate([s_init, np.zeros(n)])
    sol = solve_ivp(f, (0, T), y0, method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    S = sol.y[:n]
    first_cross = [ (sol.t[np.argmax(S[i] > s0)] if (S[i] > s0).any() else None) for i in range(n)]
    return sol.y[:n, -1], first_cross, sol

names = {0: "s", 1: "a", 2: "t"}
print(f"s-={sm:.4f} s0={s0:.4f} s+={sp:.4f}")
print("Graph NEG: s->a, t->a  (t NOT directed-reachable from s; undirected-reachable)")
print("Graph POS: s->a, a->t  (t directed-reachable)")
for kappa in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
    fin_neg, fc_neg, _ = run(3, [(0, 1), (2, 1)], 0, kappa)
    fin_pos, fc_pos, _ = run(3, [(0, 1), (1, 2)], 0, kappa)
    print(f"kappa={kappa:5.1f} | NEG final s_t={fin_neg[2]:+.4f} (t crosses s0 at t={fc_neg[2]}) | POS final s_t={fin_pos[2]:+.4f} (cross at {fc_pos[2]})")

# longer chain with one reversed edge in the middle: s->x1->x2 <- x3 -> x4 -> t
print("\nChain s->1->2<-3->4->5 (node 5 is NOT directed-reachable from s):")
edges = [(0,1),(1,2),(3,2),(3,4),(4,5)]
for kappa in [0.0, 2.0, 10.0, 50.0]:
    fin, fc, _ = run(6, edges, 0, kappa, T=400.0)
    print(f"kappa={kappa:5.1f} final s = {np.round(fin,4)}  crossing times = {[None if x is None else round(x,2) for x in fc]}")
