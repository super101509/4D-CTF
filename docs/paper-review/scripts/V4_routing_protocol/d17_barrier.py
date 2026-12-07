import numpy as np
from scipy.special import xlogy, expit
from scipy.optimize import minimize
wmin, dw, mu, D2 = 1e-3, 1 - 1e-3, 0.018, 10.0
wt0 = 0.5; q0 = 0.0
def E_of_q(q):
    wt = expit(q); w = wmin + dw * wt
    KL = xlogy(wt, wt / wt0) + xlogy(1 - wt, (1 - wt) / (1 - wt0))
    return D2 / (2 * np.sum(1 / w)) + mu * np.sum(KL)
def best_with_first_fixed(q1):
    f = lambda z: E_of_q(np.concatenate([[q1], z]))
    best = np.inf
    for start in ([-40.0] + [q0] * 4, [q0] * 5, [-40.0, -40.0] + [q0] * 3):
        r = minimize(f, np.array(start), method='L-BFGS-B')
        best = min(best, r.fun)
    return best
print("B (L=6,D2=10), wmin=1e-3, wt0=0.5, mu=0.018: min energy over other 5 edges with edge-1 logit fixed")
for q1 in [-60, -40, -30, -20, -15, -10, -7, -5, -3, -1, 0]:
    print(f"  q1={q1:>4}: w1={wmin+dw*expit(q1):.6g}  E={best_with_first_fixed(q1):.6f}")
# energies of k-collapse configurations (k edges at q=-60, rest relaxed)
for k in range(1, 7):
    f = lambda z: E_of_q(np.concatenate([[-60.0] * k, z])) if k < 6 else E_of_q(np.array([-60.0] * 6))
    if k < 6:
        r = minimize(f, np.array([q0] * (6 - k)), method='L-BFGS-B'); print(f"  k={k} edges pinned collapsed, rest relaxed: E={r.fun:.6f}")
    else:
        print(f"  k=6 all collapsed: E={f(None):.6f}")
# local minimality of the fully relaxed k=2 state (all 6 free, starting from 2 collapsed)
r = minimize(E_of_q, np.array([-40.0, -40.0] + [q0] * 4), method='L-BFGS-B', options={'gtol': 1e-14, 'ftol': 1e-16})
print("  free relaxation from 2-collapse start ->", np.round(wmin + dw * expit(r.x), 6), "E=", round(r.fun, 6))
r = minimize(E_of_q, np.array([-40.0] + [q0] * 5), method='L-BFGS-B', options={'gtol': 1e-14, 'ftol': 1e-16})
print("  free relaxation from 1-collapse start ->", np.round(wmin + dw * expit(r.x), 6), "E=", round(r.fun, 6))
