"""Consequence (b) of the v2.0 lock inequality: unloaded flow U' = U skew(U^T U^{o3}) (eta=mu=1)
has d/dt s = -R(s) <= -g(s/sqrt2) < 0 for 0<s<s_crit=0.98779, all directions.
Integrate from random multi-plane starts at s0 in [0.90, 0.985]; check monotone decrease of s(t)=||log U||_F,
and compare s(t) with the comparison ODE s' = -g(s/sqrt2) (s(t) must stay below it)."""
import numpy as np
from scipy.linalg import expm, logm
from scipy.integrate import solve_ivp
rng = np.random.default_rng(5)
g = lambda phi: np.sqrt(2) * (np.cos(phi)**3 * np.sin(phi) - phi * np.sin(phi)**2)
def rhs(t, y, d):
    U = y.reshape(d, d); M = U.T @ (U**3); return (U @ (0.5 * (M - M.T))).ravel()
worst_incr = -np.inf; worst_cmp = -np.inf; n = 0
for d in (3, 4, 6, 8):
    for trial in range(25):
        A = rng.standard_normal((d, d)); A = A - A.T
        if trial % 2 == 0:   # sparse multi-plane, oblique frame
            Q, _ = np.linalg.qr(rng.standard_normal((d, d))); A = np.zeros((d, d))
            for k in range(rng.integers(1, d // 2 + 1)):
                u, v = Q[:, 2 * k], Q[:, 2 * k + 1]; A += rng.uniform(0.2, 1) * (np.outer(v, u) - np.outer(u, v))
        A /= np.linalg.norm(A); s0 = rng.uniform(0.90, 0.985)
        U0 = expm(s0 * A)
        T = np.linspace(0, 6, 121)
        sol = solve_ivp(rhs, (0, 6), U0.ravel(), t_eval=T, args=(d,), rtol=1e-10, atol=1e-12, method='DOP853')
        s = np.array([np.linalg.norm(np.real(logm(sol.y[:, i].reshape(d, d)))) for i in range(len(T))])
        cmp = solve_ivp(lambda t, x: [-g(x[0] / np.sqrt(2))], (0, 6), [s0], t_eval=T, rtol=1e-11, atol=1e-13).y[0]
        worst_incr = max(worst_incr, np.max(np.diff(s)))
        worst_cmp = max(worst_cmp, np.max(s - cmp))
        n += 1
print("runs=%d  max increase of s between samples = %+.3e (must be <=0)  max [s(t) - comparison bound] = %+.3e (must be <=0)" % (n, worst_incr, worst_cmp))
