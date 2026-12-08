"""(1) Torque bound under v2.0 saturation: for E = (c^2 w/2)||Psi(a) - U Psi(b)||^2 on SO(d),
||grad_U E||_F <= c^2 w |Psi(a)||Psi(b)|/sqrt2 < c^2 w R^2/sqrt2  (so eps <= c^2 w R^2/mu).
(2) Max-principle ingredient: at the endpoint with the larger norm (|a|>=|b|), the radial component of the
force -grad_a E is <= 0 (inward) when both endpoints use the same R.  Random + adversarial tests."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
rng = np.random.default_rng(3)
def Psi(x, R): return R * x / np.sqrt(R**2 + x @ x)
def J(x, R):
    n2 = x @ x; return R / np.sqrt(R**2 + n2) * (np.eye(len(x)) - np.outer(x, x) / (R**2 + n2))
def torque_ratio(U, a, b, R):
    pa, pb = Psi(a, R), Psi(b, R)
    G = -np.outer(pa - U @ pb, pb)                 # Euclidean gradient wrt U (c^2 w = 1)
    M = U.T @ G; grad = U @ (0.5 * (M - M.T))       # Riemannian gradient (embedded metric)
    return np.linalg.norm(grad) / (R**2 / np.sqrt(2))
def radial_force(U, a, b, R):
    pa, pb = Psi(a, R), Psi(b, R)
    F = -J(a, R) @ (pa - U @ pb)                    # force on a
    return F @ a / np.linalg.norm(a)
worst_t = 0; worst_r = -np.inf
for trial in range(20000):
    d = int(rng.integers(2, 9)); R = rng.uniform(0.05, 5)
    U = expm((lambda A: A - A.T)(rng.standard_normal((d, d))))
    a = rng.standard_normal(d) * 10**rng.uniform(-2, 3); b = rng.standard_normal(d) * 10**rng.uniform(-2, 3)
    worst_t = max(worst_t, torque_ratio(U, a, b, R))
    if np.linalg.norm(a) < np.linalg.norm(b): a, b = b, a
    worst_r = max(worst_r, radial_force(U, a, b, R))
print("random: max torque/(R^2/sqrt2) = %.6f (<1 required); max radial force at larger-norm end = %+.3e (<=0 required)" % (worst_t, worst_r))
# adversarial
def unpack(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); m = len(iu[0]); A[iu] = x[:m]; A = A - A.T
    return expm(A), x[m:m + d], x[m + d:m + 2 * d]
best_t = 0; best_r = -np.inf
for d in (2, 3, 4, 6):
    m = d * (d - 1) // 2
    for k in range(6):
        R = [0.1, 1.0, 3.0][k % 3]
        f1 = lambda x: -torque_ratio(*unpack(x, d), R)
        r1 = minimize(f1, rng.standard_normal(m + 2 * d) * 3, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-12})
        best_t = max(best_t, -r1.fun)
        def f2(x):
            U, a, b = unpack(x, d)
            if np.linalg.norm(a) < np.linalg.norm(b): return 1.0
            return -radial_force(U, a, b, R)
        r2 = minimize(f2, rng.standard_normal(m + 2 * d) * 3, method='Nelder-Mead', options={'maxiter': 4000})
        best_r = max(best_r, -r2.fun)
print("adversarial: max torque ratio = %.6f ; max radial force at larger-norm end = %+.3e" % (best_t, best_r))
