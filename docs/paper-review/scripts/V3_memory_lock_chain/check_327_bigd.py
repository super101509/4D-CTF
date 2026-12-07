import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
S = np.pi/(4*np.sqrt(2)); T = 1/(2*np.sqrt(2))
def vec2skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T
def fg(x, d):
    # value and analytic-ish gradient via finite differences is slow; use autograd-free FD on small budget
    A = vec2skew(x, d); n = np.linalg.norm(A); Oh = A/n
    U = expm(S*Oh); M = U.T @ (U**3)
    return np.sum((-U @ (0.5*(M-M.T))) * (U @ Oh))
rng = np.random.default_rng(11)
for d in [10, 12]:
    m = d*(d-1)//2; best = np.inf
    for k in range(8):
        r = minimize(fg, rng.standard_normal(m), args=(d,), method='L-BFGS-B', options={'maxiter': 300})
        best = min(best, r.fun)
    print(f"d={d}: adversarial min = {best:.8f}, target 1/(2sqrt2) = {T:.8f}, margin = {best-T:+.2e}")
