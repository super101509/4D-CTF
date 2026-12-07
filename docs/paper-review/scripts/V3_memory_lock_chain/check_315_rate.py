"""Test the hypothesis of Theorem 3.15: under the pure V_disc Riemannian gradient flow
   U' = -eta grad V_disc(U) = eta*mu*U skew(U^T U^{o3})   (eta = mu = 1),
the maximal principal angle theta_max = d_max(U) = ||log U||_op contracts at least at the
coordinate-plane rate (3.26):  d/dt theta_max <= -(1/4) sin(4 theta_max)  for theta_max < pi/4.
We search for violations  v(U) = d/dt theta_max + sin(4 theta_max)/4 > 0.
"""
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import minimize
from scipy.integrate import solve_ivp

def skew(X): return 0.5*(X - X.T)

def flow_xi(U):
    M = U.T @ (U**3)
    return skew(M)       # U' = U * Xi

def theta_max_rate(U):
    """return (theta_max, d theta_max/dt) using eigen-perturbation; handles near-degeneracy
    by compressing onto the cluster of eigenvalues with angle within 1e-7 of the max."""
    w, V = np.linalg.eig(U)
    ang = np.angle(w)
    tm = np.max(ang)
    idx = np.where(ang > tm - 1e-7)[0]
    W = V[:, idx]
    W, _ = np.linalg.qr(W)
    Xi = flow_xi(U)
    Hc = -1j * (W.conj().T @ Xi @ W)       # Hermitian; eigenvalues = rates of the cluster
    Hc = 0.5*(Hc + Hc.conj().T)
    rate = np.max(np.linalg.eigvalsh(Hc))
    return tm, rate

def vec2skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T

def U_from(x, d, tmax):
    A = vec2skew(x, d)
    nrm = np.max(np.abs(np.linalg.eigvals(A).imag))
    A = A / nrm * tmax            # ||A||_op = tmax, so d_max(exp A) = tmax (< pi)
    return expm(A)

def violation(x, d, tmax):
    U = U_from(x, d, tmax)
    tm, r = theta_max_rate(U)
    return r + np.sin(4*tm)/4

# sanity: coordinate plane gives exactly zero violation
d = 6
for t in [0.1, 0.3, 0.5, 0.7]:
    x = np.zeros(d*(d-1)//2); x[0] = 1
    print(f"coord plane theta={t}: violation={violation(x, d, t):+.3e}")

rng = np.random.default_rng(2024)
for d in [3, 4, 6]:
    m = d*(d-1)//2
    worst = -np.inf; worst_info = None
    for tmax in [0.15, 0.3, 0.45, 0.6, 0.7, 0.75, 0.78]:
        best = -np.inf
        for k in range(25):
            x0 = rng.standard_normal(m)
            res = minimize(lambda x: -violation(x, d, tmax), x0, method='Nelder-Mead',
                           options={'maxiter': 3000, 'xatol': 1e-9, 'fatol': 1e-12})
            if -res.fun > best: best = -res.fun; bx = res.x
        # also random sampling
        rs = max(violation(rng.standard_normal(m), d, tmax) for _ in range(500))
        print(f"d={d} theta_max={tmax:.2f}: max violation (adversarial)={best:+.3e}, random max={rs:+.3e}")
        if best > worst: worst = best; worst_info = (tmax, bx)
    print(f"d={d}: worst violation overall {worst:+.3e} at theta_max={worst_info[0]}")
