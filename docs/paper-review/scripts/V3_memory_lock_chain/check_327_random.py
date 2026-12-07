import numpy as np
from scipy.linalg import expm
S = np.pi/(4*np.sqrt(2)); d = 6
def g(Oh):
    U = expm(S*Oh); M = U.T @ (U**3); return np.sum((-U @ (0.5*(M-M.T))) * (U @ Oh))
rng = np.random.default_rng(0)
vals = []
for _ in range(10000):
    A = rng.standard_normal((d, d)); A = A - A.T; A /= np.linalg.norm(A); vals.append(g(A))
vals = np.array(vals)
print(f"10,000 Gaussian-skew unit directions on so(6): min={vals.min():.6f}, mean={vals.mean():.4f}; coordinate plane = {1/(2*np.sqrt(2)):.6f}")
# Theorem 6.8(3) Frobenius conversion check
for phi in [np.pi/8, np.pi/(8*np.sqrt(2))]:
    J = np.zeros((d, d)); J[1, 0] = 1; J[0, 1] = -1
    print(f"single-plane rotation phi={phi:.4f}: ||R-I||_F = {np.linalg.norm(expm(phi*J)-np.eye(d)):.4f}; 2sin(pi/8) = {2*np.sin(np.pi/8):.4f}")
phi = 2*np.arcsin(2*np.sin(np.pi/8)/(2*np.sqrt(2)))
print(f"||R-I||_F = 2 sin(pi/8) corresponds to single-plane angle {np.degrees(phi):.2f} deg")
