"""G33: geodesic convexity of V_disc = mu/4 (d - sum U^4) near P = I (mu=1, d=6)."""
import numpy as np
from scipy.linalg import expm
d = 6
J = np.zeros((d, d)); J[1, 0] = 1; J[0, 1] = -1      # coordinate-plane generator, ||J||_F^2 = 2
def V(U): return 0.25*(d - np.sum(U**4))
def hess_formula(U, Om):   # Lemma 3.12, eq (3.24)
    M = U.T @ (U**3); S = 0.5*(M + M.T)
    return np.trace(Om.T @ S @ Om) - 3*np.sum(U**2 * (U @ Om)**2)
for th in [0.2, np.pi/8, 0.45, 0.5554, 0.7]:
    U = expm(th*J); h = 1e-4
    fd = (V(U @ expm(h*J)) - 2*V(U) + V(U @ expm(-h*J)))/h**2     # second derivative along geodesic t -> U exp(tJ)
    print(f"theta={th:.4f} rad ({np.degrees(th):5.1f} deg), Frobenius geodesic dist s={np.sqrt(2)*th:.4f}: "
          f"FD d2V/dtheta2={fd:+.5f}, formula Hess[J,J]={hess_formula(U, J):+.5f}, 2cos(4theta)={2*np.cos(4*th):+.5f}")
# minimum Hessian eigenvalue over all tangent directions at U=exp(theta J), theta in (pi/8, pi/4)
iu = np.triu_indices(d, 1)
B = []
for k in range(len(iu[0])):
    E = np.zeros((d, d)); E[iu[0][k], iu[1][k]] = 1; E = E - E.T; B.append(E/np.sqrt(2))
for th in [np.pi/8 - 0.05, np.pi/8 + 0.05, np.pi/(4*np.sqrt(2))]:
    U = expm(th*J)
    H = np.array([[0.5*(hess_formula(U, Bi+Bj) - hess_formula(U, Bi) - hess_formula(U, Bj)) for Bj in B] for Bi in B])
    print(f"theta={th:.4f}: min Hess eigenvalue (orthonormal so(6) basis) = {np.min(np.linalg.eigvalsh(H)):+.4f}")
