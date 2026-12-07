"""Second-order check: is the coordinate plane a strict local minimiser of the radial
restoring force g(Omega_hat) on the unit Frobenius sphere (inequality (3.27))?
Also identify the plane of the adversarial minimiser."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

SSTAR = np.pi / (4 * np.sqrt(2)); TARGET = 1 / (2 * np.sqrt(2))

def skew(X): return 0.5 * (X - X.T)

def g_of(Oh):
    U = expm(SSTAR * Oh); M = U.T @ (U ** 3)
    return np.sum((-U @ skew(M)) * (U @ Oh))

def vec2skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T

d = 6
m = d*(d-1)//2
J = np.zeros((d, d)); J[0, 1] = -1; J[1, 0] = 1; J /= np.linalg.norm(J)
g0 = g_of(J)
# numerical Hessian of g on the tangent space of the unit sphere at J
basis = []
for k in range(m):
    x = np.zeros(m); x[k] = 1; B = vec2skew(x, d); B /= np.linalg.norm(B)
    B = B - np.sum(B*J)*J
    if np.linalg.norm(B) > 1e-12: basis.append(B/np.linalg.norm(B))
basis = np.array(basis)
def g_tan(c):
    A = J + np.tensordot(c, basis, axes=1); return g_of(A/np.linalg.norm(A))
n = len(basis); h = 1e-3; H = np.zeros((n, n))
for i in range(n):
    for j in range(i, n):
        e_i = np.zeros(n); e_i[i] = h; e_j = np.zeros(n); e_j[j] = h
        H[i, j] = (g_tan(e_i+e_j) - g_tan(e_i-e_j) - g_tan(-e_i+e_j) + g_tan(-e_i-e_j))/(4*h*h)
        H[j, i] = H[i, j]
ev = np.linalg.eigvalsh(H)
print("g at coordinate plane:", g0, " target:", TARGET)
print("tangent Hessian eigenvalues of g at coordinate plane (d=6):", np.round(ev, 5))

# adversarial minimiser: which plane?
rng = np.random.default_rng(7)
best = None
for k in range(40):
    res = minimize(lambda x: g_of(vec2skew(x, d)/np.linalg.norm(vec2skew(x, d))), rng.standard_normal(m), method='L-BFGS-B')
    if best is None or res.fun < best.fun: best = res
A = vec2skew(best.x, d); A /= np.linalg.norm(A)
w, V = np.linalg.eig(A)
idx = np.argmax(np.abs(w.imag)); v = V[:, idx]
a = np.real(v); b = np.imag(v);
Q, _ = np.linalg.qr(np.stack([a, b], 1))
print("adversarial min value", best.fun, " plane basis (columns):\n", np.round(Q, 4))
