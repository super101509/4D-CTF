import os
"""Validate the analytic quadratic form in hess_lib against finite differences of
the full nonlinear energy (Higgs + strain + Wilson YM + spectral log-det anchor)."""
import numpy as np
from scipy.linalg import expm
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, so_basis

np.random.seed(0)
d = 3
V = 3
edges = [(0, 1), (1, 2), (2, 0)]
# plaquette 0->1->2->0 : holonomy uses U_ij along oriented edges
plaq = [[(0, +1), (1, +1), (2, +1)]]
lam, alpha, c2, mu, cU, beta0 = 1.3, 0.3, 0.7, 2.4, 1.1, 0.9
w = np.array([1.0, 0.8, 1.2])
B, _ = so_basis(d)
nso = len(B)
r0 = np.sqrt(1 - alpha / lam)
e0 = np.eye(d)[0]


def energy(x):
    phi = x[:V * d].reshape(V, d) + r0 * e0[None, :]
    om = x[V * d:].reshape(len(edges), nso)
    U = [expm(sum(om[e, k] * B[k] for k in range(nso))) for e in range(len(edges))]
    E = 0.0
    for i in range(V):
        n2 = phi[i] @ phi[i]
        E += lam / 4 * (n2 - 1) ** 2 + alpha / 2 * n2
    for e, (i, j) in enumerate(edges):
        r = phi[i] - U[e] @ phi[j]
        E += c2 / 2 * w[e] * r @ r
    # Wilson plaquette: H_p = product of U along cycle; trace invariant under
    # cyclic order, use H = U_20 U_12 U_01 style ordering (any consistent order)
    for pl in plaq:
        Hp = np.eye(d)
        for (e, s) in pl:
            Ue = U[e] if s > 0 else U[e].T
            Hp = Ue @ Hp
        E += beta0 * (d - np.trace(Hp))
    for e in range(len(edges)):
        M = U[e].T @ np.eye(d)
        W = cU * np.eye(d) + 0.5 * (M + M.T)
        E += -mu / 2 * np.log(np.linalg.det(W))
    return E


n = V * d + len(edges) * nso
x0 = np.zeros(n)
h = 1e-4
Hfd = np.zeros((n, n))
E0 = energy(x0)
for a in range(n):
    for b in range(a, n):
        ea = np.zeros(n); ea[a] = h
        eb = np.zeros(n); eb[b] = h
        val = (energy(x0 + ea + eb) - energy(x0 + ea - eb) - energy(x0 - ea + eb) + energy(x0 - ea - eb)) / (4 * h * h)
        Hfd[a, b] = Hfd[b, a] = val
# gradient check (stationarity)
g = np.array([(energy(x0 + h * np.eye(n)[a]) - energy(x0 - h * np.eye(n)[a])) / (2 * h) for a in range(n)])
H, lam_g = build_hessian(V, edges, plaq, d, lam=lam, alpha=alpha, c2=c2, w=w,
                         beta=np.array([beta0]), mu=mu, cU=cU)
print('max |grad| at x* =', np.abs(g).max())
print('max |H_fd - H_analytic| =', np.abs(Hfd - H).max(), ' (scale', np.abs(H).max(), ')')
print('lam_g =', lam_g, ' expected mu/(2(cU+1)) =', mu / (2 * (cU + 1)))
# kernel without anchor
H0, _ = build_hessian(V, edges, plaq, d, lam=lam, alpha=alpha, c2=c2, w=w,
                      beta=np.array([beta0]), mu=0.0, cU=cU)
ev = np.linalg.eigvalsh(H0)
print('triangle V=3 d=3 filled plaquette, mu=0: nullity =', int(np.sum(np.abs(ev) < 1e-9)),
      ' (paper (6.5): 3*C(3,2)-C(2,2) = 8)')
