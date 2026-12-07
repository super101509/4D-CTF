"""Sanity check of Theorem 3.4 on a small single-layer comp-sector lattice: G skew, zero work, dL/dt identity."""
import numpy as np, itertools
from scipy.linalg import expm
from scipy.stats import special_ortho_group
rng = np.random.default_rng(5)
d, n = 3, 3
verts = [(x, y) for x in range(n) for y in range(n)]; vid = {v: i for i, v in enumerate(verts)}
edges = [((x, y), (x+1, y)) for x in range(n-1) for y in range(n)] + [((x, y), (x, y+1)) for x in range(n) for y in range(n-1)]
plaqs = [((x,y),(x+1,y),(x+1,y+1),(x,y+1)) for x in range(n-1) for y in range(n-1)]
nv, ne = len(verts), len(edges)
lam, alpha, c2, wmin, wmax, beta, muU, cU, muw, p0 = 0.7, 0.3, 1.3, 0.1, 1.0, 0.8, 0.5, 1.1, 0.4, 0.3
Ubase = [special_ortho_group.rvs(d, random_state=rng) for _ in range(ne)]
sig = lambda q: 1/(1+np.exp(-q))
def link(U, a, b):  # U_{ab} transports b -> a ; edges stored as (i,j) with U_ij
    for k, (i, j) in enumerate(edges):
        if (i, j) == (a, b): return U[k]
        if (i, j) == (b, a): return U[k].T
def E(phi, q, U):
    e = 0.0
    for i in range(nv):
        s = phi[i] @ phi[i]; e += lam/4*(s-1)**2 + 0.5*alpha*s
    for k, (a, b) in enumerate(edges):
        w = wmin + (wmax-wmin)*sig(q[k])
        r = phi[vid[a]] - U[k] @ phi[vid[b]]; e += c2/2*w*(r @ r)
        p = sig(q[k]); e += muw*(p*np.log(p/p0) + (1-p)*np.log((1-p)/(1-p0)))
        S = U[k].T @ Ubase[k]; e += -0.5*muU*np.log(np.linalg.det(cU*np.eye(d) + 0.5*(S+S.T)))
    for (v0, v1, v2, v3) in plaqs:
        Hp = link(U, v0, v3) @ link(U, v3, v2) @ link(U, v2, v1) @ link(U, v1, v0)
        e += beta*(d - np.trace(Hp))
    return e
h = 1e-5
def grads(phi, q, U):
    gphi = np.zeros_like(phi); gq = np.zeros_like(q); gU = []
    for i in range(nv):
        for a in range(d):
            P = phi.copy(); P[i, a] += h; M = phi.copy(); M[i, a] -= h
            gphi[i, a] = (E(P, q, U) - E(M, q, U))/(2*h)
    for k in range(ne):
        P = q.copy(); P[k] += h; M = q.copy(); M[k] -= h
        gq[k] = (E(phi, P, U) - E(phi, M, U))/(2*h)
    for k in range(ne):  # Riemannian gradient = U skew(U^T nabla E), via basis of so(d)
        G = np.zeros((d, d))
        for a, b in itertools.combinations(range(d), 2):
            Om = np.zeros((d, d)); Om[a, b], Om[b, a] = 1, -1
            Up = list(U); Up[k] = U[k] @ expm(h*Om); Um = list(U); Um[k] = U[k] @ expm(-h*Om)
            dd = (E(phi, q, Up) - E(phi, q, Um))/(2*h)
            G += dd * Om / 2.0   # <Om,Om>_F = 2
        gU.append(U[k] @ G)
    return gphi, gq, gU
# random state
phi = rng.normal(size=(nv, d)); v = rng.normal(size=(nv, d)); q = rng.normal(size=ne)
U = [special_ortho_group.rvs(d, random_state=rng) for _ in range(ne)]
masses = rng.uniform(0.5, 2, nv); gam = rng.uniform(0.1, 1, nv); etaq, etaU = 0.7, 0.4
Omg = []
for i in range(nv):
    X = rng.normal(size=(d, d)); Omg.append(3*(X - X.T))
kap = {}
for (a, b) in edges:
    t = 5*rng.normal(); kap[(a, b)] = t; kap[(b, a)] = -t
# build G(U) as a big matrix and check skew-symmetry
Gm = np.zeros((nv*d, nv*d))
for i in range(nv): Gm[i*d:(i+1)*d, i*d:(i+1)*d] = Omg[i]
for (a, b) in edges:
    i, j = vid[a], vid[b]
    Gm[i*d:(i+1)*d, j*d:(j+1)*d] = kap[(a, b)]*link(U, a, b)
    Gm[j*d:(j+1)*d, i*d:(i+1)*d] = kap[(b, a)]*link(U, b, a)
print('||G + G^T|| =', np.linalg.norm(Gm + Gm.T), ' v^T G v =', v.ravel() @ Gm @ v.ravel())
gphi, gq, gU = grads(phi, q, U)
# vector field
vdot = ((-gphi - gam[:, None]*v + (Gm @ v.ravel()).reshape(nv, d)) / masses[:, None])
qdot = -etaq*gq; Udot = [-etaU*g for g in gU]
# dL/dt by finite difference along the flow (U updated along U exp(t U^T Udot))
def Lf(t):
    ph = phi + t*v; vv = v + t*vdot; qq = q + t*qdot
    UU = [U[k] @ expm(t*U[k].T @ Udot[k]) for k in range(ne)]
    return 0.5*np.sum(masses[:, None]*vv*vv) + E(ph, qq, UU)
tt = 1e-4
dLdt_fd = (Lf(tt) - Lf(-tt))/(2*tt)
dLdt_formula = -np.sum(gam[:, None]*v*v) - etaq*np.sum(gq**2) - etaU*sum(np.sum(g*g) for g in gU)
print('dL/dt (finite difference along flow) =', dLdt_fd, '  formula (3.14) =', dLdt_formula)
