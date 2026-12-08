"""VD-4: v2.0 section 2.3 (Option A residual gauge group, the 45-degree example, Option B, dissipation conditions).

f(U) := sum_ab U_ab^4 (so E_disc = (mu/4)(d - f)).
(a) invariance of f under U -> P U Q^T, P, Q in B_d^+;
(b) Lie algebra of the continuous stabiliser {(g,h) in SO(d)^2 : f(g U h^T) = f(U) for all U in SO(d)}:
    null space of (X, Y) -> <grad f(U_k), X U_k - U_k Y>, k = 1..K;
(c) search for discrete non-monomial h with f(h U h^T) = f(U) (Hadamard / W(F4)-type candidates + random search);
(d) 45-degree coordinate-plane rotation: f = d - 1, E_disc = mu/4 (d = 6: '6 -> 5');
(e) Option B frame invariance;
(f) gauge covariance of the on-site gyroscopic term Omega_i: commutant of SO(d) in so(d);
(g) dissipation identity on a toy (triangle, d = 3) with non-gauge-invariant E_disc, and what breaks it.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
from scipy.stats import special_ortho_group
from scipy.linalg import expm, null_space
from scipy.optimize import minimize

rng = np.random.default_rng(0)


def f4(U):
    return np.sum(U ** 4)


def rand_Bplus(d, r):
    while True:
        P = np.zeros((d, d))
        perm = r.permutation(d)
        P[np.arange(d), perm] = r.choice([-1, 1], d)
        if np.linalg.det(P) > 0:
            return P


def skew_basis(d):
    B = []
    for a in range(d):
        for b in range(a + 1, d):
            X = np.zeros((d, d)); X[a, b] = 1; X[b, a] = -1
            B.append(X)
    return B


print("=== (a) B_d^+ x B_d^+ invariance ===")
for d in [3, 4, 6, 8]:
    dev = 0
    for _ in range(200):
        U = special_ortho_group.rvs(d, random_state=rng)
        P, Q = rand_Bplus(d, rng), rand_Bplus(d, rng)
        dev = max(dev, abs(f4(P @ U @ Q.T) - f4(U)))
    print(f" d={d}: max |f(PUQ^T) - f(U)| = {dev:.1e}")

print("\n=== (b) continuous stabiliser dimension ===")
for d in [2, 3, 4, 5, 6, 8]:
    B = skew_basis(d)
    m = len(B)
    rows = []
    for _ in range(6 * m + 10):
        U = special_ortho_group.rvs(d, random_state=rng) if d > 2 else expm(rng.uniform(0, 2 * np.pi) * np.array([[0, -1], [1, 0]]))
        G = 4 * U ** 3
        rows.append([np.sum(G * (X @ U)) for X in B] + [-np.sum(G * (U @ Y)) for Y in B])
    A = np.array(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    ns = null_space(A, rcond=1e-9)
    print(f" d={d}: dim so(d)^2 = {2 * m}, null-space dim = {ns.shape[1]}, smallest singular values = {np.round(sv[-3:], 6)}")
    if ns.shape[1]:
        v = ns[:, 0]
        X = sum(c * b for c, b in zip(v[:m], B)); Y = sum(c * b for c, b in zip(v[m:], B))
        print(f"      null vector: X = Y ? {np.allclose(X, Y, atol=1e-8)}")

print("\n=== (c) discrete candidates beyond B_d^+ (conjugation h U h^T) ===")
H4 = 0.5 * np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])
if np.linalg.det(H4) < 0:
    H4[0] *= -1
H2 = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
H8 = np.kron(np.kron(H2, H2), H2)
if np.linalg.det(H8) < 0:
    H8[0] *= -1
F4a = 0.5 * np.array([[1, -1, -1, -1], [1, 1, -1, 1], [1, 1, 1, -1], [1, -1, 1, 1]])  # unit-quaternion left mult. (1+i+j+k)/2
for name, h in [('Hadamard/2 (d=4)', H4), ('W(F4)-type left quaternion (d=4)', F4a), ('Hadamard/sqrt8 (d=8)', H8)]:
    d = h.shape[0]
    assert np.allclose(h @ h.T, np.eye(d))
    dev = 0
    for _ in range(500):
        U = special_ortho_group.rvs(d, random_state=rng)
        dev = max(dev, abs(f4(h @ U @ h.T) - f4(U)))
    # does h normalise B_d^+ ?
    norm_ok = all(np.allclose(np.round(h @ P @ h.T), h @ P @ h.T, atol=1e-9) for P in [rand_Bplus(d, rng) for _ in range(50)])
    print(f" {name}: det = {np.linalg.det(h):+.0f}; max |f(hUh^T) - f(U)| over 500 Haar U = {dev:.3f}; maps 50 random B^+ to B^+: {norm_ok}")

# random search for h in SO(d) minimising sum_k (f(h U_k h^T) - f(U_k))^2
for d in [3, 4, 5]:
    Us = [special_ortho_group.rvs(d, random_state=rng) for _ in range(30)]
    B = skew_basis(d)
    best_off = []
    for start in range(30):
        x0 = rng.standard_normal(len(B)) * 2

        def obj(x):
            h = expm(sum(c * b for c, b in zip(x, B)))
            return sum((f4(h @ U @ h.T) - f4(U)) ** 2 for U in Us)

        res = minimize(obj, x0, method='BFGS', options={'gtol': 1e-12, 'maxiter': 2000})
        h = expm(sum(c * b for c, b in zip(res.x, B)))
        # distance of h to the nearest signed permutation (entrywise)
        dist = np.min(np.abs(np.abs(h) - 1), axis=None)
        mono = np.allclose(np.sort(np.abs(h).ravel())[-d:], 1, atol=1e-5)
        best_off.append((res.fun, mono))
    zeros = [b for b in best_off if b[0] < 1e-12]
    print(f" d={d}: random search, {len(zeros)}/30 runs reach objective < 1e-12; all of them monomial (in B_d^+): "
          f"{all(m for _, m in zeros)}; min objective among non-monomial runs = "
          f"{min([o for o, m in best_off if not m], default=float('nan')):.3e}")

print("\n=== (d) 45-degree coordinate-plane rotation ===")
for d in [3, 4, 6, 8, 16]:
    R = np.eye(d)
    c = s = np.sqrt(0.5)
    R[:2, :2] = [[c, -s], [s, c]]
    print(f" d={d}: S4 = f(I) = {f4(np.eye(d)):.0f} -> f(R45) = {f4(R):.6f}; E_disc/mu = (d - f)/4 = {(d - f4(R)) / 4:.6f}")

print("\n=== (e) Option B: U~ = F_i^T U F_j invariant under F_i -> g_i F_i, U -> g_i U g_j^T ===")
d = 6
dev = 0
for _ in range(100):
    Fi, Fj, gi, gj, U = [special_ortho_group.rvs(d, random_state=rng) for _ in range(5)]
    dev = max(dev, np.abs((gi @ Fi).T @ (gi @ U @ gj.T) @ (gj @ Fj) - Fi.T @ U @ Fj).max())
print(f" max deviation = {dev:.1e}")

print("\n=== (f) covariance of the on-site gyroscopic term: skew matrices commuting with all of SO(d) ===")
for d in [2, 3, 4, 6, 8]:
    B = skew_basis(d)
    rows = []
    for _ in range(4):
        g = special_ortho_group.rvs(d, random_state=rng) if d > 2 else expm(1.234 * np.array([[0, -1], [1, 0]]))
        for X in [None]:
            pass
        # linear map Omega -> g Omega g^T - Omega on the skew basis
        M = np.array([(g @ b @ g.T - b).ravel() for b in B]).T
        rows.append(M)
    Mall = np.vstack(rows)
    svals = np.linalg.svd(Mall, compute_uv=False)
    nd = int(np.sum(svals < 1e-9)) + max(0, Mall.shape[1] - len(svals))
    print(f" d={d}: dim{{Omega skew : g Omega g^T = Omega for all g}} = {nd}  (absolute tol 1e-9)")

print("\n=== (g) dissipation identity on a toy: triangle, d=3, E with non-gauge-invariant E_disc ===")
d = 3
edges = [(0, 1), (1, 2), (2, 0)]
lam, c2w, mu, beta = 1.0, 1.0, 2.0, 0.5


def energy_and_grads(phi, U, mu_t=mu):
    E = 0.0
    gphi = np.zeros_like(phi)
    gU = [np.zeros((d, d)) for _ in edges]
    for i in range(3):
        r2 = phi[i] @ phi[i]
        E += lam / 4 * (r2 - 1) ** 2
        gphi[i] += lam * (r2 - 1) * phi[i]
    for k, (i, j) in enumerate(edges):
        r = phi[i] - U[k] @ phi[j]
        E += 0.5 * c2w * r @ r
        gphi[i] += c2w * r
        gphi[j] -= c2w * U[k].T @ r
        gU[k] += -c2w * np.outer(r, phi[j])
        E += mu_t / 4 * (d - np.sum(U[k] ** 4))
        gU[k] += -mu_t * U[k] ** 3
    H = U[0] @ U[1] @ U[2]
    E += beta * (d - np.trace(H))
    gU[0] += -beta * (U[1] @ U[2]).T
    gU[1] += -beta * (U[0].T @ U[2].T)
    gU[2] += -beta * (U[0] @ U[1]).T
    return E, gphi, gU


def skew(X):
    return 0.5 * (X - X.T)


def run(kind, T=6.0, h=1e-3):
    r = np.random.default_rng(5)
    phi = r.standard_normal((3, d)); v = r.standard_normal((3, d))
    U = [special_ortho_group.rvs(d, random_state=r) for _ in edges]
    Mm = np.diag([1.0, 2.0, 0.5])            # node masses (scalar per node)
    Gam = np.array([0.3, 0.2, 0.4])
    if kind == 'indefinite Gamma':
        Gam = np.array([0.3, -1.5, 0.4])
    Om = [np.array([[0, 1.0, 0], [-1.0, 0, 0.5], [0, -0.5, 0]]) for _ in range(3)]
    kap = {(0, 1): 0.7, (1, 2): -0.4, (2, 0): 0.9}
    etaU = 0.5
    Ls, dLs, preds = [], [], []

    def G_apply(U, v):
        out = np.array([Om[i] @ v[i] for i in range(3)])
        for k, (i, j) in enumerate(edges):
            kij = kap[(i, j)]
            kji = -kij if kind != 'symmetric kappa' else kij
            out[i] += kij * U[k] @ v[j]
            out[j] += kji * U[k].T @ v[i]
        return out

    def rhs(phi, v, U, t):
        mu_t = mu * (1 + 0.5 * np.sin(3 * t)) if kind == 'time-dependent mu' else mu
        E, gphi, gU = energy_and_grads(phi, U, mu_t)
        acc = (-gphi - Gam[:, None] * v + G_apply(U, v)) / np.diag(Mm)[:, None]
        dU = [-etaU * U[k] @ skew(U[k].T @ gU[k]) for k in range(3)]
        Kin = 0.5 * sum(Mm[i, i] * v[i] @ v[i] for i in range(3))
        pred = -sum(Gam[i] * v[i] @ v[i] for i in range(3)) - etaU * sum(np.sum(skew(U[k].T @ gU[k]) ** 2) for k in range(3))
        return v, acc, dU, E + Kin, pred

    t = 0.0
    for step in range(int(T / h)):
        # RK4 on (phi, v, U) with U re-orthonormalised by polar projection each step
        k1 = rhs(phi, v, U, t)
        k2 = rhs(phi + h / 2 * k1[0], v + h / 2 * k1[1], [U[k] + h / 2 * k1[2][k] for k in range(3)], t + h / 2)
        k3 = rhs(phi + h / 2 * k2[0], v + h / 2 * k2[1], [U[k] + h / 2 * k2[2][k] for k in range(3)], t + h / 2)
        k4 = rhs(phi + h * k3[0], v + h * k3[1], [U[k] + h * k3[2][k] for k in range(3)], t + h)
        Ls.append(k1[3]); preds.append(k1[4])
        phi = phi + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v = v + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        Unew = []
        for k in range(3):
            Y = U[k] + h / 6 * (k1[2][k] + 2 * k2[2][k] + 2 * k3[2][k] + k4[2][k])
            uu, ss, vt = np.linalg.svd(Y)
            Unew.append(uu @ vt)
        U = Unew
        t += h
    Ls = np.array(Ls); preds = np.array(preds)
    dL = np.gradient(Ls, h)
    inner = slice(5, -5)
    err = np.max(np.abs(dL[inner] - preds[inner]))
    return Ls, dL, preds, err


for kind in ['skew G (as stated)', 'symmetric kappa', 'indefinite Gamma', 'time-dependent mu']:
    Ls, dL, preds, err = run(kind)
    print(f" {kind:22s}: L(0)={Ls[0]:.4f} L(T)={Ls[-1]:.4f}  max dL/dt = {dL[5:-5].max():+.4f}  "
          f"max|dL/dt - predicted| = {err:.2e}  (prediction = -sum_i Gamma_i|v_i|^2 - eta_U|grad_U E|^2)")
