"""VD-6: v2.0 section 3.1 items 4-6.

(1) spectral log-det anchor E_a(U) = -(mu/2) ln det(c I + sym(U^T U_b)), c > 1:
    single-plane torque, peak angle arccos(-1/c) (155.38 deg at c = 1.1), peak torque mu/sqrt(c^2 - 1),
    Hessian at U = U_b in the Frobenius metric = mu/(2(c+1)) I (isotropic), for d = 2..8 and random planes.
(2) E_disc minimum set = B_d^+; random-start Riemannian descent to look for non-crystal local minima.
(3) Wilson term relative to a base holonomy: non-negativity, gauge (in)variance and base-point dependence when
    H_base is not central.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

rng = np.random.default_rng(3)


def sym(X):
    return 0.5 * (X + X.T)


def skew(X):
    return 0.5 * (X - X.T)


def E_anchor(U, Ub, c, mu=1.0):
    s, ld = np.linalg.slogdet(c * np.eye(U.shape[0]) + sym(U.T @ Ub))
    assert s > 0
    return -0.5 * mu * ld


print("=== (1) log-det anchor ===")
for c in [1.1, 1.5, 3.0]:
    th_star = np.degrees(np.arccos(-1 / c))
    print(f" c={c}: closed form peak angle arccos(-1/c) = {th_star:.4f} deg, peak torque/mu = 1/sqrt(c^2-1) = {1 / np.sqrt(c * c - 1):.5f}, "
          f"valley curvature (Frobenius) mu/(2(c+1)) = {1 / (2 * (c + 1)):.5f}")
c = 1.1
for d in [2, 3, 4, 6, 8]:
    Ub = special_ortho_group.rvs(d, random_state=rng) if d > 2 else np.eye(2)
    # random rotation plane (orthonormal u, v), generator J with ||J||_F = sqrt 2, theta = rotation angle
    Q = special_ortho_group.rvs(d, random_state=rng) if d > 2 else np.eye(2)
    u, v = Q[:, 0], Q[:, 1]
    J = np.outer(v, u) - np.outer(u, v)

    def E_th(th):
        return E_anchor(Ub @ expm(th * J), Ub, c)

    def torque(th, h=1e-6):
        return -(E_th(th + h) - E_th(th - h)) / (2 * h)  # negative derivative = restoring if E increases

    res = minimize_scalar(lambda th: -(E_th(th + 1e-6) - E_th(th - 1e-6)) / 2e-6, bounds=(0.1, np.pi - 1e-3), method='bounded',
                          options={'xatol': 1e-10})
    peak = np.degrees(res.x)
    peak_val = (E_th(res.x + 1e-6) - E_th(res.x - 1e-6)) / 2e-6
    # Hessian at U = Ub in Frobenius-orthonormal coordinates
    B = []
    for a in range(d):
        for b in range(a + 1, d):
            X = np.zeros((d, d)); X[a, b] = 1 / np.sqrt(2); X[b, a] = -1 / np.sqrt(2); B.append(X)
    n = len(B); h = 1e-4
    H = np.zeros((n, n))
    E0 = E_anchor(Ub, Ub, c)
    for i in range(n):
        for j in range(i, n):
            f = lambda a_, b_: E_anchor(Ub @ expm(a_ * B[i] + b_ * B[j]), Ub, c)
            H[i, j] = H[j, i] = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)
    ev = np.linalg.eigvalsh(H)
    print(f" d={d}: peak of dE/dtheta at {peak:.4f} deg (value {peak_val:.5f} = 1/sqrt(c^2-1) = {1 / np.sqrt(c * c - 1):.5f}); "
          f"Hessian eigs in [{ev.min():.6f}, {ev.max():.6f}] vs mu/(2(c+1)) = {1 / (2 * (c + 1)):.6f}")
# multi-plane direction: per-plane angles phi_k = theta t_k
d = 6
J1 = np.zeros((d, d)); J1[1, 0] = 1; J1[0, 1] = -1
J2 = np.zeros((d, d)); J2[3, 2] = 1; J2[2, 3] = -1
for t1, t2 in [(1.0, 0.0), (np.sqrt(0.5), np.sqrt(0.5)), (0.9, np.sqrt(1 - 0.81))]:
    Om = (t1 * J1 + t2 * J2)              # ||Om||_F = sqrt(2)
    f = lambda th: E_anchor(expm(th * Om), np.eye(d), c)
    res = minimize_scalar(lambda th: -(f(th + 1e-6) - f(th - 1e-6)) / 2e-6, bounds=(0.1, np.pi / max(t1, t2) - 1e-3), method='bounded')
    print(f" multi-plane weights (t1,t2)=({t1:.3f},{t2:.3f}): peak of dE/dtheta along the geodesic at theta = {np.degrees(res.x):.3f} deg "
          f"(largest plane angle {np.degrees(res.x * max(t1, t2)):.3f} deg)")

print("\n=== (2) E_disc = (mu/4)(d - sum U^4): global minimum set and random-start descent ===")
for d in [3, 4, 5, 6, 8]:
    ends = []
    for trial in range(150):
        U = special_ortho_group.rvs(d, random_state=rng)
        for it in range(4000):
            G = -U ** 3
            Om = skew(U.T @ G)
            gn = np.linalg.norm(Om)
            if gn < 1e-10:
                break
            U = U @ expm(-0.5 * Om)
        dist = np.linalg.norm(np.abs(U) - (np.abs(U) > 0.5))
        Ed = (d - np.sum(U ** 4)) / 4
        ends.append((dist, Ed, gn))
    ends = np.array(ends)
    nonB = np.sum(ends[:, 0] > 1e-4)
    print(f" d={d}: 150 random starts, step 0.5: {150 - nonB} ended in B_d^+ (E_disc < 1e-8: {np.sum(ends[:, 1] < 1e-8)}), "
          f"{nonB} elsewhere (max final |grad| = {ends[:, 2].max():.1e})")

print("\n=== (3) Wilson term beta (d - tr(H_p H_base^T)) ===")
d = 4
U = [special_ortho_group.rvs(d, random_state=rng) for _ in range(4)]  # plaquette links v0->v1->v2->v3->v0
# holonomy based at v0: H0 = U_{0,3} U_{3,2} U_{2,1} U_{1,0}  (with U[k] = U_{k+1,k})
H0 = U[3] @ U[2] @ U[1] @ U[0]
H1 = U[0] @ U[3] @ U[2] @ U[1]            # same loop based at v1 = U_{1,0} H0 U_{1,0}^T
Hb_c = -np.eye(d)                          # central base holonomy (pi-flux)
Hb_n = expm(0.7 * (np.outer(np.eye(d)[1], np.eye(d)[0]) - np.outer(np.eye(d)[0], np.eye(d)[1])))  # non-central
for name, Hb in [('central -I', Hb_c), ('non-central R(40 deg)', Hb_n)]:
    e0 = d - np.trace(H0 @ Hb.T)
    e1 = d - np.trace(H1 @ Hb.T)
    g0 = special_ortho_group.rvs(d, random_state=rng)
    eg = d - np.trace(g0 @ H0 @ g0.T @ Hb.T)
    print(f" H_base {name:22s}: E(base point v0) = {e0:.6f}, E(base point v1) = {e1:.6f}, "
          f"E after gauge g at v0 (H_base fixed) = {eg:.6f}")
print(" non-negativity: d - tr(H Hb^T) = ||H - Hb||_F^2 / 2 >= 0, zero iff H = Hb:",
      np.isclose(d - np.trace(H0 @ Hb_n.T), 0.5 * np.linalg.norm(H0 - Hb_n) ** 2))
