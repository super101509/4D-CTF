"""T6 referee checks for Thm 6.3 (N4): confinement of the lambda^(1) = 0 wavelet slot by the RG cell term
      (c^2/2) w_perp || y_P - m_P ||^2 + (1/2) y_P^T A^(1) y_P,     m_P = (1/4) sum_c eps_c U_{P,c} x_c,
 eps = (+1,-1,+1,-1).  v2.0 section 3.1 item 3 does not say which vector of a child enters m_P:
   reading R-a: x_c = slot-0 field of the child (quartic-confined, lambda^(0) > 0);
   reading R-b: x_c = slot-1 field of the child when the child is itself a parent (z_c >= 1), and the base
                field when z_c = 0 (a chain of lambda = 0 slots down to the base layer).
 A. R-a, one cell, quartic children: E bounded below iff c^2 w + a > 0  (a = lambda_min(A^(1))).
 B. R-b, full quadtrees of depth Z (scalar fields, U = I; base fields with mass alpha0): threshold a*(Z) of positive
    definiteness, compared with -c^2 w (one level) and -c^2 w/4 (deep limit; symbol min |1 - e^{i theta}/2|^2 = 1/4).
 C. the slot-1 lemma  sum_{z>=1} S_z <= 4 sum_P |y_P - m_P|^2 + S_0  (R-b) on random vector configurations
    with random rotations (d = 3), including adversarial sign-aligned configurations.
Run: OMP_NUM_THREADS=1 python3 -I t6_ref_coercivity.py   (prints only, writes nothing)
"""
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh

rng = np.random.default_rng(31)
eps = np.array([1.0, -1.0, 1.0, -1.0])
c2w = 1.0

print("=== A. reading R-a: one cell, children quartic lam/4(|x|^2-1)^2 (lam = 1), parent slot y with mass a")
for a in (-0.5, -0.9, -0.99, -1.01, -1.5):
    # ray: children x_c = eps_c * s (so m_P = s), parent y = t*s with t optimal; E along s -> inf
    vals = []
    for s in (1.0, 10.0, 100.0, 1000.0):
        best = np.inf
        for t in np.linspace(-5, 5, 20001):
            E = 0.5 * c2w * (t * s - s) ** 2 + 0.5 * a * (t * s) ** 2 + 4 * 0.25 * (s * s - 1) ** 2
            best = min(best, E)
        # far along y alone with children fixed at 0: E = 0.5 (c2w + a) y^2 + const
        vals.append(best)
    ray_y = 0.5 * (c2w + a) * 1e6
    print("  a=%+.2f: min over t of E(children = eps*s, y = t*s) for s = 1,10,100,1000: %s ; E(y = 1000, x = 0) = %.3g  -> %s" % (
        a, np.array2string(np.array(vals), precision=3), ray_y, "bounded below" if c2w + a > 0 else "UNBOUNDED"))


def tree_form(Z, a, alpha0, w=c2w):
    """quadratic form (Hessian) of sum_P [w/2 (y_P - m_P)^2 + a/2 y_P^2] + sum_base alpha0/2 x^2, reading R-b, scalar fields"""
    sizes = [4 ** (Z - z) for z in range(Z + 1)]           # level z has 4^(Z-z) nodes (z = 0 base)
    off = np.cumsum([0] + sizes)
    n = off[-1]
    H = lil_matrix((n, n))
    for i in range(sizes[0]):
        H[i, i] += alpha0
    for z in range(1, Z + 1):
        for P in range(sizes[z]):
            row = {off[z] + P: 1.0}
            for k in range(4):
                c = off[z - 1] + 4 * P + k
                row[c] = row.get(c, 0.0) - 0.25 * eps[k]
            keys = list(row)
            for u in keys:
                for v in keys:
                    H[u, v] += w * row[u] * row[v]
            H[off[z] + P, off[z] + P] += a
    return H.tocsr()


def lam_min(H):
    if H.shape[0] <= 1500:
        return np.linalg.eigvalsh(H.toarray())[0]
    return eigsh(H, k=1, sigma=-10.0, which="LM", return_eigenvectors=False)[0]


def threshold(Z, alpha0):
    lo, hi = -2.0, 0.0                      # lam_min > 0 at a = 0, < 0 at a = -2
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if lam_min(tree_form(Z, mid, alpha0)) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def chain_threshold(Z, alpha0, w=c2w):
    """sign-aligned mode of the quadtree reduces to a chain u_0..u_Z with energy
       sum_z w/2 (u_{z+1} - u_z/2)^2 + a/2 u_{z+1}^2 + alpha0/2 u_0^2 (u_z = sqrt(N_z) y_z)"""
    def lm(a):
        n = Z + 1
        H = np.zeros((n, n)); H[0, 0] += alpha0
        for z in range(Z):
            v = np.zeros(n); v[z + 1] = 1.0; v[z] = -0.5
            H += w * np.outer(v, v); H[z + 1, z + 1] += a
        return np.linalg.eigvalsh(H)[0]
    lo, hi = -2.0, 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if lm(mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


print("\n=== B. reading R-b: positive-definiteness threshold a*(Z) for A^(1) = a I (c^2 w = 1)")
for alpha0 in (1.0, 100.0):
    row = []
    for Z in (1, 2, 3, 4, 5):
        row.append("Z=%d: tree %.6f / chain %.6f" % (Z, threshold(Z, alpha0), chain_threshold(Z, alpha0)))
    print("  alpha0=%g: %s" % (alpha0, " | ".join(row)))
    print("     chain Z=10, 20, 40: %.6f %.6f %.6f  (deep limit -c^2 w/4 = -0.25; one level with alpha0 -> inf: -c^2 w = -1)" % (
        chain_threshold(10, alpha0), chain_threshold(20, alpha0), chain_threshold(40, alpha0)))

print("\n=== C. slot-1 lemma (R-b): sum_{z>=1} S_z <= 4 sum_P |y_P - m_P|^2 + S_0, d = 3, random rotations")


def rand_rot():
    Q, R = np.linalg.qr(rng.standard_normal((3, 3)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def rot_to(u, v):
    """rotation in SO(3) mapping unit vector u to unit vector v (Rodrigues)"""
    w = np.cross(u, v); s_ = np.linalg.norm(w); c_ = u @ v
    if s_ < 1e-14:
        if c_ > 0:
            return np.eye(3)
        k = np.cross(u, [1.0, 0.0, 0.0])
        if np.linalg.norm(k) < 1e-8:
            k = np.cross(u, [0.0, 1.0, 0.0])
        k /= np.linalg.norm(k)
        return 2 * np.outer(k, k) - np.eye(3)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]]) / s_
    return np.eye(3) + s_ * K + (1 - c_) * K @ K


def lemma_ratio(Z, aligned, t_rng, sigma):
    sizes = [4 ** (Z - z) for z in range(Z + 1)]
    base = rng.standard_normal((sizes[0], 3))
    if aligned:
        base /= np.linalg.norm(base, axis=1, keepdims=True)
    x = [base]
    R = 0.0
    for z in range(1, Z + 1):
        y = np.zeros((sizes[z], 3))
        for P in range(sizes[z]):
            ch = x[z - 1][4 * P:4 * P + 4]
            if aligned:                          # rotations chosen so that eps_c U_c x_c are parallel (Jensen equality)
                n = rng.standard_normal(3); n /= np.linalg.norm(n)
                U = [rot_to(eps[k] * ch[k] / np.linalg.norm(ch[k]), n) for k in range(4)]
            else:
                U = [rand_rot() for _ in range(4)]
            m = 0.25 * sum(eps[k] * U[k] @ ch[k] for k in range(4))
            r = rng.uniform(*t_rng) * m + sigma * rng.standard_normal(3)
            y[P] = m + r
            R += r @ r
        x.append(y)
    lhs = sum(np.sum(x[z] ** 2) for z in range(1, Z + 1))
    return (4 * R + np.sum(x[0] ** 2)) / lhs


worst = np.inf
for trial in range(300):
    Z = int(rng.integers(1, 5))
    worst = min(worst, lemma_ratio(Z, trial % 2 == 0, (0.0, 1.5), 0.3 * rng.uniform()))
print("  300 random configurations (Z = 1..4; half with Jensen-equality rotations): min ratio = %.4f (lemma: >= 1)" % worst)
for Z in (1, 2, 3, 4):
    print("  extreme configuration y_P = 2 m_P with Jensen equality, Z=%d: ratio = %.6f (predicted (Z+1)/Z = %.6f)" % (
        Z, lemma_ratio(Z, True, (1.0, 1.0), 0.0), (Z + 1) / Z))
