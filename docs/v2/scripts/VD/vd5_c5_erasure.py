"""VD-5: 'beta/mu_disc >= 0.10 erases the 5-cycle memory C5' (v2.0 section 2.2; v1.1 section 3.4 mechanism (ii)).

Toy A (the v1.1 setup): one mem link U in SO(6) shared by N_p plaquettes whose other links are I, so
   E(U) = (mu/4)(6 - sum U_ab^4) + N_p * beta * (6 - tr U),   stored value C5 = rho((12345)) = blockdiag(P_(12345), +1).
   v1.1 used an interior edge of a 3D cubic lattice: N_p = 4.  E depends on N_p*beta only.
   (i) gradient flow from C5 (does the stored value end at a crystal point != C5?), bisection in beta;
   (ii) saddle-node: continuation of the local minimum near C5, smallest Hessian eigenvalue -> 0.
Toy B (alternative reading: a 5-cycle of links): 5 links U_1..U_5 around a pentagonal face, holonomy
   H = U_5 U_4 U_3 U_2 U_1 = C5 initially (U_1 = C5, others I, all crystal points), energy
   (mu/4) sum_k (6 - sum (U_k)_ab^4) + beta (6 - tr H); gradient flow from the stored state.
Also: plaquette counts N_p of mem edges in the v2.0 quadtree complex (squares + triangles + trapezoids).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize

d = 6
C5 = np.zeros((d, d))
perm = [1, 2, 3, 4, 0]          # e_i -> e_{perm(i)}
for i, j in enumerate(perm):
    C5[j, i] = 1.0
C5[5, 5] = 1.0
assert np.isclose(np.linalg.det(C5), 1)


def skew(X):
    return 0.5 * (X - X.T)


def nearest_crystal(U):
    """nearest signed permutation (greedy on |U|, fine near crystal points)"""
    P = np.zeros_like(U)
    A = np.abs(U).copy()
    for _ in range(d):
        a, b = np.unravel_index(np.argmax(A), A.shape)
        P[a, b] = np.sign(U[a, b])
        A[a, :] = -1; A[:, b] = -1
    return P


# ---------------- Toy A ----------------
def flowA(bp, mu=1.0, T=4000.0):
    """bp = N_p * beta"""
    def rhs(t, y):
        U = y.reshape(d, d)
        G = -mu * U ** 3 - bp * np.eye(d)
        return (-U @ skew(U.T @ G)).ravel()
    sol = solve_ivp(rhs, (0, T), C5.ravel(), method='DOP853', rtol=1e-10, atol=1e-12)
    U = sol.y[:, -1].reshape(d, d)
    u, s, vt = np.linalg.svd(U)
    U = u @ vt
    G = -mu * U ** 3 - bp * np.eye(d)
    gnorm = np.linalg.norm(skew(U.T @ G))
    return U, gnorm


def erased_A(bp):
    U, g = flowA(bp)
    P = nearest_crystal(U)
    return (not np.allclose(P, C5)), U, P, g


print("=== Toy A: single link, E = (mu/4)(6 - S4) + (N_p beta)(6 - tr U), mu = 1 ===")
for bp in [0.20, 0.30, 0.32, 0.36, 0.38, 0.40]:
    e, U, P, g = erased_A(bp)
    print(f" N_p*beta = {bp:.3f}: erased = {e}; final nearest crystal = "
          f"{'I' if np.allclose(P, np.eye(d)) else ('C5' if np.allclose(P, C5) else 'other')}; "
          f"||U - C5||_F = {np.linalg.norm(U - C5):.4f}; |grad| = {g:.1e}")
lo, hi = 0.30, 0.40
for _ in range(30):
    mid = 0.5 * (lo + hi)
    if erased_A(mid)[0]:
        hi = mid
    else:
        lo = mid
bpA = 0.5 * (lo + hi)
print(f" gradient-flow erasure threshold: N_p*beta/mu = {bpA:.6f}  ->  beta/mu = {bpA / 4:.6f} for N_p = 4 (v1.1 cubic edge)")
U08, _ = flowA(4 * 0.08)
print(f" bias at beta/mu = 0.08 (N_p = 4): ||U - C5||_F = {np.linalg.norm(U08 - C5):.4f}  (v1.1: 0.606)")

# saddle-node by continuation in exponential coordinates around C5
basis = []
for a in range(d):
    for b in range(a + 1, d):
        X = np.zeros((d, d)); X[a, b] = 1 / np.sqrt(2); X[b, a] = -1 / np.sqrt(2)
        basis.append(X)
basis = np.array(basis)   # orthonormal in Frobenius metric


def EA(x, bp, mu=1.0):
    U = C5 @ expm(np.tensordot(x, basis, 1))
    return mu / 4 * (d - np.sum(U ** 4)) + bp * (d - np.trace(U))


def hess_min(x, bp, h=1e-4):
    n = len(x)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ei[i] = h
            ej = np.zeros(n); ej[j] = h
            H[i, j] = H[j, i] = (EA(x + ei + ej, bp) - EA(x + ei - ej, bp) - EA(x - ei + ej, bp) + EA(x - ei - ej, bp)) / (4 * h * h)
    return np.linalg.eigvalsh(H)[0]


x = np.zeros(15)
bp = 0.0
step = 0.02
last_ok = (0.0, x.copy())
while step > 2e-6:
    trial = bp + step
    res = minimize(EA, last_ok[1], args=(trial,), method='BFGS', options={'gtol': 1e-11})
    if np.linalg.norm(res.x - last_ok[1]) < 0.15 and res.success or (np.linalg.norm(res.x - last_ok[1]) < 0.15):
        bp = trial
        last_ok = (bp, res.x.copy())
    else:
        step /= 2
xs = last_ok[1]
hm = hess_min(xs, last_ok[0])
Ustar = C5 @ expm(np.tensordot(xs, basis, 1))
print(f" saddle-node (local minimum near C5 ceases to exist): N_p*beta/mu ~= {last_ok[0]:.5f} "
      f"(beta/mu = {last_ok[0] / 4:.5f} at N_p = 4); there d_F(U*, C5) = {np.linalg.norm(xs):.4f}, min Hessian eig = {hm:.2e}")
for Np in [2, 3, 4, 5]:
    print(f"   N_p = {Np}: erasure threshold beta/mu = {bpA / Np:.4f} (gradient flow), {last_ok[0] / Np:.4f} (saddle-node)")

# ---------------- Toy B: 5-link loop ----------------
print("\n=== Toy B: pentagon of 5 mem links, Wilson term on the 5-gon holonomy, E_disc on every link ===")


def flowB(beta, mu=1.0, T=4000.0, init='single'):
    if init == 'single':
        Us = [C5] + [np.eye(d)] * 4
    else:  # each link a crystal point, product = C5:  U_k = transpositions-type factors
        # C5 = (12345) = (15)(14)(13)(12) as permutations acting right-to-left; embed each transposition with parity fix
        Us = []
        for (a, b) in [(0, 1), (0, 2), (0, 3), (0, 4)]:
            T_ = np.eye(d); T_[[a, b]] = T_[[b, a]]; T_[5, 5] = -1
            Us.append(T_)
        Us.append(np.eye(d))
        H = Us[4] @ Us[3] @ Us[2] @ Us[1] @ Us[0]
        # adjust: make product equal to C5 by right-multiplying the last link
        Us[4] = C5 @ np.linalg.inv(Us[3] @ Us[2] @ Us[1] @ Us[0])
    y0 = np.concatenate([U.ravel() for U in Us])

    def rhs(t, y):
        U = y.reshape(5, d, d)
        out = []
        H = U[4] @ U[3] @ U[2] @ U[1] @ U[0]
        for k in range(5):
            # gradient of -beta tr(U4 U3 U2 U1 U0) w.r.t. U_k: -beta (A_k^T B_k^T) with H = A_k U_k B_k
            A_ = np.eye(d)
            for j in range(4, k, -1):
                A_ = A_ @ U[j]
            B_ = np.eye(d)
            for j in range(k - 1, -1, -1):
                B_ = B_ @ U[j]
            G = -mu * U[k] ** 3 - beta * (A_.T @ B_.T)
            out.append(-U[k] @ skew(U[k].T @ G))
        return np.concatenate([o.ravel() for o in out])

    sol = solve_ivp(rhs, (0, T), y0, method='DOP853', rtol=1e-10, atol=1e-12)
    U = sol.y[:, -1].reshape(5, d, d)
    H = U[4] @ U[3] @ U[2] @ U[1] @ U[0]
    return U, H


def erased_B(beta, init):
    U, H = flowB(beta, init=init)
    Pk = [nearest_crystal(u) for u in U]
    Hc = Pk[4] @ Pk[3] @ Pk[2] @ Pk[1] @ Pk[0]
    return (not np.allclose(Hc, C5)), H, Hc


for init in ['single', 'spread']:
    for beta in [0.1, 0.2, 0.3, 0.4]:
        e, H, Hc = erased_B(beta, init)
        tag = 'I' if np.allclose(Hc, np.eye(d)) else ('C5' if np.allclose(Hc, C5) else 'other')
        print(f" init={init:6s} beta/mu={beta:.2f}: erased={e}, rounded holonomy = {tag}, ||H - C5||_F = {np.linalg.norm(H - C5):.4f}")
    lo, hi = 0.0, 1.0
    if not erased_B(hi, init)[0]:
        print(f" init={init}: not erased up to beta/mu = 1.0")
        continue
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        if erased_B(mid, init)[0]:
            hi = mid
        else:
            lo = mid
    print(f" init={init}: gradient-flow erasure threshold beta/mu = {0.5 * (lo + hi):.5f}")

# ---------------- plaquette counts in the quadtree complex ----------------
print("\n=== plaquettes per edge in the v2.0 quadtree complex (squares, sibling triangles, trapezoids) ===")
L = 16
p = 4
from collections import Counter, defaultdict
cnt = defaultdict(int)


def E(a, b):
    return tuple(sorted([a, b]))


for z in range(p + 1):
    l = L >> z
    for x in range(l - 1):
        for y in range(l - 1):
            sq = [(x, y, z), (x + 1, y, z), (x + 1, y + 1, z), (x, y + 1, z)]
            for k in range(4):
                cnt[E(sq[k], sq[(k + 1) % 4])] += 1
    if z < p:
        for x in range(l):
            for y in range(l):
                for dx, dy in [(1, 0), (0, 1)]:
                    xx, yy = x + dx, y + dy
                    if xx >= l or yy >= l:
                        continue
                    c1, c2 = (x, y, z), (xx, yy, z)
                    P1, P2 = (x // 2, y // 2, z + 1), (xx // 2, yy // 2, z + 1)
                    if P1 == P2:   # triangle
                        for e in [E(c1, c2), E(c1, P1), E(c2, P1)]:
                            cnt[e] += 1
                    else:          # trapezoid
                        for e in [E(c1, c2), E(c2, P2), E(P2, P1), E(P1, c1)]:
                            cnt[e] += 1
hist = Counter()
for e, c in cnt.items():
    a, b = e
    kind = 'vertical' if a[2] != b[2] else f'horizontal z={"0" if a[2] == 0 else ">0"}'
    hist[(kind, c)] += 1
for k in sorted(hist):
    print(f" {k[0]:18s} N_p = {k[1]}: {hist[k]} edges")
