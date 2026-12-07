"""Check Theorem 4.2: Schur complement (4.3), Hessian (4.4), threshold (4.5) and self-consistency
of the uniform equilibrium (the paper leaves w_* implicit). Generic parameters (paper gives none)."""
import numpy as np
from scipy.optimize import brentq

c, wmin, wmax, wt0 = 1.0, 1e-3, 1.0, 0.9
Dw = wmax - wmin

def E_red(w, D2, mu):
    S = np.sum(1.0 / w)
    wt = (w - wmin) / Dw
    kl = wt * np.log(wt / wt0) + (1 - wt) * np.log((1 - wt) / (1 - wt0))
    return c**2 * D2 / (2 * S) + mu * np.sum(kl)

def hess_fd(f, w, h=1e-5):
    n = len(w); H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            e_i = np.zeros(n); e_i[i] = h
            e_j = np.zeros(n); e_j[j] = h
            H[i, j] = (f(w + e_i + e_j) - f(w + e_i - e_j) - f(w - e_i + e_j) + f(w - e_i - e_j)) / (4 * h * h)
    return H

# (4.3) Schur complement check on a random corridor with random SO(6) links
rng = np.random.default_rng(0)
def rand_so(d):
    Q, R = np.linalg.qr(rng.normal(size=(d, d)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q
L = 5; d = 6
U = [rand_so(d) for _ in range(L)]          # U[e] maps frame k-1 -> k
w = rng.uniform(0.2, 1.5, size=L)
greq = rand_so(d)
P = np.eye(d)
for e in range(L):
    P = U[e] @ P
D2 = np.linalg.norm(P - greq) ** 2
# minimize quadratic energy over interior frames by solving the linear system
# energy = c^2/2 sum_e w_e ||Phi_e - U_e Phi_{e-1}||^2 with Phi_0 = I, Phi_L = greq
n_int = L - 1
A = np.zeros((n_int * d, n_int * d)); b = np.zeros((n_int * d, d))
def blk(i):
    return slice(i * d, (i + 1) * d)
for e in range(L):          # edge e connects k=e (tail) to k=e+1 (head)
    k0, k1 = e, e + 1
    we = w[e]
    # term we*||Phi_{k1} - U_e Phi_{k0}||^2
    if 1 <= k1 <= n_int:
        A[blk(k1 - 1), blk(k1 - 1)] += we * np.eye(d)
    if 1 <= k0 <= n_int:
        A[blk(k0 - 1), blk(k0 - 1)] += we * U[e].T @ U[e]
    if 1 <= k1 <= n_int and 1 <= k0 <= n_int:
        A[blk(k1 - 1), blk(k0 - 1)] -= we * U[e]
        A[blk(k0 - 1), blk(k1 - 1)] -= we * U[e].T
    if k0 == 0 and 1 <= k1 <= n_int:
        b[blk(k1 - 1)] += we * U[e] @ np.eye(d)
    if k1 == L and 1 <= k0 <= n_int:
        b[blk(k0 - 1)] += we * U[e].T @ greq
Phi = np.linalg.solve(A, b)
frames = [np.eye(d)] + [Phi[blk(i)] for i in range(n_int)] + [greq]
Es = 0.5 * c**2 * sum(w[e] * np.linalg.norm(frames[e + 1] - U[e] @ frames[e]) ** 2 for e in range(L))
print("(4.3) numeric min E_s =", Es, " formula =", c**2 * D2 / (2 * np.sum(1 / w)))

# (4.4) Hessian on mean-zero subspace at a uniform point
for L, D2, mu in [(4, 6.0, 0.05), (6, 10.0, 0.05)]:
    wst = 0.5
    wvec = np.full(L, wst)
    H = hess_fd(lambda x: E_red(x, D2, mu), wvec)
    Pm = np.eye(L) - np.ones((L, L)) / L
    ev = np.linalg.eigvalsh(Pm @ H @ Pm)
    wts = (wst - wmin) / Dw
    pred = mu / (Dw**2 * wts * (1 - wts)) - c**2 * D2 / (L**2 * wst)
    ones = np.ones(L) / np.sqrt(L)
    print(f"(4.4) L={L}: mean-zero eigs {np.round(ev[ev.argsort()][1:],6)} vs predicted {pred:.6f};"
          f" uniform-mode curvature {ones @ H @ ones:.6f} (KL part only = {mu / (Dw**2 * wts * (1 - wts)):.6f})")

# Self-consistent uniform equilibrium: logit(wt*) = logit(wt0) - Dw * c^2 D2 / (2 L^2 mu)
def eq_wt(x, mu):
    lg = np.log(wt0 / (1 - wt0)) - Dw * x / mu
    return 1 / (1 + np.exp(-lg))

def margin(x, mu):
    wts = eq_wt(x, mu); ws = wmin + Dw * wts
    mu_spin = 2 * x * Dw**2 * wts * (1 - wts) / ws   # c^2 (Dw)^2 wt(1-wt) D2/(w L^2) with x = c^2 D2 /(2L^2)
    return mu - mu_spin                               # < 0 => unstable

print("\nSelf-consistent instability (mu - mu_spin(w*(mu))) for corridors of Torture Test 1:")
for name, D2, L in [("C (L=4, D2=6)", 6.0, 4), ("B (L=6, D2=10)", 10.0, 6)]:
    x = c**2 * D2 / (2 * L**2)
    mus = np.geomspace(0.4, 0.005, 60)
    m = np.array([margin(x, mu) for mu in mus])
    idx = np.where(m < 0)[0]
    first = mus[idx[0]] if len(idx) else None
    naive = c**2 * Dw**2 * wt0 * (1 - wt0) / (wmin + Dw * wt0) * D2 / L**2
    print(f"  {name}: first unstable mu on anneal grid = {first}; naive w0-substituted threshold = {naive:.4f}")

print("\nNon-monotonicity in strain x = c^2 D2/(2L^2) at fixed mu=0.05:")
for x in [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]:
    print(f"  x={x:5.2f}  wt*={eq_wt(x, 0.05):.4f}  unstable={margin(x, 0.05) < 0}")
