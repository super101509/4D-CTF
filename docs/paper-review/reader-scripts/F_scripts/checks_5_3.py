"""Independent sanity checks for 4D-CTF v1.1 Sections 5.3-5.4 (reader F).

Each check is self-contained and prints a short line. These are plausibility checks of
formulas / reported numbers, not reproductions of the paper's (unpublished) scripts.
"""
import numpy as np
from math import comb

rng = np.random.default_rng(0)

# ---------------------------------------------------------------------------
# 1. HRR (circular convolution) swap error for M = 10 bindings vs dimension d.
#    Paper (Prop 5.13 test): 59.7 % (d=16) ... 4.6 % (d=128).
# ---------------------------------------------------------------------------
def cconv(a, b):
    return np.real(np.fft.ifft(np.fft.fft(a) * np.fft.fft(b)))

def involution(a):
    return np.concatenate(([a[0]], a[:0:-1]))

def hrr_swap_error(d, M=10, trials=4000):
    errs = 0
    for _ in range(trials):
        R = rng.normal(0, 1 / np.sqrt(d), (M, d))
        F = rng.normal(0, 1 / np.sqrt(d), (M, d))
        phi = sum(cconv(R[m], F[m]) for m in range(M))
        q = rng.integers(M)
        fhat = cconv(phi, involution(R[q]))
        scores = F @ fhat
        errs += int(np.argmax(scores) != q)
    return errs / trials

for d in (16, 32, 64, 128):
    print(f"[1] HRR M=10 d={d:4d}: retrieval (swap) error = {100*hrr_swap_error(d):.1f} %")

# ---------------------------------------------------------------------------
# 2. Modern-Hopfield marginal potential Phi_MH and the reported coercivity values
#    {0.883, 0.384, 40.884, 4900.884} at ||phi_Q|| in {0,1,10,100}.
#    Hypothesis: gamma_q = 1, unit-norm keys, query ray aligned with one key,
#    large beta_h, value term ~ constant.  Then Phi(t) ~ t^2/2 - t + C.
# ---------------------------------------------------------------------------
for t, rep in zip((0, 1, 10, 100), (0.883, 0.384, 40.884, 4900.884)):
    print(f"[2] t={t:3d}: t^2/2 - t + 0.884 = {t*t/2 - t + 0.884:10.3f}   reported {rep}")

def phi_mh(phiQ, phiV, K, V, gq, ah, bh):
    s = K @ phiQ - 0.5 * ah * np.sum((phiV - V) ** 2, axis=1)
    m = np.max(bh * s)
    lse = (m + np.log(np.sum(np.exp(bh * s - m)))) / bh
    Phi0 = np.max(np.sum(K ** 2, axis=1)) / (2 * gq) + np.log(len(K)) / bh
    return 0.5 * gq * phiQ @ phiQ - lse + Phi0

# random check of the lower bound (5.8) and nonnegativity
worst = np.inf
for _ in range(20000):
    Mep, dq, dv = 50, 8, 4
    K = rng.normal(size=(Mep, dq)) * rng.uniform(0.1, 3)
    V = rng.normal(size=(Mep, dv))
    gq, ah, bh = rng.uniform(0.1, 3), rng.uniform(0.1, 3), 10 ** rng.uniform(-2, 2)
    pq = rng.normal(size=dq) * 10 ** rng.uniform(-2, 2)
    pv = rng.normal(size=dv) * 10 ** rng.uniform(-2, 2)
    val = phi_mh(pq, pv, K, V, gq, ah, bh)
    lb = np.min(0.5 * gq * np.sum((pq - K / gq) ** 2, axis=1) + 0.5 * ah * np.sum((pv - V) ** 2, axis=1))
    worst = min(worst, val - lb)
print(f"[2] min over 20000 random draws of Phi_MH - RHS(5.8) = {worst:.3e} (should be >= 0)")

# gate equilibrium: d/dg [g Phi + mu KL(g||g0)] = 0  ->  logit g = logit g0 - Phi/mu
g0, mu, Phi = 0.3, 0.5, 2.0
logit = lambda x: np.log(x / (1 - x))
g_eq = 1 / (1 + np.exp(-(logit(g0) - Phi / mu)))
gg = np.linspace(1e-6, 1 - 1e-6, 200001)
F = gg * Phi + mu * (gg * np.log(gg / g0) + (1 - gg) * np.log((1 - gg) / (1 - g0)))
print(f"[2] gate equilibrium analytic {g_eq:.6f} vs numeric argmin {gg[np.argmin(F)]:.6f} (<= g_prior={g0})")

# ---------------------------------------------------------------------------
# 3. Theorem 5.15(i): Delta E_blur = (lam - a)^2 / (4 lam), r* = sqrt(1 - a/lam)
# ---------------------------------------------------------------------------
for lam, A in ((2.0, np.diag([0.3, 0.7, 1.1])), (1.0, np.zeros((3, 3))), (3.0, np.diag([-0.5, 0.2, 2.5]))):
    a = np.min(np.linalg.eigvalsh(A))
    V = lambda x: lam / 4 * (x @ x - 1) ** 2 + 0.5 * x @ A @ x
    # numerical global min by multistart gradient descent
    best = np.inf
    for _ in range(200):
        x = rng.normal(size=3)
        for _ in range(3000):
            g = lam * (x @ x - 1) * x + A @ x
            x = x - 0.02 * g
        best = min(best, V(x))
    print(f"[3] lam={lam}, lmin(A)={a:+.2f}: V(0)-min V numeric={0.25*lam-best:.6f}, formula={(lam-a)**2/(4*lam):.6f}")

# ---------------------------------------------------------------------------
# 4. Theorem 5.15(ii): Gibbs invariance under skew G (Bohr-van Leeuwen); check the
#    divergence identity tr(M^-1 G) = 0 and v^T G^T v = 0 for random SPD M, skew G.
# ---------------------------------------------------------------------------
n = 6
Mm = rng.normal(size=(n, n)); Mm = Mm @ Mm.T + n * np.eye(n)
G = rng.normal(size=(n, n)); G = G - G.T
v = rng.normal(size=n)
Minv = np.linalg.inv(Mm)
print(f"[4] tr(M^-1 G) = {np.trace(Minv @ G):.2e};  (M^-1 G v)^T M v = {(Minv @ G @ v) @ (Mm @ v):.2e}")

# ---------------------------------------------------------------------------
# 5. E5 frustration example: R_curv = ||H - I||_F^2 = 2(d - tr H) for rho(sigma) in SO(6)
# ---------------------------------------------------------------------------
def rho(perm):
    k = len(perm)
    P = np.zeros((k, k))
    for i, j in enumerate(perm):
        P[j, i] = 1.0
    return np.block([[P, np.zeros((k, 1))], [np.zeros((1, k)), np.array([[np.linalg.det(P)]])]])

for name, perm in (("transposition (01)", [1, 0, 2, 3, 4]), ("3-cycle (012)", [1, 2, 0, 3, 4]),
                   ("(01)(23)", [1, 0, 3, 2, 4]), ("5-cycle", [1, 2, 3, 4, 0])):
    H = rho(perm)
    kerdim = 6 - np.linalg.matrix_rank(H - np.eye(6))
    print(f"[5] {name:18s}: ||H-I||_F^2 = {np.sum((H-np.eye(6))**2):.1f}, dim ker(H-I) = {kerdim}")

# ---------------------------------------------------------------------------
# 6. GFRB: 250 noisy Rodrigues transpositions in SO(M+1), M=10, +-8 deg jitter,
#    with vs without discrete regeneration (idealised as projection to nearest
#    signed permutation after each write).  Paper: 100/100 with, 61/100 without.
# ---------------------------------------------------------------------------
def rodrigues(a, b, th):
    return np.eye(len(a)) + np.sin(th) * (np.outer(a, b) - np.outer(b, a)) + (np.cos(th) - 1) * (np.outer(a, a) + np.outer(b, b))

from scipy.optimize import linear_sum_assignment

def nearest_signed_perm(U):
    cost = -np.abs(U)
    r, c = linear_sum_assignment(cost)
    P = np.zeros_like(U)
    P[r, c] = np.sign(U[r, c])
    return P

def gfrb_trial(M=10, nswap=250, jit_deg=8.0, regen=True, axis_noise=0.0):
    d = M + 1
    U = np.eye(d)
    P_true = np.eye(d)
    for _ in range(nswap):
        i, j = rng.choice(M, 2, replace=False)
        a = np.zeros(d); a[i] = 1; a[j] = -1; a /= np.sqrt(2)
        b = np.zeros(d); b[-1] = 1
        R_exact = rodrigues(a, b, np.pi)
        th = np.pi + np.deg2rad(rng.uniform(-jit_deg, jit_deg))
        an = a + axis_noise * rng.normal(size=d); an[-1] = 0; an /= np.linalg.norm(an)
        U = U @ rodrigues(an, b, th)
        P_true = P_true @ R_exact
        if regen:
            U = nearest_signed_perm(U)
    return np.allclose(nearest_signed_perm(U), P_true)

for regen in (True, False):
    ok = sum(gfrb_trial(regen=regen) for _ in range(100))
    print(f"[6] GFRB M=10, 250 swaps, +-8 deg angle jitter, regen={regen}: {ok}/100 exact")
for an in (0.05,):
    ok = sum(gfrb_trial(regen=False, axis_noise=an) for _ in range(100))
    print(f"[6] GFRB no regen, +-8 deg + axis noise {an}: {ok}/100 exact")

# ---------------------------------------------------------------------------
# 7. Coarse-summary routing (Thm 5.10 / Prop 5.13): binary subtree decision with
#    summary = M^-1/2 sum k_m ; query = k_1 ; distractor summary independent.
# ---------------------------------------------------------------------------
def route_acc(dz, M, ndistr=1, trials=20000):
    ok = 0
    for _ in range(trials):
        K = rng.normal(size=(M, dz)); K /= np.linalg.norm(K, axis=1, keepdims=True)
        S = K.sum(0) / np.sqrt(M)
        q = K[0]
        good = q @ S
        bad = max((q @ (lambda Kd: Kd.sum(0) / np.sqrt(M))(rng.normal(size=(M, dz)) / np.sqrt(dz))) for _ in range(ndistr))
        ok += good > bad
    return ok / trials

for dz, M in ((8, 16), (128, 16), (128, 32)):
    print(f"[7] routing d_z={dz:4d}, M_act={M:3d}: binary-decision accuracy = {100*route_acc(dz, M):.1f} %")

# ---------------------------------------------------------------------------
# 8. Theorem 5.14(iv): r_bound = unique positive root of lam r (r^2 - r0^2) = Fmax
# ---------------------------------------------------------------------------
lam, r0, Fmax = 1.0, 1.0, 0.3
roots = np.roots([lam, 0, -lam * r0 ** 2, -Fmax])
print(f"[8] roots of lam r(r^2-r0^2)=Fmax: {np.round(roots, 4)} -> unique positive real root(s): "
      f"{[round(float(np.real(x)),4) for x in roots if abs(np.imag(x))<1e-12 and np.real(x)>0]}")

# ---------------------------------------------------------------------------
# 9. Theorem 5.12(i): bit-count. Dyck-4, depth 12 -> 24 bits; depth 20 -> 40 bits.
#    single SO(d) matrix at b bits: crude count b*d^2 bits.
# ---------------------------------------------------------------------------
for D in (12, 20):
    print(f"[9] Dyck-4 depth {D}: Myhill-Nerode lower bound = {D*np.log2(4):.0f} bits")
print(f"[9] SO(6) manifold dimension = {comb(6,2)}; SO(11) = {comb(11,2)}")
