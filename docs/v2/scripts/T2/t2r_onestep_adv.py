"""Referee check (chapter 2, Proposition 2.14 and Lemma 2.13): adversarial test of the one-step certificate
WITH an adversarial off-manifold factor.

The theorist's t2_onestep_check.py varies only the rotation direction in its adversarial part (the off-manifold
factor H is random or absent).  Here the adversary chooses BOTH the direction Omega_hat and the symmetric
off-manifold direction G (X = Q H, H = (I + delta G)^{1/2}, ||G||_F = 1, so ||X^T X - I||_F = delta exactly),
for Gram defects delta from 1e-5 up to 3e-2 (far above delta_inv, to make the o_k and p_k terms dominant).

The bound is re-implemented from the formulas PRINTED in Proposition 2.14 (no import of the theorist's code):
  f = d/(1+sqrt(1-d')), e = d'/(1+sqrt(1-d')), M = sqrt(1+d'),  m = min(S^2, D/2),  a = h mu sqrt(m),
  o = 4 h mu M^3 f,  n = a + o,  th = n/sqrt2,  tau = sqrt(1+th^4/4),  t = n^3/12,  p = (f/e)(-ln(1-e tau)),
  Psi = sqrt(max(0, S^2 - 2 h mu S gamma(S) + h^2 mu^2 m)),  S1 = Psi + t + o + p,
  D1 = min((sqrt D + sqrt2 (t+o+p))^2, 2 S1^2),  dY = tau^2 d + n^4/(8 sqrt2),  dY' = tau^2 d' + th^4/4,
  (d1, d1') = N^m(dY, dY'),  N(a, b) = (a b (3+b)/4, b^2 (3+b)/4).
Checked quantities (all must be <= 0, resp. ratios <= 1):
  s1 - S1,  Delta4(Q1) - D1,  ||X1^T X1 - I||_F - d1,  ||X1^T X1 - I||_2 - d1',
  budget ratio  d_F(Q1, Q exp(A_hat)) / (t + o + p)   (isolates Lemmas 2.11(c), 2.12(b), 2.13(b)(d)).
Also: adversarial ratio for Lemma 2.13(d) alone and for Lemma 2.13(b) alone.
Run: OMP_NUM_THREADS=1 python3 -I t2r_onestep_adv.py   (prints only; about 2-3 minutes)
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

SQ2 = np.sqrt(2.0)
MU = 8.0
rng = np.random.default_rng(2024)


def g(p):
    return SQ2 * (np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2)


def gam(s):
    return g(s / SQ2)


def skew(M):
    return 0.5 * (M - M.T)


def polar(X):
    U, _, Vt = np.linalg.svd(X)
    return U @ Vt


def dF(U, V=None):
    W = U if V is None else U.T @ V
    w = np.linalg.eigvals(W)
    return float(np.sqrt(np.sum(np.angle(w) ** 2)))


def Delta4(X):
    return X.shape[0] - float(np.sum(X ** 4))


def t2ns(X, h, m=1):
    d = X.shape[0]
    I = np.eye(d)
    A = h * MU * skew(X.T @ X ** 3)
    Y = X @ (I + A + 0.5 * A @ A)
    for _ in range(m):
        Y = 0.5 * Y @ (3 * I - Y.T @ Y)
    return Y


def bound(S, D, dl, dl2, h, m=1):
    f = dl / (1 + np.sqrt(1 - dl2))
    e = dl2 / (1 + np.sqrt(1 - dl2))
    M = np.sqrt(1 + dl2)
    mm = min(S * S, D / 2)
    a = h * MU * np.sqrt(mm)
    o = 4 * h * MU * M ** 3 * f
    n = a + o
    th = n / SQ2
    tau = np.sqrt(1 + th ** 4 / 4)
    t = n ** 3 / 12
    assert e * tau < 1
    p = (f / e) * (-np.log1p(-e * tau)) if e > 0 else f * tau
    Psi = np.sqrt(max(0.0, S * S - 2 * h * MU * S * gam(S) + h * h * MU * MU * mm))
    S1 = Psi + t + o + p
    D1 = min((np.sqrt(D) + SQ2 * (t + o + p)) ** 2, 2 * S1 * S1)
    dY = tau ** 2 * dl + n ** 4 / (8 * SQ2)
    dY2 = tau ** 2 * dl2 + th ** 4 / 4
    assert 1 + dY2 < 3
    for _ in range(m):
        dY, dY2 = 0.25 * dY * dY2 * (3 + dY2), 0.25 * dY2 * dY2 * (3 + dY2)
    return S1, D1, dY, dY2, t + o + p


def unpack(x, d):
    k = d * (d - 1) // 2
    Om = np.zeros((d, d))
    Om[np.triu_indices(d, 1)] = x[:k]
    Om = Om - Om.T
    nO = np.linalg.norm(Om)
    if nO < 1e-12:
        return None, None
    G = np.zeros((d, d))
    G[np.triu_indices(d)] = x[k:]
    G = 0.5 * (G + G.T)
    nG = np.linalg.norm(G)
    if nG < 1e-12:
        return None, None
    return Om / nO, G / nG


def make_X(Om, G, s, delta):
    Q = expm(s * Om)
    w, V = np.linalg.eigh(np.eye(Om.shape[0]) + delta * G)
    H = (V * np.sqrt(w)) @ V.T
    return Q, Q @ H


def evaluate(x, d, s, h, delta, m=1):
    Om, G = unpack(x, d)
    if Om is None:
        return None
    Q, X = make_X(Om, G, s, delta)
    s0, D0 = dF(Q), Delta4(Q)
    Gr = X.T @ X - np.eye(d)
    dl, dl2 = np.linalg.norm(Gr), np.linalg.norm(Gr, 2)
    X1 = t2ns(X, h, m)
    Q1 = polar(X1)
    if np.linalg.det(Q1) < 0:
        return dict(bad=True)
    G1 = X1.T @ X1 - np.eye(d)
    S1, D1, d1, d12, budget = bound(s0, D0, dl, dl2, h, m)
    Ahat = h * MU * skew(Q.T @ Q ** 3)
    act_budget = dF(Q1, Q @ expm(Ahat))
    return dict(bad=False, vS=dF(Q1) - S1, vD=Delta4(Q1) - D1, vd=np.linalg.norm(G1) - d1,
                vd2=np.linalg.norm(G1, 2) - d12, rb=act_budget / budget,
                rd=(np.linalg.norm(G1) / d1 if d1 > 1e-12 else 0.0),   # ratio only where d1 is above roundoff
                s0=s0, S1=S1)


def adversary(key, d, s, h, delta, m=1, restarts=2, maxiter=1200, sign=+1):
    """maximise sign * evaluate(...)[key] with Nelder-Mead over (direction, off-manifold direction)."""
    k = d * (d - 1) // 2
    nx = k + d * (d + 1) // 2

    def obj(x):
        r = evaluate(x, d, s, h, delta, m)
        if r is None or r['bad']:
            return 1e3
        return -sign * r[key]

    best = -np.inf
    for r_ in range(restarts):
        x0 = rng.standard_normal(nx)
        if r_ == 0:
            x0[:k] = 0.0
            x0[0] = 1.0                      # coordinate-plane start (the weakest radial direction)
        res = minimize(obj, x0, method='Nelder-Mead',
                       options={'maxiter': maxiter, 'xatol': 1e-9, 'fatol': 1e-14})
        best = max(best, -res.fun)
    return sign * best


# ------------------------------------------------------------------ 1. random sweep
print("=== 1. random sweep: X = Q H, ||X^T X - I||_F = delta (exact), d in 3..12 ===")
worst = dict(vS=-np.inf, vD=-np.inf, vd=-np.inf, vd2=-np.inf, rb=-np.inf, rd=-np.inf)
cnt = 0
for trial in range(3000):
    d = int(rng.choice([3, 4, 5, 6, 8, 12]))
    s = rng.uniform(0.0, 0.9684)
    h = rng.uniform(0.0005, 0.0624)
    delta = float(rng.choice([1e-5, 1e-4, 1e-3, 1e-2, 3e-2]))
    m = int(rng.choice([1, 2]))
    k = d * (d - 1) // 2
    x = rng.standard_normal(k + d * (d + 1) // 2)
    if trial % 3 == 0:
        x[:k] = 0.0
        x[int(rng.integers(k))] = 1.0       # coordinate plane
    r = evaluate(x, d, s, h, delta, m)
    if r is None or r['bad']:
        continue
    cnt += 1
    for key in worst:
        worst[key] = max(worst[key], r[key])
print(f"{cnt} states (s <= 0.9684, h in [0.0005, 0.0624], delta in {{1e-5..3e-2}}, m in {{1,2}}):")
print(f"   max [s1 - S1] = {worst['vS']:+.3e};  max [Delta4(Q1) - D1] = {worst['vD']:+.3e}")
print(f"   max [dperp_F(X1) - d1] = {worst['vd']:+.3e};  max [dperp_2(X1) - d1'] = {worst['vd2']:+.3e}")
print(f"   max budget ratio d_F(Q1, Q e^Ahat)/(t+o+p) = {worst['rb']:.4f};  max dperp_F(X1)/d1 (d1 > 1e-12) = {worst['rd']:.4f}")

# ------------------------------------------------------------------ 2. adversarial
print("\n=== 2. adversarial (Nelder-Mead over direction AND off-manifold factor) ===")
cases = [(0.05, 0.0624), (0.3, 0.045), (0.6, 0.015), (0.9, 0.007), (0.968, 0.0025), (0.968, 0.0624)]
gS, gB, gD, gd = -np.inf, -np.inf, -np.inf, -np.inf
for d in [3, 4, 6]:
    for delta in [1e-5, 1e-3, 3e-2]:
        row = []
        for (s, h) in cases:
            it = 1200 if d < 6 else 900
            vS = adversary('vS', d, s, h, delta, maxiter=it)
            rb = adversary('rb', d, s, h, delta, maxiter=it)
            gS, gB = max(gS, vS), max(gB, rb)
            row.append(f"({s},{h}): {vS:+.2e} / {rb:.3f}")
        print(f"d={d} delta={delta:.0e}  max[s1-S1] / max budget ratio:  " + "; ".join(row))
for d in [3, 4]:
    for delta in [1e-3, 3e-2]:
        for (s, h) in [(0.3, 0.045), (0.968, 0.0624)]:
            gD = max(gD, adversary('vD', d, s, h, delta, maxiter=800))
            gd = max(gd, adversary('rd', d, s, h, delta, maxiter=800))
print(f"overall adversarial: max [s1 - S1] = {gS:+.3e};  max budget ratio = {gB:.4f};"
      f"  max [Delta4(Q1) - D1] = {gD:+.3e};  max dperp_F(X1)/d1 = {gd:.4f}")
for m in [2]:
    v = max(adversary('vS', 4, s, h, 3e-2, m=m, maxiter=800) for (s, h) in [(0.3, 0.045), (0.968, 0.0624)])
    print(f"m = {m} NS iterations, d = 4, delta = 3e-2: max [s1 - S1] = {v:+.3e}")

# ------------------------------------------------------------------ 3. Lemma 2.13(d) and 2.13(b) in isolation
print("\n=== 3. Lemma 2.13(d) (polar perturbation) and 2.13(b) (generator), adversarial ===")


def lem_d(x, d, delta, nA):
    k = d * (d - 1) // 2
    Om, G = unpack(x, d)
    if Om is None:
        return -1.0
    A = nA * Om
    T = np.eye(d) + A + 0.5 * A @ A
    w, V = np.linalg.eigh(np.eye(d) + delta * G)
    H = (V * np.sqrt(w)) @ V.T
    dl, dl2 = delta, delta * np.linalg.norm(G, 2)
    f = dl / (1 + np.sqrt(1 - dl2))
    e = dl2 / (1 + np.sqrt(1 - dl2))
    Tn = np.linalg.norm(T, 2)
    b = (f / e) * (-np.log1p(-e * Tn))
    return dF(polar(T), polar(H @ T)) / b


def lem_b(x, d, delta, s):
    Om, G = unpack(x, d)
    if Om is None:
        return -1.0
    Q, X = make_X(Om, G, s, delta)
    dl2 = delta * np.linalg.norm(G, 2)
    f = delta / (1 + np.sqrt(1 - dl2))
    M = np.sqrt(1 + dl2)
    lhs = np.linalg.norm(skew(X.T @ X ** 3) - skew(Q.T @ Q ** 3))
    return lhs / (4 * M ** 3 * f)


for d in [3, 4]:
    nx = d * (d - 1) // 2 + d * (d + 1) // 2
    bd, bb = 0.0, 0.0
    for delta in [1e-5, 1e-2, 0.2]:
        for nA in [0.05, 0.5, 1.5]:
            for _ in range(2):
                res = minimize(lambda x: -lem_d(x, d, delta, nA), rng.standard_normal(nx), method='Nelder-Mead',
                               options={'maxiter': 1500, 'xatol': 1e-10, 'fatol': 1e-14})
                bd = max(bd, -res.fun)
        for s in [0.0, 0.5, 0.968]:
            res = minimize(lambda x: -lem_b(x, d, delta, s), rng.standard_normal(nx), method='Nelder-Mead',
                           options={'maxiter': 1500, 'xatol': 1e-10, 'fatol': 1e-14})
            bb = max(bb, -res.fun)
    print(f"d={d}: max ratio Lemma 2.13(d) = {bd:.4f} (<= 1);  max ratio Lemma 2.13(b) = {bb:.4f} (<= 1)")
