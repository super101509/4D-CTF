"""D17: Theorem 4.2 (spinodal KL-fracture) checks, lambda = 0 as in Thm 4.2(2).
E(Phi,w) = c^2/2 sum_e w_e ||Phi_e - Phi_{e-1}||^2 + mu sum_e KL(wt_e || wt0),  w_e = wmin + dw*wt_e
Reduced (Schur): E_red(w) = c^2 D2 / (2 sum 1/w_e) + mu sum KL.
"""
import numpy as np
from scipy.optimize import brentq
np.set_printoptions(precision=6, suppress=True)
rng = np.random.default_rng(0)

def sig(q): return 1 / (1 + np.exp(-q))
def logit(p): return np.log(p / (1 - p))

# ---- (0) Schur complement (4.3) check with explicit 6x6 frames ----
def corridor_min_energy(w, A_end, c=1.0):
    L = len(w)
    # minimise c^2/2 sum w_e ||X_e - X_{e-1}||^2, X_0 = I, X_L = A_end (gauge-fixed)
    n = L - 1
    K = np.zeros((n, n)); R = np.zeros((n, 36))
    for e in range(L):   # edge between node e and e+1
        i, j = e, e + 1
        for (x, y) in ((i, j), (j, i)):
            if 1 <= x <= L - 1:
                K[x - 1, x - 1] += w[e]
                if 1 <= y <= L - 1:
                    K[x - 1, y - 1] -= w[e]
                else:
                    R[x - 1] += w[e] * (np.eye(6) if y == 0 else A_end).ravel()
    X = np.linalg.solve(K, R)
    nodes = [np.eye(6)] + [X[k].reshape(6, 6) for k in range(n)] + [A_end]
    return 0.5 * c**2 * sum(w[e] * np.linalg.norm(nodes[e + 1] - nodes[e])**2 for e in range(L))

import itertools
def rho(p):
    R = np.zeros((6, 6))
    for i, pi in enumerate(p): R[pi, i] = 1
    sgn = round(np.linalg.det(R[:5, :5])); R[5, 5] = sgn; return R
P3 = rho((1, 2, 0, 3, 4))      # 3-cycle => Delta^2 = 6
A_end = P3                     # P_gamma^T g_req with ||.-I||^2 = 6
D2 = np.linalg.norm(A_end - np.eye(6))**2
for L in (4, 6):
    w = rng.uniform(0.1, 1.0, L)
    print(f"(0) L={L}: numeric E_min = {corridor_min_energy(w, A_end):.12f}, formula c^2 D2/(2 sum 1/w) = {D2/(2*np.sum(1/w)):.12f}")

# ---- (1) self-consistent uniform equilibrium and exact Hessian of E_red ----
def Ered(wt, mu, D2, L, wmin, dw, q0, c=1.0):
    w = wmin + dw * wt
    wt0 = sig(q0)
    KL = wt * np.log(wt / wt0) + (1 - wt) * np.log((1 - wt) / (1 - wt0))
    return c**2 * D2 / (2 * np.sum(1 / w)) + mu * np.sum(KL)

def uniform_eq(mu, x, dw, q0, c=1.0):
    return sig(q0 - dw * c**2 * x / (2 * mu))

def meanzero_eig(mu, x, wmin, dw, q0, c=1.0):
    wt = uniform_eq(mu, x, dw, q0, c)
    w = wmin + dw * wt
    return mu / (dw**2 * wt * (1 - wt)) - c**2 * x / w      # (4.4) bracket, x = D2/L^2


def logsig(q): return -np.logaddexp(0.0, -q)

def instab_margin(mu, x, wmin, dw, q0, c=1.0):
    """>0 iff the mean-zero curvature (4.4) at the self-consistent uniform equilibrium is negative.
    computed in log space: log(c^2 x dw^2 wt(1-wt)) - log(mu w*)"""
    q = q0 - dw * c**2 * x / (2 * mu)
    lw = np.logaddexp(np.log(wmin), np.log(dw) + logsig(q)) if wmin > 0 else np.log(dw) + logsig(q)
    return np.log(c**2 * x * dw**2) + logsig(q) + logsig(-q) - np.log(mu) - lw

def meanzero_eig_safe(mu, x, wmin, dw, q0, c=1.0):
    return -instab_margin(mu, x, wmin, dw, q0, c)

def check_hessian(mu, D2, L, wmin, dw, q0, c=1.0, h=1e-5):
    x = D2 / L**2
    wt = uniform_eq(mu, x, dw, q0, c) * np.ones(L)
    f = lambda v: Ered(v, mu, D2, L, wmin, dw, q0, c)
    g = np.array([(f(wt + h * np.eye(L)[i]) - f(wt - h * np.eye(L)[i])) / (2 * h) for i in range(L)])
    Hm = np.zeros((L, L))
    for i in range(L):
        for j in range(L):
            ei, ej = np.eye(L)[i] * h, np.eye(L)[j] * h
            Hm[i, j] = (f(wt + ei + ej) - f(wt + ei - ej) - f(wt - ei + ej) + f(wt - ei - ej)) / (4 * h * h)
    v = np.zeros(L); v[0], v[1] = 1, -1; v /= np.linalg.norm(v)
    return np.max(np.abs(g)), v @ Hm @ v / dw**2, meanzero_eig(mu, x, wmin, dw, q0, c)

gmax, num, ana = check_hessian(0.1, 6.0, 4, 1e-3, 0.999, 2.0)
print(f"(1) at self-consistent uniform eq.: max|grad E_red| = {gmax:.2e}; mean-zero curvature numeric {num:.6f} vs (4.4) {ana:.6f}")

# ---- (2) onset threshold during annealing vs the explicit Part-4 formula ----
def onset(x, wmin, dw, q0, c=1.0, mu_hi=50.0):
    mus = np.geomspace(mu_hi, 1e-6, 20000)
    vals = np.array([meanzero_eig_safe(m, x, wmin, dw, q0, c) for m in mus])
    neg = np.where(vals < 0)[0]
    if len(neg) == 0:
        return None, None
    k = neg[0]
    mu_c = brentq(lambda m: meanzero_eig_safe(m, x, wmin, dw, q0, c), mus[k], mus[k - 1])
    # restabilisation (lowest mu still unstable)
    k2 = neg[-1]
    mu_r = brentq(lambda m: meanzero_eig_safe(m, x, wmin, dw, q0, c), mus[k2 + 1], mus[k2]) if k2 + 1 < len(mus) else 0.0
    return mu_c, mu_r

def paper_explicit(x, wmin, dw, q0, c=1.0):
    wt0 = sig(q0); w0 = wmin + dw * wt0
    return c**2 * dw**2 * wt0 * (1 - wt0) / w0 * x

print("(2) onset of the mean-zero instability (annealing from large mu) vs explicit formula with prior wt0:")
corr = {'C (L=4,D2=6)': 6 / 16, 'B (L=6,D2=10)': 10 / 36}
for (wmin, wmax, wt0) in [(0.0, 1.0, 0.88), (1e-3, 1.0, 0.88), (1e-3, 1.0, 0.5), (0.01, 1.0, 0.5), (0.1, 1.0, 0.5), (0.1, 1.0, 0.1), (0.05, 1.0, 0.05)]:
    dw = wmax - wmin; q0 = logit(wt0)
    for name, x in corr.items():
        mc, mr = onset(x, wmin, dw, q0)
        pe = paper_explicit(x, wmin, dw, q0)
        if mc is None:
            print(f"   wmin={wmin:<6} wt0={wt0:<5} {name}: NO instability for any mu (explicit formula predicts mu<{pe:.4f})")
        else:
            wtc = uniform_eq(mc, x, dw, q0)
            print(f"   wmin={wmin:<6} wt0={wt0:<5} {name}: true onset mu_c={mc:.4f} (wt*={wtc:.3f}); explicit={pe:.4f}; ratio={mc/pe:.2f}; uniform state re-stabilises below mu={mr:.2e}")

# ---- (3) non-monotonicity in strain at fixed mu ----
print("(3) fixed mu=0.05, wmin=1e-3, wt0=0.88: sign of mean-zero curvature vs per-edge strain x=D2/L^2")
for x in [0.02, 0.05, 0.1, 0.2, 0.375, 0.6, 1.0, 1.5, 2.0, 3.0]:
    ev = meanzero_eig(0.05, x, 1e-3, 0.999, logit(0.88)); evs = meanzero_eig_safe(0.05, x, 1e-3, 0.999, logit(0.88)); assert np.sign(ev) == np.sign(evs)
    print(f"   x={x:<5}: curvature={ev:+.4e} -> {'UNSTABLE' if ev < 0 else 'stable'}")

# ---- (4) ordering by D2/L^2 ----
print("(4) onset mu_c for (L=9,D2=14) vs (L=8,D2=6), and (L=6,D2=14) vs (L=4,D2=6): wmin=1e-3, wt0=0.88")
for (L, D2_) in [(9, 14), (8, 6), (6, 14), (4, 6)]:
    mc, _ = onset(D2_ / L**2, 1e-3, 0.999, logit(0.88))
    print(f"   L={L}, D2={D2_}: x={D2_/L**2:.4f}, mu_c={mc:.4f}, explicit={paper_explicit(D2_/L**2,1e-3,0.999,logit(0.88)):.4f}")
