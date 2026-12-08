"""T6 referee addenda (prints only, writes nothing; memory-light, < 1 min).

A. Lemma 6.3, reading (R-c) (v1.1 Thm 3.7 with head doubling): the child vector in the slot-1
   cell term is the child's FULL field (slot 0 (+) slot 1; base field at z = 0).  Check
   S1 <= 4 R + H on random configurations, H = squared norm of all slot-0 / base fields that
   occur as children; extremal configuration gives (4R + H)/S1 = (Z+1)/Z.
B. Proposition 6.9(iv): at mu_U = 0 on the unfilled 4-ring (b1 = 1), the gauge-invariant loss
   L = tr H_gamma has grad L(x*) = 0, but x* is a saddle of E + beta L for every beta > 0 along the
   flat moduli; the nudged minimiser is displaced by an O(1), beta-independent amount.
C. Theorem 6.10(b) tightness of the lambda_g/(1 + r0^2) term: exact test vector gives
   lambda_tan <= lambda_g + c^2 r0^2 w_max / 2, so lambda_tan / bound -> 1 as r0 -> 0.
D. A07: sharp (non-blurred) Gibbs/Langevin samples from a generic non-convex mixture energy
   without any Higgs term.

Run: OMP_NUM_THREADS=1 python3 -I t6_ref_addenda.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
import hess_lib as hl

rng = np.random.default_rng(20261208)


def rot_to(a, b):
    """rotation in SO(n), n >= 2, taking unit vector a to unit vector b (pi-rotation if b = -a)."""
    n = len(a)
    if a @ b < -1 + 1e-12:
        v = rng.standard_normal(n); v -= (v @ a) * a; v /= np.linalg.norm(v)
        return np.eye(n) - 2 * np.outer(a, a) - 2 * np.outer(v, v)
    s = a + b
    return np.eye(n) - np.outer(s, s) / (1.0 + a @ b) + 2.0 * np.outer(b, a)


def haar_so(n):
    Q, R = np.linalg.qr(rng.standard_normal((n, n)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


# ---------------------------------------------------------------- A
print("=== A. Lemma 6.3 reading (R-c): child vector = child's full field (slot 0 (+) slot 1), head doubling")
EPS = np.array([1.0, -1.0, -1.0, 1.0])          # balanced Haar signs


def rc_config(Z, D1, align, extremal=False):
    """levels z = 0..Z, 4^(Z-z) nodes at level z; base field dim D1; level z >= 1 slots have dim D1*2^(z-1)."""
    full = [rng.standard_normal((4 ** Z, D1))]   # full fields of level-0 nodes (= base fields)
    if extremal:
        full[0] = np.tile(np.eye(D1)[0], (4 ** Z, 1))
    H = (full[0] ** 2).sum()
    S1 = R = 0.0
    for z in range(1, Z + 1):
        D = D1 * 2 ** (z - 1)
        nP = 4 ** (Z - z)
        x0 = np.zeros((nP, D)) if extremal else rng.standard_normal((nP, D)) * rng.uniform(0, 1) ** 2
        y = np.zeros((nP, D))
        for P in range(nP):
            ch = full[-1][4 * P:4 * P + 4]
            if align or extremal:
                v = ch[0] / np.linalg.norm(ch[0])
                Us = [rot_to(EPS[c] * ch[c] / np.linalg.norm(ch[c]), v) for c in range(4)]
            else:
                Us = [haar_so(D) for _ in range(4)]
            m = 0.25 * sum(EPS[c] * Us[c] @ ch[c] for c in range(4))
            y[P] = 2.0 * m if extremal else (1 + rng.uniform(0, 1.2)) * m + rng.standard_normal(D) * rng.uniform(0, 0.5)
            R += ((y[P] - m) ** 2).sum()
        S1 += (y ** 2).sum()
        if z < Z:
            H += (x0 ** 2).sum()                 # slot-0 fields that occur as children
        full.append(np.concatenate([x0, y], axis=1))
    return S1, R, H


ratios = []
for t in range(300):
    Z = int(rng.integers(1, 5)); D1 = int(rng.integers(2, 4))
    S1, R, H = rc_config(Z, D1, align=(t % 2 == 0))
    ratios.append((4 * R + H) / S1)
print("  300 random configurations (Z = 1..4, base dim 2-3, half with Jensen-aligned rotations): "
      "min (4R + H)/S1 = %.4f (lemma: >= 1)" % min(ratios))
for Z in (1, 2, 3, 4):
    S1, R, H = rc_config(Z, 2, align=True, extremal=True)
    print("  extremal configuration Z=%d: (4R + H)/S1 = %.6f (predicted (Z+1)/Z = %.6f)" % (Z, (4 * R + H) / S1, (Z + 1) / Z))

# ---------------------------------------------------------------- B
print("\n=== B. Prop 6.9(iv): unfilled 4-ring, mu_U = 0, lam = 1, alpha = 0 (r0 = 1), c^2 w = 1; L = tr H_gamma")
EDGES = [(0, 1), (1, 2), (2, 3), (3, 0)]


def make_funcs(d):
    B, _ = hl.so_basis(d)
    nso = len(B)

    def unpack(x):
        ph = x[:4 * d].reshape(4, d)
        U = [expm(sum(c * Bk for c, Bk in zip(x[4 * d + e * nso:4 * d + (e + 1) * nso], B))) for e in range(4)]
        return ph, U

    def energy(ph, U):
        E = sum(0.25 * (p @ p - 1) ** 2 for p in ph)
        E += sum(0.5 * np.sum((ph[i] - U[e] @ ph[j]) ** 2) for e, (i, j) in enumerate(EDGES))
        return E

    def hol(U):
        return U[0] @ U[1] @ U[2] @ U[3]

    return B, nso, unpack, energy, hol


for d in (3, 4):
    B, nso, unpack, energy, hol = make_funcs(d)
    x0 = np.zeros(4 * d + 4 * nso)
    x0[:4 * d] = np.tile(np.eye(d)[0], 4)
    ph0, U0 = unpack(x0)
    E0 = energy(ph0, U0)
    A = np.zeros((d, d)); A[1, 2], A[2, 1] = -1.0, 1.0      # generator of rotations in the e1-e2 plane (stabiliser of e0)
    devE, devL = 0.0, 0.0
    for t in np.linspace(0, np.pi, 13):
        U = [expm(t * A), np.eye(d), np.eye(d), np.eye(d)]
        devE = max(devE, abs(energy(ph0, U) - E0))
        devL = max(devL, abs(np.trace(hol(U)) - (d - 2 + 2 * np.cos(t))))
    h = 1e-4
    Ldir = lambda t: np.trace(hol([expm(t * A), np.eye(d), np.eye(d), np.eye(d)]))
    d2L = (Ldir(h) - 2 * Ldir(0) + Ldir(-h)) / h ** 2
    gL = np.zeros_like(x0)
    for k in range(len(x0)):
        e = np.zeros_like(x0); e[k] = 1e-6
        gL[k] = (np.trace(hol(unpack(x0 + e)[1])) - np.trace(hol(unpack(x0 - e)[1]))) / 2e-6
    print("  d=%d: flat curve U_01 = exp(tA): max|E(t)-E(x*)| = %.1e, max|tr H(t) - (d-2+2cos t)| = %.1e ; "
          "|grad L(x*)| = %.1e ; d^2/dt^2 (E + beta L) at t=0 = %.4f * beta" % (d, devE, devL, np.linalg.norm(gL), d2L))
    for beta in (0.1, 0.03, 0.01, -0.1):
        F = lambda x: (lambda ph, U: energy(ph, U) + beta * np.trace(hol(U)))(*unpack(x))
        xs = x0 + 1e-2 * rng.standard_normal(len(x0))
        res = minimize(F, xs, method="BFGS", options={"gtol": 1e-10, "maxiter": 20000})
        ph, U = unpack(res.x)
        Hg = hol(U)
        strain = max(np.linalg.norm(ph[i] - U[e] @ ph[j]) for e, (i, j) in enumerate(EDGES))
        ang = np.degrees(np.arccos(np.clip((np.trace(Hg) - (d - 2)) / 2, -1, 1)))
        print("    beta=%+5.2f: nudged minimiser tr H_gamma = %+.4f (x*: %d) ; E(x_beta)-E(x*) = %+.2e ; max strain %.1e ; "
              "max |phi| dev %.1e ; |grad| %.1e" % (beta, np.trace(Hg), d, energy(ph, U) - E0, strain,
                                                     max(abs(np.linalg.norm(p) - 1) for p in ph), np.linalg.norm(res.jac)))
print("  (for small beta > 0 the minimiser stays on the flat set (E = E(x*), zero strain) but carries a pi-rotation holonomy in the"
      " stabiliser SO(d-1):\n   tr H = d-4 for d = 3, 4, independent of beta; for beta < 0 it stays at tr H = d. x* is a critical point"
      " of E + beta L with grad L(x*) = 0,\n   but a saddle for every beta > 0; for beta = O(1) the minimiser may also leave the flat set)")

# ---------------------------------------------------------------- C
print("\n=== C. Thm 6.10(b): tightness of the lambda_g/(1+r0^2) term (d = 2 => radial + one tangential block)")
V, edges, etype, elayer, plaq, ptype, players, layer, Zl = hl.pyramid(4, 4)
w = np.array([10.0 if t == 'v' else 1.0 for t in etype])
lam_g_target, cU, kappa = 1.0, 1.1, 10.0
mu = 2 * (cU + 1) * lam_g_target
base = [i for i in range(V) if layer[i] == 0]
for r0 in (0.5, 0.2, 0.1, 0.05, 0.02):
    Hm, lam_g = hl.build_hessian(V, edges, plaq, 2, lam=1.0, alpha=1.0 - r0 ** 2, c2=1.0, w=w,
                                 beta=np.ones(len(plaq)), mu=mu, cU=cU, pins_soft=base, kappa=kappa)
    tan = np.r_[np.arange(1, 2 * V, 2), np.arange(2 * V, Hm.shape[0])]   # e1 components of dphi and all Omega coords
    rad = np.arange(0, 2 * V, 2)
    assert np.abs(Hm[np.ix_(rad, tan)]).max() < 1e-12
    lt = np.linalg.eigvalsh(Hm[np.ix_(tan, tan)])[0]
    bound = min(kappa / 2, 10.0 / 2, lam_g / (1 + r0 ** 2))
    upper = lam_g + r0 ** 2 * w.max() / 2
    print("  r0=%.2f: lambda_tan = %.6f | lower bound %.6f | exact-test upper bound %.6f | ratio %.6f <= (1+r0^2)(1+r0^2 w_max/(2 lam_g)) = %.6f" % (
        r0, lt, bound, upper, lt / bound, (1 + r0 ** 2) * (1 + r0 ** 2 * w.max() / (2 * lam_g))))

# ---------------------------------------------------------------- D
print("\n=== D. A07: generic non-convex energy without Higgs term, E(y) = -s^2 ln sum_m p_m exp(-|y-u_m|^2/(2 s^2)), modes on S^1")
U4 = np.array([[1, 0], [0, 1], [-1, 0], [0, -1.0]])
s = 0.35


def Emix(Y, p):
    D2 = ((Y[..., None, :] - U4) ** 2).sum(-1)
    a = -D2 / (2 * s ** 2) + np.log(p)
    amax = a.max(-1)
    return -s ** 2 * (amax + np.log(np.exp(a - amax[..., None]).sum(-1)))


g = np.linspace(-2.5, 2.5, 1001)
GX, GY = np.meshgrid(g, g, indexing="ij")
Y = np.stack([GX, GY], -1)
for p in (np.full(4, 0.25), np.array([0.4, 0.3, 0.2, 0.1])):
    Eg = Emix(Y, p)
    print("  p = %s: E(0) - min E = %.4f ; E is not quasi-convex (E(0) > E(u_1))" % (np.round(p, 2), Eg[500, 500] - Eg.min()))
    for T in ((s ** 2, 0.1, 0.05, 0.02) if p[0] != 0.25 else (0.1, 0.05, 0.02)):
        wgt = np.exp(-(Eg - Eg.min()) / T); wgt /= wgt.sum()
        blur = wgt[GX ** 2 + GY ** 2 <= 0.25].sum()
        ang = np.arctan2(GY, GX)
        occ = [wgt[np.abs(((ang - th + np.pi) % (2 * np.pi)) - np.pi) < np.pi / 4].sum() for th in (0, np.pi / 2, np.pi, -np.pi / 2)]
        print("    T=%.4f%s: Gibbs P(|y| <= 1/2) = %.2e ; mode occupancy %s" % (T, " (= s^2)" if T == s ** 2 else "", blur, np.round(occ, 4)))
# overdamped Langevin from the blurred point y = 0
p = np.full(4, 0.25); T = 0.05; dt = 2e-3; nch = 2000
y = np.zeros((nch, 2)); frac = []
for it in range(15000):
    D2 = ((y[:, None, :] - U4) ** 2).sum(-1)
    a = -D2 / (2 * s ** 2); a -= a.max(1, keepdims=True)
    r = np.exp(a) * p; r /= r.sum(1, keepdims=True)
    grad = y - r @ U4                                     # grad E = sum_m r_m (y - u_m)
    y = y - grad * dt + np.sqrt(2 * T * dt) * rng.standard_normal(y.shape)
    if it >= 5000 and it % 10 == 0:
        frac.append(np.mean((y ** 2).sum(1) <= 0.25))
q = np.arctan2(y[:, 1], y[:, 0])
occ = [np.mean(np.abs(((q - th + np.pi) % (2 * np.pi)) - np.pi) < np.pi / 4) for th in (0, np.pi / 2, np.pi, -np.pi / 2)]
print("  Langevin (2000 chains from y = 0, T = 0.05, equal weights): time-averaged blur fraction %.5f ; final mode occupancy %s ;"
      " MSE predictor = mean of the modes = (0, 0) (100%% blurred by construction)" % (np.mean(frac), np.round(occ, 3)))
