"""Chapter 3, Proposition 3.12: O(d)-equivariance of Psi_R and exact zero frustration of flat (pure-gauge,
covariantly constant) configurations when each term uses one common radius; frustration when parent and child
are read with different radii.
Run: OMP_NUM_THREADS=1 python3 -I T3_flatmode.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from T3lib import psi, rand_SO
import T3_pyramid_surge as PS

rng = np.random.default_rng(5)

print("=== Part A: equivariance Psi_R(Q x) = Q Psi_R(x) for Q in O(d) (including det -1) ===")
worst = 0.0
for _ in range(20000):
    d = rng.integers(1, 17)
    Q, _r = np.linalg.qr(rng.standard_normal((d, d)))     # Haar O(d), either determinant
    x = rng.standard_normal(d) * 10 ** rng.uniform(-3, 4)
    R = 10 ** rng.uniform(-2, 2)
    worst = max(worst, np.linalg.norm(psi(Q @ x, R) - Q @ psi(x, R)) / R)
print(f"max |Psi(Qx) - Q Psi(x)| / R over 20000 draws: {worst:.2e}")
# injectivity: Psi_R(a) = U Psi_R(b) <=> a = U b
from T3lib import psi_inv
worst_inv = 0.0
for _ in range(2000):
    a = rng.standard_normal(4) * 10 ** rng.uniform(-2, 2); R = 10 ** rng.uniform(-1, 1)
    worst_inv = max(worst_inv, np.linalg.norm(psi_inv(psi(a, R), R) - a) / np.linalg.norm(a))
print(f"inverse Psi_R^-1(y) = R y / sqrt(R^2 - |y|^2): max relative |Psi^-1(Psi(a)) - a| = {worst_inv:.1e}")

print("\n=== Part B: flat configurations of the 3-level toy (pure gauge links, x_i = g_i xbar, Slot-1 slaved) ===")
d = PS.d


def elastic_energy(X, Uh, Uv0, Uv1, radius_rule):
    """radius_rule: 'zc' (outline: R_{z_c} on parent and child), 'zP' (R_{z_P} on both), 'mixed' (parent R_{z_P}, child R_{z_c})."""
    e = 0.0
    i, j = PS.H[:, 0], PS.H[:, 1]
    a = psi(X[i], PS.R_h[:, None]); b = psi(X[j], PS.R_h[:, None])
    e += 0.5 * np.sum(PS.kap_h * np.sum((a - np.einsum('eab,eb->ea', Uh, b)) ** 2, axis=1))
    zc = PS.Vzc.astype(float)
    Rc = PS.Rz(zc)[:, None]; RP = PS.Rz(zc + 1)[:, None]
    if radius_rule == "zc":
        a = psi(X[PS.Vp], Rc); b = psi(X[PS.Vc], Rc)
    elif radius_rule == "zP":
        a = psi(X[PS.Vp], RP); b = psi(X[PS.Vc], RP)
    else:
        a = psi(X[PS.Vp], RP); b = psi(X[PS.Vc], Rc)
    e += 0.5 * np.sum(PS.kap_v0 * np.sum((a - np.einsum('eab,eb->ea', Uv0, b)) ** 2, axis=1))
    # Slot-1 (reading U): residual y_P - m_P with y_P the flat value 0 (NOT slaved here, to test exact flatness)
    bc = psi(X[PS.Vc], Rc)
    m = np.zeros((PS.NY, d)); np.add.at(m, PS.Vslot, 0.25 * PS.Veps[:, None] * np.einsum('eab,eb->ea', Uv1, bc))
    e += 0.5 * np.sum(PS.c2 * PS.wperp(np.array([1, 1, 1, 1, 2.0]))[:, None] * m ** 2)
    return e


g = np.array([rand_SO(d, rng) for _ in range(PS.NX)])
g1 = np.array([rand_SO(d, rng) for _ in range(PS.NY)])
Uh = np.einsum('eab,ecb->eac', g[PS.H[:, 0]], g[PS.H[:, 1]])
Uv0 = np.einsum('eab,ecb->eac', g[PS.Vp], g[PS.Vc])
Uv1 = np.einsum('eab,ecb->eac', g1[PS.Vslot], g[PS.Vc])
xbar_dir = rng.standard_normal(d); xbar_dir /= np.linalg.norm(xbar_dir)
for r in (0.1, 0.5, 1.0, 3.0, 30.0):
    X = np.einsum('kab,b->ka', g, r * xbar_dir)
    es = {rule: elastic_energy(X, Uh, Uv0, Uv1, rule) for rule in ("zc", "zP", "mixed")}
    print(f"|xbar|={r:5g}: E(common R_zc)={es['zc']:.2e}  E(common R_zP)={es['zP']:.2e}  E(parent R_zP, child R_zc)={es['mixed']:.6e}")

print("\n=== Part C: one vertical pair with Higgs, child at the vacuum |x_c| = 1: inf over the parent of the cell energy ===")
d = 4
for (Ra, Rb) in ((0.5, 0.5), (1.0, 1.0), (0.5, 1.0), (1.0, 0.5), (0.25, 1.0)):
    xc = np.zeros(d); xc[0] = 1.0
    best = np.inf
    for lam in (0.0, 1.0):
        def E(p):
            return 0.5 * 0.4 * np.sum((psi(p, Ra) - psi(xc, Rb)) ** 2) + lam / 4 * (p @ p - 1.0) ** 2
        vals = []
        for s in range(8):
            p0 = rng.standard_normal(d) * 2
            res = minimize(E, p0, method="BFGS", options={"gtol": 1e-13})
            vals.append(res.fun)
        print(f"parent radius {Ra}, child radius {Rb}, lambda={lam}: inf_p E = {min(vals):.6e}"
              f"   (|Psi_child| = {np.linalg.norm(psi(xc, Rb)):.4f} vs parent range R_a = {Ra})")

print("\n=== Part D: maximum-principle sign with mismatched radii (outward force at the larger-norm node) ===")
xi = np.array([1.0, 0.0]); xj = np.array([0.9, 0.0])
for (Ri, Rj) in ((1.0, 1.0), (0.5, 4.0)):
    a, b = psi(xi, Ri), psi(xj, Rj)
    # radial derivative of (1/2)|Psi_Ri(xi) - Psi_Rj(xj)|^2 at xi in direction xi/|xi|
    h = 1e-7
    f = lambda t: 0.5 * np.sum((psi(xi * (1 + t), Ri) - b) ** 2)
    dr = (f(h) - f(-h)) / (2 * h)
    print(f"R_i={Ri}, R_j={Rj}: |x_i|=1 > |x_j|=0.9, d/dr E at x_i = {dr:+.6f} ({'inward (>= 0)' if dr >= 0 else 'OUTWARD force (< 0)'})")
