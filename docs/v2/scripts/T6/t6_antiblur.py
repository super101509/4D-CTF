"""T6 / anti-blur (A07, F28; v2.0 §7 last bullet).
 1. Mexican hat V = lam/4 (|phi|^2-1)^2 in R^d (A = 0): exact P_T(|phi| <= r_b) vs the bound
      P_T(|phi| <= r_b) <= (r_b^d/d) e^{1/2} max(1, sqrt(9 lam/(2T))) exp(-lam (1-r_b^2)^2/(4T)).
 2. Langevin from the blur point phi = 0 reproduces the Gibbs value (stationary sampling).
 3. Mode weights are exp(-F_k/T) (basin free energies), not p_data: Higgs-only energy, symmetric 4-well energy,
    and an energy 'trained' at T0 to match p_data; slow annealing vs rapid quench.
 4. MSE/quasi-convex baselines are off-manifold by construction.
"""
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(5)
lam = 4.0                         # Delta E_blur = lam/4 = 1
rb = 0.5
print("=== 1. P_T(|phi| <= 1/2) for V = lam/4 (|phi|^2-1)^2, lam = %.1f (barrier lam/4 = %.2f, V(1/2) - V(1) = 9 lam/64 = %.4f)" % (lam, lam / 4, 9 * lam / 64))
for d in (1, 2, 4, 8):
    row = []
    for T in (1.0, 0.5, 0.2, 0.1, 0.05):
        f = lambda r: r ** (d - 1) * np.exp(-lam * (r * r - 1) ** 2 / (4 * T))
        num = quad(f, 0, rb, limit=200)[0]
        den = num + quad(f, rb, 1, limit=200)[0] + quad(f, 1, 6, limit=200)[0]
        exact = num / den
        bound = rb ** d / d * np.exp(0.5) * max(1.0, np.sqrt(9 * lam / (2 * T))) * np.exp(-lam * (1 - rb * rb) ** 2 / (4 * T))
        row.append("T=%.2f: %.2e <= %.2e" % (T, exact, bound))
    print("  d=%d: " % d + " | ".join(row))

print("\n=== 2. overdamped Langevin, d=2, from phi = 0, T = 0.1: fraction with |phi| <= 1/2 after burn-in")
T, dt, nch = 0.1, 1e-3, 4000
x = np.zeros((nch, 2)) + 1e-12
for it in range(20000):
    r2 = np.sum(x * x, axis=1, keepdims=True)
    x += -lam * (r2 - 1) * x * dt + np.sqrt(2 * T * dt) * rng.standard_normal(x.shape)
fr = []
for it in range(20000):
    r2 = np.sum(x * x, axis=1, keepdims=True)
    x += -lam * (r2 - 1) * x * dt + np.sqrt(2 * T * dt) * rng.standard_normal(x.shape)
    if it % 200 == 0:
        fr.append(np.mean(np.sqrt(np.sum(x * x, axis=1)) <= rb))
f2 = lambda r: r * np.exp(-lam * (r * r - 1) ** 2 / (4 * T))
ex = quad(f2, 0, rb)[0] / (quad(f2, 0, rb)[0] + quad(f2, rb, 6, limit=200)[0])
print("  Langevin blur fraction %.5f (time-averaged, %d chains) vs Gibbs %.5f" % (np.mean(fr), nch, ex))
ang = np.arctan2(x[:, 1], x[:, 0])
hist = np.histogram(ang, bins=4, range=(-np.pi, np.pi))[0] / nch
print("  angular occupancy of 4 quadrants (Higgs only, isotropic): %s  -> uniform on the circle, no modes selected" % np.round(hist, 3))

print("\n=== 3. basin weights pi_k = exp(-F_k/T)/sum: E = lam/4 (r^2-1)^2 + g(theta) (radial factor cancels exactly)")
th = np.linspace(-np.pi, np.pi, 200001)[:-1]
dth = th[1] - th[0]
centers = np.array([0.0, np.pi / 2, np.pi, -np.pi / 2])
pdata = np.array([0.4, 0.3, 0.2, 0.1])


def basin_weights(gvals, T):
    # basins: sectors between consecutive local maxima of g (decoupled angular gradient flow)
    w = np.exp(-(gvals - gvals.min()) / T)
    lab = np.argmin(np.abs(np.angle(np.exp(1j * (th[:, None] - centers[None, :])))), axis=1)
    return np.array([w[lab == k].sum() for k in range(4)]) / w.sum()


g_sym = -0.3 * np.cos(4 * th)                       # 4 degenerate wells (untrained)
kap0, T0 = 8.0, 0.2
mix = sum(p * np.exp(kap0 * np.cos(th - c)) for p, c in zip(pdata, centers))
g_tr = -T0 * np.log(mix)                            # 'trained' so that exp(-g/T0) = p_data angular mixture
for name, gv in (("symmetric 4-well (untrained)", g_sym), ("trained at T0 = 0.2", g_tr)):
    for T in (0.4, 0.2, 0.1, 0.05, 0.01):
        print("  %-28s T=%.2f: basin weights %s" % (name, T, np.round(basin_weights(gv, T), 4)))
# Laplace check of F_k for the trained energy at T = 0.05
T = 0.05
Fk = []
for k, c in enumerate(centers):
    sel = np.abs(np.angle(np.exp(1j * (th - c)))) < np.pi / 4
    i0 = np.argmin(np.where(sel, g_tr, np.inf))
    gpp = (g_tr[(i0 + 1) % th.size] - 2 * g_tr[i0] + g_tr[i0 - 1]) / dth ** 2
    Fk.append(g_tr[i0] + 0.5 * T * np.log(gpp / (2 * np.pi * T)))
Fk = np.array(Fk); lw = np.exp(-(Fk - Fk.min()) / T); lw /= lw.sum()
print("  Laplace weights exp(-F_k/T) at T=0.05: %s (exact %s)" % (np.round(lw, 4), np.round(basin_weights(g_tr, T), 4)))
print("  rapid quench from T0: deterministic flow keeps the basin labels -> weights stay %s ; slow annealing T->0 -> (1,0,0,0)" %
      np.round(basin_weights(g_tr, T0), 4))

print("\n=== 4. MSE predictor and symmetric quasi-convex energies")
U = np.stack([np.cos(centers), np.sin(centers)], 1)
for w in (np.full(4, 0.25), pdata):
    m = w @ U
    print("  weights %s: MSE output sum_m pi_m u_m = (%.3f, %.3f), |.| = %.3f < 1 -> off the unit circle for every query" % (
        np.round(w, 2), m[0], m[1], np.linalg.norm(m)))

print("\n=== 5. effective blur barrier with mass term alpha (A = alpha I) and coupling stiffness kappa to blurred neighbours (h = 0)")
print("  V_eff(r) = lam/4 (r^2-1)^2 + (alpha + kappa)/2 r^2 ; barrier V_eff(0) - min V_eff = (lam - alpha - kappa)_+^2 / (4 lam)")
lam, T, d = 4.0, 0.1, 2
for ak in (0.0, 1.0, 2.0, 3.0, 4.0, 6.0):
    rr = np.linspace(0, 3, 300001)
    Ve = lam / 4 * (rr ** 2 - 1) ** 2 + ak / 2 * rr ** 2
    bar = Ve[0] - Ve.min()
    f = lambda r: r ** (d - 1) * np.exp(-(lam / 4 * (r * r - 1) ** 2 + ak / 2 * r * r - Ve.min()) / T)
    pb = quad(f, 0, 0.5, limit=200)[0] / (quad(f, 0, 0.5, limit=200)[0] + quad(f, 0.5, 6, limit=200)[0])
    print("  alpha+kappa=%.1f: barrier numeric %.4f formula %.4f | P_T(|phi|<=1/2), T=0.1, d=2: %.2e" % (
        ak, bar, max(lam - ak, 0) ** 2 / (4 * lam), pb))
