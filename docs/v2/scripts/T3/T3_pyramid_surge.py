"""Chapter 3, Theorem 3.5 / Proposition 3.8: 3-level toy pyramid (4x4 -> 2x2 -> 1) with mem fibre d,
saturated horizontal + vertical Slot-0 couplings (Psi_{R_z}, Psi_{R_zc} on parent and child), Scheme 5A for Slot-1,
crystal potential on every link, under 100x amplitude surges and adversarial forcing.

Variants
  A  v2.0: saturated, 5A (Slot-1 parent slaved => wavelet term identically 0)
  B  unsaturated (Psi = id), 5A
  C  saturated Slot-0/horizontal, NO 5A, Slot-1 parent dynamical and UNsaturated in its wavelet term
     (mass alpha1 > 0, coarse horizontal Slot-1 links, kicked by the surge)
  D  as C but the Slot-1 parent value enters SATURATED (reading S)
Calibration: c^2 = 1, w0 = w_perp0 = 0.1, R0 = 1, mu = 8 => eps_max = c^2 w0 R0^2 / mu = 0.0125 for every class.
Run: OMP_NUM_THREADS=1 python3 -I T3_pyramid_surge.py            (all variants, about 6 min single-threaded)
  or OMP_NUM_THREADS=1 python3 -I T3_pyramid_surge.py A B        (then: ... C D; about 3 min each)
Each (variant, seed) run seeds its own generator, so a subset prints exactly the same lines for those variants.
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from T3lib import (psi, skew, expm_skew, dF, grad_disc, rand_signed_perm_plus, s_minus, EPS_PROV, SQ2,
                   nearest_crystal)

d = 4
c2, w0, wp0, R0, mu, eta = 1.0, 0.1, 0.1, 1.0, 8.0, 1.0
lam, r0 = 1.0, 1.0
EPSMAX = c2 * w0 * R0 ** 2 / mu
Rz = lambda z: R0 * 2.0 ** (-z)
wpar = lambda z: w0 * 4.0 ** z
wperp = lambda z: wp0 * 4.0 ** z
mass = lambda z: 4.0 ** z
gam = lambda z: 1.0 * 4.0 ** z

# ---------------------------------------------------------------- geometry
L = 4
lev0 = np.arange(16).reshape(4, 4)
lev1 = 16 + np.arange(4).reshape(2, 2)
apex = 20
NX = 21
zof = np.array([0] * 16 + [1] * 4 + [2])
H = []                                          # horizontal edges (i, j, z)
for g, z in ((lev0, 0), (lev1, 1)):
    n = g.shape[0]
    for a in range(n):
        for b in range(n):
            if a + 1 < n: H.append((g[a, b], g[a + 1, b], z))
            if b + 1 < n: H.append((g[a, b], g[a, b + 1], z))
H = np.array(H)
V = []                                          # vertical cells: (parent x-index, child x-index, eps_c, zc, slot1 index)
sgn = {(0, 0): 1.0, (0, 1): -1.0, (1, 0): -1.0, (1, 1): 1.0}
for A in range(2):
    for B in range(2):
        P = lev1[A, B]
        for a in range(2):
            for b in range(2):
                V.append((P, lev0[2 * A + a, 2 * B + b], sgn[(a, b)], 0, A * 2 + B))
for A in range(2):
    for B in range(2):
        V.append((apex, lev1[A, B], sgn[(A, B)], 1, 4))
V = np.array(V, dtype=object)
Vp = V[:, 0].astype(int); Vc = V[:, 1].astype(int); Veps = V[:, 2].astype(float)
Vzc = V[:, 3].astype(int); Vslot = V[:, 4].astype(int)
H1 = np.array([(0, 1), (2, 3), (0, 2), (1, 3)])   # coarse horizontal Slot-1 links between level-1 parents (variants C, D)
NY = 5
zP_of_Y = np.array([1, 1, 1, 1, 2])

kap_h = c2 * wpar(H[:, 2].astype(float))
R_h = Rz(H[:, 2].astype(float))
zc_v = Vzc.astype(float)
kap_v0 = c2 * wperp(zc_v + 1) / 4.0
R_v = Rz(zc_v)
kap_v1 = c2 * wperp(zc_v + 1)                    # weight of the wavelet term of the cell
kap_h1 = c2 * wpar(1.0)
alpha1 = 1.0

# ceilings kappa R^2 / sqrt2 (Slot-1: slot-0 ceiling of the same cell)
ceil_h = kap_h * R_h ** 2 / SQ2
ceil_v0 = kap_v0 * R_v ** 2 / SQ2


def bpsi(x, R, sat):
    return psi(x, R) if sat else x


def bdpsi(x, R, v, sat):
    if not sat:
        return v
    n2 = np.sum(x * x, axis=-1, keepdims=True)
    s2 = R * R + n2
    s = np.sqrt(s2)
    xv = np.sum(x * v, axis=-1, keepdims=True)
    return (R / s) * v - (R / (s * s2)) * xv * x


def forces(X, Y, Uh, Uv0, Uv1, Uh1, var):
    sat = var in ("A", "C", "D")
    five_a = var in ("A", "B")
    readS = var == "D"
    gX = np.zeros_like(X); gY = np.zeros_like(Y)
    # Higgs on dynamical vectors
    n2 = np.sum(X * X, axis=1, keepdims=True)
    gX += lam * (n2 - r0 ** 2) * X
    # horizontal
    i, j = H[:, 0], H[:, 1]
    Rcol = R_h[:, None]
    a = bpsi(X[i], Rcol, sat); b = bpsi(X[j], Rcol, sat)
    Ub = np.einsum('eab,eb->ea', Uh, b)
    res = a - Ub
    np.add.at(gX, i, kap_h[:, None] * bdpsi(X[i], Rcol, res, sat))
    np.add.at(gX, j, -kap_h[:, None] * bdpsi(X[j], Rcol, np.einsum('eba,eb->ea', Uh, res), sat))
    Gh = -kap_h[:, None, None] * Uh @ skew(np.einsum('eba,eb,ec->eac', Uh, a, b))
    # vertical slot 0
    P, c = Vp, Vc
    Rc = R_v[:, None]
    a = bpsi(X[P], Rc, sat); b = bpsi(X[c], Rc, sat)
    res = a - np.einsum('eab,eb->ea', Uv0, b)
    np.add.at(gX, P, kap_v0[:, None] * bdpsi(X[P], Rc, res, sat))
    np.add.at(gX, c, -kap_v0[:, None] * bdpsi(X[c], Rc, np.einsum('eba,eb->ea', Uv0, res), sat))
    Gv0 = -kap_v0[:, None, None] * Uv0 @ skew(np.einsum('eba,eb,ec->eac', Uv0, a, b))
    # vertical slot 1
    Gv1 = np.zeros_like(Uv1); Gh1 = np.zeros_like(Uh1)
    bc = bpsi(X[c], Rc, sat)
    term = Veps[:, None] * np.einsum('eab,eb->ea', Uv1, bc)
    m = np.zeros((NY, d)); np.add.at(m, Vslot, 0.25 * term)
    if five_a:
        Yeff = m.copy()                      # slaved: Y := m (reading U); residual identically zero
        r = np.zeros((NY, d))
    else:
        Yeff = bpsi(Y, Rz(zP_of_Y - 1.0)[:, None], readS)
        r = Yeff - m
        kc = c2 * wperp(zP_of_Y.astype(float))
        gY += kc[:, None] * bdpsi(Y, Rz(zP_of_Y - 1.0)[:, None], r, readS)
        rv = r[Vslot]
        np.add.at(gX, c, -(kap_v1 / 4.0)[:, None] * Veps[:, None] *
                  bdpsi(X[c], Rc, np.einsum('eba,eb->ea', Uv1, rv), sat))
        Gv1 = -(kap_v1 / 4.0)[:, None, None] * Veps[:, None, None] * Uv1 @ skew(np.einsum('eba,eb,ec->eac', Uv1, rv, bc))
        # Slot-1 isotropic mass and coarse horizontal Slot-1 links (F29 mechanisms 1 and 2)
        gY[:4] += alpha1 * Y[:4]
        i1, j1 = H1[:, 0], H1[:, 1]
        R1 = Rz(0.0)                         # Slot-1 of level-1 parents is read with R_{z_c} = R_0
        a1 = bpsi(Y[i1], R1, readS); b1 = bpsi(Y[j1], R1, readS)
        res1 = a1 - np.einsum('eab,eb->ea', Uh1, b1)
        np.add.at(gY, i1, kap_h1 * bdpsi(Y[i1], R1, res1, readS))
        np.add.at(gY, j1, -kap_h1 * bdpsi(Y[j1], R1, np.einsum('eba,eb->ea', Uh1, res1), readS))
        Gh1 = -kap_h1 * Uh1 @ skew(np.einsum('eba,eb,ec->eac', Uh1, a1, b1))
    return gX, gY, Gh, Gv0, Gv1, Gh1, Yeff


def run(var, seed=1, T=8.0, dt=2e-4, report=True):
    rng = np.random.default_rng(seed)
    X = rng.standard_normal((NX, d)); X /= np.linalg.norm(X, axis=1, keepdims=True)
    Y = 0.1 * rng.standard_normal((NY, d))
    VX = np.zeros_like(X); VY = np.zeros_like(Y)
    Om = np.array([skew(rng.standard_normal((d, d))) * 0.5 * 4.0 ** zof[k] for k in range(NX)])  # gyroscopic, antisymmetric
    P_h = np.array([rand_signed_perm_plus(d, rng) for _ in range(len(H))])
    P_v0 = np.array([rand_signed_perm_plus(d, rng) for _ in range(len(V))])
    P_v1 = np.array([rand_signed_perm_plus(d, rng) for _ in range(len(V))])
    P_h1 = np.array([rand_signed_perm_plus(d, rng) for _ in range(len(H1))])
    Uh, Uv0, Uv1, Uh1 = P_h.copy(), P_v0.copy(), P_v1.copy(), P_h1.copy()
    mX = mass(zof)[:, None].astype(float); gX_ = gam(zof)[:, None].astype(float)
    mY = mass(zP_of_Y)[:, None].astype(float); gY_ = gam(zP_of_Y)[:, None].astype(float)
    nsteps = int(round(T / dt))
    stats = {k: [0.0, 0.0] for k in ("h0", "h1", "v0_01", "v0_12", "v1", "h1slot1")}  # [max torque/ceiling, max dF]
    surge_log = []
    J = np.zeros_like(X)
    for n in range(nsteps):
        t = n * dt
        if abs(t - 1.5) < dt / 2:      # horizontal z=1 surge: level-1 parents (and their Slot-1) x100 + kicks
            X[16:20] *= 100.0; VX[16:20] += 100.0 * rng.standard_normal((4, d))
            if var in ("C", "D"):
                Y[:4] = 100.0 * rng.standard_normal((4, d)); VY[:4] += 100.0 * rng.standard_normal((4, d))
        if abs(t - 3.5) < dt / 2:      # vertical z=0<->1 surge: children of two parents x100 + kicks
            idx = lev0[:2, :].ravel()
            X[idx] *= 100.0; VX[idx] += 100.0 * rng.standard_normal((len(idx), d))
        if 5.5 <= t < 6.5:             # adversarial forcing 1e4 on all base nodes, new direction every 0.05
            if n % int(round(0.05 / dt)) == 0:
                J = np.zeros_like(X); J[:16] = 1e4 * rng.standard_normal((16, d))
        else:
            J = np.zeros_like(X)
        gX, gY, Gh, Gv0, Gv1, Gh1, Yeff = forces(X, Y, Uh, Uv0, Uv1, Uh1, var)
        # torque bookkeeping (coupling torque only, normalised by the class ceiling kappa R^2/sqrt2)
        th = np.linalg.norm(Gh, axis=(1, 2)) / ceil_h
        tv0 = np.linalg.norm(Gv0, axis=(1, 2)) / ceil_v0
        tv1 = np.linalg.norm(Gv1, axis=(1, 2)) / ceil_v0
        stats["h0"][0] = max(stats["h0"][0], th[H[:, 2] == 0].max())
        stats["h1"][0] = max(stats["h1"][0], th[H[:, 2] == 1].max())
        stats["v0_01"][0] = max(stats["v0_01"][0], tv0[Vzc == 0].max())
        stats["v0_12"][0] = max(stats["v0_12"][0], tv0[Vzc == 1].max())
        stats["v1"][0] = max(stats["v1"][0], tv1.max())
        if var in ("C", "D"):
            th1 = np.linalg.norm(Gh1, axis=(1, 2)) / (kap_h1 * R0 ** 2 / SQ2)
            stats["h1slot1"][0] = max(stats["h1slot1"][0], th1.max())
        # U update: exponential Euler with sub-steps when the step is large
        for Ub, Gc in ((Uh, Gh), (Uv0, Gv0), (Uv1, Gv1), (Uh1, Gh1)):
            G = grad_disc(Ub, mu) + Gc
            A = -eta * np.swapaxes(Ub, 1, 2) @ G
            nrm = np.linalg.norm(A, axis=(1, 2)).max() * dt
            nsub = int(np.ceil(nrm / 0.02)) if nrm > 0.02 else 1
            h = dt / nsub
            for _ in range(nsub):
                if _ > 0:
                    G = grad_disc(Ub, mu) + Gc            # coupling torque frozen within the sub-steps
                    A = -eta * np.swapaxes(Ub, 1, 2) @ G
                Ub[:] = Ub @ expm_skew(h * A)
        # matter update: symplectic Euler with damping and antisymmetric gyroscopic term
        VX += dt / mX * (-gX - gX_ * VX + np.einsum('kab,kb->ka', Om, VX) + J)
        X += dt * VX
        if var in ("C", "D"):
            VY += dt / mY * (-gY - gY_ * VY)
            Y += dt * VY
        if n % 25 == 0 or n == nsteps - 1:
            for key, Ub, Pb, mask in (("h0", Uh, P_h, H[:, 2] == 0), ("h1", Uh, P_h, H[:, 2] == 1),
                                      ("v0_01", Uv0, P_v0, Vzc == 0), ("v0_12", Uv0, P_v0, Vzc == 1),
                                      ("v1", Uv1, P_v1, np.ones(len(V), bool))):
                stats[key][1] = max(stats[key][1], dF(Pb[mask], Ub[mask]).max())
            if var in ("C", "D"):
                stats["h1slot1"][1] = max(stats["h1slot1"][1], dF(P_h1, Uh1).max())
            if n in (int(1.4 / dt), int(3.4 / dt), int(5.4 / dt), nsteps - 1):
                surge_log.append((round(t, 2), np.max(np.linalg.norm(X, axis=1)), np.max(np.linalg.norm(Yeff, axis=1))))
    # final crystal points
    changed = 0; total = 0; fin = []
    for Ub, Pb in ((Uh, P_h), (Uv0, P_v0), (Uv1, P_v1), (Uh1, P_h1)):
        for k in range(len(Ub)):
            total += 1
            Pn = nearest_crystal(Ub[k])
            if not np.allclose(Pn, Pb[k]):
                changed += 1
                fin.append(dF(Pb[k][None], Pn[None])[0])
    return stats, changed, total, fin, surge_log


if __name__ == "__main__":
    print(f"eps_max = c^2 w0 R0^2/mu = {EPSMAX}, s_-(eps_max) = {s_minus(EPSMAX):.10f}, eps_prov = {EPS_PROV:.8f}")
    eps_cls = {"h0": EPSMAX, "h1": EPSMAX, "v0_01": EPSMAX, "v0_12": EPSMAX,
               "v1": 1.75 * EPSMAX,                              # reading S, no 5A (sup 7/4 of the Slot-0 ceiling)
               "h1slot1": kap_h1 * R0 ** 2 / mu}                 # coarse Slot-1 link read with R_{z_c}=R0, weight w(1)
    for k, e in eps_cls.items():
        print(f"   class {k:8s}: eps ceiling {e:.6f}, s_-(eps) = {s_minus(e):.8f}")
    chosen = [v for v in sys.argv[1:] if v in ("A", "B", "C", "D")] or ["A", "B", "C", "D"]
    for var in chosen:
        for seed in (1, 2):
            stats, changed, total, fin, slog = run(var, seed=seed)
            print(f"\nVariant {var}, seed {seed}: links whose nearest crystal point changed: {changed}/{total};"
                  f" distances old->new crystal point: {sorted(set(np.round(fin, 4)))}")
            for k, (tq, dmax) in stats.items():
                if var in ("A", "B") and k == "h1slot1":
                    continue
                print(f"   {k:8s}: max_t torque/ceiling = {tq:12.6g}   max_t d_F(U,P_init) = {dmax:.6g}"
                      f"   [s_-(class eps) = {s_minus(eps_cls[k]):.6g}]")
            print("   (t, max|x_dyn|, max|slot-1 value|) before 2nd surge / before forcing / end:",
                  [tuple(float(v) for v in np.round(s, 3)) for s in slog])
