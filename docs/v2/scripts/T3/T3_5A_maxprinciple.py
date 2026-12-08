"""Chapter 3, Propositions 3.8-3.10: Scheme 5A (slaved Slot-1), exact tracking, dissipativity, and the
discrete maximum principle under saturation.

Part A  5A cell: zero force / zero torque at r = 0; size of the slaved value in readings U and S.
Part B  directional derivative of L_5A along the reduced vector field equals minus the dissipation (random states).
Part C  'dual parent' toy (d = 8): joint minimisation; Slot-1 residual with 5A vs with a coarse horizontal Slot-1 link;
        dynamical (non-slaved) Slot-1 with inertia: transient residual.
Part D  equilibrium maximum principle (collinear F29 Toy B and Toy C with saturation): 5A vs no-5A, adversarial search.
Part E  overdamped forward invariance of {max|x| <= r_bound} in the 3-level pyramid (5A + saturation); underdamped overshoot.
Run: OMP_NUM_THREADS=1 python3 -I T3_5A_maxprinciple.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
from scipy.optimize import minimize
from T3lib import psi, psi_inv, dpsi, skew, rand_SO, expm_skew, SQ2

rng = np.random.default_rng(3)
EPSC = np.array([1.0, -1.0, 1.0, -1.0])


def rbound(lam, r0, F):
    rts = np.roots([lam, 0, -lam * r0 ** 2, -F])
    return float(max(rts[np.abs(rts.imag) < 1e-9].real))


# ------------------------------------------------------------------ Part A
print("=== Part A: 5A cell, slaved Slot-1 ===")
d, R, kap = 8, 1.0, 1.0
worst = 0.0
for _ in range(2000):
    X = rng.standard_normal((4, d)) * 10 ** rng.uniform(-1, 3, size=(4, 1))
    Us = [rand_SO(d, rng) for _ in range(4)]
    P = psi(X, R)
    m = 0.25 * sum(EPSC[c] * Us[c] @ P[c] for c in range(4))
    y = m.copy()                                     # reading U slaving
    r = y - m
    gx = [-(kap / 4) * EPSC[c] * dpsi(X[c], R) @ Us[c].T @ r for c in range(4)]
    gu = [-(kap / 4) * EPSC[c] * Us[c] @ skew(Us[c].T @ np.outer(r, P[c])) for c in range(4)]
    worst = max(worst, max(np.linalg.norm(g) for g in gx + gu))
print(f"reading U: max |force on children| and |torque on U^(1)| over 2000 random cells = {worst:.1e} (identically 0)")
for t in (1.0, 10.0, 1e2, 1e4):
    X = np.array([[t] + [0.0] * (d - 1)] * 4) * EPSC[:, None]   # signed children aligned: eps_c Psi(x_c) all equal
    m = 0.25 * sum(EPSC[c] * psi(X[c], R) for c in range(4))
    print(f"   children amplitude {t:g}: |m_P| = {np.linalg.norm(m):.8f} (< R = {R}); reading-U slaved |y| = |m| ;"
          f" reading-S slaved |y| = |Psi^-1(m)| = {np.linalg.norm(psi_inv(m, R)):.6g}")

# ------------------------------------------------------------------ Part B
print("\n=== Part B: dL/dt along the 5A-reduced vector field equals -(v^T Gamma v + eta |grad_U E|^2) ===")
import T3_pyramid_surge as PS                         # geometry and forces of the 3-level toy (variant A = 5A)


def L_energy(X, VX, Uh, Uv0, Uv1, mX):
    from T3lib import delta4
    e = 0.0
    sat = True
    i, j = PS.H[:, 0], PS.H[:, 1]
    a = psi(X[i], PS.R_h[:, None]); b = psi(X[j], PS.R_h[:, None])
    e += 0.5 * np.sum(PS.kap_h * np.sum((a - np.einsum('eab,eb->ea', Uh, b)) ** 2, axis=1))
    a = psi(X[PS.Vp], PS.R_v[:, None]); b = psi(X[PS.Vc], PS.R_v[:, None])
    e += 0.5 * np.sum(PS.kap_v0 * np.sum((a - np.einsum('eab,eb->ea', Uv0, b)) ** 2, axis=1))
    e += np.sum(PS.lam / 4 * (np.sum(X * X, axis=1) - PS.r0 ** 2) ** 2)
    for Ub in (Uh, Uv0, Uv1):
        e += PS.mu / 4 * np.sum(delta4(Ub))
    kin = 0.5 * np.sum(mX * VX * VX)
    return kin + e


from T3lib import grad_disc
worst_rel = 0.0
for trial in range(20):
    X = rng.standard_normal((PS.NX, PS.d)) * 3
    VX = rng.standard_normal((PS.NX, PS.d))
    Uh = np.array([rand_SO(PS.d, rng) for _ in range(len(PS.H))])
    Uv0 = np.array([rand_SO(PS.d, rng) for _ in range(len(PS.V))])
    Uv1 = np.array([rand_SO(PS.d, rng) for _ in range(len(PS.V))])
    Uh1 = np.array([rand_SO(PS.d, rng) for _ in range(len(PS.H1))])
    Y = np.zeros((PS.NY, PS.d))
    mX = PS.mass(PS.zof)[:, None].astype(float); gX_ = PS.gam(PS.zof)[:, None].astype(float)
    Om = np.array([skew(rng.standard_normal((PS.d, PS.d))) for _ in range(PS.NX)])
    gX, gY, Gh, Gv0, Gv1, Gh1, Yeff = PS.forces(X, Y, Uh, Uv0, Uv1, Uh1, "A")
    Gh_t = grad_disc(Uh, PS.mu) + Gh; Gv0_t = grad_disc(Uv0, PS.mu) + Gv0; Gv1_t = grad_disc(Uv1, PS.mu) + Gv1
    acc = (-gX - gX_ * VX + np.einsum('kab,kb->ka', Om, VX)) / mX
    diss = np.sum(gX_ * VX * VX) + PS.eta * sum(np.sum(G * G) for G in (Gh_t, Gv0_t, Gv1_t))
    dl = 1e-6
    def moved(s):
        Xs = X + s * VX; Vs = VX + s * acc
        Uhs = Uh @ expm_skew(-s * PS.eta * np.swapaxes(Uh, 1, 2) @ Gh_t)
        Uv0s = Uv0 @ expm_skew(-s * PS.eta * np.swapaxes(Uv0, 1, 2) @ Gv0_t)
        Uv1s = Uv1 @ expm_skew(-s * PS.eta * np.swapaxes(Uv1, 1, 2) @ Gv1_t)
        return L_energy(Xs, Vs, Uhs, Uv0s, Uv1s, mX)
    dLdt = (moved(dl) - moved(-dl)) / (2 * dl)
    worst_rel = max(worst_rel, abs(dLdt + diss) / diss)
print(f"20 random states of the 3-level toy (5A): max |dL/dt + dissipation| / dissipation = {worst_rel:.2e}")

# ------------------------------------------------------------------ Part C
print("\n=== Part C: dual-parent toy (d = 8): Slot-1 residual at joint minimisers ===")
d = 8; R = 1.0; lam = 1.0; r0 = 1.0; k0 = 1.0; k1 = 4.0


def dual_energy(z, Us0, Us1, Uh0, Uh1, F, kh, slot1_link, alpha1):
    """variables: for each parent b in {0,1}: 4 children x (4d), slot-0 p (d), slot-1 y (d)."""
    E = 0.0; g = np.zeros_like(z)
    n = 6 * d
    blocks = []
    for bk in range(2):
        o = bk * n
        x = z[o:o + 4 * d].reshape(4, d); p = z[o + 4 * d:o + 5 * d]; y = z[o + 5 * d:o + 6 * d]
        gx = np.zeros_like(x); gp = np.zeros(d); gy = np.zeros(d)
        n2 = np.sum(x * x, axis=1)
        E += np.sum(lam / 4 * (n2 - r0 ** 2) ** 2) - np.sum(F[bk] * x)
        gx += lam * (n2 - r0 ** 2)[:, None] * x - F[bk]
        E += lam / 4 * (p @ p - r0 ** 2) ** 2; gp += lam * (p @ p - r0 ** 2) * p
        Pp = psi(p, R); Dp = dpsi(p, R)
        Px = psi(x, R)
        for c in range(4):
            res = Pp - Us0[bk][c] @ Px[c]
            E += 0.5 * k0 / 4 * res @ res
            gp += k0 / 4 * Dp @ res
            gx[c] += -k0 / 4 * dpsi(x[c], R) @ (Us0[bk][c].T @ res)
        m = 0.25 * sum(EPSC[c] * Us1[bk][c] @ Px[c] for c in range(4))
        r = y - m
        E += 0.5 * k1 * r @ r
        gy += k1 * r
        for c in range(4):
            gx[c] += -(k1 / 4) * EPSC[c] * dpsi(x[c], R) @ (Us1[bk][c].T @ r)
        E += 0.5 * alpha1 * y @ y; gy += alpha1 * y
        blocks.append((o, gx, gp, gy, p, y))
    # coarse horizontal links between the two parents (slot 0 saturated with R_{z_P}; slot 1 only if slot1_link)
    (oA, gxA, gpA, gyA, pA, yA), (oB, gxB, gpB, gyB, pB, yB) = blocks
    RP = 0.5 * R
    res = psi(pA, RP) - Uh0 @ psi(pB, RP)
    E += 0.5 * kh * res @ res
    gpA += kh * dpsi(pA, RP) @ res; gpB += -kh * dpsi(pB, RP) @ (Uh0.T @ res)
    if slot1_link:
        res1 = yA - Uh1 @ yB
        E += 0.5 * kh * res1 @ res1
        gyA += kh * res1; gyB += -kh * Uh1.T @ res1
    for (o, gx, gp, gy, p, y) in blocks:
        g[o:o + 4 * d] = gx.ravel(); g[o + 4 * d:o + 5 * d] = gp; g[o + 5 * d:o + 6 * d] = gy
    return E, g


def residuals(z, Us1):
    n = 6 * d; out = []
    for bk in range(2):
        o = bk * n
        x = z[o:o + 4 * d].reshape(4, d); y = z[o + 5 * d:o + 6 * d]
        m = 0.25 * sum(EPSC[c] * Us1[bk][c] @ psi(x[c], R) for c in range(4))
        out.append(np.linalg.norm(y - m))
    return out


for trial in range(3):
    Us0 = [[rand_SO(d, rng) for _ in range(4)] for _ in range(2)]
    Us1 = [[rand_SO(d, rng) for _ in range(4)] for _ in range(2)]
    Uh0, Uh1 = rand_SO(d, rng), rand_SO(d, rng)
    F = [rng.standard_normal((4, d)) for _ in range(2)]
    z0 = rng.standard_normal(12 * d)
    for link in (False, True):
        res = minimize(dual_energy, z0, args=(Us0, Us1, Uh0, Uh1, F, 4.0, link, 0.0), jac=True, method="L-BFGS-B",
                       options={"maxiter": 20000, "ftol": 1e-16, "gtol": 1e-11})
        z = res.x.copy()
        r_opt = residuals(z, Us1)
        if not link:
            # exact slaving: the minimiser over y of k1/2|y-m|^2 (+ nothing else) is y = m
            n = 6 * d
            for bk in range(2):
                o = bk * n
                x = z[o:o + 4 * d].reshape(4, d)
                z[o + 5 * d:o + 6 * d] = 0.25 * sum(EPSC[c] * Us1[bk][c] @ psi(x[c], R) for c in range(4))
            r_sl = residuals(z, Us1)
            print(f"trial {trial}: 5A (no Slot-1 link): |grad|={np.linalg.norm(res.jac):.1e}, residual at L-BFGS optimum"
                  f" {max(r_opt):.2e}, after closed-form slaving {max(r_sl):.2e}")
        else:
            print(f"trial {trial}: coarse horizontal Slot-1 link ON: |grad|={np.linalg.norm(res.jac):.1e}, Slot-1 residuals"
                  f" {np.round(r_opt, 4)}")

print("non-slaved Slot-1 with inertia (m=1, gamma=0.5), children driven by J(t) = 3 cos(2t) e: max_t |r(t)|:")
d1 = 3
Us1 = [rand_SO(d1, rng) for _ in range(4)]
x = rng.standard_normal((4, d1)); y = 0.25 * sum(EPSC[c] * Us1[c] @ psi(x[c], 1.0) for c in range(4)); vy = np.zeros(d1)
vx = np.zeros_like(x); e = rng.standard_normal((4, d1))
dt = 1e-3; rmax = 0.0; rlate = 0.0
for n in range(int(20 / dt)):
    t = n * dt
    m = 0.25 * sum(EPSC[c] * Us1[c] @ psi(x[c], 1.0) for c in range(4))
    r = y - m
    J = 3 * np.cos(2 * t) * e if t < 10 else 0 * e
    gx = np.array([lam * (x[c] @ x[c] - 1) * x[c] - (k1 / 4) * EPSC[c] * dpsi(x[c], 1.0) @ (Us1[c].T @ r) for c in range(4)])
    vx += dt * (-gx - 1.0 * vx + J); x += dt * vx
    vy += dt * (-k1 * r - 0.5 * vy); y += dt * vy
    rmax = max(rmax, np.linalg.norm(r))
    if t > 18: rlate = max(rlate, np.linalg.norm(r))
print(f"   driven phase max |r| = {rmax:.4f}; after the drive stops (t in [18,20]) max |r| = {rlate:.2e} (slaved: 0 identically)")

# ------------------------------------------------------------------ Part D
print("\n=== Part D: equilibrium maximum principle with saturation (collinear F29 toys) ===")


def toyB_sat(lam, r0, c2w, wc, R, sA, sB, F, five_a, alpha1=0.0):
    """two cells, 4 boundary children each (collinear, transports = +1), saturated Slot-0 / children in Slot-1.
    Slot-1 parent: 5A => slaved; otherwise dynamical, unsaturated, with coarse horizontal Slot-1 link wc and mass alpha1."""
    fA = F * np.array(sA); fB = F * np.array(sB)
    ps = lambda u, RR=R: RR * u / np.sqrt(RR * RR + u * u)

    def E(zz):
        e = 0.0
        for o, f in ((0, fA), (6, fB)):
            x = zz[o:o + 4]; p0 = zz[o + 4]; p1 = zz[o + 5]
            e += np.sum(0.25 * lam * (x ** 2 - r0 ** 2) ** 2 - f * x) + 0.25 * lam * (p0 ** 2 - r0 ** 2) ** 2
            e += 0.5 * c2w / 4 * np.sum((ps(p0) - ps(x)) ** 2)
            m = 0.25 * np.sum(EPSC * ps(x))
            if not five_a:
                e += 0.5 * c2w * (p1 - m) ** 2 + 0.5 * alpha1 * p1 ** 2
        e += 0.5 * c2w * wc * (ps(zz[4], R / 2) - ps(zz[10], R / 2)) ** 2
        if not five_a:
            e += 0.5 * c2w * wc * (zz[5] - zz[11]) ** 2
        return e
    rb = rbound(lam, r0, F)
    best = 0.0
    for start in range(3):
        z0 = np.concatenate([rb * np.array(sA), [0.5, 0.0], rb * np.array(sB), [0.5, 0.0]]) + 0.3 * start * rng.standard_normal(12)
        res = minimize(E, z0, method="BFGS", options={"gtol": 1e-12})
        xs = np.concatenate([res.x[:4], res.x[6:10], res.x[4:5], res.x[10:11]])
        best = max(best, np.max(np.abs(xs)) / rb)
    return best


for five_a in (True, False):
    worst = 0.0; arg = None
    for lam, r0, c2w, wc, R in itertools.product([0.25, 1.0, 4.0], [0.5, 1.0], [0.5, 2.0, 8.0], [2.0, 10.0], [0.5, 1.0, 3.0]):
        for sA in itertools.product([1.0, -1.0], repeat=4):
            if sA[0] != 1.0 or rng.random() < 0.7:
                continue
            sB = tuple(rng.choice([1.0, -1.0], 4))
            rr = toyB_sat(lam, r0, c2w, wc, R, sA, sB, 1.0, five_a, alpha1=0.0 if five_a else 1.0)
            if rr > worst:
                worst, arg = rr, (lam, r0, c2w, wc, R, sA, sB)
    print(f"Toy B (saturated), {'5A' if five_a else 'no 5A (Slot-1 dynamical, coarse Slot-1 link, alpha1=1)'}:"
          f" max over scan of max|phi|/r_bound = {worst:.6f} at (lam, r0, c2w, wc, R) = {arg[:5]}")


def toyC_sat(lam, r0, c2w, R, signs, five_a):
    """three levels: 4 parents (4 boundary children each) under one grandparent; without 5A every parent's Slot-1
    head is a child field of the grandparent's cell (upward coupling)."""
    ps = lambda u, RR=R: RR * u / np.sqrt(RR * RR + u * u)
    R1 = R / 2

    def E(z):
        e = 0.0; P0 = []; P1 = []
        for k in range(4):
            zz = z[6 * k:6 * k + 6]
            x = zz[:4]; p0 = zz[4]; p1 = zz[5]
            e += np.sum(0.25 * lam * (x ** 2 - r0 ** 2) ** 2 - signs[k] * x) + 0.25 * lam * (p0 ** 2 - r0 ** 2) ** 2
            e += 0.5 * c2w / 4 * np.sum((ps(p0) - ps(x)) ** 2)
            m = 0.25 * np.sum(EPSC * ps(x))
            if not five_a:
                e += 0.5 * c2w * (p1 - m) ** 2
            P0.append(p0); P1.append(p1)
        P0 = np.array(P0); P1 = np.array(P1)
        g0 = z[24:26]; g1 = z[26:28]
        e += np.sum(0.25 * lam * (g0 ** 2 - r0 ** 2) ** 2)
        if five_a:
            # grandparent Slot-0 head 0 copies the parents' Slot-0 heads; head 1 (would copy Slot-1) is uncoupled
            e += 0.5 * (4 * c2w) / 4 * np.sum((ps(g0[0], R1) - ps(P0, R1)) ** 2)
        else:
            e += 0.5 * (4 * c2w) / 4 * (np.sum((ps(g0[0], R1) - ps(P0, R1)) ** 2) + np.sum((ps(g0[1], R1) - ps(P1, R1)) ** 2))
            mG0 = 0.25 * np.sum(EPSC * ps(P0, R1)); mG1 = 0.25 * np.sum(EPSC * ps(P1, R1))
            e += 0.5 * (4 * c2w) * ((g1[0] - mG0) ** 2 + (g1[1] - mG1) ** 2)
        return e
    rb = rbound(lam, r0, 1.0)
    z0 = np.concatenate([np.concatenate([rb * s, [0.5, 0.0]]) for s in signs] + [np.array([0.5, 0.5, 0.0, 0.0])])
    res = minimize(E, z0, method="BFGS", options={"gtol": 1e-12})
    z = res.x
    xs = np.concatenate([z[6 * k:6 * k + 5] for k in range(4)] + [z[24:26]])
    return np.max(np.abs(xs)) / rb


for five_a in (True, False):
    worst = 0.0; arg = None
    for lam, r0, c2w, R in itertools.product([0.25, 1.0, 4.0], [0.5, 1.0], [0.5, 2.0, 8.0], [0.5, 1.0, 3.0]):
        for t in range(12):
            signs = [rng.choice([-1.0, 1.0], 4) for _ in range(4)]
            rr = toyC_sat(lam, r0, c2w, R, signs, five_a)
            if rr > worst:
                worst, arg = rr, (lam, r0, c2w, R)
    print(f"Toy C (saturated, 3 levels), {'5A' if five_a else 'no 5A (upward Slot-1 coupling)'}:"
          f" max over scan of max|phi|/r_bound = {worst:.6f} at (lam, r0, c2w, R) = {arg}")

# ------------------------------------------------------------------ Part E
print("\n=== Part E: overdamped forward invariance in the 3-level pyramid (5A + saturation), |J| <= F_max at ports ===")
Fmax = 1.0
rb = rbound(PS.lam, PS.r0, Fmax)
ports = np.array([i for i in range(16) if (i // 4) in (0, 3) or (i % 4) in (0, 3)])
for mode in ("overdamped", "underdamped"):
    worst = 0.0
    for seed in range(4):
        rr = np.random.default_rng(100 + seed)
        X = rr.standard_normal((PS.NX, PS.d)); X *= (rb * rr.uniform(0.3, 1.0, (PS.NX, 1))) / np.linalg.norm(X, axis=1, keepdims=True)
        VX = np.zeros_like(X)
        if mode == "underdamped":
            VX[ports] = 5.0 * rr.standard_normal((len(ports), PS.d))
        Uh = np.array([rand_SO(PS.d, rr) for _ in range(len(PS.H))])
        Uv0 = np.array([rand_SO(PS.d, rr) for _ in range(len(PS.V))])
        Uv1 = np.array([rand_SO(PS.d, rr) for _ in range(len(PS.V))])
        Uh1 = np.array([rand_SO(PS.d, rr) for _ in range(len(PS.H1))])
        Y = np.zeros((PS.NY, PS.d))
        dt = 2e-3; J = np.zeros_like(X)
        for n in range(int(15 / dt)):
            if n % 50 == 0:
                J = np.zeros_like(X)
                Jd = rr.standard_normal((len(ports), PS.d)); Jd /= np.linalg.norm(Jd, axis=1, keepdims=True)
                J[ports] = Fmax * Jd
            gX, gY, Gh, Gv0, Gv1, Gh1, Yeff = PS.forces(X, Y, Uh, Uv0, Uv1, Uh1, "A")
            for Ub, Gc in ((Uh, Gh), (Uv0, Gv0), (Uv1, Gv1)):
                Gt = grad_disc(Ub, PS.mu) + Gc
                Ub[:] = Ub @ expm_skew(-dt * PS.eta * np.swapaxes(Ub, 1, 2) @ Gt)
            if mode == "overdamped":
                X += dt * (-gX + J)
            else:
                VX += dt * (-gX - 0.05 * VX + J); X += dt * VX
            worst = max(worst, np.max(np.linalg.norm(X, axis=1)) / rb)
    print(f"{mode}: max_t max_i |x_i(t)| / r_bound = {worst:.6f}  (r_bound = {rb:.6f})")
