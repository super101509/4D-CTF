"""VD-7: zero frustration of the mixed-scaling Haar-wavelet RG cell (v2.0 section 3.1 item 3), flat bundles.

3-level pyramid: level 0 = 4x4 sites (1 head), level 1 = 2x2 (2 heads: slot0 | slot1), level 2 = 1x1 (4 heads:
slot0 = 2 heads | slot1 = 2 heads), heads of dimension d = 3, open horizontal grids.  All links pure gauge
(U_ij^h = g_i^h g_j^hT; U^(s)_{P,c} = blockdiag_h g_P^{(s),h} g_c^hT), eps_c = (+1,-1,+1,-1).
E = sum_z (w_z/2) sum_e ||Psi(phi_i) - U Psi(phi_j)||^2
  + sum_P [ (w/8) sum_c ||Psi_c(phi_P^(0)) - U^(0) Psi_c(phi_c)||^2 + (w/2) ||phi_P^(1) - (1/4) sum_c eps_c U^(1) Psi_c(phi_c)||^2 ]
  + Higgs (lambda/4)(||.||^2 - r_z^2)^2  with lambda^(1) = 0 on wavelet slots.
Cases: plain / per-child slot-1 form / Psi_R uniform (R_{z_c} on parent and child) / Psi_R mismatched (parent uses
R_{z_P} = R_{z_c}/2) / per-head Higgs (instead of per-slot norm) / level-dependent Higgs radius r_z.
For each case: energy of the explicit flat configuration and the minimum found by L-BFGS from random starts.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from scipy.optimize import minimize

d = 3
rng = np.random.default_rng(2)
LV = [(4, 1), (2, 2), (1, 4)]          # (side, heads)
eps = {(0, 0): 1, (1, 0): -1, (0, 1): 1, (1, 1): -1}   # child offset -> eps_c  (sum = 0)
lam, w0, R0 = 4.0, 1.0, 1.0

nodes = []
for z, (l, K) in enumerate(LV):
    for x in range(l):
        for y in range(l):
            nodes.append((x, y, z))
nid = {n: k for k, n in enumerate(nodes)}
heads = {n: LV[n[2]][1] for n in nodes}
offs = np.cumsum([0] + [heads[n] * d for n in nodes])
NV = offs[-1]

g = {(n, h): special_ortho_group.rvs(d, random_state=rng) for n in nodes for h in range(heads[n])}
# parent slot frames: the K_P = 2 K_c heads of the parent are (slot0 heads 0..K_c-1, slot1 heads K_c..2K_c-1)
hedges = []
for z, (l, K) in enumerate(LV):
    for x in range(l):
        for y in range(l):
            for dx, dy in [(1, 0), (0, 1)]:
                if x + dx < l and y + dy < l:
                    hedges.append(((x, y, z), (x + dx, y + dy, z)))
cells = []
for z in range(len(LV) - 1):
    l = LV[z][0]
    for X in range(l // 2):
        for Y in range(l // 2):
            P = (X, Y, z + 1)
            ch = [((2 * X + a, 2 * Y + b, z), eps[(a, b)]) for (a, b) in [(0, 0), (1, 0), (0, 1), (1, 1)]]
            cells.append((P, ch))


def get(phi, n):
    return phi[offs[nid[n]]:offs[nid[n] + 1]].reshape(heads[n], d)


def Psi(v, R):
    """saturation applied per head (rows of v)"""
    if R is None:
        return v
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    return R * v / np.sqrt(R * R + r * r)


def energy(phi, case):
    E = 0.0
    psi_on = case in ('psi_uniform', 'psi_mismatch')
    for (a, b) in hedges:
        z = a[2]
        R = R0 * 2.0 ** (-z) if psi_on else None
        A, B = get(phi, a), get(phi, b)
        for h in range(heads[a]):
            U = g[(a, h)] @ g[(b, h)].T
            r = Psi(A[h], R) - U @ Psi(B[h], R)
            E += 0.5 * w0 * 4 ** z * r @ r
    for (P, ch) in cells:
        zc = ch[0][0][2]
        Kc = heads[ch[0][0]]
        w = w0 * 4 ** (zc + 1)
        Rc = R0 * 2.0 ** (-zc) if psi_on else None
        RP = (R0 * 2.0 ** (-(zc + 1)) if case == 'psi_mismatch' else Rc) if psi_on else None
        FP = get(phi, P)
        s0, s1 = FP[:Kc], FP[Kc:]
        target1 = np.zeros((Kc, d))
        for (c, e) in ch:
            Fc = get(phi, c)
            for h in range(Kc):
                U0 = g[(P, h)] @ g[(c, h)].T
                U1 = g[(P, Kc + h)] @ g[(c, h)].T
                r0 = Psi(s0[h], RP) - U0 @ Psi(Fc[h], Rc)
                E += 0.5 * (w / 4) * r0 @ r0
                if case == 'per_child_slot1':
                    r1 = s1[h] - e * U1 @ Fc[h]
                    E += 0.5 * (w / 4) * r1 @ r1
                else:
                    target1[h] += 0.25 * e * U1 @ Psi(Fc[h], Rc)
        if case != 'per_child_slot1':
            r1 = s1 - target1
            E += 0.5 * w * np.sum(r1 * r1)
    # Higgs
    for n in nodes:
        F = get(phi, n)
        z = n[2]
        rz2 = 1.0 if case != 'level_radius' else (1.0 if z == 0 else 0.8 ** z)
        if z == 0:
            E += lam / 4 * (np.sum(F * F) - rz2) ** 2
        else:
            K = heads[n]
            s0 = F[:K // 2]
            if case == 'per_head_higgs':
                for h in range(K // 2):
                    E += lam / 4 * (s0[h] @ s0[h] - rz2) ** 2
            else:
                E += lam / 4 * (np.sum(s0 * s0) - rz2) ** 2
    return E


def flat_config():
    phi0 = rng.standard_normal(d); phi0 /= np.linalg.norm(phi0)
    phi = np.zeros(NV)
    # level 0: g_i phi0 ; parents: slot0 = transported children (zero where children are zero), slot1 = 0
    vals = {}
    for n in nodes:
        if n[2] == 0:
            vals[n] = (g[(n, 0)] @ phi0)[None, :]
    for (P, ch) in cells:
        pass
    for z in range(1, len(LV)):
        for n in nodes:
            if n[2] != z:
                continue
            c = (2 * n[0], 2 * n[1], z - 1)
            Kc = heads[c]
            s0 = np.array([g[(n, h)] @ g[(c, h)].T @ vals[c][h] for h in range(Kc)])
            vals[n] = np.vstack([s0, np.zeros((Kc, d))])
    for n in nodes:
        phi[offs[nid[n]]:offs[nid[n] + 1]] = vals[n].ravel()
    return phi


cases = ['plain', 'per_child_slot1', 'psi_uniform', 'psi_mismatch', 'per_head_higgs', 'level_radius']
phiF = flat_config()
for case in cases:
    E_flat = energy(phiF, case)
    best = np.inf
    for s in range(3):
        x0 = phiF + 0.3 * np.random.default_rng(10 + s).standard_normal(NV) if s else np.random.default_rng(20).standard_normal(NV) * 0.5
        res = minimize(energy, x0, args=(case,), method='L-BFGS-B', options={'maxiter': 3000, 'maxfun': 400000, 'ftol': 1e-15, 'gtol': 1e-9})
        best = min(best, res.fun)
    print(f" case={case:16s}: E(explicit flat configuration) = {E_flat:.3e};  min E over 3 L-BFGS starts = {best:.3e}")
