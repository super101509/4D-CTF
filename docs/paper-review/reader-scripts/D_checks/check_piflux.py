"""Checks for Theorem 4.5 (pi-flux two-valley Bloch theorem) and the two-grid rates in Table 4.
Operator: K0 = -Delta_U on L x L periodic torus, unit weights, Landau gauge U_x = I, U_y(x) = (-1)^x I.
A0 = K0 + (mu - lambda1) I, mu = 0.01. Smoother: Richardson S = I - omega A0, omega = 0.14, 2 pre + 2 post.
"""
import numpy as np
import sys

mu, omega = 0.01, 0.14
rng = np.random.default_rng(1)

def idx(x, y, L):
    return (x % L) * L + (y % L)

def K0_scalar(L, flux=True):
    n = L * L
    K = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = idx(x, y, L)
            K[i, i] += 4.0
            j = idx(x + 1, y, L); K[i, j] -= 1.0; K[j, i] -= 1.0       # U_x = 1
            s = (-1.0) ** x if flux else 1.0
            j = idx(x, y + 1, L); K[i, j] -= s; K[j, i] -= s           # U_y(x) = (-1)^x
    return K

def kron_color(K, dh):
    return np.kron(K, np.eye(dh))

def rand_so(d):
    Q, R = np.linalg.qr(rng.normal(size=(d, d)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q

def block_sites(L):
    blocks = []
    for X in range(L // 2):
        for Y in range(L // 2):
            blocks.append([idx(2 * X, 2 * Y, L), idx(2 * X + 1, 2 * Y, L), idx(2 * X, 2 * Y + 1, L), idx(2 * X + 1, 2 * Y + 1, L)])
    return blocks

def prolongator_from_vectors(X, L, dh, ncols):
    """Block-QR per 2x2 block of test vectors X (n*dh x m); keep ncols columns per block (top singular dirs)."""
    blocks = block_sites(L)
    n = L * L * dh
    cols = []
    for B in blocks:
        rows = np.concatenate([np.arange(s * dh, (s + 1) * dh) for s in B])
        XB = X[rows, :]
        Uu, sv, _ = np.linalg.svd(XB, full_matrices=False)
        Q = Uu[:, :ncols]
        Pcol = np.zeros((n, ncols)); Pcol[rows, :] = Q
        cols.append(Pcol)
    return np.hstack(cols)

def two_grid_rho(A, P, nu=2):
    n = A.shape[0]
    S = np.eye(n) - omega * A
    Sn = np.linalg.matrix_power(S, nu)
    Ac = P.T @ A @ P
    CGC = np.eye(n) - P @ np.linalg.solve(Ac, P.T @ A)
    E = Sn @ CGC @ Sn
    # A-self-adjoint: spectral radius = max |eig|
    ev = np.linalg.eigvals(E)
    return np.max(np.abs(ev)), E

def finite_cycle_rate(E, A, k, trials=5):
    """Average per-cycle A-norm error reduction over k cycles from random starts."""
    rates = []
    for _ in range(trials):
        e0 = rng.normal(size=A.shape[0]); e = e0.copy()
        for _ in range(k):
            e = E @ e
        r = np.sqrt(e @ A @ e) / np.sqrt(e0 @ A @ e0)
        rates.append(r ** (1.0 / k))
    return np.mean(rates)

rho_bare = (1 - omega * mu) ** 4
print(f"rho_bare (4 sweeps) = {rho_bare:.5f}")

# ---------- 1. dispersion and degeneracy ----------
for L in [8, 16]:
    K = K0_scalar(L)
    ev = np.sort(np.linalg.eigvalsh(K))
    ks = 2 * np.pi * np.arange(L) / L
    pred = []
    for kx in ks:
        if not (-np.pi / 2 - 1e-12 <= ((kx + np.pi) % (2 * np.pi)) - np.pi < np.pi / 2 - 1e-12):
            continue
        for ky in ks:
            r = 2 * np.sqrt(np.cos(kx) ** 2 + np.cos(ky) ** 2)
            pred += [4 - r, 4 + r]
    pred = np.sort(pred)
    print(f"L={L}: max |eig - Bloch formula| = {np.max(np.abs(ev - pred)):.2e}; lambda1 = {ev[0]:.6f} "
          f"(4-2sqrt2 = {4 - 2 * np.sqrt(2):.6f}); ground multiplicity (scalar) = {np.sum(np.abs(ev - ev[0]) < 1e-9)}; "
          f"first gap = {ev[2] - ev[0]:.6f} vs (1/sqrt2)(2pi/L)^2 = {(2 * np.pi / L) ** 2 / np.sqrt(2):.6f}; lambda_max = {ev[-1]:.4f}")

# ---------- 2. valley block restrictions ----------
L = 8
K = K0_scalar(L)
ev, V = np.linalg.eigh(K)
G = V[:, :2]
c8, s8 = np.cos(np.pi / 8), np.sin(np.pi / 8)
v1 = np.array([c8 if x % 2 == 0 else s8 for x in range(L) for y in range(L)])
v2 = np.array([(s8 if x % 2 == 0 else c8) * (-1) ** y for x in range(L) for y in range(L)])
v1 /= np.linalg.norm(v1); v2 /= np.linalg.norm(v2)
print("valley modes are eigenvectors:", np.linalg.norm(K @ v1 - ev[0] * v1), np.linalg.norm(K @ v2 - ev[0] * v2))
B0 = block_sites(L)[0]
print("block restriction v1|B ~", np.round(v1[B0] / np.linalg.norm(v1[B0]), 4), " v2|B ~", np.round(v2[B0] / np.linalg.norm(v2[B0]), 4),
      " inner product =", float(v1[B0] @ v2[B0]))
# per-block restriction Gram of ground space: should be (4/L^2) I_2
GB = G[B0, :]
print("ground-space block Gram (should be 4/L^2 * I = %.4f I):" % (4 / L**2), np.round(GB.T @ GB, 6).tolist())

# ---------- 3. two-grid rates ----------
def run_case(L, dh, scramble, label):
    Ks = K0_scalar(L)
    lam1 = np.sort(np.linalg.eigvalsh(Ks))[0]
    K = kron_color(Ks, dh)
    if scramble:
        g = [rand_so(dh) if dh > 1 else np.array([[rng.choice([-1.0, 1.0])]]) for _ in range(L * L)]
        Gm = np.zeros_like(K)
        for i in range(L * L):
            Gm[i * dh:(i + 1) * dh, i * dh:(i + 1) * dh] = g[i]
        K = Gm @ K @ Gm.T
    else:
        Gm = np.eye(K.shape[0])
    A = K + (mu - lam1) * np.eye(K.shape[0])
    evA, VA = np.linalg.eigh(A)
    Gs = VA[:, :2 * dh]                                    # exact ground space (2 dh dim)
    out = {}
    # (a) static Landau-gauge plain averaging, transported covariantly by the (known) gauge matrices
    n = L * L * dh
    cols = []
    for B in block_sites(L):
        Pc = np.zeros((n, dh))
        for s in B:
            Pc[s * dh:(s + 1) * dh, :] = 0.5 * Gm[s * dh:(s + 1) * dh, s * dh:(s + 1) * dh]
        cols.append(Pc)
    Pstat = np.hstack(cols)
    # (b) 1-slot adaptive from converged test vectors (dh random combos of exact ground modes)
    X1 = Gs @ rng.normal(size=(2 * dh, dh))
    P1 = prolongator_from_vectors(X1, L, dh, dh)
    # (b') 1-slot adaptive from 2dh converged vectors, keeping top dh singular directions per block
    X2 = Gs @ rng.normal(size=(2 * dh, 2 * dh))
    P1b = prolongator_from_vectors(X2, L, dh, dh)
    # (b'') 1-slot from NON-converged test vectors (few smoothing steps of random vectors)
    Xr = rng.normal(size=(n, 2 * dh))
    for _ in range(30):
        Xr = Xr - 0.14 * (A @ Xr)
        Xr, _ = np.linalg.qr(Xr)
    P1c = prolongator_from_vectors(Xr, L, dh, dh)
    # (c) 2-slot from converged vectors
    P2 = prolongator_from_vectors(X2, L, dh, 2 * dh)
    for name, P in [("static", Pstat), ("1slot(conv)", P1), ("1slot(top-dh of 2dh)", P1b), ("1slot(unconv)", P1c), ("2slot(conv)", P2)]:
        rho, E = two_grid_rho(A, P)
        cap = np.linalg.norm(P.T @ Gs, 'fro') ** 2 / (2 * dh)       # average capture over ground ONB
        mincap = np.min(np.linalg.eigvalsh(Gs.T @ P @ P.T @ Gs))
        fc10 = finite_cycle_rate(E, A, 10)
        fc30 = finite_cycle_rate(E, A, 30)
        out[name] = (rho, cap, mincap, fc10, fc30)
        xz = 1 - 8 * omega * mu / (1 - mincap) if mincap < 1 else float('nan')
        print(f"{label:28s} {name:22s} rho2G(asym)={rho:.5f}  avg cap={cap:.4f}  min cap={mincap:.4f}  XZ lower bnd={xz:.5f}  "
              f"10-cycle avg={fc10:.4f}  30-cycle avg={fc30:.4f}  speedup(asym)={np.log(rho) / np.log(rho_bare):.1f}x")
    sys.stdout.flush()
    return out

for L in [8, 16]:
    run_case(L, 1, False, f"Landau pi-flux L={L} dh=1")
run_case(16, 4, True, "Scrambled pi-flux L=16 dh=4")
run_case(32, 1, False, "Landau pi-flux L=32 dh=1")
