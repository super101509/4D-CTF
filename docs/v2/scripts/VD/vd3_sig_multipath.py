"""VD-3: v2.0 rule D.1 (sig waveguide: pure-gauge flat torus or acyclic XY-tree + DFE).

1. Flat (pure gauge) U_ij = g_i g_j^T: every path transport telescopes to g_t g_s^T; a positive multi-path sum is
   (sum of weights) * g_t g_s^T -> cond = 1, zero angle distortion.  Also: the full linear response (resolvent of the
   covariant Laplacian) between s and t is (scalar Green's function) * g_t g_s^T at every complex frequency.
2. Curved (natural model): 4x4 torus, s = (0,0), t = (2,2) (24 equal-length shortest paths, length 4) and
   t = (1,2) (6 paths); H = sum over shortest paths of the path-ordered transport (left multiplication along the path).
   Haar-random SO(d) links (d = 4, 8) and a uniform non-Abelian 'Landau-gauge' flux. Report cond(H) and
   sigma_min(H) / sigma_min(H_flat) (H_flat = n_paths * orthogonal).
3. Trees: every connection on a tree is pure gauge (so 'XY-tree' mode is a special case of flatness).
4. ZF matrix equaliser on the curved channel: noise amplification, decision accuracy with 10% noise.
5. DFE toy: y_n = x_n + a x_{n-1} + noise, a = 0.85, alphabets BPSK / 4-PAM / signed basis vectors; accuracy with
   and without (ideal-feedback) DFE -> shows the no-equaliser accuracy is alphabet/noise dependent.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
from scipy.stats import special_ortho_group
from scipy.linalg import polar, logm

L = 4


def site(x, y):
    return (x % L, y % L)


def shortest_paths(s, t):
    """all shortest lattice paths on the L x L torus from s to t (as lists of sites)"""
    dxs = (t[0] - s[0]) % L
    dys = (t[1] - s[1]) % L
    optx = [(+1, dxs)] if dxs < L - dxs else ([(-1, L - dxs)] if L - dxs < dxs else [(+1, dxs), (-1, L - dxs)])
    opty = [(+1, dys)] if dys < L - dys else ([(-1, L - dys)] if L - dys < dys else [(+1, dys), (-1, L - dys)])
    if dxs == 0:
        optx = [(+1, 0)]
    if dys == 0:
        opty = [(+1, 0)]
    paths = []
    for (sx, nx_), (sy, ny_) in itertools.product(optx, opty):
        for pos in itertools.combinations(range(nx_ + ny_), nx_):
            steps = [(sx, 0) if k in pos else (0, sy) for k in range(nx_ + ny_)]
            p = [s]
            for st in steps:
                p.append(site(p[-1][0] + st[0], p[-1][1] + st[1]))
            paths.append(p)
    return paths


def make_links(d, kind, rng, g=None, R=None):
    U = {}
    for x in range(L):
        for y in range(L):
            i = (x, y)
            for (dx, dy) in [(1, 0), (0, 1)]:
                j = site(x + dx, y + dy)
                if kind == 'haar':
                    M = special_ortho_group.rvs(d, random_state=rng)
                elif kind == 'pure':
                    M = g[i] @ g[j].T
                elif kind == 'landau':
                    # U_{i <- j}: x-links identity, y-links R^x  (holonomy per plaquette ~ R^{+-1})
                    M = np.eye(d) if dx == 1 else np.linalg.matrix_power(R, x)
                U[(i, j)] = M          # transport from j to i: phi_i = U_ij phi_j
                U[(j, i)] = M.T
    return U


def path_transport(U, p):
    T = np.eye(U[next(iter(U))].shape[0])
    for a, b in zip(p[:-1], p[1:]):
        T = U[(b, a)] @ T            # Phi_{b} = U_{b,a} Phi_a (left multiplication)
    return T


def channel(U, paths):
    return sum(path_transport(U, p) for p in paths)


rng = np.random.default_rng(7)
print("=== 1. pure-gauge flat connection ===")
for d in [4, 8]:
    g = {(x, y): special_ortho_group.rvs(d, random_state=rng) for x in range(L) for y in range(L)}
    U = make_links(d, 'pure', rng, g=g)
    for t in [(2, 2), (1, 2), (1, 0)]:
        paths = shortest_paths((0, 0), t)
        Ts = [path_transport(U, p) for p in paths]
        ref = g[t] @ g[(0, 0)].T
        dev = max(np.abs(T - ref).max() for T in Ts)
        H = sum(Ts)
        sv = np.linalg.svd(H, compute_uv=False)
        Q, _ = polar(H)
        ang = np.max(np.abs(np.angle(np.linalg.eigvals(Q.T @ ref)))) * 180 / np.pi
        print(f" d={d} t={t}: {len(paths)} paths, max|T_p - g_t g_s^T| = {dev:.1e}, cond(H) = {sv[0] / sv[-1]:.6f}, "
              f"sigma = {sv[0]:.4f} (= n_paths), angle distortion = {ang:.2e} deg")
    # full linear response: covariant Laplacian K = D (Lap x I) D^T with D = blockdiag(g_i)
    sites = [(x, y) for x in range(L) for y in range(L)]
    sidx = {s: k for k, s in enumerate(sites)}
    n = len(sites) * d
    K = np.zeros((n, n))
    for (i, j), M in U.items():
        a, b = sidx[i], sidx[j]
        K[a * d:(a + 1) * d, a * d:(a + 1) * d] += np.eye(d)
        K[a * d:(a + 1) * d, b * d:(b + 1) * d] -= M
    worst = 0
    for zc in [0.3 + 0.2j, -1.0 + 0.5j, 2.0 + 0.01j]:
        Rz = np.linalg.inv(zc * np.eye(n) - K)
        for t in [(2, 2), (1, 2)]:
            B = Rz[sidx[t] * d:(sidx[t] + 1) * d, 0:d]
            ref = g[t] @ g[(0, 0)].T
            scal = np.trace(B @ ref.T) / d
            worst = max(worst, np.abs(B - scal * ref).max() / np.abs(scal))
    print(f" d={d}: resolvent block (t,s) of the covariant Laplacian = scalar * g_t g_s^T, max rel. deviation = {worst:.1e}")

print("\n=== 2. curved connections: multi-path channel H = sum_p T_p ===")
for d in [4, 8]:
    for t in [(2, 2), (1, 2)]:
        paths = shortest_paths((0, 0), t)
        res = []
        for seed in range(2000):
            r = np.random.default_rng(seed)
            U = make_links(d, 'haar', r)
            sv = np.linalg.svd(channel(U, paths), compute_uv=False)
            res.append((sv[0] / sv[-1], 1 - sv[-1] / len(paths)))
        R = np.array(res)
        q = np.percentile(R[:, 0], [5, 25, 50, 75, 95])
        q2 = np.percentile(R[:, 1] * 100, [5, 25, 50, 75, 95])
        frac = np.mean((R[:, 0] > 13.4) & (R[:, 0] < 15.4))
        print(f" Haar d={d} t={t} ({len(paths)} paths): cond pct5/25/50/75/95 = {np.round(q, 2)}; "
              f"sigma_min drop (%) = {np.round(q2, 2)}; P(cond in [13.4,15.4]) = {frac:.3f}")
# uniform non-Abelian flux (Landau gauge): plaquette holonomy conjugate to R^{+-1}
for d in [4]:
    for ang in [np.pi / 2, np.pi / 3, np.pi]:
        R = np.eye(d)
        c, s_ = np.cos(ang), np.sin(ang)
        R[:2, :2] = [[c, -s_], [s_, c]]
        if L % 4 and ang == np.pi / 2:
            pass
        U = make_links(d, 'landau', rng, R=R)
        for t in [(2, 2), (1, 2)]:
            paths = shortest_paths((0, 0), t)
            sv = np.linalg.svd(channel(U, paths), compute_uv=False)
            print(f" Landau flux angle={ang * 180 / np.pi:5.1f} deg (torus-consistent only if R^L = I: "
                  f"{np.allclose(np.linalg.matrix_power(R, L), np.eye(d))}) t={t}: singular values {np.round(sv, 3)}, "
                  f"cond = {sv[0] / max(sv[-1], 1e-300):.3e}")

print("\n=== 3. trees: any connection on a tree is pure gauge ===")
for d in [4, 8]:
    r = np.random.default_rng(3)
    U = make_links(d, 'haar', r)
    # XY-tree rooted at (0,0): x-axis spine then y-branches (spanning tree of the torus)
    tree_edges = [((x, 0), (x + 1, 0)) for x in range(L - 1)] + [((x, y), (x, y + 1)) for x in range(L) for y in range(L - 1)]
    g = {(0, 0): np.eye(d)}
    for (a, b) in tree_edges:          # parent a, child b; want U_{b a} = g_b g_a^T
        g[b] = U[(b, a)] @ g[a]
    dev = max(np.abs(U[(b, a)] - g[b] @ g[a].T).max() for a, b in tree_edges)
    # unique path from root to every node: transport = g_t g_root^T
    print(f" d={d}: spanning XY-tree, max |U_ba - g_b g_a^T| over tree edges = {dev:.1e} -> flat on the tree")

print("\n=== 4. zero-forcing matrix equaliser on the curved 24-path channel (d=4), 10% noise ===")
d = 4
paths = shortest_paths((0, 0), (2, 2))
codebook = np.vstack([np.eye(d), -np.eye(d)])      # signed basis vectors
for seed in [0, 1, 2, 3]:
    r = np.random.default_rng(seed)
    U = make_links(d, 'haar', r)
    H = channel(U, paths)
    sv = np.linalg.svd(H, compute_uv=False)
    Hinv = np.linalg.inv(H)
    ntr = 20000
    xs = codebook[r.integers(0, 2 * d, ntr)]
    sig_pow = np.linalg.norm(H, 'fro') / np.sqrt(d)  # rms gain
    noise = 0.10 * sig_pow * r.standard_normal((ntr, d)) / np.sqrt(d)
    y = xs @ H.T + noise
    xh = y @ Hinv.T
    dec = codebook[np.argmax(xh @ codebook.T, axis=1)]
    acc = np.mean(np.all(dec == xs, axis=1))
    # flat channel with same total gain for reference: noise amplification 1
    print(f" seed {seed}: cond(H) = {sv[0] / sv[-1]:6.2f}, ZF noise gain (rms) = {np.linalg.norm(Hinv, 'fro') * sig_pow / np.sqrt(d):6.2f}x, "
          f"ZF accuracy = {acc:.4f}")

print("\n=== 5. DFE toy (ISI a = 0.85, Gaussian noise sigma = 0.1 per component, 200000 symbols) ===")
a = 0.85
r = np.random.default_rng(11)
alphabets = {
    'BPSK {+-1}': np.array([[-1.0], [1.0]]),
    '4-PAM {+-1,+-3}/3': np.array([[-1.0], [-1 / 3], [1 / 3], [1.0]]),
    'signed basis B_4 (8 symbols)': np.vstack([np.eye(4), -np.eye(4)]),
    'one-hot e_k in R^5 (5 symbols)': np.eye(5),
}
for name, C in alphabets.items():
    nsym = 200000
    k = r.integers(0, len(C), nsym)
    x = C[k]
    y = x.copy()
    y[1:] += a * x[:-1]
    y += 0.1 * r.standard_normal(y.shape)
    dec_raw = np.argmin(((y[:, None, :] - C[None, :, :]) ** 2).sum(-1), axis=1)
    acc_raw = np.mean(dec_raw == k)
    # DFE with decision feedback (real decisions, error propagation included)
    kh = np.empty(nsym, int)
    prev = np.zeros(C.shape[1])
    for n_ in range(nsym):
        z = y[n_] - a * prev
        kh[n_] = np.argmin(((z - C) ** 2).sum(-1))
        prev = C[kh[n_]]
    acc_dfe = np.mean(kh == k)
    print(f" {name:32s}: no equaliser {acc_raw * 100:6.2f}%   DFE {acc_dfe * 100:7.3f}%")
