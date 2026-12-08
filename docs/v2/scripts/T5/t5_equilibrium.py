# T5 (E20, Proposition 5.12): equilibrium readout of a damped gyroscopic bistable medium is blind to edge orientation.
# Dynamics on a graph with arcs u->v (random orientation of the edges of a diluted 6x6 grid):
#     m s_i'' = c2 * sum_{j~i} (s_j - s_i) - lam (s_i^2 - 1) s_i + h - gam s_i' + sum_j G_ij s_j',
#     G skew: for an arc u->v, G_vu = +kappa, G_uv = -kappa (the gyroscopic term does no work).
# The source s is clamped at the excited value s_plus.  Constants: lam = 1, h = 0.355 (roots s_- = -0.7042,
# s_0 = -0.4404, s_+ = 1.1446), m = 1, gam = 1.5, c2 = 1.0.  RK4, dt = 0.02, T = 1200.
# For each graph and kappa in {0, 2, 10}: final excited set {i : s_i > s_0} vs the undirected component of the source
# and vs the directed-reachable set; final speed; max difference between the kappa = 0 and kappa > 0 end states.
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

LAM, H, M, GAM, C2 = 1.0, 0.355, 1.0, 1.5, 1.0
roots = np.sort(np.roots([LAM, 0.0, -LAM, -H]).real)
S_MINUS, S_ZERO, S_PLUS = roots
DT, T = 0.02, 1200.0


def make_graph(rng, n=6, keep=0.7):
    idx = lambda r, c: r * n + c
    arcs = []
    for r in range(n):
        for c in range(n):
            for dr, dc in ((0, 1), (1, 0)):
                r2, c2 = r + dr, c + dc
                if r2 < n and c2 < n and rng.random() < keep:
                    u, v = idx(r, c), idx(r2, c2)
                    arcs.append((u, v) if rng.random() < 0.5 else (v, u))
    return n * n, arcs


def closure(N, arcs, s, directed):
    adj = {i: [] for i in range(N)}
    for u, v in arcs:
        adj[u].append(v)
        if not directed:
            adj[v].append(u)
    seen, st = {s}, [s]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return seen


def simulate(N, arcs, src, kappa):
    L = np.zeros((N, N)); G = np.zeros((N, N))
    for u, v in arcs:
        L[u, v] += 1; L[v, u] += 1; L[u, u] -= 1; L[v, v] -= 1
        G[v, u] += kappa; G[u, v] -= kappa
    s = np.full(N, S_MINUS); v = np.zeros(N); s[src] = S_PLUS
    mask = np.ones(N); mask[src] = 0.0

    def acc(s, v):
        return mask * (C2 * (L @ s) - LAM * (s * s - 1) * s + H - GAM * v + G @ v) / M

    def energy(s, v):
        return 0.5 * M * v @ v - 0.5 * C2 * s @ (L @ s) + np.sum(LAM * (s ** 4 / 4 - s ** 2 / 2) - H * s)

    e_prev, e_increase = energy(s, v), 0.0
    for k in range(int(T / DT)):
        k1s, k1v = v, acc(s, v)
        k2s, k2v = v + 0.5 * DT * k1v, acc(s + 0.5 * DT * k1s, v + 0.5 * DT * k1v)
        k3s, k3v = v + 0.5 * DT * k2v, acc(s + 0.5 * DT * k2s, v + 0.5 * DT * k2v)
        k4s, k4v = v + DT * k3v, acc(s + DT * k3s, v + DT * k3v)
        s = s + DT / 6 * (k1s + 2 * k2s + 2 * k3s + k4s)
        v = v + DT / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if k % 50 == 0:
            e = energy(s, v); e_increase = max(e_increase, e - e_prev); e_prev = e
    return s, float(np.max(np.abs(v))), e_increase


rng = np.random.default_rng(20)
print(f"bistable roots: s_- = {S_MINUS:.4f}, s_0 = {S_ZERO:.4f}, s_+ = {S_PLUS:.4f}; c2 = {C2}, gamma = {GAM}, m = {M}")
n_graphs, eq_und, eq_dir, proper, max_diff, max_speed, max_rise = 12, 0, 0, 0, 0.0, 0.0, 0.0
for g in range(n_graphs):
    N, arcs = make_graph(rng)
    src = int(rng.integers(N))
    und = closure(N, arcs, src, directed=False)
    dirr = closure(N, arcs, src, directed=True)
    finals, sets = {}, {}
    for kappa in (0.0, 2.0, 10.0):
        s_end, vmax, rise = simulate(N, arcs, src, kappa)
        finals[kappa] = s_end; sets[kappa] = {i for i in range(N) if s_end[i] > S_ZERO}
        max_speed = max(max_speed, vmax); max_rise = max(max_rise, rise)
        eq_und += (sets[kappa] == und); eq_dir += (sets[kappa] == dirr)
    proper += (len(dirr) < len(und))
    d = max(float(np.max(np.abs(finals[k] - finals[0.0]))) for k in (2.0, 10.0))
    max_diff = max(max_diff, d)
    print(f"  graph {g:2d}: |undirected comp| = {len(und):2d}, |directed reach| = {len(dirr):2d}, "
          f"|excited| for kappa 0/2/10 = {len(sets[0.0])}/{len(sets[2.0])}/{len(sets[10.0])}, "
          f"max |s_end(kappa) - s_end(0)| = {d:.2e}")
print(f"excited set == undirected component: {eq_und}/{3 * n_graphs} runs; == directed-reachable set: {eq_dir}/{3 * n_graphs}")
print(f"graphs where directed reach is a proper subset of the undirected component: {proper}/{n_graphs}")
print(f"max final speed {max_speed:.2e}; max end-state difference across kappa {max_diff:.2e}; "
      f"max energy increase between samples {max_rise:.2e} (dissipative: should be <= ~0)")
