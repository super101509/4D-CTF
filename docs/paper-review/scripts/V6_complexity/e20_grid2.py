import numpy as np, networkx as nx, random
from scipy.integrate import solve_ivp
lam, h, c2, gam, m = 4.0, 1.42, 3.0, 1.5, 1.0   # Theorem 5.6 verification parameters (margin +2.3815)
sm, s0, sp = np.sort(np.roots([lam, 0, -lam, -h]).real)
def simulate(n, dir_edges, seed, kappa, T=300.0):
    W = np.zeros((n, n)); K = np.zeros((n, n))
    for (u, v) in dir_edges:
        W[u, v] = W[v, u] = 1.0; K[v, u] += kappa; K[u, v] -= kappa
    deg = W.sum(1)
    def f(t, y):
        s, v = y[:n], y[n:]
        a = (c2*(W @ s - deg*s) - lam*(s**2-1)*s + h - gam*v + K @ v)/m
        a[seed] = 0.0
        return np.concatenate([v, a])
    s_init = np.full(n, sm); s_init[seed] = sp
    sol = solve_ivp(f, (0, T), np.concatenate([s_init, np.zeros(n)]), method="DOP853", rtol=1e-9, atol=1e-11)
    return sol.y[:n, -1] > s0
random.seed(5)
Lg = 10
G = nx.grid_2d_graph(Lg, Lg)
idx = {v: i for i, v in enumerate(G.nodes())}
for trial in range(4):
    T = nx.random_spanning_tree(G, seed=100+trial)
    E = list(T.edges()) + [e for e in G.edges() if not T.has_edge(*e) and random.random() < 0.15]
    dir_edges = []
    for (a, b) in E:
        u, v = idx[a], idx[b]
        dir_edges.append((u, v) if random.random() < 0.5 else (v, u))
    D = nx.DiGraph(); D.add_nodes_from(range(Lg*Lg)); D.add_edges_from(dir_edges)
    sizes = {x: len(nx.descendants(D, x)) + 1 for x in D.nodes()}
    seed = max((x for x in D.nodes() if sizes[x] < 100), key=lambda x: sizes[x])
    dreach = nx.descendants(D, seed) | {seed}
    ureach = nx.node_connected_component(D.to_undirected(), seed)
    for kappa in [0.0, 2.0, 10.0]:
        ex = set(np.flatnonzero(simulate(Lg*Lg, dir_edges, seed, kappa)))
        print(f"maze {trial} kappa={kappa:4.1f}: |excited|={len(ex):3d} |directed-reachable|={len(dreach):3d} |undirected comp|={len(ureach):3d} "
              f"excited==undirected:{ex == ureach} excited==directed:{ex == dreach}", flush=True)
