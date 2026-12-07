import os
"""D16 on random instances: when Protocol 1B returns SAT with a non-simple traced walk,
(a) does the opened edge set contain a strictly shorter s->t walk (paper's semantics: no re-entry to s,
    t absorbing) with wrong holonomy?  (b) linear-transport readout on the opened gate pattern
    (connection-Laplacian harmonic extension Phi_s=I, Phi_t=0, flux into t), polar-projected: equals g_req?
Also the same readout for SAT cases with simple traced walks (control)."""
import sys, random
import numpy as np
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *

random.seed(7); np.random.seed(7)
TRANS = [rho(cyc((i, j))) for i in range(5) for j in range(i + 1, 5)]

def readout(G, opened, s, t):
    verts = sorted(set(v for e in opened for v in e))
    interior = [v for v in verts if v not in (s, t)]
    idx = {v: i for i, v in enumerate(interior)}
    n = len(interior)
    A = np.zeros((6 * n, 6 * n)); R = np.zeros((6 * n, 6))
    pins = {s: I6, t: np.zeros((6, 6))}
    for e in opened:
        u, v = tuple(e)
        for (x, y) in ((u, v), (v, u)):
            if x in idx:
                i = idx[x]
                A[6*i:6*i+6, 6*i:6*i+6] += np.eye(6)
                if y in idx:
                    A[6*i:6*i+6, 6*idx[y]:6*idx[y]+6] -= G.U[(x, y)]
                else:
                    R[6*i:6*i+6] += G.U[(x, y)] @ pins[y]
    X = np.linalg.solve(A, R) if n else np.zeros((0, 6))
    Phi = dict(pins); Phi.update({v: X[6*idx[v]:6*idx[v]+6] for v in interior})
    flux = sum(G.U[(t, u)] @ Phi[u] for e in opened for u in e if (t in e and u != t))
    Uu, S_, Vt = np.linalg.svd(flux)
    return Uu @ Vt, S_ / S_.max()

def shorter_wrong(G, opened, s, t, L):
    adj = {}
    for e in opened:
        u, v = tuple(e); adj.setdefault(u, []).append(v); adj.setdefault(v, []).append(u)
    # BFS over (vertex, element) restricted to opened edges, paper's semantics
    from collections import deque
    start = (s, key(I6)); seen = {start: (I6, 0)}; dq = deque([start]); res = []
    while dq:
        node = dq.popleft(); P, d = seen[node]
        if node[0] == t or d >= L: continue
        for v in adj[node[0]]:
            if v == s: continue
            Q = G.U[(v, node[0])] @ P; nk = (v, key(Q))
            if nk not in seen:
                seen[nk] = (Q, d + 1); dq.append(nk)
    return [(d, round(M(P, greq_glob), 3)) for (v, k), (P, d) in seen.items() if v == t and d < L]

stats = {'nonsimple': 0, 'nonsimple_with_shorter_wrong': 0, 'nonsimple_readout_ok': 0, 'simple': 0, 'simple_readout_ok': 0}
for trial in range(400):
    n = 10
    nxg = nx.gnm_random_graph(n, 14, seed=random.randrange(10**6))
    G = Graph(n)
    for (u, v) in nxg.edges():
        G.add_edge(u, v, random.choice(TRANS) if random.random() < 0.5 else I6)
    s, t = 0, n - 1
    greq_glob = random.choice(ALL)
    verdict, walk, slots, ov = protocol1b(G, s, t, greq_glob, Km=120, H=9)
    if verdict != 'SAT':
        continue
    opened = set(frozenset(e) for e in zip(walk[:-1], walk[1:]))
    polar, sv = readout(G, opened, s, t)
    ok = np.allclose(polar, greq_glob, atol=1e-8) and sv.min() > 1 - 1e-9
    if len(set(walk)) < len(walk):
        stats['nonsimple'] += 1
        sw = shorter_wrong(G, opened, s, t, len(walk) - 1)
        stats['nonsimple_with_shorter_wrong'] += any(m < 1 for d, m in sw)
        stats['nonsimple_readout_ok'] += ok
    else:
        stats['simple'] += 1
        stats['simple_readout_ok'] += ok
print(stats)
