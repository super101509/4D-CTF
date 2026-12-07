import os
import sys, random
import numpy as np
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *
random.seed(1); np.random.seed(1)
TRANS = [rho(cyc((i, j))) for i in range(5) for j in range(i + 1, 5)]
cnt = {'bad': 0, 'fixed_by_allow_s': 0, 'fixed_by_passthrough_t': 0, 'fixed_by_both_only': 0}
nonsimple_lengths = []
for trial in range(300):
    n = 10
    nxg = nx.gnm_random_graph(n, 14, seed=random.randrange(10**6))
    G = Graph(n)
    for (u, v) in nxg.edges():
        G.add_edge(u, v, random.choice(TRANS) if random.random() < 0.5 else I6)
    s, t = 0, n - 1
    greq = random.choice(ALL)
    H = 9
    v1, w1, _, _ = protocol1b(G, s, t, greq, Km=120, H=H)
    if v1 == 'UNSAT' and unrestricted_bfs(G, s, t, greq, H) is not None:
        cnt['bad'] += 1
        a = protocol1b(G, s, t, greq, Km=120, H=H, exclude_s=False)[0] == 'SAT'
        b = protocol1b(G, s, t, greq, Km=120, H=H, absorb_t=False)[0] == 'SAT'
        c = protocol1b(G, s, t, greq, Km=120, H=H, exclude_s=False, absorb_t=False)[0] == 'SAT'
        cnt['fixed_by_allow_s'] += a
        cnt['fixed_by_passthrough_t'] += b
        cnt['fixed_by_both_only'] += (c and not a and not b)
    if v1 == 'SAT' and len(set(w1)) < len(w1):
        nonsimple_lengths.append(len(w1) - 1)
print(cnt)
print("non-simple traced walk lengths:", sorted(nonsimple_lengths))
