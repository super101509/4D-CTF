import os
"""Frequency of (D15) unsound UNSAT and (D16) non-simple traced walks on random S5-labelled graphs.
Protocol 1B run with K_m = 120 = |G| (unconditional regime of Thm 4.3(3))."""
import sys, random
import numpy as np
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *

random.seed(1); np.random.seed(1)
TRANS = [rho(cyc((i, j))) for i in range(5) for j in range(i + 1, 5)]

def random_instance(kind):
    if kind == 'grid':
        nxg = nx.grid_2d_graph(4, 4)
        nodes = list(nxg.nodes()); m = {v: i for i, v in enumerate(nodes)}
        E = [(m[u], m[v]) for u, v in nxg.edges()]
        n = len(nodes)
    else:
        n = 10
        nxg = nx.gnm_random_graph(n, 14, seed=random.randrange(10**6))
        E = list(nxg.edges())
    G = Graph(n)
    for (u, v) in E:
        G.add_edge(u, v, random.choice(TRANS) if random.random() < 0.5 else I6)
    s, t = 0, n - 1
    greq = random.choice(ALL)
    return G, s, t, greq

stats = {}
for kind in ('grid', 'gnm'):
    nU = nUbad = nS = nSnonsimple = 0
    for trial in range(300):
        G, s, t, greq = random_instance(kind)
        H = 9
        verdict, walk, slots, ov = protocol1b(G, s, t, greq, Km=120, H=H)
        wu = unrestricted_bfs(G, s, t, greq, H=H)
        if verdict == 'UNSAT':
            nU += 1
            if wu is not None:
                nUbad += 1
        if verdict == 'SAT':
            nS += 1
            if len(set(walk)) < len(walk):
                nSnonsimple += 1
    print(f"{kind}: UNSAT={nU}, of which an unrestricted valid walk of length <= H exists: {nUbad}; "
          f"SAT={nS}, of which traced walk non-simple: {nSnonsimple}")
