import os
"""Candidate rigorous fix for D15 if unrestricted-walk semantics is wanted:
add pendant source s* -- s and sink t -- t* with identity links, run Algorithm 1 from s* to t* with H+2.
Walks s*->s->...->t->t* that never re-enter s* and stop at first arrival at t* are exactly the
unrestricted s->t walks of length <= H (they may revisit s and pass through t)."""
import sys, random
import numpy as np
import networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'paper-review', 'scripts', 'V4_routing_protocol'))
from protocol1b import Graph, protocol1b, unrestricted_bfs, rho, cyc, ALL, I6

def with_pendants(G, s, t):
    n = G.n; G2 = Graph(n + 2)
    for (v, u), U in G.U.items():
        if (u, v) not in G2.U:
            G2.add_edge(u, v, U)   # add_edge stores U_vu for transport u->v and its transpose
    G2.add_edge(n, s, I6); G2.add_edge(t, n + 1, I6)
    return G2, n, n + 1

random.seed(11); np.random.seed(11)
TRANS = [rho(cyc((i, j))) for i in range(5) for j in range(i + 1, 5)]
mism = tot = sat = 0
for trial in range(300):
    n = 10; nxg = nx.gnm_random_graph(n, 14, seed=random.randrange(10**6))
    G = Graph(n)
    for (u, v) in nxg.edges():
        G.add_edge(u, v, random.choice(TRANS) if random.random() < 0.5 else I6)
    s, t = 0, n - 1; greq = random.choice(ALL); H = 7
    unr = unrestricted_bfs(G, s, t, greq, H) is not None
    G2, ss, tt = with_pendants(G, s, t)
    v = protocol1b(G2, ss, tt, greq, Km=120, H=H + 2)[0]
    tot += 1; sat += unr; mism += ((v == 'SAT') != unr)
print("pendant construction vs unrestricted BFS: mismatches %d / %d (unrestricted SAT instances: %d)" % (mism, tot, sat))
# the two D15 counterexamples
T01 = rho(cyc((0, 1)))
G = Graph(4); s, t, a, b = 0, 1, 2, 3
G.add_edge(s, t, I6); G.add_edge(s, a, T01); G.add_edge(a, b, I6); G.add_edge(b, s, I6)
greq = G.U[(t, s)] @ G.U[(s, b)] @ G.U[(b, a)] @ G.U[(a, s)]
G2, ss, tt = with_pendants(G, s, t); print("Ex1 with pendants:", protocol1b(G2, ss, tt, greq, 120, 12)[:2])
G3 = Graph(4); s, t, c, d = 0, 1, 2, 3
G3.add_edge(s, t, I6); G3.add_edge(t, c, T01); G3.add_edge(c, d, I6); G3.add_edge(d, t, I6)
greq3 = G3.U[(t, d)] @ G3.U[(d, c)] @ G3.U[(c, t)] @ G3.U[(t, s)]
G4, ss, tt = with_pendants(G3, s, t); print("Ex2 with pendants:", protocol1b(G4, ss, tt, greq3, 120, 12)[:2])
