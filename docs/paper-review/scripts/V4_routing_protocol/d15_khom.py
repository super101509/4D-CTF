import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *
T01 = rho(cyc((0, 1)))
G = Graph(4); s, t, a, b = 0, 1, 2, 3
G.add_edge(s, t, I6); G.add_edge(s, a, T01); G.add_edge(a, b, I6); G.add_edge(b, s, I6)
H = 10
# K_hom(i) per Thm 4.3: distinct elements reachable from (s,I) to i by t-avoiding walks of length <= H
reach = {v: set() for v in range(4)}
frontier = {(s, key(I6)): I6}
reach[s].add(key(I6))
for hop in range(H):
    nf = {}
    for (u, k), P in frontier.items():
        if u == t: continue              # walk may END at t but not pass through it
        for v in G.adj[u]:
            Q = G.U[(v, u)] @ P
            nk = (v, key(Q))
            if key(Q) not in reach[v]:
                reach[v].add(key(Q)); nf[nk] = Q
    frontier = nf
print("K_hom(i) per Thm 4.3 definition:", {v: len(reach[v]) for v in range(4)}, "-> K_hom =", max(len(r) for r in reach.values()))
greq = G.U[(t, s)] @ G.U[(s, b)] @ G.U[(b, a)] @ G.U[(a, s)]
print("g_req reachable at t by a t-avoiding walk of length <= H:", key(greq) in reach[t])
v, w, slots, ov = protocol1b(G, s, t, greq, Km=2, H=H)
print("Protocol 1B with K_m = 2 >= K_hom:", v, "overflow =", ov)
