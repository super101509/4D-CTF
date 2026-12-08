"""Does v2.0's declared domain D=(..., H, absorbed-t, no-s-return, K_m) make Protocol 1B's UNSAT exact?
Compares Algorithm 1 (v1.1, verbatim implementation from the V4 review scripts) with
 (a) an in-domain BFS on the restricted covering graph (walks never re-enter s, stop at first arrival at t, length<=H),
 (b) the unrestricted covering-graph BFS.
Also re-counts D16 (non-simple traced witnesses) which the domain declaration does not touch,
and K_hom under the two definitions."""
import os, sys, random
import numpy as np
import networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'paper-review', 'scripts', 'V4_routing_protocol'))
from protocol1b import Graph, protocol1b, unrestricted_bfs, rho, cyc, ALL, I6, key, M

def domain_bfs(G, s, t, greq, H):
    start = (s, key(I6)); seen = {start: I6}; frontier = [start]; at_t = set()
    for hop in range(H):
        nf = []
        for node in frontier:
            u = node[0]
            if u == t:
                continue                      # absorbed-t
            for v in G.adj[u]:
                if v == s:
                    continue                  # no-s-return
                Q = G.U[(v, u)] @ seen[node]; nk = (v, key(Q))
                if nk not in seen:
                    seen[nk] = Q; nf.append(nk)
        frontier = nf
    return (t, key(greq)) in seen, seen

def khom(seen, n):
    cnt = {v: 0 for v in range(n)}
    for (v, k) in seen: cnt[v] += 1
    return max(cnt.values())

T01 = rho(cyc((0, 1)))
# D15 example 1 (re-enter s) and example 2 (pass through t)
G = Graph(4); s, t, a, b = 0, 1, 2, 3
G.add_edge(s, t, I6); G.add_edge(s, a, T01); G.add_edge(a, b, I6); G.add_edge(b, s, I6)
greq = G.U[(t, s)] @ G.U[(s, b)] @ G.U[(b, a)] @ G.U[(a, s)]
ok, seen = domain_bfs(G, s, t, greq, 10)
print("Ex1: in-domain reachable:", ok, "; K_hom(domain) =", khom(seen, 4), "; Protocol1B K_m=2:", protocol1b(G, s, t, greq, 2, 10)[0],
      "; unrestricted walk:", unrestricted_bfs(G, s, t, greq, 10))
G2 = Graph(4); s, t, c, d = 0, 1, 2, 3
G2.add_edge(s, t, I6); G2.add_edge(t, c, T01); G2.add_edge(c, d, I6); G2.add_edge(d, t, I6)
greq2 = G2.U[(t, d)] @ G2.U[(d, c)] @ G2.U[(c, t)] @ G2.U[(t, s)]
ok2, seen2 = domain_bfs(G2, s, t, greq2, 10)
print("Ex2: in-domain reachable:", ok2, "; Protocol1B K_m=120:", protocol1b(G2, s, t, greq2, 120, 10)[0],
      "; unrestricted walk:", unrestricted_bfs(G2, s, t, greq2, 10))

random.seed(3); np.random.seed(3)
TRANS = [rho(cyc((i, j))) for i in range(5) for j in range(i + 1, 5)]
for kind in ('grid4x4', 'gnm10_14'):
    st = dict(n=0, sat=0, unsat=0, ovf=0, unsat_wrong_domain=0, sat_wrong_domain=0, unsat_wrong_unrestricted=0,
              sat_nonsimple=0, km_small_ovf=0, km_small_unsat_wrong_domain=0)
    for trial in range(250):
        if kind == 'grid4x4':
            nxg = nx.grid_2d_graph(4, 4); nodes = list(nxg.nodes()); mp = {v: i for i, v in enumerate(nodes)}
            E = [(mp[u], mp[v]) for u, v in nxg.edges()]; n = 16
        else:
            n = 10; nxg = nx.gnm_random_graph(n, 14, seed=random.randrange(10**6)); E = list(nxg.edges())
        G = Graph(n)
        for (u, v) in E:
            G.add_edge(u, v, random.choice(TRANS) if random.random() < 0.5 else I6)
        s, t = 0, n - 1; greq = random.choice(ALL); H = 9
        v1, w1, slots, ov = protocol1b(G, s, t, greq, Km=120, H=H)
        dom, seen = domain_bfs(G, s, t, greq, H)
        unr = unrestricted_bfs(G, s, t, greq, H) is not None
        st['n'] += 1
        if v1 == 'SAT':
            st['sat'] += 1; st['sat_wrong_domain'] += (not dom); st['sat_nonsimple'] += (len(set(w1)) < len(w1))
        elif v1 == 'UNSAT':
            st['unsat'] += 1; st['unsat_wrong_domain'] += dom; st['unsat_wrong_unrestricted'] += unr
        else:
            st['ovf'] += 1
        # small K_m: overflow semantics (OVERFLOW_INCOMPLETE must never coexist with a wrong UNSAT)
        kh = khom(seen, n)
        v2 = protocol1b(G, s, t, greq, Km=2, H=H)[0]
        st['km_small_ovf'] += (v2 == 'OVERFLOW')
        st['km_small_unsat_wrong_domain'] += (v2 == 'UNSAT' and dom)
    print(kind, st)
