"""Chapter 4, Proposition 4.10 (pigeonhole in the transport-register model), Corollary 4.11
(escapes) and Proposition 4.9 (overflow side-effects, parts (6a)/(6b)).

(1) bottleneck family B_K: s -x_j- u - t, branch labels h_1..h_K distinct; K_hom(D) per vertex.
(2) Algorithm 1 is target-oblivious: slot contents at v != t identical for all K targets.
(3) single pass with K_m < K: exactly K - K_m targets end OVERFLOW_INCOMPLETE; K_m >= K exact.
(4) T-pass schedule (first hop restricted to a block of K_m branches per pass) is exact on B_K with
    T = ceil(K/K_m): the bound K_m T >= K is tight on B_K.
(5) escapes (outside the model): a target-aware forward pass (after a backward pass from t) solves
    every B_K instance with ONE register per vertex.
(6) overflow side-effects: (a) under overflow a SAT witness need not be shortest;
    (b) with the v1.1 t-rule, t itself overflows; the refined t-rule removes this.
"""
import os
import sys
import math
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import Rep, LGraph, protocol1b, khom, domain_bfs, check_chain, compose

rep = Rep(5, 6)
TAU = 0.75
I = rep.e
rng = np.random.default_rng(11)


def bottleneck(K, labels):
    """s=0, t=1, u=2, x_j = 3..K+2 ; U_{x_j s} = h_j, U_{u x_j} = I, U_{t u} = I"""
    G = LGraph(K + 3, rep)
    for j in range(K):
        G.add_edge(0, 3 + j, labels[j])
        G.add_edge(3 + j, 2, I)
    G.add_edge(2, 1, I)
    return G


def run_restricted_first_hop(G, s, t, g, H, Km, allowed):
    """Algorithm 1 with the first hop restricted to neighbours in `allowed` (one pass of the
    T-pass schedule).  Implemented by deleting the other s-edges in a copy (target-oblivious)."""
    G2 = G.copy()
    for v in list(G2.adj[s]):
        if v not in allowed:
            G2.remove_edge(s, v)
    return protocol1b(G2, s, t, g, H, Km, TAU)


print("(1)-(3) bottleneck family B_K, H = 6")
for K in (3, 5, 8, 12, 24):
    labels = [int(x) for x in rng.choice(120, size=K, replace=False)]
    G = bottleneck(K, labels)
    H = 6
    kall, knt, R, _ = khom(G, 0, 1, H)
    per = {name: len(R[v]) for name, v in (("u", 2), ("x_1", 3), ("t", 1))}
    line = f"  K={K:>2}: K_hom(D)={kall} (u:{per['u']}, x_1:{per['x_1']}, t:{per['t']})"
    # (2) target-obliviousness of the forward pass
    Km = max(1, K - 2)
    ref = None
    oblivious = True
    for j in range(K):
        c = protocol1b(G, 0, 1, labels[j], H, Km, TAU)
        snap = {v: [tuple(o[:2]) + (o[2],) for o in c['slots'][v]] for v in range(G.n) if v != 1}
        if ref is None:
            ref = snap
        elif snap != ref:
            oblivious = False
    line += f"; forward slots identical over all {K} targets: {oblivious}"
    print(line)
    for Km in sorted({1, max(1, K // 2), K - 1, K}):
        res = [protocol1b(G, 0, 1, labels[j], H, Km, TAU)['verdict'] for j in range(K)]
        nsat = res.count('SAT')
        novf = res.count('OVERFLOW_INCOMPLETE')
        print(f"      K_m={Km:>2}: SAT {nsat:>2}/{K}, OVERFLOW_INCOMPLETE {novf:>2}, "
              f"UNSAT_IN_DOMAIN {res.count('UNSAT_IN_DOMAIN')}  (pigeonhole predicts >= {max(0, K - Km)} non-SAT)")

print("\n(4) T-pass schedule on B_K (pass p explores first hops x_j, j in block p of size K_m)")
for K, Km in ((5, 2), (8, 3), (12, 4), (24, 5)):
    labels = [int(x) for x in rng.choice(120, size=K, replace=False)]
    G = bottleneck(K, labels)
    T = math.ceil(K / Km)
    blocks = [set(range(3 + p * Km, 3 + min(K, (p + 1) * Km))) for p in range(T)]
    ok_all, ovf_any = True, False
    for j in range(K):
        verdicts = []
        for p in range(T):
            c = run_restricted_first_hop(G, 0, 1, labels[j], 6, Km, blocks[p])
            verdicts.append(c['verdict'])
            ovf_any |= c['overflow']
            if c['verdict'] == 'SAT':
                ok, _, _ = check_chain(G, c)
                ok_all &= ok
        ok_all &= ('SAT' in verdicts)
    # a target with no witness: all passes overflow-free and none SAT => UNSAT_IN_DOMAIN
    absent = [g for g in range(120) if g not in labels][0]
    vs = [run_restricted_first_hop(G, 0, 1, absent, 6, Km, blocks[p]) for p in range(T)]
    unsat_ok = all(c['verdict'] == 'UNSAT_IN_DOMAIN' for c in vs)
    print(f"  K={K:>2}, K_m={Km}: T={T} passes (K_m*T={Km*T} >= K): all {K} targets SAT & sound: {ok_all}; "
          f"overflow in any pass: {ovf_any}; absent target certified UNSAT_IN_DOMAIN: {unsat_ok}")

print("\n(5) target-aware algorithm (outside the model): backward pass from (t, g_target), then a forward")
print("    pass that stores at v only elements from which (t, g_target) is reachable in the remaining hops")


def backward_need(G, s, t, g, H):
    """B[v] = set of elements h at v from which (t,g) is reachable in G~_D within H - (hop) steps;
    computed as reverse BFS from (t,g): arc (u,x)->(v,U_vu x) reversed is (v,y)->(u,U_vu^{-1} y)."""
    need = {(t, g): 0}
    frontier = [(t, g)]
    for step in range(H):
        nxt = []
        for (v, y) in frontier:
            if v == s:
                continue
            for u in G.adj[v]:
                if u == t:           # arcs leave t never (absorbing)
                    continue
                if v == s:
                    continue
                x = int(rep.inv[G.lab[(v, u)]])
                xu = int(rep.mul[x, y])
                if (u, xu) not in need:
                    need[(u, xu)] = step + 1
                    nxt.append((u, xu))
        frontier = nxt
    return need


for K in (5, 12, 24):
    labels = [int(x) for x in rng.choice(120, size=K, replace=False)]
    G = bottleneck(K, labels)
    worst = 0
    solved = 0
    for j in range(K):
        need = backward_need(G, 0, 1, labels[j], 6)
        dist = domain_bfs(G, 0, 1, 6)
        stored = {}
        for (v, x), dd in dist.items():
            if (v, x) in need and dd + need[(v, x)] <= 6:
                stored.setdefault(v, set()).add(x)
        worst = max(worst, max(len(x) for x in stored.values()))
        solved += (1, labels[j]) in dist and (0, I) in need
    print(f"  K={K:>2}: targets solved {solved}/{K}; max registers needed per vertex = {worst} (model bound for "
          f"target-oblivious algorithms: K_m >= {K})")

print("\n(6a) overflow can make the SAT witness non-shortest (refined t-rule)")
# s=0,t=1,u=2,a1..a3=3..5, w=6, w2=7 ; s-a_i (h_i), a_i-u (I), u-t (I), a3-w-w2-t (I)
h = [int(x) for x in rng.choice(120, size=3, replace=False)]
G = LGraph(8, rep)
for i in range(3):
    G.add_edge(0, 3 + i, h[i])
    G.add_edge(3 + i, 2, I)
G.add_edge(2, 1, I)
G.add_edge(5, 6, I)
G.add_edge(6, 7, I)
G.add_edge(7, 1, I)
dist = domain_bfs(G, 0, 1, 6)
for Km in (2, 3):
    c = protocol1b(G, 0, 1, h[2], 6, Km, TAU, t_rule='refined')
    ok, walk, _ = check_chain(G, c)
    print(f"  K_m={Km}: {c['verdict']}, overflow={c['overflow']}, witness {walk} (length {len(walk)-1}); "
          f"shortest in-domain witness length = {dist[(1, h[2])]}; sound={ok}")

print("\n(6b) target-slot overflow under the v1.1 t-rule (K parallel 2-paths s-y_j-t, witness of length 3)")
K = 4
hh = [int(x) for x in rng.choice(120, size=K + 1, replace=False)]
G = LGraph(K + 4, rep)
for j in range(K):
    G.add_edge(0, 2 + j, hh[j])
    G.add_edge(2 + j, 1, I)
z, z2 = K + 2, K + 3
G.add_edge(0, z, hh[K])
G.add_edge(z, z2, I)
G.add_edge(z2, 1, I)
kall, knt, _, _ = khom(G, 0, 1, 5)
for rule in ('v11', 'refined'):
    for Km in (1, K, K + 1):
        c = protocol1b(G, 0, 1, hh[K], 5, Km, TAU, t_rule=rule)
        print(f"  t-rule={rule:<8} K_m={Km}: {c['verdict']:<20} overflow={c['overflow']}  "
              f"(K_hom(D)={kall}, K_hom excluding t={knt})")
