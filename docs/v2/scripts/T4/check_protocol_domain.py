"""Chapter 4, Theorems 4.6-4.8 / Proposition 4.9: Protocol 1B under the v2.0 declared domain.

Part A  v1.1 counterexamples (review D15/D16): outside the domain -> UNSAT_IN_DOMAIN is correct.
Part B  random S5-labelled graphs: Protocol 1B (v1.1 Algorithm 1 verbatim, v2.0 three-state
        output) against an independent BFS on the restricted covering graph G~_D and, on small
        instances, against brute-force enumeration of all in-domain walks.
        Checks: soundness of every SAT chain; no false UNSAT; exactness when no overflow;
        overflow <=> K_m < K_hom(D)  (and the refined t-rule version).
Run: OMP_NUM_THREADS=1 python3 -I check_protocol_domain.py
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import (Rep, LGraph, protocol1b, domain_bfs, reach_sets, khom, brute_force_domain,
                    unrestricted_bfs, check_chain, walk_product_perm, random_graph, grid_graph, cyc)

rep = Rep(5, 6)
TAU = 0.75
T01 = rep.idx[cyc(5, (0, 1))]
I = rep.e


def khom_v11(G, s, t, H):
    """v1.1 Thm 4.3 definition: t-avoiding walks, re-entry into s allowed"""
    d = domain_bfs(G, s, t, H, exclude_s=False, absorb_t=True)
    R = reach_sets(d, G.n)
    return max(len(R[v]) for v in range(G.n))


print("=" * 78)
print("Part A. v1.1 counterexamples (verdicts-en D15/D16) under the v2.0 declared domain")
print("=" * 78)

# Example 1: the only valid walk re-enters s.  s=0,t=1,a=2,b=3 ; s-t, s-a (rho(01)), a-b, b-s
G1 = LGraph(4, rep)
G1.add_edge(0, 1, I)
G1.add_edge(0, 2, T01)
G1.add_edge(2, 3, I)
G1.add_edge(3, 0, I)
g1 = walk_product_perm(G1, [0, 2, 3, 0, 1])
# Example 2: the only valid walk passes through t.  s=0,t=1,c=2,d=3 ; s-t, t-c (rho(01)), c-d, d-t
G2 = LGraph(4, rep)
G2.add_edge(0, 1, I)
G2.add_edge(1, 2, T01)
G2.add_edge(2, 3, I)
G2.add_edge(3, 1, I)
g2 = walk_product_perm(G2, [0, 1, 2, 3, 1])
for name, G, g in (("Ex.1 (re-enter s)", G1, g1), ("Ex.2 (pass through t)", G2, g2)):
    H = 10
    w = unrestricted_bfs(G, 0, 1, g, H)
    bf = brute_force_domain(G, 0, 1, H)
    kall, knt, _, _ = khom(G, 0, 1, H)
    print(f"{name}: unrestricted witness {w} (len {len(w)-1}); in-domain products reaching t "
          f"(brute force): {sorted(bf)} ; g_target in them: {g in bf}")
    print(f"   K_hom(D) = {kall} (excluding t: {knt}); K_hom per v1.1 Thm 4.3 = {khom_v11(G, 0, 1, H)}")
    for Km in (1, 2, 4, 120):
        c = protocol1b(G, 0, 1, g, H, Km, TAU)
        print(f"   K_m={Km:>3}: {c['verdict']:<20} overflow={c['overflow']}")

# lollipop (D16): SAT with a non-simple traced walk
G3 = LGraph(5, rep)
G3.add_edge(0, 2, I)
G3.add_edge(2, 1, I)
G3.add_edge(2, 3, T01)
G3.add_edge(3, 4, I)
G3.add_edge(4, 2, I)
c = protocol1b(G3, 0, 1, T01, 10, 120, TAU)
ok, walk, why = check_chain(G3, c)
print(f"Lollipop (D16): {c['verdict']}, chain {walk}, sound={ok}, base-simple={len(set(walk)) == len(walk)}")

print()
print("=" * 78)
print("Part B. random instances: Protocol 1B (v2.0 output) vs reference BFS on G~_D")
print("=" * 78)
rng = np.random.default_rng(20261207)
families = [
    ("G(10,14) trans-labels H=9", lambda: random_graph(10, 14, rng, rep, 'trans'), 9, 150),
    ("G(10,14) uniform H=9", lambda: random_graph(10, 14, rng, rep, 'uniform'), 9, 150),
    ("G(12,20) uniform H=8", lambda: random_graph(12, 20, rng, rep, 'uniform'), 8, 100),
    ("grid 4x4 uniform H=9", lambda: grid_graph(4, 4, rng, rep, 'uniform'), 9, 100),
    ("G(8,11) uniform H=7 +brute", lambda: random_graph(8, 11, rng, rep, 'uniform'), 7, 120),
]
KMS = (120, 24, 8, 4, 2, 1)
grand = dict(runs=0, unsound=0, false_unsat=0, exact_viol=0, short_viol=0, ovf_char_viol=0,
             ovf_char_viol_ref=0, km120_mismatch=0, km120_runs=0, brute_mismatch=0, brute_runs=0)
t_start = time.time()
for fname, gen, H, ntrial in families:
    st = {Km: dict(SAT=0, UNSAT=0, OVF=0, reach=0, sat_with_ovf=0, ovf_on_reach=0, nonshortest=0)
          for Km in KMS}
    kh_list = []
    unrestr_outside = [0, 0]
    strict_less = [0, 0]
    for trial in range(ntrial):
        G = gen()
        s, t = 0, G.n - 1
        kall, knt, R, dist = khom(G, s, t, H)
        kh_list.append(kall)
        kv11 = khom_v11(G, s, t, H)
        assert kall <= kv11
        strict_less[0] += 1
        strict_less[1] += kall < kv11
        if R[t] and rng.random() < 0.5:
            g = int(sorted(R[t])[rng.integers(0, len(R[t]))])
        else:
            g = int(rng.integers(0, 120))
        reachable = (t, g) in dist
        dref = dist.get((t, g))
        if G.n <= 8:
            bf = brute_force_domain(G, s, t, H)
            grand['brute_runs'] += 1
            same = set(bf) == set(R[t]) and all(bf[x] == dist[(t, x)] for x in bf)
            grand['brute_mismatch'] += (not same)
        for Km in KMS:
            for rule in ('v11', 'refined'):
                c = protocol1b(G, s, t, g, H, Km, TAU, t_rule=rule)
                grand['runs'] += 1
                v = c['verdict']
                if v == 'SAT':
                    ok, walk, why = check_chain(G, c)
                    grand['unsound'] += (not ok)
                if v == 'UNSAT_IN_DOMAIN' and reachable:
                    grand['false_unsat'] += 1
                if not c['overflow']:
                    if (v == 'SAT') != reachable:
                        grand['exact_viol'] += 1
                    if v == 'SAT' and len(c['chain']) - 1 != dref:
                        grand['short_viol'] += 1
                kh = kall if rule == 'v11' else knt
                grand['ovf_char_viol' if rule == 'v11' else 'ovf_char_viol_ref'] += \
                    (c['overflow'] != (Km < kh))
                if rule == 'v11':
                    S = st[Km]
                    S['SAT' if v == 'SAT' else ('UNSAT' if v == 'UNSAT_IN_DOMAIN' else 'OVF')] += 1
                    S['reach'] += reachable
                    S['sat_with_ovf'] += (v == 'SAT' and c['overflow'])
                    S['ovf_on_reach'] += (v == 'OVERFLOW_INCOMPLETE' and reachable)
                    if v == 'SAT' and len(c['chain']) - 1 > dref:
                        S['nonshortest'] += 1
                    if Km == 120:
                        grand['km120_runs'] += 1
                        grand['km120_mismatch'] += ((v == 'SAT') != reachable)
                        if v == 'UNSAT_IN_DOMAIN':
                            unrestr_outside[0] += 1
                            unrestr_outside[1] += unrestricted_bfs(G, s, t, g, H) is not None
    kh = np.array(kh_list)
    print(f"\n[{fname}] {ntrial} instances; K_hom(D) quartiles {np.percentile(kh, [0, 25, 50, 75, 100]).astype(int).tolist()}")
    print(f"   K_m=120 UNSAT_IN_DOMAIN verdicts having an UNRESTRICTED witness (outside D): "
          f"{unrestr_outside[1]}/{unrestr_outside[0]};  K_hom(D) < K_hom(v1.1 Thm 4.3) in "
          f"{strict_less[1]}/{strict_less[0]} instances (never >)")
    for Km in KMS:
        S = st[Km]
        print(f"   K_m={Km:>3}: SAT {S['SAT']:>3} UNSAT_IN_DOMAIN {S['UNSAT']:>3} OVERFLOW {S['OVF']:>3} | "
              f"reachable {S['reach']:>3}; SAT despite overflow {S['sat_with_ovf']:>3}; "
              f"OVERFLOW on reachable {S['ovf_on_reach']:>3}; SAT longer than shortest {S['nonshortest']:>2}")

print()
print("Summary over all families (both t-rules, all K_m):")
for k, v in grand.items():
    print(f"   {k:<20} {v}")
print(f"elapsed {time.time() - t_start:.1f} s")
