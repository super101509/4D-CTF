"""Chapter 4, Theorem 4.17 (IF4 RevalidateLive): correctness of the live-revalidation rules,
including the rules for UNSAT_IN_DOMAIN that v2.0 does not state.

Certificate computed at v_snap with K_m = 120 (exact); random edit batches give v_live.
Rules (Definition 4.16):
  any verdict, no change                         -> LIVE_VALID
  SAT, no change on a chain edge                 -> SAT_LIVE_UPGRADED
  SAT, chain edges changed, all present, product == g_target (recomputed) -> SAT_LIVE_REVERIFIED
  SAT, otherwise                                 -> STALE_ABORT
  UNSAT, every change inside Rel is a deletion   -> UNSAT_LIVE_UPGRADED
  UNSAT, otherwise                               -> UNSAT_STALE (re-run required)
  Rel = { {a,b} : a in X \\ {t}, b != s },  X = base vertices of states at G~_D-distance <= H-1.
Ground truth at v_live = reference BFS on G~_D(v_live).
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import Rep, protocol1b, domain_bfs, walk_product_perm, random_graph, grid_graph

rep = Rep(5, 6)
TAU = 0.75
H = 8


def label_map(G):
    return {frozenset((u, v)): (min(u, v), max(u, v), G.lab[(max(u, v), min(u, v))]) for (v, u) in G.lab}


def changes(G0, G1):
    a, b = label_map(G0), label_map(G1)
    out = {}
    for k in set(a) | set(b):
        if k not in b:
            out[k] = 'del'
        elif k not in a:
            out[k] = 'add'
        elif a[k] != b[k]:
            out[k] = 'relabel'
    return out


def explored_X(G, s, t, H):
    dist = domain_bfs(G, s, t, H)
    return {v for (v, g), d in dist.items() if d <= H - 1}


def rel_pair(pair, X, s, t):
    a, b = tuple(pair)
    return (a in X and a != t and b != s) or (b in X and b != t and a != s)


def revalidate(G0, G1, cert, s, t, H):
    ch = changes(G0, G1)
    if not ch:
        return 'LIVE_VALID'
    if cert['verdict'] == 'SAT':
        walk = [c[0] for c in cert['chain']]
        on = {frozenset(e) for e in zip(walk[:-1], walk[1:])}
        if not (set(ch) & on):
            return 'SAT_LIVE_UPGRADED'
        if all(v in G1.adj[u] for u, v in zip(walk[:-1], walk[1:])) and \
                walk_product_perm(G1, walk) == cert['g_target']:
            return 'SAT_LIVE_REVERIFIED'
        return 'STALE_ABORT'
    if cert['verdict'] == 'UNSAT_IN_DOMAIN':
        X = explored_X(G0, s, t, H)
        bad = [k for k, kind in ch.items() if rel_pair(k, X, s, t) and kind != 'del']
        return 'UNSAT_LIVE_UPGRADED' if not bad else 'UNSAT_STALE'
    return 'OVERFLOW_INCOMPLETE'


def random_edit(G, rng, kind, pool=None):
    G1 = G.copy()
    E = G1.edges()
    if kind == 'relabel' and E:
        u, v = E[rng.integers(len(E))] if pool is None else pool[rng.integers(len(pool))]
        old = G1.lab[(v, u)]
        new = int(rng.integers(120))
        while new == old:
            new = int(rng.integers(120))
        G1.set_label(u, v, new)
    elif kind == 'del' and E:
        u, v = E[rng.integers(len(E))] if pool is None else pool[rng.integers(len(pool))]
        G1.remove_edge(u, v)
    elif kind == 'add':
        cand = [(a, b) for a in range(G.n) for b in range(a + 1, G.n) if b not in G.adj[a]]
        if pool is not None:
            cand = [p for p in cand if p in pool]
        if cand:
            a, b = cand[rng.integers(len(cand))]
            G1.add_edge(a, b, int(rng.integers(120)))
    return G1


rng = np.random.default_rng(4)
stats = {}
viol = dict(sat_accept_wrong=0, unsat_accept_wrong=0, outside_rel_flip=0, deletion_flip=0)
naive_unsat_flips = [0, 0]
upgraded_lost_shortest = [0, 0]
reverified_examples = 0
stale_but_sat = [0, 0]
for trial in range(1500):
    G0 = random_graph(10, 15, rng, rep, 'uniform') if trial % 2 else grid_graph(3, 4, rng, rep, 'uniform')
    s, t = 0, G0.n - 1
    dist0 = domain_bfs(G0, s, t, H)
    Rt = sorted({g for (v, g) in dist0 if v == t})
    g = int(Rt[rng.integers(len(Rt))]) if (Rt and rng.random() < 0.5) else int(rng.integers(120))
    cert = protocol1b(G0, s, t, g, H, 120, TAU)
    mode = rng.choice(['relabel', 'del', 'add', 'mix', 'outside', 'onpath_gauge'])
    if mode == 'mix':
        G1 = G0
        for _ in range(int(rng.integers(1, 4))):
            G1 = random_edit(G1, rng, rng.choice(['relabel', 'del', 'add']))
    elif mode == 'outside':
        X = explored_X(G0, s, t, H)
        pool = [(a, b) for a in range(G0.n) for b in range(a + 1, G0.n)
                if not rel_pair(frozenset((a, b)), X, s, t)]
        if not pool:
            continue
        existing = [p for p in pool if p[1] in G0.adj[p[0]]]
        kind = rng.choice(['relabel', 'add']) if existing else 'add'
        G1 = random_edit(G0, rng, kind, pool=existing if kind == 'relabel' else pool)
    elif mode == 'onpath_gauge':
        if cert['verdict'] != 'SAT' or len(cert['chain']) < 3:
            continue
        walk = [c[0] for c in cert['chain']]
        k = int(rng.integers(1, len(walk) - 1))
        if walk.count(walk[k]) > 1:
            continue
        x = int(rng.integers(1, 120))
        G1 = G0.copy()
        a, b, c = walk[k - 1], walk[k], walk[k + 1]
        G1.set_label(a, b, int(rep.mul[x, G0.lab[(b, a)]]))            # U_ba -> x U_ba
        G1.set_label(b, c, int(rep.mul[G0.lab[(c, b)], rep.inv[x]]))   # U_cb -> U_cb x^{-1}
    else:
        G1 = random_edit(G0, rng, mode)
    verdict = revalidate(G0, G1, cert, s, t, H)
    dist1 = domain_bfs(G1, s, t, H)
    truth = (t, g) in dist1
    key = (cert['verdict'], verdict)
    stats[key] = stats.get(key, 0) + 1
    ch = changes(G0, G1)
    if verdict in ('SAT_LIVE_UPGRADED', 'SAT_LIVE_REVERIFIED') or (verdict == 'LIVE_VALID' and cert['verdict'] == 'SAT'):
        walk = [c[0] for c in cert['chain']]
        ok = all(v in G1.adj[u] for u, v in zip(walk[:-1], walk[1:])) and walk_product_perm(G1, walk) == g
        viol['sat_accept_wrong'] += (not ok)
        if verdict == 'SAT_LIVE_UPGRADED':
            upgraded_lost_shortest[0] += 1
            upgraded_lost_shortest[1] += dist1[(t, g)] < len(walk) - 1
        reverified_examples += verdict == 'SAT_LIVE_REVERIFIED'
    if verdict in ('UNSAT_LIVE_UPGRADED',) or (verdict == 'LIVE_VALID' and cert['verdict'] == 'UNSAT_IN_DOMAIN'):
        viol['unsat_accept_wrong'] += truth
    if cert['verdict'] == 'UNSAT_IN_DOMAIN' and ch:
        naive_unsat_flips[0] += 1
        naive_unsat_flips[1] += truth
        X = explored_X(G0, s, t, H)
        if truth and all(not rel_pair(k, X, s, t) for k in ch):
            viol['outside_rel_flip'] += 1
        if truth and all(kind == 'del' for kind in ch.values()):
            viol['deletion_flip'] += 1
    if verdict == 'STALE_ABORT':
        stale_but_sat[0] += 1
        stale_but_sat[1] += truth

print("verdict at v_snap -> RevalidateLive verdict : count")
for k in sorted(stats):
    print(f"   {k[0]:<16} -> {k[1]:<20}: {stats[k]}")
print("\nsoundness of the rules (all must be 0):")
for k, v in viol.items():
    print(f"   {k:<20} {v}")
print(f"\nSAT_LIVE_REVERIFIED (on-path change, equal product) occurrences: {reverified_examples}")
print(f"SAT_LIVE_UPGRADED certificates no longer shortest at v_live: {upgraded_lost_shortest[1]}/{upgraded_lost_shortest[0]}")
print(f"STALE_ABORT cases where g_target is still reachable at v_live (re-run would give SAT): {stale_but_sat[1]}/{stale_but_sat[0]}")
print(f"UNSAT_IN_DOMAIN certificates whose truth flips after a random edit (naive 'no path => valid' is unsound): "
      f"{naive_unsat_flips[1]}/{naive_unsat_flips[0]}")
