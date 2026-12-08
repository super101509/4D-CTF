"""Chapter 4, Lemma 4.14 and Theorem 4.15 (D16): gate-level contamination by non-simple traced
walks, and the repaired readouts.

For every SAT certificate (K_m = 120, H = 9) on random S5-labelled graphs:
  Lemma 4.14  if the base projection repeats a vertex v_i = v_j (i < j):
      (a) g_i != g_j; (b) the shortcut walk (drop v_{i+1..j}) is in-domain, strictly shorter, uses
      only opened edges, and has product != g_target; (c) the closed sub-walk has holonomy != I;
      (d) min strain on the opened base edges with Phi_s = I (and Phi_t = g_target) is > 0.
  Readouts:
      R1 v1.1 line 20: base-edge gates (opened = w_max = 1, all others hard-closed), linear transport
         with Phi_s = I, absorbing Phi_t = 0, polar(flux into t) == g_target ?
      R2 path-ordered (time-indexed) readout Phi^(k) = U_{v_k v_{k-1}} Phi^(k-1)
      R3 slot-level gates: the same harmonic readout on the covering-graph path of the chain
      R4 base-edge gates with soft closure w_min > 0 on every other edge (simple chains only)
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import Rep, protocol1b, khom, check_chain, walk_product_perm, random_graph, grid_graph

rep = Rep(5, 6)
TAU = 0.75
D = 6
MAT = rep.mats


def harmonic(nodes, edges, pins):
    """minimise sum_e w ||Phi_v - U_vu Phi_u||_F^2 over unpinned nodes; edges = [(u, v, w, U_vu)].
    returns dict node -> Phi (6x6) and the minimal energy."""
    free = [x for x in nodes if x not in pins]
    idx = {x: i for i, x in enumerate(free)}
    n = len(free)
    A = np.zeros((D * n, D * n))
    R = np.zeros((D * n, D))
    for (u, v, w, Uvu) in edges:
        for (x, y, Uxy) in ((v, u, Uvu), (u, v, Uvu.T)):
            if x in idx:
                i = idx[x]
                A[D*i:D*i+D, D*i:D*i+D] += w * np.eye(D)
                if y in idx:
                    j = idx[y]
                    A[D*i:D*i+D, D*j:D*j+D] -= w * Uxy
                else:
                    R[D*i:D*i+D] += w * Uxy @ pins[y]
    X = np.linalg.solve(A, R) if n else np.zeros((0, D))
    Phi = dict(pins)
    for x in free:
        Phi[x] = X[D*idx[x]:D*idx[x]+D]
    E = sum(w * np.linalg.norm(Phi[v] - Uvu @ Phi[u])**2 for (u, v, w, Uvu) in edges)
    return Phi, E


def polar(Mx):
    U, S, Vt = np.linalg.svd(Mx)
    return U @ Vt, S / S.max()


def flux_readout(nodes, edges, s_node, t_node):
    Phi, _ = harmonic(nodes, edges, {s_node: np.eye(D), t_node: np.zeros((D, D))})
    flux = np.zeros((D, D))
    for (u, v, w, Uvu) in edges:
        if v == t_node and u != t_node:
            flux += w * Uvu @ Phi[u]
        elif u == t_node and v != t_node:
            flux += w * Uvu.T @ Phi[v]
    P, sv = polar(flux)
    return P, sv


rng = np.random.default_rng(16)
families = [("G(10,14) trans", lambda: random_graph(10, 14, rng, rep, 'trans')),
            ("G(10,14) uniform", lambda: random_graph(10, 14, rng, rep, 'uniform')),
            ("G(12,18) uniform", lambda: random_graph(12, 18, rng, rep, 'uniform')),
            ("grid 4x4 uniform", lambda: grid_graph(4, 4, rng, rep, 'uniform'))]
H = 9
tot = dict(sat=0, nonsimple=0, lem_a=0, lem_b=0, lem_c=0, lem_d=0, R1_ok_simple=0, simple=0,
           R1_ok_nonsimple=0, R2_ok=0, R3_ok=0)
wmins = (1e-3, 1e-2, 1e-1, 0.3)
R4 = {w: [0, 0, 0.0, 0, []] for w in wmins}
Emin_list = []
for fname, gen in families:
    fam = dict(sat=0, nonsimple=0)
    for trial in range(150):
        G = gen()
        s, t = 0, G.n - 1
        kall, knt, R, dist = khom(G, s, t, H)
        if not R[t]:
            continue
        g = int(sorted(R[t])[rng.integers(0, len(R[t]))])
        c = protocol1b(G, s, t, g, H, 120, TAU)
        assert c['verdict'] == 'SAT'
        ok, walk, why = check_chain(G, c)
        assert ok, why
        tot['sat'] += 1
        fam['sat'] += 1
        gs = [x[2] for x in c['chain']]
        L = len(walk) - 1
        opened = {frozenset((a, b)) for a, b in zip(walk[:-1], walk[1:])}
        base_edges = [(a, b, 1.0, MAT[G.lab[(b, a)]]) for e in opened for a, b in [tuple(e)]]
        simple = len(set(walk)) == len(walk)
        # R2 path-ordered readout
        Phi = np.eye(D)
        for a, b in zip(walk[:-1], walk[1:]):
            Phi = MAT[G.lab[(b, a)]] @ Phi
        tot['R2_ok'] += np.allclose(Phi, MAT[g])
        # R3 slot-level gates (covering-graph path: states are distinct nodes)
        st_nodes = [(x[0], x[1]) for x in c['chain']]
        st_edges = [(st_nodes[k - 1], st_nodes[k], 1.0, MAT[G.lab[(walk[k], walk[k - 1])]]) for k in range(1, L + 1)]
        P3, sv3 = flux_readout(st_nodes, st_edges, st_nodes[0], st_nodes[-1])
        tot['R3_ok'] += np.allclose(P3, MAT[g], atol=1e-9) and sv3.min() > 1 - 1e-9
        # R1 base-edge gates
        P1, sv1 = flux_readout(sorted(set(walk)), base_edges, s, t)
        r1 = np.allclose(P1, MAT[g], atol=1e-9) and sv1.min() > 1 - 1e-9
        if simple:
            tot['simple'] += 1
            tot['R1_ok_simple'] += r1
            # R4 soft closure of all other edges
            for wmin in wmins:
                comp, stack = {s}, [s]          # connected component of s (contains the chain)
                while stack:
                    x = stack.pop()
                    for y in G.adj[x]:
                        if y not in comp:
                            comp.add(y)
                            stack.append(y)
                allE = []
                for (a, b) in G.edges():
                    if a in comp:
                        w = 1.0 if frozenset((a, b)) in opened else wmin
                        allE.append((a, b, w, MAT[G.lab[(b, a)]]))
                P4, sv4 = flux_readout(sorted(comp), allE, s, t)
                R4[wmin][0] += 1
                R4[wmin][1] += np.allclose(P4, MAT[g], atol=1e-9)
                dev = np.linalg.norm(P4 - MAT[g])
                snap_ok = int(np.argmax(rep.mats.reshape(120, -1) @ P4.ravel())) == g
                R4[wmin][2] = max(R4[wmin][2], dev)
                R4[wmin][3] += snap_ok
                R4[wmin][4].append(dev / (wmin * L))
        else:
            tot['nonsimple'] += 1
            fam['nonsimple'] += 1
            tot['R1_ok_nonsimple'] += r1
            # Lemma: first repeated pair
            pos = {}
            i = j = None
            for k, v in enumerate(walk):
                if v in pos:
                    i, j = pos[v], k
                    break
                pos[v] = k
            tot['lem_a'] += (gs[i] != gs[j])
            short = walk[:i + 1] + walk[j + 1:]
            in_dom = (short[0] == s and short[-1] == t and s not in short[1:] and t not in short[:-1]
                      and all(frozenset((a, b)) in opened for a, b in zip(short[:-1], short[1:])))
            tot['lem_b'] += in_dom and len(short) < len(walk) and walk_product_perm(G, short) != g
            loop = walk[i:j + 1]
            tot['lem_c'] += walk_product_perm(G, loop) != rep.e
            _, E2 = harmonic(sorted(set(walk)), base_edges, {s: np.eye(D), t: MAT[g]})
            _, E1 = harmonic(sorted(set(walk)), base_edges, {s: np.eye(D)})
            Emin_list.append((E2, E1))
            tot['lem_d'] += (E2 > 1e-9) and (E1 > 1e-9)
    print(f"[{fname}] SAT certificates {fam['sat']}, base-non-simple {fam['nonsimple']}")

ns, sm = tot['nonsimple'], tot['simple']
print(f"\nall families: SAT {tot['sat']} (simple {sm}, non-simple {ns})")
print(f"Lemma (a) g_i != g_j at the repeated vertex:                    {tot['lem_a']}/{ns}")
print(f"Lemma (b) shortcut in-domain, shorter, opened edges, wrong product:{tot['lem_b']}/{ns}")
print(f"Lemma (c) closed sub-walk holonomy != I:                         {tot['lem_c']}/{ns}")
E2s = np.array([x[0] for x in Emin_list]); E1s = np.array([x[1] for x in Emin_list])
print(f"Lemma (d) min strain > 0 (pins s,t / pin s only):               {tot['lem_d']}/{ns}"
      f"   min over cases: {E2s.min():.4f} / {E1s.min():.4f}")
print(f"R1 v1.1 base-edge gate readout exact:  simple {tot['R1_ok_simple']}/{sm},  non-simple {tot['R1_ok_nonsimple']}/{ns}")
print(f"R2 path-ordered readout exact:         {tot['R2_ok']}/{tot['sat']}")
print(f"R3 slot-level gate readout exact:      {tot['R3_ok']}/{tot['sat']}")
for wmin in wmins:
    r = np.array(R4[wmin][4])
    print(f"R4 base gates, others soft-closed w_min={wmin:<6}: exact (1e-9) {R4[wmin][1]}/{R4[wmin][0]}; "
          f"max ||polar-g||_F = {R4[wmin][2]:.3e}; nearest-element snap recovers g_target {R4[wmin][3]}/{R4[wmin][0]}; "
          f"max dev/(w_min L) = {r.max():.3f}")
