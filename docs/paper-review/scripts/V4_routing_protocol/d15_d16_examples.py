import os
import sys, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *

np.set_printoptions(precision=4, suppress=True)

# sanity: Lemma 4.1 / Delta^2 spectrum
vals = sorted(set(round(M(I6, g), 6) for g in ALL))
print("M(I,g) values over rho(S5):", vals)
print("Delta^2 = 12(1-M) values (g != I):", sorted(set(round(12 * (1 - M(I6, g)), 6) for g in ALL if not np.allclose(g, I6))))

T01 = rho(cyc((0, 1)))
print("\n=== D15 example 1: valid walk must RE-ENTER s ===")
# vertices: s=0, t=1, a=2, b=3 ; edges s-t, s-a, a-b, b-s ; only U_as nontrivial
G = Graph(4)
s, t, a, b = 0, 1, 2, 3
G.add_edge(s, t, I6)       # U_ts = I
G.add_edge(s, a, T01)      # U_as = rho((01))
G.add_edge(a, b, I6)
G.add_edge(b, s, I6)       # U_sb = I
h = G.U[(s, b)] @ G.U[(b, a)] @ G.U[(a, s)]
greq = G.U[(t, s)] @ h
print("cycle holonomy h == I ?", np.allclose(h, I6), "; g_req == U_ts ?", np.allclose(greq, G.U[(t, s)]))
for Km in (1, 2, 4, 120):
    verdict, walk, slots, ov = protocol1b(G, s, t, greq, Km=Km, H=10)
    print(f"Protocol 1B (K_m={Km}, H=10): {verdict}, overflow={ov}, slots at t: {len(slots[t])}")
w = unrestricted_bfs(G, s, t, greq, H=10)
print("Unrestricted covering-graph BFS finds walk:", w, " product==g_req:", np.allclose(walk_product(G, w), greq))
v2, w2, _, _ = protocol1b(G, s, t, greq, Km=120, H=10, exclude_s=False)
print("Algorithm 1 with line-5 exclusion of s removed:", v2, w2)

print("\n=== D15 example 2: valid walk must PASS THROUGH t ===")
G2 = Graph(4)
s, t, c, d = 0, 1, 2, 3
G2.add_edge(s, t, I6)
G2.add_edge(t, c, T01)     # U_ct = rho((01))
G2.add_edge(c, d, I6)
G2.add_edge(d, t, I6)
greq2 = G2.U[(t, d)] @ G2.U[(d, c)] @ G2.U[(c, t)] @ G2.U[(t, s)]
for Km in (1, 120):
    verdict, walk, slots, ov = protocol1b(G2, s, t, greq2, Km=Km, H=10)
    print(f"Protocol 1B (K_m={Km}): {verdict}, overflow={ov}")
w = unrestricted_bfs(G2, s, t, greq2, H=10)
print("Unrestricted BFS walk:", w, " product==g_req:", np.allclose(walk_product(G2, w), greq2))

print("\n=== D16 example: lollipop, shortest valid walk is non-simple ===")
G3 = Graph(5)
s, t, a, b, c = 0, 1, 2, 3, 4
G3.add_edge(s, a, I6)
G3.add_edge(a, t, I6)
G3.add_edge(a, b, T01)     # U_ba = rho((01))
G3.add_edge(b, c, I6)
G3.add_edge(c, a, I6)
greq3 = T01
verdict, walk, slots, ov = protocol1b(G3, s, t, greq3, Km=120, H=10)
print("Protocol 1B:", verdict, "traced walk:", walk, "product==g_req:", np.allclose(walk_product(G3, walk), greq3))
print("walk is simple?", len(set(walk)) == len(walk))
opened = set(frozenset(e) for e in zip(walk[:-1], walk[1:]))
print("opened edges (w->w_max):", sorted(tuple(sorted(e)) for e in opened))
# enumerate all s->t walks (t absorbing, no re-entry to s, i.e. the paper's own semantics)
# inside the opened subgraph, up to length 7
Gs = Graph(5)
for e in opened:
    u, v = tuple(e)
    Gs.adj[u].append(v); Gs.adj[v].append(u)
    Gs.U[(v, u)] = G3.U[(v, u)]; Gs.U[(u, v)] = G3.U[(u, v)]
def walks(G, s, t, Lmax):
    out = []
    def rec(w):
        if w[-1] == t and len(w) > 1:
            out.append(list(w)); return
        if len(w) - 1 >= Lmax: return
        for v in G.adj[w[-1]]:
            if v == s: continue
            rec(w + [v])
    rec([s]); return out
for W in walks(Gs, s, t, 7):
    P = walk_product(G3, W)
    print(f"  opened-subgraph walk {W} (len {len(W)-1}): M(P, g_req) = {M(P, greq3):+.4f}")
