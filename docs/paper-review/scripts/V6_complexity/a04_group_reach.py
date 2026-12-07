# A04: unbounded walk reachability with permutation-group labels
import random, time, itertools
from collections import deque
import networkx as nx
from sympy.combinatorics import Permutation, PermutationGroup

random.seed(1)

# (1) single-vertex, unbounded walks == membership in <Gamma> (finite group => monoid = group)
for k in (20, 40, 80):
    gens = [Permutation(random.sample(range(k), k)) for _ in range(3)]
    G = PermutationGroup(gens)
    t0 = time.time()
    order = G.order()
    # a member: random product of generators; a likely non-member: random perm of opposite parity if G is not S_k, else trivially member
    w = Permutation(list(range(k)))
    for _ in range(50):
        w = w * random.choice(gens)
    mem1 = G.contains(w)
    tr = Permutation([1, 0] + list(range(2, k)))  # a transposition
    mem2 = G.contains(tr)
    print(f"k={k}: |<Gamma>| has {len(str(order))} digits; member test(word)={mem1}; transposition in group={mem2}; time={time.time()-t0:.3f}s")

# also a genuinely proper subgroup of exponential order: product of disjoint cycles generating a big abelian group
primes = [2,3,5,7,11,13,17,19,23,29,31,37]
k = sum(primes)
cyc = []
off = 0
for p in primes:
    cyc.append(list(range(off, off+p)))
    off += p
c = Permutation(cyc, size=k)
H = PermutationGroup([c])
print("cyclic group of degree", k, "order", H.order(), "; membership of c^123456789:", H.contains(c**123456789),
      "; of a transposition:", H.contains(Permutation([[0,2]], size=k)))

# (2) strongly connected digraph lemma: label set of u->w walks equals H_u * q (one coset)
def perm_tuple(p): return tuple(p.array_form)

def walk_label_set(n, arcs, labels, s):
    # BFS on product graph V x G: states (v, g) reachable from (s, id); g = ordered product of arc labels
    k = len(labels[arcs[0]].array_form)
    ident = Permutation(list(range(k)))
    start = (s, perm_tuple(ident))
    seen = {start}
    dq = deque([start])
    out = {}
    for (a, b) in arcs:
        out.setdefault(a, []).append((a, b))
    while dq:
        v, g = dq.popleft()
        gp = Permutation(list(g))
        for arc in out.get(v, []):
            nxt = (arc[1], perm_tuple(gp * labels[arc]))  # sympy: (p*q)(i) = q(p(i)); consistent left-to-right product
            if nxt not in seen:
                seen.add(nxt); dq.append(nxt)
    res = {}
    for v, g in seen:
        res.setdefault(v, set()).add(g)
    return res

def schreier_subgroup(n, arcs, labels, u, k):
    # spanning out-tree from u (BFS), Schreier generators t(v)*sigma*t(x)^-1
    out = {}
    for (a, b) in arcs:
        out.setdefault(a, []).append((a, b))
    ident = Permutation(list(range(k)))
    t = {u: ident}
    dq = deque([u])
    while dq:
        v = dq.popleft()
        for arc in out.get(v, []):
            x = arc[1]
            if x not in t:
                t[x] = t[v] * labels[arc]; dq.append(x)
    gens = [t[a] * labels[(a, b)] * (~t[b]) for (a, b) in arcs]
    return PermutationGroup(gens), t

trials, ok = 0, 0
for trial in range(60):
    n = random.randint(3, 6)
    kdeg = random.choice([4, 5])
    # random strongly connected digraph
    while True:
        arcs = set()
        for a in range(n):
            for b in range(n):
                if a != b and random.random() < 0.35:
                    arcs.add((a, b))
        D = nx.DiGraph(); D.add_nodes_from(range(n)); D.add_edges_from(arcs)
        if nx.is_strongly_connected(D):
            break
    arcs = sorted(arcs)
    labels = {e: Permutation(random.sample(range(kdeg), kdeg)) for e in arcs}
    u = 0
    R = walk_label_set(n, arcs, labels, u)
    Hu, t = schreier_subgroup(n, arcs, labels, u, kdeg)
    Hel = {perm_tuple(h) for h in Hu.elements}
    for w in range(n):
        q = t[w]
        coset = {perm_tuple(h * q) for h in Hu.elements}
        trials += 1
        ok += (coset == R[w])
print(f"strongly-connected coset lemma: {ok}/{trials} (u,w) pairs match H_u*q exactly")
