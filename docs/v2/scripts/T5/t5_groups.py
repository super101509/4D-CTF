# T5: walk reachability with explicit permutation labels (scaling S_k).
# [A] undirected graphs, inverse reverse labels, Protocol-1B semantics (no-s-return, absorbed-t):
#     coset formula  L(v1,w) = t_w H_C t_v1^{-1}  + membership test  ==  BFS on V x G   (k = 4, 5, 6)
# [B] same polynomial method for large k (BFS on V x S_k impossible), timing
# [C] directed graphs: walk labels inside an SCC form one left coset of the closed-walk group H_u;
#     across SCCs the label set is a union of products of cosets (the NP certificate structure)
# [D] NP-hardness on layered DAGs (subset-sum encoded in powers of a product of prime cycles)
# Convention: tuples are array forms a[i] = a(i); comp(a,b) = a o b (apply b first) <-> matrix product M_a M_b;
# transport is LEFT multiplication: crossing u->v maps h to comp(U_vu, h).
import os, sys, random, time, itertools
from collections import deque
from sympy.combinatorics import Permutation, PermutationGroup
from sympy import primerange
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
random.seed(11)

def comp(a, b): return tuple(a[b[i]] for i in range(len(a)))
def inv(a):
    r = [0] * len(a)
    for i, ai in enumerate(a): r[ai] = i
    return tuple(r)
def ident(k): return tuple(range(k))
def rand_perm(k): p = list(range(k)); random.shuffle(p); return tuple(p)

def random_ugraph(n, p):
    E = [(u, v) for u in range(n) for v in range(u + 1, n) if random.random() < p]
    return E

def components(n, E, removed):
    adj = {u: [] for u in range(n) if u not in removed}
    for u, v in E:
        if u in removed or v in removed: continue
        adj[u].append(v); adj[v].append(u)
    comp_of, comps = {}, []
    for r in adj:
        if r in comp_of: continue
        comp_of[r] = len(comps); C = [r]; dq = deque([r])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if y not in comp_of: comp_of[y] = len(comps); C.append(y); dq.append(y)
        comps.append(C)
    return comp_of, comps, adj

def coset_method(n, E, U, s, t, g_target, k):
    """Polynomial-time decision via spanning trees + Schreier generators + sympy membership."""
    comp_of, comps, adj = components(n, E, {s, t})
    trees, groups = {}, {}
    for ci, C in enumerate(comps):
        b = C[0]; tl = {b: ident(k)}; dq = deque([b])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if y not in tl: tl[y] = comp(U[(y, x)], tl[x]); dq.append(y)
        gens = []
        for x in C:
            for y in adj[x]:   # oriented edge x -> y : t_y^{-1} U_yx t_x
                gens.append(comp(inv(tl[y]), comp(U[(y, x)], tl[x])))
        gens = [g for g in gens if g != ident(k)] or [ident(k)]
        trees[ci] = tl
        groups[ci] = PermutationGroup([Permutation(list(g)) for g in gens])
    if (t, s) in U and U[(t, s)] == g_target: return True
    for (v1, s_), a in U.items():
        if s_ != s or v1 in (s, t): continue
        for (t_, w), c in U.items():
            if t_ != t or w in (s, t) or comp_of[w] != comp_of[v1]: continue
            ci = comp_of[v1]; tl = trees[ci]
            # need h in H with  c * t_w * h * t_v1^{-1} * a == g_target
            x = comp(inv(tl[w]), comp(inv(c), comp(g_target, comp(inv(a), tl[v1]))))
            if groups[ci].contains(Permutation(list(x))): return True
    return False

def bfs_method(n, U, s, t, g_target, k):
    out = {}
    for (v, u), g in U.items(): out.setdefault(u, []).append((v, g))
    start = (s, ident(k)); seen = {start}; dq = deque([start])
    while dq:
        u, h = dq.popleft()
        if u == t:
            if h == g_target: return True
            continue
        for (v, g) in out.get(u, []):
            if v == s: continue
            y = (v, comp(g, h))
            if y not in seen: seen.add(y); dq.append(y)
    return False

def random_walk_label(n, E, U, s, t, k, maxlen=60):
    """a genuine domain walk label (or None)"""
    adj = {u: [] for u in range(n)}
    for u, v in E: adj[u].append(v); adj[v].append(u)
    for _ in range(50):
        x, h = s, ident(k)
        for step in range(maxlen):
            nb = [y for y in adj[x] if y != s]
            if not nb: break
            y = random.choice(nb); h = comp(U[(y, x)], h); x = y
            if x == t: return h
    return None

print("[A] undirected, inverse labels, no-s-return + absorbed-t: coset method vs BFS on V x S_k")
for k in (4, 5, 6):
    agree = tot = sat = 0
    for trial in range(120 if k < 6 else 60):
        n = random.randint(4, 9); E = random_ugraph(n, random.uniform(0.3, 0.6))
        # labels from a random small subgroup half of the time, so that holonomy groups are proper
        pool = [rand_perm(k) for _ in range(2)] if trial % 2 else None
        U = {}
        for (u, v) in E:
            if pool:
                g = ident(k)
                for _ in range(random.randint(0, 4)): g = comp(random.choice(pool), g)
            else:
                g = rand_perm(k)
            U[(v, u)] = g; U[(u, v)] = inv(g)
        s, t = random.sample(range(n), 2)
        gt = random_walk_label(n, E, U, s, t, k) if trial % 3 == 0 else rand_perm(k)
        if gt is None: gt = rand_perm(k)
        b = bfs_method(n, U, s, t, gt, k); c = coset_method(n, E, U, s, t, gt, k)
        tot += 1; agree += (b == c); sat += b
    print(f"  k={k}: agree {agree}/{tot} (SAT instances: {sat})")

print("[B] large k: polynomial coset method (BFS on V x S_k is infeasible)")
for k in (20, 40, 64):
    # labels: random words in 3 block-respecting generators -> proper, exponentially large holonomy groups
    m = k // 4
    def blockgen():
        p = list(range(k))
        for b in range(4):          # independent cycle inside each block of size m
            blk = list(range(b * m, (b + 1) * m)); rot = random.randint(1, m - 1)
            for i, x in enumerate(blk): p[x] = blk[(i + rot) % m]
        return tuple(p)
    swapper = tuple([(i + m) % (2 * m) if i < 2 * m else i for i in range(k)])  # swaps blocks 0 and 1
    trans = tuple([1, 0] + list(range(2, k)))                                   # (0 1) inside block 0
    cyc = tuple([(i + 1) % m if i < m else i for i in range(k)])                 # m-cycle on block 0
    pool = [blockgen(), blockgen(), swapper, trans, cyc]   # holonomy contains S_m on block 0: huge but proper
    n = 30; s, t = 0, n - 1
    while True:
        E = random_ugraph(n, 0.12)
        comp_of, comps, adj = components(n, E, {s, t})
        Ns = {v for (u, v) in E if u == s} | {u for (u, v) in E if v == s}
        Nt = {v for (u, v) in E if u == t} | {u for (u, v) in E if v == t}
        Ns -= {s, t}; Nt -= {s, t}
        if any(comp_of[a] == comp_of[b] for a in Ns for b in Nt): break
    U = {}
    for (u, v) in E:
        g = ident(k)
        for _ in range(random.randint(1, 5)): g = comp(random.choice(pool), g)
        U[(v, u)] = g; U[(u, v)] = inv(g)
    t0 = time.time(); yes = no = 0; checked = 0
    for q in range(10):
        gt = random_walk_label(n, E, U, s, t, k)
        if gt is not None:
            yes += coset_method(n, E, U, s, t, gt, k); checked += 1
    for q in range(10):
        no += (not coset_method(n, E, U, s, t, rand_perm(k), k))
    # order of the holonomy group of the largest component of G - {s,t}
    C = max(comps, key=len); b = C[0]; tl = {b: ident(k)}; dq = deque([b])
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            if y not in tl: tl[y] = comp(U[(y, x)], tl[x]); dq.append(y)
    gens = [comp(inv(tl[y]), comp(U[(y, x)], tl[x])) for x in C for y in adj[x]]
    Hord = PermutationGroup([Permutation(list(g)) for g in gens]).order()
    import math
    print(f"  k={k}: genuine walk labels accepted {yes}/{checked}; random S_k targets rejected {no}/10; "
          f"|H_C| = {Hord} ({len(str(Hord))} digits; |S_k| has {len(str(math.factorial(k)))} digits); "
          f"time {time.time() - t0:.2f}s")

print("[C] directed: SCC coset lemma and the product-of-cosets certificate")
def scc_closed_group(nodes, arcs_in, U, base, k):
    out = {}
    for (a, b) in arcs_in: out.setdefault(a, []).append(b)
    tl = {base: ident(k)}; dq = deque([base])
    while dq:
        x = dq.popleft()
        for y in out.get(x, []):
            if y not in tl: tl[y] = comp(U[(y, x)], tl[x]); dq.append(y)
    gens = [comp(inv(tl[b]), comp(U[(b, a)], tl[a])) for (a, b) in arcs_in]
    # enumerate the generated group (small k)
    G = {ident(k)}; fr = [ident(k)]
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = comp(g, x)
                if y not in G: G.add(y); nf.append(y)
        fr = nf
    return G, tl
def bfs_all(n, U, s, k):
    out = {}
    for (v, u), g in U.items(): out.setdefault(u, []).append((v, g))
    start = (s, ident(k)); seen = {start}; dq = deque([start])
    while dq:
        u, h = dq.popleft()
        for (v, g) in out.get(u, []):
            y = (v, comp(g, h))
            if y not in seen: seen.add(y); dq.append(y)
    R = {}
    for (v, h) in seen: R.setdefault(v, set()).add(h)
    return R
import networkx as nx
ok1 = tot1 = 0
for trial in range(80):
    k = random.choice((4, 5)); n = random.randint(3, 7)
    while True:
        arcs = [(a, b) for a in range(n) for b in range(n) if a != b and random.random() < 0.35]
        D = nx.DiGraph(); D.add_nodes_from(range(n)); D.add_edges_from(arcs)
        if nx.is_strongly_connected(D): break
    U = {(b, a): rand_perm(k) for (a, b) in arcs}
    R = bfs_all(n, U, 0, k); H0, tl = scc_closed_group(range(n), arcs, U, 0, k)
    for w in range(n):
        coset = {comp(tl[w], h) for h in H0}       # L(0,w) = t_w H_0  (left coset)
        tot1 += 1; ok1 += (coset == R[w])
print(f"  strongly connected digraphs: walk-label set L(0,w) == t_w H_0 for {ok1}/{tot1} (vertex) pairs")
ok2 = tot2 = 0
for trial in range(60):
    k = 4; n = random.randint(4, 8)
    arcs = [(a, b) for a in range(n) for b in range(n) if a != b and random.random() < 0.3]
    D = nx.DiGraph(); D.add_nodes_from(range(n)); D.add_edges_from(arcs)
    U = {(b, a): rand_perm(k) for (a, b) in arcs}
    R = bfs_all(n, U, 0, k)
    sccs = list(nx.strongly_connected_components(D)); sid = {v: i for i, C in enumerate(sccs) for v in C}
    info = {}
    for i, C in enumerate(sccs):
        arcs_in = [(a, b) for (a, b) in arcs if a in C and b in C]
        for x in C:
            G, tl = scc_closed_group(C, arcs_in, U, x, k)
            info[x] = {w: {comp(tl[w], h) for h in G} for w in C if w in tl}
    # label sets via DP over the condensation: S(v) = union over (entry e of SCC(v), set at e) of L(e,v) * set
    S = {0: {ident(k)}}
    order = list(nx.topological_sort(nx.condensation(D, sccs)))
    Cg = nx.condensation(D, sccs); mapping = Cg.graph['mapping']
    for ci in order:
        C = sccs[ci]
        entry = {}
        for x in C:
            if x in S: entry.setdefault(x, set()).update(S[x])
        for x in list(entry):
            for w, L in info[x].items():
                S.setdefault(w, set()).update({comp(l, g) for l in L for g in entry[x]})
        for (a, b) in arcs:
            if a in C and sid[b] != ci and a in S:
                S.setdefault(b, set()).update({comp(U[(b, a)], g) for g in S[a]})
    for v in range(n):
        tot2 += 1; ok2 += (S.get(v, set()) == R.get(v, set()))
print(f"  general digraphs: product-of-cosets DP over the SCC DAG == BFS label sets for {ok2}/{tot2} vertices")

print("[D] NP-hardness on layered DAGs: subset-sum -> walk reachability with S_k labels")
primes = list(primerange(2, 30)); kk = sum(primes); M = 1
for p in primes: M *= p
def cpow(e):
    arr = list(range(kk)); off = 0
    for p in primes:
        r = e % p
        for i in range(p): arr[off + i] = off + (i + r) % p
        off += p
    return tuple(arr)
ok = 0
for trial in range(150):
    nn = random.randint(3, 9); a = [random.randint(1, 10**8) for _ in range(nn)]
    T = sum(random.sample(a, random.randint(0, nn))) if random.random() < 0.5 else random.randint(0, sum(a))
    cur = {ident(kk)}
    for ai in a:   # layer i: two parallel arcs labelled e and c^{a_i}; every s-t walk picks one per layer
        g = cpow(ai); cur = cur | {comp(g, x) for x in cur}
    dag = cpow(T) in cur
    brute = any(sum(c) == T for r in range(nn + 1) for c in itertools.combinations(a, r))
    ok += (dag == brute)
print(f"  k={kk}, |<c>| = {M} > max sum: DAG walk reachability == subset-sum on {ok}/150 instances")
