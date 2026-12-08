# T5: covering graph of a group-labelled graph with transpose reverse edges (v2.0 §5) is undirected;
# Protocol-1B domain semantics (no-s-return, absorbed-t) reduce to undirected connectivity on the
# covering graph of G - {s,t}; a binding hop horizon H turns the question into a distance problem
# (NL-hard even with trivial labels, via the layered reduction).
# Conventions (v2.0 §5): transport is LEFT multiplication, covering edge (u,g) -> (v, U_vu g);
# reverse edges store U_uv = U_vu^T.
import os, sys, itertools, random
from collections import deque
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

random.seed(5); np.random.seed(5)

S5 = list(itertools.permutations(range(5)))
IDX = {p: i for i, p in enumerate(S5)}
def comp(a, b):            # (a o b)(i) = a(b(i))  <->  M_a M_b
    return tuple(a[b[i]] for i in range(5))
def inv(a):
    r = [0]*5
    for i, ai in enumerate(a): r[ai] = i
    return tuple(r)
def sgn(p):
    s, seen = 1, set()
    for i in range(5):
        if i in seen: continue
        j, L = i, 0
        while j not in seen:
            seen.add(j); j = p[j]; L += 1
        s *= (-1) ** (L - 1)
    return s
def rho(p, d):             # rho_6 = diag(P, sgn); rho_8 = diag(P, 1, 1, sgn)
    M = np.zeros((d, d)); M[list(p), range(5)] = 1
    for k in range(5, d - 1): M[k, k] = 1
    M[d - 1, d - 1] = sgn(p); return M
E_ID = tuple(range(5))
# matrix-level check: rho is a homomorphism and rho(p)^T = rho(p^{-1})
for d in (6, 8):
    bad = 0
    for _ in range(2000):
        a, b = random.choice(S5), random.choice(S5)
        bad += not np.array_equal(rho(a, d) @ rho(b, d), rho(comp(a, b), d))
        bad += not np.array_equal(rho(a, d).T, rho(inv(a), d))
    print(f"rho_{d}: homomorphism + transpose=inverse violations: {bad}/4000")

def random_graph(n, p, connected=True):
    while True:
        E = [(u, v) for u in range(n) for v in range(u+1, n) if random.random() < p]
        adj = {u: set() for u in range(n)}
        for u, v in E: adj[u].add(v); adj[v].add(u)
        if not connected: return E, adj
        seen = {0}; dq = deque([0])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if y not in seen: seen.add(y); dq.append(y)
        if len(seen) == n: return E, adj

def labels_undirected(E):
    U = {}
    for (u, v) in E:
        g = random.choice(S5); U[(v, u)] = g; U[(u, v)] = inv(g)   # U_uv = U_vu^T
    return U

# ---------- Part A: symmetry of the covering graph ----------
asym = tot = 0
for trial in range(200):
    n = random.randint(4, 10); E, adj = random_graph(n, 0.4)
    U = labels_undirected(E)
    arcs = set()
    for (v, u), g in U.items():             # arc u->v with label U_vu
        for h in S5: arcs.add(((u, h), (v, comp(g, h))))
    for (a, b) in arcs:
        tot += 1; asym += ((b, a) not in arcs)
print(f"[A] covering-graph arcs checked: {tot}; arcs without reverse: {asym}  (transpose reverse edges => undirected)")
# with one-way portals (an arc without its transpose), symmetry breaks
asym2 = tot2 = 0; differ = 0
for trial in range(200):
    n = random.randint(4, 10); E, adj = random_graph(n, 0.4)
    U = labels_undirected(E)
    # turn ~1/3 of the edges into one-way portals (drop the reverse arc)
    for (u, v) in E:
        if random.random() < 0.33: del U[(u, v)]
    arcs = {}
    for (v, u), g in U.items():
        for h in S5: arcs.setdefault((u, h), []).append((v, comp(g, h)))
    allarcs = {(a, b) for a, bl in arcs.items() for b in bl}
    for (a, b) in allarcs:
        tot2 += 1; asym2 += ((b, a) not in allarcs)
    # directed reachability from (0,e) vs reachability in the symmetrised graph
    def reach(sym):
        start = (0, E_ID); seen = {start}; dq = deque([start])
        nb = {}
        for (a, b) in allarcs:
            nb.setdefault(a, []).append(b)
            if sym: nb.setdefault(b, []).append(a)
        while dq:
            x = dq.popleft()
            for y in nb.get(x, []):
                if y not in seen: seen.add(y); dq.append(y)
        return seen
    differ += (reach(False) != reach(True))
print(f"[A'] with one-way portals: {asym2}/{tot2} arcs lack a reverse; directed reach != symmetrised reach in {differ}/200 instances")

# ---------- Part B: Protocol-1B domain semantics ----------
def directed_domain_reach(n, U, s, t, H=None):
    """BFS on the covering graph with Algorithm-1 semantics: never re-enter s, t absorbing,
    optional hop horizon H. Returns the set of g with (t,g) reachable."""
    out = {}
    for (v, u), g in U.items(): out.setdefault(u, []).append((v, g))
    start = (s, E_ID); dist = {start: 0}; dq = deque([start]); res = set()
    while dq:
        x = dq.popleft(); u, h = x
        if u == t: res.add(h); continue          # absorbing
        if H is not None and dist[x] >= H: continue
        for (v, g) in out.get(u, []):
            if v == s: continue                  # no s-return
            y = (v, comp(g, h))
            if y not in dist: dist[y] = dist[x] + 1; dq.append(y)
    return res, dist

class DSU:
    def __init__(self): self.p = {}
    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def u(self, a, b): self.p[self.f(a)] = self.f(b)

def undirected_formula(n, U, s, t):
    """Union-find on the UNDIRECTED covering graph of G - {s,t}; then attach the endpoint edges."""
    D = DSU()
    for (v, u), g in U.items():
        if u in (s, t) or v in (s, t): continue
        for h in S5: D.u((u, h), (v, comp(g, h)))
    res = set()
    if (t, s) in U: res.add(U[(t, s)])           # walk s -> t of length 1
    for (v1, s_), a in U.items():
        if s_ != s or v1 in (s, t): continue      # first hop s -> v1, element a = U_{v1,s}
        r1 = D.f((v1, a))
        for (t_, w), c in U.items():
            if t_ != t or w in (s, t): continue   # last hop w -> t
            for h in S5:
                if D.f((w, h)) == r1: res.add(comp(c, h))
    return res

agree = tot = 0
for trial in range(400):
    n = random.randint(3, 11); E, adj = random_graph(n, random.uniform(0.25, 0.6), connected=(trial % 2 == 0))
    U = labels_undirected(E)
    s, t = random.sample(range(n), 2)
    R1, _ = directed_domain_reach(n, U, s, t)
    R2 = undirected_formula(n, U, s, t)
    tot += 1; agree += (R1 == R2)
print(f"[B] no-s-return + absorbed-t: directed-BFS set == undirected union-find formula on G-{{s,t}}: {agree}/{tot}")

# ---------- Part C: the horizon H ----------
# (C1) H is vacuous once H >= (|V|-2)|G| + 1;  (C2) a binding H changes answers;  (C3) layered reduction
binding = vacuous_ok = 0; tot = 0
for trial in range(300):
    n = random.randint(4, 9); E, adj = random_graph(n, 0.35)
    U = labels_undirected(E); s, t = random.sample(range(n), 2)
    Rinf, dist = directed_domain_reach(n, U, s, t)
    Hbig = (n - 2) * 120 + 1
    RH, _ = directed_domain_reach(n, U, s, t, H=Hbig)
    vacuous_ok += (RH == Rinf)
    lens = sorted({dist[(t, g)] for g in Rinf})
    if len(lens) >= 2:
        Hs = lens[0]
        Rsmall, _ = directed_domain_reach(n, U, s, t, H=Hs)
        binding += (Rsmall != Rinf)
    tot += 1
print(f"[C1] H = (|V|-2)|G|+1 gives the unbounded answer: {vacuous_ok}/{tot}")
print(f"[C2] a binding H (shortest valid length) changes the reachable target set in {binding}/{tot} instances")

def layered_reduction_ok(n, arcs, s, t):
    # undirected layered graph: (v,i)-(w,i+1) for arc v->w, (v,i)-(v,i+1) wait edges; dist((s,0),(t,n)) <= n ?
    adj = {}
    def add(a, b): adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
    for i in range(n):
        for v in range(n): add((v, i), (v, i + 1))
        for (v, w) in arcs: add((v, i), (w, i + 1))
    src, dst = (s, 0), (t, n); dist = {src: 0}; dq = deque([src])
    while dq:
        x = dq.popleft()
        for y in adj.get(x, ()):
            if y not in dist: dist[y] = dist[x] + 1; dq.append(y)
    und = dist.get(dst, 10**9) <= n
    # directed reachability
    seen = {s}; dq = deque([s]); out = {}
    for (v, w) in arcs: out.setdefault(v, []).append(w)
    while dq:
        x = dq.popleft()
        for y in out.get(x, []):
            if y not in seen: seen.add(y); dq.append(y)
    return und == (t in seen), (t in seen)
ok = pos = 0
for trial in range(500):
    n = random.randint(3, 12)
    arcs = [(v, w) for v in range(n) for w in range(n) if v != w and random.random() < 1.5 / n]
    s, t = random.sample(range(n), 2)
    e, r = layered_reduction_ok(n, arcs, s, t); ok += e; pos += r
print(f"[C3] directed s-t reachability == [undirected layered distance <= n]: {ok}/500 (positives {pos})")

# ---------- Part D: K_hom in the unrestricted undirected case equals |holonomy group| at every vertex ----------
def gen_closure(gens):
    G = {E_ID}; frontier = [E_ID]
    while frontier:
        nf = []
        for x in frontier:
            for g in gens:
                y = comp(g, x)
                if y not in G: G.add(y); nf.append(y)
        frontier = nf
    return G
match = tot = 0
for trial in range(150):
    n = random.randint(3, 9); E, adj = random_graph(n, 0.45)
    U = labels_undirected(E)
    out = {}
    for (v, u), g in U.items(): out.setdefault(u, []).append((v, g))
    start = (0, E_ID); seen = {start}; dq = deque([start])
    while dq:
        u, h = dq.popleft()
        for (v, g) in out.get(u, []):
            y = (v, comp(g, h))
            if y not in seen: seen.add(y); dq.append(y)
    Rv = {}
    for (v, h) in seen: Rv.setdefault(v, set()).add(h)
    Hs = Rv[0]   # closed-walk labels at the base point form the holonomy group H_0
    is_group = (gen_closure(list(Hs)) == Hs)
    sizes = {len(Rv[v]) for v in Rv}
    tot += 1; match += (is_group and sizes == {len(Hs)})
print(f"[D] unrestricted undirected walks: R_0 is a group and |R_v| = |H_0| at every vertex: {match}/{tot}")
