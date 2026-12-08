# T5: the pigeonhole bound K_m * T_passes >= K_hom is a statement about the K_m-slot protocol class only.
# [A] junction family J(K): K branches of lengths 2..K+1 from s to a cut vertex u, distinct labels h_i,
#     downstream path u -> t with label c; target c*h_K (witness = longest branch).
#     Protocol-1B-style single pass with K_m write-once slots: complete iff K_m >= K_hom; otherwise OVERFLOW.
# [B] bitset BFS on the covering graph (|G| bits per vertex): one pass, always exact.
# [C] K_hom on random undirected S5-labelled 15x15 maze graphs (Protocol-1B semantics, no horizon):
#     equals the holonomy-group order in the generic case, i.e. 60 or 120 >> K_m in {4,5,6}.
import os, sys, random, itertools
from collections import deque
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
random.seed(7)

S5 = list(itertools.permutations(range(5)))
E_ID = tuple(range(5))
def comp(a, b): return tuple(a[b[i]] for i in range(5))
def inv(a):
    r = [0] * 5
    for i, ai in enumerate(a): r[ai] = i
    return tuple(r)

def slot_protocol(adj, U, s, t, g_target, Km, H=10**9):
    slots = {v: [] for v in adj}; slots[s] = [E_ID]
    F = [(s, E_ID)]; overflow = False
    for hop in range(H):
        Fn = []
        for (u, h) in F:
            if u == t: continue                      # absorbing target
            for v in sorted(adj[u]):
                if v == s: continue                  # no s-return
                q = comp(U[(v, u)], h)
                if q in slots[v]: continue           # duplicate (exact by Lemma 4.1)
                if len(slots[v]) < Km: slots[v].append(q); Fn.append((v, q))
                else: overflow = True
        F = Fn
        if not F: break
    if g_target in slots[t]: return 'SAT', slots
    return ('OVERFLOW' if overflow else 'UNSAT'), slots

def bitset_bfs(adj, U, s, t, g_target):
    R = {v: set() for v in adj}; R[s] = {E_ID}; F = [(s, E_ID)]
    while F:
        Fn = []
        for (u, h) in F:
            if u == t: continue
            for v in adj[u]:
                if v == s: continue
                q = comp(U[(v, u)], h)
                if q not in R[v]: R[v].add(q); Fn.append((v, q))
        F = Fn
    return ('SAT' if g_target in R[t] else 'UNSAT'), R

def junction_family(K, c, hs):
    adj = {}; U = {}
    def edge(a, b, g):
        adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a); U[(b, a)] = g; U[(a, b)] = inv(g)
    s, u, t = 's', 'u', 't'
    for i in range(K):
        L = i + 2                                     # branch i has L edges from s to u
        nodes = [s] + [f'b{i}_{j}' for j in range(1, L)] + [u]
        for j in range(L): edge(nodes[j], nodes[j + 1], hs[i] if j == 0 else E_ID)
    down = [u, 'd1', 'd2', t]
    for j in range(3): edge(down[j], down[j + 1], c if j == 2 else E_ID)
    return adj, U, s, t

print("[A]/[B] junction family J(K): single-pass K_m-slot protocol vs bitset BFS")
for K in (3, 5, 8, 12):
    hs = random.sample(S5, K); c = random.choice(S5)
    adj, U, s, t = junction_family(K, c, hs)
    res_sat, res_unsat = [], []
    for Km in range(1, K + 2):
        r1, _ = slot_protocol(adj, U, s, t, comp(c, hs[-1]), Km)        # witness = longest branch
        nonmember = next(g for g in S5 if g not in [comp(c, h) for h in hs])
        r2, _ = slot_protocol(adj, U, s, t, nonmember, Km)              # UNSAT instance
        res_sat.append(f"{Km}:{r1}"); res_unsat.append(f"{Km}:{r2}")
    b1, R = bitset_bfs(adj, U, s, t, comp(c, hs[-1]))
    Khom = max(len(R[v]) for v in adj if v != s)
    print(f"  K={K:2d} (K_hom={Khom}): SAT-instance  {' '.join(res_sat)}")
    print(f"           UNSAT-instance {' '.join(res_unsat)};  bitset BFS (120 bits/vertex): {b1}")

print("[A'] adversary over the downstream label c: for K_m < K the latched set at u misses some h_i,")
print("     and choosing c := g* h_i^{-1} makes a SAT instance that the pass cannot certify")
K = 5; hs = random.sample(S5, K)
for Km in (2, 4, 5):
    g_star = random.choice(S5)
    outcomes = []
    for i in range(K):
        c = comp(g_star, inv(hs[i]))
        adj, U, s, t = junction_family(K, c, hs)
        r, slots = slot_protocol(adj, U, s, t, g_star, Km)
        outcomes.append(r)
    latched_u = len(slot_protocol(*junction_family(K, comp(g_star, inv(hs[0])), hs), g_star, Km)[1]['u'])
    print(f"  K_m={Km}: |slots at u| = {latched_u}; outcomes over the K choices of c: {outcomes}")

print("[C] K_hom on random undirected S5-labelled 15x15 mazes (s, t = opposite corners, no horizon)")
def maze(L, extra, q):
    cells = [(x, y) for x in range(L) for y in range(L)]
    # random spanning tree (randomised DFS) + 'extra' random additional edges (loops)
    adj = {c: set() for c in cells}; seen = {(0, 0)}; stack = [(0, 0)]
    while stack:
        x, y = stack[-1]
        nb = [(x + dx, y + dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))
              if 0 <= x + dx < L and 0 <= y + dy < L and (x + dx, y + dy) not in seen]
        if not nb: stack.pop(); continue
        n = random.choice(nb); adj[(x, y)].add(n); adj[n].add((x, y)); seen.add(n); stack.append(n)
    allE = [((x, y), (x + 1, y)) for x in range(L - 1) for y in range(L)] + \
           [((x, y), (x, y + 1)) for x in range(L) for y in range(L - 1)]
    missing = [e for e in allE if e[1] not in adj[e[0]]]
    for (a, b) in random.sample(missing, min(extra, len(missing))): adj[a].add(b); adj[b].add(a)
    U = {}
    for a in adj:
        for b in adj[a]:
            if (b, a) in U: continue
            g = random.choice(S5) if random.random() < q else E_ID
            U[(b, a)] = g; U[(a, b)] = inv(g)
    return adj, U
for extra in (0, 3, 20, 100):
    for q in (0.05, 0.3, 1.0):
        ks = []
        for rep in range(6):
            adj, U = maze(15, extra, q)
            _, R = bitset_bfs(adj, U, (0, 0), (14, 14), E_ID)
            ks.append(max(len(R[v]) for v in adj if v != (0, 0)))
        print(f"  extra loops={extra:3d}, gated-edge fraction q={q:4.2f}: K_hom over 6 mazes = {ks}")

print("[D] K_hom with a hop horizon H (t-avoiding, s-avoiding walks of length <= H), 15x15 mazes, 20 extra loops, q=0.3")
def khom_H(adj, U, s, t, H):
    R = {v: set() for v in adj}; R[s] = {E_ID}; F = [(s, E_ID)]; seen = {(s, E_ID)}
    for hop in range(H):
        Fn = []
        for (u, h) in F:
            if u == t: continue
            for v in adj[u]:
                if v == s: continue
                q = comp(U[(v, u)], h)
                if (v, q) not in seen: seen.add((v, q)); R[v].add(q); Fn.append((v, q))
        F = Fn
    return max(len(R[v]) for v in adj if v != s)
for rep in range(4):
    adj, U = maze(15, 20, 0.3)
    # plain BFS distance s -> t
    dist = {(0, 0): 0}; dq = deque([(0, 0)])
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            if y not in dist: dist[y] = dist[x] + 1; dq.append(y)
    dmin = dist[(14, 14)]
    vals = [(H, khom_H(adj, U, (0, 0), (14, 14), H)) for H in (dmin, dmin + 10, dmin + 40, 4 * dmin)]
    print(f"  maze {rep}: d(s,t)={dmin}; (H, K_hom(H)) = {vals}")
