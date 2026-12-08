"""Shared library for chapter 4 (Protocol 1B under the v2.0 declared domain).

Conventions (v2.0 sec.5, identical to v1.1 Algorithm 1):
  * group elements of S_n are permutation tuples p with p[i] = image of i;
    composition (a*b)[i] = a[b[i]]  (apply b first), so rho(a) rho(b) = rho(a*b);
  * rho_d(sigma) = blockdiag(P_sigma (n x n), I_{d-n-1}, sgn sigma) in B_d^+;
  * transport u -> v is LEFT multiplication: Q_in = U_vu Phi_u ; U_uv = U_vu^T;
  * resonance M(P, Q) = tr(P^T Q) / d.
The protocol uses lookup tables (multiplication and M) that are BUILT FROM THE
MATRICES, so the threshold test is applied to the true values of M.  The reference
BFS and the brute-force walk enumerator use only permutation composition, i.e.
they are independent of the tables.
"""
import itertools
import numpy as np


# ----------------------------------------------------------------- group ----
def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    r = [0] * len(a)
    for i, ai in enumerate(a):
        r[ai] = i
    return tuple(r)


def sign(p):
    s, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s


def cyc(n, *cycles):
    p = list(range(n))
    for c in cycles:
        for i in range(len(c)):
            p[c[i]] = c[(i + 1) % len(c)]
    return tuple(p)


def rho(p, d):
    n = len(p)
    assert d >= n + 1
    R = np.zeros((d, d))
    for i, pi in enumerate(p):
        R[pi, i] = 1.0
    for k in range(n, d - 1):
        R[k, k] = 1.0
    R[d - 1, d - 1] = sign(p)
    return R


class Rep:
    """S_n embedded in B_d^+ ; tables built from the matrices."""

    def __init__(self, n=5, d=6, tables=True):
        self.n, self.d = n, d
        self.elems = list(itertools.permutations(range(n)))
        self.idx = {p: i for i, p in enumerate(self.elems)}
        self.e = self.idx[tuple(range(n))]
        self.mats = np.array([rho(p, d) for p in self.elems])
        if tables:
            N = len(self.elems)
            flat = self.mats.reshape(N, -1)
            self.Mtab = flat @ flat.T / d            # M(g_i, g_j) = tr(g_i^T g_j)/d
            # multiplication table from matrix products (row i, col j: index of mats[i] @ mats[j])
            key = {tuple(np.rint(m).astype(int).ravel()): k for k, m in enumerate(self.mats)}
            self.mul = np.zeros((N, N), dtype=np.int32)
            for i in range(N):
                prods = np.einsum('ab,nbc->nac', self.mats[i], self.mats)
                for j in range(N):
                    self.mul[i, j] = key[tuple(np.rint(prods[j]).astype(int).ravel())]
            self.inv = np.array([key[tuple(np.rint(m.T).astype(int).ravel())] for m in self.mats])

    def M(self, i, j):
        return self.Mtab[i, j]


# ----------------------------------------------------------------- graph ----
class LGraph:
    """undirected simple graph; lab[(v,u)] = index of U_vu (transport u -> v), lab[(u,v)] = inverse."""

    def __init__(self, n, rep):
        self.n, self.rep = n, rep
        self.adj = {i: [] for i in range(n)}
        self.lab = {}

    def add_edge(self, u, v, g_vu):
        assert u != v and v not in self.adj[u]
        self.adj[u].append(v)
        self.adj[v].append(u)
        self.lab[(v, u)] = g_vu
        self.lab[(u, v)] = int(self.rep.inv[g_vu])

    def remove_edge(self, u, v):
        self.adj[u].remove(v)
        self.adj[v].remove(u)
        del self.lab[(v, u)]
        del self.lab[(u, v)]

    def set_label(self, u, v, g_vu):
        self.lab[(v, u)] = g_vu
        self.lab[(u, v)] = int(self.rep.inv[g_vu])

    def copy(self):
        G = LGraph(self.n, self.rep)
        G.adj = {k: list(v) for k, v in self.adj.items()}
        G.lab = dict(self.lab)
        return G

    def edges(self):
        return sorted({(min(u, v), max(u, v)) for (v, u) in self.lab})


# -------------------------------------------- Protocol 1B (v2.0 domain) ----
def protocol1b(G, s, t, g_target, H, Km, tau, t_rule='v11', exclude_s=True, absorb_t=True):
    """Algorithm 1 of v1.1 verbatim (lines 1-25) with the v2.0 three-state output.
    t_rule='v11'     : t allocates a slot for every new arriving element (v1.1 line 9-11)
    t_rule='refined' : t stores only g_target (other arrivals at t are discarded; they can
                       never be expanded because t absorbs)
    Returns a certificate dict."""
    rep = G.rep
    Mt = rep.Mtab
    slots = {v: [] for v in range(G.n)}          # each slot: [g, parent(u,k) or None, hop]
    slots[s].append([rep.e, None, 0])
    F = [(s, 0)]
    drops = []                                   # overflow record: every dropped (hop, v, g)
    for hop in range(H):                         # line 2
        Fn = []
        for (u, ku) in F:
            if absorb_t and u == t:              # line 4
                continue
            gu = slots[u][ku][0]
            for v in G.adj[u]:                   # line 5
                if exclude_s and v == s:
                    continue
                q = int(rep.mul[G.lab[(v, u)], gu])          # line 6: Q_in = U_vu Phi_u
                occ = slots[v]
                if occ and Mt[q, [o[0] for o in occ]].max() > tau:   # line 7-8 duplicate
                    continue
                if t_rule == 'refined' and v == t and not Mt[q, g_target] > tau:
                    continue
                if len(occ) < Km:                                # line 9-11
                    occ.append([q, (u, ku), hop + 1])
                    Fn.append((v, len(occ) - 1))
                else:                                            # line 12-13
                    drops.append((hop + 1, v, q))
        F = Fn
    hits = [k for k, o in enumerate(slots[t]) if Mt[o[0], g_target] > tau]   # line 18-19
    overflow = len(drops) > 0
    cert = dict(K_m=Km, H=H, s=s, t=t, g_target=g_target, overflow=overflow, drops=drops,
                occupancy=max(len(x) for x in slots.values()), chain=None)
    if hits:
        k = hits[0]
        chain, cur = [], (t, k)
        while cur is not None:
            g, par, hp = slots[cur[0]][cur[1]]
            chain.append((cur[0], cur[1], g, hp))
            cur = par
        cert['chain'] = chain[::-1]
        cert['verdict'] = 'SAT'
    elif not overflow:
        cert['verdict'] = 'UNSAT_IN_DOMAIN'
    else:
        cert['verdict'] = 'OVERFLOW_INCOMPLETE'
    cert['slots'] = slots
    return cert


# ------------------------------------------------- independent references ----
def walk_product_perm(G, walk):
    """product U_{v_L v_{L-1}} ... U_{v_1 v_0} computed by permutation composition only"""
    rep = G.rep
    g = tuple(range(rep.n))
    for u, v in zip(walk[:-1], walk[1:]):
        g = compose(rep.elems[G.lab[(v, u)]], g)
    return rep.idx[g]


def domain_bfs(G, s, t, H, exclude_s=True, absorb_t=True):
    """BFS on the restricted covering graph G~_D (arcs (u,g)->(v,U_vu g), u != t, v != s),
    permutation arithmetic only.  Returns dist{(v, perm_index): hop}."""
    rep = G.rep
    e = tuple(range(rep.n))
    start = (s, e)
    dist = {start: 0}
    frontier = [start]
    for hop in range(H):
        nxt = []
        for (u, g) in frontier:
            if absorb_t and u == t:
                continue
            for v in G.adj[u]:
                if exclude_s and v == s:
                    continue
                h = compose(rep.elems[G.lab[(v, u)]], g)
                if (v, h) not in dist:
                    dist[(v, h)] = hop + 1
                    nxt.append((v, h))
        frontier = nxt
    return {(v, rep.idx[g]): d for (v, g), d in dist.items()}


def reach_sets(dist, n):
    R = {v: set() for v in range(n)}
    for (v, g) in dist:
        R[v].add(g)
    return R


def khom(G, s, t, H):
    dist = domain_bfs(G, s, t, H)
    R = reach_sets(dist, G.n)
    k_all = max(len(R[v]) for v in range(G.n))
    k_not_t = max(len(R[v]) for v in range(G.n) if v != t)
    return k_all, k_not_t, R, dist


def brute_force_domain(G, s, t, H):
    """enumerate ALL in-domain walks of length <= H (no s after start, stop at first t):
    returns {g_index: shortest length} of products reaching t."""
    best = {}

    def rec(walk):
        u = walk[-1]
        if len(walk) > 1 and u == t:
            g = walk_product_perm(G, walk)
            L = len(walk) - 1
            if g not in best or L < best[g]:
                best[g] = L
            return
        if len(walk) - 1 >= H:
            return
        for v in G.adj[u]:
            if v == s:
                continue
            walk.append(v)
            rec(walk)
            walk.pop()

    rec([s])
    return best


def unrestricted_bfs(G, s, t, g_target, H):
    """BFS on the FULL covering graph (walks may revisit s and pass through t)."""
    rep = G.rep
    e = tuple(range(rep.n))
    start = (s, e)
    prev = {start: None}
    frontier = [start]
    target = (t, rep.elems[g_target])
    for hop in range(H):
        nxt = []
        for (u, g) in frontier:
            for v in G.adj[u]:
                h = compose(rep.elems[G.lab[(v, u)]], g)
                if (v, h) not in prev:
                    prev[(v, h)] = (u, g)
                    nxt.append((v, h))
        frontier = nxt
        if target in prev:
            break
    if target not in prev:
        return None
    walk, cur = [], target
    while cur is not None:
        walk.append(cur[0])
        cur = prev[cur]
    return walk[::-1]


def check_chain(G, cert):
    """soundness check of a SAT certificate, independent of the protocol tables.
    returns (ok, walk, reasons)"""
    s, t, H, g_target = cert['s'], cert['t'], cert['H'], cert['g_target']
    chain = cert['chain']
    walk = [c[0] for c in chain]
    reasons = []
    if walk[0] != s:
        reasons.append('start')
    if walk[-1] != t:
        reasons.append('end')
    if any(v == s for v in walk[1:]):
        reasons.append('s-return')
    if any(v == t for v in walk[:-1]):
        reasons.append('t-pass')
    if len(walk) - 1 > H or len(walk) < 2:
        reasons.append('length')
    if any(v not in G.adj[u] for u, v in zip(walk[:-1], walk[1:])):
        reasons.append('adjacency')
    if not reasons and walk_product_perm(G, walk) != g_target:
        reasons.append('product')
    states = [(c[0], c[2]) for c in chain]
    if len(set(states)) != len(states):
        reasons.append('repeated-state')
    if [c[3] for c in chain] != list(range(len(chain))):
        reasons.append('hop-index')
    return (len(reasons) == 0), walk, reasons


def random_graph(n, m, rng, rep, label_mode='uniform', p_trans=0.5):
    """G(n, m) uniform random simple graph with random S_n labels."""
    import networkx as nx
    nxg = nx.gnm_random_graph(n, m, seed=int(rng.integers(0, 2**31 - 1)))
    G = LGraph(n, rep)
    trans = [rep.idx[cyc(rep.n, (i, j))] for i in range(rep.n) for j in range(i + 1, rep.n)]
    for (u, v) in nxg.edges():
        if label_mode == 'uniform':
            g = int(rng.integers(0, len(rep.elems)))
        elif label_mode == 'trans':
            g = int(trans[rng.integers(0, len(trans))]) if rng.random() < p_trans else rep.e
        else:
            raise ValueError(label_mode)
        G.add_edge(u, v, g)
    return G


def grid_graph(a, b, rng, rep, label_mode='uniform', p_trans=0.5):
    import networkx as nx
    nxg = nx.grid_2d_graph(a, b)
    nodes = list(nxg.nodes())
    m = {x: i for i, x in enumerate(nodes)}
    G = LGraph(len(nodes), rep)
    trans = [rep.idx[cyc(rep.n, (i, j))] for i in range(rep.n) for j in range(i + 1, rep.n)]
    for (u, v) in nxg.edges():
        if label_mode == 'uniform':
            g = int(rng.integers(0, len(rep.elems)))
        else:
            g = int(trans[rng.integers(0, len(trans))]) if rng.random() < p_trans else rep.e
        G.add_edge(m[u], m[v], g)
    return G
