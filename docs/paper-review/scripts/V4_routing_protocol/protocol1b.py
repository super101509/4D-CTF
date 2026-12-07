"""
Faithful implementation of Algorithm 1 (Protocol 1B) of 4D-CTF v1.1, p.21,
plus a brute-force walk enumerator, used to test concerns D15 and D16.

Conventions (from the paper):
  rho(sigma) = blockdiag(P_sigma, sgn(sigma)) in SO(6)          (A.14, p.62)
  M(P,Q) = tr(P^T Q)/6                                            (Lemma 4.1)
  tau_match = 0.75
  transport u -> v : Q_in = U_vu Phi_u   (Algorithm 1 line 6), U_uv = U_vu^T
  line 4 : active slots with u == t are skipped   ("Target t absorbs")
  line 5 : neighbours v in N(u) minus {s}
"""
import itertools
import numpy as np

N5 = 5


def perm_matrix(p):
    P = np.zeros((N5, N5))
    for i, pi in enumerate(p):
        P[pi, i] = 1.0
    return P


def sign(p):
    p = list(p)
    s = 1
    seen = [False] * len(p)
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


def rho(p):
    R = np.zeros((6, 6))
    R[:5, :5] = perm_matrix(p)
    R[5, 5] = sign(p)
    return R


def cyc(*cycles):
    """permutation of {0..4} from disjoint cycles"""
    p = list(range(N5))
    for c in cycles:
        for i in range(len(c)):
            p[c[i]] = c[(i + 1) % len(c)]
    return tuple(p)


ALL = [rho(p) for p in itertools.permutations(range(N5))]
I6 = np.eye(6)


def M(P, Q):
    return np.trace(P.T @ Q) / 6.0


def snap(Q):
    best = max(ALL, key=lambda g: M(g, Q))
    return best.copy()


def key(P):
    return tuple(np.rint(P).astype(int).ravel())


class Graph:
    def __init__(self, n):
        self.n = n
        self.adj = {i: [] for i in range(n)}
        self.U = {}

    def add_edge(self, u, v, U_vu):
        """undirected edge {u,v}; transport u->v is U_vu, v->u is U_vu^T"""
        self.adj[u].append(v)
        self.adj[v].append(u)
        self.U[(v, u)] = U_vu.copy()
        self.U[(u, v)] = U_vu.T.copy()


def protocol1b(G, s, t, greq, Km, H, tau=0.75, exclude_s=True, absorb_t=True):
    """Algorithm 1 verbatim. Returns (verdict, traced vertex walk or None, slots)."""
    slots = {v: [] for v in range(G.n)}       # list of (Phi, parent(u,k), hop)
    slots[s].append((I6.copy(), None, 0))
    F = [(s, 0)]
    overflow = False
    for hop in range(H):
        Fn = []
        for (u, ku) in F:
            if absorb_t and u == t:
                continue
            for v in G.adj[u]:
                if exclude_s and v == s:
                    continue
                Qin = G.U[(v, u)] @ slots[u][ku][0]
                occ = slots[v]
                if occ and max(M(P[0], Qin) for P in occ) > tau:
                    continue
                elif len(occ) < Km:
                    slots[v].append((snap(Qin), (u, ku), hop + 1))
                    Fn.append((v, len(slots[v]) - 1))
                else:
                    overflow = True
        F = Fn
    Ms = [M(P[0], greq) for P in slots[t]]
    hits = [k for k, m in enumerate(Ms) if m > tau]
    if hits:
        k = hits[0]
        walk = [t]
        cur = (t, k)
        while slots[cur[0]][cur[1]][1] is not None:
            cur = slots[cur[0]][cur[1]][1]
            walk.append(cur[0])
        walk = walk[::-1]
        return 'SAT', walk, slots, overflow
    if not overflow:
        return 'UNSAT', None, slots, overflow
    return 'OVERFLOW', None, slots, overflow


def walk_product(G, walk):
    P = I6.copy()
    for u, v in zip(walk[:-1], walk[1:]):
        P = G.U[(v, u)] @ P
    return P


def unrestricted_bfs(G, s, t, greq, H):
    """BFS on the FULL covering graph V x G (walks may revisit s and pass through t).
    Returns a shortest unrestricted walk s->t with product greq, or None."""
    start = (s, key(I6))
    prev = {start: None}
    frames = {start: I6.copy()}
    frontier = [start]
    target = (t, key(greq))
    for hop in range(H):
        nf = []
        for node in frontier:
            u = node[0]
            for v in G.adj[u]:
                Q = G.U[(v, u)] @ frames[node]
                nk = (v, key(Q))
                if nk not in prev:
                    prev[nk] = node
                    frames[nk] = Q
                    nf.append(nk)
        frontier = nf
        if target in prev:
            break
    if target not in prev:
        return None
    walk = []
    cur = target
    while cur is not None:
        walk.append(cur[0])
        cur = prev[cur]
    return walk[::-1]
