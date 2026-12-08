"""Second referee pass for chapter 4: three supplementary checks (independent of t4_lib).

(A) Theorem 4.16, single-loop lollipop.  For W = P_s C P_t (|P_s| = m, |P_t| = n, loop length ell >= 3,
    loop holonomy h != I) the harmonic flux into t is F = n^{-1} U_{t<-a} X U_{a<-s} with
        X = alpha_s (I - alpha_o I - alpha_c M)^{-1},   M = (1-f) I + (f/2)(h + h^T).
    For the simple random walk alpha_s = 1/(4m), alpha_t = 1/(4n), alpha_c f = 1/(2 ell), hence the
    eigenvalues of X are  alpha_s / (alpha_s + alpha_t + (1 - cos theta_k)/(2 ell)),  e^{i theta_k} in spec(h).
    The script solves the harmonic system directly and checks: X := n U_{t<-a}^T F U_{a<-s}^T is symmetric
    positive definite, its spectrum equals the closed form, the polar factor of F is the shortcut product,
    and the singular values are not all equal (pointer-group h).  Control: h = -I with generic SO(d) labels
    gives equal singular values (the remark after the proof).
(B) Definition 4.18, SAT_LIVE_REVERIFIED must clear the 'shortest' flag: an explicit 4-vertex example and a
    random census (gauge change at an interior chain vertex keeps the chain product; added edges may create
    a shorter live witness).
(C) Slot allocation and head-diagonal mem coupling: if an arrival transported on head k may only be written
    into head k at the next vertex (v2.0 section 2.2 couples equal heads only), then every slot stays on
    the head of (s,1) and Protocol 1B behaves exactly like K_m = 1; Theorem 4.8 fails for that variant.
Run: OMP_NUM_THREADS=1 python3 -I check_referee_supplement.py
"""
import itertools
from collections import deque

import numpy as np

rng = np.random.default_rng(20261208)


# ------------------------------------------------------------------ group rho(S_n) < B_d^+, n = d - 1
def sgn(p):
    p = list(p)
    seen, s = [False] * len(p), 1
    for i in range(len(p)):
        if not seen[i]:
            j, c = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                c += 1
            if c % 2 == 0:
                s = -s
    return s


def rho(p, d):
    n = len(p)
    M = np.eye(d)
    M[:n, :n] = 0.0
    for i in range(n):
        M[p[i], i] = 1.0
    M[d - 1, d - 1] = sgn(p)
    return M


def compose(a, b):                     # (a b)(i) = a(b(i)), so rho(a) rho(b) = rho(ab)
    return tuple(a[b[i]] for i in range(len(b)))


def inverse(a):
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)


def rand_perm(n):
    return tuple(int(x) for x in rng.permutation(n))


def rand_SO(d):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


# ------------------------------------------------------------------ (A) lollipop readout
def lollipop(m, n, ell, d, label):
    """label(edge_index) -> d x d orthogonal matrix for the edge traversed in walk direction."""
    Ps = ['s'] + [('p', i) for i in range(1, m)] + ['a']
    Cy = ['a'] + [('c', i) for i in range(1, ell)] + ['a']
    Pt = ['a'] + [('q', i) for i in range(1, n)] + ['t']
    U, adj = {}, {}
    k = 0
    for seq in (Ps, Cy, Pt):
        for u, v in zip(seq[:-1], seq[1:]):
            M = label(k, seq is Cy and v == 'a')
            k += 1
            U[(v, u)] = M
            U[(u, v)] = M.T
            adj.setdefault(u, []).append(v)
            adj.setdefault(v, []).append(u)
    W = Ps + Cy[1:] + Pt[1:]
    return Ps, Cy, Pt, W, U, adj


def walk_product(seq, U, d):
    P = np.eye(d)
    for u, v in zip(seq[:-1], seq[1:]):
        P = U[(v, u)] @ P
    return P


def harmonic_flux(U, adj, d):
    interior = [x for x in adj if x not in ('s', 't')]
    pos = {x: i for i, x in enumerate(interior)}
    N = len(interior)
    A = np.zeros((N * d, N * d))
    B = np.zeros((N * d, d))
    for x in interior:
        i = pos[x]
        A[i * d:(i + 1) * d, i * d:(i + 1) * d] += len(adj[x]) * np.eye(d)
        for y in adj[x]:
            if y == 's':
                B[i * d:(i + 1) * d] += U[(x, y)]
            elif y == 't':
                pass
            else:
                j = pos[y]
                A[i * d:(i + 1) * d, j * d:(j + 1) * d] -= U[(x, y)]
    Phi = np.linalg.solve(A, B)
    F = np.zeros((d, d))
    for y in adj['t']:
        F += U[('t', y)] @ Phi[pos[y] * d:(pos[y] + 1) * d]
    return F


def polar(F):
    Uu, S, Vt = np.linalg.svd(F)
    return Uu @ Vt, S


print("=" * 88)
print("(A) single-loop lollipop: direct harmonic solve vs the random-walk closed form (Theorem 4.16)")
print("=" * 88)
statA = dict(trials=0, spd=0, sym_err=0.0, spec_err=0.0, polar_short=0, polar_target=0, unequal=0,
             min_ratio=np.inf, alpha_o0=0)
for trial in range(400):
    d, nperm = (6, 5) if trial < 300 else (8, 7)
    m, n, ell = int(rng.integers(1, 5)), int(rng.integers(1, 5)), int(rng.integers(3, 8))
    while True:
        perms = {}

        def lab(k, _last, perms=perms, d=d, nperm=nperm):
            perms[k] = rand_perm(nperm)
            return rho(perms[k], d)

        Ps, Cy, Pt, W, U, adj = lollipop(m, n, ell, d, lab)
        h = walk_product(Cy, U, d)
        if not np.allclose(h, np.eye(d)):
            break
    g_target = walk_product(W, U, d)
    Uas = walk_product(Ps, U, d)
    Uta = walk_product(Pt, U, d)
    shortcut = Uta @ Uas
    F = harmonic_flux(U, adj, d)
    Q, S = polar(F)
    X = n * Uta.T @ F @ Uas.T
    sym = np.abs(X - X.T).max()
    ev = np.linalg.eigvalsh(0.5 * (X + X.T))
    a_s, a_t, acf = 1 / (4 * m), 1 / (4 * n), 1 / (2 * ell)
    theta = np.angle(np.linalg.eigvals(h))
    pred = np.sort(a_s / (a_s + a_t + acf * (1 - np.cos(theta))))
    statA['trials'] += 1
    statA['spd'] += ev.min() > 0
    statA['sym_err'] = max(statA['sym_err'], sym)
    statA['spec_err'] = max(statA['spec_err'], np.abs(np.sort(ev) - pred).max())
    statA['polar_short'] += np.abs(Q - shortcut).max() < 1e-9
    statA['polar_target'] += np.abs(Q - g_target).max() < 1e-9
    statA['unequal'] += S.max() / S.min() > 1 + 1e-9
    statA['min_ratio'] = min(statA['min_ratio'], S.max() / S.min())
    statA['alpha_o0'] += (m == 1 and n == 1)
print(f"lollipops with pointer-group labels (300 in rho(S5)<B6+, 100 in rho(S7)<B8+), loop holonomy != I: "
      f"{statA['trials']} (m = n = 1, i.e. alpha_o = 0: {statA['alpha_o0']})")
print(f"  X = n U_ta^T F U_as^T symmetric: max |X - X^T| = {statA['sym_err']:.1e}; positive definite in "
      f"{statA['spd']}/{statA['trials']}")
print(f"  spectrum of X vs closed form alpha_s/(alpha_s+alpha_t+(1-cos theta)/(2 ell)): max error "
      f"{statA['spec_err']:.1e}")
print(f"  polar factor == shortcut product: {statA['polar_short']}/{statA['trials']}; == g_target: "
      f"{statA['polar_target']}/{statA['trials']}")
print(f"  singular values not all equal: {statA['unequal']}/{statA['trials']} (min sigma_max/sigma_min = "
      f"{statA['min_ratio']:.4f})")

# control: h = -I with generic SO(6) labels -> equal singular values, polar factor still the shortcut
eq, psh, cnt = 0, 0, 0
for trial in range(40):
    d = 6
    m, n, ell = int(rng.integers(1, 4)), int(rng.integers(1, 4)), int(rng.integers(3, 7))
    store = {}

    def lab2(k, last, store=store, d=d):
        if not last:
            store[k] = rand_SO(d)
            return store[k]
        return None                       # placeholder, fixed below

    Ps = ['s'] + [('p', i) for i in range(1, m)] + ['a']
    Cy = ['a'] + [('c', i) for i in range(1, ell)] + ['a']
    Pt = ['a'] + [('q', i) for i in range(1, n)] + ['t']
    U, adj = {}, {}
    for seq in (Ps, Cy, Pt):
        for u, v in zip(seq[:-1], seq[1:]):
            M = rand_SO(d)
            U[(v, u)], U[(u, v)] = M, M.T
            adj.setdefault(u, []).append(v)
            adj.setdefault(v, []).append(u)
    # re-choose the last loop edge so that the loop holonomy is -I
    u, v = Cy[-2], Cy[-1]
    rest = walk_product(Cy[:-1], U, d)
    M = -np.eye(d) @ rest.T
    U[(v, u)], U[(u, v)] = M, M.T
    h = walk_product(Cy, U, d)
    assert np.allclose(h, -np.eye(d))
    F = harmonic_flux(U, adj, d)
    Q, S = polar(F)
    shortcut = walk_product(Pt, U, d) @ walk_product(Ps, U, d)
    cnt += 1
    eq += S.max() / S.min() < 1 + 1e-9
    psh += np.abs(Q - shortcut).max() < 1e-9
print(f"  control h = -I (generic SO(6) labels, not a pointer group): equal singular values {eq}/{cnt}; "
      f"polar factor == shortcut {psh}/{cnt}")

# ------------------------------------------------------------------ (B) IF4: REVERIFIED and the shortest flag
print("\n" + "=" * 88)
print("(B) IF4: SAT_LIVE_REVERIFIED does not preserve shortestness (Definition 4.18)")
print("=" * 88)
NP = 5
ID = tuple(range(NP))


def cover_bfs(adj, U, s, t, H):
    """distances and parents on the restricted covering graph, left action."""
    dist = {(s, ID): 0}
    par = {(s, ID): None}
    dq = deque([(s, ID)])
    while dq:
        x = dq.popleft()
        u, g = x
        if u == t or dist[x] >= H:
            continue
        for v in adj[u]:
            if v == s:
                continue
            y = (v, compose(U[(v, u)], g))
            if y not in dist:
                dist[y] = dist[x] + 1
                par[y] = x
                dq.append(y)
    return dist, par


def chain_to(par, y):
    out = []
    while y is not None:
        out.append(y[0])
        y = par[y]
    return out[::-1]


def perm_walk_product(W, U):
    g = ID
    for u, v in zip(W[:-1], W[1:]):
        g = compose(U[(v, u)], g)
    return g


def revalidate_sat(W, gt, Usnap, Ulive, Esnap, Elive):
    delta = {e for e in Esnap | Elive
             if (e in Esnap) != (e in Elive) or (e in Esnap and Usnap[e[::-1]] != Ulive[e[::-1]])}
    if not delta:
        return 'LIVE_VALID'
    EW = {tuple(sorted(e)) for e in zip(W[:-1], W[1:])}
    if not (EW & delta):
        return 'SAT_LIVE_UPGRADED'
    if EW <= Elive and perm_walk_product(W, Ulive) == gt:
        return 'SAT_LIVE_REVERIFIED'
    return 'STALE_ABORT'


def add_edge(adj, U, E, u, v, g):
    adj[u].append(v)
    adj[v].append(u)
    U[(v, u)] = g
    U[(u, v)] = inverse(g)
    E.add(tuple(sorted((u, v))))


# explicit example: path s - a - b - t, H = 4
adj = {0: [], 1: [], 2: [], 3: []}
U, E = {}, set()
for (u, v) in ((0, 1), (1, 2), (2, 3)):
    add_edge(adj, U, E, u, v, rand_perm(NP))
H = 4
dist, par = cover_bfs(adj, U, 0, 3, H)
gt = perm_walk_product([0, 1, 2, 3], U)
W = chain_to(par, (3, gt))
k = (1, 0, 2, 3, 4)
Ul = dict(U)
Ul[(1, 0)] = compose(k, U[(1, 0)])
Ul[(0, 1)] = inverse(Ul[(1, 0)])
Ul[(2, 1)] = compose(U[(2, 1)], inverse(k))
Ul[(1, 2)] = inverse(Ul[(2, 1)])
adjl = {x: list(y) for x, y in adj.items()}
El = set(E)
add_edge(adjl, Ul, El, 0, 3, gt)
verdict = revalidate_sat(W, gt, U, Ul, E, El)
distl, _ = cover_bfs(adjl, Ul, 0, 3, H)
print(f"explicit example: snapshot chain {W} (length {len(W) - 1}, shortest); live: gauge k = (01) at vertex 1 "
      f"(edges {{0,1}}, {{1,2}} relabelled) and new edge {{0,3}} with U_30 = g_target")
print(f"  rule verdict {verdict}; live product of the chain == g_target: {perm_walk_product(W, Ul) == gt}; "
      f"live shortest length {distl[(3, gt)]} < {len(W) - 1}")

# random census
cens = dict(runs=0, reverified=0, nonshortest=0, product_ok=0)
for it in range(300):
    nv, ne = 10, 15
    while True:
        pairs = list(itertools.combinations(range(nv), 2))
        sel = rng.choice(len(pairs), ne, replace=False)
        edges = [pairs[i] for i in sel]
        adj = {x: [] for x in range(nv)}
        for (u, v) in edges:
            adj[u].append(v)
            adj[v].append(u)
        seen, st = {0}, [0]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        if len(seen) == nv:
            break
    adj = {x: [] for x in range(nv)}
    U, E = {}, set()
    for (u, v) in edges:
        add_edge(adj, U, E, u, v, rand_perm(NP))
    s, t, H = 0, nv - 1, 8
    dist, par = cover_bfs(adj, U, s, t, H)
    Rt = sorted(g for (v, g) in dist if v == t)
    if not Rt:
        continue
    gt = Rt[int(rng.integers(len(Rt)))]
    W = chain_to(par, (t, gt))
    inner = [x for x in W[1:-1]]
    if not inner:
        continue
    vg = inner[int(rng.integers(len(inner)))]
    k = rand_perm(NP)
    while k == ID:
        k = rand_perm(NP)
    Ul = dict(U)
    for y in adj[vg]:                               # gauge transformation at vg
        Ul[(vg, y)] = compose(k, U[(vg, y)])
        Ul[(y, vg)] = inverse(Ul[(vg, y)])
    adjl = {x: list(y) for x, y in adj.items()}
    El = set(E)
    nonedges = [p for p in itertools.combinations(range(nv), 2) if p not in El]
    for j in rng.choice(len(nonedges), int(rng.integers(1, 3)), replace=False):
        u, v = nonedges[j]
        add_edge(adjl, Ul, El, u, v, rand_perm(NP))
    verdict = revalidate_sat(W, gt, U, Ul, E, El)
    distl, _ = cover_bfs(adjl, Ul, s, t, H)
    cens['runs'] += 1
    cens['product_ok'] += perm_walk_product(W, Ul) == gt
    if verdict == 'SAT_LIVE_REVERIFIED':
        cens['reverified'] += 1
        cens['nonshortest'] += distl[(t, gt)] < len(W) - 1
print(f"random census (G(10,15), rho(S5), H = 8; shortest snapshot witness; gauge at an interior chain vertex "
      f"plus 1-2 added edges): runs {cens['runs']}, chain product preserved {cens['product_ok']}, verdict "
      f"SAT_LIVE_REVERIFIED {cens['reverified']}, of which no longer shortest {cens['nonshortest']}")

# ------------------------------------------------------------------ (C) head-diagonal slot allocation
print("\n" + "=" * 88)
print("(C) slot allocation restricted to the arriving head (head-diagonal mem coupling)")
print("=" * 88)


def protocol(adj, U, s, t, gt, H, Km, same_head=False):
    slots = {v: [] for v in adj}                    # entries (g, head, hop)
    slots[s].append((ID, 0, 0))
    frontier = [(s, 0)]
    overflow = False
    for ell in range(H):
        new = []
        for (u, ku) in frontier:
            if u == t:
                continue
            g, head, _ = slots[u][ku]
            for v in adj[u]:
                if v == s:
                    continue
                Q = compose(U[(v, u)], g)
                if any(x[0] == Q for x in slots[v]):
                    continue
                if same_head:
                    if any(x[1] == head for x in slots[v]) or head >= Km:
                        overflow = True
                        continue
                    slots[v].append((Q, head, ell + 1))
                else:
                    if len(slots[v]) >= Km:
                        overflow = True
                        continue
                    slots[v].append((Q, len(slots[v]), ell + 1))
                new.append((v, len(slots[v]) - 1))
        frontier = new
    if any(x[0] == gt for x in slots[t]):
        return 'SAT', overflow, max(len(x) for x in slots.values())
    return ('UNSAT_IN_DOMAIN' if not overflow else 'OVERFLOW_INCOMPLETE'), overflow, \
        max(len(x) for x in slots.values())


adj = {0: [], 1: [], 2: [], 3: [], 4: []}
U, E = {}, set()
sig = (1, 0, 2, 3, 4)
for (u, v, g) in ((0, 1, ID), (0, 2, sig), (1, 3, ID), (2, 3, ID), (3, 4, ID)):
    add_edge(adj, U, E, u, v, g)
dist, _ = cover_bfs(adj, U, 0, 4, 3)
khom = max(len({g for (v, g) in dist if v == x}) for x in adj)
for gt in (ID, sig):
    a = protocol(adj, U, 0, 4, gt, 3, 2)
    b = protocol(adj, U, 0, 4, gt, 3, 2, same_head=True)
    print(f"diamond s-{{a,b}}-c-t, U_bs = (01), H = 3, K_hom(D) = {khom}, K_m = 2, g_target = {gt}: "
          f"any-free-slot {a[0]} (overflow {a[1]}); same-head {b[0]} (overflow {b[1]}, max occupancy {b[2]})")

C = dict(runs=0, abstract_ovf=0, samehead_ovf=0, khom_ge2=0, equal_to_km1=0)
for it in range(200):
    nv, ne = 10, 14
    while True:
        pairs = list(itertools.combinations(range(nv), 2))
        sel = rng.choice(len(pairs), ne, replace=False)
        edges = [pairs[i] for i in sel]
        a2 = {x: [] for x in range(nv)}
        for (u, v) in edges:
            a2[u].append(v)
            a2[v].append(u)
        seen, st = {0}, [0]
        while st:
            x = st.pop()
            for y in a2[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        if len(seen) == nv:
            break
    adj = {x: [] for x in range(nv)}
    U, E = {}, set()
    for (u, v) in edges:
        add_edge(adj, U, E, u, v, rand_perm(NP))
    s, t, H = 0, nv - 1, 7
    dist, _ = cover_bfs(adj, U, s, t, H)
    khom = max(len({g for (v, g) in dist if v == x}) for x in adj)
    Rt = sorted(g for (v, g) in dist if v == t)
    gt = Rt[int(rng.integers(len(Rt)))] if Rt else rand_perm(NP)
    a = protocol(adj, U, s, t, gt, H, khom)
    b = protocol(adj, U, s, t, gt, H, khom, same_head=True)
    c1 = protocol(adj, U, s, t, gt, H, 1)
    C['runs'] += 1
    C['abstract_ovf'] += a[1]
    C['samehead_ovf'] += b[1]
    C['khom_ge2'] += khom >= 2
    C['equal_to_km1'] += (b[0], b[1]) == (c1[0], c1[1])
print(f"random G(10,14), rho(S5), H = 7, K_m = K_hom(D): runs {C['runs']}; overflow with any-free-slot "
      f"allocation {C['abstract_ovf']}; with same-head allocation {C['samehead_ovf']} (instances with "
      f"K_hom(D) >= 2: {C['khom_ge2']}); same-head run identical to the K_m = 1 run in {C['equal_to_km1']}/{C['runs']}")
