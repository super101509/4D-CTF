"""Referee checks for chapter 4 (Protocol 1B under the v2.0 declared domain).

Independent re-implementation: this script does NOT import t4_lib.  It has its own permutation
arithmetic, its own rho_d, and its own Protocol 1B in which every duplicate / target test is the
float resonance test M(P,Q) = tr(P^T Q)/d > tau on the matrices, and in which the frontier order
and the neighbour order are RANDOMISED in every run.

Parts
  A  Thm 4.6-4.8 / Prop 4.9 for rho(S5) in B6+ (tau = 0.75) and for rho8(S5), rho(S7) in B8+
     (tau = 0.875); both t-rules.  Refined rule: SAT <=> some latched slot (v,k), v in N(t),
     hop <= H-1, U_tv Phi = g_target.  v1.1 rule: how often that slot exists but t is jammed.
  B  pendant reduction: switching off no-s-return and/or absorbed-t is equivalent to adding a
     pendant source s' and/or a pendant target t' (labels I) and using H' = H + #pendants.
  C  degenerate query s = t.
  D  readings of the v1.1 K_hom (t included / t excluded); v1.1 Thm 4.3(3) and Prop 4.4(i).
  E  pigeonhole per instance (T = 1): completeness although K_m < K_hom(D); the per-instance
     necessary condition |R_D(t)| <= K_m * deg(t) (refined) and |R_D(t)| <= K_m (v1.1 rule).
  F  hop-asynchronous processing (random global order, hop counters kept, write-once slots):
     false UNSAT_IN_DOMAIN without any overflow.
  G  IF4: an explicit UNSAT flip (add the edge {s,t} with label g_target) caught by Rel.
  H  R1 gate readout on single-loop lollipops (always the shortcut product / never g_target) and
     polar-only coincidences on random non-simple chains.
Run: OMP_NUM_THREADS=1 python3 -I check_referee_protocol.py
"""
import itertools
import time
import numpy as np
import networkx as nx

T0 = time.time()


# ------------------------------------------------------------------ group --------
def compose(a, b):                      # (a*b)(i) = a(b(i)), apply b first
    return tuple(a[i] for i in b)


def inverse(a):
    r = [0] * len(a)
    for i, ai in enumerate(a):
        r[ai] = i
    return tuple(r)


def sgn(p):
    s, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            s *= -1 if L % 2 == 0 else 1
    return s


def rho(p, d):
    n = len(p)
    R = np.zeros((d, d))
    for i, pi in enumerate(p):
        R[pi, i] = 1.0
    for k in range(n, d - 1):
        R[k, k] = 1.0
    R[d - 1, d - 1] = sgn(p)
    return R


class Grp:
    def __init__(self, n, d):
        self.n, self.d, self.e = n, d, tuple(range(n))
        self.order = math_factorial(n)
        self._m = {}

    def mat(self, p):
        m = self._m.get(p)
        if m is None:
            m = rho(p, self.d)
            self._m[p] = m
        return m

    def rand(self, rng):
        return tuple(int(x) for x in rng.permutation(self.n))


def math_factorial(n):
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


# ------------------------------------------------------------------ graphs -------
class Inst:
    """undirected simple graph, lab[(v,u)] = U_vu (permutation), lab[(u,v)] = inverse"""

    def __init__(self, n):
        self.n = n
        self.adj = {i: [] for i in range(n)}
        self.lab = {}

    def add(self, u, v, g_vu):
        if u not in self.adj:
            self.adj[u] = []
        if v not in self.adj:
            self.adj[v] = []
        self.adj[u].append(v)
        self.adj[v].append(u)
        self.lab[(v, u)] = g_vu
        self.lab[(u, v)] = inverse(g_vu)
        self.n = len(self.adj)

    def copy(self):
        c = Inst(0)
        c.adj = {k: list(x) for k, x in self.adj.items()}
        c.lab = dict(self.lab)
        c.n = self.n
        return c


def rand_inst(n, m, grp, rng, mode='uniform'):
    g = nx.gnm_random_graph(n, m, seed=int(rng.integers(2**31 - 1)))
    I = Inst(n)
    for (u, v) in g.edges():
        if mode == 'uniform':
            lab = grp.rand(rng)
        else:                               # 'trans': identity or a random transposition
            if rng.random() < 0.5:
                i, j = rng.choice(grp.n, size=2, replace=False)
                p = list(range(grp.n))
                p[i], p[j] = p[j], p[i]
                lab = tuple(p)
            else:
                lab = grp.e
        I.add(u, v, lab)
    return I


def grid_inst(a, b, grp, rng):
    g = nx.grid_2d_graph(a, b)
    idx = {x: i for i, x in enumerate(g.nodes())}
    I = Inst(len(idx))
    for (u, v) in g.edges():
        I.add(idx[u], idx[v], grp.rand(rng))
    return I


def bfs(I, grp, s, t, H, no_s_return=True, absorb_t=True):
    """reference BFS on the (restricted) covering graph, permutation arithmetic only"""
    start = (s, grp.e)
    dist = {start: 0}
    fr = [start]
    for hop in range(H):
        nx_ = []
        for (u, g) in fr:
            if absorb_t and u == t:
                continue
            for v in I.adj[u]:
                if no_s_return and v == s:
                    continue
                h = compose(I.lab[(v, u)], g)
                if (v, h) not in dist:
                    dist[(v, h)] = hop + 1
                    nx_.append((v, h))
        fr = nx_
    return dist


def reach(dist):
    R = {}
    for (v, g) in dist:
        R.setdefault(v, set()).add(g)
    return R


def walk_prod(I, walk, grp):
    g = grp.e
    for u, v in zip(walk[:-1], walk[1:]):
        g = compose(I.lab[(v, u)], g)
    return g


# --------------------------------------------------------- Protocol 1B (own) -----
def protocol(I, grp, s, t, gt, H, Km, tau, rule='v11', rng=None, sync=True):
    d = grp.d
    Gt = grp.mat(gt)
    slots = {v: [] for v in I.adj}          # [matrix, perm (checking only), parent, hop]
    flat = {v: [] for v in I.adj}
    slots[s].append([np.eye(d), grp.e, None, 0])
    flat[s].append(np.eye(d).ravel())
    drops = 0

    def offer(u, ku, F_out):
        nonlocal drops
        Phi = slots[u][ku][0]
        hop = slots[u][ku][3]
        nb = list(I.adj[u])
        if rng is not None:
            rng.shuffle(nb)
        for v in nb:
            if v == s:                                   # line 5
                continue
            Q = grp.mat(I.lab[(v, u)]) @ Phi             # line 6
            if flat[v] and (np.asarray(flat[v]) @ Q.ravel()).max() / d > tau:
                continue                                 # duplicate
            if rule == 'refined' and v == t and not (np.sum(Gt * Q) / d > tau):
                continue
            if len(slots[v]) < Km:
                slots[v].append([Q, compose(I.lab[(v, u)], slots[u][ku][1]), (u, ku), hop + 1])
                flat[v].append(Q.ravel())
                F_out.append((v, len(slots[v]) - 1))
            else:
                drops += 1                               # line 13

    if sync:
        F = [(s, 0)]
        for hop in range(H):
            Fn = []
            order = list(F)
            if rng is not None:
                rng.shuffle(order)
            for (u, ku) in order:
                if u == t:                               # line 4
                    continue
                offer(u, ku, Fn)
            F = Fn
    else:                                                # random global order, hop counter kept
        pend = [(s, 0)]
        while pend:
            j = int(rng.integers(len(pend)))
            pend[j], pend[-1] = pend[-1], pend[j]
            (u, ku) = pend.pop()
            if u == t or slots[u][ku][3] >= H:
                continue
            offer(u, ku, pend)
    hits = [k for k, sl in enumerate(slots[t]) if np.sum(Gt * sl[0]) / d > tau]
    cert = dict(overflow=drops > 0, drops=drops, slots=slots, chain=None)
    if hits:
        chain, cur = [], (t, hits[0])
        while cur is not None:
            sl = slots[cur[0]][cur[1]]
            chain.append((cur[0], sl[1], sl[3]))
            cur = sl[2]
        cert['chain'] = chain[::-1]
        cert['verdict'] = 'SAT'
    elif drops == 0:
        cert['verdict'] = 'UNSAT_IN_DOMAIN'
    else:
        cert['verdict'] = 'OVERFLOW_INCOMPLETE'
    return cert


def chain_ok(I, grp, cert, s, t, gt, H):
    walk = [c[0] for c in cert['chain']]
    ok = (walk[0] == s and walk[-1] == t and s not in walk[1:] and t not in walk[:-1]
          and 1 <= len(walk) - 1 <= H and all(v in I.adj[u] for u, v in zip(walk[:-1], walk[1:]))
          and walk_prod(I, walk, grp) == gt)
    return ok, walk


def khom_all(I, grp, s, t, H):
    R = reach(bfs(I, grp, s, t, H))
    k_all = max(len(x) for x in R.values())
    k_nt = max((len(x) for v, x in R.items() if v != t), default=0)
    return k_all, k_nt, R


# ============================================================================ A ====
print("=" * 86)
print("A. correctness theorems, independent implementation, randomised frontier/neighbour order")
print("=" * 86)
fams = []
g6 = Grp(5, 6)
g8a = Grp(5, 8)
g8b = Grp(7, 8)
rngA = np.random.default_rng(2024)
fams.append(("rho(S5)<B6+ tau=0.75  G(10,14) unif H=8", g6, 0.75, lambda: rand_inst(10, 14, g6, rngA), 8,
             (1, 2, 4, 8, 24, 120), 60))
fams.append(("rho(S5)<B6+ tau=0.75  G(10,14) trans H=8", g6, 0.75, lambda: rand_inst(10, 14, g6, rngA, 'trans'), 8,
             (1, 2, 4, 8, 24, 120), 50))
fams.append(("rho(S5)<B6+ tau=0.75  grid 3x4 unif H=8", g6, 0.75, lambda: grid_inst(3, 4, g6, rngA), 8,
             (1, 4, 24, 120), 40))
fams.append(("rho8(S5)<B8+ tau=0.875 G(9,12) unif H=7", g8a, 0.875, lambda: rand_inst(9, 12, g8a, rngA), 7,
             (1, 4, 16, 120), 40))
fams.append(("rho(S7)<B8+ tau=0.875  G(8,11) unif H=6", g8b, 0.875, lambda: rand_inst(8, 11, g8b, rngA), 6,
             (1, 4, 16, 5040), 40))
tot = dict(runs=0, unsound=0, false_unsat=0, ovf_char=0, inexact=0, notshortest=0, latch_set=0,
           ref_char=0, v11_mask=0, v11_preimage=0, sat_ovf=0)
for (name, grp, tau, gen, H, Kms, ninst) in fams:
    f = dict(runs=0, unsound=0, false_unsat=0, ovf_char=0, inexact=0, notshortest=0, latch_set=0,
             ref_char=0, v11_mask=0, v11_preimage=0, sat_ovf=0)
    for it in range(ninst):
        I = gen()
        s, t = 0, I.n - 1
        dist = bfs(I, grp, s, t, H)
        R = reach(dist)
        kall = max(len(x) for x in R.values())
        knt = max(len(x) for v, x in R.items() if v != t)
        Rt = sorted(R.get(t, set()))
        gt = Rt[int(rngA.integers(len(Rt)))] if (Rt and rngA.random() < 0.6) else grp.rand(rngA)
        for Km in Kms:
            for rule in ('v11', 'refined'):
                c = protocol(I, grp, s, t, gt, H, Km, tau, rule, rng=rngA)
                f['runs'] += 1
                reachable = (t, gt) in dist
                if c['verdict'] == 'SAT':
                    ok, walk = chain_ok(I, grp, c, s, t, gt, H)
                    f['unsound'] += not ok
                    f['sat_ovf'] += c['overflow']
                if c['verdict'] == 'UNSAT_IN_DOMAIN' and reachable:
                    f['false_unsat'] += 1
                kh = kall if rule == 'v11' else knt
                f['ovf_char'] += c['overflow'] != (Km < kh)
                if not c['overflow']:
                    f['inexact'] += (c['verdict'] == 'SAT') != reachable
                    if c['verdict'] == 'SAT':
                        f['notshortest'] += len(c['chain']) - 1 != dist[(t, gt)]
                    for v, sl in c['slots'].items():
                        if rule == 'refined' and v == t:
                            want = {gt} & R.get(t, set())
                        else:
                            want = R.get(v, set())
                        got = {x[1] for x in sl}
                        hops_ok = all(dist[(v, x[1])] == x[3] for x in sl)
                        f['latch_set'] += (got != want) or (not hops_ok)
                # pre-image slot at a neighbour of t with hop <= H-1
                pre = any(x[3] <= H - 1 and compose(I.lab[(t, v)], x[1]) == gt
                          for v in I.adj[t] for x in c['slots'][v])
                if rule == 'refined':
                    f['ref_char'] += pre != (c['verdict'] == 'SAT')
                else:
                    f['v11_preimage'] += pre
                    f['v11_mask'] += pre and c['verdict'] != 'SAT'
    for k in tot:
        tot[k] += f[k]
    print(f"[{name}] runs {f['runs']}: unsound {f['unsound']}, false UNSAT {f['false_unsat']}, "
          f"overflow-characterisation violations {f['ovf_char']}, no-overflow inexact {f['inexact']}, "
          f"non-shortest {f['notshortest']}, latched-set/hop mismatches {f['latch_set']}; "
          f"refined SAT<=>pre-image violations {f['ref_char']}; v1.1 rule: pre-image latched {f['v11_preimage']}, "
          f"of which NOT SAT (t jammed) {f['v11_mask']}; SAT with overflow {f['sat_ovf']}")
print(f"TOTAL runs {tot['runs']}: unsound {tot['unsound']}, false UNSAT {tot['false_unsat']}, overflow-char "
      f"{tot['ovf_char']}, inexact {tot['inexact']}, non-shortest {tot['notshortest']}, latched-set {tot['latch_set']}, "
      f"refined-char {tot['ref_char']}; v1.1-rule masking {tot['v11_mask']}/{tot['v11_preimage']}")
print(f"elapsed {time.time() - T0:.1f} s")

# ============================================================================ B ====
print("\n" + "=" * 86)
print("B. pendant reduction for switched-off flags (rho(S5) in B6+, K_m = 120, G(8,11), H = 6)")
print("=" * 86)
rngB = np.random.default_rng(77)
mism = {'both off': 0, 's-return allowed': 0, 't-pass allowed': 0}
pmism = dict(mism)
cnt = 0
outside = 0
for it in range(80):
    I = rand_inst(8, 11, g6, rngB)
    s, t, H = 0, 7, 6
    for cfg, (nsr, abt) in (('both off', (False, False)), ('s-return allowed', (False, True)),
                            ('t-pass allowed', (True, False))):
        sem = reach(bfs(I, g6, s, t, H, no_s_return=nsr, absorb_t=abt)).get(t, set())
        J = I.copy()
        s2, t2, H2 = s, t, H
        if not nsr:
            s2 = 100
            J.add(s, s2, g6.e)          # pendant source s' (U_{s s'} = I)
            H2 += 1
        if not abt:
            t2 = 101
            J.add(t, t2, g6.e)          # pendant target t' (U_{t' t} = I)
            H2 += 1
        aug = reach(bfs(J, g6, s2, t2, H2)).get(t2, set())
        mism[cfg] += sem != aug
        # protocol on the augmented instance (flags on) for two targets
        for gt in [sorted(sem)[0] if sem else g6.e, g6.rand(rngB)]:
            c = protocol(J, g6, s2, t2, gt, H2, 120, 0.75, 'refined', rng=rngB)
            pmism[cfg] += (c['verdict'] == 'SAT') != (gt in sem)
        cnt += 1
    full = reach(bfs(I, g6, s, t, H, False, False)).get(t, set())
    dom = reach(bfs(I, g6, s, t, H)).get(t, set())
    outside += len(full - dom) > 0
print(f"configurations tested {cnt}; reach-set mismatches (semantics BFS vs augmented flags-on BFS): {mism}")
print(f"Protocol 1B (K_m=120, refined) on augmented instances vs flag-off semantics, mismatches: {pmism}")
print(f"instances whose unrestricted reach set at t strictly exceeds the in-domain one: {outside}/80")

# ============================================================================ C ====
print("\n" + "=" * 86)
print("C. degenerate query s = t (v2.0 D does not exclude it)")
print("=" * 86)
I = rand_inst(6, 8, g6, np.random.default_rng(3))
for gt, nm in ((g6.e, 'g_target = I'), ((1, 0, 2, 3, 4), 'g_target = (01)')):
    c = protocol(I, g6, 0, 0, gt, 5, 120, 0.75)
    L = None if c['chain'] is None else len(c['chain']) - 1
    print(f"  s = t = 0, {nm}: verdict {c['verdict']}, chain length {L}; in-domain walks (L >= 1, no s-return) "
          f"ending at t = s: none exist")

# ============================================================================ D ====
print("\n" + "=" * 86)
print("D. readings of the v1.1 K_hom; v1.1 Thm 4.3(3) and Prop 4.4(i)")
print("=" * 86)


def khom_v11(I, grp, s, t, H):
    R = reach(bfs(I, grp, s, t, H, no_s_return=False, absorb_t=True))
    incl = max(len(x) for x in R.values())
    excl = max(len(x) for v, x in R.items() if v != t)
    return incl, excl


# example (6b): K parallel 2-paths s-y_j-t plus a 3-path s-z-z2-t
def ex6b(K, grp, rng):
    hs = []
    while len(hs) < K + 1:
        h = grp.rand(rng)
        if h not in hs and h != grp.e:
            hs.append(h)
    I = Inst(K + 4)
    for j in range(K):
        I.add(0, 2 + j, hs[j])
        I.add(2 + j, 1, grp.e)
    I.add(0, K + 2, hs[K])
    I.add(K + 2, K + 3, grp.e)
    I.add(K + 3, 1, grp.e)
    return I, hs


rngD = np.random.default_rng(5)
I6b, hs = ex6b(4, g6, rngD)
kD, kDp, _ = khom_all(I6b, g6, 0, 1, 5)
inc, exc = khom_v11(I6b, g6, 0, 1, 5)
c = protocol(I6b, g6, 0, 1, hs[4], 5, exc, 0.75, 'v11')
print(f"example (6b), K=4: K_hom(D)={kD}, K'_hom(D)={kDp}; v1.1 K_hom with t included={inc}, with t excluded={exc}")
print(f"  v1.1 rule with K_m = (t-excluded v1.1 K_hom) = {exc}: verdict {c['verdict']}, overflow {c['overflow']} "
      f"-> v1.1 Thm 4.3(3) ('K_m >= K_hom => no overflow, exact') fails under the t-excluded reading")
cnt = dict(inst=0, le_incl=0, gt_excl=0, v11_ovf_at_excl=0, p44_runs=0, p44_sat=0, p44_unsat=0,
           p44_sat_ovf=0, p44_gap=0)
for it in range(120):
    I = rand_inst(10, 14, g6, rngD)
    s, t, H = 0, 9, 8
    kD, kDp, R = khom_all(I, g6, s, t, H)
    inc, exc = khom_v11(I, g6, s, t, H)
    cnt['inst'] += 1
    cnt['le_incl'] += kD <= inc
    if kD > exc:
        cnt['gt_excl'] += 1
        c = protocol(I, g6, s, t, g6.rand(rngD), H, exc, 0.75, 'v11', rng=rngD)
        cnt['v11_ovf_at_excl'] += c['overflow']
    Rt = sorted(R.get(t, set()))
    for Km in (1, 2, 4, 8, 24):
        if Km >= inc:
            continue
        gt = Rt[int(rngD.integers(len(Rt)))] if (Rt and rngD.random() < 0.6) else g6.rand(rngD)
        c = protocol(I, g6, s, t, gt, H, Km, 0.75, 'v11', rng=rngD)
        cnt['p44_runs'] += 1
        if c['verdict'] == 'SAT':
            cnt['p44_sat'] += 1
            cnt['p44_sat_ovf'] += c['overflow']
        if c['verdict'] == 'UNSAT_IN_DOMAIN':
            cnt['p44_unsat'] += 1
        cnt['p44_gap'] += (not c['overflow'])
print(f"random G(10,14), H=8: K_hom(D) <= v1.1 K_hom (t included) in {cnt['le_incl']}/{cnt['inst']}; "
      f"K_hom(D) > v1.1 K_hom (t excluded) in {cnt['gt_excl']}/{cnt['inst']}, and the v1.1 rule with "
      f"K_m = t-excluded value overflows in {cnt['v11_ovf_at_excl']}/{cnt['gt_excl']} of them")
print(f"v1.1 Prop 4.4(i) 'certifies ABSTAIN/OVERFLOW whenever K_hom > K_m' (K_hom = v1.1, t included): "
      f"{cnt['p44_runs']} runs with K_m < K_hom; output SAT in {cnt['p44_sat']} (overflow flag set in "
      f"{cnt['p44_sat_ovf']} of them), UNSAT_IN_DOMAIN in {cnt['p44_unsat']}; no overflow at all in {cnt['p44_gap']}")

# ============================================================================ E ====
print("\n" + "=" * 86)
print("E. pigeonhole per instance, T = 1 (rho(S5) in B6+, G(8,11), H = 6, all targets in R_D(t))")
print("=" * 86)
rngE = np.random.default_rng(9)
E = dict(runs=0, complete=0, complete_below_khom=0, complete_below_khom_prime=0, nec_viol=0, v11_nec_viol=0)
for it in range(60):
    I = rand_inst(8, 11, g6, rngE)
    s, t, H = 0, 7, 6
    kD, kDp, R = khom_all(I, g6, s, t, H)
    Rt = sorted(R.get(t, set()))
    if not Rt:
        continue
    for Km in (1, 2, 4, 8):
        for rule in ('v11', 'refined'):
            complete = all(protocol(I, g6, s, t, gt, H, Km, 0.75, rule)['verdict'] == 'SAT' for gt in Rt)
            E['runs'] += 1
            if complete:
                E['complete'] += 1
                E['complete_below_khom'] += Km < kD
                E['complete_below_khom_prime'] += Km < kDp
                if rule == 'refined':
                    E['nec_viol'] += len(Rt) > Km * len(I.adj[t])
                else:
                    E['v11_nec_viol'] += len(Rt) > Km
print(f"(instance, K_m, rule) runs {E['runs']}; complete (every target of R_D(t) answered SAT) {E['complete']}; "
      f"complete although K_m < K_hom(D): {E['complete_below_khom']}; although K_m < K'_hom(D): "
      f"{E['complete_below_khom_prime']}")
print(f"violations of the per-instance necessary condition |R_D(t)| <= K_m deg(t) (refined): {E['nec_viol']}; "
      f"of |R_D(t)| <= K_m (v1.1 rule): {E['v11_nec_viol']}")
I6b, hs = ex6b(4, g6, np.random.default_rng(5))
kD, kDp, R = khom_all(I6b, g6, 0, 1, 5)
res = [protocol(I6b, g6, 0, 1, gt, 5, 1, 0.75, 'refined')['verdict'] for gt in sorted(R[1])]
print(f"example (6b): K_hom(D) = {kD}, |R_D(t)| = {len(R[1])}, deg(t) = {len(I6b.adj[1])}; refined rule with "
      f"K_m = T = 1 answers {res.count('SAT')}/{len(res)} targets SAT (complete, no overflow)")

# ============================================================================ F ====
print("\n" + "=" * 86)
print("F. hop-asynchronous processing (random global order; hop counters kept for the H bound)")
print("=" * 86)
rngF = np.random.default_rng(31)
F_ = dict(runs=0, false_unsat=0, nonshort=0, sat=0, sync_false_unsat=0)
for it in range(80):
    I = rand_inst(10, 14, g6, rngF)
    s, t, H = 0, 9, 7
    dist = bfs(I, g6, s, t, H)
    Rt = sorted(reach(dist).get(t, set()))
    for gt in Rt[:4]:
        for rep in range(3):
            c = protocol(I, g6, s, t, gt, H, 120, 0.75, 'refined', rng=rngF, sync=False)
            F_['runs'] += 1
            F_['false_unsat'] += c['verdict'] == 'UNSAT_IN_DOMAIN'
            if c['verdict'] == 'SAT':
                F_['sat'] += 1
                F_['nonshort'] += len(c['chain']) - 1 > dist[(t, gt)]
            cs = protocol(I, g6, s, t, gt, H, 120, 0.75, 'refined', rng=rngF, sync=True)
            F_['sync_false_unsat'] += cs['verdict'] != 'SAT'
print(f"reachable targets, K_m = 120 (no overflow possible): runs {F_['runs']}; async false UNSAT_IN_DOMAIN "
      f"{F_['false_unsat']}; async SAT {F_['sat']} of which non-shortest {F_['nonshort']}; "
      f"synchronous (hop-by-hop) failures {F_['sync_false_unsat']}")

# ============================================================================ G ====
print("\n" + "=" * 86)
print("G. IF4: explicit UNSAT flip inside Rel")
print("=" * 86)
rngG = np.random.default_rng(12)
for it in range(200):
    I = rand_inst(8, 10, g6, rngG)
    s, t, H = 0, 7, 6
    if t in I.adj[s]:
        continue
    dist = bfs(I, g6, s, t, H)
    Rt = reach(dist).get(t, set())
    gt = next((g for g in itertools.permutations(range(5)) if g not in Rt), None)
    if gt is None:
        continue
    c = protocol(I, g6, s, t, gt, H, 120, 0.75)
    if c['verdict'] != 'UNSAT_IN_DOMAIN':
        continue
    X = {v for (v, g), dd in dist.items() if dd <= H - 1}
    J = I.copy()
    J.add(s, t, gt)                                    # U_ts = g_target
    in_rel = (s in X and s != t and t != s)
    live = (t, gt) in bfs(J, g6, s, t, H)
    print(f"  instance {it}: snapshot UNSAT_IN_DOMAIN (no overflow); add edge {{s,t}} with U_ts = g_target -> "
          f"live in-domain SAT: {live}; edge in Rel (s in X, t != s): {in_rel}; rule verdict: "
          f"{'UNSAT_STALE' if in_rel else 'UNSAT_LIVE_UPGRADED'}")
    break

# ============================================================================ H ====
print("\n" + "=" * 86)
print("H. R1 base-edge gate readout (v1.1 line 20) on non-simple chains")
print("=" * 86)


def r1_readout(I, grp, walk, s, t):
    d = grp.d
    E_open = {frozenset(e) for e in zip(walk[:-1], walk[1:])}
    edges = []
    for e in E_open:
        a, b = tuple(e)
        edges.append((a, b, grp.mat(I.lab[(b, a)])))
    nodes = sorted(set(walk))
    free = [x for x in nodes if x not in (s, t)]
    idx = {x: i for i, x in enumerate(free)}
    nf = len(free)
    A = np.zeros((d * nf, d * nf))
    B = np.zeros((d * nf, d))
    for (u, v, Uvu) in edges:
        for (x, y, Uxy) in ((v, u, Uvu), (u, v, Uvu.T)):
            if x in idx:
                i = idx[x]
                A[d * i:d * i + d, d * i:d * i + d] += np.eye(d)
                if y in idx:
                    j = idx[y]
                    A[d * i:d * i + d, d * j:d * j + d] -= Uxy
                elif y == s:
                    B[d * i:d * i + d] += Uxy
    Phi = {s: np.eye(d), t: np.zeros((d, d))}
    if nf:
        X = np.linalg.solve(A, B)
        for x in free:
            Phi[x] = X[d * idx[x]:d * idx[x] + d]
    flux = np.zeros((d, d))
    for (u, v, Uvu) in edges:
        if v == t and u != t:
            flux += Uvu @ Phi[u]
        elif u == t and v != t:
            flux += Uvu.T @ Phi[v]
    U_, S_, Vt_ = np.linalg.svd(flux)
    return U_ @ Vt_, S_


rngH = np.random.default_rng(44)
lol = dict(n=0, eq_target=0, eq_short=0, invol=0, invol_short=0, sym=0)
for it in range(300):
    m = int(rngH.integers(1, 4))          # path s -> a
    k = int(rngH.integers(3, 7))          # loop length
    q = int(rngH.integers(1, 4))          # path a -> t
    I = Inst(0)
    path_s = list(range(m + 1))           # 0 = s, ..., m = a
    for i in range(m):
        I.add(path_s[i], path_s[i + 1], g6.rand(rngH))
    a = m
    loop = [a] + list(range(m + 1, m + k)) + [a]
    for i in range(k):
        I.add(loop[i], loop[i + 1], g6.rand(rngH))
    nxt = m + k
    path_t = [a] + list(range(nxt, nxt + q))
    for i in range(q):
        I.add(path_t[i], path_t[i + 1], g6.rand(rngH))
    s, t = 0, path_t[-1]
    hol = walk_prod(I, loop, g6)          # holonomy at a
    if hol == g6.e:
        continue
    walk = path_s + loop[1:] + path_t[1:]
    gt = walk_prod(I, walk, g6)
    short = path_s + path_t[1:]
    gs = walk_prod(I, short, g6)
    P, S_ = r1_readout(I, g6, walk, s, t)
    lol['n'] += 1
    lol['eq_target'] += np.allclose(P, g6.mat(gt), atol=1e-8)
    lol['eq_short'] += np.allclose(P, g6.mat(gs), atol=1e-8)
    if compose(hol, hol) == g6.e:
        lol['invol'] += 1
        lol['invol_short'] += np.allclose(P, g6.mat(gs), atol=1e-8)
    # symmetric middle factor: X = U_{t<-a}^T flux U_{a<-s}^T should be symmetric (polar of it is symmetric)
    Pa = g6.mat(walk_prod(I, path_t, g6)).T @ P @ g6.mat(walk_prod(I, path_s, g6)).T
    lol['sym'] += np.allclose(Pa, Pa.T, atol=1e-8)
print(f"single-loop lollipops (loop holonomy != I): {lol['n']}; R1 polar readout == g_target: {lol['eq_target']}; "
      f"== shortcut product: {lol['eq_short']}; involutive holonomy {lol['invol']} (shortcut read out in "
      f"{lol['invol_short']}); middle polar factor symmetric in {lol['sym']}/{lol['n']}")
nons = dict(n=0, polar_eq=0, simple=0, simple_ok=0)
for it in range(260):
    I = rand_inst(10, 14, g6, rngH)
    s, t, H = 0, 9, 9
    R = reach(bfs(I, g6, s, t, H))
    Rt = sorted(R.get(t, set()))
    if not Rt:
        continue
    gt = Rt[int(rngH.integers(len(Rt)))]
    c = protocol(I, g6, s, t, gt, H, 120, 0.75, rng=rngH)
    walk = [x[0] for x in c['chain']]
    P, S_ = r1_readout(I, g6, walk, s, t)
    if len(set(walk)) == len(walk):
        nons['simple'] += 1
        nons['simple_ok'] += np.allclose(P, g6.mat(gt), atol=1e-8) and S_.min() / S_.max() > 1 - 1e-9
    else:
        nons['n'] += 1
        nons['polar_eq'] += np.allclose(P, g6.mat(gt), atol=1e-8)
print(f"random G(10,14), H=9, K_m=120: simple chains {nons['simple']} (R1 exact {nons['simple_ok']}); non-simple "
      f"chains {nons['n']}, polar factor alone equal to g_target in {nons['polar_eq']}")
print(f"\nelapsed {time.time() - T0:.1f} s")
