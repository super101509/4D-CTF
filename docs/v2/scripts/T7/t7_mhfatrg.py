"""Chapter 7, part 1 (B09): well-typed MH-FatRG head forests.

Checks
  A. typed flat (pure-gauge) bundles admit zero-strain configurations
     (E_s^par + E_RG^perp + head-resolved E_YM = 0, with Psi_R on mem), gauge invariance;
  B. Higgs rule: literal 'lambda>0 on every slot-0 head' vs 'lambda>0 only on pure-scaling heads';
  C. null-space dimension of the linearised strain operator (flat modes), dyadic vs non-dyadic,
     balanced +-1 signs vs zero-mean signs;
  D. state / connection-storage / mid-plane cut / degree counts for typings T1, T2, T3,
     and V_Omega < 4N/3 for non-dyadic grids;
  E. bisection: brute-force check of the elementary grid isoperimetric lemma, exact
     min-bisection for L=4, Kernighan-Lin upper bounds for L=8,16,32 vs the proven lower bound.
Run:  OMP_NUM_THREADS=1 python3 -I t7_mhfatrg.py
"""
import os
import sys
import itertools
import math
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
from t7lib import rand_so, psi_sat  # noqa: E402

SECTORS = ("sig", "mem", "comp")


# ----------------------------------------------------------------------------- geometry
def levels(X0, Y0):
    out = []
    z = 0
    while True:
        X = -(-X0 // 2 ** z)
        Y = -(-Y0 // 2 ** z)
        out.append((X, Y))
        if X == 1 and Y == 1:
            break
        z += 1
    return out


# ----------------------------------------------------------------------------- head forest
def build_forest(typing, K0, nlev):
    """forest[s][z] = list of heads; head = dict(src, sg, up, hor, active, string)
    src  : index of the source head in the child level (-1 at z=0)
    sg   : slot of the parent head (0 scaling, 1 wavelet; -1 at z=0)
    up   : head links to the next level (False for mem wavelet heads under scheme 5A)
    hor  : head has horizontal links (False for mem wavelet heads under 5A)
    active: the vertical link to its source has nonzero weight (False = orphan, T1 only)
    string: slot string from the base (tuple), used for the Higgs rule
    T1 = literal v2.0 (all sectors two-slot and doubling, 5A on mem, orphans allocated)
    T2 = recommended (as T1 but the parent only allocates heads for up-linked child heads)
    T3 = as T2 but sig keeps a single scaling chain (no sig wavelet slot)."""
    F = {}
    for s in SECTORS:
        F[s] = [[dict(src=-1, sg=-1, up=True, hor=True, active=True, string=())
                 for _ in range(K0[s])]]
        for z in range(1, nlev):
            new = []
            for h, ch in enumerate(F[s][z - 1]):
                if typing in ("T2", "T3") and not ch["up"]:
                    continue
                slots = (0,) if (typing == "T3" and s == "sig") else (0, 1)
                for sg in slots:
                    wav_mem = (s == "mem" and sg == 1)
                    new.append(dict(src=h, sg=sg, up=not wav_mem, hor=not wav_mem,
                                    active=ch["up"] if typing == "T1" else True,
                                    string=ch["string"] + (sg,)))
            F[s].append(new)
    return F


def eps_weights(children, mode):
    """Haar signs for the children list [(alpha,beta),...]."""
    e = np.array([(-1.0) ** (a + b) for (a, b) in children])
    if mode == "zm":
        e = e - e.mean()
    return e


# ----------------------------------------------------------------------------- energies
class Model:
    def __init__(self, X0, Y0, typing, K0, dims, rng, R0=2.0, c2=1.0, w=1.0, wperp=1.0,
                 eps_mode="pm"):
        self.lev = levels(X0, Y0)
        self.nlev = len(self.lev)
        self.F = build_forest(typing, K0, self.nlev)
        self.dims = dims
        self.R0, self.c2, self.w, self.wperp = R0, c2, w, wperp
        self.eps_mode = eps_mode
        self.rng = rng

    def children(self, X, Y, z):
        Xc, Yc = self.lev[z]
        out = []
        for a in (0, 1):
            for b in (0, 1):
                x, y = 2 * X + a, 2 * Y + b
                if x < Xc and y < Yc:
                    out.append(((a, b), (x, y)))
        return out

    def psi(self, s, z, v):
        return psi_sat(v, self.R0 * 2.0 ** (-z)) if s == "mem" else v

    # ---- random gauge per (sector, level, vertex, head)
    def random_gauge(self):
        g = {}
        for s in SECTORS:
            d = self.dims[s]
            for z, (X, Y) in enumerate(self.lev):
                for a in range(len(self.F[s][z])):
                    for x in range(X):
                        for y in range(Y):
                            g[(s, z, x, y, a)] = rand_so(d, self.rng)
        return g

    def pure_gauge_links(self, g):
        Uh, Uv = {}, {}
        for s in SECTORS:
            for z, (X, Y) in enumerate(self.lev):
                for a, hd in enumerate(self.F[s][z]):
                    if hd["hor"]:
                        for x in range(X):
                            for y in range(Y):
                                for (dx, dy) in ((1, 0), (0, 1)):
                                    if x + dx < X and y + dy < Y:
                                        Uh[(s, z, (x, y), (x + dx, y + dy), a)] = (
                                            g[(s, z, x, y, a)] @ g[(s, z, x + dx, y + dy, a)].T)
                    if z >= 1 and hd["active"]:
                        h = hd["src"]
                        for x in range(X):
                            for y in range(Y):
                                for (_, (cx, cy)) in self.children(x, y, z - 1):
                                    Uv[(s, z, (x, y), (cx, cy), a)] = (
                                        g[(s, z, x, y, a)] @ g[(s, z - 1, cx, cy, h)].T)
        return Uh, Uv

    def random_links(self):
        Uh, Uv = self.pure_gauge_links(self.random_gauge())
        for k in Uh:
            Uh[k] = rand_so(Uh[k].shape[0], self.rng)
        for k in Uv:
            Uv[k] = rand_so(Uv[k].shape[0], self.rng)
        return Uh, Uv

    def flat_config(self, g, xbar=None):
        """phi = g x with x = xbar on pure-scaling-chain heads, 0 on detail/orphan heads."""
        xs = {}
        for s in SECTORS:
            d = self.dims[s]
            for z in range(self.nlev):
                for a, hd in enumerate(self.F[s][z]):
                    if z == 0:
                        v = self.rng.standard_normal(d) if xbar is None else xbar[(s, a)]
                        xs[(s, z, a)] = v / np.linalg.norm(v)
                    elif hd["sg"] == 0 and hd["active"]:
                        xs[(s, z, a)] = xs[(s, z - 1, hd["src"])]
                    else:
                        xs[(s, z, a)] = np.zeros(d)
        phi = {}
        for s in SECTORS:
            for z, (X, Y) in enumerate(self.lev):
                for a in range(len(self.F[s][z])):
                    for x in range(X):
                        for y in range(Y):
                            phi[(s, z, x, y, a)] = g[(s, z, x, y, a)] @ xs[(s, z, a)]
        return phi

    def strain(self, phi, Uh, Uv):
        c2, w, wp = self.c2, self.w, self.wperp
        Eh = 0.0
        for (s, z, i, j, a), U in Uh.items():
            r = self.psi(s, z, phi[(s, z) + i + (a,)]) - U @ self.psi(s, z, phi[(s, z) + j + (a,)])
            Eh += 0.5 * c2 * w * (r @ r)
        Ev = 0.0
        for s in SECTORS:
            for z in range(1, self.nlev):
                X, Y = self.lev[z]
                for a, hd in enumerate(self.F[s][z]):
                    if not hd["active"]:
                        continue
                    h = hd["src"]
                    for x in range(X):
                        for y in range(Y):
                            ch = self.children(x, y, z - 1)
                            P = phi[(s, z, x, y, a)]
                            if hd["sg"] == 0:
                                for (_, c) in ch:
                                    r = (self.psi(s, z - 1, P)
                                         - Uv[(s, z, (x, y), c, a)] @ self.psi(s, z - 1, phi[(s, z - 1) + c + (h,)]))
                                    Ev += 0.5 * c2 * (wp / 4) * (r @ r)
                            else:
                                eps = eps_weights([ab for (ab, _) in ch], self.eps_mode)
                                acc = np.zeros_like(P)
                                for e, (_, c) in zip(eps, ch):
                                    acc += e * (Uv[(s, z, (x, y), c, a)] @ self.psi(s, z - 1, phi[(s, z - 1) + c + (h,)]))
                                r = P - 0.25 * acc
                                Ev += 0.5 * c2 * wp * (r @ r)
        return Eh, Ev

    def ym_comp(self, Uh, Uv, beta=1.0):
        """Head-resolved Wilson energy on comp: squares, intra-block triangles, trapezoids."""
        s = "comp"
        d = self.dims[s]
        E = 0.0
        nplaq = 0

        def Uhor(z, i, j, a):
            if (s, z, i, j, a) in Uh:
                return Uh[(s, z, i, j, a)]
            return Uh[(s, z, j, i, a)].T

        for z, (X, Y) in enumerate(self.lev):
            for a, hd in enumerate(self.F[s][z]):
                if hd["hor"]:
                    for x in range(X - 1):
                        for y in range(Y - 1):
                            v0, v1, v2, v3 = (x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)
                            H = Uhor(z, v0, v3, a) @ Uhor(z, v3, v2, a) @ Uhor(z, v2, v1, a) @ Uhor(z, v1, v0, a)
                            E += beta * (d - np.trace(H))
                            nplaq += 1
                if z == 0 or not hd["active"]:
                    continue
                h = hd["src"]
                for x in range(X):
                    for y in range(Y):
                        ch = dict(self.children(x, y, z - 1))
                        # triangles P -> c1 -> c2 -> P, c1,c2 horizontally adjacent children
                        for (ab1, ab2) in (((0, 0), (1, 0)), ((0, 1), (1, 1)), ((0, 0), (0, 1)), ((1, 0), (1, 1))):
                            if ab1 in ch and ab2 in ch:
                                c1, c2 = ch[ab1], ch[ab2]
                                H = Uv[(s, z, (x, y), c2, a)] @ Uhor(z - 1, c2, c1, h) @ Uv[(s, z, (x, y), c1, a)].T
                                E += beta * (d - np.trace(H))
                                nplaq += 1
                        # trapezoids with the right neighbour P' = (x+1,y) and upper neighbour (x,y+1)
                        for (dx, dy) in ((1, 0), (0, 1)):
                            if x + dx >= X or y + dy >= Y:
                                continue
                            chp = dict(self.children(x + dx, y + dy, z - 1))
                            pairs = ([((1, b), (0, b)) for b in (0, 1)] if dx == 1
                                     else [((a2, 1), (a2, 0)) for a2 in (0, 1)])
                            for (abc, abcp) in pairs:
                                if abc in ch and abcp in chp:
                                    c, cp = ch[abc], chp[abcp]
                                    Pp = (x + dx, y + dy)
                                    H = (Uhor(z, (x, y), Pp, a) @ Uv[(s, z, Pp, cp, a)]
                                         @ Uhor(z - 1, cp, c, h) @ Uv[(s, z, (x, y), c, a)].T)
                                    E += beta * (d - np.trace(H))
                                    nplaq += 1
        return E, nplaq

    def higgs(self, phi, rule, lam=1.0):
        E = 0.0
        for (s, z, x, y, a), v in phi.items():
            if s == "sig":
                continue  # lambda_sig = 0 in v2.0
            hd = self.F[s][z][a]
            if rule == "literal":       # lambda>0 on base heads and every slot-0 head
                on = (z == 0) or hd["sg"] == 0
            else:                       # 'chain': lambda>0 only on all-zero slot strings
                on = all(t == 0 for t in hd["string"])
            if on:
                E += 0.25 * lam * (v @ v - 1.0) ** 2
        return E

    def gauge_transform(self, phi, Uh, Uv, g):
        phi2 = {k: g[k] @ v for k, v in phi.items()}
        Uh2 = {(s, z, i, j, a): g[(s, z) + i + (a,)] @ U @ g[(s, z) + j + (a,)].T
               for (s, z, i, j, a), U in Uh.items()}
        Uv2 = {}
        for (s, z, P, c, a), U in Uv.items():
            h = self.F[s][z][a]["src"]
            Uv2[(s, z, P, c, a)] = g[(s, z) + P + (a,)] @ U @ g[(s, z - 1) + c + (h,)].T
        return phi2, Uh2, Uv2

    # ---- linearised strain residual matrix (Psi linearised at 0, all weights 1)
    def residual_matrix(self, Uh, Uv):
        off = {}
        n = 0
        for s in SECTORS:
            d = self.dims[s]
            for z, (X, Y) in enumerate(self.lev):
                for a in range(len(self.F[s][z])):
                    for x in range(X):
                        for y in range(Y):
                            off[(s, z, x, y, a)] = n
                            n += d
        rows = []
        for (s, z, i, j, a), U in Uh.items():
            d = self.dims[s]
            B = np.zeros((d, n))
            oi, oj = off[(s, z) + i + (a,)], off[(s, z) + j + (a,)]
            B[:, oi:oi + d] += np.eye(d)
            B[:, oj:oj + d] -= U
            rows.append(B)
        for s in SECTORS:
            d = self.dims[s]
            for z in range(1, self.nlev):
                X, Y = self.lev[z]
                for a, hd in enumerate(self.F[s][z]):
                    if not hd["active"]:
                        continue
                    h = hd["src"]
                    for x in range(X):
                        for y in range(Y):
                            ch = self.children(x, y, z - 1)
                            oP = off[(s, z, x, y, a)]
                            if hd["sg"] == 0:
                                for (_, c) in ch:
                                    B = np.zeros((d, n))
                                    oc = off[(s, z - 1) + c + (h,)]
                                    B[:, oP:oP + d] += np.eye(d)
                                    B[:, oc:oc + d] -= Uv[(s, z, (x, y), c, a)]
                                    rows.append(B)
                            else:
                                eps = eps_weights([ab for (ab, _) in ch], self.eps_mode)
                                B = np.zeros((d, n))
                                B[:, oP:oP + d] += np.eye(d)
                                for e, (_, c) in zip(eps, ch):
                                    oc = off[(s, z - 1) + c + (h,)]
                                    B[:, oc:oc + d] -= 0.25 * e * Uv[(s, z, (x, y), c, a)]
                                rows.append(B)
        return np.vstack(rows), n


# ----------------------------------------------------------------------------- counts
def counts(X0, Y0, typing, K0, dims):
    lev = levels(X0, Y0)
    F = build_forest(typing, K0, len(lev))
    N = X0 * Y0
    d0 = sum(K0[s] * dims[s] for s in SECTORS)
    st_act = st_all = 0
    sto = sto_all = 0
    cut = 0
    hdeg = 0
    for z, (X, Y) in enumerate(lev):
        nz = X * Y
        ez = X * (Y - 1) + Y * (X - 1)
        for s in SECTORS:
            d = dims[s]
            heads = F[s][z]
            st_all += nz * len(heads) * d
            # an orphan (T1) is allocated state that no flat mode can reach from below
            st_act += nz * sum(1 for hd in heads if hd["active"]) * d
            nh = sum(1 for hd in heads if hd["hor"])
            sto += ez * nh * d * d
            sto_all += ez * nh * d * d
            if z + 1 < len(lev):
                par = F[s][z + 1]
                nv_act = sum(1 for hd in par if hd["active"])
                sto += nz * nv_act * d * d
                sto_all += nz * len(par) * d * d
            if X0 % 2 == 0:
                # mid-plane x = X0/2: vertex (x,.,z) covers base columns [x 2^z, (x+1) 2^z)
                side = [0 if (x + 1) * 2 ** z <= X0 // 2 else (1 if x * 2 ** z >= X0 // 2 else 0)
                        for x in range(X)]
                for x in range(X - 1):
                    if side[x] != side[x + 1]:
                        cut += Y * nh * d                      # crossing horizontal edges
                if z + 1 < len(lev):
                    Xp = lev[z + 1][0]
                    sidep = [0 if (x + 1) * 2 ** (z + 1) <= X0 // 2 else (1 if x * 2 ** (z + 1) >= X0 // 2 else 0)
                             for x in range(Xp)]
                    nv_act = sum(1 for hd in F[s][z + 1] if hd["active"])
                    for x in range(X):
                        if side[x] != sidep[x // 2]:
                            cut += Y * nv_act * d              # crossing vertical edges (apex)
            for a, hd in enumerate(heads):
                deg = (4 if hd["hor"] else 0) + (4 if (z >= 1 and hd["active"]) else 0)
                if z + 1 < len(lev):
                    deg += sum(1 for p in F[s][z + 1] if p["src"] == a and p["active"])
                hdeg = max(hdeg, deg)
    e0 = X0 * (Y0 - 1) + Y0 * (X0 - 1)
    base_sto = e0 * sum(K0[s] * dims[s] ** 2 for s in SECTORS)
    V = sum(X * Y for (X, Y) in lev)
    return dict(V=V, N=N, state_ratio=st_all / (N * d0), state_ratio_active=st_act / (N * d0),
                sto_ratio=sto / base_sto, sto_ratio_alloc=sto_all / base_sto,
                cut=cut, d0=d0, hdeg=hdeg, apex_width=sum(len(F[s][-1]) * dims[s] for s in SECTORS))


def vertex_degree_max(X0, Y0):
    lev = levels(X0, Y0)
    best = 0
    for z, (X, Y) in enumerate(lev):
        for x in range(X):
            for y in range(Y):
                deg = sum(1 for (dx, dy) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                          if 0 <= x + dx < X and 0 <= y + dy < Y)
                deg += 1 if z + 1 < len(lev) else 0
                if z >= 1:
                    Xc, Yc = lev[z - 1]
                    deg += sum(1 for a in (0, 1) for b in (0, 1) if 2 * x + a < Xc and 2 * y + b < Yc)
                best = max(best, deg)
    return best


# ----------------------------------------------------------------------------- bisection
def grid_boundary(k, mask):
    cnt = 0
    for x in range(k):
        for y in range(k):
            b = (mask >> (x * k + y)) & 1
            if x + 1 < k and b != ((mask >> ((x + 1) * k + y)) & 1):
                cnt += 1
            if y + 1 < k and b != ((mask >> (x * k + y + 1)) & 1):
                cnt += 1
    return cnt


def pyramid_graph(p):
    """T-A capacities with d0=1: horizontal 2^z, vertical (child at z) 2*2^z."""
    import networkx as nx
    G = nx.Graph()
    L = 2 ** p
    for z in range(p + 1):
        Lz = L >> z
        for x in range(Lz):
            for y in range(Lz):
                G.add_node((z, x, y))
                if x + 1 < Lz:
                    G.add_edge((z, x, y), (z, x + 1, y), weight=2.0 ** z)
                if y + 1 < Lz:
                    G.add_edge((z, x, y), (z, x, y + 1), weight=2.0 ** z)
                if z < p:
                    G.add_edge((z, x, y), (z + 1, x // 2, y // 2), weight=2.0 * 2.0 ** z)
    return G


def cut_value(G, S):
    return sum(d["weight"] for u, v, d in G.edges(data=True) if (u in S) != (v in S))


def main():
    rng = np.random.default_rng(20261208)
    print("=" * 78)
    print("A. typed flat bundles: zero-strain configurations and gauge invariance")
    K0 = {"sig": 1, "mem": 1, "comp": 1}
    dims = {"sig": 3, "mem": 4, "comp": 3}
    for typing in ("T1", "T2", "T3"):
        for (X0, Y0) in ((4, 4), (8, 8)):
            M = Model(X0, Y0, typing, K0, dims, rng)
            g = M.random_gauge()
            Uh, Uv = M.pure_gauge_links(g)
            phi = M.flat_config(g)
            Eh, Ev = M.strain(phi, Uh, Uv)
            Eym, npl = M.ym_comp(Uh, Uv)
            Uh_r, Uv_r = M.random_links()
            Eh_r, Ev_r = M.strain(phi, Uh_r, Uv_r)
            Eym_r, _ = M.ym_comp(Uh_r, Uv_r)
            g2 = M.random_gauge()
            phi2, Uh2, Uv2 = M.gauge_transform(phi, Uh_r, Uv_r, g2)
            Eh2, Ev2 = M.strain(phi2, Uh2, Uv2)
            Eym2, _ = M.ym_comp(Uh2, Uv2)
            print(f"  {typing} {X0}x{Y0}: flat E_par={Eh:.2e} E_perp={Ev:.2e} E_YM={abs(Eym):.2e} "
                  f"({npl} comp plaquettes) | random links: E_par+E_perp={Eh_r + Ev_r:.3f} E_YM={Eym_r:.3f} "
                  f"| gauge-invariance |dE|={abs(Eh2 + Ev2 - Eh_r - Ev_r) + abs(Eym2 - Eym_r):.2e}")
    print("  incomplete blocks (6x6, 5x7), T2:")
    for (X0, Y0) in ((6, 6), (5, 7)):
        for mode in ("pm", "zm"):
            M = Model(X0, Y0, "T2", K0, dims, rng, eps_mode=mode)
            g = M.random_gauge()
            Uh, Uv = M.pure_gauge_links(g)
            phi = M.flat_config(g)
            Eh, Ev = M.strain(phi, Uh, Uv)
            print(f"    {X0}x{Y0} signs={mode}: flat E_par={Eh:.2e} E_perp={Ev:.3e}")

    print("=" * 78)
    print("B. Higgs rule on the flat configuration (lambda=1, unit base vectors)")
    for typing in ("T1", "T2", "T3"):
        M = Model(8, 8, typing, K0, dims, rng)
        g = M.random_gauge()
        phi = M.flat_config(g)
        print(f"  {typing}: E_Higgs literal(slot-0 heads)={M.higgs(phi, 'literal'):.4f}  "
              f"chain-only={M.higgs(phi, 'chain'):.2e}")

    print("=" * 78)
    print("C. null space of the linearised strain operator (Psi linearised at 0)")
    K0s = {"sig": 1, "mem": 1, "comp": 1}
    dimss = {"sig": 2, "mem": 2, "comp": 2}
    for typing in ("T1", "T2", "T3"):
        for (X0, Y0, mode) in ((4, 4, "pm"), (8, 8, "pm"), (6, 6, "pm"), (6, 6, "zm"), (12, 12, "pm"), (12, 12, "zm")):
            if typing != "T2" and (X0, Y0) not in ((4, 4), (8, 8)):
                continue
            M = Model(X0, Y0, typing, K0s, dimss, rng, eps_mode=mode)
            g = M.random_gauge()
            Uh, Uv = M.pure_gauge_links(g)
            D, n = M.residual_matrix(Uh, Uv)
            sv = np.linalg.svd(D, compute_uv=False)
            sv_full = np.concatenate([sv, np.zeros(max(0, n - len(sv)))])
            null = int(np.sum(sv_full < 1e-9 * sv_full.max()))
            small = np.sort(sv_full)[:null + 2]
            print(f"  {typing} {X0}x{Y0} signs={mode}: n={n} null dim={null} (expected d0={sum(dimss.values())}); "
                  f"smallest sv: {', '.join(f'{v:.1e}' for v in small[-3:])}")

    print("=" * 78)
    print("D. counts (open boundary).  dims: sig=8, mem=8, comp=8; K0=(1,2,2) -> d0=40")
    K0c = {"sig": 1, "mem": 2, "comp": 2}
    dimsc = {"sig": 8, "mem": 8, "comp": 8}
    d0 = 40
    for typing in ("T1", "T2", "T3"):
        print(f"  typing {typing}:")
        print("     p      L   state/Nd0  (active)  stor/base (alloc)   cut/(p L d0)  cut/(p L D_dbl)  head-deg  apex width")
        for p in (2, 4, 6, 8, 10, 12):
            L = 2 ** p
            c = counts(L, L, typing, K0c, dimsc)
            D = {"T1": 40, "T2": 24, "T3": 16}[typing]
            Dm = 16
            pred = (p + 2) * L * D + (2 * L + 2) * Dm  # closed form, valid for T2
            print(f"    {p:2d} {L:6d}   {c['state_ratio']:.4f}   ({c['state_ratio_active']:.4f})   "
                  f"{c['sto_ratio']:.4f} ({c['sto_ratio_alloc']:.4f})    {c['cut'] / (p * L * d0):.4f}"
                  f"         {c['cut'] / (p * L * D):.4f}        {c['hdeg']:2d}     {c['apex_width']}"
                  + (f"   cut={c['cut']} T2-formula={pred}" if typing == "T2" else f"   cut={c['cut']}"))
    print("  closed form check (T-A uniform doubling, no 5A, open boundary): storage ratio = 4 - p/(L-1)")
    K0u = {"sig": 1, "mem": 0, "comp": 1}
    dimsu = {"sig": 4, "mem": 4, "comp": 4}
    for p in (1, 2, 3, 5, 8, 10):
        L = 2 ** p
        c = counts(L, L, "T2", K0u, dimsu)
        print(f"    p={p:2d}: enumerated {c['sto_ratio']:.6f}  formula {4 - p / (L - 1):.6f}   state {c['state_ratio']:.6f} "
              f"formula {2 - 2.0 ** (-p):.6f}   mid-plane cut/(L d0)={c['cut'] / (L * 8):.4f} (formula p+2={p + 2})")
    print("  non-dyadic bases (T-A uniform doubling, dims 4, K0=(1,0,1)):")
    for (X0, Y0) in ((3, 3), (5, 5), (7, 7), (15, 15), (257, 257), (1024, 1), (4096, 2)):
        c = counts(X0, Y0, "T2", K0u, dimsu)
        N = X0 * Y0
        print(f"    {X0}x{Y0}: V={c['V']} vs 4N/3={4 * N / 3:.1f} ({'OK' if c['V'] < 4 * N / 3 else 'VIOLATED'}); "
              f"state ratio={c['state_ratio']:.3f}; storage ratio={c['sto_ratio']:.3f}")
    print("  dyadic V_Omega vs (4N-1)/3:", [(2 ** p, sum(X * Y for X, Y in levels(2 ** p, 2 ** p)),
                                           (4 * 4 ** p - 1) // 3) for p in (1, 2, 3, 4)])
    print("  max vertex degree:", {f"{a}x{b}": vertex_degree_max(a, b) for (a, b) in ((8, 8), (15, 15), (5, 3))})

    print("=" * 78)
    print("E. bisection")
    for k in (2, 3, 4):
        worst_el = worst_bl = math.inf
        for mask in range(1, 2 ** (k * k) - 1):
            a = bin(mask).count("1")
            m = min(a, k * k - a)
            b = grid_boundary(k, mask)
            worst_el = min(worst_el, b - min(k, m / k))
            worst_bl = min(worst_bl, b - min(k, 2 * math.sqrt(m)))
        print(f"  grid {k}x{k}: min over all subsets of |dA| - min(k, m/k) = {worst_el:.3f} (>=0 proves the"
              f" elementary lemma here); |dA| - min(k, 2 sqrt m) = {worst_bl:.3f}")
    import networkx as nx
    from networkx.algorithms.community import kernighan_lin_bisection
    # exact min-bisection for L=4 (V=21): all 10-subsets, vectorised
    G = pyramid_graph(2)
    nodes = list(G.nodes())
    Vn = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    W = np.zeros((Vn, Vn))
    for u, v, d in G.edges(data=True):
        W[idx[u], idx[v]] = W[idx[v], idx[u]] = d["weight"]
    combos = np.array(list(itertools.combinations(range(Vn), Vn // 2)), dtype=np.int64)
    Xb = np.zeros((len(combos), Vn))
    Xb[np.arange(len(combos))[:, None], combos] = 1.0
    cuts = Xb @ W.sum(1) - np.einsum("ij,ij->i", Xb @ W, Xb)
    best = cuts.min()
    print(f"  L=4 (p=2): exact min-bisection over {len(combos)} balanced partitions = {best:.1f};"
          f"  proven lower bound (floor(p/2)+1)L/8 = {2 * 4 / 8:.2f}; true mid-plane cut (p+2)L = {4 * 4};"
          f" v1.1 formula p L = {2 * 4}")
    for p in (3, 4, 5):
        G = pyramid_graph(p)
        L = 2 ** p
        bestkl = math.inf
        nrest = 12 if p <= 4 else 4
        for seed in range(nrest):
            A, B = kernighan_lin_bisection(G, weight="weight", seed=seed, max_iter=20)
            bestkl = min(bestkl, cut_value(G, A))
        lb = (p // 2 + 1) * L / 8
        print(f"  L={L} (p={p}, V={G.number_of_nodes()}): best KL bisection = {bestkl:.1f}; true mid-plane (p+2)L = {(p + 2) * L};"
              f" v1.1 formula p L = {p * L}; proven lower bound = {lb:.2f}")


if __name__ == "__main__":
    main()
