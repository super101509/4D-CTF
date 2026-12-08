"""Chapter 4, Proposition 4.18 (v2.0 sec.5 multiplication-order rules): consistency checks.

(1) write rule U^(n) = U^(n-1) R_n  =>  U^(n) = R_1 R_2 ... R_n
(2) reverse edge: the stored reverse U_uv must be updated by LEFT multiplication U_uv <- R_n^T U_uv;
    the look-alike rule U_uv <- U_uv R_n^T breaks U_uv = U_vu^T
(3) transport: Algorithm 1 line 6 chain = U_{v_L v_{L-1}} ... U_{v_1 v_0}; two hops s->u->t give B A;
    the reversed walk gives the transpose (inverse)
(4) time x space composition: edges written with token streams; path product B A = R3 R4 R1 R2 differs
    from both R1 R2 R3 R4 and R4 R3 R2 R1
(5) holonomy: base-point change conjugates; reversal inverts; M(I, hol) is base-point independent
(6) gauge: U_vu -> g_v U_vu g_u^T with the root frame fixed at I: all duplicate tests and the target
    test are invariant iff g_target -> g_t g_target g_s^T; rho(S5)-valued gauges preserve the 3A
    unsigned subgroup, general B6+ gauges do not
(7) v1.1 Thm 5.4 proof uses the right action (v, g sigma_uv): it gives the reversed product
"""
import os
import sys
import itertools
import numpy as np
from scipy.stats import special_ortho_group

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import Rep, LGraph, protocol1b, walk_product_perm, random_graph, check_chain, rho

rep = Rep(5, 6)
MAT = rep.mats
rng = np.random.default_rng(5)
D = 6


def rand_el():
    return MAT[int(rng.integers(120))]


# (1) + (2)
bad_write = bad_rev_ok = bad_rev_wrong = 0
for trial in range(2000):
    n = int(rng.integers(2, 7))
    Rs = [rand_el() if trial % 2 else special_ortho_group.rvs(D, random_state=rng) for _ in range(n)]
    U = np.eye(D); Urev_ok = np.eye(D); Urev_wrong = np.eye(D)
    for R in Rs:
        U = U @ R                      # v2.0: right multiplication
        Urev_ok = R.T @ Urev_ok        # correct reverse update
        Urev_wrong = Urev_wrong @ R.T  # look-alike "right multiplication" on the reverse edge
    prod = np.eye(D)
    for R in Rs:
        prod = prod @ R
    bad_write += not np.allclose(U, prod)
    bad_rev_ok += not np.allclose(Urev_ok, U.T)
    bad_rev_wrong += not np.allclose(Urev_wrong, U.T)
print(f"(1) U^(n) == R_1...R_n : violations {bad_write}/2000")
print(f"(2) reverse edge, left update R_n^T U_uv keeps U_uv == U_vu^T : violations {bad_rev_ok}/2000;"
      f" look-alike right update U_uv R_n^T : violations {bad_rev_wrong}/2000")
# explicit two-write example in S5
R1, R2 = rep.idx[(1, 0, 2, 3, 4)], rep.idx[(0, 2, 1, 3, 4)]
U = MAT[R1] @ MAT[R2]
wrong = MAT[R1].T @ MAT[R2].T
print(f"    example R1=(01), R2=(12): (R1 R2)^T == R2^T R1^T: {np.allclose(U.T, MAT[R2].T @ MAT[R1].T)}; "
      f"== R1^T R2^T (look-alike): {np.allclose(U.T, wrong)}")

# (3) transport along walks = Algorithm 1 chain
bad3 = 0
nchk = 0
for trial in range(300):
    G = random_graph(9, 13, rng, rep, 'uniform')
    dist = None
    c = protocol1b(G, 0, 8, int(rng.integers(120)), 8, 120, 0.75)
    # verify every slot: frame == product along its pointer chain (independent permutation arithmetic)
    for v in range(G.n):
        for k, (g, par, hop) in enumerate(c['slots'][v]):
            walk, cur = [], (v, k)
            while cur is not None:
                walk.append(cur[0])
                cur = c['slots'][cur[0]][cur[1]][1]
            walk = walk[::-1]
            nchk += 1
            bad3 += walk_product_perm(G, walk) != g
A, B = rand_el(), rand_el()
while np.allclose(A @ B, B @ A):           # force a non-commuting pair
    A, B = rand_el(), rand_el()
G2 = LGraph(3, rep)
G2.add_edge(0, 1, rep.idx[tuple(np.argmax(A[:5, :5], axis=0))])   # s=0 -> u=1 : A
G2.add_edge(1, 2, rep.idx[tuple(np.argmax(B[:5, :5], axis=0))])   # u=1 -> t=2 : B
two_hop = MAT[walk_product_perm(G2, [0, 1, 2])]
rev = MAT[walk_product_perm(G2, [2, 1, 0])]
print(f"(3) slot frame == product along its pointer chain: violations {bad3}/{nchk};"
      f" two-hop s->u->t equals B A: {np.allclose(two_hop, B @ A)}, equals A B: {np.allclose(two_hop, A @ B)};"
      f" reversed walk == transpose: {np.allclose(rev, two_hop.T)}")

# (4) time x space composition
r = [rep.idx[p] for p in [(1, 0, 2, 3, 4), (0, 2, 1, 3, 4), (0, 1, 3, 2, 4), (1, 2, 0, 3, 4)]]
Aw = MAT[r[0]] @ MAT[r[1]]          # edge s->u written with tokens R1, R2
Bw = MAT[r[2]] @ MAT[r[3]]          # edge u->t written with tokens R3, R4
path = Bw @ Aw
time_order = MAT[r[0]] @ MAT[r[1]] @ MAT[r[2]] @ MAT[r[3]]
rev_order = MAT[r[3]] @ MAT[r[2]] @ MAT[r[1]] @ MAT[r[0]]
print(f"(4) path product B A == R3R4R1R2: {np.allclose(path, MAT[r[2]] @ MAT[r[3]] @ MAT[r[0]] @ MAT[r[1]])};"
      f" == R1R2R3R4: {np.allclose(path, time_order)}; == R4R3R2R1: {np.allclose(path, rev_order)}")

# (5) holonomy
bad5 = 0
for trial in range(500):
    L = int(rng.integers(3, 7))
    Us = [rand_el() for _ in range(L)]            # U_{v1 v0}, U_{v2 v1}, ..., U_{v0 v_{L-1}}
    hol0 = np.eye(D)
    for U_ in Us:
        hol0 = U_ @ hol0
    k = int(rng.integers(1, L))
    rot = Us[k:] + Us[:k]                         # based at v_k
    hol_k = np.eye(D)
    for U_ in rot:
        hol_k = U_ @ hol_k
    pre = np.eye(D)
    for U_ in Us[:k]:
        pre = U_ @ pre                            # transport v0 -> v_k
    revh = np.eye(D)
    for U_ in Us[::-1]:
        revh = U_.T @ revh
    ok = np.allclose(hol_k, pre @ hol0 @ pre.T) and np.allclose(revh, hol0.T) and \
        np.isclose(np.trace(hol_k), np.trace(hol0))
    bad5 += not ok
print(f"(5) holonomy: conjugation under base change, inversion under reversal, base-point-free M(I,hol): "
      f"violations {bad5}/500")

# (6) gauge covariance of all protocol tests with the root fixed at I
bad6 = bad6_root = 0
for trial in range(200):
    G = random_graph(8, 12, rng, rep, 'uniform')
    s, t = 0, 7
    c = protocol1b(G, s, t, int(rng.integers(120)), 7, 120, 0.75)
    gauge = [special_ortho_group.rvs(D, random_state=rng) for _ in range(G.n)]
    gt = MAT[c['g_target']]
    for v in range(G.n):
        for (gv, par, hop) in c['slots'][v]:
            Phi = MAT[gv]
            Phi_g = gauge[v] @ Phi @ gauge[s].T                    # transported frame in the new gauge
            for (gw, _, _) in c['slots'][v]:
                if not np.isclose(np.trace(Phi.T @ MAT[gw]), np.trace(Phi_g.T @ (gauge[v] @ MAT[gw] @ gauge[s].T))):
                    bad6 += 1
            if v == t:
                m0 = np.trace(Phi.T @ gt) / D
                m1 = np.trace(Phi_g.T @ (gauge[t] @ gt @ gauge[s].T)) / D
                m2 = np.trace((gauge[t] @ Phi @ gauge[s].T @ gauge[s]).T @ (gauge[t] @ gt @ gauge[s].T)) / D
                bad6 += not np.isclose(m0, m1)
                bad6_root += not np.isclose(m0, m2)
B6_signflip = np.diag([-1, -1, 1, 1, 1, 1.0])
out_of_subgroup = 0
for i in range(120):
    Up = B6_signflip @ MAT[i] @ np.eye(D)
    key = {tuple(np.rint(m).astype(int).ravel()) for m in MAT}
    out_of_subgroup += tuple(np.rint(Up).astype(int).ravel()) not in key
in_sub = sum(tuple(np.rint(MAT[j] @ MAT[i] @ MAT[k].T).astype(int).ravel()) in
             {tuple(np.rint(m).astype(int).ravel()) for m in MAT}
             for i, j, k in [tuple(rng.integers(0, 120, 3)) for _ in range(300)])
print(f"(6) gauge with root fixed at I and g_target -> g_t g_target g_s^T: violations {bad6};"
      f" if the root is also transformed: target-test violations {bad6_root}")
print(f"    rho(S5)-valued gauge keeps labels in rho(S5): {in_sub}/300;"
      f" B6+ sign-flip gauge diag(-1,-1,1,1,1,1) maps {out_of_subgroup}/120 labels out of rho(S5)")

# (7) right action (v1.1 Thm 5.4 proof) vs left action (A.16 / Algorithm 1)
diff = 0
for trial in range(1000):
    Us = [rand_el() for _ in range(int(rng.integers(2, 6)))]
    left = np.eye(D)
    right = np.eye(D)
    for U_ in Us:
        left = U_ @ left
        right = right @ U_
    diff += not np.allclose(left, right)
print(f"(7) right-action product != left-action product in {diff}/1000 random S5 words (lengths 2-5)")
