"""Chapter 1, script (c): the Delta4 sandwich.
  Part A  forward bound  Delta4(Q) >= sin^2(2 phi), d_F(Q,I) = sqrt2 phi, phi <= pi/4  (Theorem 1.15)
          + every intermediate step (column bound, trace identity, subadditivity, vertex argument)
  Part B  global entry lemma  Delta4(Q) < 1  =>  unique nearest P0 in B_d^+, d_F < pi/(2 sqrt2)  (Theorem 1.16)
          + Hungarian decoding consistency, brute-force nearest point for d <= 5
  Part C  reverse bound  Delta4 <= 4(d - tr Q) = 2||Q - I||_F^2 <= 2 d_F^2   (Proposition 1.17)
  Part D  off-manifold transfer |Delta4(X) - Delta4(polar(X))| <= sqrt d (M^3+M^2+M+1) ||X^T X - I||_F  (Lemma 1.18)
          + D2: decoding X directly agrees with decoding polar(X) (Corollary 1.19(i))
  Part E  outline examples (spoofs, equal-angle multi-plane admission angles)
Run: OMP_NUM_THREADS=1 python3 -I T1_delta4.py
"""
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # keep the script directory and the cwd free of __pycache__
import numpy as np
from scipy.linalg import expm, polar
from scipy.optimize import minimize, linear_sum_assignment
from T1lib import (SQ2, delta4, delta4_and_grad_x, vec2skew, skew2vec, unit, rand_skew, rand_SO, rand_signed_perm,
                   dF, rot_angles, coord_plane)

rng = np.random.default_rng(99)
t0 = time.time()
KINDS = ["gauss", "planes", "equal", "near_coord", "coord_multi"]
S45 = np.pi / (2 * SQ2)


def h(a):
    return 2 * a * (2 - a) * (1 - a) ** 2


def min_delta4(d, s, starts, target=0.0):
    best, bestOm = np.inf, None
    for x0 in starts:
        res = minimize(lambda x: delta4_and_grad_x(x, d, s), x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": 400, "gtol": 1e-12, "ftol": 1e-15})
        Om = unit(vec2skew(res.x, d))
        val = delta4(expm(s * Om)) - target
        if val < best:
            best, bestOm = val, Om
    return best, bestOm


def starts_for(d, n):
    st = [skew2vec(coord_plane(d) * SQ2 + 0.3 * vec2skew(rng.standard_normal(d * (d - 1) // 2), d))]
    for i in range(n):
        st.append(skew2vec(rand_skew(rng, d, KINDS[i % 5])))
    return st


print("=== Part A: forward bound, adversarial min over unit Om of Delta4(exp(sqrt2 phi Om)) - sin^2(2phi) ===")
phis = [0.05, 0.2, 0.35, 0.5, 0.6, 0.7, np.pi / 4]
print(f"{'d':>3s} " + " ".join(f"{p:>10.4f}" for p in phis))
worstA = np.inf
for d in range(3, 17):
    n = 6 if d <= 8 else 3
    row = []
    for phi in phis:
        v, _ = min_delta4(d, SQ2 * phi, starts_for(d, n), np.sin(2 * phi) ** 2)
        row.append(v)
    worstA = min(worstA, min(row))
    print(f"{d:3d} " + " ".join(f"{v:10.2e}" for v in row))
    sys.stdout.flush()
print(f"  worst margin = {worstA:.3e}   [time {time.time() - t0:.1f}s]")

print("\nPart A2: intermediate steps (random, 30000 samples, d = 2..14, phi <= pi/4)")
w = dict(col=np.inf, trace=0.0, subadd=np.inf, alpha=np.inf, vertex=np.inf, conc=np.inf, D4=np.inf)
for t in range(30000):
    d = int(rng.integers(2, 15))
    Om = rand_skew(rng, d, KINDS[t % 5] if d >= 3 else "gauss")
    phi = rng.uniform(1e-4, np.pi / 4)
    Q = expm(SQ2 * phi * Om)
    c = np.diag(Q)
    col = 1 - np.sum(Q ** 4, axis=0)
    w["col"] = min(w["col"], np.min(col - 2 * c ** 2 * (1 - c ** 2)))
    ang = rot_angles(Q)
    w["trace"] = max(w["trace"], abs(np.sum(1 - c) - 2 * np.sum(1 - np.cos(ang))))
    w["subadd"] = min(w["subadd"], np.sum(1 - np.cos(ang)) - (1 - np.cos(phi)))
    a = 1 - c
    abar = 1 - np.cos(phi)
    w["alpha"] = min(w["alpha"], abar - a.max())
    w["vertex"] = min(w["vertex"], np.sum(h(a)) - np.sin(2 * phi) ** 2)
    w["D4"] = min(w["D4"], delta4(Q) - np.sin(2 * phi) ** 2)
aa = np.linspace(0, 1 - 1 / SQ2, 100001)
hpp = -4 * (6 * aa ** 2 - 12 * aa + 5)
print(f"  column bound slack min          = {w['col']:+.3e} (>= 0)")
print(f"  trace identity max abs error    = {w['trace']:.3e}")
print(f"  subadditivity slack min         = {w['subadd']:+.3e} (>= 0)")
print(f"  a_b <= 1 - cos phi slack min    = {w['alpha']:+.3e} (>= 0)")
print(f"  sum_b h(a_b) - sin^2 2phi min   = {w['vertex']:+.3e} (>= 0)")
print(f"  Delta4 - sin^2 2phi min         = {w['D4']:+.3e} (>= 0)")
print(f"  max h'' on [0, 1 - 1/sqrt2]     = {hpp.max():+.6f} (< 0)")
print(f"  [time {time.time() - t0:.1f}s]")

print("\nPart A3: refined forward bound  Delta4 >= N_eff sin^2(2 theta_max),  N_eff = (d - tr Q)/(2(1 - cos theta_max))")


def refined_slack(Q):
    ang = rot_angles(Q)
    tm = ang.max()
    if tm < 1e-9:
        return 0.0, 1.0, tm
    neff = (Q.shape[0] - np.trace(Q)) / (2 * (1 - np.cos(tm)))
    return delta4(Q) - neff * np.sin(2 * tm) ** 2, neff, tm


wr, wr2, wn = np.inf, np.inf, 0.0
for t in range(30000):
    d = int(rng.integers(2, 15))
    Om = rand_skew(rng, d, KINDS[t % 5] if d >= 3 else "gauss")
    # scale so that theta_max <= pi/4
    thmax_unit = np.max(np.abs(np.linalg.eigvals(Om).imag))
    Q = expm(rng.uniform(1e-3, np.pi / 4) / thmax_unit * Om)
    sl, neff, tm = refined_slack(Q)
    wr = min(wr, sl)
    wr2 = min(wr2, delta4(Q) - np.sin(2 * tm) ** 2)
print(f"  random (30000, d=2..14, theta_max <= pi/4): min slack = {wr:+.3e} (>= 0); min [Delta4 - sin^2(2 theta_max)] = {wr2:+.3e}")
print("  adversarial (L-BFGS, FD gradient) min slack at fixed theta_max-scale, d = 3..6:")
for d in [3, 4, 5, 6]:
    m = d * (d - 1) // 2
    row = []
    for tmax in [0.1, 0.35, 0.6, np.pi / 4]:
        def f(x):
            Om = unit(vec2skew(x, d))
            tu = np.max(np.abs(np.linalg.eigvals(Om).imag))
            return refined_slack(expm(tmax / tu * Om))[0]
        best = np.inf
        for i in range(5):
            r = minimize(f, skew2vec(rand_skew(rng, d, KINDS[i])), method="L-BFGS-B", options={"maxiter": 200})
            best = min(best, r.fun)
        row.append(f"theta_max={tmax:.3f}: {best:+.2e}")
    print(f"    d={d}: " + "; ".join(row))
print("  equal-angle coordinate multi-planes (equality case): ", end="")
for m_, psi in [(2, 0.3), (3, 0.3006), (4, 0.256)]:
    A = np.zeros((8, 8))
    for k in range(m_):
        A[2 * k + 1, 2 * k] = 1
        A[2 * k, 2 * k + 1] = -1
    Q = expm(psi * A)
    sl, neff, tm = refined_slack(Q)
    print(f"m={m_}: N_eff={neff:.6f}, slack={sl:+.1e}; ", end="")
print()
print("  min over orientations (d=8) of Delta4 for equal-angle m-plane rotations at the outline's admission angles:")


def rot_equal(K, m_, psi, d=8):
    O = expm(K)
    A = np.zeros((d, d))
    for k in range(m_):
        A[2 * k + 1, 2 * k] = 1
        A[2 * k, 2 * k + 1] = -1
    return O @ expm(psi * A) @ O.T


for m_, psi_deg in [(3, 17.224951), (4, 14.666937)]:
    psi = np.radians(psi_deg)
    best = np.inf
    for i in range(10):
        r = minimize(lambda x: delta4(rot_equal(vec2skew(x, 8), m_, psi)), rng.standard_normal(28) * (0.05 if i == 0 else 1.0),
                     method="L-BFGS-B", options={"maxiter": 300})
        best = min(best, r.fun)
    print(f"    m={m_}, psi={psi_deg} deg: coordinate value {m_ * np.sin(2 * psi) ** 2:.6f}; min over orientations {best:.6f}"
          f" (Theorem 1.15 lower bound m sin^2 2psi = {m_ * np.sin(2 * psi) ** 2:.6f})")
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part B: global entry lemma ===")
print("B1: adversarial min of Delta4 on the sphere d_F(Q, I) = pi/(2 sqrt2) (all such Q are >= pi/(2sqrt2) from B_d^+)")
for d in [2, 3, 4, 5, 6, 8, 10, 12, 16]:
    n = 6 if d <= 8 else 3
    if d == 2:
        v = delta4(expm(S45 * coord_plane(2)))
    else:
        v, Om = min_delta4(d, S45, starts_for(d, n))
    print(f"  d={d:2d}: min Delta4 = {v:.15f}")
print(f"  [time {time.time() - t0:.1f}s]")


def entry_check(Q):
    """returns dict of checks for Q with Delta4(Q) < 1."""
    d = Q.shape[0]
    A = np.abs(Q)
    rows = np.argmax(A, axis=0)
    ok_perm = len(set(rows.tolist())) == d
    P0 = np.zeros((d, d))
    for b in range(d):
        P0[rows[b], b] = np.sign(Q[rows[b], b])
    M = P0.T @ Q
    beta = np.arccos(np.clip(np.diag(M), -1, 1))
    r, cidx = linear_sum_assignment(-A)
    hung = np.zeros(d, dtype=int)
    hung[cidx] = r
    return dict(perm=ok_perm, det=np.linalg.det(P0), beta=beta.max(), dist=dF(Q, P0) if ok_perm else np.inf,
                hung=np.array_equal(hung, rows), P0=P0, sum_sin2=np.sum(np.sin(beta) ** 2))


print("B2: random Q (Haar; and P exp(s Om) with s up to 2.2, several families), checks whenever Delta4(Q) < 1")
cnt = dict(total=0, below1=0, perm_fail=0, det_fail=0, beta_fail=0, dist_fail=0, hung_fail=0, fwd_fail=0)
max_dist_ratio = 0.0
worst_excess_ulps = -np.inf
for t in range(40000):
    d = int(rng.integers(2, 13))
    if t % 4 == 0:
        Q = rand_SO(rng, d)
    else:
        P = rand_signed_perm(rng, d, +1)
        Q = P @ expm(rng.uniform(0.0, 2.2) * rand_skew(rng, d, KINDS[t % 5] if d >= 3 else "gauss"))
    cnt["total"] += 1
    D = delta4(Q)
    if D >= 1:
        continue
    cnt["below1"] += 1
    e = entry_check(Q)
    cnt["perm_fail"] += (not e["perm"])
    cnt["det_fail"] += (e["det"] < 0)
    cnt["beta_fail"] += (e["beta"] >= np.pi / 4)
    cnt["dist_fail"] += (e["dist"] >= S45)
    cnt["hung_fail"] += (not e["hung"])
    s_bound = np.arcsin(np.sqrt(D)) / SQ2
    cond = 1.0 / (2 * SQ2 * np.sqrt(max(D * (1 - D), 1e-300)))  # d s_bound / d Delta4
    excess = e["dist"] - s_bound
    cnt["fwd_fail"] += (excess > 1e-12 + cond * 1e-14)  # tolerance: ~50 ulp of Delta4, propagated
    worst_excess_ulps = max(worst_excess_ulps, excess / (cond * 2.2e-16))
    max_dist_ratio = max(max_dist_ratio, e["dist"] / S45)
print("  ", cnt)
print(f"   max (d_F(Q,P0) - asin(sqrt Delta4)/sqrt2) in units of [one ulp of Delta4 x condition number] = {worst_excess_ulps:.2f}")
print(f"   max d_F(Q,P0)/(pi/(2sqrt2)) among Delta4<1 samples = {max_dist_ratio:.6f} (< 1)")
print("B3: brute-force nearest element of B_d^+ (d <= 5) agrees with the argmax decoder whenever Delta4 < 1")
allB = {}
for d in [2, 3, 4, 5]:
    L = []
    for perm in itertools.permutations(range(d)):
        for sg in itertools.product([-1.0, 1.0], repeat=d):
            P = np.eye(d)[:, list(perm)] * np.array(sg)
            if np.linalg.det(P) > 0:
                L.append(P)
    allB[d] = L
agree = tot = 0
gap_min, gap_slack = np.inf, np.inf
for t in range(4000):
    d = int(rng.integers(2, 6))
    Q = rand_signed_perm(rng, d, +1) @ expm(rng.uniform(0, 1.6) * rand_skew(rng, d, "gauss"))
    if delta4(Q) >= 1:
        continue
    tot += 1
    dists = np.array([dF(Q, P) for P in allB[d]])
    i = int(np.argmin(dists))
    e = entry_check(Q)
    agree += np.allclose(allB[d][i], e["P0"])
    srt = np.sort(dists)
    if srt[1] - srt[0] < gap_min:
        gap_min, gap_D4, gap_d0 = srt[1] - srt[0], delta4(Q), srt[0]
    # triangle inequality + spacing pi/sqrt2: second-nearest >= pi/sqrt2 - nearest
    gap_slack = min(gap_slack, (srt[1] - srt[0]) - (np.pi / SQ2 - 2 * srt[0]))
print(f"   agreement {agree}/{tot}; min gap (second-nearest minus nearest crystal distance) = {gap_min:.3e}"
      f" at 1 - Delta4 = {1 - gap_D4:.2e}, d_F(Q,P0) = {gap_d0:.8f} (gap -> 0 only as Delta4 -> 1)")
print(f"   min [gap - (pi/sqrt2 - 2 d_F(Q,P0))] = {gap_slack:+.3e} (>= 0: triangle inequality)")
print("B4: adversarial search just outside the sphere: minimise Delta4(exp(s Om)) for s in (pi/(2sqrt2), 1.6]")
for d in [3, 4, 6, 8]:
    for s in [S45 + 1e-3, 1.2, 1.4, 1.6]:
        v, Om = min_delta4(d, s, starts_for(d, 4))
        Q = expm(s * Om)
        if v < 1:
            e = entry_check(Q)
            tag = f"Delta4<1 -> nearest P0 is {'I' if np.allclose(e['P0'], np.eye(d)) else 'not I'}, d_F(Q,P0)={e['dist']:.4f} < {S45:.4f}: {e['dist'] < S45}"
        else:
            tag = "Delta4 >= 1"
        print(f"   d={d} s={s:.4f}: min Delta4 = {v:.6f}; {tag}")
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part C: reverse bound ===")
r1 = r2 = r3 = 0.0
for t in range(30000):
    d = int(rng.integers(2, 15))
    Q = expm(rng.uniform(1e-3, 3.0) * rand_skew(rng, d, KINDS[t % 5] if d >= 3 else "gauss"))
    D = delta4(Q)
    r1 = max(r1, D / (4 * (d - np.trace(Q))))
    r2 = max(r2, D / (2 * np.sum((Q - np.eye(d)) ** 2)))
    r3 = max(r3, D / dF(Q) ** 2)
print(f"  max Delta4/(4(d - tr Q)) = {r1:.12f} (<= 1); max Delta4/(2||Q-I||_F^2) = {r2:.12f} (<= 1);"
      f" max Delta4/d_F^2 = {r3:.12f} (<= 2)")
for s in [1e-1, 1e-2, 1e-3]:
    Q = expm(s * coord_plane(6))
    print(f"  coordinate plane, d_F = {s:g}: Delta4/d_F^2 = {delta4(Q) / s ** 2:.8f} (-> 2)")
# adversarial maximisation of Delta4/d_F^2 at fixed s
for d in [3, 6, 10]:
    for s in [0.05, 0.3, 0.45]:
        m = d * (d - 1) // 2
        best = 0
        for i in range(4):
            res = minimize(lambda x: tuple(-np.array(delta4_and_grad_x(x, d, s), dtype=object)), skew2vec(rand_skew(rng, d, KINDS[i])),
                           jac=True, method="L-BFGS-B", options={"maxiter": 300})
            best = max(best, -res.fun / s ** 2)
        print(f"  d={d:2d}, s={s}: max Delta4/d_F^2 = {best:.6f}  (2 - this = {2 - best:.2e}; for comparison the "
              f"coordinate-plane value, which is the MINIMUM by Thm 1.15, is sin^2(sqrt2 s)/s^2 = {np.sin(SQ2 * s) ** 2 / s ** 2:.6f})")
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part D: off-manifold transfer (Lemma 1.18) ===")
wr = wp = 0.0
for t in range(20000):
    d = int(rng.integers(2, 17))
    Q = rand_SO(rng, d) if t % 2 else expm(rng.uniform(0, 1) * rand_skew(rng, d, "gauss" if d < 3 else KINDS[t % 5]))
    E = rng.standard_normal((d, d)) * 10 ** rng.uniform(-8, -1)
    X = Q @ (np.eye(d) + E)
    if np.linalg.det(X) <= 0:
        continue
    Qp, Hp = polar(X)  # X = Qp Hp
    dX = np.linalg.norm(X.T @ X - np.eye(d))
    MX = np.linalg.norm(X, 2)
    bound = np.sqrt(d) * (MX ** 3 + MX ** 2 + MX + 1) * np.linalg.norm(X - Qp)
    wr = max(wr, abs(delta4(X) - delta4(Qp)) / bound)
    wp = max(wp, np.linalg.norm(X - Qp) / dX)
print(f"  max |Delta4(X) - Delta4(Q)| / [sqrt d (M^3+M^2+M+1) ||X-Q||_F] = {wr:.4f} (<= 1)")
print(f"  max ||X - Q||_F / ||X^T X - I||_F = {wp:.4f} (<= 1)")

# Part D2: decoding X directly (column argmax of X) agrees with decoding its polar factor Q
# whenever Delta4(Q) <= 0.96 and eta_perp = ||X^T X - I||_F < (sqrt(0.52) - sqrt(0.48))/2 (Corollary 1.19(i)).
THR = (np.sqrt(0.52) - np.sqrt(0.48)) / 2


def decode(A):
    piA = np.argmax(np.abs(A), axis=0)
    return tuple(piA), tuple(np.sign(A[piA, np.arange(A.shape[1])]).astype(int))


def col_gap(A):
    Ab = np.sort(np.abs(A), axis=0)
    return np.min(Ab[-1] - Ab[-2])


n_tested = n_bad = 0
min_gap, max_ratio = np.inf, 0.0
for t in range(6000):
    d = int(rng.integers(2, 17))
    Om = rand_skew(rng, d, "gauss" if d < 3 else KINDS[t % 5])
    Q = rand_signed_perm(rng, d, 1) @ expm(rng.uniform(0.0, 1.2) * Om)
    if delta4(Q) > 0.96:
        continue
    pQ, sQ = decode(Q)
    # adversarial symmetric factor S (X = Q (I + S), so polar(X) = (Q, I + S) exactly):
    # push the dominant entry of the smallest-gap column down and its runner-up up
    absQ = np.abs(Q)
    gaps = np.sort(absQ, axis=0)[-1] - np.sort(absQ, axis=0)[-2]
    b = int(np.argmin(gaps))
    order = np.argsort(absQ[:, b])
    a1, a2 = order[-1], order[-2]
    v = np.zeros(d)
    v[a1] = -np.sign(Q[a1, b])
    v[a2] = np.sign(Q[a2, b]) if Q[a2, b] != 0 else 1.0
    w = Q.T @ v
    S_adv = np.outer(w, np.eye(d)[b]) + np.outer(np.eye(d)[b], w) - w[b] * np.outer(np.eye(d)[b], np.eye(d)[b])
    S_rnd = rng.standard_normal((d, d))
    S_rnd = (S_rnd + S_rnd.T) / 2
    for S0 in (S_adv, S_rnd):
        S = S0.copy()
        for it in range(3):  # rescale so that eta_perp is just below THR
            eta = np.linalg.norm((np.eye(d) + S) @ (np.eye(d) + S) - np.eye(d))
            S = S * (0.999 * THR / eta)
        X = Q @ (np.eye(d) + S)
        eta = np.linalg.norm(X.T @ X - np.eye(d))
        if eta >= THR or np.linalg.eigvalsh(np.eye(d) + S).min() <= 0:
            continue
        n_tested += 1
        n_bad += decode(X) != (pQ, sQ)
        g = col_gap(Q)
        min_gap = min(min_gap, g)
        max_ratio = max(max_ratio, 2 * np.max(np.abs(X - Q)) / g)
print(f"Part D2: decode(X) == decode(polar(X)) when Delta4(Q) <= 0.96 and ||X^T X - I||_F < {THR:.6f}:"
      f" mismatches {n_bad}/{n_tested}")
print(f"  min column gap of Q = {min_gap:.6f} (proved >= sqrt(0.52) - sqrt(0.48) = {2 * THR:.6f});"
      f" max 2||X - Q||_max / gap = {max_ratio:.4f} (< 1)")

print("\n=== Part E: outline examples ===")
for d, nI in [(6, 4), (8, 6)]:
    R45 = expm(np.pi / 4 * coord_plane(d) * SQ2)
    X = (8 / 7) ** 0.25 * R45
    print(f"  (8/7)^(1/4) diag(R45, I_{nI}) (d={d}): Delta4 = {delta4(X):.10f}, ||X^T X - I||_F = {np.linalg.norm(X.T @ X - np.eye(d)):.6f},"
          f" ||X^T X - I||_2 = {np.linalg.norm(X.T @ X - np.eye(d), 2):.6f}, det = {np.linalg.det(X):.4f}")
Rf = np.diag([-1.0] + [1.0] * 7)
print(f"  diag(-1,1,...,1) (d=8): Delta4 = {delta4(Rf):.1f}, defect = {np.linalg.norm(Rf.T @ Rf - np.eye(8)):.1f}, det = {np.linalg.det(Rf):.0f}")
for m, psi_deg in [(3, 17.224951), (4, 14.666937)]:
    d = 8
    A = np.zeros((d, d))
    for k in range(m):
        A[2 * k + 1, 2 * k] = 1
        A[2 * k, 2 * k + 1] = -1
    Q = expm(np.radians(psi_deg) * A)
    print(f"  {m} equal coordinate planes at {psi_deg} deg (d=8): Delta4 = {delta4(Q):.6f}; d_F = {dF(Q):.6f}")
R45 = expm(np.pi / 4 * coord_plane(6) * SQ2)
print(f"  single 45-deg coordinate rotation (d=6): S4 = {np.sum(R45 ** 4):.12f}, Delta4 = {delta4(R45):.12f}, "
      f"d_F to I = {dF(R45):.10f}, d_F to R90 = {dF(R45, expm(np.pi / 2 * coord_plane(6) * SQ2)):.10f}")
print(f"[total time {time.time() - t0:.1f}s]")
