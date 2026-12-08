"""Chapter 2, Theorem 2.4 (write-regenerate-exit protocol, infinite horizon) -- simulation and constructions.

Protocol (oracle-free):  X+ = X_reg R~_n  ->  entry gate (det>0, ||X^T X-I||_F <= 1e-5, Delta4 <= 0.96-eps4)
   -> T2+NS regeneration (certified 3-shell schedule) until Delta4(X) <= D_w (exit gate, D_w = 0.413 default)
   -> Hungarian decode; on REJECT the committed state X_reg(n-1) is kept (atomic commit).
Write error model: R~_n = R_n exp(delta_n Om_n), adversarially ALIGNED with the current residual (worst case:
   the post-write distance equals r_(n-1) + delta_n exactly).
Checks: (A) delta_n = delta_adm(D_w): all accepted, decode = intended product, r_n <= s_out, steps <= 33;
        (B) delta_n in (delta_adm, delta_safe): accepted => correct, otherwise rejected (no silent error);
        (C) explicit undetectable failures beyond the safe radius (quarter turn in B_d^+, 3-cycle in rho(S_k));
        (D) admissible write radius for tighter write-ready thresholds D_w;
        (E) fixed-time variant (no exit gate): the regeneration-time condition (corrected (3.29)).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.optimize import linear_sum_assignment, minimize
from t2lib import (SQ2, gs, Delta4, dF_I, log_orth, polar, rand_skew, vec2skew, eps4, constants, s_fwd,
                   s_rev, t2ns_step, schedule_h)

C = constants()
MU = 8.0
DINV = 1e-5
SCHED = [(10, 0.007), (14, 0.015), (9, 0.045)]
rng = np.random.default_rng(123)


def rho(perm):
    k = len(perm)
    M = np.zeros((k + 1, k + 1))
    for i, j in enumerate(perm):
        M[j, i] = 1
    inv = sum(1 for i in range(k) for j in range(i + 1, k) if perm[i] > perm[j])
    M[k, k] = (-1) ** inv
    return M


def decode(X):
    r, c = linear_sum_assignment(-np.abs(X))
    P = np.zeros_like(X)
    P[r, c] = np.sign(X[r, c])
    return P


def gate_in(X, d):
    G = X.T @ X - np.eye(d)
    if np.linalg.det(X) <= 0:
        return "REJECT_DET_NONPOS"
    if np.linalg.norm(G) > DINV:
        return "REJECT_ORTH_DEFECT"
    if Delta4(X) > 0.960 - eps4(d, DINV):
        return "REJECT_DELTA4_OUT_OF_BASIN"
    return "ACCEPT"


def regenerate(X, D_w=0.413, kmax=500):
    for k in range(kmax):
        if Delta4(X) <= D_w:
            return X, k
        X = t2ns_step(X, schedule_h(k, SCHED), MU)
    return X, None


def aligned_error(Xreg, Pn_target, delta, d, rng):
    """write error direction aligned with the current residual (worst case for the post-write distance);
    if the residual is ~0 a random coordinate plane is used."""
    Res = Pn_target.T @ polar(Xreg)                    # residual seen from the intended point (pre-write frame)
    Om = log_orth(Res) if dF_I(Res) > 1e-9 else None
    if Om is None or np.linalg.norm(Om) < 1e-9:
        Om = np.zeros((d, d))
        p, q = rng.choice(d, 2, replace=False)
        Om[q, p], Om[p, q] = 1, -1
    return Om / np.linalg.norm(Om)


def stream(d, N, delta_fn, D_w=0.413, label=""):
    k = d - 1
    X = np.eye(d)
    P = np.eye(d)
    stats = dict(acc=0, rej=0, wrong=0, maxsteps=0, max_r=0.0, max_post=0.0, codes={})
    for n in range(N):
        perm = tuple(rng.permutation(k))
        Rn = rho(perm)
        Pn = P @ Rn
        delta = delta_fn(n)
        # adversarial alignment: error generator = residual direction transported to the new frame
        Om = aligned_error(X, P, delta, d, rng)            # residual direction in the frame of P_(n-1)
        Om_new = Rn.T @ Om @ Rn                            # same direction seen from P_n = P_(n-1) R_n
        Rt = Rn @ expm(delta * Om_new)
        Xp = X @ Rt
        post = dF_I(Pn.T @ polar(Xp))
        stats['max_post'] = max(stats['max_post'], post)
        code = gate_in(Xp, d)
        stats['codes'][code] = stats['codes'].get(code, 0) + 1
        if code != "ACCEPT":
            stats['rej'] += 1
            continue                                       # keep committed X, P (atomic commit)
        Xr, steps = regenerate(Xp, D_w)
        stats['maxsteps'] = max(stats['maxsteps'], steps)
        Ph = decode(Xr)
        if not np.array_equal(Ph, Pn):
            stats['wrong'] += 1
        stats['acc'] += 1
        X, P = Xr, Pn
        stats['max_r'] = max(stats['max_r'], dF_I(P.T @ polar(X)))
    return stats


s_out = C['s_out']
s_acc = C['s_acc']
s_in = C['s_in']
d_adm = s_acc - s_out
d_safe = C['d_min'] - s_in - s_out
print("=== constants (d = 16 values of eps4; conservative for d <= 16) ===")
print(f"s_out = {s_out:.6f}, s_acc = {s_acc:.6f}, s_in = {s_in:.6f}, d_min = pi/sqrt2 = {C['d_min']:.6f},"
      f" Voronoi radius = {C['r_vor']:.6f}")
print(f"delta_adm = s_acc - s_out = {d_adm:.6f} (single-plane angle {np.degrees(d_adm/SQ2):.3f} deg);"
      f" delta_safe = d_min - s_in - s_out = {d_safe:.6f}; undetectable threshold from rest: d_min - s_in ="
      f" {C['d_min'] - s_in:.6f}")

print("\n=== (A) admissible writes, adversarially aligned, delta_n = delta_adm ===")
for d, N in [(6, 3000), (8, 2000), (16, 500)]:
    st = stream(d, N, lambda n: d_adm)
    print(f"d={d:2d}, N={N}: accepted {st['acc']}, rejected {st['rej']}, wrong decodes {st['wrong']},"
          f" max post-write distance {st['max_post']:.6f} (<= s_acc {s_acc:.6f}), max residual r_n {st['max_r']:.6f}"
          f" (<= s_out), max regeneration steps {st['maxsteps']} (certified <= 12 from s_acc, Thm 2.15)")

print("\n=== (B) larger writes delta_n ~ U(delta_adm, delta_safe), aligned: fail-safe ===")
for d, N in [(6, 3000), (8, 2000)]:
    st = stream(d, N, lambda n: rng.uniform(d_adm, d_safe))
    print(f"d={d}, N={N}: accepted {st['acc']}, rejected {st['rej']} {st['codes']}, wrong decodes {st['wrong']},"
          f" max regeneration steps {st['maxsteps']}")
print("    (random, non-aligned directions)")
for d, N in [(6, 3000)]:
    X = np.eye(d); P = np.eye(d); acc = rej = wrong = 0
    for n in range(N):
        Rn = rho(tuple(rng.permutation(d - 1)))
        Pn = P @ Rn
        Xp = X @ Rn @ expm(rng.uniform(d_adm, d_safe) * rand_skew(rng, d, ['haar', 'planes', 'coord'][n % 3]))
        if gate_in(Xp, d) != "ACCEPT":
            rej += 1
            continue
        Xr, _ = regenerate(Xp)
        wrong += not np.array_equal(decode(Xr), Pn)
        acc += 1
        X, P = Xr, Pn
    print(f"d={d}, N={N}: accepted {acc}, rejected {rej}, wrong decodes {wrong}")

print("\n=== (C) undetectable failures beyond the safe radius (gates are blind to WHICH crystal point) ===")
d = 6
J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1, -1
phi_in = s_in / SQ2
for extra in [0.0, 1e-3]:
    # state on the geodesic I -> P' (quarter turn), at distance s_in - extra from P'
    Xp = expm((np.pi / 2 - (phi_in - extra / SQ2)) * J)
    code = gate_in(Xp, d)
    Xr, steps = regenerate(Xp)
    print(f"quarter-turn construction: d_F(X+, intended I) = {dF_I(Xp):.6f}; gate: {code};"
          f" decoded {'I' if np.array_equal(decode(Xr), np.eye(d)) else 'WRONG point (quarter turn)'}")
# the same write seen from a state that already carries residual s_out: undetectable once r + delta >= 1.2531
print(f"=> with residual r_(n-1) = s_out, an aligned write error delta >= {C['d_min'] - s_in - s_out:.6f}"
      f" can be silently mis-decoded; with r = 0 the threshold is {C['d_min'] - s_in:.6f}")
# 3-cycle within rho(S_5): closest accepted state with nearest point the 3-cycle (constrained search, SLSQP)
P3 = rho((1, 2, 0, 3, 4))
L3 = log_orth(P3)
best = np.inf
m = d * (d - 1) // 2
iu = np.triu_indices(d, 1)
for r in range(12):
    if r == 0:
        A0 = -L3 / np.linalg.norm(L3) * 0.7          # start along the geodesic P' -> I
    else:
        A0 = rand_skew(rng, d) * rng.uniform(0.3, 0.9)
    x0 = A0[iu]

    def Aof(x):
        A = np.zeros((d, d)); A[iu] = x; return A - A.T
    cons = [{'type': 'ineq', 'fun': lambda x: 0.96 - Delta4(expm(Aof(x)))}]
    res = minimize(lambda x: dF_I(P3 @ expm(Aof(x))), x0, method='SLSQP', constraints=cons,
                   options={'maxiter': 400, 'ftol': 1e-12})
    if res.success and Delta4(expm(Aof(res.x))) <= 0.96 + 1e-9:
        Q = P3 @ expm(Aof(res.x))
        if np.array_equal(decode(Q), P3):
            best = min(best, res.fun)
print(f"rho(S_5) 3-cycle (d_F = {dF_I(P3):.6f}): closest gate-accepted state decoding to it lies at d_F ="
      f" {best:.6f} from I (proved lower bound 2 sqrt2 pi/3 - s_in = {2*SQ2*np.pi/3 - s_in:.6f})")

print("\n=== (D) write-ready threshold D_w: admissible write radius and certified extra steps ===")
for Dw in [0.413, 0.2, 0.1, 0.05, 0.01, 1e-3]:
    so = s_fwd(Dw + eps4(16, DINV))
    print(f"D_w = {Dw:<6}: residual r <= {so:.6f}; delta_adm = {s_acc - so:.6f}"
          f" ({np.degrees((s_acc - so)/SQ2):.2f} deg single-plane); delta_safe = {C['d_min'] - s_in - so:.6f};"
          f" exit certified once S <= {s_rev(Dw - eps4(16, DINV)):.6f}")
st = stream(6, 2000, lambda n: s_acc - s_fwd(0.01 + eps4(16, DINV)), D_w=0.01)
print(f"stream with D_w = 0.01 and delta_n = delta_adm(0.01) (d=6, N=2000): accepted {st['acc']}, rejected {st['rej']},"
      f" wrong {st['wrong']}, max steps {st['maxsteps']}, max residual {st['max_r']:.6f}")

print("\n=== (E) fixed-time variant: regeneration-time condition (continuous flow, eta = 1, mu = 8) ===")


def Tcert(a, b):
    return quad(lambda s: 1.0 / (MU * gs(s)), b, a, limit=200)[0]


for (rstar, dmax) in [(0.1, 0.3), (0.3, 0.5), (0.4936, 0.1992), (0.2, 0.7), (0.4, 0.55)]:
    if rstar + dmax >= C['s_crit']:
        print(f"r* = {rstar}, delta_max = {dmax}: r* + delta_max >= s_crit -> no certificate")
        continue
    T = Tcert(rstar + dmax, rstar)
    print(f"r* = {rstar:.4f}, delta_max = {dmax:.4f}: Delta t_regen >= T_cert(r*+delta -> r*) = {T:.5f}"
          f"  (= {T/0.0025:.1f} continuous-time units of h = 0.0025)")

print("\n=== (F) gate spoofing examples of v2.0 Thm B.3 ===")
d = 6
R45 = np.eye(d); R45[:2, :2] = [[np.cos(np.pi/4), -np.sin(np.pi/4)], [np.sin(np.pi/4), np.cos(np.pi/4)]]
Xs = (8 / 7) ** 0.25 * R45
print(f"scale spoof (8/7)^(1/4) diag(R(45deg), I_4): Delta4(X) = {Delta4(Xs):.6f} (passes the Delta4 test),"
      f" Delta4(polar X) = {Delta4(polar(Xs)):.6f} (saddle), delta_perp = {np.linalg.norm(Xs.T@Xs-np.eye(d)):.4f}"
      f" -> {gate_in(Xs, d)}")
Xr = np.diag([-1.0] + [1.0] * (d - 1))
print(f"reflection spoof diag(-1,1,...,1): Delta4 = {Delta4(Xr):.1f}, delta_perp = {np.linalg.norm(Xr.T@Xr-np.eye(d)):.1f}"
      f" -> {gate_in(Xr, d)}")
