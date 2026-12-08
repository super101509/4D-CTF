"""Chapter 2, Section 2.4(e): adversarial simulation of the oracle-free T2+NS regeneration.

Initial states X0 pass the triple entry gate: det > 0, ||X0^T X0 - I||_F <= 1e-5, Delta4(X0) <= 0.960 - eps4.
The adversary chooses the direction (and the off-manifold scaling that lowers the observable Delta4(X0) the most,
i.e. X0 = (1 + c) Q0) and sits on the gate boundary.  Exit: first k with Delta4(X_k) <= 0.413.
Schedules: outline (0.0025 x 241, 0.020 x 58, 0.045 x 10) and the certified 3-shell (0.007 x 10, 0.015 x 14, 0.045 x 9).
Every trajectory is also checked against the certified envelope S_k (t2_certificate recursion).
FP32 replay of the worst trajectory for d = 8.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from t2lib import SQ2, Delta4, dF_I, polar, rand_skew, vec2skew, eps4, constants, gs, t2ns_step, schedule_h

C = constants()
MU = 8.0
D_IN, D_OUT, DINV = 0.960, 0.413, 1e-5
E4 = eps4(16, DINV)
rng = np.random.default_rng(31)
SCHED = {"outline": [(241, 0.0025), (58, 0.020), (10, 0.045)],
         "3-shell": [(10, 0.007), (14, 0.015), (9, 0.045)]}

# certified envelopes (identical recursion to t2_certificate.py)
def envelope(sched, n):
    # re-implementation of the recursion (kept identical to t2_certificate.step_bound)
    def ns_defect(dF, dop):
        return 0.25 * dF * dop * (3 + dop), 0.25 * dop * dop * (3 + dop)
    S, D, dl, dl2 = C['s_in'], D_IN, DINV, DINV
    out = [S]
    for k in range(n):
        h = schedule_h(k, sched)
        f = dl / (1 + np.sqrt(1 - dl2))
        e = dl2 / (1 + np.sqrt(1 - dl2))
        M = np.sqrt(1 + dl2)
        gmin = min(S * S, D / 2)
        o = 4 * h * MU * M ** 3 * f
        nA = h * MU * np.sqrt(gmin) + o
        th = nA / SQ2
        T2op = np.sqrt(1 + th ** 4 / 4)
        t = nA ** 3 / 12
        p = (f / e) * (-np.log1p(-e * T2op)) if e > 0 else f * T2op
        ideal = np.sqrt(max(S * S - 2 * h * MU * S * gs(S) + h * h * MU * MU * gmin, 0.0))
        dist = t + o + p
        S = ideal + dist
        D = min((np.sqrt(D) + SQ2 * dist) ** 2, 2 * S * S)
        dl, dl2 = ns_defect(T2op ** 2 * dl + nA ** 4 / (8 * SQ2), T2op ** 2 * dl2 + th ** 4 / 4)
        out.append(S)
    return np.array(out)


ENV = {k: envelope(v, 400) for k, v in SCHED.items()}


def boundary_state(Om_hat, thr=D_IN - E4, lam=1.0):
    """largest scale t on the ray exp(t Om_hat) with Delta4 <= thr up to the first crossing; then the
    adversarial off-manifold scaling X0 = (1+c) Q0 with ||X0^T X0 - I||_F = delta_inv (lowers Delta4(X0)),
    and the scale is pushed until Delta4(X0) = thr."""
    d = Om_hat.shape[0]
    c = np.sqrt(1 + DINV / np.sqrt(d)) - 1          # ((1+c)^2 - 1) sqrt(d) = DINV
    f = lambda t: Delta4((1 + c) * expm(t * Om_hat)) - thr
    ts = np.linspace(0, 1.15, 116)
    vals = [f(t) for t in ts]
    k = next((i for i, v in enumerate(vals) if v > 0), None)
    if k is None:
        return None
    lo, hi = ts[k - 1], ts[k]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (1 + c) * expm(lam * lo * Om_hat)


def run(X0, sched, dtype=np.float64, kmax=400, track=False):
    X = X0.astype(dtype)
    Dk = [Delta4(X.astype(np.float64))]
    sk = [dF_I(polar(X.astype(np.float64)))] if track else []
    for k in range(kmax):
        if Dk[-1] <= D_OUT:
            return k, X, np.array(Dk), np.array(sk)
        X = t2ns_step(X, dtype(schedule_h(k, sched)), dtype(MU), dtype=dtype)
        Dk.append(Delta4(X.astype(np.float64)))
        if track:
            sk.append(dF_I(polar(X.astype(np.float64))))
    return None, X, np.array(Dk), np.array(sk)


def frac_steps(X0, sched):
    """continuous surrogate of the exit step (log-interpolated crossing of 0.413)."""
    if X0 is None:
        return 0.0
    k, X, Dk, sk = run(X0, sched)
    if k is None:
        return 1e3
    if k == 0:
        return 0.0
    a, b = np.log(Dk[k - 1]), np.log(Dk[k])
    return (k - 1) + (a - np.log(D_OUT)) / (a - b)


def env_ok(X0, sched):
    k, X, Dk, sk = run(X0, sched, track=True)
    env = ENV["outline" if sched is SCHED["outline"] else "3-shell"]
    return k, np.max(sk - env[:len(sk)])


# ------------------------------------------------------------------- structured initial states
print("=== structured initial states (FP64) ===")
for d in [6, 8, 16]:
    J = np.zeros((d, d))
    J[1, 0], J[0, 1] = 1 / SQ2, -1 / SQ2
    J3 = np.zeros((d, d))
    for (p, q) in [(0, 1), (2, 3), (4, 5)]:
        J3[q, p], J3[p, q] = 1.0, -1.0
    J3 /= np.linalg.norm(J3)
    # oblique single plane spanned by (e1+e2)/sqrt2 and e3
    u = np.zeros(d); u[0] = u[1] = 1 / SQ2
    v = np.zeros(d); v[2] = 1.0
    Job = (np.outer(v, u) - np.outer(u, v)) / SQ2
    rows = []
    for lab, Om in [("1-plane coord", J), ("3-plane equiangular", J3), ("1-plane oblique", Job)]:
        X0 = boundary_state(Om)
        for sn, sc in SCHED.items():
            k, gap = env_ok(X0, sc)
            rows.append(f"{lab:20s} {sn:8s}: Delta4(X0) = {Delta4(X0):.6f}, s0 = {dF_I(polar(X0)):.6f},"
                        f" exit step {k}, max_k [s_k - S_k] = {gap:+.3e}")
    # outline's 39.15 deg 1-plane
    X0 = expm(SQ2 * np.radians(39.15) * J)
    for sn, sc in SCHED.items():
        k, gap = env_ok(X0, sc)
        rows.append(f"{'1-plane 39.15 deg':20s} {sn:8s}: Delta4(X0) = {Delta4(X0):.6f}, exit step {k}")
    print(f"--- d = {d}")
    print("\n".join(rows))

# ------------------------------------------------------------------- random + adversarial directions
print("\n=== random and adversarial directions on the gate boundary (FP64) ===")
worst_all = {}
for d in [6, 8, 16]:
    m = d * (d - 1) // 2
    for sn, sc in SCHED.items():
        best, bx, gapmax = -1, None, -np.inf
        nrand = 150 if d < 16 else 60
        for t in range(nrand):
            Om = rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3])
            X0 = boundary_state(Om)
            if X0 is None:
                continue
            fs = frac_steps(X0, sc)
            k, gap = env_ok(X0, sc)
            gapmax = max(gapmax, gap)
            if fs > best:
                best, bx = fs, Om
        # adversarial refinement (Nelder-Mead on the direction), starting from the worst random + coordinate plane
        J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1 / SQ2, -1 / SQ2
        iu = np.triu_indices(d, 1)
        starts = [J[iu], bx[iu]]
        obj = lambda x: -frac_steps(boundary_state(vec2skew(x, d)), sc)
        it = 250 if d < 16 else 80
        for x0 in starts:
            x0 = x0 + 0.05 * rng.standard_normal(m)
            res = minimize(obj, x0, method='Nelder-Mead', options={'maxiter': it, 'xatol': 1e-6, 'fatol': 1e-6})
            if -res.fun > best:
                best, bx = -res.fun, vec2skew(res.x, d)
        X0 = boundary_state(bx)
        k, gap = env_ok(X0, sc)
        gapmax = max(gapmax, gap)
        worst_all[(d, sn)] = (k, best, X0)
        print(f"d={d:2d} {sn:8s}: worst exit step {k} (continuous surrogate {best:.3f});"
              f" max over runs of [s_k - S_k] = {gapmax:+.3e}")

# ------------------------------------------------------------------- FP32 replay d = 8
print("\n=== FP32 replay (d = 8), worst 1-plane boundary state ===")
d = 8
J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1 / SQ2, -1 / SQ2
for lab, X0 in [("1-plane boundary", boundary_state(J)),
                ("1-plane 39.15 deg", expm(SQ2 * np.radians(39.15) * J)),
                ("adversarial (FP64 worst)", worst_all[(8, "outline")][2])]:
    # add a genuine off-manifold perturbation of size ~8e-6 (as in the outline)
    S = rng.standard_normal((d, d)); S = 0.5 * (S + S.T); S /= np.linalg.norm(S)
    X0p = X0 @ (np.eye(d) + 0.5 * 8.0e-6 * S)
    for sn, sc in SCHED.items():
        k64, X64, _, _ = run(X0p, sc)
        k32, X32, _, _ = run(X0p, sc, dtype=np.float32)
        X32d = X32.astype(np.float64)
        G = X32d.T @ X32d - np.eye(d)
        G64 = X64.T @ X64 - np.eye(d)
        print(f"{lab:26s} {sn:8s}: FP64 exit {k64} (final ||X^T X - I||_F = {np.linalg.norm(G64):.2e});"
              f" FP32 exit {k32}, final ||X^T X - I||_F = {np.linalg.norm(G):.2e},"
              f" op = {np.linalg.norm(G, 2):.2e}, max|.| = {np.max(np.abs(G)):.2e},"
              f" decoded = I: {bool(np.allclose(np.round(X32d), np.eye(d)))}")

# ------------------------------------------------------------------- empirical cost of large constant steps
print("\n=== empirical worst exit step for constant h (d = 8; 1-plane boundary + 200 random boundary directions) ===")
d = 8
J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1 / SQ2, -1 / SQ2
states = [boundary_state(J)] + [boundary_state(rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3]))
                                for t in range(200)]
states = [x for x in states if x is not None]
for h in [0.0025, 0.007, 0.0113, 0.045, 0.0624]:
    ks = [run(X0, [(10 ** 6, h)])[0] for X0 in states]
    print(f"h = {h:.4f}: worst exit step {max(ks)} (1-plane boundary: {ks[0]})")
