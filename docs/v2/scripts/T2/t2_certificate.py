"""Chapter 2, Theorem 2.12 (certified worst-case step count of the oracle-free T2+NS regeneration).

Certified recursion (exact arithmetic + explicit off-manifold bookkeeping + optional per-step budget beta):
  state bounds  S_k >= d_F(Q_k, P),  D_k >= Delta4(Q_k),  dl_k >= ||X_k^T X_k - I||_F,  dl2_k >= ||.||_op
  Psi_h(S)   = sqrt(S^2 - 2 h mu S Rlow(S) + h^2 mu^2 min(S^2, D/2))             (ideal geodesic step)
  o_k        = 4 h mu M^3 f_k            (generator computed from X_k instead of Q_k)
  t_k        = ||A_k||_F^3 / 12          (T2 polar-angle distortion)
  p_k        = (f_k/e_k)(-ln(1 - e_k ||T2||_op))  (off-manifold polar distortion)
  S_{k+1}    = Psi_h(S_k) + t_k + o_k + p_k + beta
  D_{k+1}    = min((sqrt(D_k) + sqrt2 (t_k + o_k + p_k + beta))^2, 2 S_{k+1}^2)
  dl_{k+1}   = NS^m( ||T2||^2 dl_k + ||A||_F^4/(8 sqrt2),  ||T2||^2 dl2_k + ||A||_op^4/4 ) + beta_dl
Exit is certified at the first k with  2 S_k^2 + eps4(d, dl_k) <= 0.413.
Rlow = g(s/sqrt2) (proved, chapter 1)  or  Rcp(s) = sin(2 sqrt2 s)/(2 sqrt2) (conjectural, numerically supported).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from t2lib import SQ2, gs, Rcp, Gam, constants, eps4, s_fwd, s_rev

C = constants()
MU = 8.0
D_IN, D_OUT, DINV = 0.960, 0.413, 1e-5


def ns_defect(dF, dop, m):
    for _ in range(m):
        dF, dop = 0.25 * dF * dop * (3 + dop), 0.25 * dop * dop * (3 + dop)
    return dF, dop


def step_bound(S, D, dl, dl2, h, mu=MU, Rlow=gs, beta=0.0, beta_dl=0.0, m=1):
    assert h * mu < 0.5, "monotonicity of Psi_h proved only for h mu < 1/2"
    f = dl / (1 + np.sqrt(1 - dl2))           # ||H - I||_F
    e = dl2 / (1 + np.sqrt(1 - dl2))          # ||H - I||_op
    M = np.sqrt(1 + dl2)                      # ||X||_op
    gmin = min(S * S, D / 2)
    a = h * mu * np.sqrt(gmin)                # ||A_hat||_F bound
    o = 4 * h * mu * M ** 3 * f
    nA = a + o
    th = nA / SQ2                             # ||A||_op <= ||A||_F / sqrt2 (skew)
    T2op = np.sqrt(1 + th ** 4 / 4)
    t = nA ** 3 / 12
    if e * T2op >= 1:
        return np.inf, np.inf, np.inf, np.inf, {}
    p = (f / e) * (-np.log1p(-e * T2op)) if e > 0 else f * T2op
    ideal = np.sqrt(max(S * S - 2 * h * mu * S * Rlow(S) + h * h * mu * mu * gmin, 0.0))
    dist = t + o + p + beta
    S1 = ideal + dist
    D1 = min((np.sqrt(D) + SQ2 * dist) ** 2, 2 * S1 * S1)   # sqrt(Delta4) is sqrt2-Lipschitz (Lemma 2.6)
    dY = T2op ** 2 * dl + nA ** 4 / (8 * SQ2)
    d2Y = T2op ** 2 * dl2 + th ** 4 / 4
    if not (1 + d2Y < 3 and np.isfinite(S1)) or S1 > C['s_crit']:
        return np.inf, np.inf, np.inf, np.inf, {}      # bound lost (start outside the certified region)
    dl1, dl21 = ns_defect(dY, d2Y, m)
    return S1, D1, dl1 + beta_dl, dl21 + beta_dl, dict(ideal=ideal, t=t, o=o, p=p)


def run(hfun, S0=None, D0=D_IN, dl0=DINV, d=16, Rlow=gs, beta=0.0, beta_dl=0.0, m=1, kmax=20000,
        target_D=D_OUT, stop_S=None, record=False):
    """returns (k_exit, S_k list). k_exit = first k with 2 S_k^2 + eps4(d, dl_k) <= target_D
       (or S_k <= stop_S if given)."""
    S = C['s_in'] if S0 is None else S0
    D, dl, dl2 = D0, dl0, dl0
    hist = [(S, D, dl)]
    for k in range(kmax + 1):
        done = (S <= stop_S) if stop_S is not None else (2 * S * S + eps4(d, dl) <= target_D)
        if done:
            return k, hist
        h = hfun(k)
        S, D, dl, dl2, _ = step_bound(S, D, dl, dl2, h, Rlow=Rlow, beta=beta, beta_dl=beta_dl, m=m)
        if not np.isfinite(S):
            return None, hist
        if record:
            hist.append((S, D, dl))
    return None, hist


def sched_fn(sched):
    bounds = np.cumsum([n for n, _ in sched])

    def hf(k):
        for b, (n, h) in zip(bounds, sched):
            if k < b:
                return h
        return sched[-1][1]
    return hf


def S_after(sched, **kw):
    """apply a fixed step schedule, return S after each shell and the exit status."""
    S, D, dl, dl2 = C['s_in'], D_IN, DINV, DINV
    out = []
    k = 0
    exit_k = None
    for n, h in sched:
        for i in range(n):
            if exit_k is None and 2 * S * S + eps4(16, dl) <= D_OUT:
                exit_k = k
            S, D, dl, dl2, _ = step_bound(S, D, dl, dl2, h, **kw)
            k += 1
        out.append(S)
    if exit_k is None and 2 * S * S + eps4(16, dl) <= D_OUT:
        exit_k = k
    return out, exit_k, S


print("=== constants (d = 16, delta_inv = 1e-5, mu = 8) ===")
print(f"s_in = {C['s_in']:.6f}; exit guaranteed once S <= {C['s_exit_conv']:.6f}; eps4 = {C['eps4']:.4e}")
print(f"monotonicity of Psi_h needs h mu < 1/2  ->  h < {0.5/MU:.4f}")

# ------------------------------------------------------------- (A) the outline's schedule
print("\n=== (A) outline schedule h = (0.0025 x 241, 0.020 x 58, 0.045 x 10), m = 1 ===")
for lab, Rlow in [("proved  R >= g", gs), ("conject. R >= Rcp", Rcp)]:
    for sched in [[(241, 0.0025), (58, 0.020), (10, 0.045)], [(241, 0.0025), (58, 0.020), (9, 0.035)]]:
        shellS, kx, Sfin = S_after(sched, Rlow=Rlow)
        print(f"[{lab}] {sched}: S after shells = {[round(float(x), 6) for x in shellS]};"
              f" certified exit by step {kx}  ({'CERTIFIED' if kx is not None else 'NOT certified'})")

for beta in [1e-6, 1e-5]:
    shellS, kx, Sfin = S_after([(241, 0.0025), (58, 0.020), (10, 0.045)], beta=beta, beta_dl=beta)
    print(f"[proved, beta={beta:.0e}] outline schedule: certified exit by step {kx}")

# per-shell decrease at the top with h = 0.0025: how many steps does shell 1 need to reach a level?
print("\nsteps of constant h from s_in to level L (proved bound):")
for h in [0.0025, 0.004, 0.006, 0.008]:
    row = []
    for L in [0.9, 0.8, 0.7, 0.6, C['s_exit_conv']]:
        k, _ = run(lambda k: h, stop_S=L)
        row.append(k)
    print(f"  h = {h:.4f}: levels (0.9, 0.8, 0.7, 0.6, 0.454379) reached after {row}")

# ------------------------------------------------------------- (B) greedy optimal variable step
print("\n=== (B) greedy step-size choice (minimises S_(k+1) at every step; near-optimal variable schedule) ===")
hgrid = np.concatenate([np.linspace(0.0005, 0.0624, 1239)])


def greedy(Rlow=gs, beta=0.0, d=16, S0=None, stop_S=None, kmax=2000):
    S = C['s_in'] if S0 is None else S0
    D, dl, dl2 = D_IN, DINV, DINV
    hs = []
    for k in range(kmax):
        if (stop_S is not None and S <= stop_S) or (stop_S is None and 2 * S * S + eps4(d, dl) <= D_OUT):
            return k, hs
        best = None
        for h in hgrid:
            r = step_bound(S, D, dl, dl2, h, Rlow=Rlow, beta=beta)
            if best is None or r[0] < best[0][0]:
                best = (r, h)
        (S, D, dl, dl2, _), h = best
        hs.append(h)
    return None, hs


for lab, Rlow in [("proved  R >= g", gs), ("conject. R >= Rcp", Rcp)]:
    k, hs = greedy(Rlow=Rlow)
    hs = np.array(hs)
    print(f"[{lab}] greedy certified count = {k};  h used: first {hs[0]:.4f}, after 25% {hs[len(hs)//4]:.4f},"
          f" 50% {hs[len(hs)//2]:.4f}, last {hs[-1]:.4f}")

# ------------------------------------------------------------- (C) best constant-h and 3-shell schedules
print("\n=== (C) best constant-h and best 3-shell schedules (proved bound) ===")


def count_const(h, Rlow=gs, **kw):
    k, _ = run(lambda k: h, Rlow=Rlow, **kw)
    return k


for lab, Rlow in [("proved", gs), ("conjectural", Rcp)]:
    best = min(((count_const(h, Rlow), h) for h in np.linspace(0.001, 0.0124, 115)),
               key=lambda x: (x[0] if x[0] is not None else 10 ** 9))
    print(f"[{lab}] best single h = {best[1]:.4f}: {best[0]} steps")


def three_shell(Rlow=gs, h1s=None, h2s=None, h3s=None):
    """shell j uses h_j; switch when the certified S drops below the level where h_{j+1} is better.
       Here: brute force over (h1,h2,h3) and over switch steps n1, n2 (greedy-in-S switching)."""
    best = (10 ** 9, None)
    for h1 in h1s:
        # trajectory of shell 1
        S, D, dl, dl2 = C['s_in'], D_IN, DINV, DINV
        traj1 = [(S, D, dl, dl2)]
        for k in range(1200):
            S, D, dl, dl2, _ = step_bound(S, D, dl, dl2, h1, Rlow=Rlow)
            traj1.append((S, D, dl, dl2))
            if 2 * S * S + eps4(16, dl) <= D_OUT:
                break
        for h2 in h2s:
            for h3 in h3s:
                # choose n1 minimal such that remaining (h2 then h3) count is minimal: scan n1
                for n1 in range(0, len(traj1), 2):
                    S, D, dl, dl2 = traj1[n1]
                    if 2 * S * S + eps4(16, dl) <= D_OUT:
                        tot = n1
                        if tot < best[0]:
                            best = (tot, (h1, n1, h2, 0, h3, 0))
                        break
                    # shell 2 then shell 3: switch to h3 when it gives a smaller next S
                    k2 = 0
                    ok = True
                    S2 = (S, D, dl, dl2)
                    n2 = 0
                    while True:
                        Sx, Dx, dlx, dl2x = S2
                        if 2 * Sx * Sx + eps4(16, dlx) <= D_OUT:
                            n3 = 0
                            break
                        r2 = step_bound(Sx, Dx, dlx, dl2x, h2, Rlow=Rlow)
                        r3 = step_bound(Sx, Dx, dlx, dl2x, h3, Rlow=Rlow)
                        if r3[0] < r2[0]:
                            # shell 3 from here
                            n3 = 0
                            S3 = S2
                            while 2 * S3[0] ** 2 + eps4(16, S3[2]) > D_OUT and n3 < 500:
                                S3 = step_bound(*S3, h3, Rlow=Rlow)[:4]
                                n3 += 1
                            break
                        if r2[0] >= Sx or n2 > 1500:
                            ok = False
                            break
                        S2 = r2[:4]
                        n2 += 1
                    if ok:
                        tot = n1 + n2 + n3
                        if tot < best[0]:
                            best = (tot, (h1, n1, h2, n2, h3, n3))
    return best


for lab, Rlow in [("proved", gs), ("conjectural", Rcp)]:
    b = three_shell(Rlow=Rlow, h1s=[0.003, 0.004, 0.005, 0.006, 0.007, 0.008],
                    h2s=[0.010, 0.015, 0.020, 0.025, 0.030], h3s=[0.035, 0.045, 0.055, 0.062])
    h1, n1, h2, n2, h3, n3 = b[1]
    print(f"[{lab}] best 3-shell: h = ({h1}, {h2}, {h3}), counts {n1}+{n2}+{n3} = {b[0]}")
    shellS, kx, _ = S_after([(n1, h1), (n2, h2), (n3, h3)], Rlow=Rlow)
    print(f"      re-check by fixed-index schedule: S after shells = {[round(float(x), 6) for x in shellS]},"
          f" certified exit by step {kx}")

# ------------------------------------------------------------- (D) robustness: rounding budget, d, m
print("\n=== (D) robustness of the certified 3-shell count (proved bound) ===")
b = three_shell(Rlow=gs, h1s=[0.005, 0.006, 0.007], h2s=[0.015, 0.020, 0.025], h3s=[0.045, 0.055, 0.062])
h1, n1, h2, n2, h3, n3 = b[1]
sched = [(n1, h1), (n2, h2), (n3, h3)]
for beta in [0.0, 1e-12, 1e-8, 1e-6, 1e-5]:
    _, kx, _ = S_after(sched, beta=beta, beta_dl=beta)
    kg, _ = run(sched_fn(sched), beta=beta, beta_dl=beta)
    print(f"beta = {beta:.0e}: schedule {sched} certified exit by step {kx};"
          f" continuing with the last h: certified exit by step {kg}")
for m in [1, 2]:
    _, kx, _ = S_after(sched, m=m)
    print(f"m = {m} NS sweeps: certified exit by step {kx}")

# ------------------------------------------------------------- (E) other start radii (reading of s_3pl)
print("\n=== (E) readings of the outline's 's_3pl -> s_opt: 219', 's_3pl -> 0.4936: 221' ===")
cands = {"s_in=0.968339": C['s_in'], "s_crit-1e-3": C['s_crit'] - 1e-3, "0.95": 0.95, "0.90": 0.90,
         "3-plane boundary (sqrt6*17.23deg)": np.sqrt(6) * np.radians(17.23)}
outline = sched_fn([(241, 0.0025), (58, 0.020), (10, 0.045)])
for lab, s0 in cands.items():
    r = []
    for L in [C['s_opt'], 0.4936]:
        kg, _ = run(outline, S0=s0, stop_S=L)
        kc, _ = run(outline, S0=s0, stop_S=L, Rlow=Rcp)
        r.append((kg, kc))
    print(f"start {lab:36s}: outline schedule -> s_opt: proved {r[0][0]}, conj {r[0][1]};"
          f" -> 0.4936: proved {r[1][0]}, conj {r[1][1]}")

# ------------------------------------------------------------- (F) facts used by the protocol theorem
print("\n=== (F) envelope monotonicity, protocol starts, write-ready threshold ===")
for lab, sched in [("3-shell", [(10, 0.007), (14, 0.015), (9, 0.045)]),
                   ("outline", [(241, 0.0025), (58, 0.020), (10, 0.045)])]:
    k, hist = run(sched_fn(sched), record=True)
    Ss = np.array([x[0] for x in hist])
    print(f"{lab}: envelope S_k non-increasing up to exit: {bool(np.all(np.diff(Ss) <= 0))};"
          f" S_0..S_3 = {np.round(Ss[:4], 6).tolist()}; S at exit = {Ss[-1]:.6f} (k = {k})")
sched3 = sched_fn([(10, 0.007), (14, 0.015), (9, 0.045)])
for S0, lab in [(C['s_in'], "s_in"), (C['s_acc'], "s_acc (admissible writes)")]:
    for Dw in [0.413, 0.01]:
        k, _ = run(sched3, S0=S0, target_D=Dw)
        ko, _ = run(sched_fn([(241, 0.0025), (58, 0.020), (10, 0.045)]), S0=S0, target_D=Dw)
        print(f"start {lab:26s} -> Delta4 <= {Dw}: certified steps 3-shell {k}, outline schedule {ko}")
print(f"load limit for the whole gate region: Gam(s_in) = {Gam(C['s_in']):.6f};"
      f" exit reachable under load iff eps < Gam(0.454379) = {Gam(C['s_exit_conv']):.6f}")
# additive form of the one-step bound: second-order remainder vanishes on coordinate planes
print("one-step bound in additive form at the entry radius (proved, h = 0.0025, D = 0.96):")
S, h = C['s_in'], 0.0025
b = h * MU * gs(S)
c2 = h * h * MU * MU * min(S * S, 0.96 / 2)
print(f"   decrease h mu g = {b:.6f}; remainder <= h^2 mu^2 (min(s^2,D/2) - g^2)/(2 s (1 - h mu)) ="
      f" {(c2 - b*b)/(2*S*(1-h*MU)):.6f}; net certified decrease = {S - np.sqrt(S*S - 2*S*b + c2):.6f}")

# ------------------------------------------------------------- (G) tolerated per-step perturbation (precision)
print("\n=== (G) largest per-step perturbation beta (added to S and to the Gram defect) keeping a certificate ===")
for lab, sched in [("3-shell", [(10, 0.007), (14, 0.015), (9, 0.045)]),
                   ("outline", [(241, 0.0025), (58, 0.020), (10, 0.045)])]:
    lo, hi = 0.0, 1e-2
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        k, _ = run(sched_fn(sched), beta=mid, beta_dl=mid, kmax=3000)
        if k is not None:
            lo = mid
        else:
            hi = mid
    k, _ = run(sched_fn(sched), beta=0.5 * lo, beta_dl=0.5 * lo, kmax=3000)
    print(f"{lab}: certificate survives any beta < {lo:.3e} (~2^{np.log2(lo):.1f});"
          f" with beta = {0.5*lo:.2e} the certified count is {k}")
print(f"loads: Gam(s_acc = {C['s_acc']:.6f}) = {Gam(C['s_acc']):.6f}; Gam(s_in) = {Gam(C['s_in']):.6f}")
