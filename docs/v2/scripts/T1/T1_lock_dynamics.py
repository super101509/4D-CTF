"""Chapter 1, script (e): dynamics checks of the lock theorem (Theorem 1.8), the uniqueness theorem
(Theorem 1.10) and the unloaded contraction corollary (Corollary 1.11).  mu = eta = 1.

  Part A  forward invariance of B(I, s_opt) under the worst admissible torque (outward radial, norm eps/sqrt2)
  Part B  rank-1 coupled link E = E_disc + (kappa/2)||x - U y||^2 (frozen matter): offset <= s_-(eps)
  Part C  multi-start count of equilibria inside B(I, s_+(eps))  (uniqueness)
  Part D  time-varying matter fields (rotating x(t), y(t)) : invariance + late-time offset <= s_-(eps)
  Part E  unloaded flow from the IF1 entry radius 0.968339: r(t) <= comparison solution, decoder stays I
  Part F  write-regenerate cycles (Corollary 1.12): 200 noisy writes, residual stays <= r*, decoded = target
Integrator: Lie-Euler U <- U expm(-h U^T F) (stays on SO(d) to round-off); h stated per part.
Matrix log via complex Schur form (U is normal, so the Schur form is diagonal).
Run: OMP_NUM_THREADS=1 python3 -I T1_lock_dynamics.py      (about 2-4 minutes)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # keep the script directory and the cwd free of __pycache__
import numpy as np
from scipy.linalg import expm, schur
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from T1lib import (SQ2, g, Gam, skew, unit, rand_skew, coord_plane, dF, delta4, coupled_grad, rand_signed_perm)

rng = np.random.default_rng(31)
t0 = time.time()
PHI_OPT = 0.37749011544419500881
S_OPT = SQ2 * PHI_OPT
EPS_PROV = 0.48960496045421300661
S_CRIT = 0.98778678495613746825
KINDS = ["gauss", "planes", "equal", "near_coord", "coord_multi"]


def s_minus(e):
    return brentq(lambda s: Gam(s) - e, 1e-14, S_OPT, xtol=1e-15)


def s_plus(e):
    return brentq(lambda s: Gam(s) - e, S_OPT, S_CRIT, xtol=1e-15)


def gradV(U):
    return -U @ skew(U.T @ U ** 3)


def log_skew(U):
    T, Z = schur(U.astype(complex), output="complex")
    L = np.real((Z * np.log(np.diag(T))) @ Z.conj().T)
    return 0.5 * (L - L.T)


def step(U, F, h):
    """Lie-Euler step for U' = -F (F a tangent vector at U)."""
    Xi = skew(U.T @ F)
    return U @ expm(-h * Xi)


def decoder_is_identity(U):
    d = U.shape[0]
    return np.array_equal(np.argmax(np.abs(U), axis=0), np.arange(d)) and np.all(np.diag(U) > 0)


print("=== Part A: worst admissible torque (outward radial, ||tau|| = eps/sqrt2), start on dB(I, s_opt) ===")
print(f"  s_opt = {S_OPT:.10f}, eps_prov = {EPS_PROV:.10f}; h = 0.005, T = 15, 8 starts (d = 3,4,6,8)")
h = 0.005
for eps in [0.48, 0.4895, 0.495, 0.499, 0.55]:
    worst_max, worst_final, all_dec = -np.inf, -np.inf, True
    for trial in range(8):
        d = [3, 4, 6, 8][trial % 4]
        Om = coord_plane(d) if trial < 4 else rand_skew(rng, d, KINDS[trial % 5])
        U = expm(S_OPT * Om)
        rmax = dF(U)
        for it in range(int(15 / h)):
            L = log_skew(U)
            r = np.linalg.norm(L)
            # admissible external gradient of norm eps/sqrt2 pointing INWARD, so that the flow
            # -(grad V + gE) is pushed OUTWARD with the maximal allowed strength
            gE = -(eps / SQ2) * U @ (L / r) if r > 1e-12 else 0 * U
            U = step(U, gradV(U) + gE, h)
            if it % 10 == 0:
                rmax = max(rmax, dF(U))
                all_dec &= decoder_is_identity(U)
        worst_max = max(worst_max, rmax - S_OPT)
        worst_final = max(worst_final, dF(U))
    tag = f"s_-(eps) = {s_minus(eps):.6f}" if eps < EPS_PROV else "(eps >= eps_prov: Theorem 1.8 silent)"
    print(f"  eps={eps:6.4f}: max_t r(t) - s_opt = {worst_max:+.3e}; max final r = {worst_final:.6f}; {tag};"
          f" decoder==I throughout: {all_dec}")
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part B: rank-1 coupled link, frozen matter, kappa|x||y| = eps (mu = 1); equilibrium offsets ===")
h = 0.25
for eps in [0.0125, 0.3, 0.45, 0.48, 0.4895]:
    worst_off, worst_coord = 0.0, 0.0
    for trial in range(12):
        d = [2, 3, 4, 6][trial % 4]
        if trial < 4:  # worst coordinate-plane orientation psi* = 5pi/8 (v1.1 A.7(2))
            y = np.zeros(d); y[0] = 1
            x = np.zeros(d); x[0] = np.cos(5 * np.pi / 8); x[1] = np.sin(5 * np.pi / 8)
        else:
            x, y = unit(rng.standard_normal(d)), unit(rng.standard_normal(d))
        for start in range(2):
            U = np.eye(d) if start == 0 else expm(S_OPT * (coord_plane(d) if trial % 2 else rand_skew(rng, d, "gauss")))
            for it in range(4000):
                G = coupled_grad(U, x, y, eps)
                if np.linalg.norm(G) < 1e-12:
                    break
                U = step(U, G, h)
            worst_off = max(worst_off, dF(U))
            if trial < 4:
                worst_coord = max(worst_coord, dF(U))
    print(f"  eps={eps:7.4f}: max equilibrium offset = {worst_off:.7f} (coordinate psi*=5pi/8 cases: {worst_coord:.7f})"
          f" <= s_-(eps) = {s_minus(eps):.7f};  eps/sqrt2 = {eps / SQ2:.7f}")
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part C: multi-start count of distinct equilibria inside B(I, s_+(eps)) (h = 0.4) ===")
h = 0.4
for eps in [0.3, 0.477, 0.48, 0.489]:
    sp = s_plus(eps)
    maxcount, max_off, max_steps = 0, 0.0, 0
    for pair in range(8):
        d = [3, 4, 6, 8][pair % 4]
        if pair < 2:
            y = np.zeros(d); y[0] = 1
            psi = 5 * np.pi / 8 if pair == 0 else np.pi / 2
            x = np.zeros(d); x[0] = np.cos(psi); x[1] = np.sin(psi)
        else:
            x, y = unit(rng.standard_normal(d)), unit(rng.standard_normal(d))
        ends = []
        for st in range(12):
            U = expm(rng.uniform(0.5, 0.999) * sp * rand_skew(rng, d, KINDS[st % 5]))
            for it in range(8000):
                G = coupled_grad(U, x, y, eps)
                if np.linalg.norm(G) < 1e-11:
                    break
                U = step(U, G, h)
            max_steps = max(max_steps, it)
            ends.append(U)
        reps = []
        for U in ends:
            if not any(np.linalg.norm(U - V) < 1e-6 for V in reps):
                reps.append(U)
        maxcount = max(maxcount, len(reps))
        max_off = max(max_off, max(dF(U) for U in reps))
    print(f"  eps={eps:6.4f}: s_+ = {sp:.4f}; max #distinct limits (8 orientation pairs x 12 starts) = {maxcount};"
          f" max offset = {max_off:.6f} <= s_- = {s_minus(eps):.6f}; max steps used = {max_steps}")
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part D: time-varying matter fields (x(t), y(t) rotating), start on dB(I, s_opt), h = 0.01, T = 40 ===")
h = 0.01
for eps in [0.45, 0.4895]:
    worst_max, worst_tail = -np.inf, 0.0
    for trial in range(8):
        d = [3, 4, 6, 8][trial % 4]
        R1 = expm(0.7 * h * rand_skew(rng, d, "gauss"))
        R2 = expm(1.3 * h * rand_skew(rng, d, "gauss"))
        x, y = unit(rng.standard_normal(d)), unit(rng.standard_normal(d))
        U = expm(S_OPT * (coord_plane(d) if trial % 2 == 0 else rand_skew(rng, d, "planes")))
        rmax, tail = dF(U), 0.0
        for it in range(4000):
            U = step(U, coupled_grad(U, x, y, eps), h)
            x, y = R1 @ x, R2 @ y
            if it % 10 == 0:
                rr = dF(U)
                rmax = max(rmax, rr)
                if it * h > 20:
                    tail = max(tail, rr)
        worst_max = max(worst_max, rmax - S_OPT)
        worst_tail = max(worst_tail, tail)
    print(f"  eps={eps}: max_t r(t) - s_opt = {worst_max:+.3e}; max r(t) for t in [20,40] = {worst_tail:.6f} "
          f"(s_-(eps) = {s_minus(eps):.6f})")
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part E: unloaded flow from the IF1 entry radius 0.968339 vs comparison ODE rho' = -g(rho/sqrt2) ===")
s_in = 0.968339183303125
sol = solve_ivp(lambda t, r: [-g(r[0] / SQ2)], [0, 12], [s_in], dense_output=True, rtol=1e-11, atol=1e-13)
t_bound = brentq(lambda t: sol.sol(t)[0] - np.sqrt(0.413 / 2), 0.1, 12)
h = 0.005
worst_gap, all_dec, t_exit_max = -np.inf, True, 0.0
for trial in range(12):
    d = [3, 4, 6, 8, 12, 16][trial % 6]
    Om = coord_plane(d) if trial < 3 else rand_skew(rng, d, KINDS[trial % 5])
    U = expm(s_in * Om)
    t_exit = None
    for it in range(int(12 / h)):
        U = step(U, gradV(U), h)
        if it % 10 == 0:
            t = (it + 1) * h
            worst_gap = max(worst_gap, dF(U) - sol.sol(t)[0])
            all_dec &= decoder_is_identity(U)
            if t_exit is None and delta4(U) <= 0.413:
                t_exit = t
    t_exit_max = max(t_exit_max, t_exit if t_exit is not None else np.inf)
print(f"  max_t [r(t) - rho(t)] = {worst_gap:+.3e} (<= 0 up to O(h) integration error); decoder == I throughout: {all_dec}")
print(f"  latest first-hitting time of Delta4 <= 0.413 over the 12 runs: {t_exit_max:.3f}"
      f"  (comparison-ODE bound: rho(t) <= sqrt(0.413/2) = {np.sqrt(0.413 / 2):.6f} for t >= {t_bound:.3f})")

print("\n=== Part F: write-regenerate cycles (Corollary 1.12), 200 writes each, h = 0.01 ===")
from scipy.integrate import quad
for eps, delta, rstar in [(0.0, 0.5, 0.05), (0.0125, 0.5, 0.05), (0.3, 0.3, 0.3)]:
    T_reg = quad(lambda s: SQ2 / (Gam(s) - eps), rstar, rstar + delta, epsabs=1e-12)[0]
    nsteps = int(np.ceil(T_reg / 0.01))
    worst_res, worst_post, wrong = 0.0, 0.0, 0
    for trial in range(6):
        d = [4, 6, 8][trial % 3]
        x, y = unit(rng.standard_normal(d)), unit(rng.standard_normal(d))
        P = np.eye(d)
        U = P.copy()
        for n in range(200):
            Rn = rand_signed_perm(rng, d, +1)
            Om = coord_plane(d, *rng.choice(d, 2, replace=False)) if trial < 3 else rand_skew(rng, d, KINDS[n % 5])
            W = Rn @ expm(delta * Om)          # d_F(W, Rn) = delta exactly
            U = U @ W
            P = P @ Rn
            worst_post = max(worst_post, dF(U, P))
            if not np.array_equal(np.abs(P.T @ U).argmax(axis=0), np.arange(d)):
                wrong += 1
            for it in range(nsteps):
                G = gradV(U) if eps == 0 else coupled_grad(U, x, y, eps)
                U = step(U, G, 0.01)
            worst_res = max(worst_res, dF(U, P))
    print(f"  eps={eps}, delta={delta}, r*={rstar}: regeneration time T = {T_reg:.4f} ({nsteps} steps);"
          f" max post-write d_F = {worst_post:.6f} (<= r*+delta = {rstar + delta}); max residual = {worst_res:.6f} (<= r*);"
          f" decoding errors = {wrong}/1200")
    sys.stdout.flush()
print(f"[total time {time.time() - t0:.1f}s]")
