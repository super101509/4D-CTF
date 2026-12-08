"""Second referee check script for chapter 2 (resumed referee run).  Independent of t2lib.py and of the other
t2r_* scripts (the interval recursion of Proposition 2.14 is re-typed here from the printed formulas).

  (A) Remark 2.19: certified step counts of the v2.0 schedule from the equiangular 3-plane gate radius
      s_3pl = sqrt6 * theta, for theta = 17.224951 deg (chapter 1, Corollary 1.19(v)) and theta = 17.23 deg
      (v2.0 Sec. 10.2 item 4), to the levels S <= s_opt and S <= 0.4936, under the proved lower bound gamma and under
      Conjecture 2.16 (R >= R_cp).  Interval arithmetic (mpmath iv, 40 digits, upper endpoints carried).
  (B) Corollary 2.9, discrete variant: certified number of T2+NS steps K that brings the envelope from
      (S, D, delta, delta') = (r* + delta_max, 2 (r* + delta_max)^2, delta_inv, delta_inv) down to S_K <= r*, for the
      (r*, delta_max) pairs of the chapter's table, with the 3-shell schedule and with constant h = 0.0113; the final
      Gram-defect bound is reported (it must be <= delta_inv for the next write to pass the gate).
  (C) Low-precision storage: fraction of exactly orthogonal states Q = P exp(s Omega_hat) (Haar directions,
      random signed permutation P) whose FP16 / BF16 rounding still satisfies ||X^T X - I||_F <= delta_inv = 1e-5,
      as a function of the radius s (s = 0 means the crystal point itself).  Tests the claim that the entry gate
      rejects "every" FP16/BF16-stored post-write state.
Run: OMP_NUM_THREADS=1 python3 -I t2r_checks2.py   (prints only; a few seconds)
"""
import numpy as np
from scipy.linalg import expm
from mpmath import iv, mp, mpf, asin, sqrt as msqrt, pi as mpi

iv.dps = 40
mp.dps = 40
SQ2 = iv.sqrt(iv.mpf(2))
MU = iv.mpf(8)
DINV = mpf('1e-5')


def hi(x):
    return mp.make_mpf(x._mpi_[1])


def lo_(x):
    return mp.make_mpf(x._mpi_[0])


def U(x):
    return iv.mpf(hi(x))


def gam(S):
    ph = S / SQ2
    return SQ2 * (iv.cos(ph) ** 3 * iv.sin(ph) - ph * iv.sin(ph) ** 2)


def rcp(S):
    return iv.sin(2 * SQ2 * S) / (2 * SQ2)


def one_step(S, D, dl, dl2, h, R):
    assert hi(h * MU) < 0.5
    f = U(dl / (1 + iv.sqrt(1 - dl2)))
    e = U(dl2 / (1 + iv.sqrt(1 - dl2)))
    M = U(iv.sqrt(1 + dl2))
    mm = iv.mpf(min(hi(S * S), hi(D / 2)))
    o = U(4 * h * MU * M ** 3 * f)
    n = U(h * MU * iv.sqrt(mm) + o)
    th = U(n / SQ2)
    tau = U(iv.sqrt(1 + th ** 4 / 4))
    t = U(n ** 3 / 12)
    assert hi(e * tau) < 1
    p = U((f / e) * (-iv.log(1 - e * tau)))
    q = U(S * S - 2 * h * MU * S * R(S) + h * h * MU * MU * mm)
    Psi = iv.sqrt(iv.mpf(max(hi(q), mpf(0))))
    dist = U(t + o + p)
    S1 = U(Psi + dist)
    D1 = iv.mpf(min(hi((iv.sqrt(D) + SQ2 * dist) ** 2), hi(2 * S1 * S1)))
    dY = U(tau ** 2 * dl + n ** 4 / (8 * SQ2))
    dY2 = U(tau ** 2 * dl2 + th ** 4 / 4)
    assert hi(1 + dY2) < 3
    dY, dY2 = U(dY * dY2 * (3 + dY2) / 4), U(dY2 * dY2 * (3 + dY2) / 4)
    return S1, D1, dY, dY2


def sched_h(sched, k):
    acc = 0
    for n, h in sched:
        acc += n
        if k < acc:
            return iv.mpf(h)
    return iv.mpf(sched[-1][1])


# gamma > 0 certified below S_CRIT_LO (bisection, interval evaluation)
lo, hc = iv.mpf('0.98'), iv.mpf('0.99')
for _ in range(80):
    mid = U((lo + hc) / 2)
    if lo_(gam(mid)) > 0:
        lo = mid
    else:
        hc = mid
S_CRIT_LO = lo_(lo)


def run_to_level(sched, S0, D0, level, R=gam, kmax=600):
    """first k with S_k <= level (envelope of Proposition 2.14); returns (k, final Gram-defect bounds) or None."""
    S, D, dl, dl2 = U(iv.mpf(S0)), U(iv.mpf(D0)), iv.mpf(DINV), iv.mpf(DINV)
    level = iv.mpf(level)
    for k in range(kmax + 1):
        if hi(S) <= lo_(level):
            return k, hi(dl), hi(dl2)
        if hi(S) > S_CRIT_LO:
            return None
        S, D, dl, dl2 = one_step(S, D, dl, dl2, sched_h(sched, k), R)
    return None


V20 = [(241, 0.0025), (58, 0.020), (10, 0.045)]
SH3 = [(10, 0.007), (14, 0.015), (9, 0.045)]
CONST = [(10 ** 6, 0.0113)]

# s_opt: maximiser of Gamma (golden-section on the point function, then rounded down: a smaller level is safer)
mp.dps = 40
g = lambda s: 2 * (mp.cos(s / mp.sqrt(2)) ** 3 * mp.sin(s / mp.sqrt(2)) - s / mp.sqrt(2) * mp.sin(s / mp.sqrt(2)) ** 2)
a, b = mpf('0.4'), mpf('0.7')
for _ in range(200):
    c1, c2 = a + (b - a) * (3 - msqrt(5)) / 2, b - (b - a) * (3 - msqrt(5)) / 2
    if g(c1) < g(c2):
        a = c1
    else:
        b = c2
S_OPT = (a + b) / 2
print(f"s_opt = {mp.nstr(S_OPT, 12)};  gamma > 0 certified on (0, {mp.nstr(S_CRIT_LO, 12)}]")

print("\n=== (A) Remark 2.19: v2.0 schedule from the equiangular 3-plane gate radius s_3pl = sqrt6 * theta ===")
for th_deg in ['17.224951', '17.23']:
    s0 = msqrt(6) * mpf(th_deg) * mpi / 180
    row = []
    for R, lab in [(gam, "proved"), (rcp, "conj. 2.16")]:
        out = []
        for L in [S_OPT, mpf('0.4936')]:
            r = run_to_level(V20, s0, '0.960', L, R=R)
            out.append(r[0] if r else None)
        row.append(f"{lab}: -> s_opt {out[0]}, -> 0.4936 {out[1]}")
    print(f"theta = {th_deg} deg, s_3pl = {mp.nstr(s0, 8)}: " + ";  ".join(row))

print("\n=== (B) Corollary 2.9, discrete variant: steps from r*+delta_max down to r* (D_0 = 2 (r*+delta)^2) ===")
for rstar, dmax in [('0.1', '0.3'), ('0.3', '0.5'), ('0.4936', '0.1992'), ('0.2', '0.7'), ('0.4', '0.55')]:
    s0 = mpf(rstar) + mpf(dmax)
    D0 = min(2 * s0 * s0, mpf('3.9'))
    parts = []
    for sched, lab in [(SH3, "3-shell"), (CONST, "h = 0.0113")]:
        r = run_to_level(sched, s0, D0, mpf(rstar))
        if r is None:
            parts.append(f"{lab}: no certificate")
        else:
            parts.append(f"{lab}: K = {r[0]} (final Gram-defect bounds {mp.nstr(r[1], 3)}, {mp.nstr(r[2], 3)})")
    print(f"(r*, delta_max) = ({rstar}, {dmax}): " + ";  ".join(parts))

print("\n=== (C) low-precision storage: fraction of states with dperp_F <= 1e-5 after rounding ===")
rng = np.random.default_rng(2024)


def to_bf16(X):
    b = np.ascontiguousarray(X, dtype=np.float32).view(np.uint32).astype(np.uint64)
    b = ((b + 0x7FFF + ((b >> 16) & 1)) & 0xFFFF0000).astype(np.uint32)
    return b.view(np.float32)


def dperp(X):
    X = np.asarray(X, dtype=np.float64)
    return np.linalg.norm(X.T @ X - np.eye(X.shape[0]))


def rand_signed_perm(d):
    P = np.zeros((d, d))
    P[rng.permutation(d), np.arange(d)] = rng.choice([-1.0, 1.0], size=d)
    if np.linalg.det(P) < 0:
        P[:, 0] *= -1
    return P


for d in [8, 16]:
    for s in [0.0, 1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 1e-2, 5e-2]:
        res = {}
        for fmt, cast in [("FP16", lambda X: X.astype(np.float16)), ("BF16", to_bf16)]:
            vals = []
            for i in range(40):
                A = rng.standard_normal((d, d)); A = A - A.T; A /= np.linalg.norm(A)
                Q = rand_signed_perm(d) @ expm(s * A)
                vals.append(dperp(cast(Q)))
            vals = np.array(vals)
            res[fmt] = (np.mean(vals <= 1e-5), vals.min(), vals.max())
        print(f"d={d:2d} s={s:<7g}: " + ";  ".join(
            f"{k} pass {100 * v[0]:5.1f}% (dperp in [{v[1]:.2e}, {v[2]:.2e}])" for k, v in res.items()))
