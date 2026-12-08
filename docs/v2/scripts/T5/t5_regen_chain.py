# T5: closing the M0-regen induction with the chapter-2 certified recursion (Proposition 2.14 / Theorem 2.15).
# Theorem 2.8 of chapter 2 ASSUMES delta_perp(X_n^w) <= delta_inv at every write.  For M0-regen in exact arithmetic the
# write W_n is orthogonal, so delta_perp(X_{n-1} W_n) = delta_perp(X_{n-1}) = Gram defect at the previous exit.
# This script re-evaluates the chapter-2 recursion (same formulas, interval arithmetic with outward rounding, upper
# endpoints carried) from the M0-regen start (s_acc, 0.960, delta_inv, delta_inv) with the 3-shell schedule and prints
# the certified Gram-defect bounds (delta_K, delta'_K) at the certified exit step K.  The chain closes iff
# delta_K <= delta_inv and delta'_K <= delta_inv (then the next regeneration starts from a state dominated by the same
# initial value, and the recursion is monotone).  With a per-step perturbation budget beta (floating point), the same
# test is repeated; this shows how small beta must be for the CHAIN (not only for one regeneration) to close.
# Two further sections: (a) a tail bound covering every beta <= 9e-6 (monotonicity in beta), and (b) the certified
# write-noise radius delta_adm(d, tau) rounded DOWN, for d = 6, 8, 16 and tau = 0.413, 0.01, 1e-4.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import iv, mpf

iv.dps = 40
TWO = iv.mpf(2)
SQ2 = iv.sqrt(TWO)
MU = iv.mpf(8)
D_IN, DINV = iv.mpf('0.960'), iv.mpf('1e-5')


def up(x):
    return iv.mpf(x.b)


def gam(S):  # chapter-1 lower bound on the radial force, gamma(s) = g(s/sqrt2)
    ph = S / SQ2
    return SQ2 * (iv.cos(ph) ** 3 * iv.sin(ph) - ph * iv.sin(ph) ** 2)


def eps4(d, dl):
    M = iv.sqrt(1 + dl)
    eta = dl / (1 + iv.sqrt(1 - dl))
    return iv.sqrt(iv.mpf(d)) * (1 + M + M ** 2 + M ** 3) * eta


def step(S, D, dl, dl2, h, beta):
    """one step of the chapter-2 recursion (Proposition 2.14), upper endpoints carried"""
    assert (h * MU).b < 0.5
    f = up(dl / (1 + iv.sqrt(1 - dl2)))
    e = up(dl2 / (1 + iv.sqrt(1 - dl2)))
    M = up(iv.sqrt(1 + dl2))
    m = iv.mpf(min(up(S * S).b, up(D / 2).b))
    a = up(h * MU * iv.sqrt(m))
    o = up(4 * h * MU * M ** 3 * f)
    nA = up(a + o)
    th = up(nA / SQ2)
    T2op = up(iv.sqrt(1 + th ** 4 / 4))
    t = up(nA ** 3 / 12)
    x = e * T2op
    assert x.b < 1
    p = up((f / e) * (-iv.log(1 - x)))
    q = S * S - 2 * h * MU * S * gam(S) + h * h * MU * MU * m
    ideal = up(iv.sqrt(iv.mpf(max(q.b, mpf(0)))))
    dist = up(t + o + p + beta)
    S1 = up(ideal + dist)
    D1 = iv.mpf(min(up((iv.sqrt(D) + SQ2 * dist) ** 2).b, up(2 * S1 * S1).b))
    dY = up(T2op ** 2 * dl + nA ** 4 / (8 * SQ2))
    d2Y = up(T2op ** 2 * dl2 + th ** 4 / 4)
    assert (1 + d2Y).b < 3
    dl1 = up(dY * d2Y * (3 + d2Y) / 4 + beta)
    dl21 = up(d2Y * d2Y * (3 + d2Y) / 4 + beta)
    return S1, D1, dl1, dl21


SCHED = [(10, '0.007'), (14, '0.015'), (9, '0.045')]


def h_of(k):
    acc = 0
    for n, hh in SCHED:
        acc += n
        if k < acc:
            return iv.mpf(hh)
    return iv.mpf(SCHED[-1][1])


def run(S0, D_target, beta, kmax=400):
    S, D, dl, dl2 = iv.mpf(S0), D_IN, DINV, DINV
    beta = iv.mpf(beta)
    worst_dl = (dl.b, dl2.b)
    for k in range(kmax + 1):
        if up(2 * S * S + eps4(16, dl)).b <= D_target.b:
            return k, S.b, dl.b, dl2.b, worst_dl
        S, D, dl, dl2 = step(S, D, dl, dl2, h_of(k), beta)
        worst_dl = (max(worst_dl[0], dl.b), max(worst_dl[1], dl2.b))
    return None, S.b, dl.b, dl2.b, worst_dl


S_ACC = '0.692763'  # chapter 2: s_acc = sqrt((0.960 - 2 eps4(16, 1e-5))/2) = 0.692763 (rounded up below 1e-6)
print("M0-regen chain check (3-shell schedule, mu = 8, m = 1, delta_inv = 1e-5, eps4 at d = 16):")
print("  start (S, D, delta, delta') = (s_acc, 0.960, delta_inv, delta_inv); exit when 2 S^2 + eps4(16, delta) <= target")
for target in ('0.413', '0.01', '0.0001'):
    for beta in ('0', '1e-7', '1e-6', '5e-6', '9e-6', '1e-5'):
        K, SK, dK, d2K, wd = run(S_ACC, iv.mpf(target), beta)
        ok = (K is not None) and dK <= DINV.a and d2K <= DINV.a
        rem = max(dK, d2K) - mpf(beta)  # certified excess of the exit Gram defect over beta
        print(f"  target {target:5s} beta={beta:5s}: certified exit K = {K}, S_K <= {float(SK):.6f}, "
              f"Gram defects at exit <= ({float(dK):.3e}, {float(d2K):.3e}); excess over beta <= {float(rem):.3e}; "
              f"max over steps ({float(wd[0]):.3e}, {float(wd[1]):.3e}); chain closes (both <= delta_inv): {ok}")

# Tail bound: for 0 <= beta <= beta_max the recursion is monotone in beta at every fixed step (chapter 2, Prop. 2.14),
# so the certified exit step lies in [K(0), K(beta_max)] and the exit Gram defect for any such beta is at most
# beta_max + max_{k >= K(0)} (Gram defect_k(beta_max) - beta_max); the second term is printed below.
print("tail bound at beta_max = 9e-6: max over steps K(0) <= k <= 40 of (Gram defect_k - beta_max)")
for target in ('0.413', '0.01', '0.0001'):
    K0 = run(S_ACC, iv.mpf(target), '0')[0]
    S, D, dl, dl2 = iv.mpf(S_ACC), D_IN, DINV, DINV
    bm = iv.mpf('9e-6')
    tail = mpf(0)
    for k in range(41):
        if k >= K0:
            tail = max(tail, max(dl.b, dl2.b) - mpf('9e-6'))
        S, D, dl, dl2 = step(S, D, dl, dl2, h_of(k), bm)
    print(f"  target {target:6s}: K(0) = {K0}, tail excess <= {float(tail):.3e}")

# Certified write-noise radius delta_adm(d, tau) = s_acc(d) - s_fwd(tau + eps4(d)), with chapter 2's conventions
# s_acc = sqrt((0.960 - 2 eps4)/2) and s_fwd(D) = asin(sqrt(D))/sqrt2.  Evaluated with 50-digit mpmath (asin has no
# interval version) and a margin of 1e-40 subtracted; the 6-decimal value is rounded DOWN (this is the value usable as a
# sufficient condition; a rounded-to-nearest display may exceed it by one unit).
from mpmath import mp
mp.dps = 50
print("certified delta_adm(d, tau) (lower bound; 6-decimal value rounded down):")
for d in (6, 8, 16):
    M = mp.sqrt(1 + mp.mpf('1e-5'))
    e = mp.sqrt(d) * (1 + M + M ** 2 + M ** 3) * mp.mpf('1e-5') / (1 + mp.sqrt(1 - mp.mpf('1e-5')))
    sacc = mp.sqrt((mp.mpf('0.960') - 2 * e) / 2)
    row = []
    for tau in ('0.413', '0.01', '0.0001'):
        lo = sacc - mp.asin(mp.sqrt(mp.mpf(tau) + e)) / mp.sqrt(2) - mp.mpf('1e-40')
        row.append(f"tau={tau}: {float(lo):.8f} -> {int(lo * 10**6) / 10**6:.6f}")
    print(f"  d={d:2d} (eps4 = {float(e):.6e}): " + "; ".join(row))
