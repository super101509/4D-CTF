"""Chapter 2, Theorem 2.15: interval-arithmetic (mpmath.iv, outward rounding) re-evaluation of the certified
recursion of Proposition 2.14, so that the certified step counts do not rest on floating-point evaluation.

Every quantity is propagated as an upper bound: the formula is evaluated on point intervals and the UPPER
endpoint of the enclosure is carried to the next step (the recursion is monotone in all its arguments).
Checked at every step:  h mu < 1/2,  e * ||T2||_op < 1,  1 + delta'_Y < 3 (NS keeps the polar factor),
S_k <= s_crit (lock inequality range) and S_k <= s_in < Voronoi radius.
Exit is certified at the first k with  2 S_k^2 + eps4(16, delta_k) <= 0.413.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import iv, mpf, floor as mfloor, ceil as mceil, log10

iv.dps = 40
TWO = iv.mpf(2)
SQ2 = iv.sqrt(TWO)
MU = iv.mpf(8)
D_IN, D_OUT, DINV = iv.mpf('0.960'), iv.mpf('0.413'), iv.mpf('1e-5')


def up(x):
    return iv.mpf(x.b)


def gam(S):                       # gamma(s) = g(s/sqrt2), chapter-1 lower bound on R
    ph = S / SQ2
    return SQ2 * (iv.cos(ph) ** 3 * iv.sin(ph) - ph * iv.sin(ph) ** 2)


def rcp(S):                       # coordinate-plane radial force (conjecture 2.16)
    return iv.sin(2 * SQ2 * S) / (2 * SQ2)


def eps4(d, dl):
    M = iv.sqrt(1 + dl)
    eta = dl / (1 + iv.sqrt(1 - dl))
    return iv.sqrt(iv.mpf(d)) * (1 + M + M ** 2 + M ** 3) * eta


# s_crit enclosure: zero of g by bisection on intervals (sign certified at the endpoints)
lo, hi = iv.mpf('0.98'), iv.mpf('0.99')
for _ in range(60):
    mid = up((lo + hi) / 2)
    if gam(mid).a > 0:
        lo = mid
    else:
        hi = mid
S_CRIT_LO = lo.a                  # gamma > 0 on (0, S_CRIT_LO] is certified only where gam(.).a > 0 was tested
# s_in = asin(sqrt(0.96))/sqrt2: certified upper bound by bisection on sin^2(sqrt2 s) - 0.96 (increasing for
# sqrt2 s < pi/2); S_IN is a point with sin^2(sqrt2 S_IN) > 0.96 certified, hence s_in < S_IN.
lo2, hi2 = iv.mpf('0.95'), iv.mpf('1.0')
for _ in range(80):
    mid = up((lo2 + hi2) / 2)
    if (iv.sin(SQ2 * mid) ** 2 - D_IN).a > 0:
        hi2 = mid
    else:
        lo2 = mid
S_IN = hi2


def step(S, D, dl, dl2, h, Rlow, beta=0):
    assert (h * MU).b < 0.5
    f = up(dl / (1 + iv.sqrt(1 - dl2)))
    e = up(dl2 / (1 + iv.sqrt(1 - dl2)))
    M = up(iv.sqrt(1 + dl2))
    m = min(up(S * S).b, up(D / 2).b)
    m = iv.mpf(m)
    a = up(h * MU * iv.sqrt(m))
    o = up(4 * h * MU * M ** 3 * f)
    nA = up(a + o)
    th = up(nA / SQ2)
    T2op = up(iv.sqrt(1 + th ** 4 / 4))
    t = up(nA ** 3 / 12)
    x = e * T2op
    assert x.b < 1
    p = up((f / e) * (-iv.log(1 - x)))
    q = S * S - 2 * h * MU * S * Rlow(S) + h * h * MU * MU * m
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


def sfwd_up(Dv):
    """certified upper bound of s_fwd(D) = asin(sqrt D)/sqrt2, 0 < D < 1 (bisection; sin^2(sqrt2 s) is
    increasing on [0, 1.1] since sqrt2 * 1.1 < pi/2)."""
    lo_, hi_ = iv.mpf('0'), iv.mpf('1.1')
    for _ in range(80):
        mid_ = up((lo_ + hi_) / 2)
        if (iv.sin(SQ2 * mid_) ** 2 - Dv).a > 0:
            hi_ = mid_
        else:
            lo_ = mid_
    return hi_


def ru(x, nd=6):
    """decimal string >= x (directed rounding up to nd decimals): used for every printed upper bound."""
    q = mpf(10) ** nd
    return f"{float(mceil(mpf(x) * q) / q):.{nd}f}"


def rd(x, nd=6):
    """decimal string <= x (directed rounding down to nd decimals): used for every printed lower bound."""
    q = mpf(10) ** nd
    return f"{float(mfloor(mpf(x) * q) / q):.{nd}f}"


def rd_sci(x, sig=4):
    """scientific-notation string <= x (x > 0), sig significant digits."""
    x = mpf(x)
    e = int(mfloor(log10(x)))
    q = mpf(10) ** (sig - 1 - e)
    return f"{float(mfloor(x * q) / q):.{sig - 1}e}"


def ru_sci(x, sig=4):
    x = mpf(x)
    e = int(mfloor(log10(x)))
    q = mpf(10) ** (sig - 1 - e)
    return f"{float(mceil(x * q) / q):.{sig - 1}e}"


def certify(sched, Rlow=gam, S0=None, D_target=D_OUT, beta=0, kmax=3000):
    """returns (K, S_K, exit-test margin, max_k S_k, max_k Gram-defect bound, bound on d_F when Gate_out fires),
    all as exact mpf endpoints (upper bounds, except the margin, which is a lower bound).
    Whenever Gate_out fires at some k <= K, Delta4(Q_k) <= D_target + eps4(16, delta_k), hence
    d_F(Q_k, P_0) <= s_fwd(D_target + eps4(16, max_k delta_k))."""
    S = S_IN if S0 is None else iv.mpf(S0)
    D, dl, dl2 = D_IN, DINV, DINV
    beta = iv.mpf(beta)
    k = 0
    smax = S.b
    dlmax = max(dl.b, dl2.b)
    while k <= kmax:
        crit = up(2 * S * S + eps4(16, dl))
        if crit.b <= D_target.b:
            sgate = sfwd_up(up(D_target + eps4(16, iv.mpf(dlmax))))
            margin = (iv.mpf(D_target.a) - crit).a          # lower bound of the margin
            return k, S.b, margin, smax, dlmax, sgate.b
        # schedule: list of (n, h); the last h is kept afterwards
        acc, h = 0, None
        for n, hh in sched:
            acc += n
            if k < acc:
                h = iv.mpf(hh)
                break
        if h is None:
            h = iv.mpf(sched[-1][1])
        S, D, dl, dl2 = step(S, D, dl, dl2, h, Rlow, beta)
        if Rlow is gam:
            assert S.b <= S_CRIT_LO, "left the range of the lock inequality"
        assert S.b <= S_IN.b + mpf('1e-30'), "envelope increased above s_in"
        smax = max(smax, S.b)
        dlmax = max(dlmax, dl.b, dl2.b)
        k += 1
    raise RuntimeError("no certified exit within kmax steps")


print("All printed numbers use directed rounding: upper bounds rounded up, lower bounds (margins) rounded down.")
print(f"interval constants: s_in <= {ru(S_IN.b, 9)};  gamma > 0 certified on (0, {rd(S_CRIT_LO, 9)}]")
cases = [
    ("v2.0 schedule (0.0025x241, 0.020x58, 0.045x10)", [(241, '0.0025'), (58, '0.020'), (10, '0.045')], gam, None, D_OUT),
    ("v2.0 schedule, shell 3 = 0.035x9", [(241, '0.0025'), (58, '0.020'), (9, '0.035')], gam, None, D_OUT),
    ("3-shell (0.007x10, 0.015x14, 0.045x9)", [(10, '0.007'), (14, '0.015'), (9, '0.045')], gam, None, D_OUT),
    ("constant h = 0.0113", [(1, '0.0113')], gam, None, D_OUT),
    ("3-shell from s_acc = 0.692763", [(10, '0.007'), (14, '0.015'), (9, '0.045')], gam, '0.692763', D_OUT),
    ("v2.0 schedule from s_acc = 0.692763", [(241, '0.0025'), (58, '0.020'), (10, '0.045')], gam, '0.692763', D_OUT),
    ("3-shell, write-ready target Delta4 <= 0.01", [(10, '0.007'), (14, '0.015'), (9, '0.045')], gam, None, iv.mpf('0.01')),
    ("3-shell from s_acc, target Delta4 <= 0.01", [(10, '0.007'), (14, '0.015'), (9, '0.045')], gam, '0.692763', iv.mpf('0.01')),
    ("[conjecture 2.16] v2.0 schedule", [(241, '0.0025'), (58, '0.020'), (10, '0.045')], rcp, None, D_OUT),
    ("[conjecture 2.16] constant h = 0.045", [(1, '0.045')], rcp, None, D_OUT),
]
for lab, sched, Rl, S0, Dt in cases:
    k, Sx, margin, smax, dlmax, sgate = certify(sched, Rlow=Rl, S0=S0, D_target=Dt)
    print(f"{lab:48s}: certified exit by step {k}; S at exit <= {ru(Sx)}; margin in the exit test >= {rd_sci(margin)};"
          f" max_k S_k <= {ru(smax)}")
    print(f"{'':48s}  max_(k<=K) Gram-defect bound <= {ru_sci(dlmax, 5)}; d_F when the exit gate fires <= {ru(sgate, 7)}")
runs = [("3-shell", [(10, '0.007'), (14, '0.015'), (9, '0.045')], None, b) for b in ['1e-6', '1e-5', '6e-5']]
runs += [("3-shell from s_acc", [(10, '0.007'), (14, '0.015'), (9, '0.045')], '0.692763', b) for b in ['1e-6', '1e-5']]
runs += [("v2.0 schedule from " + lab, [(241, '0.0025'), (58, '0.020'), (10, '0.045')], S0, '1e-6')
         for S0, lab in [(None, 's_in'), ('0.692763', 's_acc')]]
for lab, sched, S0, beta in runs:
    k, Sx, margin, smax, dlmax, sgate = certify(sched, S0=S0, beta=beta)
    print(f"{lab} with per-step budget beta = {beta}: certified exit by step {k} (margin >= {rd_sci(margin)});"
          f" max Gram-defect bound <= {ru_sci(dlmax, 5)}; d_F when the exit gate fires <= {ru(sgate, 7)}")
print(f"reference: s_out = s_fwd(0.413 + eps4(16, 1e-5)) <= {ru(sfwd_up(up(D_OUT + eps4(16, DINV))).b, 7)}")
