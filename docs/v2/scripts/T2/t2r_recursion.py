"""Referee re-implementation (chapter 2, Proposition 2.14 / Theorem 2.15) of the certified step-count recursion,
written from the formulas printed in the chapter (no import of the theorist's code), evaluated in mpmath
interval arithmetic (outward rounding, 40 digits, upper endpoints carried; the map is monotone in every argument).

Besides re-deriving the table of Theorem 2.15 it answers questions the draft leaves open:
  (B) step counts for the write-ready target Delta4 <= 0.01 under a per-step implementation budget beta = 1e-6;
  (C) the largest beta (bisection on a 1e-7 grid) for which (i) the 3-shell count stays 33, (ii) the exit bound
      still gives theta_max < 20 deg, (iii) any certificate exists (3-shell, last h kept, kmax = 400);
  (D) all chapter-2 constants and counts under the looser reading eps4' = sqrt(d)(1+M+M^2+M^3) delta
      (eta = delta instead of the sharp eta = delta/(1+sqrt(1-delta)) = 1 - sqrt(1-delta) used by chapter 2 and by
      chapter 1, Lemma 1.18), so the merged text can use either convention;
  (E) larger dimensions: the gate constants and counts with eps4(d, 1e-5), and the largest d for which the exit
      certificate still implies theta_max < 20 deg.
Run: OMP_NUM_THREADS=1 python3 -I t2r_recursion.py   (prints only; about 1-2 minutes)
"""
from mpmath import iv, mp, mpf, asin, sqrt as msqrt, pi as mpi, sin as msin, degrees

iv.dps = 40
mp.dps = 40
TWO = iv.mpf(2)
SQ2 = iv.sqrt(TWO)
MU = iv.mpf(8)
DINV = mpf('1e-5')
SIN2_40 = msin(mpi * 40 / 180) ** 2          # theta_max < 20 deg  <=>  Delta4 bound < sin^2(40 deg)


def hi(x):
    """upper endpoint of an interval, as an mpf"""
    return mp.make_mpf(x._mpi_[1])


def lo_(x):
    """lower endpoint of an interval, as an mpf"""
    return mp.make_mpf(x._mpi_[0])


def U(x):
    """upper endpoint as a point interval"""
    return iv.mpf(hi(x))


def gam(S):
    ph = S / SQ2
    return SQ2 * (iv.cos(ph) ** 3 * iv.sin(ph) - ph * iv.sin(ph) ** 2)


def rcp(S):
    return iv.sin(2 * SQ2 * S) / (2 * SQ2)


def eps4(d, dl, conv='sharp'):
    """upper bound on |Delta4(X) - Delta4(polar X)| for ||X^T X - I||_F <= dl (so ||X||_2 <= sqrt(1+dl))."""
    dl = iv.mpf(dl)
    M = iv.sqrt(1 + dl)
    eta = dl / (1 + iv.sqrt(1 - dl)) if conv == 'sharp' else dl
    return U(iv.sqrt(iv.mpf(d)) * (1 + M + M ** 2 + M ** 3) * eta)


def sfwd_up(D):
    """certified upper bound for asin(sqrt D)/sqrt2 by bisection on sin^2(sqrt2 s) (increasing on [0, 1.1])."""
    lo, hi_ = iv.mpf(0), iv.mpf('1.1')
    D = iv.mpf(D)
    for _ in range(90):
        mid = U((lo + hi_) / 2)
        if lo_(iv.sin(SQ2 * mid) ** 2 - D) > 0:
            hi_ = mid
        else:
            lo = mid
    return hi_


def one_step(S, D, dl, dl2, h, R, beta, m=1):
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
    dist = U(t + o + p + beta)
    S1 = U(Psi + dist)
    D1 = iv.mpf(min(hi((iv.sqrt(D) + SQ2 * dist) ** 2), hi(2 * S1 * S1)))
    dY = U(tau ** 2 * dl + n ** 4 / (8 * SQ2))
    dY2 = U(tau ** 2 * dl2 + th ** 4 / 4)
    assert hi(1 + dY2) < 3
    for _ in range(m):
        dY, dY2 = U(dY * dY2 * (3 + dY2) / 4), U(dY2 * dY2 * (3 + dY2) / 4)
    return S1, D1, U(dY + beta), U(dY2 + beta)


# certified constants
S_IN = sfwd_up('0.960')
lo, hc = iv.mpf('0.98'), iv.mpf('0.99')                    # gamma > 0 certified on (0, S_CRIT_LO]
for _ in range(80):
    mid = U((lo + hc) / 2)
    if lo_(gam(mid)) > 0:
        lo = mid
    else:
        hc = mid
S_CRIT_LO = lo_(lo)


def certify(sched, S0=None, Dt='0.413', beta=0, R=gam, d=16, conv='sharp', m=1, kmax=400):
    """returns (K, max_k Gram-defect bound, certified d_F bound when the exit gate fires) or (None, ...)."""
    S = S_IN if S0 is None else iv.mpf(S0)
    D, dl, dl2 = iv.mpf('0.960'), iv.mpf(DINV), iv.mpf(DINV)
    Dt = iv.mpf(Dt)
    beta = iv.mpf(beta)
    dlmax = DINV
    for k in range(kmax + 1):
        if hi(2 * S * S + eps4(d, dl, conv)) <= lo_(Dt):
            return k, dlmax, hi(sfwd_up(U(Dt + eps4(d, iv.mpf(dlmax), conv))))
        acc, h = 0, None
        for n_, hh in sched:
            acc += n_
            if k < acc:
                h = iv.mpf(hh)
                break
        if h is None:
            h = iv.mpf(sched[-1][1])
        try:
            S, D, dl, dl2 = one_step(S, D, dl, dl2, h, R, beta, m)
        except AssertionError:
            return None, dlmax, None
        if hi(S) > hi(S_IN) or (R is gam and hi(S) > S_CRIT_LO):
            return None, dlmax, None
        dlmax = max(dlmax, hi(dl), hi(dl2))
    return None, dlmax, None


V2 = [(241, '0.0025'), (58, '0.020'), (10, '0.045')]
V2b = [(241, '0.0025'), (58, '0.020'), (9, '0.035')]
SH3 = [(10, '0.007'), (14, '0.015'), (9, '0.045')]
s_acc_pt = '0.692763'
print(f"certified: s_in <= {mp.nstr(hi(S_IN), 12)}; gamma > 0 on (0, {mp.nstr(S_CRIT_LO, 12)}]")

print("\n=== (A) Theorem 2.15 table, independent re-implementation ===")
for lab, sc, S0, Dt, R in [("v2.0 schedule", V2, None, '0.413', gam), ("v2.0, shell 3 = 0.035", V2b, None, '0.413', gam),
                           ("3-shell", SH3, None, '0.413', gam), ("constant h = 0.0113", [(1, '0.0113')], None, '0.413', gam),
                           ("3-shell from s_acc", SH3, s_acc_pt, '0.413', gam), ("v2.0 from s_acc", V2, s_acc_pt, '0.413', gam),
                           ("3-shell, target 0.01", SH3, None, '0.01', gam), ("3-shell from s_acc, target 0.01", SH3, s_acc_pt, '0.01', gam),
                           ("[Conj 2.16] v2.0 schedule", V2, None, '0.413', rcp), ("[Conj 2.16] h = 0.045", [(1, '0.045')], None, '0.413', rcp),
                           ("3-shell, m = 2 NS iterations", SH3, None, '0.413', gam)]:
    K, dlm, sg = certify(sc, S0, Dt, R=R, m=(2 if 'm = 2' in lab else 1))
    print(f"{lab:34s}: K = {K};  d_F when the exit gate fires <= {mp.nstr(sg, 8)}")

print("\n=== (B) per-step implementation budget beta ===")
for lab, sc, S0, Dt in [("3-shell", SH3, None, '0.413'), ("3-shell from s_acc", SH3, s_acc_pt, '0.413'),
                        ("v2.0 schedule", V2, None, '0.413'), ("v2.0 from s_acc", V2, s_acc_pt, '0.413'),
                        ("3-shell, target 0.01", SH3, None, '0.01'), ("3-shell from s_acc, target 0.01", SH3, s_acc_pt, '0.01')]:
    out = []
    for b in ['1e-6', '1e-5', '2e-5', '6e-5']:
        K, dlm, sg = certify(sc, S0, Dt, beta=mpf(b))
        th = None if sg is None else float(degrees(sg / msqrt(2)))
        out.append(f"beta={b}: K={K}, d_F<={mp.nstr(sg, 8)} (theta_max<={th:.5f} deg)" if K is not None else f"beta={b}: none")
    print(f"{lab:32s}: " + "; ".join(out))


def bisect_beta(pred, lo=0.0, hi=4e-4, grid=1e-7):
    """largest beta on the grid with pred(beta) true (pred assumed monotone: true for small beta)."""
    lo_i, hi_i = int(round(lo / grid)), int(round(hi / grid))
    assert pred(lo_i * grid) and not pred(hi_i * grid)
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) // 2
        if pred(mid * grid):
            lo_i = mid
        else:
            hi_i = mid
    return lo_i * grid


print("\n=== (C) beta thresholds (3-shell from s_in unless stated; grid 1e-7) ===")
b1 = bisect_beta(lambda b: certify(SH3, beta=mpf(b))[0] == 33)
TH20 = msqrt(2) * mpi / 9                      # d_F bound < sqrt2 * 20 deg  <=>  theta_max bound < 20 deg
b2 = bisect_beta(lambda b: (lambda r: r[0] is not None and r[2] < TH20)(certify(SH3, beta=mpf(b))))
b3 = bisect_beta(lambda b: certify(SH3, beta=mpf(b))[0] is not None)
b4 = bisect_beta(lambda b: certify(V2, beta=mpf(b))[0] == 147)
b5 = bisect_beta(lambda b: certify(V2, beta=mpf(b))[0] is not None, hi=8e-4)
print(f"3-shell count stays 33 for beta <= {b1:.3e}; exit bound gives theta_max < 20 deg for beta <= {b2:.3e};"
      f" some certificate (<= 400 steps) for beta <= {b3:.3e}")
print(f"v2.0 schedule: count stays 147 for beta <= {b4:.3e}; some certificate for beta <= {b5:.3e}")
print("(each value is the largest point of the 1e-7 grid with the property; the next grid point fails)")

print("\n=== (D) sharp reading (eta = 1 - sqrt(1-delta)) versus loose reading (eta = delta) of eps4: constants and counts ===")
for conv in ['sharp', 'loose']:
    e16 = hi(eps4(16, DINV, conv))
    s_out = hi(sfwd_up(U(iv.mpf('0.413') + e16)))
    s_acc = msqrt((mpf('0.960') - 2 * e16) / 2)
    s_exit = msqrt((mpf('0.413') - e16) / 2)
    und = mpi / msqrt(2) - asin(msqrt(mpf('0.960') - e16)) / msqrt(2)
    print(f"[{conv}] eps4(16,1e-5) = {mp.nstr(e16, 8)}; s_out <= {mp.nstr(s_out, 8)} (theta_max <= "
          f"{float(degrees(s_out / msqrt(2))):.5f} deg); s_exit = {mp.nstr(s_exit, 8)}; s_acc = {mp.nstr(s_acc, 8)};"
          f" delta_adm >= {mp.nstr(s_acc - s_out, 7)}; undetectable threshold = {mp.nstr(und, 8)}")
    sacc_s = mp.nstr(s_acc + mpf('1e-9'), 10)     # start the recursion slightly ABOVE s_acc (conservative)
    res = []
    for lab, sc, S0, Dt in [("v2.0", V2, None, '0.413'), ("3-shell", SH3, None, '0.413'), ("3-shell/s_acc", SH3, sacc_s, '0.413'),
                            ("v2.0/s_acc", V2, sacc_s, '0.413'), ("3-shell/0.01", SH3, None, '0.01'),
                            ("3-shell/s_acc/0.01", SH3, sacc_s, '0.01')]:
        K, dlm, sg = certify(sc, S0, Dt, conv=conv)
        res.append(f"{lab} {K}")
    print(f"[{conv}] counts: " + ", ".join(res))

print("\n=== (E) larger dimensions, delta_inv = 1e-5 (sharp eps4) ===")
dmax = max(d for d in range(2, 400) if hi(eps4(d, DINV)) < SIN2_40 - mpf('0.413'))
print(f"sin^2(40 deg) - 0.413 = {mp.nstr(SIN2_40 - mpf('0.413'), 8)};  largest d with eps4(d,1e-5) below it: {dmax}"
      f" (eps4({dmax}) = {mp.nstr(hi(eps4(dmax, DINV)), 6)}, eps4({dmax+1}) = {mp.nstr(hi(eps4(dmax + 1, DINV)), 6)})")
for d in [16, 64, dmax, 256, 1024]:
    e = hi(eps4(d, DINV))
    s_acc = msqrt((mpf('0.960') - 2 * e) / 2)
    sacc_s = mp.nstr(s_acc + mpf('1e-9'), 10)
    K1, _, sg = certify(SH3, d=d)
    K2, _, _ = certify(V2, d=d)
    K3, _, _ = certify(SH3, sacc_s, d=d)
    print(f"d = {d:5d}: eps4 = {mp.nstr(e, 6)}; exit d_F <= {mp.nstr(sg, 8)} (theta_max <= {float(degrees(sg/msqrt(2))):.4f} deg);"
          f" counts 3-shell {K1}, v2.0 {K2}, 3-shell from s_acc(d) = {mp.nstr(s_acc, 7)}: {K3}")
