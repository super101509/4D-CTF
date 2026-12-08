# T5 (referee): M0-regen in floating point.  Run: OMP_NUM_THREADS=1 python3 -I t5_regen_fp.py   (about 1-3 minutes)
# [A] the zero-step gap: under the draft's hypotheses (A-round) a regeneration may exit after 0 steps, so write rounding
#     accumulates in the Gram defect without any Newton-Schulz contraction; arithmetic illustration.
# [B] p-bit emulation (d = 8, p = 24): literal protocol (exit test BEFORE the first step) versus the corrected protocol
#     (at least one T2+NS step per token), same streams.
# [C] chapter-2 recursion (Proposition 2.14, interval arithmetic, upper endpoints) with an additive per-step perturbation
#     beta and at least one step: the Gram-defect bound over ALL steps 1 <= k <= K (the draft covered only k >= K(0)).
# [D] rigorous standard-model rounding terms inside the same recursion (round-to-nearest, unit roundoff u, no underflow):
#     smallest significand length p for which the token chain provably closes; certified write-noise radius.
# [E] the per-step rounding bounds of [D] against p-bit emulation (observed / bound must be <= 1).
# [F] the polar-factor perturbation bound used in [D] (unitarily invariant norms, Li 1995): observed ratios.
# [G] spot check of the monotonicity of one recursion step in the starting distance S (assumed from chapter 2).
# [H] (referee pass 2) every p in [p0, 53]: closure, worst exit step, smallest certified radius, smallest slack.
import os
import sys
import math
import time
import itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm, polar as sp_polar
from mpmath import iv, mpf, mp

T0 = time.time()
iv.dps = 30
mp.dps = 40
TWO = iv.mpf(2)
SQ2 = iv.sqrt(TWO)
MU = 8.0
MUi = iv.mpf(8)
D_IN = iv.mpf('0.960')


def up(x):
    return iv.mpf(x.b)


def lo(x):
    return iv.mpf(x.a)


# ----------------------------------------------------------------------------------------------------------------------
# p-bit emulation (same conventions as t5_m0.py)
S5 = list(itertools.permutations(range(5)))


def sgn(p):
    s, seen = 1, set()
    for i in range(5):
        if i in seen:
            continue
        j, L = i, 0
        while j not in seen:
            seen.add(j); j = p[j]; L += 1
        s *= (-1) ** (L - 1)
    return s


def rho(p, d):
    M = np.zeros((d, d)); M[list(p), range(5)] = 1
    for k in range(5, d - 1):
        M[k, k] = 1
    M[d - 1, d - 1] = sgn(p)
    return M


def comp(a, b):
    return tuple(a[b[i]] for i in range(5))


def dec(X):
    d = X.shape[0]
    rows = np.argmax(np.abs(X), axis=0)
    if len(set(rows.tolist())) != d:
        return None
    signs = np.sign(X[rows, np.arange(d)])
    if any(rows[b] != b or signs[b] != 1 for b in range(5, d - 1)):
        return None
    if any(rows[b] >= 5 or signs[b] != 1 for b in range(5)):
        return None
    p = tuple(int(r) for r in rows[:5])
    if rows[d - 1] != d - 1 or signs[d - 1] != sgn(p):
        return None
    return p


def rnd(x, p):
    if p is None:
        return x
    m, e = np.frexp(x)
    return np.ldexp(np.round(m * 2.0 ** p) / 2.0 ** p, e)


def mm(A, B, p):
    if p is None:
        return A @ B
    C = np.zeros((A.shape[0], B.shape[1]))
    for k in range(A.shape[1]):
        C = rnd(C + rnd(np.outer(A[:, k], B[k, :]), p), p)
    return C


def delta4(X):
    return X.shape[0] - float(np.sum(X ** 4))


def dperp(X):
    return float(np.linalg.norm(X.T @ X - np.eye(X.shape[0])))


def eps4f(d, delta):
    M = math.sqrt(1.0 + delta); eta = delta / (1.0 + math.sqrt(1.0 - delta))
    return math.sqrt(d) * (1 + M + M ** 2 + M ** 3) * eta


def t2ns_parts(X, h, p):
    """one T2+NS step at p bits; returns (Y_c, X+_c, A_c)"""
    d = X.shape[0]; I = np.eye(d)
    X3 = rnd(rnd(X * X, p) * X, p)
    S = mm(X.T, X3, p)
    A = rnd(h * MU * rnd(0.5 * (S - S.T), p), p)
    T = rnd(rnd(I + A, p) + rnd(0.5 * mm(A, A, p), p), p)
    Y = mm(X, T, p)
    G = mm(Y.T, Y, p)
    return Y, rnd(0.5 * mm(Y, rnd(3 * I - G, p), p), p), A


def h_sched(k):
    return 0.007 if k < 10 else (0.015 if k < 24 else 0.045)


def regen(Y, p, dinv, tau, min_steps, Kmax=400):
    d = Y.shape[0]; e4 = eps4f(d, dinv)
    if not (np.linalg.det(Y) > 0):
        return Y, 'REJECT_DET', 0
    if dperp(Y) > dinv:
        return Y, 'REJECT_ORTH_DEFECT', 0
    if delta4(Y) > 0.960 - e4:
        return Y, 'REJECT_DELTA4', 0
    X, k = Y, 0
    while k < min_steps or delta4(X) > tau:      # min_steps = 0: literal draft protocol; 1: corrected protocol
        X = t2ns_parts(X, h_sched(k), p)[1]; k += 1
        if k >= Kmax:
            return X, 'NO_EXIT', k
    return X, 'OK', k


# ----------------------------------------------------------------------------------------------------------------------
print("=== [A] zero-step gap in the draft's chain-closure argument (abstract model of (A-round)) ===")
dinv, beta, tail = 1e-5, 9e-6, 7.201e-11
bw = dinv - 1e-10 - beta - 1e-13          # allowed by the draft: beta + beta'_w <= delta_inv - 1e-10
x = beta + tail
print(f"  beta = {beta:g}, beta'_w = {bw:.10g} (beta + beta'_w = {beta + bw:.10g} <= delta_inv - 1e-10)")
for n in range(1, 4):
    x = x + bw
    print(f"  after the {n}-th consecutive zero-step token: admissible Gram-defect bound after write = {x:.6e}"
          f" -> entry gate {'passes' if x <= dinv else 'may REJECT'}")
print("  (the hypotheses only bound each increment; with zero NS steps nothing contracts the accumulated defect)")

# ----------------------------------------------------------------------------------------------------------------------
print("\n=== [B] p-bit emulation, d = 8, delta_inv = 1e-5, tau = 0.413: literal protocol vs >= 1 step per token ===")


def stream_run(p, dw, N, mode, min_steps, seed=7, d=8, dinv=1e-5, tau=0.413):
    rng = np.random.default_rng(seed)
    X = np.eye(d); g = tuple(range(5)); prevE = None
    out = dict(first_reject=None, max_dperp=0.0, zero_steps=0, max_steps=0, exact=0, n=0)
    iu = np.triu_indices(d, 1)
    for n in range(1, N + 1):
        sig = S5[rng.integers(120)]; R = rho(sig, d); g = comp(g, sig)
        if mode == 'alternating' and prevE is not None:
            E = R.T @ prevE.T @ R; prevE = None        # adaptive: cancels the previous analog error exactly
        else:
            O = np.zeros((d, d)); O[iu] = rng.standard_normal(len(iu[0])); O = O - O.T
            E = expm(dw * O / np.linalg.norm(O)); prevE = E
        W = rnd(R @ E, p)
        Y = mm(X, W, p)
        out['max_dperp'] = max(out['max_dperp'], dperp(Y))
        X2, st, k = regen(Y, p, dinv, tau, min_steps)
        out['n'] = n
        if st != 'OK':
            out['first_reject'] = (n, st, dperp(Y)); break
        X = X2
        out['zero_steps'] += (k == 0); out['max_steps'] = max(out['max_steps'], k)
        out['exact'] += (dec(X) == g)
    return out


for p, dw, N, mode in ((24, 0.05, 3000, 'alternating'), (24, 0.01, 3000, 'random'), (None, 0.05, 3000, 'alternating')):
    for ms in (0, 1):
        r = stream_run(p, dw, N, mode, ms)
        pn = 'fp64' if p is None else f'p={p}'
        tag = 'literal (0 steps allowed)' if ms == 0 else 'corrected (>= 1 step)    '
        print(f"  {pn:5s} {mode:11s} delta_w={dw:.2f} {tag}: tokens run {r['n']}, exact {r['exact']}, "
              f"first reject {r['first_reject']}, zero-step tokens {r['zero_steps']}, max steps {r['max_steps']}, "
              f"max delta_perp after write {r['max_dperp']:.3e}")
print(f"  [time so far {time.time() - T0:.1f}s]")


# ----------------------------------------------------------------------------------------------------------------------
# chapter-2 recursion with optional rounding terms
def gam(S):
    ph = S / SQ2
    return SQ2 * (iv.cos(ph) ** 3 * iv.sin(ph) - ph * iv.sin(ph) ** 2)


def eps4(d, dl):
    M = iv.sqrt(1 + dl)
    eta = dl / (1 + iv.sqrt(1 - dl))
    return iv.sqrt(iv.mpf(d)) * (1 + M + M ** 2 + M ** 3) * eta


def cf(ch):
    """d_F(U, V) <= cf(c) * c for U, V in SO(d) with ||U - V||_F <= c:  asin(x)/x <= 1 + x^2/(6(1 - x^2)), x = c/(2 sqrt2)"""
    x = ch / (2 * SQ2)
    assert x.b < 1
    return up(1 + x * x / (6 * (1 - x * x)))


def gm(n, u):
    return up(iv.mpf(n) * u / (1 - iv.mpf(n) * u))


def rounding_terms(d, u, M, nA, T2op, dYF, dY2, h):
    """Standard-model bounds for one T2+NS step computed at unit roundoff u (each fl64-then-round-to-p pair counts as one
    rounding with u = 2^-p + 2^-53 + 2^-(p+53)).  Inputs (upper bounds): ||X||_2 <= M, ||A(X)||_F <= nA,
    ||T_ex||_2 <= T2op, Frobenius / spectral Gram defects of Y_ex = X T_ex <= dYF / dY2.  Returns upper bounds for
    rY = ||Y_c - Y_ex||_F, the Gram defects of Y_c (F, 2), dNS = ||X+_c - NS(Y_c)||_F and the polar drift
    betaS >= d_F(polar(X+_c), polar(Y_ex))  (polar(NS(Y)) = polar(Y))."""
    dd = iv.mpf(d)
    hmu = h * MUi
    dS = up(gm(d + 4, u) * dd * M ** 4)                       # |S_c - X^T X^{o3}| <= gamma_{d+4} |X^T||X^{o3}|
    dA = up(gm(5, u) * (nA + hmu * dS) + hmu * dS)            # ||A_c - A||_F
    nAc = up(nA + dA)
    dTr = up(gm(3, u) * iv.sqrt(dd + nAc ** 2) + gm(d + 2, u) * nAc ** 2 / 2)   # T_c vs I + A_c + A_c^2/2
    dT = up(dTr + dA * (1 + nA + dA / 2))                      # ||T_c - T_ex||_F
    nTc = up(iv.sqrt(dd) * T2op + dT)
    rY = up(gm(d, u) * iv.sqrt(dd) * M * nTc + M * dT)         # ||Y_c - X T_ex||_F
    MYex = up(M * T2op)
    dYcF = up(dYF + 2 * MYex * rY + rY ** 2)
    dYc2 = up(dY2 + 2 * MYex * rY + rY ** 2)
    MY = up(iv.sqrt(1 + dYc2))
    dG = up(gm(d, u) * dd * MY ** 2)                           # ||G_c - Y_c^T Y_c||_F
    nN = up(2 * iv.sqrt(dd) + dYcF + dG)                       # ||3I - G_c||_F
    dN = up(gm(2, u) * nN)
    dNS = up((gm(d, u) * iv.sqrt(dd) * MY * (nN + dN) + MY * (dN + dG)) / 2)
    sYex = lo(iv.sqrt(1 - dY2)); sYc = lo(sYex - rY)
    chY = up(2 * rY / (sYex + sYc))                            # Li (1995): ||polar(A)-polar(B)|| <= 2||A-B||/(s_n(A)+s_n(B))
    slo = lo(iv.sqrt(1 - dYc2)); shi = up(iv.sqrt(1 + dYc2))
    gNS = iv.mpf(min(lo(slo * (3 - slo ** 2) / 2).a, lo(shi * (3 - shi ** 2) / 2).a))   # sigma_min(NS(Y_c)) (concavity)
    sX = lo(gNS - dNS)
    chN = up(2 * dNS / (gNS + sX))
    betaS = up(cf(chY) * chY + cf(chN) * chN)
    return rY, dYcF, dYc2, dNS, betaS


def step_fp(S, D, dl, dl2, h, d, u, beta):
    """chapter-2 Proposition 2.14 step (upper endpoints) + additive beta + standard-model rounding terms at u (u = 0: none)"""
    assert (h * MUi).b < 0.5
    f = up(dl / (1 + iv.sqrt(1 - dl2)))
    e = up(dl2 / (1 + iv.sqrt(1 - dl2)))
    M = up(iv.sqrt(1 + dl2))
    m = iv.mpf(min(up(S * S).b, up(D / 2).b))
    a = up(h * MUi * iv.sqrt(m))
    o = up(4 * h * MUi * M ** 3 * f)
    nA = up(a + o)
    th = up(nA / SQ2)
    T2op = up(iv.sqrt(1 + th ** 4 / 4))
    t = up(nA ** 3 / 12)
    x = e * T2op
    assert x.b < 1
    pp = up((f / e) * (-iv.log(1 - x)))
    q = S * S - 2 * h * MUi * S * gam(S) + h * h * MUi * MUi * m
    ideal = up(iv.sqrt(iv.mpf(max(q.b, mpf(0)))))
    dYF = up(T2op ** 2 * dl + nA ** 4 / (8 * SQ2))
    dY2 = up(T2op ** 2 * dl2 + th ** 4 / 4)
    if u == 0:
        dYcF, dYc2, dNS, betaS = dYF, dY2, iv.mpf(0), iv.mpf(0)
    else:
        _, dYcF, dYc2, dNS, betaS = rounding_terms(d, u, M, nA, T2op, dYF, dY2, h)
    assert (1 + dYc2).b < 3
    dist = up(t + o + pp + betaS + beta)
    S1 = up(ideal + dist)
    D1 = iv.mpf(min(up((iv.sqrt(D) + SQ2 * dist) ** 2).b, up(2 * S1 * S1).b))
    rnd_gram = up(2 * dNS + dNS ** 2)
    dl1 = up(dYcF * dYc2 * (3 + dYc2) / 4 + rnd_gram + beta)
    dl21 = up(dYc2 * dYc2 * (3 + dYc2) / 4 + rnd_gram + beta)
    return S1, D1, dl1, dl21


SCHED = [(10, '0.007'), (14, '0.015'), (10 ** 6, '0.045')]


def h_of(k):
    acc = 0
    for n, hh in SCHED:
        acc += n
        if k < acc:
            return iv.mpf(hh)


def recursion(S0, dinv, tau, d, u, beta, eta4=0, kmax=200):
    """at least one step; certified exit K = first k >= 1 with 2 S_k^2 + eps4(16, dl_k) + eta4 <= tau;
    returns K, S_K, max_{1<=k<=K} dl_k, max_{1<=k<=K} dl2_k"""
    S, D, dl, dl2 = iv.mpf(S0), D_IN, iv.mpf(dinv), iv.mpf(dinv)
    G = G2 = mpf(0)
    for k in range(1, kmax + 1):
        S, D, dl, dl2 = step_fp(S, D, dl, dl2, h_of(k - 1), d, u, iv.mpf(beta))
        G, G2 = max(G, dl.b), max(G2, dl2.b)
        if up(2 * S * S + eps4(16, dl) + eta4).b <= iv.mpf(tau).a:
            return k, S.b, G, G2
    return None, S.b, G, G2


def s_acc(dinv, eta4=0):
    """upper endpoint of r_in = sqrt((0.960 - 2 eps4(16, dinv) - eta4)/2) (start of the recursion)"""
    return iv.sqrt((D_IN - 2 * eps4(16, iv.mpf(dinv)) - eta4) / 2).b


print("\n=== [C] additive per-step perturbation beta (the draft's (A-round-2)), at least one step, all 1 <= k <= K ===")
print("  start (s_acc, 0.960, delta_inv, delta_inv), delta_inv = 1e-5, eps4 at d = 16; 'tail' = max_{1<=k<=K} bound_k - beta")
for tau in ('0.413', '0.01', '0.0001'):
    for beta in ('0', '1e-7', '1e-6', '5e-6', '9e-6', '1e-5'):
        K, SK, G, G2 = recursion(s_acc('1e-5'), '1e-5', tau, 16, 0, beta)
        tl = (iv.mpf(max(G, G2)) - iv.mpf(beta)).b
        print(f"  tau={tau:6s} beta={beta:5s}: K = {K}, max_(1<=k<=K) Gram bounds = ({float(G):.4e}, {float(G2):.4e}), "
              f"tail <= {float(tl):.3e}, closes with beta'_w <= delta_inv - beta - 1e-10: {bool(tl <= iv.mpf('1e-10'))}")
print(f"  [time so far {time.time() - T0:.1f}s]")


# ----------------------------------------------------------------------------------------------------------------------
def uval(p):
    """unit roundoff of the emulation: one rounding to p bits, preceded by at most one binary64 rounding"""
    if p >= 53:
        return iv.mpf(2) ** -53
    return up(iv.mpf(2) ** -p + iv.mpf(2) ** -53 + iv.mpf(2) ** (-p - 53))


def write_bounds(d, u, G, G2):
    """write X^w_c = fl(X fl(rho E)): Gram-defect increase and polar drift; state before the write has defects <= (G, G2)"""
    dd = iv.mpf(d)
    M = up(iv.sqrt(1 + iv.mpf(G2)))
    dW = up(u * iv.sqrt(dd))
    dXw = up(gm(d, u) * dd * M * (1 + u) + M * dW)
    bgram = up(2 * M * dXw + dXw ** 2)
    s0 = lo(iv.sqrt(1 - iv.mpf(G2))); s1 = lo(s0 - dXw)
    ch = up(2 * dXw / (s0 + s1))
    return bgram, up(cf(ch) * ch)


def chain_fp(d, p, tau, dinv, gates_at_p):
    """gate statistics (delta_perp, Delta4) evaluated with recursive summation at p bits (gates_at_p) or in binary64"""
    u = uval(p)
    ug = u if gates_at_p else uval(53)
    dd = iv.mpf(d)
    M2 = 1 + iv.mpf(dinv)
    eta4 = up(gm(d * d + 3, ug) * dd * M2 ** 2 + ug * 2)             # |computed Delta4 - Delta4|
    etaP = up(gm(d, ug) * dd * M2 + gm(d * d + 3, ug) * (iv.mpf(dinv) + gm(d, ug) * dd * M2))   # |computed - true| delta_perp
    S0 = s_acc(dinv, eta4)
    K, SK, G, G2 = recursion(S0, dinv, tau, d, u, 0, eta4)
    if K is None:
        return dict(K=None)
    bgram, bpol = write_bounds(d, u, G, G2)
    closes = (iv.mpf(G) + bgram + etaP).b <= iv.mpf(dinv).a and (iv.mpf(G2) + bgram).b <= iv.mpf(dinv).a
    rin = float(iv.sqrt((D_IN - 2 * eps4(16, iv.mpf(dinv)) - eta4) / 2).a)        # binary64 conversions: margin 1e-14
    e4 = float(eps4(16, iv.mpf(dinv)).b)
    rout = mp.asin(mp.sqrt(mp.mpf(tau) + mp.mpf(float(eta4.b)) + mp.mpf(e4))) / mp.sqrt(2)
    dadm = mp.mpf(rin) - rout - mp.mpf(float(bpol.b)) - mp.mpf('1e-14')
    return dict(K=K, G=G, G2=G2, bgram=bgram.b, bpol=bpol.b, etaP=etaP.b, eta4=eta4.b, closes=closes,
                dadm=int(dadm * 10 ** 6) / 10 ** 6)


print("\n=== [D] rigorous standard-model rounding inside the recursion (>= 1 step per token) ===")
print("  closes <=> max_(1<=k<=K) Gram bound + write increase + gate-evaluation error <= delta_inv (and spectral analogue);")
print("  p0 = smallest p in 18..39 (else 53) that closes; delta_adm = certified write-noise radius (rounded down)")
for dinv in ('1e-5', '1e-4'):
    for gates_at_p in (False, True):
        print(f"  delta_inv = {dinv}, gate statistics {'at p bits' if gates_at_p else 'in binary64'}:")
        for d in (6, 8, 16):
            for tau in ('0.413', '0.01', '0.0001'):
                p0 = None
                for p in list(range(18, 40)) + [53]:
                    r = chain_fp(d, p, tau, dinv, gates_at_p)
                    if r['K'] is not None and r['closes']:
                        p0 = p; break
                r24 = chain_fp(d, 24, tau, dinv, gates_at_p)
                r53 = chain_fp(d, 53, tau, dinv, gates_at_p)
                s24 = ('no certified exit' if r24['K'] is None else
                       f"K={r24['K']}, maxGram={float(r24['G']):.2e}, write+={float(r24['bgram']):.2e}, "
                       f"gate err={float(r24['etaP']):.1e}, closes={r24['closes']}"
                       + (f", delta_adm>={r24['dadm']:.6f}" if r24['closes'] else ''))
                s53 = ('no certified exit' if r53['K'] is None else
                       f"K={r53['K']}, closes={r53['closes']}, delta_adm>={r53['dadm']:.6f}")
                r0 = None if p0 is None else chain_fp(d, p0, tau, dinv, gates_at_p)
                dad = '' if p0 is None else f", K(p0)={r0['K']}, delta_adm(p0)>={r0['dadm']:.6f}"
                print(f"    d={d:2d} tau={tau:6s}: p0 = {p0}{dad} | p=24: {s24} | p=53: {s53}")
        print(f"  [time so far {time.time() - T0:.1f}s]")


# ----------------------------------------------------------------------------------------------------------------------
print("\n=== [H] every p in [p0, 53]: closure, worst certified exit step, smallest delta_adm, smallest closure slack ===")
print("  (checks the monotonicity in u used to extend [D] from p0 to all p >= p0; slack = delta_inv - (max Gram bound")
print("   + write increase + gate error), minimum over p and over the Frobenius / spectral criteria)")
for dinv in ('1e-5', '1e-4'):
    for gates_at_p in (False, True):
        for d in (6, 8, 16):
            for tau in ('0.413', '0.01', '0.0001'):
                p0 = None
                for p in list(range(18, 40)) + [53]:
                    r = chain_fp(d, p, tau, dinv, gates_at_p)
                    if r['K'] is not None and r['closes']:
                        p0 = p; break
                if p0 is None:
                    print(f"  dinv={dinv} gates={'p-bit' if gates_at_p else 'fp64 '} d={d:2d} tau={tau:6s}: no p0"); continue
                allc, Kmax, dmin, slack = True, 0, None, None
                for p in range(p0, 54):
                    r = chain_fp(d, p, tau, dinv, gates_at_p)
                    if r['K'] is None or not r['closes']:
                        allc = False; break
                    Kmax = max(Kmax, r['K']); dmin = r['dadm'] if dmin is None else min(dmin, r['dadm'])
                    sl = min((iv.mpf(dinv) - (iv.mpf(r['G']) + iv.mpf(r['bgram']) + iv.mpf(r['etaP']))).a,
                             (iv.mpf(dinv) - (iv.mpf(r['G2']) + iv.mpf(r['bgram']))).a)
                    slack = sl if slack is None else min(slack, sl)
                print(f"  dinv={dinv} gates={'p-bit' if gates_at_p else 'fp64 '} d={d:2d} tau={tau:6s}: p0={p0}, "
                      f"closes for all p0<=p<=53: {allc}, max K = {Kmax}, min delta_adm = {dmin:.6f}, "
                      f"min slack = {float(slack):.3e}")
print(f"  [time so far {time.time() - T0:.1f}s]")

print("\n=== [E] per-step rounding bounds of [D] vs p-bit emulation (random basin states, max observed/bound) ===")


def skew_rand(rng, d):
    O = rng.standard_normal((d, d)); return O - O.T


rng = np.random.default_rng(11)
for d in (6, 8):
    for p in (12, 16, 24):
        u = uval(p)
        worst = dict(rY=0.0, dNS=0.0, gram=0.0, betaS=0.0)
        for rep in range(150):
            O = skew_rand(rng, d); O *= rng.uniform(0, 0.6928) / np.linalg.norm(O)
            Sg = rng.standard_normal((d, d)); Sg = Sg + Sg.T; Sg *= rng.uniform(0, 0.5e-5) / np.linalg.norm(Sg)
            P = rho(S5[rng.integers(120)], d)
            X = rnd(P @ expm(O) @ (np.eye(d) + Sg), p)
            h = [0.007, 0.015, 0.045][rep % 3]
            Yc, Xc, Ac = t2ns_parts(X, h, p)
            S = X.T @ (X ** 3); A = h * MU * 0.5 * (S - S.T)
            T = np.eye(d) + A + A @ A / 2; Yex = X @ T
            NSc = 0.5 * Yc @ (3 * np.eye(d) - Yc.T @ Yc)
            M = np.linalg.norm(X, 2); nA = np.linalg.norm(A); T2op = np.linalg.norm(T, 2)
            GY = Yex.T @ Yex - np.eye(d)
            rY, dYcF, dYc2, dNS, betaS = rounding_terms(d, u, iv.mpf(M), iv.mpf(nA), iv.mpf(T2op),
                                                        iv.mpf(np.linalg.norm(GY)), iv.mpf(np.linalg.norm(GY, 2)),
                                                        iv.mpf(h))
            o_rY = np.linalg.norm(Yc - Yex); o_dNS = np.linalg.norm(Xc - NSc)
            o_gram = dperp(Xc) - dperp(NSc)
            Up, _ = sp_polar(Xc); Ue, _ = sp_polar(Yex)
            ev = np.linalg.eigvals(Up.T @ Ue)
            o_bS = float(np.sqrt(np.sum(np.angle(ev) ** 2)))
            worst['rY'] = max(worst['rY'], o_rY / float(rY.b))
            worst['dNS'] = max(worst['dNS'], o_dNS / float(dNS.b))
            worst['gram'] = max(worst['gram'], o_gram / float((2 * dNS + dNS ** 2).b))
            worst['betaS'] = max(worst['betaS'], o_bS / float(betaS.b))
        print(f"  d={d} p={p:2d}: max observed/bound  ||Y_c-Y_ex|| {worst['rY']:.3f}, ||X+_c-NS(Y_c)|| {worst['dNS']:.3f}, "
              f"Gram increase {worst['gram']:.3f}, polar drift {worst['betaS']:.3f}  (all must be <= 1)")
print(f"  [time so far {time.time() - T0:.1f}s]")

print("\n=== [F] polar-factor perturbation bound ||polar(A)-polar(B)||_F <= 2||A-B||_F/(s_n(A)+s_n(B)) ===")
rng = np.random.default_rng(12)
worst = 0.0
for rep in range(4000):
    d = int(rng.integers(3, 9))
    Q = expm(skew_rand(rng, d))
    Sg = rng.standard_normal((d, d)); Sg = Sg + Sg.T; Sg *= 10 ** rng.uniform(-6, -1) / np.linalg.norm(Sg)
    A = Q @ (np.eye(d) + Sg)
    E = rng.standard_normal((d, d)); E *= 10 ** rng.uniform(-8, -2) / np.linalg.norm(E)
    UA, _ = sp_polar(A); UB, _ = sp_polar(A + E)
    sA = np.linalg.svd(A, compute_uv=False)[-1]; sB = np.linalg.svd(A + E, compute_uv=False)[-1]
    worst = max(worst, np.linalg.norm(UA - UB) / (2 * np.linalg.norm(E) / (sA + sB)))
adv = []
for eps in (1e-6, 1e-3, 1e-1):
    A = np.eye(4); E = np.zeros((4, 4)); E[0, 1], E[1, 0] = eps, -eps
    UA, _ = sp_polar(A); UB, _ = sp_polar(A + E)
    sB = np.linalg.svd(A + E, compute_uv=False)[-1]
    adv.append(np.linalg.norm(UA - UB) / (2 * np.linalg.norm(E) / (1 + sB)))
print(f"  random (4000 cases, d = 3..8): max ratio {worst:.4f};  skew perturbation of I (eps = 1e-6, 1e-3, 0.1): "
      f"ratios {[round(float(r), 6) for r in adv]}  (bound tight as eps -> 0)")

print("\n=== [G] spot check: one recursion step is non-decreasing in the starting distance S (other inputs fixed) ===")
worst_drop = mpf(0)
for h in ('0.007', '0.015', '0.045'):
    prev = None
    for i in range(0, 701):
        S = iv.mpf(i) / 1000 * mpf('0.6928')
        S1 = step_fp(S, D_IN, iv.mpf('1e-5'), iv.mpf('1e-5'), iv.mpf(h), 16, 0, iv.mpf(0))[0]
        if prev is not None:
            worst_drop = max(worst_drop, prev - S1.b)
        prev = S1.b
print(f"  grid of 701 values of S in [0, 0.6928] for h = 0.007, 0.015, 0.045: largest decrease of S_1 between grid "
      f"neighbours = {float(worst_drop):.3e} (0 means monotone on the grid)")
print(f"  [total time {time.time() - T0:.1f}s]")
