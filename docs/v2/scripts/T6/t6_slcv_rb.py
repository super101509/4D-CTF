"""T6 / SLCV-RB (v2.0 Thm C.1): finite-batch (M, K_loc) estimators of the score covariance
    vartheta = Cov_pi(L, g),  g = d_theta E,   grad J_T = -(1/T) vartheta,
with the degree-2 kernel h(x,x') = (L(x)-L(x'))(g(x)-g(x'))/2  (E h(X,X') = Cov(L,g) for independent X,X' ~ pi).

Sampling scheme: M independent samples; sample m = (b_m, a_{m,1..K}) with b_m ~ pi_B and
replicas a_{m,k} ~ pi(a | b_m) conditionally iid.  Estimators:
  Global  U_G = mean_{m != n} h(x_{m,1}, x_{n,1})                      (replica 1 only)
  Full    U_F = mean_{m != n} mean_{k,l} h(x_{m,k}, x_{n,l})         (= E[U_G | symmetric sigma-algebra])
  Partial U_P = mean_j mean_{k,l} h(x_{2j-1,k}, x_{2j,l})            (subgroup NOT containing S_M)
  Pooled  U_W = mean over all ordered pairs of distinct (m,k) != (n,l) (includes same-sample replica pairs)
All means/variances below are EXACT (full enumeration of the joint law), not Monte Carlo.
"""
import itertools
import numpy as np

rng = np.random.default_rng(12345)


def make_instance(nb, na, T=1.0, scale=1.5, corr=None):
    E = scale * rng.standard_normal((nb, na))
    p = np.exp(-E / T); p /= p.sum()
    L = rng.standard_normal((nb, na))
    g = rng.standard_normal((nb, na))
    if corr is not None:           # make g partly (anti)aligned with L to mimic contrastive losses
        g = corr * L + np.sqrt(1 - corr ** 2) * g
    return p, L, g


def exact_moments(p, L, g, M, K):
    nb, na = p.shape
    pb = p.sum(1)
    pa_b = p / pb[:, None]
    # per-sample states: (b, a_1..a_K)
    states = [(b,) + ks for b in range(nb) for ks in itertools.product(range(na), repeat=K)]
    S = len(states)
    w1 = np.array([pb[s[0]] * np.prod([pa_b[s[0], a] for a in s[1:]]) for s in states])
    Ls = np.array([[L[s[0], a] for a in s[1:]] for s in states])   # S x K
    gs = np.array([[g[s[0], a] for a in s[1:]] for s in states])
    idx = np.array(list(itertools.product(range(S), repeat=M)))     # S^M x M
    W = np.prod(w1[idx], axis=1)
    LL = Ls[idx]; GG = gs[idx]                                      # S^M x M x K

    def h(l1, g1, l2, g2):
        return 0.5 * (l1 - l2) * (g1 - g2)

    UG = np.zeros(len(idx)); UF = np.zeros(len(idx)); cnt = 0
    for m in range(M):
        for n in range(M):
            if m == n:
                continue
            cnt += 1
            UG += h(LL[:, m, 0], GG[:, m, 0], LL[:, n, 0], GG[:, n, 0])
            UF += h(LL[:, m, :, None], GG[:, m, :, None], LL[:, n, None, :], GG[:, n, None, :]).mean(axis=(1, 2))
    UG /= cnt; UF /= cnt
    UP = np.zeros(len(idx)) if M % 2 == 0 else None
    if M % 2 == 0:
        for j in range(M // 2):
            UP += h(LL[:, 2 * j, :, None], GG[:, 2 * j, :, None], LL[:, 2 * j + 1, None, :], GG[:, 2 * j + 1, None, :]).mean(axis=(1, 2))
        UP /= (M // 2)
    # pooled: all distinct (m,k) != (n,l)
    flatL = LL.reshape(len(idx), M * K); flatG = GG.reshape(len(idx), M * K)
    UW = np.zeros(len(idx)); c2 = 0
    for u in range(M * K):
        for v in range(M * K):
            if u != v:
                UW += h(flatL[:, u], flatG[:, u], flatL[:, v], flatG[:, v]); c2 += 1
    UW /= c2
    mean = lambda U: float(np.sum(W * U))
    var = lambda U: float(np.sum(W * U ** 2) - mean(U) ** 2)
    truth = float(np.sum(p * L * g) - np.sum(p * L) * np.sum(p * g))
    out = dict(truth=truth, G=(mean(UG), var(UG)), F=(mean(UF), var(UF)), W=(mean(UW), var(UW)))
    if UP is not None:
        out["P"] = (mean(UP), var(UP))
    return out


print("=== 1. exact unbiasedness and Var(Full) <= Var(Global) on random nonlinear Gibbs instances")
tot = 0; maxbias_all = 0.0
for (nb, na, M, K) in ((3, 2, 2, 1), (3, 2, 2, 2), (3, 2, 2, 3), (3, 2, 3, 2), (2, 3, 3, 2), (3, 2, 4, 2)):
    worstF, bestF, maxbias = 0.0, np.inf, 0.0
    for t in range(40):
        p, L, g = make_instance(nb, na, corr=rng.uniform(-0.95, 0.95))
        o = exact_moments(p, L, g, M, K)
        maxbias = max(maxbias, abs(o["G"][0] - o["truth"]), abs(o["F"][0] - o["truth"]))
        worstF = max(worstF, o["F"][1] / o["G"][1]); bestF = min(bestF, o["F"][1] / o["G"][1])
        tot += 1
    maxbias_all = max(maxbias_all, maxbias)
    print("  (nb,na,M,K)=(%d,%d,%d,%d): 40 instances, max|bias| = %.1e, Var(Full)/Var(Global) in [%.4f, %.6f]" % (
        nb, na, M, K, maxbias, bestF, worstF))
print("  total %d instances, max |bias| = %.2e (theorem: 0) ; Var(Full)/Var(Global) <= 1 always, = 1 iff K = 1" % (tot, maxbias_all))

print("\n=== 2. partial symmetrisation (fixed matching, replica-averaged): unbiased but Var can exceed Var(Global)")
best = None
for t in range(400):
    p, L, g = make_instance(3, 2, scale=rng.uniform(0.5, 3.0), corr=rng.uniform(-0.95, 0.95))
    o = exact_moments(p, L, g, 4, 2)
    r = o["G"][1] / o["P"][1]
    if best is None or r < best[0]:
        best = (r, o, p, L, g)
r, o, p, L, g = best
print("  random search over 400 instances (M=4, K=2): min Var(Global)/Var(Partial) = %.4f  (< 1 means Partial is worse)" % r)
print("  that instance: truth Cov = %+.6f ; means G/F/P = %+.6f %+.6f %+.6f ; Var G/F/P = %.6f %.6f %.6f" % (
    o["truth"], o["G"][0], o["F"][0], o["P"][0], o["G"][1], o["F"][1], o["P"][1]))
print("  variance-reduction factors relative to Global: Full %.3fx, Partial %.3fx" % (o["G"][1] / o["F"][1], o["G"][1] / o["P"][1]))
# a hand-built instance: L, g depend only on the global coordinate b (local replicas carry no information)
p = np.array([[0.2, 0.1], [0.15, 0.15], [0.25, 0.15]])
L = np.array([[1.0, 1.0], [-1.0, -1.0], [0.0, 0.0]])
g = np.array([[1.0, 1.0], [1.0, 1.0], [-2.0, -2.0]])
o = exact_moments(p, L, g, 4, 2)
print("  hand-built (L,g functions of b only): Var G/F/P = %.6f %.6f %.6f -> Global/Partial = %.4f, Global/Full = %.4f" % (
    o["G"][1], o["F"][1], o["P"][1], o["G"][1] / o["P"][1], o["G"][1] / o["F"][1]))
# Hoeffding check: zeta1 = Var(E[h(X,X')|X]), delta = Var(h) - 2 zeta1 ; Var_G = 4z1/M + 2d/(M(M-1)), Var_P = 4z1/M + 2d/M
pf, Lf, gf = p.ravel(), L.ravel(), g.ravel()
Hk = 0.5 * (Lf[:, None] - Lf[None, :]) * (gf[:, None] - gf[None, :])
th_ = pf @ Hk @ pf
h1 = Hk @ pf - th_
z1 = pf @ h1 ** 2
z2 = pf @ (Hk - th_) ** 2 @ pf
dl = z2 - 2 * z1
M_ = 4
print("  Hoeffding: zeta1 = %.6f, delta = %.6f ; predicted Var_G = %.6f, Var_P = %.6f, ratio (2z1+d/(M-1))/(2z1+d) = %.4f" % (
    z1, dl, 4 * z1 / M_ + 2 * dl / (M_ * (M_ - 1)), 4 * z1 / M_ + 2 * dl / M_, (2 * z1 + dl / (M_ - 1)) / (2 * z1 + dl)))

print("\n=== 3. pooling same-sample replica pairs (not an orbit of the base kernel) is biased")
mb = 0.0; merr = 0.0
for t in range(100):
    p, L, g = make_instance(3, 2, corr=rng.uniform(-0.95, 0.95))
    o = exact_moments(p, L, g, 3, 2)
    pb = p.sum(1); EL = (p * L).sum(1) / pb; Eg = (p * g).sum(1) / pb
    covB = pb @ (EL * Eg) - (pb @ EL) * (pb @ Eg)          # Cov(E[L|B], E[g|B])
    f = (2 - 1) / (3 * 2 - 1)                               # (K-1)/(MK-1)
    merr = max(merr, abs((o["W"][0] - o["truth"]) - (-f * covB)))
    mb = max(mb, abs(o["W"][0] - o["truth"]))
print("  pooled estimator (M=3,K=2), 100 instances: max |bias| = %.4f ; max |bias - (-(K-1)/(MK-1) Cov(E[L|B],E[g|B]))| = %.1e" % (mb, merr))

print("\n=== 4. correlated (Markov-chain) samples break unbiasedness: X1 ~ pi, X2 ~ P(X1,.) (Metropolis)")
p, L, g = make_instance(3, 3, corr=0.6)
pf = p.ravel(); Lf = L.ravel(); gf = g.ravel(); n = pf.size
P = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        if i != j:
            P[i, j] = (1.0 / (n - 1)) * min(1.0, pf[j] / pf[i])
    P[i, i] = 1 - P[i].sum()
truth = pf @ (Lf * gf) - (pf @ Lf) * (pf @ gf)
for steps in (1, 2, 5, 20):
    Pk = np.linalg.matrix_power(P, steps)
    joint = pf[:, None] * Pk
    Eh = np.sum(joint * 0.5 * (Lf[:, None] - Lf[None, :]) * (gf[:, None] - gf[None, :]))
    print("  lag %2d: E[h(X_1, X_{1+lag})] = %+.6f vs Cov = %+.6f (relative bias %+.3f)" % (steps, Eh, truth, (Eh - truth) / truth))

print("\n=== 5. replicas from a pi(.|b)-invariant local Markov chain started at an exact draw (not exchangeable)")


def exact_moments_chain(p, L, g, M, K, lazy=0.3):
    """replica 1 ~ pi(a|b); replica k+1 ~ P_b(replica k, .), P_b = lazy Metropolis kernel reversible wrt pi(.|b)."""
    nb, na = p.shape
    pb = p.sum(1); pa_b = p / pb[:, None]
    Pb = np.zeros((nb, na, na))
    for b in range(nb):
        for i in range(na):
            for j in range(na):
                if i != j:
                    Pb[b, i, j] = (1 - lazy) / (na - 1) * min(1.0, pa_b[b, j] / pa_b[b, i])
            Pb[b, i, i] = 1 - Pb[b, i].sum()
    states = [(b,) + ks for b in range(nb) for ks in itertools.product(range(na), repeat=K)]
    w1 = []
    for s in states:
        b, ks = s[0], s[1:]
        pr = pb[b] * pa_b[b, ks[0]]
        for k in range(1, K):
            pr *= Pb[b, ks[k - 1], ks[k]]
        w1.append(pr)
    w1 = np.array(w1)
    S = len(states)
    Ls = np.array([[L[s[0], a] for a in s[1:]] for s in states]); gs = np.array([[g[s[0], a] for a in s[1:]] for s in states])
    idx = np.array(list(itertools.product(range(S), repeat=M)))
    W = np.prod(w1[idx], axis=1); LL = Ls[idx]; GG = gs[idx]
    h = lambda l1, g1, l2, g2: 0.5 * (l1 - l2) * (g1 - g2)
    UG = np.zeros(len(idx)); UF = np.zeros(len(idx)); cnt = 0
    for m in range(M):
        for n in range(M):
            if m != n:
                cnt += 1
                UG += h(LL[:, m, 0], GG[:, m, 0], LL[:, n, 0], GG[:, n, 0])
                UF += h(LL[:, m, :, None], GG[:, m, :, None], LL[:, n, None, :], GG[:, n, None, :]).mean(axis=(1, 2))
    UG /= cnt; UF /= cnt
    mean = lambda U: float(np.sum(W * U)); var = lambda U: float(np.sum(W * U ** 2) - mean(U) ** 2)
    truth = float(np.sum(p * L * g) - np.sum(p * L) * np.sum(p * g))
    return truth, mean(UG), mean(UF), var(UG), var(UF)


mx, mb = 0.0, 0.0
for t in range(120):
    p, L, g = make_instance(2, 3, corr=rng.uniform(-0.95, 0.95))
    tr, mG, mF, vG, vF = exact_moments_chain(p, L, g, 3, 3, lazy=rng.uniform(0.0, 0.9))
    mx = max(mx, vF / vG); mb = max(mb, abs(mF - tr), abs(mG - tr))
print("  120 instances (nb=2, na=3, M=3, K=3, random laziness): max|bias| = %.1e ; max Var(Full)/Var(Global) = %.6f (<= 1)" % (mb, mx))
