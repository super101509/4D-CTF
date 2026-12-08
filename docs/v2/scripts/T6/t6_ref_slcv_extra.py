"""T6 referee checks for section 6.3 (SLCV-RB, v2.0 section 8 row 2).

 1. Exact variance of a degree-2 U-statistic over M iid blocks Z_m (block = global coordinate b and K local
    replicas):  Var U = 2/(M(M-1)) [2(M-2) zeta1 + zeta2],  zeta1 = Var E[H(Z,Z')|Z], zeta2 = Var H(Z,Z').
    Checked against brute-force enumeration of the joint law (M = 3).
 2. Non-exchangeable replicas: replica k+1 is drawn from a pi(.|b)-PRESERVING but NON-REVERSIBLE kernel
    (random mixtures of exact north-west-corner self-couplings of pi(.|b), deterministic cyclic shifts for uniform conditionals).  Only the
    marginals of the replicas are pi(.|b).  Claim tested: Var U_F <= Var U_G still holds (proof: U_F is the
    average of the K^2 cross U-statistics U_kl, each with zeta1^kl <= zeta1 and zeta2^kl <= zeta2, then
    Minkowski).  Random instances + hill-climbing adversarial search for a violation.
 3. Budget convention: Var U_F(M blocks, K replicas) versus the Global estimator with M*K blocks.
All numbers are exact (enumeration of the block law), not Monte Carlo.
Run: OMP_NUM_THREADS=1 python3 -I t6_ref_slcv_extra.py   (prints only, writes nothing)
"""
import itertools
import numpy as np

rng = np.random.default_rng(777)


def hker(l1, g1, l2, g2):
    return 0.5 * (l1 - l2) * (g1 - g2)


def nw_coupling(pa, order):
    """north-west-corner (comonotone) coupling of pa (rows, natural order) with pa (columns visited in
    the given order): an EXACT self-coupling of pa (row sums = column sums = pa up to rounding)."""
    n = len(pa)
    C = np.zeros((n, n))
    r = pa.astype(float).copy()
    c = pa[list(order)].astype(float).copy()
    i = j = 0
    while i < n and j < n:
        m = min(r[i], c[j])
        C[i, order[j]] += m
        r[i] -= m; c[j] -= m
        if r[i] <= c[j]:
            i += 1
        else:
            j += 1
    return C


ORDERS = {}


def mixture_kernel(pa, weights):
    """P = diag(pa)^-1 sum_s weights_s C_s, C_s = NW coupling for the s-th permutation of the columns;
    preserves pa exactly and is in general non-reversible."""
    n = len(pa)
    if n not in ORDERS:
        ORDERS[n] = list(itertools.permutations(range(n)))
    C = sum(wt * nw_coupling(pa, o) for wt, o in zip(weights, ORDERS[n]))
    return C / pa[:, None]


def random_kernel(pa, conc=0.3):
    n = len(pa)
    nper = len(list(itertools.permutations(range(n)))) if n <= 5 else 0
    wts = rng.dirichlet(conc * np.ones(nper))
    return mixture_kernel(pa, wts)


def block_law(p, K, kernels):
    """states Z = (b, a_1..a_K); a_1 ~ pi(.|b), a_{k+1} ~ kernels[b](a_k, .)"""
    nb, na = p.shape
    pb = p.sum(1)
    pa_b = p / pb[:, None]
    states, w = [], []
    for b in range(nb):
        for ks in itertools.product(range(na), repeat=K):
            pr = pb[b] * pa_b[b, ks[0]]
            for k in range(1, K):
                pr *= kernels[b][ks[k - 1], ks[k]]
            if pr > 0:
                states.append((b,) + ks)
                w.append(pr)
    return states, np.array(w)


def ustat_var(Hmat, w, M):
    """exact variance of (2/(M(M-1))) sum_{m<n} H(Z_m, Z_n) for iid Z ~ w, H symmetric"""
    mean = w @ Hmat @ w
    h1 = Hmat @ w
    z1 = w @ (h1 - mean) ** 2
    z2 = w @ ((Hmat - mean) ** 2) @ w
    return 2.0 / (M * (M - 1)) * (2 * (M - 2) * z1 + z2), mean, z1, z2


def kernels_for(states, p, L, g, K):
    Ls = np.array([[L[s[0], a] for a in s[1:]] for s in states])
    gs = np.array([[g[s[0], a] for a in s[1:]] for s in states])
    HG = hker(Ls[:, None, 0], gs[:, None, 0], Ls[None, :, 0], gs[None, :, 0])
    HF = np.zeros_like(HG)
    Hkl = {}
    for k in range(K):
        for l in range(K):
            A = hker(Ls[:, None, k], gs[:, None, k], Ls[None, :, l], gs[None, :, l])
            HF += A
            Hkl[(k, l)] = 0.5 * (A + A.T)              # symmetrised cross kernel of U_kl
    HF /= K * K
    return HG, HF, Hkl


def brute_force(states, w, p, L, g, K, M):
    S = len(states)
    Ls = np.array([[L[s[0], a] for a in s[1:]] for s in states])
    gs = np.array([[g[s[0], a] for a in s[1:]] for s in states])
    idx = np.array(list(itertools.product(range(S), repeat=M)))
    W = np.prod(w[idx], axis=1)
    LL, GG = Ls[idx], gs[idx]
    UG = np.zeros(len(idx)); UF = np.zeros(len(idx)); c = 0
    for m in range(M):
        for n in range(M):
            if m != n:
                c += 1
                UG += hker(LL[:, m, 0], GG[:, m, 0], LL[:, n, 0], GG[:, n, 0])
                UF += hker(LL[:, m, :, None], GG[:, m, :, None], LL[:, n, None, :], GG[:, n, None, :]).mean(axis=(1, 2))
    UG /= c; UF /= c
    var = lambda U: float(W @ U ** 2 - (W @ U) ** 2)
    return var(UG), var(UF), float(W @ UF)


def instance(nb, na, corr):
    E = 1.5 * rng.standard_normal((nb, na))
    p = np.exp(-E); p /= p.sum()
    L = rng.standard_normal((nb, na))
    g = corr * L + np.sqrt(1 - corr ** 2) * rng.standard_normal((nb, na))
    return p, L, g


def truth(p, L, g):
    return float(np.sum(p * L * g) - np.sum(p * L) * np.sum(p * g))


# ------------------------------------------------------------------ 1. formula vs brute force
print("=== 1. Hoeffding variance formula vs brute-force enumeration (M = 3, K = 2, non-reversible replica kernels)")
worst = 0.0
for t in range(20):
    p, L, g = instance(2, 3, rng.uniform(-0.9, 0.9))
    pa_b = p / p.sum(1, keepdims=True)
    kers = [random_kernel(pa_b[b]) for b in range(2)]
    st, w = block_law(p, 2, kers)
    HG, HF, _ = kernels_for(st, p, L, g, 2)
    vG = ustat_var(HG, w, 3)[0]; vF, mF, _, _ = ustat_var(HF, w, 3)
    bG, bF, bmF = brute_force(st, w, p, L, g, 2, 3)
    worst = max(worst, abs(vG - bG) / bG, abs(vF - bF) / bF, abs(mF - truth(p, L, g)))
print("  20 instances: max relative deviation formula vs enumeration (and |E U_F - Cov|) = %.1e" % worst)

# ------------------------------------------------------------------ 2. non-exchangeable replicas
print("\n=== 2. non-exchangeable replicas (pi(.|b)-preserving, non-reversible kernels): Var U_F / Var U_G")
for (nb, na, K) in ((2, 3, 2), (2, 3, 3), (3, 4, 2), (2, 5, 2)):
    mx, mxz1, mxz2, mb, nonrev = 0.0, 0.0, 0.0, 0.0, 0.0
    for t in range(60):
        p, L, g = instance(nb, na, rng.uniform(-0.95, 0.95))
        pa_b = p / p.sum(1, keepdims=True)
        kers = [random_kernel(pa_b[b], conc=rng.uniform(0.05, 2.0)) for b in range(nb)]
        for b in range(nb):            # degree of non-reversibility |D P - (D P)^T| / |D P| ; exact invariance check
            DP = pa_b[b][:, None] * kers[b]
            nonrev = max(nonrev, np.abs(DP - DP.T).sum() / DP.sum())
            assert np.abs(pa_b[b] @ kers[b] - pa_b[b]).max() < 1e-13 and np.abs(kers[b].sum(1) - 1).max() < 1e-13
        st, w = block_law(p, K, kers)
        HG, HF, Hkl = kernels_for(st, p, L, g, K)
        _, _, z1, z2 = ustat_var(HG, w, 3)
        for kl, Hs in Hkl.items():
            _, _, a1, a2 = ustat_var(Hs, w, 3)
            mxz1 = max(mxz1, a1 / z1); mxz2 = max(mxz2, a2 / z2)
        for M in (2, 3, 5, 10, 50):
            vG, mG, _, _ = ustat_var(HG, w, M); vF, mF, _, _ = ustat_var(HF, w, M)
            mx = max(mx, vF / vG)
            mb = max(mb, abs(mF - truth(p, L, g)), abs(mG - truth(p, L, g)))
    print("  (nb,na,K)=(%d,%d,%d), 60 instances x M in {2,3,5,10,50}: max Var U_F/Var U_G = %.6f ; "
          "max zeta1^kl/zeta1 = %.4f ; max zeta2^kl/zeta2 = %.4f ; max |bias| = %.1e ; max non-reversibility %.2f" % (
              nb, na, K, mx, mxz1, mxz2, mb, nonrev))

# deterministic measure-preserving maps: uniform conditionals, replica k+1 = cyclic shift of replica k
print("  deterministic cyclic-shift replicas (pi(.|b) uniform, a_{k+1} = a_k + s_b mod na):")
mx = 0.0
for t in range(200):
    nb, na, K = 2, 4, 3
    pb = rng.dirichlet(np.ones(nb))
    p = pb[:, None] * np.ones((nb, na)) / na
    L = rng.standard_normal((nb, na)); g = rng.uniform(-1, 1) * L + rng.standard_normal((nb, na))
    kers = []
    for b in range(nb):
        s = rng.integers(1, na)
        kers.append(np.roll(np.eye(na), s, axis=1))
    st, w = block_law(p, K, kers)
    HG, HF, _ = kernels_for(st, p, L, g, K)
    for M in (2, 3, 10):
        mx = max(mx, ustat_var(HF, w, M)[0] / ustat_var(HG, w, M)[0])
print("    200 instances, M in {2,3,10}: max Var U_F/Var U_G = %.6f" % mx)

# adversarial hill climbing on (energy, L, g, coupling logits) to maximise Var U_F / Var U_G
print("  adversarial hill-climbing (nb=2, na=3, K=2, M=2 and M=10; 4 restarts x 400 steps; |E| <= 3, kernels checked exactly):")


def ratio_from(par, M, nb=2, na=3, K=2):
    E = 3.0 * np.tanh(par[:nb * na].reshape(nb, na) / 3.0)     # keep pi bounded away from 0 (well-posed kernels)
    p = np.exp(-E); p /= p.sum()
    L = par[nb * na:2 * nb * na].reshape(nb, na)
    g = par[2 * nb * na:3 * nb * na].reshape(nb, na)
    pa_b = p / p.sum(1, keepdims=True)
    kers = []
    off = 3 * nb * na
    nper = 6                                   # na = 3 -> 3! column orders
    for b in range(nb):
        th = par[off + b * nper: off + (b + 1) * nper]
        wts = np.exp(th - th.max()); wts /= wts.sum()
        kers.append(mixture_kernel(pa_b[b], wts))
        assert np.abs(pa_b[b] @ kers[b] - pa_b[b]).max() < 1e-13 and np.abs(kers[b].sum(1) - 1).max() < 1e-12
    st, w = block_law(p, K, kers)
    HG, HF, _ = kernels_for(st, p, L, g, K)
    vG = ustat_var(HG, w, M)[0]
    return ustat_var(HF, w, M)[0] / vG if vG > 1e-14 else 0.0


for M in (2, 10):
    best = 0.0
    for rs in range(4):
        par = rng.standard_normal(3 * 6 + 2 * 6) * 2
        cur = ratio_from(par, M)
        step = 1.0
        for it in range(400):
            cand = par + step * rng.standard_normal(par.size)
            r = ratio_from(cand, M)
            if r > cur:
                par, cur = cand, r
            elif it % 50 == 49:
                step *= 0.7
        best = max(best, cur)
    print("    M=%2d: largest Var U_F/Var U_G found = %.9f, i.e. 1 %+.1e (theorem: <= 1; equality when the replicas coincide)" % (M, best, best - 1))

# ------------------------------------------------------------------ 3. budget convention
print("\n=== 3. budget convention: Var U_F(M blocks, K replicas) / Var U_G(M*K blocks)  (> 1: Full is worse at equal sample count)")
# (a) L, g depend only on b (local replicas carry no information)
p = np.array([[0.3, 0.2], [0.1, 0.4]])
L = np.array([[1.0, 1.0], [-1.0, -1.0]]); g = np.array([[0.5, 0.5], [2.0, 2.0]])
pa_b = p / p.sum(1, keepdims=True)
for (M, K) in ((2, 2), (4, 2), (4, 4), (10, 4)):
    st, w = block_law(p, K, [np.tile(pa_b[b], (2, 1)) for b in range(2)])
    _, HF, _ = kernels_for(st, p, L, g, K)
    st1, w1 = block_law(p, 1, [np.tile(pa_b[b], (2, 1)) for b in range(2)])
    HG1, _, _ = kernels_for(st1, p, L, g, 1)
    print("  L,g functions of b only, (M,K)=(%2d,%d): Var U_F(M,K)/Var U_G(MK) = %.4f" % (
        M, K, ustat_var(HF, w, M)[0] / ustat_var(HG1, w1, M * K)[0]))
# (b) random instances with conditionally independent replicas
ratios = []
for t in range(200):
    p, L, g = instance(2, 3, rng.uniform(-0.95, 0.95))
    pa_b = p / p.sum(1, keepdims=True)
    K, M = 2, 4
    st, w = block_law(p, K, [np.tile(pa_b[b], (3, 1)) for b in range(2)])
    _, HF, _ = kernels_for(st, p, L, g, K)
    st1, w1 = block_law(p, 1, [np.tile(pa_b[b], (3, 1)) for b in range(2)])
    HG1, _, _ = kernels_for(st1, p, L, g, 1)
    HGM, _, _ = kernels_for(st, p, L, g, K)
    ratios.append((ustat_var(HF, w, M)[0] / ustat_var(HG1, w1, M * K)[0], ustat_var(HF, w, M)[0] / ustat_var(HGM, w, M)[0]))
ratios = np.array(ratios)
print("  200 random instances (nb=2, na=3, K=2, M=4, conditionally iid replicas): Var U_F/Var U_G(same M) in [%.3f, %.3f] ; "
      "Var U_F/Var U_G(M*K) in [%.3f, %.3f], fraction > 1: %.2f" % (
          ratios[:, 1].min(), ratios[:, 1].max(), ratios[:, 0].min(), ratios[:, 0].max(), np.mean(ratios[:, 0] > 1)))
