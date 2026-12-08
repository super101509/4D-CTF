"""Global entry lemma (v2.0 Sec 4.2): Delta4(Q) < 1  =>  P0 (argmax signed permutation) in B_d^+ and d_F(Q,P0) < sqrt2*pi/4.
Random + adversarial test: sample Q near/inside the critical region, keep those with Delta4<1, check det P0=+1,
argmax rows form a permutation, and geodesic distance < 1.110721; report the worst margin."""
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import minimize
rng = np.random.default_rng(2026)
D4 = lambda Q: Q.shape[0] - np.sum(Q**4)
def check(Q):
    d = Q.shape[0]; rows = np.argmax(np.abs(Q), axis=0)
    if len(set(rows)) < d: return 'not_perm', None
    P = np.zeros((d, d))
    for b, a in enumerate(rows): P[a, b] = np.sign(Q[a, b])
    if np.linalg.det(P) < 0: return 'det_neg', None
    L = np.real(logm(P.T @ Q)); return 'ok', np.linalg.norm(L)
bad = 0; n_in = 0; worst = 0.0
for trial in range(60000):
    d = int(rng.integers(2, 9)); A = rng.standard_normal((d, d)); A = A - A.T
    k = rng.integers(1, d // 2 + 1)
    if trial % 2:   # sparse oblique multi-plane
        Qf, _ = np.linalg.qr(rng.standard_normal((d, d))); A = np.zeros((d, d))
        for j in range(k):
            u, v = Qf[:, 2 * j], Qf[:, 2 * j + 1]; A += rng.uniform(0.1, 1) * (np.outer(v, u) - np.outer(u, v))
    A /= np.linalg.norm(A); s = rng.uniform(0.3, 3.0)
    Q = expm(s * A)
    # random signed-permutation left/right multiplications (Delta4 invariant)
    Q = Q[rng.permutation(d)] * rng.choice([-1, 1], d)[:, None]
    if np.linalg.det(Q) < 0: Q[0] = -Q[0]
    if D4(Q) < 1:
        n_in += 1; st, dist = check(Q)
        if st != 'ok' or dist >= np.sqrt(2) * np.pi / 4: bad += 1
        else: worst = max(worst, dist)
print("random: samples with Delta4<1: %d ; violations: %d ; max d_F(Q,P0) = %.6f (bound %.6f)" % (n_in, bad, worst, np.sqrt(2) * np.pi / 4))
# adversarial: maximise d_F(Q, P0) subject to Delta4(Q) <= 1 - 1e-9 (penalty), Q = exp(A) near the identity cell
def skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T
best = 0.0
for d in (2, 3, 4, 5, 6, 8):
    m = d * (d - 1) // 2
    for k in range(6):
        def f(x):
            Q = expm(skew(x, d)); v = D4(Q)
            st, dist = check(Q)
            if st != 'ok': return 10.0
            return -dist + 1e3 * max(0.0, v - (1 - 1e-9))
        x0 = rng.standard_normal(m); x0 *= rng.uniform(0.5, 1.1) / np.linalg.norm(x0)
        r = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-10, 'fatol': 1e-12})
        Q = expm(skew(r.x, d))
        if D4(Q) < 1: best = max(best, check(Q)[1])
print("adversarial: max d_F(Q,P0) over Delta4<1 = %.6f (must be < %.6f)" % (best, np.sqrt(2) * np.pi / 4))
