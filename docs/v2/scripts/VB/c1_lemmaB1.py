"""VB-1: Lemma B.1 checks.
 (i)  Gram identity T2^T T2 - I = A^4/4 (symbolic + numeric), PSD, det T2 = prod(1+t^4/4) >= 1
 (ii) delta_2(T2) <= ||A||_F^4/16 and delta_perp(T2) <= ||A||_F^4/(8 sqrt2): readings + adversarial
 (iii) global cubic polar-angle distortion ||Delta2(A)-A||_F <= ||A||_F^3/12, worst case
 (iv) eps4 transport bound |Delta4(Q)-Delta4(X)| <= sqrt(d)(M^3+M^2+M+1) eta(delta): readings
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sp
from scipy.optimize import minimize
from vb_lib import *

rng = np.random.default_rng(12345)

print("=== (i) Gram identity, symbolic (generic 4x4 and 5x5 skew) ===")
for n in (4, 5):
    syms = sp.symbols('a0:%d' % (n * (n - 1) // 2))
    A = sp.zeros(n, n)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            A[i, j] = syms[k]; A[j, i] = -syms[k]; k += 1
    T = sp.eye(n) + A + A * A / 2
    D = sp.expand(T.T * T - sp.eye(n) - (A ** 4) / 4)
    print(f"n={n}: T2^T T2 - I - A^4/4 == 0 symbolically: {all(sp.simplify(x) == 0 for x in D)}")

print("=== (i) numeric: identity residual, PSD, det formula, det>=1 ===")
worst_id = 0.0; worst_det = 0.0; min_det = np.inf; min_eig = np.inf
for d in range(2, 17):
    for scale in (1e-3, 0.1, 0.5, 1, 3, 10):
        for _ in range(20):
            A = rand_skew(d, rng, scale)
            T = T2(A)
            R = T.T @ T - np.eye(d) - 0.25 * np.linalg.matrix_power(A, 4)
            worst_id = max(worst_id, np.max(np.abs(R)) / max(1, np.max(np.abs(np.linalg.matrix_power(A, 4)))))
            th = angles(expm(A))  # not used for large A; use eigvals of A instead
            ev = np.linalg.eigvals(A)
            detf = np.prod(1 + np.abs(ev) ** 4 / 4) ** 0.5  # each pair counted twice -> sqrt
            dt = np.linalg.det(T)
            worst_det = max(worst_det, abs(dt - detf) / detf)
            min_det = min(min_det, dt)
            min_eig = min(min_eig, np.min(np.linalg.eigvalsh(sym(np.linalg.matrix_power(A, 4)))) / max(1e-300, np.max(np.abs(ev)) ** 4))
print(f"max rel. identity residual {worst_id:.2e}; max rel |det T2 - prod_j(1+t_j^4/4)| {worst_det:.2e}; "
      f"min det T2 {min_det:.6f}; min eig(A^4)/||A||_2^4 {min_eig:.2e}")

print("=== (ii) delta bounds: ratios delta/(||A||_F^4 c) (must be <= 1) ===")
def ratios(A):
    d = A.shape[0]
    T = T2(A)
    E = T.T @ T - np.eye(d)
    nf = np.linalg.norm(A, 'fro')
    r2 = np.linalg.norm(E, 2) / (nf ** 4 / 16)
    rp = np.linalg.norm(E, 'fro') / (nf ** 4 / (8 * SQ2))
    rp_alt = np.linalg.norm(E, 'fro') / (nf ** 4 / 16)  # alternative (wrong) pairing
    r2_alt = np.linalg.norm(E, 2) / (nf ** 4 / (8 * SQ2))
    return r2, rp, rp_alt, r2_alt
mx = np.zeros(4)
for d in range(2, 17):
    for _ in range(200):
        A = rand_skew(d, rng, rng.uniform(0.01, 3))
        mx = np.maximum(mx, ratios(A))
# adversarial: maximise each ratio over A (scale invariant -> fix ||A||_F=1)
def neg(i, d):
    iu = np.triu_indices(d, 1)
    def f(x):
        A = np.zeros((d, d)); A[iu] = x; A = A - A.T
        return -ratios(A)[i]
    return f
adv = np.zeros(4)
for d in (3, 4, 6, 8):
    for i in range(4):
        for r in range(4):
            x0 = rng.standard_normal(d * (d - 1) // 2)
            res = minimize(neg(i, d), x0, method='L-BFGS-B')
            adv[i] = max(adv[i], -res.fun)
print(f"random max: delta_2/(||A||^4/16)={mx[0]:.6f}, delta_perp/(||A||^4/(8sqrt2))={mx[1]:.6f}, "
      f"[alt: delta_perp/(||A||^4/16)={mx[2]:.6f}, delta_2/(||A||^4/(8sqrt2))={mx[3]:.6f}]")
print(f"adversarial max: {adv[0]:.9f}, {adv[1]:.9f}, [alt {adv[2]:.6f}, {adv[3]:.6f}]")
Q, A1 = coord_planes_rot(4, [0.7])
print("single plane (equality case):", ["%.12f" % v for v in ratios(A1)])

print("=== (iii) cubic polar-angle distortion ===")
def Delta2(A):
    """log of the polar factor of T2(A), computed in the eigenbasis of A (T2(A) normal)."""
    w, V = np.linalg.eig(A)
    p = 1 - 0.5 * np.abs(w) ** 2 * np.sign(np.imag(w)) ** 2 + w  # p(i t) = 1 - t^2/2 + i t
    p = 1 + w + 0.5 * w * w
    psi = np.angle(p)
    L = (V * (1j * psi)) @ np.linalg.inv(V)
    return np.real(L)
def Delta2_polar(A):
    from scipy.linalg import logm
    U = polar(T2(A))
    return np.real(logm(U))
def psi(t):
    return np.arctan2(t, 1 - t * t / 2)
import mpmath as mp
mp.mp.dps = 60
def psi_mp(t):
    t = mp.mpf(t)
    return mp.atan2(t, 1 - t * t / 2)
def ratio1(t):
    t = mp.mpf(t)
    return abs(psi_mp(t) - t) / (t ** 3 / 6)
ts = [10 ** (k / 50.0) for k in range(-400, 101)]   # 1e-8 .. 1e2
rs = [ratio1(t) for t in ts]
imax = max(range(len(ts)), key=lambda i: rs[i])
print(f"single-plane ratio |psi(t)-t|/(t^3/6) (60-digit mpmath), t in [1e-8,100]: max {mp.nstr(rs[imax], 15)} at t={ts[imax]:.1e}; "
      f"all < 1: {all(r < 1 for r in rs)}; ratio at t=1e-8,1e-3,0.1,0.5,1,2,5: "
      f"{[mp.nstr(ratio1(t), 10) for t in (1e-8, 1e-3, 0.1, 0.5, 1, 2, 5)]}")
# series check: psi(t)-t = t^3/6 - t^5/20 + O(t^7)
t = mp.mpf('1e-3'); print("series check (psi-t - t^3/6 + t^5/20)/t^7 at t=1e-3:", mp.nstr((psi_mp(t) - t - t**3/6 + t**5/20) / t**7, 8))
# derivative identities used in the proof
tt = np.linspace(0.01, 20, 2000); h = 1e-6
psi = lambda t: np.arctan2(t, 1 - t * t / 2)
num = (psi(tt + h) - psi(tt - h)) / (2 * h)
print(f"max |psi' - (1+t^2/2)/(1+t^4/4)| = {np.max(np.abs(num - (1+tt**2/2)/(1+tt**4/4))):.2e}")
errs = []
for d in (3, 5, 8):
    for _ in range(20):
        A = rand_skew(d, rng, 0.7)
        errs.append(np.max(np.abs(Delta2(A) - Delta2_polar(A))))
print(f"Delta2 eigen-construction vs logm(polar(T2)): max diff {max(errs):.2e}")
worst = 0.0
for d in range(2, 17):
    for _ in range(300):
        A = rand_skew(d, rng, rng.choice([0.03, 0.1, 0.3, 1, 3, 10]) / np.sqrt(d))
        nf = np.linalg.norm(A, 'fro')
        worst = max(worst, np.linalg.norm(Delta2(A) - A, 'fro') / (nf ** 3 / 12))
print(f"random multi-plane (||A||_F >= ~0.03) max ratio ||Delta2-A||/(||A||^3/12) = {worst:.6f}")
def ratio_k(tv):
    tv = [abs(mp.mpf(x)) for x in tv]
    num = mp.sqrt(2 * sum((psi_mp(t) - t) ** 2 for t in tv))
    den = (2 * sum(t ** 2 for t in tv)) ** mp.mpf(1.5) / 12
    return num / den
best = mp.mpf(0); arg = None
for k in (1, 2, 3, 4, 8):
    for _ in range(40):
        x0 = rng.uniform(1e-4, 3, size=k)
        res = minimize(lambda x: -float(ratio_k(x)), x0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-13, 'maxiter': 4000})
        v = ratio_k(res.x)
        if v > best:
            best, arg = v, res.x
print(f"adversarial (mpmath, angles, k<=8 planes) sup ratio found = {mp.nstr(best, 12)} at angles {np.round(np.sort(np.abs(arg))[::-1], 6)} (sup=1 only as ||A||->0 in one plane)")

print("=== (iv) eps4 transport bound readings ===")
def transport_ratio(X, Mread, eread):
    d = X.shape[0]
    Q = polar(X)
    lhs = abs(delta4(Q) - delta4(X))
    dl = dperp(X)
    if Mread == 'maxabs':
        M = np.max(np.abs(X))
    elif Mread == 'spec':
        M = np.linalg.norm(X, 2)
    elif Mread == 'max(maxabs,1)':
        M = max(1.0, np.max(np.abs(X)))
    elif Mread == 'sqrt(1+delta)':
        M = np.sqrt(1 + dl)
    if eread == 'exact':
        eta = np.linalg.norm(X - Q, 'fro')
    elif eread == 'delta/2':
        eta = dl / 2
    elif eread == '1-sqrt(1-delta)':
        eta = 1 - np.sqrt(1 - dl)
    elif eread == 'delta':
        eta = dl
    rhs = np.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * eta
    return lhs / rhs
Mreads = ['maxabs', 'spec', 'max(maxabs,1)', 'sqrt(1+delta)']
ereads = ['exact', 'delta/2', '1-sqrt(1-delta)', 'delta']
def make_X(Q, K):
    return Q @ (np.eye(Q.shape[0]) + K)
results = {}
for Mr in Mreads:
    for er in ereads:
        results[(Mr, er)] = 0.0
# structured worst cases: X = (1-e)P and X=(1+e)P
for d in (3, 8, 16):
    for e in (1e-6, 5e-6, 1e-4, 1e-2):
        for sgn in (-1, 1):
            X = (1 + sgn * e) * np.eye(d)
            for Mr in Mreads:
                for er in ereads:
                    results[(Mr, er)] = max(results[(Mr, er)], transport_ratio(X, Mr, er))
# random near-orthogonal and adversarial
for d in (3, 6, 8, 16):
    for _ in range(200):
        Q = rand_SO(d, rng) if rng.random() < 0.5 else coord_planes_rot(d, rng.uniform(0, 0.8, size=rng.integers(1, d // 2 + 1)))[0]
        K = sym(rng.standard_normal((d, d)))
        K *= rng.choice([1e-6, 1e-4, 1e-2]) / np.linalg.norm(K)
        X = make_X(Q, K)
        for Mr in Mreads:
            for er in ereads:
                results[(Mr, er)] = max(results[(Mr, er)], transport_ratio(X, Mr, er))
for (Mr, er), v in results.items():
    print(f"  M={Mr:15s} eta={er:16s}: max ratio LHS/RHS = {v:.9f} {'VIOLATED' if v > 1 else ''}")

# adversarial optimisation for the most plausible readings at delta ~ 1e-5 and 1e-2
def adv_transport(d, Mr, er, size, restarts=4):
    iu = np.triu_indices(d, 1); iud = np.triu_indices(d, 0)
    na = len(iu[0]); ns = len(iud[0])
    def f(x):
        A = np.zeros((d, d)); A[iu] = x[:na]; A = A - A.T
        S = np.zeros((d, d)); S[iud] = x[na:]; S = S + S.T - np.diag(np.diag(S))
        nS = np.linalg.norm(S)
        if nS == 0:
            return 0.0
        S = S / nS * size
        X = expm(A) @ (np.eye(d) + S)
        return -transport_ratio(X, Mr, er)
    best = 0
    for r in range(restarts):
        x0 = np.concatenate([0.3 * rng.standard_normal(na), rng.standard_normal(ns)])
        res = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-14})
        best = max(best, -res.fun)
    return best
for size in (1e-5, 1e-2):
    for Mr, er in [('maxabs', 'exact'), ('maxabs', 'delta/2'), ('maxabs', '1-sqrt(1-delta)'), ('spec', '1-sqrt(1-delta)'), ('sqrt(1+delta)', 'delta/2')]:
        v = max(adv_transport(d, Mr, er, size) for d in (3, 4))
        print(f"  adversarial (d=3,4, ||K||={size:g}) M={Mr}, eta={er}: max ratio {v:.9f} {'VIOLATED' if v > 1 else ''}")

print("=== eps4 values implied by s_exit = sqrt((0.413-eps4)/2) = 0.454379 ===")
for d in (6, 8, 16):
    for name, eta in [('delta/2', 0.5e-5), ('1-sqrt(1-delta)', 1 - np.sqrt(1 - 1e-5)), ('delta', 1e-5)]:
        M = np.sqrt(1 + 1e-5)
        e4 = np.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * eta
        print(f"  d={d:2d} eta={name:16s}: eps4={e4:.6e}, s_exit={np.sqrt((0.413 - e4) / 2):.7f}")
print(f"  eps4=0: s_exit={np.sqrt(0.413/2):.7f}; implied eps4 from 0.454379: {0.413 - 2*0.454379**2:.4e} (rounding window "
      f"[{0.413 - 2*0.4543795**2:.3e}, {0.413 - 2*0.4543785**2:.3e}])")
