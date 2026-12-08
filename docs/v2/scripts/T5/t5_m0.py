# T5: exact S5 prefix-product tracking by the M0 coprocessor with noisy analog writes and p-bit arithmetic.
# Variants per token n (state X, write W_n = fl(rho(sigma_n) E_n), E_n in SO(d), d_F(E_n, I) = delta_w):
#   snap : X <- rho(dec(X W_n))                    (3A decode + re-embed; state exactly in rho(S5))
#   regen: X <- Reg(fl(X W_n)), output dec(X)       (triple entry gate -> T2+NS steps -> exit gate Delta4 <= tau)
#          NOTE (referee): Reg here is the draft's literal protocol (exit test BEFORE the first step, so a token
#          may take 0 steps); section [3] reports the number of zero-step tokens.  The corrected protocol (at least
#          one T2+NS step per token) is exercised in t5_regen_fp.py [B].
#   none : X <- fl(X W_n),     output dec(X)        (isometric product, no error correction)
# Conventions shared with chapter 2 (scratchpad T2/t2lib.py):
#   delta_perp(X) = ||X^T X - I||_F ;  eps4(d, delta) = sqrt d (1+M+M^2+M^3) eta,  M = sqrt(1+delta),
#   eta = delta / (1 + sqrt(1-delta));  r_in = sqrt((0.960 - 2 eps4)/2);  r_out(tau) = asin(sqrt(tau+eps4))/sqrt2.
#   T2+NS schedule = chapter 2's proved best 3-shell schedule, fixed index: 10 x h=0.007, 14 x h=0.015, then
#   h=0.045 (mu = 8, one NS sweep); chapter 2 certifies exit from d_F <= s_acc within 12 steps (tau = 0.413).
# Arithmetic: native float64, or emulated p-bit significands with per-flop rounding in every GEMM (p = 24, 11, 8);
#   the exponent range is not emulated; gate statistics (det, delta_perp, Delta4) are evaluated in float64.
import os, sys, math, itertools, time
import numpy as np
from scipy.linalg import expm, logm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MU = 8.0
S5 = list(itertools.permutations(range(5)))
def comp(a, b): return tuple(a[b[i]] for i in range(5))
def sgn(p):
    s, seen = 1, set()
    for i in range(5):
        if i in seen: continue
        j, L = i, 0
        while j not in seen: seen.add(j); j = p[j]; L += 1
        s *= (-1) ** (L - 1)
    return s
def rho(p, d):
    M = np.zeros((d, d)); M[list(p), range(5)] = 1
    for k in range(5, d - 1): M[k, k] = 1
    M[d - 1, d - 1] = sgn(p); return M
RHO = {d: {p: rho(p, d) for p in S5} for d in (6, 8)}

def dec_signed(X):
    """column-argmax decoding onto the signed permutation group B_d; None if two columns collide"""
    d = X.shape[0]
    rows = np.argmax(np.abs(X), axis=0)
    if len(set(rows.tolist())) != d: return None
    P = np.zeros((d, d)); P[rows, np.arange(d)] = np.sign(X[rows, np.arange(d)]); return P
def dec(X):
    """column-argmax decoding followed by the membership test for rho_d(S5); returns sigma or None"""
    d = X.shape[0]
    rows = np.argmax(np.abs(X), axis=0)
    if len(set(rows.tolist())) != d: return None
    signs = np.sign(X[rows, np.arange(d)])
    if any(rows[b] != b or signs[b] != 1 for b in range(5, d - 1)): return None
    if any(rows[b] >= 5 or signs[b] != 1 for b in range(5)): return None
    p = tuple(int(r) for r in rows[:5])
    if rows[d - 1] != d - 1 or signs[d - 1] != sgn(p): return None
    return p

# ---------- p-bit arithmetic emulation ----------
def rnd(x, p):
    if p is None: return x
    m, e = np.frexp(x)
    return np.ldexp(np.round(m * 2.0 ** p) / 2.0 ** p, e)
def mm(A, B, p):
    if p is None: return A @ B
    C = np.zeros((A.shape[0], B.shape[1]))
    for k in range(A.shape[1]):
        C = rnd(C + rnd(np.outer(A[:, k], B[k, :]), p), p)
    return C

def delta4(X): return X.shape[0] - float(np.sum(X ** 4))
def dperp(X): return float(np.linalg.norm(X.T @ X - np.eye(X.shape[0])))
def eps4_of(d, delta):
    M = math.sqrt(1.0 + delta); eta = delta / (1.0 + math.sqrt(1.0 - delta))
    return math.sqrt(d) * (1 + M + M ** 2 + M ** 3) * eta

def t2ns(X, h, p):
    d = X.shape[0]; I = np.eye(d)
    X3 = rnd(rnd(X * X, p) * X, p)
    S = mm(X.T, X3, p)
    A = rnd(h * MU * rnd(0.5 * (S - S.T), p), p)
    T = rnd(rnd(I + A, p) + rnd(0.5 * mm(A, A, p), p), p)
    Y = mm(X, T, p)
    G = mm(Y.T, Y, p)
    return rnd(0.5 * mm(Y, rnd(3 * I - G, p), p), p)

def h_sched(k):
    return 0.007 if k < 10 else (0.015 if k < 24 else 0.045)

def regen(Y, p, dinv, tau_exit, Kmax=400):
    d = Y.shape[0]; e4 = eps4_of(d, dinv)
    if not (np.linalg.det(Y) > 0): return Y, 'REJECT_DET_NONPOS', 0
    if dperp(Y) > dinv: return Y, 'REJECT_ORTH_DEFECT', 0
    if delta4(Y) > 0.960 - e4: return Y, 'REJECT_DELTA4_OUT_OF_BASIN', 0
    X, k = Y, 0
    while delta4(X) > tau_exit:
        X = t2ns(X, h_sched(k), p); k += 1
        if k >= Kmax: return X, 'NO_EXIT', k
    return X, 'OK', k

def polar(X):
    U_, s_, Vt = np.linalg.svd(X); return U_ @ Vt
def skew_log(F):
    L = np.real(logm(F)); return 0.5 * (L - L.T)

def run(variant, d, N, delta_w, mode, p=None, dinv=1e-5, tau_exit=0.413, seed=0):
    rng = np.random.default_rng(seed)
    X = np.eye(d); g = tuple(range(5))
    first_fail, n_exact, rejects, maxsteps, max_d4_in, max_dp_in = None, 0, 0, 0, 0.0, 0.0
    minsteps, zerosteps = 10 ** 9, 0      # referee addition: the literal protocol may exit after 0 steps
    iu = np.triu_indices(d, 1)
    for n in range(1, N + 1):
        sig = S5[rng.integers(120)]; R = RHO[d][sig]; g_new = comp(g, sig)
        if mode == 'random':
            O = np.zeros((d, d)); O[iu] = rng.standard_normal(len(iu[0])); O = O - O.T
        else:  # adversarial
            if variant == 'snap':
                O = np.zeros((d, d)); O[0, 1] = -1; O[1, 0] = 1     # worst single coordinate plane
            else:
                F = RHO[d][g].T @ polar(X)                 # residual w.r.t. the exact prefix product
                O = skew_log(R.T @ F @ R)                  # push further along the residual
                if np.linalg.norm(O) < 1e-9:
                    O = np.zeros((d, d)); O[0, 1] = -1; O[1, 0] = 1
        O = O / np.linalg.norm(O)
        W = rnd(R @ expm(delta_w * O), p)
        if variant == 'snap':
            Y = RHO[d][g] @ W                               # signed permutation times W: exact in any format
            s_hat = dec(Y)
            X = RHO[d][s_hat] if s_hat is not None else Y
        elif variant == 'regen':
            Y = mm(X, W, p)
            max_d4_in = max(max_d4_in, delta4(Y)); max_dp_in = max(max_dp_in, dperp(Y))
            X, status, k = regen(Y, p, dinv, tau_exit)
            maxsteps = max(maxsteps, k); minsteps = min(minsteps, k); zerosteps += (k == 0)
            if status != 'OK': rejects += 1
            s_hat = dec(X)
        else:
            X = mm(X, W, p); s_hat = dec(X)
        g = g_new
        if s_hat == g: n_exact += 1
        elif first_fail is None: first_fail = n
    return n_exact, first_fail, rejects, maxsteps, max_d4_in, max_dp_in, minsteps, zerosteps

def adm_bound(d, dinv, tau_exit):
    e4 = eps4_of(d, dinv)
    r_in = math.sqrt(max(0.0, 0.960 - 2 * e4) / 2)
    r_out = math.asin(math.sqrt(min(1.0, tau_exit + e4))) / math.sqrt(2)
    return r_in - r_out, r_in, r_out, e4

T0 = time.time()
print("=== [1] certified write-noise radius delta_adm = r_in - r_out(tau)  (chapter-2 eps4 convention) ===")
for d in (6, 8):
    for dinv, tau in ((1e-5, 0.413), (1e-5, 1e-4), (1e-2, 0.05), (5e-2, 0.2)):
        a, ri, ro, e4 = adm_bound(d, dinv, tau)
        print(f"  d={d} delta_inv={dinv:g} tau={tau:g}: eps4={e4:.4e}, r_in={ri:.4f}, r_out={ro:.4f}, "
              f"delta_adm={a:+.4f} ({'certifiable' if a > 0 else 'NOT certifiable'})")
a16, ri16, ro16, e16 = adm_bound(16, 1e-5, 0.413)
print(f"  cross-check with chapter 2 (eps4 taken at d=16, valid for all d<=16): eps4={e16:.4e}, s_acc=r_in={ri16:.6f}, "
      f"s_out=r_out={ro16:.6f}, delta_adm={a16:.6f}")

print("\n=== [2] M0-snap (3A decode + re-embed): exact iff every single write decodes; state exact in any format ===")
for d in (6, 8):
    for p, name in ((None, 'fp64'), (11, 'fp16-emul'), (8, 'bf16-emul')):
        for mode in ('random', 'adversarial'):
            N = 100000 if p is None else 20000
            ex, ff = run('snap', d, N, 0.70, mode, p=p, seed=1)[:2]
            print(f"  d={d} {name:9s} {mode:11s} delta_w=0.700: exact {ex}/{N}, first failure {ff}")
for d in (6, 8):
    for p in (4, 3, 2):
        for mode in ('random', 'adversarial'):
            ex, ff = run('snap', d, 20000, 0.70, mode, p=p, seed=1)[:2]
            print(f"  d={d} p={p} (u=2^-{p}, sufficient radius pi/(2 sqrt2) - sqrt2 u = {math.pi/(2*math.sqrt(2)) - math.sqrt(2)*2.0**-p:.4f}) "
                  f"{mode:11s} delta_w=0.700: exact {ex}/20000, first failure {ff}")
for d in (6, 8):
    for dw, mode in ((1.10, 'random'), (1.10, 'adversarial'), (1.12, 'adversarial')):
        ex, ff = run('snap', d, 2000, dw, mode, seed=2)[:2]
        print(f"  d={d} fp64      {mode:11s} delta_w={dw:.3f} (pi/(2 sqrt2) = 1.1107): exact {ex}/2000, first failure {ff}")
rv = math.pi / (2 * math.sqrt(2))
for dw in (0.70, 1.00, 1.10):
    b0 = next(p for p in range(1, 60) if math.sqrt(2) * 2.0 ** -p < rv - dw)
    print(f"  b0(delta_w={dw:.2f}) = min{{p : sqrt2 * 2^-p < pi/(2 sqrt2) - delta_w}} = {b0}")
print(f"  [time so far {time.time()-T0:.1f}s]")

print("\n=== [3a] rounding floors of the T2+NS fixed point (20 starts, 40 steps of h=0.045): delta_perp and Delta4 ===")
rng = np.random.default_rng(31)
for d in (6, 8):
    for p in (24, 11, 8):
        dps, d4s = [], []
        for rep in range(20):
            iu = np.triu_indices(d, 1); O = np.zeros((d, d)); O[iu] = rng.standard_normal(len(iu[0])); O -= O.T
            X = rnd(expm(0.3 * O / np.linalg.norm(O)), p)
            for k in range(40): X = t2ns(X, 0.045, p)
            dps.append(dperp(X)); d4s.append(delta4(X))
        print(f"  d={d} p={p:2d}: max delta_perp floor = {max(dps):.3e}, max Delta4 floor = {max(d4s):.3e}")
print(f"  [time so far {time.time()-T0:.1f}s]")

print("\n=== [3] M0-regen (entry gate -> T2+NS 3-shell -> exit gate), write noise at 0.95 x delta_adm ===")
cases = [(6, None, 1e-5, 0.413, 5000), (8, None, 1e-5, 0.413, 5000), (6, None, 1e-5, 1e-4, 3000),
         (8, None, 1e-5, 1e-4, 3000), (8, 24, 1e-5, 0.413, 600), (8, 24, 1e-5, 1e-4, 300),
         (6, 11, 1e-2, 0.05, 400), (8, 11, 1e-2, 0.05, 300)]
for d, p, dinv, tau, N in cases:
    a = adm_bound(d, dinv, tau)[0]
    for mode in ('adversarial', 'random'):
        dw = 0.95 * a
        ex, ff, rj, ms, mx, mdp, mn, zs = run('regen', d, N, dw, mode, p=p, dinv=dinv, tau_exit=tau, seed=3)
        pn = 'fp64' if p is None else f'p={p}'
        print(f"  d={d} {pn:5s} dinv={dinv:g} tau={tau:g} {mode:11s} delta_w={dw:.4f}: exact {ex}/{N}, first failure {ff}, "
              f"gate rejects {rj}, max steps/token {ms}, min steps/token {mn}, zero-step tokens {zs}, "
              f"max Delta4 after write {mx:.4f}, max delta_perp after write {mdp:.1e}")
    print(f"  [time so far {time.time()-T0:.1f}s]")

print("\n=== [4] no correction (isometric product): adversarial bounded noise defeats column-argmax at ceil(1.1107/delta) ===")
for d in (6, 8):
    for dw in (0.05, 0.1, 0.19):
        ff = run('none', d, 200, dw, 'adversarial', seed=4)[1]
        print(f"  d={d} delta={dw}: first failure at token {ff} (prediction ceil(1.1107/delta) = {math.ceil(math.pi/(2*math.sqrt(2))/dw)})")
ex, ff = run('none', 6, 3000, 0.19, 'random', seed=5)[:2]
print(f"  d=6 random noise delta=0.19: first failure at token {ff}; exact {ex}/3000")
dmin = min(float(np.sqrt(np.sum(np.angle(np.linalg.eigvals(RHO[6][q])) ** 2))) for q in S5 if q != tuple(range(5)))
print(f"  D_min = min_(g != e) d_F(rho_6(g), I) = {dmin:.6f} (= 2 sqrt2 pi / 3 = {2*math.sqrt(2)*math.pi/3:.6f}); "
      f"any-readout bound ceil(D_min/(2 delta)) for delta = 0.05/0.1/0.19: "
      f"{[math.ceil(dmin/(2*x)) for x in (0.05, 0.1, 0.19)]}")
print(f"  [time so far {time.time()-T0:.1f}s]")

print("\n=== [5] drift law and Haar limit for the uncorrected product (d=6) ===")
rng = np.random.default_rng(9); iu = np.triu_indices(6, 1)
for dw in (0.01, 0.03):
    out = []
    for nmax in (100, 400, 1600):
        vals = []
        for rep in range(60):
            F = np.eye(6)
            for n in range(nmax):
                O = np.zeros((6, 6)); O[iu] = rng.standard_normal(15); O = O - O.T; O /= np.linalg.norm(O)
                F = F @ expm(dw * O)
            lam = np.linalg.eigvals(F); vals.append(float(np.sum(np.angle(lam) ** 2)))
        out.append((nmax, math.sqrt(np.mean(vals)), math.sqrt(nmax) * dw))
    print("  delta=%.2f: (n, RMS d_F, sqrt(n)*delta) = %s" % (dw, [(a, round(b, 4), round(c, 4)) for a, b, c in out]))
from scipy.stats import special_ortho_group
H = special_ortho_group.rvs(6, size=200000, random_state=10)
n_valid = n_plus = n_id = 0
for Q in H:
    P = dec_signed(Q)
    if P is None: continue
    n_valid += 1
    if np.linalg.det(P) > 0:
        n_plus += 1
        if np.array_equal(P, np.eye(6)): n_id += 1
print(f"  Haar SO(6), 200000 samples: P(decoded signed perm valid) = {n_valid/200000:.4f}, P(decoded in B_6^+) = {n_plus/200000:.4f}")
print(f"  P(decoded = I) = {n_id}/200000 = {n_id/200000:.2e}  vs  P(in B_6^+)/|B_6^+| = {n_plus/200000/23040:.2e} "
      f"(left B_6^+-invariance of Haar => equality in expectation)")
print(f"  [total time {time.time()-T0:.1f}s]")
