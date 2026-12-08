# T5 constants and lemma checks used in chapter 5 (M0 separation theorem).
# (1) gate radii: r_in (entry gate guaranteed for every direction, from the reverse bound),
#     r_out(tau) (exit radius, from the forward bound), admissible write noise delta_w = r_in - r_out;
# (2) numerical check of the Delta4 sandwich  sin^2(2 phi) <= Delta4(Q) <= 2 d_F(Q,P)^2  (random + adversarial);
# (3) decoding lemma: ||X - P||_F < 1/sqrt(2)  =>  column-argmax decoding returns P (random + adversarial, tightness);
# (4) group/crystal sizes, minimal distance between distinct crystal points.
import os, sys, itertools, math
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

rng = np.random.default_rng(20261207)

def delta4(X):
    return X.shape[0] - np.sum(X ** 4)

def rand_skew(d, rng):
    G = rng.standard_normal((d, d)); O = G - G.T
    return O / np.linalg.norm(O)

def geod(Q, P=None):
    # bi-invariant geodesic distance on SO(d): ||log(P^T Q)||_F = sqrt(sum_lambda arg(lambda)^2)
    # (eigenvalue form; logm is unreliable for rotations by pi)
    M = Q if P is None else P.T @ Q
    lam = np.linalg.eigvals(M)
    return float(np.sqrt(np.sum(np.angle(lam) ** 2)))

def decode(X):
    d = X.shape[0]
    rows = np.argmax(np.abs(X), axis=0)
    if len(set(rows.tolist())) != d:
        return None
    P = np.zeros((d, d))
    P[rows, np.arange(d)] = np.sign(X[rows, np.arange(d)])
    return P

print("=== (1) gate radii and admissible write noise ===")
eps4 = 0.0  # exact arithmetic on SO(d); see chapter text for the eps4 transfer term
r_in = math.sqrt((0.960 - eps4) / 2.0)
print(f"r_in  = sqrt(0.960/2)                = {r_in:.6f}  (entry gate passes for EVERY direction if d_F <= r_in)")
for tau in [0.413, 0.1, 0.01, 1e-4, 1e-6]:
    r_out = math.asin(math.sqrt(tau)) / math.sqrt(2)
    print(f"tau_exit={tau:<8g}: r_out = asin(sqrt(tau))/sqrt2 = {r_out:.6f};  delta_w,adm = r_in - r_out = {r_in - r_out:.6f}"
          f"  (single-plane angle {math.degrees((r_in - r_out)/math.sqrt(2)):.3f} deg)")
phi_exit = 0.5 * math.asin(math.sqrt(0.413))
print(f"exit 0.413: phi <= {math.degrees(phi_exit):.4f} deg; entry 0.960: phi <= {math.degrees(0.5*math.asin(math.sqrt(0.96))):.4f} deg,"
      f" d_F <= {math.sqrt(2)*0.5*math.asin(math.sqrt(0.96)):.6f}")
print(f"basin half-distance sqrt2*pi/4 = {math.sqrt(2)*math.pi/4:.6f}; decode radius 1/sqrt2 = {1/math.sqrt(2):.6f}")

print("\n=== (2) Delta4 sandwich on SO(d): sin^2(2phi) <= Delta4 <= 2 d_F^2 (phi = d_F/sqrt2 <= pi/4) ===")
worst_lo, worst_hi, n = np.inf, -np.inf, 0
for d in range(3, 11):
    for trial in range(1500):
        O = rand_skew(d, rng)
        # random number of active planes: sparsify sometimes
        if trial % 3 == 0:
            k = rng.integers(1, d // 2 + 1)
            O = np.zeros((d, d)); perm = rng.permutation(d); th = rng.random(k) + 0.05
            for j in range(k):
                a, b = perm[2*j], perm[2*j+1]; O[a, b] = th[j]; O[b, a] = -th[j]
            O /= np.linalg.norm(O)
        s = rng.random() * math.sqrt(2) * math.pi / 4
        Q = expm(s * O); phi = s / math.sqrt(2)
        D = delta4(Q)
        worst_lo = min(worst_lo, D - math.sin(2*phi)**2)
        worst_hi = max(worst_hi, D / (2 * s * s))
        n += 1
print(f"random: {n} samples, min(Delta4 - sin^2 2phi) = {worst_lo:.3e} (>=0 expected), max Delta4/(2 d_F^2) = {worst_hi:.6f} (<=1 expected)")

# adversarial: minimise Delta4 - sin^2(2phi) and maximise Delta4/(2 s^2) over directions, d = 4..8
def adv(d, sign, s_fixed):
    m = d * (d - 1) // 2
    iu = np.triu_indices(d, 1)
    def f(v):
        O = np.zeros((d, d)); O[iu] = v; O = O - O.T
        nv = np.linalg.norm(O)
        if nv < 1e-12: return 1e9
        O = O / nv
        Q = expm(s_fixed * O); phi = s_fixed / math.sqrt(2)
        if sign == 'lo':
            return delta4(Q) - math.sin(2 * phi) ** 2
        return -delta4(Q) / (2 * s_fixed ** 2)
    best = np.inf
    for st in range(6):
        r = minimize(f, rng.standard_normal(m), method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-14})
        best = min(best, r.fun)
    return best
lo_adv = min(adv(d, 'lo', s) for d in (4, 6, 8) for s in (0.2, 0.6, 1.0))
hi_adv = max(-adv(d, 'hi', s) for d in (4, 6, 8) for s in (0.05, 0.3, 0.7))
print(f"adversarial (Nelder-Mead, d=4,6,8): min(Delta4 - sin^2 2phi) = {lo_adv:.3e};  max Delta4/(2 d_F^2) = {hi_adv:.6f}")

print("\n=== (3) decoding lemma: ||X - P||_F < 1/sqrt2 => argmax decode = P ===")
ok = tot = 0
for d in (6, 8):
    for trial in range(20000):
        perm = rng.permutation(d); sg = rng.choice([-1, 1], d)
        P = np.zeros((d, d)); P[perm, np.arange(d)] = sg
        D = rng.standard_normal((d, d))
        if trial % 2: D[:, rng.integers(d)] *= 30   # concentrate the error in one column
        r = (1/math.sqrt(2)) * (1 - 1e-9) * rng.random() ** 0.25
        X = P + r * D / np.linalg.norm(D)
        Pd = decode(X)
        tot += 1; ok += (Pd is not None and np.array_equal(Pd, P))
print(f"random perturbations with ||X-P||_F < 1/sqrt2: exact decode {ok}/{tot}")
# tightness: column b gets (1 - x, y) with x = y = r/sqrt2; tie at r = 1/sqrt2
for r in (0.70, 0.7071, 0.7072, 0.75):
    X = np.eye(6); x = r / math.sqrt(2); X[0, 0] = 1 - x; X[1, 0] = x
    Pd = decode(X)
    print(f"  adversarial column perturbation r={r}: decode exact = {Pd is not None and np.array_equal(Pd, np.eye(6))}")
# orthogonal perturbations: single coordinate-plane rotation decodes iff angle < 45 deg
for ang in (44.9, 45.1):
    t = math.radians(ang); R = np.eye(6); R[0, 0] = R[1, 1] = math.cos(t); R[1, 0] = math.sin(t); R[0, 1] = -math.sin(t)
    Pd = decode(R)
    print(f"  plane rotation {ang} deg: ||R-I||_F = {np.linalg.norm(R-np.eye(6)):.4f}, d_F = {math.sqrt(2)*t:.4f}, decode exact = {Pd is not None and np.array_equal(Pd, np.eye(6))}")

print("\n=== (4) sizes and distances ===")
for d in (6, 8):
    print(f"d={d}: |B_d^+| = 2^(d-1) d! = {2**(d-1)*math.factorial(d)}")
# minimal geodesic distance between distinct elements of B_6^+ (enumerate a generating sample)
Bmin = np.inf
for perm in itertools.permutations(range(4)):
    for sg in itertools.product([-1, 1], repeat=4):
        P = np.zeros((4, 4)); P[list(perm), range(4)] = sg
        if round(np.linalg.det(P)) != 1 or np.array_equal(P, np.eye(4)): continue
        Bmin = min(Bmin, geod(P))
print(f"min geodesic distance between distinct points of B_4^+ (= that of B_d^+, attained by a 90-deg plane rotation) = {Bmin:.6f} = sqrt2*pi/2 = {math.sqrt(2)*math.pi/2:.6f}")

print("\n=== (5) orthogonal noise: E in SO(d) with max plane angle theta_max < pi/4  =>  decode(P E) = P ===")
# random multi-plane rotations E = Z diag(R(theta_1),...) Z^T with random Z and theta_max uniform in (0, 45 deg)
ok = tot = 0; big_chordal = 0
for d in (6, 8):
    for trial in range(10000):
        Z = np.linalg.qr(rng.standard_normal((d, d)))[0]
        m = d // 2; th = rng.uniform(0, math.pi / 4 * (1 - 1e-9), m); th[0] = math.pi / 4 * (1 - 1e-9) * rng.random() ** 0.1
        B = np.eye(d)
        for i in range(m):
            c, s = math.cos(th[i]), math.sin(th[i])
            B[2*i:2*i+2, 2*i:2*i+2] = [[c, -s], [s, c]]
        E = Z @ B @ Z.T
        perm = rng.permutation(d); sg = rng.choice([-1, 1], d)
        P = np.zeros((d, d)); P[perm, np.arange(d)] = sg
        Pd = decode(P @ E)
        tot += 1; ok += (Pd is not None and np.array_equal(Pd, P))
        big_chordal += (np.linalg.norm(E - np.eye(d)) >= 1 / math.sqrt(2))
print(f"random multi-plane rotations with theta_max < 45 deg: exact decode {ok}/{tot} "
      f"(of which ||E - I||_F >= 1/sqrt2, i.e. outside the general radius: {big_chordal})")
print(f"orthogonal decode radius in geodesic distance: pi/(2 sqrt2) = {math.pi/(2*math.sqrt(2)):.6f} "
      f"(d_F >= sqrt2 theta_max; tie at a 45-deg single-plane rotation)")
