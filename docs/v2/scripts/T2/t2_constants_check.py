"""Chapter 2: small closed-form checks quoted in Lemma 2.3(a), Theorem 2.8(c), Conjecture 2.16 and Prop. 2.18.

 (1) contribution of a signed l-cycle (sign product eps) to d_F(I, W)^2:  pi^2 (l^2 - 1)/(3 l) when the cycle has
     no eigenvalue -1 (l odd, eps = +1  or  l even, eps = -1), and >= pi^2 otherwise
 (2) sharp undetectable threshold for an exactly orthogonal single-plane state:
     t* = d_min - s_fwd(0.960 - eps4) versus the fail-safe bound d_min - s_in
 (3) equiangular disjoint k-plane directions satisfy R >= Rcp  (sqrt(k) sin x >= sin(sqrt(k) x), sqrt(k) x < pi)
 (4) protocol constants delta_adm, delta_safe, theta_max at exit
 (5) the same constants with directed rounding (40-digit mpmath): every number used as an upper bound in the
     chapter is rounded up, every number used as a lower bound (admissible radii, thresholds) is rounded down
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from t2lib import SQ2, constants, s_fwd, eps4

C = constants()
print("=== (1) signed-cycle contributions to d_F(I, W)^2 (units of pi^2) ===")
for l in range(1, 8):
    for eps in (+1, -1):
        M = np.zeros((l, l))
        for i in range(l):
            M[(i + 1) % l, i] = 1.0
        M[0, l - 1] *= eps                       # sign product of the cycle = eps
        w = np.angle(np.linalg.eigvals(M))
        w = np.where(np.abs(np.abs(w) - np.pi) < 1e-9, np.pi, w)
        val = np.sum(w ** 2) / np.pi ** 2
        has_m1 = np.any(np.abs(np.abs(w) - np.pi) < 1e-9)
        formula = (l * l - 1) / (3 * l)
        tag = f"formula (l^2-1)/(3l) = {formula:.6f}" if not has_m1 else "contains eigenvalue -1"
        print(f"  l = {l}, eps = {eps:+d}: sum theta^2 / pi^2 = {val:.6f}   [{tag}]")

print("\n=== (2) sharpness of the fail-safe threshold ===")
e4 = C['eps4']
t_star = C['d_min'] - s_fwd(0.960 - e4)
print(f"d_min - s_in = {C['d_min'] - C['s_in']:.6f};  d_min - s_fwd(0.960 - eps4) = {t_star:.6f};"
      f"  gap = {t_star - (C['d_min'] - C['s_in']):.3e}")
for t in [t_star - 1e-6, t_star + 1e-6]:
    D = np.sin(SQ2 * (C['d_min'] - t)) ** 2
    print(f"  t = {t:.7f}: Delta4 = {D:.8f}  ->  {'ACCEPT' if D <= 0.960 - e4 else 'REJECT'}")

print("\n=== (3) equiangular disjoint k-plane directions: sqrt(k) sin x - sin(sqrt(k) x) on sqrt(k) x in (0, pi) ===")
for k in [2, 3, 4, 8]:
    x = np.linspace(1e-6, np.pi / np.sqrt(k), 100001)[:-1]
    print(f"  k = {k}: min = {np.min(np.sqrt(k) * np.sin(x) - np.sin(np.sqrt(k) * x)):+.3e}")

print("\n=== (4) protocol constants ===")
print(f"s_acc = {C['s_acc']:.6f}, s_out = {C['s_out']:.6f}, delta_adm = {C['s_acc'] - C['s_out']:.6f}"
      f" ({np.degrees((C['s_acc'] - C['s_out']) / SQ2):.3f} deg single-plane), delta_safe ="
      f" {C['d_min'] - C['s_in'] - C['s_out']:.6f}, theta_max at exit <= {np.degrees(C['s_out'] / SQ2):.4f} deg")
print(f"rho(S_k) bound: 2 sqrt2 pi/3 - s_in = {2 * SQ2 * np.pi / 3 - C['s_in']:.6f}")

print("\n=== (5) directed rounding of the constants used as bounds (mpmath, 40 digits) ===")
from mpmath import mp, mpf, asin, sqrt as msqrt, pi as mpi, floor as mfloor, ceil as mceil, degrees as mdeg
mp.dps = 40


def ru(x, nd=6):
    q = mpf(10) ** nd
    return f"{float(mceil(x * q) / q):.{nd}f}"


def rd(x, nd=6):
    q = mpf(10) ** nd
    return f"{float(mfloor(x * q) / q):.{nd}f}"


dl = mpf('1e-5')
Mx = msqrt(1 + dl)
E4 = 4 * (1 + Mx + Mx ** 2 + Mx ** 3) * dl / (1 + msqrt(1 - dl))          # eps4(16, 1e-5), sqrt(16) = 4
sf = lambda D: asin(msqrt(D)) / msqrt(2)
S_IN, S_ACC, DMIN = sf(mpf('0.96')), msqrt((mpf('0.96') - 2 * E4) / 2), mpi / msqrt(2)
print(f"eps4(16,1e-5) <= {ru(E4, 10)};  s_in in [{rd(S_IN, 9)}, {ru(S_IN, 9)}];  s_acc in [{rd(S_ACC, 9)}, {ru(S_ACC, 9)}]")
for Dw in ['0.413', '0.01']:
    r = sf(mpf(Dw) + E4)
    print(f"D_w = {Dw:5s}: residual r <= {ru(r)}; delta_adm = s_acc - r >= {rd(S_ACC - r)}"
          f" ({rd(mdeg((S_ACC - r) / msqrt(2)), 3)} deg single-plane, rounded down); delta_safe >= {rd(DMIN - S_IN - r)};"
          f" theta_max <= {ru(mdeg(r / msqrt(2)), 4)} deg")
print(f"fail-safe threshold d_min - s_in >= {rd(DMIN - S_IN)};  undetectable threshold d_min - s_fwd(0.96 - eps4) <="
      f" {ru(DMIN - sf(mpf('0.96') - E4))};  3A bound 2 sqrt2 pi/3 - s_in >= {rd(2 * msqrt(2) * mpi / 3 - S_IN)}")
