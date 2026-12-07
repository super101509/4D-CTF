import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""H36: spectrum of A = K0 + (delta - lambda_1) I on uniform pi-flux (scalar copy; each level x d_h=4),
delta = 0.01, near lambda_lo = 0.12. Dispersion lambda_-(k) = 4 - 2 sqrt(cos^2 kx + cos^2 ky) (Thm 4.5),
kx = 2 pi nx / L, nx in [-L/4, L/4) (2-site magnetic cell), ky = 2 pi ny / L. Cross-check by exact diag."""
import numpy as np
from pf import build_K0, LAM1
delta, lam_lo = 0.01, 0.12
def spec(L):
    ev = []
    for nx in range(-L//4, L//4):
        for ny in range(-L//2, L//2):
            kx, ky = 2*np.pi*nx/L, 2*np.pi*ny/L
            s = 2*np.sqrt(np.cos(kx)**2 + np.cos(ky)**2)
            ev += [4 - s, 4 + s]
    return np.sort(np.array(ev)) - LAM1 + delta
# cross-check
for L in [8, 12, 16]:
    K, _ = build_K0(L, 1)
    ed = np.sort(np.linalg.eigvalsh(K.toarray())) - LAM1 + delta
    print(f"L={L}: max |dispersion - exact diag| = {np.abs(ed - spec(L)).max():.2e}")
print()
print(" L | 1st excited (exact) | approx d+(2pi/L)^2/sqrt2 | #eig<lam_lo (x4 colors) | max eig<0.12 | min eig>=0.12 | gap across 0.12 | dist(top of V_low, lam_lo)")
for L in [8, 12, 16, 20, 24, 28, 32, 40, 48, 64, 96, 128]:
    e = spec(L)
    lv = np.unique(np.round(e, 12))
    first_exc = lv[1]
    below = e[e < lam_lo]; above = e[e >= lam_lo]
    print(f"{L:3d} | {first_exc:.4f} | {delta + (2*np.pi/L)**2/np.sqrt(2):.4f} | {4*len(below):5d} | {below.max():.4f} | {above.min():.4f} | {above.min()-below.max():.4f} | {lam_lo-below.max():.4f}")
