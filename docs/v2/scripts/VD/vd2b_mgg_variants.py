"""VD-2b: sensitivity of the MGG two-grid rate to unstated choices (prolongator training, shortcut weight).
Same setup as vd2_mgg.py, reading 'keep' (no re-shift), Haar shortcut transports, 12 seeds.
Variants: P = 2D ground-space 2-slot P (not re-trained, Galerkin with A_mgg); P re-trained from k smoothing sweeps
of 8 random vectors (k = 50, 200); shortcut weight w in {0.25, 0.5, 1, 2}.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import vd2_mgg as M   # re-uses Part A objects (prints Part A/B once on import)

print("\n==== VD-2b variants ====")
for wsc in [0.25, 0.5, 1.0, 2.0]:
    rows = []
    for seed in range(12):
        rng = np.random.default_rng(1000 + seed)
        Ks, pairs, bp = M.add_shortcuts(M.A, 24, rng, transport='haar', weight=wsc)
        Am = M.A + Ks
        wm = np.linalg.eigvalsh(Am)
        Pm, _ = M.ground_P(Am, 8)
        r_ret = M.two_grid(Am, Pm)[0]
        r_2d = M.two_grid(Am, M.P2)[0]
        out = [wm[-1] / wm[0], r_ret, r_2d]
        for k in [50, 200]:
            V = rng.standard_normal((M.n, 8))
            for _ in range(k):
                V = V - (1.0 / wm[-1]) * (Am @ V)
                V /= np.linalg.norm(V, axis=0)
            Pk = M.adaptive_P(M.L, V, M.dh).toarray()
            out.append(M.two_grid(Am, Pk)[0])
        rows.append(out)
    R = np.array(rows)
    print(f"w_sc={wsc:4.2f}: cond {np.median(R[:,0]):7.2f} [{R[:,0].min():.1f},{R[:,0].max():.1f}] | rho_2G retrained-exact "
          f"{np.median(R[:,1]):.4f} [{R[:,1].min():.4f},{R[:,1].max():.4f}] | 2D-P Galerkin {np.median(R[:,2]):.4f} "
          f"[{R[:,2].min():.4f},{R[:,2].max():.4f}] | smoothed-50 {np.median(R[:,3]):.4f} | smoothed-200 {np.median(R[:,4]):.4f}")
