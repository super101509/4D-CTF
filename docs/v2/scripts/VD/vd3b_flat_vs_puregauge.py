"""VD-3b: on a torus, 'all plaquettes flat' (H_p = I) is weaker than 'pure gauge' (U_ij = g_i g_j^T).
Flat connection with a non-trivial holonomy R around the x-cycle: x-links crossing the seam x = L-1 -> 0 carry R,
all other links I (every plaquette holonomy is I).  Multi-path channel from s = (0,0) to t = (2,2) on the 4x4 torus
uses shortest paths in both x-directions, which differ by the non-contractible loop."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import vd3_sig_multipath as V   # prints its own checks on import

print("\n==== VD-3b ====")
L, d = V.L, 4
for ang in [np.pi, np.pi / 2, np.pi / 3]:
    R = np.eye(d); c, s = np.cos(ang), np.sin(ang); R[:2, :2] = [[c, -s], [s, c]]
    U = {}
    for x in range(L):
        for y in range(L):
            i = (x, y)
            jx = ((x + 1) % L, y); jy = (x, (y + 1) % L)
            Mx = R if x == L - 1 else np.eye(d)
            U[(i, jx)] = Mx; U[(jx, i)] = Mx.T
            U[(i, jy)] = np.eye(d); U[(jy, i)] = np.eye(d)
    # plaquette holonomies
    maxdev = 0
    for x in range(L):
        for y in range(L):
            a, b, c_, d_ = (x, y), ((x + 1) % L, y), ((x + 1) % L, (y + 1) % L), (x, (y + 1) % L)
            H = U[(a, d_)] @ U[(d_, c_)] @ U[(c_, b)] @ U[(b, a)]
            maxdev = max(maxdev, np.abs(H - np.eye(d)).max())
    paths = V.shortest_paths((0, 0), (2, 2))
    sv = np.linalg.svd(V.channel(U, paths), compute_uv=False)
    print(f" seam holonomy angle {np.degrees(ang):5.1f} deg: max |H_p - I| = {maxdev:.1e} (all plaquettes flat); "
          f"channel singular values = {np.round(sv, 3)}; cond = {sv[0] / max(sv[-1], 1e-300):.3e}")
