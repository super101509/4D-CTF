"""VD-9: v2.0 section 1 hard boundary 1 (3D local routing lower bound) -- cut capacities and implied bounds.

Assumptions (stated): N nodes; every edge carries at most C channel-units per unit time (O(1) fibre width and finite
precision / SNR); a worst-case permutation sends half of the items across a balanced cut.
 * 3D cube mesh n x n x n (N = n^3): straight cut has n^2 edges -> T >= (N/2)/(C n^2) = n/(2C); node-time work >= N T.
 * MH-FatRG (L = sqrt N, d_z = d_0 2^z): min bisection = L d_0 (log2 L + 1) (vd1b, exact for L <= 16) -> T >= N d_0/2 / cut.
 * Bit-hop (energy) bound in 3D: each item travels at least its L1 distance; for a uniformly random permutation the
   mean L1 distance on the n-cube is 3 (n^2 - 1)/(3 n) -> total hops ~ N^{4/3}.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

print(" log2N     N^(1/3)   T_3D>=      work_3D>=N*T    N log2 N     work/(N log N) | T_MH>=      work_MH>=2N*T  ratio")
for e in [12, 18, 24, 30, 36]:
    N = 2.0 ** e
    n = N ** (1 / 3)
    T3 = (N / 2) / (n * n)
    W3 = N * T3
    NlogN = N * e
    L = np.sqrt(N)
    cutMH = L * (np.log2(L) + 1)
    TMH = (N / 2) / cutMH
    WMH = 2 * N * TMH
    print(f" {e:4d} {n:10.1f} {T3:10.1f} {W3:16.3e} {NlogN:12.3e} {W3 / NlogN:12.2f}   | {TMH:10.1f} {WMH:14.3e} {WMH / NlogN:8.2f}")

print("\nMean L1 distance of a random permutation on the n x n x n grid (Monte Carlo vs closed form 3 (n^2-1)/(3n)):")
rng = np.random.default_rng(0)
for n in [4, 8, 16, 32]:
    N = n ** 3
    coords = np.array(np.unravel_index(np.arange(N), (n, n, n))).T
    perm = rng.permutation(N)
    dist = np.abs(coords - coords[perm]).sum(1).mean()
    print(f" n={n:3d}: MC mean L1 = {dist:8.3f}, closed form = {(n * n - 1) / n:8.3f}; total hops = {dist * N:.3e} ~ N^(4/3) = {N ** (4 / 3):.3e}")
