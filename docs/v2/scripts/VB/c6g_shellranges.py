"""VB-6g: where is each shell step size certifiably contracting under the c6b one-step bound?
Reports, for h in {0.0025, 0.020, 0.035, 0.045}, the set of s in [0.05, 0.968339] with psi_h(s) + off(s,h,0) < s,
and the greedy trajectory's switch point (first s where h2 is chosen)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
np.seterr(all='ignore')
import importlib.util
spec = importlib.util.spec_from_file_location("c6b", os.path.join(os.path.dirname(os.path.abspath(__file__)), "c6b_certified.py"))
# re-implement (importing c6b would rerun its prints)
MU = 8.0; SQ2 = np.sqrt(2.0); D = 16
S0 = SQ2 * 0.5 * np.arcsin(np.sqrt(0.960))
EPS4 = np.sqrt(D) * 4 * (1 - np.sqrt(1 - 1e-5)) * 1.00002
SEXIT = np.sqrt((0.413 - EPS4) / 2)
def gt(p): return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2
def psi(s, h):
    a = h * MU * SQ2 * s; v = a + a ** 3 / 12
    if s - v <= 0: return np.inf
    return s - h * MU * SQ2 * gt(s / SQ2) + a ** 3 / 12 + v * v / (2 * (s - v))
grid = np.linspace(0.05, S0, 20001)
for h in (0.0025, 0.020, 0.035, 0.045):
    ok = np.array([psi(s, h) < s for s in grid])
    if ok.any():
        idx = np.where(ok)[0]
        # contiguous ranges
        rngs = []; start = idx[0]; prev = idx[0]
        for i in idx[1:]:
            if i != prev + 1:
                rngs.append((grid[start], grid[prev])); start = i
            prev = i
        rngs.append((grid[start], grid[prev]))
        print(f"h={h}: psi_h(s) < s on " + ", ".join(f"[{a:.4f}, {b:.4f}]" for a, b in rngs))
    else:
        print(f"h={h}: never contracting on [0.05, {S0:.4f}]")
# greedy trajectory: where does it switch to h2?
s = S0; k = 0; last = None
while s > SEXIT and k < 1000:
    c = [(psi(s, h), h) for h in (0.0025, 0.020, 0.045)]
    c = [x for x in c if np.isfinite(x[0])]
    val, h = min(c)
    if h != last:
        print(f"greedy step {k}: s = {s:.5f} -> switch to h = {h}")
        last = h
    s = val; k += 1
print(f"greedy (no off-manifold term) exits after {k} steps")
