"""VB-6e: start angle at which the coordinate-plane count switches 88 -> 89 (h1 = 0.0025, mu = 8),
and counts at the admissible gate boundary Delta4(X0) = 0.960 - eps4(d) for d = 6, 8, 16."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vb_lib import *
def steps(th, d=8):
    X, _ = coord_planes_rot(d, [th]); k = 0
    while delta4(X) > 0.413:
        X = regen_step(X, 0.0025); k += 1
    return k
lo, hi = np.radians(39.15), np.radians(39.2315)
print("steps at 39.0, 39.1, 39.15, 39.2, 39.2315 deg:", [steps(np.radians(t)) for t in (39.0, 39.1, 39.15, 39.2, 39.2315)])
assert steps(lo) == 88 and steps(hi) == 89
for _ in range(50):
    mid = 0.5 * (lo + hi)
    if steps(mid) == 88: lo = mid
    else: hi = mid
print(f"88 -> 89 switch at theta0 = {np.degrees(hi):.5f} deg (Delta4 = {np.sin(2*hi)**2:.6f})")
for d in (6, 8, 16):
    e4 = np.sqrt(d) * 4 * (1 - np.sqrt(1 - 1e-5))
    th = 0.5 * np.arcsin(np.sqrt(0.960 - e4))
    print(f"d={d:2d}: gate boundary Delta4 = 0.960 - {e4:.2e} -> theta0 = {np.degrees(th):.4f} deg, steps = {steps(th, d)}")
print(f"theta0 = 39.15 deg: steps = {steps(np.radians(39.15))}")
