"""Closed form for the self-consistent spinodal onset (D17 fix):
mu_c = c^2 dw^2 h(wc) * Delta^2/L^2,  h(w)=w(1-w)/(wmin+dw*w),
wc in (0, w0) solves logit(wc) + 1/(2 dw h(wc)) = logit(w0)  (independent of corridor); no root -> no instability.
Compared with the verified v1.1-review values (scripts/V4_routing_protocol/d17_spinodal.py)."""
import numpy as np
from scipy.optimize import brentq
logit = lambda w: np.log(w / (1 - w))
def onset(w0, wmin, dw=1.0, c=1.0, x=1.0):
    h = lambda w: w * (1 - w) / (wmin + dw * w)
    F = lambda w: logit(w) + 1.0 / (2 * dw * h(w)) - logit(w0)
    grid = np.linspace(1e-6, w0 - 1e-9, 200001); vals = F(grid)
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if len(idx) == 0:
        return None, None
    i = idx[-1]                      # largest root below w0 = first encountered while annealing mu downward
    wc = brentq(F, grid[i], grid[i + 1])
    return wc, c**2 * dw**2 * h(wc) * x
explicit = lambda w0, wmin, x, dw=1.0, c=1.0: c**2 * dw**2 * w0 * (1 - w0) / (wmin + dw * w0) * x
for (w0, wmin, x, label, ref) in [(0.88, 0.0, 6 / 16, 'C (L=4, D2=6)', 0.1337), (0.88, 1e-3, 6 / 16, 'C wmin=1e-3', 0.1337),
                                   (0.88, 0.0, 10 / 36, 'B (L=6, D2=10)', 0.0991), (0.90, 0.0, 6 / 16, 'C w0=0.9', 0.1248),
                                   (0.10, 0.10, 6 / 16, 'C wmin=0.1,w0=0.1', None), (0.05, 0.05, 6 / 16, 'C 0.05/0.05', None),
                                   (0.88, 0.0, 14 / 81, 'L=9, D2=14', 0.0615), (0.88, 0.0, 6 / 64, 'L=8, D2=6', 0.0334),
                                   (0.88, 0.0, 14 / 36, 'L=6, D2=14', 0.1384)]:
    wc, mu = onset(w0, wmin, x=x)
    print("%-20s wc=%s mu_c=%s  explicit=%.4f  verdict=%s" % (label, None if wc is None else round(wc, 4),
          None if mu is None else round(mu, 4), explicit(w0, wmin, x), ref))
