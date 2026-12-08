"""
VC-3c: alternative floor definitions (to show which one matches the outline's numbers).
  (i)   min_Q mean_g Delta4            (no 1/4)
  (ii)  min_Q mean_g Delta4 / d
  (iii) min_Q max_g Delta4 / 4         (worst element, E_disc/mu)
  (iv)  min_Q mean over the 119 non-identity elements of Delta4 / 4
for 1+ + 5+ (d=6) and 1+ + 1- + 6, 2*4+ (d=8). (i),(ii),(iv) follow from vc3_floors values;
(iii) is optimised here (smooth log-sum-exp continuation + SLSQP epigraph polish).
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import rep_from_spec
from floorlib import minimise_max, haar
from vc3_floors import parse_spec

rng = np.random.default_rng(21)
means = {"1+ + 5+": 1.527687850881, "1+ + 1- + 6": 2.4, "2*4+": 2.514589803375}
for name, starts in (("1+ + 5+", 12), ("1+ + 1- + 6", 6), ("2*4+", 6)):
    R = rep_from_spec(parse_spec(name))
    d = R.shape[-1]
    best = 1e9
    for s in range(starts):
        f, Q = minimise_max(R, haar(d, rng), polish=(d == 6))
        best = min(best, f)
    m = means[name]
    print("%-12s d=%d : (i) mean D4 = %.6f  (ii) mean D4/d = %.6f  (iii) min_Q max_g D4/4 ~ %.6f (best of %d starts)"
          "  (iv) mean_{g!=e} D4/4 = %.6f   [outline: mean_g D4/4 = %.6f]"
          % (name, d, m, m / d, best / 4, starts, m * 120 / 119 / 4, m / 4))
