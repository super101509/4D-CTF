"""
VC-3: reproduce the outline's "floors" (Thm A.1) by multi-start optimisation over O(d).

Definition found to reproduce the outline's numbers (see output):
    floor(rho) = min_{Q in O(d)}  mean_{g in S5}  E_disc(Q rho(g) Q^T) / mu_disc
               = min_Q (1/4) mean_g Delta4(Q rho(g) Q^T),   Delta4(X) = d - sum_ab X_ab^4.
Also printed: the same quantity without the 1/4 (Delta4), and normalised by d, so that the
matching definition can be identified unambiguously.

usage: python3 -I vc3_floors.py [rep-name ...] [--starts N] [--seed S]
       rep names as printed by vc2_faithful.py, e.g. "1+ + 5+" "3*1+ + 5+" "1+ + 1- + 6" "2*4+"
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import rep_from_spec
from floorlib import minimise_mean, haar, deltas, riem_grad_norm_mean


def parse_spec(name):
    spec = []
    for part in name.split(" + "):
        part = part.strip()
        if "*" in part:
            m, k = part.split("*")
            spec += [k] * int(m)
        else:
            spec.append(part)
    return spec


DEFAULT = ["1+ + 5+", "1- + 5-", "3*1+ + 5+", "1+ + 1- + 6", "2*4+", "4+ + 4-",
           "1+ + 1- + 4+", "3*1+ + 1- + 4+", "2*1+ + 1- + 5-"]


def run(name, starts, seed):
    spec = parse_spec(name)
    R = rep_from_spec(spec)
    d = R.shape[-1]
    rng = np.random.default_rng(seed)
    vals = []
    bestQ = None
    t0 = time.time()
    for s in range(starts):
        f, Q = minimise_mean(R, haar(d, rng))
        vals.append(f)
        if bestQ is None or f <= min(vals):
            bestQ = Q
    vals = np.array(vals)
    best = vals.min()
    nbest = int(np.sum(vals < best + 1e-9))
    gn = riem_grad_norm_mean(bestQ, R)
    dl, X = deltas(bestQ, R)
    print("%-16s d=%d starts=%d  min mean Delta4 = %.12f  -> /4 (E_disc/mu) = %.12f  /d = %.6f"
          "  hits=%d  |grad|=%.1e  max_g Delta4 at optimum = %.6f  (%.1fs)"
          % (name, d, starts, best, best / 4, best / d, nbest, gn, dl.max(), time.time() - t0))
    # distinct local minima found
    lm = np.unique(np.round(vals, 7))
    print("    distinct local minima (mean Delta4, first 8):", lm[:8])
    return best, bestQ


if __name__ == "__main__":
    args = sys.argv[1:]
    starts = 20
    seed = 1
    names = []
    i = 0
    while i < len(args):
        if args[i] == "--starts":
            starts = int(args[i + 1])
            i += 2
        elif args[i] == "--seed":
            seed = int(args[i + 1])
            i += 2
        else:
            names.append(args[i])
            i += 1
    if not names:
        names = DEFAULT
    for nm in names:
        run(nm, starts, seed)
