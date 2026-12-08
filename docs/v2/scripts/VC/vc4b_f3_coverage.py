"""
VC-4b: how the cubic-moment step of Thm A.2 behaves under non-uniform sampling.

F3_w(x) = sum_n w_n (x^T M_n x)^3 on the 4+ (and 4-) block, with
  * uniform weights on all 120 elements (balanced),
  * Zipf(1.2) weights on the 120 elements (tilted stream, no de-duplication),
  * uniform weights on a random subset of k covered elements (de-duplicated partial coverage).
Reported: max|F3| on 4- (the "F3 = 0 collapse" holds only for balanced sampling) and the angle
between each local maximiser of F3 on 4+ and the nearest +-simplex vertex (the monomial
directions that the step is meant to recover), over 30 random starts.
"""
import os
import sys
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, irrep_matrix, _B5

rng = np.random.default_rng(23)
Mp = np.array([irrep_matrix("4+", p) for p in ELEMS])
Mm = np.array([irrep_matrix("4-", p) for p in ELEMS])
V = np.array([_B5.T @ (np.eye(5)[i] - 0.2) for i in range(5)])
V /= np.linalg.norm(V, axis=1, keepdims=True)


def F3(x, M, w):
    q = np.einsum("i,nij,j->n", x, M, x)
    return np.sum(w * q ** 3)


def maximisers(M, w, starts=30):
    out = []
    for _ in range(starts):
        r = minimize(lambda y: -F3(y / np.linalg.norm(y), M, w), rng.standard_normal(4), method="BFGS")
        out.append((-r.fun, r.x / np.linalg.norm(r.x)))
    fmax = max(o[0] for o in out)
    top = [x for f, x in out if f > fmax - 1e-7]
    ang = max(min(np.degrees(np.arccos(min(1.0, abs(x @ v)))) for v in V) for x in top)
    return fmax, ang


def report(name, w):
    X = rng.standard_normal((3000, 4))
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    f4m = max(abs(F3(x, Mm, w)) for x in X)
    fmax, ang = maximisers(Mp, w)
    print("   %-34s max|F3| on 4- = %.2e ; 4+: max F3 = %.4f, worst angle of global maximisers to"
          " nearest simplex vertex = %.2f deg" % (name, f4m, fmax, ang))


if __name__ == "__main__":
    report("uniform, all 120", np.full(120, 1 / 120))
    z = 1.0 / np.arange(1, 121) ** 1.2
    for t in range(3):
        report("Zipf(1.2), random order #%d" % t, rng.permutation(z / z.sum()))
    for k in (10, 20, 40, 80):
        for t in range(2):
            w = np.zeros(120)
            w[rng.choice(120, k, replace=False)] = 1.0 / k
            report("uniform on %d random elements #%d" % (k, t), w)
