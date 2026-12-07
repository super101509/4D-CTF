import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from complex import build
rng = np.random.default_rng(7); d = 6
K = build(8, 8)
V = K['V']; edges = K['Eh'] + K['Ev']
U = {}
for (a, b) in edges:
    M = special_ortho_group.rvs(d, random_state=rng); U[(a, b)] = M; U[(b, a)] = M.T
phi = {v: rng.normal(size=d) for v in V}
w = {frozenset(e): rng.uniform(0.1, 1) for e in edges}
def H(U, vs):
    M = np.eye(d)
    for i in range(len(vs)): M = U[(vs[(i+1) % len(vs)], vs[i])] @ M
    return M
def Es(U, phi):
    return 0.5*sum(w[frozenset((a, b))]*np.sum((phi[a] - U[(a, b)] @ phi[b])**2) for (a, b) in K['Eh'])
def EYM(U):
    return sum(d - np.trace(H(U, p)) for p in K['Psq'] + K['Ptri'] + K['Ptrap'])
g = {v: special_ortho_group.rvs(d, random_state=rng) for v in V}
Ug = {(a, b): g[a] @ M @ g[b].T for (a, b), M in U.items()}
phig = {v: g[v] @ phi[v] for v in V}
print('|dE_s| =', abs(Es(Ug, phig) - Es(U, phi)), '  |dE_YM| =', abs(EYM(Ug) - EYM(U)), ' (E_YM =', EYM(U), ')')
