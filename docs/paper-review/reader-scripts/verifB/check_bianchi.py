import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from complex import build
rng = np.random.default_rng(1)

def make_links(K, d, kind='SO'):
    U = {}
    for (a, b) in K['Eh'] + K['Ev']:
        if kind == 'SO':
            M = special_ortho_group.rvs(d, random_state=rng); Minv = M.T
        else:  # generic invertible matrix: identity is a free-group identity
            M = rng.normal(size=(d, d)) + 3*np.eye(d); Minv = np.linalg.inv(M)
        U[(a, b)] = M; U[(b, a)] = Minv
    return U

def H(U, *vs):
    """Paper's convention: H(v0,...,v_{k-1}) = U_{v0 v_{k-1}} ... U_{v2 v1} U_{v1 v0}."""
    k = len(vs); M = np.eye(U[next(iter(U))].shape[0])
    for i in range(k):  # apply U_{v1 v0} first (rightmost)
        a, b = vs[(i+1) % k], vs[i]
        M = U[(a, b)] @ M
    return M

def check_cells(K, U, d):
    par = K['parent']; I = np.eye(d); errs = {'A': [], 'B': [], 'C': []}
    for typ, sq in K['CA'] + K['CB'] + K['CC']:
        a, b, c, e = sq  # (x,y),(x+1,y),(x+1,y+1),(x,y+1)
        if typ == 'A':
            P = par(a); c00, c10, c11, c01 = a, b, c, e
            H1 = H(U, P, c00, c10); H2 = H(U, P, c10, c11); H3 = H(U, P, c11, c01); H4 = H(U, P, c01, c00)
            Hbot = U[(P, c00)] @ H(U, c00, c01, c11, c10) @ U[(c00, P)]
            prod = Hbot @ H4 @ H3 @ H2 @ H1
        elif typ == 'B':
            # two parents P0,P1; a0,a1 in ch(P0), b0,b1 in ch(P1); a0-b0 and a1-b1 adjacent
            pa = [par(v) for v in sq]
            P0 = pa[0]
            A = [v for v in sq if par(v) == P0]; B = [v for v in sq if par(v) != P0]; P1 = par(B[0])
            a0 = A[0]
            # b0 is the B-vertex adjacent to a0, a1 the other A vertex, b1 the other B vertex
            b0 = [v for v in B if abs(v[0]-a0[0]) + abs(v[1]-a0[1]) == 1][0]
            a1 = A[1]; b1 = [v for v in B if v != b0][0]
            W1 = H(U, P0, a0, b0, P1)
            W2 = U[(P0, P1)] @ H(U, P1, b0, b1) @ U[(P1, P0)]
            W3 = H(U, P0, P1, b1, a1)
            W4 = H(U, P0, a1, a0)
            W5 = U[(P0, a0)] @ H(U, a0, a1, b1, b0) @ U[(a0, P0)]
            prod = W5 @ W4 @ W3 @ W2 @ W1
        else:
            q00, q10, q11, q01 = a, b, c, e
            Q00, Q10, Q11, Q01 = par(q00), par(q10), par(q11), par(q01)
            S1 = H(U, Q00, q00, q10, Q10)
            S2 = U[(Q00, Q10)] @ H(U, Q10, q10, q11, Q11) @ U[(Q10, Q00)]
            Ftop = H(U, Q00, Q10, Q11, Q01)
            S3 = U[(Q00, Q01)] @ H(U, Q01, Q11, q11, q01) @ U[(Q01, Q00)]
            S4 = H(U, Q00, Q01, q01, q00)
            Fbot = U[(Q00, q00)] @ H(U, q00, q01, q11, q10) @ U[(q00, Q00)]
            prod = Fbot @ S4 @ S3 @ Ftop @ S2 @ S1
        errs[typ].append(np.linalg.norm(prod - I))
    return {k: (len(v), max(v) if v else None) for k, v in errs.items()}

for (X0, Y0) in [(8, 8), (17, 11)]:
    K = build(X0, Y0)
    print((X0, Y0), 'SO(6) Haar links  :', check_cells(K, make_links(K, 6, 'SO'), 6))
    print((X0, Y0), 'generic GL(6) links:', check_cells(K, make_links(K, 6, 'GL'), 6))

# Corollary 3.6(3): on Type C with flat side walls S1..S4=I, F_top = F_bot^{-1}
# construct links with flat side walls: choose arbitrary coarse/fine square links, then set vertical links to make S_i = I
d = 6; I = np.eye(d)
R = lambda: special_ortho_group.rvs(d, random_state=rng)
names = ['Q00','Q10','Q11','Q01','q00','q10','q11','q01']
U = {}
def setl(a, b, M): U[(a, b)] = M; U[(b, a)] = M.T
for (a, b) in [('Q00','Q10'),('Q10','Q11'),('Q11','Q01'),('Q01','Q00'),('q00','q10'),('q10','q11'),('q11','q01'),('q01','q00')]:
    setl(a, b, R())
setl('Q00', 'q00', R())
# S1 = U_{Q00 Q10} U_{Q10 q10} U_{q10 q00} U_{q00 Q00} = I  -> solve for U_{Q10 q10}
U_Q10q10 = U[('Q00','Q10')].T @ np.linalg.inv(U[('q10','q00')] @ U[('q00','Q00')]); setl('Q10','q10', U_Q10q10)
# S4 = U_{Q00 q00} U_{q00 q01} U_{q01 Q01} U_{Q01 Q00} = I -> solve for U_{q01 Q01}
U_q01Q01 = np.linalg.inv(U[('Q00','q00')] @ U[('q00','q01')]) @ np.linalg.inv(U[('Q01','Q00')]); setl('q01','Q01', U_q01Q01)
# S2 = I <=> H(Q10,q10,q11,Q11) = U_{Q10Q11}U_{Q11q11}U_{q11q10}U_{q10Q10} = I -> solve U_{Q11 q11}
U_Q11q11 = U[('Q10','Q11')].T @ np.linalg.inv(U[('q11','q10')] @ U[('q10','Q10')]); setl('Q11','q11', U_Q11q11)
def Hn(*vs):
    k = len(vs); M = np.eye(d)
    for i in range(k): M = U[(vs[(i+1) % k], vs[i])] @ M
    return M
S1 = Hn('Q00','q00','q10','Q10'); S2 = U[('Q00','Q10')] @ Hn('Q10','q10','q11','Q11') @ U[('Q10','Q00')]
S3 = U[('Q00','Q01')] @ Hn('Q01','Q11','q11','q01') @ U[('Q01','Q00')]; S4 = Hn('Q00','Q01','q01','q00')
Ftop = Hn('Q00','Q10','Q11','Q01'); Fbot = U[('Q00','q00')] @ Hn('q00','q01','q11','q10') @ U[('q00','Q00')]
print('flat walls? ||S1-I||,||S2-I||,||S3-I||,||S4-I|| =', [round(np.linalg.norm(S - I), 12) for S in (S1, S2, S3, S4)])
print('||F_top F_bot - I|| =', np.linalg.norm(Ftop @ Fbot - I), ' ||F_bot - I|| =', np.linalg.norm(Fbot - I))
