import numpy as np
from scipy.stats import special_ortho_group
rng = np.random.default_rng(2); d = 6; I = np.eye(d)
R = lambda: special_ortho_group.rvs(d, random_state=rng)
U = {}
def setl(a, b, M): U[(a, b)] = M; U[(b, a)] = M.T
# arbitrary fine bottom-square links and vertical links
for (a, b) in [('q00','q10'),('q10','q11'),('q11','q01'),('q01','q00'),('Q00','q00'),('Q10','q10'),('Q11','q11'),('Q01','q01')]:
    setl(a, b, R())
# trapezoid side wall (Q_a, q_a, q_b, Q_b) flat  <=>  U_{Qa Qb} U_{Qb qb} U_{qb qa} U_{qa Qa} = I  -> coarse link determined
for (qa, qb) in [('q00','q10'),('q10','q11'),('q11','q01'),('q01','q00')]:
    Qa, Qb = 'Q' + qa[1:], 'Q' + qb[1:]
    setl(Qa, Qb, np.linalg.inv(U[(Qb, qb)] @ U[(qb, qa)] @ U[(qa, Qa)]))
def Hn(*vs):
    M = np.eye(d)
    for i in range(len(vs)): M = U[(vs[(i+1) % len(vs)], vs[i])] @ M
    return M
S1 = Hn('Q00','q00','q10','Q10'); S2 = U[('Q00','Q10')] @ Hn('Q10','q10','q11','Q11') @ U[('Q10','Q00')]
S3 = U[('Q00','Q01')] @ Hn('Q01','Q11','q11','q01') @ U[('Q01','Q00')]; S4 = Hn('Q00','Q01','q01','q00')
Ftop = Hn('Q00','Q10','Q11','Q01'); Fbot = U[('Q00','q00')] @ Hn('q00','q01','q11','q10') @ U[('q00','Q00')]
print('side walls flat:', [float(np.linalg.norm(S - I)) < 1e-12 for S in (S1, S2, S3, S4)])
print('||F_top - F_bot^{-1}|| =', np.linalg.norm(Ftop - Fbot.T), '; ||F_bot - I|| =', np.linalg.norm(Fbot - I), '; ||F_top - I|| =', np.linalg.norm(Ftop - I))
print('conjugacy-class check: eig angles of F_bot and F_top:', np.sort(np.round(np.angle(np.linalg.eigvals(Fbot)), 6)), np.sort(np.round(np.angle(np.linalg.eigvals(Ftop)), 6)))
