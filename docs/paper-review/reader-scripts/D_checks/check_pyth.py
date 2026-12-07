import numpy as np
rng = np.random.default_rng(3)
def rand_so(d):
    Q, R = np.linalg.qr(rng.normal(size=(d, d))); Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0: Q[:, 0] *= -1
    return Q
d = 4; c2w = 1.7
U0 = [rand_so(d) for _ in range(4)]; U1 = [rand_so(d) for _ in range(4)]
eps = np.array([1, -1, -1, 1.0])
phiP0, phiP1 = rng.normal(size=d), rng.normal(size=d)
phic = [rng.normal(size=d) for _ in range(4)]
phiB = np.concatenate(phic)
P0 = 0.5 * np.vstack([U0[c].T for c in range(4)])            # 4d x d, blocks (1/2) U^(0)T
P1 = 0.5 * np.vstack([eps[c] * U1[c].T for c in range(4)])
print("P0^T P0 = I:", np.allclose(P0.T @ P0, np.eye(d)), " P1^T P1 = I:", np.allclose(P1.T @ P1, np.eye(d)),
      " P0^T P1 = 0 (independent links)?", np.allclose(P0.T @ P1, 0))
lhs = 0.25 * sum(np.linalg.norm(phiP0 - U0[c] @ phic[c])**2 for c in range(4))
rhs = np.linalg.norm(phiP0 - 0.5 * P0.T @ phiB)**2 + 0.25 * np.linalg.norm((np.eye(4*d) - P0 @ P0.T) @ phiB)**2
print("(4.11) lhs, rhs:", lhs, rhs)
E_RG = c2w/2 * 0.25 * sum(np.linalg.norm(phiP0 - U0[c] @ phic[c])**2 for c in range(4)) \
     + c2w/2 * np.linalg.norm(phiP1 - 0.25 * sum(eps[c] * U1[c] @ phic[c] for c in range(4)))**2
E_A = c2w/2 * np.linalg.norm(phiP0 - 0.5 * P0.T @ phiB)**2 + c2w/2 * 0.25 * np.linalg.norm((np.eye(4*d) - P0 @ P0.T) @ phiB)**2 \
     + c2w/2 * np.linalg.norm(phiP1 - 0.5 * P1.T @ phiB)**2
print("E_AG-RG - E_RG =", E_A - E_RG)
# Block-QR covariance: X_B -> g_B X_B  =>  projector conjugates
X = rng.normal(size=(4*d, 8)); gB = np.zeros((4*d, 4*d))
for c in range(4): gB[c*d:(c+1)*d, c*d:(c+1)*d] = rand_so(d)
Q, _ = np.linalg.qr(X); Qg, _ = np.linalg.qr(gB @ X)
print("block-QR projector covariance error:", np.linalg.norm(Qg @ Qg.T - gB @ Q @ Q.T @ gB.T))
