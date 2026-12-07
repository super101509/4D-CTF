import os
"""D16: what the continuous fields see on the gate pattern opened by Phase 2 for the
lollipop instance (traced walk s-a-b-c-a-t, opened edges {sa, at, ab, bc, ca}).
(1) E_s (lambda=0) minimum with pinned Phi_s=I, Phi_t=g_req on opened edges (w=1) -> frustration
(2) linear transport (connection-Laplacian harmonic extension, Phi_s=I, absorbing Phi_t=0) -> flux into t
Compare with a corridor that is a simple valid path (zero strain, exact SO(6))."""
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol1b import *
np.set_printoptions(precision=5, suppress=True)

T01 = rho(cyc((0, 1)))
s, t, a, b, c = 0, 1, 2, 3, 4
G3 = Graph(5)
G3.add_edge(s, a, I6); G3.add_edge(a, t, I6); G3.add_edge(a, b, T01)
G3.add_edge(b, c, I6); G3.add_edge(c, a, I6)
greq = T01
edges = [(s, a), (a, t), (a, b), (b, c), (c, a)]
interior = [a, b, c]
idx = {v: i for i, v in enumerate(interior)}

def solve(pins):
    """minimise sum_e ||Phi_v - U_vu Phi_u||_F^2 over interior frames (unit weights).
    Linear: block Laplacian L X = rhs (6x6 blocks)."""
    n = len(interior)
    A = np.zeros((6 * n, 6 * n)); R = np.zeros((6 * n, 6))
    for (u, v) in edges:
        Uvu = G3.U[(v, u)]
        # term ||Phi_v - Uvu Phi_u||^2 ; gradient wrt Phi_v: 2(Phi_v - Uvu Phi_u), wrt Phi_u: -2Uvu^T(Phi_v - Uvu Phi_u)
        for (x, y, Uxy) in ((v, u, Uvu), (u, v, Uvu.T)):
            # contribution to equation for x: Phi_x - Uxy Phi_y
            if x in idx:
                i = idx[x]
                A[6*i:6*i+6, 6*i:6*i+6] += np.eye(6)
                if y in idx:
                    j = idx[y]
                    A[6*i:6*i+6, 6*j:6*j+6] -= Uxy
                else:
                    R[6*i:6*i+6] += Uxy @ pins[y]
    X = np.linalg.solve(A, R)
    Phi = dict(pins)
    for v in interior:
        Phi[v] = X[6*idx[v]:6*idx[v]+6]
    return Phi

Phi = solve({s: I6, t: greq})
E = sum(np.linalg.norm(Phi[v] - G3.U[(v, u)] @ Phi[u])**2 for (u, v) in edges)
print("(1) min sum_e ||Phi_v - U_vu Phi_u||^2 on opened gate pattern (pinned I, g_req):", round(E, 6))
for v in interior:
    print(f"    interior vertex {v}: ||Phi^T Phi - I||_F = {np.linalg.norm(Phi[v].T @ Phi[v] - I6):.4f}")
for (u, v) in edges:
    print(f"    edge {u}->{v}: strain ||Phi_v-U_vu Phi_u||^2 = {np.linalg.norm(Phi[v]-G3.U[(v,u)]@Phi[u])**2:.4f}")

Phi0 = solve({s: I6, t: np.zeros((6, 6))})
flux = G3.U[(t, a)] @ Phi0[a]
sv = np.linalg.svd(flux / np.linalg.norm(flux, 2), compute_uv=False)
alpha = np.trace(flux @ I6.T); beta = None
# decompose flux = x I + y rho(01)
Bm = np.stack([I6.ravel(), T01.ravel()], 1)
coef, *_ = np.linalg.lstsq(Bm, flux.ravel(), rcond=None)
print("(2) linear transport, absorbing t: flux_t = %.4f*I + %.4f*rho((01))  (residual %.1e)" %
      (coef[0], coef[1], np.linalg.norm(Bm @ coef - flux.ravel())))
print("    singular values of normalised flux:", sv)
fn = flux / np.linalg.norm(flux, 2)
Uu, S_, Vt = np.linalg.svd(fn); polar = Uu @ Vt
print("    polar-projected mismatch ||polar(flux) - g_req||_F =", round(np.linalg.norm(polar - greq), 4),
      "; M(polar, g_req) =", round(M(polar, greq), 4))
