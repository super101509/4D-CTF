import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def tangential_block(V, edges, plaq, w_e, beta_p, lam_g, r0=1.0, c2=1.0, pin_soft=None, kappa=1.0,
                     pin_hard=None):
    """Sparse tangential block for one broken direction b:
    Q = sum_e c2 w_e (u_i - u_j + r0 om_e/sqrt2)^2 + sum_p beta_p (sum s om)^2 + lam_g sum om^2 + pins.
    (Exactly the e_b / B_{0b} block of the full Hessian.)"""
    nE = len(edges)
    rows, cols, vals = [], [], []
    # strain rows
    A_rows, A_cols, A_vals = [], [], []
    for e, (i, j) in enumerate(edges):
        A_rows += [e, e, e]; A_cols += [i, j, V + e]; A_vals += [1.0, -1.0, r0 / np.sqrt(2)]
    A = sp.csr_matrix((A_vals, (A_rows, A_cols)), shape=(nE, V + nE))
    H = A.T @ sp.diags(c2 * np.asarray(w_e)) @ A
    if plaq is not None and len(plaq):
        C_rows, C_cols, C_vals = [], [], []
        for p, pl in enumerate(plaq):
            for (e, s) in pl:
                C_rows.append(p); C_cols.append(V + e); C_vals.append(float(s))
        C = sp.csr_matrix((C_vals, (C_rows, C_cols)), shape=(len(plaq), V + nE))
        H = H + C.T @ sp.diags(np.asarray(beta_p)) @ C
    diag = np.zeros(V + nE)
    diag[V:] += lam_g
    if pin_soft is not None:
        diag[np.asarray(pin_soft)] += kappa
    H = (H + sp.diags(diag)).tocsr()
    if pin_hard is not None:
        keep = np.ones(V + nE, bool); keep[np.asarray(pin_hard)] = False
        H = H[keep][:, keep]
    return H



def lam_min_sparse(H):
    n = H.shape[0]
    if n < 2500:
        return np.linalg.eigvalsh(H.toarray())[0]
    vals = spla.eigsh(H, k=1, sigma=-1e-3, which='LM', return_eigenvectors=False)
    return float(np.min(vals))


