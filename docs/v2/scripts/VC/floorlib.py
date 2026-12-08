"""
floorlib.py -- optimisation of crystal "floors" over orthonormal bases.

For a representation R (array (120, d, d)) and Q in O(d) put X_g = Q R_g Q^T and
Delta4(X) = d - sum_ab X_ab^4 >= 0 (zero iff X is a signed permutation matrix).

  F_mean(Q) = mean_g Delta4(X_g)          (mean over all 120 elements, identity included)
  F_max(Q)  = max_g  Delta4(X_g)

floor_mean(R) = min_Q F_mean(Q), floor_max(R) = min_Q F_max(Q).  Minimisation over
Q = expm(W) Q0 (W skew), L-BFGS on W with the exact gradient (adjoint of the Frechet
derivative of expm), re-centred repeatedly; many random starts (Haar Q0).
F_max is minimised through the smooth surrogate (1/p) log mean_g exp(p Delta4_g) with
increasing p, then polished with SLSQP on the epigraph form.
"""
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import minimize


def skew_from_vec(w, d):
    W = np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    W[iu] = w
    return W - W.T


def vec_from_skew(G):
    d = G.shape[0]
    iu = np.triu_indices(d, 1)
    return (G - G.T)[iu]          # gradient wrt upper-triangular parameters


def haar(d, rng):
    A = rng.standard_normal((d, d))
    Q, Rr = np.linalg.qr(A)
    return Q * np.sign(np.diag(Rr))


def deltas(Q, R):
    X = np.einsum("ij,gjk,lk->gil", Q, R, Q)
    return R.shape[-1] - np.sum(X ** 4, axis=(1, 2)), X


def egrad_weighted(Q, R, wts):
    """Euclidean gradient of sum_g wts_g Delta4(Q R_g Q^T) wrt Q."""
    X = np.einsum("ij,gjk,lk->gil", Q, R, Q)
    Y = X ** 3 * wts[:, None, None]
    # d Delta4 = -4 sum X^3 . dX, dX = dQ R Q^T + Q R dQ^T
    G = -4.0 * (np.einsum("gij,jk,glk->il", Y, Q, R) + np.einsum("gji,jk,gkl->il", Y, Q, R))
    return G


def _obj_mean(w, Q0, R, d):
    W = skew_from_vec(w, d)
    Q = expm(W) @ Q0
    dl, _ = deltas(Q, R)
    wts = np.full(R.shape[0], 1.0 / R.shape[0])
    G = egrad_weighted(Q, R, wts)          # dF/dQ
    # Q = expm(W) Q0 : dF = <G Q0^T, L(W, dW)> = <L(W^T, G Q0^T), dW>
    GW = expm_frechet(W.T, G @ Q0.T, compute_expm=False)
    return float(dl.mean()), vec_from_skew(GW)


def minimise_mean(R, Q0, rounds=6, tol=1e-13):
    d = R.shape[-1]
    Q = Q0.copy()
    nparam = d * (d - 1) // 2
    last = None
    for _ in range(rounds):
        res = minimize(_obj_mean, np.zeros(nparam), args=(Q, R, d), jac=True, method="L-BFGS-B",
                       options={"maxiter": 3000, "gtol": 1e-12, "ftol": 1e-15})
        Q = expm(skew_from_vec(res.x, d)) @ Q
        Q, _ = np.linalg.qr(Q)  # numerical hygiene (Q already orthogonal)
        f = deltas(Q, R)[0].mean()
        if last is not None and abs(last - f) < tol:
            break
        last = f
    return f, Q


def riem_grad_norm_mean(Q, R):
    wts = np.full(R.shape[0], 1.0 / R.shape[0])
    G = egrad_weighted(Q, R, wts)
    S = G @ Q.T
    return np.linalg.norm(S - S.T) / 2


def _obj_lse(w, Q0, R, d, p):
    W = skew_from_vec(w, d)
    Q = expm(W) @ Q0
    dl, _ = deltas(Q, R)
    m = dl.max()
    e = np.exp(p * (dl - m))
    val = m + np.log(e.mean()) / p
    wts = e / e.sum()
    G = egrad_weighted(Q, R, wts)
    GW = expm_frechet(W.T, G @ Q0.T, compute_expm=False)
    return float(val), vec_from_skew(GW)


def minimise_max(R, Q0, ps=(5, 20, 80, 320, 1280), polish=True):
    d = R.shape[-1]
    Q = Q0.copy()
    nparam = d * (d - 1) // 2
    for p in ps:
        for _ in range(3):
            res = minimize(_obj_lse, np.zeros(nparam), args=(Q, R, d, p), jac=True,
                           method="L-BFGS-B", options={"maxiter": 2000, "gtol": 1e-12})
            Q = expm(skew_from_vec(res.x, d)) @ Q
    if polish:
        # epigraph SLSQP: min t s.t. Delta4_g(expm(W) Q) <= t
        def fun(x):
            return x[-1]

        def fun_jac(x):
            g = np.zeros_like(x)
            g[-1] = 1.0
            return g

        def cons(x):
            W = skew_from_vec(x[:-1], d)
            dl, _ = deltas(expm(W) @ Q, R)
            return x[-1] - dl

        def cons_jac(x):
            W = skew_from_vec(x[:-1], d)
            E = expm(W)
            Qx = E @ Q
            J = np.zeros((R.shape[0], x.size))
            J[:, -1] = 1.0
            X = np.einsum("ij,gjk,lk->gil", Qx, R, Qx)
            for gi in range(R.shape[0]):
                wts = np.zeros(R.shape[0])
                wts[gi] = 1.0
                Y = X[gi] ** 3
                G = -4.0 * (Y @ Qx @ R[gi].T + Y.T @ Qx @ R[gi])
                GW = expm_frechet(W.T, G @ Q.T, compute_expm=False)
                J[gi, :-1] = -vec_from_skew(GW)
            return J
        dl0, _ = deltas(Q, R)
        x0 = np.concatenate([np.zeros(nparam), [dl0.max()]])
        res = minimize(fun, x0, jac=fun_jac, method="SLSQP",
                       constraints=[{"type": "ineq", "fun": cons, "jac": cons_jac}],
                       options={"maxiter": 500, "ftol": 1e-14})
        Qp = expm(skew_from_vec(res.x[:-1], d)) @ Q
        if deltas(Qp, R)[0].max() <= deltas(Q, R)[0].max() + 1e-12:
            Q = Qp
    return deltas(Q, R)[0].max(), Q
