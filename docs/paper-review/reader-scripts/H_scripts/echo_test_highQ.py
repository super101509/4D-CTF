# Independent numerical check of Theorem 6.12 (Echo PO-EP) on a small forced nonlinear gyroscopic oscillator.
import numpy as np
from scipy.integrate import solve_ivp

n = 2
M = np.diag([1.0, 1.3])
g = 0.4
G = g*np.array([[0., 1.], [-1., 0.]])
Tp = 2*np.pi/1.05
w0 = 2*np.pi/Tp
A = 0.8
def J(t):  return np.array([A*np.cos(w0*t), 0.3*A*np.sin(w0*t)])
def ytgt(t): return np.array([0.5*np.sin(w0*t+0.3), 0.2*np.cos(w0*t)])

def gradE(x, k, a=0.5):  # E = 0.5 k |x|^2 + a/4 |x|^4 + 0.2 x0^3/3
    r2 = x@x
    return k*x + a*r2*x + np.array([0.2*x[0]**2, 0.0])
def hessE(x, k, a=0.5):
    r2 = x@x
    H = k*np.eye(n) + a*(r2*np.eye(n) + 2*np.outer(x, x))
    H[0,0] += 0.4*x[0]
    return H
def dk_gradE(x): return x            # d/dk of grad_x E
def dk_E(x): return 0.5*(x@x)        # d/dk of E

Minv = np.linalg.inv(M)
def periodic_orbit(rhs_force, Gam, Gsign, k, beta=0.0, nudge=None, nper=700):
    # M xdd + (Gam + Gsign*G) xd + gradE = force(t) - beta*grad L
    def f(t, s):
        x, v = s[:n], s[n:]
        F = rhs_force(t) - (Gam + Gsign*G)@v - gradE(x, k)
        if nudge is not None and beta != 0.0:
            F = F - beta*nudge(t, x)
        return np.concatenate([v, Minv@F])
    s0 = np.zeros(2*n)
    sol = solve_ivp(f, [0, nper*Tp], s0, rtol=1e-11, atol=1e-13, dense_output=False, t_eval=None)
    sT = sol.y[:, -1]
    # one more period with dense output for integrals, starting at t = nper*Tp == 0 mod Tp
    sol2 = solve_ivp(f, [nper*Tp, (nper+1)*Tp], sT, rtol=1e-12, atol=1e-14, dense_output=True)
    return sol2, nper*Tp

def period_avg(sol2, t0, func, N=4000):
    ts = np.linspace(t0, t0+Tp, N+1)
    vals = np.array([func(t - t0, sol2.sol(t)[:n]) for t in ts])
    # trapezoid
    return np.trapezoid(vals, ts)/Tp

for gam in [0.2, 0.1, 0.05, 0.025]:
    Gam = gam*np.eye(n)
    k = 1.0
    Q = w0*1.0/gam
    # --- forward periodic orbit and its loss gradient by finite differences in k
    def Lbar(kk):
        sol2, t0 = periodic_orbit(J, Gam, -1.0, kk)
        return period_avg(sol2, t0, lambda t, x: 0.5*np.sum((x - ytgt(t))**2))
    h = 1e-4
    g_fd = (Lbar(k+h) - Lbar(k-h))/(2*h)
    # --- record forward orbit for echo drive
    sol2, t0 = periodic_orbit(J, Gam, -1.0, k)
    def xdot0(s):  # s in [0,Tp]
        return sol2.sol(t0 + (s % Tp))[n:]
    def x0(s): return sol2.sol(t0 + (s % Tp))[:n]
    # Echo drive: J_echo(t) = J(Tp - t) + 2 Gam xdot_rev(t), xdot_rev(t) = -xdot0(Tp - t)
    def Jecho(t):
        tt = t % Tp
        return J(Tp - tt) + 2*Gam@(-xdot0(Tp - tt))
    # Echo system: M xdd + (Gam + G) xd + gradE = Jecho - beta*gradL(x, ytgt(Tp - t))
    nudge = lambda t, x: (x - ytgt(Tp - (t % Tp)))
    def echo_I(beta):
        s2, te = periodic_orbit(Jecho, Gam, +1.0, k, beta=beta, nudge=nudge, nper=700)
        return period_avg(s2, te, lambda t, x: dk_E(x)), s2, te
    b = 1e-4
    Ip, _, _ = echo_I(+b); Im, _, _ = echo_I(-b)
    g_echo = (Ip - Im)/(2*b)
    # naive passive EP: nudge the forward system itself
    nudgeF = lambda t, x: (x - ytgt(t % Tp))
    def fwd_I(beta):
        s2, te = periodic_orbit(J, Gam, -1.0, k, beta=beta, nudge=nudgeF)
        return period_avg(s2, te, lambda t, x: dk_E(x))
    g_naive = (fwd_I(+b) - fwd_I(-b))/(2*b)
    # check echo free orbit equals x_rev
    I0, s0e, te0 = echo_I(0.0)
    ts = np.linspace(0, Tp, 50)
    err_rev = max(np.linalg.norm(s0e.sol(te0 + t)[:n] - x0(Tp - t)) for t in ts)
    print(f"gamma={gam} Q={Q:.2f}: dL/dk FD={g_fd:.8f}  Echo PO-EP={g_echo:.8f}  rel.err={abs(g_echo-g_fd)/abs(g_fd):.2e}  naive={g_naive:.6f} naive relerr={abs(g_naive-g_fd)/abs(g_fd):.3e}  max|x_echo - x_rev|={err_rev:.2e}")

    # --- monodromy similarity check (6.27)
    def var_rhs(Gsign, Hfun):
        def f(t, Y):
            Y = Y.reshape(2*n, 2*n)
            Hm = Hfun(t)
            Aop = np.block([[np.zeros((n,n)), np.eye(n)], [-Minv@Hm, -Minv@(Gam + Gsign*G)]])
            return (Aop@Y).ravel()
        return f
    PhiD = solve_ivp(var_rhs(-1.0, lambda t: hessE(x0(t), k)), [0, Tp], np.eye(2*n).ravel(), rtol=1e-12, atol=1e-14).y[:, -1].reshape(2*n, 2*n)
    PhiE = solve_ivp(var_rhs(+1.0, lambda t: hessE(x0(Tp - t), k)), [0, Tp], np.eye(2*n).ravel(), rtol=1e-12, atol=1e-14).y[:, -1].reshape(2*n, 2*n)
    JL = np.block([[Gam - G, M], [-M, np.zeros((n,n))]])
    R = np.block([[np.eye(n), np.zeros((n,n))], [np.zeros((n,n)), -np.eye(n)]])
    S = R@np.linalg.inv(JL).T
    pred = S@PhiD.T@np.linalg.inv(S)
    print("   ||Phi_echo - (R J^-T) Phi_D^T (R J^-T)^-1|| =", np.linalg.norm(PhiE - pred), " multipliers D:", np.sort(np.abs(np.linalg.eigvals(PhiD))), " echo:", np.sort(np.abs(np.linalg.eigvals(PhiE))))
