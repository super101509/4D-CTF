"""Referee cross-check (chapter 2): every scalar constant quoted in the chapter, recomputed independently
with mpmath at 40 digits (no import of t2lib).

Conventions: g(phi) = sqrt2 (cos^3 phi sin phi - phi sin^2 phi); gamma(s) = g(s/sqrt2); Gamma(s) = sqrt2 gamma(s);
R_cp(s) = sin(2 sqrt2 s)/(2 sqrt2); eps4(d, delta) = sqrt(d)(1+M+M^2+M^3) delta/(1+sqrt(1-delta)), M = sqrt(1+delta).
Run: OMP_NUM_THREADS=1 python3 -I t2r_constants.py   (prints only; writes nothing)
"""
from mpmath import mp, mpf, sqrt, sin, cos, tan, asin, atan, log, pi, quad, findroot, exp, degrees

mp.dps = 40
S2 = sqrt(2)


def g(p):
    return S2 * (cos(p) ** 3 * sin(p) - p * sin(p) ** 2)


def gam(s):
    return g(s / S2)


def Gam(s):
    return S2 * gam(s)


def Rcp(s):
    return sin(2 * S2 * s) / (2 * S2)


def eps4(d, dl):
    M = sqrt(1 + dl)
    return sqrt(d) * (1 + M + M ** 2 + M ** 3) * dl / (1 + sqrt(1 - dl))


def sfwd(D):
    return asin(sqrt(D)) / S2


def dg(p):  # g'(phi)/sqrt2 = cos2p - sin^2 2p - p sin 2p
    return cos(2 * p) - sin(2 * p) ** 2 - p * sin(2 * p)


phi_crit = findroot(g, 0.7)
phi_opt = findroot(dg, 0.37)
s_crit, s_opt = S2 * phi_crit, S2 * phi_opt
eps_prov = Gam(s_opt)
print("=== lock constants ===")
print(f"phi_crit = {float(degrees(phi_crit)):.10f} deg, s_crit = {float(s_crit):.10f}")
print(f"phi_opt  = {float(degrees(phi_opt)):.10f} deg, s_opt  = {float(s_opt):.10f}, eps_prov = {float(eps_prov):.10f}")
print(f"slope s_opt/eps_prov = {float(s_opt/eps_prov):.10f};  Gamma(sqrt2 pi/8) = {float(Gam(S2*pi/8)):.10f}")

e16, e8, e6 = eps4(16, mpf('1e-5')), eps4(8, mpf('1e-5')), eps4(6, mpf('1e-5'))
print("\n=== gate constants (delta_inv = 1e-5) ===")
print(f"eps4(16) = {float(e16):.6e}, eps4(8) = {float(e8):.6e}, eps4(6) = {float(e6):.6e}")
s_in = sfwd(mpf('0.96'))
s_out = sfwd(mpf('0.413') + e16)
s_out0 = sfwd(mpf('0.413'))
s_exit = sqrt((mpf('0.413') - e16) / 2)
s_acc = sqrt((mpf('0.96') - 2 * e16) / 2)
d_min, r_vor = pi / S2, pi / (2 * S2)
print(f"s_in = {float(s_in):.10f}; s_out = {float(s_out):.10f}; s_out(no eps4) = {float(s_out0):.10f}")
print(f"s_exit = {float(s_exit):.10f}; s_acc = {float(s_acc):.10f}; d_min = {float(d_min):.10f}; r_vor = {float(r_vor):.10f}")
print(f"theta_max at exit <= s_out/sqrt2 = {float(degrees(s_out/S2)):.6f} deg (no eps4: {float(degrees(s_out0/S2)):.6f})")
print(f"v2.0 0.493649 <-> Delta4 = {float(sin(S2*mpf('0.493649'))**2):.8f}")
print(f"delta_adm = s_acc - s_out = {float(s_acc - s_out):.8f}  ({float(degrees((s_acc-s_out)/S2)):.4f} deg single plane)")
print(f"delta_safe = d_min - s_in - s_out = {float(d_min - s_in - s_out):.8f}")
print(f"fail-safe threshold d_min - s_in = {float(d_min - s_in):.8f}; undetectable d_min - sfwd(0.96-eps4) = "
      f"{float(d_min - sfwd(mpf('0.96') - e16)):.8f}; gap = {float(s_in - sfwd(mpf('0.96') - e16)):.4e}")
print(f"3A bound 2 sqrt2 pi/3 - s_in = {float(2*S2*pi/3 - s_in):.8f};  r_vor - 0 = {float(r_vor):.6f}")
print(f"gamma(s_in) = {float(gam(s_in)):.8f}, R_cp(s_in) = {float(Rcp(s_in)):.8f}")
print(f"Gamma(s_exit) = {float(Gam(s_exit)):.8f}; Gamma(s_in) = {float(Gam(s_in)):.8f}; Gamma(s_acc) = {float(Gam(s_acc)):.8f}")
print(f"Gamma(0.454379) = {float(Gam(mpf('0.454379'))):.8f}; Gamma(0.968339) = {float(Gam(mpf('0.968339'))):.8f}")

print("\n=== continuous times (eta = 1, mu = 8) ===")
mu = mpf(8)


def Tcert(a, b):
    return quad(lambda x: 1 / gam(x), [b, a]) / mu


def Tcp(a, b):
    return log(tan(S2 * a) / tan(S2 * b)) / mu


for lab, a, b in [("s_in -> s_exit", s_in, s_exit), ("s_in -> s_out", s_in, s_out), ("s_in -> s_opt", s_in, s_opt),
                  ("0.9 -> s_exit", mpf('0.9'), s_exit), ("s_acc -> s_exit", s_acc, s_exit),
                  ("s_exit -> 1e-3", s_exit, mpf('1e-3'))]:
    print(f"{lab:18s}: T_cert = {float(Tcert(a, b)):.6f}  (eta mu T = {float(mu*Tcert(a,b)):.4f});"
          f" coordinate plane = {float(Tcp(a, b)):.6f}")
frac = quad(lambda x: 1 / gam(x), [mpf('0.9'), s_in]) / quad(lambda x: 1 / gam(x), [s_exit, s_in])
print(f"share of T_cert(s_in -> s_exit) spent in s > 0.9: {float(frac):.4f}")
print(f"1-plane Delta4 0.96 -> 0.413 time: {float(log(24/(mpf('0.413')/mpf('0.587')))/(2*mu)):.6f}"
      f" = {float(log(24/(mpf('0.413')/mpf('0.587')))/(2*mu)/mpf('0.0025')):.3f} steps of 0.0025")
for s0 in [s_out, s_acc, s_in, mpf('0.98')]:
    c = quad(lambda x: 1 / gam(x) - 1 / x, [0, s0])
    print(f"K({float(s0):.6f}) = {float(exp(c)):.6f}")
for s in [mpf('0.1'), mpf('0.01'), mpf('0.001'), s_in, s_acc]:
    print(f"kappa({float(s):.6f}) = gamma/s = {float(gam(s)/s):.8f}")

print("\n=== loaded roots s_-(eps), s_+(eps) ===")


def sminus(e):
    return findroot(lambda x: Gam(x) - e, (mpf('1e-6'), s_opt), solver='bisect')


def splus(e):
    return findroot(lambda x: Gam(x) - e, (s_opt, s_crit), solver='bisect')


for e in ['0.0125', '0.10', '0.25', '0.40', '0.45', '0.48']:
    e = mpf(e)
    print(f"eps = {float(e):.4f}: s_- = {float(sminus(e)):.6f} (eps/sqrt2 = {float(e/S2):.6f}, slope bound "
          f"{float(e*s_opt/eps_prov):.6f}); s_+ = {float(splus(e)):.6f}")

print("\n=== write-ready threshold table ===")
for Dw in ['0.413', '0.2', '0.1', '0.05', '0.0373', '0.01', '0.001']:
    Dw = mpf(Dw)
    r = sfwd(Dw + e16)
    print(f"D_w = {float(Dw):.4f}: r <= {float(r):.6f}; delta_adm = {float(s_acc - r):.6f}"
          f" ({float(degrees((s_acc-r)/S2)):.3f} deg)")
print(f"D_w needed for delta_adm >= sqrt2 pi/8 = {float(S2*pi/8):.6f}: D_w + eps4 <= "
      f"{float(sin(S2*(s_acc - S2*pi/8))**2):.6f}")

print("\n=== Cor 2.9 regeneration times (eta = 1, mu = 8) ===")
for rs, dm in [('0.1', '0.3'), ('0.3', '0.5'), ('0.4936', '0.1992'), ('0.2', '0.7'), ('0.4', '0.55')]:
    rs, dm = mpf(rs), mpf(dm)
    print(f"(r*, delta) = ({float(rs)}, {float(dm)}): T_cert = {float(Tcert(rs+dm, rs)):.5f};"
          f" tan-law (conj.) = {float(Tcp(rs+dm, rs)):.5f}")

print("\n=== directed roundings of every bound quoted in chapter_final (ru = rounded up, rd = rounded down) ===")
from mpmath import floor as mfloor, ceil as mceil


def ru(x, nd=6):
    q = mpf(10) ** nd
    return f"{float(mceil(x * q) / q):.{nd}f}"


def rd(x, nd=6):
    q = mpf(10) ** nd
    return f"{float(mfloor(x * q) / q):.{nd}f}"


print(f"thresholds on eps (rd): Gamma(s_exit) {rd(Gam(s_exit))}, Gamma(s_in) {rd(Gam(s_in))}, Gamma(s_acc) {rd(Gam(s_acc))}")
for lab, a, b in [("s_in -> s_exit", s_in, s_exit), ("s_in -> s_out", s_in, s_out), ("s_in -> s_opt", s_in, s_opt),
                  ("s_acc -> s_exit", s_acc, s_exit), ("s_exit -> 1e-3", s_exit, mpf('1e-3'))]:
    print(f"T_cert {lab:16s} (ru) {ru(Tcert(a, b))};  eta mu T (ru) {ru(mu * Tcert(a, b), 4)};"
          f"  coordinate plane (nearest) {float(Tcp(a, b)):.6f}")
for s0 in [s_out, s_acc, s_in, mpf('0.98')]:
    c = quad(lambda x: 1 / gam(x) - 1 / x, [0, s0])
    print(f"K({float(s0):.6f}) (ru) = {ru(exp(c), 4)}")
for Dw in ['0.413', '0.2', '0.1', '0.05', '0.01', '0.001']:
    r = sfwd(mpf(Dw) + e16)
    print(f"D_w = {Dw}: r (ru) {ru(r)}; delta_adm (rd) {rd(s_acc - r)}")
for rs, dm in [('0.1', '0.3'), ('0.3', '0.5'), ('0.4936', '0.1992'), ('0.2', '0.7'), ('0.4', '0.55')]:
    rs, dm = mpf(rs), mpf(dm)
    print(f"(r*, delta) = ({float(rs)}, {float(dm)}): T_cert (ru) {ru(Tcert(rs + dm, rs), 5)}; tan-law (ru) {ru(Tcp(rs + dm, rs), 5)}")
print(f"s_-(0.0125) (ru) {ru(sminus(mpf('0.0125')))}, s_+(0.0125) (rd) {rd(splus(mpf('0.0125')))}")
print(f"theta_max at exit (ru, deg) {ru(degrees(s_out / S2), 4)}; delta_adm (rd) {rd(s_acc - s_out)};"
      f" delta_safe (rd) {rd(d_min - s_in - s_out)}; fail-safe (rd) {rd(d_min - s_in)};"
      f" undetectable (ru) {ru(d_min - sfwd(mpf('0.96') - e16))}; 3A (rd) {rd(2 * S2 * pi / 3 - s_in)}")
print(f"Stage Ib: sqrt2 pi/8 = {float(S2 * pi / 8):.7f}; ||R - I||_F at pi/8 = 2 sqrt2 sin(pi/16) = {float(2 * S2 * sin(pi / 16)):.7f};"
      f" 2 sin(pi/8) = {float(2 * sin(pi / 8)):.7f} (single-plane angle {float(degrees(2 * asin(2 * sin(pi / 8) / (2 * S2)))):.3f} deg)")
print(f"r + delta for r = s_out, delta = sqrt2 pi/8: {float(s_out + S2 * pi / 8):.6f} (< fail-safe 1.253102)")
