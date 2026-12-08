"""Chapter 1, script (d): every constant of the chapter at high precision (mpmath, 40 digits).

Section 5 (referee revision): the IF1 tolerances on eps_4 and eps_4(d, 1e-5) under the sharp reading of
Lemma 1.18 (eta = 1 - sqrt(1 - delta), M = sqrt(1 + delta)) and the factor-2 loose reading (eta = delta, M = 1).

Run: OMP_NUM_THREADS=1 python3 -I T1_constants.py      (about 1 s; writes only to stdout)
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
SQ2 = mp.sqrt(2)
PI = mp.pi


def k(phi):
    return mp.cos(phi) ** 3 * mp.sin(phi) - phi * mp.sin(phi) ** 2


def kp(phi):
    return mp.cos(phi) ** 4 - 3 * mp.cos(phi) ** 2 * mp.sin(phi) ** 2 - mp.sin(phi) ** 2 - phi * mp.sin(2 * phi)


def kpp(phi):
    return -mp.sin(2 * phi) * (5 * mp.cos(phi) ** 2 - 3 * mp.sin(phi) ** 2 + 2) - 2 * phi * mp.cos(2 * phi)


def g(phi):
    return SQ2 * k(phi)


def Gam(s):
    return 2 * k(s / SQ2)


def H_lb(phi):
    c, sn = mp.cos(phi), mp.sin(phi)
    return c - mp.mpf(3) / 2 * mp.sin(2 * phi) ** 2 - phi * mp.sqrt((9 * (1 - c) + 2 * sn ** 4) / 2)


def deg(x):
    return x * 180 / PI


def p(label, val, n=16):
    print(f"  {label:<58s} = {mp.nstr(val, n)}")


print("=== 0. symbolic check of k', k'' (sympy) ===")
x = sp.symbols("x")
ks = sp.cos(x) ** 3 * sp.sin(x) - x * sp.sin(x) ** 2
kp_s = sp.cos(x) ** 4 - 3 * sp.cos(x) ** 2 * sp.sin(x) ** 2 - sp.sin(x) ** 2 - x * sp.sin(2 * x)
kpp_s = -sp.sin(2 * x) * (5 * sp.cos(x) ** 2 - 3 * sp.sin(x) ** 2 + 2) - 2 * x * sp.cos(2 * x)
print("  simplify(diff(k) - k')  =", sp.simplify(sp.diff(ks, x) - kp_s))
print("  simplify(diff(k,2) - k'') =", sp.simplify(sp.diff(ks, x, 2) - kpp_s))
hs = 2 * x * (2 - x) * (1 - x) ** 2
print("  h(a) = 2a(2-a)(1-a)^2 expanded:", sp.expand(hs), "; h'' =", sp.factor(sp.diff(hs, x, 2)))
print("  roots of 6a^2-12a+5:", [sp.nsimplify(r) for r in sp.solve(6 * x ** 2 - 12 * x + 5, x)],
      "=", [float(r) for r in sp.solve(6 * x ** 2 - 12 * x + 5, x)])
c = sp.symbols("c")
print("  2c^2(1-c^2) with c=cos(alpha) equals sin^2(2 alpha)/2:",
      sp.simplify(2 * sp.cos(x) ** 2 * (1 - sp.cos(x) ** 2) - sp.sin(2 * x) ** 2 / 2) == 0)

print("\n=== 1. lock constants (Theorem 1.5 / Corollary 1.7) ===")
phi_opt = mp.findroot(kp, 0.38)
eps_prov = 2 * k(phi_opt)
s_opt = SQ2 * phi_opt
phi_crit = mp.findroot(k, 0.70)
s_crit = SQ2 * phi_crit
p("phi_opt [rad]", phi_opt, 20)
p("phi_opt [deg]", deg(phi_opt), 20)
p("s_opt = sqrt2 phi_opt", s_opt, 20)
p("eps_prov = max_s Gam(s) = 2 k(phi_opt)", eps_prov, 20)
p("g(phi_opt) = eps_prov/sqrt2", g(phi_opt), 20)
p("Gam(pi/(4 sqrt2)) = 2 k(pi/8)   [elementary pi/8 bound]", 2 * k(PI / 8), 20)
p("phi_crit [rad] (zero of k)", phi_crit, 20)
p("phi_crit [deg]", deg(phi_crit), 20)
p("s_crit = sqrt2 phi_crit", s_crit, 20)
p("pi/(2 sqrt2) (coordinate-plane basin radius)", PI / (2 * SQ2), 20)
p("s_crit / (pi/(2 sqrt2))", s_crit / (PI / (2 * SQ2)), 12)
p("pi/(4 sqrt2) (v1.1 trapping radius s*)", PI / (4 * SQ2), 20)
p("pi/sqrt2 (min distance between crystal points)", PI / SQ2, 20)
p("slope s_opt/eps_prov  (chord bound s_- <= slope*eps)", s_opt / eps_prov, 20)
p("1/2 - eps_prov (gap to sharp coordinate-plane threshold)", mp.mpf(1) / 2 - eps_prov, 12)
p("relative gap (1/2 - eps_prov)/(1/2)", 1 - 2 * eps_prov, 12)
p("g(pi/8) / (1/(2 sqrt2))  [proved fraction of (3.27)]", g(PI / 8) * 2 * SQ2, 16)
p("k''(phi) max on [0, pi/4] (must be < 0 except at 0)",
  max(kpp(mp.mpf(i) / 2000 * PI / 4) for i in range(1, 2001)), 8)
p("k''(pi/4)", kpp(PI / 4), 12)
p("k(pi/4) (< 0)", k(PI / 4), 12)
p("k'(phi_opt) residual", kp(phi_opt), 5)
# k < 0 on [pi/4, pi/2]
p("max k on [pi/4, pi/2] (grid of 4001)", max(k(PI / 4 + mp.mpf(i) / 4000 * PI / 4) for i in range(4001)), 8)

print("\n=== 2. s_-(eps), s_+(eps) table (roots of Gam(s) = eps) ===")
print(f"  {'eps':>8s} {'s_-(eps)':>14s} {'eps/sqrt2':>12s} {'slope*eps':>12s} {'s_+(eps)':>12s}")
for e in [mp.mpf("0.0125"), mp.mpf("0.0166"), mp.mpf("0.05"), mp.mpf("0.1"), mp.mpf("0.2"), mp.mpf("0.3"),
          mp.mpf("0.4"), mp.mpf("0.45"), mp.mpf("0.47"), mp.mpf("0.48"), mp.mpf("0.489")]:
    sm = mp.findroot(lambda s: Gam(s) - e, (mp.mpf("1e-6"), s_opt), solver="bisect")
    sp_ = mp.findroot(lambda s: Gam(s) - e, (s_opt, s_crit), solver="bisect")
    print(f"  {mp.nstr(e, 6):>8s} {mp.nstr(sm, 10):>14s} {mp.nstr(e / SQ2, 8):>12s} "
          f"{mp.nstr(s_opt / eps_prov * e, 8):>12s} {mp.nstr(sp_, 10):>12s}")

print("\n=== 3. uniqueness threshold eps_uniq: H_lb(phi_-(eps)) = eps/2 (Theorem 1.10, H_lb of Proposition 1.9) ===")


def phi_minus(e):
    return mp.findroot(lambda f: 2 * k(f) - e, (mp.mpf("1e-8"), phi_opt), solver="bisect")


def uq(e):
    return H_lb(phi_minus(e)) - e / 2


eps_uniq = mp.findroot(uq, (mp.mpf("0.40"), mp.mpf("0.489")), solver="bisect")
p("eps_uniq", eps_uniq, 16)
p("phi_-(eps_uniq) [rad]", phi_minus(eps_uniq), 12)
p("s_-(eps_uniq)", SQ2 * phi_minus(eps_uniq), 12)
p("H_lb at that radius", H_lb(phi_minus(eps_uniq)), 12)
p("zero of H_lb [rad]", mp.findroot(H_lb, 0.38), 12)
p("zero of H_lb [deg]", deg(mp.findroot(H_lb, 0.38)), 12)
p("provable convexity radius s_cvx = sqrt2 * zero", SQ2 * mp.findroot(H_lb, 0.38), 12)
p("coordinate-plane convexity radius pi/(4 sqrt2)", PI / (4 * SQ2), 12)
p("coordinate-plane Hessian zero pi/8 [deg]", deg(PI / 8), 12)
for e in [mp.mpf("0.0125"), mp.mpf("0.3"), mp.mpf("0.45"), mp.mpf("0.47"), mp.mpf("0.475")]:
    pm = phi_minus(e)
    print(f"  eps={mp.nstr(e, 5)}: phi_-={mp.nstr(pm, 8)}, H_lb(phi_-)={mp.nstr(H_lb(pm), 8)}, eps/2={mp.nstr(e / 2, 6)}, "
          f"strong-convexity modulus H_lb-eps/2 = {mp.nstr(H_lb(pm) - e / 2, 6)}")

print("\n=== 4. unloaded contraction (Corollary 1.11) ===")
for s0 in [mp.mpf("0.968339"), s_opt, mp.mpf("0.5")]:
    f0 = s0 / SQ2
    print(f"  s0={mp.nstr(s0, 8)}: kappa(phi0)=k(phi0)/phi0 = {mp.nstr(k(f0) / f0, 10)}")
# time (in units of 1/(eta mu)) to contract from s0 to s1 under ds/dt <= -g(s/sqrt2)
for s0, s1 in [(mp.mpf("0.968339"), mp.sqrt(mp.mpf("0.413") / 2)), (s_opt, mp.mpf("0.1")),
               (mp.mpf("0.968339"), mp.mpf("1e-3"))]:
    T = mp.quad(lambda s: 1 / g(s / SQ2), [s1, s0])
    print(f"  T(s0={mp.nstr(s0, 8)} -> s1={mp.nstr(s1, 8)}) = {mp.nstr(T, 10)} / (eta mu)")
print("  write-regenerate (Corollary 1.12): minimal regeneration time T_eps(r* + delta -> r*) under ds/dt <= -(Gam(s)-eps)/sqrt2")
for eps, delta, rstar in [(0, mp.mpf("0.5"), mp.mpf("0.05")), (0, mp.mpf("0.9"), mp.mpf("0.05")),
                          (mp.mpf("0.0125"), mp.mpf("0.5"), mp.mpf("0.05")), (mp.mpf("0.3"), mp.mpf("0.3"), mp.mpf("0.3"))]:
    T = mp.quad(lambda s: SQ2 / (Gam(s) - eps), [rstar, rstar + delta])
    print(f"    eps={mp.nstr(eps, 4)}, write error delta={mp.nstr(delta, 4)} (single-plane angle {mp.nstr(deg(delta / SQ2), 6)} deg),"
          f" residual r*={mp.nstr(rstar, 4)}: T = {mp.nstr(T, 8)} / (eta mu)")

print("\n=== 5. Delta4 thresholds (Theorem 1.15, Corollary 1.19) ===")


def s_fwd(D):  # Delta4 <= D < 1  ==>  d_F <= asin(sqrt D)/sqrt2
    return mp.asin(mp.sqrt(D)) / SQ2


def th_fwd(D):  # ==> max rotation angle <= phi <= asin(sqrt D)/2
    return mp.asin(mp.sqrt(D)) / 2


for D in [mp.mpf("0.960"), mp.mpf("0.413")]:
    p(f"Delta4 <= {D}: d_F bound asin(sqrt D)/sqrt2", s_fwd(D), 16)
    p(f"Delta4 <= {D}: phi bound [deg]", deg(th_fwd(D)), 16)
p("sin^2(2 phi_crit) = largest Delta4 threshold certifying d_F < s_crit", mp.sin(2 * phi_crit) ** 2, 16)
p("margin s_crit - d_F(0.960)", s_crit - s_fwd(mp.mpf("0.96")), 10)
p("sin^2(40 deg)", mp.sin(PI * 40 / 180) ** 2, 16)
p("max eps_4 with 0.413+eps_4 certifying theta_max < 20 deg", mp.sin(PI * 40 / 180) ** 2 - mp.mpf("0.413"), 10)
p("sqrt2 * 20 deg", SQ2 * PI / 9, 16)
D_outline = mp.sin(SQ2 * mp.mpf("0.493649")) ** 2
p("Delta4 level reproducing outline d_F = 0.493649", D_outline, 12)
p("  => implied eps_4 = that - 0.413", D_outline - mp.mpf("0.413"), 6)
p("s_exit,conv with eps_4 = 0: sqrt(0.413/2)", mp.sqrt(mp.mpf("0.413") / 2), 16)
p("eps_4 implied by outline s_exit = 0.454379", mp.mpf("0.413") - 2 * mp.mpf("0.454379") ** 2, 6)
p("reverse bound: d_F <= s_exit => Delta4 <= 2 s_exit^2", 2 * mp.mpf("0.454379") ** 2, 10)
print("  rounding interval of eps_4 implied by s_exit = 0.454379 +- 5e-7:",
      mp.nstr(mp.mpf("0.413") - 2 * mp.mpf("0.4543795") ** 2, 5), "..", mp.nstr(mp.mpf("0.413") - 2 * mp.mpf("0.4543785") ** 2, 5))
print("  rounding interval of eps_4 implied by d_F = 0.493649 +- 5e-7:",
      mp.nstr(mp.sin(SQ2 * mp.mpf("0.4936485")) ** 2 - mp.mpf("0.413"), 5), "..",
      mp.nstr(mp.sin(SQ2 * mp.mpf("0.4936495")) ** 2 - mp.mpf("0.413"), 5))
D_IF1 = mp.sin(SQ2 * mp.mpf("0.4936")) ** 2
p("largest eps_4 keeping the IF1 claim d_F < 0.4936 (sin^2(sqrt2*0.4936) - 0.413)", D_IF1 - mp.mpf("0.413"), 6)
# Transport constant eps_4(d, delta) = sqrt d (M^3+M^2+M+1) eta, two readings (Lemma 1.18):
#   sharp (recommended): eta = 1 - sqrt(1 - delta) = sup ||X - Q||_F over ||X^T X - I||_F <= delta, M = sqrt(1 + delta) >= ||X||_2
#   loose (draft):       eta = delta (drops the factor 1/(1 + sigma_min) ~ 1/2), M = 1
DINV = mp.mpf("1e-5")
for name, eta, MM in [("sharp eta = 1-sqrt(1-delta), M = sqrt(1+delta)  [recommended]", 1 - mp.sqrt(1 - DINV), mp.sqrt(1 + DINV)),
                      ("loose eta = delta, M = 1                      [factor-2 loose]", DINV, mp.mpf(1))]:
    print(f"  eps_4 at delta_inv = 1e-5, reading: {name}")
    for dd in [4, 6, 8, 16]:
        e4 = mp.sqrt(dd) * (MM ** 3 + MM ** 2 + MM + 1) * eta
        print(f"    d={dd:2d}: eps_4 = {mp.nstr(e4, 6)}; s_exit,conv = sqrt((0.413-eps_4)/2) = {mp.nstr(mp.sqrt((mp.mpf('0.413') - e4) / 2), 8)};"
              f" exit certificate d_F <= {mp.nstr(s_fwd(mp.mpf('0.413') + e4), 8)}, theta_max <= {mp.nstr(deg(mp.asin(mp.sqrt(mp.mpf('0.413') + e4)) / 2), 8)} deg;"
              f" IF1 d_F < 0.4936: {s_fwd(mp.mpf('0.413') + e4) < mp.mpf('0.4936')}")
e4s16 = mp.sqrt(16) * ((1 + DINV) ** 1.5 + (1 + DINV) + mp.sqrt(1 + DINV) + 1) * (1 - mp.sqrt(1 - DINV))
T16 = mp.quad(lambda s: SQ2 / Gam(s), [mp.sqrt((mp.mpf("0.413") - e4s16) / 2), s_fwd(mp.mpf("0.96"))])
p("T(0.968339183 -> s_exit,conv(d=16, sharp)) * eta mu", T16, 10)
print("  equal-angle coordinate m-plane rotations (outline 10.2 item 4): Delta4 = m sin^2(2 psi) <= 0.96")
for m in [1, 2, 3, 4, 8]:
    psi = mp.asin(mp.sqrt(mp.mpf("0.96") / m)) / 2 if mp.mpf("0.96") / m <= 1 else PI / 4
    print(f"    m={m}: max psi = {mp.nstr(deg(psi), 8)} deg, d_F = sqrt(2m) psi = {mp.nstr(SQ2 * mp.sqrt(m) * psi, 8)}")
print("  equal-angle coordinate m-plane rotations: exit gate Delta4 <= 0.413")
for m in [1, 2, 3, 4]:
    psi = mp.asin(mp.sqrt(mp.mpf("0.413") / m)) / 2
    print(f"    m={m}: max psi = {mp.nstr(deg(psi), 8)} deg, d_F = {mp.nstr(SQ2 * mp.sqrt(m) * psi, 8)}")
print("  spoof examples (outline 4.2 item 3):")
for d in [6, 8, 16]:
    D = d - mp.mpf(8) / 7 * (d - 1)
    print(f"    d={d}: Delta4((8/7)^(1/4) diag(R45, I)) = {mp.nstr(D, 10)}  (= (8-d)/7);"
          f" singular values (8/7)^(1/4) = {mp.nstr(mp.mpf(8) / 7, 10)}^(1/4) = {mp.nstr((mp.mpf(8) / 7) ** 0.25, 10)}")
print("    note: for d >= 9 the scaled matrix has Delta4 < 0 (still <= 0.96): the Delta4 test alone cannot reject it.")

print("\n=== 6. v1.1 coordinate-plane facts reused ===")
p("coordinate-plane capacity max = 1/2 at phi = pi/8, s =", PI / (4 * SQ2), 16)
p("eps_perp = 2 sqrt6/9", 2 * mp.sqrt(6) / 9, 16)
p("v2.0 IF5 calibrated eps = 0.0125: s_-(eps)",
  mp.findroot(lambda s: Gam(s) - mp.mpf("0.0125"), (mp.mpf("1e-8"), s_opt), solver="bisect"), 10)
