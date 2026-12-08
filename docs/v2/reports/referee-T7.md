> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report, chapter 7 (task T7): structural well-typedness and discrete-time dynamics

Scope: review ids B09, E25, A02 (the "single variational equation" item); v2.0 sections 1, 2.1, 2.2, 3.1 item 3, 3.2, 6 (6A, 6B), 9 IF6.
Files: draft `chapter_draft.md` (theorist), partial final of an interrupted referee run `chapter_final_prev.md`,
final `chapter_final.md` (this run). All files are in the T7 scratch directory (`../scripts/T7/`).

This report is written incrementally. Severity scale: fatal / major / minor / cosmetic.
Findings marked "[prev run, confirmed]" were found and fixed by the interrupted referee run and re-verified here;
findings marked "[this run]" are new.

## A. Findings

### A.1 Section 7.1 (B09: MH-FatRG typing, zero frustration, counts, bisection)

1. **[this run] minor - MILP certificate of the exact bisection width used an invalid symmetry reduction.**
   Location: section 7.1, proposition on bisection width (MILP numbers); script `t7_ref_mhfatrg.py` (R5).
   Issue: the MILP fixed the apex on side x=0 ("symmetry breaking") while imposing |side 1| = floor(V/2).
   V_Omega = (4N-1)/3 is odd, so the two sides have different sizes and fixing the apex on one side is not a
   symmetry reduction; the case "apex on the smaller side" was never solved, so the reported optima were only
   upper bounds for the balanced optimum.
   Fix: `milp_bisection(..., apex_side)` now solves both placements; R5 prints both and their minimum.
   Rerun (28 s): T-A L=4/8/16: (a) 16/40/96, (b) 19/43/99, min 16/40/96; T2 (dims 8, K0=(1,2,2)) L=4/8:
   (a) 544/1248, (b) 664/1368, min 544/1248. The reported values are therefore confirmed as exact optima
   (HiGHS status 0, mip_rel_gap 0). Chapter text updated to say both placements were solved.

2. **[prev run, confirmed] major - Higgs-rule frustration was asserted for v2.0 although v2.0 is underdetermined.**
   Location: draft Cor. (b) and section 7.6 ("字面希格斯规则会造成挫败").
   Issue: v2.0 section 3.1 item 1 only says "wavelet slot lambda^(1) = 0" for a vertex field and never says how a
   vertex field is assembled from heads at z >= 1. The draft tested only the per-head literal reading (R1) and the
   chain rule (R2) and concluded that v2.0 is frustrated. The slot-block reading (R3) and the sector-vertex reading
   (R4) are equally literal and are frustration-free (R3 numerics: <= 7.9e-30).
   Fix (applied by the interrupted run, verified here): readings R1-R4 in Def. 7.3; Thm 7.5 covers R2/R3/R4;
   Cor. 7.6(b) states that frustration depends on the reading; Def. 7.7 (D1) asks the authors to choose.
3. **[prev run, confirmed] minor - zero-frustration proof used "flat => pure gauge" without proving simple connectivity.**
   Location: draft Thm 7.1 (Z5). Fix: Lemma 7.4 (head complex with plaquettes, intra-block triangles and cross-block
   trapezoids is simply connected on each component under open boundary). Re-derived here: the van Kampen /
   trapezoid-existence argument is correct (2x+2 <= 2X_z-2 < X_{z-1}); R4 Betti numbers b1 = 0 for T1/T2, comp/mem,
   4x4, 8x8, 6x6 (T1 mem b0 = 3/10/10: orphan components, each simply connected).
4. **[prev run, confirmed] minor - "incomplete blocks" break the flat modes; only single-child blocks do.**
   Location: Cor. 7.6(a). Two-child blocks are always balanced (children adjacent in a row or a column).
   Verified: R1 census (257^2: 8 single-child parents, all unbalanced; 510 two-child and 21846 four-child, all
   balanced; 1024x1: 1023 two-child, balanced). Null dimension of the linearised strain operator (T2, d=2, d0=6):
   6 for 6x4 and 12x8 (no single-child block), 2 = d_mem for 6x6 and 10x6 with +-1 signs, 6 with zero-mean signs.
5. **[prev run, confirmed] minor - wrong constant in the bisection lower-bound proof.**
   Location: Prop. 7.9 proof. Draft: mu_0 >= 1/3. Correct: a_0 in [1/3 - 1/(3N), 2/3 - 2/(3N)], so
   mu_0 >= 1/3 - 1/(3N) >= 1/4 for N >= 4. Re-derived here, together with the isoperimetric lemma (boundary >= m/k
   for m <= k^2/2 in a k x k grid), the vertical-cut estimate 2N 2^{-z} d0 |a_z - a_{z+1}|, and
   L^{3/2}/4 >= (floor(p/2)+1) L/8. The conclusion Theta(L d0 log L) survives.
6. **[this run] minor - T1 value of the (R1) Higgs energy included orphan heads that are not frustrated.**
   Location: section 7.1 numerics ("(R1) 下 T1 为 7.0000、T2/T3 为 3.5000"; draft "字面规则下 T1 为 3.5000").
   Issue: R3 counts only mem and comp (lambda_sig = 0). T2/T3: 3.5 = 14 x 1/4 from the 14 non-chain comp scaling
   heads (z=2: 4x2, z=3: 1x2x3). T1 adds 3.5 from mem scaling heads in orphan components, which flat_config sets to
   0. In this 8x8 example the orphan components carry no vertical constraint (the z=3 orphans are isolated points,
   the scaling child of a z=2 orphan follows it), so they can sit at a vacuum flat value with zero strain; the extra
   3.5 is not frustration. Fix: numerics paragraph rewritten (T1's genuine R1 frustration equals T2's in this example).
7. **[this run] minor - "each frustrated head contributes lambda_a/4" holds only for alpha_a = 0, and the frustration
   argument compared one configuration instead of the infimum.**
   Location: Cor. 7.6(b). The excess of V(0) over min V is (lambda - alpha)^2/(4 lambda) for 0 <= alpha < lambda
   (s* = 1 - alpha/lambda). Fix: (b) now proves that all terms cannot be at their minima simultaneously (zero strain
   and zero YM with base heads at r* > 0 force every head with a 1 in its slot string to 0) and concludes, by
   coercivity, that min E > sum of termwise minima.
8. **[this run] minor - "only O(.) scaling survives" on non-dyadic or strip bases is false for strips.**
   Location: modification suggestion after Prop. 7.8. On an X x 1 strip with ceiling coarsening every level carries
   about X K d state, so the state is Theta(N d0 log N): 1024 x 1 has state ratio 11 = log2 X + 1 and storage ratio
   29.0 (t7_mhfatrg.py D). Fix: the replacement text now separates near-square non-dyadic bases (O(.) holds) from strips.
9. **[this run] cosmetic - label of the counting proposition.**
   Location: Prop. 7.8. v2.0 writes V_Omega = sum_z N/4^z, which presupposes a dyadic square base; under that
   hypothesis all three v2.0 bounds hold (items 1-3). Label changed from 【v2.0 原陈述有误，已更正】 to 【已证明】 with a
   sentence saying the hypothesis must be stated (item 4: false on non-dyadic bases).
10. **[prev run, confirmed] minor - additions in 7.1:** the counting convention T-A (to compare with v2.0's
    "<2x", "<4x"), the author-data list Def. 7.7 (D1-D6), the T2/T3 bisection lower bound, the single-slot mid-plane
    cut (p+1) L d0 (still > p L d0, so v1.1 Thm 5.9(iii) "Cut = L d0 log2 L, no cross-scale edges" is false either way).
    All closed forms re-derived here: T-A storage (8L^2-8L-2pL)/(2L(L-1)) = 4 - p/(L-1); T2 state
    [D(2-2^-p) + D_m(5/3 - (2/3)4^-p)]/d0; T2 mem storage D_2m(16/3 L^2 - 4L - 4/3) (horizontal 8/3 L^2 - 4L + 4/3,
    vertical 8/3 L^2 - 8/3); T2 cut (p+2) L D + (2L+2) D_m; non-dyadic bound V <= 4N/3 + 2(X+Y) + p + 1.
    Rerun of t7_mhfatrg.py (11 s): output identical to the stored one.

### A.2 Section 7.2 (v2.0 section 3.2: dissipation, no periodic orbits, no Hopf, J != 0)

11. **[this run] minor - sources of a persistent limit cycle listed incompletely.**
    Location: Prop. 7.14 (last sentence) and Prop. 7.25(c). The text said the v2.0 section 8 "持续 FDM 极限环" must
    come from J(t) (b) or state feedback (c). A hybrid system can also have periodic orbits created by discrete
    events (WRITE jumps, (d)). Fix: "必须来自 H5 之外的机制，即 (b)、(c) 或 (d)" in both places.
12. **[prev run, confirmed] minor - LaSalle argument and precompactness conditions made explicit** (Cor. 7.12(c)),
    including that E is not coercive in q (bounded KL prior) so the gate force must be restoring; and the remark that
    convergence to a single point needs a Lojasiewicz argument that is not claimed.
13. **[prev run, confirmed] minor - "no Hopf" extended to saddles and the Lyapunov equation stated with the correct
    eta_U/2 factor.** Re-derived here: d/dt (1/2 dx^T S dx) = -dv^T Gamma dv - eta_q |S_q dx|^2 - (eta_U/2)|S_xi dx|^2
    gives A^T S + S A = -2 C^T C as quadratic forms; A w = i omega w with omega != 0 forces C w = 0 and then w = 0 row
    by row, with no sign condition on S. Hautus remark for Gamma >= 0 is correct.
14. **[prev run, confirmed] minor - numerical artefact in the stored dissipation output explained.** t7_dissipation.py
    D3 reports 53 zero eigenvalues at s = 100 (threshold 1e-6 |lambda|max); the quotient computation in
    t7_ref_dynamics.py R6 shows exactly 51 (cut 8.3e-11 / 7.5e-2), Re < 0 for all s in {0,...,1000}
    (max Re down to -1.4752e-8 at s = 1000), Lyapunov-quotient discrepancy <= 3.8e-13 at the minimum; saddle: 6
    unstable eigenvalues for every s, min |Re| 7.4375e-9 at s = 1000 with discrepancy 7.0e-10 (barely resolved;
    the chapter says so). Slope of log(-max Re) vs log s = 2.000; 2-DOF closed form -0.971024 / -0.999700 /
    -0.999997. The s^-2 law is labelled as not proven in general.
15. **[prev run, confirmed] minor - J != 0: explicit Hopf crossing (J = kappa xdot, dRe/dkappa = 1/(2M)) and
    van der Pol / Lienard example added; dissipation inequality L(t) <= L(0) + (1/4) int J^T Gamma^-1 J.** All
    re-derived (completing the square; Lienard hypotheses: f even, F with a single positive zero and increasing beyond,
    g odd with x g > 0). Numerics D4 re-run: constant J: L_J decreases every step (max change -2.29e-4) while L rises
    in 2188/6000 steps; feedback on one comp / mem site: k_c = 1.119116 / 0.992892, crossing at +-4.3685 i / +-2.0458 i;
    feedback on all components: degenerate crossing at k = min Gamma = 0.2 (k_c = 0.200005).
    Rerun of t7_toy.py (identical) and t7_dissipation.py (94 s, identical up to timing).

### A.3 Section 7.3 (E25: discrete-time update maps)

16. **[prev run, confirmed] major - false order claim for the symmetric composition.**
    Location: draft Thm 7.10(iv) ("对称复合 C_{h/2} M_h C_{h/2} 为二阶") and draft Prop. 7.12(a) (v1.1 Strang scheme
    "是二阶格式"). With an explicit gradient C-step, C_{h/2} o C_{h/2} on a decoupled q-component is two explicit Euler
    half-steps: (1 - eta a h/2)^2 - e^{-eta a h} = -(1/4) eta^2 a^2 h^2 + O(h^3), first order. Fix (verified):
    Prop. 7.18 - M_h symmetric second order; Lie and symmetric compositions first order; C*_{h/2} M_h C_{h/2}
    (C* = implicit step = adjoint of C) symmetric, hence second order (Hairer-Lubich-Wanner GNI II.3). The adjoint
    formula for C* was re-derived here (Phi*_tau = Phi_{-tau}^{-1}). R8 rerun: observed orders Lie 1.25, 1.08, 1.02,
    1.01, 1.00; Sym 1.96, 1.88, 1.67, 1.35, 1.13; Sym* 1.99, 2.00, 2.00, 2.00, 2.00; M only 2.00.
    For v1.1 Thm 6.8's Strang scheme the mechanical part O R B D B R O is second order and the C sub-step is undefined
    in v1.1 (outline silent); with an explicit C it is first order in (q, U).
17. **[this run] minor - the reference implementation of DG-Lie did not implement the map of Def. 7.15.**
    Location: t7_integrators.m_step_dg; chapter text after Thm 7.17 and R9 numerics. At recursion depth 6 the code
    raised RuntimeError instead of returning the identity M-step required by Def. 7.15, so the implemented map was not
    everywhere defined (R9 reported "fail 1" for 1e-12 noise, h = 4). Fix: m_step_dg now returns the unchanged state at
    depth D_max = 6 and counts it; t7_ref_dynamics.py R9 reports identity fallbacks. Reruns: t7_integrators.py (136 s)
    gives identical numbers (no fallback triggered; raw increase counts also 0); R9: fail 0 everywhere, 4 identity
    fallbacks for 1e-12 noise at h = 4, no increase of L. Chapter text now says the rule is implemented.
18. **[prev run, confirmed] minor - DG-Lie definition lacked a bounded fallback.** The draft's halving recursion was
    unbounded; Def. 7.15 now has D_max with an identity M-step and Thm 7.17(iv) claims well-definedness only with it.
    Also the Armijo step bound needed the eta factors: tau <= 2(1-c)/(l_C max(eta_q, eta_U)). Re-derived:
    f'(0) = -(eta_q |g_q|^2 + eta_U |Omega|^2) and eta_q^2|g_q|^2 + eta_U^2|Omega|^2 <= max(eta) D.
19. **[this run] cosmetic - bound (i) of Thm 7.17 when the M-step is split.** With halving, the dissipated amount is the
    sum over sub-steps of theta h_k vbar_k^T Gamma vbar_k; added.
20. **[prev run, confirmed] minor - hypotheses of the explicit RDKD theorem.** The edge-split closed-form rotation
    preserves K only if M_i = m_i I and U_e is orthogonal, and the Lipschitz constant must hold on a convex set
    containing all drift segments, which needs a step cap h0. Re-derived the proof: Delta K + Delta E <=
    -(h^2/2)(1 - 2 l_M h^2)|g|^2 + l_M h^2 |v_d|^2 and K - K_d >= h nu |v_d|^2.
21. **[this run] minor - the RDKD numerics claimed "h <= h*" but sampled five points.** R10 evaluates
    rho(f h*) only for f in {0.05, 0.25, 0.5, 0.75, 1}. Fix: text says so; new script t7_ref_rdkd_scan.py scans
    (0, h*] on a 64-point grid for 600 fresh instances (double max rho - 1 = +1.1e-12; the 123 instances with a
    positive value re-evaluated at their arg-max with 40 digits: max -2.3e-18) and maximises rho - 1 adversarially
    (Nelder-Mead, n = 1, 2 with gyroscope, 24 starts): at h = h* the best values at 40 digits are -4.9e-16 and
    -1.2e-18, reached only by degenerate parameters with h* sqrt(l_M) -> 0 (2e-8 to 4e-6). No violation. Near-tightness
    above h* is shown by R10 (h_crit/h* min 1.020, median 9.37; 1-DOF 1.195).
22. **[this run] minor - unverifiable side observation removed.** The partial final said that a 1e-16 asymmetry of K
    produces a real +1.8e-13 increase at 50 digits. No current script produces this number (R10 symmetrises K
    exactly). Replaced by a qualitative sentence (monotonicity holds only up to the error by which the force fails to be
    a gradient), which motivates the computed-L guard.
23. **[this run] minor - nu_min = gamma_tilde(p) assumed alpha_gamma + 2 alpha_tau >= 0; l_M = Theta(1) is a heuristic.**
    Location: modification suggestion of 7.3. gamma_tilde(z) = (gamma_0/tau_0^2) e^{-(alpha_gamma + 2 alpha_tau) z},
    so nu_min = min_z gamma_tilde(z) = (gamma_0/tau_0^2) min(1, L^{-(alpha_gamma+2 alpha_tau)/ln 2}). The claim that
    l_M is set by the base layer needs alpha_tau >= 0 and is an order-of-magnitude estimate. Fixed and labelled.
24. **[this run] cosmetic - recommended RDKD text lacked h0, M_i = m_i I and orthogonal U** (and the draft's
    "只在 h <= ... 时单调" read as a necessary condition). Fixed: sufficient condition with all hypotheses.
25. **[prev run, confirmed] minor - Strang/Cayley non-monotonicity made explicit.** Closed form for k = m = 1,
    (x, v) = (0, 1): L' = (1/2)[h^2 e^{-gamma h} + (1 - h^2/2)^2 e^{-2 gamma h}], re-derived by hand
    (0.55476 at h = 1, gamma = 0.1); R10: +5.476e-2, +3.380e-3, +3.959e-6, -1.920e-4; I1c: STR-C/STR-X 10/100
    increases (max +9.2e-6) at h = 0.2 without gyroscope, DG 0.
26. **[prev run, confirmed] minor - T2+NS polar bound.** Draft: projected L "每步至多上升 2 C_E delta" (true but
    suggests accumulation). Now: L_polar(n) <= L_amb(n) + C_E delta <= L_polar(0) + 2 C_E delta for all n, using
    ||U - Q||_F <= ||U^T U - I||_F (|sqrt(1+x) - 1| <= |x| for x >= -1) and T2(A)^T T2(A) - I = A^4/4 >= 0.
    The per-step monotone variant (Armijo threshold lowered by 2 C_E delta) was re-checked.
    Rerun of t7_ref_dynamics.py (53 s): identical to the stored output except R9 (now identity fallbacks) and the R11
    label.

### A.4 Section 7.4 (v2.0 section 6: 6A handoff, 6B Schur complement; IF6)

27. **[this run] minor - cross-term claim did not hold for the ill-conditioned cache.**
    Location: 7.4 numerics ("交叉项 <= 1.3e-16"). t7_handoff.py H1 gives K cross-term/K = -1.4e-6 for the cache
    with cond ~ 1e12 (the same case where M0-orthogonality degrades to 1.1e-5); all other caches <= 1.3e-16 in
    magnitude. Fix: text states both values. Totals stay exact (dphi_tot = dv_tot = 0, dE_tot - W_phys = 0.0).
28. **[prev run, confirmed] minor - Prop. 7.23 (P only in the preconditioner) restricted to exact solves.** The draft
    asserted trajectories differ by solver-tolerance order for inexact solves; that is unproven (it depends on the
    stability of the map). Now stated for exact solves, with numerics (deviation <= 3.3e-12 after 40 steps, PCG
    840-1040 iterations) labelled as support only.
29. **[prev run, confirmed] cosmetic - 6B: both conditions of (d) are necessary.** The draft's statement was already
    correct (M_fc = M_ff P and S = 0); the interrupted run added the counterexample M = A'^T M_ff A' with P' != P
    (S = 0 but M_fc != M_ff P). This matters because v2.0 names 6B after the Schur complement alone. Re-derived all
    implications (a)-(d) and M_eff^-1 = M0^-1 + P M_c^-1 P^T. R11 rerun: |S| = 3.0e-14, |M_fc - M_ff P| = 16.4,
    coordinate work 411; pull-back 1.4e-13. H4: pull-back |S| = 7.67e-15, work 2.84e-14; block-diagonal |S| = 1.50,
    work 110, ||M_eff(P) - M_eff(PQ)|| = 1.335 with equal ranges.
30. **[this run] minor - Formulation B: "conflicts with 6B, declare withdrawn" overclaimed; item numbering ambiguous.**
    Location: modification suggestion of 7.4. v1.1 Thm 4.6's Formulation B item (rendered item 4, proof A.18 "Part 3",
    which (A02) calls "Thm 4.6(3)"; another review uses "Thm 4.6(3)" for the gauge-covariance item) gives coarse levels
    independent masses M_z > 0. Its equilibrium statement (stationary points solve the base equation) is unaffected by
    masses and remains true; what conflicts with 6B is its use as physical dynamics (transients depend on the cache P).
    Fix: reworded ("不再作为物理动力学，只可作为求解器使用") with the numbering disambiguated.
31. **[this run] cosmetic - end-of-proof mark of Thm 7.22 was followed by text on the same line;** moved the remark
    to its own line. Floating-point bound u(2|phi| + |yhat|) re-derived: error = (phi - yhat) d1 + phi d2 + O(u^2).
    Rerun of t7_handoff.py: identical.

### A.5 Section 7.5 (A02: hybrid inventory, wording of v2.0 section 1)

32. **[prev run, confirmed] major - unprovable negative claim.** The draft's wording implied that no single
    variational equation can reproduce the algorithmic layer. That statement has no precise meaning and cannot be
    proved. Replaced by provable separations: Prop. 7.25(c) (no periodic orbits in the J = 0 relaxation, so a
    persistent limit cycle needs a mechanism outside H5) and (d) (WRITE and learning can raise L), and the sentence
    "本文不主张存在统一上述全部功能的单一变分方程".
33. **[this run] minor - example in Prop. 7.25(d) did not show that L rises.** "Any write U -> UR off B+ raises E_disc"
    does not imply Delta L > 0, because the write also changes the strain term. Fix: take a mem horizontal edge with
    phi = 0 at both ends; then the strain term does not depend on U (Psi(0) = 0), beta_mem = mu_U^mem = 0 (v2.0
    section 2.2 table), the write leaves v unchanged, so Delta L = Delta E_disc > 0. Added a numerics line: a single-plane
    45 degree write on U = I gives sum U^4 = d_m - 1, Delta E_disc = mu_disc/4 (matches v2.0 section 2.3).
34. **[this run] cosmetic - context for A02.** Added that v2.0 section 1 item 2 already uses "分层混合场", that the
    withdrawal of v1.1 Thm 5.18 / Table 8 (also raised in A02) is handled in chapter 5, and that the deterministic
    rounding map for M0 (the other half of E25) is in chapter 5.

### A.6 Whole chapter

35. **[this run] major (style rule) - numbering used separate counters per item type** (定义 7.1 and 引理 7.1,
    定义 7.4 and 命题 7.4, ...). Renumbered with one shared counter 7.1-7.25 (定义 7.1-7.3, 引理 7.4, 定理 7.5,
    推论 7.6, 定义 7.7, 命题 7.8-7.9, 定义 7.10, 定理 7.11, 推论 7.12, 定理 7.13, 命题 7.14, 定义 7.15, 引理 7.16,
    定理 7.17, 命题 7.18, 定理 7.19, 命题 7.20, 定义 7.21, 定理 7.22, 命题 7.23, 定理 7.24, 命题 7.25). All 72
    internal references, the "正确性来源" column of the table and the R11 print label of t7_ref_dynamics.py were
    updated; a script check confirms every reference points to an item of the same type and number.
36. **[this run] cosmetic - monotonicity counts use tolerances.** t7_integrators.py counts an increase only above
    1e-12 max(1, |L_n|) (I1c: 1e-13 |L_n|); stated in the text, and the DG rows now also print the raw count (0).
37. **[this run] cosmetic - script hygiene.** Stale section numbers in the docstrings of t7_dissipation.py,
    t7_integrators.py and t7_handoff.py corrected; all script citations normalised to `scripts/T7/<file>.py`.
38. **[this run] cosmetic - orphan components described imprecisely.** Location: Lemma 7.4 proof, case (2), and
    Cor. 7.6(c) with its proof. The partial final said that all vertices of an orphan head form one new component and
    that the energy on an orphan component contains only horizontal terms. Wavelet orphans (mem, sigma = 1) have no horizontal edges, so each of their vertices
    is a separate component. A scaling orphan's component also contains the coarser heads joined to it by effective
    vertical edges, so the energy on it is not purely horizontal. An intermediate wording of this run, "挂在它下面",
    pointed in the wrong direction, because layers are counted upwards; it was corrected.
    Coarser orphans whose src is a mem wavelet head form separate components. Fix: case (2) of the proof now
    distinguishes the two kinds of orphan, and Cor. 7.6(c) and its proof were rewritten. Each orphan component then
    contributes d_mem zero modes. Checked against R4 (T1 mem b0 = 3/10/10: in the 8x8 case, 9 orphan components =
    1 scaling-orphan grid at z = 2 + 4 wavelet-orphan vertices at z = 2 + 4 single-vertex orphans at z = 3) and against
    the null dimensions 10 = 6 + 2 x 2 and 24 = 6 + 2 x 9 (d_mem = 2). One general fact was also checked: every
    non-chain mem scaling head of T1 lies in an orphan component, and each such component can take a vacuum flat
    value with zero strain. So under (R1), T1's genuine frustration equals T2's in general, not only in the 8x8
    example. The chapter keeps the weaker statement about the example.
39. **[this run] cosmetic - scripts wrote `__pycache__` next to themselves.** `python3 -I` does not stop bytecode
    caching. If the scripts are run from their own directory, or from a checkout, sibling imports would write
    `__pycache__` into the cwd or into the repository tree. Fix: every script that imports a sibling now sets
    `sys.dont_write_bytecode = True` before the import. Checked by running t7_handoff.py and t7_ref_rdkd_scan.py
    from an empty cwd: the cwd stays empty, no `__pycache__` appears, and the output matches the earlier rerun.

## B. Status of the results (final chapter)

**Rigorously proved (each proof re-derived in this review):** Lemma 7.4 (simple connectivity of the open-boundary head
complex) and Thm 7.5 (zero frustration under (Z1)-(Z5)). Cor. 7.6(a)-(c): single-child blocks, frustration under
reading (R1) with excess (lambda - alpha)^2/(4 lambda), orphan zero modes. Prop. 7.8: all closed forms on dyadic
square bases, and the failure of V < 4N/3 on non-dyadic bases. Prop. 7.9: the lower bound (floor(p/2)+1) L d0 / 8
and the upper bound (p+2) L d0. Thm 7.11, Cor. 7.12 (LaSalle), Thm 7.13 (no nonzero imaginary-axis eigenvalue at
any equilibrium, so no Hopf bifurcation). Prop. 7.14 (J != 0: tilt, dissipation inequality, feedback Hopf crossing,
Lienard limit cycle, write jumps). Lemma 7.16, Thm 7.17 (DG-Lie is well defined and monotone for every h > 0, given
the bounded fallback). Prop. 7.18 (orders: Lie and symmetric compositions first order, C*_{h/2} M_h C_{h/2} second
order). Thm 7.19 (explicit RDKD bound h* = min(h0, nu_min/l_M, 1/sqrt(2 l_M)), sufficient only). Prop. 7.20
(Strang/Cayley: symmetric and second order in the mechanical part, not monotone; T2+NS gate bound). Thm 7.22
(6A identities, floating-point bound u(2|phi| + |yhat|)). Prop. 7.23 (exact solves only). Thm 7.24 (6B Schur
equivalence (a)-(d), with the counterexample showing both conditions in (d) are needed). Prop. 7.25 (hybrid
structure; L can rise under a write).

**Numerically supported, not proved (stated as such in the chapter):**
- Exact bisection width B = (p+2) L d0. Exact MILP for L <= 16 (T-A) and L <= 8 (T2 example); only a KL upper bound
  at L = 32.
- The s^-2 law for slow modes under strong gyroscopic coupling. It has a closed form for the 2-DOF example and a
  slope of 2.000 in the toy model.
- The decomposition dim ker S = 51 = 47 + 2 + 2.
- Agreement of trajectories under inexact solves across caches (deviation <= 3.3e-12).
- Near-tightness of h* in the worst case (h_crit/h* >= 1.02).
- l_M = Theta(1) when alpha_tau >= 0 (order-of-magnitude estimate).
- No violation of Thm 7.19 found in dense and adversarial scans. This confirms the proof numerically; it does not
  replace it.

**Underdetermined in v2.0 (Def. 7.7 (D1)-(D6); every affected statement names the reading it used):**
- the Higgs reading (R1)-(R4);
- sig typing T2 vs T3, together with the structure group of section 2.2;
- whether E_disc, E_anchor, E_gate and G(U) act on vertical links, and the layer weights;
- the coarsening rule and boundary condition on non-dyadic bases;
- the common vacuum radius along the mem chain;
- the 6A-Reset coefficient map and the meaning of "rotation" in 6B.

Also outline silent: the C sub-step of v1.1 Thm 6.8 (Strang item) and the number format and exponent width needed for
the whole machine (the other half of E25; chapter 5 covers M0 only).

## C. Scripts

All scripts are in the T7 scratch directory and are cited as `scripts/T7/<file>.py`. Each was
rerun in the foreground with `(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)`. Outputs are in
`rerun2/`.

| script | purpose | key output |
| :-- | :-- | :-- |
| t7lib.py | shared helpers (random SO(d), saturating Psi) | imported only |
| t7_mhfatrg.py | head forest, flat-bundle energies, counts, bisection (sections A-E) | p=8: storage 3.968627, state 1.996094, cut/(L d0) = 10; T2 p=8: 1.8643 / 3.4489 / 69664; 1024x1: 11.0 / 29.0; L=4 exhaustive min bisection 16; rerun identical (11 s) |
| t7_ref_mhfatrg.py | referee checks: block census, null dimensions, Higgs readings R1-R4, Betti numbers, exact MILP bisection with both apex placements | MILP T-A L=4/8/16: 16/40/96 (other placement 19/43/99); T2 L=4/8: 544/1248; R1 Higgs T1 7.0 / T2 3.5, R2-R4 <= 7.9e-30; T1 mem b0 = 3/10/10, b1 = 0 |
| t7_toy.py | 416-dim toy model (gauge-Higgs-gyro on a 4x4 torus, gates, strain, ell_4 crystal) | gradient FD rel 3.18e-10; max abs entry of G + G^T = 0; edge-split rotation dK/K 1.1e-16 |
| t7_dissipation.py | dissipation identity, Lyapunov equation, spectra vs gyro scale, J != 0 tests | D1 dL/dt rel err 5.80e-11; D3 zero count 53 (threshold artefact, see R6); D4 k_c = 1.119116 / 0.992892, all-component feedback k_c = 0.200005 |
| t7_integrators.py | DG-Lie reference implementation (identity M-step at depth 6), RDKD, Strang STR-C/STR-X, T2+NS gate | DG increases 0 (raw 0) for h = 0.05/0.25/1/4; gradients per step 13.1/58.7/207.5/779.4; RDKD h* = 0.00283; Strang blows up at h = 0.8; energy-error order 2.00 |
| t7_handoff.py | 6A handoff identities for six cache types; preconditioner-only P; 6B metrics | reconstruction <= 1.9e-16; dE_tot - W_phys = 0.0; cross term -1.4e-6 (ill-conditioned cache), otherwise <= 1.3e-16; 6B pull-back max abs S 7.67e-15 vs block-diagonal 1.50, coordinate work 110 |
| t7_ref_dynamics.py | referee checks: R6 quotient spectra, R8 composition orders, R9 DG-Lie robustness, R10 RDKD/Strang adversarial tests, R11 S = 0-only counterexample | R6: 51 zero modes, Re < 0 for s <= 1000; R8 Sym* order 2.00, Sym -> 1; R9 fail 0, 4 identity fallbacks (1e-12 noise, h = 4), no increase; R10 rho - 1 <= +1.6e-12 (double), -1.6e-17 (50 digits), h_crit/h* min 1.020; R11 max abs S 3.0e-14, work 411 |
| t7_ref_rdkd_scan.py | new: dense 64-point scan of (0, h*] and Nelder-Mead adversarial maximisation of the RDKD growth rate | dense max rho - 1 = +1.1e-12 (double), -2.3e-18 at 40 digits; adversarial -4.9e-16 / -1.2e-18 at 40 digits; runtime 32 s |

## D. Verdict

**major_fixes_applied.** Four findings were major:
- #2: Higgs frustration was asserted although v2.0 is underdetermined on this point.
- #16: a false second-order claim for C_{h/2} M_h C_{h/2} and for v1.1's Strang scheme with an explicit C step.
- #32: an unprovable negative claim about a single variational equation.
- #35: separate numbering counters, which violate the style rule.

The interrupted run fixed #2, #16 and #32; this review confirmed those fixes. Finding #35 and 25 minor or cosmetic
findings were fixed in this run. No fatal problem was found.

After the fixes, every statement labelled 【已证明】 has a complete proof that was re-derived here. Its inequalities
were tested numerically with margins reported (random and adversarial: R10, the dense RDKD scan, I1c, the 6B
counterexamples). Underdetermined points are isolated in Def. 7.7.

## E. Remaining open items

1. Prove the exact bisection width (p+2) L d0 for general L. The constant 1/8 in the proved lower bound is loose.
2. The authors must supply (D1)-(D6) of Def. 7.7.
3. Convergence to a single equilibrium (Lojasiewicz) with gyroscopic terms and the (q, U) gradient flows is open.
   So is the s^-2 slow-mode law in general.
4. Monotonicity of C*_{h/2} M_h C_{h/2} at large steps without the guard is open.
5. Not addressed in this chapter:
   - the cost and hardware mapping of DG-Lie at large h;
   - the number format and exponent width for the whole machine (E25, other half);
   - whether the identity fallback can stall progress in floating point away from equilibria (it only triggered
     about 1e-12 from equilibrium in R9).
