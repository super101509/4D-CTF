> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# VD

## Summary

I checked ten §1–§3 statements of v2.0. Five hold with caveats (VD-1, 5, 6, 7, 9), four are partly wrong (VD-3, 4, 8, 10), and one cannot be settled because the outline does not give the setup (VD-2). No statement is refuted outright.

**Holds with caveats**
- **VD-1, counts:** all exact — V_Ω = (4N−1)/3, max degree 9, state N d0(2−1/L), storage (4−4/L)× base. The exact minimum bisection is L d0(log2 L + v) (MILP-optimal for L ≤ 16), and I proved Θ(L d0 log2 L) in general. v1.1's constant omits the apex term.
- **VD-5, C5 erasure:** the threshold is 0.379886/N_p, i.e. 0.0950 in v1.1's N_p = 4 toy. It is geometry-specific and moot in v2.0, where β^mem = 0.
- **VD-6, anchor and E_disc:** the anchor numbers are correct per plane, but 155.38° requires c_U = 1.1. The E_disc minimum set = B^+ is proved. The Wilson term needs a central or covariant H_base.
- **VD-7, RG cell:** zero frustration is proved under the outline's prescription. It breaks if the saturation radius differs between parent and child, if slot-1 couples per child, or if the Higgs term acts per head.
- **VD-9, routing:** true as an Ω(N^{4/3}) energy/work bound given finite per-link capacity. False as a latency bound. MH-FatRG itself needs Ω(√N/log N) steps.

**Partly wrong**
- **VD-3, sig multipath:** flat pure gauge gives cond 1 (proved). But H_p ≡ I alone is not enough on a torus: a 180° Wilson line makes the channel singular. A known-channel matrix equaliser still gives 99% at cond ≈ 12, so it is not destroyed. The quoted 14.40 / 96.71% is one draw from a broad distribution.
- **VD-4, gauge structure:** I proved the residual group is ∏(B^+)^{heads} for d ≥ 3; d = 2 keeps an extra SO(2). Option B adds no physics. Dissipation also needs Γ ⪰ 0, κ_ji = −κ_ij, an autonomous E and J = 0; 'no Hopf' needs Γ ≻ 0. The invariance list needs isotropic M, Γ, A and a covariant Ω^gyro. The anchor, cell and boundary-coupling terms also break gauge symmetry, which the outline does not mention.
- **VD-8, gyro dynamics:** I proved λ+(G) ≤ λ+(0) for any damping profile, so velocity coupling cannot speed up escape in the Langer regime. Siphoning does speed up real escape, but only when the barrier mode is underdamped (3.2–6.5× in the toy). The +31.9%–3.54× figures are relaxation rates, not escape rates. The scaling laws are consistent only under conditions on α_τ and α_γ that the outline leaves out.
- **VD-10, drift:** Θ(√N σ) is exact only for neutral, unbiased, independent noise; bounded, linear and exponential drift all occur otherwise. The Shannon attribution is loose (文献待核).

**Cannot be settled**
- **VD-2, MGG:** the baseline reproduces exactly. Cond, fill-in and 5-point error fall within the seed spread. The two-grid rate 0.7353 is not reproduced with a converged prolongator (0.52–0.62, or 0.40–0.45 with the unmodified 2D P). The robust argument against MGG is the loss of coarse sparsity.

Everything is in ../scripts/VD/: scripts are *.py, each with its output in the same-name .log. The repository was not modified.

## VD-1 [verified_with_caveats] (sev low) — v2.0 §2.1 节点与度界 / MH-FatRG

**Claim.** V_Ω = Σ_{z=0}^{Z} N/4^z < 4N/3; max neighbourhood degree ≤ 9; MH-FatRG (d_h fixed, K_{z+1} = 2K_z): total cross-level bisection bandwidth Θ(L d0 log2 L); total matter-field state O(N d0) (< 2× base layer); total connection storage O(N d0 d_h) (< 4× base layer).

**Method.** Closed-form counting (proved, D1). Exhaustive graph construction for L = 2..256, open and periodic. Exact minimum bisection by MILP (HiGHS, apex fixed to one side, |S| = floor(V/2)) for L = 4, 8, 16 with vertical capacity factor v ∈ {1, 2} (two slots). Kernighan-Lin and spectral+KL heuristics up to L = 32. Analytic lower-bound proof (grid isoperimetry plus vertical drift, D1). Outputs are in the same-name .log files.

**Evidence.** V_Ω = (4N−1)/3 exactly at every L (87381 vs 4N/3 = 87381.3 at L = 256). Max degree 9 for L ≥ 8 (open and periodic), 7 at L = 4: an interior vertex at 0<z<p has 4 horizontal neighbours, 4 children and 1 parent. State/(N d0) = 2 − 1/L (1.996094 at L = 256). Connection storage with two-slot vertical links, divided by 2N d0 d_h, is 4 − 4/L periodic (3.984375 at L = 256) and 3.953125 open; the horizontal and vertical parts are each 2 − 2/L. Straight dyadic cut = L d0 (log2 L + v) with open boundary. The MILP optimum equals it. Open, v=1: 12, 32, 80. Open, v=2: 16, 40, 96 (L = 4, 8, 16; primal = dual bound). Periodic, v=2: 20, 56, 144. Periodic, v=1: 16, 48, and at L = 16 an incumbent of 128 with dual bound 74 (time limit). KL and spectral+KL never beat the straight cut up to L = 32 (192 open, 320 periodic). Proven lower bound: ≥ L d0 · min(p − log2 p, v p/6). The v1.1 constant L d0 log2 L (24 at L = 8) is below the true optimum (32) because it omits the apex child cut v L d0.

**Corrected.** V_Ω = (4N−1)/3 < 4N/3. Max deg = 9 for L ≥ 8; this counts distinct neighbours, and the two slots of a vertical link share one neighbour. State = N d0 (2 − 1/L) < 2 N d0. Connection storage = (4 − 4/L) × the level-0 horizontal storage 2 N d0 d_h with two-slot vertical links; it is (3 − 3/L)× if only one slot is counted. Minimum bisection = L d0 (log2 L + v) exactly for L ≤ 16, and Θ(L d0 log2 L) in general (lower bound ≥ L d0 min(p − log2 p, v p/6), p = log2 L). Caveats: the apex vertex carries fibre dimension d0 L = d0 √N, so node size is not O(1). The bisection only supports permutation routing in T ≥ L/(2(log2 L + 1)) = Ω(√N/log N) steps.

**Scripts.** ../scripts/VD/vd1_counts.py, ../scripts/VD/vd1_counts_lib.py, ../scripts/VD/vd1b_exact_bisection.py

## VD-2 [underdetermined] (sev medium) — v2.0 §2.1 架构铁律 D.4 (and §1 hard boundary 1, MGG part)

**Claim.** The setup: the shared 8×8 scrambled π-flux SO(4) operator, a re-trained non-strawman prolongator P_0^MGG, and 24 MGG shortcuts. Claimed effects: cond 566.69 → 39.09 (over-smoothing); coarse nonzero blocks 80/256 → 112/256 (+40%); exact two-level rate 0.3971 → 0.7353; forced 5-point truncation error 18.32% (ρ = 0.7377); ignoring the shortcuts in the hardware coarse grid diverges (ρ = 2.629). Hence MGG is 'precisely falsified'.

**Method.** Exact dense computation: eigenvalues, 2-slot block-QR prolongator with n_c = 8, Galerkin coarse operator, A-norm of the two-grid error operator with 2+2 Richardson sweeps at ω = 0.14, as in v1.1 d14_twogrid.py; pf.py was copied verbatim. The shortcut setup is not given in v2.0, so 12 seeds were run under each of these readings. Transport: Haar or pure-gauge. Shift: keep (no re-shift) or reshift (λ_min = μ). Shortcut weight: 0.25, 0.5, 1, 2. Prolongator: converged retrained (8 lowest eigenvectors), the unmodified 2D P, or P from 50 or 200 smoothing sweeps.

**Evidence.** The baseline reproduces exactly: λ_min 0.01, λ_max 5.666854, cond 566.6854 = (4√2+μ)/μ; 80/256 blocks; two-grid A-norm rate 0.3971 (spectral radius 0.3971). Closest reading (Haar shortcuts, weight 1, no re-shift), min/median/max over seeds. Cond 36.2/41.0/51.9 (39.09 inside). Nonzero blocks 100/114/122 (112 inside; +25% to +53%). 5-point error 13.8/17.8/20.0% (18.32% inside). ρ after 5-point truncation 0.536/0.594/0.626 (0.7377 outside). ρ_2G with the converged retrained P 0.521/0.582/0.621 (0.7353 outside, 0.11 above the max). Ignoring shortcuts gives ρ 1.67/2.05/2.34 (diverges, as claimed; 2.629 is above the max). With re-shifting, cond is 798–951 (no collapse) and ρ_2G 0.65–0.74. The unmodified 2D P with exact Galerkin gives ρ_2G 0.40–0.45 (0.4305 median at weight 1), better than the retrained P. Only an under-converged P from 50 smoothing sweeps gives 0.72–0.78 (0.7391 at weight 1), matching 0.7353; 200 sweeps give 0.44–0.66.

**Corrected.** On the 8×8 π-flux SO(4) toy, 24 random shortcuts (Haar transports, unit weight, no re-shift) give: cond ≈ 36–52; coarse Galerkin fill 100–122/256 blocks (+25% to +53%), which destroys the 5-point hardware stencil; 5-point truncation error 14–20%; and divergence when the coarse grid ignores the shortcuts (ρ ≈ 1.7–2.3). Exact two-grid convergence degrades much less than claimed: ρ = 0.52–0.62 with a converged retrained P and 0.40–0.45 with the unmodified 2D P, against 0.3971 for the baseline. 0.7353 is reproduced only with an under-converged prolongator. The condition-number 'collapse' is an artefact of not re-shifting the operator. The setup-independent argument against MGG in comp is the loss of coarse sparsity, not two-grid convergence. 'Destroys 2D extrapolation' is not tested by any stated experiment.

**Scripts.** ../scripts/VD/vd2_mgg.py, ../scripts/VD/vd2b_mgg_variants.py, ../scripts/VD/pf_copy.py

## VD-3 [partially_refuted] (sev medium) — v2.0 §2.2 架构铁律 D.1 (sig waveguide)

**Claim.** On a curved torus (H_p^sig ≠ I), equal-length non-abelian multipaths interfere destructively: on the 4×4 grid cond(H_curv) = 14.40 and σ_min decays by 96.71%, destroying both scalar and matrix equalisers. Mode 1, a pure-gauge flat connection U = g_i g_j^T (H_p ≡ I), gives 100% constructive superposition, cond(H_flat) = 1.0000 and 0.000° distortion. Mode 2, a 4-branch XY tree plus a local causal DFE, keeps 100.0% at α_ISI = 0.85 with arbitrary jitter and 10% noise, while the unequalised control drops to 63.75%.

**Method.** Proofs (D3): path telescoping, covariance of the resolvent, tree ⇒ pure gauge, and a torus Wilson-line counterexample. Computation: all shortest paths on the 4×4 torus from (0,0) to (2,2) (24 paths) and to (1,2) (6 paths), d = 4 and 8, 2000 Haar link draws each. Also uniform-flux and plaquette-flat seam-holonomy connections. Known-channel ZF matrix equaliser with 20 000 signed-basis symbols at 10% (20 dB) noise. DFE toy with ISI 0.85, σ = 0.1 and 200 000 symbols, using real decisions so error propagation is included, for 4 alphabets.

**Evidence.** Pure gauge: max|T_p − g_t g_s^T| ≤ 1.4e-15; σ = n_paths (24, 6, 1); cond 1.000000; distortion ≤ 5e-14°; the resolvent block equals scalar × g_t g_s^T (relative deviation 6e-14). Haar curvature, d = 4, 24 paths: cond at the 5/25/50/75/95th percentiles = 3.59/6.6/11.1/25.3/128.7; σ_min drop 91.1/95.2/97.2/98.8/99.8%; P(cond ∈ [13.4, 15.4]) = 0.046, so 14.40/96.71% is one typical draw. Flat but not pure gauge (all H_p = I to 0.0e+00, 180° Wilson line on the x-cycle): σ = [24, 24, 0, 0], cond 1.6e16; at 90° cond 1.414; at 60° 1.155. Known-channel ZF accuracy by cond: 6.9 → 99.98%; 11.6 → 99.18% (noise gain 3.78×); 24.5 → 87.3%; 65.6 → 55.7%. It is not destroyed near cond 14. Trees: every connection is pure gauge (max deviation 9e-16). DFE toy, no equaliser: 96.76% (BPSK), 51.00% (4-PAM), 83.80% (signed basis B_4), 88.46% (one-hot R^5). With DFE: 100.000/99.734/100.000/100.000%.

**Corrected.** If U_ij = g_i g_j^T (trivial holonomy on every cycle, including the non-contractible torus cycles), every path transport equals g_t g_s^T, so H = n_paths g_t g_s^T, with cond 1 and zero distortion (theorem). H_p ≡ I alone is not sufficient on a torus: a flat connection with a 180° Wilson line makes the 24-path channel singular. Mode 1 must therefore require trivial Wilson lines, or a simply connected domain. For generic curvature, cond(H) is broadly distributed (median about 11, heavy tail). A known-channel matrix ZF equaliser degrades gradually with cond (about 99% correct decisions at cond about 12 and 20 dB) rather than being destroyed; scalar equalisers do fail. Every connection on a tree is pure gauge, so the XY-tree mode removes non-abelian multipath interference by construction, and the DFE only has to handle ISI. Its 100% vs 63.75% figures depend on the unstated alphabet, noise and jitter model.

**Scripts.** ../scripts/VD/vd3_sig_multipath.py, ../scripts/VD/vd3b_flat_vs_puregauge.py

## VD-4 [partially_refuted] (sev medium) — v2.0 §2.3 Option A / Option B (+ §3.2 dissipation)

**Claim.** Option A: kinetic, damping, gyro, covariant elastic, YM (H_p^base = I), gating, isotropic Higgs and internal-mass terms keep continuous local ∏_i G_struct invariance. E_disc^mem breaks mem's continuous local SO(d_m) to the discrete residual gauge group (B_{d_m}^+)^{V_Ω} (single-edge 45° counterexample: S_4: 6 → 5, E_disc = μ_disc/4). Gyroscopic zero work and monotone dissipation depend only on G(U) = −G(U)^T, so all dissipation theorems are unaffected. Option B: frozen Stueckelberg frames F_i (F_i' = g_i F_i) with Ũ_ij = F_i^T U_ij F_j in E_disc restore exact continuous local covariance, at a cost of V_Ω K_m d_m² storage.

**Method.** Proof that the two-sided stabiliser of f(U) = Σ U_ab^4 is B_d^+ × B_d^+ for d ≥ 3 (row Hölder, quartic Taylor coefficient, strict-convexity lemma; D4), with numerical checks of each ingredient. Lie-algebra null space of the continuous stabiliser for d = 2..8. Random searches for discrete stabiliser elements for d = 3..8, plus W(F4) and Hadamard candidates. Explicit check of Option-B invariance. Schur-commutant computation for the on-site gyro term. RK4 integration of a triangle toy (d = 3, non-gauge-invariant E_disc + Wilson + Higgs) testing the dissipation identity in 4 variants. Explicit-breaking checks of E_anchor and E_cell.

**Evidence.** f is invariant under B_d^+ × B_d^+ to 1.3e-15. Continuous stabiliser dimension is 1 for d = 2 (diagonal SO(2), X = Y) and 0 for d = 3, 4, 5, 6, 8. In the discrete search every zero-objective solution was monomial (d = 3: 14/30; d = 4: 9/30; d = 5: 9/30; d = 6: 1/20; d = 8: none found, best non-monomial objective 1.0e-3). The Hadamard/2, W(F4) quaternion and Hadamard/√8 candidates violate f by 1.7–2.2. Proof ingredients: the quartic Taylor remainder divided by t^6 stays bounded (−2.00, −1.19, −0.30, −0.17 for d = 3, 4, 6, 8). The maximum of Q on ||Y||_F² = 2 is 5.0000000000 with a single ±E_ab maximiser for d = 3, 4, 5, 6, 8, 16 (200 ascents each). 45° rotation: f(R45) = d − 1 and E_disc = μ/4 for d = 3, 4, 6, 8, 16. Option B: max deviation 1.2e-15. The commutant of SO(d) in so(d) has dim 1 for d = 2 and 0 for d = 3..8. Dissipation toy results. Skew G: L 15.64 → 2.12, |dL/dt − prediction| ≤ 4.1e-6. Symmetric κ (κ_ji = +κ_ij): L → 160.3 (max dL/dt +109). Indefinite Γ (−1.5): L → 143.0 (identity still exact to 4.6e-4). Time-dependent μ: dL/dt up to +0.58. Anchor with fixed U_b (d = 3): E goes 0.961 → 1.880 under a local gauge transformation, and stays 0.961 only if U_b transforms covariantly. Cell factor ⟨φ, e⟩: −2.165 → −2.008.

**Corrected.** For d_m ≥ 3 the gauge symmetry of E_disc^mem is exactly ∏_i (B_{d_m}^+)^{K_m(z_i)}, one factor per head, with K_m(z) doubling with z (proof in D4). For d_m = 2 a global SO(2) also survives. The 45° example (S_4: d → d−1, E = μ_disc/4) holds for every d. Option B gives formal covariance only. Frozen frames are a field redefinition (U = F_i Ũ F_j^T), physically identical to Option A, and can be gauged away (F_i = I); with head doubling the frame storage would be Σ_i K_m(z_i) d_m², but it is optional. The dissipation identity dL/dt = −Σ v^TΓv − η_q|∇_q E|² − η_U|grad_U E|² does not depend on gauge invariance. It does require G skew (Ω_i skew and κ_ji = −κ_ij), Γ_i ⪰ 0, J = 0, an autonomous E (fixed μ_disc, weights and schedules) and constant SPD M. 'No Hopf' additionally requires complete damping, Γ ≻ 0. The Option-A invariance list holds only if M_i, Γ_i, A_i are scalar on each head block, and Ω_i^gyro is 0 (d ≥ 3), proportional to J (d = 2), or an adjoint-covariant field such as Σ_p c_p skew(H_p(i)). E_anchor^spec (fixed U^base), E_cell^(3) (fixed e_{a,r}) and E_mc also break gauge symmetry explicitly; the outline is silent on this. Elitzur 1975 is about spontaneous breaking, while the breaking here is explicit.

**Scripts.** ../scripts/VD/vd4_gauge.py, ../scripts/VD/vd4b_stabilizer_search.py, ../scripts/VD/vd4c_stabilizer_proof_check.py

## VD-5 [verified_with_caveats] (sev low) — v2.0 §2.2 (motivation for the three-sector split)

**Claim.** Wilson curvature torque erases the 5-cycle memory: β/μ_disc ≥ 0.10 clears C5.

**Method.** Gradient flow and saddle-node continuation on SO(6) for the single-link toy E = (μ/4)(6 − Σ U^4) + N_p β (6 − tr U), started at C5 = ρ((12345)), with the other plaquette links frozen at I as in v1.1. A pentagon toy with 5 mem links (E_disc on each) and one Wilson term on the 5-gon holonomy. Enumeration of plaquettes per edge in the v2.0 quadtree complex (squares, sibling triangles, trapezoids).

**Evidence.** Erasure threshold N_p β/μ = 0.379886; gradient flow and saddle-node agree (at the fold d_F(U*, C5) = 0.969, min Hessian eigenvalue 3e-3). This gives β/μ = 0.094971 for N_p = 4 (the v1.1 cubic edge), so 0.10 exceeds it by 5.3%. Below threshold the bias is already large: ||U − C5||_F = 0.6056 at β/μ = 0.08 (v1.1: 0.606). N_p = 2, 3, 5 give thresholds 0.1899, 0.1266, 0.0760. In the v2.0 complex N_p ranges from 2 to 5: z = 0 horizontal edges mostly have N_p = 3 (420 edges) or N_p = 2 (60 edges), and β/μ = 0.10 does not erase those. All-mem pentagon: the rounded holonomy stays C5 up to β/μ = 1.0, while ||H − C5||_F reaches 2.41 at β/μ = 0.4.

**Corrected.** In the v1.1 single-link toy (4 plaquettes per edge, other links frozen at I), C5 is erased for β/μ_disc ≥ 0.0950. The general threshold is 0.379886/N_p, i.e. 0.076–0.19 for N_p = 5..2 in the v2.0 complex. Substantial bias already occurs below the threshold. When every link of the plaquette carries E_disc, the rounded pointer survives up to β/μ = 1, but the continuous holonomy is strongly bent. In v2.0 this is only a motivation, since β^mem = 0.

**Scripts.** ../scripts/VD/vd5_c5_erasure.py

## VD-6 [verified_with_caveats] (sev low) — v2.0 §3.1 items 4–6 (E_YM base holonomy, E_disc minimum set, E_anchor^spec)

**Claim.** E_anchor^spec = −½ Σ μ_U ln det(c_U I + sym(U^T U^base)) (c_U > 1) has a dimension-independent peak restoring angle of 155.38° for any d_c ≥ 2 and gauge-valley curvature μ_U/(2(c_U+1)). The minimum set of E_disc^mem is exactly B_{d_m}^+. E_YM uses d_c − tr(H_p (H_p^base)^T).

**Method.** Closed-form derivation (D6). Numerical torque and Hessian along geodesics for d = 2, 3, 4, 6, 8 and for multi-plane rotations. Proof of the E_disc minimum set (row Hölder) plus 150 random-start descents per d. The Wilson term evaluated with central vs non-central base holonomy under a change of base point and under a gauge transformation.

**Evidence.** θ* = arccos(−1/c): 155.3800° at c = 1.1, 131.8103° at c = 1.5, 109.4712° at c = 3. The numerical peak is 155.3798–155.3804° for d = 2..8. Peak torque μ/√(c²−1) = 2.18218 at c = 1.1. All Hessian eigenvalues are 0.238095 = μ/(2(c+1)) (Frobenius metric). For a two-plane rotation with weights (0.707, 0.707), the peak along the geodesic is at parameter 219.74°, i.e. 155.38° per plane. E_disc: 150/150 random starts end in B_d^+ (E < 1e-8) for d = 3, 4, 5, 6, 8. Wilson: with H_base = −I, E is the same at both base points and after a gauge transformation (4.058072). With H_base = R(40°), E is 3.718 vs 4.010 at the two base points and 4.066 after the gauge transformation.

**Corrected.** The peak restoring angle is θ* = arccos(−1/c_U), taken per rotation plane and independent of d_c. It equals 155.38° only for c_U = 1.1, a value the outline does not state. Peak torque is μ_U/√(c_U²−1). Valley curvature is μ_U/(2(c_U+1)) in the Frobenius metric on so(d), or μ_U/(c_U+1) per rad². The minimum set of E_disc is B_{d_m}^+ (proved; no other local minima were found). E_YM with H_p^base ≠ ±I depends on the base point and the gauge; it is consistent only with a central H_base (Option A's H_base = I) or a covariantly transforming one. E_anchor with fixed U^base explicitly breaks comp gauge invariance down to the stabiliser of U^base.

**Scripts.** ../scripts/VD/vd6_anchor.py, ../scripts/VD/vd4c_stabilizer_proof_check.py

## VD-7 [verified_with_caveats] (sev medium) — v2.0 §3.1 item 3 (Haar-wavelet RG cell, scheme 5A)

**Claim.** The mixed-scaling collective Haar-wavelet RG cell has zero frustration. Its structure: ε_c = (+1,−1,+1,−1); parent slot-0 has a per-child term with weight w_⊥/4; slot-1 couples to the collective average with weight w_⊥. For mem, applying the same Ψ_{R_{z_c}} (R_{z_c} = 2^{-z_c} R_0) to parent and children preserves zero frustration of the flat mode.

**Method.** Proof (D7). Numerical 3-level pyramid: 4×4 → 2×2 → 1×1 with heads 1 → 2 → 4, d = 3, pure-gauge horizontal and two-slot vertical links. For each of 6 variants: energy of the explicit flat configuration and the L-BFGS minimum over 3 starts.

**Evidence.** Plain: E_flat = 8.9e-30, min 2.2e-14. Ψ_R applied uniformly, as the outline prescribes: E_flat = 2.9e-30, min 1.6e-14. Variants that frustrate: per-child slot-1 form, E_flat = 16.0 and min 12.3; parent using R_{z_P} = R_{z_c}/2, min 0.867; per-head Higgs, 1.000 (the child's zero wavelet heads become parent slot-0 heads); level-dependent Higgs radius (0.8^z), 0.084.

**Corrected.** The flat (pure-gauge, ε-smooth) mode has zero frustration at every depth under four conditions. (i) Links are pure gauge; curvature generically frustrates. (ii) Parent slot-0 and children use the same saturation radius. (iii) Slot-1 couples to the ε-weighted collective average, with λ^(1) = 0. (iv) The Higgs term acts on the vertex (or slot-0) norm with a level-independent radius, not per head, because a child's zero wavelet heads become slot-0 heads of its parent. The outline's prescription satisfies (ii) and (iii); (i) and (iv) are implicit. The dual-parent d_m = 8 residual (9.31e-17 vs 0.2633) and the ℓ∞ maximum principle were not checked here.

**Scripts.** ../scripts/VD/vd7_rgcell.py

## VD-8 [partially_refuted] (sev medium) — v2.0 §3.2 (gyroscopic dynamics) + §2.2 (volume-matched RG scaling)

**Claim.** Skew G(U) does no work, and static equilibria have absolutely no Hopf bifurcation. With γ̃(z) = γ(z)/m(z), fast heads have homogeneous γ̃ and Pe_gyro ≲ 1, while slow heads have layered γ̃(z) with cross-level siphoning acceleration of +31.9%–3.54×. A pure velocity Lorentz force Gv preserves the Gibbs measure but does not accelerate 1D Kramers escape; acceleration requires position-space circulation J_curl∇E or layered-γ̃ siphoning. Scaling: w, β ∝ 4^z, m(z) = 4^z τ0² e^{2α_τ z}, γ(z) = 4^z γ0 e^{−α_γ z}.

**Method.** Proofs (D8): Gibbs invariance; the Langer unstable-eigenvalue theorem λ+(G) ≤ λ+(0) for any n, M ≻ 0, Γ ⪰ 0 and index-1 saddle; imaginary-axis exclusion; the trace cap; sympy algebra of the scaling laws. 20 000 random Langer tests in 2-D and another 20 000 for n = 2..5 with heterogeneous Γ. Langevin MFPT simulations (BAOAB with exact Lorentz rotation, 2000–3000 particles, ΔE/T = 4) in the moderate-friction and energy-diffusion regimes.

**Evidence.** Langer tests: max λ+(G)/λ+(0) = 1.000000 in 2-D and 0.999999999 for n = 2..5 with heterogeneous Γ. MFPT at γ = 1: 171.75 / 180.69 / 288.18 for b = 0 / 1 / 3, rate ratios 0.951 and 0.596 vs Langer's 0.939 and 0.613. Energy-diffusion regime (barrier mode γ_x = 0.02, transverse mode γ_y = 2): MFPT 1029.9 / 320.0 / 159.1 for b = 0 / 0.5 / 1.5, i.e. 3.2× and 6.5× faster escape. The same coupling with γ_x = γ_y = 1 gives 170.6 / 171.7 / 195.0 (slower). Overdamped position circulation gives rate ratio √(1+j²) = 1.118, 1.414, 2.236, 5.099 for j = 0.5, 1, 2, 5. Scaling (sympy): γ̃ = (γ0/τ0²) e^{−(α_γ+2α_τ)z}; ζ = γ0 e^{−(α_γ+α_τ)z}/(2√k0 τ0); ω = √k0 e^{−α_τ z}/τ0; Pe(z) = (κ0/γ0) e^{α_γ z} for κ ∝ 4^z. Homogeneous γ̃ and ζ together hold iff α_τ = α_γ = 0. In v1.1 the +31.9% (0.0723 → 0.0954) and 3.54× figures are spectral abscissae of linear models (deterministic relaxation), not escape rates.

**Corrected.** Skew G (Ω_i skew, κ_ji = −κ_ij) does no work and leaves the Gibbs measure invariant, also when G depends on U. 'No Hopf bifurcation' requires complete damping (Γ ≻ 0). In the Langer (spatial-diffusion) regime, no velocity-space skew coupling can accelerate escape, whatever the damping profile: λ+(G) ≤ λ+(0) (theorem). In 1D the statement is vacuous, since so(1) = 0. Velocity-space 'siphoning' speeds up actual barrier crossing only in the energy-diffusion regime, where an underdamped barrier mode couples to a strongly damped mode (3.2–6.5× in our toy). The gain is capped by the transition-state rate（文献待核）. The +31.9%–3.54× numbers are deterministic relaxation-rate gains of unspecified linear models, capped by min decay ≤ tr(M^{-1}Γ)/(2n); they must not be cited as escape-rate gains. Under the stated scalings: homogeneous γ̃ needs α_γ = −2α_τ; a level-independent damping ratio needs α_γ = −α_τ; both together only if α_τ = α_γ = 0. Pe_gyro(z) stays ≲ 1 across levels only if α_γ ≤ 0 (for κ ∝ 4^z).

**Scripts.** ../scripts/VD/vd8_gyro.py, ../scripts/VD/vd8b_siphon.py

## VD-9 [verified_with_caveats] (sev medium) — v2.0 §1 hard boundary 1 (3D local routing lower bound)

**Claim.** A continuous PDE on a pure 3D nearest-neighbour, constant-degree static graph cannot complete worst-case Rent-p = 1 arbitrary full-permutation routing within O(N log N) using O(1) fibre width. Mixing MGG shortcuts into the comp grid is 'precisely falsified', hence strict topological separation of duties.

**Method.** Bisection-capacity bound (time) and bit-hop bound (energy/work), with Monte-Carlo validation of the mean L1 distance of random permutations on n³ grids. The same bounds for MH-FatRG, using the exact minimum bisection from VD-1 (D9).

**Evidence.** 3D mesh: the bisection is n² = N^{2/3}, so T ≥ N^{1/3}/(2C) and node-time ≥ N^{4/3}/(2C). Its ratio to N log2 N is 0.67, 1.78, 5.33, 17.07, 56.89 at N = 2^12, 2^18, 2^24, 2^30, 2^36 (crossover near 2^15 with C = 1). Bit-hops of a random permutation: mean L1 = (n²−1)/n (MC 7.875, 15.941, 32.022 vs 7.875, 15.938, 31.969 for n = 8, 16, 32), so total hops are Θ(N^{4/3}) (1.049e6 at n = 32, equal to N^{4/3}). MH-FatRG: T ≥ L/(2(log2 L + 1)) = 4.6, 25.6, 157.5, 1024, 6898.5 steps at the same N values, i.e. Ω(√N/log N). The MGG part rests on VD-2, which is underdetermined.

**Corrected.** Assume finite per-link information capacity (O(1) width and finite precision/SNR). Then any bounded-degree graph embedded in 3D with bounded edge length needs Ω(N^{4/3}) bit-hops (energy/work) and Ω(N^{1/3}) time for worst-case, and even random, permutations, so O(N log N) total work is impossible. Read as a latency statement the claim is false: O(N^{1/3}) time is achievable on a 3D mesh（文献待核）. The bound comes from bisection and energy arguments (Thompson-style VLSI bounds（文献待核）), not from any property of PDEs. MH-FatRG itself routes no faster than Ω(√N/log N) steps, so long-range permutation traffic does require the non-local bus Φ_MH. The 'precise falsification' of MGG rests on the underdetermined toy of VD-2.

**Scripts.** ../scripts/VD/vd9_routing.py, ../scripts/VD/vd1b_exact_bisection.py

## VD-10 [partially_refuted] (sev medium) — v2.0 §1 hard boundary 2 (analog–digital separation)

**Claim.** Shannon analog–digital separation law: high-frequency, dynamically evolving continuous semantic payloads necessarily drift as Θ(√N σ). The role of E_disc is to lock discrete structural pointers, not to replace continuous interpolating semantics.

**Method.** Exact second-moment recursion for e_{n+1} = A_n e_n + ξ_n (D10). Monte Carlo with 4000 runs, d = 4, σ = 0.01 and N up to 4000 for neutral isometries, contraction, bias and expansion. Simulations of a discrete bistable attractor and a ring attractor.

**Evidence.** Neutral random rotations: RMS/(σ√(Nd)) = 0.999, 0.999, 0.996, 0.996 for N = 10..4000, so Θ(√N σ) holds exactly here. Contraction 0.9: RMS saturates at 0.0460, matching σ√(d/(1−a²)) = 0.0459. Bias of 0.1σ per step: RMS 4.195 at N = 4000 (ratio 3.3, linear growth). Expansion 1.01: 2.7e16 at N = 4000. Bistable attractor over 2·10⁴ steps: mean sign crossings 7.97 / 0.65 / 0.006 at noise 0.30 / 0.25 / 0.20, with bounded residual error (0.09–0.15). Ring attractor: RMS angle 0.1000, 0.3177, 0.9844 vs σ√N = 0.1, 0.316, 1.0; radial error bounded at 0.0125.

**Corrected.** Θ(√N σ) drift holds exactly for payloads propagated by norm-preserving (neutral) dynamics with independent, unbiased per-step noise, where N is the number of noisy update steps, not the lattice size. Examples are the neutral directions of a continuous attractor, or an analog repeater chain with exact gain restoration. It is not universal. Contracting or attractor dynamics keep the error bounded, and discrete attractors fail only through exponentially rare flips. Systematic bias gives Θ(N) drift, and expanding modes grow exponentially. The analog-vs-regenerative distinction goes back to PCM repeater analysis (Oliver, Pierce & Shannon 1948（文献待核）); calling it a 'Shannon law' is loose. The design conclusion (E_disc locks discrete pointers, continuous semantics live elsewhere) is consistent with this model.

**Scripts.** ../scripts/VD/vd10_drift.py

## Open questions
- VD-2: What exact MGG toy produced 39.09 / 0.7353 / 0.7377 / 2.629? Needed: how shortcut pairs are chosen, the transports and weights, whether μ is re-shifted, and how P_0^MGG is trained (how many sweeps). The '2D extrapolation' experiment is also unspecified.
- VD-3: What DFE experiment gives 100% vs 63.75%? Needed: alphabet, noise definition, jitter model and tree depth. Was the 14.40 / 96.71% instance a Haar-random draw, and was the matrix equaliser given the true channel?
- VD-8: Which models produce +31.9% and 3.54× (masses, stiffnesses, κ(z) scaling)? Do the figures measure relaxation or escape? Is Pe_gyro defined as ||G||/||Γ|| (v1.1 Remark 3.18) or by the Gershgorin variant (6.11)? Do the slow coarse levels actually sit in the energy-diffusion regime?
- VD-4: Is Ω_i^gyro a fixed matrix or a covariant field? Are M_i, Γ_i, A_i^comp and A_i^sig isotropic per head? Does E_disc^mem also act on the two-slot vertical links? Is the explicit breaking by E_anchor, E_cell and E_mc intended?
- VD-1: Does 'bisection bandwidth' count both vertical slots? Do the sig and comp sectors also double their heads with z?
- VD-9: Is O(N log N) a time budget or a total work/energy budget? Is finite precision per link assumed?
- VD-10: Does N mean the number of update steps or the lattice size? What noise model (independent, unbiased) is assumed?
- VD-6: Which c_U is intended? 155.38° holds only for c_U = 1.1.
- VD-5: Which 2-cells of the quadtree complex count as plaquettes (squares only, or also triangles and trapezoids)? This sets N_p and hence the erasure threshold.
- VD-7: Not checked here: the dual-parent d_m = 8 residual (9.31e-17 vs 0.2633) and the ℓ∞ discrete maximum principle.

## Derivations

# VD derivations: v2.0 §1–§3 statements not covered by the theory chapters

Scripts are in `../scripts/VD/`, each with its output in a same-name `.log`. Run with `OMP_NUM_THREADS=1 python3 -I <script>`.

---

## D1 (VD-1) MH-FatRG counts and the exact order of the bisection

**Notation.** $L=2^p$. Level $z\in\{0,\dots,p\}$ is an $l_z\times l_z$ grid with $l_z=L2^{-z}$ and $n_z=l_z^2=N4^{-z}$. There are $K_z=K_02^z$ heads and fibre dimension $d_z=K_zd_h=d_02^z$. A horizontal edge at level $z$ has capacity $d_z$; a child→parent edge has capacity $v\,d_z$, with $v=2$ for the two slots of v1.1 Thm 3.7 or $v=1$ if one slot is counted.

**Counts.**
- $V_\Omega=\sum_{z=0}^{p}N4^{-z}=\frac{4N-1}{3}<\frac43N$.
- A vertex with $0<z<p$ has 4 horizontal neighbours, 4 children and 1 parent, so degree 9. Level 0 has degree 5 and the apex 4. Hence $\max\deg=9$ for $p\ge3$.
- State: $\sum_z n_zd_z=Nd_0\sum_{z=0}^{p}2^{-z}=Nd_0(2-1/L)$.
- Storage (periodic): horizontal $\sum_{z<p}2n_zK_zd_h^2=2Nd_0d_h(2-2/L)$; vertical, two slots of $K_z$ heads each, $\sum_{z<p}2n_zK_zd_h^2=2Nd_0d_h(2-2/L)$.
- Total storage is $(4-4/L)\cdot 2Nd_0d_h$, i.e. less than $4\times$ the level-0 horizontal storage (less than $3\times$ with one slot).

**Upper bound.** The straight dyadic cut severs, at each level $z<p$, $l_z$ horizontal edges of capacity $d_z$, contributing $l_zd_z=Ld_0$. It also severs the two apex→child edges on the far side, contributing $2vd_{p-1}=vLd_0$. So $\mathrm{cut}=Ld_0(\log_2L+v)$ (open boundary). HiGHS MILP proves this optimal for $L=4,8,16$.

**Lemma (grid isoperimetry).** In an $l\times l$ grid, if $\min(|S|,l^2-|S|)\ge l^2/4$ then $e(S,S^c)\ge l$.

*Proof.*
1. If every row (or every column) meets both $S$ and $S^c$, each such line contains a cut edge, giving at least $l$.
2. Otherwise there is a pure row and a pure column. They intersect, so they are pure of the same type, say $S$. Then no line is pure $S^c$.
3. Let $r$ and $c$ be the numbers of pure-$S$ rows and columns. $S^c$ lies in the mixed $(l-r)\times(l-c)$ sub-array, so $l^2/4\le(l-r)(l-c)\le(\frac{2l-r-c}{2})^2$.
4. Hence there are at least $(l-r)+(l-c)\ge l$ mixed lines, each with a cut edge. ∎

**Lower bound.**
1. Take a balanced $S$ and let $s_z=|S\cap\text{level }z|/n_z$. Levels $\ge1$ contain $V-N<N/3$ vertices, so $s_0\in[\frac13,\frac23+\frac1N]$.
2. Between levels $z$ and $z+1$, at each parent $P$ at least $|4\cdot\mathbb 1_{P\in S}-\#\{c\in S\}|$ child edges are cut. The vertical cut capacity is therefore $\ge vd_z|4n_{z+1}s_{z+1}-n_zs_z|=vLd_0\,l_z\,|s_{z+1}-s_z|$.
3. Let $a\le p$ be the lowest level with $s_a\notin[\frac14,\frac34]$; this exists because the apex is pure.
4. Levels $0,\dots,a-1$ each give a horizontal cut of at least $Ld_0$ by the Lemma.
5. The drift $\sum_{z<a}|s_{z+1}-s_z|\ge\frac1{12}$ happens across boundaries with $l_z\ge 2^{p-a+1}$.

Combining these:
$$\mathrm{bis}\ \ge\ Ld_0\min_{1\le a\le p}\Big(a+\tfrac{v}{12}2^{p-a+1}\Big)\ \ge\ Ld_0\min\Big(p-\log_2p,\ \tfrac{vp}{6}\Big)\quad\Rightarrow\quad \mathrm{bis}=\Theta(Ld_0\log_2L).$$

Moving $Nd_0/2$ scalar channels across the bisection therefore needs $T\ge \frac{L}{2(\log_2L+1)}=\Omega(\sqrt N/\log N)$ steps. v1.1's constant $Ld_0\log_2L$ omits the apex term $vLd_0$.

---

## D2 (VD-2) MGG toy conventions

**Baseline.** $A=K_0+(\mu-\lambda_1(K_0))I$, and the spectral width of the scrambled π-flux operator is $4\sqrt2$, so $\mathrm{cond}=(4\sqrt2+\mu)/\mu=566.6854$.

**Two-grid operator.** $E=S^2(I-P(P^TAP)^{-1}P^TA)S^2$ with $S=I-\omega A$ and $\omega=0.14$; the rate is $\|A^{1/2}EA^{-1/2}\|_2$.

**Effect of shortcuts.** Adding a shortcut Laplacian $K_{sc}\succeq0$ without re-shifting raises $\lambda_{\min}$ from 0.01 to about 0.17–0.23, and cond falls to about 36–52. Re-shifting to $\lambda_{\min}=\mu$ gives cond of about 800–950. The "collapse" therefore comes from the shift convention.

**Sparsity.** Galerkin fill-in is intrinsic: $P^TK_{sc}P$ couples the coarse blocks of the two shortcut endpoints for any block-local $P$. This is the robust part of D.4.

---

## D3 (VD-3) Multipath channels

**Pure gauge.** For $U_{ij}=g_ig_j^T$, a path transport telescopes: $T_p=U_{t,k_{m-1}}\cdots U_{k_1,s}=g_tg_s^T$. Hence $H=\sum_pT_p=n\,g_tg_s^T$, with all singular values equal to $n$, cond 1, and zero angular distortion.

**Covariant Laplacian.** $L_U=\mathcal G L_0\mathcal G^T$ with $\mathcal G=\mathrm{blockdiag}(g_i)$. Therefore $[(L_U+\mu)^{-1}]_{ts}=[(L_0+\mu)^{-1}]_{ts}\,g_tg_s^T$.

**Trees.** Set $g_{\rm root}=I$ and $g_c:=U_{c,\pi(c)}g_{\pi(c)}$. Then $U_{c\pi(c)}=g_cg_{\pi(c)}^T$, so every connection on a tree is pure gauge.

**Torus counterexample.** Put $U=R$ on the $x$-links crossing the seam $x=L-1\to0$ and $I$ elsewhere.
- Every plaquette has $H_p=I$: a plaquette either contains no seam link, or two traversed in opposite directions, giving $RR^T=I$.
- The Wilson line around the $x$-cycle is $R$.
- From $(0,0)$ to $(2,2)$ on the $4\times4$ torus, 12 of the 24 shortest paths cross the seam. So, up to frame, $H=12(I+R)$.
- In the rotated plane the singular values are $24|\cos(\theta/2)|$: singular at $\theta=180^\circ$, $16.97$ at $90^\circ$, $20.78$ at $60^\circ$.
- Constructive superposition therefore needs trivial holonomy on every cycle (pure gauge), not just $H_p\equiv I$.

**ZF equaliser.** With known $H$, $\hat x=H^{-1}y$ amplifies noise by at most $\|H^{-1}\|_2$ (rms gain 3.78× at cond 11.6). This degrades gradually with cond rather than failing outright.

---

## D4 (VD-4) Gauge structure

**Theorem.** Let $f(U)=\sum_{ab}U_{ab}^4$. For $d\ge3$,
$$\{(g,h)\in SO(d)^2: f(gUh^T)=f(U)\ \forall U\in SO(d)\}=B_d^+\times B_d^+.$$
For $d=2$ the set is $\{(R_\alpha,R_\beta):\alpha-\beta\in\frac\pi2\mathbb Z\}$, which contains the diagonal $SO(2)$.

*Proof.*
1. **Row Hölder.** $\sum_bU_{ab}^4\le\max_bU_{ab}^2\sum_bU_{ab}^2\le1$, with equality iff the row is $\pm e_k$. So $f\le d$, with equality iff $U$ is a signed permutation. (This also proves the $E_{\rm disc}$ minimum set of VD-6.)
2. **Reduction to conjugation.** Take $U=I$: then $gh^T\in B_d^+$. Write $g=Ph$ with $P\in B_d^+$. Since $f(PX)=f(X)$, we get $f(hUh^T)=f(U)$ for all $U$.
3. **Quartic Taylor coefficient.** $F(Y)=f(e^Y)$ is even in $Y$, because $f(U^T)=f(U)$, and
$$F(Y)=d+2\,\mathrm{tr}Y^2+\tfrac16\mathrm{tr}Y^4+Q(Y)+O(|Y|^6),\qquad Q(Y)=\tfrac32\sum_a r_a^2+\sum_{a\neq b}Y_{ab}^4,\quad r_a=\sum_bY_{ab}^2.$$
This is checked numerically: the remainder divided by $t^6$ stays bounded. Since $F$, $\mathrm{tr}Y^2$ and $\mathrm{tr}Y^4$ are all $\mathrm{Ad}$-invariant, so is $Q$: $Q(hYh^T)=Q(Y)$.
4. **Lemma.** On $\|Y\|_F^2=2$, $Q\le5$, with equality iff $Y=\pm E_{ab}$. Put $y_{ab}=Y_{ab}^2$ for $a<b$; then $y$ ranges over the simplex $\sum y=1$. In these variables $Q=\frac32\sum_a(\sum_by_{ab})^2+2\sum_{a<b}y_{ab}^2$, which is strictly convex in $y$. So its maxima are attained only at vertices, and every vertex gives $\frac32\cdot2+2=5$. (Numerically confirmed for $d=3$ to $16$.)
5. **Conclusion.** $\mathrm{Ad}_h$ permutes $\{\pm E_{ab}\}$, so $h$ maps coordinate planes to coordinate planes. For $d\ge3$, $\mathbb Re_a=\mathrm{span}(e_a,e_b)\cap\mathrm{span}(e_a,e_c)$, so $he_a=\pm e_{\pi(a)}$ and $h\in B_d\cap SO(d)=B_d^+$. ∎

**Gauge group.** Haar averaging shows that each edge term must be invariant on its own. With $d_m\ge3$, the residual group is therefore $\prod_i(B_{d_m}^+)^{K_m(z_i)}$, one factor per head.

**45° example.** $f(R_{45})=d-2+4\cdot\frac14=d-1$, so $E_{\rm disc}=\mu/4$.

**Option B.** $\tilde U'=F_i^Tg_i^Tg_iUg_j^Tg_jF_j=\tilde U$. Frozen frames amount to the field redefinition $U=F_i\tilde UF_j^T$, i.e. a gauge transformation by $F$. They are physically identical to Option A and can be fixed to $F_i=I$.

**Dissipation.** With $L=\frac12v^TMv+E(\phi,q,U,t)$, constant symmetric $M$, and the stated flows,
$$\dot L=-v^T\Gamma v+v^TGv+v^TJ-\eta_q\|\nabla_qE\|^2-\eta_U\|\mathrm{skew}(U^T\nabla_UE)\|_F^2+\partial_tE.$$
This uses $\langle\nabla_UE,-\eta_UU\,\mathrm{skew}(U^T\nabla_UE)\rangle=-\eta_U\|\mathrm{skew}(U^T\nabla_UE)\|^2$. $L$ is monotone iff all of the following hold:
- $v^TGv=0$, i.e. $\Omega_i$ skew and $\kappa_{ji}=-\kappa_{ij}$;
- $\Gamma\succeq0$;
- $J=0$;
- $\partial_tE=0$.

Gauge invariance of $E$ plays no role.

**No Hopf.** Linearise: $M\ddot x+(\Gamma-G)\dot x+Hx=0$.
1. Suppose $\lambda=i\omega$ with $\omega\neq0$ and eigenvector $w$.
2. Then $w^*(-\omega^2M+i\omega(\Gamma-G)+H)w=0$.
3. Since $w^*Gw\in i\mathbb R$, the imaginary part of this equation is $\omega\,w^*\Gamma w=0$, which forces $\Gamma w=0$.
4. This is impossible when $\Gamma\succ0$. So complete damping excludes Hopf bifurcations; with only $\Gamma\succeq0$, undamped invariant subspaces can carry imaginary eigenvalues.

**On-site covariance.** $v^TMv$, $v^T\Gamma v$ and $\phi^TA\phi$ are invariant for all $g\in SO(d)$ iff $M,\Gamma,A$ commute with $SO(d)$, i.e. are scalar on each head. The gyro term needs $\Omega\mapsto g\Omega g^T$. The commutant of $SO(d)$ in $\mathfrak{so}(d)$ is $0$ for $d\ge3$ (and $\mathbb RJ$ for $d=2$). A covariant choice is $\Omega_i=\sum_{p\ni i}c_p\,\mathrm{skew}(H_p(i))$.

**Explicit comp breaking.**
- Anchor: $\mathrm{sym}((g_iUg_j^T)^TU^b)=\mathrm{sym}(g_jU^Tg_i^TU^b)$. Its determinant is invariant only if $U^b\mapsto g_iU^bg_j^T$, or if $(g_i,g_j)$ stabilises $U^b$.
- Cell term: $\langle g\phi,e\rangle\ne\langle\phi,e\rangle$ for fixed $e$.

---

## D5 (VD-5) C5 erasure

The single-link toy is
$$E(U)=\tfrac\mu4(6-f(U))+N_p\beta(6-\mathrm{tr}\,U)\quad\text{on }SO(6),$$
started at $C_5$ with $\mathrm{tr}\,C_5=1$. The local minimum near $C_5$ disappears in a saddle-node at $N_p\beta/\mu=0.379886$; there $d_F=0.969$ and the minimum Hessian eigenvalue goes to 0. Gradient flow switches to the basin of $I$ at the same value. The threshold is therefore $\beta/\mu=0.379886/N_p$.

---

## D6 (VD-6) Anchor and Wilson base

**Anchor.** For a rotation by $\theta$ in one plane, $\mathrm{sym}(R_\theta)$ has eigenvalues $\cos\theta$ (twice) and $1$, so
$$E(\theta)=-\mu\ln(c+\cos\theta)+\text{const},\qquad E'(\theta)=\frac{\mu\sin\theta}{c+\cos\theta},\qquad E''(\theta)=\frac{\mu(1+c\cos\theta)}{(c+\cos\theta)^2}.$$
- The torque peaks at $\cos\theta^*=-1/c$, with value $\mu/\sqrt{c^2-1}$. For $c=1.1$, $\theta^*=155.38^\circ$.
- $E''(0)=\mu/(c+1)$ per rad². Since $\|X\|_F^2=2\theta^2$, this is $\mu/(2(c+1))$ in the Frobenius metric.
- For $U=U^b e^X$, $E=-\mu\sum_k\ln(c+\cos\theta_k)$, so all of the above holds per plane.

**Wilson base.**
- $d-\mathrm{tr}(HH_b^T)=\frac12\|H-H_b\|_F^2$.
- A change of base point or a gauge transformation maps $H\mapsto PHP^T$. The term is invariant for all $P$ iff $P^TH_bP=H_b$ for all $P$, i.e. $H_b=\pm I$ (central), unless $H_b$ transforms covariantly.

---

## D7 (VD-7) Zero frustration of the RG cell

**Flat configuration.** Set $\phi_i=g_i\phi_0$ at level 0, parent slot-0 $=g_P^{(0)}\phi_0$, and slot-1 $=0$. Each term then vanishes.
- **Horizontal:** $\Psi(g_i\phi_0)-g_ig_j^T\Psi(g_j\phi_0)=g_i(\Psi(\phi_0)-\Psi(\phi_0))=0$, because $\Psi_R(g\phi)=g\Psi_R(\phi)$.
- **Slot-0:** vanishes likewise, provided parent and child use the same $R$.
- **Slot-1:** $\frac14\sum_c\epsilon_cg_P^{(1)}g_c^T\Psi(g_c\phi_0)=\frac14g_P^{(1)}\Psi(\phi_0)\sum_c\epsilon_c=0$.
- **Higgs:** vanishes if the radius is level-independent and the term acts on the vertex (or slot-0) norm, with $\lambda^{(1)}=0$.

Induction over the levels completes the proof.

**Why per-head Higgs fails.** The child's zero wavelet heads are copied into the parent's slot-0 heads, so a per-head norm constraint cannot be met.

---

## D8 (VD-8) Gyroscopic dynamics

**Gibbs invariance.** Write $\mathcal L_G=(M^{-1}Gv)\cdot\nabla_v$. Then
$$\mathcal L_G^*e^{-L/T}=-e^{-L/T}\Big[\mathrm{tr}(M^{-1}G)-\tfrac1T v^TG^Tv\Big]=0.$$
This holds even when $G=G(U)$.

**Theorem.** Let $M\succ0$, $\Gamma\succeq0$, $H_s$ symmetric of index 1, and $G$ skew. The largest real root $\lambda_+(G)$ of $\det(M\lambda^2+(\Gamma-G)\lambda+H_s)$ exists and satisfies $0<\lambda_+(G)\le\lambda_+(0)$.

*Proof.*
1. Let $S(\lambda)=M\lambda^2+\Gamma\lambda+H_s$. For $\lambda>0$, $S'(\lambda)=2M\lambda+\Gamma\succ0$.
2. So exactly one eigenvalue of $S$ crosses zero, at $\lambda_+(0)$, and $S\succ0$ beyond it.
3. For $\lambda>\lambda_+(0)$: $\det(S-\lambda G)=\det S\prod_k(1+\omega_k^2)>0$, where $\pm i\omega_k$ are the eigenvalues of $\lambda S^{-1/2}GS^{-1/2}$. So there is no real root above $\lambda_+(0)$.
4. Existence: $\det H_s<0$, while the determinant tends to $+\infty$ as $\lambda\to\infty$. ∎

**Consequence for escape rates.** $G$ does not change the stationary measure, so the Langer prefactor $\sqrt{\det H_{\min}/|\det H_s|}$ is unchanged (Langer 1969; Hänggi–Talkner–Borkovec 1990（文献待核）). Hence $k(G)/k(0)=\lambda_+(G)/\lambda_+(0)\le1$ in the spatial-diffusion regime, for any $\Gamma$, heterogeneous included.

**Energy-diffusion regime.** Here the Kramers rate is proportional to the effective friction of the barrier mode. Coupling to a mode $y$ with damping $\gamma_y$ and stiffness $\omega_y^2$ gives, by linear response,
$$\gamma_{\rm eff}(\omega)=\gamma_x+b^2\frac{\gamma_y}{\gamma_y^2+(\omega-\omega_y^2/\omega)^2}.$$
In the toy ($\omega\approx2.83$, $\omega_y^2=2$, $\gamma_y=2$) this is $\gamma_{\rm eff}\approx0.02+0.235b^2$. That gives 0.079 at $b=0.5$, consistent with the observed 3.2× acceleration. At $b=1.5$ it gives 0.55, which is near turnover, and the observed MFPT of 159 is close to the transition-state limit of about 121.

**Trace cap.** The $2n$ eigenvalues of the quadratic eigenproblem sum to $-\mathrm{tr}(M^{-1}(\Gamma-G))=-\mathrm{tr}(M^{-1}\Gamma)$. Therefore the slowest decay rate is at most $\mathrm{tr}(M^{-1}\Gamma)/(2n)$.

**Scaling laws** (with $k\propto4^z$ and $\kappa\propto4^z$):
- $\tilde\gamma=\frac{\gamma_0}{\tau_0^2}e^{-(\alpha_\gamma+2\alpha_\tau)z}$
- $\zeta=\frac{\gamma_0}{2\sqrt{k_0}\tau_0}e^{-(\alpha_\gamma+\alpha_\tau)z}$
- $\omega=\frac{\sqrt{k_0}}{\tau_0}e^{-\alpha_\tau z}$
- $\mathrm{Pe}=\frac{\kappa_0}{\gamma_0}e^{\alpha_\gamma z}$

---

## D9 (VD-9) Routing bounds

**Time bound (3D mesh).** The bisection is $n^2$ edges with capacity $C$, so $T\ge N/(2Cn^2)=N^{1/3}/(2C)$.

**Energy bound (any bounded-degree 3D graph with bounded edge length).**
1. A ball satisfies $|B(x,r)|\le C'r^3$.
2. For a random permutation, $\Pr[\mathrm{dist}<r]\le C'r^3/N$.
3. With $r=(N/2C')^{1/3}$, at least half of the items travel at least $r$, so total hops are $\Omega(N^{4/3})$.
4. On the $n^3$ grid the exact mean $L_1$ distance is $3\cdot\frac{n^2-1}{3n}$.

This bound needs finite per-link information capacity: finite precision as well as $O(1)$ width.

**MH-FatRG.** $T\ge L/(2(\log_2L+1))$, from D1.

---

## D10 (VD-10) Drift

Unroll the recursion: $e_N=\sum_k\Phi_{N,k}\xi_k$ with $\Phi_{N,k}=A_{N-1}\cdots A_{k+1}$, noise mean $b$ and covariance $\sigma^2I$. Then
$$\mathbb E\|e_N\|^2=\sigma^2\sum_k\|\Phi_{N,k}\|_F^2+\Big\|\sum_k\Phi_{N,k}b\Big\|^2.$$

| Dynamics | $\mathbb E\|e_N\|^2$ |
| :--- | :--- |
| Isometries | $Nd\sigma^2$ (exact) |
| Contraction $aI$ | $d\sigma^2(1-a^{2N})/(1-a^2)$ |
| Identity transport with bias | $N^2\|b\|^2+Nd\sigma^2$ |
| Expansion $(1+\epsilon)I$ | $d\sigma^2\frac{(1+\epsilon)^{2N}-1}{(1+\epsilon)^2-1}$ |

Discrete attractors flip at Kramers-type rates $\propto e^{-\Delta V/D}$. A ring attractor's angle is neutral, so its RMS angle grows as $\sigma\sqrt N$.
