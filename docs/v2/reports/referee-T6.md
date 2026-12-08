> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 6 (T6), "Learning and statistics: normalisable Gibbs measure, rigorous SLCV-RB and IR-Coarse RB, anti-blur and non-negativity of the free energy"

Review ids covered: H37, G34, G35, A07, F28. Source statements checked: v1.1 Thm 6.2, Thm 6.3, Thm 6.10, C.2, C.9, Thm 6.12; v2.0 §7, §8, §10.2 item 5.

Files:

- Final chapter: `chapter_final.md` (387 lines, results 6.1 to 6.28)
- Partial final from the interrupted referee run, kept unchanged: `chapter_final_prev.md`
- Theorist draft: `chapter_draft.md`
- Re-run logs for this pass: `reflogs_r3/*.log`

## 1. Procedure

1. I copied the interrupted run's `chapter_final.md` to `chapter_final_prev.md` before making any edits.
2. I diffed the draft against the partial final sentence by sentence for each section 6.1 to 6.7. I then checked every change the interrupted run had made, both the mathematics and the cited numbers.
3. I re-derived every proof in the chapter. I gave the most scrutiny to the new or changed results: Lemma 6.3, Thm 6.4, Prop 6.9, Thm 6.10, Cor 6.11, Prop 6.14, Prop 6.15, Prop 6.19, Prop 6.22, Thm 6.24, Prop 6.26 and Prop 6.27.
4. I re-ran all 14 scripts, one at a time in the foreground, under the required memory cap: `(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)`, started from an unrelated working directory. One script crashed under the cap and was fixed (finding N3). I wrote one new referee script, `t6_ref_addenda.py`, for the results added in this pass.
5. I applied 46 edits plus 2 follow-up fixes to produce the final chapter. I then checked numbering, status labels, cross-references, script paths, replacement texts and literature markers. I also checked that no file contains personal names.

## 2. Verdict

**major_fixes_applied.** The chapter's main claims are correct once the corrections are in place. Two substantive gaps remained in the partial final and are now closed:

- the slot-1 coercivity lemma omitted the head-doubling reading of the slot-1 term that follows v1.1;
- the analysis of how b1 > 0 affects v1.1 R2 was only linear.

The interrupted run had already fixed two other major gaps, and I confirmed both: the normalisability proof covered only one slot-1 reading, and the draft did not analyse R2 at all. Every v2.0 statement that the chapter marks "原陈述有误" was confirmed to be wrong as written. Each one now has a corrected statement, a proof and reproducible numerics.

## 3. Findings

Severity scale: fatal, major, minor, cosmetic. "Applied" means the fix is in `chapter_final.md`.

### 3.1 New findings of this pass (all applied)

| id | severity | location | issue | fix |
|---|---|---|---|---|
| N1 | major | Lemma 6.3; Thm 6.4 (N4) and proof (§6.1) | v2.0 §3.1 item 3 does not say which child vector enters the slot-1 cell term. The partial final handled two readings: (R-a) the child's slot-0 field, and (R-b) the child's slot-1 vector. It missed (R-c), which follows v1.1 Thm 3.7 with head doubling K_{z+1} = 2K_z: the parent's heads split into slot 0 and slot 1, and the child vector is the child's full field (slot 0 ⊕ slot 1, or the base field at z = 0). Without (R-c), the normalisability theorem did not cover the reading most consistent with v1.1. | Added (R-c) to Lemma 6.3. (i) gives S^(1) ≤ 4R + X, where X is the squared norm of the slot-0 and base fields that appear as children. (ii) gives the coefficient condition c²w⊥min + 4a₋ > 0. (iii) gives sharpness: the ratio (Z+1)/Z is attained, so the constant 4 is optimal. Extended Thm 6.4 (N4) and its proof. Numerics: `t6_ref_addenda.py` part A gives a minimum ratio of 1.4816 over 300 random configurations, and the extremal configurations give exactly 2, 1.5, 1.3333, 1.25 for Z = 1..4. |
| N2 | major | Prop 6.9 (new item (iv)) and R2 paraphrase (§6.2) | The partial final showed that b1 > 0 breaks R2 only at the linear level: the quotient Hessian is singular, and for d = 3 there is an invariant loss with a W-component. That left open whether R2 holds when ∇L(x*) ⊥ ker Hess, which by (ii) is automatic for d ≥ 4. It does not hold. Take the gauge-invariant loss L = tr H_γ around a non-contractible cycle. Then ∇L(x*) = 0, but along the flat curve U_e(t) = exp(t η(e) A), E is constant while L = d − 2 + 2 cos t. So x* is a saddle of E + βL for every β > 0, and on the flat family the minimum of E + βL sits at t = π (a π-rotation holonomy) for every β. The nudged equilibrium therefore does not continue smoothly from x*, for every d ≥ 3. | Added (iv) with a proof and a faithful paraphrase of R2. Updated the summary-table row for R2 and the closing list of open problems. Numerics: `t6_ref_addenda.py` part B on the unfilled 4-ring with μ_U = 0. E stays constant along the curve to machine precision, and \|tr H(t) − (d−2+2cos t)\| ≤ 4.4e-15. The second derivative of E + βL at t = 0 is −2.0000β. BFGS nudged minimisers give tr H_γ = d − 4 for β = 0.1, 0.03, 0.01 (d = 3, 4) and tr H_γ = d for β = −0.1, with E(x_β) − E(x*) ≈ 1e-15. |
| N3 | minor | `t6_h37_gibbs.py`; chapter introduction | Under the mandated `ulimit -v 3000000` the script crashed (`_ArrayMemoryError`, 428 MiB temporaries of shape 1401×40001). The introduction also claimed every script runs in at most 90 s, but the fixed H37 script needs about 104 s. | Replaced the dense grid with a chunked two-pass moment routine (`_moments`, chunks of 1500 q-points). Outputs are unchanged except the last digit of two \|diff\| values (1.57e-10 → 1.58e-10, 4.45e-10 → 4.46e-10). The chapter now quotes 1.6e-10 and 4.5e-10, and the introduction says each script runs in about 2 minutes or less under the 3 GB virtual-memory cap. |
| N4 | minor | Thm 6.10(c) (new); paragraph after Thm 6.10 (§6.2) | v1.1 Thm 6.3 / C.3 derives a nudging window \|β\| < λ_min/L₂ from Weyl's inequality. The chapter computed λ_min but never stated what this means for the window (G34). It also did not point out that the Θ(1/log²L) gap of v1.1 Thm 6.13 / C.11 is for an M-weighted operator without the anchor term, a different quantity from λ_min in metric (6.2). | Added (c): with full-surface pinning the window is size-independent, \|β\| < min{2λr0², κ/2, c²w⊥min/2, λ_g/(1+r0²)}/L₂. With local pinning this sufficient window shrinks: O(V⁻²) for an end-pinned chain, O(V⁻¹) for one soft-pinned site. Added a note on the metric. |
| N5 | minor | Thm 6.10(b), optimality paragraph | The partial final said the lower bound is "arbitrarily close to 1" based only on numerics. | Proved the bound is asymptotically optimal in its λ_g/(1+r0²) term. The exact test vector x = 0, y = dξ gives λ_tan ≤ λ_g + c²r0²w_max/2, so ratio ≤ (1+r0²)(1 + c²r0²w_max/(2λ_g)) → 1. The κ/2 term is within a factor 2N0/V < 2 of the upper bound κN0/V. Optimality of the c²w⊥min/2 term is stated as open. Numerics: `t6_ref_addenda.py` part C, with ratios 1.1850, 1.0309, 1.0078, 1.0019, 1.0003 for r0 = 0.5, 0.2, 0.1, 0.05, 0.02, each below the proven bound. |
| N6 | minor | Cor 6.11, introduction (§6.2) | The draft's corollary had the periodic reading of v2.0 §2.1 "纯 2D 平移等变灰质" and §2.2 D.1 "2D 环网", but the partial final dropped it when generalising to all boundary readings. | Restored it. Exact translation equivariance on a finite lattice requires periodic boundaries, so the literal reading is (b)/(c), or the periodic case of (d) if only horizontal squares carry Wilson terms. |
| N7 | minor | §6.2 suggestion 1 | "金字塔 Θ(1/V)" was claimed, but only O(1/V) is proven (upper bound κ\|S\|/V). | Changed to "O(V⁻¹), numerically Vλ_min ≈ 0.44 to 0.55" (`t6_g34_g35_gauge.py` part C). |
| N8 | minor | §6.3 sample-budget paragraph | Ratios 6.0, 4.667, 20.0, 17.33 were presented as generic for L, g depending only on b. They are the upper end of an interval, reached only when ζ1 = 0. | Derived Var U_F(M,K)/Var U_G(MK) = [4ζ1/M + 2δ/(M(M−1))]/[4ζ1/(MK) + 2δ/(MK(MK−1))] ∈ [K, K(MK−1)/(M−1)], with the upper end at ζ1 = 0. Identified the script instance as having (L − EL)(g − Eg) constant, so ζ1 = 0. |
| N9 | minor | §6.3 numerics (non-exchangeable replicas) | The text said the replica kernels are non-reversible "最高 1.72", but the log reports a maximum non-reversibility of 1.15. | Corrected to 1.15. |
| N10 | minor | Prop 6.19 | The "if and only if" condition for the closed-form Gaussian to be exact was stated without the minimiser. The exact condition is E(φ0 + Pc) = ½(c − m)ᵀA(c − m) + const, with m the conditional mean of Thm 6.18. | Fixed the statement and its proof. |
| N11 | minor | §6.4 suggestion; §6.8 table; §8 replacement text | The softest-mode anharmonicity g ≈ λTξ⁴/N is a dimensional estimate, but parts of the text presented it as part of Prop 6.19. | Marked it as "量纲估计" in all three places. The estimate is supported by `t6_ref_ir_softmode.py`. |
| N12 | minor | §6.5 numerics; §7 replacement text | A07 asks whether sharpness is generic or comes from the Higgs term. The replacement text for v2.0 §7 did not say. | Added a generic non-convex energy with no Higgs term, E(y) = −s² ln Σ_m p_m exp(−\|y − u_m\|²/(2s²)) with s = 0.35 and four modes on S¹ (`t6_ref_addenda.py` part D). Gibbs blur probabilities are 3.85e-2, 1.17e-2, 2.23e-4 at T = 0.1, 0.05, 0.02. Langevin blur fraction is 0.0114. With unequal p, occupancies match p only at T = s². Genericity is now stated in the replacement text, citing A07. |
| N13 | cosmetic | Thm 6.10(b) | Level convention L = 2^(Z−1) did not match v2.0's levels 0..Z. | Changed to levels z = 0..Z with L = 2^Z. |
| N14 | cosmetic | Thm 6.5 | Domination of ∂_θE was not stated as uniform in θ ∈ N. | Added "关于 θ∈N 一致地". |
| N15 | cosmetic | Prop 6.22(ii)(iii) | "Slow annealing" did not say quasi-static. "Rapid quench keeps basin labels" holds exactly only for overdamped dynamics. | Added "准静态（始终处于平衡的）". Added that with inertia the T0 kinetic energy can still cross basin boundaries, so the weights are only approximately kept. |
| N16 | cosmetic | Cor 6.20(b) | The variance claim for averaging an inner coarse-space chain was not justified. | Added the Minkowski argument: the K-step average has variance at most Var f. |
| N17 | cosmetic | §6.6, after Prop 6.23; `t6_fch_nonneg.py` header line | An author-name eponym appeared as a label for the query energy, against the ground rule on personal names. | Replaced with "v2.0 §7 所称'强制自由能'中现代 Hopfield 能量" in the chapter and "modern-Hopfield query energy" in the script header. Re-ran the script: only the header line of the log changed. |
| N18 | cosmetic | §6.8 table and closing paragraph | Rows for R2, v2.0 §3.1 item 6 (β window), §10.2 item 5, §7 sharpness and the slot readings needed updating after N1 to N12. | Updated. The closing paragraph now also lists the position of the nudged minima in Prop 6.9(iv) and whether the c²w⊥min/2 term is optimal. |

### 3.2 Findings of the interrupted run, re-verified in this pass and retained

I checked each item below against the draft and re-derived it. Every cited number reproduces exactly from the scripts.

| id | severity | location | issue in the draft | fix (verified) |
|---|---|---|---|---|
| P1 | major | Lemma 6.3 (R-a, R-b), Thm 6.4 (N3)(N4) | The Z < ∞ proof controlled the λ^(1) = 0 wavelet slot under one reading only. It ignored negative A^(1), the slot-1 chain reading, and the cubic E_cell^(3) acting on components with no quartic term (along which E is unbounded below). | Added Lemma 6.3 with explicit constants and condition (N3) requiring E_cell^(3) to act only on quartic-confined components. `t6_ref_coercivity.py`: R-a threshold a* = −c²w (bounded at a = −0.99, unbounded at −1.01). R-b thresholds a*(Z) = −0.800, −0.524, −0.421, −0.368, −0.338, tending to −c²w/4 (−0.2527 at Z = 40). Lemma ratio ≥ 1.3049, extremal (Z+1)/Z. |
| P2 | major | Prop 6.9 (i)–(iii) | The draft stated the b1 term in the kernel formula but did not draw any consequences for v1.1 R2. | Added Prop 6.9. (i) ker Hess = gauge tangent ⊕ W, and flat non-gauge curves with non-trivial holonomy exist, so the quotient Hessian is singular. (ii) Invariant losses are orthogonal to W for d ≥ 4, and a counterexample exists for d = 3 (`t6_ref_gauge_extra.py` part B: derivative along W = 1.414). (iii) μ_U > 0 restores the curvature λ_g. |
| P3 | minor | Cor 6.11 (a)–(e) | The draft considered only the periodic truncated pyramid (b1 = 2). | The corollary now covers all boundary, apex and 2-cell readings: open b1 = 0; periodic with apex b1 = 0; periodic truncated b1 = 2; Wilson terms on horizontal squares only gives b1 = Θ(V) (87, 344; open pyramids 18, 81, 336); D.1 torus b1 = 2. `t6_ref_gauge_extra.py` part A. |
| P4 | minor | Prop 6.14 | Under the weaker condition (S2'), where replicas are not exchangeable, the draft supported Var U_F ≤ Var U_G only numerically. | Proved it: Var U_kl from the Hoeffding formula, ζ^kl ≤ ζ by Minkowski, then sd(U_F) ≤ K⁻² Σ sd(U_kl) ≤ sd(U_G). `t6_ref_slcv_extra.py`: formula vs enumeration 1.7e-15; adversarial hill-climbing gives a supremum of 1 − 3e-16. |
| P5 | minor | Prop 6.26 | The draft's counterexample to "unconditional" (global) echo stability was only numerical (bistable Duffing). | Separated two readings. (A) local exponential stability without parameter conditions is true by Thm 6.25(iv). (B) global attraction is false, by a rigorous counterexample: E = (x²−1)²/4, J ≡ 0, where x ≡ −1 is a second stable equilibrium of the echo equation. |
| P6 | minor | Prop 6.19 discussion; `t6_ref_ir_softmode.py` | The heuristic g ∝ ξ⁴/N_b (per block) was wrong. The softest Ritz mode of block-constant and spectral coarse spaces is the constant mode, with Σp⁴ = 1/N, so g = λTξ⁴/N for every N_c. | Corrected. Numerics: g/(λT) = 49.4 (ξ = 15) and 6103.5 (ξ = 50) for every N_c ∈ {1, 4, 16, 64, 256}, whereas the per-block formula gives up to 1.56e6. |
| P7 | minor | §6.3 sample-budget convention | The draft compared Var U_F with Var U_G on the same M blocks without saying that U_F uses MK field evaluations. With an equal evaluation budget, Full can be worse than Global. | Added the convention and the budget numerics: ratios in [1.007, 2.473] over 200 random instances, all above 1. This interacts with N8. |
| P8 | minor | Prop 6.22 numerics (`t6_ref_antiblur_extra.py`) | Mode weights were computed on nearest-centre sectors (boundaries ±π/4, ±3π/4) instead of true gradient-flow basins (boundaries −2.2816, −0.9354, 0.8163, 2.3998). | Reported true-basin weights, e.g. (0.4023, 0.3, 0.2, 0.0977) at T = 0.2, with the deviation from p_data explained by component overlap. The sector approximation differs by at most 0.019 (T = 0.4) and by less than 1e-4 for T ≤ 0.05. |
| P9 | minor | Prop 6.22(ii) | "Slow annealing concentrates on the basin with the smallest F_k" is ambiguous, since F_k depends on T. | Corrected: weights concentrate on the lowest minimum energy E_k, with ties broken by the smaller det ∇²E. |
| P10 | minor | Prop 6.21 numerics | The concentration bound was not tested adversarially. | Added tests (`t6_ref_antiblur_extra.py`). Minimum log margin is 1.27 over 1500 random cases, and Nelder–Mead finds bound/exact ≥ 3.47 to 6.51. The bound is loose by about 1/T at low T. The anisotropic minimum formula is verified to 8.5e-14 over 193 cases. No error found. |
| P11 | minor | Thm 6.24(d) and counterexample | The E_cell bound used κ_a where \|κ_a\| is needed (wrong for κ_a < 0), and the divergent ray was given only for κ_a > 0. "L_cort ≥ 0 fails" was asserted without a complete instance. | Changed to \|κ_a\| and added the t → −∞ ray for κ_a < 0. Added an explicit sub-model in which every non-negative term vanishes and the anchor sits at its negative minimum. |
| P12 | minor | Thm 6.25(v) | The O(β²) error of the central difference needs E, ℓ ∈ C⁴, but the draft assumed only C³. | Added C⁴ to the hypothesis. |
| P13 | minor | Prop 6.27(i)(iii) | The 1/Q law needs a C¹ family of orbits in H²_per. The fixed-point displacement needs a non-degenerate optimum. The constant was given only numerically. | Added both hypotheses and derived the constant 2\|Im Ŷ\|/\|Re Ŷ\| = 0.6, which matches Q\|k_n − k*\| → 0.5998 (`t6_poep.py`). |
| P14 | minor | Thm 6.5 | The score–covariance identity was stated without a domination hypothesis. | Added the hypothesis: ∫G0(1+G1)(1+\|L\|) < ∞. |
| P15 | cosmetic | referee scripts written by the interrupted run | The scripts were patched during development. In `t6_ref_slcv_extra.py`, a north-west-corner coupling `nw_coupling` replaced the earlier coupling construction, and the random energies were bounded through tanh so the kernels stay well posed. In `t6_ref_gauge_extra.py`, one printed formula label was corrected to b1 = (V−1) + #torus layers, matching Cor 6.11(d), and the parameters of the adversarial ratio search were clipped to [e⁻⁶, e⁶]. | I checked the patched code. All of these scripts reproduce their logs byte for byte. |

### 3.3 Checks that found no error

- Prop 6.2 (bounded gate energy, Z = ∞, infinite speed measure), the three repairs (N2a/b/c), and the bound −T ln σ'(q) ≥ T\|q\|. Script check: Z_R ∝ R for κ_q = 0, saturation at 3.1373 for κ_q = 0.05, and Z_p = 0.511133 computed both ways.
- Thm 6.7: exact block decomposition, λ_⊥ = λ_g per edge, independence of d. Thm 6.8 kernel formula: matched on 16 complexes, including periodic pyramids with and without an apex.
- Thm 6.13: U_F = E[U_G | G] for the wreath product S_K ≀ S_M. Prop 6.15(a): Var_G/Var_P = (2ζ1 + δ/(M−1))/(2ζ1 + δ). Bias of same-batch pooling −(K−1)/(MK−1)·Cov(E[L\|B], E[g\|B]), matched to 8e-16.
- Thm 6.17 and Thm 6.18: the result depends only on range(P), and the Gaussian closed form with A = PᵀHP. Prop 6.19: strict positive bias via the Chebyshev association inequality.
- Prop 6.21: barrier (λ − a)²/(4λ), with λ/4 the special case a = 0. Effective barrier with blurred neighbours (λ − a − κ)₊²/(4λ).
- Prop 6.23: two-sided bound on Φ0*, the fixed-point equation, and the constant ln N/β + K²_max/2 used in the published modern-Hopfield energy (ICLR 2021). Thm 6.24: the anchor reaches −(d/2)ln(c_U+1) at U_base, checked by Riemannian descent for d = 2, 3, 4, 8. Corrected constant C_cort.
- Thm 6.25: monodromy similarity (residual 5.2e-15) and identical Floquet multipliers. Prop 6.27: C_PO depends on the system (0.6, 0.6967, 0.5082, 0, 12, and divergent when the gradient itself is O(1/Q)), so the v2.0 constant 3.413 is not universal.

## 4. Status of the items in the T6 brief

1. **H37.** Gate logits make Z = ∞ (Prop 6.2, proved). Three fixes are given: a confining prior κ_q, frozen gates, and compactified gates p = σ(q). Thm 6.4 (labelled 原陈述有误，已更正) gives Z < ∞ and Fokker–Planck stationarity, using Khasminskii non-explosion and the Echeverría–Weiss theorem (marked 文献待核). The score–covariance identity is Thm 6.5. The rules that sample q are SLCV-RB, IR-Coarse RB and the §7 anti-blur Langevin. Centred R-GEP, `WRITE` and PO-EP are deterministic. v2.0 does not say whether the SLCV-RB state includes q.
2. **G34/G35.** λ_g = μ_U/(2(c_U+1)) per edge, independent of d (Thm 6.7). λ_min depends on pinning (Thm 6.10 (a)(b)), and Thm 6.10(c) gives the β window. dim ker = (6.5) + b1·C(d−1, 2) (Thm 6.8). R2 needs b1 = 0 or μ_U > 0 (Prop 6.9, including the new (iv)). Under the periodic reading of "纯 2D 平移等变灰质"/"2D 环网", b1 = 2 unless an apex cones the top layer (Cor 6.11).
3. **SLCV-RB.** The finite-batch estimator is in Def 6.12. Unbiasedness and Var ≤ Var_Global on the same M blocks are Thm 6.13 under (S1)(S2) and Prop 6.14 under (S2'). The partial-symmetrisation counterexample, the pooling bias and the correlated-MCMC bias are Prop 6.15. The sample-budget convention is stated.
4. **IR-Coarse RB.** Exact RB is Thm 6.17 and the Gaussian closed form is Thm 6.18. The quartic counterexample and the iff condition are Prop 6.19. Cor 6.20 gives three unbiased alternatives and reconciles §8 (closed form) with §10.2 item 5 (coarse-space MCMC). g ≈ λTξ⁴/N is labelled a dimensional estimate.
5. **Anti-blur.** The barrier and concentration bound are Prop 6.21. Mode weights, calibration only at the training temperature, and the MSE (EBT) baseline being blurred by construction are Prop 6.22. Genericity (A07) is shown on a non-Higgs mixture energy.
6. **F_CH ≥ 0.** Φ_MH ≥ 0 holds iff Φ0 ≥ Φ0* (Prop 6.23). The anchor term is negative at its own minimum, so L_cort ≥ 0 is false. The corrected constant C_cort makes F_CH ≥ 0 (Thm 6.24).
7. **PO-EP.** The echo has the same Floquet spectrum and is locally exponentially stable (Thm 6.25). It is not globally attracting (Prop 6.26). The 1/Q law holds with a system-dependent C_PO, and "3.413/Q" has no specified test system (Prop 6.27). The autonomous FDM limit cycle needs definitions (Remark 6.28).

## 5. Scripts

All scripts are in the same scratch directory as this report. The chapter cites them as `scripts/T6/<file>.py`. Each runs from any working directory: the three that import `hess_lib` insert their own directory into `sys.path`. They print to stdout only. Times are wall-clock under the memory cap.

| script | purpose | time | reproduction |
|---|---|---|---|
| `hess_lib.py` | Library: flat-vacuum Hessian on 2-complexes (rings, tori, pyramids), b1 | n/a | used by 3 scripts |
| `t6_h37_gibbs.py` | §6.1: Z = ∞ in q, repairs, score–covariance identity, other non-normalisable directions | 104 s | identical except the last digit of two \|diff\| values, after the memory fix (N3) |
| `t6_g34_g35_gauge.py` | §6.2: block decomposition, kernel formula, pinning bounds, flat non-gauge connection | 19 s | identical |
| `t6_slcv_rb.py` | §6.3: exact-enumeration bias and variance, partial symmetrisation, pooling, MCMC bias | 40 s | identical |
| `t6_ir_coarse_rb.py` | §6.4: Gaussian closed form, quartic bias, unbiased alternatives, lattice variance reduction | 15 s | identical |
| `t6_antiblur.py` | §6.5: concentration bound, Langevin, basin weights, MSE baseline, effective barrier | 7 s | identical |
| `t6_fch_nonneg.py` | §6.6: Φ0*, anchor minimum, E_pot/E_cell/E_mc bounds | 27 s | identical except the header line (N17) |
| `t6_poep.py` | §6.7: adjoint vs FD, echo nudging, monodromy, high-Q law, bistable basins | 23 s | identical |
| `t6_ref_gauge_extra.py` | b1 readings, R2 tests, adversarial Thm 6.10(b), κ/2 tightness | 20 s | identical |
| `t6_ref_slcv_extra.py` | Hoeffding formula, non-exchangeable replicas, adversarial search, budget | 1.3 s | identical |
| `t6_ref_antiblur_extra.py` | adversarial concentration bound, anisotropic A, true basins | 31 s | identical |
| `t6_ref_coercivity.py` | slot-1 readings R-a and R-b: thresholds and lemma ratio | 22 s | identical |
| `t6_ref_ir_softmode.py` | softest coarse mode and anharmonicity λTξ⁴/N | 0.5 s | identical |
| `t6_ref_addenda.py` (new) | R-c lemma, Prop 6.9(iv), Thm 6.10(b) tightness, A07 genericity | 9 s | new |

"Identical" means byte-identical to the interrupted run's `reflogs/final_*.log`.

## 6. Formal checks

- Results are numbered 6.1 to 6.28 on one shared counter, sequential and unique.
- Each of the 23 results carries exactly one status label, as does Remark 6.28. Definitions 6.1, 6.6, 6.12 and 6.16 carry none.
- Every cross-reference to 定理/引理/命题/推论/定义/备注 6.n resolves.
- Every result with numerics cites a `scripts/T6/*.py` path, and every cited script exists and runs.
- There are three "文献待核" markers: the standard one-dimensional diffusion fact, Echeverría–Weiss, and the Floquet–Lyapunov theorem.
- No model names, personal names or e-mail addresses appear in the chapter or the scripts. The only capitalised names are standard eponyms such as Gibbs, Hoeffding, Minkowski, Floquet and Khasminskii, plus the title of a published paper.
- Each section ends with a "对 v2.0 的修改建议" block. Every replacement text agrees with the corrected statements, including the §8 SLCV-RB, IR-Coarse RB and PO-EP rows, §7 F_CH, and §3.1 item 6.

## 7. Open items (marked in the chapter, not resolvable from the sources)

- v2.0 performance numbers without a test problem or budget convention: 4.08×, 16.32×, 57.48% → 1.64%, 73.41×/139.4×, 0.583×, LRF bias 100%, 146.7×, 304,901×, 27,584×, 287.8×. Also the test system behind "3.413/Q".
- Which child vector enters the slot-1 cell term (R-a/R-b/R-c), and the definition and sign of A^(1).
- Whether the `mem` slot variables are sampled states, and the values of λ^mem and α^mem.
- Whether the SLCV-RB sampling state includes the gate logits q. If the v1.1 Thm 6.10 SDE with dq is used, Prop 6.2 applies and one of the repairs (N2a/b/c) is required.
- The exact form of E_mc and the value of Φ0 in v2.0 §7.
- Boundary conditions, whether the pyramid ends at an apex, and which 2-cells carry Wilson terms. These determine b1.
- The multi-head (MH-FatRG) flat-vacuum Hessian. The chapter treats the single-head block structure.
- Whether the FDM oscillation is forced or autonomous (Remark 6.28). In the autonomous case, a phase anchor and the matching adjoint formula are needed.
- Whether the c²w⊥min/2 term in Thm 6.10(b) is optimal.
- The exact infimum constant for E_cell. The proven site-wise offset is conservative.
- Where the nudged minima lie for general complexes with b1 > 0 (Prop 6.9(iv) settles the ring).
