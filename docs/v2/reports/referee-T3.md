> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 3 (task T3, review item F29), final pass

Chapter: "第 3 章 全向标度饱和 Psi_R 与方案 5A：与规模无关的力矩上限".
Scope: v2.0 §3.1 items 2-3, iron rule D.3, §7 "dual shield", §9 IF5 row; v1.1 Thm 5.14(iv) and appendix B.5(iii) (review item F29).

Files:
- Final chapter: `../chapters/ch3.md`
- Partial final of the interrupted referee pass (backup): `（中间稿，未收录）`
- Theorist draft: `（初稿，未收录）`
- New check script of this pass: `../scripts/T3/T3_referee2_checks.py` (output `out_referee2_checks.txt`)

Verdict: **major_fixes_applied**. The two major fixes (head bookkeeping under 5A; dynamical side effects of saturation) were made by the interrupted pass and are confirmed here. This pass found no fatal or major error in the partial final. It applied 15 minor or cosmetic fixes, added one new result (Gibbs normalisability, Prop. 3.8(f)), separated F29 mechanism 2 from mechanism 1 numerically, and renumbered the items. Underdetermined points of v2.0 are marked as such in the chapter and listed in Section 6.

## 1. Method

1. Read the draft, the partial final, the notes of the interrupted pass, the diff draft -> partial final (62 hunks), the v2.0 outline (§2.1-2.3, §3.1-3.2, §4.2, §7, §9, D.3), the F29 verdict, the audit V5-V8 "new issues" list, reader notes F (v1.1 (5.7) for E_mc), and the final chapters 1 and 2 for every cited item (Def. 1.3, Lemma 1.4, Thm 1.5, Lemma 1.6, Cor. 1.7, Thm 1.8, Cor. 1.12; Lemma 2.10(e), Lemma 2.11(a)-(c)).
2. Re-derived every definition, lemma, theorem and proof step. Recomputed every constant that appears in the text.
3. Re-ran every cited script one at a time, single-threaded, under `ulimit -v 3000000` and `timeout 900`, from a neutral working directory. Compared the outputs byte by byte with the stored outputs.
4. Tried to break the inequalities. Edge cases tried: d = 1 and d = 2; start at a crystal point (s = 0); eps -> 0; the eps_mem normalisation ||grad E_s||_F <= eps mu/sqrt2 (Def. 1.3); quantifier order in Thm 3.5 and Prop. 3.6; radii that differ between the two ends of a term; per-head versus whole-vector saturation; the remaining F29 mechanisms one at a time.
5. Wrote one new script (`T3_referee2_checks.py`) for the three questions that the existing scripts did not settle (Section 3).

## 2. Script re-runs

All outputs are identical to the stored ones (`out_*.txt`). No `__pycache__` was created.

| Script | Re-run result | Wall time (1 thread) |
| :--- | :--- | :--- |
| `T3_torque_bound.py` | identical | about 145 s |
| `T3_adversary_discrete.py` | identical | under 1 min |
| `T3_pyramid_surge.py` | run as `A B` and `C D`; all lines identical to the full run | about 3 min each |
| `T3_5A_maxprinciple.py` | identical | 3 min 30 s |
| `T3_stiffness_fd.py` | identical | under 1 min |
| `T3_flatmode.py` | identical | about 2 s |
| `T3_psi_only_mem.py` | identical | under 1 min |
| `T3_referee_checks.py` (interrupted pass) | identical | about 2 min |
| `T3_referee2_checks.py` (this pass) | new | 40 s |

## 3. New checks of this pass (`T3_referee2_checks.py`)

- **Part A (sub-stepping in the pyramid script).** The script sub-steps U whenever max ||eta U^T(grad E_disc + tau)||_F dt > 0.02. The chapter claimed this quantity stays below 4e-5 in variants A and D. That bound used the measured max d_F, and it ignored the coarse Slot-1 links of variant D, whose budget is 0.05; their measured value is 1.132e-4. A rigorous replacement: h_hat = eta dt mu = 1.6e-3 <= h_hat_max(0.05) = 0.526231. Induction with Prop. 3.6 and Lemma 2.10(e) gives d_F <= s_opt at every step, hence the quantity is <= eta dt mu (s_opt + eps/sqrt2) <= 9.107e-4 < 0.02. So no sub-step ever occurs in A and D, and every step is exactly the geodesic Euler step of Prop. 3.6.
- **Part B (F29 mechanism 2 in isolation).** In the chapter's table, the no-5A Toy B violation 1.010987 was computed with parent Slot-1 mass alpha_1 = 1, so mechanisms 1 and 2 acted together. With alpha_1 = 0 (coarse Slot-1 link only; saturated; reading U) the maximum of max|phi|/r_bound is 1.015982 at (lambda, c^2 w, w_c, R) = (4, 2, 10, 3). After Newton polishing: |grad| = 2.3e-8, minimum Hessian eigenvalue +1.9072, Slot-1 residual 0.6920. This is a strict local minimum, so mechanism 2 alone breaks the bound. With alpha_1 = 1 the same scan gives 1.014601 (|grad| 1.3e-8, min eig +1.5069).
- **Part C (Gibbs normalisability).** Take a free Slot-1 variable with lambda_1 = alpha_1 = 0. Under reading S the truncated integral Z(L) satisfies Z(L)/L^d -> omega_d e^{-beta kappa R^2/2}/d, numerically 1.213061 for d = 1 and 1.905472 for d = 2. So Z diverges like L^d. Under reading U, Z = 2.506628 (d = 1) and 6.283185 (d = 2), which equal the closed form (2 pi/(beta kappa))^{d/2}.

## 4. Findings

Severity scale: fatal, major, minor, cosmetic. Item numbers are those of the final chapter. "Former" gives the number in the partial final.

### 4.1 Findings of the interrupted pass (re-verified here and kept)

| # | Location | Severity | Issue | Fix (in final) |
| :--- | :--- | :--- | :--- | :--- |
| P1 | Def. 3.7(iv), Prop. 3.8(d)(v), table row §2.1/§2.2, replacement (2) | major | The draft formalised 5A but never reconciled it with the head bookkeeping of v2.0 §2.1 (MH-FatRG: fixed head dimension, K_{z+1} = 2K_z, parent heads = K Slot-0 + K Slot-1) and of §2.2 (fixed K_m mem heads). Under the natural reading, 5A removes the Slot-1 half of each parent from the state. The grandparent heads that would copy Slot-1 then have no child field, so the number of heads traceable to the base stays K_0 at every level, and mem becomes the constant-width pyramid that §2.1 is meant to avoid. | Bookkeeping stated as an author-definition item, induction proof added, cost listed, authors asked to specify. |
| P2 | Prop. 3.13(f) (former 3.12(f)), suggestion to D.3(2)(3), replacement (3) items 2-3 | major | The draft said m(z) = 4^z was "a toy assumption not given by v2.0". In fact v2.0 §2.2 gives m(z) = 4^z tau_0^2 e^{2 alpha_tau z} and gamma(z) = 4^z gamma_0 e^{-alpha_gamma z}. The draft also claimed that saturation slows radial relaxation like 8^{-z}. That ignores the Higgs radial stiffness 2 lambda r_*^2, which controls the common mode and, after saturation, the amplitude differences. Most importantly, the draft missed the main side effect: tangential (direction and holonomy) dynamics are constrained only by the coupling, so they slow by (1+4^z r^2/R_0^2)^{-1/2} (underdamped) or (1+4^z r^2/R_0^2)^{-1} (overdamped) relative to the volume-matched unsaturated design. | Paragraph rewritten with the §2.2 scaling laws; checked numerically (`T3_referee_checks.py` Part F). |
| P3 | Def. 3.1(b),(e), Cor. 3.4 | minor | The draft called w_perp proportional to 4^z an assumption (it is v2.0 §2.2). It also presented example constants (c^2 = 1, w_0 = 0.1, R_0 = 1, mu = 8) as if they were a v2.0 calibration. | Sources cited; only the product c^2 w_0 R_0^2 is determined. |
| P4 | Thm 3.5 statement and proof | minor | Matter inputs were "unrestricted", and existence was argued from a "measurable right-hand side". | Inputs measurable in t. The torque is smooth, bounded and uniformly Lipschitz in U because \|a\|, \|b\| < R, so the Caratheodory conditions hold and the solution is unique and absolutely continuous. |
| P5 | Thm 3.5 (L4) | minor | (L4) did not exclude discrete write jumps of U_e. | Excluded; write-regeneration is referred to Cor. 1.12 with budget eps_e. |
| P6 | Thm 3.5 conclusions | minor | Only the limsup bound was proved, yet the D.3(1) replacement uses a for-all-t bound when starting at a crystal point. | Fourth conclusion added: forward invariance of the closed s_- ball (Thm 1.8(a)). |
| P7 | Thm 3.5 | minor | Option B of v2.0 §2.3 (frozen frames F_i) was not covered. | Conjugation remark; U -> F_i^T U F_j is an isometry of SO(d). |
| P8 | Prop. 3.6 numerics | minor | "Conservative by 3-4x" rested on one radial adversary. | Independent recomputation (all seven h_hat_max values identical) and a greedy Nelder-Mead adversary added; reworded as a numerical observation. |
| P9 | Prop. 3.8(d) | minor | The baseline for costs (ii)-(iii) was unstated. | Stated: the full v1.1 design. A free Slot-1 without external couplings has the same equilibria as 5A, by (b). |
| P10 | Prop. 3.9 | minor | The 9.31e-17 residual was over-interpreted. The "iff" for r_P == 0 lacked the zero-initial-data condition. | Both fixed. |
| P11 | Prop. 3.10 model | minor | The draft used a common lambda and r_0 plus A_i PSD. That misses the level-dependent alpha^mem(z) I of either sign in v2.0 §3.1 item 1. It also put E_mc inside E^mat while bounding it as an external force. | Generalised to lambda_i > 0, alpha_i real, B_i PSD, per-vertex r_bound,i. E_mc moved into f_i, with F_max from v1.1 (5.7). Added (b') an amplitude-independent return time after a surge, (c) the unsaturated case, and (e) an unsaturated lock variant. All proofs re-checked: radial inequality, Dini derivative, comparison lemma. |
| P12 | Prop. 3.10(c) of the draft | minor | Numerical counterexamples were stated inside an item labelled 【已证明】. | Moved to a separate remark labelled 【数值支持，未证明】, with the strength of the evidence stated. |
| P13 | F29 table, mechanism 1 | minor | "Mechanism persists under saturation" had no numerical support. "Toy A: no violation" ignored the single-parent mass toy. | Supported by `T3_referee_checks.py` Part D: 1.0025-1.0688 saturated, 1.051/1.081 unsaturated, all Hessian-verified strict minima. |
| P14 | Prop. 3.10 numerics | minor | No non-collinear adversarial test and no test of the return after a surge. | Added. Max ratio 1.000000; after Newton polishing, ratio - 1 = -2.768e-8 and \|grad\| = 4.0e-14, so the bound is approached but not exceeded. Return time 0.42658 <= comparison bound 0.95828 <= uniform bound 0.95833. |
| P15 | Prop. 3.12 (former 3.11) | minor | "Margin" is undefined in v2.0. | Definition eps_prov/eps^max stated (39.17); distance-ratio reading s_opt/s_-(eps) = 60.39 also excluded. |
| P16 | Prop. 3.17 (former 3.16) | minor | Top-1 0.999993 -> 0.2282 cannot be single-step argmax, because argmax is invariant under query saturation. | Posterior-mass reading offered as one compatible interpretation, with toy numbers; protocol requested. |
| P17 | Replacements (3), (5), (6) | minor | The budget used an undefined c_t. | Per-link sum with explicit kappa_bar_t. (iv') states the corrected form of the v1.1 condition c^2 w_max r_bound^2/mu < 1/2. |
| P18 | IF5 explanation after the table | minor | It was not shown that inserting Psi into E_mc keeps the mem-side force bounded. | D Psi <= I shown, so F_max and Prop. 3.10 are unaffected. |
| P19 | Introduction, notation, §3.9 | cosmetic | Subscript t versus time t; sources of the scaling laws; runtimes; bytecode note. | Fixed. |

### 4.2 Findings of this pass

| # | Location | Severity | Issue | Fix (in final) |
| :--- | :--- | :--- | :--- | :--- |
| N1 | §3.2, numerics of Thm 3.5 (sub-step paragraph) | minor | "Below 4e-5 with eps_e <= 0.021875, so no sub-steps in A and D" used the measured d_F and omitted the coarse Slot-1 links of variant D (budget 0.05, measured value 1.132e-4). | Replaced by the rigorous induction of Section 3 (bound 9.107e-4 < 0.02), with the measured value 1.132e-4. Variants B and C (the only ones that can sub-step) are now described as qualitative controls. |
| N2 | Prop. 3.10(e) | minor | Required (L1) verbatim, but (L1) requires saturated pair terms, which contradicts the unsaturated setting of (e). | Now requires (L1) with "saturated pair term" replaced by "unsaturated pair term". |
| N3 | Cor. 3.4, notation, table row D.3(1) | minor | "v2.0 §4.2 sets mu_disc = 8.0, so the calibration 0.0125 means c^2 w_0 R_0^2 = 0.1". But §4.2's 8.0 belongs to the regeneration step certificate, and D.3(1) does not say which mu_disc it uses. | Made conditional. |
| N4 | Numerics of Thm 3.5 (pyramid) | minor | (a) The "adversarial forcing of amplitude 1e4" is random Gaussian forcing (scale 1e4 per component, redrawn every 0.05). (b) In the 5A variants, 24 of the 72 links (20 Slot-1 links and 4 coarse Slot-1 links) receive no coupling torque, so "44/72" means 44 of the 48 torque-carrying links. (c) Variant C's coarse links and parent values are unsaturated. (d) Variant D also contains parent mass and saturated coarse Slot-1 links (budget 0.05), whose results (ratio 0.999974/0.999684 < 1, d_F 0.0353815 < s_-(0.05) = 0.0354145) were not reported. | Description rewritten; variant D results added; replacement (3) and table rows corrected to "44 of 48". |
| N5 | F29 table (row "coarse horizontal Slot-1 link"), remark 3.11 | minor | The saturated no-5A value 1.010987 came from Toy B with alpha_1 = 1, so it did not isolate mechanism 2. | New check: mechanism 2 alone gives 1.015982 (strict local minimum, Hessian-verified); the combined case gives 1.010987-1.014601. The remark's statement on evidence quality was updated. |
| N6 | Prop. 3.8 (new item (f)), table, replacement (2) | minor | Audit V5-V8 new issue [low] was not addressed. If Slot-1 is kept as a free variable (lambda_1 = alpha_1 = 0) and saturated (reading S), then E is bounded in that direction and the Gibbs density cannot be normalised. v2.0 §3.2 and §7 invoke Gibbs-preserving Langevin sampling. | Prop. 3.8(f) with proof: the wavelet term is < 2 kappa_1 R^2, so by Tonelli Z = infinity. Reading U is Gaussian, and the issue is absent under 5A. Numerics from Part C; a table row and a clause in replacement (2) were added. |
| N7 | Suggestion after Prop. 3.6, replacement (3), IF5 row (5), suggestion after Thm 3.5 | minor | The discrete step condition eta_U dt mu <= h_hat_max was worded as necessary ("须"). It is only sufficient: under the tested adversaries, three times the bound still locks. | Reworded as a sufficient (conservative) condition. |
| N8 | Title of Thm 3.5; replacements (3), (5), (6) | minor | "无条件锁定" (unconditional lock) overclaims, since the theorem has five hypotheses. Replacement (6) omitted (L1) (no other U-dependent terms; nudge torques count towards the budget) and (L4) (deterministic flow, no noise, no write jumps, a step condition for discrete implementations). It also omitted the same-block condition for its norm-bound sentence. Replacement (3) omitted deterministic U, and the IF5 row omitted the same-block condition. | Title changed to "与物质轨道无关的锁定" (lock independent of the matter trajectory); hypotheses added to all three replacements. |
| N9 | Prop. 3.15(a) (former 3.14(a)) | minor | The condition-number formula cond(L)(1+r^2/R^2)^2 is false for d = 1: there is no tangential direction, and the factor is 1. The meaning of cond(L) on the nonzero part was implicit. | Qualified: d >= 2, connected graph, cond(L) = lambda_max / lambda_2; the d = 1 case stated. |
| N10 | Numerics of Thm 3.5 and Prop. 3.6 | cosmetic | The \|phi\| = 100 values were quoted for one (kappa, R) only. For eps = 0.45 the final value at 1x step is a range [0.37731, 0.39590], not a single number. | All three (kappa, R) values given; ranges given. |
| N11 | Numbering | cosmetic | An unnumbered remark carried a status label, which conflicts with the rule of one shared counter. | Numbered 注记 3.11. Former 3.11-3.17 became 3.12-3.18, and all 26 internal references were updated with the reference kind checked. Ranges were updated (3.15-3.17, 3.12-3.13). No other chapter cites chapter-3 item numbers. |
| N12 | Prop. 3.16 (former 3.15) | cosmetic | The remainder O(\|x\|^5) lacked its R-dependence. "线性二次项不产生互调" (the linear quadratic term produces no intermodulation) is garbled. The proof used A, B for phases while A is the amplitude. | Remainder written O(\|x\|^5/R^4). Stated that the odd map has no second-order products. Proof notation changed to theta_k. |
| N13 | Prop. 3.13(d),(f) (former 3.12) | cosmetic | "小 X 倍" ("X times smaller") is ambiguous. "For r >~ R_0 about 2^{-z}" is imprecise. | Explicit factor (1+4^z r^2/R_0^2)^{-1}; asymptotics 2^{-z} R_0/r and 4^{-z} R_0^2/r^2 for 4^z r^2 >> R_0^2. Same wording fixed in two replacement texts. |
| N14 | §3.9 | cosmetic | Runtimes were outdated; the new script was not listed; "对抗外力" (adversarial forcing) in the script list. | Updated. |
| N15 | Variant A sentence | cosmetic | "各类链接" (all link classes) included the inert Slot-1 class, whose torque ratio is 0. | Restricted to the horizontal and Slot-0 classes. |

## 5. Items verified correct without change

- Lemma 3.2 (a)-(e): equivariance, bijection onto the open ball, D Psi eigenvalues R/s (tangential) and R^3/s^3 (radial), the bound \|x - Psi(x)\| <= \|x\|^3/(2R^2) via 1-(1+u)^{-1/2} <= u/2, and the zero-set identity.
- Thm 3.3: the gradient formula, the norm identity (via Lemma 1.4, valid for all d >= 2), the non-attained supremum kappa R^2/sqrt2 (family t^2/(R^2+t^2)), the 7/4 constant for reading S (the component parallel to U_c b_c drops out of skew, and \|r'\| < R + 3R/4), linear growth for reading U, the shared multi-head budget (Cauchy-Schwarz), and double counting.
- Cor. 3.4 arithmetic: 4^z 4^{-z} = 1; vertical (1/4) 4^{z_c+1} 4^{-z_c} = 1; the alternatives give 1/4; Slot-1 reading S gives 7/4.
- Thm 3.5: the proof via Thm 1.8 is correct, and the bound holds pointwise in the matter state, so the quantifier order "for every matter trajectory" is legitimate. Sharpness: in a coordinate plane E_disc = (mu/4) sin^2(2 theta) and the radial force is mu sin(2 sqrt2 s)/(2 sqrt2), so s_cp(eps) = sqrt2 arcsin(2 eps)/4. Gamma(s) and sin(4 phi)/2 agree to O(phi^5), so s_- - s_cp = O(eps^5).
- Prop. 3.6: the two-case proof is correct. The geodesic stays within distance s + 2 sqrt2 eps_prov < sqrt2 pi of P, so log is defined. All seven h_hat_max values were reproduced independently.
- Props 3.8-3.10 (after the fixes above); Prop. 3.12 arithmetic (39.1684, 29.4943, 0.033014, 60.3921, R_0 >= 2^Z r_*/rho); Prop. 3.13 Hessians (finite-difference agreement 5e-8, two-end spectrum through B B^T = 2I, k_rad ratios tending to 16); Prop. 3.14 (common radius is necessary and sufficient; psi_R increasing in R); Prop. 3.15(b) (f'' = R^4 (R^2 - 3x^2)/(R^2+x^2)^3, minimum -1/4 at x = R); Prop. 3.16 (coefficient 3/4 times 1/(2R^2)); Prop. 3.17 (argmax invariance, the posterior bound, logit gap < 2 beta R^2).
- Every numerical value quoted in the chapter matches the script outputs.

Attempts to break the results that failed:
- Torque ceiling: 1e5 random draws and L-BFGS maximisation for d = 2..16 give ratios < 1.
- Maximum principle (saturated, 5A, common radius, same block): a non-collinear adversarial search with Newton polishing approached the bound to within 2.8e-8 but never exceeded it.
- Prop. 3.6: a greedy adversary could not exceed the ball for steps up to 3x the bound.
- d = 2 and d = 1 edge cases: only d = 1 broke a statement (N9).
- Start at s = 0: the forward-invariance conclusion of Thm 3.5 covers it.

## 6. Remaining open items (underdetermined in v2.0, not reproducible, or not proven)

1. v2.0 gives c^2, w_0 and R_0 only through the product implied by 0.0125, and does not say which mu_disc the calibration uses.
2. The relation between w_perp,0 and w_0 (the vertical Slot-0 budget equals the horizontal one iff they are equal).
3. Whether Psi acts on the whole vector or per head, and whether the parent Slot-0 and Slot-1 are saturated separately.
4. mem head bookkeeping under 5A (MH-FatRG doubling versus K_m), and whether the K_0-traceable-head consequence is intended.
5. Phi_MH numbers (Top-1 0.999993 -> 0.2282, reconstruction 8.43e-6 -> 0.8252): protocol and hit definition missing; not reproducible.
6. Source and definition of the "14.83x-29.49x" margins.
7. Solver and stopping rule behind the residual 9.31e-17.
8. Level scaling of the Higgs lambda (it sets the amplitude-difference relaxation rate after saturation).
9. Underdamped matter dynamics: no norm bound is proven, and a numerical counterexample reaches 3.77 r_bound. Only overdamped invariance and return are proven.
10. Per-head saturation with whole-vector Higgs: the proof of Prop. 3.10 does not apply, and no counterexample was constructed.
11. Radii that differ between the two ends of a term: the radial sign fails, but whether equilibria beyond r_bound exist was not tested.
12. IF5 "never pollutes the hippocampal bus" in the surge sense is not proven: the E_mc force on comp grows linearly in \|\|phi^mem\|\| unless Psi is inserted into E_mc.
13. Discrete time: Prop. 3.6 proves d_F <= s_opt for geodesic Euler. The discrete analogue of limsup d_F <= s_-(eps) is only observed numerically.
14. All counterexamples in Remark 3.11 are numerical (gradient-norm and Hessian checks, no interval certificates).

## 7. Status labels and numbering

The final chapter has 18 numbered items, 3.1-3.18, on one shared counter, with no duplicates. Each carries exactly one label:
- 【已证明】: 12 items (Lemma 3.2, Thm 3.3, Cor. 3.4, Thm 3.5, Props 3.6, 3.8, 3.9, 3.10, 3.14, 3.15, 3.16, 3.17).
- 【需作者补充定义】: Def. 3.1, Def. 3.7.
- 【数值支持，未证明】: Remark 3.11.
- 【v2.0 原陈述有误，已更正】: Props 3.12, 3.13, 3.18.

Citations are to v2.0 sections, v1.1 theorem numbers, review item F29, reader notes F, and audit V5-V8. No external literature is cited, so no "（文献待核）" marker was needed.
