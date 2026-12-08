> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 8 (AG-MG and continuum limit), task T8

Scope: adversarial check of （初稿，未收录） (433 lines) against v2.0 §6 (bullets 1 and 3), §10.1 (row exp_agmg_timing), v1.1 (Table 4, Table 11, Thm 3.9/(3.22), Thm 4.8, Thm 6.13/6.14, C.11/C.12, Remark 4.7) and review ids A05, D14, D18, H36, B10, B11, plus the V5 additional finding on Thm 4.8(2) vs the 48.8x row.

Corrected chapter: ../chapters/ch8.md (456 lines). It was produced from the draft by asserted exact-string replacements (../scripts/T8/_ref_frag/splice.py, which also splices the rewritten sections 8.5, 8.7 and 8.9 from _ref_frag/new_8_5.md, new_8_7.md and new_8_9.md).

Severity scale: fatal (result false or unsupported and load-bearing), major (wrong statement or proof gap that changes a claim), minor (local error, imprecise constant, mislabelled status, missing qualifier), cosmetic (wording, units, presentation, additions).

## 1. Re-run status

Every script cited by the chapter was re-run one at a time from /tmp (not from the script directory) with the memory guard `(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)`. Outputs are saved next to the scripts as ref_out_*.txt and compared with the theorist's out_*.txt:

| script | result of re-run |
|---|---|
| t8_twogrid_exact.py | identical apart from timings and ARPACK round-off (sparse Lanczos vs closed form: up to 3.4e-15 instead of 2.0e-15) |
| t8_twogrid_bounds.py | identical apart from round-off-level digits |
| t8_speedup_defs.py | byte-identical |
| t8_wcycle_scaling.py | identical apart from timings (85 s) |
| t8_xi100_krylov.py | identical apart from timings |
| t8_warmstart.py | identical apart from timings |
| t8_pyramid_fiedler.py | identical |
| t8_pyramid_hybrid.py | identical |
| t8_continuum_sympy.py | identical |
| t8_continuum_lattice.py | identical |

Every number quoted in the draft was found in these outputs, except the items listed as findings below (F3, F5, F11, F17).

New adversarial script: ../scripts/T8/t8_referee_checks.py (output out_referee_checks.txt, total runtime about 9 s). Key outputs:

1. Cor 8.6 on 0 < delta <= 1/omega - 2 sqrt2 = 4.3144 (320 values): max(rho_inf - B1) = 5.6e-17 and sup B1 = 0.500937. The coarser B2 = (1+(1-omega lam_max)^4)/2 reaches 0.512293 at the right end. Outside the range: delta = 5/6/8 gives rho_inf = 0.0586/0.1595/0.6917 against B1 = 0.0333/0.0801/0.3459, so the bound fails.
2. Davis-Kahan applied to K directly (27 drift cases: random, coherent and staggered drifts, L = 8/12/16). eps_K/(4 max||dU||) = 0.69-0.72. The a-priori bound holds in all 24 applicable cases; in the other 3 cases eps_K >= Delta_g. For the extremal rank-2 perturbation, sinTheta/bound = 0.9999 at e = 1e-4 Delta_g, so the constant is sharp. Delta_g/8 = 4.74e-2, 2.28e-2, 1.32e-2, 3.38e-3, 8.50e-4, 2.13e-4 for L = 8/12/16/32/64/128, i.e. (3.03-3.49)/L^2.
3. One-step tanTheta bound for filtered subspace iteration, over 3000 random SPD matrices with random polynomials and Chebyshev filters: max ratio 0.983. For the extremal X the ratio is 1.000000000000.
4. Hybrid-cell Gershgorin bound for lambda_max, over 144 configurations: 0 violations. Examples: eta = 0.5, s_mu = 1 gives 8.984 <= 10.75 <= 11; eta = 0.5, s_mu = 0.25 with horizontal slot-1 edges gives 33.73 <= 36 <= 36.
5. Aggregation identity P_agg^T Delta_M P_agg = Delta_{M/2}/2 holds exactly (difference 0) for M = 4, 6, 8, 16, 32. The coarse operators of the ideal hierarchy agree with delta + 2^{-z} Delta/sqrt2 (x) I_2 to <= 1.9e-14 (L = 32 and 64, all levels).
6. Extended sympy scaling family: {p_V: p_k+2, p_beta: p_k-2, p_chi: p_k+1, p_eta: -p_k, p_m: p_k+2, p_mu: p_k}. The pyramid matter coefficient is proportional to 4^z e^{-2 alpha z}, which is z-independent iff alpha = ln 2. At alpha_tau = ln 2, lambda_2 L^2 = 1.879/1.848/1.840/1.838/1.837 for L = 8-128, all inside the Thm 8.16(ii) bounds; a flat L x L lattice gives about 9.87.

## 2. Findings

Each finding gives its location in the draft, the issue, and the fix applied in chapter_final.md.

F1 [minor] Prop 8.3, work formula units. The displayed formula divides by nnz(A_0), so it gives fine-matvec equivalents: 54.6-89.6 for uniform pi at L = 8-64. The next sentence says "W_W = 6.66-10.93 fine-level visits". Both numbers are right, since one fine-level visit is 5 nnz(A_0) + 2 nnz(P_0) = 8.2 matvecs in the generic model, but the formula and the sentence use different units. Fix: the sentence now gives both units and the conversion; P_0 has 8 nnz/row.

F2 [minor] Prop 8.3 and its replacement text, canonical accounting applied to v1.1 data. The canonical sparse work model (5-point x I_2 coarse operators) applies only to a hierarchy built from the exact ground space in the canonical basis. The Table 4 runs of v1.1 used a random, eigenvector-free setup with a generic block-QR basis, which gives dense 8x8 coarse blocks. Applying the canonical model to the measured rho_W of v1.1 is therefore a hypothetical best case. Fix: the text says so, and the replacement wording quotes the generic figures (uniform 4-11x, scrambled 14-29x) as the ones that apply; the canonical 21-40x is labelled as a hypothetical implementation.

F3 [minor] Cor 8.6 and its replacement text say "for all L and delta". The hypothesis omega(delta + 2 sqrt2) <= 1 restricts the range to 0 < delta <= 1/omega - 2 sqrt2 = 4.3144 for omega = 0.14. Outside the range the bound is false: delta = 8 gives rho_inf = 0.692 > 0.5009, and delta = 5 gives rho_inf = 0.0586 > B1 = 0.0333. Moreover, the expression quoted in the replacement text, (1 + (1 - omega lam_max)^{2nu})/2, equals 0.5009 only as delta -> 0 and reaches 0.5123 at the right end of the range. The sharper B1 = (rho_bare + (1 - omega lam_max)^{2nu})/2, which the proof actually yields, is convex in delta. Its supremum is the larger endpoint value: 0.500937 at the left end, and (2 sqrt2 omega)^{2nu} = 0.0246 at the right end. Fix: the delta range is stated, B1 is quoted, the endpoint and convexity argument is added to the proof, and the referee numerics are added.

F4 [cosmetic] Lemma 8.4 uses theta without defining it. From the proof, theta is half the coarse momentum: the coarse momentum is 2 theta, with theta in (2 pi/L) Z^2. Fix: theta is now defined.

F5 [cosmetic] Remark 8.8 and Thm 8.5 numerics. The re-run gives a generic-basis coarse operator with 39.4-39.7 nnz/row (random basis), against 39.4-39.6 in the draft. The Lanczos-vs-closed-form differences are up to 3.4e-15, against 2.0e-15 in the draft. Numbers at round-off level change from run to run with the ARPACK random start. Fix: these are reported as round-off-level values, and the chapter intro notes the run-to-run variation.

F6 [minor] Prop 8.13 (xi = 100 work comparison), wording and status.
- (i) "4.00x is reproducible only with canonical accounting at L ~ 32" overclaims. v2.0 gives neither L, nor the cost model, nor the coarse smoother, and only three cost models and one coarse smoother were tested. The V5 audit, with a Jacobi-0.5 coarse smoother, obtained uniform 0.73-1.45x and scrambled 1.6-3.1x.
- (ii) The proposition consists of measured iteration and operation counts, so its honest status is 【数值支持，未证明】, not 【v2.0 原陈述有误，已更正】. What needs correcting is the implied superiority ("beats the oracle Chebyshev"): unpreconditioned CG, which uses no spectral information, beats the stand-alone W-cycle for L <= 128 (canonical) and for all tested L (generic).

Fix: the statement is marked underdetermined with the tested readings, the V5 values are added, the replacement text is prefixed with the reading used, and the status is changed to 【数值支持，未证明】 with an explanation.

F7 [major] Section 8.5 and the summary table declare v2.0's "warm start fixes the L = 64 stall" false. That verdict is not established.
- v2.0 §10.1 does not define the stall. The most likely meaning is the cold-start Chebyshev setup at L = 64 (cf. v1.1 Remark 4.7, which needs lambda_lo = 0.016 and a filter of degree O(L)).
- Thm 8.14(iv) itself shows that a warm start keeps the per-sweep factor gamma but replaces tanTheta_cold by tanTheta_warm.
- The re-run shows exactly such savings at L = 64. With the fixed filter interval the sweep count drops from 38 to 9 at eps = 0.002, and from 57 to 41 at eps = 0.04.

So a warm start can remove a cold-setup stall when the drift angle is close to the tolerance (reading a). It cannot change a per-sweep rate that degrades with L (reading b). Fix: a remark presents the two readings with their mathematical consequences. Prop 8.23 gains item 7 (【需作者补充定义】: define the stall, the drift and the tolerance). The summary-table row and the replacement texts are rewritten as conditional statements.

F8 [minor] Thm 8.14(ii), constant and logic.
- Shifting K_j to A_j doubles the perturbation constant for no reason. Eigenvectors are shift-invariant, so Davis-Kahan can be applied to K_1 - K_0 directly. Then eps_K <= 4 max||dU_e|| (block Schur test), and the sufficient condition becomes max||dU_e|| < Delta_g/8 ~ 3.49/L^2, instead of Delta_g/16 ~ 1.745/L^2.
- The draft says the hypothesis "requires" the per-link condition. In fact the per-link condition is only sufficient for the Davis-Kahan hypothesis.

The L^-2 scaling of the guaranteed admissible drift is unchanged. Fix: the theorem is restated for K_j, eps_K is used in (i) and (iv), the A-form is kept as the weaker variant, and "requires" becomes "suffices". Referee numerics: K-form checks, plus an extremal perturbation showing the constant is sharp.

F9 [minor] Thm 8.14(iii) cites the subspace-iteration tanTheta bound as （文献待核）. The bound has a short proof: tanTheta(Y, W) = ||(W_perp^T Y)(W^T Y)^{-1}|| is basis-independent and equals the tangent of the largest principal angle for orthonormal Y; then apply p(A) on the two invariant subspaces. That proof is now included. The hypothesis "W^T X_0 invertible", needed for tanTheta to be finite, was missing and is added. With these, Thm 8.14 is fully proved apart from the Davis-Kahan sinTheta theorem (Davis & Kahan 1970, SIAM J. Numer. Anal. 7:1-46). Fix: the status is changed to 【已证明】, with a note that the corrected statement is v1.1 Thm 6.14(3)/C.12 (volume independence). v2.0's 3.6x-12.2x is undefined, not refuted.

F10 [minor] Thm 8.14(iii), fixed-interval rate. "1 - gamma_fixed = Theta(m Delta_g)" holds for fixed m with m * theta >~ 1 as L -> infinity, where theta = arccosh y_{k+1} ~ 0.28 (so m >~ 4). This follows from T_m'/T_m = m tanh(m theta)/sinh theta. For small m it is Theta(m^2 Delta_g). Fix: the qualifier is added to the theorem, and "(m >~ 4)" to the §6 replacement text.

F11 [minor] Prop 8.19 (Thm 4.8(2) scope).
- The draft lists "pi L=64: 0.439/0.440" as outside the claimed rho_2G range 0.44-0.49, but 0.440 is inside.
- v1.1 Thm 4.8(2) writes "≈", so 0.436, 0.439, 0.535, 0.692, 65.8x and 143.6x are rounding-level deviations. The substantive violations are DW L=32 (rho_W 0.761, 48.8x), uniform pi L=32 (rho_2G 0.528), the L=8 rows (rho_2G 0.374-0.397, rho_W 0.447) and the low end of the flat row.
- Table 4 reports the flat row as a range over L = 8-64, so attributing its minima to L = 8 is an inference.

Fix: substantive and rounding-level deviations are separated, and the inference is flagged.

F12 [minor] Prop 8.3 numerics, Table 11 baseline. The draft concludes that "Table 11's baseline is not Table 4's baseline" because the bare counts (pi family 1956, flat family 2759-2765, Haar 2412) differ from ln(1e-6)/ln rho_bare = 2465. Table 11 states neither its stopping norm nor its initial guess, so this only makes a different baseline very likely. Fix: the wording now says "很可能不是同一基线，须由作者注明", with per-family counts. The same wording is used in Prop 8.23 item 6.

F13 [cosmetic] Prop 8.3 table, the row for rho_W = 0.4636. The comparison value 0.4638 (ideal hierarchy, L = 8, cold start) is for the scaled coarse smoother; the plain smoother gives 0.5689. Fix: annotated in the table and in Prop 8.23 item 4.

F14 [cosmetic] Prop 8.7(i), "equality is attained as delta -> 0". For delta > 0 the supremum is strictly below 1/(2 sqrt2) and only tends to it, so equality is never attained. Fix: wording corrected.

F15 [cosmetic, addition] Prop 8.12 proof. Part (ii), the W-cycle level dependence, stays numerical, and the status 【数值支持，未证明】 is correct. A rigorous partial mechanism is now added: the exact aggregation identity P_agg^T Delta_M P_agg = Delta_{M/2}/2, hence A_z = delta + 2^{-z} Delta_{L/2^z}/sqrt2 (x) I_2. This shows that piecewise-constant prolongation doubles the coarse energy of smooth errors. The text states that this is not a proof of (ii). Referee numerics: difference 0, spectra <= 1.9e-14.

F16 [minor] Thm 8.14(iii)/(iv), filter hypothesis and sweep count.
- The draft requires a <= lambda_{k+1}(A_1) for the Chebyshev interval [a, lam_max]. This contradicts the fixed-interval case treated in the next bullet, a = 0.12 > lambda_{k+1} for L >= 16. The tanTheta bound holds for any polynomial that is nonzero on the low eigenvalues; for a Chebyshev filter, gamma < 1 needs lambda_k < a.
- In (iv), the sweep count j(tau) is an upper bound obtained from (iii), not the exact count.

Fix: the condition is replaced by lambda_k(A_1) < a < lambda_max (oracle a = lambda_{k+1}, v1.1 fixed a = 0.12), and "所需的扫描数为" becomes "所需的扫描数至多为".

F17 [cosmetic] Thm 8.14 numerics (A). The list of admissible drifts omitted L = 16, which t8_warmstart.py prints as 6.60e-3 in the A-form. Fix: added, now with both the K-form and the A-form lists.

F18 [minor] Thm 8.16 replacement text: "the relaxation time of the second-order flow is Theta(L^{alpha_tau/ln2})". This holds only if the damping matrix is proportional to M (alpha_gamma = -2 alpha_tau in v2.0 §2.2) and tuned to 2 sqrt(lambda_2); with fixed damping it is Theta(L^{2 alpha_tau/ln2}), cf. Remark 8.17(3) for alpha = 0. Fix: the qualifier is added.

F19 [cosmetic] Prop 8.18, energy convention. The draft writes the cell energy as a_P ||y - Bx||^2. v2.0 writes (c^2/2) w_perp ||.||^2, with total energy (1/2) u^T K u. This affects only constants. Fix: the cell energy is now (1/2) a_P ||.||^2 with c = 1, and the proof defines E_1 := sum_P a_P ||y_P - (Bx)_P||^2 and uses u^T K u >= x^T K_0 x + E_1 explicitly.

F20 [minor] Prop 8.18 asserts "lambda_max remains O(1)" for the hybrid cell without proof. Fix: new item (d), lambda_max(M^{-1}K) <= max((8 + 6 eta) w0/tau0^2, (2 eta + 8h) w0/(s_mu tau0^2)), with a Gershgorin proof. Referee check: 144 configurations, 0 violations, bound attained in the slot-1-dominated case. The replacement text now includes "λ_max = O(1)".

F21 [minor] Prop 8.18, mem sector. v2.0 defines the subordinate slot as y = B Psi(x) (saturating), so "lambda_2 = ell_0 always holds" is true only for the linearisation in the linear region of Psi_{R_z}. Fix: qualifier added; the saturated regime is stated to be out of scope.

F22 [minor, addition] Remark 8.17, new item (4). By Thm 8.16(ii), alpha_tau = ln 2 (m(z) ~ 16^z) gives lambda_2 = Theta(L^-2). This is no better than a flat L x L lattice: lambda_2 L^2 ~ 1.84 against ~ 9.87. Under v2.0's w ~ 4^z it is exactly the mass scaling that makes the level-wise matter equations consistent (Prop 8.22(iii)). In that parametrisation, level consistency and the spectral acceleration of the pyramid cannot both hold. Numerically checked (referee script, item 6).

F23 [minor] Thm 8.21, replacement block for v1.1 Thm 3.9. The draft states "the link flow (3.12) approximates (3.22') with O(a) error". This overclaims:
- what is proved is leading-order consistency of the right-hand side for smooth fields;
- the O(a) rate is a numerical observation (relative l2 error ~ a^1.00 in D = 2 and a^1.14 in D = 3);
- convergence of solution trajectories needs a stability argument that is not given.

Fix: the wording now covers exactly these three points. The Yang-Mills gradient-flow reference is completed as Lüscher 2010, JHEP 08 (2010) 071. The site-potential and chiral-flux scalings are added to the replacement theorem.

F24 [minor] Prop 8.22(i), "if and only if" incomplete. The scaling family must also fix the site potential (p_V = p_k + 2) and the chiral flux term (p_chi = p_k + 1) of (3.21); otherwise the matter equation is not a-independent. At p_k = -2 this gives p_V = 0 and p_chi = -1, i.e. v1.1's kappa~/(2a). Fix: (i) is restated with p_V and p_chi under "power-law scaling", with a proof line and a sympy check in the referee script.

F25 [minor] Prop 8.22(iii) and its replacement text. "beta_comp(z) a_z^2/k(z) z-independent" is necessary, not sufficient. Full consistency of the link flow also needs eta_U(z) k(z) and mu_U(z)/k(z) to be z-independent. Consistency of the level-wise matter equations needs k(z) a_z^2/m(z) ~ 4^z e^{-2 alpha_tau z} to be z-independent, i.e. alpha_tau = ln 2. Fix: the statement, the proof and the replacement text are updated, with a cross-reference to Thm 8.16(ii).

F26 [cosmetic] Thm 8.21 numerics. The cosine -0.948 between the lattice flow and the printed (3.22) is computed after filling the printed "..." with an anchor-mass term of the same sign as in (3.22'). Fix: flagged as indicative only.

F27 [cosmetic] Presentation.
- Script references are normalised to scripts/T8/<file>.py.
- The intro mentions the referee script and the ARPACK round-off variation.
- The Xu-Zikatanov reference is completed (J. Amer. Math. Soc. 15 (2002) 573-597).

## 3. Status labels after review

| result | draft label | final label |
|---|---|---|
| Prop 8.3 | 【v2.0 原陈述有误，已更正】 | unchanged |
| Lemma 8.4, Thm 8.5, Cor 8.6, Prop 8.7, Thm 8.9, Lemma 8.10 | 【已证明】 | unchanged (Cor 8.6 now with its delta range) |
| Prop 8.12 | 【数值支持，未证明】 | unchanged (mechanism added) |
| Prop 8.13 | 【v2.0 原陈述有误，已更正】 | 【数值支持，未证明】 (F6) |
| Thm 8.14 | 【v2.0 原陈述有误，已更正】 (v2.0 warm-start wording declared refuted; tanTheta bound uncited) | 【已证明】; the corrected item is v1.1 Thm 6.14(3)/C.12, the v2.0 numbers are undefined (Prop 8.23) (F7, F9) |
| Thm 8.16 | 【v2.0 原陈述有误，已更正】 | unchanged (theorem proved; v2.0 wording corrected) |
| Prop 8.18 | 【已证明】 | unchanged, item (d) added with proof (F20) |
| Prop 8.19 | 【已证明】 | unchanged, content corrected (F11) |
| Thm 8.21, Prop 8.22 | 【已证明】 | unchanged, statements corrected (F23-F25) |
| Prop 8.23 | 【需作者补充定义】 | unchanged, item 7 added (F7) |

## 4. Summary

Verdict: major_fixes_applied.

The mathematical core of the chapter is correct and was checked line by line:
- the closed-form two-grid factor and the bound <= 0.5009, now with its delta range;
- the D14 lower bound rho >= 2 rho_bare - 1 for block-rank <= d_h coarse spaces;
- rho_W >= rho_TG;
- the Davis-Kahan and Chebyshev refresh theorem;
- the trichotomy for the volume-matched pyramid and the hybrid-cell bounds;
- the corrected gauge flow (3.22') and the scaling family.

The adversarial optimisations found no counterexample inside the stated hypotheses. The margins are at round-off level wherever the bounds are sharp. Every bound fails as expected once its hypotheses are violated (Cor 8.6 outside its delta range; the Davis-Kahan bound once eps_K >= Delta_g).

The one major problem is F7: the draft declared a v2.0 claim (the warm start "fixes the L = 64 stall") false, although the claim is undefined and the chapter's own data support one natural reading of it. The minor findings are:
- missing ranges and qualifiers (F3, F10, F16, F18, F21);
- statements stronger than their evidence (F6, F12, F23);
- incomplete "iff" or necessary-only conditions (F24, F25);
- an unproved O(1) claim (F20);
- a misclassified table entry (F11).

All are fixed in chapter_final.md.

Remaining open (author input or new mathematics needed):
- the source of 83.6x;
- the 1.41x wall-clock ratio;
- the definitions behind the warm-start 3.6x-12.2x, rho_W = 0.4636 and the "L = 64 stall";
- the definition of xi;
- the bare solver and stopping rule of Table 11;
- a proof of the W-cycle level dependence in the critical regime;
- the conjectured limit lambda_2 Z^2 -> eta pi^2/4;
- the O(a) rate and trajectory convergence for the gauge flow;
- the single-run status of the DW, rough and Haar rows;
- whether the level dependence of beta_comp(z) in v2.0 is an intended design choice.
