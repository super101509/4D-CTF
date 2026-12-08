> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 1 (task T1) - memory lock, all-direction lock theorem, two-sided Delta4 bounds

Review ids covered: A03, C12, the lock part of F29 (plus the parts of G33 and C13 that the chapter repairs).
v2.0 locations: §4.1, §4.2 item 2 (with the eps_4 definition in item 1), §9 IF1, §10.2 item 4, D.3(1), §3.1 items 2-3, §2.2.

All files named below are in the T1 working directory (the directory that holds this report).

- Draft reviewed: `chapter_draft.md` (left unchanged)
- Corrected chapter: `chapter_final.md` (314 lines)
- Scripts: `*.py`; logs in `out_*.txt`

## 1. Verdict: major fixes applied

The analytic core is sound. I checked every step of Theorem 1.5 (radial force R >= g on [0, pi/2], any d >= 2, any unit direction, repeated angles and kernels allowed), Lemma 1.6, Corollary 1.7, the lock Theorem 1.8, the Hessian bound of Proposition 1.9, Theorem 1.10, Corollaries 1.11-1.13, Theorems 1.15-1.16 (a)-(d), Proposition 1.17 and Proposition 1.22, and found no logical error. All lock constants agree with an independent 40-digit recomputation.

One major problem, with a second major consequence, concerned the off-manifold transport constant eps_4 (Lemma 1.18 to Proposition 1.21):
- The draft recommended a factor-2 loose eta_perp.
- It attributed v2.0's s_exit,conv = 0.454379 to d = 4, which is outside the architecture.
- It declared v2.0's two numbers mutually inconsistent.
- Its IF1 caveat used the wrong threshold.

The sharp, attained bound ||X - Q||_F <= 1 - sqrt(1 - delta), together with M_delta = sqrt(1 + delta), reproduces v2.0's 0.454379 exactly at d_m = 16. Under it, IF1 holds for d_m <= 16. I rewrote Lemma 1.18, Corollary 1.19, Propositions 1.20-1.21 and the §4.2/IF1 replacement texts.

I also fixed a set of minor issues: a scope error in a decoding claim, a misclassified epsilon, overstated wording in the replacement texts, a citation, a reference numbering, and a description of v2.0's vertical RG term. Some cosmetic items were also fixed.

To support the decoding claims, I added one new proved result, Theorem 1.16(e): a tight chordal decoding radius sqrt(4 - 2 sqrt2) = 1.0824.

## 2. What was checked, and how

Proofs: line by line. Particular attention went to:
- the eps_mem convention: the torque bound ||grad E_s||_F <= eps mu/sqrt2 is Lemma 1.4 and equals v1.1 (3.25);
- d = 2 and s = 0 (r = 0 in the comparison argument);
- the domain phi <= pi/2;
- the order of quantifiers in the lock theorem: the budget must hold pointwise in time, with a uniform eps;
- the four-step order in the entry lemma.

Theorist scripts: each one re-run on its own with `OMP_NUM_THREADS=1 python3 -I`. All six reproduce their saved logs exactly:
- `T1_constants.py`: about 1 s. Its §5 was revised by me; the revised log is `out_constants.txt`.
- `T1_radial_adversarial.py`: about 9 s.
- `T1_proof_steps.py`
- `T1_delta4.py`
- `T1_lock_dynamics.py`: about 40 s.
- `T1lib.py`: helpers only.

Independent script `T1_referee_checks.py`. It does not import `T1lib`; it uses its own eigh-based exponential, its own Hessian and its own constants. Runtime is 106-140 s.
- R1: all constants at 40 digits, including the sharp and loose eps_4 readings.
- R2: R - g, adversarial search for d = 2..9, plus the failure outside the domain.
- R3: Hessian lower bound and the cos(4 phi) profile.
- R4: sharp transport lemma.
- R5: entry lemma near its 45-degree boundary.
- R6: chordal decoding radius.
- R7: direct decoding of X under the sharp defect threshold.

Sources read: v2.0 outline (§2.2 line 54, §3.1, §4.1, §4.2, §9, §10.2, D.3); verdicts V3 (A03, C12, C13, E22, G33, F29); reader notes C (Theorem 3.14 numbering, A.7); audit V1-V4; the independent verification notes on §4.2. Those notes agree with the sharp eps_4 reading and with the d = 16 attribution.

Reference numbers, all reproduced:
- phi_opt = 21.6285904229 deg; s_opt = 0.5338516409; eps_prov = 0.4896049605
- phi_crit = 40.0194251721 deg; s_crit = 0.9877867850
- chord slope 1.0903722063; sqrt2 g(pi/8) = 0.4885344925
- Delta4 <= 0.960 gives d_F <= 0.9683392; Delta4 <= 0.413 gives d_F <= 0.4935273 (19.995 deg)
- 0.493649 corresponds to Delta4 = 0.4131694
- inf of Delta4 over phi >= 45 deg is exactly 1

## 3. Verified as correct (kept, at most re-worded)

- **Theorem 1.5.** Steps 1-4 are correct, including the kernel component z_b and the angle bound alpha_b <= min(phi, s sigma_b). Independent R2 gives min(R - g) >= 0 for d = 2..9; at d = 2, phi = 0.02 the margin is 3.02e-9 = (2 sqrt2/3) phi^5. At phi = 3.0, outside the domain, the bound fails for d = 4, 6, 8 (-0.187, -0.388, -0.546). The replacement of v2.0's "unconditional" by the explicit range phi <= pi/2 is therefore necessary.
- **Lemma 1.6 / Corollary 1.7.** The k'' formula is confirmed symbolically. Concavity on [0, pi/4], negativity on [pi/4, pi/2], and the tangent and chord bounds eps/sqrt2 <= s_- <= 1.0903722063 eps all hold. v2.0's phi_crit = 40.0192 deg is indeed wrong (40.0194 deg).
- **Theorem 1.8.**
  - The comparison argument is correct, including absolute continuity of r, the point r = 0, and the bootstrap T* = infinity.
  - Forward invariance holds for every ball radius in (s_-, s_+) and for s_- itself.
  - Remark 1.8.1 states the limits honestly: continuous time, deterministic, budget pointwise in time, no Langevin noise.
- **Proposition 1.9.** Each of (i)-(iii) is correct. In (i), the maximisation under the orthogonality constraint gives 2c(1 - c)|w|^2. R3 checks:
  - finite-difference check of the Hessian form: 3.73e-7;
  - adversarial lambda_min - cos(4 phi) >= -1.1e-15;
  - adversarial lambda_min - H_lb >= +2.879e-4.

  The provable convexity radius 0.535907 contains B(P, s_opt).
- **Theorem 1.10.**
  - (a), (b) and (d) are correct. eps_uniq = 0.4770508217 is the unique root.
  - The PL inequality follows from strong geodesic convexity on the forward-invariant ball.
  - The convexity method reaches at most eps = 0.480293, even with the exact cos(4 phi) bound.
- **Corollaries 1.11 and 1.12.** Both are correct, using bi-invariance for the write step and monotonicity of the comparison flow.
- **Corollary 1.13.** Correct: |Psi_R| < R and Lemma 1.4. This closes the lock part of F29 for horizontal links.
- **Theorem 1.15.**
  - The column bound, trace identity, subadditivity of 1 - cos sqrt(t) and concavity of h on [0, 1 - 1/sqrt6] are all correct.
  - The refined bound Delta4 >= N_eff sin^2(2 theta_max) is correct.
- **Theorem 1.16 (a)-(d).** The four-step order is correct; R5 found 0 failures in 6519 near-boundary cases. The infimum 1 is attained at the 45-degree coordinate rotation, so v2.0's 1.000071 is an unconverged optimisation.
- **Proposition 1.17.** Correct and strict for Q != P; the ratio Delta4/d_F^2 has supremum 2 only as d_F -> 0.
- **Proposition 1.22.** The s^4 coefficient Q_4 <= 4/3 is re-derived, with equality only for a coordinate plane.
- **Status labels.** Conjectures 1.23 and 1.24 are correctly labelled as numerically supported and unproved. Proposition 1.14 and Proposition 1.21 are correctly labelled as needing author definitions.

## 4. Findings

| # | Severity | Location | Issue | Fix applied |
|:--|:--|:--|:--|:--|
| 1 | major | Lemma 1.18, Prop. 1.21, Prop. 1.20 rows, §4.2 replacement text | The draft defines eps_4 with eta_perp := ||X^T X - I||_F. This is valid but loose by a factor of 2; the exact supremum of ‖X−Q‖_F is 1 − sqrt(1 − delta). In Prop. 1.21 the draft reconstructs v2.0's 0.454379 as 4 sqrt(d) delta at d = 4, "not in d_m in {6, 8, 16}", and calls the 0.454379 and 0.493649 numbers mutually incompatible. With the sharp eta_perp(delta) = 1 - sqrt(1 - delta) and M_delta = sqrt(1 + delta) >= ‖X‖_2, eps_4(16, 1e-5) = 8.00008e-5 and s_exit,conv = 0.4543787. This reproduces v2.0's 0.454379 to all six digits at d_m = 16. 0.493649 is simply a looser valid bound. | Lemma 1.18 rewritten in sharp form, with a proof via convexity of f(x) = 1 - sqrt(1 - x); tightness for one singular value sqrt(1 - delta); M_X <= sqrt(1 + delta). eps_4 values: 4.899e-5 (d=6), 5.657e-5 (d=8), 8.000e-5 (d=16). Prop. 1.21 rewritten: still "needs author definition", now reconstructing v2.0's numbers. Added a warning that eta = delta/2 combined with M = max\|X_ab\| is invalid (ratio 1/(1 - e/2) at X = (1 - e)P). Verified by R1 and R4: max ratio 0.999912; ‖X−Q‖_F / eta_perp up to 1.000000001, which is rounding on the equality family. |
| 2 | major | §4.2 replacement text (IF1 caveat), Prop. 1.20 IF1 row, Cor. 1.19(iii) | The IF1 caveat "(requires eps_4 < 1.76e-4)" is the theta_max < 20 deg tolerance. Certifying IF1's d_F < 0.4936 needs eps_4 < sin^2(0.4936 sqrt2) - 0.413 = 1.011786e-4. Under the draft's own recommended eps_4 (4 sqrt(d) delta), d_m = 8 and 16 give 1.13e-4 and 1.6e-4, so the d_F conjunct of IF1 is not certified. This contradicts the draft's table entry "IF1 correct". | Two tolerances are now stated separately (d_F: 1.0117e-4; theta: 1.7591e-4). Under the sharp eps_4 with d_m <= 16 and delta_inv = 1e-5, the certificate is d_F <= 0.4935848 and theta_max <= 19.99721 deg, so both conjuncts hold. Replacement texts updated. |
| 3 | minor | Prop. 1.20 (0.493649 row) | The draft marked 0.493649 as merely "needs definition". The bound is valid for any eps_4 <= 1.694e-4, but it is loose. Because 0.493649 > 0.4936, it cannot support IF1's d_F < 0.4936. | Row now reads "valid upper bound but loose; replace by 0.493585 (d_m <= 16)". |
| 4 | minor | Cor. 1.12 (decoding claim), Thm. 1.8(c) | "The decoded sequence always equals the target sequence" was justified through Thm. 1.8(c). That result covered argmax and Hungarian decoding only for r < 1/sqrt2, but Cor. 1.12 allows r* + delta up to s_+(eps), which is about 0.98. | Added Thm. 1.16(e), new and proved: for any Q in SO(d) and P in B_d^+, ‖Q−P‖_F < sqrt(4 - 2 sqrt2) = 1.0823922 implies that column argmax and Hungarian decoding return P. Proof: det(S_b P^T Q) = -1 gives 2(1 - M_bb) <= ‖Q−P‖_F^2/2. The bound is tight at the 45-degree rotation. Since s_crit < 1.0824, Thm. 1.8(c) and Cor. 1.12 now cover all three decoders throughout the lock regime. Checked by R6: 0 failures in 20000 samples, adversarial margin 1.17e-3 at chord 0.999 x 1.0824, tie at 45 deg. |
| 5 | minor | Thm. 1.10 numerics, Conj. 1.24 | eps = 0.477 is listed as "beyond the proved range". Since eps_uniq = 0.4770508 > 0.477, it lies inside the proved uniqueness range. | Only eps = 0.48 and 0.489 are cited as evidence for Conj. 1.24; 0.477 is kept as a control. |
| 6 | minor | §1.7 review status | "The sharp threshold 1/2 is equivalent to Conjecture 1.23" overstates. The conjecture implies it, and in fact its phi = pi/8 case, v1.1 (3.27), suffices via A.7(3). No converse is shown. | Re-worded as "follows from (3.27), a special case of Conj. 1.23; the converse is unproved". |
| 7 | minor | §1.7 recommended abstract wording | The draft says "the link never leaves the ball of radius s_opt" without the admission hypothesis d_F(U(0), P) <= s_opt; without it the claim is false. The coordinate-plane threshold 1/2 is stated without the invariant-plane qualifier. The draft also says "equivalent to" and "steady-state offset". | Added the admission hypothesis, the invariant-plane qualifier and "follows from (3.27)"; "steady-state" replaced by "asymptotic offset (limsup)". |
| 8 | minor | Thm. 1.8 v2.0 replacement text | "Equilibria exist and all satisfy d_F(U_eq, P) <= s_-(eps)" is false globally: there are equilibria near other crystal points and saddles. Thm. 1.10(a) only covers B(P, s_+(eps)). | Restricted to equilibria inside B(P, s_+(eps)). Decoder statement extended to column argmax. |
| 9 | minor | Prop. 1.14 | The draft says v2.0 "does not write the saturated mem vertical term". In fact v2.0 §3.1 item 3 states in words that Psi_{R_{z_c}} acts on parent and child nodes and that Scheme 5A tracks phi_P^(1),mem exactly, and §2.2 gives w_perp(z) proportional to 4^z. The draft also misses the consequences. | Rewritten, keeping the label "needs author definition". Under the natural reading the Slot-0 budget is c^2 w_perp0 R_0^2/mu, independent of z. A joint sufficient lock condition is c^2 max(w_0, w_perp0) R_0^2 < eps_prov mu. D.3(1)'s vertical 0.0088 needs w_perp0 <= w_0. Open author items listed: explicit mem E_RG^perp, w_perp0 vs w_0, whether vertical links enter E_disc^mem, and the discrete 5A tracking error. |
| 10 | minor | Cor. 1.19(iii)-(iv) | (iii) and (iv) use the polar factor Q but do not repeat det X > 0 and delta < 1. Only (i) had det X > 0. | Standing hypotheses (det X > 0, delta <= delta_inv < 1) moved into the corollary preamble. (iii) now invokes Thm. 1.16(c) to obtain phi < pi/4 before Thm. 1.15(c)(d). |
| 11 | minor | Cor. 1.19(i) | The direct-decoding condition was stated as ‖X^T X − I‖_F < 0.014145. This is valid but conservative by a factor of 2 once Lemma 1.18 is sharp. | Condition replaced by delta < 1 - (1 - gamma)^2 = 0.0280899, where gamma = (sqrt0.52 - sqrt0.48)/2. R7 finds 0 mismatches in 5198 adversarial constructions at 0.999 times the threshold. |
| 12 | minor | Thm. 1.10(c) | The citation pairs Łojasiewicz 1963 with Absil-Mahony-Andrews 2005. The latter is about the convergence of discrete descent iterates, stated in R^n. It is not the standard reference for continuous gradient-flow trajectories on a compact analytic manifold. | Cited the gradient inequality (Łojasiewicz 1963) and trajectory convergence (Łojasiewicz 1984); the precise reference for compact analytic Riemannian manifolds is marked "（文献待核）" (reference to be checked). |
| 13 | minor | Prop. 1.9 v2.0 suggestion; §1.7 status | The chapter claims to correct G33 but omits G33's attached slip. In v1.1 Thm. 6.8 item 3, ‖R_theta − rho(g)‖_F < 2 sin(pi/8) ≈ 0.765 should be d_F < sqrt2 pi/8 = 0.5554; a single-plane pi/8 rotation has ‖R − I‖_F = 2 sqrt2 sin(pi/16) = 0.5518. | Added to the v2.0 suggestion and to the status list. |
| 14 | minor | §1.7 status (C13) | "C13 closed" omits that Cor. 1.12 is a continuous-time result. | "Closed in continuous time; the discrete realisation is in chapter 2." Same sentence added after Cor. 1.12. |
| 15 | minor | Prop. 1.21 | The claim that v2.0 leaves the norm of delta_perp unspecified is too strong. In §4.2 item 1, delta_perp(T_2) <= ‖A‖_F^4/(8 sqrt2) and delta_2(T_2) <= ‖A‖_F^4/16 are consistent only with the Frobenius and spectral norms respectively. | Re-worded: the norm can be inferred from context but is not defined explicitly. |
| 16 | cosmetic | Def. 1.3, §1.7 | "Thm 3.14(3)" is ambiguous because v1.1's lists start with an empty item. The torque bound and the coordinate-plane threshold are logical Part 2 (PDF rendered item 3; proof A.7(2)). Logical Part 3 is the general-direction extension. | Explicit wording: "v1.1 Thm 3.14 Part 2 (logical numbering; rendered item 3; proof A.7(2))". |
| 17 | cosmetic | Cor. 1.11 v2.0 text, Cor. 1.19(ii) | The travel-time upper bound 2.7633/(eta mu) is rounded down. The exact values are 2.763304 (to 0.4544227) and 2.763435 (to the d_m = 16 exit radius 0.4543787). | v2.0 text now uses <= 2.7635. The corollary gives 2.7633041 and <= 2.7634351. |
| 18 | cosmetic | Thm. 1.15(d) | N_eff = (d - tr M)/(2(1 - cos theta_max)) is 0/0 when theta_max = 0. | Hypothesis changed to 0 < theta_max <= pi/4. |
| 19 | cosmetic | Lemma 1.2(c) proof | `\begin{psmallmatrix}` needs mathtools and is not rendered by common Markdown math engines. | Replaced by `\left(\begin{smallmatrix}...\end{smallmatrix}\right)`. |
| 20 | cosmetic | Def. 1.3 | A stray end-of-proof mark (∎) after a definition with no proof. | Removed. |
| 21 | cosmetic | Remark 1.8.1(2) | "Numerically the lock persists up to eps < 1/2" overstates what was tested. | Now states the tested facts: worst radial torque, d <= 8, eps = 0.499 locked, eps = 0.55 escapes. |

## 5. Material added by the referee

- **Theorem 1.16(e)** (proved, tight): the chordal decoding radius sqrt(4 - 2 sqrt2), with numerical check R6.
- **Lemma 1.18, sharp form** (proved, tight):
  - eta_perp(delta) = 1 - sqrt(1 - delta);
  - M_delta = sqrt(1 + delta);
  - eps_4(d, delta) = 2 sqrt(d) delta (1 + O(delta));
  - the invalid "delta/2 with max\|X_ab\|" reading, with its counterexample.
- **Corollary 1.19 and the §4.2/IF1 replacement texts:**
  - sharp d_m <= 16 values: d_F <= 0.4935848, theta_max <= 19.99721 deg, s_exit,conv = 0.4543787;
  - the two IF1 tolerances on eps_4.
- **Independent evidence** cited in the numerical checks of Theorem 1.5 (R2), Proposition 1.9 (R3), Theorem 1.16 (R5, R6), Lemma 1.18 (R4) and Corollary 1.19 (R7).

## 6. Scripts referenced by the final chapter

All scripts:
- live in the T1 working directory, next to this report;
- are cited in the chapter as `scripts/T1/<file>.py`;
- run from any working directory, single process, stdout only.

| Script | Purpose | Key output |
|:--|:--|:--|
| `T1lib.py` | Shared helpers (k, g, Gamma, H_lb, d_F, Delta4, radial force with exact gradient, Hessian, rank-one coupling) | Imported only |
| `T1_constants.py` | 40-digit constants. §5 was revised by the referee: IF1 tolerances, and eps_4 under the sharp and loose readings for d = 4, 6, 8, 16 | phi_opt 21.628590423 deg; eps_prov 0.48960496045; s_crit 0.98778678496; eps_uniq 0.4770508217; IF1 tolerance 1.01179e-4; sharp d=16: eps_4 8.00008e-5, s_exit 0.4543787, certificate 0.49358479 (True); loose d=8,16: IF1 d_F False |
| `T1_radial_adversarial.py` | Adversarial minimisation of R - g and R - R_coord, d = 3..16 | min(R - g) = 2.942e-7 = (2 sqrt2/3) phi^5 at phi = 0.05; min(R - R_coord) >= -2.26e-16 |
| `T1_proof_steps.py` | Step-wise checks of Thm. 1.5, Lemmas 1.4/1.6, Prop. 1.9, curvature, spacing, Prop. 1.22 | All slacks >= -7e-14; torque ratio 1.000000; max Q_4 = 1.333333333333 |
| `T1_delta4.py` | Forward, refined, entry, Hungarian, reverse and transport bounds; direct decoding; v2.0 examples | min Delta4 on the 45-degree sphere = 1.000000000000000; 0 failures in 17572; transport ratio 0.9977 |
| `T1_lock_dynamics.py` | Worst-torque lock, frozen and time-varying matter, uniqueness, unloaded comparison, write-regenerate chains | max_t r - s_opt <= 2.2e-16; equilibrium offset 0.0088234 <= 0.0088398; decoding errors 0/1200; eps = 0.55 escapes |
| `T1_referee_checks.py` | New, independent of T1lib. R1 constants and eps_4 readings; R2 R - g including d = 2 and domain failure; R3 Hessian; R4 sharp transport and the invalid reading; R5 entry lemma; R6 chordal decoding radius; R7 sharp direct decoding | R2 d=2 3.02e-9, phi = 3.0 gives -0.187/-0.388/-0.546; R3 slack +2.879e-4; R4 0.999912, ‖X−Q‖/eta 1.000000001, invalid reading 1.025641; R5 0 failures/6519; R6 0 failures/20000, tight at 1.0823922003; R7 0/5198 |

## 7. Remaining open items

- **Sharp threshold 1/2 in general directions.** Conjecture 1.23 remains open, in particular its phi = pi/8 case, v1.1 (3.27). It is numerically supported for d <= 16.
- **Uniqueness of the frozen-field equilibrium for eps in [0.4770508, eps_prov).** Conjecture 1.24 remains open. The convexity method cannot pass eps = 0.4803.
- **eps_4 definitions in v2.0 §4.2 item 1** need author definitions (Proposition 1.21):
  - delta_perp, eta_perp(delta) and M_X must be written explicitly;
  - the d used must be stated;
  - 0.493649 should be replaced by 0.493585.
- **Vertical RG mem links** need author definitions (Proposition 1.14):
  - the explicit mem E_RG^perp;
  - w_perp0 versus w_0;
  - whether vertical links carry E_disc;
  - the discrete Scheme-5A tracking error.
- **Out of scope for this chapter:**
  - the discrete-time realisation (step size, T_2 + NS, rounding), handled in chapter 2;
  - Langevin metastability;
  - F29's bound on ‖phi^mem‖ itself.
- **References to be checked:** the quantitative Whitehead convexity radius (Lemma 1.2(d)) and the manifold form of Łojasiewicz trajectory convergence (Theorem 1.10(c)) carry "（文献待核）" (reference to be checked).
