> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 2 (task T2), "Regeneration chain: all-direction contraction, write-regenerate-exit gate protocol, discrete T2+NS step certificate"

Review items: C13, E22, G33 (v1.1 Thm 3.15 / A.8 / (3.29), Thm 5.2(c) / B.1(c), Thm 6.8 item 3 / C.7); v2.0 §4.1 items 2-3, §4.2 (item 4 step counts), §9 IF1+IF2, §10.1 V20-1..4 row and §10.2 item 4.

This run resumed an interrupted referee run. It covers the theorist's draft (`chapter_draft.md`), the partial final left by the interrupted run (`chapter_final_prev.md`, kept unchanged), and the corrected chapter (`chapter_final.md`). Every finding of the interrupted run that is listed below was re-checked in this run, and the scripts that support it were re-run.

- Final chapter: `../chapters/ch2.md`
- Scripts: `../scripts/T2/*.py`. Outputs of this run are in `ref_out2/`.

## 1. Verdict

**major_fixes_applied.**

The mathematical core of the chapter is correct. This covers:

- unloaded and loaded all-direction contraction (Thm 2.4, 2.6);
- the WRE protocol theorem (Thm 2.8): admissible writes, fail-safe zone, and the gate-undetectable failure;
- the one-step certificate (Prop 2.14);
- the interval-arithmetic worst-case step counts (Thm 2.15).

I checked every proof line by line and found no error in any of them.

The theorist's draft did have major defects, all outside the core proofs:

- replacement texts that overclaimed;
- FP32 evidence produced from states the entry gate would have rejected;
- a per-step error budget stated next to a guarantee it does not deliver;
- an unproved bit-precision claim;
- a design inconsistency between the v1.1 Stage Ib target and the gated protocol.

The interrupted run fixed these, and I confirmed each fix.

This run found and fixed further minor and cosmetic issues:

- missing hypotheses in Cor 2.9 (discrete variant) and in Thm 2.15;
- an overclaim about FP16/BF16 storage;
- missing preconditions in the IF1+IF2 row;
- a v2.0 table row that no replacement text covered;
- inconsistent citation numbering for v1.1.

What cannot be proved here is labelled as such:

- Conjecture 2.16 is 【数值支持，未证明】;
- the FP32 statements in Prop 2.17 are 【数值支持，未证明】;
- the 219/221 step counts (Remark 2.19) are 【需作者补充定义】.

## 2. Method

1. **Script reruns.** Every script was re-run one at a time from a neutral working directory as `(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)`. Outputs were compared with the stored outputs. All reproduce exactly; the only differences are timing lines.
2. **Independent re-implementations.** The `t2r_*` scripts do not import `t2lib.py`:
   - `t2r_constants.py`: every scalar constant, at 40 digits, with directed rounding.
   - `t2r_onestep_adv.py`: adversarial check of the one-step certificate over rotation directions *and* off-manifold factors.
   - `t2r_recursion.py`: the Prop 2.14 interval recursion, re-typed from the printed formulas, plus the β thresholds, the loose ε4 reading, and d>16.
   - `t2r_fp32.py`: FP32 runs from admissible initial states, plus storage floors.
   - `t2r_checks2.py` (new in this run): Remark 2.19 counts, discrete step counts for Cor 2.9, and the FP16/BF16 floor as a function of distance to the crystal point.
3. **Proof check.** Every proof in Lemmas 2.2-2.13, Thm 2.4/2.6/2.8/2.15, Prop 2.14/2.18/2.20 and Cor 2.9 was checked against its stated hypotheses. This covers quantifier order, sign conventions, and the boundary cases s=0, s=s_crit and Δ4=1.
4. **Adversarial attempts:**
   - the ε4 convention (sharp versus loose reading);
   - d=2 and d=3;
   - initial-value boundaries: the gate boundary, s_acc, and D_w=0.01;
   - the β perturbation model;
   - low-precision storage;
   - d>16.
5. **Citations.** Citations to v1.1 and v2.0 were checked against the v1.1 layout text and the v2.0 source. Cross-references to chapter 1 were checked against `T1/chapter_final.md`.

## 3. Findings

Severity scale: fatal / major / minor / cosmetic. "Origin" says where the defect was, and "Found" says which run found it (IR = interrupted run, confirmed here; NR = this run). Every finding was fixed in `chapter_final.md` unless it is marked "documented" (a v2.0/v1.1 issue that the chapter records together with a replacement text) or "open".

### 3.1 Major

| # | Location | Origin / found | Issue | Fix |
|---|---|---|---|---|
| M1 | Prop 2.17(d); `t2_adversarial.py` FP32 part; §2.7(e)(f)(h) | draft / IR | The FP32 reproduction perturbed gate-boundary states that already had δ⊥=δ_inv by (I+4e-6 S). Two of the three initial states therefore had δ⊥≈1.3e-5>δ_inv, so the entry gate should have rejected them. The draft also presented v2.0's `final_dp=1.73e-7` as consistent with an FP32 robustness bound. | Redone in `t2r_fp32.py` from admissible states: δ=9.5e-6, rounded to FP32, then the gate re-checked in FP32. d=8 and 16, 9 directions x 2 off-manifold types x 2 schedules = 72 runs. Exit steps match FP64 everywhere: worst 89 (v2.0 schedule) and 21 (three-shell). Final δ⊥ reaches 4.7e-7 at d=16, so 1.73e-7 is not an upper bound. Measured per-step deviation β̂ is at most 3.93e-7 (d=8) and 5.48e-7 (d=16). All FP32 statements are labelled numerical evidence. |
| M2 | Thm 2.15(iv); §2.7(g) draft | draft / IR | The draft proposed that v2.0 state "the certificate tolerates per-step implementation error β≤6e-5", next to the IF1 guarantee θmax<20°. At β=6e-5 the counts change (147 becomes 156, 33 becomes 35), and the exit bound is 0.4938726, which only gives θmax ≤ 20.00887°. | β table recomputed with interval arithmetic in two implementations. Counts and exit bound are unchanged for β ≤ 1.2e-6 (v2.0 schedule) and β ≤ 7.5e-6 (three-shell). θmax<20° still holds for β ≤ 2.19e-5. A finite certificate exists for β ≤ 3.03e-4 (v2.0) and β ≤ 1.224e-4 (three-shell). Thresholds are the largest points of a 1e-7 grid, and each was checked by interval arithmetic. Replacement texts now say that "β≤6e-5" must not be stated together with "θmax<20°". |
| M3 | §2.7(b), replacement for v1.1 Thm 5.2(c) | draft / IR | The draft claimed "所需精度 b=O(log k) 与 N 无关". No rounding model links the bit width b to β, so this is unproved. | Replaced by the exact statement: the conclusions hold for all N whenever the per-step error is ≤ β, with the thresholds of Thm 2.15(iv). The text now says explicitly that "b=O(log k)" is unproved, and that the contrast "b=Ω(log √N)" is only a heuristic random-walk estimate. |
| M4 | §2.7(c), v1.1 Thm 6.8 Stage Ib | v1.1 + draft / IR | The Stage Ib training target d_F<√2π/8=0.5554 conflicts with the gated admissible-write bound δ_adm(0.413) ≥ 0.199177. Writes trained only to the Stage Ib tolerance may be rejected at inference. This is still fail-safe, because 0.493585+0.555361=1.048946<1.253102. The draft's Thm 6.8 replacement combined the two without noticing. | Documented, with a remedy. All Stage Ib writes are admitted iff D_w+ε4 ≤ 0.037286; D_w ≤ 0.0372 is sufficient. Recommended setting: D_w=0.01, which gives δ_adm ≥ 0.621649 and certified 26 steps (from s_acc) or 38 steps (from s_in). For timed regeneration, r* < 0.4324 is required. |
| M5 | v2.0 §10.2 item 4; Prop 2.17(f); §2.7(g); §2.8 | v2.0 / IR (+ NR correction) | v2.0 defers the "BF16/FP16 rounding floor" to GPU tests. Storage rounding alone already pushes δ⊥ above δ_inv=1e-5 for every sampled state at distance ≥1e-2 from the crystal point. Since post-write distances are about r_{n-1}+δ_n ≫ 1e-2, the gated protocol cannot run with FP16/BF16 storage under the v2.0 constants. | Documented (a v2.0 design issue). The chapter text gives the measured floors (CPU IEEE/RNE emulation is enough; no GPU needed). Raising δ_inv above the floor would make ε4 ≈ 1.2e-2 to 9.7e-2, far above the margin of 1.7591e-4 that θmax<20° needs. A redesign is listed as open. |

### 3.2 Minor

| # | Location | Origin / found | Issue | Fix |
|---|---|---|---|---|
| m1 | Def 2.1 item 7 | draft / IR | The draft never fixed the reading of ε4 (the forms of η and M). Under the loose reading η=δ, ε4'(16,1e-5)=1.600012e-4 and s_out'=0.4936423>0.4936, so IF1's "d_F<0.4936" would no longer be certified. | The sharp reading η=1-√(1-δ), M=√(1+δ) is now stated; it is the same as ch.1 Lemma 1.18. Prop 2.20(a) shows that all counts (147/33/12/37/38/26) are invariant under the loose reading. |
| m2 | v2.0 §4.2 item 2 (0.493649) | v2.0 / IR | 0.493649 corresponds to Δ4=0.41316942, i.e. ε4≈1.69e-4. No natural reading gives this value. v2.0's 0.454379, by contrast, uses the sharp d=16 value, so v2.0 mixes two different ε4. | Corrected to 0.493585 (≤0.4935848, interval-verified at exit). The recommendation to fix one reading is in Prop 2.20. |
| m3 | Tables of Thm 2.6, Thm 2.8, Prop 2.18 and the §4.1 replacement texts | draft / IR | Several bounds were rounded in the unsafe direction: Γ(s_exit)"=0.475424" (true 0.47542364); s_+(0.0125)"=0.981802"; r(D_w) bounds 0.327919 and 0.227606; and "Δ4≤0.413 ⇒ d_F≤0.493527 (Q orthogonal)", which is false in the 7th digit (true value 0.49352735). Thresholds were also written with "=". | All bound-type numbers now use directed rounding: Γ(s_exit) ≥ 0.475423, s_+ ≥ 0.981801, r ≤ 0.327920 and 0.227607, d_F ≤ 0.493528, fail-safe ≥ 1.253102, δ_safe ≥ 0.759517, 3A ≥ 1.993582. Checked against `t2r_constants.py` (40 digits). |
| m4 | Thm 2.8(c), 3A bullet | draft / IR | The 3A lower bound 2√2π/3-s_in needs P_n ∈ ρ(S_{d-1}), i.e. P_0 and every G_n in ρ(S_{d-1}). Without it, P_n^T P' need not lie in the subgroup, and the 3A check could reject the correct decode. | Hypothesis added. (For d=3 the subgroup distance √2π is larger; for d=2 the statement is vacuous.) |
| m5 | Thm 2.15(ii) | draft / IR | The exit distance must use ε4(16, max_k δ_k), not ε4(16, δ_inv) assumed a priori. | The interval program checks max_{k≤K} δ_k ≤ 1.0000e-5 and verifies s_fwd(D_w+ε4(16, max δ_k)) ≤ 0.4935848 (D_w=0.413) and ≤ 0.0711128 (D_w=0.01) directly. |
| m6 | Thm 2.6 | draft / IR | Regularity of the loaded flow was not stated: W is only measurable, so ṡ and the comparison argument hold almost everywhere. | Rephrased with absolutely continuous U, a.e. inequalities, and a Grönwall comparison on (s-σ_ε)_+. |
| m7 | IF1+IF2 exception semantics | draft / IR | "≥1.2531 时可能静默落入错误晶点" was imprecise. Undetectable failures are proved to exist only beyond 1.253247; the window (1.253102, 1.253247) is undecided. | Now reads: "<1.2531: admitted implies correct; >1.2533: gate-undetectable wrong crystal point exists". |
| m8 | `t2_onestep_check.py` (evidence for Prop 2.14) | draft / IR | The adversarial search varied only rotation directions. Its results were identical for d=3, 4, 6, and the off-manifold factor H was never searched. | `t2r_onestep_adv.py` searches rotation and off-manifold factor H=(I+δG)^{1/2} jointly, for δ ∈ {1e-5, 1e-3, 3e-2}. Results: max[s1-S1]=-7.90e-5, budget ratio ≤ 0.8009, max[Δ4(Q1)-D1]=-7.26e-3, NS Gram-bound ratio ≤ 0.9986. No violation. |
| m9 | Cor 2.9, discrete variant | partial final / NR | Hypotheses were missing: det>0 and δ⊥, δ2 ≤ δ_inv of the post-write state; Prop 2.14's per-step premises along the recursion; and the requirement that the final Gram-defect bound be ≤ δ_inv (otherwise the next write may fail the gate). No step counts were given. | Conditions (i)-(iii) added. It is noted that an exact orthogonal right-multiplication write preserves the Gram defect. `t2r_checks2.py` (B) certifies K for the five (r*,δ_max) pairs: three-shell 18/20/11/26/30, h=0.0113 17/20/8/34/42. Final Gram bounds are ≤ 3.6e-9. |
| m10 | Thm 2.15 statement | partial final / NR | The statement covered only the gate-boundary initial value (s_in, 0.960) and D_w=0.413. Thm 2.8 and the table also use (s_acc, 0.960) and D_w=0.01. | Statement generalised to initial values (S0*,D0*) with S0* ≤ s_in and D0* ≤ 0.960, and to K(D_w)=min{k: 2S_k²+ε4(16,δ_k) ≤ D_w}. The exit bound is s_fwd(D_w+ε4(16, max δ_j)), with values 0.4935848 and 0.0711128. |
| m11 | §2.7(b), §2.7(f) (D_w=0.01 claims) | partial final / NR | The relaxed write bound δ_adm ≥ 0.621649 at D_w=0.01 needs the residual before the first write to be ≤ 0.071113. With a residual of 0.4936, the first write is admissible only for δ ≤ 0.199. | Precondition added to both replacement texts. |
| m12 | IF1+IF2 row; replacement for Thm 5.2(c) (gated branch) | partial final / NR | The discrete certificate is for the unloaded flow (ε_mem=0, v2.0 S2). The interface row did not state this precondition. | "S2 再生期间空载（ε_mem=0）" added. The loaded discrete certificate is listed as open. |
| m13 | Prop 2.17(f), §2.7(g), §2.8 (FP16/BF16) | partial final / NR | The text said the gate "rejects every FP16/BF16-stored post-write state". This is false: crystal points are exactly representable (δ⊥=0), and every sampled state within 3e-3 of a crystal point passes. | New `t2r_checks2.py` (C) scan over s ∈ {0, 1e-4, ..., 5e-2}, d=8 and 16, 40 Haar directions each, with a random signed-permutation crystal point. Results: s ≤ 3e-3 all pass (δ⊥ ≤ 8.70e-6); s=1e-2 all rejected (δ⊥ ≥ 2.57e-5); s=0.05 δ⊥ ≥ 6.37e-4 (both scripts combined). Text rewritten in all three places. |
| m14 | v2.0 §10.1 V20-1..4 row | v2.0 / NR | "3-壳 308–309 证明 + FP32 88 步" repeats the loose count and the non-boundary FP32 run. No replacement text covered it. | §2.7(h) added: "interval-arithmetic proof 147/33 steps; gate-boundary adversarial worst case 89; FP32 step counts identical to FP64 (numerical evidence)". |
| m15 | v2.0 §4.1 item 2; §4.2 items 2 and 4; §9 | v2.0 / draft, IR | v2.0 numerical errors: φ_crit 40.0192° (correct value 40.0194251721°); "min_{φ≥45°}Δ4=1.000071" (the minimum is exactly 1, attained at the 45° coordinate-plane rotation, so only Δ4<1 is valid); "worst case 88 steps" (the true gate-boundary worst case is 89; the 39.15° state is not on the boundary); "309/308 steps" (valid but loose: the exit gate fires by step 147); FP32 "1.73e-7" (not a bound). | Recorded in Prop 2.18 and §2.7(d)-(h), with replacement texts. |
| m16 | Remark 2.19 (v2.0 §4.2 item 4: 219/221 steps) | v2.0 / draft, IR, NR | s_3pl is undefined in v2.0, and no reading reproduces 219/221. With s_3pl=√6·θ_3pl, the certified counts are 33/38 (31/37 under Conj 2.16) for both θ=17.224951° and θ=17.23°. From s_in they are 136/142. | Labelled 【需作者补充定义】. Both readings are checked with interval arithmetic (`t2r_checks2.py` (A)). The replacement text recommends deleting the counts or defining s_3pl. |
| m17 | Prop 2.20(b) (d>16) | IR (confirmed NR) | At δ_inv=1e-5, the exit implies θmax<20° only for d ≤ 77 (ε4(77)=1.75501e-4 < 1.7591e-4 < ε4(78)=1.76637e-4). The counts 33/147/12 are unchanged for d up to 1024. | Documented. The recommendation δ_inv ≤ 1e-5·√(77/d_m) was re-derived in this run: ε4(d,δ)/δ is nondecreasing in δ, so ε4(d_m, 1e-5√(77/d_m)) ≤ ε4(77, 1e-5). |

### 3.3 Cosmetic

| # | Location | Found | Issue | Fix |
|---|---|---|---|---|
| c1 | Thm 2.4(d), Thm 2.6, §2.7(c) | NR | v1.1 item numbering was inconsistent with chapter 1. In the PDF rendering, both Thm 3.14 and Thm 6.8 begin with an empty item 1, so every rendered item number is one more than the logical one. Thus rendered Thm 3.14 item 3 is logical part 2 (torque bound), Thm 6.8 item 2 is Part 1 (Hess E(P)=μId), and Thm 6.8 item 3 is Part 2 (Three-Stage Curriculum-Homotopy Protocol). | The rendered and logical numbering are now both stated at each citation. |
| c2 | Prop 2.17(d) | NR | β̂ was given as 3.9e-7 (d=8) against a measured 3.93e-7. | Changed to 3.93e-7 / 5.48e-7. Summaries keep "≤5.5e-7". |
| c3 | Remark 2.19 | NR | The s_3pl values were inconsistent (17.23° in one place, 17.224951° in another). | Both values given (0.736395 and 0.736611); both give the same counts. |
| c4 | Suggestion after Lemma 2.12 | NR | The suggestion was redundant: v2.0 already states σ_i ∈ (0,√3). | Reworded to say how the certificate ensures this condition: 1+δ2(Y)<3, and all σ ≤ 1 after the first NS. Also notes that v2.0's δ⊥,+ bound is consistent with Lemma 2.12(d). |
| c5 | §4.1 item-3 replacement text | NR | The text used numeric arguments ("Γ(0.454378)") instead of symbols, and its bounds were not directed. | Now "ε_mem<Γ(s_exit) (s_exit=0.454379, Γ(s_exit) ≥ 0.47542)" and "ε_mem<Γ(s_in) (Γ(s_in) ≥ 0.04010)". |
| c6 | Intro (iii), §2.7(g), §2.8; Thm 2.8 numerics (C) | NR | "精确阈值" was used for grid-bisection β thresholds, and also for the quarter-turn threshold without saying that the latter value is analytic. | β: "determined on a 1e-7 grid, each point interval-verified". Quarter turn: "analytically d_min - s_fwd(0.960-ε4) = 1.25324656, bracketed numerically". |
| c7 | Lemma 2.3(c); Thm 3.15′ | NR | The claim that column-max decoding agrees with the other decodings had no citation (the proof of (c) covers only Hungarian decoding at radius 1). | Cites ch.1 Thm 1.16(e): radius √(4-2√2)=1.0824, within which column-max, Hungarian and nearest-point decoding agree. |
| c8 | §2.7(g) rationale | NR | The rationale for correcting v2.0's 17.23° and 14.66° said only "末位有误" and did not say what the error was. 17.23° comes from double rounding (17.224951 → 17.225 → 17.23); correct rounding to 2 decimals gives 17.22°. 14.66° is a truncation of 14.666937°; correct rounding gives 14.67°. | Reworded to "the last digit is inconsistent with rounding of the exact values 17.224951° and 14.666937°". The replacement text uses 17.22° and 14.67°. |
| c9 | Prop 2.17(f) | NR | The minimum at s=0.05 differed slightly between the two scripts (6.38e-4 versus 6.37e-4). | Combined minimum 6.37e-4 quoted. |
| c10 | `t2_protocol.py` | IR | The script's gate uses ε4(d,δ_inv) rather than ε4(16,·). This is slightly looser, but harmless because Δ4(Q) ≤ 0.960 still holds. | Noted in the numerics paragraph of Thm 2.8. |
| c11 | Lemma 2.2 proof | IR | The draft's proof was only "见第 1 章". | Replaced with exact references: ch.1 Thm 1.5, Lemma 1.6(c), Thm 1.15, Prop 1.17, Thm 1.16. |

No fatal findings.

## 4. Checked and confirmed (no change needed)

- **Lemma 2.3(a):** the signed-cycle contributions π²(ℓ²-1)/(3ℓ) and the "contains eigenvalue -1" cases were checked for ℓ=1..7. The minimum distances are π/√2 in B_d^+ and 2√2π/3 in ρ(S_k), k ≥ 3. The bound is attained at the quarter turn and at the 3-cycle respectively.
- **Lemma 2.10.** In (b), the Hadamard operator-norm bound. In (c), ‖grad E‖² ≤ μ²Δ4/2: entrywise Cauchy-Schwarz, then (x-y)² ≤ x+y, then column sums; the bound is sharp as s → 0. In (d), the chain Δ4 ≤ 2Σ(1-x_aa) ≤ 4(d-tr Q) = 2‖Q-I‖² ≤ 2d_F² and the √2-Lipschitz property of √Δ4.
- **Lemma 2.11.** (a) Hess E ⪯ μ on all of SO(d): the second variation is -3μΣx W² + μ⟨M, Ω^TΩ⟩ with ‖M‖_op ≤ 1. (b) Hess(½d²) ⪯ Id, since (λ/2)cot(λ/2) ≤ 1 for |λ|<2π. (c) The dexp contraction bound.
- **Lemma 2.12.** T2^T T2 = I+A⁴/4; polar(T2)=exp(Δ2); |ψ-θ| ≤ |θ|³/6; ψ' ≤ (1+√2)/2; the NS Gram identity -¼G²(3I-G). The polar factor is kept iff σ<√3, and after the first NS every σ ≤ 1.
- **Lemma 2.13(a)-(d).** f, e and M. The generator bound 4M³f. The ε4 transport. The polar-perturbation path bound (f/e)(-ln(1-e‖T‖)). Adversarial ratios: (d) ≤ 0.0598 and (b) ≤ 0.2849 on the certificate's T=T2(A).
- **Prop 2.14:**
  - each step of the proof: the ideal geodesic step via Hess F ⪯ Id and R ≥ γ; monotonicity of q(s) from γ ≤ s and γ' ≤ 1 with hμ<½;
  - the error budget t+o+p;
  - the NS Gram map N(a,b) and its monotonicity in every variable;
  - the additive form.
- **Thm 2.15:**
  - counts 147/147/33/46/12/37/38/26; 97/10 under Conj 2.16; 33 for m=2;
  - margins and exit bounds;
  - S_k ≤ 0.968340 < s_crit, with γ>0 certified on (0, 0.987786784];
  - all reproduced by two independent interval implementations (40 digits, upper endpoints carried, which is valid by monotonicity).
- **Thm 2.8:**
  - (a): the induction, the gate check 2s_acc²+ε4 = 0.960-ε4, and the decoding radius;
  - (b): the fail-safe argument through the entry lemma and the separation d_min;
  - (c): the quarter-turn construction, which passes the gate for t>1.253247 in any d ≥ 2, and indistinguishability through left-multiplication invariance (Lemma 2.3(d));
  - (d): the write-ready variant.
- **Continuous results:**
  - Thm 2.4: Gauss lemma first variation, comparison principle, time bounds, and the K(s0) and κ forms;
  - Thm 2.6: the loaded version with s_±;
  - Lemma 2.5: concavity via the closed form of g'', and the chord bound 1.0903722;
  - numbers: 0.968339 → 0.454379 at μ=8, η=1 takes T_cert ≤ 0.345430 (ημT ≤ 2.7635), against 0.234826 on the coordinate plane.
- **Prop 2.18 and Prop 2.20.** All constants checked at 40 digits.
- **Status labels.** Each numbered result has exactly one valid label: 14 【已证明】, 2 【数值支持，未证明】, 1 【需作者补充定义】, 1 【v2.0 原陈述有误，已更正】. Definitions 2.1 and 2.7 carry none.
- **Numbering.** 2.1-2.20 on a single shared counter, with no duplicates.
- **Proof markers.** 16 **证明.** blocks and 16 ∎.
- **Script list.** All 15 referenced scripts exist and are listed at the end of the chapter.

### Adversarial attempts and outcomes

- **ε4 convention.** Both readings are rigorous upper bounds on |Δ4(X)-Δ4(Q)|. Lemma 2.13(c) is nearly sharp: ratio 0.999943. The counts are invariant under the reading. Only s_out, s_exit, s_acc and the undetectable threshold move (Prop 2.20(a)).
- **d=2 and d=3.** Lemma 2.3(a) for B_d^+ holds. The 3A clause is vacuous for d=2 and stronger for d=3. Conj 2.16 is an identity for d=2. Thm 2.4 and 2.6 hold for every d ≥ 2.
- **s=0.** Thm 2.4(a) assumes s>0, and the equilibrium case is handled separately. Thm 2.6(b) handles s=0 almost everywhere, where f(0)=ημε/√2>0.
- **Boundaries:**
  - entry needs the strict Δ4<1; the 45° plane gives exactly 1, so v2.0's 1.000071 is wrong;
  - the gate uses ≤ 0.960-ε4;
  - the exit test uses ≤ D_w;
  - s_+(ε) is excluded from the hypotheses;
  - S_k=s_crit is excluded by the interval check.
- **Signs.** sign(Q Â)=-h grad E, numerically 1.5e-17. The first-variation sign was checked against finite differences, with relative error 1.0e-10.
- **Quantifier order:**
  - Thm 2.8(b) is "for each n, for every δ_n with r_{n-1}+δ_n<1.253102";
  - (c) is "for every t ∈ (1.253247, d_min), for every d ≥ 2";
  - Thm 2.15 is "for every admitted X0", via the worst-case initial value and monotonicity;
  - the β model is "every step deviates by at most β from the exact step applied to the actual state", and is monotone.
- **Low precision:**
  - FP32 counts are robust: the largest measured β̂ (5.48e-7) is about half the 1.2e-6 threshold. This is evidence only.
  - FP16/BF16 are incompatible with δ_inv=1e-5 (M5).

## 5. Scripts (all in `../scripts/T2/`, re-run in this session)

| Script | Purpose | Key output |
|---|---|---|
| `t2lib.py` | Shared library (geometry, Δ4, gates, T2+NS) | Imported by the `t2_*` scripts |
| `t2_continuous.py` | Thm 2.4/2.6, Lemma 2.5: first variation, DOP853 flows, T_cert, K, s_± | FD error 1.01e-10; max[s-σ]=+0.000 (81 + 24 flows); T_cert(0.968339→0.454379)=0.345430 vs 0.234826 on the coordinate plane |
| `t2_lemmas.py` | Lemmas 2.10-2.13 (L1-L10) | Gradient ratio 0.999994 (sharp); Hess ratio 1.0000000000; ‖Δ2-A‖ ratio 0.999985; ε4 ratio 0.999943 |
| `t2_onestep_check.py` | Prop 2.14 on 5040 random admitted states | max[s_{k+1}-S_{k+1}]=-5.28e-9; certificate loses a factor of about 5.8 at s_in |
| `t2_certificate.py` | Double-precision schedule search | Greedy 31; constant h 46; three-shell 33; β tolerances in agreement |
| `t2_certificate_iv.py` | Thm 2.15 interval certificate | 147/147/33/46/12/37/38/26; conjecture 97/10; exit d_F ≤ 0.4935848 |
| `t2_adversarial.py` | Prop 2.17(a)-(c), (e) | Worst 89 (v2.0), 21 (three-shell); 39.15° state 88 |
| `t2_static_recheck.py` | Lemma 2.2/2.3 inputs, Conj 2.16 evidence | min[R-γ]=+1.9e-16; d_min=2.221441; ρ(S_k) min 2.961922 |
| `t2_protocol.py` | Thm 2.8 protocol simulation | 0 wrong decodes; max residual 0.493527; quarter turn accepted at 1.254102 |
| `t2_constants_check.py` | Cycle contributions, threshold sharpness, directed rounding | Thresholds: fail-safe 1.253102, undetectable 1.253247, 3A 1.993582 |
| `t2r_constants.py` | Independent 40-digit constants | Every chapter constant, with directed rounding |
| `t2r_onestep_adv.py` | Independent adversarial check of Prop 2.14, including off-manifold factors | max[s1-S1]=-7.90e-5; budget ratio ≤ 0.8009 |
| `t2r_recursion.py` | Independent interval recursion; β thresholds; ε4 readings; d>16 | Same counts; β thresholds 1.2e-6/7.5e-6/2.19e-5/3.03e-4/1.224e-4; d ≤ 77 |
| `t2r_fp32.py` | FP32 from admissible initial states; storage floors | 0 step mismatches; final δ⊥ ≤ 4.70e-7; β̂ ≤ 5.48e-7 |
| `t2r_checks2.py` (new) | (A) Remark 2.19; (B) discrete Cor 2.9 counts; (C) FP16/BF16 floor versus s | (A) 33/38 (31/37); (B) 18/20/11/26/30 and 17/20/8/34/42; (C) s ≤ 3e-3 all pass, s=1e-2 none pass |

All scripts run from any working directory. They print to stdout and write nothing into the working directory. Scripts that import siblings do so through `sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))`. Each run takes under 10 s, except the adversarial search and the FP32 runs, which take under 2 minutes.

## 6. Remaining open

1. **Conjecture 2.16** (R ≥ R_cp; same as ch.1 Conj 1.23). If proved, the certified counts become 97/10 and contraction extends to d_F<r_vor. The d_max version of v1.1 (3.29) would still need its own proof.
2. **219/221 steps.** The definition of s_3pl and the step bound behind these counts must come from the authors.
3. **FP32 rounding model.** A rigorous per-step model is needed, proving β ≤ 1.2e-6 (v2.0 schedule) or 7.5e-6 (three-shell) and including the FP32 evaluation error of Δ4 in the exit test.
4. **3A silent-failure threshold.** The exact value is only known to lie between 1.993582 and 2.183689 (SLSQP).
5. **Loaded discrete certificate.** There is no T2+NS certificate for the loaded case; only the continuous loaded version is proved. v2.0's S2 is unloaded, so S2 is not affected.
6. **Load normalisation.** The authors must confirm ‖τ‖_F ≤ ε_mem μ/√2. It is consistent with v2.0 D.3 (d_F=0.0088), but v2.0 never states it.
7. **Merge with chapter 1.** Thm 2.4, Thm 2.6 and Cor 2.9 overlap ch.1 Cor 1.11, Thm 1.8 and Cor 1.12.
8. **d_m>77.** Either tighten δ_inv to 1e-5·√(77/d_m) or accept a weaker exit guarantee.
9. **FP16/BF16.** Redesign δ_inv, ε4, the gate thresholds and the certificate.
