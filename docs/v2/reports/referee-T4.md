> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report: Chapter 4 (T4) — Protocol 1B in the declared domain, readout repair, spinodal threshold

Review items: D15, D16, D17, and the A04 remark on the pigeonhole bound. Outline coverage: v2.0 §5 (all five bullets) and the IF3 and IF4 rows of v2.0 §9.

Files:
- Theorist draft: `T4/chapter_draft.md` (numbering Def 4.1 to Cor 4.21).
- Partial final left by an interrupted referee run: `T4/chapter_final_prev.md`. It was copied before any change in this pass.
- Final chapter: `T4/chapter_final.md` (numbering Def 4.1 to Prop 4.25; 25 numbered items under one shared counter, with no gaps or duplicates).
- Re-run outputs from this pass: `T4/ref2/*.txt`.

In this report, "final" means `chapter_final.md`. Draft numbers are given in square brackets where they differ from the final numbers.

## 1. Method

1. I read the draft, the partial final, the v2.0 outline (§2.2, §5, §9), the review verdicts for D15, D16, D17 and A04, the reader notes on v1.1 §4 (Algorithm 1, Thm 4.2, Thm 4.3, Prop 4.4, App. A.15, A.16, B.2), the independent verifications VB, VC and VD, and the V1–V4 audit.
2. I diffed the partial final against the draft and checked every change that the interrupted run had made. Each finding of that run listed below was re-derived by hand. Where a number was involved, I also re-ran the script that produced it.
3. Every script the chapter cites was re-run one at a time, in the foreground, under `(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I <script>)`. Once timing lines are removed, all ten outputs are byte-identical to the stored outputs (md5 comparison). The ten scripts are `check_protocol_domain`, `check_pigeonhole`, `check_spectra`, `check_readout`, `check_live`, `check_order`, `check_spinodal`, `check_referee_protocol`, `check_referee_radius` and `check_referee_spinodal`.
4. Adversarial checks:
   - Every inequality and constant in §4.4 and §4.8 was re-derived by hand. These include the resonance spectra, the additive, orthogonal and refined radii and their y-parametrisation, the Hessian of the reduced energy, the identity for d ln G/du, the unimodality argument, the existence bounds, and the global-minimiser argument.
   - I tried to break the protocol theorems with degenerate queries (s = t), switched-off domain flags, the v1.1 t-rule versus the refined t-rule, both readings of K_hom, asynchronous processing, head-restricted slot allocation, and IF4 relabel-plus-add patterns.
5. I wrote one new script, `check_referee_supplement.py`. It is independent of `t4_lib.py` and checks:
   - (A) a closed form for the single-loop lollipop readout;
   - (B) a counterexample showing that SAT_LIVE_REVERIFIED can lose shortestness;
   - (C) head-restricted slot allocation.

## 2. Verdict

**major_fixes_applied.**

The draft contained several major defects: overclaims and false endorsements of v2.0 and v1.1 statements (findings M1–M7). The interrupted run had fixed all of them correctly, and I confirmed each fix. This pass adds the minor and cosmetic fixes N1–N13.

After these fixes, every statement labelled 【已证明】 has a complete proof that I checked. Statements without a proof are labelled 【数值支持，未证明】: Prop 4.17 and the metastability remark after Prop 4.25. Missing v2.0 definitions are labelled 【需作者补充定义】: Def 4.2, 4.4, 4.5 (including the new remark on slot allocation), 4.18, 4.21, and the 8-field certificate.

## 3. Findings

Severity scale: fatal / major / minor / cosmetic. Status codes:
- **[R1-confirmed]**: fixed by the interrupted run, and the fix was re-checked in this pass.
- **[R2-fixed]**: found and fixed in this pass.

### Major

**M1. The "no timestamp" claim needs synchronous hop processing.**
- Location: §4.1, Def 4.5, and Thm 4.7(d). In the draft, the suggested replacement text endorsed v2.0's "无时间戳态内父槽指针".
- Issue: The zero-false-UNSAT guarantee holds only if hop ℓ+1 is processed after all of hop ℓ. Under an arbitrary global order, an element that arrives first along a long path makes the later arrival of the same element along a short path look like a duplicate. Its successors are then lost within the remaining hop budget, so UNSAT_IN_DOMAIN can be output without any overflow. With K_m = 120 and only reachable targets: 33 false UNSAT_IN_DOMAIN in 897 runs, and 20 non-shortest SAT chains in 864. The synchronous implementation has 0 failures (`check_referee_protocol.py`, part F).
- Fix: Added (H5) (synchronous hop clock). Thm 4.7(d) now states zero false UNSAT for every K_m under (H1)–(H5). The "no timestamp" sentence in the suggested v2.0 text is qualified. **[R1-confirmed]**. This pass adds that Algorithm 1's outer hop loop satisfies (H5) by construction, so (H5) is a constraint on physical or asynchronous implementations (N6).

**M2. Which K_hom does v1.1 Thm 4.3(3) mean?**
- Location: Def 4.4 and Thm 4.8(b) (draft: Def 4.4 and Thm 4.8(b)).
- Issue: The draft asserted K_hom(D) ≤ K_hom^{v1.1} and concluded that the hypothesis of v1.1 Thm 4.3(3) implies no overflow. Taken literally, v1.1's definition ("t-avoiding walks to i") does not cover i = t. This holds if v1.1's K_hom counts the terminal t, but not if it excludes t. Under the exclusive reading, K_hom(D) can be larger, and K_m equal to v1.1's value overflows:
  - Example (6b): K_hom(D) = 5 while the exclusive v1.1 value is 1; K_m = 1 gives OVERFLOW_INCOMPLETE.
  - Random G(10,14), H = 8: the exclusive v1.1 value is smaller than K_hom(D) in 35/120 instances, and all 35 overflow.
- Fix: Both readings are stated, and Thm 4.8(b) is restricted to the inclusive reading. **[R1-confirmed]**

**M3. v1.1 Prop 4.4(i) is false as stated.**
- Location: modification suggestions after Thm 4.8. The draft was silent.
- Issue: v1.1 Prop 4.4(i) says Protocol 1B certifies ABSTAIN/OVERFLOW whenever K_hom > K_m. In fact SAT is still output after an overflow. Over 569 runs with K_m < K_hom^{v1.1}: SAT 114 times (the overflow flag was set in 88 of these), UNSAT_IN_DOMAIN 17 times, and no overflow at all in 43 runs (`check_referee_protocol.py`, part D).
- Fix: Replacement text added: under the v1.1 t-rule, overflow happens if and only if K_m < K_hom(D); SAT still has priority after overflow. **[R1-confirmed]**

**M4. The pigeonhole bound was stated as a per-instance condition.**
- Location: §4.3, Prop 4.11 [draft Prop 4.10, suggested replacement text].
- Issue: The draft's replacement text said that completeness requires K_m·T ≥ K_hom(D), which reads as a per-instance necessary condition. That is false per instance:
  - Example (6b), refined t-rule with K_m = T = 1: the run is complete and has no overflow, yet K_hom(D) = 5.
  - Of 139 complete (instance, K_m, rule) runs, 71 had K_m < K_hom(D) and 34 had K_m < K'_hom(D).
- Fix: Prop 4.11 now has three parts:
  - (a) a worst-case lower bound on the bottleneck family B_K, inside the transport-register model TR(K_m, T);
  - (b) tightness of that bound, via a block schedule;
  - (c) a proved per-instance necessary condition |R_D(t)| ≤ K_m·T·deg(t), with 0 violations in 432 runs.

  The replacement text now says that the bound is model-internal and is not a complexity lower bound (A04; Cor 4.12). **[R1-confirmed]**

**M5. A numerical claim sat inside a theorem labelled as proved.**
- Location: §4.5, Thm 4.16 [draft Thm 4.15 (R4)].
- Issue: The soft-closure claim (R1 is inexact when the other edges have weight w_min > 0, with error growing in w_min) sat inside a theorem labelled 【已证明】 but had no proof.
- Fix: Split off as Prop 4.17 【数值支持，未证明】, with its numbers: exact for 18/377 chains when w_min ≤ 0.1, and the max dev/(w_min·L) table 2.981 / 3.265 / 5.459 / 4.714. **[R1-confirmed]**

**M6. The direction of the v1.1 threshold error is not "conservative".**
- Location: §4.8, Thm 4.22(f) and the suggested replacement text [draft: "方向偏保守"].
- Issue: The draft claimed that the explicit v1.1 threshold μ^{v1.1} = c²Δw²·h(w̃0)·Δ²/L² errs on the conservative side. The ratio μ_c/μ^{v1.1} = h(u_c)/h(w̃0) is above 1 when r = 0 (minimum 1.0080 over 49 cases). For r > 0, however, it is below 1 in 157 of 2221 unstable grid points (minimum 0.5797 at w̃0 = 0.06, r = 0.02681).
  - At that point, corridor C has the exact window (0.10203, 0.13754), but μ^{v1.1} = 0.23728.
  - At μ = 0.18741, v1.1 predicts instability, yet the smallest mean-zero Hessian eigenvalue is +0.9026, so the uniform state is stable (`check_referee_spinodal.py`, part 2).
- Fix: The direction is stated as indeterminate, and the counterexample is included. **[R1-confirmed]**

**M7. The "decoy suppression" corollary and the post-bifurcation state.**
- Location: §4.8, Cor 4.24(c) [draft Cor 4.21(c)] and the new Prop 4.25.
- Issue: The draft concluded from u(μ) → 0 that the gates of a strained corridor are "pressed uniformly to w_min" as μ → 0, whether or not instability occurs. But u(μ) is the uniform critical point, which for w_min = 0 is unstable for every μ < μ_c. It does not describe the state of the system.
- Fix: Prop 4.25 (proved; compactness argument) describes the global minimisers as μ → 0:
  - w_min = 0: every limit point is a single-edge collapse, with exactly one gate at 0 and the rest at w̃0.
  - w_min > 0: all gates close (conductance tends to w_min/L).

  Multistart numerics agree. The remark that μ_c is only a metastability limit (uniform state 0.189 above the global minimum at μ = 0.2 > μ_c = 0.1337) is labelled 【数值支持，未证明】. **[R1-confirmed]**

### Minor

**M8. Truncated replacement text.**
- Location: §4.8 [draft replacement text].
- Issue: The draft's replacement text for v2.0 §5 bullet 1 broke off mid-sentence ("无论是否失稳，μ→0 都会把受应变").
- Fix: Completed and made consistent with Prop 4.25. **[R1-confirmed]**

**m1. Thm 4.8 proof depended on the hop order.**
- Location: Thm 4.8 proof.
- Issue: The draft proof went through the synchronous induction A_ℓ, so it seemed to need (H5).
- Fix: Replaced by an order-free counting argument. Every latched element lies in R_D(v) by Thm 4.6(a). A non-duplicate arrival at a full vertex therefore forces |R_D(v)| > K_m. **[R1-confirmed]**

**m2. "Surviving branch implies SAT" was weaker than needed.**
- Location: Prop 4.9(c) [draft Prop 4.9(c)].
- Issue: The draft only proved "surviving branch ⇒ SAT".
- Fix: Replaced by an exact characterisation under the refined t-rule: SAT if and only if some neighbour of t has latched a pre-image of the target at hop ≤ H−1. The hop bound is essential, because a slot latched at hop H is never expanded. Also added: (c′) the "⇐" direction fails under the v1.1 rule. Checks: 0 violations in 1140 refined-rule runs, and 96/490 masking cases under the v1.1 rule. **[R1-confirmed]**

**m3. The degenerate query s = t.**
- Location: Def 4.2.
- Issue: v2.0's D does not exclude s = t. Algorithm 1 then outputs SAT with chain length 0 (g_target = I) or UNSAT_IN_DOMAIN, although no domain walk exists.
- Fix: The interface must reject s = t (`check_referee_protocol.py`, part C). **[R1-confirmed]**

**m4. Switched-off domain flags.**
- Location: Def 4.2 and Prop 4.10 (new).
- Issue: The draft's replacement text fixed both flags as "always on", and it claimed that switching a flag off would require rewriting the algorithm. That claim is false.
- Fix: Prop 4.10 (proved) reduces each switched-off flag to the flags-on case by adding a pendant vertex with label I and H' = H + 1. Check: 0 mismatches over 240 configurations. **[R1-confirmed]**

**m5. Backward-reachable states in the target-aware algorithm.**
- Location: Cor 4.12(a) proof [draft Cor 4.11(a)].
- Issue: The draft said that the backward-reachable set at s is {I}. In fact s receives K backward proposals h_j^{-1}h_i, of which only j = i matches the forward element I.
- Fix: Corrected **[R1-confirmed]**. The wording was refined further in this pass (N10).

**m6. Where does v2.0's d_m = 8 gap (0.75, 1) come from?**
- Location: remark after Prop 4.13.
- Issue: The draft asserted that this is the gap of the whole group B8+. The pointer subgroup actually has gap (0.625, 1), and the source of v2.0's number is undetermined.
- Fix: Flagged for the author **[R1-confirmed]**. This pass adds the second candidate source, the unsigned embedding diag(P_σ, I_3) (N12).

**m7. The d_m = 16 threshold and the link to IF3.**
- Location: Cor 4.14.
- Issue: The draft recommended τ^(16) = 0.875, which is off-centre in the gap (0.8125, 1) and gives d_a = 0.25. It also compared chord radii with IF3's d_F ≤ 0.50 without proving the link between the two.
- Fix:
  - Recommend the gap midpoint 29/32.
  - y-parametrisation y = d(1−τ): δ_ref depends on (d, τ) only through y and attains its maximum (√42 − √6)/3 ≈ 1.3438 at y* = 0.902832 (proved).
  - Added the proved inequality ‖Q̃ − g‖_F ≤ d_F.
  - Adversarial SLSQP margins at 0.99·δ_ref: +0.0061, +0.0011, +0.0122, +0.0030.

  **[R1-confirmed]**

**m8. Slot-level gates (R3) need cross-head gates.**
- Location: Thm 4.16 (R3).
- Issue: R3 needs gates between arbitrary heads of neighbouring vertices. v2.0 §2.2's mem connection only couples heads with the same index.
- Fix: Caveat added: R3 is directly realisable only if the slot index is constant along the chain. The time-division realisation of (R2) was also added. **[R1-confirmed]**

**m9. Gaps in the IF4 revalidation theorem.**
- Location: Thm 4.19 [draft Thm 4.17].
- Issue:
  - The assumptions omitted (H3)–(H5) for the snapshot run.
  - Part (d) ("one added edge in Rel can flip UNSAT") gave no explicit construction.
  - The numerics claimed "1500 trials", but 364 of these were skipped.
- Fix:
  - Assumptions added.
  - Explicit flip constructed: add {s, t} with U_ts = g_target. The rules answer UNSAT_STALE (`check_referee_protocol.py`, part G).
  - The count is now 1136 valid out of 1500.

  **[R1-confirmed]**

**m10. Errors in the multiplication-order proposition.**
- Location: Prop 4.20(b) and (f) [draft Prop 4.18].
- Issues and fixes:
  - (b) "Correct only if the R_i commute" is false. Counterexample: R1 = R2 = ρ((0123)), R3 = ρ((02)); R1 and R3 do not commute, yet all three steps are correct. Now stated as "sufficient, not necessary", with the exact condition.
  - (f) "3A check invariant only for ρ(S_{d−1})-valued gauges" is false: a constant gauge that normalises G (for example −I) also works.
  - (f) The 3651 "violations" come from using the wrong target formula once the root frame is also gauged. The correct target is g_t·g_target.

  **[R1-confirmed]**

**m11. Unimodality of G was only observed numerically.**
- Location: §4.8, Thm 4.22(d)–(e) [draft Thm 4.19].
- Issue: The draft stated unimodality of G only as a numerical observation, so the instability window was not proved.
- Fix: Now proved via d ln G/du = (φψ − 1)/(φ·u(1−u)) and ψ' ≤ −1. Both identities were checked with sympy, and the grid has 0 anomalies over 2989 cases. This gives the exact window (μ_r, μ_c), and (0, μ_c) when r = 0. **[R1-confirmed]**

**N1. SAT_LIVE_REVERIFIED must also clear the "shortest" flag.**
- Location: Def 4.18, Thm 4.19(a), and the IF4 replacement text.
- Issue: Only SAT_LIVE_UPGRADED cleared the "shortest" flag; SAT_LIVE_REVERIFIED did not. Counterexample:
  - Snapshot: the path 0–1–2–3 with H = 4; the chain [0,1,2,3] is shortest.
  - Live version: gauge vertex 1 by k = (01), which relabels both chain edges but leaves the chain product unchanged, and add the edge {0,3} with U_30 = g_target.
  - The rules answer SAT_LIVE_REVERIFIED, but the live shortest length is 1.
  - Random census (G(10,15), H = 8, gauge at an interior chain vertex plus 1–2 added edges): 288/288 answers are REVERIFIED, and 28 of these certificates are no longer shortest.
- Fix: Both upgrade verdicts now clear the flag. The proof notes that shortestness is preserved only under LIVE_VALID. Numerics added (`check_referee_supplement.py`, part B). **[R2-fixed]**

**N2. Slot allocation versus head-diagonal mem coupling.**
- Location: remark after Def 4.5 (new); §4.9 table; intro bullet 2. Label: 【需作者补充定义】.
- Issue: Algorithm 1 (Def 4.5) may write an arriving element into any free slot of v. v2.0 §2.2 transports mem only along heads with the same index (blockdiag over k), so this allocation physically needs an on-site cross-head write, which v2.0 does not define. If writes are restricted to the arriving head, every slot stays on the head of (s,1), the protocol reduces to K_m = 1, and Thm 4.8 fails:
  - Diamond s–{a,b}–c–t with U_bs = (01) and H = 3: K_hom(D) = 2. With K_m = 2, any-free-slot allocation has no overflow, while same-head allocation overflows at c (and outputs OVERFLOW_INCOMPLETE for g_target = (01)).
  - Random G(10,14), K_m = K_hom(D): 0/200 overflows with any-free-slot allocation, 197/200 with same-head allocation (exactly the instances with K_hom(D) ≥ 2). The same-head run is identical to the K_m = 1 run in 200/200 cases.
- Fix: Remark, numerics (`check_referee_supplement.py`, part C) and replacement text added. **[R2-fixed]**

**N3. The "middle factor symmetric" check was not independent evidence.**
- Location: Thm 4.16 numerics.
- Issue: `check_referee_protocol.py` part H reported "middle polar factor symmetric 296/296". This follows from "polar factor = shortcut product" and so is not independent evidence for the lollipop theorem. The singular-value claim had not been tested at all.
- Fix: The new direct check solves the harmonic system on 400 random lollipops (300 in ρ(S5)⊂B6+ and 100 in ρ(S7)⊂B8+; m, n ∈ {1..4}; loop length 3–7; 20 cases with α_o = 0):
  - X = n·U_{t←a}^T·F·U_{a←s}^T is symmetric to 1.1e-16 and positive definite in 400/400 cases.
  - The spectrum of X matches the explicit closed form α_s/(α_s + α_t + (1 − cos θ_k)/(2ℓ)) to 1.1e-15, with α_s = 1/(4m) and α_t = 1/(4n) from gambler's ruin, and α_c·f = 1/(2ℓ).
  - The polar factor equals the shortcut product in 400/400 cases and g_target in 0/400.
  - The singular values are not all equal in 400/400 cases (minimum σ_max/σ_min = 1.2500).
  - Control: with h = −I and generic SO(6) labels, the singular values are all equal in 40/40 cases.

  The explicit constants were also added to the proof. **[R2-fixed]**

**N4. Undefined symbols in the mechanism 1A replacement text.**
- Location: §4.8 replacement text.
- Issue: w̃_c and h(·) were used without being defined.
- Fix: Now defined. w̃_c is the largest root in (0, w̃0) of 2(logit w̃0 − logit u)·u(1−u) = r + u. There is no instability if the equation has no root or only a double root. **[R2-fixed]**

**N5. Overclaim about v1.1's single-edge collapse.**
- Location: last paragraph of §4.8 and the §4.9 table row "v1.1 Thm 4.2(3)".
- Issue: The text said that "single-edge collapse fails for w_min > 0". Prop 4.25 concerns only the limit μ → 0. At intermediate μ, a single-edge collapse is numerically the global minimiser (for example w_min = 1e-3 with 1e-3 ≤ μ ≤ 0.2), which v1.1 Thm 4.2(3) describes as "w_{e*} → w_min".
- Fix: Reworded: as μ → 0 the claim holds only for w_min = 0; the intermediate-μ collapse is numerical and unproved. **[R2-fixed]**

### Cosmetic

**N6. (H5) and Algorithm 1.** (Def 4.5) Stated that Algorithm 1's hop loop satisfies (H5) by construction. **[R2-fixed]**

**N7. Precise wording of Thm 4.6(d).** "溢出时" now reads "overflow flag true"; the implication "any drop sets the flag" is attributed to (H3). The theorem assumes only (H1) and (H2). **[R2-fixed]**

**N8. Definition of a pass result.** (Prop 4.11, (P2)) The "result" of pass q is now defined as whether g_target ∈ S_q(t). The proofs of (a), (c) and (e) use exactly this. **[R2-fixed]**

**N9. Instance count.** (Prop 4.11 numerics) "60 instances" corrected: 54 of the 60 have R_D(t) ≠ ∅, and 432 = 54 × 4 × 2. **[R2-fixed]**

**N10. Wording of the Cor 4.12(a) proof.** For H ≥ 5, the vertices x_j with j ≠ i also store h_i (via s–x_i–u–x_j). The conclusion, at most one register per vertex, is unchanged. **[R2-fixed]**

**N11. Chapter 5 cross-references.** (Remark after Cor 4.12) Added the qualifiers of Thm 5.5: "undirected" for L-completeness, and "one-way portals ⇒ NL-complete". Cross-references to T5 `chapter_final.md` were checked: Thm 5.5, Def 5.6 and Prop 5.7 match. Prop 5.7(b) cites our Prop 4.11(c) for the per-instance condition, and Def 5.6 cites Prop 4.11(a). Both are consistent. **[R2-fixed]**

**N12. Second candidate source for (0.75, 1).** (Remark after Prop 4.13) Added the unsigned embedding diag(P_σ, I_3). Its trace is fix(σ) + 3, with maximum 6 at transpositions, so M peaks at 3/4. Its determinant is sgn σ, so it is not in SO(8). **[R2-fixed]**

**N13. Small fixes in Cor 4.14.** In the numerics, added that ρ8(S5) and ρ(S7)⊂B8+ still separate at τ = 0.75, with (d_o, d_a) = (0.449, 0.354). In the proof of (b), "‖E‖_F = δ" now reads "‖E‖_F = ‖Q̃ − g‖_F ≤ δ". **[R2-fixed]**

**c1. Status label of the order proposition.** (Prop 4.20 [draft Prop 4.18]) It was labelled 【需作者补充定义】 although its content is proved. Relabelled 【已证明】; the genuinely undefined part (g_target semantics for token streams across several edges) moved to Def 4.21. **[R1-confirmed]**

**c2. Corridor-model assumptions.** (§4.8 setup) Added L ≥ 2, Δ² > 0 (L = 1 is strictly convex), and the remark that in Regime 1 with K_m = 1 there are no decoys. **[R1-confirmed]**

## 4. Verified without change (selection)

- **Lemma 4.3.** Proof checked. The BFS on G̃_D and the exhaustive enumeration agree: 0/120 mismatches.
- **Thm 4.6 (soundness for every K_m).**
  - 7440 runs with `t4_lib`, plus 2280 runs of an independent implementation with randomised order (also covering ρ8(S5) and ρ(S7)⊂B8+ at τ = 0.875).
  - Unsound chains: 0.
  - Lollipop chain [0,2,3,4,2,1]: sound, not simple.
- **Thm 4.7 (exactness, shortestness, zero false UNSAT).**
  - 0 inexact, 0 non-shortest, 0 false UNSAT; mismatch with G̃_D-BFS 0/620.
  - Latched sets and hop numbers match vertex by vertex.
  - v1.1 counterexamples: [0,2,3,0,1] (re-enters s) and [0,1,2,3,1] (passes through t) are now UNSAT_IN_DOMAIN.
  - Out-of-domain witnesses: 8/63, 29/57, 13/18, 0/36, 11/46.
- **Prop 4.9(a)** (overflow if and only if K_m < K_hom(D), resp. K'_hom(D)): 0 violations in 7440 + 2280 runs. Examples (6a) and (6b) reproduce.
- **Prop 4.11(a)/(b) and Cor 4.12.**
  - With K_m < K, exactly K_m of the K targets are SAT; the rest are OVERFLOW, never UNSAT.
  - The block schedules are exact.
  - The target-aware algorithm needs 1 register per vertex.
- **Prop 4.13.** Spectra by character formula and brute force:
  - ρ(S5)⊂B6+: {−1/6, …, 1/2};
  - ρ8(S5): {1/8, …, 5/8};
  - ρ(S7): {−1/8, …, 5/8};
  - S15: maximum 13/16;
  - B6+ (23040 elements): maximum 2/3; B8+ (5160960 elements): maximum 3/4.
- **Cor 4.14.** All radii re-derived. Adversarial SLSQP maxima never exceed the refined bound. The refined radius is tight at d = 6, τ = 0.875 (−0.0025 at 1.01·r).
- **Lemma 4.15.** Holds on 203/203 non-simple chains; minimal strain 1.3714 (s and t pinned) and 0.4000 (only s pinned).
- **Thm 4.16 (R1 on simple chains, R2, R3).** 377/377, 580/580 and 580/580 exact.
- **Thm 4.19 (b), (c).**
  - 0 soundness violations in 1136 valid trials.
  - Without rules, 36/367 UNSAT verdicts flip.
  - 21 of the 173 STALE_ABORT certificates still had a reachable target.
- **Prop 4.20.** 0/2000, 0/2000 (left update) versus 1966/2000 (right update), 0/52115, 0/500, R3R4R1R2 path product, 964/1000.
- **Thm 4.22 (a)–(c).** Hessian checked by hand; 26/26 sign changes at 90-digit precision; table values reproduce.
- **Cor 4.23.** Both bounds proved. D17's parameter pairs are proved stable: the left-hand sides are 0.8518 and 0.7964. 0 violations on 2940 grid points.
- **Cor 4.24.** Ordering by Δ²/L²; "shorter breaks first" fails in 87/1375 pairs.
- **Prop 4.25.** Proof checked; multistart L-BFGS-B agrees.

## 5. Remaining open (not resolvable from the outline)

1. v2.0 must define:
   - the fields of the 8-field certificate (a proposal is given);
   - the semantics of T_passes;
   - which K_hom it means (inclusive or exclusive of t);
   - whether the domain flags can be switched off, and how s = t is handled;
   - the on-site cross-head write needed for slot allocation (N2);
   - g_target semantics for token streams across several edges (Def 4.21).
2. Prop 4.17 (soft-closure readout error O(w_min·L)) is numerical only.
3. Mechanism 1A:
   - whether the annealing dynamics reaches the global minimiser;
   - single-edge collapse at intermediate μ when w_min > 0;
   - networks with several corridors;
   - λ > 0 (orthogonality/Higgs term) is not analysed;
   - μ_c is only the metastability limit of the uniform state.
4. v2.0's "0/210 mismatches" cannot be checked, because the reference BFS is not specified. This chapter reports 0/620 against G̃_D.
5. The curvature semantics of v2.0 §5 bullet 5 are not checked in this chapter (complexity is covered in Chapter 5).

## 6. Scripts referenced by the final chapter

All scripts are in `T4/`, are cited as `scripts/T4/<file>.py`, and are run as `OMP_NUM_THREADS=1 python3 -I <file>.py`.

| Script | Purpose | Key output |
| :--- | :--- | :--- |
| `t4_lib.py` | Shared library: Protocol 1B (`protocol1b`), BFS on G̃_D, K_hom, brute-force enumeration, graph generators | — |
| `check_protocol_domain.py` | Thms 4.6–4.8, Prop 4.9 on 5 random families × K_m × t-rules | 7440 runs; unsound / false UNSAT / inexact / non-shortest / overflow-characterisation violations all 0; 0/620; 485/620 with K_hom(D) < v1.1 |
| `check_pigeonhole.py` | Bottleneck family, block schedules, target-aware algorithm, examples (6a)/(6b) | exactly K_m SAT, the rest OVERFLOW; block schedules exact; 1 register per vertex; (6a) witness of length 4 versus 3 |
| `check_spectra.py` | Resonance spectra, B_d^+ brute force, radii, Monte Carlo, adversarial refined radius | gap (5/8, 1) for d = 8; B8+ maximum 3/4; δ_ref margins +0.0209 / +0.0024 / +0.0011; d = 6 tight at −0.0025 |
| `check_readout.py` | Lemma 4.15, R1–R3, soft closure | 203/203; R1 377/377 simple, 0/203 non-simple; R2 and R3 580/580; soft-closure table |
| `check_live.py` | IF4 rules | 1136 valid trials, 0 violations; 17/473 upgraded certificates no longer shortest; 36/367 naive flips |
| `check_order.py` | Multiplication-order conventions | 0/52115; 1966/2000 with right update; R3R4R1R2; 3651 with the wrong target formula |
| `check_spinodal.py` | Spinodal onset, table, existence region, ordering | μ_c 0.1337 / 0.0991 at (0, 0.88); 26/26 sign changes; 2221/2940 grid points unstable; 2970/2970 ordering, 87 "shorter first" failures |
| `check_referee_protocol.py` | Independent re-implementation (randomised order), parts A–H | 2280 runs with all counts 0; masking 96/490; pendant reduction 0/240; 569-run Prop 4.4(i) test; async false UNSAT 33/897; lollipops 296/296 |
| `check_referee_radius.py` | y-parametrised refined radius | y* = 0.902832, δ_ref(y*) = 1.343750; margins +0.0061 / +0.0011 / +0.0122 / +0.0030 |
| `check_referee_spinodal.py` | Unimodality identities, ratio census, Hessian counterexample, global minimisers | sympy identities 0; 2989 cases with 0 anomalies; 157/2221 with ratio < 1 (minimum 0.5797); eigenvalue +0.9026 at μ = 0.18741; energy gap 0.189 |
| `check_referee_supplement.py` (new) | (A) closed form of the lollipop readout; (B) REVERIFIED and shortestness; (C) same-head slot allocation | X SPD 400/400, spectrum error 1.1e-15, minimum ratio 1.2500, control 40/40; 28/288 no longer shortest; 197/200 overflows, ≡ K_m = 1 in 200/200 |
