> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# Referee report, chapter 5 (T5): expressivity and complexity, four-quadrant table, provable M0 separation

Scope: review ids F26 (critical), A01, A02, F27, A04, E19, E20, E21, E24, E25; v2.0 §1 items 1 and 3, §5 "curvature semantics and four-quadrant complexity" bullet, §10.2 item 7.

Files: draft `T5/chapter_draft.md` (theorist), partial final of the interrupted referee run saved as `T5/chapter_final_prev.md`, corrected chapter `T5/chapter_final.md`, this report. All scripts live in `T5/` (cited in the chapter as `scripts/T5/<file>.py`).

Method. (1) Diffed the draft against the partial final of the interrupted run and re-checked every applied fix (treated as leads, not facts). (2) Re-read the sources: v2.0 outline §1, §4.2–4.3, §5, §8, §10; verdicts V1/V6/V7; audit notes; final chapters 1, 2 and 4 for every cross-reference (chapter 1 Thm 1.15–1.16, Prop 1.17, Lemma 1.18(c), Prop 1.21; chapter 2 Def 2.1, Def 2.7, Thm 2.8, Lemma 2.13, Prop 2.14, Thm 2.15, Prop 2.17; chapter 4 Def 4.4, Def 4.5, Thm 4.7, Thm 4.8, Prop 4.9, Prop 4.11, Cor 4.12). (3) Re-ran every cited script one at a time under `ulimit -v 3000000`, single thread. (4) Re-derived every proof step, constant and table entry; tried boundary cases (d = 2, s = 0, threshold boundaries, quantifier order, zero-step exits, the loose epsilon_4 reading, the domain restrictions no-s-return / absorbed-t). (5) Audited the standard-model rounding bounds in `t5_regen_fp.py` line by line against Higham (2002) §3.1.

Severity scale: fatal (result false or unusable as stated), major (proof gap or wrong statement that changes a headline claim), minor (local error, missing hypothesis or wording that misstates scope), cosmetic.

## Findings

Findings R1–R6 were found by the interrupted run; I re-checked each of them (statement, proof and script output) and confirm them. Findings R7 onward are new in this pass.

### R1 (major, confirmed from the interrupted run) — zero-step exit breaks the floating-point chain closure (Thm 5.18(iii) of the draft)
The draft's M0-regen ran "T2+NS until Delta4(X) <= tau", which allows a token to exit after zero steps. In exact arithmetic this is harmless (the write is an isometry and the Gram defect is unchanged). In floating point the write rounding then accumulates in the Gram defect with no Newton–Schulz contraction, and the draft's hypotheses (A-round), which only bound each increment (beta + beta'_w <= delta_inv - 1e-10), do not imply closure: with beta = 9e-6, two consecutive zero-step tokens already allow 1.09999e-5 > delta_inv (`t5_regen_fp.py` [A]). It is not hypothetical: the p = 24 emulation (d = 8, tau = 0.413) of the literal protocol is rejected by the entry gate at token 299 (random noise, delta_w = 0.01) and at token 580 (alternating cancelling noise, delta_w = 0.05); the corrected protocol (at least one T2+NS step per token) runs 3000/3000 tokens exactly with post-write delta_perp <= 5.8e-7 (re-run reproduced bit for bit). Fix (kept): Def 5.3 requires at least one T2+NS step per token; Thm 5.18(iii) is now a computer-assisted proof in the standard rounding model, with the required significand length p0.

### R2 (minor, confirmed) — the tail of the Gram-defect recursion was taken only over k >= K(0)
The draft quoted 7.201e-11 for the steps k >= K(0); with exits allowed at any 1 <= k <= K the relevant quantity is the maximum over all 1 <= k <= K, 7.759e-11 (9.235e-11 at beta = 1e-5), `t5_regen_fp.py` [C]. Conclusions unchanged; numbers fixed.

### R3 (major, confirmed) — the draft's low-precision claims for M0-regen were not bounds
The draft's "p >= 21" estimate for regen was extrapolated from observed rounding ratios and is not a bound. Replaced by the p0 table of Thm 5.18(iii) (delta_inv = 1e-5: p0 = 25/26/27 for d = 6/8/16 with binary64 gate statistics, binary32 not provable; delta_inv = 1e-4, tau = 0.413: p0 = 21/22/24, binary32 provable for delta_w <= 0.198125, or 0.197858 if the gate statistics are also computed in binary32). fp16/bf16 results are kept only as numerical support (注记 5.19, a corollary in the draft; see R16).

### R4 (minor, confirmed) — "RDT" undefined; Table 5.1 CoT rows lacked their layer-norm preconditions
v2.0 never expands RDT. v1.1 (p. 7, Table 8) means recurrent-depth transformers (looped transformers in complexity terms). Table 5.1 now separates O(1), Theta(log N) and poly(N) loops, and states the projected / generalized pre-norm assumptions of the chain-of-thought results.

### R5 (minor, confirmed) — Prop 5.7 not aligned with chapter 4 Prop 4.11
The pigeonhole statement is a worst-case completeness condition for a protocol class, not a per-instance condition and not a problem lower bound. The interrupted run aligned Def 5.6 / Prop 5.7 with chapter 4's transmission-register model TR(K_m, T); I re-checked the TR argument in Prop 5.7(a) ("all passes report not found" execution) against chapter 4 Prop 4.11(a),(c): consistent.

### R6 (minor, confirmed) — Thm 5.20(c) (i.i.d. drift) had no proof
Moved out of the theorem into a remark with status "numerically supported, unproved".

### R7 (minor, new) — Thm 5.18(iii): "for all p >= p0" was stated, but the radius and the step bound were given only at p = 24 and p = 53
The table of the partial final gave delta^fp_adm and the exit step only for binary32 and binary64. For p0 <= p < 53 neither applies directly: the certified radius at p0 is slightly smaller (e.g. 0.199176 instead of 0.199177 for d = 8, delta_inv = 1e-5, tau = 0.413), and the worst exit step can exceed the binary64 value (delta_inv = 1e-4, tau = 1e-4: K(p0) = 32/35/34 for d = 6/8/16, against 31 at p = 53). The extension from p0 to all larger p rests on monotonicity in the unit roundoff u, which was not stated. It needs one care point: the entry radius r_in = sqrt((0.960 - 2 eps4 - eta4)/2) grows as u decreases, so the recursion at p cannot simply be compared with the one at p0 from its own (larger) starting point. The argument in the final chapter therefore starts the recursion at p from the p0 starting point (r_in(p0), 0.960, delta_inv, delta_inv), which is legitimate because delta_w <= delta^fp_adm(p0) keeps the post-write distance below r_in(p0) <= r_in(p); every rounding term is non-decreasing in u and the augmented recursion is monotone in its state, so all upper endpoints are pointwise below the p0 ones, the certified exit step is <= K(p0), the Gram maximum is <= G*(p0) and closure holds. Fix: the monotonicity argument is now part of the proof; a second table lists K(p0) and delta^fp_adm(p0) for both gate modes; `t5_regen_fp.py` gained section [H], which re-checks closure for every p in [p0, 53] (all close; the minimum slack of the closure inequality is 2.84e-7, the worst exit step and the smallest radius over the range equal the p0 values).

### R8 (minor, new) — caption of the M0-regen numerical table claimed that every token takes at least one step
The caption read "draft protocol; at this noise level every token takes at least one step". False at tau = 0.413: with the literal protocol of `t5_m0.py`, zero-step tokens occur in fp64 (random noise: 1917/5000 for d = 6, 1215/5000 for d = 8; adversarial: 2) and at p = 24 (random: 148/600). (No zero-step tokens at tau = 1e-4 or in the p = 11 runs.) `t5_m0.py` now reports the minimum step count and the number of zero-step tokens. The caption now says that these runs use the literal protocol, that the p = 24, tau = 0.413 rows show no rejection within 600 tokens only because stepping tokens interleave with the zero-step ones, and that the evidence for the corrected protocol at p = 24 is `t5_regen_fp.py` [B].

### R9 (minor, new) — Thm 5.5(ii): "contains a one-way portal" is not enough for NL-hardness
With a bounded number c of one-way portals (and |G| constant) the covering graph has at most c|G| directed arcs, and reachability stays in L: enumerate the O(1) ordered sequences of distinct directed arcs and test each undirected segment with USTCON. NL-completeness needs an unbounded number of one-way arcs (general digraphs). The bounded-portal claim also needs every other arc to satisfy the undirected-label condition (a reverse arc with inverse label); otherwise mismatched pairs act as further one-way arcs in the covering graph. Fix: statement, conclusion list, Table 5.2 (new row "bounded number of portals: L-complete") and the §5 replacement text reworded ("arbitrarily many one-way portals"), with the L argument for O(1) portals.

### R10 (minor, new) — Thm 5.9(ii): strong connectivity does not give P under the IF4 domain restrictions
For unrestricted walks the Schreier-generator argument is correct. Under no-s-return and absorbed-t it is not: take the subset-sum layered DAG of (iii) (subdivided so that it is a simple digraph) and add arcs v -> s for every v != s and t -> v for every v != t. The digraph becomes strongly connected, yet the added arcs are unusable for domain walks, so domain reachability is exactly the NP-hard DAG problem. The correct hypothesis for the domain version is that Gamma[V \ {s, t}] is strongly connected (then enumerate first/last arcs as in (i)). Fix: (ii) restated; the coset lemma tested in `t5_groups.py` [C] is for unrestricted walks, which matches the restated (ii).

### R11 (minor, new) — Prop 5.13(c): the Theta(N^{1/3}) routing time was marked "reference to be checked" but used to judge v2.0
The chapter declared the time reading of v2.0's "cannot be done in O(N log N)" false "because O(N^{1/3}) is achievable", while marking that achievability as unverified. It can be proved directly: route any permutation of the n x n x n mesh in five phases of line permutations (x-lines; then y-, z-, y-lines inside each x-plane; then x-lines). The intermediate coordinates come from proper n-edge-colourings of n-regular bipartite multigraphs (Koenig), and each line permutation is done by odd-even transposition sort in at most n rounds. Every cell holds exactly one payload after every step, every directed edge carries at most one payload per step, T <= 5n = 5N^{1/3} and the hop count W <= 5nN = 5N^{4/3}. New script `t5_routing_ub.py` (n = 4..12, random and antipodal permutations; plus a stress test over n = 1, 2, 3, 5, 7, 9 with 789 random and structured permutations): all assertions pass; T = 5n (once 5n - 1) on random permutations, 3n on antipodal ones; W / sum(dist) is about 2.3 (random) and 1.8 (antipodal); the largest W / (5nN) is 0.612. Fix: (c) now states and proves the upper bound; the v2.0 §1 item 3 replacement text drops the "(reference to be checked)" clause and states both bounds as tight up to constants.

### R12 (minor, new) — "per instance one only needs |R_D(t)| <= K_m T deg(t)" reads as sufficiency
Chapter 4 Prop 4.11(c) proves only that this inequality is necessary for completeness in TR(K_m, T). Prop 5.7(b), Thm 5.25(b) (numbered 5.23 in the partial final), Table 5.2 and the §5 replacement text used "只需" ("only needs"), which suggests sufficiency. Fix: reworded to "the per-instance necessary condition is only ...", matching chapter 4's own replacement text.

### R13 (minor, new) — the forced-overflow claim for the K_hom = 120 mazes ignored the improved t-rule
`t5_slots.py` [C] computes K_hom(D) as the maximum over all vertices including t (chapter 4 Def 4.4). Under chapter 4's improved t-rule, overflow is governed by K'_hom(D) (maximum over v != t, Prop 4.9(a)). The conclusion survives: t is a grid corner with deg(t) <= 2 and R_D(t) is contained in the union of U_tu R_D(u) over the neighbours u of t, so |R_D(t)| = 120 forces K'_hom(D) >= 60 > 6. Fix: added to Prop 5.7's numerical check and to the replacement text.

### R14 (cosmetic, new) — Prop 5.10: "not ⊕L-complete" is conditional
The proof itself says this holds unless ⊕L = L; the heading now says so.

### R15 (cosmetic, new) — "M0-regen is exactly chapter 2's WRE protocol"
After the at-least-one-step change, M0-regen is a modified WRE (chapter 2 Def 2.7 regenerates "until Delta4 <= D_w", which permits zero steps). In exact arithmetic chapter 2's Thm 2.8 argument applies verbatim, because the certificate step is K >= 1 anyway (2 s_acc^2 = 0.96 > tau for all three tau). Wording fixed in Def 5.3 and in the proof of Thm 5.18(ii).

### R16 (cosmetic, new) — shared counter for remarks
Two remarks carried status labels but no number. With the shared counter they are now 注记 5.21 (i.i.d. drift) and 注记 5.23 (what is not separated); the former Cor 5.21, Def 5.22 and Thm 5.23 become 推论 5.22, 定义 5.24 and 定理 5.25, and all internal references are updated. The former "推论 5.19" (low-precision regen) carried the status "numerically supported, unproved" and follows from no theorem, so it is now 注记 5.19 (same number). The numbering 5.1–5.25 is unique and gap-free. Other chapters cite only 定理 5.5, 定义 5.6, 命题 5.7 and 定理 5.18, which keep their numbers.

### R17 (cosmetic, new) — citations checked
Confirmed by search: Merrill–Sabharwal "A little depth goes a long way" (NeurIPS 2025); Merrill–Sabharwal "Exact expressive power of transformers with padding" (arXiv 2505.18948, NeurIPS 2025; averaging-hard attention and masked pre-norm; with polylog looping it gives exactly FO-uniform NC, so the draft's "tends to NC" became "equals NC"); Geiping et al. 2025 (recurrent depth, NeurIPS 2025); Siems et al. 2025 DeltaProduct (NeurIPS 2025; at most 4 layers, 3 if n_h >= 2, for any group word problem); Grazzi et al. 2025 (ICLR); Merrill–Sabharwal 2024 (ICLR): linear CoT with projected pre-norm recognizes all regular languages, polynomial CoT with generalized pre-norm equals P. Oliver–Pierce–Shannon 1948 (Proc. IRE 36(11):1324–1331) and Kawada–Itô 1940 (Proc. Phys.-Math. Soc. Japan (3) 22:977–998) are now cited without the "to be checked" tag. For the Kelvin–Tait–Chetaev theorem the chapter now names a secondary source (the Krechetnikov–Marsden review, Rev. Mod. Phys. 79:519–553, 2007); the primary reference is still marked "to be checked". New citations introduced by this pass: König 1916 (Math. Ann. 77:453–465; edge colouring of bipartite multigraphs), Habermann 1972 (CMU technical report; odd-even transposition sort in n rounds, details marked "to be checked", and the script asserts the round bound line by line), Higham–Mary 2019 (SIAM J. Sci. Comput. 41(5):A2815–A2835; probabilistic rounding error analysis, replacing a "to be checked" tag).

### R18 (cosmetic, new) — Thm 5.18(iii): decoding of the non-orthogonal computed state not argued
Added one line: at exit d_F(polar X, P) <= r_out(tau + eta4) <= 0.4956 for every p >= 21, both gate modes, d <= 16 and both delta_inv (largest eta4 about 2.0e-3, at p = 21, d = 16, p-bit gates; theta_max < 20.1 degrees), so the column-argmax margin is above cos 20.1° - sin 20.1° = 0.595, while ||X - polar X||_F <= ||X^T X - I||_F <= G* <= delta_inv <= 1e-4; comparisons are exact, so the decoded matrix is P and the membership check passes.

### R19 (minor, new) — Thm 5.9 constructions use parallel arcs and self-loops, which Def 5.1's notation (one arc per ordered pair, label U_vu) does not allow
Fix: one sentence. Subdividing every arc into two arcs labelled (g, e) removes them; unbounded reachability is unchanged and length bounds double.

### R20 (minor, new) — Thm 5.18(iii): the "no underflow" hypothesis of (R1) cannot be checked a priori
(R1) assumes no underflow, but entries of orthogonal matrices can be arbitrarily small, so products can be subnormal, where the relative-error model fails (an absolute error of up to half the smallest subnormal, 2^-150 in binary32, must be added per operation). Times O(d^3 K) operations this is more than thirty orders of magnitude below the smallest closure slack (2.84e-7), so the conclusion is not expected to change, but the absolute terms are not in the recursion. Fix: a paragraph in the proof states that (iii) is proved under the no-underflow hypothesis only; Thm 5.25(a) and §5.10 item 4 say the same; listed as open.

### R21 (cosmetic, new) — §5.10 item 3: an implication was stated as an equivalence
"Whether poly(N)-loop RDT without padding equals P is equivalent to P ⊆ DSPACE(N log N)" is not justified: RDT_poly ⊆ P ∩ DSPACE(N log N) gives only "= P implies P ⊆ DSPACE(N log N)"; the inclusion alone gives no simulation of P by RDTs. Reworded (Table 5.1 already had it right).

### R22 (cosmetic, new) — Prop 5.12: the Kelvin–Tait–Chetaev sentence was imprecise
"Non-minimal equilibria stay unstable under complete dissipation whatever the gyroscopic term" needs a hypothesis. Reworded: if the Hessian of E at the equilibrium is nonsingular with a negative eigenvalue, then with Gamma > 0 the linearization has as many right-half-plane eigenvalues as the Hessian has negative eigenvalues, hence instability by Lyapunov's indirect method, and G cannot stabilize it. The sentence is flagged as not used by the proof of Prop 5.12.

## Checks that found nothing wrong (re-verified in this pass)
- Lemma 5.4, Thm 5.5(i),(iii) (log-space algorithm with the domain restrictions, Cook–McKenzie L-hardness, layered NL-hardness for binding H, the H threshold (|V|-2)|G|+1); `t5_cover.py` reproduced exactly.
- Thm 5.8 (Fortune–Hopcroft–Wyllie / LaPaugh–Papadimitriou reductions; the split-graph Hamiltonian reduction, including the orientation of inner edges); `t5_simple_paths.py` reproduced.
- Thm 5.9(i),(iii),(iv): Schreier generators and the coset lemma, the NP certificate over the SCC DAG, the prime-cycle subset-sum reduction (k = O(B^2)), Jerrum's PSPACE-hardness for binary length bounds on digraphs; `t5_groups.py` reproduced (timings vary with load: 3.95–4.95 s at k = 64; the chapter now gives the range).
- Prop 5.10 (double cover + Reingold; co-USTCON reduction), Prop 5.11 (DTISP simulation; Book 1974), Prop 5.12 (LaSalle; gyroscopic term does no work), Prop 5.13(a),(b), Prop 5.14 (Gaussian minimax risk; two-point adversarial argument; Lemma 5.16 induction); `t5_2xor.py`, `t5_equilibrium.py`, `t5_routing.py`, `t5_m0.py` [4][5] reproduced.
- Lemma 5.16 (decode radii 1/sqrt 2 and pi/(2 sqrt 2), both tight; rounding margin), Lemma 5.17 (gate radii with the sharp epsilon_4 reading), Thm 5.18(i),(ii), Thm 5.20 (two-stream construction with the 3-cycle, D_min = 2 sqrt 2 pi / 3), Cor 5.22; `t5_constants.py`, `t5_regen_chain.py` reproduced.
- The standard-model rounding bounds of `t5_regen_fp.py` audited term by term against Higham (2002) §3.1 (gamma_n, recursive summation, the double-rounding unit u = 2^-p + 2^-53 + 2^-(p+53)); [E] shows all observed/bound ratios <= 0.057 (no bound violated), [F] confirms Li's polar perturbation bound (max ratio 0.9307, tight at 1.0 for skew perturbations of I), [G] spot-checks the monotonicity of one recursion step.

## Scripts (all in `T5/`, cited as `scripts/T5/<file>.py`; run with `OMP_NUM_THREADS=1 python3 -I <file>`)
| script | status in this pass | purpose | key output |
| :--- | :--- | :--- | :--- |
| `t5_cover.py` | re-run, unchanged | rho_6/rho_8 faithfulness, covering-graph symmetry, domain-restricted reachability, H threshold, layered NL reduction, (c) of Prop 5.7 | 0/4000 violations; 0 asymmetric arcs of 474720; 400/400, 300/300, 199/300, 500/500, 150/150 |
| `t5_slots.py` | re-run, unchanged | confluence family J(K), adversarial c, K_hom of random S_5 mazes | OVERFLOW iff K_m < K; K_hom = 120 for every maze with >= 20 extra cycles |
| `t5_simple_paths.py` | re-run, unchanged | Thm 5.8 reductions | 400/400, 600/600, 600/600; 27/300 even walk without even simple path |
| `t5_groups.py` | re-run, unchanged | Thm 5.9: coset method vs BFS, large k, SCC-DAG DP, subset-sum reduction | 120/120, 120/120, 60/60; 10/10 accept, 10/10 reject up to k = 64; 397/397, 355/355, 150/150 |
| `t5_2xor.py` | re-run, unchanged | Prop 5.10 | 3000/3000 (955 SAT); 2000/2000 |
| `t5_equilibrium.py` | re-run, unchanged | Prop 5.12 direction blindness | excited set = undirected component 36/36, = directed reach set 0/36 |
| `t5_routing.py` | re-run, unchanged | Prop 5.13(a),(b); greedy routing as empirical reference | E sum dist = N(n^2-1)/n; antipodal 1.5Nn; greedy makespan = max distance on 8/8 |
| `t5_routing_ub.py` | new | Prop 5.13(c): five-phase constructive routing | T <= 5n, W <= 5nN, final = pi on 15 + 789 permutations |
| `t5_constants.py` | re-run, unchanged | Lemma 5.16/5.17 constants and tightness | decode radius tight at 0.7071/0.7072 and 44.9/45.1 degrees; Delta_4 sandwich: smallest margin -1.9e-15 (rounding level), largest ratio 1.000000 |
| `t5_m0.py` | modified (reports min steps and zero-step tokens) | M0-snap / M0-regen emulation, drift, adversarial failure, Haar accuracy | snap exact at p = 2; regen exact in all runs; zero-step tokens 1917/5000 (d = 6, random, tau = 0.413); failure at tokens 23/12/6 |
| `t5_regen_chain.py` | re-run, unchanged | exact-arithmetic chain closure (interval arithmetic) | K = 12/26/31; certificate-step Gram bounds (4.642e-13, 3.282e-13) |
| `t5_regen_fp.py` | modified (prints K(p0); new section [H]) | zero-step gap [A], p-bit emulation [B], additive tails [C], standard-model proof [D], bound audit [E]–[G], all p in [p0, 53] [H] | p0 tables; literal protocol rejected at tokens 299/580, corrected 3000/3000; [H] all close, min slack 2.84e-7 |

Outputs of the final runs are stored next to the scripts as `out_<script>.txt`.

## Status of the replacement texts (§5.9 of the chapter)
- v2.0 §1 item 1: kept, with the uniform radius delta^fp_adm(p0) for all p >= p0 (d_m = 8: 0.199168 at delta_inv = 1e-5, 0.197986 at 1e-4, smaller of the two gate modes) and the no-underflow caveat added.
- v2.0 §1 item 3: the routing clause now states both bounds as tight up to constants with the deterministic 5N^{1/3} schedule; "(reference to be checked)" removed.
- v2.0 §5 bullet: items (1), (2), (4) corrected as in R9, R12, R10.
- v2.0 §10.2 item 7: unchanged (re-checked against Table 5.1).

## Remaining open (also listed in §5.10 of the chapter)
1. Encoding and binding status of H, and the semantics of T_passes passes, must be defined by the author in IF4 (Def 5.2, Def 5.6).
2. Complexity of simple paths with a fixed non-abelian group on undirected graphs; literature for the fixed abelian case.
3. Exact class of RDTs with poly(N) loops without padding, and with polynomial padding plus poly(N) loops.
4. M0-regen in floating point: binary32 at delta_inv = 1e-5 is not provable with worst-case bounds; underflow terms and TF32-style input truncation are not in the proof; the rounding terms have a single implementation (checked against p-bit emulation, not against an independent second implementation).
5. fp16/bf16 regen only numerically supported; whether certifiable gate parameters exist for bf16 is unverified.
6. Primary reference for the Kelvin–Tait–Chetaev theorem; exact location of the odd-even transposition sort bound; whether the undirected binary-length S_k problem is PSPACE-hard.
7. E5 undefined and not run (F26, F32); no "six-way" or "four-way" separation may be claimed.
8. No theorem for the joint capability J (Def 5.24, Thm 5.25).

## Verdict
major_fixes_applied. The two headline theorems (Thm 5.18 exact tracking, Thm 5.20 robustness separation) and the complexity classification are correct as now stated. This pass found no fatal error; it fixed one minor gap in the floating-point theorem (R7, the extension to all p >= p0), replaced an unproved routing claim by a proof (R11), corrected two over-broad hypotheses (R9 portals, R10 strong connectivity under the domain), and fixed several wording and numbering issues. Together with the confirmed major findings R1 and R3 of the interrupted run, the chapter required major fixes, which are applied. The floating-point result remains conditional on the no-underflow hypothesis (R20).
