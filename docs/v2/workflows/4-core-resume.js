export const meta = {
  name: 'v2-theory-core-resume',
  description: 'Resume the interrupted adversarial referee runs for theory chapters 2-4 of the 4D-CTF v2.0 work',
  phases: [
    { title: 'Draft', detail: 'finish an interrupted draft (chapter 8 only)' },
    { title: 'Referee', detail: 'adversarial referee re-checks the draft and writes the corrected chapter' },
  ],
}

const SCR = '/tmp/claude-0/s/273833691320/scratchpad/v2'
const CTX = `
CONTEXT
You are helping the author of "4D-CTF" (a multiscale lattice gauge-Higgs-gyroscopic field theory for neural computation, memory and local learning) improve the theory of their paper. The author wrote (in Chinese): "the upload is the revised theory outline; following your suggestions, start perfecting this paper's theory".

What exists:
- Our v1.1 review. We reviewed the v1.1 paper (82-page PDF) in two multi-agent rounds. 37 serious/major concerns (ids A01..H37; first letter = reader) were adversarially verified: 27 confirmed, 10 partially confirmed, 0 refuted. Authoritative verdicts: /home/user/4D-CTF/docs/paper-review/verdicts-en.md (each "### <ID>" section has Corrected statement / Evidence / Computation; each group ends with "Additional findings"). Line ranges: V1 A01 A02 A06 A07 A08 F27 = lines 1-238; V2 B09 B10 B11 = 239-338; V3 A03 C12 C13 E22 G33 F29 = 339-510; V4 D15 D16 D17 = 511-680; V5 A05 D14 D18 H36 = 681-846; V6 A04 E19 E20 E21 E24 E25 = 847-911; V7 F26 F28 F30 F31 F32 E23 = 912-1078; V8 G34 G35 H37 = 1079-1236.
- The v2.0 outline (the author's revision, Chinese, 263 lines): /home/user/4D-CTF/docs/v2/source/4D-CTF_v2.0_完整理论总纲.md. READ IT IN FULL. It cites the author's own derivations (theory_research/01-20) and experiment scripts (experiments/*.py) that we do NOT have.
- Main-session proof sketches and quick checks (memory-lock inequality, Delta4 bounds, d_m=8 resonance gap): /tmp/claude-0/s/273833691320/scratchpad/v2/inputs/proof_sketches.md (check it, do not trust it).
- Chinese study notes of v1.1 with our critique in section 7: /home/user/4D-CTF/docs/paper-notes-zh.md.
- Detailed v1.1 transcriptions: /home/user/4D-CTF/docs/paper-review/reader-notes/ (A: abstract, §1-2, §7; B: §3.1-3.3 + App. A.1-A.5; C: §3.4-3.5 + A.6-A.13; D: §4 + A.14-A.19; E: §5.1-5.2 + B.1-B.4; F: §5.3-5.4 + B.5; G: §6.1-6.2 + C.1-C.7; H: §6.3-6.4 + C.8-C.12). Agent transcriptions of page images; reader-derived material is mixed in.
- v1.1 per-page text (pdftotext; bold math often missing): /tmp/claude-0/s/273833691320/scratchpad/paper/page_01.txt .. page_82.txt. The PDF: /root/.claude/uploads/2fc8e59a-7eef-544d-be22-648ad7e7d859/258cae81-4D-CTF_v1.1_Paper_EN.pdf (render one page with: pdftoppm -r 200 -f N -l N -png <pdf> <out-prefix>, then view the PNG) when exact formulas matter. Numbered lists in the PDF start with an empty item, so rendered item k+1 = appendix "Part k".
- Verified review scripts you may reuse: /home/user/4D-CTF/docs/paper-review/scripts/V1_framing_claims .. V8_learning (e.g. V3_memory_lock_chain/check_327*.py, check_E22.py, check_G33.py, check_F29_*.py; V4_routing_protocol/protocol1b.py (v1.1 Algorithm 1 verbatim), d15_d16_examples.py, d16_random_gate.py; V5_multigrid_speedups/pf.py, d14_twogrid.py; V8_learning/hess_lib.py).

Ground rules:
- /home/user/4D-CTF is READ-ONLY for you (a hook flags uncommitted changes). Write every file under your scratch directory (given in the task).
- Scripts: runnable from any cwd (import siblings via sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))), print results to stdout, write nothing into the cwd, run with "OMP_NUM_THREADS=1 python3 -I script.py". numpy, scipy, sympy, networkx are installed. Single process; keep each run under ~5 minutes (other agents share 4 CPUs).
- MEMORY SAFETY (two container restarts already killed earlier runs): run every script in the foreground as "(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)"; never start background processes; no dense matrices above ~4000 x 4000; avoid symbolic expansions that can blow up. Memory is shared with up to 7 other agents, and an out-of-memory event restarts the whole container and kills everyone's work.
- Save progress early: write your output files incrementally (e.g. append each confirmed finding to the report as you go), so an interruption loses little.
- Be exact and adversarial. If a v2.0 claim is underdetermined (definitions missing), state the reading(s) you tested and mark it underdetermined instead of guessing. The outline is a summary: silence on a v1.1 item means "outline silent", not "removed".
- Prove what can be proved; test every inequality you assert numerically (random + adversarial optimisation) and report margins. Separate clearly: rigorously proved / numerically supported but unproved / underdetermined.
- Never put model names, personal names, e-mail addresses or other personal data in any file.
`
const STYLE = `
CHAPTER STYLE (Chinese deliverable; chapters will be merged into docs/v2/03-理论完善稿.md):
- Write in Chinese; keep technical terms, symbols, formulas and code identifiers in English. Math in LaTeX: inline $...$, display $$...$$ (GitHub renders it). No emoji.
- Start with "## 第 K 章 <标题>" and a short paragraph: which review ids and which v2.0 sections the chapter addresses, and what is new.
- Number results within the chapter: **定义 K.n**, **引理 K.n**, **命题 K.n**, **定理 K.n（名称）**, **推论 K.n**. Each proof starts with **证明.** and ends with ∎. Give complete proofs with every hypothesis and normalisation explicit.
- After each main result: **数值核验** (script path written as scripts/TK/<file>.py - files will be copied to docs/v2/scripts/TK/ under the same names - plus the key printed numbers) and **对 v2.0 的修改建议** (concrete replacement wording in Chinese for the relevant v2.0 passage, quoting the v2.0 section number).
- Mark the status of each result with exactly one of: 【已证明】, 【数值支持，未证明】, 【需作者补充定义】, 【v2.0 原陈述有误，已更正】.
- Cite v2.0 as "v2.0 §4.1", v1.1 as "v1.1 Thm 3.14", review ids in parentheses, e.g. (A03). Cite literature (author, year, venue) only when confident; otherwise write "（文献待核）".
- Typical length 300-700 lines of Markdown. Complete rather than short, but no padding.
`
const SCRIPT_ITEM = { type: 'object', properties: { path: { type: 'string' }, purpose: { type: 'string' }, key_output: { type: 'string' } }, required: ['path', 'purpose', 'key_output'] }
const DRAFT_SCHEMA = { type: 'object', properties: {
  chapter_path: { type: 'string' }, scripts: { type: 'array', items: SCRIPT_ITEM },
  claims_checked: { type: 'array', items: { type: 'object', properties: { v20_ref: { type: 'string' }, claim: { type: 'string' }, verdict: { type: 'string' }, note: { type: 'string' } }, required: ['v20_ref', 'claim', 'verdict', 'note'] } },
  open_issues: { type: 'array', items: { type: 'string' } }, summary_en: { type: 'string' } },
  required: ['chapter_path', 'scripts', 'claims_checked', 'open_issues', 'summary_en'] }
const REFEREE_SCHEMA = { type: 'object', properties: {
  final_chapter_path: { type: 'string' }, report_path: { type: 'string' },
  findings: { type: 'array', items: { type: 'object', properties: { location: { type: 'string' }, severity: { type: 'string', enum: ['fatal', 'major', 'minor', 'cosmetic'] }, issue: { type: 'string' }, fix: { type: 'string' } }, required: ['location', 'severity', 'issue', 'fix'] } },
  scripts: { type: 'array', items: SCRIPT_ITEM },
  verdict: { type: 'string', enum: ['sound', 'sound_after_minor_fixes', 'major_fixes_applied', 'unfixable_parts_marked'] },
  remaining_open: { type: 'array', items: { type: 'string' } }, summary_en: { type: 'string' } },
  required: ['final_chapter_path', 'report_path', 'findings', 'scripts', 'verdict', 'remaining_open', 'summary_en'] }

const BUNDLES = [
  { key: 'T1', ch: 1, task: `TASK T1 -> 第 1 章 记忆锁定：全方向解析锁定定理与 Delta4 双边界
Scratch dir: ${SCR}/T1. Review ids: A03, C12 (and the lock part of F29). v2.0 §4.1, §4.2 item 2 (Lemma B.2 and converse), §9 IF1.
Goal: make v2.0 §4.1 and the Delta4 lemmas fully rigorous and self-contained, starting from proof_sketches.md §1-§5 (check and repair them).
Required (complete proofs):
1. Setting and normalisations: E_disc on SO(d) and its B_d^+ invariance; geodesic distance d_F, minimizing geodesics / injectivity radius; phi = d_F/sqrt2; radial force R. Define eps_mem exactly as v1.1 A.7(3) does (torque bound ||grad_U E_s||_F <= eps mu_disc / sqrt2); confirm the v1.1 definition from reader-notes/C_*.md and PDF pp.15-16, 58-59 and quote it.
2. Theorem (all-direction radial force bound): R(s) >= g(phi) = sqrt2 (cos^3 phi sin phi - phi sin^2 phi) for every d >= 2, every unit Omega in so(d), 0 <= phi <= pi/2. Handle d = 2, the kernel component z_b, repeated theta_k.
3. Corollaries with exact constants (>= 10 digits by root finding): eps_prov = max sqrt2 g = 0.48960496..., phi_opt, s_opt; elementary pi/8 bound 0.48853449; phi_crit, s_crit (zero of g) vs pi/(2 sqrt2); prove the chord bound g(phi) >= (g(phi_opt)/phi_opt) phi on [0, phi_opt] (concavity or derivative-sign argument) giving s_-(eps) <= 1.090373 eps.
4. Theorem (lock): forward invariance of the ball B(P, s_opt) for the gradient flow of E_disc + E_s whenever eps < eps_prov; existence of an equilibrium inside; discuss uniqueness honestly (E_disc is not convex beyond phi = pi/8 on coordinate planes, see G33); state precisely what "永久锁定" can and cannot mean.
5. Lemma (Delta4 column bound); Theorem (forward bound Delta4 >= sin^2 2phi for phi <= pi/4); Theorem (global entry lemma: Delta4 < 1 => unique nearest P0 in B_d^+ with phi < pi/4); Proposition (reverse bound Delta4 <= 4(d - tr P^T Q) = 2||Q-P||_F^2 <= 2 d_F^2); derived thresholds (0.960 -> d_F <= 0.968339; 0.413 -> d_F <= ? and theta_max < 20 deg; s_exit,conv). Recompute every number; explain the outline's 0.493649 and "1.000071" (the latter should be exactly 1, attained by a 45-degree coordinate-plane rotation).
6. Relation to v1.1: what is now closed (A03/C12 with threshold 0.4896 instead of 1/2, all d, not only SO(6)); what remains open (v1.1 (3.27) = coordinate planes minimise R, which would restore the sharp 1/2); recommended phrasing for the paper.
7. Scripts: (a) adversarial minimisation of R - g over directions for d = 3..16 on a phi grid; (b) checks of every intermediate inequality of the proof; (c) adversarial minimisation of Delta4 - sin^2 2phi and tests of the entry lemma; (d) all constants.` },
  { key: 'T2', ch: 2, task: `TASK T2 -> 第 2 章 再生链：全方向收缩、写入-再生-退出门协议与离散 T2+NS 步数证书
Scratch dir: ${SCR}/T2. Review ids: C13, E22, G33 (v1.1 Thm 3.15, Thm 5.2(c), Thm 6.8, A.8, B.1(c), C.7). v2.0 §4.1 bullets 2-3, §4.2 (esp. item 4 step counts), §9 IF1+IF2.
Use the static results of chapter 1 (R >= g, Delta4 forward/reverse bounds, entry lemma; see proof_sketches.md) - cite them as 第 1 章 and re-check numerically whatever you use.
Required:
1. Theorem (unloaded continuous contraction): for U' = -eta grad E_disc and s(0) < s_crit: s' = -eta mu R <= -eta mu g(s/sqrt2) (justify the first-variation formula for the distance inside the injectivity radius, s > 0); monotone decrease; comparison ODE; asymptotic rate eta mu; explicit time bound T(s0 -> s1) = integral ds/(eta mu g(s/sqrt2)); numbers for mu = 8, eta = 1 from 0.968339 to 0.454379.
2. Theorem (loaded): with the chapter-1 torque bound eps: s' <= -eta mu (g(s/sqrt2) - eps/sqrt2); attraction of [0, s_-(eps)] from below s_+(eps); time bounds.
3. Theorem (write-regenerate-exit protocol, infinite horizon; replaces v1.1 Thm 3.15/(3.29), Thm 5.2(c), Thm 6.8 item 3): writes are right multiplications U -> U R_n (v2.0 §5) plus a write error; entry gate (v2.0 Thm B.3: det > 0, delta_perp <= delta_inv, Delta4 <= 0.960 - eps_4); exit gate (Delta4 <= 0.413); regeneration runs until the exit gate fires and the next write starts only after exit. Prove by induction: if every fresh write error is at most an explicit admissible bound (use right-invariance of d_F and the triangle inequality with the post-regeneration residual), then for ALL n the decoded crystal point equals the intended product, regeneration terminates within a certified time/step bound, and errors never accumulate; a too-large write is rejected (fail-safe). State precisely which failures the gates cannot detect (a write landing near a WRONG crystal point; quantify with the Voronoi radius pi/(2 sqrt2) = 1.1107). Make explicit the regeneration-time condition v1.1 lacked (E22, G33).
4. Discrete T2+NS certificate: X_{k+1} = R_NS^m(X_k T2(A_k)), A_k = h mu skew(X_k^T X_k^{o3}), T2(A) = I + A + A^2/2, R_NS(Y) = (1/2) Y (3I - Y^T Y). (a) Check the sign (A_k is the descent direction: -grad E = mu Q skew(Q^T Q^{o3})). (b) Use exact facts: polar(Q T2(A)) = Q polar(T2(A)) for orthogonal Q; polar(T2(A)) = exp(Delta2(A)) with ||Delta2(A) - A||_F <= ||A||_F^3/12 (prove); R_NS keeps the polar factor (singular values in (0, sqrt3)). (c) Derive a rigorous per-step bound s_{k+1} <= s_k - h mu R(s_k) + (explicit second-order remainder) + (polar distortion) + (off-manifold term), e.g. via Hessian comparison for the distance on a nonnegatively curved compact Lie group (Hess s <= |X_perp|^2/s) and ||grad E||_F <= mu sqrt(Delta4) <= mu sqrt2 s (prove: skew(Q^T Q^{o3}) = skew(Q^T(Q^{o3} - Q)) and ||Q^{o3} - Q||_F^2 <= Delta4). (d) Turn it into a certified worst-case step count from Delta4 <= 0.960 to Delta4 <= 0.413 for mu = 8, d <= 16, using shells; test the outline's schedule h = (0.0025, 0.020, 0.045), m = 1, delta_inv = 1e-5 (outline: 241+58+10 = 309; with h3 = 0.035: 241+58+9 = 308; also 219 and 221 for s_3pl -> s_opt and -> 0.4936). If your bound cannot certify their schedule, give the smallest schedule you CAN certify and its count, and explain the gap. (e) Adversarial simulation (optimised worst directions, d = 6, 8, 16; 1-plane at the entry boundary; equiangular 3-plane) vs the outline's empirical worst case of 88 steps; FP32 run for d = 8 (outline: final defect 1.73e-7).
5. Replacement text for v1.1 Thm 3.15, Thm 5.2(c), Thm 6.8 item 3 in v2.0 terms, and for v2.0 §4.2 item 4 / IF1+IF2.` },
  { key: 'T3', ch: 3, task: `TASK T3 -> 第 3 章 全向标度饱和 Psi_R 与方案 5A：与规模无关的力矩上限
Scratch dir: ${SCR}/T3. Review ids: F29 (v1.1 Thm 5.14(iv), B.5(iii)). v2.0 §3.1 items 2-3, rule D.3, §7 (dual shield), §9 IF5.
Required:
1. Exact torque bounds. For E_s^{sat,mem} = (c^2/2) sum_e w_e ||Psi_R(phi_i) - U Psi_R(phi_j)||^2 with Psi_R(x) = R x / sqrt(R^2 + |x|^2): compute the Riemannian gradient in U and prove ||grad_U E||_F <= c^2 w |Psi_i||Psi_j| / sqrt2 < c^2 w R^2 / sqrt2 (use ||skew(a b^T)||_F = sqrt(|a|^2 |b|^2 - (a.b)^2)/sqrt2). Convert to eps_mem in the chapter-1/v1.1 normalisation (||grad E_s||_F <= eps mu_disc / sqrt2) and derive eps_mem^max(z) = c^2 w(z) R_z^2 / mu_disc = c^2 w0 R0^2 / mu_disc (z-independent for w(z) = 4^z w0, R_z = 2^-z R0). Check whether the outline's formula matches exactly or differs by a constant. Same for the vertical RG cell (slot 0, R_{z_c} on parent and child, weight w_perp(z_P)/4). Handle multiple heads (each U^(k) feels only its own term) and any link appearing in several energy terms.
2. Theorem (unconditional lock under saturation): if eps_mem^max < eps_prov (chapter 1) then every mem link stays in its lock ball for ALL matter configurations, amplitudes and transients (the outline's 100x-surge claim) - the corrected, now provable form of v1.1 Thm 5.14(iv). State precisely which hypotheses remain (other torques on U, E_mc boundary terms, integrator).
3. Scheme 5A: formalise "slot-1 parent decoupled and algebraically slaved", phi_P^(1)(t) := (1/4) sum_c eps_c U^(1)_{P,c} Psi_{R_{z_c}}(phi_c(t)). Show (a) the slot-1 energy term vanishes identically, hence zero torque on U^(1) and zero force on the children; (b) whether the constrained system is still dissipative/gradient-like, or what breaks; (c) the "exact algebraic tracking" and "local wavelet residual identically zero" claims; (d) the "l_inf discrete maximum principle in the linear working region" claim - prove what is provable or mark underdetermined. Relate to F29's three failure mechanisms (parent mass, coarse horizontal slot-1 links, upward coupling; verdicts lines 463-507) and say which 5A removes.
4. Saturation side effects: verify k_ang(z) = w(z) R_z^2/(R_z^2 + r^2) -> w0 R0^2/r^2 and k_rad(z) = 16^-z w0 R0^6/(4^-z R0^2 + r^2)^3 (state the exact quantity: Hessian of the saturated term at an aligned equilibrium, where Gauss-Newton is exact); your own finite-difference check (outline: error 1.59e-8); the "linear readout regime ||phi|| <~ R_z" requirement and the "14.83x-29.49x safety margin" claim (underdetermined?).
5. Flat-mode zero frustration: Psi_R is O(d)-equivariant (Psi(U x) = U Psi(x)), so applying the SAME radius to parent and child preserves exact zero-energy flat configurations; different radii would not - prove, explaining why the outline's choice R_{z_c} for both is necessary.
6. Rule "Psi only in mem": precise reasons (comp conditioning, sig linearity, Phi_MH retrieval separation) and where possible a small quantitative proposition (e.g. logsumexp retrieval margins scale like R^2 rather than |x|^2 after saturation); the outline's Top-1 numbers (0.999993 vs 0.2282) are not checkable without their setup unless a natural toy reproduces them.
7. Replacement text for D.3, IF5 and v1.1 Thm 5.14(iv).
Scripts: adversarial torque-bound check; 3-level toy pyramid with saturation and 5A (reuse ideas from scripts/V3_memory_lock_chain/check_F29_*.py) showing max torque <= ceiling under 100x surges; finite-difference check of the stiffness formulas.` },
  { key: 'T4', ch: 4, task: `TASK T4 -> 第 4 章 路由协议 1B：声明域内的正确性定理、读出修复与旋节阈值
Scratch dir: ${SCR}/T4. Review ids: D15, D16, D17 (and A04's pigeonhole remark). v2.0 §5 (all bullets), §9 IF3-IF4.
Required:
1. Formal model: covering graph; declared domain D = (v_snap, s, t, g_target, H, absorbed-t, no-s-return, K_m) from v2.0 §5; in-domain walks (no return to s after the start, stop at the first arrival at t, length <= H); K_hom(D) (choose the definition that makes the theorems true and compare with v1.1 Thm 4.3's); the slot/frontier algorithm (read /home/user/4D-CTF/docs/paper-review/scripts/V4_routing_protocol/protocol1b.py = v1.1 Algorithm 1 verbatim); the three-state output SAT / UNSAT_IN_DOMAIN / OVERFLOW_INCOMPLETE with the outline's rule that local overflow never masks a surviving SAT branch.
2. Theorem (soundness): SAT => the traced pointer chain is an in-domain walk with product g_target. Theorem (in-domain completeness): if an in-domain walk of length <= H with product g_target exists, the output is SAT or OVERFLOW_INCOMPLETE, never UNSAT_IN_DOMAIN - state exactly what the overflow flag must record (any dropped (v, g) state) and check whether Algorithm 1's overflow rule suffices. Proposition: K_m >= K_hom(D) => no overflow, so the output is exact. Proposition (pigeonhole): any single-pass algorithm storing at most K_m group elements per vertex per pass needs K_m * T_passes >= K_hom (formal model + proof). Resonance threshold: tau must separate distinct pointers; prove the spectra: d_m = 6 gap (1/2, 1); d_m = 8 gap (0.625, 1), NOT (0.75, 1) as the outline says (proof_sketches.md §6), for rho(S5) < rho(S7) < B8+ and rho(S7) < B8+; check tau = 0.875.
3. Tests: implement the v2.0 domain semantics (start from protocol1b.py), compare with BFS on the restricted covering graph on random graphs with S5 labels for K_m = 120 and smaller K_m (overflow must be flagged); confirm that the v1.1 counterexamples (d15_d16_examples.py) are outside the domain and are now correctly reported UNSAT_IN_DOMAIN; report mismatch counts (outline: 0/210).
4. D16 (gate-level contamination by non-simple traced walks): Lemma: if the traced walk revisits a base vertex with two different group elements, the opened edge set contains a strictly shorter in-domain walk with wrong holonomy and a frustrated cycle. Then give and prove a repaired readout: the certificate is the ordered pointer chain; any gate-level/physical readout must be path-ordered (time-indexed gates along the walk), or open gates only when the traced walk is simple, with an explicit fallback. Check whether the outline's IF3/IF4 text (8-field certificate) already avoids gate-level readout and say what must be added.
5. IF4 live revalidation: check LIVE_VALID, SAT_LIVE_UPGRADED (off-path change), SAT_LIVE_REVERIFIED (equal product), STALE_ABORT (on-path change). Specify how UNSAT_IN_DOMAIN must behave under live edge changes (valid only for its snapshot; any change inside the domain can invalidate it) and write correct rules.
6. Multiplication order (v2.0 §5): write = right multiplication U^(n) = U^(n-1) R_n; transport = left multiplication Phi_{v_l} = U_{v_l v_{l-1}} Phi_{v_{l-1}}; s->u->t gives B A; reverse edge U_uv = U_vu^T. Check consistency with holonomy, resonance M and Algorithm 1 line 6; flag any clash.
7. D17 (mechanism 1A, "shorter decoys break first"): read verdicts-en.md lines 603-680 and reader-notes/D_*.md; give the corrected self-consistent onset mu_c = c^2 dw^2 h(w~_c) Delta^2/L^2 with h(w) = w(1-w)/(w_min + dw w), the parameter region where an instability exists at all, and the correct ordering criterion (compare Delta_1^2/L_1^2 with Delta_2^2/L_2^2; "shorter breaks first" only for equal Delta^2). Check what v2.0 §5 still claims ("先剪短诱饵路径") and give replacement text.` },
]


const FACTS = `
REFERENCE FACTS (independently recomputed in the main session; use them to check the chapter):
- Lock constants (mpmath, 40 digits): phi_opt = 21.6285904229 deg, s_opt = sqrt2*phi_opt = 0.5338516409, eps_prov = sqrt2*max g = 0.4896049605, phi_crit = 40.0194251721 deg, s_crit = 0.9877867850, chord slope s_opt/eps_prov = 1.0903722063, sqrt2*g(pi/8) = 0.4885344925. The values 21.628626 deg, 0.5338525, 40.019359 deg and 0.9877852 in proof_sketches.md are imprecise optimiser outputs; do not propagate them.
- Delta4 thresholds: Delta4 <= 0.960 => d_F <= 0.9683392; Delta4 <= 0.413 => d_F <= 0.4935273 (19.995 deg). v2.0's 0.493649 is a valid but loose bound (it corresponds to Delta4 = 0.4131694). inf over phi >= 45 deg of Delta4 = 1 exactly (attained by a 45-degree coordinate-plane rotation), not 1.000071.
- Independent verification of v2.0 claims (with scripts): ${SCR}/results/VB.md (regeneration algebra, eps4 readings, gates, step counts: the worst admissible start needs 89 steps, 88 only for the 39.15 deg start; a certified recursion gives 183 steps with h1 alone; 309/308/219/221 not reproducible), ${SCR}/results/VC.md (representation theory, floors, resonance gap (1 - 3/d_m, 1), so d_m = 8 gives (0.625, 1)), ${SCR}/results/VD.md (§1-§3 statements). Audit of the 37 v1.1 concerns against v2.0: ${SCR}/results/audit-V1-V4.md and ${SCR}/results/audit-V5-V8.md. Where the chapter contradicts these, determine who is right (re-derive, re-compute) and fix or flag it.
`
function refereePrompt2(b, extra) {
  const rep = extra ? extra : `the "${b.key}" entry of ${SCR}/results/drafts.json (scripts with key outputs, claims checked, open issues, summary)`
  return `${CTX}
${STYLE}
${FACTS}
You are the ADVERSARIAL REFEREE for chapter ${b.ch} (task ${b.key}). The theorist's task was:
${b.task}

The draft is at ${SCR}/${b.key}/chapter_draft.md. The theorist's structured report: ${rep}.
A previous referee run for this chapter may have been interrupted by a container restart: ignore any half-written chapter_final.md, referee_report.md or *rerun* files and start fresh.

Do:
1. Read the draft in full and the relevant sources (v2.0 outline sections, verdicts, proof_sketches.md, the verification and audit results above, reader notes as needed).
2. Check every definition, theorem, proof step, constant, citation and number. Re-run the scripts (one at a time). Try to break every inequality numerically (adversarial optimisation) and logically (missing hypotheses, normalisation mismatches - especially the eps_mem convention of chapter 1 -, degenerate cases such as d = 2 or s = 0, boundary cases, sign conventions, quantifier order). For complexity statements check the exact problem variant, the reduction type and the citation.
3. Check that the status labels (【已证明】 etc.) are honest, that citations are real (otherwise "（文献待核）"), and that the replacement text for v2.0 does not overclaim.
4. Write the corrected chapter to ${SCR}/${b.key}/chapter_final.md: keep what is correct, fix what is wrong (re-derive if needed), downgrade what cannot be proved to 【数值支持，未证明】 or 【需作者补充定义】, keep the chapter style, do not shorten correct proofs. Write ${SCR}/${b.key}/referee_report.md (English) listing every finding with severity.
5. Put new or fixed scripts in ${SCR}/${b.key}/ (same conventions) and list every script the final chapter references.
Return the structured result.`
}
function contPrompt(b) {
  return `${CTX}
${STYLE}
${FACTS}
You are the THEORIST for chapter ${b.ch} (K = ${b.ch}), continuing an interrupted run.
${b.task}

STATE: a previous theorist run for this chapter was interrupted by a container restart before it wrote the chapter. Its files are in ${SCR}/${b.key}/: t8_common.py, t8_mg.py, t8_speedup_defs.py, t8_twogrid_exact.py, t8_wcycle_scaling.py, t8_xi100_krylov.py, t8_warmstart.py, t8_pyramid_fiedler.py (outputs in out_*.txt), t8_continuum_sympy.py (its output file is empty: it was running at the restart), render/ (page images). Its plan was: (1) common module + exact two-grid theorem verification [done]; (2) speedup definitions + classification + Thm 4.8 scope [done]; (3) W-cycle scaling + xi = 100 Krylov comparison [done]; (4) warm-start numerics, H36 [done]; (5) pyramid Fiedler lambda_2 = Theta(1/log^2 L) check [in progress]; (6) continuum limit B10/B11, sympy + lattice scripts [pending]; (7) write the chapter [pending].
Read these scripts and outputs; do not trust them blindly: re-run what you cite and fix bugs. Finish (5)-(6), then write the complete chapter.

OUTPUT: write the complete chapter (Chinese, style above) to ${SCR}/${b.key}/chapter_draft.md and every script to ${SCR}/${b.key}/ (run every script you reference and quote its actual output). Return: chapter_path, scripts (absolute paths, purpose, key output), claims_checked (every v2.0 claim you checked, with verdict), open_issues, summary_en (<= 250 words).`
}


function resumeRefPrompt(b) {
  return `${CTX}
${STYLE}
${FACTS}
You are the ADVERSARIAL REFEREE for chapter ${b.ch} (task ${b.key}), resuming an interrupted review. The theorist's task was:
${b.task}

The theorist's draft is ${SCR}/${b.key}/chapter_draft.md; the theorist's structured report is the "${b.key}" entry of ${SCR}/results/drafts.json.
STATE: an earlier referee run for this chapter was interrupted by a container restart before it finished. Its partial output is ${SCR}/${b.key}/chapter_final.md: an edited copy of the draft, so diff chapter_draft.md against it to see the fixes it applied. Its new scripts are the files in ${SCR}/${b.key}/ newer than the draft (for example t?r_*.py, ref_* or *_ref*), and ${SCR}/${b.key}/prev_run_notes.md lists its task-list notes, the commands it ran and the edits it made. FIRST copy the partial file to ${SCR}/${b.key}/chapter_final_prev.md. Use all of this as leads, not as facts: verify every applied fix, complete the review of the whole chapter, and finish the job.

Do:
1. Read the draft and the partial final in full, plus the relevant sources (v2.0 outline sections, verdicts, proof_sketches.md, the verification and audit results above, reader notes as needed). Where the chapter and the independent verification disagree, find out which is right and say so.
2. Check every definition, theorem, proof step, constant, citation and number. Re-run the scripts the chapter cites (one at a time, memory-safe). Try to break every inequality numerically and logically (missing hypotheses, normalisation mismatches - especially the eps_mem convention of chapter 1 -, degenerate cases such as d = 2 or s = 0, boundary cases, sign conventions, quantifier order). For complexity statements check the exact problem variant, the reduction type and the citation.
3. Check that the status labels (【已证明】 etc.) are honest, that citations are real (otherwise "（文献待核）"), and that the replacement text for v2.0 does not overclaim. Use one shared counter K.n for all numbered items of the chapter (定义/引理/命题/定理/推论/猜想/注记): no two items may share a number; update internal references if you renumber.
4. Write the corrected chapter to ${SCR}/${b.key}/chapter_final.md (keep what is correct, fix what is wrong, downgrade what cannot be proved to 【数值支持，未证明】 or 【需作者补充定义】, keep the chapter style, do not shorten correct proofs) and ${SCR}/${b.key}/referee_report.md (English) listing every finding with severity, including those of the interrupted run that you confirmed.
5. Put new or fixed scripts in ${SCR}/${b.key}/ (same conventions) and list every script the final chapter references.
Return the structured result.`
}
function cont2Prompt(b) {
  return `${CTX}
${STYLE}
${FACTS}
You are the THEORIST for chapter ${b.ch} (K = ${b.ch}), finishing an interrupted run.
${b.task}

STATE: two earlier theorist runs for this chapter were interrupted by container restarts. All planned computations are done: the scripts t8_*.py in ${SCR}/${b.key}/ and their outputs out_*.txt (two-grid exact and bounds, speed-up definitions, W-cycle scaling, xi = 100 Krylov comparison, warm start, pyramid Fiedler, continuum sympy and lattice). The chapter itself was never saved. ${SCR}/${b.key}/prev_run_notes.md lists the last run's task notes, commands and file writes. Read the scripts and outputs (do not trust them blindly; re-run what you cite, memory-safe, one at a time; if a script is heavy, cut its largest case rather than risk memory), then write the complete chapter. Write the chapter file early and refine it in place (save after each section).

OUTPUT: write the complete chapter (Chinese, style above) to ${SCR}/${b.key}/chapter_draft.md and every script to ${SCR}/${b.key}/ (run every script you reference and quote its actual output). Return: chapter_path, scripts (absolute paths, purpose, key output), claims_checked (every v2.0 claim you checked, with verdict), open_issues, summary_en (<= 250 words).`
}

const KEYS = args.keys
const byKey = Object.fromEntries(BUNDLES.map(b => [b.key, b]))
log(`Chapters: ${KEYS.join(', ')}`)
const results = await pipeline(KEYS.map(k => byKey[k]),
  b => b.key === 'T8'
    ? agent(cont2Prompt(b), { label: `draft-cont:${b.key}`, phase: 'Draft', schema: DRAFT_SCHEMA })
    : Promise.resolve({ resume: true }),
  (d, b) => {
    if (!d) return { key: b.key, draft: null, referee: null }
    const p = d.resume ? resumeRefPrompt(b)
      : refereePrompt2(b, `summary: ${d.summary_en} | open issues: ${(d.open_issues || []).join(' | ')} | scripts: ${(d.scripts || []).map(s => s.path + ' (' + s.key_output + ')').join('; ')}`)
    return agent(p, { label: `referee:${b.key}`, phase: 'Referee', schema: REFEREE_SCHEMA })
      .then(r => ({ key: b.key, draft: d.resume ? null : d, referee: r }))
  },
)
return results
