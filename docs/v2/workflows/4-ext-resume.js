export const meta = {
  name: 'v2-theory-ext-resume',
  description: 'Finish the chapter 8 draft and resume the interrupted referee runs for chapters 5-8 of the 4D-CTF v2.0 work',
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
- Main-session proof sketches and quick checks (memory-lock inequality, Delta4 bounds, d_m=8 resonance gap): /tmp/claude-0/s/273833691320/scratchpad/v2/inputs/proof_sketches.md (check it, do not trust it). Other agents are writing chapters 1-4 in parallel (1 memory-lock inequality with eps_prov = 0.48960496 under the torque normalisation ||grad_U E_s||_F <= eps mu_disc/sqrt2; 2 regeneration chain and T2+NS step certificate; 3 saturation torque ceiling; 4 Protocol 1B correctness); cite them as 第 1-4 章 when you rely on their results.
- Chinese study notes of v1.1 with our critique in section 7: /home/user/4D-CTF/docs/paper-notes-zh.md.
- Detailed v1.1 transcriptions: /home/user/4D-CTF/docs/paper-review/reader-notes/ (A: abstract, §1-2, §7; B: §3.1-3.3 + App. A.1-A.5; C: §3.4-3.5 + A.6-A.13; D: §4 + A.14-A.19; E: §5.1-5.2 + B.1-B.4; F: §5.3-5.4 + B.5; G: §6.1-6.2 + C.1-C.7; H: §6.3-6.4 + C.8-C.12). Agent transcriptions of page images; reader-derived material is mixed in.
- v1.1 per-page text (pdftotext; bold math often missing): /tmp/claude-0/s/273833691320/scratchpad/paper/page_01.txt .. page_82.txt. The PDF: /root/.claude/uploads/2fc8e59a-7eef-544d-be22-648ad7e7d859/258cae81-4D-CTF_v1.1_Paper_EN.pdf (render one page with: pdftoppm -r 200 -f N -l N -png <pdf> <out-prefix>, then view the PNG) when exact formulas matter. Numbered lists in the PDF start with an empty item, so rendered item k+1 = appendix "Part k".
- Verified review scripts you may reuse: /home/user/4D-CTF/docs/paper-review/scripts/V1_framing_claims .. V8_learning (e.g. V2_foundations/b10_sympy_continuum.py, b10_b11_lattice.py; V5_multigrid_speedups/pf.py, d14_twogrid.py, d18_work.py, h36_gap.py; V6_complexity/a04_group_reach.py, a04_np_hard_dag.py, e21_2xor.py, e24_table7.py; V7_language_cls_e5/f26_deltaprod.py; V8_learning/hess_lib.py, h37_q_normalizability.py, g34_gap.py, g35_kernel.py).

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
  { key: 'T5', ch: 5, task: `TASK T5 -> 第 5 章 表达力与复杂度：四象限修订表与可证明的 M0 分离定理
Scratch dir: ${SCR}/T5. Review ids: F26 (critical: v1.1 Thm 5.18 unproven, E5 never run), A01, A02, F27, A04, E19, E20, E21, E24, E25. v2.0 §1, §5 (complexity bullet), §10.2 item 7.
Required:
1. Corrected complexity statements, each with a proof or a precise citation (verify citations with web search if available; otherwise "（文献待核）"):
 (a) fixed finite group, walk reachability on the covering graph: NL-complete for directed graphs; when every edge is usable both ways with U_uv = U_vu^T (v2.0 §5 stores reverse edges as transposes) the covering graph is undirected, so the problem is in L (Reingold 2008) and L-complete; check whether the v2.0 domain restrictions (no-s-return, absorbed-t) keep it an undirected reachability problem; correct "定群游走 NL-c" for 4D-CTF's own setting.
 (b) pigeonhole K_m T_passes = Omega(K_hom): a lower bound for the slot-algorithm class only, not a complexity-class statement.
 (c) directed simple paths with a group constraint: NP-complete (even for Z2: LaPaugh and Papadimitriou 1984, even simple path); the undirected simple-path variant too.
 (d) scaling S_k: PSPACE-complete only with a binary length bound (Jerrum 1985); unrestricted walks with explicit S_k labels: NP-complete (in NP via the SCC coset structure + Schreier-Sims; NP-hard on layered DAGs); in P on strongly connected or undirected graphs. Correct "可扩展 S_k PSPACE-c".
 (e) E19 ("captures all of P" needs P subset of DSPACE(n)), E20 (the "directed reachability" mechanism decides undirected connectivity under (5.2)), E21 (2-XOR is in L, L-complete; not ⊕L-complete), E24 (Table 7 entries are lower bounds), E25 (no update map): replacement statements, noting where the outline is silent.
2. Transformer comparison (A01, F27): precise statements with citations: log-precision fixed-depth transformers without CoT are in uniform TC0 (Merrill and Sabharwal 2023, TACL); the S5 word problem is NC1-complete (Barrington 1989); so they cannot solve it for all lengths unless TC0 = NC1; polynomial-length CoT gives exactly P (Merrill and Sabharwal, ICLR 2024); linear-length CoT suffices for regular languages, hence S5 tracking. Linear RNNs/SSMs with negative eigenvalues or products of Householder transitions can track S5 (e.g. Grazzi et al. 2025; Siems et al. 2025, DeltaProduct) - so a separation can only be stated against TC0 models. Say what "RDT" in v2.0 §5 should mean (looped / recurrent-depth transformer) and its class.
3. Theorem (provable M0 separation, replacing v1.1 Thm 5.18 as far as possible): e.g. the M0 coprocessor (d_m = 6 or 8, crystal regeneration with entry/exit gates as in chapters 1-2, finite b-bit arithmetic with b >= b0) computes all prefix products of any S5 word of any length N exactly, with O(1) state and O(1) work per token, robust to analog write noise up to the chapter-2 admissible bound; no uniform TC0 family (in particular no log-precision fixed-depth transformer without CoT) does so unless TC0 = NC1. Prove it with every dependency explicit (chapter 1-2 results; a rounding analysis - what b0 keeps the gates valid; derive or cite). Be explicit about what is NOT separated (CoT transformers, linear RNNs with negative eigenvalues, DeltaProduct) and that E5 (NAG-Maze, F32) is still not run.
4. A02 "four-way separation": give a formal capability definition (properties P1-P4 with precise quantifiers) and a capability theorem saying which 4D-CTF component provides which (with proofs/citations), replacing "joint separation" rhetoric; state the hybrid (discrete + continuous) nature openly (WRITE latch, Protocol 1B, 3A gate, Revolve O(log T) memory).
5. Replacement text for v2.0 §1 items 1 and 3 and the §5 complexity bullet, plus a corrected four-quadrant table.
Small scripts where useful (undirectedness of the covering graph with transpose reverse edges; Schreier-Sims membership; exact prefix-product tracking with noisy writes using a simple implementation of the regeneration step).` },
  { key: 'T6', ch: 6, task: `TASK T6 -> 第 6 章 学习与统计：可归一化 Gibbs 测度、SLCV-RB 与 IR-Coarse RB 的严格陈述、反模糊与自由能非负性
Scratch dir: ${SCR}/T6. Review ids: H37, G34, G35, A07, F28 (v1.1 Thm 6.2, 6.3, 6.10, C.2, C.9). v2.0 §7 (F_CH, Phi_MH, anti-blur), §8 (learning table), §10.2 item 5.
Required:
1. H37: v2.0 keeps E_gate^comp = sum_e mu_w KL(w~_e || w~_e^base), which is bounded in the gate logits q, so exp(-E/T) is non-normalisable in q whenever q is sampled. Give the fix (confining prior (kappa_q/2) sum (q_e - q_e^base)^2, or frozen gates eta_q = 0 while sampling, or compactified gates with a proper reference measure) and prove: Z < infinity (lower bounds for every energy term: quartic Higgs, compact U, Gaussian v, quadratic q; treat the lambda^(1) = 0 wavelet slots and v2.0's saturated mem terms), the Fokker-Planck stationary solution is then a probability density, and the score-covariance identity (v1.1 (6.22)) holds under explicit dominated-convergence conditions. Check which v2.0 learning rule (§8) actually samples q.
2. G34, G35: lambda_gauge is a per-edge anchor curvature; the global lambda_min depends on pinning (~V^-2 on a chain with single-point pinning; size-uniform only with a Theta(L^D) pinned surface frame) - precise statement; dim ker Hess = (6.5) + b1 * C(d-1, 2) when the beta > 0 plaquette complex has b1 > 0 (verdicts lines 1079-1236; scripts/V8_learning/g35_kernel.py). Determine whether v2.0's "纯 2D 平移等变灰质" and "2D 环网" mean periodic boundaries (torus, b1 = 2) and state the consequence for the comp sector.
3. SLCV-RB (v2.0 Thm C.1): formalise a finite-batch estimator with M >= 2 samples and K_loc >= 1 local replicas; prove unbiasedness and Var <= Var_Global for the FULL symmetrisation (U-statistic / Rao-Blackwellisation over exchangeable sample labels; law of total variance). State exactly the assumptions (exchangeability, exact symmetrisation, the conditioning sigma-algebra); "any loss, any nonlinear potential" is fine under these. Give a counterexample where a partial symmetrisation increases variance (the outline reports 0.583x for Partial-SLCV on a contrastive loss).
4. IR-Coarse RB (v2.0 Thm C.4): decomposition phi = phi_UV + P c with phi_UV in a fixed complement of range(P); for quadratic energies (Gaussian Gibbs) the conditional law of c given phi_UV is Gaussian with mean -(P^T H P)^{-1} P^T H phi_UV and covariance T (P^T H P)^{-1} (in the right metric) - prove the RB estimator is unbiased and variance-reducing for ANY full-column-rank P. Show with an explicit 1-D/2-D quartic counterexample that the Gaussian closed form under a non-quadratic energy is biased; give the correct general statement (exact conditional law, or a control variate with zero mean under the true measure, or an inner MCMC step as v2.0 §10.2 item 5 says). Reconcile v2.0 §8 ("对任意近似正交延拓子 P 严格零偏且无条件降噪") with §10.2 item 5 and write corrected wording.
5. Anti-blur (A07, F28; v2.0 §7 last bullet): Delta E_blur = lambda/4 and low-T Gibbs/Langevin samples concentrate near minima (give a quantitative concentration bound), but the mode weights are proportional to exp(-F_k/T) (basin free energies), not p_data, unless the energy is trained to match; the EBT/MSE "100% blur" baseline is by construction. Proposition + corrected wording.
6. Non-negativity of F_CH (v2.0 §7): Phi_MH >= 0 needs Phi_0 >= sup_x [(1/beta) log sum_mu exp(beta k_mu^T x) - (gamma_q/2) |x|^2] (give an explicit bound); L_cort >= 0 FAILS as written because E_anchor^spec = -(1/2) sum mu_U ln det(c_U I + sym(...)) is negative at U = U_base (-(mu_U d_c/2) ln(c_U + 1) per edge-head) - give the corrected constant offset so F_CH >= 0, and check every other term.
7. PO-EP (v2.0 §8 last row): state and if possible prove that for persistent limit cycles the passive open-loop echo with positive damping and reversed gyroscopic term (G -> -G) is stable ("精确等谱 Floquet 稳定") and that the relative error is ~3.413/Q at high quality factor; otherwise mark underdetermined with the exact missing definitions.` },
  { key: 'T7', ch: 7, task: `TASK T7 -> 第 7 章 结构良定性与离散时间动力学：MH-FatRG 头数翻倍的跨层链接、耗散积分器、6A 交接
Scratch dir: ${SCR}/T7. Review ids: B09, E25 (and A02's "single variational equation" point). v2.0 §2.1, §2.2, §3.1 item 3, §3.2, §6 (6A, 6B), §9 IF6.
Required:
1. B09 under v2.0's MH-FatRG (K_{z+1} = 2 K_z heads of fixed dimension d_h, 4 children per parent, two parent slots (0)/(1) as in v2.0 §3.1 item 3): an explicit well-typed definition of every inter-layer link (which parent head ties to which child head; each link an SO(d_h) block between equal-dimension fibers); E_RG^perp rewritten in well-typed form with the eps_c signs; proof that flat sectors admit zero-energy configurations (zero frustration) for any flat bundle; recount of state, connection storage and bisection bandwidth (v2.0 §2.1: Theta(L d0 log2 L), < 2x matter state, < 4x connection storage, max degree <= 9, V_Omega < 4N/3). Read the B09 verdict (lines 239-261) and v1.1 eqs. (3.16)-(3.18) in reader-notes/B_*.md. If several natural typings exist, compare and recommend one.
2. Dissipation (v2.0 §3.2): restate with exact hypotheses (M_i > 0 constant, Gamma_i > 0, kappa_ji = -kappa_ij with U_ji = U_ij^T so that G(U)^T = -G(U), J = 0) and prove dL/dt = -sum v^T Gamma v - eta_q ||grad_q E||^2 - eta_U ||grad_U E||^2 <= 0; prove "no periodic orbits / no Hopf bifurcation" via a strict Lyapunov function + LaSalle (state the needed strictness), and what fails when J != 0 (WRITE phase).
3. E25: a discrete-time update map for (phi, v, q, U) with a PROVABLE discrete dissipation inequality L_{n+1} <= L_n for J = 0: e.g. discrete-gradient (Gonzalez or Itoh-Abe) treatment of the potential, implicit midpoint for the gyroscopic term (energy-neutral), and a Cayley or T2+NS retraction for U compatible with the discrete gradient (analyse carefully, or use an energy-decreasing Armijo step on U). Prove the inequality, give the per-step cost, and a cheaper explicit splitting with its energy-error order. Relate to v1.1 Thm 6.8(4) (Strang/Cayley splitting) and v2.0's T2+NS. Provide a small reference implementation on a toy lattice demonstrating monotone L.
4. 6A handoff (v2.0 §6, IF6): define precisely the persistent fine-level state (phi_tot, v_tot, M0), the coarse basis P_k as a cache, and the refresh P_k -> P_{k+1} using P_{k+1}^{+,(M0)} := (M0^{1/2} P_{k+1})^+ M0^{1/2} with a residual adjustment; prove Delta phi_tot = 0 and Delta v_tot = 0 for ANY P_{k+1} (non-orthogonal, rank-deficient, zero) and the work decomposition Delta E_tot = Delta W_phys + 0_coord, explaining that this holds by construction. Then state "6B: a coarse level cannot carry independent rotational physical mass (Schur-complement impossibility)" in a precise form and prove it, or mark underdetermined.
5. Hybrid character (A02): list every discrete/algorithmic component in v2.0 (3A gate with Hungarian decoding, versioned edge table, certificates, Revolve, gates, S0-S6 lifecycle) and state precisely which statements concern the continuous field equations and which the algorithmic layer; propose wording for v2.0 §1 that avoids "single variational equation" overclaims.` },
  { key: 'T8', ch: 8, task: `TASK T8 -> 第 8 章 AG-MG 与连续极限的修订陈述
Scratch dir: ${SCR}/T8. Review ids: A05, D14, D18, H36, B10, B11 (and the V5 additional finding on Thm 4.8(2) vs 48.8x). v2.0 §6 (first and third bullets), §10.1 row exp_agmg_timing.
Required:
1. Definitions: per-cycle rate ratio kappa_cyc = ln rho_W / ln rho_bare (v1.1 Table 4); iteration-count ratio (v1.1 Table 11, Bare/Iters); work-normalised speedup kappa_work = kappa_cyc * W_bare / W_W (W in fine-level matvec equivalents); wall-clock ratio. Classify every v2.0 speedup number (84.0x-143.6x uniform, 83.6x-143.5x scrambled, 4.00x FLOPs and 1.41x wall clock vs oracle Chebyshev at xi = 100, warm start 3.6x-12.2x, rho_W = 0.4636 after drift, Haar glass 24-61x) by definition; check consistency with v1.1 Table 4 / Table 11 (reader-notes/D_*.md) and with our work measurements (scripts/V5_multigrid_speedups/d18_work.py: W-cycle work 6.7-10.9 W0 uniform) and D14 (static/1-slot rho must equal rho_bare = 0.994412, i.e. 1.00x; v2.0 says 1.000x).
2. "Scale-independent W-cycle acceleration": what is true (for fixed correlation length xi, L-uniform two-grid/W-cycle bounds = robustness for massive problems) and what needs separate evidence (critical scaling xi ~ L); evaluate v2.0's xi = 100 comparison (a Chebyshev method with exact spectral bounds is an "oracle"; conjugate gradients is the natural Krylov baseline) and give corrected wording.
3. Two-grid theory for the uniform pi-flux operator with the 2-slot (two-valley) coarse space: a rigorous statement and proof of the approximation property (both valleys (0,0), (0,pi) captured) and a two-grid convergence bound via local Fourier analysis or the Xu-Zikatanov identity; compare with the measured rho_2G = 0.3971 / 0.4489 (L = 8/16; scripts/V5_multigrid_speedups/d14_twogrid.py). If fully rigorous bounds are out of reach, give the LFA computation and mark the status.
4. H36: corrected warm-start theorem: k_warm = O(log(1/tol)/log(1/rho) + log(1/Delta_gap)) with the Davis-Kahan hypothesis 8 eps_U << Delta_gap and Delta_gap ~ L^-2 (scripts/V5_multigrid_speedups/h36_gap.py: 0.110 at L = 16 down to 0.0033 at L = 128), so not volume-independent; relate to v2.0's "drift warm start 3.6x-12.2x, fixes the L = 64 stall, rho_W = 0.4636".
5. Check v2.0 §6's "on a flat bundle volume-matched RG gives lambda_2 = Theta(1/log^2 L)": identify the operator (graph Laplacian on the pyramid with weights 4^z?), test numerically for L = 8..128, derive or refute the scaling.
6. v1.1 Thm 4.8(2) (66x-143x) vs the domain-wall L = 32 value 48.8x: corrected scope statement.
7. B10/B11 (continuum limit; the outline is silent): the corrected continuum gauge equation (sign-corrected gradient flow of E_YM + E_m with the halved current coefficient) and a scaling of beta(z), w, eta under which both the Yang-Mills and the matter-current terms survive; give it as replacement text for v1.1 Thm 3.9/(3.22) in case the author keeps a continuum-limit statement; verify with sympy (reuse ideas from scripts/V2_foundations/b10_sympy_continuum.py and b10_b11_lattice.py).` },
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
