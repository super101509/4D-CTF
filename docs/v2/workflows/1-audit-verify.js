export const meta = {
  name: 'v2-audit-verify',
  description: 'Audit 4D-CTF v2.0 outline against the 37 verified v1.1 concerns; independently verify v2.0 claims (regeneration algebra, representation theory, field-theory statements)',
  phases: [
    { title: 'Verify', detail: 'independent checks of v2.0 claims by cluster' },
    { title: 'Audit', detail: 'status of every verified v1.1 concern in v2.0' },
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
- Verified review scripts you may reuse: /home/user/4D-CTF/docs/paper-review/scripts/V1_framing_claims .. V8_learning (e.g. V3_memory_lock_chain/check_327*.py; V4_routing_protocol/protocol1b.py; V5_multigrid_speedups/pf.py, d14_twogrid.py; V8_learning/hess_lib.py).

Ground rules:
- /home/user/4D-CTF is READ-ONLY for you (a hook flags uncommitted changes). Write every file under your scratch directory (given in the task).
- Scripts: runnable from any cwd (import siblings via sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))), print results to stdout, write nothing into the cwd, run with "OMP_NUM_THREADS=1 python3 -I script.py". numpy, scipy, sympy, networkx are installed. Single process; keep each run under ~5 minutes (other agents share 4 CPUs).
- Be exact and adversarial. If a v2.0 claim is underdetermined (definitions missing), state the reading(s) you tested and mark it underdetermined instead of guessing. The outline is a summary: silence on a v1.1 item means "outline silent", not "removed".
- Prove what can be proved; test every inequality you assert numerically (random + adversarial optimisation) and report margins.
- Never put model names, personal names, e-mail addresses or other personal data in any file.
`

const SCRIPT_LIST = { type: 'array', items: { type: 'string' } }
const VERIFY_SCHEMA = {
  type: 'object',
  properties: {
    claims: { type: 'array', items: { type: 'object', properties: {
      cid: { type: 'string' }, v20_section: { type: 'string' }, claim: { type: 'string' },
      verdict: { type: 'string', enum: ['verified', 'verified_with_caveats', 'partially_refuted', 'refuted', 'underdetermined', 'not_checkable'] },
      method: { type: 'string' }, evidence: { type: 'string' }, corrected_statement: { type: 'string' },
      severity_if_wrong: { type: 'string', enum: ['high', 'medium', 'low', 'none'] },
      scripts: SCRIPT_LIST },
      required: ['cid', 'v20_section', 'claim', 'verdict', 'method', 'evidence', 'corrected_statement', 'severity_if_wrong', 'scripts'] } },
    derivations_md: { type: 'string' },
    open_questions: { type: 'array', items: { type: 'string' } },
    summary: { type: 'string' },
  },
  required: ['claims', 'derivations_md', 'open_questions', 'summary'],
}
const AUDIT_SCHEMA = {
  type: 'object',
  properties: {
    items: { type: 'array', items: { type: 'object', properties: {
      id: { type: 'string' }, v11_issue: { type: 'string' },
      status: { type: 'string', enum: ['resolved', 'partially_resolved', 'unresolved', 'outline_silent', 'claim_withdrawn', 'new_conflict'] },
      v20_evidence: { type: 'string' }, residual_problem: { type: 'string' }, recommended_fix: { type: 'string' },
      fix_type: { type: 'string', enum: ['wording_scope', 'proof_gap', 'math_error', 'spec_gap', 'design_change', 'experiment_needed', 'none'] },
      priority: { type: 'string', enum: ['high', 'medium', 'low'] },
      rigorous_fix_feasible: { type: 'string', enum: ['yes', 'partial', 'no', 'n/a'] },
      notes: { type: 'string' } },
      required: ['id', 'v11_issue', 'status', 'v20_evidence', 'residual_problem', 'recommended_fix', 'fix_type', 'priority', 'rigorous_fix_feasible'] } },
    additional_findings: { type: 'array', items: { type: 'object', properties: {
      group: { type: 'string' }, finding: { type: 'string' }, status: { type: 'string' }, comment: { type: 'string' } },
      required: ['group', 'finding', 'status', 'comment'] } },
    new_issues: { type: 'array', items: { type: 'object', properties: {
      v20_section: { type: 'string' }, issue: { type: 'string' },
      severity: { type: 'string', enum: ['high', 'medium', 'low'] }, evidence: { type: 'string' } },
      required: ['v20_section', 'issue', 'severity', 'evidence'] } },
    summary: { type: 'string' },
  },
  required: ['items', 'additional_findings', 'new_issues', 'summary'],
}

const VERIFY = [
  { key: 'VB', task: `TASK VB: verify v2.0 §4.2 regeneration algebra, gates and step counts. Scratch dir: ${SCR}/VB.
Work independently first: do NOT read proof_sketches.md until you have your own results; then compare.
Claims (give each a cid VB-n):
1. Lemma B.1: Gram identity T2(A)^T T2(A) - I = (1/4) A^4 (PSD) and det T2(A) >= 1 for skew A, T2(A) = I + A + A^2/2; delta_2(T2) <= ||A||_F^4/16 and delta_perp(T2) <= ||A||_F^4/(8 sqrt2) (test the readings delta_2 = spectral norm and delta_perp = Frobenius norm of T^T T - I, and others if those fail); global cubic polar-angle distortion ||Delta2(A) - A||_F <= ||A||_F^3/12 where exp(Delta2(A)) = polar(T2(A)) - prove for ALL A (not only small), find the worst case; "exact off-manifold defect propagation, generator deviation, fifth-order polar-factor commutator bounds" (mark underdetermined if undefined); the epsilon_4 transport bound |Delta4(Q) - Delta4(X)| <= epsilon_4(d, delta) = sqrt(d)(M_X^3 + M_X^2 + M_X + 1) eta_perp(delta), Q = polar(X): find the reading that makes it true (M_X = max |X_ab|? eta_perp = a bound on ||X - Q||_F in terms of delta?) and test adversarially.
2. R_NS(Y) = (1/2) Y (3I - Y^T Y): exact identity R^T R - I = -(1/4) E^2 (3I - E) with E = Y^T Y - I; delta_perp,+ <= ((3 + delta_2)/4) delta_perp^2; det sign and polar factor preserved exactly for singular values in (0, sqrt3); what happens at/above sqrt3.
3. "Each step only 5 matrix multiplications": count GEMMs in A_k = h mu skew(X^T X^{o3}), Y = X(I + A + A^2/2), R_NS(Y) with m = 1 (the Hadamard cube is not a GEMM).
4. Lemma B.2 and converse (§4.2 item 2): (a) global entry Delta4(Q) < 1 => nearest P0 in B_d^+ and phi < pi/4 (phi = d_F(Q,P0)/sqrt2); (b) "min over phi >= 45 deg of Delta4 = 1.000071" (is the infimum exactly 1, attained at a 45-degree coordinate-plane rotation?); (c) forward bound Delta4(Q) >= sin^2(2 phi); (d) Delta4 <= 0.960 => d_F <= 0.968339 < s_crit and Delta4 <= 0.413 => d_F < 0.493649 and theta_max < 20 deg; (e) reverse bound Delta4(Q) <= 4(d - tr(P^T Q)) = 2||Q - P||_F^2 <= 2 d_F^2 with "max measured ratio 1.999966 <= 2"; (f) s_exit,conv = sqrt((0.413 - eps_4)/2) ~ 0.454379. Adversarial numerics d = 3..16 for (a)-(e); give proofs where you can.
5. Theorem B.3 triple gate: verify both spoofing examples ((8/7)^{1/4} diag(R(45 deg), I_4) passes Delta4 and det but fails delta_perp; diag(-1, 1, ..., 1) passes delta_perp and Delta4 but fails det); prove or refute SUFFICIENCY: det > 0, delta_perp(X) <= delta_inv and Delta4(X) <= 0.960 - eps_4 imply polar(X) lies within d_F <= 0.968339 of a unique P in B_d^+; search for other spoofs (near-orthogonal X near a 45-degree midpoint, multi-plane) that pass all three gates yet lie outside the basin.
6. Step counts (§4.2 item 4): implement the scheme X_{k+1} = R_NS^m(X_k T2(A_k)), A_k = h mu skew(X_k^T X_k^{o3}), mu = 8, shells h = (0.0025, 0.020, 0.045), m = 1, delta_inv = 1e-5 (infer the shell-switching rule; report your inference). Search adversarially (optimise the starting direction at the entry boundary Delta4 = 0.960; d = 6, 8, 16; 1-plane, equiangular 3-plane, random) for the maximum number of steps to reach Delta4 <= 0.413; compare with the outline's empirical worst case 88 and the "proved" 309/308/219/221. Also an FP32 run for d = 8 (outline: 88 steps, final defect 1.73e-7).
7. §10.2 item 4: "the zero-oracle entry gate admits at most 17.23 deg per plane on an equiangular 3-plane rotation (14.66 deg on a 4-plane, d_m = 8)": reproduce and compare with s_crit.` },
  { key: 'VC', task: `TASK VC: verify v2.0 §4.3 representation theory, Gate-4 claims and §5 resonance spectra. Scratch dir: ${SCR}/VC.
Conventions: S5 irreps 1_+, 1_- (sign), 4_+ (standard), 4_- = 4_+ (x) sign, 5_+, 5_- = 5_+ (x) sign, 6. State which 5 you call 5_+ by its character on a transposition, and check that the outline's labelling is consistent (e.g. the action on the 6 Sylow-5 subgroups is 1_+ + 5_?).
Claims (cid VC-n):
1. Thm A.1: the real monomial (signed-permutation) indecomposable atoms of S5 of degree <= 8 are exactly 7: 1_+, 1_-, 1_+ + 1_-, 1_+ + 4_+, 1_- + 4_-, 1_+ + 5_-, 1_- + 5_+. Prove via induced representations Ind_H^{S5} chi with chi: H -> {+1,-1}, [S5:H] <= 8 (enumerate subgroups up to conjugacy; compute characters).
2. Faithful representations S5 -> SO(6): exactly 4 (1_+ + 1_- + 4_+, 1_+ + 1_- + 4_-, 1_+ + 5_+, 1_- + 5_-), the first two monomial and the last two not. SO(8): exactly 12, 6 monomial (including 3*1_+ + 1_- + 4_+ and a Sylow-5 atom) and 6 non-monomial (1_+ + 1_- + 6; three of type 4_a + 4_b; 3*1_+ + 5_+ and 3*1_- + 5_-). Verify by enumeration (det = +1 via determinant characters; faithful iff A5 acts nontrivially).
3. The "floors": 0.381922 for 1_± + 5_± (and 3*1_± + 5_±), "exactly 0.600000" for 1_+ + 1_- + 6, 0.628647 for 4_± + 4_±, 0 for monomial reps. Find a definition reproducing these numbers, e.g. min over orthogonal bases Q in O(d) of the mean (or max) over the 120 group elements of Delta4(Q rho(g) Q^T) (or of E_disc/mu, or normalised by d); use many-start optimisation on O(d); report which definition matches (is 0.381922 perhaps (3 - sqrt5)/2 = 0.381966, i.e. an under-converged optimum, or something else?). Prove: a representation is monomial in some orthonormal basis iff its floor is 0.
4. Thm A.2: (a) C_skew = sym(sum_n w_n (R_n - R_n^T)^T (R_n - R_n^T)) has kernel exactly the sum of the 1-dimensional isotypic components "for any weight tilt" - prove or find the needed condition (e.g. the support of w must not consist only of involutions); (b) the identity det(M_n^-) M_n^- = M_n^+ (define M_n^± sensibly, e.g. the 4_- and 4_+ blocks, rho_-(g) = sgn(g) rho_+(g); check); (c) the cubic moment F3(x) = mean_n (x^T M_n x)^3 vanishes identically on 4_- ("F3 = 0 collapse") and the two-branch fix; (d) the odd-parity Reynolds operator D_odd splitting.
5. Thm A.3: the double Cayley parametrisation R = C(A1) C(A2), C(A) = (I - A)^{-1}(I + A), is surjective onto SO(d) (prove; a single Cayley map misses rotations with eigenvalue -1); what does the readiness gate Ready = (S1_tok_exact = 120/120) and (min_n sigma_min(Q4^T R_n Q4) >= 0.50) guarantee ("homomorphism collapse")? Mark underdetermined parts.
6. Resonance spectra (§5): M(P,Q) = tr(P^T Q)/d_m over distinct pointers for d_m = 6 (rho(S5) in B6+) and d_m = 8 (rho(S5) < rho(S7) < B8+, rho(S7) < B8+, and the 3*1_+ + 1_- + 4_+ embedding); the outline claims gaps (0.50, 1.00) and (0.75, 1.00) with tau = 0.75 and 0.875. Compute exactly via characters.
7. Codebook cost (§4.3 item 4): "S10 needs 3.35 GB / > 230 ms": compute the storage of all 10! elements as dense matrices in SO(10) or SO(11), FP32/FP64, see which matches, and comment (decoding a signed permutation needs no codebook: argmax/Hungarian decoding, as the outline itself uses in §5 IF3).` },
  { key: 'VD', task: `TASK VD: verify v2.0 §1-§3 statements that the theory chapters do not cover. Scratch dir: ${SCR}/VD.
Claims (cid VD-n):
1. §2.1 counts: V_Omega = sum_z N/4^z < 4N/3; max degree <= 9; MH-FatRG with K_{z+1} = 2 K_z: matter state < 2x base level, connection storage < 4x base, bisection bandwidth Theta(L d0 log2 L). Derive exactly (state assumptions: number of levels, which edges exist).
2. §2.1 rule D.4 (MGG shortcuts): numbers (condition number 566.69 -> 39.09, coarse nonzero blocks 80/256 -> 112/256, exact two-level rate 0.3971 -> 0.7353, 5-point truncation error 18.32% with rho = 0.7377, 2.629). Note 0.3971 equals our verified 2-slot pi-flux rho_2G at L = 8 (scripts/V5_multigrid_speedups/d14_twogrid.py). Try to reproduce the pure-2D baseline numbers (condition number of the 8x8 scrambled pi-flux SO(4) operator; nonzero coarse blocks) with scripts/V5_multigrid_speedups/pf.py; mark the MGG-specific numbers underdetermined unless you can reconstruct the setup.
3. §2.2 rule D.1: sig on a 2D torus with curved transport: "cond(H_curv) = 14.40 on a 4x4 grid, smallest singular value down 96.71%" vs pure-gauge flat "cond = 1.0000, 0 deg distortion". Prove the flat statement (with U_ij = g_i g_j^T every path transport equals g_t g_s^T, so the multi-path linear channel is a positive multiple of an orthogonal matrix); build the natural curved model (sum of path-ordered transports over equal-length shortest paths) and check qualitatively; the XY-tree + DFE numbers (100.0% vs 63.75%) are underdetermined unless a natural toy reproduces them.
4. §2.3: residual gauge group (B_d^+)^{V_Omega}; the "single-edge 45-degree counterexample S4: 6 -> 5, E_disc = mu/4" (interpret; check E_disc = mu/4 for a 45-degree coordinate-plane rotation); Option B: U~_ij = F_i^T U_ij F_j is invariant under F_i -> g_i F_i, U_ij -> g_i U_ij g_j^T (prove); "the dissipation theorems only need G(U) = -G(U)^T" (check what else is needed).
5. §2.2: "beta/mu_disc >= 0.10 erases the 5-cycle memory C5": build the natural toy (a 5-cycle of mem links holding a nontrivial holonomy under a Wilson curvature penalty beta plus E_disc mu) and find the threshold; report whether ~0.10 is reproduced or underdetermined.
6. §3.1: anchor term: dimension-independent peak restoring angle 155.38 deg for c_U = 1.1, valley curvature mu_U/(2(c_U + 1)) - derive both; E_disc minimum set exactly B_d^+; Wilson term relative to base holonomy.
7. §3.1 item 3: zero frustration of the mixed-scaling Haar-wavelet RG cell (eps_c = (+1,-1,+1,-1)): for flat bundles both slots admit zero-energy configurations; check with and without Psi_R.
8. §3.2: (a) "the pure velocity Lorentz force Gv preserves the Gibbs measure but does not accelerate 1-D Kramers escape" (in 1-D, G = 0; what is known in >= 2-D; mark literature claims "（文献待核）" if unsure); (b) "slow heads with layered gamma~(z) gain +31.9%-3.54x by cross-layer siphoning" (underdetermined?); (c) RG scaling laws w, beta ~ 4^z, m(z) = 4^z tau0^2 e^{2 alpha_tau z}, gamma(z) = 4^z gamma0 e^{-alpha_gamma z}: compute gamma~(z) = gamma/m, the critical-damping condition per level, and consistency with "fast heads homogeneous gamma~, Pe_gyro <~ 1".
9. §1 hard boundary 1: "a continuous PDE on a fixed-degree 3D nearest-neighbour static graph cannot route a worst-case Rent p = 1 permutation with O(1) fiber width in O(N log N)": state the standard bisection argument precisely (3D mesh bisection Theta(N^{2/3}); time Omega(N^{1/3}); total work Omega(N^{4/3})) and say whether the statement is correct as written.
10. §1 hard boundary 2 ("Shannon analog-digital separation: continuous semantic payload drifts as Theta(sqrt(N) sigma)"): state the precise random-walk model under which this holds and whether it is a theorem or a heuristic.` },
]

const AUDIT = [
  { key: 'audit-V1-V4', groups: 'V1 (A01 A02 A06 A07 A08 F27; verdicts lines 1-238), V2 (B09 B10 B11; lines 239-338), V3 (A03 C12 C13 E22 G33 F29; lines 339-510), V4 (D15 D16 D17; lines 511-680)' },
  { key: 'audit-V5-V8', groups: 'V5 (A05 D14 D18 H36; verdicts lines 681-846), V6 (A04 E19 E20 E21 E24 E25; lines 847-911), V7 (F26 F28 F30 F31 F32 E23; lines 912-1078), V8 (G34 G35 H37; lines 1079-1236)' },
]

function verifyPrompt(v) {
  return `${CTX}
${v.task}

For each claim: verdict, method (proof or computation), evidence (key numbers, script outputs, margins), corrected statement if needed, severity if wrong, script paths. Put any derivations/proofs in derivations_md (Markdown + LaTeX). Return the structured result.`
}
function auditPrompt(a) {
  return `${CTX}
TASK ${a.key}: audit. Scratch dir: ${SCR}/audit (only if you need to write something).
For every verified concern in ${a.groups}, and every bullet in those groups' "Additional findings":
1. Read its verdict in verdicts-en.md.
2. Find what v2.0 says about the same theorem / claim / mechanism (names change: Protocol 1B = "机制 1B"/"协议 1B"; the eps_mem < 1/2 lock = §4.1 "全维数无采样缺口解析锁定定理" with eps_prov = 0.4896; WRITE/RELAX/READ = the S0-S6 lifecycle in §9; AG-MG = §6 "6A-Precond"; R-GEP and learning = §8; E5, Thm 5.18, Table 1 and complexity = §1, §5, §10).
3. Classify the status (resolved / partially_resolved / unresolved / outline_silent / claim_withdrawn / new_conflict), quote v2.0 evidence (section + short Chinese quote), state the residual problem precisely, the recommended fix (exact corrected wording where possible, or the missing theorem/proof), fix type, priority, and whether a rigorous fix is feasible now (one line on how).
4. List NEW issues you notice in the v2.0 sections related to your groups (contradictions, undefined symbols, overclaims, numbers inconsistent with v1.1 verified values), with severity and evidence.
Hints to verify, not trust: v2.0 §5 separates no-CoT transformers (subset of TC0) from CoT/RDT (P) (A01); Protocol 1B certificates now say UNSAT_IN_DOMAIN with a declared domain (absorbed-t, no-s-return, K_m, H) (D15); the AG-MG headline is now "84.0x-143.6x" plus a FLOP comparison at xi = 100 (A05, D18); §6 disclaims crossing NP-hard nonlinear barriers (A06); §4.1 claims a full-dimension proven lock threshold eps_prov = 0.4896 (A03, C12) - the main session reconstructed a proof of its key inequality (proof_sketches.md §1), so treat A03/C12 as "resolved pending a written proof" unless you find otherwise; §3.1/D.3 add Psi_R saturation and Scheme 5A slot-1 decoupling (F29); the d_m = 8 resonance gap stated in §5 is wrong (proof_sketches.md §6).
Other teams are writing the actual fixes; your job is the complete and accurate status table. Return the structured result.`
}

log('Launching 3 verification agents and 2 audit agents (concurrency 2).')
const thunks = [
  ...VERIFY.map(v => () => agent(verifyPrompt(v), { label: `verify:${v.key}`, phase: 'Verify', schema: VERIFY_SCHEMA }).then(r => ({ key: v.key, result: r }))),
  ...AUDIT.map(a => () => agent(auditPrompt(a), { label: a.key, phase: 'Audit', schema: AUDIT_SCHEMA }).then(r => ({ key: a.key, result: r }))),
]
const out = await parallel(thunks)
const failed = out.map((o, i) => (o && o.result) ? null : i).filter(i => i !== null)
if (failed.length) log(`Agents with no result: ${failed.join(', ')}`)
return out
