# 4D-CTF v1.1 — adversarial verification of first-pass concerns (full verdicts)

> Machine-generated record of the second review round. Eight skeptic agents each took one topic group of the 37 major/critical concerns raised by the first-pass readers and tried to **refute** them: re-reading the original page images, re-deriving, and writing independent numerical scripts (in `scripts/`). Outcome: **27 confirmed, 10 partially confirmed, 0 refuted.** In every case the *corrected statement* below supersedes the wording of the original concern (verifiers also adjusted details of "confirmed" ones). Page numbers are PDF page numbers. The Chinese summary is §7 of `../paper-notes-zh.md`.

> Note: many numbered lists in the paper render with an empty first item "1.", so the rendered item numbers are offset by one from the "Part k" labels used in the proofs; verdicts below say which convention they use when it matters.

| Group | Concerns | Verdicts |
|---|---|---|
| V1 — Framing claims (Tables 1/8, four-way thesis, baselines, reproducibility) | A01 A02 A06 A07 A08 F27 | A01: confirmed, A02: partially confirmed, A06: confirmed, A07: partially confirmed, A08: partially confirmed, F27: partially confirmed |
| V2 — Section 3 foundations (vertical links, continuum limit) | B09 B10 B11 | B09: confirmed, B10: confirmed, B11: confirmed |
| V3 — Memory-lock chain (Thm 3.14 → 3.15 → 5.2 → 5.14 → 6.8) | A03 C12 C13 E22 G33 F29 | A03: confirmed, C12: confirmed, C13: confirmed, E22: confirmed, G33: confirmed, F29: confirmed |
| V4 — Routing (Protocol 1B, spinodal KL fracture) | D15 D16 D17 | D15: confirmed, D16: confirmed, D17: partially confirmed |
| V5 — AG-MG speedups (Table 4, work, warm start) | A05 D14 D18 H36 | A05: confirmed, D14: confirmed, D18: partially confirmed, H36: partially confirmed |
| V6 — Complexity claims (PSPACE, P, NL, ⊕L, VLSI, Def 5.1) | A04 E19 E20 E21 E24 E25 | A04: confirmed, E19: confirmed, E20: confirmed, E21: confirmed, E24: confirmed, E25: confirmed |
| V7 — Language, binding, CLS, E5 | F26 F28 F30 F31 F32 E23 | F26: confirmed, F28: partially confirmed, F30: confirmed, F31: confirmed, F32: confirmed, E23: confirmed |
| V8 — Learning (gauge nullspace, Gibbs normalizability) | G34 G35 H37 | G34: partially confirmed, G35: partially confirmed, H37: confirmed |


---

## V1 — Framing claims (Tables 1/8, four-way thesis, baselines, reproducibility)

### A01 — CONFIRMED (importance: medium)

**Corrected statement.** Table 1 (p8), S5 Tracking row, column 'Transf.+CoT': the entry 'No (TC⁰)' is wrong for the column as labelled. That column explicitly includes chain-of-thought: its Test-Time Delib. entry is '1D CoT' and its State entry is 'O(N) KV'.

The TC⁰ argument only covers fixed-depth, log-precision Transformers that emit no intermediate decoding steps. Such models are contained in TC⁰ unconditionally. The conclusion that they cannot solve the NC¹-complete S5 word problem is what requires TC⁰ ≠ NC¹. The paper states this qualified version itself: p27 says '⊆ TC⁰ without chain-of-thought ... assuming TC⁰ ⊊ NC¹', and p4 says 'at fixed depth'.

With a CoT of length linear in N, Transformer decoders recognize all regular languages (Merrill & Sabharwal, ICLR 2024, arXiv:2310.07923). The S5 word problem is regular, so a CoT Transformer can track S5. The cost is O(N) generated tokens and KV memory plus O(N²) attention work. This CoT-expressivity result is not cited; the only Merrill paper in the bibliography is 'The Illusion of State', which concerns models without CoT.

Table 8 (p34) repeats 'Fails (TC⁰)' for 'Transformer+CoT / RDT'. Its bottleneck column, however, lists 'O(N²) CoT blowup', which implicitly concedes that CoT solves the task at quadratic cost.

A correct entry would read: 'Yes with O(N) CoT (O(N) KV, O(N²) compute); No without CoT (TC⁰, assuming TC⁰ ≠ NC¹)'.

Small wording fix to the concern: the TC⁰ upper bound itself is unconditional; only the S5 impossibility drawn from it is conditional.

**Evidence.** - **p8, Table 1:** S5 row reads 'No (TC⁰)' under 'Transf.+CoT'. The same column's Test-Time Delib. entry is '1D CoT' and its State entry is 'O(N) KV'.
- **p27:** '...fixed-depth log-precision Transformers (⊆ TC⁰ without chain-of-thought; Merrill, Petty and Sabharwal, 2024) assuming TC⁰ ⊊ NC¹.'
- **p4:** 'restricted at fixed depth and logarithmic precision to the circuit class TC⁰'.
- **p5, §2.1:** states the S5 impossibility without the TC⁰ ≠ NC¹ conditional.
- **p34, Table 8:** 'Transformer+CoT / RDT ... Fails (TC⁰) ... Depth < L_path, TC⁰ ⊊ NC¹, O(N²) CoT blowup.'
- **References, pp50–53:** grep finds only 'Merrill, Petty and Sabharwal (2024) The Illusion of State in State-Space Models'. There is no CoT-expressivity paper: neither Merrill & Sabharwal ICLR 2024, nor Feng et al. 2023, nor Li et al. 2024.
- **arXiv:2310.07923 abstract:** 'a linear number of decoding steps ... adds a clear new ability ... recognizing all regular languages'.
- **arXiv:2404.08819 abstract:** does not mention CoT.

**Computation.** None. Literature check of the arXiv abstracts 2310.07923 and 2404.08819, plus a grep of the reference pages 50–53.

### A02 — PARTIALLY CONFIRMED (importance: high)

**Corrected statement.** §2.7 (p8) claims a 'four-way joint separation': 'a single variational field equation that simultaneously unifies (i)–(iv)'. The thesis is never formalized. 'Separation' is not defined anywhere: no task or resource model is given, and nothing says what competing architectures provably cannot do. No theorem shows (i)–(iv) holding at once in one parameter regime.

One detail of the concern needs correcting: the paper does state a joint separation theorem. Theorem 5.18 (p34), 'Six-Way Structural Separation on E5 NAG-Maze', is that statement, but it has no proof:
- No sketch follows it.
- Appendix B (B.1–B.5, pp67–73) proves only Theorems and Propositions 5.2–5.15, although p66 promises proofs of 'every theorem and proposition stated in Section 5'.
- The E5 experiment it describes (train L=15, N_stream=32; test L=45, N_stream=2048) is never reported. It appears only as a future deliverable in Gate 1 of Table 13 (p49).

All reported evidence is per-axis, on separate toy systems:
- S5 waveguide chains
- 15×15 mazes for Protocol 1B
- π-flux lattices for AG-MG
- 3-SAT with n=20
- Dyck-4
- 10-entity QA
- a 4-mode S¹ target
- SO(4)/SO(6) R-GEP

Only pairwise compatibility results exist: Theorem 3.11 (tri-sector), Theorem 4.6 (v1.0 reduction) and Theorem 5.14 (CLS plus memory lock).

The 'single variational field equation' framing is contradicted by the paper's own operational schedule (p11). Only the RELAX phase is the dissipative flow (3.11)–(3.12) of L.
- WRITE fires peak-refractory latches that apply closed-form O(d_m²) Rodrigues updates.
- READ is a three-channel residual test that selects COMMIT, CONTINUE or ABSTAIN.
- Protocol 1B (Algorithm 1, p21) is a discrete algorithm: BFS, winner-take-all, pointer latches and overflow flags.
- Learning the write gate uses an MLP trained by reverse-mode Rodrigues+Cayley adjoints with Revolve checkpointing, which needs O(log T) memory and is not O(1)-memory local learning. It also uses a three-stage curriculum–homotopy schedule (Thm 6.8 and Table 9, p40).

Two items on the concern's list are debatable:
- Algorithm 2 (AG-MG) preconditions the same variational flow; Thm 4.6(3) proves Formulation B converges to the same equilibrium.
- The EP/R-GEP estimators are derived from the energy. They are learning rules rather than part of the field equation, but not plainly non-variational.

**Evidence.** - **p8:** §2.7 text. A grep for 'four-way', 'separation' and 'joint' finds no definition anywhere.
- **p34:** Theorem 5.18 statement. Table 8 follows it directly, then Section 6 begins on p35; there is no proof.
- **p3 (Contents) and pp67–73:** B.1–B.5 cover Theorems 5.2–5.15 only. A grep for '5.18' hits only p34.
- **p66:** 'This appendix provides complete, self-contained proofs for every theorem and proposition stated in Section 5.'
- **p49, Table 13 Gate 1:** '15 → 45 maze ... Multi-Path E5 NAG-Maze outperforming Transformer++, DeltaProduct, TRM, AKOrN, CTM, and EBT at matched FLOPs.'
- **p11:** WRITE/RELAX/READ schedule, latches and Rodrigues updates, and the residual-test decision.
- **p21:** Algorithm 1 (Protocol 1B).
- **p25:** Algorithm 2.
- **p40:** Theorem 6.8 items 3–4 (curriculum, Revolve O(log T) adjoint). The Table 9 text reads 'pure random Xavier MLP initialization ... closed-form Rodrigues+Cayley adjoint'.
- **p38:** 'the only learnable slow parameters are the local sig → mem Rodrigues write-gate ψθ'.
- **p49, §7.4:** 'single conservative ... field theory without ad-hoc architectural patches'.
- **pp65–66:** Theorem 4.6(3) proof (LaSalle convergence of Formulation B).

**Computation.** None. Text and grep checks of pp3, 8, 11, 21, 25, 34–35, 38, 40, 49 and 65–73.

### A06 — CONFIRMED (importance: medium)

**Corrected statement.** Several places assert that the 2D Haar-random SO(4) gauge–Higgs 'spin glass' has NP-hard nonlinear barriers scaling as ΔF ∼ L^θ:
- Theorem 4.8, item labelled '4.' (p26)
- §2.4 (p7)
- p45
- Table 11 footnote (p46)
- the third negative wall in §7.2, printed as item '4.' (p48), which matches the concern's 'wall 3'

Neither part of the claim is proved or cited. The proof in A.19 (p66) establishes only two things. First, an SPD linear preconditioner preserves critical points and Morse indices (Sylvester). Second, a deterministic preconditioned gradient flow therefore stays trapped. That is the generic descent-flow fact dE/dt = −∇Eᵀ M⁻¹ ∇E ≤ 0: the flow cannot rise above its starting energy.

No reduction from an NP-hard problem is given. No θ value, derivation or data at more than one L is given.

Barahona-type results are not cited. They would not settle the question anyway: 2D planar Ising spin glasses without a field are solvable in polynomial time, and this model is a continuous 4-component 2D system. NP-hardness (worst-case complexity of finding ground states) and barrier scaling (a property of the landscape) are distinct claims, and the paper merges them.

In 2D, numerical studies report negative domain-wall exponents for spin and gauge glasses. A positive L^θ barrier law therefore cannot be taken for granted and needs a derivation or multi-L data.

The only evidence offered is 15 relaxations on one 8×8 instance, yielding 10 distinct minima. That demonstrates a rugged landscape, not NP-hardness or scaling with L; problems solvable in P can also have many local minima under local dynamics.

The same proof also asserts, without proof or citation, 'Anderson-type localization' with Θ(L²) pockets.

Despite all this, §7.2 (p47) lists this wall among boundaries 'rigorously established'.

**Evidence.** - **p26, Theorem 4.8(4):** 'No linear multigrid preconditioner (static or adaptive) eliminates exponential nonlinear free-energy barriers ΔF∼L^θ ... 15 independent deterministic relaxations converge to 10 distinct rugged metastable local minima (E_min=18.8189, E_max=21.0917, spread 2.2728)'.
- **p66, A.19 proof:** a Sylvester-inertia argument followed by 'deterministic preconditioned flow remains strictly trapped ... (verified numerically on 8×8 Haar-SO(4) ...)'.
- **p48:** '10/15 trajectories freeze ... no linear multigrid operator can eliminate NP-hard nonlinear free-energy barriers'.
- **p47:** 'five sharp negative boundaries are rigorously established'.
- A grep for 'Barahona' and 'droplet' finds nothing. No θ value or reduction appears anywhere.
- The arithmetic 21.0917 − 18.8189 = 2.2728 checks out.

**Computation.** Scripts haar_glass_minima.py, haar_glass_instances.py and haar_glass_gd.py: 8×8 lattice, Haar SO(4) links, λ=4, c² not given in the paper (scanned).
- With periodic boundaries and c²=1, 10 instances × 15 L-BFGS relaxations (gtol 1e-10) gave E_min 17.35–20.38 and spreads 1.03–2.12, close to the paper's energy scale. Each instance had only 2–6 distinct minima, against the paper's 10.
- Plain gradient descent stopped at 500 or 2000 steps gives 15/15 'distinct' energies, with residual gradient 0.2–0.5. Run to convergence (20000+ steps) it gives 3/15.
- So metastable minima do exist, but how many are counted depends on the unreported stopping rule. None of this bears on NP-hardness or on scaling with L.

### A07 — PARTIALLY CONFIRMED (importance: low)

**Corrected statement.** Remark 5.16 (p34) and the Table 12 'Anti-blur' row (p47) contrast 0.00–0.08% blur for 4D-CTF with '100% off-manifold EBT/MSE blur' on a symmetric 4-mode S¹ target. No Energy-Based Transformer is implemented, trained or described anywhere in the paper.

For a symmetric target, the MSE-optimal predictor is the mean, which is the origin. Any symmetric quasi-convex energy also has its minimizer there. So the '100%' figure holds by construction; it is not a measurement. This matches Theorem 5.15's own scope: '(where MSE predictors and smooth quasi-convex EBTs blur)'. The ledger's 'EBT' baseline is therefore an idealized analytic baseline, not an EBT result.

'Strawman' is partly too strong, however:
- The EBT paper itself (Gladstone et al., arXiv:2507.02092; §7 Limitations, App. A.9, App. B.2) reports that EBTs 'struggle with data distributions that have many modes'. It also reports that they 'often generated blurred images' on many-mode conditions, which it attributes to training that makes the energy landscape convex around the data.
- Table 1's footnote restricts the claim to 'Vanilla EBT ... without external Best-of-N or amortized proposers'.

The EBT authors also say this 'is not a fundamental limitation of EBTs', and EBT energies are general non-convex networks. Table 8's labelling of blur as a 'Provable Structural Bottleneck' of EBT (p35), and Gate 2's '0% off-manifold blur vs. EBT' (p49), therefore overstate the evidence.

Anti-blurring from a non-convex energy plus Langevin noise is generic. It is not specific to Higgs symmetry breaking.

**Evidence.** - **pp33–34, Theorem 5.15:** quoted parenthetical restricting blur to 'MSE predictors and smooth quasi-convex EBTs'.
- **p34, Remark 5.16:** '6,000 chains from φ=0 ... vs. 100% off-manifold EBT/MSE blur'.
- **p47, Table 12:** '100% EBT/MSE blur'. The p47 text lists 'EBT/MSE off-manifold blur' among the audited baselines.
- **p8, Table 1:** EBT 'Mode blur†', with footnote †.
- **p35, Table 8:** 'EBT O(N²) + blur'.
- A grep for EBT and MSE finds no implementation or training description.
- **pp72–73, B.5 proof of Thm 5.15:** checked. ΔE_blur = (λ−λ_min)²/(4λ) is correct, and the Gibbs invariance holds because tr(M⁻¹G) = 0 and vᵀGᵀv = 0.
- **EBT paper (fetched):** §7 'EBTs currently struggle with data distributions that have many modes ... likely due to the convex energy landscape assumption'. App. A.9 and B.2 report blurred COCO images and state 'not a fundamental limitation of EBTs'.

**Computation.** blur_baseline.py, using a 4-mode S¹ target with 6,000 samples:
- The MSE predictor outputs (0.004, −0.005), radius 0.006, so it is off-manifold for 100% of queries by construction.
- A generic non-convex mixture energy, E = −log Σ exp(−‖y−u_m‖²/2s²), run with Langevin dynamics at T=0.02 from the origin gives 0.0% blur. Mode occupancy is [0.250, 0.250, 0.252, 0.248].

### A08 — PARTIALLY CONFIRMED (importance: medium)

**Corrected statement.** **Confirmed.** The paper gives no code, repository, seeds, raw data, or availability statement. It says only that tests ran in 'standalone FP64/FP32 NumPy implementations' (pp46–47). A unified reference solver is promised only as future Gate 0 in Table 13 (p49).

'Every verification test was independently cross-audited against baseline failure modes' (p47) is not explained beyond the list of baseline failure modes each test was compared against. Who audited, and what 'independent' means, are never stated. The paper also reports variant-dependent values without explaining the variants: p20 gives 1.4334 against '1.6116 in an independent audit variant', and p15 mentions '1,120 independent audit starts'.

**Overstated.** 'None of the ledger numbers can be reproduced' is too strong. Closed-form entries follow from definitions given in the paper:
- S5↪SO(6) resonance gap 0.500 (Table 12 row 4; Lemma 4.1)
- decoy-C score M = 0.50 (Table 3)
- R_curv = 6.0 for a 3-cycle frustration holonomy (§5.4)
- uniform π-flux λ₁ = 4−2√2 ≈ 1.172, with multiplicity 2d_h (Table 4; Thm 4.5)

Machine-precision identity checks (Bianchi, gauge invariance, finite-difference gradients) can also be reproduced in kind.

What cannot be checked without code, seeds and hyperparameters are the stochastic, solver-dependent or instance-dependent figures. Several of these are headline numbers in the abstract:
- 100–143.6× W-cycle speedups
- 568.6× variance reduction
- 10 distinct Haar-glass minima with E_min = 18.8189
- ε_mem = 0.0166
- 2,000-token stream results
- 3-SAT 9/10

**Evidence.** - A grep for 'github', 'code', 'repository', 'seed', 'available', 'release' and 'supplement' finds no availability statement.
- **pp46–47:** 'standalone FP64/FP32 NumPy implementations'.
- **p47:** the cross-audit sentence. The Table 12 caption reads 'standalone ... scripts with zero skipped assertions'.
- **p20:** '1.4334 (1.6116 in an independent audit variant)'.
- **p15:** '1,120 independent audit starts'.
- **p49, Table 13 Gate 0:** 'Reproduce all 17 v1.0 unit identities ... and all Table 12 v1.1 invariants in unified batched code' (future).

**Computation.** check_ledger_analytic.py:
- Over all 120×119 pairs of ρ(S5) ⊂ SO(6), with ρ(σ) = diag(P_σ, det P_σ), max M = 0.5 exactly. The maximum is attained only for 3-cycles; the full value set is {−1/6, 0, 1/6, 1/3, 1/2}.
- M(ρ((01)(23)), ρ((01234))) = 0.5, the Table 3 decoy C value.
- ‖H−I‖²_F = 6.0 for a 3-cycle holonomy.
- For the π-flux covariant Laplacian (d_h = 4, periodic, L = 8 and 16), λ_min = 1.171573 = 4−2√2, with multiplicity 8.
- The Haar-glass reproduction attempt (see A06) matched the energy scale but not the count of distinct minima, and that count depends on the stopping rule.

### F27 — PARTIALLY CONFIRMED (importance: medium)

**Corrected statement.** Table 1 (p8) and Table 8 (pp34–35) disagree in three ways.

**(1) TRM size extrapolation.** Table 1 says 'Fixed grid', meaning no size extrapolation. Table 8 says 'Yes' for 15→45. Theorem 5.18 accordingly drops extrapolation from its 'strictly three-fold' TRM gap. This is a direct contradiction.

**(2) S5/S_k tracking for AKOrN, CTM and EBT.** Table 1 says 'Unproven'; Table 8 says 'Fails'. Table 8's column is stricter ('Online S_k (b=O(1))', N=2048), so the two entries are not strictly contradictory. But Table 8 presents these as 'Provable Structural Bottleneck' entries without support:
- Theorem 5.18 has no proof.
- The bottlenecks listed for CTM ('dense O(D²) sync matrix breaks translation equivariance') and EBT ('O(N²) + blur') have nothing to do with S_k tracking.
- AKOrN's 'static J_ij' would imply failure at any precision, which contradicts Table 1's 'Unproven'.

**(3) ATLAS dropped.** ATLAS is one of Table 1's seven paradigms but is absent from Table 8, from Theorem 5.18's 'six frontier paradigms', and from Gate 1's baseline list. Titans, from the same test-time-memory family, appears instead, paired with DeltaProduct.

There is a further tension: CTM extrapolation is 'Limited' in Table 1 but 'Fails' in Table 8.

**Evidence.** - **p8, Table 1:**
  - TRM: 'Size Extrap.: Fixed grid'; S5 'No group eqv.'.
  - AKOrN, CTM and EBT: S5 'Unproven'.
  - CTM: 'Size Extrap.: Limited'.
  - ATLAS column present; §2.7 says 'seven leading paradigms'.
- **pp34–35, Table 8:**
  - TRM: Extrap 'Yes', Online S_k 'Fails (drift)'.
  - AKOrN: 'Partial' / 'Fails (static J_ij)'.
  - CTM: 'Fails' / 'Fails'.
  - EBT/OIM: 'O(N²) / 0% QUBO' / 'Fails' / 'Z2 only'.
  - Rows are Transformer+CoT/RDT, DeltaProduct/Titans, TRM, AKOrN, CTM, EBT/OIM and 4D-CTF; ATLAS is absent.
- **p34, Theorem 5.18:** 'six frontier paradigms of Table 8'; 'the true separation is strictly three-fold'.
- **p49, Gate 1:** baseline list omits ATLAS.

**Computation.** None.

#### Additional findings of this verifier

- Theorem 5.18 (p34) is the paper's only formal 'separation' theorem and the basis of Table 8, but it has no proof anywhere. No sketch follows it, and Appendix B (B.1–B.5) ends at Theorem 5.15, even though p66 claims complete proofs for every Section-5 theorem. Its E5 experiment (15→45, N=2048) is not reported; it appears only as future Gate 1 in Table 13 (p49).
- Several closed-form numbers in the paper are correct; I recomputed them exactly. Lemma 4.1's maximum M is 1/2, attained only by 3-cycles. Table 3's decoy C value M=0.50 and its UNSAT max M_t=0.3333 match the cycle-type values (1/3). R_curv=6.0 matches a 3-cycle holonomy. The uniform π-flux λ₁ = 4−2√2 = 1.1716 with multiplicity 2d_h = 8 matches Table 4's 1.172 (script: scripts/V1_framing_claims/check_ledger_analytic.py).
- Theorem 5.15's mathematics checks out (B.5, pp72–73). The barrier formula ΔE_blur = (λ−λ_min)²/(4λ) is right, and Gibbs invariance under any skew G holds because tr(M⁻¹G) = 0 and vᵀGᵀv = 0. The resulting anti-blur property is generic to any non-convex energy with Langevin noise: a plain mixture energy gives 0% blur with calibrated mode weights (scripts/V1_framing_claims/blur_baseline.py). So it is not a capability unique to 4D-CTF.
- WRITE-phase learning (Theorem 6.8 item 4 and the Table 9 text, p40) trains an MLP write-gate by reverse-mode Rodrigues+Cayley adjoints with Griewank–Walther Revolve checkpointing. That costs O(log T) memory and is non-local in time. It conflicts with presenting '(iv) O(1)-memory local learning' as a property of one variational equation (§2.7) and with the abstract's O(1)-memory framing, which actually covers only the RELAX-phase R-GEP.
- Haar-glass reproduction attempt: 8×8 periodic lattice, Haar SO(4) links, λ=4, with c²=1 assumed because the paper does not state it. Energies matched the paper's scale (E_min 17.4–20.4 vs 18.82), but converged L-BFGS relaxations gave only 2–6 distinct minima per 15 starts, against the paper's 10. Unconverged gradient descent gives 15/15 'distinct' minima, so the paper's count depends on an unreported stopping rule (scripts haar_glass_*.py in scripts/V1_framing_claims/).
- p4 cites Hahn (2020) for transformers being contained in TC⁰. Hahn proves limitations of hard and soft attention, not TC⁰ membership (that result is Merrill & Sabharwal 2023, which is not cited). Separately, p5 (§2.1) states the S5 impossibility for TC⁰ models without the TC⁰≠NC¹ conditional that p27 includes.
- A.19 (p66) says the preconditioned flow stays 'inside the attraction basin of whichever metastable local minimum contains its initialization'. This is imprecise, because basins of attraction depend on the preconditioner. What is invariant is the set of critical points with their Morse indices, together with monotone descent. The defensible statement is that the flow cannot rise above its initial energy level.
- Table 8 merges dissimilar models into single rows: EBT with OIM, Transformer+CoT with RDT, and DeltaProduct with Titans. Per-architecture verdicts therefore cannot be attributed. For example, 'Z2 only' is an OIM property, and 'Fails w/o O(L²) CoT' does not describe RDT's latent recurrence.


---

## V2 — Section 3 foundations (vertical links, continuum limit)

### B09 — CONFIRMED (importance: medium)

**Corrected statement.** The vertical links of the three-sector bundle are not given a consistent type. Def. 3.3 (p. 10, eqs. 3.2-3.3) gives every oriented edge a link U_ij in G_z = SO(d_sig) x SO(d_m)^{K_m} x SO(d_c)^{K_c}. But the fibre width d_z = d_sig + K_m(z) d_m + K_c(z) d_c and the head counts depend on the layer (K_c(z_p) appears in eq. 3.7). So, read literally, a link between V_z and V_{z+1} with different head counts is not a square orthogonal map.

The only typed vertical construction is Thm 3.7 (p. 13). There the parent's 2K_z heads split into a Scaling Slot S0 and a Wavelet Slot S1, and each vertical link carries a pair (U^(0), U^(1)) in SO(d_h)^{K_z} x SO(d_h)^{K_z}. This is stated for K_z generic heads that all have the same dimension d_h. The paper never reconciles it with the sig/mem/comp structure:
(a) sig is a single head and cannot double. If the mem and comp heads double, d_{z+1} = 2d_z - d_sig, which differs from the 2K_z-head parent fibre that Thm 3.7 assumes.
(b) d_m = 6, while d_h := max(d_sig, d_m, d_c) can be 8.
(c) The superscript (s) is used both for sectors (eq. 3.4, E_pot) and for slots ('lambda^(1) = 0 on the Haar-wavelet slot' in the E_pot bullet; U^(s)_{P,c} in Thm 3.7). Only the proof in App. B.5 (p. 72) implicitly uses a mem Slot-0 term E_RG^{perp,(0),mem} with SO(d_m) transport.
(d) E_YM (eq. 3.7) sums over all plaquettes, including the inter-layer families P_perp^tri and P_perp^trap, with beta_comp(z_p) and K_c(z_p), but z_p is undefined for plaquettes that span two layers. E_disc (3.8), E_anchor (3.9) and E_gate (3.10) sum over all e in E, and G(U) (3.13) sums over all neighbours (Thm 3.17B uses a vertical kappa_perp(z)). None of these is specified on two-slot vertical links. Two statements partly cover this for generic heads: Thm 3.7(3) says each slot forms closed SO(d_h)^{K_z} triangles and trapezoids obeying Thm 3.5, and Prop. 3.8 introduces vertical templates U^base_{z,alpha beta}.
(e) Elsewhere the paper uses a single head type: Thm 5.9(iii) (p. 31: d_z = K_z d_h = d_0 2^z), eq. 4.8 (P_B in St(2d_z, 4d_z)), and Sec. 6.4 (single-slot U_{P,c} in SO(d_h)). p. 44 also refers to an E_s^perp that is never defined.

The multiscale three-sector Lyapunov functional is therefore underspecified on vertical edges and inter-layer plaquettes. Sensible completions exist, for example applying Thm 3.7 sector by sector to the doubling mem/comp heads and treating sig separately, but the paper gives none and they are not unique. Theorems stated for generic heads or a single sector are not invalidated. The claim of one unambiguous unified functional for the full architecture is.

**Evidence.** I read pp. 8-14 and 54-57 as page images and grepped all 82 page texts for slot, K_z, d_z, vertical, inter-layer, E_s^perp and the head-type terms.
- Def. 3.3 (p. 10) uses 'Each oriented edge i <- j carries ... U_ij ... in G_z' together with K_m(z) and K_c(z).
- Eq. 3.7 sums over all p in P with r = 1..K_c(z_p). Eqs. 3.8-3.10 sum over e in E. E_s^par is restricted to E_par, and vertical edges are handled only by E_RG^perp (eq. 3.16).
- Thm 3.7 (p. 13) is the only vertical typing: 'Partition the 2K_z heads ... equip each vertical link with two independent group elements in SO(d_h)^{K_z} x SO(d_h)^{K_z}'.
- I found no text mapping sig/mem/comp to S0/S1. The only implicit use is p. 72 ('MH-FatRG Slot-0 scaling edges in E_RG^perp ... U^mem in SO(d_m)').
- Thm 5.9(iii) (p. 31) has d_z = K_z d_h. Sec. 6.4 (p. 44) has U_{P,c} in SO(d_h) and refers to an undefined E_s^perp.
- Prop. 3.2(4) is itself stated for a 'constant-fiber bundle'.

**Computation.** Sympy width check (inline in the transcript): with d_z = d_sig + K_m d_m + K_c d_c and both K_m and K_c doubling, d_{z+1} - 2 d_z = -d_sig, which is nonzero. So the parent fibre cannot consist of exactly 2K_z heads covering every sector while sig stays a single head.

### B10 — CONFIRMED (importance: medium)

**Corrected statement.** Eq. 3.22 has the wrong sign. Use the conventions printed in Thm 3.9: A_mu in so(d), D_mu = d_mu + A_mu, F_munu = d_mu A_nu - d_nu A_mu + [A_mu, A_nu], with the Frobenius metric. The lattice energy then converges to E = (1/4g^2) Int sum ||F||^2 + (kappa/2) Int sum ||D phi||^2, with kappa proportional to c_phys^2 w0. Its exact L2 gradient is
  grad_{A_mu} E = -g^-2 sum_nu D_nu F_numu + (kappa/2)((D_mu phi) phi^T - phi (D_mu phi)^T).
The dissipative flow is therefore
  d_t A_mu = +eta g^-2 sum_nu D_nu F_numu + (eta kappa/2)(phi (D_mu phi)^T - (D_mu phi) phi^T),
which is the standard (Luscher-type) Yang-Mills gradient flow.

Eq. 3.22 instead prints d_t A_mu = -eta_U [g^-2 sum D_nu F_numu + c^2 w0 (phi (D phi)^T - (D phi) phi^T) + ...]. Both the YM term and the current term have the opposite sign, and the current carries twice its correct weight relative to the YM term. App. A.5 itself obtains a factor 1/2 c^2 w0 and says the 1/2 is 'absorbed into eta_U', but one overall rate cannot change a relative coefficient.

As printed, the gauge part is a backward heat equation. In the Abelian linearization, transverse modes grow at +eta|k|^2/g^2, so the problem is ill-posed. The full printed flow is exactly gradient ascent of E_YM + 2E_m: it is anti-dissipative for pure-gauge data, though because of the cross term it need not raise E_YM + E_m in every configuration. So it is not the continuum limit of the dissipative lattice flow 3.12 (whose energy decrease is Thm 3.4), and the phrase 'parabolic Yang-Mills gradient flow' is false for the equation as printed.

The fix is to flip the signs of both terms and halve the current. The matter equation 3.21 and the hyperbolicity result 3.23 are correct and unaffected. A plaquette-orientation convention cannot explain the error, because E_YM depends only on tr H.

**Evidence.** I read the high-resolution renders of p. 14 (eqs. 3.21-3.23) and p. 57 (App. A.5).
- A.5 defines the matter torque with a + sign, then places it inside -eta_U[...]. The real flow 3.12 gives U-dot = -eta U skew(U^T grad E), and since grad_U E_s = -c^2 w (phi_i - U phi_j) phi_j^T, the torque actually enters A-dot with a + sign.
- Thm 3.9 has no row in the verification ledger (Table 12, p. 47).
- The derivation of 3.21 in A.5 checks out: the covariant Laplacian expansion and the chiral term -sum kappa~ D_mu d_t phi are correct, and the roots in 3.23 solve -m w^2 + c^2 w0 |k|^2 + (kappa~.k) w = 0.

**Computation.** Three scripts in scripts/V2_foundations/:

(1) b10_sympy_continuum.py (exact sympy, non-Abelian SO(3) in 3D, euler_equations). The Euler-Lagrange derivative matches -g^-2 sum D_nu F_numu + (kappa/2)((D phi) phi^T - phi (D phi)^T) exactly (max difference 0 over 9 components). The paper's YM term divided by the exact YM gradient is -1.0000000 in all 9 components.

(2) b10_b11_lattice.py (periodic SO(3) lattice, Wilson plus matter energy with Thm 3.9 scalings; analytic Riemannian gradients checked against finite differences to about 1e-8 relative). Cosine between the A-dot implied by 3.12 and the printed 3.22 terms, for N = 8/16/32/64:
- YM term: -0.955 / -0.992 / -0.998 / -0.9995
- current term: -0.948 / -0.989 / -0.9975 / -0.9994
The lattice body force converges to -a^2 g^-2 sum D_nu F_numu with relative error 0.40 / 0.14 / 0.062 / 0.029.

(3) b10_abelian_symbol.py. Eigenvalues of the printed YM part are +eta|k|^2/g^2 (twice) and 0. The correct flow gives -eta|k|^2/g^2.

### B11 — CONFIRMED (importance: medium)

**Corrected statement.** Thm 3.9's scalings do not produce the coupled equation 3.22. The theorem uses beta = g^-2 a^-1, c_lat^2 = c_phys^2/a^2, constant w0, per-site phi and per-site mass m; these are exactly what is needed to get 3.21 with O(1) coefficients. Under them, the link flow 3.12 has body-frame forces
- Wilson: about -a^2 g^-2 sum_nu D_nu F_numu, which is O(a^2);
- matter: about (c_phys^2 w0/(2a))((D_mu phi) phi^T - phi (D_mu phi)^T), which is O(a^-1).
Equivalently, E_YM tends to (1/4g^2) Int ||F||^2 = O(1), while E_m = (c^2 w0/(2a^3)) Int ||D phi||^2 = O(a^-3).

In A-dot = -eta_U Omega/a the YM term therefore carries relative weight of about 2a^3/(g^2 c^2 w0), which goes to 0. No choice of the single rate eta_U keeps both terms at O(1); at leading order the A-equation is the matter current alone. Both a-power identities in A.5 are wrong:
- beta sum skew(H_munu + H_mu,-nu) is about a^2 g^-2 sum D F, not g^-2 sum D_nu F_numu + O(a);
- (c_lat^2 w0/a) skew(U^T phi(x) phi(x+a mu)^T) is about a^-2 c_phys^2 w0 skew(phi (D phi)^T), not c_phys^2 w0 skew(phi (D phi)^T).

A consistent coupled limit would need an unstated choice, for example beta proportional to g^-2 a^-4, or phi_site = a^{3/2} phi_cont together with matching changes to V and m. Absorbing the 1/2 into eta_U cannot fix the YM-to-current ratio.

Separately, Thm 3.9 is set on a uniform 3D cubic lattice. K contains no such sublattice: its layers are 2D grids whose spacing doubles with z, and its vertical edges form a quadtree. Remark 3.10 itself says that K has no flat 3D continuum limit and that the theorem holds only on uniform horizontal sublattices or 3D grids. This last point is a limitation the paper already discloses, not a hidden flaw, but it does mean the theorem does not describe the architecture's own continuum limit.

**Evidence.** Thm 3.9 statement (p. 14, 400 dpi crop): beta = g_YM^-2 a^-1 and c_lat^2 = c_phys^2/a^2.
- A.5 (p. 57) divides the matter torque by a (the conversion from A-dot to Omega-dot) but not the Wilson staple term, and states both limits without tracking powers of a.
- The Taylor expansion of phi(x +/- a mu) in A.5 shows that phi is per-site and O(1).
- Remark 3.10 (p. 14): the theorem 'holds strictly on uniform horizontal sublattices (and uniform 3D cubic grids)' and 'K itself does not possess a flat Euclidean 3D continuum limit'.
- Def. 3.1 (p. 9): vertical edges join (2X+alpha, 2Y+beta, z) to (X, Y, z+1), so K has no uniform cubic sublattice.

**Computation.** b10_b11_lattice.py, N = 8/16/32/64, a = 2pi/N:
- rms|Omega_Wilson| = 0.922 / 0.311 / 0.0830 / 0.0211
- rms|Omega_matter| = 2.04 / 4.72 / 9.80 / 19.79
- ratio = 0.451 / 0.0659 / 0.00846 / 0.00106
Local exponents from N = 32 to 64: Omega_W ~ a^1.98, Omega_M ~ a^-1.01, ratio ~ a^2.99. A global log-log fit gives a^1.83, a^-1.09 and a^2.92.

Lattice energies:
- E_Wilson = 436, 519, 539, 544 (converging to the O(1) continuum value);
- E_matter = 1.59e3, 1.41e4, 1.15e5, 9.30e5 (about x8 per halving of a, i.e. a^-3).

Relative errors against the leading-order formulas: Omega_W vs -a^2 g^-2 sum D F = 0.40 to 0.029 (O(a)); Omega_M vs (c^2 w0/2a) J = 0.30 to 0.031.

#### Additional findings of this verifier

- Thm 3.9 statement (p. 14): the chiral flux is printed as kappa_{i,i-a mu} = -kappa_{i,i+a mu} = kappa~_mu x/(2a), with a stray 'x'. App. A.5 (p. 57) uses kappa~_mu/(2a). Minor typo.
- Where the paper is right: the matter-sector parts of Thm 3.9 check out. The covariant Laplacian expansion -c_lat^2 w0 sum(2 phi - U phi(x+a) - U phi(x-a)) = c_phys^2 w0 sum D^2 phi + O(a^2) is correct. The chiral-term expansion -sum kappa~_mu D_mu d_t phi is correct. The principal symbol -m w^2 + c^2 w0 |k|^2 + (kappa~.k) w = 0 and its real roots (3.23) are correct. So the strict hyperbolicity of (3.21) on a uniform grid stands; only the gauge equation (3.22) and its a-scaling are defective.
- Thm 3.9 and (3.22) have no row in the consolidated verification ledger (Table 12, p. 47), although most other Section 3 results do. This is consistent with the sign and scaling errors going unnoticed.
- The plaquette-orientation labelling in A.5 cannot account for the sign error. With the paper's holonomy convention H = U_{v0 v3} U_{v3 v2} U_{v2 v1} U_{v1 v0} on (x, x+mu, x+mu+nu, x+nu), BCH gives log H = a^2 F_numu, so the label 'H_munu = exp(a^2 F_munu)' is only an orientation choice. E_YM depends on tr H alone, which is orientation-invariant, so the gradient sign is fixed independently of the label.
- Notation clash relevant to B09: superscript (s) denotes a sector in eq. 3.4 and E_pot (s in {sig, mem, comp}), but a slot in Thm 3.7 (U^(s)_{P,c}, s in {0,1}). The E_pot bullet on p. 10 writes 'lambda^(1) = 0 on the zero-centered Haar-wavelet slot' inside a sum over sectors s. Sec. 6.4 (p. 44) also refers to an inter-layer energy E_s^perp that is never defined; (3.6) contains only E_s^par and E_RG^perp.
- Scripts: scripts/V2_foundations/b10_sympy_continuum.py (exact non-Abelian Euler-Lagrange check), scripts/V2_foundations/b10_b11_lattice.py (lattice flow (3.12): sign and a-scaling, with finite-difference-verified gradients), scripts/V2_foundations/b10_abelian_symbol.py (Abelian Fourier symbol of the printed vs. correct flow).


---

## V3 — Memory-lock chain (Thm 3.14 → 3.15 → 5.2 → 5.14 → 6.8)

### A03 — CONFIRMED (importance: medium)

**Corrected statement.** The front matter presents the epsilon_mem < 1/2 lock as proven for a mem link in general. The abstract (p.1) says the bundle 'guarantees unconditional non-destructive mem locking (epsilon_mem < 1/2)'. Contribution 2 (p.4) says 'We prove ... an exact coupled l4-attractor lock threshold epsilon_mem < 1/2 yielding infinite-horizon constant-precision S5 regeneration'. Sec. 2.6 (p.7) says 'proving the sharp lock boundary'. Sec. 7.3 (p.48) calls the core mathematics 'closed'.

The body proves less. Theorem 3.14 (rendered item 3, p.16; proof A.7(2), p.59) proves the threshold rigorously, and it is tight, only when the matter vectors phi_i and P phi_j lie in one coordinate plane. For general oblique or multi-plane orientations, which are the ones that matter for the architecture, A.7(3) gives the lock only if the inward-trapping inequality (3.27) holds. The paper itself says (p.16) that a proof of (3.27) for general d_m 'remains an open analytical problem'. Its support is FP64 evidence on SO(6) only: 10,000 random directions, plus adversarial RGD lock tests at epsilon = 0.499 and 0.501.

So 'We prove / exact / unconditional' overstates what is proven. This is a proof gap, not a demonstrated falsehood. My adversarial optimisation finds (3.27) holds on SO(3)-SO(12), with equality on coordinate planes, so the claimed threshold is very likely true.

**Evidence.** Read the page images of p.1 (abstract), p.4 (Contribution 2), p.7 (Sec. 2.6), pp.15-16 (Theorem 3.14), pp.58-59 (A.7), p.48 (Sec. 7.3) and p.47 (Table 12).

The body is explicit about the scope. Rendered item 3 of Thm 3.14 is titled 'Exact Coordinate-Plane Saddle-Node Threshold'. Item 4 is titled 'Scope of General-Direction Extension' and says (3.27) 'is sufficient to extend the epsilon_mem < 1/2 lock rigorously from coordinate planes to all oblique multi-plane rank-1 orientations ... While a closed-form algebraic proof of (3.27) for general d_m remains an open analytical problem, controlled FP64 verification on SO(6) confirms (3.27)'. A.7(3) begins 'If (3.27) holds'.

No summary section (Secs. 1, 2.6, 7.1-7.3) mentions that (3.27) is open. A grep of all page texts finds the admission only on p.16.

The coordinate-plane analysis checks out. Its saddle-node condition gives eps^2 = (1/4)sin^2(4 theta) + 4cos^2(4 theta) >= 1/4, with equality at theta = +-pi/8, so 1/2 is exact there.

**Computation.** check_327.py and check_327_bigd.py: adversarial L-BFGS over unit Omega in so(d), d = 3..12, of the radial restoring force in (3.27), with mu = 1. The minimum found is 0.35355339 = 1/(2 sqrt 2) in every d (margins 1e-16 to 5e-9). The minimisers are single coordinate planes.

check_coordplane.py: the minimum saddle-node epsilon over theta is exactly 0.5, at theta = +-22.5 deg. For every psi and every epsilon < 1/2 there is exactly one equilibrium inside |theta| < pi/8. epsilon_perp = 0.5443311 = 2 sqrt 6 / 9. At psi* = 5pi/8 there is 1 equilibrium at epsilon = 0.499 and none at 0.501.

### C12 — CONFIRMED (importance: medium)

**Corrected statement.** Extending the lock from coordinate planes to all rank-1 orientations (Thm 3.14 rendered item 4, p.16; A.7(3), p.59) is logically valid given (3.27): the Gauss-lemma normal and the torque bound ||grad E_s||_F <= epsilon mu/sqrt 2 are both correct. But (3.27) is unproven, and the paper calls its proof an open problem.

The cited support cannot certify an infimum. (3.27) is tight: the infimum equals mu/(2 sqrt 2) and is attained exactly on coordinate planes and their B+ images, a measure-zero set that Haar sampling never hits. The reported 'strict margin' (random minimum 0.409772 versus 0.353553) is therefore a sampling artefact, not a margin in the inequality.

The evidence covers d_m = 6 only. Yet Thm 5.2 uses d_m = k+1 for general S_k, and its Part (d) and Thm 5.14 rely on this lock.

Independent adversarial checks support (3.27) being true for d = 3..12: the minimum sits on a coordinate plane, which is a strict local minimiser. So this is a rigour gap, not evidence of falsity.

**Evidence.** From p.16: 'controlled FP64 verification on SO(6) confirms (3.27) with strict margin: radial restoring force equals 0.353553 = 1/(2 sqrt 2) on coordinate planes versus minimum 0.409772 >= 0.353553 across 10,000 Haar-random unit directions in so(6); direct adversarial RGD on SO(6) confirms lock at epsilon_mem = 0.499 ... escape at 0.501, and 1,000/1,000 locked trials ... at epsilon_mem = 0.495.'

The adversarial RGD probes the lock over matter orientations, not the infimum in (3.27). Since coordinate planes belong to the set over which (3.27) takes its infimum, that infimum is at most 1/(2 sqrt 2); (3.27) asserts that coordinate planes are global minimisers.

The A.7(3) argument on p.59 is otherwise sound: <grad E_mem, U Omega_hat> >= mu/(2 sqrt 2) - eps mu/sqrt 2 > 0 for eps < 1/2.

**Computation.** check_327_random.py: 10,000 Gaussian-skew unit directions on so(6) give a minimum of 0.4043, mean 0.4825. This reproduces the paper's 0.41 level, far above the infimum of 0.35355.

check_327.py and check_327_bigd.py: adversarial L-BFGS, d = 3..12, reaches 0.35355339 at a single coordinate plane; for d = 6 the minimiser's plane is span(e2, e3).

check_327_local.py: the tangent Hessian of the radial force at a coordinate plane (d = 6) has eigenvalues 0.5128 (x8) and 0.7572 (x6), all positive, so the coordinate plane is a strict local minimiser.

### C13 — CONFIRMED (importance: medium)

**Corrected statement.** Theorem 3.15 (pp.16-17) is explicitly conditional ('Assume further'). It assumes that, along every post-write trajectory with d_max < pi/4, the maximal principal angle contracts at least at the coordinate-plane tan-law rate (3.26). Proof A.8 (p.59) uses this twice: to say U_n+ 'lies strictly inside the basin of P_n', and to get tan(2 theta_res,n) <= gamma_reg tan(2 theta*).

The parenthetical 'as certified for SO(6) inside theta < pi/4 by Theorem 3.14(3)' is wrong under either item numbering:
- Thm 3.14 gives the rate (3.26) only along single coordinate-plane geodesics, and its epsilon < 1/2 threshold also only on coordinate planes.
- Its general-direction item (rendered 4; A.7(3)) gives only forward invariance of the Frobenius geodesic ball of radius pi/(4 sqrt 2). That ball contains d_max <= pi/8, i.e. 22.5 deg in a single plane. It gives no rate and is itself conditional on the open (3.27).

So 'infinite-horizon non-accumulation' (and 'infinite-horizon constant-precision S5 regeneration' in the abstract and Contribution 2) rests on an unproven hypothesis.

My numerical tests find no counterexample: the coordinate-plane rate appears to be the worst case. The hypothesis is therefore plausibly true but unproven.

A secondary gap: A.8 uses the pure grad V_disc flow, although the statement allows epsilon_mem << 1/2 during regeneration. The matter torque shifts the fixed point (theta_eq ~ (1/2) eps sin psi), and the proof does not account for this.

**Evidence.** Read p.16 (Theorem 3.15 statement, including '(as certified for SO(6) inside theta < pi/4 by Theorem 3.14(3))'), p.17 (conclusions (i) and (ii)) and p.59 (A.8 induction).

The A.8 algebra is correct given the hypothesis:
- d_max is a bi-invariant metric, and conjugation invariance and the triangle inequality hold.
- (3.29) is equivalent to gamma tan(2 theta*) <= tan(2(theta* - delta_max)).
- Rounding works because every non-identity signed permutation in SO(d) has d_max >= pi/2.

Thm 3.14 item 2 (p.15-16) covers coordinate-plane geodesics only. The radius s* = pi/(4 sqrt 2) in item 4 corresponds to theta = pi/8 on a coordinate plane, since ||theta J||_F = sqrt 2 theta. Neither A.7(1) nor A.7(3) contains a rate statement for oblique directions.

The paper's item lists start with an empty '1.', so the rendered item numbers are offset from the 'Part k' labels used in the proofs. This explains the ambiguous citation, but neither reading supplies the needed certification.

**Computation.** check_315_rate.py: maximised v(U) = d(theta_max)/dt + sin(4 theta_max)/4 under U' = U skew(U^T U^{o3}) (eta = mu = 1), using eigenvector perturbation with degenerate-cluster compression. Searches covered SO(3), SO(4) and SO(6) at theta_max = 0.15 to 0.78, with 25 Nelder-Mead restarts plus 500 random samples each. The maximum violation is <= 5.7e-16 (equality at coordinate planes); random samples give only negative values.

check_315_flow.py: 300 DOP853 integrations on SO(6) from oblique single-plane and multi-plane starts with d_max(0) in [0.6, 0.784]. max over trials and t of [d_max(t) - (1/2)arctan(e^-t tan(2 d_max(0)))] = 0, and all 300 converged to I.

### E22 — CONFIRMED (importance: medium)

**Corrected statement.** B.1 Part (c) (p.67), which proves Theorem 5.2(c), has three gaps.

(1) Algebra. The recursion theta_{n+1} <= rho(theta_n + delta) + C eps stays inside the basin only if sup theta_n + delta < theta_basin, i.e. delta + C eps < (1 - rho) theta_basin. The stated condition C eps < (1 - rho)(theta_basin - delta) does not even imply the paper's own conclusion (rho delta + C eps)/(1 - rho) < theta_basin once rho > 1/2: at the boundary of the condition the excess is delta(2 rho - 1)/(1 - rho). Example: rho = 0.9, delta = 0.5, C eps = 0.01 satisfies the stated condition (0.01 < 0.0285), yet the claimed bound is 4.6 rad and the second write already lands at 0.96 rad > pi/4.

(2) No uniform rho. Under the exact law (3.26) the per-interval map is f(theta) = (1/2)arctan(gamma tan 2 theta). f(theta)/theta rises from gamma to 1 as theta -> pi/4, and the slope there tends to 1/gamma > 1. So no uniform rho_reg < 1 holds on [0, pi/4); a linear contraction exists only on [0, theta*] with theta* < pi/4, which is exactly what Thm 3.15 / (3.29) does.

(3) Coordinate-plane only. The pi/4 basin radius and the tan law are proven only along coordinate-plane (2D Givens) geodesics, but write errors with angular and axis components are generally oblique. No general-direction pi/4 basin or rate is proven anywhere; Thm 3.15 only assumes it.

Wording correction to the concern: Thm 3.14 rendered item 4 declares open the proof of (3.27). That is inward trapping on the smaller Frobenius sphere of radius pi/(4 sqrt 2), relevant to the epsilon < 1/2 lock, not the pi/4 basin as such. The pi/4 general-direction basin is simply never proven.

In addition, Theorem 5.2's statement (pp.27-28) contains no regeneration-time condition, only delta_write < theta_basin = pi/4. As stated, conclusion (c) can fail when regeneration between writes is short. Example: delta_write = 0.7 with gamma ~ 0.99 leaves a residual of about 0.69, so the next write exceeds pi/4.

Repair: invoke Thm 3.15 with (3.29). That version remains conditional on the unproven, though numerically supported, contraction hypothesis, and has been checked in the paper only for SO(6), whereas Thm 5.2 is stated for d_m = k+1.

**Evidence.** Read the high-resolution crops of p.67 (B.1 Part (c): 'theta_{n+1} <= rho_reg(theta_n + delta_write) + C_k eps_mach with rho_reg < 1. Whenever theta_n + delta_write < theta_basin and C_k eps_mach < (1 - rho_reg)(theta_basin - delta_write) ... induction yields sup theta_n <= (rho_reg delta_write + C_k eps_mach)/(1 - rho_reg) < theta_basin').

Also read pp.27-28 (the Theorem 5.2 statement; hypothesis (iii) only requires delta_write = delta_gate + delta_ISI < theta_basin = pi/4; conclusion (c)), p.67 ('Along a 2D Givens rotation by angle theta ... exact basin radius theta_basin = pi/4'), and p.16 (Thm 3.14 item 4 and Thm 3.15).

rho_reg is not defined anywhere else; a grep of the page texts confirms this.

**Computation.** check_E22.py: the stated condition holds (0.01 < 0.02854). The claimed fixed point is 4.6000 rad. Iterating the recursion with equality from 0: residuals 0.46, 0.874, 1.247, ...; post-write angle 0.96 > 0.785 at n = 2. The correct condition (delta + C eps < (1 - rho) theta_b: 0.51 < 0.0785) is false.

sympy: (rho d + c)/(1 - rho) + d - T < 0 iff d + c < (1 - rho)T. At the boundary of the paper's condition the excess is delta(2 rho - 1)/(1 - rho).

Tan-law map, for gamma = 0.5, 0.1 and 0.01: f/theta is monotone and runs from gamma to 1.000000; the slope near pi/4 is 2, 10 and 100 respectively, i.e. 1/gamma.

### G33 — CONFIRMED (importance: medium)

**Corrected statement.** The proof sketch of Theorem 6.8 (p.40) says Part 2 'follows from strict convexity of E_disc^mem inside the pi/4 geodesic ball around each P in B+'. This is false.

Along a coordinate-plane geodesic, V(theta) = (mu/4)sin^2(2 theta), so V''(theta) = 2 mu cos(4 theta) < 0 for theta in (pi/8, pi/4). In Frobenius arc length s = sqrt 2 theta the sign change is at s = pi/(4 sqrt 2) = 0.555, which is below pi/4. So convexity fails whether 'pi/4 ball' means principal angle pi/4 or Frobenius geodesic radius pi/4. At Frobenius distance pi/4 the smallest Hessian eigenvalue is about -0.61 mu.

The full proof, C.7 Part 2 (p.78), does not use convexity. It cites the 'theta_basin = pi/4 contraction basin of every P established in Section 3', but Section 3 establishes that basin and the tan-law rate only along coordinate-plane geodesics. Oblique or multi-plane contraction is only assumed (Thm 3.15). Thm 3.14 item 4 leaves open (3.27); that concerns the lock on the smaller pi/(4 sqrt 2) ball, not the pi/4 basin.

C.7 and Thm 6.8 item 3 also assert 'bounded O(1) stream error for arbitrary sequence length whenever theta_write + theta_ISI < pi/4' without a regeneration-time condition such as (3.29). That condition is necessary, because the residual from the previous regeneration adds to the next write.

So the 'uniform O(1) error across arbitrarily long token streams' is not established as stated.

**Evidence.** Read the high-resolution crops of p.40: the statement of Thm 6.8 (rendered items 2-4) and the proof sketch with the quoted convexity sentence. Read p.78 (C.7 Part 2): 'Once Stage Ia-Ib place every write within geodesic distance ... < pi/8 (strictly inside the theta_basin = pi/4 contraction basin of every P established in Section 3) ... if single-pulse write error plus critical-damping ISI deflection satisfies theta_write + theta_ISI < pi/4, each discrete regeneration window contracts the angle error strictly back inside the basin before the next write arrives, guaranteeing uniform O(1) error'.

The Hessian formula (3.24) from Lemma 3.12 was checked against finite differences.

**Computation.** check_G33.py, SO(6), U = exp(theta J). Second derivative along the geodesic, by finite difference, which equals formula (3.24) and 2cos(4 theta):
- theta = 0.2: +1.393
- theta = pi/8: 0.000
- theta = 0.45: -0.454
- theta = 0.5554 (Frobenius distance pi/4): -1.212
- theta = 0.7: -1.884

Minimum Hessian eigenvalue in an orthonormal basis of so(6): +0.199 at pi/8 - 0.05, -0.199 at pi/8 + 0.05, and -0.606 at Frobenius distance pi/4.

### F29 — CONFIRMED (importance: medium)

**Corrected statement.** The maximum-principle step in B.5(iii) (p.72) bounds lambda r_max(r_max^2 - r0^2) by F_max (or by 0 at an interior vertex). This needs the MH-FatRG Slot-1 term to contribute nothing at the maximising vertex.

The proof gets that by assuming '(lambda^(1) = 0 and zero external force on Slot-1 parent nodes phi_P^(1))', so that stationarity gives r_P^(1) = 0. This assumption is not among Theorem 5.14's hypotheses, and it conflicts with the model in three ways:
- alpha^mem(z_i) >= 0 is allowed on the parent's isotropic mem fiber.
- Thm 3.7(3) gives coarse horizontal links blockdiag(U^(0), U^(1)) for both slots.
- In a multi-level pyramid, every non-apex parent's Slot-1 heads are part of the child field phi_c in the next-level cell (3.16), so they feel upward forces.
With any of these, r_P^(1) != 0 and the Slot-1 coupling can push outward at the maximum.

Independent toys confirm genuine stable equilibria with max ||phi^mem|| > r_bound. The excess is about 0.4-2.7% in norm and up to about 5.5% in epsilon_mem (which scales as r^2); in the radial force balance it ranges from 21% up to about 3x F_max. I could not reproduce the concern's specific '5-8%' figure in norm; the magnitude depends on the configuration.

In my collinear design, parent mass alone (Toy A) did not produce a violation. Coarse horizontal Slot-1 links did (Toy B), and so did upward coupling alone (Toy C).

The underdamped clause relies on a sublevel set {F_CH <= F_CH^lock} whose level is never defined or shown to exist and be non-trivial. Finally, 'preserves Section 3's mem lock' inherits the conditional status of the general-orientation lock, since (3.27) is open.

So the 'unconditional' lock (Thm 5.14 title and item iv; abstract) is not established. Its practical impact is small away from the threshold: the paper's own test runs at epsilon = 0.0166.

**Evidence.** Read the high-resolution crops of pp.33 and 72: the Thm 5.14 hypotheses ('non-negative interior isotropic quadratic mass alpha^mem(z_i) >= 0') and item (iv), and B.5(iii), including 'For the MH-FatRG Slot-1 collective Haar-wavelet cell (lambda^(1) = 0 and zero external force on Slot-1 parent nodes phi_P^(1)), equilibrium stationarity ... enforces phi_P^(1) = (1/4) sum eps_c U phi_c identically'.

Also read the underdamped sentence using F_CH^lock. A grep shows F_CH^lock appears nowhere else.

Read Thm 3.7 (p.13): Slot-1 has lambda^(1) = 0, and item 3 provides coarse horizontal links for both slots. Eq. (3.16) shows that child fields phi_c carry all K_z heads, so a parent's Slot-1 heads re-enter the next level's cell.

**Computation.** All toys are collinear, with transports = I, Haar signs (+,-,-,+), boundary children with E_mc forces of norm F_max, and alpha = 0 unless stated. Equilibria were found by BFGS or L-BFGS with analytic gradients and checked by |grad| and the Hessian.

- check_F29_1d.py, Toy A (mass alpha_1 > 0 on the parent only): ratio <= 0.98, no violation.
- Toy B (two parents with a coarse horizontal link on both slots, lambda = r0 = c^2 w = 1): ratio 1.0061 at w_c = 2 and 1.0107 at w_c = 100, with Slot-1 residual 0.71-0.87.
- check_F29_verifyB.py (lambda = 4, c^2 w = 2, w_c = 10): ratio 1.0176, |grad| = 3.5e-7, minimum Hessian eigenvalue 1.87; lambda r(r^2 - r0^2) = 1.214 F_max.
- check_F29_opt2.py and opt3.py: up to 1.027 (lambda = 20, r0 = 1.217, c^2 w = 20, w_c = 24.4; force balance 3.13 F_max).
- check_F29_wh*.py, with intra-block strain 0.05 and 0.2 times c^2 w: 1.0215 and 1.0116.
- check_F29_scan.py, Toy C (3 levels, upward coupling only): 1.0037, with Slot-1 residuals up to 0.18.

#### Additional findings of this verifier

- Where the paper holds up (p.16, p.59): the coordinate-plane lock is exact. At a saddle-node, eps^2 = sin^2(4 theta)/4 + 4cos^2(4 theta) >= 1/4, with equality only at theta = +-pi/8. The equilibrium inside |theta| < pi/8 is unique for every psi when eps < 1/2. eps_perp = 2 sqrt 6/9 = 0.5443 is correct. The sufficiency argument A.7(3) is logically valid given (3.27): the Gauss-lemma normal is U Omega_hat and the torque bound is correct. The A.8 induction is valid given its hypothesis: d_max is a bi-invariant metric, (3.29) is equivalent to gamma tan(2 theta*) <= tan(2(theta* - delta)), and non-identity signed permutations have d_max >= pi/2.
- (3.27) appears true but is tight. My adversarial L-BFGS on SO(3)-SO(12) always reaches exactly 1/(2 sqrt 2) at a coordinate plane, and that plane is a strict local minimiser (tangent Hessian eigenvalues 0.513 and 0.757 for d = 6). The paper's phrase 'confirms (3.27) with strict margin' (p.16) is therefore misleading: the inequality holds with equality on coordinate planes. The random-sample minimum (paper 0.409772; mine 0.4043 over 10,000 samples) never approaches the true infimum. The paper has a proof gap here, not a false statement.
- The hypothesis assumed in Theorem 3.15 (d_max contracts at least at the coordinate-plane rate (3.26) wherever d_max < pi/4) holds in every numerical test I ran. Adversarial maximisation of the rate violation on SO(3), SO(4) and SO(6) gives <= 6e-16. 300 integrated V_disc flows on SO(6) from oblique or multi-plane starts with d_max up to 0.784 all obey the tan-law bound and converge to I. Infinite-horizon non-accumulation is thus plausibly true but unproven.
- Proof A.8 (p.59) ignores the matter torque during regeneration, although Theorem 3.15 allows 'epsilon_mem << 1/2'. With epsilon > 0 the regeneration fixed point moves to theta_eq ~ (1/2) eps sin psi, so the residual bound tan(2 theta_res) <= gamma_reg tan(2 theta*) needs an additional offset term.
- Theorem 6.8 item 3 (p.40) contains an inconsistent conversion: 'd_geo(R_theta(u_g), rho(g)) < pi/8 (||R_theta - rho(g)||_F < 2 sin(pi/8) ~ 0.765)'. For a single-plane rotation by phi, ||R - I||_F = 2 sqrt 2 sin(phi/2). This equals 0.552 at phi = pi/8, and the stated value 0.765 corresponds to phi = 31.4 deg, not 22.5 deg.
- The Theorem 5.14 proof (B.5, p.72) has a further problem beyond those raised in F29. The assumption 'zero external force on Slot-1 parent nodes' can hold only at the apex layer. Below the apex, each parent's Slot-1 heads belong to the child field phi_c of the next-level cell (3.16). My three-level toy, with alpha = 0 and no coarse Slot-1 links, gives nonzero Slot-1 residuals and max ||phi^mem|| = 1.0037 r_bound.
- Theorem 5.2 is stated for general S_k with d_m = k+1, and B.1 Part (d) (p.68) relies on the general-orientation saddle-node lock. However, the paper checks (3.27) numerically only on SO(6), and Theorem 3.15 is formulated only for SO(6), so for k > 5 there is no stated support. My adversarial (3.27) checks up to d = 12 are favourable.
- Theorem 3.14 is titled 'Exact Global Nonlinear Basin Contraction', but the contraction law and the pi/4 basin are proven only along single coordinate-plane geodesics (rendered item 2; A.7(1)). Every item list in the paper begins with an empty rendered '1.', which offsets item numbers from the 'Part k' labels used in the proofs. This makes citations such as 'Theorem 3.14(3)' ambiguous.
- All scripts are in scripts/V3_memory_lock_chain/: check_327.py, check_327_bigd.py, check_327_local.py, check_327_random.py, check_315_rate.py, check_315_flow.py, check_E22.py, check_G33.py, check_coordplane.py, check_F29_1d.py, check_F29_scan.py, check_F29_verifyB.py, check_F29_opt2.py, check_F29_opt3.py, check_F29_wh.py and check_F29_wh_opt.py. check_F29.py, a slow 2-D variant, timed out and was not used.


---

## V4 — Routing (Protocol 1B, spinodal KL fracture)

### D15 — CONFIRMED (importance: medium)

**Corrected statement.** Algorithm 1 (p.21) skips active slots at t (line 4, 'Target t absorbs') and never proposes a move into s (line 5, v ∈ N(u)\{s}). The proof (A.16(2), p.64) builds its covering graph G̃ the same way: edges exist only for u ≠ t and v ≠ s. So Phase 1 explores only walks that never return to s and never pass through t, and UNSAT only certifies that (t, g_req) is unreachable in that restricted graph.

The statements claim more. Theorem 4.3(3) (p.22) promises 'exact UNSAT certification whenever no valid walk of length ≤ H exists'. It describes Phase 1 as exact BFS of 't-absorbed covering graph G̃ = V × G' and never mentions excluding s. Its K_hom is defined over t-avoiding walks, which may re-enter s. Prop. 4.4(i) (p.22), Theorem 5.4(ii) and Table 6 Regime 1 (pp.28–29), and B.2 (p.68, full covering graph using every edge) present Protocol 1B as an exact single-pass solver of unrestricted-walk G-STCON ('single-pass exactness on all graphs' at K_m = |G| = 120).

Counterexample built exactly as the concern describes: an s–t edge, and a triangle s–a–b with holonomy h = ρ((01)); set g_req = U_ts h. Under Theorem 4.3's own definition K_hom = 2. With K_m = 2, 4 or 120 and H = 10, Protocol 1B returns UNSAT with overflow = false. Yet the walk s→a→b→s→t has length 4 and product g_req, and it is t-avoiding until its last step. So Theorem 4.3(3) fails even under the paper's own t-avoiding semantics.

Under the unrestricted semantics of Theorem 5.4, a second failure appears: walks that must pass through t (an s–t edge plus a triangle t–c–d) also get UNSAT.

SAT answers are sound: the traced chain is a real walk whose product is g_req.

Scope of a fix: dropping '\{s}' repairs the s case. Letting walks pass through t clashes with the paper's 'zero reflection' design. The honest correction is to restrict the claimed problem to walks that never revisit s and stop at their first arrival at t, or else to change the algorithm.

**Evidence.** Algorithm 1 lines 4–5 (p.21): 'for each active slot (u,k_u) ∈ F_ℓ with u ≠ t do ▹ Target t absorbs; zero reflection' and 'for each 1-hop neighbor v ∈ N(u)\{s}'.

A.16(2) (p.64): 'directed t-absorbed covering graph ... edges ((u,g)→(v,U_vu g)) exist for all {u,v} ∈ E with u ≠ t and v ≠ s', and later '(t,g_req) is provably unreachable from (s,I) in G̃ within horizon H, certifying UNSAT'. The proof therefore establishes only the restricted claim.

Thm 4.3 (pp.21–22): K_hom is defined via 't-avoiding walks'; item 3 says 'exact UNSAT certification whenever no valid walk of length ≤ H exists'.

Prop 4.4(i) (p.22): 'unrestricted walks ... capped at K_m = |G| = 120 for single-pass exactness on all graphs ... Protocol 1B operates strictly in Regime (i)'.

Thm 5.4(ii) (p.28): 'For fixed finite G ... and unrestricted walks ... When K_hom ≤ K_m, both local mechanisms of Section 4 ... solve all instances'.

B.2 (p.68) uses the unrestricted covering graph, with an edge iff (u,v) ∈ E.

p.21 calls the walk s→A t→C⁻¹ i→C t 'spurious' even though its product is g_req. This shows the paper implicitly uses first-passage semantics at t, which contradicts the 'unrestricted walks' claims.

I searched the text for any other statement of the s-exclusion and found none outside line 5 and A.16. The Table 3 UNSAT benchmark ('odd-parity maze', max M_t = 1/3) rests on a parity obstruction that holds for all walks, so that reported verdict is plausibly unaffected.

**Computation.** Scripts are in scripts/V4_routing_protocol/: protocol1b.py (Algorithm 1 implemented verbatim with ρ(S5) ⊂ SO(6), M = tr(PᵀQ)/6, τ = 0.75), d15_d16_examples.py, d15_khom.py, d15_d16_random.py and d15_breakdown.py.

Example 1 (re-entering s), H = 10:
- K_m = 1 → OVERFLOW.
- K_m = 2, 4, 120 → UNSAT, overflow = False.
- K_hom under Thm 4.3's definition = 2.
- An unrestricted BFS of the covering graph finds [s,a,b,s,t] with product = g_req.
- Removing the '\{s}' exclusion gives SAT with the same walk.

Example 2 (passing through t): Protocol 1B returns UNSAT for every K_m; the unrestricted walk [s,t,c,d,t] reaches g_req.

Random G(10,14) graphs, edges labelled by a random transposition or I, H = 9, K_m = 120:
- 68 of 266 UNSAT verdicts were wrong under unrestricted-walk semantics.
- In a second sample of 59 wrong UNSATs: 19 were fixed by allowing re-entry to s, 29 by allowing passage through t, and 15 needed both.

4×4 grid, H = 9: 0 of 217 UNSATs were wrong, because both kinds of detour need length ≥ 10.

### D16 — CONFIRMED (importance: medium)

**Corrected statement.** Phase 2 follows the latched pointers, and that chain is a shortest path in the covering graph: each (v,g) is visited at most once. That is the only sense in which the proof sketch's 'terminates at (s,1) in L* steps without cycles' (p.22) and A.16's 'zero decoy contamination' (p.64) hold.

Its projection to the base graph can revisit a vertex v carrying two different elements g1 ≠ g2, i.e. the walk contains a closed sub-walk with non-trivial holonomy. Line 20 then drives the edge gates w_e → w_max on every traversed base edge.

Whenever this happens, cutting out the closed sub-walk gives a strictly shorter s→t walk inside the opened edge set. That walk still avoids re-entering s and stops at t, and its product is g_req·g2⁻¹·g1 ≠ g_req. The opened subgraph also contains a cycle with non-trivial holonomy, so it is frustrated: with Φ_s = I and Φ_t = g_req pinned, zero strain would force Φ_v = g1 = g2.

Shortest valid walks that are non-simple cannot be ruled out efficiently: restricting to simple paths is NP-complete (Thm 5.4(iii)).

Theorem 4.3(3) says Phase 2 'locks open exclusively an exact shortest valid walk with zero superposition collapse, zero decoy contamination (even for strictly shorter decoys)'. That is true of the pointer chain, and true of the gate pattern only when the traced walk happens to be simple. It is false in general.

The failure is the same kind of decoy-edge contamination that the paper's t-absorption was introduced to remove (the 'reflection artifact', p.21), now occurring at interior vertices.

**Evidence.** Algorithm 1 'Ensure: Locked valid walk gates w_e → w_max'. Line 20: 'driving KL-gates w_e → w_max on traversed edges and relaxing all other edges to w_min'. These are per-edge gates, as in the KL term of E_1A, eq. (4.2).

Thm 4.3(3) (p.22) makes the gate-pattern claim quoted above.

Proof sketch (p.22): 'Phase 2 terminates at (s,1) in L* steps without cycles'. This is true in V × G only.

A.16(2) (p.64): 'path product ∏ U_e = Φ_t = g_req and zero decoy contamination'. Nothing addresses vertices that repeat in the base graph.

Failure mode 3 (p.20) defines 'superposition collapse' as linear transport to an absorbing sink producing a convex mixture outside SO(6).

Table 3 benchmarks report recovered paths that are simple ('Exact A, len 6', etc.), so they never exercise this case.

I searched the paper for 'non-simple', 'simple walk', 'revisit' and 'without cycles'. Nothing handles base-vertex repetition.

**Computation.** d15_d16_examples.py, lollipop: edges s–a, a–t, and a triangle a–b–c with U_ba = ρ((01)); g_req = ρ((01)).
- Protocol 1B returns SAT with traced walk [s,a,b,c,a,t], which is non-simple.
- Opened gates: {sa, at, ab, bc, ca}. They contain s–a–t (length 2) and s–a–b–a–t (length 4), both with M = 1/3 against g_req.

d16_continuous.py, same opened gate pattern:
- min Σ‖Φ_v − U_vu Φ_u‖² with Φ_s = I and Φ_t = g_req pinned is 4.0.
- Each interior vertex has ‖ΦᵀΦ − I‖_F = 1.414.
- Linear transport with an absorbing t gives flux 0.4·I + 0.1·ρ((01)), normalised singular values [1,1,1,1,0.6,0.6], and a polar projection equal to I (the decoy), at distance 2.828 from g_req.

d16_random_gate.py, random G(10,14) graphs, H = 9, K_m = 120:
- 26 of 53 SAT answers had non-simple traced walks.
- In all 26, the opened gates contained a strictly shorter walk with the wrong holonomy.
- In 0 of those 26 did gate-level linear transport recover g_req.
- In all 27 cases with simple traced walks, the gate-level readout was exact.

### D17 — PARTIALLY CONFIRMED (importance: medium)

**Corrected statement.** Seven sub-claims; most hold, one numeric comparison holds only in the conservative direction, and one does not hold.

(1) Implicitness: correct. At a uniform equilibrium the gate obeys the paper's own (3.35) with per-edge strain Δ²/L²: logit w̃* = logit w̃_0 − c²Δw·Δ²/(2μ_w L²). So (4.5) is a condition in which μ_w appears on both sides. Equation (4.4) itself is correct as a statement at a given uniform w.

(2) Statement differs from proof: correct. Thm 4.2(4) (p.20) uses the prior values w̃_0, w_0. A.15(3) (p.63) keeps the equilibrium values w̃*, w*. Nothing justifies the substitution.
- Solving the self-consistent problem, the onset during slow annealing is μ_c = c²Δw²·h(w̃_c)·Δ²/L², where h(w̃) = w̃(1−w̃)/(w_min+Δw·w̃) and w̃_c is the same for every corridor. So the scaling μ_c ∝ Δ²/L² survives exactly, but the constant differs from Part 4's by h(w̃_c)/h(w̃_0).
- Take w̃_0 ≈ 0.88–0.90 (consistent with the 0.88066 gate value the paper reports for the valid corridor), w_min ≈ 0 and c = Δw = 1. For corridor C the true onset is 0.134 (0.125), against 0.045 (0.0375) from the explicit formula: a ratio of 2.97 (3.33). This reproduces the reader's 0.122 vs 0.037.
- The error runs in the conservative direction: annealing below the explicit value still suffices; it is about 3× lower than necessary.
- For other admissible parameters the explicit claim is simply false. With w_min = 0.1 and w̃_0 = 0.1 (or 0.05/0.05) no instability exists for any μ_w, yet Part 4 predicts one below 0.144.

(3) Ordering: correct. Onset is ordered by Δ²/L², and for S5 Δ² ∈ {6,8,10,12,14}. Length L = 9 with Δ² = 14 destabilises first (μ_c = 0.0615) ahead of L = 8 with Δ² = 6 (0.0334). Even L = 6 with Δ² = 14 (0.138) precedes L = 4 with Δ² = 6 (0.134). The verbal claim in Thm 4.2(4) and the abstract, 'shorter invalid decoys ... fracture first', therefore holds only at equal Δ².

(4) λ = 0: true, but the paper states it explicitly in Thm 4.2(2). The theory simply does not cover E_1A with λ > 0.

(5) One-edge collapse: correct that it is unproved; A.15 proves only linear instability.
- Numerically, the 1-edge-collapsed state has the lowest energy among k-edge-collapsed states.
- However, gradient flow in q (eq. 3.12) under 0.40→0.018 annealing can end in 2-, 3- or all-edge collapse, depending on the schedule and noise. These are metastable states.
- The decoy is still cut in every case, so the routing outcome is unaffected.

(6) Non-monotone in strain: correct at fixed μ_w when w_min > 0. Example: μ = 0.05 with w_min = 1e-3 and w̃_0 = 0.88. The uniform state is unstable for Δ²/L² between about 0.2 and 1.0. It is stable again for ≥ 1.5, where the gates are uniformly gated down. This does not happen for w_min = 0. During slow annealing the order of onset is still monotone in Δ²/L².

(7) Honest Limitation contradicting Thm 5.4/Table 6: not established. Table 6 assigns Mechanism 1A to K_m = 1, i.e. instances with K_hom ≤ 1. Invalid loops that share a vertex with the valid path give K_hom ≥ 2 at that vertex, which puts such graphs in Regime 2, so there is no literal contradiction. The real weakness is different: the Regime-1 guarantee for Mechanism 1A is nearly vacuous and unproved.

**Evidence.** Thm 4.2 (p.20):
- Part 2 assumes 'λ = 0'.
- Part 3: '(collapsing one edge w_e* → w_min) whenever μ_w < μ_spin := c²(Δw)²w̃*(1−w̃*)/w* · Δ²/L²'.
- Part 4: 'Because μ_spin ∝ Δ²/L², shorter invalid decoys experience strictly higher per-edge strain and fracture first ... Annealing μ_w below c²(Δw)²w̃_0(1−w̃_0)/w_0 · 6/L²_max destabilizes every invalid S5 corridor'.

A.15(3) (p.63): 'μ_spin ≥ 6c²(Δw)²w̃*(1−w̃*)/(w* L²)', i.e. it keeps w̃*. A.15(2) ends at 'loses linear stability'; there is no post-bifurcation argument.

Eq. (3.35) (p.19) and A.12(2) (p.62) give the self-consistent gate equilibrium.

The abstract (p.1) says 'severs shorter invalid decoys first (μ_spin ∝ Δ²/L²)'.

The numerical run on p.21 anneals 0.40→0.018, which brackets both the explicit and the self-consistent thresholds, so it cannot tell them apart.

The Honest Limitation (p.21) concerns 'short invalid loops [that] share vertices with a long valid path'.

Thm 5.4(ii) (p.28) and Table 6 Regime 1 (p.29) read 'Spinodal KL-Fracture (Section 4, K_m = 1)'. B.2 (p.68) proves Regimes 1–2 only for the K_m-head wavefront.

The paper gives no parameter values (c, w_min, w_max, w̃_0) for Mechanism 1A, so the reader's figures are tied to a parameter choice of their own.

**Computation.** d17_spinodal.py:
- The Schur formula (4.3) matches a direct 6×6 solve to 1e-12 for L = 4 and 6.
- The self-consistent uniform state is critical (|∇| = 4e-11), and its finite-difference mean-zero curvature (−0.302279) equals (4.4).
- Onset vs explicit formula (C and B):
  - w̃_0 = 0.88, w_min ∈ {0, 1e-3}: 0.1337/0.0450 and 0.0991/0.0333, ratio 2.97.
  - w̃_0 = 0.5, w_min = 1e-3: ratio 1.35.
  - w_min = 0.1, w̃_0 = 0.1: no instability at any μ (explicit formula gives 0.1439 for C).
- With w̃_0 = 0.9: 0.1248 vs 0.0375.
- Fixed μ = 0.05: curvature is positive for x ≤ 0.1, negative for 0.2–1.0, positive for x ≥ 1.5.
- Onsets: L9/Δ²14 = 0.0615, L8/Δ²6 = 0.0334, L6/Δ²14 = 0.1384, L4/Δ²6 = 0.1335.

d17_postbif3.py and d17_postbif4.py (LSODA gradient flow in q, analytic Hessian), end-of-schedule outcomes:
- C: 1-collapse in most runs, but a 3-collapse in 8 of 8 runs for one schedule (200 steps, T = 1000, noise 0.01).
- B: 1-, 2- or 6-collapse depending on schedule and noise.

d17_barrier.py, k-collapse energies for B at μ = 0.018: 0.0174, 0.0274, 0.0391, 0.0512, 0.0634, 0.0757 for k = 1…6. Starting from a 2-collapse, the state stays a 2-collapse (a metastable minimum).

#### Additional findings of this verifier

- Places where the paper is right: the series-resistor Schur complement (4.3) and the second variation (4.4) of Thm 4.2 are correct. (4.3) matches a direct 6×6 harmonic solve to 1e-12, and the finite-difference curvature at the self-consistent uniform state equals (4.4). Valid corridors with Δ² = 0 are indeed always stable.
- The abstract's scaling 'μ_spin ∝ Δ²/L²' survives the self-consistent treatment exactly. At onset the gate value w̃_c depends only on (w_min, Δw, w̃_0), so μ_c = c²Δw²·h(w̃_c)·Δ²/L² is the same constant times Δ²/L² for every corridor. What is wrong is the explicit constant in Thm 4.2(4) and the gloss that shorter decoys always fracture first.
- Mechanism 1A's guarantee region versus its demonstrations: Table 6 (p.29) ties Mechanism 1A to K_m = 1, which requires K_hom ≤ 1.
  - If t counts as a junction, K_hom ≤ 1 means every walk reaching t carries the same holonomy, so no decoy can exist and the guarantee is vacuous.
  - The paper's own Mechanism-1A demonstrations lie outside Regime 1. Torture Test 1 has 3 distinct holonomies at t. The shared-trunk diamond has 2 at its merge vertex.
  - B.2 (p.68) proves Regimes 1–2 only for the K_m-head wavefront. The Regime-1 claim for Mechanism 1A in Thm 5.4(ii) is therefore unproved rather than contradicted.
- p.21 calls the walk s→A t→C⁻¹ i→C t (product g_req) a 'spurious' reflection artifact. Under the unrestricted-walk G-STCON of Thm 5.4/B.2 this is a valid witness. The paper is therefore implicitly using first-passage semantics at t, inconsistent with its 'unrestricted walks' complexity claims. D15's pass-through-t failures follow from this design choice. The re-entry-to-s failure has no such justification: it violates even Thm 4.3's own t-avoiding definition.
- The paper's Table 3 benchmarks are probably unaffected by D15/D16. The reported recovered walks are simple. On bipartite grids with far-apart endpoints and a modest horizon, neither re-entering s nor passing through t is possible within H: a 4×4 grid test with H = 9 gave 0 of 217 wrong UNSATs. The NAG-maze UNSAT instance rests on a parity obstruction valid for all walks.
- Thm 4.3 is internally inconsistent about its covering graph. Item 3 calls it 'G̃ = V × G (t-absorbed)'. K_hom counts t-avoiding walks that may re-enter s. A.16 silently deletes every edge into s. The proof's induction claim (b), 'occupied frames equal the exact set reachable in G̃', is right only for the A.16 graph. That graph is not the one in the theorem statement.


---

## V5 — AG-MG speedups (Table 4, work, warm start)

### A05 — CONFIRMED (importance: medium)

**Corrected statement.** The paper's own Mode-I data (Table 4, pp.25-26) do not support the headline π-flux range '100×–143.6× W-cycle speedup up to L = 64'. The range appears in the Abstract (p.1), Contribution 3 (p.5: '100×–143×' on 'π-flux bundles (H_p = −I_4)'), Remark 4.7 Mode I (p.25: 'all the way to L = 64'), Table 12 row 6 (p.47: '100.2×–143.6× W-cycle to L = 64') and the §7.2 spin-glass wall (p.48: 'preserving 100×–143.6× W-cycle speedups on structured π-flux frustration').

Table 4's uniform π-flux row at L = 32 has ρ_2G = 0.528, ρ_W = 0.625, which by the paper's own formula ln ρ_W / ln ρ_bare gives 84.0×. The 143.6× maximum is the uniform L = 8 entry. The 100.2× floor quoted in Table 12 is the scrambled π-flux L = 32 entry. The true π-flux minimum over L = 8–64 in Table 4 is therefore 84.0×. Theorem 4.8(2) (p.26) uses the wider range 66×–143×, which is consistent with Table 4 for π-flux.

The L = 32 entry is also inconsistent with the paper's exact gauge covariance (Thm 4.6(3)). Uniform and scrambled π-flux agree to within 0.002 in ρ_W at L = 8, 16 and 64 but differ at L = 32 (0.625 vs 0.570). With converged test vectors, both give the identical two-grid rate 0.4487. So the 84.0× is an outcome of the random eigenvector-free setup, and the paper's own procedure does not guarantee a ≥100× floor.

**Evidence.** Read Table 4 at 220 dpi (pp.25-26). Uniform π-flux rows: L = 8, 16 → ρ_2G 0.397, 0.443; ρ_W 0.447, 0.540; 143.6×, 109.9×. L = 32, 64 → ρ_2G 0.528, 0.439; ρ_W 0.625, 0.564; 84.0×, 102.3×. Scrambled π-flux rows: L = 8, 16 → 143.5×, 109.7×; L = 32, 64 → ρ_W 0.570, 0.565; 100.2×, 101.8×.

Caption: 'Speedup is ln ρ_W / ln(ρ_bare)' with ρ_bare = 0.99441.

Headline wording checked on p.1, p.5 item 3, p.25 Remark 4.7 Mode I (which explicitly corresponds to Table 4's 'eigenvector-free Mode I setup'), p.47 Table 12 row 6 ('Frustrated π-flux AG-MG (H_p = −I_4) … 100.2×–143.6× W-cycle to L = 64') and p.48 wall item.

Thm 4.8(2), p.26: 'ρ_2G ≈ 0.44–0.49, ρ_W ≈ 0.54–0.69, 66×–143× speedup up to L = 64'. Thm 4.6(3), p.24: the Galerkin coarse spectrum is 'strictly invariant under arbitrary local gauge transformations (verified on scrambled π-flux to relative error 7.981×10⁻¹⁶)'.

No qualification anywhere restricts the 100× claim to the scrambled case or to particular L.

**Computation.** Recomputed ln ρ_W / ln(0.994412) for every π-flux entry. It reproduces the table to ±0.2 (e.g. 0.625 → 83.9×, 0.570 → 100.3×, 0.447 → 143.7×, 0.564 → 102.2×).

Built the d_h = 4 uniform (Landau gauge) and SO(4)-scrambled π-flux operators. Two-grid with an ideal 2-slot P (8 exact ground vectors, block-QR on 2×2 blocks), 2+2 Richardson ω = 0.14:
- ρ_2G = 0.3971 (L = 8), 0.4489 (L = 16), 0.4487 (L = 32).
- Identical for uniform and scrambled.
- These match Table 4's 0.397, 0.443 and the scrambled L = 32 value 0.446, but not the uniform L = 32 value 0.528.

Ideal W-cycle (γ = 2, coarsest exact):
- With Jacobi-scaled coarse smoothing: ρ_W = 0.41–0.60, i.e. 92–113× at L = 32.
- With plain Richardson 0.14 on coarse levels: 38× at L = 32.
- So the W-cycle figure near 100× at L = 32 depends on implementation details. Scripts: scripts/V5_multigrid_speedups/a05_wcycle.py and a05_wcycle_jac.py.

### D14 — CONFIRMED (importance: medium)

**Corrected statement.** Table 4's ρ_Stat and ρ_1-Slot entries for π-flux at L ≥ 16 cannot be asymptotic convergence factors of the method the caption describes. The entries are 0.949–0.980: uniform 0.976/0.965/0.949 and 0.980/0.962/0.953; scrambled 0.969/0.955/0.951 and 0.953/0.954/0.949. Under the table's own formula they would mean 3.6×–9.3× per-cycle speedups. That contradicts the text's 'collapses to 1.0× speedup' (Abstract), '1.1×' (p.44), 'ρ_1-Slot ≥ 0.949, yielding zero speedup' (Thm 4.5(3), p.23), 'Static RG collapses (12.5% capture, 1.000×)' (Table 12) and 'forcing ρ_2G to remain near ρ_bare' (A.17, p.65).

A rigorous lower bound rules these values out:
- On 2×2 blocks, the 8-dimensional π-flux ground space has block Gram (4/L²)I.
- So for any prolongator of block rank d_h = 4, the capture matrix over the ground space has trace ≤ 4, and some ground vector has capture ≤ 1/2.
- The Xu–Zikatanov identity for the symmetric 2+2-sweep two-grid then gives ρ_2G ≥ 1 − (1 − ρ_bare)/(1 − c) ≥ 1 − 2(1 − ρ_bare) = 0.98882 (≈ 1 − 8ωμ = 0.9888).
- The W-cycle error operator dominates the two-grid one in the A-order, so ρ_W ≥ ρ_2G as well.

Exactly: covariant static averaging and a converged 1-slot space each annihilate a 4-dimensional subspace of the ground space, so ρ = ρ_bare = 0.994412 (1.00×). The '1.0×' text claims are therefore correct, and the Table 4 entries are what is wrong.

The paper never specifies how ρ is measured. p.23 says only 'true Galerkin 2-grid and multilevel … contraction factors'. A truncated power-iteration one-step ratio after about 20–30 cycles reproduces both the magnitude and the L = 8 vs L ≥ 16 pattern (about 0.98–0.99 at L = 8, 0.94–0.97 at L ≥ 16). Plain 10- or 30-cycle geometric averages give lower values (0.57–0.93) than the table, so the entries look like an under-converged finite-iteration estimate rather than a short fixed-cycle average.

**Evidence.** Table 4 caption (p.25): 2 pre + 2 post weighted-Jacobi sweeps (ω = 0.14); ρ_bare = (1 − 0.14×0.01)⁴ = 0.99441; speedup = ln ρ_W / ln ρ_bare.

Thm 4.5(3), p.23: 'any 1-slot adaptive prolongator (n_c = d_h per 2×2 block) has block rank d_h < 2d_h … ρ_1-Slot ≥ 0.949, yielding zero speedup'.

A.17 (p.65) gives v1|_B = (cos π/8, sin π/8, cos π/8, sin π/8) and v2|_B = (sin π/8, cos π/8, −sin π/8, −cos π/8). They are orthogonal with equal norms, which is exactly the (4/L²)I block-Gram property. A.17 also concludes 'forcing ρ_2G to remain near ρ_bare'.

A.19 (p.66) uses the same Xu–Zikatanov framework for upper bounds; the lower bound follows identically from M̄ ⪰ (1/4ω)I for 2+2 sweeps.

Table 11 (p.46, a different smoother and a tolerance-based protocol) gives static ρ_MG = 0.992 and 1.1×. That is consistent with theory, and inconsistent with Table 4's static column.

The four L = 8 entries in Table 4 (0.989/0.994/0.993/0.991) do satisfy the bound; all L ≥ 16 entries violate it.

**Computation.** Script: scripts/V5_multigrid_speedups/d14_twogrid.py (dense, exact). For L = 8 and 16, uniform and SO(4)-scrambled:
- λ_1 = 1.171573 = 4 − 2√2, multiplicity 8.
- max|G_Bᵀ G_B − (4/L²)I| ≤ 1e-15.

Exact ρ_TG:
- Covariant static (tree transports): 0.994412; capture eigenvalues min/mean/max 0/0.4268/0.8536.
- Converged 1-slot: 0.994412; capture min 0, mean 0.5000.
- Naive static: 0.994412 (uniform); 0.99389 and 0.99367 (scrambled, L = 8, 16).
- 1-slot from random vectors after 20/100/400 smoothing sweeps: 0.99265–0.99441.
- All of these are ≥ the bound 0.98882; implied speedups are 1.00–1.32×.
- Converged 2-slot: 0.3971 and 0.4489 (Table 4 lists 0.397 and 0.443).

Table 4 values: ln(0.949)/ln(0.99441) = 9.34× and ln(0.980)/ln(0.99441) = 3.60×.

Finite-cycle tests (sparse static two-grid, L = 8–64, random start; d14_finite_cycles.py and d14_power.py):
- A-norm averages: 0.65–0.68 (10 cycles), 0.84–0.85 (30), 0.94–0.95 (100). Residual averages: 0.57 (10 cycles), 0.77–0.79 (30).
- One-step residual ratio at cycle 30: 0.987 (L = 8), 0.936 (16), 0.954 (32), 0.951 (64). At cycle 200 it is 0.990–0.994, approaching ρ_bare.

### D18 — PARTIALLY CONFIRMED (importance: medium)

**Corrected statement.** The core points are right.

(1) The quoted speedups are per-cycle convergence ratios against 4 fine-level sweeps (Table 4 caption: ln ρ_W / ln ρ_bare, 'matched 4-sweep bare baseline'). They are not work-normalized.

(2) The work claim in Algorithm 2 line 12, Σ(2/4)^z W_0 < 2W_0 (likewise A.19, which counts vertices), is wrong. The first 2×2 coarsening maps 16 fine dofs (4 sites × d_h = 4) to n_c = 8, so dofs only halve. Coarse levels carry dense 8×8 blocks in a 5-point stencil (40 nonzeros per row), against 5 (uniform Landau gauge, ±I links) or 17 (dense SO(4) links) per fine row. Counting smoothing, residual and transfer operations with γ = 2 and a direct coarsest solve, one W-cycle costs:
- uniform π-flux: 6.7–10.9 fine-level visits (9–16 counting matvecs only), i.e. 13.7–22.4 times the 4-sweep baseline;
- scrambled π-flux: 3.3–5.0 fine-level visits (3.4–5.4 matvecs only), i.e. 4.9–7.5 times the 4-sweep baseline.
The claimed figure is 1.75–1.97 W_0. O(N) scaling still holds.

Work-normalized speedups are therefore about 4–10× for uniform π-flux and about 14–29× for scrambled π-flux. That is roughly an order of magnitude below 100–143.6×. The concern's '5.3–15.6 W_0' and '5–16×' are in the right range, but the exact figures depend on the accounting and the link density; the concern understates the dense-link case.

(3) The baseline is L-independent by construction: λ_min(A_0) = μ_crit = 0.01 for every L, and ξ = μ_crit^{-1/2} = 10 is stated at eq. (4.6). So 'scale-independent' measures MG robustness on a massive (off-critical for L ≳ 3ξ) problem. It does not show freedom from critical slowing down at scale L. MG L-independence is still non-trivial, since Table 11's Over-QR degrades with L.

(4) The 100× range omits Table 4 rows at 84.0× (uniform π, L = 32), 71.5× (scrambled flat, L = 64) and 73.7× (flat).

(5) Gate 1 (Table 13, p.49) is a future-prototype criterion ('π-flux AG-MG ≥ 100× speedup' for a 4×4→32×32 prototype). The current L = 32 uniform result (84.0×) would not meet it, but calling this a 'failure' of Gate 1 is an extrapolation.

**Evidence.** Table 4 caption (p.25). Algorithm 2 line 12 (p.25): 'total work Σ_{z=0}^{Z−1}(2/4)^z W_0 < 2W_0 = O(N)'. A.19 (p.66): 'visits Σ 2^z (N/4^z) < 2N coarse vertices'; this counts vertices and ignores 8 dofs per coarse vertex and dense couplings. Algorithm 2 line 10 / eq. (4.8): 2×2 block-QR with n_c = 2d_h = 8 and a '5-point Galerkin' coarse stencil.

Eq. (4.6), p.23: μ_crit = 0.01, ξ = 10. The Lvls column in Table 4 (3–6 levels for L = 8–64) matches the hierarchy used in my count. Table 13 Gate 1 (p.49). Abstract wording: 'achieving 100×–143.6× scale-independent W-cycle acceleration'.

**Computation.** Script: scripts/V5_multigrid_speedups/d18_work.py. Count is multiply-adds over nonzeros: per non-coarsest visit, 4 smoothing matvecs + 1 residual + restriction + prolongation; level z visited 2^z times; coarsest is 32 dofs solved directly.

| L | Uniform π: W/W_0 (matvec-only) | Uniform π: ×4-sweep baseline | Uniform π: normalized speedup | Scrambled π: W/W_0 (matvec-only) | Scrambled π: ×4-sweep baseline | Scrambled π: normalized speedup |
|---|---|---|---|---|---|---|
| 8 | 6.66 (9) | 13.7 | 10.5× | 3.30 (3.35) | 4.9 | 29.3× |
| 16 | 9.10 (13) | 18.7 | 5.9× | 4.29 (4.53) | 6.4 | 17.2× |
| 32 | 10.32 (15) | 21.2 | 4.0× | 4.78 (5.12) | 7.1 | 14.1× |
| 64 | 10.93 (16) | 22.4 | 4.6× | 5.03 (5.41) | 7.5 | 13.6× |

The paper's sum Σ(2/4)^z is 1.75–1.97.

Speedup formula re-verified for all 8 π-flux entries. λ_min(A_0) = 0.0100 for all L (exact diagonalization).

### H36 — PARTIALLY CONFIRMED (importance: low)

**Corrected statement.** The core objection is right. C.12 (p.82) derives k_warm = O(ln(ε_U/(Δ_gap ε_tol))) and then declares it 'independent of system volume L²'. That holds only if Δ_gap is bounded below uniformly in L. Δ_gap is the separation between the spectrum of A(t) in [0, λ_lo) and in [λ_lo, λ_hi]; ρ_cheb depends only on λ_hi/λ_lo, which is L-independent.

For uniform π-flux with δ = 0.01 and the paper's fixed λ_lo = 0.12 (Table 11), there is no such gap. I used the exact dispersion (4.7), checked against exact diagonalization:
- The first excited level of A is 0.389, 0.193, 0.1155, 0.0783 at L = 8, 12, 16, 20. The concern's 0.446, 0.204, 0.119, 0.080 are the quadratic approximation δ + (2π/L)²/√2. The level falls below λ_lo between L = 12 and 16 and tends to δ.
- dim V_low (counting d_h = 4 colours) grows from 8 at L = 8, 12 to 40 (L = 16), 104 (L = 32), 392 (L = 64) and 1704 (L = 128).
- The spectral gap across λ_lo shrinks irregularly and roughly like L⁻²: 0.110 (L = 16), 0.028 (L = 32), 0.0125 (L = 48), 0.0071 (L = 64), 0.0033 (L = 128).
- The top of V_low sits only 0.0045 below λ_lo at L = 16, 32, 48, 64.

Hence the proved bound grows at least like ln(1/Δ_gap) ~ 2 ln L. Worse, the Davis–Kahan step (sin Θ ≤ 8ε_U/Δ_gap) becomes vacuous once 8ε_U ≥ Δ_gap. That already happens in the paper's L = 12 test: ε_U ≈ 0.04, so 8ε_U = 0.32 > Δ_gap ≈ 0.18. Remark 4.7 (p.25) itself concedes that isolating the valleys at L = 64 needs λ_lo = 0.016 and Chebyshev degree O(L). The main-text statement (p.45) does mention the O(ε_U/Δ_gap) drift but writes k_warm = O(ln(ε_U/ε_tol)), which hides the dependence; so 'silently' is slightly overstated.

One correction to the concern: L = 12 is not the only warm-start test. Remark 4.7 (p.25) and Table 12 row 6 ('6–12-sweep warm-start 84.3×–109.1×') report a warm start at L = 32 scrambled π-flux, in the small-gap regime. There, 0 refresh sweeps give ρ_W = 0.735 (55×), and 8–12 sweeps recover ρ_W = 0.624 (84.3×), against 100.2× cold in Table 4 and 6 sweeps/109.1× at L = 12. This single point uses a different mode, drift and sweep count, so it neither establishes nor refutes volume independence.

The Over-QR cold-setup decline in Table 11 is real: 139.7 → 108.7 → 67.4×, with ρ_MG 0.368 → 0.451 → 0.614 at L = 8, 16, 20. It is consistent with the growing V_low below the fixed λ_lo.

**Evidence.** Thm 6.14 item 'Warm-Start Online Setup Amortization' (p.45): 'the low-mode subspace drifts by O(ε_U/Δ_gap), requiring only k_warm = O(ln(ε_U/ε_tol)) ≪ k_cold'.

C.12 Part 2 (p.82): 'V_low(t) … eigenvalues in [0, λ_lo) separated by spectral gap Δ_gap from [λ_lo, λ_hi] … ρ_cheb = (√κ_hi − 1)/(√κ_hi + 1), κ_hi = λ_hi/λ_lo … k_warm = O(ln(ε_U/(Δ_gap ε_tol))), independent of system volume L²'. Also: ||A(t1) − A(t0)||_op ≤ 8ε_U.

Table 11 (read at 250 dpi, p.46): λ_lo = 0.12, k_smooth = 36. π-flux Over-QR 12v at L = 8/16/20: 14/18/29 iterations, 139.7/108.7/67.4×.

p.45 text: L = 12, ||δU_e||_F ≈ 0.04/link, 6 warm sweeps → 109.1×.

Remark 4.7 (p.25): L = 32 scrambled π-flux, ε = 0.05 rad/edge, 8–12 warm sweeps → ρ_W = 0.624 (84.3×). Same remark: 'cold-start fine-grid Chebyshev down to λ_lo = 0.016 at L = 64 … requires polynomial degree O(L)'.

**Computation.** Script: scripts/V5_multigrid_speedups/h36_gap.py. The dispersion matches exact diagonalization to 1e-14 at L = 8, 12, 16.

| L | First excited level (exact) | Quadratic approximation | dim V_low (×4 colours) | Gap across 0.12 | λ_lo − max eig(V_low) |
|---|---|---|---|---|---|
| 8 | 0.3889 | 0.4462 | 8 | 0.379 | 0.110 |
| 12 | 0.1927 | 0.2039 | 8 | 0.183 | 0.110 |
| 16 | 0.1155 | 0.1190 | 40 | 0.110 | 0.0045 |
| 20 | 0.0783 | 0.0798 | 40 | 0.070 | 0.042 |
| 24 | — | — | 72 | 0.086 | — |
| 32 | 0.0370 | — | 104 | 0.028 | 0.0045 |
| 48 | — | — | 232 | 0.0125 | 0.0045 |
| 64 | 0.0168 | — | 392 | 0.0071 | 0.0045 |
| 96 | — | — | 968 | 0.0094 | 0.0013 |
| 128 | — | — | 1704 | 0.0033 | 0.0007 |

Davis–Kahan check at L = 12: 8ε_U = 0.32 vs gap 0.18.

#### Additional findings of this verifier

- Thm 4.8(2) (p.26) is itself contradicted by Table 4 rows inside its stated class. It claims ρ_2G ≈ 0.44–0.49, ρ_W ≈ 0.54–0.69 and 66×–143× for 'flat, gauge-scrambled flat, uniform/scrambled π-flux, coherent domain walls, and smooth roughness σ_F ≲ 0.3'. But Domain Wall at L = 32 has ρ_W = 0.761 (48.8×). Uniform π at L = 32 has ρ_2G = 0.528. Rough SO(4) with σ_F = 0.25 at L = 32 has ρ_W = 0.692 (65.8×).
- Two-table inconsistency on the static baseline. Table 11 (p.46; iterations to 1e-6, a different smoother) reports static ρ_MG = 0.992 and 1.1× on π-flux, which matches theory (exact asymptotic ρ = ρ_bare). Table 4 (pp.25-26) reports static ρ = 0.949–0.976 on π-flux at L ≥ 16, which the Xu–Zikatanov bound rules out.
- Vindication of part of Table 4: the 2-slot ρ_2G column looks like genuine asymptotic two-grid rates. My exact computation with converged 2-slot spaces gives 0.3971 (L = 8), 0.4489 (L = 16) and 0.4487 (L = 32), against Table 4's 0.397, 0.443 and 0.446 (scrambled L = 32). The finite-iteration artifact identified in D14 therefore seems confined to the slowly converging static/1-slot columns and the outlier uniform L = 32 entry. W-cycle ρ_W values depend strongly on the coarse smoother: in my runs, 38–113× at L = 32 depending on the smoother. ρ_W also rises from L = 8 to L ≥ 16 in every variant, as it does in Table 4 (0.447 → 0.540 → 0.57). So the 143.6× top of the range is a small-lattice value.
- Static capture: Table 4 caption says 'worst-case Valley-2 hits 0.1250' and Table 12 says '12.5% capture', yet Thm 4.5(3) says static averaging 'annihilates Valley 2'. Exact computation shows the worst-case static capture over the 8-dimensional ground space is exactly 0 (mean 0.4268, max 0.8536), both for naive Landau-gauge averaging and for gauge-covariant tree transports. The 0.125 figure is not the worst case.
- Davis–Kahan hypothesis in Thm 6.14 / C.12: the theorem assumes only ε_U ≪ 1, but the bound sin Θ ≤ 8ε_U/Δ_gap needs 8ε_U ≪ Δ_gap. In the paper's own L = 12 test (ε_U ≈ 0.04), 8ε_U = 0.32 exceeds the gap of about 0.18, so the stated bound is vacuous exactly where it is 'verified'.
- Minor notation issues. Table 4 calls the smoother 'weighted Jacobi (ω = 0.14)', but ρ_bare = (1 − 0.14×0.01)⁴ corresponds to Richardson with step 0.14; true Jacobi with diag(A_0) ≈ 2.84 would give ρ_bare = 0.99803. Eq. (4.6) states λ_max(A_0) ≈ 6.8–8.0, but for π-flux λ_max(A_0) = 4 + 2√2 − λ_1 + μ = 5.667 (6.83 is λ_max(K_0)). Neither affects the verdicts: the D14 lower bound only gets tighter under the Jacobi reading.
- Gate 1 (Table 13, p.49) sets 'π-flux AG-MG ≥ 100× speedup' as a pass criterion for a 4×4→32×32 prototype. The paper's current L = 32 uniform π-flux result (84.0×) is below that threshold, and the uniform/scrambled split at L = 32 (84.0× vs 100.2×) shows the threshold sits within run-to-run variation of the paper's own random setup.


---

## V6 — Complexity claims (PSPACE, P, NL, ⊕L, VLSI, Def 5.1)

### A04 — CONFIRMED (importance: medium)

**Corrected statement.** The formal statements are correctly qualified: Prop. 4.4(iii) (p. 22), Thm 5.4(iv) (p. 28) and App. B.2 'Regime 4' (p. 68) claim PSPACE-completeness only for BOUNDED-LENGTH walk reachability with a binary-encoded bound ℓ. That is exactly Jerrum's (1985) minimum-generator-sequence problem, embedded as a one-vertex multigraph with one self-loop per generator; PSPACE membership follows from Savitch on the |V|·k! product graph. The headline restatements drop the qualifier. These are the abstract (p. 1, 'PSPACE-complete for scaling S_k'), Contribution 4 (p. 5, 'PSPACE-complete scaling-group reachability'), Table 6 row 4 (p. 29) and §7.2 item 3 (p. 48, 'scaling G = S_k (k = Θ(n)) is PSPACE-complete (Jerrum, 1985)'). They also place it beside regimes 1–2, which concern unrestricted walks. The hardness comes from the binary length bound, not from scaling the group. On the same one-vertex instances without a bound, the question is whether g_req ∈ ⟨Γ⟩; in a finite group the generated monoid is a subgroup, so Schreier–Sims decides it in polynomial time. With a unary bound the problem is in NP. More generally, unrestricted walk reachability with explicit S_k labels is NP-complete. It is in NP because inside each strongly connected component the u→w walk labels form one coset H_u·q, with H_u generated by Schreier generators. It is NP-hard already on layered DAGs, which B.2 itself notes. Calling the unrestricted problem PSPACE-complete would therefore imply NP = PSPACE. The headline should read 'PSPACE-complete for bounded-length (binary ℓ) walk reachability over scaling S_k'.

**Evidence.** Read the page images: p. 1 abstract (i); p. 5 Contribution 4; p. 22 Prop 4.4(iii), qualified 'bounded-length'; p. 28 Thm 5.4(iv), qualified 'bounded-length walk reachability'; p. 29 Table 6 row 4 'Scaling S_k (k=Θ(n)) or S_5^m | PSPACE / NP-complete | Reduction from Jerrum (1985) exponential covering space k!|V| forbids poly-head worst-case solution', unqualified; p. 29 proof sketch; p. 68 B.2 Regime 4 ('given a generating set Γ ⊆ S_k, target g_req, and binary-encoded bound ℓ ... single-vertex (or two-vertex) directed multigraph with one self-loop per generator'); p. 48 §7.2. The concern's '§7.2 wall 2' is the list item numbered 3 on p. 48, because item 1 renders empty. The concern's description of Jerrum (binary length bound) matches the paper's own App. B.2 wording.

**Computation.** Scripts are in scripts/V6_complexity/. a04_group_reach.py: sympy Schreier–Sims decided membership in random 3-generator subgroups of S_20, S_40 and S_80 (orders with 19, 48 and 119 digits) in 0.03, 0.77 and 51 s (pure Python, polynomial). A cyclic subgroup of S_197 of order 7.42e12 correctly rejects a transposition. For strongly connected digraphs with S_4/S_5 labels, the coset lemma (walk labels u→w = H_u·q, H_u from Schreier generators t(a)σt(b)^-1) matched BFS on V×G for 274/274 (u,w) pairs. a04_np_hard_dag.py: a subset-sum to layered-DAG reduction (labels c^{a_i}, c a product of prime cycles, k=129, |⟨c⟩| = 6,469,693,230) agreed with brute force on 300/300 instances.

### E19 — CONFIRMED (importance: medium)

**Corrected statement.** With V_Ω = Θ(n) cells, d = O(1), b = O(1) and O(1)-bit latches, (5.1) gives S_bits = Θ(n). Running T(n) = poly(n) micro-steps, the Prop 5.3 machine can decide at most DTISP(poly(n), O(n)) ⊆ P ∩ DSPACE(n); with no time bound it is limited to DSPACE(n). 'Capturing all of P' would therefore need P ⊆ DSPACE(n), which is open. P ≠ DSPACE(n) is known by padding (Book 1974), so at least one of the two inclusions fails. The premise is also wrong as stated: 'simulates any DSPACE(n) deterministic CA or TM ... with adaptive time T(n) = poly(n)'. Linear-space machines may run 2^{Θ(n)} steps, and a poly-time simulation of all of DSPACE(n) would give DSPACE(n) ⊆ P and, by padding, PSPACE = P. O(1) step overhead only makes total time proportional to the simulated run. The CA embedding in B.2(i) is a sketch: it stores symbols in B^+_{d_m} and invokes a 'synchronized two-phase READ-NEIGHBORS/WRITE-UPDATE micro-cycle'. It never shows how (3.11)–(3.12) with the listed energies realize an arbitrary δ_CA, so the controller is assumed. Correct statements: Θ(n) cells with poly(n) time give DTISP(poly(n), n); poly(n) cells with poly(n) time could give P, if the embedding is granted.

**Evidence.** p. 27 Def 5.1 and (5.1) S_bits = Θ(b(ΣV_z d_z + Σ|E_z| d_z d_h) + |E|); p. 27 Table 5 row B2 ('Θ(n) | O(1) | poly(n) | Simulates DSPACE(n) deterministic CAs/TMs; captures all of P'); p. 28 Prop 5.3(i) (V_Ω = Θ(n), |θ| = O(1), d = O(1), b = O(1)); p. 68 B.2(i) ('Since 1D/3D CAs of size n simulate any DSPACE(n) deterministic Turing machine with O(1) time slowdown per head move, adaptive time T(n) = poly(n) captures all of P'). No passage elsewhere qualifies the claim. The citation exists: R. V. Book, 'Comparing complexity classes', JCSS 9(2):213–229, 1974 (https://api.crossref.org/works/10.1016%2FS0022-0000%2874%2980008-5). The padding facts 'DSPACE(n) ⊆ P ⇒ PSPACE = P' and 'DSPACE(n) ≠ P' are a standard exercise (https://classes.cs.uchicago.edu/archive/2015/spring/28100-1/HW7.pdf).

**Computation.** none (standard complexity/padding argument; citation checked by web search)

### E20 — CONFIRMED (importance: medium)

**Corrected statement.** Prop 5.3(ii) (p. 28) and B.2(ii) (p. 68) do not establish directed reachability. Under Theorem 5.6's own condition (5.2), the mechanism decides UNDIRECTED reachability (L-complete), not directed NL-complete reachability. Reasons: (1) G(U)v in (3.13) is linear in velocity and vanishes at rest. With Γ ≻ 0 and (3.14), trajectories settle (LaSalle) to equilibria of E, and both the equilibria and their stability are independent of κ. E contains only the symmetric strain on undirected edges. (2) (5.2) is a static condition: one neighbour at s_+ forces any unvisited node off [s_-, s_0], whatever the edge orientation. So no equilibrium has an unvisited node next to a settled excited node, and the final excited set is the whole undirected component of s. The proof's threshold, 'above the backward attenuated amplitude and below the forward amplified amplitude', is incompatible with (5.2): blocking backward switching requires violating (5.2), and then Theorem 5.6's propagation guarantee no longer applies. (3) Section 3 supplies only Prop 3.16's group-velocity ratio (3.31), e.g. 17.944 = (√5+2)², in the lossless massless limit. The Theorem 5.6 medium is damped (γ=1.5) and massive (V''(s_-) ≈ 1.95), and a velocity ratio is not an amplitude gain. (4) 'T = O(L_path)' is undefined for negative instances, and no fixed readout deadline separates the two cases. One qualification on the concern's 'lossless reciprocity' point: in the actual lossy medium, chirality does give direction-dependent transients. These produce forward-only propagation on bare chains in a narrow window that violates (5.2), but that window fails at junctions. A directed version needs a genuinely non-reciprocal switching mechanism with its own proof, for example edge-local latches that veto backward switching.

**Evidence.** p. 28 Prop 5.3(ii); p. 68 B.2(ii); p. 29 Thm 5.6 and (5.2); p. 69 proof ('Consider any unvisited open cell i ... adjacent to at least one excited cell ... net acceleration force ... bounded below by F_Δ(s)'), a bound with no orientation and no gyroscopic term; p. 11 (3.11), (3.13), (3.14); p. 17 Prop 3.16 (3.31) and '17.944× unidirectional waveguiding asymmetry' (γ = M_eff = σ_s = 0), proof p. 60. p. 21 concedes that unconstrained undirected covering waves 'bounce backward', which is why Protocol 1B uses algorithmic latches. The verification ledger (Table 12, p. 47) has no directed test; the Thm 5.6 row lists only undirected mazes (1,056/1,056; 5/5). The paper does not discuss reciprocity, amplification under dL/dt ≤ 0, or the rejection time.

**Computation.** Scripts are in scripts/V6_complexity/. e20_margin.py reproduces Thm 5.6's constants: s_-=−0.7042, s_0=−0.4404, s_+=1.1446, (5.2) margin +2.3815 (the paper's value). e20_chiral_sim.py integrates m s̈ = c²Σw(s_j−s_i) − λ(s²−1)s + h − γṡ + Σκ_ij ṡ_j with κ_vu = −κ_uv = κ for u→v (DOP853, rtol 1e-10). On s→a←t, t is not directed-reachable yet flips for every κ in 0…50; chirality only delays its crossing from 1.02 to 17.9 time units, and κ=50 settles at s_+=1.144617 by T=2000. e20_timing.py: at κ=2 the negative target fires at t=1.68, before positive chains of length 8 (2.55) and 16 (5.40); at κ=10 it fires at 4.16 vs 4.61 for a length-40 chain. e20_grid2.py: on four random directed 10×10 mazes the excited set equals the undirected component (100 nodes), never the directed-reachable set (13–24 nodes), for κ=0, 2, 10. e20_window.py, e20_junction.py and e20_search_fast.py scanned 2160 (h, c², κ) points with Δ_max=4 margins from −1.6 to +0.4 and κ from 0.5 to 12. None passed all five directed tests (forward chain, reversed chain, fan-out of degree 3, fan-in of degree 3, fan-out of degree 4). 1578 points propagated backward, 572 did not propagate even forward, and 10 were forward-only on chains (e.g. h=0.4, c²≈0.95–1.15, κ=1–2) but pinned at the degree-3 fan-out. The degree-4 and fan-in cases also pinned in the separate junction runs. e20_dispersion.py: in the damped chain the two real travelling waves decay at different rates (k=0.3, κ=2: 1.056 vs 0.444), so lossy non-reciprocal transients do exist.

### E21 — CONFIRMED (importance: low)

**Corrected statement.** The holonomy criterion in Thm 5.7(ii) (p. 30; proved as (i) on p. 69) is correct: SAT iff every cycle has H_C = +I_2. The label '⊕L-complete' is wrong. Each clause x_i⊕x_j = c_ij is an equality or a disequality, so satisfiability is balance of a signed graph. That is the same as (i,0) and (i,1) being disconnected for every i in the undirected double cover with edges (i,b)—(j, b⊕c_ij), so the problem is in L by Reingold. It is L-complete under AC^0 reductions in the Allender–Bauland–Immerman–Schnoor–Vollmer classification. 2-variable XOR relations are bijunctive and cannot express x⊕y⊕z⊕w, which ⊕L-hardness requires. ⊕L-completeness belongs to general GF(2) systems of width ≥ 3. Since L ⊆ ⊕L, an ⊕L-completeness result for 2-XOR under logspace or AC^0 reductions would imply ⊕L = L, which is open. The label should be 'L-complete' (or 'in L').

**Evidence.** p. 30 Thm 5.7(ii): 'Exact 2-XOR (⊕L-Complete) Holonomy Certificate: Mapping each clause x_i ⊕ x_j = c_ij to U_ij^task = (−1)^{c_ij} I_2 ∈ SO(2)...'. p. 69 proof: shows only the holonomy equivalence and gives no membership or hardness argument for ⊕L. ABISV (JCSS 2009 / ECCC TR04-100) criterion for ⊕L-completeness: Inv(L3) ⊆ ⟨Γ⟩ ⊆ Inv(L2), with Inv(L3) = ⟨x⊕y⊕z⊕w⟩ (https://eccc.weizmann.ac.il/report/2004/100/download ; https://www.cs.rhul.ac.uk/home/dave/MathsCSP/WebSite/slides/talks/vollmer/Vollmer-Refining_Schaefers_Theorem.pdf).

**Computation.** scripts/V6_complexity/e21_2xor.py: 3000 random 2-XOR instances (≤9 variables, ≤14 clauses, 942 SAT). Brute force, the double-cover undirected-connectivity test and the paper's holonomy criterion agreed on 3000/3000.

### E24 — CONFIRMED (importance: medium)

**Corrected statement.** In Thm 5.10 / Table 7 (p. 31; B.4 p. 70), the latencies for the modular (p≈3/4) and expander (p=1) rows are only bisection lower bounds T ≥ B_vec/Cut_vec. The work entries are nevertheless written Θ, and the theorem claims 'exact asymptotic latency and total work'. Only the 3D expander row has an achievability argument (Valiant routing). There T_3D = Θ(N^{1/3}) and work = Θ(N^{4/3} d_0 d_h), so its win over attention for N ≫ d_h^{3/2} is sound. In the cortical row, 'wins by Ω(N^{11/12}/d_h)' divides Θ(N² d_0) by a LOWER bound on 4D-CTF work, so it is really an upper bound, O(N^{11/12}/d_h). What can be guaranteed comes from the generic O(N^{1/3}) bound for routing a bounded-degree relation on an N^{1/3}-sided mesh: work O(N^{4/3} d_0 d_h) and gain Ω(N^{2/3}/d_h). A gain up to N^{11/12}/d_h would need a placement achieving T = O(N^{1/12}), which is not given. The MH-FatRG columns give no upper bounds for p = 3/4 and p = 1, and the planar row's O(k log N) is asserted without proof. The planar/treewidth-k 3D entry, T = O(k log N) with work O(N d_0 d_h k log N), contradicts the proof's own '(plus ... O(N^{1/3}) [dilation] on a 3D cube)'. Trees have treewidth 1, and a complete binary tree needs dilation ≥ (N^{1/3}−1)/(2 log₂N) in any 3D mesh, so T_3D = Ω(N^{1/3}/log N) there. This contradiction is asymptotic and only bites for N ≳ 2^30. That row's 'wins by Ω(N/(k d_h log N))' has the right direction but rests on the unsupported 3D bound, so the concern's 'wrong direction' charge applies only to the cortical row.

**Evidence.** p. 31 Thm 5.10 ('the exact asymptotic latency and total work ... follow Table 7') and Table 7: planar O(k log N)/O(N d_0 d_h k log N) in both columns; modular Ω(N^{1/4}/log N)/Θ(N^{5/4}d_0d_h/log N) and Ω(N^{1/12})/Θ(N^{13/12}d_0d_h), 'wins by Ω(N^{11/12}/d_h)'; expander Ω(√N/log N)/Θ(N^{3/2}d_0d_h/log N) and Ω(N^{1/3})/Θ(N^{4/3}d_0d_h). p. 70 B.4: 'T_route = Ω(B_vec(N)/Cut^vec) (plus diameter dilation O(log N) on MH-FatRG or O(N^{1/3}) on a 3D cube)', and 'T_3D = Ω(N^{1/3}) (achievable by Valiant randomized routing on a 3D mesh)' is the only achievability claim. Cut_vec values come from Thm 5.9(iii).

**Computation.** scripts/V6_complexity/e24_table7.py (sympy) reproduces every Table 7 exponent as a lower bound. The attention/4D-CTF ratio is ≤ N^{11/12}/d_h for p=3/4, and ≥ N^{2/3}/d_h with generic O(N^{1/3}) routing. N^{4/3}d_0d_h ≪ N²d_0 ⇔ N ≫ d_h^{3/2} checks out. L1-ball counting in Z³ gives binary-tree dilation lower bounds versus k·log₂N (k=1): N=2^20−1: 5 vs 20; 2^30−1: 33 vs 30; 2^40−1: 241 vs 40; 2^60−1: 16,148 vs 60.

### E25 — CONFIRMED (importance: medium)

**Corrected statement.** Def 5.1 (p. 27) fixes K, the fiber dimensions, L = K+E, 'b-bit scalar arithmetic per continuous coordinate', O(1)-bit latches ξ_e and 'T discrete micro-steps'. It gives no update map: no integrator, step size, number format (fixed or floating) or rounding rule. So no deterministic transition function on the S_bits configuration is defined. Upper bounds that need only finiteness and determinism still hold, e.g. fixed S_bits ⇒ REG (p. 27). The constructive claims do not: Thm 5.2's b = O(1), Prop 5.3 and Thm 5.6 are argued for continuous-time ODEs or with ad hoc roundoff models such as B.1(c)'s per-step C_k·2^{-b}. The number format matters. The Volume-Matched masses m_i = 4^{z_i}τ_0² (×e^{2α_τ z_i} for slow heads, p. 10) span a range of at least Θ(N), which b = O(1)-bit fixed point cannot hold. The paper does define a Strang/Cayley splitting integrator, in Thm 6.8(4) (p. 40), but only for learning; Def 5.1 does not adopt it or fix h. The latches are declared O(1)-bit registers yet act as programmable controllers in the proofs. Thm 5.2(iii) normalizes a sample and applies an O(d_m²) Rodrigues product. B.2(i) runs an arbitrary δ_CA. Thm 5.6(ii) takes an argmax over neighbours. Algorithm 1 (p. 21) allocates slots, keeps frontiers and a global overflow flag, and follows pointers. Def 5.1 imposes no uniformity. Prop 5.3's |θ| = O(1) translation-equivariant templates make the local rule uniform. But T(n), the instance encoding (graph embedding, E_cell, U^task) and the readout are unconstrained, and an arbitrary T(n) alone can act as non-uniform advice. Output is three-valued: a verified answer or abstention via the R's, and Algorithm 1 returns SAT/UNSAT/ABSTAIN/OVERFLOW. No acceptance criterion is defined, yet Table 5 rows A/B1/B2 say 'solves/decides/simulates' while B3 says 'sound SAT, honest UNKNOWN'. Each row states its semantics, but the class memberships are not formally defined.

**Evidence.** p. 27 Def 5.1 (full text read); p. 10 (3.5) masses; p. 28 Thm 5.2(iii) latch behaviour; p. 68 B.2(i); p. 29 Thm 5.6(ii); p. 21 Algorithm 1; p. 67 B.1(c) roundoff model; p. 40 Thm 6.8(4) integrator, which Def 5.1 does not reference; p. 27 Table 5 rows A–B3; p. 11 'select among {COMMIT/SAT, CONTINUE, ABSTAIN/UNKNOWN}'.

**Computation.** none

#### Additional findings of this verifier

- The paper is right in places. The formal PSPACE statement (Prop 4.4(iii) p. 22, Thm 5.4(iv) p. 28, App. B.2 p. 68) correctly embeds Jerrum's problem with a binary bound; only the headline wording overreaches. Thm 5.7(ii)'s holonomy criterion for 2-XOR is correct (3000/3000 against brute force); only its complexity label is wrong. Thm 5.6's constants reproduce exactly: s_-=−0.7042, s_0=−0.4404, s_+=1.1446, (5.2) margin +2.3815. Table 7's 3D expander row (Valiant routing, win for N ≫ d_h^{3/2}), which is also the claim restated in §7.2 item 5 (p. 48), is sound.
- Table 6 row 4 (p. 29) justifies hardness by 'exponential covering space k!|V| forbids poly-head worst-case solution'. A large group order is not a hardness argument: Schreier–Sims decides membership in subgroups of S_k in polynomial time (sympy handled a subgroup of S_80 with a 119-digit order). The K_m·T_passes pigeonhole bound only limits the paper's own head mechanism.
- The 'four-regime dichotomy' (Table 6; abstract) compares different problem variants: unrestricted walks (NL, fixed G), simple paths (NP), and binary-bounded walks (PSPACE, scaling G). For unrestricted walks with scaling S_k the problem is NP-complete. It is in P on strongly connected graphs, where the walk labels s→t form a single coset H_s·q (verified 274/274). It is NP-hard on DAGs via subset-sum encoded in powers of a product of prime-length cycles (verified 300/300). Scripts: scripts/V6_complexity/a04_group_reach.py and scripts/V6_complexity/a04_np_hard_dag.py.
- Table 6 row 4 lists 'S_5^m' under 'PSPACE / NP-complete', but Jerrum's PSPACE-hardness is for general permutation groups. It does not obviously carry over to subgroups of S_5^m, whose composition factors are limited to Z_2, Z_3, Z_5 and A_5. App. B.2 invokes S_5^m only for NP-completeness on DAGs, so a PSPACE claim for S_5^m is unsupported by the cited reduction.
- On E20: on four random directed 10×10 mazes at the paper's own Thm 5.6 parameters, the final excited set equalled the undirected component (100/100 nodes), never the directed-reachable set (13–24 nodes), for κ = 0, 2, 10 (scripts/V6_complexity/e20_grid2.py). Outside (5.2), a narrow chain-only directional window exists (h=0.4, c²≈0.95–1.15, κ=1–2) where the wave pins at κ=0. It fails at every degree-3/4 junction, and a 2160-point scan found no setting passing all five directed tests (scripts/V6_complexity/e20_search_fast.py). So a directional regime is not excluded in principle, but none is shown, and the natural ones fail.
- On E20: Prop 3.16's '17.944× unidirectional waveguiding asymmetry' (p. 17) is a group-velocity ratio, (√5+2)², in the lossless massless limit. Prop 5.3(ii) cites it as an amplitude effect ('forward amplified amplitude'). In the damped linear chain the two real travelling waves do decay at different rates (k=0.3, κ=2: 1.056 vs 0.444), so lossy non-reciprocal transients are physically possible. The paper never analyses them for the nonlinear bistable medium.
- On E24: the binary-tree contradiction is asymptotic. The ball-counting dilation bound first exceeds k·log₂N near N = 2^30 (33 vs 30), so at practical sizes (N ≈ 10^6: ≥5 vs 20) the planar row is not contradicted numerically.
- On E25: Def 5.1's 'b-bit arithmetic' with b = O(1) conflicts with the Volume-Matched inertia m_i = 4^{z_i}τ_0² (and e^{2α_τ z_i}) on p. 10. These span a dynamic range of at least Θ(N) = 4^{Z−1}, so either fixed point needs Θ(log N) bits or floating point needs a Θ(log log N)-bit exponent. In both cases S_bits is not Θ(b·…) with b = O(1).
- Location note for A04: the concern's '§7.2 wall 2' is the list item numbered 3 on p. 48 ('Multi-Path Gauge Routing Complexity and Pigeonhole Walls'). The numbering is offset because the first list item renders empty, an artifact repeated throughout the PDF (also Thm 5.4, 5.7, 5.9 and Table 7's proof bullets).


---

## V7 — Language, binding, CLS, E5

### F26 — CONFIRMED (importance: high)

**Corrected statement.** Theorem 5.18 (p. 34) has no proof anywhere. Appendix B covers only Thms 5.2-5.15 (TOC p. 3; B.1-B.5, pp. 67-73), even though p. 27 and p. 66 promise complete proofs of every theorem in Section 5. It is not cited anywhere else either: it does not appear in Table 12 or in the §7.2 hard walls. The 'provable structural bottlenecks' in Table 8 (pp. 34-35) are one-line assertions.

- **Transformer row:** it rests on unproven class separations (TC0 != NC1, and for maze reachability also TC0 != L/NL). The paper does say 'assuming TC0 ⊊ NC1' on p. 27, but Table 8 prints 'TC0 ⊊ NC1' as a fact while calling the bottleneck provable.
- **TRM / AKOrN / CTM / EBT-OIM rows:** these list missing features or heuristics, not lower bounds.
- **DeltaProduct/Titans row, state bound:** '0D fixed state hits Ω(L²) cut lower bound' is a correct but trivial state-size argument. It applies only because 4D-CTF gets Θ(L²) lattice state (Table 5, regime B1) while just |θ| is matched.
- **DeltaProduct/Titans row, precision:** 'Needs b = Ω(log N)' rests only on a heuristic noise-accumulation model (Thm 5.2(c), p. 28; B.1, pp. 67-68), not on a lower bound.
  - An integer-key transposition (I - kkᵀ with k = e_i - e_j) multiplies exactly at any precision.
  - Even the standard normalised-key reflection (β = 2) rounds to an exact permutation in FP16.
  - In FP32 that reflection drifts only about 2.4e-8 per step, roughly 5e-5 at E5's N = 2,048.
- **No experiment:** no E5 run of 4D-CTF or of any baseline is reported. Table 13's Gate 1 (p. 49) lists 'E5 NAG-Maze outperforming Transformer++, DeltaProduct, TRM, AKOrN, CTM, EBT' as future work, matched on FLOPs, whereas the theorem matches parameters.

**Evidence.** Read p. 34 (statement and Table 8), p. 35 (end of Table 8, then §6 starts with no proof), TOC pp. 2-3 (B.1-B.5 only), p. 66 (Appendix B preamble), p. 27 ('complete proofs of all theorems and propositions appear in Appendix B' and 'assuming TC0 ⊊ NC1'), Table 5 (p. 27), Table 1 (p. 8), Thm 5.2(c) (p. 28), B.1 (pp. 67-68), Table 12 (p. 47) and Table 13 (p. 49). Grep of all 82 page texts: '5.18' and 'Six-Way' occur only on pp. 2 and 34. The strings '2,048' and 'N_stream' never occur with a 4D-CTF maze run (p. 28 is a 7-node S5 chain; p. 46 is a gate criterion). Section 6 never mentions mazes (pp. 35-46), so no 4D-CTF training on mazes is reported.

**Computation.** Script f26_deltaprod.py: products of 10^6 random S5 transpositions.
- FP32, L2-normalised key with β = 2: the 2x2 block is [[5.96e-8, 0.99999994], [0.99999994, 5.96e-8]]. Max deviation from the exact permutation is 2.5e-5 at N=1e3, 2.4e-4 at 1e4, 2.4e-3 at 1e5 and 2.4e-2 at 1e6, i.e. linear drift of about 2.4e-8 per step. Argmax decoding is still correct at 1e6.
- FP16, same normalised reflection: it rounds to exactly [[0,1],[1,0]], with zero error at 1e6 steps.
- Integer key (β = 1, k = e_i - e_j): zero error at 1e6 steps in FP32 and FP16.

### F28 — PARTIALLY CONFIRMED (importance: medium)

**Corrected statement.** The two computations in Thm 5.15 are correct and standard:
- Hess V(0) = -λI + A ≺ 0 and ΔE_blur = (λ - λ_min)²/(4λ) at r* = √(1 - λ_min/λ) are a routine Mexican-hat calculation.
- Gibbs invariance under a skew gyroscopic G is the classical magnetic-force (Bohr-van Leeuwen-type) result.

The headline 'sharp calibrated mode sampling upon rapid quench' (p. 34) does not follow from these hypotheses:
- **p_data is unused.** p_data, π_m, u_m and σ appear only in the preamble; neither the energy nor the proof (pp. 72-73) uses them.
- **The vacuum ignores the modes.** V's minimiser set is the radius-r* sphere inside the λ_min-eigenspace of A. That is the whole sphere for isotropic A (as for interior mem), or ±r* u_min when λ_min is simple. It never singles out the modes u_m.
- **Quench details (correcting the concern):** slowly taking T → 0 concentrates the Gibbs measure on global minima. A rapid quench instead preserves the Gibbs basin masses at the pre-quench temperature, as the paper's own Thm 6.10(4), p. 42, states (π_k ∝ Z_k e^{-E_k/T}).
- **Weights:** either way the weights equal π_m only if E has been built or trained to encode p_data, which Thm 5.15 does not do. With E_pot alone, quenched directions are uniform (A ∝ I) or split 50/50 between ±u_min.
- **Mean at zero:** calling φ = 0 'the off-manifold mean' assumes Σ π_m u_m = 0, i.e. balanced modes.
- **Saddle vs maximum (parameter-dependent):** 'strict unstable maximum' is true for the single-site V. In the coupled field the Hessian at φ ≡ 0 is -λI + A + c²(-Δ_U). That is a saddle only when c²·λ_max(-Δ_U) > λ - λ_max(A); the paper's own A.11 (p. 61) calls it 'saddle/hilltop'. Either way the origin is unstable, so the radial anti-blur property survives.

**Evidence.** Read Thm 5.15 (pp. 33-34), its proof in B.5 (pp. 72-73), Remark 5.16 (p. 34), A.11 (p. 61), and Thm 6.10 with Table 10 (pp. 41-42). The proof only differentiates V(φ) and computes ∇_v·(M⁻¹Gvπ) = 0; no term involving p_data appears. The abstract (p. 1) claims only 'prevents off-manifold multimodal averaging blur'. 'Calibrated' sampling appears in the theorem statement and in Remark 5.16's '0.65-0.85% TV calibration error', whose test potential is not specified.

**Computation.** Script f28_check.py.
- sympy gives ΔE_blur = (λ - λ_min)²/(4λ), exactly as printed.
- The Fokker-Planck adjoint applied to exp(-H/T) simplifies to 0 for an arbitrary 2D potential with diagonal M, diagonal Γ and skew G, confirming part (ii).
- Coupled Hessian at φ = 0 on a 15x15 grid (λ = 4, A = 0, U = I, w = 1): eigenvalue range [-4, 19.74] for c² = 3 (saddle); [-4, 3.91] for c² = 1 (saddle); [-4, -0.84] for c² = 0.4 (maximum); [-4, -3.21] for c² = 0.1 (maximum).

### F30 — CONFIRMED (importance: medium)

**Corrected statement.** The proof of Thm 5.12(iii) (B.5 item '(ii)', p. 71) is an abstract pushdown/shift-register algorithm. It keeps a stack invariant and performs v_ℓ ← v_{ℓ-1}, v_0 ← j and the refill steps by fiat. It never derives from the field equations (3.11)-(3.13), or from the chiral gates κ, how one B+ symbol is copied exactly into the neighbouring cell. The κ gates are zero-work velocity couplings (Thm 3.4), and the only constructed write mechanism (Thm 5.2) is a sig-driven Rodrigues write from an input port.

The unbounded-depth claim rests on an idealised 'external LIFO spill port on Ω_hipp' that the formal model F_CH (eqs. 5.5-5.6, p. 33) does not provide:
- the bank M_hipp is fixed during RELAX (p. 32; hypothesis of Thm 5.14);
- it couples only to the comp Query/Value subspaces, while the stack symbols live in mem;
- it has finitely many entries M_ep;
- retrieval is softmax content-addressing with no stack pointer or LIFO order;
- at fixed d_q and precision b, only 2^O(b·d_q) keys are distinguishable, so an unbounded LIFO cannot be addressed by content (the same packing argument as Thm 5.12(ii)).

Table 13, Gate 2 (p. 49) lists 'Dyck spill via F_CH' as a future verification target. The bounded-depth Dyck-(k, D_cort) part is a finite-automaton claim and is unproblematic in principle, but its realisation in the field is equally only asserted.

**Evidence.** Read Thm 5.12 (p. 32), its proof (p. 71), the definitions of Ω_hipp and F_CH (pp. 32-33), Thm 5.14 including (iv) mem lock immunity (p. 33), Thm 5.2 and Prop 5.3 (pp. 27-28), B.1 and B.2 (pp. 67-68), and Table 13 (p. 49). Grep for 'shift', 'ribbon', 'LIFO', 'PUSH' and 'stack' finds no derivation beyond pp. 32 and 71. Prop 5.3's cellular-automaton embedding (p. 68) is likewise only asserted.

**Computation.** none (textual and structural check)

### F31 — CONFIRMED (importance: medium)

**Corrected statement.** **Zero crosstalk by construction.** In GFRB (B.5, p. 71), entities sit on orthogonal basis axes of SO(M+1) and swaps are Rodrigues transpositions, which are permutation matrices. Zero crosstalk is therefore a direct consequence of using orthogonal localist codes with no superposition.

**Storage ignored.** The comparison with single-vector HRR does not match storage:
- GFRB needs (M+1)² = 121 entries for M = 10.
- HRR needs d = O(M log(M/δ)).
- At comparable storage (HRR d = 128), the reported HRR error is only 4.6%.

**Outside the locked head dimensions.** The SO(M+1) construction used in the proof needs SO(11), outside the locked head dimensions d_m ∈ {4, 6, 8} (Def. 3.3, p. 10). It also cannot be rebuilt from SO(d_m)^K_m blocks: every irreducible representation of S_10 other than trivial and sign has dimension ≥ 9. Any homomorphism S_10 → SO(8)^K therefore kills A_10 and cannot faithfully track swaps among 10 entities. Prop 5.13 does mention an alternative ('or spatial slots on Ω_ent'), but its mechanism is never specified or analysed.

**Undefined test.** The '10-entity transitive relational QA' task, the HRR swap protocol and the '±8° jitter' model are defined nowhere.

**Static, not swap-driven, errors.** The reported HRR errors (59.7% at d = 16, 4.6% at d = 128) are reproduced by a one-shot static superposition model. Protocols in which 250 swaps accumulate error give clearly higher figures. The 'swap catastrophe' is therefore a static capacity effect of d = 16 versus M = 10, not something driven by the swaps.

**Evidence.** Read Prop 5.13 and its verification paragraph (p. 32), the proof (p. 71), Def. 3.3 (p. 10) and Table 12 (p. 47). Grep for 'relational QA', 'transitive' and 'swap' finds only pp. 1, 32, 47 and 49, with no task definition anywhere.

**Computation.** Scripts f31_hrr.py, f31_swaps.py and f31_irreps.py.

**Static HRR** (M = 10 random unit role and filler vectors, circular-convolution binding, circular-correlation unbinding, nearest-filler cleanup, 4,000 trials), per-query error:
- 60.3% at d = 16 (unnormalised vectors: 61.9%);
- 4.5% at d = 128 (unnormalised: 5.6%).
- The paper reports 59.7% and 4.6%.

**After 250 swaps, by protocol** (1,000 trials each):

| Protocol | d = 16 | d = 128 |
|---|---|---|
| static | 60.6% | 4.3% |
| exact tracking with ±8° jitter | 60.9% | 4.6% |
| clean-subtract (residuals accumulate) | 65.0% | 9.4% |
| decode-and-rebind | 89.7% | 89.6% (≈ chance) |

**S_10 irreducible representations** (hook-length formula): dimensions 1, 1, 9, 9, 35, ...

### F32 — CONFIRMED (importance: medium)

**Corrected statement.** The E5 definition (p. 34) is one sentence. It gives the grid sizes, walls, one-way portals, S_k gate labels updated by a causal stream of 32-2,048 tokens, and two query types. It does not specify:
- generators for mazes, portals or gates;
- the token format, or how a token updates σ_e;
- the query distribution or the SAT/UNSAT mix;
- the value of k;
- any evaluation metric (Table 8 uses only Yes/No/Partial/Fails);
- whether 'valid directed path' means a walk (NL-complete, Thm 5.4(ii)) or a simple path (NP-complete, Thm 5.4(iii)). The 4D-CTF row lists 'simple-path' as an 'honest wall', which implies walks, but this is never stated.

Correction: the product order is not entirely missing. It is implicitly fixed by Thm 5.4's covering graph ((u,g),(v,g·σ_uv)) (B.2, p. 68), though E5 does not restate it.

E1-E4 appear only as the label 'Gate 1 (Paper 0: E1-E5)' (p. 49) and are never defined; they may implicitly be Gate 1's other four deliverables, but nothing says so.

No integrated 45x45, 2,048-token E5 run of 4D-CTF is reported:
- Table 3 (p. 22) uses hand-built 15x15 instances with S5 and K_m = 6;
- Thm 5.6 (p. 30) uses plain 45x45 mazes with hand-set λ = 4, h = 1.42, c² = 3;
- Thm 5.2 uses a 7-node chain with 2,048 tokens.

No training on mazes appears anywhere (Section 6 trains only S5 WRITE), so 'trained on L = 15, N_stream = 32' (Thm 5.18) is not demonstrated.

**Evidence.** Read p. 34 (§5.4), Thm 5.4 and Prop 4.4 (pp. 22, 28), B.2 (p. 68), Table 3 (p. 22), Thm 5.6 verification (p. 30), Tables 12-13 (pp. 47, 49) and Section 6. Grep: 'E1'-'E4' occur only in p. 49's 'E1–E5'; 'maze' occurs only on pp. 1, 2, 6, 22, 29, 30, 34, 47 and 49, never in §6.

**Computation.** none (textual check)

### E23 — CONFIRMED (importance: medium)

**Corrected statement.** **Propagation proof (B.3, p. 69).** The proof bounds the net force F_Δ(s), with all unvisited neighbours frozen at s_-, only for s ∈ [s_-, s_0]. Condition (5.2) makes that bound positive, and the paper's margin of +2.3815 is reproduced exactly. For s > s_0, however, the proof keeps only the on-site force and claims it 'drives s_i monotonically into s_+'. In the proof's own frozen-neighbour model this is false, because the unvisited neighbours pull s_i back down:

| Degree Δ | F_Δ(0) | Frozen equilibrium |
|---|---|---|
| 4 | -1.4837 | -0.1824 (never crosses 0, the latch trigger) |
| 3 | +0.63 | 0.124 |
| 2 | +2.74 | 0.696 |

None of these equilibria reaches s_+ = 1.1446. Propagation therefore depends on neighbours moving cooperatively, which the proof does not analyse. Neither lattice (discrete-Nagumo) pinning nor inertia from the second-order dynamics (γ = 1.5) is addressed. 'No stationary root in [s_-, s_0]' does not exclude pinning above s_0.

**Acyclicity proof.** It assumes without proof that:
- a node can cross 0 only when some neighbour has already crossed;
- crossed nodes stay ≥ 0.

Both are needed for the claimed strict t*_{d*(i)} < t*_i, and the first can fail numerically.

**Numerics.** The theorem's conclusions held in every simulation I ran. The defect is in the proof, not (as far as tested) in the claim.

**Evidence.** Read Thm 5.6 and its sketch (p. 29), the verification parameters (p. 30: λ = 4.0, h_bias = 1.42, c² = 3.0, γ = 1.5, margin +2.3815) and the B.3 proof (p. 69). The proof's own wording is 'once s_i crosses s_0, the potential restoring force ... drives s_i monotonically into the global minimum s_+', and 'at least one such j* must exist to push s_i across the barrier'.

**Computation.** Scripts e23_roots.py, e23_sim.py, e23_mazes.py, e23_case.py, e23_cond.py, e23_pin.py and e23_sweep.py.

**Roots and forces:** s_- = -0.70418, s_0 = -0.44044, s_+ = 1.14462. min over [s_-, s_0] of F_4 = 2.38153. F_Δ(0) and the frozen equilibria are as in the table above.

**Full simulations** (FP32, m = 1, γ = 1.5, semi-implicit Euler, start node clamped at s_+):
- Graphs tested: a plus-shaped junction, a 45x45 serpentine, an open 45x45 grid, and 30 random 45x45 perfect and looped mazes.
- All nodes were reached, with 0 re-crossings and 0 pointer cycles.
- Weak couplings that still satisfy (5.2) also propagated: c² = 0.1 at h = 1.42 (minimum allowed c² = 0.093) and c² = 0.45 at h = 1.2.

**Acyclicity premise:** at dt = 0.2, 6 of 30 looped-maze runs had a node cross 0 in the same step as its neighbours with no earlier-crossed neighbour, giving a pointer to a neighbour crossing in the same step (t*_{d*(i)} = t*_i). Example: node 1014 at t = 254, with neighbours at -0.072 and -0.047. The tree remained acyclic in these runs. At dt ≤ 0.1 there were no such events.

#### Additional findings of this verifier

- The p. 66 preamble to Appendix B says it gives 'complete, self-contained proofs for every theorem and proposition stated in Section 5'. That is false for Theorem 5.18, which has no proof at all.
- Internal tension between Thm 5.12(iii) and Thm 5.14(iv) (pp. 32-33, 71-72). Thm 5.14(iv) shows that boundary forces from the hippocampal coupling (E_mc, F_CH) can never move mem out of its basins 'for all finite or adversarial banks'. The Dyck proof's step 'refilling v_{D_cort-1} from Ω_hipp' needs exactly such a write into mem. So within the formal model the refill cannot go through F_CH; it needs a write path the paper never models.
- Thm 5.15's anti-blurring is radial only. For unbalanced modes the MSE output Σπ_m u_m is an interior point that the Higgs flow simply projects outward onto the vacuum sphere, along the mean direction, which still lies between modes. With E_pot alone, Langevin samples on the sphere are uniform. Selecting the angular modes needs extra energy terms that are not part of the theorem.
- Where the paper is right: the barrier and Hessian algebra and the Gibbs invariance in Thm 5.15 check out exactly (sympy). The (5.2) margin of +2.3815 (p. 30) is reproduced (2.38153). In all my FP32 simulations, Thm 5.6's propagation and acyclic-tree claims held, including at weak couplings that satisfy (5.2). The HRR error rates reported for Prop 5.13 (59.7% / 4.6%) are numerically faithful to static HRR crosstalk.
- On DeltaProduct precision (Tables 1 and 8: 'b = Ω(log N)'): with the standard L2-normalised key and β = 2, the reflection is not exact in FP32 and drifts about 2.4e-8 per step, consistent with a ~log N requirement for that particular implementation when nothing corrects the error. But in FP16 it rounds to an exact permutation (zero drift over 10^6 steps), and integer-key reflections are exact at any precision. So the claim depends on the implementation and is not a lower bound; at E5's N = 2,048 it is no practical bottleneck in FP32.
- Formatting artifact: many theorem statements (5.7, 5.9, 5.11, 5.12, 5.14) open with an empty '(i)', so proof labels are shifted by one. For example, B.5's 'Proof of Thm 5.12 (ii)' actually proves the statement's item (iii).


---

## V8 — Learning (gauge nullspace, Gibbs normalizability)

### G34 — PARTIALLY CONFIRMED (importance: low)

**Corrected statement.** Thm 6.2 R1 (p. 36; C.2 p. 74) gives lambda_gauge = mu_U/(2(c_U+1)). This is the per-edge eigenvalue of the anchor Hessian. It is genuinely independent of d_c, but it is not a lower bound on the global spectrum of Hess_x E(x*). C.2 shows that along a gauge direction generated by xi the anchor only adds the graph-Laplacian form (mu_U/(4(c_U+1))) * sum_e ||xi_i - xi_j||^2.

- Stabilizer-type (so(d-1)) gauge directions keep curvature exactly lambda_gauge.
- Broken-generator directions (those that move phi*) are lifted only to a wavelength-dependent value. That value goes to 0 for long wavelengths, so these directions become spin-wave-like soft modes.
- After R1 the only exact zero modes are the (d-1) global rotations. Thms 6.2-6.3 lift them only qualitatively: 'any generic surface boundary drive/anisotropy (J0, A0) on z=0' (C.2).

So lambda_min in Thm 6.3, and with it the window |beta| < lambda_min/L2, is set by the pinned (Dirichlet) gap of the graph, and Thms 6.2-6.3 give no quantitative or size-uniform bound on it. This is the valid core of the concern, together with the misleading R1 wording 'lifts every interior gauge zero mode with ... gauge-valley curvature lambda_gauge'.

The conclusion 'therefore not size-independent' holds only for localized pins:
- chain with one pinned vertex: lambda_min ~ V^-2;
- the paper's own b_rg=2 pyramid with a single pinned z=0 site: lambda_min ~ 1/V;
- the same pyramid with a pin on every z=0 site (the natural reading of 'sensory surface frame'): lambda_min stays O(1), set by the pin strength.

'The paper never bounds the global gap' is too strong:
- Thm 6.13 (p. 44) and C.11 (pp. 80-82) prove lambda_2(M^-1 K) = Theta(1/log^2 L) for the volume-matched pyramid.
- They explicitly state that an O(1)-site clamp caps the pinned ground eigenvalue at O(1/(L^D log L)), and that forcing must span Theta(L^D) surface sites.
- That analysis is in the M-weighted metric, for the flat/pure-gauge operator without the anchor. It is never linked back to lambda_min or the beta-window of Thm 6.3, which uses the unweighted metric (6.2).

**Evidence.** Read pp. 35-38, 41-46, 73-76, 79-82, 9-15, 18-19 (page images).

Thm 6.2 R1 (p. 36): 'lifts every interior gauge zero mode with dimension-independent gauge-valley curvature lambda_gauge = mu_U/(2(c_U+1)) ... Pinning the remaining (d-1) global rotations via the sensory surface frame (J0,A0) on z=0 renders Hess_x E(x*) > 0'.

C.2 (p. 74) derives Hess_U E_anchor(U_base) = mu_U/(2(c_U+1)) Id per edge. For an orbit generator it gives only sum_e mu_U/(4(c_U+1)) ||xi_i - xi_j||^2, 'strictly lifted by any generic surface boundary drive/anisotropy (J0,A0) on z=0'. 'Dimension-independent' refers to d_c ('across d_c in {2,4,6,8,16}'), not to V.

Thm 6.3 (p. 37) takes Hess_x E >= lambda_min I as a hypothesis, and C.3 (p. 75) uses Weyl's inequality with |beta| < lambda_min/L2. Neither gives a value for lambda_min.

The paper does discuss global gaps elsewhere:
- p. 5: 'lifting the Fiedler gap to Theta(1/log^2 L)';
- Thm 6.13 Part 4 (p. 44): 'if an external Dirichlet clamp acts on only O(1) isolated z=0 vertices, the narrow boundary straw still caps the pinned ground eigenvalue at O(1/(L^Dlat log L)); global nudging or sensory forcing must therefore span Theta(L^Dlat) surface sites';
- C.11 Part 3 (p. 82).

I built the exact Hessian at the flat vacuum (Higgs + strain + Wilson YM + log-det anchor). It matches finite differences of the full nonlinear energy to 1e-7. In the metric (6.2) it splits exactly into one radial block, d-1 identical tangential blocks, and so(d-1) blocks whose eigenvalues are >= lambda_gauge. Hence lambda_min does not depend on d.

Minor point: RELAX is defined with J=0 (p. 11), and Thm 6.2 assumes J=0 and A=alpha*I. The pin therefore has to come from the retained (J0,A0) surface frame. Size-uniformity of lambda_min depends on that frame acting on all z=0 sites.

**Computation.** All scripts are in scripts/V8_learning/.

validate_hess.py: finite-difference Hessian of the full nonlinear energy vs the analytic quadratic form agree to max |dH| = 1.0e-7; lambda_g = 0.5714285714.

g34_gap.py, 1D chain, d=3, r0=1, c2w=1, mu_U=2.4, c_U=1.1:
- hard pin on one vertex, V=2,4,8,16,32,64: lambda_min = 0.3277, 0.0965, 0.0229, 0.00545, 0.00133, 3.26e-4 (log-log slope -2.04);
- soft pin kappa=1: 0.255 -> 3.21e-4;
- no pin: exactly 2 = d-1 zero modes.

g34_reader_repro.py: kappa=0.25, r0=0.707 gives 0.113 -> 3.9e-4 (V=2 -> 64). This reproduces the reader's trend; the exact V=2 value depends on the unstated parameters.

g34_extra.py, chain with V=16 and no pin:
- 30 of the 45 lifted gauge-orbit eigenvalues lie below lambda_g; the smallest nonzero is 0.0202;
- Rayleigh quotients of pure-gauge directions: stabilizer type exactly 0.5714 for every wavelength; broken type 0.041, 0.308, 0.457 for k=1, 4, 8.

Pyramid of Def. 3.1 with w(z)=4^z, beta(z)=4^z, anchor lambda_g, tangential block, L=4,8,16,32,64(,128):
- one pinned z=0 vertex: 2.64e-2, 5.90e-3, 1.38e-3, 3.30e-4, 7.99e-5, 1.95e-5 (proportional to 1/V);
- all z=0 vertices pinned, kappa=1: 0.4345, 0.4123, 0.4006, 0.3940, 0.3900, 0.3874 (converges to about 0.385);
- all z=0 vertices pinned, kappa=0.05: about 0.0372-0.0379, constant;
- unit weights behave similarly.

Full Hessians with d=3 and d=4 on the L=4 pyramid give the identical lambda_min 0.4345076780.

### G35 — PARTIALLY CONFIRMED (importance: low)

**Corrected statement.** Sub-point 1 is correct but has limited reach. Thm 6.2 Part 1 is stated for 'a connected V-vertex lattice', but formula (6.5) holds only when the 2-complex formed by the beta>0 plaquettes has b1 = dim H^1(K;R) = 0. In general dim ker Hess_x E(x*) = (6.5) + b1*C(d-1,2). The extra directions are flat deformations with holonomy in the stabilizer SO(d-1) of phi*. C.2 (p. 74) assumes this condition only in a parenthesis: '(on a simply connected lattice, or locally exact 1-cochain ...)'.

Impact is limited:
- The paper's own pyramid K (Def. 3.1) has b1 = 0, so (6.5) holds for the comp sector of the architecture.
- The formula fails on the periodic tori used in Sec. 4.2 and Thm 6.14.
- It also fails on the non-simply-connected K that Thm 3.11 Part 4 invokes for continuous memory. That theorem is in Sec. 3.4, p. 15, not Sec. 3.3 as the concern says.
- Under R1 the extra moduli are pure-Omega directions with curvature exactly lambda_gauge, so they are lifted and Thm 6.3 via R1 is unaffected.
- R2's claim that Hess_[x*] E is strictly positive definite on M/G (C.2, p. 75) does fail when b1 > 0: the holonomy moduli are not gauge directions.

Sub-point 2 is essentially wrong.
- beta_comp > 0 is not hidden. It is part of the locked comp energy E_YM^comp that the statement names (Table 2; eq. 3.20, beta_comp(z) = 4^z beta0), and C.2 states 'beta_comp > 0'.
- The sig/mem scenario is outside the theorem's scope. The R-GEP manifold (6.1) contains only comp links. sig links are static (eta_U^sig = 0), and mem links are pinned by E_disc^mem, whose Hessian is mu_disc*Id (Lemma 3.12).
- The count is also wrong. With beta = 0 the excess over (6.5) is (|E|-V+1)*C(d-1,2), the cycle rank. It is not C(d-1,2) per edge, and a tree has no excess at all.

**Evidence.** Thm 6.2 statement (p. 36): 'Let G = SO(d)^V act on a connected V-vertex lattice ... flat stationary point ... under isotropic potential E_pot^iso + E_s + E_YM^comp with zero gauge anchor'.

C.2 (p. 74):
- 'Flatness means every holonomy loop equals I_d';
- step (b): 'sum Omega_e = 0 around every plaquette (on a simply connected lattice, or locally exact 1-cochain Omega_ij = xi_i - xi_j)';
- 'At the flat Higgs vacuum (lambda r0^2 > 0, c^2 w_ij > 0, beta_comp > 0)'.

C.2 R2 (p. 75): 'Hess_[x*] E is strictly positive definite' on M/G.

Thm 3.11 Part 4 (p. 15): 'On a complex K with non-trivial fundamental group pi1(K) ... flat connections ... parameterize the character variety ... continuous memory lives in flat non-trivial holonomy'.

Tori appear on p. 22, p. 45 (Thm 6.14 'periodic L x L lattice') and p. 64 ('two non-contractible torus cycles').

Parameter locks: Table 2 (p. 11) gives beta^comp > 0, and eq. 3.20 (p. 14) gives beta_comp(z) = 4^z beta0. Eq. 6.1 (p. 35) lists only SO(d_c) comp links in the state space.

**Computation.** g35_kernel.py computes the nullity of Hess at mu_U=0, with the Hessian validated against finite differences. Results as 'nullity vs (6.5)':

- chain V=6: d=3 17 vs 17; d=4 33 vs 33.
- filled triangle: 8 vs 8 (d=3, reproduces the paper's FP64 check); 15 vs 15 (d=4).
- unfilled 4-ring (b1=1): d=3 12 vs 11; d=4 24 vs 21 (excess 3 = C(3,2)).
- filled 4-ring: d=3 11 vs 11; d=4 21 vs 21.
- periodic 3x3 torus (b1=2): d=3 28 vs 26; d=4 57 vs 51 (excess 6 = 2*C(3,2)).
- open 3x3 grid, filled: d=3 26 vs 26; d=4 51 vs 51.
- open 3x3 grid with beta=0, d=4: 63 vs 51. The excess is 12 = (|E|-V+1)*3, not |E|*3 = 36.
- Def. 3.1 pyramid, L=4: d=3 62 vs 62; d=4 123 vs 123.

b1 of the pyramid is 0 for L = 2, 3, 4, 5, 6, 8, 12, 16 and for 5x3, 7x4 and 6x9 bases.

### H37 — CONFIRMED (importance: medium)

**Corrected statement.** Thm 6.10 (pp. 41-42) and C.9 (p. 79) define p_theta(phi, v, q, U) = Z(theta)^-1 * exp(-H/T) 'with respect to Lebesgue measure on (phi, v, q) times Haar'. The gate logits q in R^|E| enter E only through wbar = sigma(q) (eq. 3.4), in two places: the strain E_s, with w in (w_min, w_max), and the Bernoulli-KL E_gate (3.10).

The KL term is bounded: KL(sigma(q) || sigma(q0)) tends to ln(1/p0) or ln(1/(1-p0)). Its gradient mu_w * wbar(1-wbar) * (q - q0) (Prop. 3.20(3)) decays exponentially. So for fixed (phi, U), e^{-E/T} tends to positive constants as q_e -> +-infinity, and Z(theta) = infinity.

Consequences:
- Part 1 (the Fokker-Planck identity) is algebraically correct, but only as a statement about an invariant sigma-finite measure.
- The q-Langevin (6.21) has asymptotically zero drift, so there is no stationary probability law and samples drift to saturated gates.
- The score-covariance identity (6.22) in C.9 Part 2 requires a normalized p_theta and differentiation under the integral, so it is unjustified as stated. So is the reading of the Regime-B weights pi_k as the low-T Gibbs basin probabilities.

The result is easily repaired: freeze q during sampling (eta_q = 0, gates treated as parameters), add a confining prior on q, or compactify the gate variable with a proper reference measure. The Table 10 benchmark uses a gate-free two-well SO(4) system, so it neither tests nor is invalidated by this flaw.

The secondary remarks are fair caveats rather than errors in the paper:
- Regime A removes the 1/|beta| split divergence, but it still needs equilibrium samples. The paper's own Thm 6.9 assumes T_mix ~ exp(Delta E_b/T), and autocorrelation lowers the effective sample size. The paper never claims to remove this cost; Remark 6.11 and Gate B (p. 48) partly acknowledge variance limits.
- The '1/T^2 prefactor' is not an independent penalty. Within a basin, Cov(L, grad_theta E) = O(T) and its sampling variance is O(T^2), so Var(g_hat) = O(1/N). Across basins the true gradient itself scales as 1/T, so the relative error does not depend on T.

**Evidence.** Thm 6.10 (pp. 41-42): 'Consider the underdamped gyroscopic Riemannian Langevin SDE on TM_phi x M_{q,U} ... dq = -eta_q grad_q E dt + sqrt(2 T eta_q) dW_q'. Item 2 calls exp(-H/T) 'an exact stationary solution', '(with respect to Lebesgue x Haar measure)'.

C.9 (p. 79):
- Part 1 is stated w.r.t. 'Lebesgue measure on (phi, v, q) times bi-invariant Haar'.
- Part 2: p_theta(x) = Z(theta)^-1 e^{-E/T} 'the marginal equilibrium density on M', with Z(theta) = integral over M of e^{-E/T} dmu. Here M = R^{V d} x R^|E| x prod SO per (6.1).

q enters E only via eq. 3.4, w = w_min + Delta_w * sigma(q). The energy decomposition (3.6) and the definitions (3.10) and Prop. 3.20(3) (p. 19, gradient wbar(1-wbar)[c^2 Delta_w/2 ||.||^2 + mu_w (q - q_base)]) show no other q-dependence and no confining term.

The other variables are confined: phi by the quartic Higgs potential, or by the r_P term in the lambda^(1) = 0 wavelet slot (eq. 3.16); U lives on a compact group; v is Gaussian. So q is the only non-normalizable direction.

I re-derived the Part 1 algebra: tr(M^-1 G) = 0, v^T G^T v = 0, and the OU term cancels for symmetric Gamma. It is correct for the unnormalized density.

Thm 6.9 (p. 41) assumes T_mix proportional to exp(Delta E_b/T). Table 10 (p. 42) uses a gate-free SO(4) system.

**Computation.** h37_q_normalizability.py, one edge with c2=1, w_min=0.1, Delta_w=1, strain S=0.5, mu_w=2, q0=0.3, T=0.7.

Energy and gradient:
- E(q) at q = -40, -20, -5, 0, 5, 20, 40: 1.7337, 1.7337, 1.6510, 0.1724, 1.3057, 1.3837, 1.3837;
- analytic limits E(+inf) = 1.38371 and E(-inf) = 1.73371;
- the gradient formula of Prop. 3.20(3) matches finite differences to 1e-8.

Truncated partition function: Z_R = integral over [-R, R] of e^{-E/T} dq is 4.49, 24.5, 224.8, 2225.4 for R = 10, 100, 1e3, 1e4. Z_R/(2R) tends to 0.1113, so Z grows linearly in R and diverges.

Overdamped Langevin, 400 chains, eta=1, dt=0.01:
- mean q^2 = 67.8, 428, 1069, 2374 at t = 100, 500, 1000, 2000 (diffusive growth);
- the fraction of chains with |q| > 10 grows to 0.73.

#### Additional findings of this verifier

- Places where the paper holds up: I reproduced Thm 6.2's per-edge anchor curvature lambda_gauge = 0.5714285714 and the V=3 SO(3) triangle nullity of 8 exactly. A finite-difference Hessian of the full nonlinear comp energy (Higgs + strain + Wilson + log-det anchor) matches the quadratic form used in C.2 to 1e-7 (validate_hess.py).
- The 'dimension-independent' claim holds even for the global spectrum. In the metric (6.2) the Hessian at a flat vacuum splits exactly into d-1 identical tangential blocks, one radial block and so(d-1) blocks with eigenvalues >= lambda_gauge. The L=4 pyramid gives the identical lambda_min = 0.4345076780 for d=3 and d=4.
- The paper's own complex K (Def. 3.1: squares, intra-block triangles, inter-block trapezoids) has b1 = 0 for every size tested (L = 2-16 and rectangular bases). Thm 6.2 Part 1 and R2 therefore hold on the architecture's actual complex; the simple-connectivity gap only bites on the tori of Sec. 4.2/Thm 6.14 and the non-simply-connected K of Thm 3.11(4).
- Thm 6.3 places the gate logits q inside M (eq. 6.1). At a flat vacuum the strain vanishes, so q decouples from (phi, U) and Hess_qq = mu_w * wbar_base * (1 - wbar_base) per comp edge (from Prop. 3.20(3)). Hence lambda_min <= mu_w * min_e wbar_e(1 - wbar_e), and the admissible beta-window shrinks exponentially for nearly saturated gate templates. This cap does not depend on size but goes undiscussed beside Thm 6.3; for example, q_base = 5 gives wbar(1 - wbar) of about 0.0066.
- RELAX is defined with J = 0 (p. 11), and Thm 6.2 assumes J = 0 and A_i = alpha*I. Under exactly those hypotheses the (d-1) global rotations remain exact zero modes (verified: 2 zero eigenvalues for d=3). R1's pinning therefore needs the (J0, A0) surface frame kept active through the free and nudged phases. A size-uniform lambda_min additionally needs that frame on Theta(L^D) z=0 sites, as the paper itself prescribes in Thm 6.13(4) and C.11 Part 3.
- Citation correction for G35: the continuous-memory-in-flat-holonomy statement is Thm 3.11 Part 4 (§3.4, p. 15), not §3.3.
- Thm 6.10 is printed with an empty item '1.', so the statement's items 2/3/4 correspond to C.9's Parts 1/2/3. The same formatting artifact appears in Thms 6.2–6.5 and 6.12–6.14.

