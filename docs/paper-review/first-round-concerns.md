# 4D-CTF v1.1 — first-round reader concerns (all 158)

> Exported from the first review round (8 reader agents, one per chunk of the paper). Only the **37 critical/major** concerns (IDs A01–H37) were later checked adversarially; their verdicts are in `verdicts-en.md` and §7 of `../paper-notes-zh.md`, and the verdict's *corrected statement* supersedes the wording below. The **121 minor/cosmetic** concerns were **not** adversarially verified: treat them as leads, not findings. Page numbers are PDF page numbers.

## Reader A

*Scope:* A: Front matter (abstract, §1 introduction and contributions, §2 related work with Table 1 and the §2.7 Four-Way Separation Thesis), §7 (Table 12 ledger, §7.2 hard walls, §7.3 Gates A–E, Table 13, §7.4), References (pp1–8, 46–53)  
*Long-form notes:* `reader-notes/` (file starting with `A_`)

- **A01** · major · verdict: **confirmed** (V1_framing_claims)  
  *Location:* Table 1 (p8), S5 row  
  'Transf.+CoT: No (TC⁰)' is wrong as worded. The TC⁰ upper bound applies to fixed-depth Transformers without CoT (the paper's own p27 says so) and is conditional on TC⁰ ≠ NC¹. With CoT a Transformer can simulate the S5 automaton (Merrill & Sabharwal 2024, not cited).
- **A02** · major · verdict: **partially confirmed** (V1_framing_claims)  
  *Location:* §2.7 (p8)  
  The Four-Way Separation Thesis is unformalized. 'Separation' is undefined, and there is no joint theorem or joint experiment; each axis is shown on a different toy system. 'Single variational field equation' ignores the non-variational components (latches, Rodrigues writes, Protocol 1B, Algorithm 2, curricula, Revolve, estimators).
- **A03** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Abstract; Contribution 2; Thm 3.14 (p16)  
  The coupled ℓ4 lock threshold ε_mem < 1/2 is called 'exact' and proven, but the oblique-direction trapping condition (3.27) is stated in the body as 'an open analytical problem'. It is verified only numerically on SO(6).
- **A04** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Abstract (i); Contribution 4; §7.2 wall 2; App B.2 (p68)  
  The PSPACE-completeness of 'scaling S_k' rests on Jerrum (1985), which covers only bounded-length generator sequences with a binary length bound. Unbounded single-vertex reachability is subgroup membership, which is in P (Schreier–Sims). The claim is unqualified in the abstract and §7.2.
- **A05** · major · verdict: **confirmed** (V5_multigrid_speedups)  
  *Location:* Abstract (ii); Contribution 3; p25 Mode I; Table 12 row 6; §7.2 wall 3 vs Table 4 (p26)  
  The headline π-flux AG-MG range '100×–143.6× … all the way to L=64' is contradicted by Table 4's own uniform π-flux L=32 entry of 84.0× (ρ_W=0.625). Table 12's '100.2×' floor is the scrambled-flux value. Thm 4.8 itself quotes 66–143×.
- **A06** · major · verdict: **confirmed** (V1_framing_claims)  
  *Location:* §7.2 wall 3; §2.4; Thm 4.8  
  The NP-hardness of the Haar-SO(4) Higgs glass and the scaling ΔF ∼ L^θ are asserted, not proved, and Barahona-type results are not cited. Fifteen relaxations on one 8×8 instance cannot test it. Only the trivial fact that a linear-preconditioned descent flow cannot cross barriers is proved.
- **A07** · major · verdict: **partially confirmed** (V1_framing_claims)  
  *Location:* Table 12 row 9; Thm 5.15 / Remark 5.16 (p34)  
  The '100% EBT/MSE blur' baseline is an MSE or quasi-convex predictor that outputs the mean by construction, not a trained Energy-Based Transformer. Calling it EBT is a strawman.
- **A08** · major · verdict: **partially confirmed** (V1_framing_claims)  
  *Location:* §7.1 (pp46–47); whole paper  
  No code, seeds or data are released. 'Independently cross-audited' is unspecified (by whom, how). None of the ledger numbers can be reproduced.
- A-m01 · minor · *not adversarially verified*  
  *Location:* Table 12 row 6; Table 4; abstract (ii)  
  The AG-MG 'speedups' are per-cycle contraction-rate ratios (ln ρ_W / ln ρ_bare) against 4 weighted-Jacobi sweeps at a near-critical shift. They are not work-normalized or wall-clock, and there is no CG/Krylov or standard AMG comparison.
- A-m02 · minor · *not adversarially verified*  
  *Location:* §7.2 wall 5  
  The 2.81 vs 3.04 Kramers switch counts have no trial counts or error bars. The '+31.9% to 3.54×' siphoning figures are deterministic relaxation rates, not barrier-crossing rates. A 1×1 skew matrix is zero, so the '1D' case needs an unstated ≥2D velocity embedding.
- A-m03 · minor · *not adversarially verified*  
  *Location:* §7.2 wall 3 vs Thm 4.8  
  '10/15 trajectories freeze into distinct minima' misquotes Thm 4.8 ('15 relaxations converge to 10 distinct minima'). '24×–61×' merges Table 11 (24.1–32.3×) with Table 4 (45.5–61.5×).
- A-m04 · minor · *not adversarially verified*  
  *Location:* §7.4 (p49)  
  Overclaims. 'Demonstrates' conflicts with the toy scope. 'Conservative' is wrong for dissipative dynamics. 'Without ad-hoc architectural patches' conflicts with the many algorithmic components. 'Mathematically self-contained' conflicts with the citation-reliant Lemma 3.12(4), the open (3.27) and the undefined Gate 0 identities.
- A-m05 · minor · *not adversarially verified*  
  *Location:* §7.1 / Table 12 caption  
  Table 12 is called the 'complete' verification suite but omits about 20 body verifications, e.g. Thm 3.15 (10,000 writes), Lemma 3.12 (1,670 random starts), Thm 5.2 (2,048 tokens), Thm 5.9 (N=65,536), Thm 4.8 (spin glass), Thm 6.13 and Table 11.
- A-m06 · minor · *not adversarially verified*  
  *Location:* Table 12 row 2  
  The 'Slot-0/1 Bianchi residual' 2.95e-15/3.23e-15 comes from Thm 3.7's test, not Thm 3.5's (2.931/4.015/4.105e-15). '{2,…,16}' overstates the tested set {2,4,6,8,16}. 93.63° is the d_c=16 value, while the body quotes 100.88° at d_c=6.
- A-m07 · minor · *not adversarially verified*  
  *Location:* Table 12 row 11; Table 10 (p42)  
  The 'unbiased' score-covariance estimate is off truth by +0.0261, about 1.65 SE over 30 trials (weak support). The Rao–Blackwellized 16.2× estimator targets the zero-T value (bias −0.86), so its variance reduction is not like-for-like.
- A-m08 · minor · *not adversarially verified*  
  *Location:* Table 12 row 7; Thm 5.7  
  3-SAT is tested at n=20 (brute-forceable with 2^20 assignments) on 10 instances. This cannot say anything about scaling. There are no confidence intervals for 9/10, 25/25 or 100/100.
- A-m09 · minor · *not adversarially verified*  
  *Location:* Table 12 row 6; abstract  
  '6–12-sweep warm-start 84.3×–109.1×' merges two different experiments: L=32 with 8–12 sweeps gives 84.3×; L=12 with 6 sweeps gives 109.1×.
- A-m10 · minor · *not adversarially verified*  
  *Location:* Contribution 6; Abstract; §7.3; Table 13; §7.4; §6.4  
  Gate counts and names are inconsistent. 'Five stage-gated milestones' vs four stage gates (0–3) vs five non-staged Gates A–E. §7.4 cites only Gates 0–3. 'Gate D' collides with §6.4's developmental Gates D1–D3.
- A-m11 · minor · *not adversarially verified*  
  *Location:* Table 13 (p49)  
  Undefined references: '17 v1.0 unit identities', the acronym 'C-O-R_G-B-D', and benchmarks E1–E4 (only E5 = NAG-Maze is defined). §7.1 says NumPy, so the PyTorch reference solver is still future work.
- A-m12 · minor · *not adversarially verified*  
  *Location:* §7.3 preamble  
  'Closed across five foundational fronts' and 'decisively systems engineering' are overstated. Gates C and D are open learning-science questions, and theory items such as (3.27) and the glass hardness remain open.
- A-m13 · minor · *not adversarially verified*  
  *Location:* §2.4 (p7); Thm 4.8  
  'Lüscher (2007) proved local coherence' misstates it: local coherence is an empirically supported property with heuristic justification. Thm 4.8 takes it as a hypothesis.
- A-m14 · minor · *not adversarially verified*  
  *Location:* Abstract; Contribution 2  
  The 'resolution' of curvature erasure vs memory retention, and of EP extinction, is by construction (β^mem=0, μ_disc^comp=0, block heads), not a theorem reconciling the two mechanisms.
- A-m15 · minor · *not adversarially verified*  
  *Location:* Abstract (iii); Thm 5.14(iv)  
  'Unconditional' mem locking needs overdamped readout initialized inside the bound ball or energy sublevel set.
- A-m16 · minor · *not adversarially verified*  
  *Location:* Lemma 3.12(4) / App A.6; References  
  The global absence of spurious ℓ4 minima on O(d) is 'proved by' Boumal (2024, no venue or identifier) and Jin (2026, arXiv:2607.12431). It rests on citations, backed only by about 1,670 random starts.
- A-m17 · minor · *not adversarially verified*  
  *Location:* §2.6; Thm 6.3; References  
  The O(β²) bias of centered (symmetric) EP is not attributed to Laborieux et al. 2021, which is missing from the bibliography. Thomson–Tait–Chetaev (gyroscopic stability) and the Hofstadter half-flux band structure are also uncited.
- A-m18 · minor · *not adversarially verified*  
  *Location:* Table 1  
  N means sequence length for the competitors but lattice size for 4D-CTF, so the State/Memory row is not like-for-like. Competitor entries such as 'Unproven' and 'Drift-prone' are uncited. DeltaProduct's b=Ω(log N) is the paper's own drift argument (Thm 5.2(c)), not a result of Siems et al.
- A-m19 · minor · *not adversarially verified*  
  *Location:* Abstract (v); §6.3 Echo PO-EP  
  Possible tension: a 'pre-recorded open-loop feedforward drive' must be stored, which may undercut the O(1)-memory claim for oscillatory regimes. Deferred to the §6.3 reader.
- A-m20 · cosmetic · *not adversarially verified*  
  *Location:* Table 12 row 9 vs Remark 5.16  
  Anti-blur is given as 0.00–0.07% in the ledger and 0.00–0.08% in the body.
- A-m21 · cosmetic · *not adversarially verified*  
  *Location:* §7.2 wall 4  
  Thompson (1980) is a 2D VLSI theory. The 3D bisection bound follows Rosenberg / Leighton–Rosenberg, although the argument is elementary and correct.
- A-m22 · cosmetic · *not adversarially verified*  
  *Location:* §1 Introduction (p4)  
  It announces 'four structurally incompatible paradigms' but enumerates only three groups. 'Four' is used in three different groupings (paradigms, capabilities, separation axes).
- A-m23 · cosmetic · *not adversarially verified*  
  *Location:* pp4, 47, 48, 49; Eq. 3.6 (p10)  
  Rendering glitches: empty '1.' items in the contributions and §7.2; fractions garbling '1,056/1,056', '2,000/2,000' and '0/2,000'; stacked-fraction class names in Contribution 4; misplaced k in the Dyck bounds and L in Θ(1/log²L); Eq. 3.6 overflows the margin.
- A-m24 · cosmetic · *not adversarially verified*  
  *Location:* References (pp50–53)  
  Bibliography slips: garbled 'Wu, H.- tieng'; '[Preprint]' on published works (Alleman PNAS, Liboni PNAS, Löwe TMLR); dropped leading zeros (041601, 032003, 031020, 034517, JHEP 0707:081); missing initials; arXiv 2206.08702 probably belongs to the Connection-Laplacians paper, not Sheaf Attention.
- A-m25 · cosmetic · *not adversarially verified*  
  *Location:* §2.6; References (Kerjan 2026)  
  The body describes Kerjan, Høier & Scellier (2026) as 'centered EP … on VGG10', but the bibliography title is 'Training a Predictive Coding Network on ImageNet Using Equilibrium Propagation'. Unverifiable 2026 preprint.

## Reader B

*Scope:* B — §3.1–3.3 foundations: cellular complex, three-sector bundle, Lyapunov functional, Table 2, equations of motion, gauge invariance, Bianchi identity, MH-FatRG cell, scale-invariant parameterisation, continuum limit (main text pp. 8–14; Appendix A.1–A.5 pp. 54–57)  
*Long-form notes:* `reader-notes/` (file starting with `B_`)

- **B09** · major · verdict: **confirmed** (V2_foundations)  
  *Location:* Definition 3.3, eq. (3.3); Theorem 3.7  
  Vertical edges are ill-typed. Head counts K_m(z), K_c(z) change with depth, so fibres at z and z+1 differ, yet U_ij ∈ G_z for every edge. Only Thm 3.7's two-slot SO(d_h)^{K_z} vertical links address this, for generic heads. The paper never says how sig/mem/comp map onto scaling and wavelet slots, or how E_YM, E_disc, E_anchor, gates and G(U) act on two-slot links and inter-layer plaquettes. §5 uses d_z = K_z d_h (one head type). Blocks unambiguous implementation.
- **B10** · major · verdict: **confirmed** (V2_foundations)  
  *Location:* Theorem 3.9, eq. (3.22); Appendix A.5  
  Sign error. With the stated conventions (Frobenius metric, D = ∂ + A, F_μν = ∂_μA_ν − ∂_νA_μ + [A_μ, A_ν]), the L²-gradient of the energy is −g^{-2}ΣD_νF_νμ + (c²w_0/2)((Dφ)φ^T − φ(Dφ)^T). (3.22) puts the opposite sign on both terms (and a factor 2 on the current), so as printed it is an anti-dissipative backward Yang–Mills heat flow, contradicting Thm 3.4. I verified this with an Abelian sympy check and directly from the discrete flow (3.12).
- **B11** · major · verdict: **confirmed** (V2_foundations)  
  *Location:* Theorem 3.9 / Appendix A.5  
  Relative a-scaling is not derived. With per-site fields, c²_lat = c²_phys/a² and β = g^{-2}a^{-1}, the Wilson-staple link force is O(a²) while the matter-current force is O(a^{-1}), so the YM term is suppressed by a³. 'Factor ½ absorbed into η_U' cannot fix a relative coefficient. The theorem also concerns a uniform cubic lattice, not K (Remark 3.10), so it does not characterise the architecture's own continuum limit.
- B-m01 · minor · *not adversarially verified*  
  *Location:* Theorem 3.7(2), Appendix A.4  
  The exact zero mode needs complete 2×2 child blocks: balanced ±1 Haar signs are impossible for parents with 1 or 3 children. For non-power-of-two bases, including the paper's own 15×15 benchmark size, the flat mode is not massless (smallest eigenvalue 4.0e−5 at 15×15 and ~1e−3 at 5×5, 6×6, 12×12, versus ~1e−16 at 4×4, 8×8, 16×16). The hypothesis is unstated.
- B-m02 · minor · *not adversarially verified*  
  *Location:* Theorem 3.7(4), Appendix A.4 (storage)  
  'At most N/4^{z+1} blocks' is false with ceilings (the number of parents is X_{z+1}Y_{z+1} ≥ N/4^{z+1}); 257×257 needs 8.15 N K_0 d_h², above the claimed 8. For elongated grids, layer size halves only along one axis while heads double, giving O(N log N) (4096×1: 35 N K_0 d_h²). A square-ish base is a hidden assumption.
- B-m03 · minor · *not adversarially verified*  
  *Location:* Definition 3.1 (3-cells)  
  'Partitioning the slab between every adjacent pair of layers into 3-balls' fails where one layer dimension collapses to 1: 257×3 has 127 plaquettes bounding no 3-cell, and 5×3 and 33×20 each have one free apex triangle. Bianchi constraints are absent on those faces. Incomplete child blocks at non-power-of-two sizes are not mentioned.
- B-m04 · minor · *not adversarially verified*  
  *Location:* §3.3 opening paragraph ('Exact Local Gauge Invariance')  
  Invariance holds only for E_s^∥, the gate argument and E_YM (with covariant H^base). E_disc^mem is invariant only under the discrete B^+_{d_m}; E_anchor (fixed U^base), E_pot (general A^comp), E_cell (fixed e_{a,r}), E_mc (entrywise tanh, W_mc) and Prop 3.8's shared templates all fix a gauge. The full E, and hence (3.11)–(3.12), is not gauge invariant/covariant; Thm 3.4's covariance also needs co-transformed Ω^gyro.
- B-m05 · minor · *not adversarially verified*  
  *Location:* Theorem 3.5, Corollary 3.6, ledger  
  The Bianchi identity is a free-group telescoping identity, valid for any invertible links, so FP64 residuals of ~1e−15 test only code and round-off. 'Exact global conservation law' overstates a per-cell identity (no gluing lemma). 'Closed dual flux loops' ignores non-Abelian junctions. Cor 3.6(3)'s first sentence is informal. Cor 3.6(4) 'minimality of 3+1D' is definitional, and the third dimension is the RG scale, not physical space.
- B-m06 · minor · *not adversarially verified*  
  *Location:* Theorem 3.9 statement and A.5  
  Stray factor x in κ_{i,i±aμ̂} = ∓κ̃_μ x/(2a); A.5 uses κ̃_μ/(2a). With links exp(aA_μ(x)) the remainders are O(a), not O(a²) (verified numerically), and the individual expansions in A.5 are wrong at O(a²). 'Strictly hyperbolic' is used although the roots have multiplicity d. The YM flow is only degenerate-parabolic (gauge directions), and the coupled system has no finite propagation speed.
- B-m07 · minor · *not adversarially verified*  
  *Location:* Proposition 3.8 / end of A.4  
  The proof is a one-sentence assertion. K in O(z_asym K d_h²) is undefined under head doubling, and sharing templates across heads/slots is unspecified. Equivariance holds only for the bulk stencil: boundaries and dyadic blocking break it, and the 2^{Z−1}ℤ² global symmetry is vacuous on a finite pyramid. 'Zero-shot instantiation' is about parameter shapes, not behaviour.
- B-m08 · minor · *not adversarially verified*  
  *Location:* Theorem 3.4 scope  
  Monotone decrease holds only in RELAX (J ≡ 0, no discrete Rodrigues latches); WRITE is a hybrid system outside the theorem. Boundedness of L from below is not addressed: E_cell is cubic and λ^(1) = 0 on wavelet slots.
- B-m09 · minor · *not adversarially verified*  
  *Location:* Proposition 3.2(4) vs Proposition 3.8  
  The 'scale-invariant' bound 18 w_max is L-independent only for fixed w_max. Under volume-matched weights 4^z w_0, w_max ~ L² w_0, so only the mass-preconditioned O(1) bound survives. (3.1) also assumes a constant fibre, which excludes the MH-FatRG pyramid.
- B-m10 · minor · *not adversarially verified*  
  *Location:* Table 2 and §3.2  
  μ_U^sig 'Slow prior' has no defined role ((3.9) is comp-only and sig links are static). The fast/slow head assignment and the K_m(z), K_c(z) schedules are unspecified. Vertical gates q_e appear in E_gate but E_RG uses the fixed w_⊥(z). ε_mem is used before its definition in (3.25).
- B-m11 · minor · *not adversarially verified*  
  *Location:* Table 12 (p47)  
  The slot-0/1 Bianchi residuals (2.95e−15 / 3.23e−15, from Thm 3.7) are attributed to 'Thm. 3.5'; Thm 3.5's per-type residuals do not appear. Prop 3.2, Thm 3.4, Prop 3.8 and Thm 3.9 have no ledger entries.
- B-m12 · cosmetic · *not adversarially verified*  
  *Location:* pp9–14, 56 (rendering)  
  Empty '1.' list items and empty bullets. (3.6) is clipped at both page edges with its label over the last term. The (3.3) and (3.19) labels overlap formulas. In (3.18) the argument is typeset inside the transpose superscript. Also 'g_{i(φ_i − U_ijφ_j)}', 'J_{i(t)}' and 'μ_{w(z_e)}'.
- B-m13 · cosmetic · *not adversarially verified*  
  *Location:* Notation across §3  
  Symbol overloads: κ_a (clause weight) vs κ_ij (chiral flux) vs κ̃_μ; C (3-cells) vs clause set; K_0 (head count) vs K_0 := −Δ_U in §4; K(v) kinetic energy vs K stiffness vs K_m/K_c; α, β as child indices and as couplings; subscript s in E_s^∥ vs sector index s.

## Reader C

*Scope:* C: §3.4–3.5 (pp. 14–19): curvature–memory clash, ℓ4 crystal lock, chiral dispersion, bimodal gyroscopic convergence, anti-vanishing disagreement, spectral anchor; appendix proofs A.6–A.13 (pp. 57–62)  
*Long-form notes:* `reader-notes/` (file starting with `C_`)

- **C12** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Thm 3.14(3), eq. (3.27), p. 16; A.7(3)  
  The extension of the ε_mem < 1/2 lock to general (oblique, multi-plane) orientations rests on an unproven inequality (3.27), which the paper calls an open problem. The evidence is random sampling (10,000 directions), which cannot certify an infimum, and covers SO(6) only. My adversarial BFGS search on SO(6) supports it (minimum attained on coordinate planes), but nothing is shown for other d_m.
- **C13** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Thm 3.15 hypothesis and proof A.8, pp. 16–17, 59  
  The decisive hypothesis is assumed: the maximum principal angle contracts at least at the coordinate-plane rate everywhere in {d_max < θ* < π/4}, which implies this set lies in the basin. The cited certification by Thm 3.14(3) does not provide it: that result is a Frobenius ball of radius π/(4√2) (≤ 22.5° in a single plane), gives no rate, and is only numerical. 'Infinite-horizon non-accumulation' is therefore conditional. My 2,456 numerical trials found no violation.
- C-m01 · minor · *not adversarially verified*  
  *Location:* Thm 3.14(2) uniqueness, A.7 p. 59  
  Uniqueness of the locked equilibrium is argued only from 2cos4θ > 0 (curvature of the V part). The matter-term curvature εcos(ψ−θ) can make the total second derivative negative near |θ| → π/8. The claim is true numerically (my scan), but the proof has a gap. Escape for ε > 1/2 needs the unstated inequality cos4φ ≤ cos φ. A mirror worst case at ψ = 11π/8 is unmentioned.
- C-m02 · minor · *not adversarially verified*  
  *Location:* Thm 3.14(2) snap-back bullet; Thm 3.15 regeneration  
  Snap-back to exact P with 'zero permanent drift' requires φ^mem → 0 or zero strain. The Higgs vacuum has norm √(1−α/λ) > 0 when α^mem < λ^mem (values unspecified in Table 2). On mem loops (β^mem = 0, so holonomy is generically non-flat), Thm 3.19 implies persistent strain. Together these give a persistent torque and a bias ≈ (ε/2) sin ψ. Rounding still recovers P. Thm 3.15 also ignores the matter bias during regeneration.
- C-m03 · minor · *not adversarially verified*  
  *Location:* Thm 3.21 and proof A.13, pp. 19, 62  
  Implicit hypotheses: (i) a path/tree or flat channel, so interior links can be gauged to I simultaneously; (ii) sequential probes from collinear backgrounds with identical drive envelopes; (iii) ρ(t) ≠ 0 at readout. My FP64 counterexample: a non-flat two-path (diamond) channel with isotropic A returns a non-orthogonal matrix (‖U^TU − I‖ = 2.39). The converse ('collapse toward the minimal eigenspace') is heuristic.
- C-m04 · minor · *not adversarially verified*  
  *Location:* §3.4 item (ii), p. 14  
  'Any anchor μ_U/μ_disc ≥ 0.40 erases C5' reproduces only for a trace-type anchor μ_U(6 − tr U), threshold 0.380. For the paper's own log-det anchor (3.9) with c_U = 1.1, erasure needs μ_U/μ_disc ≈ 0.735; at 0.40 there is only a 0.52 bias. The anchor form is unspecified.
- C-m05 · minor · *not adversarially verified*  
  *Location:* Thm 3.11(3), p. 15  
  The cohomological complement is vacuous on the paper's own complex: Def. 3.1 (open-boundary X0×Y0 pyramid with all squares, triangles and trapezoids filled) is simply connected, so Hom(π1, SO(d))/SO(d) is a point. 'Boundary-anchored dual cuts Σ*' is defined nowhere. The comp anchor (μ_U > 0) penalizes non-trivial flat holonomy unless it is encoded in U^base.
- C-m06 · minor · *not adversarially verified*  
  *Location:* Lemma 3.12(3), p. 15; A.6  
  Absence of spurious minima and the strict-saddle property are not proved in-paper. They rely on Boumal (2024), a blog post, and Jin (2026), arXiv:2607.12431, neither peer-reviewed. Both exist per web search; I did not check their content. Zhai et al. (2020) did not establish the full landscape. My random-start numerics agree.
- C-m07 · minor · *not adversarially verified*  
  *Location:* Thm 3.17 Part B, A.10 pp. 60–61  
  Perturbative sketch: c_res is never computed, 'moderate' κ0 is not quantified, there is no extension from the 2×2 block to the pyramid, and the printed guiding-center equation lacks a time derivative. 'Spectral abscissa −max Re λ' is used for the spectral gap. The sign claim is correct at leading order (my derivation).
- C-m08 · minor · *not adversarially verified*  
  *Location:* Remark 3.18, p. 18  
  Spectral numbers are not reproducible (stiffness, masses and elastic coupling unspecified). Pe_gyro = ‖G‖_op/‖Γ‖_op conflicts with the definition in (6.11). The bound |κ^comp| ≲ 0.3γ is a design rule, not derived. 'Bare 1D Kramers' is imprecise, since an antisymmetric G on one coordinate is zero.
- C-m09 · minor · *not adversarially verified*  
  *Location:* Thm 3.19, p. 18; A.11  
  Omits the ½φ^T Aφ term present in E_pot; with A = αI the instability threshold is λ > c²λ_min + α and the vacuum norm changes. Global minimality of φ* (true, by Rayleigh plus Jensen) and convergence to it are not proven. −I_d ∈ SO(d) needs even d. The result is elementary.
- C-m10 · minor · *not adversarially verified*  
  *Location:* Prop 3.16, p. 17  
  'Unidirectional' overstates: the backward speed is (√(κ²+mc²w) − |κ|)/m > 0. Eq. (3.31) with |κ_μ| is valid only for κ_μ ≥ 0. Stability is the classical gyroscopic-stability result (Kelvin–Tait–Chetaev), presented as new.
- C-m11 · minor · *not adversarially verified*  
  *Location:* Thm 3.14 title and part (1)  
  'Exact Global Nonlinear Basin Contraction' is global only along 1D coordinate geodesics; basins of P on SO(d_m) are not characterized.
- C-m12 · minor · *not adversarially verified*  
  *Location:* §3.4 framing  
  The curvature–memory clash is threshold-dependent: below β/μ ≈ 0.095 the 5-cycle survives with a correctable bias (e.g. 0.33 at β/μ = 0.05), and transpositions remain stable for β/μ < 1/4. 'Destroys memory' holds only above these thresholds.
- C-m13 · cosmetic · *not adversarially verified*  
  *Location:* Remark 3.13, p. 15  
  Mixed Hessian normalizations: H12 = 1/8 at d = 8 uses the unnormalized Givens angle (it is 1/16 in the orthonormal basis), while λ_min = −0.5, −0.3125, −5/9 are orthonormal-basis eigenvalues. Verified numerically.
- C-m14 · cosmetic · *not adversarially verified*  
  *Location:* Prop 3.20(1)  
  'Morse' anchor is loose: critical sets with repeated −1 eigenvalues of M are non-isolated (Morse–Bott at best); only the minimum at U^base is analyzed.
- C-m15 · cosmetic · *not adversarially verified*  
  *Location:* Throughout pp. 14–19, 57–62  
  Rendering glitches: empty '1.' list items (shifting visible numbering against the logical numbering used in cross-references such as 'Thm 3.14(3)'); overlapping equation numbers (3.24), (3.25), (3.34); subscript glitches 'w̃_{e(1−w̃_e)}', 'μ_{w(q_e−…)}', 'λ_{i(r_i²−1)}'; '1,\frac{000}{1},000'; nonstandard 'S^5_C'.

## Reader D

*Scope:* D — §4 (pp. 19–26) + Appendix A.14–A.19 (pp. 62–66): Non-flat multi-path selective gauge routing (Protocol 1B) and Adaptive Gauge Multigrid (AG-MG)  
*Long-form notes:* `reader-notes/` (file starting with `D_`)

- **D14** · major · verdict: **confirmed** (V5_multigrid_speedups)  
  *Location:* Table 4 (ρ_Stat and ρ_1-Slot columns); Thm 4.5(3); Abstract; Table 12; §6.4  
  On π-flux at L ≥ 16, the static and 1-slot contraction factors (0.949–0.980) imply 3.6–9.3× per-cycle speedups. This contradicts the paper's '1.0×', '1.1×' and 'zero speedup'. It also violates a lower bound that holds for any prolongator of block rank d_h: the ground space has block Gram (4/L²)I, so some ground vector has capture ≤ 1/2, and Xu–Zikatanov then gives ρ_2G ≥ 1 − 8ωμ_crit = 0.9888. My exact asymptotic computation gives ρ = ρ_bare = 0.99441 for both static and converged 1-slot coarse spaces. Averages over 10 or 30 cycles give 0.63–0.85, so the table most likely reports finite-cycle averages. The measurement protocol is not specified.
- **D15** · major · verdict: **confirmed** (V4_routing_protocol)  
  *Location:* Thm 4.3(3); Algorithm 1 lines 4–5; A.16 covering graph; Prop. 4.4(i); Thm 5.4  
  The UNSAT certificate is sound only for walks that never re-enter s and never pass through t (t is absorbing and v ≠ s is enforced). Counterexample: t adjacent only to s, a cycle at s with holonomy h ≠ I, and g_req = U_ts h. Protocol 1B returns UNSAT with no overflow, yet the walk s→cycle→s→t is valid. The paper presents the protocol as solving unrestricted-walk G-STCON. SAT answers remain sound.
- **D16** · major · verdict: **confirmed** (V4_routing_protocol)  
  *Location:* Thm 4.3(3) 'zero decoy contamination'; Algorithm 1 Phase 2  
  Phase 2 opens the edge set of the traced walk. Under walk semantics the shortest valid walk may be non-simple (the simple-path version is NP-complete). The opened subgraph then contains wrong-holonomy sub-walks, so the continuous dynamics run on it afterwards are frustrated. Exactness holds for the pointer chain, not for the gate pattern.
- **D17** · major · verdict: **partially confirmed** (V4_routing_protocol)  
  *Location:* Thm 4.2 Parts 3–4; A.15; Thm 5.4 / Table 6 Regime 1  
  (4.5) depends on the self-consistent equilibrium w̃*(μ_w), with logit w̃* = logit w̃₀ − Δw·c²Δ²/(2L²μ_w), so it is implicit. The explicit annealing bound substitutes the prior w̃₀; the statement thus differs from the proof, and it is about 3× off in my test (0.122 vs 0.037 for corridor C). The ordering parameter is Δ²/L², not length: e.g. L = 9 with Δ² = 14 out-strains L = 8 with Δ² = 6. The analysis assumes λ = 0, the post-bifurcation one-edge collapse is not proved, and the instability is non-monotone in strain. The paper's own 'Honest Limitation' (a metastable 2-cut on shared-vertex loops) contradicts the claim in Thm 5.4 / Table 6 that Mechanism 1A solves every Regime-1 instance.
- **D18** · major · verdict: **partially confirmed** (V5_multigrid_speedups)  
  *Location:* Abstract; Remark 4.7; Table 4; Thm 4.8(2); Algorithm 2 line 12; Table 13 Gate 1  
  '100×–143.6× scale-independent speedup' compares one cycle with 4 bare sweeps, and the baseline is L-independent by construction: λ_min(A_0) = μ_crit = 0.01 is fixed and ξ = 10, so L ≥ 32 is not critical at scale L. The speedup is not work-normalized. Dof only halve at the first coarsening, and coarse rows carry dense 8×8 blocks (40 nonzeros), so a W-cycle costs about 5.3–15.6 W_0, not < 2W_0; work-normalized speedups are about 5–16×. The quoted range leaves out Table 4 rows at 84.0× (uniform π, L = 32) and 71.5× (scrambled flat, L = 64). Uniform π at L = 32 fails the paper's own Gate 1 (≥ 100×).
- D-m01 · minor · *not adversarially verified*  
  *Location:* Table 4 (Flat row; uniform vs scrambled π-flux at L = 32)  
  Flat row: ρ_W = 0.488 implies 128.0×, but the reported maximum speedup is 110.8×, which implies ρ_W = 0.5375. Uniform and scrambled π-flux are gauge-equivalent (Thm 4.6(3)) and agree at L = 8, 16 and 64. At L = 32 they differ: 0.528/0.625 (84.0×) versus 0.446/0.570 (100.2×); my scrambled L = 32 run gives 0.446/0.560. This points to setup variability, and no seeds or spread are reported.
- D-m02 · minor · *not adversarially verified*  
  *Location:* Thm 4.5(3)–(4); Table 4 caption (Static Cap)  
  The impossibility argument in Part 3 is complete only for uniform prolongators; the averaging + Xu–Zikatanov argument closes the gap. 'Top-4 block energy 0.8206' is impossible for the exact ground space (any rank-4 subspace captures ≤ 0.5, and the top-8 value is 1), so it must refer to filtered test vectors, which the paper does not define. 'Static averaging annihilates Valley 2' (my capture is exactly 0) conflicts with the caption's 'worst-case Valley-2 hits 0.1250' and the ledger's '12.5% capture'. Static Cap values of 0.622 and 0.729 exceed the mean bound of 0.5, so they are single noisy draws. Part 4 is asserted beyond level 1.
- D-m03 · minor · *not adversarially verified*  
  *Location:* Thm 4.8; A.19; §7.2  
  Part 2: 'as proved for coherent domain walls and smooth roughness σ_F ≲ 0.3' rests on numerics only. A.19 assumes ω ≤ 1/λ_max, which fails for flat (0.14 > 1/8.01). The quoted ranges do not match Table 4: 143× needs ρ_W = 0.447, and the coherent-class domain wall at L = 32 gives ρ_W = 0.761 (48.8×). Part 3's mechanism misdescribes block aggregation: block QR gives 8 local columns per block, and the real issue is local rank > 8. Part 4: Morse-index invariance (Sylvester) is correct, but 'trapped in the basin of its initialization' is false, because basins depend on the metric; only the sublevel-set statement holds, and discrete or FAS cycles are not covered. 'NP-hard' and 'ΔF ~ L^θ' are imported spin-glass results (droplet scaling; Barahona 1982), not shown for this model, and free-energy barriers are conflated with energy barriers.
- D-m04 · minor · *not adversarially verified*  
  *Location:* Prop. 4.4  
  NL-completeness is for directed graphs. The architecture's undirected setting (U_ij = U_jiᵀ) gives an undirected covering graph, which is in L (Reingold). The pigeonhole bound K_m·T_passes = Ω(K_hom) is model-specific, not a complexity-theoretic lower bound: a bitset BFS escapes it, and 'tight' rests on one instance. PSPACE-completeness requires a binary-encoded length bound (stated in App. B, omitted here); with a polynomial horizon the problem is in NP. The title says 'four regimes' but three are listed. Algorithm 1 can return SAT even when K_hom > K_m, so 'certifies ABSTAIN/OVERFLOW whenever K_hom > K_m' is inexact.
- D-m05 · minor · *not adversarially verified*  
  *Location:* Thm 4.3(2); Algorithm 1 line 10  
  Gauge covariance is proved only for the score M. Snap_{V_disc} and the requirement Φ ∈ B⁺_{d_m} pick out a preferred gauge, because V_disc is invariant only under signed-permutation multiplication. The full protocol is therefore covariant only for g_i ∈ B⁺_{d_m}.
- D-m06 · minor · *not adversarially verified*  
  *Location:* §4.2 'Physical origin of the critical shift', eq. (4.6), p. 23  
  c² is dropped in the Euler–Lagrange equation. K_0 − λ_1I is only the tangential part of the Hessian (2λφφᵀ is omitted). A uniform-norm π-flux vacuum requires mixing valleys across colours, since a single valley has sublattice norms ∝ cos²(π/8) and sin²(π/8). On non-vertex-transitive backgrounds (rough, Haar, domain wall) the vacuum norm is non-uniform, so λ_1 needs an eigen-computation and 'without any global eigensolver' is rhetorical. 'λ_max(A_0) ≈ 6.8–8.0' mixes K_0 and A_0; for π-flux, λ_max(A_0) = 5.667.
- D-m07 · minor · *not adversarially verified*  
  *Location:* Thm 6.14 (cross-reference from Thm 4.5)  
  'Exact 2d_h = 8-fold Dirac-valley degeneracy' is a misnomer. The π-flux Dirac points are at mid-band (λ = 4, where cos k_x = cos k_y = 0). The valleys at (0,0) and (0,π) are band-bottom quadratic minima (λ − λ_1 = q²/√2), and their degeneracy comes from the magnetic translation algebra T_xT_y = −T_yT_x. Thm 4.5 itself uses the correct term.
- D-m08 · minor · *not adversarially verified*  
  *Location:* Eq. (4.8); Thm 4.6(2); Algorithm 2; Table 4 caption  
  St(2d_z, 4d_z) is literal only at z = 0; coarse blocks are 32×8. The v1.0 special form is not Stiefel unless U^(0) = U^(1), since P^(0)ᵀP^(1) ≠ 0 (conceded in A.18). The 'weighted Jacobi' smoother is effectively Richardson I − ωA_0, as both the ρ_bare formula and my reproduction require.
- D-m09 · minor · *not adversarially verified*  
  *Location:* Algorithm 1; Formulation B (p. 26); Remark 4.7  
  The 'strictly local / 1-hop' claims hide global operations. Algorithm 1 needs a hop clock and horizon, a global OR of the overflow flag before declaring UNSAT, and gates that default to closed. Formulation B needs an O(log L)-depth prolong/restrict to form φ_tot at every time step. The 8×8 Gram–Schmidt needs 36 reductions (28 cross terms plus 8 norms), not 28.
- D-m10 · minor · *not adversarially verified*  
  *Location:* Superposition example (p. 20); Mechanism 1A run (p. 21); Table 3; Table 4; Formulation B run; spin-glass test; starvation claim  
  Parameters needed for reproduction are missing. Superposition figures: α, β, γ and the normalization (I cannot reproduce 1.4334; I get 1.68 with 1/L weights). Mechanism 1A: c, w_min, w_max, w̃₀, λ, step sizes and schedule. Table 3: horizon H, the graphs and the maze generator. Table 4: M_nest, the λ_lo schedule, polynomial degrees, coarse smoother and solver, the ρ measurement protocol, P_stat, the 'top-k energy' definition, and the domain-wall, rough and Haar constructions. Formulation B: M_z, Γ_z, Δt, f_0. Spin-glass test: relaxation scheme and the tolerance for distinct minima. The '~60× starvation' depends on unstated rates; I estimate about 98×.
- D-m11 · cosmetic · *not adversarially verified*  
  *Location:* pp. 20–26 rendering  
  Every theorem and list has an empty '1.' item. Eq. (4.1) is clipped at both margins. 'Θ(1/log² L)' is typeset as Θ(1/log²)L on p. 22. The domain-wall label is typeset as a (+I/−I) fraction.

## Reader E

*Scope:* Reader E: §5.1–5.2 (pp. 26–32), covering expressivity, complexity dichotomies, VLSI bisection, MH-FatRG and FDM intermodulation, plus the proofs in Appendix B.1–B.4 (pp. 66–71)  
*Long-form notes:* `reader-notes/` (file starting with `E_`)

- **E19** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Proposition 5.3(i); Table 5 row B2 (pp. 27–28; Appendix B.2)  
  'Captures all of P' is an overclaim. Θ(n) cells × O(1) bits is O(n) space, so poly(n)-time operation yields DTISP(poly, n) ⊆ P ∩ DSPACE(n). Capturing P would require P ⊆ DSPACE(n), which is open (Book 1974 proved P ≠ DSPACE(n)). DSPACE(n) machines may also need 2^{Θ(n)} steps. The CA embedding via continuous dynamics plus latches is asserted, not constructed.
- **E20** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Proposition 5.3(ii); Table 5 row B1 directed claim (p. 28; Appendix B.2)  
  Directed reachability via chiral gyroscopic flux is unproven and conflicts with Theorem 5.6. Gyroscopic forces vanish at rest and do not move the equilibria of E. Under (5.2), the static symmetric strain of any settled excited neighbour switches every neighbour regardless of edge orientation, i.e. the device computes undirected reachability. Lossless reciprocity, 'forward amplification' under dL/dt ≤ 0, and the rejection time for negative instances are not addressed.
- **E21** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Theorem 5.7(ii) (p. 30)  
  2-variable XOR-SAT is labelled ⊕L-complete, but satisfiability is balance of a signed graph, i.e. undirected reachability in the double cover. The problem is therefore in L (L-complete in the Allender–Bauland–Immerman–Schnoor–Vollmer refinement of Schaefer). ⊕L-completeness belongs to general GF(2) linear systems; the stated label would imply ⊕L = L.
- **E22** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Theorem 5.2(c); Appendix B.1 (pp. 27–28, 67–68)  
  The constant-precision proof has gaps. (1) The stated condition C_k·ε < (1−ρ)(θ_basin − δ) does not keep writes inside the basin; the requirement is δ_write + C_k·ε < (1−ρ)·θ_basin (ρ = 0.9, δ = 0.5, Cε = 0.01 gives fixed point 4.6 rad). (2) There is no uniform ρ_reg < 1 up to π/4: the exact tan-law map has ratio → 1 and slope 1/γ > 1 near π/4. (3) The general-direction π/4 basin is declared an open problem in Theorem 3.14(4). Theorem 3.15's condition (3.29) should be invoked instead.
- **E23** · major · verdict: **confirmed** (V7_language_cls_e5)  
  *Location:* Theorem 5.6 proof; Appendix B.3 (p. 69)  
  The propagation and acyclicity proofs are sketches. The frozen-neighbour bound covers only [s_−, s_0]. Above s_0, unvisited neighbours pull down (F_4(0) = −1.484 < 0; frozen equilibrium ≈ −0.18), so 'drives s_i monotonically into s_+' is false in the proof's own model. Discrete-Nagumo propagation failure and inertia are not analysed. Acyclicity assumes, without proof, that crossing 0 requires an already-crossed neighbour and that crossed nodes never re-cross. The reader's simulations support the claims numerically.
- **E24** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Theorem 5.10 / Table 7 (p. 31; Appendix B.4)  
  Lower bounds are treated as tight. Latencies are Ω cut bounds, but work is written Θ, and the 'wins by Ω(·)' factors divide attention's cost by a lower bound on 4D-CTF's cost, so the inequality points the wrong way. Only the p = 1 / 3D row has an achievability argument (Valiant routing). The guaranteed cortical gain on the 3D cube is Ω(N^{2/3}/d_h), not Ω(N^{11/12}/d_h). MH-FatRG columns have no upper bounds. The planar/treewidth row lists T = O(k log N) despite the proof's own O(N^{1/3}) dilation; a complete binary tree needs dilation Ω(N^{1/3}/log N) in a 3D mesh.
- **E25** · major · verdict: **confirmed** (V6_complexity)  
  *Location:* Definition 5.1 (p. 27)  
  The machine model is underspecified for complexity claims. No integrator, time step or rounding mode is given, so there is no deterministic b-bit transition function. The computational power of the O(1)-bit latches is unspecified, yet the proofs use them as arbitrary finite-state controllers. There is no uniformity condition for size-n families. Acceptance is three-valued, yet the table rows mix 'decides' with 'sound/UNKNOWN' semantics.
- E-m01 · minor · *not adversarially verified*  
  *Location:* Theorem 5.4(iv); Table 6 row 4 (pp. 28–29; Appendix B.2)  
  Row 4 'S_k or S_5^m: PSPACE/NP-complete' is ambiguous. PSPACE-hardness for S_5^m is unsupported: Jerrum 1985 concerns permutation groups of growing degree, and no embedding into powers of S_5 is argued. NP-completeness on layered DAGs is true but only asserted (a valid route is X3C → subset-product in Z_5^m). The essential binary encoding of the length bound appears only in the proof; unary ℓ is in NP, and with no bound a single-vertex instance is subgroup membership, in P. 'Forbids poly-head solution' holds only conditionally (P ≠ NP / PSPACE).
- E-m02 · minor · *not adversarially verified*  
  *Location:* Theorem 5.4(ii); Table 6 rows 1–2  
  The 'exact pigeonhole trade-off' is a model-specific counting bound, not a complexity lower bound: a |G|-bit reachable-set indicator per vertex (BFS on V×G) solves every instance in one pass. 'Empirically tight' rests on a single example, and no ⌈K_hom/K_m⌉-pass algorithm is given. 'Both local mechanisms solve all instances' is overstated, since Table 6 limits KL-Fracture to K_m = 1. §5 says 'cosets' where §4 defines group elements.
- E-m03 · minor · *not adversarially verified*  
  *Location:* Theorem 5.2(b); Appendix B.1 latch argument (p. 67)  
  Schmitt re-arm slip. Re-arming needs η_tail·a_peak < θ_lo, but the hypothesis η_tail < θ_lo/θ_hi implies this only if a_peak ≤ θ_hi, whereas triggering requires a_peak ≥ θ_hi. Example: θ_lo = 0.2, θ_hi = 0.5, a_peak = 1, η = 0.396 satisfies the hypothesis but never re-arms.
- E-m04 · minor · *not adversarially verified*  
  *Location:* Theorem 5.2(a); eq. (B.1); verification run  
  Gauge fixing silently requires a zero on-site gyroscopic term Ω^gyro in the sig sector (omitted from (B.1)) and a positive peak a_i(t_peak) > 0; a negative peak flips the direction. The 7-node test chain is a tree, so the non-tree flat-holonomy case is untested. Products of exact signed permutation matrices are computed exactly in floating point, so the Ω(log N) precision requirement applies only to noisy implementations, and the claimed separation is modest.
- E-m05 · minor · *not adversarially verified*  
  *Location:* §5.1 opening paragraph (p. 27)  
  Calls S_5 (order 120) the minimal non-solvable group; it is A_5 (order 60). Also, NC¹-hardness is about parallel depth, so sequential O(1)-state S_5 tracking is trivial for any DFA with ≥ 120 states. The substantive Regime-A claim is constant-precision robustness, which the Prior-Art paragraph concedes.
- E-m06 · minor · *not adversarially verified*  
  *Location:* Table 5 row B1 (p. 27)  
  Advertises 'shortest-path', but Theorem 5.6 guarantees only valid cycle-free paths. The paper's own data show 2/5 mazes at 1.023× BFS (reader: 1.3–2.8 % longer on braided mazes, caused by degree-dependent junction delays).
- E-m07 · minor · *not adversarially verified*  
  *Location:* Proposition 5.5 (p. 29; Appendix B.3)  
  'Complete FP64 underflow' is overstated: 1.26e−318 is representable as an FP64 subnormal (min ≈ 4.9e−324) unless flush-to-zero is used. The lead-in also indicts harmonic (α = 0) models, which the proposition does not cover (r(0) = 1, linear profile).
- E-m08 · minor · *not adversarially verified*  
  *Location:* Theorem 5.7(iii); Appendix B.3 (p. 69)  
  With soft Higgs, ‖φ‖ > 1 makes clause factors negative, so E_cell^(3) is not bounded below by 0 and satisfying assignments are not exact critical points (minimum ≈ −κ²/(16λ); −0.0148 for κ = 1, λ = 4). 'Identically zero on all 7 SAT assignments / exact +1 on UNSAT' therefore holds only on binary configurations. Soundness survives because R_task(ŷ) = 0 checks the rounded assignment.
- E-m09 · minor · *not adversarially verified*  
  *Location:* Theorem 5.7 numerical evidence (p. 30)  
  It is not stated whether the n = 20, α = 4.25 instances were filtered for satisfiability; a sizeable fraction is UNSAT at this ratio, so the one unsolved instance may be UNSAT. n = 20 is brute-forceable (2^20), and only the penalty formulations are compared, under a single relaxation dynamics.
- E-m10 · minor · *not adversarially verified*  
  *Location:* Theorem 5.7(ii) planar clause  
  Planarity guarantees an odd face of the instance graph, but that face is an elementary lattice plaquette only if the instance graph is the full lattice. 'E_s vanishes iff SAT' holds on the binary embedding; without Higgs, φ ≡ 0 also gives E_s = 0.
- E-m11 · minor · *not adversarially verified*  
  *Location:* Theorem 5.9 (pp. 30–31; Appendix B.4)  
  The apex choke Ω(N/d_0) applies only to tree routing through the apex. MH-FatRG improves total bisection only by a factor ½·log₂L over constant-d (4× at L = 256); the √N bottleneck of the 2D base remains. 'Zero apex choke' is bought with an apex node of width √N·d_0. The O(N·d_0·d_h) storage claim is not reconciled with §7.3 Gate A's O(N log N · d·d_h²).
- E-m12 · minor · *not adversarially verified*  
  *Location:* Theorem 5.10 framing and JL clause (p. 31; Appendix B.4)  
  'Apples-to-apples' is questionable. The demand is one round of sparse message passing, while the Transformer column prices dense, content-dependent all-pairs mixing; a sparse baseline costs O(|E|·d_0). 4D-CTF is charged for wires/bisection, attention only for arithmetic. The 'uniform 3D cubic 4D-CTF' is not the 2D-base pyramid of Definition 5.1. The JL bound gives d_z ≳ M_act(z)·log(N/δ); the claimed 'necessity proof' for d_z = d_0·2^z needs M_act ∝ 2^z, which is not argued.
- E-m13 · minor · *not adversarially verified*  
  *Location:* Theorem 5.11 (pp. 31–32; Appendix B.4)  
  (1) The passband bound √(4c²·w_max·Δ_max/m) is a factor √2 looser than Prop 3.2 implies, and it is not derived. (2) '≈3M²/8 ordered' collisions is the unordered (Babcock) count; the ordered count is ≈3M²/4. (3) 'Exact SINDR' is stated with Θ. (4) Measured polarization gains (+8.2 dB at d = 6, +14.6 dB at d = 16) deviate from the claimed +10·log10(d) law (+7.78, +12.04). (5) The 11.1× span is the greedy Mian–Chowla sequence, not an optimal Golomb ruler (length 85). (6) The sweeps do not report d or λ.
- E-m14 · minor · *not adversarially verified*  
  *Location:* Theorem 5.6 numerical setup (p. 30)  
  Mass m, time step and integrator are not reported. h_bias = 1.42 is 92 % of the spinodal value 1.5396, so the metastable well depth V(s_0) − V(s_−) is only ≈ 0.021: robust deterministically, fragile under noise. The first inequality of (5.2) is redundant, being implied by the second at s_0.
- E-m15 · cosmetic · *not adversarially verified*  
  *Location:* Typst rendering throughout §5.1–5.2 and Appendix B.1–B.4  
  Systematic glitches, each interpreted as intended: (1) Every enumerated list begins with an empty first item, so statements label parts (ii)–(iv) while proofs use (i)–(iii). (2) Slash precedence renders x/log N as a fraction over 'log' times N. In B.4, Ω(B_vec(N)/Cut^vec) renders as B_vec times N/Cut^vec, which read literally gives N^{4/3} and contradicts Table 7. (3) φ(s)/φ(t) and a_i(t) are garbled. (4) The fractions 1,056/1,056 and 5,608/5,608 are garbled.
- E-m16 · cosmetic · *not adversarially verified*  
  *Location:* Definition 5.1 vs Proposition 3.2 and §5.2  
  V_Ω < 4N/3 drops Prop 3.2's O(L) term (exact (4N−1)/3 only for dyadic L). 'Volume-Matched RG scaling' (w, m ∝ 4^z) and the MH-FatRG width law d_z = d_0·2^z are both invoked without saying how they coexist.
- E-m17 · cosmetic · *not adversarially verified*  
  *Location:* Theorem 5.11(ii) statement vs proof  
  The statement's TDM rate W·d·½·log₂(1+SNR) and the proof's (W·d/4π)·log₂(1+SNR) differ by the 2π rad/s-vs-Hz factor. The paper calls this 'up to constants'.

## Reader F

*Scope:* F — §5.3–5.4 (pp. 32–35: language/Dyck stack, gauge-fiber binding, variational CLS free energy F_CH, Higgs anti-blurring, E5 NAG-Maze six-way separation) + Appendix B.5 proofs (pp. 71–73)  
*Long-form notes:* `reader-notes/` (file starting with `F_`)

- **F26** · critical · verdict: **confirmed** (V7_language_cls_e5)  
  *Location:* Theorem 5.18 / Table 8 (p. 34)  
  No proof anywhere: no sketch, no appendix entry, never cited elsewhere. The 'provable' bottlenecks are one-line assertions. The Transformer row relies on TC⁰ ≠ NC¹, an open conjecture printed as 'TC⁰ ⊊ NC¹'. TRM, AKOrN and CTM rows are feature absences, not lower bounds. The DeltaProduct row is a state-size counting argument: 4D-CTF state scales as L² while only parameters are matched. Its b = Ω(log N) is unproven, since exact integer transposition reflections need O(1) bits. No baseline or integrated E5 run exists; Gate 1 (Table 13) lists the comparison as future work, at matched FLOPs.
- **F27** · major · verdict: **partially confirmed** (V1_framing_claims)  
  *Location:* Table 8 vs Table 1 (pp. 8, 34–35)  
  Direct inconsistencies. TRM size extrapolation is 'Fixed grid' in Table 1 but 'Yes' in Table 8. S5 tracking for AKOrN, CTM and EBT is 'Unproven' in Table 1 but 'Fails' in Table 8. ATLAS is dropped.
- **F28** · major · verdict: **partially confirmed** (V7_language_cls_e5)  
  *Location:* Theorem 5.15 (pp. 33–34; B.5 p. 72–73)  
  The math is correct but standard (Mexican hat; Bohr–van Leeuwen Gibbs invariance). The advertised calibrated multimodal sampling does not follow. p_data never enters the proof. The vacuum is a sphere or ±r_* u_min, not the modes u_m. A T→0 quench concentrates on global minima and loses the weights π_m. 'Mean = 0' presumes balanced modes. In the coupled field the origin is a saddle, not a maximum.
- **F29** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Theorem 5.14(iv) proof (B.5 p. 72)  
  'Unconditional' lock is overstated. The max-principle step assumes the Slot-1 residual vanishes, which requires Slot-1 parents to have no mass or horizontal strain. Hypotheses allow α^mem ≥ 0, and Thm 3.7(3) has coarse horizontal links for both slots. My toy counterexample exceeds the bound by 5–8%. The underdamped case uses an undefined F_CH^lock sublevel set. The result inherits Thm 3.14's coordinate-plane-only lock, with (3.27) open.
- **F30** · major · verdict: **confirmed** (V7_language_cls_e5)  
  *Location:* Theorem 5.12(iii) (p. 32; B.5 p. 71)  
  The proof is an abstract shift-register/pushdown algorithm. Exact chiral-gate shifts on the field are asserted, not derived. Unbounded depth needs an idealized external LIFO that F_CH does not model: read-only in RELAX, comp-only coupling, finite M_ep, no LIFO addressing, finite-precision keys. Gate 2 lists 'Dyck spill via F_CH' as future.
- **F31** · major · verdict: **confirmed** (V7_language_cls_e5)  
  *Location:* Proposition 5.13 (p. 32; B.5 p. 71)  
  GFRB's zero crosstalk is a tautology of orthogonal localist codes. The HRR comparison ignores storage: O(M²) entries vs O(M log(M/δ)). Ten entities need SO(11), outside the locked d_m ∈ {4,6,8}. The 'transitive relational QA' task and the HRR swap protocol are undefined. HRR error rates match a one-shot static-crosstalk model (my check), so the 250 swaps do not appear to drive them.
- **F32** · major · verdict: **confirmed** (V7_language_cls_e5)  
  *Location:* §5.4 NAG-Maze definition (p. 34)  
  Under-specified for implementation. Missing: maze/portal/gate generators, how stream tokens update gates, query distribution, k values, metrics, product-order convention, and whether 'path' means walk (NL) or simple path (NP-complete per Thm 5.4). E1–E4 are never defined anywhere. No integrated 45×45, 2,048-token E5 run of 4D-CTF is reported, and 'trained on L=15' is not demonstrated for 4D-CTF.
- F-m01 · minor · *not adversarially verified*  
  *Location:* Theorem 5.14(iii) proof (B.5 p. 72)  
  'Compact sublevel sets' is false in logit coordinates (q_e, q_h), because the KL gate energies are bounded as logits → ±∞. '$L_{\rm cort}\ge0$' is unjustified (E_mc and the cubic E_cell can be negative). It holds in closed gate coordinates.
- F-m02 · minor · *not adversarially verified*  
  *Location:* Remark 5.16 (p. 34)  
  The necessity claim ('requires either…or…') is not proved. A skew G on a 1-D velocity is zero, so the '1D Kramers' test must be at least 2-D, and its setup is unstated. 3.04 vs 2.81 switches are given without error bars. The 4-mode energy is unspecified. '100% EBT/MSE blur' holds by definition.
- F-m03 · minor · *not adversarially verified*  
  *Location:* Remark 5.16 vs Table 12 (pp. 34, 47)  
  Blur range is 0.00–0.08% in the remark but 0.00–0.07% in the ledger.
- F-m04 · minor · *not adversarially verified*  
  *Location:* Remark 5.17 (p. 34)  
  The K_crit formula is garbled and not derived. N_cort is undefined. |𝒱| reuses the vertex-set symbol. The r d_0 log N retrieval cost assumes a sparse index, but F_CH's softmax is dense, costing Θ(M_ep d). The paper has no language experiments.
- F-m05 · minor · *not adversarially verified*  
  *Location:* Sleep replay numbers (p. 33)  
  ‖U^base − U*‖_F = 8.97e-15 (machine-exact) alongside residual autonomous MSE 1.1e-5; the source of the residual is unexplained.
- F-m06 · minor · *not adversarially verified*  
  *Location:* Theorem 5.12 statement/proof (pp. 32, 71)  
  The covering-number route is unnecessary and its constant hides a log d factor. 'Transformers requiring Ω(D) layers or O(log N) precision' misreads Yao et al.'s constructions (upper bounds) as lower bounds. Accept and empty-POP rules are omitted.
- F-m07 · minor · *not adversarially verified*  
  *Location:* B.4 JL argument used by Prop 5.13 (p. 70) and Prop 5.13 proof (p. 71)  
  The union bound gives 'if', not 'iff'. The proof mixes the exact HRR inverse ('exact unit signal') with the approximate-inverse variance 1/d. Crosstalk products are sub-exponential, not sub-Gaussian.
- F-m08 · minor · *not adversarially verified*  
  *Location:* Theorem 5.14 numerical verification (p. 33)  
  'Global coercivity' is checked at four points on one ray; the values equal exactly t²/2 − t + 0.884. The 100× spike test mostly verifies tanh saturation, which is built into E_mc.
- F-m09 · minor · *not adversarially verified*  
  *Location:* §5.3 objects (pp. 32–34)  
  Ω_buf is defined but never used. R_obs and R_curv have no general formulas. k̄ and v̄ in J_hipp are undefined. W_mc dimensions and K_c heads are unclear (√d_c vs √(K_c d_c)).
- F-m10 · cosmetic · *not adversarially verified*  
  *Location:* Rendering (pp. 32–34, 71–72)  
  Empty list items '(i)' in Thms 5.12 and 5.14; proof parts are offset by one. Fraction glitches: d²/log k, d/log(M/δ), 2^z/log(N_ent/δ), K_crit. r_* = sqrt(1 − λ_min(A_i)/λ_i) is garbled. Subscripts in J_hipp are captured; '−η_h²(…)' should be −η_h(∂F)².
- F-m11 · cosmetic · *not adversarially verified*  
  *Location:* Notation (range-wide)  
  Overloaded symbols: v_ℓ (ribbon cell, episodic value; v_i velocity); π (path, Gibbs density, mixture weights); M (bindings, mass matrix, M_ep); D (Dyck depth, CTM neurons); g (gyro strength, g_req, g_h); L (lattice side, Lyapunov functional); k (Dyck types, S_k, keys k_ℓ).

## Reader G

*Scope:* G: §6.1–6.2 (pp. 35–41) — Riemannian Generalized Equilibrium Propagation on SO(d) with gyroscopic forces, and end-to-end WRITE trainability — with Appendix proofs C.1–C.7 (pp. 73–78)  
*Long-form notes:* `reader-notes/` (file starting with `G_`)

- **G33** · major · verdict: **confirmed** (V3_memory_lock_chain)  
  *Location:* Thm 6.8 proof sketch (p. 40) and C.7 Part 2 (p. 78)  
  The sketch claims 'strict convexity of E_disc^mem inside the π/4 geodesic ball', which is false. Along a coordinate-plane geodesic V(θ) = (μ/4)sin²2θ, so V'' = 2μcos4θ < 0 for θ ∈ (π/8, π/4); I checked this numerically. The appendix instead relies on the 'π/4 contraction basin established in Section 3'. §3 proves that basin only along coordinate planes, and Thm 3.14 Part 4 calls the oblique/multi-plane case an open problem. The 'uniform O(1) error for arbitrarily long streams' therefore rests on an unproven assumption. It also omits Thm 3.15's regeneration-time condition (3.29).
- **G34** · major · verdict: **partially confirmed** (V8_learning)  
  *Location:* Thm 6.2 R1 (p. 36, C.2 p. 74) feeding Thm 6.3 hypotheses  
  'Dimension-independent gauge-valley curvature λ_gauge' is a per-edge quantity. Long-wavelength gauge-compensated twists become soft modes whose global Hessian eigenvalue scales with the graph spectral gap. My 1D chain check (d=3, one pinned vertex) gives per-edge curvature exactly 0.5714, but global λ_min falls from 0.133 to 0.0004 as V goes from 2 to 64 (≈V^{-1.8}). The λ_min in Thm 6.3, the admissible |β| < λ_min/L_2, and R-GEP conditioning are therefore not size-independent. The paper never bounds the global gap.
- **G35** · major · verdict: **partially confirmed** (V8_learning)  
  *Location:* Thm 6.2 Part 1 statement vs proof (p. 36, C.2)  
  The kernel formula (6.5) needs two hypotheses the statement omits. First, a simply connected complex (trivial H¹): the proof says so in parentheses, and nontrivial π₁ adds flat-holonomy moduli, which §3.3 itself uses for continuous memory. Second, β_comp > 0 on every plaquette (single-sector model); for sig/mem with β = 0, each edge would add C(d−1,2) kernel directions.
- G-m01 · minor · *not adversarially verified*  
  *Location:* (6.17), p. 39 / C.6 p. 78  
  The middle inequality (1/√d)‖T_L‖^{t−1}‖T_R‖_{2→2}^{L−t} ≤ ‖T_L‖^{t−1}‖T_R‖_{F→F}^{L−t} is unjustified: the cited ‖T_R‖_{2→2} ≤ √d‖T_R‖_{F→F} gives the wrong power. It is also false in general: in my S_5↪SO(6) example ‖T_R‖_{2→2} ≥ 0.331 > 0.282 = ‖T_R‖_{F→F}, and at L=8, t=1 the inequality fails. The final O(ρ_mix^{L−1}) bound holds via the separate Frobenius chain.
- G-m02 · minor · *not adversarially verified*  
  *Location:* Thm 6.6 final sentence and framing  
  'Single-batch gradient variance stays Θ(1)' and SNR_L = O(ρ_mix^{2(L−1)}) are asserted without proof; only an O(1) upper bound on the per-sample gradient is immediate. Non-Abelianness and Haar measure are never used: (6.16) holds for any group and any iid token law. ρ_mix ≤ 1 always holds, while ρ_mix < 1 is an empirical property of the initialization.
- G-m03 · minor · *not adversarially verified*  
  *Location:* Thm 6.3 hypotheses and C.3  
  The O(β²) bias needs F ∈ C⁴; the statement assumes C³, which gives only o(β), and the proof itself notes C³ of x* needs C⁴ of F. Weyl plus a local IFT do not establish the claimed range 'for all |β| < λ_min/L_2'. The 'staple trace contrast' term of (6.9) is never written out.
- G-m04 · minor · *not adversarially verified*  
  *Location:* Thm 6.4 Part 3 (p. 38) and C.4  
  The stratified hybrid-damping formula Re μ_slow ≈ −γ̃_1/2 − κ̃²γ̃_0/(2(γ̃_0²+κ̃²)) is asserted without derivation. Its κ̃→∞ limit (γ̃_0+γ̃_1)/2 violates the trace cap (γ̃_0+γ̃_1)/4 of a two-mode system. My check: exact 0.230 vs formula 0.191 at κ̃ = √(γ̃_0γ̃_1); maximum acceleration 5.5×. Monotonicity is unproven, though true in commuting 2D blocks. (6.11) is a design rule, and Pe_gyro is defined differently in Remark 3.18 (‖G‖_op/‖Γ‖_op).
- G-m05 · minor · *not adversarially verified*  
  *Location:* Thm 6.5 Part 1 and C.5  
  For κ ≠ 0 the constant vector is generally not an eigenvector (G_chiral·1 ≠ 0); the Rayleigh quotient 1^TG1 = 0 is not enough. The 'zero-momentum spectral abscissa' is therefore well-defined only at κ = 0. (6.13) drops the (1+√α t) prefactor of the double pole. Echo/ISI claims are qualitative. γ = 1.20 is called 'heavy damping' although it is below the critical 2.0.
- G-m06 · minor · *not adversarially verified*  
  *Location:* Thm 6.8 Part 2 parenthetical (p. 40)  
  ‖R_θ − ρ(g)‖_F < 2sin(π/8) ≈ 0.765 is not equivalent to d_geo < π/8. A single-plane π/8 (22.5°) rotation has ‖R−I‖_F = 2√2 sin(π/16) = 0.552, with Frobenius geodesic length 0.555. The value 0.765 is the unit-vector chord for π/4, or ‖R−I‖_F for a ≈31.4° rotation.
- G-m07 · minor · *not adversarially verified*  
  *Location:* Thm 6.8 Part 2: Stage-Ia convergence and homotopy  
  Convergence of Stage Ia to R_θ(u_g) = ρ(g) is asserted; the MLP+Rodrigues problem is non-convex, and tr(ρ^TR) has saddles on SO(d). Table 9 shows only 118/120 inside π/8 at the end of Stage Ia. 'Without crossing any saddle' is not argued beyond basin containment, and §3 Remark 3.13 records degenerate Householder saddles at d=6.
- G-m08 · minor · *not adversarially verified*  
  *Location:* Thm 6.8 Part 1  
  (6.18) is exact only at the fixed points P ∈ B^+. At written states U ≠ P inside the basin the snap Jacobian is not isotropic, so the 'directionally unbiased STE inside the basin' holds only to first order in the distance to P.
- G-m09 · minor · *not adversarially verified*  
  *Location:* Thm 6.8 Part 3 / C.7 Part 3  
  The 'segment-reversible' Revolve scheme is ambiguous. If states within a segment are reconstructed by reversal, gradients carry up to δ_tol error (not 'exact'; amplification bounded, not zero). If they are recomputed forward, tying K_rev to T_rev is unnecessary. The recomputation bound r ≤ ⌈log₂(S/C)⌉ + 1 is not the standard binomial (Griewank) count and is not derived. ‖e^{(h/2)M^{-1}Γ}‖^{2N} = exp((γ_max/m_min)T) is exact only for commuting diagonal M, Γ. The '≈ 9.2' FP32 constant does not match 9.03 (ε = 2^{-23}) or 9.73 (u = 2^{-24}).
- G-m10 · minor · *not adversarially verified*  
  *Location:* p. 40 verification text  
  The damped Revolve adjoint's 1.58e-9 relative error is below FP32 unit roundoff (so it must be FP64) but is compared with an FP32 naive-reversal blowup of 13.72. The comparison mixes precisions.
- G-m11 · minor · *not adversarially verified*  
  *Location:* Table 9 (pp. 40–41)  
  Uncontrolled single run with no seeds or variance. Epoch budgets are not matched (baseline 220 vs curriculum 520, possibly cumulative). 'Max Angle Err' and ‖ΔU‖_F are not defined. η_U is unstated, so the [0.5,1.5] snap window cannot be checked; with η_U = 1 the training snap gives 1.92 and inference 4.8. Orthogonal T_in, T_out make the '6-probe' loss full-matrix supervision, so Stage Ia is direct per-token regression. The ablation's 'fails at step 1' is near-definitional.
- G-m12 · minor · *not adversarially verified*  
  *Location:* Remark 6.7  
  'Equality holds only in the commuting case M_θ ∝ I': necessity is not proven, and commutation of M_θ^T with every R(g)^T suffices. Equality holds trivially for t−1 ∈ {0,1}, since T_L(I) = M_θ^T.
- G-m13 · minor · *not adversarially verified*  
  *Location:* Thm 6.2 Part 2 (dichotomy, R2)  
  The 'O(1) runaway drift along the gauge orbit' is a heuristic, correct in spirit by Morse–Bott perturbation but unproven. R2's quotient M/G is singular at x* because the stabilizer SO(d−1) is nontrivial, so a slice/orbifold description is needed. The pinning claim 'Hess ≻ 0 for arbitrary C² losses' is asserted, and Hess E does not depend on L anyway.
- G-m14 · minor · *not adversarially verified*  
  *Location:* (6.1), p. 35  
  The R-GEP state manifold omits U^mem, although §3's operational schedule says U^mem also evolves autonomously during RELAX. This is a scope ambiguity.
- G-m15 · cosmetic · *not adversarially verified*  
  *Location:* §6.1 citations  
  The centered/symmetric EP estimator with O(β²) bias (Laborieux et al. 2021, Frontiers in Neuroscience) is the direct Euclidean precedent of (6.7) and is not cited. Thm 6.4 Part 1 is the classical Kelvin–Tait–Chetaev theorem, which is not named.
- G-m16 · cosmetic · *not adversarially verified*  
  *Location:* Typesetting (pp. 37–41, 77)  
  Rendering problems: 'm = u*M > 0' (missing u) in Thm 6.4; 'γ z/m(z)' for γ_z/m(z); softmax argument typeset as 'E_env t/τ_latch'; 'T_L/T_R plateau' typeset as a fraction; '2,000/2,000' typeset as '2, 000/2, 000'; the Remark 6.7 expectation bracket sits in the subscript; '|a 2|' in C.5; empty list items.

## Reader H

*Scope:* Reader H: §6.3–6.4 (pp. 41–46) + Appendix C.8–C.12 (pp. 78–82). Covers multi-well Boltzmann R-GEP (rare-split variance wall, score-covariance and Rao–Blackwellized estimators), Echo periodic-orbit EP, gauge-covariant RG with volume-matched multigrid, and zero-allreduce online AG-MG.  
*Long-form notes:* `reader-notes/` (file starting with `H_`)

- **H36** · major · verdict: **partially confirmed** (V5_multigrid_speedups)  
  *Location:* Thm 6.14 Part 3 / C.12 (pp. 45, 82); Table 11  
  The warm-start bound is claimed 'independent of system volume L²', but this requires an L-uniform spectral gap Δ_gap at λ_lo. For π-flux, the paper's own dispersion (Thm 4.5, Remark 4.7) puts the first excited level of A at δ+(2π/L)²/√2: 0.446, 0.204, 0.119, 0.080 for L=8, 12, 16, 20. That level crosses λ_lo=0.12 near L=16 and tends to δ as L grows. The only warm-start test (L=12) lies in the gapped regime. The main-text bound O(ln(ε_U/ε_tol)) silently drops Δ_gap. Over-QR speedups also decline with L (139.7→108.7→67.4×).
- **H37** · major · verdict: **confirmed** (V8_learning)  
  *Location:* Thm 6.10 Parts 1–2 / C.9 (pp. 41–42, 79)  
  Hidden normalizability assumption. The gate logits q∈ℝ^{|E|} enter E only through bounded σ(q) terms, so e^{−E/T} is not integrable in q: the 'Gibbs density' is an improper invariant measure and Z(θ)=∞ unless q is confined or treated as a parameter. Part 2 needs Z<∞. Separately, 'low-variance multi-well learning' removes the β-variance wall but not the exponential cost T_mix∝e^{ΔE_b/T} of obtaining equilibrium samples. The estimator also carries a 1/T² prefactor and an effective-sample-size penalty.
- H-m01 · minor · *not adversarially verified*  
  *Location:* Thm 6.9 / C.8 step 2 (pp. 41, 78–79)  
  The proof treats intra-basin fluctuations of grad_θE as O(β); at T>0 they are O(1). Δg also presumes grad_θE is constant on each basin; the fix is to use the conditional-mean jump and Jensen. In addition, p_split=c_split|β|+O(β²) need not be assumed. By the coupling inequality, every marginal-preserving coupling has p_split ≥ 2|β|(1/T)P₁P₂|E[L|B₁]−E[L|B₂]| + O(β³). The theorem is therefore stronger than stated, which also explains why reflection only changes constants.
- H-m02 · minor · *not adversarially verified*  
  *Location:* Thm 6.9 proof sketch (p. 41)  
  The sketch claims parallel transport is the identity, which is false. On bi-invariant SO(d) (∇_XY=½[X,Y]), Levi-Civita transport along U⁺exp(sΩ) is Ad_{exp(−sΩ/2)} in left-invariant coordinates, not the identity, for d≥3. The described mirror map still preserves the Brownian marginals, so the coupling is valid, but it is not literally the Kendall–Cranston coupling.
- H-m03 · minor · *not adversarially verified*  
  *Location:* Thm 6.10 Part 3 / C.9 (pp. 42, 79)  
  Several problems with Part 3: - 'O(T_ent)' mislabels the dropped term −½Cov_π(L, grad_θ ln det Hess), which is O(1) in T (only O(T) relative to the 1/T term). - Its vanishing needs equal grad_θ ln det Hess across basins, not merely equal determinants. - J_MAP≠J_T, so Regime B is biased for the finite-T risk by design. - Sampled basin frequencies are finite-T occupancies, not the Laplace weights π_k. - Laplace needs non-degenerate Hessians, but gauge zero modes exist (Thm 6.2).
- H-m04 · minor · *not adversarially verified*  
  *Location:* Table 10 (p. 42)  
  Problems with Table 10: - With 30 trials, the rows 1–2 'bias' (−0.60, −0.55) is only 1.6 and 1.4 standard errors, so it is not significant. CRN and Kendall–Cranston look unbiased but noisy, as Thm 6.9 predicts. - A single β cannot test the 1/|β| law. - The model (form of L, θ, the 'frustration') and the terms '1.2/40 splits' and 'matched chain budget' are undefined. - The 'exact' broadening factor E[U00|P1]² cannot be checked. - Row 4's 16.2× compares estimators of different targets.
- H-m05 · minor · *not adversarially verified*  
  *Location:* Thm 6.12 hypotheses (p. 43) / C.10  
  Problems with the hypotheses: (i) Requiring all |ρ_k|<1 excludes autonomous limit cycles (the lead-in's 'phase-locked Rayleigh–Higgs cycle'), which have a trivial multiplier of 1 and need a phase condition. (ii) The Γ=0 limit used in Part 1 violates the stability hypothesis (symplectic monodromy), so it needs a boundary-value solver rather than forward settling. (iii) Part 3 silently assumes non-resonance (𝒟₀ invertible) and a Q-independent orbit; C_PO is uncharacterized. (iv) Settling time grows ∝Q, and the 'passive' Echo still needs an open-loop actuator. (v) The paper's verification system is unspecified.
- H-m06 · minor · *not adversarially verified*  
  *Location:* Thm 6.13 (p. 44) / C.11 (pp. 80–82)  
  Problems with Thm 6.13: - Part 1 is unproved. Its constant-weight bounds are valid but loose: my numerics give 1D λ₂≈2/L and 2D λ₂≈7log₂L/L². - The stated cut conductance O(L^{D−1}) is O(1) in 1D, yet the printed 1D bound O(log L/L) needs a cut through all Z levels. - T_eq=Θ(log L) needs damping tuned to γ/m=2√λ₂. - Hybrid-cell preservation is asserted, not proved. - The per-child vertical weight differs by a factor b^D between (3.16) and C.11, and η⊥, w₀, τ₀ are never stated. The reported numbers correspond to a per-child weight of V_z·w₀/2. - Only the flat or pure-gauge case is covered.
- H-m07 · minor · *not adversarially verified*  
  *Location:* Thm 6.14 Part 1 (p. 45) vs C.12  
  The main text says Tier-1 'reduces bit-for-bit to the locked v1.0 cell E_RG^{⊥(P)}'. This is true only for the Slot-0 scaling-edge part of (3.16): Tier-1 has no Slot-1 Haar-wavelet term, and the appendix correctly says 'scaling-edge cell'. Exact covariance also requires the random initialization to be gauge-transformed; otherwise it holds only in distribution.
- H-m08 · minor · *not adversarially verified*  
  *Location:* Thm 6.14 Part 2 (p. 45); Table 11  
  The Pareto-frontier claims are empirical, apart from the rank argument for N_v=4<8. They are tested only at L≤20, with no error bars. §4 Remark 4.7 notes that cold Chebyshev setups resolving the π-flux low band at L=64 need polynomial degree O(L), so fixed-k_smooth=36 zero-allreduce scaling is not established.
- H-m09 · minor · *not adversarially verified*  
  *Location:* §6.4 warm-start experiment (p. 45) vs Table 11; abstract/Table 12  
  The 36-sweep cold rebuild at L=12 needs 96 iterations (20.5×), yet Table 11's cold builds with the same k_smooth=36 need only 14/18/29 iterations at L=8/16/20. The discrepancy is unexplained, and the method used is not stated. Separately, the headline '6–12-sweep recovery' merges two different experiments: 6 sweeps here (Mode II, L=12, 109.1×) and 8–12 sweeps in Remark 4.7 (Mode I, L=32, 84.3×).
- H-m10 · minor · *not adversarially verified*  
  *Location:* Thm 6.14 hypothesis (p. 45)  
  The self-tuned −λ₁ shift (Higgs vacuum ‖φ*‖²=1−c²λ₁/λ) relies on Thm 3.19's uniform-norm vacuum on vertex-transitive frustrated graphs. It does not cover the domain_wall and haar_glass rows of Table 11, and the paper does not say how λ₁ was obtained there 'with zero global eigensolver'. It also presupposes that the nonlinear Higgs field has already relaxed.
- H-m11 · minor · *not adversarially verified*  
  *Location:* §6.4 lead-in (p. 44)  
  The RG scaling claims (λ_z∝b^{+2} relevant; β_comp∝b^{−2}, boosted as b^{2z}) are tree-level engineering dimensions only, so 'genuine RG' is heuristic. E_s^⊥ and the acronym DNSD are never defined. Stationarity of 𝓡_z holds only for an isolated cell.
- H-m12 · minor · *not adversarially verified*  
  *Location:* Gate D1 and scaling paragraph (p. 46)  
  'λ_max<2/h' is the explicit-Euler CFL condition for first-order flows. For the paper's second-order (inertial) dynamics with leapfrog stepping, the condition is h√λ_max<2, i.e. λ_max<4/h². The claim Work_RELAX=O(N log N·d·d_h²) assumes O(log N) settling beyond the flat or pure-gauge scope of Thm 6.13 (frustrated or glassy sectors).
- H-m13 · cosmetic · *not adversarially verified*  
  *Location:* Table 11 haar_glass row; Remark 6.11; typesetting (C.9–C.10)  
  Minor presentation issues: - The haar_glass speedup is printed as 32.3×, but 2412/74 = 32.6×. - Remark 6.11's '1D' Lorentz forcing is literally ill-posed, since a 1×1 skew matrix is 0. - Typst numbered lists start with an empty '1.', so the logical Part 1 is printed as '2.'. - Superscripts are garbled, e.g. (M⁻¹Gv)^{T(Mv)}. - L̄ is overloaded (loss baseline vs period-averaged loss).
