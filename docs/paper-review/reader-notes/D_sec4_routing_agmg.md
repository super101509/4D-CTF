> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader D — §4: Non-Flat Multi-Path Selective Gauge Routing (Protocol 1B) and Adaptive Gauge Multigrid (AG-MG)

**Paper:** *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*, §4 (p. 19 bottom – p. 26 top), proofs in Appendix A.14–A.19 (pp. 62–66).
**Basis:** I read the page images (authoritative) for pp. 1, 9–11, 13, 18–27 and 61–66, and checked glyphs at 220 dpi where needed. The text extraction was used only for searching and cross-checks.
**My own numerical checks:** scripts and outputs are in `../reader-scripts/D_checks/` (see §4 of these notes).
**Convention:** "Paper claims" gives a faithful restatement. "Assessment" is my own evaluation.

---

## 0. Notation imported from other sections (needed to read §4)

| Object | Where defined | Content |
|---|---|---|
| Three-sector bundle | Def. 3.3 (p. 9–10) | Fiber $\mathbb R^{d_z}=\mathbb R^{d_{sig}}\oplus\bigoplus_{k=1}^{K_m}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_c}\mathbb R^{d_c}$. Links $U_{ij}=U_{ji}^T\in G_z=SO(d_{sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$. Here $d_m=6$, used for the multiplicative embedding $\rho:S_5\hookrightarrow SO(6)$. Protocol 1B uses the $K_m$ **mem heads** as $K_m$ "slots" per vertex. |
| $\rho$ | A.14, Thm 5.2 | $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\operatorname{sgn}\sigma)\in SO(6)$, with $P_\sigma$ the $5\times5$ permutation matrix. |
| $B_d^+$ | Thm 3.11 / Lemma 3.12 (p. 14–15) | $B_d^+:=\{P\in SO(d):P_{ab}\in\{0,\pm1\}\}$, the signed permutations with $\det=+1$. $\lvert B_d^+\rvert=2^{d-1}d!$, so $\lvert B_6^+\rvert=23{,}040$, and $\rho(S_5)\subset B_6^+$. |
| $V_{disc}$, "Snap" | Lemma 3.12, Thm 3.15, Thm 6.8 | $V_{disc}(U)=\frac{\mu_{disc}}4\big(d-\sum_{a,b}U_{ab}^4\big)\ge 0$, with $V_{disc}=0\iff U\in B_d^+$. "$\mathrm{Snap}_{V_{disc}}$" in Algorithm 1 is the finite-time Riemannian-gradient regeneration on $V_{disc}$ (Thm 6.8's "isotropic snap"). **§4 gives no operational definition** (number of steps, step size). |
| KL gate | (3.4), (3.10) | $w_e=w_{min}+\Delta w\,\tilde w_e$, $\tilde w_e=\sigma(q_e)\in(0,1)$, $\Delta w=w_{max}-w_{min}$. $E_{gate}=\sum_e\mu_w D_{KL}(\tilde w_e\Vert \tilde w^{base}_e)$, with $D_{KL}(p\Vert p_0)=p\ln\frac p{p_0}+(1-p)\ln\frac{1-p}{1-p_0}$. §4 uses one uniform prior $\tilde w_0$. |
| Hybrid MH-FatRG cell | Thm 3.7, eq. (3.16) (p. 13) | $E_{RG}^{\perp(P)}=\frac{c^2}{2}\frac{w_\perp(z)}{4}\sum_{c\in ch(P)}\Vert\phi_P^{(0)}-U^{(0)}_{P,c}\phi_c\Vert_2^2+\frac{c^2}{2}w_\perp(z)\big\Vert\phi_P^{(1)}-\tfrac14\sum_c\varepsilon_cU^{(1)}_{P,c}\phi_c\big\Vert_2^2$. Haar signs $\varepsilon_c\in\{\pm1\}$ with $\sum_c\varepsilon_c=0$. The second residual is called $r_P^{(1)}$. |
| Higgs vacuum on frustrated graphs | Thm 3.19 (p. 18) | $\Vert\phi_i^*\Vert^2=1-c^2\lambda_{min}(-\Delta_U)/\lambda$, which requires a uniform-norm ground mode. |
| KL-gate equilibrium | Prop. 3.20(3), eq. (3.35) | $\tilde w^*_{ij}=\sigma\big(q^{base}_{ij}-\frac{c^2\Delta w}{2\mu_w}\Vert\phi_i-U_{ij}\phi_j\Vert^2\big)$. |
| Pyramid | §3.1 | $b_{rg}=2$ dyadic pyramid with depth $Z$. Max degree is $\le 9$ on the full complex and 4 on a planar grid ($\Delta_{max}$). |

---

## 1. Opening of §4 (p. 19)

**Paper claims.** The locked v1.0 architecture (§3) handles single-path non-Abelian state tracking and flat-bundle $O(\log L)$ preconditioning. On curved or strongly frustrated bundles it leaves two obstacles:
- **(i) multi-path selective gauge routing:** several $s\to t$ corridors carry distinct non-Abelian holonomies, and some are shorter invalid decoys.
- **(ii) multigrid collapse:** static block-spin coarsening cancels destructively on strongly frustrated fields, such as uniform π-flux $H_p=-I_{d_h}$ or rough SO($d_h$) gauge glasses.

Both are resolved "conservatively within the locked v1.0 fiber bundle", alongside sharp complexity limits and "physical hard walls".

---

## 2. §4.1 Multi-path non-flat selective gauge routing (pp. 19–22)

### 2.0 Setting, Torture Test 1, and the two naive failures (p. 19–20)

- Path holonomy: $P_\gamma:=\prod_{e\in\gamma}U_e\in\rho(S_5)\subset SO(6)$. Target: $g_{req}\in\rho(S_5)$.
- **Torture Test 1:** 15 vertices, $s=0$, $t=1$, and three open corridors:
  - $C$: shorter invalid decoy, $L_C=4$, $P_C=\rho((01)(23))\ne g_{req}$;
  - $A$: valid, $L_A=6$, $P_A=\rho((01234))=g_{req}$;
  - $B$: equal-length invalid decoy, $L_B=6$, $P_B=P_A^2\ne g_{req}$.
  - The vertex count checks: $2+3+5+5=15$.
- **Derived (my check, `check_s5.py`):**
  - $P_C^{-1}g_{req}$ is a 3-cycle, so $\mathcal M(P_C,g_{req})=\tfrac12$ (the *maximally resonant* decoy, as Table 3 says) and $\Delta_C^2=6$.
  - $P_B^{-1}g_{req}$ is a 5-cycle, so $\mathcal M=\tfrac16$ and $\Delta_B^2=10$.
  - Strain density $\Delta^2/L^2$: $C$ has $0.375$, $B$ has $0.278$, and $A$ has $0$.
- **Naive failure (2):** a scalar shortest-path wavefront ignores $U_e$ and latches the shorter decoy $C$ (100 % failure).
- **Naive failure (3):** linear parallel transport of a 6-probe frame $\Phi_s=I_6$ into an absorbing sink at $t$ gives a convex superposition $\Phi_t\propto\alpha P_A+\beta P_B+\gamma P_C\notin SO(6)$:
  - singular values $[0.538,0.538,0.459,0.370,0.267,0.177]$;
  - orthogonality defect $\Vert\Phi_{t,norm}^T\Phi_{t,norm}-I_6\Vert_F=1.4334$ (1.6116 "in an independent audit variant");
  - polar-projected mismatch $\Vert\Phi_{t,norm}-g_{req}\Vert_F=2.0496$.
- **Assessment.**
  - The paper does not give $\alpha,\beta,\gamma$ or the normalization.
  - The defect 1.4334 is consistent with the listed singular values only if $\Phi_{t,norm}$ is rescaled to $\Vert\cdot\Vert_F=\sqrt6$; I get 1.431 under that rescaling.
  - With the natural guess of conductance weights $1/L_\gamma$, I get singular values $[0.583,0.583,0.459,0.345,0.257,0.143]$ and defect 1.68. The figure is qualitatively the same but not reproducible exactly.
  - The list prints an empty "1." item (cosmetic).

### 2.1 Lemma 4.1 (Exact $S_5\hookrightarrow SO(6)$ Spectral Resonance Gap), p. 20; proof A.14 (p. 62–63)

**(a) Statement.** For orthogonal frames $P,Q\in SO(6)$, define the "strictly local-gauge-invariant normalized Frobenius resonance"
$$\mathcal M(P,Q):=\tfrac16\operatorname{tr}(P^TQ)=1-\tfrac1{12}\Vert P-Q\Vert_F^2\in[-1,1].$$
Over the 120 elements of $\rho(S_5)$:
$$\max_{g\neq h\in\rho(S_5)}\mathcal M(g,h)=+\tfrac12\quad\text{and}\quad\min_{g\neq h\in\rho(S_5)}\Vert g-h\Vert_F^2=6, \tag{4.1}$$
attained exactly when $g^{-1}h$ is a 3-cycle $\rho((abc))$.

*Rendering note:* in the page image, the left "max" and the right "$\Vert g-h\Vert_F^2=6$" of (4.1) are clipped at the margins. I reconstructed them from A.14, whose last line is "$\min_{g\neq h}\Vert g-h\Vert_F^2=12(1-\tfrac12)=6$". This is cosmetic.

**(b) Meaning and role.**
- Identical frames have resonance 1. Distinct $S_5$ elements have resonance $\le 1/2$.
- So any threshold in $(1/2,1)$ gives an *exact* frame-equality test that only needs a local trace. The paper uses the midpoint $\tau_{match}=0.75$.
- The test equals $\Vert P-Q\Vert_F^2<3$, while distinct elements are at distance$^2$ at least 6.
- This is (i) the mutual-exclusion / duplicate test in Algorithm 1, and (ii) the lower bound $\Delta^2\ge 6$ for invalid corridors in Theorem 4.2.

**(c) Proof (A.14).**
1. Bi-invariance of the trace lets us set $h=I_6$: $\mathcal M(g,h)=\frac16\operatorname{tr}(h')$ with $h'=g^{-1}h$.
2. $\operatorname{tr}\rho(\sigma)=f(\sigma)+\operatorname{sgn}(\sigma)$, where $f$ is the number of fixed points.
3. Enumerate the six non-identity cycle types:

| Cycle type | $f(\sigma)$ | sgn | $\operatorname{tr}\rho(\sigma)$ | $\mathcal M(\rho(\sigma),I_6)$ |
|---|---|---|---|---|
| 2-cycle $(ab)$ | 3 | −1 | 2 | +1/3 |
| 3-cycle $(abc)$ | 2 | +1 | 3 | **+1/2** |
| double transposition $(ab)(cd)$ | 1 | +1 | 2 | +1/3 |
| 4-cycle $(abcd)$ | 1 | −1 | 0 | 0 |
| 5-cycle $(abcde)$ | 0 | +1 | 1 | +1/6 |
| $(2,3)$-cycle $(ab)(cde)$ | 0 | −1 | −1 | −1/6 |

So the maximum is $1/2$, reached only on 3-cycles, and the minimum distance$^2$ is $12(1-\tfrac12)=6$.

**(d) Rigor.**
- Complete: it is a finite enumeration.
- It is an elementary character computation: the character of the 6-dimensional representation $\pi\oplus\operatorname{sgn}$ ($\pi$ = permutation representation), evaluated on conjugacy classes. "Spectral resonance gap" is a new name for a character-table fact.
- "Local-gauge-invariant" here means invariance under the *simultaneous* map $P\mapsto gP$, $Q\mapsto gQ$ (frames at the same vertex), and also under right multiplication.

**(e) Numerical evidence.**
- Paper: "Exhaustively verified across all 120 elements in FP64"; ledger (Table 12): "resonance gap 0.500".
- My re-check over all $120\times119$ ordered pairs: max $\mathcal M=0.5$, min $\Vert g-h\Vert_F^2=6$, and the class table above is reproduced exactly.
- Extra remark: for the whole of $B_6^+$, the maximum resonance between distinct elements is $2/3$ (e.g. a 90° rotation in one coordinate plane). That is still $<0.75$, so $\tau_{match}=0.75$ also works for Thm 4.3's hypothesis "any finite subgroup $G\subset B^+_{d_m}$".

### 2.2 Mechanism 1A and Theorem 4.2 (Spinodal Elastic KL-Fracture for Single-Head Gauge-Pinned Corridors), p. 20–21; proof A.15 (p. 63)

**Mechanism 1A energy (4.2).** The "unmodified locked v1.0 energy" has three parts: horizontal strain, KL gate, and a matrix Higgs/orthogonality term. It acts on a single frame field $\Phi_i\in\mathbb R^{6\times6}$ pinned at $\Phi_s=I_6$ and $\Phi_t=g_{req}$:
$$E_{1A}(\Phi,q)=\frac{c^2}{2}\sum_{\{i,j\}\in\mathcal E}w_{ij}\Vert\Phi_j-U_{ji}\Phi_i\Vert_F^2+\mu_w\sum_{e\in\mathcal E}D_{KL}(\tilde w_e\Vert\tilde w_0)+\sum_{i\notin\{s,t\}}\frac\lambda4\Vert\Phi_i^T\Phi_i-I_6\Vert_F^2 .\tag{4.2}$$
The first term is $E_s$, the second $E^{comp}_{gate}$, and the third $V_{orth}$.

**(a) Statement (Theorem 4.2).** Take an open corridor $\gamma$ of length $L\ge2$ with pinned endpoints $\Phi_s=I_6$, $\Phi_t=g_{req}$, path holonomy $P_\gamma\in SO(6)$, and mismatch $\Delta^2:=\Vert P_\gamma-g_{req}\Vert_F^2$.
1. *(Item 1 is empty in the rendering.)*
2. **Exact series-resistor Schur complement.** For any positive $\{w_e\}_{e=1}^L$ and $\lambda=0$, minimizing $E_s$ over the interior frames $\Phi_1,\dots,\Phi_{L-1}$ gives
$$E_s^{min}(w_1,\dots,w_L)=\frac{c^2\Delta^2}{2\sum_{e=1}^Lw_e^{-1}}.\tag{4.3}$$
3. **Exact spinodal buckling threshold.** At any uniform conductance $w_e\equiv w_*=w_{min}+\Delta w\,\tilde w_*$, and along every mean-zero buckling mode $\sum_e\delta w_e=0$,
$$\delta^2\big(E_s^{min}+E_{gate}^{comp}\big)=\Big[\frac{\mu_w}{(\Delta w)^2\tilde w_*(1-\tilde w_*)}-\frac{c^2\Delta^2}{L^2w_*}\Big]\Vert\delta w\Vert_2^2 .\tag{4.4}$$
The intact corridor therefore loses linear stability and undergoes sharp elastic fracture (one edge $w_{e_*}\to w_{min}$) whenever
$$\mu_w<\mu_w^{spin}(\gamma):=\frac{c^2(\Delta w)^2\tilde w_*(1-\tilde w_*)}{w_*}\,\frac{\Delta^2}{L^2}.\tag{4.5}$$
4. **Inverse-$L^2$ decoy vulnerability and valid-path immunity.**
   - Since $\mu^{spin}_w\propto\Delta^2/L^2$, "shorter invalid decoys experience strictly higher per-edge strain and fracture first".
   - A valid corridor has $P_\gamma=g_{req}$, so $\Delta^2=0$ and $\mu^{spin}_w\equiv0$. It is "unconditionally stable for every $\mu_w>0$ with exact zero strain and exact interior orthogonality $\Phi_i\in SO(6)$".
   - Annealing $\mu_w$ below $\frac{c^2(\Delta w)^2\tilde w_0(1-\tilde w_0)}{w_0}\frac{6}{L_{max}^2}$ destabilizes every invalid $S_5$ corridor of length $\le L_{max}$.

**(b) Meaning, the mechanism, and why the architecture needs it.**
- A corridor is a chain of springs in series, clamped at both ends to mismatched frames. Gauge-fixing along the path turns it into a scalar-like series circuit.
- The relaxed strain energy is (mismatch)$^2$ × (series conductance $1/\sum w_e^{-1}$). This is a **concave, degree-1-homogeneous** function of the conductances.
- Redistributing conductance away from the uniform state lowers the stored energy. The curvature is $-c^2\Delta^2/(L^2w_*)$ per unit $\Vert\delta w\Vert^2$, a "softening" or localization tendency: the weakest link takes all the strain.
- The KL prior on the gate adds convex confinement $\mu_w/((\Delta w)^2\tilde w(1-\tilde w))$.
- As the prior weight $\mu_w$ is annealed down, the concave term wins first on the corridor with the largest strain density $\Delta^2/L^2$. The symmetric state then buckles and the instability localizes on one edge, whose gate collapses to $w_{min}$ and disconnects the decoy.
- Valid corridors carry no strain ($\Delta=0$), so they have no concave term and stay at the prior.
- Pinning **both** endpoints makes vertex-disjoint parallel corridors decouple exactly. That is why a single-corridor analysis covers Torture Test 1.
- Purpose: a *single-head* ($K_m=1$) selection mechanism inside the unmodified v1.0 energy that separates corridors by holonomy without superposition collapse.

**(c) Proof walkthrough (A.15).**
1. *Schur complement.*
   - Label the vertices $0=s,1,\dots,L=t$, with links $U_{e,e-1}\in SO(6)$.
   - Cumulative gauge: $g_0=I$ and $g_k=U_{k,k-1}\cdots U_{1,0}$, so $g_L=P_\gamma$.
   - With $\bar\Phi_k:=g_k^T\Phi_k$, each edge residual becomes $\Phi_k-U_{k,k-1}\Phi_{k-1}=g_k(\bar\Phi_k-\bar\Phi_{k-1})$.
   - The boundary values are $\bar\Phi_0=I_6$ and $\bar\Phi_L=P_\gamma^Tg_{req}$. Hence $E_s=\frac{c^2}2\sum_ew_e\Vert\bar\Phi_e-\bar\Phi_{e-1}\Vert_F^2$.
   - The increments $\delta_e$ sum to $P_\gamma^Tg_{req}-I_6$, whose squared norm is $\Vert g_{req}-P_\gamma\Vert_F^2=\Delta^2$.
   - Matrix Cauchy–Schwarz: $\Delta^2=\Vert\sum_ew_e^{-1/2}(w_e^{1/2}\delta_e)\Vert^2\le(\sum w_e^{-1})(\sum w_e\Vert\delta_e\Vert^2)$.
   - Equality holds at $\delta_e^*=\frac{w_e^{-1}}{\sum_kw_k^{-1}}(P_\gamma^Tg_{req}-I_6)$, which gives (4.3).
2. *Spinodal criterion.*
   - Let $S=\sum w_e^{-1}$ and $f=S^{-1}$. Then $\partial_ef=S^{-2}w_e^{-2}$ and $\partial_k\partial_ef=2S^{-3}w_e^{-2}w_k^{-2}-2S^{-2}w_e^{-3}\delta_{ek}$.
   - At $w_*$, $S=L/w_*$, so $\partial^2E_s^{min}/\partial w_k\partial w_e=\frac{c^2\Delta^2}{L^3w_*}-\frac{c^2\Delta^2}{L^2w_*}\delta_{ek}$.
   - The rank-1 term vanishes on $\sum\delta w_e=0$.
   - The gate term has $\partial^2E_{gate}/\partial w_e^2=\frac{\mu_w}{(\Delta w)^2}\frac1{\tilde w_*(1-\tilde w_*)}$.
   - Adding the two gives (4.4); the sign change gives (4.5).
3. *Ordering and immunity.*
   - Valid: $\Delta=0$ gives $\bar\Phi_k\equiv I$, so $\Phi_k=g_k\in SO(6)$, $E_s=0$, $V_{orth}=0$, and $\mu^{spin}=0$. The energy is convex in $w$.
   - Invalid: Lemma 4.1 gives $\Delta^2\ge6$, so $\mu_w^{spin}\ge 6c^2(\Delta w)^2\tilde w_*(1-\tilde w_*)/(w_*L^2)$, decreasing in $L^2$.

**(d) Rigor assessment.**
- **Part 2 is complete, correct and standard.** It is harmonic interpolation along a gauge-fixed path, i.e. series-resistor effective conductance (the Schur complement of a path Laplacian). My random SO(6) test matches (4.3) to $10^{-16}$.
- **Part 3:** the formula (4.4) is correct (my finite-difference Hessian matches to 6 digits). Gaps:
  - (i) The restriction to mean-zero modes is right, but the paper does not say why. $E_s^{min}$ is 1-homogeneous in $w$, so its Hessian annihilates the uniform direction and only the positive KL curvature acts there; I confirmed this numerically.
  - (ii) A stability statement only makes sense at an equilibrium. The uniform equilibrium is not arbitrary: $\operatorname{logit}\tilde w_*=\operatorname{logit}\tilde w_0-\Delta w\,c^2\Delta^2/(2L^2\mu_w)$, consistent with (3.35). So $\mu_w^{spin}$ depends on $\mu_w$ through $\tilde w_*$, and (4.5) is an **implicit, self-consistent** condition, not an explicit threshold.
  - (iii) The analysis assumes $\lambda=0$, but $E_{1A}$ and the experiments use $\lambda>0$, whose effect on the strain of invalid corridors is not analysed.
  - (iv) "Collapsing one edge" is the expected nonlinear localization after the bifurcation, not something proved. The linear instability is $(L-1)$-fold degenerate.
  - (v) Stability is computed in $w$ while the dynamics evolve the logits $q$. This is harmless at an equilibrium, since a diffeomorphic reparametrization preserves Hessian inertia.
- **Part 4:**
  - The ordering parameter is $\Delta^2/L^2$ (at fixed $\tilde w_*$), not $L$ alone. For $S_5$, $\Delta^2\in\{6,8,10,12,14\}$, so a longer decoy with large $\Delta^2$ can out-strain a shorter one; e.g. $L=9,\Delta^2=14$ gives 0.173 versus $L=8,\Delta^2=6$ giving 0.094. "Shorter decoys fracture first" holds only at equal mismatch.
  - The final annealing bound replaces the self-consistent $(\tilde w_*,w_*)$ by the prior $(\tilde w_0,w_0)$ without justification. The appendix proof itself keeps $\tilde w_*$, so statement and proof are inconsistent.
  - Generic-parameter test ($c=1$, $w_{min}=10^{-3}$, $w_{max}=1$, $\tilde w_0=0.9$): the self-consistent first-instability values are $\mu_w\approx0.122$ for $C$ and $0.091$ for $B$, versus $0.037$ and $0.028$ from the $\tilde w_0$ formula. The ordering $C$ before $B$ is preserved.
  - The instability is **not monotone** in strain. At very large strain the uniform equilibrium already sits at $w_{min}$ (the whole corridor closes uniformly) and the mean-zero mode becomes stable again. This is benign (the decoy is closed anyway) but contradicts the literal monotone "$\propto\Delta^2/L^2$" picture.
- **Scope.** The theorem covers vertex-disjoint corridors between pinned endpoints.
  - The paper's own **"Honest Limitation of Mechanism 1A"** (p. 21): on deeply intertwined multi-loop graphs where short invalid loops share vertices with a long valid path, deterministic descent can settle in a metastable 2-cut minimum that severs a shared trunk.
  - **Cross-section inconsistency:** Thm 5.4(ii) and Table 6 (Regime 1) say both Section-4 mechanisms, including Spinodal KL-Fracture with $K_m=1$, "solve all instances in a single pass".
- **Verdict:** Part 2 is complete. Part 3 is correct as a Hessian identity but incomplete as a stability theorem (implicit equilibrium, $\lambda=0$, post-bifurcation behaviour not proved). Part 4's explicit annealing bound is heuristic.

**(e) Numerical evidence (p. 21; ledger Table 12).**
- Controlled FP64 anneal $\mu_w:0.40\to0.018$ on Torture Test 1:
  - decoy $C$ severed, $\min w=0.00078$;
  - decoy $B$ severed, $\min w=0.00106$;
  - valid $A$ intact, $\min w=0.88066$, $\Vert P_{path}-g_{req}\Vert_F=0.000$, interior orthogonality error $6.527\times10^{-15}$.
- "Identical exact isolation" is claimed on a shared-trunk branching diamond, with no numbers.
- **Missing for reproduction:** $c$, $w_{min}$, $w_{max}$, $\tilde w_0$, $\lambda$, $\eta_q$ (and $\eta_U$ if links move), the integrator and time step, and the schedule shape and length (only the endpoints 0.40 and 0.018 are given).
- The value 0.88066 is consistent with $A$ sitting at its prior $w_{min}+\Delta w\,\tilde w_0$ (zero strain).

### 2.3 Mechanism 1B and Protocol 1B / Algorithm 1 (p. 21)

**Motivating failure (paper).**
- Unconstrained undirected forward and backward covering waves on Torture Test 1 give a spurious $+1.000$ resonance on *every* decoy corridor ($B$ and $C$).
- Reason: a forward wave that completes $A$ ($s\xrightarrow{A}t$) bounces back out of $t$ into $C$, certifying the non-simple backtracking walk $s\xrightarrow{A}t\xrightarrow{C^{-1}}i\xrightarrow{C}t$, whose product is $P_CP_C^{-1}P_A=g_{req}$.
- *Assessment:* this is a correct insight. Under walk semantics, certifying an edge as "lying on some valid walk" is nearly vacuous, so one witness walk must be extracted with pointers.

**Design (paper).**
- The protocol is "grounded in tropical (min-plus / winner-take-all) algebra over the $K_m$ discrete mem heads" (citing Hashemi et al. 2025; Masing, Lindner & Bortoletto 2025).
- Every vertex $i$ stores $K_m$ mem slots. Each slot holds a $V_{disc}$-regenerated frame $\Phi_i^{(k)}\in B^+_{d_m}$ and an in-state parent-slot pointer $(\pi_i^{(k)},\sigma_i^{(k)})\in\mathcal N(i)\times\{1,\dots,K_m\}$.
- Pointer cost: $\lceil\log_2(\Delta_{max}K_m)\rceil$ bits/slot, generalizing §5's 3-bit flat flux latch.

**Algorithm 1 — Multi-Head ($K_m$) Tropical Covering-Fiber Wavefront and Reverse KL-Lock (Protocol 1B)** (verbatim structure, annotated)

```
Require: graph (V,E) with links U_vu ∈ ρ(S5); endpoints (s,t); target g_req; heads K_m;
         gap midpoint τ_match = 0.75 ∈ (0.50, 1.00); horizon H.
Ensure:  locked valid-walk gates w_e → w_max, or exact certification {UNSAT, OVERFLOW}.

 1: F_0 ← {(s,1)} with Φ_s^(1) ← I_6; all other slots inactive; overflow ← false.
 2: for hop ℓ = 0,1,…,H−1 do                                  ▷ Phase 1: forward tropical covering wavefront
 3:    F_{ℓ+1} ← ∅
 4:    for each active slot (u,k_u) ∈ F_ℓ with u ≠ t do       ▷ target t absorbs; zero reflection
 5:       for each 1-hop neighbour v ∈ N(u) \ {s} do
 6:          Q_in ← U_vu Φ_u^(k_u)                             ▷ parallel transport
 7:          if max_{k occupied at v} M(Φ_v^(k), Q_in) > τ_match then   ▷ gauge-invariant tropical WTA
 8:             discard duplicate (earlier shortest arrival of this group element already won)
 9:          else if #occupied slots at v < K_m then
10:             allocate next free slot k_new; Φ_v^(k_new) ← Snap_{V_disc}(Q_in)
11:             latch pointer (π_v^(k_new), σ_v^(k_new)) ← (u, k_u); insert (v,k_new) into F_{ℓ+1}
12:          else
13:             overflow ← true
14:          end if
15:       end for
16:    end for
17: end for
18: M_k ← M(Φ_t^(k), g_req) over occupied slots at t           ▷ Phase 2: reverse KL-lock
19: if ∃ k* with M_{k*} > τ_match then
20:    follow latched pointers (π,σ) hop-by-hop from (t,k*) back to (s,1), driving KL-gates
       w_e → w_max on traversed edges and relaxing all other edges to w_min; return SAT
21: else if overflow = false then
22:    return UNSAT
23: else
24:    return ABSTAIN / OVERFLOW
25: end if
```

**Hyperparameters stated.**
- $\tau_{match}=0.75$, the midpoint of the gap $(1/2,1)$ from Lemma 4.1.
- $K_m\in\{4,5,6\}$ in the tests (Table 3).
- $\Phi_s^{(1)}=I_6$.
- $d_m=6$.
- Links in $\rho(S_5)$.

**Not stated:**
- the horizon $H$ used in Table 3;
- how Snap works (RGD steps, step size, $\mu_{disc}$);
- the $w_{max}/w_{min}$ values and how the gates are "driven" in Phase 2;
- the test graphs and maze generator.

**Implementation notes (my additions).**
1. When the links lie in $\rho(S_5)\subset B_6^+$, every $Q_{in}$ is an exact element of the group, so Snap is the identity (A.16 says so). An exact implementation can store a permutation plus a sign instead of a $6\times6$ float matrix; Snap only matters under noise or for non-$B^+$ links.
2. **Cost.**
   - Per hop: $O(\lvert F_\ell\rvert\,\Delta_{max}(d_m^3+K_md_m^2))$ flops (one transport product plus up to $K_m$ trace comparisons). This drops to $O(\lvert F_\ell\rvert\Delta_{max}K_md_m)$ with permutation storage.
   - Total $\le H\lvert V\rvert K_m\Delta_{max}(\cdot)$.
   - Memory: $\lvert V\rvert K_m(\text{frame}+\lceil\log_2(\Delta_{max}K_m)\rceil\text{ bits})$.
3. **Hidden global operations** behind "strictly local":
   - a global hop clock and the horizon $H$;
   - the `overflow` flag is a global OR, so it needs a reduction (e.g. $O(\log L)$ over the pyramid) before UNSAT can be declared;
   - "relaxing all other edges to $w_{min}$" presumes gates default to closed, or else a broadcast.
4. **No early exit.** Phase 1 runs all $H$ hops even after $t$ has latched $g_{req}$. Stopping early would need a broadcast from $t$.
5. The target $t$ allocates slots for every distinct arriving element, so $t$ can overflow too. A cheaper variant would allocate at $t$ only when $\mathcal M(Q_{in},g_{req})>\tau$.
6. Ties between same-hop arrivals are broken by processing order. Any shortest witness is valid.
7. Line 5 excludes **re-entry into $s$**, and line 4 makes $t$ absorbing. Both restrict the class of walks explored; see the assessment of Thm 4.3.

### 2.4 Theorem 4.3 (Exact Non-Flat Branch Isolation, Gauge Covariance, and Zero Superposition), p. 21–22; proof A.16 (p. 63–64)

**(a) Statement.**
- For a vertex $i$ and horizon $H\ge1$, the *local homotopy multiplicity* $K_{hom}(i)$ is the number of distinct $g\in G$ reachable from $(s,I)$ to $i$ by $t$-avoiding walks of length $\le H$. Set $K_{hom}:=\max_iK_{hom}(i)$.
- Assume $G=\rho(S_5)\subset SO(6)$, or any finite subgroup $G\subset B^+_{d_m}$ with $\max_{g\ne h}\mathcal M(g,h)<\tau_{match}<1$.
- Under Algorithm 1:
  1. *(Item 1 is empty in the rendering.)*
  2. **Exact local gauge covariance.** Under $\Phi_i^{(k)}\mapsto g_i\Phi_i^{(k)}$ and $U_{vu}\mapsto g_vU_{vu}g_u^T$ with $g_i\in SO(d_m)$, every score $\mathcal M(\Phi_v^{(k)},Q_{in})$ is invariant.
  3. **Exact shortest-valid-walk isolation.**
     - Whenever $K_m\ge K_{hom}$ (and unconditionally when $K_m\ge\lvert G\rvert$), Phase 1 executes exact BFS (tropical min-plus) of the $t$-absorbed covering graph $\tilde{\mathcal G}=V\times G$ in at most $L^*$ hops, where $L^*$ is the length of the shortest valid walk.
     - Phase 2 opens exclusively an exact shortest valid walk with "zero superposition collapse, zero decoy contamination (even for strictly shorter decoys)".
     - It gives exact UNSAT certification whenever no valid walk of length $\le H$ exists.
  4. **Strict reduction to locked v1.0.** At $K_m=1$ and $U_e\equiv I$: $K_{hom}\equiv1$, and Protocol 1B "collapses identically to the single-head symmetric-Higgs wavefront with 3-bit local directional latch (Section 5)".

**(b) Meaning and role.**
- Protocol 1B is BFS on the "derived/covering graph" whose states are (vertex, group element). Each vertex's $K_m$ mem heads hold the distinct group cosets that have arrived.
- Lemma 4.1 makes the duplicate test exact.
- Parent pointers let a single witness walk be traced back locally, so no superposition of holonomies is ever formed.
- This is the multi-head generalization of §5's flat wavefront with in-state pointer latches.

**(c) Proof walkthrough (A.16).**
1. *Covariance.* $Q_{in}\mapsto g_vU_{vu}g_u^Tg_u\Phi_u=g_vQ_{in}$, so $\mathcal M(g_v\Phi_v,g_vQ_{in})=\mathcal M(\Phi_v,Q_{in})$.
2. *BFS induction.*
   - Covering graph: $\tilde{\mathcal G}=(V\times G,\tilde E)$ with edges $((u,g)\to(v,U_{vu}g))$ for $\{u,v\}\in E$, **$u\ne t$ and $v\ne s$**.
   - By Lemma 4.1, $\mathcal M>\tau\iff g=h$, and $\mathrm{Snap}(Q_{in})=Q_{in}$ exactly on $G\subset B^+$.
   - Induction on $\ell$, assuming $K_m\ge K_{hom}$: (a) no overflow; (b) the occupied frames at $v$ after hop $\ell$ are exactly the elements reachable within $\ell$ hops, without duplicates; (c) $F_\ell$ is exactly the set of $(v,g)$ at BFS distance exactly $\ell$.
   - A proposal is discarded iff that $(v,g)$ was already reached (at distance $\le\ell$, or earlier within hop $\ell+1$).
   - A free slot always exists because the number of distinct elements at $v$ within the horizon is $K_{hom}(v)\le K_m$.
   - Pointers always point to a hop-$\ell$ predecessor satisfying $\Phi_v^{(k)}=U_{v,\pi}\Phi_\pi^{(\sigma)}$.
   - So a matching target slot exists iff $(t,g_{req})$ is reachable within $H$, its hop index is $L^*$, and the pointer trace takes $L^*$ steps with product $g_{req}$.
   - No match and no overflow means $(t,g_{req})$ is unreachable, i.e. UNSAT.
3. *Reduction.* With $U\equiv I$ and $K_m=1$, every vertex carries only $I$, so each vertex latches its first-arrival parent. That needs $\lceil\log_2\Delta_{max}\rceil\le3$ bits on 4-neighbour grids.

**(d) Rigor assessment.**
- The core (parts 2–3) is a correct, standard BFS argument on the derived (voltage) graph $V\times G$, with a layer invariant. Calling it "tropical min-plus" is just a name for unit-weight BFS.
- **Concern 1 — the walk class differs from the stated problem, so UNSAT is unsound for unrestricted walks.**
  - Algorithm 1 (line 5) and A.16's covering graph forbid re-entering $s$, and $t$ is absorbing.
  - Two kinds of valid walk are never explored: (i) one that returns to $s$ around a loop of non-trivial holonomy $h$ (state $(s,h)\ne(s,I)$) and then continues; (ii) one that passes through $t$ before arriving there with $g_{req}$.
  - Counter-example: let $t$ be adjacent only to $s$, let $s$ have a cycle with holonomy $h\ne I$, and set $g_{req}=U_{ts}h$. Protocol 1B returns UNSAT with no overflow, yet the walk $s\to\text{cycle}\to s\to t$ is valid.
  - $K_{hom}$'s definition mentions $t$-avoidance but not $s$-avoidance.
  - So the claim "exact UNSAT whenever no valid walk of length $\le H$ exists" holds only for walks that visit $s$ only at the start and $t$ only at the end. It does not hold for the unrestricted-walk G-STCON of Thm 5.4 / Prop. 4.4(i) that the paper places Protocol 1B in. SAT answers stay sound.
  - (Thm 5.4's proof writes the covering edge as $(v,g\cdot\sigma_{uv})$, a right action, while A.16 uses the left action $U_{vu}g$. This is an immaterial convention mismatch.)
- **Concern 2 — "zero decoy contamination" in the opened-gate pattern.**
  - Phase 2 opens the *edge set* of the traced walk.
  - Under walk semantics the shortest valid walk can be non-simple. That is unavoidable: the simple-path version is NP-complete by Prop. 4.4(ii).
  - If the traced walk revisits a vertex, the opened subgraph contains shorter sub-walks with the wrong holonomy, so the continuous dynamics run afterwards on the open subgraph is frustrated.
  - The pointer chain itself is exact; the gate pattern is not a faithful encoding of a non-simple walk.
- **Concern 3 — covariance is shown only for the score $\mathcal M$.**
  - $\mathrm{Snap}_{V_{disc}}$ and the requirement $\Phi\in B^+_{d_m}$ select a preferred gauge.
  - $V_{disc}$ is invariant only under left/right multiplication by signed permutations, so a general $SO(d_m)$ gauge transformation does not commute with Snap.
  - The whole protocol is covariant for $g_i\in B^+_{d_m}$, or if Snap is redefined in the transformed frame.
- **Minor points.**
  - "in at most $L^*$ hops" describes when the target latches; the algorithm always runs $H$ hops.
  - Part 4's "collapses identically" equates a discrete BFS with the continuous wavefront latch of §5 (Thm 5.6). It is an idealization, valid when arrival order equals hop order.
  - Prop. 4.4's "certifies ABSTAIN/OVERFLOW whenever $K_{hom}>K_m$" is not exact: Algorithm 1 returns SAT if a match is found even after an overflow.
- **Verdict:** complete for the restricted walk class (Algorithm 1's actual semantics). The UNSAT claim and "zero contamination" are overstated as written.

**(e) Numerical evidence:** Table 3 below, plus the ledger row "15×15 NAG-Maze (valid len 40 vs decoys 28, 32): 0.000 err + UNSAT certified; tight pigeonhole ($K_m=4$ fails, $K_m=5$ passes at $K_{hom}=5$)".

### 2.5 Table 3 (p. 22) — reproduced in full

*Caption:* "Controlled FP64 numerical theorem verification of Protocol 1B (Algorithm 1) across four non-flat $S_5\hookrightarrow SO(6)$ torture benchmarks."

| Controlled Benchmark | Adversarial Topology | $K_m$ | Verdict | Recovered Path / Error |
|---|---|---|---|---|
| Torture Test 1 (15 nodes) | $C$ len 4 decoy ($\mathcal M=0.50$), $A$ len 6 valid, $B$ len 6 decoy | 4 | SAT (+1.0000) | Exact $A$, len 6, $\Vert\Delta\Vert_F=0.000$ |
| Shared-Trunk Diamond 1B | Trunk 2 + invalid branch 2 vs. valid 4 + tail 2 | 4 | SAT (+1.0000) | Exact valid, len 8, $\Vert\Delta\Vert_F=0.000$ |
| 15 × 15 NAG-Maze (SAT) | Loops, shared trunk/tail, decoys len 28, 32 vs. valid 40 | 6 | SAT (+1.0000) | Exact valid, len 40, $\Vert\Delta\Vert_F=0.000$ |
| 15 × 15 NAG-Maze (UNSAT) | Impossible even 5-cycle target on odd-parity maze | 6 | UNSAT | $\max\mathcal M_t=0.3333$, 0 overflows |
| Pigeonhole Bottleneck ($K_{hom}=5$) | 5 branches (len 2..6) through $u$; len 6 valid | 4 < 5 | OVERFLOW | 2 overflows (tight ceiling) |
| Pigeonhole Bottleneck ($K_{hom}=5$) | Identical bottleneck graph with $K_m=K_{hom}$ | 5 = 5 | SAT (+1.0000) | Exact branch 5, len 7, $\Vert\Delta\Vert_F=0.000$ |

"+1.0000" is the resonance $\mathcal M$ of the latched target slot with $g_{req}$.

**Commentary.**
- **Consistent:**
  - Row 1: the $\mathcal M=0.50$ for $C$ matches my computation ($P_C^{-1}g_{req}$ is a 3-cycle).
  - UNSAT row: $\max\mathcal M_t=1/3$ is exactly the largest resonance between an odd element and an even target. Odd classes have $\mathcal M\in\{1/3,0,-1/6\}$.
  - Pigeonhole rows: with $K_m=4$, five cosets through $u$ and the valid branch being the longest (it arrives last), the valid element is dropped and overflow is reported. With $K_m=5$, SAT is found along branch 5: length 6 to $u$ plus 1 hop to $t$ gives 7.
- **Not reproducible from the text:**
  - the graphs, the maze generator and its gauge labels, the horizon $H$;
  - the meaning of "2 overflows" (two overflow events, presumably at $u$ and downstream).
- **What it tests:** BFS completeness and pointer tracing on small instances. It does not test the walk-class issues in Concerns 1–2 (no instance needs an $s$-revisit or a non-simple witness, as far as one can tell).
- **"Tight" pigeonhole:** one adversarial instance in which the needed coset arrives last. It shows the bound can bind, not a lower bound for general algorithms.

### 2.6 Proposition 4.4 (Summary of Four-Regime Non-Flat Reachability Complexity Dichotomy), p. 22 — full proof in §5 (Thm 5.4, Table 6) / App. B

**(a) Statement.** For non-flat group-labelled graph reachability:
- **(i)** Unrestricted walks in a fixed finite group $G$ ($\lvert G\rvert=O(1)$, e.g. $S_5$) are **NL-complete $\subseteq$ P**. Any strictly local multi-pass covering algorithm obeys the tight pigeonhole space–time lower bound $K_m\cdot T_{passes}=\Omega(K_{hom})$, capped at $K_m=\lvert G\rvert=120$ for single-pass exactness on all graphs.
- **(ii)** Directed simple-path $S_5$-reachability (no repeated vertices) is **NP-complete** (Fortune, Hopcroft & Wyllie 1980).
- **(iii)** Scaling-group $S_k$ ($k=\Theta(n)$) bounded-length reachability is **PSPACE-complete** (Jerrum 1985).

Protocol 1B operates strictly in Regime (i) and "honestly certifies ABSTAIN/OVERFLOW whenever $K_{hom}>K_m$". "Four regimes" in Thm 5.4 / Table 6 means (i) split into $K_{hom}\le K_m$ and $K_m<K_{hom}\le\lvert G\rvert$, plus (ii) and (iii). Prop. 4.4 lists only three items.

**(b) Meaning.** This sets the honest scope. With a fixed small group and walks, the problem is easy (polynomial, via the covering graph). Simple paths or groups that grow with $n$ make it intractable, so 4D-CTF must abstain there.

**(c) Proof (Appendix B, proof of Thm 5.4; outside my page range but needed to assess the summary).**
- *Regime 1/2:* walks correspond to paths $(s,I)\to(t,g_{req})$ in the covering graph of size $\lvert G\rvert\lvert V\rvert$, generated on the fly by a log-space transducer. Membership in NL follows, and NL-hardness follows with trivial labels. The pigeonhole part: a junction receiving $K_{hom}$ distinct cosets "can forward at most $K_m$ distinct orthogonal group states per pass (convex combinations leave SO($d_m$))", so $T_{passes}\ge\lceil K_{hom}/K_m\rceil$.
- *Regime 3:* reduction from directed simple $s$–$m$–$t$ path. Label the arcs leaving $m$ with $(01)$ and all others $I$, with $g_{req}=(01)$. A simple path has product $(01)$ iff it visits $m$.
- *Regime 4:* Jerrum (1985). Given generators $\Gamma\subseteq S_k$, a target, and a **binary-encoded** bound $\ell$, deciding a product of $\le\ell$ generators is PSPACE-complete. A single vertex with one self-loop per generator embeds it. A layered DAG of polynomial depth gives NP.

**(d) Rigor assessment.**
- (i) NL membership and hardness are correct for **directed** graphs. For the architecture's own setting (undirected graph with $U_{ij}=U_{ji}^T$) the covering graph is undirected, so the problem is in **L** (Reingold 2008). Not wrong, but the setting is unstated.
- The "pigeonhole lower bound" is **not a complexity-theoretic lower bound**. It holds only in a specific machine model: $K_m$ orthogonal-frame registers per vertex, forward propagation only, no other encoding. A BFS that stores a $\lvert G\rvert$-bit membership vector per vertex, or a bidirectional search, escapes it. "Any strictly local multi-pass covering algorithm" is too broad, and "tight" is shown on one instance.
- (ii) The FHW-based reduction is correct; directed simple $s$–$m$–$t$ path is a known NP-complete corollary of the 2-disjoint-paths result.
- (iii) PSPACE-completeness needs the length bound in **binary** (stated in App. B, omitted in Prop. 4.4). With a unary or polynomial horizon $H$, which is what Protocol 1B uses, the problem is in NP. Unbounded-length reachability for permutation groups on undirected graphs reduces to coset membership, which is in P via Schreier–Sims.
- These are restatements of standard results: Savitch/NL reachability, FHW 1980, Jerrum 1985.

**(e) Numerical evidence:** only the pigeonhole rows of Table 3.

---

## 3. §4.2 Adaptive Gauge Multigrid (AG-MG) on strongly frustrated bundles (pp. 22–26)

### 3.0 Setup (p. 22–23)

**Paper claims.**
- Volume-Matched static RG achieves $\lambda_2=\Theta(1/\log^2L)$ on flat bundles (§6, Thm 6.13). The p. 22 rendering "$\Theta(\frac{1}{\log^2}L)$" is a typesetting glitch.
- Static block-spin averaging collapses on strongly frustrated connections: 2D uniform π-flux ($H_p=-I_4$ on every plaquette) and gauge-scrambled lattices.
- Notation: $K_0:=-\Delta_U$ is the covariant Laplacian on an $L\times L$ periodic 2D lattice with SO($d_h$) links, $d_h=4$, and $\lambda_1:=\lambda_{min}(K_0)\ge0$.

**"Physical origin of the critical shift $-\lambda_1$ without any global eigensolver."**
- In the frustrated Higgs vacuum (Thm 3.19), $-\Delta_U\phi^*+\lambda(\Vert\phi^*\Vert_2^2-1)\phi^*=0$ selects a uniform radial norm $\Vert\phi_i^*\Vert_2^2=1-c^2\lambda_1/\lambda$ on vertex-transitive frustrated backgrounds.
- The tangential spin-wave Hessian is $H_{eff}=-\Delta_U+\lambda(\Vert\phi^*\Vert^2-1)I=K_0-\lambda_1I$, i.e. "the Higgs vacuum amplitude physically self-tunes the exact $-\lambda_1$ shift locally at every vertex".
- A symmetry-breaking regularization $\mu_{crit}=0.01$ puts every frustrated ensemble at the same critical correlation length $\xi=\mu_{crit}^{-1/2}=10$:
$$A_0:=K_0+(\mu_{crit}-\lambda_1)I,\qquad \mu_{crit}=0.01\ll\lambda_{max}(A_0)\approx6.8\text{–}8.0. \tag{4.6}$$

**Coupled-pyramid flat-mode illusion.**
- Coupling a frustrated base $z=0$ to static flat upper layers ($U=I$ for $z\ge1$) produces a spurious low eigenvalue localized on the upper pyramid. The base π-flux modes stay untouched at $\lambda_1\approx1.1716$.
- Evaluation therefore uses only:
  1. exact base low-mode capture $\Vert P^Tv_0\Vert_2^2$;
  2. true Galerkin two-grid and multilevel $O(N)$ W-cycle contraction factors $\rho_{2G}$, $\rho_W$;
  3. true base-supported variational pyramid dynamics whose equilibrium on $z=0$ is $A_0^{-1}f_0$.

**Assessment.**
1. **Dropped $c^2$.** The equation omits $c^2$ but the norm keeps it (implicitly $c=1$). Thm 3.19 has $c^2(-\Delta_U\phi^*)+\dots$.
2. **"Tangential" Hessian.** The full Hessian of the quartic adds $2\lambda\,\phi_i^*\phi_i^{*T}$ on each site. $K_0-\lambda_1 I$ is its restriction to tangent directions, a heuristic identification since the tangent spaces vary by site.
3. **Uniform-norm ground modes on π-flux exist only by mixing the two valleys across colours ($d_h\ge2$).** A single valley mode has site norms $\propto\cos^2\frac\pi8$ and $\sin^2\frac\pi8$ on the two sublattices. Valley 1 ⊗ $e_1$ + Valley 2 ⊗ $e_2$ has uniform norm.
4. **Non-transitive backgrounds.** On rough, Haar and domain-wall backgrounds the vacuum norm is non-uniform. The Higgs mechanism then gives a *site-dependent* potential, not $K_0-\lambda_1I$. So the $\lambda_1$ values in Table 4 for those regimes must come from an explicit eigen-computation. Also, relaxing the Higgs vacuum is itself a nonlinear eigenproblem, with its own critical slowing down; "without any global eigensolver" is rhetorical.
5. **$\lambda_{max}$ figure.** For π-flux, $\lambda_{max}(A_0)=4+2\sqrt2-\lambda_1+\mu_{crit}=5.667$; the 6.83 is $\lambda_{max}(K_0)$. For flat, $\lambda_{max}(A_0)=8.01$. So "6.8–8.0" mixes $K_0$ and $A_0$ (minor).
6. **Most important for interpreting §4.2's speedups.** $A_0$ always has $\lambda_{min}(A_0)=\mu_{crit}=0.01$, independent of $L$. The bare smoother's rate $\rho_{bare}=(1-\omega\mu_{crit})^4$ is therefore **$L$-independent by construction**, and so is the condition number $\kappa\approx\lambda_{max}/\mu_{crit}\approx570$–800. With $\xi=10$, lattices with $L\ge32$ are not critical at scale $L$. "Scale-independent speedup" thus means $\rho_W$ stays bounded, compared against a baseline that does not degrade with $L$. The meaningful critical test would take $\mu_{crit}\to0$, or $\mu_{crit}\propto L^{-2}$.

### 3.1 Theorem 4.5 (Two-Valley Magnetic Bloch Necessity of 2-Slot MH-FatRG on Uniform π-Flux), p. 23; proof A.17 (p. 64–65)

**(a) Statement.**
- Setting: periodic $L\times L$ ($L$ even) 2D uniform π-flux lattice ($H_p=-I_{d_h}$ on every plaquette), in Landau gauge $U_x=I_{d_h}$, $U_{y}(x)=(-1)^xI_{d_h}$, or any local gauge transform of it.
- Exact Bloch dispersion over the magnetic Brillouin zone $(k_x,k_y)\in[-\frac\pi2,\frac\pi2)\times[-\pi,\pi)$:
$$\lambda_\pm(k_x,k_y)=4\mp2\sqrt{\cos^2k_x+\cos^2k_y}.\tag{4.7}$$
- Consequences:
  1. *(Item 1 is empty in the rendering.)*
  2. **Two magnetic valleys.** The spectral bottom $\lambda_1=4-2\sqrt2\approx1.17157$ is **$2d_h$-fold degenerate**, splitting into two orthogonal spatial magnetic valleys per colour:
     - Valley 1 at $(0,0)$: uniform in $y$, polarized as $(\cos\frac\pi8,\sin\frac\pi8)$ across even/odd-$x$ sublattices.
     - Valley 2 at $(0,\pi)$: alternating $(-1)^y$, with "exact Haar-wavelet parity", polarized $(\sin\frac\pi8,\cos\frac\pi8)$.
     - Low-lying spin waves: $\lambda_-(k)-\lambda_1=\frac1{\sqrt2}(k_x^2+k_y^2)=\Theta(L^{-2})$, i.e. critical slowing under bare smoothing.
  3. **Impossibility of both static RG and 1-slot AG-MG.**
     - Static block-spin averaging *annihilates Valley 2* and destroys gauge-scrambled π-flux.
     - *Any* 1-slot adaptive prolongator ($n_c=d_h$ per $2\times2$ block) has block rank $d_h<2d_h$, so it captures at most one valley per colour and leaves the other unrepresented.
     - "Verified on $L=16$ scrambled π-flux: top-4 block energy $=0.8206$, $\rho_{1\text{-Slot}}\ge0.949$, yielding zero speedup."
  4. **Structural minimality and sufficiency of 2-slot MH-FatRG ($n_c=2d_h$).**
     - Two coarse slots per block have exact local dimension $2d_h$, matching the valley multiplicity ("top-8 block energy $=0.9996$").
     - The net flux through every $2\times2$ super-plaquette is $(-I_{d_h})^4=+I_{d_h}$. Once level $0\to1$ adapts to both valleys, every coarser scale $z\ge1$ inherits an "effectively flat, locally coherent Galerkin operator".

**(b) Meaning and role.**
- On π-flux the near-null space, which any multigrid must represent on the coarse grid, has *two* orthogonal local patterns per colour.
- A coarse space with one degree of freedom per colour per block must miss one of them, so its convergence is no better than smoothing.
- Two slots (the Scaling and Wavelet slots of v1.0's Hybrid cell) are exactly enough.
- This is the theoretical reason for the 2-slot prolongator (4.8) and the $N_v=2d_h=8$ test vectors in Algorithm 2.

**(c) Proof walkthrough (A.17).**
1. *Gauge reduction.* Every uniform π-flux field on the even torus is locally gauge-equivalent to Landau gauge (up to flat Wilson loops on the two non-contractible cycles, taken trivial). Gauge transformations act unitarily on $K_0$, so spectra and local block ranks are gauge-invariant. Plaquette check: $H_p=((-1)^xI)^TI((-1)^{x+1}I)I=-I_{d_h}$.
2. Since the links are scalar multiples of $I_{d_h}$, $K_0=K_0^{sc}\otimes I_{d_h}$.
3. *Two-site magnetic cell.* Sublattices $A$ ($x=2m$) and $B$ ($x=2m+1$) with ansatz $\psi_A=\alpha e^{i(2mk_x+yk_y)}$, $\psi_B=\beta e^{i((2m+1)k_x+yk_y)}$ give $(K_0^{sc}\psi)_A=[(4-2\cos k_y)\alpha-2\cos k_x\beta]e^{(\cdot)}$ and $(K_0^{sc}\psi)_B=[-2\cos k_x\alpha+(4+2\cos k_y)\beta]e^{(\cdot)}$.
4. So $H_{Bloch}=4I_2-2\cos k_y\,\sigma_z-2\cos k_x\,\sigma_x$, with eigenvalues (4.7). The count is $\frac L2\times L=\frac{L^2}2$ wavevectors, times 2 bands, $=L^2$ ✓.
5. *Ground states.* Minimizing $\lambda_-$ requires $\cos^2k_x+\cos^2k_y=2$. In the magnetic BZ this happens only at $(0,0)$ and $(0,\pi)$, giving $\lambda_1=4-2\sqrt2$ with multiplicity $2d_h$.
6. *Expansion.* $\sqrt{2-q_x^2-q_y^2+O(q^4)}=\sqrt2-\frac{1}{2\sqrt2}q^2$, so $\lambda_--\lambda_1=\frac{1}{\sqrt2}q^2$.
7. *Eigenvectors.*
   - $H(0,0)=\begin{pmatrix}2&-2\\-2&6\end{pmatrix}$ has $u_1=(\cos\frac\pi8,\sin\frac\pi8)^T$, using $\tan\frac\pi8=\sqrt2-1$.
   - $H(0,\pi)=\begin{pmatrix}6&-2\\-2&2\end{pmatrix}$ has $u_2=(\sin\frac\pi8,\cos\frac\pi8)^T$, modulated by $(-1)^y$.
8. *Block restriction*, block $B_P=\{(2X,2Y),(2X{+}1,2Y),(2X,2Y{+}1),(2X{+}1,2Y{+}1)\}$:
   - $v_1|_{B}=(\cos\frac\pi8,\sin\frac\pi8,\cos\frac\pi8,\sin\frac\pi8)^T$ and $v_2|_B=(\sin\frac\pi8,\cos\frac\pi8,-\sin\frac\pi8,-\cos\frac\pi8)^T$;
   - both are nonzero and orthogonal on every block, so the ground space restricts to a full $2d_h$-dimensional subspace on every block.
   - Hence 1-slot leaves a $d_h$-dimensional complement unrepresented, forcing $\rho_{2G}$ near $\rho_{bare}$, while 2-slot spans $\{v_1|_B,v_2|_B\}\otimes\mathbb R^{d_h}$ exactly.
   - Super-plaquette holonomy $(-I)^4=+I$ means the coarse operator $A_1=P_0^TA_0P_0$ "sees zero net magnetic flux".

**(d) Rigor assessment and comparison with the known π-flux spectrum.**
- **Part 1 is complete and correct, and standard.**
  - $K_0=4I-T_\pi$, where $T_\pi$ is the π-flux ($\alpha=1/2$) Hofstadter hopping operator, with the textbook spectrum $\pm2\sqrt{\cos^2k_x+\cos^2k_y}$ (Hofstadter 1976; Affleck–Marston 1988 "π-flux phase").
  - So the $K_0$ band is $[4-2\sqrt2,\,4+2\sqrt2]=[1.1716,\,6.8284]$.
  - My numerics: dense diagonalization for $L=8,16$ matches (4.7) to $1.1\times10^{-14}$; $\lambda_1=1.171573$; scalar ground multiplicity 2.
- **Valley versus Dirac points (terminology).**
  - The well-known **Dirac points** of the π-flux lattice are where the two bands touch linearly, at $\cos k_x=\cos k_y=0$. That is the *middle* of the $K_0$ spectrum ($\lambda=4$).
  - The two "valleys" of Thm 4.5 are instead the **band-bottom minima** at $(0,0)$ and $(0,\pi)$, with *quadratic* dispersion $\frac1{\sqrt2}q^2$.
  - Their two-fold degeneracy is the generic magnetic-translation degeneracy at flux $1/2$: $T_xT_y=-T_yT_x$, so every level is $q=2$-fold degenerate on an even torus.
  - Thm 6.14's phrase "exact $2d_h=8$-fold **Dirac**-valley degeneracy" is therefore a misnomer. Thm 4.5 itself correctly speaks of magnetic valleys.
- **Valley structure checked numerically.** $v_1,v_2$ are exact eigenvectors (residual $<10^{-15}$). Block restrictions are $(0.6533,0.2706,0.6533,0.2706)$ and $(0.2706,0.6533,-0.2706,-0.6533)$, with inner product 0. The ground-space block Gram is exactly $\frac4{L^2}I$, so the block-restriction map is a *scaled isometry* on the ground space.
- **Part 2's degeneracy needs trivial (or colour-uniform) Polyakov loops**, which the proof acknowledges. Non-trivial non-Abelian torus holonomies act as colour-dependent twisted boundary conditions and can split $2d_h$ into $d_h$ pairs. "Scrambled π-flux" in the experiments is a gauge transform of Landau gauge, so it is covered.
- **Part 3 is qualitatively correct, but the paper's argument is incomplete, and its numbers conflict with its own claim.**
  - (i) For a *uniform* 1-slot prolongator (the same local column space on every block, which is what converged test vectors give in Landau gauge), the orthogonal valley combination is exactly orthogonal to $\operatorname{im}P$. For a non-uniform prolongator no single ground vector need be exactly invisible.
  - (ii) The correct general statement is my averaging bound. The restriction map is a scaled isometry and $\operatorname{rank}P_B=d_h$, so $\frac{1}{2d_h}\operatorname{tr}(P^T\Pi_{ground}P)\le\frac12$. Some unit ground vector $e$ therefore has captured fraction $\alpha_e=\Vert P^Te\Vert^2\le\frac12$.
  - (iii) The Xu–Zikatanov identity, which the paper itself uses in A.19, then gives a sharp lower bound. For 2 pre + 2 post Richardson sweeps, $I-\tilde M^{-1}A_0=(I-\omega A_0)^4$, so the symmetrized smoother satisfies $\tilde M\succeq(4\omega)^{-1}I$, and with $\Vert e\Vert_{A_0}^2=\mu_{crit}\Vert e\Vert^2$:
$$\rho_{2G}=1-\frac1{K}\ \ge\ 1-\frac{4\omega\mu_{crit}}{1-\alpha_e}\ \ge\ 1-8\omega\mu_{crit}=0.9888\quad(\omega=0.14,\ \mu_{crit}=0.01,\ 2{+}2\text{ sweeps}).$$
    The speedup is at most about 2×, so "zero speedup" is essentially right.
  - (iv) **Inconsistency:** Table 4 reports $\rho_{1\text{-Slot}}=0.980,0.962,0.953$ (uniform π-flux, $L=16,32,64$) and $0.953,0.954,0.949$ (scrambled). These violate the bound if they are asymptotic contraction factors; they would mean 3.6–9.3× speedups, not "zero". The same holds for $\rho_{Stat}=0.976,0.965,0.949$ against the paper's "static RG collapses to 1.0×" (abstract, ledger) and "1.1×" (§6.4).
  - My exact computations (`check_piflux.py`): static (covariant plain averaging) and converged 1-slot give **asymptotic $\rho_{2G}=0.99441=\rho_{bare}$ exactly (1.0×)** at $L=8,16,32$ and for scrambled $d_h=4$, $L=16$. With unconverged test vectors, 1-slot gives 0.991–0.993 (1.2–1.6×).
  - Averaging error reduction over only 10 or 30 cycles from random starts gives 0.63–0.67 and 0.82–0.85. So the paper's ~0.95 figures are almost certainly **finite-iteration averages, not asymptotic rates**. The measurement protocol must be specified.
  - (v) "Top-4 block energy = 0.8206": for the *exact* ground space, every rank-4 subspace captures at most $4/8=0.5$ of the block mass (scaled isometry), and the top-8 block energy is exactly 1. So 0.8206 and 0.9996 must refer to approximate, Chebyshev-filtered test vectors; the quantity is undefined in the paper.
  - (vi) "Static averaging annihilates Valley 2" holds for plain Landau-gauge averaging; I get capture exactly 0 for Valley 2 and average 0.4268. It contradicts Table 4's caption ("worst-case Valley-2 hits 0.1250"; ledger "12.5 % capture"). The definition of $P_{stat}$ (which cross-scale links) is not given.
- **Part 4.** Sufficiency at level $0\to1$ is exact. "Coarser scales inherit an effectively flat Galerkin operator" is an assertion. A supporting argument: both valleys fold onto the coarse $\Gamma$ point, since $k_y=\pi$ is a reciprocal vector of the spacing-2 lattice, and the coarse magnetic translations commute (flux $4\pi$). Multi-level sufficiency is not proved but is supported numerically; my W-cycle reproduction gives $\rho_W\approx0.53$–$0.56$.
- **Scope of "necessity".** It applies to non-overlapping block aggregation. Any block with two or more sites restricts the ground space to dimension $2d_h$, so smoothed/overlapping aggregation is outside the theorem.
- **Verdict:** Part 1 complete (standard). Part 2 complete. Part 3 correct in conclusion but with an incomplete argument and numerics that conflict with it. Part 4: level 1 exact, deeper levels asserted.

**(e) Numerical evidence (paper).**
- 1-slot: $L=16$ scrambled, top-4 energy 0.8206, $\rho_{1\text{-Slot}}\ge0.949$.
- 2-slot: top-8 energy 0.9996.
- Table 4 rows for uniform and scrambled π-flux.
- Ledger: "Static RG collapses (12.5 % capture, 1.000×). 2-slot AG-MG (top-8 = 0.9996)".

### 3.2 Dual AG-MG energy formulations and capped width (p. 23–24): eqs. (4.8)–(4.10)

Lattice-QCD adaptive aggregation multigrid (Lüscher 2007; Brannick et al. 2008; Babich et al. 2010; Frommer et al. 2014) is lifted into v1.0's Hybrid MH-FatRG cell (Thm 3.7). Each $2\times2$ block $B_P=ch(P)$ gets a local block-orthonormal **Stiefel prolongator**
$$P_{B_P}=\big[P^{(0)}_{B_P}\ P^{(1)}_{B_P}\big]\in \mathrm{St}(2d_z,4d_z),\qquad P_{B_P}^TP_{B_P}=I_{2d_z},\tag{4.8}$$
- $P^{(0)},P^{(1)}\in\mathbb R^{4d_z\times d_z}$ serve **Slot 0 (Scaling)** and **Slot 1 (Wavelet / Valley-2)**.
- The dense Galerkin preconditioner $A_{z+1}:=P_z^TA_zP_z$ caps the coarse channel dimension at $n_c=2d_h=8$ for all $z\ge1$. This keeps an exact 5-point stencil and $O(N)$ W-cycle cost.
- By contrast, v1.0's block-diagonal MH-FatRG routing channels keep a growing head count $K_z=K_02^z$, giving $L\,d_0\log_2L$ bisection in $O(N)$ storage (§5).

**Formulation A — Penalty-Coupled Adaptive Hybrid Cell (conservative v1.1 extension of $E^\perp_{RG}$):**
$$E^{\perp(P)}_{AG\text{-}RG}:=\frac{c^2}{2}w_\perp(z)\Big\Vert\phi_P^{(0)}-\tfrac12(P^{(0)}_{B_P})^T\phi_{B_P}\Big\Vert_2^2+\frac{c^2}{2}\frac{w_\perp(z)}{4}\Big\Vert\big(I_{4d_z}-P^{(0)}_{B_P}(P^{(0)}_{B_P})^T\big)\phi_{B_P}\Big\Vert_2^2+\frac{c^2}{2}w_\perp(z)\Big\Vert\phi_P^{(1)}-\tfrac12(P^{(1)}_{B_P})^T\phi_{B_P}\Big\Vert_2^2 \tag{4.9}$$
- Here $\phi_{B_P}\in\mathbb R^{4d_z}$ stacks the four children.
- It couples the independent variables $(\phi^{(z)},\phi^{(z+1)})$ through a finite stiffness $w_\perp(z)$. The "inter-layer penalty slack" is $O(w_\perp^{-1})$ and controllable.
- It matches §6's Tier-1 weighted cell $\frac{c^2w_\perp}{2}\sum_{c}s_{P,c}^2\Vert\phi^{(0)}_P-U^{(0)}_{P,c}\phi_c\Vert^2$ at $s_{P,c}=\frac12$ (eq. 6.31).

**Formulation B — Additive Variational Subspace Multigrid $L_{AG}$ ("exact zero-bias base solver"):**
- Represent the total base field as $\phi_{tot}:=\phi^{(0)}+\sum_{z=1}^{Z-1}\mathbf P_{0\leftarrow z}\phi^{(z)}$, with $\mathbf P_{0\leftarrow z}:=P_0P_1\cdots P_{z-1}$.
- The Lagrangian is
$$L_{AG}:=\sum_{z=0}^{Z-1}\tfrac12\langle v^{(z)},M_zv^{(z)}\rangle+\tfrac12\langle\phi_{tot},A_0\phi_{tot}\rangle-\langle f_0,\phi_{tot}\rangle.\tag{4.10}$$
- This removes finite-penalty bias: every coarse level reacts directly to the projected base residual $\mathbf P_{0\leftarrow z}^T(A_0\phi_{tot}-f_0)$, via $A_z=P_{z-1}^TA_{z-1}P_{z-1}$.
- It is the classical **additive (BPX-style / redundant multilevel) subspace representation** written as a damped mechanical system.

**Assessment (notation and consistency).**
- $\mathrm{St}(2d_z,4d_z)$ is literal only at $z=0$ ($d_0=d_h=4$, so $16\times8$). For $z\ge1$ the coarse channel count stays capped at 8 per site, so the block prolongator is $32\times8$, i.e. $\mathrm{St}(d_z,4d_z)$ with $d_z=8$. This matches Algorithm 2, which keeps 8 columns per block at every level.
- The v1.0 special form $P^{(0)}=\frac12[U^{(0)}_{P,c}]^T$, $P^{(1)}=\frac12[\varepsilon_cU^{(1)}_{P,c}]^T$ satisfies $P^{(0)T}P^{(0)}=P^{(1)T}P^{(1)}=I$. But $P^{(0)T}P^{(1)}=\frac14\sum_c\varepsilon_cU^{(0)}_{P,c}U^{(1)T}_{P,c}\neq0$ unless $U^{(0)}=U^{(1)}$; I verified this numerically, and A.18 concedes it. So the v1.0 reduction generally lies *outside* the Stiefel manifold asserted in (4.8). The energy identity of Thm 4.6(2) does not need it.
- "5-point Galerkin" is correct: non-overlapping aggregation of a nearest-neighbour operator yields a coarse 5-point stencil with dense $n_c\times n_c$ blocks. My reimplementation shows 40 nonzeros per coarse row, i.e. $5\times8$.

### 3.3 Theorem 4.6 (Exact v1.1-to-v1.0 Pythagorean Reduction, Gauge Covariance, and Variational Base-Fidelity), p. 24; proof A.18 (p. 65–66)

**(a) Statement.** For the block-orthonormal prolongator (4.8) and Formulations A and B (4.9)–(4.10):
1. *(Item 1 is empty in the rendering.)*
2. **Exact bit-for-bit reduction of Formulation A to locked v1.0.**
   - Form the row-block matrices $[U^{(0)}_{P,c}]_{c\in B_P}$ and $[\varepsilon_cU^{(1)}_{P,c}]_{c\in B_P}\in\mathbb R^{d_z\times4d_z}$.
   - Set $P^{(0)}_{B_P}=\frac12[U^{(0)}_{P,c}]^T_{c\in B_P}$ and $P^{(1)}_{B_P}=\frac12[\varepsilon_cU^{(1)}_{P,c}]^T_{c\in B_P}$.
   - This gives the exact Pythagorean identity
$$\tfrac14\sum_{c\in B_P}\Vert\phi^{(0)}_P-U^{(0)}_{P,c}\phi_c\Vert_2^2\equiv\Big\Vert\phi^{(0)}_P-\tfrac12(P^{(0)}_{B_P})^T\phi_{B_P}\Big\Vert_2^2+\tfrac14\Big\Vert\big(I_{4d_z}-P^{(0)}_{B_P}(P^{(0)}_{B_P})^T\big)\phi_{B_P}\Big\Vert_2^2 ,\tag{4.11}$$
   - so $E^{\perp(P)}_{AG\text{-}RG}\equiv E^{\perp(P)}_{RG}$ of (3.16) ("verified in FP64: $\lvert E_{AG\text{-}RG}-E_{RG}\rvert=0.000\times10^0$").
3. **Exact local gauge covariance.**
   - If locally smoothed near-null test vectors transform covariantly, $X_c\mapsto g_cX_c$ ($g_c\in SO(d_h)$), then the block-QR projector transforms as $P_{B_P}P_{B_P}^T\mapsto g_{B_P}(P_{B_P}P_{B_P}^T)g_{B_P}^T$.
   - This makes $E^\perp_{AG\text{-}RG}$, $L_{AG}$ and the whole Galerkin coarse spectrum invariant under arbitrary local gauge transformations ("verified on scrambled π-flux to relative error $7.981\times10^{-16}$").
4. **Exact variational base-fidelity of Formulation B.** Under damped second-order dynamics on $L_{AG}$ with $M_z,\Gamma_z\succ0$: $\frac{dL_{AG}}{dt}=-\sum_z\langle v^{(z)},\Gamma_zv^{(z)}\rangle\le0$, and every stationary point satisfies $\nabla_{\phi^{(0)}}L_{AG}=A_0\phi^*_{tot}-f_0=0$.

**(b) Meaning and role.**
- (2) The adaptive v1.1 cell contains v1.0 as a special case, so v1.0's flat-field results (zero frustration, Bianchi identities, $O(\log L)$ settling) carry over: "conservative extension".
- (3) The adaptive coarse space does not break the bundle's gauge symmetry.
- (4) The additive Formulation B has no penalty bias. Its equilibrium is the exact base solution.

**(c) Proof walkthrough (A.18).**
1. *Pythagorean identity.*
   - Column orthonormality: $(P^{(0)})^TP^{(0)}=\frac14\sum_cU^{(0)}_{P,c}U^{(0)T}_{P,c}=I_{d_z}$, and likewise for $P^{(1)}$. Also $(P^{(0)})^TP^{(1)}=0$ when $U^{(0)}=U^{(1)}$, because $\sum\varepsilon_c=0$.
   - Let $\bar\psi_P:=\frac12(P^{(0)})^T\phi_{B_P}=\frac14\sum_cU^{(0)}_{P,c}\phi_c$. Expanding:
   - $\frac14\sum_c\Vert\phi_P^{(0)}-U^{(0)}_{P,c}\phi_c\Vert^2=\Vert\phi^{(0)}_P\Vert^2-2\langle\phi^{(0)}_P,\bar\psi_P\rangle+\frac14\sum_c\Vert\phi_c\Vert^2=\Vert\phi^{(0)}_P-\bar\psi_P\Vert^2-\Vert\bar\psi_P\Vert^2+\frac14\Vert\phi_{B_P}\Vert^2$.
   - With the orthogonal projector $\Pi_0=P^{(0)}P^{(0)T}$: $\frac14\Vert\phi_B\Vert^2-\Vert\bar\psi\Vert^2=\frac14\Vert(I-\Pi_0)\phi_B\Vert^2$.
   - Slot 1: $\frac12(P^{(1)})^T\phi_B=\frac14\sum_c\varepsilon_cU^{(1)}_{P,c}\phi_c$, which reproduces $r_P^{(1)}$ term by term.
2. *Covariance.*
   - $A_0'=gA_0g^T$, so any polynomial (Chebyshev) filter satisfies $q(A_0')=g\,q(A_0)g^T$.
   - Gram–Schmidt inner products $X^TX$ are invariant, so $X'_{B_P}=g_{B_P}X_{B_P}$.
   - Uniqueness of the reduced QR (positive-diagonal $R$) gives $P'=g_{B_P}P_{B_P}O_P$ with $O_P\in O(2d_h)$; then $P'P'^T=gPP^Tg^T$.
   - The coarse operator becomes $A_1'=O^TP^Tg^T(gA_0g^T)gPO=O^TA_1O$, which is orthogonally similar.
3. *Base-fidelity.*
   - $\nabla_{\phi^{(0)}}L_{AG}=A_0\phi_{tot}-f_0$ and $\nabla_{\phi^{(z)}}L_{AG}=\mathbf P_{0\leftarrow z}^T(A_0\phi_{tot}-f_0)$.
   - $dL_{AG}/dt\le0$, and $L_{AG}$ is bounded below by $-\frac12\langle f_0,A_0^{-1}f_0\rangle$.
   - LaSalle's invariance principle then gives $v\to0$ and $A_0\phi^*_{tot}=f_0$.

**(d) Rigor assessment.**
- (2) **Complete; a standard identity.** It is the parallel-axis (König–Huygens / bias–variance) decomposition of a mean-square distance. I checked (4.11) and $E_{AG\text{-}RG}=E_{RG}$ numerically with random SO(4) links: difference $1.8\times10^{-15}$. "Bit-for-bit reduction" is an energy identity. The reduced $P$ need not be Stiefel (§3.2).
- (3) **Correct, but conditional on the hypothesis.** Random initial test vectors are not covariant, only their distribution is (Gaussian i.i.d. is orthogonally invariant). Covariance holds in distribution, or exactly under warm starts. Checked numerically: projector covariance error $2.4\times10^{-15}$.
- (4) **Essentially complete.**
  - The representation is redundant, so $L_{AG}$ is flat along $(\phi^{(0)}-\mathbf P_{0\leftarrow z}\psi,\ \phi^{(z)}+\psi)$. LaSalle needs bounded (precompact) trajectories, which is not argued.
  - The gap is easily closed: motion along flat directions is damped free motion with finite total displacement.
  - $\phi_{tot}^*=A_0^{-1}f_0$ is unique, while the individual $\phi^{(z)}$ are not.
- "Strictly 1-hop" (p. 26) for Formulation B is doubtful as stated. Evaluating $\phi_{tot}$ and the restricted residual at every time step needs a full prolong/restrict sweep through $Z=O(\log L)$ levels, unless pipelined with delays. The paper does not discuss this.

**(e) Numerical evidence.**
- $\lvert E_{AG\text{-}RG}-E_{RG}\rvert=0$.
- Covariance $7.981\times10^{-16}$.
- Formulation B dynamics (p. 26): on $16\times16$ scrambled π-flux after $t=400$ steps, the base residual $\Vert A_0\phi_{tot}-f_0\Vert_2/\Vert f_0\Vert_2=1.342\times10^{-6}$, against $5.336\times10^{-3}$ for static RG (3,976× reduction) and $1.040\times10^{-2}$ for the bare 2D wave (7,750× reduction). Both ratios check arithmetically.
- **Unstated:** $M_z$, $\Gamma_z$, time step, integrator, $f_0$, and whether "steps" means time steps or W-cycles.

### 3.4 Eigenvector-free setup: two analytical pitfalls (p. 24–25)

Building $P_z$ across all $\log_2L$ levels without a global eigensolver runs into two pitfalls.
1. *(Item 1 is empty in the rendering.)*
2. **Underdamped wave non-selectivity.**
   - In an underdamped second-order smoother ($\gamma^2<4\lambda$), every mode with $\lambda>\gamma^2/4$ decays at the same rate $e^{-\gamma t/2}$, so there is no frequency selectivity.
   - Setup filtering therefore uses strictly 1-hop **overdamped / Chebyshev polynomial smoothing** $X\leftarrow\prod_{j=1}^k(I-r_j^{-1}A_0)X$, with Lebedev–Finogenov (1971) root ordering.
   - It uses only local Gershgorin upper bounds $\lambda_{max}$ and a stop-band edge $\lambda_{lo}>\mu_{crit}$, so target modes at $\mu_{crit}$ are never attenuated.
   - *Assessment:* correct and elementary. The roots of $\ddot x+\gamma\dot x+\lambda x=0$ have real part $-\gamma/2$ when $\lambda>\gamma^2/4$.
3. **Inexact-MG inverse-iteration starvation.**
   - Updating test vectors by inexact multigrid, $X\leftarrow(I-E_{MG})A_0^{-1}X$, attenuates any missed valley by $(1-\rho_{bad})\ll(1-\rho_{good})$, "starving it by ~60×".
   - Re-randomizing coarse levels destroys valley alignment.
   - The cure is homogeneous nested Chebyshev smoothing followed by **direct test-vector restriction** $X^{(z+1)}=P_z^TX^{(z)}$ (Babich et al. 2010; Frommer et al. 2014).
   - *Assessment:* plausible and standard; this is the known bootstrap-AMG starvation pitfall. With $\rho_{good}\approx0.45$ and $\rho_{bad}\approx0.994$ my estimate of the ratio is ~98; the paper's ~60× depends on unstated rates.

### 3.5 Algorithm 2 — Nested-Chebyshev + $O(\log L)$-Reduced Channel-GS + Restricted-TV $O(N)$ W-Cycle AG-MG (Mode I), p. 25

```
Require: critical shifted operator A_0 on an L×L grid; minimal N_v = 2 d_h = 8;
         nested intervals [λ_lo^(m), λ_max] with λ_lo^(m) > μ_crit.
Ensure:  hierarchy {P_z, A_{z+1}}_{z=0}^{Z-2} and an O(N) W-cycle solver.

 1: initialise N_v = 8 random (or warm-started from t − Δt) test vectors X^(0) ∈ R^{(L² d_h) × 8}
 2: for nested stage m = 1, …, M_nest do
 3:    apply strictly 1-hop local Chebyshev sweeps on [λ_lo^(m), λ_max] to X^(0)
 4:    orthonormalise the 8 columns via 8×8 Gram–Schmidt
       (28 scalar inner products aggregated in O(log L) hops over the existing b_rg = 2 pyramid tree)
 5: end for
 6: for level z = 0, 1, …, Z−2 do
 7:    if z ≥ 1 then
 8:       apply 4 strictly 1-hop coarse Chebyshev sweeps to X^(z)
 9:    end if
10:    P_z ← BlockQR_{2×2}(X^(z));  A_{z+1} ← P_z^T A_z P_z  (5-point Galerkin);  X^(z+1) ← P_z^T X^(z)
11: end for
12: execute multilevel W-cycle (γ_cyc = 2 visits per coarse level;
    total work Σ_{z=0}^{Z-1} (2/4)^z W_0 < 2 W_0 = O(N))
```

**Hyperparameters stated (Algorithm 2, Table 4 caption, Remark 4.7).**
- $d_h=4$, $N_v=8$ (so $n_c=8$ columns per block at every level), $\mu_{crit}=0.01$.
- Smoother: 2 pre + 2 post sweeps with $\omega=0.14$, called "weighted Jacobi", but the baseline formula $\rho_{bare}=(1-0.14\cdot0.01)^4$ is that of Richardson $I-\omega A_0$.
- Cycle: W-cycle, $\gamma=2$.
- Levels $=\log_2L$ (Lvls column: 3, 4, 5, 6 for $L=8,16,32,64$).
- $\lambda_{max}$ from Gershgorin.
- Cold start at $L=64$: $\lambda_{lo}=0.016$, ~48 matvecs.
- Gram–Schmidt: 8×8 with 28 cross inner products.

**Not stated:**
- $M_{nest}$, the $\lambda_{lo}^{(m)}$ schedule, the Chebyshev degree per stage;
- the coarse-level Chebyshev interval;
- the coarse-level smoother and its $\omega_z$, and the coarsest-level solver;
- the cycle count and the protocol for measuring $\rho_{2G}$ and $\rho_W$ (asymptotic or finite-average);
- the random distribution of test vectors.

**My reimplementation (`check_agmg_wcycle.py`), with my explicit choices.**
- Nested stages $(\lambda_{lo},\deg)=(0.6,12),(0.25,16),(0.1,24),(0.04,32),(0.02,48)$, each followed by QR.
- Coarse: 4-degree Chebyshev on $[0.05\lambda_{max}(A_z),\lambda_{max}(A_z)]$.
- Coarse smoother: Richardson with $\omega_z=1/\text{Gershgorin}(A_z)$; coarsest level solved exactly.
- Rates measured asymptotically by power iteration.

| Case | levels / dims | $\rho_{2G}$ (mine) | paper | $\rho_W$ (mine) | paper | speedup (mine) | paper |
|---|---|---|---|---|---|---|---|
| uniform π, $L=8$ | 3 / [256,128,32] | 0.397 | 0.397 | 0.436 | 0.447 | 148× | 143.6× |
| uniform π, $L=16$ | 4 / [1024,512,128,32] | 0.445 | 0.443 | 0.530 | 0.540 | 113× | 109.9× |
| scrambled π, $L=16$ | 4 | 0.445 | 0.443 | 0.531 | 0.541 | 113× | 109.7× |
| scrambled π, $L=32$ | 5 / [4096,…,32] | 0.446 | 0.446 | 0.560 | 0.570 | 103.5× | 100.2× |

So **the 2-slot AG-MG results of Table 4 are reproducible** to within ~0.01 in $\rho$. This also indicates the smoother really is Richardson $I-0.14A_0$: true Jacobi with $D=\mathrm{diag}(A_0)\approx2.84$ would change everything.

**Work accounting.**
- The claim $\sum_z(2/4)^zW_0<2W_0$ assumes per-level work shrinks by 4 at every coarsening. It does not.
  - At $z=0\to1$ the dof per site doubles ($d_h=4\to n_c=8$), so the total dof only halves.
  - Coarse stencils carry dense $8\times8$ blocks: 40 nnz/row, versus 5 (Landau gauge, $U=\pm I$) or 17 (scrambled, dense $4\times4$) on the fine level.
- Measured for $L=32$ scrambled: dims $[4096,2048,512,128,32]$, nnz/row $[17,40,40,40,24]$. Weighted by W-cycle visits $(1,2,4,8,16)$, the nnz-work per W-cycle is about **$5.3\times W_0$** (scrambled fine level, $W_0$ = fine matvec), or about **$15.6\times W_0$** for the sparse Landau-gauge fine level.
- Still $O(N)$, since the geometric ratio for $z\ge1$ is $2/4$, but the constant is understated by roughly 2.5–9×.
- Consequence: the "W speedup" $=\ln\rho_W/\ln\rho_{bare}$ compares **per-cycle** rates with a 4-sweep fine-level baseline. It is **not work-normalized**. Counting 4 smoothing matvecs plus 1 residual per visit, a W-cycle costs about 6.4× (scrambled) to about 19× (Landau gauge) the work of the 4-sweep baseline, before transfers. Work-normalized speedups are therefore roughly 5–16×, not about 100×.

### 3.6 Remark 4.7 (Communication-vs-Width Pareto Frontier and Online Warm-Start Amortization), p. 25

**(a) Statement.**
- Honest communication accounting: forming the $8\times8$ Gram matrix in Algorithm 2 needs 28 scalar inner products. That is not strictly 1-hop local, but it can be done in $O(\log L)$ hops by tree reduction on the existing $b_{rg}=2$ pyramid, with zero all-to-all links.
- Comparison with §6 gives a "Communication-vs-Width Pareto Frontier":
  - **Mode I (§4.2, minimal width, pyramid-reduced):** $N_v=2d_h=8$ with $O(\log L)$-reduced 8×8 GS keeps exact minimal width and a "100×–143.6× W-cycle speedup all the way to $L=64$".
  - **Mode II (§6, zero cross-channel GS, strictly 1-hop):** removing all $O(N_v^2)$ cross-channel GS reductions gives a strictly 1-hop setup, using analytical Chebyshev amplitude bounds or an optional $O(1)$ per-column RMS guard. The cost is Babich–Frommer oversampling $N_v=2d_h+4=12$; results are 108.7× at $L=16$ and 47.7× for a 3-grid V-cycle.
- Cold-start fine-grid Chebyshev down to $\lambda_{lo}=0.016$ at $L=64$ needs polynomial degree $O(L)$ (~48 matvecs). The reason: the first excited π-flux mode lies only $\Delta\lambda_{64}=\frac1{\sqrt2}(\frac{2\pi}{64})^2=0.0068$ above $\mu_{crit}=0.01$. This cost can be amortized over time, or accelerated by gauge-equivariant neural-preconditioner warm starts (Lehner & Wettig 2024; Pfahler et al. 2026).
- Evolving gauges during RELAX ($\varepsilon=0.05$ rad/edge drift, $L=32$ scrambled π-flux):
  - with 0 refresh sweeps, $\rho_W$ stays at 0.735 (55×);
  - 8–12 strictly 1-hop warm-start Chebyshev sweeps recover $\rho_{2G}=0.486$, $\rho_W=0.624$ (84.3×, full 5-level recovery);
  - this amortizes online refresh to $O(1)$ per step.

**(b) Meaning.** Global reductions trade against coarse-space width. The setup can be maintained online when links drift slowly, the Davis–Kahan-type argument made in Thm 6.14(4).

**(c) Proof.** None; it is a remark backed by numbers. The Chebyshev degree scaling, $\deg\sim\sqrt{\lambda_{max}/\lambda_{lo}}\sim L$ because $\lambda_{lo}\sim L^{-2}$, is standard Chebyshev acceleration theory.

**(d) Assessment.**
- $\Delta\lambda_{64}$: the exact value $4-2\sqrt{\cos^2(2\pi/64)+1}-(4-2\sqrt2)=0.006802$; the quadratic approximation gives 0.006815. ✓
- The first excited mode sits at $0.0168>\lambda_{lo}=0.016$, consistent.
- The warm-start figures check: $\ln0.735/\ln\rho_{bare}=54.9$ ✓ and $\ln0.624/\ln\rho_{bare}=84.2$ ✓ (84.3 reported, rounding).
- "100×–143.6× all the way to $L=64$" is selective. In Table 4, uniform π-flux at $L=32$ gives **84.0×**, scrambled flat at $L=64$ gives 71.5×, and flat gives 73.7–110.8×. It holds for scrambled π-flux at all sizes and uniform π-flux at $L=8,16,64$.
- "28 scalar inner products" counts only the $\binom82$ cross terms; the 8 norms add 8 more reductions unless fused (minor).

**(e) Numbers:** as listed above. The ledger adds "6–12-sweep warm-start 84.3×–109.1×", where 109.1× is from §6 ($L=12$, 6 sweeps).

### 3.7 Table 4 (pp. 25–26) — reproduced in full

*Caption (verbatim content):*
- Controlled FP64 AG-MG verification ($d_h=4$, $\mu_{crit}=0.01$, eigenvector-free Mode I setup).
- Each multigrid cycle uses 2 pre + 2 post weighted Jacobi sweeps ($\omega=0.14$), compared with the matched 4-sweep bare baseline $\rho_{bare}=(1-0.14\times0.01)^4=0.99441$ (equivalent to $\rho^{(1)}_{bare}\approx0.9986$ per sweep).
- *Static Cap* measures $\Vert P_{stat}^Tv_0\Vert_2^2$ for a random unit ground vector $v_0$ in the $2d_h=8$-fold degenerate π-flux subspace (worst-case Valley-2 hits 0.1250; scrambled π-flux averages 0.239–0.262).
- Speedup is $\ln\rho_W/\ln(\rho_{bare})$.

| Gauge Regime | $L$ | Lvls | $\lambda_1$ | Static Cap | 2-Slot Cap | $\rho_{Stat}$ | $\rho_{1\text{-Slot}}$ | $\rho_{2\text{-Slot}}$ (2G / W) | W Speedup |
|---|---|---|---|---|---|---|---|---|---|
| Flat ($H_p=+I_4$) | 8–64 | 3–6 | 0.000 | 1.000 | 1.0000 | 0.387–0.460 | 0.387–0.464 | 0.377–0.449 / 0.488–0.662 | 73.7–110.8× |
| Scrambled Flat | 8, 64 | 3, 6 | 0.000 | 0.294, 0.263 | 1.0000 | 0.993, 0.953 | 0.387, 0.522 | 0.374, 0.446 / 0.535, 0.670 | 111.6, 71.5× |
| Uniform π-Flux | 8, 16 | 3, 4 | 1.172 | 0.622, 0.729 | 1.0000 | 0.989, 0.976 | 0.994, 0.980 | 0.397, 0.443 / 0.447, 0.540 | 143.6, 109.9× |
| Uniform π-Flux | 32, 64 | 5, 6 | 1.172 | 0.379, 0.323 | 1.0000 | 0.965, 0.949 | 0.962, 0.953 | 0.528, 0.439 / 0.625, 0.564 | 84.0, 102.3× |
| Scrambled π-Flux | 8, 16 | 3, 4 | 1.172 | 0.254, 0.243 | 1.0000 | 0.993, 0.969 | 0.991, 0.953 | 0.397, 0.443 / 0.447, 0.541 | 143.5, 109.7× |
| Scrambled π-Flux | 32, 64 | 5, 6 | 1.172 | 0.239, 0.262 | 1.0000 | 0.955, 0.951 | 0.954, 0.949 | 0.446, 0.440 / 0.570, 0.565 | 100.2, 101.8× |
| Domain Wall (+I/−I)† | 16, 32 | 4, 5 | 0.090, 0.029 | 0.986 | 1.0000 | 0.898, 0.753 | 0.478, 0.471 | 0.436, 0.456 / 0.653, 0.761 | 76.0, 48.8× |
| Rough SO(4) ($\sigma_F=0.25$) | 16, 32 | 4, 5 | 0.077, 0.085 | 0.980 | 1.0000 | 0.824, 0.858 | 0.550, 0.623 | 0.466, 0.488 / 0.662, 0.692 | 73.5, 65.8× |
| Rough SO(4) ($\sigma_F=0.60$) | 16, 32 | 4, 5 | 0.321, 0.341 | 0.840 | 1.0000 | 0.897, 0.920 | 0.900, 0.905 | 0.660, 0.741 / 0.745, 0.804 | 52.4, 39.0× |
| Haar SO(4) Glass | 8–32 | 3–5 | 0.588–0.493 | 0.168–0.287 | 1.0000 | 0.968–0.940 | 0.835–0.828 | 0.689–0.729 / 0.708–0.775 | 45.5–61.5× |

† The label is typeset as "$(+\frac{I}{-}I)$". I read it as a $+I/-I$ (flat / π-flux) domain wall. The construction is not defined in the paper.

**Consistency checks (mine, `ln ρ_W / ln ρ_bare`).**
- **Every row reproduces its speedup from its $\rho_W$ except Flat.** The flat row's minimum $\rho_W=0.488$ implies **128.0×**, but the reported maximum is 110.8×, which implies $\rho_W=0.5375$. One of the two ranges is wrong.
- $\rho_{Stat}$ and $\rho_{1\text{-Slot}}$ entries of 0.949–0.98 imply 3.6–9.3× per-cycle speedups. This contradicts:
  - "static RG collapses to 1.0× speedup" (abstract; ledger "1.000×");
  - "1.1×" (§6.4 p. 44);
  - "zero speedup" (Thm 4.5(3));
  - the Xu–Zikatanov bound $\rho\ge0.9888$ for any block-rank-$d_h$ prolongator on π-flux (§3.1 above).
  - My exact asymptotic computations give $\rho=\rho_{bare}$ (1.0×) for both. Most likely the table reports finite-cycle averages for these columns. **A reimplementation must fix and declare the measurement protocol.**
- **Static Cap.**
  - "Worst-case Valley-2 hits 0.1250" contradicts Thm 4.5's "annihilates Valley 2" (I get 0 with plain Landau averaging).
  - "Random unit ground vector": single random draws, such as 0.622 and 0.729 for uniform π-flux, can exceed the mean ($\le0.5$ for any rank-$d_h$ $P$), so these values are noisy single samples.
  - $P_{stat}$ in a scrambled gauge is evidently non-covariant (it ignores the gauge), hence ~0.25.
- **2-Slot Cap = 1.0000 everywhere** means the converged test-vector span contains the measured ground vectors. Since $\operatorname{im}P\supseteq\operatorname{span}X$ by construction, this measures test-vector convergence, not a property of the prolongator.
- **Gauge-equivalent rows disagree at $L=32$.** Scrambled π-flux is a gauge transform of uniform π-flux, so by Thm 4.6(3) the two should give the same rates up to test-vector randomness.
  - They agree at $L=8,16,64$: $0.397/0.447$ in both rows; $0.443/0.540$ vs $0.443/0.541$; $0.439/0.564$ vs $0.440/0.565$.
  - At $L=32$ they do not: uniform gives $0.528/0.625$ (84.0×) and scrambled gives $0.446/0.570$ (100.2×). My scrambled $L=32$ reproduction gives $0.446/0.560$.
  - The uniform $L=32$ entry most likely reflects one unconverged random setup. That is run-to-run variability, and the paper reports no seeds or spread.
- **$\omega=0.14$ versus the A.19 requirement $\omega\le1/\lambda_{max}$:** for flat, $1/\lambda_{max}(A_0)=1/8.01=0.1248<0.14$. Richardson still converges ($\omega<2/\lambda_{max}$), but A.19's hypothesis fails for the flat and scrambled-flat rows.
- **Scale-independence** (§3.0): since $\lambda_{min}(A_0)=0.01$ for all $L$, the baseline is $L$-independent. The speedup is the fixed rescaling $\lvert\ln\rho_W\rvert/\lvert\ln\rho_{bare}\rvert\approx178.4\,\lvert\ln\rho_W\rvert$, so it can grow with $L$ only if $\rho_W$ improves with $L$.

### 3.8 Theorem 4.8 (Regime Dichotomy: Lüscher Local Coherence vs. the Nonlinear Spin-Glass Hard Wall), p. 26; proof A.19 (p. 66)

**(a) Statement** (frustrated non-Abelian gauge–Higgs systems on $L\times L$ lattices).
1. *(Item 1 is empty in the rendering.)*
2. **Locally coherent frustration ($O(N)$ scale-independent regime).**
   - Hypothesis: the low-energy subspace of $A_0$ obeys **Lüscher Local Coherence** (Lüscher 2007). That is, low modes are approximated uniformly to error $\delta\ll1$ on every $2\times2$ block by a subspace of rank $r_{loc}\le n_c=2d_h$.
   - The paper says this is "proved for flat, gauge-scrambled flat, uniform/scrambled π-flux, coherent domain walls, and smooth Lattice-QCD roughness $\sigma_F\lesssim0.3$".
   - Conclusion: 2-Slot AG-MG achieves scale-independent contraction ($\rho_{2G}\approx0.44$–$0.49$, $\rho_W\approx0.54$–$0.69$, 66×–143× speedup up to $L=64$) with strictly $O(N)$ memory and $O(N)$ W-cycle work.
3. **Rough / Haar-random disorder (linear local-coherence degradation).**
   - As plaquette roughness $\sigma_F$ approaches Haar-random SO(4), local coherence degrades monotonically ($\rho_{2G}:0.44\to0.49\to0.74$).
   - $n_c=2d_h=8$ occupies 50 % of each $2\times2$ block, keeping 45×–61× linear speedup on localized Anderson pockets for $L\le32$.
   - The number of uncorrelated localized pockets grows as $\Theta(L^2)$, which "rules out asymptotic $L\to\infty$ fixed-rank global coherence".
4. **Fundamental nonlinear NP-hard spin-glass wall.**
   - No linear multigrid preconditioner, static or adaptive, eliminates exponential nonlinear free-energy barriers $\Delta F\sim L^\theta$ in strongly frustrated non-Abelian Higgs–gauge spin glasses.
   - Evidence: an FP64 run on an $8\times8$ Haar-random SO(4) lattice with quartic Higgs $\lambda=4.0$. Fifteen independent deterministic relaxations converge to **10 distinct** rugged metastable local minima ($E_{min}=18.8189$, $E_{max}=21.0917$, spread 2.2728).
   - Hence AG-MG accelerates *intra-basin* critical relaxation. *Inter-basin* barrier crossing needs stochastic Langevin sampling (§6) and principled ABSTAIN/UNKNOWN certification when $\mathcal R_{curv}>0$.

**(b) Meaning.** This marks where adaptive multigrid works (locally coherent low modes) and where no linear preconditioner can help (nonlinear multi-basin landscapes). It sets the honest scope of the AG-MG claims.

**(c) Proof walkthrough (A.19).**
1. **Two-grid bound.**
   - Setup: $A_0\succ0$ with spectrum $[\mu_{crit},\lambda_{max}]$; smoother $S=I-\omega A_0$ with $\omega\in(0,1/\lambda_{max}]$.
   - Xu–Zikatanov symmetrized smoother: $\bar M=\omega^{-1}(2I-\omega A_0)^{-1}\preceq\omega^{-1}I$.
   - Two-grid identity: $\Vert E_{2G}\Vert_{A_0}\le1-1/K_{approx}$, with $E_{2G}=S(I-P(P^TA_0P)^{-1}P^TA_0)S$ and
$$K_{approx}:=\sup_{e\ne0}\frac{\min_{e_c}\Vert e-Pe_c\Vert_2^2}{\omega\langle e,A_0e\rangle}=\sup_{e\neq0}\frac{\Vert(I-PP^T)e\Vert_2^2}{\omega\langle e,A_0e\rangle}\quad(P^TP=I).$$
   - Coherence hypothesis: there is a threshold $\Lambda_{cut}=\Theta(1)$ such that every $v\in\mathcal V_{low}=\mathrm{span}\{v_j:\lambda_j(A_0)\le\Lambda_{cut}\}$ satisfies $\Vert(I-P_{B_P}P_{B_P}^T)v|_{B_P}\Vert^2\le\delta^2\Vert v|_{B_P}\Vert^2$ on every block.
   - Split $e=e_{low}+e_{high}$ ($A_0$-orthogonal, eigen-decomposition). Then
     $\Vert(I-PP^T)e\Vert^2\le2\Vert(I-PP^T)e_{low}\Vert^2+2\Vert e_{high}\Vert^2\le2\delta^2\Vert e_{low}\Vert^2+\frac2{\Lambda_{cut}}\langle e_{high},A_0e_{high}\rangle\le\Big(\frac{2\delta^2}{\mu_{crit}}+\frac2{\Lambda_{cut}}\Big)\langle e,A_0e\rangle.$
   - So $\delta^2=O(\mu_{crit}/\Lambda_{cut})$ gives $K_{approx}=O(1/(\omega\Lambda_{cut}))$, independent of $L$, and $\rho_{2G}\le1-c_0$.
   - Work: $b_{rg}^2=4$ coarsening with fixed $n_c$, so the W-cycle visits $\sum_z2^z(N/4^z)<2N$ coarse vertices, i.e. $O(N)$.
2. **Haar disorder.** For Haar-random SO(4) fields the covariant Laplacian shows Anderson-type localization of low modes in uncorrelated pockets of size $\xi_{loc}=O(1)$; their count is $\Theta(L^2/\xi_{loc}^2)=\Theta(L^2)$. $N_v=8$ global test vectors "can capture at most $O(1)$ independent localized states simultaneously … without mixing them", so $\delta\to O(1)$ as $L\to\infty$. Finite $L\le32$ still gives 45–61× because $n_c=8$ spans half of each 16-dimensional block.
3. **Spin-glass wall.**
   - Energy: $E(\phi)=\frac{c^2}2\langle\phi,-\Delta_U\phi\rangle+\sum_i\frac\lambda4(\Vert\phi_i\Vert^2-1)^2$.
   - Any linear preconditioner $M_{MG}^{-1}\succ0$ in $\dot\phi=-M_{MG}^{-1}\nabla E$ preserves the set of critical points and the Morse index of each minimum, because $M^{-1}\nabla^2E(\phi^*)$ is similar to $M^{-1/2}\nabla^2EM^{-1/2}\succ0$ (Sylvester's law of inertia).
   - The paper concludes the flow "remains strictly trapped inside the attraction basin of whichever metastable local minimum contains its initialization and can never tunnel across $\Delta F>0$".

**(d) Rigor assessment.**
- **Part 2's bound is the standard two-grid theory**: the Xu–Zikatanov identity plus Lüscher / Brannick–Frommer local coherence, and it is correctly executed *given* the coherence hypothesis. Caveats:
  - (i) "as proved for … coherent domain walls and smooth roughness $\sigma_F\lesssim0.3$" overclaims. Only flat (trivially) and uniform/scrambled π-flux (Thm 4.5) have arguments. Domain walls and rough fields are numerical only.
  - (ii) With $\mu_{crit}$ fixed, $L$-independence is not remarkable: the bare smoother is $L$-independent too (§3.0). The meaningful uniformity would be as $\mu_{crit}\to0$, and then the hypothesis $\delta^2=O(\mu_{crit})$ becomes increasingly demanding.
  - (iii) The constant is weak. For smooth modes $\delta^2\sim\Lambda_{cut}$ roughly, so the optimal $\Lambda_{cut}\sim\sqrt{\mu_{crit}}=0.1$ and $K\sim1/(0.1\omega)\approx70$. That is far from the measured $\rho_{2G}\approx0.45$, which reflects the exact 2-slot capture on π-flux rather than this bound.
  - (iv) A.19 assumes $\omega\le1/\lambda_{max}$, which fails for flat lattices with $\omega=0.14$ (§3.7).
  - (v) The quoted ranges ($\rho_W$ 0.54–0.69 versus speedups up to 143×) are inconsistent: 143× needs $\rho_W=0.447$. Also, the domain wall at $L=32$ is placed in the coherent class, yet Table 4 gives it $\rho_W=0.761$ (48.8×), outside the quoted $\rho_W\le0.69$ / $\ge66\times$ range.
- **Part 3 is heuristic.**
  - Anderson localization of low modes for Haar-random SO(4) 2D covariant Laplacians is plausible, but asserted.
  - The key step is wrong in its stated form. With block-QR aggregation, each block gets its own 8 local columns, so 8 global test vectors (superpositions of many localized modes) *can* represent different localized pockets in different blocks.
  - The real failure mechanism is that the low-mode space restricted to a block can have effective local rank $>8$: many distinct low modes with dissimilar local patterns.
  - "Rules out asymptotic fixed-rank coherence" is not proved, and the numerics stop at $L=32$.
- **Part 4: the core is correct, the conclusion overstated.**
  - Correct: a fixed SPD preconditioner turns gradient flow into a gradient flow in another metric. Critical points and Morse indices are unchanged (Sylvester), and $E$ still decreases monotonically.
  - Incorrect: "remains trapped in the attraction basin of whichever minimum contains its initialization". **Basins of attraction depend on the metric**, so a different preconditioner can send the same initial point to a different minimum. What survives: a descent flow cannot climb above its initial energy, so it stays in the connected component of $\{E\le E(\phi_0)\}$.
  - Scope: discrete-step or nonlinear (FAS) multigrid with large coarse corrections is not a gradient flow and is not covered.
  - "NP-hard" and "$\Delta F\sim L^\theta$" are imported from spin-glass lore (droplet scaling; Barahona 1982 for Ising spin glasses in 3D or 2D with field) and are not established for this continuous SO(4) gauge–Higgs model. "Free-energy" barriers are conflated with zero-temperature energy barriers.
  - The 15-run / 10-minima experiment shows non-convexity on one $8\times8$ instance. It does not test barrier scaling or hardness.

**(e) Numerical evidence.**
- Table 4 (rough, Haar rows).
- The $8\times8$ Haar-SO(4) Higgs glass: $\lambda=4.0$, 15 deterministic relaxations, 10 distinct minima, $E_{min}=18.8189$, $E_{max}=21.0917$, spread 2.2728. Unstated: $c$, $d_h$ (presumably 4), initialization, relaxation method, step size, tolerance for "distinct".
- §7.2 repeats "10/15 trajectories … energy spread 2.273" and cites "24×–61× linear intra-basin speedups" for Haar glasses. The 24× figure is from §6's Mode II ("24.1×–32.3× on haar_glass"); Mode I gives 45.5–61.5×.

---

## 4. Independent numerical checks performed by this reader

All in `../reader-scripts/D_checks/` (run with `python3 -I`):

| Script | What it checks | Result |
|---|---|---|
| `check_s5.py` | Lemma 4.1 over all 120×119 pairs; class table; Torture-Test mismatches | max $\mathcal M=0.5$, min $\Vert g-h\Vert^2=6$, table exact. $\mathcal M(P_C,g)=0.5$, $\Delta_C^2=6$; $\Delta_B^2=10$. $B_6^+$ example 2/3 < 0.75. |
| `check_spinodal.py` | (4.3) with random SO(6) links; (4.4) Hessian by FD; uniform-mode curvature; self-consistent thresholds; monotonicity | (4.3) to 1e-16. (4.4) exact on mean-zero modes. Uniform mode = KL curvature only. Self-consistent thresholds ≈3× the $\tilde w_0$ formula (ordering kept). Instability non-monotone in strain. |
| `check_piflux.py` | (4.7) by dense diagonalization; degeneracy; valley vectors and block restrictions; exact asymptotic two-grid rates (static / 1-slot / 2-slot) and finite-cycle averages | (4.7) to 1.1e-14. $\lambda_1=4-2\sqrt2$, multiplicity 2 per colour. Block Gram $=\frac4{L^2}I$. Static and converged 1-slot: $\rho_{2G}=0.99441=\rho_{bare}$ exactly. 2-slot: 0.397 ($L=8$), 0.449 ($L\ge16$). 10/30-cycle averages 0.63–0.85 for static/1-slot. |
| `check_agmg_wcycle.py` | Simplified Algorithm 2 (Mode I) with explicit choices; W-cycle asymptotic $\rho_W$; level dims and nnz | Reproduces Table 4's π-flux 2-slot $\rho_{2G}$ / $\rho_W$ within ~0.01. Coarse 5-point with 40 nnz/row. W-cycle nnz-work ≈5.3× (scrambled) to ≈15.6× (Landau) $W_0$, not $<2W_0$. |
| `check_pyth.py` | (4.11), $E_{AG\text{-}RG}=E_{RG}$, block-QR covariance; Stiefel property of the v1.0 form | Identities to 1e-15. $P^{(0)T}P^{(1)}\neq0$ for independent links. |
| inline | Table 4 speedup arithmetic; Remark 4.7 numbers; $\Delta\lambda_{64}$ | All rows consistent except Flat (0.488 ↔ 128×, reported max 110.8×). $\rho_{Stat}$ / $\rho_{1\text{-Slot}}$ imply 1.1–9.3×. |

---

## 5. Consolidated concerns (ranked)

1. **[major] Table 4's static/1-slot convergence factors conflict with asymptotic two-grid theory and with the paper's own claims.**
   - $\rho_{Stat}$ and $\rho_{1\text{-Slot}}$ of 0.949–0.98 imply 3.6–9.3× speedups.
   - The paper says "1.0×", "1.1×" and "zero speedup".
   - The Xu–Zikatanov identity, used by the paper in A.19, forces $\rho\ge0.9888$ for any block-rank-$d_h$ prolongator on π-flux.
   - My exact computation gives $\rho=\rho_{bare}$ exactly.
   - The numbers look like finite-cycle averages; the measurement protocol is unspecified.
2. **[major] Protocol 1B's UNSAT certificate is sound only for walks that do not revisit $s$ and do not pass through $t$.** The algorithm (line 5, plus $t$-absorption) explores a restricted walk class, while Thm 4.3 / Prop. 4.4 / Thm 5.4 frame it as unrestricted-walk G-STCON. Explicit counter-example in §2.4.
3. **[major] "Zero decoy contamination" holds for the pointer chain, not the opened gate set.** Non-simple shortest valid walks, which are allowed and needed for walk semantics, open edge sets containing wrong-holonomy sub-walks.
4. **[major] Theorem 4.2's thresholds are implicit, and the annealing bound is heuristic.**
   - $\mu_w^{spin}$ depends on the self-consistent equilibrium $\tilde w_*(\mu_w)$.
   - The final bound substitutes $\tilde w_0$; it is about 3× off in my test.
   - The ordering parameter is $\Delta^2/L^2$, not length.
   - The analysis is at $\lambda=0$.
   - Post-bifurcation "one-edge collapse" is not proved.
   - The paper's own "Honest Limitation" contradicts Thm 5.4 / Table 6's claim that the mechanism solves all Regime-1 instances.
5. **[major] Interpretation of "100×–143.6× scale-independent speedup".**
   - (a) It is a per-cycle rate ratio, not work-normalized; a W-cycle costs ≫ 4 fine sweeps, and Algorithm 2's $<2W_0$ work bound is understated (dense $8\times8$ coarse blocks, dof only halves at the first coarsening).
   - (b) The baseline is $L$-independent by construction ($\lambda_{min}(A_0)=\mu_{crit}$ fixed, $\xi=10$).
   - (c) The range is cherry-picked: uniform π-flux $L=32$ gives 84.0×, scrambled flat $L=64$ gives 71.5×.
6. **[minor] Table 4 internal inconsistencies.**
   - Flat row: $\rho_W=0.488$ implies 128×, but the maximum reported is 110.8×.
   - Uniform versus scrambled π-flux at $L=32$ (0.528/0.625 versus 0.446/0.570) differ although the two are gauge-equivalent. This points to setup variability, with no seeds or spread reported.
7. **[minor] Theorem 4.5(3) wording and numbers.**
   - The "zero speedup" conclusion is right, but the argument is only complete for uniform prolongators; the averaging argument above closes it.
   - "Top-4 block energy 0.8206" is impossible for the exact ground space (max 0.5), so it must refer to filtered test vectors (undefined).
   - "Static averaging annihilates Valley 2" contradicts the caption's "worst-case Valley-2 hits 0.1250".
8. **[minor] Theorem 4.8.**
   - Part 2 "as proved for domain walls / rough fields" is numerical only.
   - The Part 3 localization argument misdescribes block aggregation.
   - Part 4's "trapped in the basin of its initialization" is false as stated: basins are metric-dependent, and only the sublevel-set statement holds.
   - "NP-hard" and "$\Delta F\sim L^\theta$" are imported, not shown.
   - Part 2's quoted ranges do not match Table 4. 143× needs $\rho_W=0.447$, and the coherent-class domain wall at $L=32$ gives $\rho_W=0.761$ (48.8×).
9. **[minor] Prop. 4.4.**
   - NL-completeness is for directed graphs; the undirected symmetric case is in L (Reingold).
   - The pigeonhole "lower bound" is model-specific, not complexity-theoretic.
   - PSPACE-completeness needs a binary-encoded length bound; it is NP with a polynomial horizon.
10. **[minor] Gauge covariance of Protocol 1B is only for $\mathcal M$.** Snap$_{V_{disc}}$ is covariant only under $B^+_{d_m}$ gauge transformations.
11. **[minor] Critical-shift physics.**
    - $c^2$ is dropped in the EL equation.
    - The uniform-norm vacuum needs valley mixing across colours.
    - For non-vertex-transitive backgrounds the Higgs vacuum gives a site-dependent potential, so $\lambda_1$ needs an eigen-computation.
    - "$\lambda_{max}(A_0)\approx6.8$–8.0" mixes $K_0$ and $A_0$: π-flux $\lambda_{max}(A_0)=5.667$.
12. **[minor] "Dirac-valley" (Thm 6.14) is a misnomer** for band-bottom quadratic minima. The Dirac points of π-flux sit at mid-band ($\lambda=4$).
13. **[minor] Notation.**
    - (4.8) $\mathrm{St}(2d_z,4d_z)$ is literal only at $z=0$.
    - The v1.0 special form is not Stiefel unless $U^{(0)}=U^{(1)}$.
    - "Weighted Jacobi" is effectively Richardson.
    - $\omega=0.14>1/\lambda_{max}$ for flat, violating A.19's hypothesis.
14. **[minor] "Strictly local / 1-hop" claims hide global operations:** the overflow OR, hop clock and horizon, default-closed gates (Algorithm 1), and $O(\log L)$-depth prolong/restrict per step in Formulation B.
15. **[cosmetic]** Empty list items "1." in every theorem; (4.1) clipped at both margins; $\Theta(\frac1{\log^2}L)$ typesetting on p. 22; "Domain Wall $(+\frac I-I)$" label.

---

## 6. Reproducibility checklist for a reimplementer

| Item | Given in paper | Missing / ambiguous |
|---|---|---|
| Lemma 4.1 | everything | — |
| Torture Test 1 | topology, holonomies, lengths | node indexing beyond $s=0,t=1$; the corridor link factorization (only the products are given) |
| Mechanism 1A run | $\mu_w$ endpoints 0.40 → 0.018; reported min-$w$ values | $c$, $w_{min}$, $w_{max}$, $\tilde w_0$, $\lambda$, $\eta_q$, integrator, $\Delta t$, schedule, run length |
| Algorithm 1 | $\tau=0.75$, $K_m$ per test, $\Phi_s=I_6$, full pseudo-code | $H$; Snap implementation; Phase-2 gate-driving dynamics and $w_{max}$/$w_{min}$; test graphs; 15×15 NAG-Maze generator (§5.4 gives only the benchmark description) |
| A_0 | $K_0$, $\mu_{crit}=0.01$, $d_h=4$, Landau gauge for π-flux | construction of scrambled, domain-wall, rough ($\sigma_F$ definition) and Haar fields; how $\lambda_1$ is obtained |
| Algorithm 2 | $N_v=8$, block-QR 2×2, Galerkin, W-cycle $\gamma=2$, 2+2 sweeps $\omega=0.14$ (Richardson), 4 coarse Chebyshev sweeps, $\lambda_{lo}=0.016$ at $L=64$ cold start | $M_{nest}$, $\lambda_{lo}^{(m)}$ schedule, degrees, coarse intervals, coarse $\omega_z$, coarsest solver, $\rho$ measurement protocol, $P_{stat}$ definition, "top-k block energy" definition |
| Mode II (§6) | $N_v=12$, $k_{smooth}=36$, $\lambda_{lo}=0.12$, $\nu=2$, $\delta=0.01$ (Thm 6.14 / Table 11) | covered by the §6 reader |
| Formulation B run | $16\times16$ scrambled π, $t=400$ steps | $M_z$, $\Gamma_z$, $\Delta t$, integrator, $f_0$ |
| Spin-glass test | $8\times8$, Haar SO(4), $\lambda=4.0$, 15 runs | $c$, $d_h$, relaxation scheme, tolerance for "distinct minima" |

---

## 7. Notation glossary (§4)

| Symbol | Meaning |
|---|---|
| $\rho:S_5\hookrightarrow SO(6)$ | $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\operatorname{sgn}\sigma)$ |
| $B_d^+$ | signed permutation matrices in $SO(d)$; $\lvert B_6^+\rvert=23{,}040$ |
| $\mathcal M(P,Q)$ | resonance $\frac16\operatorname{tr}(P^TQ)=1-\frac1{12}\Vert P-Q\Vert_F^2$ |
| $P_\gamma$ | ordered path holonomy $\prod_{e\in\gamma}U_e$ |
| $g_{req}$ | required target holonomy |
| $\Delta^2$ | $\Vert P_\gamma-g_{req}\Vert_F^2$ (≥6 for invalid $S_5$ corridors) |
| $L$, $L_\gamma$ | corridor length (number of edges) in §4.1; lattice side in §4.2 |
| $w_e,\tilde w_e,q_e$ | gate conductance, normalized gate $\sigma(q_e)$, logit |
| $w_{min},w_{max},\Delta w$ | conductance bounds and range |
| $\tilde w_0$, $w_0$ | uniform KL prior and its conductance $w_{min}+\Delta w\tilde w_0$ |
| $\tilde w_*,w_*$ | uniform (equilibrium) gate value |
| $\mu_w$ | KL-gate weight (annealed) |
| $\mu_w^{spin}(\gamma)$ | spinodal threshold (4.5) |
| $E_s$, $E_s^{min}$ | horizontal strain energy; its minimum over interior frames |
| $E_{1A}$ | Mechanism 1A energy (4.2) |
| $V_{orth}$ | $\sum\frac\lambda4\Vert\Phi^T\Phi-I\Vert_F^2$ |
| $K_m$ | number of mem heads = slots per vertex |
| $K_{hom}(i)$, $K_{hom}$ | number of distinct group elements reachable at $i$ within $H$ hops ($t$-avoiding); max over $i$ |
| $\tau_{match}$ | 0.75, the resonance threshold |
| $H$ | horizon (hops) |
| $F_\ell$ | active frontier at hop $\ell$ |
| $\Phi_i^{(k)}$ | frame in slot $k$ at vertex $i$ |
| $(\pi_i^{(k)},\sigma_i^{(k)})$ | parent vertex and parent slot pointer |
| $Q_{in}$ | transported frame $U_{vu}\Phi_u^{(k_u)}$ |
| $\Delta_{max}$ | max degree |
| $\tilde{\mathcal G}=V\times G$ | covering (derived) graph |
| $L^*$ | shortest valid walk length |
| $T_{passes}$ | number of passes |
| $K_0=-\Delta_U$ | covariant Laplacian (unit weights, periodic $L\times L$) |
| $\lambda_1$ | $\lambda_{min}(K_0)$ |
| $\mu_{crit}$ | 0.01, the regularizing shift |
| $\xi$ | $\mu_{crit}^{-1/2}=10$ |
| $A_0$ | $K_0+(\mu_{crit}-\lambda_1)I$ |
| $d_h$ | 4, the base colour dimension |
| $d_z$ | channel dimension at level $z$ |
| $n_c$ | $2d_h=8$ coarse channels per block |
| $H_p$ | plaquette holonomy; $H_p=-I_{d_h}$ is π-flux |
| $(k_x,k_y)$ | magnetic Brillouin zone $[-\frac\pi2,\frac\pi2)\times[-\pi,\pi)$ |
| $\lambda_\pm(k)$ | Bloch bands (4.7) |
| $v_1,v_2$ | Valley 1 at $(0,0)$, Valley 2 at $(0,\pi)$ ground modes |
| $B_P=ch(P)$ | $2\times2$ child block of coarse vertex $P$ |
| $P_{B_P}=[P^{(0)}P^{(1)}]$ | block Stiefel prolongator (Slot 0 Scaling, Slot 1 Wavelet/Valley-2) |
| $P_z$ | level-$z$ prolongator |
| $A_{z+1}=P_z^TA_zP_z$ | Galerkin coarse operator |
| $\mathbf P_{0\leftarrow z}$ | $P_0\cdots P_{z-1}$ |
| $\phi_{tot}$ | additive total base field |
| $L_{AG}$ | Formulation B Lagrangian |
| $M_z,\Gamma_z$ | level masses and damping |
| $f_0$ | base source |
| $E^{\perp(P)}_{AG\text{-}RG}$ | Formulation A cell energy (4.9) |
| $E^{\perp(P)}_{RG}$ | v1.0 cell (3.16) |
| $w_\perp(z)$ | inter-layer stiffness |
| $\varepsilon_c$ | Haar signs |
| $U^{(0)}_{P,c},U^{(1)}_{P,c}$ | Slot-0 / Slot-1 vertical links |
| $X^{(z)}$ | test vectors at level $z$ |
| $N_v$ | number of test vectors (8 in Mode I, 12 in Mode II) |
| $M_{nest}$ | number of nested Chebyshev stages |
| $\lambda_{lo}^{(m)},\lambda_{max}$ | Chebyshev stop-band interval |
| $\gamma_{cyc}$ | 2 (W-cycle) |
| $W_0$ | fine-level work |
| $\rho_{bare}$ | $(1-\omega\mu_{crit})^4=0.99441$ |
| $\rho_{2G},\rho_W,\rho_{Stat},\rho_{1\text{-Slot}}$ | contraction factors (2-grid, W-cycle, static, 1-slot) |
| Static Cap | $\Vert P_{stat}^Tv_0\Vert^2$ |
| 2-Slot Cap | same with the 2-slot $P$ |
| $\sigma_F$ | plaquette roughness (undefined in §4) |
| $\delta$ | local-coherence error |
| $r_{loc}$ | local rank |
| $\Lambda_{cut}$ | coherence cutoff |
| $K_{approx}$ | approximation constant |
| $\bar M$ | XZ symmetrized smoother |
| $\omega$ | smoother weight 0.14 |
| $\xi_{loc}$ | localization length |
| $\Delta F\sim L^\theta$ | free-energy barrier scaling (asserted) |
| $\mathcal R_{curv}$ | curvature residual (§3/§5) |

---

## 8. Cross-references

- **§3:**
  - Def. 3.3 and Table 2: mem heads, $d_m=6$, $\beta^{mem}=\mu_U^{mem}=0$.
  - (3.4), (3.10): KL gate.
  - Thm 3.7 / (3.16): $E_{RG}^\perp$, reduced exactly by Thm 4.6.
  - Thm 3.11 / Lemma 3.12: $V_{disc}$, $B_d^+$.
  - Thm 3.14: coupled lock $\epsilon_{mem}<\frac12$.
  - Thm 3.15: error non-accumulation.
  - Thm 3.19: Higgs vacuum, origin of the $-\lambda_1$ shift.
  - Prop. 3.20(3): KL-gate equilibrium (3.35), relevant to $\tilde w_*$.
- **§5:**
  - Thm 5.4 and Table 6: full four-regime complexity, summarized by Prop. 4.4; proof in App. B; includes the conflicting claim that Mechanism 1A solves all Regime-1 instances.
  - Thm 5.6: 3-bit in-state flux latch, the $K_m=1$ flat limit of Protocol 1B.
  - Thm 5.2: $\rho(\sigma)=\mathrm{diag}(P_\sigma,\det P_\sigma)$.
  - §5.4 E5 NAG-Maze (Thm 5.18, Table 8): source of the 15×15 NAG-Maze rows in Table 3.
  - Table 5: complexity regimes.
- **§6:**
  - Thm 6.13: Volume-Matched RG, $\lambda_2=\Theta(1/\log^2L)$.
  - Thm 6.14 and Table 11: Mode II zero-allreduce AG-MG, Tier-1 / Tier-2, $N_v=12$, warm start 109.1×; "Dirac-valley" wording; "24.1×–32.3× on haar_glass".
  - (6.31): Tier-1 energy matched by Formulation A at $s_{P,c}=\frac12$.
  - Thm 6.8: isotropic snap.
  - §6.4 text: "static block-spin collapses to 1.1×".
- **§7:**
  - Table 12 ledger rows "4 (Lem 4.1, Thm 4.2)", "4 (Thm 4.3)", "4, 6 (Thms 4.5, 4.6, 6.14)".
  - §7.2 hard walls 3 (pigeonhole / complexity) and 4 (nonlinear spin-glass wall).
  - Table 13 Gate 1 ("π-flux AG-MG ≥ 100× speedup", which uniform π-flux at $L=32$ in Table 4 already fails at 84×; "Multi-Path E5 NAG-Maze").
- **Abstract** items (i) and (ii) summarize this section. The "1.0×" static-RG and "100×–143.6×" claims are discussed above.
- **Appendix A.14–A.19** (pp. 62–66) are the proofs covered here.
