> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader A — Front matter, §1 Introduction, §2 Related Work (incl. Table 1 and §2.7), §7 (Table 12, hard walls, Gates A–E, Table 13, §7.4), References

Paper: *Four-Dimensional Cortical Tensor Fields: A Multiscale Lattice Gauge–Higgs–Gyroscopic Field Theory for Structured Computation, Memory, and Scalable Local Learning* (4D-CTF v1.1, 82 pp., Typst PDF). Author line: "4D-CTF Foundational Theory Research Collective" (anonymous), "Foundational Theory Monograph & Controlled Numerical Verification Suite (v1.1)", dated December 2026. No code/data availability statement anywhere in the paper.

My pages: 1–8 (abstract, TOC, §1, §2) and 46–53 (§7, references). I also read pp. 9–12 for orientation and cross-checked every number in Table 12 and §7.2 against the body text (pp. 12–46) and appendices (pp. 54–82).

Method: page images are authoritative (rendered at 200–220 dpi and zoomed for Tables 1, 12, 13 and §7.2–7.3). The text extraction (`page_NN.txt`) was used only for grepping. Every number below was read from the images. Where a body source exists, its page is given.

**Rendering glitches (cosmetic, not counted as errors):**
- Empty list items "1." appear before the contributions list (p4), before the hard walls (p47) and inside many theorem enumerations. So the five contributions are numbered 2–6 and the five hard walls are numbered 2–6. Gates A–E start with an empty bullet.
- Typst parsed "a/b" with thousands separators as fractions. "1, 056/1, 056" renders as "1, (056/1), 056", so it means **1,056/1,056**. Likewise "2, 000/2, 000" means **2,000/2,000** and "0/2, 000" means **0/2,000**.
- "Ω(1/|β|)" renders as "Ω(1/| β |)" with the bar inside the fraction.
- In contribution 4, "REG/NC¹, DSPACE(n)/P/NL" renders as stacked fractions. §5.1 (Table 5) confirms the intended classes are REG, NC¹, DSPACE(n), P and NL.
- In hard wall 2, $D > S_{bits}/\log_2 k$ renders as $\frac{S_{bits}}{\log_2}k$, and $D \le O(b\,d^2/\log k)$ renders as $O(b\frac{d^2}{\log}k)$. Appendix B.5 confirms the intended forms.
- In contribution 5, $\Theta(1/\log^2 L)$ renders with $L$ outside the fraction.
- Eq. (3.6) on p10 overflows the page margins. Its last term is $E_{mc}(\phi^{mem},\phi^{comp})$.
- Bibliography slips: "Wu, H.- tieng" should be Hau-tieng Wu. Several published papers carry "[Preprint]" (e.g. Alleman 2024 PNAS, Liboni 2025 PNAS). Leading zeros are dropped from article numbers: Brannick "p. 41601" (041601), Favoni "p. 32003" (032003), López-Pastor "p. 31020" (031020), Lehner & Wettig 2024 "p. 34517" (034517), Lüscher "JHEP 707, p. 81" (0707:081). Some entries lack author initials (Barbero ×2, Behrouz ×2).

---------------------------------------------------------------------------------------------------

## 0. Orientation: objects from §3 (pp. 8–12) needed to read my range

**Cellular complex (Def. 3.1, Prop. 3.2).** The sensory base layer $z=0$ is an $X_0\times Y_0$ grid. Set $L:=\max(X_0,Y_0)$, $N:=X_0Y_0$ and $Z:=\lceil\log_2 L\rceil+1$ scales. The complex is $\mathcal K=(\mathcal V,\mathcal E,\mathcal P,\mathcal C)$:
- 0-cells: $\mathcal V=\bigsqcup_{z=0}^{Z-1}\mathcal V_z$ with $\mathcal V_z=\{(x,y,z):0\le x<X_z,0\le y<Y_z\}$, $X_z=\lceil X_0/2^z\rceil$, $Y_z=\lceil Y_0/2^z\rceil$.
- 1-cells: $\mathcal E=\mathcal E_\parallel\sqcup\mathcal E_\perp$. Here $\mathcal E_\parallel$ is the horizontal 4-neighbour links, and $\mathcal E_\perp$ links parent $P=(X,Y,z+1)$ to its dyadic $2\times2$ children $\mathrm{ch}(P)=\{(2X+\alpha,2Y+\beta,z)\}$.
- 2-cells: horizontal squares $\mathcal P_\parallel$, intra-block pyramidal triangles $\mathcal P_\perp^{tri}$ and inter-block trapezoids $\mathcal P_\perp^{trap}$.
- 3-cells $\mathcal C$, three types:
  - Type A: square pyramid, 5 faces.
  - Type B: inter-block prism-wedge, 5 faces.
  - Type C: corner frustum-cube, 6 faces.

Prop. 3.2 bounds:
- $V_\Omega=|\mathcal V|<\tfrac43N+O(L)$.
- $\mathrm{diam}(\mathcal K)\le 2(Z-1)=O(\log L)$.
- $\deg\le 9$ (4 horizontal neighbours + 1 parent + 4 children).
- $0\le\lambda_{max}(-\Delta_U)\le 2\max_i\sum_j w_{ij}\le 18w_{max}$, a Gershgorin/Cauchy–Schwarz bound.

I checked the volume bound numerically: $16\times16\to341<341.3$ and $64\times64\to5461<5461.3$. For $45\times45$ the count is 2748 against $\tfrac43N=2700$, so the $O(L)$ correction matters.

"3+1 D" means 2 grid dimensions + 1 scale dimension $z$ (the pyramid) + 1 deliberation time $t$. It is not a 3D spatial lattice.

**Three-sector multi-head bundle (Def. 3.3).** The fiber decomposes as
$$\mathbb R^{d_z}=\mathbb R^{d_{sig}}\oplus\bigoplus_{k=1}^{K_{m(z)}}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_{c(z)}}\mathbb R^{d_c},\qquad \phi_i=(\phi_i^{sig},\phi_i^{mem},\phi_i^{comp}),\quad v_i=\dot\phi_i \tag{3.2}$$
with head dimensions $d_{sig},d_m,d_c\in\{4,6,8\}$. Here $d_m=6$ hosts $\rho:S_5\hookrightarrow SO(6)$.
$$U_{ij}=U_{ji}^T=\mathrm{blockdiag}\big(U^{sig}_{ij},\{U^{mem,(k)}_{ij}\}_{k=1}^{K_m},\{U^{comp,(r)}_{ij}\}_{r=1}^{K_c}\big)\in G_z:=SO(d_{sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}.\tag{3.3}$$
Link storage drops from $O(|\mathcal E|d^2)$ to $O(|\mathcal E|\,d\,d_h)$, where $d_h=\max(d_{sig},d_m,d_c)$.

Gates:
$$w_e^{(s)}=w^{(s)}_{min}+\Delta w^{(s)}\tilde w_e^{(s)},\qquad \tilde w_e^{(s)}=\sigma(q_e^{(s)}).\tag{3.4}$$

**Unified Lyapunov functional.**
$$L(\phi,v,q,U)=K(v)+E(\phi,w,U),\qquad K(v)=\tfrac12\sum_i\langle v_i,M_iv_i\rangle.\tag{3.5}$$
The mass is $M_i=\mathrm{blockdiag}(m_i^{(s)}I)$ with $m^{fast}=4^{z}\tau_0^2$ and $m^{slow}=4^{z}\tau_0^2e^{2\alpha_\tau z}$.
$$E=E_{pot}+E_s^{\parallel}+E_{RG}^{\perp}+E^{comp}_{YM}+E^{mem}_{disc}+E^{spec}_{anchor}+E^{comp}_{gate}+E^{(3)}_{cell}+E_{mc}\tag{3.6}$$
The terms are:
- Higgs potential: $E_{pot}=\sum_i\sum_s\big[\tfrac{\lambda_i^{(s)}}4(\|\phi_i^{(s)}\|^2-1)^2+\tfrac12\phi_i^{(s)T}A_i^{(s)}\phi_i^{(s)}\big]$.
- Horizontal matter–gauge strain: $E^\parallel_s=\tfrac{c^2}{2}\sum_{\{i,j\}\in\mathcal E_\parallel}\sum_s w^{(s)}_{ij}\|\phi_i^{(s)}-U^{(s)}_{ij}\phi^{(s)}_j\|^2$.
- $E^\perp_{RG}$: the inter-layer MH-FatRG cell (3.16).
- Wilson plaquette curvature on comp: $E^{comp}_{YM}=\sum_p\sum_r\beta_{comp}(z_p)\big(d_c-\mathrm{tr}(H_p^{(r)}H_p^{base,(r)T})\big)$ (3.7).
- Signed-permutation ℓ4 crystal on mem: $E^{mem}_{disc}=\tfrac{\mu_{disc}}4\sum_e\sum_k\big(d_m-\sum_{a,b}(U^{mem,(k)}_{e,ab})^4\big)$ (3.8).
- Spectral log-det Morse anchor on comp: $E^{spec}_{anchor}=-\tfrac12\sum_e\sum_r\mu_U^{comp}\ln\det\big(c_UI+\mathrm{sym}(U_e^{comp,(r)T}U_e^{base,(r)})\big)$ with $c_U>1$, default 1.1 (3.9).
- Binary-KL routing gate: $E^{comp}_{gate}=\sum_e\mu_w D_{KL}(\tilde w_e^{comp}\|\tilde w_e^{base})$ (3.10).
- 3-body clause potential: $E^{(3)}_{cell}=\sum_{a}\tfrac{\kappa_a}8\prod_{r=1}^3(1-\sigma_{a,r}\langle\phi^{comp}_{i_{a,r}},e_{a,r}\rangle)$.
- Boundary-only mem–comp readout: $E_{mc}=-\sum_{i\in\Omega_{read}\cup\Omega_{hipp}}\gamma_{mc}\langle\phi^{mem}_i,W_{mc}\tanh\phi_i^{comp}\rangle$.

**Table 2 (locked sector parameters, p11):**

| Sector | Connection $U^{(s)}$ | $\beta^{(s)}$ | $\mu^{(s)}_{disc}$ | $\mu^{(s)}_U$ | Interior $A^{(s)}_i$ | Role |
|---|---|---|---|---|---|---|
| sig | static prior $U^{sig,base}$ ($\eta^{sig}_U=0$) | 0 | 0 | slow prior | $\alpha^{sig}(z)I$ | uncorrupted chiral waveguide for sig→mem writes |
| mem | online discrete state (init $I_{d_m}$) | 0 | $>0$ ($\epsilon_{mem}<\tfrac12$) | 0 | $\alpha^{mem}(z)I$ | zero-bias non-Abelian register ($S_5\subset B_6^+$) |
| comp | dynamic continuous link | $>0$ | 0 | $>0$ (log-det) | symmetric $A^{comp}\in\mathrm{Sym}(d_c)$ | relational reasoning, KL routing, Bianchi detection |

**Dynamics.**
$$\dot\phi_i=v_i,\quad M_i\dot v_i=-\nabla_{\phi_i}E-\Gamma_iv_i+(G(U)v)_i+J_i(t)\tag{3.11}$$
$$\dot q_e=-\eta_q\nabla_{q_e}E,\quad \dot U_e=-\eta_U\,U_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E)\tag{3.12}$$
$$(G(U)v)_i=\Omega_i^{gyro}v_i+\sum_{j}\kappa_{ij}U_{ij}v_j,\quad \Omega^{gyro\,T}=-\Omega^{gyro},\ \kappa_{ji}=-\kappa_{ij}\tag{3.13}$$
Theorem 3.4 then gives
$$\dot L=-\sum v_i^T\Gamma_iv_i-\eta_q\sum\|\nabla_qE\|^2-\eta_U\sum\|\mathrm{grad}_UE\|_F^2\le0.\tag{3.14}$$

There are three phases:
- WRITE: surface drives in sig fire latches, which apply $O(d_m^2)$ Rodrigues writes on $U^{mem}$.
- RELAX: autonomous dissipation.
- READ: three-channel residual $(\mathcal R_{dyn},\mathcal R_{curv},\mathcal R_{obs}/\mathcal R_{task})$, with outputs COMMIT/SAT, CONTINUE or ABSTAIN/UNKNOWN.

**Lock ratio (Thm 3.14, eq. 3.25, p15):** $\epsilon_{mem}:=c_{mem}^2w^{mem}_{max}\|\phi_i^{mem}\|\|\phi_j^{mem}\|/\mu_{disc}$. The lock holds iff $\epsilon_{mem}<\tfrac12$, which is a saddle-node bifurcation. The paper proves this rigorously along coordinate-plane geodesics. Its extension to all oblique directions needs the inward-trapping condition (3.27). The paper itself says (p16) that the general-$d_m$ proof of (3.27) "remains an open analytical problem". It is verified only numerically on SO(6).

---------------------------------------------------------------------------------------------------

## 1. Abstract (p1) — CHECKLIST ITEM 1: the framing and the five core results (i)–(v)

### 1.1 Framing sentences (restated)
- **Diagnosis.** "Modern sequence models exhibit a structural tension across four foundational capabilities":
  - (a) constant-precision non-Abelian state tracking;
  - (b) geometric and multi-path routing under sub-quadratic spatial bandwidth;
  - (c) interference-free variable binding with stable episodic memory;
  - (d) scalable local credit assignment on non-Euclidean energy landscapes.
- **Object.** 4D-CTF v1.1 is "a unified multiscale 3+1 D lattice gauge–Higgs–gyroscopic field theory". It lives on a dyadic cellular pyramid ($b_{rg}=2$, max degree ≤ 9) carrying the bundle $G=SO(d_{sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$.
- **Mechanism of unification.** The unified Lyapunov functional is partitioned across three sectors:
  - linear signalling (sig);
  - curvature-free discrete-attractor memory (mem), with $\beta^{mem}=\mu_U^{mem}=0$ and ℓ4-regenerated hyperoctahedral registers $B^+_{d_m}$;
  - Yang–Mills-anchored computation (comp), with $\mu^{comp}_{disc}=0$ and a dimension-independent spectral log-det Morse barrier.

  The paper claims this "resolves the classical contradiction between Wilson-plaquette curvature smoothing and exact non-Abelian memory retention". It also claims to preserve an exact 3-cell discrete Bianchi identity and non-positive Lyapunov dissipation under zero-work chiral gyroscopic coupling.
- "We establish five core theoretical results, each paired with full proofs and controlled FP64/FP32 numerical theorem verifications on synthetic stress-tests (no web-scale empirical benchmarks are claimed)."

### 1.2 The five results (precise restatement with mapping to the body)

**(i) Exact Multi-Path Non-Flat Gauge Routing** (§4.1 Lemma 4.1, Thms 4.2–4.3; §5.1 Thm 5.4).
- *Spinodal-annealed KL-gating, Mechanism 1A.* "Unmodified" v1.0 energy severs shorter invalid decoys first. Thm 4.2 (p20) gives the fracture threshold
$$\mu_w<\mu^{spin}_w(\gamma):=\frac{c^2(\Delta w)^2\tilde w_*(1-\tilde w_*)}{w_*}\frac{\Delta^2}{L^2},\qquad \Delta^2=\|P_\gamma-g_{req}\|_F^2.$$
  Because $\mu^{spin}_w\propto\Delta^2/L^2$, shorter decoys fracture first and valid corridors ($\Delta=0$) never fracture.
- *$K_m$-head tropical covering-fiber wavefront, Mechanism 1B (Protocol 1B/Algorithm 1).* It uses strictly in-state parent-slot latches. It resolves multi-corridor $S_5$ mazes "up to a provably tight pigeonhole bound" $K_mT_{passes}=\Omega(K_{hom})$.
- *Four-regime complexity dichotomy:*
  - NL-complete for fixed-$G$ walks;
  - NP-complete for directed simple paths;
  - PSPACE-complete for scaling $S_k$.

**(ii) Adaptive Gauge Multigrid on Frustrated Bundles** (§4.2 Thms 4.5, 4.6, 4.8; §6.4 Thm 6.14).
- A "Two-Valley Magnetic Bloch Theorem" on π-flux lattices ($H_p=-I_{d_h}$) explains why static RG coarsening collapses to 1.0× speedup. Thm 4.5 (p23) gives $\lambda_\pm(k)=4\mp2\sqrt{\cos^2k_x+\cos^2k_y}$. The bottom $\lambda_1=4-2\sqrt2\approx1.17157$ is $2d_h$-fold degenerate, with two valleys at $(0,0)$ and $(0,\pi)$.
- "Dual penalty-coupled and additive 2-slot AG-MG operators" reduce identically to v1.0 on flat fields (0.000 discrepancy).
- 100×–143.6× scale-independent W-cycle acceleration up to $L=64$.
- 6–12-sweep online warm-start recovery.
- "Honestly demonstrating the nonlinear Haar-SO(4) spin-glass barrier wall."

**(iii) 3D Routing, Dynamic Binding, Variational Cortical–Hippocampal World Models** (§5.2–5.3: Thms 5.9–5.11, 5.12, Prop 5.13, Thms 5.14–5.15).
- Multi-Head Fat-RG ($K_{z+1}=2K_z$) eliminates apex bisection chokes in strictly $O(N)$ memory.
- Gauge-fiber role-filler binding gives 0.0% swap error over 250 noisy swaps.
- A globally coercive, Ramsauer-confined orthogonal Query/Value free energy $\mathcal F_{CH}$ with boundary-only cross-sector coupling "guarantees unconditional non-destructive mem locking ($\epsilon_{mem}<\tfrac12$) under 100× episodic drive spikes".
- Higgs spontaneous symmetry breaking with
$$\Delta E_{blur}=\frac{(\lambda-\lambda_{min}(A))^2}{4\lambda}>0\quad(\text{reduces to }\lambda/4\text{ at }A=0)$$
  prevents off-manifold multimodal averaging blur.

**(iv) Zero-Plateau End-to-End WRITE Trainability** (§6.2: Thms 6.5, 6.6, 6.8; Table 9).
- Ingredients: critically damped zero-ISI waveguides ($\gamma^*_{sig}=2\sqrt{\alpha_{sig}}$), envelope-normalized soft-peak surrogates, and a curriculum–homotopy schedule.
- These break an exact non-Abelian Haar-cancellation barren plateau governed by twisted transfer superoperators $\mathcal T_L,\mathcal T_R$.
- Result: random-initialized gates learn all 120/120 elements of $S_5$ and track 2,000/2,000 continuous dispersive tokens.

**(v) Scalable Local Riemannian Credit Assignment** (§6.1, §6.3: Prop 6.1, Thms 6.2–6.4, 6.9, 6.10, 6.12; Table 10).
- Weingarten-corrected Centered R-GEP achieves $O(1)$ memory and $O(\beta^2)$ bias with "absolute Hopf suppression".
- Single-Phase Score-Covariance Boltzmann R-GEP removes the $O(1/\beta)$ multi-well barrier-split blowup (568.6× variance reduction on frustrated SO(4)).
- Forward-Time Isospectral Echo PO-EP is "proven physically realizable with strictly passive positive damping $+\Gamma v$ via pre-recorded open-loop feedforward drive".

**Closing sentence.** "We conclude with a consolidated verification ledger, fundamental complexity and physical impossibility boundaries, and five concrete systems and scaling falsification gates required for future empirical deployment." The ledger is Table 12, the boundaries are §7.2 and the five gates are A–E in §7.3.

### 1.3 How the supporting proofs argue (main-text sketches and appendix)
- **(i) Spinodal threshold.** Gauge-transforming along the corridor reduces interior minimization to harmonic interpolation. This gives the series-resistor Schur complement $E_s^{min}=c^2\Delta^2/(2\sum_e w_e^{-1})$ (4.3). A second variation at uniform conductance, restricted to mean-zero modes, kills the rank-1 term and gives (4.4). Comparing that with the KL curvature $\mu_w/((\Delta w)^2\tilde w(1-\tilde w))$ gives (4.5). I re-derived the diagonal term $-c^2\Delta^2/(L^2w_*)$ and it matches.
  - This is a local linear-stability statement at the uniform state. The body itself concedes a metastable 2-cut failure on intertwined multi-loop graphs ("Honest Limitation of Mechanism 1A", p21).
- **Protocol 1B.** The resonance $\mathcal M(P,Q)=\tfrac16\mathrm{tr}(P^TQ)$ separates the identity (1) from every other $\rho(S_5)$ element (≤ ½; Lemma 4.1). I verified this exhaustively over 120×120 pairs: the max off-diagonal is exactly 0.5. The threshold is $\tau_{match}=0.75$. Induction on hop index shows exact latching when $K_m\ge K_{hom}$.
- **Pigeonhole bound.** Each vertex holds $K_m$ registers, so one pass forwards at most $K_m$ distinct group states. Hence $T_{passes}\ge\lceil K_{hom}/K_m\rceil$ (App. B.2). This is a counting tautology for the stated register model.
- **Complexity regimes** (App. B.2, p68):
  - Regime 1/2 is reachability on the lifted graph $V\times G$, which is NL (standard).
  - Regime 3 reduces from the NP-complete directed simple $s$–$m$–$t$ path problem (Fortune–Hopcroft–Wyllie 1980). Label every arc leaving $m$ by $(01)$ and all others by $I$, with target $g_{req}=(01)$. This is correct and complete.
  - Regime 4 cites Jerrum (1985): given generators $\Gamma\subseteq S_k$, target $g$ and a **binary-encoded length bound ℓ**, deciding whether $g$ is a product of ≤ ℓ generators is PSPACE-complete. A single-vertex multigraph with one self-loop per generator embeds this into **bounded-length** walk reachability.
  - So PSPACE-hardness is shown only for the bounded-length variant. Without a length bound, single-vertex reachability is subgroup membership, which is polynomial-time (Schreier–Sims / Furst–Hopcroft–Luks). The unqualified "PSPACE-complete for scaling $S_k$" in the abstract and §7.2 is therefore imprecise.
- **(ii) Bloch theorem.** In Landau gauge the 2-site unit cell gives the Bloch matrix $4I_2-2\cos k_y\sigma_z-2\cos k_x\sigma_x$. Its eigenvalues are (4.7), and maximizing $\cos^2k_x+\cos^2k_y$ over the magnetic BZ selects $(0,0)$ and $(0,\pi)$. This is the textbook half-flux (Hofstadter $\Phi=\tfrac12$) band structure.
  - The "collapse to 1.0×" is a numerical observation: worst-case static-RG capture of Valley 2 is 0.1250.
  - The 2-slot rank argument ($n_c\ge2d_h$) is a valid counting argument.
  - The scale-independent two-grid bound (A.19) is the standard Galerkin two-grid estimate under an assumed local-coherence (approximation) property.
- **(iii)**
  - The MH-FatRG $O(N)$ memory and $Ld_0\log_2L$ bisection come from geometric series (App. B.4). The cut at level $z$ is $L_zd_z=Ld_0$, summed over $\log_2 L$ levels; total φ-state is $<2Nd_0$.
  - The binding result is a crosstalk-variance argument ($M/d$) against HRR plus the discrete $E^{mem}_{disc}$ snap.
  - The lock result is a discrete maximum principle bounding $\|\phi^{mem}\|\le r_{bound}$ from bounded boundary forces. "Unconditional" in fact requires overdamped readout initialized in the ball, or initialization inside the energy sublevel set (Thm 5.14(iv), p33).
  - $\Delta E_{blur}$ is elementary Mexican-hat calculus, which I re-derived. Along the $\lambda_{min}(A)$ eigenvector, $r_*^2=1-\lambda_{min}/\lambda$ and $V(0)-V(r_*)=(\lambda-\lambda_{min})^2/(4\lambda)$. This requires $\lambda>\lambda_{min}(A)$; Thm 5.15 assumes $\lambda>\lambda_{max}(A)$.
- **(iv)** $\gamma^*=2\sqrt\alpha$ is the textbook critical damping of $\mu^2+\gamma\mu+\alpha=0$. The Haar-cancellation plateau is a representation-theoretic twirl estimate with SNR$_L=O(\rho_{mix}^{2(L-1)})$. The 120/120 and 2,000/2,000 results are single training-run demonstrations (Table 9).
- **(v)**
  - Centered (symmetric) nudging giving $O(\beta^2)$ bias is a standard central-difference fact for EP (first shown by Laborieux et al. 2021, *not cited*). The Riemannian version uses the Riemannian implicit function theorem and the Weingarten term of the embedded Hessian on SO(d) (Boumal 2023).
  - "Absolute Hopf suppression": for $\mu^2M+\mu(\Gamma-G)+H$ with $M,\Gamma,H\succ0$ and $G$ skew, no eigenvalue has $\mathrm{Re}\,\mu\ge0$. This is the classical Thomson–Tait–Chetaev result on gyroscopic systems with full dissipation.
  - Single-phase score-covariance is the standard Boltzmann likelihood-ratio identity $\nabla_\theta\langle\mathcal L\rangle=\langle\nabla_\theta\mathcal L\rangle-\tfrac1T\mathrm{Cov}(\mathcal L,\nabla_\theta E)$.
  - Echo PO-EP uses a Lagrange-concomitant / adjoint-monodromy similarity: the adjoint's monodromy is the inverse transpose. It builds on López-Pastor & Marquardt (2023).

### 1.4 Rigor assessment of the abstract
- The abstract faithfully summarizes body claims, but it drops several qualifications that the body states:
  - **PSPACE-completeness** holds only for the bounded-length (binary ℓ) problem.
  - **"Exact" coupled lock threshold.** It is rigorous along coordinate planes. The general-direction extension (3.27) is an open problem, verified numerically on SO(6) only.
  - **"Unconditional" mem locking** needs overdamped readout and initialization in the bound ball or sublevel set.
  - **Spin-glass "wall".** The NP-hardness is asserted, not proved. Only a linear preconditioner trivially cannot make a descent flow cross barriers.
- **"Full proofs"** is a strong claim. Many statements are proved only in the main-text-sketch / appendix-compressed style, and some rest on external citations (the ℓ4 landscape: Zhai 2020, Boumal 2024, Jin 2026).
- **"Resolves the classical contradiction"** (curvature vs memory) is resolved *by construction*: the Wilson term is switched off on mem ($\beta^{mem}=0$) and the discrete crystal is switched off on comp ($\mu_{disc}^{comp}=0$). This is a sensible design decision, not a theorem-level reconciliation.
- **Standard results restated:**
  - Bloch band structure of the half-flux lattice;
  - critical damping;
  - Thomson–Tait–Chetaev;
  - Gibbs invariance under skew velocity forcing;
  - Boltzmann score-function gradient;
  - centered-difference $O(\beta^2)$;
  - Fortune–Hopcroft–Wyllie;
  - Jerrum;
  - Myhill–Nerode.

### 1.5 Numbers in the abstract (all re-found in the body)

| Number | Body source |
|---|---|
| 1.0× static RG | Table 4 / Table 11 |
| 0.000 flat discrepancy | Thm 4.6, p24: $|E_{AG\text{-}RG}-E_{RG}|=0.000$ |
| 100×–143.6× W-cycle to L=64 | Table 4 (143.6× uniform π-flux L=8; 100.2× scrambled π-flux L=32). **But Table 4's own uniform π-flux L=32 entry is 84.0× (ρ_W=0.625; my check ln 0.625/ln 0.99441 = 83.8)**, so the claimed lower end of 100× is not met on every π-flux run (see §6.4 (h) and §12 row 13) |
| 6–12-sweep warm start | Remark 4.7 (8–12 sweeps → 84.3×); Thm 6.14 discussion (6 sweeps → 109.1×) |
| 0.0% swaps over 250 noisy swaps | Prop 5.13 test |
| ε_mem < ½ under 100× spikes | max ε_mem = 0.0166 (p33) |
| 120/120 and 2,000/2,000 | Table 9 |
| 568.6× | Table 10; my check $(2.0623/0.0865)^2=568.4$ |

---------------------------------------------------------------------------------------------------

## 2. §1 Introduction (pp4–5)

### 2.1 The "four structurally incompatible paradigms" (p4)
The paper opens: "Modern sequence and world-modeling architectures remain divided across four structurally incompatible paradigms." The paragraph then explicitly describes **three** groups:

1. **Standard autoregressive Transformers** (Vaswani 2017).
   - Strengths: single-hop global routing and strong in-context copying.
   - Weaknesses:
     - $O(N^2)$ attention cost and $O(N)$ growing KV cache;
     - at fixed depth and log precision they are restricted to TC⁰ (Hahn 2020; Merrill, Petty & Sabharwal 2024);
     - deliberation is tied to narrow 1D chain-of-thought token streams;
     - there is no intrinsic topological measure of logical contradiction.
2. **Linear RNNs and state-space models** (Dao & Gu 2024; Yang, Kautz & Hatamizadeh 2025; Grazzi et al. 2025; Siems et al. 2025).
   - Strengths: they compress history into $O(1)$ state and can track non-Abelian finite groups such as $S_5$ via multi-step Householder transitions.
   - Weaknesses: they are "zero-dimensional feedforward streams" with no spatial extrapolation, no post-input constraint relaxation, and no discrete error regeneration against long-horizon floating-point drift.
3. **Oscillatory, sheaf and energy-based test-time reasoning architectures** (Bodnar 2022; Rusch 2022; Hoover 2023; Miyato 2025; Darlow 2025; Jolicoeur-Martineau 2025; Gladstone 2026).
   - Strength: adaptive iterative dynamics.
   - Scaling obstacles:
     - $O(|\mathcal E|d^2)$ matrix-edge memory;
     - vanishing deep sheaf disagreement (Bourgerie 2026);
     - ODE stiffness and heavy BPTT;
     - near-zero naive pairwise QUBO success on random 3-SAT (Sikhakollu 2024);
     - convex-energy mode-averaging blur (Gladstone 2026);
     - "an acute Occam's razor challenge" from 7M-parameter two-layer TRMs (Jolicoeur-Martineau 2025).

**Ambiguity.** The text names three groups but says "four". The most consistent reading uses Table 1's seven columns and the §2 sub-section structure. Under that reading the fourth paradigm is obtained by splitting group 3 into:
- (3a) oscillatory/synchrony/sheaf dynamical models: AKOrN, CTM, GraphCON, sheaf diffusion (§2.2–2.3);
- (3b) energy-based / recursive test-time reasoners: EBT, Energy Transformer, DEQ, TRM, recurrent-depth (§2.5).

On this reading test-time-memory hybrids (TTT/Titans/ATLAS) sit with group 1 or 2. This reading is mine; the paper does not enumerate four.

### 2.2 What 4D-CTF is (p4)
4D-CTF is "a unified continuous-time dynamical computing theory formulated as a multiscale (3+1)-dimensional lattice gauge–Higgs–gyroscopic field theory".
- Matter fields $\phi_{i(t)}$ and velocities $v_{i(t)}=\dot\phi_{i(t)}$ live on the $b_{rg}=2$ cellular complex $\mathcal K$.
- They are coupled through dynamic conductances $w_{ij}\in[w_{min},w_{max}]$ and dynamic orthogonal connections $U_{ij}\in SO(d)$.
- Everything evolves in a "fourth autonomous deliberation dimension $t$".
- Central claim: "all state transport, nonlinear routing, non-Abelian memory regeneration, causal wave propagation, topological contradiction sensing, hippocampal episodic coupling, and O(1)-memory local credit assignment emerge from a single variational Lyapunov functional and its canonical sector structure." It does not bolt heuristic modules together.

### 2.3 "Scope and Epistemic Discipline" (p4) — the disclaimer
Verbatim content:
- "This work is a *foundational mathematical theory paper accompanied by controlled numerical theorem verifications and synthetic stress-tests*."
- "We do not claim web-scale empirical superiority over heavily optimized GPU Transformers or commercial diffusion language models."
- "Every numerical figure reported in Sections 3–7 serves strictly to verify analytical bounds, expose failure thresholds, and validate closed-loop toy mechanisms under exact documented dimensions and floating-point precisions (FP64/FP32)."
- "Throughout, we state negative complexity, information-theoretic, and physical hard walls with the same rigor as positive theorems."

§7.1 repeats this: "we make no claim of web-scale natural-language, ImageNet, or real-world video empirical superiority".

**Assessment.** The disclaimer is clear and appropriate. Every reported experiment is indeed a small synthetic system: 4–32-node chains, $L\le64$ lattices, n=20 3-SAT, 10-entity QA, 45×45 mazes. Several statements elsewhere are nonetheless in tension with it:
- §7.4 says the theory "demonstrates" the capabilities and is "mathematically self-contained".
- Table 1 asserts categorical capability entries ("Native", "Yes, b=O(1)") next to judgments of competitors.
- §7.3 says the remaining obstacles are "decisively systems engineering and empirical scaling questions".

Not every number in §3–7 is a verification. Gate A's crossover $N\gtrsim$32k–128k and $N_{cross}\sim$8k–16k are projections.

"Hard walls with the same rigor" is uneven:
- walls 2, 3 and 5 are standard results;
- wall 4's NP-hardness is asserted;
- wall 6's evidence lacks error bars.

### 2.4 Summary of Main Contributions (pp4–5) — CHECKLIST ITEM 2
The items are numbered 2–6 because of the empty "1.".

**C2 — Three-Sector Multi-Head Gauge–Higgs–Gyroscopic Field Theory (§3, App. A).**
"We resolve three mutually reinforcing obstructions":
- Wilson curvature erasure of stored 5-cycles;
- $O(1/\mu_{disc})$ equilibrium-propagation gradient extinction;
- $O(|\mathcal E|d^2)$ edge-matrix memory blowup.

These are resolved "through a single block-diagonal product-group bundle $SO(d_{sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$". Each vertex fiber is decomposed into waveguide (sig), discrete group memory (mem) and continuous reasoning (comp) sectors. The paper proves:
- an exact non-Abelian discrete Bianchi identity across all three pyramid 3-cell families (Thm 3.5);
- an exact coupled ℓ4-attractor lock threshold $\epsilon_{mem}<\tfrac12$, yielding infinite-horizon constant-precision $S_5$ regeneration (Thms 3.14–3.15);
- a bimodal mass-normalized damping law $\tilde\gamma(z)$ for zero-work gauge-covariant chiral gyroscopic forces $G_{ij}=\kappa_{ij}U_{ij}$ (Thm 3.17);
- an Anti-Vanishing Disagreement Theorem curing deep sheaf collapse (Thm 3.19);
- a dimension-independent Spectral Log-Det Morse anchor (Prop 3.20).

What the three obstructions mean, and how each is removed:
- **Curvature erasure.** A Wilson term on a link register pushes its loop holonomy to $I$, erasing a stored non-trivial permutation. Removed by $\beta^{mem}=0$.
- **EP gradient extinction.** An EP nudge displaces a stiff equilibrium by $O(\beta/\mu)$, so a discrete potential of stiffness $\mu_{disc}$ on comp would kill EP gradients like $O(1/\mu_{disc})$. Removed by $\mu_{disc}^{comp}=0$.
- **Edge memory.** Dense $SO(d)$ links cost $d^2$ per edge. Removed by block-diagonal heads ($d\,d_h$).

All three are resolved by the sector partition and block structure (Table 2), i.e. by construction.

**C3 — Non-Flat Multi-Path Selective Gauge Routing and AG-MG (§4, App. A).**
- Setting: "On non-flat bundles where linear superposition destroys $SO(d_m)$ orthogonality and scalar wavefronts pick shorter invalid decoys."
- Two strictly local path-selection mechanisms:
  - *Spinodal-Annealed Elastic KL-Fracture*, using the unmodified v1.0 energy, where shorter invalid decoys buckle first;
  - a *$K_m$-Head Tropical Covering-Fiber Wavefront* with an in-state parent-slot latch.
- On strongly frustrated π-flux bundles ($H_p=-I_4$), where static RG averaging stalls, a *Two-Valley Magnetic Bloch Theorem* explains why 2-slot MH-FatRG matches the $2d_h$-fold degenerate near-kernel.
- This delivers "scale-independent 100×–143× W-cycle speedup up to L=64 while explicitly delimiting the nonlinear Haar-SO(4) spin-glass barrier wall".

**C4 — Regime-Separated Expressivity, 3D Routing Bounds, Language Binding, Variational CLS World Models (§5, App. B).**
- A regime-separated complexity characterization spanning REG/NC¹ and DSPACE(n)/P/NL. The rendering is garbled; see Table 5, p27.
- A four-regime non-flat gauge reachability dichotomy: NL-complete unrestricted walks, NP-complete directed simple-path $S_5$ reachability, PSPACE-complete scaling-group reachability.
- Cures Screened-Poisson exponential underflow via a unified symmetric-Higgs wavefront with a strictly in-state 3-bit flux latch.
- Replaces pairwise QUBO with a direct 3-body cellular clause potential, distinguishing local cells from non-local random 3-SAT.
- Constructs MH-FatRG with $Ld_0\log_2L$ bisection in strictly $O(N)$ memory, plus exact cubic Higgs FDM intermodulation bounds.
- Formalizes a Ramsauer-coercive orthogonal Query/Value cortical–hippocampal free energy $\mathcal F_{CH}$. It preserves $\epsilon_{mem}<\tfrac12$ lock immunity while avoiding convex-energy mode-averaging blur.

**C5 — Scalable Local Learning, End-to-End Write Trainability, Volume-Matched RG (§6, App. C).**
- Weingarten-corrected R-GEP on SO(d) with an Orbit–Stabilizer gauge-compatibility theorem.
- Absolute Hopf suppression under arbitrary skew-symmetric gyroscopic forces.
- $O(\log L)$ settling via Volume-Matched RG, lifting the Fiedler gap to $\Theta(1/\log^2L)$. With $\lambda_{max}=O(1)$, a second-order (critically damped) flow settles in time $O(1/\sqrt{\lambda_2})=O(\log L)$.
- For the discrete write phase:
  - a critically damped zero-ISI waveguide theorem;
  - identification of a *Non-Abelian Haar-Cancellation Barren Plateau* via exact twisted transfer superoperators $\mathcal T_L,\mathcal T_R$;
  - end-to-end random-initialization training to 120/120 $S_5$ accuracy and 2,000/2,000 hardened dispersive tracking.
- For multi-well and oscillatory regimes:
  - an $\Omega(1/|\beta|)$ barrier-split variance barrier;
  - unbiased zero-β Single-Phase Score-Covariance Boltzmann R-GEP;
  - exact forward-time Floquet isospectral stability for passive open-loop feedforward Echo Periodic-Orbit EP.

**C6 — Controlled Verification Ledger and Honest Hard Walls (§7).** "We consolidate all controlled numerical theorem verifications, cross-module consistency invariants, fundamental complexity/physical hard walls, and five stage-gated empirical and systems falsification milestones required before any large-scale claim can be advanced."

**Assessment of the contributions list:**
- It is a faithful table of contents of §3–7. Its claims are only as strong as the theorems they cite.
- Specific over-statements relative to the body:
  - "exact coupled ℓ4 lock threshold" omits that the oblique-direction extension is open;
  - "PSPACE-complete scaling-group reachability" needs the bounded-length qualifier;
  - "unbiased" score-covariance R-GEP is correct in expectation (it is the exact gradient identity), but the reported numerical estimate is +0.0261 off the truth, about 1.65 standard errors over 30 trials;
  - C6 says "all controlled numerical theorem verifications", but Table 12 omits many (see §6.5 below);
  - C6 says "five stage-gated milestones", but the stage-gated Table 13 has **four** gates (0–3), and the **five** Gates A–E are not stage-gated.

### 2.5 Paper Organization (p5)
- §2: literature 2012–2026 and the four-way separation thesis.
- §3: field theory, sectors, Bianchi, ℓ4 lock, gyroscopic stability.
- §4: non-flat multi-path routing and AG-MG.
- §5: expressivity, VLSI routing, language binding, CLS world models.
- §6: local learning, write trainability, gauge-covariant RG.
- §7: verification, hard limits, gates.
- Proofs in Appendices A–C.

---------------------------------------------------------------------------------------------------

## 3. §2 Related Work (pp5–8): lineage, inherited mechanisms, demarcations

Opening (p5): "careful attribution is essential. Several mechanisms appearing inside 4D-CTF build directly upon established mathematical or algorithmic prior art; we explicitly separate inherited foundations from the genuinely unoccupied unification space claimed by 4D-CTF v1.1."

### 3.1 §2.1 Non-Abelian state tracking, linear RNNs, test-time memory (pp5–6)
- **Expressivity limits.** Fixed-depth log-precision Transformers and non-negative diagonal SSMs (Dao & Gu 2024) lie in TC⁰. They "cannot length-generalize on NC¹-complete non-solvable group word problems such as $S_5$" (Barrington 1989; Hahn 2020; Weiss et al. 2021; Merrill et al. 2024).
  - The conditional "unless TC⁰ = NC¹" is omitted here but stated on p27 ("assuming TC⁰ ⊊ NC¹").
  - Self-attention can process bounded-depth $\mathrm{Dyck}_{k,D}$ (Yao et al. 2021).
- **Linear RNN fixes.** Eigenvalues in $[-1,1]$ unlock parity and modular tracking (Grazzi 2025). Gated DeltaNet refines associative erasure (Yang 2025).
- **Prior-art demarcation.** "Siems et al. (2025) (DeltaProduct) already prove that products of $n_h$ generalized Householder reflections per token solve symmetric groups up to $S_{n_h+1}$ in a single layer ($n_h=4$ solves $S_5$). Consequently, four-step rank-2 rotation for $S_5$ is *not* novel on its own."
  - Claimed novelty: coupling closed-form $O(d_m^2)$ Rodrigues writes with ℓ4 discrete-attractor regeneration. This reduces the required precision from $b=\Omega(\log N)$ to $b=O(1)$ as $N\to\infty$, together with spatial topology and curvature-based contradiction sensing.
  - The $b=\Omega(\log N)$ claim for unquantized products is the paper's own random-walk drift argument. Thm 5.2(c) states $b=\Omega(\log\sqrt N)$ "required by unquantized noisy orthogonal/Householder products whose flat zero-modes accumulate $\Theta(\sqrt N\sigma_\theta)$ drift". It is not a result of Siems et al.
- **Copying and test-time memory.** Jelassi et al. (2024) prove an information-theoretic copying lower bound separating fixed-state SSMs from Transformers. TTT (Sun 2024), Titans (Behrouz, Zhong, Mirrokni 2025), MIRAS (Behrouz, Razaviyayn 2025) and sliding-window ATLAS (Behrouz, Li 2025) mitigate this with online-optimized memories. Larimar (Das 2024) adds an episodic controller.
- **Hippocampal boundary.** Respecting Jelassi and Complementary Learning Systems theory (McClelland, McNaughton & O'Reilly 1995), 4D-CTF formalizes an explicit causal surface cortical–hippocampal boundary $\Omega_{hipp}\subset\{z=0\}$. It is grounded in Modern Hopfield energies (Ramsauer 2021) and the prefrontal-slot / hippocampal-map duality (Whittington 2020, 2025).

### 3.2 §2.2 Oscillatory, traveling-wave, synchrony, Ising (p6)
- **Wave models.** GraphCON (Rusch 2022) and traveling-wave RNNs (Keller & Welling 2023; Keller 2024; Liboni 2025) mitigate oversmoothing and encode recent history. Neuroscience support: cortical traveling waves "supersede zero-lag gamma binding-by-synchrony" (Cruddas, Pang & Fornito 2026).
- **Closest neighbours:**
  - AKOrN (Miyato 2025): unit hyperspherical oscillators with skew natural frequencies $\Omega_i$, used for binding, Sudoku and calibration;
  - CTM (Darlow 2025): decoupled internal thought axis plus pairwise synchronization matrices for maze tracing.
  - Both "rely on heavy BPTT (with CTM reporting ≈2.4× slowdown relative to parameter-matched LSTMs), lack dynamic SO(d) gauge curvature and ℓ4-regenerated non-Abelian state tracking, and suffer from ODE step overhead."
- **Binding.** DONN (Rohan 2024) and primate working-memory physiology (Panichello & Buschman 2021; Alleman 2024) show that swap errors come mainly from selection-stage subspace misrouting. This supports the segregation–representation–composition framework (Greff 2020), Slot Attention (Locatello 2020) and Complex AutoEncoders (Löwe 2022).
- **Ising machines.** OIM (Wang & Roychowdhury 2019; Khan 2025): naive pairwise QUBO/Tseitin reductions of 3-SAT suffer ancilla bloat, spurious traps and amplitude-heterogeneity distortion, "often scoring near 0% on SATLIB uf20". The fixes are clause-native circuit mappings (Sikhakollu 2024) or polynomial phase–amplitude Lyapunov models (Sun, Burns & Huang 2025).
  - **Inherited:** §5 adopts 3-body cellular clause potentials $E^{(3)}_{cell}$ plus Higgs amplitude locking.
  - Note: the paper's own 3-SAT test uses n=20, m=85 (α=4.25), not the SATLIB uf20 set (m=91).

### 3.3 §2.3 Geometric, sheaf, port-Hamiltonian, lattice-gauge DL (pp6–7)
- **Direct geometric lineage:** connection Laplacians (Singer & Wu 2012), gauge-equivariant CNNs (Cohen 2019), CW networks (Bodnar 2021), Neural Sheaf Diffusion (Bodnar 2022), sheaf connection Laplacians (Barbero et al. 2022), Sheaf Attention (Barbero et al. 2022).
- **Two sheaf bottlenecks:**
  - $O(|\mathcal E|d^2)$ edge memory;
  - vanishing disagreement at depth, which "forces Bourgerie, Girdzijauskas and Fodor (2026) to abandon the sheaf Laplacian for gated adjacency operators".
  - 4D-CTF answers with "linear-in-d" multi-head blocks $SO(d_h)^K$ (per-edge cost $Kd_h^2=d\,d_h$) and Higgs vacuum support ($\lambda>c^2\lambda_{min}$, Thm 3.19).
- **Three sharp distinctions:**
  - (i) pH-DGN (Heilig 2025) already uses zero-work skew-symmetric interconnections. 4D-CTF lifts this to gauge-covariant chiral coupling $G_{ij}=\kappa_{ij}U_{ij}$ on dynamic SO(d) bundles and proves compatibility with static R-GEP.
  - (ii) L-CNN (Favoni 2022) builds Wilson loops (Wilson 1974) for static lattice-QCD data. 4D-CTF embeds dynamic Wilson plaquette curvature $E_{YM}^{comp}$ into a reasoning Hamiltonian as a Bianchi-conserved contradiction metric.
  - (iii) Tropical Attention (Hashemi 2025), tropical Dijkstra (Masing 2025) and PDE-G-CNNs (Smets 2023) show that max-plus competition preserves shortest-path polyhedra and Lie-group equivariance. This informs the $K_m$-head tropical covering-fiber routing (Protocol 1B).

### 3.4 §2.4 Lattice-QCD adaptive multigrid and neural preconditioners (p7)
- "Lüscher (2007) *proved local coherence* of low-lying Dirac modes on spatial blocks, enabling setup without global eigensolvers via short local relaxations in adaptive AMG (Brannick 2008; Babich 2010) and DD-αAMG (Frommer 2014)."
- Lehner & Wettig (2023, 2024): gauge-equivariant neural pooling/unpooling with coarse gauge DOF and Galerkin coarsening. Pfahler et al. (2026): zero-shot transfer across gauge configurations and topological sectors.
- Claimed contribution: "embedding 2-slot magnetic-Bloch AG-MG directly inside a variational second-order reasoning pyramid with warm-started online amortization and an exact separation between locally coherent structured frustration and NP-hard nonlinear spin-glass barriers."
- **Assessment:**
  - Lüscher (2007) introduced local coherence with numerical evidence and heuristic arguments. It is an empirically observed property, not a proven theorem. Thm 4.8 part 2 takes local coherence as a *hypothesis*, and App. A.19 proves the two-grid bound under it.
  - "Exact separation … NP-hard spin-glass barriers" is not an exact theorem. NP-hardness of this SO(4) Higgs glass is not proved; see hard wall 4.

### 3.5 §2.5 Energy-based reasoning, recursive models, diffusion LLMs, world models (p7)
- Four lines of test-time latent deliberation: DEQ (Bai 2019), Energy Transformers (Hoover 2023), Recurrent Depth (Geiping 2025), EBT (Gladstone 2026).
  - Energy Transformer: its log-sum-exp Hopfield attention "is the exact Legendre dual of simplex KL-regularized gating", credited for $E^{comp}_{gate}$. This is a standard convex-conjugacy fact.
  - EBT is said to "scale pretraining faster than Transformer++ and enable modality-agnostic System 2 gradient descent, yet exhibit convex-energy mode-averaging blur on ambiguous multimodal targets without external mode proposers".
- Diffusion LLMs: MDLM (Sahoo 2024), LLaDA (Nie 2025), Mercury (Khanna 2025; "1,109 tok/s on H100") achieve parallel draft revision.
- World models: V-JEPA 2/2.1 (Assran 2025; Mur-Labadia 2026) advance latent-space video world models with MPC planning.
- TRM (Jolicoeur-Martineau 2025) "reach[es] 45% on ARC-AGI-1 with a two-layer 7M-parameter recursive loop, establishing an unforgiving Occam's razor standard: every physical degree of freedom in 4D-CTF must justify itself via a strict mathematical separation rather than biological metaphor."
- These figures (Mercury 1,109 tok/s; TRM 45% ARC-AGI-1, 7M params) agree with my knowledge of those papers.

### 3.6 §2.6 Physical, local, event-driven, manifold learning (pp7–8)
- **EP progress.** EP (Scellier & Bengio 2017) faced finite-nudge bias, weight symmetry and equilibration cost. Cited advances:
  - Holomorphic EP (Laborieux & Zenke 2022) removes nudge bias via oscillatory Fourier extraction.
  - Jacobian homeostasis (Laborieux & Zenke 2024) relaxes symmetry.
  - Convergent Energy Transformer trained with EP (Høier, Kerjan, Scellier 2026).
  - Skew-gradient EP (Kendall J. 2026) and nonreciprocal Hamiltonian embeddings (Shi 2026).
  - Full ImageNet via centered EP (Kerjan, Høier, Scellier 2026: "13.23% top-5 error vs. 12.2% BP error on VGG10").
- **Waves and checkpointing.** Hamiltonian Echo Backprop for time-reversible waves (López-Pastor & Marquardt 2023). Binomial checkpointing gives $O(\log T)$ memory under strong damping (Griewank & Walther 2000).
- **Spikes.** EventProp (Wunderlich & Pehle 2021) suffers dead-threshold barren plateaus. SuperSpike surrogates (Zenke & Ganguli 2018) trade bias against ringing side-lobes. These motivate Thm 6.5's envelope-normalized soft peak.
- **ℓ4 landscape.** "the benign strict-saddle landscape of entrywise ℓ4-norm maximization on O(d) (zero spurious local extrema beyond signed permutations) was conjectured by Zhai et al. (2020), analyzed by Boumal (2024), and completely classified by Jin (2026)." Claimed novelty: deploying this as an online digital regenerator coupled to matter readout forces, and proving the sharp lock boundary $\epsilon_{mem}<\tfrac12$.
- **Sampling.** Irreversible Langevin acceleration (Hwang, Hwang-Ma & Sheu 2005; Rey-Bellet & Spiliopoulos 2015). Reflection couplings (Kendall 1986; Cranston 1991; Wang 2014; Eberle 2016; Eberle, Guillin & Zimmer 2019). The 2025–2026 score/flow-based EP wave linked symmetric EP to denoising score matching: Equilibrium Matching (Wang & Du 2025), FlowEqProp (Gower 2026), Symmetric EP for Thermodynamic Diffusion (De 2026).
- Claimed contributions of §6:
  - R-GEP on curved SO(d);
  - why ±β reflection coupling still hits an $\Omega(1/|\beta|)$ Kramers barrier-split variance wall;
  - zero-β single-phase score-covariance R-GEP;
  - forward-time Floquet isospectral stability for passive open-loop Echo PO-EP.
- **Attribution gap.** The $O(\beta^2)$ bias of centered/symmetric EP nudging is due to Laborieux, Ernoult, Scellier, Bengio, Grollier & Querlioz (2021, Frontiers in Neuroscience), which is not in the bibliography.

---------------------------------------------------------------------------------------------------

## 4. §2.7 Four-Way Separation Thesis (p8) — CHECKLIST ITEM 4

**Text.** "Table 1 summarizes 4D-CTF v1.1 against seven leading paradigms. No single axis alone justifies a new foundational algorithm: DeltaProduct already solves finite-horizon $S_5$ in one layer, TRM excels at tiny grid puzzles, Mercury delivers massive text throughput, and EBT scales Transformer energy minimization. 4D-CTF's defensible theoretical niche is its **four-way joint separation**: a single variational field equation that simultaneously unifies…"

The four axes, with the supporting results I identified in the body:
- **(i)** constant-precision infinite-horizon non-Abelian state tracking and zero-swap role-filler binding. Thm 5.2, Thms 3.14–3.15, Prop 5.13.
- **(ii)** zero-shot spatial and non-flat multi-path planning. Thm 5.6, Thms 4.2–4.3, Thm 5.4.
- **(iii)** Bianchi-conserved topological contradiction abstention with direct 3-body constraint relaxation and sharp anti-blurring multimodal generation. Thm 3.5, Cor 3.6, Thm 5.7, Thm 5.15.
- **(iv)** $O(1)$-memory local learning paired with a provably lock-safe variational hippocampal interface $\Omega_{hipp}$. §6, Thm 5.14.

**Meaning.** The paper concedes that each single capability is already matched or beaten by a specialist. Its claimed niche is the *conjunction* of all four in *one* variational system.

**Proof.** None is given; this is a positioning thesis. The nearest formal statement is Thm 5.18 (§5.4, p34), the "Six-Way Structural Separation on E5 NAG-Maze". It asserts that each of six competitor families has "a distinct provable structural bottleneck" on NAG-Maze (Table 8), and it notes honestly that $S_k$ needs only $\log_2(k!)$ state bits, so TRM faces no state-size barrier.

**Rigor assessment:**
- "Separation" is not used in the complexity-theoretic sense; no class separation or lower bound for the joint task is proven. The term "four-way joint separation" is not formally defined.
- The joint claim is supported by separate toy experiments for each axis. No single model is shown to realize all four at once. That is deferred to Gate 1 ("Minimal 4×4→32×32 Tri-Sector MH-FatRG prototype").
- A modular system could in principle combine specialists. The thesis's force rests on "single variational field equation". Yet the architecture also uses components that are not gradient flows of $L$:
  - Schmitt-peak-refractory latches and closed-form Rodrigues writes;
  - Protocol 1B (an algorithm);
  - multigrid Algorithm 2;
  - curricula, Revolve checkpointing and score-covariance estimators.

  So "single equation" is true of the RELAX dynamics but not of the whole system.
- **Inconsistent "four"s.** Three different quadruples are called "four" in the paper:
  - the abstract's four capabilities (state tracking; routing; binding + episodic memory; local credit assignment);
  - §2.7's four axes (state tracking + binding; planning; contradiction + 3-SAT + anti-blur; local learning + hippocampal interface);
  - the introduction's "four paradigms", where only three are enumerated.

---------------------------------------------------------------------------------------------------

## 5. Table 1 (p8) — CHECKLIST ITEM 3 (reproduced completely)

Caption: "Honest architectural and theoretical positioning of 4D-CTF v1.1 (+Ω_hipp) against leading 2024–2026 paradigms. 'GPU maturity' explicitly acknowledges current systems gaps."

| Dimension | Transf.+CoT | DeltaProduct | TRM | AKOrN | CTM | EBT | ATLAS | 4D-CTF v1.1 (+Ω_hipp) |
|---|---|---|---|---|---|---|---|---|
| State / Memory | O(N) KV | O(1) fixed | Tiny O(1) | Fixed | Fixed+win | O(N) | Hybrid O(1) +win | **O(N) MH-FatRG + Ω_hipp** |
| Topology / Diam. | All-to-all / O(1) | 0D stream | Grid/all | Conv/Attn | All-to-all | All-to-all / O(1) | Window + mem | **3D + RG / O(log L)** |
| S₅ Tracking | No (TC⁰) | Yes (b = Ω(log N)) | No group eqv. | Unproven | Unproven | Unproven | Drift-prone | **Yes, b = O(1) (N → ∞)** |
| Size Extrap. | Limited | None | Fixed grid | Local Conv | Limited | Pos.-enc. lim. | None | **Native (equivariant)** |
| Test-Time Delib. | 1D CoT | None | 2-layer loop | Sync steps | Internal ticks | Grad. descent | Mem. opt. | **O(log L) RG / AG-MG** |
| Contradiction / Abstain | None | None | None | Sync uncert. | None | Scalar E | None | **Bianchi R_curv + 3-chan.** |
| Multimodal Sharpness | Sharp AR | Sharp AR | Single sol. | Sync clusters | Det. traj. | Mode blur† | Sharp AR | **Higgs + Langevin sharp** |
| Local O(1) Training | No (BP) | No (BP) | No (BP) | No (BPTT) | No (BPTT) | No (bilevel) | No (meta-BP) | **R-GEP + Echo PO-EP** |
| Current GPU Maturity | Optimal | High | High | Low–Med | Low (2.4×) | Medium | High | **Low (needs Triton)‡** |

Footnotes:
- † "Vanilla EBT smooth minimization merges nearby modes without external Best-of-N or amortized proposers (Gladstone et al., 2026)."
- ‡ "4D-CTF v1.1 achieves $O(|\mathcal E|\,d\,d_h)$ matter-transport and $O(|\mathcal E|\,d\,d_h^2)$ link-Cayley update complexity via multi-head blocks, but requires fused small-block $SO(d_h)$ GPU kernels (Gate A, Section 7) to match dense GEMM wall-clock throughput."

Footnote ‡ arithmetic checks out:
- transport through $K=d/d_h$ blocks costs $Kd_h^2=d\,d_h$ per edge;
- a Cayley update per block costs $O(d_h^3)$, so $K\cdot d_h^3=d\,d_h^2$.

Where each 4D-CTF entry is supported in the body:

| 4D-CTF entry | Support |
|---|---|
| O(N) MH-FatRG + Ω_hipp | Thm 5.9 (φ-state < 2Nd₀; U-memory < 8NK₀d_h²) |
| O(log L) diameter | Prop 3.2 |
| b = O(1) S₅ | Thm 5.2 (b = O(log k)) |
| Native extrapolation | Prop 3.8 (dyadic translation equivariance); Thm 5.6 (15×15 → 45×45 mazes) |
| O(log L) deliberation | Thm 6.13 (Volume-Matched RG) |
| Bianchi R_curv + 3-chan | Thm 3.5; READ residuals |
| Higgs + Langevin | Thm 5.15 |
| R-GEP + Echo PO-EP | §6 |

**Assessment (Table 1):**
1. **"Transf.+CoT — S₅ tracking: No (TC⁰)" is inaccurate as worded.** The TC⁰ upper bound holds for fixed-depth Transformers *without* chain-of-thought. With polynomially many CoT steps a Transformer can simulate a finite automaton such as the $S_5$ word problem (Merrill & Sabharwal 2024, "The Expressive Power of Transformers with Chain of Thought"). The paper's own p27 says "⊆ TC⁰ without chain-of-thought". Even without CoT, the statement is conditional on TC⁰ ≠ NC¹.
2. **N has mixed meaning.** It is sequence length for the Transformer KV cache and the DeltaProduct O(1) entry, but lattice size for 4D-CTF's "O(N) MH-FatRG". The State/Memory row is not like-for-like.
3. **Competitor entries are unsupported.** Entries such as "Unproven", "Drift-prone", "No group eqv.", "Det. traj." and "Mode blur" are judgments with no citation or experiment in this paper, except † (Gladstone) and CTM's self-reported 2.4× slowdown. "Unproven" is not "No".
4. **Honest self-assessment.** The GPU-maturity row lists 4D-CTF as "Low (needs Triton)". All 4D-CTF entries are theoretical capabilities validated only at toy scale.

---------------------------------------------------------------------------------------------------

## 6. §7.1 Scope of Numerical Evidence and Table 12 (pp46–47) — CHECKLIST ITEM 5

### 6.1 §7.1 text (p46–47)
- "every quantitative experiment reported in this monograph is a controlled numerical theorem verification or synthetic stress-test executed in standalone FP64/FP32 **NumPy** implementations on small-to-medium systems."
- They are "designed to falsify algebraic identities, finite-difference Riemannian gradients, spectral bounds, phase-transition thresholds, and failure-mode counterexamples directly against our theorems".
- "we make no claim of web-scale natural-language, ImageNet, or real-world video empirical superiority, which remains strictly contingent on the engineering and scaling gates defined in Section 7.3."
- "Table 12 consolidates the **complete** numerical verification suite spanning Sections 3–6. Every verification test was **independently cross-audited** against baseline failure modes before acceptance." The seven listed baseline failure modes are:
  1. static RG collapse;
  2. naive wavefront decoy selection;
  3. trace log-barrier dilution;
  4. EventProp dead windows;
  5. non-Abelian Haar cancellation;
  6. CRN barrier-split blowup;
  7. EBT/MSE off-manifold blur.

### 6.2 Table 12 (reproduced completely)
Caption: "Consolidated ledger of controlled numerical theorem verifications and synthetic stress-tests across Sections 3–6. All tests ran in standalone FP64 (or explicit FP32 where noted) scripts with zero skipped assertions." Fraction glitches are corrected.

| # | Sec. | Verified Claim / Stress-Test | Quantitative Outcome vs. Baseline Failure Mode | Precision |
|---|---|---|---|---|
| 1 | 3 (Thm. 3.7) | Hybrid MH-FatRG flat mode & gauge inv. | Flat-field $E^\perp_{RG}=0.00\times10^0$ (vs. 1.000 naive signed edge); gauge inv. $1.78\times10^{-15}$; all 5 grads FD $<1.6\times10^{-11}$. | FP64 |
| 2 | 3 (Thm. 3.5, Prop. 3.20) | 3-cell non-Abelian Bianchi & Log-Det anchor | Slot-0/1 Bianchi residual $2.95\times10^{-15}$ / $3.23\times10^{-15}$; $E^{spec}_{anchor}$ peak torque exact 155.38° for $d_c\in\{2,\dots,16\}$ (vs. trace collapse to 93.63°). | FP64 |
| 3 | 3 (Thms. 3.14, 3.21) | Coupled $E^{mem}_{disc}$ saddle-node & 6-probe readout | Lock boundary sharp at $\epsilon_{mem}=0.499$ (locked) / 0.501 (escaped); 6-probe isotropic recovery err $1.07\times10^{-15}$. | FP64 |
| 4 | 4 (Lem. 4.1, Thm. 4.2) | Multi-path $S_5$ Mech. 1A (Spinodal KL) | $S_5\hookrightarrow SO(6)$ resonance gap 0.500; severs short decoy C (0.00078) & equal B (0.00106); isolates A (0.000 err, orth $6.53\times10^{-15}$). | FP64 |
| 5 | 4 (Thm. 4.3) | Multi-path Mech. 1B ($K_m$-head Tropical) | 15×15 NAG-Maze (valid len 40 vs. decoys 28, 32): 0.000 err + UNSAT certified; tight pigeonhole ($K_m=4$ fails, $K_m=5$ passes at $K_{hom}=5$). | FP64 |
| 6 | 4, 6 (Thms. 4.5, 4.6, 6.14) | Frustrated π-flux AG-MG ($H_p=-I_4$) | Static RG collapses (12.5% capture, 1.000×). 2-slot AG-MG (top-8 = 0.9996): 100.2×–143.6× W-cycle to $L=64$ ($O(\log L)$-GS, $N_v=8$); 108.7× / 3-grid V-cycle 47.7× (zero cross-channel GS, 1-hop, $N_v=12$); 3,976× lower coupled base residual; 6–12-sweep warm-start 84.3×–109.1×. | FP64 |
| 7 | 5 (Thms. 5.6, 5.7) | FP32 Symmetric-Higgs maze & 3-SAT | 1,056/1,056 serpentine + 5/5 branching 45×45 mazes (3-bit in-state latch); critical 3-SAT 9/10 via $E^{(3)}_{cell}$ vs. 0/10 pairwise QUBO. | FP32/64 |
| 8 | 5 (Thm. 5.12, Prop. 5.13) | Dyck-4 stack & 10-entity 250-swap QA | Dyck-4 ($N=10^3$, $D_{cort}=12$): 25/25 cortex ($D\le12$), 0/25 unassisted ($D=20$), 25/25 w/ $\Omega_{hipp}$ spill. 10-entity QA: 100/100 (0.0% swaps) vs. 61/100 w/o $E^{mem}_{disc}$ and 4.6%–59.7% VSA/HRR. | FP64 |
| 9 | 5 (Thms. 5.14, 5.15) | Ramsauer-coercive CLS $\mathcal F_{CH}$ & Anti-blur | $\nabla\Phi_{MH}$ FD $2.57\times10^{-11}$; $\max\Delta\mathcal F_{CH}=-5.16\times10^{-5}\le0$; 100× spike lock $\epsilon_{mem}=0.0166\ll0.50$; sleep R-GEP $\|U_{base}-U^*\|_F=8.97\times10^{-15}$. Anti-blur: 0.00%–0.07% blur (0.65%–0.85% TV) vs. 100% EBT/MSE blur. | FP64 |
| 10 | 6 (Thms. 6.5, 6.6, 6.8) | End-to-end $S_5$ WRITE trainability | Critical damping $\gamma^*_{sig}=2\sqrt{\alpha_{sig}}$ (0.55% ISI); soft-peak inv. $8.29\times10^{-13}$; $\mathcal T_L/\mathcal T_R$ verified over 14,400 pairs ($2.17\times10^{-17}$); random-init curriculum+homotopy 120/120 (max θ = 8.23°, vs. 0/120 direct L=3); 2,000/2,000 hardened stream (0/2,000 w/o $E^{mem}_{disc}$). | FP64 |
| 11 | 6 (Thms. 6.3, 6.10, 6.12) | R-GEP, Score-Cov. variance & Echo PO-EP | SO(6) Centered R-GEP $2.29\times10^{-8}$; frustrated SO(4) Single-Phase Score-Cov. 568.6× variance drop (unbiased −2.008 vs. −2.034) & Rao-Blackwellized 16.2×; Echo monodromy $8.48\times10^{-16}$, passive feedforward RK4 $1.88\times10^{-7}$ at Q=1.5, high-Q law Q·RelErr → 3.413. | FP64 |

### 6.3 Setup details per row (from the body; for an implementer)

**Row 1 — Thm 3.7, p13.**
- Pyramid: 4×4 → 2×2 → 1×1 volume-matched.
- Results: flat energy 0.000; local gauge invariance $|\Delta E|=1.78\times10^{-15}$; Slot 0/1 Bianchi errors $2.95/3.23\times10^{-15}$; five 4th-order FD gradient errors in $[7.13\times10^{-12},1.60\times10^{-11}]$; exact zero mode $\lambda_0=-4.14\times10^{-16}$.
- The "1.000 naive signed edge" baseline is the naive edge-wise signed parent–child coupling. It injects a spurious $O(4^z)$ mass gap on flat fields (p12).

**Row 2 — Thm 3.5 (p12) and Prop 3.20 (pp18, 36).**
- Thm 3.5's own test is on Haar-random SO(6) links: $\|\prod\tilde H-I_6\|_F=2.931\times10^{-15}$ (Type A), $4.015\times10^{-15}$ (Type B), $4.105\times10^{-15}$ (Type C).
- The ledger's "Slot-0/1" numbers ($2.95/3.23\times10^{-15}$) come from the **Thm 3.7** test on p13, not from Thm 3.5's test.
- Anchor: $c_U=1.1$; $\mu_U=2.4$ in the p36 test, where $\lambda_{gauge}=0.57142857$ across $d_c\in\{2,4,6,8,16\}$.
- Peak torque angle $\theta^*=\arccos(-1/c_U)=155.38°$.
- Trace-barrier baseline. The scalar barrier is $-\ln(c_Ud_c+\mathrm{tr}M)$ with a single-plane rotation; its peak-torque angle is $\arccos(-2/((c_U+1)d_c-2))$. My values: 155.38° ($d_c=2$), 108.21° (4), **100.88° (6)**, 97.77° (8), **93.63° (16)**.
  - So the ledger's 93.63° is the $d_c=16$ value; p18 quotes 100.88° at $d_c=6$. They are consistent, but the table does not say which $d_c$.
  - The table's "$d_c\in\{2,\dots,16\}$" overstates the body's tested set $\{2,4,6,8,16\}$.

**Row 3 — Thm 3.14 (p16) and Thm 3.21 (p19).**
- Thm 3.14 test: direct adversarial RGD on SO(6).
  - Lock at $\epsilon_{mem}=0.499$ ($\theta_{eq}=21.56°$); escape at 0.501 ($\theta_{eq}=94.51°$).
  - 1,000/1,000 locked trials at $\epsilon_{mem}=0.495$ over oblique/random unit pairs on $S^5$.
  - Inward-trapping (3.27): radial restoring force 0.353553 on coordinate planes against a minimum 0.409772 over 10,000 Haar-random directions in so(6).
- Thm 3.21 test: 5-node nonlinear damped Higgs chain ($\lambda=0.5$, $\gamma=0.3$).
  - $\|U_{rec}-Q\|_F=1.074\times10^{-15}$ under isotropic $A=0.1I_6$.
  - Against $2.418$ (column-norm spread 14.124) under anisotropic $A=\mathrm{diag}(0.05,\dots,2.0)$.

**Row 4 — Lemma 4.1 (p20) and Thm 4.2 (p21).**
- Lemma 4.1: exhaustive over the 120 elements. I verified that $\max_{g\ne h}\tfrac16\mathrm{tr}(g^Th)=\tfrac12$ using $\rho(\sigma)=P_\sigma\oplus\mathrm{sgn}\sigma$; all determinants are +1.
- Thm 4.2: annealing $\mu_w:0.40\to0.018$ on "Torture Test 1". Corridors are valid A, equal-length decoy B ($L_B=6$, $P_B=P_A^2\ne g_{req}$) and shorter decoy C.
- Results: min w = 0.00078 on C and 0.00106 on B. A stays intact with min w = 0.88066, $\|P_{path}-g_{req}\|_F=0.000$ and orthogonality $6.527\times10^{-15}$.
- The same isolation holds on a shared-trunk branching diamond.

**Row 5 — Thm 4.3, Table 3 (p22).** Four torture suites; $\tau_{match}=0.75$; 15×15 NAG-Maze with valid length 40 against decoys of length 28 and 32; pigeonhole tightness at $K_{hom}=5$.

**Row 6 — Table 4 (p25–26), p26 text, Remark 4.7, Thm 6.14 and Table 11 (pp45–46).**
- Table 4 setup:
  - $d_h=4$, $\mu_{crit}=0.01$;
  - 2 pre + 2 post weighted-Jacobi sweeps with $\omega=0.14$;
  - baseline $\rho_{bare}=(1-0.14\cdot0.01)^4=0.99441$;
  - speedup $=\ln\rho_W/\ln\rho_{bare}$. I checked: $\rho_W=0.447\to143.7$, $0.570\to100.3$.
- Static cap worst case: Valley-2 capture 0.1250 (the ledger's "12.5%").
- Coupled pyramid (4.10) on 16×16 scrambled π-flux, t=400: residual $1.342\times10^{-6}$ against $5.336\times10^{-3}$ for static RG (3,976×) and $1.040\times10^{-2}$ for the bare 2D wave (7,750×).
- Warm-start, two different experiments:
  - L=32, 0.05 rad/edge drift, 8–12 sweeps → $\rho_{2G}=0.486$, $\rho_W=0.624$ (84.3×);
  - L=12 π-flux, $\|\delta U_e\|_F\approx0.04$/link, 6 sweeps → 18 iterations (109.1×), against a 36-sweep cold rebuild at 96 iterations (20.5×).
- Table 11 setup: $k_{smooth}=36$, $\lambda_{lo}=0.12$, $\nu=2$, $d_h=4$, $\delta=0.01$, tolerance $10^{-6}$.

**Row 7 — Thm 5.6 (p30) and Thm 5.7 (p30).**
- Mazes: strict FP32 with $\lambda=4.0$, $h_{bias}=1.42$, $c^2=3.0$, $\gamma=1.5$ and margin +2.3815.
  - The serpentine path is 1,056 hops.
  - Of the 5 random branching mazes, 3 match BFS length exactly and 2 are within 1.023×.
  - Screened-Poisson baseline: $r_-(0.05)^{1056}=10^{-102.3}$, i.e. FP32 underflow.
- 3-SAT: n=20, m=85, α=4.25, 10 instances × 10 restarts.

| 3-SAT method | Solved | Avg violated clauses |
|---|---|---|
| Rosenberg pairwise QUBO | 0/10 | 4.80 |
| $S^2$ witness-star gadget | 1/10 | 1.90 |
| $E^{(3)}_{cell}$ + Higgs amplitude lock | 9/10 | 0.10 |

**Row 8 — Thm 5.12 (p32) and Prop 5.13 (p32).**
- Dyck-4 with N=1,000 and $D_{cort}=12$. There is also 25/25 immediate local mismatch detection.
- QA: 10-entity transitive relational QA, 250 noisy distractor swaps (±8° jitter), 100 trials.
  - VSA/HRR swap error is 59.7% at d=16 and 4.6% at d=128.
  - MH-FatRG coarse-summary routing: 66.8% apex collapse at $d_z=8$, against 97.0% (M=16) and 92.0% (M=32) at $d_z=128$.

**Row 9 — Thm 5.14 (p33) and Thm 5.15 with Remark 5.16 (p34).**
- $\mathcal F_{CH}$ setup: $M_{ep}=100$ random items, a stored $S_5$ 5-cycle $C_5$, boundary-only $E_{mc}$.
- Results:
  - coercivity $\Phi_{MH}(\|\phi_Q\|\in\{0,1,10,100\})=\{0.883,0.384,40.884,4900.884\}$;
  - needle #37 retrieved with prob 1.0000 and cos 0.9991 at high surprise, against $g_h=0.0175$ at low surprise;
  - under the spike, $C_5$ error is $3.47\times10^{-4}$;
  - sleep consolidation lowers MSE from 2.1987 to $1.1\times10^{-5}$.
- Anti-blur test: "4-mode $S^1$", 6,000 chains started at φ=0. The body reports **0.00%–0.08%** blur; the table reports 0.07%.

**Row 10 — Thm 6.5 (p39), Remark 6.7 (p39), Table 9 (pp40–41).**
- Waveguide: 3-hop random-SO(12) dispersive chiral waveguide.
  - γ=0.35 gives double peaks.
  - γ=1.20 kills a naive threshold (gradient $2.23\times10^{-10}$).
  - $\gamma^*=2.0$, α=1.0 gives a single peak at step 24, ISI $5.463\times10^{-3}$, and direction invariance $8.29\times10^{-13}$ across $\tau_{latch}\in[10,10^{-3}]$.
- Remark 6.7 (all $120^2=14{,}400$ pairs):
  - $\|\mathcal T_L^2(I_6)-(M_\theta^2)^T\|_F=0.027382$;
  - (6.16) matches exact enumeration to $2.167\times10^{-17}$ (t=3) and $3.725\times10^{-17}$ (t=1);
  - $\|\mathcal T_L\|=\|\mathcal T_R\|=0.2927$;
  - 37× signal drop and 1,360× SNR collapse from L=1 to L=3.
- Table 9 training setup:
  - Xavier MLP 12→128→52, terminal 6-probe readout;
  - Rodrigues+Cayley adjoint matches FD to $1.777\times10^{-9}$; snap Jacobian to $2.413\times10^{-7}$;
  - damped Revolve adjoint at T=40 has rel. err $1.58\times10^{-9}$, against naive FP32 reversal blowup 13.72.

| Table 9 stage | Epoch | L | μ_disc | τ_latch | Max angle | In π/8 basin |
|---|---|---|---|---|---|---|
| Ia | 320 | 1 | 0 | 0.020 | 80.24° | 118/120 |
| Ib | 400 | 3 | 0 | 0.005 | 59.62° | 119/120 |
| II | 520 | 3 | 8.0 | 0.001 | 8.23° | 120/120 (117/120 pre-snap) |
| Baseline L3_only | 220 | 3 | 0 | 0.200 | 179.80° | 0/120 |

- Hardened 2,000-token stream: with $E^{mem}_{disc}$ ($\mu_{disc}=8$, $n_{snap}=12$), max $\|\Delta U\|=5.240\times10^{-3}$ and 2000/2000. Without it, final $\|\Delta U\|=3.549$ and 0/2000 (fails at step 1).

**Row 11 — Thm 6.3 (p37), Table 10 (p42), Thm 6.12 (p43).**
- Thm 6.3: $O(\beta^2)$ on a 4-node SO(4) ring, $3.778\times10^{-6}$ ($q^{base}$) and $5.048\times10^{-6}$ ($U^{base}$) at $\beta=10^{-3}$.
- Table 10 setup: two-well SO(4), $\mu_{disc}=3.2$, $T=0.70$, $\beta=0.005$, 30 trials. Truth is −2.03357 at 54.4% $P_1$ occupancy; zero-T target is −2.835.

| Table 10 estimator | Mean | Bias | SD | Variance reduction |
|---|---|---|---|---|
| CRN | −2.6350 | −0.6014 | 2.0623 | 1.0× |
| Kendall–Cranston reflection | −2.5819 | −0.5483 | 2.1340 | 0.9× |
| Score-cov | −2.0075 | +0.0261 | 0.0865 | 568.6× (my recomputation: 568.4) |
| Rao–Blackwellized | −2.8925 | −0.8589 vs finite-T (matches the zero-T target) | 0.5125 | 16.2× |

- Echo:
  - conservative gyroscopic PO-EP error $1.522\times10^{-9}$;
  - monodromy similarity $8.483\times10^{-16}$; Floquet multipliers match to $3.608\times10^{-16}$;
  - passive open-loop RK4 at Q=1.5 (γ=0.7, naive bias 48.4%) reaches $x_{rev}$ within $4.765\times10^{-8}$ with gradient rel. err $1.883\times10^{-7}$;
  - high-Q sweep over $Q\in[1,10^4]$: $Q\cdot\mathrm{RelErr}\to3.413$ (3.32% at Q=100, 0.34% at 1,000, 0.034% at $10^4$).

### 6.4 Cross-check of the ledger against the body (my audit)
- **Most numbers match the body exactly** or after rounding: 1.78e-15, 2.95/3.23e-15, 155.38°, 0.499/0.501, 1.074e-15, 0.00078/0.00106, 6.527e-15, 28/32/40, 0.9996, 100.2–143.6, 108.7, 47.7, 3,976, 84.3, 109.1, 1,056, 9/10, 0/10, 25/25, 0/25, 59.7/4.6, 61/100, 2.570e-11, −5.161e-5, 0.0166, 8.97e-15, 0.55%, 8.29e-13, 2.167e-17, 8.23°, 2.29e-8, 568.6, −2.0075/−2.03357, 16.2, 8.483e-16, 1.883e-7, 3.413.
- **Inconsistencies:**
  - (h) **Speedup range contradicted by Table 4.** Row 6, the abstract, contribution 3 ("100×–143×"), the Mode I bullet on p25 ("100×–143.6× W-cycle speedup all the way to L=64") and hard wall 3 all quote a 100× floor on π-flux. Table 4 (p26) itself lists uniform π-flux at L=32 as **84.0×** (ρ_2G=0.528, ρ_W=0.625), and the 100.2× lower end quoted in Table 12 is the scrambled π-flux L=32 value. The full measured π-flux range is 84.0×–143.6×. Minor in magnitude, but it is a direct internal numerical inconsistency in a headline claim.
  - (a) Anti-blur: 0.07% (table) vs **0.08%** (Remark 5.16).
  - (b) Row 2 attributes the "Slot-0/1 Bianchi residual" to Thm 3.5, but these are Thm 3.7's slot-coupling residuals. Thm 3.5's 3-cell residuals are $2.931/4.015/4.105\times10^{-15}$.
  - (c) $d_c\in\{2,\dots,16\}$ vs the tested $\{2,4,6,8,16\}$.
  - (d) "trace collapse to 93.63°" omits $d_c=16$; the body quotes 100.88° at $d_c=6$.
  - (e) "6–12-sweep warm-start 84.3×–109.1×" merges two different experiments (L=32, 8–12 sweeps → 84.3×; L=12, 6 sweeps → 109.1×).
  - (f) "unbiased" Score-Cov: the reported bias +0.0261 is about 1.65 standard errors ($0.0865/\sqrt{30}=0.0158$). This is consistent with zero bias, but weak evidence.
  - (g) The "Rao-Blackwellized 16.2×" estimator targets the zero-T mixture (bias −0.86 vs finite-T truth), so its variance reduction is not like-for-like.
- **"Complete" is overstated.** Body verifications missing from Table 12 are listed in §6.5.
- **Baselines are often weak or strawman:**
  - AG-MG "speedups" are per-cycle convergence-rate ratios against 4 bare weighted-Jacobi sweeps at a near-critical shift. They are not work-normalized or wall-clock, and there is no Krylov/CG or standard AMG comparison.
  - "100% EBT/MSE blur" uses an MSE or quasi-convex energy predictor, which outputs the mean by construction. It is not an actual trained EBT.
  - "0/10 pairwise QUBO" at n=20: 3-SAT with 20 variables is trivially brute-forceable ($2^{20}$ assignments), so it cannot speak to scaling. The paper only claims "sound SAT, honest UNKNOWN".
- **No uncertainty quantification.** There are no confidence intervals for the 9/10, 25/25 and 100/100 rates, nor for the Kramers switch counts in hard wall 6.
- **Reproducibility.** No code, seeds or hyperparameter files are released. "Independently cross-audited" is unexplained: by whom and how.
- **Identity checks vs tests.** Many rows check exact identities: gauge invariance, Bianchi, FD gradients, monodromy similarity. These verify implementation correctness rather than the substantive claims. That is fine, but they cannot test asymptotic statements (O(N), O(log L), NP-hardness, b = O(1) as N→∞) beyond the sizes run.

### 6.5 Verifications in the body that Table 12 omits (useful for an implementer)
- **§3:**
  - Thm 3.5 three-cell residuals (p12);
  - §3.3 gauge invariance $|\Delta E_s|=2.84\times10^{-14}$, $|\Delta E_{YM}|=0$ (p12);
  - Lemma 3.12 / Remark 3.13: 550 Haar starts on SO(6), SO(8), SO(10) plus 1,120 audit starts, zero spurious minima (p15);
  - (3.27) inward-trapping 0.409772 ≥ 0.353553 (p16);
  - Rodrigues vs matrix exponential $1.445\times10^{-15}$ (p17);
  - Thm 3.15: 10,000 consecutive noisy $S_5$ writes, 100% recovery, against failure before step 10 without $V_{disc}$ (p17);
  - Prop 3.16: 17.944× waveguide asymmetry (p17);
  - Remark 3.18: +31.9% siphoning (p18);
  - Thm 3.19: $D(50)=2.210\times10^{-26}$ (first-order) vs 0.828427 (4D-CTF), matching (3.33) to $3.25\times10^{-10}$ (p18).
- **§4:**
  - Thm 4.6: $|E_{AG\text{-}RG}-E_{RG}|=0.000$ and gauge covariance $7.981\times10^{-16}$ (p24);
  - Thm 4.8: spin glass, 15 relaxations reaching 10 distinct minima, spread 2.2728 (p26);
  - Table 4 full regimes: domain wall, rough SO(4) at σ_F = 0.25/0.60, Haar glass 45.5–61.5×.
- **§5:**
  - Thm 5.2: N=2,048 tokens, 5,608 wavepackets, 7-node chain, ±8° jitter; peak-direction error $1.82\times10^{-16}$; final error $7.40\times10^{-6}$ vs 1.5672 without $E_{disc}$ (p28);
  - Thm 5.9: scaling to N=65,536; cut 16,384 vs 4,080; φ-ratio 1.996×; U-ratio 3.984× (p31);
  - Thm 5.11: FFT SINDR·λ² ∈ [85.6, 94.8]; polarization gain; Sidon spacing 298.2 vs 25.1 dB (p32);
  - NAG-Maze $\mathcal R_{curv}=6.0$ single-probe blindspot (p34).
- **§6:**
  - Prop 6.1: geodesic FD $1.666\times10^{-11}$ (p36);
  - Thm 6.2: nullity 8 on a V=3 SO(3) triangle (p37);
  - Thm 6.3: 4-node ring $O(\beta^2)$ (p37);
  - Thm 6.4: $g^2|\max\mathrm{Re}\,\mu|\to0.0797$ and 3.54× (p38);
  - Thm 6.9: two-well barrier-split (p42);
  - §6.4: RG covariance $5.829\times10^{-16}$ and $8.885\times10^{-15}$ (p44);
  - Thm 6.13: 1D L=256 $\lambda_2=3.352\times10^{-2}$, 2D 32×32 $\lambda_2=0.1166$ (p44);
  - Table 11 (all regimes).

### 6.6 Rigor assessment of Table 12
- It is a faithful but **selective** summary of the body's numbers, with a few small inconsistencies listed in §6.4.
- It demonstrates correct implementation of many exact identities and illustrates qualitative mechanisms on toy instances.
- It does **not** establish asymptotic or complexity claims.
- Several comparisons are against weak or strawman baselines.
- There is no uncertainty quantification and no released code.

---------------------------------------------------------------------------------------------------

## 7. §7.2 Fundamental Mathematical, Complexity and Physical Hard Walls (pp47–48) — CHECKLIST ITEM 6

Intro: "A credible foundational theory must demarcate not only what it solves, but also what *cannot* be solved without violating complexity-theoretic, information-theoretic, or physical laws. Across Sections 3–6, five sharp negative boundaries are rigorously established." The items are numbered 2–6 after the empty "1.".

### Wall 1 (item 2) — Finite-Capacity Automata Ceiling and Finite-Precision Free-Group Impossibility
- **Statement.** By Myhill–Nerode, any fixed-volume cortical field with $S_{bits}$ internal state bits is a finite automaton, so it belongs strictly to REG. It cannot recognize Dyck-$k$ ($k\ge2$) beyond depth
$$D>\frac{S_{bits}}{\log_2k}$$
  without external episodic spilling through $\Omega_{hipp}$.
- Embedding free subgroups $F_2\hookrightarrow SO(3)$ does not evade this at finite precision $b$. Compact-Lie covering numbers cap distinguishable single-edge words at
$$D\le O\!\left(b\,\frac{d^2}{\log k}\right)$$
  "before exponentially close rotations collide" (§5).
- **Proof (Thm 5.12, App. B.5).**
  - The $k^D$ opening-bracket prefixes of length $D$ are pairwise Myhill–Nerode inequivalent, so $\ge D\log_2k$ bits are needed.
  - The packing number of SO(d) at resolution $\varepsilon=2^{-b}$ is $(C/\varepsilon)^{\binom d2}=2^{O(bd^2)}$. So $k^D\le2^{O(bd^2)}$, giving $D\le O(bd^2/\log k)$.
- **Standard results:** Myhill–Nerode; metric-entropy (covering-number) bound for a compact manifold of dimension $d(d-1)/2$. Correct.
- **Constructive counterpart (Thm 5.12(iii)):** a $D_{cort}$-cell chiral stack ribbon plus an external LIFO spill to $\Omega_{hipp}$ handles unbounded depth.
- **Evidence:** Dyck-4 25/25 at D ≤ 12; 0/25 at D=20 without $\Omega_{hipp}$; 25/25 with spill.

### Wall 2 (item 3) — Multi-Path Gauge Routing Complexity and Pigeonhole Walls
- **Statement:**
  - Even with exact $K_m$-head tropical covering propagation, any junction transmitting $K_{hom}$ distinct group cosets obeys $K_m\cdot T_{passes}=\Omega(K_{hom})$ ("verified tight at $K_m=4$ vs. 5").
  - Unrestricted fixed-$G$ walks are NL-complete (⊆ P).
  - Simple directed paths even over fixed $S_5$ are NP-complete, by reduction from Fortune–Hopcroft–Wyllie (1980).
  - Scaling $G=S_k$ ($k=\Theta(n)$) is PSPACE-complete (Jerrum 1985).
  - In intractable regimes 4D-CTF "cannot guarantee polynomial-time solutions unless P = NP". It instead relies on the three-channel residual $(\mathcal R_{dyn},\mathcal R_{curv},\mathcal R_{obs})$ to emit an explicit ABSTAIN/UNKNOWN certificate.
- **Proof (Thm 5.4 / App. B.2):** as in §1.3 above.
- **Assessment:**
  - Pigeonhole: a trivially true counting statement for the stated register model.
  - NL: standard (lifted product graph $V\times G$).
  - NP: correct and complete reduction.
  - PSPACE: *only for the bounded-length problem with binary length bound ℓ*, which is exactly what Jerrum's theorem and the paper's embedding address. Table 5/Thm 5.4 call this regime "PSPACE / NP-complete" and also include $S_5^m$. Unbounded reachability on one vertex is subgroup membership, which is in P. The §7.2 sentence is imprecise.
  - The ABSTAIN behaviour is sound because $E_{cell}>0$ at $T_{max}$ never proves UNSAT (Thm 5.7). It is an honest "don't know", not a refutation certificate. Calling it a "certificate" overstates it.

### Wall 3 (item 4) — Nonlinear Spin-Glass Barrier Wall Beyond Lüscher Local Coherence
- **Statement:** AG-MG accelerates linear preconditioning whenever low modes are Lüscher-locally-coherent (Lüscher 2007), preserving:
  - 100×–143.6× W-cycle speedups on structured π-flux;
  - 24×–61× linear intra-basin speedups even on rough Haar-random SO(4) gauge glasses.

  "However, controlled nonlinear experiments on an 8×8 Haar-SO(4) Higgs spin glass confirm that 10/15 trajectories freeze into distinct metastable local minima (energy spread 2.273): *no linear multigrid operator can eliminate NP-hard nonlinear free-energy barriers.*"
- **Proof (Thm 4.8 part 4, App. A.19).**
  - Any linear SPD preconditioner $M^{-1}$ applied to gradient flow $\dot\phi=-M^{-1}\nabla E$ keeps the critical-point set and Morse indices, by Sylvester's law of inertia.
  - So the deterministic preconditioned flow stays a descent flow and cannot cross energy barriers.
- **Assessment:**
  - The *linear-preconditioner-cannot-cross-barriers* part is elementary and correct: any descent flow is trapped in its sublevel component. Basins themselves are metric-dependent, so "trapped in the basin containing the initialization" should read "trapped below its initial energy level".
  - The **NP-hardness** of this specific SO(4) Higgs glass and the scaling $\Delta F\sim L^\theta$ (droplet theory) are **asserted, not proven**. Barahona-type NP-hardness results for Ising spin glasses are not cited.
  - The numerical evidence cannot test NP-hardness: 15 relaxations on one 8×8 instance.
  - Wording mismatch: Thm 4.8 reports "15 independent deterministic relaxations converge to 10 distinct … minima ($E_{min}=18.8189$, $E_{max}=21.0917$, spread 2.2728)". §7.2 rephrases this as "10/15 trajectories freeze into distinct … minima".
  - "24×–61×" combines Table 11 haar_glass (24.1–32.3×) with Table 4 / Thm 4.8 Haar glass (45.5–61.5×).

### Wall 4 (item 5) — 3D VLSI Locality and Frequency-Division Multiplexing No-Free-Lunch
- **Statement.** On unstructured Rent-$p=1$ expanders or random critical 3-SAT factor graphs without geometric locality, any 3D local processor pays an unavoidable wiring/latency floor $T=\Omega(N^{1/3})$ (Thompson 1980). Total work $\Theta(N^{4/3}d_0d_h)$ still undercuts dense attention $\Theta(N^2d_0)$ for $N\gg d_h^{3/2}$.
- Similarly, Gabor time–frequency uncertainty and cubic Higgs third-order intermodulation,
$$\mathrm{SINDR}_{uni}=\Theta\!\left(d\,\frac{\omega_0^4}{\lambda^2P_{tot}^2}\right),$$
  confine frequency-division multiplexing strictly to the linear sig waveguide.
- **Proof (Thm 5.10 / App. B.4).** For the 3D cube, vector cut capacity is $N^{2/3}$ and demand is $\Theta(N)$. The multi-commodity-flow / bisection bound gives $T\ge N/N^{2/3}=N^{1/3}$. Work is $N^{1/3}$ steps × $N d_0d_h$ per step. The crossover $N^{4/3}d_0d_h<N^2d_0 \iff N>d_h^{3/2}$; I checked this arithmetic.
- **IMD3 (Thm 5.11 / App. B.4).** Random-phase third-order spur counting. The FFT check gives SINDR·λ² ∈ [85.6, 94.8] over a 20× λ-sweep, consistent with $\propto\lambda^{-2}$.
- **Assessment:**
  - A standard bisection-width (Thompson-style) argument. Thompson (1980) is a 2D VLSI theory; the 3D version is Rosenberg / Leighton–Rosenberg, but the argument is elementary.
  - Gabor uncertainty and IMD3 growth under cubic nonlinearity are standard signal-processing facts.
  - Correct in substance.

### Wall 5 (item 6) — Velocity-Space Gyroscopic Mixing Distinction (Exact v1.1 Precision)
- **Statement.** Pure velocity-space Lorentz gyroscopic forcing $Gv$ ($\dot v=\dots+Gv$, $G=-G^T$):
  - is strictly zero-work;
  - suppresses Hopf bifurcations unconditionally;
  - preserves the exact Gibbs–Boltzmann stationary measure to <1% total-variation error under matched kinetic Langevin noise.
- "However, consistent with the $O(g^{-2})$ cyclotron guiding-center trade-off, bare velocity-space $Gv$ *does not* accelerate isolated 1D Kramers barrier escape (2.81 switches at g=5 vs. 3.04 at g=0; Sections 5 and 6)."
- "Genuine irreversible barrier-crossing speedup requires either position-space divergence-free circulation (Hwang, Hwang-Ma and Sheu 2005; Rey-Bellet and Spiliopoulos 2015) or heterogeneous mass-normalized damping $\tilde\gamma(z)$ vertical energy siphoning across the RG pyramid (+31.9% to 3.54×)."
- **Proof.**
  - Zero work: $v^TGv=0$.
  - Gibbs invariance (Thm 6.10 part 1 / Thm 5.15(ii)): $\nabla_v\cdot(M^{-1}Gv\,p)=\mathrm{tr}(M^{-1}G)p-\tfrac1T(v^TGv)p\equiv0$. The trace of a symmetric-times-skew product vanishes.
  - Hopf suppression (Thm 6.4): a quadratic-eigenvalue / energy argument, which is Thomson–Tait–Chetaev.
  - Cyclotron slowing (App. C.4): the large-$g$ asymptotics give a fast cyclotron root and a slow guiding-center root with rate $\propto g^{-2}$.
- **Assessment:**
  - Standard results: magnetic Langevin invariance; Thomson–Tait–Chetaev; guiding-center drift.
  - "1D Kramers escape" with a skew $G$ needs at least a 2D velocity space, since 1×1 skew matrices vanish. Presumably the barrier coordinate is embedded with a transverse direction; this is not stated in §7.2.
  - 2.81 vs 3.04 switches is reported without trial counts or error bars, so a ~8% difference of Poisson-like counts is not resolvable from what is shown.
  - The **"+31.9% to 3.54×"** figures measure deterministic linear relaxation rates (spectral abscissa, Remark 3.18 and Thm 6.4), not stochastic barrier-crossing rates. They do not test the "barrier-crossing speedup" claim they are attached to.

**Overall rigor of §7.2:**
- Walls 1, 2 (with the PSPACE qualifier) and 4 are correct restatements of standard theory.
- Wall 3's NP-hardness is unproven.
- Wall 5 mixes standard theorems with thin empirical support.
- "Rigorously established" is accurate only for the standard parts.

---------------------------------------------------------------------------------------------------

## 8. §7.3 Open Systems and Empirical Falsification Gates A–E (pp48–49) — CHECKLIST ITEM 7

Intro: "With the core mathematical structure of 4D-CTF v1.1 closed across five of its foundational theoretical fronts, the remaining obstacles separating this framework from a practical large-scale foundation model are decisively *systems engineering and empirical scaling questions*:"

- **Gate A — Fused GPU small-block $SO(d_h)^K$ and Block-QR kernels.**
  - MH-FatRG and Volume-Matched RG cut asymptotic scaling to $O(N\log N\cdot d\,d_h^2)$, with theoretical language-FLOPs crossover $N_{cross}=\Theta(N_{cort}d_h\log L)$ (~8k–16k).
  - However, naive PyTorch eager operations are severely memory-bandwidth-bound on Tensor-Core GPUs. The affected operations are small 6×6 / 8×8 orthogonal blocks, Cayley solves, 3D stencil gathers and 2×2 block-QR factorizations.
  - Register-resident fused CUDA/Triton kernels are required to reach a practical wall-clock crossover at $N\gtrsim$32k–128k.
  - On short-to-medium dense sequences ($N\lesssim$8k), FlashAttention, ATLAS (Behrouz, Li 2025) and Mercury (Khanna 2025) "remain latency-optimal".
- **Gate B — High-dimensional localized score-covariance control variates.**
  - Single-phase score-covariance Boltzmann R-GEP, $-\tfrac1T\mathrm{Cov}_{p_\theta}(\mathcal L,\mathrm{grad}_\theta E)$, eliminates the $O(1/|\beta|)$ barrier-split divergence on frustrated SO(4).
  - But when a macroscopic loss $\mathcal L=\sum_i\ell_i$ aggregates $N\gg10^4$ spatially distant sites, a global scalar $\mathcal L$ injects $O(\sqrt N)$ unrelated spatial noise into local updates.
  - Scaling to large fields requires pairing score-covariance estimators with spatially localized receptive-field baselines (De 2026).
  - §6.3 (p42) phrases this as keeping variance $O(1)$ rather than $O(N)$, i.e. std $O(\sqrt N)$. This is the standard REINFORCE/likelihood-ratio credit-assignment variance problem.
- **Gate C — Unsupervised next-token curriculum for open-domain WRITE.**
  - The Stage Ia/Ib/II curriculum breaks the $\mathcal T_L/\mathcal T_R$ non-Abelian Haar-cancellation barren plateau using explicit $L=1$ single-step group supervision on $S_5$.
  - Scaling to open-domain language and code requires verifying that dense per-token self-supervised next-token prediction probes act as an effective implicit $L=1$ symmetry breaker without ground-truth algebraic labels.
- **Gate D — Spontaneous cortical atlas emergence on $z=0$.**
  - §5 proves constructive capacity for a functionally partitioned sensory surface ($\Omega_{syn},\Omega_{ent},\Omega_{buf},\Omega_{hipp}$).
  - Open empirical test: whether end-to-end pretraining spontaneously self-organizes low-distortion semantic atlases on $z=0$, outperforming matched random surface-permutation controls, or needs lightweight neighbourhood regularization.
- **Gate E — Continuous-to-discrete parallel token decoding latency.**
  - Mapping continuous Higgs/Langevin samples over large vocabularies ($|\Sigma|\sim10^5$) to discrete token streams at competitive wall-clock throughput requires parallel block-decoding output heads.
  - These must be benchmarked directly against diffusion LLMs (Sahoo 2024; Nie 2025; Khanna 2025) and energy/predictive world models (Assran 2025; Gladstone 2026; Mur-Labadia 2026).

**Meaning.** These are the paper's declared open problems, the conditions under which its large-scale promise would be confirmed or refuted.

**Assessment:**
- The gates are reasonable and mostly falsifiable. Gate A and Gate B are quantitative. Gates C and D are scientific (learning-theoretic) questions rather than "systems engineering", so the framing "decisively systems engineering" understates them.
- §7.3 gives no numeric pass thresholds for C, D or E. Table 13 supplies some.
- The crossover numbers (~8k–16k; 32k–128k) are projections; no GPU measurements are reported.
- "Closed across five of its foundational theoretical fronts" overstates the body. The (3.27) extension is open, the spin-glass hardness is unproven, and the ℓ4 global landscape rests on citations.
- **Naming collisions.** §6.4 (p46) defines developmental "Gate D1 / D2 / D3" (Stages D1–D3), unrelated to Gate D here. Table 1 refers to "Gate A, Section 7". Table 13 uses Gates 0–3. The paper thus has three gate taxonomies (A–E, 0–3, D1–D3).

---------------------------------------------------------------------------------------------------

## 9. Table 13 (p49) — CHECKLIST ITEM 8 (reproduced completely)

Caption: "Stage-gated empirical falsification roadmap translating 4D-CTF v1.1 from closed mathematical theory to large-scale experimental validation."

| Stage Gate | Implementation Deliverable | Hard Quantitative Pass / Falsification Criterion |
|---|---|---|
| Gate 0 (Reference Core) | PyTorch FP64/FP32 v1.1 solver (C-O-R_G-B-D + AG-MG + $\mathcal F_{CH}$ + Score-Cov. R-GEP) | Reproduce all 17 v1.0 unit identities ($<10^{-11}$ grads, exact Bianchi, 0.00 flat cell) and all Table 12 v1.1 invariants in unified batched code. |
| Gate 1 (Paper 0: E1–E5) | Minimal 4×4 → 32×32 Tri-Sector MH-FatRG prototype | End-to-end learned WRITE (2,000/2,000 tokens), 15 → 45 maze, critical 3-SAT ≥ 90%, π-flux AG-MG ≥ 100× speedup, and Multi-Path E5 NAG-Maze outperforming Transformer++, DeltaProduct, TRM, AKOrN, CTM, and EBT at matched FLOPs. |
| Gate 2 (Paper 1: Systems & CLS) | Fused Triton $SO(d_h)^K$ + Block-QR kernels; Dyck-k, relational QA, occlusion video | Verify real GPU wall-clock crossover at N ≥ 32k–128k, 0% swap-error relational QA and Dyck spill via $\mathcal F_{CH}$, 0% off-manifold blur vs. EBT, and localized control-variate stability at N ≥ 10⁴. |
| Gate 3 (Paper 2: Web Scale) | Open-domain language and multimodal world-model pretraining | Match or exceed Transformer++, ATLAS, LLaDA/Mercury, and V-JEPA 2.1 at matched compute on long-context (N ≥ 64k) reasoning suites, beating random z = 0 permutation controls. |

**Mapping to Gates A–E (my reading):**
- Gate A → Gate 2 (Triton kernels, N ≥ 32k–128k).
- Gate B → Gate 2 (localized control variates at N ≥ 10⁴).
- Gate C → Gate 3 (open-domain language).
- Gate D → Gate 3 ("beating random z=0 permutation controls").
- Gate E → Gate 3 (LLaDA/Mercury, V-JEPA 2.1).
- Gate 1 re-runs the Table 12 toy results in a single learned prototype and adds the competitor comparison at matched FLOPs.

**Assessment:**
- Gates 1–3 carry concrete, falsifiable thresholds; this is good practice.
- Gate 0 relies on undefined objects:
  - "17 v1.0 unit identities" are never enumerated anywhere in the paper;
  - "C-O-R_G-B-D" is an undefined acronym, appearing only here;
  - "v1.0" is identified in the body with the locked §3 architecture, but it is not a cited document.
- Gate 1's "E1–E5": only E5 (NAG-Maze, §5.4) is defined; E1–E4 appear nowhere.
- "Paper 0/1/2" are future papers.
- Contribution 6 calls these "five stage-gated milestones", but there are four stage gates here.
- §7.1 says experiments ran in NumPy; Gate 0 promises a PyTorch reference solver, which is future work.

---------------------------------------------------------------------------------------------------

## 10. §7.4 Concluding Remarks (p49) — CHECKLIST ITEM 9

**Text.** "Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1) demonstrates that exact non-Abelian state tracking, multi-path non-flat routing, multiscale frustrated relaxation, interference-free variable binding with stable episodic memory, anti-blurring multimodal generation, and scalable local Riemannian credit assignment can all emerge from a *single* conservative, gauge-covariant 3+1 D field theory without ad-hoc architectural patches. By replacing hand-waved heuristics with exact proofs, controlled counterexample-driven verifications, and explicit complexity and physical impossibility walls, the framework is now mathematically self-contained and ready for disciplined empirical falsification along Gates 0–3."

**Assessment:**
- **"Demonstrates" exceeds the scope disclaimer.** Capabilities are shown only on toy instances, each separately.
- **"Conservative" is a misnomer.** The dynamics is dissipative ($\dot L\le0$ with $\Gamma\succ0$). Only the gyroscopic part is zero-work and the forces are potential-derived.
- **"Without ad-hoc architectural patches" conflicts with the body.** The body uses many non-variational components:
  - latches, Rodrigues writes and Protocol 1B;
  - Algorithm 2 AG-MG with Gram–Schmidt / block-QR;
  - curricula and homotopy, Revolve checkpointing and score-covariance estimators;
  - an external LIFO spill and atlas zone partitions;
  - sector-specific locked parameters (Table 2).
- **"Mathematically self-contained" is not accurate:**
  - Lemma 3.12(4) (no spurious minima) rests on external citations (Boumal 2024, Jin 2026);
  - the oblique lock extension (3.27) is stated as an open problem;
  - Gate 0's identities are undefined.
- Gates 0–3 are consistent with Table 13. The five Gates A–E are not mentioned in the conclusion.

---------------------------------------------------------------------------------------------------

## 11. References (pp50–53): what is inherited from each, and where strong claims rest on a citation

The bibliography has 100 entries (author–year style; counted programmatically). Below they are grouped by role, each with the mechanism the paper says it inherits and where it is used. "[✓]" marks bibliographic data that matches my knowledge. "[unverifiable]" marks 2026 preprints beyond my knowledge.

### 11.1 Complexity, formal languages, VLSI (support the expressivity separations and hard walls)
- **Barrington 1989** (JCSS 38(1)) [✓]. NC¹-completeness of non-solvable group word problems ($S_5$). Used in §2.1, §5.1 and Table 1 for the $S_5$ separation from TC⁰. *The separation from Transformers is conditional on TC⁰ ⊊ NC¹, an open conjecture.*
- **Hahn 2020** (TACL) [✓]; **Weiss, Goldberg, Yahav 2021** (RASP, ICML) [✓]; **Merrill, Petty, Sabharwal 2024** (Illusion of State, ICML) [✓]; **Yao et al. 2021** (bounded-depth Dyck, ACL) [✓]. Limits of attention/SSMs (TC⁰) and Dyck processing; §2.1, §5.1, Thm 5.12.
- **Fortune, Hopcroft, Wyllie 1980** (TCS 10(2)) [✓]. NP-completeness of the directed $s$–$m$–$t$ simple path problem. Basis of the 3-line reduction for regime 3 (correct).
- **Jerrum 1985** (TCS 36) [✓]. PSPACE-completeness of minimum-length generator sequences. *Strong claim resting on citation:* "PSPACE-complete for scaling $S_k$" holds only for the bounded-length variant.
- **Thompson 1980** (CMU PhD thesis, VLSI) [✓]. Bisection/area-time lower bounds. Used for $T=\Omega(N^{1/3})$ in 3D and for apex-choke bounds (Thm 5.9). It is a 2D theory; the 3D bound follows the same argument.
- **Leiserson 1985** (Fat-Trees, IEEE TC) [✓]. Capacity doubling toward the root becomes MH-FatRG $K_{z+1}=2K_z$ (§5.2). Cited once.
- **Jelassi et al. 2024** (Repeat After Me, ICML) [✓]. Copying lower bound for fixed-state SSMs. Motivates $\Omega_{hipp}$ and Prop 5.8's capacity ceiling.

### 11.2 Sequence models, test-time memory, recursive/energy-based reasoning (competitors and lineage)
- **Vaswani 2017** [✓]; **Dao & Gu 2024** (SSD/Mamba-2) [✓]; **Yang, Kautz, Hatamizadeh 2025** (Gated DeltaNet, ICLR) [✓]; **Grazzi et al. 2025** (negative eigenvalues, ICLR) [✓].
- **Siems et al. 2025** (DeltaProduct) [✓]. $n_h$ Householder products solve $S_{n_h+1}$ in one layer; the paper concedes that 4-step rank-2 $S_5$ rotation is not novel.
- **Sun et al. 2024** (TTT); **Behrouz, Zhong, Mirrokni 2025** (Titans); **Behrouz, Razaviyayn et al. 2025** (MIRAS); **Behrouz, Li et al. 2025** (ATLAS); **Das et al. 2024** (Larimar). Test-time memory competitors; ATLAS appears in Table 1, Gate A and Gate 3.
- **Bai, Kolter, Koltun 2019** (DEQ); **Geiping et al. 2025** (recurrent depth); **Jolicoeur-Martineau 2025** (TRM: 45% ARC-AGI-1, 7M params) [✓]; **Gladstone et al. 2026** (EBT, ICLR Oral).
  - EBT is used as the "mode blur" baseline: Table 1 †, the anti-blur row of Table 12, and Gate 2. *The "100% EBT/MSE blur" comparison rests on characterizing EBT as quasi-convex/mean-seeking; the experiment uses an MSE/convex proxy, not an actual EBT.*
- **Hoover et al. 2023** (Energy Transformer). Log-sum-exp Hopfield attention as the Legendre dual of simplex KL gating, credited for $E^{comp}_{gate}$. A standard convex-conjugacy fact.
- **Sahoo 2024** (MDLM); **Nie 2025** (LLaDA); **Khanna 2025** (Mercury, 1,109 tok/s on H100) [✓]. Diffusion LLM competitors (Gate E, Gate 3).
- **Assran 2025** (V-JEPA 2); **Mur-Labadia 2026** (V-JEPA 2.1, ECCV) [unverifiable]. World-model competitors (Gate E, Gate 3).

### 11.3 Oscillatory, wave, binding and neuroscience lineage
- **Rusch 2022** (GraphCON); **Keller & Welling 2023**; **Keller et al. 2024**; **Liboni et al. 2025** (traveling waves). Wave encoding of history; inspires the sig waveguide.
- **Miyato 2025** (AKOrN, ICLR Oral); **Darlow 2025** (CTM; "≈2.4× slowdown vs LSTMs" feeds Table 1's "Low (2.4×)"); **Rohan 2024** (DONN). Closest dynamical neighbours.
- **Cruddas, Pang, Fornito 2026** (Neuron) [unverifiable]. Traveling waves over synchrony.
- **Greff 2020**; **Locatello 2020** (Slot Attention); **Löwe 2022** (CAE); **Panichello & Buschman 2021** (Nature) [✓]; **Alleman 2024** (PNAS). Binding problem and swap errors; motivate gauge-fiber role-filler binding (Prop 5.13).
- **Plate 1995** (HRR) [✓]. Single-vector VSA/HRR crosstalk variance ~M/d; the swap-catastrophe baseline (59.7%→4.6%).
- **McClelland, McNaughton, O'Reilly 1995** (CLS) [✓]; **Ramsauer 2021** (Modern Hopfield) [✓]; **Whittington 2020** (TEM, Cell) [✓]; **Whittington 2025** (Neuron). Cortical–hippocampal free energy $\mathcal F_{CH}$, the Query/Value port and atlas zones.
- **Wang & Roychowdhury 2019** (OIM); **Khan 2025**; **Sikhakollu 2024** (circuit-based 3-SAT for OIMs, UCNC); **Sun, Burns, Huang 2025**. The OIM lesson that pairwise QUBO fails on 3-SAT; inherited as the 3-body $E^{(3)}_{cell}$ with Higgs amplitude locking.

### 11.4 Geometry, sheaves, gauge equivariance, lattice gauge theory
- **Singer & Wu 2012** (connection Laplacian; author name garbled as "H.- tieng") [✓]; **Cohen 2019** (gauge-equivariant CNN); **Bodnar 2021** (CW networks); **Bodnar 2022** (Neural Sheaf Diffusion).
- **Barbero et al. 2022 ×2.** The arXiv ID 2206.08702 is attached to "Sheaf Attention Networks". To my knowledge that ID belongs to "Sheaf Neural Networks with Connection Laplacians"; this is a probable cosmetic slip, not certain.
- **Bourgerie, Girdzijauskas, Fodor 2026** (Deep Neural Sheaf Diffusion) [unverifiable]. Vanishing disagreement at depth; motivates Thm 3.19's Higgs cure.
- **Heilig 2025** (pH-DGN). Zero-work skew interconnections lifted to $G_{ij}=\kappa_{ij}U_{ij}$.
- **Favoni 2022** (L-CNN, PRL) [✓]; **Wilson 1974** (Confinement of Quarks, PRD) [✓]. Wilson loops/plaquette action; continuum Yang–Mills limit (App. A, Thm 3.9).
- **Hashemi 2025** (Tropical Attention); **Masing 2025** (tropical Dijkstra); **Smets 2023** (PDE-G-CNNs, JMIV) [✓]. Max-plus (tropical) competition behind Protocol 1B.

### 11.5 Multigrid and numerical linear algebra
- **Lüscher 2007** (local coherence, JHEP 0707:081) [✓].
  - *Strong claim resting on citation:* §2.4 says Lüscher "proved local coherence". Local coherence is an empirically supported property with heuristic justification.
  - Thm 4.8 part 2 assumes it as a hypothesis and asserts it is "proved for flat, gauge-scrambled flat, uniform/scrambled π-flux, coherent domain walls, and smooth Lattice-QCD roughness σ_F ≲ 0.3". For π-flux it follows from Thm 4.5; for rough fields it is numerical.
- **Brannick 2008** (PRL 100, 041601) [✓]; **Babich 2010** (PRL 105, 201602) [✓]; **Frommer 2014** (DD-αAMG, SISC) [✓]. Adaptive test-vector setup, Galerkin coarsening, Babich–Frommer oversampling ($N_v=2d_h+4$).
- **Lehner & Wettig 2023, 2024** (PRD) [✓]; **Pfahler 2026** [unverifiable]. Gauge-equivariant neural preconditioners; warm-start / zero-sweep amortization in Thm 6.14.
- **Lebedev & Finogenov 1971** [✓]. Stable ordering of Chebyshev iteration parameters (1-hop Chebyshev smoothing, Thm 6.14).

### 11.6 Optimization, dynamics, stochastic processes, learning rules
- **Scellier & Bengio 2017** (EP) [✓].
  - Basis of R-GEP.
  - **Laborieux & Zenke 2022** (holomorphic EP); **Laborieux & Zenke 2024** (Jacobian homeostasis).
  - **Høier, Kerjan, Scellier 2026**; **Kerjan, Høier, Scellier 2026** (ImageNet EP, "13.23% vs 12.2% top-5"; its bibliography title is "Training a Predictive Coding Network on ImageNet Using Equilibrium Propagation", while the body describes it as "centered EP … on VGG10"); **Kendall J. 2026**; **Shi et al. 2026** — all [unverifiable].
  - *Missing:* Laborieux et al. 2021 (symmetric nudging, the source of $O(\beta^2)$ centered EP).
- **López-Pastor & Marquardt 2023** (Hamiltonian Echo Backprop, PRX 13, 031020) [✓]. Forerunner of Echo PO-EP.
- **Griewank & Walther 2000** (Revolve, ACM TOMS) [✓]. $O(\log T)$ checkpointing memory for the damped adjoint (Thm 6.8).
- **Hairer, Lubich, Wanner 2006** (Geometric Numerical Integration) [✓]. Strang splitting for the integrator (§6.2).
- **Wunderlich & Pehle 2021** (EventProp) [✓]; **Zenke & Ganguli 2018** (SuperSpike) [✓]. Event-gradient pathologies motivating the soft-peak surrogates.
- **Boumal 2023** (manifold optimization textbook) [✓]. Riemannian gradient $\mathrm{grad}f=U\,\mathrm{skew}(U^T\nabla f)$, Weingarten/Hessian, Riemannian IFT.
- **ℓ4-landscape references.**
  - **Zhai et al. 2020** (JMLR 21(165)) [✓]. ℓ4 maximization over O(d); global maxima are signed permutations.
  - **Boumal 2024** "Maximizing the 4-Norm over Orthogonal Matrices Has a Benign Landscape" — *no venue or identifier given; I could not confirm it.*
  - **Jin 2026** (arXiv:2607.12431) [unverifiable].
  - *Strong claim resting mainly on citation:* Lemma 3.12(4) and App. A.6 state that "Global absence of spurious local minima on O(d) is proved by Boumal (2024) and Jin (2026)". This is the global robustness of the mem register; the paper's own evidence is 550 + 1,120 random starts.
- **Kramers 1940** (Physica) [✓]. Barrier-crossing rates; the $\Omega(1/|\beta|)$ barrier-split variance (Thm 6.9).
- **Hwang, Hwang-Ma, Sheu 2005** (AAP) [✓]; **Rey-Bellet & Spiliopoulos 2015** (Nonlinearity) [✓]. Irreversible drifts accelerate Langevin sampling. Used for the position-space circulation route in Remark 3.18, Remark 5.16 and wall 5; correctly attributed.
- **Kendall W.S. 1986**; **Cranston 1991**; **Wang F.-Y. 2014**; **Eberle 2016**; **Eberle, Guillin, Zimmer 2019** — all [✓]. Reflection couplings; the Kendall–Cranston baseline (0.9×) in Table 10.
- **Wang & Du 2025** (Equilibrium Matching); **Gower 2026** (FlowEqProp) [unverifiable]; **De 2026** (Symmetric EP for Thermodynamic Diffusion) [unverifiable]. Score/flow-based EP. De 2026 supplies the localized control variates required by Gate B.

### 11.7 Citation-related concerns (summary)
1. Several pivotal claims rest mainly on citations:
   - the ℓ4 global landscape (Boumal 2024 without a venue; Jin 2026 preprint);
   - PSPACE-completeness, which applies only to the bounded-length variant;
   - Lüscher local coherence, mis-described as "proved";
   - the TC⁰ limitation, which is conditional;
   - the EBT blur characterization.
2. Twelve 2026-dated references cannot be fully verified by me: Bourgerie, Cruddas, De, Gladstone (ICLR 2026 Oral), Gower, Høier, Jin, Kendall J., Kerjan, Mur-Labadia, Pfahler, Shi; plus some 2025 venue claims. I make no claim that they do not exist.
3. Missing attribution: Laborieux et al. 2021 (centered EP $O(\beta^2)$); Thomson–Tait–Chetaev (gyroscopic stability); standard references for the half-flux (Hofstadter) band structure; Barahona-type spin-glass NP-hardness.
4. Cosmetic slips: "[Preprint]" on published works; the garbled Wu name; a likely mismatched arXiv ID for Sheaf Attention.

---------------------------------------------------------------------------------------------------

## 12. Cross-module consistency problems found in my range

| # | Item | Discrepancy | Severity |
|---|---|---|---|
| 1 | Anti-blur | Table 12: 0.00–0.07% vs Remark 5.16: 0.00–0.08% | minor |
| 2 | Bianchi row | Ledger attributes Thm 3.7's slot residuals to Thm 3.5 | minor |
| 3 | Anchor test set | "{2,…,16}" vs body {2,4,6,8,16}; trace angle 93.63° (d_c=16) vs body 100.88° (d_c=6) | cosmetic |
| 4 | Warm-start | "6–12-sweep 84.3–109.1×" merges different L/setups; 6 sweeps (L=12) gave more speedup than 8–12 sweeps (L=32) | minor |
| 5 | Spin glass | "10/15 trajectories freeze into distinct minima" vs Thm 4.8 "15 relaxations → 10 distinct minima" | minor |
| 6 | Gate counts | Abstract "five … gates" (A–E) vs contribution 6 "five stage-gated milestones" vs Table 13 four stage gates (0–3) vs §7.4 "Gates 0–3" | minor |
| 7 | Gate naming | Gate D (§7.3) vs Gate D1–D3 (§6.4) | cosmetic |
| 8 | Speedup ranges | abstract 100–143.6×; contribution 3 100–143×; Thm 4.8 66–143×; wall 3 100–143.6× (π-flux) and 24–61× (Haar glass) | cosmetic (different regimes) |
| 13 | π-flux speedup floor | abstract / Table 12 row 6 / p25 Mode I / wall 3 claim ≥100× to L=64, but Table 4 uniform π-flux L=32 = 84.0× | minor (headline-number inconsistency) |
| 9 | PSPACE wording | Abstract/§7.2 "PSPACE-complete for scaling S_k" vs Table 5/Thm 5.4 "PSPACE / NP-complete" with bounded-length proof | major (precision of a complexity claim) |
| 10 | "Four" | Four paradigms (three enumerated) / four capabilities / four-way separation use different groupings | minor |
| 11 | Undefined | "17 v1.0 unit identities", "C-O-R_G-B-D", E1–E4 | minor |
| 12 | Completeness | "Table 12 consolidates the complete numerical verification suite" but omits roughly 20 body verifications | minor |

---------------------------------------------------------------------------------------------------

## 13. Notation glossary (symbols used in my range)

**Lattice and complex**

| Symbol | Meaning |
|---|---|
| 4D-CTF | Four-Dimensional Cortical Tensor Fields; "3+1D" = 2D grid + scale axis z + deliberation time t |
| $b_{rg}=2$ | dyadic RG coarsening factor; $\mathcal K=(\mathcal V,\mathcal E,\mathcal P,\mathcal C)$ the cellular complex (vertices, edges, plaquettes, 3-cells) |
| $L,N,Z$ | $L=\max(X_0,Y_0)$; $N=X_0Y_0$ base sites; $Z=\lceil\log_2L\rceil+1$ scales; $z$ layer index ($z=0$ sensory surface) |

**Fields and connections**

| Symbol | Meaning |
|---|---|
| $\phi_i, v_i$ | matter field and velocity $\dot\phi_i$; sectors sig (linear waveguide), mem (discrete register), comp (continuous reasoning) |
| $w_e^{(s)}$, $q_e$ | conductances; $w_e^{(s)}=w_{min}+\Delta w\,\sigma(q_e)$; $q_e$ logit |
| $U_{ij}\in G_z$ | parallel transport, $U_{ij}=U_{ji}^T$ |
| $G=SO(d_{sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$ | structure group; $K_m,K_c$ head counts; $d_h=\max(d_{sig},d_m,d_c)$; $d_z$ total width |
| $H_p$ | plaquette holonomy; $H_p=-I$ is uniform π-flux (maximal frustration) |
| $B_d^+$ | hyperoctahedral rotation group (signed permutation matrices, det +1); $S_5\subset B_6^+$ via $\rho(\sigma)=P_\sigma\oplus\mathrm{sgn}\,\sigma$ |

**Energy and dynamics**

| Symbol | Meaning |
|---|---|
| $L=K+E$ | unified Lyapunov functional; $K$ kinetic, $E$ potential (sum of 9 terms (3.6)) |
| $\beta^{(s)},\mu^{(s)}_{disc},\mu^{(s)}_U,c_U$ | Wilson coupling, ℓ4 crystal strength, log-det anchor strength, anchor offset ($c_U>1$, default 1.1) |
| $E^{comp}_{YM},E^{mem}_{disc},E^{spec}_{anchor},E^{comp}_{gate},E^{(3)}_{cell},E_{mc},E^\perp_{RG},E^\parallel_s,E_{pot}$ | energy terms; see §0 |
| $\Gamma,\tilde\gamma(z)$ | damping and mass-normalized damping; $G(U)$ chiral gyroscopic operator with $\kappa_{ij}$ (antisymmetric) and $\Omega^{gyro}$ (skew) |
| $\mathrm{Pe}_{gyro}$ | gyroscopic Péclet number $\|G\|/\|\Gamma\|$ |
| $\epsilon_{mem}$ | coupled lock ratio $c^2_{mem}w^{mem}_{max}\|\phi_i\|\|\phi_j\|/\mu_{disc}$; lock iff $<\tfrac12$ |
| $\lambda,A$ | Higgs stiffness and interior quadratic form; $\Delta E_{blur}=(\lambda-\lambda_{min}(A))^2/(4\lambda)$ |

**Phases, residuals and memory interface**

| Symbol | Meaning |
|---|---|
| WRITE / RELAX / READ | operating phases |
| $\mathcal R_{dyn},\mathcal R_{curv},\mathcal R_{obs},\mathcal R_{task}$ | residual channels; outputs COMMIT/SAT, CONTINUE, ABSTAIN/UNKNOWN |
| $\Omega_{hipp},\Omega_{read},\Omega_{syn},\Omega_{ent},\Omega_{buf},\Omega_{in}$ | surface zones on $z=0$ (hippocampal port, readout, syntactic stack ribbon, entity atlas, context buffer, input) |
| $\mathcal F_{CH}$, $\Phi_{MH}$ | cortical–hippocampal free energy; its Modern-Hopfield (Ramsauer) term |
| $g_h$ | hippocampal gate |

**Routing and multigrid**

| Symbol | Meaning |
|---|---|
| MH-FatRG | Multi-Head Fat-RG pyramid, $K_{z+1}=2K_z$; Slot-0/Slot-1 parent coarse slots |
| AG-MG | adaptive gauge multigrid; $N_v$ test vectors; GS Gram–Schmidt; $\rho_{2G},\rho_W$ two-grid and W-cycle contraction factors; $k_{smooth},\lambda_{lo}$ Chebyshev parameters |
| $K_{hom}$, $T_{passes}$ | number of distinct group cosets / homotopy classes arriving at a junction; wavefront passes |
| $\mu^{spin}_w$ | spinodal KL-weight threshold; $\Delta^2=\|P_\gamma-g_{req}\|_F^2$; $g_{req}$ required holonomy |
| $\mathcal M(P,Q)=\tfrac16\mathrm{tr}(P^TQ)$ | resonance; $\tau_{match}=0.75$ |

**Capacity and complexity**

| Symbol | Meaning |
|---|---|
| $S_{bits},b,D,D_{cort},k$ | state bits, precision bits, Dyck depth, cortical ribbon depth, bracket types |
| $d_0$ | base message width |
| Rent exponent $p$ | graph locality class ($p=1$: expanders) |
| $N_{cross},N_{cort}$ | crossover length and cortical lattice size |
| $\mathrm{SINDR}_{uni}$ | signal-to-intermodulation-noise-and-distortion ratio; $\omega_0$ carrier, $P_{tot}$ total power |

**Learning**

| Symbol | Meaning |
|---|---|
| R-GEP | Riemannian Generalized Equilibrium Propagation; $\beta$ nudge, $T$ temperature |
| Score-Cov | $-\tfrac1T\mathrm{Cov}_{p_\theta}(\mathcal L,\mathrm{grad}_\theta E)$ |
| CRN | common random numbers |
| $\mathcal T_L,\mathcal T_R$ | twisted transfer superoperators (Haar-twirled), $\rho_{mix}$ their norm |
| $\gamma^*_{sig}=2\sqrt{\alpha_{sig}}$ | critical damping; ISI inter-symbol interference |
| Echo PO-EP | echo periodic-orbit EP; $Q$ quality factor |

**Benchmarks and gates**

| Symbol | Meaning |
|---|---|
| NAG-Maze (E5) | non-Abelian gauge maze benchmark |
| Gates A–E | §7.3 open questions |
| Gates 0–3 | Table 13 stage gates |
| Gates D1–D3 | §6.4 developmental stages |

---------------------------------------------------------------------------------------------------

## 14. Cross-references from my range to other sections
- **Abstract (i):** §4.1 (Lemma 4.1, Thm 4.2, Thm 4.3/Alg. 1, Table 3); §5.1 (Thm 5.4, Table 5); App. A.14–A.16, B.2.
- **Abstract (ii):** §4.2 (Thm 4.5, Thm 4.6, Remark 4.7/Alg. 2, Thm 4.8, Table 4); §6.4 (Thm 6.14, Table 11); App. A.17–A.19, C.12.
- **Abstract (iii):** §5.2 (Thms 5.9–5.11, Table 7); §5.3 (Thm 5.12, Prop 5.13, Thm 5.14, Thm 5.15, Remark 5.16); App. B.4–B.5.
- **Abstract (iv):** §6.2 (Thm 6.5, Thm 6.6, Remark 6.7, Thm 6.8, Table 9); App. C.5–C.7.
- **Abstract (v):** §6.1 (Prop 6.1, Thms 6.2–6.4); §6.3 (Thm 6.9, Thm 6.10, Remark 6.11, Thm 6.12, Table 10); App. C.1–C.4, C.8–C.10.
- **Contribution 2:** §3 (Thm 3.4, Thm 3.5/Cor 3.6, Thm 3.7, Thm 3.11/Lemma 3.12, Thms 3.14–3.15, Prop 3.16, Thm 3.17, Thm 3.19, Prop 3.20, Thm 3.21); App. A.1–A.13.
- **Table 1 entries:** Prop 3.2, Prop 3.8, Thm 5.2, Thm 5.6, Thm 6.13, Thm 3.5, Thm 5.15, §6; footnote ‡ → Gate A.
- **§2.7 thesis:** Thm 5.18 / Table 8 (§5.4).
- **Table 12 rows:** see §6.3 above for page-level sources.
- **Hard walls:**
  - wall 1 → Thm 5.12, Prop 5.8;
  - wall 2 → Thm 5.4, Thm 5.7, Table 3;
  - wall 3 → Thm 4.8, Table 4, Table 11;
  - wall 4 → Thms 5.9–5.11, Table 7;
  - wall 5 → Remark 3.18, Thm 3.17, Thm 6.4, Thm 6.10, Remark 5.16, Remark 6.11.
- **Gates:**
  - A → Table 1 ‡, Remark 5.17;
  - B → Thm 6.10, Remark 6.11;
  - C → Thm 6.6/6.8 curriculum (Table 9);
  - D → §5.3 atlas zones;
  - E → Thm 5.15;
  - Gates 0–3 → Table 13; developmental Gates D1–D3 → §6.4 (p46).
