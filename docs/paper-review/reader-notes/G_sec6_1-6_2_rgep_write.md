> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader G — §6.1–6.2 (pp. 35–41) + Appendix C.1–C.7 (pp. 73–78)
## Riemannian Generalized Equilibrium Propagation (R-GEP) on SO(d) and End-to-End WRITE Trainability

Paper: *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*, 82 pp.
Pages read as images: 1, 9–11 (orientation), 34–41 (main text; 35–41 = my range), 73–78 (Appendix C.1–C.7). Supporting greps in §3 (pp. 14–18: Lemma on $B^+_{d}$, Thm 3.14, (3.28), Thm 3.15, §3.5 Thm 3.17/Rem 3.18, Prop 3.20), §5 (Thm 5.2, p. 27–28), §6.4 (Thm 6.13, p. 44), §7.1 ledger (p. 47).
Zoomed crops (200 dpi) were rendered for every theorem box to read sub/superscripts exactly.

Conventions in these notes:
* "**Paper:**" = faithful restatement; "**Assessment:**" = my own judgment; "**[my check]**" = a numerical test I ran myself (scripts in `../reader-scripts/g_checks/`). Anything marked *inferred* is not stated in the paper.
* Rendering glitches (empty "1." list items, empty bullets, the (6.4) equation number overprinting "SΩ)", "2,000/2,000" typeset as a fraction "2, 000/2, 000") are cosmetic and ignored except where they create ambiguity.

---------------------------------------------------------------------------------------------------

## 0. Locked notation from §3 that §6.1–6.2 relies on (orientation, pp. 9–11, 14–18)

* **Three-sector multi-head product-group bundle (Def. 3.3).** At vertex $i\in\mathcal V_z$ the fiber is
  $\mathbb R^{d_z}=\mathbb R^{d_{\rm sig}}\oplus\bigoplus_{k=1}^{K_{m(z)}}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_{c(z)}}\mathbb R^{d_c}$, $\phi_i=(\phi_i^{\rm sig},\phi_i^{\rm mem},\phi_i^{\rm comp})$, $v_i=\dot\phi_i$, with small heads $d_{\rm sig},d_m,d_c\in\{4,6,8\}$ ($d_m=6$ for $\rho:S_5\hookrightarrow SO(6)$). Each oriented edge carries
  $U_{ij}=U_{ji}^T={\rm blockdiag}\big(U^{\rm sig}_{ij},\{U^{{\rm mem},(k)}_{ij}\}_{k},\{U^{{\rm comp},(r)}_{ij}\}_r\big)\in G_z=SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$.
* **Edge conductances (3.4):** $w_e^{(s)}=w^{(s)}_{\min}+\Delta w^{(s)}\tilde w_e^{(s)}$, $\tilde w_e^{(s)}=\sigma(q_e^{(s)})=(1+e^{-q_e^{(s)}})^{-1}$.
* **Lyapunov functional (3.5):** $L(\phi,v,q,U)=K(v)+E(\phi,w,U)$, $K=\tfrac12\sum_i\langle v_i,M_iv_i\rangle$, $M_i={\rm blockdiag}(m_i^{(s)}I)$, $m_i^{\rm fast}=4^{z_i}\tau_0^2$, $m_i^{\rm slow}=4^{z_i}\tau_0^2e^{2\alpha_\tau z_i}$.
* **Energy terms used in my range:**
  * Higgs: $E_{\rm pot}=\sum_i\sum_s\big[\tfrac{\lambda_i^{(s)}}4(\|\phi_i^{(s)}\|^2-1)^2+\tfrac12\phi_i^{(s)T}A_i^{(s)}\phi_i^{(s)}\big]$.
  * Horizontal strain: $E_s^{\parallel}=\tfrac{c_s^2}2\sum_{\{i,j\}}\sum_s w_{ij}^{(s)}\|\phi_i^{(s)}-U_{ij}^{(s)}\phi_j^{(s)}\|_2^2$.
  * Wilson (comp only) (3.7): $E^{\rm comp}_{\rm YM}=\sum_p\sum_r\beta_{\rm comp}(z_p)\big(d_c-{\rm tr}(H_p^{(r)}(H_p^{{\rm base},(r)})^T)\big)$; $\beta^{\rm sig}=\beta^{\rm mem}=0$.
  * ℓ4 crystal on mem (3.8): $E^{\rm mem}_{\rm disc}(U^{\rm mem})=\tfrac{\mu_{\rm disc}}4\sum_e\sum_k\big(d_m-\sum_{a,b}(U^{{\rm mem},(k)}_{e,ab})^4\big)$; $\mu^{\rm sig}_{\rm disc}=\mu^{\rm comp}_{\rm disc}=0$.
  * Spectral log-det anchor on comp (3.9): $E^{\rm spec}_{\rm anchor}=-\tfrac12\sum_e\sum_r\mu_U^{\rm comp}(z_e)\ln\det\big(c_UI_{d_c}+{\rm sym}((U_e^{{\rm comp},(r)})^TU_e^{{\rm base},(r)})\big)$, $c_U>1$, $\mu_U^{\rm mem}=0$, default $c_U=1.1$ (Prop. 3.20).
  * Binary-KL gate on comp (3.10): $E^{\rm comp}_{\rm gate}=\sum_e\mu_{w(z_e)}D_{\rm KL}(\tilde w_e^{\rm comp}\|\tilde w_e^{\rm base})$, $D_{\rm KL}(p\|p_0)=p\ln\frac p{p_0}+(1-p)\ln\frac{1-p}{1-p_0}$.
* **Table 2 (locked):** sig: static prior $U^{\rm sig,base}$ ($\eta_U^{\rm sig}=0$), $\beta=0,\mu_{\rm disc}=0,\mu_U=0$ (slow prior), $A=\alpha^{\rm sig}(z)I$; mem: online discrete state (init $I_{d_m}$), $\beta=0$, $\mu_{\rm disc}>0$ ($\epsilon_{\rm mem}<\tfrac12$), $\mu_U=0$, $A=\alpha^{\rm mem}(z)I$; comp: dynamic continuous link, $\beta>0$, $\mu_{\rm disc}=0$, $\mu_U>0$ (log-det), $A^{\rm comp}_i\in{\rm Sym}(d_c)$.
* **Dynamics (3.11)–(3.13):** $\dot\phi_i=v_i$, $M_i\dot v_i=-\nabla_{\phi_i}E-\Gamma_iv_i+(G(U)v)_i+J_{i(t)}$; $\dot q_e=-\eta_q\nabla_{q_e}E$; $\dot U_e=-\eta_U{\rm grad}_{U_e}E=-\eta_UU_e\,{\rm skew}(U_e^T\nabla_{U_e}E)$; $(G(U)v)_i=\Omega_i^{\rm gyro}v_i+\sum_{j\in\mathcal N(i)}\kappa_{ij}U_{ij}v_j$ with $(\Omega_i^{\rm gyro})^T=-\Omega_i^{\rm gyro}$, $\kappa_{ji}=-\kappa_{ij}$. Theorem 3.4: $G(U)$ globally skew, gauge covariant, zero work $\sum_i\langle v_i,(G(U)v)_i\rangle\equiv0$.
* **Phases:** WRITE (surface drives $J^{\rm sig}(t)$ launch critically damped wavepackets in sig, firing local peak-refractory latches that execute $O(d_m^2)$ Rodrigues updates on $U^{\rm mem}$ followed by $E_{\rm disc}^{\rm mem}$ regeneration); RELAX ($J=0$, all coupled fields evolve autonomously); READ (boundary probes; three-channel residual test → {COMMIT/SAT, CONTINUE, ABSTAIN/UNKNOWN}).
* **$B^+_{d}$** $:=\{P\in SO(d):P_{ab}\in\{0,\pm1\}\}$ (signed permutations, det +1), contains $\rho(S_5)\subset B_6^+$ with $\rho(\sigma)={\rm diag}(P_\sigma,\det P_\sigma)$ (Thm 5.2).
* **Rodrigues plane rotation (3.28):** for orthonormal $\hat a,\hat b$, $K(\hat a,\hat b)=\hat a\hat b^T-\hat b\hat a^T$ ($K^3=-K$), $P(\hat a,\hat b)=\hat a\hat a^T+\hat b\hat b^T$, $R(\hat a,\hat b,\theta)=\exp(\theta K)=I+\sin\theta\,K+(\cos\theta-1)P$.
* **Basin facts (Thm 3.14, p. 15–16):** along a single coordinate-plane geodesic from $P\in B^+_{d_m}$, $V_{\rm disc}(\theta)=\frac{\mu_{\rm disc}}4\sin^2(2\theta)$, saddle at $\theta_{\rm basin}=\pi/4$ (45°, Frobenius geodesic radius $\pi/(2\sqrt2)$), gradient flow solves $\tan(2\theta(t))=e^{-\eta_U\mu_{\rm disc}t}\tan(2\theta_0)$. Part 4 of Thm 3.14 explicitly states that extending the lock to oblique multi-plane directions (condition (3.27)) "remains an open analytical problem", verified only numerically on SO(6). Thm 3.15 *assumes* principal-angle contraction is bounded below by the coordinate-plane rate.

---------------------------------------------------------------------------------------------------

## 1. §6 opening (p. 35): the four challenges

**Paper.** A multi-step field architecture cannot be a scalable learner if credit assignment needs backprop through thousands of unrolled steps ($O(T)$ memory) or if equilibration has $O(L^2)$ critical slowing. EP (Scellier & Bengio 2017) and its recent Euclidean extensions (holomorphic EP, Jacobian homeostasis, convergent energy transformers, centered full-ImageNet EP, non-reciprocal Hamiltonian EP) are cited. 4D-CTF adds four challenges:
1. curved Lie-group state and parameter manifolds $SO(d_h)^K$ **with local gauge-orbit zero modes** → handled by Prop 6.1, Thm 6.2;
2. **non-reciprocal skew-symmetric gyroscopic forcing** $G(U)v$ → Thm 6.3 (Part 1) and Thm 6.4;
3. a **paradox** between deep discrete attractors $E^{\rm mem}_{\rm disc}$ and smooth end-to-end trainability across dispersive wavepackets → §6.2 (Thms 6.5, 6.6, 6.8);
4. high-variance multi-well sampling and frustrated-gauge breakdown of static multigrid → §6.3–6.4 (other readers).

The section promises a "unified, loophole-free learning and RG theory" preserving every locked v1.0 invariant; all numbers are "controlled numerical theorem verification on synthetic testbeds".

**Assessment.** Note the two *different* credit-assignment mechanisms that §6.1–6.2 set up: (a) **R-GEP (equilibrium, O(1) memory)** for the slow comp templates learned through RELAX equilibria; (b) **end-to-end adjoint/BPTT with Revolve checkpointing (O(log T) memory)** for the WRITE-phase write-gate $\psi_\theta$ (the only learnable slow parameter on mem). The paper does not state this split in one place; it is implied by §6.2's structure (the WRITE phase is driven, non-equilibrium, so EP does not apply).

---------------------------------------------------------------------------------------------------

## 2. §6.1 Riemannian Generalized Equilibrium Propagation on SO(d) with Gyroscopic Forces (pp. 35–38)

### 2.1 State and parameter manifolds

**(6.1) RELAX state manifold** (continuous comp sector + matter field):
$$\mathcal M:=\mathbb R^{V_\Omega d}\times\mathbb R^{|\mathcal E|}\times\prod_{e\in\mathcal E}SO(d_c)^{K_c},\qquad x=(\phi,q,U).$$
**(6.2) Bi-invariant Frobenius product metric** at $x$:
$$\big\langle(\delta\phi_1,\delta q_1,U\Omega_1),(\delta\phi_2,\delta q_2,U\Omega_2)\big\rangle_x:=\sum_{i\in\mathcal V}\delta\phi_{1,i}^T\delta\phi_{2,i}+\sum_{e\in\mathcal E}\delta q_{1,e}\delta q_{2,e}+\sum_{e\in\mathcal E}\sum_{r=1}^{K_c}{\rm tr}(\Omega_{1,e,r}^T\Omega_{2,e,r}),\quad\Omega_{k,e,r}\in\mathfrak{so}(d_c).$$
**(6.3) Slow learnable templates (parameter manifold):**
$$\Theta:=\mathbb R^{|\mathcal T|}\times\prod_{\tau\in\mathcal T}SO(d_c)^{K_c}\times{\rm Sym}(d)^{|\mathcal Z|}\times\mathbb R^p,$$
$\mathcal T$ indexes translation-equivariant edge templates $(z,\delta)$ (depth, direction); $\mathcal Z$ indexes depth scales. Concretely the templates are $q^{\rm base}_{z,\delta}$ (KL-gate base logits), $U^{{\rm base},(r)}_{z,\delta}$ (anchor/background holonomy templates), $A_z$ (Higgs mass matrices), plus $p$ other real parameters (unspecified; *inferred* to include e.g. write-gate weights).

**Assessment.** $\mathcal M$ omits $U^{\rm mem}$, although the §3 operational schedule says $U^{\rm mem}$ also evolves autonomously during RELAX. Either mem is treated as frozen for R-GEP or the omission is an inconsistency (minor scope ambiguity). $d$ in $\mathbb R^{V_\Omega d}$ and ${\rm Sym}(d)$ is not tied to a specific sector.

### 2.2 Proposition 6.1 — Exact Riemannian Gradient and Weingarten-Corrected Hessian on SO(d) (p. 36; proof C.1, pp. 73–74)

**(a) Statement (paper).** Equip $SO(d)$ with $\langle U\Omega_1,U\Omega_2\rangle_U={\rm tr}(\Omega_1^T\Omega_2)$ on $T_USO(d)=U\mathfrak{so}(d)$. Let $f:\mathbb R^{d\times d}\to\mathbb R$ be $C^2$ on an open neighborhood of $SO(d)$, with ambient Euclidean gradient $B:=\nabla_Uf(U)$ and directional Hessian $D^2f(U)[U\Omega]$. Then
1. $${\rm grad}_Uf(U)=U\,{\rm skew}(U^TB)\quad\text{(no extraneous factor }\tfrac12);$$
2. $$\boxed{{\rm Hess}_Uf(U)[U\Omega]=U\,{\rm skew}\big(U^TD^2f(U)[U\Omega]-\Omega\,{\rm sym}(U^TB)\big)=U\,{\rm skew}\big(U^TD^2f(U)[U\Omega]\big)-\tfrac12U(\Omega S+S\Omega)}\tag{6.4}$$
with $S:={\rm sym}(U^TB)=\tfrac12(U^TB+B^TU)$, "the ambient normal Weingarten tensor"; ${\rm skew}(X)=\tfrac12(X-X^T)$, ${\rm sym}(X)=\tfrac12(X+X^T)$.

**(b) Meaning / role.** These are the formulas every SO(d) update in the paper uses: the connection dynamics $\dot U=-\eta_U{\rm grad}_UE$, the Hessians in the R-GEP susceptibility equation (Thm 6.2/6.3), the isotropic ℓ4 Hessian (Thm 6.8 Part 1), and the write-gate gradient (Thm 6.6). The Weingarten term $-\tfrac12U(\Omega S+S\Omega)$ is the curvature contributed by the embedding; it is the *only* source of restoring curvature for ambiently linear energies (e.g. $f(U)=-{\rm tr}(A^TU)$: $D^2f=0$, yet at the minimum $U=A$ one has $S=-I$ and ${\rm Hess}=\mathrm{Id}$). The paper stresses this "restoring curvature even for ambiently linear trace energies ($E_{\rm YM}^{\rm comp}$, Frobenius anchors)".

**(c) Proof walkthrough (C.1).**
* Because the Frobenius inner product restricted to $T_USO(d)$ equals ${\rm tr}(\Omega_1^T\Omega_2)$, $SO(d)\subset\mathbb R^{d\times d}$ is a Riemannian submanifold (Boumal 2023).
* Part 1: $Df(U)[U\Omega]={\rm tr}(B^TU\Omega)={\rm tr}((U^TB)^T\Omega)={\rm tr}(({\rm sym}+{\rm skew})(U^TB)^T\Omega)={\rm tr}({\rm skew}(U^TB)^T\Omega)=\langle U{\rm skew}(U^TB),U\Omega\rangle_U$ (sym ⟂ skew in Frobenius); Riesz uniqueness gives the gradient.
* Part 2: let $\gamma(t)=U\exp(t\Omega)$, $V(t):={\rm grad}f(\gamma(t))=\gamma(t)W(t)$, $W(t)={\rm skew}(\gamma(t)^TB(\gamma(t)))$. For an embedded Riemannian submanifold, the Levi-Civita derivative is the tangent projection $P_{T_USO(d)}(X)=U{\rm skew}(U^TX)$ of the ambient derivative: ${\rm Hess}f[U\Omega]=U{\rm skew}(\Omega W(0)+\dot W(0))$.
* With $U^TB=S+K$, $K={\rm skew}(U^TB)=W(0)$ and $\dot\gamma(0)^T=-\Omega U^T$: $\dot W(0)={\rm skew}(-\Omega S-\Omega K+U^TD^2f[U\Omega])$; adding ${\rm skew}(\Omega K)$ cancels $\Omega K$, leaving ${\rm skew}(U^TD^2f[U\Omega]-\Omega S)$.
* ${\rm skew}(\Omega S)=\tfrac12(\Omega S+S\Omega)$ since $(\Omega S)^T=-S\Omega$.

**(d) Rigor.** Complete and correct. **Standard result**: the Riemannian Hessian of the orthogonal group / Stiefel manifold as an embedded submanifold (Absil–Mahony–Trumpf 2013, "An extrinsic look at the Riemannian Hessian"; Boumal 2023, Riemannian submanifolds and the Weingarten map). The phrase "no extraneous factor ½" refers to the choice of the Frobenius (not the "canonical" ½-trace) metric. **[my check]** On SO(6) with a random quartic+linear+quadratic $f$, (6.4) matches the projected central finite difference of the gradient field to $6.3\times10^{-10}$ (h = 1e-5) and is self-adjoint to $3\times10^{-15}$.

**(e) Numerical evidence (paper).** "Controlled FP64 verification on SO(6) matches geodesic covariant finite differences to $1.666\times10^{-11}$ max entry error (Boumal, 2023)." Setup details (test function, step) not given.

### 2.3 Theorem 6.2 — Orbit–Stabilizer Nullspace and R-GEP Gauge-Compatibility Dichotomy (p. 36; proof C.2, pp. 74–75)

Lead-in: "Unlike Euclidean EP, local gauge invariance $\mathcal G:=\prod_{i\in\mathcal V}SO(d)$ creates an exact Hessian zero-mode manifold whenever gauge anchors vanish."

**(a) Statement (paper).** Let $\mathcal G=SO(d)^V$ act on a connected $V$-vertex lattice by $\phi_i\mapsto g_i\phi_i$, $U_{ij}\mapsto g_iU_{ij}g_j^T$. Let $x^*=(\phi^*,U^*)$ be a **flat** stationary point with uniform norm $\|\phi_i^*\|_2=r_0>0$ under the isotropic potential $E^{\rm iso}_{\rm pot}+E_s+E^{\rm comp}_{\rm YM}$, with zero gauge anchor ($\mu_U=0$), zero drive ($J=0$), isotropic mass matrix $A_i=\alpha I_d$. Nudged energy $F(x,\theta,\beta):=E(x,\theta)+\beta\mathcal L(x)$.
1. **Exact Anderson–Higgs nullity.** The isotropy subgroup of $x^*$ is $\cong SO(d-1)$ (global fiber rotations fixing the parallel-transported vector $e_0$), so
$$\dim\ker({\rm Hess}_xE(x^*))=\dim\mathcal G-\dim SO(d-1)=V\frac{d(d-1)}2-\frac{(d-1)(d-2)}2.\tag{6.5}$$
2. **Compatibility dichotomy.** If $\mu_U=0$ and $\mathcal L$ is not $\mathcal G$-invariant so that $P_{\ker({\rm Hess}_xE(x^*))}{\rm grad}_x\mathcal L(x^*)\neq0$, then the linear susceptibility equation ${\rm Hess}_xE(x^*)[\partial_\beta x^*]=-{\rm grad}_x\mathcal L(x^*)$ has no solution and infinitesimal nudging triggers an $O(1)$ runaway drift along the gauge orbit. Conversely R-GEP is well-posed under either:
   * **(R1 — Spectral log-det soft anchor lifting, default on comp).** Activating $E^{\rm spec}_{\rm anchor}(U^{\rm comp})=-\tfrac12\sum_{e,r}\mu_U^{\rm comp}(z_e)\ln\det\big(c_UI_{d_c}+{\rm sym}((U_e^{{\rm comp},(r)})^TU_e^{{\rm base},(r)})\big)$ ($c_U>1$, $\mu_U^{\rm comp}>0$) lifts every interior gauge zero mode with **dimension-independent gauge-valley curvature** $\lambda_{\rm gauge}=\frac{\mu_U^{\rm comp}}{2(c_U+1)}$ and **dimension-independent single-plane peak restoring torque** (at 155.38° for $c_U=1.1$, all $d_c\ge2$). Pinning the remaining $(d-1)$ global rotations via the sensory surface frame $(J_0,A_0)$ on $z=0$ renders ${\rm Hess}_xE(x^*)\succ0$, strictly invertible for arbitrary $C^2$ losses $\mathcal L$.
   * **(R2 — Quotient-manifold R-GEP).** When $\mu_U=0$, R-GEP remains exact on the quotient $\mathcal M/\mathcal G$ iff $\mathcal L$ is strictly $\mathcal G$-invariant (enforcing ${\rm grad}_x\mathcal L(x^*)\perp\ker({\rm Hess}_xE(x^*))$).

**(b) Meaning / role.** EP needs a *unique, smoothly β-dependent* nudged equilibrium; that requires the energy Hessian to be invertible (or the loss gradient to avoid its kernel). Gauge symmetry makes the Hessian singular on the entire gauge orbit: for $V$ vertices of $SO(d)$, the kernel is huge ($\approx V\binom d2$). If the loss is not gauge invariant (e.g. reads $\phi$ in a fixed frame at the boundary), the nudged equilibrium slides an $O(1)$ distance along the orbit (Morse–Bott: it moves to the minimizer of $\mathcal L$ restricted to the orbit), destroying the EP gradient. The fix is either an explicit symmetry-breaking anchor (R1, used by default on comp; this is why Table 2 has $\mu_U^{\rm comp}>0$) plus surface pinning of the global rotations, or working on the quotient with a gauge-invariant loss (R2). "Anderson–Higgs": the $(d-1)$ Goldstone directions (global rotations of $\phi$ on $S^{d-1}$) are themselves gauge directions (uniform $g$ leaves $U=I$ invariant), i.e. "eaten" by the gauge orbit.

**(c) Proof walkthrough (C.2).**
*Part 1.* Flatness ⇒ a gauge $g^{(0)}$ trivializes all $U^*_{ij}=I_d$ and aligns $\phi_i^*=r_0e_0$; gauge action preserves the metric (6.2) and $E$, so compute in this frame.
* Stabilizer: $g_iIg_j^T=I$ on every edge ⇒ (connectedness) $g_1=\dots=g_V=:g$; $g(r_0e_0)=r_0e_0$ ⇒ $g\in SO(d-1)$. Orbit–Stabilizer for compact Lie group actions ⇒ $\dim\mathcal O_{x^*}=\dim\mathcal G-\dim{\rm Stab}$.
* $E$ constant on the orbit and $x^*$ critical ⇒ $T_{x^*}\mathcal O\subset\ker{\rm Hess}$.
* Converse: at the flat Higgs vacuum ($\lambda r_0^2>0$, $c^2w_{ij}>0$, $\beta_{\rm comp}>0$) the second variation is a sum of non-negative terms
$$\delta^2E=\sum_i2\lambda r_0^2\langle\delta\phi_i,e_0\rangle^2+\sum_{\{i,j\}}c^2w_{ij}\|\delta\phi_i-\delta\phi_j-r_0\Omega_{ij}e_0\|_2^2+\sum_p\beta_{\rm comp}(z_p)\Big\|\sum_{e\in\partial p}\Omega_e\Big\|_F^2 .$$
  $\delta^2E=0$ forces (a) no radial fluctuation; (b) $\sum_{e\in\partial p}\Omega_e=0$ around every plaquette, hence "(on a simply connected lattice, or locally exact 1-cochain) $\Omega_{ij}=\xi_i-\xi_j$, $\xi_i\in\mathfrak{so}(d)$"; (c) $\delta\phi_i-r_0\xi_ie_0=:v_\perp\in e_0^\perp$ constant. Choose $\xi$ with $r_0\xi e_0=v_\perp$, shift $\xi_i\leftarrow\xi_i+\xi$: then $\delta\phi_i=r_0\xi_ie_0$, $\Omega_{ij}=\xi_i-\xi_j$ — an infinitesimal gauge generator. The $(d-1)$ global Goldstone modes $v_\perp$ are absorbed into $\xi\in\mathfrak{so}(d)\ominus\mathfrak{so}(d-1)$. So $\ker=T_{x^*}\mathcal O$, giving (6.5).

*Part 2.* Differentiating ${\rm grad}_x(E+\beta\mathcal L)(x^*(\beta))=0$ at $\beta=0$ gives the susceptibility equation; ${\rm Hess}$ self-adjoint ⇒ (Fredholm alternative) solvable iff ${\rm grad}\mathcal L\perp\ker$. Otherwise no finite tangent response; "infinitesimal nudging induces an O(1) drift along $\mathcal O_{x^*}$".
* R1 computation: along $U_e(\Omega)=U_e^{\rm base}\exp(\Omega)$, $M_e=U_e(\Omega)^TU_e^{\rm base}=\exp(-\Omega)=I-\Omega+\tfrac12\Omega^2-\tfrac16\Omega^3+O(\|\Omega\|^4)$, ${\rm sym}(M_e)=I+\tfrac12\Omega^2+O(\|\Omega\|^4)$, $W_e=(c_U+1)I+\tfrac12\Omega^2+O(\|\Omega\|^4)$. With $\ln\det((c_U+1)I+\Delta)=d_c\ln(c_U+1)+\frac{{\rm tr}\Delta}{c_U+1}+O(\|\Delta\|^2)$ and ${\rm tr}(\Omega^2)=-\|\Omega\|_F^2$:
$$-\frac{\mu_U}2\ln\det W_e=-\frac{\mu_Ud_c}2\ln(c_U+1)+\frac{\mu_U}{4(c_U+1)}\|\Omega\|_F^2+O(\|\Omega\|_F^4)\ \Rightarrow\ {\rm Hess}_UE^{\rm spec}_{\rm anchor}(U^{\rm base})=\frac{\mu_U}{2(c_U+1)}{\rm Id}_{\mathfrak{so}(d_c)} .$$
* Single-plane Givens rotation by $\theta$: $\det W_e(\theta)=(c_U+1)^{d_c-2}(c_U+\cos\theta)^2$ ⇒ $E(\theta)={\rm const}-\mu_U\ln(c_U+\cos\theta)$, torque $\tau(\theta)=\frac{\mu_U\sin\theta}{c_U+\cos\theta}$, maximal at $\cos\theta^*=-1/c_U$; $\theta^*=\arccos(-1/1.1)=155.38°$.
* Orbit generator $\Omega_{ij}=\xi_i-\xi_j$ picks up $\sum_e\frac{\mu_U}{4(c_U+1)}\|\xi_i-\xi_j\|_F^2>0$ unless all $\xi_i$ equal: lifts $(V-1)\binom d2$ internal modes, leaving the $(d-1)$ global rotations of $\phi^*$, "strictly lifted by any generic surface boundary drive/anisotropy $(J_0,A_0)$ on $z=0$".
* R2: $\mathcal L(g\cdot x)=\mathcal L(x)$ ⇒ $\langle{\rm grad}\mathcal L(x^*),\xi\cdot x^*\rangle=0$ for all orbit tangents ($=\ker$). On the Riemannian quotient (submersion metric on horizontal $T\mathcal O^\perp$), ${\rm Hess}_{[x^*]}E\succ0$.

**(d) Rigor.** Part 1: a complete and correct argument **given hypotheses that the statement omits**: (i) $\beta_{\rm comp}>0$ on *every* plaquette and the connection/Wilson structure is a single sector (on sig/mem, $\beta=0$, each edge would add $\binom{d-1}2$ extra kernel dimensions — the $\mathfrak{so}(d-1)$ part of $\Omega_{ij}$ is unconstrained); (ii) the 2-complex must have trivial first cohomology (the proof itself says "on a simply connected lattice"): if $\pi_1\neq1$, flat holonomy moduli (the character variety ${\rm Hom}(\pi_1,SO(d))/SO(d)$ — which §3.3 explicitly uses for "continuous memory") add kernel directions beyond the gauge orbit. Standard results invoked: orbit–stabilizer theorem for Lie group actions; Fredholm alternative; the counting is the lattice Higgs mechanism $SO(d)\to SO(d-1)$.
Part 2: Fredholm part complete (standard); "O(1) runaway drift" is a heuristic (correct in spirit by Morse–Bott perturbation theory, not proven). R1 per-edge calculus complete and correct (also in Prop 3.20). The claim that surface pinning makes ${\rm Hess}\succ0 "for arbitrary C² losses" is an assertion (pinning changes the stationary point; also invertibility of ${\rm Hess}_xE$ does not depend on $\mathcal L$). R2 is near-tautological; the quotient is singular at $x^*$ because the stabilizer $SO(d-1)$ is nontrivial (orbifold/slice description needed) — harmless if one works on the normal slice.
**Important caveat [my analysis + check]:** "dimension-independent gauge-valley curvature" is the *per-edge* anchor Hessian. The lifted *global* eigenvalues along long-wavelength gauge-compensated twists (which move $e_0$ and therefore carry a $\phi$-component $r_0\xi_ie_0$ in the metric) have Rayleigh quotient $\lesssim\lambda_{\rm gauge}\,\lambda_2(\text{graph})/r_0^2$. On a 1D chain ($d=3$, $\mu_U=2.4$, $c_U=1.1$, one anisotropically pinned vertex) I find per-edge eigenvalues exactly $0.571429=\lambda_{\rm gauge}$ but global $\lambda_{\min}({\rm Hess})=0.133,0.052,0.018,0.0054,0.0015,0.0004$ for $V=2,4,8,16,32,64$ (≈ $V^{-1.8}$). So $\lambda_{\min}$ in Thm 6.3 (and the admissible range $|\beta|<\lambda_{\min}/L_2$) is not size-independent in general; the paper never bounds the global gap (on the pyramid with all base vertices pinned the decay may be much milder, but this is not analyzed).

**(e) Numerical evidence (paper).** "Controlled FP64 verification on a $V=3$, SO(3) triangle confirms exact nullity $3\binom32-\binom22=8$, compatible projection $2.931\times10^{-12}$ vs. incompatible $4.875\times10^{-1}$, lifting $8\to2\to0$, and exact dimension-independent 155.38° peak torque and $\lambda_{\rm gauge}=0.57142857$ (at $\mu_U=2.4$, $c_U=1.1$) across $d_c\in\{2,4,6,8,16\}$." Checks: $2.4/(2\cdot2.1)=0.5714286$ ✓; $\arccos(-1/1.1)=155.380°$ ✓; $9-1=8$ ✓; $8\to2$ = internal $(V-1)\binom32=6$ lifted, $(d-1)=2$ global remain ✓. "Compatible/incompatible projection" presumably = $\|P_{\ker}{\rm grad}\mathcal L\|$ for invariant vs non-invariant losses (not defined explicitly).

### 2.4 Theorem 6.3 — Centered R-GEP on SO(d) with Gyroscopic Invariance (p. 37; proof C.3, p. 75)

**(a) Statement (paper).** Let $F(x,\theta,\beta):=E(x,\theta)+\beta\mathcal L(x)$ be $C^3$ on $\mathcal M\times\Theta\times(-\beta_0,\beta_0)$; let $(x^*(\theta,0),v^*=0)$ be a strict local minimum of $E(\cdot,\theta)$ with ${\rm Hess}_xE(x^*,\theta)\succeq\lambda_{\min}I\succ0$ (via R1 of Thm 6.2, or on $\mathcal M/\mathcal G$ via R2) and $\|{\rm Hess}_x\mathcal L\|\le L_2$. Then for all $|\beta|<\lambda_{\min}/L_2$:
1. **Gyroscopic equilibrium invariance.** Since $G(U)v$ is linear in $v$ and vanishes at $v^*=0$, the stationary equilibria $(x^*(\theta,\beta),0)$ of the coupled non-reciprocal dynamics
$$M\dot v=-\nabla_\phi F-\Gamma v+G(U)v,\qquad\dot q=-\eta_q\nabla_qF,\qquad\dot U=-\eta_U{\rm grad}_UF$$
coincide with the variational critical points ${\rm grad}_xF(x^*(\theta,\beta),\theta,\beta)=0$.
2. **Fixed tangent-space identity (zero parallel transport).** $\theta$ is fixed across $\pm\beta$ phases, so ${\rm grad}_\theta E(x^*_{\pm\beta},\theta)\in T_\theta\Theta$ (same space) and
$${\rm grad}_\theta\big(\mathcal L(x^*(\theta,0))\big)=\Big(\frac{\partial}{\partial\beta}\Big)\Big|_{\beta=0}{\rm grad}_\theta E(x^*(\theta,\beta),\theta)\in T_\theta\Theta.\tag{6.6}$$
3. **Second-order centered estimator ($O(1)$ memory, $O(\beta^2)$ bias).**
$$\hat g_{\rm R\text{-}GEP}(\theta;\beta):=\frac{{\rm grad}_\theta E(x^*_{+\beta},\theta)-{\rm grad}_\theta E(x^*_{-\beta},\theta)}{2\beta}={\rm grad}_\theta\mathcal L(x_0^*)+O(\beta^2).\tag{6.7}$$
4. **Strictly local contrastive update rules on Θ.** With $\tilde w_e=\sigma(q_e)$, $M_{e(\pm\beta)}:=(U_e^{{\rm comp},(r)}(\pm\beta))^TU^{{\rm base},(r)}_{z,\delta}$, $W_{e(\pm\beta)}:=c_UI_{d_c}+{\rm sym}(M_{e(\pm\beta)})\succ0$:
$$\hat g_{q^{\rm base}_{z,\delta}}=-\frac{\mu_{w(z)}}{2\beta}\sum_{e\in\mathcal E_{z,\delta}}\big(\tilde w_{e(+\beta)}-\tilde w_{e(-\beta)}\big),\tag{6.8}$$
$$\hat g_{U^{{\rm base},(r)}_{z,\delta}}=\frac{U^{{\rm base},(r)}_{z,\delta}}{2\beta}\sum_{e\in\mathcal E_{z,\delta}}\big(\Psi_e^{(r)}(+\beta)-\Psi_e^{(r)}(-\beta)\big)\in T_{U^{{\rm base},(r)}_{z,\delta}}SO(d_c),\tag{6.9}$$
$$\Psi_e^{(r)}(\pm\beta):=\frac{\mu_U^{\rm comp}(z)}2\,{\rm skew}\big(W_{e(\pm\beta)}^{-1}M_{e(\pm\beta)}\big)\quad(\text{augmented by the local plaquette staple trace contrast whenever }H_p^{\rm base}\text{ depends on }U^{\rm base}),$$
$$\hat g_{A_z}=\frac1{4\beta}\sum_{i\in\mathcal V_z}\big(\phi_{i(+\beta)}\phi_{i(+\beta)}^T-\phi_{i(-\beta)}\phi_{i(-\beta)}^T\big).$$

**(b) Meaning / role.** This is the core learning rule: run the physical dynamics twice with the loss added as a weak force $\pm\beta\mathcal L$, read off local energy-gradient contrasts at the two equilibria, divide by $2\beta$. Because $\theta$ (the templates) does not move between phases, the two Riemannian gradients live in the same tangent space $T_\theta\Theta$ and can be subtracted without parallel transport — the curved manifold costs nothing extra. The gyroscopic force (velocity-dependent, zero-work) changes transients only, never the equilibria, so non-reciprocity of this type does not break EP. Memory: only the two final states are stored, independent of settling time $T$ (versus $O(T)$ for BPTT).

**(c) Proof walkthrough (C.3).**
* Part 1: at a stationary point $\dot\phi=v^*=0$ kills $-\Gamma v^*$ and $G(U^*)v^*$, leaving $\nabla_\phi F=0$, $\nabla_qF=0$, ${\rm grad}_UF=0$.
* Parts 2–3: Weyl ⇒ ${\rm Hess}_xF\succeq(\lambda_{\min}-|\beta|L_2)I\succ0$ for $|\beta|<\lambda_{\min}/L_2$; Riemannian IFT on $\mathcal M\times\Theta\times(-\beta_0,\beta_0)$ (Boumal 2023) ⇒ unique $C^2$ branch $(\theta,\beta)\mapsto x^*(\theta,\beta)$ near $(\theta,0)$. Reduced free energy $\Phi(\theta,\beta):=F(x^*(\theta,\beta),\theta,\beta)$. Envelope theorem: $d_\theta\Phi[\xi_\theta]=\langle{\rm grad}_\theta E(x^*,\theta),\xi_\theta\rangle_\Theta$ and $\partial_\beta\Phi=\mathcal L(x^*(\theta,\beta))$. $\beta$ is a scalar coordinate on a trivial product, so ${\rm grad}_\theta\Phi(\theta,\beta)$ moves in the fixed space $T_\theta\Theta$; differentiate $\langle{\rm grad}_\theta\Phi,\xi_\theta\rangle=d_\theta\Phi[\xi_\theta]$ in $\beta$ and use Schwarz symmetry of mixed partials of the $C^3$ scalar $\Phi$ ⇒ (6.6). Taylor: ${\rm grad}_\theta E(x^*_{\pm\beta})={\rm grad}_\theta E(x^*_0)\pm\beta{\rm grad}_\theta\mathcal L(x^*_0)+\frac{\beta^2}2\partial^2_\beta(\cdot)|_0\pm\frac{\beta^3}6\partial^3_\beta(\cdot)|_0+O(\beta^4)$; the symmetric difference cancels even orders ⇒ (6.7).
* Part 4: KL derivative $\partial_{q^{\rm base}}D_{\rm KL}(\tilde w\|\tilde w^{\rm base})=(-\tilde w/\tilde w^{\rm base}+(1-\tilde w)/(1-\tilde w^{\rm base}))\tilde w^{\rm base}(1-\tilde w^{\rm base})=\tilde w^{\rm base}-\tilde w$; $\tilde w^{\rm base}$ cancels in the difference ⇒ (6.8). For $U^{\rm base}$: $f_e=-\frac{\mu_U}2\ln\det W_e$, along $U^{\rm base}\exp(t\Omega)$: $\dot M_e=M_e\Omega$, $\dot W_e={\rm sym}(M_e\Omega)=\tfrac12(M_e\Omega-\Omega M_e^T)$; Jacobi $\frac d{dt}\ln\det W_e={\rm tr}(W_e^{-1}\dot W_e)$; ${\rm tr}(M_e^TW_e^{-1}\Omega)=-{\rm tr}(W_e^{-1}M_e\Omega)$ ⇒ $\frac d{dt}f_e=-\frac{\mu_U}2{\rm tr}(W_e^{-1}M_e\Omega)=\frac{\mu_U}2{\rm tr}({\rm skew}(W_e^{-1}M_e)^T\Omega)=\langle U^{\rm base}\Psi_e,U^{\rm base}\Omega\rangle$ ⇒ (6.9). $A_z$: $\nabla_{A_z}\tfrac12\sum\phi^TA_z\phi=\tfrac12\sum\phi\phi^T$.

**(d) Rigor.** Parts 1–3 are a correct transcription of the **EP fundamental theorem (Scellier & Bengio 2017)** and of the **symmetric/centered EP estimator with $O(\beta^2)$ bias (Laborieux et al. 2021, "Scaling EP to deep ConvNets by drastically reducing its gradient estimator bias" — not cited)** to a manifold; the Riemannian aspect is genuinely trivial because $\beta$ is scalar and $\theta$ is held fixed. Gaps: (i) **smoothness**: with $F\in C^3$ only, $\beta\mapsto{\rm grad}_\theta E(x^*(\theta,\beta),\theta)$ is $C^2$, which yields $o(\beta)$, not $O(\beta^2)$; the proof itself notes "$C^3$ whenever $F$ is $C^4$" and expands to $O(\beta^4)$ — so the $O(\beta^2)$ claim needs $F\in C^4$; (ii) **IFT radius**: Weyl gives positive-definiteness *at* $x^*(\theta,0)$ only; the IFT is local, so the stated range "for all $|\beta|<\lambda_{\min}/L_2$" is not established (one needs uniform Hessian bounds along the branch plus continuation); (iii) the "staple trace contrast" augmentation of (6.9) is not written out; (iv) $\lambda_{\min}$ may shrink with lattice size (see Thm 6.2 caveat). The local rules (6.8)–(6.9) and $\hat g_{A_z}$ are correctly derived (I re-derived each step). "Strictly local": each edge's contribution is local, but template sharing over $\mathcal E_{z,\delta}$ requires a layer-wide sum.

**(e) Numerical evidence (paper).** FP64: exact $O(\beta^2)$ convergence on a **4-node non-reciprocal SO(4) plaquette ring**: error $3.778\times10^{-6}$ ($q^{\rm base}$) and $5.048\times10^{-6}$ ($U^{\rm base}$) at $\beta=10^{-3}$; "pure 2nd-order gyroscopic ODE without Newton polish" gives $3.778\times10^{-4}$ / $5.016\times10^{-4}$ at $\beta=10^{-2}$ (ratio ≈100 per decade of β ✓ consistent with $O(\beta^2)$); end-to-end **SO(6) centered R-GEP under $E^{\rm spec}_{\rm anchor}$: $2.29\times10^{-8}$ relative error** against outer finite differences (β not stated). Ledger (§7.1) repeats "SO(6) Centered R-GEP $2.29\times10^{-8}$", FP64.

### 2.5 Theorem 6.4 — Absolute Hopf Suppression and Bimodal Gyroscopic Convergence Law (pp. 37–38; proof C.4, p. 76)

**(a) Statement (paper).** Let $x^*$ be a strict local minimum with ${\rm Hess}_xF(x^*)\succ0$, mass $M\succ0$, damping $\Gamma\succ0$, arbitrary skew $G=-G^T$.
1. **Zero Hopf bifurcations.** Every eigenvalue $\mu=\alpha+i\omega$ of the matter linearization $M\delta\ddot\phi+(\Gamma-G)\delta\dot\phi+H_\phi\delta\phi=0$ has ${\rm Re}\,\mu<0$ for all $\|G\|\in[0,\infty)$. On the full coupled manifold $(\phi,v,q,U)$, $\delta L=\tfrac12\delta v^TM\delta v+\tfrac12\langle\delta x,{\rm Hess}_xF[\delta x]\rangle$ is a strict Lyapunov function ⇒ unconditional local asymptotic stability (LaSalle).
2. **High-$|g|$ cyclotron guiding-center slowing.** For any mode with Rayleigh scalars $m=u^*Mu>0$ (typeset "$u^*M$", typo), $d=u^*\Gamma u>0$, $k=u^*H_\phi u>0$, $g=-iu^*Gu\in\mathbb R$:
$${\rm Re}(\mu_-)=-\frac{kd}{g^2+d^2}+O(g^{-4})=-\Theta(g^{-2})\quad(|g|\to\infty).\tag{6.10}$$
3. **Bimodal mass-normalized damping operating window.** $\tilde\gamma(z):=\gamma_z/m(z)$ (Volume-Matched $4^z$ prefactors of Thm 6.13 cancel). On homogeneously damped fast RG heads ($\tilde\gamma\equiv\tilde\gamma_0$) any $G\neq0$ contracts the spectral gap, so $O(1)$ settling mandates the local gyroscopic Péclet bound
$${\rm Pe}_{\rm gyro}:=\frac{\|\Omega_i^{\rm gyro}\|_2+\sum_{j\in\mathcal N(i)}|\kappa_{ij}|}{\gamma_i}\lesssim1.\tag{6.11}$$
   Conversely, on stratified pyramids ($\tilde\gamma(z_0)\gg\tilde\gamma(z_1)$) with near-resonant adjacent scales, moderate vertical chirality $\frac{\kappa_\perp}{\sqrt{m_0m_1}}\sim\sqrt{\tilde\gamma_0\tilde\gamma_1}$ strictly accelerates relaxation by siphoning kinetic energy from lightly damped deep modes into heavily damped shallow sinks, before turning over to $O(\kappa_\perp^{-2})$ slowing.

**(b) Meaning / role.** Thm 6.3 assumes the dynamics actually settles to $x^*_{\pm\beta}$. Thm 6.4 shows gyroscopic (Lorentz-type, zero-work) forces can never destabilize a damped minimum (no oscillatory instability), but can slow settling (cyclotron/guiding-center slowing ∝ $g^{-2}$); hence the design rule ${\rm Pe}_{\rm gyro}\lesssim1$ on fast comp heads and the exception that stratified damping can use chirality to accelerate. It quantifies the settling-time cost of the chiral sig/comp couplings used elsewhere.

**(c) Proof walkthrough (C.4).**
* Quadratic eigenvalue problem $(\mu^2M+\mu(\Gamma-G)+H_\phi)u=0$; multiply by $u^*$: $m(\alpha+i\omega)^2+(d-ig)(\alpha+i\omega)+k=0$ ($u^*Gu$ purely imaginary since $G^*=G^T=-G$). Real/imag parts:
$$m\omega^2-g\omega=m\alpha^2+d\alpha+k\tag{C.1}$$
$$(2m\alpha+d)\omega=g\alpha.\tag{C.2}$$
  $\alpha=0$ ⇒ $\omega=0$ ⇒ $0=k>0$, contradiction. $\alpha>0$ ⇒ $\omega=g\alpha/(2m\alpha+d)$ ⇒ LHS of (C.1) $=-g^2\alpha(m\alpha+d)/(2m\alpha+d)^2\le0<$ RHS, contradiction. Hence $\alpha<0$.
* Full coupled linearization: $\frac d{dt}\delta L=-\delta v^T\Gamma\delta v-\eta_q\|\delta(\nabla_qF)\|^2-\eta_U\|\delta({\rm grad}_UF)\|_F^2\le0$ (using $\delta v^TG\delta v=0$). On the invariant set: $\delta v\equiv0$ ⇒ $\delta(\nabla_\phi F)\equiv0$; with $\delta(\nabla_qF)=\delta({\rm grad}_UF)=0$ ⇒ ${\rm Hess}F[\delta x]=0$ ⇒ $\delta x=0$. LaSalle ⇒ asymptotic stability.
* Slow root: for $|g|\gg\sqrt{mk},d$: $\mu_+=\frac{ig-d}m+O(g^{-1})$, $\mu_-=\frac k{m\mu_+}=\frac{-kd-ikg}{g^2+d^2}+O(g^{-3})$ ⇒ (6.10).
* Window: with $\Gamma=\tilde\gamma_0M$, in $M$-orthonormal coordinates on a 2D invariant block of $\tilde G$ with stiffness $k$, $|{\rm Re}\,\mu_-|$ decreases monotonically from $\tilde\gamma_0/2$ toward $k\tilde\gamma_0/g^2$ ⇒ need ${\rm Pe}\lesssim1$. Two-scale stratified system ($\tilde\gamma_0\gg\tilde\gamma_1$, equal frequencies) with $\tilde\kappa:=\kappa_\perp/\sqrt{m_0m_1}$: "${\rm Re}(\mu_{\rm slow})\approx-\frac{\tilde\gamma_1}2-\frac{\tilde\kappa^2\tilde\gamma_0}{2(\tilde\gamma_0^2+\tilde\kappa^2)}$" for moderate $\tilde\kappa\sim\sqrt{\tilde\gamma_0\tilde\gamma_1}$, until $\tilde\kappa\gg\tilde\gamma_0$ restores cyclotron slowing.

**(d) Rigor.** Part 1 is complete and correct; it is the classical **Kelvin–Tait–Chetaev theorem** (gyroscopic forces cannot destabilize a potential minimum under complete dissipation), proved by the standard QEP Rayleigh-quotient argument; "strict Lyapunov function" is loose wording (it is a weak Lyapunov function + LaSalle). Part 2 is a correct formal asymptotic expansion (I checked that the next real correction is $O(g^{-4})$). Part 3 is **heuristic**: the monotonicity claim holds in the commuting 2D-block model (I verified analytically: $a^2(g^2)$ is increasing since $(u-X+2\gamma^2)^2-[(u-X)^2+4\gamma^2u]=16\gamma^2k>0$), but "from $\tilde\gamma_0/2$" needs the underdamped case; (6.11) is a design rule, not a derived bound (note §3 Remark 3.18 defines ${\rm Pe}_{\rm gyro}$ differently, as $\|G\|_{\rm op}/\|\Gamma\|_{\rm op}$; (6.11) is a Gershgorin-type local sufficient version). The stratified hybrid-damping formula is **asserted without derivation** and **[my check]** in a two-oscillator model ($M=I$, $H=\omega^2I$, $\Gamma={\rm diag}(2.0,0.2)$, gyroscopic coupling $\kappa$) the exact slow rate at $\tilde\kappa=\sqrt{\tilde\gamma_0\tilde\gamma_1}$ is 0.230 vs formula 0.191, the maximal acceleration is $5.5\times$ at $\kappa=(\tilde\gamma_0-\tilde\gamma_1)/2$, capped by the trace identity $\sum{\rm Re}\,\mu=-{\rm tr}(M^{-1}\Gamma)$ ⇒ slowest rate $\le(\tilde\gamma_0+\tilde\gamma_1)/4$; the formula's $\tilde\kappa\to\infty$ limit $(\tilde\gamma_0+\tilde\gamma_1)/2$ violates that cap, so it is at best a small-$\tilde\kappa$ approximation ($\approx-\tilde\gamma_1/2-\tilde\kappa^2/(2\tilde\gamma_0)$, which does agree). The paper's own 3.54× (lattice) is below the 5.5× two-mode cap — not inconsistent. Thm 6.4 largely restates Thm 3.17 (§3.5) in the R-GEP context.

**(e) Numerical evidence (paper).** $n=12$ random SPD $M,\Gamma,H$ and skew $G_0$ ($G=gG_0$): $\max{\rm Re}\,\mu<0$ across $g\in[0,50]$, with $g^2|\max{\rm Re}\,\mu|$ locking to 0.0797 (4 s.f.); "up to 3.54× acceleration under $4^z$-scaled stratified $\tilde\gamma=[2.0,0.2]$". (§3 Remark 3.18: homogeneous $\tilde\gamma=(1.2,1.2)$ slows 0.6000→0.0339 at $\kappa_0=8$; stratified $(2.0,0.0125)$ +31.9%; §7.2 item 6 quotes "+31.9% to 3.54×".)

### 2.6 Implementation-grade R-GEP procedure (synthesized from Thms 6.2–6.4; items marked *inferred* are not in the paper)

Prerequisites (paper): comp anchor active ($\mu_U^{\rm comp}>0$, $c_U>1$, default 1.1) and surface frame $(J_0,A_0)$ on $z=0$ pinning global rotations (R1), *or* a strictly gauge-invariant loss (R2); $|\beta|<\lambda_{\min}/L_2$; ${\rm Pe}_{\rm gyro}\lesssim1$ on fast heads.

1. **Free phase** (*inferred* warm start; (6.7) itself uses only $x^*_{\pm\beta}$): integrate (3.11)–(3.12) with $J$ the input/surface frame, $\beta=0$, until $v\to0$: $x^*_0$.
2. **Nudged $+\beta$ phase:** from $x^*_0$ integrate $M\dot v=-\nabla_\phi(E+\beta\mathcal L)-\Gamma v+G(U)v$, $\dot\phi=v$, $\dot q=-\eta_q\nabla_q(E+\beta\mathcal L)$, $\dot U_e=-\eta_UU_e{\rm skew}(U_e^T\nabla_{U_e}(E+\beta\mathcal L))$ to equilibrium $x^*_{+\beta}$. (The verification mentions an optional "Newton polish" of the equilibrium; integrator choice for this phase is not specified — the Cayley/Strang splitting of Thm 6.8 Part 4 is a natural *inferred* choice; $U$ must stay on $SO(d_c)$ via a retraction, *inferred*.)
3. **Nudged $-\beta$ phase:** same with $-\beta$ → $x^*_{-\beta}$.
4. **Local contrasts:** for each template $(z,\delta)$ and head $r$: $\hat g_{q^{\rm base}}$ by (6.8); $M_e(\pm\beta)=U_e(\pm\beta)^TU^{\rm base}$, $W_e(\pm\beta)=c_UI+{\rm sym}(M_e(\pm\beta))$, $\Psi_e(\pm\beta)=\frac{\mu_U}2{\rm skew}(W_e^{-1}M_e)$, $\hat g_{U^{\rm base}}$ by (6.9) (+ staple contrast if $H^{\rm base}_p$ depends on $U^{\rm base}$, unspecified); $\hat g_{A_z}=\frac1{4\beta}\sum_{i\in\mathcal V_z}(\phi\phi^T|_{+\beta}-\phi\phi^T|_{-\beta})$.
5. **Update** (*inferred*): $q^{\rm base}\leftarrow q^{\rm base}-\eta\hat g_q$; $A_z\leftarrow A_z-\eta\hat g_{A_z}$ (stays symmetric); $U^{\rm base}\leftarrow U^{\rm base}\exp\!\big(-\tfrac{\eta}{2\beta}\sum_e(\Psi_e(+\beta)-\Psi_e(-\beta))\big)$ (any retraction).
6. **Memory:** only $x^*_{\pm\beta}$ (or the per-edge contrasts) — $O(1)$ in settling time.

---------------------------------------------------------------------------------------------------

## 3. §6.2 Resolving the Discrete-Attractor Paradox and End-to-End WRITE Trainability (pp. 38–41)

### 3.1 Opening (p. 38)

**Paper.** On mem, $E^{\rm mem}_{\rm disc}(U)=\frac{\mu_{\rm disc}}4(d_m-\sum_{a,b}U_{ab}^4)$ has an exact isotropic Riemannian Hessian ${\rm Hess}_UE^{\rm mem}_{\rm disc}(P)=\mu_{\rm disc}{\rm Id}_{T_PSO(d_m)}$ at every $P\in B^+_{d_m}$ and a benign strict-saddle landscape (Zhai et al. 2020; Boumal 2024; Jin 2026). Indispensable for infinite-horizon non-accumulation, it triggers **four trainability failures** if handled naively:
* (i) $O(1/\mu_{\rm disc})$ **EP gradient extinction** (−99.1% gradient drop at $\mu_{\rm disc}=200$) and wrong-well lock-in;
* (ii) **underdamped open-end reflection echoes** on finite dispersive sig waveguides → wrong-sign timing gradients;
* (iii) **heavy-damping dead-threshold barren plateaus** ($2.23\times10^{-10}$ gradient), isomorphic to dead-neuron failure in EventProp (Wunderlich & Pehle 2021), motivating smoothed surrogates (Zenke & Ganguli 2018);
* (iv) **exponential non-Abelian gradient cancellation** across multi-step group products.

Structural fix first: the three-sector bundle removes barrier lock-in on all slow reasoning weights by decoupling ($\mu^{\rm comp}_{\rm disc}=0$ on comp; $\beta^{\rm mem}=\mu^{\rm mem}_U=0$ on mem, where the only learnable slow parameters are the local sig→mem Rodrigues write-gate $\psi_\theta$). The remaining WRITE obstructions are resolved by Thms 6.5, 6.6, 6.8.

**Assessment / [my check].** The isotropic Hessian claim is correct: at $P\in B^+$, $B=-\mu P^{\circ3}=-\mu P$, $S=-\mu I$, $D^2f(P)[P\Omega]=-3\mu P^{\circ2}\circ(P\Omega)=0$ (since $(P\Omega)_{ab}=0$ wherever $P_{ab}\ne0$, $\Omega$ having zero diagonal), so by (6.4) ${\rm Hess}=\mu P\Omega$; verified numerically to 0.0 error on SO(6). (i) follows from ${\rm Hess}=\mu{\rm Id}$ ⇒ EP susceptibility $\partial_\beta x^*=-{\rm Hess}^{-1}{\rm grad}\mathcal L\propto1/\mu$. The baseline μ for "−99.1%" is not given.

### 3.2 Theorem 6.5 — Critically Damped Zero-ISI Waveguide and Envelope-Normalized Soft-Peak Invariance (pp. 38–39; proof C.5, pp. 76–77)

**(a) Statement (paper).** Tree-structured (acyclic) linear dispersive chiral sig waveguide:
$$\ddot\phi_i^{\rm sig}+\gamma_{\rm sig}\dot\phi_i^{\rm sig}-\sum_{j\in\mathcal N(i)}\kappa_{ij}U^{\rm sig}_{ij}\dot\phi_j^{\rm sig}+c^2_{\rm sig}\sum_{j\in\mathcal N(i)}w_{ij}\big(\phi_i^{\rm sig}-U^{\rm sig}_{ij}\phi_j^{\rm sig}\big)+\alpha_{\rm sig}\phi_i^{\rm sig}=J_i^{\rm sig}(t),\tag{6.12}$$
$\kappa_{ji}=-\kappa_{ij}$, $U^{\rm sig}_{ij}\in SO(d_{\rm sig})$, $\alpha_{\rm sig},\gamma_{\rm sig}>0$.
1. **Zero-momentum critical-damping zero-ISI law.** Overdamped $\gamma_{\rm sig}>2\sqrt{\alpha_{\rm sig}}$: the homogeneous zero-momentum mode has a slow diffusive pole $\mu_{\rm slow}=-\frac{\gamma_{\rm sig}}2+\sqrt{\frac{\gamma_{\rm sig}^2}4-\alpha_{\rm sig}}=-\frac{\alpha_{\rm sig}}{\gamma_{\rm sig}}+O(\alpha_{\rm sig}^2/\gamma_{\rm sig}^3)$ → slow inter-symbol-interference (ISI) tails across token spacing $\Delta T_{\rm gap}$. Conversely $\gamma_{\rm sig}\ll2\sqrt{\alpha_{\rm sig}}$ permits open-end reflection echoes. Setting
$$\gamma^*_{\rm sig}=2\sqrt{\alpha_{\rm sig}},\qquad\alpha_{\rm sig}\ge\Big(\frac{\ln(1/\varepsilon_{\rm ISI})}{\Delta T_{\rm gap}}\Big)^2\tag{6.13}$$
uniquely minimizes the zero-momentum spectral abscissa at $-\sqrt{\alpha_{\rm sig}}$ (exact global abscissa $\max_k{\rm Re}\,\mu_k=-\sqrt{\alpha_{\rm sig}}$ when $\kappa_{ij}=0$), and under bounded chirality every propagating mode ($\omega_L>0$) obeys
$${\rm Re}(\mu_k)\le-\sqrt{\alpha_{\rm sig}}\Big(1-\frac{|\omega_G|}{\sqrt{\omega_G^2+4\omega_L^2}}\Big)<0,$$
simultaneously suppressing reflection side-lobes and overdamped ISI tails.
2. **Zero-plateau envelope soft-peak and full-temperature direction invariance.** $E_{\rm env}(t):=\|\phi_i^{\rm sig}(t)\|_2^2+c_v\|v_i^{\rm sig}(t)\|_2^2$ ($c_v>0$); $w_{\rm peak}(t;\tau_{\rm latch}):={\rm softmax}_t\big(E_{\rm env}(t)/\tau_{\rm latch}\big)$ (typeset ambiguously as "$E_{\rm env}\,t/\tau_{\rm latch}$", a Typst rendering of $E_{\rm env}(t)/\tau$); $\bar u(\tau_{\rm latch}):=\frac{\sum_tw_{\rm peak}\phi_i^{\rm sig}(t)}{\|\sum_tw_{\rm peak}\phi_i^{\rm sig}(t)\|_2}$. Then $\sum_tw_{\rm peak}\equiv1$ eliminates dead-threshold barren plateaus for arbitrarily weak pulses. For a single directional impulse $J_0^{\rm sig}(t)=\psi_{\rm kern}(t)e_{\rm in}$ on an acyclic $SO(d_{\rm sig})$ waveguide, $\phi_i^{\rm sig}(t)=h(t)\mathcal P^{\rm sig}_{i\leftarrow0}e_{\rm in}$ ($h(t)\in\mathbb R$), so whenever $\sum_tw_{\rm peak}h(t)\ne0$,
$$\bar u(\tau_{\rm latch})=\pm\frac{\phi_i^{\rm sig}(t_{\rm peak})}{\|\phi_i^{\rm sig}(t_{\rm peak})\|_2}=\pm\mathcal P^{\rm sig}_{i\leftarrow0}e_{\rm in}\qquad\forall\tau_{\rm latch}\in(0,\infty).\tag{6.14}$$

**(b) Meaning / role.** The sig waveguide carries each token's direction to the mem latch. Too little damping ⇒ echoes (multiple peaks, wrong timing gradients); too much ⇒ slow diffusive tails (ISI between consecutive tokens) and weak pulses that miss a hard threshold (zero gradient). Critical damping $\gamma^*=2\sqrt\alpha$ gives the fastest clean decay; (6.13) sizes $\alpha$ so the tail falls below $\varepsilon_{\rm ISI}$ within one token gap. The soft-peak readout replaces a hard threshold by a softmax-weighted, normalized average whose direction — for a single token on a tree — is exactly the parallel-transported input direction, independent of amplitude, dispersion and of the softmax temperature; hence annealing $\tau_{\rm latch}\to0^+$ (Stage II) does not change the forward direction.

**(c) Proof walkthrough (C.5).**
* Tree ⇒ unique path $0\to i$ ⇒ path-ordered transport $\mathcal P^{\rm sig}_{i\leftarrow0}$; gauge change $\tilde\phi_i=(\mathcal P^{\rm sig}_{i\leftarrow0})^T\phi_i$ trivializes all links ⇒ $d_{\rm sig}$ identical scalar networks $\ddot{\tilde\phi}+(\gamma I-G_{\rm chiral})\dot{\tilde\phi}+(\alpha I+c^2L_w)\tilde\phi=0$, $L_w\succeq0$ (weighted Laplacian, $L_w\mathbf1=0$), $G_{\rm chiral}=-G_{\rm chiral}^T$.
* Eigenpair $(\mu,u)$, $\|u\|=1$: $\mu^2+(\gamma-i\omega_G)\mu+(\alpha+\omega_L^2)=0$, $\omega_L^2=c^2u^*L_wu\ge0$, $\omega_G=-iu^*G_{\rm chiral}u\in\mathbb R$; $\mu_\pm=\frac{-\gamma+i\omega_G\pm\sqrt{(\gamma-i\omega_G)^2-4(\alpha+\omega_L^2)}}2$.
* Zero-momentum $u=\mathbf1/\sqrt V$ ($\omega_L=0$, $\omega_G=0$ "since $\mathbf1^TG\mathbf1=0$"): $\gamma<2\sqrt\alpha$ ⇒ $\max{\rm Re}=-\gamma/2$ (decreasing in γ); $\gamma>2\sqrt\alpha$ ⇒ $\mu_{\rm slow}=-\alpha/\gamma+O(\alpha^2/\gamma^3)$ (increasing to $0^-$). ⇒ unique minimizer $\gamma^*=2\sqrt\alpha$, double pole $-\sqrt\alpha$.
* General mode at $\gamma^*$: $z=2\mu+\gamma-i\omega_G$, $z^2=-(\omega_G^2+4\omega_L^2)-4i\sqrt\alpha\,\omega_G$; $z=a+ib$ ⇒ $a^2=\tfrac12\big(\sqrt{(\omega_G^2+4\omega_L^2)^2+16\alpha\omega_G^2}-(\omega_G^2+4\omega_L^2)\big)\le\frac{4\alpha\omega_G^2}{\omega_G^2+4\omega_L^2}<4\alpha$ (for $\omega_L>0$; $\sqrt{X^2+Y}\le X+Y/2X$); ${\rm Re}\,\mu=-\sqrt\alpha\pm a/2$ ⇒ bound. Zero-momentum double-pole envelope $O(t\sqrt\alpha)e^{-\sqrt\alpha t}$; imposing $e^{-\sqrt\alpha\Delta T_{\rm gap}}\le\varepsilon_{\rm ISI}$ gives (6.13).
* Part 2: softmax weights positive, sum to 1. Single impulse, zero initial state: trivialized chain gives $\tilde\phi_i(t)=h_i(t)e_{\rm in}$; transforming back $\phi_i=h_i(t)u_{\rm true}$, $u_{\rm true}=\mathcal P_{i\leftarrow0}e_{\rm in}\in S^{d_{\rm sig}-1}$; $\bar u={\rm sgn}(\sum_tw\,h_i)\,u_{\rm true}$.

**(d) Rigor.** The κ = 0 analysis (critical damping minimizes the spectral abscissa; global abscissa $-\sqrt\alpha$) is complete and is the **standard critically damped oscillator** result. The chiral per-eigenpair bound is correct (**[my check]**: on a random 3-hop chain with $\gamma=2,\alpha=1$ and $\kappa\in\{0.3,1,3\}$, zero violations over all eigenpairs; spectral abscissa −0.967, −0.527, −0.150 — i.e. the bound is valid but degrades substantially under strong chirality). Gaps: (i) for $\kappa\neq0$, $\mathbf1$ is generally **not** an eigenvector ($G_{\rm chiral}\mathbf1\neq0$ unless row sums vanish), so "zero-momentum spectral abscissa" is only meaningful at κ = 0 (Rayleigh-quotient $\mathbf1^TG\mathbf1=0$ is not enough); (ii) the ISI condition (6.13) drops the polynomial prefactor $(1+\sqrt\alpha t)$ of the double pole; (iii) "open-end reflection echoes" and "ISI tails" are qualitative. Applies only to **acyclic** waveguides (or flat connections); the sig sector on the pyramid has cycles — fine for the 3-hop chain used in verification. Part 2 is correct and almost tautological (softmax normalization + linear superposition for a single impulse); it does not bound gradient magnitudes w.r.t. upstream parameters (normalization makes $\bar u$ amplitude-invariant, and amplifies gradients ∝ 1/‖Σwφ‖ for weak pulses), and it does not cover multi-token superpositions where ISI breaks collinearity. "Full-temperature" = holds for every $\tau_{\rm latch}\in(0,\infty)$.

**(e) Numerical evidence (paper).** 3-hop random-SO(12) dispersive chiral waveguide: $\gamma=0.35$ ⇒ open-end double peaks (steps [32, 56] raw; [41, 62] even after leaky filtering); $\gamma=1.20$ kills a naive sharp threshold (grad $=2.23\times10^{-10}$); $\gamma^*_{\rm sig}=2.0$, $\alpha_{\rm sig}=1.0$ ⇒ single strictly unimodal peak (step 24), next-peak ISI $5.463\times10^{-3}$ (0.55% < 1%), direction invariance $8.29\times10^{-13}$ across $\tau_{\rm latch}\in[10,10^{-3}]$. **Assessment:** $\gamma=1.20<2\sqrt{1.0}$ is still *under*-critical if $\alpha=1$ in that test, so calling its failure "heavy-damping" is loose (the failure is threshold non-crossing). Time step not stated, so step counts cannot be converted to time units and (6.13) cannot be checked against "gap=50".

### 3.3 Theorem 6.6 — Non-Abelian Haar-Cancellation Barren Plateau via Twisted Transfer Superoperators (p. 39; proof C.6, pp. 77–78)

**(a) Statement (paper).** Let $g_1,\dots,g_L\overset{\rm iid}\sim{\rm Unif}(G)$ for a finite non-Abelian group with faithful $\rho:G\hookrightarrow SO(d_m)$ (e.g. $S_5\hookrightarrow SO(6)$); $R_\theta(x_t)\in SO(d_m)$ the write-gate matrix emitted at step $t$ for token $g_t$; terminal 6-probe loss
$$\mathcal L_L:=\frac1{2d_m}\big\|T_{\rm out}\big(R_\theta(x_1)\cdots R_\theta(x_L)-\rho(g_1\cdots g_L)\big)T_{\rm in}\big\|_F^2,\quad T_{\rm in},T_{\rm out}\in SO(d_m).$$
Twisted transfer superoperators on $\mathbb R^{d_m\times d_m}$:
$$\mathcal T_L(X):=\mathbb E_{g\sim G}[R_\theta(g)^TX\rho(g)],\qquad\mathcal T_R(X):=\mathbb E_{g\sim G}[\rho(g)XR_\theta(g)^T].\tag{6.15}$$
Then the expected Riemannian gradient at step $t\in\{1,\dots,L\}$, conditional on $g_t$:
$$\mathbb E_{\{g_s\}_{s\ne t}}\big[{\rm grad}_{R_\theta(x_t)}\mathcal L_L\big]=-\frac1{d_m}R_\theta(x_t)\,{\rm skew}\Big(R_\theta(x_t)^T\,\mathcal T_L^{t-1}(I_{d_m})\,\rho(g_t)\,\mathcal T_R^{L-t}(I_{d_m})\Big),\tag{6.16}$$
$$\Big\|\mathbb E_{\{g_s\}_{s\ne t}}[{\rm grad}\,\mathcal L_L]\Big\|_F\le\frac1{\sqrt{d_m}}\|\mathcal T_L\|^{t-1}_{F\to F}\|\mathcal T_R\|^{L-t}_{2\to2}\le\|\mathcal T_L\|^{t-1}_{F\to F}\|\mathcal T_R\|^{L-t}_{F\to F}=O(\rho_{\rm mix}^{L-1}),\tag{6.17}$$
$\rho_{\rm mix}:=\max(\|\mathcal T_L\|_{F\to F},\|\mathcal T_R\|_{F\to F})$. At random initialization where $\rho_{\rm mix}<1$, single-batch gradient variance stays $\Theta(1)$ while ${\rm SNR}_L=O(\rho_{\rm mix}^{2(L-1)})$.

**(b) Meaning / role.** Training the write gate only from a terminal loss on an $L$-token product: averaging over the other (random) tokens, the gradient signal at step $t$ is the per-token gradient "sandwiched" between $t-1$ applications of $\mathcal T_L$ and $L-t$ of $\mathcal T_R$. When the untrained gate $R_\theta(g)$ is uncorrelated with $\rho(g)$, these averaging maps contract ($\rho_{\rm mix}<1$), so the useful signal decays geometrically in $L$ while per-sample noise stays $O(1)$ — a barren plateau. If $R_\theta(g)=\rho(g)$ for all $g$, $\mathcal T_L(I)=I$ (twirl), so the plateau is a property of the untrained regime. This motivates Stage Ia's $L=1$ training ($\mathcal T^0=I$).

**(c) Proof walkthrough (C.6).**
* $T_{\rm in},T_{\rm out}$ orthogonal ⇒ $\mathcal L_L=\frac1{2d_m}\|U_L-Q_L\|_F^2=1-\frac1{d_m}{\rm tr}(Q_L^TU_L)$, $U_L=R_\theta(x_1)\cdots R_\theta(x_L)$, $Q_L=\rho(g_1)\cdots\rho(g_L)$.
* Factor $U_L=A_{<t}R_\theta(x_t)A_{>t}$, $Q_L=B_{<t}\rho(g_t)B_{>t}$; cyclicity ⇒ Euclidean gradient $-\frac1{d_m}A_{<t}^TB_{<t}\rho(g_t)B_{>t}A_{>t}^T$; Prop 6.1 ⇒ Riemannian gradient $-\frac1{d_m}R_t\,{\rm skew}(R_t^TA_{<t}^TB_{<t}\rho(g_t)B_{>t}A_{>t}^T)$.
* Independence: $A_{<t}^TB_{<t}=R(g_{t-1})^T\cdots(R(g_1)^TI\rho(g_1))\cdots\rho(g_{t-1})$; averaging innermost-out gives $\mathcal T_L^{t-1}(I)$; symmetrically $B_{>t}A_{>t}^T$ averages to $\mathcal T_R^{L-t}(I)$; independence of the two halves and linearity of skew ⇒ (6.16).
* Bounds: $\|{\rm skew}Z\|_F\le\|Z\|_F$, orthogonal invariance, $\|X\rho Y\|_F\le\|X\|_F\|Y\|_2$, $\|I\|_F=\sqrt{d_m}$, $\|I\|_2=1$, "$\|\mathcal T_R\|_{2\to2}\le\sqrt{d_m}\|\mathcal T_R\|_{F\to F}$" and $\|X\rho Y\|_F\le\|X\|_F\|Y\|_F$ give two chains: $\le\frac1{d_m}\|\mathcal T_L^{t-1}(I)\|_F\|\mathcal T_R^{L-t}(I)\|_2\le\frac1{\sqrt{d_m}}\|\mathcal T_L\|^{t-1}_{F\to F}\|\mathcal T_R\|^{L-t}_{2\to2}$ and $\le\frac1{d_m}\|\mathcal T_L^{t-1}(I)\|_F\|\mathcal T_R^{L-t}(I)\|_F\le\|\mathcal T_L\|^{t-1}_{F\to F}\|\mathcal T_R\|^{L-t}_{F\to F}\le\rho_{\rm mix}^{L-1}$.

**(d) Rigor.** (6.16) is a **complete and correct exact identity** (independence + multilinearity; requires that $R_\theta(x_s)$ depend only on $g_s$, i.e. zero ISI/no state dependence). **[my check]** With $\rho(\sigma)={\rm diag}(P_\sigma,\det P_\sigma)$ on all 120 elements of $S_5$ and random $R(g)\in SO(6)$, exhaustive enumeration over $(g_1,g_3)$ matches (6.16) to $1.1\times10^{-17}$; the Euclidean gradient matches FD. Issues: (i) **the middle "≤" of (6.17) is unjustified and false in general**: the cited $\|\mathcal T_R\|_{2\to2}\le\sqrt{d_m}\|\mathcal T_R\|_{F\to F}$ goes the wrong way for $L-t\ge2$; in my example $\|\mathcal T_R\|_{2\to2}\ge0.331>\|\mathcal T_R\|_{F\to F}=0.282$, and at $L=8,t=1$ the middle expression ($1.76\times10^{-4}$, a lower estimate) exceeds the right expression ($1.40\times10^{-4}$). Both outer bounds are valid via separate chains, so the final $O(\rho_{\rm mix}^{L-1})$ conclusion stands. (ii) "Variance $\Theta(1)$" and hence ${\rm SNR}=O(\rho_{\rm mix}^{2(L-1)})$ are asserted, not proven (only an upper bound $\|{\rm grad}\|_F\le1/\sqrt{d_m}$ per sample is immediate). (iii) Nothing in the proof uses non-Abelianness, uniformity or Haar measure: (6.16) holds for any group and any iid token law; $\rho_{\rm mix}\le1$ always (averages of isometries) and $\rho_{\rm mix}<1$ is an empirical property of the initialization. (iv) **Identity worth noting [my derivation]:** $\mathcal T_R(X)=(\mathcal T_L^*(X^T))^T$, so $\|\mathcal T_R\|_{F\to F}=\|\mathcal T_L\|_{F\to F}$ always (the paper's equal values 0.2927 are therefore automatic). Analogy: the quantum barren-plateau literature (McClean et al. 2018) has vanishing variance with zero mean; here the mean decays while variance is $O(1)$.

**(e) Numerical evidence (paper).** In Remark 6.7 (below): exhaustive enumeration over all $120^2=14{,}400$ $S_5$ pairs at random Xavier initialization; (6.16) matches exact enumeration to $2.167\times10^{-17}$ ($t=3$) and $3.725\times10^{-17}$ ($t=1$); $\|\mathcal T_L\|_{F\to F}=\|\mathcal T_R\|_{F\to F}=0.2927$; 37× signal drop (1,360× SNR collapse) from $L=1$ ($2.673\times10^{-1}$) to $L=3$ ($7.247\times10^{-3}$). Arithmetic: $0.2673/0.007247=36.9$, $36.9^2=1360$ ✓. Bound check: at $L=3$, $\rho_{\rm mix}^2=0.0857$ predicts ≤ ~11.7× drop relative to the $L=1$ bound; observed 37× (bound not tight, consistent). My random-init example gives $\rho_{\rm mix}=0.2816$ — same ballpark.

### 3.4 Remark 6.7 — Non-Commutativity of $\mathcal T_L$ vs. Matrix Powers (p. 39)

**(a) Statement (paper).** For non-commuting orthogonal matrices, $\mathcal T_L^{t-1}(I_{d_m})\neq(M_\theta^{t-1})^T$, where $M_\theta:=\mathbb E_g[\rho(g)^TR_\theta(g)]$; equality holds only in the special commuting case $M_\theta\propto I$. Exhaustive enumeration over all $120^2=14{,}400$ $S_5$ pairs at random Xavier initialization: $\|\mathcal T_L^2(I_6)-(M_\theta^2)^T\|_F=0.027382$, whereas (6.16) matches exact enumeration to $2.167\times10^{-17}$ ($t=3$) and $3.725\times10^{-17}$ ($t=1$), with $\|\mathcal T_L\|_{F\to F}=\|\mathcal T_R\|_{F\to F}=0.2927$ causing a 37× signal drop (1,360× SNR collapse) from $L=1$ ($2.673\times10^{-1}$) to $L=3$ ($7.247\times10^{-3}$).

**(b) Meaning.** A warning to implementers: the naive "mean-field" shortcut that replaces the nested average by powers of the averaged matrix $M_\theta$ is wrong; one must iterate the superoperator.

**(c) Proof.** None (numerical remark). Algebra: $\mathcal T_L(I)=M_\theta^T$ always; $\mathcal T_L^2(I)=\mathbb E[R^TM_\theta^T\rho]$ vs $(M_\theta^T)^2=M_\theta^T\mathbb E[R^T\rho]$.

**(d) Rigor.** Correct as a caution; the "only" (necessity of $M_\theta\propto I$) is not proven — sufficient conditions are e.g. $M_\theta^T$ commuting with every $R_\theta(g)^T$; also equality holds trivially for $t-1\in\{0,1\}$. **[my check]** random-init example: $\mathcal T_L(I)-M^T=0$ exactly; $\|\mathcal T_L^2(I)-(M^2)^T\|_F=0.0334$ (paper 0.027382 — same order).

**(e) Numerical evidence.** As in the statement.

### 3.5 Theorem 6.8 — Curriculum–Homotopy Basin Entry, Isotropic Snap Contraction, and Segment-Reversible Revolve Adjoint (p. 40; proof C.7, p. 78)

Lead-in: "To break both the $\mathcal T_L/\mathcal T_R$ plateau and the $E^{\rm mem}_{\rm disc}$ barrier while maintaining $O(\log T)$ backward memory across damped transient dynamics, we combine a four-factor $O(d_m^2)$ Rodrigues write-gate, two-stage $\mu_{\rm disc}$-homotopy, and a segment-reversible Cayley-split adjoint."

**(a) Statement (paper).** Let
$$R_\theta(u)=\prod_{f=1}^4\Big(I_{d_m}+\sin\theta_f\,K(\hat a_f,\hat b_f)+(\cos\theta_f-1)P(\hat a_f,\hat b_f)\Big)\in SO(d_m)$$
be a 4-factor Rodrigues write-gate followed by finite-time $E^{\rm mem}_{\rm disc}$ regeneration $\Phi_{\Delta t_{\rm snap}}:SO(d_m)\to SO(d_m)$ under $\dot U=-\eta_U{\rm grad}_UE^{\rm mem}_{\rm disc}(U)$.
1. **Exact isotropic tangent contraction (zero directional STE bias).** At every $P\in B^+_{d_m}$, since ${\rm Hess}_UE^{\rm mem}_{\rm disc}(P)=\mu_{\rm disc}{\rm Id}$,
$$D\Phi_{\Delta t_{\rm snap}}(P)=e^{-\eta_U\mu_{\rm disc}\Delta t_{\rm snap}}\,{\rm Id}_{T_PSO(d_m)}.\tag{6.18}$$
Moderate training snaps ($\eta_U\mu_{\rm disc}\Delta t_{\rm snap}\in[0.5,1.5]$) preserve exact $O(1)$ gradients; rescaling cotangents by $e^{+\eta_U\mu_{\rm disc}\Delta t_{\rm snap}}$ for strong snaps yields a directionally unbiased Riemannian straight-through estimator inside the basin.
2. **Three-stage curriculum–homotopy protocol.** Stage Ia ($L=1$, $\mu_{\rm disc}=0$; $\mathcal T_L^0=\mathcal T_R^0=I$ breaks Thm 6.6) → Stage Ib ($L>1$, $\mu_{\rm disc}=0$) until every token enters the strict interior of the target basin $d_{\rm geo}(R_\theta(u_g),\rho(g))<\tfrac12\theta_{\rm basin}=\pi/8$ ("$\|R_\theta-\rho(g)\|_F<2\sin(\pi/8)\approx0.765$") → Stage II: adiabatic ramp $\mu_{\rm disc}:0\to\mu_{\rm inf}$ and $\tau_{\rm latch}\to0^+$ deforms the smooth trajectory continuously onto the exact discrete group trajectory without crossing any saddle. Hardening the readout to a strictly local Schmitt-peak-refractory latch at inference yields bounded $O(1)$ stream error for arbitrary sequence length whenever $\theta_{\rm write}+\theta_{\rm ISI}<\pi/4$.
3. **Cayley gyroscopic split integrator and damped time-reversal dichotomy.** Strang splitting (Hairer–Lubich–Wanner 2006)
$$\Phi_h=C(\tfrac h2)\circ O(\tfrac h2)\circ R_{G(\frac h2)}\circ B(\tfrac h2,J_1)\circ D(h)\circ B(\tfrac h2,J_0)\circ R_{G(\frac h2)}\circ O(\tfrac h2)\circ C(\tfrac h2),$$
orthogonal Cayley gyroscopic sub-step $R_{G(s)}=(I-\tfrac s2\tilde G)^{-1}(I+\tfrac s2\tilde G)$, $\tilde G=M^{-1/2}GM^{-1/2}$, conserves kinetic energy to machine precision. Reconstructing forward states backward without checkpoints amplifies round-off as $\mathcal E_{\rm rev}(T)\sim\epsilon_{\rm mach}\exp\big((\gamma_{\max}/m_{\min})T\big)$, failing past
$$T_{\rm rev}(\delta_{\rm tol}):=\frac{m_{\min}}{\gamma_{\max}}\ln\frac{\delta_{\rm tol}}{\epsilon_{\rm mach}}\quad(\approx9.2\,m_{\min}/\gamma_{\max}\text{ in FP32 at }\delta_{\rm tol}=10^{-3}),$$
the damped limit of naive Hamiltonian Echo Backprop (López-Pastor & Marquardt 2023). Conversely, backward cotangent propagation $\lambda_v=e^{-\frac h2M^{-1}\Gamma}\lambda_{v,\rm next}$ is strictly contractive; partitioning $T$ into segments of length $K_{\rm rev}=\lfloor T_{\rm rev}/h\rfloor$ under Griewank–Walther Revolve binomial checkpointing achieves exact gradients in $O(\log T)$ memory with zero exponential amplification.

Sub-step letters are not defined in-range. *Inferred* from context and BAOAB-style conventions: $O$ = exact damping (Ornstein) $v\leftarrow e^{-\frac h2M^{-1}\Gamma}v$ (confirmed by C.7); $R_G$ = gyroscopic Cayley rotation of $\tilde v=M^{1/2}v$ (confirmed); $B(\cdot,J)$ = momentum kick with force $-\nabla_\phi E+J$ at the start/end drive values $J_0,J_1$; $D$ = drift $\phi\leftarrow\phi+hv$; $C$ = connection/gate (q, U) relaxation sub-step.

**(b) Meaning / role.** This is the cure for §6.2's obstructions: (Part 1) the ℓ4 snap's Jacobian at lattice points is a pure scalar, so backpropagating through regeneration only rescales gradients (no directional bias); (Part 2) a curriculum avoids the Thm 6.6 plateau (train single tokens first), then a homotopy turns on the discrete attractor only once writes are already inside the target basin, so the attractor "captures" rather than "traps"; inference uses the hard Schmitt latch; (Part 3) the backward pass through damped dynamics cannot be done by time reversal (exponentially unstable) but the adjoint is contractive, so checkpointed reverse-mode is stable with logarithmic memory.

**(c) Proof walkthrough (C.7).**
* Part 1: $B_{ab}=-\mu U_{ab}^3$, $(D^2f[U\Omega])_{ab}=-3\mu U^2_{ab}(U\Omega)_{ab}$; at $P$: $P^3_{ab}=P_{ab}$ ⇒ $B=-\mu P$, $S=-\mu I$; $(P\Omega)_{ab}=\sum_{c\ne b}P_{ac}\Omega_{cb}$ vanishes where $P_{ab}\ne0$ ⇒ $D^2f(P)[P\Omega]=0$; Prop 6.1 ⇒ ${\rm Hess}[P\Omega]=0-\tfrac12P(\Omega(-\mu I)+(-\mu I)\Omega)=\mu P\Omega$. Linearizing the flow at the fixed point $P$: $\dot\Omega=-\eta_U\mu\Omega$ ⇒ $\Omega(\Delta t)=e^{-\eta_U\mu\Delta t}\Omega(0)$ ⇒ (6.18).
* Part 2: Stage Ia ⇒ $\mathcal T^0=I$, no Haar cancellation, "driving $R_\theta(u_g)\to\rho(g)$ on the connected manifold $SO(d_m)$". Once Stages Ia–Ib put every write within $d_{\rm geo}<\pi/8$ ("strictly inside the $\theta_{\rm basin}=\pi/4$ contraction basin of every $P\in B^+$ established in Section 3"), ramping $\mu_{\rm disc}$ deforms the trajectory within the attracting neighborhood without crossing a strict saddle. At hardened inference, $\theta_{\rm write}+\theta_{\rm ISI}<\pi/4$ (Thm 6.5 for ISI) ⇒ each regeneration window contracts the angle error back inside the basin before the next write ⇒ uniform $O(1)$ error.
* Part 3: $\tilde v=M^{1/2}v$ ⇒ $\dot{\tilde v}=\tilde G\tilde v$, $\tilde G=-\tilde G^T$; $(I\pm\frac s2\tilde G)$ commute and $(I-\frac s2\tilde G)^T=I+\frac s2\tilde G$ ⇒ $R^T_{G(s)}R_{G(s)}=I$, $R_{G(-s)}=R^T_{G(s)}$. Damping sub-step $v_{k+1}=e^{-\frac h2M^{-1}\Gamma}v_k$; backward reconstruction applies $e^{+\frac h2M^{-1}\Gamma}$ each half-step; over $N=T_{\rm phys}/h$ steps, $\|e^{+\frac h2M^{-1}\Gamma}\|_{\rm op}^{2N}=\exp((\gamma_{\max}/m_{\min})T_{\rm phys})$ ⇒ $T_{\rm rev}$. Reverse-mode adjoint multiplies by the transpose $e^{-\frac h2M^{-1}\Gamma}$ (M, Γ SPD and commuting on diagonal scales, or in mass-weighted coordinates $\tilde\lambda_v\mapsto e^{-\frac h2\tilde\Gamma}\tilde\lambda_v$), contractive; $R^T_{G(s)}$ isometric. Segments $K_{\rm rev}=\lfloor T_{\rm rev}/h\rfloor$, $S=\lceil N/K_{\rm rev}\rceil$ segments, binomial checkpointing stores $C=O(\log S)$ checkpoints ($O(\log T)$ memory) with recomputation factor $r\le\lceil\log_2(S/C)\rceil+1$ and zero backward instability.

**(d) Rigor.**
* Part 1: (6.18) is **complete and exact at the fixed points $P$** (standard linearization of a gradient flow at a critical point with isotropic Hessian). The extension "directionally unbiased STE inside the basin" is only first-order accurate away from $P$ (at a written state $U\neq P$ the snap Jacobian is not isotropic); the STE by design estimates the pre-snap gradient, not the exact gradient of the snapped loss (which is suppressed by $e^{-\eta\mu\Delta t}$).
* Part 2: a **verbal sketch**. (i) Convergence of Stage Ia to $R_\theta(u_g)=\rho(g)$ is asserted, not proven (non-convex MLP+Rodrigues parametrization; $-{\rm tr}(\rho^TR)$ on $SO(d)$ has saddles at $\rho D$ with $D$ symmetric orthogonal); Table 9 itself shows only 118/120 at the end of Stage Ia. (ii) **The main-text proof sketch's "strict convexity of $E^{\rm mem}_{\rm disc}$ inside the $\pi/4$ geodesic ball around each $P$" is false**: along a coordinate-plane geodesic $V(\theta)=\frac{\mu}4\sin^2 2\theta$, $V''(\theta)=2\mu\cos4\theta<0$ for $\theta\in(\pi/8,\pi/4)$ (**[my check]**: numerically $V''$ = +16 at 0°, 0 at 22.5°, −16 at 45° for μ = 8). $\pi/4$ is the coordinate-plane *attraction* radius (Thm 3.14), convexity holds only up to $\pi/8$ — which coincidentally is the Stage-II entry target. (iii) The appendix instead uses the "θ_basin = π/4 contraction basin … established in Section 3", but §3 establishes it only along coordinate planes; for oblique multi-plane directions Thm 3.14 Part 4 calls it an open problem (numerical evidence only), and Thm 3.15 assumes it. (iv) The stream-stability condition omits the regeneration-time requirement (3.29) of Thm 3.15. (v) "Without crossing any saddle" under the $\mu_{\rm disc}$ homotopy is not argued beyond the basin-containment heuristic. (vi) **The parenthetical $\|R_\theta-\rho(g)\|_F<2\sin(\pi/8)\approx0.765$ is not equivalent to $d_{\rm geo}<\pi/8$** under standard conventions: a single-plane rotation by $\pi/8$ has $\|R-I\|_F=2\sqrt2\sin(\pi/16)=0.552$ (Frobenius geodesic length 0.555); 0.765 is the unit-vector chord for angle $\pi/4$, or $\|R-I\|_F$ of a ≈31.4° single-plane rotation (**[my check]**).
* Part 3: Cayley-transform orthogonality and contractivity of the adjoint of a contractive linear map are **standard** (Cayley transform; Hairer–Lubich–Wanner; Griewank–Walther "Algorithm 799: Revolve"). The norm identity $\|e^{\frac h2M^{-1}\Gamma}\|^{2N}=\exp((\gamma_{\max}/m_{\min})T)$ is exact only in the commuting diagonal case (otherwise $\le$-type estimate with $\lambda_{\max}(M^{-1}\Gamma)$). The "segment-reversible" scheme is ambiguous: if states inside each segment are reconstructed by reversal, the gradient carries up to $\delta_{\rm tol}$ error (not "exact", amplification bounded, not zero); if they are recomputed forward from checkpoints, tying $K_{\rm rev}$ to $T_{\rm rev}$ is unnecessary. The recomputation bound $r\le\lceil\log_2(S/C)\rceil+1$ is not the standard binomial formula (with $c$ checkpoints and $r$ sweeps Revolve reverses $\binom{c+r}{c}$ steps) and is not derived. FP32 constant: $\ln(10^{-3}/2^{-23})=9.03$, $\ln(10^{-3}/2^{-24})=9.73$ vs "≈ 9.2" (cosmetic).

**(e) Numerical evidence (paper, p. 40).** End-to-end verification across all 120 unfactored $S_5$ elements from pure random **Xavier MLP initialization ($12\to128\to52$)**, "zero oracle timing, axes, angles, or transposition decomposition", trained solely from the terminal 6-probe readout $T_{\rm out}UT_{\rm in}$ through a **3-hop dispersive chiral SO(12) waveguide**; **closed-form Rodrigues+Cayley adjoint verified to $1.777\times10^{-9}$ FD error**; **isotropic 15×15 snap Jacobian verified to $2.413\times10^{-7}$** ($\dim\mathfrak{so}(6)=15$ ✓); **damped Revolve adjoint at $T=40$: $1.58\times10^{-9}$ rel. err vs naive FP32 reversal blowup 13.72**. Consistency: MLP output $52=4\times(1+6+6)$ (angle + two 6-vectors per factor) ✓; input 12 = $d_{\rm sig}$ ✓. **Assessment:** $1.58\times10^{-9}$ is below FP32 unit roundoff, so the Revolve run must be FP64 while the 13.72 blowup is FP32 — a mixed-precision comparison (the ledger lists this row as FP64).

### 3.6 Table 9 (pp. 40–41), reproduced in full

**Caption:** "Controlled end-to-end WRITE verification across all 120 unfactored $S_5$ elements from pure random initialization through a 3-hop dispersive chiral SO(12) waveguide ($\gamma^*_{\rm sig}=2.0$, $\alpha_{\rm sig}=1.0$, ISI = 0.55%)."

| Training Protocol / Inference Regime | Epoch | $L$ | $\mu_{\rm disc}$ | $\tau_{\rm latch}$ | Max Angle Err | $S_5$ Basin / Exact |
|---|---|---|---|---|---|---|
| Baseline: `L3_only` (terminal $L=3$) | 220 | 3 | 0.0 | 0.200 | 179.80° | $\frac{0}{120}$ in $\frac\pi8$ (plateau) |
| Curriculum: Stage Ia end | 320 | 1 | 0.0 | 0.020 | 80.24° | $\frac{118}{120}$ in $\frac\pi8$ |
| Curriculum: Stage Ib end | 400 | 3 | 0.0 | 0.005 | 59.62° | $\frac{119}{120}$ in $\frac\pi8$ |
| Curriculum: Stage II end ($n_{\rm snap}=6$)† | 520 | 3 | 8.0 | 0.001 | 8.23° | **$\frac{120}{120}$ in $\frac\pi8$** ($\frac{117}{120}$ pre-snap) |
| *Hardened Continuous 2,000-Token Dispersive Stream (Local Schmitt-Peak-Refractory Latch, `gap=50`, 2000/2000 peaks detected):* | | | | | | |
| With $E^{\rm mem}_{\rm disc}$ ($\mu_{\rm disc}=8.0$, $n_{\rm snap}=12$) | — | 2000 | 8.0 | hard | max $\|\Delta U\|_F=5.240\times10^{-3}$ | **2000 / 2000 (100.00%)** |
| Ablation: Without $E^{\rm mem}_{\rm disc}$ ($\mu_{\rm disc}=0.0$) | — | 2000 | 0.0 | hard | final $\|\Delta U\|_F=3.549$ | 0 / 2000 (fails at step 1) |

**Footnote †:** "At epoch 520, all 120/120 elements lie strictly inside the $\pi/8=22.5°$ basin (max angle 8.23°); under short training regeneration ($n_{\rm snap}=6$, $h=0.04$), 117/120 already satisfy $\|\Delta U\|_F<0.05$, and all 120/120 contract below $5.24\times10^{-3}$ under standard hardened inference regeneration ($n_{\rm snap}=12$, $h=0.05$), confirmed across 2,000/2,000 continuous stream tokens."

**Reading / assessment of Table 9.**
* Supports: baseline plateau (consistent with Thm 6.6: $\rho_{\rm mix}=0.2927$), curriculum stages reaching 120/120 inside $\pi/8$, and the regenerated 2,000-token stream with max $\|\Delta U\|_F=5.24\times10^{-3}$ (≈0.2° residual) vs drift to 3.549 without $E_{\rm disc}$ (max possible $\|U-V\|_F$ on SO(6) is $2\sqrt6=4.90$).
* Undefined/ambiguous: "Max Angle Err" (principal angle of $R_\theta\rho(g)^T$? geodesic distance?); whether "Epoch" is cumulative (baseline 220 epochs vs curriculum 520 — compute not matched, and it is unclear whether the curriculum started from scratch); $\eta_U$ (so $\eta_U\mu_{\rm disc}\Delta t_{\rm snap}$ cannot be checked against Thm 6.8's [0.5, 1.5] window: with $\eta_U=1$, training snaps give $8\times6\times0.04=1.92$, inference $8\times12\times0.05=4.8$); how $\|\Delta U\|_F$ is measured; the token encoding $g\mapsto e_{\rm in}$; how $(a_f,b_f)$ are orthonormalized; single run, no seeds/variance.
* Interpretive caution: with $T_{\rm in},T_{\rm out}\in SO(6)$ the "6-probe" loss is *exactly* full-matrix supervision ($\mathcal L=\frac1{2d}\|U-Q\|_F^2$), so Stage Ia ($L=1$) is direct per-token regression of each of the 120 target rotations (no transposition decomposition needed, but token-level supervision is used). The ablation "0/2000 (fails at step 1)" is essentially by construction if "exact" requires lattice snapping.
* "120/120" and "2,000/2,000" match the abstract's claims (iv) and the §7.1 ledger row "6 (Thms 6.5, 6.6, 6.8)" (FP64).

### 3.7 WRITE training / inference protocol, step by step (synthesized; *inferred* items marked)

1. **Token → sig drive:** token $g\in S_5$ mapped to a unit input direction $e_{\rm in}\in\mathbb R^{12}$ (*encoding unspecified*); impulse $J_0^{\rm sig}(t)=\psi_{\rm kern}(t)e_{\rm in}$ at injection vertex 0; tokens spaced by `gap=50` steps.
2. **Waveguide:** integrate (6.12) on the 3-hop chain with random static $U^{\rm sig}\in SO(12)$, $\gamma^*_{\rm sig}=2.0$, $\alpha_{\rm sig}=1.0$ (critical damping, ISI 0.55%), chirality κ (value unspecified); integrator: Strang/Cayley splitting of Thm 6.8 Part 3 (*inferred* to be the one used).
3. **Readout at latch vertex $i$:** training: $\bar u(\tau_{\rm latch})$ from $E_{\rm env}$ softmax ($\tau$ annealed 0.200/0.020 → 0.005 → 0.001; $c_v$ unspecified); inference: hard Schmitt-peak-refractory latch (Thm 5.2: hysteresis band $[\theta_{\rm lo},\theta_{\rm hi}]$, refractory after a peak, tail ratio $\eta_{\rm tail}<\theta_{\rm lo}/\theta_{\rm hi}$).
4. **Write gate $\psi_\theta$:** MLP $12\to128\to52$ (Xavier) → for $f=1..4$: angle $\theta_f$, vectors $a_f,b_f\in\mathbb R^6$ → orthonormalize to $\hat a_f,\hat b_f$ (*inferred*, e.g. Gram–Schmidt) → $R_\theta(u)=\prod_f(I+\sin\theta_fK_f+(\cos\theta_f-1)P_f)$, cost $O(d_m^2)$ per factor.
5. **Memory update:** $U\leftarrow U\,R_\theta(u)$ (right multiplication, as in Thm 3.15), then **snap**: $n_{\rm snap}$ Riemannian gradient steps of size $h$ on $E^{\rm mem}_{\rm disc}$ (training $n_{\rm snap}=6,h=0.04$; inference $n_{\rm snap}=12,h=0.05$) — *inferred* reading of "$n_{\rm snap}$, $h$"; ${\rm grad}_UE_{\rm disc}=-\mu_{\rm disc}U\,{\rm skew}(U^TU^{\circ3})$.
6. **Loss after $L$ tokens:** $\mathcal L_L=\frac1{2d_m}\|T_{\rm out}(U_L-\rho(g_1\cdots g_L))T_{\rm in}\|_F^2$, $\rho(\sigma)={\rm diag}(P_\sigma,\det P_\sigma)$.
7. **Backward:** closed-form Rodrigues and Cayley adjoints; snap Jacobian $e^{-\eta_U\mu\Delta t}{\rm Id}$ at lattice points (optionally rescale by $e^{+\eta_U\mu\Delta t}$ = Riemannian STE); waveguide adjoint (if needed for upstream parameters — which parameters receive gradients through the waveguide is not stated) via Revolve over segments $K_{\rm rev}=\lfloor T_{\rm rev}/h\rfloor$.
8. **Curriculum:** Stage Ia ($L=1$, $\mu=0$) → Stage Ib ($L=3$, $\mu=0$) until all writes within $\pi/8$ → Stage II ($L=3$, ramp $\mu_{\rm disc}:0\to8.0$, $\tau\to0.001$); epochs end at 320 / 400 / 520 respectively.
9. **Inference:** hard latch, $\mu_{\rm disc}=8.0$, $n_{\rm snap}=12$, 2,000-token stream; require $\theta_{\rm write}+\theta_{\rm ISI}<\pi/4$ (and sufficient regeneration time, Thm 3.15 (3.29)).

---------------------------------------------------------------------------------------------------

## 4. Independent sanity checks I ran (FP64, numpy/scipy; scripts in `../reader-scripts/g_checks/`)

| Check | Result |
|---|---|
| Prop 6.1 Hessian (6.4) vs projected FD of gradient field, SO(6) random $f$ | max err $6.3\times10^{-10}$; self-adjoint to $3\times10^{-15}$ ✓ |
| ${\rm Hess}E_{\rm disc}(P)=\mu P\Omega$ at random signed permutation in $B_6^+$ | exact (0.0) ✓ |
| ℓ4 convexity along coordinate plane | $V''=2\mu\cos4\theta$: >0 below 22.5°, <0 on (22.5°, 45°) ⇒ "strict convexity in π/4 ball" false |
| $\|R-I\|_F$ for single-plane 22.5° / 45° | 0.552 / 1.082 vs claimed 0.765 for π/8 ⇒ conversion inconsistent |
| (6.16) by exhaustive enumeration, $S_5\hookrightarrow SO(6)$, random $R(g)$ | $1.1\times10^{-17}$ ✓ |
| $\|\mathcal T_L\|_{F\to F}$ vs $\|\mathcal T_R\|_{F\to F}$ | equal (0.2816 both) — identity |
| (6.17) middle inequality at $L=8,t=1$ | $1.76\times10^{-4}$ (lower est.) > $1.40\times10^{-4}$ ⇒ fails |
| Remark 6.7 $\|\mathcal T_L^2(I)-(M^2)^T\|_F$ | 0.0334 (paper 0.0274) — same order |
| Thm 6.5 chiral per-eigenpair bound, 3-hop chain | 0 violations; abscissa −1.000/−0.967/−0.527/−0.150 for κ = 0/0.3/1/3 |
| $\arccos(-1/1.1)$, $\lambda_{\rm gauge}(2.4,1.1)$ | 155.380°, 0.5714286 ✓ |
| Two-oscillator stratified model Γ = diag(2.0, 0.2) | max acceleration 5.5× (trace cap $(\tilde\gamma_0+\tilde\gamma_1)/4$); formula 0.191 vs exact 0.230 at $\tilde\kappa=\sqrt{\tilde\gamma_0\tilde\gamma_1}$ |
| Anchor-lifted global Hessian gap, 1D chain, one pinned vertex | $\lambda_{\min}$: 0.133 (V=2) → 0.0004 (V=64), ≈ $V^{-1.8}$ despite per-edge curvature 0.5714 |

---------------------------------------------------------------------------------------------------

## 5. Consolidated concerns (severity)

1. **major** — Thm 6.8 proof sketch (p. 40): "strict convexity of $E^{\rm mem}_{\rm disc}$ inside the π/4 geodesic ball" is false (concave on (π/8, π/4) along coordinate planes). The appendix's alternative ("π/4 contraction basin established in Section 3") holds only along coordinate planes; the oblique/multi-plane case is an acknowledged open problem (Thm 3.14 Part 4). Hence the "uniform O(1) error for arbitrarily long streams" in Thm 6.8 Part 2 rests on an unproven assumption (numerically supported).
2. **major** — Thm 6.2 R1 / Thm 6.3: "dimension-independent gauge-valley curvature" is per-edge; the global Hessian gap along long-wavelength gauge-compensated twists scales with the graph spectral gap (my 1D check: ~$V^{-1.8}$). $\lambda_{\min}$, and so the admissible $|\beta|<\lambda_{\min}/L_2$ and the conditioning of R-GEP, are not size-independent; the paper never bounds the global gap.
3. **major** — Thm 6.2 Part 1 omits hypotheses its proof needs: simply connected complex / trivial $H^1$ (else flat holonomy moduli enlarge the kernel — and §3.3 uses non-trivial π₁ for continuous memory) and $\beta_{\rm comp}>0$ on every plaquette (single-sector model; sig/mem have β = 0).
4. **minor** — (6.17): middle inequality unjustified and false in general (counterexample above); final $O(\rho_{\rm mix}^{L-1})$ bound still valid.
5. **minor** — Thm 6.6: "variance Θ(1)" and SNR law asserted; "non-Abelian Haar" framing not used by the proof (holds for any group/law); $\rho_{\rm mix}<1$ is an empirical init property.
6. **minor** — Thm 6.3: $O(\beta^2)$ needs $F\in C^4$ (statement says $C^3$); the range "for all $|\beta|<\lambda_{\min}/L_2$" is not delivered by a local IFT; staple-contrast term of (6.9) unspecified.
7. **minor** — Thm 6.4 Part 3: stratified hybrid-damping formula asserted without derivation; violates the trace cap at large κ̃; Péclet bound is a design rule; two different ${\rm Pe}_{\rm gyro}$ definitions (6.11 vs Remark 3.18).
8. **minor** — Thm 6.5: "zero-momentum mode" is not an eigenmode when κ ≠ 0 (row sums of $G_{\rm chiral}$ nonzero); (6.13) drops the double-pole polynomial prefactor; γ = 1.20 called "heavy damping" though below critical 2.0.
9. **minor** — Thm 6.8 Part 2: $\|R_\theta-\rho\|_F<2\sin(\pi/8)\approx0.765$ not equivalent to $d_{\rm geo}<\pi/8$ (0.552 for a single-plane π/8 rotation).
10. **minor** — Thm 6.8 Part 1: "directionally unbiased STE inside the basin" exact only at lattice points $P$.
11. **minor** — Thm 6.8 Part 3: segment-reversible scheme ambiguous (reversal within segments ⇒ δ_tol error, not "exact"); recomputation-factor formula non-standard/underived; norm identity exact only for commuting M, Γ; "≈ 9.2" FP32 constant vs 9.03–9.73.
12. **minor** — Revolve verification compares FP64(?) $1.58\times10^{-9}$ against FP32 reversal blowup 13.72 (mixed precision).
13. **minor** — Table 9: compute not matched (220 vs 520 epochs; cumulative?), "Max Angle Err" undefined, single run, $\eta_U$ unspecified, Stage Ia is direct per-token full-matrix supervision (6-probe with orthogonal $T_{\rm in},T_{\rm out}$).
14. **minor** — Remark 6.7: "equality only if $M_\theta\propto I$" — necessity unproven; equality trivial for $t-1\le1$.
15. **minor** — Thm 6.2 Part 2: "O(1) runaway drift" heuristic; R2 quotient singular at $x^*$ (nontrivial SO(d−1) stabilizer).
16. **minor** — Scope: $\mathcal M$ (6.1) omits $U^{\rm mem}$, although §3 says mem evolves during RELAX.
17. **cosmetic** — "$m=u^*M>0$" (missing $u$) in Thm 6.4; "$\gamma\,z/m(z)$" for $\gamma_z/m(z)$; softmax argument typeset "$E_{\rm env}\,t/\tau$"; "$\mathcal T_L/\mathcal T_R$ plateau" typeset as a fraction; "2,000/2,000" as "2, 000/2, 000"; Remark 6.7 expectation bracket in subscript; empty list items.
18. **missing citation (cosmetic/minor)** — the centered (symmetric) EP estimator with $O(\beta^2)$ bias is Laborieux et al. 2021; not cited in §6.1.

---------------------------------------------------------------------------------------------------

## 6. Notation glossary (my range)

| Symbol | Meaning |
|---|---|
| $\mathcal M$ | RELAX state manifold $\mathbb R^{V_\Omega d}\times\mathbb R^{|\mathcal E|}\times\prod_eSO(d_c)^{K_c}$ (6.1) |
| $x=(\phi,q,U)$ | state: matter field, gate logits, comp connections |
| $\langle\cdot,\cdot\rangle_x$ | bi-invariant Frobenius product metric (6.2) |
| $\Theta$ | slow parameter manifold (6.3): $q^{\rm base}_{z,\delta}$, $U^{{\rm base},(r)}_{z,\delta}$, $A_z\in{\rm Sym}(d)$, $\mathbb R^p$ |
| $\mathcal T$, $(z,\delta)$ | translation-equivariant edge templates (depth z, direction δ); $\mathcal E_{z,\delta}$ = edges sharing a template |
| $\mathcal Z$ | depth scales |
| ${\rm skew}(X),{\rm sym}(X)$ | $\tfrac12(X\mp X^T)$ |
| $B=\nabla_Uf$, $S={\rm sym}(U^TB)$ | ambient gradient; "ambient normal Weingarten tensor" |
| ${\rm grad}_U$, ${\rm Hess}_U$ | Riemannian gradient/Hessian on SO(d) (Prop 6.1) |
| $\mathcal G=SO(d)^V$ | local gauge group; $\mathcal O_{x^*}$ gauge orbit; ${\rm Stab}_{\mathcal G}(x^*)\cong SO(d-1)$ |
| $e_0$, $r_0$ | vacuum direction and Higgs radius ($\phi_i^*=r_0e_0$ in trivialized frame) |
| $\xi_i\in\mathfrak{so}(d)$ | infinitesimal gauge generators; $\Omega_{ij}=\xi_i-\xi_j$ |
| $F=E+\beta\mathcal L$ | nudged energy; $\beta$ nudging strength; $\mathcal L$ loss |
| $x^*_{\pm\beta}$, $x^*_0$ | nudged/free equilibria; $\Phi(\theta,\beta)$ reduced free energy |
| $\lambda_{\min}$, $L_2$ | lower Hessian bound of $E$; upper bound on $\|{\rm Hess}\mathcal L\|$ |
| $\mu_U^{\rm comp}(z)$, $c_U$ | anchor strength, anchor offset ($c_U>1$, default 1.1) |
| $M_e$, $W_e$, $\Psi_e^{(r)}$ | $U_e^TU^{\rm base}$; $c_UI+{\rm sym}(M_e)$; $\frac{\mu_U}2{\rm skew}(W_e^{-1}M_e)$ |
| $\lambda_{\rm gauge}$ | $\mu_U/(2(c_U+1))$ per-edge anchor curvature |
| $\tau(\theta)$, $\theta^*$ | single-plane restoring torque, peak angle $\arccos(-1/c_U)$ |
| $\mu_{w(z)}$, $\tilde w_e=\sigma(q_e)$ | KL-gate strength; gate conductance fraction |
| $(J_0,A_0)$ | sensory surface drive / anisotropy on $z=0$ (pins global rotations) |
| $M,\Gamma,G$ | mass, damping (SPD), gyroscopic skew operator; $\Omega_i^{\rm gyro}$ on-site, $\kappa_{ij}$ chiral flux |
| $H_\phi$ | φ-block of ${\rm Hess}_xF$ |
| $m,d,k,g$ | Rayleigh scalars $u^*Mu,u^*\Gamma u,u^*H_\phi u,-iu^*Gu$ |
| $\mu_\pm$ | fast cyclotron / slow guiding-center roots |
| $\tilde\gamma(z)=\gamma_z/m(z)$ | mass-normalized damping; ${\rm Pe}_{\rm gyro}$ (6.11) |
| $\tilde\kappa=\kappa_\perp/\sqrt{m_0m_1}$ | normalized vertical chirality |
| $\gamma_{\rm sig},\alpha_{\rm sig},c_{\rm sig},w_{ij}$ | sig damping, on-site stiffness, wave speed, conductances |
| $\gamma^*_{\rm sig}=2\sqrt{\alpha_{\rm sig}}$ | critical damping |
| $\varepsilon_{\rm ISI}$, $\Delta T_{\rm gap}$ | ISI tolerance, token spacing |
| $L_w$, $G_{\rm chiral}$ | scalar weighted Laplacian; skew chirality matrix $(\kappa_{ij})$ |
| $\omega_L^2,\omega_G$ | $c^2u^*L_wu$, $-iu^*G_{\rm chiral}u$ |
| $\mathcal P^{\rm sig}_{i\leftarrow0}$ | path-ordered parallel transport on the tree |
| $E_{\rm env}$, $c_v$ | quadrature-energy envelope; velocity weight |
| $w_{\rm peak}(t;\tau_{\rm latch})$, $\bar u$ | softmax peak weights; normalized readout direction |
| $\psi_{\rm kern}$, $e_{\rm in}$, $h(t)$ | input kernel, input direction, scalar waveform |
| $\rho:G\hookrightarrow SO(d_m)$ | faithful rep; for $S_5$: ${\rm diag}(P_\sigma,\det P_\sigma)$ |
| $R_\theta(x_t)$ | write-gate rotation for token $g_t$ |
| $T_{\rm in},T_{\rm out}$ | input/output probe frames in $SO(d_m)$ ("6-probe") |
| $\mathcal L_L$ | terminal loss over $L$ tokens |
| $\mathcal T_L,\mathcal T_R$ | twisted transfer superoperators (6.15); $\rho_{\rm mix}$ their max F→F norm |
| $A_{<t},A_{>t},B_{<t},B_{>t}$ | partial products of writes / of $\rho(g)$ |
| $M_\theta$ | $\mathbb E_g[\rho(g)^TR_\theta(g)]$ |
| $K(\hat a,\hat b),P(\hat a,\hat b)$ | $\hat a\hat b^T-\hat b\hat a^T$; $\hat a\hat a^T+\hat b\hat b^T$ |
| $\theta_f,\hat a_f,\hat b_f$ | Rodrigues factor angle and orthonormal plane |
| $\Phi_{\Delta t_{\rm snap}}$, $n_{\rm snap}$, $h$ | regeneration (snap) flow map; number of snap steps; step size |
| $B^+_{d_m}$ | signed permutation matrices with det +1 |
| $\theta_{\rm basin}=\pi/4$, $d_{\rm geo}$ | coordinate-plane basin radius; geodesic distance |
| $\mu_{\rm inf}$ | final μ_disc of the homotopy (8.0 in Table 9) |
| $\theta_{\rm write},\theta_{\rm ISI}$ | per-write angle error, ISI-induced angle deflection |
| $C,O,R_G,B,D$ | Strang sub-steps (connection, damping, Cayley gyro, kick, drift) |
| $\tilde G=M^{-1/2}GM^{-1/2}$, $\tilde v=M^{1/2}v$ | mass-weighted gyro operator / velocity |
| $T_{\rm rev}(\delta_{\rm tol})$, $\epsilon_{\rm mach}$ | reversal horizon, machine epsilon |
| $K_{\rm rev}$, $S$, $C$, $r$ | segment length, #segments, #checkpoints, recomputation factor |

---------------------------------------------------------------------------------------------------

## 7. Cross-references

* §3.2 Def. 3.3, (3.4)–(3.13), Table 2 — bundle, energies, dynamics, locked parameters; Thm 3.4 — zero-work gyroscopic coupling (used by Thm 6.3 Part 1, Thm 6.4).
* §3.3 Lemma (p. 14, item 2) — $B^+_{d_m}$ definition, isotropic Hessian $\mu_{\rm disc}I$; item 4 — non-trivial π₁ ⇒ flat holonomy moduli (relevant to Thm 6.2 hidden hypothesis).
* §3.4 Thm 3.14 (π/4 coordinate-plane basin; (3.26) closed-form contraction; Part 4 open problem (3.27)); (3.28) Rodrigues; Thm 3.15 (infinite-horizon non-accumulation, (3.29) regeneration time) — used by Thm 6.8 Part 2.
* §3.5 Thm 3.17 / Remark 3.18 — bimodal gyroscopic convergence and Péclet bound (Thm 6.4 Part 3 restates); Prop 3.20 — log-det anchor (Thm 6.2 R1 and (6.9) restate); Thm 3.21 — isotropic mem transport.
* §5 Thm 5.2 — $\rho(\sigma)={\rm diag}(P_\sigma,\det P_\sigma)$, Schmitt-peak-refractory latch, $\delta_{\rm write}=\delta_{\rm gate}+\delta_{\rm ISI}<\pi/4$ (Thm 6.8 Part 2 inference condition); Remark 5.16 — Gibbs invariance under $Gv$.
* §6.3 Thms 6.9–6.10 (finite-T multi-well R-GEP; uses (6.20)–(6.21) gyroscopic Langevin), §6.4 Thm 6.13 (volume-matched $4^z$ masses/dampings referenced by $\tilde\gamma(z)$), Thm 6.14.
* §7.1 ledger rows "6 (Thms 6.5, 6.6, 6.8)" and "6 (Thms 6.3, 6.10, 6.12)" (FP64) repeat the numbers above; §7.2 item 6 (velocity-space gyroscopic mixing, "+31.9% to 3.54×").
* Abstract items (iv) "Zero-Plateau End-to-End Write Trainability" and (v) "Scalable Local Riemannian Credit Assignment".
* Appendix C.1–C.7 (pp. 73–78) proofs; C.8 begins Thm 6.9 (reader H).
