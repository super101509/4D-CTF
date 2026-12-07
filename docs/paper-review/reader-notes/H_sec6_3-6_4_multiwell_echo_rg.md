> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader H — §6.3–6.4 (pp. 41–46) and Appendix C.8–C.12 (pp. 78–82)

Paper: *Four-Dimensional Cortical Tensor Fields* (4D-CTF v1.1), 82 pp.
Scope of this note: §6.3 "Low-Variance Multi-Well Learning and Physically Realizable Echo Periodic-Orbit EP" (p. 41 below Table 9 → p. 43), §6.4 "Gauge-Covariant Real-Space RG, Volume-Matched Multigrid, and Zero-Allreduce Online AG-MG" (p. 44 → p. 46, up to the start of §7), and the proofs C.8–C.12 (p. 78 bottom → p. 82).
Checklist items, in order: Theorem 6.9 (p41), Theorem 6.10 (p41–42), Remark 6.11 (p42), Table 10 (p42), Theorem 6.12 (p43), Theorem 6.13 (p44), Theorem 6.14 (p45), Table 11 (p46). No other numbered item starts in this range (the top of p. 41 is the tail of Table 9, which belongs to §6.2).

Context read for this note: p. 1 (abstract), pp. 9–11 (Def. 3.3, eqs. (3.2)–(3.13), Table 2), p. 13 (Thm 3.7, eq. (3.16)), p. 18 (Thm 3.19, eq. (3.33)), pp. 22–26 (§4.2: Thm 4.5–4.8, Remark 4.7, Table 4, Algorithm 2), pp. 35–40 (§6.1–6.2: Prop. 6.1, Thms 6.2–6.8), pp. 46–49 (Table 12, §7.2–7.3 Gates), p. 77 (C.6 tail).

**Rendering conventions (cosmetic):** every Typst-numbered list starts with an empty "1.", so the logical Part 1 of each theorem is printed as "2.", Part 2 as "3.", etc. I always use logical numbering (Part 1 = printed 2.). Fractions such as $\Theta(1/\log^2 L)$ are typeset as "$\Theta(\frac{1}{\log^2}L)$", $\Omega(1/|\beta|)$ as "$\Omega(\frac{1}{|}\beta|)$", and some superscripts in C.9–C.10 are mangled: "$(M^{-1}Gv)^{T(Mv)}$" means $(M^{-1}Gv)^T(Mv)$; "$\lambda^{T(\Gamma-G)}u$" means $\lambda^T(\Gamma-G)u$; "$\Phi_{\mathcal D}(T_p)^{T(RJ^{-T}_{\rm Lag})^{-1}}$" means $\Phi_{\mathcal D}(T_p)^T(RJ_{\rm Lag}^{-T})^{-1}$. In Table 10's footnote "$-\frac{2.034}{-}2.835$" means $\frac{-2.034}{-2.835}$.

---

## 0. Notation imported from §3 and §6.1 (needed to read this range)

* Dyadic pyramid $\mathcal K$ with $b_{\rm rg}=2$: layers $\mathcal V_z$, $z=0$ (base / sensory surface) … $Z-1$ (apex); each parent $P\in\mathcal V_{z+1}$ has a $2\times2$ child block $B_P=\mathrm{ch}(P)\subset\mathcal V_z$ (in 1D: 2 children).
* Three-sector fiber $\phi_i=(\phi_i^{\rm sig},\phi_i^{\rm mem},\phi_i^{\rm comp})$, $v_i=\dot\phi_i$; product gauge group $G_z=\mathrm{SO}(d_{\rm sig})\times \mathrm{SO}(d_m)^{K_m}\times\mathrm{SO}(d_c)^{K_c}$; head width $d_h\in\{4,6,8\}$ (benchmarks of §6.4 use $d_h=4$).
* Gated conductances (3.4): $w_e^{(s)}=w^{(s)}_{\min}+\Delta w^{(s)}\sigma(q_e^{(s)})$, $q_e\in\mathbb R$ (gate logits).
* Lyapunov functional (3.5): $\mathcal L=K(v)+E(\phi,w,U)$, $K=\tfrac12\sum_i\langle v_i,M_iv_i\rangle$, $M_i=\mathrm{blockdiag}(m_i^{(s)}I)$, $m_i^{\rm fast}=4^{z_i}\tau_0^2$, $m_i^{\rm slow}=4^{z_i}\tau_0^2e^{2\alpha_\tau z_i}$.
* Equations of motion (3.11)–(3.12): $\dot\phi=v$, $M\dot v=-\nabla_\phi E-\Gamma v+G(U)v+J$, $\dot q=-\eta_q\nabla_qE$, $\dot U=-\eta_U\,U\,\mathrm{skew}(U^T\nabla_UE)$.
* Gyroscopic operator (3.13): $(G(U)v)_i=\Omega_i^{\rm gyro}v_i+\sum_j\kappa_{ij}U_{ij}v_j$, $\Omega^{\rm gyro}$ skew, $\kappa_{ji}=-\kappa_{ij}$, $U_{ji}=U_{ij}^T$ ⇒ $G(U)^T=-G(U)$ (Thm 3.4).
* Riemannian structure on $\mathrm{SO}(d)$: $\langle U\Omega_1,U\Omega_2\rangle=\mathrm{tr}(\Omega_1^T\Omega_2)$, $\mathrm{grad}_Uf=U\,\mathrm{skew}(U^T\nabla_Uf)$, $\mathrm{skew}(X)=\tfrac12(X-X^T)$ (Prop. 6.1).
* State manifold (6.1): $\mathcal M=\mathbb R^{V_\Omega d}\times\mathbb R^{|\mathcal E|}\times\prod_e\mathrm{SO}(d_c)^{K_c}$, with points $x=(\phi,q,U)$; parameter manifold $\Theta$ (6.3) (templates, $\mathrm{SO}(d_c)$ base links, Sym($d$) blocks, $\mathbb R^p$).
* Deterministic centered R-GEP (Thm 6.3): with $F(x,\theta,\beta)=E(x,\theta)+\beta\mathcal L(x)$ and nudged minima $x^*_{\pm\beta}$, $\hat g_{\rm R\text{-}GEP}=[\mathrm{grad}_\theta E(x^*_{+\beta},\theta)-\mathrm{grad}_\theta E(x^*_{-\beta},\theta)]/(2\beta)=\mathrm{grad}_\theta\mathcal L(x_0^*)+O(\beta^2)$, $O(1)$ memory.
* $E^{\rm mem}_{\rm disc}(U)=\frac{\mu_{\rm disc}}4\sum(d_m-\sum_{ab}U_{ab}^4)$ (ℓ4 signed-permutation crystal; minima = $B_d^+$, signed permutation matrices of det $+1$); Revolve/Cayley adjoint (Thm 6.8).
* §4.2 critical operator (4.6): $A_0:=K_0+(\mu_{\rm crit}-\lambda_1)I$, $K_0=-\Delta_U$ (covariant Laplacian), $\lambda_1=\lambda_{\min}(K_0)$, $\mu_{\rm crit}=0.01$; π-flux dispersion (4.7): $\lambda_\pm(k_x,k_y)=4\mp2\sqrt{\cos^2k_x+\cos^2k_y}$, $\lambda_1=4-2\sqrt2\approx1.17157$, $2d_h$-fold degenerate (two magnetic valleys per colour), low band $\lambda_-(k)-\lambda_1\approx\frac{1}{\sqrt2}(k_x^2+k_y^2)$.

---

## 1. §6.3 — Low-variance multi-well learning and Echo periodic-orbit EP

### 1.0 Motivation and the estimator under attack (p. 41)

When the comp sector has non-convex multi-well landscapes (3-SAT clause cells $E^{(3)}_{\rm cell}$, Higgs bistability, multimodal futures), deterministic $T=0$ R-GEP cannot cross barriers. The paper therefore moves to a finite-temperature **Boltzmann objective**
$$\mathcal J_T(\theta):=\mathbb E_{x\sim p_\theta}[\mathcal L(x)],\qquad p_\theta(x)\propto\exp\!\big(-E(x;\theta)/T\big),$$
and first considers the paired finite-difference Langevin estimator
$$\hat g_{\rm FD}(\beta):=\frac1{2\beta}\Big(\mathrm{grad}_\theta E(X^{+\beta};\theta)-\mathrm{grad}_\theta E(X^{-\beta};\theta)\Big),$$
where $X^{\pm\beta}$ are Langevin chains whose stationary laws are the nudged Gibbs laws $p_{\pm\beta}\propto e^{-(E\pm\beta\mathcal L)/T}$. (The nudged laws are never written out in §6.3; they are implied by "paired ±β", by Thm 6.3's $F=E+\beta\mathcal L$, and by C.8's "marginal distributions $p_{+\beta}$ and $p_{-\beta}$".)
Why this matters: $\mathbb E[\hat g_{\rm FD}]=\frac{1}{2\beta}(\mathbb E_{+\beta}[\partial_\theta E]-\mathbb E_{-\beta}[\partial_\theta E])=-\frac1T\mathrm{Cov}(\partial_\theta E,\mathcal L)+O(\beta^2)=\mathrm{grad}_\theta\mathcal J_T+O(\beta^2)$ at equilibrium, so the estimator is consistent — the problem is its variance.

### 1.1 Theorem 6.9 — $\Omega(1/|\beta|)$ rare-split variance divergence and intrinsic SO(d) reflection bound (p. 41; proof C.8, pp. 78–79)

**(a) Statement.** Suppose $E(\cdot;\theta)$ on $\mathcal M$ has at least two macroscopic basins $\mathcal B_1,\mathcal B_2$ separated by a finite Kramers barrier $\Delta E_b$ (Kramers 1940), with parameter-gradient jump
$$\Delta g:=\big\|\mathrm{grad}_\theta E|_{\mathcal B_1}-\mathrm{grad}_\theta E|_{\mathcal B_2}\big\|_F>0$$
and free mixing time $T_{\rm mix}\propto\exp(\Delta E_b/T)$. For **any marginal-preserving coupling** of $(X_t^{+\beta},X_t^{-\beta})$ over horizon $T_{\rm sim}=\Theta(T_{\rm mix})$ whose endpoint basin-splitting probability satisfies
$$p_{\rm split}(\beta):=\mathbb P\big(X^{+\beta}\in\mathcal B_1,X^{-\beta}\in\mathcal B_2\ \text{or vice versa}\big)=c_{\rm split}|\beta|+O(\beta^2),\quad c_{\rm split}>0,$$
the single-pair estimator variance diverges:
$$\mathrm{Var}(\hat g_{\rm FD}(\beta))\ \ge\ \frac{p_{\rm split}(\beta)}{4\beta^2}(\Delta g)^2-O(1)=\frac{c_{\rm split}(\Delta g)^2}{4|\beta|}-O(1)\ \xrightarrow{\beta\to0}\ +\infty. \tag{6.19}$$

**(b) Meaning / role.** With small nudges the two chains almost always end in the same basin, but with probability $\propto|\beta|$ they end in different basins; such a pair contributes an $O(1)$ numerator divided by $2\beta$. These rare events carry the whole basin-reweighting gradient (O(1) contribution to the mean) but contribute $O(|\beta|\cdot\beta^{-2})=O(1/|\beta|)$ to the second moment. Reducing $\beta$ to shrink the $O(\beta^2)$ bias therefore blows up the variance. This is the "Kramers barrier-split variance wall" that motivates removing the $1/(2\beta)$ division altogether (Thm 6.10).

**Main-text proof sketch (p. 41)** — the rare-split heuristic above, plus: holds "for Common Random Numbers (CRN) and for Riemannian reflection couplings alike (Kendall 1986; Cranston 1991; Wang 2014; Eberle 2016; Eberle–Guillin–Zimmer 2019)". On bi-invariant SO(d) the paper asserts that parallel transport along the minimal geodesic $\gamma(s)=U^+\exp(s\Omega)$, $\Omega=\log((U^+)^TU^-)$, "is the identity in left-invariant coordinates $\{E_a\}$", giving the explicit Kendall–Cranston reflection rule
$$dW_t^-=(I-2e_{\rm geo}e_{\rm geo}^T)\,dW_t^+\quad\text{outside the synchronous ball }r_{\rm sync},\qquad e_{{\rm geo},a}=\mathrm{tr}\frac{\Omega^TE_a}{\|\Omega\|_F}.$$
Verification: frustrated two-well SO(4) link ($\mu_{\rm disc}=3.2$, $T=0.70$, $\beta=0.005$, 30 trials; Table 10): reflection cuts separated pairs by 33 % ($\tfrac{1.2}{40}\to\tfrac{0.8}{40}$) yet StdDev stays 2.1340 (0.9× variance reduction vs CRN). "Eliminating this divergence therefore requires removing the $\frac1{2\beta}$ division altogether."

**(c) Appendix proof C.8, step by step.**
1. Partition the outcome space at $T_{\rm sim}$ into $E_{+1}:=\{X^{+\beta}\in\mathcal B_1,X^{-\beta}\in\mathcal B_2\}$, $E_{-1}:=\{X^{+\beta}\in\mathcal B_2,X^{-\beta}\in\mathcal B_1\}$, $E_0:=(E_{+1}\cup E_{-1})^c$; $p_\pm:=\mathbb P(E_{\pm1})$, $p_{\rm split}=p_++p_-=c_{\rm split}|\beta|+O(\beta^2)$.
2. On $E_{\pm1}$ the numerator satisfies $\|\mathrm{grad}_\theta E(X^{+\beta})-\mathrm{grad}_\theta E(X^{-\beta})\|_F=\Delta g+O(\beta)$ "uniformly up to bounded intra-basin fluctuations", hence $\|\hat g_{\rm FD}\|_F^2\ge\frac{(\Delta g)^2}{4\beta^2}-O(1/|\beta|)$ there.
3. Unconditional expectation of the squared norm (no cancellation between $E_{+1}$ and $E_{-1}$; $E_0$ contribution $\ge0$ dropped): $\mathbb E\|\hat g\|_F^2\ge(p_++p_-)\big(\frac{(\Delta g)^2}{4\beta^2}-O(1/|\beta|)\big)=\frac{p_{\rm split}}{4\beta^2}(\Delta g)^2-O(1)$.
4. Marginal preservation ⇒ $\mathbb E[\hat g_{\rm FD}]=\mathrm{grad}_\theta\mathcal J_T+O(\beta^2)$, bounded; subtract $\|\mathbb E\hat g\|^2=O(1)$ to get (6.19), with $\mathrm{Var}:=\mathbb E\|\hat g\|_F^2-\|\mathbb E\hat g\|_F^2$ (trace of covariance).

**(d) Rigor assessment.** *Sketch-level but essentially sound; one hand-waved step; hypothesis can be strengthened.*
* The core inequality is elementary ($\mathrm{Var}\ge\mathbb P(A)\,\mathbb E[\|\hat g\|^2\mid A]-\|\mathbb E\hat g\|^2$).
* Gap in step 2: at $T>0$ the within-basin fluctuation of $\mathrm{grad}_\theta E$ is $O(1)$ (thermal), not $O(\beta)$; with an $O(1)$ deviation the stated $O(1/|\beta|)$ correction would be $O(1/\beta^2)$ and could cancel the leading term. Moreover $\Delta g$ is defined as if $\mathrm{grad}_\theta E$ were constant on each basin. Easy repair: define $\Delta g$ as the norm of the conditional-mean jump and use Jensen, $\mathbb E[\|\text{num}\|^2\mid E_{\pm1}]\ge\|\mathbb E[\text{num}\mid E_{\pm1}]\|^2$.
* The assumption $p_{\rm split}=c_{\rm split}|\beta|+O(\beta^2)$ need not be assumed as a lower bound: by the **coupling inequality**, any coupling with marginals $p_{\pm\beta}$ has $p_{\rm split}\ge|P_{+\beta}(\mathcal B_1)-P_{-\beta}(\mathcal B_1)|=2|\beta|\,|\partial_\beta P_\beta(\mathcal B_1)|+O(\beta^3)$, and (two basins, equilibrium) $\partial_\beta P_\beta(\mathcal B_1)=-\frac1T P(\mathcal B_1)P(\mathcal B_2)\big(\mathbb E[\mathcal L|\mathcal B_1]-\mathbb E[\mathcal L|\mathcal B_2]\big)$. So whenever basins have different mean loss, **every** marginal-preserving coupling (CRN, reflection, even maximal) obeys the $\Omega(1/|\beta|)$ wall. This is a stronger and cleaner version of what the paper claims (and explains why Kendall–Cranston only changes the constant).
* The claim that Levi-Civita parallel transport on bi-invariant SO(d) is "the identity in left-invariant coordinates" is false for $d\ge3$: with $\nabla_XY=\frac12[X,Y]$ the transport of a left-trivialised vector along $U\exp(s\Omega)$ is $\mathrm{Ad}_{\exp(-s\Omega/2)}$. It fixes the reflection axis $\Omega$, and any orthogonal map of Brownian increments preserves the marginal law (Lévy), so the described coupling is still a valid marginal-preserving "mirror" coupling — just not literally Kendall–Cranston. Harmless for the theorem.
* "Intrinsic SO(d) Reflection Bound" in the title has no separate quantitative statement; it just means reflection couplings are covered.
* $\mathbb E\hat g=\mathrm{grad}\mathcal J_T+O(\beta^2)$ needs equilibrated chains; $T_{\rm sim}=\Theta(T_{\rm mix})$ gives only approximate equilibration (and $T_{\rm mix}\propto e^{\Delta E_b/T}$ is the Eyring–Kramers/Arrhenius law, a standard result).
* The verification uses a single $\beta$ and so cannot test the $1/|\beta|$ rate. My own toy check (Section 4 below) does: on a 1D double well with CRN, $\mathrm{Var}\cdot|\beta|\approx1.6$–1.9 is constant over $\beta\in[0.005,0.08]$ and $p_{\rm split}/|\beta|\approx2.2$–2.6.

**(e) Numerical evidence.** Table 10 rows 1–2 (below) and the 33 % split reduction quoted above.

### 1.2 Bridge paragraph (p. 41)

"Building upon recent Euclidean thermodynamic and flow-based EP formulations (Wang & Du 2025 [Equilibrium Matching]; Gower 2026 [FlowEqProp]; De 2026 [Symmetric EP for thermodynamic diffusion]), we extend zero-β score-covariance learning and Rao–Blackwellization to the curved gyroscopic product manifold $\mathcal M=\mathbb R^{V_\Omega d}\times\mathbb R^{|\mathcal E|}\times\mathrm{SO}(d_c)^{K_c}$."

### 1.3 Theorem 6.10 — Gibbs invariance and two-regime variance-reduced stochastic R-GEP (pp. 41–42; proof C.9, p. 79)

**(a) Statement.** Underdamped gyroscopic Riemannian Langevin SDE on $T\mathcal M_\phi\times\mathcal M_{q,U}$ at temperature $T>0$:
$$d\phi=v\,dt,\qquad M\,dv=\big(-\nabla_\phi E-\Gamma v+G(U)v\big)dt+\sqrt{2T\Gamma}\,dW_\phi, \tag{6.20}$$
$$dq=-\eta_q\nabla_qE\,dt+\sqrt{2T\eta_q}\,dW_q,\qquad U^{-1}dU=-\eta_U\,\mathrm{skew}(U^T\nabla_UE)\,dt+\sqrt{2T\eta_U}\,dW_{\mathfrak{so}(d_c)}, \tag{6.21}$$
Stratonovich on $\mathrm{SO}(d_c)$; $M,\Gamma$ symmetric positive definite; $G(U)=-G(U)^T$ arbitrary.
* **Part 1 (Exact product Gibbs invariance).** $p_\theta(\phi,v,q,U)\propto\exp\!\big(-\frac1T[\frac12v^TMv+E(\phi,q,U;\theta)]\big)$ (w.r.t. Lebesgue × Haar) is an exact stationary solution of the Fokker–Planck equation, identically independent of $G(U)$.
* **Part 2 (Regime A: moderate-T Boltzmann risk — single-phase score-covariance R-GEP).** For any differentiable bounded loss $\mathcal L$,
$$\mathrm{grad}_\theta\mathcal J_{T}(\theta)=-\frac1T\,\mathrm{Cov}_{p_\theta}\big(\mathcal L(x),\mathrm{grad}_\theta E(x;\theta)\big)\in T_\theta\Theta, \tag{6.22}$$
requiring a single free Gibbs phase, zero β-nudging, no $1/|\beta|$ split divergence, and a strictly local three-factor update (global scalar broadcast $-\frac{\mathcal L-\bar{\mathcal L}}{T}$ multiplying local $\mathrm{grad}_\theta E_{\rm loc}$).
* **Part 3 (Regime B: low-T sharp MAP mixture risk — Rao–Blackwellized hybrid R-GEP).** For the quenched basin-mixture objective $\mathcal J_{\rm MAP}(\theta):=\sum_k\pi_k(\theta)\mathcal L(x_k^*(\theta))$ ($x_k^*$ = deterministic local minimum of basin $\mathcal B_k$, $\pi_k\propto Z_ke^{-E(x_k^*;\theta)/T}$), quenching each free-phase sample $x\mapsto x_k^*$ and applying deterministic centered R-GEP (Thm 6.3) at $x_k^*$ gives
$$\mathrm{grad}_\theta\mathcal J_{\rm MAP}(\theta)=\mathbb E_\pi\big[\mathrm{grad}^{\rm det\text{-}RGEP}_\theta\mathcal L(x_k^*)\big]-\frac1T\mathrm{Cov}_\pi\big(\mathcal L(x_k^*),\mathrm{grad}_\theta E(x_k^*;\theta)\big)+O(T_{\rm ent}), \tag{6.23}$$
where the basin-Hessian entropy correction $O(T_{\rm ent})$ vanishes identically across symmetry-equivalent discrete wells (e.g. $B_d^+$).

**(b) Meaning / role.** Part 1: the gyroscopic (Lorentz-type) force $G(U)v$ does no work and does not change the equilibrium, so finite-temperature sampling with the full chiral architecture targets exactly the Boltzmann law. Part 2: the gradient of the Boltzmann risk is a covariance under the *free* phase — no nudged phase, no $\beta$, hence no rare-split blow-up; it is implementable as a three-factor rule (global reward-like scalar × local eligibility $\mathrm{grad}_\theta E_{\rm loc}$). Part 3: at low $T$, condition on basins: inside each basin use the deterministic (low-variance) R-GEP gradient, and across basins use the covariance term (Rao–Blackwellisation: replace samples by their basin minima).

**Proof sketch (main text, p. 42):** Part 1 verifies $\nabla_v\cdot(M^{-1}Gvp_\theta)=\mathrm{tr}(M^{-1}G)p_\theta-\frac1T(v^TGv)p_\theta\equiv0$; Part 2 differentiates $Z(\theta)^{-1}\int\mathcal Le^{-E/T}d\mu$; Part 3 applies the product rule to $\sum_k\pi_k\mathcal L(x_k^*)$.

**(c) Appendix proof C.9.**
* Part 1: target density on $T\mathcal M_\phi\times\mathcal M_{q,U}$ (Lebesgue on $(\phi,v,q)$ × bi-invariant Haar on $\mathrm{SO}(d_c)^{K_c|\mathcal E|}$), $p_\theta=Z^{-1}e^{-H/T}$, $H=\frac12v^TMv+E$. The FP operator splits into four pieces (printed as five bullets because of the list glitch):
  1. Hamiltonian drift $(v,-M^{-1}\nabla_\phi E)$: $\nabla_\phi\cdot(vp)+\nabla_v\cdot(-M^{-1}\nabla_\phi E\,p)=-\frac1T\big(v^T\nabla_\phi E-(\nabla_\phi E)^TM^{-1}Mv\big)p\equiv0$.
  2. Velocity OU fluctuation–dissipation: $\nabla_v\cdot(M^{-1}\Gamma vp+TM^{-1}\Gamma M^{-1}\nabla_vp)=\nabla_v\cdot(M^{-1}\Gamma vp-M^{-1}\Gamma vp)\equiv0$ (uses $\nabla_vp=-\frac1TMvp$; the noise $M^{-1}\sqrt{2T\Gamma}\,dW$ has diffusion matrix $TM^{-1}\Gamma M^{-1}$ — consistent).
  3. Overdamped $(q,U)$: $\nabla_q\cdot(\eta_q\nabla_qE\,p+T\eta_q\nabla_qp)\equiv0$; on compact $\mathrm{SO}(d_c)$ with bi-invariant metric the Stratonovich Brownian generator is $\frac12\Delta_{\mathrm{SO}(d_c)}$, self-adjoint w.r.t. Haar, so $\mathrm{div}(\eta_U\mathrm{grad}_UE\,p+T\eta_U\mathrm{grad}_Up)\equiv0$.
  4. Gyroscopic drift $(0,M^{-1}G(U)v,0,0)$: $-\nabla_v\cdot(M^{-1}Gvp)=-\mathrm{tr}(M^{-1}G)p-(M^{-1}Gv)^T\nabla_vp$; $\mathrm{tr}(M^{-1}G)=\mathrm{tr}((M^{-1}G)^T)=-\mathrm{tr}(GM^{-1})=-\mathrm{tr}(M^{-1}G)\Rightarrow0$; $(M^{-1}Gv)^T(Mv)=v^TG^Tv=0$. Sum: $\mathcal L^*_{\rm FP}p_\theta\equiv0$ for every skew $G(U)$.
* Part 2: marginal $p_\theta(x)=Z^{-1}e^{-E(x;\theta)/T}$ on $\mathcal M$ (the Gaussian $v$ factor is θ-independent). $\mathrm{grad}_\theta\ln Z=-\frac1T\mathbb E_{p_\theta}[\mathrm{grad}_\theta E]$ ⇒ $\mathrm{grad}_\theta\ln p_\theta=-\frac1T(\mathrm{grad}_\theta E-\mathbb E[\mathrm{grad}_\theta E])$; differentiating $\mathcal J_T=\int\mathcal Lp_\theta d\mu$ under the integral gives $\mathbb E[\mathcal L\,\mathrm{grad}\ln p]=-\frac1T\mathrm{Cov}(\mathcal L,\mathrm{grad}_\theta E)$.
* Part 3: Laplace expansion around non-degenerate minima: $\pi_k\propto Z_ke^{-E(x_k^*;\theta)/T}$, $Z_k=(2\pi T)^{\dim\mathcal M/2}(\det\mathrm{Hess}_xE(x_k^*;\theta))^{-1/2}$. Envelope theorem ($\mathrm{grad}_xE(x_k^*)=0$): $\mathrm{grad}_\theta(E(x_k^*(\theta);\theta))=\mathrm{grad}_\theta E(x_k^*;\theta)$. Hence
  $\mathrm{grad}_\theta\ln\pi_k=-\frac1T\big(\mathrm{grad}_\theta E(x_k^*)-\mathbb E_\pi[\mathrm{grad}_\theta E(x^*)]\big)-\frac12\big(\mathrm{grad}_\theta\ln\det\mathrm{Hess}_k-\mathbb E_\pi[\mathrm{grad}_\theta\ln\det\mathrm{Hess}]\big)$.
  Product rule on $\sum_k\pi_k\mathcal L(x_k^*(\theta))$ + Thm 6.3 for $\mathrm{grad}_\theta\mathcal L(x_k^*(\theta))$ ⇒ (6.23); the second bracket is the "$O(T_{\rm ent})$ curvature-entropy term", which vanishes "whenever all populated basins share identical Hessian determinant (as across $B_d^+$)".

**(d) Rigor assessment.**
* Part 1 — *complete and standard*: invariance of the Gibbs measure under Langevin dynamics plus a Gibbs-divergence-free non-reversible drift (magnetic/Lorentz Langevin; cf. Hwang–Hwang-Ma–Sheu 2005, Rey-Bellet–Spiliopoulos 2015). Only stationarity is claimed (not uniqueness/ergodicity), correctly. Caveats: (i) **normalisability** — on the stated $\mathcal M$ the gate logits $q\in\mathbb R^{|\mathcal E|}$ enter $E$ only through $\sigma(q)$ (bounded strain weights and the bounded binary-KL gate (3.10)), so $e^{-E/T}$ is not integrable in $q$: $p_\theta$ is an improper (infinite) invariant measure and $Z(\theta)=\infty$ unless $q$ is confined or treated as a parameter. This is a hidden assumption, and Part 2 needs $Z<\infty$. (ii) The normalisation of $dW_{\mathfrak{so}(d_c)}$ must match the Frobenius metric (orthonormal basis $(e_ae_b^T-e_be_a^T)/\sqrt2$); otherwise the stationary temperature of the $U$-block is off by a factor 2. Not specified. (iii) The proof sketch's "$-\frac1T(v^TGv)p$" term is identically zero for skew $G$ — fine.
* Part 2 — *complete; standard result*: the score-function / likelihood-ratio identity for Gibbs families (Boltzmann-machine learning rule, Ackley–Hinton–Sejnowski 1985; REINFORCE, Williams 1992). Needs $Z<\infty$, exchange of derivative and integral, a θ-independent mass $M$ (unstated), and $\mathcal L$ not explicitly θ-dependent. It removes the $\beta$-variance wall, **not** the sampling problem: you still need equilibrium samples across barriers ($T_{\rm mix}\propto e^{\Delta E_b/T}$), and the estimator's variance carries a $1/T^2$ prefactor and an effective sample size $n/\tau_{\rm int}$. "Unbiased" holds for the population identity; a sample covariance with an estimated baseline $\bar{\mathcal L}$ has $O(1/n)$ bias.
* Part 3 — *correct derivation of the gradient of a Laplace-approximated mixture*, but: (i) $\mathcal J_{\rm MAP}\ne\mathcal J_T$ (different target), so Regime B is biased w.r.t. the finite-T risk by design (Table 10 row 4); (ii) "$O(T_{\rm ent})$" is a misnomer: the dropped term $-\frac12\mathrm{Cov}_\pi(\mathcal L,\mathrm{grad}_\theta\ln\det\mathrm{Hess})$ is $O(1)$ in $T$ (it is only $O(T)$ *relative* to the $1/T$ covariance term); (iii) for it to vanish, $\mathrm{grad}_\theta\ln\det\mathrm{Hess}_k$ must be equal across basins (e.g. the symmetry holds for all θ); equal determinants at the current θ are not enough; (iv) the sampler estimates basin frequencies (true finite-T occupancies), not the Laplace weights $\pi_k$ — an $O(T)$ mismatch; (v) the Laplace formula needs non-degenerate Hessians, so the gauge zero modes of Thm 6.2 must be lifted (anchor R1) or quotiented out (R2).

**(e) Numerical evidence.** Table 10 rows 3–4: the score-covariance estimator has mean −2.0075 vs truth −2.03357 (bias +0.0261), StdDev 0.0865, 568.6× variance reduction vs CRN. The Rao–Blackwellised estimator has mean −2.8925, matching the zero-T Laplace target −2.835, with 16.2× variance reduction.

### 1.4 Remark 6.11 — v1.1 precision refinement on velocity-space gyroscopic mixing and high-N baselines (p. 42)

**Content.** "In strict alignment with Section 5" (presumably §5's Ramsauer/FDM material), the role of the skew forcing $G(U)v$ in (6.20) is clarified:
1. Divergence-free irreversible currents can reduce asymptotic ergodic variance (Hwang–Hwang-Ma–Sheu 2005; Rey-Bellet–Spiliopoulos 2015).
2. However, pure **velocity-space** Lorentz forcing $Gv$ does **not** unconditionally accelerate bare "1D Kramers barrier escape" under homogeneous damping, because cyclotron deflection competes with barrier-normal momentum (consistent with Thm 6.4, whose eq. (6.10) gives guiding-centre slowing $\mathrm{Re}(\mu_-)=-\frac{kd}{g^2+d^2}+O(g^{-4})$ as $|g|\to\infty$).
3. Genuine irreversible acceleration of barrier crossing needs either position-space divergence-free circulation $\dot\phi=\dots+J_{\rm curl}\nabla_\phi E$ (Hwang et al. 2005; Rey-Bellet–Spiliopoulos 2015), or stratified-$\tilde\gamma(z)$ vertical energy siphoning across the RG pyramid (Thm 6.4 Part 4).
4. At large size $N\gg10^4$ with $\mathcal L=\sum_i\ell_i$ aggregating spatially distant local losses, (6.22) must be paired with spatially localised control variates (cf. De 2026) so that the variance stays $O(1)$ rather than $O(N)$. This is also §7.3 Gate B, which phrases it as "$O(\sqrt N)$ unrelated spatial noise", i.e. the standard-deviation version of the same statement.

**Assessment.** A qualitative remark with no proof. It is consistent with known physics: in the overdamped limit a magnetic field reduces the effective mobility $\gamma/(\gamma^2+b^2)$, and Hwang et al. show that adding an antisymmetric drift to *overdamped* Langevin cannot slow, and typically speeds up, convergence. One wording issue: a $1\times1$ skew matrix is zero, so "1D Kramers escape" with $Gv$ must mean a 1D reaction coordinate embedded in ≥2D. Point 4 is the well-known $O(N)$ variance scaling of global-reward (REINFORCE-type) estimators. It is an honest limitation of (6.22), and the paper does not quantify the localized control variates.

### 1.5 Table 10 — controlled multi-well variance benchmark (p. 42), reproduced in full

Caption: frustrated two-well SO(4) system ($\mu_{\rm disc}=3.2$, $T=0.70$, $\beta=0.005$, 30 independent trials, matched chain budget; equilibrated Boltzmann truth $-2.03357$ at 54.4 % $P_1$ occupancy; zero-$T$ Laplace mixture analytic target $-2.835$).

| Stochastic R-GEP estimator | Mean | Bias vs. finite-T | StdDev | Var. reduction vs. CRN |
|---|---|---|---|---|
| 1. Naive CRN Langevin R-GEP ($\tfrac{1.2}{40}$ splits) | −2.6350 | −0.6014 | 2.0623 | 1.0× |
| 2. SO(4) Kendall–Cranston Refl. ($\tfrac{0.8}{40}$ splits) | −2.5819 | −0.5483 | 2.1340 | 0.9× |
| **3. Single-Phase Score-Cov R-GEP (Regime A)** | **−2.0075** | **+0.0261** | **0.0865** | **568.6×** |
| **4. Rao–Blackwellized Hybrid R-GEP (Regime B)** | −2.8925† | −0.8589† | 0.5125 | 16.2× |

† "Matches the exact zero-T Laplace mixture target $-2.835=-\frac{8}{0.70}\times0.544\times0.456$; the ratio $\frac{-2.034}{-2.835}\approx0.72$ equals the exact intra-well thermal broadening factor $\mathbb E[U_{00}\mid P_1]^2$."

**My arithmetic checks.**
* Bias column = Mean − (−2.03357): −0.60143, −0.54833, +0.02607, −0.85893 ✓.
* Var. reduction = (2.0623/StdDev)²: 1.0, 0.934, 568.4 (paper 568.6, a StdDev-rounding effect), 16.19 ✓.
* Footnote: $8/0.70\times0.544\times0.456=2.835$ ✓, i.e. the zero-T target is the pure two-point covariance term $-\frac1T\pi_1\pi_2\,\Delta\mathcal L\,\Delta g$ with $\Delta\mathcal L\,\Delta g=8$ (so $\mathbb E_\pi[\mathrm{grad}^{\rm det}]=0$, wells not moving with θ). $2.034/2.835=0.7175$ ✓.
* Statistical significance (30 trials, SE = StdDev/√30): row 1 SE 0.377 → bias 1.60 SE; row 2 SE 0.390 → 1.41 SE; row 3 SE 0.0158 → 1.65 SE; row 4 vs the zero-T target: SE 0.0936 → 0.61 SE. **Rows 1–2's "bias" is not statistically significant.** The CRN/K–C means are consistent with an unbiased but very noisy estimator, which is exactly what Thm 6.9 predicts.
* With 30 samples of a heavy-tailed (Poisson-split) estimator, the StdDev values themselves are uncertain by ≳13 %. So "0.9×" (rows 1 vs 2) is within noise, while 568.6× and 16.2× are robust.
* What the table cannot show: the $1/|\beta|$ scaling (single β); the frustrated two-well SO(4) model (form of $\mathcal L$, $\theta$, the "frustration") is not specified enough to reproduce; "1.2/40 splits" is not defined (per 40 chain pairs per trial?); "matched chain budget" is not quantified; the footnote's "exact" broadening factor cannot be checked. Row 4 targets $\mathcal J_{\rm MAP}$, so its "variance reduction vs CRN" compares estimators of different targets.

### 1.6 Theorem 6.12 — forward-time isospectral Echo periodic-orbit EP and three-regime realizability (p. 43; proof C.10, p. 80)

**Lead-in (p. 43).** For sustained frequency-division-multiplexed (FDM) periodic orbits $x_0^*(t+T_p)=x_0^*(t)$ driven by a $T_p$-periodic cortical pacemaker $J(t)$ ("or phase-locked Rayleigh–Higgs cycle"), with period-averaged objective $\bar{\mathcal L}[x_0^*]:=\frac1{T_p}\int_0^{T_p}\mathcal L(x_0^*(t),y_{\rm tgt}(t))\,dt$, the paper proves exact forward-time periodic-orbit learning and addresses its hardware realizability.

**(a) Statement.** Let $x_0^*(t)$ be a $T_p$-periodic solution of
$$M\ddot x+(\Gamma-G)\dot x+\nabla_xE(x;\theta)=J(t),\qquad M,\Gamma\succ0,\ G=-G^T,$$
that is linearly orbitally asymptotically stable (all Floquet multipliers $|\rho_k|<1$). Let $\mathcal D:=M\partial_t^2+(\Gamma-G)\partial_t+H(x_0^*(t))$ be the linearised periodic operator ($H=\mathrm{Hess}_xE$).
* **Part 1 (Exact periodic formal adjoint).** Under periodic BCs on $[0,T_p]$: $(-G\partial_t)^*=-G\partial_t$ (self-adjoint), $(+\Gamma\partial_t)^*=-\Gamma\partial_t$ (skew-adjoint), so
$$\mathcal D^\dagger=M\partial_t^2-(\Gamma+G)\partial_t+H(x_0^*(t))=\mathcal D_0-\Gamma\partial_t,\qquad \mathcal D_0:=M\partial_t^2-G\partial_t+H(x_0^*(t))=\mathcal D_0^\dagger. \tag{6.24}$$
In the conservative gyroscopic limit ($\Gamma=0$, $G\neq0$), $\mathcal D^\dagger\equiv\mathcal D$ and standard centered period-averaged EP is exact in $O(1)$ memory.
* **Part 2 (Strictly passive open-loop Echo PO-EP and exact isospectral stability).** For $\Gamma>0$ define $x_{\rm rev}(t):=x_0^*(T_p-t)$ and the **Echo System** with flipped passive chirality $G\to-G$, strictly positive passive damping $+\Gamma\dot x_{\rm echo}$, and a pre-recorded open-loop feedforward drive
$$J_{\rm echo}(t):=J(T_p-t)+2\Gamma\dot x_{\rm rev}(t). \tag{6.25}$$
Since $2\Gamma\dot x_{\rm rev}$ is a pre-recorded waveform rather than velocity feedback, no unstable negative-resistance circuit is required. The linearised Echo operator $\mathcal D_{\rm echo}=M\partial_t^2+(\Gamma+G)\partial_t+H(x_0^*(T_p-t))$ equals the time-reversed adjoint $\widetilde{\mathcal D^\dagger}$. Hence centered nudging of the Echo System with $\pm\beta\mathcal L(x_{\rm echo},y_{\rm tgt}(T_p-t))$ recovers the exact Floquet gradient $\mathrm{grad}_\theta\bar{\mathcal L}[x_0^*]$ with $O(1)$ memory in $T_{\rm settle}$ and $O(T_pV_\Omega d)$ storage across one short cycle. With the constant invertible Lagrange–Concomitant pairing matrix and the velocity-reversal involution
$$J_{\rm Lag}:=\begin{pmatrix}\Gamma-G&M\\-M&0\end{pmatrix},\qquad R:=\begin{pmatrix}I_n&0\\0&-I_n\end{pmatrix}, \tag{6.26}$$
the Echo monodromy satisfies the exact similarity identity
$$\Phi_{\mathcal D_{\rm echo}}(T_p)=(RJ_{\rm Lag}^{-T})\,\Phi_{\mathcal D}(T_p)^T\,(RJ_{\rm Lag}^{-T})^{-1}. \tag{6.27}$$
So $x_{\rm rev}$ has exactly the Floquet spectrum $\{\rho_k\}$ of $x_0^*$ (with algebraic multiplicities) and is unconditionally forward-time asymptotically stable.
* **Part 3 (High-Q asymptotic passive bias law).** With $Q:=\omega_0m/\gamma$, $\omega_0=2\pi/T_p$, omitting the echo replay (naive passive period-averaged EP, i.e. nudging the forward system) incurs $(\mathcal D^\dagger)^{-1}-\mathcal D^{-1}=2\mathcal D_0^{-1}(\Gamma\partial_t)\mathcal D_0^{-1}+O(Q^{-2})$, so
$$\mathrm{RelErr}_{\rm naive}(Q):=\frac{\|\hat g_{\rm naive}-\mathrm{grad}_\theta\bar{\mathcal L}\|_2}{\|\mathrm{grad}_\theta\bar{\mathcal L}\|_2}=\frac{C_{\rm PO}}{Q}+O(Q^{-2})\quad(Q\to\infty). \tag{6.28}$$

**(b) Meaning / role.** For oscillatory (pacemaker-driven) computation, the EP "nudge-and-measure" trick gives the gradient only if the linearised operator is self-adjoint. Damping breaks self-adjointness: the true adjoint $\mathcal D^\dagger$ is the forward operator with damping reversed, which is unstable forward in time. The Echo construction runs the adjoint *backwards in time* on physical hardware, where it becomes a passively damped, stable system with flipped gyroscopic chirality. The energy lost to damping is resupplied by an open-loop recorded drive $2\Gamma\dot x_{\rm rev}$. Part 3 gives a decision rule: very high-Q resonators can skip the echo (bias $\propto1/Q$), moderate-Q hardware uses the open-loop echo, and otherwise one falls back to digital checkpointing (Revolve, Thm 6.8). Hence "three-regime realizability".

**Proof sketch (main text).** Differentiate the Lagrange–Concomitant bilinear form $w(t)^TJ_{\rm Lag}y(t)$ for $y$ solving $\mathcal Du=0$ and $w$ solving $\mathcal D^\dagger\lambda=0$ → identically zero ⇒ $\Phi_{\mathcal D^\dagger}(T_p)^TJ_{\rm Lag}\Phi_{\mathcal D}(T_p)=J_{\rm Lag}$; conjugate by $R$ under $s=T_p-t$ ⇒ (6.27).

**(c) Appendix proof C.10, step by step.**
1. *Periodic adjoint:* for smooth $T_p$-periodic $u,\lambda$, integration by parts (no boundary terms) gives $\int\lambda^TA\dot u=-\int\dot\lambda^TAu$, i.e. $(A\partial_t)^*=-A^T\partial_t$. With $M^T=M$, $\Gamma^T=\Gamma$, $G^T=-G$, $H^T=H$: $(\Gamma\partial_t)^*=-\Gamma\partial_t$, $(-G\partial_t)^*=-G\partial_t$ ⇒ (6.24). For $\Gamma=0$: $\mathcal D^\dagger=\mathcal D$, so the nudged linear response $\partial_\beta x^*|_0$ solves $\mathcal D(\partial_\beta x^*|_0)=-\nabla_x\mathcal L=\mathcal D^\dagger\lambda$ ⇒ $\lambda=\partial_\beta x^*|_0$ (exact centered PO-EP, $O(1)$ memory).
2. *Echo orbit:* $\dot x_{\rm rev}(t)=-\dot x_0^*(T_p-t)$, $\ddot x_{\rm rev}=\ddot x_0^*(T_p-t)$, so $M\ddot x_{\rm rev}+(\Gamma+G)\dot x_{\rm rev}+\nabla E(x_{\rm rev})=[M\ddot x_0^*+(\Gamma-G)\dot x_0^*+\nabla E(x_0^*)]_{T_p-t}-2\Gamma\dot x_0^*(T_p-t)=J(T_p-t)+2\Gamma\dot x_{\rm rev}(t)=J_{\rm echo}(t)$: $x_{\rm rev}$ is an exact free ($\beta=0$) periodic orbit of the Echo system.
3. *Gradient identity:* linearising the $\pm\beta$-nudged Echo ODE gives $\mathcal D_{\rm echo}\tilde\lambda=-\nabla_x\mathcal L(x_{\rm rev}(t),y_{\rm tgt}(T_p-t))$, $\tilde\lambda:=\partial_\beta x^*_{\rm echo,\beta}|_0$. The substitution $s=T_p-t$ maps this to $\mathcal D^\dagger\lambda(s)=-\nabla_x\mathcal L(x_0^*(s),y_{\rm tgt}(s))$ with $\lambda(s)=\tilde\lambda(T_p-s)$. Hence
$$\mathrm{grad}_\theta\bar{\mathcal L}[x_0^*]=\frac1{T_p}\int_0^{T_p}(\partial_\theta\nabla_xE(x_0^*(s);\theta))^T\lambda(s)\,ds=\frac1{T_p}\int_0^{T_p}(\partial_\theta\nabla_xE(x_{\rm rev}(t);\theta))^T\tilde\lambda(t)\,dt=(\partial_\beta)\big|_0\frac1{T_p}\int_0^{T_p}\mathrm{grad}_\theta E(x^*_{{\rm echo},\beta}(t);\theta)\,dt.$$
(The first equality is the standard adjoint formula: $\mathcal D\,\partial_\theta x^*=-\partial_\theta\nabla_xE$ and $\langle\nabla\mathcal L,\partial_\theta x^*\rangle=-\langle\mathcal D^\dagger\lambda,\partial_\theta x^*\rangle=\langle\lambda,\partial_\theta\nabla_xE\rangle$; the paper does not write this step but it is routine.)
4. *Isospectrality:* $y=(u,\dot u)$ with $M\ddot u=-(\Gamma-G)\dot u-Hu$ and $w=(\lambda,\dot\lambda)$ with $M\ddot\lambda=(\Gamma+G)\dot\lambda-H\lambda$. Then $w^TJ_{\rm Lag}y=\lambda^T(\Gamma-G)u+\lambda^TM\dot u-\dot\lambda^TMu$ and, using $(\Gamma+G)^T=\Gamma-G$, $\frac{d}{dt}[w^TJ_{\rm Lag}y]\equiv0$. So $\Phi_{\mathcal D^\dagger}(T_p)^TJ_{\rm Lag}\Phi_{\mathcal D}(T_p)=J_{\rm Lag}$, i.e. $\Phi_{\mathcal D^\dagger}(T_p)^{-1}=J_{\rm Lag}^{-T}\Phi_{\mathcal D}(T_p)^TJ_{\rm Lag}^T$ ($\det J_{\rm Lag}=(\det M)^2>0$). Since $\tilde w(t)=Rw(T_p-t)$ solves the Echo linearisation, $\tilde w(T_p)=Rw(0)=R\Phi_{\mathcal D^\dagger}(T_p)^{-1}R\,\tilde w(0)$ ⇒ $\Phi_{\mathcal D_{\rm echo}}(T_p)=R\Phi_{\mathcal D^\dagger}(T_p)^{-1}R=(RJ_{\rm Lag}^{-T})\Phi_{\mathcal D}(T_p)^T(RJ_{\rm Lag}^{-T})^{-1}$. Similar matrices share eigenvalues and Jordan structure ⇒ $|\rho_k|<1$ ⇒ forward-time stability of $x_{\rm rev}$.
5. *High-Q law:* $\Gamma=\frac{\omega_0m}{Q}\hat\Gamma$, $\|\hat\Gamma\|=O(1)$; on a non-resonant orbit where $\mathcal D_0$ is boundedly invertible on $L^2_{\rm per}$, Neumann series: $\mathcal D^{-1}=\mathcal D_0^{-1}-\mathcal D_0^{-1}(\Gamma\partial_t)\mathcal D_0^{-1}+O(Q^{-2})$, $(\mathcal D^\dagger)^{-1}=\mathcal D_0^{-1}+\mathcal D_0^{-1}(\Gamma\partial_t)\mathcal D_0^{-1}+O(Q^{-2})$. Naive PO-EP uses $\tilde\lambda_{\rm naive}=-\mathcal D^{-1}\nabla_x\mathcal L$ instead of $\lambda=-(\mathcal D^\dagger)^{-1}\nabla_x\mathcal L$: $\lambda-\tilde\lambda_{\rm naive}=-2\mathcal D_0^{-1}(\Gamma\partial_t)\mathcal D_0^{-1}\nabla_x\mathcal L+O(Q^{-2})=O(1/Q)$ ⇒ (6.28).

**(d) Rigor assessment.** *Complete argument for Parts 1–2 (modulo the hypothesis issues below); Part 3 is a correct first-order perturbation expansion.*
* The isospectral identity is the classical Floquet fact that the adjoint system's monodromy is (similar to) the inverse transpose, $\Phi_{\mathcal D^\dagger}^{-1}\sim\Phi_{\mathcal D}^T$, written via the Lagrange (Green) concomitant. Time reversal then inverts the multipliers back to $\{\rho_k\}$. The derivative computation checks out line by line. The Echo construction is the damped, gyroscopic generalisation of Hamiltonian Echo Backpropagation (López-Pastor & Marquardt 2023). The gradient identity is the standard adjoint-sensitivity formula for periodic orbits.
* **Independent numerical confirmation (mine):** on a 2-DOF forced nonlinear gyroscopic oscillator (non-isotropic $M$, $G=0.4J_2$), the Echo PO-EP gradient matches a finite-difference $d\bar{\mathcal L}/dk$ to $8.7\times10^{-9}$ relative error at $Q=1.5$ ($\gamma=0.7$) and $9.8\times10^{-11}$ at $Q=21$. Naive passive EP is off by 20.5 % ($Q=1.5$) and 2.5 % ($Q=21$). The monodromy identity (6.27) holds to $4.5\times10^{-14}$, with identical Floquet moduli, and the free Echo orbit coincides with $x_{\rm rev}$ to $3\times10^{-12}$. Script: `../reader-scripts/H_scripts/echo_test.py`.
* Hypothesis issues: (i) "all Floquet multipliers $|\rho_k|<1$" is the right condition for the *forced* (non-autonomous) case, where "orbitally" is a misnomer. For an *autonomous* limit cycle (the "phase-locked Rayleigh–Higgs cycle" mentioned in the lead-in) there is a trivial multiplier 1, so the hypothesis fails, $\mathcal D$ and $\mathcal D^\dagger$ have nontrivial periodic kernels (Fredholm solvability condition, period sensitivity, phase condition), and the theorem does not cover it. (ii) The conservative limit $\Gamma=0$ in Part 1 contradicts the stability hypothesis (a gyroscopic Hamiltonian system has symplectic monodromy, so multipliers come in reciprocal pairs). "Exact in O(1) memory" is then an algebraic statement that needs a periodic-orbit (boundary-value) solver, not forward-time settling. (iii) Part 3 silently assumes non-resonance ($\mathcal D_0$ invertible) and treats the orbit as fixed while $Q\to\infty$ (the forced orbit depends on $\Gamma$). $C_{\rm PO}$ is not characterised. Also, as $Q\to\infty$ the stability margin shrinks ($|\rho_k|\to1$) and settling time grows $\propto Q$, a trade-off that is mentioned only implicitly. (iv) "Strictly passive" refers to the system's damping; the drive $J_{\rm echo}$ injects energy open-loop (an actuator is still required, just not a feedback loop). (v) Centered nudging is exact only up to $O(\beta^2)$.

**(e) Numerical evidence (paper, FP64):** (i) exact conservative gyroscopic PO-EP $1.522\times10^{-9}$ at $\gamma=0$, $G\ne0$; (ii) monodromy similarity (6.27) to $8.483\times10^{-16}$ and Floquet multiplier match to $3.608\times10^{-16}$; (iii) pure forward-time RK4 integration of the passive open-loop Echo ODE at $Q=1.5$ ($\gamma=0.7$; naive passive bias 48.4 %) from a far-perturbed initial condition converges to $x_{\rm rev}$ within $4.765\times10^{-8}$ and gives gradient relative error $1.883\times10^{-7}$; (iv) high-Q sweep $Q\in[1,10^4]$: $Q\cdot\mathrm{RelErr}_{\rm naive}(Q)\to3.413$ (3.32 % at $Q=100$, 0.34 % at $Q=1{,}000$, 0.034 % at $Q=10^4$). Consistency: $Q\cdot$RelErr = 3.32, 3.4, 3.4 ✓; $Q=1.5$ with $\gamma=0.7$ implies $\omega_0m=1.05$. Table 12 row "6 (Thms 6.3, 6.10, 6.12)" repeats: Echo monodromy $8.48\times10^{-16}$, passive feedforward RK4 $1.88\times10^{-7}$ at $Q=1.5$, $Q\cdot$RelErr → 3.413 ✓ consistent. The system (dimension, $E$, $J$, $\mathcal L$) used for the paper's verification is not specified.

---

## 2. §6.4 — Gauge-covariant real-space RG, volume-matched multigrid, zero-allreduce online AG-MG

### 2.0 Lead-in: exact gauge-covariant real-space coarsening (p. 44)

Goal: turn depth $z$ from heuristic pooling into a genuine RG that breaks critical slowing down without CFL time-step collapse, on SO($d_h$) bundles.
* **Block-spin restriction:** for each $2\times2$ fine block $B_P\subset\mathcal V_z$ mapped to $P\in\mathcal V_{z+1}$ via cross-scale links $U_{P,c}\in\mathrm{SO}(d_h)$:
$$(\mathcal R_z\phi)_P:=\sum_{c\in B_P}\alpha_{P,c}U_{P,c}\phi_c,\qquad\sum_c\alpha_{P,c}=1,$$
"variationally identical to the inter-layer stationary point of $E_s^\perp$". Minimising $\sum_cw_c\|\phi_P-U_{P,c}\phi_c\|^2$ over $\phi_P$ gives exactly this with $\alpha_c=w_c/\sum w$. Gauge covariant: $\phi_c\mapsto g_c\phi_c$, $U_{P,c}\mapsto g_PU_{P,c}g_c^T$ ⇒ $\mathcal R\phi\mapsto g_P\mathcal R\phi$. ($E_s^\perp$ itself is not defined in the paper; presumably the vertical analogue of $E_s^\parallel$. The stationarity claim ignores $\phi_P$'s own horizontal/upward couplings, so it holds for an isolated cell.)
* **Coarse horizontal links:** gauge-covariant Swendsen/APE polar-SVD blocking
$$U^{(z+1)}_{IJ}=\Pi_{\mathrm{SO}(d_h)}(W_{IJ}):=\arg\max_{U\in\mathrm{SO}(d_h)}\mathrm{tr}(U^TW_{IJ})$$
over fine path-sum staples $W_{IJ}$. This is the special-orthogonal Procrustes/Kabsch projection (SVD with determinant fix), standard in lattice QCD smearing (APE). It is equivariant under $W\mapsto g_IWg_J^T$. Numerics: covariance error $5.829\times10^{-16}$ for $\mathcal R_z$ and $8.885\times10^{-15}$ for polar blocking on SO(6).
* **Scaling dimensions** under 2D real-space decimation $a\to b_{\rm rg}a$ with canonical dimension $\Delta_\phi=0$: the quartic Higgs coupling $\lambda_z$ is relevant ($\propto b_{\rm rg}^{+2}$), "flowing toward unit-sphere confinement and curing DNSD vanishing disagreement" (DNSD = Deep Neural Sheaf Diffusion, Bourgerie–Girdzijauskas–Fodor 2026; cf. Thm 3.19), "together with Wilson curvature obstruction". The plaquette coupling $\beta_{\rm comp}$ scales as $b_{\rm rg}^{-2}$ and is therefore boosted architecturally as $\beta_{\rm comp}(z)\propto b_{\rm rg}^{2z}$ to keep contradiction sensitivity scale-invariant.
* Assessment: these are tree-level (engineering-dimension) statements. They are correct as such: in 2D, $[\lambda]=2$, and a dimensionless lattice gauge coupling $\beta\sim1/(g^2a^2)$ falls as $b^{-2}$. There is no fluctuation/loop analysis, so "genuine RG" is a heuristic naming. The acronym DNSD is never expanded in the paper.

### 2.1 Theorem 6.13 — Volume-Matched RG Multigrid Theorem (p. 44; proof C.11, pp. 80–82)

**(a) Statement.** Consider a flat or pure-gauge linearised $D_{\rm lat}$-dimensional base lattice of side $L$ ($D_{\rm lat}\in\{1,2\}$) coupled into a $b_{\rm rg}=2$ pyramid of depth $Z=\log_2L+1$, with Neumann generalised Fiedler eigenvalue $\lambda_2(M^{-1}K)$ and maximum stiffness $\lambda_{\max}(M^{-1}K)$.
* **Part 1 (Failure of single-layer and constant-weight pyramids).** Single-layer diffusion: $\lambda_2=\Theta(L^{-2})$, $T_{\rm eq}=\Theta(L^2)$. Single-layer optimally damped waves: $T_{\rm eq}=\Theta(L)$. A constant-weight pyramid ($w_\parallel=w_\perp=m_z=1$) has Cheeger cut conductance $O(L^{D_{\rm lat}-1})$ over mass $\Theta(L^{D_{\rm lat}})$, leaving $\lambda_2=O(L^{-1})$ (2D) or $O(\log L/L)$ (1D).
* **Part 2 (Volume-matched scaling: $O(\log L)$ settling at $O(1)$ CFL stiffness).** Give each depth-$z$ node its fine-block volume weight $V_z=b_{\rm rg}^{D_{\rm lat}z}$:
$$w_\parallel(z)=V_zw_0,\quad w_\perp(z)=\eta_\perp V_zw_0,\quad m_z^{\rm fast}=V_z\tau_0^2,\quad\gamma_z^{\rm fast}=V_z\gamma_0. \tag{6.29}$$
This keeps local natural frequencies $\omega_z^2\sim w_\parallel(z)/m_z^{\rm fast}=O(1)$ independent of $(z,L)$ ($\lambda_{\max}(M^{-1}K)=O(1)$, no CFL shrinkage) while lifting the global Fiedler gap to
$$\lambda_2(M^{-1}K)=\Theta\Big(\frac1{\log^2L}\Big)\ \Longrightarrow\ T_{\rm eq}^{\rm 2nd\text{-}order}=\Theta\Big(\frac1{\sqrt{\lambda_2}}\Big)=\Theta(\log L). \tag{6.30}$$
Replacing the single-slot vertical coupling by the locked Hybrid Scaling-Edge + Collective Haar-Wavelet cell $E_{\rm RG}^{\perp(P)}$ of §3 (eq. 3.16) preserves zero flat-field energy and (6.30) identically.
* **Part 3 (Fast multigrid vs slow semantic heads; surface-injection caveat).** Applying (6.29) to sig and fast preconditioning comp heads gives $O(\log L)$ EP settling, while slow semantic comp heads keep $m_z^{\rm slow}=V_z\tau_0^2e^{2\alpha_\tau z}$ ($\alpha_\tau>0$). If an external Dirichlet clamp acts on only $O(1)$ isolated $z=0$ vertices, the narrow "boundary straw" caps the pinned ground eigenvalue at $O(1/(L^{D_{\rm lat}}\log L))$. Global nudging or sensory forcing must therefore span $\Theta(L^{D_{\rm lat}})$ surface sites or be projected via $\mathcal R_z$ onto coarse boundary anchors.

**(b) Meaning / role.** A pyramid gives every pair of base sites a path of length $O(\log L)$ through coarse levels. But if coarse nodes are as light and weakly coupled as base nodes, they cannot carry the bulk mode (constant-weight failure); if they are simply made stiffer, the CFL step collapses. Scaling *both* stiffness and mass by the represented volume $V_z$ keeps every local frequency $O(1)$ while making each level carry equal total mass and conductance, so the slowest mode is a "depth" mode with gap $\Theta(1/Z^2)$. This is the paper's justification for $O(\log L)$ equilibration of RELAX and EP phases, and the 4^z prefactors in §3 ($m^{\rm fast}=4^z\tau_0^2$) are exactly $V_z$ for $D=2$.

**Proof sketch (main text):** Rayleigh quotient of a multiscale dyadic test function descending linearly in $z$ → upper bound $O(1/\log^2L)$. A canonical multiscale Poincaré path decomposition "lifting fine pairs to their lowest common ancestor in $Z=O(\log L)$ volume-matched hops" → lower bound $\Omega(1/\log^2L)$. Gershgorin on $M^{-1}K$ → $\lambda_{\max}=O(1)$.

**(c) Appendix proof C.11, step by step.** Set $D=D_{\rm lat}$, $b=2$, $L=2^{Z-1}$, $V_z=b^{Dz}$. Layer $z$ has $n_z=L^D/V_z$ nodes, so every layer carries total mass $n_zV_z\tau_0^2=L^D\tau_0^2$ and $M_{\rm tot}=ZL^D\tau_0^2=\Theta(L^D\log L)$. Flat/pure-gauge ⇒ trivialising links reduces $M^{-1}K$ to $d$ copies of a scalar weighted pyramid Laplacian.
1. *CFL bound:* a depth-$z$ vertex has ≤2D horizontal neighbours (weight $V_zw_0$), 1 parent (weight $w_\perp(z+1)/b^D=V_z\eta_\perp w_0$), and $b^D$ children (each $w_\perp(z)/b^D$, sum $V_z\eta_\perp w_0$). Dividing the row sum by $m_i=V_z\tau_0^2$ cancels $V_z$; Gershgorin ⇒ $\lambda_{\max}(M^{-1}K)\le2(2D+2\eta_\perp)w_0/\tau_0^2=O(1)$.
2. *Upper bound:* $f(x,z):=(1-\frac{z}{Z-1})\cos(\pi x_1/L)$ at block centres; $f\equiv0$ at the apex; odd symmetry about $x_1=L/2$ ⇒ $\sum_{i\in\mathcal V_z}m_if_i=0$ per level ($M$-orthogonal to constants). $f^TMf=\sum_{z=0}^{Z-2}(1-\frac z{Z-1})^2\sum_{i\in\mathcal V_z}V_z\tau_0^2\cos^2(\cdot)=\Theta(L^DZ)$. Horizontal: neighbours at distance $2^z$, $|\Delta f|\le\frac{\pi2^z}{L}(1-\frac z{Z-1})$, so $E_\parallel(f)\le\sum_z(L/2^z)^D2^{Dz}w_0(\pi2^z/L)^2(1-\frac z{Z-1})^2=\frac{\pi^2L^Dw_0}{(Z-1)^2}\sum_{k=1}^{Z-1}4^{-k}k^2=O(L^D/Z^2)$ ($k=Z-1-z$). Vertical: $|f_P-f_c|\le\frac1{Z-1}+\frac{\pi2^{z-1}}L(1-\frac z{Z-1})$, summed over $n_z$ edges of weight $V_z\eta_\perp w_0$ ⇒ $E_\perp(f)=O(L^D/Z)$. So $\lambda_2\le(E_\parallel+E_\perp)/f^TMf=O(1/Z^2)=O(1/\log^2L)$.
3. *Lower bound (canonical-path Poincaré):* for $\sum m_iu_i=0$, $\sum m_iu_i^2=\frac1{2M_{\rm tot}}\sum_{i,j}m_im_j(u_i-u_j)^2$. Route each ordered pair along the vertical tree path $\gamma_{ij}$ up to the apex and down ($|\gamma_{ij}|\le2(Z-1)$). Cauchy–Schwarz: $(u_i-u_j)^2\le2(Z-1)\sum_{e\in\gamma_{ij}}(u_{e^+}-u_{e^-})^2$. For a vertical edge $e=(P,c)$, $c\in\mathcal V_z$ (conductance $w_e=V_z\eta_\perp w_0$), the subtree below $c$ has mass $M_{\rm sub}(c)=(z+1)V_z\tau_0^2\le ZV_z\tau_0^2$, and every path through $e$ has an endpoint in that subtree ⇒ $\sum_{i,j:e\in\gamma_{ij}}m_im_j\le2M_{\rm sub}(c)M_{\rm tot}$. Hence $\sum m_iu_i^2\le2Z(Z-1)\tau_0^2\sum_{e\in\mathcal E_\perp}V_z(u_P-u_c)^2\le\frac{2Z^2\tau_0^2}{\eta_\perp w_0}\sum_ew_e(\Delta_eu)^2$, i.e. $\lambda_2\ge\frac{\eta_\perp w_0}{2\tau_0^2Z^2}=\Omega(1/\log^2L)$. (Horizontal edges only add energy.)
4. *Settling:* with optimal damping $\gamma_z/m_z=2\sqrt{\lambda_2}$ the slowest rate is $\sqrt{\lambda_2}=\Theta(1/\log L)$ ⇒ $T_{\rm eq}=\Theta(\log L)$.
5. *Hybrid cell:* Slot-0 energy = the scaling-edge vertical Laplacian; the Slot-1 Haar-wavelet term vanishes on constant-per-block fields ($\sum_c\varepsilon_c=0$) ⇒ zero flat energy and $\lambda_2=\Theta(1/\log^2L)$ preserved.
6. *Boundary straw:* a Dirichlet pin $\kappa_{\rm pin}=O(1)$ on one base site; Rayleigh quotient at $u\equiv1$: $u^TK_{\rm pin}u=\kappa_{\rm pin}$, $u^TMu=M_{\rm tot}$ ⇒ $\lambda_{\min}(M^{-1}K_{\rm pin})\le\kappa_{\rm pin}/M_{\rm tot}=O(1/(L^D\log L))$.

**(d) Rigor assessment.** *Part 2 is a complete and correct proof for the scalar flat (hence pure-gauge) case*, using standard tools: Courant–Fischer/Rayleigh quotient, the Diaconis–Stroock/Sinclair canonical-path Poincaré inequality, and the Gershgorin circle theorem. Explicit constants: $\frac{\eta_\perp w_0}{2\tau_0^2Z^2}\le\lambda_2$. A cleaner upper bound comes from the pure depth mode (constant on each level, $\cos(\pi(z+\frac12)/Z)$), which, because every level has equal mass $L^D\tau_0^2$ and equal inter-level conductance $\eta_\perp L^Dw_0$, gives exactly $\lambda=\frac{2\eta_\perp w_0}{\tau_0^2}(1-\cos\frac\pi Z)\le\frac{\pi^2\eta_\perp w_0}{\tau_0^2Z^2}$.
* Issues: (i) Part 1 is stated without proof. My numerics show its bounds are valid but loose: a constant-weight pyramid gives $\lambda_2\approx2/L$ in 1D (Θ(1/L), better than the stated $O(\log L/L)$) and $\lambda_2\approx7\log_2L/L^2$ in 2D (much worse than the stated $O(1/L)$). The statement is also internally inconsistent: a cut conductance $O(L^{D-1})$ would give $O(1/L)$ in 1D, but $O(\log L/L)$ is written. (ii) $T_{\rm eq}=\Theta(\log L)$ presumes damping tuned to $\gamma_0/\tau_0^2=2\sqrt{\lambda_2}=\Theta(1/\log L)$. With fixed $\gamma_0$ the slow mode is overdamped and $T_{\rm eq}=\Theta(\log^2L)$. (iii) Hybrid-cell preservation is asserted, not proved: Slot 1 introduces new degrees of freedom $\phi_P^{(1)}$ with their own masses. It is plausible, since minimising over $\phi^{(1)}$ removes the constraint, but unshown. (iv) Vertical-weight convention: (3.16) puts weight $c^2w_\perp(z)/4$ per child (child level $z$), whereas C.11 uses $V_z\eta_\perp w_0=w_\perp(z)$ per child — a factor $b^D$ apart. Θ-statements are unaffected, but the reported numbers depend on it (see (e)). $\eta_\perp,w_0,\tau_0$ are never given numerically.

**(e) Numerical evidence.** Paper (FP64): 1D $L=256$: $\lambda_2=3.352\times10^{-2}$ at $\lambda_{\max}=5.120$ (14.92× faster than the optimal single-layer wave, 1,216× faster than diffusion); 2D $32\times32$: $\lambda_2=1.166\times10^{-1}$ at $\lambda_{\max}=8.979$ (3.48× / 35.5×); Hybrid MH-FatRG cell reproduces $\lambda_2=0.29289$ ($L=8$) and $0.19098$ ($L=16$) to 5 significant digits, with flat-field ground eigenvalue $-4.63\times10^{-15}$.
**My independent reproduction** (script `../reader-scripts/H_scripts/vm_pyramid.py`, `vm_scan2.py`): with $w_0=\tau_0=1$, free (Neumann) boundaries, horizontal weight $V_z$, and per-child vertical edge weight $V_z/2$ (i.e. $\eta_\perp=\tfrac12$ in C.11's convention), I get *exactly* 1D $L=256$: $\lambda_2=0.03352$, $\lambda_{\max}=5.1204$; 2D $L=32$: $\lambda_2=0.11662$, $\lambda_{\max}=8.9787$. The quoted speed-ups are $\sqrt{\lambda_2/\lambda_2^{\rm 1layer}}$ and $\sqrt{\lambda_2}/\lambda_2^{\rm 1layer}$ with $\lambda_2^{\rm 1layer}=2(1-\cos(\pi/L))$: 14.92, 1216; 3.48, 35.5 ✓. The "hybrid" values $0.29289=1-\cos(\pi/4)$ and $0.19098=1-\cos(\pi/5)$ are exactly the depth-mode eigenvalue $1-\cos(\pi/Z)$ for $Z=4,5$ (my single-slot pyramid gives them in both 1D and 2D). Scaling sweep (my check): $\lambda_2Z^2=4.69,4.78,4.20,3.50,3.04,2.72,2.49$ for $L=8\ldots512$ (1D). This is bounded below by the proven constant $1/4$, consistent with $\Theta(1/\log^2L)$. The paper reports only single $L$ values, so its verification does not by itself test the rate.

### 2.2 Transition paragraph (pp. 44–45)

For strongly frustrated backgrounds (uniform π-flux $H_p=-I_4$, curved non-Abelian domain walls), static block-spin averaging suffers destructive cancellation and "collapses to 1.1× speedup" (Table 11 static rows 1.1×). Drawing on lattice-QCD adaptive AMG (Lüscher 2007; Brannick et al. 2008; Babich et al. 2010; Frommer et al. 2014) and gauge-equivariant neural preconditioners (Lehner & Wettig 2024; Pfahler et al. 2026), §6.4 complements §4's minimal-width $O(\log L)$-reduced W-cycle (Mode I, Algorithm 2) with a **strictly zero-allreduce 1-hop online AG-MG** for evolving links $U(t)$ during RELAX (Mode II in Remark 4.7's terminology).

### 2.3 Theorem 6.14 — zero-allreduce 1-hop online AG-MG, exact v1.0 reduction, and warm-start amortization (p. 45; proof C.12, p. 82)

**(a) Statement.** Let $A(U)=K_0(U)+(\delta-\lambda_1(K_0))I$ ($\delta>0$) be the critical Higgs tangential operator on a periodic $L\times L$ lattice with SO($d_h$) links. The $-\lambda_1$ shift is "physically self-tuned locally inside the frustrated Higgs vacuum $\|\phi^*\|_2^2=1-c^2\lambda_1/\lambda$ without any global eigensolver" (§3, Thm 3.19 eq. (3.33); §4.2 eq. (4.6)). Construct $N_v$ near-null test vectors $V\in\mathbb R^{L^2d_h\times N_v}$ solely via $k_{\rm smooth}$ 1-hop Chebyshev sweeps with Lebedev–Finogenov interleaved roots on $[\lambda_{\rm lo},\lambda_{\rm hi}]$ and **without any cross-channel Gram–Schmidt** (no $O(N_v^2)$ cross-column reductions). Overflow prevention uses either known analytical Chebyshev gain factors ("literally zero global allreduce") or an optional $O(1)$ gauge-invariant per-column RMS rescale. Mid-smooth per-block normalisation is strictly forbidden because it injects $O(1)$ block-boundary jumps.
* **Part 1 (Exact gauge covariance and exact v1.0 flat-field reduction).** Block-local prolongators $P_{B_P}$ in each $2\times2$ cell, formed either by **Tier-1 factorised SO+s** ($N_v=d_h$, $P_{c\leftarrow P}=s_{P,c}(U^{(0)}_{P,c})^T$, $\sum_{c\in B_P}s_{P,c}^2=1$, block-local polar Karcher alignment) or by **Tier-2 block-QR** ($N_v\ge2d_h$), satisfy $P^TP=I$ and exact projector covariance $P(GUG^T)P(GUG^T)^T=G\,P(U)P(U)^T\,G^T$ under any local gauge transform $G=\mathrm{blockdiag}(g_i)$. The Tier-1 weighted variational energy
$$E^{\perp,\rm Tier\text{-}1}_{\rm RG}(P):=\frac{c^2w_\perp(z)}2\sum_{c\in B_P}s_{P,c}^2\big\|\phi_P^{(0)}-U^{(0)}_{P,c}\phi_c\big\|_2^2 \tag{6.31}$$
has exactly zero flat-field energy and reduces bit-for-bit at $s_{P,c}^2=\frac14$ to the locked v1.0 cell $E_{\rm RG}^{\perp(P)}$ of §3.
* **Part 2 (Communication-vs-width Pareto frontier, "reconciling Sections 4 and 6").** On uniform π-flux ($H_p=-I_4$, exact $2d_h=8$-fold Dirac-valley degeneracy; §4), single-head Tier-1 ($N_v=4<8$) necessarily fails (1.0×). With strictly zero cross-channel Gram–Schmidt and fixed $\lambda_{\rm lo}=0.12$, the exact minimal $N_v=8$ suffers random-projection conditioning loss at $L\ge16$ (2.0×/1.2×), whereas Babich–Frommer oversampling $N_v=2d_h+4=12$ ($<4d_h=16$) restores uniform capture ($\ge0.9992$) across all 8 valleys with rapid 2-grid and 3-grid convergence. Conversely, investing $O(\log L)$-hop pyramid-tree reductions for $8\times8$ channel Gram–Schmidt (§4) keeps the exact minimal width $N_v=8$ up to $L=64$.
* **Part 3 (Warm-start online setup amortization).** If RELAX gauge evolution satisfies $\max_e\|U_e(t_1)-U_e(t_0)\|_F\le\epsilon_U\ll1$, then by Davis–Kahan $\sin\Theta$ the low-mode subspace drifts by $O(\epsilon_U/\Delta_{\rm gap})$, so only $k_{\rm warm}=O(\ln(\epsilon_U/\varepsilon_{\rm tol}))\ll k_{\rm cold}$ local Chebyshev sweeps initialised from $V_{t_0}$ are needed to restore coarse-grid quality. This uses zero global reductions with analytical gain guards, or zero cross-channel reductions with optional per-column RMS guards (cf. Lehner–Wettig 2024; Pfahler et al. 2026 for zero-sweep amortised neural pooling).

**(b) Meaning / role.** AG-MG must be re-set-up continually as the links $U(t)$ evolve during RELAX; global reductions (Gram–Schmidt inner products, norms, eigensolvers) are the communication bottleneck on a physical, locally wired substrate. The theorem claims that (1) a purely local construction is exactly gauge-covariant and reduces to the §3 cell on flat fields, (2) the price of dropping cross-channel orthogonalisation is oversampling the test-vector width (12 instead of 8), and (3) small link drift needs only a few warm-start sweeps.

**Proof sketch (main text):** gauge covariance follows inductively from $A(GUG^T)=GA(U)G^T$, gauge invariance of the scalar Frobenius norms $s_{P,c}$, and right-unitary invariance of $Q_{B_P}Q_{B_P}^T$. Warm-start decay follows from standard Chebyshev damping on $[\lambda_{\rm lo},\lambda_{\rm hi}]$ applied to the $O(\epsilon_U)$ high-frequency projection error.

**(c) Appendix proof C.12, step by step.**
* Part 1: $A(GUG^T)=GA(U)G^T$. Initialise $V_g^{(0)}=GV^{(0)}$. Each Chebyshev step $V\mapsto(I-r^{-1}A)V$ commutes with $G$, and so does any scalar overflow guard (analytical gain; or per-column RMS, since $\|V_{:,a}\|_F=\|GV_{:,a}\|_F$). By induction $V_g=GV$ after $k_{\rm smooth}$ sweeps. Per aggregate with $G_{B_P}=\mathrm{blockdiag}(\{g_c\})$:
  * Tier-2: $V_{g,B_P}=G_{B_P}V_{B_P}=(G_{B_P}Q_{B_P})R_{B_P}$; uniqueness of thin QR up to signs ⇒ $Q_{g,B_P}=G_{B_P}Q_{B_P}D$, $D^2=I$ diagonal ⇒ $P_gP_g^T=G_{B_P}PP^TG_{B_P}^T$.
  * Tier-1 SO+s: child matrices $\Psi_{g,c}=g_c\Psi_c$ ⇒ $s_{P,c}\propto\|\Psi_c\|_F$ gauge-invariant. The parent frame is initialised from child 0, $\bar\Psi_{g,P}=g_{c_0}\bar\Psi_P$, and the polar alignment obeys $\Pi_{\mathrm{SO}(d_h)}(g_{c_0}\bar\Psi_P\Psi_c^Tg_c^T)=g_{c_0}U^{(0)}_{P,c}g_c^T$ at every Karcher iteration. Hence $P_{g,c\leftarrow P}=g_cP_{c\leftarrow P}g_{c_0}^T$, $P_gP_g^T=GPP^TG^T$, and $P^TP=(\sum_cs_{P,c}^2)I_{d_h}=I_{d_h}$.
  * v1.0 reduction: for $U_e=I_{d_h}$ and $V$ converged to constant modes, $s_{P,c}=\frac12$ and $U^{(0)}_{P,c}=U_P$, so $E^{\perp,\rm Tier\text{-}1}_{\rm RG}=\frac{c^2w_\perp(z)}8\sum_c\|\phi_P^{(0)}-U_P\phi_c\|^2$, which is zero on constant fields $\phi_c\equiv\bar\phi$, $\phi_P^{(0)}=U_P\bar\phi$, and "coincides bit-for-bit with the locked v1.0 scaling-edge cell".
* Part 2 (warm start): degree-4 lattice ⇒ $\|A(t_1)-A(t_0)\|_{\rm op}\le8\epsilon_U$ (including the scalar shift $\Delta\lambda_1\le8\epsilon_U$). Let $\mathcal V_{\rm low}(t)$ be the invariant subspace of $A(t)$ with eigenvalues in $[0,\lambda_{\rm lo})$, separated by $\Delta_{\rm gap}$ from $[\lambda_{\rm lo},\lambda_{\rm hi}]$. Davis–Kahan: $V^\perp_{t_0}:=P_{\ge\lambda_{\rm lo}}(t_1)V_{t_0}$ has $\|V^\perp_{t_0}\|_F=O(\epsilon_U/\Delta_{\rm gap})\|V_{t_0}\|_F$. A degree-$k$ Chebyshev polynomial normalised at 0 on $[\lambda_{\rm lo},\lambda_{\rm hi}]$ satisfies $\max_{\lambda\in[\lambda_{\rm lo},\lambda_{\rm hi}]}|p_k(\lambda)|\le2\rho_{\rm cheb}^k$, $\rho_{\rm cheb}=\frac{\sqrt{\kappa_{\rm hi}}-1}{\sqrt{\kappa_{\rm hi}}+1}$, $\kappa_{\rm hi}=\lambda_{\rm hi}/\lambda_{\rm lo}$. Requiring $2\rho_{\rm cheb}^{k}\,O(\epsilon_U/\Delta_{\rm gap})\le\varepsilon_{\rm tol}$ ⇒ $k_{\rm warm}=O(\ln\frac{\epsilon_U}{\Delta_{\rm gap}\varepsilon_{\rm tol}})$, "independent of system volume $L^2$".
* No proof is given for Part 2 of the statement (Pareto frontier); it is empirical (Table 11) plus the rank argument of Thm 4.5 Part 3 (a 1-slot prolongator has block rank $d_h<2d_h$).

**(d) Rigor assessment.**
* Part 1 (covariance): *complete; standard* — equivariance of polynomial (Krylov-type) filters under orthogonal similarity, uniqueness of thin QR up to column signs, and bi-equivariance of the SO polar projection. Exact covariance needs the random initialisation to be transformed too ($V_g^{(0)}=GV^{(0)}$); with fresh random draws it holds in distribution (Gaussian init is gauge-invariant). The "bit-for-bit v1.0 reduction" holds only for the **Slot-0 (scaling-edge) part** of (3.16): Tier-1 has no Slot-1 Haar-wavelet term. The main-text wording "reduces … to the locked v1.0 cell $E_{\rm RG}^{\perp(P)}$" overstates this; the appendix correctly says "scaling-edge cell". "Bit-for-bit" is an implementation claim about floating-point order of operations, not mathematics.
* Part 2 (Pareto): empirical. "Necessarily fails" for $N_v=4<8$ follows from the rank argument (coarse space per block has dimension 4 < 8). The rest is measurements at $L\le20$ (zero-GS mode).
* Part 3 (warm start): standard ingredients (Weyl/Schur bound, Davis–Kahan, the Chebyshev minimax bound — the same bound behind the CG rate). The **$L$-independence is not established**: it requires an $L$-uniform spectral gap $\Delta_{\rm gap}$ at $\lambda_{\rm lo}$. For π-flux the paper's own dispersion (Thm 4.5; Remark 4.7: "the first excited π-flux mode lies only $\Delta\lambda_{64}=\frac1{\sqrt2}(\frac{2\pi}{64})^2=0.0068$ above $\mu_{\rm crit}$") places the first excited level of $A$ at $\delta+\frac1{\sqrt2}(2\pi/L)^2$: 0.446 ($L=8$), 0.204 ($L=12$), **0.119** ($L=16$, just below $\lambda_{\rm lo}=0.12$), 0.080 ($L=20$). The gap at fixed $\lambda_{\rm lo}=0.12$ is therefore non-uniform (≈0.001 at $L=16$), and the low band densifies as $L$ grows. The single warm-start experiment is at $L=12$, inside the gapped regime. The main text's $O(\ln(\epsilon_U/\varepsilon_{\rm tol}))$ also drops the $\Delta_{\rm gap}$ dependence present in the appendix. Remark 4.7 further notes that cold-start Chebyshev resolving the low band at $L=64$ needs polynomial degree $O(L)$; the fixed $k_{\rm smooth}=36$ zero-allreduce protocol is demonstrated only to $L=20$.
* Hypothesis caveat: the self-tuned shift relies on Thm 3.19's uniform-norm vacuum on vertex-transitive frustrated graphs (π-flux torus, anti-periodic ring). It does not literally apply to the domain_wall and haar_glass rows of Table 11, and the paper does not say how $\lambda_1$ was obtained there "with zero global eigensolver". It also presupposes that the nonlinear Higgs field has already relaxed into its vacuum.
* "Zero allreduce" accounting is honest: the RMS option needs per-column global sums, so the paper says only "zero cross-channel". $\lambda_{\rm hi}$ comes from local Gershgorin bounds (§4.2).

**(e) Numerical evidence.** One unified hyper-parameter set ($k_{\rm smooth}=36$, $\lambda_{\rm lo}=0.12$, $\nu=2$, $d_h=4$, $\delta=0.01$, zero global eigensolver). Exact gauge covariance $6.049\times10^{-13}$ (Tier-1) and $5.958\times10^{-13}$ (Tier-2). Evolving π-flux links ($L=12$, $\|\delta U_e\|_F\approx0.04$/link): **6 warm-start sweeps** reach 18 iterations (109.1× speedup, $\lambda_{\min}(A_c)=0.0102$), beating a 6×-costlier 36-sweep cold rebuild (96 iterations, 20.5×). Implied bare count ≈1964–1968 ✓. "Honest physical boundary": the 24.1×–32.3× haar_glass speedup pertains strictly to linearised intra-basin relaxation; no linear multigrid can polynomially cross exponential NP-hard nonlinear spin-glass barriers (§4 Thm 4.8; Lüscher 2007).
*Inconsistency:* Table 11's cold builds with the same $k_{\rm smooth}=36$ and Over-QR 12v reach 14/18/29 iterations at $L=8/16/20$, so a 36-sweep cold rebuild needing 96 iterations at $L=12$ is unexplained. The method (Tier-2 8v? Over-QR 12v?) used in the warm-start experiment is not stated.
*"6–12-sweep recovery" provenance:* §6.4 reports 6 sweeps (Mode II, $L=12$, 109.1×). §4.2 Remark 4.7 reports 8–12 warm-start sweeps (Mode I, $L=32$ scrambled π-flux, drift 0.05 rad/edge, $\rho_{2G}=0.486$, $\rho_W=0.624$, 84.3× full 5-level recovery; even 0 refresh sweeps keep $\rho_W=0.735$, 55×). Table 12 merges these as "6–12-sweep warm-start 84.3×–109.1×", and the abstract as "6–12-sweep online warm-start recovery".

### 2.4 Table 11 — controlled zero-allreduce 1-hop online AG-MG benchmark (p. 46), reproduced in full

Caption: $d_h=4$, $\delta=0.01$, unified $k_{\rm smooth}=36$, $\lambda_{\rm lo}=0.12$, $\nu=2$, random local gauge transforms, zero global eigensolver; convergence tolerance $10^{-6}$. Each cell in the PDF is a vertical stack with one value per method listed in the Method column (bold = the recommended method). "Bare" in parentheses = iterations of the unpreconditioned baseline solver.

| Gauge regime ($L$, degeneracy) | Method | min Cap | $\lambda_{\min}(A_c)$ | $\rho_{\rm MG}$ | Iters (Bare) | Speedup |
|---|---|---|---|---|---|---|
| flat ($L=16$, mult 4) | Static | 1.000 | 0.0100 | 0.484 | 20 | 138.2× |
| | Tier-1 SO+s | 0.999 | 0.0106 | 0.501 | 21 | 131.7× |
| | Tier-2 8v | 1.000 | 0.0102 | 0.451 | 18 (bare 2765) | 153.6× |
| domain_wall ($L=8$, mult 2) | Static | 0.261 | 1.5310 | 0.994 | 2433 | 1.1× |
| | **Tier-1 SO+s** | **1.000** | **0.0102** | **0.472** | **19** | **145.4×** |
| | **Tier-2 8v** | **1.000** | **0.0101** | **0.432** | **17** (bare 2762) | **162.5×** |
| domain_wall ($L=16$, mult 2) | Static | 0.234 | 1.6222 | 0.994 | 2413 | 1.1× |
| | **Tier-1 SO+s** | **1.000** | **0.0104** | **0.571** | **25** | **110.4×** |
| | **Tier-2 8v** | **0.999** | **0.0101** | **0.511** | **21** (bare 2759) | **131.4×** |
| pi_flux ($L=8$, mult 8) | Static | 0.201 | 0.9833 | 0.992 | 1810 | 1.1× |
| | Tier-1 4v | 0.243 | 0.0814 | 0.993 | 1956 | 1.0× |
| | **Over-QR 12v** | **1.000** | **0.0100** | **0.368** | **14** (bare 1956) | **139.7×** |
| pi_flux ($L=16$, mult 8) | Static | 0.219 | 1.0220 | 0.992 | 1757 | 1.1× |
| | Tier-2 8v | 0.785 | 0.0101 | 0.986 | 979 | 2.0× |
| | **Over-QR 12v** | **0.999** | **0.0100** | **0.451** | **18** (bare 1956) | **108.7×** |
| pi_flux ($L=20$, mult 8) | Static | 0.232 | 0.9601 | 0.992 | 1737 | 1.1× |
| | Tier-2 8v | 0.760 | 0.0102 | 0.991 | 1607 | 1.2× |
| | **Over-QR 12v** | **0.999** | **0.0101** | **0.614** | **29** (bare 1956) | **67.4×** |
| pi_flux 3-Grid ($16\to8\to4$) | Static 3G | — | 1.5914 | 0.992 | 1773 | 1.1× |
| | **Local AG-MG 3G (12v)** | — | **0.0102** | **0.711** | **41** (bare 1956) | **47.7×** |
| haar_glass‡ ($L=8/16/20$) | Static | 0.21 | 1.35 | 0.994 | 2141 | 1.1× |
| | **Tier-2 8v (linear only)** | **1.000** | **0.0104** | **0.828–0.871** | **74–100** (bare 2412) | **24.1–32.3×** |

‡ "Linearized intra-basin preconditioning only; nonlinear Haar-SO(4) spin glasses retain NP-hard metastable barriers (Section 4)."

**Column meanings (inferred; not defined in §6.4).** *min Cap* = minimum (over tested ground vectors $v_0$) of the low-mode capture $\|P^Tv_0\|_2^2$, following §4.2's Table 4 ("Static Cap measures $\|P_{\rm stat}^Tv_0\|_2^2$ for a random unit ground vector $v_0$ in the 8-fold degenerate π-flux subspace"). $\lambda_{\min}(A_c)$ = smallest eigenvalue of the Galerkin coarse operator $P^TAP$. $\rho_{\rm MG}$ = asymptotic multigrid (2-grid, or 3-grid in that row) contraction factor. $\nu=2$ = presumably pre/post smoothing sweeps (§4 used 2+2 weighted Jacobi, $\omega=0.14$). The outer solver whose iterations are counted is not specified. *mult* = degeneracy of the ground space ($d_h=4$ for flat; $2d_h=8$ for π-flux).

**My consistency checks.**
* **Speedup = Bare/Iters** in every row: 2765/20 = 138.25, /21 = 131.7, /18 = 153.6; 2762/2433 = 1.14, /19 = 145.4, /17 = 162.5; 2759/2413 = 1.14, /25 = 110.4, /21 = 131.4; 1956/1810 = 1.08, /1956 = 1.0, /14 = 139.7, /1757 = 1.11, /979 = 2.0, /18 = 108.7, /1737 = 1.13, /1607 = 1.22, /29 = 67.4, /1773 = 1.10, /41 = 47.7; 2412/2141 = 1.13, /100 = 24.1 ✓, **/74 = 32.6 (printed 32.3)** — a minor inconsistency. (Note: §4's Table 4 defines Speedup as $\ln\rho_{\rm MG}/\ln\rho_{\rm bare}$; Table 11 uses the iteration ratio.)
* Every $\lambda_{\min}(A_c)\ge0.0100=\delta=\lambda_{\min}(A)$, as required by the Poincaré separation/Courant–Fischer theorem for $P^TP=I$; good methods sit at ≈δ (they capture the near-null mode), static ones at ≈1 (they miss it) ✓.
* Bare counts are $L$-independent within a family (1956 for all π-flux sizes), consistent with conditioning fixed by $\delta$ (κ ≈ λ_max/δ) rather than by $L$.
* Good capture and good $\rho$ go together, except haar_glass, where capture is 1.000 yet $\rho=0.83$–0.87 (rough, localised modes).
* Bold claims check against Part 2 of Thm 6.14: Tier-1 4v fails on π-flux (1.0×); Tier-2 8v degrades at $L=16$ (cap 0.785, 2.0×) and $L=20$ (0.760, 1.2×); Over-QR 12v cap ≥0.999 ✓ (stated ≥0.9992); 3-grid 47.7× ✓ (Remark 4.7 Mode II quote "108.7× at $L=16$, 47.7× 3-grid" ✓).
* Note the decreasing trend for Over-QR 12v: 139.7× ($L=8$) → 108.7× (16) → 67.4× (20), with $\rho$ 0.368 → 0.451 → 0.614. This is *not* scale-independent over the tested range, in line with the gap concern above.

### 2.5 "Quantitative Multi-Head Scaling Laws and Falsifiable Developmental Stage Gates" (unnumbered paragraph, p. 46)

* Combining block-diagonal $\mathrm{SO}(d_h)^H$ factorisation ($d=Hd_h$, $d_h\in\{6,8\}$) with volume-matched RG ($T_{\rm eq}=O(\log L)$) gives: state memory $O(Ndd_h)$ (links dominate: $|\mathcal E|\cdot(d/d_h)\cdot d_h^2$); per-step staple FLOPs $O(Nd_{\rm comp}d_c^2)$; total episode work $\mathrm{Work}_{\rm RELAX}=O(N\log N\cdot dd_h^2)$ vs $O(N^2d)$ dense attention; $O(1)$-in-$T$ training memory during RELAX (EP) and $O(\log T)$ during WRITE (Revolve, Thm 6.8).
* 2D Nyquist/Gabor packing with §5's cubic Higgs IMD3 band cap $N_{\rm freq}$: packing $K$ localised wavepackets of radius $\xi\sim\lambda_0$ across $H$ orthogonal heads requires lateral area $XY\ge\frac{\eta_{\rm pack}K}{HN_{\rm freq}}\big(\frac{\lambda_0}a\big)^2$ and depth $Z=\lceil\log_{b_{\rm rg}}\max(X,Y)\rceil+1$.
* Developmental pretraining protected against (i) single-layer critical slowing down in Stage D1 and (ii) $E^{\rm mem}_{\rm disc}$-induced catastrophic forgetting between Stage D2 (continuous physical world) and D3 (discrete symbolic constraints). Gates: **D1** calibrate volume-matched RG ($\lambda_2\ge c/\log^2L$, $\lambda_{\max}<2/h$, $\mathrm{Pe}_{\rm gyro}\lesssim1$ — eq. (6.11)); **D2** validate size-extrapolated wave prediction on comp ($\mu^{\rm comp}_{\rm disc}=0$); **D3** freeze/soft-anchor physical comp priors while training mem write-gates via Thm 6.8, requiring worst-case angle $<\pi/8$ before Stage II homotopy, $<10^{-4}$ drift over 2,048 $S_5$ tokens, and $\mathcal R_{\rm curv}$ frustration AUROC $>0.95$ without $>2\%$ Gate D2 regression.
* Assessment: heuristic resource accounting, no proofs. The work bound presumes $T_{\rm eq}=O(\log N)$ holds beyond the flat/pure-gauge setting of Thm 6.13 (frustrated sectors need AG-MG; nonlinear glassy sectors have no such bound — Thm 4.8). "$\lambda_{\max}<2/h$" is the CFL condition of explicit Euler for first-order flows; for the paper's second-order dynamics with a leapfrog/symplectic step the analogous condition is $h\sqrt{\lambda_{\max}}<2$, i.e. $\lambda_{\max}<4/h^2$. The gate is either first-order or dimensionally off — unspecified.

---

## 3. Algorithms, step by step (as described in the paper; my reconstruction where flagged)

**A1. Paired ±β finite-difference Langevin R-GEP (baseline of Thm 6.9).**
1. Initialise both chains at a common state.
2. For $t\le T_{\rm sim}=\Theta(T_{\rm mix})$: draw noise $\xi_t$; update $X^{+\beta}$ with energy $E+\beta\mathcal L$ and $X^{-\beta}$ with $E-\beta\mathcal L$ using (6.20)–(6.21). CRN: same $\xi_t$. Reflection (SO(d) block): if $d(U^+,U^-)>r_{\rm sync}$, set $dW^-=(I-2e_{\rm geo}e_{\rm geo}^T)dW^+$ with $\Omega=\log((U^+)^TU^-)$ and $e_{{\rm geo},a}=\mathrm{tr}(\Omega^TE_a)/\|\Omega\|_F$; else synchronous.
3. Output $\hat g_{\rm FD}=[\mathrm{grad}_\theta E(X^{+\beta})-\mathrm{grad}_\theta E(X^{-\beta})]/(2\beta)$; average over pairs. Variance $\ge c_{\rm split}\Delta g^2/(4|\beta|)$.

**A2. Regime A — single-phase score-covariance Boltzmann R-GEP (6.22).**
1. Run the free ($\beta=0$) gyroscopic Langevin dynamics (6.20)–(6.21) at temperature $T$; collect (approximately independent) equilibrium samples $x^{(n)}$.
2. Maintain a running baseline $\bar{\mathcal L}\approx\mathbb E[\mathcal L]$ (and optionally $\overline{\mathrm{grad}E}$).
3. Broadcast the global scalar $r^{(n)}=-(\mathcal L(x^{(n)})-\bar{\mathcal L})/T$; each synapse forms $r^{(n)}\,\mathrm{grad}_\theta E_{\rm loc}(x^{(n)})$ (an estimate of $\mathrm{grad}_\theta\mathcal J_T$) and descends: $\theta\leftarrow\mathrm{Retr}_\theta(-\eta\,r\,\mathrm{grad}_\theta E_{\rm loc})$ (Riemannian retraction on SO components — my notation).
4. At large $N$, add spatially localised control variates/baselines (Remark 6.11, Gate B).

**A3. Regime B — Rao–Blackwellised hybrid R-GEP (6.23).**
1. Free-phase Langevin samples $x^{(n)}$.
2. Quench each sample by deterministic descent to its basin minimum $x^*_{k(n)}$.
3. At each distinct $x_k^*$ run deterministic centered R-GEP (±β, Thm 6.3) → $\mathrm{grad}^{\rm det}_\theta\mathcal L(x_k^*)$.
4. Estimate $\mathrm{grad}\mathcal J_{\rm MAP}\approx\overline{\mathrm{grad}^{\rm det}}-\frac1T\widehat{\mathrm{Cov}}(\mathcal L(x^*),\mathrm{grad}_\theta E(x^*))$ (drop the Hessian-entropy term for symmetry-equivalent wells).

**A4. Echo PO-EP (Thm 6.12).**
1. Drive the forward system $M\ddot x+(\Gamma-G)\dot x+\nabla E=J(t)$ until it settles on its stable $T_p$-periodic orbit $x_0^*$.
2. Record $\dot x_0^*(t)$ over one period (storage $O(T_pV_\Omega d)$).
3. Form $J_{\rm echo}(t)=J(T_p-t)+2\Gamma\dot x_{\rm rev}(t)=J(T_p-t)-2\Gamma\dot x_0^*(T_p-t)$ (periodically extended).
4. Run the Echo system $M\ddot x+(\Gamma+G)\dot x+\nabla_xE(x)+\beta\nabla_x\mathcal L(x,y_{\rm tgt}(T_p-t))=J_{\rm echo}(t)$ for $\beta=\pm\beta_0$, forward in time, until periodic (stable with the same multipliers).
5. Measure $I(\pm\beta)=\frac1{T_p}\int_0^{T_p}\mathrm{grad}_\theta E(x_{{\rm echo},\pm\beta}(t);\theta)dt$; gradient $\approx[I(+\beta)-I(-\beta)]/(2\beta)$ (exact up to $O(\beta^2)$).
6. Regime choice: high $Q$ → skip the echo (naive passive EP, bias $C_{\rm PO}/Q$); moderate $Q$ → Echo; else digital Revolve checkpointing (Thm 6.8).

**A5. Volume-matched pyramid parameterisation (6.29).** $V_z=2^{D_{\rm lat}z}$; horizontal conductance $V_zw_0$; vertical $\eta_\perp V_zw_0$ (per child, C.11 convention); masses $V_z\tau_0^2$; damping $V_z\gamma_0$ with $\gamma_0/\tau_0^2\approx2\sqrt{\lambda_2}$; slow semantic heads $m_z^{\rm slow}=V_z\tau_0^2e^{2\alpha_\tau z}$. Inject forcing over $\Theta(L^D)$ surface sites or via $\mathcal R_z$.

**A6. Zero-allreduce 1-hop online AG-MG (Thm 6.14).**
1. Operator $A(U)=K_0(U)+(\delta-\lambda_1)I$, $\delta=0.01$; shift supplied by the Higgs vacuum.
2. Initialise $N_v$ random test vectors (cold) or reuse $V_{t_0}$ (warm).
3. Apply $k$ sweeps $V\leftarrow(I-r_j^{-1}A)V$, $j=1..k$, with $r_j$ the roots of the degree-$k$ Chebyshev polynomial on $[\lambda_{\rm lo},\lambda_{\rm hi}]$ in Lebedev–Finogenov order. $\lambda_{\rm hi}$ comes from local Gershgorin bounds; overflow is handled by analytical gain normalisation (no reductions) or optional per-column RMS (no cross-column reductions). No Gram–Schmidt, no per-block normalisation mid-smoothing. Use $k=k_{\rm smooth}=36$ cold, $k_{\rm warm}\approx6$–12 warm.
4. Per $2\times2$ aggregate: **Tier-1 SO+s** ($N_v=d_h$): $\Psi_c$ = rows of $V$ at child $c$; $s_{P,c}=\|\Psi_c\|_F/(\sum_{c'}\|\Psi_{c'}\|_F^2)^{1/2}$; parent frame $\bar\Psi_P$ from child 0, refined by polar Karcher alignment; $U^{(0)}_{P,c}=\Pi_{\mathrm{SO}(d_h)}(\bar\Psi_P\Psi_c^T)$; $P_{c\leftarrow P}=s_{P,c}(U^{(0)}_{P,c})^T$. **Tier-2 block-QR** ($N_v\ge2d_h$): thin QR of the $4d_h\times N_v$ block, $P_{B_P}=Q_{B_P}$. **Over-QR**: Tier-2 with $N_v=2d_h+4=12$.
5. Galerkin $A_c=P^TAP$; 2-grid (or 3-grid) cycle with $\nu=2$ smoothing, used as a preconditioner to tolerance $10^{-6}$.
6. Online: as links drift by $\epsilon_U$ per edge, refresh with $k_{\rm warm}$ sweeps from the previous $V$.

---

## 4. Independent checks I ran (scripts in `../reader-scripts/H_scripts/`)

1. `vm_pyramid.py`, `vm_scan.py`, `vm_scan2.py`, `const_scan.py` — weighted pyramid generalised eigenproblems $Ku=\lambda Mu$ (dense, NumPy).
   * Reproduced the paper's Thm 6.13 numbers *exactly* with $w_0=\tau_0=1$, per-child vertical weight $V_z/2$: 1D $L=256$: $\lambda_2=0.03352$, $\lambda_{\max}=5.1204$; 2D $L=32$: $\lambda_2=0.11662$, $\lambda_{\max}=8.9787$; $L=8,16$: 0.29289, 0.19098 (= $1-\cos(\pi/Z)$).
   * Volume-matched $\lambda_2Z^2$ for $L=8\ldots512$ (1D): 4.69, 4.78, 4.20, 3.50, 3.04, 2.72, 2.49 (2D identical at $L=8$–64).
   * Constant-weight pyramid: 1D $\lambda_2L\to\approx2.0$ ($L=32$–1024); 2D $\lambda_2L^2/\log_2L\approx7.0$ ($L=8$–64).
2. `echo_test.py` — 2-DOF forced nonlinear gyroscopic oscillator. Confirms the Echo PO-EP gradient (rel. err $8.7\times10^{-9}$ at $Q=1.5$, $9.8\times10^{-11}$ at $Q=21$), the naive passive bias (20.5 %, 2.5 %), monodromy identity (6.27) to $10^{-13}$, identical Floquet moduli, and that the free Echo orbit equals $x_{\rm rev}$ to $3\times10^{-12}$.
3. `split_test.py` — 1D double well $E=(x^2-1)^2+\theta x$, $\mathcal L=x$, $T=0.35$, 20,000 CRN pairs, $T_{\rm sim}=60$. Var(CRN-FD)·|β| ≈ 1.56–1.87 for β ∈ {0.08, …, 0.005} (Ω(1/|β|) confirmed); $p_{\rm split}/|\beta|\approx2.2$–2.6; FD mean ≈ true gradient −2.527 (unbiased, noisy); the score-covariance per-sample variance is 1.57, independent of β.

---

## 5. Consolidated concerns (severity)

1. **(major)** Thm 6.14 Part 3: the "independent of system volume $L^2$" warm-start bound needs an $L$-uniform gap $\Delta_{\rm gap}$ at $\lambda_{\rm lo}$. For π-flux the first excited level $\delta+(2\pi/L)^2/\sqrt2$ crosses $\lambda_{\rm lo}=0.12$ near $L=16$ and tends to $\delta$ as $L$ grows (paper's own Thm 4.5/Remark 4.7), so the gap is not uniform. The only warm-start test ($L=12$) sits in the gapped regime. The main-text formula also omits $\Delta_{\rm gap}$.
2. **(major)** Thm 6.10: hidden normalisability assumption. $E$ is bounded in the gate logits $q$, so $e^{-E/T}$ is not integrable over $\mathbb R^{|\mathcal E|}$ and $Z(\theta)=\infty$ unless $q$ is confined. Regime A also leaves the exponential barrier-mixing cost ($T_{\rm mix}\propto e^{\Delta E_b/T}$) untouched; "low-variance multi-well learning" removes the β-variance wall, not the sampling wall.
3. (minor) Thm 6.9 proof: intra-basin fluctuations are $O(1)$, not $O(\beta)$, and $\Delta g$ is ill-defined for non-constant $\mathrm{grad}_\theta E$ (repair: conditional mean + Jensen). The $p_{\rm split}$ hypothesis is in fact implied (as a lower bound) by the coupling inequality — a stronger result than stated.
4. (minor) False side claim: Levi-Civita parallel transport on bi-invariant SO(d) is $\mathrm{Ad}_{\exp(-s\Omega/2)}$, not the identity, in left-invariant coordinates. Harmless for marginal preservation.
5. (minor) Thm 6.10 Part 3: "$O(T_{\rm ent})$" is $O(1)$ in $T$; its vanishing needs equal $\mathrm{grad}_\theta\ln\det\mathrm{Hess}$ across basins; $\mathcal J_{\rm MAP}\ne\mathcal J_T$, so row 4's 16.2× compares different targets.
6. (minor) Table 10: rows 1–2 "bias" is within 1.4–1.6 SE (not significant); single β (cannot test the 1/|β| law); model under-specified ("1.2/40 splits", "matched chain budget", form of $\mathcal L$); the footnote's "exact" broadening factor is unverifiable.
7. (minor) Thm 6.12: the $|\rho_k|<1$ hypothesis excludes autonomous limit cycles (trivial multiplier 1, phase condition) mentioned in the lead-in, and is violated by the conservative limit $\Gamma=0$ invoked in Part 1. Non-resonance ($\mathcal D_0$ invertible) is hidden in Part 3; $C_{\rm PO}$ is uncharacterised; orbit dependence on $Q$ is ignored.
8. (minor) Thm 6.13: Part 1 is unproved, loose, and internally inconsistent (1D Cheeger count). $T_{\rm eq}=\Theta(\log L)$ needs damping tuned to $2\sqrt{\lambda_2}$. Hybrid-cell preservation is asserted only. The vertical-weight convention differs by $b^D$ between (3.16) and C.11, and $\eta_\perp,w_0,\tau_0$ are never stated (the reported numbers correspond to per-child vertical weight $V_zw_0/2$).
9. (minor) Thm 6.14 Part 1: "bit-for-bit reduction to the locked v1.0 cell" holds only for the Slot-0 scaling-edge part of (3.16).
10. (minor) Thm 6.14 Part 2 is empirical only; zero-GS Mode II is shown only to $L=20$, with speedups decreasing 139.7× → 108.7× → 67.4× for $L=8,16,20$. §4 Remark 4.7 says cold setups resolving the low band at $L=64$ need polynomial degree $O(L)$.
11. (minor) Unexplained: the 36-sweep cold rebuild (96 iterations, 20.5×, $L=12$) vs Table 11 cold builds with $k_{\rm smooth}=36$ (14–29 iterations). The method used is unspecified.
12. (minor) Thm 6.14 hypothesis: the self-tuned $-\lambda_1$ shift relies on Thm 3.19's uniform-norm vacuum (vertex-transitive backgrounds) and does not cover domain_wall/haar_glass. How $\lambda_1$ was obtained "with zero eigensolver" is unspecified, and the scheme presupposes a relaxed Higgs vacuum.
13. (minor) §6.4 lead-in: the RG scalings are tree-level only; $E_s^\perp$ and "DNSD" are undefined in the text.
14. (minor) Gate D1 "$\lambda_{\max}<2/h$" is a first-order CFL form; for second-order leapfrog dynamics it should be $\lambda_{\max}<4/h^2$.
15. (cosmetic) Table 11 haar_glass 32.3× vs 2412/74 = 32.6×; Remark 6.11's "1D" Lorentz forcing ($1\times1$ skew = 0); list-numbering and superscript rendering glitches.

---

## 6. Notation glossary (this range)

| Symbol | Meaning |
|---|---|
| $\mathcal J_T(\theta)$ | Boltzmann risk $\mathbb E_{x\sim p_\theta}[\mathcal L(x)]$ |
| $p_\theta(x)$ | Gibbs density $\propto e^{-E(x;\theta)/T}$ on $\mathcal M$ (marginal); joint $\propto e^{-(\frac12v^TMv+E)/T}$ |
| $T$ | temperature (Langevin noise level) |
| $\beta$ | EP nudge strength; $X^{\pm\beta}$ chains for $E\pm\beta\mathcal L$ |
| $\hat g_{\rm FD}(\beta)$ | paired finite-difference gradient estimator |
| $\mathcal B_1,\mathcal B_2$ | macroscopic basins; $\Delta E_b$ Kramers barrier height |
| $\Delta g$ | parameter-gradient jump between basins |
| $T_{\rm mix}$, $T_{\rm sim}$ | mixing time $\propto e^{\Delta E_b/T}$; simulation horizon $\Theta(T_{\rm mix})$ |
| $p_{\rm split}$, $c_{\rm split}$ | basin-splitting probability of a coupled pair; its slope in $|\beta|$ |
| $E_{\pm1},E_0$ | split / non-split outcome events (C.8) |
| CRN | common random numbers coupling |
| $U^\pm$, $\Omega$, $e_{\rm geo}$, $r_{\rm sync}$, $\{E_a\}$ | coupled SO(d) states, log of relative rotation, unit geodesic direction, synchronous-coupling radius, basis of $\mathfrak{so}(d)$ |
| $W_\phi,W_q,W_{\mathfrak{so}(d_c)}$ | Brownian motions in $\phi$, $q$, Lie algebra |
| $M,\Gamma,G(U)$ | mass (SPD), damping (SPD), gyroscopic skew operator |
| $\eta_q,\eta_U$ | relaxation rates of gates/links |
| $\mathcal L^*_{\rm FP}$ | Fokker–Planck operator |
| $\mu_{\rm Haar}$ | bi-invariant Haar measure |
| $Z(\theta)$, $Z_k$ | partition function; Laplace basin partition function $(2\pi T)^{\dim\mathcal M/2}(\det\mathrm{Hess})^{-1/2}$ |
| $\mathcal J_{\rm MAP}$, $x_k^*$, $\pi_k$ | quenched mixture risk, basin minima, basin weights |
| $O(T_{\rm ent})$ | basin-Hessian (curvature-entropy) correction $-\frac12\mathrm{Cov}_\pi(\mathcal L,\mathrm{grad}_\theta\ln\det\mathrm{Hess})$ |
| $\bar{\mathcal L}$ | running loss baseline (Regime A); also period-averaged objective $\frac1{T_p}\int\mathcal L$ (Thm 6.12) — same symbol, two meanings |
| $J_{\rm curl}$ | antisymmetric position-space drift matrix (Remark 6.11) |
| $\tilde\gamma(z)=\gamma_z/m(z)$ | mass-normalised damping (Thm 6.4) |
| $T_p$, $\omega_0=2\pi/T_p$ | pacemaker period, angular frequency |
| $x_0^*(t)$, $x_{\rm rev}(t)$ | periodic orbit; time-reversed orbit $x_0^*(T_p-t)$ |
| $y_{\rm tgt}(t)$ | periodic target signal |
| $\mathcal D,\mathcal D^\dagger,\mathcal D_0,\mathcal D_{\rm echo}$ | linearised periodic operator, its periodic adjoint, the self-adjoint part, linearised Echo operator |
| $H(x)$ | Hessian $\nabla_x^2E$ |
| $\rho_k$ | Floquet multipliers |
| $\Phi_{\mathcal D}(T_p)$ | monodromy matrix of $\mathcal D u=0$ in $(u,\dot u)$ |
| $J_{\rm Lag}$, $R$ | Lagrange-concomitant pairing matrix; velocity-reversal involution |
| $J_{\rm echo}$ | open-loop Echo drive $J(T_p-t)+2\Gamma\dot x_{\rm rev}$ |
| $Q=\omega_0m/\gamma$, $\hat\Gamma$, $C_{\rm PO}$ | quality factor; normalised damping; orbit-dependent bias constant |
| $T_{\rm settle}$ | settling time of the Echo system |
| $\mathcal R_z$, $\alpha_{P,c}$ | gauge-covariant block-spin restriction and its weights |
| $W_{IJ}$, $\Pi_{\mathrm{SO}(d_h)}$ | fine path-sum staple; SO polar projection (argmax tr) |
| $\Delta_\phi$, $\lambda_z$, $\beta_{\rm comp}(z)$ | canonical dimension; depth-$z$ quartic coupling; plaquette coupling |
| $D_{\rm lat}$, $V_z=b_{\rm rg}^{D_{\rm lat}z}$ | base-lattice dimension; volume weight |
| $w_\parallel(z),w_\perp(z),\eta_\perp,w_0,\tau_0,\gamma_0$ | volume-matched conductances, vertical ratio, base scales |
| $K$, $\lambda_2(M^{-1}K)$, $\lambda_{\max}$ | stiffness (weighted Laplacian), Neumann generalised Fiedler eigenvalue, max stiffness |
| $T_{\rm eq}$ | equilibration (settling) time |
| $\kappa_{\rm pin}$ | Dirichlet pin stiffness |
| $M_{\rm tot},M_{\rm sub}(c)$ | total / subtree mass |
| $A(U)$, $K_0(U)$, $\lambda_1$, $\delta$ | critical shifted operator, covariant Laplacian, its ground eigenvalue, shift (=0.01) |
| $N_v$, $V$, $k_{\rm smooth}$, $k_{\rm warm}$, $k_{\rm cold}$ | test-vector width, test vectors, Chebyshev sweep counts |
| $[\lambda_{\rm lo},\lambda_{\rm hi}]$, $r_j$ | Chebyshev damping interval; Chebyshev roots (Lebedev–Finogenov ordering) |
| $\rho_{\rm cheb}$, $\kappa_{\rm hi}$ | Chebyshev contraction $(\sqrt\kappa-1)/(\sqrt\kappa+1)$, $\kappa_{\rm hi}=\lambda_{\rm hi}/\lambda_{\rm lo}$ |
| $P_{B_P}$, $P_{c\leftarrow P}$, $s_{P,c}$, $U^{(0)}_{P,c}$, $\Psi_c$, $\bar\Psi_P$ | block prolongator, child block, scalar weight, aligned frame, child test-vector matrix, parent frame |
| Tier-1 SO+s / Tier-2 / Over-QR | factorised single-slot ($N_v=d_h$) / block-QR ($N_v\ge2d_h$) / oversampled QR ($N_v=12$) |
| $\epsilon_U$, $\Delta_{\rm gap}$, $\varepsilon_{\rm tol}$ | per-edge link drift, spectral gap at $\lambda_{\rm lo}$, tolerance |
| $A_c$, min Cap, $\rho_{\rm MG}$, $\nu$ | Galerkin coarse operator, low-mode capture, MG contraction, smoothing sweeps |
| $E^{\perp,\rm Tier\text{-}1}_{\rm RG}$, $E^{\perp(P)}_{\rm RG}$ | Tier-1 weighted cell (6.31); locked v1.0 hybrid cell (3.16) |
| $\mathrm{Pe}_{\rm gyro}$ | gyroscopic Péclet number (6.11) |
| $\eta_{\rm pack}$, $N_{\rm freq}$, $\lambda_0$, $a$, $H$ | packing constant, IMD3 frequency-channel cap, wavelength, lattice spacing, number of heads |

---

## 7. Cross-references

* §3: Def. 3.3 and eqs. (3.4)–(3.13) (fields, masses $4^z\tau_0^2$, dynamics, $G(U)$); Thm 3.4 (zero-work gyroscopic coupling); Thm 3.7/eq. (3.16) (hybrid MH-FatRG cell, Slot-0/Slot-1); Thm 3.19/eq. (3.33) (Higgs vacuum $\|\phi^*\|^2=1-c^2\lambda_{\min}/\lambda$, anti-vanishing disagreement, DNSD); Table 2.
* §4.2: eq. (4.6) ($A_0$, $\mu_{\rm crit}=0.01$); Thm 4.5 (π-flux two-valley degeneracy $2d_h$, low-band dispersion); Thm 4.6 (Formulation A/B, Tier-1 match at $s=\frac12$); Remark 4.7 (Mode I vs Mode II Pareto frontier, 8–12-sweep warm start, 84.3×); Algorithm 2; Table 4 (capture definition); Thm 4.8 (spin-glass hard wall; inter-basin crossing requires §6 Langevin).
* §5: IMD3 band cap $N_{\rm freq}$, FDM orbits; Remark 6.11 "in strict alignment with Section 5".
* §6.1–6.2: Prop. 6.1 (Riemannian gradient/Hessian), Thm 6.2 (gauge-orbit nullspace, anchors R1/R2), Thm 6.3 (deterministic centered R-GEP, used in Regime B), Thm 6.4 (Hopf suppression, cyclotron slowing, $\mathrm{Pe}_{\rm gyro}$, uses Thm 6.13's $4^z$ prefactors), Thm 6.8 (Revolve adjoint; Gate D3).
* §7: Table 12 rows "4, 6 (Thms 4.5, 4.6, 6.14)" and "6 (Thms 6.3, 6.10, 6.12)"; §7.2 hard wall 4 (24×–61× linear intra-basin speedups on Haar glasses — 24.1–32.3× from Table 11 plus 45.5–61.5× from §4 Table 4); §7.3 Gate A (work $O(N\log N\cdot dd_h^2)$), Gate B (localised score-covariance control variates); Table 13 Gate 0 (reference solver including AG-MG + Score-Cov R-GEP).
* Abstract (v) and §1 contribution 5, §2.6–2.7 (Echo backprop, reflection couplings, score/flow EP) summarise this range.
