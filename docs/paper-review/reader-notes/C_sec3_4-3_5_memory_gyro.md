> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader C — §3.4–3.5 (pp. 14–19) and Appendix A.6–A.13 (pp. 57–62)

**Paper:** *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*.
**Scope of this file:** the curvature–memory clash (§3.4 intro), Theorem 3.11, Lemma 3.12, Remark 3.13, Theorem 3.14, the Rodrigues write (3.28), Theorem 3.15 (§3.4); Proposition 3.16, Theorem 3.17, Remark 3.18, Theorem 3.19, Proposition 3.20, Theorem 3.21 (§3.5); with the appendix proofs A.6–A.13.
**Pages read as images:** 1, 8–19, 57–62 (pp. 14–19 and 57–62 also re-rendered at 200 dpi and zoomed). Text extraction was used only to search (e.g. pp. 33, 37, 46–48, 67–68, 72 for cross-references).
**Independent checks:** I re-derived every closed-form claim by hand and ran FP64 scripts, saved in `../reader-scripts/C_scripts/` (`check34*.py`, `check312.py`, `check_landscape.py`, `check314*.py`, `check327.py`, `check315*.py`, `check35.py`, `check320.py`, `check321.py`). Results are marked **[my check]** and kept separate from what the paper claims.

**Rendering note.** Every enumerated list in this range starts with an empty "1." (a Typst glitch), so the visible items are numbered 2, 3, 4…. The paper's own cross-references (e.g. "Theorem 3.14(3)") and the appendix use **logical** numbering (1), (2), (3). I use logical numbering throughout: for example, Theorem 3.14 (1) = contraction, (2) = saddle-node threshold, (3) = general-direction extension (shown as items "2, 3, 4" in the PDF).

---

## 0. Background objects used in this range (from §3.2, pp. 9–11)

- **Fiber split (Def. 3.3, eq. 3.2):** $\mathbb R^{d_z}=\mathbb R^{d_{\rm sig}}\oplus\bigoplus_{k=1}^{K_m}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_c}\mathbb R^{d_c}$ with $d_{\rm sig},d_m,d_c\in\{4,6,8\}$; $d_m=6$ for the embedding $\rho:S_5\hookrightarrow SO(6)$. Links are $U_{ij}=\mathrm{blockdiag}(U^{\rm sig},\{U^{{\rm mem},(k)}\},\{U^{{\rm comp},(r)}\})\in SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$, with $U_{ij}=U_{ji}^T$.
- **Embedding $\rho$ (defined in A.14, p. 62):** $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\ \mathrm{sgn}\,\sigma)\in SO(6)$, where $P_\sigma$ is the $5\times5$ permutation matrix. So $\rho(S_5)\subset B_6^+$, the signed permutation matrices of determinant $+1$.
- **Lyapunov functional (3.5):** $L=K(v)+E(\phi,w,U)$ with $K=\tfrac12\sum_i\langle v_i,M_iv_i\rangle$. $E$ is the sum of the Higgs term $E_{\rm pot}$, the horizontal strain $E_s^\parallel=\frac{c^2}{2}\sum_{\{i,j\}}\sum_s w^{(s)}_{ij}\|\phi^{(s)}_i-U^{(s)}_{ij}\phi^{(s)}_j\|^2$, the inter-layer cell energy $E^\perp_{\rm RG}$, the Wilson term $E^{\rm comp}_{\rm YM}$ (3.7), the discrete crystal term $E^{\rm mem}_{\rm disc}$ (3.8), the spectral anchor $E^{\rm spec}_{\rm anchor}$ (3.9), the KL gate $E^{\rm comp}_{\rm gate}$ (3.10), the clause term $E^{(3)}_{\rm cell}$, and the boundary-only coupling $E_{\rm mc}$.
  - Higgs term: $E_{\rm pot}=\sum_i\sum_s\big[\tfrac{\lambda^{(s)}_i}{4}(\|\phi^{(s)}_i\|^2-1)^2+\tfrac12\phi^{(s)T}_iA^{(s)}_i\phi^{(s)}_i\big]$, with $A^{\rm mem}_i=\alpha^{\rm mem}(z_i)I$.
  - (3.7) Wilson: $E^{\rm comp}_{\rm YM}=\sum_p\sum_r\beta_{\rm comp}(z_p)\big(d_c-\mathrm{tr}(H^{(r)}_p H^{{\rm base},(r)T}_p)\big)$.
  - (3.8) Crystal: $E^{\rm mem}_{\rm disc}=\frac{\mu_{\rm disc}}4\sum_e\sum_k\big(d_m-\sum_{a,b}(U^{{\rm mem},(k)}_{e,ab})^4\big)$.
  - (3.9) Anchor: $E^{\rm spec}_{\rm anchor}=-\frac12\sum_e\sum_r\mu^{\rm comp}_U(z_e)\ln\det\big(c_UI_{d_c}+\mathrm{sym}(U^{{\rm comp},(r)T}_eU^{{\rm base},(r)}_e)\big)$ with $c_U>1$ (default $1.1$).
  - (3.10) Gate: $E^{\rm comp}_{\rm gate}=\sum_e\mu_{w(z_e)}D_{\rm KL}(\tilde w_e\,\|\,\tilde w^{\rm base}_e)$; $w_e=w_{\min}+\Delta w\,\tilde w_e$ and $\tilde w_e=\sigma(q_e)$ (3.4).
- **Table 2 (locked sector parameters):** sig: $\beta=0,\mu_{\rm disc}=0$, slow prior $\mu_U$. mem: $\beta=0$, $\mu_{\rm disc}>0$ ($\epsilon_{\rm mem}<\frac12$), $\mu_U=0$, interior $A=\alpha^{\rm mem}(z)I$. comp: $\beta>0$, $\mu_{\rm disc}=0$, $\mu_U>0$ (log-det).
- **Equations of motion (3.11)–(3.13):** $M_i\dot v_i=-\nabla_{\phi_i}E-\Gamma_iv_i+(G(U)v)_i+J_i(t)$, $\dot q_e=-\eta_q\nabla_{q_e}E$, $\dot U_e=-\eta_U\,\mathrm{grad}_{U_e}E=-\eta_UU_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E)$, with $(G(U)v)_i=\Omega^{\rm gyro}_iv_i+\sum_{j}\kappa_{ij}U_{ij}v_j$, $\Omega^{\rm gyro}$ skew and $\kappa_{ji}=-\kappa_{ij}$. Theorem 3.4 states $G$ does zero work and $\dot L\le0$.
- **Volume-matched scaling (3.20):** $m(z)=4^z\tau_0^2e^{2\alpha_\tau z}$ and $\gamma(z)=4^z\gamma_0e^{-\alpha_\gamma z}$.
- **Conventions:** $\mathrm{skew}(X)=\frac12(X-X^T)$, $\mathrm{sym}(X)=\frac12(X+X^T)$. The metric on $T_USO(d)$ is $\langle U\Omega_1,U\Omega_2\rangle=\mathrm{tr}(\Omega_1^T\Omega_2)$ (Frobenius, bi-invariant), and $\mathrm{grad}f=U\,\mathrm{skew}(U^T\nabla f)$.

---

## 1. §3.4 — The curvature–memory clash (p. 14, unnumbered list)

**Question posed:** why must mem and comp sit in separate gauge sectors, with $(\beta^{\rm mem},\mu^{\rm mem}_U)=(0,0)$ and $\mu^{\rm comp}_{\rm disc}=0$?

**Test setup:** one interior 3D cubic edge carries both $E^{\rm comp}_{\rm YM}$ (with $H^{\rm base}_p=I_6$) and $E^{\rm mem}_{\rm disc}$. The edge has $N_p=4$ incident plaquettes, and every other link is $I_6$. Each plaquette holonomy then equals $U$ (or $U^T$, which has the same trace), so $E_{\rm YM}=4\beta(6-\mathrm{tr}\,U)$.

**Mechanism (i): second-order saddle destabilization of transpositions.**
- $P=\rho((12))=\exp(\pi K)$ with $K=\hat a\hat b^T-\hat b\hat a^T$, $\hat a=(e_1-e_2)/\sqrt2$, $\hat b=e_6$. Indeed $\exp(\pi K)=I-2(\hat a\hat a^T+\hat b\hat b^T)$ is symmetric, so $\mathrm{skew}(P)=0$ and the first-order Wilson torque vanishes.
- Along $U(\theta)=\exp(\theta K)$: $\frac{d^2E_{\rm YM}}{d\theta^2}\big|_{\pi}=-8\beta$ and $\frac{d^2V_{\rm disc}}{d\theta^2}\big|_{\pi}=+2\mu_{\rm disc}$. The transposition is therefore an unstable saddle when $\beta/\mu_{\rm disc}>\frac14$.
- **Derivation [my check, by hand and FD]:** $\mathrm{tr}\,U(\theta)=4+2\cos\theta$, so $E_{\rm YM}=4\beta(2-2\cos\theta)$ and the second derivative at $\pi$ is $-8\beta$. For $V$, put $\theta=\pi+t$: $S_4=6-4t^2+O(t^4)$, so $V=\mu t^2$ and $V''=2\mu$. FD gives $-7.99999995$ and $1.99999999$. $K$ is also the most destabilizing direction: at $P$, $-\mathrm{tr}(P\Omega^2)=\|\Omega\|^2-2(\|\Omega\hat a\|^2+\|\Omega\hat b\|^2)$, which is minimized relative to $\|\Omega\|^2$ along $K$. Since $\mathrm{Hess}V_{\rm disc}(P)=\mu I$ is isotropic, the threshold $1/4$ is **exact** for this configuration (derived, not asserted).

**Mechanism (ii): first-order torque erasure of 5-cycles.**
- $C_5=\rho((12345))$ has eigenangles $\{\pm2\pi/5,\pm4\pi/5,0,0\}$.
- First-order Wilson torque per plaquette per unit $\beta$: $\|\mathrm{skew}(C_5)\|_F=\sqrt{2(\sin^2\frac{2\pi}5+\sin^2\frac{4\pi}5)}=\sqrt{5/2}\approx1.5811$. This uses $\mathrm{grad}\,\beta(d-\mathrm{tr}U)=\beta U\,\mathrm{skew}(U)$.
- FP64 claims: $C_5$ is erased to $I_6$ once $4\beta/\mu_{\rm disc}\ge0.40$ ($\beta/\mu\ge0.10$); the off-grid bias is $\|U-C_5\|_F=0.606$ at $\beta/\mu=0.08$. "Identically, any anchor $\mu_U/\mu_{\rm disc}\ge0.40$ erases $C_5$."
- **[my check]** I ran RGD from $C_5$ on $V_{\rm disc}+4\beta(6-\mathrm{tr}U)$.
  - Bias at $\beta/\mu=0.08$: $0.6056$, matching the paper.
  - Erasure threshold by bisection: $\beta/\mu=0.09497$, i.e. $4\beta/\mu=0.3799$, consistent with "≥ 0.40".
  - Anchor: with a trace-type anchor $\mu_U(6-\mathrm{tr}U)$ the threshold is the same, $0.380$, consistent with the claim. With the paper's own log-det anchor (3.9) at $c_U=1.1$, erasure needs $\mu_U/\mu_{\rm disc}\approx0.7354$. At $0.40$ there is only a bias of $0.521$, not erasure. The anchor sentence is therefore true only for an unspecified trace-type anchor.
- **Nuance:** the clash is quantitative, not absolute. For $\beta/\mu<0.095$, $C_5$ survives with a bias (for example $0.33$ at $\beta/\mu=0.05$), and rounding would still recover it. Transpositions stay stable minima for $\beta/\mu<1/4$. The paper's real point is that exact zero-bias attractors need $\beta^{\rm mem}=0$.

---

## 2. Theorem 3.11 — Conflict-free tri-sector separation and flat-bundle cohomological complement (p. 14–15; proof end of A.6, p. 58)

**(a) Statement.** Under Def. 3.3 with $(\beta^{\rm mem},\mu^{\rm mem}_U)=(0,0)$, $\mu^{\rm mem}_{\rm disc}>0$, $(\beta^{\rm comp},\mu^{\rm comp}_U)>(0,0)$, $\mu^{\rm comp}_{\rm disc}=0$:
1. Every $P\in B^+_{d_m}:=\{P\in SO(d_m):P_{ab}\in\{0,\pm1\}\}$ (which contains all 120 elements of $\rho(S_5)\subset B^+_6$) is an exact zero-energy, zero-torque global minimum of $E^{\rm mem}_{\rm disc}$, with isotropic Hessian $\mu_{\rm disc}I_{d_m(d_m-1)/2}$.
2. Anti-rotational escape on mem is enforced without $E^{\rm comp}_{\rm YM}$ or manual freezing whenever $\epsilon_{\rm mem}<\frac12$ (Thm 3.14). Meanwhile comp keeps Bianchi curvature conservation (Thm 3.5) and suffers no $O(1/\mu_{\rm disc})$ equilibrium-propagation gradient extinction (§6).
3. **Cohomological complement (continuous memory at $\beta>0$).** On a complex $\mathcal K$ with non-trivial $\pi_1(\mathcal K)$ ("non-contractible handles or boundary-anchored dual cuts $\Sigma^*$"), flat connections ($H_p=I$ on every contractible plaquette, $E^{\rm comp}_{\rm YM}\equiv0$) still parameterize the character variety $\mathrm{Hom}(\pi_1(\mathcal K),SO(d))/SO(d)$. Continuous memory lives in flat non-trivial holonomy; logical contradictions live in local 2-form curvature ($H_p\ne H^{\rm base}_p$).

**(b) Meaning.** Giving mem no Wilson term and no anchor makes its only link potential the ℓ4 crystal. Each signed permutation is then an exact, unbiased attractor. comp keeps curvature, which serves as the contradiction detector. Item 3 notes that even comp can hold continuous information in holonomy around non-contractible loops without paying Wilson energy.

**(c) Proof (A.6, last paragraph).** The proof compiles earlier facts. Setting $\beta^{\rm mem}=\mu^{\rm mem}_U=0$ removes all Wilson and anchor torques. Lemma 3.12 then gives item 1, Thm 3.14 gives the lock, and Thm 3.5 protects comp. For item 3, holonomy along non-contractible cycles defines a conjugacy class in $\mathrm{Hom}(\pi_1,SO(d))/SO(d)$ even when every contractible plaquette is flat.

**(d) Rigor.**
- This is a summary theorem, not a new result.
- Item 1 is complete via Lemma 3.12. Item 2 is only as strong as Thm 3.14 (whose general-direction part is conditional) and §6.
- Item 3 is the standard correspondence between flat connections modulo gauge and $\mathrm{Hom}(\pi_1,G)/G$ (holonomy/monodromy theorem; on a lattice, a spanning-tree gauge fix). The paper asserts only the holonomy direction; surjectivity is standard but not shown.
- **Concerns.**
  - The paper's own $\mathcal K$ (Def. 3.1: an open-boundary $X_0\times Y_0$ pyramid with all squares, triangles and trapezoids filled) is simply connected. On it the character variety is a point, so item 3 is vacuous unless the complex is changed.
  - "$\Sigma^*$" (boundary-anchored dual cuts) is defined nowhere in the paper.
  - comp also carries the anchor ($\mu^{\rm comp}_U>0$), which penalizes any $U\neq U^{\rm base}$. Flat non-trivial holonomy is therefore not a zero mode of the full comp energy unless it is built into $U^{\rm base}$.
  - Item 1 holds for $E_{\rm disc}$ alone. With live matter strain, the equilibrium shifts by $\theta_{\rm eq}\approx\frac{\epsilon}{2}\sin\psi$ (Thm 3.14).

**(e) Numerics:** none specific (see Lemma 3.12 and Thm 3.14).

---

## 3. Lemma 3.12 — Exact Riemannian geometry and uncoupled landscape of $V_{\rm disc}$ on $SO(d)$ (p. 15; proof A.6, pp. 57–58)

Here $V_{\rm disc}(U):=\frac{\mu_{\rm disc}}4\big(d-\sum_{a,b}U_{ab}^4\big)$, $M:=U^TU^{\odot3}$ (elementwise cube) and $S_4:=\sum_{ab}U_{ab}^4$.

**(a) Statement.**
1. $V_{\rm disc}\ge0$, with equality iff $U\in B_d^+$. $|B_d^+|=2^{d-1}d!$, so $|B_6^+|=23{,}040$.
2. Gradient and Hessian, eq. (3.24):
$$\mathrm{grad}V_{\rm disc}(U)=-\mu_{\rm disc}U\,\mathrm{skew}(M),\qquad \mathrm{Hess}V_{\rm disc}(U)[\Omega,\Omega]=\mu_{\rm disc}\Big[\mathrm{tr}(\Omega^T\mathrm{sym}(M)\Omega)-3\sum_{a,b}U^2_{ab}(U\Omega)^2_{ab}\Big].$$
At every $P\in B_d^+$, $\mathrm{Hess}V(P)=\mu_{\rm disc}I_{d(d-1)/2}$. At any stationary point, $\mathrm{tr}\,\mathrm{Hess}V(U)=\mu_{\rm disc}\big(\frac{d+2}2S_4-\frac32d\big)$.
3. By the global benign-landscape results for ℓ4 maximization on $O(d)$ (Zhai et al. 2020; Boumal 2024; Jin 2026) and row-sign-flip invariance, $V_{\rm disc}$ has no spurious local minima on $SO(d)$. Every critical point outside $B_d^+$ has a strictly negative Hessian eigenvalue (strict-saddle property).

**(b) Meaning.** The memory potential is a crystal whose minima are exactly the hyperoctahedral rotation group. It has identical curvature $\mu_{\rm disc}$ in every direction at each minimum and, as claimed, no traps. This is what makes "regeneration" (gradient flow back to the nearest signed permutation) well defined.

**(c) Proof (A.6).**
- Item 1: each row is a unit vector, so $U_{ab}^4\le U_{ab}^2$, with equality iff $U_{ab}\in\{0,\pm1\}$. Hence $S_4\le d$, with equality iff $U$ is a signed permutation.
- Gradient: along the geodesic $\gamma(t)=U\exp(t\Omega)$, $\frac{d}{dt}V=-\mu\sum U^3_{ab}(U\Omega)_{ab}=-\mu\,\mathrm{tr}(M^T\Omega)$. Since $\mathrm{tr}(M^T\Omega)=\langle\Omega,\mathrm{skew}(M)\rangle_F=\langle U\,\mathrm{skew}(M),U\Omega\rangle$, this gives $\mathrm{grad}V=-\mu U\,\mathrm{skew}(M)$.
- Hessian: geodesics have zero covariant acceleration, so $\frac{d^2}{dt^2}V(\gamma)=\mathrm{Hess}[\Omega,\Omega]$. Computing, $\frac{d^2}{dt^2}V=-\mu[3\sum U^2_{ab}(U\Omega)^2_{ab}+\mathrm{tr}(M^T\Omega^2)]$, and $\mathrm{tr}(M^T\Omega^2)=-\mathrm{tr}(\Omega^T\mathrm{sym}(M)\Omega)$ because $\Omega^2=-\Omega^T\Omega$ is symmetric.
- At $P$: $B_d^+$-invariance reduces to $U=I$, where $M=I$ and $(U\Omega)_{aa}=0$. So $\mathrm{Hess}=\mu\|\Omega\|_F^2$.
- Trace at a stationary point ($M=M^T$, so $\mathrm{tr}M=S_4$), summed over the orthonormal basis $E_{pq}=(e_pe_q^T-e_qe_p^T)/\sqrt2$:
  - $\sum_{p<q}\mathrm{tr}(E_{pq}^TME_{pq})=\frac{d-1}2S_4$;
  - $\sum_{p<q}\sum_{ab}U^2_{ab}(UE_{pq})^2_{ab}=\frac12(d-S_4)$;
  - hence $\mathrm{tr}=\mu[\frac{d-1}2S_4-\frac32(d-S_4)]=\mu(\frac{d+2}2S_4-\frac32d)$.
- Item 3: "proved by Boumal (2024) and Jin (2026) (settling Zhai et al., 2020)". It transfers to $SO(d)$ because $V(\mathrm{diag}(-1,1,\dots)U)=V(U)$ maps the two components of $O(d)$ isometrically.

**(d) Rigor.**
- Items 1–2 are complete and correct; I verified them by hand and FD. Item 2 is standard Riemannian calculus on a bi-invariant Lie group.
- Item 3 is not proved in the paper. It relies on citations:
  - Boumal (2024) is a blog post, "Race to the Bottom" (OPTIM@EPFL), Dec 30, 2024 (per a web search; content not checked).
  - Jin (2026) is arXiv:2607.12431, "Local Maxima of the Entrywise ℓ4 Norm on the Orthogonal Group" (exists per web search; content not checked).
  - Neither is peer-reviewed. Zhai et al. (JMLR 2020) proved results about the global optima but did not establish the full landscape.
- The stronger strict-saddle wording ("at least one strictly negative eigenvalue at every non-minimal critical point") should be checked against those sources.

**(e) Numerics [my check].**
- (3.24) agrees with FD: $1.330667$ vs $1.330667$. The gradient agrees to $10^{-8}$.
- At $I$, all Hessian eigenvalues are exactly $1$.
- The trace formula matches at the Householder stationary points for $d=4,\dots,16$.
- 200/150/100 Haar starts on SO(6)/SO(8)/SO(10) with Cayley RGD all reached $B_d^+$ ($\max V<4\times10^{-15}$). This is consistent with no spurious minima.

---

## 4. Remark 3.13 — Degenerate Householder saddles at $d=6$ and a high-$d$ Givens caution (p. 15)

**(a) Statement.**
- For $U_d=\mathrm{diag}(-1,1,\dots,1)(I_d-\frac2d\mathbf 1\mathbf 1^T)\in SO(d)$, individual elementary Givens diagonal curvatures become strictly positive for $d\ge8$ ($H_{12}=+\frac18$ at $d=8$).
- Coupled multi-plane eigenvectors keep $d-1$ strictly negative eigenvalues: $\lambda_{\min}=-0.500$ at $d=8$ and $-0.3125$ at $d=16$.
- At $d=6$, $U_6$ is a degenerate strict saddle with 5 negative eigenvalues ($\lambda_{\min}=-5/9$) and 10 zero eigenvalues.
- FP64 sweeps from 550 Haar inits across SO(6), SO(8), SO(10), plus 1,120 audit starts, give zero spurious minima. Exact initialization on the stable manifold of $U_6$ needs a tiny perturbation to escape quickly.

**(b) Meaning.** A coordinate-by-coordinate (Givens) curvature test can wrongly certify a saddle as a minimum in high $d$. The full Hessian is needed. At $d_m=6$ (the operating dimension) the Householder saddle is degenerate, so escape from near it can be slow.

**(c) Proof:** none; numerical remark.

**(d) Rigor.** These are numerical facts, and I reproduced all of them [my check, `check312.py`]:
- $U_d$ is stationary ($\|\mathrm{grad}\|\le10^{-16}$).
- $d=6$: 5 negative, 10 zero, 0 positive; $\lambda_{\min}=-0.55556=-5/9$.
- $d=8$: 7 negative, $\lambda_{\min}=-0.5$. $d=16$: 15 negative, $\lambda_{\min}=-0.3125$. $d=7$: 6 negative.
- **Normalization inconsistency (minor).** The $\lambda$ values are eigenvalues in the Frobenius-orthonormal basis $E_{pq}$. In that basis the Givens diagonal at $d=8$ is $1/16$. The quoted $H_{12}=1/8$ is the second derivative in the unnormalized Givens angle ($\|J_{12}\|_F^2=2$). The remark mixes the two normalizations.
- Also from my run: at $d=4,5$, $U_d$ is a local maximum (all eigenvalues negative).

**(e) Numerics:** as stated; the 550 + 1,120 starts are consistent with my 450 starts.

---

## 5. Theorem 3.14 — Exact global nonlinear basin contraction and coupled matter–crystal locking (pp. 15–16; proof A.7, pp. 58–59)

**Setup, eq. (3.25).** A single mem head link $U\in SO(d_m)$ with
$$E_{\rm mem}(U;\phi_i,\phi_j)=V_{\rm disc}(U)+\frac{c_{\rm mem}^2w}{2}\|\phi_i-U\phi_j\|_2^2,\qquad \epsilon_{\rm mem}:=\frac{c^2_{\rm mem}w^{\rm mem}_{\max}\|\phi_i\|_2\|\phi_j\|_2}{\mu_{\rm disc}}.$$
Because $\beta^{\rm mem}=\mu_U^{\rm mem}=0$, this is exactly the energy a mem head link sees, given the matter fields: there are no link-to-link couplings. The matter fields are treated as frozen parameters (a quasi-static assumption).

**(a) Statement.**
1. **Exact global nonlinear contraction (uncoupled).** Take the coordinate-plane geodesic $U(\theta)=P\exp(\theta(e_qe_p^T-e_pe_q^T))$ from $P\in B^+_{d_m}$. Along it:
   - the nearest distinct minimum is at $\theta=\pi/2$ (geodesic distance $\pi/\sqrt2$);
   - $V_{\rm disc}(\theta)=\frac{\mu_{\rm disc}}4\sin^2(2\theta)$, with saddle barrier $\Delta E=\mu/4$ at $\theta_{\rm basin}=\pi/4$ (geodesic radius $\pi/(2\sqrt2)$);
   - the gradient flow $\dot U=-\eta_U\mathrm{grad}V$ solves, for all $\theta_0\in[0,\pi/4)$,
$$\dot\theta=-\frac{\eta_U\mu_{\rm disc}}4\sin(4\theta)\iff\tan(2\theta(t))=e^{-\eta_U\mu_{\rm disc}t}\tan(2\theta_0).\tag{3.26}$$
2. **Exact coordinate-plane saddle-node threshold ($\epsilon_{\rm mem}<\frac12$).**
   - Globally, $\|\mathrm{grad}_UE_s\|_F=c^2_{\rm mem}w\|\mathrm{skew}(U^T\phi_i\phi_j^T)\|_F\le\epsilon_{\rm mem}\mu_{\rm disc}/\sqrt2$.
   - In a coordinate plane $(e_p,e_q)$ with relative angle $\psi:=\angle(\phi_i,P\phi_j)$, equilibria satisfy $\frac12\sin4\theta=\epsilon\sin(\psi-\theta)$. Consequently:
     - if $\epsilon<\frac12$: $\partial_\theta E|_{\pi/8}=\mu(\frac12-\epsilon\sin(\psi-\frac\pi8))>0$ for every $\psi$. There is a unique locked equilibrium with $|\theta_{\rm eq}|<\pi/8$ (22.5°) and $\theta_{\rm eq}=\frac12\epsilon\sin\psi+O(\epsilon^2)$;
     - if $\epsilon>\frac12$: a saddle-node bifurcation destroys the well at the worst-case orientation $\psi^*=5\pi/8$ (112.5°), and $U$ escapes to an adjacent $B^+$ basin. At orthogonal $\psi=\pi/2$ the threshold is $\epsilon_\perp=2\sqrt6/9\approx0.54433$;
     - once the probe decays ($\phi\to0$), $\epsilon\to0$ and $U$ snaps back to exact $P$ with zero permanent drift.
3. **Scope of the general-direction extension.** The inward-trapping condition on the geodesic sphere of radius $s^*=\pi/(4\sqrt2)$,
$$\inf_{\Omega\in\mathfrak{so}(d_m),\|\Omega\|_F=s^*}\Big\langle\mathrm{grad}V_{\rm disc}(Pe^{\Omega}),\,Pe^{\Omega}\tfrac{\Omega}{s^*}\Big\rangle_F\ \ge\ \frac{\mu_{\rm disc}}{2\sqrt2},\tag{3.27}$$
is sufficient to extend the $\epsilon<\frac12$ lock rigorously to all oblique multi-plane rank-1 orientations. "A closed-form algebraic proof of (3.27) for general $d_m$ remains an open analytical problem." FP64 evidence on SO(6) is listed in (e).

**(b) Meaning.** $\epsilon_{\rm mem}$ is the ratio of the largest possible matter torque to the crystal stiffness. If it stays below $1/2$, a memory link that is being read (so it feels a torque from the probe signals) is bent at most 22.5° and returns exactly to its permutation when the probe stops. Reading is non-destructive.

**(c) Proof walkthrough (A.7).**
- **Part (1).** By $B^+$-invariance set $P=I$. With $J_{qp}=e_qe_p^T-e_pe_q^T$ ($\|J\|_F^2=2$), $S_4(\theta)=(d-2)+2(\cos^4\theta+\sin^4\theta)=d-\sin^2(2\theta)$. Then $M_{pq}=\frac14\sin4\theta=-M_{qp}$ with all other off-diagonals zero, so $\mathrm{grad}V=+\frac\mu4\sin(4\theta)UJ_{qp}$, which is tangent to the geodesic (an invariant set). Hence $\dot\theta=-\frac{\eta\mu}4\sin4\theta$. Integrating $\frac{d}{dt}\ln\tan2\theta=\frac{4\dot\theta}{\sin4\theta}=-\eta\mu$ gives (3.26). [my check: all steps verified.]
- **Part (2).** $\mathrm{grad}E_s=-c^2wU\,\mathrm{skew}(U^T\phi_i\phi_j^T)$. With $u=U^T\phi_i$, $v=\phi_j$: $\|\mathrm{skew}(uv^T)\|_F^2=\frac12(\|u\|^2\|v\|^2-(u^Tv)^2)\le\frac12\|u\|^2\|v\|^2$. In the plane containing $\phi_i$ and $P\phi_j$, $E(\theta)=\frac\mu4\sin^22\theta+{\rm const}-\epsilon\mu\cos(\psi-\theta)$, taking $w=w_{\max}$ ("smaller $w$ only tightens"). So $\partial_\theta E=\mu(\frac12\sin4\theta-\epsilon\sin(\psi-\theta))$.
  - At $\theta=\pm\pi/8$ the derivative has the signs $\pm$ for every $\psi$ when $\epsilon<\frac12$, so the intermediate value theorem gives a minimum inside.
  - "Moreover on $(-\pi/8,\pi/8)$, $\frac{d^2}{d\theta^2}[\frac14\sin^2 2\theta]=2\cos4\theta>0$" — this is offered as the uniqueness argument.
  - At $\psi^*=5\pi/8$ the peak restoring torque $\frac12$ (at $\theta^*=\pi/8$) meets the maximal adversarial torque $\epsilon$, giving a saddle-node at $\epsilon=\frac12$.
  - For $\psi=\pi/2$: $2\sin\theta(1-2\sin^2\theta)=\epsilon$, and maximizing $g(s)=2s-4s^3$ gives $s^*=1/\sqrt6$ and $\epsilon_\perp=2\sqrt6/9$.
- **Part (3).** Let $\mathcal B(P,s^*)=\{Pe^\Omega:\|\Omega\|_F\le s^*\}$; the outward unit normal at $Pe^{s^*\hat\Omega}$ is $U\hat\Omega$ (Gauss lemma). If (3.27) holds, then $\langle\mathrm{grad}E_{\rm mem},U\hat\Omega\rangle\ge\frac{\mu}{2\sqrt2}-\|\mathrm{grad}E_s\|\ge\frac{\mu}{\sqrt2}(\frac12-\epsilon)>0$. So $-\mathrm{grad}E$ points strictly inward and the ball is positively invariant.

**(d) Rigor assessment.**
- **Part (1):** complete, but only on the 1D invariant coordinate geodesics. The word "global" in the title means global along those geodesics, not on $SO(d_m)$; basins of $P$ on $SO(d_m)$ are not characterized.
- **Part (2), coordinate-plane case:** existence of the lock for $\epsilon<\frac12$ is rigorous, and the torque bound is rigorous.
  - **Uniqueness is incompletely argued.** The proof checks only the curvature of the $V$-part. The full second derivative is $\mu(2\cos4\theta+\epsilon\cos(\psi-\theta))$, which can turn negative near $|\theta|\to\pi/8$. [my check: a scan over $\epsilon\in(0,0.4999)$ and 720 values of $\psi$ found exactly one root in $(-\pi/8,\pi/8)$ and exactly one minimum in $(-\pi/4,\pi/4)$, so the claim holds; the argument has a gap.]
  - **Sharpness.** The tangency at $\epsilon=\frac12,\psi^*=5\pi/8$ is shown. The missing step for $\epsilon>\frac12$ is easy: with $\varphi=\theta-\pi/8$ one needs $\cos4\varphi\le\cos\varphi$ for $|\varphi|\le\pi/8$, which makes $\partial_\theta E<0$ on the whole basin. The threshold $\sup_\psi=1/2$ is therefore exact for the coordinate-plane model.
  - [my check] Escape windows at $\epsilon=0.501$ are $\psi\in[109°,116°]\cup[244°,251°]$. There is a second, mirror-symmetric worst case at $\psi=11\pi/8$ that the paper does not mention. $\epsilon_\perp$ is confirmed (no escape at $0.5440$, escape at $0.5446$).
- **Part (3):** the sufficiency argument is correct, but (3.27) itself is unproven (the paper says so). Its evidence is random sampling, which cannot certify an infimum. [my check: an adversarial BFGS search with 300 restarts over the unit sphere of $\mathfrak{so}(6)$ found a minimum radial force of $0.3535534=1/(2\sqrt2)$, attained exactly on a coordinate plane; random-sample minimum $0.41217$. So (3.27) appears true on SO(6). Untested for other $d_m$.]
- **Answer to "is $\epsilon_{\rm mem}<1/2$ derived?"** Yes for the coordinate-plane reduction: it is necessary and sufficient there, from $\max\frac12\sin4\theta=\frac12$ against the maximal torque $\epsilon$. For general orientations it is conditional on (3.27), which is supported numerically only for $d_m=6$.
- **Hidden modeling assumptions.**
  - $\phi_i,\phi_j$ are frozen (quasi-static).
  - Snap-back needs $\epsilon\to0$ or zero strain. With the Higgs vacuum, $\|\phi^{\rm mem}\|=\sqrt{1-\alpha^{\rm mem}/\lambda^{\rm mem}}>0$ when $\alpha<\lambda$; both are unspecified in Table 2. And on mem loops (with $\beta^{\rm mem}=0$, holonomies are generically non-flat), Thm 3.19 itself implies persistent strain. Together these give persistent torque, hence a permanent bias $\approx\frac\epsilon2\sin\psi$. Rounding still recovers $P$, but "zero permanent drift" is not guaranteed.

**(e) Numerical evidence (paper, SO(6)).**
- Radial force $0.353553=1/(2\sqrt2)$ on coordinate planes, versus a minimum of $0.409772$ over 10,000 Haar-random unit directions in $\mathfrak{so}(6)$.
- "Direct adversarial RGD": lock at $\epsilon=0.499$ ($\theta_{\rm eq}=21.56°$), escape at $0.501$ ($\theta_{\rm eq}=94.51°$).
- 1,000/1,000 locked trials over oblique/random unit pairs on $S^5$ at $\epsilon=0.495$. The PDF renders this as "1,\frac{000}{1},000", a glitch.
- [my check] Coordinate plane with $\psi=5\pi/8$: $\theta_{\rm eq}(0.499)=21.564°$ and $\theta_{\rm eq}(0.501)=94.507°$ (equilibrium near the next minimum at 90°), matching the paper. 300/300 random pairs locked at $\epsilon=0.495$ (max angle 17.2°). For oblique planes at $\psi=112.5°$, no escape even at $\epsilon=0.501$ (max 16.8°): oblique orientations are more robust than coordinate planes.

---

## 6. Rodrigues write (3.28) (p. 16; verified in A.8)

For a transposition $(ab)\in S_5$ with $\hat a=(e_a-e_b)/\sqrt2$, $\hat b=e_6$, $K=\hat a\hat b^T-\hat b\hat a^T$ (so $K^2=-(\hat a\hat a^T+\hat b\hat b^T)$ and $K^3=-K$):
$$R(\hat a,\hat b,\theta):=\exp(\theta K)=I_{d_m}+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T).\tag{3.28}$$
This is the classical Rodrigues formula for a rank-2 generator: an $O(d_m^2)$ update. At $\theta=\pi$ it gives $\rho((ab))=I-2(\hat a\hat a^T+\hat b\hat b^T)$. The paper verifies it against an eigendecomposition exponential to $1.445\times10^{-15}$, with orthogonality error $3.273\times10^{-16}$. The proof (A.8) uses $K^{2m+1}=(-1)^mK$ and $K^{2m}=(-1)^{m-1}K^2$, and is complete (standard).

Note: along the write path the intermediate states are off-grid. At $\theta=\pi/2$, $V=0.4375\mu$ for $d=6$, so a write must cross the barrier.

---

## 7. Theorem 3.15 — Infinite-horizon $S_5\hookrightarrow SO(6)$ error non-accumulation (pp. 16–17; proof A.8, p. 59)

**(a) Statement.**
- **Writes.** A mem head undergoes arbitrarily many noisy writes $U_n^+=U^{\rm reg}_{n-1}\tilde R_n$. Each write deviates from its target $R_n\in\rho(S_5)\subset B_6^+$ by $\delta_n:=d_{\max}(R_n^{-1}\tilde R_n)\le\delta_{\max}<\pi/4$. Each write is followed by a regeneration interval $\Delta t_{\rm regen}$ under $\mathrm{grad}V_{\rm disc}$, with $\epsilon_{\rm mem}\ll\frac12$.
- **Assumption.** Principal-angle contraction along every post-write trajectory is at least the coordinate-plane rate (3.26) ("as certified for SO(6) inside $\theta<\pi/4$ by Theorem 3.14(3)"). Set $\gamma_{\rm reg}:=e^{-\eta_U\mu\Delta t_{\rm regen}}$.
- **Condition.** There exists $\theta^*\in(\delta_{\max},\pi/4)$ with
$$\Delta t_{\rm regen}\ge\frac1{\eta_U\mu_{\rm disc}}\ln\frac{\tan(2\theta^*)}{\tan(2(\theta^*-\delta_{\max}))}.\tag{3.29}$$
- **Conclusion.** For all $n$:
  1. $d_{\max}(P_n^{-1}U_n^+)<\theta^*<\pi/4$, where $P_n=R_1\cdots R_n$;
  2. $U^{\rm reg}_n$ rounds to $P_n$, with $\theta_{\rm res}\le\frac12\arctan(\gamma_{\rm reg}\tan2\theta^*)$, independent of $n$.

Here $d_{\max}(Q):=\max_a|\theta_a(Q)|=\|\log Q\|_{\rm op}\in[0,\pi]$ is the largest principal rotation angle.

**(b) Meaning.** Errors from noisy writes cannot accumulate, because each regeneration snaps the state back toward the exact permutation product. The required bit precision is constant in sequence length, unlike unquantized orthogonal RNNs, which need $b=\Omega(\log N)$ (compare §5 / App. B).

**(c) Proof (A.8).**
1. Rodrigues identity (above).
2. **$d_{\max}$ is a bi-invariant metric.** Give $\mathfrak{so}(6)$ the Ad-invariant operator norm. The path $\exp(t\log Q)$ has Finsler length $d_{\max}(Q)$. For any path $\gamma$ from $I$ to $Q$, take a unit eigenvector $u$ with $Qu=e^{id_{\max}}u$. The curve $w=\gamma u$ on the complex unit sphere (written "$S^5_{\mathbb C}$") has length at least the spherical distance $\arccos\mathrm{Re}\langle u,e^{id}u\rangle=d_{\max}$, and $\|\dot w\|\le\|\gamma^{-1}\dot\gamma\|_{\rm op}$. This yields the triangle inequality and conjugation invariance.
3. $P_n^{-1}U_n^+=(R_n^{-1}P_{n-1}^{-1}U^{\rm reg}_{n-1}R_n)(R_n^{-1}\tilde R_n)$, so $d_{\max}\le\theta_{{\rm res},n-1}+\delta_n$.
4. Induction: $\theta_{{\rm res},0}=0$. If $\theta_{{\rm res},n-1}\le\theta^*-\delta_{\max}$, then $d_{\max}(P_n^{-1}U_n^+)\le\theta^*<\pi/4$, so the state "lies strictly inside the basin of $P_n$".
5. The flow is $B_6^+$-invariant, and the assumed contraction gives $\tan2\theta_{{\rm res},n}\le\gamma_{\rm reg}\tan2\theta^*$. Condition (3.29) is equivalent to $\gamma_{\rm reg}\tan2\theta^*\le\tan2(\theta^*-\delta_{\max})$, which closes the induction.
6. Rounding: distinct elements of $B_6^+$ are at least $\pi/2$ apart in $d_{\max}$. This bound is not stated in the paper; it follows from the triangle inequality and makes $P_n$ the unique nearest element.

**(d) Rigor.** The induction and the $d_{\max}$-metric argument are complete and correct; the metric is the standard bi-invariant operator-norm Finsler metric. **The theorem is conditional.** Its decisive hypothesis is assumed, not proven: contraction of the *maximum principal angle* at least at the coordinate-plane rate, for every $U$ with $d_{\max}<\theta^*$, which also implies that $\{d_{\max}<\pi/4\}$ lies in the basin of $P$.
- The parenthetical "certified … by Theorem 3.14(3)" misstates what 3.14(3) provides. That is a trapping ball of Frobenius radius $\pi/(4\sqrt2)$, which is at most 22.5° in a single plane (13° if spread over three planes), not $d_{\max}<45°$. It is also only numerically verified, and it gives no rate.
- The residual bound ignores the matter bias during regeneration; it assumes pure $V$-flow while requiring only $\epsilon\ll\frac12$.
- [my check, SO(6)]
  - 900 trials (random frames; principal angles equal, or max angle 30°/40°/44°) with fine-step RGD: all returned to $I$. The bound $\tan2d_{\max}(t)\le e^{-\mu t}\tan2d_{\max}(0)$ was never violated; worst ratio $0.992$, so coordinate planes are near-worst.
  - 1,556 further trials at $d_{\max}=44.9°$ (random frames and structured oblique planes): all returned to $I$.
  - The hypothesis is therefore numerically plausible on SO(6) but unproven.

**(e) Numerics (paper).**
- Setup: 10,000 consecutive random $S_5$ transposition writes, ±5% angular jitter (±9°), 5% axis noise.
- Result: 100% exact group recovery at step 10,000. Stationary residual $\|U-P\|_F\approx3.5\times10^{-4}$ with 12 RGD steps and $<10^{-12}$ with 30 steps.
- Baseline: with $V_{\rm disc}$ disabled, failure before step 10 ($\|U-P\|_F=1.35$ at step 10, $3.71$ at step 10,000).
- The step size $\eta$ is unspecified, so this is not reproducible exactly. A Haar-random $U$ has $E\|U-P\|_F^2=12$, i.e. about 3.46, consistent with "3.71 = scrambled".

---

## 8. §3.5 — Chiral dispersion, bimodal gyroscopic convergence, anti-vanishing disagreement, spectral anchoring (pp. 17–19)

### 8.1 Proposition 3.16 — Exact 3D lattice chiral dispersion, spectral stability, directional group-velocity asymmetry (p. 17; proof A.9, p. 60)

**(a) Statement.**
- **Setting.** Linearize (3.11) on a uniform 3D cubic sublattice with flat background $U\equiv I$, mass $m>0$, damping $\gamma\ge0$, effective curvature $M^2_{\rm eff}\ge0$, upstream chiral flux $\kappa_{i,i-\hat\mu}=+\kappa_\mu$, and gyroscopic eigenmode $\Omega^{\rm gyro}u_s=i\sigma_su_s$ ($\sigma_s\in\mathbb R$).
- **Dispersion.** Plane waves $\phi_i(t)=u_se^{i(k\cdot x_i-\omega t)}$ satisfy
$$m\omega^2+(B(k,s)+i\gamma)\omega-\Omega_0^2(k)=0,\quad B=\sigma_s-2\sum_{\mu=1}^3\kappa_\mu\sin k_\mu,\quad \Omega_0^2=M_{\rm eff}^2+4c^2w\sum_\mu\sin^2\tfrac{k_\mu}2.\tag{3.30}$$
- **(1) Stability.** Every root has $\mathrm{Im}\,\omega_\pm\le0$, strictly $<0$ when $\gamma>0$ and $\Omega_0^2>0$: unconditional spectral stability for all $(\kappa,\sigma)$.
- **(2) Asymmetry.** In the lossless massless limit ($\gamma=M_{\rm eff}=\sigma_s=0$), as $k\to0^\pm\hat\mu$:
$$\frac{v_g(+\hat\mu)}{|v_g(-\hat\mu)|}=\Big(\frac{\sqrt{\kappa_\mu^2+mc^2w}+|\kappa_\mu|}{\sqrt{mc^2w}}\Big)^2.\tag{3.31}$$
  This gives a "17.944× unidirectional waveguiding asymmetry" at $|\kappa_\mu|=2\sqrt{mc^2w}$ (verified to $2.75\times10^{-16}$ for $\omega_\pm$ and $4.01\times10^{-8}$ for $v_+/v_-$).

**(b) Meaning.** The antisymmetric (zero-work) gyroscopic coupling never destabilizes the linear dynamics, but it makes signals travel faster one way. This is the basis of the "chiral waveguide" used by sig for causal, unidirectional pulses.

**(c) Proof (A.9).**
- The linearized equation is $m\ddot\phi_j+\gamma\dot\phi_j-\Omega^{\rm gyro}\dot\phi_j-\sum_\mu\kappa_\mu(\dot\phi_{j-\hat\mu}-\dot\phi_{j+\hat\mu})+M^2_{\rm eff}\phi_j+c^2w\sum_\mu(2\phi_j-\phi_{j+\hat\mu}-\phi_{j-\hat\mu})=0$. This is consistent with (3.11): $\kappa_{i,i+\hat\mu}=-\kappa_\mu$ by antisymmetry.
- Substituting the plane wave uses $2-e^{ik}-e^{-ik}=4\sin^2\frac k2$, $-\kappa(-i\omega)(-2i\sin k)=2\kappa\omega\sin k$, and $-\Omega^{\rm gyro}(-i\omega)u=-\sigma\omega u$. This gives (3.30).
- Stability: write $\sqrt{(B+i\gamma)^2+4m\Omega_0^2}=u+iv$ with $u\ge0$. Then $u^2-v^2=B^2-\gamma^2+4m\Omega_0^2$ and $uv=B\gamma$, so $(u^2+v^2)^2=(B^2+\gamma^2+4m\Omega_0^2)^2-16m\Omega_0^2\gamma^2$. Hence $u^2+v^2\le B^2+\gamma^2+4m\Omega^2$, so $v^2\le\gamma^2$ and $\mathrm{Im}\,\omega_\pm=(-\gamma\pm v)/2m\le0$.
- Asymmetry: with $B\approx-2\kappa k$ and $\Omega_0^2\approx c^2wk^2$, $\omega_+=[\kappa k+|k|\sqrt{\kappa^2+mc^2w}]/m$. So $v_g(+)=(\sqrt{\cdot}+\kappa)/m$ and $|v_g(-)|=(\sqrt{\cdot}-\kappa)/m$; rationalizing gives (3.31).

**(d) Rigor.** Complete and correct; I re-derived every line. The stability part is an instance of the classical stability of damped gyroscopic systems (Kelvin–Tait–Chetaev; also follows from $\dot L\le0$). Minor issues:
- (3.31) written with $|\kappa_\mu|$ holds for $\kappa_\mu\ge0$; for $\kappa_\mu<0$ the favored direction flips.
- "Unidirectional" overstates: the backward speed $(\sqrt{\kappa^2+mc^2w}-|\kappa|)/m>0$ for every finite $\kappa$. The asymmetry is a Doppler-like drift (advection speed $\kappa/m$).
- $M^2_{\rm eff}\ge0$ excludes linearization about the Higgs hilltop.
- The result is consistent with Thm 3.9's continuum speeds if $\tilde\kappa=2\kappa$.

**(e) Numerics.** $(2+\sqrt5)^2=9+4\sqrt5=17.944$. [my check] Closed form 17.94427; lattice FD 17.94427. Random-parameter root checks gave $\mathrm{Im}\le0$.

### 8.2 Mass-normalized damping and Theorem 3.17 — Bimodal gyroscopic convergence law (pp. 17–18; proof A.10, pp. 60–61)

**Definition (p. 17):** $\tilde\gamma(z):=\gamma_z/m(z)=(\gamma_0/\tau_0^2)e^{-(\alpha_\gamma+2\alpha_\tau)z}$; the volume-matched $4^z$ cancels. This is consistent with (3.20).

**(a) Statement.** Consider the linearized dynamics of (3.11) about a strictly stable equilibrium ($H\succ0$).
- **Part A (homogeneous $\tilde\gamma$, strict slowing).**
  - Applies to any $\tilde\gamma$-homogeneous lattice mode of (3.30) with $\gamma>0$, $\Omega_0^2>0$ (every horizontal layer; all fast heads with $\alpha_\tau=\alpha_\gamma=0$).
  - Parameterize the slowest decay rate $\Gamma_{\rm slow}=\gamma(1-\sqrt\alpha)/(2m)$ by $\alpha:=v^2/\gamma^2\in[0,1)$. Then
$$B^2(\alpha)=\alpha\Big(\frac{4m\Omega_0^2}{1-\alpha}-\gamma^2\Big),\tag{3.32}$$
    which is strictly increasing on $(\max(0,1-4m\Omega_0^2/\gamma^2),1)$.
  - Hence any $B\ne0$ strictly decreases $\Gamma_{\rm slow}$, with cyclotron asymptotics $\Gamma_{\rm slow}=\gamma\Omega_0^2/B^2+O(B^{-4})$.
- **Part B (stratified $\tilde\gamma(z)$, vertical siphoning acceleration).**
  - Applies to depth-stratified slow heads ($\alpha_\tau>0$ or $\alpha_\gamma>0$, so $\tilde\gamma(0)>\tilde\gamma(z)$).
  - Moderate vertical gyroscopic coupling $\kappa_\perp(z)=4^z\kappa_0$ between weakly damped deep modes and strongly damped shallow modes strictly increases the spectral gap $-\max\mathrm{Re}\lambda$ (the paper calls it the "spectral abscissa"). It "siphons" deep kinetic energy into the shallow sink, described as the deterministic analog of non-reversible acceleration (Hwang et al. 2005; Rey-Bellet & Spiliopoulos 2015).
  - At large $\kappa_0$ it crosses over to cyclotron slowing.

**(b) Meaning.** Gyroscopic coupling cannot change the total damping: the trace is fixed. It only redistributes damping between modes. If all modes are damped alike, redistribution makes the slowest mode slower. If damping differs across depth, coupling can move energy from a lightly damped mode into a heavily damped one and speed convergence, until strong coupling locks modes into slow guiding-center drift.

**(c) Proof (A.10).**
- **Part A.**
  - From A.9, $|v|<\gamma$. At $B=0$, $\alpha_0=\max(0,1-4m\Omega^2/\gamma^2)$.
  - For $B\ne0$: $u^2=B^2/\alpha$, and substitution gives (3.32).
  - Monotonicity: $\frac{d(B^2)}{d\alpha}=\frac{4m\Omega^2}{(1-\alpha)^2}-\gamma^2>0$ in both cases ($4m\Omega^2\gtrless\gamma^2$).
  - Asymptotics: $1-\alpha=4m\Omega^2/B^2+O(B^{-4})$ and $1-\sqrt\alpha=(1-\alpha)/(1+\sqrt\alpha)$.
- **Part B.**
  - Two-layer block: $M=\mathrm{diag}(m_0,m_1)$, $\Gamma=\mathrm{diag}(\gamma_0,\gamma_1)$ with $\tilde\gamma_0>\tilde\gamma_1>0$, $H=\begin{pmatrix}k_0&-k_c\\-k_c&k_1\end{pmatrix}\succ0$, $G=\begin{pmatrix}0&\kappa\\-\kappa&0\end{pmatrix}$.
  - In mass-normalized coordinates the state matrix is $\mathcal A(\kappa)=\begin{pmatrix}0&I\\-\tilde H&-\tilde\Gamma+\tilde G\end{pmatrix}$ with $\tilde G=\frac{\kappa}{\sqrt{m_0m_1}}\begin{pmatrix}0&1\\-1&0\end{pmatrix}$.
  - $\mathrm{tr}\mathcal A=-(\tilde\gamma_0+\tilde\gamma_1)$ is independent of $\kappa$.
  - At $\kappa=0$, with weak non-resonant elastic coupling, the deep pair sits at $\mathrm{Re}\approx-\tilde\gamma_1/2$ and the shallow pair at $\approx-\tilde\gamma_0/2$.
  - Second-order Rayleigh–Schrödinger perturbation shifts the deep real part by $\propto-\tilde\kappa^2(\tilde\gamma_0-\tilde\gamma_1)c_{\rm res}<0$, where "$c_{\rm res}>0$" is an overlap factor.
  - At large $\tilde\kappa$, two eigenvalues go to $\pm i\tilde\kappa$ and two obey the guiding-center equation, with $\mathrm{Re}=O(\tilde\kappa^{-2})\to0^-$.

**(d) Rigor.**
- **Part A:** complete and correct; it is a per-mode result. [my check: (3.32) and $\Gamma_{\rm slow}$ verified to 6 digits on random parameters.]
- **Part B:** a sketch.
  - $c_{\rm res}$ is never computed, "moderate" is not quantified, and the extension from the 2×2 block to the pyramid is not argued.
  - The guiding-center equation is printed as "$0\approx-\tilde H\tilde\phi+\tilde G\tilde\phi$"; a time derivative on $\tilde\phi$ appears to be missing.
  - The sign claim is correct at leading order. [my derivation] With $\Delta=\omega_0^2-\omega_1^2$ and $\tilde\gamma_1\to0$, $\mathrm{Re}\,\delta\lambda_{\rm deep}=-\omega_1^2\tilde\kappa^2\tilde\gamma_0/[2(\tilde\gamma_0^2\omega_1^2+\Delta^2)]<0$. This agrees with App. C.4's resonant formula $\mathrm{Re}\,\mu_{\rm slow}\approx-\tilde\gamma_1/2-\tilde\kappa^2\tilde\gamma_0/(2(\tilde\gamma_0^2+\tilde\kappa^2))$.
  - [my 2-mode numerics, unit masses and stiffness] Stratified $\tilde\gamma=(2.0,0.0125)$: gap $0.00625\to0.218$ at $\kappa=1.6$, then $0.023$ at $\kappa=6.4$, so the bimodal turnover is reproduced. Homogeneous $(1.2,1.2)$: monotone $0.6\to0.0176$ at $\kappa=8$.

**(e) Numerics:** see Remark 3.18.

### 8.3 Remark 3.18 — Operational mandate and the v1.1 velocity-$Gv$ consensus (p. 18)

**Content.**
- FP64 two-layer pyramid spectra:
  - fast homogeneous head $\tilde\gamma=(1.2,1.2)$: monotone slowing from $0.6000$ ($\kappa_0=0$) to $0.0339$ ($\kappa_0=8.0$);
  - stratified semantic head $\tilde\gamma=(2.0,0.0125)$: $+31.9\%$ acceleration ($0.0723\to0.0954$ at $\kappa_\perp=2.0$), then turnover.
- Operational consequences:
  1. sig uses large $|\kappa^{\rm sig}|$ for long-lived unidirectional pulses;
  2. fast comp heads obey the gyroscopic Péclet bound $\mathrm{Pe}_{\rm gyro}:=\|G\|_{\rm op}/\|\Gamma\|_{\rm op}\lesssim1$, i.e. $|\kappa^{\rm comp}_\parallel|\lesssim0.3\gamma(z)$;
  3. in stochastic multi-well sampling, bare velocity-space Lorentz forcing $Gv$ preserves the exact Gibbs–Boltzmann measure without accelerating bare 1D Kramers escape. True acceleration needs position-space divergence-free circulation or $\tilde\gamma(z)$ siphoning.

**Assessment.**
- $0.6000=\tilde\gamma/2$ (underdamped, $\kappa=0$) is consistent; $0.0954/0.0723=1.3195$ is consistent.
- The stiffnesses, masses and elastic coupling are unspecified, so the numbers cannot be reproduced. A baseline of $0.0723$ for $\tilde\gamma_1=0.0125$ implies strong elastic mixing.
- $\mathrm{Pe}_{\rm gyro}$ is defined differently in (6.11): $(\|\Omega^{\rm gyro}_i\|_2+\sum_j|\kappa_{ij}|)/\gamma_i$. The factor 0.3 is not derived; it is a design rule.
- Statement (3) is standard: magnetic/Lorentz forces preserve the Boltzmann measure (cf. Bohr–van Leeuwen). "1D" is imprecise, since a single coordinate admits no nonzero antisymmetric $G$. §7.2 hard wall 6 gives numbers: 2.81 switches at $g=5$ vs 3.04 at $g=0$.

### 8.4 Theorem 3.19 — Higgs-protected anti-vanishing disagreement on frustrated bundles (p. 18; proof A.11, p. 61)

**(a) Statement.** Let $\mathcal G=(\mathcal V,\mathcal E)$ be connected with a frustrated orthogonal connection $U$ whose global harmonic kernel is trivial ($\lambda_{\min}:=\lambda_{\min}(-\Delta_U)>0$).
1. Under first-order sheaf diffusion $\dot\phi=c^2\Delta_U\phi$, the disagreement $D(t)=\frac12\langle\phi,-\Delta_U\phi\rangle$ satisfies $D(t)\le e^{-2c^2\lambda_{\min}t}D(0)\to0$.
2. With isotropic $V(\phi_i)=\frac\lambda4(\|\phi_i\|^2-1)^2$ and $\lambda>c^2\lambda_{\min}$:
   - $\phi=0$ is an unstable hilltop (Hessian minimum $c^2\lambda_{\min}-\lambda<0$);
   - every non-trivial stable equilibrium has $D>0$;
   - on a vertex-transitive frustrated graph of $N$ vertices with a uniform-norm ground eigenmode (anti-periodic ring with $H=-I_d$, uniform π-flux torus):
$$\|\phi_i^*\|_2=\sqrt{1-\frac{c^2\lambda_{\min}}\lambda},\qquad D_\infty=\frac12N\lambda_{\min}\Big(1-\frac{c^2\lambda_{\min}}\lambda\Big).\tag{3.33}$$

**(b) Meaning.** On frustrated bundles, plain sheaf diffusion drives all signals to zero, so the disagreement used as a contradiction signal vanishes (the "vanishing disagreement" of neural sheaf diffusion). The quartic Higgs term keeps the signal at a nonzero norm, so the frustration stays measurable. §4.2 reuses this as a self-tuned mass shift for multigrid.

**(c) Proof (A.11).**
- (1): $\dot D=-c^2\|\Delta_U\phi\|^2\le-c^2\lambda_{\min}\langle\phi,-\Delta\phi\rangle=-2c^2\lambda_{\min}D$; then Grönwall.
- (2): $E=\frac{c^2}2\langle\phi,-\Delta\phi\rangle+\sum\frac\lambda4(\|\phi_i\|^2-1)^2$ has Hessian $c^2(-\Delta_U)-\lambda I$ at $0$, and the ground eigenvector gives a negative direction.
- Vacuum: $\phi^*=\rho\sqrt Nv_0$ with $\|(v_0)_i\|=N^{-1/2}$ reduces the Euler–Lagrange equation to $(c^2\lambda_{\min}+\lambda(\rho^2-1))\phi^*_i=0$. Then $D_\infty=\frac12\lambda_{\min}\|\phi^*\|^2=\frac12N\rho^2\lambda_{\min}$.

**(d) Rigor.** Correct and elementary: heat-equation spectral decay plus Mexican-hat (Ginzburg–Landau) symmetry breaking. Gaps:
- "Every non-trivial stable equilibrium has $D>0$" is trivially true for any $\phi\ne0$, since $D\ge\frac{\lambda_{\min}}2\|\phi\|^2$.
- The paper shows $\phi^*$ is an equilibrium but not that it is the global minimizer, nor that dynamics converge to it. It is in fact the global minimizer [my addition]: $E\ge\frac{c^2\lambda_{\min}}2R+\frac\lambda{4N}(R-N)^2$ with $R=\|\phi\|^2$, by Rayleigh plus Jensen, and $\phi^*$ attains both bounds. Convergence of general trajectories to it is not shown.
- The theorem drops the $\frac12\phi^TA\phi$ term in $E_{\rm pot}$. With $A=\alpha I$ the threshold becomes $\lambda>c^2\lambda_{\min}+\alpha$ and $\rho^2=1-(c^2\lambda_{\min}+\alpha)/\lambda$.
- $H=-I_d\in SO(d)$ requires even $d$ (fine in $O(d)$).

**(e) Numerics.** Anti-periodic 4-ring, $H=-I_4$, $\lambda_{\min}=2-\sqrt2$, $c^2=1$, $\lambda=2$:
- paper: first-order $D(50)=2.210\times10^{-26}$; 4D-CTF $D(50)=0.828427$, matching (3.33) to $3.25\times10^{-10}$;
- [my check] $D_\infty=2\sqrt2-2=0.8284271$; simulated $D(50)=0.82842712$, site norms $0.8408964=\sqrt{1-(2-\sqrt2)/2}$; first-order $D(50)=1.8\times10^{-26}$ (depends on initial condition).

### 8.5 Proposition 3.20 — Dimension-independent spectral log-det Morse anchor, KL-gate equilibrium, exact curved Wilson staple gradient (pp. 18–19; proof A.12, pp. 61–62)

Notation: $M_e:=(U^{\rm comp}_e)^TU^{\rm base}_e\in SO(d_c)$ and $W_e:=c_UI_{d_c}+\mathrm{sym}(M_e)$, $c_U>1$.

**(a) Statement.**
1. **Spectral log-det anchor.**
   - $W_e\succeq(c_U-1)I\succ0$ on all of $SO(d_c)$, so $E^{\rm spec}_{\rm anchor}$ is globally $C^\infty$.
   - It decouples over the $\lfloor d_c/2\rfloor$ eigenplanes $\{\theta_a\}$ of $M_e$ as $-\mu_U^{\rm comp}\sum_a\ln(c_U+\cos\theta_a)+$const.
   - Each eigenplane's peak restoring torque is at the dimension-independent angle $\theta^*=\arccos(-1/c_U)$: 155.38° at $c_U=1.1$. A scalar trace log-barrier would be diluted by $1/d_c$, collapsing to 100.88° at $d_c=6$.
   - Hessian and gradients:
$$\mathrm{Hess}E_{\rm anchor}(U^{\rm base}_e)=\frac{\mu_U}{2(c_U+1)}I_{d_c(d_c-1)/2},\quad \mathrm{grad}_{U_e}E=-\frac{\mu_U}2U_e\,\mathrm{skew}(M_eW_e^{-1}),\quad \mathrm{grad}_{U^{\rm base}_e}E=+\frac{\mu_U}2U^{\rm base}_e\mathrm{skew}(W_e^{-1}M_e).\tag{3.34}$$
2. **KL-gate sigmoid attention equilibrium.**
   - $\nabla_{q_e}(E^\parallel_s+E_{\rm gate})=\tilde w_e(1-\tilde w_e)\big[\frac{c^2\Delta w}2\|\phi_i-U_{ij}\phi_j\|^2+\mu_w(q_e-q^{\rm base}_e)\big]$.
   - This gives a unique gauge-invariant, undirected-symmetric fast-gate equilibrium:
$$\tilde w^*_{ij}=\sigma\Big(q^{\rm base}_{ij}-\frac{c^2\Delta w}{2\mu_w}\|\phi_i-U_{ij}\phi_j\|^2\Big)\in(0,1).\tag{3.35}$$
3. **Exact curved Wilson staple gradient.** For a plaquette $p\ni e$ based at the target vertex $v_0$ of $e=(v_0\leftarrow j)$, write $H_p=U_eS_{p\setminus e}$ (the staple) with $H^{\rm base}_p$ also based at $v_0$. Then
$$\mathrm{grad}_{U_e}E^{\rm comp}_{\rm YM}=\beta_{\rm comp}U_e\sum_{p\ni e}\mathrm{skew}\big(S_{p\setminus e}(H^{\rm base}_p)^TU_e\big).\tag{3.36}$$
   Omitting the conjugation ordering when $H^{\rm base}\ne I$ gives a wrong gradient. All gradients are FD-verified to errors of $7.88\times10^{-13}$–$4.15\times10^{-11}$.

**(b) Meaning.**
- The anchor is a restoring force toward the learned prior $U^{\rm base}$. It acts plane by plane, so its strongest pull does not weaken as $d_c$ grows, and it stays smooth even at 180°: $\ln(c_U-1)$ is finite because $c_U>1$.
- The gate is an energy-based attention. Edges with large gauge-covariant strain close, which is how KL-gating "severs invalid decoys" in §4.
- The staple gradient is the exact local learning signal for curved targets.

**(c) Proof (A.12).**
- (1) Real normal form: $M\sim\mathrm{blockdiag}(R(\theta_a))[\oplus1]$, so $\mathrm{sym}(M)\sim\mathrm{diag}(\cos\theta_a,\cos\theta_a,\dots[,1])$ and eigenvalues of $W$ lie in $[c-1,c+1]$.
  - Torque $\tau(\theta)=\mu\sin\theta/(c+\cos\theta)$ and $\tau'=\mu(c\cos\theta+1)/(c+\cos\theta)^2$, zero at $\cos\theta=-1/c$.
  - Gradients: from $\delta\ln\det W=\mathrm{tr}(W^{-1}\delta M)$, with $\delta M=-\Omega M$ (perturbing $U$) and $\delta M=M\Xi$ (perturbing $U^{\rm base}$).
  - Hessian: at $U=U^{\rm base}e^{t\Omega}$, $M=e^{-t\Omega}$ and $W=(c+1)(I+\frac{t^2}{2(c+1)}\Omega^2+\dots)$, so $-\frac\mu2\ln\det W={\rm const}+\frac12\frac{\mu}{2(c+1)}\|\Omega\|^2t^2$.
- (2) $d\tilde w/dq=\tilde w(1-\tilde w)$ and $\partial_{\tilde w}D_{\rm KL}=\mathrm{logit}\,\tilde w-\mathrm{logit}\,\tilde w^{\rm base}=q-q^{\rm base}$. The bracket is linear in $q$, so its zero is unique.
- (3) $\delta[\beta(d-\mathrm{tr}(U_e\Omega S H^{bT}))]=\beta\,\mathrm{tr}(\Omega^T\mathrm{skew}(SH^{bT}U_e))$.

**(d) Rigor.** Complete and correct; this is standard matrix calculus.
- [my check] FD matches the anchor gradients in $U$ and $U^{\rm base}$, the Hessian (8.30202 vs 8.30202), the staple gradient with curved $H^{\rm base}$ (1.305985 vs 1.305985; the wrong-order formula gives $-0.0587$), and the gate equilibrium $q^*$.
- [my check] $\arccos(-1/1.1)=155.380°$. The scalar trace barrier $-\mu\ln(c_U+\mathrm{tr}M/d_c)$ peaks at $100.876°$ ($d_c=6$) and $93.628°$ ($d_c=16$), matching the ledger's "93.63°" (Table 12). $\mu_U/(2(c_U+1))=0.5714$ at $\mu_U=2.4$ matches "$\lambda_{\rm gauge}=0.57142857$" (§6.4).
- Caveats:
  - "Morse" is loose. Critical points with repeated $-1$ eigenvalues of $M$ form non-isolated sets (Morse–Bott at best), and only the minimum is analyzed.
  - The gate equilibrium is conditional on frozen $\phi$ and a symmetric $q^{\rm base}$.

### 8.6 Theorem 3.21 — Isotropic $SO(d_m)$ symmetry protection for multi-probe readout (p. 19; proof A.13, p. 62)

**(a) Statement.**
- **Setting.** A mem channel transports an orthonormal basis $\{e_1,\dots,e_{d_m}\}$ of probes from $\Omega_{\rm in}$ to $\Omega_{\rm read}$ through nonlinear damped Higgs–gyroscopic dynamics, with $V(\phi)=\frac{\lambda_i}4(\|\phi_i\|^2-1)^2+\frac12\phi_i^TA_i\phi_i$ and $\Omega^{\rm gyro,mem}_i=0$.
- **If** $A^{\rm mem}_i=\alpha^{\rm mem}(z_i)I_{d_m}$ at every interior node (and $E_{\rm mc}$ acts only at boundary ports), the channel dynamics is $SO(d_m)$-equivariant. Every probe then has the same scalar envelope $\rho(t)>0$, and column-normalized readout recovers the stored path holonomy $Q\in SO(d_m)$ with zero angular distortion.
- **Conversely**, $A\ne\alpha I$ breaks equivariance and collapses probes toward the minimal eigenspace of $A$.

**(b) Meaning.** Reading the stored permutation by sending $d_m$ test vectors through the memory channel only works if the channel treats all directions alike. Any anisotropic mass term distorts the readout.

**(c) Proof (A.13).**
- Gauge-fix along the path ($g_i=P_{i\leftarrow\rm in}^{-1}$) so every interior link becomes $I$. Isotropic potential, scalar damping and scalar chiral flux are then $SO(d_m)$-equivariant.
- Inject probe $e_a$ with $\phi(0)=r(0)e_a$. ODE uniqueness plus equivariance keep $\phi_i(t)=r_i(t)e_a$, with the probe-independent scalar ODE $m_i\ddot r_i+\gamma_i\dot r_i-\sum_j\kappa_{ij}\dot r_j+c^2\sum_jw_{ij}(r_i-r_j)+\lambda_i(r_i^2-1)r_i+\alpha(z_i)r_i=j_i(t)$.
- Undoing the gauge gives $\phi^{(a)}_{\rm out}=r_{\rm out}(t)Qe_a$, so $\Phi_{\rm out}=\rho(t)Q$.
- Converse: different eigenvalues of $A$ give different attenuation, breaking collinearity.

**(d) Rigor.** The equivariance argument is standard and correct under assumptions the statement leaves implicit:
1. the channel must be a path/tree, or a flat connection, so the interior links can be simultaneously gauged to $I$. With $\beta^{\rm mem}=0$, mem loops are generically non-flat;
2. probes are injected one at a time from collinear (e.g. zero) backgrounds with identical scalar drive envelopes $j_i(t)$; simultaneous probes would superpose in the same vector field;
3. $\rho(t)\ne0$ at readout time ($\rho>0$ is not guaranteed for oscillatory envelopes).

The converse ("collapse toward the minimal eigenspace") is heuristic.
- [my check, `check321.py`] On a 5-node path ($\lambda=0.5$, $\gamma=0.3$, $A=0.1I_6$), recovery error is $1.6\times10^{-15}$ with spread 1.0000. With $A=\mathrm{diag}(0.05..2.0)$ the error is 4.02 (spread 4.87); the paper's 2.418/14.124 differs because $T$ and masses are unspecified.
- On a 4-node diamond channel (two paths with different holonomies $Q_1\neq Q_2$) with isotropic $A$, the recovered matrix is not orthogonal ($\|U^TU-I\|=2.39$). The theorem fails for non-flat multi-path channels.

**(e) Numerics (paper).** 5-node nonlinear damped Higgs chain ($\lambda=0.5$, $\gamma=0.3$): $\|U_{\rm rec}-Q\|_F=1.074\times10^{-15}$ (spread 1.0000) under $A=0.1I_6$, versus 2.418 (spread 14.124) under $A=\mathrm{diag}(0.05,\dots,2.0)$. Ledger (Table 12): "6-probe isotropic recovery err $1.07\times10^{-15}$".

---

## 9. Key equations (collected)

| Label | Equation | Meaning |
|---|---|---|
| §3.4 | $E_{\rm YM}=4\beta(6-\mathrm{tr}U)$; $\partial^2_\theta E_{\rm YM}|_\pi=-8\beta$, $\partial^2_\theta V|_\pi=+2\mu$ | transposition saddle when $\beta/\mu>1/4$ |
| §3.4 | $\|\mathrm{skew}(C_5)\|_F=\sqrt{5/2}$ | first-order Wilson torque on a 5-cycle |
| (3.24) | $\mathrm{grad}V=-\mu U\mathrm{skew}(M)$; $\mathrm{Hess}V[\Omega,\Omega]=\mu[\mathrm{tr}(\Omega^T\mathrm{sym}(M)\Omega)-3\sum U^2_{ab}(U\Omega)^2_{ab}]$ | crystal geometry |
| A.6 | $\mathrm{tr\,Hess}V=\mu(\frac{d+2}2S_4-\frac32d)$ at stationary $U$ | Laplacian trace |
| (3.25) | $E_{\rm mem}=V+\frac{c^2w}2\|\phi_i-U\phi_j\|^2$; $\epsilon_{\rm mem}=c^2w_{\max}\|\phi_i\|\|\phi_j\|/\mu$ | coupled link energy, lock parameter |
| (3.26) | $\dot\theta=-\frac{\eta\mu}4\sin4\theta$; $\tan2\theta(t)=e^{-\eta\mu t}\tan2\theta_0$ | exact coordinate-plane contraction |
| A.7 | $\partial_\theta E=\mu(\frac12\sin4\theta-\epsilon\sin(\psi-\theta))$ | lock equation |
| A.7 | $\epsilon_\perp=\max(2s-4s^3)=2\sqrt6/9$ | orthogonal-probe threshold |
| (3.27) | $\inf_{\|\Omega\|=s^*}\langle\mathrm{grad}V,Pe^\Omega\Omega/s^*\rangle\ge\mu/(2\sqrt2)$, $s^*=\pi/(4\sqrt2)$ | inward trapping (unproven) |
| (3.28) | $R=I+\sin\theta K+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)$ | Rodrigues write |
| A.8 | $d_{\max}(Q)=\|\log Q\|_{\rm op}$; $d_{\max}(AB)\le d_{\max}(A)+d_{\max}(B)$ | bi-invariant metric |
| (3.29) | $\Delta t_{\rm regen}\ge\frac1{\eta\mu}\ln\frac{\tan2\theta^*}{\tan2(\theta^*-\delta_{\max})}$ | regeneration time |
| (3.30) | $m\omega^2+(B+i\gamma)\omega-\Omega_0^2=0$ | lattice chiral dispersion |
| (3.31) | $v_+/|v_-|=((\sqrt{\kappa^2+mc^2w}+|\kappa|)/\sqrt{mc^2w})^2$ | group-velocity asymmetry |
| p. 17 | $\tilde\gamma(z)=(\gamma_0/\tau_0^2)e^{-(\alpha_\gamma+2\alpha_\tau)z}$ | mass-normalized damping |
| (3.32) | $B^2=\alpha(\frac{4m\Omega_0^2}{1-\alpha}-\gamma^2)$, $\Gamma_{\rm slow}=\gamma(1-\sqrt\alpha)/2m$ | homogeneous slowing |
| A.10 | $\mathcal A(\kappa)=\begin{pmatrix}0&I\\-\tilde H&-\tilde\Gamma+\tilde G\end{pmatrix}$, $\mathrm{tr}\mathcal A=-(\tilde\gamma_0+\tilde\gamma_1)$ | two-layer siphoning model |
| (3.33) | $\|\phi^*_i\|=\sqrt{1-c^2\lambda_{\min}/\lambda}$, $D_\infty=\frac12N\lambda_{\min}(1-c^2\lambda_{\min}/\lambda)$ | Higgs vacuum on a frustrated bundle |
| A.12 | $-\mu\sum_a\ln(c_U+\cos\theta_a)$; $\theta^*=\arccos(-1/c_U)$ | anchor decoupling and peak torque |
| (3.34) | Hess $=\frac{\mu_U}{2(c_U+1)}I$; $\mathrm{grad}_U=-\frac{\mu_U}2U\mathrm{skew}(MW^{-1})$; $\mathrm{grad}_{U^b}=+\frac{\mu_U}2U^b\mathrm{skew}(W^{-1}M)$ | anchor calculus |
| (3.35) | $\tilde w^*=\sigma(q^{\rm base}-\frac{c^2\Delta w}{2\mu_w}\|\phi_i-U\phi_j\|^2)$ | gate equilibrium |
| (3.36) | $\mathrm{grad}_{U_e}E_{\rm YM}=\beta U_e\sum_p\mathrm{skew}(S_{p\setminus e}H^{bT}_pU_e)$ | curved staple gradient |
| A.13 | $m\ddot r+\gamma\dot r-\sum\kappa\dot r_j+c^2\sum w(r_i-r_j)+\lambda(r^2-1)r+\alpha r=j$ | probe envelope ODE |

---

## 10. Are the threshold constants derived or asserted? (summary)

| Constant | Status |
|---|---|
| $\beta/\mu_{\rm disc}>1/4$ (transposition saddle) | **Derived exactly** for one edge with 4 plaquettes, all neighbours at $I$; $K$ is the worst direction. |
| $4\beta/\mu\ge0.40$ ($C_5$ erasure), bias 0.606 at 0.08 | **Numerical only**; reproduced (threshold 0.380; bias 0.6056). |
| "any anchor $\mu_U/\mu\ge0.40$ erases $C_5$" | Numerical; true for a trace anchor (0.380), **false for the paper's log-det anchor** at $c_U=1.1$ (0.735). |
| $\epsilon_{\rm mem}<1/2$ | **Derived** (necessary and sufficient) in the coordinate-plane reduction. General orientation is **conditional** on (3.27): unproven, supported numerically (and by my adversarial search) on SO(6) only. |
| $\epsilon_\perp=2\sqrt6/9$ | **Derived.** |
| $\psi^*=5\pi/8$ | **Derived** (and its mirror $11\pi/8$). |
| $s^*=\pi/(4\sqrt2)$, $\mu/(2\sqrt2)$ | **Derived** (coordinate plane at $\theta=\pi/8$). |
| $\delta_{\max}<\pi/4$, (3.29) | **Derived given** the assumed $d_{\max}$ contraction law (unproven; numerically plausible). |
| $17.944=(2+\sqrt5)^2$ | **Derived.** |
| $\lambda>c^2\lambda_{\min}$ | **Derived** (ignores the $\alpha I$ term). |
| $\theta^*=\arccos(-1/c_U)$, 155.38°, 100.88°, $\mu_U/(2(c_U+1))$ | **Derived.** |
| $\mathrm{Pe}_{\rm gyro}\lesssim1$, $|\kappa^{\rm comp}|\lesssim0.3\gamma$ | **Asserted / heuristic** (design rule). |
| $c_U=1.1$ | Choice (default). |

---

## 11. My independent numerical checks (FP64; scripts in `../reader-scripts/C_scripts/`)

| Check | Result |
|---|---|
| $\exp(\pi K)=\rho((12))$; $-8\beta$ / $+2\mu$ by FD | yes; −7.99999995 / 1.99999999 |
| $C_5$ eigenangles; $\|\mathrm{skew}C_5\|$ | {±72°, ±144°, 0, 0}; 1.5811388 |
| $C_5$ bias at $\beta/\mu=0.08$; Wilson erasure threshold | 0.6056; $\beta/\mu=0.09497$ ($4\beta/\mu=0.3799$) |
| $C_5$ under log-det anchor ($c_U=1.1$) | erasure threshold $\mu_U/\mu=0.7354$; bias 0.521 at 0.40 |
| (3.24) vs FD; Hess at $I$ | agree to 1e−7; all eigenvalues 1 |
| Householder $U_d$: (#neg, #zero, $\lambda_{\min}$) | d=6: (5, 10, −0.5556); d=8: (7, 0, −0.5); d=16: (15, 0, −0.3125); Givens diag d=8: 1/16 (orthonormal) |
| Random RGD on SO(6)/(8)/(10) (200/150/100 starts) | all reach $B_d^+$ |
| Lock uniqueness scan ($\epsilon<1/2$, 720 $\psi$) | exactly 1 root in $(-\pi/8,\pi/8)$; 1 minimum in basin |
| Escape windows $\epsilon=0.501$ | ψ ∈ [109°, 116°] ∪ [244°, 251°] |
| $\theta_{\rm eq}$ at 0.499 / 0.501 ($\psi=5\pi/8$) | 21.564° / 94.507° |
| $\epsilon_\perp$ | 0.544331; no escape at 0.5440, escape at 0.5446 |
| (3.27) on SO(6): random 10k min; adversarial BFGS min | 0.41217; 0.3535534 (at a coordinate plane) |
| Full SO(6) lock at $\epsilon=0.495$, random pairs | 300/300 locked (max 17.2°) |
| Oblique $\psi=112.5°$ at $\epsilon=0.501$ | no escape (max 16.8°) |
| $d_{\max}$ contraction hypothesis (900 trials) | no violation; worst ratio 0.992 |
| $d_{\max}=44.9°$ basin (1,556 trials) | all return to $I$ |
| (3.32) and $\Gamma_{\rm slow}$, random params | exact to 1e−6 |
| 17.944 (closed form and lattice FD) | 17.944272 / 17.944272 |
| Two-mode Part B | stratified: 0.00625 → 0.218 → 0.023 (bimodal); homogeneous: 0.6 → 0.0176 |
| Anti-periodic 4-ring | $D(50)=0.8284271$; norms 0.8408964; first-order $1.8\times10^{-26}$ |
| Prop 3.20 gradients, Hessian, staple, gate; angles | all match; 155.380°, 100.876°, 93.628° |
| Thm 3.21: path (isotropic / anisotropic); non-flat diamond | 1.6e−15 / 4.02; diamond orthogonality defect 2.39 |

---

## 12. Concerns (ranked)

1. **Major — Thm 3.14(3) / (3.27).** The general-orientation lock is conditional on an unproven inequality ("open analytical problem"). Its evidence is random sampling, which cannot certify an infimum, and covers SO(6) only. My adversarial search supports it on SO(6).
2. **Major — Thm 3.15.** The decisive hypothesis is assumed: $d_{\max}$ contraction at the coordinate-plane rate, implying $\{d_{\max}<\pi/4\}$ lies in the basin. The cited certification by Thm 3.14(3) does not provide it (wrong radius, wrong metric, no rate). "Infinite-horizon non-accumulation" is therefore conditional, though numerically plausible.
3. **Minor — Thm 3.14(2) uniqueness.** The argument considers only the $V$ curvature; the claim itself is numerically true. Sharpness for $\epsilon>1/2$ needs the unstated inequality $\cos4\varphi\le\cos\varphi$. The mirror worst case $11\pi/8$ is unmentioned.
4. **Minor — Thm 3.14 snap-back / Thm 3.15 regeneration.** Both assume $\phi^{\rm mem}\to0$ or zero strain. With the Higgs vacuum ($\alpha^{\rm mem}<\lambda^{\rm mem}$; both unspecified) and non-flat mem loops ($\beta^{\rm mem}=0$), persistent strain gives permanent bias $\approx\epsilon/2$. Rounding still recovers $P$.
5. **Minor — Thm 3.21.** The path/tree (or flat) channel assumption, sequential probes, identical drives and $\rho(t)\neq0$ are all implicit. The theorem fails on non-flat multi-path channels (my numerical counterexample).
6. **Minor — §3.4 anchor claim.** "Any anchor $\mu_U/\mu\ge0.40$ erases $C_5$" holds for a trace anchor, not for the paper's log-det anchor (threshold ≈0.735).
7. **Minor — Thm 3.11(3).** Vacuous on the paper's simply connected $\mathcal K$. "$\Sigma^*$" is undefined. The comp anchor penalizes non-trivial holonomy unless it is encoded in $U^{\rm base}$.
8. **Minor — Lemma 3.12(3).** Not proved in-paper; relies on a blog post (Boumal 2024) and a 2026 arXiv preprint (Jin), neither peer-reviewed. The strict-saddle wording is stronger than "no spurious minima".
9. **Minor — Thm 3.17 Part B.** A perturbative sketch: $c_{\rm res}$ uncomputed, "moderate" unquantified, no lattice extension, a typo in the guiding-center equation, and "spectral abscissa" misused for the spectral gap. The sign is correct (my derivation).
10. **Minor — Remark 3.18.** The numbers cannot be reproduced (parameters missing). $\mathrm{Pe}_{\rm gyro}$ is defined inconsistently with (6.11). The 0.3 factor is underived. The "1D Kramers" wording is imprecise.
11. **Minor — Thm 3.19.** Omits the $\alpha I$ term (threshold becomes $\lambda>c^2\lambda_{\min}+\alpha$). Global minimality and convergence are not shown (minimality holds; I proved it). $-I_d\in SO(d)$ needs even $d$. The result is elementary.
12. **Minor — Remark 3.13.** Mixed Hessian normalizations ($H_{12}=1/8$ is Givens-normalized; the $\lambda$ values are Frobenius-orthonormal).
13. **Minor — Prop 3.16.** "Unidirectional" overstates; (3.31) holds as written only for $\kappa_\mu\ge0$; stability is the classical gyroscopic-stability result.
14. **Minor — §3.4 framing.** The clash is threshold-dependent (survives with bias below $\beta/\mu\approx0.095$).
15. **Minor — Prop 3.20.** "Morse" is loose (non-isolated critical sets at repeated $-1$ eigenvalues).
16. **Cosmetic.** Empty "1." items; overlapping equation numbers (3.24), (3.25), (3.34); subscript glitches "$\tilde w_{e(1-\tilde w_e)}$", "$\mu_{w(q_e-\dots)}$", "$\lambda_{i(r_i^2-1)}$"; "1,\frac{000}{1},000"; nonstandard "$S^5_{\mathbb C}$"; "Exact Global" titles where the result is per-geodesic.

---

## 13. Notation glossary (this range)

- $d_m$, $d_c$, $d_{\rm sig}$: head dimensions of the mem, comp and sig sectors ($d_m=6$ for $S_5$). $K_m$, $K_c$: number of mem and comp heads.
- $B_d^+$: signed permutation matrices in $SO(d)$, $|B_d^+|=2^{d-1}d!$. $\rho:S_5\hookrightarrow SO(6)$: $\rho(\sigma)=P_\sigma\oplus\mathrm{sgn}\,\sigma$. $C_5=\rho((12345))$.
- $V_{\rm disc}(U)=\frac{\mu_{\rm disc}}4(d-\sum U^4_{ab})$: single-head crystal potential. $\mu_{\rm disc}$: crystal stiffness. $S_4=\sum U^4_{ab}$. $M=U^TU^{\odot3}$.
- $E_{pq}=(e_pe_q^T-e_qe_p^T)/\sqrt2$: orthonormal basis of $\mathfrak{so}(d)$. $J_{qp}=e_qe_p^T-e_pe_q^T$: Givens generator.
- $\beta$ ($\beta_{\rm comp}$): Wilson plaquette coupling. $N_p$: plaquettes incident to an edge (4 in cubic 3D). $H_p$, $H_p^{\rm base}$: plaquette holonomy and its target. $S_{p\setminus e}$: staple.
- $\epsilon_{\rm mem}$: matter-to-crystal torque ratio (3.25). $c_{\rm mem}$, $w$, $w^{\rm mem}_{\max}$: strain speed and edge weight. $\psi$: angle between $\phi_i$ and $P\phi_j$. $\theta_{\rm eq}$: locked equilibrium angle. $\epsilon_\perp$: threshold at $\psi=\pi/2$. $s^*$: trapping radius. $\mathcal B(P,s^*)$: geodesic ball.
- $K=\hat a\hat b^T-\hat b\hat a^T$: rank-2 write generator. $R(\hat a,\hat b,\theta)$: Rodrigues write.
- Write sequence: $U_n^+$ (post-write), $U_n^{\rm reg}$ (post-regeneration), $R_n$ (target), $\tilde R_n$ (noisy write), $P_n=R_1\cdots R_n$, $\delta_n$, $\delta_{\max}$, $\theta^*$, $\theta_{{\rm res},n}$.
- $d_{\max}(Q)=\|\log Q\|_{\rm op}$: largest principal angle. $\gamma_{\rm reg}=e^{-\eta_U\mu\Delta t_{\rm regen}}$. $\eta_U$: link relaxation rate.
- Dispersion: $m$ (mass), $\gamma$ (damping), $M^2_{\rm eff}$ (local curvature), $\kappa_\mu$, $\kappa_{ij}$ (chiral fluxes), $\Omega^{\rm gyro}$ (on-site skew gyroscope), $\sigma_s$, $u_s$ (its eigenvalue and eigenvector), $B(k,s)$ (gyroscopic shift), $\Omega_0^2(k)$ (stiffness symbol), $\omega_\pm$, $v_g$.
- $\tilde\gamma(z)=\gamma(z)/m(z)$: mass-normalized damping. $\alpha_\tau$, $\alpha_\gamma$, $\tau_0$, $\gamma_0$: scaling constants (3.20). $\alpha=v^2/\gamma^2$ (Thm 3.17; distinct from $\alpha^{\rm mem}$). $\Gamma_{\rm slow}$: slowest decay rate.
- Two-layer model: $\kappa_\perp(z)=4^z\kappa_0$; $\tilde H,\tilde\Gamma,\tilde G$; $\tilde\kappa=\kappa/\sqrt{m_0m_1}$; $c_{\rm res}$; $\mathcal A(\kappa)$; $\mathrm{Pe}_{\rm gyro}$ (gyroscopic Péclet number).
- Higgs and disagreement: $\Delta_U$ (connection Laplacian, $(-\Delta_U\phi)_i=\sum_jw_{ij}(\phi_i-U_{ij}\phi_j)$), $\lambda_{\min}$, $D(t)$ (Dirichlet disagreement), $D_\infty$, $\lambda$ (Higgs stiffness), $N$ (vertex count), $\phi^*$ (vacuum), $\rho$ (vacuum norm in A.11).
- Anchor: $M_e=U^{\rm comp\,T}_eU^{\rm base}_e$, $W_e=c_UI+\mathrm{sym}(M_e)$, $c_U>1$, $\mu^{\rm comp}_U$, $\theta_a$ (eigenplane angles), $\theta^*=\arccos(-1/c_U)$.
- Gate: $q_e$ (gate logit), $q^{\rm base}$, $\tilde w=\sigma(q)$, $\Delta w=w_{\max}-w_{\min}$, $\mu_w$ (KL strength), $D_{\rm KL}$.
- Readout: $A^{\rm mem}_i=\alpha^{\rm mem}(z_i)I$ (isotropic mass), $\Omega_{\rm in}$, $\Omega_{\rm read}$ (ports), $Q$ (path holonomy), $\rho(t)$ (envelope, Thm 3.21), $r_i(t)$ (scalar amplitude), $E_{\rm mc}$ (boundary mem–comp coupling), $j_i(t)$ (drive).

## 14. Cross-references

- Def. 3.1 (p. 8–9): open $X_0\times Y_0$ base, so $\mathcal K$ is simply connected (relevant to Thm 3.11(3)).
- Def. 3.3, (3.2)–(3.10), Table 2 (pp. 9–11): sector parameter locks used by Thm 3.11.
- (3.11)–(3.14), Thm 3.4 (p. 11–12): EOM, zero-work $G(U)$, $\dot L\le0$; basis of Prop 3.16 and Thm 3.17.
- Thm 3.5 (p. 12): Bianchi identity for comp (cited in Thm 3.11).
- (3.20) (p. 14): volume-matched $m(z),\gamma(z)$, giving $\tilde\gamma(z)$.
- Thm 3.9 (p. 14): continuum chiral speeds, consistent with (3.31) with $\tilde\kappa=2\kappa$.
- §4.2: Higgs self-tunes the multigrid critical mass shift (Thm 3.19).
- A.14 / Lemma 4.1 (p. 62): defines $\rho(\sigma)=P_\sigma\oplus\mathrm{sgn}\,\sigma$.
- §4 (Thm 4.2): KL-gate equilibrium (3.35) used to sever decoys.
- §5.1 / App. B Part (d) (pp. 33, 67–68): non-destructive multi-probe readout uses Thm 3.14 and Thm 3.21. Rodrigues transposition writes give $b=O(1)$ precision vs $\Omega(\log N)$.
- §5.3 / App. B (pp. 33, 72): $\epsilon^{\max}_{\rm mem}:=c^2_{\rm mem}w_{\max}r^2_{\rm bound}/\mu_{\rm disc}<\frac12$ via the gauge maximum principle; 100× spike gives $\max\epsilon=0.0166$.
- §6.1 Thm 6.4 (p. 37), App. C.4: bimodal damping window, $\mathrm{Pe}_{\rm gyro}$ (6.11), resonant siphoning formula; "3.54×" acceleration.
- §6.2: $O(1/\mu_{\rm disc})$ EP gradient extinction (−99.1% at $\mu_{\rm disc}=200$), the reason $\mu^{\rm comp}_{\rm disc}=0$; benign landscape cited again.
- §6.4: $\lambda_{\rm gauge}=\mu_U/(2(c_U+1))=0.5714$ and the 155.38° peak.
- §7.1 Table 12: rows for Thm 3.5 / Prop 3.20 (155.38° vs trace 93.63°) and Thms 3.14 / 3.21 (0.499 / 0.501; $1.07\times10^{-15}$).
- §7.2 hard wall 6: velocity-space $Gv$ preserves Gibbs, no 1D Kramers speedup (2.81 vs 3.04 switches).
- §7.3 Gate D1: $\mathrm{Pe}_{\rm gyro}\lesssim1$ calibration.
- §2 (p. 6–7): ℓ4 landscape "conjectured by Zhai et al. (2020), analyzed by Boumal (2024), completely classified by Jin (2026)".

**External references checked by web search (existence only):** Boumal, "Maximizing the 4-norm over orthogonal matrices has a benign landscape", Race to the Bottom blog (https://www.racetothebottom.xyz/posts/four-norm-orthogonal/); Jin, arXiv:2607.12431 (https://arxiv.org/pdf/2607.12431); Zhai et al., JMLR 2020 (https://arxiv.org/pdf/1906.02435).
