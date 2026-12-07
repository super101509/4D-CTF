> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader E — §5.1–5.2 (pp. 26–32) + Appendix B.1–B.4 (pp. 66–71)

**Paper:** *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*, 82 pp.
**Scope of this file:** Definition 5.1, Table 5, Theorem 5.2, Proposition 5.3, Theorem 5.4, Table 6, Proposition 5.5,
Theorem 5.6, Theorem 5.7, Proposition 5.8 (§5.1); Theorem 5.9, Theorem 5.10, Table 7, Theorem 5.11 (§5.2); their proofs in
Appendix B.1 (p. 67–68), B.2 (p. 68), B.3 (p. 68–69), B.4 (p. 70–71).
Read from page images (authoritative), with zoomed 220-dpi crops; text extraction only used for search.
Orientation pages read: 1, 4–5, 9–11; context pages consulted (text + images where needed): 13, 15–16, 21, 26, 46–48.

Convention in this file: **[Paper]** = what the paper says; **[Assessment]** = this reader's own evaluation; **[Check]** = a
computation this reader ran (scripts in `../reader-scripts/E_scripts/`).

Typesetting note (applies throughout the range, cosmetic): the PDF is Typst-generated and has two systematic glitches.
(1) Every numbered list inside a theorem starts with an **empty first item** "(i)" / "1.", so the *statement* labels
substantive parts (ii), (iii), (iv) while the *proofs* label the same parts (i), (ii), (iii). (2) Typst slash precedence:
an expression typed `x / log N` renders as $\frac{x}{\log}N$, `B_vec (N) / Cut` renders as $B_{\rm vec}\frac{N}{\rm Cut}$,
`φ(s)/φ(t)` renders as $\phi\frac{s}{\phi}(t)$, `a_i (t)` renders as $a_{i(t)}$. Below I always write the intended
expression and flag only where the glitch changes meaning.

---------------------------------------------------------------------------------------------------------------------

## 0. Orientation: notation inherited from §3 (needed to read §5)

* Complex $\mathcal K=(\mathcal V,\mathcal E,\mathcal P,\mathcal C)$ (Def. 3.1): dyadic $b_{\rm rg}=2$ pyramid over an
  $X\times Y$ base, layers $z=0,\dots,Z-1$, $\mathcal V_z=\{(x,y,z):0\le x<X_z,0\le y<Y_z\}$, $X_z=\lceil X_0/2^z\rceil$;
  horizontal 4-neighbour edges $\mathcal E_\parallel$, vertical parent–child edges $\mathcal E_\perp$
  ($P=(X,Y,z+1)$ to $\mathrm{ch}(P)=\{(2X+\alpha,2Y+\beta,z)\}$); plaquettes (squares, triangles, trapezoids) and
  3-cells (types A/B/C). Prop. 3.2: $V_\Omega=\sum_z X_zY_z<\tfrac43N+O(L)$, $\mathrm{diam}\le 2(Z-1)=O(\log L)$,
  $\deg\le 9$, $\lambda_{\max}(-\Delta_U)\le 2\max_i\sum_j w_{ij}\le 18w_{\max}$.
* Three-sector fibre (Def. 3.3, eq. 3.2–3.3): $\mathbb R^{d_z}=\mathbb R^{d_{\rm sig}}\oplus\bigoplus_{k=1}^{K_m}\mathbb R^{d_m}
  \oplus\bigoplus_{r=1}^{K_c}\mathbb R^{d_c}$, $d_{\rm sig},d_m,d_c\in\{4,6,8\}$ ($d_m=6$ for $\rho:S_5\hookrightarrow SO(6)$),
  connections $U_{ij}=U_{ji}^T\in G_z=SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$, head width
  $d_h=\max(d_{\rm sig},d_m,d_c)$.
* Lyapunov functional (3.5–3.10): $L=K(v)+E$, $K=\tfrac12\sum_i\langle v_i,M_iv_i\rangle$,
  $E=E_{\rm pot}+E^\parallel_s+E^\perp_{\rm RG}+E^{\rm comp}_{\rm YM}+E^{\rm mem}_{\rm disc}+E^{\rm spec}_{\rm anchor}
  +E^{\rm comp}_{\rm gate}+E^{(3)}_{\rm cell}+E_{\rm mc}$ with
  - Higgs $E_{\rm pot}=\sum_i\sum_s[\tfrac{\lambda^{(s)}}4(\|\phi^{(s)}_i\|^2-1)^2+\tfrac12\phi^{(s)T}_iA^{(s)}_i\phi^{(s)}_i]$,
  - strain $E^\parallel_s=\tfrac{c^2}2\sum_{\{i,j\}\in\mathcal E_\parallel}\sum_s w^{(s)}_{ij}\|\phi^{(s)}_i-U^{(s)}_{ij}\phi^{(s)}_j\|^2$,
  - crystal $E^{\rm mem}_{\rm disc}=\tfrac{\mu_{\rm disc}}4\sum_e\sum_k\big(d_m-\sum_{a,b}(U^{{\rm mem},(k)}_{e,ab})^4\big)$ (3.8),
  - clause cell $E^{(3)}_{\rm cell}(\phi^{\rm comp})=\sum_{a\in\mathcal C}\tfrac{\kappa_a}8\prod_{r=1}^3\big(1-\sigma_{a,r}\langle\phi^{\rm comp}_{i_{a,r}},e_{a,r}\rangle\big)$.
* Dynamics (3.11–3.13): $\dot\phi=v$, $M\dot v=-\nabla_\phi E-\Gamma v+G(U)v+J(t)$; $\dot U_e=-\eta_U U_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E)$;
  gyroscopic $(G(U)v)_i=\Omega^{\rm gyro}_iv_i+\sum_j\kappa_{ij}U_{ij}v_j$ with $\kappa_{ji}=-\kappa_{ij}$ (zero work, Thm 3.4).
  Phases WRITE (latched Rodrigues writes on $U^{\rm mem}$ + $E_{\rm disc}$ regeneration) / RELAX / READ (residuals
  $\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs}/\mathcal R_{\rm task}$ → COMMIT/SAT, CONTINUE, ABSTAIN/UNKNOWN).
* Table 2 (locked): sig: $\beta=\mu_{\rm disc}=\mu_U=0$; mem: $\beta=\mu_U=0$, $\mu_{\rm disc}>0$ ($\epsilon_{\rm mem}<\tfrac12$);
  comp: $\beta>0$, $\mu_{\rm disc}=0$, $\mu_U>0$.
* §3.4 results used here: Thm 3.14 (coordinate-plane crystal law $V_{\rm disc}(\theta)=\tfrac{\mu_{\rm disc}}4\sin^2 2\theta$,
  $\theta_{\rm basin}=\pi/4$, $\tan 2\theta(t)=e^{-\eta_U\mu_{\rm disc}t}\tan2\theta_0$; saddle-node lock for $\epsilon_{\rm mem}<\tfrac12$;
  **part 4 explicitly says the general-direction extension (3.27) is an open analytic problem, only checked numerically on
  SO(6)**); Thm 3.15 (infinite-horizon non-accumulation with regeneration-time condition (3.29)).
* MH-FatRG cell (Thm 3.7, eq. 3.16): parent at level $z+1$ has $2K_z$ heads split into a Scaling slot (with Higgs) and a
  zero-centred Wavelet slot; each vertical link carries two group elements $(U^{(0)}_{P,c},U^{(1)}_{P,c})\in SO(d_h)^{K_z}\times SO(d_h)^{K_z}$.

---------------------------------------------------------------------------------------------------------------------

## 1. Definition 5.1 — Finite-Precision 4D-CTF Dynamical Machine (p. 27)

### (a) Restatement [Paper]
A finite-precision machine $\mathcal M_{\rm 4D\text{-}CTF}(\mathcal K,\boldsymbol d,b,T)$:
* operates on the multiscale $b_{\rm rg}=2$ complex $\mathcal K$ of §3 with base surface $X\times Y=L^2=N$,
  $Z=\lceil\log_2\max(X,Y)\rceil+1$, $V_\Omega<\tfrac43N$, $\max\deg\le9$;
* fibre bundle $SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$;
* unified Lyapunov energy $L=K(v)+E$ including $E^\perp_{\rm RG},E^{\rm spec}_{\rm anchor},E^{\rm comp}_{\rm YM},E^{\rm mem}_{\rm disc},
  E^{\rm comp}_{\rm gate},E^{(k)}_{\rm cell}$ and Volume-Matched RG scaling;
* $b$-bit scalar arithmetic per continuous coordinate, plus $O(1)$-bit local edge/vertex latch registers $\xi_e$;
* total internal bit capacity
$$S_{\rm bits}=\Theta\Big(b\Big(\sum_{z=0}^{Z-1}V_zd_z+\sum_{z=0}^{Z-1}|\mathcal E_z|\,d_zd_h\Big)+|\mathcal E|\Big)\qquad(5.1)$$
* processes causal surface inputs on $\Omega_{\rm in}\subset\{z=0\}$ over $T$ discrete micro-steps, then emits a verified output
  or a principled abstention via $(\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs},\mathcal R_{\rm task})$.

Reading of (5.1): first term = field coordinates ($V_z$ vertices × $d_z$ fibre width × $b$ bits); second = block-diagonal
connection storage ($|\mathcal E_z|$ edges × $K_z$ blocks × $d_h^2$ = $d_zd_h$ entries × $b$ bits); third = $O(1)$ latch bits
per edge. Velocities and gates are absorbed in $\Theta$.

### (b) Meaning / role
Fixes the "machine model" for the complexity statements of §5: a finite-precision, discrete-time, spatially local
dynamical system whose memory is $S_{\rm bits}$. With $V_\Omega=O(1)$ it is a finite automaton (Regime A); with
problem-scaled $V_\Omega=\Theta(n)$ it is a cellular-automaton-like parallel machine (Regimes B1–B3).

### (c) Proof
Definition — none.

### (d) [Assessment] — model-of-computation precision
What is specified: precision ($b$ bits/coordinate), memory ($S_{\rm bits}$), time ($T$ micro-steps), input locus
($\Omega_{\rm in}$ on the surface, causal pulses), output (verified answer or abstention via residuals).
What is **not** specified, but matters for the complexity claims:
1. The time discretisation/integrator of (3.11)–(3.12) and the rounding mode (needed to make "$b$-bit arithmetic" a
   deterministic transition function).
2. What the $O(1)$-bit latches may compute. Several proofs (Thm 5.2 Schmitt latch, Prop 5.3 READ-NEIGHBORS/WRITE-UPDATE
   micro-cycle, Thm 5.6 3-bit flux latch) use them as arbitrary finite-state local controllers; if so the machine is a
   hybrid CA + ODE, and simulation results become nearly immediate.
3. Uniformity: $|\theta|=O(1)$ "translation-equivariant templates" is asserted per regime, but no formal uniformity
   condition (how the machine for size $n$ is generated) is given; NL/P statements about *machines* need it.
4. Acceptance: outputs are three-valued (COMMIT/SAT vs ABSTAIN/UNKNOWN), i.e. a partial decider; the regime statements
   mix "decides" (Prop 5.3(ii)) and "sound SAT/honest UNKNOWN" (Thm 5.7).
5. Minor: Prop. 3.2 gives $V_\Omega<\tfrac43N+O(L)$; Def. 5.1 drops the $O(L)$ (exact only for dyadic $L$:
   $\sum_{z=0}^p4^{p-z}=(4N-1)/3$).
6. "Volume-Matched RG scaling" ($w,m\propto4^z$) is listed in the definition while §5.2 uses the MH-FatRG width law
   $d_z=d_02^z$; how the two coexist is not stated here.

### (e) Numerical evidence — none.

---------------------------------------------------------------------------------------------------------------------

## 2. §5.1 opening paragraph and Table 5 (p. 27)

[Paper] "Any fixed-capacity finite-precision dynamical machine ($S_{\rm bits}=O(1)$ independent of input length $N$) has at
most $2^{S_{\rm bits}}$ global configurations and is therefore strictly contained in REG as an unbounded-length language
recognizer — an honest upper bound shared by RNNs, Mamba-2 (Dao & Gu 2024) and DeltaProduct (Siems et al. 2025). Yet
within REG, Barrington (1989) proved that the word problem of any non-solvable finite group (minimally $S_5$,
$|S_5|=120$) is NC¹-complete under AC⁰ reductions, separating it from fixed-depth log-precision Transformers
($\subseteq$ TC⁰ without chain-of-thought; Merrill, Petty & Sabharwal 2024) assuming TC⁰ ⊊ NC¹."

### Table 5 (reproduced in full): *Formal complexity classification of finite-precision 4D-CTF across scaling regimes.*

| Scaling Regime | Lattice $V_\Omega$ | Params $\lvert\theta\rvert$ | Time $T$ | Complexity Class & Architectural Capability |
|---|---|---|---|---|
| **A** (Fixed-space stream) | $O(1)$ | $O(1)$ | $O(N)$ | $\subseteq$ REG; solves NC¹-complete $S_5$ word problem at constant precision $b=O(1)$ (Theorem 5.2). |
| **B1** (Spatial extrapolation) | $\Theta(n)$ | $O(1)$ | $O(L_{\rm path})$ | Undirected/directed shortest-path & reachability (L/NL-complete) with zero-shot size extrapolation (Theorem 5.6). |
| **B2** (Adaptive compute) | $\Theta(n)$ | $O(1)$ | poly$(n)$ | Simulates DSPACE$(n)$ deterministic CAs/TMs; captures all of P (Proposition 5.3). |
| **B3** (NP-complete CSPs) | $\Theta(n+m)$ | $O(1)$ | $T_{\max}$ | Exact zero-gap 3-SAT energy reduction ($E^{(3)}_{\rm cell}$); not poly-time worst-case solver (sound SAT, honest UNKNOWN, Theorem 5.7). |

### [Assessment] of the paragraph and of each row
* Finite-state ⇒ regular: correct (a deterministic machine with $2^{S_{\rm bits}}$ states driven by a finite input alphabet
  with bounded micro-steps per symbol recognises a regular language). "Strictly contained in REG" is loose wording: the
  class of such machines is contained in (and, given arbitrary latch logic, equal to) REG.
* Barrington (1989): correct attribution (width-5 permutation branching programs = NC¹; word problem of a non-solvable
  group is NC¹-complete under AC⁰ (indeed projection) reductions). **Factual slip:** the smallest non-solvable group is
  $A_5$ (order 60), not $S_5$ (order 120).
* TC⁰ for log-precision fixed-depth Transformers/SSMs (Merrill–Sabharwal; Merrill–Petty–Sabharwal 2024): correct, and the
  separation is properly conditional on TC⁰ ≠ NC¹.
* Context the paper does not spell out: solving the $S_5$ word problem with $O(N)$ *sequential* steps and $O(1)$ state is
  trivial for any DFA/RNN with ≥ 120 states; NC¹-hardness is a statement about parallel depth. The Regime-A claim is
  therefore about *constant-precision robustness* (Thm 5.2), not about expressivity beyond RNNs; the paper concedes this in
  the "Prior-Art Demarcation" paragraph.
* Row A: consistent with Thm 5.2 (subject to the proof gaps listed there).
* Row B1: Theorem 5.6 covers **undirected** (symmetric-coupling) mazes and yields valid, *not necessarily shortest*, paths
  (2/5 random mazes are 1.023× BFS). The *directed* part relies on Prop 5.3(ii), which is unproven (see §4 below).
  Complexity labels: undirected reachability is L-complete (Reingold 2005/2008); undirected *distance* and directed
  reachability/distance are NL-complete — the "L/NL" label is acceptable.
* Row B2: **overclaim** — see Prop 5.3: $\Theta(n)$ cells × $O(1)$ bits = $O(n)$ bits of memory; with poly$(n)$ time this
  simulates DTISP(poly$(n)$, $O(n)$) ⊆ P ∩ DSPACE$(n)$, not "all of P" (P ⊆ DSPACE$(n)$ is open; Book 1974 showed
  P ≠ DSPACE$(n)$).
* Row B3: honest (sound certificate, no poly-time claim). "Exact zero-gap" holds on binary configurations only (see Thm 5.7).

---------------------------------------------------------------------------------------------------------------------

## 3. Prior-Art Demarcation on $S_5$ (p. 27) and Theorem 5.2 (p. 27–28; proof B.1 p. 67–68)

### Prior-art paragraph [Paper]
Single-layer $S_5$ tracking via $n_h=4$ generalized Householder reflections (eigenvalues in $[-1,1]$) is already in
Siems et al. (2025) and Grazzi et al. (2025); expressing $S_5$ is not claimed as novel. Novel claim: $E^{\rm mem}_{\rm disc}$
regeneration collapses required precision from $b=\Omega(\log N)$ to $b=O(1)$ as $N\to\infty$, "driven purely by causal
dispersed wavepackets without global token broadcast."

### (a) Restatement of Theorem 5.2 (Constant-Precision Infinite-Horizon Non-Abelian State Tracking and Causal Waveguide Write–Read)
Let $G=S_k$ ($k\ge5$; $d_m=k+1$) embed faithfully into $B^+_{k+1}\subset SO(k+1)$ via $\rho(\sigma)=\mathrm{diag}(P_\sigma,\det P_\sigma)$.
Consider a minimal $\mathcal M_{\rm 4D\text{-}CTF}$ with $V_\Omega=O(1)$, a calibrated linear isotropic sig waveguide
($\lambda_{\rm sig}=0$, $A^{\rm sig}_i=\alpha^{\rm sig}I$, orthogonal $U^{\rm sig}_e\in SO(d_{\rm sig})$) leading to a cut-plane memory
edge $e_{\rm mem}=(i\leftarrow j)$ with $\beta^{\rm mem}=\mu^{\rm mem}_U=0$, $\mu_{\rm disc}>0$, interior isotropic
$A^{\rm mem}_i=\alpha^{\rm mem}(z_i)I$, and non-destructive readout bound $\epsilon_{\rm mem}<\tfrac12$. Decompose each input token
$\sigma_n\in S_k$ into $r_n\le k-1$ transpositions ($r_n\le4$ for $S_5$), injected as causal pulses
$J_{\rm in}(t)=\psi(t)\hat u_0$ separated by $\Delta t_{\rm sub}$. Suppose
* (ii) tail ratio $\eta_{\rm tail}:=\sup_{t\ge\Delta t_{\rm sub}}|a_i(t)/a_{\rm peak}|<\min\big(\tfrac{\theta_{\rm lo}}{\theta_{\rm hi}},\tfrac12\sin(\tfrac\pi4-\delta_{\rm gate})\big)$;
* (iii) each local Schmitt-peak-refractory latch $\xi_e$ samples $\hat u=\phi^{\rm sig}_i(t_{\rm peak})/\|\phi^{\rm sig}_i(t_{\rm peak})\|_2$
  and applies one closed-form $O(d_m^2)$ Rodrigues right-multiplication
  $R(\hat a,\hat b,\theta)=I+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)$
  with per-write angular/axis error $\delta_{\rm write}=\delta_{\rm gate}+\delta_{\rm ISI}<\theta_{\rm basin}=\pi/4$.

Then (a) **peak-direction dispersion invariance** holds exactly: for arbitrary scalar dispersion/damping/attenuation in
$a_i(t)$, $\hat\phi^{\rm sig}_i(t_{\rm peak})=T^{\rm sig}_{i\leftarrow{\rm in}}\hat u_0$; (b) every transposition triggers $\xi_e$ in strict causal
FIFO order with zero misses and zero ringing double-writes; (c) between writes $E^{\rm mem}_{\rm disc}$ contracts errors inside
$[0,\pi/4)$ isotropically ($\mathrm{Hess}\,E^{\rm mem}_{\rm disc}(P)=\mu_{\rm disc}I_{d_m(d_m-1)/2}$), giving constant bit precision
$b=O(\log k)=O(1)$ independent of $N\to\infty$ (versus $b=\Omega(\log N)$ for unquantized noisy orthogonal/Householder
products whose flat zero-modes accumulate $\Theta(\sqrt N\sigma_\theta)$ drift); (d) $k$ weak orthogonal basis probes recover
the exact stored permutation at $\Omega_{\rm read}$ without dislodging $U^{\rm mem}_{e_{\rm mem}}$.

### (b) Meaning / why needed
This is the "Regime A" capability: an $O(1)$-size machine tracks an unbounded stream of non-Abelian group elements with
constant precision, because the $\ell_4$ crystal potential acts as an error-correcting attractor that re-quantises the
memory matrix to the nearest signed permutation after each write. The sig waveguide carries the "which transposition"
information as a *direction* in $\mathbb R^{d_{\rm sig}}$, which survives dispersion because the waveguide is linear and
isotropic.

### (c) Proof walkthrough (Appendix B.1)
**Part (a).** Waveguide ODE
$$m_i\ddot\phi^{\rm sig}_i+\gamma_i\dot\phi^{\rm sig}_i+\alpha^{\rm sig}\phi^{\rm sig}_i-c^2_{\rm sig}\sum_{j\in\mathcal N(i)}w^{\rm sig}_{ij}(U^{\rm sig}_{ij}\phi^{\rm sig}_j-\phi^{\rm sig}_i)-\sum_{j\in\mathcal N(i)}\kappa_{ij}U^{\rm sig}_{ij}\dot\phi^{\rm sig}_j=\mathbf 1_{i=i_{\rm in}}\psi(t)\hat u_0\qquad(B.1)$$
on a tree/chain (unique path $\pi({\rm in}\to i)$) or flat-holonomy waveguide with path-independent transport
$T^{\rm sig}_{i\leftarrow{\rm in}}=\prod_{e\in\pi}U^{\rm sig}_e$. Gauge transform $\tilde\phi_i:=(T_{i\leftarrow{\rm in}})^T\phi_i$; since
$U_{ij}T_{j\leftarrow{\rm in}}=T_{i\leftarrow{\rm in}}$ along every edge, (B.1) becomes an identity-coupled linear vector ODE driven only
along $\hat u_0$ with zero initial data; components $\perp\hat u_0$ solve the homogeneous equation with zero data and vanish.
Hence $\tilde\phi_i(t)=a_i(t)\hat u_0$, $\phi_i(t)=a_i(t)T_{i\leftarrow{\rm in}}\hat u_0$, and at any peak with $a_i(t_{\rm peak})>0$
normalisation gives $\hat\phi_i(t_{\rm peak})=T_{i\leftarrow{\rm in}}\hat u_0$.

**Part (b).** Transposition $(pq)$: $\hat a=(e_p-e_q)/\sqrt2$, $\hat b=e_{k+1}$, $K=\hat a\hat b^T-\hat b\hat a^T\in\mathfrak{so}(k+1)$,
$K^2=-(\hat a\hat a^T+\hat b\hat b^T)$, $K^3=-K$, so
$$\exp(\theta K)=I+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)\qquad(B.2)$$
and $R(\hat a,\hat b,\pi)=I-2\hat a\hat a^T-2\hat b\hat b^T$ swaps $e_p\leftrightarrow e_q$, negates $e_{k+1}$, fixes the rest
$=\rho((pq))$. Latch logic: enter REFRACTORY at peak detection ($r_{\rm prev}\ge\theta_{\rm hi}$, $r(t)<r_{\rm prev}$); post-peak
ringing below $\theta_{\rm hi}$ cannot re-trigger; by $\Delta t_{\rm sub}$ the envelope is below $\eta_{\rm tail}a_{\rm peak}<\theta_{\rm lo}$
("taking $\theta_{\rm hi}\le a_{\rm peak}$"), re-arming before the next pulse. Residual tails of earlier pulses (geometric,
$\sum_{\ell\ge1}\eta^\ell$) give $\phi(t^{(m)}_{\rm peak})=a_{\rm peak}\hat v_m+\delta_{\rm tail}$, $\|\delta_{\rm tail}\|\le\frac{\eta}{1-\eta}a_{\rm peak}$, hence
$$\delta_{\rm ISI}\le\arcsin\Big(\frac{\eta_{\rm tail}}{1-\eta_{\rm tail}}\Big)<\frac\pi4-\delta_{\rm gate},$$
so every write lands inside the $\theta_{\rm basin}=\pi/4$ basin of the target $P_m\in B^+_{k+1}$.

**Part (c).** For $P\in B^+_{d_m}$, $\Omega\in\mathfrak{so}(d_m)$: $\sum_{ab}U_{ab}(\epsilon)^4=d_m+2\epsilon^2\mathrm{tr}(\Omega^2)+O(\epsilon^4)
=d_m-2\epsilon^2\|\Omega\|_F^2+O(\epsilon^4)$, so $E_{\rm disc}(Pe^{\epsilon\Omega})=\tfrac{\mu_{\rm disc}}2\epsilon^2\|\Omega\|_F^2+O(\epsilon^4)$, i.e.
$\mathrm{Hess}=\mu_{\rm disc}I$ in an orthonormal Frobenius basis. Along a Givens plane $E=\tfrac{\mu_{\rm disc}}4\sin^2(2\theta)$:
basin radius $\pi/4$, closed-form $\tan2\theta(t)=e^{-\eta_U\mu_{\rm disc}t}\tan2\theta_0$ (Appendix A). With roundoff
$\varepsilon_{\rm mach}=2^{-b}$ the residual angle obeys
$$\theta_{n+1}\le\rho_{\rm reg}(\theta_n+\delta_{\rm write})+C_k\varepsilon_{\rm mach},\quad\rho_{\rm reg}<1;$$
"whenever $\theta_n+\delta_{\rm write}<\theta_{\rm basin}$ and $C_k\varepsilon_{\rm mach}<(1-\rho_{\rm reg})(\theta_{\rm basin}-\delta_{\rm write})$ —
requiring only $b=O(\log k)$ bits — induction yields $\sup_n\theta_n\le\frac{\rho_{\rm reg}\delta_{\rm write}+C_k\varepsilon_{\rm mach}}{1-\rho_{\rm reg}}<\theta_{\rm basin}$."
Contrast: $\mu_{\rm disc}=0\Rightarrow\rho_{\rm reg}=1$, Brownian drift $\Theta(\sqrt N\sigma_\theta)$ (or $\Theta(N\sigma_\theta)$ with bias),
needing $b=\Omega(\log N)$.

**Part (d).** $e_{\rm mem}$ is an insulating cut-plane; with $\epsilon_{\rm mem}<\tfrac12$ the saddle-node lock theorem of
Appendix A (Thm 3.14(3)) keeps $U^{\rm mem}$ in the basin of $P_{\rm final}$; each probe $e_r$ arrives at $\Omega_{\rm read}$ as
$T^{\rm mem}_{{\rm out}\leftarrow i}P_{\rm final}T^{\rm mem}_{j\leftarrow{\rm in}}e_r$, determining the columns of $P_{\rm final}$; the $(k+1)$-th
(parity) column is fixed by $\det P_{\rm final}=+1$.

### (d) [Assessment]
* (a) **Correct and standard** (pure-gauge connection on a tree/flat waveguide is gauge-equivalent to the trivial
  connection; isotropic scalar coefficients decouple the fibre directions). Implicit requirements: $\Omega^{\rm gyro}_i=0$ in
  sig (the on-site gyroscopic term would mix fibre directions; (B.1) silently omits it) and a *positive* peak
  ($a_i(t_{\rm peak})<0$ flips the direction; not handled).
* (b) Rodrigues/transposition algebra: **correct** (standard). Latch argument: a sketch with a **logical slip**: re-arming
  needs $\eta_{\rm tail}a_{\rm peak}<\theta_{\rm lo}$, i.e. $\eta_{\rm tail}<\theta_{\rm lo}/a_{\rm peak}$; the hypothesis
  $\eta_{\rm tail}<\theta_{\rm lo}/\theta_{\rm hi}$ implies this only if $a_{\rm peak}\le\theta_{\rm hi}$, whereas triggering requires
  $a_{\rm peak}\ge\theta_{\rm hi}$ ("taking $\theta_{\rm hi}\le a_{\rm peak}$" makes the inequality go the wrong way). [Check: $\theta_{\rm lo}=0.2$,
  $\theta_{\rm hi}=0.5$, $a_{\rm peak}=1$, $\eta=0.99\cdot0.4$ satisfies the hypothesis but $\eta a_{\rm peak}=0.396>0.2$: no re-arm.]
  The ISI angle bound $\arcsin(\eta/(1-\eta))$ is correct given geometric tails. Additivity $\delta_{\rm write}=\delta_{\rm gate}+\delta_{\rm ISI}$
  is heuristic (triangle inequality on angles, acceptable).
* (c) Hessian computation and the coordinate-plane law are **correct** (I re-derived: with the Frobenius metric,
  $\dot\theta=-\tfrac{\eta_U\mu_{\rm disc}}4\sin4\theta$ ⇔ the stated $\tan2\theta$ law). Three gaps:
  1. **Recursion condition is insufficient.** The fixed point of $\theta\mapsto\rho(\theta+\delta)+C\varepsilon$ is
     $\theta^*=(\rho\delta+C\varepsilon)/(1-\rho)$; keeping every write inside the basin needs $\theta^*+\delta<\theta_{\rm basin}$ ⇔
     $\delta_{\rm write}+C_k\varepsilon_{\rm mach}<(1-\rho_{\rm reg})\theta_{\rm basin}$. The paper's condition
     $C_k\varepsilon<(1-\rho)(\theta_{\rm basin}-\delta)$ does not imply this [Check: $\rho=0.9,\delta=0.5,C\varepsilon=0.01$ satisfies it
     but $\theta^*=4.6$ rad].
  2. **No uniform $\rho_{\rm reg}$.** The exact map $\theta\mapsto\tfrac12\arctan(\gamma\tan2\theta)$ has ratio → 1 and local
     slope → $1/\gamma>1$ as $\theta\to\pi/4$ [Check: $\gamma=e^{-1}$: ratio 0.988, slope 2.72 at $\theta=0.78$]; a constant
     $\rho_{\rm reg}<1$ exists only on $[0,\theta_{\max}]$ with $\theta_{\max}<\pi/4$. §3's Theorem 3.15 handles this correctly with
     condition (3.29); B.1 should have invoked it.
  3. **Basin radius in general directions is not proven.** $\theta_{\rm basin}=\pi/4$ is derived on a single Givens plane;
     Theorem 3.14(4) itself states the general-direction inward-trapping condition (3.27) is an *open analytic problem*,
     verified only numerically on SO(6). Part (c) uses it as established.
  The precision conclusion $b=O(\log k)$ is otherwise reasonable once these hypotheses are made explicit.
* (d) depends on Thm 3.14 (other reader); reading $k$ columns of a signed permutation and fixing the last by $\det=+1$ is
  correct (the last column of a signed permutation is determined up to sign by the others, and the sign by det).
* Framing: products of exact transposition matrices (entries in {0,±1}) are computed *exactly* in floating point, so the
  $\Omega(\log N)$ requirement applies only to noisy/unquantized implementations; $E_{\rm disc}$ regeneration is a
  continuous-time form of re-quantisation to the nearest group element (standard error correction). The claimed
  "sharper separation" is real but modest.
* Overall: (a),(b) algebra complete; latch and (c) are sketches with the specific gaps above.

### (e) Numerical evidence [Paper]
$N=2{,}048$ random $S_5$ tokens → 5,608 wavepackets across a 7-node random-SO(6) chiral chain with ±8° Gaussian gate
jitter: peak-direction error $1.82\times10^{-16}$; 5,608/5,608 exact triggers (max ISI 0.658°); final matrix error
$7.40\times10^{-6}$ and exact 5-probe readout with $E^{\rm mem}_{\rm disc}$; total failure (error 1.5672) without it.
[Check] Expected transpositions per uniform $S_5$ element $=5-H_5=2.7167$ ⇒ $5{,}564\pm41$ for 2,048 tokens; 5,608 is
+1.1σ — consistent. Note the 7-node chain is a tree, so it cannot test the "flat-holonomy" non-tree case of (a).

---------------------------------------------------------------------------------------------------------------------

## 4. Proposition 5.3 — Problem-Scaled DSPACE(n), P, and Directed NL Simulation (p. 28; proof B.2 p. 68)

### (a) Restatement [Paper]
Let $\mathcal M_{\rm 4D\text{-}CTF}$ operate on a translation-equivariant lattice of $V_\Omega=\Theta(n)$ cells with $|\theta|=O(1)$,
fibre dimension $d=O(1)$, precision $b=O(1)$. Then (i) with adaptive time $T(n)={\rm poly}(n)$ it simulates any DSPACE$(n)$
deterministic cellular automaton or Turing machine with $O(1)$ space and step overhead, "capturing all of P"; (ii) encoding
directed edges $(u\to v)$ via skew-symmetric chiral gyroscopic flux $\kappa_{vu}=-\kappa_{uv}>0$ breaks reciprocity without
violating $dL/dt\le0$ and decides directed $s$–$t$ reachability (NL-complete) in $T=O(L_{\rm path})$ micro-steps.

### (b) Meaning
Regime B2/B1: with a problem-sized lattice the machine is at least a CA (Turing-universal in bounded space), and with
chiral flux it can do directed graph search physically.

### (c) Proof walkthrough (B.2)
(i) A $Q$-state radius-1 CA rule $\delta_{\rm CA}:\{1..Q\}^{\Delta+1}\to\{1..Q\}$ embeds into $\Theta(n)$ cells by storing each
symbol as an element of $B^+_{d_m}$ ($|B^+_{d_m}|=2^{d_m-1}d_m!\ge Q$, so $d_m=O(\log Q)$) and running a synchronized two-phase
READ-NEIGHBORS/WRITE-UPDATE micro-cycle of $O(1)$ steps per tick, precision maintained by $E^{\rm mem}_{\rm disc}$; 1D/3D CAs
of size $n$ simulate DSPACE$(n)$ TMs with $O(1)$ slowdown; "adaptive time $T(n)={\rm poly}(n)$ captures all of P."
(ii) Chiral flux "tilts the dispersion cone strictly in the forward direction (Section 3)" with $v^TGv\equiv0$; "combined
with the bistable Higgs threshold of Theorem 5.6 tuned above the backward attenuated amplitude and below the forward
amplified amplitude", wavefronts traverse edges only forward, deciding reachability in $O(L_{\rm path})$.

### (d) [Assessment]
* (i) **The "all of P" conclusion is wrong as stated.** $\Theta(n)$ cells × $O(1)$ bits = $O(n)$ bits of memory; with time
  poly$(n)$ the machine simulates exactly the linear-space, polynomial-time computations, DTISP(poly$(n)$, $O(n)$)
  ⊆ P ∩ DSPACE$(n)$. Whether P ⊆ DSPACE$(n)$ is open, and Book (1974) proved P ≠ DSPACE$(n)$. Also, a DSPACE$(n)$ machine
  may run $2^{\Theta(n)}$ steps, so "simulates any DSPACE$(n)$ machine" also needs exponential, not poly, time. Capturing
  P requires a lattice of size poly$(n)$ (= the space of the P-machine). The CA-in-4D-CTF embedding itself (how the
  continuous dynamics plus latches realise an arbitrary lookup table $\delta_{\rm CA}$ with $O(1)$ parameters) is **asserted,
  not constructed**; if latches may compute arbitrary finite functions it is trivial, otherwise it is unproven.
* (ii) **Unproven, and internally inconsistent with Theorem 5.6.** Gyroscopic forces vanish at rest and do not change the
  equilibria of $E$ (critical points of $E$ are independent of $\kappa$). Under Theorem 5.6's condition (5.2), the
  *static*, symmetric strain coupling of any settled excited neighbour already gives strictly positive net force on
  $[s_-,s_0]$ (and below $s_-$) for every unvisited neighbour, so every neighbour of an excited node eventually switches
  **regardless of edge orientation** — the device would compute undirected reachability. Directionality would require a
  regime in which (5.2) fails and switching is triggered only by forward transients; that regime is neither specified nor
  analysed. Physics caveat: a passive lossless two-port has reciprocal transmission magnitudes ($|S_{21}|=|S_{12}|$ by
  unitarity), so isolation needs loss plus gyration or ≥3-port circulation; "forward amplified amplitude" in a system with
  $dL/dt\le0$ is unexplained. Also, for *negative* instances there is no $L_{\rm path}$; rejection needs $T=O(|V|)$ or a
  diameter bound.
* NL-completeness of directed reachability itself: standard (correct).

### (e) Numerical evidence — none for Prop 5.3.

---------------------------------------------------------------------------------------------------------------------

## 5. Theorem 5.4 and Table 6 — Four-Regime Complexity and Head-Capacity Dichotomy (p. 28–29; proof B.2 p. 68)

### (a) Restatement [Paper]
**Problem.** $G$-STCON$(\mathcal G,s,t,g_{\rm req})$: given a graph $\mathcal G=(V,E)$ (directed in the proof) with edge labels
$\sigma_e\in G$, does there exist a path $\pi:s\to t$ with ordered product $\prod_{e\in\pi}\sigma_e=g_{\rm req}$? Let
$K_{\rm hom}\le|G|$ be "the maximum number of distinct group cosets reaching any junction vertex" (in §4, Thm 4.3:
the number of distinct group elements reachable from $(s,I)$ at a vertex by $t$-avoiding walks of length $\le H$,
maximised over vertices). Then:
* (ii) Fixed finite $G$ ($|G|=O(1)$, e.g. $S_5$), unrestricted **walks**: NL-complete (⊆ P) via the covering space
  $\tilde{\mathcal G}=(V\times G,\tilde E)$ of size $|G||V|$. If $K_{\rm hom}\le K_m$, both local mechanisms of §4 (Spinodal
  Elastic KL-Fracture; $K_m$-Head Tropical Covering-Fiber Wavefronts) solve all instances in one pass of $O(L_{\rm path})$ steps
  without superposition collapse; if $K_m<K_{\rm hom}\le|G|$, any local machine using $K_m$ discrete mem heads obeys the exact
  pigeonhole trade-off $K_m\cdot T_{\rm passes}=\Omega(K_{\rm hom})$.
* (iii) **Simple directed paths** (no repeated vertices): NP-complete even for fixed $G=S_5$.
* (iv) Group order scaling with input ($G=S_k$, $k=\Theta(n)$, $|G|=k!$): **bounded-length walk** reachability is
  PSPACE-complete (and NP-complete on layered DAGs).

### Table 6 (reproduced in full): *Four-regime complexity and head-capacity dichotomy for non-flat multi-path gauge reachability (synchronized with Section 4).*

| Regime | Path / Group Class | Complexity | 4D-CTF v1.1 Local Mechanism & Bound |
|---|---|---|---|
| 1 | Fixed $G$, walks, $K_{\rm hom}\le K_m$ | NL-complete (⊆ P) | Single-pass exact via Spinodal KL-Fracture (Section 4, $K_m=1$) or $K_m$-Head Tropical Wavefront in $O(L_{\rm path})$ steps. |
| 2 | Fixed $G$, walks, $K_m<K_{\rm hom}\le\lvert G\rvert$ | NL-complete (⊆ P) | Exact pigeonhole bound $K_m\cdot T_{\rm passes}=\Omega(K_{\rm hom})$ (empirically tight: $K_m=4$ fails, $K_m=5$ passes at $K_{\rm hom}=5$). |
| 3 | Fixed $G=S_5$, *simple* directed paths | NP-complete | 3-line reduction from Fortune, Hopcroft and Wyllie (1980); certified SAT or honest UNKNOWN/ABSTAIN. |
| 4 | Scaling $S_k$ ($k=\Theta(n)$) or $S_5^m$ | PSPACE / NP-complete | Reduction from Jerrum (1985); exponential covering space $k!\,\lvert V\rvert$ forbids poly-head worst-case solution. |

### (c) Proof walkthrough (in-text sketch p. 29 + B.2 p. 68)
Note: the in-text sketch numbers the parts (i)/(ii)/(iii) for the statement's (ii)/(iii)/(iv) (empty-item glitch).
* **Regimes 1–2.** Covering graph $\tilde E\ni((u,g),(v,g\cdot\sigma_{uv}))$ iff $(u,v)\in E$. By induction on walk length, a
  walk $s\to t$ with product $g_{\rm req}$ exists iff $(s,I_G)\to(t,g_{\rm req})$ in $\tilde{\mathcal G}$; $|\tilde V|=|G||V|=O(|V|)$ and a
  log-space transducer computes $\tilde{\mathcal G}$ on the fly ⇒ NL ⊆ P; NL-hard by $\sigma_e\equiv I_G$.
  Pigeonhole: if a junction $v$ lies on $K_{\rm hom}$ distinct arriving cosets $\{g_1,\dots,g_{K_{\rm hom}}\}$ required to reach
  $t$ while each vertex holds only $K_m$ discrete mem registers, a single pass forwards ≤ $K_m$ distinct orthogonal group
  states ("linear convex combinations $\sum\alpha_rg_r$ leave $SO(d_m)$ and collapse orthogonality"), so enumerating all
  needs $T_{\rm passes}\ge\lceil K_{\rm hom}/K_m\rceil$. When $K_{\rm hom}\le K_m$, §4's $K_m$-head tropical wavefront populates up to
  $K_m$ coset slots per vertex in one $O(L_{\rm path})$ pass.
* **Regime 3.** NP membership: verify a candidate simple path (length ≤ $|V|-1$) in $O(|V|)$. Hardness from DIRECTED
  SIMPLE $s$–$m$–$t$ PATH (NP-complete, Fortune–Hopcroft–Wyllie 1980): same digraph $D$, label every arc leaving $m$ by
  $(01)\in S_5$, all other arcs by $I$, $g_{\rm req}=(01)$. A simple $s\to t$ path visits $m$ 0 or 1 times and, since $m\ne t$,
  leaves it exactly once if it visits it; product $=(01)$ iff it visits $m$.
* **Regime 4.** Jerrum (1985): given $\Gamma\subseteq S_k$, $g_{\rm req}$, binary-encoded $\ell$, deciding whether $g_{\rm req}$ is a
  product of ≤ ℓ generators is PSPACE-complete. A one- (or two-) vertex multigraph with a self-loop per generator embeds
  it into bounded-length $S_k$-walk reachability ⇒ PSPACE-hard. "Restricting to a layered DAG of depth poly$(n)$ places the
  problem in NP, where reducing from 3-SAT (or Subset-Product over $S_5^m$) establishes NP-completeness."

### (d) [Assessment]
* Regimes 1–2 complexity: **correct and standard** for directed graphs (covering/product graph; NL membership by guessing
  the walk with $O(\log|V|)+O(1)$ bits; NL-hardness from directed STCON). For *undirected* graphs with the usual
  inverse-label convention the covering graph is undirected and the problem is in L (Reingold), so "graph" must mean
  digraph — stated only in the proof.
* Pigeonhole "lower bound": a **model-specific counting argument**, not a complexity lower bound. It presupposes that a
  pass can carry only one group element per head and nothing else carries reachability information. A vertex could
  store a $|G|$-bit indicator of reachable group elements (120 bits for $S_5$; ordinary BFS on $\tilde{\mathcal G}$) and solve
  every instance in one pass. "Exact"/"tight" is supported by a single example ($K_{\rm hom}=5$: $K_m=4$ fails, $K_m=5$
  passes); no matching multi-pass upper bound $\lceil K_{\rm hom}/K_m\rceil$ is constructed. Terminology: §5 says "cosets"
  while §4 defines group elements (for strongly connected digraphs, reachable sets are indeed cosets of the loop-holonomy
  subgroup, but that is not argued).
* "Both local mechanisms … solve all instances": overstated — Table 6 itself restricts Spinodal KL-Fracture to $K_m=1$,
  and §4's Theorem 4.2 is stated for single-head gauge-pinned corridors (covered by reader D).
* Regime 3: **correct**. Remarks: (1) the reduction uses only the order-2 subgroup, so NP-completeness holds for any
  non-trivial $G$ (even $\mathbb Z_2$); non-solvability of $S_5$ is irrelevant; (2) FHW 1980 prove the directed
  two-disjoint-paths problem NP-complete; the "simple path through $m$" version follows by a standard one-line reduction
  (cited as if it were their theorem — acceptable). Related known result: even-length simple path in digraphs is
  NP-complete (LaPaugh–Papadimitriou 1984).
* Regime 4: PSPACE-completeness for $S_k$ with **binary** length bound is **correct** (Jerrum 1985; NPSPACE membership
  by guessing the walk while storing vertex, current permutation $O(k\log k)$ bits and a counter $O(\log\ell)$ bits; Savitch).
  The binary encoding of ℓ is essential and appears only in the proof (with unary ℓ the problem is in NP; Even–Goldreich
  1981 NP-hardness). Without any length bound, single-vertex instances are subgroup membership — in P (Schreier–Sims /
  Furst–Hopcroft–Luks). "NP-complete on layered DAGs": **true but not proved in the paper** (bare assertion); a valid
  reduction: Exact Cover by 3-Sets with each element in ≤ 3 sets → subset-product in $\mathbb Z_5^m\subset S_5^m$ (no wrap-around
  since counts ≤ 3 < 5), layer $i$ offering "include $S_i$" (indicator vector) or identity, target all-ones. The
  **PSPACE** label for "$S_5^m$" in Table 6 is **unsupported**: Jerrum's construction needs $S_k$ with growing $k$; nothing in
  the paper (or a standard result I know) gives PSPACE-hardness for direct powers of $S_5$. "Exponential covering space
  forbids poly-head worst-case solution" is valid only conditionally (P ≠ PSPACE / P ≠ NP); large covering spaces alone do
  not preclude efficient algorithms (e.g. subgroup membership).
* The task-brief's "PSPACE-completeness of DFA/permutation-automata intersection non-emptiness" is *not* what the paper
  uses; its PSPACE route is Jerrum's minimum generator-sequence problem, which is the appropriate one for a
  single-vertex group-labelled walk with a length bound. (Unbounded-length intersection non-emptiness for *group* DFAs
  with single final states reduces to subgroup membership and is in P, so that route would not give PSPACE-hardness for
  unbounded walks.)

### (e) Numerical evidence
Table 6 row 2: "$K_m=4$ fails, $K_m=5$ passes at $K_{\rm hom}=5$" (from §4 Table 3 "Pigeonhole Bottleneck" test: 5 branches of
length 2..6 through a vertex $u$, valid length 6; $K_m=4$: 2 overflows; $K_m=5$: exact branch 5, length 7, $\|\Delta\|_F=0$).

---------------------------------------------------------------------------------------------------------------------

## 6. Zero-shot extrapolation paragraph and Proposition 5.5 — Exponential Underflow of Screened-Poisson Diffusion (p. 29; proof B.3 p. 68–69)

[Paper] "Linear harmonic or Screened-Poisson diffusion models $(-\Delta_w+\alpha)\phi=\delta_t$ fail catastrophically on large
grids (15×15 → 45×45)."

### (a) Restatement
On an open unit-weight corridor of hop length $L_{\rm path}$ with mass $\alpha>0$, the exact discrete Green's function of
$(-\Delta+\alpha)\phi=\delta_t$ decays as $\phi(s)/\phi(t)=r(\alpha)^{L_{\rm path}}$ with
$$r(\alpha)=\tfrac12\big(2+\alpha-\sqrt{\alpha^2+4\alpha}\big)<1.$$
On a 45×45 winding serpentine maze ($L_{\rm path}=1{,}056$ hops), $\alpha=0.05$ gives $10^{-102.3}$ (complete FP32 underflow)
and $\alpha=0.50$ gives $10^{-317.9}$ ("complete FP64 underflow").

### (c) Proof (B.3)
Interior vertices satisfy $-\phi_{n-1}+(2+\alpha)\phi_n-\phi_{n+1}=0$; characteristic polynomial $r^2-(2+\alpha)r+1=0$ has roots
$r_\pm=\tfrac12(2+\alpha\pm\sqrt{\alpha^2+4\alpha})$, $0<r_-<1<r_+=r_-^{-1}$, so $\phi(0)/\phi(L_{\rm path})=\Theta(r_-(\alpha)^{L_{\rm path}})$.
$r_-(0.05)=0.8000\Rightarrow r^{1056}=10^{-102.3}<10^{-38}$; $r_-(0.50)=0.5000\Rightarrow 10^{-317.9}<10^{-308}$.

### (d) [Assessment]
Standard and **correct** (transfer-matrix solution of a 1D screened Poisson equation; exact power law only for a
semi-infinite chain, $\Theta(\cdot)$ for finite corridors, as the appendix says). [Check] reproduces $r=0.8$, $\log_{10}=-102.34$;
$r=0.5$, $\log_{10}=-317.89$. Caveats: (1) $1.26\times10^{-318}$ is **representable as an FP64 subnormal** (min subnormal
$4.9\times10^{-324}$) — gradual underflow with ~18 significant bits, not zero, unless flush-to-zero; "complete FP64
underflow" overstates. (2) The lead-in also indicts *harmonic* ($\alpha=0$) models, which Prop 5.5 does not cover
($r(0)=1$; a 1D harmonic profile is linear). (3) The failure is of naive linear-domain potentials; log-domain/min-plus
distance transforms (which is what the Higgs wavefront effectively implements) avoid it.

### (e) Numbers: as above.

---------------------------------------------------------------------------------------------------------------------

## 7. Theorem 5.6 — Unified Symmetric-Higgs Wavefront, Degree-$\Delta_{\max}$ Unpinning, Strictly In-State $O(1)$-Bit Flux Latch (p. 29–30; proof B.3 p. 69)

### (a) Restatement [Paper]
Restrict the locked Higgs potential $E_{\rm pot}(\phi_i)$ to a 1D active axis $s_i=\langle\phi_i,e_1\rangle$ (transverse pinning
$A_i=\alpha_\perp(I-e_1e_1^T)$), under a constant uniform surface bias $J_{\rm bias}=h_{\rm bias}e_1$ strictly below spinodal,
$0<h_{\rm bias}<\frac{2\lambda}{3\sqrt3}$, giving
$$V_{\rm eff}(s)=\tfrac\lambda4(s^2-1)^2-h_{\rm bias}s$$
with metastable unvisited minimum $s_-\in(-1,-1/\sqrt3)$, barrier $s_0\in(-1/\sqrt3,0)$, excited global minimum $s_+>1$
("zero ad-hoc cubic terms"). Open grid cells have max degree $\Delta_{\max}=4$, wall edges $w_{\rm wall}=0$. If
$$s_0<\frac{s_++(\Delta_{\max}-1)s_-}{\Delta_{\max}}\quad\text{and}\quad\min_{s\in[s_-,s_0]}\big[c^2(s_++(\Delta_{\max}-1)s_--\Delta_{\max}s)-\lambda(s^2-1)s+h_{\rm bias}\big]>0,\qquad(5.2)$$
then (i) a seed $s_{\rm start}=s_+$ propagates at constant $O(1)$ amplitude across arbitrary $L_{\rm path}\to\infty$ in strict FP32
without junction pinning or underflow; (ii) latching strictly 3 bits per vertex inside $\xi_i$ (1 visited bit + 2-bit
winning incoming flux direction $d^*(i)=\arg\max_{j\in\mathcal N(i)}w_{ij}(s_j-s_i)$ at the single zero-crossing
$s_i:<0\to\ge0$), with no $\Omega(\log L)$-bit timestamp clock, induces a strictly acyclic parent tree reaching
$s_{\rm start}$ with $|\theta|=O(1)$ across 15×15 → 45×45.

### (b) Meaning
A bistable ("excitable") lattice replaces linear diffusion: the front is regenerated to $s_+$ at every cell, so the
signal never decays (cures Prop 5.5); the arrival order gives BFS-like parent pointers (path read-out) with 3 bits per
cell. §4 Thm 4.3(4) states this is the $K_m=1$, flat special case of the $K_m$-head tropical wavefront.

### (c) Proof walkthrough (B.3)
Critical points: $f(s):=\lambda(s^3-s)=h_{\rm bias}$; $f'=\lambda(3s^2-1)$, local max $f(-1/\sqrt3)=2\lambda/(3\sqrt3)$, so three
roots $s_-<-1/\sqrt3<s_0<0<1<s_+$, $V''(s_\pm)>0$, $V''(s_0)<0$, $V(s_+)<V(s_-)$.
(i) Unvisited cell $i$ (degree $\Delta\le\Delta_{\max}$) with one excited neighbour ($s_{j^*}=s_+$) and $\Delta-1$ unvisited
($s_k\ge s_-$): net force at $s_i=s\in[s_-,s_0]$ bounded below by
$$F_\Delta(s):=c^2(s_++(\Delta-1)s_--\Delta s)-\lambda(s^2-1)s+h_{\rm bias}.$$
Since $s_--s\le0$, $F_\Delta$ decreases in Δ, so $F_\Delta\ge F_{\Delta_{\max}}$; (5.2) gives $\min F_{\Delta_{\max}}=:\delta_F>0$; "once $s_i$
crosses $s_0$ the potential restoring force $-\lambda(s^2-1)s+h_{\rm bias}$ turns positive and drives $s_i$ monotonically into
the global minimum $s_+>1$"; no stationary root in $[s_-,s_0]$ ⇒ no pinning.
(ii) $t^*_i:=\min\{t:s_i(t)\ge0\}$ ($t^*_{\rm start}=0$). With strictly causal updates evaluating fluxes from $s(t^*_i-1)$:
(a) every neighbour $k$ with $t^*_k\ge t^*_i$ has $s_k(t^*_i-1)<0$; (b) every already-crossed neighbour $j^*$ has
$s_{j^*}(t^*_i-1)\ge0>s_k(t^*_i-1)$ "(and at least one such $j^*$ must exist to push $s_i$ across the barrier $s_0<0$ under
(5.2))". Hence $t^*_{d^*(i)}<t^*_i$; $t^*$ strictly decreases along pointers ⇒ acyclic spanning tree rooted at $s_{\rm start}$,
3 bits/cell.

### (d) [Assessment]
* Root structure and the spinodal threshold: **correct**. [Check] with $\lambda=4,h=1.42,c^2=3$: $2\lambda/(3\sqrt3)=1.5396$;
  $s_-=-0.70418$, $s_0=-0.44044$, $s_+=1.14462$; $\min_{[s_-,s_0]}F_4=2.381530$ attained at $s_0$ — **exactly the paper's
  margin +2.3815**. Note the first inequality of (5.2) is redundant: at $s_0$ the Higgs force vanishes, so
  $F_{\Delta_{\max}}(s_0)>0$ ⇔ $s_0<(s_++(\Delta_{\max}-1)s_-)/\Delta_{\max}$. The metastable well is shallow:
  $V(s_0)-V(s_-)=0.021$ ($h_{\rm bias}$ at 92 % of spinodal) — fine deterministically, fragile under noise.
* (i) **Proof gap.** The frozen-neighbour bound covers only $[s_-,s_0]$. Above $s_0$, still-unvisited neighbours pull
  down: with the paper's parameters $F_4(0)=-1.484<0$ and the frozen-neighbour equilibrium sits at $s\approx-0.182<0$
  [Check]. So the claim "drives $s_i$ monotonically into $s_+$" is false under the proof's own frozen-neighbour model at a
  degree-4 junction; propagation depends on collective dynamics (neighbours rising), which is the standard
  propagation-failure problem for discrete bistable (Nagumo) lattices (Keener 1987; Zinner 1992) and is not analysed.
  The second-order inertia of the actual dynamics (comparison principles fail for 2nd-order systems) is ignored.
* (ii) **Proof gap.** The acyclicity argument assumes (1) a node can cross 0 only if some neighbour is already ≥ 0, and
  (2) crossed nodes never re-cross below 0. Neither is proved; the parenthetical conflates the barrier $s_0$ with the
  zero level (condition (5.2) is sufficient for barrier crossing, not necessary). If a node crossed 0 while its
  argmax neighbour had not yet crossed, pointers could point forward in time and 2-cycles become possible.
* [Check — independent re-simulation, reader's own discretisation: $m=1$, semi-implicit Euler $dt=0.01$, paper's
  $\lambda,h,c^2,\gamma$, start clamped at $s_+$]: (1) star junction (centre + 4 arms of 20 cells, seed at one tip): all cells
  excited, zero back-crossings, acyclic parent tree; (2) three random 45×45 DFS (perfect) mazes and three braided variants
  (15 % extra passages, up to 29 degree-4 junctions): all cells excited, 0 back-crossings, acyclic trees with strictly
  earlier parent crossing times; parent-path length = BFS distance on perfect mazes, 1.3–2.8 % longer on braided mazes
  (cf. paper's "within 1.023×"). So the **claims appear true numerically; the proof is a sketch**. The non-shortest paths
  arise from degree-dependent junction delays, not only "Euclidean vs $L_1$" geometry.
* "Shortest path" (Table 5 B1) is not guaranteed by the theorem; only a valid cycle-free path.

### (e) Numerical evidence [Paper]
Strict FP32, $\lambda=4.0$, $h_{\rm bias}=1.42$, $c^2=3.0$, $\gamma=1.5$, margin $+2.3815$: exact 1,056/1,056 path recovery on
the 45×45 serpentine maze; 5/5 valid cycle-free paths on random 45×45 branching mazes (3/5 exactly 1.000× BFS, 2/5 within
1.023×). (Ledger Table 12 repeats these.) Mass $m$, time step and integrator are not reported.

---------------------------------------------------------------------------------------------------------------------

## 8. Theorem 5.7 — Boolean CSP Dichotomy and 3D Locality Honesty (p. 30; proof B.3 p. 69)

### (a) Restatement [Paper] (comp sector)
* (ii) **Exact 2-XOR (⊕L-complete) holonomy certificate.** Map each clause $x_i\oplus x_j=c_{ij}$ to
  $U^{\rm task}_{ij}=(-1)^{c_{ij}}I_2\in SO(2)\hookrightarrow SO(d_c)$. Then $E_s$ vanishes iff all clauses hold; the instance is UNSAT
  iff some closed cycle $C$ has holonomy $H_C=-I_2\ne I_2$ (on planar graphs at least one elementary plaquette
  $p\in\mathcal P$; on non-planar graphs possibly a non-contractible homological cycle).
* (iii) **Direct 3-body factor-cell 3-SAT and 3D locality dichotomy.** Since the 3-SAT penalty
  $\tfrac18(1-\ell_1)(1-\ell_2)(1-\ell_3)$ has a cubic term not representable by pairwise $\Delta_U$ without ancillas, embed
  clauses directly as
  $$E^{(3)}_{\rm cell}(\phi^{\rm comp})=\sum_{a\in\mathcal C}\frac{\kappa_a}8\prod_{r=1}^3\big(1-\sigma_{a,r}\langle\phi^{\rm comp}_{i_{a,r}},e_{a,r}\rangle\big)$$
  stabilised by Higgs confinement $\tfrac\lambda4(\|\phi^{\rm comp}_i\|^2-1)^2$: identically zero energy on all 7 satisfying
  assignments, exact +1 penalty on UNSAT, zero ancilla bloat, strict Lyapunov dissipation. 3D locality: spatially adjacent
  cellular 3-SAT has zero routing cost; unstructured random 3-SAT (Rent $p=1$) pays Thm 5.10's $T_{\rm route}=\Omega(N^{1/3})$
  per sweep or runs on the external CNF incidence graph. Since 3-SAT is NP-complete, relaxation meets metastable traps:
  $E^{(3)}_{\rm cell}=0\wedge\mathcal R_{\rm task}(\hat y)=0$ is a sound SAT certificate; $E^{(3)}_{\rm cell}>0$ at $T_{\max}$ never proves
  UNSAT ⇒ emit UNKNOWN/ABSTAIN.

### (c) Proof (B.3; labelled (i)/(ii) there)
2-XOR: with $\phi_i=(-1)^{x_i}e_1$, $\|\phi_i-U^{\rm task}_{ij}\phi_j\|^2=\|((-1)^{x_i}-(-1)^{x_j+c_{ij}})e_1\|^2\in\{0,4\}$, zero iff
$x_i\oplus x_j=c_{ij}$. $H_C=(-1)^{\sum_{e\in C}c_e}I_2$. SAT ⇒ summing clauses around $C$ cancels each $x_i$ mod 2 ⇒ $H_C=+I_2$.
Conversely all $H_C=+I_2$ ⇒ spanning forest, $x_r=0$ at roots, propagate $x_j=x_i\oplus c_{ij}$; each non-tree edge closes a
fundamental cycle with $H=+I_2$, so it is satisfied.
3-SAT: on binary spins $s_i=\langle\phi_i,e_1\rangle\in\{\pm1\}$ any pairwise functional $\sum w_{ij}\|\phi_i-U_{ij}\phi_j\|^2$ is a degree-2
polynomial (zero degree-3 Walsh coefficient), whereas $\mathbf 1[\ell_1=\ell_2=\ell_3=-1]=\tfrac18(1-\ell_1)(1-\ell_2)(1-\ell_3)$ has
degree-3 coefficient $-\tfrac18\sigma_1\sigma_2\sigma_3\neq0$ ⇒ no ancilla-free pairwise representation. $E^{(3)}_{\rm cell}$ is 0 if some
factor vanishes and $\kappa_a$ if all three literals are false; smooth and bounded below on compact sublevel sets ⇒ $dL/dt\le0$
preserved. Locality: triples either lie within native 2/3-cells of $\mathcal K$ or induce a Rent-$p=1$ hypergraph.

### (d) [Assessment]
* 2-XOR equivalence: **correct** (Harary's balance theorem for signed graphs; standard spanning-tree argument). Planar
  case: parity is a $\mathbb Z_2$-homomorphism on the cycle space, which is generated by face boundaries, so some *face of the
  instance graph* is odd — but those faces coincide with elementary lattice plaquettes only if the instance graph is the
  full lattice; otherwise a face is a union of plaquettes containing edges absent from the instance. "$E_s$ vanishes iff
  SAT" holds on the binary embedding; over continuous $\phi$, $E_s=0$ also at $\phi\equiv0$ (Higgs needed).
* **Complexity label is wrong.** 2-variable XOR-SAT is satisfiable iff the signed constraint graph is balanced, i.e. iff
  no $(i,0)$–$(i,1)$ path exists in the double cover — an undirected reachability question, hence in **L** (Reingold).
  ⊕L-completeness holds for *general* linear systems over GF(2) (Buntrock–Damm–Hertrampf–Meinel 1992); calling 2-XOR
  ⊕L-complete would imply ⊕L = L, which is open.
* Walsh/degree argument: **correct and standard** (uniqueness of the Fourier–Walsh expansion; Rosenberg 1975
  quadratisation needs ancillas).
* **Energy-sign issue.** With *soft* Higgs, $\|\phi\|>1$ makes a factor $1-\sigma\langle\phi,e\rangle$ negative, so
  $E^{(3)}_{\rm cell}$ is not bounded below by 0 and satisfying assignments are not exact critical points: for a clause with one
  true and two false literals, stretching the true variable radially by ε gives $\kappa\cdot(-\epsilon/2)+\lambda\epsilon^2$, minimum
  $\approx-\kappa^2/(16\lambda)$ at $\epsilon=\kappa/(4\lambda)$ [Check: −0.0148 numerically for κ=1, λ=4]. Hence "identically zero
  on all 7 satisfying assignments / exact +1 on UNSAT" holds on the binary manifold only, and the certificate condition
  "$E^{(3)}_{\rm cell}=0$" is unlikely to be met exactly by the continuous dynamics. Soundness is preserved because
  $\mathcal R_{\rm task}(\hat y)=0$ checks the rounded assignment directly (which alone is a sound certificate).
* $\mathcal R_{\rm task}$ is only introduced informally (p. 11 "observation/clause fit"); here it is used as the clause-violation
  count of the rounding $\hat y$.
* The NP-hardness / abstention stance is honest and consistent with known complexity.

### (e) Numerical evidence [Paper]
Critical random 3-SAT, $n=20$, $m=85$, $\alpha=4.25$, 10 instances × 10 restarts: naive Rosenberg pairwise QUBO solves 0/10
(avg 4.80 violated clauses); pairwise $S^2$ witness-star gadget 1/10 (avg 1.90; "ruined by unequal SAT energies
[−1.84, −1.20]"); direct $E^{(3)}_{\rm cell}$ + Higgs amplitude lock 9/10 (avg 0.10). Cited as confirming the oscillator-Ising-
machine literature warning. [Assessment] Not stated whether instances were pre-filtered for satisfiability (at
$n=20,\alpha=4.25$ a sizeable fraction is UNSAT; the unsolved instance with 1 violated clause could be UNSAT); $n=20$
is trivially brute-forceable ($2^{20}$); the test compares penalty formulations under one relaxation dynamics only.

---------------------------------------------------------------------------------------------------------------------

## 9. Proposition 5.8 — Fixed-Capacity Information-Theoretic Ceiling (p. 30; proof B.3 p. 69)

(a) [Paper] Consistent with Jelassi et al. (2024): a fixed-capacity machine with $S_{\rm bits}$ bits cannot losslessly copy
arbitrary length-$N$ strings over Σ unless $S_{\rm bits}\ge N\log_2|\Sigma|$, nor perform zero-error associative recall of $K$
uniform random key–value pairs unless $S_{\rm bits}\ge K\log_2|\mathcal V_{\rm val}|$. Exact arbitrary-length verbatim recall
therefore needs an external episodic boundary (§5.3).
(c) Proof: pigeonhole/Shannon counting — at most $2^{S_{\rm bits}}$ end-of-input configurations; distinct inputs
$x\ne x'\in\Sigma^N$ (resp. distinct value tables) need distinct outputs ⇒ $2^{S_{\rm bits}}\ge|\Sigma|^N$ (resp. $\ge|\mathcal V_{\rm val}|^K$).
(d) [Assessment] **Complete and standard** (deterministic counting argument; for randomized/approximate recall one would
use Fano). Motivates the hippocampal port of §5.3.
(e) None.

---------------------------------------------------------------------------------------------------------------------

## 10. §5.2 intro and Theorem 5.9 — Constant-$d$ Pyramid Bisection Choke and MH-FatRG $O(N)$ Resolution (p. 30–31; proof B.4 p. 70)

[Paper, intro] The most serious objection to any 3D local architecture vs attention is arbitrary all-to-all routing; it is
"resolved via exact VLSI bisection bounds (Thompson 1980; Leiserson 1985) rather than appealing vaguely to logarithmic
diameter."

### (a) Restatement
$b_{\rm rg}=2$ RG pyramid over an $L\times L$ surface, $N=L^2$, $Z=\log_2L+1$.
* (ii) **Constant-$d$ bisection choke.** If $d_z\equiv d_0$, hop diameter is $2\log_2L$, yet the scalar channels crossing any
  vertical bisection plane over all levels total
  $$\mathrm{Cut}_{\rm const\text{-}RG}=\sum_{z=0}^{\log_2L-1}\frac L{2^z}d_0=(2L-2)d_0<2\sqrt N d_0,\qquad(5.3)$$
  with an $\Omega(N/d_0)$ apex serialization choke. Moving $\Theta(Nh)$ arbitrary bits across the cut needs
  $T_{\rm route}=\Omega\big(\sqrt N\,h/(d_0b)\big)$ steps regardless of $O(\log L)$ diameter.
* (iii) **MH-FatRG exact $O(N)$ scaling.** Fix per-head dimension $d_h$, head count $K_z=K_02^z$ ($d_z=K_zd_h=d_02^z$), under
  the Hybrid Scaling-Edge + Collective Haar-Wavelet cell $E^{\perp(P)}_{\rm RG}$. Every scale carries cut capacity $Ld_0$;
  total bisection $\mathrm{Cut}_{\rm MH\text{-}FatRG}=Ld_0\log_2L=\sqrt N d_0\log_2\sqrt N$, zero apex choke; φ-state $<2Nd_0$;
  block-diagonal U-memory/FLOPs $M^{\rm MH\text{-}FatRG}_U<8NK_0d_h^2=4M^{\rm Flat\text{-}2D}_U=O(Nd_0d_h)$, strictly $O(N)$ (vs
  $\Theta(Nd_0^2\log L)$ for dense unfactored $SO(d_z)$).

### (c) Proof (B.4)
$L=2^p$; level $z\in\{0..p-1\}$ has side $L_z=2^{p-z}$; an axis-aligned bisection plane crosses exactly $L_z$ intra-layer
edges and no cross-scale edges (dyadic alignment).
(ii) $\mathrm{Cut}=d_0\sum_{z=0}^{p-1}2^{p-z}=d_0(2^{p+1}-2)=(2L-2)d_0<2\sqrt Nd_0$. Moving $\Theta(Nh)$ bits at $b$ bits per channel
per step needs $\ge Nh/(b\,\mathrm{Cut})=\Omega(\sqrt N h/(d_0b))$ (Thompson 1980). Single apex node ($d_0$ channels) serialises
$\Theta(N)$ messages in $\Omega(N/d_0)$.
(iii) Cut per level $L_zd_z=(L/2^z)(d_02^z)=Ld_0$, total $pLd_0=\sqrt Nd_0\log_2\sqrt N$.
φ-state: $\sum_{z=0}^pL_z^2d_z=Nd_0\sum_z2^z/4^z=Nd_0(2-2^{-p})<2Nd_0$.
U-storage: level $z$ has $\le2L_z^2$ intra-layer edges (each $K_z$ blocks of $d_h^2$) and $L_z^2$ child links (each $2K_z$
blocks $U^{(0)}_{P,c},U^{(1)}_{P,c}$):
$$M_U^{\rm MH\text{-}FatRG}\le\sum_{z=0}^{p-1}\big(2L_z^2K_zd_h^2+L_z^2(2K_z)d_h^2\big)=4NK_0d_h^2\sum_{z=0}^{p-1}2^{-z}<8NK_0d_h^2=4M_U^{\rm Flat\text{-}2D}=O(Nd_0d_h).$$

### (d) [Assessment]
* All counting identities **correct** [Check: $L=256,d_h=8,K_0=1$: Cut$_{\rm MH}=16{,}384$, Cut$_{\rm const}=4{,}080$,
  φ ratio $2-2^{-8}=1.99609$, U ratio $2(2-2^{-7})=3.984$, dense ratio $2p=16.00$; implied $M^{\rm Flat\text{-}2D}_U=2NK_0d_h^2$].
* The time lower bound is the standard cut/bisection argument (Thompson 1980): correct. "Any vertical bisection plane …
  zero cross-scale edges" holds for dyadic-aligned planes (e.g. the central one); since one cut suffices for a lower
  bound, the conclusion stands.
* "Apex serialization choke $\Omega(N/d_0)$" applies only to tree-style routing through the apex, not to routing in general.
* Substantive perspective: MH-FatRG improves total bisection only by a factor $\tfrac12\log_2L$ over constant-$d$ (4× at
  $L=256$); the $\sqrt N$ bottleneck intrinsic to a 2D base remains (Thm 5.10 makes this explicit: $T=\Omega(\sqrt N/\log N)$ on
  expanders). "Zero apex choke" is correct in the sense that every level has the same cut capacity; the price is an apex
  node with fibre width $d_p=\sqrt Nd_0$ (graph degree stays ≤ 9, but node width is unbounded).
* Cross-section inconsistency: §7.3 Gate A quotes "MH-FatRG and Volume-Matched RG cut asymptotic scaling to
  $O(N\log N\cdot dd_h^2)$", whereas (iii) claims $O(Nd_0d_h)$ — possibly different quantities (e.g. including $O(\log N)$
  settling steps), but not reconciled.

### (e) Numerical evidence [Paper]
"Controlled scaling verification up to $N=65{,}536$ ($L=256$, $d_h=8$, $K_0=1$) confirms Cut$_{\rm MH\text{-}FatRG}=16{,}384$
(vs 4,080 constant-$d$ RG), φ-state ratio 1.996× < 2×, block-diagonal U-memory ratio 3.984× < 4× (vs 16.00× dense)."
[Assessment] These are evaluations of the closed-form counts (verify arithmetic/bookkeeping, not any dynamical or routing
property).

---------------------------------------------------------------------------------------------------------------------

## 11. Theorem 5.10 and Table 7 — Space–Time–Work Separation Across Graph Classes (p. 31; proof B.4 p. 70)

### (a) Restatement [Paper]
Every node routes a full $d_0$-dimensional message ($h=\Theta(d_0)$) across a balanced cut with vector demand $B_{\rm vec}(N)$;
per-step matvec work is $\Theta(Nd_0d_h)$ for multi-head 4D-CTF and $\Theta(N^2d_0)$ for one dense Transformer attention
layer. Then the exact asymptotic latency and total work across Rent-exponent graph classes follow Table 7. In particular,
even on worst-case Rent-$p=1$ random expanders, a uniform 3D cubic 4D-CTF ($N=M^3$, Cut$^{\rm vec}=N^{2/3}$) achieves total
work $\Theta(N^{4/3}d_0d_h)$, strictly beating attention's $\Theta(N^2d_0)$ for all $N\gg d_h^{3/2}$, while attention wins logical
depth ($O(1)$ vs $\Omega(N^{1/3})$). Moreover, hierarchical KL-gated content-addressable routing via coarse pyramid
summaries $\Phi^z_B$ supports at most $K_{\rm idx}(z)=O(d_z/\log N)$ simultaneous active keys per subtree (Johnson–
Lindenstrauss concentration), "a second independent necessity proof for $d_z=d_02^z$ growth in MH-FatRG."

### Table 7 (reproduced in full): *Apples-to-apples space–time–work comparison ($h=\Theta(d_0)$ vector routing per node) across graph classes.*

| Graph Class (Rent Exp. $p$) | Demand $B_{\rm vec}(N)$ | Transformer | MH-FatRG ($T$ / Work) | 3D Cube ($T$ / Work) & Winner |
|---|---|---|---|---|
| Planar / Treewidth-$k$ ($p\le\tfrac12$) | $O(k)$ or $O(\sqrt N)$ | $\Theta(N^2d_0)$ | $O(k\log N)$ / $O(Nd_0d_hk\log N)$ | $O(k\log N)$ / $O(Nd_0d_hk\log N)$; **4D-CTF wins by $\Omega\big(\frac{N}{kd_h\log N}\big)$** |
| Modular / Cortical ($p\approx\tfrac34$) | $\Theta(N^{3/4})$ | $\Theta(N^2d_0)$ | $\Omega\big(\frac{N^{1/4}}{\log N}\big)$ / $\Theta\big(\frac{N^{5/4}d_0d_h}{\log N}\big)$ | $\Omega(N^{1/12})$ / $\Theta(N^{13/12}d_0d_h)$; **4D-CTF wins by $\Omega\big(\frac{N^{11/12}}{d_h}\big)$** |
| Random Expander ($p=1$) | $\Theta(N)$ | $\Theta(N^2d_0)$ | $\Omega\big(\frac{\sqrt N}{\log N}\big)$ / $\Theta\big(\frac{N^{3/2}d_0d_h}{\log N}\big)$ | $\Omega(N^{1/3})$ / $\Theta(N^{4/3}d_0d_h)$; **4D-CTF work ($N\gg d_h^{3/2}$), Attn depth** |

### (c) Proof (B.4)
Divide scalar cut by $d_0$: Cut$^{\rm vec}_{\rm MH\text{-}FatRG}=\Theta(\sqrt N\log N)$, Cut$^{\rm vec}_{\rm 3D}=\Theta(N^{2/3})$ vectors/step.
Multi-commodity-flow lower bound $T_{\rm route}=\Omega(B_{\rm vec}(N)/{\rm Cut}^{\rm vec})$ (the PDF renders this as
$\Omega(B_{\rm vec}\frac N{{\rm Cut}^{\rm vec}})$ — a Typst precedence glitch; read literally it would give $N^{4/3}$, contradicting Table 7)
plus diameter dilation $O(\log N)$ (MH-FatRG) or $O(N^{1/3})$ (3D cube); multiply by per-step work $\Theta(Nd_0d_h)$:
* treewidth-$k$/planar: $B=O(k)$ (or $O(\sqrt N)$) ⇒ $T=O(k\log N)$, work $O(Nd_0d_hk\log N)$;
* cortical $p=3/4$: $B=\Theta(N^{3/4})$ ⇒ $T_{\rm MH}=\Omega(N^{1/4}/\log N)$, $T_{\rm 3D}=\Omega(N^{1/12})$, works
  $\Theta(N^{5/4}d_0d_h/\log N)$, $\Theta(N^{13/12}d_0d_h)$;
* expander $p=1$: $B=\Theta(N)$ ⇒ $T_{\rm 3D}=\Omega(N^{1/3})$ (achievable by Valiant randomized routing on a 3D mesh), work
  $\Theta(N^{4/3}d_0d_h)$ < $\Theta(N^2d_0)$ iff $N\gg d_h^{3/2}$.
JL part: $\Phi^z_B=M_{\rm act}^{-1/2}\sum_{m=1}^{M_{\rm act}}k_m$ (independent isotropic unit keys in $\mathbb R^{d_z}$); for $q=k_1$,
$\langle q,\Phi^z_B\rangle=M_{\rm act}^{-1/2}+\xi_{\rm int}$, $\xi_{\rm int}=M_{\rm act}^{-1/2}\sum_{m\ge2}\langle k_1,k_m\rangle$ sub-Gaussian with variance
$\frac{M_{\rm act}-1}{M_{\rm act}d_z}\approx\frac1{d_z}$; a distractor summary $\Phi^z_{B'}$ has mean 0, variance $1/d_z$; misclassification
$\le\exp(-c_0d_z/M_{\rm act})$; union bound over $O(N_{\rm ent})$ queries ⇒ error ≤ δ iff $M_{\rm act}\le c_{\rm JL}\,d_z/\log(N_{\rm ent}/\delta)$.

### (d) [Assessment]
* Arithmetic of every entry: **correct** given $T=B_{\rm vec}/{\rm Cut}^{\rm vec}$ [checked by hand: e.g. $N^{3/4}/N^{2/3}=N^{1/12}$,
  $N\cdot N^{1/12}=N^{13/12}$, $N^2/N^{13/12}=N^{11/12}$; $N^{4/3}d_h\ll N^2\Leftrightarrow N\gg d_h^{3/2}$].
* **Lower bounds used as if they were tight.** The $T$ entries are cut lower bounds (Ω), yet the Work entries are written
  Θ and the "wins by Ω(·)" factors divide attention's cost by a *lower* bound on 4D-CTF's cost — the inequality points the
  wrong way. Only the $p=1$/3D-mesh row has an achievability argument (Valiant routing, $O(N^{1/3})$). For $p\approx3/4$ on
  the 3D cube, the only available upper bound is the same $O(N^{1/3})$ routing, so the guaranteed advantage is
  $\Omega(N^{2/3}/d_h)$, not $\Omega(N^{11/12}/d_h)$. MH-FatRG columns have no upper bound at all. "Dimensionally exact" /
  "exact asymptotic latency" is therefore not established.
* **Planar/treewidth row contradicts the proof's own dilation term.** On a 3D cube the proof adds $O(N^{1/3})$ diameter
  dilation, yet the table lists $T=O(k\log N)$. Counterexample class: a complete binary tree (treewidth 1) embedded
  one-to-one in a 3D mesh needs dilation $\Omega(N^{1/3}/\log N)$ (all $N$ nodes lie within $\log_2N$ tree-hops of the root,
  hence within mesh radius $D\log_2N$; volume forces $D\gtrsim N^{1/3}/\log N$). Low Rent exponent does not imply a
  low-dilation mesh embedding.
* **"Apples-to-apples" is questionable.** (1) The demand model is sparse (≤ $N$ messages per round — one round of
  message passing on a graph of the given class), while attention's $\Theta(N^2d_0)$ is the cost of dense, content-dependent
  all-pairs mixing; a sparse/GNN baseline would cost $O(|E|d_0)$. (2) 4D-CTF is charged for wires/bisection, the
  Transformer only for arithmetic; Thompson-type bounds apply equally to any physical implementation of attention. The
  depth concession (attention $O(1)$) is honest.
* **Object not defined in §3:** the "uniform 3D cubic 4D-CTF ($N=M^3$)" is a different lattice from Definition 5.1's
  2D-base RG pyramid ($N=L^2$).
* JL capacity argument: standard and **correct** (random superposition coding / sub-Gaussian concentration). The
  "necessity proof for $d_z=d_02^z$" does not follow: the bound gives $d_z\gtrsim M_{\rm act}(z)\log(N/\delta)$; the $2^z$ law
  needs $M_{\rm act}(z)\propto2^z$ (perimeter-like), which is not argued; if all $4^z$ base nodes of a subtree may be active,
  $d_z\propto4^z$ is required.

### (e) Numerical evidence — none specific (Table 7 is analytic).

---------------------------------------------------------------------------------------------------------------------

## 12. Theorem 5.11 — FDM Time–Bandwidth No-Free-Lunch and Cubic Higgs IMD3 Capacity Law (p. 31–32; proof B.4 p. 70–71)

### (a) Restatement [Paper]
A lattice edge with finite passband $W=\omega_{\max}-\omega_{\min}\le\sqrt{4c^2w_{\max}\Delta_{\max}/m}$ carries $M$ frequency-
multiplexed random-phase carriers with random unit polarizations in $\mathbb R^d$ and fixed total power $P_{\rm tot}=\tfrac12MA_0^2$
through a vertex with quartic-Higgs nonlinearity $F_{\rm NL}(\phi)=-\lambda\|\phi\|_2^2\phi$. Then
* (ii) **Gabor no-free-lunch:** resolving $M$ slots needs observation window $T_o\ge2\pi M/W$; FDM cannot surpass TDM's
  Shannon–Hartley wire throughput $Wd\cdot\tfrac12\log_2(1+{\rm SNR})$ across any cut.
* (iii) **Cubic Higgs intermodulation ceiling:** uniform spacing generates $\Theta(M^2)$ in-band third-order spurs
  ($\omega_p+\omega_q-\omega_r=\omega_k$) per centre channel with polarization inner-product variance $1/d$, giving
  $$\mathrm{SINDR}_{\rm uni}=\Theta\Big(\frac{d\,\omega_0^4}{\lambda^2P_{\rm tot}^2}\Big),\qquad C_{\rm FDM}=\frac M2\log_2\Big(1+\frac{P_{\rm tot}/M}{\sigma_n^2+c_{\rm NL}\frac{\lambda^2P_{\rm tot}^3}{Md\,\omega_0^4}}\Big).\qquad(5.4)$$
* (iv) **Sidon/Golomb spacing trade-off:** non-uniform Sidon carrier bins remove all exact 3-tone collisions at the
  Erdős–Turán bandwidth cost $W_{\rm Sidon}=\Theta(M^2\Delta\omega)$, capping collision-free channels at $M_{\max}=O(\sqrt{WT_o})$.

### (c) Proof (B.4; parts labelled (i)–(iii))
(i) $\Delta\omega\le W/M$; Fourier–Gabor uncertainty ⇒ $T_o\ge2\pi/\Delta\omega\ge2\pi M/W$; $M$ channels deliver ≤
$M\cdot\tfrac d2\log_2(1+{\rm SNR})$ bits per $T_o$ ⇒ rate ≤ $\tfrac{Wd}{4\pi}\log_2(1+{\rm SNR})$, "identical up to constants to TDM."
(ii) $\phi(t)=\sum_{k=1}^MA_0\cos(\omega_kt+\theta_k)\hat p_k$, i.i.d. uniform phases, i.i.d. uniform $\hat p_k\in S^{d-1}$, $A_0^2=2P_{\rm tot}/M$;
$$F_{\rm NL}(\phi)=-\lambda A_0^3\sum_{p,q,r=1}^M\cos\psi_p\cos\psi_q\cos\psi_r\,\langle\hat p_p,\hat p_q\rangle\hat p_r,\quad\psi_k=\omega_kt+\theta_k.$$
$\cos\cos\cos=\tfrac14[\cos(\psi_p+\psi_q-\psi_r)+\dots]$; index sets matching $k$ give deterministic self/cross-phase shifts;
distinct triples with $\omega_p+\omega_q-\omega_r=\omega_k$ give zero-mean random-phase spurs. For $\omega_k=\omega_{\min}+k\Delta\omega$ the number
of "ordered" collisions on any interior bin $k\in[M/4,3M/4]$ is $N_{\rm IMD3}(k)=\Theta(M^2)$ ("≈ $\tfrac38M^2$ for $p\ne q$ at the
centre"); with $\mathbb E\langle\hat p_p,\hat p_q\rangle^2=1/d$:
$$\sigma^2_{\rm IMD3}=\Theta\big(\lambda^2A_0^6N_{\rm IMD3}\tfrac1d\big)=\Theta\big(\lambda^2M^2A_0^6/d\big)=\Theta\big(\lambda^2P_{\rm tot}^3/(Md)\big);$$
linear restoring force² per channel $\Theta(\omega_0^4A_0^2)=\Theta(\omega_0^4P_{\rm tot}/M)$; ratio cancels $M$ ⇒ SINDR; treating
spurs as additive noise in Shannon–Hartley gives (5.4).
(iii) Distinct pairwise sums (Sidon/$B_2$) forbid non-trivial $\omega_p+\omega_q=\omega_r+\omega_k$; Erdős–Turán: $M$ integers with distinct
pairwise sums span ≥ $M^2-O(M^{3/2})$ bins ⇒ $W_{\rm Sidon}=\Theta(M^2\Delta\omega)$, $M_{\max}=O(\sqrt{W/\Delta\omega})=O(\sqrt{WT_o})$.

### (d) [Assessment]
* (ii) Gabor/Nyquist/Shannon: **standard and correct**; the statement's TDM figure and the proof's $Wd/(4\pi)$ differ by
  the rad/s-vs-Hz factor $2\pi$ (harmless, "up to constants").
* Passband hypothesis: valid but loose — from Prop. 3.2, $m\omega^2\in[\alpha,\alpha+2c^2\Delta_{\max}w_{\max}]$, so
  $W\le\sqrt{2c^2\Delta_{\max}w_{\max}/m}$; the paper's $\sqrt{4\cdots}$ is a factor $\sqrt2$ looser. Not derived in the proof.
* (iii) Scaling derivation: **correct at the Θ level** (standard memoryless-cubic intermodulation analysis; $M$-cancellation
  re-derived). Small inaccuracies: [Check] at the centre bin the number of *ordered* $p\ne q$ triples is ≈ $0.74M^2\to\tfrac34M^2$;
  $\tfrac38M^2$ is the *unordered* ($p<q$) count (Babcock's classic triple-beat count) — wording mismatch, constants only.
  "Exact SINDR" with Θ is contradictory wording. The SINDR uses the total spur norm; if a receiver projects onto the
  carrier polarization an extra $1/d$ appears.
* (iv) Sidon/Erdős–Turán: **correct and standard**.
* Context: the sig waveguide is locked linear ($\lambda_{\rm sig}=0$ in Thm 5.2), so IMD3 concerns non-linear sectors; the
  paper concludes FDM is valid only in the weakly nonlinear regime $\lambda_{\rm sig}P_{\rm tot}\ll\omega_0^2$ (consistent with SINDR ≫ 1 up
  to $\sqrt d$).

### (e) Numerical evidence [Paper]
Controlled FFT ($\omega_0=2.0$, $P_{\rm tot}=1.0$): $\mathrm{SINDR}\cdot\lambda^2\in[85.6,94.8]$ across $\lambda\in[0.1,2.0]$ (20× sweep);
"linear polarization gain $+10\log_{10}d$" (15.4 dB at $d=1$ → 23.6 dB at $d=6$ → 30.0 dB at $d=16$); Sidon/Golomb
collision elimination 298.2 dB vs 25.1 dB at 11.1× wider span for $M=12$.
[Check/Assessment] Predicted gains $+7.78$ dB ($d=6$) and $+12.04$ dB ($d=16$); observed $+8.2$ and $+14.6$ dB — the $d=16$
point exceeds the $1/d$ law by 2.6 dB, so "linear $+10\log_{10}d$" is only approximate. $d$ is unspecified for the λ sweep
and λ for the $d$ sweep. The 11.1× span matches the greedy Mian–Chowla Sidon sequence (1,2,4,8,13,21,31,45,66,81,97,123:
span 122 = 11.09×11), not an optimal Golomb ruler (length 85 for 12 marks, 7.7×). 298 dB is a numerical floor (no exact
collisions), as expected.

---------------------------------------------------------------------------------------------------------------------

## 13. Key equations (LaTeX, with symbols)

1. Bit capacity (5.1): $S_{\rm bits}=\Theta\big(b(\sum_zV_zd_z+\sum_z|\mathcal E_z|d_zd_h)+|\mathcal E|\big)$.
2. Faithful embedding: $\rho(\sigma)=\mathrm{diag}(P_\sigma,\det P_\sigma)\in B^+_{k+1}\subset SO(k+1)$.
3. sig waveguide (B.1) (above); gauge-fixed solution $\phi^{\rm sig}_i(t)=a_i(t)\,T^{\rm sig}_{i\leftarrow{\rm in}}\hat u_0$, $T_{i\leftarrow{\rm in}}=\prod_{e\in\pi({\rm in}\to i)}U_e$.
4. Rodrigues (B.2): $\exp(\theta K)=I+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)$; $R(\hat a,\hat b,\pi)=I-2\hat a\hat a^T-2\hat b\hat b^T=\rho((pq))$ for $\hat a=(e_p-e_q)/\sqrt2,\hat b=e_{k+1}$.
5. Tail/ISI: $\eta_{\rm tail}=\sup_{t\ge\Delta t_{\rm sub}}|a_i(t)/a_{\rm peak}|$, $\delta_{\rm ISI}\le\arcsin(\eta/(1-\eta))$, $\delta_{\rm write}=\delta_{\rm gate}+\delta_{\rm ISI}<\pi/4$.
6. Crystal Hessian: $E_{\rm disc}(Pe^{\epsilon\Omega})=\tfrac{\mu_{\rm disc}}2\epsilon^2\|\Omega\|_F^2+O(\epsilon^4)$; Givens: $E=\tfrac{\mu_{\rm disc}}4\sin^22\theta$; $\tan2\theta(t)=e^{-\eta_U\mu_{\rm disc}t}\tan2\theta_0$.
7. Error recursion: $\theta_{n+1}\le\rho_{\rm reg}(\theta_n+\delta_{\rm write})+C_k2^{-b}$.
8. Covering graph: $((u,g),(v,g\sigma_{uv}))\in\tilde E\iff(u,v)\in E$; pigeonhole $T_{\rm passes}\ge\lceil K_{\rm hom}/K_m\rceil$.
9. Screened Poisson: $-\phi_{n-1}+(2+\alpha)\phi_n-\phi_{n+1}=0$, $r_\pm=\tfrac12(2+\alpha\pm\sqrt{\alpha^2+4\alpha})$.
10. Higgs bistability: $V_{\rm eff}(s)=\tfrac\lambda4(s^2-1)^2-h_{\rm bias}s$; spinodal $h_c=2\lambda/(3\sqrt3)$; front force
    $F_\Delta(s)=c^2(s_++(\Delta-1)s_--\Delta s)-\lambda(s^2-1)s+h_{\rm bias}$; unpinning condition (5.2).
11. Flux latch: $t^*_i=\min\{t:s_i(t)\ge0\}$, $d^*(i)=\arg\max_{j\in\mathcal N(i)}w_{ij}(s_j(t^*_i-1)-s_i(t^*_i-1))$.
12. 2-XOR holonomy: $U^{\rm task}_{ij}=(-1)^{c_{ij}}I_2$, $H_C=(-1)^{\sum_{e\in C}c_e}I_2$.
13. Clause cell: $E^{(3)}_{\rm cell}=\sum_a\tfrac{\kappa_a}8\prod_{r=1}^3(1-\sigma_{a,r}\langle\phi_{i_{a,r}},e_{a,r}\rangle)$; $\mathbf 1[\ell_1=\ell_2=\ell_3=-1]=\tfrac18(1-\ell_1)(1-\ell_2)(1-\ell_3)$.
14. Counting ceiling: $2^{S_{\rm bits}}\ge|\Sigma|^N$, $2^{S_{\rm bits}}\ge|\mathcal V_{\rm val}|^K$.
15. Bisection (5.3): ${\rm Cut}_{\rm const\text{-}RG}=(2L-2)d_0$; $T_{\rm route}\ge Nh/(b\,{\rm Cut})=\Omega(\sqrt Nh/(d_0b))$.
16. MH-FatRG: $K_z=K_02^z$, $d_z=d_02^z$, ${\rm Cut}=Ld_0\log_2L$, $\sum_zL_z^2d_z<2Nd_0$, $M_U<8NK_0d_h^2$.
17. Routing: $T_{\rm route}=\Omega(B_{\rm vec}(N)/{\rm Cut}^{\rm vec})$ + dilation; Work $=T\cdot\Theta(Nd_0d_h)$.
18. JL capacity: $\langle q,\Phi^z_B\rangle=M_{\rm act}^{-1/2}+\xi$, ${\rm Var}\,\xi\approx1/d_z$; $M_{\rm act}\le c_{\rm JL}d_z/\log(N_{\rm ent}/\delta)$.
19. Gabor: $T_o\ge2\pi M/W$; rate ≤ $\frac{Wd}{4\pi}\log_2(1+{\rm SNR})$.
20. IMD3 (5.4): $\sigma^2_{\rm IMD3}=\Theta(\lambda^2P^3_{\rm tot}/(Md))$, SINDR $=\Theta(d\omega_0^4/(\lambda^2P^2_{\rm tot}))$, $C_{\rm FDM}$ as above; Sidon $W=\Theta(M^2\Delta\omega)$.

## 14. Notation glossary (this range)

| Symbol | Meaning |
|---|---|
| $\mathcal M_{\rm 4D\text{-}CTF}(\mathcal K,\boldsymbol d,b,T)$ | finite-precision machine of Def. 5.1 |
| $S_{\rm bits}$ | total internal bit capacity (5.1) |
| $b$, $\varepsilon_{\rm mach}=2^{-b}$ | bits per scalar coordinate; machine roundoff |
| $V_\Omega$, $V_z$, $\mathcal E_z$ | vertex count; vertices/edges at level $z$ |
| $d_z,d_h,K_z,K_0,d_0$ | fibre width at level $z$, head dim, heads at level $z$, base heads, base width $d_0=K_0d_h$ |
| $\xi_e$ | $O(1)$-bit local latch register (Schmitt latch / flux latch) |
| $\Omega_{\rm in},\Omega_{\rm read}$ | surface input / readout ports |
| $\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs},\mathcal R_{\rm task}$ | stationarity, curvature-frustration, observation, task/clause residuals |
| $S_k$, $B^+_{k+1}$, $\rho$, $P_\sigma$ | symmetric group, det+1 signed permutation matrices, embedding, permutation matrix |
| $\hat u_0$, $\psi(t)$, $J_{\rm in}$, $\Delta t_{\rm sub}$ | input direction, pulse waveform, injected drive, inter-pulse spacing |
| $a_i(t)$, $a_{\rm peak}$, $t_{\rm peak}$ | scalar waveform at node $i$, its peak value and time |
| $T^{\rm sig}_{i\leftarrow{\rm in}}$ | path-ordered sig transport from input to $i$ |
| $\eta_{\rm tail}$; $\theta_{\rm lo},\theta_{\rm hi}$ | post-peak tail ratio; Schmitt re-arm / trigger thresholds |
| $\delta_{\rm gate},\delta_{\rm ISI},\delta_{\rm write}$ | gate (axis/angle) error, inter-symbol interference angle, total write error |
| $\theta_{\rm basin}=\pi/4$; $\rho_{\rm reg}$; $C_k$ | crystal basin radius (coordinate planes); per-interval contraction; roundoff constant |
| $\epsilon_{\rm mem}<\tfrac12$ | non-destructive readout probe bound (saddle-node lock, Thm 3.14) |
| $e_{\rm mem}$ | cut-plane memory edge |
| $G$-STCON$(\mathcal G,s,t,g_{\rm req})$ | group-labelled reachability problem |
| $\tilde{\mathcal G}=(V\times G,\tilde E)$ | covering (product) graph |
| $K_{\rm hom}$; $K_m$; $T_{\rm passes}$ | number of distinct holonomy elements at a junction; mem heads; passes |
| $L_{\rm path}$ | hop length of the path/corridor |
| $\alpha$, $r_\pm(\alpha)$ | screening mass; characteristic roots |
| $s_i$, $s_-,s_0,s_+$, $h_{\rm bias}$, $\lambda$, $c^2$, $\gamma$ | active-axis amplitude; metastable/barrier/excited roots; bias; Higgs coupling; stiffness; damping |
| $\Delta_{\max}$, $w_{\rm wall}$ | max open-cell degree (4); wall weight (0) |
| $F_\Delta(s)$, $\delta_F$ | frozen-neighbour net force; its minimum margin |
| $t^*_i$, $d^*(i)$ | zero-crossing step; latched parent direction |
| $U^{\rm task}_{ij}$, $c_{ij}$, $H_C$ | 2-XOR transport, clause parity, cycle holonomy |
| $\ell_{a,r}=\sigma_{a,r}s_{i_{a,r}}$, $\kappa_a$, $e_{a,r}$ | literal value, clause weight, readout axis |
| $\Sigma$, $\mathcal V_{\rm val}$, $K$ | alphabet, value set, number of key–value pairs |
| ${\rm Cut}_{\rm const\text{-}RG}$, ${\rm Cut}_{\rm MH\text{-}FatRG}$, ${\rm Cut}^{\rm vec}$ | scalar bisection capacities; vector capacity (÷$d_0$) |
| $h$ | bits (or dims) per node message |
| $M_U^{\rm MH\text{-}FatRG}$, $M_U^{\rm Flat\text{-}2D}$ | connection storage ($M_U^{\rm Flat\text{-}2D}=2NK_0d_h^2$ implied) |
| $B_{\rm vec}(N)$, $p$ | vector bisection demand; Rent exponent |
| $\Phi^z_B$, $M_{\rm act}$, $K_{\rm idx}(z)$, $N_{\rm ent}$, $c_{\rm JL}$ | subtree key summary; active keys; key capacity; entities; constant |
| $W,\omega_0,\Delta\omega,M,A_0,P_{\rm tot},\hat p_k,\theta_k$ | passband, carrier frequency scale, spacing, carriers, amplitude, total power, polarizations, phases |
| $F_{\rm NL}$, $N_{\rm IMD3}$, $\sigma^2_{\rm IMD3}$, SINDR, $C_{\rm FDM}$, $c_{\rm NL}$, $\sigma_n^2$ | cubic force, spur count, spur power, signal-to-IMD ratio, capacity, constant, noise |
| $T_o$, $W_{\rm Sidon}$, $M_{\max}$ | observation window, Sidon bandwidth, max collision-free channels |

## 15. Cross-references
* Def. 3.1/Prop. 3.2 (complex, $V_\Omega$, degree, spectral bound → passband in Thm 5.11).
* Def. 3.3, Table 2 (sector locks used in Thm 5.2: $\beta^{\rm mem}=\mu^{\rm mem}_U=0$, $\mu_{\rm disc}>0$).
* Thm 3.4 (zero-work gyroscopic coupling) → Prop 5.3(ii).
* Thm 3.7 / eq. (3.16) (Hybrid Scaling-Edge + Collective Haar-Wavelet cell) → Thm 5.9(iii) storage count.
* Thm 3.14 (crystal law, basin π/4, saddle-node lock $\epsilon_{\rm mem}<\tfrac12$, open general-direction condition (3.27)),
  Thm 3.15 (non-accumulation with condition (3.29)), eq. (3.28) Rodrigues → Thm 5.2(c),(d).
* §4 Thm 4.2 (Spinodal KL-Fracture, $K_m=1$ corridors), Thm 4.3 ($K_m$-head tropical wavefront; defines $K_{\rm hom}$;
  part 4 says Thm 5.6 is its $K_m=1$ flat case), Table 3 (pigeonhole test), Prop 4.4 (summary of Thm 5.4).
* §5.3 (episodic boundary $\Omega_{\rm hipp}$ motivated by Prop 5.8; Thm 5.12 Dyck; Prop 5.13 uses Thm 5.2 and the JL
  bound of Thm 5.10).
* §5.4 E5 NAG-Maze benchmark (uses Thm 5.6 / Thm 4.3).
* §7.1 Table 12 ledger rows "5 (Thms 5.6, 5.7)": 1,056/1,056 serpentine + 5/5 branching; 3-SAT 9/10 vs 0/10.
* §7.2 hard walls items 3 (Thm 5.4 regimes) and 5 ($T=\Omega(N^{1/3})$, $N^{4/3}d_0d_h$ vs $N^2d_0$, SINDR law).
* §7.3 Gate A ($O(N\log N\cdot dd_h^2)$ — not reconciled with Thm 5.9(iii)); Gate 1 (15→45 maze, 3-SAT ≥ 90 %).

## 16. Reader's checks (scripts)
* `../reader-scripts/E_scripts/checks.py` — roots/margin of Thm 5.6, Prop 5.5 exponents, FP limits,
  IMD3 counts, Mian–Chowla, MH-FatRG ratios, expected $S_5$ transposition count.
* `../reader-scripts/E_scripts/wavefront.py` — bistable front simulation (star junction, 45×45 perfect
  and braided mazes): coverage, back-crossings, acyclicity, path length vs BFS.
* `../reader-scripts/E_scripts/extra_checks.py` — B.1 recursion counterexample, non-uniform
  contraction of the tan-law, negativity of $E^{(3)}_{\rm cell}$+Higgs, Schmitt re-arm inequality.

## 17. Extra numbered items found in range (not on checklist)
None of theorem/definition/table type in §5.1–5.2. Numbered equations (5.1)–(5.4) and (B.1)–(B.2) are covered above.
Neighbouring items on boundary pages belong to other readers: Table 4 tail and Theorem 4.8 (p. 26), Appendix A.19 (p. 66),
§5.3 / Theorem 5.12 / Proposition 5.13 (p. 32), Appendix B.5 (p. 71).
