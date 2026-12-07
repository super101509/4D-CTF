> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader F — §5.3–5.4 (pp. 32–35) and Appendix B.5 (pp. 71–73)

**Paper:** *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*.
**Range:** §5.3 "Open-Domain Language, Dynamic Binding, Variational CLS, and Anti-Blurring World Models" (p. 32 mid → p. 34 mid), §5.4 "Crown-Jewel Benchmark E5 (NAG-Maze) and Six-Way Architectural Separation" (p. 34 mid → p. 35 top), proofs in Appendix B.5 (p. 71 mid → p. 73 top).
**Checklist covered (in order):** Theorem 5.12, Proposition 5.13, Theorem 5.14, Theorem 5.15, Remark 5.16, Remark 5.17, Theorem 5.18, Table 8. Two unnumbered definitional blocks are also covered: the variational cortical–hippocampal free energy $\mathcal F_{\rm CH}$ (eqs. 5.5–5.6) and the NAG-Maze (E5) benchmark definition.

**Reading method.** All statements below were read from 200-dpi page images (pp. 1, 8–19, 26–35, 47, 70–74); the text extraction was used only to search. Where the PDF has Typst rendering glitches I give the reading the surrounding algebra forces and say so.

**Rendering conventions in this range (cosmetic, flagged once):**
- Theorems 5.12 and 5.14 begin with an empty list item "(i)". Their real parts are labelled (ii)–(iii) and (ii)–(iv). Appendix B.5 numbers the proof parts from (i), so **proof (i) ↔ statement (ii)**, **proof (ii) ↔ statement (iii)**, and for 5.14 **proof (iii) ↔ statement (iv)**.
- Fractions of the form "X / log Y" render as $\frac{X}{\log}Y$. Seen in $O(b\frac{d^2}{\log}k)$ = $O(bd^2/\log k)$, $O(\frac{d}{\log}(\frac{M}{\delta}))$ = $O(d/\log(M/\delta))$, $c_{\rm JL}d_0\frac{2^z}{\log}(\frac{N_{\rm ent}}{\delta})$ = $c_{\rm JL}d_02^z/\log(N_{\rm ent}/\delta)$, and in $K^{\rm cort}_{\rm crit}$ (Remark 5.17).
- $r_*=\sqrt{1-\lambda_{\min}\frac{A_i}{\lambda_i}}$ should read $r_*=\sqrt{1-\lambda_{\min}(A_i)/\lambda_i}$.
- $J^{\rm comp}_{\rm hipp}=-g_h\nabla\Phi_{\rm MH}=g_{h(\bar k-\gamma_q\phi_Q^{\rm hipp},\,\alpha_{h(\bar v-\phi_V^{\rm hipp})})}$ is a subscript-capture glitch. Intended: $g_h\big(\bar k-\gamma_q\phi^{\rm hipp}_Q,\ \alpha_h(\bar v-\phi^{\rm hipp}_V)\big)$.
- "$-\eta^2_{h(\nabla_{q_h}\mathcal F_{\rm CH})}$" is a glitch. Intended: $-\eta_h(\partial_{q_h}\mathcal F_{\rm CH})^2$.

---

## 0. Background objects this range relies on (defined elsewhere)

| Object | Where | Meaning as used here |
|---|---|---|
| Three-sector fiber $\phi_i=(\phi^{\rm sig}_i,\phi^{\rm mem}_i,\phi^{\rm comp}_i)$, $G_z={\rm SO}(d_{\rm sig})\times{\rm SO}(d_m)^{K_m}\times{\rm SO}(d_c)^{K_c}$ | Def. 3.3, eqs. (3.2)–(3.3), p. 9–10 | sig = linear causal waveguide; mem = discrete non-Abelian register; comp = continuous reasoning with Wilson curvature. Head dims are locked to $d_{\rm sig},d_m,d_c\in\{4,6,8\}$, with $d_m=6$ for $\rho:S_5\hookrightarrow{\rm SO}(6)$. |
| Lyapunov functional $L=K(v)+E(\phi,w,U)$ | (3.5)–(3.6), p. 10 | $E$ includes the Higgs $E_{\rm pot}$, horizontal strain $E^{\parallel}_s$, inter-layer cell $E^{\perp}_{\rm RG}$, Wilson $E^{\rm comp}_{\rm YM}$, crystal $E^{\rm mem}_{\rm disc}$, log-det anchor, KL gate, 3-body clause cells $E^{(3)}_{\rm cell}$, and cross-sector readout $E_{\rm mc}$. |
| $E_{\rm pot}(\phi)=\sum_i\sum_s\big[\tfrac{\lambda^{(s)}_i}{4}(\lVert\phi^{(s)}_i\rVert_2^2-1)^2+\tfrac12\phi^{(s)T}_iA^{(s)}_i\phi^{(s)}_i\big]$ | p. 10 | Higgs potential. $A^{\rm mem}_i=\alpha^{\rm mem}(z_i)I$ is isotropic on interior vertices (Thm 3.21). $\lambda^{(1)}=0$ on the Haar-wavelet Slot-1 (Thm 3.7). |
| $E^{\rm mem}_{\rm disc}(U^{\rm mem})=\frac{\mu_{\rm disc}}4\sum_e\sum_k\big(d_m-\sum_{a,b}(U^{{\rm mem},(k)}_{e,ab})^4\big)$ | (3.8), p. 10 | $\ell^4$ crystal potential. Zero exactly on the signed-permutation group $B^+_{d_m}$ ($\lvert B^+_6\rvert=23{,}040$, Lemma 3.12). |
| $B^+_d=\{P\in{\rm SO}(d):P_{ab}\in\{0,\pm1\}\}$ | Lemma 3.12, p. 15 | Hyperoctahedral rotation group. It contains $\rho(S_{d-1})$ with $\rho(\sigma)={\rm diag}(P_\sigma,\det P_\sigma)$ (Thm 5.2). |
| $\epsilon_{\rm mem}:=c^2_{\rm mem}w^{\rm mem}_{\max}\lVert\phi^{\rm mem}_i\rVert_2\lVert\phi^{\rm mem}_j\rVert_2/\mu_{\rm disc}$ | (3.25), Thm 3.14, p. 15 | Matter-to-crystal torque ratio. $\epsilon_{\rm mem}<\tfrac12$ is the "mem lock". It is **proved only on coordinate planes**; the general-direction extension (3.27) "remains an open analytical problem", checked numerically only on SO(6). |
| Rodrigues write $R(\hat a,\hat b,\theta)=I+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)$ | (3.28), p. 16 | With $\hat a=(e_a-e_b)/\sqrt2$, $\hat b=e_{d}$ and $\theta=\pi$ this gives exactly $\rho((ab))$. It is the "Rodrigues transposition" of Prop 5.13. |
| Thm 3.15 (infinite-horizon non-accumulation) | p. 16–17 | Noisy writes with principal-angle error $<\pi/4$ followed by $E^{\rm mem}_{\rm disc}$ regeneration round to the exact group product for all $n$. |
| Thm 3.7 (Hybrid MH-FatRG cell) | p. 13 | Each parent has a Scaling Slot $\mathcal S_0$ (with Higgs) and a Haar-wavelet Slot $\mathcal S_1$ ($\lambda^{(1)}=0$). $E^{\perp(P)}_{\rm RG}=\frac{c^2}2\frac{w_\perp}4\sum_c\lVert\phi^{(0)}_P-U^{(0)}_{P,c}\phi_c\rVert^2+\frac{c^2}2w_\perp\lVert\phi^{(1)}_P-\frac14\sum_c\varepsilon_cU^{(1)}_{P,c}\phi_c\rVert^2$. Coarse horizontal links ${\rm blockdiag}(U^{(0)}_{P,P'},U^{(1)}_{P,P'})$ exist for **both** slots (Thm 3.7(3)). |
| Thm 3.21 (isotropic readout) | p. 19 | If $A^{\rm mem}_i=\alpha I$ and $\Omega^{\rm gyro,mem}_i=0$ on interior nodes, and $E_{\rm mc}$ acts only at boundary ports, then mem channel dynamics are ${\rm SO}(d_m)$-equivariant. |
| Phases WRITE / RELAX / READ and residuals $(\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs}/\mathcal R_{\rm task})$ | p. 11 | READ selects COMMIT/SAT/CONTINUE/ABSTAIN/UNKNOWN. $\mathcal R_{\rm obs}$ and $\mathcal R_{\rm curv}$ are **never given formulas** in the paper. §5.4 is the only place a value is computed, as $\lVert H-I\rVert_F^2$. |
| Def 5.1 $S_{\rm bits}$ | (5.1), p. 27 | Total internal bit capacity of a finite-precision 4D-CTF machine. |
| Thm 5.2 | p. 27–28 | $G=S_k$ ($k\ge5$, $d_m=k+1$) embeds in $B^+_{k+1}\subset{\rm SO}(k+1)$. Precision is $b=O(\log k)=O(1)$ independent of $N$, versus $b=\Omega(\log N)$ for unquantized noisy Householder products. Verified with $N=2{,}048$ $S_5$ tokens. |
| Thm 5.4 / Table 6 | p. 28–29 | Group-labelled reachability: walks are NL-complete; simple directed paths are NP-complete even for $S_5$; $G=S_k$ with $k=\Theta(n)$ is PSPACE-complete. |
| Prop 5.8 | p. 30 | A fixed-capacity machine cannot copy length-$N$ strings unless $S_{\rm bits}\ge N\log_2\lvert\Sigma\rvert$, nor store $K$ random key-value pairs unless $S_{\rm bits}\ge K\log_2\lvert\mathcal V_{\rm val}\rvert$. Hence "exact arbitrary-length verbatim recall requires an external episodic boundary (Section 5.3)". |
| Thm 5.9 / 5.10, B.4 | p. 30–31, 70 | MH-FatRG bisection is $Ld_0\log_2L$ with $d_z=d_02^z$. The JL-style summary-routing bound is $M_{\rm act}\le c_{\rm JL}d_z/\log(N_{\rm ent}/\delta)$. On a 3D cube with Rent-$p=1$ routing, $T=\Omega(N^{1/3})$. |

---

## 1. §5.3 opening: four functional atlas zones on the surface $z=0$ (p. 32)

> "To address non-spatial language, recursive syntax, variable binding, and multimodal generation without violating locked v1.0 invariants, we partition the surface $z=0$ into four functional atlas zones — syntactic stack ribbon $\Omega_{\rm syn}$, entity slot atlas $\Omega_{\rm ent}$, local context buffer $\Omega_{\rm buf}$, and orthogonal Query/Value hippocampal port $\Omega_{\rm hipp}$ — mirroring prefrontal activity slots unified with hippocampal maps (Whittington et al., 2025)."

- $\Omega_{\rm syn}$ hosts the Dyck stack ribbon (Thm 5.12).
- $\Omega_{\rm ent}$ hosts the spatial entity slots (Prop 5.13).
- $\Omega_{\rm hipp}$ hosts the episodic key-value coupling (Thm 5.14) and the LIFO spill port (Thm 5.12(iii)).
- $\Omega_{\rm buf}$ is **never used again** in the range. It reappears only in Gate D (§7.3), which states that whether such an atlas self-organizes under pretraining "remains an open empirical test".

---

## 2. Theorem 5.12 — Dyck-$k$ Stack Capacity, Finite-Precision $F_2\hookrightarrow{\rm SO}(3)$ Impossibility, and Chiral Stack Ribbon (p. 32; proof B.5 p. 71)

### (a) Statement (faithful restatement)
**(ii) Lower bound & free-group refutation.**
- Recognizing unbounded-depth Dyck-$k$ ($k\ge2$, a language in ${\sf DCFL}\setminus{\sf REG}$) requires $\ge D\log_2k$ state bits at depth $D$.
- $F_2\hookrightarrow{\rm SO}(3)$ exists over $\mathbb R$. However, any compact Lie group ${\rm SO}(d)$ at $b$-bit precision has $\varepsilon$-covering number $(C/\varepsilon)^{\binom d2}$.
- This bounds the distinguishable single-matrix stack depth by
$$D\le O\!\left(\frac{b\,d^2}{\log k}\right).$$

**(iii) Chiral mem stack ribbon + hippocampal virtual stack.**
- Allocate a $D_{\rm cort}$-cell ribbon $v_0,\dots,v_{D_{\rm cort}-1}\subset\Omega_{\rm syn}$. Each cell stores a discrete bracket symbol in $B^+_{d_m}$.
- Cells are linked by bidirectional local chiral shift gates: $\kappa_{v_{\ell+1},v_\ell}>0$ on PUSH and $\kappa_{v_\ell,v_{\ell+1}}>0$ on POP. A mismatch triggers an immediate $\mathcal R_{\rm obs}>0$.
- Claim: this recognizes bounded-depth Dyck-$(k,D_{\rm cort})$ over arbitrary length $N\to\infty$ at $b=O(1)$ and $\lvert\theta\rvert=O(1)$. The paper contrasts this with "fixed-depth Transformers requiring $\Omega(D)$ layers or $O(\log N)$-precision counters" (Hahn 2020; Weiss–Goldberg–Yahav 2021; Yao et al. 2021).
- Coupling the bottom cell $v_{D_{\rm cort}-1}$ to an external LIFO spill port on $\Omega_{\rm hipp}$ "extends recognition to unbounded depth $D\to\infty$".

### (b) Meaning / why the architecture needs it
- Part (ii) is the "honest ceiling": no fixed-size, finite-precision field can recognize unbounded Dyck-$k$. Encoding a stack in a single rotation, which is possible with infinite precision because SO(3) contains free groups, does not escape this ceiling.
- Part (iii) is the constructive answer:
  - a spatial shift-register stack of fixed depth $D_{\rm cort}$ inside the cortex, error-corrected by $E^{\rm mem}_{\rm disc}$;
  - an external episodic store that turns it into a pushdown automaton.
- This is §5.3's route to recursive syntax. The same ceiling is restated as hard wall 2 in §7.2: "cannot recognize Dyck-$k$ beyond depth $D>S_{\rm bits}/\log_2k$ without external episodic spilling through $\Omega_{\rm hipp}$".

### (c) How the proof argues (B.5, p. 71)
*Proof part (i) — statement (ii):*
1. For Dyck-$k$, the $k^D$ opening-bracket prefixes of length $D$ are pairwise Myhill–Nerode inequivalent, because each has a unique matching closing suffix. So at least $\log_2 k^D=D\log_2k$ bits of state are needed.
2. Take a single $U\in{\rm SO}(d)$ stored at $b$ bits, with resolution $\varepsilon=2^{-b}$. The Frobenius packing number of ${\rm SO}(d)$ is $\le(C_d/\varepsilon)^{\binom d2}=2^{O(bd^2)}$.
3. Hence $k^D\le2^{O(bd^2)}$, which gives $D\le O(bd^2/\log k)$, "despite infinite-precision $F_2\hookrightarrow{\rm SO}(3)$".

*Proof part (ii) — statement (iii):*
1. Invariant: the ribbon contents $(v_0,\dots,v_{D_{\rm cort}-1})$, followed by the top-to-bottom external LIFO stack on $\Omega_{\rm hipp}$, equal the exact open-bracket stack of the prefix read so far.
2. **PUSH(j):** if $v_{D_{\rm cort}-1}\ne\varnothing$, push that evicted bottom frame to $\Omega_{\rm hipp}$. Then shift $v_\ell\leftarrow v_{\ell-1}$ and write $v_0\leftarrow j$. The invariant is preserved.
3. **POP(j):** compare $v_0$ against $j$. This locally catches every syntax violation at its exact position. On a match, shift $v_\ell\leftarrow v_{\ell+1}$ and refill $v_{D_{\rm cort}-1}$ from $\Omega_{\rm hipp}$. The invariant is preserved.
4. Each cell symbol lies in $B^+_{d_m}$ and is regenerated by $E^{\rm mem}_{\rm disc}$, so precision stays $b=O(1)$ as $N\to\infty$. Parameters $\lvert\theta\rvert=O(1)$ are translation-invariant along the ribbon. ∎

### (d) Rigor assessment
- **(ii) is standard and correct.**
  - It is the Myhill–Nerode lower bound for Dyck languages plus the observation that finite precision implies a finite number of states.
  - The covering-number detour is unnecessary: a $d\times d$ matrix stored with $b$ bits per entry has at most $2^{bd^2}$ configurations.
  - Taken literally, the constant hides a $\log d$ factor: the true covering exponent is $\binom d2\log(C\sqrt d/\varepsilon)=O(d^2(b+\log d))$. So "$2^{O(bd^2)}$" needs $b\gtrsim\log d$ — a cosmetic issue.
  - The existence of $F_2\hookrightarrow{\rm SO}(3)$ is the classical Hausdorff/Banach–Tarski fact.
- **(iii) is a sketch at the level of an abstract data structure, not a field-theoretic proof.**
  - The proof is the textbook shift-register/cached-stack algorithm. Bounded-depth Dyck-$(k,D)$ is a *regular* language, so any finite automaton with $\gtrsim k^{D}$ states recognizes it. The "arbitrary $N$" part is therefore unsurprising.
  - The proof does not derive that the physical mechanism (chiral gyroscopic flux $\kappa$ on mem links, plus $E^{\rm mem}_{\rm disc}$) performs an exact one-cell shift per token without loss, ringing or double writes. That would need something like Thm 5.2's causal write protocol. It also omits the accept rule (empty stack at end of input) and POP on an empty stack — minor.
  - The **unbounded-depth** claim rests on an *idealized external LIFO* on $\Omega_{\rm hipp}$. The paper's hippocampal model $\mathcal F_{\rm CH}$ is a key-value Hopfield bank that is *fixed during RELAX* and couples *only to the comp sector*. It is finite ($M_{\rm ep}$ items) and has no LIFO addressing scheme. How evicted mem-sector symbols are written into it, and retrieved in LIFO order at $b=O(1)$, is never specified.
  - Finite-precision keys can address only finitely many frames, so "unbounded" needs growing key dimension or precision. This is unaddressed.
  - Gate 2 (Table 13) lists "Dyck spill via $\mathcal F_{\rm CH}$" as a *future* verification.
- **Citation characterization.** "Transformers requiring $\Omega(D)$ layers or $O(\log N)$-precision counters" overstates the cited works. Yao et al. (2021) give *constructions* (sufficient conditions: $D+1$ layers, or 2 layers with $O(\log N)$ precision), not lower bounds. §2.1 itself says "self-attention can process bounded-depth hierarchical languages Dyck$_{k,D}$".

### (e) Numerical evidence (p. 32; Table 12 p. 47)
- "Controlled Dyck-4 verification ($N=1{,}000$, $D_{\rm cort}=12$)" confirms:
  - $\frac{25}{25}$ exact recognition for $D\le12$ (pure cortex);
  - honest $\frac{0}{25}$ at $D=20$ without $\Omega_{\rm hipp}$ ("overflow");
  - $\frac{25}{25}$ exact recovery at $D=20$ with boundary spill;
  - $\frac{25}{25}$ immediate local mismatch detection.
- Table 12 repeats these figures (FP64).
- **Unstated setup:** the string generator; whether runs integrate the continuous field (chiral gates plus $E^{\rm mem}_{\rm disc}$) or a symbolic emulation; how the spill store is implemented.
- Note: Dyck-4 at depth 20 needs only 40 bits, while a 12-cell ribbon of $B^+_6$ symbols holds far more raw bits ($12\log_2 23040\approx174$). The 0/25 failure therefore reflects the ribbon's *structural* depth limit, not the bit lower bound of (ii).

---

## 3. Proposition 5.13 — Gauge-Fiber Role-Filler Binding vs. Single-Vector VSA/HRR Swap Catastrophe (p. 32; proof B.5 p. 71)

### (a) Statement
**HRR part.**
- In single-vector VSA/HRR (Plate 1995), superposing $M$ unit role-filler bindings in $\mathbb R^d$ incurs crosstalk variance $\frac{M-1}{d}$.
- This limits zero-swap capacity to
$$M_{\rm cell}=O\!\left(\frac{d}{\log(M/\delta)}\right)$$
(citing Greff–Steenkiste–Schmidhuber 2020; Panichello–Buschman 2021; Alleman et al. 2024).

**GFRB part.** In 4D-CTF Gauge-Fiber Role-Filler Binding (GFRB):
- entities are segregated across ${\rm SO}(M+1)$ mem coordinates (or spatial slots on $\Omega_{\rm ent}$);
- relational transfers are executed as $E^{\rm mem}_{\rm disc}$-regenerated Rodrigues transpositions;
- this "eliminates superposition crosstalk";
- MH-FatRG coarse summaries route queries across $N_{\rm ent}$ spatially distributed entities with error $\le\delta$ whenever subtree occupancy obeys
$$M_{\rm active}(z)\le c_{\rm JL}\,\frac{d_0\,2^z}{\log(N_{\rm ent}/\delta)}\quad(=c_{\rm JL}\,d_z/\log(N_{\rm ent}/\delta),\ d_z=d_02^z).$$

### (b) Meaning
- A single superposed vector carries interference between bindings, so retrieval errors ("swap errors", as in working-memory physiology) grow as $M/d$.
- 4D-CTF instead stores bindings in orthogonal coordinates: a permutation matrix in ${\rm SO}(M+1)$, or separate spatial slots. Relational updates are exact group operations, error-corrected by the $\ell^4$ crystal, so there is no crosstalk.
- For many entities spread over the surface, queries are routed through coarse pyramid summaries. Each summary is a superposition, so the JL-type occupancy limit reappears at coarse levels. This is why $d_z$ must grow as $d_02^z$, a second "necessity proof" for MH-FatRG (cf. Thm 5.10).

### (c) How the proof argues (B.5, p. 71)
1. **HRR binding and unbinding.** Bind with $\Phi=\sum_{m=1}^M r_m\circledast f_m$ (circular convolution; $r_m,f_m$ independent isotropic unit vectors). Unbinding gives
$$\hat f_q=\Phi\circledast r_q^{-1}=f_q+\sum_{m\ne q}(r_m\circledast r_q^{-1}\circledast f_m),$$
described as an "exact unit signal plus $M-1$ zero-mean crosstalk terms, each of per-coordinate variance $1/d$". Total crosstalk variance is $(M-1)/d$ per coordinate.
2. **Inner product with a distractor.** $\langle\hat f_q,f_j\rangle$, with $f_j$ independent (per-coordinate variance $1/d$), sums $d$ uncorrelated products of variance $\frac{M-1}{d}\cdot\frac1d$. The total is variance $\frac{M-1}{d}$, i.e. SNR $\frac d{M-1}$.
3. **Tail bound.** Sub-Gaussian tails give pairwise swap probability $\le\exp(-c\,d/(M-1))$.
4. **Union bound.** Over $M-1$ distractors this gives $M_{\rm cell}=O(d/\log(M/\delta))$.
5. **GFRB.** Entities on orthogonal basis axes of ${\rm SO}(M+1)$, with swaps as $E^{\rm mem}_{\rm disc}$-regenerated Rodrigues transpositions, "keeps columns strictly orthogonal (0 off-diagonal crosstalk) across arbitrary swap counts by Theorem 5.2".
6. **Routing.** "The MH-FatRG coarse-routing bound follows identically from the JL proof in Theorem 5.10" (B.4, p. 70):
   - superpose $M_{\rm act}$ unit keys in a summary $\Phi^z_B=M_{\rm act}^{-1/2}\sum k_m$;
   - the true-subtree score is $M_{\rm act}^{-1/2}+\xi$ with ${\rm Var}\,\xi\approx1/d_z$; the distractor-subtree score is zero-mean with variance $1/d_z$;
   - misclassification probability is $\le\exp(-c_0d_z/M_{\rm act})$;
   - a union bound over $O(N_{\rm ent})$ queries gives error $\le\delta$ "iff" $M_{\rm act}\le c_{\rm JL}d_z/\log(N_{\rm ent}/\delta)$. ∎

### (d) Rigor assessment
- **HRR half: a standard capacity sketch** (Plate 1995/2003; it is a Hoeffding/Bernstein-type argument, not really JL). Small technical slips:
  - It combines an "exact unit signal" (which needs the exact convolution inverse, numerically unstable for random vectors) with per-term variance $1/d$ (which holds for Plate's approximate involution inverse).
  - The crosstalk products are sub-exponential, not sub-Gaussian. The order $O(d/\log(M/\delta))$ is nonetheless right.
- **GFRB half: essentially a tautology.**
  - A localist / orthogonal-slot code has zero superposition crosstalk by construction. The binding state is just a permutation matrix $P\in\rho(S_M)\subset B^+_{M+1}$.
  - Robustness to noisy updates comes from Thm 3.15 / Thm 5.2: write error $<\pi/4$ plus regeneration.
  - The comparison does not control for storage. GFRB stores an $(M+1)\times(M+1)$ matrix, $O(M^2)$ numbers. HRR stores one $d$-vector, and $d=O(M\log(M/\delta))$ suffices. Per stored real, HRR is the denser code.
  - In "capacity per vector dimension", GFRB gives $M=d_m-1$ versus HRR's $d/\log(M/\delta)$ — only a log factor apart. The real distinction is **exactness plus discrete error correction**, not capacity.
  - "Swap catastrophe" is rhetorical: HRR degrades gracefully.
- **Locked-dimension tension.** Ten entities in ${\rm SO}(M+1)$ means ${\rm SO}(11)$. Def. 3.3 locks $d_m\in\{4,6,8\}$. The test does not say whether it used ${\rm SO}(11)$ (outside the locked head sizes) or spatial slots on $\Omega_{\rm ent}$. The tension is not unique to Prop 5.13: Thm 5.2 already sets $d_m=k+1$ for $S_k$.
- **Routing half.** It inherits B.4's sufficient-condition union bound. "iff" in B.4 should be "if".

### (e) Numerical evidence (p. 32; Table 12)
- **Setup as stated:** "10-entity transitive relational QA with 250 noisy distractor swaps (±8° jitter, 100 trials)".
- **Results:**
  - single-vector VSA/HRR swap errors of **59.7 % ($d=16$) to 4.6 % ($d=128$)**;
  - 4D-CTF GFRB with $E^{\rm mem}_{\rm disc}$: **100/100 (0.0 % swaps)**;
  - GFRB without $E^{\rm mem}_{\rm disc}$: **61/100**.
- **MH-FatRG coarse-summary routing:** "66.8 % apex collapse at $d_z=8$ versus 97.0 % ($M=16$) and 92.0 % ($M=32$) at $d_z=128$".
- **Undefined in the setup:**
  - "transitive relational QA" (query types, number of hops);
  - how the 250 swaps are applied to the HRR baseline (re-encoding? clean-up memory?);
  - what "±8° jitter" means for HRR vectors;
  - the GFRB dimension;
  - $M_{\rm act}$ in the $d_z=8$ case.
- **Independent checks** (my script `F_scripts/checks_5_3.py`):
  - One-shot HRR retrieval from a 10-binding superposition gives **62.9 % ($d=16$) and 5.7 % ($d=128$)** swap errors, closely matching the paper's 59.7 % / 4.6 %. This suggests the HRR error rates reflect static crosstalk at $M=10$, not accumulation over 250 swaps.
  - A binary subtree decision with summary $M^{-1/2}\sum k_m$ gives **69.7 % ($d_z=8$, $M=16$), 97.7 % ($d_z=128$, $M=16$), 92.5 % ($d_z=128$, $M=32$)**. This matches the paper's 66.8 / 97.0 / 92.0 %. So "66.8 % apex collapse" should be read as **routing accuracy 66.8 %**, presumably at $M_{\rm act}=16$.
  - GFRB in ${\rm SO}(11)$ with 250 Rodrigues transpositions with ±8° angle jitter: **100/100 with idealized regeneration** (projection to the nearest signed permutation after each write), and **72/100 without** (pure angle jitter). With added axis noise it drops to 0/100. The paper's 61/100 is plausible for some intermediate noise model.

---

## 4. Unnumbered definition — Variational Cortical–Hippocampal Free Energy ($\Omega_{\rm hipp}\subset\{z=0\}$) (p. 32–33)

The construction unifies Modern Continuous Hopfield Networks (Ramsauer et al. 2021), Complementary Learning Systems (McClelland–McNaughton–O'Reilly 1995; Whittington et al. 2020, 2025; Das et al. 2024), and surprise-gated test-time memory (Behrouz–Zhong–Mirrokni 2025; Behrouz, Li et al. 2025).
- An external episodic key-value bank $\mathcal M_{\rm hipp}=\{(k_\ell,v_\ell)\}_{\ell=1}^{M_{\rm ep}}$ is held **fixed during RELAX**.
- It couples *exclusively* to orthogonal Query/Value subspaces $\phi^{\rm comp}_{\Omega_{\rm hipp}}=(\phi^{\rm hipp}_Q,\phi^{\rm hipp}_V)\in\mathbb R^{d_q}\oplus\mathbb R^{d_v}$ of the boundary comp sector:

$$\mathcal F_{\rm CH}(\phi,v,q,U;p,g_h)=L_{\rm cort}(\phi,v,q,U)+g_h\,E_{\rm hipp}\big(\phi^{\rm comp}_{\Omega_{\rm hipp}},p;\mathcal M_{\rm hipp}\big)+\mu_h\,D_{\rm KL}(g_h\,\Vert\,g_{\rm prior}),\tag{5.5}$$

$$E_{\rm hipp}\big(\phi^{\rm comp}_{\Omega_{\rm hipp}},p\big)=\frac{\gamma_q}2\lVert\phi^{\rm hipp}_Q\rVert_2^2+\sum_{\ell=1}^{M_{\rm ep}}p_\ell\Big[-\langle\phi^{\rm hipp}_Q,k_\ell\rangle+\frac{\alpha_h}2\lVert\phi^{\rm hipp}_V-v_\ell\rVert_2^2\Big]+\frac1{\beta_h}\sum_{\ell=1}^{M_{\rm ep}}p_\ell\ln p_\ell+\Phi_0,\tag{5.6}$$

with
- $\gamma_q,\alpha_h,\beta_h,\mu_h>0$;
- $\Phi_0:=\frac1{2\gamma_q}\max_\ell\lVert k_\ell\rVert_2^2+\frac{\ln M_{\rm ep}}{\beta_h}$;
- $g_{\rm prior}=\sigma\big(\beta_{\rm surp}(\mathcal S_{\rm cort}-\tau_{\rm ret})\big)$, fixed at RELAX onset from cortical surprise $\mathcal S_{\rm cort}=w_{\rm obs}\mathcal R_{\rm obs}+w_{\rm curv}\mathcal R_{\rm curv}$.

"Setting $g_h\equiv0$ recovers locked v1.0 identically." This is true up to the constant $-\mu_h\ln(1-g_{\rm prior})$.

**Symbols.**
- $L_{\rm cort}$ = the v1.0 Lyapunov functional $K+E$ of (3.5).
- $p\in\Delta^{M_{\rm ep}-1}$ = retrieval distribution over episodes.
- $g_h\in(0,1)$ = hippocampal gate, with logit $q_h$.
- $D_{\rm KL}$ = Bernoulli KL, as in (3.10): $D_{\rm KL}(p\Vert p_0)=p\ln\frac p{p_0}+(1-p)\ln\frac{1-p}{1-p_0}$.
- $\gamma_q$ = query confinement; $\alpha_h$ = value attraction; $\beta_h$ = inverse retrieval temperature; $\mu_h$ = gate prior strength.
- $\beta_{\rm surp},\tau_{\rm ret}$ = surprise gain and threshold; $w_{\rm obs},w_{\rm curv}$ = surprise weights.

**Reading aid (my derivation, not in the paper).** Fix $\phi$ and minimize the $g_h$ part, $g\Phi_{\rm MH}+\mu_hD_{\rm KL}(g\Vert g_{\rm prior})$. This gives
$${\rm logit}\,g_h^*={\rm logit}\,g_{\rm prior}-\Phi_{\rm MH}/\mu_h .$$
Because $\Phi_{\rm MH}\ge0$ (Thm 5.14(ii)), the gate never opens beyond the surprise prior. This explains the low-surprise value $g_h=0.0175$ and is what "no surprise-free gate runaway" means. Checked numerically in `checks_5_3.py`.

---

## 5. Theorem 5.14 — Ramsauer-Coercive Closed-Loop Lyapunov Stability and Unconditional mem Lock Immunity (p. 33; proof B.5 pp. 71–72)

### (a) Statement
**Hypotheses:**
- $\mathcal M_{\rm hipp}$ and $g_{\rm prior}$ are held fixed during RELAX ($J_{\rm ext}=0$);
- $q_h={\rm logit}(g_h)$ obeys $\dot q_h=-\eta_h\nabla_{q_h}\mathcal F_{\rm CH}$;
- the cross-sector node coupling is restricted strictly to boundary interface vertices $i\in\Omega_{\rm read}\cup\Omega_{\rm hipp}$, preserving interior ${\rm SO}(d_m)$-isotropy (§3):
$$E_{\rm mc}(\phi^{\rm mem},\phi^{\rm comp})=-\sum_{i\in\Omega_{\rm read}\cup\Omega_{\rm hipp}}\gamma_{\rm mc}\langle\phi^{\rm mem}_i,W_{\rm mc}\tanh(\phi^{\rm comp}_i)\rangle;\tag{5.7}$$
- radial mem Higgs confinement $V_{\rm mem}(\phi^{\rm mem}_i)=\frac{\lambda_{\rm mem}}4(\lVert\phi^{\rm mem}_i\rVert_2^2-r_0^2)^2$ with $\lambda_{\rm mem}>0$;
- non-negative interior isotropic quadratic mass $\alpha^{\rm mem}(z_i)\ge0$.

Then:

**(ii) Standalone coercivity and non-negativity.** Minimizing (5.6) over $p\in\Delta^{M_{\rm ep}-1}$ gives the exact marginal potential $\Phi_{\rm MH}(\phi^{\rm comp}_{\Omega_{\rm hipp}}):=\min_pE_{\rm hipp}$, which satisfies
$$\Phi_{\rm MH}(\phi^{\rm hipp}_Q,\phi^{\rm hipp}_V)\ \ge\ \min_{1\le\ell\le M_{\rm ep}}\Big[\frac{\gamma_q}2\Big\lVert\phi^{\rm hipp}_Q-\frac{k_\ell}{\gamma_q}\Big\rVert_2^2+\frac{\alpha_h}2\lVert\phi^{\rm hipp}_V-v_\ell\rVert_2^2\Big]\ \ge0\tag{5.8}$$
globally. This prevents both $\lVert\phi^{\rm hipp}_Q\rVert\to\infty$ divergence and surprise-free negative-$\Phi_{\rm MH}$ gate runaway. The exact conservative boundary force is
$$J^{\rm comp}_{\rm hipp}=-g_h\nabla\Phi_{\rm MH}=g_h\big(\bar k-\gamma_q\phi^{\rm hipp}_Q,\ \alpha_h(\bar v-\phi^{\rm hipp}_V)\big).$$
($\bar k=\sum p^*_\ell k_\ell$ and $\bar v=\sum p^*_\ell v_\ell$ are posterior means, implied but not defined in the text.)

**(iii) Exact closed-loop Lyapunov monotonicity.** Along all closed-loop trajectories with continuous cortical–hippocampal re-querying,
$$\frac{d\mathcal F_{\rm CH}}{dt}=-\sum_iv_i^T\Gamma_iv_i-\eta_q\lVert\nabla_qE\rVert_2^2-\eta_U\lVert{\rm grad}_UE\rVert_F^2-\eta_h(\nabla_{q_h}\mathcal F_{\rm CH})^2\le0,$$
with compact sublevel sets ("zero energy pumping, zero limit-cycle destabilization").

**(iv) Unconditional mem lock immunity.**
- Because $\lVert\tanh(\phi^{\rm comp}_i)\rVert_2\le\sqrt{d_c}$ uniformly, boundary mem forces are bounded by $F_{\max}=\gamma_{\rm mc}\lVert W_{\rm mc}\rVert_{\rm op}\sqrt{d_c}$. Interior mem nodes feel identically zero anisotropic bias.
- Let $r_{\rm bound}>0$ be the unique positive root of $\lambda_{\rm mem}r(r^2-r_0^2)=F_{\max}$.
- At every equilibrium, both intra-layer and multiscale MH-FatRG Slot-0/Slot-1 couplings obey the discrete gauge maximum principle $\max_{i\in\mathcal V}\lVert\phi^{\rm mem}_i\rVert_2\le r_{\rm bound}$.
- The same bound is claimed for all $t\ge0$ in two dynamic cases: overdamped dissipative mem readout initialized in $\lVert\phi^{\rm mem}_i\rVert_2\le r_{\rm bound}$; or initialization inside "the corresponding energy sublevel set ruling out underdamped kinetic overshoot".
- Thus any parameter choice with
$$\epsilon^{\max}_{\rm mem}:=c^2_{\rm mem}w^{\rm mem}_{\max}\frac{r^2_{\rm bound}}{\mu_{\rm disc}}<\frac12$$
"unconditionally preserves Section 3's mem lock for *all* finite or adversarial banks $\mathcal M_{\rm hipp}$".

### (b) Meaning / why needed
- Attaching a hippocampal memory to the cortex risks three things: an unbounded-below energy (the gate opens forever, queries blow up); loss of the global Lyapunov property (energy pumping, oscillations); and leakage of large episodic drives into the mem crystal, which would break the discrete $S_5$ memory once $\epsilon_{\rm mem}>\frac12$.
- (ii) answers the first: a Ramsauer-type modern Hopfield energy with an offset $\Phi_0$ is non-negative and coercive.
- (iii) answers the second: the coupling is conservative and the gate follows gradient flow.
- (iv) answers the third: $\tanh$ saturation caps the force on mem, $E_{\rm mc}$ acts only at the boundary, and a discrete maximum principle confines all mem norms. So the lock threshold of Thm 3.14 holds whatever is stored in the bank and however large the episodic drive spike is.

### (c) How the proof argues (B.5, pp. 71–72)
*Proof (i) — statement (ii): marginalization, coercivity, envelope.*
1. Write $s_\ell:=\langle\phi^{\rm hipp}_Q,k_\ell\rangle-\frac{\alpha_h}2\lVert\phi^{\rm hipp}_V-v_\ell\rVert^2$. Then $E_{\rm hipp}=\frac{\gamma_q}2\lVert\phi_Q\rVert^2+\Phi_0+\sum_\ell p_\ell(-s_\ell+\frac1{\beta_h}\ln p_\ell)$, which is strictly convex in $p$ on the simplex.
2. Lagrange stationarity $-s_\ell+\frac1{\beta_h}(1+\ln p_\ell)+\nu=0$ gives the unique minimizer $p^*_\ell=e^{\beta_hs_\ell}/\sum_je^{\beta_hs_j}$ and
$$\Phi_{\rm MH}=\frac{\gamma_q}2\lVert\phi^{\rm hipp}_Q\rVert^2-\frac1{\beta_h}\ln\sum_\ell e^{\beta_hs_\ell}+\Phi_0 .$$
3. Use $\frac1{\beta_h}\ln\sum e^{\beta_hs_\ell}\le\max_\ell s_\ell+\frac{\ln M_{\rm ep}}{\beta_h}$ and complete the square:
$$\frac{\gamma_q}2\lVert\phi_Q\rVert^2-\langle\phi_Q,k_\ell\rangle=\frac{\gamma_q}2\lVert\phi_Q-k_\ell/\gamma_q\rVert^2-\frac{\lVert k_\ell\rVert^2}{2\gamma_q}.$$
4. With $\Phi_0$ as defined, this gives
$$\Phi_{\rm MH}\ge\min_\ell\Big[\tfrac{\gamma_q}2\lVert\phi_Q-\tfrac{k_\ell}{\gamma_q}\rVert^2+\tfrac{\alpha_h}2\lVert\phi_V-v_\ell\rVert^2+\tfrac1{2\gamma_q}\big(\max_j\lVert k_j\rVert^2-\lVert k_\ell\rVert^2\big)\Big]\ge0,$$
with quadratic growth at infinity.
5. Danskin's theorem / the envelope theorem gives $\nabla\Phi_{\rm MH}=\nabla_\phi E_{\rm hipp}(\phi,p^*)$, hence $J^{\rm comp}_{\rm hipp}$.

*Proof (ii) — statement (iii): closed-loop monotonicity.*
1. Define the marginalized $\widetilde{\mathcal F}_{\rm CH}(\phi,v,q,U,q_h):=L_{\rm cort}+\sigma(q_h)\Phi_{\rm MH}+\mu_hD_{\rm KL}(\sigma(q_h)\Vert g_{\rm prior})$.
2. Differentiate along trajectories with $J_{\rm ext}=0$ and fixed $\mathcal M_{\rm hipp}$, $g_{\rm prior}$:
   - the kinetic and cortical terms give $-\sum v^T\Gamma v-\eta_q\lVert\nabla_qE\rVert^2-\eta_U\lVert{\rm grad}_UE\rVert_F^2$ (using $v^TGv\equiv0$, Thm 3.4);
   - the boundary Hopfield force $J=-g_h\nabla\Phi_{\rm MH}$ cancels $v^T_{\Omega_{\rm hipp}}\nabla(g_h\Phi_{\rm MH})$ exactly;
   - $\dot q_h=-\eta_h\partial_{q_h}\widetilde{\mathcal F}$ contributes $-\eta_h(\partial_{q_h}\widetilde{\mathcal F})^2$.
3. "Because $L_{\rm cort}$, $g_h\Phi_{\rm MH}\ge0$, and $\mu_hD_{\rm KL}\ge0$ are all bounded below and coercive, all sublevel sets of $\widetilde{\mathcal F}_{\rm CH}$ are compact, ruling out divergence or limit-cycle pumping."

*Proof (iii) — statement (iv): discrete gauge maximum principle.*
1. By (5.7), interior vertices get zero force from $E_{\rm mc}$. At boundary vertices, $\lvert\tanh\rvert<1$ entrywise gives $\lVert\nabla_{\phi^{\rm mem}}E_{\rm mc}\rVert_2\le\gamma_{\rm mc}\lVert W_{\rm mc}\rVert_{\rm op}\sqrt{d_c}=:F_{\max}$.
2. At an equilibrium of $\mathcal F_{\rm CH}$, let $i^*\in\arg\max_i\lVert\phi^{\rm mem}_i\rVert$ and $r_{\max}=\lVert\phi^{\rm mem}_{i^*}\rVert>0$.
3. **Intra-layer edges and Slot-0 edges.** Every $U\in{\rm SO}(d_m)$ is an isometry, so Cauchy–Schwarz gives
$$\big\langle\phi^{\rm mem}_{i^*},\nabla_{\phi_{i^*}}(E^{\parallel,{\rm mem}}_s+E^{\perp,(0),{\rm mem}}_{\rm RG})\big\rangle=c^2_{\rm mem}\sum_j\tilde w(r^2_{\max}-\langle\phi_{i^*},U\phi_j\rangle)\ge c^2_{\rm mem}\sum_j\tilde w\,(r^2_{\max}-r_{\max}\lVert\phi_j\rVert)\ge0 .$$
4. **Slot-1 cell.** It has $\lambda^{(1)}=0$ and "zero external force on Slot-1 parent nodes". So $\nabla_{\phi^{(1)}_P}E^{\perp(P)}_{\rm RG}=0$ forces $\phi^{(1)}_P=\frac14\sum_c\varepsilon_cU^{(1)}_{P,c}\phi_c$. The residual vanishes and contributes zero gradient on every child.
5. **Mass term.** $\langle\phi,\alpha\phi\rangle=\alpha r^2_{\max}\ge0$.
6. **Combine.** Dot the full equilibrium condition with $\phi_{i^*}/r_{\max}$:
$$\lambda_{\rm mem}r_{\max}(r^2_{\max}-r^2_0)\le-\Big\langle\frac{\phi_{i^*}}{r_{\max}},\nabla E_{\rm mc}\Big\rangle\le\begin{cases}F_{\max},&i^*\in\Omega_{\rm read}\cup\Omega_{\rm hipp}\\0,&\text{otherwise,}\end{cases}$$
so $r_{\max}\le r_{\rm bound}$ "regardless of $\mathcal M_{\rm hipp}$ or $J^{\rm comp}_{\rm hipp}$".
7. **Overdamped dynamics** (fast-equilibrated Slot-1): the same inequality gives $\frac{d}{dt}\frac12\lVert\phi_{i^*}\rVert^2\le0$ on $\lVert\phi_{i^*}\rVert=r_{\rm bound}$, so the ball is positively invariant.
8. **Underdamped dynamics:** overshoot is "ruled out by initializing within the compact Lyapunov sublevel set $\{\mathcal F_{\rm CH}\le\mathcal F^{\rm lock}_{\rm CH}\}$ satisfying $\lVert\phi^{\rm mem}_i\rVert_2<\sqrt{\mu_{\rm disc}/(2c^2_{\rm mem}w^{\rm mem}_{\max})}$".
9. **Conclusion:** $\epsilon_{\rm mem}\le\epsilon^{\max}_{\rm mem}<\frac12$ preserves §3's saddle-node lock. ∎

### (d) Rigor assessment
- **(ii) is correct, complete, and standard.**
  - Minimizing over $p$ is the Gibbs variational principle (log-sum-exp as the convex conjugate of negative entropy).
  - The bound is the elementary inequality ${\rm lse}\le\max+\ln M/\beta$.
  - The structure and constants ($\beta^{-1}\ln N+\frac1{2}\max\lVert k\rVert^2$) are exactly those of the boundedness lemma for the Ramsauer et al. (2021) modern Hopfield energy, extended by a value term.
  - My random test of (5.8) over 20,000 draws found no violation (minimum margin $+0.040$).
- **(iii): the derivative computation is correct.** It is the standard Lyapunov identity for a dissipative system with a conservative coupling force and a gradient-flow gate. It needs $p$ to be slaved to $p^*(\phi)$ ("continuous re-querying") and the boundary force to enter the matter equation as $J=-g_h\nabla\Phi_{\rm MH}$. Two caveats:
  - *Compactness of sublevel sets is false as stated in logit coordinates.* $E^{\rm comp}_{\rm gate}$ and $\mu_hD_{\rm KL}(\sigma(q_h)\Vert g_{\rm prior})$ stay bounded as $q_e,q_h\to\pm\infty$, and $\sigma(q_h)\Phi_{\rm MH}$ is bounded in $q_h$. So $\widetilde{\mathcal F}$ is not coercive in $(q,q_h)$. Compactness holds only after passing to closed gate coordinates $\tilde w,g_h\in[0,1]$. This is minor: the $g_h$-subproblem is strictly convex with a finite optimum.
  - The proof's phrase "$L_{\rm cort}\ge0$" is not justified ($E_{\rm mc}$ and the cubic $E^{(3)}_{\rm cell}$ can be negative). Only bounded-below plus coercive in $\phi$ is needed, and the quartic Higgs terms supply that.
  - "No limit cycles" follows from the strict decrease, via a LaSalle-type argument, when $\Gamma\succ0$.
- **(iv): equilibrium-level argument is sound for intra-layer and Slot-0 couplings**, by the standard discrete maximum principle for connection Laplacians with orthogonal transports. Gaps:
  1. **Hidden assumption on Slot-1.** The step "Slot-1 residual vanishes identically" holds only if Slot-1 parent nodes carry *no* energy term besides $E^{\perp(P)}_{\rm RG}$: no isotropic mass $\alpha$ (which the hypotheses explicitly allow for interior nodes) and no coarse horizontal Slot-1 strain (Thm 3.7(3) says coarse horizontal links exist for both slots). My toy check (`F_scripts/maxprinciple_slot1.py`) uses one parent and four Higgs children with no boundary force. The claimed bound is then $r_0=1$.
     - $\alpha_{\rm Slot1}=0$: max child norm $=1.000$.
     - $\alpha_{\rm Slot1}=2$: $1.051$.
     - $\alpha_{\rm Slot1}=20$: $1.081$.
     - All three are verified stationary points (gradient $\sim10^{-13}$). So the maximum principle fails as stated once Slot-1 nodes have any other restoring term.
  2. **Underdamped case is conditional.** $\mathcal F^{\rm lock}_{\rm CH}$ is never defined. The existence of a sublevel set that contains the initial state and lies inside $\{\lVert\phi^{\rm mem}\rVert<\sqrt{\mu_{\rm disc}/(2c^2w)}\}$ is assumed, not shown. The fast-equilibrated-Slot-1 assumption in the overdamped case is also extra.
  3. **Inherited scope.** The conclusion only invokes Thm 3.14's lock. That lock is rigorous only on single coordinate planes and for a single link with rank-1 torque. The general-direction condition (3.27) is open (numerically checked on SO(6)). "Unconditionally preserves Section 3's mem lock" therefore inherits a coordinate-plane restriction.
  4. Minor: $\lVert\tanh(\phi^{\rm comp}_i)\rVert\le\sqrt{d_c}$ should be $\sqrt{K_cd_c}$ if $\phi^{\rm comp}_i$ is the full multi-head vector.
  - What "unconditional" legitimately means: independent of bank contents and of drive magnitude, because $\tanh$ saturates. That part is right and is why the 100× spike test passes.

### (e) Numerical evidence (p. 33; Table 12)
- **Setup:** "Controlled verification ($M_{\rm ep}=100$ random items, stored $S_5$ 5-cycle $C_5$, boundary-only $E_{\rm mc}$)" (FP64).
- **Results:**
  - $\nabla\Phi_{\rm MH}$ 4th-order FD error $2.570\times10^{-11}$;
  - global coercivity $\Phi_{\rm MH}(\lVert\phi_Q\rVert\in\{0,1,10,100\})=\{0.883,0.384,40.884,4900.884\}$;
  - strict monotonicity $\max\Delta\mathcal F_{\rm CH}=-5.161\times10^{-5}\le0$;
  - exact needle #37 retrieval (prob $=1.0000$, cos $=0.9991$) at high surprise, vs. $g_h=0.0175$ at low surprise;
  - under a 100× adversarial spike, $\max\epsilon_{\rm mem}=0.0166\ll0.50$ ($C_5$ err $3.47\times10^{-4}$).
- **Sleep replay:** "offline sleep replay using Section 6's Centered R-GEP ($g_h=0$) consolidates an unknown episodic SO(4) rule into slow $U^{\rm base}$, collapsing autonomous MSE from $2.1987\to1.1\times10^{-5}$ ($\lVert U^{\rm base}-U^*\rVert_F=8.97\times10^{-15}$) for clean episodic pruning." Table 12 gives the same figures, rounded.
- **My decoding of the coercivity numbers.** All four values equal $t^2/2-t+0.884$ with $t=\lVert\phi_Q\rVert$ (to within 0.001 at $t=0$). That is the profile along a single ray through a stored unit-norm key with $\gamma_q=1$; it is consistent with $\beta_h\approx12$, since $\Phi_0=0.5+\ln100/\beta_h=0.884$. A 1-D probe at four points illustrates but cannot "verify global coercivity"; the analytic (5.8) does that.
- **Unexplained gap.** $\lVert U^{\rm base}-U^*\rVert_F=8.97\times10^{-15}$ (machine-exact rule recovery) sits beside a residual autonomous MSE of $1.1\times10^{-5}$. The paper does not say what produces the residual MSE (finite relaxation time?).
- The spike test is essentially a test of $\tanh$ saturation, which caps the mem force by construction.

---

## 6. Theorem 5.15 — Higgs Spontaneous Symmetry Breaking and Gibbs-Preserving Anti-Blurring (pp. 33–34; proof B.5 pp. 72–73)

### (a) Statement
Let the multimodal target be $p_{\rm data}(y\mid x)=\sum_{m=1}^K\pi_m\mathcal N(y;u_m,\sigma^2I)$, with distinct modes $u_m\in S^{d-1}$. Work under $E_{\rm pot}(\phi_i)$ with $\lambda_i>\lambda_{\max}(A_i)$ and matched kinetic Langevin noise $\sqrt{2T_{\rm temp}\Gamma_i}\,dW_i$.

**(i)** The off-manifold mean $\phi_i=0$ (where MSE predictors and smooth quasi-convex EBTs blur; Gladstone et al. 2026) is a strict unstable maximum, ${\rm Hess}\,V(0)=-\lambda_iI+A_i\prec0$. Its radial barrier height above the shifted Higgs vacuum at radius $r_*=\sqrt{1-\lambda_{\min}(A_i)/\lambda_i}$ is strictly positive:
$$\Delta E_{\rm blur}=V(0)-V(r_*u_{\min})=\frac{(\lambda_i-\lambda_{\min}(A_i))^2}{4\lambda_i}>0,$$
reducing to $\lambda_i/4$ when $A_i=0$.

**(ii)** For every skew-symmetric gyroscopic coupling $G=-G^T$, the identities $\operatorname{tr}(M^{-1}G)\equiv0$ and $(M^{-1}Gv)^TMv\equiv0$ preserve the exact Gibbs–Boltzmann stationary measure $\pi(\phi,v)\propto\exp(-L/T_{\rm temp})$. The paper concludes this enables "sharp calibrated mode sampling upon rapid quench $T_{\rm temp}\to0$".

### (b) Meaning
- MSE regression returns the conditional mean, which for a symmetric multimodal target lies at the centre, between the modes and off the data manifold ("blur"). A convex or quasi-convex energy has a single minimum, also at the blurred centre.
- The Higgs "Mexican hat" makes the centre an energy maximum, so dynamics roll off it onto a vacuum shell. At temperature $T$ the Boltzmann suppression of the centre relative to the vacuum is $\sim e^{-\Delta E_{\rm blur}/T}$ — my reading of why the barrier height matters.
- Part (ii) says the architecture's skew gyroscopic forces do not distort the sampled distribution.

### (c) How the proof argues (B.5, pp. 72–73)
*(i)*
1. $V(\phi)=\frac{\lambda}4(\lVert\phi\rVert^2-1)^2+\frac12\phi^TA\phi$ gives ${\rm Hess}\,V(\phi)=\lambda(\lVert\phi\rVert^2-1)I+2\lambda\phi\phi^T+A$, so ${\rm Hess}\,V(0)=-\lambda I+A\prec0$ iff $\lambda>\lambda_{\max}(A)$.
2. Along the ray $\phi=ru_{\min}$, with $u_{\min}$ an eigenvector for $\lambda_{\min}(A)$: $V(r)=\frac{\lambda}4(r^2-1)^2+\frac12\lambda_{\min}r^2$. This is minimized at $r_*^2=1-\lambda_{\min}/\lambda$.
3. Then
$$\Delta E=\frac\lambda4-\Big[\frac{\lambda_{\min}^2}{4\lambda}+\frac{\lambda_{\min}}2\Big(1-\frac{\lambda_{\min}}\lambda\Big)\Big]=\frac{(\lambda-\lambda_{\min})^2}{4\lambda}.$$
4. "Hence $\phi_i=0$ is a strict unstable local maximum repelling any perturbed trajectory exponentially toward the shifted Higgs vacuum sphere."

*(ii)*
1. Consider the SDE $d\phi=v\,dt$, $M\,dv=(-\nabla_\phi E-\Gamma v+Gv)\,dt+\sqrt{2T\Gamma}\,dW$, with $G=-G^T$ independent of $v$.
2. On $\pi=Z^{-1}\exp(-(\frac12v^TMv+E)/T)$: $\mathcal L^*_{\rm FP}\pi=\mathcal L^*_{\rm rev}\pi-\nabla_v\cdot(M^{-1}Gv\,\pi)$ and $\mathcal L^*_{\rm rev}\pi=0$.
3. Then $\nabla_v\cdot(M^{-1}Gv\pi)=\operatorname{tr}(M^{-1}G)\pi-\frac1T(M^{-1}Gv)^T(Mv)\pi\equiv0$. The first term vanishes because $M^{-1}$ is symmetric and $G$ skew; the second because $v^TG^Tv=0$.
4. So $\pi$ is stationary for every skew $G$. The paper adds a parenthesis: this velocity-space Lorentz force creates no position-space curl current, which is why bare 1D Kramers escape is not accelerated (Remark 5.16). ∎

### (d) Rigor assessment
- **Both computations are correct and elementary.**
  - (i) is the textbook Ginzburg–Landau / Mexican-hat calculation; it is the same algebra as Thm 3.19's $\lVert\phi^*\rVert=\sqrt{1-c^2\lambda_{\min}/\lambda}$. My multistart check confirms $\Delta E$, including indefinite $A$.
  - The ray minimum is the global minimum of $V$, because $u^TAu\ge\lambda_{\min}$ for unit $u$. So "barrier height" really means "depth of the hilltop above the global minimum", not a saddle barrier.
  - (ii) is the standard fact that magnetic (Lorentz-type, $v$-linear skew) forces do no work and leave the canonical Gibbs measure invariant — the classical **Bohr–van Leeuwen theorem** in Langevin form.
  - The same computation reappears in Thm 6.10(2) (generalized to $(q,U)$) and in the Thm 6.3/6.10 sketches.
- **The theorem does not prove the "anti-blurring of $p_{\rm data}$" it advertises:**
  1. $p_{\rm data}$ and its modes $u_m$, weights $\pi_m$ and width $\sigma$ never enter the proof. The Higgs vacuum is a full sphere of radius $r_*$ (isotropic $A$) or the two points $\pm r_*u_{\min}$ (anisotropic $A$ with simple $\lambda_{\min}$), not the set $\{u_m\}$. The proof's phrase "vacuum sphere" is accurate only for isotropic $A$.
  2. "Sharp calibrated mode sampling upon rapid quench $T_{\rm temp}\to0$" needs $\exp(-E/T)$ to place basin masses $\pi_m$ on wells at $u_m$. No such energy is constructed. As $T\to0$ the Gibbs measure concentrates on the *global* minima, which destroys calibration unless the wells are exactly degenerate (and even then Laplace weights depend on Hessian determinants). The quench also discards the $\sigma^2$ spread.
  3. "Off-manifold mean $=0$" assumes the mixture mean $\sum_m\pi_mu_m$ is the origin (balanced modes). In general it is some other interior point. That is harmless — $0$ is the only interior critical point of $V$ — but unstated.
  4. In the coupled field the origin is a saddle, not a maximum, because the connection Laplacian adds PSD curvature. Instability, which is what matters, needs $\lambda>\lambda_{\min}$ of the coupled Hessian part (cf. Thm 3.19).
- **Verdict:** complete proofs of two standard facts. The modelling claims (calibrated multimodal generation) are interpretation, not theorem.

### (e) Numerical evidence
- The theorem box itself contains none. The supporting run is in Remark 5.16: a 4-mode $S^1$ test with 6,000 chains started at $\phi=0$, giving 0.00–0.08 % blur and 0.65–0.85 % TV calibration error vs. 100 % EBT/MSE blur.
- Table 12 reports the same run as "Anti-blur: 0.00 %–0.07 % blur (0.65 %–0.85 % TV) vs. 100 % EBT/MSE blur" (FP64).
- The abstract restates $\Delta E_{\rm blur}=(\lambda-\lambda_{\min}(A))^2/(4\lambda)$, reducing to $\lambda/4$ at $A=0$.
- My check (`checks_5_3.py` [3]) reproduces $\Delta E_{\rm blur}$ by multistart minimization for $\lambda_{\min}(A)\in\{0.3,0,-0.5\}$.

---

## 7. Remark 5.16 — Velocity-Space Lorentz $Gv$ vs. Barrier-Crossing Acceleration — v1.1 Consensus (p. 34)

### (a) Statement
"Synchronized with Section 6, controlled 4-mode $S^1$ verification (6,000 chains from $\phi=0$) confirms both:
- anti-blurring (0.00 %–0.08 % blur, 0.65 %–0.85 % TV calibration error vs. 100 % off-manifold EBT/MSE blur); *and*
- a crucial physical nuance: bare velocity-space Lorentz precession $Gv$ preserves exact Gibbs weights without accelerating bare 1D Kramers barrier escape (3.04 switches at $g=0$ vs. 2.81 at $g=5.0$, consistent with cyclotron slowing).

Genuine irreversible mixing speedup (Hwang, Hwang-Ma and Sheu 2005; Rey-Bellet and Spiliopoulos 2015) requires either position-space divergence-free circulation or heterogeneous-$\tilde\gamma(z)$ cross-layer siphoning (Section 3)."

### (b) Meaning
- The gyroscopic term $G(U)v$ is not a sampling accelerator; it is a zero-work, measure-preserving term.
- Faster barrier crossing in v1.1 is attributed to two other mechanisms: position-space non-reversible drifts ($\dot\phi=\dots+J_{\rm curl}\nabla E$) and the depth-stratified damping $\tilde\gamma(z)=\gamma(z)/m(z)$ of Thm 3.17 Part B.

### (c)/(d) Support and rigor
- No proof; it is a remark tying together Thm 5.15(ii), Thm 3.17 Part A (asymptotic cyclotron slowing $\Gamma_{\rm slow}\sim\gamma\Omega_0^2/B^2$), Remark 3.18, Thm 6.4 and Remark 6.11.
- The qualitative physics is consistent with known results: in the overdamped regime a magnetic field reduces the effective mobility, $\gamma/(\gamma^2+g^2)$, and slows escape.
- **Overstatements and gaps:**
  1. "requires either … or …" is phrased as a necessity but nothing proves it. Whether velocity-space skew perturbations of underdamped Langevin help is regime-dependent in the literature (cf. Duncan, Nüsken & Pavliotis 2017, who study such perturbations); the paper shows one 1-barrier test, not a general impossibility.
  2. A skew $G$ acting on a 1-D velocity is identically zero. "1D Kramers" must therefore mean a double well along one coordinate embedded in $\ge2$ velocity dimensions; the setup is not given.
  3. 3.04 vs. 2.81 switches are reported with no number of chains, time horizon, temperature, damping or error bars. A 0.23 difference may be within noise.
  4. The 4-mode $S^1$ test needs an energy with four wells on the circle — an anisotropy beyond the isotropic Higgs potential of Thm 5.15 — and that energy is not described.
  5. "100 % EBT/MSE blur" is true by definition for an MSE predictor (it outputs the mean) and is a strawman baseline.
- **Numerical inconsistency:** Table 12 (p. 47) reports "0.00 %–**0.07** % blur" where the remark says "0.00 %–**0.08** %".

### (e) Numbers
6,000 chains; 4 modes on $S^1$; blur 0.00–0.08 %; TV error 0.65–0.85 %; Kramers switches 3.04 ($g=0$) vs. 2.81 ($g=5.0$). §7.2 wall 6 repeats the switch counts.

---

## 8. Remark 5.17 — Honest Open-Domain Language Crossover vs. Transformer++, dLLMs, and ATLAS (p. 34)

### (a) Statement
- **Without $\Omega_{\rm hipp}$:** fixed-capacity 4D-CTF strictly trails dense Attention on uncompressed verbatim recall whenever active incompressible facts exceed
$$K^{\rm cort}_{\rm crit}=\Theta\Big(\min\Big(\frac{S_{\rm bits}}{\log_2\lvert\mathcal V\rvert},\ \frac{L\,d_0\log_2L}{\log_2N}\Big)\Big)$$
(rendered as $\Theta(\min(\frac{S_{\rm bits}}{\log_2}\lvert\mathcal V\rvert,Ld_0\log_2\frac L{\log_2}N))$; the reading above follows the paper's consistent glitch pattern; the alternative literal reading is $Ld_0\log_2(L/\log_2N)$).
- **With $\Omega_{\rm hipp}$:** per-token inference work is $\Theta(N_{\rm cort}d_0d_h\log L+r\,d_0\log N)$.
  - This undercuts dense Attention, EBT, and diffusion LLMs (MDLM, LLaDA, Mercury) for context lengths $N>N_{\rm cross}=\Theta(N_{\rm cort}d_h\log L)$ (sparse $r\ll N$).
  - Dense Attention and sliding-window ATLAS remain latency-optimal on short unstructured Rent-$p=1$ retrieval ($N\lesssim8$k).
  - Practical wall-clock crossover additionally awaits fused small-block ${\rm SO}(d_h)$ Triton kernels (§7, Gate A: $N_{\rm cross}\sim8$k–16k in FLOPs, wall-clock at $N\gtrsim32$k–128k).

### (b) Meaning
An "honest" statement of when 4D-CTF should lose (verbatim recall beyond its fixed state, cf. Prop 5.8 and Jelassi et al. 2024) and when it could win (long contexts, where cortical relaxation cost is independent of $N$ and only sparse episodic lookups scale with $N$).

### (c)/(d) Rigor
- No derivation is given.
- The first term matches Prop 5.8 ($K\log_2\lvert\mathcal V_{\rm val}\rvert\le S_{\rm bits}$). Here $\lvert\mathcal V\rvert$ is printed with the vertex-set symbol, presumably meaning the value alphabet.
- The second term matches Thm 5.9's bisection capacity $Ld_0\log_2L$ divided by $\log_2N$ bits per fact.
- $N_{\rm cross}$ follows from equating $Nd_0$ (attention per token) with $N_{\rm cort}d_0d_h\log L$. The $\log L$ comes from Volume-Matched RG settling, $T_{\rm eq}=O(\log L)$, §6.4.
- **Gaps:**
  - $N_{\rm cort}$ is never defined.
  - The $r\,d_0\log N$ retrieval cost assumes a sparse, indexed episodic lookup. The $\mathcal F_{\rm CH}$ of (5.6) is a *dense* softmax over all $M_{\rm ep}$ items, costing $\Theta(M_{\rm ep}d)$ per query.
  - No language experiments exist anywhere in the paper; Gates C and E list this as future work.

---

## 9. §5.4 — Unnumbered definition of the crown-jewel benchmark E5: NAG-Maze (p. 34)

- **Motivation:** "Isolated benchmarks (1D $S_5$, 2D mazes, unstructured 3-SAT) fail to prove architectural irreplaceability because specialized models dominate each single task (Siems et al. 2025; Jolicoeur-Martineau 2025)."
- **Definition.** NAG-Maze$(L_{\rm train},L_{\rm test},k,N_{\rm stream})$ is:
  - an $L\times L$ grid ($15\times15\to45\times45$ zero-shot extrapolation, fixed $\lvert\theta\rvert=O(1)$);
  - combining walls, directed one-way chiral portals, and edge gauge gates $\sigma_e\in S_k$;
  - the gates are updated online by a causal stream of $N_{\rm stream}\in[32,2048]$ tokens.
- **Queries ask for either:**
  - a valid directed path $\pi:s\to t$ with $\prod_{e\in\pi}\sigma_e=g_{\rm req}$; or
  - frustration certification on conflicting closed loops ($H_C=P_A^TP_B\ne I$).
- **Accompanying claim:** "controlled verification shows $\mathcal R_{\rm curv}=\lVert H_{\rm frust}-I\rVert_F^2=6.0$ even when a single vector probe falls inside $\ker(H_{\rm frust}-I)$ with 0.0 error".

**Checks / remarks:**
- For $H\in{\rm SO}(d)$, $\lVert H-I\rVert_F^2=2(d-\operatorname{tr}H)$.
  - For $H=\rho(\text{3-cycle})\in{\rm SO}(6)$: $\operatorname{tr}H=3$, so $\lVert H-I\rVert^2_F=6$, and $\dim\ker(H-I)=4$. A random single probe has a 4-dimensional blind subspace. The reported 6.0 is therefore consistent with a 3-cycle frustration.
  - Values for other classes: transpositions and double transpositions give 8; 5-cycles give 10.
  - Verified in `checks_5_3.py`.
- $H_C=P_A^TP_B=P_A^{-1}P_B$ is the holonomy of the loop "go along $B$, return along $A$". The product ordering convention for $\prod_{e\in\pi}\sigma_e$ (left vs. right) is not stated; it matters in non-Abelian $S_k$.
- **Under-specification (for implementers):**
  - maze, wall and portal generators;
  - which edges carry gates and how stream tokens address and update them;
  - query distribution and the train/test splits beyond $L$ and $N_{\rm stream}$;
  - values of $k$;
  - metrics;
  - whether "path" means **walk** (NL-complete, solvable by Protocol 1B) or **simple path** (NP-complete even for $S_5$, Thm 5.4(iii)). Table 8's 4D-CTF row lists "NP … simple-path" as an honest wall, which suggests walks.
- **Context:**
  - Benchmarks "E1–E4" are mentioned only in Table 13 ("Gate 1 (Paper 0: E1–E5)") and are **never defined**.
  - The only NAG-Maze runs in the paper are Table 3's two 15×15 cases: SAT with valid length 40 vs. decoys 28/32; UNSAT with an impossible 5-cycle target on an odd-parity maze. Both use Protocol 1B with $K_m=6$.
  - No 45×45, $N_{\rm stream}=2{,}048$ combined E5 run is reported.

---

## 10. Theorem 5.18 — Six-Way Structural Separation on E5 NAG-Maze and Three-Fold TRM Rebuttal (p. 34)

### (a) Statement
**Main claim.**
- Under matched fixed parameter budgets $\lvert\theta\rvert=O(1)$, trained on $L=15$, $N_{\rm stream}=32$ and evaluated at $L=45$, $N_{\rm stream}=2{,}048$:
- the six frontier paradigms of Table 8 each encounter a distinct provable structural bottleneck on NAG-Maze;
- unified 4D-CTF v1.1 resolves these natively.

**TRM rebuttal.**
- Against Tiny Recursive Models (TRM; Jolicoeur-Martineau 2025): $\lvert S_k\rvert=k!$ requires only $\log_2(k!)=\Theta(k\log k)$ state bits, so TRM faces *no* $\Omega(k!)$ state-dimension barrier.
- The true separation is strictly **three-fold**:
  1. multiplicative ${\rm SO}(k+1)$ compositional equivariance, which generates zero-shot closure over all $(k!)^2$ pairs from $O(k)$ generators, vs. an unstructured transition map;
  2. constant-precision $b=O(1)$ $E^{\rm mem}_{\rm disc}$ regeneration over $N=2{,}048$ updates;
  3. Bianchi-conserved holonomy frustration $\mathcal R_{\rm curv}$, immune to single-probe blindspots.

### (b) Meaning
E5 is designed so that each competing paradigm fails at least one ingredient:
- size extrapolation $15\to45$;
- online non-Abelian gate tracking at constant precision;
- loop-frustration (contradiction) detection.

4D-CTF combines translation equivariance (Prop 3.8), Thm 5.2's constant-precision $S_k$ tracking, and Bianchi-conserved curvature (Thm 3.5/Cor 3.6).

### (c) Proof
**None.**
- No proof sketch appears in the main text.
- Appendix B.5 covers only Thm 5.12, Prop 5.13, Thms 5.14–5.15, and the appendix TOC lists no proof of 5.18.
- "Theorem 5.18" is not cited anywhere else in the paper.
- The only support is Table 8's one-line "Provable Structural Bottleneck" entries.

### (d) Rigor assessment — **bare assertion**
Row-by-row status of the claimed bottlenecks:

**Transformer+CoT / RDT**
- "Fails (TC⁰)" and "TC⁰ ⊊ NC¹" are *conditional* on the open conjecture ${\sf TC}^0\ne{\sf NC}^1$. Table 8 prints "TC⁰ ⊊ NC¹" as fact, while §5.1 correctly says "assuming".
- The result also needs log-precision fixed-depth transformers (Merrill–Sabharwal) and Barrington's theorem.
- "Depth $<L_{\rm path}$" is not a known lower bound for attention, which is all-to-all. Reachability (NL-complete) in TC⁰ is again a conditional separation.

**DeltaProduct / Titans**
- "0D fixed state hits $\Omega(L^2)$ cut lower bound storing 2D maze" is an informal counting/communication argument. A constant-size state cannot store $\Theta(L^2)$ wall bits needed for arbitrary later queries.
- This is a separation in **state size**, not architecture. 4D-CTF's state grows as $\Theta(L^2)$ (the lattice is problem-scaled, Table 5 regime B1), whereas "$\lvert\theta\rvert=O(1)$ matched" only matches *parameters*.
- "Needs $b=\Omega(\log N)$" is unproven as a lower bound. Exact transposition reflections $I-(e_a-e_b)(e_a-e_b)^T$ are integer matrices and representable at $O(1)$ bits; Thm 5.2's argument concerns *unquantized noisy* products.

**TRM**
- The "three-fold gap" items are absent *features* of TRM (no SO(k+1) closure, no $E^{\rm mem}_{\rm disc}$ lock, no $\mathcal R_{\rm curv}$), not impossibility results.
- (1) is an inductive-bias/generalization claim. (2) is unproven: "drift" is asserted. (3) is a feature.
- Table 8 credits TRM with extrapolation **"Yes"**, but Table 1 (p. 8) lists TRM size extrapolation as **"Fixed grid"** — a direct inconsistency.

**AKOrN, CTM, EBT/OIM**
- The "Fails" entries for online $S_k$ contradict Table 1, which lists $S_5$ tracking for AKOrN, CTM and EBT as **"Unproven"**.
- "Dense $O(D^2)$ sync matrix breaks translation equivariance": $D$ = CTM neuron count. This is plausible but not proven; it depends on how the maze is input.
- The EBT/OIM "Extrap." cell ("$O(N^2)$ / 0 % QUBO") is not an extrapolation verdict. The 0 % refers to naive QUBO on 3-SAT (Thm 5.7's 0/10).

**4D-CTF**
- The "Yes/Yes/Yes" row is supported only componentwise:
  - extrapolation: Prop 3.8, Thm 5.6's 45×45 serpentine maze without gauge gates;
  - online $S_k$: Thm 5.2's 2,048-token chain;
  - loops: Table 3's 15×15 NAG-Maze SAT/UNSAT, Thm 5.7(ii).
- No integrated E5 run exists.
- "Trained on $L=15$" is not demonstrated for 4D-CTF: Protocol 1B is constructive, and §6's learned-WRITE results are on $S_5$ chains.

**Empirical status**
- No baseline was run on E5. Table 13's Gate 1 lists "Multi-Path E5 NAG-Maze outperforming Transformer++, DeltaProduct, TRM, AKOrN, CTM, and EBT at matched FLOPs" as a *future falsification criterion*. Note it matches **FLOPs**, not $\lvert\theta\rvert=O(1)$.

**Minor**
- "matched $\lvert\theta\rvert=O(1)$" is vacuous as a matching criterion.
- "$b=O(1)$ over $N=2{,}048$" mixes asymptotic and finite statements.

**Correct and honest parts**
- $\log_2(k!)=\Theta(k\log k)$ (Stirling) and the retraction of an $\Omega(k!)$ barrier are correct and to the paper's credit.
- $S_k$ has $O(k)$ generators (adjacent transpositions).
- There are $(k!)^2$ ordered pairs.

### (e) Numerical evidence
None for the separation itself. The E5-definition claim $\mathcal R_{\rm curv}=6.0$ with single-probe 0.0 error is in §9 above.

---

## 11. Table 8 — reproduced in full (pp. 34–35)

**Caption:** "Table 8: Six-way structural separation on E5 NAG-Maze ($15\to45$, $S_k$, $N=2{,}048$) under fixed parameters $\lvert\theta\rvert=O(1)$."

| Architecture | Extrap. 15 → 45 | Online $S_k$ ($b=O(1)$) | Loop $\mathcal R_{\rm curv}$ | Provable Structural Bottleneck on E5 |
|---|---|---|---|---|
| Transformer+CoT / RDT (Geiping et al., 2025) | Fails w/o $O(L^2)$ CoT | Fails (TC⁰) | No | Depth $<L_{\rm path}$, ${\sf TC}^0\subsetneq{\sf NC}^1$, $O(N^2)$ CoT blowup. |
| DeltaProduct / Titans (Siems et al., 2025; Behrouz, Zhong and Mirrokni, 2025) | Fails | Needs $b=\Omega(\log N)$ | No | 0D fixed state hits $\Omega(L^2)$ cut lower bound storing 2D maze. |
| TRM (Jolicoeur-Martineau, 2025) | Yes | Fails (drift) | No | Three-fold gap: lacks ${\rm SO}(k+1)$ closure, $E^{\rm mem}_{\rm disc}$ lock, & $\mathcal R_{\rm curv}$. |
| AKOrN (Miyato et al., 2025) | Partial | Fails (static $J_{ij}$) | Pairwise | Static $J_{ij}$, no dynamic mem writing, no 2nd-order chiral waves. |
| CTM (Darlow et al., 2025) | Fails | Fails | No | Dense $O(D^2)$ sync matrix breaks translation equivariance (15 → 45). |
| EBT / OIM (Sikhakollu et al., 2024; Gladstone et al., 2026) | $O(N^2)$ / 0% QUBO | Fails | $\mathbb Z_2$ only | EBT $O(N^2)$ + blur; OIM undirected, no non-Abelian SO($d$). |
| **4D-CTF v1.1 (Unified)** | **Yes** | **Yes** | **Yes** | Honest walls: Rent-$p=1$ $T=\Omega(N^{1/3})$, NP 3-SAT/simple-path, $\Omega_{\rm hipp}$ recall. |

**Cross-check with Table 1 (p. 8, same baselines):**

| Baseline | Table 1 says | Table 8 says | Consistent? |
|---|---|---|---|
| TRM size extrapolation | "Fixed grid" | "Yes" | **No** |
| TRM $S_5$ tracking | "No group eqv." | "Fails (drift)" | ≈ |
| AKOrN $S_5$ tracking | "Unproven" | "Fails (static $J_{ij}$)" | **No** (upgraded to failure) |
| CTM $S_5$ tracking | "Unproven" | "Fails" | **No** |
| EBT $S_5$ tracking | "Unproven" | "Fails" | **No** |
| DeltaProduct $S_5$ | "Yes ($b=\Omega(\log N)$)" | "Needs $b=\Omega(\log N)$" | yes |
| DeltaProduct size extrap. | "None" | "Fails" | yes |
| CTM size extrap. | "Limited" | "Fails" | ≈ |
| AKOrN size extrap. | "Local Conv" | "Partial" | ≈ |
| ATLAS | present in Table 1 | absent from Table 8 | — |

**Honest-wall cross-references for the 4D-CTF row:**
- $T=\Omega(N^{1/3})$: Thm 5.10 / Table 7, §7.2 wall 5.
- NP 3-SAT/simple-path: Thm 5.4(iii), Thm 5.7, §7.2 wall 3.
- $\Omega_{\rm hipp}$ recall: Prop 5.8, Remark 5.17.

---

## 12. Key equations (collected, with symbols)

1. **Dyck lower bound:** $\#\text{states}\ge k^D\Rightarrow S\ge D\log_2k$.
2. **Covering bound:** $N_\varepsilon({\rm SO}(d))\le(C_d/\varepsilon)^{\binom d2}=2^{O(bd^2)}$, $\varepsilon=2^{-b}$, giving $D\le O(bd^2/\log k)$.
3. **Stack invariant:** ribbon $(v_0..v_{D_{\rm cort}-1})$ ∥ external LIFO = exact open-bracket stack.
   - PUSH: spill $v_{D-1}$; $v_\ell\leftarrow v_{\ell-1}$; $v_0\leftarrow j$.
   - POP: check $v_0=j$; $v_\ell\leftarrow v_{\ell+1}$; refill $v_{D-1}$.
4. **HRR:** $\Phi=\sum_mr_m\circledast f_m$; $\hat f_q=\Phi\circledast r_q^{-1}=f_q+\sum_{m\ne q}r_m\circledast r_q^{-1}\circledast f_m$. Crosstalk variance $(M-1)/d$; $P_{\rm swap}\le e^{-cd/(M-1)}$; $M_{\rm cell}=O(d/\log(M/\delta))$.
5. **Coarse routing:** $\Phi^z_B=M_{\rm act}^{-1/2}\sum k_m$; $P_{\rm err}\le e^{-c_0d_z/M_{\rm act}}$; $M_{\rm active}(z)\le c_{\rm JL}d_z/\log(N_{\rm ent}/\delta)$, $d_z=d_02^z$.
6. **GFRB update:** $U\leftarrow U\,R(\hat a,\hat b,\pi)$, with $\hat a=(e_a-e_b)/\sqrt2$, $\hat b=e_{M+1}$, followed by $E^{\rm mem}_{\rm disc}$ regeneration.
7. **Free energy and Hopfield term:** (5.5) $\mathcal F_{\rm CH}$; (5.6) $E_{\rm hipp}$; $\Phi_0=\frac1{2\gamma_q}\max\lVert k\rVert^2+\frac{\ln M_{\rm ep}}{\beta_h}$; $g_{\rm prior}=\sigma(\beta_{\rm surp}(\mathcal S_{\rm cort}-\tau_{\rm ret}))$; $\mathcal S_{\rm cort}=w_{\rm obs}\mathcal R_{\rm obs}+w_{\rm curv}\mathcal R_{\rm curv}$.
8. **Hopfield marginal:** $s_\ell=\langle\phi_Q,k_\ell\rangle-\frac{\alpha_h}2\lVert\phi_V-v_\ell\rVert^2$; $p^*={\rm softmax}(\beta_hs)$; $\Phi_{\rm MH}=\frac{\gamma_q}2\lVert\phi_Q\rVert^2-\beta_h^{-1}\ln\sum e^{\beta_hs_\ell}+\Phi_0$; bound (5.8).
9. **Boundary force and gate:** $J^{\rm comp}_{\rm hipp}=g_h(\bar k-\gamma_q\phi_Q,\ \alpha_h(\bar v-\phi_V))$; $\dot q_h=-\eta_h\partial_{q_h}\mathcal F_{\rm CH}$. My derived gate equilibrium: ${\rm logit}\,g_h^*={\rm logit}\,g_{\rm prior}-\Phi_{\rm MH}/\mu_h$.
10. **Lyapunov law:** $\dot{\mathcal F}_{\rm CH}=-\sum v^T\Gamma v-\eta_q\lVert\nabla_qE\rVert^2-\eta_U\lVert{\rm grad}_UE\rVert_F^2-\eta_h(\partial_{q_h}\mathcal F)^2\le0$.
11. **Cross-sector coupling:** (5.7) $E_{\rm mc}=-\sum_{i\in\Omega_{\rm read}\cup\Omega_{\rm hipp}}\gamma_{\rm mc}\langle\phi^{\rm mem}_i,W_{\rm mc}\tanh\phi^{\rm comp}_i\rangle$; $V_{\rm mem}=\frac{\lambda_{\rm mem}}4(\lVert\phi\rVert^2-r_0^2)^2$.
12. **Lock bound:** $F_{\max}=\gamma_{\rm mc}\lVert W_{\rm mc}\rVert_{\rm op}\sqrt{d_c}$; $\lambda_{\rm mem}r_{\rm bound}(r_{\rm bound}^2-r_0^2)=F_{\max}$; $\epsilon^{\max}_{\rm mem}=c^2_{\rm mem}w^{\rm mem}_{\max}r^2_{\rm bound}/\mu_{\rm disc}<\frac12$; underdamped threshold $\lVert\phi^{\rm mem}\rVert<\sqrt{\mu_{\rm disc}/(2c^2_{\rm mem}w^{\rm mem}_{\max})}$.
13. **Higgs anti-blur:** $V=\frac\lambda4(\lVert\phi\rVert^2-1)^2+\frac12\phi^TA\phi$; ${\rm Hess}V=\lambda(\lVert\phi\rVert^2-1)I+2\lambda\phi\phi^T+A$; $r_*=\sqrt{1-\lambda_{\min}(A)/\lambda}$; $\Delta E_{\rm blur}=(\lambda-\lambda_{\min}(A))^2/(4\lambda)$.
14. **Gyroscopic Langevin and Gibbs invariance:** $d\phi=v\,dt$, $M\,dv=(-\nabla E-\Gamma v+Gv)dt+\sqrt{2T\Gamma}dW$; $\pi\propto e^{-(\frac12v^TMv+E)/T}$; $\nabla_v\cdot(M^{-1}Gv\pi)=\operatorname{tr}(M^{-1}G)\pi-\frac1T(M^{-1}Gv)^TMv\,\pi=0$.
15. **Language crossover:** $K^{\rm cort}_{\rm crit}$ as in §8; per-token work $\Theta(N_{\rm cort}d_0d_h\log L+rd_0\log N)$; $N_{\rm cross}=\Theta(N_{\rm cort}d_h\log L)$.
16. **NAG-Maze:** $\prod_{e\in\pi}\sigma_e=g_{\rm req}$; $H_C=P_A^TP_B$; $\mathcal R_{\rm curv}=\lVert H-I\rVert_F^2=2(d-\operatorname{tr}H)$; $\log_2k!=\Theta(k\log k)$.

---

## 13. Independent numerical checks (my scripts, FP64 NumPy)

Scripts are in `../reader-scripts/F_scripts/`.

**`checks_5_3.py`:**

| # | Check | Result |
|---|---|---|
| 1 | HRR, $M=10$, one-shot retrieval | swap error 62.9 % ($d=16$), 46.2 % (32), 22.4 % (64), 5.7 % (128). Paper: 59.7 % / 4.6 %. |
| 2 | $\Phi_{\rm MH}$ coercivity values | Reproduced exactly by $t^2/2-t+0.884$. Random test of (5.8): min margin $+0.040>0$. Gate equilibrium formula confirmed ($g^*=0.00779\le g_{\rm prior}$). |
| 3 | $\Delta E_{\rm blur}$ | Matches the formula for $A$ with $\lambda_{\min}=0.3$, $0$ and $-0.5$. |
| 4 | Gibbs identities | $\operatorname{tr}(M^{-1}G)\approx-3\times10^{-18}$; $(M^{-1}Gv)^TMv\approx-3\times10^{-16}$. |
| 5 | $\lVert\rho(\sigma)-I\rVert_F^2$ in SO(6) | transposition 8, 3-cycle **6**, double transposition 8, 5-cycle 10. $\dim\ker(H-I)=4$ for the 3-cycle. |
| 6 | GFRB in SO(11), 250 transpositions, ±8° angle jitter | 100/100 with idealized regeneration; 72/100 without; 0/100 with additional axis noise 0.05. |
| 7 | Coarse-summary routing | 69.7 % ($d_z=8$, $M=16$), 97.7 % (128, 16), 92.5 % (128, 32). Paper: 66.8 / 97.0 / 92.0. |
| 8 | $r_{\rm bound}$ | Unique positive root confirmed. |

**`maxprinciple_slot1.py`:** the Slot-1 counterexample to the maximum-principle step of Thm 5.14(iv), as soon as Slot-1 parents carry an isotropic mass. Max child norm 1.000 / 1.051 / 1.081 vs. claimed bound 1.0, for $\alpha_{\rm Slot1}=0/2/20$.

---

## 14. Concerns (ranked)

1. **[critical] Theorem 5.18 has no proof anywhere.**
   - Its "provable structural bottlenecks" are one-line assertions in Table 8.
   - One rests on an open conjecture stated as fact (${\sf TC}^0\subsetneq{\sf NC}^1$).
   - Several are feature-absence statements rather than lower bounds (TRM, AKOrN, CTM).
   - The DeltaProduct entries are a state-size counting argument that compares a problem-scaled 4D-CTF state against a fixed recurrent state, plus an unproven $b=\Omega(\log N)$.
   - No baseline experiment exists: Gate 1 lists the E5 comparison as future work, at matched FLOPs rather than matched $\lvert\theta\rvert$.
   - No integrated E5 run of 4D-CTF exists.
2. **[major] Table 8 contradicts Table 1.**
   - TRM extrapolation: "Yes" vs. "Fixed grid".
   - AKOrN, CTM and EBT $S_5$ tracking: "Fails" vs. "Unproven".
3. **[major] Thm 5.15 does not connect $p_{\rm data}$ to the energy.**
   - The vacuum is a sphere or two points, not the modes $u_m$.
   - "Calibrated mode sampling upon quench $T\to0$" is unproven, and as stated conflicts with $T\to0$ concentration on global minima.
   - "Mean = 0" presumes balanced modes.
   - The math in (i) and (ii) itself is correct but standard: Mexican hat; Bohr–van Leeuwen.
4. **[major] Thm 5.14(iv) "unconditional" is overstated.**
   - Hidden assumption that Slot-1 parents have no mass or horizontal strain; my toy counterexample breaks the bound by 5–8 %.
   - The underdamped case depends on an undefined $\mathcal F^{\rm lock}_{\rm CH}$.
   - The lock it preserves (Thm 3.14) is rigorous only on coordinate planes, with (3.27) open.
5. **[major] Thm 5.12(iii): the field realization is not derived.**
   - The proof is an abstract shift-register/PDA algorithm; exact chiral-gate shifts are asserted.
   - The unbounded-depth claim relies on an idealized external LIFO not modelled by $\mathcal F_{\rm CH}$ (read-only during RELAX, comp-only coupling, finite $M_{\rm ep}$, no LIFO addressing).
   - Gate 2 still lists "Dyck spill via $\mathcal F_{\rm CH}$" as future.
6. **[major] Prop 5.13's GFRB "theorem" is a tautology plus an unfair comparison.**
   - Orthogonal localist slots have zero crosstalk by construction.
   - Storage is $O(M^2)$ entries vs. HRR's $O(M\log(M/\delta))$.
   - 10 entities need SO(11), outside the locked $d_m\in\{4,6,8\}$ (a tension Thm 5.2's $d_m=k+1$ already has).
   - The QA task and the HRR swap protocol are unspecified; the HRR numbers match a one-shot static-crosstalk model (my check), so the "250 swaps" do not seem to drive the baseline's errors.
7. **[major] The E5 benchmark is under-specified for implementation.**
   - Missing: generators, gate-update protocol, queries, metrics, $k$, walk vs. simple path, product-order convention.
   - E1–E4 are never defined.
8. **[minor] Thm 5.14(iii) compactness fails in logit coordinates.** "Compact sublevel sets" is false in $(q_e,q_h)$, where the gate energies are bounded, and "$L_{\rm cort}\ge0$" is unjustified.
9. **[minor] Remark 5.16 overreaches.** The necessity claim is not proved; the 3.04 vs. 2.81 switch counts lack setup and error bars; a "1D" skew $G$ is identically zero.
10. **[minor] Remark 5.17 gaps.** $K^{\rm cort}_{\rm crit}$ is garbled and not derived; $N_{\rm cort}$ is undefined; the $rd_0\log N$ retrieval assumes a sparse index that dense $\mathcal F_{\rm CH}$ does not have.
11. **[minor] Blur figures disagree.** Remark 5.16 says 0.00–0.08 %; Table 12 says 0.00–0.07 %.
12. **[minor] Sleep-replay figures sit uneasily together.** $\lVert U^{\rm base}-U^*\rVert_F=8.97\times10^{-15}$ alongside residual MSE $1.1\times10^{-5}$ is unexplained.
13. **[minor] Thm 5.12 (ii)/(iii) wording.** The covering-number constant hides $\log d$; the cited transformer results are constructions, not lower bounds.
14. **[minor] Proof slips.** B.4's union bound says "iff" where only "if" holds; Prop 5.13's proof mixes the exact and approximate HRR inverse and calls sub-exponential crosstalk "sub-Gaussian".
15. **[minor] Unused or undefined objects.** $\Omega_{\rm buf}$ is defined but unused; $\mathcal R_{\rm obs}$ and $\mathcal R_{\rm curv}$ are never given formulas (only the $\lVert H-I\rVert_F^2$ instance); $\bar k,\bar v$ are undefined; $\lvert\mathcal V\rvert$ in Remark 5.17 is ambiguous (vertex set vs. value alphabet).
16. **[cosmetic] Rendering glitches** (§0 list) and **notation overloads**:
   - $v_\ell$ = ribbon cell / episodic value / ($v_i$ velocity);
   - $\pi$ = path / Gibbs density / mixture weights $\pi_m$;
   - $M$ = number of bindings / mass matrix / $M_{\rm ep}$;
   - $D$ = Dyck depth / CTM neuron count;
   - $g$ = gyro strength (Rem. 5.16) / group element $g_{\rm req}$ / gate $g_h$;
   - $L$ = lattice side / Lyapunov functional;
   - $k$ = Dyck alphabet / $S_k$ / keys $k_\ell$;
   - $K$ = number of modes / head counts.

---

## 15. Notation glossary (this range)

| Symbol | Meaning |
|---|---|
| $\Omega_{\rm syn},\Omega_{\rm ent},\Omega_{\rm buf},\Omega_{\rm hipp}$ | Four functional atlas zones on surface $z=0$: syntax stack ribbon, entity slots, context buffer, hippocampal Q/V port |
| $\Omega_{\rm read}$ | Surface boundary read-out ports ($\subset\mathcal V_0$) |
| Dyck-$k$, Dyck-$(k,D)$ | Balanced brackets with $k$ bracket types; bounded-depth-$D$ version (regular) |
| $D$, $D_{\rm cort}$ | Nesting depth; number of cortical ribbon cells |
| $v_0,\dots,v_{D_{\rm cort}-1}$ | Ribbon cells ($v_0$ = top of stack) |
| $B^+_{d_m}$ | Signed permutation matrices of det $+1$ (discrete mem alphabet) |
| $\kappa_{ij}$ | Chiral gyroscopic flux (antisymmetric), used here as directional shift gates |
| $\mathcal R_{\rm obs},\mathcal R_{\rm curv},\mathcal R_{\rm dyn}$ | READ residual channels (observation fit, curvature frustration, stationarity) |
| $b$, $\lvert\theta\rvert$, $S_{\rm bits}$ | Bits per continuous coordinate; parameter count; total state bits (Def 5.1) |
| $F_2$ | Free group on two generators |
| $C$, $C_d$, $\varepsilon$ | Covering constant; resolution $2^{-b}$ |
| $M$, $r_m$, $f_m$, $\circledast$ | Number of bindings; role and filler vectors; circular convolution |
| $M_{\rm cell}$, $\delta$ | Zero-swap HRR capacity; failure probability |
| GFRB | Gauge-Fiber Role-Filler Binding |
| $N_{\rm ent}$, $M_{\rm active}(z)$, $c_{\rm JL}$ | Number of entities; active keys per level-$z$ subtree; concentration constant |
| $d_0$, $d_z=d_02^z$, $d_h$ | Base width; MH-FatRG width at level $z$; head dim |
| $\mathcal M_{\rm hipp}=\{(k_\ell,v_\ell)\}$, $M_{\rm ep}$ | Episodic key-value bank; its size |
| $\phi^{\rm hipp}_Q\in\mathbb R^{d_q}$, $\phi^{\rm hipp}_V\in\mathbb R^{d_v}$ | Query/value subspaces of boundary comp fiber |
| $\mathcal F_{\rm CH}$, $\widetilde{\mathcal F}_{\rm CH}$ | Cortical–hippocampal free energy; version with $p$ minimized out |
| $L_{\rm cort}$ | v1.0 Lyapunov functional $K+E$ |
| $p\in\Delta^{M_{\rm ep}-1}$, $p^*$ | Retrieval distribution; softmax optimum |
| $g_h=\sigma(q_h)$, $\eta_h$ | Hippocampal gate and its logit; gate relaxation rate |
| $g_{\rm prior}$, $\beta_{\rm surp}$, $\tau_{\rm ret}$, $\mathcal S_{\rm cort}$, $w_{\rm obs},w_{\rm curv}$ | Surprise-driven prior gate and its gain, threshold, surprise signal, weights |
| $\gamma_q,\alpha_h,\beta_h,\mu_h$ | Query confinement, value attraction, inverse retrieval temperature, gate-prior strength |
| $\Phi_0$ | Non-negativity offset $\frac1{2\gamma_q}\max\lVert k\rVert^2+\ln M_{\rm ep}/\beta_h$ |
| $\Phi_{\rm MH}$ | Modern-Hopfield marginal potential $\min_pE_{\rm hipp}$ |
| $s_\ell$ | Episode score $\langle\phi_Q,k_\ell\rangle-\frac{\alpha_h}2\lVert\phi_V-v_\ell\rVert^2$ |
| $J^{\rm comp}_{\rm hipp}$, $\bar k,\bar v$ | Boundary Hopfield force; posterior-mean key and value |
| $E_{\rm mc}$, $\gamma_{\rm mc}$, $W_{\rm mc}$ | Boundary-only mem↔comp read-out coupling, gain, matrix |
| $V_{\rm mem}$, $\lambda_{\rm mem}$, $r_0$, $\alpha^{\rm mem}(z)$ | Radial mem Higgs, its stiffness and radius; isotropic mem mass |
| $F_{\max}$, $r_{\rm bound}$ | Max boundary force on mem; max-principle radius |
| $\epsilon_{\rm mem}$, $\epsilon^{\max}_{\rm mem}$ | Matter/crystal torque ratio (3.25); its worst case |
| $c_{\rm mem}$, $w^{\rm mem}_{\max}$, $\mu_{\rm disc}$ | mem coupling constant, max conductance, crystal strength |
| $E^{\parallel,{\rm mem}}_s$, $E^{\perp,(0)}_{\rm RG}$, Slot-0/1, $\varepsilon_c$ | Horizontal strain; MH-FatRG scaling-slot strain; slots; Haar signs |
| $U^{\rm base}$, $U^*$ | Slow template; ground-truth episodic SO(4) rule |
| $p_{\rm data}$, $\pi_m$, $u_m\in S^{d-1}$, $\sigma$, $K$ | Target mixture, weights, modes, width, number of modes |
| $\lambda_i$, $A_i$, $u_{\min}$, $r_*$ | Higgs stiffness, quadratic mass matrix, min eigenvector, shifted vacuum radius |
| $\Delta E_{\rm blur}$ | Hilltop-to-vacuum energy drop |
| $T_{\rm temp}$, $\Gamma$, $M$, $G$, $W$ | Temperature, damping, mass, skew gyroscopic matrix, Wiener process |
| $\pi(\phi,v)$ | Gibbs–Boltzmann density $\propto e^{-L/T}$ |
| $g$ (Rem. 5.16) | Gyroscopic strength in the Kramers test |
| $\tilde\gamma(z)$ | Mass-normalized damping $\gamma(z)/m(z)$ |
| $K^{\rm cort}_{\rm crit}$, $N_{\rm cort}$, $r$, $N_{\rm cross}$ | Recall ceiling; cortical size (undefined); retrieved items; FLOP crossover length |
| NAG-Maze$(L_{\rm train},L_{\rm test},k,N_{\rm stream})$ | E5 benchmark |
| $\sigma_e\in S_k$, $g_{\rm req}$ | Edge gauge gates; required path product |
| $H_C=P_A^TP_B$, $H_{\rm frust}$ | Loop holonomy of two paths; a frustrated holonomy |
| $L_{\rm path}$ | Path length |
| TRM, AKOrN, CTM, EBT, OIM, RDT | Baseline paradigms (Table 8) |

---

## 16. Cross-references

- **§3:**
  - Def 3.3 and (3.5)–(3.13), Table 2 (sectors, $E_{\rm mc}$ already restricted to $\Omega_{\rm read}\cup\Omega_{\rm hipp}$ on p. 11);
  - Thm 3.4 (zero work $v^TGv=0$, Lyapunov law) → 5.14(iii), 5.15(ii);
  - Thm 3.5 / Cor 3.6 (Bianchi) → 5.18(3);
  - Thm 3.7 (Slot-0/1) → 5.14(iv);
  - Prop 3.8 (translation equivariance, $15\times15\to L\times L$) → E5;
  - Lemma 3.12, Thm 3.14 ($\epsilon_{\rm mem}<\frac12$; (3.27) open), (3.28), Thm 3.15 → Prop 5.13 GFRB, 5.14(iv);
  - Prop 3.16 (chiral group-velocity asymmetry) → 5.12(iii) chiral shift gates;
  - Thm 3.17 / Rem 3.18 (cyclotron slowing, $\tilde\gamma(z)$ siphoning) → Rem 5.16;
  - Thm 3.19 (same Higgs-radius algebra) → 5.15(i);
  - Thm 3.21 (interior isotropy) → 5.14.
- **§4:** Thm 4.3, Table 3 (only NAG-Maze runs, 15×15 SAT/UNSAT, $K_m=6$), Prop 4.4.
- **§5.1–5.2:**
  - Def 5.1 ($S_{\rm bits}$);
  - Thm 5.2 (SO(k+1), $b=O(1)$, $N=2{,}048$) → Prop 5.13 proof, Thm 5.18 (1)–(2);
  - Thm 5.4 / Table 6 → Table 8 walls;
  - Thm 5.6 (45×45 maze) → E5;
  - Thm 5.7 (3-SAT, 0/10 QUBO) → EBT/OIM row;
  - Prop 5.8 → Rem 5.17;
  - Thm 5.9 / 5.10, Table 7, B.4 JL argument → Prop 5.13 routing, $T=\Omega(N^{1/3})$.
- **§6:**
  - Thm 6.3 (Centered R-GEP; sleep replay);
  - Thm 6.4 (Hopf suppression);
  - Thm 6.10(2) (Gibbs invariance with $(q,U)$ noise; generalizes 5.15(ii));
  - Rem 6.11 (same $Gv$ vs. Kramers point);
  - §6.4 Volume-Matched RG $O(\log L)$ → Rem 5.17.
- **§7:**
  - Table 12 rows "5 (Thm 5.12, Prop 5.13)" and "5 (Thms 5.14, 5.15)";
  - §7.2 walls 2 (Dyck/finite precision), 3, 5, 6;
  - §7.3 Gates A (crossover kernels), C (open-domain WRITE), D (atlas emergence), E (token decoding);
  - Table 13 Gate 1 (E5 head-to-head is future), Gate 2 (0 % swap QA, Dyck spill via $\mathcal F_{\rm CH}$, 0 % blur vs. EBT — future at scale).
- **§2 / Table 1:** four-way separation thesis (§2.7); Table 1 inconsistencies with Table 8; §2.1 (Jelassi; Yao et al. on Dyck$_{k,D}$); §2.5 (EBT blur, TRM).
- **Abstract (p. 1):** "0.0 % swap error over 250 noisy swaps", "$\epsilon_{\rm mem}<\frac12$ under 100× episodic drive spikes", $\Delta E_{\rm blur}$ formula — consistent with §5.3.
