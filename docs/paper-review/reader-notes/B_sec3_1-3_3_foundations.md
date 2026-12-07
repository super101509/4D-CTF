> **Caveat (added after the second review round).** This is a first-pass reader note produced while reading the paper. Its summaries of the paper are the most detailed in this folder, but its *concerns* were later checked adversarially: where they differ, `../verdicts-en.md` and §7 of `../../paper-notes-zh.md` take precedence (of the 37 major concerns, 27 were confirmed and 10 partially confirmed in a corrected or narrower form; none were refuted; even confirmed verdicts sometimes adjust the wording). Script paths now point to `../reader-scripts/`; other scratch paths from the original session were removed.

# Reader B — §3.1–3.3 Foundations (main text pp. 8–14; proofs App. A.1–A.5, pp. 54–57)

Paper: *Four-Dimensional Cortical Tensor Fields (4D-CTF v1.1)*. Scope of this file: Definition 3.1, Proposition 3.2,
Definition 3.3, the Lyapunov functional (3.4)–(3.10) plus the unnumbered clause and read-out couplings, Table 2, the
unified equations of motion (3.11)–(3.13) and operational schedule, Theorem 3.4, the gauge-invariance paragraph opening
§3.3, Theorem 3.5, Corollary 3.6, the MH-FatRG bridge paragraph, Theorem 3.7, Proposition 3.8, Theorem 3.9 and Remark 3.10.
§3.4 starts mid-page 14 (Theorem 3.11 onward) and belongs to the next reader.

Conventions used below: "the paper claims" = faithful restatement; **Assessment** = my own judgement;
**[verified]** = I re-derived or re-computed it (scripts in `../reader-scripts/verifB/`).

---------------------------------------------------------------------------------------------------------------------

## 0. Rendering glitches (cosmetic, listed once)

* Every numbered list in a theorem box starts with an empty item "1." and every bullet list with an empty bullet; the
  real content starts at "2." (Prop 3.2, Thm 3.4, Cor 3.6, Thm 3.7) — numbering below follows the paper's printed
  numbers (so "Thm 3.7(2)" is the first real item).
* Eq. (3.6) overflows the page on both sides: the leading "E" and the closing parenthesis of the last term are cut, and
  the label "(3.6)" is printed over the term $E_{\rm cell}^{(3)}(\phi^{\rm comp})$. The full sum is reconstructed in §3.3.
* (3.3): the label overlaps the exponent ("$K_c(3.3)$"). (3.19): the label overlaps the formula.
* (3.18): the argument $(\phi_P^{(0)}-U^{(0)}_{P,c}\phi_c)$ is typeset *inside* the superscript of $(U^{(0)}_{P,c})^{T}$.
* §3.3 opening: "$g_{i(\phi_i-U_{ij}\phi_j)}$" should read $g_i(\phi_i-U_{ij}\phi_j)$. (3.11): "$J_{i(t)}$" means $J_i(t)$.
  (3.10): "$\mu_{w(z_e)}$" means $\mu_w(z_e)$.
* Thm 3.9: "$\kappa_{i,i-a\hat\mu}=-\kappa_{i,i+a\hat\mu}=\tilde\kappa_\mu\frac{x}{2a}$" — the factor $x$ is a typo
  (App. A.5 uses $\tilde\kappa_\mu/(2a)$); see §4.7.

---------------------------------------------------------------------------------------------------------------------

## 1. Orientation: what §3.1–3.3 builds

§3 claims to put the whole architecture inside "a single scalar Lyapunov functional on a multiscale 3D cellular complex
equipped with a three-sector multi-head product-group fiber bundle". The ingredients in my range:

1. **Space** = a dyadic image pyramid ("$b_{\rm rg}=2$": renormalisation-group blocking factor 2) built over an
   $X_0\times Y_0$ base grid. Its "3D" is **2 spatial grid directions + 1 scale direction $z$**; the "+1D" is continuous
   deliberation time $t$ (Introduction p.4: "a fourth autonomous deliberation dimension $t$"). It is *not* three physical
   space dimensions — important when reading "3+1D minimality" (Cor 3.6(4)) and the continuum limit (Thm 3.9 / Rem 3.10).
2. **Fibre** at each vertex: $\mathbb R^{d_z}$ split into three orthogonal sectors — `sig` (signal/waveguide), `mem`
   (discrete group memory), `comp` (continuous reasoning) — each a stack of small heads with their own $SO(d_h)$ gauge group.
3. **Fields**: matter $\phi_i\in\mathbb R^{d_z}$, velocity $v_i=\dot\phi_i$, per-edge per-sector gate logits $q_e^{(s)}$
   (→ conductances $w_e^{(s)}$), per-edge block-diagonal orthogonal connections $U_{ij}$.
4. **Energy** $L=K(v)+E(\phi,w,U)$ with ten locked potential terms; **dynamics** = damped second-order matter equation with
   a skew "gyroscopic" force + first-order gradient flows for gates and connections (on $SO$).
5. **Structural theorems**: bounded degree/log diameter/spectral bound (Prop 3.2), zero-work gyroscopic coupling and
   monotone Lyapunov decay (Thm 3.4), discrete non-Abelian Bianchi identity on every 3-cell (Thm 3.5, Cor 3.6), a
   two-slot ("scaling + Haar wavelet") inter-layer coupling that keeps the constant mode exactly massless while head
   count doubles per layer (Thm 3.7), weight-tied scale-invariant parameterisation (Prop 3.8), and a formal continuum limit
   of the matter equation that is a tilted (chiral) wave equation (Thm 3.9), with the caveat that the pyramid itself is
   hyperbolic, not Euclidean (Rem 3.10).

---------------------------------------------------------------------------------------------------------------------

## 2. §3.1 Multiscale $b_{\rm rg}=2$ cellular complex (p. 8–9)

### 2.1 Definition 3.1 (Multiscale $b_{\rm rg}=2$ Cellular Complex $\mathcal K$) — p. 8–9

**(a) Restatement.** Base layer $z=0$ is an $X_0\times Y_0$ grid; $L:=\max(X_0,Y_0)$, $N:=X_0Y_0$,
$Z:=\lceil\log_2 L\rceil+1$ layers ($z=0,\dots,Z-1$). $\mathcal K=(\mathcal V,\mathcal E,\mathcal P,\mathcal C)$ with

* **0-cells** $\mathcal V=\bigsqcup_{z=0}^{Z-1}\mathcal V_z$,
  $\mathcal V_z:=\{(x,y,z)\in\mathbb Z^3:0\le x<X_z,\ 0\le y<Y_z\}$, $X_z=\lceil X_0/2^z\rceil$, $Y_z=\lceil Y_0/2^z\rceil$.
* **1-cells** (undirected) $\mathcal E=\mathcal E_\parallel\sqcup\mathcal E_\perp$: $\mathcal E_\parallel$ = 4-neighbour
  horizontal links inside each layer; $\mathcal E_\perp$ joins each coarse parent $P=(X,Y,z+1)\in\mathcal V_{z+1}$ to its
  dyadic child block $\mathrm{ch}(P):=\{(2X+\alpha,2Y+\beta,z)\in\mathcal V_z:\alpha,\beta\in\{0,1\}\}$.
* **2-cells** $\mathcal P=\mathcal P_\parallel\sqcup\mathcal P_\perp^{\rm tri}\sqcup\mathcal P_\perp^{\rm trap}$:
  horizontal unit squares $\mathcal P_\parallel$ in each layer; intra-block triangles $(P\to c_1\to c_2\to P)$ for
  horizontally adjacent children $c_1,c_2\in\mathrm{ch}(P)$; inter-block trapezoids $(P\to c\to c'\to P'\to P)$ for
  horizontally adjacent parents $P,P'\in\mathcal V_{z+1}$ and adjacent boundary children $c\in\mathrm{ch}(P)$,
  $c'\in\mathrm{ch}(P')$.
* **3-cells** $\mathcal C=\mathcal C_{\rm pyr}\sqcup\mathcal C_{\rm wedge}\sqcup\mathcal C_{\rm frust}$, claimed to
  partition every slab between layers $z,z+1$ into topological 3-balls with $\partial c\cong S^2$ of exactly three types:
  **Type A** intra-block square pyramid (5 faces: 1 bottom square + 4 triangles);
  **Type B** inter-block prism-wedge (5 faces: 1 straddling bottom square + 2 trapezoids + 2 triangles);
  **Type C** corner inter-block frustum-cube (6 faces: 1 top coarse square + 1 bottom fine corner square + 4 trapezoids).

**Explicit cell catalogue (my reconstruction, consistent with App. A.3).** Every fine unit square
$[x,x+1]\times[y,y+1]$ of layer $z<Z-1$ is the bottom face of exactly one 3-cell, classified by how many distinct parents
its four corners have: 1 parent ($x,y$ even) → Type A with apex $P$; 2 parents ($x$ odd xor $y$ odd) → Type B, whose
"roof" is the coarse edge $P_0P_1$; 4 parents ($x,y$ both odd) → Type C, whose top is the coarse square
$(Q_{00},Q_{10},Q_{11},Q_{01})$. Hence, for complete blocks, **Type A ↔ coarse vertices, Type B ↔ coarse horizontal
edges, Type C ↔ coarse squares** of layer $z+1$.
* Type A vertices: $P, c_{00},c_{10},c_{11},c_{01}$ (V=5, E=8, F=5).
* Type B vertices: $P_0,P_1$ (coarse, adjacent), $a_0,a_1\in\mathrm{ch}(P_0)$, $b_0,b_1\in\mathrm{ch}(P_1)$ with fine
  edges $a_0b_0$, $a_1b_1$ crossing the block boundary. Faces: bottom $(a_0,a_1,b_1,b_0)$, trapezoids $(P_0,a_0,b_0,P_1)$
  and $(P_0,P_1,b_1,a_1)$, triangles $(P_1,b_0,b_1)$ and $(P_0,a_1,a_0)$ (V=6, E=9, F=5 — a triangular prism).
* Type C vertices: coarse $Q_{\alpha\beta}$ and fine corner square $q_{\alpha\beta}\in\mathrm{ch}(Q_{\alpha\beta})$; faces: top,
  bottom, 4 trapezoids $(Q_a,q_a,q_b,Q_b)$ (V=8, E=12, F=6 — a combinatorial cube).

**Closed-form counts for $L=2^n$ square** (Z=n+1) [verified against code]: $|\mathcal V|=(4^{n+1}-1)/3$,
$|\mathcal E_\perp|=|\mathcal V|-1$, $|\mathcal P_\perp^{\rm tri}|=4(|\mathcal V|-N)$, $|\mathcal C_A|=|\mathcal V|-N$,
$|\mathcal C_B|=|\mathcal E_\parallel^{z\ge1}|$, $|\mathcal P_\perp^{\rm trap}|=2|\mathcal E_\parallel^{z\ge1}|$,
$|\mathcal C_C|=\sum_{z\ge1}(X_z-1)(Y_z-1)$. Example $64\times64$: V=5461, $E_\parallel$=10668, $E_\perp$=5460, squares 5214,
triangles 5460, trapezoids 5208, $C_A$=1365, $C_B$=2604, $C_C$=1245.

**(b) Meaning / why needed.** A quadtree pyramid with explicit 2- and 3-cells: 2-cells carry curvature (Wilson
plaquettes, §3.2), 3-cells carry the Bianchi constraint (Thm 3.5). Bounded degree ⇒ local, $O(1)$-per-vertex updates;
log diameter ⇒ global communication in $O(\log L)$ hops; the cell structure is what makes "topological contradiction
detection" (curvature that cannot be removed locally) meaningful.

**(c) Proof.** A definition; no proof.

**(d) Assessment.**
* Combinatorially sound: [verified] for 16 grid sizes from $1\times1$ to $256\times256$ every 3-cell boundary is a
  2-sphere ($V-E+F=2$, every boundary edge in exactly two faces), faces/cell are 5/5/6 for A/B/C, every plaquette lies in
  at most 2 cells, and the whole complex has Euler characteristic 1 (consistent with contractibility).
* **Hidden assumptions/boundary gaps.** (i) When $X_0,Y_0$ are not powers of two, boundary parents have 1–3 children
  ("dyadic $2\times2$ block" is incomplete); the definition is silent. (ii) The claim that 3-cells *partition every slab*
  fails where a layer has width 1 in one direction but not the other: e.g. $257\times3$ has 127 plaquettes (64 triangles,
  63 trapezoids) that bound no 3-cell; $5\times3$, $3\times2$, $33\times20$ each have one free apex triangle. On such
  plaquettes curvature is not Bianchi-constrained. Harmless for square power-of-two grids.
* No geometric embedding is specified (where $P$ sits above its block); only topology is used, which suffices.

**(e) Numerics.** None in the paper for this definition.

### 2.2 Proposition 3.2 (Volume Budget, Logarithmic Diameter, Scale-Invariant Spectral Bound) — p. 9; proof A.1 p. 54

**(a) Restatement.** For every $X_0,Y_0\ge1$:
* (2) $V_\Omega:=|\mathcal V|=\sum_{z=0}^{Z-1}X_zY_z<\tfrac43N+O(L)=O(N)$ and $\mathrm{diam}(\mathcal K)\le2(Z-1)=O(\log L)$;
* (3) $\deg_{\mathcal K}(i)\le9$ for all $i$ (≤4 horizontal neighbours, ≤1 parent, ≤4 children), independent of $L,Z$;
* (4) for any orthogonal connection $\{U_{ij}\in O(d)\}$ ($U_{ji}=U_{ij}^T$) and weights $w_{ij}\in[0,w_{\max}]$ on a
  **constant-fibre** bundle, the weighted connection Laplacian $(-\Delta_U\phi)_i:=\sum_{j\in\mathcal N(i)}w_{ij}(\phi_i-U_{ij}\phi_j)$
  satisfies
  $$0\le\lambda_{\max}(-\Delta_U)\le2\max_{i\in\mathcal V}\sum_{j\in\mathcal N(i)}w_{ij}\le18\,w_{\max}.\tag{3.1}$$

**(b) Meaning.** Memory is linear in pixels (the pyramid adds ≤ 1/3 overhead plus boundary terms), any two vertices are
$\le2\lceil\log_2L\rceil$ hops apart, and explicit time stepping of a diffusion/wave on the pyramid has an $L$-independent
stability limit when weights are bounded.

**(c) Proof walkthrough (A.1).**
1. $X_z=\lceil X_0/2^z\rceil<X_0/2^z+1$ (same for $Y$) ⇒ $X_zY_z<N/4^z+(X_0+Y_0)/2^z+1$; summing,
   $V_\Omega<\tfrac43N+2(X_0+Y_0)+Z$.
2. $Z-1=\lceil\log_2L\rceil$ ⇒ top layer is a single apex $P_{\rm top}=(0,0,Z-1)$; each $u\in\mathcal V_z$ reaches it in
   exactly $Z-1-z$ parent hops (every vertex has a parent because $\lceil\lceil a/2^z\rceil/2\rceil=\lceil a/2^{z+1}\rceil$);
   join two such paths ⇒ $\mathrm{diam}\le2(Z-1)$.
3. Degree: 4 + 1 + 4.
4. $\langle\phi,-\Delta_U\phi\rangle=\sum_{\{i,j\}}w_{ij}\|\phi_i-U_{ij}\phi_j\|^2\ge0$ (uses $U_{ji}=U_{ij}^T$);
   $\|\phi_i-U_{ij}\phi_j\|^2\le2(\|\phi_i\|^2+\|\phi_j\|^2)$ by $\|a-b\|^2\le2\|a\|^2+2\|b\|^2$ and orthogonality; summing over edges
   gives $\le2\sum_i(\sum_jw_{ij})\|\phi_i\|^2$; Rayleigh–Ritz.

**(d) Assessment.** Complete and correct; all four items are standard (geometric series with ceilings; BFS through the
root of a tree; the Gershgorin/Anderson–Morley-type bound $\lambda_{\max}(L)\le2d_{\max}$ transplanted to connection
Laplacians). Caveats: "scale-invariant" just means $L$-independent *for fixed $w_{\max}$*; under Prop 3.8's volume-matched
weights $w(z)=4^zw_0$ one has $w_{\max}\sim4^{Z-1}w_0\sim L^2w_0$, so (3.1) is no longer $L$-independent and only the
mass-preconditioned bound of Thm 3.7(4)/Prop 3.8(iii) applies. Also (3.1) assumes a constant fibre, which excludes the
MH-FatRG pyramid (head count doubles per layer). The bound $18w_{\max}$ is not attained (non-regular graph).

**(e) Numerics.** Paper: none. **[verified]** (script `check_prop32.py`, `check_spectral.py`):

| $X_0\times Y_0$ | Z | $V$ | bound $\tfrac43N+2(X_0+Y_0)+Z$ | max deg | diam / $2(Z-1)$ |
|---|---|---|---|---|---|
| 1×1 | 1 | 1 | 6.33 | 0 | 0/0 |
| 2×2 | 2 | 5 | 15.33 | 4 | 2/2 |
| 3×3 | 3 | 14 | 27.0 | 7 | 4/4 |
| 5×3 | 4 | 24 | 40.0 | 8 | 5/6 |
| 7×7 | 4 | 70 | 97.33 | 9 | 6/6 |
| 15×15 | 5 | 310 | 365.0 | 9 | 8/8 |
| 16×16 | 5 | 341 | 410.33 | 9 | 8/8 |
| 33×20 | 7 | 899 | 993.0 | 9 | 11/12 |
| 64×64 | 7 | 5461 | 5724.33 | 9 | 12/12 |
| 100×1 | 8 | 202 | 343.33 | 5 | 13/14 |
| 257×3 | 10 | 1164 | 1558.0 | 8 | 16/18 |
| 256×256 | 9 | 87381 (=1.3333N) | 88414.33 | 9 | – /16 |

Spectral bound with Haar-random $O(d)$ links and $w\sim U[0,1]$: $16\times16$, $d=6$: $\lambda_{\max}=8.44\le2\max\sum w=13.27\le18$;
$64\times64$, $d=4$: $9.28\le15.04$; $33\times20$, $d=6$: $8.65\le13.24$. Adversarial $U\equiv-I$, $w\equiv w_{\max}$:
$\lambda_{\max}=14.88,\ 16.10,\ 15.48$ (all $<18$). The operator is exactly symmetric.

---------------------------------------------------------------------------------------------------------------------

## 3. §3.2 Three-sector bundle, Lyapunov functional, Table 2, equations of motion (p. 9–12)

Motivation paragraph (p.9): dense orthogonal sheaf connections on $\mathbb R^d$ cost $O(|\mathcal E|d^2)$ storage and
$O(|\mathcal E|d^3)$ retraction (Bodnar et al. 2022; Bourgerie et al. 2026); one connection serving as waveguide,
discrete register and continuous transport causes "curvature–memory interference" (quantified in §3.4). Fix: a
block-diagonal three-sector product group.

### 3.1 Definition 3.3 (Three-Sector Multi-Head Product-Group Bundle) — p. 9–10

**(a) Restatement.** At $i\in\mathcal V_z$ the fibre splits into mutually orthogonal sectors
$$\mathbb R^{d_z}=\mathbb R^{d_{\rm sig}}\oplus\bigoplus_{k=1}^{K_{m(z)}}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_{c(z)}}\mathbb R^{d_c},\qquad
\phi_i=\begin{pmatrix}\phi_i^{\rm sig}\\\phi_i^{\rm mem}\\\phi_i^{\rm comp}\end{pmatrix},\qquad v_i=\dot\phi_i,\tag{3.2}$$
fixed small head dimensions $d_{\rm sig},d_m,d_c\in\{4,6,8\}$, in particular $d_m=6$ for the embedding
$\rho:S_5\hookrightarrow SO(6)$ [defined in §5.1/A.14 as $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\mathrm{sgn}\,\sigma)$],
total width $d_z=d_{\rm sig}+K_{m(z)}d_m+K_{c(z)}d_c$. Each oriented edge $i\leftarrow j$ carries $U_{ij}=U_{ji}^T$ in
$$U_{ij}=\mathrm{blockdiag}\Big(U^{\rm sig}_{ij},\{U^{{\rm mem},(k)}_{ij}\}_{k=1}^{K_m},\{U^{{\rm comp},(r)}_{ij}\}_{r=1}^{K_c}\Big)\in
G_z:=SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c},\tag{3.3}$$
reducing link storage/transport from $O(|\mathcal E|d^2)$ to $O(|\mathcal E|\,d\,d_h)$, $d_h:=\max(d_{\rm sig},d_m,d_c)$.

**(b) Meaning.** Each head is an independent small gauge field; storage $K d_h^2=d\,d_h$ per edge and matvec cost $d\,d_h$
(linear in total width); per-block Cayley/QR retraction costs $d\,d_h^2$ (Table 1 footnote). Separating sectors lets one
put a discrete crystal potential on `mem` and Wilson curvature on `comp` without the two fighting (§3.4).

**(c) Proof.** Definition; the complexity claim is elementary and correct.

**(d) Assessment — implementation-blocking ambiguities.**
1. **Vertical edges are ill-typed.** (3.2) lets head counts depend on depth ($K_{m(z)},K_{c(z)}$) while (3.3) puts every
   edge's $U_{ij}$ in a single $G_z$; a vertical edge joins fibres of dimensions $d_z\ne d_{z+1}$ when head counts change.
   The only resolution offered is Thm 3.7's two-slot vertical link $(U^{(0)}_{P,c},U^{(1)}_{P,c})\in SO(d_h)^{K_z}\times
   SO(d_h)^{K_z}$ with $K_{z+1}=2K_z$, stated for generic "heads" of one dimension $d_h$, with no sector bookkeeping
   (does `sig` double? do `mem` and `comp` heads both split into scaling/wavelet slots? how do $E_{\rm YM}$, $E_{\rm disc}$,
   $E_{\rm anchor}$, $E_{\rm gate}$ and $G(U)$ act on two-slot vertical links and on inter-layer triangles/trapezoids?).
2. §5.2 (p.31, Thm 5.9(iii)) uses $d_z=K_zd_h=d_02^z$ (one head type), inconsistent with distinct $d_{\rm sig},d_m,d_c$.
3. $K_m,K_c$ in (3.3) have no $z$; the abstract writes $G=SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$.
4. The head-count schedule $K_{m(z)},K_{c(z)}$ is never fixed in §3.

### 3.2 Edge conductances (3.4) — p. 10

For each undirected edge $e=\{i,j\}$ and sector $s\in\{{\rm sig},{\rm mem},{\rm comp}\}$, a logit $q_e^{(s)}\in\mathbb R$ gives
$$w_e^{(s)}:=w^{(s)}_{\min}+\Delta w^{(s)}\,\tilde w_e^{(s)},\qquad \tilde w_e^{(s)}:=\sigma(q_e^{(s)})=(1+e^{-q_e^{(s)}})^{-1}\in(0,1),\qquad
\Delta w^{(s)}:=w^{(s)}_{\max}-w^{(s)}_{\min}>0.\tag{3.4}$$
So $w_e^{(s)}\in(w_{\min},w_{\max})$, smooth and positive. Note: gates are defined on *all* edges, but vertical coupling
uses the fixed depth weight $w_\perp(z)$ in (3.16), so vertical gates only feel $E_{\rm gate}$ (ambiguity).

### 3.3 The unified Lyapunov functional (3.5)–(3.10) — p. 10–11

$$L(\phi,v,q,U)=K(v)+E(\phi,w,U),\qquad K(v)=\tfrac12\sum_{i\in\mathcal V}\langle v_i,M_iv_i\rangle,\tag{3.5}$$
$M_i=\mathrm{blockdiag}(m_i^{(s)}I)\succ0$ "depth-stratified inertia": $m_i^{\rm fast}=4^{z_i}\tau_0^2$ (fast preconditioned
heads), $m_i^{\rm slow}=4^{z_i}\tau_0^2e^{2\alpha_\tau z_i}$, $\alpha_\tau>0$ (slow semantic heads). Which heads are fast/slow is
not fixed here (§6.4 says sig and "fast preconditioning comp heads" are fast; slow semantic comp heads are slow).

Potential energy (3.6), reconstructed from the clipped line:
$$E(\phi,w,U)=E_{\rm pot}(\phi)+E^\parallel_s(\phi,w,U)+E^{\perp(\phi,U)}_{\rm RG}+E^{\rm comp}_{\rm YM}(U^{\rm comp})+E^{\rm mem}_{\rm disc}(U^{\rm mem})
+E^{\rm spec}_{\rm anchor}(U^{\rm comp})+E^{\rm comp}_{\rm gate}(w^{\rm comp})+E^{(3)}_{\rm cell}(\phi^{\rm comp})+E_{\rm mc}(\phi^{\rm mem},\phi^{\rm comp}).\tag{3.6}$$
"with explicit terms locked across all sections of this work":

1. **Higgs and symmetry potential**
   $$E_{\rm pot}(\phi)=\sum_{i\in\mathcal V}\sum_s\Big[\tfrac{\lambda_i^{(s)}}4\big(\|\phi_i^{(s)}\|_2^2-1\big)^2+\tfrac12(\phi_i^{(s)})^TA_i^{(s)}\phi_i^{(s)}\Big],$$
   $A_i^{\rm mem}=\alpha^{\rm mem}(z_i)I$ strictly isotropic on interior transport vertices (Thm 3.21), $\lambda^{(1)}=0$ on the
   zero-centred Haar-wavelet slot (Thm 3.7). (Mexican-hat radial confinement to unit norm per sector/head.)
2. **Horizontal matter–gauge strain** (horizontal edges only):
   $E^\parallel_s(\phi,w,U)=\tfrac{c^2}2\sum_{\{i,j\}\in\mathcal E_\parallel}\sum_s w^{(s)}_{ij}\|\phi_i^{(s)}-U^{(s)}_{ij}\phi_j^{(s)}\|_2^2$
   (the subscript $s$ on $E_s$ is a label, the sector sum is inside).
3. **Inter-layer hybrid MH-FatRG cell**: $E^{\perp(\phi,U)}_{\rm RG}=\sum_{P\in\mathcal V\setminus\mathcal V_0}E^{\perp(P)}_{\rm RG}$
   as in (3.16) (generalised to $E^\perp_{\rm AG\text{-}RG}$ in §4.2).
4. **Wilson plaquette curvature on comp** (Wilson 1974):
   $$E^{\rm comp}_{\rm YM}(U^{\rm comp})=\sum_{p\in\mathcal P}\sum_{r=1}^{K_{c(z_p)}}\beta_{\rm comp}(z_p)\Big(d_c-\mathrm{tr}\big(H_p^{(r)}(H_p^{{\rm base},(r)})^T\big)\Big),\tag{3.7}$$
   $H_p^{(r)}:=U^{{\rm comp},(r)}_{v_0v_{k-1}}\cdots U^{{\rm comp},(r)}_{v_2v_1}U^{{\rm comp},(r)}_{v_1v_0}\in SO(d_c)$ = ordered holonomy of the
   oriented plaquette $p=(v_0\to v_1\to\dots\to v_k=v_0)$ based at $v_0$; $H_p^{{\rm base},(r)}$ = background curvature template
   (default $I_{d_c}$). **$\beta^{\rm sig}=\beta^{\rm mem}=0$.** Each term $\ge0$, $=0$ iff $H_p=H_p^{\rm base}$.
5. **Signed-permutation discrete crystal potential on mem**:
   $$E^{\rm mem}_{\rm disc}(U^{\rm mem})=\frac{\mu_{\rm disc}}4\sum_{e\in\mathcal E}\sum_{k=1}^{K_m}\Big(d_m-\sum_{a,b=1}^{d_m}(U^{{\rm mem},(k)}_{e,ab})^4\Big),\tag{3.8}$$
   $\mu^{\rm sig}_{\rm disc}=\mu^{\rm comp}_{\rm disc}=0$. Zero set on $SO(d_m)$ = signed permutation matrices with det +1,
   $B^+_{d_m}$ (Lemma 3.12, A.6; $|B_6^+|=2^6\,6!/2=23040$), which contains $\rho(S_5)$.
6. **Spectral log-det Morse anchor on comp**:
   $$E^{\rm spec}_{\rm anchor}(U^{\rm comp})=-\frac12\sum_{e\in\mathcal E}\sum_{r=1}^{K_c}\mu_U^{\rm comp}(z_e)\ln\det\Big(c_UI_{d_c}+\mathrm{sym}\big((U^{{\rm comp},(r)}_e)^TU^{{\rm base},(r)}_e\big)\Big),\quad c_U>1,\tag{3.9}$$
   $\mu_U^{\rm mem}=0$, default $c_U=1.1$ (Prop 3.20). Interpretation (mine): if $R=U^TU^{\rm base}$ has rotation angles
   $\theta_k$, the eigenvalues of $\mathrm{sym}(R)$ are $\cos\theta_k$, so the term is $-\tfrac12\mu\sum_k\ln(c_U+\cos\theta_k)$; finite
   for all $\theta$ because $c_U>1$; restoring torque $\propto\sin\theta/(c_U+\cos\theta)$ peaks at $\cos\theta=-1/c_U$, i.e.
   $155.38^\circ$ for $c_U=1.1$ — matching the "peak torque 155.38°" quoted in Table 12 for Prop 3.20.
7. **Binary-KL dynamic routing gate on comp**:
   $$E^{\rm comp}_{\rm gate}(w^{\rm comp})=\sum_{e\in\mathcal E}\mu_w(z_e)\,D_{\rm KL}(\tilde w_e^{\rm comp}\,\|\,\tilde w_e^{\rm base}),\qquad
   D_{\rm KL}(p\|p_0):=p\ln\frac p{p_0}+(1-p)\ln\frac{1-p}{1-p_0}.\tag{3.10}$$
   (Mine: $\partial_qD_{\rm KL}(\sigma(q)\|p_0)=\sigma'(q)\,(q-\mathrm{logit}\,p_0)$ — a logit spring towards the base gate.)
8. **Direct higher-order clause coupling** (unnumbered):
   $E^{(3)}_{\rm cell}(\phi^{\rm comp})=\sum_{a\in\mathcal C}\frac{\kappa_a}8\prod_{r=1}^3\big(1-\sigma_{a,r}\langle\phi^{\rm comp}_{i_{a,r}},e_{a,r}\rangle\big)$
   — native 3-body Boolean clauses (§5): with literals $\ell_{a,r}=\sigma_{a,r}\langle\phi,e\rangle\in\{\pm1\}$ the product is 8 iff all
   three literals are $-1$ (clause violated) and 0 otherwise, so the term charges $\kappa_a$ per violated clause (§5.1/B.3).
   Here $\mathcal C$ is the *clause set* and $\kappa_a$ a clause weight — both symbols are overloaded (3-cells; chiral flux).
9. **Cross-sector read-out coupling** (unnumbered):
   $E_{\rm mc}(\phi^{\rm mem},\phi^{\rm comp})=-\sum_{i\in\Omega_{\rm read}\cup\Omega_{\rm hipp}}\gamma_{\rm mc}\langle\phi_i^{\rm mem},W_{\rm mc}\tanh(\phi_i^{\rm comp})\rangle$,
   strictly restricted to surface ports $\Omega_{\rm read}\cup\Omega_{\rm hipp}\subset\mathcal V_0$ so that interior mem transport stays
   $SO(d_m)$-isotropic (§5, Thm 3.21).

**Gradients an implementer needs (my derivations; the paper gives only (3.12), (3.17)–(3.19) and A.6):**
* $\nabla_{\phi_i^{(s)}}E_{\rm pot}=\lambda_i^{(s)}(\|\phi_i^{(s)}\|^2-1)\phi_i^{(s)}+A_i^{(s)}\phi_i^{(s)}$.
* $\nabla_{\phi_i}E^\parallel_s=c^2\sum_{j\in\mathcal N_\parallel(i)}w_{ij}(\phi_i-U_{ij}\phi_j)$ (per sector);
  $\mathrm{grad}_{U_{ij}}E^\parallel_s=-c^2w_{ij}\,U_{ij}\,\mathrm{skew}(U_{ij}^T\phi_i\phi_j^T)$;
  $\partial_{q_e}E^\parallel_s=\tfrac{c^2}2\Delta w\,\sigma'(q_e)\|\phi_i-U_{ij}\phi_j\|^2$ (the "KL-gate argument").
* $E_{\rm YM}$: if $H_p=A\,U_e\,B$ then $\nabla_{U_e}\mathrm{tr}(H_pH^{{\rm base}T}_p)=A^TH_p^{\rm base}B^T$; Riemannian gradient
  $U_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E)$ (handle reversed occurrences via $U_{vu}=U_{uv}^T$).
* $E_{\rm disc}$ (A.6): $\mathrm{grad}=-\mu_{\rm disc}U\,\mathrm{skew}(U^TU^{\circ3})$, $U^{\circ3}$ = entrywise cube.
* $E_{\rm anchor}$: with $S=c_UI+\mathrm{sym}(U^TB)$, $\nabla_UE=-\tfrac12\mu_U\,B\,S^{-1}$.
* $E_{\rm cell}$: $\nabla_{\phi_{i_{a,r}}}=-\tfrac{\kappa_a}8\sigma_{a,r}e_{a,r}\prod_{r'\ne r}(1-\ell_{a,r'})$.
* $E_{\rm mc}$: $\nabla_{\phi^{\rm mem}}=-\gamma_{\rm mc}W_{\rm mc}\tanh\phi^{\rm comp}$;
  $\nabla_{\phi^{\rm comp}}=-\gamma_{\rm mc}(1-\tanh^2\phi^{\rm comp})\odot(W_{\rm mc}^T\phi^{\rm mem})$.
* Product-group gradients must be projected onto the block-diagonal Lie algebra $\mathfrak g_z$ (A.4 says "projecting onto
  $\mathfrak{so}(d_h)^{K_z}$").

**Assessment of the functional.** Each term is smooth; $E_{\rm YM},E_{\rm disc},E_{\rm gate}\ge0$; $E_{\rm anchor}$ is bounded
($d_c\ln(c_U-1)\le\ln\det\le d_c\ln(c_U+1)$). $E_{\rm cell}$ is cubic and $E_{\rm mc}$ linear in $\phi^{\rm mem}$, so $E$ is bounded
below only through the quartic Higgs terms on the involved fields; this needs $\lambda>0$ there (note $\lambda^{(1)}=0$ on
wavelet slots). §3 does not discuss boundedness below (B.3 asserts it "on compact sublevel sets").

### 3.4 Table 2 (Locked sector-level parameter assignment) — p. 11, reproduced in full

| Sector | Connection $U^{(s)}_{ij}$ | $\beta^{(s)}$ | $\mu^{(s)}_{\rm disc}$ | $\mu^{(s)}_U$ | Interior $A^{(s)}_i$ | Primary physical role |
|---|---|---|---|---|---|---|
| sig | Static prior $U^{\rm sig,\,base}$ ($\eta_U^{\rm sig}=0$) | 0 | 0 | Slow prior | $\alpha^{\rm sig}(z_i)I$ | Uncorrupted chiral waveguide for sig → mem writes |
| mem | Online discrete state (init $I_{d_m}$) | 0 | $>0$ ($\epsilon_{\rm mem}<\tfrac12$) | 0 | $\alpha^{\rm mem}(z_i)I$ | Zero-bias non-Abelian register ($S_5\subset B_6^+$) |
| comp | Dynamic continuous link | $>0$ | 0 | $>0$ (log-det) | Symmetric $A^{\rm comp}_i\in\mathrm{Sym}(d_c)$ | Relational reasoning, KL routing, Bianchi detection |

Notes: $\epsilon_{\rm mem}:=c^2_{\rm mem}w^{\rm mem}_{\max}\|\phi_i^{\rm mem}\|\,\|\phi_j^{\rm mem}\|/\mu_{\rm disc}$ is defined later in (3.25)
(Thm 3.14) — the lock condition is $\epsilon_{\rm mem}<1/2$. "Slow prior" for $\mu_U^{\rm sig}$ has no defined role in §3: the anchor
(3.9) is only defined on comp and sig links are static. $B_6^+$ = signed $6\times6$ permutation matrices with det $+1$.

### 3.5 Unified equations of motion and operational schedule — p. 11

Tangent space $T_{U_e}SO(d_h)=\{U_e\Omega:\Omega\in\mathfrak{so}(d_h)\}$ with bi-invariant metric
$\langle U_e\Omega_1,U_e\Omega_2\rangle_{U_e}:=\mathrm{tr}(\Omega_1^T\Omega_2)$; Riemannian gradient
$\mathrm{grad}_{U_e}f=U_e\,\mathrm{skew}(U_e^T\nabla_{U_e}f)$, $\mathrm{skew}(X)=\tfrac12(X-X^T)$, $\mathrm{sym}(X)=\tfrac12(X+X^T)$ (Boumal 2023).
$$\dot\phi_i=v_i,\qquad M_i\dot v_i=-\nabla_{\phi_i}E-\Gamma_iv_i+(G(U)v)_i+J_i(t),\tag{3.11}$$
$$\dot q_e=-\eta_q\nabla_{q_e}E,\qquad \dot U_e=-\eta_U\,\mathrm{grad}_{U_e}E=-\eta_UU_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E),\tag{3.12}$$
$\Gamma_i=\mathrm{blockdiag}(\gamma_i^{(s)}I)\succ0$ damping, $\eta_q,\eta_U\ge0$ relaxation rates (per sector in Table 2:
$\eta_U^{\rm sig}=0$), $J_i(t)$ external surface drive, and the **gauge-covariant chiral gyroscopic operator**
$$(G(U)v)_i:=\Omega^{\rm gyro}_iv_i+\sum_{j\in\mathcal N(i)}\kappa_{ij}U_{ij}v_j,\qquad(\Omega_i^{\rm gyro})^T=-\Omega_i^{\rm gyro}\in\mathfrak g_{z_i},\qquad\kappa_{ji}=-\kappa_{ij},\tag{3.13}$$
$\kappa_{ij}$ = sector-diagonal antisymmetric chiral flux scalars.

**Three-phase schedule.** (i) WRITE: surface drives $J^{\rm sig}(t)$ launch critically damped causal wavepackets in sig (§6),
firing local peak-refractory latches that execute $O(d_m^2)$ Rodrigues updates on $U^{\rm mem}$ (plane rotation
$R(\hat a,\hat b,\theta)=I+\sin\theta(\hat a\hat b^T-\hat b\hat a^T)+(\cos\theta-1)(\hat a\hat a^T+\hat b\hat b^T)$, defined in §5.1)
followed by $E^{\rm mem}_{\rm disc}$ regeneration; (ii) RELAX: $J=0$, all coupled fields $(\phi,v,q^{\rm comp},U^{\rm comp},U^{\rm mem})$
evolve autonomously under (3.11)–(3.12) without manual freezing of mem; (iii) READ: boundary probes extract solutions and a
three-channel residual test $(\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs}/\mathcal R_{\rm task})$ — dynamical
stationarity, plaquette curvature frustration (§5.4 uses $\mathcal R_{\rm curv}=\|H_{\rm frust}-I\|_F^2$), observation/clause
fit — selects COMMIT/SAT, CONTINUE or ABSTAIN/UNKNOWN. Thresholds and the exact form of $\mathcal R_{\rm dyn},\mathcal R_{\rm obs}$
are not given in §3. Note that WRITE is a hybrid (continuous drive + discrete latched jumps) outside the scope of Thm 3.4.

### 3.6 Theorem 3.4 (Zero-Work Gauge-Covariant Gyroscopic Coupling and Autonomous Lyapunov Dissipation) — p. 11–12; proof A.2 p. 54–55

**(a) Restatement.** With $G(U)$ from (3.13), $(\Omega^{\rm gyro}_i)^T=-\Omega^{\rm gyro}_i$, $\kappa_{ji}=-\kappa_{ij}$, $U_{ji}=U_{ij}^T$:
(2) $G(U)^T=-G(U)$; under $\phi_i\mapsto g_i\phi_i$, $v_i\mapsto g_iv_i$, $U_{ij}\mapsto g_iU_{ij}g_j^T$,
$\Omega_i^{\rm gyro}\mapsto g_i\Omega_i^{\rm gyro}g_i^T$ ($g_i\in G_{z_i}$), $G$ is covariant; and
$\sum_i\langle v_i,(G(U)v)_i\rangle\equiv0$. (3) Along every classical solution of (3.11)–(3.12) with $J\equiv0$, for any
magnitude/pattern of $(\kappa_{ij},\Omega_i^{\rm gyro})$,
$$\frac{dL}{dt}=-\sum_{i\in\mathcal V}v_i^T\Gamma_iv_i-\eta_q\sum_{e\in\mathcal E}\|\nabla_{q_e}E\|_2^2-\eta_U\sum_{e\in\mathcal E}\|\mathrm{grad}_{U_e}E\|_F^2\le0.\tag{3.14}$$

**(b) Meaning.** The chiral/gyroscopic term can steer (non-reciprocal waveguiding, §3.5/§6) without injecting or removing
energy; the whole RELAX phase is a descent dynamics on one scalar functional, whatever the learned chirality.

**(c) Proof walkthrough (A.2).** (1) Off-diagonal blocks $G_{ij}=\kappa_{ij}U_{ij}$, so $G_{ji}=\kappa_{ji}U_{ji}=-\kappa_{ij}U_{ij}^T=-G_{ij}^T$;
diagonal blocks skew ⇒ $G^T=-G$; then $\sum_iv_i^T(Gv)_i=\sum_iv_i^T\Omega_iv_i+\sum_{\{i,j\}}\kappa_{ij}(v_i^TU_{ij}v_j-v_j^TU_{ij}^Tv_i)=0$.
Covariance: $(G(U')v')_i=g_i\Omega_ig_i^Tg_iv_i+\sum_j\kappa_{ij}g_iU_{ij}g_j^Tg_jv_j=g_i(G(U)v)_i$, using that $\kappa_{ij}$ is
sector-scalar and commutes with $g_i$. (2) Differentiate $L=\tfrac12\sum v^TMv+E(\phi,w(q),U)$: the $v^TM\dot v$ term
contributes $v^T(-\nabla_\phi E-\Gamma v+Gv)$, the $\langle\nabla_\phi E,\dot\phi\rangle=v^T\nabla_\phi E$ term cancels the
conservative force, the gate and connection terms give $-\eta_q\|\nabla_qE\|^2$ and (Riemannian chain rule)
$-\eta_U\|\mathrm{grad}_UE\|_F^2$; $v^TGv=0$.

**(d) Assessment.** Complete and correct; standard (gyroscopic forces do no work — Thomson–Tait; energy identity for damped
mechanical systems coupled to gradient flows). Caveats: (i) valid only for $J\equiv0$ and between discrete WRITE latches
(Rodrigues jumps are not part of (3.11)–(3.12)); (ii) "gauge covariance" requires co-transforming the background
$\Omega^{\rm gyro}$; for a fixed learned $\Omega^{\rm gyro}$ the operator is covariant only under gauge transformations
commuting with it; and the full vector field is not gauge covariant because $E$ is not gauge invariant (see §4.1);
(iii) per-sector $\eta_U^{(s)}$ (e.g. $\eta_U^{\rm sig}=0$) does not affect the argument; (iv) monotone decrease alone does not give
convergence — boundedness below of $L$ is not addressed in §3; (v) vertical edges between fibres of different
dimension need rectangular $U_{ij}$; skew-symmetry still holds if $U_{ji}:=U_{ij}^T$.

**(e) Numerics.** Paper: none (no Table 12 entry). **[verified]** (`check_thm34.py`): $3\times3$ single-layer comp lattice,
$SO(3)$, energy $E_{\rm pot}+$gated $E_s^\parallel+E_{\rm gate}+E_{\rm anchor}+E_{\rm YM}$, large gyroscopic terms
($\kappa\sim5\mathcal N(0,1)$, $\Omega=3(X-X^T)$): $\|G+G^T\|=0$, $v^TGv=2.0\times10^{-15}$; $dL/dt$ by finite differences along the flow
$=-27.95166291$ vs. formula (3.14) $=-27.95166321$.

---------------------------------------------------------------------------------------------------------------------

## 4. §3.3 Exact local gauge invariance, discrete Bianchi identity, continuum limit (p. 12–14)

### 4.1 Gauge transformation rules (unnumbered opening paragraph, p. 12)

Local gauge transformation $g=\{g_i\in G_{z_i}\}_{i\in\mathcal V}$:
$$\phi_i\mapsto g_i\phi_i,\quad v_i\mapsto g_iv_i,\quad U_{ij}\mapsto g_iU_{ij}g_j^T,\quad \Omega_i^{\rm gyro}\mapsto g_i\Omega^{\rm gyro}_ig_i^T,\quad
\phi_i-U_{ij}\phi_j\mapsto g_i(\phi_i-U_{ij}\phi_j),\quad H_p\mapsto g_{v_0}H_pg_{v_0}^T .$$
Claim: hence $E_s^\parallel$, the KL-gate argument $\|\phi_i-U_{ij}\phi_j\|^2$, and $E^{\rm comp}_{\rm YM}$ (for $H^{\rm base}_p=I$ or
covariant $H^{\rm base}_p\mapsto g_{v_0}H^{\rm base}_pg_{v_0}^T$) are strictly invariant; "verified to $|\Delta E_s|=2.84\times10^{-14}$ and
$|\Delta E^{\rm comp}_{\rm YM}|=0.00\times10^0$ on Haar-random $SO(6)$ links in FP64". "Beyond invariance, the 3-cell topology of
$\mathcal K$ enforces an exact global conservation law for non-Abelian curvature."

**Assessment.** The listed invariances are correct and trivial. **But the full $E$ is not gauge invariant**, so the heading
"Exact Local Gauge Invariance" must be read narrowly: $E^{\rm mem}_{\rm disc}$ ($\sum U_{ab}^4$) is invariant only under the
discrete subgroup $B^+_{d_m}$ per head; $E_{\rm anchor}$ with fixed $U^{\rm base}$, $E_{\rm pot}$ with non-isotropic
$A^{\rm comp}$, $E_{\rm cell}$ with fixed $e_{a,r}$, $E_{\rm mc}$ (entrywise tanh, $W_{\rm mc}$), and Prop 3.8's shared direction
templates all fix a gauge. Consequently (3.11)–(3.12) are not gauge covariant as a whole. **[verified]** on an $8\times8$
complex with Haar $SO(6)$ links and random gauge: $|\Delta E_s|=5.7\times10^{-14}$, $|\Delta E_{\rm YM}|=0.0$ (exactly zero also
occurs in my run, so the paper's 0.00 is plausible). "Global conservation law" overstates a per-cell identity; no gluing
(non-Abelian Stokes over unions of cells) lemma is proved.

### 4.2 Theorem 3.5 (Exact Non-Abelian Discrete Bianchi Identity on $\mathcal K$) — p. 12; proof A.3 p. 55–56

**(a) Restatement.** Let $c\in\mathcal C$ be any elementary 3-cell (Type A, B or C) with $F\in\{5,6\}$ boundary plaquettes
$\{p_1,\dots,p_F\}=\partial c$ and base vertex $v_0\in\partial c$. For each face let $\gamma_m$ be a path in the 1-skeleton of
$\partial c$ from $v_0$ to the base vertex of $p_m$, and define the whiskered holonomy
$\tilde H_{p_m}:=U(\gamma_m)^TH_{p_m}U(\gamma_m)\in SO(d_c)$. Then there exists an explicit shelling order and lasso assignment on
$\partial c\cong S^2$ such that, for **all** link configurations $\{U_e\in SO(d_c)\}$ (no small-curvature approximation),
$$\prod_{m=1}^F\tilde H_{p_m}=I_{d_c}.\tag{3.15}$$

**(b) Meaning.** Curvature (frustration) of the comp connection cannot be "created" on a single face of a 3-cell: the
ordered product of all face holonomies around a closed cell is trivial. This is the lattice analogue of $D\wedge F=0$ and
underpins "topological contradiction detection" — frustration lines must run through the complex (Cor 3.6).

**(c) Proof walkthrough (A.3).** Convention: $H(v_0,v_1,\dots,v_{k-1}):=U_{v_0v_{k-1}}\cdots U_{v_2v_1}U_{v_1v_0}$, $U_{uv}U_{vu}=I$.
* **Type A** ($v_0=P$; children $c_{00},c_{10},c_{11},c_{01}$ counter-clockwise):
  $\tilde H_1=H(P,c_{00},c_{10})$, $\tilde H_2=H(P,c_{10},c_{11})$, $\tilde H_3=H(P,c_{11},c_{01})$, $\tilde H_4=H(P,c_{01},c_{00})$,
  $\tilde H_{\rm bot}=U_{Pc_{00}}H(c_{00},c_{01},c_{11},c_{10})U_{c_{00}P}$. Telescoping: $\tilde H_4\tilde H_3\tilde H_2\tilde H_1=
  U_{Pc_{00}}U_{c_{00}c_{01}}U_{c_{01}c_{11}}U_{c_{11}c_{10}}U_{c_{10}c_{00}}U_{c_{00}P}=\tilde H_{\rm bot}^T$, so
  $\tilde H_{\rm bot}\tilde H_4\tilde H_3\tilde H_2\tilde H_1=I$.
* **Type B** ($v_0=P_0$): $W_1=H(P_0,a_0,b_0,P_1)$, $W_2=U_{P_0P_1}H(P_1,b_0,b_1)U_{P_1P_0}$, $W_3=H(P_0,P_1,b_1,a_1)$,
  $W_4=H(P_0,a_1,a_0)$, $W_5=U_{P_0a_0}H(a_0,a_1,b_1,b_0)U_{a_0P_0}$; sequentially $W_2W_1$, $W_3W_2W_1$,
  $W_4W_3W_2W_1=U_{P_0a_0}U_{a_0a_1}U_{a_1b_1}U_{b_1b_0}U_{b_0a_0}U_{a_0P_0}=W_5^T$ ⇒ $W_5W_4W_3W_2W_1=I$.
* **Type C** ($v_0=Q_{00}$): $S_1=H(Q_{00},q_{00},q_{10},Q_{10})$, $S_2=U_{Q_{00}Q_{10}}H(Q_{10},q_{10},q_{11},Q_{11})U_{Q_{10}Q_{00}}$,
  $F_{\rm top}=H(Q_{00},Q_{10},Q_{11},Q_{01})$, $S_3=U_{Q_{00}Q_{01}}H(Q_{01},Q_{11},q_{11},q_{01})U_{Q_{01}Q_{00}}$,
  $S_4=H(Q_{00},Q_{01},q_{01},q_{00})$, $F_{\rm bot}=U_{Q_{00}q_{00}}H(q_{00},q_{01},q_{11},q_{10})U_{q_{00}Q_{00}}$;
  $S_4S_3F_{\rm top}S_2S_1=F_{\rm bot}^T$ ⇒ $F_{\rm bot}S_4S_3F_{\rm top}S_2S_1=I$.
The main-text sketch (shelling around $v_0$, spanning-tree lassos, each edge in two faces with opposite orientation) is
the general idea; the explicit factorisations are the actual proof.

**(d) Assessment.** Complete and correct for the three types (I re-did every telescoping step). It is the standard lattice
non-Abelian Bianchi identity (cf. Batrouni 1982; Halpern's field-strength formulation) — a **free-group identity**: it holds
for any invertible matrices with $U_{vu}=U_{uv}^{-1}$, not only $SO(d_c)$, and is independent of the energy or dynamics.
Hence FP64 residuals at $10^{-15}$ check code and round-off, not architectural content. The sketch's "because $\partial c\cong S^2$
is simply connected, each 1-cell borders exactly two faces" conflates two facts (closed surface ⇒ two faces per edge;
$S^2$/ball ⇒ the lasso product is null-homotopic). The theorem is stated with existential "there exists an explicit
shelling", while the proof gives one specific order per type (and the bottom/top faces carry the outward orientation).

**(e) Numerics.** Paper: $\|\prod\tilde H-I_6\|_F=2.931\times10^{-15}$ (A), $4.015\times10^{-15}$ (B), $4.105\times10^{-15}$ (C),
FP64, Haar-random $SO(6)$. **[verified]** (`check_bianchi.py`): max over all cells of an $8\times8$ complex: A $5.35\times10^{-15}$
(21 cells), B $5.95\times10^{-15}$ (28), C $5.79\times10^{-15}$ (10); $17\times11$: $5.57/5.92/6.10\times10^{-15}$ (55/105/50 cells);
with generic $GL(6)$ links the identity still holds to $10^{-6}$–$10^{-10}$ (round-off amplified by conditioning).
Cross-check: Table 12 lists "Slot-0/1 Bianchi residual $2.95\times10^{-15}/3.23\times10^{-15}$" under "Thm. 3.5, Prop. 3.20" — those
are Thm 3.7's dual-slot numbers; the per-type numbers above do not appear in the ledger.

### 4.3 Corollary 3.6 (Topological Flux Conservation, Anti-Rotational Escape, Minimal 3+1D Dimensionality) — p. 12; proof A.3 end

**(a) Restatement.** From Thm 3.5: (2) **No isolated curved face** — no 3-cell can have exactly one frustrated plaquette
($\tilde H_{p_1}\ne I$, $\tilde H_{p_m}=I$ for $m\ge2$); hence non-zero comp curvature cannot terminate in the 3D bulk —
"frustration must form closed dual flux loops or terminate on the external boundary $\partial\Omega$". (3) **Anti-rotational
escape and cross-scale lifting** — rotating an interior link $U_e^{\rm comp}$ cannot erase a boundary-anchored contradiction
without preserving total topological flux across every incident 3-cell; on a Type C cell with flat trapezoidal walls
($S_1=\dots=S_4=I$), necessarily $F_{\rm top}=F_{\rm bot}^{-1}\ne I$, "lifting fine-scale frustration faithfully up the RG
pyramid". (4) **Minimality of 3+1D** — 1D chains have no 2-cells (all connections pure gauge), 2D grids have no 3-cells
(isolated plaquettes unconstrained); thus 3D space + 1D time is minimal for non-Abelian Bianchi-conserved frustration lines.

**(b) Meaning.** Frustration behaves like conserved flux: it propagates through the pyramid (including upward to coarse
scales), which is what lets coarse layers "see" a fine-scale contradiction and lets the READ phase abstain.

**(c) Proof (A.3 last paragraph).** (2) If all other factors are $I$, (3.15) forces $\tilde H_{p_1}=I$. (3) Put $S_i=I$ in the
Type C identity: $F_{\rm bot}F_{\rm top}=I$. (4) "1D/2D complexes have $\mathcal C=\varnothing$."

**(d) Assessment.** (2) and the Type C statement in (3) are correct one-line consequences. In the dual picture each 3-cell
with a frustrated face has ≥2, so dual flux lines have no interior endpoints; for non-Abelian groups they may branch
(junctions where 3+ frustrated faces multiply to $I$), so "closed dual flux loops" is imprecise. The first sentence of (3)
("cannot erase … without preserving total topological flux") is informal, not a theorem. Note the trivial reason it holds:
Bianchi is an identity for every configuration, so it is "preserved" by any update; the substantive content (a loop whose
links are clamped on the boundary keeps its holonomy) is not stated. "$\ne I$" in (3) presupposes $F_{\rm bot}\ne I$. (4) is
definitional (cells of dimension 3 need a 3-complex), "1D chains" must mean trees (a 1D ring carries holonomy), and the
third dimension is the RG scale $z$, not physical space.

**(e) Numerics.** Paper: none. **[verified]** (`check_typeC_flatwalls.py`): building flat side walls by solving for the coarse
links gives $\|F_{\rm top}-F_{\rm bot}^{-1}\|=3.1\times10^{-15}$ with $\|F_{\rm bot}-I\|=3.71$ (same eigen-angles).

### 4.4 Bridge paragraph (p. 12–13): apex choke and why a collective wavelet cell

Claims (proved in §5): a constant-fibre pyramid suffers an apex bisection choke ($<2\sqrt Nd_0$); an **MH-FatRG** pyramid that
doubles head count per coarse layer, $K_{z+1}=2K_z$ at fixed $d_h$, achieves bisection $Ld_0\log_2L$ in $O(N)$ memory. But
coupling a parent's doubled slots to its 4 children by naive edge-wise signed links injects a spurious $O(4^z)$ "mass gap" on
flat constant fields, destroying the constant zero mode needed for $O(\log L)$ multigrid preconditioning (§6). Fix: a
collective 5-node Haar-wavelet cell (Thm 3.7). **[verified]** a naive term $\sum_c\|\phi_P^{(1)}-\varepsilon_cU\phi_c\|^2$ is strictly
positive on flat fields (29.8 in my normalisation), while (3.16) gives exactly 0.

### 4.5 Theorem 3.7 (Zero-Frustration Hybrid Scaling-Edge and Collective Haar-Wavelet MH-FatRG Cell) — p. 13; proof A.4 p. 56–57

**(a) Restatement.** Partition the $2K_z$ heads of each parent $P\in\mathcal V_{z+1}$ into a **Scaling Slot**
$\mathcal S_0=\{0,\dots,K_z-1\}$ (with Higgs vacuum potential) and a zero-centred **Wavelet/Routing Slot**
$\mathcal S_1=\{K_z,\dots,2K_z-1\}$ ($\lambda^{(1)}=0$). Assign balanced Haar signs $\varepsilon_c\in\{\pm1\}$ to the four children
with $\sum_{c\in\mathrm{ch}(P)}\varepsilon_c=0$ (e.g. $\varepsilon_{\alpha\beta}=(-1)^{\alpha+\beta}$); each vertical link carries two
independent elements $(U^{(0)}_{P,c},U^{(1)}_{P,c})\in SO(d_h)^{K_z}\times SO(d_h)^{K_z}$. Define
$$E^{\perp(P)}_{\rm RG}:=\frac{c^2}2\frac{w_\perp(z)}4\sum_{c\in\mathrm{ch}(P)}\big\|\phi_P^{(0)}-U^{(0)}_{P,c}\phi_c\big\|_2^2+\frac{c^2}2w_\perp(z)\Big\|\underbrace{\phi_P^{(1)}-\tfrac14\sum_{c\in\mathrm{ch}(P)}\varepsilon_cU^{(1)}_{P,c}\phi_c}_{=:r_P^{(1)}}\Big\|_2^2.\tag{3.16}$$
Then:
* (2) **Exact zero frustration on flat constant fields**: for $\phi_c\equiv\bar\phi$, $U^{(0)}=U^{(1)}=I$, $\phi_P^{(0)}=\bar\phi$,
  $\phi_P^{(1)}=0$: $r_P^{(1)}=-\tfrac14(\sum_c\varepsilon_c)\bar\phi=0$ and $E^{\perp(P)}_{\rm RG}=0$, "preserving the exact constant
  zero-eigenvalue kernel".
* (3) **Exact local gauge invariance and dual-slot Bianchi**: invariant under $g_P=\mathrm{blockdiag}(g_P^{(0)},g_P^{(1)})\in
  SO(d_h)^{K_z}\times SO(d_h)^{K_z}$, $g_c\in SO(d_h)^{K_z}$, $U^{(s)}_{P,c}\mapsto g_P^{(s)}U^{(s)}_{P,c}g_c^T$; with block-diagonal
  coarse horizontal links $\mathrm{blockdiag}(U^{(0)}_{P,P'},U^{(1)}_{P,P'})$ each slot forms closed $SO(d_h)^{K_z}$ triangles and
  trapezoids and independently obeys Thm 3.5.
* (4) **Exact gradients, $O(1)$ preconditioned CFL, $O(N)$ storage**: all five gradients are local in $(P,\mathrm{ch}(P))$:
  $$\nabla_{\phi^{(0)}_P}E^\perp_{\rm RG}=\frac{c^2w_\perp}4\sum_c(\phi^{(0)}_P-U^{(0)}_{P,c}\phi_c),\qquad\nabla_{\phi^{(1)}_P}E^\perp_{\rm RG}=c^2w_\perp r^{(1)}_P,\tag{3.17}$$
  $$\nabla_{\phi_c}E^\perp_{\rm RG}=-\frac{c^2w_\perp}4\Big[(U^{(0)}_{P,c})^T(\phi^{(0)}_P-U^{(0)}_{P,c}\phi_c)+\varepsilon_c(U^{(1)}_{P,c})^Tr^{(1)}_P\Big],\tag{3.18}$$
  $$\mathrm{grad}_{U^{(0)}_{P,c}}E^\perp_{\rm RG}=-\frac{c^2w_\perp}4U^{(0)}_{P,c}\,\mathrm{skew}\big((U^{(0)}_{P,c})^T\phi^{(0)}_P\phi_c^T\big),\qquad
  \mathrm{grad}_{U^{(1)}_{P,c}}E^\perp_{\rm RG}=-\frac{c^2w_\perp}4\varepsilon_cU^{(1)}_{P,c}\,\mathrm{skew}\big((U^{(1)}_{P,c})^Tr^{(1)}_P\phi_c^T\big).\tag{3.19}$$
  Moreover $E^{\perp(P)}_{\rm RG}\le c^2w_\perp\big(\|\phi^{(0)}_P\|^2+\|\phi^{(1)}_P\|^2+\tfrac12\sum_c\|\phi_c\|^2\big)$, which keeps
  $\lambda_{\max}(M^{-1}K)=O(1)$ under volume-matched $w_\perp(z),m(z)\propto4^z$; total inter-layer link storage
  $\sum_{z=0}^{Z-2}\frac N{4^{z+1}}(8K_02^zd_h^2)<4NK_0d_h^2=O(N)$ (and $<8NK_0d_h^2$ including horizontal links).

**(b) Meaning.** The parent stores a coarse copy (scaling slot, like a Haar "average") and a zero-mean detail (wavelet slot,
like a Haar "difference"); because the detail is a *collective* residual of all four children with balanced signs, a flat
field costs nothing, so the multigrid near-null space survives the head doubling. "CFL" = explicit-time-step stability
limit of the second-order dynamics, $\Delta t\lesssim2/\sqrt{\lambda_{\max}(M^{-1}K)}$, independent of $L$.

**(c) Proof walkthrough (A.4).** (1) Flat fields: scaling terms vanish, $r^{(1)}_P=-\tfrac14(\sum\varepsilon_c)\bar\phi=0$, so the
flat mode lies in $\ker\nabla^2(E^\parallel_s+E^\perp_{\rm RG})$. (2) Covariance: $\phi_P^{(0)}-U^{(0)}\phi_c\mapsto g^{(0)}_P(\cdot)$,
$r^{(1)}_P\mapsto g^{(1)}_Pr^{(1)}_P$, norms invariant; block-diagonal coarse links make each slot a complete
$SO(d_h)^{K_z}$ connection on the slab, so Thm 3.5 applies per slot. (3) Write $E=\frac{c^2w_\perp}8\sum_c\|\cdot\|^2+\frac{c^2w_\perp}2\|r\|^2$
and differentiate; for $U^{(0)}$: $\nabla_UE=\frac{c^2w_\perp}4(U\phi_c\phi_c^T-\phi_P^{(0)}\phi_c^T)$, left-multiplying by $U^T$ kills the
symmetric $\phi_c\phi_c^T$ under skew; for $U^{(1)}$: $\delta(\frac{c^2w_\perp}2\|r\|^2)=-\frac{c^2w_\perp}4\varepsilon_c\langle r,(\delta U)\phi_c\rangle$, project
onto $\mathfrak{so}(d_h)^{K_z}$. CFL bound: $\|a-b\|^2\le2(\|a\|^2+\|b\|^2)$ and $\|\frac14\sum\varepsilon_cU\phi_c\|^2\le\frac1{16}\cdot4\sum\|\phi_c\|^2$;
then "each vertex in $\mathcal V_z$ receives vertical stiffness $O(4^z)$ from its parent cell and $O(4^{z-1})$ from its child cell,
plus horizontal $O(4^z)$, divided by $m(z)\propto4^z$". Storage: "each of the $\le N/4^{z+1}$ blocks … stores $4\times2$ vertical
links of size $K_zd_h^2=K_02^zd_h^2$", sum $2NK_0d_h^2\sum2^{-z}<4NK_0d_h^2$; horizontal $\sum_z\frac{2N}{4^z}K_02^zd_h^2<4NK_0d_h^2$.

**(d) Assessment.** Items (2), (3) and the five gradient formulas are complete and correct (I re-derived all, including the
CFL quadratic bound). The $O(1)$ CFL argument is a Gershgorin-style sketch but correct (numerically saturating). Gaps:
* **Zero mode needs complete $2\times2$ blocks.** Balanced $\pm1$ signs are impossible for parents with 1 or 3 children, which
  exist whenever some $X_z$ or $Y_z$ is odd, i.e. whenever the base is not a power of two. Then the flat mode is *not* exactly
  massless. **[verified]** smallest eigenvalue of $M^{-1/2}KM^{-1/2}$ for $E^\parallel_s+E^\perp_{\rm RG}$ at $U=I$: $4\times4$, $8\times8$,
  $16\times16$: $\sim10^{-16}$ (2 zero modes $=K_0d_h$); $5\times5$, $6\times6$, $12\times12$: $\approx1\times10^{-3}$; $15\times15$ (the paper's
  own NAG-Maze size): $4.0\times10^{-5}$.
* **Storage constants.** "$\le N/4^{z+1}$ blocks" is false with ceilings (parents $=X_{z+1}Y_{z+1}\ge N/4^{z+1}$). **[verified]**
  total link storage $/(NK_0d_h^2)$: $64\times64$: 7.69, $256\times256$: 7.91 (<8), but $257\times257$: 8.15 (>8). For elongated
  grids the $O(N)$ claim fails: $X_zY_z\approx N/2^z$ while heads double, giving $O(N\log N)$ — $1024\times1$: 29.0,
  $4096\times1$: 35.0, $4096\times2$: 19.5. A square-ish base is a hidden hypothesis.
* Typesetting errors in (3.18)/(3.19) (see §0); (3.19) needs the block-diagonal projection stated in A.4.
* The three-sector bookkeeping of slots is unspecified (see §3.1 point 1).

**(e) Numerics.** Paper: flat energy $0.000\times10^0$; gauge invariance $|\Delta E|=1.78\times10^{-15}$; Slot 0/1 Bianchi
$2.95\times10^{-15}/3.23\times10^{-15}$; five 4th-order FD gradient errors in $[7.13\times10^{-12},1.60\times10^{-11}]$; exact zero mode
$\lambda_0=-4.14\times10^{-16}$ on a $4\times4\to2\times2\to1\times1$ volume-matched pyramid. Table 12 adds "vs. 1.000 naive signed edge".
**[verified]** (`check_thm37.py`, `check_mhfatrg.py`; $d_h=4$, $K_z=2$): max FD error over all five gradient families
$5.5\times10^{-11}$ ($h=10^{-3}$, 4th order); flat energy 0.0; $|\Delta E|=7.1\times10^{-15}$; quadratic bound holds; zero mode on
$4\times4\to2\times2\to1\times1$: $-2.2\times10^{-16}$. $\lambda_{\max}(M^{-1}K)$ at $U=I$: 7.27, 8.19, 8.45, 8.69, 8.75, 8.77 for
$L=4\ldots128$ (Gershgorin ≤ 9.5); random $U$: 6.98–8.08 for $L=4\ldots64$. Section 5's "φ-state ratio 1.996×" and "U-memory
3.984× < 4×" (L = 256) are consistent with this accounting (I get 1.996 and 3.97–3.98 depending on boundary counting).

### 4.6 Proposition 3.8 (Scale-Invariant Parameterization and Exact Dyadic Translation Equivariance) — p. 13–14; proof end of A.4

**(a) Restatement.** Replace absolute per-edge priors $(w^{\rm base}_e,U^{\rm base}_e)$ by depth-and-direction-shared templates
$(w^{\rm base}_{z,\hat x},U^{\rm base}_{z,\hat x})$, $(w^{\rm base}_{z,\hat y},U^{\rm base}_{z,\hat y})$ and child-quadrant vertical templates
$(w^{\rm base}_{z,\alpha\beta},U^{\rm base}_{z,\alpha\beta})$, tied for all coarse depths $z\ge z_{\rm asym}$ via volume-matched RG scaling
$$w_\parallel(z)=4^zw_{\parallel,0},\quad w_\perp(z)=4^zw_{\perp,0},\quad\beta_{\rm comp}(z)=4^z\beta_0,\quad\gamma(z)=4^z\gamma_0e^{-\alpha_\gamma z},\quad m(z)=4^z\tau_0^2e^{2\alpha_\tau z},\tag{3.20}$$
with constant asymptotic $U^{\rm base}_\infty$. Then (i) $|\Theta|=O(z_{\rm asym}Kd_h^2)$, independent of $(X_0,Y_0)$, "permitting exact
zero-shot instantiation from $15\times15$ to arbitrary $L\times L$"; (ii) the bulk PDE stencil is strictly equivariant under
horizontal shifts in $\mathbb Z^2$ within every layer and under the dyadic lattice $2^{Z-1}\mathbb Z^2$ across the pyramid;
(iii) $\lambda_{\max}(M^{-1}K)=O(1)$ uniformly in $L$ "because the $4^z$ area factors cancel between $K$ and $M$".

**(b) Meaning.** Weight tying across positions and (beyond $z_{\rm asym}$) across depths, so a trained model can be run on any
grid size; volume matching (a layer-$z$ vertex represents $4^z$ pixels) keeps the conditioning $L$-independent.

**(c) Proof (A.4 last sentence).** "Follows directly because shared directional templates depend only on $(z,\mathrm{dir})$
for $z<z_{\rm asym}$ and are fixed by (3.20) for $z\ge z_{\rm asym}$, rendering the stencil invariant under $\mathbb Z^2$ shifts within each
layer and $2^{Z-1}\mathbb Z^2$ shifts globally." (iii) relies on the CFL paragraph of Thm 3.7.

**(d) Assessment.** Essentially an assertion. (i) is true by construction of weight tying, but $K$ in $O(z_{\rm asym}Kd_h^2)$ is
undefined when heads double per layer, and how one template is shared across $K_z=K_02^z$ heads/slots is not specified;
"zero-shot instantiation" is a statement about parameter shapes, not about transferred behaviour. (ii) holds only for the
local update rule in the bulk; boundaries and incomplete blocks break it, and shifting the base by an odd amount does not
commute with dyadic blocking, so the only global symmetry is by multiples of $2^{Z-1}$ — vacuous on a finite pyramid whose
apex is a single vertex. Shared $U^{\rm base}$ templates are a gauge choice (they break local gauge invariance of $E_{\rm anchor}$).
(iii) is plausible and numerically confirmed (see Thm 3.7), with $m(z)$ growing faster than $4^z$ when $\alpha_\tau>0$ only helping.
Note $\gamma(z)$ uses a second rate $\alpha_\gamma$ (defined in §3.5), and §6.4 restates the scaling with $V_z$ instead of $4^z$.

**(e) Numerics.** None specific (the $15\times15\to45\times45$ extrapolation experiments live in §5).

### 4.7 Theorem 3.9 (Strict Hyperbolicity of the Chiral Yang–Mills–Higgs Continuum Limit) — p. 14; proof A.5 p. 57

**(a) Restatement.** On a uniform 3D cubic sublattice of spacing $a\to0$ set $U_{i,i+a\hat\mu}=\exp(aA_\mu(x,t))$ with smooth
$A_\mu\in\mathfrak g$, $w_{i,i+a\hat\mu}=w_0>0$, $c^2_{\rm lat}=c^2_{\rm phys}/a^2$, $\beta=g_{\rm YM}^{-2}a^{-1}$, chiral flux
$\kappa_{i,i-a\hat\mu}=-\kappa_{i,i+a\hat\mu}=\tilde\kappa_\mu/(2a)$ [printed with a stray factor $x$]. Expanding (3.11)–(3.12) to leading
order gives the chiral Yang–Mills–Higgs heat–wave system
$$m\,\partial_t^2\phi-c^2_{\rm phys}w_0\sum_{\mu=1}^3D_\mu^2\phi+\sum_{\mu=1}^3\tilde\kappa_\mu D_\mu\partial_t\phi+(\gamma-\Omega^{\rm gyro})\partial_t\phi+\nabla_\phi V(\phi)=J(x,t),\tag{3.21}$$
$$\partial_tA_\mu=-\eta_U\Big[\frac1{g^2_{\rm YM}}\sum_{\nu=1}^3D_\nu F_{\nu\mu}+c^2_{\rm phys}w_0\big(\phi(D_\mu\phi)^T-(D_\mu\phi)\phi^T\big)+\nabla_{A_\mu}E^{\rm spec}_{\rm anchor}\Big],\tag{3.22}$$
$D_\mu=\partial_\mu+A_\mu$, $F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu]$. For all $k\in\mathbb R^3\setminus\{0\}$, $\tilde\kappa\in\mathbb R^3$
the principal symbol of (3.21) has two strictly real, distinct roots
$$\omega_\pm(k)=\frac{\tilde\kappa\cdot k\pm\sqrt{(\tilde\kappa\cdot k)^2+4mc^2_{\rm phys}w_0\|k\|_2^2}}{2m},\tag{3.23}$$
so the matter sector is strictly hyperbolic with a tilted light cone, speeds
$v_\pm=\big(\sqrt{\|\tilde\kappa\|_2^2+4mc^2_{\rm phys}w_0}\pm\|\tilde\kappa\|_2\big)/(2m)$, coupled to the "gauge-covariant parabolic
Yang–Mills gradient flow" (3.22).

**(b) Meaning.** In the continuum the matter field obeys a damped wave equation whose cone is tilted by the chiral flux:
signals travel faster along $+\tilde\kappa$ than along $-\tilde\kappa$ (non-reciprocal waveguiding, used in §3.5/§6), with finite speed
(causality) — while the comp connection relaxes by a Yang–Mills heat flow.

**(c) Proof walkthrough (A.5).** Expand $U_{x,x\pm a\hat\mu}\phi(x\pm a\hat\mu)=\phi\pm aD_\mu\phi+\frac{a^2}2D_\mu^2\phi+O(a^3)$ (as printed);
then $-c^2_{\rm lat}w_0\sum_\mu(2\phi-U_+\phi_+-U_-\phi_-)=c^2_{\rm phys}w_0\sum D_\mu^2\phi+O(a^2)$ and
$\sum_\mu\frac{\tilde\kappa_\mu}{2a}(U_-v_--U_+v_+)=-\sum\tilde\kappa_\mu D_\mu\partial_t\phi+O(a^2)$; substitute into (3.11) → (3.21). For (3.22): BCH
$H_{\mu\nu}=\exp(a^2F_{\mu\nu}+O(a^3))$ in the Wilson staple sum $\beta\sum_{\nu\ne\mu}\mathrm{skew}(H_{\mu\nu}+H_{\mu,-\nu})$ with
$\beta=g^{-2}a^{-1}$ "yields $g^{-2}\sum_\nu D_\nu F_{\nu\mu}+O(a)$"; matter torque $\frac{c^2_{\rm lat}w_0}a\mathrm{skew}(U^T\phi(x)\phi(x+a\hat\mu)^T)=
c^2_{\rm phys}w_0\mathrm{skew}(\phi(D_\mu\phi)^T)=\frac12c^2_{\rm phys}w_0(\phi(D_\mu\phi)^T-(D_\mu\phi)\phi^T)$ "up to normalization of the metric
factor ½ absorbed into $\eta_U$". Hyperbolicity: freeze coefficients, keep $m\partial_t^2\phi-c^2w_0\Delta\phi+(\tilde\kappa\cdot\nabla)\partial_t\phi$,
plane waves give $-m\omega^2+c^2w_0\|k\|^2+(\tilde\kappa\cdot k)\omega=0$; discriminant $\ge4mc^2w_0\|k\|^2>0$.

**(d) Assessment.**
* The hyperbolicity computation (3.23) and $v_\pm$ are correct and standard (a wave operator whose cone is tilted by a mixed
  term). **[verified]** with sympy; also $v_+v_-=c^2_{\rm phys}w_0/m$.
* **Typo:** $\tilde\kappa_\mu\frac x{2a}$ in the statement; the proof uses $\tilde\kappa_\mu/(2a)$ (an $x$-dependent flux would break the derivation).
* **Error orders:** with the stated link convention $U_{x,x+a\hat\mu}=\exp(aA_\mu(x))$ the remainders are $O(a)$, not $O(a^2)$; the
  individual expansions in A.5 are wrong at $O(a^2)$ (missing $\mp\frac{a^2}2(\partial_\mu A_\mu)\phi$), though these cancel in the
  Laplacian sum at leading order. **[verified]** errors for $a=0.1,0.05,0.025,0.0125$: Laplacian 0.286, 0.124, 0.057, 0.027; chiral
  0.088, 0.041, 0.0196, 0.0096 (both $\propto a$). Midpoint links would give $O(a^2)$.
* **Sign of (3.22).** With the paper's own conventions (Frobenius metric, $D=\partial+A$, $F_{\mu\nu}=\partial_\mu A_\nu-\dots$), the
  $L^2$-gradient of $\frac1{2g^2}\int\|F\|^2$ is $-g^{-2}\sum_\nu D_\nu F_{\nu\mu}$ and that of $\frac{c^2w_0}2\int\|D\phi\|^2$ is
  $+\frac{c^2w_0}2((D_\mu\phi)\phi^T-\phi(D_\mu\phi)^T)$. (3.22) therefore has the **opposite sign on both terms** (and a factor 2 on the
  current): as printed it is a *backward* (anti-dissipative, ill-posed) heat flow for $E_{\rm YM}$, contradicting Thm 3.4.
  **[verified]** Abelian sympy check: $\delta E/\delta A_2=-(1/g^2)\sum_\nu\partial_\nu F_{\nu2}$. Directly from (3.12) the discrete flow gives
  $+(\eta/2a^2)c^2_{\rm phys}w_0(\phi(D\phi)^T-(D\phi)\phi^T)$. Probably an index-order/sign-convention slip, but an implementer of the
  continuum PDE must fix it.
* **Inconsistent $a$-scaling between (3.22)'s terms.** With per-site fields, $c^2_{\rm lat}=c^2_{\rm phys}/a^2$ and $\beta=g^{-2}a^{-1}$, the
  Wilson-staple link force is $O(a^2)$ ($\beta\cdot a^3D_\nu F_{\nu\mu}$) while the matter link force is $O(a^{-1})$; after converting
  $U^T\dot U=a\,\partial_tA$ the YM term is suppressed by $a^3$ relative to the current. A factor "absorbed into $\eta_U$" cannot fix a
  *relative* coefficient. The relative weights in (3.22) are therefore not derived.
* "Strictly hyperbolic" for a $d$-component field with scalar-times-identity principal symbol: roots have multiplicity $d$
  (per sector), so in PDE-systems terminology it is (diagonal) hyperbolic, not strictly; well-posedness is unaffected.
  The YM gradient flow is only degenerate-parabolic (gauge directions; DeTurck trick needed), and a parabolic $A$-equation
  has infinite propagation speed, so the *coupled* system has no finite light cone — only the frozen-$A$ matter sector does.
* **Scope:** the theorem concerns a uniform 3D cubic lattice, which $\mathcal K$ is not (Remark 3.10). It does not describe the
  continuum limit of the actual pyramid.

**(e) Numerics.** None in the paper (no Table 12 entry; §3.5 reports a related 17.944× waveguide asymmetry).

### 4.8 Remark 3.10 (Discrete Hyperbolic Bulk Geometry of the $b_{\rm rg}=2$ Pyramid) — p. 14

**(a) Restatement.** Thm 3.9 holds strictly on uniform horizontal sublattices (and uniform 3D cubic grids). The pyramid
itself has no flat Euclidean 3D continuum limit along $z$: horizontal spacing doubles per layer, so the discrete metric
scales as $ds^2\sim2^{-2z}(dx^2+dy^2)+dz^2$ — a discrete hyperbolic 3-space ($\mathbb H^3$/AdS$_3$-slice) renormalisation bulk.

**(b) Meaning.** Distances along $z$ are "logarithmic" in base distance: the pyramid is a tree-like hyperbolic space,
which is exactly why its diameter is $O(\log L)$.

**(c) Proof.** None (remark).

**(d) Assessment.** Correct qualitative statement and an honest caveat; with $x,y$ in base-lattice units, every edge has unit
length in this metric, which is $\mathbb H^3$ in horospherical coordinates with curvature $-(\ln2)^2$ (standard observation for
quadtrees/MERA/multigrid). On horizontal sublattices the continuum limit is 2D ($\mu=1,2$), so the 3D statement of Thm 3.9 applies
only to a hypothetical cubic grid, not to $\mathcal K$.

---------------------------------------------------------------------------------------------------------------------

## 5. Independent verification summary (scripts in `../reader-scripts/verifB/`)

| Script | What it checks | Result |
|---|---|---|
| `complex.py`, `check_prop32.py` | builds $\mathcal K$; counts, degree, BFS diameter, sphere boundaries, Euler char | all Prop 3.2 bounds hold on 16 sizes; χ = 1; cells A/B/C have 5/5/6 faces, boundaries are 2-spheres |
| `unused_faces.py` | plaquettes bounding no 3-cell | 0 for square/power-of-two; 1 for 5×3, 3×2, 33×20; 127 for 257×3 |
| `check_spectral.py` | (3.1) with Haar O(d) links | holds; max 16.10 w_max for U ≡ −I (bound 18) |
| `check_bianchi.py` | (3.15), all cells, A.3 orderings | ~5–6e-15 (SO(6)); also holds for GL(6) |
| `check_typeC_flatwalls.py` | Cor 3.6(3) | F_top = F_bot^{-1} to 3e-15 |
| `check_thm34.py` | G skew, zero work, dL/dt identity | exact to FD precision |
| `check_gauge33.py` | §3.3 invariances | ΔE_s = 5.7e-14, ΔE_YM = 0.0 |
| `check_thm37.py` | (3.16)–(3.19), flat zero, gauge, quadratic bound | FD max err 5.5e-11; all hold |
| `check_mhfatrg.py`, `check_zero_mode_sizes.py` | zero mode, λmax(M⁻¹K), storage | zero mode only for power-of-two bases; λmax saturates ≈ 8.8; storage >8 NK₀d_h² for 257², O(N log N) for strips |
| `check_thm39.py` | (3.23), expansion orders, sign of (3.22) | (3.23) correct; remainders O(a); (3.22) sign reversed |

---------------------------------------------------------------------------------------------------------------------

## 6. Consolidated concerns (my assessment)

1. **[major] Vertical-edge typing / sector bookkeeping (Def 3.3 + Thm 3.7).** $U_{ij}\in G_z$ is ill-typed when head counts change
   between layers; how the three sectors map onto scaling/wavelet slots, and how $E_{\rm YM}$, $E_{\rm disc}$, $E_{\rm anchor}$, gates and
   $G(U)$ act on two-slot vertical links and inter-layer plaquettes, is never specified; §5 uses $d_z=K_zd_h$. Blocks an
   unambiguous implementation.
2. **[major] Sign of (3.22).** Both the YM and the current terms have the sign of gradient *ascent* (and the current a factor 2);
   as printed the continuum gauge equation is a backward heat flow.
3. **[major] Relative $a$-scaling in Thm 3.9** (YM force $O(a^2)$ vs current $O(a^{-1})$ under the stated couplings) — the
   coefficients of (3.22) are not actually derived; and the theorem concerns a cubic lattice, not $\mathcal K$.
4. **[minor] Thm 3.7 zero mode requires power-of-two bases** (no exact zero mode at 15×15, the paper's own benchmark size).
5. **[minor] Thm 3.7 storage**: strict constants fail with ceilings (257×257 → 8.15), $O(N)$ fails for elongated grids
   ($O(N\log N)$); A.4's "≤ N/4^{z+1} blocks" false.
6. **[minor] Def 3.1 slab partition fails** where a layer collapses to width 1 (free plaquettes; no Bianchi constraint).
7. **[minor] "Exact local gauge invariance"** holds only for $E_s^\parallel$, the gate argument and $E_{\rm YM}$; $E_{\rm disc}$, $E_{\rm anchor}$,
   $E_{\rm pot}$ (non-isotropic $A^{\rm comp}$), $E_{\rm cell}$, $E_{\rm mc}$ and the shared templates break it, so the dynamics is not gauge covariant.
8. **[minor] Bianchi "verification" is vacuous** as a test of content (free-group identity); "global conservation law",
   "closed dual flux loops" and "minimality of 3+1D" overstate; the third dimension is the RG scale.
9. **[minor] Thm 3.9 details**: stray $x$ in $\kappa$; $O(a)$ not $O(a^2)$; "strictly hyperbolic" with repeated roots; YM flow only
   degenerate-parabolic; coupled system not finite-speed.
10. **[minor] Prop 3.8** proof is an assertion; $K$ undefined; equivariance only for the bulk stencil; global dyadic symmetry vacuous.
11. **[minor] Thm 3.4 scope**: only RELAX ($J\equiv0$, no latches); boundedness below not shown ($E_{\rm cell}$ cubic, $\lambda^{(1)}=0$).
12. **[minor] Table 2 / §3.2 loose ends**: $\mu_U^{\rm sig}$ "Slow prior" undefined; fast vs slow head assignment unspecified;
    $K_m(z),K_c(z)$ schedule unspecified; vertical gates have no role; $\epsilon_{\rm mem}$ used before definition (3.25).
13. **[minor] Ledger cross-reference**: Table 12 attributes Thm 3.7's slot-Bianchi residuals to Thm 3.5; Prop 3.2, Thm 3.4, Prop 3.8,
    Thm 3.9 have no ledger entries.
14. **[cosmetic]** rendering glitches (§0); notation overloads ($\kappa_a$/$\kappa_{ij}$/$\tilde\kappa_\mu$; $\mathcal C$ = 3-cells and clause
    set; $K_0$ = base head count and, in §4, the operator $-\Delta_U$; $K(v)$ kinetic energy vs $K$ stiffness; $\alpha,\beta$ = child
    indices and couplings; $s$ in $E_s^\parallel$).

---------------------------------------------------------------------------------------------------------------------

## 7. Notation glossary (my range)

| Symbol | Meaning |
|---|---|
| $b_{\rm rg}=2$ | dyadic RG blocking factor |
| $X_0,Y_0$; $L=\max(X_0,Y_0)$; $N=X_0Y_0$ | base grid size, linear size, pixel count |
| $Z=\lceil\log_2L\rceil+1$ | number of layers, $z=0..Z-1$ (apex at $Z-1$) |
| $X_z=\lceil X_0/2^z\rceil$, $Y_z$ | layer sizes |
| $\mathcal K=(\mathcal V,\mathcal E,\mathcal P,\mathcal C)$ | cellular complex: vertices, edges, plaquettes, 3-cells |
| $\mathcal E_\parallel,\mathcal E_\perp$ | horizontal / vertical (parent–child) edges |
| $\mathrm{ch}(P)$ | dyadic child block of parent $P$ (≤4 vertices) |
| $\mathcal P_\parallel,\mathcal P_\perp^{\rm tri},\mathcal P_\perp^{\rm trap}$ | squares, intra-block triangles, inter-block trapezoids |
| $\mathcal C_{\rm pyr},\mathcal C_{\rm wedge},\mathcal C_{\rm frust}$ | Type A pyramids, Type B wedges, Type C frustum-cubes |
| $V_\Omega=\vert \mathcal V\vert $ | vertex count |
| $-\Delta_U$ | weighted connection Laplacian |
| sig, mem, comp; $s$ | sectors: waveguide, discrete memory, continuous reasoning; sector index |
| $d_{\rm sig},d_m,d_c\in\{4,6,8\}$; $d_h=\max$ | head dimensions |
| $K_m(z),K_c(z)$; $K_z$, $K_0$ | mem/comp head counts; MH-FatRG heads at layer $z$ ($K_{z+1}=2K_z$), base heads |
| $d_z=d_{\rm sig}+K_md_m+K_cd_c$ | fibre width (but §5: $d_z=K_zd_h=d_02^z$) |
| $G_z$, $\mathfrak g_z$ | product gauge group $SO(d_{\rm sig})\times SO(d_m)^{K_m}\times SO(d_c)^{K_c}$ and its Lie algebra |
| $\rho:S_5\hookrightarrow SO(6)$ | $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\mathrm{sgn}\,\sigma)$ |
| $B_d^+$ | signed permutation matrices with det +1 (zero set of $E_{\rm disc}$) |
| $\phi_i,v_i$ | matter field and velocity |
| $U_{ij}$ ($i\leftarrow j$), $U_{ji}=U_{ij}^T$ | parallel transport from $j$ to $i$ |
| $q_e^{(s)}$, $\tilde w_e^{(s)}=\sigma(q)$, $w_e^{(s)}$ | gate logit, gate probability, conductance in $(w_{\min},w_{\max})$ |
| $L=K+E$, $K(v)$, $M_i$ | Lyapunov functional, kinetic energy, mass matrix |
| $m^{\rm fast}=4^z\tau_0^2$, $m^{\rm slow}=4^z\tau_0^2e^{2\alpha_\tau z}$ | depth-stratified masses |
| $\lambda_i^{(s)},A_i^{(s)},\alpha^{(s)}(z)$ | Higgs quartic, quadratic (symmetric) matrix, isotropic coefficient |
| $c^2$ | strain stiffness |
| $H_p^{(r)}$, $H_p^{{\rm base},(r)}$, $\beta_{\rm comp}(z)$ | plaquette holonomy, curvature template, Wilson coupling |
| $\mu_{\rm disc}$, $\mu_U$, $c_U=1.1$, $U^{\rm base}$ | crystal strength, anchor strength, anchor offset, anchor template |
| $\mu_w(z)$, $\tilde w^{\rm base}$, $D_{\rm KL}$ | gate-prior strength, base gate, binary KL |
| $\kappa_a,\sigma_{a,r},e_{a,r},i_{a,r}$ | clause weight, literal sign, probe direction, literal vertex ($E_{\rm cell}$) |
| $\gamma_{\rm mc},W_{\rm mc}$; $\Omega_{\rm read},\Omega_{\rm hipp}\subset\mathcal V_0$ | read-out coupling; surface ports |
| $\epsilon_{\rm mem}$ | mem lock parameter, (3.25); lock iff $<1/2$ |
| $\Gamma_i=\mathrm{blockdiag}(\gamma^{(s)}_iI)$; $\eta_q,\eta_U$ | damping; relaxation rates |
| $J_i(t)$ | external surface drive |
| $G(U)$, $\Omega_i^{\rm gyro}$, $\kappa_{ij}$ | gyroscopic operator, on-site skew term, antisymmetric chiral flux |
| $\mathrm{skew},\mathrm{sym}$; $\mathrm{grad}_U$ | (anti)symmetric parts; Riemannian gradient on $SO$ |
| $\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs}/\mathcal R_{\rm task}$ | READ-phase residual channels |
| $\tilde H_{p_m}$, $U(\gamma_m)$ | whiskered (lasso) holonomy, transport along whisker |
| $H(v_0,\dots,v_{k-1})$ | $U_{v_0v_{k-1}}\cdots U_{v_1v_0}$ |
| $W_1..W_5$; $S_1..S_4,F_{\rm top},F_{\rm bot}$ | Type B / Type C face holonomies in A.3 |
| $\mathcal S_0,\mathcal S_1$; $\phi_P^{(0)},\phi_P^{(1)}$ | scaling / wavelet slots and parent fields |
| $U^{(0)}_{P,c},U^{(1)}_{P,c}$; $\varepsilon_c$; $r_P^{(1)}$ | two-slot vertical links; Haar signs; wavelet residual |
| $w_\parallel(z),w_\perp(z)$ | horizontal / vertical weights, $\propto4^z$ |
| $z_{\rm asym}$, $U^{\rm base}_\infty$, $\Theta$ | depth beyond which templates are tied; asymptotic template; parameter set |
| $\gamma(z)=4^z\gamma_0e^{-\alpha_\gamma z}$ | depth damping |
| $a$, $A_\mu$, $D_\mu$, $F_{\mu\nu}$ | lattice spacing, gauge potential, covariant derivative, field strength |
| $c^2_{\rm lat}=c^2_{\rm phys}/a^2$, $\beta=g_{\rm YM}^{-2}a^{-1}$, $w_0$ | continuum couplings |
| $\tilde\kappa_\mu$; $\omega_\pm$, $v_\pm$ | continuum chiral flux; characteristic roots; directional speeds |

---------------------------------------------------------------------------------------------------------------------

## 8. Cross-references

* Thm 3.21 (§3.5, A.13) — isotropic $A^{\rm mem}$ / read-out restricted to $\Omega_{\rm read}\cup\Omega_{\rm hipp}$.
* Prop 3.20 (§3.5, A.12) — anchor default $c_U=1.1$, KL-gate equilibrium, peak torque 155.38° (= arccos(−1/1.1)).
* Thm 3.11, Lemma 3.12 (§3.4, A.6) — why $\beta^{\rm mem}=\mu_U^{\rm mem}=0$, $\mu^{\rm comp}_{\rm disc}=0$; $E_{\rm disc}$ zero set $B^+_d$ and gradient.
* Thm 3.14 / (3.25) (§3.4, A.7) — definition of $\epsilon_{\rm mem}$ and the lock threshold $\epsilon_{\rm mem}<1/2$ (Table 2).
* §3.5 Thm 3.17 — mass-normalised damping $\tilde\gamma(z)=(\gamma_0/\tau_0^2)e^{-(\alpha_\gamma+2\alpha_\tau)z}$ uses (3.20); gyroscopic waveguiding uses (3.13), (3.23).
* §4.2 — $E^\perp_{\rm AG\text{-}RG}$ generalises (3.16); §4 reuses $K_0:=-\Delta_U$ (notation clash).
* §5.1/A.14 — $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\mathrm{sgn}\sigma)$; Rodrigues write $R(\hat a,\hat b,\theta)$; $E_{\rm cell}^{(3)}$ 3-SAT encoding (B.3).
* §5.2 Thm 5.9(iii) (p.31) — MH-FatRG bisection $Ld_0\log_2L$, φ-state < 2Nd₀, U-memory < 8NK₀d_h²; verification at L = 256.
* §5.4 (p.34) — $\mathcal R_{\rm curv}=\|H_{\rm frust}-I\|_F^2$; 15×15 → 45×45 zero-shot extrapolation (Prop 3.8(i)).
* §6 — WRITE phase (critically damped sig wavepackets, latches), $O(\log L)$ multigrid relying on Thm 3.7's zero mode; §6.4 restates (3.20) with $V_z$.
* §7.1 Table 12 (p.47) — ledger rows for Thms 3.5, 3.7, 3.14, 3.21, Prop 3.20.
