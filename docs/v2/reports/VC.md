> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# VC

## Summary

We checked the v2.0 outline's §4.3 representation theory, the Gate-4 theorems A.1–A.3 and the §5 resonance spectra. Most of the algebra is correct. One number is wrong (the d_m = 8 resonance gap), and two arguments claim more than they show (the readiness gate and the codebook cost).

**Correct as stated**
- **Thm A.1:** S5 has exactly the 7 listed monomial atoms of degree <= 8, induced from S5, A5, S4 and F20. The labelling is consistent once 5+ is defined as the 5-dim irrep with character +1 on transpositions; the action on the 6 Sylow-5 subgroups is then 1+ + 5-.
- **Faithful SO(6) representations:** exactly the 4 listed.
- **Faithful SO(8) representations:** exactly the 12 listed, 6 monomial and 6 not, counted up to isomorphism. Up to SO(8)-conjugacy there are 15, because the three 4+4 classes each split in two.
- **Floors:** one definition reproduces all of them: the minimum over orthonormal bases of the crystal energy (divided by mu) averaged over the 120 group elements. Exact values:
  - 1± + 5± (and 3·1± + 5±): (1703 - 208√6)/3125 = 0.38192196. This is not (3 - √5)/2 = 0.381966; the difference is far above the optimiser error.
  - The three 4+4 classes: (57 - 3√5)/80 = 0.62864745.
  - 1+ + 1- + 6: 0.6 to 12 digits; exact 3/5 is not proved.
  - These values are global minima only numerically (many random starts); there is no lower-bound proof.
- **Floor = 0 iff monomial:** proved.
- **Thm A.2:** the determinant identity, the vanishing of F3 on 4-, the two-branch fix and the D_odd splitting are correct.
- **Thm A.3:** the double Cayley map is onto SO(d), and both factors can be chosen with norm at most 1.
- **d_m = 6 resonance:** gap (0.5, 1) with tau = 0.75 is correct.

**Correct only with conditions**
- **C_skew kernel:** it separates exactly when the squares of the sampled elements generate a subgroup transitive on the 5 letters. That holds for any strictly positive weights, but fails for some partial coverage (e.g. only involutions).
- **F3 vanishing on 4-:** holds only for balanced sampling of the whole group. Under Zipf or partial coverage F3 is nonzero, and its maximisers are only approximately the monomial directions.

**Wrong or overstated**
- **d_m = 8 resonance gap:** it is (0.625, 1), not (0.75, 1). This holds for both rho(S5) < rho(S7) < B8+ and rho(S7) < B8+. tau = 0.875 still separates, but it is off-centre (the midpoint is 0.8125). In general the gap is (1 - 3/d_m, 1).
- **Readiness gate:** underdetermined, because S1_tok_exact is not defined. What it provably gives is that each 4×4 block is invertible with a stable determinant sign. Under a natural reading, families exist that pass the gate yet are far from a homomorphism or carry wrong parity labels. "Eradicates homomorphism collapse" is therefore an empirical claim, not a theorem.
- **Codebook cost:** "3.35 GB" is the FP64 11×11 codebook of S10 (3.51 GB) mislabelled; 3350 MiB was written as GB. The timing is plausible on a CPU. But exact projection onto rho(S_k) needs no codebook: assignment decoding takes microseconds to 0.23 ms at k = 10, and the outline itself uses it in IF3. The "factorial wall" therefore does not favour regeneration over hard projection.

**Additional findings**
- Basis alignment by gradient descent on the crystal energy gets stuck often, even for monomial classes; the spurious minima sit at the non-monomial floor values.
- A linear 1-of-5 readout can be exact only if 4+ is a constituent. So at d_m = 8, Stage-1 exactness does not rule out the non-monomial 4+4 classes; the gate rejects them only incidentally in random bases.

All scripts and outputs are in ../scripts/VC/ (outputs in its outputs/ subfolder).

## VC-1 [verified] (sev medium) — v2.0 §4.3 item 1 (Thm A.1)

**Claim.** The real monomial (signed-permutation) indecomposable atoms of S5 of degree <= 8 are exactly 7: 1+, 1-, 1+ + 1-, 1+ + 4+, 1- + 4-, 1+ + 5-, 1- + 5+.

**Method.** Proof plus exhaustive computation. A transitive signed-permutation representation is Ind_H^S5 chi with chi: H -> {+1,-1}. The script enumerated all 156 subgroups of S5 (19 conjugacy classes) and every sign character of each subgroup of index <= 16. It computed the induced characters, decomposed them into irreducibles, and built the signed-permutation matrices explicitly (homomorphism and character checked).

**Evidence.** Subgroups of index <= 8 are S5, A5, S4 and F20 only; S5 has no subgroups of order 15, 30 or 40. Their sign characters number 2, 1, 2 and 2, giving 7 induced representations: 1+; 1-; 1+ + 1- (from A5); 1+ + 4+ and 1- + 4- (from S4); 1+ + 5- and 1- + 5+ (from F20). For every one the explicit matrices reproduce homomorphism and character with error 0. Labelling: we call 5+ the 5-dimensional irreducible with character +1 on a transposition (Specht module S^(3,2)). The conjugation action on the 6 Sylow-5 subgroups has character (6,0,2,0,0,2,1) = 1+ + 5-, and Ind_F20(sgn) = 1- + 5+. The outline's list therefore uses this labelling consistently; with the opposite labelling its SO(6) list would contain representations with det = sgn. The next atoms appear only at degree 10 (e.g. 4+ + 6, 1+ + 4+ + 5+), then at 12 and 15.

**Corrected.** Correct as stated, with 'atom' meaning a transitive signed-permutation representation Ind_H chi ([S5:H] <= 8, chi: H -> {+-1}), counted up to isomorphism. Two points should be made explicit. (1) 5+ denotes the 5-dimensional irreducible with character +1 on transpositions; the Sylow-5 permutation module is then 1+ + 5-. (2) The atom 1+ + 1- is isomorphic to the sum of the two degree-1 atoms, so 6 atoms already generate every monomial representation of degree <= 9.

**Scripts.** ../scripts/VC/s5lib.py, ../scripts/VC/vc1_atoms.py, ../scripts/VC/outputs/vc1_atoms.txt

## VC-2a [verified] (sev medium) — v2.0 §4.3 item 1 (Thm A.1 consequences, SO(6))

**Claim.** S5 has exactly 4 faithful representations into SO(6): 1+ + 1- + 4+ and 1+ + 1- + 4- (monomial, floor 0), and 1+ + 5+ and 1- + 5- (non-monomial).

**Method.** Enumeration of all 6-dimensional representations by irreducible multiplicities. Determinant: det(rho) = sgn^(m(1-)+m(4+)+m(4-)+m(5-)+m(6)), read off a transposition, which has (dim - chi(t))/2 eigenvalues -1 per irreducible. Faithful iff A5 acts nontrivially (the normal subgroups are 1, A5 and S5). Monomiality is tested by decomposing into atoms.

**Evidence.** The faithful det=+1 classes are exactly 1- + 5-, 1+ + 5+, 1+ + 1- + 4-, 1+ + 1- + 4+. The irrep 6 alone has det = sgn. 1+ + 1- + 4+ = 1- + (1+ + 4+) is the v1.1 embedding diag(P_sigma, sgn sigma). 1+ + 1- + 4- = 1+ + (1- + 4-) is diag(sgn(sigma) P_sigma, 1). 5+ occurs only in the atom 1- + 5+ and 5- only in 1+ + 5-, so 1+ + 5+ and 1- + 5- are not monomial. Every class has a 1-dimensional summand, so O(6)- and SO(6)-conjugacy coincide.

**Corrected.** Correct.

**Scripts.** ../scripts/VC/vc2_faithful.py, ../scripts/VC/outputs/vc2_faithful.txt

## VC-2b [verified_with_caveats] (sev low) — v2.0 §4.3 item 1 (Thm A.1 consequences, SO(8))

**Claim.** S5 has exactly 12 faithful representations into SO(8): 6 monomial (including 3*1+ + 1- + 4+ and a Sylow-5 atom) and 6 non-monomial (1+ + 1- + 6; three of type 4 + 4; 3*1+ + 5+ and 3*1- + 5-).

**Method.** Same enumeration and atom decomposition as VC-2a. The script also checked whether each O(8)-class splits into two SO(8)-classes: this happens iff the centraliser in O(8) lies in SO(8), i.e. iff no constituent has odd dimension (all S5 irreducibles are of real type).

**Evidence.** Monomial (6): 3*1+ + 1- + 4+ (= rho(S5) < rho(S7) < B8+), 3*1+ + 1- + 4-, 1+ + 3*1- + 4+, 1+ + 3*1- + 4-, 2*1+ + 1- + 5- (contains the Sylow-5 permutation atom 1+ + 5-), and 1+ + 2*1- + 5+. Non-monomial (6): 1+ + 1- + 6, 2*4+, 4+ + 4-, 2*4-, 3*1+ + 5+, 3*1- + 5-. The three 4+4 classes have no odd-dimensional constituent, so each splits into two SO(8)-conjugacy classes: 15 SO(8)-classes in total. Counts of isomorphism classes for d = 5..16: 3, 4, 8, 12, 18, 28, 36, 48, 63, 80, 106, 133.

**Corrected.** Exactly 12 faithful representations S5 -> SO(8) up to isomorphism (equivalently up to O(8)-conjugacy): 6 monomial and 6 non-monomial, as listed. Up to SO(8)-conjugacy there are 15, because 2*4+, 4+ + 4- and 2*4- each split into two classes with the same floor.

**Scripts.** ../scripts/VC/vc2_faithful.py, ../scripts/VC/outputs/vc2_faithful.txt

## VC-3a [verified] (sev medium) — v2.0 §4.3 item 1 (floors 0.381922 / 0.600000 / 0.628647 / 0)

**Claim.** Irreducible crystal floors: 0.381922 for 1+-5+ type (and 3*1+-5+ type), exactly 0.600000 for 1+ + 1- + 6, 0.628647 for 4 + 4, and 0 for the monomial representations.

**Method.** The outline gives no definition, so several were tested. Many-start Riemannian L-BFGS over O(d) with exact gradients (80 to 300 random Haar starts per class). Alternative normalisations (no 1/4, divided by d, min-max over g, mean over g != e) were also optimised or evaluated. The optimal frames were identified and rebuilt exactly in sympy.

**Evidence.** The matching definition is floor(rho) = min over Q in O(d) of (1/120) sum over g in S5 of E_disc(Q rho(g) Q^T)/mu_disc = min_Q mean_g Delta4/4, with Delta4(X) = d - sum X_ab^4. It reproduces every number. 1+ + 5+ and 1- + 5-: 0.381921962720 (18/150 and 16/150 hits, |grad| 3e-8). 3*1+ + 5+: same value (5/80 and 15/200 hits); the extra trivial summands do not help. 1+ + 1- + 6: 0.600000000000 (16/80 and 41/200 hits). 2*4+ and 4+ + 4-: 0.628647450844 (28/80 and 16/80 hits). All monomial classes reach 0. The other normalisations do not match: mean Delta4 gives 1.5277 / 2.4000 / 2.5146; divided by d, 0.2546 / 0.3000 / 0.3143; min-max/4, 0.4583 / ~0.742 / ~0.786; mean over g != e /4, 0.3851 / 0.6050 / 0.6339. Exact frames: in the 5+ block, F20 acts by signed permutations, Delta4 = 0 on F20 and (40872 - 4992 sqrt6)/15625 = 1.8332254 on the other 100 elements (one double coset), so floor = (1703 - 208 sqrt6)/3125. In each 4-block, S4 acts by permutations and Delta4 = (57 - 3 sqrt5)/32 on 96 elements, so floor(4+4) = (57 - 3 sqrt5)/80. The value 0.381922 is not (3 - sqrt5)/2 = 0.381966: the gap of 4.4e-5 is about 10^7 times the optimisation error.

**Corrected.** State the definition: floor(rho) := min over orthonormal bases Q of the group-averaged crystal energy (1/|G|) sum_g E_disc(Q rho(g) Q^T)/mu_disc. Values are (1703 - 208 sqrt6)/3125 = 0.38192196 for 1+-5+ and 3*1+-5+ types; 3/5 to 12 digits for 1+ + 1- + 6; (57 - 3 sqrt5)/80 = 0.62864745 for all three 4+4 classes; 0 iff monomial. The 0.3819 and 0.6286 values are attained by explicit frames, and the 0.6 value by numerically found frames. That these are global minima is established only numerically (multi-start), with no lower-bound proof. 'Exactly 0.600000' is a numerical statement; its minimisers form a continuous family.

**Scripts.** ../scripts/VC/floorlib.py, ../scripts/VC/vc3_floors.py, ../scripts/VC/vc3b_exact.py, ../scripts/VC/vc3c_altdefs.py, ../scripts/VC/explore/x2_structure.py, ../scripts/VC/outputs/vc3_floors_1p5p_1m5m_150starts.txt, ../scripts/VC/outputs/vc3_floors_3x1p5p_1p1m6_200starts.txt, ../scripts/VC/outputs/vc3_floors_1p1m6_2x4p_80starts.txt, ../scripts/VC/outputs/vc3_floors_4p4m_3x1p5p_80starts.txt, ../scripts/VC/outputs/vc3b_exact.txt, ../scripts/VC/outputs/vc3c_altdefs.txt

## VC-3b [verified] (sev low) — v2.0 §4.3 item 1 / §10.2 item 1 (floor 0 iff monomial)

**Claim.** (Task) A representation is monomial in some orthonormal basis iff its floor is 0.

**Method.** Proof, plus a numerical check of the frame-tensor identity and an optimiser sanity check on monomial classes.

**Evidence.** Delta4(X) >= 0 on O(d), with equality iff X is a signed permutation, because each unit column satisfies sum x^4 <= max x^2 * sum x^2 <= 1. O(d) is compact, so the minimum is attained; floor 0 then forces every Q* rho(g) Q*^T into B_d. Monomial in an orthonormal basis is equivalent to rho being a sum of Ind_H chi: decompose by orbits on lines; orthogonal equivalence follows from the polar decomposition. Identity: mean_g Delta4(Q rho(g) Q^T) = ||(1 - Pi_G) T_Q||^2 with T_Q = sum_a q_a^(x4); checked to 8e-15. The optimiser reaches 0 on all monomial classes. Additional finding: the landscape has spurious local minima even for monomial classes. Only 13/40, 19/40, 7/40 and 4/40 random starts reach 0 for 1+ + 1- + 4+, 3*1+ + 1- + 4+, 2*1+ + 1- + 5- and 1+ + 2*1- + 5+. Their local minima sit at non-monomial floor values (e.g. (57 - 3 sqrt5)/40 = 1.2573 for 1+ + 1- + 4+). Plain Delta4-gradient alignment is therefore unreliable.

**Corrected.** True, for both the mean-over-g and the max-over-g definitions: floor(rho) = 0 iff rho is isomorphic to a direct sum of Ind_H chi with chi: H -> {+-1}. For d <= 9 this means rho is a sum of the Thm A.1 atoms.

**Scripts.** ../scripts/VC/vc3d_identity.py, ../scripts/VC/outputs/vc3d_identity.txt, ../scripts/VC/outputs/vc3_floors_monomial_40starts.txt

## VC-4a [verified_with_caveats] (sev low) — v2.0 §4.3 item 2 (Thm A.2, C_skew)

**Claim.** C_skew = sym(sum_n w_n (R_n - R_n^T)^T (R_n - R_n^T)) separates Q4 (4+- block) from Q_comp exactly under any weight tilt; its kernel is the sum of the 1-dimensional isotypic components.

**Method.** Proof (kernel = fixed space of the subgroup generated by squares), plus computation in random bases with uniform, random-positive, Zipf, involution-only, single-3-cycle, adversarial 48-element and random partial supports.

**Evidence.** For orthogonal R, (R - R^T)^T (R - R^T) = 2I - R^2 - (R^2)^T, so the sym is redundant. For w >= 0, x^T C x = sum w_n |(R_n - R_n^T) x|^2, hence ker C = Fix(<g_n^2 : w_n > 0>). On 4+- this fixed space has dimension (#orbits on the 5 letters) - 1. With uniform, random positive or Zipf(1.2) weights the kernel equals the 1-dimensional isotypic part exactly: null eigenvalues <= 5e-14, and the uniform gap is 1.5 = 2(1 - 1/4). Failures: a support of involutions gives C = 0; a single 3-cycle gives dim ker 4 at d=6; the 48 elements whose square fixes a letter (H = A4) give dim ker 3 at d=6 and 5 at d=8. Random supports of size k fail with frequency 0.50 (k=2), 0.25 (3), 0.12 (4), 0.046 (5), 0.002 (8), 1e-4 (12), 0 (20 and 40).

**Corrected.** For non-negative weights, ker C_skew = Fix(<g_n^2 : w_n > 0>). It equals the sum of the 1-dimensional isotypic components iff the squares of the supported elements generate a subgroup transitive on the 5 letters, i.e. one containing a 5-cycle. This holds for every strictly positive weight tilt, but not for arbitrary partial coverage (e.g. supports consisting of involutions, or of the 48 elements whose square fixes a letter).

**Scripts.** ../scripts/VC/vc4_thmA2.py, ../scripts/VC/outputs/vc4_thmA2.txt

## VC-4b [verified] (sev low) — v2.0 §4.3 item 2 (Thm A.2, det identity)

**Claim.** Exact identity det(M_n^-) M_n^- = M_n^+.

**Method.** Proof plus check on all 120 elements in a random basis.

**Evidence.** det rho_4+(g) = det rho_4-(g) = sgn(g), since 4 is even. With M^- = sgn(g) M^+ in a common basis, det(M^-) M^- = sgn(g)^2 M^+ = M^+; numerical error 2.2e-15. In general det(rho) rho = rho (x) det(rho), and the identity is basis independent.

**Corrected.** Correct, with M_n^{+-} := rho_{4+-}(g_n) in a common basis, rho_4- = sgn (x) rho_4+.

**Scripts.** ../scripts/VC/vc4_thmA2.py

## VC-4c [verified_with_caveats] (sev low) — v2.0 §4.3 item 2 (Thm A.2, F3 collapse and two-branch fix)

**Claim.** The cubic moment F3(x) = mean_n (x^T M_n x)^3 vanishes identically on 4- (the 'F3 = 0 collapse'); maximising F3 on both {M_n} and {sgn(det M_n) M_n} removes the collapse.

**Method.** Proof via Sym^3(4+) = 1+ + 2*4+ + 5+ + 6 (character formula, no 1- constituent), plus numerics under uniform, Zipf(1.2) and partial-coverage weights.

**Evidence.** F3(x) = <x^(x3), P x^(x3)> with x^(x3) in Sym^3 V. For 4- = sgn (x) 4+ this picks out the sign-isotypic part of Sym^3(4+), which is 0, so F3 is identically 0 for the uniform measure (max |F3| = 5e-17 over 2000 unit x). On 4+, F3 is a multiple of p3(Bx)^2 (power sum on the sum-zero hyperplane); its maximisers are exactly the +- simplex vertices, i.e. the monomial directions (max 3/16; all maximisers within 3e-5). The branch sgn(det M_n) M_n maps 4- onto 4+ exactly. Caveat: the identical vanishing requires balanced sampling. Zipf(1.2) weights give max|F3| on 4- of 0.27 to 0.37, and uniform weights on 40 random elements give 0.15. Under such weights the F3 maximisers on 4+ deviate from the simplex vertices by 0.1 to 1.3 degrees, and by 52 degrees in one Zipf instance.

**Corrected.** For the uniform measure on S5 (or a de-duplicated stream with full coverage), F3 vanishes identically on 4- because Sym^3(4+) has no sign component. The branch sgn(det M_n) M_n turns 4- into 4+, whose F3 maximisers are the monomial (simplex) directions. For tilted or partially covered streams F3 on 4- is not zero and the maximisers are only approximately monomial. The step then needs de-duplication, as §10.2 item 3 acknowledges, or a subsequent snap.

**Scripts.** ../scripts/VC/vc4_thmA2.py, ../scripts/VC/vc4b_f3_coverage.py, ../scripts/VC/outputs/vc4b_f3_coverage.txt

## VC-4d [verified] (sev low) — v2.0 §4.3 item 2 (Thm A.2, D_odd)

**Claim.** D_odd = sym(mean_{det M_n < 0} Q_comp^T R_n Q_comp) splits the complement Q_comp.

**Method.** Proof plus computation on exact representations and on representations with 2-degree and 8-degree noise, for 1+ + 1- + 4+-, and 3*1+ + 1- + 4+.

**Evidence.** On Q_comp, rho(g) = diag(I, sgn(g) I) depends only on parity, and det M_n = sgn(g_n) for both 4+ and 4-. Hence {det M_n < 0} is exactly the set of odd elements and D_odd = P_1+ - P_1-. Eigenvalues are [-1, 1] and [-1, 1, 1, 1] exactly; with 2-degree / 8-degree noise they are +-0.9997 / +-0.996, and the parity labels from det signs remain correct.

**Corrected.** Correct. D_odd = P_{1+} - P_{1-} exactly whenever Q_comp is exact and at least one odd element is sampled.

**Scripts.** ../scripts/VC/vc4_thmA2.py

## VC-5a [verified] (sev medium) — v2.0 §4.3 item 3 (Thm A.3, double Cayley)

**Claim.** The double Cayley parametrisation R = C(A1) C(A2), C(A) = (I - A)^{-1}(I + A), is surjective onto SO(d).

**Method.** Proof via the principal square root, plus numerical reconstruction of 1,880 rotations for d = 4, 6, 8 and 16. These include adversarial rotations with eigenvalue -1 of every even multiplicity, and small perturbations of them.

**Evidence.** The image of a single C is {R in SO(d) : -1 is not an eigenvalue}: R + I = 2(I - A)^{-1}, with inverse A = (R - I)(R + I)^{-1}. Near a rotation by pi - eps, ||C^{-1}(R)||_2 = 2/eps (measured 2e2, 2e4, 2e6). For surjectivity, write R = S S with S the principal square root (angles halved; each pair of -1 eigenvalues becomes a pi/2 rotation). S has no eigenvalue -1, so S = C(A) and R = C(A) C(A), with ||A||_2 = tan(theta_max/4) <= 1. Maximum reconstruction error 5.3e-13; max ||A||_2 = 1.000000.

**Corrected.** Correct. Moreover every R in SO(d) has a representation with A1 = A2 and ||A_i||_2 <= 1. The single Cayley map misses exactly the rotations with eigenvalue -1, near which its inverse blows up like 2/eps.

**Scripts.** ../scripts/VC/vc5_cayley.py, ../scripts/VC/outputs/vc5_cayley.txt

## VC-5b [underdetermined] (sev medium) — v2.0 §4.3 item 3 (Thm A.3, readiness gate)

**Claim.** Ready = (S1_tok_exact = 120/120) and (min_n sigma_min(Q4^T R_n Q4) >= 0.50) is a 100% label-free gate that eradicates the homomorphism collapse caused by lagging odd permutations.

**Method.** The outline does not define S1_tok_exact (readout, probes, data), so the guarantee cannot be pinned down. We proved what the gate does imply, built counterexamples under an explicit reading, and checked which representation classes admit exact Stage-1 readouts. Reading tested: Stage-1 logits are W_read R_g v_init, the label is g(0), and Q4 is the top-4 eigenvectors of C_skew.

**Evidence.** Proved: the singular values of Q4^T R Q4 are the cosines of the principal angles between span Q4 and R span Q4. The gate therefore means every R_n moves the Q4-plane by at most 60 degrees, so |det M_n| >= 1/16 and sign det M_n is stable under any perturbation with ||dR||_2 < 1/2 (Weyl; 2000 random tests, minimum sign product 0.42). Not implied, under the tested reading: R'_g = rho(g) Z_g with Z_g in Stab(v_init) preserving the blocks passes Ready (120/120, sigma_min = 1) with homomorphism defect max ||R'_gh - R'_g R'_h||_2 = 2.0 (the maximum possible). A second variant flips det(M_n) on 30 odd elements, giving 30 parity mislabels for D_odd. Schur orthogonality: a linear 1-of-5 readout can be exact only if 4+ is a constituent (best worst-case margins 0.559 versus 0.000). So at d=8, Stage-1 exactness does not exclude the non-monomial classes 2*4+ and 4+ + 4- (floor 0.628647). For those classes C_skew = 1.5 I has no kernel, and the gate statistic was 0.00 to 0.02 in random bases, so they are rejected only incidentally.

**Corrected.** Ready guarantees only two things: per-token Stage-1 correctness, and that every R_n keeps the Q4-plane within 60 degrees, which makes the parity readout sign det(Q4^T R_n Q4) well defined (|det| >= 1/16) and robust to perturbations of norm < 1/2. It does not certify that n -> R_n is close to a homomorphism, nor that the parity labels are correct, so 'eradicates homomorphism collapse' is an empirical claim. A label-free certificate is available because the token identities are known: the defect max_{g,h} ||R_gh - R_g R_h||, which by Kazhdan's epsilon-representation theorem bounds the distance to a true representation. Add an explicit test that C_skew has exactly d_m - 4 near-zero eigenvalues separated by a gap.

**Scripts.** ../scripts/VC/vc5_cayley.py, ../scripts/VC/vc5b_gate_4x4.py, ../scripts/VC/outputs/vc5_cayley.txt, ../scripts/VC/outputs/vc5b_gate_4x4.txt

## VC-6a [verified] (sev medium) — v2.0 §5 (Protocol 1B resonance, d_m = 6)

**Claim.** For d_m = 6 the resonance M(P,Q) = tr(P^T Q)/d_m over distinct pointers has gap (0.50, 1.00), matching tau_match = 0.75.

**Method.** Exact computation: M(rho(g), rho(h)) = chi(g^{-1} h)/d, checked by brute force over all ordered pairs.

**Evidence.** For rho(sigma) = diag(P_sigma, sgn sigma) the spectrum is {-1/6, 0, 1/6, 1/3, 1/2}, with the maximum 1/2 attained only on 3-cycles. The other monomial SO(6) embedding, 1+ + 1- + 4-, has spectrum {-1/3, 0, 1/6, 1/3, 1/2}. tau = 0.75 is the midpoint (margins 0.25 / 0.25).

**Corrected.** Correct.

**Scripts.** ../scripts/VC/vc6_resonance.py, ../scripts/VC/outputs/vc6_resonance.txt

## VC-6b [refuted] (sev medium) — v2.0 §5 (Protocol 1B resonance, d_m = 8)

**Claim.** For d_m = 8 the resonance spectrum has gap (0.75, 1.00), with tau^(8) = 0.875.

**Method.** Exact character computation and brute force over all pairs, for rho(S5) < rho(S7) < B8+, rho(S7) < B8+ (all 5040 elements), 3*1+ + 1- + 4+ in an irrep basis, the other monomial SO(8) embeddings, the whole crystal B8+, and an unsigned embedding without parity slot.

**Evidence.** rho(S5) < rho(S7) < B8+ (character 3*1+ + 1- + 4+): spectrum {1/8, 1/4, 3/8, 1/2, 5/8}. rho(S7) < B8+: {-1/8, 0, 1/8, 1/4, 3/8, 1/2, 5/8}. The maximum 5/8 is attained on 3-cycles (character value 5). In general rho(S_{d-1}) < B_d^+ has maximum (d-3)/d, so the gap is (1 - 3/d, 1); at d=16 it is 13/16. The value 3/4 appears only for (a) the whole crystal B8+, where the largest trace of P != I is d - 2, attained by a 90-degree coordinate-plane rotation (exhaustive check for d <= 6); or (b) the unsigned embedding diag(P_sigma, I3), where a transposition has trace 6, but which has det = sgn and is not in SO(8). The d=6 statement uses the subgroup convention; B6+ would give 2/3. tau = 0.875 still separates, with margins 0.25 below and 0.125 above; the midpoint of the true gap is 0.8125. The Sylow-type monomial SO(8) embeddings 2*1+ + 1- + 5- and 1+ + 2*1- + 5+ have maximum 1/2.

**Corrected.** For d_m = 8 (rho(S5) < rho(S7) < B8+, i.e. 3*1+ + 1- + 4+, and also rho(S7) < B8+) the spectral gap is (0.625, 1.00), not (0.75, 1.00). tau^(8) = 0.875 is valid (margins 0.25 / 0.125) but off-centre; the centre is 0.8125. In general the gap is (1 - 3/d_m, 1), equivalently ||P - Q||_F^2 >= 6 for distinct pointers at every d_m.

**Scripts.** ../scripts/VC/vc6_resonance.py, ../scripts/VC/outputs/vc6_resonance.txt

## VC-7 [partially_refuted] (sev medium) — v2.0 §4.3 item 4 (codebook cost)

**Claim.** For k >= 7 the codebook hits a factorial wall: S10 needs 3.35 GB / > 230 ms, so crystal regeneration with a 0 B codebook is irreplaceable.

**Method.** Storage arithmetic for all 10! elements (d = 10 or 11, FP32 or FP64). Timing of brute-force GEMV codebook scans for S8 and S9, extrapolated to S10. Codebook-free decoding: row argmax, Hungarian, and an exact nearest element of rho(S_k) via Hungarian plus Murty ranking for the opposite parity, compared with brute-force codebook search.

**Evidence.** 10! = 3,628,800. Dense FP64 11x11 matrices take 3,512,678,400 B = 3.51 GB = 3.27 GiB = 3350.0 MiB, so '3.35 GB' matches only as 3350 MiB labelled GB. The alternatives are d=10 FP64 2.90 GB, d=11 FP32 1.76 GB, d=10 FP32 1.45 GB. A single-thread GEMV scan took 28-31 ms on the 290 MB S9 codebook, extrapolating to about 340-370 ms for S10, so '> 230 ms' is plausible on a CPU. No codebook is needed, however. Row argmax (O(d^2)) and Hungarian (O(d^3)) decode noisy rho(S10) elements exactly (200/200 at 5-30 degrees, 5-10 us at d=11), and the O(d^2) membership check takes 30-85 us. The exact nearest element of rho(S_k) under heavy noise agreed with brute force in 300/300 (S5) and 150/150 (S7) cases and took 0.23 ms for S10. The outline itself uses Hungarian decoding with zero-codebook checks (§5 IF3; W3 'exact B6+ Hungarian').

**Corrected.** A dense FP64 codebook of rho(S10) in SO(11) needs 3.51 GB (3.27 GiB), and a brute-force scan costs on the order of 100 ms on a CPU. Hard projection onto rho(S_k), however, needs no codebook: O(d^3) assignment decoding, with an opposite-parity assignment when the parity slot disagrees, is exact and takes microseconds to a fraction of a millisecond at k = 10. The factorial wall is therefore not an argument for crystal regeneration over hard projection; the fair comparison is regeneration against O(d^3) projection.

**Scripts.** ../scripts/VC/vc7_codebook.py, ../scripts/VC/outputs/vc7_codebook.txt

## Open questions
- Thm A.3: how are S1_tok_exact and the Stage-1 readout defined? Need the probe set (single v_init or a basis), the readout (linear or softmax, label g(0)?), the data and the decision rule. Without them the gate's guarantee cannot be stated; under the tested single-probe reading it does not certify a homomorphism or correct parity.
- The floors are global minima only numerically (multi-start). A certified lower bound, e.g. an SOS/SDP relaxation of max ||Pi_G T_Q||^2, is still needed, as is a proof that the 1+ + 1- + 6 floor is exactly 3/5.
- Which pointer set does the d_m = 8 gap (0.75, 1.00) refer to? It matches the whole crystal B8+ or an unsigned embedding without parity slot, not rho(S5) < rho(S7) < B8+ (true gap (0.625, 1)). Should tau^(8) move to the midpoint 0.8125? For d_m = 16 the gap is only (0.8125, 1).
- The '4- 20/20' Gate-4 results: were they obtained on learned or on synthetic representations? A linear 1-of-5 readout cannot be exact for classes without a 4+ constituent (e.g. 1+ + 1- + 4-).
- At d_m = 8, Stage-1 exactness is compatible with the non-monomial classes 2*4+ and 4+ + 4- (floor 0.628647). Does training ever converge there, and does the pipeline detect it other than incidentally through small sigma_min?
- How robust is Thm A.2 for noisy, non-homomorphic learned R_n (Davis-Kahan bounds with the uniform gap 1.5), and what partial coverage suffices in general? The kernel condition needs the squares of the supported elements to generate a 5-transitive subgroup.
- Phase diagram of regeneration versus hard projection: rerun W3 against the codebook-free exact O(d^3) projection (Hungarian plus opposite-parity assignment) instead of a dense codebook.

## Derivations

# VC: §4.3 representation theory, Gate-4 (Thms A.1–A.3), §5 resonance spectra

All scripts are in `../scripts/VC/`; outputs are in `outputs/`.

## 0. Conventions

**Classes of $S_5$** (representative: size): $e$: 1; $(12)$: 10; $(12)(34)$: 15; $(123)$: 20; $(123)(45)$: 20; $(1234)$: 30; $(12345)$: 24.

**Character table**

| | $e$ | $(12)$ | $(12)(34)$ | $(123)$ | $(123)(45)$ | $(1234)$ | $(12345)$ |
|---|---|---|---|---|---|---|---|
| $1_+$ | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| $1_-$ | 1 | −1 | 1 | 1 | −1 | −1 | 1 |
| $4_+$ | 4 | 2 | 0 | 1 | −1 | 0 | −1 |
| $4_-$ | 4 | −2 | 0 | 1 | 1 | 0 | −1 |
| $5_+$ | 5 | 1 | 1 | −1 | 1 | −1 | 0 |
| $5_-$ | 5 | −1 | 1 | −1 | −1 | 1 | 0 |
| $6$ | 6 | 0 | −2 | 0 | 0 | 0 | 1 |

**Labels.**
- $5_+$ is the 5-dimensional irreducible with $\chi((12))=+1$ (Specht module $S^{(3,2)}$), and $5_-=5_+\otimes\mathrm{sgn}$.
- $6=\Lambda^2 4_+$.

**Explicit orthogonal models** (`s5lib.py`; homomorphism, orthogonality and characters checked to $2\cdot10^{-15}$):
- $4_+$ is the sum-zero part of $P_\sigma$.
- $5_-$ is the sum-zero part of the conjugation action on the 6 Sylow-5 subgroups.
- $5_+=\mathrm{sgn}\otimes 5_-$, $4_-=\mathrm{sgn}\otimes4_+$, $6=\Lambda^2(4_+)$.

**Sylow-5 action.** $N_{S_5}(P)=F_{20}$ contains the identity, four 5-cycles, five double transpositions and ten 4-cycles. The permutation character on the 6 Sylow-5 subgroups is therefore $(6,0,2,0,0,2,1)=1_+ + 5_-$. The outline's atom "$1_+\oplus5_-$" is this permutation module, so its labelling is consistent with $5_+:=\chi((12))=+1$. Under the reverse labelling, its "SO(6) non-monomial $1_+\oplus5_+$" would have $\det=\mathrm{sgn}$ and could not lie in SO(6).

## 1. Thm A.1 (atoms)

**Lemma 1 (monomial = sum of induced sign characters).** For $\rho:G\to O(d)$ the following are equivalent:
- (i) every $\rho(g)$ is a signed-permutation matrix in some orthonormal basis $\{q_a\}$;
- (ii) $\rho\cong\bigoplus_i\mathrm{Ind}_{H_i}^G\chi_i$ with $\chi_i:H_i\to\{\pm1\}$.

*Proof.*
- (i)⇒(ii): $G$ permutes the lines $\mathbb Rq_a$. For one orbit, let $H$ be the stabiliser of $\mathbb R q$. For $h\in H$, $\rho(h)q=\chi(h)q$, and $\chi$ is a homomorphism. The span of the orbit is $\mathrm{Ind}_H^G\chi$, with basis $\rho(g_i)q$ for coset representatives $g_i$.
- (ii)⇒(i): $\mathrm{Ind}_H^G\chi$ acts by signed permutations on the coset basis.
- Orthogonal equivalence: if $T\rho(g)=\sigma(g)T$ with $\rho,\sigma$ orthogonal, then $T^TT$ commutes with $\rho$. Write $T=UP$ with $P=(T^TT)^{1/2}$. Then $U$ is orthogonal and $U\rho U^T=\sigma$. ∎

Transitive ("atomic") monomial representations of degree $m$ therefore correspond to pairs $(H,\chi)$ with $[G:H]=m$, up to conjugacy.

**Subgroups of index ≤ 8** (order ≥ 15). Orders 15, 30 and 40 do not occur:
- order 15: $\mathbb Z_{15}$ would need an element of order 15;
- order 30: such a group has a cyclic normal subgroup of order 15;
- order 40: the Sylow-5 subgroup would be normal, forcing $H\le N(P_5)=F_{20}$.

The remaining subgroups are $S_5$, $A_5$, $S_4$ (point stabilisers) and $F_{20}$; a subgroup of order 20 has a normal Sylow-5, so it lies in $F_{20}$. Exhaustive enumeration agrees: 156 subgroups in 19 classes (`vc1_atoms.py`).

**Sign characters.** $S_5$: $\{1,\mathrm{sgn}\}$. $A_5$: $\{1\}$ (perfect). $S_4$: $\{1,\mathrm{sgn}\}$. $F_{20}$: abelianisation $\mathbb Z_4$, giving $\{1,\mathrm{sgn}|_{F_{20}}\}$.

**Induced representations.**
- $\mathrm{Ind}_{A_5}1=1_++1_-$.
- $\mathrm{Ind}_{S_4}1=1_++4_+$ and $\mathrm{Ind}_{S_4}\mathrm{sgn}=1_-+4_-$, using $\mathrm{Ind}(\chi\otimes\mathrm{Res}\,\psi)=\mathrm{Ind}\chi\otimes\psi$.
- $\mathrm{Ind}_{F_{20}}1=1_++5_-$ and $\mathrm{Ind}_{F_{20}}\mathrm{sgn}=1_-+5_+$.

Together with $1_+$ and $1_-$ this gives 7 pairwise non-isomorphic representations. ∎

Remarks:
- $1_++1_-$ is transitive but isomorphic to the sum of the degree-1 atoms.
- The next atoms have degree 10 ($A_4$, $D_6$: $1_++4_++5_+$, $4_\pm+6$, $1_-+4_-+5_-$, $1_++1_-+4_++4_-$), then 12 ($D_5$: $1_++1_-+5_++5_-$, $2\cdot6$), then 15.

## 2. Faithful SO(d) representations

$\det\rho$ is a linear character. On a transposition $t$, an irreducible $V$ has $(\dim V-\chi_V(t))/2$ eigenvalues $-1$. This gives
$$\det\rho=\mathrm{sgn}^{\,m(1_-)+m(4_+)+m(4_-)+m(5_-)+m(6)}.$$
$\rho$ is faithful iff some constituent has dimension > 1, because $A_5$ acts trivially exactly on $1_\pm$.

**d = 6.** The four classes are $1_++5_+$, $1_-+5_-$, $1_++1_-+4_+$ and $1_++1_-+4_-$; $6$ alone has $\det=\mathrm{sgn}$. $5_+$ occurs only in the atom $1_-+5_+$ and $5_-$ only in $1_++5_-$, so $1_\pm+5_\pm$ are not monomial.

**d = 8.** Twelve classes:
- monomial: $3\cdot1_++1_-+4_\pm$, $1_++3\cdot1_-+4_\pm$, $2\cdot1_++1_-+5_-$, $1_++2\cdot1_-+5_+$;
- non-monomial: $1_++1_-+6$; $2\cdot4_+$, $4_++4_-$, $2\cdot4_-$; $3\cdot1_++5_+$, $3\cdot1_-+5_-$.

**SO-conjugacy.** All irreducibles are of real type, so the centraliser in $O(d)$ is $\prod_k O(m_k)\otimes I_{\dim V_k}$. It contains a $\det=-1$ element iff some constituent has odd dimension. The three $4\oplus4$ classes therefore split, giving 15 $SO(8)$-conjugacy classes.

**Counts** (isomorphism classes, $d=5,\dots,16$): 3, 4, 8, 12, 18, 28, 36, 48, 63, 80, 106, 133.

## 3. Floors

**Definition** (the only tested definition that reproduces the outline):
$$\mathrm{floor}(\rho)=\min_{Q\in O(d)}\frac1{|G|}\sum_{g}\frac{E_{\rm disc}(Q\rho(g)Q^T)}{\mu_{\rm disc}}=\min_Q\frac1{4|G|}\sum_g\Delta_4(Q\rho(g)Q^T),\qquad \Delta_4(X)=d-\sum_{ab}X_{ab}^4.$$

**Lemma 2.** On $O(d)$, $\Delta_4\ge0$, with equality iff $X\in B_d$. Each unit column satisfies $\sum x_a^4\le\max_a x_a^2\sum x_a^2\le 1$, with equality iff the column is $\pm e_a$.

**Identity.** Let $T_Q=\sum_a q_a^{\otimes4}$, so $\|T_Q\|^2=\sum_{ab}\langle q_a,q_b\rangle^4=d$. Let $\Pi=\frac1{|G|}\sum_g\rho(g)^{\otimes4}$, an orthogonal projector. Then
$$\operatorname{mean}_g\Delta_4(Q\rho(g)Q^T)=d-\|\Pi T_Q\|^2=\|(1-\Pi)T_Q\|^2,$$
since $\sum_{ab}\langle q_a,\rho(g)q_b\rangle^4=\langle T_Q,\rho(g)^{\otimes4}T_Q\rangle$. Checked numerically to $8\cdot10^{-15}$.

**Theorem.** $\mathrm{floor}(\rho)=0$ iff $\rho$ is real monomial, iff $\rho\cong\bigoplus\mathrm{Ind}_{H_i}\chi_i$, iff (for $d\le9$) $\rho$ is a sum of the atoms of §1.

*Proof.* The objective is continuous on the compact group $O(d)$, so the minimum is attained at some $Q^*$. A zero mean of non-negative terms forces every $Q^*\rho(g)Q^{*T}$ into $B_d$ (Lemma 2), and Lemma 1 finishes the argument. Equivalently, $T_{Q^*}$ is invariant, and $\pm q_a$ are the maximisers of $x\mapsto\langle T,x^{\otimes4}\rangle$ on the sphere. The same proof works with $\max_g$ in place of $\mathrm{mean}_g$. ∎

**Exact optimal frames.** These give exact upper bounds that coincide with the numerical global minima from the multi-start runs (`vc3_floors.py`, `vc3b_exact.py`).

- **$1_\pm+5_\pm$ and $3\cdot1_\pm+5_\pm$.**
  - The optimal frame is block diagonal: one vector on the $1_+$ line and a basis of the $5_+$ block.
  - Realise $5_+$ on the sum-zero hyperplane of $\mathbb R^6$ (Sylow points) as $\mathrm{sgn}(g)P_6(g)$. Take $v=(a,b,c,c,c,c)$, which is fixed by the $\mathbb Z_4$ fixing Sylow points 0 and 1.
  - Orthonormality of $\{\rho(f)v: f\in F_{20}/\mathbb Z_4\}$ requires $a^2-2ac-5c^2=0$, $a+b+4c=0$ and $|v|=1$. Take $a=(1+\sqrt6)c$, $b=-(5+\sqrt6)c$, $c=(42+12\sqrt6)^{-1/2}$.
  - $F_{20}$ acts by signed permutations, because $\mathrm{Res}_{F_{20}}5_+=\mathrm{Ind}_{\mathbb Z_4}(\mathrm{sgn})$, so $\Delta_4=0$ on those 20 elements.
  - $S_5\cong PGL(2,5)$ is 2-transitive on $S_5/F_{20}$, so the other 100 elements form one double coset and share $\Delta_4^*=(40872-4992\sqrt6)/15625=1.8332254$.
  - Hence $\mathrm{floor}=\tfrac14\cdot\tfrac{100}{120}\Delta_4^*=(1703-208\sqrt6)/3125=0.38192196272$. This is not $(3-\sqrt5)/2=0.38196601$; the difference is $4.4\cdot10^{-5}$, while the optimiser agrees with itself to $10^{-12}$.
- **$4\oplus4$ (all three classes).**
  - Take $v=(c,c,c,a,b)$ in the $4_+$ block, fixed by $S_3$, with $a^2+8ac+11c^2=0$; then $a=(-4-\sqrt5)c$ and $b=-(a+3c)$.
  - $S_4$ acts by permutations, since $\mathrm{Res}_{S_4}4_+=\mathrm{Ind}_{S_3}1$.
  - On the other 96 elements $\Delta_4=(57-3\sqrt5)/32$ per block.
  - The 8-dimensional floor is $2\cdot\tfrac{96}{120}\cdot\tfrac{57-3\sqrt5}{32}/4=(57-3\sqrt5)/80=0.62864745084$.
  - For $4_++4_-$ the optimiser also finds mixed frames (half the norm in each block) with the same value.
- **$1_++1_-+6$.**
  - Numerically $0.600000000000$ to 12 digits (41/200 hits). The minimisers form a continuous family: $\dim\mathrm{Sym}^4(6)^{S_5}=4$, against 2 for $4_+$ and $5_\pm$.
  - The $1_+\oplus1_-$ plane is split at 45°, where $\mathrm{Ind}_{A_5}1$ is monomial.
  - The exact value $3/5$ is conjectured but not proved.

**Normalisations that do not match:**

| class | mean $\Delta_4$ | mean $\Delta_4/d$ | min-max $/4$ | mean over $g\ne e$, $/4$ |
|---|---|---|---|---|
| $1_++5_+$ | 1.5277 | 0.2546 | ≈0.4583 | 0.3851 |
| $1_++1_-+6$ | 2.4000 | 0.3000 | ≈0.742 | 0.6050 |
| $2\cdot4_+$ | 2.5146 | 0.3143 | ≈0.786 | 0.6339 |

**Landscape.** Monomial classes also have spurious local minima at non-monomial floor values. Only 13/40, 19/40, 7/40 and 4/40 random starts reach 0 for $1_++1_-+4_+$, $3\cdot1_++1_-+4_+$, $2\cdot1_++1_-+5_-$ and $1_++2\cdot1_-+5_+$. For example, $1_++1_-+4_+$ has a local minimum at $(57-3\sqrt5)/40$, its $4_+$-block floor. Gradient descent on $\Delta_4$ from random frames is therefore unreliable, which motivates the spectral route of Thm A.2.

## 4. Thm A.2

**(a) Kernel of $C_{\rm skew}$.**
- For orthogonal $R$: $(R-R^T)^T(R-R^T)=2I-R^2-(R^2)^T$, which is already symmetric.
- For $w\ge0$: $x^TCx=\sum_n w_n\|(R_n-R_n^T)x\|^2$. Hence $\ker C=\bigcap_{w_n>0}\ker(R_n^2-I)=\mathrm{Fix}(H_w)$ with $H_w=\langle g_n^2: w_n>0\rangle\le A_5$.
- $\mathrm{Res}_{A_5}4_\pm$ is the sum-zero part of the permutation module on 5 letters. So $\dim\mathrm{Fix}_{4_\pm}(H_w)=\#\text{orbits}-1$.

Therefore $\ker C_{\rm skew}$ is exactly the 1-dimensional isotypic part iff $H_w$ is transitive on 5 letters, iff $H_w$ contains a 5-cycle (the transitive subgroups of $A_5$ are $C_5$, $D_5$, $A_5$).
- This always holds for strictly positive weights.
- It fails for: supports of involutions ($C=0$); a single 3-cycle; the 48 elements with $g^2(5)=5$, which give $H_w=A_4$.
- With uniform weights, Frobenius–Schur gives $\operatorname{mean}_g\rho(g^2)=I/\dim V$ on a real-type irreducible. So $C|_V=2(1-1/\dim V)I$: 0 on $1_\pm$ and 1.5 on $4_\pm$.

**(b) Determinant identity.** $\det\rho_{4_\pm}(g)=\mathrm{sgn}(g)$, so $\det(M^-)M^-=\mathrm{sgn}(g)^2M^+=M^+$. In general $\det(\rho)\,\rho=\rho\otimes\det\rho$.

**(c) Cubic moment.**
- $F_3(x)=\langle x^{\otimes3},\operatorname{mean}_g\rho(g)^{\otimes3}x^{\otimes3}\rangle$, and $x^{\otimes3}\in\mathrm{Sym}^3V$.
- Using $\chi_{S^3V}=(\chi^3+3\chi(g)\chi(g^2)+2\chi(g^3))/6$: $\mathrm{Sym}^3(4_+)=1_++2\cdot4_++5_++6$, with no $1_-$.
- Hence $F_3^{(4_-)}=\langle x^{\otimes3},P_{\rm sgn}x^{\otimes3}\rangle\equiv0$ for the uniform measure.
- On $4_+$, $F_3=c\,(\sum_i y_i^3)^2$ with $y=Bx$ on the sum-zero hyperplane. Its maximisers are the $\pm$ simplex vertices, with maximum $3/16$.
- Tilted or partially covered streams break both properties (`vc4b_f3_coverage.py`).

**(d) $D_{\rm odd}$.** On $Q_{\rm comp}$, $\rho(g)=P_{1_+}+\mathrm{sgn}(g)P_{1_-}$, and $\det M_n=\mathrm{sgn}(g_n)$. Hence $D_{\rm odd}=Q_c^T(P_{1_+}-P_{1_-})Q_c$, with eigenvalues $\pm1$.

## 5. Thm A.3

**Single Cayley map.**
- $R=C(A)$ implies $R+I=2(I-A)^{-1}$, so $-1\notin\mathrm{spec}\,R$.
- Conversely, for $R\in SO(d)$ with $-1\notin\mathrm{spec}\,R$, the matrix $A=(R-I)(R+I)^{-1}$ is skew and $C(A)=R$.
- For a rotation by $\pi-\varepsilon$, $\|A\|_2=\cot(\varepsilon/2)\approx2/\varepsilon$.

**Double Cayley map.**
- Let $S$ be the principal square root of $R$: halve every angle in $(-\pi,\pi]$ and turn each pair of eigenvalues $-1$ into a $\pi/2$ rotation.
- Then $-1\notin\mathrm{spec}\,S$, so $R=C(A)C(A)$ with $A=C^{-1}(S)$.
- Moreover $\|A\|_2=\tan(\theta_{\max}/4)\le1$. ∎

**Readiness gate.**
- The singular values of $Q_4^TRQ_4$ are $\cos$ of the principal angles between $\mathrm{span}\,Q_4$ and $R\,\mathrm{span}\,Q_4$. So $\sigma_{\min}\ge\frac12$ means every angle is at most $60^\circ$.
- Then $|\det M_n|\ge2^{-4}$.
- If $\|E\|_2<\frac12$, then $\sigma_{\min}(M+tE)>0$ for $t\in[0,1]$ (Weyl), so $\mathrm{sign}\det$ is unchanged.
- Each conjunct of Ready is a per-token condition, so Ready cannot certify the two-token property $R_{gh}=R_gR_h$. Counterexample: $R'_g=\rho(g)Z_g$ with $Z_g$ in $\mathrm{Stab}(v_{\rm init})$, preserving both blocks.

**Schur orthogonality for the 1-of-5 readout.**
- The centred label indicators $1[g(0)=k]-\frac15$ are matrix coefficients of $4_+$.
- If $4_+\not\subset\rho$, the logits $w_k^TR_gv$ are orthogonal to them, and the summed margin $\sum_g[\ell_{g(0)}(g)-\frac14\sum_{j\ne g(0)}\ell_j(g)]$ is 0.
- So 120/120 exactness is impossible without $4_+$. At $d=8$ it is still possible for $2\cdot4_+$ and $4_++4_-$.

## 6. Resonance

**General formula.** $M(\rho(g),\rho(h))=\chi(g^{-1}h)/d$, so the spectrum over distinct pairs is $\{\chi(k)/d: k\ne e\}$.

**Embedding $\rho(\sigma)=\mathrm{diag}(P_\sigma,\mathrm{sgn}\,\sigma)$ of $S_{d-1}$** (and of $S_5\le S_{d-1}$). Here $\chi=\mathrm{fix}+\mathrm{sgn}$:
- 3-cycle: $\chi=d-3$;
- transposition: $\chi=d-4$;
- any other $\sigma\ne e$: $\chi\le d-4$.

So $\max M=(d-3)/d$, the gap is $(1-3/d,1)$, and $\|P-Q\|_F^2=2d(1-M)\ge6$.

**Cases.**
- $d=6$: spectrum $\{-\frac16,0,\frac16,\frac13,\frac12\}$; $\tau=\frac34$ is the midpoint.
- $d=8$: spectrum $\{\frac18,\frac14,\frac38,\frac12,\frac58\}$, so the gap is $(\frac58,1)$.
- $d=16$: $\max M=\frac{13}{16}$.

**Where $\frac34$ comes from.** It is the maximum over the whole crystal $B_8^+$: $\max_{P\ne I}\mathrm{tr}\,P=d-2$, attained by a $90^\circ$ coordinate-plane rotation; a $\det=+1$ swap needs opposite signs. It is also the value for the unsigned embedding without parity slot, which is not in SO(8).

## 7. Codebook

$10!\cdot11^2\cdot8\ {\rm B}=3{,}512{,}678{,}400\ {\rm B}=3.51$ GB $=3.27$ GiB $=3350.0$ MiB.

**Exact projection onto $\rho(S_k)$:**
$$\max\Big(w(\sigma_1)+\mathrm{sgn}(\sigma_1)x,\; w(\sigma_2)-\mathrm{sgn}(\sigma_1)x\Big),$$
where $w(\sigma)=\sum_jX_{\sigma(j)j}$, $x$ is the parity-slot entry, $\sigma_1$ is the best assignment, and $\sigma_2$ is the best assignment of the opposite parity. $\sigma_2$ is found by Murty's ranked enumeration; in our runs it took at most 6 pops. No codebook is needed.