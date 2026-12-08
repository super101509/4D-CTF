> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# VB

## Summary

The §4.2 algebra holds, mostly with sharp constants. However, several quoted numbers are sample values, the "proved" step counts cannot be reproduced, and the empirical worst case is 89 steps, not 88.

**Proved and verified:**
- Gram identity and det T2 >= 1 (VB-1).
- Defect bounds, sharp for rank-2 A (VB-2).
- Global cubic polar bound for every A (VB-3). The ratio's sup is 1, approached only as A -> 0 in one plane.
- NS identity and quadratic bound, sharp (VB-6).
- NS preserves det and the polar factor iff all singular values are below sqrt3; the failure modes above sqrt3 are described (VB-7).
- 5 GEMMs per step, 3 + 2m in general; the entry det test needs an LU (VB-8).
- Lemma B.2 (a), (c), (e) and (f) (VB-9, 11, 13, 14). (c) is strengthened to Delta4 >= sum sin^2(2 theta_k), valid for any P in B_d^+.
- Gate necessity and sufficiency (VB-15, 16). Adversarial search found no spoof: the largest gate-passing d_F is 0.96804, below the bound 0.96834.

**Corrections:**
- min over phi >= 45 deg of Delta4 is exactly 1, not 1.000071 (VB-10).
- 0.493649 is not the exact consequence of Delta4 <= 0.413 (that is 0.493527); the implication still holds (VB-12).
- sup Delta4/d_F^2 is 2, not 1.999966 (VB-13).
- eps4 is valid with M >= ||X||_2 and eta = 1 - sqrt(1 - delta). The reading eta = delta/2 with M = max|X_ab| is false: X = (1 - e)P gives ratio 1/(1 - e/2) (VB-5).
- 0.454379 is the d = 16 value (VB-14).
- The off-manifold and fifth-order items are undefined (VB-4). Under one reading, the valid fifth-order constant is 0.0149, not 1/80.

**Step counts:**
- The worst admissible start needs 89 steps for every d tested. 88 is the result for the 39.15 deg start, just below the 88 -> 89 switch at 39.15293 deg (VB-17).
- The "proved" 309/308/219/221 are underdetermined: no recursion, shell rule or s_3-pl is given (VB-18).
- An independent certified recursion gives 183 steps with h1 alone (137 greedy). Under the fixed-schedule reading every run exits inside shell 1, so 309 is a valid but loose bound.
- FP32, d = 8: 88/89 steps with a defect floor of about 1.1e-7 (max 2.1e-7), consistent with 1.73e-7 (VB-19).

**Multi-plane admission:**
- Exact values are 17.22495 deg and 14.66694 deg; the outline rounds both the wrong way at the 0.005 deg level.
- These are 74.5% and 73.3% of the oracle per-plane angle (VB-20).

**Proof sketches:** the input agrees with these results except its "eps4 ~ 4e-5", which should be 7.9e-5.

Scripts and logs are in ../scripts/VB/.

## VB-1 [verified] (sev high) — v2.0 4.2 item 1 (Lemma B.1), bullet 1

**Claim.** Exact Gram identity T2(A)^T T2(A) - I = A^4/4 >= 0 (PSD) and det T2(A) >= 1 (never rank-deficient, never sign-flipping), T2(A) = I + A + A^2/2, A skew-symmetric.

**Method.** Proof (T2 is a polynomial in the normal matrix A; per-plane eigenvalue 1 - t^2/2 + i t); sympy symbolic identity for generic 4x4 and 5x5 skew A; numeric residual, PSD and determinant tests on random A (d = 3..16, norms up to O(1)).

**Evidence.** T2^T = I - A + A^2/2 commutes with T2 and T2^T T2 = (I + A^2/2)^2 - A^2 = I + A^4/4; A^4 has eigenvalues t_j^4 >= 0. det T2 = prod_j |1 - t_j^2/2 + i t_j|^2 = prod_j (1 + t_j^4/4) >= 1, with equality iff A = 0. Symbolic check: True for n = 4 and 5. Numeric: max relative identity residual 4.39e-16; max relative |det T2 - prod(1 + t_j^4/4)| = 1.12e-13; min det 1.000000; min eig(A^4)/||A||_2^4 = -4.6e-16 (rounding).

**Corrected.** As stated. Sharper: the singular values of T2 are sqrt(1 + t_j^4/4) >= 1, so ||T2||_2^2 = 1 + ||A||_2^4/4 and T2 is never contractive.

**Scripts.** ../scripts/VB/c1_lemmaB1.py, ../scripts/VB/vb_lib.py

## VB-2 [verified] (sev low) — v2.0 4.2 item 1 (Lemma B.1), bullet 2

**Claim.** Fourth-order orthogonality defect of T2: delta_2(T2) <= ||A||_F^4/16 and delta_perp(T2) <= ||A||_F^4/(8 sqrt2).

**Method.** Proof via the eigen-angles t_j (||A||_F^2 = 2 sum t_j^2). Reading tested: delta_2 = spectral norm and delta_perp = Frobenius norm of T2^T T2 - I. Random sampling plus adversarial maximisation of both ratios over angle vectors; the swapped pairing was also tested.

**Evidence.** delta_2 = max_j t_j^4/4 <= (sum t_j^2)^2/4 = ||A||_F^4/16. delta_perp = (1/4) sqrt(2 sum t_j^8) <= (sqrt2/4)(sum t_j^2)^2 = ||A||_F^4/(8 sqrt2). Both are equalities for a single rotation plane (ratio 1.000000000000), so both constants are sharp. Max ratios: 1.000000000 and 1.000000000, random and adversarial alike. Swapped pairing is wrong: delta_perp/(||A||_F^4/16) reaches 1.414214 = sqrt2, and delta_2/(||A||_F^4/(8 sqrt2)) only 0.707107.

**Corrected.** As stated; both constants are sharp, with equality iff rank A = 2. Pairing delta_perp with 1/16 would be false by a factor sqrt2.

**Scripts.** ../scripts/VB/c1_lemmaB1.py

## VB-3 [verified] (sev medium) — v2.0 4.2 item 1 (Lemma B.1), bullet 3

**Claim.** Global cubic polar-angle distortion ||Delta2(A) - A||_F <= ||A||_F^3/12, read with Delta2(A) := principal log of polar(T2(A)).

**Method.** Proof using the per-plane angle psi(t) = atan2(t, 1 - t^2/2), two monotone auxiliary functions and a power-mean step. 60-digit mpmath scan over t in [1e-8, 100]. Random multi-plane tests and adversarial angle optimisation with up to 8 planes.

**Evidence.** T2 is normal, so polar(T2) = exp(Delta2(A)) with angles psi(t_j) in [0, pi); psi' = (1 + t^2/2)/(1 + t^4/4) (checked to 2.8e-10), and psi = t + t^3/6 - t^5/20 - t^7/56 + ... (t^7 coefficient checked: -0.0178571). Let f = t + t^3/6 - psi and g = psi - t + t^3/6. Then f' = (1 + t^2/2)(t^4/4)/(1 + t^4/4) >= 0 and g' = t^2 (1 - t^2/4 + t^4/8)/(1 + t^4/4) > 0, with f(0) = g(0) = 0, so |psi - t| <= t^3/6 for every t. Hence ||Delta2 - A||_F^2 = 2 sum (psi - t)^2 <= sum t^6/18 <= (sum t^2)^3/18 = (||A||_F^3/12)^2. Single-plane ratios: 0.99699 (t = 0.1), 0.91901 (0.5), 0.64289 (1), 0.02583 (2), 0.10889 (5); all < 1 on [1e-8, 100]. The sup of the ratio is 1, approached only as A -> 0 inside one plane (ratio = 1 - 0.3 t^2 + ...) and never attained. For k equal planes the ratio is at most 1/k.

**Corrected.** As stated, valid for every skew A with no smallness assumption; the constant 1/12 is sharp only in the limit A -> 0 within one plane. The text should define Delta2(A) as the principal log of polar(T2(A)); it always exists because psi < pi.

**Scripts.** ../scripts/VB/c1_lemmaB1.py

## VB-4 [underdetermined] (sev low) — v2.0 4.2 item 1 (Lemma B.1), bullet 4 (first half)

**Claim.** Lemma B.1 also provides exact off-manifold defect propagation, generator deviation and fifth-order polar-factor commutator bounds.

**Method.** The outline gives no formulas. Four readings were tested: (P) exact defect identity for Y = X T2(A); (G) generator deviation; (C) polar-factor perturbation for X = Q H; (F) a fifth-order polar-angle bound. 6000 random trials with d = 3, 6, 8, 16 and off-manifold size 1e-6..0.05; mpmath for (F).

**Evidence.** (P) Y^T Y - I = T2^T (X^T X - I) T2 + A^4/4 holds exactly; the 2e-9 relative residual is rounding at small defects. Corollary delta_perp(Y) <= (1 + ||A||_2^4/4) delta_perp(X) + ||A||_F^4/(8 sqrt2): max ratio 1.000000 (sharp). (G) ||skew(X^T X^o3) - skew(Q^T Q^o3)||_F <= eta [M^2 (sqrt d + eta) + M^2 + M + 1], with eta = ||X - Q||_F and M = max(max|X_ab|, 1): max ratio 0.1956. (C) ||polar(H T2) - polar(T2)||_F <= 2 ||(H - I) T2||_F / (s_min(H T2) + s_min(T2)): max ratio 0.1947. If H commutes with A the polar factor is exactly Q exp(Delta2(A)); otherwise the deviation is driven by the commutator [H, A + A^2/2], which is bilinear in ||H - I|| and ||A||. (F) ||Delta2(A) - A + A^3/6||_F <= c5 ||A||_F^5 holds with the sharp global constant c5 = 0.014893. This is K/4 with K = sup f(t)/t^5 = 0.0595703, attained at t = 1.0431, where f = t + t^3/6 - psi. The Taylor constant 1/80 is false: ratio 1.1914 at t = 1.04, and above 1 for every small t because f/t^5 = 1/20 + t^2/56 + ...

**Corrected.** State the bounds explicitly. Proposed (all verified): (P) with its corollary; (G); (C); and, if a fifth-order statement is wanted, ||Delta2(A) - A + A^3/6||_F <= 0.0149 ||A||_F^5 (not 1/80). 'Commutator' needs a definition: when H does not commute with A, the leading off-manifold term is bilinear (||H - I|| times ||A||), not fifth order.

**Scripts.** ../scripts/VB/c1b_offmanifold.py, ../scripts/VB/c1c_fifth.py

## VB-5 [verified_with_caveats] (sev medium) — v2.0 4.2 item 1 (Lemma B.1), bullet 4: transport error eps4

**Claim.** |Delta4(Q) - Delta4(X)| <= eps4(d, delta) := sqrt(d) (M_X^3 + M_X^2 + M_X + 1) eta_perp(delta), with Q = polar(X) and delta_perp(X) <= delta.

**Method.** Proof: elementwise factorisation X^4 - Q^4 = (X - Q)(X^3 + X^2 Q + X Q^2 + Q^3), Cauchy-Schwarz, and the exact sup of ||X - Q||_F under the defect constraint. 16 readings tested: M in {max|X_ab|, ||X||_2, max(max|X_ab|, 1), sqrt(1 + delta)} times eta in {exact ||X - Q||_F, delta/2, 1 - sqrt(1 - delta), delta}. Random and structured X for d = 3..16, adversarial optimisation at ||K|| = 1e-5 and 1e-2, and an analytic counterexample.

**Evidence.** Proved for any M >= ||X||_2, e.g. M_delta = sqrt(1 + delta), with eta = ||X - Q||_F <= 1 - sqrt(1 - delta). This eta is the exact supremum, attained by a single singular value sqrt(1 - delta). Equality case of the exact-eta form: X = (1 +- e) P with P a signed permutation (ratio 1.000000000). Max ratios for the valid readings: M = max|X_ab| with eta = 1 - sqrt(1 - delta) gives 0.999999634 (random), 0.999992 (adversarial at 1e-5) and 0.997851 (adversarial at 1e-2); M = sqrt(1 + delta) with eta = delta/2 gives 0.9999984. FALSE reading: M = max|X_ab| (or ||X||_2) with eta = delta/2. For X = (1 - e) P, LHS = d e sum_{j<4} (1 - e)^j and RHS = d sum_{j<4} (1 - e)^j (e - e^2/2), so the ratio is 1/(1 - e/2) > 1 for every e in (0, 1). Observed 1.005025 (random family) and 1.002864 (adversarial at 1e-2); the violation is about 6e-7 relative at delta = 1e-5. eta = delta is valid but loose by a factor of 2 (ratio 0.5025). At delta = 1e-5: eps4 = 4.899e-5 (d = 6), 5.657e-5 (d = 8), 8.000e-5 (d = 16).

**Corrected.** Define M_X := ||X||_2, or a priori M_delta := sqrt(1 + delta), and eta_perp(delta) := 1 - sqrt(1 - delta) = delta/2 + delta^2/8 + .... Then |Delta4(Q) - Delta4(X)| <= sqrt(d) (M^3 + M^2 + M + 1)(1 - sqrt(1 - delta)), sharp at X = (1 +- e) P; eps4(16, 1e-5) = 8.0001e-5. Do not combine eta_perp = delta/2 with M_X = max|X_ab|.

**Scripts.** ../scripts/VB/c1_lemmaB1.py

## VB-6 [verified] (sev medium) — v2.0 4.2 intro (R_NS identity and defect bound)

**Claim.** R_NS(Y) = Y(3I - Y^T Y)/2 satisfies R^T R - I = -E^2 (3I - E)/4 exactly, where E = Y^T Y - I; hence delta_perp,+ <= ((3 + delta_2)/4) delta_perp^2.

**Method.** Proof (every factor is a polynomial in E); sympy symbolic check for a generic 3x3 Y; random numeric tests; adversarial maximisation of the ratio over the eigenvalues of E (any sign and size).

**Evidence.** R^T R = (2I - E)(I + E)(2I - E)/4 = I - (3E^2 - E^3)/4. Then ||E^2 (3I - E)||_F <= ||3I - E||_2 ||E||_2 ||E||_F <= (3 + delta_2) delta_2 delta_perp, and delta_2 <= delta_perp. Symbolic: True; numeric residual 9.4e-16. Max ratio to the stated bound: 0.999929 (random). Sharper form delta_2 (3 + delta_2) delta_perp / 4: 0.999994. Adversarial sup = 1.000000000000 at a single eigenvalue e = -0.690. Equality holds iff E has exactly one nonzero eigenvalue e <= 0, where |3 - e| = 3 + |e|.

**Corrected.** As stated, and sharp. A slightly stronger form, also sharp: delta_perp,+ <= delta_2 (3 + delta_2) delta_perp / 4.

**Scripts.** ../scripts/VB/c2_ns.py

## VB-7 [verified] (sev high) — v2.0 4.2 intro (R_NS det/polar preservation)

**Claim.** For singular values sigma_i of Y in (0, sqrt3), R_NS strictly preserves det > 0 and leaves the polar factor exactly unchanged ('zero polar-angle perturbation').

**Method.** Proof via SVD: R = U diag(f(sigma_i)) V^T with f(s) = s(3 - s^2)/2. Random tests; explicit constructions at and above sqrt3; dynamics of the scalar iteration.

**Evidence.** f > 0 on (0, sqrt3), so polar(R) = U V^T = polar(Y) and sign det R = sign det Y; over random trials max ||polar(R) - polar(Y)|| = 7.3e-15 and the det sign was always preserved. At sigma = sqrt3, f = 0 and R is singular (det R = -2.6e-16, s_min 2.4e-16). One sigma above sqrt3 gives f < 0: det flips (sigma = 1.9, 2.1, 2.3 give det R = -0.58, -1.48, -2.63) and the polar factor reflects one singular direction. Two sigmas above sqrt3 keep det > 0 but move the polar factor: ||polar(R) - polar(Y)||_F = 2 sqrt2 = 2.828, so det > 0 alone does not detect this failure. Repeated NS: f(sqrt5) = -sqrt5 (a 2-cycle) and the iteration diverges above sqrt5 (2.3 reaches -8.2e14 after 5 iterations). Starting in (sqrt3, sqrt5) the limit is -1 or +1 depending on sigma (1.8 gives -1, 2.2 gives +1). In the regeneration loop sigma_max(Y)^2 <= (1 + delta_perp(X))(1 + ||A||_2^4/4), which is at most about 1.0042 even for h = 0.045, so the hypothesis holds with a wide margin.

**Corrected.** As stated, and the condition is also necessary. At sigma = sqrt3, R is singular. An odd number of sigma_i > sqrt3 flips det. An even number keeps det > 0 but changes the polar factor (squared Frobenius distance 4 per flipped direction). A convenient sufficient test is delta_2(Y) < 2.

**Scripts.** ../scripts/VB/c2_ns.py

## VB-8 [verified_with_caveats] (sev low) — v2.0 4.2 intro ('only 5 matrix multiplications per step', zero inversion, branch-free)

**Claim.** The T2 + NS update needs only 5 matrix multiplications per step, with no inversion and no branches.

**Method.** Instrumented implementation that counts GEMM calls, compared against a reference implementation (d = 6, 8, 16; m = 1, 2, 3).

**Evidence.** For m = 1 the five GEMMs are: (1) X^T X^o3, (2) A A, (3) X T2, (4) Y^T Y, (5) Y (3I - Y^T Y). That is about 10 d^3 flops (5120 for d = 8, 40960 for d = 16), and outputs match the reference exactly (max diff 0). For general m the count is 3 + 2m (7 for m = 2, 9 for m = 3). The elementwise cube and the skew/sym parts are not GEMMs. The alternative Y = X + XA + (XA)A/2 also costs 2 GEMMs. Monitoring Delta4(X) needs no GEMM; monitoring delta_perp(X_{k+1}) every step needs 1 extra GEMM. The entry gate needs one GEMM (X^T X) plus a determinant sign, which takes an LU or equivalent, not a GEMM.

**Corrected.** 5 GEMMs per step for m = 1 (3 + 2m in general), plus 1 if the defect is monitored each step. The entry gate also needs one determinant-sign evaluation (LU): inversion-free but not a pure GEMM. The Tensor Core mapping claim cannot be checked here.

**Scripts.** ../scripts/VB/c3_gemm.py

## VB-9 [verified] (sev high) — v2.0 4.2 item 2 (Lemma B.2 (a): global prior-free entry)

**Claim.** Without assuming phi <= pi/4: Delta4(Q) < 1 for Q in SO(d) implies that the nearest signed permutation P0 lies in B_d^+ and that phi = d_F(Q, P0)/sqrt2 < pi/4.

**Method.** Proof: row lemma Delta4 >= 2(1 - ||q_a||_4^4), dominant-entry permutation, trace argument for det, chord bound for each angle, concavity for phi. 13800 random and structured samples (4170 with Delta4 < 1) for d = 3..16. Penalised adversarial minimisation of Delta4 subject to phi >= pi/4 for d = 3, 4, 5, 6, 8.

**Evidence.** Full proof in derivations D4(a). Every row has l4-mass > 1/2, hence a unique entry with Q_ab^2 > 1/2; these entries form a signed permutation P0. R = P0^T Q has diagonal r_a > 1/sqrt2 and sum_a (1 - r_a^2) <= Delta4 < 1. Then tr R > d - 1 > d - 2, so det P0 = +1. Also d - tr R < 2 - sqrt2, so every theta_k < pi/4, and concavity of 2(1 - cos sqrt u) gives phi < pi/4. P0 is the unique chordal-nearest element of B_d and the unique geodesic-nearest element of B_d^+; the minimum d_F between distinct elements of B_d^+ is pi/sqrt2 = 2.2214. Numerics: no violation of det P0 = +1 or phi < pi/4 among the 4170 samples with Delta4 < 1.

**Corrected.** As stated. P0 can be taken as the dominant-entry signed permutation, which equals the Hungarian (chordal-nearest) one, and it is unique.

**Scripts.** ../scripts/VB/c4_delta4.py

## VB-10 [partially_refuted] (sev low) — v2.0 4.2 item 2 (Lemma B.2 (b): quoted adversarial value)

**Claim.** Adversarial global check: min over phi >= 45 deg of Delta4 = 1.000071 >= 1.

**Method.** Exact evaluation at the 45-deg coordinate-plane rotation; penalised adversarial minimisation for d = 3, 4, 5, 6, 8.

**Evidence.** The 45-deg coordinate-plane rotation has phi = pi/4 exactly and Delta4 = sin^2(90 deg) = 1.000000000000000. The penalised search returns 1.000000000 for d = 3, 4, 5, 6, 8, always at this rotation. The infimum is therefore exactly 1 and attained; 1.000071 is an under-converged sample. The implication Delta4 < 1 => phi < pi/4 is unaffected and is sharp.

**Corrected.** min over phi >= pi/4 of Delta4 is exactly 1, attained at a single 45-deg coordinate-plane rotation; the entry implication is therefore sharp.

**Scripts.** ../scripts/VB/c4_delta4.py

## VB-11 [verified] (sev high) — v2.0 4.2 item 2 (Lemma B.2 (c): forward bound)

**Claim.** Delta4(Q) >= sin^2(2 phi).

**Method.** Proof: row bound 1 - ||r_a||_4^4 >= 2 R_aa^2 (1 - R_aa^2); Jensen for H(c) = 4c^2(1 - c^2) with the plane weights; subadditivity of sin^2(2 sqrt u). Minimisation of Delta4 on spheres ||A||_F = sqrt2 phi for d = 3, 4, 5, 6, 8, 12, 16 and 7 values of phi up to pi/4; random sampling.

**Evidence.** A stronger result is proved: Delta4(Q) >= sum_k sin^2(2 theta_k) >= sin^2(2 phi). The first inequality needs theta_max <= arccos(1/sqrt6) = 65.905 deg, the second needs phi <= pi/4. It holds for ANY P in B_d^+, not only the nearest one, with equality iff Q is a single coordinate-plane rotation. Sphere minima equal sin^2(2 phi) to within 1.7e-15 in all 49 (d, phi) cases, and every minimiser is a single coordinate plane. Sampling: min [Delta4 - sin^2(2 phi)] = -1.9e-15 (rounding).

**Corrected.** For Q in SO(d) and P in B_d^+, let theta_k be the rotation angles of P^T Q and phi = (sum theta_k^2)^(1/2) <= pi/4. Then Delta4(Q) >= sum_k sin^2(2 theta_k) >= sin^2(2 phi), sharp on coordinate planes. Combined with (a), this holds for every Q in SO(d) with phi measured to P0 (trivially so when Delta4 >= 1).

**Scripts.** ../scripts/VB/c4_delta4.py, ../scripts/VB/c7_multiplane.py

## VB-12 [verified_with_caveats] (sev medium) — v2.0 4.2 item 2 (Lemma B.2 (d): threshold consequences)

**Claim.** Delta4 <= 0.960 => d_F <= 0.968339 < s_crit; Delta4 <= 0.413 => d_F < 0.493649 and theta_max < 20.0 deg (IF1 and IF3-3A guards at once).

**Method.** Closed-form inversion of the forward bound; high-precision arithmetic; variants including the transport correction.

**Evidence.** Delta4 <= 0.960 gives phi <= (1/2) asin(sqrt 0.96) = 0.684719203 rad = 39.231520 deg and d_F <= 0.968339183 < s_crit = 0.987786785 (margin 0.019448). Delta4 <= 0.413 gives phi <= 0.348976535 rad = 19.994883 deg, d_F <= 0.493527349 and theta_max <= phi < 20 deg. With the transport correction Delta4(Q) <= 0.413 + eps4 (d = 16): d_F <= 0.4935848 and theta_max <= 19.99721 deg. The stated 0.493649 is neither the exact consequence (0.493527) nor sqrt2 * 20 deg (0.493654); it corresponds to Delta4 = 0.4131694. The IF1 guard d_F < 0.4936 survives a transport correction of at most 1.012e-4; at eps4 = 8.0e-5 the d_F margin is only 1.5e-5.

**Corrected.** Delta4(Q) <= 0.413 => d_F <= 0.493527 and theta_max <= 19.995 deg. For the observable test Delta4(X) <= 0.413 with defect delta: d_F <= sqrt2 * (1/2) asin(sqrt(0.413 + eps4(d, delta))), which is 0.493585 for d = 16 and delta = 1e-5.

**Scripts.** ../scripts/VB/c4_delta4.py

## VB-13 [verified] (sev medium) — v2.0 4.2 item 2 (Lemma B.2 (e): reverse bound / Converse)

**Claim.** For any d >= 2: Delta4(Q) <= 4(d - tr(P^T Q)) = 2||Q - P||_F^2 <= 2 d_F(Q, P)^2 (maximum measured ratio 1.999966 <= 2.0).

**Method.** Proof: drop the off-diagonal fourth powers, use 1 - x^4 <= 4(1 - x) on [-1, 1], and chord <= arc. Random sampling and adversarial maximisation of Delta4/(2||Q - P||^2) and Delta4/d_F^2 (d = 3, 6, 8; ||A||_F from 1e-3 to 0.5).

**Evidence.** Delta4(R) <= sum_a (1 - R_aa^4) <= 4 sum_a (1 - R_aa) = 4(d - tr R) = 2||R - I||_F^2, and ||Q - P||_F^2 = sum_k 8 sin^2(theta_k/2) <= 2 sum_k theta_k^2 = d_F^2. This holds for any P in B_d (chordal part) or B_d^+ (geodesic part), not only the nearest. Sampling: max Delta4/(2||Q - P||^2) = 0.999999948 and max Delta4/d_F^2 = 1.999999896. The sup is 2, approached by one coordinate plane as theta -> 0 (ratio sin^2(2 theta)/(2 theta^2)) and never attained. The outline's 1.999966 is the value at theta = 0.00357 rad (0.2 deg): a sample, not a maximum.

**Corrected.** As stated. Replace 'max measured ratio 1.999966' with 'sup = 2, approached as Q -> P along a coordinate plane, never attained'.

**Scripts.** ../scripts/VB/c4_delta4.py

## VB-14 [verified_with_caveats] (sev low) — v2.0 4.2 item 2 (Lemma B.2 (f): s_exit,conv)

**Claim.** Contracting to s_exit,conv = sqrt((0.413 - eps4)/2) ~ 0.454379 forces the observable exit Delta4(X) <= 0.413.

**Method.** Proof from the reverse bound plus the transport bound; evaluation of eps4 for each d and each reading.

**Evidence.** d_F(Q, P0) <= s gives Delta4(Q) <= 2 s^2, hence Delta4(X) <= 2 s^2 + eps4. s_exit = 0.4543958 (d = 6, eps4 4.899e-5), 0.4543916 (d = 8, eps4 5.657e-5), 0.4543787 (d = 16, eps4 8.000e-5), and 0.4544227 with eps4 = 0. The value 0.454379 corresponds to eps4 in [7.85e-5, 8.04e-5] (implied 7.945e-5), i.e. the d = 16 value at delta_inv = 1e-5, the worst case over d <= 16. The input sketch's 'eps4 ~ 4e-5' is an arithmetic slip.

**Corrected.** s_exit,conv(d) = sqrt((0.413 - eps4(d, delta))/2). For d <= 16 and delta = 1e-5, s_exit >= 0.4543787 ~ 0.454379, with d = 16 the binding case. In practice the defect after one NS step is <= 5e-11 (FP64), so eps4 at exit time is about 1e-9.

**Scripts.** ../scripts/VB/c1_lemmaB1.py

## VB-15 [verified] (sev medium) — v2.0 4.2 item 3 (Theorem B.3): spoofing examples / necessity

**Claim.** All three tests are necessary: the scale spoof (8/7)^(1/4) diag(R(45 deg), I4) is rejected by delta_perp, and the reflection spoof diag(-1, 1, ..., 1) (delta_perp = Delta4 = 0) is rejected by det > 0.

**Method.** Direct evaluation at d = 6 and closed forms.

**Evidence.** Scale spoof: det = 1.2218 > 0 and Delta4(X) = 6 - (8/7) * 5 = 2/7 = 0.285714 <= 0.96 - eps4, but delta_perp = sqrt6 (sqrt(8/7) - 1) = 0.169125 > delta_inv, so only delta_perp rejects it. Its polar factor diag(R45, I4) has Delta4 = 1 and phi = 45 deg (saddle, basin boundary). Reflection: det = -1, delta_perp = 0, Delta4 = 0, so only det rejects it (it lies in B_d^- and has no real logarithm). Third witness, implicit in 'none can be dropped': the 45-deg plane rotation passes det and delta_perp and is rejected only by Delta4. Gate tuples (det, delta_perp, Delta4) = (T, F, T), (F, T, T), (T, T, F).

**Corrected.** As stated. Add the 45-deg rotation as the witness that the Delta4 test is necessary.

**Scripts.** ../scripts/VB/c5_gate.py

## VB-16 [verified] (sev high) — v2.0 4.2 item 3 (Theorem B.3): sufficiency

**Claim.** Gate_in^triple(X; delta_inv) = (det X > 0) and (delta_perp(X) <= delta_inv) and (Delta4(X) <= 0.960 - eps4(d, delta_inv)) certifies, without an oracle, that polar(X) lies in the oracle basin of a unique P0 in B_d^+.

**Method.** Proof: nonsingularity from delta_inv < 1, the transport bound, and Lemma B.2 (a), (c), (d). Adversarial Powell maximisation of d_F(polar X, nearest B_d^+) over gate-passing X with an off-manifold component (d = 3, 4, 6, 8, 16). 8000 targeted spoof candidates: near-45-deg planes, multi-plane rotations near midpoints, near-B_d^- elements, scaled saddles with sub-threshold defect, random rotations.

**Evidence.** The gate implies sigma_i(X)^2 >= 1 - delta_inv > 0, so Q = polar(X) lies in SO(d) (det Q = sign det X). Then ||X - Q||_F <= 1 - sqrt(1 - delta_inv) and Delta4(Q) <= 0.960, so P0 is in B_d^+, is the unique nearest point, and d_F(Q, P0) <= 0.968339 < s_crit = 0.987787. Largest d_F found among gate-passing X: 0.968041 (d = 3), 0.967704 (d = 4), 0.958421 (d = 6), 0.952887 (d = 8), 0.920958 (d = 16), all <= 0.968339 and all near the single-coordinate-plane boundary. None of the 8000 targeted candidates passed the gate with a polar factor outside the certified ball or in B_d^-.

**Corrected.** As stated, provided delta_inv < 1 and eps4 uses a valid reading (M >= ||X||_2 or M_delta = sqrt(1 + delta_inv), with eta_perp = 1 - sqrt(1 - delta_inv)). Quantitatively: d_F(polar X, P0) <= 0.968339, a margin of 0.019448 to s_crit.

**Scripts.** ../scripts/VB/c5_gate.py, ../scripts/VB/c4_delta4.py

## VB-17 [partially_refuted] (sev low) — v2.0 4.2 item 4, bullet 3 (empirical) and the IF1+IF2 table row ('measured 1-88 steps')

**Claim.** Adversarial runs (8.0e-6 off-manifold perturbation, worst 1-plane 39.15 deg boundary): FP64 60/60 pass, worst only 88 steps (post_dp <= 3.47e-11).

**Method.** Implementation of the scheme: mu = 8, h = (0.0025, 0.020, 0.045) as the fixed schedule 241/58/10, m = 1, delta_inv = 1e-5, exit at the first k with Delta4(X_k) <= 0.413. Structured starts; 200-400 random gate-boundary starts per d; Nelder-Mead maximisation of the fractional step count over boundary directions (d = 6, 8, 16); bisection of the 88/89 threshold.

**Evidence.** The 39.15 deg start (Delta4 = 0.958877) takes 88 steps for d = 6, 8 and 16, also with the 8e-6 perturbation. Its delta_perp(X1) = 1.7e-11..3.3e-11, under the NS bound 0.75 * (8e-6)^2 = 4.8e-11 and consistent with the stated 3.47e-11. But 39.15 deg is not the gate boundary. The test Delta4 <= 0.960 - eps4 admits 39.2279 / 39.2274 / 39.2257 deg (d = 6 / 8 / 16), and all of those starts need 89 steps; the 88 -> 89 switch is at 39.15293 deg (Delta4 = 0.958918). Random boundary starts: worst 89 (frac 88.63 / 88.68 / 88.70). Adversarial search: 89 (frac 88.7026 for d = 6, 88.7025 for d = 8), converging to the coordinate plane. Other shapes are faster: equiangular 3-plane 27, 4-plane 26, oblique single plane 24-31, perturbed coordinate planes 52-59. Every exit occurs inside shell 1 (step <= 89 < 241). The continuous coordinate-plane law gives 88.24 h1-steps.

**Corrected.** The worst admissible start, a single coordinate plane at the gate boundary (39.226-39.228 deg), needs 89 steps in FP64 for every d <= 16 tested. 88 steps is the worst only for starts with Delta4 <= 0.958918. All runs pass inside shell 1. For an 8e-6 input defect the post-NS defect is bounded by 4.8e-11.

**Scripts.** ../scripts/VB/c6_steps.py, ../scripts/VB/c6e_threshold.py, ../scripts/VB/vb_lib.py

## VB-18 [underdetermined] (sev medium) — v2.0 4.2 item 4, bullets 1-2; IF1+IF2 table row; experiment row V20-2

**Claim.** Proved three-shell worst-case step counts for all d <= 16 (mu = 8): s_3-pl -> s_opt in 219 steps and s_3-pl -> 0.4936 in 221; Delta4 0.960 -> 0.413 in 309 steps (241 + 58 + 10, h = (0.0025, 0.020, 0.045), m = 1, delta_inv = 1e-5), or 308 with h3 = 0.035 (241 + 58 + 9).

**Method.** Attempted reproduction. Inferred the shell rule (fixed schedule). Built an independent certified one-step recursion s_{k+1} <= psi_h(s_k) + off_k from the Sec. 4.1 radial force bound, the global cubic bound, a Hessian comparison on SO(d) (sec >= 0) and off-manifold terms. Checked the one-step bound on 38400 random (Q, h) pairs. Computed counts for several step-size policies and targets, and the contraction range of each shell step size.

**Evidence.** The outline gives no recursion, no shell boundaries and no definition of s_3-pl, so 309/308/219/221 cannot be reproduced. Independent certificate (d = 16, s0 = 0.968339, delta0 = 1e-5): h1 alone reaches s_exit = 0.454379 in 183 steps (171 to s_opt = 0.533852, 177 to 0.4936); the best constant h = 0.0029 needs 174; a greedy choice over {h1, h2, h3} needs 137 (117 h1 + 20 h2; 135 to s_opt, 136 to 0.4936). Under the outline's fixed schedule the certificate exits at step 183, inside shell 1 (certified s after 241 h1-steps: 0.166), so shells 2-3 are never entered for 0.960 -> 0.413. One-step bound check: max [s_{k+1} - psi_h(s_k)] = -1.3e-4 < 0. Under this bound h2 = 0.020 contracts only for s <= 0.847, h = 0.035 only for s <= 0.664, and h = 0.045 only for s <= 0.446 (below s_exit), consistent with the outline's remark that h3 = 0.035 beats 0.045. If s_3-pl is read as the equiangular 3-plane entry radius sqrt6 * 17.225 deg = 0.7364, the counts are 33 (to s_opt) and 39 (to 0.4936) with h1 alone, or 8 and 9 greedy, far below 219/221. Continuous references: Sec. 4.1 worst-case radial bound T = 0.345429 (138.2 h1-steps); coordinate plane T = 0.220602 (88.24 h1-steps).

**Corrected.** State the recursion, the shell boundaries or rule, and s_3-pl. With the recursion of derivations D6.4, the proved bound for Delta4 0.960 -> 0.413 is 183 steps with h1 = 0.0025 alone (137 with a greedy h1/h2 policy). Under the fixed-schedule reading 309/308 are valid but loose upper bounds.

**Scripts.** ../scripts/VB/c6b_certified.py, ../scripts/VB/c6h_targets.py, ../scripts/VB/c6g_shellranges.py, ../scripts/VB/c6c_onestep_check.py, ../scripts/VB/c6f_gradbound.py, ../scripts/VB/c6d_loj.py, ../scripts/VB/c6_steps.py

## VB-19 [verified_with_caveats] (sev low) — v2.0 4.2 item 4, bullet 3 (FP32); section 10.2 item 4

**Claim.** FP32 single precision, d = 8, same adversarial trajectory: passes in 88 steps with final_dp = 1.73e-7.

**Method.** The same scheme run entirely in float32, d = 8, from the 39.15 deg start and the boundary start, each with an 8e-6 off-manifold perturbation; a 400-step continuation measures the FP32 defect floor.

**Evidence.** 39.15 deg: 88 steps, final delta_perp = 1.007e-7, final Delta4 = 0.412747 (FP64: 88 steps, defect ~3e-16). Boundary start 39.2315 deg: 89 steps, final delta_perp = 5.4e-8..6.9e-8. FP32 defect floor over 400 steps: median 1.08e-7..1.19e-7, max 1.93e-7..2.08e-7. The stated 1.73e-7 lies inside this band; its exact value depends on rounding details. FP32 does not change the step count. At the FP32 floor eps4 is about 1e-6 (d = 16), negligible against the 0.960 and 0.413 margins.

**Corrected.** FP32, d = 8: 88 steps from 39.15 deg and 89 from the gate boundary; defect floor ~1e-7 (max ~2e-7). BF16/FP16 untested.

**Scripts.** ../scripts/VB/c6_steps.py

## VB-20 [verified_with_caveats] (sev low) — v2.0 10.2 item 4

**Claim.** The zero-oracle entry gate admits at most 17.23 deg for an equiangular 3-plane rotation (14.66 deg for a 4-plane rotation, d_m = 8), which is more conservative than the oracle s_crit.

**Method.** Closed form for equiangular coordinate planes (Delta4 = k sin^2(2 theta)) at thresholds 0.960 and 0.960 - eps4(d). Minimisation of Delta4 over frames V at fixed angles (d = 6, 8). Comparison with s_crit/sqrt(2k).

**Evidence.** theta_max(k) = (1/2) asin(sqrt(0.96/k)). k = 3: 17.22495 deg (17.22437 with eps4(8), 17.22413 with eps4(16)). k = 4: 14.66694 deg (14.66646 / 14.66627). Also k = 2: 21.92689; k = 8: 10.13395. The minimum of Delta4 over frames equals the coordinate value 0.9600000000, as Lemma B.2(c) predicts, so oblique planes are admitted only at smaller angles. d_F at admission: 0.736395 (k = 3) and 0.724039 (k = 4), against s_crit = 0.987787. The per-plane oracle angle s_crit/sqrt(2k) is 23.10523 deg (k = 3) and 20.00971 deg (k = 4), so the gate admits 74.5% and 73.3% of it.

**Corrected.** Equiangular 3-plane: 17.225 deg (rounds to 17.22, not 17.23). 4-plane (d >= 8): 14.667 deg (rounds to 14.67, not 14.66). In d_F terms that is 0.736 / 0.724 against s_crit 0.988, i.e. 74.5% / 73.3% of the oracle per-plane angle.

**Scripts.** ../scripts/VB/c7_multiplane.py

## Open questions
- Definitions missing from Sec. 4.2: Delta2(A); M_X and eta_perp(delta) in eps4; the generator-deviation and fifth-order commutator bounds; the shell rule (fixed step counts or state-dependent switching); s_3-pl; and the recursion behind 241/58/10, 309/308 and 219/221.
- Can rho(U) = 2||skew(U^T U^o3)||_F^2 / (Delta4 (1 - Delta4)) >= 1 be proved on {Delta4 < 1}? Equality holds on coordinate planes and the numerical minimum is 1.000000000. A proof would make the coordinate plane the exact continuous worst case (T = 0.2206, 88.24 h1-steps), and with a discretisation estimate would give a provable count close to the empirical 89.
- Which exit test is intended: Delta4(X) <= 0.413 as written, or a test corrected by eps4 at the exit-time defect? The d_F < 0.4936 guard tolerates a transport correction of at most 1.01e-4.
- BF16/FP16 behaviour is unknown. At a defect of about 1e-2, eps4 would be about 0.08 for d = 16, which would break both the entry margin and the exit certificate unless the thresholds are adapted or the NS step runs in higher precision.
- The certified recursion leaves out rounding error, and the constant 1.2 in its generator-deviation term is not formally derived (numerical margin about 5x).
- Is the transport bound with M = max|X_ab| and eta = 1 - sqrt(1 - delta) provable? It holds numerically (max ratio 0.99999963) and to first order, but the proof given here needs M >= ||X||_2.
- The adversarial step-count search for d = 16 stalled at a local optimum of 40 steps. Random and coordinate-plane starts reach 89, but no global search for d = 16 was completed.

## Derivations

# VB derivations — v2.0 §4.2 (T2 + NS regeneration, Δ4 sandwich, triple gate, step counts)

All scripts and logs are in `../scripts/VB/`. Run them with `OMP_NUM_THREADS=1 python3 -I script.py`; each runs in under 3 minutes.

**Notation.**
- $Q=\mathrm{polar}(X)$, $\Delta_4(X)=d-\sum_{ab}X_{ab}^4$, $\delta_\perp=\|X^TX-I\|_F$, $\delta_2=\|X^TX-I\|_2$.
- $B_d$ is the set of signed permutation matrices; $B_d^\pm$ splits it by determinant.
- For $Q\in SO(d)$ and $P\in B_d^+$, $R=P^TQ$ has rotation angles $\theta_k\in[0,\pi]$ on orthogonal planes. Then $d_F(Q,P)=\|\log R\|_F=(2\sum_k\theta_k^2)^{1/2}$, $\varphi=d_F/\sqrt2$, and $\theta_{\max}\le\varphi$.
- $\Delta_4$ is invariant under $Q\mapsto PQ,\;QP,\;Q^T$ for $P\in B_d$.
- A skew matrix $A$ has angles $t_j\ge0$ on planes $j$, with $\|A\|_F^2=2\sum_jt_j^2$ and $\|A\|_2=\max_jt_j$.
- Labels used for Lemma B.2: (a) global entry; (b) the quoted adversarial minimum; (c) forward bound; (d) threshold arithmetic; (e) reverse bound ("Converse"); (f) $s_{\rm exit}$.

## D1. Lemma B.1

**D1.1 Gram identity and determinant.** $T_2^T=I-A+\tfrac12A^2$ commutes with $T_2$, so
$$T_2^TT_2=(I+\tfrac12A^2)^2-A^2=I+\tfrac14A^4\succeq I.$$
On plane $j$, $T_2$ acts as $z_j=1-\tfrac12t_j^2+i\,t_j$, with $|z_j|^2=1+\tfrac14t_j^4$. Hence $\det T_2=\prod_j(1+\tfrac14t_j^4)\ge1$ and every singular value of $T_2$ is at least 1.

**D1.2 Defects (both sharp).**
- $\delta_2(T_2)=\tfrac14\max_jt_j^4\le\tfrac14(\sum_jt_j^2)^2=\|A\|_F^4/16$.
- $\delta_\perp(T_2)=\tfrac14(2\sum_jt_j^8)^{1/2}\le\tfrac{\sqrt2}4(\sum_jt_j^2)^2=\|A\|_F^4/(8\sqrt2)$.

Equality holds in both iff rank $A=2$. The swapped pairing $\delta_\perp\le\|A\|_F^4/16$ is false by a factor $\sqrt2$.

**D1.3 Global cubic bound.** $T_2$ is normal, so $\mathrm{polar}(T_2)=\exp\Delta_2(A)$, where $\Delta_2(A)$ has the eigenvectors of $A$ and angles $\psi(t_j)$:
$$\psi(t)=\operatorname{atan2}\big(t,1-\tfrac{t^2}2\big)\in[0,\pi),\qquad \psi'(t)=\frac{1+t^2/2}{1+t^4/4},\qquad \psi(t)=t+\frac{t^3}6-\frac{t^5}{20}-\frac{t^7}{56}+\cdots$$
So $\Delta_2(A)=\log\mathrm{polar}\,T_2(A)$ (principal branch) exists for every $A$, and $\Delta_2(A)=A-\tfrac16A^3-\tfrac1{20}A^5+\cdots$.

Let $f=t+\tfrac{t^3}6-\psi$ and $g=\psi-t+\tfrac{t^3}6$. Then $f(0)=g(0)=0$ and
$$f'=\frac{(1+t^2/2)\,t^4/4}{1+t^4/4}\ge0,\qquad g'=\frac{t^2\,(1-t^2/4+t^4/8)}{1+t^4/4}>0 .$$
The quadratic $1-u/4+u^2/8$ in $u=t^2$ has negative discriminant, which gives $g'>0$. Hence $|\psi(t)-t|\le t^3/6$ for all $t\ge0$. Using $\sum t_j^6\le(\sum t_j^2)^3$:
$$\|\Delta_2(A)-A\|_F^2=2\sum_j(\psi(t_j)-t_j)^2\le\tfrac1{18}\sum_jt_j^6\le\tfrac1{18}\Big(\sum_jt_j^2\Big)^3=\Big(\frac{\|A\|_F^3}{12}\Big)^2 .$$
Worst case: for a single plane the ratio is $1-\tfrac3{10}t^2+O(t^4)$; for $k$ equal planes it is at most $1/k$. The sup is 1, approached only as $A\to0$ inside one plane, and never attained.

*Fifth-order reading (VB-4).* $\|\Delta_2(A)-A+\tfrac16A^3\|_F=(2\sum_jf(t_j)^2)^{1/2}\le\tfrac K4\|A\|_F^5$, where $K=\sup_{t>0}f(t)/t^5=0.0595703$ (attained at $t=1.0431$). So $c_5=0.014893$. The Taylor constant $1/80$ is false, because $f/t^5=\tfrac1{20}+\tfrac{t^2}{56}+\cdots$ exceeds $1/20$ for every small $t$.

**D1.4 Off-manifold readings (VB-4).**
- For $Y=XT_2(A)$ the identity $Y^TY-I=T_2^T(X^TX-I)T_2+\tfrac14A^4$ is exact. It gives $\delta_\perp(Y)\le(1+\tfrac14\|A\|_2^4)\,\delta_\perp(X)+\|A\|_F^4/(8\sqrt2)$, which is sharp.
- Generator deviation, with $\eta=\|X-Q\|_F$ and $M\ge\max(\max|X_{ab}|,1)$:
$$\|\mathrm{skew}(X^TX^{\circ3})-\mathrm{skew}(Q^TQ^{\circ3})\|_F\le\eta\|X^{\circ3}\|_2+\|X^{\circ3}-Q^{\circ3}\|_F\le\eta\,[M^2(\sqrt d+\eta)+M^2+M+1].$$
- Polar perturbation (standard bound): $\|\mathrm{polar}(HT_2)-\mathrm{polar}(T_2)\|_F\le2\|(H-I)T_2\|_F/(\sigma_{\min}(HT_2)+\sigma_{\min}(T_2))$.
- If $H$ commutes with $A$, the polar factor of $QHT_2$ is exactly $Q\exp\Delta_2(A)$. Otherwise the deviation is driven by $[H,A+\tfrac12A^2]$, which is bilinear in $\|H-I\|$ and $\|A\|$.
- Numerically the generator and polar bounds have margins of about 5x (max ratios 0.196 and 0.195).

**D1.5 Transport bound $\epsilon_4$.** Write $X^{\circ4}-Q^{\circ4}=(X-Q)\circ G$ with $G=X^{\circ3}+X^{\circ2}\circ Q+X\circ Q^{\circ2}+Q^{\circ3}$. Take $M\ge\|X\|_2$; then $|X_{ab}|\le M$ and $\|X\|_F\le\sqrt dM$. Also $|Q_{ab}|\le1$ and $\|Q\|_F=\sqrt d$. These give $\|G\|_F\le\sqrt d(M^3+M^2+M+1)$, and Cauchy–Schwarz yields
$$|\Delta_4(Q)-\Delta_4(X)|\le\sqrt d\,(M^3+M^2+M+1)\,\|X-Q\|_F .$$

Sup of $\|X-Q\|_F$ under $\delta_\perp(X)\le\delta<1$:
- We need to maximise $\sum_i(\sigma_i-1)^2$ subject to $\sum_i(\sigma_i^2-1)^2\le\delta^2$.
- Singular values above 1 are dominated by those below 1, since $\sqrt{1+x}-1\le1-\sqrt{1-x}$.
- $y\mapsto(1-\sqrt{1-\sqrt y})^2$ is a power series in $\sqrt y$ with nonnegative coefficients from degree 2 on, so it is convex. The maximum is therefore at a vertex: a single $\sigma^2=1-\delta$.
- Hence $\eta_\perp(\delta)=1-\sqrt{1-\delta}$. Moreover $\|X\|_2\le M_\delta:=\sqrt{1+\delta}$.

Proven constant:
$$\epsilon_4(d,\delta)=\sqrt d\,(M_\delta^3+M_\delta^2+M_\delta+1)\,(1-\sqrt{1-\delta}),$$
which equals $8.0001\cdot10^{-5}$ for $d=16$, $\delta=10^{-5}$. The inequality with exact $\eta$ is an equality at $X=(1\pm e)P$, $P\in B_d$.

**Counterexample** to the reading $M_X=\max|X_{ab}|$, $\eta_\perp=\delta/2$: take $X=(1-e)P$. Then $\Delta_4(Q)=0$ and $\delta_\perp=\sqrt d(2e-e^2)$. The left side is $d\,e\sum_{j=0}^3(1-e)^j$ and the right side is $d\sum_{j=0}^3(1-e)^j\,(e-e^2/2)$, so the ratio is $1/(1-e/2)>1$. To first order the reading $M=\max|X_{ab}|$ is harmless: $4M^2\le M^3+M^2+M+1$ on $[0,1]$, since the difference is $(M-1)(M^2-2M-1)\ge0$.

## D2. Newton–Schulz

With $E=Y^TY-I$ and $R=\tfrac12Y(2I-E)$:
$$R^TR=\tfrac14(2I-E)(I+E)(2I-E)=I-\tfrac14E^2(3I-E).$$
Therefore
$$\delta_{\perp,+}=\tfrac14\|E^2(3I-E)\|_F\le\tfrac14\|3I-E\|_2\|E\|_2\|E\|_F\le\tfrac{3+\delta_2}4\,\delta_2\,\delta_\perp\le\tfrac{3+\delta_2}4\,\delta_\perp^2,$$
with equality iff $E$ has a single nonzero eigenvalue $e\le0$.

Singular values: $R=U\,\mathrm{diag}(f(\sigma_i))\,V^T$ with $f(\sigma)=\tfrac12\sigma(3-\sigma^2)$.
- $f>0$ on $(0,\sqrt3)$, so $\mathrm{polar}(R)=UV^T=\mathrm{polar}(Y)$ and the sign of det is preserved.
- $f(\sqrt3)=0$: $R$ is singular.
- For $\sigma_i>\sqrt3$, $f<0$ and $\mathrm{polar}(R)=U\,\mathrm{diag}(\mathrm{sign}\,f(\sigma_i))V^T$. An odd number of such $\sigma_i$ flips det; an even number keeps det positive but changes the polar factor (squared Frobenius distance 4 per flip).
- Iterated: $f(\pm\sqrt5)=\mp\sqrt5$ is a 2-cycle, and the iteration diverges beyond $\sqrt5$.
- Sufficient condition: $\delta_2(Y)<2$. In the loop $\sigma_{\max}(Y)^2\le(1+\delta_\perp(X))(1+\|A\|_2^4/4)\ll3$.

## D3. GEMM count

For $m=1$ each step uses five GEMMs:
1. $X^TX^{\circ3}$
2. $A\cdot A$
3. $X\cdot T_2$
4. $Y^TY$
5. $Y(3I-Y^TY)$

That is $\approx10d^3$ flops; in general the count is $3+2m$. Extra costs:
- Monitoring $\Delta_4$ is elementwise and needs no GEMM.
- Monitoring $\delta_\perp$ each step needs one more GEMM.
- The entry gate needs one GEMM plus an LU for the sign of det.

## D4. Lemma B.2

**Row lemma.** For $Q\in O(d)$ and any row $a$ with $\ell_4$-mass $m_a=\sum_bQ_{ab}^4$:
$$\Delta_4(Q)\ge2(1-m_a).$$
Proof. $\Delta_4=\sum_{ab}Q_{ab}^2(1-Q_{ab}^2)$. Fix a column $b$ and let $w_b=Q_{ab}^2$. Entry $(a,b)$ contributes $w_b(1-w_b)$. The other entries of column $b$ have squares $x\le1-w_b$ that sum to $1-w_b$, so they contribute $\sum x(1-x)\ge w_b(1-w_b)$. Summing over $b$ gives $2\sum_bw_b(1-w_b)=2(1-m_a)$. The same holds for columns.

**(a) Global entry.** Let $Q\in SO(d)$ with $\Delta_4(Q)<1$.
1. By the row lemma every row and column has $m_a>\tfrac12$, so $\max_bQ_{ab}^2\ge m_a>\tfrac12$.
2. Each row and each column contains at most one entry with $Q_{ab}^2>\tfrac12$, and each row contains one. These entries form a permutation $\pi$. Set $(P_0)_{a\pi(a)}=\mathrm{sign}\,Q_{a\pi(a)}$.
3. $R=P_0^TQ$ has diagonal $r_a>1/\sqrt2$. Row $a$ satisfies $1-\sum_bR_{ab}^4\ge2r_a^2(1-r_a^2)\ge1-r_a^2$, so $\sum_a(1-r_a^2)\le\Delta_4<1$.
4. (i) Determinant: $\mathrm{tr}R\ge\sum r_a^2>d-1$. An $O(d)$ matrix with det $-1$ has eigenvalue $-1$ and trace $\le d-2$. Hence $\det P_0=\det R=+1$.
5. (ii) Angles: $1-r_a^2\ge(1+1/\sqrt2)(1-r_a)$, so $d-\mathrm{tr}R<2-\sqrt2$. Since $d-\mathrm{tr}R=\sum_k2(1-\cos\theta_k)$, every $\theta_k<\pi/4$.
6. (iii) Distance: $F(u)=2(1-\cos\sqrt u)$ is concave with $F(0)=0$, so $F(u)\ge(2-\sqrt2)\tfrac{16}{\pi^2}u$ for $u\le\pi^2/16$. Then $2-\sqrt2>\sum_kF(\theta_k^2)\ge(2-\sqrt2)\tfrac{16}{\pi^2}\varphi^2$, i.e. $\varphi<\pi/4$.
7. (iv) Uniqueness: the minimal $d_F$ between distinct elements of $B_d^+$ is $\pi/\sqrt2$ (a signed transposition, i.e. a 90-degree rotation in one plane). So $P_0$ is the unique geodesic-nearest point. It is also the unique chordal-nearest element of $B_d$: any other $P$ either replaces some $r_a$ by an entry of modulus $\le\sqrt{1-r_a^2}<r_a$ or flips a sign. Hungarian decoding therefore returns $P_0$.

**(b) Tightness.** The 45-degree coordinate plane has $\varphi=\pi/4$ and $\Delta_4=1$, so $\inf_{\varphi\ge\pi/4}\Delta_4=1$ exactly and the quoted 1.000071 is a sample. The penalised search returns 1.000000000 for d = 3..8.

**(c) Forward bound.** Write $R=P^TQ=V\,\mathrm{diag}(R(\theta_1),\dots,I)\,V^T$ for any $P\in B_d^+$.
- Plane weights: $w_{ak}=\|\Pi_ke_a\|^2$, $w_{a0}=1-\sum_kw_{ak}$, $\sum_aw_{ak}=2$. Then $R_{aa}=w_{a0}+\sum_kw_{ak}\cos\theta_k$ (the sine parts cancel).
- Let $H(c)=4c^2(1-c^2)$, so that $H(\cos\theta)=\sin^22\theta$. Then
$$\Delta_4(R)\ge\sum_a\big[1-R_{aa}^4-(1-R_{aa}^2)^2\big]=\tfrac12\sum_aH(R_{aa}).$$
- $H''=8-48c^2<0$ for $c>1/\sqrt6$. If $\theta_{\max}\le\arccos(1/\sqrt6)=65.905^\circ$, Jensen gives $H(R_{aa})\ge\sum_kw_{ak}H(\cos\theta_k)$ (with $H(1)=0$). Hence
$$\Delta_4(Q)\ge\sum_k\sin^2(2\theta_k).$$
- $G(u)=\sin^2(2\sqrt u)$ is concave on $[0,\pi^2/16]$ (since $G'=\sin(4\sqrt u)/\sqrt u$ is decreasing), so it is subadditive. For $\varphi\le\pi/4$: $\sin^2(2\varphi)\le\sum_k\sin^2(2\theta_k)$.
- Equality iff $Q$ is a single coordinate-plane rotation. Combined with (a), this covers all of $SO(d)$; the case $\Delta_4\ge1$ is trivial.

**(d) Threshold arithmetic.**
- $\Delta_4\le0.960$ gives $\varphi\le\tfrac12\arcsin\sqrt{0.96}=39.23152^\circ$ and $d_F\le0.968339183<s_{\rm crit}=0.987786785$ (margin 0.019448).
- $\Delta_4\le0.413$ gives $\varphi\le19.99488^\circ$ and $d_F\le0.4935273$.
- With transport at $d=16$: $d_F\le0.4935848$. The guard $d_F<0.4936$ tolerates a transport correction of at most $1.012\cdot10^{-4}$.
- The quoted 0.493649 corresponds to $\Delta_4=0.4131694$.

**(e) Reverse bound.** Using $1-x^4=(1-x)(1+x)(1+x^2)\le4(1-x)$ on $[-1,1]$:
$$\Delta_4(R)\le\sum_a(1-R_{aa}^4)\le4(d-\mathrm{tr}R)=2\|Q-P\|_F^2,$$
and $\|Q-P\|_F^2=\sum_k8\sin^2(\theta_k/2)\le d_F^2$. The sup of $\Delta_4/d_F^2$ is 2 (single plane, $\theta\to0$) and is not attained; the quoted 1.999966 is the value at $\theta=0.00357$.

**(f) Exit radius.** $d_F\le s$ gives $\Delta_4(X)\le2s^2+\epsilon_4$, so the exit test fires once $s\le\sqrt{(0.413-\epsilon_4)/2}$. This is 0.4543958 (d = 6), 0.4543916 (d = 8) and 0.4543787 (d = 16). The quoted 0.454379 corresponds to $\epsilon_4\approx7.9\cdot10^{-5}$, the $d=16$ value.

## D5. Theorem B.3

**Sufficiency.** Assume the gate passes and $\delta_{\rm inv}<1$.
- $\sigma_i^2\ge1-\delta_{\rm inv}>0$, so $Q=\mathrm{polar}(X)$ exists and lies in $SO(d)$ (det $X>0$).
- $\|X-Q\|_F\le1-\sqrt{1-\delta_{\rm inv}}$, so by D1.5 $\Delta_4(Q)\le0.960$.
- By Lemma B.2(a), (c), (d): $P_0\in B_d^+$ is the unique nearest point and $d_F(Q,P_0)\le0.968339<s_{\rm crit}$.

**Necessity.** Each spoof passes the other two tests:
- Scale spoof: $\Delta_4=2/7$, but $\delta_\perp=\sqrt6(\sqrt{8/7}-1)=0.169$, so only $\delta_\perp$ rejects it.
- Reflection: only det rejects it.
- 45-degree rotation: only $\Delta_4$ rejects it.

**Search.** The largest gate-passing $d_F$ found is 0.968041 (at d = 3).

## D6. Step counts

**D6.1 Shell rule (inferred).** No rule is given in the outline. The only branch-free reading of "241+58+10" is a fixed schedule:
- steps 1–241 use $h_1=0.0025$;
- steps 242–299 use $h_2=0.020$;
- steps 300–309 use $h_3=0.045$;
- exit at the first $k$ with $\Delta_4(X_k)\le0.413$.

**D6.2 Coordinate plane.** $\mathrm{skew}(X^TX^{\circ3})=-\tfrac14\sin4\theta\,J$, so the flow is $\dot\theta=-\tfrac\mu4\sin4\theta$ and $\dot\Delta_4=-2\mu\Delta_4(1-\Delta_4)$. The time from 0.960 to 0.413 is
$$T=\frac1{2\mu}\ln\frac{24}{0.413/0.587}=0.220602,$$
i.e. 88.24 steps of $h_1$. The discrete scheme takes 89 steps from the boundary and 88 from 39.15°; the switch is at 39.15293°.

**D6.3 General flow.** $\dot\Delta_4=-4\mu\|S\|_F^2$ with $S=\mathrm{skew}(X^TX^{\circ3})$. Define
$$\rho=\frac{2\|S\|_F^2}{\Delta_4(1-\Delta_4)},$$
which equals 1 on coordinate planes. Conjecture: $\rho\ge1$. Numerical minima are 1.000000000 for d = 4, 6, and at least 1.001 in random samples for d = 12, 16. If the conjecture holds, the coordinate plane is the slowest start and $T\le0.2206$.

**D6.4 Certified recursion.** With $s_k=d_F(Q_k,P_0)$:
$$s_{k+1}\le\psi_h(s_k)+\mathrm{off}_k,\qquad \psi_h(s)=s-h\mu\sqrt2\,g(s/\sqrt2)+\frac{a^3}{12}+\frac{v^2}{2(s-v)}.$$
Ingredients:
- $g(\varphi)=\cos^3\varphi\sin\varphi-\varphi\sin^2\varphi$ is the §4.1 radial force bound. Its numerical gap is at least $+9.4\cdot10^{-6}$, with coordinate planes minimal.
- $a=h\mu\sqrt2\,s\ge\|A\|_F$, because $\|S\|_F\le\|Q^{\circ3}-Q\|_F\le\sqrt{\Delta_4}\le\sqrt2\,s$.
- $v=a+a^3/12$ bounds the step taken on the manifold, and $a^3/12$ bounds the deviation of $\Delta_2(A)$ from $A$ (D1.3).
- The remainder $v^2/(2(s-v))$ comes from Hessian comparison on $SO(d)$, which has sectional curvature $\ge0$ and injectivity radius $\sqrt2\pi$.
- $\mathrm{off}_k$ collects the D1.4 terms (times $\pi/2$), driven by the defect recursion $\delta_{k+1}\le\tfrac{3+\delta_Y}4\delta_Y^2$.
- $\psi_h$ is nondecreasing, so the bound propagates by induction. The one-step check over 38400 trials gives a margin of $-1.3\cdot10^{-4}$.

Results (d = 16, $s_0=0.968339$):

| policy | steps to $s_{\rm exit}$ | to $s_{\rm opt}$ | to 0.4936 |
|---|---|---|---|
| $h_1$ only | 183 | 171 | 177 |
| greedy over $\{h_1,h_2,h_3\}$ (117 $h_1$ + 20 $h_2$) | 137 | 135 | 136 |

- Best constant step: $h=0.0029$, 174 steps.
- The outline's fixed schedule exits at step 183, inside shell 1.
- Contraction ranges under this bound: $h_2$ for $s\le0.847$; $h=0.035$ for $s\le0.664$; $h=0.045$ only for $s\le0.446$.

**D6.5 Empirical (FP64, d = 6/8/16).**

| start | steps |
|---|---|
| coordinate plane at gate boundary (39.226–39.231°) | 89 |
| coordinate plane at 39.15° | 88 |
| equiangular 3-plane / 4-plane | 27 / 26 |
| oblique single plane | 24–31 |
| random boundary starts (worst) | 89 |
| adversarial search (d = 6, 8) | 89 |

FP32 (d = 8): 88 / 89 steps; the defect floor is about $1.1\cdot10^{-7}$ (max $2.1\cdot10^{-7}$).

## D7. Multi-plane admission

For $k$ equiangular planes, $\theta_{\max}(k)=\tfrac12\arcsin\sqrt{0.96/k}$:

| $k$ | admitted angle | oracle angle $s_{\rm crit}/\sqrt{2k}$ |
|---|---|---|
| 3 | 17.22495° | 23.10523° |
| 4 | 14.66694° | 20.00971° |

Coordinate frames are extremal by the equality case of B.2(c).

## D8. Comparison with `proof_sketches.md`

- §1: valid.
- §2–§4: valid, and consistent with the independent proofs above.
- §5: its "$\epsilon_4\approx4\cdot10^{-5}$" should be $7.9\cdot10^{-5}$.
