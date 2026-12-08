> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# audit-V5-V8

## Summary

I checked all 19 verified concerns in V5-V8 and all 29 additional-finding bullets against the v2.0 outline. None is fully resolved and none is withdrawn: 5 are partly fixed (A05, D18, F26, F28, F32), 2 are unchanged (A04, F30), and the outline is silent on the other 12 (D14, H36, E19, E20, E21, E24, E25, E23, F31, G34, G35, H37).

**Multigrid (V5).**
- The headline floor is now honest at 84.0x, but '尺度无关 W-cycle 加速' is kept and now also claimed for Mode II, whose own v1.1 data fall from 139.7x to 67.4x by L=20.
- The scrambled floor changed from 100.2x to 83.6x with no regenerated table.
- Normalised for work, an oracle Chebyshev solve beats an ideal 2-slot W-cycle by 3-8x at the headline's xi=10. At xi=100 the W-cycle wins only 0.7-3.1x in our accounting, against the outline's 4.00x with unstated settings. At xi=100 the W-cycle rate also worsens with L (0.56 to 0.71) while the two-grid rate stays near 0.49.
- The outline's 1.000x static figure is correct, but the impossible Table 4 entries (D14) are not addressed.

**Complexity (V6).**
- A04 is unchanged: §5 still says '可扩展 S_k PSPACE-c' with no bounded-length qualifier.
- E19, E20, E21, E24 and E25 are not addressed.
- §1's new 3D routing bound needs its resource (total work, not latency) and a finite channel-capacity assumption. The same bound applies to MH-FatRG and to the hippocampal bus.
- The new scale factors (R_z ∝ 2^-z, k_rad ∝ 16^-z) make constant-precision claims harder to keep.

**Language, binding, CLS, E5 (V7).**
- Baseline comparisons are moved to open gates and R_curv is demoted to a probe, but Thm 5.18 and Table 8 are not withdrawn.
- E5 now has a protocol-vs-BFS script but still no specification.
- The Dyck LIFO spill is still claimed and now conflicts more sharply with IF5's absolute mem lock.
- Anti-blur dropped 'calibrated' but still implies the samples land on the data modes.

**Learning (V8).**
- The gate-logit normalisability problem (H37) is not addressed, while §8 relies more heavily on Gibbs sampling.
- §8 calls IR-Coarse RB strictly unbiased for any P, but that holds only for Gaussian conditionals. In a 1-D quartic check the bias is +12.5% at l=0.05, which contradicts §10.2(5).

**Smaller verified errors.**
- The d_m=8 resonance gap is (0.625, 1), not (0.75, 1); τ=0.875 still separates.
- ΔE_blur = λ/4 only when A=0.
- 155.38° holds only at c_U=1.1.
- Φ_MH ≥ 0 requires Φ_0 ≥ max|k|²/(2γ_q).

§4.1 and Protocol 1B belong to the V1-V4 audit and are out of scope here. Every script runs in under 30 s, prints to stdout, and is in ../scripts/audit/:
- v58_agmg_vs_cheb.py
- v58_twogrid_mu.py
- v58_small_checks.py
- v58_lse_bound.py
- v58_resonance_d8.py

## A05 [partially_resolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** The headline '100x-143.6x W-cycle speedup up to L=64' (abstract, contribution 3, Remark 4.7, Table 12, Sec 7.2) contradicts Table 4. Uniform pi-flux at L=32 has rho_W=0.625, i.e. 84.0x. The 143.6x figure is the L=8 value, and the 100.2x floor is the scrambled L=32 value. Uniform and scrambled disagree at L=32 although they are gauge-equivalent, which points to setup randomness.

**v2.0 evidence.** Sec 6: '恢复尺度无关 W-cycle 加速（均匀 84.0×–143.6× / 搅乱 83.6×–143.5×…）'. Sec 10.1 (exp_agmg_timing.py): '收缩率比 83.6×–143.6×'.

**Residual.** (1) The uniform floor is now honest (84.0x). The scrambled floor, however, moved from v1.1 Table 4's 100.2x (L=32) to 83.6x (rho_W=0.6259), with no regenerated table and no L, seeds or spread. Table 4, Remark 4.7, Table 12, Sec 7.2 and the abstract all still need to be rebuilt from one protocol. (2) '尺度无关' is kept even though the quoted range itself falls from 143.6x (L=8) to about 84x (L=32), all at fixed xi=10 (see D18). It is now also asserted for Mode II (see new issues). (3) Sec 6 does not say that these are per-cycle ratios ln rho_W/ln rho_bare against four Richardson sweeps, or which coarse-level smoother is used. With an ideal setup, L=32 gives 38x (Richardson 0.14 on coarse levels) or 102x (Jacobi 0.5), so the number depends on the implementation.

**Fix.** Sec 6/abstract: 'Mode I 2-slot AG-MG, mu_crit=0.01 (xi=10), L=8-64. Per-W-cycle contraction ratio ln rho_W/ln rho_bare against four Richardson sweeps (omega=0.14, rho_bare=0.99441): 84.0x-143.6x (uniform) and 83.6x-143.5x (scrambled) pi-flux. The maximum is the L=8 value, and rho_W is about 0.54-0.63 for L>=16. This is not a work-normalised speed-up (see D18).' Regenerate Table 4 under one declared protocol: coarse smoother and omega_z, test-vector setup, asymptotic power-iteration estimator, seeds, min/median over seeds. Replace '尺度无关' with 'numerically L-uniform for L>=16 at fixed xi=10 (Mode I)'.

**Notes.** Feasible now: reword, then re-run the author's timing script under a declared protocol. Conversions 84.0x -> rho_W 0.6245 and 83.6x -> 0.6259 are in ../scripts/audit/v58_small_checks.py. Smoother dependence is shown in v58_agmg_vs_cheb.py and review scripts a05_wcycle.py and a05_wcycle_jac.py.

## D14 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** Table 4's rho_Stat and rho_1-Slot entries for pi-flux at L>=16 (0.949-0.980, implying 3.6x-9.3x) violate a rigorous bound. The 8-dimensional ground space has block Gram (4/L^2)I on 2x2 blocks, so any block-rank-d_h prolongator leaves some ground vector with capture <=1/2. The Xu-Zikatanov identity then gives rho_2G >= 1-2(1-rho_bare) = 0.98882, and rho_W >= rho_2G. The exact rate for static and converged 1-slot spaces is rho_bare = 0.994412 (1.00x). The text ('1.0x') is right; the table and Thm 4.5(3) 'rho_1-Slot >= 0.949' are wrong. The measurement protocol is undeclared.

**v2.0 evidence.** Sec 6: '强受挫 π-通量下近零模分裂至 (0,0),(0,π) 双能谷，静态常向量粗化坍塌为 1.000×'. This agrees with the exact value. Table 4's static/1-slot columns, Thm 4.5(3) and the rho estimator are not mentioned.

**Residual.** If Table 4 and Thm 4.5(3) carry over unchanged, the paper still prints convergence factors that are mathematically impossible and contradict its own 1.000x. It also still mixes a finite-iteration estimator (static/1-slot columns) with asymptotic rates (2-slot column).

**Fix.** Add a proposition on rank-deficient prolongators on pi-flux: 'With 2x2 aggregation, any prolongator of block rank <= d_h has min over the ground space of capture <= 1/2. Hence for the symmetric 2+2-sweep two-grid, rho_2G >= 1-(1-rho_bare)/(1-c_min) >= 1-2(1-rho_bare) = 0.98882, and rho_W >= rho_2G. Static covariant averaging and a converged 1-slot space give rho = rho_bare = 0.994412 exactly.' Replace the rho_Stat/rho_1-Slot entries with exact asymptotic values (0.9944; naive static in a scrambled gauge 0.9937-0.9939). Restate Thm 4.5(3) as 'rho_1-Slot >= 0.98882 (= rho_bare when converged)', and declare the estimator.

**Notes.** Feasible now: the proof is the block-Gram plus Xu-Zikatanov argument in verdict D14; exact values come from scripts/V5_multigrid_speedups/d14_twogrid.py.

## D18 [partially_resolved] prio high, wording_scope, feasible yes

**v1.1 issue.** The speed-ups are per-cycle ratios against 4 fine sweeps, not work-normalised. The work bound in Algorithm 2 line 12 and A.19, sum (2/4)^z W_0 < 2W_0, is wrong: the first coarsening only halves the dofs, and coarse levels carry 8x8 dense blocks with 40 nnz/row. A W-cycle costs 13.7-22.4x (uniform) or 4.9-7.5x (scrambled) the 4-sweep baseline, so work-normalised speed-ups are about 4-10x and 14-29x. 'Scale-independent' was measured at fixed xi=10, where the baseline is L-independent. The 100x range also omits the 84.0x, 71.5x and 73.7x rows.

**v2.0 evidence.** Sec 6: '强临界慢化 ξ=100 反超神谕 Chebyshev 4.00× FLOPs 与 1.41× 真实 CPU 挂钟'. Sec 10.1: '收缩率比 83.6×–143.6×'. The Sec 6 headline still reads '恢复尺度无关 W-cycle 加速'.

**Residual.** (1) Sec 10.1 now calls the metric a contraction-rate ratio, but Sec 6 still calls it acceleration and 'scale-independent'. There is no work-normalised figure at xi=10, and the Algorithm 2 work bound is not corrected.
(2) New check (v58_agmg_vs_cheb.py). Setup: an ideal 2-slot hierarchy built from the exact ground space, nnz-based multiply-adds including vector operations, tolerance 1e-8, AG-MG setup excluded. At xi=10, oracle Chebyshev (kappa=566.7, 227 matvecs) needs 3-8x fewer operations than the W-cycle. The Cheb/MG work ratio is 0.12-0.16 (uniform) and 0.26-0.34 (scrambled) for L=16-64. At xi=100 the ratio is 0.73-1.45 (uniform) and 1.6-3.1 (scrambled). So '4.00x FLOPs' at xi=100 is plausible only for a configuration the outline does not state (L, flux, coarse smoother, FLOP model, whether setup is counted). At the headline's xi=10, the method is slower than a textbook Chebyshev or CG solve.
(3) The per-cycle metric scales like 1/mu_crit: our runs give 1,474x-10,379x per cycle at xi=100. Its size therefore reflects the Richardson baseline.
(4) At xi=100 our W-cycle rho_W rises with L (0.559, 0.647, 0.707 at L=16, 32, 64). The exact two-grid rate stays at 0.472-0.495 (v58_twogrid_mu.py). Scale independence near criticality is therefore not shown.

**Fix.** (a) Rename the headline 'per-W-cycle contraction ratio vs four Richardson sweeps (not work-normalised)'. Add: 'work-normalised vs the same baseline about 4-10x (uniform) and 14-29x (scrambled); O(N) work with about 7-11 (uniform) or 3.3-5 (scrambled) fine-level-visit equivalents per cycle'.
(b) Replace Algorithm 2 line 12 with W_cycle = sum_z 2^z [5 nnz(A_z) + 2 nnz(P_z) + O(n_z)] + 2^(Z-1) n_Z^2, where n_1 = n_0/2 and n_(z+1) = n_z/4, and state the measured constant.
(c) Add a table of operations-to-tolerance, with setup included and excluded, for: AG-MG stand-alone, AG-MG as a CG preconditioner, CG, and oracle Chebyshev. Cover xi in {10, 100}, L in {16, 32, 64} and both fluxes, with the coarse smoother specified. Quote '4.00x' only together with its configuration.
(d) Restrict 'scale-independent' to fixed xi and L>=16.

**Notes.** Feasible now: reword, and use v58_agmg_vs_cheb.py as a template for the FLOP table.
Our rho_W values (Jacobi-0.5 coarse smoothing):
- xi=10: 0.5344, 0.5646, 0.5665.
- xi=100: 0.5592, 0.6470, 0.7065 (L=16, 32, 64).
W-cycle cost in fine-nnz units: 79.0, 89.4, 94.6 (uniform) and 26.8, 29.9, 31.5 (scrambled).
Including the excluded AG-MG setup would only strengthen the xi=10 conclusion.

## H36 [outline_silent] prio medium, wording_scope, feasible yes

**v1.1 issue.** Thm 6.14 Part 3 / C.12 gives k_warm = O(ln(eps_U/(Delta_gap eps_tol))) 'independent of system volume L^2'. That needs an L-uniform gap at lambda_lo. For pi-flux at fixed lambda_lo=0.12, dim V_low grows from 8 to 1704 (L=8 to 128), and the gap shrinks roughly like L^-2 (0.110 to 0.0033). The Davis-Kahan bound sin Theta <= 8 eps_U/Delta_gap is vacuous once 8 eps_U >= Delta_gap, which already happens in the paper's own L=12 test (0.32 > 0.18). The main text also drops Delta_gap.

**v2.0 evidence.** Sec 6: '漂移热启动刷新快 3.6×–12.2× 并保持漂移后 ρ_W = 0.4636'. Sec 10.1: '漂移热启动快 3.6×–12.2× 并修复 L=64 停滞'. The volume-independence theorem is not restated.

**Residual.** Only empirical warm-start figures are given. The outline does not say what the 3.6x-12.2x ratio measures, or at which L, eps_U, lambda_lo and sweep counts. If Thm 6.14(3)/C.12 stays in the paper, its L-independence claim and the missing hypothesis 8 eps_U < Delta_gap remain wrong. 'Fixes the L=64 stall' is consistent with the gap closing, but is not explained.

**Fix.** Restate: 'If ||A(t1)-A(t0)||_op <= 8 eps_U <= Delta_gap/2, then k_warm <= ceil( ln(C eps_U/(Delta_gap eps_tol)) / ln(1/rho_cheb) ), where rho_cheb = (sqrt(kappa_hi)-1)/(sqrt(kappa_hi)+1) and kappa_hi = lambda_hi/lambda_lo. The bound is L-independent only for families with an L-uniform gap at lambda_lo. For pi-flux with fixed lambda_lo, Delta_gap = O(L^-2), so k_warm grows at least like 2 ln L, and the hypothesis fails once 8 eps_U >= Delta_gap.' Define the 3.6x-12.2x ratio (sweeps or FLOPs, warm vs cold) and give L, eps_U and lambda_lo for each value.

**Notes.** Feasible now: the corrected statement is standard Davis-Kahan plus the Chebyshev minimax bound. Gap data: scripts/V5_multigrid_speedups/h36_gap.py.

## A04 [unresolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** The headlines (abstract, contribution 4, Table 6 row 4, Sec 7.2) say 'PSPACE-complete for scaling S_k'. They drop the qualifier 'bounded-length walk with binary-encoded l' that the formal statements carry (Jerrum 1985). Without a length bound, one-vertex instances reduce to subgroup membership, which is in P (Schreier-Sims). General unrestricted walk reachability is NP-complete.

**v2.0 evidence.** Sec 5: '以及 4D-CTF 自身四界（定群游走 NL-c、鸽巢界 K_m T_passes=Ω(K_hom)、有向简单路 NP-c、可扩展 S_k PSPACE-c）'.

**Residual.** '可扩展 S_k PSPACE-c' still lacks the binary length bound and still sits in a list with unrestricted-walk regimes. The list also presents problem complexity classes as '4D-CTF's own bounds'.

**Fix.** 'Walk reachability over S_k (k=Theta(n)) with a binary-encoded length bound l is PSPACE-complete (Jerrum 1985, via a one-vertex multigraph embedding). With unary l it is in NP. Without a length bound it is NP-complete in general (in NP by the coset lemma, NP-hard on layered DAGs), and in P on strongly connected graphs (the walk labels form one coset H_s q; Schreier-Sims).' Write '定群游走' as 'fixed finite G, directed graph, unrestricted walks: NL-complete (L for undirected graphs with inverse labels)'. Label K_m T_passes = Omega(K_hom) as a bound on the K_m-head protocol only.

**Notes.** Feasible now: reword using known results. Evidence: scripts/V6_complexity/a04_group_reach.py and a04_np_hard_dag.py.

## E19 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** Table 5 row B2 / B.2(i) says a Theta(n)-cell machine 'simulates DSPACE(n) CAs/TMs; captures all of P'. With Theta(n) cells and poly(n) time it decides at most DTISP(poly(n), O(n)), which is contained in P intersected with DSPACE(n). 'Captures P' would need P to be contained in DSPACE(n), which is open; P != DSPACE(n) is known (Book 1974). A poly-time simulation of all of DSPACE(n) would give PSPACE = P. The CA embedding is only sketched.

**v2.0 evidence.** No counterpart. Sec 5 only says '明确拆分无 CoT Transformer（⊆TC^0）与 CoT/RDT（P）', which is about transformers.

**Residual.** The false 'captures all of P' claim is neither corrected nor withdrawn, and v2.0 adds no machine model.

**Fix.** Table 5 B2: 'Theta(n) cells, O(1)-bit latches, T(n) = poly(n) steps: simulates a linear-space deterministic CA/TM for poly(n) steps, hence decides languages in DTISP(poly(n), O(n)), contained in P intersected with DSPACE(n). With poly(n) cells, and granting the CA embedding, it decides P.' Either derive the CA embedding from the field equations or state it as an assumption of the machine model (see E25).

**Notes.** Feasible now: a standard complexity restatement. A field-level proof of the CA embedding is a separate, partial task.

## E20 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** Prop 5.3(ii) / B.2(ii) claim that the chiral wave decides directed reachability (NL-complete). Under condition (5.2) it actually decides undirected connectivity (L-complete). The coupling G(U)v does no work and vanishes at rest, so the equilibria do not depend on kappa. A 2160-point parameter scan found no directional regime. The 17.944x figure is a lossless group-velocity ratio, not an amplitude gain.

**v2.0 evidence.** Sec 5 lists '定群游走 NL-c' among '4D-CTF 自身四界' without naming a field mechanism. Sec 3.2: '纯速度洛伦兹力 Gv 保 Gibbs 测度但不加速一维 Kramers 势垒逃逸' and 'G(U)^T=-G(U) 严格不做功' concede that velocity-only forces do not change equilibria.

**Residual.** Prop 5.3(ii) is neither withdrawn nor corrected. The Sec 5 phrase '4D-CTF 自身…定群游走 NL-c' can be read as saying that the field decides NL-complete reachability. In fact only algorithmic latches (Protocol 1B, within its declared domain) supply direction.

**Fix.** Replace Prop 5.3(ii) by: 'Under (5.2) the bistable wave excites exactly the undirected connected component of s, so it decides undirected s-t connectivity (L-complete). The gyroscopic term G(U)v leaves equilibria unchanged and cannot enforce edge orientation. Directed (NL-complete) reachability is decided by the algorithmic K_m-head latch protocol (Protocol 1B) within its declared domain, not by the field dynamics.' Drop the amplitude reading of 17.944x; it is a group-velocity ratio in the lossless, massless limit.

**Notes.** Feasible now: withdraw and restate. A genuinely directed field mechanism, such as edge-local latches that veto backward switching, would need a new design and proof. Evidence: scripts/V6_complexity/e20_*.py.

## E21 [outline_silent] prio low, math_error, feasible yes

**v1.1 issue.** Thm 5.7(ii) labels 2-XOR '⊕L-complete'. 2-XOR satisfiability is signed-graph balance, so it is in L (L-complete under AC0). ⊕L-completeness needs equations of width >= 3. The holonomy criterion itself is correct (3000/3000).

**v2.0 evidence.** Not mentioned. Sec 3.1 item 8 keeps only the 3-body cell potential '（遵守 3D 局域性诚实二分法）'.

**Residual.** The wrong label persists unless it is corrected in the paper body.

**Fix.** '2-XOR (x_i ⊕ x_j = c_ij) is satisfiable iff H_C = +I_2 on every cycle. The problem is in L (Reingold, via undirected connectivity of the double cover) and L-complete under AC0 reductions. ⊕L-completeness holds only for GF(2) systems of width >= 3.'

**Notes.** Feasible now: relabel only. Check script: scripts/V6_complexity/e21_2xor.py.

## E24 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** In Thm 5.10 / Table 7, the modular and expander latencies are bisection lower bounds, yet the work entries are written Theta. The cortical row's 'wins by Omega(N^(11/12)/d_h)' is really an upper bound; the guaranteed gain is Omega(N^(2/3)/d_h). The planar row's 3D O(k log N) contradicts tree dilation Omega(N^(1/3)/log N). The MH-FatRG columns have no upper bounds. Only the 3D-expander row (Valiant routing) is sound.

**v2.0 evidence.** Table 7 is not mentioned. Sec 1 adds '3D 局域路由下界：纯 3D 最近邻固定常数度静态图上的连续 PDE，无法以 O(1) 纤维宽度在 O(N log N) 内完成最坏 Rent-p=1 任意全置换路由'. Sec 2.1 keeps '总跨层二分带宽 Θ(L d_0 log_2 L)'.

**Residual.** The Table 7 defects remain unaddressed. The new Sec 1 bound does not name its resource. It is true for total work (Omega(N^(4/3))) but false for latency, since a 3D mesh routes any permutation in O(N^(1/3)) steps. It also needs a finite information-per-edge assumption. The same bisection argument applies to MH-FatRG (latency Omega(sqrt(N)/log N) for Rent p=1) and to any physical realisation of the hippocampal bus (see new issues).

**Fix.** Mark every Table 7 entry without a routing scheme as a lower bound (Omega). Replace the cortical 'wins by Omega(N^(11/12)/d_h)' with 'advantage between Omega(N^(2/3)/d_h) (O(N^(1/3)) mesh routing) and O(N^(11/12)/d_h)'. Drop the planar 3D O(k log N) entry, or restrict it to graphs with O(1)-dilation 3D embeddings. Restate Sec 1 as: 'with b-bit channels of O(1) width, a nearest-neighbour 3D lattice needs Omega(N^(1/3)/b) steps and Omega(N^(4/3)/b) node-steps to realise a worst-case (Rent p=1) permutation, versus O(log N) depth and O(N log N) work on a Benes network'.

**Notes.** Feasible now: these are standard bisection and mesh-routing results. Exponent checks: scripts/V6_complexity/e24_table7.py.

## E25 [outline_silent] prio medium, spec_gap, feasible yes

**v1.1 issue.** Def 5.1 gives no update map: no integrator, step size, number format or rounding rule. The O(1)-bit latches act as programmable controllers. There is no uniformity condition and no acceptance criterion for the three-valued output. b=O(1) bits is incompatible with volume-matched masses whose range spans Theta(N).

**v2.0 evidence.** Def 5.1 is not mentioned. Sec 4.2 gives a concrete discrete map for mem regeneration only: 'A_k := h μ_disc skew(X_k^T X_k^{⊙3}) … X_{k+1} := R_NS^m(Y_k)', with FP64/FP32 tests. Sec 2.2 keeps 'm(z) = 4^z τ_0^2 e^{2α_τ z}'; Sec 3.1 adds 'R_z := 2^{-z} R_0'; D.3 adds 'k_rad(z) = 16^{-z}…'. Sec 10.2(4): 'BF16/FP16 低精度舍入地板待 GPU 实测'.

**Residual.** The computational model is still undefined for the machine as a whole. v2.0 adds further scale-dependent constants (R_z ∝ 2^-z, w ∝ 4^z, k_rad ∝ 16^-z) whose dynamic range runs from Theta(N) to Theta(N^2). Constant-precision fixed point is therefore impossible; this needs Theta(log N) bits, or a Theta(log log N)-bit exponent in floating point.

**Fix.** Define the machine fully:
- state: numbers in a declared format with precision b(N);
- step map: a named integrator with step h (the T_2+NS map for mem; a dissipative splitting for (phi, v, q, U)) and a rounding rule;
- latches: a finite-state controller of stated size;
- uniformity: a logspace-uniform instance encoding and T(n);
- acceptance: SAT/UNSAT/ABSTAIN, with soundness required;
- precision: b = Theta(log N), or floating point with Theta(log log N) exponent bits.
Then restate Thm 5.2, Prop 5.3 and Table 5 inside this model.

**Notes.** Feasible now: definitional work. The T_2+NS map already supplies the mem component.

## F26 [partially_resolved] prio high, wording_scope, feasible yes

**v1.1 issue.** Thm 5.18 (six-way separation on E5) has no proof anywhere. Table 8's 'provable bottlenecks' are one-line assertions. The transformer row is conditional on TC0 != NC1, or TC0 != NL for mazes. DeltaProduct's 'b = Omega(log N)' is not a lower bound: integer-key reflections are exact, FP16 rounds to an exact permutation, and FP32 drifts about 2.4e-8 per step. No E5 run exists.

**v2.0 evidence.** Sec 5: '明确拆分无 CoT Transformer（⊆TC^0）与 CoT/RDT（P）' and 'R_curv>0 仅作…探针（绝非一般无解判定器）'. Sec 10.2(7): '同 FLOPs/挂钟对抗 Transformer+CoT/RDT/TRM/EBT，仍属下一阶段大规模 GPU 实证门控'. The only E5 run in Sec 10.1 is '协议 1B vs 符号 (v,g) BFS'.

**Residual.** Baseline comparisons are now explicitly future work, and R_curv is demoted to a probe, which removes Thm 5.18's third TRM ingredient. But Thm 5.18 and Table 8 are neither withdrawn nor relabelled. The no-CoT transformer bottleneck is still not stated as conditional. The DeltaProduct/Titans rows are not addressed: their state-size separation exists only because 4D-CTF's state is Theta(L^2), and their precision claim is not a lower bound.

**Fix.** Withdraw Thm 5.18 as a theorem and present E5 as a benchmark hypothesis. Keep only the provable conditional statements: 'log-precision fixed-depth transformers without CoT lie in uniform TC0 (Merrill-Sabharwal 2023). Hence they cannot track S_5 words unless TC0 = NC1, nor decide directed maze reachability unless NL is contained in TC0. With poly(N) CoT steps they recognise exactly P.' Rename Table 8's column to 'known limitation (proved / conditional / heuristic)', classified row by row. Delete 'needs b = Omega(log N)' for DeltaProduct.

**Notes.** Feasible now: withdraw and relabel. An unconditional separation is not feasible, since it would separate TC0 from NC1.

## F28 [partially_resolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** Thm 5.15's headline 'sharp calibrated mode sampling upon rapid quench' does not follow from its hypotheses. p_data is never used. The vacuum is a sphere in the lambda_min(A) eigenspace and does not single out the data modes u_m. A rapid quench keeps the pre-quench Gibbs basin masses. Whether the origin is a saddle or a maximum depends on the parameters.

**v2.0 evidence.** Sec 7: '希格斯势垒 ΔE_blur=λ_i/4 > 0 与保 Gibbs 测度 Langevin 采样确保多模态未来预测落在锐利流形模态上（0.00%–0.07% 模糊 vs 传统均方 EBT 100% 模糊）'.

**Residual.** 'Calibrated' is gone, but '确保…落在锐利流形模态上' still implies angular mode selection. The Higgs term only enforces the radial constraint: the origin is unstable and samples go to the vacuum manifold. Which modes appear, and with what weights, depends on an energy trained to encode p_data, which E_pot is not. The barrier formula lambda_i/4 holds only for A_i = 0. The 100% EBT blur is an analytic baseline (A07).

**Fix.** 'Theorem (radial anti-blur). If lambda > lambda_min(A), then phi=0 is an unstable critical point with barrier Delta E_blur = (lambda - lambda_min(A))^2/(4 lambda) above the vacuum manifold {||phi||^2 = 1 - lambda_min/lambda} intersected with the lambda_min(A)-eigenspace. Langevin dynamics with skew G preserves exp(-H/T), so samples concentrate near the vacuum manifold and off-manifold averages are unstable. Mode identities and weights are the Gibbs basin masses of the full energy at the pre-quench temperature; they match p_data only if E encodes p_data.' Define the blur metric and the test energy.

**Notes.** Feasible now: the radial statement is proved; sympy check of (lambda - alpha)^2/(4 lambda) is in v58_small_checks.py.

## F30 [unresolved] prio medium, design_change, feasible partial

**v1.1 issue.** Thm 5.12(iii)'s Dyck shift-register stack is asserted, not derived from the field equations. An unbounded LIFO spill via F_CH is impossible. The memory bank is fixed during RELAX, couples only to comp Q/V, has finitely many entries and is addressed by softmax content; at fixed d_q and precision only 2^O(b d_q) keys are distinguishable. Gate 2 lists this as future work.

**v2.0 evidence.** Sec 7: '语法手性带 Ω_syn（Dyck-k 局域栈 + LIFO 溢出）', with 'Φ_MH = -(1/β_h) log Σ_μ e^{β_h k_μ^T φ_Q} + …'. IF5: '与 N 无关的绝对锁定 … 绝不污染海马体总线'.

**Residual.** An unbounded LIFO via the hippocampal bus is still claimed, with the same content-addressed softmax energy (no stack pointer, finite bank). The shift-register mechanism is still undefined at field level. IF5's absolute mem lock rules out bus-driven refills of mem, so the v1.1 tension between Thm 5.12(iii) and 5.14(iv) persists.

**Fix.** Choose one of two routes.
(a) Restrict the claim to 'bounded-depth Dyck-(k, D_cort) recognition by an explicit finite-state local controller (algorithmic latches, as in Protocol 1B), with D_cort = O(1) per band'.
(b) Add an explicit external stack device with a pointer and its own write path into mem, outside F_CH. Specify its push/pop interface and prove it is compatible with the IF5 lock, i.e. writes pass only through the IF1-IF3 gates.

**Notes.** Option (a) is feasible now. An unbounded LIFO inside F_CH is not, because content addressing at fixed d_q and precision distinguishes only 2^O(b d_q) keys.

## F31 [outline_silent] prio low, wording_scope, feasible yes

**v1.1 issue.** GFRB's zero crosstalk holds by construction: entities use orthogonal localist codes and swaps are permutation matrices. The HRR comparison is not storage-matched ((M+1)^2 = 121 vs d = 16). SO(11) lies outside the head dimensions {4, 6, 8}, and any map S_10 -> SO(8)^K kills A_10. The task and jitter model are undefined. HRR's errors are a static capacity effect, not swap-driven.

**v2.0 evidence.** Sec 7: '实体关系区 Ω_ent（GFRB）'. Sec 2.2: 'GPU 推荐 d_m ∈ {8, 16}' and '经 3A 锁定无符号子群指针 ρ(S_{d_m-1}) ⊂ B_{d_m}^+'.

**Residual.** No GFRB claim is restated. With d_m = 16 now allowed, one head can faithfully track swaps among up to 15 entities: S_10 ⊂ S_15 -> B_16^+ via sigma -> P_sigma ⊕ sgn(sigma), with det +1 (checked). So the 'outside head dimensions' sub-point disappears if GFRB uses d_m = 16 heads. The by-construction nature, the storage mismatch, the undefined task and the static-error explanation all remain.

**Fix.** Restate Prop 5.13: 'With entities on the coordinate axes of a d_m = 16 mem head (M <= 15), and swaps as transpositions in rho(S_15) ⊂ B_16^+, crosstalk is zero by construction (localist orthogonal code).' Compare against HRR at matched storage (d about 121-256), define the QA task and jitter model, and report how error depends on swap count.

**Notes.** Feasible now. Embedding check: v58_small_checks.py item 7. HRR scripts: scripts/V7_language_cls_e5/f31_*.py.

## F32 [partially_resolved] prio medium, spec_gap, feasible partial

**v1.1 issue.** The E5 definition is a single sentence. It gives no generators, token format, sigma_e update rule, value of k, query distribution or metric. It does not say whether a 'valid directed path' is a walk or a simple path, and E1-E4 are undefined. No integrated 45x45, 2048-token run exists, and nothing is trained on mazes.

**v2.0 evidence.** Sec 10.1: 'exp_e5_bfs_and_curvature.py | 协议 1B vs 符号 (v,g) BFS、溢出安全、曲率语义 | 210 例 0/210 失配；K_m=4 在 Class III 达 100% 安全 OVERFLOW；朴素 R_curv>0⇒ABSTAIN 在 Class I 发生 100% 误拒答'. Sec 5 IF4: '声明域 D=(v_snap, s, t, g_target, H, absorbed-t, no-s-return, K_m)'.

**Residual.** A reproducible E5-type script now exists, and the declared domain fixes the query semantics: walks within horizon H, t absorbing, no return to s. But the outline still does not define the benchmark: generators, sizes, k, the token stream and sigma_e updates, Classes I-III, the ID/OOD split and the metrics. It compares only against symbolic BFS, with no learned baselines and no trained or field-level maze solver. E1-E4 remain undefined.

**Fix.** Add an E5 specification covering:
- grid sizes and maze/portal/gate generators with seeds;
- the group S_k and the value of k;
- token format and the sigma_e update rule;
- query distribution, with the SAT/UNSAT/OVERFLOW mix;
- definitions of Classes I-III and the ID/OOD split;
- ground truth = BFS on the covering graph restricted to domain D;
- metrics: accuracy, false-UNSAT rate, overflow rate, FLOPs.
Define E1-E4 or drop the label.

**Notes.** The specification is feasible now. Learned-baseline runs need GPU compute (an open gate in Sec 10.2(7)).

## E23 [outline_silent] prio low, proof_gap, feasible partial

**v1.1 issue.** The Thm 5.6 proof (B.3) bounds the net force only for s in [s_-, s_0]. For s > s_0 the proof's own frozen-neighbour model pins: at degree 4, F(0) = -1.4837 and the equilibrium is -0.1824, below the latch threshold 0. The acyclicity premise (a node crosses only after some neighbour has crossed) is unproven and fails at dt=0.2. The theorem's conclusions held in every simulation.

**v2.0 evidence.** Thm 5.6 (plain-maze bistable wavefront with parent pointers) is not mentioned. Sec 5 mentions only '机制 1A（K_m=1 自发旋节 KL 断裂…）' and '机制 1B'.

**Residual.** The proof gap persists if Thm 5.6 is kept.

**Fix.** In the overdamped limit, prove propagation with a comparison principle: the gradient system is cooperative because all couplings c^2 w >= 0, so a monotone sub-solution moving at positive speed forces propagation. Prove acyclicity from the ordering of crossing times. For the inertial system (m=1, gamma=1.5), either prove an overdamping condition or label the claim 'numerically verified' (30 random 45x45 mazes, FP32).

**Notes.** The overdamped case looks provable with monotone-system theory; the inertial case is open. Scripts: scripts/V7_language_cls_e5/e23_*.py.

## G34 [outline_silent] prio low, proof_gap, feasible partial

**v1.1 issue.** Thm 6.2 R1's lambda_gauge = mu_U/(2(c_U+1)) is a per-edge curvature, not a global spectral bound. Broken-generator gauge directions soften at long wavelength. lambda_min, and with it Thm 6.3's beta-window |beta| < lambda_min/L2, is set by the pinning: one pinned site gives ~V^-2 on a chain and ~1/V on the pyramid, while pinning every z=0 site keeps it O(1).

**v2.0 evidence.** Sec 3.1(6): '谱对数行列式 Morse 先验锚定（仅 comp）…（c_U>1，任意 d_c≥2 维数无关峰值回复角 155.38° 与规范谷曲率 μ_U^comp/(2(c_U+1))）'. Sec 8: '中心化 R-GEP（±β + Weingarten 修正）| O(1) 内存、O(β²) 偏差、零 Hopf 分岔'.

**Residual.** The outline states the per-edge curvature only, which is fine. It gives no global lambda_min bound, no beta-window and no pinning condition. Centered R-GEP's O(beta^2) bias and its zero-Hopf claim both need Hess >= lambda_min I along the nudged path.

**Fix.** Add a lemma: 'With the surface frame (J_0, A_0) active on all z=0 sites (strength kappa > 0) in both the free and the nudged phase, lambda_min(Hess_x E) >= c(kappa, w_0, mu_U, c_U) > 0, independent of L. With O(1) pinned sites, lambda_min = O(1/(L^D log L)) (Thm 6.13(4)). Gate cap: lambda_min <= mu_w min_e wbar_e(1 - wbar_e).' State the beta-window |beta| < lambda_min/L2 with this lambda_min.

**Notes.** The L-uniform bound with all-surface pinning is supported numerically: about 0.385 for kappa=1 up to L=128 (scripts/V8_learning/g34_gap.py). It looks provable with a weighted Poincare inequality, because the volume-matched vertical weights (∝ 4^z) give every vertex bounded effective resistance to the pinned surface. That proof has not been written.

## G35 [outline_silent] prio low, wording_scope, feasible yes

**v1.1 issue.** Thm 6.2 Part 1's nullity formula (6.5) needs b1 = 0 for the 2-complex of beta>0 plaquettes. In general the nullity is (6.5) + b1·C(d-1,2), from flat holonomy moduli in the stabilizer. The formula fails on the tori of Sec 4.2 / Thm 6.14 and on the non-simply-connected K of Thm 3.11(4), and R2's positivity fails for b1 > 0. The paper's own pyramid has b1 = 0. The sub-claim that beta_comp > 0 was hidden is wrong.

**v2.0 evidence.** Thm 6.2 Part 1 and R2 are not restated. Sec 2.2 keeps 'β_comp(z) ∝ 4^z'. The pi-flux AG-MG of Sec 6 still runs on periodic lattices.

**Residual.** Unless the b1 = 0 hypothesis is added, Part 1 and R2 are false on tori.

**Fix.** Add the hypothesis 'the 2-complex of beta_comp > 0 plaquettes has b1 = 0 (true for the pyramid K of Def 3.1)'. Give the general formula dim ker Hess = (6.5) + b1·C(d-1,2), and note that R1 lifts the extra moduli with curvature lambda_gauge.

**Notes.** Feasible now. Nullity checks: scripts/V8_learning/g35_kernel.py.

## H37 [outline_silent] prio medium, spec_gap, feasible yes

**v1.1 issue.** Thm 6.10 / C.9: the Gibbs density on (phi, v, q, U) cannot be normalised. The gate logits q enter only through sigma(q) and a bounded KL term, so Z(theta) = infinity and q-Langevin drifts to saturated gates. The score-covariance identity (6.22) and the Regime-B basin-probability reading are therefore unjustified. Possible fixes: freeze q, add a confining prior, or compactify the gate variable.

**v2.0 evidence.** Sec 3.1 is unchanged: 'w_ij = w_min + Δw σ(q_ij)' and 'E_gate^comp = Σ_e μ_w(z_e) D_KL(w̃_e ‖ w̃_e^base)'. Sec 3.2: '纯速度洛伦兹力 Gv 保 Gibbs 测度'. Sec 7: '保 Gibbs 测度 Langevin 采样'. Sec 8 relies on Gibbs-sampling estimators: 'SLCV-RB 有限 (M, K_loc) 批 U-统计量' and 'IR-Coarse RB … 闭式解析积分 c | φ_UV'.

**Residual.** The non-normalisable q direction is unchanged, and v2.0 relies on Gibbs sampling more heavily than v1.1. Psi_R saturation can also create unconfined directions: the mem wavelet slot-1 has lambda^(1) = alpha_1 = 0 and all 5A couplings cut, so it is unconfined if Psi is applied to the parent slot, as '统一作用于父子节点' suggests (see new issues).

**Fix.** State a normalisability lemma: 'Z(theta) < infinity if every coordinate of phi is confined (quartic with lambda_i > 0, or a positive-definite quadratic term), U is compact, v is Gaussian, and q is either frozen during sampling (treated as parameters) or given a confining prior (mu_q/2)||q - q_base||^2 (or wbar in (0,1) with a Beta reference measure).' Apply it in Sec 8 and say which variables are sampled. Specify whether slot-1 enters unsaturated (quadratic r_P term) or is an algebraic constraint.

**Notes.** Feasible now. Earlier numerics: scripts/V8_learning/h37_q_normalizability.py (Z_R grows linearly in R). Saturation divergence check: v58_small_checks.py item 6.

## Additional findings

- **V5** [outline_silent] Thm 4.8(2) is contradicted by Table 4 rows inside its own stated class: domain wall at L=32 has rho_W 0.761 (48.8x), uniform pi-flux at L=32 has rho_2G 0.528, and rough SO(4) with sigma_F=0.25 at L=32 has rho_W 0.692 (65.8x). 'Proved' for domain walls and rough fields is numerical only. — Sec 6 quotes only the pi-flux ranges and '强粗糙 Haar-SO(4) … 24–61×'. Thm 4.8(2)'s range (66x-143x, rho_W 0.54-0.69) must be widened to >=48.8x, or domain walls removed from the class. 'Proved' should become 'numerically observed'. Sec 6's '不宣称跨越 NP-难非线性势垒' still presupposes NP-hard barriers that are not established for this continuous model (A06). Sec 5 now demotes R_curv>0 to a probe, so Thm 4.8(4)'s 'ABSTAIN when R_curv>0' must be revised too.
- **V5** [outline_silent] The static baseline is inconsistent between Table 11 (rho_MG 0.992, 1.1x, consistent with theory) and Table 4 (0.949-0.976 at L>=16, ruled out by the Xu-Zikatanov bound). — v2.0 states the correct '静态常向量粗化坍塌为 1.000×' but not the table correction. Fix together with D14.
- **V5** [partially_resolved] The 2-slot rho_2G column is genuine (exact 0.3971, 0.4489, 0.4487 at L=8, 16, 32). The W-cycle rho_W depends strongly on the coarse smoother (38x-113x at L=32) and rises from L=8 to L>=16, so 143.6x is a small-lattice value. — The 84.0x floor is now included, and Sec 2.1 reuses the exact two-grid value 0.3971. But the coarse smoother is still unspecified, and 143.6x (L=8) remains the top of a range called scale-independent. Our re-run with an ideal setup at L=32 gives 38.0x with Richardson-0.14 coarse smoothing and 102.0x with Jacobi-0.5 (v58_agmg_vs_cheb.py).
- **V5** [outline_silent] Static capture: the caption's 'worst-case Valley-2 hits 0.1250' and Table 12's '12.5% capture' are wrong. The exact worst-case static capture over the ground space is 0 (mean 0.4268, max 0.8536). — Consistent with v2.0's 1.000x. Replace 0.125 / 12.5% with 0 as the worst case and report the mean.
- **V5** [outline_silent] The Davis-Kahan step in Thm 6.14 / C.12 needs 8 eps_U << Delta_gap, which fails in the paper's own L=12 test (0.32 > 0.18). — See H36: add the hypothesis 8 eps_U <= Delta_gap/2 and keep the Delta_gap dependence.
- **V5** [partially_resolved] Notation: Table 4's 'weighted Jacobi (omega=0.14)' is actually Richardson, x <- x + 0.14(b - Ax). Eq. (4.6)'s lambda_max(A_0) ≈ 6.8-8.0 should be 5.667 for pi-flux; 6.83 is lambda_max(K_0). — Sec 2.1 uses '条件数 566.69' = 5.6669/0.01, which implies the correct lambda_max(A_0) = 4 + 2 sqrt2 - lambda_1 + mu. The smoother naming is not addressed.
- **V5** [outline_silent] Gate 1 (Table 13) requires 'pi-flux AG-MG >= 100x'. The paper's own uniform L=32 result (84.0x) fails it, and the uniform/scrambled split at L=32 (84.0x vs 100.2x) is within setup randomness. — v2.0's own floors (84.0x uniform, 83.6x scrambled) would also fail the criterion if it were kept; the split is now consistent with gauge covariance. v2.0 renumbers the gates without a mapping to v1.1 Table 13: Sec 4.3 'Gate 4' is the zero-Q_t writer theory, Sec 8 says '彻底闭合 Gate 3', and Sec 10.2 uses Gate 2 for kernels and 'Gate 1 / 4 / 5' for open-domain GPU comparisons. Publish a gate table, and either drop the AG-MG criterion or restate it as work-normalised vs CG/Chebyshev.
- **V6** [informational] Correct parts: the formal PSPACE statements with a binary bound (Prop 4.4(iii), Thm 5.4(iv), B.2); the Thm 5.7(ii) holonomy criterion (3000/3000); the Thm 5.6 constants (margin +2.3815); and Table 7's 3D-expander row (Valiant routing, beats attention in work for N >> d_h^(3/2)). — Keep these. v2.0 Sec 1's 3D routing bound agrees with the 3D-expander row when read as total work Omega(N^(4/3)).
- **V6** [outline_silent] Table 6 row 4 justifies hardness by 'exponential covering space k!|V| forbids poly-head worst-case solution'. A large group order is not a hardness argument: Schreier-Sims decided membership in a subgroup of S_80 with a 119-digit order. — v2.0 keeps '可扩展 S_k PSPACE-c' with no justification. Cite only Jerrum's binary-length reduction; the covering-space argument holds only conditionally (e.g. P != PSPACE).
- **V6** [unresolved] The 'four-regime dichotomy' compares different problem variants: unrestricted walks (NL), simple paths (NP) and binary-bounded walks (PSPACE). Unrestricted walks with scaling S_k are NP-complete, and in P on strongly connected graphs. — Sec 5's '4D-CTF 自身四界（定群游走 NL-c、鸽巢界…、有向简单路 NP-c、可扩展 S_k PSPACE-c）' reproduces the same mixed list. Rewrite it as a table with columns for path notion, group family, length bound and complexity, and add the unbounded-walk / scaling-S_k row (NP-complete).
- **V6** [outline_silent] Table 6 lists 'S_5^m' under PSPACE, which is unsupported: Jerrum's hardness needs S_k with growing k. — Not repeated in v2.0, which lists only '可扩展 S_k'. Make sure the paper's table also drops 'S_5^m … PSPACE'; NP-completeness on DAGs via subset-product is fine.
- **V6** [outline_silent] E20 on mazes: at Thm 5.6's parameters the excited set equals the undirected component (100/100 nodes), never the directed-reachable set (13-24 nodes), for kappa = 0, 2, 10. A 2160-point scan found no setting that passes all five directed tests. — See E20. v2.0 provides no field-level directed mechanism; direction comes only from Protocol 1B's algorithmic latches.
- **V6** [outline_silent] Prop 3.16's 17.944x = (sqrt5 + 2)^2 is a group-velocity ratio in the lossless, massless limit, but Prop 5.3(ii) cites it as an amplitude gain. — Sec 3.2 now concedes that velocity-only gyroscopic forces leave the Gibbs measure and escape unchanged ('纯速度洛伦兹力 Gv 保 Gibbs 测度但不加速一维 Kramers 势垒逃逸'), consistent with the verdict. The amplitude reading must still be removed from the paper body.
- **V6** [outline_silent] E24: the binary-tree dilation contradiction is asymptotic; the ball-counting bound exceeds k log2 N only near N = 2^30. — Informational for the E24 fix: drop or restrict the planar 3D O(k log N) entry.
- **V6** [outline_silent (aggravated)] E25: b = O(1)-bit arithmetic conflicts with the volume-matched masses m_i = 4^(z_i) tau_0^2 (times e^(2 alpha_tau z_i)), whose dynamic range is at least Theta(N). — v2.0 keeps 'm(z) = 4^z τ_0^2 e^{2α_τ z}' (Sec 2.2) and adds 'R_z := 2^{-z} R_0' (Sec 3.1) and 'k_rad(z) = 16^{-z}…' (D.3), so ranges now run from Theta(N) to Theta(N^2). Any constant-precision claim needs b = Theta(log N) in fixed point, or a Theta(log log N)-bit exponent. Sec 10.2(4) concedes that BF16/FP16 behaviour is untested.
- **V6** [editorial] Location note: the concern's '§7.2 wall 2' is list item 3 on p. 48, because the first list item renders empty. — Check list numbering in the v2.0 build.
- **V7** [outline_silent] The Appendix B preamble (p. 66) promises complete proofs for every §5 theorem, which is false for Thm 5.18. — Withdraw or relabel Thm 5.18 (F26) and correct the preamble.
- **V7** [unresolved] Tension: Thm 5.12(iii) needs a refill write from Omega_hipp into mem, which Thm 5.14(iv) forbids (hippocampal coupling can never move mem out of its basins). — Sharper in v2.0: IF5 promises '与 N 无关的绝对锁定 … 绝不污染海马体总线', while Sec 7 keeps 'Dyck-k 局域栈 + LIFO 溢出'. No write path from the bus into mem is modelled (see F30).
- **V7** [partially_resolved] Thm 5.15's anti-blurring is radial only. With E_pot alone, Langevin samples on the vacuum sphere are uniform, and unbalanced-mode MSE outputs are projected outward along the mean direction. — 'Calibrated' is dropped, but '确保多模态未来预测落在锐利流形模态上' still implies angular mode selection (see F28).
- **V7** [informational] Correct parts: Thm 5.15's barrier/Hessian algebra and Gibbs invariance (sympy); the (5.2) margin 2.38153; Thm 5.6's propagation and acyclicity, which held in all FP32 simulations; and the HRR error rates (59.7% / 4.6%), which are faithful to static HRR. — Keep these. Note that v2.0's 'ΔE_blur = λ_i/4' is only the A = 0 special case of the verified (lambda - lambda_min)^2/(4 lambda) (see new issues).
- **V7** [outline_silent] DeltaProduct's 'b = Omega(log N)' depends on the implementation. In FP16 the normalised reflection rounds to an exact permutation, integer keys are exact at any precision, and FP32 drifts about 2.4e-8 per step (about 5e-5 at N = 2048). — DeltaProduct and Table 8 are not mentioned. Sec 1's '香农模拟–数字分离律 … 必然按 Θ(√N σ) 漂移' restates the same heuristic as a law (see new issues).
- **V7** [editorial] Formatting artifact: Thms 5.7, 5.9, 5.11, 5.12 and 5.14 open with an empty '(i)', which shifts proof labels by one. — Not visible in the Markdown outline; check the typeset v2.0 paper.
- **V8** [informational] Correct parts: lambda_gauge = 0.5714285714 per edge; the V=3 SO(3) triangle nullity of 8; and a finite-difference Hessian of the full comp energy matching C.2's quadratic form to 1e-7. — v2.0 Sec 3.1(6) correctly keeps mu_U/(2(c_U+1)) as a per-edge '规范谷曲率'.
- **V8** [informational] 'Dimension-independent' holds for the global spectrum too: the L=4 pyramid gives the identical lambda_min = 0.4345076780 for d = 3 and d = 4. — Consistent with v2.0's '维数无关'.
- **V8** [informational] The architecture's complex K (Def 3.1) has b1 = 0 for every size tested, so Thm 6.2 Part 1 and R2 hold on K. The gap bites only on tori and on the non-simply-connected K of Thm 3.11(4). — Use this as the added hypothesis for G35.
- **V8** [outline_silent] Gate cap: at a flat vacuum q decouples and Hess_qq = mu_w wbar(1 - wbar) per comp edge. Hence lambda_min <= mu_w min_e wbar_e(1 - wbar_e), about 0.0066 for q_base = 5, which shrinks the beta-window. — v2.0 keeps the same gate parameterisation ('w_ij = w_min + Δw σ(q_ij)', bounded KL). State the cap next to Thm 6.3's window and centered R-GEP.
- **V8** [outline_silent] RELAX has J = 0, and Thm 6.2 assumes J = 0 and A = alpha I, so the (d-1) global rotations stay exact zero modes unless the (J_0, A_0) surface frame stays active in both phases. A size-uniform lambda_min needs that frame on Theta(L^D) z=0 sites (Thm 6.13(4)). — v2.0 says 'E_mc：严格仅作用于 z=0 边界端口 Ω_read ∪ Ω_hipp'. If pinning comes only from port sites, and there are o(L^D) of them, lambda_min can collapse to O(1/(L^D log L)). The outline must say where the pinning frame acts.
- **V8** [editorial] Citation correction for G35: continuous memory in flat holonomy is Thm 3.11 Part 4 (§3.4, p. 15), not §3.3. — Does not apply to the outline.
- **V8** [editorial] Thm 6.10 (and Thms 6.2-6.5 and 6.12-6.14) print an empty item '1.', so the statement items map to C.9's Parts shifted by one. — Check the typeset v2.0 paper.

## New issues

- **v2.0 §6 (AG-MG headline)** [high] At the headline's xi=10, the claimed AG-MG 'acceleration' loses to a textbook solver once work is normalised, and the xi=100 FLOP claim is underdetermined. Oracle Chebyshev needs 3-8x fewer operations than an ideal 2-slot W-cycle at xi=10. At xi=100 the W-cycle wins only by 0.7-3.1x in our accounting, against the outline's 4.00x with an unstated configuration. The per-cycle metric grows like 1/mu_crit, and at xi=100 the W-cycle rate degrades with L. — Evidence: ../scripts/audit/v58_agmg_vs_cheb.py. Setup: exact-ground-space block-QR hierarchy, 2+2 Richardson 0.14 on the fine level, Jacobi 0.5 or Richardson 0.14 on coarse levels, nnz-based multiply-adds, tolerance 1e-8, setup excluded. Cheb/MG work ratio at xi=10 is 0.12-0.16 (uniform) and 0.26-0.34 (scrambled) for L=16-64; at xi=100 it is 1.45, 0.96, 0.73 (uniform) and 3.14, 2.11, 1.60 (scrambled). At xi=100, rho_W = 0.559, 0.647, 0.707 for L=16, 32, 64, while the exact two-grid rate is 0.472, 0.4925, 0.495 (v58_twogrid_mu.py). Per-cycle 'speedups' at xi=100 range from 1,474x to 10,379x.
- **v2.0 §6 (Mode II)** [medium] Sec 6 also asserts scale-independent W-cycle acceleration for Mode II (zero all-reduce, N_v=12), but v1.1's own Mode II data degrade with L. This matches the growing low-mode space below the fixed lambda_lo. — Evidence: Sec 6: '（Mode I 金字塔树规约 N_v=8；Mode II 零全规约 1-跳 N_v=12）恢复尺度无关 W-cycle 加速'. v1.1 Table 11 (Mode II, lambda_lo=0.12, k_smooth=36) gives 139.7x, 108.7x, 67.4x at L=8, 16, 20. dim V_low below 0.12 grows from 8 (L=8) to 40 (L=16) to 104 (L=32) (h36_gap.py). v1.1 Remark 4.7 says a cold setup at L=64 needs Chebyshev degree O(L).
- **v2.0 §6 / §10.1 (numbers vs v1.1)** [medium] AG-MG figures changed from v1.1 with no regenerated tables or protocol, so a paper that keeps v1.1's Table 4, Remark 4.7 and Table 12 will contradict its own Sec 6. The Haar range also merges two modes. — Evidence: v1.1 Table 4 scrambled pi-flux: 143.5x, 109.7x, 100.2x, 101.8x (L=8-64). v2.0 '搅乱 83.6×–143.5×': 83.6x implies rho_W 0.6259, which is not in v1.1. v1.1 warm start '6–12-sweep 84.3×–109.1×' vs v2.0 '刷新快 3.6×–12.2×' and 'ρ_W = 0.4636', with no L given. Haar '24–61×' merges Mode II 24.1-32.3x with Mode I 45.5-61.5x.
- **v2.0 §1 (3D routing lower bound) and §2.1** [medium] The 'hard boundary' omits its resource and a channel-capacity assumption. It is true for total work (Omega(N^(4/3)) node-steps) but false for latency, since a 3D mesh routes any permutation in O(N^(1/3)) steps. Bisection bounds also need b-bit or noise-limited channels, because real-valued PDE states are unbounded in information. The same bound applies to the chosen alternative, and the hippocampal bus has no VLSI accounting. — Evidence: Sec 1: '…无法以 O(1) 纤维宽度在 O(N log N) 内完成最坏 Rent-p=1 任意全置换路由'. Sec 2.1: '所有跨空间长程语义通信必须经由 MH-FatRG 纵向金字塔与独立海马体总线 Φ_MH 完成'. With Cut_MH-FatRG = L d_0 log2 L (Sec 2.1), a Rent-p=1 permutation needs latency >= N/(sqrt(N) log sqrt(N)) = Omega(sqrt(N)/log N). That is asymptotically worse than the 3D cube's Omega(N^(1/3)) (v1.1 Table 7).
- **v2.0 §8 (IR-Coarse RB) vs §10.2(5)** [medium] Sec 8 says IR-Coarse RB is '对任意近似正交延拓子 P 严格零偏且无条件降噪'. This holds only when c given phi_UV is exactly Gaussian, i.e. the energy is quadratic in the coarse coordinates. Sec 10.2(5) admits use on '二次/弱非谐' coarse spaces. For any anharmonic energy (e.g. the Higgs quartic), a closed-form Gaussian integral is biased, so the two sections contradict each other. — Evidence: Check with E(c) = a c^2/2 + l c^4/4, T=1, comparing the Gaussian closed form (Hessian at the minimum) with the exact <c^2>. Relative bias: +12.5% (a=1, l=0.05), +72.7% (a=1, l=0.5), +3268% (a=0.01, l=0.05); 0 for l=0. Source: v58_small_checks.py item 5. The theorem should be restricted to Gaussian conditionals, or the closed form used only as a control variate whose mean is known exactly.
- **v2.0 §3.1 item 3 / §3.2 / §8 (Psi_R saturation)** [low] Psi_R saturation can make the Gibbs density non-normalisable and the dynamics underdetermined. Sec 3.1 says Psi acts '统一作用于父子节点' while the 5A identity is written for unsaturated phi_P^(1). If Psi is applied to the parent slot-1, which has λ^(1) = α_1 = 0 and all couplings cut, the energy is bounded in that direction. The Gibbs factor then cannot be normalised there, and the slot has a non-compact set of equilibria. If slot-1 enters linearly, or is an algebraic constraint, there is no problem. — Evidence: Sec 3.1 item 3: 'mem 垂直 RG 胞腔同步施加 Ψ_{R_{z_c}}（…统一作用于父子节点…）' and 'φ_P^{(1),mem}(t) ≡ ¼Σ_c ε_c U Ψ(φ_c)'. In d=2, the integral of exp(-||Psi_R(x) - y||^2/(2T)) over |x| < rho divided by rho^2 tends to 0.066 for rho = 10-1000, so it diverges like rho^2 (v58_small_checks.py item 6).
- **v2.0 §7 (anti-blur barrier)** [low] The barrier 'ΔE_blur = λ_i/4' is correct only for A_i = 0. For the stated mem potential with A_i = alpha I, the barrier is (lambda_i - alpha)^2/(4 lambda_i); in general it is (lambda - lambda_min(A))^2/(4 lambda), as v1.1 Thm 5.15 had it. — Evidence: sympy: V(0) - V_min = (alpha - lam)^2/(4 lam) for V = lam/4 (r^2 - 1)^2 + alpha r^2/2 (v58_small_checks.py item 4). Sec 3.1 item 1 sets 'A_i^mem = α^mem(z_i) I'.
- **v2.0 §7 (F_CH non-negativity)** [low] 'Φ_MH … ≥ 0' depends on the undefined constant Phi_0. Let f(x) = -(1/beta_h) LSE(beta_h K x) + (gamma_q/2)|x|^2. Then min f lies in [-Kmax^2/(2 gamma_q) - ln(M)/beta_h, -Kmax^2/(2 gamma_q)], with Kmax = max_mu |k_mu|. So Phi_MH >= 0 requires Phi_0 >= Kmax^2/(2 gamma_q), and Phi_0 = Kmax^2/(2 gamma_q) + ln(M)/beta_h is sufficient. Phi_0 depends on the stored bank. — Evidence: v58_lse_bound.py: 400 random and adversarial instances, global multistart. min(min f - lower bound) = -1.4e-14 and min(upper bound - min f) = -4.5e-13, i.e. both bounds hold to rounding. With nearly coincident keys the lower bound is tight to a relative 2.8e-6.
- **v2.0 §8 (learning-track labels)** [low] Sec 8 claims '全尺度无偏局域' learning, but the tracks are not all unbiased or local. Centered R-GEP has O(beta^2) bias, and the WRITE track uses a Revolve O(log T) checkpointed adjoint, which is non-local in time. SLCV-RB is called '严格零偏', yet an '外驱偏差 1.64%' is reported without saying whether that is Monte Carlo error. — Evidence: Sec 8 title '全尺度无偏局域信用分配体系'. Rows: '中心化 R-GEP … O(β²) 偏差'; '`Revolve` O(log T) 伴随'; '严格零偏 … 外驱偏差 57.48% → 1.64%'.
- **v2.0 §3.1 item 6 (log-det anchor)** [low] The '维数无关峰值回复角 155.38°' is stated for all c_U > 1, but it depends on c_U: theta_peak = arccos(-1/c_U). 155.38° holds only at c_U = 1.1; c_U = 2 gives 120°. — Evidence: The single-plane torque mu sin t/(c_U + cos t) has its maximum where c_U cos t + 1 = 0. Brute force gives 155.380° (c_U=1.1) and 120.000° (c_U=2); see v58_small_checks.py item 2.
- **v2.0 §5 (Protocol 1B resonance, cross-reference to the V1-V4 audit)** [low] The d_m=8 resonance gap is wrong. For the stated nesting rho(S_5) ⊂ rho(S_7) ⊂ B_8^+, and for the standard 3·1_+ ⊕ 1_- ⊕ 4_+ embedding, the maximum of M over distinct pointers is 0.625, attained on 3-cycles (chi = 5). The gap is therefore (0.625, 1), not (0.75, 1). tau = 0.875 still separates, but it was derived from the wrong gap; the midpoint is 0.8125. — Evidence: Exhaustive enumeration (v58_resonance_d8.py). S5 in B6+: {-1/6, 0, 1/6, 1/3, 1/2}, max 0.5. S5 in B8+: {0.125, …, 0.625}. S7 in B8+: {-0.125, …, 0.625}. Sec 5 says 'd_m=8 谱隙 (0.75, 1.00) 对应 τ_match^{(8)}=0.875'.
- **v2.0 §2.1 (architecture rule D.4, MGG shortcuts)** [low] The 'exact falsification' of MGG shortcuts compares two-level rates of two different operators. Condition number 566.69 -> 39.09 is an improvement for a solver; the real objection is that the shortcuts change the physics (correlation length) and the coarse sparsity. The evidence is also a single 8x8 instance with 24 shortcuts, which does not support '精确证伪'. — Evidence: Sec 1: '…（MGG）已被精确证伪'. Sec 2.1: '条件数因扩展图过平滑坍塌（566.69 → 39.09）… 精确两层收缩率从 0.3971 恶化至 0.7353'. 566.69 = lambda_max(A_0)/mu_crit = 5.6669/0.01 for pi-flux, matching our exact L=8 two-grid rate 0.3971.
- **v2.0 §1 (Shannon analog-digital separation law)** [low] '连续语义载荷必然按 Θ(√N σ) 漂移' is a model assumption, not a law: it presumes independent unbiased per-step noise with no restoring or rounding dynamics. Discrete-valued carriers do not drift, e.g. integer-key reflections, FP16-rounded permutations, or the paper's own l4 crystal lock. The same heuristic underlies the unsupported DeltaProduct 'b = Omega(log N)'. — Evidence: Sec 1 item 3. The v1.1 review (f26_deltaprod.py) found zero drift over 1e6 steps in FP16 and with integer keys.
- **v2.0 §4.3 / §8 / §10.2 (gate taxonomy)** [low] The gate numbering is redefined with no mapping to v1.1. 'Gate 4' is both a solved theory result (Sec 4.3) and an open GPU gate (Sec 10.2(7)). 'Gate 3' is declared closed by the learning section, although v1.1 Gate 3 was web-scale pretraining. v1.1 Gate 1's 'pi-flux AG-MG >= 100x' criterion is silently dropped, and v2.0's own 84.0x/83.6x would fail it. — Evidence: Sec 4.3 '零 Q_t 矩阵监督自由基 Gate 4 理论'; Sec 8 '彻底闭合 Gate 3'; Sec 10.2(6) 'Gate 2'; Sec 10.2(7) 'Gate 1 / 4 / 5'. v1.1 Table 13 has Gates 0-3, alongside Gates A-E and D1-D3.
- **v2.0 §6 IF6 / §9 (6A handoff)** [low] The claim that Delta phi_tot = Delta v_tot = 0 'for any non-orthogonal, rank-deficient or zero basis' is a definitional identity: the persistent state is the fine-level field, so any recomputation of coarse coordinates with phi^(0) = phi_tot - P c preserves it. It should be stated as such, not as a theorem verified to 1e-16. The outline should also say whether v1.1 Thm 4.6's Formulation B, with coarse fields as dynamical variables carrying their own masses, is withdrawn under the 6B 'Schur-complement impossibility'. — Evidence: Sec 6: '…对任意非正交/秩亏乃至零基底恒保 Δφ_tot ≡ 0, Δv_tot ≡ 0…（实时弛豫刷新实测 1.11e-16 / 9.54e-17…）'. The definition '持久物理相空间严格为细层 (φ_tot, v_tot, M_0 ≻ 0)' implies the identity.
- **v2.0 §6 (flat-bundle Fiedler value)** [low] '平坦丛上体积匹配 RG 给出 λ_2 = Θ(1/log² L)' does not name the metric. v1.1 Thm 6.13 / C.11 prove it for lambda_2(M^-1 K), the mass-weighted problem for the flat, pure-gauge operator without the anchor. It is unproven in the unweighted metric (6.2) used for Thm 6.3's beta-window. — Evidence: Verdict G34 (Thm 6.13 / C.11 use the M-weighted metric and are never linked to lambda_min of Thm 6.3). The outline's sentence has no metric qualifier.