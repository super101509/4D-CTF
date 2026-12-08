> 原始英文工作记录，未翻译，仅供追溯。文中路径已改为仓库内的相对路径（相对于本目录）。文中提到的 `out_*.txt`、`ref_out*` 等中间输出文件和初稿未收录；对应脚本的运行日志见 `../scripts/<目录>/<脚本名>.log`。结论以中文文档（`../01-对照审计.md`、`../02-新主张核验.md`、`../04-v2.0修改清单.md`）和章节（`../chapters/`）为准。

# audit-V1-V4

## Summary

Audit of 18 verified v1.1 concerns (V1–V4) against the v2.0 outline, plus 29 additional findings and 10 new issues. Item status: 3 resolved, 8 partially resolved, 3 unresolved, 4 outline silent, none withdrawn.

- Resolved (3): A03 and C12, by the new dimension-free lock bound R≥g(φ) with ε_prov=0.4896; F29, by Ψ_R saturation plus Scheme 5A. I checked the R≥g proof step by step. It is valid for 0≤φ≤π/2 and fails outside that range (φ=3.0, d≥4), where P is no longer the nearest crystal point. Adversarial margins inside the domain are ≥+2.9e-7, with (R−g)/φ⁵≥0.18. The constants ε_prov, s_opt, s_crit and 0.968339 reproduce; φ_crit is 40.0194°, not 40.0192°.
- Partially resolved (8): A01, A02, A06, A08, C13, E22, G33, D15.
- Unresolved (3): A07, B09, D17.
- Outline silent (4): F27, B10, B11, D16.

What v2.0 settles. The lock chain is now provable. The gated T2+NS pipeline with exact Hungarian publish can replace the unproven tan-law and ρ_reg arguments; checked so far: the entry lemma (0 violations in 19,029 samples), the forward and reverse Δ4 bounds, and the continuous contraction (100 runs). Protocol 1B's UNSAT is exact once read as UNSAT_IN_DOMAIN: 0 wrong among 395 in-domain verdicts, and 0 false UNSAT at K_m=2. A pendant s*/t* construction gives unrestricted semantics with 0/300 mismatches.

What remains open.
- Several v1.1 theorems (3.15, 5.2(c), 5.14, 4.3(3), 6.8) still have to be restated against the new mechanisms.
- The discrete step-count 'proof' (309 steps, d≤16) has no stated lemma or method.
- D16 (non-simple witnesses opening frustrated gates) is untouched: 21/38 SAT witnesses on G(10,14) are non-simple.
- D17's self-consistent onset formula and ordering are unaddressed.
- B09's typing gap is worse, because 5A now contradicts K_{z+1}=2K_z for mem.
- Framing still overclaims: '统一场论', '局域' learning while the WRITE track uses a Revolve adjoint, the EBT 100% blur baseline, and the 'NP-难' wording.

Most important new issues:
- The d_m=8 resonance gap is (0.625, 1), not (0.75, 1); in general the maximum is (d−3)/d, so d_m=16 needs τ>0.8125.
- The N-independence of the lock ceiling and the 'linear readout regime' conflict with each other.
- 'min Δ4 = 1.000071' should read 'inf = 1, attained'.
- ΔE_blur=λ_i/4 holds only when A_i=0.

Highest priorities: A02 (state the hybrid architecture explicitly and withdraw Thm 5.18 / Table 8) and B09 (a per-sector, per-layer typing table that includes 5A). Next come the proof write-ups for C12/C13/E22 and the declared-domain restatement for D15.

Underdetermined, because the referenced theory_research/20 and experiment sources were not available: the step counts, Gate-4 results, the 0/210 semantics, and the provenance of 24–61×, 14.83×–29.49× and 0.0125.

Scripts are in ../scripts/audit/: audit_lock.py, audit_gates_resonance.py, audit_entry_lemma.py, audit_contraction_flow.py, audit_saturation.py, audit_protocol_domain.py, audit_protocol_pendant_fix.py, audit_d17_formula.py.

## A01 [partially_resolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** Table 1 (S5 row, column Transf.+CoT) says 'No (TC0)' and Table 8 says 'Fails (TC0)' for Transformer+CoT/RDT. The TC0 bound covers only fixed-depth, log-precision models that emit no CoT. The S5 impossibility follows only if TC0≠NC1. With O(N) CoT, Transformers recognise all regular languages (Merrill & Sabharwal, ICLR 2024), so they can track S5 at a cost of O(N) tokens/KV and O(N²) compute. The CoT-expressivity paper is not cited, and Hahn 2020 is mis-cited for TC0 membership.

**v2.0 evidence.** §5 曲率语义与四象限复杂度：'明确拆分无 CoT Transformer（⊆TC0）与 CoT/RDT（P）'; §1-1 M0 '可无缝嵌入 Transformer / SSM / GNN 的通用符号与状态追踪协处理器'; §10.2-7 '同 FLOPs/挂钟对抗 Transformer+CoT/RDT/TRM/EBT，仍属下一阶段大规模 GPU 实证门控'. The outline contains no TC0≠NC1 conditional and no citation (grep: no Merrill, Hahn or NC1).

**Residual.** The capability split is now correct in spirit, but four gaps remain. (a) The S5 consequence is never stated with its conditional. (b) The cost of CoT tracking (O(N) generated tokens and KV, O(N²) attention) is not stated, so any remaining 'separation' must be presented as a resource separation, not a capability one. (c) 'CoT/RDT（P）' lumps two models together: poly-length CoT gives P, but an RDT with a fixed loop count stays ⊆TC0. (d) The v1.1 Tables 1/8 cells and citations are not yet corrected.

**Fix.** Replace with: 'S5 追踪：无 CoT 的固定深度、对数精度 Transformer ⊆ TC0（无条件；Merrill & Sabharwal 2023），因此在假设 TC0≠NC1 下不能解 NC1-完全的 S5 字问题；带线性长度 CoT 的 Transformer 可识别全部正则语言（Merrill & Sabharwal, ICLR 2024），故能追踪 S5，代价为 O(N) 生成词元与 KV、O(N²) 注意力计算；多项式长度 CoT 对应 P。RDT：循环次数固定时仍 ⊆ TC0；循环次数随 N 增长时须单独分析。' New Table 1 cell: 'Yes with O(N) CoT (O(N) KV, O(N²) compute); No without CoT (TC0, assuming TC0≠NC1)'. Drop the Hahn (2020) citation for TC0 membership.

**Notes.** How: a literature-backed rewording; no new mathematics is needed.

## A02 [partially_resolved] prio high, wording_scope, feasible partial

**v1.1 issue.** §2.7's 'four-way joint separation' by 'a single variational field equation' is never formalised: there is no definition of separation and no resource model. Thm 5.18 (six-way separation) has no proof, and its E5 experiment is never reported. Several components are not the RELAX flow: WRITE latches and Rodrigues updates, READ residual tests, Protocol 1B (a discrete algorithm) and Revolve-adjoint MLP learning. All evidence comes per axis, on separate toy systems.

**v2.0 evidence.** §1 '双轨定位': M0 '即插即用非阿贝尔代数记忆协处理器' plus '中长期统一场论架构（4D-CTF v2.0 分层混合场）'; '拓扑职责硬分离'; §3 is still titled '统一李雅普诺夫泛函'; §5/§9 present a discrete pipeline ('O(d_m³) 匈牙利解码', '版本化边快照与三态证书', 'RevalidateLive', reject codes); §8 '五轨…学习体系' with WRITE '…Revolve O(log T) 伴随'; Thm 5.18 and Table 8 are absent; §10.2-7 defers all baselines.

**Residual.** The hybrid character is now visible (dual track, layered hybrid field, five learning tracks). Still, the outline calls the whole a '统一场论架构' governed by a '统一李雅普诺夫泛函'. It never says which components lie outside the energy L: T2+NS regeneration, the triple gate and reject codes, the Hungarian 3A publish, version tables, Protocol 1B and its certificates, Gate-4 spectral alignment, and the Revolve adjoint. It never withdraws Thm 5.18, Table 8's 'provable structural bottleneck' column, or the four-way joint-separation thesis. No joint-regime theorem or experiment exists: every §10.1 suite tests a single module.

**Fix.** Insert in §1: '4D-CTF v2.0 是混合系统：连续部分是 §3 能量 L 的耗散流（RELAX，dL/dt≤0）；WRITE 门控与 T2+NS 再生、三重门与拒发码、3A 匈牙利发布与版本表、Protocol 1B 及其证书、Gate 4 谱对齐与 Revolve 伴随学习，是在 L 之外运行的离散控制器或训练程序。本文不主张存在同时实现 (i)–(iv) 的单一变分方程；v1.1 定理 5.18 与表 8 的“可证明结构瓶颈”栏撤回，直至给出资源模型、形式化的“分离”定义与证明。' Add a component table with columns: component | variational (yes/no) | proven guarantee (theorem) | empirical evidence (script).

**Notes.** How: the rewording and withdrawal can be done now. A genuine joint-separation theorem would need a resource model and proofs that do not currently exist.

## A06 [partially_resolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** The paper asserts NP-hard nonlinear barriers scaling as ΔF∼L^θ (Thm 4.8(4), §2.4, p45, Table 11, §7.2 'rigorously established'). There is no reduction, no θ and no multi-L data; the support is one 8×8 instance. A.19 proves only Sylvester inertia plus monotone descent, and the 'Anderson localization' claim is unproved.

**v2.0 evidence.** §6 '非线性自旋玻璃硬墙：强粗糙 Haar-SO(4) 希格斯玻璃盆内线性加速保留 24–61×，但不宣称跨越 NP-难非线性势垒'. The outline drops the L^θ law, the Anderson-localization statement and the 'rigorously established' wording.

**Residual.** The claim is now framed as a non-claim, but 'NP-难非线性势垒' still asserts an unproven NP-hardness of this landscape. The new figure '24–61×' has no script in §10.1 (exp_agmg_timing.py covers only the uniform and scrambled π-flux cases). It also lacks an instance count, c² and a stopping rule.

**Fix.** §6: '非线性自旋玻璃墙：在 Haar-SO(4) 希格斯玻璃上，AG-MG 只加速盆内线性化子问题（实测 24–61×；实例数、c²、停止规则与脚本见附表）。任何 SPD 预条件都保持临界点及其 Morse 指数（Sylvester 惯性），且预条件梯度流能量单调不增，因此确定性流不能越过高于初始能级的势垒。我们不对该能景的计算复杂度或势垒随 L 的标度作任何断言。'

**Notes.** How: rewording only. The Sylvester-plus-descent statement is already proven in A.19.

## A07 [unresolved] prio low, wording_scope, feasible yes

**v1.1 issue.** '100% off-manifold EBT/MSE blur' is an analytic baseline: for a symmetric target the MSE optimum, and the minimiser of any symmetric quasi-convex energy, sits at the origin. No EBT is implemented. Anti-blur is generic to any non-convex energy plus Langevin noise, so Table 8 and Gate 2 overstate.

**v2.0 evidence.** §7 '希格斯势垒 ΔE_blur=λ_i/4>0 与保 Gibbs 测度 Langevin 采样确保多模态未来预测落在锐利流形模态上（0.00%–0.07% 模糊 vs 传统均方 EBT 100% 模糊）'.

**Residual.** The outline still contrasts its result with '传统均方 EBT 100% 模糊' without saying that 100% holds by construction. No EBT was trained, and the genericity of anti-blur is not acknowledged. The barrier formula is also silently specialised to A_i=0 (see new issue §7).

**Fix.** §7: '…确保预测落在锐利模态上（实测 0.00%–0.07% 离流形）。对照为解析基线：对称 4 模目标下 MSE 最优预测为原点，任一对称拟凸能量的极小点亦在原点，故其 100% 离流形由构造成立，并非对 EBT 的实测；任何非凸能量配合 Langevin 采样（如高斯混合能）同样可达 0% 模糊，因此防模糊并非希格斯机制独有。势垒为 ΔE_blur=(λ_i−a_min)²/(4λ_i)，a_min=λ_min(A_i)<λ_i（A_i=0 时为 λ_i/4）。'

**Notes.** How: rewording. The review script blur_baseline.py already shows 0.0% blur for a plain mixture energy with Langevin sampling.

## A08 [partially_resolved] prio medium, spec_gap, feasible yes

**v1.1 issue.** The paper gives no code, seeds, raw data or availability statement, and never defines its 'independent cross-audit'. Variant-dependent values are unexplained. The stochastic headline numbers cannot be reproduced; the closed-form ones can.

**v2.0 evidence.** §10.1 lists five suites, e.g. '[exp_write_suite.py](file:///…/experiments/exp_write_suite.py)' (link to a path on the author's machine, elided here), with '全部确定性可复现，Exit Code 0' and '4/4 PASS（87.30 s）'. The header carries a '硬冻结声明' naming a local Windows directory on the author's machine (path elided here). The appendix cites 'experiments/results/*.json'.

**Residual.** Scripts are named, but only through local Windows file:/// paths. There is no public repository, archive DOI, commit hash, environment, seed list or hardware description. Several new v2.0 headline numbers map to no script: §6 '24–61×'; §7 '14.83×–29.49×' and '0.00%–0.07%'; §2.1 D.4 '566.69 → 39.09' and '+40%'; §3.2 '+31.9%–3.54×'; D.3 '0.0125', '0.0088' and '2.2214'; D.1 'cond 14.40'. 'Deterministic' is asserted, not documented.

**Fix.** Add a '代码与数据可用性' section containing: a public repository plus archived DOI and commit hash; Python/NumPy/SciPy/BLAS versions, thread settings and hardware; per-experiment seeds and run times; and a table mapping every number in §§2–10 to (script, test id, seed, results-JSON key). Replace the local paths with repository-relative ones, and remove the '硬冻结声明' from the paper text.

**Notes.** How: packaging and documentation only. One consistency check passes: the D.3 value d_F=0.0088 at ε=0.0125 equals s_−(0.0125)=0.008840 from the §4.1 bound.

## F27 [outline_silent] prio medium, wording_scope, feasible yes

**v1.1 issue.** Table 1 and Table 8 disagree: TRM extrapolation is 'Fixed grid' vs 'Yes'; AKOrN/CTM/EBT S5 is 'Unproven' vs 'Fails', with bottlenecks unrelated to S_k tracking; CTM is 'Limited' vs 'Fails'. ATLAS is dropped and Titans substituted.

**v2.0 evidence.** The v2.0 outline has no competitor table. The only baseline mentions are §5 '无 CoT Transformer（⊆TC0）与 CoT/RDT（P）' and §10.2-7 '同 FLOPs/挂钟对抗 Transformer+CoT/RDT/TRM/EBT'. ATLAS, AKOrN, CTM, DeltaProduct and Titans do not occur (grep).

**Residual.** The comparison tables have not been regenerated from v2.0. The merged rows (CoT/RDT) and the ATLAS omission persist in the only remaining baseline list.

**Fix.** Replace Tables 1 and 8 with one per-architecture table. Give separate rows to Transformer (no CoT), Transformer+CoT, RDT, DeltaProduct, Titans, ATLAS, TRM, AKOrN, CTM, EBT, OIM, 4D-CTF M0 and 4D-CTF v2.0. Tag every cell as {proven + theorem | measured + script | conjectured | unknown}. Use identical cells wherever the table is quoted. Either restore ATLAS or state why it is excluded.

**Notes.** How: an editorial consolidation. Cells must not claim 'provable' without a cited theorem.

## B09 [unresolved] prio high, spec_gap, feasible yes

**v1.1 issue.** Vertical links are not consistently typed. All links lie in one G_z, while head counts and fibre widths depend on the layer. Thm 3.7's two-slot typing assumes uniform heads, but sig cannot double and d_m≠d_h. The superscript (s) means both sector and slot. z_p is undefined for inter-layer plaquettes. E_disc, E_anchor and E_gate are unspecified on two-slot links, and E_s^⊥ is undefined.

**v2.0 evidence.** §2.1 '保持单头纤维维数固定（d_h∈{4,6,8,16}），而令头数随尺度翻倍 K_{z+1}=2K_z'; §2.2 'G_struct=SO(d_sig)×SO(d_m)^{K_m}×SO(d_c)^{K_c}' (no layer index); §3.1-3 'comp / sig 采用未饱和形式', which applies the Slot-0/Slot-1 cell to sig; §3.1-4 'E_YM^comp=Σ_{p∈P}Σ_r β_comp(z_p)(…)'.

**Residual.** There is still no per-sector, per-layer typing. G_struct carries no z. sig, a single head required by D.1 to be pure-gauge flat, is placed in the doubling two-slot cell. One d_h is used against sector widths d_sig∈{4,8}, d_m∈{6,8,16} and d_c∈{4,6,8}. z_p remains undefined for inter-layer plaquettes, and E_disc^mem, E_anchor and E_gate are unspecified on vertical links. New in v2.0: Scheme 5A (mem Slot-1 heads without horizontal or grandparent edges) contradicts K_{z+1}=2K_z for mem (see new issue).

**Fix.** Add a typing table: 'G_z = SO(d_sig) × SO(d_m)^{K_m(z)} × SO(d_c)^{K_c(z)}。sig：每层单头，垂直链路 U^sig_{P,c}∈SO(d_sig)，仅 Slot-0 项（无小波槽）。mem：Slot-0 头经 SO(d_m)^{K_m^act(z)} 连接子节点，Slot-1 头为 5A 从属变量（无水平/垂直连边），并显式写出由此得到的 K_m^act(z)。comp：K_c(z+1)=2K_c(z)，垂直链路对 (U^(0),U^(1))∈SO(d_c)^{K_c(z)}×SO(d_c)^{K_c(z)}。跨层 plaquette 取 z_p:=max_{v∈p} z_v（或从 E_YM^comp 中排除）。E_disc^mem 仅作用于 mem 水平与 Slot-0 垂直链路；E_anchor、E_gate 仅作用于 comp 水平链路。' Restate every theorem that quotes L against this table.

**Notes.** How: a definitional table. The review's sympy width check d_{z+1}−2d_z=−d_sig shows that sig must be excluded from doubling.

## B10 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** Eq. (3.22) has the wrong sign: the printed flow is gradient ascent of E_YM+2E_m, i.e. a backward heat equation. The correct flow is ∂_tA_μ = +ηg⁻²Σ_νD_νF_νμ + (ηκ/2)(φ(D_μφ)ᵀ−(D_μφ)φᵀ); the printed current also carries twice its correct weight.

**v2.0 evidence.** The outline contains no continuum-limit theorem or gauge-flow PDE. §1 mentions only '3+1 维多尺度胞腔复形…上的局域规范–希格斯–陀螺连续动力学'; §3.2 gives only the lattice flow 'U̇_e=−η_U U_e skew(U_eᵀ∇_{U_e}E)', which is correct.

**Residual.** If v1.1 Thm 3.9/(3.22) is carried into the v2.0 paper, the error persists. The v2.0 lattice dynamics are unaffected.

**Fix.** Either delete Thm 3.9, or replace (3.22) by '∂_t A_μ = +η g^{-2} Σ_ν D_ν F_{νμ} + (η κ/2)(φ (D_μφ)ᵀ − (D_μφ) φᵀ)', with κ ∝ c_phys² w0. This is the exact L² gradient of E=(1/4g²)∫Σ‖F‖²+(κ/2)∫Σ‖Dφ‖². Call it a Yang–Mills–Higgs gradient flow only after this correction.

**Notes.** How: the corrected formula is already verified (review script b10_sympy_continuum.py gives an exact Euler–Lagrange match).

## B11 [outline_silent] prio medium, math_error, feasible yes

**v1.1 issue.** Thm 3.9's scalings (β=g⁻²a⁻¹, c_lat²=c_phys²/a², per-site φ) make the Wilson force O(a²) and the matter force O(a⁻¹). The YM-to-current ratio therefore goes as a³→0, and no single η_U can keep both terms. In addition, K contains no uniform 3D cubic sublattice.

**v2.0 evidence.** The outline gives no continuum scalings. §2.1 makes the base space '纯 2D 平移等变灰质复形' with an RG axis whose layers shrink by 4 ('N/4^z').

**Residual.** If the theorem is retained, the scaling error persists. Moreover, the v2.0 base (2D layers plus a quadtree RG axis) has no uniform 3D sublattice, so a 3D continuum statement does not describe the architecture.

**Fix.** Either drop Thm 3.9, or state an explicit consistent scaling and restrict the theorem to uniform horizontal sublattices (2+1D), as Remark 3.10 already concedes. Two consistent choices: β = g^{-2} a^{-4} (keeping c_lat²=c_phys²/a² and per-site φ), or φ_site = a^{3/2} φ_cont with matching V and m. In either case, check both force orders numerically (review script b10_b11_lattice.py).

**Notes.** How: a power-counting correction with existing lattice scripts as checks.

## A03 [resolved] prio medium, proof_gap, feasible yes

**v1.1 issue.** The front matter claims an unconditional ε_mem<1/2 lock ('We prove … exact … unconditional'). The body proves it only on coordinate planes; general directions need (3.27), which the paper declares an open problem.

**v2.0 evidence.** §1 '全维数 SO(d_m) ℓ4 晶体锁定（ε_prov=0.4896）'; §4.1 '对任意维数 d_m≥2 与任意多平面反对称切向…F_rad(U) ≥ √2(cos³φ sinφ − φ sin²φ)'; '全维数解析锁定阈：ε_prov=0.48960496（在 φ_opt=21.6286°, s_opt=0.533852 达到）'; '准入 d_F ≤ s_admit ≤ s_opt 且 ε_mem<ε_prov 时，永久锁定'. No remaining general-direction 1/2 claim (grep).

**Residual.** The headline threshold is lowered to a provable 0.4896, and I checked the supporting proof (main-session sketch §1, column bound plus Cauchy–Schwarz) step by step; it is correct. What remains is write-up. (1) The inequality holds for 0≤φ≤π/2, so '无条件' must go. (2) F_rad must be defined. (3) The hypotheses (admission d_F≤s_opt; ε:=c²w|Ψ_i||Ψ_j|/μ_disc) belong in the abstract-level claim. (4) v1.1's 1/2 survives only as the exact coordinate-plane threshold; the all-direction 1/2 ((3.27)) remains an open conjecture.

**Fix.** Abstract/§1: '我们证明：对任意 d_m≥2 与任意（多平面、斜向）扰动方向，若 mem 链路满足准入 d_F(U,P)≤s_opt=0.53385 且物质力矩参数 ε_mem:=c²w|Ψ(φ_i)||Ψ(φ_j)|/μ_disc<ε_prov=0.489605，则锁定永久保持，且 d_F(U_eq,P)≤s_−(ε_mem)≤1.090373 ε_mem。在坐标平面上精确阈值为 1/2；一般方向下阈值 1/2 仍是开放猜想 (3.27)。' Theorem: 'For 0≤φ≤π/2, R(s):=μ_disc⁻¹ dE_disc/ds along a unit-speed geodesic satisfies R(s) ≥ g(φ)=√2(cos³φ sinφ−φ sin²φ), s=√2φ.'

**Notes.** How: the proof exists and only needs to be written into the paper. Script audit_lock.py: over φ∈[0.05,π/2], d=2..8 (L-BFGS, coordinate-plane and random starts), min (R−g)/φ⁵=+0.18 and min R−g=+2.94e-7 at φ=0.05 on coordinate planes, matching the closed form √2 sin²φ(φ−sinφcosφ). Constants: ε_prov=0.4896049605, φ_opt=21.62859°, s_opt=0.5338516, π/8 bound 0.48853449, φ_crit=40.019425° (the outline prints 40.0192°), s_crit=0.9877868 (matches).

## C12 [resolved] prio medium, proof_gap, feasible yes

**v1.1 issue.** Extending the lock to all rank-1 orientations is valid given (3.27), but (3.27) is unproven and tight: its infimum μ/(2√2) is attained on coordinate planes. FP64 sampling on SO(6) cannot certify that infimum; the reported 'strict margin' 0.4098 vs 0.3536 is a sampling artefact. Only d_m=6 was checked, while Thm 5.2 uses d_m=k+1.

**v2.0 evidence.** §4.1 title '全维数无采样缺口解析锁定定理' and the inequality stated for '任意维数 d_m≥2 与任意多平面反对称切向'; the π/8 closed-form bound '0.48853449'.

**Residual.** Sampling is replaced by an analytic, dimension-free bound, at the price of the threshold dropping from 1/2 to 0.4896. Remaining write-up: (1) include the proof with its domain 0≤φ≤π/2; (2) restate the Gauss-lemma forward-invariance step and the torque bound ‖grad E_s‖_F≤εμ/√2 for saturated fields; (3) stop presenting random sampling as certification.

**Fix.** Insert the sketch-§1 proof. Notation: columns q_b with α_b≤φ. T1 ≥ √2cos³φ sinφ, using q_bb≥cosφ≥0 and sin(φt)≥t sinφ. |T2| ≤ √2φ sin²φ, using Cauchy–Schwarz, Σx⁶≤(Σx²)³, sinα_b≤sinφ and α_b≤sσ_b; all of this is valid for 0≤φ≤π/2. Then add: 'Corollary (lock). If ε<ε_prov, the ball d_F(U,P)≤s_opt is forward invariant, since on its boundary ds/dt ≤ −ημ_disc(g(φ_opt) − ε/√2) < 0.'

**Notes.** How: the proof is complete. Numerical cross-check is in audit_lock.py. Outside the proof domain the bound does fail, e.g. at φ=3.0 rad for d≥4; there P=I is no longer the nearest crystal point, so this does not affect the lock.

## C13 [partially_resolved] prio medium, proof_gap, feasible yes

**v1.1 issue.** Thm 3.15 assumes that oblique directions contract at least at the coordinate-plane tan-law rate, and wrongly cites Thm 3.14(3) as certifying this. Infinite-horizon non-accumulation rests on that assumption. A.8 also ignores the matter torque during regeneration.

**v2.0 evidence.** §4.1 '无载全方向指数收缩域：φ_crit=40.0192°、s_crit=0.987787'; §4.2 gates ('Δ4≤0.960 ⟹ d_F≤0.968339<s_crit'; exit gate 'Δ4≤0.413'; '全 d≤16 证明三壳层最坏步数…309 步'); §5 3A 'O(d_m³) 匈牙利解码'; §9 'S1（单边写，ε_mem=0）' → 'S2（无求逆空载再生）'.

**Residual.** The ingredients now exist: proven all-direction contraction for s<s_crit, entry and exit gates, and an exact Hungarian publish. Five gaps remain. (a) No non-accumulation theorem is stated. (b) Regeneration is the discrete T2+NS map, yet the outline gives no one-step descent lemma; the '308–309 steps' are asserted as proven for d≤16 with no method. (c) It is not stated that each write starts from the exactly published P (re-seeding), which is what removes accumulation. (d) How ε_mem=0 is enforced during S1/S2 is not specified. (e) The oblique tan-law rate stays unproven, though it is no longer needed.

**Fix.** State: '定理（门控再生无累积）。设第 n 次写入从已发布的精确晶点 P_{n−1} 出发，写后状态 X_n 通过三重入口门。则 (i) T2+NS 迭代至多 K(d,δ_inv,h) 步触发退出门 Δ4≤0.413（引理：单步下降界，常数取自引理 B.1）；(ii) 此时最近晶点 P_n 唯一，d_F(X,P_n)<0.4936、θ_max<20°，匈牙利解码精确输出 P_n；(iii) 故对任意 n 发布误差为零，误差不跨写入累积。充分条件：写误差 d_F(R_n,R̂_n) ≤ √((0.960−ε4)/2) ≈ 0.6928。再生期间该链路与 mem 物质场解耦（w^mem_e=0），故 ε_mem=0。'

**Notes.** How: the continuous comparison s'≤−ημ g(s/√2) is verified (audit_contraction_flow.py: 100 DOP853 runs, d=3,4,6,8, oblique multi-plane starts s0∈[0.90,0.985]; s(t) strictly decreasing; max excess over the comparison ODE +1.0e-15). A discrete lemma follows from a Taylor remainder bound plus the Lemma B.1 defect bounds (T2ᵀT2−I=A⁴/4 and the NS identity −¼E²(3I−E), both rechecked analytically). The global entry lemma holds (audit_entry_lemma.py: 0 violations in 19,029 samples).

## E22 [partially_resolved] prio medium, proof_gap, feasible yes

**v1.1 issue.** B.1(c)'s recursion algebra is wrong: the stated condition does not imply the conclusion (counterexample ρ=0.9, δ=0.5). Under the tan law no uniform ρ_reg<1 exists on [0,π/4). The π/4 basin is proven only on coordinate planes. Thm 5.2 lacks a regeneration-time condition.

**v2.0 evidence.** §4.2-3 entry gate 'Δ4(X) ≤ 0.960 − ε4(d,δ_inv)'; §4.2-2 exit gate and 'Δ4≤0.960 ⟹ d_F≤0.968339<s_crit'; §4.2-4 step budget '309 步'; §10.2-4 '零神谕入口门对等角 3-平面最大放行 17.23°（d_m=8 4-平面为 14.66°），较神谕 s_crit 保守'.

**Residual.** A gated pipeline supersedes the ρ_reg recursion, but Thm 5.2(c) is not restated. Three changes are needed. (1) The hypothesis 'δ_write<π/4' must become 'the post-write state passes the triple gate': at most 39.23° in a single plane, 17.225° for equal 3-plane errors, 14.667° for equal 4-plane errors. (2) The regeneration-time condition becomes the step budget. (3) The scope (d_m=k+1, all k) must shrink to what is proven: step counts for d≤16, Gate 4 only for d_m=6,8.

**Fix.** Thm 5.2(c′): '若每次写入的写后状态通过三重入口门，且再生运行至退出门（d≤16、μ_disc=8、h=(0.0025,0.020,0.045) 时至多 309 步），则每个发布指针精确等于目标群元，sup_n 误差=0。' Delete ρ_reg and the B.1(c) recursion. If a recursion is kept, use the correct condition δ + Cε < (1−ρ)θ_basin.

**Notes.** How: same discrete lemma as C13. The admitted angles 17.225° and 14.667° are recomputed in audit_gates_resonance.py.

## G33 [partially_resolved] prio low, math_error, feasible yes

**v1.1 issue.** The Thm 6.8 proof sketch claims strict convexity of E_disc^mem inside the π/4 ball. This is false: V''<0 for θ∈(π/8,π/4), and the smallest Hessian eigenvalue is ≈−0.61μ at Frobenius distance π/4. C.7 Part 2 relies on a basin proven only on coordinate planes and has no regeneration-time condition. The conversion 0.765 should read 0.552.

**v2.0 evidence.** §4.1 '无载全方向指数收缩域：φ_crit=40.0192°、s_crit=0.987787 < π/(2√2)' provides the correct replacement argument. The outline is silent on Thm 6.8's convexity sentence and on the 0.765 conversion. §8's WRITE row ('…μ_disc 同伦 + Revolve O(log T) 伴随') is the successor of the Thm 6.8 curriculum.

**Residual.** The replacement ingredient (an all-direction Lyapunov decrease of d_F) now exists, but nothing removes the false convexity sentence or the 0.765 slip. Thm 6.8 item 3 still needs a regeneration-budget condition, which is now the gate pipeline.

**Fix.** Delete '…follows from strict convexity of E_disc^mem…'. Write instead: 'd_F(U,P) 是无载流在 0<d_F<s_crit=0.98779 上的严格李雅普诺夫函数（ds/dt ≤ −ημ g(s/√2) < 0）；E_disc 的 Hessian 在 s>π/(4√2)=0.555 处不定，因此论证不能使用凸性。' Replace the conversion with '‖R−I‖_F = 2√2 sin(φ/2) = 0.5518 at φ=π/8'. Add the gated-regeneration condition from C13.

**Notes.** How: one-line corrections. 2√2 sin(π/16)=0.55177; the printed 0.765=2 sin(π/8) corresponds to φ=31.4°.

## F29 [resolved] prio low, design_change, feasible yes

**v1.1 issue.** Thm 5.14's maximum-principle bound needs the Slot-1 term to contribute nothing at the maximising vertex. The assumption that delivers this ('λ^(1)=0 and zero external force on Slot-1 parents') is not among the hypotheses. It also fails with α^mem, with coarse Slot-1 links, and below the apex. Toy equilibria exceed r_bound by 0.4–2.7%. F_CH^lock is undefined.

**v2.0 evidence.** §3.1-2 'mem 专属全向标度饱和势 Ψ_{R_z}(φ)=R_zφ/√(R_z²+‖φ‖²)'; §3.1-3 '（w_par^{(1),mem}=λ_1^mem=α_1^mem=J_1^mem=0 且无祖父连边），精确代数跟踪 φ_P^{(1),mem}(t) ≡ ¼Σ_c ε_c U^{(1),mem}_{P,c} Ψ_{R_{z_c}}(φ_c^mem(t))'; D.3-1 'ε_mem^max(z)=…≡c²w0R0²/μ_disc'; §7 '水平与垂直 RG 边面对 100× 浪涌无条件保锁'.

**Residual.** The design change removes all three conflicts: 5A makes the Slot-1 assumption true by construction, and saturation bounds the torque independently of field amplitude, so the max principle is no longer load-bearing for the lock. Still to state: (a) the lock condition must include the vertical weight, c² max(w0,w⊥0) R0² < ε_prov μ_disc; (b) Thm 5.14 must be restated as a saturated-lock theorem; (c) the F_CH^lock clause should be dropped. Tensions introduced by the new design (5A vs head doubling; N-independence vs the linear regime) are listed under new issues.

**Fix.** Thm 5.14′: '在 Ψ_{R_z} 与方案 5A 下，mem 水平链路物质力矩 ‖grad E_s‖_F < c² w0 R0²/√2，垂直 Slot-0 链路 < c² w⊥0 R0²/√2，Slot-1 链路为 0，均与场幅、层数和 N 无关。故若 c² max(w0,w⊥0) R0² < ε_prov μ_disc 且初始 d_F ≤ s_opt，则所有 mem 链路永久锁定，且 d_F ≤ s_−(ε)。ℓ∞ 极大值原理（链路两端使用同一 R 时，范数较大一端所受弹性力的径向分量 ≤0）仅用于读出幅值界。'

**Notes.** How: analytic. ‖grad‖ = c²w|Ψ_i||Ψ_j|sinθ/√2 < c²wR²/√2. Script audit_saturation.py: over 20,000 random cases plus Nelder–Mead, the torque ratio's supremum 1 is approached but not exceeded (1.000000000000 to 12 dp, excess <5e-13 is rounding). The radial force at the larger-norm end is ≤−3.9e-16 (random) and ≤+4.7e-31 (adversarial), i.e. inward. Each edge uses the same R at both ends (horizontal R_z; vertical R_{z_c} for parent and child), so the max principle holds across levels. s_−(0.0125)=0.008840 reproduces the outline's 'd_F=0.0088'.

## D15 [partially_resolved] prio medium, wording_scope, feasible yes

**v1.1 issue.** Algorithm 1 never re-enters s and absorbs t, so its UNSAT certifies only the restricted problem. Thm 4.3(3), Prop 4.4(i), Thm 5.4(ii), Table 6 and B.2 claim exact UNSAT for t-avoiding or unrestricted walks. Two counterexamples exist (re-entering s; passing through t), and 68/266 UNSAT verdicts are wrong on random G(10,14).

**v2.0 evidence.** §5 IF4 '查询绑定单一快照 v_snap 与声明域 D=(v_snap, s, t, g_target, H, absorbed-t, no-s-return, K_m)，返回 8 字段证书（SAT / UNSAT_IN_DOMAIN / OVERFLOW_INCOMPLETE，局部拥堵分支溢出不掩蔽存活 SAT 分支、零伪 UNSAT）'; '在 210 例 ID+OOD 上与符号 (v,g) BFS 0/210 失配'; complexity '定群游走 NL-c、鸽巢界 K_m T_passes=Ω(K_hom)'.

**Residual.** Declaring the first-passage domain makes UNSAT_IN_DOMAIN exactly what Algorithm 1 certifies. In my re-run there are 0 wrong verdicts among 395 in-domain UNSATs (4×4 grids and G(10,14), H=9, K_m=120); with K_m=2, every incomplete run reports OVERFLOW and there are 0 false UNSATs. Still open: (1) Thm 4.3(3), Prop 4.4(i), Thm 5.4(ii), Table 6 and B.2 must be restated for the declared domain. (2) K_hom must be defined on the same restricted covering graph (Ex1: K_hom^D=2). (3) The '0/210' claim must say which BFS semantics it uses: against an unrestricted BFS, 64/212 UNSAT verdicts are wrong on G(10,14) and 0/183 on 4×4 grids. (4) The complexity quadrant must say whether 'NL-c' refers to the declared-domain problem.

**Fix.** Thm 4.3(3′): 'UNSAT_IN_DOMAIN 当且仅当不存在走 s=v_0,…,v_L=t，L≤H，v_i≠s (i≥1)，v_i≠t (i<L)，且 U_{v_L v_{L−1}}⋯U_{v_1 v_0}=g_target；当 K_m ≥ K_hom^D（在同一受限覆叠图上计数）时不发生溢出。' If unrestricted semantics is wanted, run Algorithm 1 from a pendant s* (edge s*–s, U=I) to a pendant t* (edge t–t*, U=I) with horizon H+2. This decides unrestricted walks of length ≤H exactly.

**Notes.** How: restatement; the pendant reduction gives unrestricted semantics with no change to the algorithm. audit_protocol_domain.py gives the in-domain and unrestricted counts. audit_protocol_pendant_fix.py: 0/300 mismatches against an unrestricted BFS (G(10,14), H=7), and both v1.1 counterexamples become SAT ([s*,s,a,b,s,t,t*] and [s*,s,t,c,d,t,t*]).

## D16 [outline_silent] prio medium, design_change, feasible yes

**v1.1 issue.** Phase 2 opens base-edge gates along the traced walk. When the lifted shortest path projects to a non-simple base walk, the opened subgraph contains a strictly shorter walk with the wrong holonomy and is frustrated. 'Zero decoy contamination' is therefore false in general (26/53 SAT witnesses were non-simple).

**v2.0 evidence.** §5 describes Protocol 1B only as 'K_m-头热带覆叠波前 Protocol 1B，无时间戳态内父槽指针' plus the IF4 certificates. Nothing addresses gate opening, simple vs non-simple witnesses, or decoy contamination.

**Residual.** The problem is unchanged. My re-run gives 21/38 non-simple SAT witnesses on G(10,14) (H=9, K_m=120) and 0/67 on 4×4 grids. The declared domain D does not exclude base-vertex repetition, so certificate-driven gate opening can still lock a frustrated subgraph.

**Fix.** Option (a): gate per lifted edge, i.e. per (edge, head-slot) pair, so the opened pattern is the lifted path in V×G, and make the SAT certificate carry the lifted witness ((v_i,g_i))_i. Option (b): restrict the claim: '仅当回溯走为简单路时，开启的门控子图不含错误和乐的更短走；对非简单见证只输出提升见证，不打开基边门控。'

**Notes.** How: (b) is a pure scope restriction; (a) is a local change to Phase 2. Counts come from audit_protocol_domain.py.

## D17 [unresolved] prio medium, math_error, feasible yes

**v1.1 issue.** Thm 4.2(4)'s explicit spinodal constant uses prior gate values. The true onset is self-consistent, μ_c=c²Δw²h(w̃_c)Δ²/L², about 3× larger, and may not exist at all. 'Shorter decoys fracture first' holds only at equal Δ². One-edge collapse is unproved (k-edge metastable states occur). The Regime-1 (K_m=1) guarantee is vacuous.

**v2.0 evidence.** §5 '机制 1A（K_m=1 自发旋节 KL 断裂，先剪短诱饵路径）'. No onset formula and no parameters (c, w_min, w_max, w̃_0) are given.

**Residual.** The ordering gloss and the K_m=1 framing are repeated. The explicit constant, the parameter values and the post-bifurcation behaviour are not addressed.

**Fix.** Thm 4.2(4′): '记 h(w̃)=w̃(1−w̃)/(w_min+Δw w̃)。若 logit w̃ + 1/(2Δw h(w̃)) = logit w̃_0 在 (0,w̃_0) 内有根，取最大根 w̃_c（与走廊无关）；则 Δ²>0 的无效走廊在 μ_w < μ_c = c²Δw² h(w̃_c) Δ²/L² 时失稳；若无根，则任何 μ_w 下都不失稳。退火时按 Δ²/L² 由大到小依次断裂（仅当 Δ² 相同时短者先断）；终态可为 k≥1 边坍缩的亚稳态，但诱饵均被切断。' In §5, replace '先剪短诱饵路径' with '按 Δ²/L² 顺序剪断诱饵'. Present 1A as a heuristic with stated parameters: if t counts as a junction, its K_m=1 regime contains no decoys.

**Notes.** How: the closed form is exact for the uniform self-consistent state. audit_d17_formula.py reproduces the review values: for w̃_0=0.88, w_min=0, w̃_c=0.6434 and μ_c(C)=0.1337 vs explicit 0.0450; μ_c(B)=0.0991; for w̃_0=0.9, 0.1248; L9/Δ²14 gives 0.0616 > L8/Δ²6 at 0.0334. For (w_min,w̃_0)=(0.1,0.1), Δw=0.9 there is no root (min residual +0.948), while Part 4 predicts 0.1439.

## Additional findings

- **V1** [outline_silent] Thm 5.18 (six-way separation) has no proof, and its E5 15→45, N=2048 experiment is unreported. — v2.0 never mentions Thm 5.18 or Table 8. The §10.1 E5 suite (exp_e5_bfs_and_curvature.py) only compares Protocol 1B with a symbolic BFS, and §10.2-7 defers all same-budget baselines ('仍属下一阶段大规模 GPU 实证门控'). The paper must explicitly withdraw Thm 5.18 and the 'provable bottleneck' column (see A02).
- **V1** [new_conflict] Closed-form ledger values are correct: S5↪SO(6) max M=1/2 (3-cycles only), decoy M=0.50, R_curv=6.0, π-flux λ1=4−2√2 with multiplicity 2d_h. — v2.0 §5 keeps the correct d_m=6 gap '(0.50, 1.00)' but adds a wrong d_m=8 gap '(0.75, 1.00)'. Exact enumeration gives 0.625; in general ρ(S_{d−1})⊂B_d^+ has max off-identity M=(d−3)/d, so d_m=16 gives 0.8125 (see new issue §5).
- **V1** [unresolved] Thm 5.15's mathematics is correct (ΔE_blur=(λ−λ_min)²/(4λ), Gibbs invariance), but anti-blur is generic to any non-convex energy with Langevin noise. — v2.0 §7 writes 'ΔE_blur=λ_i/4', which is only the A_i=0 case, and still contrasts with '传统均方 EBT 100% 模糊' as if anti-blur were Higgs-specific. Replacement wording is under A07.
- **V1** [partially_resolved] WRITE-phase learning uses Revolve O(log T) reverse-mode adjoints, which are non-local in time; this conflicts with '(iv) O(1)-memory local learning' as a property of one equation. — v2.0 §8 now lists the WRITE track honestly ('μ_disc 同伦 + Revolve O(log T) 伴随'), but the section still calls the whole a '五轨全尺度无偏局域学习体系' that '彻底闭合 Gate 3'. Fix: '除 WRITE 写入器（反向时间 Revolve 伴随，O(log T) 内存，非局域）外，其余四轨为局域规则；O(1) 内存仅适用于 comp 中心化 R-GEP。'
- **V1** [outline_silent] Haar-glass: the count of distinct minima (10 of 15) depends on an unreported stopping rule, and c² is unstated. — v2.0 §6 drops the 10-minima figure but introduces '盆内线性加速保留 24–61×'. No §10.1 script covers it (exp_agmg_timing.py covers only uniform and scrambled π-flux), and no instance, c² or stopping rule is given.
- **V1** [outline_silent] p4 cites Hahn (2020) for TC0 membership (that result is Merrill & Sabharwal 2023), and p5 states the S5 impossibility without the TC0≠NC1 conditional. — v2.0 §5 says only '无 CoT Transformer（⊆TC0）', which is unconditional and correct, with no citation and no S5 statement. Wherever the paper states S5 impossibility it must add 'assuming TC0≠NC1' and cite Merrill & Sabharwal (2023; ICLR 2024).
- **V1** [outline_silent] A.19 says the flow stays 'inside the attraction basin', which is imprecise because basins depend on the preconditioner. What is invariant: critical points, their Morse indices, and monotone descent. — §6 does not restate A.19. Use the replacement wording under A06 ('能量单调不增，不能越过高于初始能级的势垒').
- **V1** [unresolved] Table 8 merges dissimilar models into single rows: EBT/OIM, Transformer+CoT/RDT, DeltaProduct/Titans. — v2.0 §5 still treats 'CoT/RDT（P）' as one class, and §10.2-7 lists 'Transformer+CoT/RDT/TRM/EBT'. An RDT with a fixed loop count stays ⊆TC0. Use per-architecture rows (see F27).
- **V2** [outline_silent] Thm 3.9 chiral-flux typo: κ̃_μ x/(2a) has a stray x. — Thm 3.9 is absent from the v2.0 outline. If it is retained, correct the term to κ̃_μ/(2a).
- **V2** [still_valid] The matter-sector parts of Thm 3.9 are correct: covariant Laplacian, chiral term, real characteristic roots of (3.23), strict hyperbolicity on uniform grids. — Unaffected by B10/B11. Can be kept as a 2+1D statement on uniform horizontal sublattices.
- **V2** [outline_silent] Thm 3.9/(3.22) has no row in the verification ledger. — None of the five v2.0 suites (§10.1) tests a continuum limit. If the theorem is retained, add the exact sympy Euler–Lagrange check and the lattice a-scaling check (review scripts b10_sympy_continuum.py and b10_b11_lattice.py) to the ledger.
- **V2** [still_valid] Plaquette orientation cannot explain the (3.22) sign error, because E_YM depends only on tr H. — Informational; it supports the B10 fix.
- **V2** [partially_resolved] Superscript (s) means both a sector and a slot, and the E_s^⊥ on p.44 is never defined. — v2.0 §3.1 writes sectors as named superscripts (comp/sig/mem) and slots as (0)/(1), and E_s^⊥ no longer appears (grep: 0 hits; only E_s^∥ and E_RG^⊥). However, '小波槽 λ^(1)=0' (item 1) and 'comp / sig 采用未饱和形式' (item 3) still leave the per-sector slot structure undefined (see B09).
- **V2** [informational] Review scripts: b10_sympy_continuum.py, b10_b11_lattice.py, b10_abelian_symbol.py. — Reusable as ledger tests if Thm 3.9 is kept in any form.
- **V3** [still_valid] The coordinate-plane lock is exact (ε=1/2 at θ=±π/8; ε_⊥=2√6/9), and A.7(3) and the A.8 induction are logically valid given their hypotheses. — v2.0 no longer uses 1/2. Keep the exact coordinate-plane threshold 1/2 as a remark beside the all-direction ε_prov=0.4896 theorem; the gap 0.5−0.4896 is the price of directional generality.
- **V3** [resolved] (3.27) appears true but is tight (equality on coordinate planes), so 'confirms (3.27) with strict margin' is misleading. — §4.1 '全维数无采样缺口解析锁定定理' replaces sampling with an analytic bound. I checked the proof, and audit_lock.py finds no violation for φ∈[0.05,π/2], d=2..8. If (3.27) is mentioned at all, label it an open conjecture with equality on coordinate planes.
- **V3** [partially_resolved] Thm 3.15's oblique-contraction hypothesis holds in every test, so infinite-horizon non-accumulation is plausible but unproven. — v2.0 proves monotone contraction in all directions for s<s_crit=0.98779; it is exponential, but the rate is not uniform. audit_contraction_flow.py: 100 runs, s strictly decreasing and below the comparison ODE to within 1e-15. Non-accumulation now needs the gated-pipeline theorem of C13, not the tan law.
- **V3** [partially_resolved] A.8 ignores the matter torque during regeneration (the fixed point shifts by about ½ε sinψ). — v2.0 makes write and regeneration unloaded ('S1（单边写，ε_mem=0）', 'S2（无求逆空载再生）') and adds the loaded-offset bound 's_−(ε_mem) ≤ 1.090373 ε_mem'. The mechanism that enforces ε_mem=0 on the edge being written or regenerated (e.g. w^mem_e=0) is not specified.
- **V3** [outline_silent] Thm 6.8 item 3: ‖R−I‖_F at π/8 is 2√2 sin(π/16)=0.552, not 0.765. — Not addressed; the fix is under G33.
- **V3** [resolved] The B.5 assumption 'zero external force on Slot-1 parents' holds only at the apex, because Slot-1 heads re-enter the next cell. — Scheme 5A ('w_par^(1),mem=λ1=α1=J1=0 且无祖父连边') makes it true by construction at every level. Side effect: it now conflicts with K_{z+1}=2K_z (see new issue §2.1/§3.1-3).
- **V3** [partially_resolved] Thm 5.2 is stated for d_m=k+1, but (3.27) and Thm 3.15 were checked only on SO(6). — The lock bound is now dimension-free. However, the step counts are claimed only for d≤16 ('全 d≤16 证明三壳层最坏步数'), and Gate 4 only for d_m=6,8. Either restrict Thm 5.2 or make the step lemma dimension-free.
- **V3** [resolved] Thm 3.14 is titled 'Exact Global Nonlinear Basin Contraction', yet contraction is proven only on coordinate planes; rendered item numbers are also offset from the proof labels. — §4.1 now proves contraction in all directions, but only for s<s_crit: it is local, not global, and not a π/4 basin, so title it accordingly. The numbering offset is a typesetting fix for the paper.
- **V3** [informational] Review scripts: check_327*.py, check_315_*.py, check_E22.py, check_G33.py, check_F29_*.py. — check_315_* and check_327* remain useful regression tests. The v2.0 audit scripts are in ../scripts/audit/.
- **V4** [still_valid] The series-resistor Schur complement (4.3) and the second variation (4.4) are correct; valid corridors (Δ²=0) are always stable. — The outline is silent on these formulas; keep them.
- **V4** [unresolved] μ_spin∝Δ²/L² survives exactly in the self-consistent treatment, but Thm 4.2(4)'s explicit constant is wrong, and 'shorter decoys fracture first' holds only at equal Δ². — §5 still says '先剪短诱饵路径'. The closed-form fix is under D17 (audit_d17_formula.py).
- **V4** [unresolved] Mechanism 1A's Regime-1 guarantee (K_m=1, i.e. K_hom≤1) is vacuous or unproved, and its demonstrations lie outside Regime 1. — §5 still labels it '机制 1A（K_m=1 自发旋节 KL 断裂…）'. Present it as a heuristic with stated parameters, or prove a guarantee for instances with K_hom≥2.
- **V4** [partially_resolved] Calling the reflection walk 'spurious' implies first-passage semantics at t, which is inconsistent with the 'unrestricted walks' complexity claims. — v2.0 makes the semantics explicit in the declared domain ('absorbed-t, no-s-return'). But the §5 complexity quadrant ('定群游走 NL-c', 'K_m T_passes=Ω(K_hom)') does not say whether it refers to the declared-domain or the unrestricted problem.
- **V4** [still_valid] Table 3 benchmarks are probably unaffected by D15/D16 (recovered walks are simple; the UNSAT instance rests on a parity obstruction). — Re-run on 4×4 grids with H=9: 0/183 UNSAT verdicts wrong even under unrestricted semantics, and 0/67 non-simple SAT witnesses. The new '210 例 0/210' claim needs its reference semantics and graph families stated.
- **V4** [partially_resolved] Thm 4.3 is internally inconsistent about its covering graph: A.16 deletes every edge into s, the theorem statement does not. — The declared domain D fixes the graph. K_hom and Thm 4.3(3) must be restated on that restricted covering graph (Ex1: K_hom^D=2, and UNSAT_IN_DOMAIN is correct).

## New issues

- **v2.0 §5 双局域路由机制（共振谱隙，d_m=8/16）** [medium] The d_m=8 resonance gap is stated as (0.75, 1.00); the true maximal off-identity resonance is 0.625. For d_m=16, which IF3 allows, the maximum is 0.8125 and no τ is given. — Evidence: Outline: 'd_m=8 谱隙 (0.75, 1.00) 对应 τ_match^(8)=0.875'. Exact enumeration of M=tr(PᵀQ)/d over distinct pointers (audit_gates_resonance.py) gives max 0.625 for ρ(S5)⊂ρ(S7)⊂B8+, for ρ(S7)⊂B8+, and for the Tensor-Core embedding 3·1+⊕1−⊕4+. In general ρ(S_{d−1})⊂B_d^+ has max (d−3)/d from 3-cycles, so d=16 gives 0.8125 (transpositions 0.75). At d=8, 0.75 arises only for a transposition without the parity slot, which has det −1. Correct gap at d_m=8: (0.625, 1.00); τ=0.875 still separates (margins 0.25 below, 0.125 above). At d_m=16, τ must lie in (0.8125, 1).
- **v2.0 §4.1 全维数解析锁定定理（陈述域与归一化）** [low] The inequality is stated as '无条件' for all multi-plane directions, but it is proven, and only true, for 0≤φ≤π/2. F_rad is never defined, and one digit of φ_crit is off. — Evidence: Outline: '晶体势径向回复力无条件满足 F_rad(U) ≥ √2(cos³φ sinφ − φ sin²φ)'. The proof needs cosφ≥0 and sinα_b≤sinφ. audit_lock.py: for φ∈[0.05,π/2], d=2..8, min (R−g)/φ⁵=+0.18 and min R−g=+2.94e-7 (no violation). At φ=3.0 rad, min R−g is −0.11 (d=4), −0.38 (d=6), −0.54 (d=8) and −0.63 (d=12); there P is no longer the nearest crystal point. Define F_rad:=μ_disc⁻¹ dE_disc/ds along a unit-speed geodesic. φ_crit=40.019425° (outline '40.0192°'); s_crit=0.9877868 matches '0.987787'.
- **v2.0 §4.2-2 全局无先验入域** [low] 'min_{φ≥45°}Δ4 = 1.000071 ≥ 1' misstates a sharp lemma: the infimum is exactly 1 and is attained. — Evidence: A single coordinate-plane rotation by exactly 45° has Δ4=1.000000000000, consistent with the outline's own §2.3 '单边 45° 反例…E_disc=μ_disc/4'. The lemma with strict Δ4<1 is true. audit_entry_lemma.py: 19,029 random Q with Δ4<1 (d=2..8) give 0 violations (P0∈B+, argmax rows form a permutation), with max d_F(Q,P0)=1.110456. Adversarially the supremum approaches 1.110721=√2π/4 without exceeding it. Suggested wording: 'inf_{φ≥π/4}Δ4 = 1（单平面 45° 取到），故 Δ4<1 ⟹ P0∈B_d^+ ∧ φ<π/4'.
- **v2.0 §4.2-2 前向/逆向界常数；§10.2-4** [low] Several printed constants are not the derived values, and ε4 hides parameters. — Evidence: Outline: 'Δ4≤0.413 ⟹ d_F<0.493649'. The forward bound actually gives φ≤½asin(√0.413)=19.9949° and d_F≤0.493527; 0.493649 is √2·20°, which is valid but looser (IF1+IF2 prints 0.4936). 's_exit,conv=√((0.413−ε4)/2)≈0.454379' implies ε4=7.9e-5, yet ε4(d,δ) depends on d and δ, so state the (d, δ_inv) used. The reverse bound holds (adversarial max Δ4/(2d_F²)=0.999406). §10.2-4: the equal 4-plane admitted angle is 14.667° (outline '14.66°'); the 3-plane value 17.225° is correct.
- **v2.0 §4.2-4 三壳层最坏步数；§9 IF1+IF2** [medium] The 'proof' of worst-case step counts for all d≤16 has no stated discrete lemma or method. — Evidence: Outline: '全 d≤16 证明三壳层最坏步数…309 步（241+58+10, h=(0.0025,0.020,0.045)）'. §4.1 covers only the continuous flow. Its comparison ODE s'=−μ g(s/√2) needs μT=2.76 to go from d_F=0.968339 to 0.454379 (≈138 steps at hμ=0.02), whereas the claimed shells amount to μT≈17.7. That is plausible as a conservative discrete bound, but cannot be checked without a one-step descent lemma for X↦R_NS(X·T2(A)) (Taylor remainder plus Lemma B.1 constants) or a description of the computer-assisted method. The guaranteed exponential rate is also non-uniform: ημ·g(φ0)/(√2φ0) is 0.0293ημ at the gate radius vs 0.6485ημ at s_opt.
- **v2.0 §3.1 D.3 vs §7 架构双护盾；§9 IF5** [medium] With fixed (w0, R0), an N-independent lock ceiling and a 'linear readout working regime' cannot both hold at all levels. — Evidence: D.3-1 'ε_mem^max(z)=c²(4^z w0)(2^{-z}R0)²/μ_disc ≡ c²w0R0²/μ_disc' is exact and z-free (sympy). D.3-2 'k_ang(z) → w0R0²/r²' describes the saturated regime r≫R_z. Yet §7 claims '使 mem 物质场维持在线性读出工作区（‖φ‖≲R_z）'. With an O(1) mem vacuum norm (E_pot '(λ_i/4)(‖φ_i‖²−1)²', no z-scaling stated), ‖φ‖≲R_Z at the top level needs R0≳2^Z. Then c²w0R0²/μ grows ∝4^Z∝N (×1.05e6 at Z=10) unless w0∝4^{−Z}. The paper should state which levels are linear and which saturated, and give the (c, w0, w⊥0, R0, μ_disc, Z, λ^mem(z)) behind '0.0125' and '14.83×–29.49×'.
- **v2.0 §2.1 MH-FatRG vs §3.1-3 方案 5A** [medium] Scheme 5A contradicts head doubling K_{z+1}=2K_z for mem, and sig cannot be two-slotted. — Evidence: Outline: '令头数随尺度翻倍 K_{z+1}=2K_z' vs 'w_par^{(1),mem}=λ_1^mem=α_1^mem=J_1^mem=0 且无祖父连边'. Mem Slot-1 heads never enter the next-level cell, so the parent at z+2 receives only Slot-0 heads and the number of active mem heads stays constant for z≥1. The §2.1 counts ('总跨层二分带宽 Θ(L d0 log2 L)', '总联络存储 O(N d0 d_h)') must be recomputed per sector. Separately, 'comp / sig 采用未饱和形式' applies the two-slot cell to sig, although G_struct has a single SO(d_sig) and D.1 requires pure-gauge-flat sig (review sympy: d_{z+1}−2d_z=−d_sig).
- **v2.0 §7 防均值模糊世界模型** [low] The barrier formula is specialised to A_i=0 without saying so. — Evidence: Outline: '希格斯势垒 ΔE_blur=λ_i/4>0'. For E=(λ/4)(r²−1)²+(a/2)r², with a the smallest eigenvalue of A_i and a<λ, sympy gives ΔE_blur=(λ−a)²/(4λ), which equals λ/4 only when a=0. Mem has A_i^mem=α^mem I (§3.1-1). v1.1 B.5 had the correct (λ−λ_min)²/(4λ). The blur range also changed from v1.1's '0.00–0.08%' to '0.00%–0.07%' without explanation.
- **v2.0 §4.1 有载稳态偏移线性紧界** [low] The 1.090373 ε_mem bound is a valid linear envelope, but it is tight only at ε=ε_prov. — Evidence: G(s)/s is decreasing on (0,s_opt] (checked), so s_−(ε)≤(s_opt/ε_prov)ε=1.090372ε holds. But the g-bound itself gives s_−(ε)≈ε/√2 for small ε. At ε=0.0125 it gives 0.008840, equal to the coordinate-plane worst offset and to the outline's measured 'd_F=0.0088'; the linear envelope gives 0.013630, 54% loose. Present s_−(ε) as the root of √2 g(s/√2)=ε, with 1.090373ε as an envelope only.
- **v2.0 §9 IF5 / §3.1 D.3-1** [low] The lock condition omits the vertical weight w⊥0. — Evidence: The mem vertical Slot-0 term is (c²/2)(w⊥(z_P)/4)Σ_c‖Ψ(φ_P^(0))−U^(0)Ψ(φ_c)‖², with w⊥(z_P)=4^{z_P}w⊥0 and R_{z_c}=2^{1−z_P}R0. This gives a per-link ceiling c²w⊥0R0²/√2, so the N-free lock needs c²max(w0,w⊥0)R0² < ε_prov μ_disc; the outline states only w0. The torque bound itself is verified: in audit_saturation.py the supremum ratio 1 is approached but not exceeded, and analytically ‖grad‖=c²w|Ψ_i||Ψ_j|sinθ/√2.