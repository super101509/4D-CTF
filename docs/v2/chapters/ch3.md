## 第 3 章 全向标度饱和 $\Psi_R$ 与方案 5A：与规模无关的力矩上限

本章处理评审意见 F29（v1.1 Thm 5.14(iv) 的"无条件 `mem` 锁定"及附录 B.5(iii) 的极大值原理步骤），以及 v2.0 §3.1 第 2–3 条、架构铁律 D.3、§7"架构双护盾"与 §9 IF5 行；所用标度律取自 v2.0 §2.2，$\mu_{\rm disc}=8.0$ 取自 v2.0 §4.2。第 1 章（定理 1.8、推论 1.12、推论 1.13、命题 1.14）已把锁定化归为力矩预算 $\|\tau\|_F\le\varepsilon\mu/\sqrt2$。本章新增以下内容。(i) 水平项、垂直 Slot-0 项、Slot-1 项（有无 5A、两种读法）、多头与多项情形下的精确力矩上限。这些上限都是严格不等式，上确界可以逼近。(ii) 一条不经过极大值原理的锁定定理，列出全部剩余假设，并给出离散测地 Euler 的步长条件。(iii) 把方案 5A 形式化为状态约化，说明它保留什么、破坏什么（包括与 MH-FatRG 头数翻倍的关系，以及它对 Gibbs 可归一性的作用），以及"残差恒零"的确切含义。(iv) 5A + 每项共用半径下的离散极大值原理（饱和与未饱和均适用）：静态平衡点、过阻尼流的前向不变性、浪涌后从球外的回落，以及它与"线性工作区"、与规模无关性之间的张力。(v) $k_{\rm ang}$、$k_{\rm rad}$ 的精确含义，以及按 v2.0 §2.2 标度律算出的副作用。(vi) 平坦模零挫败当且仅当每项两端共用半径。(vii) "$\Psi$ 只用于 `mem`"的三个定量命题。离散再生 $T_2+\mathrm{NS}$ 见第 2 章，锁定阈值本身见第 1 章。全部脚本位于 `scripts/T3/`，下文引用的数字均为脚本原样输出。

### 3.1 记号、饱和映射与力矩上限

沿用第 1 章记号。$\mu:=\mu_{\rm disc}$（v2.0 §4.2 的步数证书取 $8.0$，本章数值例也取 $\mu=8$），$d_F(U,P)=\|\log(P^TU)\|_F$。$T_U\mathrm{SO}(d)$ 上取 Frobenius 内积，$\operatorname{grad}$ 为相应的黎曼梯度。若 $\|\tau\|_F\le\varepsilon\mu/\sqrt2$，称力矩 $\tau$ 为 $\varepsilon$-容许（定义 1.3）。常数 $\varepsilon_{\rm prov}=0.48960496$，$s_{\rm opt}=0.53385164$，$s_-(\varepsilon)$ 见推论 1.7，$s_-(0.0125)=0.0088397557$。下标 $t$ 标记能量项（$E_t,\kappa_t,R_t,c_t$），与时间 $t$ 由上下文区分。

**定义 3.1（饱和映射与 `mem` 饱和耦合项）**【需作者补充定义】 对 $R>0$，令 $\Psi_R(x):=Rx/\sqrt{R^2+|x|^2}$，$\psi_R(t):=Rt/\sqrt{R^2+t^2}$（$t\ge0$），于是 $|\Psi_R(x)|=\psi_R(|x|)$。称
$$E_t=\tfrac{\kappa_t}{2}\big|\Psi_{R_t}(x_i)-U\,\Psi_{R_t}(x_j)\big|^2,\qquad U\in O(d),\tag{3.1}$$
为**规范饱和对项**，其两端共用同一半径 $R_t$。v2.0 中的实例如下。
(a) 水平项（§3.1 第 2 条）：$\kappa_t=c^2w^{\rm mem}_{ij}(z)$，$R_t=R_z=2^{-z}R_0$，每条无序边 $e=\{i,j\}$ 只计一次。
(b) 垂直 Slot-0 项。v2.0 §3.1 第 3 条只写出 `comp`/`sig` 的未饱和式，并用文字说明 `mem` 对父子节点同施 $\Psi_{R_{z_c}}$。本章据此补写
$$E^{\perp,(0),\rm mem}_{\rm RG}(P)=\tfrac{c^2}{2}\tfrac{w_\perp(z_P)}{4}\textstyle\sum_{c\in{\rm ch}(P)}\big|\Psi_{R_{z_c}}(\phi^{(0)}_P)-U^{(0)}_{P,c}\Psi_{R_{z_c}}(\phi_c)\big|^2,\qquad w_\perp(z)=4^zw_{\perp,0},\tag{3.2}$$
即 $\kappa_t=c^2w_\perp(z_P)/4$，$R_t=R_{z_c}$。标度 $w_\perp(z)\propto4^z$ 由 v2.0 §2.2 的体积匹配标度律给出；v2.0 没有给出的是 (3.2) 的饱和形式本身，以及 $w_{\perp,0}$ 与 $w_0$ 的关系。
(c) Slot-1（小波）项为 $\tfrac{\kappa_1}{2}|Y_P-m_P|^2$，其中 $m_P:=\tfrac14\sum_c\epsilon_cU^{(1)}_{P,c}\Psi_{R_{z_c}}(\phi_c)$，$\kappa_1=c^2w_\perp(z_P)$。**读法 U**：$Y_P=\phi^{(1)}_P$，这是 v2.0 的原式，父值不饱和。**读法 S**：$Y_P=\Psi_{R_{z_c}}(\phi^{(1)}_P)$。
(d) 多头。若节点向量分成头块 $\phi=(\phi^{[1]},\dots,\phi^{[K]})$，每个头有独立链接 $U^{(k)}$，则"整体饱和"指先对整个向量施 $\Psi$ 再取头块，"逐头饱和"指对每个头块分别施 $\Psi$。v2.0 没有说明采用哪一种，也没有说明父节点的 Slot-0 与 Slot-1 是否分开饱和。本章对两种情形都给出结论；头的记账另见定义 3.7(iv)。
(e) 门控权重。v2.0 §2.2 给出 $w_\parallel(z)\propto4^z$，§3.1 第 2 条给出门控形式 $w_{\min}+\Delta w\,\sigma(q_{ij})$。本章把两者合并为 $w^{\rm mem}_{ij}(z)=4^z\big(w_{\min}+\Delta w\,\sigma(q_{ij})\big)\le4^zw_0$，$w_0:=w_{\min}+\Delta w$（$w_{\min},\Delta w\ge0$）。这是对 D.3(1) 中"$4^zw_0$"的解读。

**引理 3.2（$\Psi_R$ 的基本性质）**【已证明】 记 $s:=\sqrt{R^2+|x|^2}$，$\hat x:=x/|x|$。
(a)（等变）对一切 $Q\in O(d)$，$\Psi_R(Qx)=Q\Psi_R(x)$。
(b)（双射与单调）$\Psi_R$ 是 $\mathbb R^d$ 到开球 $B(0,R)$ 的光滑双射，逆为 $\Psi_R^{-1}(y)=Ry/\sqrt{R^2-|y|^2}$。当 $t>0$ 时，$\psi_R(t)$ 对 $t$ 与对 $R$ 都严格递增，且 $\partial_t\psi_R=R^3/s^3$，$\partial_R\psi_R=t^3/s^3$。
(c)（导数）$D\Psi_R(x)=\tfrac{R}{s}(I-\hat x\hat x^T)+\tfrac{R^3}{s^3}\hat x\hat x^T$。它对称正定，特征值为 $R/s$（切向，$d-1$ 重）与 $R^3/s^3$（径向），都不超过 $1$，所以 $\Psi_R$ 是 1-Lipschitz 的。$\Psi_R=\nabla\big(R\sqrt{R^2+|x|^2}\big)$ 是严格凸函数的梯度。
(d)（展开与线性区）$\Psi_R(x)=x-\frac{|x|^2}{2R^2}x+O(|x|^5/R^4)$，且对一切 $x$ 有 $|x-\Psi_R(x)|\le\frac{|x|^3}{2R^2}$。在 $|x|\le\rho R$ 上，$\psi_R(|x|)/|x|\ge(1+\rho^2)^{-1/2}$；$\rho=1$ 时为 $0.7071$，$\rho=\tfrac12$ 时为 $0.8944$。
(e)（零集不变）对 $U\in O(d)$，$\Psi_R(a)=U\Psi_R(b)\iff a=Ub$。

**证明.** (a) $|Qx|=|x|$。(b) $\Psi_R$ 保持方向，且 $|\Psi_R(x)|=\psi_R(|x|)<R$。解 $\psi_R(t)=\tau$ 得 $t=R\tau/\sqrt{R^2-\tau^2}$。导数由直接计算得到。(c) 径向特征值是 $\psi_R'(|x|)$，切向特征值是 $\psi_R(|x|)/|x|$。$\nabla^2(Rs)=D\Psi_R\succ0$。(d) 用 $1-(1+u)^{-1/2}\le u/2$（$u\ge0$）。(e) 由 (a)，$U\Psi_R(b)=\Psi_R(Ub)$，再用 (b) 的单射性。∎

**数值核验.** `scripts/T3/T3_flatmode.py` Part A 做了 20000 次随机抽样：$Q$ 取自 Haar $O(d)$（含 $\det=-1$），$d\le16$，$|x|$ 跨 7 个数量级。输出 `max |Psi(Qx) - Q Psi(x)| / R over 20000 draws: 7.10e-16`。逆映射输出 `max relative |Psi^-1(Psi(a)) - a| = 4.1e-10`，这是 $|y|\to R$ 时的抵消误差。

**对 v2.0 的修改建议.** §3.1 第 2 条在定义 $\Psi_{R_z}$ 之后补一句："$\Psi_R$ 是 $O(d)$ 等变的光滑双射 $\mathbb R^d\to B(0,R)$，1-Lipschitz，$\|\Psi_R(\phi)\|<R$；每项零能集 $\{\phi_i=U_{ij}\phi_j\}$ 与未饱和形式相同（引理 3.2）。"

**定理 3.3（饱和耦合的精确力矩上限）**【已证明】 设 $U$ 只通过一项 (3.1) 出现，$a:=\Psi_{R_t}(x_i)$，$b:=\Psi_{R_t}(x_j)$。则
$$\operatorname{grad}_UE_t=-\kappa_tU\operatorname{skew}(U^Tab^T),\qquad\|\operatorname{grad}_UE_t\|_F=\tfrac{\kappa_t}{\sqrt2}\sqrt{|a|^2|b|^2-(a\cdot Ub)^2}<\tfrac{\kappa_tR_t^2}{\sqrt2}.\tag{3.3}$$
上确界 $\kappa_tR_t^2/\sqrt2$ 不可达。沿 $x_i=te_1$、$x_j=te_2$、$U=I$，力矩与上确界之比为 $t^2/(R_t^2+t^2)\to1$。进一步有以下结论。
(a)（垂直 Slot-0）在 (3.2) 下，$\|\operatorname{grad}_{U^{(0)}_{P,c}}E\|_F<c^2w_\perp(z_P)R_{z_c}^2/(4\sqrt2)$。
(b)（Slot-1，无 5A）读法 S 下，$\|\operatorname{grad}_{U^{(1)}_{P,c}}E\|_F<\tfrac74\cdot\tfrac{\kappa_1}{4}\cdot\tfrac{R_{z_c}^2}{\sqrt2}$，即 Slot-0 上限的 $\tfrac74$ 倍，且 $\tfrac74$ 是上确界。读法 U 下，最坏情形的力矩随 $|\phi^{(1)}_P|$ 线性增长，没有上界。在 5A 下（定义 3.7）该项恒为零，力矩为 $0$。
(c)（多头）整体饱和时，$\sum_k\|\operatorname{grad}_{U^{(k)}}E_t\|_F<\kappa_tR_t^2/\sqrt2$，即所有头共享一份预算。逐头饱和时，每个头各自满足 $<\kappa_tR_t^2/\sqrt2$。
(d)（多项）若 $U$ 出现在项集 $\mathcal T(U)$ 的多个项中，各项上限相加。若一条无序边按两个有向边各计一次，上限加倍。

**证明.** 欧氏梯度为 $\nabla_UE_t=-\kappa_t(a-Ub)b^T$。投影到 $T_U\mathrm{SO}(d)$ 得 $-\kappa_tU\operatorname{skew}(U^Tab^T)+\kappa_tU\operatorname{skew}(bb^T)$，后一项为零。由 $\|\operatorname{skew}(uv^T)\|_F^2=\frac12(|u|^2|v|^2-(u\cdot v)^2)$（引理 1.4）与 $|a|,|b|<R_t$（引理 3.2(b)）得 (3.3)。等号族满足 $a\perp b$ 且 $|a|=|b|=\psi_R(t)$。
(a) 取 $\kappa_t=c^2w_\perp(z_P)/4$，$R_t=R_{z_c}$。
(b) 记 $U_c:=U^{(1)}_{P,c}$，$b_c:=\Psi_{R_{z_c}}(\phi_c)$，$r:=Y_P-m_P$。则 $\nabla_{U_c}=-\frac{\kappa_1}{4}\epsilon_c\,r\,b_c^T$，黎曼梯度的范数为 $\frac{\kappa_1}{4}\|\operatorname{skew}(U_c^Tr\,b_c^T)\|_F$。$r$ 中的分量 $-\frac14\epsilon_cU_cb_c$ 平行于 $U_cb_c$，对 skew 没有贡献。去掉它后只剩 $r'=Y_P-\frac14\sum_{c'\ne c}\epsilon_{c'}U_{c'}b_{c'}$。读法 S 下 $|r'|<R+\frac34R$，得到常数 $\tfrac74$。令 $Y_P$ 与 $-\frac14\sum_{c'\ne c}\epsilon_{c'}U_{c'}b_{c'}$ 同向、两者都与 $U_cb_c$ 正交，且各幅值趋于无穷，即可逼近上确界。读法 U 下取 $\phi^{(1)}_P\perp U_cb_c$，则 $r'$ 垂直于 $U_cb_c$ 的分量不小于 $|\phi^{(1)}_P|-\frac34R$，力矩不小于 $\frac{\kappa_1}{4}(|\phi^{(1)}_P|-\frac34R)|b_c|/\sqrt2$，没有上界。
(c) 由 Cauchy–Schwarz，$\sum_k|a^{[k]}||b^{[k]}|\le|a||b|<R^2$。
(d) 梯度对项线性相加；有向双计时，同一项出现两次。∎

**推论 3.4（与层级、规模无关的预算；v2.0 常数核对）**【已证明】 在定义 3.1(e) 下，水平 `mem` 链接的预算为
$$\varepsilon^{\max}_{\rm mem}(z)=\frac{c^2(4^zw_0)(2^{-z}R_0)^2}{\mu}=\frac{c^2w_0R_0^2}{\mu}.\tag{3.4}$$
它与 v2.0 D.3(1) 完全一致，没有常数差异。它是严格上确界，不可达。在 (3.2) 下，垂直 Slot-0 链接的预算为 $c^2w_{\perp,0}R_0^2/\mu$，同样与 $z$ 无关；它等于 (3.4) 当且仅当 $w_{\perp,0}=w_0$。若改用权重 $w_\perp(z_c)/4$，或父子两端都用 $R_{z_P}$，常数变为原来的 $\tfrac14$，但仍与 $z$ 无关。无 5A、读法 S 的 Slot-1 链接预算为 $\tfrac74c^2w_{\perp,0}R_0^2/\mu$。以上预算都不含 $N$、$\phi$、$v$、$q$ 与外驱 $J$。v2.0 §4.2 在离散再生的步数证书中取 $\mu_{\rm disc}=8.0$，但 D.3(1) 没有写明标定值 $0.0125$ 所用的 $\mu_{\rm disc}$。若两处是同一个值，则标定值 $0.0125$ 等价于 $c^2w_0R_0^2=0.1$；$c^2$、$w_0$、$R_0$ 的各自取值 v2.0 没有给出。

**证明.** 代入定理 3.3。水平：$4^z\cdot4^{-z}=1$。垂直：$\tfrac14\cdot4^{z_c+1}\cdot4^{-z_c}=1$。∎

**数值核验.** `scripts/T3/T3_torque_bound.py` 的输出如下。
- Part A：恒等式 $\|\operatorname{skew}(ab^T)\|_F^2=\frac12(|a|^2|b|^2-(a\cdot b)^2)$ 的最大相对误差为 `4.30e-16`；黎曼梯度的有限差分相对误差为 `1.00e-10`。
- Part B：100000 次随机抽样（$d=2..16$，$|\phi|$ 至 $10^6R$），输出 `max torque/ceiling = 0.999999999715, 1 - max = 2.851e-10`。
- Part C：L-BFGS 对抗最大化，$d=2,3,4,8$ 的最优比值为 `0.999999957`、`0.999996882`、`0.999997466`、`0.999996763`，均 $<1$。显式族 $t=10^4$ 时比值为 `0.9999999900`，等于 $t^2/(1+t^2)$。
- Part D：$z=0..6$ 每层水平 `eps_max=0.012500`；垂直 Slot-0（权重 $w_\perp(z_P)/4$，半径 $R_{z_c}$）为 `0.012500`；改用 $w_\perp(z_c)/4$，或父子都用 $R_{z_P}$，为 `0.003125`。
- Part E：读法 S 下 Slot-1 力矩与 Slot-0 上限之比为 `1.749999`（$d=2$）、`1.749975`（$d=3$）、`1.749967`（$d=4$），理论上确界 $7/4$。读法 U 在 $|y_P|=1,10,100,1000$ 时为 `0.2500`、`9.2500`、`99.2500`、`999.2500`。
- Part F：整体饱和下，各头力矩之和与单份上限之比最大为 `0.999873`；逐头饱和下，单头最大为 `0.999999695321`。
- Part G：同一无序边按两个方向计入时，力矩之比为 `2.00000000`。

**对 v2.0 的修改建议.** D.3(1) 的公式保留，另加一句：「$\varepsilon^{\max}_{\rm mem}$ 是严格上确界（不可达），成立条件为：每个 `mem` 头链接只出现在 $E^{\rm mem}_{\rm disc}$ 与一个规范饱和对项中；无序边只计一次；$w^{\rm mem}_{ij}(z)\le4^zw_0$。」§3.1 第 3 条补写 `mem` 垂直项 (3.2)（其中 $w_\perp(z)=4^zw_{\perp,0}$ 与 §2.2 一致），写明 $w_{\perp,0}$ 与 $w_0$ 的关系，并说明多头时 $\Psi$ 是整体施加还是逐头施加。

### 3.2 不经过极大值原理的锁定

**定理 3.5（饱和 `mem` 链接与物质轨道无关的锁定；更正 v1.1 Thm 5.14(iv)）**【已证明】 考虑 v2.0 的整机耦合系统，对物质与外部输入只要求它们是 $t$ 的可测函数（例如分段连续）。$(\phi,v,q)$、`comp`、海马体端口与外驱 $J(t)$ 可以任意演化，也可以间断：浪涌即 $\phi,v$ 在任意时刻的任意跳变。初速度与系统规模 $N$ 也任意。固定一条 `mem` 头链接 $U_e$（水平、垂直 Slot-0 或 Slot-1），以及它的初始晶体点 $P_e\in B_d^+$。假设：
- (L1) 依赖 $U_e$ 的能量项只有 $E^{\rm mem}_{\rm disc}$ 与集合 $\mathcal T(e)$ 中的项。$\mathcal T(e)$ 中每一项是以下三者之一：规范饱和对项 (3.1)；读法 S 的 Slot-1 项；5A 下恒为零的 Slot-1 项。特别地要求 $\beta^{\rm mem}=\mu^{\rm mem}_U=0$（v2.0 §3.1 第 4、6 条已规定 YM 与谱锚定只用于 `comp`），且 $E_{\rm mc}$ 不含 $U^{\rm mem}$（v1.1 (5.7) 满足）。v2.0 §3.2 的非互易项 $G(U)v$ 只作用于 $\phi$，不进入 $U$ 的梯度流，因此不计入。学习阶段若对 $U_e$ 施加 nudge 力矩，也须计入 $\mathcal T(e)$。
- (L2) 权重有界：对一切时刻，每项 $\kappa_t(\cdot)\le\bar\kappa_t$。
- (L3) 预算：$\varepsilon_e:=\mu^{-1}\sum_{t\in\mathcal T(e)}c_t\bar\kappa_tR_t^2<\varepsilon_{\rm prov}$。其中对项取 $c_t=1$；读法 S 的 Slot-1 项取 $c_t=\tfrac7{16}$（$\bar\kappa_t=\bar\kappa_1$）；5A 下取 $c_t=0$。
- (L4) $U_e$ 满足第 1 章假设 (H)：$\dot U_e=-\eta(\operatorname{grad}E_{\rm disc}+\tau)$，$\tau$ 为 $\mathcal T(e)$ 各项梯度之和，$U$ 上没有噪声，也没有对 $U_e$ 的离散写入跳变。写入–再生由推论 1.12 处理，其中预算取 $\varepsilon_e$。离散实现见命题 3.6。
- (L5) $d_F(U_e(0),P_e)\le s_{\rm opt}$。

则对一切 $t\ge0$：
- $d_F(U_e(t),P_e)\le s_{\rm opt}$；
- $P_e$ 是 $U_e(t)$ 唯一的最近晶体点，列最大元解码与匈牙利解码都输出 $P_e$；
- $\limsup_{t\to\infty}d_F(U_e(t),P_e)\le s_-(\varepsilon_e)$；
- 若 $d_F(U_e(0),P_e)\le s_-(\varepsilon_e)$（例如 $U_e(0)=P_e$），则对一切 $t\ge0$ 有 $d_F(U_e(t),P_e)\le s_-(\varepsilon_e)$。

对水平链接，若 $\mathcal T(e)$ 只含本边一项，则 $\varepsilon_e=c^2w_0R_0^2/\mu$。标定值 $0.0125$ 下，$s_-(0.0125)=0.0088397557$。

该界几乎是尖锐的。在坐标平面上存在容许的物质场轨道，使 $\sup_td_F$ 任意接近 $s_{\rm cp}(\varepsilon_e):=\sqrt2\arcsin(2\varepsilon_e)/4$，而 $s_-(\varepsilon_e)-s_{\rm cp}(\varepsilon_e)=O(\varepsilon_e^5)$。

该结论不需要以下任何一项：v1.1 B.5(iii) 的离散极大值原理；$F_{\max}$；$r_{\rm bound}$；v1.1 条件"$c^2w_{\max}r_{\rm bound}^2/\mu<\frac12$"；海马体库 $\mathcal M_{\rm hipp}$ 的任何性质。在 v2.0 §2.3 的 Option B 下，$E_{\rm disc}$ 以 $\widetilde U_{ij}=F_i^TU_{ij}F_j$（$F_i$ 冻结）为自变量，晶体点集合变为 $F_iB_d^+F_j^T$；上述结论在把 $P_e$ 换成 $F_iP_eF_j^T$ 后逐字成立，解码须作用于 $\widetilde U_e$。

**证明.** 由 (L1)、(L2) 与定理 3.3，在每一时刻，$\mathcal T(e)$ 中各项力矩之和的范数严格小于 $\sum_tc_t\bar\kappa_tR_t^2/\sqrt2=\varepsilon_e\mu/\sqrt2$。读法 S 的系数来自 $\tfrac74\cdot\tfrac14=\tfrac7{16}$。这个界逐点成立，不用到 $\phi,v,q$ 的任何信息。$\phi$ 对 $t$ 可测，力矩对 $U$ 光滑、有界且一致 Lipschitz（因 $|a|,|b|<R_t$），所以 (H) 满足 Carathéodory 条件，有唯一的绝对连续解；即使 $\phi$ 间断，$U_e(t)$ 仍然绝对连续。于是 $\tau$ 是 $\varepsilon_e$-容许的，由 (L3)、(L5) 与定理 1.8(a)–(c) 得到前三条结论；第四条是定理 1.8(a) 中 $\bar B(P,s_-(\varepsilon))$ 的前向不变性。Option B：$U\mapsto F_i^TUF_j$ 是 $\mathrm{SO}(d)$ 的等距，$\widetilde U_e$ 满足同一形式的 (H)，力矩换成 $F_i^T\tau F_j$，范数不变。

尖锐性。在坐标平面上 $E_{\rm disc}=\frac{\mu}{4}\sin^2(2\theta)$，径向力为 $\mu\sin(2\sqrt2s)/(2\sqrt2)$。对任意 $\varepsilon'<\varepsilon_e$，取 $\phi_i,\phi_j$ 位于该平面、幅值足够大，使 $U^Ta\perp b$ 且力矩恰为径向向外、范数为 $\varepsilon'\mu/\sqrt2$。这样轨道留在平面内，并收敛到 $\sin(2\sqrt2s)=2\varepsilon'$ 的解 $s_{\rm cp}(\varepsilon')$。最后比较级数：$\Gamma(s)=2(\cos^3\varphi\sin\varphi-\varphi\sin^2\varphi)$ 与 $\sin4\varphi/2$ 都等于 $2\varphi-\frac{16}{3}\varphi^3+O(\varphi^5)$（$\varphi=s/\sqrt2$）。∎

**数值核验.** 两个脚本给出以下结果。

`scripts/T3/T3_adversary_discrete.py`：
- Part A（反馈对手，每一时刻选物质使力矩最大且径向向外）：$d=3,4,8$，$(\kappa,R)\in\{(0.1,1),(0.4,0.5),(1.6,0.25)\}$，对应 $z=0,1,2$ 且 $\varepsilon^{\max}=0.0125$。在 $|\phi|=10^4$ 时全部输出 `eps_eff=0.01250000  max_t d_F=0.00883976  s_-(eps_eff)=0.00883976`，`pointer changed: False`。$|\phi|=100$ 时，三组 $(\kappa,R)$ 依次输出 `eps_eff=0.01249875`、`0.01249969`、`0.01249992`，`max_t d_F=0.00883887`、`0.00883953`、`0.00883970`，各自等于 $s_-(\varepsilon_{\rm eff})$，指针都不变。
- Part B（未饱和，$|\phi|=100$，$\varepsilon_{\rm eff}=125,500$）：`max_t d_F=4.38396`、`4.15984`，`pointer changed: True`。

`scripts/T3/T3_pyramid_surge.py`：三层金字塔（$4\times4\to2\times2\to1$，$d=4$，$\mu=8$，$c^2w_0R_0^2=c^2w_{\perp,0}R_0^2=0.1$）。共 72 条链接，每条都带 $E_{\rm disc}$，都从晶体点出发：28 条水平链接，20 条垂直 Slot-0 链接，20 条 Slot-1 链接 $U^{(1)}_{P,c}$，以及第 1 层父节点之间的 4 条粗层 Slot-1 连边。在 5A 变体（A、B）中，后两类共 24 条链接不受耦合力矩，只受 $E_{\rm disc}$ 作用，始终停在晶体点。物质按二阶动力学演化，含质量 $m(z)=4^z$、阻尼 $\gamma(z)=4^z$ 与反对称陀螺项。$t=1.5$ 时对 $z=1$ 节点做 $100\times$ 浪涌并加随机速度踢；$t=3.5$ 时对两个父节点的子节点做 $100\times$ 浪涌（垂直 $z=0\leftrightarrow1$）；$t\in[5.5,6.5)$ 对全部底层节点施加随机外力 $J_i=10^4\xi_i$，$\xi_i$ 为标准正态向量，每隔 $0.05$ 重新抽取（脚本注释称之为"对抗外力"，实际是随机的）。结果按变体列出：
- 变体 A（v2.0：饱和 + 5A）：两个种子均为 `0/72`。水平与 Slot-0 各类链接的 `max_t torque/ceiling` 介于 `0.89363` 与 `0.999968` 之间，均 $<1$。$\max d_F\le$ `0.00852335`，小于 $s_-=$ `0.00883976`。Slot-1 链接力矩恒为 `0`。
- 变体 B（未饱和 + 5A）：两个种子均为 `44/72`，即受耦合力矩的 48 条链接中有 44 条换到别的晶体点，其余 24 条是上述不受力矩的链接。力矩与上限之比最高 `27966.7`。新旧晶体点距离为 `{2.2214, 2.9619, 3.1416, 3.5124, 4.4429, 4.6832, 4.9673}`。
- 变体 C（饱和，无 5A，读法 U）：Slot-1 父值是动力学变量，带质量项 $\alpha_1=1$ 与粗层 Slot-1 连边；小波项与粗层连边中的父值都不饱和；第一次浪涌时 Slot-1 父值也被置为 $100\times$ 量级的随机值。结果为 `9/72`、`10/72`；换点的都是 Slot-1 链接或粗层 Slot-1 连边，水平与 Slot-0 链接的 $\max d_F$ 仍小于 $s_-(0.0125)$。Slot-1 链接力矩比为 `150.913`、`268.095`；粗层 Slot-1 连边为 `38896.9`、`61259.6`。
- 变体 D（同 C，但读法 S：小波项中的父值按 $\Psi_{R_{z_c}}$ 饱和，粗层 Slot-1 连边按 $\Psi_{R_0}$ 两端饱和）：两个种子均为 `0/72`。Slot-1 链接的力矩与 Slot-0 上限之比为 `1.61688`、`1.6142`，小于 $7/4$；$d_F$ 为 `0.00755568`、`0.00788127`，小于 $s_-(0.021875)=$ `0.0154729`。粗层 Slot-1 连边是权重 $c^2w(1)=0.4$、半径 $R_0$ 的规范饱和对项，预算 $0.05$；力矩比为 `0.999974`、`0.999684`，$d_F$ 为 `0.0353156`、`0.0353815`，小于 $s_-(0.05)=$ `0.0354145`。

脚本对 $U$ 用测地 Euler 步。若某类链接的 $\max\|\eta\,U^T(\operatorname{grad}E_{\rm disc}+\tau)\|_F\Delta t>0.02$，则改做子步；子步内耦合力矩冻结，不再严格切于 $\mathrm{SO}(d)$，但 $U$ 仍保持正交。变体 A、D 中子步从不触发，每一步都恰是命题 3.6 的测地 Euler 步，理由如下。这里 $\eta=1$，$\Delta t=2\times10^{-4}$，$\hat h=\eta\Delta t\mu=1.6\times10^{-3}$，远小于 $\hat h_{\max}(0.05)=0.526231$；各类链接的预算 $\varepsilon_e$ 取 $0$、$0.0125$、$0.021875$ 或 $0.05$。对步数归纳：若前 $k$ 步都没有子步，则由命题 3.6 有 $d_F(U_k,P)\le s_{\rm opt}$，再由引理 2.10(e)，第 $k$ 步的上述量不超过 $\eta\Delta t\mu(s_{\rm opt}+\varepsilon_e/\sqrt2)\le$ `9.107e-04` $<0.02$，所以第 $k$ 步也不触发子步。代入实测的 $\max d_F$，该量不超过 `1.132e-04`（`scripts/T3/T3_referee2_checks.py` Part A）。子步只可能出现在对照变体 B、C 中。那里力矩超过上限 2–5 个数量级，这两个变体只用来说明逃逸会发生，不对其轨道细节作定量结论。

**对 v2.0 的修改建议.** §7 第一条的"无条件保锁"与 IF5 的"与 $N$ 无关的绝对锁定"改为："在 (L1)–(L5) 下，对一切物质场轨道（任意 $N$、初速度、外驱与浪涌）保锁，$\limsup d_F\le s_-(\varepsilon^{\max})$；从晶体点出发时对一切 $t$ 有 $d_F\le s_-(\varepsilon^{\max})$；离散实现另须满足一个步长充分条件（命题 3.6）"。D.3(1) 中"死锁 $d_F=0.0088$"改为"从晶体点出发时对一切 $t$ 有 $d_F\le s_-(0.0125)=0.00884$，此界可被逼近"。v1.1 Thm 5.14(iv) 的替换文本见 §3.8。

**命题 3.6（离散测地 Euler 的锁定步长）**【已证明】 设
$$U_{k+1}=U_k\exp\!\big(-\eta\Delta t\,U_k^T(\operatorname{grad}E_{\rm disc}(U_k)+\tau_k)\big),$$
其中 $\tau_k\in T_{U_k}\mathrm{SO}(d)$，$\|\tau_k\|_F\le\varepsilon\mu/\sqrt2$，$0\le\varepsilon<\varepsilon_{\rm prov}$。$\tau_k$ 可以是饱和耦合项在任意物质状态 $\phi_k$ 下的力矩，显式或半隐式均可。记 $\hat h:=\eta\Delta t\mu$。对 $s\in(s_-(\varepsilon),s_{\rm opt}]$ 定义
$$\hat h_{\max}(\varepsilon;s):=\sup_{s_1\in(s_-(\varepsilon),s)}\min\Big\{\frac{\sqrt2\,s_1(\Gamma(s_1)-\varepsilon)}{(s+\varepsilon/\sqrt2)^2},\ \frac{s-s_1}{s_1+\varepsilon/\sqrt2}\Big\}.$$
若 $\hat h\le\hat h_{\max}(\varepsilon;s)$ 且 $d_F(U_0,P)\le s$，则对一切 $k$，$d_F(U_k,P)\le s$。取 $s=s_{\rm opt}$，得 $\hat h_{\max}(0.0125)=0.609940$，$\hat h_{\max}(0.05)=0.526231$，$\hat h_{\max}(0.3)=0.174508$，$\hat h_{\max}(0.45)=0.036806$，$\hat h_{\max}(0.48)=0.009224$。

**证明.** $\min\{\cdot,\cdot\}$ 在 $s_1\to s_-(\varepsilon)$ 与 $s_1\to s$ 时都趋于 $0$，故上确界在内部某个 $s_1$ 处取到；固定这个 $s_1$，则 $\hat h$ 同时不超过两个分量。记 $r_k:=d_F(U_k,P)$，$\xi_k:=\eta U_k^T(\operatorname{grad}E_{\rm disc}(U_k)+\tau_k)$。由引理 2.10(e)，$\|\operatorname{grad}E_{\rm disc}(U_k)\|_F\le\mu r_k$，所以 $\|\xi_k\|_F\le\eta\mu(r_k+\varepsilon/\sqrt2)$。

情形 $r_k\le s_1$。由引理 2.11(c)，$r_{k+1}\le r_k+\Delta t\|\xi_k\|_F\le s_1+\hat h(s_1+\varepsilon/\sqrt2)\le s$。

情形 $s_1<r_k\le s$。令 $F_P:=\frac12d_F(\cdot,P)^2$，沿测地线 $\gamma(t)=U_k\exp(-t\xi_k)$（$t\in[0,\Delta t]$）展开。由 $\hat h\le\sqrt2s_1(\Gamma(s_1)-\varepsilon)/(s+\varepsilon/\sqrt2)^2\le\sqrt2\varepsilon_{\rm prov}/s$，以及 $s>s_-(\varepsilon)\ge\varepsilon/\sqrt2$（推论 1.7），整段满足 $d_F(\gamma,P)\le s+\hat h(s+\varepsilon/\sqrt2)\le s+2\sqrt2\varepsilon_{\rm prov}<\sqrt2\pi$，所以 $P^T\gamma$ 没有特征值 $-1$。由引理 2.11(b)，$\frac{d^2}{dt^2}F_P(\gamma)\le\|\xi_k\|_F^2$。一阶项：$\operatorname{grad}F_P(U_k)=r_kU_k\hat\Omega$。由定理 1.5，$\langle U_k\hat\Omega,\operatorname{grad}E_{\rm disc}\rangle=\mu R(r_k;\hat\Omega)\ge\mu\Gamma(r_k)/\sqrt2$，而 $|\langle U_k\hat\Omega,\tau_k\rangle|\le\varepsilon\mu/\sqrt2$。合起来得
$$F_P(U_{k+1})\le F_P(U_k)-\Delta t\,\eta\,r_k\tfrac{\mu}{\sqrt2}\big(\Gamma(r_k)-\varepsilon\big)+\tfrac{\Delta t^2}{2}\eta^2\mu^2\big(s+\varepsilon/\sqrt2\big)^2 .$$
$\Gamma$ 在 $[0,s_{\rm opt}]$ 上递增（引理 1.6），故 $r_k(\Gamma(r_k)-\varepsilon)\ge s_1(\Gamma(s_1)-\varepsilon)>0$。当 $\hat h\le\sqrt2s_1(\Gamma(s_1)-\varepsilon)/(s+\varepsilon/\sqrt2)^2$ 时，右端不超过 $F_P(U_k)$，即 $r_{k+1}\le r_k\le s$。对 $s_1$ 取上确界即得结论。∎

**数值核验.** `scripts/T3/T3_adversary_discrete.py` Part C 在 $\partial B(P,s_{\rm opt})$ 上出发，每步施加范数恰为 $\varepsilon\mu/\sqrt2$ 的径向向外力矩，$d\in\{3,4,8\}$，各 1500 步。
- $\varepsilon=0.0125$：步长取上界的 1、2、3 倍时，`max_k d_F - s_opt` 不超过 `+4.441e-16`，终值 `0.00884`。取 4 倍（$\hat h=2.4398>2$）时为 `+3.656e-01`，终值区间 `[0.47633, 0.89947]`，`pointer changed: False`。这时 $\hat h$ 已超过梯度步的稳定界 $2$（引理 2.11(a)）。
- $\varepsilon=0.3$ 与 $0.45$：步长取上界的 1–4 倍时，`max_k d_F - s_opt` 都不超过 `+4.441e-16`，即在舍入误差内留在球内。$\varepsilon=0.3$ 的终值都是 `0.22751`；$\varepsilon=0.45$ 的终值在 1 倍步长时位于 `[0.37731, 0.39590]`，2–4 倍时为 `0.39590`。两者分别不超过 $s_-=$ `0.22764`、`0.39968`。

`scripts/T3/T3_referee_checks.py` Part A 用独立实现（自带 $\Gamma$ 与 $s_-$，稠密网格加有界搜索）重算 $\hat h_{\max}$，七个值逐位相同，例如 $\hat h_{\max}(0.0125)=$ `0.609940`，在 $s_1=$ `0.328249` 处取到。Part B 改用贪心对手：每一步在 $\mathfrak{so}(d)$ 中对力矩方向做 Nelder–Mead，使下一步的 $d_F$ 最大；$d=3,4$，从 $\partial B(P,s_{\rm opt})$ 上的多平面方向出发，25 步。$\varepsilon=0.0125,0.3,0.45$、步长为上界的 1、2、3 倍时，均有 `max_k d_F - s_opt = +0.000e+00`；$\varepsilon=0.0125$ 时终值为 `0.00884`（1 倍）、`0.01382`（2 倍）、`0.08560`–`0.08769`（3 倍）。
所以在所测的两类对手下，该界至少保守 3 倍；径向对手要到 4 倍、$\hat h>2$ 时才越界。这是数值观察，不是对一切力矩序列的证明。

**对 v2.0 的修改建议.** 在 IF5 前置条件中加入："`mem` 链接的离散更新若为测地 Euler，$\eta_U\Delta t\,\mu_{\rm disc}\le\hat h_{\max}(\varepsilon^{\max})$（标定值下 $0.6099$）是保锁的充分条件（命题 3.6），不是必要条件；所测对手下步长取该界的 3 倍仍保锁。若改用 $T_2+\mathrm{NS}$ 等收缩，本条件不适用：第 2 章的单步证书（命题 2.14）只覆盖空载再生，带载荷的离散 $T_2+\mathrm{NS}$ 证书尚未建立（第 2 章 §2.8 开放问题 5）。"

### 3.3 方案 5A：约化、代价与极大值原理

**定义 3.7（方案 5A 的约化形式）**【需作者补充定义】 在 `mem` 中，对每个父节点 $P$：
(i) $\phi^{(1)}_P$ 不是状态变量。它没有质量与速度；$\lambda_1=\alpha_1=J_1=0$；没有粗层水平 Slot-1 连边（$w^{(1)}_{\rm par}=0$）；也不进入祖父胞腔。这就是 v2.0 §3.1 第 3 条所说的"5 条外耦合"。
(ii) Slot-1 的值由输出映射给出：读法 U 为 $y_P(t):=m_P(\phi(t),U^{(1)}(t))$，读法 S 为 $y_P:=\Psi^{-1}_{R_{z_c}}(m_P)$。
(iii) 能量取 $E_{5A}:=E|_{Y_P=m_P}$。小波项在其中恒为零，所以 $E_{5A}$ 就是 $E$ 去掉小波项。祖父胞腔只与父节点的 Slot-0 头耦合。
(iv)（头的记账）v2.0 §2.1 的 MH-FatRG 规定头维数 $d_h$ 固定、头数逐层翻倍 $K_{z+1}=2K_z$，总状态"$<2\times$ 底层"。这与如下读法相符：父节点的 $2K_{z_c}$ 个头恰为 $K_{z_c}$ 个 Slot-0 头与 $K_{z_c}$ 个 Slot-1 头。另一方面，§2.2 把 `mem` 链接写成固定的 $K_m$ 个头。v2.0 没有说明以下几点：`mem` 是否也逐层翻倍；若翻倍，5A 后被消去的 Slot-1 头是否仍占头位，其链接 $U^{(1)}$ 是否带 $E^{\rm mem}_{\rm disc}$ 并计入 $K_m$；祖父胞腔中与父节点 Slot-1 头对应的那些头耦合到什么；Higgs、$A_i$ 与 $\Psi$ 作用于整个向量还是逐头作用（命题 3.10 要求两者作用于同一向量块）。

**命题 3.8（5A 的零力与零力矩、耗散结构与代价）**【已证明】
(a) 在定义 3.7 下，小波项对一切子节点 $\phi_c$ 与一切 $U^{(1)}_{P,c}$ 的梯度恒为零。$U^{(1)}$ 只受 $E_{\rm disc}$（若有）的作用，预算为 $0$，从而被平凡锁定（定理 3.5，$c_t=0$）。
(b)（平衡点等价）设 $E_{\rm full}$ 中 $\phi^{(1)}_P$ 是自由变量，且只出现在小波项中（5 条外耦合已切断）。则 $(\phi,\phi^{(1)},U)$ 是 $E_{\rm full}$ 的临界点，当且仅当 $Y_P=m_P$ 且 $(\phi,U)$ 是 $E_{5A}$ 的临界点；极小点亦然。读法 U 与读法 S 都成立。
(c)（耗散）约化动力学 $M\dot v=-\nabla_\phi E_{5A}-\Gamma v+G(U)v+J$，$\dot\phi=v$，$\dot U=-\eta\operatorname{grad}_UE_{5A}$，其中 $G^T=-G$，连同 $\dot q=-\eta_q\nabla_qE_{5A}$，在 $J=0$ 时满足 $\frac{d}{dt}(K+E_{5A})=-\sum_iv_i^T\Gamma_iv_i-\eta_q\|\nabla_qE_{5A}\|^2-\eta\|\operatorname{grad}_UE_{5A}\|_F^2\le0$。v2.0 §3.2 的 Lyapunov 结构在 5A 下不受损。
(d)（代价）
- (i) $U^{(1)}_{P,c}$ 不受物质力矩，不能经由能量梯度写入或学习；它们只影响输出 $y_P$。
- (ii) 子节点的小波（细节）分量不受胞腔约束。
- (iii) Slot-1 信息不向更粗层传递。
- (iv) 读法 U 下输出有界，$|y_P|<R_{z_c}$（因为 $|m_P|\le\frac14\sum_c|\Psi(\phi_c)|<R_{z_c}$）；读法 S 下 $|y_P|=|\Psi^{-1}(m_P)|$ 无界。
- (v)（与 MH-FatRG 的关系）若按定义 3.7(iv) 的读法，`mem` 也逐层翻倍且翻倍出的头就是 Slot-1，则 5A 后每个父节点只有 Slot-0 那一半头是状态；5A 又规定 Slot-1 不进入祖父胞腔，所以祖父节点中与父节点 Slot-1 头对应的 Slot-0 头没有子场。于是能沿垂直链接追溯到底层的状态头逐层保持 $K_0$ 个，不再翻倍；`mem` 中承载底层信息的部分回到 §2.1 想要避免的恒维金字塔。第 7 章定义 7.2 把这一读法记为类型化 T1，把这些没有子场的头称为孤儿头，并推荐只由链头派生父头的类型化 T2（$K_{\rm mem}(z)=2K_{\rm mem}(0)$，$z\ge1$），与本条的计数一致。

(ii)、(iii) 两项代价是相对于带 5 条外耦合的完整 v1.1 设计而言。若 Slot-1 是自由变量但没有外耦合，由 (b)，其平衡点与 5A 完全相同，5A 不损失任何平衡态信息。
(e)（与 F29 的关系）5A 同时去掉了 F29 指出的三个机制：父层 Slot-1 质量 $\alpha_1$、粗层水平 Slot-1 连边，以及非顶层父节点的 Slot-1 头作为上层胞腔子场所受的向上耦合。于是 B.5(iii) 中隐含的假设"Slot-1 父节点不受外力"按构造成立。
(f)（Gibbs 可归一性；对应审计 V5–V8"新问题"中关于 $\Psi_R$ 饱和的条目，即 v2.0 §3.1 第 3 条 / §3.2 / §8 一条）设不用 5A：$\phi^{(1)}_P$ 是自由状态变量，$\lambda_1=\alpha_1=0$，且 $E$ 中含 $\phi^{(1)}_P$ 的项只有小波项。读法 S 下，对任意 $\beta>0$ 有配分函数 $Z=\int e^{-\beta E}=\infty$，Gibbs 测度不可归一（本条中 $Z$ 指配分函数，$Z(L)$ 中的 $L$ 是截断半径；本章其他地方 $Z$ 是金字塔顶层号，$L$ 是底面边长）。读法 U 下 $\phi^{(1)}_P$ 方向是 Gauss 型的，该方向的积分为 $(2\pi/(\beta\kappa_1))^{d/2}$。5A 下 $\phi^{(1)}_P$ 不是状态变量，这个问题不出现；$\lambda_1>0$ 或 $\alpha_1>0$ 时该方向也可归一。第 6 章定理 6.4 的可归一化条件（N4）同样要求 $\lambda^{(1)}=0$ 的小波槽 $\phi^{(1)}_P$ 本身不经过 $\Psi$；第 6 章 §6.1 的修改建议也把 5A 下的 $\phi^{(1),\rm mem}_P$ 列为从属变量，不参与 Gibbs 采样。

**证明.** (a) 小波项为 $\frac{\kappa_1}{2}|r|^2$，其梯度等于 $\kappa_1(Dr)^Tr$，而 $r\equiv0$。
(b) 读法 U 下 $\partial E_{\rm full}/\partial\phi^{(1)}=\kappa_1(\phi^{(1)}-m_P)$；读法 S 下为 $\kappa_1D\Psi(\phi^{(1)})(\Psi(\phi^{(1)})-m_P)$，而 $D\Psi\succ0$。所以 $\phi^{(1)}$ 方向的临界条件等价于 $r=0$。此时小波项对 $(\phi,U)$ 的梯度正比于 $r$，为零，于是其余梯度与 $E_{5A}$ 的相同。对极小点，$E_{\rm full}\ge E_{5A}$，等号当且仅当 $r=0$。
(c) $\frac{d}{dt}L=v^TM\dot v+\langle\nabla_\phi E_{5A},v\rangle+\langle\nabla_qE_{5A},\dot q\rangle+\langle\operatorname{grad}_UE_{5A},\dot U\rangle=-v^T\Gamma v+v^TGv-\eta_q\|\nabla_qE_{5A}\|^2-\eta\|\operatorname{grad}_UE_{5A}\|^2$，且 $v^TGv=0$。
(d) (i) 由 (a) 得到。(iv) 由引理 3.2(b) 得到。(v) 对 $z$ 归纳。第 1 层能追溯到底层的头恰为 $K_0$ 个 Slot-0 头。设第 $z-1$ 层能追溯到底层的头恰为 $K_0$ 个 Slot-0 状态头。第 $z$ 层的 Slot-0 头与第 $z-1$ 层的头一一对应，而 Slot-1 头不是状态、也不进入上层胞腔，所以第 $z$ 层能追溯到底层的头恰为与上述 $K_0$ 个头对应的 Slot-0 头。
(e) 由定义 3.7(i) 得到。
(f) 读法 S 下 $|\Psi_{R_{z_c}}(\phi^{(1)}_P)|<R_{z_c}$，且 $|m_P|<R_{z_c}$（见 (d)(iv)），所以小波项小于 $2\kappa_1R_{z_c}^2$。记 $E_{\rm rest}$ 为 $E$ 中不含 $\phi^{(1)}_P$ 的部分。对其余变量的任一取值，$\int_{\mathbb R^d}e^{-\beta E}\,d\phi^{(1)}_P\ge e^{-2\beta\kappa_1R_{z_c}^2}e^{-\beta E_{\rm rest}}\int_{\mathbb R^d}d\phi^{(1)}_P=\infty$；由 Tonelli 定理，$Z=\infty$。读法 U 下对 $\phi^{(1)}_P$ 直接做 Gauss 积分。∎

**数值核验.** `scripts/T3/T3_5A_maxprinciple.py` 的输出如下。
- Part A：2000 个随机胞腔（$d=8$，子节点幅值 $10^{-1}$–$10^3$），输出 `max |force on children| and |torque on U^(1)| over 2000 random cells = 0.0e+00`。
- Part A（续）：子节点同号对齐、幅值为 $1,10,100,10^4$ 时，`|m_P|` 分别为 `0.70710678`、`0.99503719`、`0.99995000`、`0.99999999`，均小于 $R=1$；读法 S 下 `|Psi^-1(m)|` 分别为 `1`、`10`、`100`、`10000`。
- Part B：三层玩具的 20 个随机状态下，`max |dL/dt + dissipation| / dissipation = 3.85e-09`。
- `scripts/T3/T3_referee2_checks.py` Part C 核验 (f)（$\beta=\kappa_1=R=1$，$m_P=0$）。读法 S 下截断积分 $Z(L)=\int_{|y|\le L}e^{-\beta\kappa_1\psi_R(|y|)^2/2}\,dy$ 如下：$d=1$ 时 $Z(L)/L$ 在 $L=10,10^2,10^3,10^4$ 依次为 `1.315852`、`1.223885`、`1.214149`、`1.213170`，趋于 $2e^{-1/2}=$ `1.213061`；$d=2$ 时 $Z(L)/L^2$ 为 `1.952017`、`1.906376`、`1.905486`、`1.905472`，趋于 $\pi e^{-1/2}=$ `1.905472`。所以 $Z(L)$ 按 $L^d$ 发散。读法 U 下积分为 `2.506628`（$d=1$）与 `6.283185`（$d=2$），等于闭式 $(2\pi/(\beta\kappa_1))^{d/2}$。

**对 v2.0 的修改建议.** 见命题 3.9 后的合并建议。

**命题 3.9（"精确跟踪"与"残差恒零"的确切含义）**【已证明】
(a) 在定义 3.7 下，残差 $r_P:=Y_P-m_P$ 按定义对一切 $t$ 恒为零，这不是动力学结论。v2.0 报告的 `9.31e-17` 处在双精度舍入水平，与"按定义求值"一致；若它来自对自由 Slot-1 变量的数值极小化，则须给出求解器与停止准则（本章 L-BFGS 在同类玩具上只到 $3\times10^{-9}$ 量级，见下）。无论哪种情形，它都不能作为"动力学精确跟踪"的证据。
(b) 若保留 $\phi^{(1)}_P$ 为带质量 $M^{(1)}>0$、阻尼 $\gamma$ 的状态变量（5 条外耦合已切断），则在每个平衡点 $r_P=0$（命题 3.8(b)），但沿轨道一般不为零。读法 U 下 $r_P$ 满足
$$M^{(1)}\ddot r_P+\gamma\dot r_P+\kappa_1r_P=-M^{(1)}\ddot m_P-\gamma\dot m_P .$$
所以在 $r_P(0)=\dot r_P(0)=0$ 时，$r_P\equiv0$ 于 $[0,T]$ 当且仅当 $M^{(1)}\ddot m_P+\gamma\dot m_P\equiv0$ 于 $[0,T]$；初值不为零时 $r_P$ 按阻尼振子衰减，不恒为零。
(c) 若 5 条外耦合中任一条仍然存在，平衡点一般有 $r_P\ne0$。例如读法 U 下，对双父节点之间的粗层 Slot-1 连边 $\frac{w_c}{2}|Y_A-U_hY_B|^2$，有 $r_A=-(w_c/\kappa_1)(Y_A-U_hY_B)$。

**证明.** (a) 由定义得到。(b) 读法 U 下 $M^{(1)}\ddot\phi^{(1)}+\gamma\dot\phi^{(1)}+\kappa_1(\phi^{(1)}-m_P)=0$，代入 $\phi^{(1)}=r_P+m_P$ 即得方程。右端恒为零且初值为零时，由解的唯一性 $r_P\equiv0$；反之把 $r_P\equiv0$ 代入方程得右端恒为零。(c) 由 $Y_A$ 的驻点条件 $\kappa_1r_A+w_c(Y_A-U_hY_B)=0$ 得到。∎

**数值核验.** `scripts/T3/T3_5A_maxprinciple.py` Part C 用双父节点玩具（$d=8$）做了三次试验。
- 5A（无 Slot-1 连边）：L-BFGS 最优点的残差为 `2.90e-09`、`3.57e-09`、`3.79e-09`，属于优化器容差；代入闭式从属关系后为 `0.00e+00`。
- 开启粗层水平 Slot-1 连边：残差为 `[0.1818 0.1818]`、`[0.1993 0.1993]`、`[0.2412 0.2412]`。v2.0 报告的对照值 `0.2633` 量级相同，具体数值依赖实例。
- 非从属、带惯性的 Slot-1（$m=1$，$\gamma=0.5$，子节点受 $3\cos 2t$ 驱动）：驱动期 `max |r| = 1.1415`；驱动停止后 $t\in[18,20]$ 内仍有 `max |r| = 1.67e-01`。

**对 v2.0 的修改建议（命题 3.8–3.9 合并）.** §3.1 第 3 条中 5A 一句改为："**方案 5A**：`mem` 父层小波槽 $\phi^{(1),\rm mem}_P$ 不作为状态变量（无质量、无速度，$\lambda_1=\alpha_1=J_1=w^{(1)}_{\rm par}=0$，且不进入祖父胞腔），其值由输出映射 $y_P:=\frac14\sum_c\epsilon_cU^{(1)}_{P,c}\Psi_{R_{z_c}}(\phi_c)$ 给出。于是小波残差按定义恒为零，对子节点与 $U^{(1)}$ 不施力，也不施力矩。若改为带质量的状态变量，残差只在平衡点为零。相对于完整 v1.1 设计，代价是：$U^{(1)}$ 不能经由能量梯度写入或学习，子节点的细节分量不受胞腔约束，Slot-1 信息不向上层传递。"同时删去"实测残差 `9.31e-17`"这一佐证：它或是定义的直接结果，或是求解器容差，都不能说明动力学跟踪。另须按定义 3.7(iv) 写明 `mem` 的头记账；若 MH-FatRG 翻倍出的头即 Slot-1，须说明 5A 后能追溯到底层的 `mem` 状态头数不再翻倍（命题 3.8(d)(v)）是否可以接受。

**命题 3.10（5A 下的离散极大值原理：平衡点、过阻尼流与浪涌后的回落）**【已证明】 设 `mem` 物质能量为
$$E^{\rm mat}=\sum_i\Big[\tfrac{\lambda_i}{4}(|\phi_i|^2-1)^2+\tfrac{\alpha_i}{2}|\phi_i|^2+\tfrac12\phi_i^TB_i\phi_i\Big]+\sum_tE_t,$$
其中 $\lambda_i>0$，$\alpha_i\in\mathbb R$（v2.0 §3.1 第 1 条的 `mem` 内部顶点 $A_i=\alpha^{\rm mem}(z_i)I$ 即此形式），$B_i$ 对称且 $B_i\succeq0$。记 $r_{0,i}^2:=1-\alpha_i/\lambda_i$（可以为负）。再设：
- 每个含 `mem` 物质向量的耦合项 $E_t$ 都是规范饱和对项 (3.1)（两端同一半径，$U$ 正交），或者是 $\Psi=\mathrm{id}$ 的未饱和对项 $\frac{\kappa_t}{2}|\phi_i-U\phi_j|^2$；
- $\Psi$ 与 Higgs 作用于同一向量块：同为整个向量，或同为逐头且每个头各有 Higgs；
- Slot-1 按 5A 消去；
- 其余作用于 `mem` 物质的力（$-\nabla_{\phi^{\rm mem}}E_{\rm mc}$ 与外驱）记为 $f_i(t)$，满足 $|f_i|\le F_{\max}$。对 v1.1 (5.7)，$-\nabla_{\phi^{\rm mem}_i}E_{\rm mc}=\gamma_{\rm mc}W_{\rm mc}\tanh\phi^{\rm comp}_i$，故可取 $F_{\max}=\gamma_{\rm mc}\|W_{\rm mc}\|_{\rm op}\sqrt{\dim\phi^{\rm comp}_i}$（单头为 $\sqrt{d_c}$，$K_c$ 头为 $\sqrt{K_cd_c}$），再加外驱的上界。$f_i\equiv0$ 的顶点称为内部顶点。

令 $r_{{\rm bound},i}$ 为 $\lambda_ir(r^2-r_{0,i}^2)=F_{\max}$ 的最大非负根（$F_{\max}>0$ 时即唯一正根），$r_{\rm bound}:=\max_ir_{{\rm bound},i}$；各顶点参数相同时，它就是 $\lambda r(r^2-r_0^2)=F_{\max}$ 的根。则：
(a) 对任意固定的链接（不必位于晶体点）与固定的 $f$，$E^{\rm mat}-\sum_i\langle f_i,\phi_i\rangle$ 的每个临界点满足 $\max_i|\phi_i|\le r_{\rm bound}$；若最大值在内部顶点 $i$ 取得，则不超过 $\max(r_{0,i}^2,0)^{1/2}$。
(b)（前向不变）考虑过阻尼流 $\dot\phi_i=-\eta_i(\nabla_{\phi_i}E^{\rm mat}-f_i(t))$，其中标量迁移率 $\eta_i>0$，$U(t)$ 与 $f(t)$ 任意且分段连续，$|f_i|\le F_{\max}$。它保持集合 $\{\max_i|\phi_i|\le r_{\rm bound}\}$ 前向不变。
(b′)（浪涌后的回落）在 (b) 的流中记 $\rho(t):=\max_i|\phi_i(t)|$，$g(r):=\min_i\lambda_ir(r^2-r_{0,i}^2)-F_{\max}$，$\eta_{\min}:=\min_i\eta_i$。只要 $\rho>r_{\rm bound}$，$\rho$ 就严格递减，且 $D^+\rho\le-\eta_{\min}g(\rho)<0$。因此 $\limsup_{t\to\infty}\rho(t)\le r_{\rm bound}$，并且对任意 $\delta>0$，当 $t\ge T_\delta:=\int_{r_{\rm bound}+\delta}^{\rho(0)}\frac{dr}{\eta_{\min}g(r)}$ 时 $\rho(t)\le r_{\rm bound}+\delta$。由于 $g(r)\sim r^3$，$T_\delta\le\int_{r_{\rm bound}+\delta}^{\infty}\frac{dr}{\eta_{\min}g(r)}<\infty$，这个时间上界与浪涌幅度 $\rho(0)$ 无关。
(c)（未饱和情形）第一条假设中取 $\Psi=\mathrm{id}$ 时，(a)(b)(b′) 照样成立。
(d) $r_{\rm bound}$ 与 $R_z$ 无关；结论不蕴含 $|\phi_i|\lesssim R_{z_i}$。
(e)（未饱和锁定变体）在 (c) 的情形下，若过阻尼流的初值满足 $\max_i|\phi_i(0)|\le r_{\rm bound}$，则在一切时刻，每条 `mem` 链接 $U_e$ 所受耦合力矩不超过 $\sum_{t\in\mathcal T(e)}\bar\kappa_tr_{\rm bound}^2/\sqrt2$（5A 下 Slot-1 项为零）。若 $\varepsilon^{\rm unsat}_e:=\mu^{-1}\sum_t\bar\kappa_tr_{\rm bound}^2<\varepsilon_{\rm prov}$，且 (L2)(L4)(L5) 成立、(L1) 在把"规范饱和对项"换成"未饱和对项"后成立，则定理 3.5 的结论对 $U_e$ 成立（以 $\varepsilon^{\rm unsat}_e$ 代替 $\varepsilon_e$）。由于 $\bar\kappa_t\propto4^{z}$，这个预算随顶层 $Z$ 增长，与规模有关。

**证明.** 关键是下面的径向不等式。若 $|\phi_i|\ge|\phi_j|$，则对规范饱和对项
$$\langle\nabla_{\phi_i}E_t,\phi_i\rangle=\kappa_t\langle\Psi(\phi_i)-U\Psi(\phi_j),D\Psi(\phi_i)\phi_i\rangle=\kappa_t\tfrac{R^3}{s_i^3}|\phi_i|\big(\psi_R(|\phi_i|)-\langle U\Psi(\phi_j),\hat\phi_i\rangle\big)\ge\kappa_t\tfrac{R^3}{s_i^3}|\phi_i|\big(\psi_R(|\phi_i|)-\psi_R(|\phi_j|)\big)\ge0.$$
这里用到 $D\Psi$ 对称且 $D\Psi(\phi_i)\phi_i=(R^3/s_i^3)\phi_i$（引理 3.2(c)），以及 $\psi_R$ 对 $t$ 递增；最后一步要求两端是同一个 $R$。$\phi_i$ 出现在项的第二个位置时，由 $|a-Ub|=|U^Ta-b|$，同样成立。未饱和对项满足 $\langle\phi_i-U\phi_j,\phi_i\rangle\ge|\phi_i|(|\phi_i|-|\phi_j|)\ge0$。势能部分：$\big\langle\nabla\big[\frac{\lambda_i}4(|\phi|^2-1)^2+\frac{\alpha_i}2|\phi|^2\big],\phi\big\rangle=\lambda_i|\phi|^2(|\phi|^2-r_{0,i}^2)$，且 $\phi^TB_i\phi\ge0$。记 $h_i(r):=\lambda_ir(r^2-r_{0,i}^2)$；它在 $(0,\max(r_{0,i},0))$ 上非正，在 $[\max(r_{0,i},0),\infty)$ 上严格递增，所以 $h_i(r)\le F_{\max}$ 蕴含 $r\le r_{{\rm bound},i}$。

(a) 取 $i$ 使 $|\phi_i|=r:=\max_j|\phi_j|$。把临界点条件 $\nabla_{\phi_i}E^{\rm mat}=f_i$ 与 $\phi_i$ 作内积，得
$$\lambda_ir^2(r^2-r_{0,i}^2)+\phi_i^TB_i\phi_i+\sum_t\langle\nabla_{\phi_i}E_t,\phi_i\rangle=\langle f_i,\phi_i\rangle\le F_{\max}r .$$
左端后两项非负，所以 $h_i(r)\le F_{\max}$，即 $r\le r_{{\rm bound},i}\le r_{\rm bound}$；内部顶点上右端为 $0$，得 $h_i(r)\le0$。

(b)(b′) 若 $\rho(t)>r_{\rm bound}$，则对每个取到最大值的 $i$，同一计算给出
$$\tfrac{d}{dt}\tfrac12|\phi_i|^2\le-\eta_i\rho\big(h_i(\rho)-F_{\max}\big)\le-\eta_{\min}\rho\,g(\rho)<0 .$$
有限个 $C^1$ 函数的最大值，其右上 Dini 导数不超过活跃指标导数的最大值，所以 $D^+\rho\le-\eta_{\min}g(\rho)<0$。连续函数在 Dini 导数为负的区间上严格递减，故在 $\rho>r_{\rm bound}$ 的任何区间上 $\rho$ 严格递减；从 $\rho(0)\le r_{\rm bound}$ 出发的轨道若在某时刻越过 $r_{\rm bound}$，回溯到最后一次不超过 $r_{\rm bound}$ 的时刻即得矛盾，这就是 (b)。对 (b′)，用 Dini 导数的标量比较引理，与 $\dot\sigma=-\eta_{\min}g(\sigma)$、$\sigma(0)=\rho(0)$ 比较，即得 $T_\delta$；$g$ 在 $(r_{\rm bound},\infty)$ 上为正且按 $r^3$ 增长，积分到 $\infty$ 收敛。

(c) 上面已给出未饱和对项的径向不等式，其余步骤不变。

(d) $r_{\rm bound}$ 只依赖 $\lambda_i$、$\alpha_i$、$F_{\max}$。

(e) 由 (b)(c)，$|\phi_i(t)|\le r_{\rm bound}$ 对一切 $t$ 成立。由引理 1.4，未饱和对项的力矩不超过 $\kappa_t|\phi_i||\phi_j|/\sqrt2\le\bar\kappa_tr_{\rm bound}^2/\sqrt2$。于是力矩是 $\varepsilon^{\rm unsat}_e$-容许的，再用定理 1.8。∎

**注记 3.11（命题 3.10 各假设的作用）**【数值支持，未证明】 以下反例与反常符号都由数值求得，没有区间算术证书。父层质量反例的梯度范数不超过 $2\times10^{-7}$、最小 Hessian 特征值为正；Toy B 的两个反例（只有粗层 Slot-1 连边；再加父层质量 $\alpha_1=1$）经 Newton 精修后梯度范数不超过 $3\times10^{-8}$、最小 Hessian 特征值为正；Toy C 的反例来自扫描极小化，脚本未报告梯度范数。各违例幅度（$\ge2.4\times10^{-3}$）都远大于优化容差。
(i) 去掉 5A：F29 的三个机制都能使 $\max|\phi|/r_{\rm bound}>1$，饱和不能消除它们（见下表）。
(ii) 某一项两端半径不同：证明所用的径向不等式失效，最大范数节点处的耦合力可以指向外侧；是否存在越过 $r_{\rm bound}$ 的平衡点，本章未检验。
(iii) 欠阻尼动力学：带初始踢速度的轨道越过 $r_{\rm bound}$。
(iv) 逐头饱和而 Higgs 作用于整个向量：$|\phi|\ge|\phi_j|$ 不蕴含每个头满足 $|\phi^{[k]}|\ge|\phi_j^{[k]}|$，径向不等式在单个头上不再成立，本命题不适用；我们没有构造反例。

**数值核验.** 各脚本的输出如下。
- `scripts/T3/T3_5A_maxprinciple.py` Part D 扫描共线 F29 玩具，并加上饱和：
  - Toy B（两个胞腔，带粗层连边）：5A 下 `max|phi|/r_bound = 0.999994`；无 5A（Slot-1 动力学、粗层 Slot-1 连边、$\alpha_1=1$）下 `1.010987`。
  - Toy C（三层，只有向上耦合）：5A 下 `0.999994`；无 5A 下 `1.014372`。
- `scripts/T3/T3_referee2_checks.py` Part B 单独检验 F29 机制 2。玩具同 Toy B（无 5A，饱和，读法 U，含粗层 Slot-1 连边），扫描 $\lambda\in\{1,4\}$、$c^2w\in\{2,8\}$、$w_c\in\{2,10\}$、$R\in\{1,3\}$，$r_0=F_{\max}=1$。$\alpha_1=0$ 时（只有粗层连边）最大比值为 `1.015982`，在 $(\lambda,c^2w,w_c,R)=(4,2,10,3)$ 处取到；Newton 精修后梯度范数为 `2.3e-08`，最小 Hessian 特征值为 `+1.9072`，Slot-1 残差 $|r_A|=$ `0.6920`。$\alpha_1=1$ 时最大比值为 `1.014601`（梯度范数 `1.3e-08`，最小 Hessian 特征值 `+1.5069`）。
- `scripts/T3/T3_5A_maxprinciple.py` Part E，三层金字塔 + 5A + 饱和，边界外力 $|J|\le F_{\max}=1$，$r_{\rm bound}=$ `1.324718`：过阻尼流 `max_t max_i |x_i(t)| / r_bound = 0.993708`；欠阻尼且初始踢速度时为 `3.766710`。
- `scripts/T3/T3_flatmode.py` Part D：两端同半径时，最大范数节点处径向导数为 `+0.013485`，即力向内；半径 $(0.5,4.0)$ 不同时为 `-0.038535`，即 `OUTWARD force`。
- `scripts/T3/T3_referee_checks.py` Part C：非共线对抗搜索，$d=3$，两个父节点各带 4 个子节点，含层内水平链接、垂直 Slot-0 与粗层 Slot-0，随机正交输运，随机各向同性 $\alpha_i\ge0$，边界力 $|f_i|=F_{\max}$，参数跨两个数量级，150 个实例、每个 2 个起点。饱和下 $\max|\phi|/r_{\rm bound}$ 的最大值为 `1.000000`。对该实例做 Newton 精修后，梯度范数为 `4.0e-14`，比值减 1 为 `-2.768e-08`；最大范数节点处 $\lambda r(r^2-r_0^2)=$ `4.5916770349` $\le\langle f,\hat\phi\rangle=$ `4.5916824839` $\le F_{\max}=$ `4.5916841127`。界被逼近，但没有被越过。未饱和（$\Psi=\mathrm{id}$）下最大值为 `0.996641`。对 4 个饱和实例再优化边界力方向，最大值为 `0.994969`。
- 同一脚本 Part D（F29 机制 1：只有父层 Slot-1 质量 $\alpha_1$，无边界力，$r_{\rm bound}=r_0=1$；评审阅读笔记 F 的脚本 `docs/paper-review/reader-scripts/F_scripts/maxprinciple_slot1.py` 即此玩具的未饱和版）：未饱和时 $\alpha_1=0,2,20$ 给出 `1.000000`、`1.051215`、`1.080706`。饱和读法 U，$\alpha_1=2$ 时 $R=0.5,1,3$ 给出 `1.002474`、`1.014715`、`1.042786`，$\alpha_1=20$ 时给出 `1.004459`、`1.025549`、`1.068754`；读法 S 为 `1.002587`–`1.068755`。各点梯度范数不超过 `1.7e-07`；违例各点的最小 Hessian 特征值不小于 `+1.3900`，数值上都是严格局部极小。
- 同一脚本 Part E（一个胞腔加 $2\times2$ 水平链接，饱和 + 5A，$\lambda=r_0=F_{\max}=1$，两个子节点 $100\times$ 浪涌，过阻尼，$\eta_i=1$）：$r_{\rm bound}=$ `1.324718`；$\max|\phi|$ 在 $r_{\rm bound}$ 之上的最大增量为 `+0.000e+00`；$t=$ `0.44218` 时首次回到 $r_{\rm bound}$ 以内，终值比为 `0.945890`。从 $\max|\phi|(0)=$ `105.977` 出发，回落到 $1.01\,r_{\rm bound}$ 的实测时间为 `0.42658`，不超过 (b′) 的比较界 `0.95828`，与浪涌幅度无关的一致界为 `0.95833`；回落到 $1.1\,r_{\rm bound}$ 的对应值为 `0.32410`、`0.44318`、`0.44323`。

F29 三个机制与本章结论的对应如下（"违例"指 $\max\|\phi\|/r_{\rm bound}>1$）：

| F29 机制 | 无 5A、未饱和 | 无 5A、饱和（本章） | 5A + 饱和（本章） |
| :--- | :--- | :--- | :--- |
| 父层 Slot-1 质量 $\alpha_1$ | F29 的 Toy A 未见违例；单父节点质量玩具违例 `1.051215`（$\alpha_1=2$）、`1.080706`（$\alpha_1=20$） | 违例仍在：读法 U `1.002474`–`1.068754`，读法 S `1.002587`–`1.068755` | 机制不存在 |
| 粗层水平 Slot-1 连边 | 违例 1.0061–1.027（F29） | 违例：只有该机制（$\alpha_1=0$）时 `1.015982`；与父层质量 $\alpha_1=1$ 合并时 `1.010987`–`1.014601` | `0.999994` |
| 上层胞腔向上耦合 | 违例 1.0037（F29） | 违例 `1.014372` | `0.999994` |
| 链接锁定 | 依赖极大值原理 | 读法 U（父值与粗层连边都不饱和）：Slot-1 链接与粗层连边共 `9/72`、`10/72` 换点；读法 S：Slot-1 链接上限为 Slot-0 的 $7/4$，粗层连边为饱和对项，`0/72` | 保锁，`0/72` |

**对 v2.0 的修改建议.** §3.1 第 3 条末句"保留线性工作区 $\ell_\infty$ 离散极大值原理"改为："在 5A、每项两端同半径、$\Psi$ 与 Higgs 作用于同一向量块、边界力 $\le F_{\max}$ 的条件下（饱和与否均可），静态平衡点满足 $\max_i\|\phi^{\rm mem}_i\|\le r_{\rm bound}$；过阻尼梯度流保持该球不变，并在与浪涌幅度无关的有限时间内回到其任意邻域（命题 3.10）。该结论对任意幅值成立，不需要线性工作区；欠阻尼动力学不保证。"

**命题 3.12（线性工作区与规模无关性不可兼得）**【v2.0 原陈述有误，已更正】 设金字塔顶层为 $Z$，底层有 $N=4^Z$ 个节点。设各层 Higgs 真空半径同为 $r_*>0$：v2.0 §3.1 第 1 条中，$A^{\rm mem}=\alpha I$ 时 $r_*=\sqrt{1-\alpha/\lambda}$。考虑平坦真空 $\phi_i=g_i\bar x$，$|\bar x|=r_*$，它是命题 3.14 的零能态。若要求每层都在线性工作区 $|\phi_i|\le\rho R_{z_i}$（$0<\rho\le1$），则 $R_0\ge2^Zr_*/\rho$，于是
$$\varepsilon^{\max}_{\rm mem}=\frac{c^2w_0R_0^2}{\mu}\ \ge\ \frac{c^2w_0\,N\,r_*^2}{\rho^2\mu}.$$
反过来，若 $\varepsilon^{\max}$ 与 $N$ 无关（固定 $R_0$），则 $z>\log_2(\rho R_0/r_*)$ 的各层都处在饱和区，且 $|\phi|/R_z=2^zr_*/R_0$。v2.0 D.3(2) 的极限 $k_{\rm ang}\to w_0R_0^2/r^2$ 恰好是在饱和区（$r\gg R_z$）取得的，这与 §7 的"使 `mem` 物质场维持在线性读出工作区（$\|\phi\|\lesssim R_z$）"相矛盾。5A 与极大值原理只给出与层级无关的 $r_{\rm bound}$（命题 3.10(d)），并不提供 $\|\phi\|\lesssim R_z$。

记锁定裕度为 $\varepsilon_{\rm prov}/\varepsilon^{\max}$（本章的定义；v2.0 没有给出裕度的定义）。§7 的"`14.83×–29.49×` 常规安全裕度"也与 (3.4) 不相容：(3.4) 是严格上确界，所以标定值下的裕度至少为 $\varepsilon_{\rm prov}/0.0125=39.17$。而 $29.49=\varepsilon_{\rm prov}/0.0166$，其中 $0.0166$ 是 v1.1 自测所用的 $\varepsilon$（F29）；$14.83$ 对应 $\varepsilon\approx0.0330$。两者都高于饱和上限 $0.0125$，因此不可能是 v2.0 饱和系统在该标定下按此定义的裕度。若 v2.0 用的是距离比 $s_{\rm opt}/s_-(\varepsilon)$，标定值下它至少为 $60.39$，同样不在 $14.83$–$29.49$ 之间。

**证明.** 顶层要求 $R_Z=2^{-Z}R_0\ge r_*/\rho$，代入 (3.4) 即得。裕度部分是算术；$s_-$ 递增，故 $\varepsilon_{\rm eff}<0.0125$ 时距离比更大。∎

**数值核验.** `scripts/T3/T3_stiffness_fd.py` Part C：
- $\lambda=1$、$r_0=1$、$F_{\max}=1$ 时 `r_bound=1.324718`。线性区只在 $z\le$ `-0.406`（$R_0=1$）、`2.594`（$R_0=8$）、`5.594`（$R_0=64$）内成立。
- 顶层 $Z=3,5,8,10$（$N=64$、$1024$、$65536$、$1048576$）要求 $R_0\ge8,32,256,1024$，从而 `eps_max >= 0.8`、`12.8`、`819.2`、`1.311e+04`（$c^2w_0=0.1$，$\mu=8$，$r=1$）。$Z=3$ 时已超过 $\varepsilon_{\rm prov}$。
- 算术：`eps_prov / 0.0125 = 39.1684`，`eps_prov / 0.0166 = 29.4943`，`eps_prov / 14.83 = 0.033014`。

`scripts/T3/T3_referee_checks.py` Part F：`eps_prov/eps = 39.1684`，`distance ratio s_opt/s_-(eps) = 60.3921`（$\varepsilon=0.0125$）。

**对 v2.0 的修改建议.** §7 第二条改为："方案 5A 使 Slot-1 小波项恒为零，并去掉 F29 的三个机制；在此前提下，静态平衡点满足 $\max\|\phi^{\rm mem}\|\le r_{\rm bound}$，过阻尼流在浪涌后有限时间内回落。该界与层级无关；若要求各层都在线性工作区，则 $\varepsilon^{\max}\ge c^2w_0Nr_*^2/\mu$，与规模无关性冲突，所以高层 `mem` 处于饱和区。按 $\varepsilon_{\rm prov}/\varepsilon^{\max}$ 计，标定值下锁定裕度为 $39.17\times$。"`14.83×–29.49×` 若保留，须注明裕度定义与它们来自哪个未饱和实验。

### 3.4 刚度的精确含义与副作用

**命题 3.13（对齐平衡点处的精确刚度）**【v2.0 原陈述有误，已更正】 设 $E=\frac{c^2w}{2}|\Psi_R(x_i)-U\Psi_R(x_j)|^2$，并取对齐平衡点 $x_i=Ux_j$，$|x_j|=r$，$s^2=R^2+r^2$。
(a) 单端 Hessian 为 $\nabla^2_{x_i}E=c^2w\,D\Psi_R(x_i)^2$，即 Gauss–Newton 近似在此处精确。其特征值为
$$k_{\rm ang}=c^2w\frac{R^2}{R^2+r^2}\ \ (d-1\ \text{重，切向}),\qquad k_{\rm rad}=c^2w\frac{R^6}{(R^2+r^2)^3}\ \ (\text{径向}).$$
(b) 关于 $(x_i,x_j)$ 的双端 Hessian 特征值为 $\{0\ (d\ \text{重}),\ 2k_{\rm ang}\ (d-1\ \text{重}),\ 2k_{\rm rad}\}$。
(c) 在半径 $r$ 的球面上转动 $x_i$，角刚度为 $\frac{d^2E}{d\theta^2}=k_{\rm ang}r^2$。$U$ 侧 Hessian 为 $\operatorname{Hess}_UE[UA,UA]=c^2w|A\Psi_R(x_j)|^2\le\frac{c^2w}{2}\psi_R(r)^2\|A\|_F^2$。
(d)（层级标度）当 $w=4^zw_0$、$R=2^{-z}R_0$ 时，
$$k_{\rm ang}(z)=\frac{c^2w_0R_0^2}{4^{-z}R_0^2+r^2},\qquad k_{\rm rad}(z)=16^{-z}\frac{c^2w_0R_0^6}{(4^{-z}R_0^2+r^2)^3}.$$
$k_{\rm ang}(z)$ 随 $z$ 单调增，趋于 $c^2w_0R_0^2/r^2$；它等于未饱和刚度 $c^2w(z)$ 乘以 $(1+4^zr^2/R_0^2)^{-1}$。$k_{\rm rad}$ 的公式与 v2.0 D.3(3) 一致，但 D.3(2)(3) 漏写了 $c^2$。"精确 $16^{-z}$ 衰减"只在 $4^{-z}R_0^2\ll r^2$ 时作为渐近率成立。$r\ll R_z$ 时 $k_{\rm rad}\approx c^2w(z)$，反而随 $z$ 增长。各向异性为 $k_{\rm ang}/k_{\rm rad}=(1+4^zr^2/R_0^2)^2$。
(e)（"完整保留方向与和乐"的确切含义）由引理 3.2(e)，每项零能集 $\{x_i=Ux_j\}$ 与未饱和形式相同，所以平衡构型、方向与和乐约束完全保留。改变的只是刚度，其动力学后果见 (f)。
(f)（副作用，按 v2.0 §2.2 的标度律）v2.0 §2.2 取 $w_\parallel,w_\perp\propto4^z$，$m(z)=4^z\tau_0^2e^{2\alpha_\tau z}$，$\gamma(z)=4^z\gamma_0e^{-\alpha_\gamma z}$；未饱和时各层的耦合动力学因此只差 $e^{\pm\alpha z}$ 因子（体积匹配）。饱和后有以下几点。
- 第一（切向）：Higgs 与各向同性 $A_i$ 在真空球面上不提供切向刚度，方向与和乐自由度只由耦合项约束。欠阻尼频率之比为 $\omega^{\rm sat}_{\rm ang}/\omega^{\rm unsat}_{\rm ang}=(1+4^zr^2/R_0^2)^{-1/2}$，过阻尼弛豫率之比为 $(1+4^zr^2/R_0^2)^{-1}$；$4^zr^2\gg R_0^2$ 时分别约为 $2^{-z}R_0/r$ 与 $4^{-z}R_0^2/r^2$。所以高层 `mem` 的方向对齐与和乐传输按层级变慢，切向的体积匹配被破坏。D.3(2) 的"$O(1)$ 切向刚度"只在绝对意义上成立；相对于按 $4^z$ 增长的质量与阻尼，它是 $O(4^{-z})$。
- 第二（径向）：若只看耦合项，径向频率 $\sqrt{k_{\rm rad}/m}$ 在 $r\gg R_z$ 时约按 $8^{-z}e^{-\alpha_\tau z}$ 衰减；但这不是实际的径向弛豫率，因为每个节点还有 Higgs 径向刚度 $2\lambda r_*^2$（$\alpha$ 并入 $r_*$ 后）。所有节点幅度一起变化的共模不受耦合项约束，饱和与否都只由 Higgs 决定。相邻节点的幅度差由耦合项约束：未饱和时为 $O(c^2w(z))\propto4^z$，饱和后为 $O(k_{\rm rad})$，与 Higgs 项之比趋于零。所以相邻节点的幅度彼此解耦，幅度信息不经耦合项传输；幅度差的弛豫只剩 Higgs，频率约为 $\sqrt{2\lambda r_*^2/m(z)}$。若 $\lambda$ 不随层级标度（v2.0 §2.2 没有给出 $\lambda$ 的标度），它按 $2^{-z}e^{-\alpha_\tau z}$ 衰减；未饱和时高层由 $\propto4^z$ 的耦合项主导，幅度差的频率趋于与层级无关的常数（$\alpha_\tau=0$）。
- 第三：读出对幅度的灵敏度 $\psi_R'=R^3/s^3\to0$，幅度编码的信息在高层不可读。
- 第四：Hessian 条件数按 $(1+4^zr^2/R_0^2)^2$ 恶化。
- 第五：离开平衡点时 Gauss–Newton 近似不精确。

**证明.** (a) $\nabla^2_x\frac12|\Psi(x)-c|^2=D\Psi^TD\Psi+\sum_m(\Psi(x)-c)_m\nabla^2\Psi_m$，在零残差处第二项为零。再用引理 3.2(c)。
(b) 残差的 Jacobian 为 $[D_i,\,-UD_j]$。由等变性 $D_i=UD_jU^T$，所以 Jacobian 等于 $UD_jB$，其中 $B=[U^T,\,-I]$ 且 $BB^T=2I$。于是 $J^TJ=B^TD_j^2B$，其非零特征值为 $2D_j^2$ 的特征值，零空间为 $d$ 维。
(c) 切向速度 $r\,Uf$（$f\perp\hat x_j$）与 (a) 结合即得角刚度。$U$ 侧：沿 $Ue^{tA}$ 求二阶导，在 $a=Ub$ 处得 $c^2w|Ab|^2$；再用 $\|A\|_{\rm op}^2\le\frac12\|A\|_F^2$。
(d) 代入。$k_{\rm rad}(z+1)/k_{\rm rad}(z)=\frac1{16}\big(\frac{4^{-z}R_0^2+r^2}{4^{-z-1}R_0^2+r^2}\big)^3$，仅当 $r^2\gg4^{-z}R_0^2$ 时趋于 $1/16$。
(e) 见引理 3.2(e)。
(f) 由 (d)，$k_{\rm ang}/(c^2w)=R^2/(R^2+r^2)=(1+4^zr^2/R_0^2)^{-1}$。欠阻尼频率为 $\sqrt{k/m}$，过阻尼弛豫率为 $k/\gamma$，而 $m$、$\gamma$ 与饱和无关，比值即得。$\frac{\lambda}{4}(|\phi|^2-1)^2+\frac{\alpha}{2}|\phi|^2$ 在 $|\phi|=r_*$ 处的 Hessian 为 $2\lambda\phi\phi^T$：切向为 $0$，径向为 $2\lambda r_*^2$。$\sqrt{k_{\rm rad}/m}\propto\sqrt{16^{-z}/(4^ze^{2\alpha_\tau z})}=8^{-z}e^{-\alpha_\tau z}$。共模：对齐平衡点处同时缩放两端，由等变性 $\Psi(sUx_j)-U\Psi(sx_j)=0$，残差保持为零；未饱和时单端 Hessian 为 $c^2wI$，故幅度差的耦合刚度为 $O(c^2w)$。$\sqrt{2\lambda r_*^2/m(z)}\propto2^{-z}e^{-\alpha_\tau z}$。其余各点由 (d) 与命题 3.15(a) 直接得到。∎

**数值核验.** `scripts/T3/T3_stiffness_fd.py` 的输出如下。
- Part A：150 组（$d=3,4,8$，$z=0..4$，$R_0\in\{1,2\}$，$r\in[0.1,5]$）有限差分 Hessian 与闭式的最大相对误差为 `4.870e-08`；与 Gauss–Newton $c^2wD\Psi^2$ 的误差为 `3.988e-08`；双端 Hessian 为 `4.983e-08`；角刚度为 `8.347e-10`；$U$ 侧 Hessian 为 `4.231e-10`。离开平衡点的例子中，`|FD Hessian - GN| / |GN| = 0.330`。v2.0 的 `1.59e-8` 与本章的 $\sim5\times10^{-8}$ 量级一致；具体数值依赖步长与样本，无法逐位复现。
- Part B（$w_0=0.1$，$R_0=1$，$c^2=1$，$r=1$）：$k_{\rm rad}(z)$ 在 $z=0..6$ 为 `1.250000e-02, 3.200000e-03, 3.256666e-04, 2.330451e-05, 1.508136e-06, 9.508858e-08, 5.956101e-09`，相邻比值依次为 3.906、9.826、13.974、15.453、15.860、15.965，逐渐趋于 16。$k_{\rm ang}$ 从 `5.000000e-02` 增至 `9.997559e-02`，极限为 $0.1$。$r=0.1$ 时 $k_{\rm rad}$ 先增后减：`9.705901e-02, 3.555985e-01, 1.025052e+00, 1.450937e+00, 5.674008e-01, ...`。取 v2.0 §2.2 的 $m(z)$ 且 $\tau_0=1$、$\alpha_\tau=0$（即 $m=4^z$），只计耦合项时，$r=1$ 的径向频率从 `1.1180e-01` 降到 `1.2059e-06`。

`scripts/T3/T3_referee_checks.py` Part F（$c^2=1$，$w_0=0.1$，$R_0=r=1$，$\tau_0=1$，$\lambda=r_*=1$）：$z=0..6$ 的切向频率比 $\omega^{\rm sat}_{\rm ang}/\omega^{\rm unsat}_{\rm ang}$ 为 `7.0711e-01`、`4.4721e-01`、`2.4254e-01`、`1.2403e-01`、`6.2378e-02`、`3.1235e-02`、`1.5623e-02`，$\alpha_\tau=0$ 与 $0.2$ 两组相同。$\alpha_\tau=0$ 时未饱和切向频率各层都是 `3.1623e-01`，饱和后从 `2.2361e-01` 降到 `4.9405e-03`。耦合径向刚度从 `1.250e-02` 降到 `5.956e-09`，而 Higgs 径向刚度恒为 `2.0`。

**对 v2.0 的修改建议.** D.3(2)(3) 改为："在对齐平衡点 $\phi_i=U\phi_j$、$\|\phi_j\|=r$ 处，单端 Hessian 为 $c^2w(z)D\Psi^2$（Gauss–Newton 精确），切向特征值 $k_{\rm ang}(z)=c^2w_0R_0^2/(4^{-z}R_0^2+r^2)\uparrow c^2w_0R_0^2/r^2$，径向特征值 $k_{\rm rad}(z)=16^{-z}c^2w_0R_0^6/(4^{-z}R_0^2+r^2)^3$，后者只在 $r\gg R_z$ 时按 $16^{-z}$ 衰减。零能集与和乐约束与未饱和形式相同，但刚度只有未饱和时的 $(1+4^zr^2/R_0^2)^{-1}$ 倍。在 §2.2 的体积匹配标度下，高层 `mem` 的切向（方向与和乐）动力学因此变慢：欠阻尼频率乘以 $(1+4^zr^2/R_0^2)^{-1/2}$，过阻尼弛豫率乘以 $(1+4^zr^2/R_0^2)^{-1}$。径向方面，幅度共模只由 Higgs 约束；饱和使相邻节点幅度差的耦合刚度消失，幅度彼此解耦，幅度差的弛豫只剩 Higgs 刚度 $2\lambda r_*^2$，$\lambda$ 不随层级标度时其频率按 $2^{-z}e^{-\alpha_\tau z}$ 衰减。"

### 3.5 平坦模零挫败与共同半径

**命题 3.14（平坦模零挫败当且仅当每项两端同半径）**【已证明】 称构型为平坦的，若所涉链接为纯规范 $U_{ij}=g_ig_j^T$，物质为 $x_i=g_i\bar x$，其中 $g_i\in\mathrm{SO}(d)$，$\bar x\in\mathbb R^d$。
(a) 若每一项两端用同一半径，则一切平坦构型的饱和耦合能量为零。5A 下的 Slot-1 项本来就是零。
(b) 若某一项两端半径 $R_a\ne R_b$，则在每个 $\bar x\ne0$ 的平坦构型上，该项等于 $\frac{\kappa}{2}\big(\psi_{R_a}(|\bar x|)-\psi_{R_b}(|\bar x|)\big)^2>0$。$|\bar x|\to\infty$ 时它趋于 $\frac\kappa2(R_a-R_b)^2$。所以"每项同半径"是全体平坦模零挫败的充要条件。
(c) 半径不唯一。$R_{z_c}$ 与 $R_{z_P}$ 都给出零挫败。按 (3.2) 取 $R_{z_c}$ 时，在 $w_{\perp,0}=w_0$ 下垂直预算与水平预算相等；取 $R_{z_P}$ 时，垂直预算是水平预算的 $\tfrac14$（推论 3.4）。v2.0 的措辞"$R_{z_c}$ 统一作用于父子节点以保平坦模零挫败"中，真正起作用的是"统一"。
(d) 半径不同还会破坏命题 3.10 的径向符号。另外，若各层 Higgs/质量项的极小半径不同（$r_{0,i}^2=1-\alpha^{\rm mem}(z_i)/\lambda_i$ 依赖层级），平坦模不再同时极小化所有项；全能量零挫败还需要真空半径与层级无关。

**证明.** (a) 由引理 3.2(a)：$\Psi_R(g_i\bar x)-g_ig_j^T\Psi_R(g_j\bar x)=g_i(\Psi_R(\bar x)-\Psi_R(\bar x))=0$。
(b) 同理，残差为 $g_i(\Psi_{R_a}(\bar x)-\Psi_{R_b}(\bar x))$，范数为 $|\psi_{R_a}(|\bar x|)-\psi_{R_b}(|\bar x|)|$。由引理 3.2(b)，$\psi_R(t)$ 在 $t>0$ 时对 $R$ 严格递增，所以这个范数为正；当 $t\to\infty$ 时 $\psi_R(t)\to R$。
(c) 见推论 3.4。
(d) 对较大范数的节点取 $R_i<R_j$，即可使 $\psi_{R_i}(|x_i|)<\psi_{R_j}(|x_j|)$；数值例见下。∎

**数值核验.** `scripts/T3/T3_flatmode.py` 的输出如下。
- Part B，三层玩具中的随机纯规范平坦构型，$|\bar x|=0.1,0.5,1,3,30$：
  - 共用 $R_{z_c}$：能量为 `4.78e-33`、…、`2.96e-31`；
  - 共用 $R_{z_P}$：能量 $\le$ `2.11e-31`；
  - 父用 $R_{z_P}$、子用 $R_{z_c}$：能量为 `2.339053e-05`、`2.052668e-02`、`8.755003e-02`、`2.136267e-01`、`2.495874e-01`，趋于 $\sum\frac\kappa2(R_P-R_c)^2=0.25$。
- Part C，单对父子，子节点位于真空 $|x_c|=1$，对父节点求下确界：
  - 同半径 $(0.5,0.5)$、$(1,1)$：$\le$ `4.3e-17`。
  - 父 0.5、子 1.0：`8.578644e-03`（$\lambda=0$）、`1.348765e-02`（$\lambda=1$）。$\lambda=0$ 时即 $0.2(0.7071-0.5)^2$，因为子节点像落在父节点值域之外。
  - 父 1.0、子 0.5：$\lambda=0$ 时 `1.785318e-17`，但 $\lambda=1$ 时 `1.316397e-02`，此时 Higgs 把父节点钉在 $|p|\approx1$。
  - 父 0.25、子 1.0：`4.178933e-02`、`4.316352e-02`。

**对 v2.0 的修改建议.** §3.1 第 3 条中的括注改为："（每个胞腔项的父子两端必须使用同一半径，这是平坦模零挫败的充要条件；取 $R_{z_c}$ 时，在 $w_{\perp,0}=w_0$ 下垂直预算与水平预算相同）"。

### 3.6 为什么 $\Psi$ 只用于 `mem`

**命题 3.15（`comp`：条件数放大与非凸性）**【已证明】 设 $E=\sum_{\{i,j\}}\frac\kappa2|\Psi_R(x_i)-\Psi_R(x_j)|^2$（$U=I$），图 Laplace 矩阵为 $L$。
(a) 在平坦构型 $x_i=r e$ 处，$\nabla^2E=L\otimes\kappa D\Psi_R(re)^2$，所以当 $d\ge2$、图连通时，非零部分的条件数等于 $\operatorname{cond}(L)\,(1+r^2/R^2)^2$，其中 $\operatorname{cond}(L)$ 为最大特征值与第二小特征值之比；$d=1$ 时没有切向，条件数就是 $\operatorname{cond}(L)$。
(b) $f(x)=\frac12\psi_R(x)^2$ 满足 $f''(x)=R^4(R^2-3x^2)/(R^2+x^2)^3$。它在 $|x|>R/\sqrt3$ 时为负，最小值 $-\tfrac14$ 在 $x=R$ 处取得，与 $R$ 无关。因此饱和对能量在径向上非凸。

**证明.** (a) 由命题 3.13(a) 的同一计算，并用 Kronecker 积的谱：$D\Psi^2$ 的特征值之比为 $(s^2/R^2)^2$。(b) 直接求导。∎

**数值核验.** `scripts/T3/T3_psi_only_mem.py` Part A 在 $4\times4$ 开网格上计算，$\operatorname{cond}(L)=$ `11.6569`。$r/R=0.5,1,2,4$ 时条件数为 `18.2138`、`46.6274`、`291.4214`、`3368.8309`，与预测逐位相同。$r/R=2$ 处 Kronecker Hessian 的有限差分误差为 `5.12e-09`。$f''$ 的最小值为 `-0.250000`，在 `x = 1.0000` 处取得，变号点为 `0.577350`。点对能量 $\frac12(\psi(x)-\psi(y))^2$ 在 $(2,0.3)$ 处的 Hessian 特征值为 `[-0.062005  1.217505]`。

**命题 3.16（`sig`：三阶互调与幅度压缩）**【已证明】 由引理 3.2(d)，$\Psi_R(x)=x-\frac{|x|^2}{2R^2}x+O(|x|^5/R^4)$。对沿固定方向的双音输入 $a(\cos\omega_1t+\cos\omega_2t)$，静态映射在 $2\omega_1-\omega_2$ 处产生幅度 $\frac38a^3/R^2+O(a^5/R^4)$ 的三阶互调，与基波之比为 $\frac38(a/R)^2+O(a^4/R^4)$。$\Psi_R$ 是奇映射，展开中没有二次项，所以 $\omega_1\pm\omega_2$ 处没有二阶互调。因此饱和链的叠加原理以 $(a/R)^2$ 的相对量级失效，大幅度时还伴随幅度压缩。

**证明.** 记 $\theta_k=\omega_kt$。$(\cos\theta_1+\cos\theta_2)^3$ 中 $\cos(2\theta_1-\theta_2)$ 的系数为 $\frac34$，乘以三次项系数 $-\frac1{2R^2}$，得幅度 $\frac38a^3/R^2$（符号为负）。奇映射的展开只含奇次项，所以没有二阶互调。∎

**数值核验.** `scripts/T3/T3_psi_only_mem.py` Part B 的输出如下。
- 静态映射：$a=0.01$ 时互调幅度为 `3.7488e-07`，理论值 `3.7500e-07`；$a=0.05$ 时为 `4.6512e-05`，理论值 `4.6875e-05`。
- 6 节点阻尼链（$\gamma=0.3$），在末端节点测量：
  - 驱动 0.002：线性链 `IMD3/fundamental = 4.07e-16`，饱和链（$R=1$）为 `1.18e-05`，约 $6.2\,(A_{\rm out}/R)^2$；
  - 驱动 0.01：`5.18e-16` 对 `2.91e-04`；
  - 驱动 0.05：线性链输出 `3.4414e-02`，饱和链被压缩到 `6.9328e-03`，互调比达 `4.60e-01`。

**命题 3.17（$\Phi_{\rm MH}$：硬检索不变，软检索退化）**【已证明】 设检索后验为 $p_\mu\propto\exp(\beta k_\mu^Tq)$，$|k_\mu|\le k_{\max}$，并把查询换成 $\Psi_R(q)=\rho q$，其中 $\rho=R/\sqrt{R^2+|q|^2}\in(0,1)$。
(a) $\arg\max_\mu k_\mu^T\Psi_R(q)=\arg\max_\mu k_\mu^Tq$，所以单步硬检索（Top-1）完全不变。
(b) 饱和后的后验等于未饱和后验在逆温度 $\beta\rho$ 下的值。由于 $|\Psi_R(q)|<R$，有 $p_{\mu^*}\le1/\big(1+(M-1)e^{-2\beta Rk_{\max}}\big)$。重构 $\sum_\mu p_\mu v_\mu$ 随之退化。
(c) 若键也饱和，logit 间隙严格小于 $2\beta R^2$，与幅值无关。

**证明.** (a) $\rho>0$。(b) $(k_\nu-k_\mu)^T\Psi_R(q)\ge-2k_{\max}R$。(c) $|\Psi\cdot\Psi|<R^2$。∎

由 (a)，v2.0 §7 的"误串饱和 $\Psi_{R_3}$ 则 Top-1 暴跌至 `0.2282`"不可能指单步 argmax 检索在查询饱和下的结果。与 (b) 相容的一种读法是：`0.999993/0.2282` 指正确记忆的后验质量 $p_{\mu^*}$（软命中率），而不是 argmax 命中率。本章玩具中 $R=0.125$（$R_0=1$ 时即 $R_3$）下平均 $p^*$ 为 `0.039366`（$\beta=12$）与 `0.088257`（$\beta=20$），方向一致，具体数值依赖 $\beta$、$M$、噪声与键分布。它也可能来自迭代检索、键或值也饱和、或另一种命中定义。在作者给出协议之前，`0.999993/0.2282` 与 `8.43e-6/0.8252` 无法复现。"$\Phi_{\rm MH}$ 不施 $\Psi$"的结论仍然成立，依据是 (b) 与 (c)。

**数值核验.** `scripts/T3/T3_psi_only_mem.py` Part C（$M=100$，$d=16$，单位键与单位值，查询为键加 $0.05$ 噪声，每键 5 次）：
- 全部设置下 `argmax Top-1 = 1.0000`。
- $\beta=12$ 时，平均后验 $p^*$ 从 `0.975358`（无饱和）降到 `0.121986`（$R=0.25$）与 `0.039366`（$R=0.125$）；重构误差从 `2.699e-02` 升到 `8.847e-01` 与 `9.665e-01`。$\beta=20$ 时从 `0.998948` 降到 `0.381083` 与 `0.088257`。后验上界在全部情形成立（`True`）。
- 键与查询都饱和时，幅值 $A=1,10,100$ 下 logit 间隙为 `2.2093`、`4.3748`、`4.4181`，均小于 $2\beta R^2=24$；未饱和时为 `4.419`、`441.9`、`4.419e+04`。

**对 v2.0 的修改建议（命题 3.15–3.17 合并）.** D.3 推论改为："$\Psi$ 只用于 `mem`。用于 `comp` 时，Hessian 条件数在幅值 $r$ 处乘以 $(1+r^2/R^2)^2$，且 $|\phi|>R/\sqrt3$ 时径向非凸；用于 `sig` 时，产生相对量级 $\frac38(A/R)^2$ 的三阶互调，并伴随幅度压缩；用于 $\Phi_{\rm MH}$ 查询时，argmax 检索不变，但有效逆温度降为 $\beta R/\sqrt{R^2+\|q\|^2}$，软后验与重构退化。"§7 中的 Top-1 与重构数值须附检索协议与命中定义，否则删去。

### 3.7 v2.0 数值与表述逐项核对

**命题 3.18（与本章相关的 v2.0 陈述）**【v2.0 原陈述有误，已更正】 逐项结果如下，依据为本章各命题与脚本输出。

| v2.0 位置 | 原陈述 | 核对结果 | 依据 |
| :--- | :--- | :--- | :--- |
| §3.1-2，D.3(1) | $\varepsilon^{\max}(z)=c^2(4^zw_0)(2^{-z}R_0)^2/\mu\equiv c^2w_0R_0^2/\mu$ | 正确，为严格上确界；须单次计边、$w\le4^zw_0$ | 定理 3.3、推论 3.4 |
| D.3(1) | 与 $N$、初速度、瞬态尖峰无关 | 正确：界逐点成立 | 定理 3.5 |
| D.3(1) | 标定 `0.0125 << 0.4896` | 算术相容；若所用 $\mu_{\rm disc}$ 即 §4.2 证书中的 $8.0$，则 $c^2w_0R_0^2=0.1$，三者未分别给出；裕度 $\varepsilon_{\rm prov}/\varepsilon^{\max}=39.17\times$ | 推论 3.4、命题 3.12 |
| D.3(1) | $100\times$ 浪涌"死锁 $d_F=0.0088$" | 应为：从晶体点出发时对一切 $t$ 有 $d_F\le s_-(0.0125)=0.00884$，可逼近；玩具中 $\le0.00852$ | 定理 3.5 |
| D.3(1) | 无饱和"逃逸至 $d_F=2.2214$" | $2.2214=\pi/\sqrt2$ 是晶体点间最小距离；玩具中受力矩的 48 条链接有 44 条换点，跳跃距离 2.2214–4.9673 | 定理 3.5 数值 |
| §2.1、§2.2 | 头数翻倍 $K_{z+1}=2K_z$；`mem` 链接 $K_m$ 个头 | 5A 下 `mem` 的头记账未定义；若翻倍出的头即 Slot-1，5A 后能追溯到底层的 `mem` 状态头数不再翻倍 | 定义 3.7(iv)、命题 3.8(d)(v) |
| §3.1-3 | $R_{z_c}$ 统一施于父子以保零挫败 | 共同半径是充要条件；$R_{z_c}$ 不唯一 | 命题 3.14 |
| §3.1-3 | 5A 精确代数跟踪、残差恒零 | 按定义成立；动力学 Slot-1 只在平衡点为零 | 命题 3.9 |
| §3.1-3 | 残差 `9.31e-17` 对 `0.2633` | 前者处于舍入水平（按定义求值，或须说明求解器）；后者与本章 0.18–0.24 同量级，依赖实例 | 命题 3.9 |
| §3.1-3 | 保留线性工作区 $\ell_\infty$ 极大值原理 | 平衡点成立；过阻尼流保持 $r_{\rm bound}$ 球不变，浪涌后有限时间回落；与幅值无关；欠阻尼不成立 | 命题 3.10 |
| §3.1-3、§3.2、§7 | $\Psi$ 统一施于父子；Langevin 采样保 Gibbs 测度 | 若不用 5A，父层 Slot-1 为自由变量（$\lambda_1=\alpha_1=0$）且按读法 S 饱和，Gibbs 测度不可归一；读法 U 或 5A 下无此问题 | 命题 3.8(f) |
| D.3(2) | $k_{\rm ang}=w(z)R_z^2/(R_z^2+r^2)\to w_0R_0^2/r^2$，完整保留方向与和乐传输 | 为切向 Hessian 特征值（缺 $c^2$）；极限在饱和区；零能集保留，但高层切向动力学按 $(1+4^zr^2/R_0^2)^{-1/2}$ 变慢 | 命题 3.13 |
| D.3(3) | 精确 $16^{-z}$ 径向衰减，有限差分误差 `1.59e-8` | 公式正确（缺 $c^2$）；$16^{-z}$ 仅为渐近率；幅度差的弛豫只剩 Higgs，相邻幅度解耦；有限差分误差量级相符 | 命题 3.13 |
| D.3 推论 | 禁用于 `comp`/`sig`/$\Phi_{\rm MH}$ | 成立；$\Phi_{\rm MH}$ 的 argmax 不受影响 | 命题 3.15–3.17 |
| §7 | 5A 维持线性读出工作区 $\|\phi\|\lesssim R_z$ | 不成立：与规模无关性冲突 | 命题 3.12 |
| §7 | `14.83×–29.49×` 安全裕度 | 按 $\varepsilon_{\rm prov}/\varepsilon$ 对应 $\varepsilon\approx0.033$、$0.0166$，高于饱和上限；来源与定义待补 | 命题 3.12 |
| §7 | Top-1 `0.999993→0.2282`，重构 `8.43e-6→0.8252` | 协议缺失；单步 argmax 下 Top-1 不变；可能指后验质量 | 命题 3.17 |
| IF5 | 与 $N$ 无关的绝对锁定 | 在 (L1)–(L5) 下成立 | 定理 3.5 |
| IF5 | 常规工作区零小波过冲 | 小波残差按定义为零；范数不过冲只在平衡点与过阻尼流（初值在球内）成立 | 命题 3.9–3.10 |
| IF5 | 绝不污染海马体总线 | 若指 $\Phi_{\rm MH}$ 不施 $\Psi$：按构造成立。若指浪涌不进入端口：未证明，因为 $E_{\rm mc}$ 对 `comp` 的力与 $\|\phi^{\rm mem}\|$ 成正比 | 见下 |
| v1.1 Thm 5.14(iv) | 无条件锁定免疫（经极大值原理） | 锁定改由饱和直接得到；极大值原理只在 5A 下、平衡点与过阻尼时成立；未饱和变体须初值在球内且预算随 $Z$ 增长 | 定理 3.5、命题 3.10 |

最后一项 IF5 的说明如下。对 v1.1 (5.7)，$\nabla_{\phi^{\rm comp}_i}E_{\rm mc}=-\gamma_{\rm mc}\operatorname{diag}(1-\tanh^2\phi^{\rm comp}_i)W_{\rm mc}^T\phi^{\rm mem}_i$。当 $\phi^{\rm comp}_i\approx0$ 时，它的范数可达 $\gamma_{\rm mc}\|W^T_{\rm mc}\phi^{\rm mem}_i\|$，随浪涌幅度线性增长。若要求 `mem` 浪涌不进入海马体端口，可在 $E_{\rm mc}$ 中把 $\phi^{\rm mem}$ 换成 $\Psi_{R_0}(\phi^{\rm mem})$，这样该力不超过 $\gamma_{\rm mc}\|W_{\rm mc}\|_{\rm op}R_0$；`mem` 一侧所受的力仍不超过 $F_{\max}$（$D\Psi\preceq I$），命题 3.10 不受影响。

### 3.8 替换文本

**(1) v2.0 §3.1 第 2 条 `mem` 子条目.** "**`mem` 专属全向标度饱和势**：$\Psi_R(\phi):=R\phi/\sqrt{R^2+\|\phi\|_2^2}$，$R_z:=2^{-z}R_0$，
$E^{\parallel,\rm sat,mem}_s=\frac{c^2}{2}\sum_{e=\{i,j\}\in\mathcal E_\parallel(z)}w^{\rm mem}_{ij}(z)\|\Psi_{R_z}(\phi^{\rm mem}_i)-U^{\rm mem}_{ij}\Psi_{R_z}(\phi^{\rm mem}_j)\|_2^2$。
每条无序边只计一次，$w^{\rm mem}_{ij}(z)=4^z(w_{\min}+\Delta w\,\sigma(q_{ij}))\le4^zw_0$。多头时对整个向量施 $\Psi$（或逐头施加，须声明）。$\Psi_R$ 是 $O(d)$ 等变的光滑双射 $\mathbb R^d\to B(0,R)$，零能集 $\{\phi_i=U_{ij}\phi_j\}$ 与未饱和形式相同。"

**(2) v2.0 §3.1 第 3 条 `mem` 子条目.** "**`mem` 垂直 RG 胞腔**：Slot-0 项为 $\frac{c^2}{2}\frac{w_\perp(z_P)}{4}\sum_c\|\Psi_{R_{z_c}}(\phi^{(0)}_P)-U^{(0)}_{P,c}\Psi_{R_{z_c}}(\phi_c)\|^2$，$w_\perp(z)=4^zw_{\perp,0}$（§2.2）。每项父子两端必须共用同一半径，这是平坦模零挫败的充要条件。**方案 5A**：$\phi^{(1),\rm mem}_P$ 不作为状态变量（$\lambda_1=\alpha_1=J_1=w^{(1)}_{\rm par}=0$，无祖父连边），其值由输出映射 $y_P=\frac14\sum_c\epsilon_cU^{(1)}_{P,c}\Psi_{R_{z_c}}(\phi_c)$ 给出，$|y_P|<R_{z_c}$。小波项按定义恒为零，对子节点与 $U^{(1)}$ 不施力，也不施力矩；代价是 $U^{(1)}$ 不能经由能量写入或学习，Slot-1 信息不向上传递。5A 也避免了 Gibbs 测度在 Slot-1 方向不可归一：若让父层 Slot-1 作为 $\lambda_1=\alpha_1=0$ 的自由变量并按 $\Psi$ 饱和，该方向的 Gibbs 积分发散。`mem` 的头记账须另行说明：若 MH-FatRG 翻倍出的头即 Slot-1，5A 后能追溯到底层的 `mem` 状态头数不再翻倍。在 5A、同半径、$\Psi$ 与 Higgs 作用于同一向量块、边界力 $\le F_{\max}$ 下，静态平衡点满足 $\max_i\|\phi^{\rm mem}_i\|\le r_{\rm bound}$；过阻尼流保持该球不变，并在与浪涌幅度无关的有限时间内回到其任意邻域；欠阻尼不保证。该界与层级无关，不提供线性工作区。"

**(3) v2.0 D.3 全文.** "**架构铁律 D.3（全向饱和 $\Psi_{2^{-z}R_0}$：力矩天花板、刚度与 `mem` 专用）**
1. **尺度不变力矩天花板**：每条 `mem` 头链接 $e$ 所受耦合力矩严格小于 $\sum_t\bar\kappa_tR_t^2/\sqrt2$，求和遍历含 $e$ 的饱和对项，$\bar\kappa_t$ 为该项耦合系数的上界（水平项 $c^2\,4^zw_0$，垂直 Slot-0 项 $c^2w_\perp(z_P)/4$），$R_t$ 为该项半径；5A 下 Slot-1 项恒为零，不计。水平链接 $\varepsilon^{\max}_{\rm mem}=c^2w_0R_0^2/\mu_{\rm disc}$；垂直 Slot-0 链接为 $c^2w_{\perp,0}R_0^2/\mu_{\rm disc}$；5A 下 Slot-1 链接为 $0$。它们都与 $z$、$N$、物质幅值、初速度和瞬态尖峰无关。在 $\beta^{\rm mem}=\mu^{\rm mem}_U=0$、单次计边、$U$ 按确定性梯度流演化（无噪声、无离散写入跳变）、初值在 $s_{\rm opt}$ 内等条件下，$\varepsilon<\varepsilon_{\rm prov}=0.4896$ 蕴含对一切时刻保锁，且 $\limsup d_F\le s_-(\varepsilon)$；从晶体点出发时对一切 $t$ 有 $d_F\le s_-(\varepsilon)$。标定值 $0.0125$（$\mu_{\rm disc}=8.0$ 时即 $c^2w_0R_0^2=0.1$）下 $s_-=0.00884$，此界可被逼近。修订稿第 3 章的三层玩具（`scripts/T3/T3_pyramid_surge.py`）中，水平 $z=1$ 与垂直 $z=0\leftrightarrow1$ 的 $100\times$ 浪涌下 $\max d_F\le0.00852$；去掉饱和后，受耦合力矩的 48 条链接中有 44 条跳到别的晶体点（另 24 条是 5A 下不受力矩的 Slot-1 链接），跳跃距离不小于 $\pi/\sqrt2=2.2214$。离散测地 Euler 下，$\eta_U\Delta t\,\mu_{\rm disc}\le\hat h_{\max}(\varepsilon)$ 是保锁的充分条件，$\hat h_{\max}(0.0125)=0.6099$。
2. **切向刚度**：在对齐平衡点处，单端 Hessian 为 $c^2wD\Psi^2$，切向特征值 $k_{\rm ang}(z)=c^2w_0R_0^2/(4^{-z}R_0^2+r^2)\uparrow c^2w_0R_0^2/r^2$，角刚度为 $k_{\rm ang}r^2$。零能集与和乐约束不变，但刚度只有未饱和时的 $(1+4^zr^2/R_0^2)^{-1}$ 倍；在 §2.2 的体积匹配标度下，高层切向动力学的欠阻尼频率乘以 $(1+4^zr^2/R_0^2)^{-1/2}$，过阻尼弛豫率乘以 $(1+4^zr^2/R_0^2)^{-1}$。
3. **径向刚度**：$k_{\rm rad}(z)=16^{-z}c^2w_0R_0^6/(4^{-z}R_0^2+r^2)^3$，只在 $r\gg R_z$ 时按 $16^{-z}$ 衰减；各向异性为 $(1+4^zr^2/R_0^2)^2$。饱和使相邻节点幅度差的耦合刚度消失，幅度彼此解耦；幅度差的弛豫只剩 Higgs 刚度 $2\lambda r_*^2$（须写明 $\lambda$ 的层级标度）。
**推论**：$\Psi$ 只用于 `mem`。用于 `comp` 时条件数乘以 $(1+r^2/R^2)^2$，且径向非凸；用于 `sig` 时产生 $\frac38(A/R)^2$ 量级的三阶互调；用于 $\Phi_{\rm MH}$ 时 argmax 不变，但软检索退化。"

**(4) v2.0 §7 双护盾三条.** "- 全向标度饱和 $\Psi_{2^{-z}R_0}$ 使每条 `mem` 链接（水平与垂直 Slot-0）的力矩上限与 $N$、$z$、物质幅值无关，锁定不再依赖离散极大值原理。
- 方案 5A 把 Slot-1 从状态中消去，小波项恒为零，并去掉 F29 的三个机制；静态平衡点满足 $\max\|\phi^{\rm mem}\|\le r_{\rm bound}$，过阻尼流在浪涌后有限时间内回落。该界与层级无关，高层 `mem` 处于饱和区，不在线性工作区。按 $\varepsilon_{\rm prov}/\varepsilon^{\max}$ 计，标定值下锁定裕度为 $39.17\times$。
- 海马体查询总线 $\Phi_{\rm MH}$ 不施 $\Psi$：查询饱和不改变 argmax 检索，但会把有效逆温度降为 $\beta R/\sqrt{R^2+\|q\|^2}$，使软后验与重构显著退化（检索协议、命中定义与数值另附）。"

**(5) v2.0 §9 IF5 行.** "| **IF5 (5A+$\Psi$)** | S5 读出 | `mem` 水平与垂直 Slot-0 两端同半径施 $\Psi$；Slot-1 按 5A 消去；$\Psi$ 与 Higgs 作用于同一向量块；$\beta^{\rm mem}=\mu^{\rm mem}_U=0$；每条链接的预算 $\sum_t\bar\kappa_tR_t^2/\mu_{\rm disc}<\varepsilon_{\rm prov}$（D.3(1)）；$\Phi_{\rm MH}$ 不施 $\Psi$ | 与 $N$、浪涌无关的锁定，$\limsup d_F\le s_-(\varepsilon^{\max})$（标定值 $0.00884$）；平衡点 $\max\|\phi^{\rm mem}\|\le r_{\rm bound}$，过阻尼流保持该界并在浪涌后回落 | 预算超限，或离散步长超过充分条件 $\hat h_{\max}$（保守）时拒发；`mem`→`comp` 方向的 $E_{\rm mc}$ 力与 $\|\phi^{\rm mem}\|$ 成正比，若要求浪涌不进入海马体端口，须在 $E_{\rm mc}$ 中使用 $\Psi(\phi^{\rm mem})$ |"

**(6) v1.1 Thm 5.14(iv).** "(iv)（`mem` 锁定，更正版）设 `mem` 的水平与垂直 Slot-0 耦合为两端同半径的饱和形式，Slot-1 按方案 5A 消去，$\beta^{\rm mem}=\mu^{\rm mem}_U=0$，$E_{\rm mc}$ 不含 $U^{\rm mem}$，`mem` 链接只受 $E^{\rm mem}_{\rm disc}$ 与上述耦合项的力矩（学习阶段施加的 nudge 力矩须计入预算），且按确定性黎曼梯度流演化（$U$ 上无噪声、无离散写入跳变；离散测地 Euler 实现另须命题 3.6 的步长充分条件），每条链接 $e$ 的预算 $\varepsilon_e=\sum_t\bar\kappa_tR_t^2/\mu_{\rm disc}<\varepsilon_{\rm prov}$（对含 $e$ 的饱和对项求和，$\bar\kappa_t$ 为耦合系数上界，$R_t$ 为该项半径）。则对任意（有限或对抗性的）海马体库 $\mathcal M_{\rm hipp}$、任意 $E_{\rm mc}$ 强度、任意外驱与初速度，初值在 $s_{\rm opt}$ 内的每条 `mem` 链接对一切 $t\ge0$ 保持锁定，且 $\limsup d_F\le s_-(\varepsilon_e)$；从晶体点出发时对一切 $t$ 有 $d_F\le s_-(\varepsilon_e)$。此结论不经由极大值原理。另外，在同样条件下，若 $\Psi$ 与 Higgs 作用于同一向量块，且作用于 `mem` 物质的其余力不超过 $F_{\max}$，则静态平衡点满足 $\max_i\|\phi^{\rm mem}_i\|\le r_{\rm bound}$，过阻尼梯度流保持该集合不变，并在有限时间内回到其任意邻域。若 Slot-1 父节点带质量、带粗层连边或作为上层胞腔的子场（F29），或者动力学为欠阻尼，此范数界可以不成立（有数值反例）。
(iv′)（未饱和变体）若 `mem` 耦合不饱和，但 Slot-1 仍按 5A 消去、物质动力学为过阻尼且初值满足 $\max_i\|\phi^{\rm mem}_i\|\le r_{\rm bound}$，则该界对一切 $t$ 成立，每条链接所受力矩不超过 $\sum_t\bar\kappa_tr_{\rm bound}^2/\sqrt2$；于是 $\sum_t\bar\kappa_tr_{\rm bound}^2/\mu_{\rm disc}<\varepsilon_{\rm prov}$ 时保锁（命题 3.10(e)）。这是 v1.1 原条件 $c^2w_{\max}r_{\rm bound}^2/\mu<\frac12$ 的更正形式：阈值 $\frac12$ 换成可证的 $\varepsilon_{\rm prov}$，并对链接所在各项求和。由于 $\bar\kappa_t\propto4^z$，该预算随顶层 $Z$ 增长，与规模有关；浪涌与欠阻尼不在其适用范围内。"

### 3.9 脚本与复现

全部脚本单进程运行，命令为 `OMP_NUM_THREADS=1 python3 -I scripts/T3/<file>.py`，可在任意工作目录下运行，只向标准输出打印；导入 `T3lib.py` 时不写字节码缓存。单线程运行时间：`T3_pyramid_surge.py` 约 6 分钟（也可按 `A B` 与 `C D` 分两次运行，各约 3 分钟，各变体的输出行与整体运行相同），`T3_5A_maxprinciple.py` 约 3.5 分钟，`T3_torque_bound.py` 约 2.5 分钟，`T3_referee_checks.py` 约 2 分钟，其余均不超过 1 分钟。
- `scripts/T3/T3lib.py`：公共函数，包括 $\Psi_R$ 及其逆与导数、skew、Haar 抽样、测地指数、$d_F$、$\operatorname{grad}E_{\rm disc}$、最近晶体点、$\Gamma$、$s_\pm$ 与常数 $\varepsilon_{\rm prov}$、$s_{\rm opt}$。
- `scripts/T3/T3_torque_bound.py`：定理 3.3、推论 3.4，包括恒等式、随机与对抗最大化、各层预算、Slot-1 两种读法、多头与双计。
- `scripts/T3/T3_adversary_discrete.py`：定理 3.5 的尖锐性（反馈对手，饱和与未饱和）与命题 3.6 的步长界（径向对手）。
- `scripts/T3/T3_pyramid_surge.py`：三层金字塔在 $100\times$ 浪涌与随机强外力下的变体 A–D。
- `scripts/T3/T3_5A_maxprinciple.py`：命题 3.8–3.10，包括 5A 零力与零力矩、$dL/dt$、双父节点残差、动力学 Slot-1、饱和极大值原理与过阻尼不变性。
- `scripts/T3/T3_stiffness_fd.py`：命题 3.12–3.13，包括有限差分 Hessian、层级标度与 v2.0 常数算术。
- `scripts/T3/T3_flatmode.py`：引理 3.2、命题 3.14，包括等变性、平坦模能量、Higgs 下的挫败与径向符号。
- `scripts/T3/T3_psi_only_mem.py`：命题 3.15–3.17，包括条件数、非凸性、双音互调与检索。
- `scripts/T3/T3_referee_checks.py`：独立核验，自带常数，不导入 `T3lib.py`。包括命题 3.6 的 $\hat h_{\max}$ 重算与贪心对手；命题 3.10 的非共线对抗搜索（含 Newton 精修）、浪涌后的回落与比较界；F29 机制 1 的父层质量玩具（未饱和与两种饱和读法，含 Hessian 验证）；按 v2.0 §2.2 标度律的副作用算术与裕度定义。
- `scripts/T3/T3_referee2_checks.py`：第二轮独立核验，自带常数，不导入 `T3lib.py`，约 1 分钟。Part A：金字塔脚本在变体 A、D 中不触发子步的严格界（命题 3.6 与引理 2.10(e)）；Part B：F29 机制 2 单独作用（$\alpha_1=0$）时的 Toy B 违例，含 Newton 精修与 Hessian；Part C：命题 3.8(f) 的 Gibbs 截断积分。
