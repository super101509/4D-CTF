## 第 6 章 学习与统计：可归一化 Gibbs 测度、SLCV-RB 与 IR-Coarse RB 的严格陈述、反模糊与自由能非负性

本章处理评审意见 H37、G34、G35、A07、F28 所涉及的学习与统计理论，对应 v1.1 Thm 5.15、Thm 6.2、Thm 6.3、Thm 6.10、Thm 6.12 及附录 C.2、C.9、C.10，并逐条核查 v2.0 §3.1–§3.2（统一能量与动力学）、§7（$\mathcal F_{\mathrm{CH}}$、$\Phi_{\mathrm{MH}}$ 与防模糊世界模型）、§8（五轨学习表）与 §10.2 第 5 项。与 v1.1/v2.0 相比，本章新增以下内容。（i）Gibbs 测度可归一化的可检验条件，包括 $\lambda^{(1)}=0$ 小波槽的层级约束引理、门控 logit 方向的三种修复，以及在控制收敛条件下严格成立的 score–协方差恒等式。（ii）平坦 Higgs 真空 Hessian 的精确分块、含第一 Betti 数的核维数公式、$b_1>0$ 时对 v1.1 R2 的修正（线性响应可能无解，nudged 平衡可能失稳）、不同边界与顶层读法下的 $b_1$，以及由钉扎面积决定的谱隙上下界，其中包括全底面钉扎下与尺寸无关的显式下界及其对 v1.1 Thm 6.3 nudging 窗口的推论。（iii）SLCV-RB 与 IR-Coarse RB 的形式化定义、使"严格零偏、方差不增"成立的确切假设（方差界只要求副本的边缘分布正确，不要求可交换）、方差比较的样本预算约定，以及部分对称化、同批配对、相关 MCMC 批、闭式高斯粗积分四类失效机制。（iv）带显式浓缩界的反模糊命题，以及"锐利不等于校准"的更正。（v）$\mathcal F_{\mathrm{CH}}$ 的逐项符号核查与显式修正常数。（vi）回声 PO-EP 的单值矩阵相似恒等式、局部（而非全局）稳定性及其严格反例，以及系统依赖的 $C_{\mathrm{PO}}/Q$ 律。凡 v2.0 未作规定而结论依赖读法之处（小波槽胞腔项中子节点向量的含义、金字塔顶层与边界条件、哪些 2-胞腔带 Wilson 项、方差比较的样本预算），本章列出所检验的各种读法，并指明哪些结论随读法而变。全部数值核验脚本位于 `scripts/T6/`，以 `OMP_NUM_THREADS=1 python3 -I <脚本>` 单进程运行（在 3 GB 虚拟内存上限下每个不超过约 2 分钟），只向标准输出打印。

**本章约定.** $T>0$ 为采样温度；$H=K(v)+E(\phi,q,U)$；链路切空间取 v1.1 (6.2) 的双不变度量 $\langle U\Omega_1,U\Omega_2\rangle=\mathrm{tr}(\Omega_1^T\Omega_2)$，与第 1 章定义 1.3 的 $\varepsilon$-容许力矩条件 $\|\mathrm{grad}_UE_s\|_F\le\varepsilon\mu_{\mathrm{disc}}/\sqrt2$ 使用的 Frobenius 归一化相同。"Hessian 二次型"指 $\mathrm{Hess}[\delta x,\delta x]$；$\sigma$ 为 logistic 函数；$\binom n2=n(n-1)/2$。定义、引理、命题、定理、推论共用一个编号序列。$Z$ 有三种用法，由上下文区分：配分函数（$Z$、$Z(\theta)$、$Z_R$、$Z_{\mathrm{sat}}$、$Z_k(T)$）；金字塔最高层号（层 $z=0,\dots,Z$，$L=2^Z$，与 v2.0 §2.1 一致；见引理 6.3 及其数值核验、§6.2 的钉扎与 $b_1$ 结果）；§6.3 中的 $Z_m$、$Z,Z'$ 是 U 统计量的批变量。

### 6.1 Gibbs 测度的可归一化、平稳性与 score–协方差恒等式（H37）

v1.1 Thm 6.10 与 C.9 断言：$p_\theta=Z(\theta)^{-1}e^{-H/T}$ 关于 $\mathrm{Leb}(\phi,v,q)\times\mathrm{Haar}(U)$ 是含 $dq=-\eta_q\nabla_qE\,dt+\sqrt{2T\eta_q}\,dW_q$ 的 Langevin 方程的平稳律，并据此推出 score–协方差梯度 (6.22)。v2.0 §3.2 保留了 $\dot q_e=-\eta_q\nabla_{q_e}E$，而 §7 的防模糊 Langevin 与 §8 的 SLCV-RB、IR-Coarse RB 都以归一化的 Gibbs 律为前提，所以这个问题在 v2.0 中依然存在。

**定义 6.1（状态空间与参考测度）.** 状态为
$$x=(\phi,v,q,U)\in\mathcal X:=\mathbb R^{n_\phi}\times\mathbb R^{n_\phi}\times\mathbb R^{|\mathcal E_{\mathrm{comp}}|}\times\textstyle\prod_e\mathrm{SO}(d_e),$$
参考测度为 $\mu_{\mathrm{ref}}=\mathrm{Leb}\otimes\mathrm{Haar}$，配分函数为 $Z:=\int e^{-H/T}\,d\mu_{\mathrm{ref}}$。按 v2.0 §3.1 第 2、7 项与 v1.1 (3.4)(3.10)，门控 logit 只经由 $w_e=w_{\min}+\Delta w\,\sigma(q_e)$ 与二元 KL 项 $\mu_wD_{\mathrm{KL}}(\sigma(q_e)\,\|\,\sigma(q_e^{\mathrm{base}}))$ 进入 $E$。

**命题 6.2（门控方向不可归一化）**【已证明】 在定义 6.1 下，对任意固定的 $(\phi,U)$ 和任意边 $e$，函数 $q_e\mapsto E$ 有界，并在 $q_e\to\pm\infty$ 时趋于有限极限，因此 $Z=\infty$，$e^{-H/T}$ 只是一个 $\sigma$-有限不变测度。冻结 $(\phi,U)$ 时，一维 $q_e$ 扩散的速度测度 $e^{-E/T}dq_e$ 质量无穷，故不存在不变概率分布（一维扩散的标准结论，文献待核）。

**证明.** 由 $\sigma(q)\in(0,1)$ 得 $w_e\in(w_{\min},w_{\min}+\Delta w)$；二元 KL 满足 $0\le D_{\mathrm{KL}}(p\|p_0)\le\max\{\ln p_0^{-1},\ln(1-p_0)^{-1}\}$。于是存在与 $q_e$ 无关的 $E^{\max}(\phi,U)<\infty$ 使 $E\le E^{\max}$，从而 $\int_{\mathbb R}e^{-E/T}dq_e\ge\int_{\mathbb R}e^{-E^{\max}/T}dq_e=\infty$，由 Tonelli 定理 $Z=\infty$。梯度 $\nabla_{q_e}E=\sigma'(q_e)\,[c^2\Delta w\,S_e/2+\mu_w(q_e-q_e^{\mathrm{base}})]$（v1.1 Prop. 3.20(3)，$S_e=\|\phi_i-U_e\phi_j\|^2$）因 $\sigma'(q)\le e^{-|q|}$ 而指数衰减，远处的 $q$ 只做近似无漂移的扩散。∎

**引理 6.3（$\lambda^{(1)}=0$ 小波槽的层级约束）**【已证明】 设第 $z_P\ge1$ 层的每个父节点 $P$ 带槽 1 向量 $y_P\in\mathbb R^d$，相关能量为
$$E_P^{(1)}=\frac{c^2w_P}{2}\|y_P-m_P\|^2+\frac12y_P^TA_P^{(1)}y_P,\qquad m_P=\frac14\sum_{c\in\mathrm{ch}(P)}\epsilon_cU_{P,c}^{(1)}x_c,$$
其中 $U_{P,c}^{(1)}$ 为正交变换（v1.1 中为逐头的 $\mathrm{SO}(d_h)$ 块对角阵），$w_P\ge w_\perp^{\min}>0$。v2.0 §3.1 第 3 项没有说明 $x_c$ 是子节点的哪个向量，本引理处理三种读法：（R-a）$x_c=\phi_c^{(0)}$，即子节点的槽 0 场；（R-b）$z_c\ge1$ 时 $x_c=y_c$（子节点自身的槽 1 向量），$z_c=0$ 时 $x_c$ 为底层场；（R-c）$x_c$ 是子节点的完整场，即 $z_c\ge1$ 时 $x_c=\phi_c^{(0)}\oplus y_c$，$z_c=0$ 时为底层场。（R-c）是 v1.1 Thm 3.7 头数加倍（$K_{z+1}=2K_z$）下的读法：父节点的 $2K_z$ 个头分成槽 0 与槽 1 各 $K_z$ 个，(3.16) 中的 $\phi_c$ 是子节点的全部 $K_z$ 个头，所以 $y_P$ 与 $x_c$ 同维（此时把 $\mathbb R^d$ 换成相应维数，下面的论证只用到 $U$ 保范）。记 $r_P=y_P-m_P$，$R=\sum_P\|r_P\|^2$，$S^{(1)}=\sum_P\|y_P\|^2$，$S_0$ 为底层场的平方和，$X$ 为全部以子节点身份出现的槽 0 场（底层站点即底层场）的平方和，$a_-:=\min\{0,\min_P\lambda_{\min}(A_P^{(1)})\}$。

- （i）（R-a）$S^{(1)}\le2R+\frac12X$；（R-b）$S^{(1)}\le4R+S_0$；（R-c）$S^{(1)}\le4R+X$。
- （ii）（R-a）若 $\eta_P:=c^2w_P+\lambda_{\min}(A_P^{(1)})>0$，则 $E_P^{(1)}\ge\frac{\eta_P}{4}\|y_P\|^2-\frac{(c^2w_P)^2}{\eta_P}\|m_P\|^2$；若某个 $P$ 有 $\eta_P<0$，固定其余变量时 $E$ 沿 $y_P$ 无下界。（R-b）$\sum_PE_P^{(1)}\ge\frac{c^2w_\perp^{\min}+4a_-}{8}S^{(1)}-\frac{c^2w_\perp^{\min}}{8}S_0$；（R-c）同式，$S_0$ 换成 $X$。
- （iii）（R-b）（R-c）中的常数 4 不可改进：存在构型使 $S^{(1)}/(4R+S_0)=Z/(Z+1)$（$Z$ 为最高层号；(R-c) 中该构型的 $X=S_0$）。

**证明.**（i）由 $\|Ux\|=\|x\|$ 与 Jensen 不等式，$\|m_P\|^2\le\frac14\sum_c\|x_c\|^2$，故 $\|y_P\|^2\le2\|r_P\|^2+2\|m_P\|^2\le2\|r_P\|^2+\frac12\sum_c\|x_c\|^2$。（R-a）下四叉树中每个槽 0 场至多是一个父节点的子节点，对 $P$ 求和即得。（R-b）下记 $S_z$ 为第 $z$ 层槽 1 向量的平方和（$z=0$ 时为底层场），对第 $z$ 层求和得 $S_z\le2R_z+\frac12S_{z-1}$；对 $z=1,\dots,Z$ 求和得 $\sum_{z\ge1}S_z\le2R+\frac12S_0+\frac12\sum_{z\ge1}S_z$，移项即得。（R-c）下记 $X_z$ 为第 $z$ 层槽 0 场的平方和（$X_0=S_0$），$S'_z$ 为第 $z$ 层槽 1 向量的平方和（$S'_0:=0$）；子节点完整场的平方和为 $X_{z-1}+S'_{z-1}$，故 $S'_z\le2R_z+\frac12(X_{z-1}+S'_{z-1})$，对 $z=1,\dots,Z$ 求和得 $S^{(1)}\le2R+\frac12X+\frac12S^{(1)}$，移项即得。（ii）（R-a）$E_P^{(1)}\ge\frac{\eta_P}{2}\|y_P\|^2-c^2w_P\|y_P\|\|m_P\|$，再用 $c^2w_P\|y\|\|m\|\le\frac{\eta_P}{4}\|y\|^2+\frac{(c^2w_P)^2}{\eta_P}\|m\|^2$；若 $\eta_P<0$，取 $y_P=su$（$u$ 为 $c^2w_PI+A_P^{(1)}$ 的负特征方向），$E$ 关于 $s$ 是首项系数为负的二次函数。（R-b）$\sum_PE_P^{(1)}\ge\frac{c^2w_\perp^{\min}}{2}R+\frac{a_-}{2}S^{(1)}$，再代入 (i) 给出的 $R\ge(S^{(1)}-S_0)/4$；（R-c）相同，用 $R\ge(S^{(1)}-X)/4$。（iii）取全部底层场为单位向量，在每个父节点选取 $U_{P,c}^{(1)}$ 使四个 $\epsilon_cU_{P,c}^{(1)}x_c$ 相等（Jensen 取等号），并令 $y_P=2m_P$。于是逐层有 $S_z=S_{z-1}$、$R_z=\frac14S_{z-1}$，故 $S^{(1)}=ZS_0$、$4R+S_0=(Z+1)S_0$。(R-c) 中再令 $z\ge1$ 的槽 0 场为零，则子节点完整场的范数等于其槽 1 向量的范数，逐层关系相同，且 $X=S_0$。∎

**定理 6.4（可归一化与平稳性）**【v2.0 原陈述有误，已更正】 设以下条件成立。

- （N1）$M_i\succ0$。
- （N2）门控 logit 采用以下三者之一：（a）约束先验 $E_q^{\mathrm{prior}}=\sum_e\frac{\kappa_q}{2}(q_e-q_e^{\mathrm{base}})^2$，$\kappa_q>0$；（b）采样相冻结门控（$\eta_q=0$，$q$ 是参数而非随机状态）；（c）紧化门控：以 $p_e=\sigma(q_e)\in(0,1)$ 为状态、$\mathrm{Leb}(dp_e)$ 为参考测度，等价于在 $q$ 坐标中把势能换成 $E-T\sum_e\ln\sigma'(q_e)$（附加项不小于 $T|q_e|$）。
- （N3）物质场强制性：`comp` 站点 $\lambda^{\mathrm{comp}}>0$，且 $E_{\mathrm{cell}}^{(3)}$ 只作用于带四次项的分量（若它作用于 $\lambda^{(1)}=0$ 的槽 1 分量，三次项不受约束，$E$ 无下界）；`mem` 端口站点 $\lambda^{\mathrm{mem}}>0$ 或 $\alpha^{\mathrm{mem}}>0$（支配线性 $E_{\mathrm{mc}}$）；其余站点 $\lambda_i>0$ 或 $A_i\succ0$。特别地 `sig` 的 $\lambda^{\mathrm{sig}}=0$ 要求 $\alpha^{\mathrm{sig}}>0$；饱和应变 $E_s^{\parallel,\mathrm{sat,mem}}$ 有界，不提供约束（饱和力矩天花板见第 3 章）。
- （N4）$\lambda^{(1)}=0$ 的小波槽由 RG 胞腔项 $\frac{c^2}{2}w_\perp\|\phi_P^{(1)}-\frac14\sum_c\epsilon_cU_{P,c}^{(1)}\phi_c\|^2$ 约束（$w_\perp\ge w_\perp^{\min}>0$，$\phi_P^{(1)}$ 本身不经过 $\Psi$），且槽 1 的二次项 $A^{(1)}\succeq0$（v2.0 没有给出槽 1 的 $A$，$A^{(1)}=0$ 满足此条件）。若允许 $\lambda_{\min}(A^{(1)})<0$，则改为要求引理 6.3(ii) 的系数为正，即读法 (R-a) 下每个 $\eta_P>0$、读法 (R-b)(R-c) 下 $c^2w_\perp^{\min}+4a_->0$，并要求被引用的子节点场（R-a）、底层场（R-b）或槽 0 场与底层场（R-c）带四次项（v1.1 Thm 3.7 的槽 0 带 Higgs 势）。`mem` 方案 5A 的槽按"从属变量"处理，即由代数跟踪式定义，不是独立随机自由度。

则（i）$Z<\infty$；（ii）若再设 $E\in C^2$，$U$ 的噪声是度量 (6.2) 下 $\mathrm{SO}(d)$ 上的布朗运动，$U$ 的漂移取同一度量下的黎曼梯度，则 $\mathcal L^*e^{-H/T}=0$，过程不爆炸，并且 $\pi:=Z^{-1}e^{-H/T}\mu_{\mathrm{ref}}$ 是不变概率测度。唯一性与遍历性还需要亚椭圆性与不可约性，本章不主张。

**证明.**（i）由（N3），四次 Higgs 项支配 $E_{\mathrm{cell}}^{(3)}$ 的三次项与 $E_{\mathrm{mc}}$ 的线性项（见定理 6.24 的逐站点界）；$E_{\mathrm{anchor}}$ 在每条边–头上有下界 $-\frac{\mu_Ud_c}{2}\ln(c_U+1)$；其余各项非负。小波槽用引理 6.3。$A^{(1)}\succeq0$ 时，对任意 $\theta\in(0,1]$ 有 $\sum_PE_P^{(1)}\ge\theta\frac{c^2w_\perp^{\min}}{2}R$，由引理 6.3(i)，它不小于 $\theta\frac{c^2w_\perp^{\min}}{4}S^{(1)}-\theta\frac{c^2w_\perp^{\min}}{8}X$（R-a）、$\theta\frac{c^2w_\perp^{\min}}{8}(S^{(1)}-S_0)$（R-b）或 $\theta\frac{c^2w_\perp^{\min}}{8}(S^{(1)}-X)$（R-c）；取 $\theta$ 足够小，负项被 (N3) 的四次项或正质量项吸收（四叉树中每个子站点只有一个父节点）。$\lambda_{\min}(A^{(1)})<0$ 时用引理 6.3(ii)：负项 $-\frac{(c^2w_P)^2}{\eta_P}\|m_P\|^2\ge-\frac{(c^2w_P)^2}{4\eta_P}\sum_c\|x_c\|^2$ 、$-\frac{c^2w_\perp^{\min}}{8}S_0$ 或 $-\frac{c^2w_\perp^{\min}}{8}X$ 是二次的，被相应场的四次项吸收。合起来存在 $c>0$、$C<\infty$ 使 $E\ge c\|\phi\|^2+E_q^{\mathrm{prior}}-C$（$\|\phi\|^2$ 含槽 1 分量；情形 (b) 中 $q$ 不是状态，情形 (c) 中 $p$ 位于有界区间）。于是 $Z\le e^{C/T}\cdot(\text{Gauss 积分})\cdot\mathrm{Haar}(\prod\mathrm{SO})<\infty$。（ii）$\mathcal L^*e^{-H/T}=0$ 的代数部分与 v1.1 C.9 Part 1 相同：$\mathrm{tr}(M^{-1}G)=0$（$M$ 对称、$G$ 反对称），$v^TG^Tv=0$，Ornstein–Uhlenbeck 部分在 $\Gamma$ 对称时相消；$U$ 部分用双不变度量下 Haar 测度等于黎曼体积。取 $H$ 为 Lyapunov 函数，有
$$\mathcal LH=T\,\mathrm{tr}(\Gamma M^{-1})-v^T\Gamma v+\eta_q\big(T\Delta_qE-\|\nabla_qE\|^2\big)+\eta_U\big(T\Delta_UE-\|\mathrm{grad}_UE\|^2\big)\le a+bH,$$
因为 $|\Delta_qE|$ 与 $|\Delta_UE|$ 都不超过 $C(1+\|\phi\|^2)$（情形 (c) 中附加项的 $q$-二阶导数 $2T\sigma'(q)$ 有界），而 $H\ge c\|\phi\|^2-C$。由 Khasminskii 判据过程不爆炸；再由 Echeverría–Weiss 定理（鞅问题框架下的标准结果，文献待核），满足 $\int\mathcal Lf\,d\pi=0$（对一切 $f\in C_c^\infty$）的 $\pi$ 是不变测度。∎

**定理 6.5（score–协方差恒等式）**【已证明】 设 $\theta\mapsto E_\theta(x)$ 在 $\theta_0$ 的邻域 $N$ 内为 $C^1$，记 $G_0(x)=\sup_{\theta\in N}e^{-E_\theta(x)/T}$、$G_1(x)=\sup_{\theta\in N}|\partial_\theta E_\theta(x)|$，并设 $\int G_0(1+G_1)(1+|\mathcal L|)\,d\mu'_{\mathrm{ref}}<\infty$（$\mu'_{\mathrm{ref}}$ 为去掉 $v$ 后的参考测度）。则 $J(\theta)=\mathbb E_{p_\theta}[\mathcal L]$ 在 $\theta_0$ 处可微，且
$$\partial_\theta J=-\frac1T\,\mathrm{Cov}_{p_\theta}\big(\mathcal L,\partial_\theta E_\theta\big)\qquad(\text{若 }\mathcal L\text{ 显含 }\theta\text{，再加 }\mathbb E_{p_\theta}[\partial_\theta\mathcal L]).$$
在定理 6.4 的（N2a）（N3）（N4）下，若 $\partial_\theta E_\theta$（关于 $\theta\in N$ 一致地）与 $\mathcal L$ 至多多项式增长，且 $E_\theta\ge c\|(\phi,q)\|^2-C$ 对 $\theta\in N$ 一致成立，则上述可积条件成立。

**证明.** 对 $\theta\in N$ 有 $|\partial_\theta e^{-E_\theta/T}|\le T^{-1}G_1G_0$，由中值定理，差商同样被 $T^{-1}G_1G_0$ 控制。控制收敛定理允许在 $Z(\theta)=\int e^{-E_\theta/T}$ 与 $\int\mathcal Le^{-E_\theta/T}$ 中交换求导与积分，得 $\partial_\theta Z=-T^{-1}\int\partial_\theta E_\theta\,e^{-E_\theta/T}$ 等；对商求导即得。∎

**数值核验**（`scripts/T6/t6_h37_gibbs.py`；单边模型 $c^2=1$、$w_{\min}=0.1$、$\Delta w=1$、$S=0.5$、$\mu_w=2$、$q_0=0.3$、$T=0.7$）：

- $E(+\infty)=1.383710$，$E(-\infty)=1.733710$。$\kappa_q=0$ 时截断配分函数 $Z_R=\int_{-R}^Re^{-E/T}dq=4.4904,\ 24.5193,\ 224.8045,\ 2227.6568$（$R=10,10^2,10^3,10^4$），线性发散；$\kappa_q=0.05$ 时收敛到 $3.1373$，$\kappa_q=1$ 时为 $1.3888$。
- 过阻尼 Langevin（400 条链）：$\kappa_q=0$ 时 $\langle(q-q_0)^2\rangle=78.32,\ 407.45,\ 963.33,\ 2114.39$（$t=100,500,1000,2000$），$|q|>10$ 的比例由 $0.20$ 升到 $0.74$；$\kappa_q=0.05$ 时停留在 $5.6$–$6.7$，精确平稳值为 $6.0426$。
- 紧化门控：$\int_0^1e^{-E(p)/T}dp=0.511133$，与 $q$ 坐标下含 Jacobian 的积分一致；有效势在 $q=5,20,40$ 处为 $4.8151,\ 15.3837,\ 29.3837$，按 $T|q|$ 增长。
- 二维模型 $(\phi,q)$，$\theta=q^{\mathrm{base}}$：$\kappa_q=0.5$ 时有限差分 $\partial_\theta J=+0.20728687$，与 $-\mathrm{Cov}/T$ 之差为 $1.6\times10^{-10}$；$\kappa_q=0.05$ 时差为 $4.5\times10^{-10}$（差值由有限差分步长决定，末位随求和顺序变化）。
- $\kappa_q=0$ 时，截断盒 $|q|\le R$ 的极限是两个饱和门态的混合：$P_R(|q|<5)=0.6099,\ 0.1088,\ 0.0118$（$R=20,200,2000$），$J_R\to J_\infty=1.802566$，$\partial_\theta J_R\to+0.825894$（解析饱和门混合值）。有限 $q$ 的态权重趋于零，所谓"梯度"退化为饱和门混合的梯度。
- 其他候选方向：若对 `mem` 槽 $\phi_P^{(1)}$ 本身也施加 $\Psi_{R_z}$（"饱和"读法），球半径 $5,20,80,320$ 内的 $Z_{\mathrm{sat}}=2.59\times10^3,\ 6.61\times10^5,\ 1.69\times10^8,\ 4.33\times10^{10}$，按 $R^4$ 增长，不可归一化；未饱和读法下 $Z=19.3444$，等于 Gauss 值。$E_{\mathrm{cell}}^{(3)}$ 只配二次质量项时，沿射线 $t=1,3,10,30,100$ 取 $1.5,\ 12.5,\ 58.9,\ -1.7\times10^3,\ -1.06\times10^5$（无下界）；配四次 Higgs（$\lambda=4$）时为 $0,\ 191,\ 2.93\times10^4,\ 2.42\times10^6,\ 3\times10^8$。
- 槽 1 约束（`scripts/T6/t6_ref_coercivity.py`，$c^2w=1$）：读法 (R-a) 单胞腔、子节点有四次项时，$a=-0.5,-0.9,-0.99$ 均有下界，$a=-1.01,-1.5$ 时 $E(y_P=1000,\,x=0)=-5\times10^3,\ -2.5\times10^5$，阈值恰为 $-c^2w$。读法 (R-b) 满四叉树（底层质量 $\alpha_0=1$）的正定阈值为 $a^*(Z)=-0.800,\ -0.524,\ -0.421,\ -0.368,\ -0.338$（$Z=1,\dots,5$），与符号对齐模约化得到的链逐位一致；链在 $Z=10,20,40$ 时为 $-0.281,\ -0.260,\ -0.2527$，趋于 $-c^2w/4$（$\alpha_0=100$ 时由 $-0.9975$ 起同样趋于 $-0.25$），所以 (R-b) 的充分条件 $c^2w+4a>0$ 在深金字塔极限下是精确的。引理 6.3(i) 在 300 个随机三维构型（半数用 Jensen 取等号的旋转）上的最小比值 $(4R+S_0)/S^{(1)}$ 为 $1.3049$；引理 6.3(iii) 的构型给出 $2,\ 1.5,\ 1.3333,\ 1.25$（$Z=1,\dots,4$），即 $(Z+1)/Z$。读法 (R-c)（`scripts/T6/t6_ref_addenda.py` A 部分，含头数加倍）：300 个随机构型上 $(4R+X)/S^{(1)}$ 的最小值为 $1.4816$，引理 6.3(iii) 的构型同样给出 $(Z+1)/Z$（$Z=1,\dots,4$）。

**§8 中哪些规则采样 $q$.** 依赖 Gibbs 样本的是 §8 第二行（SLCV-RB）、第三行（IR-Coarse RB）以及 §7 的防模糊 Langevin；中心化 R-GEP、`WRITE` 与 PO-EP 是确定性的平衡/轨道方法，不涉及 $Z$。v2.0 没有说明 SLCV-RB 的采样状态是否包含 $q$；若沿用 v1.1 Thm 6.10 的 SDE（含 $dq$），命题 6.2 直接适用。

**对 v2.0 的修改建议.**

1. v2.0 §3.2 在"$\dot q_e=-\eta_q\nabla_{q_e}E$"之后补充："在温度 $T$ 的采样相中，门控 logit 或者冻结（$\eta_q=0$，作为学习参数），或者在 $E$ 中加入约束先验 $\sum_e\frac{\kappa_q}{2}(q_e-q_e^{\mathrm{base}})^2$（$\kappa_q>0$），或者以 $p_e=\sigma(q_e)$ 为状态变量并取 $\mathrm{Leb}(dp_e)$ 为参考测度；否则 $e^{-L/T}$ 关于 Leb×Haar 不可归一化。"v1.1 Thm 6.10 与 C.9 同步更正。
2. v2.0 §8 第二、三行注明："Gibbs 样本的随机状态为 $(\phi,v,U)$，门控冻结，或满足定理 6.4 的 (N2)。"
3. v2.0 §3.1 第 3 项注明："$\phi_P^{(1),\mathrm{mem}}$ 为从属变量，不参与 Gibbs 采样；须写明槽 1 胞腔项中的 $\phi_c$ 指子节点的哪个向量（槽 0 场、槽 1 向量，或按 v1.1 Thm 3.7 的头数加倍指完整场；三种读法的约束条件见引理 6.3）；槽 1 的二次项满足 $A^{(1)}\succeq0$，否则须满足引理 6.3 的系数条件；三体胞腔项只作用于带四次项的分量。"

### 6.2 平坦真空的 Hessian：规范谷曲率、核维数与钉扎（G34, G35）

本节考虑 `comp` 扇区单头单槽金字塔（每个站点一个场，即 v1.1 Def 3.1 的金字塔；多头与槽 1 见本节末的范围说明），$d=d_c\ge2$，Option A，$J=0$，$A_i=\alpha I$，$\lambda>\alpha$，门控冻结，基底取 $U^{\mathrm{base}}\equiv I$、$H_p^{\mathrm{base}}\equiv I$，并且不含 $E_{\mathrm{cell}}^{(3)}$ 与 $E_{\mathrm{mc}}$；这些条件保证平坦 Higgs 真空 $x^*=(\phi_i=r_0e_0,\ U_e=I)$（$r_0^2=1-\alpha/\lambda$）是临界点。由
$$\ln\det\Big((c_U+1)I+\tfrac12\Omega^2+O(\Omega^4)\Big)=d\ln(c_U+1)-\frac{\|\Omega\|_F^2}{2(c_U+1)}+O(\Omega^4),$$
锚定项的逐边曲率为 $\lambda_g:=\mu_U/(2(c_U+1))$。

**定义 6.6（平坦真空的 Hessian 二次型）.**
$$Q=\sum_i2\lambda r_0^2(e_0\!\cdot\!\delta\phi_i)^2+\sum_{e=(i,j)}c^2w_e\|\delta\phi_i-\delta\phi_j-r_0\Omega_ee_0\|^2+\sum_p\beta_p\Big\|\sum_{e\in\partial p}s_{p,e}\Omega_e\Big\|_F^2+\lambda_g\sum_e\|\Omega_e\|_F^2+\kappa\sum_{i\in S}\|\delta\phi_i\|^2,$$
最后一项是保留的表面帧 $(J_0,A_0)$ 在钉扎集 $S\subset\mathcal V_0$ 上的软钉扎（v1.1 Thm 6.2 R1）。

**定理 6.7（精确分块与维数无关性）**【已证明】 取正交基 $(e_0,\dots,e_{d-1})$，记破缺生成元分量 $\omega_e^a:=e_a^T\Omega_ee_0$（$a=1,\dots,d-1$），记稳定子分量 $\Omega_e^\perp$ 为 $\Omega_e$ 在 $e_0^\perp$ 上的限制（属于 $\mathfrak{so}(d-1)$）。则
$$Q=Q_{\mathrm{rad}}(\delta\phi^0)+\sum_{a=1}^{d-1}Q_{\tan}(\delta\phi^a,\omega^a)+Q_\perp(\Omega^\perp),$$
各块在度量 (6.2) 下相互正交，$Q_{\tan}$ 对每个 $a$ 是同一个二次型，$Q_\perp\ge\lambda_g\|\Omega^\perp\|^2$，且对恰当的 $\Omega^\perp=d\xi^\perp$（$\xi^\perp$ 为 $\mathfrak{so}(d-1)$-值 0-上链）取等号。因此 $\lambda_{\min}=\min(\lambda_{\mathrm{rad}},\lambda_{\tan},\lambda_\perp)$，$\lambda_{\mathrm{rad}}\ge2\lambda r_0^2$；$d\ge3$ 时 $\lambda_\perp=\lambda_g$（与钉扎无关），$\lambda_{\min}$ 与 $d$ 无关。$\lambda_g$ 是逐边锚定曲率，也是稳定子块的精确最小特征值，但不是全局谱的下界：$\lambda_{\tan}$ 由钉扎决定，可以任意小（定理 6.10）。

**证明.** 因 $e_0^T\Omega e_0=0$，应变残差的 $e_0$ 分量为 $\delta\phi_i^0-\delta\phi_j^0$，$e_a$ 分量为 $\delta\phi_i^a-\delta\phi_j^a-r_0\omega_e^a$，均与 $\Omega^\perp$ 无关。$\|\Omega\|_F^2=2\sum_a(\omega^a)^2+\|\Omega^\perp\|_F^2$；Wilson 项的线性化和乐 $\sum s_e\Omega_e$ 逐矩阵元同样分解；度量范数 $\|\delta\phi\|^2+\sum_e\|\Omega_e\|_F^2$ 也按同样的分量分解。各块系数与 $a$ 无关。$\Omega^\perp=d\xi^\perp$ 是闭的，Wilson 项为零，Rayleigh 商恰为 $\lambda_g$；钉扎项只含 $\delta\phi$，不进入 $Q_\perp$。∎

**定理 6.8（核维数，$\mu_U=0$）**【已证明】 设 $\mu_U=0$、$\kappa=0$、$\lambda r_0^2>0$、所有 $c^2w_e>0$、图连通，且 $\beta_p>0$ 于 2-复形 $K=(\mathcal V,\mathcal E,\mathcal P)$ 的每个 plaquette。则
$$\dim\ker\mathrm{Hess}\,E(x^*)=(V-1)\binom d2+(d-1)+b_1(K)\binom{d-1}2,\qquad b_1(K)=\dim H^1(K;\mathbb R).$$
v1.1 (6.5) 即 $b_1=0$ 的情形。

**证明.** $Q=0$ 当且仅当三件事同时成立：$e_0\cdot\delta\phi_i=0$；$\delta\phi_i-\delta\phi_j=r_0\Omega_ee_0$；每个 plaquette 上 $\sum s_e\Omega_e=0$，即 $\Omega$ 是取值于 $\mathfrak{so}(d)$ 的闭 1-上链。由 Hodge 分解 $\Omega=d\xi+h$，$h$ 调和，调和空间维数为 $b_1\binom d2$。第二个条件要求 $\Omega e_0$ 恰当；$(d\xi)e_0$ 恰当，而 $he_0$ 调和，所以需 $he_0=0$，即 $h\in\mathcal H^1\otimes\mathfrak{so}(d-1)$，维数 $b_1\binom{d-1}2$。恰当部分 $d\xi$ 的维数为 $(V-1)\binom d2$（连通图上 $\ker d$ 为常值）。给定 $\Omega$ 后，$\delta\phi$ 由差分方程确定到一个常向量 $c$，径向条件要求 $c\perp e_0$，贡献 $d-1$。∎

当 $\mu_U>0$ 时，这些额外模是纯 $\Omega^\perp$ 方向，Rayleigh 商恰为 $\lambda_g$，因而被抬升；无钉扎时只剩 $d-1$ 个整体转动零模。$\mu_U=0$ 时，它们对 v1.1 Thm 6.2 R2 的影响如下。R2 断言：$\mu_U=0$ 时，当且仅当 $\mathcal L$ 严格 $\mathcal G$-不变（据称由此 $\nabla\mathcal L(x^*)\perp\ker\mathrm{Hess}$），R-GEP 在商空间 $\mathcal M/\mathcal G$ 上精确；其证明（v1.1 C.2）使用商空间上 Hessian 正定。

**命题 6.9（$b_1>0$ 时对 v1.1 R2 的修正）**【已证明】 在定理 6.8 的设定下设 $d\ge3$、$b_1(K)>0$，记 $W:=\mathcal H^1(K)\otimes\mathfrak{so}(d-1)$（取值于稳定子代数的调和 1-上链，作为 $\delta\phi=0$ 的 $\Omega$ 方向），$\mathcal G=\prod_i\mathrm{SO}(d)$ 为规范群，作用为 $(\phi_i,U_e)\mapsto(g_i\phi_i,\,g_iU_eg_j^T)$。

- （i）$\ker\mathrm{Hess}\,E(x^*)=T_{x^*}(\mathcal G\cdot x^*)\oplus W$（正交直和），$\dim W=b_1\binom{d-1}2$。进而，对任意闭而不恰当的实值 1-上链 $\eta$ 与 $0\ne A\in\mathfrak{so}(d-1)$，曲线 $U_e(t)=\exp(t\eta(e)A)$、$\phi\equiv r_0e_0$ 上 $E$ 恒等于 $E(x^*)$，而沿某个圈 $\gamma$ 的和乐 $\exp(t(\oint_\gamma\eta)A)$ 对小 $t\ne0$ 不平凡，所以这些态与 $x^*$ 规范不等价。因此 $x^*$ 在商空间中不是孤立极小，商空间 Hessian 奇异，R2 的前提不成立（任意 $d\ge3$）。
- （ii）若 $\mathcal L\in C^1$ 是 $\mathcal G$-不变的，则 $\nabla\mathcal L(x^*)\perp T_{x^*}(\mathcal G\cdot x^*)$。$d\ge4$ 时还有 $\nabla\mathcal L(x^*)\perp W$，线性响应方程 $\mathrm{Hess}\,\delta x=-\nabla\mathcal L$ 有解，但解只确定到 $\ker\mathrm{Hess}$（含 $W$）。$d=3$ 时存在 $\mathcal G$-不变的 $\mathcal L$ 使 $\nabla\mathcal L(x^*)$ 在 $W$ 上的分量非零，例如 $\mathcal L=\langle\phi_0,\mathrm{vee}(\mathrm{skew}\,H_\gamma(0))\rangle$（$H_\gamma(0)$ 为以顶点 0 为基点、沿非可缩圈 $\gamma$ 的和乐，$\mathrm{vee}:\mathfrak{so}(3)\to\mathbb R^3$）；此时 $\nabla\mathcal L\notin\mathrm{range}(\mathrm{Hess})$，线性响应方程无解。以和乐的迹 $\mathrm{tr}\,H_\gamma$ 为自变量的损失在 $x^*$ 处梯度为零（$\mathrm{tr}\,\Omega=0$），不构成这样的例子，但见 (iv)。
- （iii）$\mu_U>0$ 时 $W$ 方向的曲率恰为 $\lambda_g$（定理 6.7），退化消失；$b_1=0$ 时 $W=0$，R2 不受影响。
- （iv）（非线性层面，任意 $d\ge3$）设 $\gamma$ 为非可缩圈，$\mathcal L=\mathrm{tr}\,H_\gamma$（$\mathcal G$-不变）。则 $\nabla\mathcal L(x^*)=0$，(ii) 的正交条件与线性响应方程都平凡成立。但取 (i) 的曲线，其中 $\oint_\gamma\eta=1$、$A\in\mathfrak{so}(d-1)$ 为某个二维平面内的单位转动生成元（特征值 $\pm i$），沿该曲线 $E\equiv E(x^*)$ 而 $\mathcal L=d-2+2\cos t$。所以对每个 $\beta>0$，$x^*$ 是 $E+\beta\mathcal L$ 的临界点而不是局部极小（沿曲线的二阶导数为 $-2\beta$），即 nudged 相在 $x^*$ 处不稳定；$E+\beta\mathcal L$ 在这一平坦族上的最小值位于 $t=\pi$（和乐为稳定子中的 $\pi$ 转动），与 $\beta$ 无关。因此即使 $\nabla\mathcal L(x^*)\perp\ker\mathrm{Hess}$，R2 所需的"nudged 平衡由 $x^*$ 光滑延拓"在 $b_1>0$、$\mu_U=0$ 时对一切 $d\ge3$ 都可能失效。

**证明.**（i）由定理 6.8 的证明，$Q=0$ 的解空间是恰当部分（规范方向）与 $W$ 的直和；规范轨道切空间的维数为 $\dim\mathcal G-\dim\mathrm{Stab}=V\binom d2-\binom{d-1}2=(V-1)\binom d2+(d-1)$，与核公式的前两项之和相同，故核恰为二者的直和；正交性来自 Hodge 分解（调和上链与恰当上链正交）。沿曲线 $U_e(t)$：$A$ 与自身对易且 $\eta$ 闭，故每个 plaquette 的和乐为 $\exp\big(t(\sum_{e\in\partial p}s_{p,e}\eta(e))A\big)=I$；$Ae_0=0$ 使 $U_e(t)r_0e_0=r_0e_0$，应变为零；Higgs 项不变，故 $E$ 不变。和乐的共轭类是规范不变量，$\eta$ 不恰当时存在圈 $\gamma$ 使 $\oint_\gamma\eta\ne0$。（ii）对 $g$ 在单位元附近求导 $\mathcal L(g\cdot x^*)=\mathcal L(x^*)$，得第一句。$x^*$ 的稳定子为 $\mathrm{Stab}=\{g_i\equiv h,\ he_0=e_0\}\cong\mathrm{SO}(d-1)$，它固定 $x^*$，并以正交变换作用于切空间（度量 (6.2) 双不变），在 $W$ 上的作用为 $\eta\otimes A\mapsto\eta\otimes hAh^T$。对 $h\in\mathrm{Stab}$ 求导 $\mathcal L(h\cdot x)=\mathcal L(x)$，得 $\nabla\mathcal L(x^*)$ 是 Stab-不动向量；$W$ 是 Stab-不变子空间，其正交投影与群作用交换，所以 $\nabla\mathcal L$ 在 $W$ 上的投影属于 $\mathcal H^1\otimes\mathfrak{so}(d-1)^{\mathrm{Ad}\,\mathrm{SO}(d-1)}$。$d-1\ge3$ 时 $\mathfrak{so}(d-1)$ 半单，伴随表示没有非零不变向量；$d-1=2$ 时 $\mathrm{SO}(2)$ 交换，伴随作用平凡，没有限制。$d=3$ 的例子：规范变换下 $H_\gamma(0)\mapsto g_0H_\gamma(0)g_0^T$，$\mathrm{vee}(gSg^T)=g\,\mathrm{vee}(S)$（$g\in\mathrm{SO}(3)$），$\phi_0\mapsto g_0\phi_0$，故 $\mathcal L$ 不变；在未填充 4 点环上沿 $W$ 中的单位方向 $\Omega_e=A/2$（$A$ 为 $e_1e_2$ 平面中 Frobenius 范数为 1 的生成元）有 $H_\gamma=\exp(2tA)$，$\mathrm{vee}(2tA)=\pm\sqrt2\,t\,e_0$，方向导数为 $\pm\sqrt2\,r_0\ne0$。对称矩阵的值域是核的正交补，所以 $\nabla\mathcal L$ 有 $W$ 分量时线性方程无解。（iii）由定理 6.7、6.8。（iv）在 $U\equiv I$ 处 $H_\gamma$ 的一阶变分为 $\sum_{e\in\gamma}\pm\Omega_e$，其迹为零，且 $\mathcal L$ 不依赖 $\phi$，故 $\nabla\mathcal L(x^*)=0$。沿曲线各因子 $\exp(\pm t\eta(e)A)$ 两两交换，$H_\gamma=\exp(t(\oint_\gamma\eta)A)=\exp(tA)$ 是 $A$ 所在平面内角度为 $t$ 的转动，迹为 $d-2+2\cos t$；$E$ 沿曲线不变由 (i)。于是 $(E+\beta\mathcal L)(t)=E(x^*)+\beta(d-2+2\cos t)$。∎

**定理 6.10（钉扎决定谱隙）**【已证明】

- （a）上界。设 $\lambda_g$ 逐边相同。硬钉扎 $\delta\phi|_S=0$ 时，令 $\mu_1$ 为图 Laplace 算子在 $S$ 上取 Dirichlet 条件的最小特征值，则 $\lambda_{\min}\le\lambda_g\mu_1/(r_0^2/2+\mu_1)$；一端钉扎的 $V$ 点链 $\mu_1=2-2\cos\frac{\pi}{2V-1}$，故 $\lambda_{\min}=O(V^{-2})$；一般地 $\mu_1\le\deg_{\max}|S|/(V-|S|)$。软钉扎时 $\lambda_{\min}\le\kappa|S|/V$。所以与尺寸无关的谱隙要求 $|S|=\Theta(V)$，在金字塔上即 $\Theta(L^2)$ 个表面站点。
- （b）下界。对 v1.1 Def 3.1 的满四叉金字塔（层 $z=0,\dots,Z$，$L=2^Z$，每个非底层顶点有 4 个子顶点），记竖直边在 $Q$ 中的逐边权重下界为 $w_\perp^{\min}>0$（v2.0 §3.1 第 3 项的槽 0 项给出逐边权重 $w_\perp(z_P)/4$）。若全部 $z=0$ 站点以 $\kappa>0$ 软钉扎，则对一切 $L$
$$\lambda_{\min}\ \ge\ \min\Big\{2\lambda r_0^2,\ \frac\kappa2,\ \frac{c^2w_\perp^{\min}}{2},\ \frac{\lambda_g}{1+r_0^2}\Big\}.$$
- （c）（v1.1 Thm 6.3 的 nudging 窗口）v1.1 C.3 由 Weyl 不等式得到的窗口为 $|\beta|<\lambda_{\min}/L_2$（$L_2$ 为 $\|\nabla^2\mathcal L\|_{\mathrm{op}}$ 的上界，度量 (6.2)）。在 (b) 的全底面钉扎下，可取与尺寸无关的窗口 $|\beta|<\min\{2\lambda r_0^2,\kappa/2,c^2w_\perp^{\min}/2,\lambda_g/(1+r_0^2)\}/L_2$；在 (a) 的局部钉扎下，这一充分窗口随 $V$ 收缩（一端硬钉扎的链为 $O(V^{-2})$，单点软钉扎为 $O(V^{-1})$）。

**证明.**（a）取规范试探向量 $\delta\phi_i=r_0\xi_ie_a$、$\omega_e^a=\xi_i-\xi_j$：应变与 Wilson 项为零，$Q=2\lambda_g\xi^T\mathsf L\xi+\kappa r_0^2\sum_S\xi_i^2$，范数为 $r_0^2\|\xi\|^2+2\xi^T\mathsf L\xi$。硬钉扎时取 $\xi$ 为 Dirichlet 特征向量（$\mu_1$ 的上界取 $\xi=\mathbb 1_{\mathcal V\setminus S}$，其 Dirichlet 能量不超过 $S$ 的边界边数 $\le\deg_{\max}|S|$）；软钉扎时取 $\xi\equiv1$，得 $\kappa|S|/V$。（b）只需处理切向块（径向块 $\ge2\lambda r_0^2$，稳定子块 $\ge\lambda_g$）。记 $x_i=\delta\phi_i^a$、$y_e=\omega_e^a$，范数 $D=\sum_ix_i^2+2\sum_ey_e^2$，舍去水平应变与 Wilson 项得 $Q_{\tan}\ge\kappa S_0+c^2w_\perp^{\min}R_\perp+2\lambda_gY$，其中 $S_z=\sum_{\text{第 }z\text{ 层}}x_i^2$，$R_\perp=\sum_{e\in\mathcal E_\perp}r_e^2$（$r_{Pc}=x_P-x_c-r_0y_{Pc}$），$Y=\sum_ey_e^2$。对每个父节点 $P$，$x_P=\frac14\sum_c(x_c+r_{Pc}+r_0y_{Pc})$。用 $(u+v+w)^2\le2u^2+4v^2+4w^2$ 与 Jensen 不等式得 $x_P^2\le\frac12\sum_cx_c^2+\sum_cr_{Pc}^2+r_0^2\sum_cy_{Pc}^2$。对第 $z$ 层求和（子集族划分第 $z-1$ 层）得 $S_z\le\frac12S_{z-1}+R_z+r_0^2Y_z$，再对 $z\ge1$ 求和得 $\sum_{z\ge1}S_z\le S_0+2R_\perp+2r_0^2Y$。因此 $D\le2S_0+2R_\perp+2(1+r_0^2)Y$，与 $Q_{\tan}$ 的下界逐项比较即得结论。（c）把 (a)(b) 代入 Weyl 不等式 $\lambda_{\min}(\nabla^2E+\beta\nabla^2\mathcal L)\ge\lambda_{\min}(\nabla^2E)-|\beta|L_2$。∎

下界 (b) 的最优性。$\lambda_g/(1+r_0^2)$ 一项渐近最优：取 $x=0$、$y=d\xi$（恰当，Wilson 项为零）为试探向量，Rayleigh 商为 $\lambda_g+\frac{c^2r_0^2}{2}\sum_ew_ey_e^2/\sum_ey_e^2$，故 $\lambda_{\tan}\le\lambda_g+\frac{c^2r_0^2w_{\max}}{2}$；当该项是 $\min$ 中的最小者时，$\lambda_{\tan}/\text{界}\le(1+r_0^2)\big(1+\frac{c^2r_0^2w_{\max}}{2\lambda_g}\big)\to1$（$r_0\to0$）。$\kappa/2$ 一项与 (a) 的上界 $\kappa N_0/V$（$N_0$ 为底层站点数）至多差因子 $2N_0/V<2$。$c^2w_\perp^{\min}/2$ 一项是否最优未证明。另需注意，v1.1 Thm 6.13 与 C.11 的 $\Theta(1/\log^2L)$ 谱隙属于 $M$-加权度量下不含锚定项的算子，与这里度量 (6.2) 下的 $\lambda_{\min}$ 不是同一个量（评审 G34）。

**推论 6.11（边界、顶层与 2-胞腔读法下的 $b_1$）**【已证明】 v2.0 §2.1 没有规定边界条件、金字塔是否终止于单个顶点，以及哪些 2-胞腔带 $\beta_{\mathrm{comp}}>0$（原文为"2-胞腔方格 plaquette"）。§2.1 要求水平连接"严格保持 2D 平移等变模板"（"纯 2D 平移等变灰质"），§2.2 D.1 称"2D 环网"；有限格点上严格的平移等变只有在周期边界下才可能（开边界的边缘站点缺少邻居），所以这两处的字面读法是周期读法，即下面的 (b)(c)（若只有水平方格带 Wilson 项，则为 (d) 的周期情形）。采用 v1.1 Def 3.1 的胞腔（水平正方形、父子三角形、相邻父节点间的梯形，周期时均含环绕）时：

- （a）开边界（v1.1 Def 3.1）：$b_1=0$，(6.5) 成立，平坦即纯规范。
- （b）每层为环面 $T^2$，金字塔一直到单个顶点（$V_\Omega=\sum_{z=0}^{Z}N/4^z$ 中 $N/4^Z=1$，且该顶点不带自环边）：顶点把顶层锥化，$b_1=0$。
- （c）每层为环面，顶层保留为环面（截断金字塔；边长 2 的层须按两点间 $x$、$y$ 方向各一条边的多重图理解；或 $1\times1$ 顶层带两条自环边）：$b_1=2$。由定理 6.8，$\mu_U=0$ 时零模比 v1.1 (6.5) 多 $2\binom{d-1}2$ 个，$\mu_U>0$ 时它们以曲率 $\lambda_g$ 被抬升。
- （d）若只有水平方格带 $\beta>0$（§2.1 的字面读法），竖直边不在任何 plaquette 中：开边界 $b_1=V-n_{\mathrm{layer}}$，周期且终止于单个顶点时 $b_1=V-1+n_{\mathrm{torus}}$（$n_{\mathrm{torus}}$ 为环面层数），都是 $\Theta(V)$。$\mu_U>0$ 时这些模同样以 $\lambda_g$ 被抬升，定理 6.10 的上下界不受影响（其证明不用 Wilson 项）。
- （e）"每个 plaquette 上 $H_p\equiv I$"不蕴含纯规范 $U_{ij}=g_ig_j^T$。平坦联络模规范等价对应 $\pi_1\to\mathrm{SO}(d)$ 的同态；只有全部非可缩圈的和乐都为 $I$ 时才是纯规范；否则平行移动只在同伦类内与路径无关。例如 §2.2 D.1 的单层 2D 环网（$b_1=2$）上，偶数边长 $L$ 时从 $(0,0)$ 向左与向右各走 $L/2$ 步到 $(L/2,0)$ 的两条等长路径相差一次绕行，其平行移动相差 $x$ 向和乐，这正是 D.1 要排除的"等长路径携带不同平行移动"。

**证明.**（a）–（c）第 $z-1$ 层与第 $z$ 层之间的竖直边、父子三角形与梯形，构成 1-骨架上粗粒化胞腔映射 $f$（子顶点 $\mapsto$ 父顶点，兄弟边 $\mapsto$ 点，跨父边 $\mapsto$ 父边）的映射柱，它形变收缩到第 $z$ 层。第 $z-1$ 层的每个正方形在 $f$ 下的像，或为一点，或为沿一条父边来回，或为一个父正方形的边界，在第 $z$ 层中都零伦；沿零伦圈粘 2-胞腔只增加 $S^2$ 楔和，不改变 $H_1$。对层归纳，$H_1$ 等于顶层的 $H_1$：开边界时顶层可缩，周期时为 $H_1(T^2;\mathbb R)=\mathbb R^2$；加顶点后顶层被锥化，$b_1=0$。（d）从各层的不交并出发（开边界的层是圆盘，可缩；周期的层是环面，$b_1=2$），逐条加入竖直边：连接不同连通分支的边减少一个分支，其余每条边增加一个 $H_1$ 生成元。每个非顶层顶点恰有一条向上的边，竖直边共 $V-1$ 条（周期情形把顶点算作一层），故 $b_1=\sum_{\text{层}}b_1(\text{层})+(V-1)-n+1$，$n$ 为层数；开边界时为 $V-n_{\mathrm{layer}}$，周期时 $n=n_{\mathrm{torus}}+1$，得 $V-1+n_{\mathrm{torus}}$。（e）平坦联络的和乐只依赖于圈的同伦类，给出 $\pi_1\to\mathrm{SO}(d)$ 的同态；纯规范联络的一切和乐平凡，而和乐的共轭类是规范不变量。∎

另需注意：若门控 logit 留在 R-GEP 状态流形 (6.1) 中，平坦真空处 $q$-块与其余块解耦，$\mathrm{Hess}_{q_eq_e}=\mu_w\bar p_e(1-\bar p_e)$，$\bar p_e=\sigma(q_e^{\mathrm{base}})$，故 $\lambda_{\min}\le\mu_w\min_e\bar p_e(1-\bar p_e)$；例如 $q^{\mathrm{base}}=5$ 时约为 $0.0066\mu_w$（评审 G34 附加发现）。

**范围.** 定理 6.7–6.10 与推论 6.11 针对单头单槽金字塔。v2.0 §2.1 的 MH-FatRG（$K_{z+1}=2K_z$）与 §3.1 第 3 项的槽 1 场在 Hessian 中引入额外的场与联络变量。平坦真空处槽 1 场的平衡值为零（$\sum_c\epsilon_c=0$ 使 $m_P=0$），其贡献可用引理 6.3(i) 的同类估计控制；但槽 1 联络是否带锚定项、各头之间如何连线，v2.0 没有给出，本节对多头、双槽 Hessian 不作断言，需作者补充定义。

**数值核验**（`scripts/T6/t6_g34_g35_gauge.py`，依赖同目录的 `scripts/T6/hess_lib.py`；$\mu_U=2.4$、$c_U=1.1$，$\lambda_g=0.5714285714$）：

- 分块：$L=4$ 金字塔、$d=4$、全底面钉扎，完整 Hessian 372 维与三类块的并集逐个特征值相差至多 $1.07\times10^{-13}$；$\lambda_{\min}$ 完整 $=$ 切向块 $=0.4345076780$，稳定子块 $=0.5714285714=\lambda_g$。
- 核维数（全部与公式相符）：4 点环未填充（$b_1=1$）$d=3,4$ 为 $12,24$；周期 $3\times3$ 环面（$b_1=2$）为 $28,57$；周期 $4\times4$ 环面为 $49,99$；周期金字塔 $[6,3]$（$V=45$，$b_1=2$）为 $136,273$，加顶点（$V=46$，$b_1=0$）为 $137,273$。周期金字塔 $L=12,24$ 的 $b_1=2$，加顶点后为 $0$；开金字塔 $L=4,8,16$ 的 $b_1=0$。$4\times4$ 环面、$d=4$、$\mu_U=2.4$：恰有 $3=d-1$ 个零特征值，最小非零特征值 $0.433189$，有 51 个特征值等于 $\lambda_g$。
- 上界：一端硬钉扎的链 $V=2,4,8,16,32,64$ 时 $\lambda_{\min}=3.277\times10^{-1},\ 9.649\times10^{-2},\ 2.286\times10^{-2},\ 5.448\times10^{-3},\ 1.325\times10^{-3},\ 3.263\times10^{-4}$，全部不超过试探界；$V=64$ 时 $V^2\lambda_{\min}=1.336$，与试探界之比为 $0.467$（$V^2\lambda_{\min}$ 在 $V=4$ 到 $64$ 间由 $1.54$ 单调降到 $1.34$，与 $O(V^{-2})$ 一致）。金字塔单点软钉扎（$\kappa=1$）：$\lambda_{\min}=2.640\times10^{-2}$（$L=4$，$V=21$）到 $7.990\times10^{-5}$（$L=64$，$V=5461$），$V\lambda_{\min}=0.554\to0.436$，不超过 $\kappa|S|=1$。
- 下界（$\lambda=r_0=c^2=1$，v1.1 标度 $w=\beta=4^z$，$w_\perp^{\min}=1$）：全底面钉扎、$\kappa=1$ 时界为 $0.2857$，$\lambda_{\min}=0.4345,\ 0.4123,\ 0.4006,\ 0.3940,\ 0.3900$（$L=4,8,16,32,64$）；$\kappa=0.05$ 时界为 $0.025$，$\lambda_{\min}\approx0.0379\to0.0372$；单位权重 $w=\beta=1$ 时为 $0.4293\to0.3618$；200 组随机权重（$L=8$，$w_\perp\ge1$）中 $\lambda_{\min}/\text{界}$ 的最小值为 $1.245$。
- 环面：$4\times4$ 环面上 $\max_p\|H_p-I\|=2.95\times10^{-17}$，而 $x$ 向圈和乐 $\|H_x-I\|=0.9699$（纯规范应为 0）。
- $b_1$ 的读法（`scripts/T6/t6_ref_gauge_extra.py` A 部分）：周期层 $[8,4,2]$、$[16,8,4,2]$、$[12,6,3]$、$[6,3]$ 不加顶点时 $b_1=2$，加顶点后全为 $0$；只取水平方格时，周期加顶点的 $[8,4,2]$（$V=85$）与 $[16,8,4,2]$（$V=341$）分别为 $b_1=87,\ 344$，开金字塔 $L=4,8,16$ 为 $18,\ 81,\ 336$，均与推论 6.11(d) 的公式一致；单层周期 $8\times8$ 为 $2$。
- 命题 6.9（B 部分，未填充 4 点环，$\mu_U=0$，$r_0=1$）：$d=3$ 的 $\langle\phi_0,\mathrm{vee}(\mathrm{skew}\,H_\gamma(0))\rangle$ 规范不变性误差 $3.3\times10^{-16}$，沿纯规范方向的导数 $4.3\times10^{-13}$，沿 $W$ 的单位方向导数 $1.414=\sqrt2$；由迹与平行移动内积构成的损失在 $d=3,4$ 沿 $W$ 的导数均为 $0$，$d=4$ 的 $\varepsilon$-张量缩并损失也为 $0$；所用 $W$ 方向满足 $\|\mathrm{Hess}\,v\|=0$，核维数 $12$（$d=3$）与 $24$（$d=4$）。
- 命题 6.9(iv)（`scripts/T6/t6_ref_addenda.py` B 部分，同一未填充 4 点环，$\mu_U=0$，$r_0=1$，$c^2w=1$）：沿平坦曲线 $E(t)-E(x^*)=0$（机器精度内恒为零），$\mathrm{tr}\,H_\gamma(t)$ 与 $d-2+2\cos t$ 之差不超过 $4.4\times10^{-15}$，$\|\nabla\mathcal L(x^*)\|=0$，$\frac{d^2}{dt^2}(E+\beta\mathcal L)|_{t=0}=-2.0000\,\beta$。从 $x^*$ 加 $10^{-2}$ 的随机扰动出发，用 BFGS 极小化 $E+\beta\mathcal L$：$\beta=0.1,0.03,0.01$ 时，$d=3$ 都收敛到 $\mathrm{tr}\,H_\gamma=-1$（$x^*$ 处为 3），$d=4$ 都收敛到 $0$（$x^*$ 处为 4），且 $E(x_\beta)-E(x^*)\le4.1\times10^{-15}$、应变不超过 $4.2\times10^{-8}$，即停在平坦集上、和乐为稳定子中的 $\pi$ 转动，位移与 $\beta$ 无关；$\beta=-0.1$ 时停在 $\mathrm{tr}\,H_\gamma=d$。
- 下界的对抗检验（C 部分）：在 $L=2,4$ 的金字塔上对 $(\kappa,w_\perp,w_h,\beta,\lambda_g,r_0)$ 及逐边乘子（$\ge1$）做随机搜索、Nelder–Mead 与 Powell 极小化，切向块最小特征值与 $\min\{\kappa/2,c^2w_\perp^{\min}/2,\lambda_g/(1+r_0^2)\}$ 之比的最小值为 $1.000005$（$L=2$）与 $1.000004$（$L=4$），极小点处三项相等且 $r_0=0.0025$。$\kappa\to0$ 时 $\lambda_{\tan}/(\kappa/2)=1.5238,\ 1.5059$（$L=4,8$），恰为 $2N_0/V$，与上界 $\kappa|S|/V$ 一致。
- $\lambda_g/(1+r_0^2)$ 项的渐近最优性（`scripts/T6/t6_ref_addenda.py` C 部分；$L=4$，$d=2$，全底面 $\kappa=10$，竖直边 $w=10$、水平边 $w=1$，$\lambda_g=1$）：$r_0=0.5,0.2,0.1,0.05,0.02$ 时 $\lambda_{\tan}/\text{界}=1.1850,\ 1.0309,\ 1.0078,\ 1.0019,\ 1.0003$，都不超过 $(1+r_0^2)(1+r_0^2w_{\max}/(2\lambda_g))$。

**对 v2.0 的修改建议.**

1. v2.0 §3.1 第 6 项"规范谷曲率 $\frac{\mu_U^{\mathrm{comp}}}{2(c_U+1)}$"改为："逐边锚定曲率 $\lambda_g=\frac{\mu_U^{\mathrm{comp}}}{2(c_U+1)}$（与 $d_c$ 无关，是 $\mathfrak{so}(d_c-1)$ 稳定子方向的精确曲率）；全局最小特征值由破缺生成元的切向块决定，受钉扎集控制：单点钉扎时随系统规模衰减（链 $O(V^{-2})$，金字塔 $O(V^{-1})$，数值上 $V\lambda_{\min}\approx0.44$–$0.55$），表面帧 $(J_0,A_0)$ 作用于全部 $z=0$ 站点时有与尺寸无关的下界 $\min\{2\lambda r_0^2,\kappa/2,c^2w_\perp^{\min}/2,\lambda_g/(1+r_0^2)\}$（定理 6.10）；v1.1 Thm 6.3 的 nudging 窗口 $|\beta|<\lambda_{\min}/L_2$ 也只在全表面钉扎下与尺寸无关。"
2. v2.0 §2.2 D.1 模式一"施加纯规范平坦联络 $U_{ij}^{\mathrm{sig}}=g_ig_j^T$（$H_p^{\mathrm{sig}}\equiv I$）"改为："施加纯规范联络 $U_{ij}^{\mathrm{sig}}=g_ig_j^T$（从而 $H_p^{\mathrm{sig}}\equiv I$，且全部非可缩圈的和乐平凡）；周期边界下仅要求 $H_p\equiv I$ 不足以保证路径无关。"
3. v2.0 §2.1 注明边界条件、金字塔是否终止于单个顶点，以及哪些 2-胞腔带 $\beta_{\mathrm{comp}}>0$：开边界、或周期且终止于单个顶点时 $b_1=0$；周期且顶层为环面时 $b_1=2$；只有水平方格带 Wilson 项时 $b_1=\Theta(V)$（推论 6.11）。v1.1 Thm 6.2 的 (6.5) 一般应写成 (6.5) $+\,b_1\binom{d_c-1}2$；R2 须加假设"$b_1=0$ 或 $\mu_U>0$"（命题 6.9）。
4. v2.0 §2.1/§3.1 说明 MH-FatRG 多头连线与槽 1 联络是否进入 R-GEP 的 Hessian、是否带锚定项；本章 6.2 节的定理只覆盖单头单槽金字塔。

### 6.3 SLCV-RB 的严格陈述（v2.0 §8 第二行，"定理 C.1"）

v2.0 §8 称 Full-RB `SLCV-RB` 有限 $(M,K_{\mathrm{loc}})$ 批 U-统计量"对任意损失、任意非线性势能、任意有限 $M\ge2$、$K_{\mathrm{loc}}\ge1$ 严格零偏且无条件 $\mathrm{Var}\le\mathrm{Var}_{\mathrm{Global}}$"，但没有给出估计量、采样方案、假设与方差比较的预算。下面给出使该陈述成立的最小形式化。

**定义 6.12（SLCV-RB 批方案与估计量）.** 设 $\pi$ 为 $\mathcal X=\mathcal B\times\mathcal A$ 上的概率测度（$b$ 为全局/远程坐标，$a$ 为可局域重采样的坐标，例如一个局域窗口内的场），$\mathcal L,g:\mathcal X\to\mathbb R$ 可测（$g=\partial_\theta E$），$\mathbb E_\pi[\mathcal L^4+g^4]<\infty$。一个批由 $M\ge2$ 个块 $(b_m;a_{m,1},\dots,a_{m,K})$ 组成（$K=K_{\mathrm{loc}}\ge1$），并满足：

- （S1）各块独立同分布，$b_m\sim\pi_{\mathcal B}$；
- （S2）给定 $b_m$，副本 $(a_{m,1},\dots,a_{m,K})$ 可交换，且每个的边缘为 $\pi(\cdot\mid b_m)$（例如条件独立的局域重采样）；
- （S2'）（比 S2 弱）给定 $b_m$，每个副本的条件边缘为 $\pi(\cdot\mid b_m)$，副本之间可以任意相关（例如由保持 $\pi(\cdot\mid b)$ 的不可逆局域马氏核依次生成）。

记 $x_{m,k}=(b_m,a_{m,k})$，核 $h(x,x')=\frac12(\mathcal L(x)-\mathcal L(x'))(g(x)-g(x'))$，对独立的 $X,X'\sim\pi$ 有 $\mathbb Eh(X,X')=\mathrm{Cov}_\pi(\mathcal L,g)$。定义
$$U_G=\frac{1}{M(M-1)}\sum_{m\ne n}h(x_{m,1},x_{n,1}),\qquad U_F=\frac{1}{M(M-1)K^2}\sum_{m\ne n}\sum_{k,l}h(x_{m,k},x_{n,l}),$$
部分对称化估计量（$M$ 为偶数，固定配对）$U_P=\frac{2}{MK^2}\sum_{j=1}^{M/2}\sum_{k,l}h(x_{2j-1,k},x_{2j,l})$，以及同批混合估计量 $U_W$（对一切有序对 $(m,k)\ne(n,l)$ 取平均）。梯度估计为 $-U/T$（若 $\mathcal L$ 显含 $\theta$，再加 $\mathbb E[\partial_\theta\mathcal L]$）。$\mathrm{Var}_{\mathrm{Global}}$ 约定为 $\mathrm{Var}\,U_G$，即同一批 $M$ 个块、每块只用一个副本的 Global U-统计量的方差。

**定理 6.13（SLCV-RB：零偏与方差控制）**【已证明】 在（S1）（S2）下：

- （i）$\mathbb EU_F=\mathbb EU_G=\mathrm{Cov}_\pi(\mathcal L,g)$，对任意 $\mathcal L$、$g$、任意非线性 $E$、任意 $M\ge2$、$K\ge1$ 成立（只需 $\mathbb E|h|<\infty$）。
- （ii）令 $\Gamma=S_K\wr S_M$（块的置换与块内副本的置换）作用于批，$\mathcal G$ 为 $\Gamma$-不变事件的 $\sigma$-代数，则 $U_F=\mathbb E[U_G\mid\mathcal G]$，从而
$$\mathrm{Var}\,U_F=\mathrm{Var}\,U_G-\mathbb E\,\mathrm{Var}(U_G\mid\mathcal G)\le\mathrm{Var}\,U_G,$$
等号当且仅当 $U_G=U_F$ a.s.（例如 $K=1$，或 $\mathcal L,g$ 只依赖 $b$）。
- （iii）对子群 $H_1\le H_2\le\Gamma$，同一个零偏基估计量的 $H_2$-平均的方差不超过它的 $H_1$-平均的方差。

**证明.**（i）$m\ne n$ 时 $x_{m,k}$ 与 $x_{n,l}$ 独立，且边缘均为 $\pi$（由 S1、S2）。（ii）由（S1）（S2），批的联合律在 $\Gamma$ 下不变，因此对可积的 $f$ 有 $\mathbb E[f\mid\mathcal G]=|\Gamma|^{-1}\sum_{\gamma\in\Gamma}f\circ\gamma$。对 $U_G$ 的每一项 $h(x_{m,1},x_{n,1})$，块内置换 $\tau_m,\tau_n$ 独立地把副本指标 1 均匀映到 $\{1,\dots,K\}$，平均后得 $K^{-2}\sum_{k,l}h(x_{m,k},x_{n,l})$；块置换只是重排 $\{(m,n):m\ne n\}$。故群平均就是 $U_F$；再用全方差公式。（iii）$\mathcal G_{H_2}\subset\mathcal G_{H_1}$ 与塔性质。∎

因此 v2.0 所说的"三行 Jensen"论证本身是对的；v2.0 缺少的是（S1）（S2）（或下面更弱的（S2'））以及方差比较的预算约定。

**命题 6.14（只需边缘正确的方差界）**【已证明】 在（S1）（S2'）下，$\mathbb EU_F=\mathrm{Cov}_\pi(\mathcal L,g)$，且对任意 $M\ge2$、$K\ge1$ 有 $\mathrm{Var}\,U_F\le\mathrm{Var}\,U_G$。但 $U_F$ 一般不再是 $U_G$ 的条件期望，定理 6.13(ii) 的恒等式与等号刻画不再适用。

**证明.** 零偏同定理 6.13(i)。记块 $Z_m=(b_m;a_{m,1..K})$，它们独立同分布。对 $(k,l)$ 令 $U_{kl}=\frac1{M(M-1)}\sum_{m\ne n}h(x_{m,k},x_{n,l})$，则 $U_F=K^{-2}\sum_{k,l}U_{kl}$。$U_{kl}$ 是 $Z_1,\dots,Z_M$ 上以对称核 $h_s(Z,Z')=\frac12[h(Z^k,Z'^l)+h(Z'^k,Z^l)]$ 构成的二阶 U-统计量，故
$$\mathrm{Var}\,U_{kl}=\frac{2}{M(M-1)}\big[2(M-2)\zeta_1^{kl}+\zeta_2^{kl}\big],\qquad\zeta_1^{kl}=\mathrm{Var}\,\mathbb E[h_s(Z,Z')\mid Z],\quad\zeta_2^{kl}=\mathrm{Var}\,h_s(Z,Z');$$
$U_G$ 的方差有同样的形式，对应量为 $\zeta_1=\mathrm{Var}\,h_1(X)$（$h_1(x)=\mathbb Eh(x,X')$）与 $\zeta_2=\mathrm{Var}\,h(X,X')$。由（S2'），$Z,Z'$ 独立时 $Z^k$ 与 $Z'^l$ 独立且边缘均为 $\pi$，所以 $h(Z^k,Z'^l)$ 与 $h(Z'^k,Z^l)$ 都与 $h(X,X')$ 同分布，并且 $\mathbb E[h_s\mid Z]=\frac12[h_1(Z^k)+h_1(Z^l)]$。由 Minkowski 不等式 $\zeta_2^{kl}\le\zeta_2$、$\zeta_1^{kl}\le\zeta_1$；两个系数 $2(M-2)$ 与 $1$ 非负，故 $\mathrm{Var}\,U_{kl}\le\mathrm{Var}\,U_G$。再用 Minkowski 不等式，$\mathrm{sd}(U_F)\le K^{-2}\sum_{k,l}\mathrm{sd}(U_{kl})\le\mathrm{sd}(U_G)$。∎

**命题 6.15（失效机制与边界情形）**【已证明】 记 Hoeffding 量 $\zeta_1=\mathrm{Var}(\mathbb E[h(X,X')\mid X])$，$\delta=\mathrm{Var}\,h(X,X')-2\zeta_1$。

- （a）部分对称化零偏，但方差可以超过 Global：$\mathrm{Var}\,U_G=\frac{4\zeta_1}{M}+\frac{2\delta}{M(M-1)}$；若 $\mathcal L,g$ 只依赖 $b$，则 $\mathrm{Var}\,U_P=\frac{4\zeta_1}{M}+\frac{2\delta}{M}$，于是 $\mathrm{Var}\,U_G/\mathrm{Var}\,U_P=\frac{2\zeta_1+\delta/(M-1)}{2\zeta_1+\delta}<1$（$\delta>0$，$M>2$）。原因在于 $U_P$ 是"固定配对"基估计量（只用 $M/2$ 对）的子群平均，定理 6.13(iii) 只保证它优于该基估计量，不保证优于 $U_G$。
- （b）同批配对有偏：若副本给定 $b$ 条件独立，则 $\mathbb EU_W=\mathrm{Cov}_\pi(\mathcal L,g)-\frac{K-1}{MK-1}\mathrm{Cov}\big(\mathbb E[\mathcal L\mid B],\mathbb E[g\mid B]\big)$。
- （c）相关块（平稳 MCMC，滞后 $s$）有偏：$\mathbb Eh(X_1,X_{1+s})=\mathrm{Cov}_\pi(\mathcal L,g)-\frac12\big[\mathrm{Cov}(\mathcal L(X_1),g(X_{1+s}))+\mathrm{Cov}(\mathcal L(X_{1+s}),g(X_1))\big]$。
- （d）若副本由一个从精确样本出发、保持 $\pi(\cdot\mid b)$ 的局域马氏核生成（不可交换），(S2') 成立，零偏与方差界由命题 6.14 保证，只有定理 6.13(ii) 的条件期望恒等式失效。

**证明.**（a）标准 Hoeffding 分解：$U_G$ 是 $M$ 个独立样本上的二阶 U-统计量；$\mathcal L,g$ 只依赖 $b$ 时副本平均不改变 $U_P$，它等于 $M/2$ 个独立 $h$ 值的平均，方差为 $(\delta+2\zeta_1)/(M/2)$。（b）同块不同副本 $(x,x')$ 共享 $b$ 且条件独立，所以 $\mathbb Eh=\mathbb E[\mathrm{Cov}(\mathcal L,g\mid B)]=\mathrm{Cov}-\mathrm{Cov}(\mathbb E[\mathcal L|B],\mathbb E[g|B])$；$MK(MK-1)$ 个有序对中有 $MK(K-1)$ 个同块对，加权即得。（c）展开 $h$ 并用平稳性。（d）每个副本的边缘仍为 $\pi(\cdot|b_m)$，跨块独立，用命题 6.14。∎

**样本预算约定.** 定理 6.13 与命题 6.14 比较的是同一批 $M$ 个块：$U_F$ 用了 $MK$ 个场点评估，$U_G$ 只用 $M$ 个。若改与用 $MK$ 个独立全局样本的 Global 估计量比较，结论可以反转。$\mathcal L,g$ 只依赖 $b$ 时 $U_F(M,K)=U_G(M)$，由命题 6.15(a) 的方差公式
$$\frac{\mathrm{Var}\,U_F(M,K)}{\mathrm{Var}\,U_G(MK)}=\frac{4\zeta_1/M+2\delta/(M(M-1))}{4\zeta_1/(MK)+2\delta/(MK(MK-1))}\in\Big[K,\ \frac{K(MK-1)}{M-1}\Big]$$
（$\delta=\mathrm{Var}\,h_2\ge0$，$h_2$ 为 Hoeffding 分解的二阶分量），上端在 $\zeta_1=0$ 时取到。`scripts/T6/t6_ref_slcv_extra.py` 中 $(\mathcal L-\mathbb E\mathcal L)(g-\mathbb Eg)$ 为常数（$\zeta_1=0$）的实例在 $(M,K)=(2,2),(4,2),(4,4),(10,4)$ 时给出上端 $6.0,\ 4.667,\ 20.0,\ 17.33$。局域副本比全局样本便宜时，实际的成本比较介于两种约定之间，须按具体采样代价计算。v2.0 的 `4.08×`、`16.32×` 没有说明采用哪种约定。

**数值核验**（`scripts/T6/t6_slcv_rb.py`；全部为联合律的精确枚举，不是 Monte Carlo）：

- 240 个随机非线性 Gibbs 实例（6 种 $(n_b,n_a,M,K)$ 组合，每种 40 例；$g=\rho\mathcal L+\sqrt{1-\rho^2}\,g_0$，混合系数 $\rho$ 在 $[-0.95,0.95]$ 内随机，以包括负相关的"对比损失"型）：$\max|\text{bias}|=1.33\times10^{-15}$，$\mathrm{Var}\,U_F/\mathrm{Var}\,U_G\in[0.2858,1]$，等于 1 恰在 $K=1$ 时。
- 部分对称化：400 个实例的随机搜索中 $\mathrm{Var}\,U_G/\mathrm{Var}\,U_P$ 最小为 $0.3533$（同一实例 Full 为 $1.036\times$）；手工实例（$\mathcal L,g$ 只依赖 $b$，$M=4$）精确给出 $0.6000$，与 Hoeffding 预测 $(2\zeta_1+\delta/3)/(2\zeta_1+\delta)=0.6000$（$\zeta_1=0.216$，$\delta=0.648$）一致。v2.0 所述 Partial-SLCV 的"`0.583×`"（方差缩减因子小于 1，即比 Global 更差）与此现象一致，机制见命题 6.15(a)；具体数值依赖未给出的测试问题。
- 同批混合（$M=3$，$K=2$，条件独立副本，100 例）：最大偏差 $0.5362$，与 (b) 公式之差 $8.0\times10^{-16}$。
- Metropolis 链的相关样本：滞后 $1,2,5,20$ 的相对偏差为 $-0.536,\ -0.333,\ -0.090,\ -0.000$。
- 从精确样本出发的可逆局域马氏副本（120 例）：$\max|\text{bias}|=1.1\times10^{-15}$，$\max\mathrm{Var}\,U_F/\mathrm{Var}\,U_G=0.9588$。
- 命题 6.14（`scripts/T6/t6_ref_slcv_extra.py`）：Hoeffding 方差公式与暴力枚举之差 $1.7\times10^{-15}$。副本由精确的西北角自耦合混合生成（保持 $\pi(\cdot\mid b)$，一般不可逆，不可逆度 $\|DP-(DP)^T\|_1/\|DP\|_1$ 最高 $1.15$），4 组 $(n_b,n_a,K)$ 各 60 例、$M\in\{2,3,5,10,50\}$：$\max\mathrm{Var}\,U_F/\mathrm{Var}\,U_G=0.9607,\ 0.8946,\ 0.9407,\ 0.8782$，$\max\zeta_1^{kl}/\zeta_1=\max\zeta_2^{kl}/\zeta_2=1.0000$，$\max|\text{bias}|\le1.3\times10^{-15}$；确定性循环移位副本（200 例）最大比值 $0.8576$；对能量、损失与耦合权重的爬山搜索给出的最大比值为 $1-3.3\times10^{-16}$（$M=2$）与 $1-1.1\times10^{-15}$（$M=10$），逼近副本重合时的等号。
- 样本预算：200 个随机实例（$n_b=2$，$n_a=3$，$K=2$，$M=4$，条件独立副本）中，同 $M$ 比较的方差比在 $[0.330,0.880]$；同样本数（与 $U_G(MK)$）比较时在 $[1.007,2.473]$，全部大于 1。

**对 v2.0 的修改建议.** v2.0 §8 第二行"三行 Jensen 证得对任意损失（含负相关对比损失）、任意非线性势能、任意有限 $M\ge2,K_{\mathrm{loc}}\ge1$ 严格零偏且无条件 $\mathrm{Var}\le\mathrm{Var}_{\mathrm{Global}}$"改为："在（S1）批间独立精确抽样、（S2'）批内每个副本给定全局坐标的条件边缘正确、$\mathbb E[\mathcal L^4+g^4]<\infty$ 三条假设下，Full-RB `SLCV-RB` 对任意损失与任意非线性势能严格零偏，且方差不超过同一批 $M$ 个块上的 Global 估计量（命题 6.14）；副本条件可交换（S2）时它还是 Global 估计量对 $S_{K_{\mathrm{loc}}}\wr S_M$ 不变 $\sigma$-代数的条件期望（定理 6.13）。按相同的场点评估数比较时，Full 可以劣于 Global。只对子群（固定配对）对称化的 Partial 估计量零偏，但方差可大于 Global（命题 6.15(a)）；把同批副本互相配对或使用相关 MCMC 批会引入偏差（命题 6.15(b)(c)）。"表中其余数字（`4.08×`、`16.32×`、`57.48% → 1.64%`、`73.41×`/`139.4×`、LRF 偏差 `100%`）以及"$f_{S_a}$-感知 Schur（命题 C.2）"缺少定义、测试问题与预算约定，无法复现。

### 6.4 IR-Coarse RB 的严格陈述（v2.0 §8 第三行，"定理 C.4"；§10.2 第 5 项）

v2.0 §8 称 `IR-Coarse RB`"正交分解 $\phi=\phi_{\mathrm{UV}}+\mathbf Pc$，直接复用 AG-MG 现成缓存 `coarsest_inv` 闭式解析积分 $c\mid\phi_{\mathrm{UV}}$，对任意近似正交延拓子 $\mathbf P$ 严格零偏且无条件降噪"，并把它用于"临界 $\mathrm{SO}(4)$ 规范链"；§10.2 第 5 项则说闭式高斯版"适用于二次/弱非谐粗子空间"。两处需要统一。

**定义 6.16（粗纤维与精确 RB）.** 设 $\pi\propto e^{-E/T}$ 是 $\mathbb R^n$ 上的概率测度，$\mathbf P\in\mathbb R^{n\times n_c}$ 满列秩，纤维 $\mathcal F_\phi=\phi+\mathrm{range}(\mathbf P)$。精确粗空间 RB 估计量为
$$\hat f(\phi)=\mathbb E_\pi[f\mid\mathcal F_\phi]=\frac{\int f(\phi+\mathbf Pc)\,e^{-E(\phi+\mathbf Pc)/T}\,dc}{\int e^{-E(\phi+\mathbf Pc)/T}\,dc}.$$

**定理 6.17（精确粗空间 RB）**【v2.0 原陈述有误，已更正】 对任意可归一化的 $\pi$、任意满列秩的 $\mathbf P$ 和 $f\in L^2(\pi)$：$\hat f$ 只依赖于 $\mathrm{range}(\mathbf P)$，与补空间基、正交性、列归一化都无关；$\mathbb E_\pi\hat f=\mathbb E_\pi f$；$\mathrm{Var}\,\hat f=\mathrm{Var}\,f-\mathbb E\,\mathrm{Var}(f\mid\mathcal G_{\mathbf P})\le\mathrm{Var}\,f$。

**证明.** 任取补基 $W$ 使 $[W,\mathbf P]$ 可逆，坐标变换 $\phi=Wu+\mathbf Pc$ 的 Jacobian 为常数；固定 $u$ 等价于固定陪集 $\phi+\mathrm{range}(\mathbf P)$，而陪集划分只依赖 $\mathrm{range}(\mathbf P)$。由 Fubini 定理，几乎所有纤维上的条件密度正比于 $e^{-E(\phi+\mathbf Pc)/T}$。塔性质与全方差公式完成证明。∎

**定理 6.18（二次能量的闭式）**【已证明】 若 $E=\frac12\phi^TH\phi-b^T\phi$（$H\succ0$），则在纤维 $\phi_0+\mathrm{range}(\mathbf P)$ 上
$$c\sim\mathcal N\big(-A^{-1}\mathbf P^T(H\phi_0-b),\ TA^{-1}\big),\qquad A=\mathbf P^TH\mathbf P;$$
对 $f(\phi)=\phi^TF\phi$，$\hat f=(\phi_0+\mathbf Pm)^TF(\phi_0+\mathbf Pm)+T\,\mathrm{tr}(\mathbf P^TF\mathbf PA^{-1})$，其中 $m$ 为上述条件均值，结果与代表元 $\phi_0$ 的选取无关。当 $\mathbf P$ 为复合延拓子、且多重网格采用限制算子 $R=\mathbf P^T$ 的 Galerkin 粗算子时，$A^{-1}$ 正是最粗层逆（`coarsest_inv`）。

**证明.** 代入 $E(\phi_0+\mathbf Pc)=\frac12c^TAc+c^T\mathbf P^T(H\phi_0-b)+\mathrm{const}$ 并配方；$\phi_0\to\phi_0+\mathbf Pc'$ 使均值平移 $-c'$。∎

**命题 6.19（闭式高斯在非二次能量下有偏）**【已证明】 定理 6.18 的闭式计算的是纤维上高斯律 $\mathcal N(m,TA^{-1})$ 的期望；该高斯律等于精确条件律，当且仅当沿这条纤维 $E(\phi_0+\mathbf Pc)=\frac12(c-m)^TA(c-m)+\mathrm{const}$，即它是 Hessian 为 $A$、极小点为 $m$ 的二次函数。对标量模型 $E=\frac h2\phi^2+\frac\lambda4\phi^4$（$n=n_c=1$，$\mathbf P=1$，$\lambda>0$）与 $f=\phi^2$，闭式给出 $T/h$，而真值 $\mathbb E_\lambda\phi^2<T/h$，故闭式 RB 估计量有严格正偏差。

**证明.** 第一句：两个概率密度相等，当且仅当它们的对数沿纤维只差常数（归一化）。第二句：$\frac{d}{d\lambda}\mathbb E_\lambda[\phi^2]=-\frac1{4T}\mathrm{Cov}_\lambda(\phi^2,\phi^4)<0$，因为 $\phi^2,\phi^4$ 同为 $|\phi|$ 的增函数，Chebyshev 关联不等式给出正协方差；$\lambda=0$ 时值为 $T/h$。∎

临界区的含义（量纲估计，非定理）：对 $\mathrm{range}(\mathbf P)$ 中的单位模 $\mathbf p$（刚度 $h=\mathbf p^TH\mathbf p$），四次项沿该模的系数为 $\lambda\sum_ip_i^4$，无量纲非谐参数为 $g(\mathbf p)=\lambda T\sum_ip_i^4/h^2$。由 Cauchy–Schwarz 不等式 $\sum_ip_i^4\ge(\sum_ip_i^2)^2/N=1/N$。粗空间包含常值模时（块常值延拓子与谱粗空间都如此），最软的 Ritz 模就是常值模，$h=\xi^{-2}$、$\sum_ip_i^4=1/N$，故 $g=\lambda T\xi^4/N$；二维临界区 $\xi\sim L$ 时 $g\sim\lambda TL^2$，随系统增大而发散。单个块常值模的 $\sum_ip_i^4=1/N_b$ 更大，但它的刚度也更大，不是最软模。所以闭式高斯恰好在 IR-Coarse RB 被宣传的临界区最不可靠。下文二位点数值例沿用脚本的记号 $g_c:=\lambda T/h_c^2$（该例 $\sum_ip_i^4=\frac12$）。

**推论 6.20（非二次能量下的零偏替代）**【已证明】 以下三种估计量在非二次能量下零偏。（a）$n_c$ 较小时，用求积计算精确的 $\hat f$。（b）粗空间内层马氏链：从精确样本（或 $\pi$-平稳外层链的当前状态）出发，只沿 $\mathrm{range}(\mathbf P)$ 运行 $K$ 步保持 $\pi$ 的核（例如粗空间 MALA/HMC，即 §10.2 第 5 项所说），再对 $f$ 取平均。每一步的边缘仍是 $\pi$，故零偏；由 Minkowski 不等式，$K$ 步平均的方差不超过 $\mathrm{Var}\,f$。（c）Stein 控制变量 $f-\mathcal A\psi$，其中 $\mathcal A\psi=T\Delta\psi-\nabla E\cdot\nabla\psi$，$\psi$ 为粗坐标的多项式，系数在独立数据上拟合。分部积分给出 $\mathbb E_\pi\mathcal A\psi=0$（$\psi$ 多项式增长、$e^{-E/T}$ 超多项式衰减），故零偏。∎

**数值核验**（`scripts/T6/t6_ir_coarse_rb.py`）：

- 6 维 Gauss、非正交 $\mathbf P$（$\mathbf P^T\mathbf P$ 非对角/对角之比 $0.187$）、斜补基：条件协方差与 $TA^{-1}$ 之差 $4.7\times10^{-16}$；二次 $f$ 的 RB 均值 $-11.0346004721$ 与真值一致，方差比 $1.170$；把补基 $W$ 换成 $W'$，RB 值最大差 $2.7\times10^{-14}$。
- 二维四次模型（$h_c=0.2$，$f=\phi_1^2$）：$g_c=0.0025,\ 0.025,\ 0.25,\ 2.5,\ 12.5,\ 50$ 时闭式高斯相对偏差为 $+0.0037,\ +0.0354,\ +0.2634,\ +1.2475,\ +3.0020,\ +5.9256$（小 $g_c$ 时约为 $1.5g_c$）；精确条件 RB 的均值与真值一致，方差比由 $144$ 降到 $13.85$。一维检查：$h=0.2$、$\lambda=0.1$ 时 $\mathbb E\phi^2=1.680723$，而闭式给出 $T/h=5$。
- $\lambda=0.5$：真值 $0.66602$；内层 MALA（$K=20$）$0.66392\pm0.00281$（方差比 $4.02$）；Stein 控制变量 $0.66537\pm0.00561$（方差比 $2.01$，留出半数据上 Stein 项均值 $+0.00043\pm0.00543$）；闭式高斯 $2.66507\pm0.00163$，偏差 $+1.999$，即 1227 个标准误。
- $L=32$ 周期 Gauss 格点 $H=-\Delta+\xi^{-2}$，观测量 `site_mass` $f=N^{-1}\sum_i\phi_i^2$：$\xi=15$ 时块常值粗空间 $N_c=1,4,16,64$ 的降噪倍数为 $15.5,\ 16.9,\ 19.6,\ 27.0$，谱粗空间 $N_c=16$ 为 $113.5$；$\xi=50$ 时对应 $1538.7$ 与 $12830.8$；单点观测量 $\phi_0^2$ 只有 $3.7$ 与 $51.9$。v2.0 的 `146.7×`、`304,901×`、`27,584×`、`287.8×` 依赖未给出的定义（`site_mass` 的归一化、$\mathbf P$、$\xi$ 与质量的关系、边界条件、SO(4) 链模型），无法复现。
- 最软粗模的非谐参数（`scripts/T6/t6_ref_ir_softmode.py`，同一格点）：块常值与谱粗空间（$N_c=1,4,16,64,256$）的最软 Ritz 模都是常值模，$g/(\lambda T)=\xi^4/N=49.4$（$\xi=15$）与 $6103.5$（$\xi=50$），且是全部 Ritz 模中的最大值。

**对 v2.0 的修改建议.**

1. v2.0 §8 第三行改为："以精确粗纤维条件期望 $\mathbb E[f\mid\phi+\mathrm{range}\,\mathbf P]$ 为 RB 估计量，对任意满列秩延拓子 $\mathbf P$（无需正交）严格零偏且方差不增（定理 6.17）；复用 `coarsest_inv` 的闭式高斯积分只在能量沿粗纤维为二次时等于该条件期望（定理 6.18）。对临界 $\phi^4$ 与 SO(4) 规范链，闭式积分有随非谐参数增长的偏差，按量纲估计，最软粗模的非谐参数 $g\approx\lambda T\xi^4/N$（二维临界区 $\propto L^2$）随 $\xi$ 发散（命题 6.19 之后的估计），此时须在 $N_c$ 维粗空间内做从当前状态出发的 MALA/HMC，或使用 Stein 控制变量（推论 6.20）。"
2. v2.0 §10.2 第 5 项改为："闭式高斯 `IR-Coarse RB` 只对严格二次的粗子空间无偏；弱非谐时它是有偏近似（第 6.4 节二维模型中相对偏差约 $1.5g_c$），不能称为'适用'；强非谐与临界点须用粗空间内层 MCMC 或 Stein 控制变量，二者在平稳意义下零偏。"

### 6.5 反模糊：势垒、浓缩界与"锐利不等于校准"（A07, F28）

v2.0 §7 末条写道："希格斯势垒 $\Delta E_{\mathrm{blur}}=\lambda_i/4>0$ 与保 Gibbs 测度 Langevin 采样确保多模态未来预测落在锐利流形模态上（`0.00%–0.07%` 模糊 vs 传统均方 EBT `100%` 模糊）"。

**命题 6.21（模糊势垒与低温浓缩界）**【v2.0 原陈述有误，已更正】 设单站点势 $V(\phi)=\frac\lambda4(\|\phi\|^2-1)^2+\frac12\phi^TA\phi$，$\lambda>0$，$A$ 对称且最小特征值 $a<\lambda$。

- （i）$\Delta E_{\mathrm{blur}}:=V(0)-\min V=(\lambda-a)^2/(4\lambda)$（v1.1 Thm 5.15）；v2.0 的 $\lambda_i/4$ 只是 $a=0$ 的特例。若该站点以总刚度 $\kappa_i=c^2\sum_jw_{ij}$ 耦合到处于模糊态的近邻（局域场为零），有效势垒为 $(\lambda-a-\kappa_i)_+^2/(4\lambda)$，在 $a+\kappa_i\ge\lambda$ 时消失。
- （ii）各向同性情形 $A=\alpha I$，$\alpha<\lambda$，$r_*^2=1-\alpha/\lambda$：对 $0<r_b<r_*$，$\mathbb R^d$ 上的 Gibbs 律 $\pi_T\propto e^{-V/T}$ 满足
$$\pi_T(\|\phi\|\le r_b)\le\frac{r_b^d}{d\,r_*^{d-1}}\,e^{1/2}\max\Big\{\frac1{r_*},\ r_*\sqrt{\frac{9\lambda}{2T}}\Big\}\exp\Big(-\frac{\lambda(r_*^2-r_b^2)^2}{4T}\Big).$$

**证明.**（i）固定 $\|\phi\|=r$ 时 $\phi^TA\phi\ge ar^2$；$V(r)=\frac\lambda4(r^2-1)^2+\frac a2r^2$ 在 $r^2=1-a/\lambda$ 处取最小值 $\frac a2-\frac{a^2}{4\lambda}$，与 $V(0)=\lambda/4$ 之差为 $(\lambda-a)^2/(4\lambda)$。耦合情形把 $a$ 换成 $a+\kappa_i$。（ii）$V-\min V=\frac\lambda4(r^2-r_*^2)^2$。由于 $V$ 在 $[0,r_*]$ 上递减，分子不超过 $\omega_{d-1}\frac{r_b^d}{d}e^{-\frac{\lambda}{4T}(r_*^2-r_b^2)^2}$。取 $\delta=\min\{r_*,\sqrt{2T/(9\lambda)}/r_*\}$，在 $[r_*,r_*+\delta]$ 上 $r^2-r_*^2\le3r_*\delta$，故 $V-\min V\le T/2$，分母不小于 $\omega_{d-1}r_*^{d-1}\delta e^{-1/2}$。相除即得。∎

**命题 6.22（模态权重、校准与基线）**【已证明】 设 $E$ 的梯度流吸引盆 $B_k$（边界零测）覆盖空间，$Z_k(T)=\int_{B_k}e^{-E/T}$，$F_k(T)=-T\ln Z_k(T)$。

- （i）Gibbs/Langevin 平稳模态权重为 $\pi_k(T)=e^{-F_k/T}/\sum_je^{-F_j/T}$；非退化极小处 $F_k=E_k+\frac T2\ln\det\frac{\nabla^2E(x_k)}{2\pi T}+O(T^2)$。
- （ii）$\pi_k=p_{\mathrm{data},k}$ 只在能量于该温度被构造或训练成如此时才成立；若在 $T_0$ 校准，则一般在 $T\ne T_0$ 时失准；准静态（始终处于平衡的）缓慢退火 $T\to0$ 使权重集中到极小能量 $E_k$ 最低的盆（$E_k$ 并列时由 $\det\nabla^2E(x_k)$ 较小者占优），即模式坍缩。
- （iii）从 $T_0$ 快速淬火（过阻尼确定性梯度流）保持盆标签，权重停留在 $\pi_k(T_0)$。对带惯性的欠阻尼动力学，淬火瞬间的 $T_0$ 动能仍可使轨道越过盆边界，权重只近似保持。
- （iv）单位球面上若至少两个不同模态有正权重，均方最优预测 $\sum_m\pi_mu_m$ 严格位于球内，对一切查询都离开流形；若能量拟凸且在模态的对称群（唯一不动点为中心）下不变，则其极小点集包含中心（极小点唯一时即为中心）。所以"均方/EBT 100% 模糊"是按构造成立的解析事实，不是实测。

**证明.**（i）由定义与 Laplace 方法。（ii）（iii）由 (i) 与梯度流保持吸引盆。（iv）由严格凸性，$\|\sum\pi_mu_m\|<\sum\pi_m\|u_m\|=1$，除非所有正权重模态重合。拟凸函数的极小点集是凸集；它在对称群下不变，故任一极小点的群平均（即中心）仍是极小点。∎

**数值核验**（`scripts/T6/t6_antiblur.py` 与 `scripts/T6/t6_ref_antiblur_extra.py`；$\lambda=4$，$r_b=1/2$）：

- 精确的 $\pi_T(\|\phi\|\le\frac12)$ 与命题 6.21 的界：$d=2$ 时 $T=0.2,0.1,0.05$ 依次为 $8.08\times10^{-3}\le0.117$、$3.94\times10^{-4}\le9.97\times10^{-3}$、$1.05\times10^{-6}\le5.09\times10^{-5}$；$d=8$、$T=0.05$ 时为 $1.08\times10^{-8}\le1.99\times10^{-7}$。$d=1,2,4,8$ 的全部 20 组都满足。对抗检验（对数空间精确积分，$d\in[1,32]$、$\lambda\in[10^{-2},10^2]$、$\alpha\in[-5\lambda,0.99\lambda]$、$T\in[10^{-4},10^2]$、$r_b/r_*\in(0,1)$）：1500 个随机点中 $\ln(\text{界}/\text{精确值})$ 最小为 $1.27$；Nelder–Mead 极小化后界与精确值之比至少为 $3.47,\ 3.91,\ 5.54,\ 6.30,\ 6.51$（$d=1,2,3,8,32$）。低温时界偏松约 $1/T$ 倍：$d=2$、$T=0.1,0.01,0.001$ 时比值为 $25.3,\ 234.5,\ 2326$。
- 各向异性 $A$：193 组随机 $(d,\lambda,A)$ 中数值极小值与 $\frac a2-\frac{a^2}{4\lambda}$ 之差至多 $8.5\times10^{-14}$。
- $d=2$、$T=0.1$，从模糊点 $\phi=0$ 出发的 4000 条 Langevin 链的时间平均模糊比例为 $0.00038$，Gibbs 值为 $0.00039$。只有 Higgs 势时四个象限的占据为 $[0.254,\ 0.254,\ 0.235,\ 0.257]$：锐利，但不选择模态。
- 未训练的对称四阱角势 $-0.3\cos4\theta$：$T=0.4$ 到 $0.01$ 的盆权重都是 $(0.25,0.25,0.25,0.25)$。"训练"角势 $g(\theta)=-T_0\ln\sum_kp_k e^{\kappa_0\cos(\theta-\theta_k)}$（$T_0=0.2$，$\kappa_0=8$，$p_{\mathrm{data}}=(0.4,0.3,0.2,0.1)$），使 $T_0$ 下的角向 Gibbs 密度恰为该 von Mises 混合。其梯度流吸引盆的边界（局部极大点）在 $\theta=-2.2816,\ -0.9354,\ 0.8163,\ 2.3998$，不是 $\pm\pi/4,\pm3\pi/4$。按真实吸引盆，权重在 $T=0.4$ 时为 $(0.337,0.2816,0.2306,0.1508)$，$T=0.2$ 时为 $(0.4023,0.3,0.2,0.0977)$（与 $p_{\mathrm{data}}$ 的差来自相邻分量的重叠），$T=0.1$ 时为 $(0.531,0.3012,0.1338,0.0341)$，$T=0.05$ 时为 $(0.7219,0.2298,0.0454,0.0029)$（Laplace 预测 $(0.7226,0.2293,0.0453,0.0029)$），$T=0.01$ 时为 $(0.9968,0.0032,0,0)$。`scripts/T6/t6_antiblur.py` 按最近中心的扇区计权，二者之差至多 $0.019$（$T=0.4$）、$0.009$（$T=0.2$），$T\le0.05$ 时小于 $10^{-4}$。
- 均方预测：等权四模态时为 $(0,0)$，按 $p_{\mathrm{data}}$ 加权时为 $(0.2,0.2)$，范数 $0.283$。
- 无 Higgs 项的一般非凸能量（`scripts/T6/t6_ref_addenda.py` D 部分）：$E(y)=-s^2\ln\sum_mp_me^{-\|y-u_m\|^2/(2s^2)}$，$s=0.35$，四个模态在单位圆上。等权时 $E(0)-\min E=0.330$，Gibbs 模糊概率 $P(\|y\|\le\frac12)$ 在 $T=0.1,0.05,0.02$ 时为 $3.85\times10^{-2},\ 1.17\times10^{-2},\ 2.2\times10^{-4}$，四模态占据均为 $0.25$；从 $y=0$ 出发的 2000 条 Langevin 链（$T=0.05$）的时间平均模糊比例为 $0.0114$。权重 $p=(0.4,0.3,0.2,0.1)$ 时，只有 $T=s^2$ 处的占据 $(0.391,0.300,0.200,0.108)$ 接近 $p$，$T=0.02$ 时为 $(0.842,0.146,0.012,0.0002)$，与命题 6.22(ii) 一致。
- 有效势垒：$\alpha+\kappa=0,1,2,3,4,6$ 时为 $1,\ 0.5625,\ 0.25,\ 0.0625,\ 0,\ 0$，与公式一致；对应的 $T=0.1$、$d=2$ 模糊概率为 $3.9\times10^{-4},\ 1.2\times10^{-2},\ 0.121,\ 0.424,\ 0.736,\ 0.969$。

**对 v2.0 的修改建议.** v2.0 §7 末条改为："防均值模糊：单站点模糊势垒 $\Delta E_{\mathrm{blur}}=(\lambda_i-\lambda_{\min}(A_i)-\kappa_i)_+^2/(4\lambda_i)$，其中 $\kappa_i$ 为与处于模糊态的近邻之间的耦合刚度；$A_i=0$ 的孤立站点退化为 $\lambda_i/4$。势垒为正时，Gibbs/Langevin 样本以 $\exp(-\Delta E/T)$ 的速率远离模糊球（命题 6.21 给出显式界），即预测是锐利的。但模态权重为 $e^{-F_k/T}$（盆自由能），只有当能量在采样温度下被训练为编码 $p_{\mathrm{data}}$ 时才与之校准；低温退火导致模式坍缩，快速淬火保持 $T_0$ 的权重。均方/对称拟凸基线的'100% 模糊'是按构造成立的解析事实（未实现 EBT）；锐利性对任何在模糊区高于模态的非凸能量配合 Langevin 采样都成立（例如无 Higgs 项的混合能量），不是 Higgs 对称破缺特有的性质，一般非凸的 EBT 也不受'100% 模糊'的约束（评审 A07）。`0.00%–0.07%` 的模糊率依赖 $(\lambda,T,d,r_b)$，须注明。"

### 6.6 $\mathcal F_{\mathrm{CH}}$ 的非负性：$\Phi_0$ 条件与逐项修正常数（v2.0 §7）

v2.0 §7 称 $\mathcal F_{\mathrm{CH}}=L_{\mathrm{cort}}+g_h\Phi_{\mathrm{MH}}+\mu_hD_{\mathrm{KL}}(g_h\|g_0)$ 为"全局强制非负自由能"，并写 $\Phi_{\mathrm{MH}}\ge0$，但没有定义 $\Phi_0$、$g_h$ 的类型以及 $E_{\mathrm{mc}}$ 的形式。加常数不改变任何梯度、动力学与 Gibbs 律，所以"非负"本身只有记账意义；有实质意义的是下有界，它是 Lyapunov/LaSalle 论证与定理 6.4 的前提。下面记存储键的个数为 $N_{\mathrm p}$。

**命题 6.23（$\Phi_{\mathrm{MH}}$ 的精确常数）**【已证明】 记 $K=[k_1,\dots,k_{N_{\mathrm p}}]$，$K_{\max}=\max_\mu\|k_\mu\|$，$\beta_h>0$，$\gamma_q>0$，
$$\Phi_0^*:=\sup_x\Big[\beta_h^{-1}\ln\sum_\mu e^{\beta_hk_\mu^Tx}-\frac{\gamma_q}{2}\|x\|^2\Big].$$
则 $\inf\Phi_{\mathrm{MH}}=\Phi_0-\Phi_0^*$（可达），所以 $\Phi_{\mathrm{MH}}\ge0$ 当且仅当 $\Phi_0\ge\Phi_0^*$；并且
$$\max\Big\{\frac{\ln N_{\mathrm p}}{\beta_h},\ \frac{K_{\max}^2}{2\gamma_q}\Big\}\le\Phi_0^*\le\frac{\ln N_{\mathrm p}}{\beta_h}+\frac{K_{\max}^2}{2\gamma_q}.$$
查询部分的极小点满足现代 Hopfield 不动点方程 $\gamma_qx=K\,\mathrm{softmax}(\beta_hK^Tx)$（v2.0 §7 所称"强制自由能"中现代 Hopfield 能量的不动点方程）。$\gamma_q=1$ 时上界 $\beta_h^{-1}\ln N_{\mathrm p}+\frac12K_{\max}^2$ 正是 ICLR 2021 论文"Hopfield Networks is All You Need"中能量函数所加的常数，它使该能量非负。若 $\gamma_q=0$ 且某个 $k_\mu\ne0$，则 $\Phi_{\mathrm{MH}}$ 无下界。

**证明.** $\frac12\|\phi_V-\hat v\|^2\ge0$，且可取零。上界：$\beta^{-1}\mathrm{lse}(\beta K^Tx)\le\beta^{-1}\ln N_{\mathrm p}+K_{\max}\|x\|$，再对 $\|x\|$ 取二次函数的最大值。下界：取 $x=0$ 得 $\ln N_{\mathrm p}/\beta$；用 $\mathrm{lse}\ge\max$ 并取 $x=k_{\mu^*}/\gamma_q$ 得 $K_{\max}^2/(2\gamma_q)$。被最大化的函数连续且在无穷远处趋于 $-\infty$，所以上确界可达，其驻点条件就是 Hopfield 方程。$\gamma_q=0$ 时沿 $k_\mu$ 方向有 $-\beta^{-1}\mathrm{lse}\le-\|k_\mu\|s\to-\infty$。∎

由此，若 Gibbs 采样的状态包含查询端口 $\phi_Q^{\mathrm{hipp}}$ 且 $g_h>0$，则 $\gamma_q>0$ 也是 $e^{-\mathcal F_{\mathrm{CH}}/T}$ 可积的必要条件：$\gamma_q=0$ 时 $e^{-g_h\Phi_{\mathrm{MH}}/T}$ 沿键方向指数增长（与定理 6.4 的 (N3) 同类的条件）。

**定理 6.24（$L_{\mathrm{cort}}$ 与 $\mathcal F_{\mathrm{CH}}$ 的下界及修正常数）**【v2.0 原陈述有误，已更正】 对 v2.0 §3.1 的各项（$E_{\mathrm{mc}}$ 取 v1.1 §3 总能量 (3.6) 所列的形式 $-\gamma_{\mathrm{mc}}\sum_{i\in\Omega}\langle\phi_i^{\mathrm{mem}},W_{\mathrm{mc}}\tanh\phi_i^{\mathrm{comp}}\rangle$，并设 $\|e_{a,r}\|\le1$）：

- （a）在 $w\ge0$、$\beta\ge0$、$\mu_{\mathrm{disc}}\ge0$、$\mu_w\ge0$、$M\succ0$ 下恒非负的项：$K(v)$；$E_s^\parallel$（包括饱和的 `mem` 形式）；$E_{\mathrm{RG}}^\perp$；$E_{\mathrm{YM}}^{\mathrm{comp}}$（$\mathrm{tr}(HH_{\mathrm{base}}^T)\le d_c$）；$E_{\mathrm{disc}}^{\mathrm{mem}}$（每列 $\sum_aU_{ab}^4\le(\sum_aU_{ab}^2)^2=1$）；$E_{\mathrm{gate}}^{\mathrm{comp}}$（二元 KL）。
- （b）$E_{\mathrm{anchor}}^{\mathrm{spec}}$：每个 $(e,r)$ 上的最小值为 $-\frac{\mu_U(z_e)d_c}{2}\ln(c_U+1)$，当且仅当 $U_e^{(r)}=U_e^{\mathrm{base},(r)}$ 时达到。锚定项在它自己的极小点处为负，所以照原文 $L_{\mathrm{cort}}\ge0$ 不成立：例如在只含 `comp` 扇区、$\kappa_a=\gamma_{\mathrm{mc}}=0$、$A_i=0$ 的子模型中，取 $\phi_i\equiv e_0$、$\phi_P^{(1)}=0$、$U_e=U_e^{\mathrm{base}}=I$、门控取基值、$g_h=g_0$、$\Phi_0=\Phi_0^*$ 且 $\Phi_{\mathrm{MH}}$ 取其极小，则 $\mathcal F_{\mathrm{CH}}=-C_{\mathrm{anchor}}<0$（$\mu_U>0$）。
- （c）$E_{\mathrm{pot}}$：每个（站点，扇区）上 $\inf=-\big(\frac{|a_i^-|}{2}+\frac{(a_i^-)^2}{4\lambda_i}\big)$，$a_i^-=\min(0,\lambda_{\min}(A_i))$（v1.1 表 2 中 $A^{\mathrm{comp}}\in\mathrm{Sym}(d_c)$ 可以不定）；$\lambda_i=0$ 且 $a_i<0$ 时为 $-\infty$。
- （d）$E_{\mathrm{cell}}^{(3)}$ 单独无下界（三次），但 $E_{\mathrm{cell},a}\ge-\frac{|\kappa_a|}{24}\sum_r(1+\|\phi_{i_{a,r}}\|)^3$。
- （e）$E_{\mathrm{mc}}\ge-\sum_{i\in\Omega}b\,\|\phi_i^{\mathrm{mem}}\|$，$b=\gamma_{\mathrm{mc}}\|W_{\mathrm{mc}}\|_{\mathrm{op}}\sqrt{d_c}$；单独看它关于 $\phi^{\mathrm{mem}}$ 是线性的，无下界。

定义一维函数
$$f_i^{(s)}(r)=\frac{\lambda_i^{(s)}}{4}(r^2-1)^2+\frac{a_i^{(s)}}{2}r^2-\frac{K_i}{24}(1+r)^3\,\mathbb 1_{s=\mathrm{comp}}-b\,r\,\mathbb 1_{s=\mathrm{mem},\,i\in\Omega},\qquad a_i^{(s)}=\lambda_{\min}(A_i^{(s)}),\quad K_i=\sum_{a\ni i}|\kappa_a|,$$
令 $C_i^{(s)}:=\max\{0,-\inf_{r\ge0}f_i^{(s)}(r)\}$（当 $\lambda_i^{(s)}>0$，或 $\lambda_i^{(s)}=0$、$a_i^{(s)}>0$ 且该站点无三次项时有限；无三次与线性项时即 (c) 的值），并令 $C_{\mathrm{anchor}}:=\sum_{e,r}\frac{\mu_U(z_e)d_c}{2}\ln(c_U+1)$。则
$$\mathcal F_{\mathrm{CH}}\ge g_h(\Phi_0-\Phi_0^*)+\mu_hD(g_h\|g_0)-C_{\mathrm{anchor}}-\sum_{i,s}C_i^{(s)},$$
因而只要 $\Phi_0\ge\Phi_0^*$、$g_h\ge0$，且 $D$ 是真正的散度，就有 $\mathcal F_{\mathrm{CH}}^\natural:=\mathcal F_{\mathrm{CH}}+C_{\mathrm{anchor}}+\sum_{i,s}C_i^{(s)}\ge0$。对归一化的增益，$D$ 取二元或类别 KL；对正标量增益，取广义 KL $g\ln\frac g{g_0}-g+g_0$。标量形式 $g\ln(g/g_0)$ 可以为负。

**证明.**（a）逐项直接验证。（b）令 $W=U^TU^{\mathrm{base}}\in\mathrm{SO}(d_c)$，$S=\mathrm{sym}(W)$ 的特征值落在 $[-1,1]$（因 $|x^TWx|\le1$），故 $\det(c_UI+S)\le(c_U+1)^{d_c}$；取等号要求 $x^TWx=1$ 对一切单位向量 $x$ 成立，由 Cauchy–Schwarz 得 $W=I$。例子中各非负项都为零：应变与 RG 胞腔项为零（$\sum_c\epsilon_c=0$），$H_p=I=H_p^{\mathrm{base}}$，$\|\phi_i\|=1$ 且 $A_i=0$ 使 $E_{\mathrm{pot}}=0$，门控 KL 为零，$\Phi_{\mathrm{MH}}=\Phi_0-\Phi_0^*=0$，$D(g_0\|g_0)=0$。（c）固定 $\|\phi\|=r$ 时 $\phi^TA\phi\ge ar^2$，再对 $\frac\lambda4(r^2-1)^2+\frac a2r^2$ 求极小（$r^2=1-a/\lambda$）。（d）$|1-\sigma\langle\phi,e\rangle|\le1+\|\phi\|$，再用 $xyz\le(x^3+y^3+z^3)/3$；沿 $\phi_2=\phi_3=0$、$\sigma_1\langle\phi_1,e_1\rangle=t\to\infty$ 有 $E_{\mathrm{cell}}=\frac\kappa8(1-t)\to-\infty$（$\kappa_a>0$；$\kappa_a<0$ 时取 $t\to-\infty$）。（e）$\|\tanh\phi\|_2\le\sqrt{d_c}$。把 (c)(d)(e) 的负部分摊到各（站点，扇区）上即得 $f_i^{(s)}$；其余各项用 (a)(b) 与命题 6.23。∎

**数值核验**（`scripts/T6/t6_fch_nonneg.py`）：

- 36 组 $(d,N_{\mathrm p},\beta_h,\gamma_q)$ 的 $\Phi_0^*$ 全部落在上下界之间，$\Phi_0^*/\text{上界}\in[0.518,0.970]$；极小点处 Hopfield 不动点残差不超过 $4\times10^{-9}$。例如 $d=16$、$N_{\mathrm p}=32$、$\beta=2$、$\gamma=1$ 时 $\Phi_0^*=1.75470$，$2\times10^5$ 个查询上 $\min(\Phi_{\mathrm{MH}}-\Phi_0)=-1.75234$：$\Phi_0=0$ 时 $\Phi_{\mathrm{MH}}<0$，$\Phi_0=\Phi_0^*$ 时非负。$\gamma_q=0$ 时沿键方向 $|x|=10,100,1000$ 取值 $-10.8,\ -107.95,\ -1079.51$。
- 锚定项：$c_U\in\{1.5,2,5\}$、$d\in\{2,3,4,8\}$ 的 12 组中，黎曼梯度下降的最小值都等于 $-\frac d2\ln(c_U+1)$（例如 $c_U=2$、$d=4$ 时为 $-2.197225$），对应 $\|U-U^{\mathrm{base}}\|_F\le1.3\times10^{-14}$；$d\ge3$ 时 5000 个 Haar 随机样本的最小值都更高（例如 $c_U=2$、$d=8$ 时为 $-3.4378$，而最小值是 $-4.3944$；$d=2$ 时随机样本已几乎达到最小值）。
- 不定 $A$：6 组 $(\lambda,a)$ 的数值下确界与公式一致到 $10^{-6}$（例如 $\lambda=1$、$a=-2$ 时为 $-2.000000$）。
- $E_{\mathrm{cell}}$：单胞联合下确界在 $\lambda=1$、$\kappa=0.25,1,4,16$ 时为 $-0.003695,\ -0.052873,\ -0.752405,\ -19.321$；小 $\kappa/\lambda$ 时接近 $-\kappa^2/(16\lambda)$（$\lambda=4$ 时 $\kappa=0.25$ 的比值为 $0.98$）。记 $t_r=\sigma_{a,r}\langle\phi_{i_{a,r}},e_{a,r}\rangle$，该首项来自构型 $t_1=t_2=-1$（Higgs 代价为零）、$t_3=1+s$：$E_{\mathrm{cell}}=-\kappa s/2$，Higgs 代价约 $\lambda s^2$，在 $s=\kappa/(4\lambda)$ 处给出 $-\kappa^2/(16\lambda)$；它是否为精确下确界只有数值支持。由 $C_i^{(s)}$ 得到的逐站点常数之和为 $0.262,\ 1.189,\ 7.216,\ 87.43$，偏保守但严格。
- $E_{\mathrm{mc}}$（$d_m=6$，$d_c=4$，$\gamma_{\mathrm{mc}}=1$，固定 $W_{\mathrm{mc}}$，$b=3.8042$）：$\lambda_{\mathrm{mem}}=0.5,1,4$ 时联合下确界为 $-3.133,\ -2.693,\ -2.214$；闭式严格界 $-(b+b^2/(4\lambda_{\mathrm{mem}}))$ 为 $-11.04,\ -7.42,\ -4.71$（由 $r\in[0,1]$ 时 $-br\ge-b$、$r\ge1$ 时 $\frac\lambda4(r^2-1)^2\ge\lambda(r-1)^2$ 得到）。

**对 v2.0 的修改建议.** v2.0 §7 的公式改为 $\mathcal F_{\mathrm{CH}}=L_{\mathrm{cort}}+C_{\mathrm{cort}}+g_h\Phi_{\mathrm{MH}}+\mu_hD(g_h\|g_0)\ge0$，并写明："$C_{\mathrm{cort}}=\sum_{e,r}\frac{\mu_U^{\mathrm{comp}}(z_e)d_c}{2}\ln(c_U+1)+\sum_{i,s}C_i^{(s)}$（定理 6.24）；$\Phi_0:=\beta_h^{-1}\ln N_{\mathrm p}+K_{\max}^2/(2\gamma_q)$（或取精确的 $\Phi_0^*$），要求 $\gamma_q>0$、$g_h\ge0$；$g_h$ 为标量时 $D$ 取广义 KL。"同时在 §3.1 第 9 项补上 $E_{\mathrm{mc}}$ 的显式形式，并把"强制非负"改为"下有界（加常数后非负）"。

### 6.7 回声 PO-EP：单值相似、局部稳定与系统依赖的高 $Q$ 律（v1.1 Thm 6.12；v2.0 §8 末行）

v2.0 §8 末行："被动开环前馈回声 PO-EP（纯正阻尼 $+\Gamma v$，反转 $G\to-G$）：零负电阻硬件可实现、精确等谱 Floquet 稳定；高 $Q\ge100$ 下可省回声（相对误差 $\approx3.413/Q$）"。v1.1 Thm 6.12 与 C.10 给出推导，并称回声轨道"unconditionally forward-time asymptotically stable"。

设定：$M\ddot x+(\Gamma-G)\dot x+\nabla E(x;\theta)=J(t)$，$M\succ0$，$\Gamma=\Gamma^T\succ0$，$G=-G^T$ 为常矩阵，$E\in C^3$（定理 6.25(v) 的 $O(\beta^2)$ 另需 $E,\ell\in C^4$），$J$ 连续且 $T_p$-周期；$x^*$ 是 $T_p$-周期解，Floquet 乘子全部满足 $|\rho_k|<1$（受迫系统，没有平凡乘子）。目标为 $\mathcal L[x^*]=\frac1{T_p}\int_0^{T_p}\ell(x^*,y(t))\,dt$。线性化算子 $\mathcal D=M\partial_t^2+(\Gamma-G)\partial_t+H(x^*(t))$，周期形式伴随 $\mathcal D^\dagger=M\partial_t^2-(\Gamma+G)\partial_t+H(x^*(t))$，自伴部分 $\mathcal D_0:=M\partial_t^2-G\partial_t+H$，于是 $\mathcal D=\mathcal D_0+\Gamma\partial_t$。回声系统为
$$M\ddot x+(\Gamma+G)\dot x+\nabla E(x)+\beta\nabla\ell(x,y(T_p-t))=J(T_p-t)+2\Gamma\dot x_{\mathrm{rev}}(t),\qquad x_{\mathrm{rev}}(t):=x^*(T_p-t).$$

**定理 6.25（回声 PO-EP）**【已证明】

- （i）$\beta=0$ 时 $x_{\mathrm{rev}}$ 是回声系统的 $T_p$-周期解。
- （ii）回声线性化 $\mathcal D_{\mathrm{echo}}=M\partial_t^2+(\Gamma+G)\partial_t+H(x^*(T_p-t))$ 在 $s=T_p-t$ 下恰为 $\mathcal D^\dagger$。
- （iii）记 $J_{\mathrm{Lag}}=\begin{pmatrix}\Gamma-G&M\\-M&0\end{pmatrix}$（$\det J_{\mathrm{Lag}}=(\det M)^2$），$R=\mathrm{diag}(I,-I)$，则一阶形式的单值矩阵满足
$$\Phi_{\mathrm{echo}}(T_p)=(RJ_{\mathrm{Lag}})^{-T}\,\Phi_{\mathcal D}(T_p)^T\,(RJ_{\mathrm{Lag}})^T,$$
故回声的 Floquet 乘子与原轨道相同，代数重数与 Jordan 结构也相同。
- （iv）因此 $x_{\mathrm{rev}}$ 对回声方程是局部指数稳定的；吸引域一般不是全空间（命题 6.26）。
- （v）$|\beta|$ 足够小时，回声在 $x_{\mathrm{rev}}$ 附近有唯一的周期解 $x_{\mathrm{echo},\beta}$，它关于 $\beta$ 为 $C^1$，且
$$\mathrm{grad}_\theta\mathcal L[x^*]=\partial_\beta\Big|_0\frac1{T_p}\int_0^{T_p}\partial_\theta E(x_{\mathrm{echo},\beta}(t);\theta)\,dt;$$
若 $E,\ell\in C^4$，$\pm\beta$ 中心差分的误差为 $O(\beta^2)$（只有 $C^3$ 时为 $o(\beta)$）。

**证明.**（i）把 $\dot x_{\mathrm{rev}}=-\dot x^*(T_p-t)$、$\ddot x_{\mathrm{rev}}=\ddot x^*(T_p-t)$ 代入（v1.1 C.10）。（ii）$\partial_t=-\partial_s$。（iii）对 $\mathcal Du=0$ 与 $\mathcal D^\dagger\lambda=0$，令 $y=(u,\dot u)$、$w=(\lambda,\dot\lambda)$，直接展开并用 $H=H^T$ 得 $\frac{d}{dt}[w^TJ_{\mathrm{Lag}}y]=0$，所以 $\Psi(T_p)^TJ_{\mathrm{Lag}}\Phi(T_p)=J_{\mathrm{Lag}}$，其中 $\Psi$ 为伴随方程一阶形式的基本矩阵。回声状态为 $\tilde w(t)=Rw(T_p-t)$，故 $\Phi_{\mathrm{echo}}=R\Psi(T_p)^{-1}R=RJ_{\mathrm{Lag}}^{-T}\Phi^TJ_{\mathrm{Lag}}^TR$，即所述公式；而 $\Phi^T$ 与 $\Phi$ 相似。（iv）乘子全在单位圆内的周期解是局部指数稳定的（非自治 ODE 的标准 Floquet–Lyapunov 定理，文献待核）。（v）$1$ 不是乘子，故 $\mathcal D_{\mathrm{echo}}$ 在周期函数空间可逆，隐函数定理给出 $x_{\mathrm{echo},\beta}$；$\tilde\lambda:=\partial_\beta x_{\mathrm{echo},\beta}|_0$ 满足 $\mathcal D_{\mathrm{echo}}\tilde\lambda=-\nabla\ell$，由 (ii) 得 $\tilde\lambda(t)=\lambda(T_p-t)$，其中 $\mathcal D^\dagger\lambda=-\nabla\ell$；最后用伴随公式 $\mathrm{grad}_\theta\mathcal L=\frac1{T_p}\int(\partial_\theta\nabla E)^T\lambda$。$E,\ell\in C^4$ 时隐函数定理给出关于 $\beta$ 为 $C^3$ 的解族，中心差分的 Taylor 余项为 $O(\beta^2)$。∎

**命题 6.26（"无条件"稳定性的两种读法）**【已证明】 v1.1 Thm 6.12 称回声轨道"unconditionally forward-time asymptotically stable"。（A）若读作"对一切满足定理 6.25 假设的稳定原轨道，回声轨道局部指数稳定，无需负阻等参数条件"，则成立，即定理 6.25(iv)；v2.0 §8 的"精确等谱 Floquet 稳定"应在此意义下理解。（B）若读作"回声轨道全局吸引"，则不成立：取单自由度 $m=1$、$\gamma>0$、$G=0$、$E(x)=\frac14(x^2-1)^2$、$J\equiv0$，$x^*\equiv1$ 对任意 $T_p$ 是周期解，乘子为 $e^{\mu T_p}$，$\mu$ 为 $\mu^2+\gamma\mu+2=0$ 的根，$|\rho|<1$；回声方程为 $\ddot x+\gamma\dot x+x^3-x=0$（$J\equiv0$、$\dot x_{\mathrm{rev}}\equiv0$），$x\equiv-1$ 是它的另一个渐近稳定平衡，从其吸引域出发的回声不收敛到 $x_{\mathrm{rev}}\equiv1$。

**证明.**（A）由定理 6.25(iii)(iv)。（B）$E''(\pm1)=2$，两处线性化同为 $\ddot u+\gamma\dot u+2u=0$，$\mathrm{Re}\,\mu=-\gamma/2<0$（或两负实根）；代入回声方程即得。∎

受迫的非平凡例子（数值支持，未证明）：双稳 Duffing 振子 $\ddot x+0.1\dot x+x+x^3=0.3\cos1.4t$ 有两条稳定周期轨道，振幅为 $0.3396$ 与 $1.2593$，乘子模均为 $0.799=e^{-\gamma T_p/2}$，回声乘子相同。在 $[-3,3]^2$ 的 625 个初值上，原系统两条轨道的吸引盆比例为 $0.200$ 与 $0.800$；相应回声系统收敛到 $x_{\mathrm{rev}}$ 的比例为 $0.205$ 与 $0.818$，其余初值收敛到回声系统的另一个吸引子。所以回声必须从记录的 $(x_{\mathrm{rev}}(0),\dot x_{\mathrm{rev}}(0))$ 附近启动。

**命题 6.27（高 $Q$ 律的系统依赖常数）**【v2.0 原陈述有误，已更正】 记 $\Gamma=\gamma\hat\Gamma$，$Q:=m\omega/\gamma$，其中 $\omega=2\pi/T_p$ 为驱动频率（本节所有例子 $m=\omega=1$，即 $Q=1/\gamma$）。朴素被动 PO-EP 用 $\mathcal D^{-1}$ 代替 $\mathcal D^{-\dagger}$。

- （i）若沿 $Q\to\infty$ 的轨道族 $x^*(\gamma)$ 在 $H^2_{\mathrm{per}}$ 中关于 $\gamma\in[0,\gamma_0)$ 为 $C^1$，$\mathcal D_0:H^2_{\mathrm{per}}\to L^2_{\mathrm{per}}$ 沿该族一致可逆（非共振），且 $g_\infty:=\lim\mathrm{grad}_\theta\mathcal L\ne0$，则 $\mathrm{RelErr}_{\mathrm{naive}}=C_{\mathrm{PO}}/Q+O(Q^{-2})$。常数 $C_{\mathrm{PO}}=\lim Q\|g_{\mathrm{naive}}-g\|/\|g\|$ 由 $2\mathcal D_0^{-1}\Gamma\partial_t\mathcal D_0^{-1}\nabla\ell$ 与 $\partial_\theta\nabla E$ 的配对决定，依赖于系统、驱动、损失与参数化。
- （ii）单自由度线性振子 $\ddot x+\gamma\dot x+kx=\cos t$（$m=1$，驱动频率 1，$\theta=k$，失谐 $\Delta=k-1\ne0$，损失 $\frac12(x-y)^2$ 的周期平均，目标一次谐波 $\hat Y$，即 $y$ 的一次谐波为 $\mathrm{Re}(\hat Ye^{it})$）：
$$\mathrm{RelErr}_{\mathrm{naive}}=\frac{2\gamma\,|\gamma\,\mathrm{Re}\hat Y+\Delta\,\mathrm{Im}\hat Y|}{|\Delta-(\Delta^2-\gamma^2)\mathrm{Re}\hat Y+2\Delta\gamma\,\mathrm{Im}\hat Y|},\qquad C_{\mathrm{PO}}=\frac{2|\mathrm{Im}\hat Y|}{|1-\Delta\,\mathrm{Re}\hat Y|}\in[0,\infty].$$
- （iii）在 $g=0$ 附近相对误差不随 $Q$ 趋于零。若真最优点 $\theta^*$ 非退化（$\partial_\theta g(\theta^*)\ne0$），朴素学习规则的不动点偏离 $\theta^*$ 的距离为 $O(1/Q)$；在 (ii) 的例子中（$\mathrm{Re}\hat Y\ne0$）为 $\frac{2|\mathrm{Im}\hat Y|}{|\mathrm{Re}\hat Y|}\frac1Q+O(Q^{-2})$。

**证明.**（i）Neumann 级数给出 $\mathcal D^{-1}=\mathcal D_0^{-1}-\mathcal D_0^{-1}\Gamma\partial_t\mathcal D_0^{-1}+O(\gamma^2)$ 与 $(\mathcal D^\dagger)^{-1}=\mathcal D_0^{-1}+\mathcal D_0^{-1}\Gamma\partial_t\mathcal D_0^{-1}+O(\gamma^2)$（两者在同一条轨道上取值），两者之差为 $2\mathcal D_0^{-1}\Gamma\partial_t\mathcal D_0^{-1}+O(\gamma^2)$；梯度是响应与 $\partial_\theta\nabla E$ 的配对，再除以 $\|g\|$；轨道族的 $C^1$ 性保证极限存在且余项为 $O(\gamma^2)$。（ii）单频情形 $\hat X=1/(\Delta+i\gamma)$；伴随在频率 1 处为 $\Delta-i\gamma$，故 $\hat\Lambda=-\overline{\hat X}(\hat X-\hat Y)$，$\hat\Lambda_{\mathrm{naive}}=-\hat X(\hat X-\hat Y)$，$g=\frac12\mathrm{Re}(\hat\Lambda\overline{\hat X})$。直接计算得 $g_{\mathrm{naive}}-g=|\hat X|^4\gamma(\gamma\,\mathrm{Re}\hat Y+\Delta\,\mathrm{Im}\hat Y)$，$g=-\frac12|\hat X|^4[\Delta-(\Delta^2-\gamma^2)\mathrm{Re}\hat Y+2\Delta\gamma\,\mathrm{Im}\hat Y]$。（iii）由 (ii)，$\mathrm{Re}\hat Y=1/\Delta$ 时 $g=O(\gamma)$，而偏差也是 $O(\gamma)$。非退化时由隐函数定理，$g$ 与 $g_{\mathrm{naive}}$ 的零点相差 $O(\sup|g_{\mathrm{naive}}-g|/|\partial_\theta g|)=O(\gamma)$。例子中两者的零点分别满足 $F:=\Delta-(\Delta^2-\gamma^2)\mathrm{Re}\hat Y+2\Delta\gamma\,\mathrm{Im}\hat Y=0$ 与 $G:=\Delta-(\Delta^2+\gamma^2)\mathrm{Re}\hat Y=0$；$\gamma=0$ 时非平凡根为 $\Delta_0=1/\mathrm{Re}\hat Y$，$\partial_\Delta F=\partial_\Delta G=-1$，$\partial_\gamma F=2\,\mathrm{Im}\hat Y/\mathrm{Re}\hat Y$，$\partial_\gamma G=0$，故两根相差 $2|\mathrm{Im}\hat Y/\mathrm{Re}\hat Y|\gamma+O(\gamma^2)$。∎

**数值核验**（`scripts/T6/t6_poep.py`；Fourier 配置法，$N=128$）：

- 二自由度陀螺 Duffing 系统（$Q=3$）：伴随梯度与有限差分的相对差为 $9.2\times10^{-9}$；回声方程在 $\beta=0$ 的周期解与 $x_{\mathrm{rev}}$ 之差为 $1.5\times10^{-13}$；回声中心差分在 $\beta=10^{-2},10^{-3}$ 时相对误差为 $1.06\times10^{-4},\ 1.06\times10^{-6}$（$O(\beta^2)$），朴素被动差分为 $0.254$；$\Gamma=0$ 时朴素与精确之差为 $1.6\times10^{-16}$。
- 单值恒等式残差 $5.2\times10^{-15}$；两组乘子逐位一致（最大模 $0.4017$）；$\det\Phi=1.516462\times10^{-2}=e^{-\mathrm{tr}(M^{-1}\Gamma)T_p}$（Liouville 公式，$\mathrm{tr}(M^{-1}G)=0$）。
- $Q=10^4$ 处的 $Q\cdot\mathrm{RelErr}$（$Q=1,3,10,\dots,10^4$ 的完整序列见 `scripts/T6/t6_poep.py` 的输出）：线性 $k=2$、目标 $0.3\sin t+0.1\cos2t$（一次谐波 $\hat Y=-0.3i$）时为 $0.6$，与失谐无关（$k=0.25$ 与 $k=1.1$ 也是 $0.6$）；同相目标为 $8.6\times10^{-5}$（$C_{\mathrm{PO}}=0$，误差 $O(Q^{-2})$）；Duffing 为 $0.6967$；二自由度陀螺为 $0.5082$；目标 $0.95\cos t+0.3\sin t$ 时为 $12.01$（预测 $12$）；目标 $\cos t+0.3\sin t$ 时为 $9998$，即相对误差趋于 1。
- 朴素不动点偏移（目标 $\cos t+0.3\sin t$，$\hat Y=1-0.3i$）：$Q|k_n-k^*|=0.394,\ 0.580,\ 0.598,\ 0.5998$（$Q=10,10^2,10^3,10^4$），与命题 6.27(iii) 的 $2|\mathrm{Im}\hat Y|/|\mathrm{Re}\hat Y|=0.6$ 一致。
- 双稳 Duffing 的吸引盆数字见命题 6.26 之后的段落。

**备注 6.28（自治极限环）**【需作者补充定义】 v1.1 Thm 6.12 把"phase-locked Rayleigh–Higgs cycle"列为与受迫起搏器等价的情形，v2.0 §8 称之为"持续 FDM 极限环"。自治极限环必有平凡乘子 $\rho=1$，与假设"一切 $|\rho_k|<1$"矛盾；回声继承 $\rho=1$（相位中性），梯度还需要周期灵敏度 $\partial_\theta T_p$ 与相位条件；Rayleigh 型自激在小振幅处需要负阻尼，与"$\Gamma\succ0$、零负电阻"冲突。作者需说明 FDM 振荡是外部受迫的还是自治的；若是后者，需给出相位锚定方式与相应的伴随公式。

**对 v2.0 的修改建议.** v2.0 §8 末行改为："被动开环前馈回声 PO-EP（$+\Gamma v$ 正阻尼、$G\to-G$、预录驱动 $J(T_p-t)+2\Gamma\dot x_{\mathrm{rev}}$）：无需负电阻；回声线性化的单值矩阵与原轨道单值矩阵的转置相似（定理 6.25），故 Floquet 谱精确相同，回声轨道局部指数稳定（须从记录的初态附近启动，吸引域非全局，命题 6.26）。省略回声的朴素被动 EP 相对误差为 $C_{\mathrm{PO}}/Q+O(Q^{-2})$，$C_{\mathrm{PO}}$ 依赖系统、驱动与损失（本章例子为 $0$ 到 $12$，接近最优点时无界）；v1.1 Thm 6.12(iv) 的 $Q\cdot\mathrm{RelErr}\to3.413$ 只是一个未说明的测试系统上的值；能否省略回声须针对具体任务在线标定 $C_{\mathrm{PO}}$，且朴素规则的不动点偏离真最优点 $O(1/Q)$。"

### 6.8 小结：v2.0 相关陈述的状态

| v2.0 位置 | 陈述 | 本章结论 | 状态 |
| :--- | :--- | :--- | :--- |
| §3.2（v1.1 Thm 6.10, C.9） | $e^{-L/T}$ 关于 Leb×Haar 为平稳律 | 门控方向 $Z=\infty$；三种修复并满足 (N3)(N4) 后成立（命题 6.2，引理 6.3，定理 6.4） | 已更正 |
| §3.2（v1.1 (6.22)） | score–协方差梯度 | 在控制收敛条件下严格成立（定理 6.5） | 已证明 |
| §3.1 第 3 项（5A） | `mem` 槽 $\lambda_1=\alpha_1=0$ | 从属变量读法可归一化；饱和动力学读法不可归一化 | 需定义 |
| §3.1 第 1、3 项 | 小波槽 $\lambda^{(1)}=0$ | 由胞腔项约束，须 $A^{(1)}\succeq0$ 或引理 6.3 的系数条件；子节点向量的读法未定（三种读法均已处理） | 需定义 |
| §3.1 第 6 项 | 规范谷曲率 $\mu_U/(2(c_U+1))$ | 是逐边曲率，不是全局谱隙；谱隙与 v1.1 Thm 6.3 的 $\beta$ 窗口由钉扎面积决定（定理 6.7, 6.10） | 已澄清 |
| v1.1 (6.5) | 核维数公式 | 需加 $b_1\binom{d-1}2$（定理 6.8） | 已更正 |
| v1.1 Thm 6.2 R2 | $\mu_U=0$ 时 R-GEP 在商空间精确 | $b_1>0$ 时商空间 Hessian 奇异（平坦模空间）；$d=3$ 有梯度不正交的规范不变损失；任意 $d\ge3$ 有 $\nabla\mathcal L(x^*)=0$ 而 $x^*$ 对 $E+\beta\mathcal L$ 不稳定的规范不变损失（命题 6.9） | 已更正 |
| §2.1 | 边界、顶层与 2-胞腔 | $b_1\in\{0,2,\Theta(V)\}$ 随读法而变（推论 6.11） | 需定义 |
| §2.2 D.1 | 2D 环网 $H_p\equiv I$ 即纯规范 | 环面上不成立（推论 6.11(e)） | 已更正 |
| §8 第二行 | SLCV-RB 零偏且 $\mathrm{Var}\le\mathrm{Var}_{\mathrm{Global}}$ | 在 (S1)(S2') 下、按同一批 $M$ 个块比较时成立（定理 6.13，命题 6.14）；按相同样本数比较可反转；部分对称化、同批配对、相关批失效（命题 6.15） | 已证明（附假设与预算约定） |
| §8 第二行数字 | `0.583×`、`4.08×`、`16.32×` 等 | `0.583×` 机制复现（解析 $0.6$）；其余缺定义与预算约定 | 需定义 |
| §8 第三行 | IR-Coarse RB 对任意近似正交 $\mathbf P$ 零偏 | 精确条件期望对任意满列秩 $\mathbf P$ 零偏；闭式高斯只对二次能量零偏（定理 6.17–6.18，命题 6.19） | 已更正 |
| §8 第三行数字 | `146.7×`、`304,901×` 等 | 不可复现；本章 $L=32$ 得 $15.5$–$113.5\times$（$\xi=15$）、$1539$–$12831\times$（$\xi=50$） | 需定义 |
| §10.2 第 5 项 | 闭式高斯适用于弱非谐 | 弱非谐也有偏差（命题 6.19；二维例中约 $1.5g_c$，数值）；按量纲估计，最软粗模 $g\approx\lambda T\xi^4/N$ 随 $\xi$ 发散 | 已更正 |
| §7 末条 | $\Delta E_{\mathrm{blur}}=\lambda_i/4$ | 应为 $(\lambda_i-\lambda_{\min}(A_i)-\kappa_i)_+^2/(4\lambda_i)$（命题 6.21） | 已更正 |
| §7 末条 | 锐利模态、EBT 100% 模糊 | 锐利成立（显式界），且对一般非凸能量同样成立；权重为 $e^{-F_k/T}$，未必校准；基线按构造（命题 6.22） | 已更正 |
| §7 | $\Phi_{\mathrm{MH}}\ge0$ | 当且仅当 $\Phi_0\ge\Phi_0^*$，且需 $\gamma_q>0$（命题 6.23） | 已证明（附条件） |
| §7 | $\mathcal F_{\mathrm{CH}}$ 全局非负 | 照原文不成立（锚定、不定 $A$、三次胞腔、$E_{\mathrm{mc}}$）；加显式常数后成立（定理 6.24） | 已更正 |
| §8 末行 | 零负电阻、精确等谱 | 正确（定理 6.25） | 已证明 |
| §8 末行 | Floquet 稳定（v1.1：无条件） | 局部意义下正确；全局吸引不成立（命题 6.26） | 已更正 |
| §8 末行 | 相对误差 $\approx3.413/Q$ | $C_{\mathrm{PO}}$ 系统依赖，取值 $[0,\infty]$（命题 6.27） | 已更正 |
| §8 末行 | 持续 FDM 极限环 | 自治情形未定义（备注 6.28） | 需定义 |

本章有完整证明的结果（命题 6.2、6.9、6.14、6.15、6.19、6.21–6.23、6.26、6.27，引理 6.3，定理 6.4、6.5、6.7、6.8、6.10、6.13、6.17、6.18、6.24、6.25，推论 6.11、6.20）都不依赖未给出的实验定义；标为"v2.0 原陈述有误，已更正"的结果同样有完整证明。只有数值支持的部分为：受迫 Duffing 例的吸引盆、$E_{\mathrm{cell}}$ 的紧修正常数（$-\kappa^2/(16\lambda)$ 首项），读法 (R-b) 下正定阈值 $a^*(Z)$ 的具体数值与其趋于 $-c^2w/4$ 的极限，以及命题 6.9(iv) 中 nudged 极小点的具体位置；定理 6.10(b) 中 $c^2w_\perp^{\min}/2$ 一项是否最优尚未确定。需要作者补充的定义集中在：`mem` 槽的变量地位、槽 1 胞腔项中子节点向量的含义与 $A^{(1)}$、$\lambda^{\mathrm{mem}}$ 与 $\alpha^{\mathrm{mem}}$ 的取值、$E_{\mathrm{mc}}$ 与 $\Phi_0$ 的形式、SLCV/IR 基准问题与方差比较的样本预算、灰质的边界条件与金字塔顶层、哪些 2-胞腔带 Wilson 项、MH-FatRG 多头连线，以及 FDM 振荡的模型。
