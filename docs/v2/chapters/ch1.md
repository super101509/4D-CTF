## 第 1 章 记忆锁定：全方向解析锁定定理与 $\Delta_4$ 双边界

本章对应 v2.0 §4.1、§4.2 第 2 条（引理 B.2 及其逆）与 §9 的 IF1 行，处理评审项 A03、C12 以及 F29 中与锁定预算有关的部分；G33、C13 中可用本章工具直接修复的部分一并给出。相对 v2.0 与既有证明草稿，本章新增或修正了以下内容。(i) 径向力下界 $R\ge g(\varphi)$ 的完整证明，覆盖任意 $d\ge2$ 与任意单位方向，包括 $d=2$、核分量与重复转角。(ii) 以前向不变性表述的全方向锁定定理，并界定"永久锁定"能说什么、不能说什么。(iii) 新结果：Hessian 下界、平衡点定位、$\varepsilon<0.4770508$ 时的唯一性、可证凸半径 $0.5359$（修正 G33）、$d_F$ 版写入–再生不累积（去掉 v1.1 Thm 3.15 的未证假设，对应 C13）。(iv) $\Delta_4$ 三明治的严格证明、加细前向界 $\Delta_4\ge N_{\rm eff}\sin^2 2\theta_{\max}$，以及紧的弦距解码半径 $\sqrt{4-2\sqrt2}=1.0823922$（锁定球内列最大元解码恒正确）。(v) 离流形传递常数的锐形式 $\eta_\perp(\delta)=1-\sqrt{1-\delta}$、$M_\delta=\sqrt{1+\delta}$：按此读法，v2.0 的 $s_{\rm exit,conv}\approx0.454379$ 恰为 $d_m=16$ 的值，IF1 的 $d_F<0.4936\wedge\theta_{\max}<20^\circ$ 在 $d_m\le16$、$\delta_{\rm inv}=10^{-5}$ 时成立。(vi) 对 v2.0 数值逐项核对：若干处需更正，两处需作者补定义。所有数字均取自 `scripts/T1/` 下脚本的实际输出。

### 1.1 设定、记号与 v1.1 定义

全章固定 $d\ge2$、$\mu:=\mu_{\rm disc}>0$、$\eta:=\eta_U>0$。记 $\langle X,Y\rangle=\operatorname{tr}(X^TY)$，$\|\cdot\|_F$ 为 Frobenius 范数，$\|\cdot\|_2$ 为谱范数，$\operatorname{skew}X=\frac12(X-X^T)$，$X^{\odot3}$ 为逐元立方。角变量用 $\varphi$，物质场用 $\phi_i$（与 v2.0 一致）。

**定义 1.1（$\ell_4$ 晶体势与晶体点集）**【已证明】 对任意 $X\in\mathbb R^{d\times d}$ 令 $\Delta_4(X):=d-\sum_{a,b}X_{ab}^4$。在 $\mathrm{SO}(d)$ 上取
$$E_{\rm disc}(U)=\tfrac{\mu}{4}\Delta_4(U),\qquad \operatorname{grad}E_{\rm disc}(U)=-\mu\,U\operatorname{skew}\!\big(U^TU^{\odot3}\big),$$
即 v2.0 §3.1 的 $E^{\rm mem}_{\rm disc}$ 与 v1.1 的 $V_{\rm disc}$。它满足两条性质。(a) 在 $\mathrm{SO}(d)$ 上 $\Delta_4\ge0$，且 $\Delta_4(U)=0\iff U\in B_d^+$，其中 $B_d^+$ 为行列式 $+1$ 的带符号置换矩阵。(b) 对任意带符号置换 $P_1,P_2$（行列式任意）有 $\Delta_4(P_1XP_2)=\Delta_4(X)$。

**证明.** 每列为单位向量，故 $\sum_aU_{ab}^4\le\max_aU_{ab}^2\sum_aU_{ab}^2\le1$，等号当且仅当该列为 $\pm e_a$。$P_1XP_2$ 只置换元素并改变符号。欧氏梯度为 $\nabla E=-\mu U^{\odot3}$，黎曼梯度为 $U\operatorname{skew}(U^T\nabla E)$。∎

**引理 1.2（度量事实）**【已证明】
(a) $d_F(U,V)=\|\log(U^TV)\|_F=(\sum_j\alpha_j^2)^{1/2}=(2\sum_k\theta_k^2)^{1/2}$。这里 $e^{i\alpha_j}$ 是 $U^TV$ 的特征值，取主辐角 $\alpha_j\in(-\pi,\pi]$；$\theta_k\in[0,\pi]$ 是各旋转平面的转角。$d_F$ 对左、右乘正交矩阵不变。单坐标平面转角 $\theta$ 时 $d_F=\sqrt2\,\theta$。
(b)（Gauss 引理）若 $P^TU$ 无特征值 $-1$（$d_F(U,P)<\pi\sqrt2$ 时成立），则 $r(U):=d_F(U,P)$ 在 $U\ne P$ 处实解析，且 $\operatorname{grad}r(U)=U\hat\Omega$，其中 $\hat\Omega:=\log(P^TU)/r$。
(c) $B_d^+$ 中两不同点的最小距离为 $\pi/\sqrt2$，由 90° 坐标旋转取到。因此 $d_F(U,P)<\pi/(2\sqrt2)$ 时，$P$ 是 $U$ 唯一的最近晶体点。
(d) 截面曲率 $K(X,Y)=\frac14\|[X,Y]\|_F^2\le1$（$X,Y$ 为正交单位向量），单射半径为 $\pi\sqrt2$。因此半径 $<\pi/2$ 的测地球强凸：球内任意两点由唯一的最短测地线相连，且该测地线留在球内。

**证明.** (a) 双不变度量下的测地线为 $U\exp(tX)$。$\exp X=U^TV$ 的任一实反对称对数，其特征值为 $i(\alpha_j+2\pi n_j)$，模不小于主值，所以主对数的范数最小。
(b) 主对数在无 $(-\infty,0]$ 特征值的矩阵上解析，所以 $r$ 在 $U\ne P$ 处解析。$r$ 是距离函数，因而 1-Lipschitz，$\|\operatorname{grad}r\|\le1$。沿 $t\mapsto P\exp(t\hat\Omega)$ 有 $r=t$，所以 $\langle\operatorname{grad}r,U\hat\Omega\rangle=1$；由 Cauchy–Schwarz 的等号条件得 $\operatorname{grad}r=U\hat\Omega$。
(c) 将 $C:=P^TP'\ne I$ 分解为带符号循环块，逐块估计 $\sum\alpha_j^2$。$+1$ 不动点贡献 $0$；$-1$ 的 $1\times1$ 块贡献 $\pi^2$。2-循环 $\left(\begin{smallmatrix}0&s_1\\ s_2&0\end{smallmatrix}\right)$ 当 $s_1s_2=1$ 时贡献 $\pi^2$，当 $s_1s_2=-1$ 时贡献 $2(\pi/2)^2=\pi^2/2$。长度 $m\ge3$ 的块对角元全为 $0$；由 $|\alpha|\ge|e^{i\alpha}-1|$，其贡献 $\ge\|C_{\rm blk}-I\|_F^2=2m\ge6>\pi^2/2$。所以 $d_F(P,P')^2\ge\pi^2/2$，等号当且仅当 $C$ 是单个 90° 坐标旋转。最近点的唯一性由三角不等式得到。
(d) 曲率公式是双不变度量的标准结论（Milnor 1976, Adv. Math.），且 $\|[X,Y]\|_F\le2\|X\|_F\|Y\|_F$。单位 $X$ 的 $\operatorname{ad}_X$ 特征值为 $\pm i(\theta_k\pm\theta_l)$ 与 $\pm i\theta_k$，模 $\le1$，所以共轭半径 $\ge2\pi$。最短闭测地线（单平面）长 $2\pi\sqrt2$。由 Klingenberg 引理得单射半径 $\ge\pi\sqrt2$；半圈旋转有两条最短测地线，故恰为 $\pi\sqrt2$。最后由 Whitehead 凸邻域定理的定量形式，半径 $<\frac12\min\{\pi\sqrt2,\pi/\sqrt{K_{\max}}\}=\pi/2$ 的球强凸（定量形式的文献待核）。∎

**定义 1.3（径向力、锁容量、力矩预算）**【已证明】 对 $P\in B_d^+$、单位 $\Omega\in\mathfrak{so}(d)$（$\|\Omega\|_F=1$）与 $s\ge0$，定义
$$R(s;\Omega):=\mu^{-1}\tfrac{d}{ds}E_{\rm disc}(P\exp(s\Omega))=-\textstyle\sum_{a,b}U_{ab}^3(U\Omega)_{ab},\qquad U=\exp(s\Omega).$$
由定义 1.1(b)，$R$ 与 $P$ 无关。由引理 1.2(b)，当 $U=P\exp(s\hat\Omega)$、$s=d_F(U,P)<\pi\sqrt2$ 时有 $\langle\operatorname{grad}E_{\rm disc}(U),\operatorname{grad}r(U)\rangle=\mu R(s;\hat\Omega)$。这正是 v2.0 §4.1 的 $F_{\rm rad}$（按 $\mu$ 归一）；在 $s=s_*=\pi/(4\sqrt2)$ 处它就是 v1.1 (3.27) 左端的被取下确界项。再记
$$k(\varphi):=\cos^3\!\varphi\sin\varphi-\varphi\sin^2\!\varphi,\qquad g(\varphi):=\sqrt2\,k(\varphi),\qquad \Gamma(s):=\sqrt2\,g(s/\sqrt2)=2k(s/\sqrt2)\ \ (\text{锁容量}).$$
**动力学假设 (H)**：$U:[0,\infty)\to\mathrm{SO}(d)$ 绝对连续，且几乎处处满足 $\dot U=-\eta(\operatorname{grad}E_{\rm disc}(U)+\tau(t))$，其中 $\tau(t)\in T_{U(t)}\mathrm{SO}(d)$ 可测。若几乎处处 $\|\tau(t)\|_F\le\varepsilon\mu/\sqrt2$，称 $\tau$ 为 **$\varepsilon$-容许力矩**。这与 v2.0 §3.2 的 $\dot U_e=-\eta_UU_e\operatorname{skew}(U_e^T\nabla_{U_e}E)=-\eta_U\operatorname{grad}_{U_e}E$ 一致：$\tau$ 是除 $E_{\rm disc}$ 外所有依赖 $U_e$ 的能量项的黎曼梯度之和。v1.1 的定义原文为：(3.25) $E_{\rm mem}(U;\phi_i^{\rm mem},\phi_j^{\rm mem})=V_{\rm disc}(U)+\frac{c_{\rm mem}^2w}{2}\|\phi_i^{\rm mem}-U\phi_j^{\rm mem}\|_2^2$，$\epsilon_{\rm mem}:=c_{\rm mem}^2w^{\rm mem}_{\max}\|\phi_i^{\rm mem}\|_2\|\phi_j^{\rm mem}\|_2/\mu_{\rm disc}$。v1.1 Thm 3.14 第 2 部分（逻辑编号；PDF 渲染为第 3 项，证明见 v1.1 A.7(2)，A.7(3) 沿用）给出力矩界 $\|\operatorname{grad}_UE_s\|_F\le\epsilon_{\rm mem}\mu_{\rm disc}/\sqrt2$。

**引理 1.4（秩一力矩与 Hessian 预算）**【已证明】 设 $E_s(U)=\frac{\kappa}{2}\|x-Uy\|^2$，$\kappa\ge0$，$x,y\in\mathbb R^d$。则对一切 $U\in\mathrm{SO}(d)$ 与 $A\in\mathfrak{so}(d)$：
$$\|\operatorname{grad}E_s(U)\|_F=\kappa\|\operatorname{skew}(U^Txy^T)\|_F\le\tfrac{\kappa|x||y|}{\sqrt2},\qquad |\operatorname{Hess}E_s(U)[UA,UA]|=\kappa|\langle U^Tx,A^2y\rangle|\le\tfrac{\kappa|x||y|}{2}\|A\|_F^2 .$$
因此 $\varepsilon:=\kappa|x||y|/\mu$ 使 $E_s$ 的力矩 $\varepsilon$-容许，Hessian 预算为 $\varepsilon\mu/2$。取 $\kappa=c^2_{\rm mem}w_{\max}$ 即得 v1.1 的 $\epsilon_{\rm mem}$。

**证明.** $\nabla E_s=-\kappa(x-Uy)y^T$，且 $\operatorname{skew}(yy^T)=0$，故 $\operatorname{grad}E_s=-\kappa U\operatorname{skew}(U^Txy^T)$。又 $\|\operatorname{skew}(uv^T)\|_F^2=\frac12(|u|^2|v|^2-(u\!\cdot\! v)^2)$。沿测地线 $Ue^{tA}$ 求二阶导：$\kappa(|Ay|^2-\langle U^Tx-y,A^2y\rangle)=-\kappa\langle U^Tx,A^2y\rangle$（因 $\langle y,A^2y\rangle=-|Ay|^2$）。最后 $\|A^2\|_2=\theta_1^2\le\frac12\|A\|_F^2$。∎

**数值核验.** `scripts/T1/T1_proof_steps.py` Part 3 输出 `max ||grad E_s||_F / (kappa|x||y|/sqrt2) = 1.000000`、`max |Hess E_s[UA,UA]| / (kappa|x||y|/2) = 0.999998`，等号例（$x=Uz,\ y\perp z$）比值为 `1.000000000000`。Part 5 输出截面曲率最大值 `0.125000`（$d=3$）与 `0.250000`（$d=4,5,6$），测地凸性检验违例 $\le$ `1.887e-15`。Part 6 输出 $d=2..5$ 的 $\min d_F(I,P)=$ `2.221441469079`，即 $\pi/\sqrt2$。

**对 v2.0 的修改建议.** 在 §4.1 开头补一句：「记 $\mu:=\mu_{\rm disc}$，径向回复力 $F_{\rm rad}(U):=\mu^{-1}\langle\operatorname{grad}E_{\rm disc}(U),\operatorname{grad}_Ud_F(U,P)\rangle$；外力矩预算 $\varepsilon$ 指：除 $E_{\rm disc}$ 外作用于该链接的全部黎曼梯度之和满足 $\|\tau\|_F\le\varepsilon\mu/\sqrt2$（对 v1.1 (3.25) 的秩一耦合即 $\varepsilon=\varepsilon_{\rm mem}$，引理 1.4）。」

### 1.2 全方向径向力下界

**定理 1.5（全方向径向力下界）**【已证明】 设 $d\ge2$，$\Omega\in\mathfrak{so}(d)$ 为任意单位方向（平面数任意，允许重复转角与非平凡核），$0\le s\le\pi/\sqrt2$，$\varphi:=s/\sqrt2\in[0,\pi/2]$。则
$$R(s;\Omega)\ \ge\ g(\varphi)=\sqrt2\big(\cos^3\!\varphi\sin\varphi-\varphi\sin^2\!\varphi\big).$$
在单坐标平面上 $R=\sin(4\varphi)/(2\sqrt2)$，且 $R-g=\sqrt2\sin^2\!\varphi\,(\varphi-\sin\varphi\cos\varphi)=\frac{2\sqrt2}{3}\varphi^5+O(\varphi^7)$。

**证明.** 写成标准形 $\Omega=\sum_{k=1}^m\theta_k(v_ku_k^T-u_kv_k^T)$，其中 $\theta_k>0$，$\{u_k,v_k\}$ 标准正交，$2\sum_k\theta_k^2=1$。重复的 $\theta_k$ 允许任选一组平面分解，下面只用到正交性。$d=2$ 时 $m=1$、$\theta_1=1/\sqrt2$。令 $t_k:=\sqrt2\theta_k\in(0,1]$，则 $\sum t_k^2=1$，$s\theta_k=\varphi t_k\le\varphi$。设 $q_b(s):=Ue_b$，则 $q_b'=\Omega q_b$。

步骤 1（不变量与对角元）。速率 $\sigma_b:=|\Omega q_b|=|U\Omega e_b|=|\Omega e_b|$ 与 $s$ 无关，且 $\sum_b\sigma_b^2=\|\Omega\|_F^2=1$。记 $\rho_{bk}^2:=(e_b\!\cdot\!u_k)^2+(e_b\!\cdot\!v_k)^2$，记 $z_b$ 为 $e_b$ 在 $\ker\Omega$ 上的分量，则 $\sum_k\rho_{bk}^2+|z_b|^2=1$，$\sum_b\rho_{bk}^2=2$，并且
$$q_{bb}=\textstyle\sum_k\rho_{bk}^2\cos(s\theta_k)+|z_b|^2,\qquad (\Omega q_b)_b=\tfrac{d}{ds}q_{bb}=-\sum_k\rho_{bk}^2\theta_k\sin(s\theta_k).$$
令 $\alpha_b\in[0,\pi]$ 满足 $\cos\alpha_b=q_{bb}$。由于 $s\theta_k\le\varphi\le\pi/2$ 且 $\cos$ 在 $[0,\pi]$ 上递减，有 $q_{bb}\ge\cos(s\theta_{\max})\ge\cos\varphi\ge0$，所以 $\alpha_b\le\varphi$。又因 $\alpha_b$ 是 $e_b$ 与 $q_b(s)$ 的夹角，不超过曲线 $q_b$ 在单位球面上的长度 $s\sigma_b$，所以 $\alpha_b\le s\sigma_b$。

步骤 2（分解）。$R=-\sum_b\sum_aq_{ab}^3(\Omega q_b)_a=T_1+T_2$，其中 $T_1:=\sum_bq_{bb}^3\sum_k\rho_{bk}^2\theta_k\sin(s\theta_k)$，$T_2:=-\sum_b\sum_{a\ne b}q_{ab}^3(\Omega q_b)_a$。

步骤 3（$T_1$）。各项非负且 $q_{bb}\ge\cos\varphi\ge0$，所以 $T_1\ge\cos^3\!\varphi\sum_k2\theta_k\sin(\varphi t_k)=\sqrt2\cos^3\!\varphi\sum_kt_k\sin(\varphi t_k)$。$\sin$ 在 $[0,\pi]$ 上凹，故 $t\in[0,1]$ 时 $\sin(\varphi t)\ge t\sin\varphi$，从而 $T_1\ge\sqrt2\cos^3\!\varphi\sin\varphi$。

步骤 4（$T_2$）。依次使用 Cauchy–Schwarz、$\sum x^6\le(\sum x^2)^3$ 与 $|(\Omega q_b)_{a\ne b}|\le\sigma_b$：
$$|T_2|\le\sum_b\Big(\sum_{a\ne b}q_{ab}^6\Big)^{1/2}\sigma_b\le\sum_b(1-q_{bb}^2)^{3/2}\sigma_b=\sum_b\sin^3\!\alpha_b\,\sigma_b\le\sin^2\!\varphi\sum_b\alpha_b\sigma_b\le s\sin^2\!\varphi\sum_b\sigma_b^2=\sqrt2\,\varphi\sin^2\!\varphi .$$
其中第四步用了 $\alpha_b\le\varphi\le\pi/2\Rightarrow\sin\alpha_b\le\sin\varphi$ 与 $\sin\alpha_b\le\alpha_b$，第五步用了 $\alpha_b\le s\sigma_b$。

合并得 $R\ge T_1-|T_2|\ge g(\varphi)$。单平面公式来自 $\Delta_4=\sin^2(2\varphi)$ 与 $d\varphi/ds=1/\sqrt2$。∎

**数值核验.** `scripts/T1/T1_radial_adversarial.py` 对 $d=3..16$ 做 L-BFGS 对抗极小化（精确解析梯度，5 类起点）。$\min_\Omega(R-g)$ 的总体最小值为 `2.942e-07`，出现在 $\varphi=0.05$，极小点是单坐标平面，该值恰为 $\frac{2\sqrt2}{3}\varphi^5$。在 $\varphi_{\rm opt}$ 处余量为 `6.696354e-03`，在 $\pi/8$ 处为 `8.107338e-03`。随机采样（每维 4000 个方向，$\varphi\le\pi/2$）的最小值 $\ge$ `1.117e-13`，取在 $\varphi\to0$。`scripts/T1/T1_proof_steps.py` Part 1 在 30000 个样本、$d=2..14$ 上检查步骤 1–4 的每个不等式，最小松弛 $\ge$ `-7.040e-14`，属舍入误差；Part 1b 对 $T_1$、$T_2$ 两个松弛做对抗极小化，全部 $\ge0$。审稿独立实现 `scripts/T1/T1_referee_checks.py` R2（不调用 `scripts/T1/T1lib.py`，$R$ 的公式经有限差分校验，误差 `4.41e-10`；$d=2..9$）同样得到 $\min(R-g)\ge0$，$d=2$ 时最小为 `3.02e-09`（$\varphi=0.02$，即 $\frac{2\sqrt2}{3}\varphi^5$）。在定理范围之外的 $\varphi=3.0$，$d=4,6,8$ 时 $\min(R-g)$ 分别为 `-0.187`、`-0.388`、`-0.546`，所以范围限制不能省略。

**对 v2.0 的修改建议.** 将 §4.1 首句改为：「对任意维数 $d_m\ge2$、任意单位切向 $\Omega\in\mathfrak{so}(d_m)$（含多平面、重复转角与核分量）与测地距 $s=d_F(P,U)=\sqrt2\varphi$，$0\le\varphi\le\pi/2$，按 $\mu_{\rm disc}$ 归一的径向回复力满足 $F_{\rm rad}\ge g(\varphi):=\sqrt2(\cos^3\varphi\sin\varphi-\varphi\sin^2\varphi)$（定理 1.5，纯解析证明，不依赖采样）。」原文的「无条件」应改为显式范围 $\varphi\le\pi/2$。

**引理 1.6（$k$ 的形状）**【已证明】 (a) $k''(\varphi)=-\sin2\varphi\,(5\cos^2\varphi-3\sin^2\varphi+2)-2\varphi\cos2\varphi<0$ 于 $(0,\pi/4]$，即 $k$ 在 $[0,\pi/4]$ 上严格凹，且 $k(0)=0$、$k'(0)=1$。(b) 在 $[\pi/4,\pi/2]$ 上 $k\le\frac14-\frac\pi8<0$。(c) 存在唯一的 $\varphi_{\rm opt}\in(0,\pi/4)$ 使 $k'(\varphi_{\rm opt})=0$，也存在唯一的零点 $\varphi_{\rm crit}\in(\varphi_{\rm opt},\pi/4)$；$k$ 在 $(0,\varphi_{\rm crit})$ 上为正，在 $(\varphi_{\rm crit},\pi/2]$ 上为负。(d) 在 $[0,\pi/(2\sqrt2)]$ 上 $\Gamma(s)\le\sqrt2 s$；在 $[0,s_{\rm opt}]$ 上 $\Gamma(s)\ge(\varepsilon_{\rm prov}/s_{\rm opt})s$。

**证明.** (a) 在 $(0,\pi/4]$ 上 $\sin2\varphi>0$，$5\cos^2\varphi-3\sin^2\varphi+2\ge3$，$\cos2\varphi\ge0$（导数式经 sympy 符号核对）。(b) $\varphi\ge\pi/4$ 时 $\cos^3\varphi\sin\varphi=\frac12\cos^2\varphi\sin2\varphi\le\frac14$，而 $\varphi\sin^2\varphi\ge\frac\pi8$。(c) 由 (a)(b) 以及 $k(\pi/4)<0<k'(0)$ 得到。(d) 两式分别是凹函数的切线界（$\Gamma'(0)=\sqrt2$）与弦界（$\Gamma(0)=0$）。∎

**推论 1.7（锁常数与 $s_\pm(\varepsilon)$）**【已证明】 记 $s_{\rm opt}:=\sqrt2\varphi_{\rm opt}$，$\varepsilon_{\rm prov}:=\max\Gamma=2k(\varphi_{\rm opt})$，$s_{\rm crit}:=\sqrt2\varphi_{\rm crit}$。对 $0<\varepsilon<\varepsilon_{\rm prov}$，$\{s\in[0,\pi/\sqrt2]:\Gamma(s)>\varepsilon\}=(s_-(\varepsilon),s_+(\varepsilon))$，且 $0<s_-<s_{\rm opt}<s_+<s_{\rm crit}$。边界满足
$$\varepsilon/\sqrt2\ \le\ s_-(\varepsilon)\ \le\ (s_{\rm opt}/\varepsilon_{\rm prov})\,\varepsilon=1.0903722063\,\varepsilon .$$
右端是凹函数的弦界，只在 $\varepsilon\to\varepsilon_{\rm prov}$ 时取等；左端在 $\varepsilon\to0$ 时渐近取等。

| 量 | 定义 | 数值（mpmath 40 位，截取） |
|:--|:--|:--|
| $\varphi_{\rm opt}$ | $k'(\varphi)=0$ | 0.37749011544419500881 rad = 21.628590422858588598° |
| $s_{\rm opt}$ | $\sqrt2\varphi_{\rm opt}$ | 0.53385164092296592867 |
| $\varepsilon_{\rm prov}$ | $2k(\varphi_{\rm opt})$ | 0.48960496045421300661 |
| $\pi/8$ 闭式界 | $\Gamma(\tfrac{\pi}{4\sqrt2})=\tfrac{1+\sqrt2}{4}-\tfrac{(2-\sqrt2)\pi}{16}$ | 0.48853449252944749783 |
| $\varphi_{\rm crit}$ | $k(\varphi)=0$ | 0.69847073400894277074 rad = 40.019425172117154286° |
| $s_{\rm crit}$ | $\sqrt2\varphi_{\rm crit}$ | 0.98778678495613746825 |
| $\pi/(2\sqrt2)$ | 坐标平面盆半径 | 1.1107207345395915618（$s_{\rm crit}$ 为其 0.88932055938 倍） |
| 弦斜率 | $s_{\rm opt}/\varepsilon_{\rm prov}$ | 1.0903722062531896951 |
| $g(\pi/8)\big/\tfrac{1}{2\sqrt2}$ | 已证明的 (3.27) 比例 | 0.977068985058895 |

$s_\pm$ 取值表（`scripts/T1/T1_constants.py` §2）：

| $\varepsilon$ | 0.0125 | 0.3 | 0.45 | 0.48 | 0.489 |
|:--|:--|:--|:--|:--|:--|
| $s_-(\varepsilon)$ | 0.008839755745 | 0.2276376111 | 0.3996767194 | 0.468604723 | 0.5176003505 |
| $s_+(\varepsilon)$ | 0.9818016852 | 0.8151680607 | 0.6632700718 | 0.5979641664 | 0.5500318359 |

**证明.** 由引理 1.6：$\Gamma$ 在 $[0,\pi/(2\sqrt2)]$ 上凹，在 $[\pi/(2\sqrt2),\pi/\sqrt2]$ 上为负，所以超水平集是区间。两侧不等式来自引理 1.6(d)。闭式中用到 $\cos\frac\pi8\sin\frac\pi8=\frac{\sqrt2}4$ 与 $\cos^2\frac\pi8=\frac{2+\sqrt2}4$。∎

**数值核验.** `scripts/T1/T1_constants.py` §0–§2：sympy 核对 $k',k''$ 的残差为 `0`。$k'(\varphi_{\rm opt})$ 残差为 `-5.7e-42`。$[\pi/4,\pi/2]$ 上 $\max k=$ `-0.142699081699`，即 $\frac14-\frac\pi8$。`scripts/T1/T1_proof_steps.py` Part 2 输出 `max k'' on (0, pi/4] = -1.256637e-04`、`min over eps of (slope*eps - s_-(eps)) = 2.085e-05`、`min of (s_-(eps) - eps/sqrt2) = 1.209e-13`。

**对 v2.0 的修改建议.** §4.1 第二条中「$\varphi_{\rm crit}=40.0192^\circ$」应改为「$\varphi_{\rm crit}=40.0194^\circ$（$=40.019425^\circ$）」；$s_{\rm crit}=0.987787$ 无误。「初等闭式 $\pi/8$ 界 `0.48853449`」建议写出闭式 $\frac{1+\sqrt2}{4}-\frac{(2-\sqrt2)\pi}{16}$。第三条的「线性紧界」应改为「凹弦界 $\varepsilon/\sqrt2\le s_-(\varepsilon)\le(s_{\rm opt}/\varepsilon_{\rm prov})\,\varepsilon=1.0903722063\,\varepsilon$（右端仅在 $\varepsilon\to\varepsilon_{\rm prov}$ 时取等）」；v2.0 的 $1.090373$ 是这一斜率的向上舍入，作为上界常数也成立，但不再在任何点取等。例如 $\varepsilon=0.0125$ 时 $s_-=0.0088398$，而 $1.0903722063\varepsilon=0.0136297$。

### 1.3 全方向锁定定理

**定理 1.8（全方向锁定）**【已证明】 设动力学满足假设 (H)，$\tau$ 为 $\varepsilon$-容许力矩，$0\le\varepsilon<\varepsilon_{\rm prov}$。设 $P\in B_d^+$，$r(t):=d_F(U(t),P)$，且 $r(0)<s_+(\varepsilon)$（约定 $s_+(0):=s_{\rm crit}$，$s_-(0):=0$）。
(a)（前向不变）对每个 $s\in(s_-(\varepsilon),s_+(\varepsilon))$，闭球 $\bar B(P,s)$ 前向不变；$\bar B(P,s_-(\varepsilon))$ 也前向不变。特别地，因 $s_-<s_{\rm opt}<s_+$ 对一切 $\varepsilon<\varepsilon_{\rm prov}$ 成立，$r(0)\le s_{\rm opt}$ 蕴含对一切 $t\ge0$ 有 $r(t)\le s_{\rm opt}$。
(b)（吸引）几乎处处 $\dot r\le-\frac{\eta\mu}{\sqrt2}(\Gamma(r)-\varepsilon)$，因而 $r(t)\le\rho_\varepsilon(t)$，其中 $\rho_\varepsilon$ 解 $\dot\rho=-\frac{\eta\mu}{\sqrt2}(\Gamma(\rho)-\varepsilon)$、$\rho(0)=r(0)$。于是 $\limsup_{t\to\infty}r(t)\le s_-(\varepsilon)$；对任意 $\delta>0$，当 $t\ge T_\delta:=\frac{\sqrt2}{\eta\mu}\int_{s_-+\delta}^{r(0)}\frac{ds}{\Gamma(s)-\varepsilon}$ 时 $r(t)\le s_-(\varepsilon)+\delta$。
(c)（解码）对一切 $t$，$P$ 是 $U(t)$ 唯一的最近晶体点，且列最大元解码与匈牙利解码都输出 $P$。

**证明.** $r$ 对 $U$ 局部 Lipschitz，所以 $r(t)$ 绝对连续。在 $r>0$ 处，由引理 1.2(b) 与 $E_{\rm disc}$ 的 $P$-不变性，几乎处处有
$$\dot r=\langle U\hat\Omega,\dot U\rangle=-\eta\mu R(r;\hat\Omega)-\eta\langle U\hat\Omega,\tau\rangle\le-\eta\mu\,g(r/\sqrt2)+\eta\varepsilon\mu/\sqrt2=-\tfrac{\eta\mu}{\sqrt2}(\Gamma(r)-\varepsilon).$$
这一步用了定理 1.5，要求 $r\le\pi/\sqrt2$。令 $T^*:=\sup\{t:\ r<s_+\text{ 于 }[0,t]\}$；在 $[0,T^*)$ 上，下面的比较给出 $r\le\max(r(0),s_-)<s_+$，再由连续性得 $T^*=\infty$。在 $r=0$ 处，若 $\dot r$ 存在则为 $0\le\frac{\eta\mu\varepsilon}{\sqrt2}$，同一不等式仍成立。右端 $F(\rho):=-\frac{\eta\mu}{\sqrt2}(\Gamma(\rho)-\varepsilon)$ 光滑，于是标量比较引理给出 $r\le\rho_\varepsilon$。
(a) 由比较 ODE 的单调性得到：$\rho(0)\le s$ 且 $F(s)<0$ 时，$\rho$ 不能越过 $s$；$s_-$ 是比较 ODE 的平衡点，从下方出发的解不能越过它。对 $s\in(s_-,s_+)$ 取交集即得 $\bar B(P,s_-)$ 的不变性。
(b) 在 $[s_-+\delta,r(0)]$ 上 $F\le-c<0$，比较 ODE 的到达时间就是 $T_\delta$。
(c) 由 (a)，$r(t)\le\max(r(0),s_-)<s_+<s_{\rm crit}<\pi/(2\sqrt2)$，再用引理 1.2(c)。对解码，弦长不超过弧长，故 $\|U(t)-P\|_F\le r(t)<s_{\rm crit}<\sqrt{4-2\sqrt2}=1.0823922$，再用定理 1.16(e)。∎

**注 1.8.1（"永久锁定"的确切含义）**【已证明】 定理 1.8 保证以下几点。对一切 $t\ge0$，在任意非自治、不光滑、甚至由随机物质场驱动的力矩下，只要预算逐时刻成立，链接就不离开 $\bar B(P,s_{\rm opt})$，最近晶体点（离散指针）恒为 $P$，并在有限时间内进入 $s_-(\varepsilon)+\delta$ 邻域。结论与系统规模 $N$、物质场初速度和瞬态尖峰无关，前提是预算对它们一致成立；饱和读出保证这一点，见推论 1.13。
定理 1.8 **不**保证以下几点。(1) 收敛到 $P$ 或某个固定平衡点：时变物质场下只保证停留在 $\bar B(P,s_-(\varepsilon)+\delta)$ 内；冻结物质场时见定理 1.10。(2) $\varepsilon\ge\varepsilon_{\rm prov}$ 时的锁定：定理不适用；数值上（最坏径向力矩，$d\le8$）$\varepsilon=0.499$ 仍锁定、$\varepsilon=0.55$ 逃逸，见猜想 1.23。(3) 离散时间实现：有限步长、$T_2+\mathrm{NS}$ 与舍入需要单独的离散论证（再生期间空载时 $T_2+\mathrm{NS}$ 的步数证书见第 2 章定理 2.15；有载时测地 Euler 的保锁步长条件见第 3 章命题 3.6）。(4) $U$ 本身带热噪声（Langevin）时只有亚稳性，平均逃逸时间有限，"永久"不成立。(5) 预算必须包含除 $E_{\rm disc}$ 外所有作用于该链接的力矩；v2.0 的 $\beta^{\rm mem}=\mu_U^{\rm mem}=0$ 正为此而设。(6) 垂直 RG 胞腔链接的预算尚未定义，见命题 1.14。

**数值核验.** `scripts/T1/T1_lock_dynamics.py` Part A 在 $\partial B(I,s_{\rm opt})$ 上施加最坏容许力矩（径向向外、范数恰为 $\varepsilon/\sqrt2$；$d=3,4,6,8$；$h=0.005$）。$\varepsilon=0.48$ 与 $0.4895$ 时 `max_t r(t) - s_opt = +1.110e-16`，最终 $r=$ `0.456928`、`0.486366`，分别不超过 $s_-=$ `0.468605`、`0.527091`，且 `decoder==I throughout: True`。Part D 使用时变旋转物质场（$T=40$）：$\varepsilon=0.45$ 与 $0.4895$ 时 `max_t r(t) - s_opt` $\le$ `2.220e-16`，$t\in[20,40]$ 内的最大 $r$ 为 `0.330900`、`0.345864`，均不超过 $s_-(\varepsilon)$。

**对 v2.0 的修改建议.** 将 §4.1 第三条整体替换为：「**有载全方向锁定（定理 1.8）**：若 $\dot U=-\eta_U(\operatorname{grad}E_{\rm disc}+\tau)$，除 $E_{\rm disc}$ 外的全部力矩满足 $\|\tau(t)\|_F\le\varepsilon\mu_{\rm disc}/\sqrt2$（对 v1.1 (3.25) 的秩一耦合即 $\varepsilon=\varepsilon_{\rm mem}$），且 $\varepsilon<\varepsilon_{\rm prov}$、$d_F(U(0),P)\le s_{\rm opt}$，则对一切 $t\ge0$ 有 $d_F(U(t),P)\le s_{\rm opt}$，最近晶体点与列最大元解码恒为 $P$，且 $\limsup_t d_F(U(t),P)\le s_-(\varepsilon)$，$\varepsilon/\sqrt2\le s_-(\varepsilon)\le1.090373\,\varepsilon$。冻结物质场时 $B(P,s_+(\varepsilon))$ 内存在平衡点，且该球内的平衡点全部满足 $d_F(U_{\rm eq},P)\le s_-(\varepsilon)$；$\varepsilon<0.4770508$ 时它唯一且指数稳定（定理 1.10）。此结论为确定性连续时间结论；离散实现：空载再生见 §4.2，有载时测地 Euler 的保锁步长条件见第 3 章命题 3.6。」

### 1.4 平衡点、凸性、收缩与写入–再生

**命题 1.9（Hessian 下界与可证凸半径，修正 G33）**【已证明】 若 $d_F(U,P)\le\sqrt2\varphi$ 且 $0\le\varphi\le\pi/4$，则
$$\lambda_{\min}\big(\operatorname{Hess}E_{\rm disc}(U)\big)\ \ge\ \mu H_{\rm lb}(\varphi),\qquad H_{\rm lb}(\varphi):=\cos\varphi-\tfrac32\sin^2 2\varphi-\varphi\sqrt{\tfrac12\big(9(1-\cos\varphi)+2\sin^4\varphi\big)} .$$
$H_{\rm lb}$ 递减，$H_{\rm lb}(0)=1$，唯一零点为 $\varphi_0=0.378943505929$ rad $=21.7118635636^\circ$。因此 $E_{\rm disc}$ 在每个半径 $<s_{\rm cvx}:=\sqrt2\varphi_0=0.535907045457$ 的球 $B(P,s)$ 上强测地凸，特别包含整个锁定球 $\bar B(P,s_{\rm opt})$。另一方面，坐标平面上的 Hessian 特征值 $\mu\cos4\varphi$ 在 $\varphi=\pi/8$ 处变号，所以任何凸球的半径都不超过 $\pi/(4\sqrt2)=0.5553604$。可证半径达到这一上限的 96.5%。

**证明.** 不妨 $P=I$，$U=\exp X$，转角 $\theta_k$ 满足 $\theta_{\max}\le(\sum\theta_k^2)^{1/2}\le\varphi$。对单位 $A$ 与 $W:=UA$，对 $t\mapsto E_{\rm disc}(Ue^{tA})$ 求二阶导（即 v1.1 (3.24)）：
$$\mu^{-1}\operatorname{Hess}E_{\rm disc}[UA,UA]=-3\textstyle\sum U_{ab}^2W_{ab}^2-\operatorname{tr}(UA^2)-\sum(U^{\odot3}-I)_{ab}(UA^2)_{ab}.$$
(i) 列 $u=Ue_b$ 与 $w=UAe_b$ 正交（$A_{bb}=0$）。记 $c:=u_b^2\ge\cos^2\theta_{\max}\ge\frac12$，$x:=w_b^2$。由正交性与 Cauchy–Schwarz 得 $cx\le(1-c)(|w|^2-x)$，而 $\sum_au_a^2w_a^2\le cx+(1-c)(|w|^2-x)$。在约束下取最大值得 $2c(1-c)|w|^2\le\frac12\sin^22\theta_{\max}|w|^2$。对 $b$ 求和，$\sum_b|Ae_b|^2=1$，所以 $\sum U^2W^2\le\frac12\sin^22\varphi$。
(ii) $-\operatorname{tr}(UA^2)=\operatorname{tr}(\operatorname{sym}(U)A^TA)\ge\lambda_{\min}(\operatorname{sym}U)=\cos\theta_{\max}\ge\cos\varphi$。
(iii) $\|UA^2\|_F=\|A^2\|_F\le1/\sqrt2$。另一方面，由 $1-x^3\le3(1-x)$、$0\le1-U_{aa}\le1-\cos\varphi$、$\sum_a(1-U_{aa})=2\sum(1-\cos\theta_k)\le\varphi^2$、$\sum_{a\ne b}U_{ab}^2\le2\varphi^2$ 与 $U_{ab}^2\le\sin^2\theta_{\max}$，得 $\|U^{\odot3}-I\|_F^2\le9(1-\cos\varphi)\varphi^2+2\varphi^2\sin^4\varphi$。再用 Cauchy–Schwarz。
三项合并即得下界。三项各自单调，故 $H_{\rm lb}$ 递减。凸性由引理 1.2(d) 得到：$s_{\rm cvx}<\pi/2$。∎

**数值核验.** `scripts/T1/T1_proof_steps.py` Part 4 用 6000 个随机样本检查 (i)(ii)(iii) 与总下界，各项最小松弛为 `P1 +1.261e-06`、`trUA2 +3.154e-07`、`U3 +4.548e-17`、`H +1.121e-10`。对 $\lambda_{\min}$ 做对抗极小化（$d=3..6$）得到的最小值恰为 $\cos4\varphi$：$\varphi=0.3$ 时 `0.362358`，$H_{\rm lb}=$ `0.340082`；$\varphi=0.35$ 时 `0.169967`，$H_{\rm lb}=$ `0.129460`。`scripts/T1/T1_constants.py` §3 给出 $\varphi_0$ 与 `provable convexity radius s_cvx = 0.535907045457`。审稿独立实现 `scripts/T1/T1_referee_checks.py` R3（Hessian 形式经有限差分校验，误差 `3.73e-07`；$d=3..7$）：对抗所得 $\lambda_{\min}$ 与 $\cos4\varphi$ 之差的最小值为 `-1.110e-15`（舍入），与 $H_{\rm lb}$ 之差的最小值为 `+2.879e-04`。

**对 v2.0 的修改建议.** 若 v2.0 沿用 v1.1 Thm 6.8 的「$\pi/4$ 测地球内严格凸」，应改为：「$E_{\rm disc}$ 在 $B(P,0.5359)$（$\supset\bar B(P,s_{\rm opt})$）内强测地凸（命题 1.9）；在 $d_F>\pi/(4\sqrt2)=0.5554$ 的坐标平面方向上 Hessian 为负，原「$\pi/4$ 球凸」不成立（G33）。」G33 还附带一处换算错误，应一并改正：v1.1 Thm 6.8 第 3 项的「$\|R_\theta-\rho(g)\|_F<2\sin(\pi/8)\approx0.765$」应为「$d_F(R_\theta,\rho(g))<\sqrt2\,\pi/8=0.5554$」；单平面转 $\pi/8$ 时 $\|R-I\|_F=2\sqrt2\sin(\pi/16)=0.5518$。

**定理 1.10（冻结物质场：平衡点存在、定位与唯一性）**【已证明】 设 $E=E_{\rm disc}+E_s$，其中 $E_s$ 光滑，$\|\operatorname{grad}E_s\|_F\le\varepsilon\mu/\sqrt2$，$0<\varepsilon<\varepsilon_{\rm prov}$。
(a) $E$ 在 $B(P,s_+(\varepsilon))$ 内的每个临界点都在 $\bar B(P,s_-(\varepsilon))$ 内。
(b) $E$ 在 $\bar B(P,s_-(\varepsilon))$ 内至少有一个局部极小点。
(c) 若 $E_s$ 实解析（例如秩一二次型），则从 $B(P,s_+(\varepsilon))$ 出发的梯度流收敛到 $\bar B(P,s_-(\varepsilon))$ 中的单个临界点。
(d) 若另有 $|\operatorname{Hess}E_s|\le\frac{\varepsilon\mu}{2}\|\cdot\|^2$（秩一情形由引理 1.4 保证），且 $\varepsilon<\varepsilon_{\rm uniq}:=0.4770508217$，则 $B(P,s_+(\varepsilon))$ 内的临界点 $U_{\rm eq}$ 唯一，且是非退化极小点：$\lambda_{\min}\operatorname{Hess}E\ge m_\varepsilon:=\mu\big(H_{\rm lb}(s_-(\varepsilon)/\sqrt2)-\varepsilon/2\big)>0$。轨道进入凸球后，$E-E(U_{\rm eq})$ 以速率 $2\eta m_\varepsilon$ 指数衰减（略去任意小的 $\delta$ 余量）。这里 $\varepsilon_{\rm uniq}$ 是 $H_{\rm lb}(s_-(\varepsilon)/\sqrt2)=\varepsilon/2$ 的唯一根。

**证明.** (a) 若 $r=d_F(U,P)\in(s_-,s_+)$，则 $\langle\operatorname{grad}E,U\hat\Omega\rangle\ge\mu R-\varepsilon\mu/\sqrt2\ge\frac{\mu}{\sqrt2}(\Gamma(r)-\varepsilon)>0$，所以 $U$ 不是临界点。
(b) 取 $s\in(s_-,s_+)$。$E$ 在紧集 $\bar B(P,s)$ 上取到最小值。若最小点在边界上，沿 $-U\hat\Omega$ 移动会严格降低 $E$ 且仍在球内，矛盾；所以最小点在内部，再由 (a) 落在 $\bar B(P,s_-)$ 中。
(c) $E$ 在紧解析流形上解析，由 Łojasiewicz 梯度不等式，梯度流轨道长度有限，并收敛到单个临界点（梯度不等式见 Łojasiewicz 1963；解析梯度流轨道的收敛见 Łojasiewicz 1984；紧解析黎曼流形上的表述在局部坐标中化为欧氏情形，确切出处文献待核）。由定理 1.8，轨道留在 $B(P,s_+)$ 内，再用 (a)。
(d) $H_{\rm lb}$ 递减且 $s_-\le s_{\rm opt}$，所以在 $\bar B(P,s_-)$ 上 $\operatorname{Hess}E\ge m_\varepsilon>0$。该球强凸（引理 1.2(d)）。若有两个临界点，连接它们的最短测地线 $\gamma$ 在球内，$f=E\circ\gamma$ 严格凸且 $f'(0)=f'(1)=0$，矛盾。强凸性给出 PL 不等式 $\|\operatorname{grad}E\|^2\ge2m(E-E_*)$。根的唯一性来自左端随 $\varepsilon$ 递减、右端递增。∎

**数值核验.** `scripts/T1/T1_constants.py` §3：`eps_uniq = 0.4770508217492185`，`s_-(eps_uniq) = 0.459138185604`，该半径处 $H_{\rm lb}=$ `0.238525410875`；强凸模 $H_{\rm lb}-\varepsilon/2$ 在 $\varepsilon=0.3$ 时为 `0.647872`，在 $\varepsilon=0.47$ 时为 `0.0593541`。`scripts/T1/T1_lock_dynamics.py` Part B（秩一、冻结物质场）给出的最大平衡偏移为：$\varepsilon=0.0125$ 时 `0.0088234` $\le s_-=$ `0.0088398`；$\varepsilon=0.45$ 时 `0.3910451` $\le$ `0.3996767`；$\varepsilon=0.4895$ 时 `0.4804308` $\le$ `0.5270915`。Part C（8 对取向 $\times$ 12 个起点，$d=3,4,6,8$）在 $\varepsilon=0.3,\ 0.477,\ 0.48,\ 0.489$ 时都只得到 `1` 个不同极限。其中 $0.3$ 与 $0.477$ 在已证范围 $\varepsilon<\varepsilon_{\rm uniq}=0.4770508$ 内；$0.48$ 与 $0.489$ 超出已证范围，见猜想 1.24。

**推论 1.11（无载收缩与比较原理）**【已证明】 设 $\varepsilon=0$，$r_0:=d_F(U(0),P)<s_{\rm crit}$，$\varphi_0=r_0/\sqrt2$。则 $r(t)\le\rho_0(t)\to0$，且
$$r(t)\le r_0\exp\!\big(-\eta\mu\,\tfrac{k(\varphi_0)}{\varphi_0}\,t\big),$$
渐近速率趋于 $\eta\mu$。从 $r_0$ 收缩到 $r_1$ 所需时间不超过 $T(r_0\to r_1)=\frac{\sqrt2}{\eta\mu}\int_{r_1}^{r_0}\frac{ds}{\Gamma(s)}$。

**证明.** 在定理 1.8(b) 中取 $\varepsilon=0$。$\Gamma$ 在 $[0,r_0]$ 上凹且 $\Gamma(0)=0$，所以 $\Gamma(r)\ge\frac{\Gamma(r_0)}{r_0}r$；而 $\frac{\Gamma(r_0)}{\sqrt2r_0}=\frac{k(\varphi_0)}{\varphi_0}$。∎

**数值核验.** `scripts/T1/T1_constants.py` §4：$k(\varphi_0)/\varphi_0$ 在 $r_0=0.968339$ 时为 `0.02928394166`，在 $r_0=s_{\rm opt}$ 时为 `0.6485003718`。`T(s0=0.968339 -> s1=0.45442271) = 2.763297653 / (eta mu)`，`T(0.968339 -> 1e-3) = 9.037569626 / (eta mu)`。`scripts/T1/T1_lock_dynamics.py` Part E（12 条轨道，$d\le16$）：`max_t [r(t) - rho(t)] = -3.229e-05`，`decoder == I throughout: True`；$\Delta_4\le0.413$ 的最晚首达时间为 `1.805`，不超过比较界 `2.763`。

**对 v2.0 的修改建议.** §4.1 第二条改为：「**无载全方向收缩域**：$d_F(U(0),P)<s_{\rm crit}=0.987787$ 时无载流收敛到 $P$，且 $d_F(U(t),P)\le r_0e^{-\eta\mu k(\varphi_0)t/\varphi_0}$。速率在 $r_0\to s_{\rm crit}$ 时退化（$r_0=0.968339$ 时为 $0.0293\,\eta\mu$），工程上应引用比较 ODE 的到达时间：从入口半径 $0.968339$ 到退出半径 $s_{\rm exit,conv}$ 至多 $2.7635/(\eta_U\mu_{\rm disc})$（$\epsilon_4=0$ 时为 $2.763304$，$d_m\le16$、$\delta_{\rm inv}=10^{-5}$ 时为 $2.763435$，见推论 1.19(ii)）。」

**推论 1.12（写入–再生不累积，$d_F$ 版，修复 C13）**【已证明】 设第 $n$ 次写入把 $U_n^-$ 变为 $U_n^+=U_n^-W_n$。$W_n\in\mathrm{SO}(d)$ 是目标生成元 $R_n\in B_d^+$ 的含噪实现，满足 $d_F(W_n,R_n)\le\delta$，取向与平面数任意。目标为 $P_n:=P_{n-1}R_n$。每次写入后，在预算 $\varepsilon\in[0,\varepsilon_{\rm prov})$ 下按 (H) 再生，时长 $\Delta t\ge T_\varepsilon(r^*+\delta\to r^*):=\frac{\sqrt2}{\eta\mu}\int_{r^*}^{r^*+\delta}\frac{ds}{\Gamma(s)-\varepsilon}$，其中 $s_-(\varepsilon)<r^*$ 且 $r^*+\delta<s_+(\varepsilon)$。若 $d_F(U_1^-,P_0)\le r^*$，则对一切 $n$：
$$d_F(U_n^+,P_n)\le r^*+\delta,\qquad d_F(U_{n+1}^-,P_n)\le r^*,$$
并且在任意时刻，最近点解码、列最大元解码与匈牙利解码都等于当前目标。这在无限时域上成立。单平面写误差 $\theta_w$ 对应 $\delta=\sqrt2\theta_w$；$\varepsilon=0$ 时（取 $r^*$ 充分小）允许 $\theta_w<\varphi_{\rm crit}=40.02^\circ$。

**证明.** 由 $d_F$ 的双侧不变性，$d_F(U_n^-W_n,P_{n-1}R_n)\le d_F(W_n,R_n)+d_F(U_n^-,P_{n-1})\le\delta+r^*$。比较 ODE 的流映射关于初值单调，且从 $r^*+\delta$ 出发经过 $T_\varepsilon$ 时间到达 $r^*$。由定理 1.8(b)，再生结束时距离不超过 $r^*$，归纳即得。整个过程中到当前目标的距离不超过 $r^*+\delta<s_+(\varepsilon)\le s_{\rm crit}$，所以由定理 1.8(c)（即引理 1.2(c) 与定理 1.16(e)）三种解码都给出当前目标。∎

本推论不需要 v1.1 Thm 3.15 的「坐标平面速率为最坏」假设（C13）。它是连续时间再生的结论；有限步长的实现需要离散论证：再生期间空载（$\varepsilon=0$）时见第 2 章定理 2.8 与推论 2.9 的离散变体，有载的离散再生证书尚未建立（第 2 章列为开放问题）。它允许再生期间有物质力矩（C13 的次要缺口）。它也以显式再生时长取代了 v1.1 B.1(c) 中不成立的统一 $\rho_{\rm reg}$（与 E22 同源）。建议 v2.0 在 §9 的 S1→S2 与 S5 处引用本推论，作为「无限时域写入–再生不累积」的依据，取代 v1.1 Thm 3.15，并写明再生时长条件 $\Delta t\ge T_\varepsilon(r^*+\delta\to r^*)$。

**数值核验.** `scripts/T1/T1_constants.py` §4：$\varepsilon=0,\ \delta=0.5,\ r^*=0.05$ 时 $T=$ `2.6389398`；$\delta=0.9$（单平面 36.46°）时为 `4.6647059`；$\varepsilon=0.0125$ 时为 `2.8331337`（以上均除以 $\eta\mu$）。`scripts/T1/T1_lock_dynamics.py` Part F（每组 6 条链、各 200 次写入，含坐标平面与多平面误差）：三组的最大残差为 `0.048250`、`0.043231`、`0.237758`，均不超过 $r^*$；`decoding errors = 0/1200`。

**推论 1.13（饱和读出下水平 mem 链接的锁定预算，F29 锁定部分）**【已证明】 设 v2.0 §3.1 第 2 条的
$$E_s^{\parallel,{\rm sat,mem}}=\tfrac{c^2}{2}\textstyle\sum_{e}w_{ij}(z)\|\Psi_{R_z}(\phi_i)-U_{ij}\Psi_{R_z}(\phi_j)\|^2,\qquad \Psi_R(\phi)=R\phi/\sqrt{R^2+\|\phi\|^2}。$$
假设 $\beta^{\rm mem}=\mu_U^{\rm mem}=0$，且每个头链接 $U_{ij}^{{\rm mem},(k)}$ 只出现在 $E^{\rm mem}_{\rm disc}$ 与本边项中。则沿整个耦合系统的任意轨道，$U_{ij}^{{\rm mem},(k)}$ 所受力矩都满足严格的 $\varepsilon_{ij}$-容许条件，其中 $\varepsilon_{ij}:=c^2w_{ij}(z)R_z^2/\mu$。轨道可以任意：$\phi,v,q$ 的历史、$N$、初速度、外驱 $J(t)$ 与 100× 浪涌都不受限制。若 $w(z)=4^zw_0$ 且 $R_z=2^{-z}R_0$，则 $\varepsilon_{ij}=c^2w_0R_0^2/\mu$ 与 $z$ 无关（v2.0 D.3(1)）。在标定值 $0.0125$ 下，定理 1.8 给出 $\limsup d_F\le s_-(0.0125)=0.0088398$。

**证明.** 由定义 $|\Psi_R(\phi)|=R|\phi|/\sqrt{R^2+|\phi|^2}<R$。头分块满足 $|[\Psi]_k|\le|\Psi|$。取 $x=[\Psi(\phi_i)]_k$、$y=[\Psi(\phi_j)]_k$、$\kappa=c^2w_{ij}$，用引理 1.4 即得。∎

这说明锁定预算不再依赖 v1.1 Thm 5.14 的最大值原理。F29 指出该原理在 Slot-1 处失效；就水平链接的锁定而言，这一失效不再构成威胁。但 F29 关于 $\|\phi^{\rm mem}\|$ 本身的界不在本章范围内。

**命题 1.14（垂直 RG 胞腔链接的预算，条件形式）**【需作者补充定义】 v2.0 §3.1 第 3 条只用文字规定 `mem` 垂直胞腔「对父子节点统一施加 $\Psi_{R_{z_c}}$」并采用方案 5A（$\phi_P^{(1),{\rm mem}}$ 精确代数跟踪），没有写出 `mem` 版 $E_{\rm RG}^\perp$ 的完整式；D.3(1) 据此声称垂直 $z=0\leftrightarrow1$ 浪涌同样被锁死在 $d_F=0.0088$。按这段文字的自然读法，可以证明以下条件结论。(i) 若 Slot-0 项为 $\frac{c^2}{2}\frac{w_\perp(z_P)}{4}\sum_c\|\Psi_{R_{z_c}}(\phi_P^{(0)})-U_{P,c}^{(0)}\Psi_{R_{z_c}}(\phi_c)\|^2$，则由引理 1.4，每条 $U_{P,c}^{(0)}$ 的预算为 $c^2w_\perp(z_P)R_{z_c}^2/(4\mu)$。若再按 v2.0 §2.2 取 $w_\perp(z)=4^zw_{\perp,0}$，且 $z_P=z_c+1$，则该预算等于 $c^2w_{\perp,0}R_0^2/\mu$，与 $z$ 无关。于是水平与垂直链接同时满足定理 1.8 的一个充分条件是 $c^2\max(w_0,w_{\perp,0})R_0^2<\varepsilon_{\rm prov}\mu$；D.3(1) 的垂直「$0.0088$」还需要 $w_{\perp,0}\le w_0$。(ii) 若方案 5A 将 $\phi_P^{(1)}$ 代数消去（精确跟踪），则小波项恒为零，对 $U_{P,c}^{(1)}$ 不施力矩。(iii) 若 $\phi_P^{(1)}$ 是未饱和的动力学变量（例如离散时间下跟踪不精确），则 $U_{P,c}^{(1)}$ 所受力矩为 $\frac{c^2w_\perp}{4}\|\operatorname{skew}(U^T\mathbf r\,\Psi_c^T)\|_F\le\frac{c^2w_\perp}{4\sqrt2}|\mathbf r|R$，其中 $\mathbf r$ 是小波残差，无先验界，因而锁定无保证。需要作者给出：`mem` 版 $E_{\rm RG}^\perp$ 的完整式、$w_{\perp,0}$ 与 $w_0$ 的关系、$\phi_P^{(1)}$ 是否为自由变量（以及离散实现中跟踪误差的界），以及垂直链接 $U_{P,c}^{\rm mem}$ 是否计入 $E^{\rm mem}_{\rm disc}$ 的边求和。第 3 章定义 3.1(b) 按同一读法补写了这一饱和垂直项（式 (3.2)，同样待作者确认），第 3 章推论 3.4 在该读法下得到同一预算 $c^2w_{\perp,0}R_0^2/\mu$，并给出无 5A、读法 S 时 Slot-1 链接的预算 $\tfrac74c^2w_{\perp,0}R_0^2/\mu$。

**数值核验.** 推论 1.13 与命题 1.14 的 (i) 都归结为引理 1.4，见 `scripts/T1/T1_proof_steps.py` Part 3。`scripts/T1/T1_lock_dynamics.py` Part B 在预算恰为 $0.0125$ 的秩一耦合下，最大平衡偏移为 `0.0088234`，不超过 $s_-(0.0125)=$ `0.0088398`，与 D.3(1) 的「$d_F=0.0088$」一致。

**对 v2.0 的修改建议.** 将 D.3(1) 改为：「**尺度不变力矩天花板**：对每个水平 `mem` 头链接，$\|\tau\|_F<c^2w_{ij}(z)R_z^2/\sqrt2$，与 $N$、初速度、外驱和瞬态尖峰无关；$w(z)=4^zw_0$、$R_z=2^{-z}R_0$ 时 $\varepsilon^{\max}_{\rm mem}=c^2w_0R_0^2/\mu_{\rm disc}$（推论 1.13）。标定值 $0.0125$ 下 $\limsup d_F\le s_-(0.0125)=0.00884$。垂直 RG 胞腔链接按命题 1.14 的读法预算为 $c^2w_{\perp,0}R_0^2/\mu_{\rm disc}$，需作者写出 `mem` 版 $E^\perp_{\rm RG}$ 的完整式，并确认 $w_{\perp,0}\le w_0$ 与垂直链接带 $E_{\rm disc}$（命题 1.14）。」IF5 行「与 $N$ 无关的绝对锁定」后加「（水平链接已证明；垂直链接待补定义）」。第 3 章 §3.8 (3)(5) 给出了 D.3 与 IF5 行的完整替换文字，数值与本条一致；合并时以第 3 章为准。

### 1.5 $\Delta_4$ 双边界

以下设 $Q\in\mathrm{SO}(d)$、$P\in B_d^+$、$M:=P^TQ$，转角为 $\theta_1,\dots,\theta_m$，$\theta_{\max}:=\max\theta_k$，$\varphi:=d_F(Q,P)/\sqrt2=(\sum\theta_k^2)^{1/2}$。由定义 1.1(b)，$\Delta_4(Q)=\Delta_4(M)$。记 $h(a):=2a(2-a)(1-a)^2=2c^2(1-c^2)$，其中 $c=1-a$。

**定理 1.15（前向界，v2.0 引理 B.2）**【已证明】
(a)（列界）对每个 $b$，$1-\sum_aM_{ab}^4\ge h(a_b)$，其中 $a_b:=1-M_{bb}$。
(b)（迹恒等式）$\sum_ba_b=d-\operatorname{tr}M=2\sum_k(1-\cos\theta_k)$。
(c) 若 $\varphi\le\pi/4$，则 $\Delta_4(Q)\ge\sin^2(2\varphi)$。
(d)（加细）若 $0<\theta_{\max}\le\pi/4$，则 $\Delta_4(Q)\ge N_{\rm eff}\sin^2(2\theta_{\max})$，其中 $N_{\rm eff}:=\frac{d-\operatorname{tr}M}{2(1-\cos\theta_{\max})}\ge1$。因此 $\Delta_4\ge\sin^2 2\theta_{\max}$。对转角均为 $\psi$ 的 $m$-平面旋转，无论取向如何都有 $\Delta_4\ge m\sin^22\psi$。
(c) 在单坐标平面上取等，(d) 在等角坐标多平面上取等。

**证明.** (a) 由 $\sum_{a\ne b}M_{ab}^4\le(1-M_{bb}^2)^2$ 得 $\sum_aM_{ab}^4\le1-2M_{bb}^2(1-M_{bb}^2)$。
(b) $\operatorname{tr}M=(d-2m)+2\sum\cos\theta_k$。
(d) $M_{bb}=e_b^T\operatorname{sym}(M)e_b\ge\cos\theta_{\max}$，所以 $a_b\in[0,\bar a']$，$\bar a':=1-\cos\theta_{\max}\le1-1/\sqrt2$。$h''=-4(6a^2-12a+5)<0$ 于 $a<1-1/\sqrt6=0.5918$，所以 $h$ 在 $[0,\bar a']$ 上凹，且 $h(0)=0$，故 $h(a)\ge\frac{a}{\bar a'}h(\bar a')$。求和得 $\Delta_4\ge\frac{\sum a_b}{\bar a'}h(\bar a')=N_{\rm eff}\sin^22\theta_{\max}$，因为 $h(\bar a')=\frac12\sin^22\theta_{\max}$。由 (b)，最大转角平面单独贡献 $2\bar a'$，所以 $N_{\rm eff}\ge1$。
(c) $f(t)=1-\cos\sqrt t$ 在 $[0,\pi^2]$ 上凹且 $f(0)=0$，因而次可加，所以 $\sum a_b\ge2(1-\cos\varphi)=:2\bar a\ge2\bar a'$。又 $h(a)/a$ 递减，于是 $\Delta_4\ge\sum a_b\cdot\frac{h(\bar a')}{\bar a'}\ge2\bar a\frac{h(\bar a)}{\bar a}=\sin^22\varphi$。∎

**数值核验.** `scripts/T1/T1_delta4.py` Part A 对 $d=3..16$、7 个 $\varphi$ 值做对抗极小化，$\min[\Delta_4-\sin^22\varphi]$ 的最坏值为 `-2.108e-15`（舍入）。Part A2 用 30000 个随机样本逐步检查，列界、次可加、$a_b\le1-\cos\varphi$、顶点不等式的最小松弛 $\ge$ `-5.551e-16`；$[0,1-1/\sqrt2]$ 上 $\max h''=$ `-8.000000`。Part A3（加细界）的随机最小松弛为 `-7.327e-15`，对抗最小松弛 $\ge$ `-1.30e-15`；等角坐标多平面 $m=2,3,4$ 时 `N_eff = 2.000000 / 3.000000 / 4.000000`，松弛均约 $10^{-15}$。

**定理 1.16（全局入域与解码一致性，v2.0 §4.2 第 2 条首款）**【已证明】 设 $Q\in\mathrm{SO}(d)$ 且 $\Delta_4(Q)<1$。记 $m_b:=\max_a|Q_{ab}|=\cos\beta_b$。
(a) $\sum_b\sin^2\beta_b\le\Delta_4(Q)<1$；对每个 $b$ 有 $\beta_b<\pi/4$，且第 $b$ 列的最大元行 $\pi(b)$ 唯一。
(b) $\pi$ 是置换。令 $(P_0)_{\pi(b),b}:=\operatorname{sign}Q_{\pi(b),b}$，则 $\det P_0=+1$，即 $P_0\in B_d^+$。
(c) $d_F(Q,P_0)<\pi/(2\sqrt2)$，即 $\varphi<\pi/4$。所以 $P_0$ 是唯一的最近晶体点，且以 $|Q_{ab}|$ 或 $Q_{ab}^2$ 为权的最大权指派（匈牙利算法）返回 $\pi$。
(d)（紧性）$\inf\{\Delta_4(Q):d_F(Q,B_d^+)\ge\pi/(2\sqrt2)\}=1$。该下确界在 45° 坐标旋转处取到；该点到 $I$ 与到 90° 旋转等距。
(e)（弦距解码半径，紧）对任意 $Q\in\mathrm{SO}(d)$ 与 $P\in B_d^+$（不需要 $\Delta_4(Q)<1$），若 $\|Q-P\|_F<\sqrt{4-2\sqrt2}=1.0823922$（特别地，若 $d_F(Q,P)<1.0823922$），则 $Q$ 每列的最大元唯一，列最大元带符号置换等于 $P$，匈牙利解码也返回 $P$ 的置换。常数是紧的：45° 坐标旋转 $R$ 满足 $\|R-I\|_F=\sqrt{4-2\sqrt2}$，其被转动的两列各有两个模为 $1/\sqrt2$ 的元。由于 $s_{\rm crit}=0.987787<1.0823922$，整个无载收缩域与锁定球都在此半径内。

**证明.** (a)(b) 分四步，次序不能颠倒。第一步：$\sum_aQ_{ab}^4\le m_b^2\sum_aQ_{ab}^2=m_b^2$，所以 $\Delta_4\ge\sum_b\sin^2\beta_b=:S$，从而 $S<1$。第二步（$\pi$ 是置换）：对每个 $b$ 任取一个最大元行 $\pi(b)$（唯一性在第三步证明）。若 $b\ne b'$ 而 $\pi(b)=\pi(b')=a$，则第 $a$ 行满足 $1\ge Q_{ab}^2+Q_{ab'}^2=2-\sin^2\beta_b-\sin^2\beta_{b'}\ge2-S>1$，矛盾。所以 $\pi$ 是单射，即置换，$P_0$ 有定义。第三步：令 $M:=P_0^TQ$。其第 $b$ 行是 $Q$ 的第 $\pi(b)$ 行乘以符号，且 $M_{bb}=\cos\beta_b$。$M$ 的行是单位向量，所以 $M_{ab}^2\le1-M_{aa}^2=\sin^2\beta_a$（$a\ne b$）。$M$ 的列也是单位向量，于是 $\sin^2\beta_b=\sum_{a\ne b}M_{ab}^2\le S-\sin^2\beta_b$，即 $\sin^2\beta_b\le S/2<\frac12$，$\beta_b<\pi/4$。第 $b$ 列其余元素的平方不超过 $\sin^2\beta_b<\frac12<m_b^2$，所以最大元唯一。第四步（$\det P_0=+1$）：若 $\det P_0=-1$，则 $\det M=-1$，$M$ 有特征值 $-1$，于是 $\operatorname{tr}M\le d-2$，即 $\sum_b(1-\cos\beta_b)\ge2$；但 $0\le\cos\beta_b\le1$ 给出 $1-\cos\beta_b\le\sin^2\beta_b$，故 $\sum_b(1-\cos\beta_b)\le S<1$，矛盾。
(c) 设 $\varphi\ge\pi/4$。若 $\varphi\le\pi$，由次可加得 $\sum a_b=2\sum(1-\cos\theta_k)\ge2(1-\cos\frac\pi4)$；若 $\varphi>\pi$，由 $1-\cos x\ge2x^2/\pi^2$ 也得到同样的结论。由于 $a_b=1-\cos\beta_b\in[0,1-1/\sqrt2]$，$h$ 在其上凹且递增，与定理 1.15(c) 相同的论证给出 $\Delta_4\ge2h(1-\frac1{\sqrt2})=1$，矛盾。匈牙利部分：$\sum_bw_{\sigma(b)b}\le\sum_b\max_aw_{ab}$，等号当且仅当 $\sigma=\pi$。
(d) 由 (c) 的逆否命题，加上实例 $\Delta_4(R_{45^\circ})=2-2(\cos^4\frac\pi4+\sin^4\frac\pi4)=1$。
(e) 令 $M:=P^TQ\in\mathrm{SO}(d)$，$S_b:=I-2e_be_b^T$。与 (b) 第四步同理，$\det(S_bM)=-1$，故 $S_bM$ 有特征值 $-1$，$\operatorname{tr}(S_bM)\le d-2$，即 $\sum_{c\ne b}M_{cc}-M_{bb}\le d-2$。这等价于
$$2(1-M_{bb})\le\textstyle\sum_c(1-M_{cc})=\frac12\|M-I\|_F^2=\frac12\|Q-P\|_F^2 .$$
于是 $\|Q-P\|_F^2<4-2\sqrt2$ 给出 $M_{bb}>1/\sqrt2$，从而 $\sum_{a\ne b}M_{ab}^2=1-M_{bb}^2<\frac12<M_{bb}^2$：$M$ 第 $b$ 列的最大元唯一，位于对角且为正。$Q=PM$ 只对 $M$ 的行做带符号置换，所以 $Q$ 第 $b$ 列的最大元位于 $P$ 第 $b$ 列非零元所在的行，符号与之相同。匈牙利部分同 (c)。最后，弦长不超过弧长给出 $\|Q-P\|_F\le d_F(Q,P)$（命题 1.17 的最后一步）。紧性：$\|R_{45^\circ}-I\|_F^2=2|e^{i\pi/4}-1|^2=4-2\sqrt2$。∎

**数值核验.** `scripts/T1/T1_delta4.py` Part B1：在球面 $d_F(Q,I)=\pi/(2\sqrt2)$ 上对抗极小化 $\Delta_4$，$d=2..16$ 均得 `min Delta4 = 1.000000000000000`。Part B2：40000 个随机 $Q$ 中有 17572 个满足 $\Delta_4<1$，其中置换、行列式、$\beta_b$、距离、匈牙利、前向界的失败数全为 `0`；样本中 $d_F/(\pi/(2\sqrt2))$ 最大为 `0.999921`。Part B3（$d\le5$ 暴力枚举最近点）一致率为 `2538/2538`。Part E 中 45° 坐标旋转给出 `Delta4 = 1.000000000000`，到 $I$ 与到 $R_{90}$ 的距离均为 `1.1107207345`。审稿脚本 `scripts/T1/T1_referee_checks.py` R5 在 45° 边界附近另取 6519 个 $\Delta_4<1$ 的样本，置换、行列式、距离、匈牙利四项失败数均为 `0`，$d_F/(\pi/(2\sqrt2))$ 最大为 `0.999999364`。R6 检验 (e)：20000 个随机 $M\in\mathrm{SO}(d)$（$d=2..12$）上 $\max_b2(1-M_{bb})-(d-\operatorname{tr}M)$ 的最大值为 `+6.661e-16`，对抗最大值为 `+5.995e-15`（均为舍入）；20000 个弦距在 $[0.3,1)\times\sqrt{4-2\sqrt2}$ 内的随机 $Q$ 中列最大元解码失败 `0` 次；弦距 $0.999\times\sqrt{4-2\sqrt2}$ 处对抗极小化的最小列间隙为 `1.1715e-03`，等于单平面的值；45° 旋转处弦距为 `1.0823922003`，列间隙为 `1.1e-16`（紧）。

**命题 1.17（逆向界）**【已证明】 对一切 $Q\in\mathrm{SO}(d)$ 与 $P\in B_d^+$：
$$\Delta_4(Q)\le4(d-\operatorname{tr}P^TQ)=2\|Q-P\|_F^2\le2\,d_F(Q,P)^2 .$$
$Q\ne P$ 时不等号严格成立；$\sup\Delta_4/d_F^2=2$ 只在 $d_F\to0$ 时逼近。

**证明.** 每列有 $\sum_aM_{ab}^4\ge M_{bb}^4$，且在 $[-1,1]$ 上 $1-x^4=(1-x)(1+x)(1+x^2)\le4(1-x)$。最后一步是弦长不超过弧长：$|e^{i\alpha}-1|\le|\alpha|$。∎

**数值核验.** `scripts/T1/T1_delta4.py` Part C：`max Delta4/(4(d - tr Q)) = 0.999999929735`，`max Delta4/d_F^2 = 1.999999826286`。坐标平面上，$d_F=10^{-3}$ 时比值为 `1.99999867`。

**引理 1.18（离流形传递，锐形式）**【已证明】 设 $X\in\mathbb R^{d\times d}$，$\det X>0$，$\delta:=\|X^TX-I\|_F<1$，极分解为 $X=QH$（$Q\in\mathrm{SO}(d)$，$H\succ0$），记 $M_X:=\|X\|_2$。则：
(a) $\|X-Q\|_F=\|H-I\|_F\le\dfrac{\delta}{1+\sigma_{\min}(X)}$，并且 $\|X-Q\|_F\le\eta_\perp(\delta):=1-\sqrt{1-\delta}=\dfrac{\delta}{1+\sqrt{1-\delta}}$。后一界是紧的：一个奇异值为 $\sqrt{1-\delta}$、其余为 1 时取等。
(b) $M_X\le M_\delta:=\sqrt{1+\delta}$。
(c) $|\Delta_4(X)-\Delta_4(Q)|\le\sqrt d\,(M_X^3+M_X^2+M_X+1)\,\|X-Q\|_F\le\epsilon_4(d,\delta):=\sqrt d\,(M_\delta^3+M_\delta^2+M_\delta+1)\,\eta_\perp(\delta)$。
$\epsilon_4(d,\delta)=2\sqrt d\,\delta\,(1+O(\delta))$，只依赖 $(d,\delta)$，且关于 $\delta$ 递增。$\delta=10^{-5}$ 时 $\epsilon_4=4.89903\times10^{-5}$（$d=6$）、$5.65691\times10^{-5}$（$d=8$）、$8.00008\times10^{-5}$（$d=16$）。若把 $\eta_\perp$ 取成 $\delta$ 本身，所得上界仍成立，但约松 2 倍；这在推论 1.19(iii) 中会使 $d_m=8,16$ 无法认证 IF1 的 $d_F<0.4936$。反过来，也不能把 $\eta_\perp$ 取成一阶近似 $\delta/2$ 而同时取 $M:=\max|X_{ab}|$：$X=(1-e)P$ 时左端与右端之比为 $1/(1-e/2)>1$。

**证明.** (a) 第一式来自 $H-I=(H^2-I)(H+I)^{-1}$。记 $X$ 的奇异值为 $\sigma_i=\sqrt{1+e_i}$，则 $\sum_ie_i^2=\delta^2$，$|e_i|\le\delta<1$。由 $\sqrt{1+e}+\sqrt{1-e}\le2$ 得 $|\sigma_i-1|\le f(|e_i|)$，其中 $f(x):=1-\sqrt{1-x}$。$f$ 在 $[0,1]$ 上凸且 $f(0)=0$，故 $f(x)/x$ 不减，$f(|e_i|)\le|e_i|\,f(\delta)/\delta$。于是 $\|H-I\|_F^2=\sum_i(\sigma_i-1)^2\le(f(\delta)/\delta)^2\sum_ie_i^2=f(\delta)^2$。(b) $\sigma_{\max}^2=1+e_{\max}\le1+\delta$。(c) 先写 $\Delta_4(Q)-\Delta_4(X)=\sum(X-Q)\odot(X^{\odot3}+X^{\odot2}\odot Q+X\odot Q^{\odot2}+Q^{\odot3})$，再用 Cauchy–Schwarz。由 $|X_{ab}|\le M_X$、$|Q_{ab}|\le1$ 与 $\|X\|_F^2\le dM_X^2$，四项分别满足 $\|Q^{\odot3}\|_F^2\le\sum Q^2=d$、$\|X\odot Q^{\odot2}\|_F^2\le M_X^2d$、$\|X^{\odot2}\odot Q\|_F^2\le M_X^4d$、$\|X^{\odot3}\|_F^2\le M_X^4\|X\|_F^2\le M_X^6d$。第二个不等号由 (a)(b) 与 $M\mapsto M^3+M^2+M+1$ 的单调性得到。∎

**数值核验.** `scripts/T1/T1_delta4.py` Part D（20000 个样本，$d\le16$，扰动 $10^{-8}..10^{-1}$）：(c) 中第一个不等号的比值最大为 `0.9977`（$\le1$）；`max ||X - Q||_F / ||X^T X - I||_F = 0.5697`。`scripts/T1/T1_referee_checks.py` R4（20000 个样本，$d=2..16$）：$|\Delta_4(X)-\Delta_4(Q)|/\epsilon_4(d,\delta)$ 最大为 `0.999912`；在 $\delta\ge10^{-6}$ 的 15180 个样本上 $\|X-Q\|_F/\eta_\perp(\delta)$ 最大为 `1.000000001`（等号族，$10^{-9}$ 为 SVD 舍入）。$X=(1\pm10^{-5})P$（$d=8$）时锐界的比值为 `0.999953` 与 `0.999933`，而 $\eta_\perp:=\delta$、$M:=1$ 的比值只有 `0.500005` 与 `0.499995`；$\eta_\perp:=\delta/2$、$M:=\max|X_{ab}|$ 在 $X=(1-10^{-5})P$ 与 $X=(1-0.05)P$ 时比值为 `1.000005` 与 `1.025641`，确实不成立。$\epsilon_4$ 的数值见 `scripts/T1/T1_constants.py` §5。

**推论 1.19（门控阈值换算，IF1）**【已证明】 设 $\det X>0$，$\delta:=\|X^TX-I\|_F\le\delta_{\rm inv}<1$，$Q$ 为 $X$ 的极因子，$\epsilon_4:=\epsilon_4(d,\delta_{\rm inv})$ 如引理 1.18。
(i)（入口）若 $\Delta_4(X)\le0.960-\epsilon_4$，则 $\Delta_4(Q)\le0.96$，列最大元解码 $P_0\in B_d^+$，且 $d_F(Q,P_0)\le\arcsin(\sqrt{0.96})/\sqrt2=0.968339183$。该值小于 $s_{\rm crit}$，余量为 $0.019448$。能证明 $d_F<s_{\rm crit}$ 的最大门限是 $\sin^22\varphi_{\rm crit}=0.9700778$。若另有 $\delta<1-(1-\gamma)^2=0.0280899$，其中 $\gamma:=\frac12(\sqrt{0.52}-\sqrt{0.48})=0.0141450$，则直接对 $X$ 取列最大元及其符号，得到同一 $P_0$。
(ii)（无载再生）从 $Q$ 出发的连续时间无载流留在 $\bar B(P_0,0.968339183)$ 内并收敛到 $P_0$，且在 $T:=\frac{\sqrt2}{\eta\mu}\int_{s_{\rm exit,conv}}^{0.968339183}\frac{ds}{\Gamma(s)}$ 内到达 $d_F\le s_{\rm exit,conv}$（见 (iv)）。$\epsilon_4=0$ 时 $T=2.7633041/(\eta\mu)$；$d\le16$、$\delta_{\rm inv}=10^{-5}$ 时 $T\le2.7634351/(\eta\mu)$。
(iii)（退出认证）若 $\Delta_4(X)\le0.413$，则 $d_F(Q,P_0)\le\arcsin\sqrt{0.413+\epsilon_4}/\sqrt2$，且 $\theta_{\max}\le\frac12\arcsin\sqrt{0.413+\epsilon_4}$。$\epsilon_4=0$ 时两者分别为 $0.49352735$ 与 $19.994883^\circ$；$d\le16$、$\delta_{\rm inv}=10^{-5}$ 时为 $0.4935848$ 与 $19.99721^\circ$。由此认证推出 IF1 的 $d_F<0.4936$ 当且仅当 $\epsilon_4<\sin^2(0.4936\sqrt2)-0.413=1.011786\times10^{-4}$；推出 $\theta_{\max}<20^\circ$ 当且仅当 $\epsilon_4<\sin^240^\circ-0.413=1.759112\times10^{-4}$。锐 $\epsilon_4$ 在 $d\le16$、$\delta_{\rm inv}=10^{-5}$ 时两项都满足。
(iv)（退出保证）$d_F(Q,P_0)\le s_{\rm exit,conv}:=\sqrt{(0.413-\epsilon_4)/2}$ 蕴含 $\Delta_4(X)\le0.413$；$\epsilon_4=0$ 时 $s_{\rm exit,conv}=0.4544227$，$d=16$、$\delta_{\rm inv}=10^{-5}$ 时为 $0.4543787$。
(v)（等角多平面放行角）门 $\Delta_4\le0.96$ 放行的等角 $m$-平面转角上限为 $\psi\le\frac12\arcsin\sqrt{0.96/m}$：$m=2$ 时 $21.926889^\circ$，$m=3$ 时 $17.224951^\circ$，$m=4$ 时 $14.666937^\circ$，$m=8$ 时 $10.133951^\circ$。坐标取向恰好取到这些值，其他取向放行得更少。

**证明.** (i) 用引理 1.18、定理 1.16 与 1.15(c)。直接解码：由定理 1.16 证明的第三步，$\sin^2\beta_b\le\Delta_4(Q)/2\le0.48$，所以 $|Q_{\pi(b)b}|\ge\sqrt{0.52}$，而第 $b$ 列其余元素的绝对值 $\le\sqrt{0.48}$。又 $\max_{ab}|X_{ab}-Q_{ab}|\le\|X-Q\|_F\le\eta_\perp(\delta)<\eta_\perp(1-(1-\gamma)^2)=\gamma$（引理 1.18(a)，$\eta_\perp$ 递增），小于间隙之半，所以最大元的位置与符号都不变。(ii) 用定理 1.8（$\varepsilon=0$）与推论 1.11。(iii) $\Delta_4(Q)\le0.413+\epsilon_4<1$，由定理 1.16(c) 得 $\varphi<\pi/4$，再用定理 1.15(c)(d)，其中 $N_{\rm eff}\ge1$。(iv) 用命题 1.17。(v) 用定理 1.15(d)，此时 $N_{\rm eff}=m$。∎

**数值核验.** `scripts/T1/T1_constants.py` §5 输出 `0.968339183303125`、`0.4935273489504121`、`19.99488261284179` deg、`0.4544227107000705`，`max eps_4 ... certifying theta_max < 20 deg = 0.0001759111665` 与 `largest eps_4 keeping the IF1 claim d_F < 0.4936 ... = 0.000101179`。同一节按锐形式给出 $d=16$ 的 `eps_4 = 8.00008e-5; s_exit,conv = ... = 0.4543787; exit certificate d_F <= 0.49358479, theta_max <= 19.99721 deg; IF1 d_F < 0.4936: True`（$d=6,8$ 亦为 `True`）；按 $\eta_\perp=\delta$、$M=1$ 的松形式，$d=8,16$ 为 `IF1 d_F < 0.4936: False`。`scripts/T1/T1_referee_checks.py` R1 独立复算这些数，并给出 `T(0.968339 -> 0.4544227) = 2.763304117`、`T(0.968339 -> s_exit(d=16, sharp)) = 2.763435042`（单位 $1/(\eta\mu)$）。`scripts/T1/T1_delta4.py` Part A3 在 $d=8$ 上对取向做极小化：$m=3$ 与 $m=4$ 在放行角处的最小 $\Delta_4$ 均为 `0.960000`，等于坐标取向的值。`scripts/T1/T1_delta4.py` Part D2（$X=Q(I+S)$，$S$ 对称，取对抗方向并缩放到较弱条件 $\|X^TX-I\|_F=0.999\times0.014145$）：直接解码与极因子解码 `mismatches 0/7972`；样本中最小列间隙为 `0.144062`，远大于证明所用下界 `0.028290`。`scripts/T1/T1_referee_checks.py` R7 在锐门限 $\delta=0.999\times0.0280899$ 下重做对抗构造：不一致 `0/5198`，且 $\|X-Q\|_F/\eta_\perp(\delta)$ 最大为 `0.999659`。

**对 v2.0 的修改建议.** 将 §4.2 第 2 条替换为：「**$\Delta_4$ 全局双边三明治（定理 1.15–1.17、引理 1.18）**：(1) 全局入域：$\Delta_4(Q)<1\Rightarrow$ 列最大元带符号置换 $P_0\in B_d^+$，$d_F(Q,P_0)<\pi/(2\sqrt2)$，$P_0$ 为唯一最近晶体点，且与匈牙利解码一致；阈值 1 是紧的：$\inf\{\Delta_4:d_F(Q,B_d^+)\ge\pi/(2\sqrt2)\}=1$，在 45° 坐标旋转处取到。(2) 前向界：$\Delta_4(Q)\ge\sin^2(2\varphi)$，且 $\Delta_4(Q)\ge N_{\rm eff}\sin^2(2\theta_{\max})$；故 $\Delta_4(Q)\le0.960\Rightarrow d_F\le0.9683392<s_{\rm crit}$；$\Delta_4(X)\le0.413\Rightarrow d_F\le\arcsin\sqrt{0.413+\epsilon_4}/\sqrt2$ 且 $\theta_{\max}\le\frac12\arcsin\sqrt{0.413+\epsilon_4}$，在 $d_m\le16$、$\delta_{\rm inv}=10^{-5}$ 时即 $d_F\le0.493585$、$\theta_{\max}\le19.9973^\circ$。(3) 逆向界：$\Delta_4(Q)\le4(d-\operatorname{tr}P^TQ)=2\|Q-P\|_F^2\le2d_F^2$，上确界 2 仅在 $d_F\to0$ 时逼近；故 $d_F\le s_{\rm exit,conv}=\sqrt{(0.413-\epsilon_4)/2}$（$d_m=16$ 时 $=0.454379$）必触发退出门。(4) 离流形传递：$\delta_\perp(X):=\|X^TX-I\|_F$，$\eta_\perp(\delta):=1-\sqrt{1-\delta}$，$M_\delta:=\sqrt{1+\delta}\ge\|X\|_2$，$\epsilon_4(d,\delta):=\sqrt d(M_\delta^3+M_\delta^2+M_\delta+1)\eta_\perp(\delta)$；$\delta_{\rm inv}=10^{-5}$ 时 $\epsilon_4\le8.0001\times10^{-5}$（$d\le16$）。(5) 解码：$\|Q-P\|_F<\sqrt{4-2\sqrt2}=1.0823922$ 时列最大元解码返回 $P$，常数是紧的。」§4.2 第 1 条的 $\epsilon_4(d,\delta)$ 定义应同步写成 (4) 的形式（命题 1.21）。§9 IF1 行的「蕴含 $d_F<0.4936\wedge\theta_{\max}<20^\circ$」后加「（$d_m\le16$、$\delta_{\rm inv}=10^{-5}$；一般地，$d_F$ 部分需 $\epsilon_4<1.0117\times10^{-4}$，$\theta_{\max}$ 部分需 $\epsilon_4<1.7591\times10^{-4}$）」。§10.2 第 4 条的「$17.23^\circ$」「$14.66^\circ$」改为「$17.22^\circ$」「$14.67^\circ$（对任意取向成立，坐标取向时取等）」。

### 1.6 v2.0 数值逐项核对

**命题 1.20（v2.0 中与本章相关的数值）**【v2.0 原陈述有误，已更正】 逐项核对结果如下表；依据为推论 1.7、定理 1.15–1.16、推论 1.13/1.19 与脚本输出。

| v2.0 位置 | 原文 | 核验值 | 结论 |
|:--|:--|:--|:--|
| §1、§4.1 | $\varepsilon_{\rm prov}=0.48960496$，全维数 | 0.48960496045（定理 1.5/1.8） | 正确，现已证明 |
| §4.1 | $\varphi_{\rm opt}=21.6286^\circ$，$s_{\rm opt}=0.533852$ | 21.62859042°，0.53385164 | 正确 |
| §4.1 | $\pi/8$ 界 0.48853449 | $\frac{1+\sqrt2}4-\frac{(2-\sqrt2)\pi}{16}=0.48853449253$ | 正确，建议给出闭式 |
| §4.1 | $\varphi_{\rm crit}=40.0192^\circ$ | 40.01942517° | **有误**，应为 40.0194° |
| §4.1 | $s_{\rm crit}=0.987787<1.1107$ | 0.98778678 | 正确 |
| §4.1 | 「线性紧界」$1.090373\varepsilon$ | 斜率 1.0903722063 | 作为上界正确；「紧」须删去（推论 1.7） |
| §4.1 | 「永久锁定」 | 定理 1.8 | 须按注 1.8.1 限定含义 |
| §4.2(2) | $\min_{\varphi\ge45^\circ}\Delta_4=1.000071\ge1$ | 恰为 1，于 45° 坐标旋转处取到 | **有误**（优化未收敛），应为「$=1$（可达）」 |
| §4.2(2) | $\Delta_4\le0.960\Rightarrow d_F\le0.968339$ | 0.968339183 | 正确，但须先用入域引理保证 $\varphi\le\pi/4$；作为上界引用时应向上取整为 0.9683392 |
| §4.2(1) | $\epsilon_4(d,\delta)$ 中的 $\eta_\perp(\delta)$、$M_X$ | 未定义 | 需补定义，见命题 1.21 |
| §4.2(2) | $\Delta_4\le0.413\Rightarrow d_F<0.493649$ | 0.49352735（$\epsilon_4=0$）；0.4935848（$d_m\le16$，锐 $\epsilon_4$）；0.493649 对应 $\epsilon_4\le1.694\times10^{-4}$ | 作为上界成立但偏松；因 $0.493649>0.4936$，它推不出 IF1 的 $d_F<0.4936$，建议改为 0.493585 |
| §4.2(2) | $\theta_{\max}<20.0^\circ$ | 19.99488°（$\epsilon_4=0$）；19.99721°（$d_m\le16$） | 正确，前提 $\epsilon_4<1.7591\times10^{-4}$ |
| §4.2(2) | 最大实测比 $1.999966\le2.0$ | 上确界 2，不可达 | 正确，应注明上确界 |
| §4.2(2) | $s_{\rm exit,conv}\approx0.454379$ | 0.4543787（$d_m=16$，锐 $\epsilon_4=8.00008\times10^{-5}$）；0.4544227（$\epsilon_4=0$） | 正确（锐读法，取 $d_m=16$）；须写明 $\eta_\perp$、$M_\delta$ 与所取的 $d$ |
| §4.2(3) | $(8/7)^{1/4}\operatorname{diag}(R(45^\circ),I_4)$ 被 $\delta_\perp$ 拒 | $d=6$ 时 $\Delta_4=2/7$；常数 $(8/7)^{1/4}$ 恰使 $I_6$（$d=8$）时 $\Delta_4=0$ | 结论正确；建议改为 $I_6$（$d_m=8$），体现 $\Delta_4=0$ 的完美欺骗 |
| §10.2(4) | 3-平面 $17.23^\circ$，4-平面 $14.66^\circ$ | 17.224951°，14.666937° | 舍入**有误**：应为 17.22°、14.67° |
| §3.1 D.3(1)、IF5 | $\varepsilon=0.0125$ 时 $d_F=0.0088$ | $s_-(0.0125)=0.0088398$；数值最坏 0.0088234 | 作为上界正确（水平链接，推论 1.13） |
| §9 IF1 | $d_F<0.4936\wedge\theta_{\max}<20^\circ$ | 0.4935848，19.99721°（$d_m\le16$，锐 $\epsilon_4$） | 正确；但须 $\epsilon_4<1.0117\times10^{-4}$。按 $\epsilon_4=4\sqrt d\,\delta$ 的松读法，$d_m=8,16$ 时 $d_F$ 部分不成立 |

**证明.** 见表中所引结果；数值来自 `scripts/T1/T1_constants.py` §1、§5、§6，`scripts/T1/T1_delta4.py` Part E 与 `scripts/T1/T1_referee_checks.py` R1。∎

**命题 1.21（$\epsilon_4$ 的定义缺口与 v2.0 数值的复原）**【需作者补充定义】 v2.0 §4.2 第 1 条写 $\epsilon_4(d,\delta):=\sqrt d(M_X^3+M_X^2+M_X+1)\eta_\perp(\delta)$，但没有定义 $\eta_\perp(\delta)$ 与 $M_X$；记号 $\epsilon_4(d,\delta)$ 要求它只依赖 $(d,\delta)$，而 $M_X$ 依赖 $X$。$\delta_\perp$ 的范数可由同条的 $\delta_\perp(T_2)\le\|A\|_F^4/(8\sqrt2)$ 与 $\delta_2(T_2)\le\|A\|_F^4/16$ 推定为 $\|X^TX-I\|_F$（$\delta_2$ 是谱范数版本），但也没有明文定义。按引理 1.18 的锐读法（$\eta_\perp(\delta)=1-\sqrt{1-\delta}$，$M_X\le M_\delta=\sqrt{1+\delta}$），$\delta_{\rm inv}=10^{-5}$、$d_m=16$ 给出 $\epsilon_4=8.00008\times10^{-5}$ 与 $s_{\rm exit,conv}=0.4543787$，与 v2.0 的 $0.454379$ 六位一致（由舍入区间反推 $\epsilon_4\in[7.854,8.036]\times10^{-5}$）。此时退出认证为 $d_F\le0.4935848$、$\theta_{\max}\le19.99721^\circ$，IF1 两项都成立。v2.0 的 $0.493649$ 对应 $\epsilon_4\in[1.6872,1.7012]\times10^{-4}$，任何自然读法都复原不出它（例如 $4\sqrt d\,\delta$ 在 $d=16$ 时给出 $0.4936422$）；它是有效但偏松的上界。另一读法 $\eta_\perp:=\delta$、$M:=1$（即 $\epsilon_4=4\sqrt d\,\delta$）只在 $d=4$ 时复原 $0.454379$，比锐读法松约 2 倍，并且在 $d_m=8,16$ 时无法认证 IF1 的 $d_F<0.4936$。建议作者在 §4.2 第 1 条写明 $\delta_\perp:=\|X^TX-I\|_F$、$\eta_\perp(\delta):=1-\sqrt{1-\delta}$、$M_\delta:=\sqrt{1+\delta}$，注明数值取 $d=\max d_m=16$，并把 $0.493649$ 改为 $0.493585$。

**数值核验.** `scripts/T1/T1_constants.py` §5 与 `scripts/T1/T1_referee_checks.py` R1 分别列出锐、松两种读法在 $d=4,6,8,16$ 的 $\epsilon_4$、$s_{\rm exit,conv}$、退出认证与 IF1 判定，以及两个反推区间 `7.854e-5 .. 8.0357e-5`、`0.00016872 .. 0.00017012`；R4 显示松读法在 $X=(1\pm10^{-5})P$ 时只被用到一半（比值 `0.500005`）。

### 1.7 与 v1.1 的关系、锐阈值猜想与推荐表述

**命题 1.22（坐标平面极小性的部分结果）**【已证明】
(a) 若 $\Omega$ 由互不相交的坐标平面组成（$\Omega=\frac1{\sqrt2}\sum_kt_kE_{p_kq_k}$，$E_{pq}:=e_pe_q^T-e_qe_p^T$，各平面互不相交，$\sum_kt_k^2=1$，不妨 $t_k\ge0$），则 $R(\sqrt2\varphi;\Omega)=\frac1{2\sqrt2}\sum_kt_k\sin(4\varphi t_k)\ge\frac{\sin4\varphi}{2\sqrt2}=R_{\rm coord}(\varphi)$，$\varphi\le\pi/4$。
(b)（主阶）$\Delta_4(e^{s\Omega})=2s^2-Q_4(\Omega)s^4+O(s^6)$，从而 $R=s-Q_4s^3+O(s^5)$。其中 $Q_4=\frac16\operatorname{tr}\Omega^4+\frac32\sum_b\sigma_b^4+\sum_{a\ne b}\Omega_{ab}^4\le\frac43$，等号当且仅当 $\Omega$ 为单坐标平面。因此对每个非坐标平面方向，$R>R_{\rm coord}$ 对充分小的 $s$ 成立。
(c) 定理 1.5 在 $s_*=\pi/(4\sqrt2)$ 处给出 v1.1 (3.27) 右端的 $97.707\%$。

**证明.** (a) $U$ 是平面旋转的直和，$\Delta_4=\sum_k\sin^2(2\varphi t_k)$；再用 $\sin(4\varphi t)\ge t\sin4\varphi$ 与 $\sum t_k^2=1$。(b) 记 $U=e^{s\Omega}$，$\sigma_b^2:=\sum_a\Omega_{ab}^2=-(\Omega^2)_{bb}$。奇数次幂 $\Omega^{2j+1}$ 反对称，对角为零，所以 $U_{bb}=1-\frac{s^2}2\sigma_b^2+\frac{s^4}{24}(\Omega^4)_{bb}+O(s^6)$；而 $U_{ab}=s\Omega_{ab}+O(s^2)$（$a\ne b$）。由 $\sum_b\sigma_b^2=1$ 得 $\sum_bU_{bb}^4=d-2s^2+s^4\big(\frac16\operatorname{tr}\Omega^4+\frac32\sum_b\sigma_b^4\big)+O(s^6)$，另有 $\sum_{a\ne b}U_{ab}^4=s^4\sum_{a\ne b}\Omega_{ab}^4+O(s^5)$。$\Delta_4$ 是 $s$ 的偶函数（$\Delta_4(U^T)=\Delta_4(U)$），所以余项为 $O(s^6)$；再由 $R=\frac14\,d\Delta_4/ds$ 得 $R$ 的展开。三项分别满足 $\operatorname{tr}\Omega^4=2\sum\theta_k^4\le\frac12$、$\sum\sigma_b^4\le\max_b\sigma_b^2\le\|\Omega\|_2^2\le\frac12$、$\sum_{a\ne b}\Omega_{ab}^4\le\max\Omega_{ab}^2\le\frac12$，合计 $\frac1{12}+\frac34+\frac12=\frac43$；三处同时取等迫使 $\Omega$ 为单坐标平面。(c) 见推论 1.7 的表。∎

**数值核验.** `scripts/T1/T1_proof_steps.py` Part 7：$s^4$ 系数公式与数值的差 $\le$ `5.23e-07`；对抗 $\max Q_4=$ `1.333333333333`；多坐标平面情形的最小松弛为 `+0.00e+00`。

**猜想 1.23（坐标平面极小性 / 锐阈值 1/2）**【数值支持，未证明】 对一切 $d\ge2$、单位 $\Omega$ 与 $\varphi\in[0,\pi/4]$，有 $R(\sqrt2\varphi;\Omega)\ge\sin(4\varphi)/(2\sqrt2)$。若成立，将得到以下结论。v1.1 (3.27) 是它在 $\varphi=\pi/8$ 处的特例，于是全方向锁定阈值为 $1/2$、锁定半径为 $\pi/(4\sqrt2)$。$s_-^{\rm sharp}(\varepsilon)=\arcsin(2\varepsilon)/(2\sqrt2)$。所有方向的无载盆半径都是 $\pi/(2\sqrt2)$。数值支持来自三方面。`scripts/T1/T1_radial_adversarial.py` Part B 在 $d=3..16$、$\varphi\in[0.05,0.7844]$ 上的最坏 $\min_\Omega(R-R_{\rm coord})$ 为 `-2.26e-16`（舍入），极小点为坐标平面；评审 A03/C12 在 $d=3..12$、$\varphi=\pi/8$ 处得到同样结果。`scripts/T1/T1_lock_dynamics.py` Part A 在最坏径向力矩下，$\varepsilon=0.495$、$0.499$ 仍锁定（最终 $r=$ `0.509898`、`0.533331`），$\varepsilon=0.55$ 逃逸（`max_t r(t) - s_opt = +2.266e+00`，解码失败）。

**猜想 1.24（唯一性延伸到 $\varepsilon_{\rm prov}$）**【数值支持，未证明】 对秩一冻结耦合，当 $\varepsilon\in[\varepsilon_{\rm uniq},\varepsilon_{\rm prov})$ 时，$B(P,s_+(\varepsilon))$ 内的临界点唯一。支持证据：`scripts/T1/T1_lock_dynamics.py` Part C 在 $\varepsilon=0.48,0.489$ 时只得到 1 个极限（同一部分的 $\varepsilon=0.477<\varepsilon_{\rm uniq}$ 属已证范围，只作对照）。凸性方法本身不足以证明它：即使用数值上精确的 Hessian 下界 $\cos4\varphi$，凸性方法也只能到 $\varepsilon\approx0.4803$（`scripts/T1/T1_referee_checks.py` R1：`0.480292814157`）。需要指标/度数论证或更细的径向导数界。

**评审项状态.**
- A03 与 C12：以 $\varepsilon_{\rm prov}=0.4896$ 的形式**关闭**（确定性连续时间动力学，准入 $d_F(U(0),P)\le s_{\rm opt}$），对一切 $d\ge2$ 与一切取向成立（定理 1.5、1.8），不依赖采样。v1.1 用 Haar 随机采样「确认」(3.27) 之所以无效，是因为 (3.27) 的下确界取在坐标平面这一零测集上（C12）；定理 1.5 是逐方向的解析界，不受此影响。
- 锐阈值 $1/2$ 在一般方向上仍**开放**。它可由 v1.1 (3.27) 推出（经 v1.1 A.7(3) 的论证），而 (3.27) 是猜想 1.23 在 $\varphi=\pi/8$ 的特例；反方向的蕴含未证明。偏移限于单个坐标平面（物质向量也在该不变平面内）时，阈值 $1/2$ 由 v1.1 Thm 3.14 第 2 部分（PDF 渲染第 3 项；证明 A.7(2)）精确给出。
- G33：由命题 1.9 更正（含 0.765 换算）。C13：由推论 1.12 以 $d_F$ 形式关闭，限于连续时间；离散实现（再生期间空载）见第 2 章定理 2.8 与推论 2.9。F29（锁定部分）：水平链接由推论 1.13 关闭，垂直链接待命题 1.14 的定义。

**推荐表述（摘要与贡献 2）.** 「我们证明：对任意维数 $d_m\ge2$ 与任意物质取向，只要作用于 `mem` 链接的外力矩预算 $\varepsilon_{\rm mem}<\varepsilon_{\rm prov}\approx0.4896$，且链接初始位于以晶体点为心、半径 $s_{\rm opt}\approx0.5339$ 的测地球内，$\ell_4$ 晶体势就在确定性连续时间动力学下全方向锁定该链接：链接永不离开该球，离散指针恒定，渐近偏移不超过 $s_-(\varepsilon)\le1.0904\,\varepsilon$。当偏移限于单个坐标平面（该平面不变）时阈值为精确的 $1/2$；一般方向上的 $1/2$ 可由 v1.1 的内向捕获不等式 (3.27) 推出，该不等式（坐标平面极小性猜想在 $\pi/8$ 处的特例）经 $d\le16$ 的对抗数值强力支持，但尚未证明。」v1.1 中「unconditional」「exact」「closed」等措辞应相应改为上述限定形式。

### 1.8 脚本与复现

全部脚本可在任意工作目录运行（`OMP_NUM_THREADS=1 python3 -I <script>`），单进程，各自耗时约 1–140 s，只写 stdout。

- `scripts/T1/T1lib.py`：共享函数，包括 $k,g,\Gamma,H_{\rm lb}$、$d_F$、$\Delta_4$、径向力及其精确梯度（基于 `expm_frechet`）、Hessian 矩阵、秩一耦合梯度。
- `scripts/T1/T1_constants.py`：mpmath 40 位常数，包括 $s_\pm$ 表、$\varepsilon_{\rm uniq}$、收缩时间、写入–再生时间、$\Delta_4$ 阈值换算、IF1 的两个 $\epsilon_4$ 容差，以及 $\epsilon_4$ 的锐、松两种读法在 $d=4,6,8,16$ 的取值（§5，审稿时按引理 1.18 更新）。
- `scripts/T1/T1_radial_adversarial.py`：对 $R-g$ 与 $R-R_{\rm coord}$ 做对抗极小化，$d=3..16$。
- `scripts/T1/T1_proof_steps.py`：逐个检查定理 1.5、引理 1.4/1.6、命题 1.9 的中间不等式，以及曲率、间距与命题 1.22。
- `scripts/T1/T1_delta4.py`：前向界、加细界、入域引理、匈牙利一致性、逆向界、离流形传递、直接解码一致性与 v2.0 实例。
- `scripts/T1/T1_lock_dynamics.py`：锁定动力学，包括最坏力矩、冻结与时变物质场、唯一性多起点、无载比较与写入–再生链。
- `scripts/T1/T1_referee_checks.py`：审稿用独立实现，不调用 `scripts/T1/T1lib.py`。R1 复算常数与 $\epsilon_4$ 的两种读法；R2 对 $R-g$ 做对抗检验（含 $d=2$ 与域外失效）；R3 检验 Hessian 下界与 $\cos4\varphi$；R4 检验锐传递引理；R5 检验入域引理的边界；R6 检验弦距解码半径（定理 1.16(e)）；R7 检验锐门限下的直接解码。
