## 第 2 章 再生链：全方向收缩、写入–再生–退出门协议与离散 $T_2+\mathrm{NS}$ 步数证书

本章处理评审条目 C13、E22、G33，对应 v1.1 的 Thm 3.15（证明 A.8，条件 (3.29)）、Thm 5.2(c)（证明 B.1(c)）以及 Thm 6.8 第 3 项（证明 C.7）；同时处理 v2.0 的 §4.1 第 2–3 条、§4.2（重点是第 4 条的步数）以及 §9 接口 IF1+IF2。v1.1 的“无限时域误差不累积”有两处缺口：其一，它假设斜向轨迹至少以坐标平面的速率收缩，而这一点从未被证明（C13）；其二，它的递推条件有代数错误，并且缺少再生时间条件（E22、G33）。

本章的新内容如下。

- **(i) 全方向收缩.** 由第 1 章的锁定不等式 $R\ge g$ 得到无条件的全方向连续收缩定理（定理 2.4）与有载版本（定理 2.6），两者都给出显式时间界和渐近精确速率 $\eta\mu$。
- **(ii) 写入–再生–退出门（WRE）协议.** 定理 2.8 是一个无限时域定理，给出显式的可容许写入界 $\delta_{\rm adm}=s_{\rm acc}-s_{\rm out}\ge0.199177$；fail-safe 区 $r+\delta<1.253102$，区内不会静默出错；以及一个构造，说明该阈值在 $1.5\times10^{-4}$ 之内尖锐：超出后存在门控无法察觉的错误晶点。推论 2.9 补上 v1.1 缺失的再生时间条件。
- **(iii) 离散步数证书.** 命题 2.14 给出严格的离散 $T_2+\mathrm{NS}$ 单步证书；定理 2.15 用区间算术验证最坏步数，并由两套独立实现给出相同计数。结论：v2.0 的 309/308 步成立但偏松，证明值为 147 步；改进的三壳调度可证 33 步。每步实现误差预算 $\beta$ 的阈值也已给出（在 $10^{-7}$ 网格上确定，每个阈值点都由区间算术验证）：$\beta\le1.2\times10^{-6}$（v2.0 调度）/ $7.5\times10^{-6}$（三壳）时步数与退出界都不变，$\beta\le2.19\times10^{-5}$ 时（三壳；v2.0 调度只在 $\beta=2\times10^{-5}$ 处验证）退出仍蕴含 $\theta_{\max}<20^\circ$。
- **(iv) 其余内容.** 对抗模拟与 FP32 复现（命题 2.17，FP32 部分改用入口门可容许的初态；另测得：到晶点距离 $\gtrsim10^{-2}$ 的态在 FP16/BF16 下的存储舍入地板已高于 $\delta_{\rm inv}$），v2.0 常数核对（命题 2.18），$\epsilon_4$ 读法与维数推广（命题 2.20），以及对 v1.1 / v2.0 相关条文的替换文本（§2.7）。

**与第 1 章的关系.** 引理 2.2 汇集第 1 章定理 1.5、1.15、1.16 与命题 1.17。定理 2.4 是第 1 章推论 1.11 的加强，增补了渐近精确的 $K(s_0)$ 形式。定理 2.6 与第 1 章定理 1.8 内容基本相同（(d) 的门控阈值是本章补充的），载荷归一化也相同（第 1 章定义 1.3）。推论 2.9 的连续有载情形即第 1 章推论 1.12。猜想 2.16 即第 1 章猜想 1.23，其等角 $k$ 平面特例见第 1 章命题 1.22。合并稿中这些结果可只保留一处证明，另一处引用；本章保留短证明，以便独立阅读。本章 $\epsilon_4$ 的读法与第 1 章引理 1.18 相同（$\eta_\perp(\delta)=1-\sqrt{1-\delta}$，$M=\sqrt{1+\delta}$）；较松的读法 $\eta_\perp=\delta$ 也严格，它对本章常数与步数的影响见命题 2.20。

所有脚本位于 `scripts/T2/`，可在任意工作目录下以 `OMP_NUM_THREADS=1 python3 -I <file>.py` 运行。文件名以 `t2r_` 开头的是独立复核脚本，不导入 `t2lib.py`。下文数值均为脚本的实际输出。凡作为界使用的数值都按安全方向定向舍入（上界向上舍入，下界向下舍入）；不作为界的数值四舍五入。

### 2.1 记号、常数与第 1 章输入

**定义 2.1（记号与常数）.**

1. **度量.** $\mathbb R^{d\times d}$ 取 Frobenius 内积 $\langle X,Y\rangle=\mathrm{tr}(X^TY)$；$\mathrm{SO}(d)$ 上的诱导度量是双不变的，即左乘和右乘正交矩阵都是等距。测地距离 $d_F(U,V)=\|\log(U^TV)\|_F$，取主对数。$\Omega\in\mathfrak{so}(d)$ 的特征值记为 $\pm i\theta_j$，于是 $\|\Omega\|_F^2=2\sum_j\theta_j^2$，$\|\Omega\|_{\rm op}=\max_j|\theta_j|\le\|\Omega\|_F/\sqrt2$。设 $W\in\mathrm{SO}(d)$ 有特征值 $-1$（其重数必为偶数），则任一满足 $e^\Omega=W$ 的 $\Omega$ 在相应平面上有 $|\theta|\ge\pi$，故 $d_F(I,W)\ge\sqrt2\pi$；因此当 $d_F(I,W)<\sqrt2\pi$ 时主对数是光滑的。单平面转角 $\varphi$ 对应 $s=\sqrt2\varphi$。最大主角 $\theta_{\max}(W):=\|\log W\|_{\rm op}\le d_F(I,W)/\sqrt2$。
2. **晶体势.** $B_d$ 为带符号置换矩阵的集合，$B_d^+=B_d\cap\mathrm{SO}(d)$。对任意 $X\in\mathbb R^{d\times d}$ 令 $\Delta_4(X)=d-\sum_{a,b}X_{ab}^4$，$E(U)=\frac\mu4\Delta_4(U)$，$\mu=\mu_{\rm disc}>0$。欧氏梯度 $\nabla E(U)=-\mu U^{\odot3}$，黎曼梯度 $\mathrm{grad}\,E(U)=-\mu\,U\,\mathrm{skew}(U^TU^{\odot3})$。对 $U\in O(d)$ 记 $x_{ab}=U_{ab}^2$，矩阵 $(x_{ab})$ 双随机，且 $\Delta_4(U)=\sum_{ab}x_{ab}(1-x_{ab})$。
3. **径向力与剖面函数.** 对 $P\in B_d^+$ 与单位 $\hat\Omega\in\mathfrak{so}(d)$，径向力 $R_P(s,\hat\Omega):=\mu^{-1}\frac{d}{d\sigma}E(Pe^{\sigma\hat\Omega})\big|_{\sigma=s}$（即第 1 章定义 1.3 的 $R(s;\hat\Omega)$）。剖面函数 $g(\varphi)=\sqrt2(\cos^3\varphi\sin\varphi-\varphi\sin^2\varphi)$，$\gamma(s):=g(s/\sqrt2)$，$\Gamma(s):=\sqrt2\,\gamma(s)$（第 1 章的锁容量）。$R_{\rm cp}(s):=\sin(2\sqrt2s)/(2\sqrt2)$ 是坐标平面上的精确径向力。
4. **离流形量.** $\mathrm{polar}(X)$ 为正交极因子；$\delta_\perp(X)=\|X^TX-I\|_F$，$\delta_2(X)=\|X^TX-I\|_{\rm op}$。
5. **门与解码（v2.0 §4.2 定理 B.3）.** 入口门 $\mathrm{Gate}_{\rm in}(X):=(\det X>0)\wedge(\delta_\perp(X)\le\delta_{\rm inv})\wedge(\Delta_4(X)\le0.960-\epsilon_4)$；退出门 $\mathrm{Gate}_{\rm out}(X):=(\Delta_4(X)\le0.413)$；匈牙利解码 $\mathrm{dec}(X):=\arg\max_{P\in B_d}\langle P,X\rangle$。
6. **$T_2+\mathrm{NS}$ 步（v2.0 §4.2）.** $A_k=h_k\mu\,\mathrm{skew}(X_k^TX_k^{\odot3})$，$Y_k=X_kT_2(A_k)$，$T_2(A)=I+A+\tfrac12A^2$；$X_{k+1}=R_{\rm NS}^m(Y_k)$，$R_{\rm NS}(Y)=\tfrac12Y(3I-Y^TY)$，$m\ge1$。记 $Q_k=\mathrm{polar}(X_k)$。
7. **常数与 $\epsilon_4$ 的读法.** 取 $\delta_{\rm inv}=10^{-5}$。$\epsilon_4$ 统一取 $d=16$ 的值；它关于 $d$ 单调，故对 $d\le16$ 是保守的。本章取 $\eta=\delta/(1+\sqrt{1-\delta})=1-\sqrt{1-\delta}$ 与 $M=\sqrt{1+\delta}\ge\|X\|_{\rm op}$。这一读法由第 1 章引理 1.18 的第一式 $\|X-Q\|_F\le\|X^TX-I\|_F/(1+\sigma_{\min}(X))$ 与 $\sigma_{\min}(X)\ge\sqrt{1-\delta}$ 直接得到（引理 2.13(a)(c)），与第 1 章引理 1.18 的 $\eta_\perp(\delta)=1-\sqrt{1-\delta}$ 相同。第 1 章命题 1.21 讨论的较松读法 $\eta=\delta$ 也是严格上界，但大约松一倍：$\epsilon_4'(16,10^{-5})=1.600012\times10^{-4}$。改用该读法时本章各常数与步数的变化见命题 2.20。

| 符号 | 定义 | 数值 |
|---|---|---|
| $\varphi_{\rm crit},\ s_{\rm crit}$ | $g$ 在 $(0,\pi/4)$ 内的唯一零点；$s_{\rm crit}=\sqrt2\varphi_{\rm crit}$ | $40.0194251721^\circ$；$0.9877867850$ |
| $s_{\rm opt},\ \varepsilon_{\rm prov}$ | $\Gamma$ 的最大点与最大值 | $0.5338516409$；$0.4896049605$ |
| $\epsilon_4(d,\delta)$ | $\sqrt d\,(1+M+M^2+M^3)\,\delta/(1+\sqrt{1-\delta})$，$M=\sqrt{1+\delta}$ | $\epsilon_4(16,10^{-5})=8.00008\times10^{-5}$ |
| $s_{\rm fwd}(D)$ | $\arcsin(\sqrt D)/\sqrt2$ | — |
| $s_{\rm in}$ | $s_{\rm fwd}(0.960)$ | $0.9683391833$ |
| $s_{\rm out}$ | $s_{\rm fwd}(0.413+\epsilon_4)$ | $0.4935847935$ |
| $s_{\rm exit}$ | $\sqrt{(0.413-\epsilon_4)/2}$ | $0.4543786962$ |
| $s_{\rm acc}$ | $\sqrt{(0.960-2\epsilon_4)/2}$ | $0.6927625850$ |
| $d_{\min},\ r_{\rm vor}$ | $\pi/\sqrt2$；$\pi/(2\sqrt2)$ | $2.2214414691$；$1.1107207345$ |

（`scripts/T2/t2r_constants.py` 以 40 位 mpmath 独立重算了本表及下文全部标量常数。）

**引理 2.2（第 1 章静态输入）【已证明】** 设 $Q\in\mathrm{SO}(d)$，$P\in B_d^+$，$Q=Pe^{s\hat\Omega}$，$s=d_F(Q,P)$，$\|\hat\Omega\|_F=1$。

(a)（锁定不等式，v2.0 §4.1）若 $0<s\le s_{\rm crit}$，则 $R_P(s,\hat\Omega)\ge\gamma(s)\ge0$。

(b)（前向界）若 $s\le r_{\rm vor}$，则 $\Delta_4(Q)\ge\sin^2(\sqrt2s)$。从而，若 $P$ 是 $Q$ 的最近晶点且 $\Delta_4(Q)\le D<1$，则 $s\le s_{\rm fwd}(D)$。

(c)（逆向界）对任意 $P'\in B_d^+$，$\Delta_4(Q)\le2\,d_F(Q,P')^2$。

(d)（入域引理）若 $\Delta_4(Q)<1$，则 $P_0:=\mathrm{dec}(Q)\in B_d^+$，且 $d_F(Q,P_0)<r_{\rm vor}$；由引理 2.3(b)，$P_0$ 是 $Q$ 在 $B_d^+$ 中唯一的最近点。

**证明.** (a) 是第 1 章定理 1.5（对 $0\le s\le\pi/\sqrt2$ 成立），$\gamma\ge0$ 于 $[0,s_{\rm crit}]$ 见第 1 章引理 1.6(c)。(b) 是第 1 章定理 1.15；其后半句：由 (d)，$s<r_{\rm vor}$，即 $\sqrt2s<\pi/2$，而 $\sin^2(\sqrt2s)\le\Delta_4(Q)\le D$。(c) 是第 1 章命题 1.17，引理 2.10(d) 另给一个独立证明。(d) 是第 1 章定理 1.16，其中列最大元解码与匈牙利解码一致。本章只使用这些结论。∎

**数值核验.** `scripts/T2/t2_static_recheck.py`：随机检验（20000 个样本，$d=3..12$，$s<r_{\rm vor}$）给出 $\min[R-\gamma]=+1.926\times10^{-16}$，$\min[\Delta_4-\sin^2(\sqrt2s)]=-3.1\times10^{-15}$，$\max\Delta_4/(2s^2)=1.000000$。在 $d=3,4$ 上对方向作对抗极小化，$\min R$ 与 $R_{\rm cp}$ 之差在 $10^{-16}$ 量级；例如在 $s=s_{\rm in}$，$\min R=0.138564$，而 $\gamma=0.028357$。入域引理在 11911 个满足 $\Delta_4<1$ 的样本上全部成立，最大单平面角 $44.9926^\circ$，匈牙利解码与列最大元解码在所有样本上一致。$45^\circ$ 单坐标平面旋转给出 $\Delta_4=1.000000000000$。

**对 v2.0 的修改建议.** v2.0 §4.2 第 2 条“对抗全局验证 $\min_{\varphi\ge45^\circ}\Delta_4=1.000071\ge1$”改为：

> “$\min_{\varphi\ge45^\circ}\Delta_4=1$，在 $45^\circ$ 单坐标平面旋转处精确取到，故入域蕴含式中的严格不等号 $\Delta_4<1$ 不可放宽”。

见命题 2.18；第 1 章命题 1.20 给出同一更正。

**引理 2.3（晶格分离、Voronoi 胞腔、解码与门控盲性）【已证明】**

(a) 对 $P\ne P'\in B_d^+$，$d_F(P,P')\ge d_{\min}=\pi/\sqrt2$，等号当且仅当 $P^TP'$ 是某坐标平面内的四分之一转。对 $P\ne P'\in\rho(S_k)\subset B_{k+1}^+$（$k\ge3$，$\rho(\sigma)=\mathrm{diag}(P_\sigma,\mathrm{sgn}\,\sigma)$），$d_F(P,P')\ge2\sqrt2\pi/3$，等号由 3-轮换取到。

(b) 若 $d_F(Q,P)<r_{\rm vor}$，则 $P$ 是 $Q$ 在 $B_d^+$ 中唯一的最近点。$r_{\rm vor}=d_{\min}/2=1.1107$ 是对一切 $Q$ 都有效的通用半径；定理 2.8(b) 的门控专用阈值 $1.2531$ 大于 $r_{\rm vor}$，因为入口门另外保证了放行态到其最近晶点的距离 $\le s_{\rm in}$。

(c) 若 $\|X-P\|_F<1$（$P\in B_d$），则 $\mathrm{dec}(X)=P$，且最大点唯一。特别地，若 $d_F(\mathrm{polar}(X),P)+\|X-\mathrm{polar}(X)\|_F<1$，则 $\mathrm{dec}(X)=P$。（对 $Q\in\mathrm{SO}(d)$，第 1 章定理 1.16(e) 给出更大的紧半径 $\|Q-P\|_F<\sqrt{4-2\sqrt2}=1.0823922$，该半径内列最大元解码也给出 $P$；§2.7 中关于列最大元解码的结论都引用该定理。）

(d)（门控盲性）对 $P'\in B_d^+$：$\mathrm{Gate}_{\rm in}(P'X)=\mathrm{Gate}_{\rm in}(X)$，$\mathrm{Gate}_{\rm out}(P'X)=\mathrm{Gate}_{\rm out}(X)$，$\mathrm{dec}(P'X)=P'\,\mathrm{dec}(X)$。

**证明.**

(a) 由双不变性，只需估计 $d_F(I,W)$，$W=P^TP'\in B_d^+\setminus\{I\}$。

- $W$ 在适当排列下是若干带符号轮换块的直和。长度为 $\ell$、符号积为 $\epsilon$ 的块，其特征多项式为 $\lambda^\ell-\epsilon$。
- $d_F(I,W)^2=\sum_j\theta_j^2$，其中 $\theta_j\in[-\pi,\pi]$ 取遍全部 $d$ 个特征值的主辐角。
- 当 $\ell$ 奇且 $\epsilon=+1$，或 $\ell$ 偶且 $\epsilon=-1$ 时，直接求和可知该块贡献 $\pi^2(\ell^2-1)/(3\ell)$。此量在 $\ell\ge2$ 时递增，最小值为 $\pi^2/2$，在 $\ell=2$、$\epsilon=-1$（四分之一转）时取到。
- 其余情形（$\ell$ 偶且 $\epsilon=+1$，或 $\ell$ 奇且 $\epsilon=-1$，包括负的 1-轮换）含特征值 $-1$，贡献 $\ge\pi^2$。
- $W\ne I$ 至少含一个非平凡块，故 $d_F(I,W)^2\ge\pi^2/2$；等号要求恰有一个四分之一转块、其余块都是正的 1-轮换。

对 $\rho(S_k)$：$P_\sigma$ 的轮换都是正的；当 $\mathrm{sgn}\,\sigma=-1$ 时还附带一个负的 1-轮换，贡献 $\pi^2$。正 2-轮换贡献 $\pi^2$，正 3-轮换贡献 $8\pi^2/9$，更长的轮换贡献更大。故最小值为 $8\pi^2/9$，即 $d_F\ge2\sqrt2\pi/3$（$k\ge3$ 时 3-轮换存在）。

(b) 对 $P'\ne P$，$d_F(Q,P')\ge d_F(P,P')-d_F(Q,P)>d_{\min}-r_{\rm vor}=r_{\rm vor}>d_F(Q,P)$。

(c) 在 $B_d$ 上最大化 $\langle P,X\rangle$ 等价于最小化 $\|X-P\|_F^2=\|X\|_F^2-2\langle P,X\rangle+d$。非单位带符号置换的迹至多为 $d-2$，故对 $P\ne P'\in B_d$，$\|P-P'\|_F^2=2d-2\,\mathrm{tr}(P^TP')\ge4$。因此当 $\|X-P\|_F<1$ 时 $\|X-P'\|_F>1$，$P$ 是唯一最小点。由 $|e^{i\theta}-1|\le|\theta|$ 得 $\|Q-P\|_F\le d_F(Q,P)$，再用三角不等式即得后半句。

(d) $P'X$ 只是对 $X$ 的行作置换并改变符号。因此 $\Delta_4(P'X)=\Delta_4(X)$，$(P'X)^T(P'X)=X^TX$，$\det(P'X)=\det X$，且 $\langle P,P'X\rangle=\langle P'^TP,X\rangle$。∎

**数值核验.** `scripts/T2/t2_static_recheck.py`：$B_3^+,B_4^+,B_5^+$ 中最小距离均为 $2.221441=\pi/\sqrt2$；$\rho(S_5)\subset B_6^+$ 与 $\rho(S_7)\subset B_8^+$ 中最小距离均为 $2.961922=2\sqrt2\pi/3$，在 3-轮换处取到。`scripts/T2/t2_constants_check.py` (1) 对 $\ell=1..7$、$\epsilon=\pm1$ 逐一核对了轮换贡献公式，例如 $\ell=2,\epsilon=-1$ 时为 $0.5\pi^2$，$\ell=3,\epsilon=+1$ 时为 $0.888889\pi^2$，含特征值 $-1$ 的情形均 $\ge\pi^2$。`scripts/T2/t2_protocol.py` (F) 复现了 v2.0 定理 B.3 的两个欺骗例：尺度欺骗 $(8/7)^{1/4}\mathrm{diag}(R(45^\circ),I_4)$ 的 $\Delta_4(X)=0.285714$ 可通过 $\Delta_4$ 检验，但其极因子是鞍点（$\Delta_4=1$），且 $\delta_\perp=0.1691$，被判为 `REJECT_ORTH_DEFECT`；反射欺骗 $\mathrm{diag}(-1,1,\dots,1)$ 被判为 `REJECT_DET_NONPOS`。

**对 v2.0 的修改建议.** v2.0 §4.2 第 3 条之后宜补一句：

> “三重门对 $B_d^+$ 的左乘不变（第 2 章引理 2.3(d)），只能判断‘是否在某个晶点的吸引域内’，不能判断‘是哪一个晶点’；错误晶点的识别只能依赖写入误差界（第 2 章定理 2.8）或 3A 子群校验”。

### 2.2 连续再生流：全方向收缩

**定理 2.4（无载连续收缩，全方向）【已证明】** 设 $U(t)$ 满足 $\dot U=-\eta\,\mathrm{grad}\,E(U)$，$\eta=\eta_U>0$。设 $P\in B_d^+$，$s(t)=d_F(U(t),P)$，$s_0=s(0)<s_{\rm crit}$。则对任意维数 $d\ge2$ 与任意初始方向：

(a)（一阶变分）当 $s>0$ 时，$\dot s=-\eta\mu\,R_P(s,\hat\Omega(t))$，其中 $U(t)=Pe^{s(t)\hat\Omega(t)}$。

(b)（单调性与比较）$\dot s\le-\eta\mu\,\gamma(s)\le0$，故 $s(t)$ 单调不增；$s(t)\le\sigma(t)$，其中 $\dot\sigma=-\eta\mu\gamma(\sigma)$，$\sigma(0)=s_0$。因而 $U(t)$ 始终留在 $P$ 的 Voronoi 胞腔内，且 $U(t)\to P$。

(c)（时间界）对 $0<s_1<s_0$，$s$ 首次到达 $s\le s_1$ 的时间不超过
$$T_{\rm cert}(s_0\to s_1):=\frac{1}{\eta\mu}\int_{s_1}^{s_0}\frac{d\sigma}{\gamma(\sigma)}.$$

(d)（渐近指数率）设 $K(s_0)=\exp\int_0^{s_0}\big(\tfrac1{\gamma(\sigma)}-\tfrac1\sigma\big)d\sigma<\infty$，则
$$s(t)\le\min\big\{K(s_0)\,s_0\,e^{-\eta\mu t},\ s_0\,e^{-\eta\mu\kappa(s_0)t}\big\},\qquad \kappa(s):=\gamma(s)/s .$$
速率 $\eta\mu$ 渐近精确；当 $s_0\to s_{\rm crit}$ 时 $K(s_0)\to\infty$；$\kappa$ 从 $1$（$s\to0$）单调降到 $0$（$s\to s_{\rm crit}$）。第二项即第 1 章推论 1.11 的一致速率形式。

**证明.** 由左不变性，不妨设 $P=I$。

(a) 因 $s<s_{\rm crit}<\sqrt2\pi$，$U$ 没有特征值 $-1$，所以 $F(U):=\frac12d_F(U,I)^2=\frac12\|\log U\|_F^2$ 在 $U$ 附近光滑。由 Gauss 引理，$\mathrm{grad}\,F(U)=U\Omega$，$\Omega=\log U$：$\tfrac12d^2$ 的梯度等于从 $I$ 出发的极小测地线 $e^{\tau\Omega}$ 在 $\tau=1$ 处的速度。于是
$$s\dot s=\tfrac{d}{dt}F(U)=\langle U\Omega,-\eta\,\mathrm{grad}\,E(U)\rangle=-\eta\,\tfrac{d}{d\tau}E(e^{\tau\Omega})\big|_{\tau=1}=-\eta\,s\,\mu R_I(s,\hat\Omega),$$
最后一步作了变量替换 $\sigma=\tau s$。两边除以 $s>0$ 即得 (a)。

(b) 由引理 2.2(a)，当 $0<s\le s_{\rm crit}$ 时 $\dot s\le-\eta\mu\gamma(s)$。由引理 2.5，$\gamma$ 在 $(0,s_{\rm crit})$ 上为正，所以 $\{s\le s_0\}$ 前向不变；若 $s=0$，则 $U=I$ 为平衡点。$s$ 关于 $t$ 是 Lipschitz 的，其上 Dini 导数满足 $D^+s\le-\eta\mu\gamma(s)$，在 $s=0$ 处两边均为 $0$。$\gamma$ 在 $[0,s_{\rm crit}]$ 上 Lipschitz，由标量比较原理（Walter, *Differential and Integral Inequalities*；Hartman, *Ordinary Differential Equations* 第 III 章；文献待核）得 $s\le\sigma$。$\sigma$ 严格递减并趋于 $0$；又 $s\le s_0<r_{\rm vor}$，由引理 2.3(b)，$P$ 始终是唯一的最近晶点。

(c) 对 $\sigma$ 分离变量，$\sigma$ 从 $s_0$ 降到 $s_1$ 恰好用时 $T_{\rm cert}$；再用 $s\le\sigma$。

(d)
- **可积性.** $\gamma(\sigma)=\sigma-\frac43\sigma^3+O(\sigma^5)$，故 $\frac1\gamma-\frac1\sigma=\frac43\sigma+O(\sigma^3)$ 在 $0$ 处可积；由引理 2.5(c)，$\gamma\le\sigma$，被积函数非负。
- **第一个界.** 由 $\int_{\sigma(t)}^{s_0}d\sigma/\gamma=\eta\mu t$ 得
  $$\ln\frac{s_0}{\sigma(t)}=\eta\mu t-\int_{\sigma(t)}^{s_0}\Big(\frac1\gamma-\frac1\sigma\Big)\ge\eta\mu t-\ln K(s_0).$$
- **第二个界.** 由 $\kappa$ 单调递减，$\gamma(\sigma)\ge\kappa(s_0)\sigma$ 于 $[0,s_0]$，比较即得。
- **速率精确.** $\mathrm{Hess}\,E(P)=\mu\,\mathrm{Id}$（v1.1 Thm 6.8 第 2 项，即其证明梗概与 C.7 中的 Part 1；该定理 PDF 渲染的第 1 项为空，故渲染编号比逻辑编号大 1；直接展开 $E(e^{\sigma\Omega})=\frac\mu2\sigma^2+O(\sigma^4)$ 亦得），且 $E(Pe^{\sigma\hat\Omega})$ 关于 $\sigma$ 是偶函数，所以 $R_P(s,\hat\Omega)=s+O(s^3)$，速率 $\eta\mu$ 不可改进。
- **$K$ 发散.** $\gamma$ 在 $s_{\rm crit}$ 处有单零点（引理 2.5 的严格凹性给出 $\gamma'(s_{\rm crit})<0$），所以 $\int^{s_0}d\sigma/\gamma$ 以对数方式发散。
- **$\kappa$ 单调.** 由 $\Gamma$ 的严格凹性（引理 2.5）及 $\gamma(0)=0$。∎

**数值核验.** `scripts/T2/t2_continuous.py` 与 `scripts/T2/t2r_constants.py`，取 $\mu=8,\ \eta=1$。

- **一阶变分.** 300 个随机态上有限差分相对误差的最大值为 $1.01\times10^{-10}$。
- **比较原理.** 81 条 DOP853 精确流（$d=4,6,8,16$，初值包括 Haar、多平面与坐标平面，$s_0\in[0.5,0.968]$）：$\max_t[s(t)-\sigma(t)]=+0.000$。
- **对抗检验.** 在 $s_0=s_{\rm in}$ 处对方向作对抗极大化 $s(0.1)$：$d=4$ 时为 $0.809201$，恰为坐标平面值；$d=6$ 时为 $0.806963$；理论界 $\sigma(0.1)=0.926548$。
- **时间界**（$T_{\rm cert}$ 与 $\eta\mu T$ 为上界，向上舍入）：

  | 区间 | $T_{\rm cert}$ | $\eta\mu T_{\rm cert}$ | 坐标平面精确时间 | 比值 |
  |---|---|---|---|---|
  | $s_{\rm in}\to s_{\rm exit}$（$0.9683392\to0.454379$） | $0.345430$ | $2.7635$ | $0.234826$ | $1.471$ |
  | $s_{\rm in}\to s_{\rm out}$ | $0.331027$ | $2.6483$ | $0.220581$ | $1.501$ |
  | $s_{\rm in}\to s_{\rm opt}$ | $0.316452$ | $2.5317$ | $0.206238$ | $1.534$ |
  | $s_{\rm acc}\to s_{\rm exit}$ | $0.088870$ | $0.7110$ | $0.086048$ | $1.033$ |
  | $s_{\rm exit}\to10^{-3}$ | $0.784268$ | $6.2742$ | $0.783950$ | $1.000$ |

  $T_{\rm cert}(s_{\rm in}\to s_{\rm exit})$ 中有 $38.4\%$ 花在 $s>0.9$ 上。
- **渐近速率.** $\gamma(s)/s$ 在 $s=10^{-1},10^{-2},10^{-3}$ 处分别为 $0.98670,\ 0.99987,\ 0.9999987$；$\kappa(s_{\rm in})=0.02928$，$\kappa(s_{\rm acc})=0.43854$（下界，向下舍入）。
- **常数 $K$**（上界，向上舍入）：$K(s_{\rm out})\le1.2065$，$K(s_{\rm acc})\le1.5596$，$K(s_{\rm in})\le8.6885$，$K(0.98)\le16.0189$。

**对 v2.0 的修改建议.** v2.0 §4.1 第 2 条“无载全方向指数收缩域：$\varphi_{\rm crit}=40.0192^\circ$、$s_{\rm crit}=0.987787<\frac{\pi}{2\sqrt2}=1.1107$”改为：

> “**无载全方向收缩域**（第 1 章推论 1.11；第 2 章定理 2.4）：$\varphi_{\rm crit}=40.0194^\circ$，$s_{\rm crit}=0.987787<\frac{\pi}{2\sqrt2}=1.1107$。对任意 $d\ge2$ 与任意初始方向，若 $d_F(U_0,P)=s_0<s_{\rm crit}$，则：
> - $d_F(U(t),P)$ 单调不增，到达 $s_1$ 所需时间不超过 $(\eta\mu)^{-1}\int_{s_1}^{s_0}d\sigma/\gamma(\sigma)$（从入口门边界 $s_{\rm in}\approx0.9683392$ 到退出半径 $0.454379$ 至多 $2.7635/(\eta_U\mu_{\rm disc})$）；
> - $d_F(U(t),P)\le\min\{K(s_0)\,s_0\,e^{-\eta\mu t},\ s_0e^{-\eta\mu\kappa(s_0)t}\}$，渐近速率 $\eta\mu$ 精确；
> - 常数 $K(s_0)$ 在 $s_0\to s_{\rm crit}$ 时发散（$K(s_{\rm in})\le8.69$）；在入口门边界处一致速率只有 $\kappa=0.029\,\eta\mu$。”

**引理 2.5（$\Gamma$ 的凹性、单峰性与 $s_\pm$）【已证明】**（同第 1 章引理 1.6、推论 1.7，此处写出本章所用的形式。）

(a) $g''(\varphi)=\sqrt2\,(-3\sin2\varphi-2\sin4\varphi-2\varphi\cos2\varphi)$，在 $(0,\pi/4]$ 上 $<0$。因此 $\Gamma$ 在 $[0,r_{\rm vor}]$ 上严格凹，$\Gamma(0)=\Gamma(s_{\rm crit})=0$，且在 $s_{\rm opt}$ 处取唯一最大值 $\varepsilon_{\rm prov}$。

(b) 对 $0<\varepsilon<\varepsilon_{\rm prov}$，方程 $\Gamma(s)=\varepsilon$ 在 $(0,s_{\rm crit})$ 内恰有两根 $s_-(\varepsilon)<s_{\rm opt}<s_+(\varepsilon)$，且 $\Gamma>\varepsilon$ 恰在 $(s_-,s_+)$ 上成立。此外 $s_-(\varepsilon)\le(s_{\rm opt}/\varepsilon_{\rm prov})\,\varepsilon=1.0903722\,\varepsilon$，$s_-(\varepsilon)=\varepsilon/\sqrt2+O(\varepsilon^3)$。

(c) 在 $[0,r_{\rm vor}]$ 上，$\gamma(s)\le s$ 且 $\gamma'(s)\le1$。

**证明.**

(a) 利用 $\cos^3\varphi\sin\varphi=\frac{\sin2\varphi}4+\frac{\sin4\varphi}8$ 与 $\varphi\sin^2\varphi=\frac\varphi2(1-\cos2\varphi)$，得
$$\frac{g}{\sqrt2}=\frac{\sin2\varphi}4+\frac{\sin4\varphi}8-\frac\varphi2+\frac{\varphi\cos2\varphi}2 .$$
一阶导数 $(g/\sqrt2)'=\cos2\varphi-\sin^22\varphi-\varphi\sin2\varphi$，再求导即得 $g''$ 的表达式。在 $(0,\pi/4]$ 上 $\sin2\varphi>0$，$\sin4\varphi\ge0$，$\cos2\varphi\ge0$，故 $g''<0$。由 $\Gamma''(s)=g''(s/\sqrt2)/\sqrt2$ 得 $\Gamma$ 严格凹。又 $g(0)=0$，$g'(0)=\sqrt2>0$，$g(\varphi_{\rm crit})=0$，故最大点唯一。

(b) 由严格凹性及两端值为零，$\Gamma=\varepsilon$ 恰有两根。在 $[0,s_{\rm opt}]$ 上凹函数位于弦之上：$\Gamma(s)\ge(\varepsilon_{\rm prov}/s_{\rm opt})s$；在 $s=s_-$ 处取值即得上界。由 $\Gamma(s)=\sqrt2s+O(s^3)$ 得渐近式。

(c) $\gamma(s)=g(s/\sqrt2)\le\sqrt2\sin(s/\sqrt2)\le s$；$\gamma'(s)=\cos2\varphi-\sin^22\varphi-\varphi\sin2\varphi\le1$，其中 $\varphi=s/\sqrt2$。∎

**数值核验.** `scripts/T2/t2_continuous.py`：闭式 $g''$ 与有限差分之差 $\le8.41\times10^{-8}$；在 $(0,\pi/4]$ 网格上 $\max g''=-2.26\times10^{-5}$（$\varphi\to0$ 时 $g''\to0^-$）。$s_{\rm opt}/\varepsilon_{\rm prov}=1.0903722063$，$\varphi_{\rm opt}=21.6285904229^\circ$；v2.0 §4.1 的初等 $\pi/8$ 界 $\Gamma(\sqrt2\pi/8)=0.4885344925$ 得到复现（`scripts/T2/t2r_constants.py`）。

**对 v2.0 的修改建议.** 常数无需修改：v2.0 §4.1 的 $1.090373$ 是 $1.0903722$ 向上舍入所得，作为上界常数成立。但 v2.0 称之为“线性紧界”，而该弦界只在 $\varepsilon\to\varepsilon_{\rm prov}$ 时取等（$\varepsilon=0.0125$ 时 $s_-=0.0088398$，而 $1.090373\varepsilon=0.0136297$），“紧”字应删去（第 1 章推论 1.7、命题 1.20）。

**定理 2.6（有载连续收缩）【已证明】** 设 $U$ 绝对连续，几乎处处满足
$$\dot U=-\eta\big(\mathrm{grad}\,E(U)+W(t)\big),$$
其中 $W(t)\in T_{U(t)}\mathrm{SO}(d)$ 可测，且几乎处处 $\|W(t)\|_F\le\mu\varepsilon/\sqrt2$。这正是第 1 章定义 1.3 的“$\varepsilon$-容许力矩”归一化：对 v1.1 (3.25) 的秩一耦合，由第 1 章引理 1.4，取 $\varepsilon=\epsilon_{\rm mem}$ 即满足该条件（这是 v1.1 Thm 3.14 第 3 项的力矩界；第 3 项按 PDF 渲染编号，第 1 章按逻辑编号称“第 2 部分”）；在单平面角坐标上，它给出至多 $\mu\varepsilon$ 的广义力矩。设 $P\in B_d^+$，$0<\varepsilon<\varepsilon_{\rm prov}$，$s_0<s_+(\varepsilon)$。则：

(a) 当 $0<s\le s_{\rm crit}$ 时，几乎处处 $\dot s\le-\frac{\eta\mu}{\sqrt2}(\Gamma(s)-\varepsilon)$。

(b) $s(t)\le\sigma_\varepsilon(t)$，其中 $\dot\sigma_\varepsilon=-\frac{\eta\mu}{\sqrt2}(\Gamma(\sigma_\varepsilon)-\varepsilon)$，$\sigma_\varepsilon(0)=\max(s_0,s_-(\varepsilon))$。因此对所有 $t$，$s(t)\le\max(s_0,s_-(\varepsilon))$；$[0,s_-(\varepsilon)]$ 前向不变，且 $\limsup_{t\to\infty}s(t)\le s_-(\varepsilon)\le1.0903722\,\varepsilon$；$P$ 始终是最近晶点。

(c) 对 $s_-(\varepsilon)<s_1<s_0<s_+(\varepsilon)$，到达 $s_1$ 的时间不超过 $\frac{\sqrt2}{\eta\mu}\int_{s_1}^{s_0}\frac{d\sigma}{\Gamma(\sigma)-\varepsilon}$。

(d)（载荷下的门控）若 $\varepsilon<\Gamma(s_{\rm exit})$（$\ge0.475423$），则轨道在有限时间内进入 $s\le s_{\rm exit}$，退出门触发。若要求整个入口门放行区 $s_0\le s_{\rm in}$ 都收缩，则需 $\varepsilon<\Gamma(s_{\rm in})$（$\ge0.040102$）。对可容许写入后的初值 $s_0\le s_{\rm acc}$，只需 $\varepsilon<\Gamma(s_{\rm acc})$（$\ge0.429646$）。

**证明.**

(a) 由定理 2.4 的证明，$\mathrm{grad}\,s=U\hat\Omega$ 是单位向量。故几乎处处
$$\dot s=-\eta\mu R-\eta\langle U\hat\Omega,W\rangle\le-\eta\mu\gamma(s)+\eta\mu\varepsilon/\sqrt2 .$$

(b) $s(t)$ 绝对连续。在 $s(t)=0$ 且 $s$ 可微的时刻，导数为 $0\le f(0)$，其中 $f(\sigma):=-\frac{\eta\mu}{\sqrt2}(\Gamma(\sigma)-\varepsilon)$，$f(0)=\eta\mu\varepsilon/\sqrt2>0$；结合 (a)，几乎处处 $\dot s\le f(s)$。$f$ 是 Lipschitz 的，以 $s_-$ 为稳定平衡点、$s_+$ 为不稳定平衡点；在 $[s_-,s_+)$ 上 $\sigma_\varepsilon$ 单调不增并趋于 $s_-$。对绝对连续函数与 Lipschitz 右端，比较原理在几乎处处意义下成立（对 $(s-\sigma_\varepsilon)_+$ 用 Grönwall 不等式），得 $s\le\sigma_\varepsilon<s_+<s_{\rm crit}$，从而 (a) 始终适用（与第 1 章定理 1.8 证明中的 $T^*$ 论证相同）。$s_-$ 的上界见引理 2.5(b)。

(c) 对 $\sigma_\varepsilon$ 分离变量。

(d) $\Gamma(s_*)>\varepsilon$ 当且仅当 $s_*\in(s_-(\varepsilon),s_+(\varepsilon))$（引理 2.5(b)），再用 (b)(c)；数值为 `scripts/T2/t2r_constants.py` 的定向舍入值。∎

**数值核验.** `scripts/T2/t2_continuous.py`：

| $\varepsilon$ | $0.10$ | $0.25$ | $0.40$ | $0.45$ | $0.48$ |
|---|---|---|---|---|---|
| $s_-(\varepsilon)$ | $0.071191$ | $0.185162$ | $0.328889$ | $0.399677$ | $0.468605$ |
| $s_+(\varepsilon)$ | $0.937805$ | $0.850051$ | $0.727740$ | $0.663270$ | $0.597964$ |

v2.0 §3.1 D.3 的力矩天花板 $\varepsilon=0.0125$ 给出 $s_-\le0.008840$，$s_+\ge0.981801$，与 v2.0 所报的“死锁 $d_F=0.0088$”吻合（第 1 章同样得到 $0.0088398$）。由于 $0.0125<0.0401$，S5 阶段整个入口门放行区在此载荷下仍收缩。24 条带对抗外向力矩的有载流：$\max[s(t)-\sigma_\varepsilon(t)]=+0.000$。

**对 v2.0 的修改建议.** v2.0 §4.1 第 3 条“准入 $d_F\le s_{\rm admit}\le s_{\rm opt}$ 且 $\varepsilon_{\rm mem}<\varepsilon_{\rm prov}$ 时，永久锁定且 $d_F(U_{\rm eq},P)\le s_-(\varepsilon_{\rm mem})\le1.090373\,\varepsilon_{\rm mem}$”改为（与第 1 章定理 1.8 的建议文本一致，此处补充门控阈值）：

> “**有载全方向锁定与稳态偏移**（第 1 章定理 1.8；第 2 章定理 2.6）：若除 $E_{\rm disc}$ 外的全部力矩满足 $\|\tau\|_F\le\varepsilon_{\rm mem}\mu_{\rm disc}/\sqrt2$，$\varepsilon_{\rm mem}<\varepsilon_{\rm prov}$，且 $d_F(U_0,P)<s_+(\varepsilon_{\rm mem})$（$s_{\rm admit}\le s_{\rm opt}$ 是其充分条件），则：
> - 对所有 $t$，$d_F(U(t),P)\le\max(d_F(U_0,P),\,s_-(\varepsilon_{\rm mem}))$；
> - $\limsup_t d_F\le s_-(\varepsilon_{\rm mem})$，且 $\varepsilon_{\rm mem}/\sqrt2\le s_-(\varepsilon_{\rm mem})\le1.090373\,\varepsilon_{\rm mem}$；
> - 有载可观测退出要求 $\varepsilon_{\rm mem}<\Gamma(s_{\rm exit})$（$s_{\rm exit}=0.454379$，$\Gamma(s_{\rm exit})\ge0.47542$）；整个入口门放行区收缩要求 $\varepsilon_{\rm mem}<\Gamma(s_{\rm in})$（$s_{\rm in}=0.9683392$，$\Gamma(s_{\rm in})\ge0.04010$）。”

### 2.3 写入–再生–退出门协议

**定义 2.7（WRE 协议）.** 协议的状态是第 $n$ 次再生之后的物理矩阵 $X_n$，以及预期晶点 $P_n$。初值满足 $d_F(\mathrm{polar}(X_0),P_0)\le s_{\rm out}$，$\delta_\perp(X_0)\le\delta_{\rm inv}$。预期门元 $G_n\in B_d^+$（例如 $G_n\in\rho(S_{d-1})$）；按 v2.0 §5 的写右乘铁律，$P_n:=P_{n-1}G_n$。第 $n$ 步依次执行以下四项。

1. **写入.** 物理写入产生 $X_n^w$。写入误差定义为
   $$\delta_n:=d_F\big(\mathrm{polar}(X_n^w),\ \mathrm{polar}(X_{n-1})G_n\big),$$
   它同时涵盖左、右误差因子以及角度误差和轴误差。若 $\det X_n^w\le0$，记 $\delta_n=\infty$。
2. **入口门.** 若 $\mathrm{Gate}_{\rm in}(X_n^w)$ 不成立，输出相应拒发码并停止，不提交任何状态（fail-safe）。
3. **再生.** 以给定调度运行 $T_2+\mathrm{NS}$，直到 $\Delta_4(X_k)\le D_w$（默认 $D_w=0.413$，即 $\mathrm{Gate}_{\rm out}$），取 $X_n:=X_k$。
4. **解码.** $\hat P_n:=\mathrm{dec}(X_n)$。

残差定义为 $r_n:=d_F(\mathrm{polar}(X_n),P_n)$。

**定理 2.8（WRE 协议的无限时域正确性）【已证明】** 设 $d\le16$，$\delta_{\rm inv}=10^{-5}$，$\mu=8$；算术精确，或每步实现误差不超过 $\beta=10^{-6}$（定理 2.15(iv)：此时下文全部证书步数与 $s_{\rm out}$ 都不变）；调度为定理 2.15 中的已证调度；每次写入都有 $\delta_\perp(X_n^w)\le\delta_{\rm inv}$（否则门拒绝，归入 (b)）。令 $K_{\rm cert}(S_0)$ 为定理 2.15 的证书步数：三壳调度 $K_{\rm cert}(s_{\rm acc})=12$、$K_{\rm cert}(s_{\rm in})=33$；v2.0 调度分别为 37 和 147。

(a)（可容许写入）若对一切 $n$ 有 $\delta_n\le\delta_{\rm adm}:=s_{\rm acc}-s_{\rm out}$（$\delta_{\rm adm}\ge0.199177$，单平面约 $8.07^\circ$），则对每个 $n\ge1$：入口门放行；再生在 $K_{\rm cert}(s_{\rm acc})$ 步内退出；$r_n\le s_{\rm out}\le0.493585$，且 $\theta_{\max}(P_n^TQ_n)\le19.9973^\circ$；$\mathrm{dec}(X_n)=P_n=P_0G_1\cdots G_n$。$r_n$ 的界与 $n$ 无关，即误差不累积。

(b)（fail-safe）对任意 $\delta_n$，只要 $r_{n-1}+\delta_n<d_{\min}-s_{\rm in}$（$\ge1.253102$），就只有两种结果：入口门以显式码拒绝；或入口门放行，此时 (a) 的结论对第 $n$ 步全部成立，再生步数 $\le K_{\rm cert}(s_{\rm in})$。特别地，当 $r_{n-1}\le s_{\rm out}$ 时，$\delta_n<\delta_{\rm safe}:=d_{\min}-s_{\rm in}-s_{\rm out}$（$\ge0.759517$）即可保证不会静默出错。

(c)（尖锐性：门控不可察觉的失败）记 $J$ 为某坐标平面内的四分之一转，$\hat J$ 为该方向上的单位生成元，$\exp(d_{\min}\hat J)=J$。
- 对任意 $t\in(1.253247,\,d_{\min})$（$1.253247\ge d_{\min}-s_{\rm fwd}(0.960-\epsilon_4)$），正交态 $X=P_n\exp(t\hat J)$ 都通过 $\mathrm{Gate}_{\rm in}$（对任意 $d\ge2$），并在本定理的设定下（$d\le16$）被再生、解码到 $P_nJ\ne P_n$。
- 因此 (b) 的阈值 $1.253102$ 在 $1.5\times10^{-4}$ 之内是尖锐的；差值 $1.443\times10^{-4}$ 来自 $\epsilon_4$。
- 任何由 $\det$、$\delta_\perp$、$\Delta_4$ 构成的门，更一般地，任何在 $B_d^+$ 左乘下不变的检验，都无法察觉这种错误。
- 若 $P_0\in\rho(S_{d-1})$ 且一切 $G_n\in\rho(S_{d-1})$（从而 $P_n\in\rho(S_{d-1})$），并加 v2.0 §5 的 3A 子群校验（要求 $\hat P_n\in\rho(S_{d-1})$），则被放行并错误解码的写后态到 $P_n$ 的距离 $\ge2\sqrt2\pi/3-s_{\rm in}\ge1.993582$。

(d)（写就绪阈值）若再生持续到 $\Delta_4(X)\le D_w$，则 (a) 中的 $s_{\rm out}$ 换成 $s_{\rm fwd}(D_w+\epsilon_4)$，$\delta_{\rm adm}(D_w)=s_{\rm acc}-s_{\rm fwd}(D_w+\epsilon_4)$。例如 $D_w=0.01$ 时 $r_n\le0.071113$，$\delta_{\rm adm}\ge0.621649$（单平面约 $25.18^\circ$）；三壳调度的证书步数为自 $s_{\rm acc}$ 出发 26 步、自 $s_{\rm in}$ 出发 38 步（$\beta\le10^{-6}$ 时不变）。

**证明.**

(a) 对 $n$ 归纳。设 $r_{n-1}\le s_{\rm out}$，记 $Q^w=\mathrm{polar}(X_n^w)$。

1. **写后距离.** 由右不变性与三角不等式，
   $$d_F(Q^w,P_n)\le d_F(Q^w,Q_{n-1}G_n)+d_F(Q_{n-1}G_n,P_{n-1}G_n)=\delta_n+r_{n-1}\le s_{\rm acc}.$$
2. **门检验.** $\det X_n^w>0$，因为 $Q^w\in\mathrm{SO}(d)$；$\delta_\perp\le\delta_{\rm inv}$ 由假设给出；由逆向界（引理 2.2(c)）与 $\epsilon_4$ 传输界（引理 2.13(c)），$\Delta_4(X_n^w)\le2s_{\rm acc}^2+\epsilon_4=0.960-\epsilon_4$。故入口门放行。
3. **再生.** 因 $s_{\rm acc}<r_{\rm vor}$，$P_n$ 是最近晶点；又 $\|X_n^w-P_n\|_F\le s_{\rm acc}+\delta_{\rm inv}<1$，故 $\mathrm{dec}(X_n^w)=P_n$（引理 2.3(c)）。定理 2.15 以 $P_0:=P_n$、初值 $(s_{\rm acc},0.960,\delta_{\rm inv},\delta_{\rm inv})$ 适用；递推关于初值单调，所以该初值覆盖实际状态。因此退出门在 $K_{\rm cert}(s_{\rm acc})$ 步内触发；全程 $d_F(Q_k,P_n)\le S_k<s_{\rm crit}<r_{\rm vor}$（区间程序逐步验证），$P_n$ 始终是最近晶点。
4. **退出.** 退出时 $\Delta_4(Q_k)\le0.413+\epsilon_4$，由前向界（引理 2.2(b)）得 $r_n\le s_{\rm out}$，且 $\theta_{\max}\le r_n/\sqrt2$。又 $\|X_n-P_n\|_F\le r_n+\|X_n-Q_n\|_F<1$，由引理 2.3(c) 得 $\mathrm{dec}(X_n)=P_n$。

归纳完成。

(b) 设门放行。则 $\Delta_4(Q^w)\le0.960<1$，由入域引理，存在最近晶点 $P'$，且 $d_F(Q^w,P')\le s_{\rm in}$。若 $P'\ne P_n$，由引理 2.3(a)，
$$d_F(Q^w,P_n)\ge d_{\min}-s_{\rm in},$$
与 $d_F(Q^w,P_n)\le r_{n-1}+\delta_n<d_{\min}-s_{\rm in}$ 矛盾。故 $P'=P_n$。其余步骤同 (a)，只是初值改为 $s_{\rm in}$。

(c) 取 $t$ 如题设。
- **到两个晶点的距离.** $X=P_ne^{t\hat J}$ 正交，$\det X=1$，它到 $P_nJ$ 的距离为 $d_{\min}-t<s_{\rm fwd}(0.960-\epsilon_4)$。
- **通过入口门.** 单平面态满足 $\Delta_4=\sin^2(\sqrt2\cdot\text{距离})$，故 $\Delta_4(X)<0.960-\epsilon_4$，入口门放行。
- **错误解码.** 由 (b) 的论证（把 $P_n$ 换成 $P_nJ$），再生收敛到 $P_nJ$，解码为 $P_nJ$。
- **不可察觉.** 令 $X'':=P_nJ^{-1}P_n^{-1}X=P_ne^{(t-d_{\min})\hat J}$，它是以 $P_n$ 为目标的合法写后态，到 $P_n$ 的距离为 $d_{\min}-t<s_{\rm in}$。而 $X=(P_nJP_n^{-1})X''$，$P_nJP_n^{-1}\in B_d^+$。由引理 2.3(d)，任何左乘不变的检验在 $X$ 与 $X''$ 上取值相同，因此无法把错误态与合法态区分开。
- **3A 下界.** 在所述假设下 $P_n\in\rho(S_{d-1})$；若要求 $\hat P_n\in\rho(S_{d-1})$，则错误点 $P'$ 满足 $P_n^TP'\in\rho(S_{d-1})\setminus\{I\}$（子群）。由引理 2.3(a)，$d_F(P_n,P')\ge2\sqrt2\pi/3$，而 $d_F(Q^w,P')\le s_{\rm in}$，三角不等式即得下界。

(d) 与 (a) 相同，只是退出阈值改为 $D_w$；步数由定理 2.15 的表给出，$\beta=10^{-6}$ 下的不变性见定理 2.15(iv)。∎

**数值核验.** `scripts/T2/t2_protocol.py`（脚本中入口门按实际 $d$ 取 $\epsilon_4(d,\delta_{\rm inv})$，比定义 2.1 的 $\epsilon_4(16,\cdot)$ 略宽；由于仍有 $\Delta_4(Q)\le0.960$，定理 2.8 的证明对两种门都成立）：

- (A) 可容许写入，$\delta_n=\delta_{\rm adm}$，误差方向与残差对齐（最坏情形）；$d=6/8/16$ 分别运行 $N=3000/2000/500$ 步：全部放行，错误解码 0 次；最大写后距离 $0.692704\le s_{\rm acc}$；最大残差 $0.493527$，恰为 $s_{\rm fwd}(0.413)$，说明该界是尖锐的；最大再生步数 11（证书 12）。
- (B) 超界写入 $\delta_n\sim U(\delta_{\rm adm},\delta_{\rm safe})$，错误解码均为 0：$d=6$ 放行 1591、`REJECT_DELTA4_OUT_OF_BASIN` 1409；$d=8$ 放行 1046、拒绝 954；随机方向放行 2147、拒绝 853。
- (C) 四分之一转构造：$d_F=1.253102$ 处被拒；$d_F=1.254102$ 处被放行并错误解码。该构造的阈值解析地等于 $d_{\min}-s_{\rm fwd}(0.960-\epsilon_4)=1.25324656$（单平面旋转上 $\Delta_4=\sin^2(\sqrt2\,s)$ 精确成立），`scripts/T2/t2_constants_check.py` (2) 在其两侧验证：$t=1.2532456$ 时 $\Delta_4=0.95992055$，被拒；$t=1.2532476$ 时 $\Delta_4=0.95991944$，被放行。在 $\rho(S_5)$ 的 3-轮换上，SLSQP 找到的最近被放行错误态位于 $2.183689$（证明下界 $1.993582$）。
- (D) 写就绪阈值 $D_w$（`scripts/T2/t2r_constants.py`，$r$ 上界向上舍入，$\delta_{\rm adm}$ 下界向下舍入）：

  | $D_w$ | $0.413$ | $0.2$ | $0.1$ | $0.05$ | $0.01$ | $0.001$ |
  |---|---|---|---|---|---|---|
  | $r$ 上界 | $0.493585$ | $0.327920$ | $0.227607$ | $0.159592$ | $0.071113$ | $0.023243$ |
  | $\delta_{\rm adm}$ | $0.199177$ | $0.364843$ | $0.465156$ | $0.533170$ | $0.621649$ | $0.669520$ |

  $\delta_{\rm adm}(D_w)\ge\sqrt2\pi/8=0.555360$ 当且仅当 $D_w+\epsilon_4\le0.037286$。在 $D_w=0.01$ 下运行 $d=6$、$N=2000$ 的数据流：全部放行，0 次错误，最大步数 25（证书 26），最大残差 $0.065664$。
- 定向舍入：`scripts/T2/t2_constants_check.py` (5) 与 `scripts/T2/t2r_constants.py` 一致给出 $\delta_{\rm adm}\ge0.199177$、$\delta_{\rm safe}\ge0.759517$、fail-safe 阈值 $\ge1.253102$、不可察觉阈值 $\le1.253247$、3A 下界 $\ge1.993582$、退出时 $\theta_{\max}\le19.9973^\circ$。

**对 v2.0 的修改建议.** §9 IF1+IF2 的后置条件与异常语义应写入 (a)–(c) 的三个阈值：$\delta_{\rm adm}\ge0.199177$、$\delta_{\rm safe}\ge0.759517$、静默失败阈值 $1.2531$（3A 校验下 $\ge1.9936$）。替换文本见 §2.7(f)。

**推论 2.9（定时再生条件：修正的 (3.29)）【已证明】** 设两次写入之间不使用门控，而是运行连续流 $\dot U=-\eta\,\mathrm{grad}\,E$ 固定时长 $\Delta t$。设 $r_0\le r^*$，$\delta_n\le\delta_{\max}$，$r^*+\delta_{\max}<s_{\rm crit}$。若
$$\Delta t\ \ge\ T_{\rm cert}(r^*+\delta_{\max}\to r^*)=\frac{1}{\eta\mu}\int_{r^*}^{r^*+\delta_{\max}}\frac{d\sigma}{\gamma(\sigma)},\tag{2.1}$$
则对一切 $n$：写后距离 $\le r^*+\delta_{\max}$，$r_n\le r^*$，最近晶点恒为 $P_n$；由于全程 $d_F\le r^*+\delta_{\max}<s_{\rm crit}<1$，$\mathrm{dec}$ 在任意时刻都给出 $P_n$（引理 2.3(c)）。此外有三种变体：

- **有载情形**（定理 2.6；即第 1 章推论 1.12）：把 $\gamma$ 换成 $\gamma-\varepsilon/\sqrt2$，并要求 $s_-(\varepsilon)<r^*$，$r^*+\delta_{\max}<s_+(\varepsilon)$。
- **离散情形**：两次写入之间改为运行 $K$ 步 $T_2+\mathrm{NS}$（$h_k\mu<\frac12$，$\mu=8$，算术精确）。此时除 $r^*+\delta_{\max}<s_{\rm crit}$ 外还要求：(i) 每次写后态满足 $\det X_n^w>0$ 且 $\delta_\perp(X_n^w),\,\delta_2(X_n^w)\le\delta_{\rm inv}$；(ii) 命题 2.14 的递推从 $(S_0,D_0,\delta_0,\delta_0')=(r^*+\delta_{\max},\,2(r^*+\delta_{\max})^2,\,\delta_{\rm inv},\,\delta_{\rm inv})$ 出发，逐步满足命题 2.14 的前提（$S_k\le s_{\rm crit}$，$e\tau_k<1$，$1+\delta^{Y\prime}<3$），且 $K$ 步后 $S_K\le r^*$；(iii) 末态的 Gram 缺陷界 $\delta_K,\delta_K'\le\delta_{\rm inv}$。若物理写入是精确正交矩阵的右乘，则写后态的 Gram 缺陷等于再生末态的 Gram 缺陷，(i) 由 (iii) 自动保证。在这些条件下结论同上（$r_n$ 指 $d_F(\mathrm{polar}(X_n),P_n)$），并且由 $S_k+f_k<1$ 与引理 2.3(c)，每一步都有 $\mathrm{dec}(X_k)=P_n$。
- **在猜想 2.16 下**：(2.1) 可放宽为
  $$\Delta t\ge\frac{1}{\eta\mu}\ln\frac{\tan(\sqrt2(r^*+\delta_{\max}))}{\tan(\sqrt2r^*)},$$
  其中要求 $r^*+\delta_{\max}<r_{\rm vor}$。这是 v1.1 (3.29) 的 $d_F$ 版本：单平面时 $\tan(\sqrt2s)=\tan2\varphi$。v1.1 的原式以最大主角 $d_{\max}$ 表述，依赖 v1.1 Thm 3.15 自身的假设（$d_{\max}$ 至少以坐标平面速率收缩）。那是一个与猜想 2.16 不同的命题，同样未证明（数值上成立）。

**证明.** 对 $n$ 归纳。由定理 2.8(a) 的第 1 步，写后距离 $\le r_{n-1}+\delta_n\le r^*+\delta_{\max}<s_{\rm crit}$。由定理 2.4(c)，经过 $\Delta t$ 后 $s\le r^*$（初值越小，到达 $r^*$ 越早）。其余由引理 2.3 得到。有载情形改用定理 2.6(c)；离散情形改用命题 2.14 的单调递推。在猜想 2.16 下，$\dot s\le-\eta\mu R_{\rm cp}(s)$，由 $\int ds/\sin(2\sqrt2s)=\frac1{2\sqrt2}\ln\tan(\sqrt2s)$ 积分得 $\tan(\sqrt2s(t))\le e^{-\eta\mu t}\tan(\sqrt2s_0)$。∎

**数值核验.** `scripts/T2/t2_protocol.py` (E) 与 `scripts/T2/t2r_constants.py`，取 $\eta=1,\ \mu=8$（所需 $\Delta t$ 为充分条件，向上舍入）：

| $(r^*,\delta_{\max})$ | $(0.1,0.3)$ | $(0.3,0.5)$ | $(0.4936,0.1992)$ | $(0.2,0.7)$ | $(0.4,0.55)$ |
|---|---|---|---|---|---|
| 所需 $\Delta t$（(2.1)） | $0.18706$ | $0.20261$ | $0.07448$ | $0.33139$ | $0.30877$ |
| tan 律（依赖猜想 2.16） | $0.18688$ | $0.19370$ | $0.07182$ | $0.30202$ | $0.23980$ |
| 离散证书步数 $K$（三壳 / 常步长 $h=0.0113$） | $18$ / $17$ | $20$ / $20$ | $11$ / $8$ | $26$ / $34$ | $30$ / $42$ |

离散一行来自 `scripts/T2/t2r_checks2.py` (B)（区间算术，40 位，外向舍入）：所有情形末态 Gram 缺陷界 $\le3.6\times10^{-9}<\delta_{\rm inv}$，条件 (iii) 成立。

**对 v2.0 的修改建议.** v2.0 采用门控再生（S1→S2），本身不依赖 (2.1)。但凡是引用 v1.1 Thm 5.2(c) / Thm 6.8 的“定时快照（snap）”之处，都应附上条件 (2.1)（有载时用第 1 章推论 1.12 的时长）。替换文本见 §2.7(a)–(c)。

### 2.4 离散 $T_2+\mathrm{NS}$：精确代数事实与误差引理

**引理 2.10（生成元符号、梯度界与逆向界）【已证明】** 设 $U\in O(d)$，$Q\in\mathrm{SO}(d)$，$h>0$，$\hat A:=h\mu\,\mathrm{skew}(Q^TQ^{\odot3})$。

(a)（符号）$Q\hat A=-h\,\mathrm{grad}\,E(Q)$，因此 $\frac{d}{d\tau}E(Qe^{\tau\hat A})|_0=-h\|\mathrm{grad}\,E(Q)\|_F^2\le0$。

(b)（Hadamard 积的算子范数）$\|A\odot B\odot C\|_{\rm op}\le\|A\|_{\rm op}\|B\|_{\rm op}\max_{ab}|C_{ab}|$。特别地，$\|U^{\odot3}\|_{\rm op}\le1$。

(c)（梯度界）$\|\mathrm{grad}\,E(U)\|_F^2\le\frac{\mu^2}{2}\Delta_4(U)$。

(d)（逆向界与 Lipschitz 性）对 $P\in B_d^+$，$\Delta_4(Q)\le4(d-\mathrm{tr}(P^TQ))=2\|Q-P\|_F^2\le2\,d_F(Q,P)^2$；$\sqrt{\Delta_4}$ 在 $(\mathrm{SO}(d),d_F)$ 上是 $\sqrt2$-Lipschitz 的。

(e) $\|\mathrm{grad}\,E(Q)\|_F\le\mu\,\min(s,\sqrt{\Delta_4(Q)/2})$，其中 $s=d_F(Q,B_d^+)$。

**证明.**

(a) 由 $\mathrm{grad}\,E$ 的表达式直接得到。

(b) 设 $v$ 为单位向量。由 Cauchy–Schwarz，
$$\Big(\sum_bA_{ab}B_{ab}C_{ab}v_b\Big)^2\le\Big(\sum_bA_{ab}^2\Big)\Big(\sum_bB_{ab}^2C_{ab}^2v_b^2\Big)\le\|A\|_{\rm op}^2\sum_bB_{ab}^2C_{ab}^2v_b^2,$$
这里用到行范数不超过算子范数。对 $a$ 求和，并用列范数不超过 $\|B\|_{\rm op}$，即得结论。取 $A=B=C=U$ 得第二句。

(c) 先作共轭：$\|\mathrm{skew}(U^TU^{\odot3})\|_F=\|\mathrm{skew}(U^{\odot3}U^T)\|_F$，后者的 $(a,c)$ 元为 $\frac12\sum_bU_{ab}U_{cb}(x_{ab}-x_{cb})$。对 $x,y\in[0,1]$ 有 $(x-y)^2\le|x-y|(x+y)\le x+y$，且 $\sum_b(x_{ab}+x_{cb})=2$。由 Cauchy–Schwarz，
$$\Big(\sum_b|U_{ab}U_{cb}||x_{ab}-x_{cb}|\Big)^2\le\Big(\sum_bx_{ab}x_{cb}\Big)\sum_b(x_{ab}-x_{cb})^2\le2\sum_bx_{ab}x_{cb}.$$
对 $a\ne c$ 求和：
$$\|\mathrm{skew}\|_F^2\le\tfrac12\sum_b\Big[\big(\textstyle\sum_ax_{ab}\big)^2-\sum_ax_{ab}^2\Big]=\tfrac12\Delta_4 .$$

(d) **逆向界.** 不妨设 $P=I$。由行和为 1，
$$\Delta_4=\sum_a\Big[x_{aa}(1-x_{aa})+\sum_{b\ne a}x_{ab}(1-x_{ab})\Big]\le2\sum_a(1-x_{aa})\le4\sum_a(1-|Q_{aa}|)\le4(d-\mathrm{tr}\,Q)=2\|Q-I\|_F^2,$$
再由弦长不超过弧长得到 $\le2d_F^2$。**Lipschitz 性.** 沿单位速度测地线，由 (c)，$|\frac{d}{d\sigma}\Delta_4|\le\frac4\mu\|\mathrm{grad}\,E\|\le2\sqrt2\sqrt{\Delta_4}$，于是 $|\frac{d}{d\sigma}\sqrt{\Delta_4+\epsilon}|\le\sqrt2$；积分后令 $\epsilon\to0$。

(e) 由 (c)(d)：$\|\mathrm{grad}\,E\|^2\le\frac{\mu^2}2\Delta_4\le\mu^2d_F(Q,P)^2$ 对一切 $P\in B_d^+$ 成立。∎

**数值核验.** `scripts/T2/t2_lemmas.py`：L1 $\max\|Q\hat A+h\,\mathrm{grad}\,E\|_F=1.53\times10^{-17}$。L2 随机 20000 个样本 $\max\|\mathrm{grad}\,E\|^2/(\mu^2\Delta_4/2)=0.999994$，对抗检验比值在 $0.99955$ 到 $0.99978$ 之间；坐标平面 $s=10^{-6}$ 时比值为 $0.999999999998$，此处 $\to1$，说明常数 $\frac12$ 是尖锐的。$\max\|\mathrm{grad}\,E\|/(\mu s)=0.999985$。

**对 v2.0 的修改建议.** v2.0 §4.2 第 2 条的逆向界链 $\Delta_4\le4(d-\mathrm{tr}P^TQ)=2\|Q-P\|_F^2\le2d_F^2$ 正确，可附上 (d) 的三行证明。建议另补“$\|\mathrm{grad}\,E\|_F^2\le\frac{\mu^2}2\Delta_4$”，它是离散证书中二次余项的关键。

**引理 2.11（曲率界）【已证明】**

(a) 在整个 $\mathrm{SO}(d)$ 上 $\mathrm{Hess}\,E\preceq\mu\,\mathrm{Id}$。由此，当 $h\mu<2$ 时：
$$E(Qe^{\hat A})\le E(Q)-h(1-\tfrac{h\mu}2)\|\mathrm{grad}\,E(Q)\|^2,\qquad \Delta_4(Qe^{\hat A})\le\Delta_4(Q).$$

(b) 令 $F_P(U)=\frac12d_F(U,P)^2$。在 $\{U:P^TU\ \text{无特征值}\ -1\}$ 上，$F_P$ 光滑，$\mathrm{grad}\,F_P(U)=U\log(P^TU)$，且 $\mathrm{Hess}\,F_P\preceq\mathrm{Id}$。

(c) 对任意 $V\in\mathrm{SO}(d)$ 与 $A,B\in\mathfrak{so}(d)$，$d_F(Ve^A,Ve^B)\le\|A-B\|_F$。

**证明.**

(a) 取测地线 $c(\tau)=Ue^{\tau\Omega}$，$\|\Omega\|_F=1$，记 $W=U\Omega$，$M=U^TU^{\odot3}$。由 $c''=c\,\Omega^2$ 得
$$\tfrac{d^2}{d\tau^2}E(c)\big|_0=-3\mu\sum_{ab}x_{ab}W_{ab}^2+\mu\langle M,\Omega^T\Omega\rangle\le\mu\|M\|_{\rm op}\,\mathrm{tr}(\Omega^T\Omega)\le\mu,$$
这里用到 $\Omega^T\Omega\succeq0$ 与 $\|M\|_{\rm op}\le\|U^{\odot3}\|_{\rm op}\le1$（引理 2.10(b)）。沿 $Qe^{\tau\hat A}$ 作带积分余项的 Taylor 展开即得下降不等式。

(b) 不妨设 $P=I$，令 $X=\log U$。沿测地线 $Ue^{\tau Y}$ 有 $\frac{d}{d\tau}\log(Ue^{\tau Y})|_0=\phi(\mathrm{ad}_X)Y$，$\phi(z)=z/(1-e^{-z})$。于是 $dF=\langle X,Y\rangle$，$\mathrm{Hess}\,F[UY,UY]=\langle\phi(\mathrm{ad}_X)Y,Y\rangle=\langle\mathrm{Re}\,\phi(\mathrm{ad}_X)Y,Y\rangle$。$\mathrm{ad}_X$ 是斜伴随的，特征值为 $i\lambda$，$\lambda\in\{\pm\theta_j\pm\theta_k,\pm\theta_j,0\}$；主对数的 $|\theta_j|<\pi$，故 $|\lambda|<2\pi$。而 $\mathrm{Re}\,\phi(i\lambda)=\frac\lambda2\cot\frac\lambda2\le1$，故 $\mathrm{Hess}\,F\preceq\mathrm{Id}$。等价地，这是非负截面曲率下的 Hessian 比较定理（Petersen, *Riemannian Geometry*；文献待核）。

(c) 令 $A_\tau=A+\tau(B-A)$，则 $\frac{d}{d\tau}e^{A_\tau}=e^{A_\tau}\,\frac{1-e^{-\mathrm{ad}_{A_\tau}}}{\mathrm{ad}_{A_\tau}}(B-A)$（Hall, *Lie Groups, Lie Algebras, and Representations*；文献待核）。该算子是正规算子，特征值的模为 $|\sin(\lambda/2)/(\lambda/2)|\le1$，故曲线 $e^{A_\tau}$ 的长度 $\le\|B-A\|_F$。左不变性给出含 $V$ 的形式。∎

**数值核验.** `scripts/T2/t2_lemmas.py`：L3 随机样本上 $\max d^2E/\mu=1.000000$，$d=3,4$ 的对抗检验为 $1.0000000000$，说明 (a) 是尖锐的。L4 随机样本上 $\max d^2F=1.000001$（有限差分误差），Lie 公式 $0.84362941$ 与有限差分 $0.84362923$ 一致。L8 $\max d_F(e^A,e^B)/\|A-B\|_F=1.00000000$。

**对 v2.0 的修改建议.** 无（v2.0 未使用凸性）。对 v1.1 Thm 6.8 证明梗概中“$\pi/4$ 球内严格凸”的处理，见第 1 章命题 1.9 与 §2.7(c)。

**引理 2.12（$T_2$ 与 NS 的精确代数事实）【已证明】** 设 $A\in\mathfrak{so}(d)$，$A=\sum_j\theta_jJ_j$，$J_j$ 是不变平面 $\Pi_j$ 上的单位旋转生成元。

(a)（$T_2$ 的 Gram 结构）$T_2(A)^TT_2(A)=I+\frac14A^4\succeq I$，奇异值为 $\sqrt{1+\theta_j^4/4}$，$\det T_2\ge1$；$\|\tfrac14A^4\|_{\rm op}=\tfrac14\|A\|_{\rm op}^4\le\tfrac1{16}\|A\|_F^4$；$\|\tfrac14A^4\|_F\le\|A\|_F^4/(8\sqrt2)$。

(b)（$T_2$ 的极因子）$\mathrm{polar}(T_2(A))=\exp(\Delta_2(A))$，其中
$$\Delta_2(A):=\sum_j\psi(\theta_j)J_j,\qquad \psi(\theta)=\mathrm{atan2}(\theta,1-\theta^2/2);$$
并且 $[\Delta_2(A),A]=0$，$|\psi(\theta)-\theta|\le|\theta|^3/6$，$\|\Delta_2(A)-A\|_F\le\|A\|_F^3/12$，$0<\psi'\le\frac{1+\sqrt2}{2}$。

(c)（极因子的等变性）对正交 $V$ 与可逆 $M$，$\mathrm{polar}(VM)=V\,\mathrm{polar}(M)$，$\mathrm{polar}(MV)=\mathrm{polar}(M)V$。

(d)（NS）设 $Y=U\Sigma V^T$ 可逆，$G=Y^TY-I$。则 $R_{\rm NS}(Y)=U\frac{\Sigma(3I-\Sigma^2)}2V^T$，且 $R_{\rm NS}(Y)^TR_{\rm NS}(Y)-I=-\tfrac14G^2(3I-G)$（精确）。若 $\sigma_{\max}(Y)<\sqrt3$，则极因子不变，且
$$\|G_+\|_F\le\tfrac14\|G\|_F\|G\|_{\rm op}(3+\|G\|_{\rm op}),\qquad \|G_+\|_{\rm op}\le\tfrac14\|G\|_{\rm op}^2(3+\|G\|_{\rm op}).$$
若某个 $\sigma_i>\sqrt3$，极因子必定改变。

**证明.**

(a) $A$ 与 $A^2$ 可交换，$T_2^T=I-A+\frac12A^2$，故 $T_2^TT_2=(I+\frac12A^2)^2-A^2=I+\frac14A^4$。在 $\Pi_j$ 上 $A^4=\theta_j^4I_2$。又 $\|A^4\|_F^2=2\sum\theta_j^8\le2\big(\sum\theta_j^2\big)^4=2\big(\|A\|_F^2/2\big)^4$。

(b) 在 $\Pi_j$ 上，$T_2=(1-\frac{\theta^2}2)I+\theta J=\rho\,e^{\psi J}$，$\rho=\sqrt{1+\theta^4/4}$；在 $\ker A$ 上 $T_2=I$。故 $T_2=e^{\Delta_2}\sqrt{I+A^4/4}$，两个因子可交换，前者即为极因子。误差估计：$\psi'(\theta)=\frac{1+\theta^2/2}{1+\theta^4/4}$，从而 $\psi'-1=\frac{(\theta^2/2)(1-\theta^2/2)}{1+\theta^4/4}$。对一切 $\theta$ 有 $|1-\frac{\theta^2}2|\le1+\frac{\theta^4}4$（$\theta^2\le2$ 时显然；$\theta^2>2$ 时，二次式 $u^2-u+2$ 的判别式为负）。故 $|\psi'-1|\le\theta^2/2$，积分得 $|\psi-\theta|\le|\theta|^3/6$。于是 $\|\Delta_2-A\|_F^2=2\sum(\psi(\theta_j)-\theta_j)^2\le\frac1{18}\sum\theta_j^6\le\frac1{18}(\sum\theta_j^2)^3=\|A\|_F^6/144$。$\psi'$ 的最大值在 $\theta^2=2(\sqrt2-1)$ 处取到。

(c) 若 $M=WP$ 为极分解，则 $VM=(VW)P$，$MV=(WV)(V^TPV)$。

(d) 由 $Y^TY=V\Sigma^2V^T$ 得第一式。对 $\lambda=\sigma^2-1$，$(1+\lambda)(2-\lambda)^2/4=1-\frac34\lambda^2+\frac14\lambda^3$，即 Gram 恒等式。对角元 $\sigma(3-\sigma^2)/2>0$ 当且仅当 $\sigma<\sqrt3$，由此得到极因子不变及其否定。范数界逐特征值估计即可。∎

**数值核验.** `scripts/T2/t2_lemmas.py`：L5 Gram 恒等式误差 $9.5\times10^{-16}$；随机检验 $\max\|\Delta_2-A\|_F/(\|A\|_F^3/12)=0.999940$，对抗检验 $0.999985$；$\|[\Delta_2,A]\|=1.4\times10^{-14}$；$\psi'_{\max}=1.207107=(1+\sqrt2)/2$。L6 等变性误差 $1.1\times10^{-14}$；NS 的极因子变化 $1.8\times10^{-14}$，Gram 恒等式误差 $1.7\times10^{-15}$；反例 $\sigma=1.8>\sqrt3$：$\det\mathrm{polar}$ 由 $+1$ 翻为 $-1$。

**对 v2.0 的修改建议.** v2.0 §4.2 引理 B.1 中写出公式的各式均正确；第 1 条第 4 款列出的“精确离流形缺陷传播、生成元偏差、五阶极因子对易子界”没有给出公式，无法核对，本章对应的显式界是命题 2.14 证明第 5 步的 Gram 递推、引理 2.13(b) 与引理 2.13(d)。建议把“全局三次极角畸变 $\|\Delta_2(A)-A\|_F\le\frac1{12}\|A\|_F^3$”的证明写为 (b) 中的标量不等式 $|\psi(\theta)-\theta|\le|\theta|^3/6$ 加平面分解；NS 的“极角零扰动”在 v2.0 中已附条件 $\sigma_i\in(0,\sqrt3)$；建议补一句：在证书中该条件由 $1+\delta_2(Y)<3$ 保证，而第一次 NS 之后全部奇异值 $\le1$，所以 $m\ge2$ 时其余各次 NS 自动满足该条件。v2.0 的 $\delta_{\perp,+}\le\frac{3+\delta_2}4\delta_\perp^2$ 与 (d) 一致（因 $\delta_2\le\delta_\perp$）。

**引理 2.13（离流形误差）【已证明】** 设 $X=QH$，$Q=\mathrm{polar}(X)$，$H=(X^TX)^{1/2}$，$\|X^TX-I\|_F\le\delta$，$\|X^TX-I\|_{\rm op}\le\delta'<1$。令
$$M=\sqrt{1+\delta'},\qquad f=\frac{\delta}{1+\sqrt{1-\delta'}},\qquad e=\frac{\delta'}{1+\sqrt{1-\delta'}}.$$

(a) $\|X-Q\|_F=\|H-I\|_F\le f$，$\|H-I\|_{\rm op}\le e$，$\|X\|_{\rm op}\le M$。

(b)（生成元）$\|\mathrm{skew}(X^TX^{\odot3})-\mathrm{skew}(Q^TQ^{\odot3})\|_F\le4M^3f$。

(c)（$\Delta_4$ 传输）$|\Delta_4(X)-\Delta_4(Q)|\le\sqrt d(1+M+M^2+M^3)f\le\epsilon_4(d,\delta)$；最后一个不等号来自 $\delta'\le\delta$ 以及关于 $\delta'$ 的单调性。

(d)（极分解扰动）设 $T$ 可逆，$\sigma_{\min}(T)\ge1$，且 $e\|T\|_{\rm op}<1$。则
$$d_F(\mathrm{polar}(HT),\mathrm{polar}(T))\le\frac fe\big(-\ln(1-e\|T\|_{\rm op})\big).$$

**证明.**

(a) $H-I$ 的特征值为 $\sigma_i-1=(\sigma_i^2-1)/(\sigma_i+1)$，且 $\sigma_i\ge\sqrt{1-\delta'}$。

(b) 分解 $X^TX^{\odot3}-Q^TQ^{\odot3}=(X-Q)^TX^{\odot3}+Q^T(X^{\odot3}-Q^{\odot3})$。第一项：由引理 2.10(b)，$\|X^{\odot3}\|_{\rm op}\le M^3$，该项 $\le fM^3$。第二项：$|x^3-q^3|\le3M^2|x-q|$，该项 $\le3M^2f$。$\mathrm{skew}$ 是压缩，且 $M\ge1$，合计 $\le(M^3+3M^2)f\le4M^3f$。

(c) 由 $|x^4-q^4|\le|x-q|\,|x^3+x^2q+xq^2+q^3|$ 及 Cauchy–Schwarz，
$$|\Delta_4(X)-\Delta_4(Q)|\le f\,\|X^{\odot3}+X^{\odot2}\odot Q+X\odot Q^{\odot2}+Q^{\odot3}\|_F ,$$
四个 Hadamard 积的 Frobenius 范数分别不超过 $\sqrt d$ 乘以 $M^3,M^2,M,1$（引理 2.10(b)）。

(d) 取路径 $N(\tau)=(I+\tau(H-I))T$，$\tau\in[0,1]$。由 Weyl 不等式，$\sigma_{\min}(N(\tau))\ge1-\tau e\|T\|_{\rm op}$。若 $N=WP$，则 $K=W^T\dot W$ 斜对称，并满足 $KP+PK=2\,\mathrm{skew}(W^T\dot N)$；在 $P$ 的特征基下 $K_{ij}=2[\mathrm{skew}(W^T\dot N)]_{ij}/(p_i+p_j)$，故 $\|\dot W\|_F\le\|\dot N\|_F/\sigma_{\min}(N)$。又 $\|\dot N\|_F\le f\|T\|_{\rm op}$，积分得路径长度 $\le\frac fe(-\ln(1-e\|T\|_{\rm op}))$，而 $d_F$ 不超过路径长度。另见 Higham, *Functions of Matrices*（2008）第 8 章（文献待核）。∎

**数值核验.** `scripts/T2/t2_lemmas.py`：L7 对一般 $T$ 的极分解扰动比值最大 $0.9236$；L9 生成元比值最大 $0.2407$；L10 $\max|\Delta_4(X)-\Delta_4(Q)|/\epsilon_4=0.999943$，$\epsilon_4$ 几乎尖锐；$\epsilon_4(16)=8.00008\times10^{-5}$，$\epsilon_4(8)=5.6569\times10^{-5}$，$\epsilon_4(6)=4.8990\times10^{-5}$。`scripts/T2/t2r_onestep_adv.py` (3) 对离流形方向作对抗搜索：(d) 在证书实际使用的 $T=T_2(A)$ 上比值最大仅 $0.0598$（$T$ 近乎正交时极因子扰动是二阶的，该界很松），(b) 的对抗比值最大 $0.2849$。

**对 v2.0 的修改建议.** v2.0 §4.2 第 1 条的 $\epsilon_4(d,\delta)$ 公式在下述读法下正确且几乎尖锐，但 v2.0 没有定义 $\eta_\perp$ 与 $M_X$（第 1 章命题 1.21）。建议注明 $M_X=\sqrt{1+\delta}$（$\ge\|X\|_2$）、$\eta_\perp(\delta)=\delta/(1+\sqrt{1-\delta})=1-\sqrt{1-\delta}$，与第 1 章引理 1.18 的读法一致（另见命题 2.20）。

### 2.5 单步证书与最坏步数

**命题 2.14（单步证书）【已证明】** 设 $P\in B_d^+$，$Q_k=\mathrm{polar}(X_k)\in\mathrm{SO}(d)$，并且 $d_F(Q_k,P)\le S_k\le s_{\rm crit}$，$\Delta_4(Q_k)\le D_k$，$\delta_\perp(X_k)\le\delta_k$，$\delta_2(X_k)\le\delta_k'<1$，$0<h\mu<\frac12$。以 $(\delta_k,\delta_k')$ 按引理 2.13 定义 $f,e,M$，再令
$$m_k=\min(S_k^2,D_k/2),\quad a_k=h\mu\sqrt{m_k},\quad o_k=4h\mu M^3f,\quad n_k=a_k+o_k,\quad \theta_k=n_k/\sqrt2,$$
$$\tau_k=\sqrt{1+\theta_k^4/4},\quad t_k=n_k^3/12,\quad p_k=\frac fe\big(-\ln(1-e\tau_k)\big)\ (\text{要求}\ e\tau_k<1),$$
$$\Psi_h(S,D)=\sqrt{\max\big(0,\ S^2-2h\mu S\gamma(S)+h^2\mu^2\min(S^2,D/2)\big)},$$
$$S_{k+1}=\Psi_h(S_k,D_k)+t_k+o_k+p_k,\qquad D_{k+1}=\min\Big(\big(\sqrt{D_k}+\sqrt2(t_k+o_k+p_k)\big)^2,\ 2S_{k+1}^2\Big),$$
$$\delta^Y=\tau_k^2\delta_k+\frac{n_k^4}{8\sqrt2},\qquad \delta^{Y\prime}=\tau_k^2\delta_k'+\frac{\theta_k^4}4,\qquad (\delta_{k+1},\delta_{k+1}')=\mathcal N^m(\delta^Y,\delta^{Y\prime}),$$
其中 $\mathcal N(a,b)=(\frac14ab(3+b),\frac14b^2(3+b))$。若还有 $1+\delta^{Y\prime}<3$，则 $X_{k+1}=R_{\rm NS}^m(X_kT_2(A_k))$ 满足 $d_F(Q_{k+1},P)\le S_{k+1}$，$\Delta_4(Q_{k+1})\le D_{k+1}$，$\delta_\perp(X_{k+1})\le\delta_{k+1}$，$\delta_2(X_{k+1})\le\delta_{k+1}'$，$\det X_{k+1}>0$。此外：

- **单调性.** 映射 $(S,D,\delta,\delta')\mapsto(S_{k+1},D_{k+1},\delta_{k+1},\delta'_{k+1})$ 对每个变元都单调不减。
- **加法形式.**
  $$\Psi_h(S,D)\le S-h\mu\gamma(S)+\frac{h^2\mu^2\big(\min(S^2,D/2)-\gamma(S)^2\big)_+}{2S(1-h\mu)}.$$

**证明.** 由左不变性，不妨设 $P=I$，记 $s_k=d_F(Q_k,I)$。

1. **理想测地步.** 令 $\hat Q=Q_ke^{\hat A_k}$，$\hat A_k=h\mu\,\mathrm{skew}(Q_k^TQ_k^{\odot3})$。由引理 2.10(a)(e)，测地线 $c(\tau)=Q_ke^{\tau\hat A_k}$ 的初速度为 $-h\,\mathrm{grad}\,E(Q_k)$，且 $\|\hat A_k\|_F\le h\mu s_k\le s_k/2$。因此 $d_F(c(\tau),I)\le1.5s_{\rm crit}<\sqrt2\pi$，$F=\frac12d_F^2$ 沿 $c$ 光滑。由引理 2.11(b)，$\mathrm{Hess}\,F\preceq\mathrm{Id}$。由 Taylor 展开及定理 2.4 证明中的一阶变分恒等式 $\langle\mathrm{grad}\,F,\mathrm{grad}\,E\rangle=\mu sR$，
   $$d_F(\hat Q,I)^2\le s_k^2-2h\mu s_kR_I(s_k,\hat\Omega_k)+h^2\|\mathrm{grad}\,E(Q_k)\|^2\le q(s_k),$$
   其中 $q(s):=s^2-2h\mu s\gamma(s)+h^2\mu^2\min(s^2,D_k/2)$，第二个不等号用了引理 2.2(a) 与 2.10(e)。由引理 2.5(c)，$q'(s)\ge2s-2h\mu(\gamma+s\gamma')\ge2s(1-2h\mu)\ge0$，故 $q(s_k)\le q(S_k)$，从而 $d_F(\hat Q,I)\le\Psi_h(S_k,D_k)$。由引理 2.11(a)，$\Delta_4(\hat Q)\le\Delta_4(Q_k)\le D_k$。
2. **用 $X_k$ 计算生成元.** 由引理 2.13(b)，$\|A_k-\hat A_k\|_F\le o_k$。故 $\|A_k\|_F\le n_k$，$\|A_k\|_{\rm op}\le\theta_k$。由引理 2.11(c)，$d_F(Q_ke^{A_k},\hat Q)\le o_k$。
3. **$T_2$ 的畸变.** 由引理 2.12(b)，$Q_k\,\mathrm{polar}(T_2(A_k))=Q_ke^{\Delta_2(A_k)}$，且 $d_F(Q_ke^{\Delta_2(A_k)},Q_ke^{A_k})\le t_k$。
4. **离流形畸变.** $Y_k=Q_kH_kT_2(A_k)$，由引理 2.12(c)，$\mathrm{polar}(Y_k)=Q_k\,\mathrm{polar}(H_kT_2(A_k))$。对 $T=T_2(A_k)$（$\sigma_{\min}\ge1$，$\|T\|_{\rm op}\le\tau_k$）应用引理 2.13(d)，得 $d_F(\mathrm{polar}(Y_k),Q_k\,\mathrm{polar}(T_2(A_k)))\le p_k$。
5. **NS.** 由 $Y_k^TY_k-I=\frac14A_k^4+T_2^T(X_k^TX_k-I)T_2$ 及引理 2.12(a)，得 $\delta_\perp(Y_k)\le\delta^Y$，$\delta_2(Y_k)\le\delta^{Y\prime}$。条件 $1+\delta^{Y\prime}<3$ 蕴含 $\sigma_{\max}(Y_k)<\sqrt3$，故第一次 NS 保持极因子；此后所有奇异值 $\le1$，后续各次 NS 也保持极因子。Gram 缺陷按 $\mathcal N$ 演化（引理 2.12(d)）。$\det(H_kT_2)>0$，所以 $Q_{k+1}\in\mathrm{SO}(d)$，且 $\det X_{k+1}>0$。
6. **合并.** 由三角不等式得 $d_F(Q_{k+1},I)\le S_{k+1}$。由 $\sqrt{\Delta_4}$ 的 $\sqrt2$-Lipschitz 性（引理 2.10(d)）以及 $d_F(Q_{k+1},\hat Q)\le t_k+o_k+p_k$，得 $D_{k+1}$ 的第一个界；第二个界即逆向界。
7. **单调性与加法形式.** 各项关于其变元单调（$p_k=f\tau_k\cdot\phi(e\tau_k)$，$\phi(x)=-\ln(1-x)/x$ 递增）。对加法形式，令 $a=S-h\mu\gamma\ge S(1-h\mu)>0$，并用 $\sqrt{a^2+b}\le a+b_+/(2a)$。∎

**数值核验.**

- `scripts/T2/t2_onestep_check.py`：5040 个被放行的随机态（$d\in\{3,\dots,16\}$，$s\le0.968$，$h\in[0.0005,0.0624]$，缺陷取 $0$、$10^{-8}$ 或 $10^{-5}$），$\max[s_{k+1}-S_{k+1}]=-5.28\times10^{-9}$；理想步不等式的最大违反量 $+6.7\times10^{-16}$，属舍入误差。只对旋转方向作的 Nelder–Mead 对抗搜索（$d=3,4,6$）给出 $\max[s_1-S_1]\le-2.30\times10^{-3}$。
- `scripts/T2/t2r_onestep_adv.py`（独立实现，按上面印出的公式重写）：对旋转方向与离流形因子 $H=(I+\delta G)^{1/2}$（$\|G\|_F=1$，故 $\delta_\perp=\delta$ 精确）同时作对抗搜索，$\delta\in\{10^{-5},10^{-3},3\times10^{-2}\}$，$d=3,4,6$，$(s,h)$ 取 6 组（含 $s=0.968$、$h=0.0624$）。结果：$\max[s_1-S_1]=-7.90\times10^{-5}$；误差预算比 $d_F(Q_1,Qe^{\hat A})/(t+o+p)\le0.8009$（单独检验引理 2.11(c)、2.12(b)、2.13(b)(d) 的组合）；$\max[\Delta_4(Q_1)-D_1]=-7.26\times10^{-3}$；Gram 缺陷比 $\le0.9986$（NS 的 Gram 界近乎尖锐）；$m=2$ 时 $\max[s_1-S_1]=-3.85\times10^{-2}$。随机 3000 态（$d\le12$，$\delta\le3\times10^{-2}$，$m\in\{1,2\}$）：$\max[s_1-S_1]=-5.38\times10^{-6}$，$\max[\Delta_4(Q_1)-D_1]=-1.63\times10^{-7}$，Gram 界的最大违反量 $+1.0\times10^{-15}$（舍入），预算比 $\le0.7736$。
- **坐标平面上的紧度**（`scripts/T2/t2_onestep_check.py`）：

  | $(s,h)$ | 证书下降量 | 实际下降量 |
  |---|---|---|
  | $(0.05,0.0624)$ | $0.024814$ | $0.024878$ |
  | $(0.45,0.045)$ | $0.107910$ | $0.121819$ |
  | $(0.968,0.0025)$ | $0.000478$ | $0.002778$ |

  在入口门边界附近证书损失约 5.8 倍，这一损失完全来自 $\gamma(s_{\rm in})=0.028357\ll R_{\rm cp}(s_{\rm in})=0.138564$。加法形式：在 $s_{\rm in}$、$h=0.0025$ 处，下降项 $h\mu\gamma=0.000567$，余项 $\le0.000101$，净下降 $0.000468$（`scripts/T2/t2_certificate.py`）。

**对 v2.0 的修改建议.** v2.0 §4.2 应把本命题的递推列为“三壳步数”的唯一依据，并注明三点：所用的锁定下界是 $\gamma$；单调性需要 $h\mu<\frac12$，即 $h<0.0625$；Gram 缺陷如何传递。

**定理 2.15（无神谕 $T_2+\mathrm{NS}$ 再生的最坏步数证书）【已证明】**（计算机辅助证明。）设 $d\le16$，$\mu=8$，$\delta_{\rm inv}=10^{-5}$，$m\ge1$，算术精确。设 $X_0$ 通过 $\mathrm{Gate}_{\rm in}$，$P_0:=\mathrm{dec}(X_0)$；或者更一般地，设 $\det X_0>0$，$\delta_\perp(X_0),\delta_2(X_0)\le\delta_{\rm inv}$，且存在 $P_0\in B_d^+$ 使 $d_F(Q_0,P_0)\le S_0^*\le s_{\rm in}$、$\Delta_4(Q_0)\le D_0^*\le0.960$（例如定理 2.8 中可容许写入后的 $(S_0^*,D_0^*)=(s_{\rm acc},0.960)$）。以步长 $(h_k)$（$h_k\mu<\frac12$）运行 $T_2+\mathrm{NS}$。令 $(S_k,D_k,\delta_k,\delta_k')$ 为命题 2.14 的递推，初值为 $(S_0^*,D_0^*,\delta_{\rm inv},\delta_{\rm inv})$（通过入口门时取 $(S_0^*,D_0^*)=(s_{\rm in},0.960)$）。对退出阈值 $D_w\in(0,0.413]$（默认 $D_w=0.413$，即 $\mathrm{Gate}_{\rm out}$）令
$$K(D_w):=\min\{k:\ 2S_k^2+\epsilon_4(16,\delta_k)\le D_w\},\qquad K:=K(0.413).$$
则：

(i) 对一切 $k\le K(D_w)$：$d_F(Q_k,P_0)\le S_k$，且区间程序逐步验证 $S_k\le0.968340<s_{\rm crit}$；$P_0$ 是 $Q_k$ 唯一的最近晶点，$\mathrm{dec}(X_k)=P_0$，$\det X_k>0$。

(ii) 退出检验 $\Delta_4(X_k)\le D_w$ 至迟在第 $K(D_w)$ 步成立；无论在哪一步首次成立，此时 $d_F(Q_k,P_0)\le s_{\rm fwd}\big(D_w+\epsilon_4(16,\max_{j\le K(D_w)}\delta_j)\big)$。对下表各情形，该界在 $D_w=0.413$ 时 $\le0.4935848$（$\le s_{\rm out}$ 的六位上舍入值 $0.493585$），在 $D_w=0.01$ 时 $\le0.0711128$。

(iii) 用区间算术（外向舍入）求值得到下表：

| 调度 | 证明步数 $K$ | 退出时 $S_K\le$ | 退出检验裕度 $\ge$ |
|---|---|---|---|
| v2.0：$0.0025\times241,\ 0.020\times58,\ 0.045\times10$ | **147** | $0.453402$ | $1.853\times10^{-3}$ |
| v2.0，第 3 壳改为 $0.035\times9$ | **147** | $0.453402$ | $1.853\times10^{-3}$ |
| 三壳：$0.007\times10,\ 0.015\times14,\ 0.045\times9$ | **33** | $0.434806$ | $3.488\times10^{-2}$ |
| 常步长 $h=0.0113$ | 46 | $0.452558$ | $3.383\times10^{-3}$ |
| 三壳，自 $s_{\rm acc}$ 出发 | 12 | $0.436263$ | $3.234\times10^{-2}$ |
| v2.0 调度，自 $s_{\rm acc}$ 出发 | 37 | $0.447829$ | $1.189\times10^{-2}$ |
| 三壳，目标 $\Delta_4\le0.01$（自 $s_{\rm in}$ / 自 $s_{\rm acc}$） | 38 / 26 | $0.069201$ / $0.047279$ | $4.224\times10^{-4}$ / $5.529\times10^{-3}$ |

因此 v2.0 的“309 / 308 步”作为上界成立，但退出门至迟在第 147 步、即第一壳内就已触发；最坏情形下第二、三壳从不需要。$m=2$ 时三壳仍为 33 步。

(iv)（扰动预算）设实现的每一步在极因子（$d_F$）和两个 Gram 缺陷上都与精确步相差至多 $\beta$；在递推中把 $t_k+o_k+p_k$ 换成 $t_k+o_k+p_k+\beta$，并给 $(\delta_{k+1},\delta'_{k+1})$ 各加 $\beta$。区间算术给出：

| 调度 | 步数不变的最大 $\beta$ | $\beta=10^{-5}$ | $\beta=2\times10^{-5}$ | $\beta=6\times10^{-5}$ | 仍有证书的最大 $\beta$ |
|---|---|---|---|---|---|
| v2.0（自 $s_{\rm in}$） | $1.2\times10^{-6}$（147 步） | 149 | 150 | 156 | $3.03\times10^{-4}$ |
| 三壳（自 $s_{\rm in}$） | $7.5\times10^{-6}$（33 步） | 34 | 34 | 35 | $1.224\times10^{-4}$ |

自 $s_{\rm acc}$ 出发时，$\beta\le6\times10^{-5}$ 下三壳恒为 12 步、v2.0 调度恒为 37 步；写就绪目标 $\Delta_4\le0.01$ 下 $\beta=10^{-6}$ 时仍为 38 / 26 步。退出时的距离界随 $\beta$ 变化：Gram 缺陷上界 $\max_k\delta_k\approx\max(\delta_{\rm inv},\beta)$。$\beta\le10^{-6}$ 时触发退出门的 $d_F$ 上界仍为 $0.4935848$；$\beta=10^{-5}$ 时为 $0.4935853$；$\beta=2\times10^{-5}$ 时为 $0.4936427$（$\theta_{\max}\le19.99956^\circ$）；$\beta=6\times10^{-5}$ 时为 $0.4938726$，$\theta_{\max}$ 的界为 $20.00887^\circ$，**不再**保证 $\theta_{\max}<20^\circ$。保证 $\theta_{\max}<20^\circ$ 的最大预算为 $\beta\le2.19\times10^{-5}$（三壳；v2.0 调度只在 $\beta=2\times10^{-5}$ 处验证，界为 $19.99954^\circ$），与第 1 章推论 1.19 的条件 $\epsilon_4<\sin^240^\circ-0.413=1.7591\times10^{-4}$ 一致。

**证明.**

- **初值.** 由入口门、引理 2.13(c) 与引理 2.2(b)(d)：$\Delta_4(Q_0)\le0.960-\epsilon_4(16,\delta_{\rm inv})+\epsilon_4(d,\delta_{\rm inv})\le0.960$，$P_0\in B_d^+$ 是最近晶点，$d_F(Q_0,P_0)\le s_{\rm in}$，$\delta_\perp,\delta_2\le\delta_{\rm inv}$；又 $\|X_0-P_0\|_F\le s_{\rm in}+f<1$，故 $\mathrm{dec}(X_0)$ 正是该最近晶点（引理 2.3(c)）。一般初值时，由 $S_0^*\le s_{\rm in}<r_{\rm vor}$ 与引理 2.3(b)(c)，同样得到 $P_0$ 是唯一的最近晶点且 $\mathrm{dec}(X_0)=P_0$。
- **归纳.** 对 $k$ 归纳应用命题 2.14；由单调性，以最坏初值出发的递推控制实际状态。
- **逐步检验.** 每一步都在区间程序中验证：$h\mu<\frac12$，$e\tau_k<1$，$1+\delta^{Y\prime}<3$，$S_k\le0.987786784$，$S_k\le0.968340$。其中 $\gamma(0.987786784)>0$ 由区间求值认证，结合引理 2.5 的凹性即知 $0.987786784<s_{\rm crit}$。
- **解码不变.** 由 $S_k\le0.968340<r_{\rm vor}$，$P_0$ 始终是最近晶点；由 $S_k+f_k<1$ 及引理 2.3(c)，解码恒为 $P_0$。
- **退出.** 记 $K=K(D_w)$。在第 $K$ 步，由逆向界与引理 2.13(c)，$\Delta_4(X_K)\le2S_K^2+\epsilon_4(16,\delta_K)\le D_w$。无论退出检验在哪一步首次成立，此时 $\Delta_4(Q_k)\le D_w+\epsilon_4(16,\delta_k)<1$，而 $P_0$ 是唯一的最近晶点。区间程序同时给出 $\max_{k\le K}\max(\delta_k,\delta_k')\le1.0000\times10^{-5}$（$k=0$ 时即为 $\delta_{\rm inv}$），并直接验证了 $s_{\rm fwd}\big(D_w+\epsilon_4(16,\max_k\delta_k)\big)\le0.4935848$（$D_w=0.413$）与 $\le0.0711128$（$D_w=0.01$）。由前向界（引理 2.2(b)）即得 (ii)。
- **(iii).** 由 mpmath 区间算术完成：40 位精度，外向舍入，每步只携带上端点；由单调性，这一做法是严格的。
- **(iv).** 与上述论证相同，只是三角不等式中多一项 $\beta$；阈值由在 $10^{-7}$ 网格上对 $\beta$ 二分得到（步数关于 $\beta$ 单调不减）。∎

**数值核验.**

- `scripts/T2/t2_certificate_iv.py`（区间算术）：上表全部数值，输出采用定向舍入（上界向上、裕度向下）；区间常数 $s_{\rm in}\le0.968339184$，$\gamma>0$ 在 $(0,0.987786784]$ 上得到认证；所有情形 $\max_{k\le K}\delta_k\le1.0000\times10^{-5}$，触发退出门时 $d_F\le0.4935848$（目标 $\Delta_4\le0.01$ 时 $\le0.0711128$）；$\beta=10^{-6}$ 时 v2.0 调度的裕度降为 $3.125\times10^{-4}$。在猜想 2.16 下，v2.0 调度为 97 步，常步长 $h=0.045$ 为 10 步。
- `scripts/T2/t2r_recursion.py`（独立重写，40 位区间算术）：(A) 复现上表全部计数（147/147/33/46/12/37/38/26，猜想下 97/10，$m=2$ 时 33）；(B)(C) 给出 (iv) 的 $\beta$ 表与阈值。
- `scripts/T2/t2_certificate.py`（双精度，用于搜索）：逐步贪心调度（每步最小化 $S_{k+1}$，$h$ 从 $0.0071$ 增到 $0.0624$）可证 31 步；最优常步长 $h=0.0113$，46 步；三壳网格搜索最优 33 步，例如 $(0.007,0.015,0.035)$、分配 $10+12+11$；常步长 $h=0.0025$ 到达水平 $0.9/0.8/0.7/0.6/0.454379$ 所需步数为 $60/91/110/126/147$；包络 $S_k$ 在退出前单调不增；$\beta$ 容限（双精度）三壳 $<1.225\times10^{-4}$、v2.0 $<3.031\times10^{-4}$，与区间算术一致。

**对 v2.0 的修改建议.** 见 §2.7(e)。核心改动：“309 / 308 步”改为“证明 147 步（v2.0 调度）；改进三壳调度证明 33 步”，注明计算机辅助证明的依据是区间算术与命题 2.14 的递推，并写明实现误差预算的阈值（不得把“$\beta\le6\times10^{-5}$”与“$\theta_{\max}<20^\circ$”并列陈述）。

**猜想 2.16（坐标平面是最弱方向）【数值支持，未证明】**（即第 1 章猜想 1.23。）对一切 $d\ge3$、$P\in B_d^+$、单位 $\hat\Omega$ 及 $0<s<r_{\rm vor}$，
$$R_P(s,\hat\Omega)\ge R_{\rm cp}(s)=\frac{\sin(2\sqrt2s)}{2\sqrt2}.$$
（$d=2$ 时只有一个平面，等号恒成立。）若该猜想成立：

- **连续情形.** 对一切 $s_0<r_{\rm vor}$，$\tan(\sqrt2s(t))\le e^{-\eta\mu t}\tan(\sqrt2s_0)$。这是 v1.1 (3.26) 的全方向 $d_F$ 版本；在以 $d_F$ 表述的替换定理 3.15′（沿用 v1.1 编号，见 §2.7(a)）中，它给出 tan 律时间条件，可代替 v1.1 关于 $d_{\max}$ 的斜向假设。v1.1 原 $d_{\max}$ 版本的假设是另一个命题，不由本猜想推出。无载 $d_F$ 收缩域扩展到整个 Voronoi 球 $r_{\rm vor}=1.1107$，且 $T(s_{\rm in}\to s_{\rm exit})=0.234826$。注意这是 $d_F$ 球，不是 v1.1 所说的“一般方向 $d_{\max}<\pi/4$ 吸引域”。
- **离散情形.** 在命题 2.14 中以 $R_{\rm cp}$ 代替 $\gamma$：v2.0 调度可证 97 步，常步长 $h=0.045$ 可证 10 步（区间算术）；贪心调度 10 步，常步长 $h=0.0121$ 为 22 步（双精度）。

**证据.** `scripts/T2/t2_static_recheck.py` S6：在 $s\in\{0.2,\dots,0.98\}$ 上对方向作对抗极小化，$d=3,4$ 时 $\min R-R_{\rm cp}$ 在 $\pm2\times10^{-16}$ 之内；$d=6$ 时为 $+2.5\times10^{-6}$ 到 $+6.9\times10^{-4}$（优化器未完全收敛）。所有检验中未见 $\min R<R_{\rm cp}$；第 1 章在 $d=3..16$ 上得到同样结果。互不相交的坐标平面上的等角 $k$ 平面方向可以证明满足该不等式（第 1 章命题 1.22）：此时 $R=\sqrt k\sin(4\varphi)/(2\sqrt2)$，$s=\sqrt{2k}\varphi$；令 $x=4\varphi$，当 $\sqrt kx<\pi$ 时，由 $\sin y/y$ 在 $(0,\pi)$ 上递减得 $\sqrt k\sin x\ge\sin(\sqrt kx)$。`scripts/T2/t2_constants_check.py` (3) 对 $k=2,3,4,8$ 的数值最小值 $\ge0$。一般斜向方向尚无证明。

**对 v2.0 的修改建议.** v2.0 若引用坐标平面 tan 律，必须标为“依赖猜想 2.16（第 1 章猜想 1.23）”；第 1 章的 $\gamma$ 下界给出的是无条件但更保守的版本。

### 2.6 对抗模拟、FP32、v2.0 常数核对与 $\epsilon_4$ 读法

**命题 2.17（门边界对抗态与 FP32 复现）【数值支持，未证明】** (a)–(c)、(e) 的初态取在门边界上，并带对抗性的离流形缩放
$$X_0=(1+c)Q_0,\qquad \big((1+c)^2-1\big)\sqrt d=\delta_{\rm inv},$$
这种缩放使可观测量 $\Delta_4(X_0)$ 低于 $\Delta_4(Q_0)$，从而 $\Delta_4(X_0)=0.959920$，即 $0.960-\epsilon_4$（$\delta_\perp(X_0)=\delta_{\rm inv}$，入口门恰好放行）。

(a) $d=6,8,16$，v2.0 调度：

| 初态 | 退出步 |
|---|---|
| 单坐标平面（$s_0=0.96827$–$0.96833$） | 89 |
| 等角 3 平面（$s_0=0.7364$） | 27 |
| 斜平面（$s_0=0.7980$） | 38 |
| v2.0 的 $39.15^\circ$ 态（$\Delta_4=0.958877$，严格位于门内） | 88 |

随机初态加 Nelder–Mead 对抗搜索，最坏为 89 步（连续代理值 $88.675$–$88.697$）。

(b) 三壳调度：上述四类初态依次为 21、10、12、21 步，对抗最坏 21 步（代理值 $20.36$）。

(c) 所有轨道都在证书包络之内：$\max_k(s_k-S_k)$ 在 $-8.7\times10^{-6}$ 到 $-0.232$ 之间。

(d)（FP32 复现，入口门可容许初态）初态为 $X_0=Q_0H_0$，$H_0=(I+\delta G)^{1/2}$，$\delta=9.5\times10^{-6}$，$G$ 取各向同性（对门最不利）或随机对称方向，沿射线推到门边界 $\Delta_4(X_0)\le0.960-\epsilon_4$，再舍入到 FP32，并在 FP32 值上重新核验 $\mathrm{Gate}_{\rm in}$；同一初态同时启动 FP64 与 FP32 运行。$d=8,16$，每个 $d$ 取 9 个方向（坐标平面、斜平面、等角 3 平面、6 个 Haar 随机方向）乘 2 种离流形类型，两种调度，共 72 条轨道：
- 退出步 FP32 与 FP64 完全相同（0 处不一致），退出检验改在 FP32 中求值也不改变步数；最坏 89 步（v2.0 调度）/ 21 步（三壳）；
- FP32 的末态 $\delta_\perp$：$d=8$ 时 $2.5\times10^{-8}$–$2.7\times10^{-7}$，$d=16$ 时 $7.4\times10^{-8}$–$4.7\times10^{-7}$（v2.0 报告的 $1.73\times10^{-7}$ 在此范围内）；
- 实测每步实现偏差 $\hat\beta$（FP32 步与同一 FP32 态上精确步之间，极因子 $d_F$ 与两个 Gram 缺陷之差的最大值）：$d=8$ 时 $\le3.93\times10^{-7}$，$d=16$ 时 $\le5.48\times10^{-7}$，低于定理 2.15(iv) 中保持 147 / 33 步与退出界不变的预算 $1.2\times10^{-6}$；
- 解码全部正确。

`scripts/T2/t2_adversarial.py` 中的 FP32 复现是在已有 $\delta_\perp=\delta_{\rm inv}$ 的边界态上再右乘 $(I+4\times10^{-6}S)$。这样得到的两个边界初态 $\delta_\perp\approx1.3\times10^{-5}>\delta_{\rm inv}$，入口门本应拒绝；只有 $39.15^\circ$ 初态（$\delta_\perp\le8\times10^{-6}$）可容许。其结果（$d=8$，退出步与 FP64 相同，末态 $\delta_\perp$ 为 $2.8\times10^{-8}$–$1.5\times10^{-7}$）与 (d) 一致，但 $1.5\times10^{-7}$ 不是末态 $\delta_\perp$ 的上界。

(e) 常步长（$d=8$，201 个边界态）的经验最坏步数：

| $h$ | $0.0025$ | $0.007$ | $0.0113$ | $0.045$ | $0.0624$ |
|---|---|---|---|---|---|
| 最坏步数 | 89 | 32 | 20 | 6 | 5 |

(f)（低精度存储地板）把精确正交态舍入到存储格式后测 $\delta_\perp$。态取门边界 $s=0.968$、退出半径 $s=0.4936$、近晶点 $s=0.05$；$d=8,16$；每种 40 个 Haar 随机方向。结果（实测范围，四舍五入）：FP32 为 $5.2\times10^{-8}$–$1.7\times10^{-7}$，FP16 为 $4.8\times10^{-4}$–$1.4\times10^{-3}$，BF16 为 $6.5\times10^{-4}$–$1.2\times10^{-2}$。FP16 与 BF16 下这些态没有一个满足 $\delta_\perp\le\delta_{\rm inv}=10^{-5}$。存储地板随到晶点的距离 $s$ 增长：`scripts/T2/t2r_checks2.py` (C)（$d=8,16$，每个半径 40 个 Haar 方向，晶点取随机带符号置换）给出，$s\le3\times10^{-3}$ 时 FP16 与 BF16 下全部通过（$\delta_\perp\le8.7\times10^{-6}$；晶点本身精确可表示，$\delta_\perp=0$），$s=10^{-2}$ 时全部被拒（$\delta_\perp\ge2.57\times10^{-5}$），$s=0.05$ 时 $\delta_\perp\ge6.37\times10^{-4}$（与 `scripts/T2/t2r_fp32.py` 在 $s=0.05$ 的样本合计）。也就是说，按 v2.0 的门常数，凡到最近晶点的距离 $\gtrsim10^{-2}$ 的 FP16/BF16 写后态都会被入口门以 `REJECT_ORTH_DEFECT` 拒绝；只有距晶点 $\lesssim3\times10^{-3}$ 的态可以通过。WRE 协议中写前残差通常是退出时的 $r_{n-1}$（$D_w=0.413$ 时可达 $0.4936$），写后距离一般远大于 $10^{-2}$，所以门控协议在 FP16/BF16 存储下实际上无法运行。若把 $\delta_{\rm inv}$ 提到存储地板之上（$d=16$ 时约 $1.5\times10^{-3}$ / $1.2\times10^{-2}$），则 $\epsilon_4(16,\delta_{\rm inv})\approx1.2\times10^{-2}$ / $9.7\times10^{-2}$，远超 $1.7591\times10^{-4}$：退出门不再蕴含 $\theta_{\max}<20^\circ$，入口阈值与全部证书都须重算。

**证明（数值）.** (a)–(c)、(e) 来自 `scripts/T2/t2_adversarial.py`，(d)、(f) 来自 `scripts/T2/t2r_fp32.py`，(f) 中存储地板随 $s$ 的变化来自 `scripts/T2/t2r_checks2.py` (C)。门边界上的单平面角约为 $39.23^\circ$：$\sin^2(2\varphi)=0.96-\epsilon_4$ 给出 $39.226^\circ$，再加缩放修正。因此 v2.0 的 $39.15^\circ$ 态不在边界上，它的 88 步比真正的边界最坏值 89 少 1 步。FP32 部分没有严格的舍入误差模型：实测 $\hat\beta$ 低于定理 2.15(iv) 的预算，只是数值证据。要变成定理，仍需对 $T_2+\mathrm{NS}$ 与 $\Delta_4$ 求值作逐步舍入分析，对一切门内初态给出每步极因子偏差与 Gram 缺陷的严格界 $\beta\le1.2\times10^{-6}$（或 $\le7.5\times10^{-6}$，三壳）；还需计入 $\Delta_4$ 在 FP32 中求值的误差，它会进入退出检验裕度（定理 2.15(iii) 的裕度 $\ge1.853\times10^{-3}$）。∎

**对 v2.0 的修改建议.** v2.0 §4.2 第 4 条“对抗实测……最坏仅 **`88`** 步……FP32 单精度 $d=8$ 同对抗轨亦以 **`88`** 步通过（`final_dp = 1.73e-7`）”改为：

> “门边界对抗态（含离流形缩放，$\Delta_4(X_0)=0.960-\epsilon_4$）最坏 **89** 步，$d=6,8,16$ 相同；$39.15^\circ$ 单平面态为 88 步；三壳调度最坏 21 步。FP32（$d=8,16$，门内可容许初态）步数与 FP64 相同，末态 $\delta_\perp$ 为 $10^{-7}$ 量级（实测 $2.5\times10^{-8}$–$4.7\times10^{-7}$），实测每步偏差 $\le5.5\times10^{-7}$（数值证据；v2.0 调度尚无严格舍入模型，三壳调度在标准舍入模型下的结果见第 5 章定理 5.18(iii)）。”

**命题 2.18（v2.0 数值常数核对）【v2.0 原陈述有误，已更正】**

(a) $\varphi_{\rm crit}=40.0194251721^\circ$。v2.0 §4.1 写作 $40.0192^\circ$，第 4 位小数有误，应为 $40.0194^\circ$；$s_{\rm crit}=0.987787$ 正确。

(b) $\varepsilon_{\rm prov}=0.48960496$、$s_{\rm opt}=0.533852$、$\varphi_{\rm opt}=21.6286^\circ$、$\pi/8$ 界 $0.48853449$ 均正确。斜率精确值为 $1.0903722063$；v2.0 的 $1.090373$ 是向上舍入，作为上界成立。

(c) v2.0 §4.2 第 2 条“$\min_{\varphi\ge45^\circ}\Delta_4=1.000071$”有误。最小值恰为 $1$，由 $45^\circ$ 单坐标平面旋转取到（$\Delta_4=\sin^2(\pi/2)$）。蕴含式 $\Delta_4<1\Rightarrow\varphi<\pi/4$ 仍然成立，但只能取严格不等号。

(d) v2.0 §4.2 第 2 条“$\Delta_4\le0.413\Rightarrow d_F<0.493649$”成立但不紧，且来源未说明：$0.493649$ 对应 $\Delta_4=0.41316942$，即 $\epsilon_4\approx1.69\times10^{-4}$；第 1 章命题 1.21 指出，任何自然读法都复原不出这个值。紧值为：正交情形 $s_{\rm fwd}(0.413)=0.49352735$；可观测情形（$\delta_\perp\le10^{-5}$，$d\le16$，本章 $\epsilon_4$）$s_{\rm fwd}(0.413+\epsilon_4)\le0.4935848$。$\theta_{\max}\le19.9973^\circ<20^\circ$ 正确。

(e) $s_{\rm exit,conv}=0.454379$ 与本章 $\epsilon_4$ 公式一致（$0.4543786962$）。逆向界的“最大实测比 $1.999966\le2$”作为数值与本章随机检验的 $\max\Delta_4/s^2=2\times1.000000$、对抗检验的 $2\times0.99993$ 一致，但它只是样本值（单坐标平面转角 $0.00357$ rad 处的比值），不是最大值：$\sup\Delta_4/d_F^2=2$，只在 $d_F\to0$ 时沿坐标平面逼近，不可达（第 1 章命题 1.17）。

**证明.** 闭式计算与数值求根见 `scripts/T2/t2_continuous.py`（交叉核对部分）、`scripts/T2/t2_static_recheck.py`（S3、S4）与 `scripts/T2/t2r_constants.py`（独立重算）。(c) 的取值由 $\Delta_4(R_{45^\circ})=\sin^2(\pi/2)=1$ 给出。∎

**数值核验.** $\varphi_{\rm crit}=40.0194251721^\circ$，$s_{\rm opt}/\varepsilon_{\rm prov}=1.0903722063$，$\Gamma(\sqrt2\pi/8)=0.4885344925$；$s_{\rm out}=0.4935847935$，不含 $\epsilon_4$ 时为 $0.4935273490$；v2.0 值对应 $\Delta_4=0.41316942$；$s_{\rm out}/\sqrt2=19.99721^\circ$；$45^\circ$ 平面 $\Delta_4=1.000000000000$。

**对 v2.0 的修改建议.** 按 (a)、(c)、(d) 直接改字；按 (e) 在“最大实测比 $1.999966\le2.0$”后注明“上确界 $2$，只在 $d_F\to0$ 时逼近，不可达”。其中 (d) 所涉的 §4.2 第 2 条前向界一句改为：

> “$\Delta_4\le0.413\Rightarrow d_F\le0.493528$（$Q$ 正交），$d_F\le0.493585$（$X$，$\delta_\perp\le10^{-5}$，$d\le16$，$\epsilon_4$ 按第 2 章定义 2.1 第 7 项），且 $\theta_{\max}<20.0^\circ$”。

**注记 2.19（“$s_{\text{3-pl}}\to s_{\rm opt}$：219 步；$\to0.4936$：221 步”）【需作者补充定义】** v2.0 §4.2 第 4 条没有定义 $s_{\text{3-pl}}$，本章在任何合理解读下都无法复现这两个数。按命题 2.14 的证明递推、使用 v2.0 调度：若取 $s_{\text{3-pl}}=\sqrt6\cdot17.224951^\circ=0.736395$（等角 3 平面最大放行角，第 1 章推论 1.19(v)；若用 v2.0 §10.2 第 4 条的 $17.23^\circ$，则为 $0.736611$），两种取值都得 33 / 38 步（猜想下 31 / 37）；若从 $s_{\rm in}$ 出发，得 136 / 142 步（猜想下 85 / 91）；从 $0.95$ 出发得 109 / 115 步，从 $0.90$ 出发得 76 / 82 步；从 $s_{\rm crit}-10^{-3}$ 出发无法认证。数据来自 `scripts/T2/t2_certificate.py` (E)（双精度）与 `scripts/T2/t2r_checks2.py` (A)（区间算术，复核 $s_{\text{3-pl}}$ 的两种取值）。请作者给出 $s_{\text{3-pl}}$ 的定义以及所用的逐步界（理论档案 `theory_research/20`，本章无法获得）；否则建议删去这两个数。

**命题 2.20（$\epsilon_4$ 读法的稳健性与维数推广）【已证明】**（计算机辅助证明，区间算术。）

(a) 若改用较松的读法 $\epsilon_4'(d,\delta)=\sqrt d(1+M+M^2+M^3)\,\delta$（$\eta=\delta$，即第 1 章命题 1.21 讨论的另一读法；这里取 $M=\sqrt{1+\delta}$ 以保证严格，取 $M=1$ 时为 $4\sqrt d\,\delta$，只差 $10^{-9}$ 量级），则 $\epsilon_4'(16,10^{-5})=1.600012\times10^{-4}$。把门阈值改为 $0.960-\epsilon_4'$、退出检验改为 $2S_k^2+\epsilon_4'(16,\delta_k)\le0.413$ 后：$s_{\rm out}'\le0.4936423$（$\theta_{\max}\le19.99954^\circ<20^\circ$；但 $0.4936423>0.4936$，不能再认证 IF1 的“$d_F<0.4936$”，与第 1 章推论 1.19(iii) 的条件 $\epsilon_4<1.011786\times10^{-4}$ 一致），$s_{\rm exit}'=0.4543347$，$s_{\rm acc}'=0.6927048$，$\delta_{\rm adm}'\ge0.199062$，不可察觉阈值变为 $1.253391$；fail-safe 阈值 $1.253102$ 与 3A 下界 $1.993582$ 不变；证书步数 147 / 33 / 12 / 37 / 38 / 26 全部不变。

(b) 对 $d>16$（$\delta_{\rm inv}=10^{-5}$），以 $\epsilon_4(d,\delta_{\rm inv})$ 代替 $\epsilon_4(16,\cdot)$ 后，定理 2.8 与 2.15 的证明逐字成立（命题 2.14 的递推不含 $d$）。$d=64,77,256,1024$ 时，三壳 33 步、v2.0 调度 147 步、三壳自 $s_{\rm acc}(d)$ 出发 12 步均不变。退出界 $s_{\rm out}(d)=s_{\rm fwd}(0.413+\epsilon_4(d,\delta_{\rm inv}))$ 随 $d$ 增大；它蕴含 $\theta_{\max}<20^\circ$ 当且仅当 $\epsilon_4(d,\delta_{\rm inv})<\sin^240^\circ-0.413=1.7591\times10^{-4}$，即 $d\le77$（$d=256$ 时界为 $20.0042^\circ$，$d=1024$ 时为 $20.0135^\circ$）。更大的 $d$ 须按 $\delta_{\rm inv}\propto d^{-1/2}$ 收紧门限。

**证明.** 两种读法都是 $|\Delta_4(X)-\Delta_4(Q)|$ 的严格上界（引理 2.13(c)；第 1 章引理 1.18），且都关于 $\delta$ 与 $d$ 单调。定理 2.8、2.15 的证明只用到这两点（入口：$\Delta_4(Q)\le0.960-\epsilon_4^{\rm gate}+\epsilon_4^{\rm true}\le0.960$；可容许写入：$2s_{\rm acc}^2+\epsilon_4^{\rm true}\le0.960-\epsilon_4^{\rm gate}$），故逐字成立。数值由 `scripts/T2/t2r_recursion.py` (D)(E) 的区间算术给出。$d\le77$ 的判别由 $\epsilon_4(77,10^{-5})=1.75501\times10^{-4}<1.7591\times10^{-4}<\epsilon_4(78,10^{-5})=1.76637\times10^{-4}$ 得到。∎

**数值核验.** `scripts/T2/t2r_recursion.py` (D)(E)，见上。

**对 v2.0 的修改建议.** v2.0 须固定一种 $\epsilon_4$ 读法并据此统一重算 $0.493649$ 与 $0.454379$。两者目前对应不同的 $\epsilon_4$：$0.454379$ 对应锐读法下 $d=16$ 的值，$0.493649$ 对应 $\epsilon_4\approx1.69\times10^{-4}$，任何自然读法都复原不出（第 1 章命题 1.21）。本章建议采用定义 2.1 第 7 项的读法（与第 1 章引理 1.18 相同；更紧，同样严格）。若架构使用 $d_m>77$，应同时把 $\delta_{\rm inv}$ 收紧为 $\le10^{-5}\sqrt{77/d_m}$，以保留“退出蕴含 $\theta_{\max}<20^\circ$”。

### 2.7 替换文本

以下各段是对 v1.1 / v2.0 相关条文的建议替换文字。除另有说明外，引用的数值都在以下设定下成立：$d\le16$（或 $d_m\le16$），$\mu_{\rm disc}=8$，$\delta_{\rm inv}=10^{-5}$，$\epsilon_4$ 按定义 2.1 第 7 项。

**(a) 替换 v1.1 Thm 3.15（及证明 A.8）：回应 C13.** 下文“定理 3.15′”沿用 v1.1 的编号，指替换后的 v1.1 Thm 3.15，不是本稿第 3 章的结果。

> **定理 3.15′（无限时域写入–再生不累积，$d_F$ 版）.** 设 $d_m\ge2$（v1.1 原文只针对 $\mathrm{SO}(6)$），$P_0\in B_{d_m}^+$。第 $n$ 次写入的目标生成元为 $R_n\in B_{d_m}^+$（例如 $R_n\in\rho(S_{d_m-1})$），实际写入为 $U_n^+=U_{n-1}^{\rm reg}\tilde R_n$，写入误差 $\delta_n:=d_F(\tilde R_n,R_n)\le\delta_{\max}$。$\delta_n$ 同时计入角误差与轴误差，取向与平面数任意；单平面纯角误差 $\theta_w$ 对应 $\delta=\sqrt2\theta_w$。目标为 $P_n:=P_{n-1}R_n$。每次写入后运行时长为 $\Delta t_{\rm regen}$ 的再生流 $\dot U=-\eta_U\big(\mathrm{grad}\,E^{\rm mem}_{\rm disc}(U)+\tau\big)$，其中除 $E^{\rm mem}_{\rm disc}$ 外的全部力矩满足 $\|\tau\|_F\le\varepsilon_{\rm mem}\mu_{\rm disc}/\sqrt2$（第 1 章定义 1.3），$0\le\varepsilon_{\rm mem}<\varepsilon_{\rm prov}=0.4896$。若存在 $r^*$ 使得
> - 初值 $d_F(U_0^{\rm reg},P_0)\le r^*$；
> - $s_-(\varepsilon_{\rm mem})<r^*$，$r^*+\delta_{\max}<s_+(\varepsilon_{\rm mem})$（无载时 $s_-=0$，$s_+=s_{\rm crit}=0.987787$）；
> - $\Delta t_{\rm regen}\ge\dfrac{\sqrt2}{\eta_U\mu_{\rm disc}}\displaystyle\int_{r^*}^{r^*+\delta_{\max}}\frac{d\sigma}{\Gamma(\sigma)-\varepsilon_{\rm mem}}$，
>
> 则对一切 $n\ge1$：
> - $d_F(U_n^+,P_n)\le r^*+\delta_{\max}$，$d_F(U_n^{\rm reg},P_n)\le r^*$，$\theta_{\max}(P_n^TU_n^{\rm reg})\le r^*/\sqrt2$；
> - 在任意时刻 $P_n$ 都是唯一的最近晶点，最近点解码、列最大元解码与匈牙利解码都输出 $P_n$。
>
> 本定理不需要任何斜向收缩假设（证明见第 1 章定理 1.8、推论 1.12，第 2 章定理 2.4、2.6、推论 2.9；三种解码的一致性见第 1 章定理 1.16(e)）。它是连续时间结论；用 $T_2+\mathrm{NS}$ 离散实现时，改用第 2 章推论 2.9 的离散变体或门控协议（第 2 章定理 2.8）。下面两种时间条件都**不是**本定理的前提：v1.1 原条件 (3.29) 以最大主角 $d_{\max}$ 表述，其一般方向版本依赖 v1.1 原有的斜向速率假设（数值上成立，未证明）；以 $d_F$ 表述的 tan 律条件 $\Delta t\ge(\eta_U\mu_{\rm disc})^{-1}\ln\frac{\tan(\sqrt2(r^*+\delta_{\max}))}{\tan(\sqrt2r^*)}$（无载，$r^*+\delta_{\max}<\pi/(2\sqrt2)$）依赖第 2 章猜想 2.16（第 1 章猜想 1.23）。

**(b) 替换 v1.1 Thm 5.2(c)（及证明 B.1(c)）：回应 E22.**

假设 (iii) 末句“per-write angular/axis error $\delta_{\rm write}=\delta_{\rm gate}+\delta_{\rm ISI}<\theta_{\rm basin}=\pi/4$”改为：

> “单次写入误差 $\delta_{\rm write}:=d_F(\tilde R,R)$（同时计入 $\delta_{\rm gate}$ 与 $\delta_{\rm ISI}$ 造成的角误差与轴误差）满足 (c) 的条件。”

结论 (c) 改为：

> **(c)** 设 $P_n=P_0R_1\cdots R_n$，且两次写入之间采用以下两种再生方式之一。
> - **定时再生**（任意 $d_m\ge2$，连续时间）：满足定理 3.15′ 的全部条件（初值、载荷、$r^*$ 与再生时长）。则对任意 $N$ 与一切 $n\le N$，$d_F(U_n^{\rm reg},P_n)\le r^*$，解码恒等于 $P_n$。
> - **门控再生**（IF1+IF2）。适用条件：$d_m\le16$，$\mu_{\rm disc}=8$，$\delta_{\rm inv}=10^{-5}$；第 2 章定理 2.15 的已证调度；精确算术，或每步实现误差 $\beta\le10^{-6}$；再生期间该链接空载（$\varepsilon_{\rm mem}=0$，即 v2.0 §9 的 S2；有载的离散证书尚未建立）；初始残差 $\le0.493585$；每次写后 $\delta_\perp\le\delta_{\rm inv}$（否则入口门拒绝，属 fail-safe）。写入误差要求：$\delta_{\rm write}\le0.199177$（单平面约 $8.07^\circ$）；写就绪阈值取 $D_w=0.01$ 时（初始残差相应须 $\le0.071113$）可放宽到 $\delta_{\rm write}\le0.621649$（约 $25.18^\circ$）。结论（第 2 章定理 2.8）：每次写入都被放行；再生至迟在 12 步（三壳调度；v2.0 调度为 37 步；$D_w=0.01$ 时三壳为 26 步）内退出；$d_F(\mathrm{polar}(X_n),P_n)\le0.493585$（$D_w=0.01$ 时 $\le0.071113$），解码恒等于 $P_n$。维数推广（第 2 章命题 2.20）：$16<d_m\le77$ 时以 $\epsilon_4(d_m,\delta_{\rm inv})$ 重算各常数，步数不变；$d_m>77$ 时还须把 $\delta_{\rm inv}$ 收紧为 $10^{-5}\sqrt{77/d_m}$。超出写入误差上界但 $r_{n-1}+\delta_{\rm write}<1.253102$ 时，入口门要么以显式码拒绝，要么放行且上述结论成立，不会静默出错。
>
> 两种情形下误差界都与 $N$ 无关。“与 $N$ 无关的常数精度”的确切含义是：在门控情形下，只要每步实现误差 $\le\beta$，上述结论对一切 $N$ 成立。$\beta\le10^{-6}$ 时所列常数全部不变；$\beta$ 增大时步数与退出界按第 2 章定理 2.15(iv) 变化；三壳调度在 $\beta\le1.224\times10^{-4}$ 时仍有有限步证书。$\beta$ 与位宽 $b$ 之间的舍入模型一般情形下尚未建立；第 5 章定理 5.18(iii) 在标准舍入模型（另设无下溢）下，对每次再生至少执行一步的三壳调度版本证明了所需有效位数 $p_0$ 与 $N$ 无关（$\delta_{\rm inv}=10^{-5}$、$D_w=0.413$ 时 $p_0=25/26/27$，$d=6/8/16$），即该设定下 $b=O(1)$ 成立；其余情形的“$b=O(\log k)=O(1)$”仍未被证明。用来对比的“未量化正交积需 $b=\Omega(\log\sqrt N)$”只是启发式的随机游走估计，不是下界。

同时删去“between writes, $E^{\rm mem}_{\rm disc}$ contracts errors inside $[0,\pi/4)$ isotropically ($\mathrm{Hess}\,E^{\rm mem}_{\rm disc}(P)=\mu_{\rm disc}I$)”，理由：$\mathrm{Hess}\,E(P)=\mu\,\mathrm{Id}$ 只给出 $P$ 处的线性化速率，有限半径内的收缩来自径向力下界 $R\ge\gamma$（第 1 章定理 1.5）；已证的无载全方向收缩域是 $d_F<s_{\rm crit}=0.987787$（单平面 $40.02^\circ$），$\theta_{\rm basin}=\pi/4$ 只在坐标平面测地线上成立；$d_F$ 球 $r_{\rm vor}=1.1107$ 上的全方向收缩依赖猜想 2.16；以 $d_{\max}<\pi/4$ 表述的一般方向吸引域未被证明，也不能由猜想 2.16 推出。

B.1(c) 的递推 $\theta_{n+1}\le\rho_{\rm reg}(\theta_n+\delta)+C\varepsilon$ 整段删除，由第 2 章定理 2.8、推论 2.9 与第 1 章推论 1.12 代替。这是因为不存在统一的 $\rho_{\rm reg}<1$，原条件的代数也有误（E22 (1)(2)）。

**(c) 替换 v1.1 Thm 6.8 第 3 项（及证明梗概与 C.7 Part 2）：回应 G33.** 第 3 项按 PDF 渲染编号（渲染的第 1 项为空），即证明梗概与 C.7 中的 Part 2“Three-Stage Curriculum–Homotopy Protocol”。

第 3 项末句改为：

> “……推理时把读出硬化为严格局域的 Schmitt 峰值锁存，并在每次写入后执行再生：门控再生（IF1+IF2，写就绪阈值 $D_w$，默认 $D_w=0.413$），或满足定理 3.15′ 的定时再生。写入误差记为 $\delta:=d_F(\tilde R,\rho(g))$，它同时计入 $\theta_{\rm write}$ 与 $\theta_{\rm ISI}$；单平面误差时 $\delta\le\sqrt2(\theta_{\rm write}+\theta_{\rm ISI})$。只要满足下列条件之一，任意长序列的误差就一致有界：
> - **门控**：$\delta\le\delta_{\rm adm}(D_w):=s_{\rm acc}-s_{\rm fwd}(D_w+\epsilon_4)$（$D_w=0.413$ 时 $\ge0.199177$，$D_w=0.01$ 时 $\ge0.621649$）。此时 $r_n\le s_{\rm fwd}(D_w+\epsilon_4)$，$D_w=0.413$ 时为 $0.493585$。
> - **定时**：$r^*+\delta<s_+(\varepsilon_{\rm mem})$，且再生时长满足定理 3.15′。此时 $r_n\le r^*$。
>
> 条件 $\theta_{\rm write}+\theta_{\rm ISI}<\pi/4$ 单独不够：它不含再生时长，而一般方向的 $\pi/4$ 吸引域未被证明。”

证明梗概中“Part 2 follows from strict convexity of $E^{\rm mem}_{\rm disc}$ inside the $\pi/4$ geodesic ball”改为：

> “$E^{\rm mem}_{\rm disc}$ 在 $B(P,0.5359)$ 内强测地凸（第 1 章命题 1.9），但在 $\pi/4$ 测地球内并不凸：沿坐标平面，按 $d_F$ 弧长的二阶导数为 $\mu\cos4\varphi$，当 $\varphi>\pi/8$（$d_F>\sqrt2\pi/8=0.5554$）时为负。有限半径的收缩由径向力下界（第 1 章定理 1.5；第 2 章定理 2.4）给出，与凸性无关。”

C.7 Part 2 中引用的“Section 3 建立的 $\theta_{\rm basin}=\pi/4$ 收缩域”，相应改为“第 2 章定理 2.4（$d_F<s_{\rm crit}$）与定理 2.8”。

Stage Ib 的目标“$d_{\rm geo}(R_\theta(u_g),\rho(g))<\frac12\theta_{\rm basin}=\pi/8$（$\|R_\theta-\rho(g)\|_F<2\sin(\pi/8)\approx0.765$）”更正为：

> “$d_F(R_\theta(u_g),\rho(g))<\sqrt2\pi/8=0.5554$。单平面转 $\pi/8$ 时 $\|R-I\|_F=2\sqrt2\sin(\pi/16)=0.5518$；原式中的 $0.765$ 对应单平面 $31.4^\circ$。若以最大主角表述，$d_{\max}<\pi/8$ 只蕴含 $d_F<\sqrt{2\lfloor d_m/2\rfloor}\,\pi/8$，多平面时须按此换算。”

此外，这一目标与门控再生的可容许写入界不相容，因为 $0.5554>\delta_{\rm adm}(0.413)=0.199177$。**默认 $D_w=0.413$ 下**，写后距离可达 $0.493585+0.555361=1.048946<1.253102$，故仍属 fail-safe（不会静默出错），但入口门可能拒绝。要保证 Stage Ib 训练出的写入在推理时全部被放行，须 $\delta_{\rm adm}(D_w)\ge\sqrt2\pi/8$，即 $D_w+\epsilon_4\le0.037286$，亦即 $D_w\le0.0372$。建议取 $D_w=0.01$：此时 $\delta_{\rm adm}\ge0.621649$，三壳调度自 $s_{\rm acc}$ 至迟 26 步，自 $s_{\rm in}$ 至迟 38 步。**定时再生下**，Stage Ib 目标要求 $r^*<s_{\rm crit}-0.5554=0.4324$。

数值见 `scripts/T2/t2r_constants.py`（$\sqrt2\pi/8=0.5553604$，$2\sqrt2\sin(\pi/16)=0.5517988$，$2\sin(\pi/8)=0.7653669\leftrightarrow31.400^\circ$）与定理 2.8(d) 的表。

**(d) 替换 v2.0 §4.1 第 2–3 条.** 采用定理 2.4 与定理 2.6 之后给出的两段替换文字，它们与第 1 章推论 1.11、定理 1.8 的建议文本一致。另将 §4.1 第 2 条的 $40.0192^\circ$ 改为 $40.0194^\circ$（命题 2.18(a)）。

**(e) 替换 v2.0 §4.2 第 4 条.**

> 4. **全 $d\le16$ 证明最坏步数**（$\mu_{\rm disc}=8.0$，$\delta_{\rm inv}=10^{-5}$，$m\ge1$，$h<0.0625$；第 2 章命题 2.14 / 定理 2.15，区间算术计算机辅助证明，两套独立实现）：
>    - **v2.0 调度** $h=(0.0025\times241,\ 0.020\times58,\ 0.045\times10)$：自入口门边界起，退出门 $\Delta_4\le0.413$ **至迟在第 147 步**触发，即在第一壳内。原“309 步”（以及 $h_3=0.035$ 的“308 步”）作为上界成立但偏松；最坏情形下第二、三壳从不需要。
>    - **改进三壳调度** $h=(0.007\times10,\ 0.015\times14,\ 0.045\times9)$：证明 **33** 步；可容许写入（写后 $d_F\le0.692762$）时 12 步；写就绪目标 $\Delta_4\le0.01$ 时 38 步（自 $s_{\rm acc}$ 为 26 步）。常步长 $h=0.0113$ 证明 46 步。
>    - **实现误差预算**（每步极因子 $d_F$ 与两个 Gram 缺陷各差至多 $\beta$）：$\beta\le1.2\times10^{-6}$（v2.0 调度）/ $7.5\times10^{-6}$（三壳）时，步数与退出界都不变；$\beta\le2.19\times10^{-5}$ 时（三壳；v2.0 调度只在 $\beta=2\times10^{-5}$ 处验证），退出仍蕴含 $\theta_{\max}<20^\circ$；$\beta\le3.03\times10^{-4}$（v2.0 调度）/ $1.224\times10^{-4}$（三壳）时，仍有有限步证书，但退出只保证 $d_F\le s_{\rm fwd}(0.413+\epsilon_4(16,\max_k\delta_k))$；例如 $\beta=6\times10^{-5}$ 时为 $0.493873$，$\theta_{\max}\le20.009^\circ$。
>    - 若坐标平面为最弱方向（猜想 2.16，未证明），v2.0 调度为 97 步，常步长 $h=0.045$ 为 10 步。
>    - **对抗实测**（$d=6,8,16$，门边界加对抗离流形缩放，$\Delta_4(X_0)=0.960-\epsilon_4$）：v2.0 调度最坏 **89** 步（$39.15^\circ$ 单平面态不在门边界上，为 88 步），三壳调度最坏 21 步。
>    - **FP32**（$d=8,16$，门内可容许初态）：退出步与 FP64 相同，末态 $\delta_\perp$ 为 $2.5\times10^{-8}$–$4.7\times10^{-7}$，实测每步偏差 $\le5.5\times10^{-7}$（数值证据；v2.0 调度尚无严格舍入模型，三壳调度在标准舍入模型下的结果见第 5 章定理 5.18(iii)）。
>    - 原“$s_{\text{3-pl}}\to s_{\rm opt}$：219 步；$\to0.4936$：221 步”删除，或补充 $s_{\text{3-pl}}$ 的定义及所用的逐步界（第 2 章注记 2.19）。

同一节第 2 条的两处常数按命题 2.18(c)(d) 更正。

**(f) 替换 v2.0 §9 IF1+IF2 行.**

| 接口 | 阶段交接 | v2.0 锁定前置条件 | v2.0 保障后置条件 | 异常 / 拒发语义 |
| :---: | :--- | :--- | :--- | :--- |
| **IF1 + IF2** | S1 $\to$ S2 | 非可信输入通过三重无神谕入口门 $(\det>0\wedge\delta_\perp\le\delta_{\rm inv}\wedge\Delta_4\le0.960-\epsilon_4)$，其中 $d_m\le16$、$\delta_{\rm inv}=10^{-5}$、$\epsilon_4=\epsilon_4(16,\delta_{\rm inv})\le8.0001\times10^{-5}$；精确算术，或每步实现误差 $\beta\le10^{-6}$；S2 再生期间空载（$\varepsilon_{\rm mem}=0$）。写入误差 $\delta_n\le0.199177$ 且写前残差 $\le0.493585$ 时保证放行（$D_w=0.01$ 时：写前残差 $\le0.071113$，$\delta_n\le0.621649$） | 纯 GEMM $T_2+\mathrm{NS}$：退出门 $\Delta_4\le0.413$ 至迟在第 **147** 步（v2.0 调度）/ **33** 步（三壳调度）触发；可容许写入时为 37 / 12 步；对抗实测最坏 89 / 21 步。触发时 $d_F\le0.493585$，$\theta_{\max}\le19.9973^\circ$。解码对一切 $n$ 等于 $P_0G_1\cdots G_n$（第 2 章定理 2.8、2.15）。FP32（$d=8,16$）步数与 FP64 相同，末态 $\delta_\perp$ 为 $10^{-7}$ 量级（数值证据） | 三码拦截：`REJECT_DET_NONPOS` / `REJECT_ORTH_DEFECT` / `REJECT_DELTA4_OUT_OF_BASIN`。$r_{n-1}+\delta_n<1.2531$ 时“放行即正确”，不会静默出错；$r_{n-1}+\delta_n>1.2533$ 时存在门控无法察觉的错误晶点；3A 子群校验把静默失败距离提高到 $1.99358$ 以上 |

理由：原行把 308–309 步与 FP32 的 $1.73\times10^{-7}$ 列为保障，前者偏松，后者不是上界；原行也缺少写入误差的前置条件和静默失败阈值。

**(g) v2.0 §10.2 第 4 条.** 改为：

> “4. **无神谕 $\Delta_4\le0.960$ 的多平面保守性与低精度舍入边界**：
> - 零神谕入口门对等角 3 平面最大放行 $17.22^\circ$（$d_m=8$ 的 4 平面为 $14.67^\circ$；对任意取向成立，坐标取向时取等），较 $s_{\rm crit}$ 保守。
> - 证书对每步实现误差 $\beta$ 的容许已经给出（阈值在 $10^{-7}$ 网格上确定，由区间算术验证）：$\beta\le1.2\times10^{-6}$（v2.0 调度）/ $7.5\times10^{-6}$（三壳）时步数与退出界不变；$\beta\le2.19\times10^{-5}$ 时（三壳；v2.0 调度只在 $\beta=2\times10^{-5}$ 处验证）退出仍蕴含 $\theta_{\max}<20^\circ$；$\beta\le3.03\times10^{-4}$ / $1.224\times10^{-4}$ 时仍有有限步证书。
> - FP32（$d=8,16$）实测每步偏差 $\le5.5\times10^{-7}$，步数与 FP64 相同（数值证据；v2.0 调度的严格舍入模型待给出，三壳调度见第 5 章定理 5.18(iii)）。
> - FP16/BF16：仅存储舍入，就使到最近晶点距离 $\gtrsim10^{-2}$ 的态 $\delta_\perp>10^{-5}$（实测：$d_F=10^{-2}$ 时 $\ge2.57\times10^{-5}$，$d_F\ge0.05$ 时 $\ge4.83\times10^{-4}$），入口门将拒绝这些写后态；只有距晶点 $\lesssim3\times10^{-3}$ 的态能通过。写入误差与写前残差都远大于此，故门控协议在这两种存储格式下实际上无法运行。这一点由存储格式的舍入本身决定，不需要 GPU 实测（CPU 上按 IEEE 半精度与 BF16 舍入即可复现）。要支持这些格式，须重定 $\delta_{\rm inv}$、$\epsilon_4$ 与退出阈值，并重做证书。”

理由：$17.23^\circ$、$14.66^\circ$ 的末位与精确值 $17.224951^\circ$、$14.666937^\circ$（第 1 章推论 1.19(v)）的四舍五入不一致；“FP32 已验证稳健（$1.73\times10^{-7}$）”不是界；BF16/FP16 的结论由命题 2.17(f) 得到。

**(h) v2.0 §10.1 实验总表 V20-1..4 行.** 其中“无求逆 $T_2+\mathrm{NS}$ 3-壳 **`308–309`** 证明 + FP32 88 步”改为：

> “无求逆 $T_2+\mathrm{NS}$：区间算术证明 **147** 步（v2.0 调度）/ **33** 步（三壳调度）（第 2 章定理 2.15）；门边界对抗最坏 89 步；FP32（$d=8,16$，门内可容许初态）步数与 FP64 相同（数值证据）”。

理由：同 (e)。原文“FP32 88 步”所用的 $39.15^\circ$ 初态不在门边界上；另外两个 FP32 初态的 $\delta_\perp\approx1.3\times10^{-5}>\delta_{\rm inv}$，本应被入口门拒绝（命题 2.17(d) 之后的说明）。

### 2.8 本章小结与开放问题

**小结.**

- **连续再生.** 由第 1 章的锁定不等式出发，连续再生在 $d_F<s_{\rm crit}$ 内全方向、无条件地收缩，带显式时间界与渐近精确速率。这去掉了 v1.1 Thm 3.15 的斜向收缩假设（C13），并补上了再生时长条件（E22、G33）。
- **WRE 门控协议.** 协议在无限时域上不累积误差，可容许写入界 $\delta_{\rm adm}\ge0.199177$（写就绪阈值 $D_w=0.01$ 时放宽到 $0.621649$）；fail-safe 阈值 $1.253102$；门控不可察觉的失败从 $1.253247$ 起存在，因此 fail-safe 阈值在 $1.5\times10^{-4}$ 之内是尖锐的；3A 校验下的下界为 $1.993582$。
- **离散 $T_2+\mathrm{NS}$.** 最坏步数有严格的计算机辅助证明：v2.0 调度 147 步（v2.0 的 309 / 308 步成立但偏松），三壳调度 33 步；实现误差预算的阈值已在 $10^{-7}$ 网格上给出。
- **更正的 v2.0 陈述.** 数值：$40.0192^\circ\to40.0194^\circ$；$\min\Delta_4=1.000071\to1$；最大实测比 $1.999966$（样本值）须补注上确界 $2$（不可达）；$0.493649\to0.493585$；$309/308\to147$；$88\to89$（门边界最坏）。FP32 的 $1.73\times10^{-7}$ 不是末态 $\delta_\perp$ 的上界（实测可达 $4.7\times10^{-7}$）。219 / 221 步无法复现。不相容或不可并列：Stage Ib 的 $\pi/8$ 目标与 $D_w=0.413$ 下的 $\delta_{\rm adm}$ 不相容；“$\beta\le6\times10^{-5}$”不能与“$\theta_{\max}<20^\circ$”并列；$\delta_{\rm inv}=10^{-5}$ 与 FP16/BF16 存储下的一般写后态不相容（只有距晶点 $\lesssim3\times10^{-3}$ 的态能通过）。

**开放问题.**

1. **猜想 2.16（$R\ge R_{\rm cp}$，即第 1 章猜想 1.23）.** 若得证，证明步数降到 97 / 10 步，连续收缩域扩展到 $d_F<r_{\rm vor}$。v1.1 的 $d_{\max}$ 版 (3.29) 仍需另证。
2. **$s_{\text{3-pl}}$ 与 219 / 221 步的来源**（注记 2.19），需作者补充定义。
3. **严格的逐步舍入模型.** 需要证明 FP32 下每步实现误差 $\beta\le1.2\times10^{-6}$（v2.0 调度）/ $7.5\times10^{-6}$（三壳），并计入 $\Delta_4$ 在 FP32 中求值的误差（它进入退出检验裕度）。FP16/BF16 则需要重定 $\delta_{\rm inv}$、$\epsilon_4$ 与门阈值，并重做证书。第 5 章定理 5.18(iii)（标准舍入模型，另设无下溢；区间算术的计算机辅助证明）已部分回答：对每次至少执行一步的三壳调度再生（定义 2.7 字面上允许零步退出，浮点下零步会使写入舍入在 Gram 缺陷中累积），$p=24$ 时单次再生的步数证书仍成立，但 $\delta_{\rm inv}=10^{-5}$ 下逐次写入的链条闭合不可证（再生中 Gram 缺陷的最坏上界在 $d=8$ 时达 $1.21\times10^{-5}$）；$\delta_{\rm inv}=10^{-4}$、$D_w\in\{0.413,0.01\}$ 时 FP32 可证（$d=6,8,16$）。v2.0 调度，以及自入口门边界出发的 147 / 33 步证书在浮点下的版本，仍待处理。
4. **3A 校验下静默失败阈值的精确值.** 目前只知道它介于 $1.993582$（证明下界）与 $2.183689$（SLSQP 找到的最近被放行错误态）之间。
5. **带载荷的离散 $T_2+\mathrm{NS}$ 证书.** 本章只有连续有载版本。v2.0 的 S2 是空载再生，不受影响；有载阶段若采用离散再生，则需要它。有载时的离散保锁（不含再生步数）已有第 3 章命题 3.6：测地 Euler 步在充分步长条件 $\hat h_{\max}$（标定处 $0.6099$）下保持 $d_F\le s$。
6. **载荷归一化.** 本章取 $\|\tau\|_F\le\varepsilon_{\rm mem}\mu/\sqrt2$（第 1 章定义 1.3），这与 v2.0 §3.1 D.3 的“$d_F=0.0088$”吻合，但 v2.0 未明写，需作者确认。第 3 章定理 3.3 与推论 3.4 在第 3 章定义 3.1 的读法下导出了这一归一化：饱和对项的力矩严格小于 $\kappa R^2/\sqrt2$，因此 D.3(1) 的 $\varepsilon^{\max}_{\rm mem}=c^2w_0R_0^2/\mu_{\rm disc}$ 正是第 1 章定义 1.3 意义下的 $\varepsilon$。该读法本身仍需作者确认。
7. **与第 1 章合并.** 定理 2.4、2.6 与推论 2.9 分别与第 1 章推论 1.11、定理 1.8、推论 1.12 重叠，合并稿中应只保留一处证明。两章已采用同一 $\epsilon_4$ 读法（锐读法），合并时只需在一处定义。
8. **大维数.** $d_m>77$ 时，在 $\delta_{\rm inv}=10^{-5}$ 下退出不再蕴含 $\theta_{\max}<20^\circ$。要么把 $\delta_{\rm inv}$ 收紧为 $10^{-5}\sqrt{77/d_m}$，要么接受较弱的退出保证（命题 2.20(b)）。

**本章引用的脚本**（均在 `scripts/T2/`）：`t2lib.py`、`t2_continuous.py`、`t2_lemmas.py`、`t2_onestep_check.py`、`t2_certificate.py`、`t2_certificate_iv.py`、`t2_adversarial.py`、`t2_static_recheck.py`、`t2_protocol.py`、`t2_constants_check.py`，以及独立复核脚本 `t2r_constants.py`、`t2r_onestep_adv.py`、`t2r_recursion.py`、`t2r_fp32.py`、`t2r_checks2.py`。
