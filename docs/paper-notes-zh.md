# 《4D-CTF v1.1》论文解读笔记

> 论文：*Four-Dimensional Cortical Tensor Fields: A Multiscale Lattice Gauge–Higgs–Gyroscopic Field Theory for Structured Computation, Memory, and Scalable Local Learning*（v1.1，2026 年 12 月，82 页，作者署名 "4D-CTF Foundational Theory Research Collective"，Typst 排版）
>
> 本笔记的来源：8 个并行阅读代理逐页精读（正文与对应附录证明配对），覆盖全部 76 个编号条目（定义/定理/命题/引理/推论/注记/算法/表格），并对大量可计算的结论做了独立数值复现；随后 8 个"对抗性复核"代理逐条尝试推翻第一轮提出的 37 个主要问题。第 7 节只收录经过复核的批评。

---

## 0. 一页速览

**这是一篇什么论文？** 一篇"基础理论专著 + 受控数值定理验证"。作者明确声明：所有数字都是小规模合成任务上的 FP64/FP32 验证，**不声称**在网络规模基准上优于 Transformer 或扩散语言模型（§1 "Scope and Epistemic Discipline"）。

**一句话核心思想：** 把"计算、记忆与学习"统一实现为**一个场在格点上的耗散弛豫过程**。
- 状态是定义在**多尺度三维金字塔格点**上的物质场 $\phi_i$ 及其速度 $v_i=\dot\phi_i$。
- 节点之间通过 **SO(d) 规范联络** $U_{ij}$（平行移动）和**可门控的边导率** $w_{ij}$ 相连。
- 一切动力学由**单一 Lyapunov 泛函** $\mathcal L=K+E$ 驱动，在第四个维度——"审议时间" $t$——中演化。
- "3+1D" = 2 个空间方向 + 1 个重整化（尺度）方向 $z$ + 审议时间 $t$。

**关键设计——三扇区乘积规范群：**
$$G=\mathrm{SO}(d_{\rm sig})\times \mathrm{SO}(d_m)^{K_m}\times \mathrm{SO}(d_c)^{K_c}$$

| 扇区 | 角色 | 特征 |
|---|---|---|
| **sig**（信号） | 线性手性波导，把输入 token 以"方向"形式传到记忆 | 联络是静态先验，不学习 |
| **mem**（记忆） | 离散非阿贝尔寄存器（存 $S_5$ 等有限群元素） | 用 $\ell_4$ "晶体势"把联络吸附到带符号置换矩阵；**无曲率项、无锚项** |
| **comp**（计算） | 连续关系推理、路由、矛盾检测 | Wilson 曲率 + log-det 锚 + KL 门 + 3 体子句势；**无晶体势** |

**摘要中的五大核心结果：**
1. **非平坦多路径选择性规范路由**（§4.1）：KL 门"旋节断裂"切断更短的无效诱饵路径；$K_m$ 头"热带覆盖纤维波前"精确求解多走廊 $S_5$ 迷宫；附带 NL / NP / PSPACE 四区复杂度二分。
2. **受挫丛上的自适应规范多重网格 AG-MG**（§4.2）：π 通量"两谷磁 Bloch 定理"解释为何静态 RG 粗化失效（1.0×），2 槽 AG-MG 达到 100×–143.6× 的 W-cycle 加速（至 $L=64$）。
3. **3D 路由、动态绑定与皮层–海马变分世界模型**（§5）：MH-FatRG 以 $O(N)$ 内存消除顶点二分瓶颈；规范纤维角色-填充绑定在 250 次噪声交换中 0.0% 交换错误；自由能 $\mathcal F_{\rm CH}$ 保证记忆锁定 $\epsilon_{\rm mem}<1/2$；Higgs 对称破缺防止多模态"平均模糊"。
4. **零平台端到端 WRITE 可训练性**（§6.2）：临界阻尼零 ISI 波导 + 软峰代理 + 课程–同伦，打破"非阿贝尔 Haar 抵消贫瘠高原"；随机初始化学会全部 120/120 个 $S_5$ 元素，并精确跟踪 2,000/2,000 个 token。
5. **可扩展的局部黎曼信用分配**（§6.1, §6.3）：中心化 R-GEP（$O(1)$ 内存、$O(\beta^2)$ 偏差）；单相得分-协方差 Boltzmann R-GEP 消除多势阱 $\Omega(1/|\beta|)$ 方差爆炸（方差降低 568.6×）；前向时间等谱 Echo PO-EP 可用被动阻尼物理实现。

**总体判断（详见第 7 节）：** _【待对抗复核完成后填写】_

---

## 1. 论文定位：四种能力与"四路分离论"

**作者认为的"结构性张力"**——现有序列/世界模型无法同时具备四种能力：
1. 常数精度的非阿贝尔状态跟踪（如 $S_5$ 字问题）；
2. 次二次空间带宽下的几何与多路径路由；
3. 无干扰的变量绑定 + 稳定的情景记忆；
4. 非欧能量景观上的可扩展局部信用分配。

**对比的范式：**
- Transformer：$O(N^2)$ 注意力、$O(N)$ KV 缓存；固定深度、对数精度时处于电路类 $\mathsf{TC}^0$，无法长度泛化到 $\mathsf{NC}^1$ 完全的 $S_5$ 字问题（Barrington、Merrill 等）。
- 线性 RNN / SSM（DeltaProduct、Gated DeltaNet 等）：$O(1)$ 状态，能跟踪 $S_5$，但是 0 维"流"，无空间外推、无约束弛豫。**论文承认** "用 Householder 乘积跟踪 $S_5$" 并非新结果（DeltaProduct 已做到）。
- 振荡/层（sheaf）/能量式推理（AKOrN、CTM、EBT、TRM 等）：自适应迭代动力学，但有 $O(|\mathcal E|d^2)$ 边矩阵内存、深层层扩散的"消失分歧"、BPTT 代价、凸能量的"模式平均模糊"等问题。

**Table 1** 把 4D-CTF 与 7 个 2024–2026 范式（Transformer+CoT、DeltaProduct、TRM、AKOrN、CTM、EBT、ATLAS）在状态/内存、拓扑直径、$S_5$ 跟踪、尺寸外推、测试时审议、矛盾/弃权、多模态锐度、局部 $O(1)$ 训练、GPU 成熟度等维度定性对比。

**§2.7 "四路分离论"：** 作者承认"没有任何单一维度足以证明一个新的基础算法"，所主张的生态位是在**同一个变分场方程**中同时实现：
- (i) 常数精度无限时域的非阿贝尔状态跟踪 + 零交换的角色-填充绑定；
- (ii) 零样本的空间与非平坦多路径规划；
- (iii) Bianchi 守恒的拓扑矛盾弃权 + 直接 3 体约束弛豫 + 锐利的反模糊多模态生成；
- (iv) $O(1)$ 内存局部学习 + 可证明锁定安全的变分海马接口 $\Omega_{\rm hipp}$。

**相关工作中明确"继承"的机制：** $\mathsf{TC}^0/\mathsf{NC}^1$ 极限（Barrington、Hahn、Merrill）；连接/层拉普拉斯（Singer–Wu、Bodnar、Barbero）；pH-DGN 的反对称耦合；L-CNN 的 Wilson 环；热带（max-plus）路由；格点 QCD 的 Lüscher 局部相干与自适应代数多重网格；Energy Transformer 的 KL/log-sum-exp 对偶；平衡传播（EP）谱系；$\ell_4$ 景观（Zhai、Boumal、Jin）；不可逆 Langevin 采样与反射耦合；现代 Hopfield（Ramsauer）与互补学习系统（CLS）理论。

---

## 2. 统一场论（§3）：架构本体

### 2.1 空间：$b_{\rm rg}=2$ 二进金字塔胞复形 $\mathcal K$（Def 3.1, Prop 3.2）

- 第 $z$ 层是 $X_z\times Y_z$ 网格，$X_z=\lceil X_0/2^z\rceil$，$z=0,\dots,Z-1$，$Z=\lceil\log_2 L\rceil+1$。$z=0$ 是感知表面（$N=X_0Y_0$ 个像素）。
- **0-胞**：所有层的顶点。**1-胞**：层内 4-邻接水平边 + 每个粗父节点到其 2×2 子块的垂直边。
- **2-胞（plaquette）**：层内正方形、块内金字塔三角形、块间梯形。
- **3-胞**三种类型：A（块内方锥，5 面）、B（块间棱柱楔，5 面）、C（角部截头立方，6 面）。
- **Prop 3.2**：顶点数 $|\mathcal V|<\tfrac43N+O(L)=O(N)$；直径 $\le 2(Z-1)=O(\log L)$；度数 $\le 9$（4 邻 + 1 父 + 4 子），与 $L$ 无关；连接拉普拉斯 $(-\Delta_U\phi)_i=\sum_j w_{ij}(\phi_i-U_{ij}\phi_j)$ 满足 $\lambda_{\max}\le 2\max_i\sum_j w_{ij}\le 18w_{\max}$（显式积分的稳定步长与规模无关）。
- **Remark 3.10**：金字塔的内禀几何其实是离散双曲空间 $\mathbb H^3$（$ds^2\sim 2^{-2z}(dx^2+dy^2)+dz^2$），对数直径正是由此而来。

### 2.2 纤维：三扇区多头乘积丛（Def 3.3, Table 2）

- 每个顶点的纤维 $\mathbb R^{d_z}=\mathbb R^{d_{\rm sig}}\oplus\bigoplus_{k=1}^{K_m}\mathbb R^{d_m}\oplus\bigoplus_{r=1}^{K_c}\mathbb R^{d_c}$；$\phi_i=(\phi^{\rm sig}_i,\phi^{\rm mem}_i,\phi^{\rm comp}_i)$。
- 联络是块对角的："每个头一个小旋转"，$U_{ij}=U_{ji}^T=\mathrm{blockdiag}(U^{\rm sig},\{U^{{\rm mem},(k)}\},\{U^{{\rm comp},(r)}\})$。边存储代价 $O(|\mathcal E|\,d\,d_h)$，而非稠密层的 $O(|\mathcal E|d^2)$。
- 门控导率：$w^{(s)}_e=w^{(s)}_{\min}+\Delta w^{(s)}\sigma(q^{(s)}_e)$，$q_e$ 是门 logit。
- 记忆头取 $d_m=6$，以容纳 $S_5$ 的忠实表示 $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\ \mathrm{sgn}\,\sigma)\in B_6^+\subset\mathrm{SO}(6)$（$B_6^+$ = 行列式为 +1 的带符号置换矩阵群）。

**Table 2（锁定的扇区参数分配）：**

| 扇区 | 联络 | Wilson $\beta$ | 晶体 $\mu_{\rm disc}$ | 锚 $\mu_U$ | 内部 $A_i$ | 物理角色 |
|---|---|---|---|---|---|---|
| sig | 静态先验 $U^{\rm sig,base}$（$\eta_U^{\rm sig}=0$） | 0 | 0 | 慢先验 | $\alpha_{\rm sig}(z)I$ | 无损手性波导（sig→mem 写入） |
| mem | 在线离散状态（初值 $I$） | 0 | $>0$（$\epsilon_{\rm mem}<\tfrac12$） | 0 | $\alpha_{\rm mem}(z)I$ | 零偏差非阿贝尔寄存器（$S_5\subset B_6^+$） |
| comp | 动态连续联络 | $>0$ | 0 | $>0$（log-det） | 对称 $A^{\rm comp}$ | 关系推理、KL 路由、Bianchi 检测 |

### 2.3 统一 Lyapunov 泛函（式 3.5–3.10）

$$\mathcal L(\phi,v,q,U)=\tfrac12\sum_i\langle v_i,M_iv_i\rangle+E(\phi,w,U),\qquad m_i\propto 4^{z_i}\tau_0^2\ (\text{慢头再乘 }e^{2\alpha_\tau z_i})$$

势能 $E$ 由 9 项"锁定"项组成：

| 项 | 公式（简写） | 作用于 | 作用 |
|---|---|---|---|
| $E_{\rm pot}$（Higgs） | $\sum_{i,s}\big[\tfrac{\lambda}{4}(\lVert\phi^{(s)}_i\rVert^2-1)^2+\tfrac12\phi^TA\phi\big]$ | 全部 | 墨西哥帽径向约束：防"消失分歧"、防模式平均模糊 |
| $E_s^{\parallel}$（水平规范应变） | $\tfrac{c^2}{2}\sum_{\{i,j\}\in\mathcal E_\parallel}\sum_s w_{ij}\lVert\phi_i-U_{ij}\phi_j\rVert^2$ | 全部（水平边） | 规范协变的传输/扩散 |
| $E^{\perp}_{\rm RG}$（MH-FatRG 层间胞） | 式 (3.16)：缩放槽逐边耦合 + Haar 小波槽集体耦合 | 层间 | 跨尺度耦合；平坦场能量严格为 0 |
| $E^{\rm comp}_{\rm YM}$（Wilson 曲率） | $\sum_p\beta_{\rm comp}\big(d_c-\mathrm{tr}(H_pH_p^{{\rm base}\,T})\big)$，$H_p$ 为 plaquette 和乐 | 仅 comp | 曲率 = 挫折/矛盾的度量 |
| $E^{\rm mem}_{\rm disc}$（$\ell_4$ 晶体） | $\tfrac{\mu_{\rm disc}}{4}\sum_e\big(d_m-\sum_{a,b}U_{ab}^4\big)$ | 仅 mem | 零点集恰为带符号置换矩阵：离散寄存器的"纠错再量化" |
| $E^{\rm spec}_{\rm anchor}$（log-det 锚） | $-\tfrac12\sum_e\mu_U\ln\det\big(c_UI+\mathrm{sym}(U^TU^{\rm base})\big)$，$c_U=1.1$ | 仅 comp | 把推理联络锚定到模板；峰值力矩在 $\arccos(-1/c_U)=155.38^\circ$，与维数无关 |
| $E^{\rm comp}_{\rm gate}$（KL 门先验） | $\sum_e\mu_w D_{\rm KL}(\tilde w_e\Vert\tilde w^{\rm base}_e)$ | comp 门 | 门的先验；等效于"基于能量的注意力" |
| $E^{(3)}_{\rm cell}$（3 体子句） | $\sum_a\tfrac{\kappa_a}{8}\prod_{r=1}^3\big(1-\sigma_{a,r}\langle\phi^{\rm comp}_{i_{a,r}},e_{a,r}\rangle\big)$ | comp | 原生 3-SAT 子句势（三个文字全假时为 $\kappa_a$，否则 0） |
| $E_{\rm mc}$（跨扇区读出） | $-\sum_{i\in\Omega_{\rm read}\cup\Omega_{\rm hipp}}\gamma_{\rm mc}\langle\phi^{\rm mem}_i,W_{\rm mc}\tanh(\phi^{\rm comp}_i)\rangle$ | mem↔comp，仅表面端口 | 读出耦合；限制在边界以保持 mem 内部的各向同性 |

### 2.4 动力学与运行周期（式 3.11–3.14, Thm 3.4）

$$\dot\phi_i=v_i,\qquad M_i\dot v_i=-\nabla_{\phi_i}E-\Gamma_iv_i+(G(U)v)_i+J_i(t)$$
$$\dot q_e=-\eta_q\nabla_{q_e}E,\qquad \dot U_e=-\eta_U\,U_e\,\mathrm{skew}(U_e^T\nabla_{U_e}E)$$
$$(G(U)v)_i=\Omega^{\rm gyro}_iv_i+\sum_{j}\kappa_{ij}U_{ij}v_j,\qquad (\Omega^{\rm gyro})^T=-\Omega^{\rm gyro},\ \ \kappa_{ji}=-\kappa_{ij}$$

- 物质场是**带阻尼的二阶（惯性）动力学**；门和联络是**一阶梯度流**（联络在 SO(d) 上做黎曼梯度流）。
- **陀螺项** $G(U)v$ 是规范协变、反对称的"手性/洛伦兹型"力：**不做功**。
- **Thm 3.4**：当 $J\equiv0$ 时，$\dot{\mathcal L}=-\sum v^T\Gamma v-\eta_q\sum\lVert\nabla_qE\rVert^2-\eta_U\sum\lVert\mathrm{grad}_UE\rVert^2\le0$，与学到的手性无关。

**三个运行阶段：**
1. **WRITE**：表面驱动 $J^{\rm sig}(t)$ 在 sig 中发射临界阻尼的因果波包，触发局部"峰值-不应期"锁存器，对 $U^{\rm mem}$ 执行 Rodrigues 旋转更新，随后由 $E^{\rm mem}_{\rm disc}$ 再量化。
2. **RELAX**：$J=0$，全部耦合场 $(\phi,v,q^{\rm comp},U^{\rm comp},U^{\rm mem})$ 在 (3.11)–(3.12) 下自主演化（不人工冻结 mem）。
3. **READ**：边界探针提取解；三通道残差 $(\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs})$ 分别度量动力学稳态性、plaquette 曲率挫折、观测/子句拟合度，从 {COMMIT/SAT, CONTINUE, ABSTAIN/UNKNOWN} 中选择输出。**"能够弃权"是该架构的设计要点。**

### 2.5 规范不变性、Bianchi 恒等式、MH-FatRG 与连续极限（§3.3）

- **规范变换**：$\phi_i\mapsto g_i\phi_i$，$U_{ij}\mapsto g_iU_{ij}g_j^T$，$H_p\mapsto g_{v_0}H_pg_{v_0}^T$。应变项、门的参数、Wilson 项在其下不变。
- **Thm 3.5 / Cor 3.6（离散非阿贝尔 Bianchi 恒等式）**：每个 3-胞上，经平行移动后的各面和乐按序相乘恒为单位阵（A/B/C 三类胞分别给出显式乘积顺序）。推论是**曲率不能只停留在一个面上**：挫折像守恒的"通量"一样穿过金字塔，并被推向粗层或边界。READ 阶段的曲率残差正是依赖这一点来检测矛盾。
- **Thm 3.7（MH-FatRG 层间胞）**：每升一层头数翻倍（$K_{z+1}=2K_z$）。父节点的头分为两个槽：
  - **缩放槽**：逐边耦合到每个子节点（Haar 平均）；
  - **零均值 Haar 小波槽**：以平衡符号 $\varepsilon_c$ 集体耦合到 4 个子节点。

  结果：平坦场的能量严格为 0（保留多重网格近零空间）、槽内规范不变、五个局部梯度有显式公式、预条件刚度与 $L$ 无关、链路存储 $O(N)$。
- **Prop 3.8**：位置与深度上的权重共享，配合体积匹配的 $4^z$ 缩放（式 3.20）：参数与规模无关，可"零样本"实例化到任意网格。
- **Thm 3.9（连续极限）**：在均匀立方格上取连续极限，得到一个**手性阻尼波动方程**（光锥倾斜：$v_\pm=\frac{\sqrt{\lVert\tilde\kappa\rVert^2+4mc^2w_0}\pm\lVert\tilde\kappa\rVert}{2m}$，沿 $+\tilde\kappa$ 更快）与 Yang–Mills 梯度流的耦合系统。

### 2.6 曲率–记忆冲突与 $\ell_4$ 晶体锁定（§3.4）

- **为什么要分扇区（Thm 3.11）**：若把 Wilson 曲率和 $\ell_4$ 晶体放在同一条链路上——
  - 对换 $\rho((ab))$ 在 $\beta/\mu_{\rm disc}>1/4$ 时变为不稳定鞍点；
  - 5-循环受到一阶 Wilson 力矩，当 $4\beta/\mu\gtrsim0.38$–$0.40$ 时被数值抹除。

  解决办法是块对角分离：$\beta^{\rm mem}=\mu_U^{\rm mem}=0$ 且 $\mu^{\rm comp}_{\rm disc}=0$。
- **Lemma 3.12**：$V_{\rm disc}$ 在 SO(d) 上的精确梯度与 Hessian；在每个带符号置换处 Hessian 各向同性（$=\mu$）；"无伪极小"引用外部工作。
- **Thm 3.14（锁定阈值）**：沿坐标测地线有闭式收缩 $\tan2\theta(t)=e^{-\eta\mu t}\tan2\theta_0$。读出探针对记忆链路施加的力矩与晶体峰值力矩之比 $\epsilon_{\rm mem}<1/2$ 时，链路最多偏转 22.5°，探针撤去后**精确回到**所存置换，即"非破坏性读出"。一般（斜向、多平面）方向依赖不等式 (3.27)，论文自己称其为"开放的分析问题"。
- **Thm 3.15（无限时域误差不累积）**：每次写入后的再量化把误差拉回精确置换乘积，噪声不累积，因此可以常数精度跟踪任意长的置换序列。

### 2.7 手性色散、陀螺收敛、反消失分歧与谱锚（§3.5）

- **Prop 3.16**：精确格点色散 $m\omega^2+(B+i\gamma)\omega-\Omega_0^2=0$；陀螺耦合无条件稳定，并产生非互易群速度，在 $|\kappa|=2\sqrt{mc^2w}$ 时比值为 $(2+\sqrt5)^2\approx17.94$（sig 的单向因果传播即来源于此）。
- **Thm 3.17（双峰收敛律）**：阻尼均匀时，任何陀螺耦合都会**减慢**最慢模；阻尼随深度分层时，适度的垂直手性可把能量"虹吸"到强阻尼层，从而**加快**收敛（Part B 为微扰论证）。Remark 3.18 据此给出设计规则：sig 用强手性，快推理头用弱手性。
- **Thm 3.19（Higgs 保护的反消失分歧）**：在受挫丛上，普通层扩散会衰减到 0，从而抹掉用于检测矛盾的"分歧"信号；四次 Higgs 项把它维持在非零真空 $\lVert\phi\rVert=\sqrt{1-c^2\lambda_{\min}/\lambda}$（要求 $\lambda>c^2\lambda_{\min}$）。
- **Prop 3.20**：log-det 锚按特征平面解耦，峰值力矩位于 $\arccos(-1/c_U)=155.38^\circ$，与 $d_c$ 无关（对比之下，迹型锚在 $d_c=16$ 时退化到 93.63°）；另给出 KL 门的 sigmoid 平衡与"弯曲 Wilson staple"梯度。
- **Thm 3.21**：mem 内部势各向同性时，通道读出是 SO($d_m$) 等变的，列归一化探针可精确恢复所存和乐。

---

## 3. §4 非平坦多路径路由与自适应规范多重网格

### 3.1 多路径选择性路由（§4.1）

**问题**：$s\to t$ 有多条走廊，各自携带不同的非阿贝尔和乐，其中一些是**更短的无效诱饵**。线性叠加会破坏 SO($d_m$) 的正交性；标量最短路波前会选中诱饵（论文中的 Torture Test 1：15 节点，100% 失败）。

- **Lemma 4.1（$S_5\hookrightarrow$ SO(6) 谱共振间隙）**：在 $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\mathrm{sgn}\,\sigma)$ 下，两个不同元素的共振 $M=\mathrm{tr}(P^TQ)/6\le1/2$（3-循环处取等号）。因此用阈值 $\tau=0.75$ 做局部"相等性检验"是精确的，错误走廊满足 $\Delta^2\ge6$。（本质上是 $\pi\oplus\mathrm{sgn}$ 表示的特征标表事实。）
- **机制 1A / Thm 4.2（旋节弹性 KL 断裂）**：两端被钉住的走廊像串联弹簧，弛豫应变 $c^2\Delta^2/(2\sum w^{-1})$ 关于导率是凹的，而 KL 先验是凸的。退火降低 $\mu_w$ 时，$\Delta^2/L^2$ 最大的走廊首先"屈曲"，门关闭；有效走廊（$\Delta=0$）不受应变。
- **机制 1B / Protocol 1B（Algorithm 1，$K_m$ 头热带覆盖纤维波前 + 反向 KL 锁）**：在覆盖图 $V\times G$ 上做广度优先搜索，每个顶点的 $K_m$ 个 mem 头充当"槽"，存放到达该点的不同和乐；共振 $M>0.75$ 视为重复并拒绝；父指针锁存路径；反向回溯只打开一条见证路径。
- **Thm 4.3**：当 $K_m\ge K_{\rm hom}$（到达任一顶点的不同和乐数）时，协议是精确 BFS：返回最短的满足所需和乐的路径，或在视界内证明不存在（UNSAT）。
- **Table 3**：四组非平坦 FP64 测试。例如 15×15 NAG-Maze（有效走廊长 40，诱饵长 28、32）：误差 0.000，UNSAT 得到认证；$K_{\rm hom}=5$ 时 $K_m=4$ 失败、$K_m=5$ 通过。
- **Prop 4.4（四区复杂度）**：固定群上的游走是 NL 完全；有向简单路径是 NP 完全（Fortune–Hopcroft–Wyllie）；规模增长的 $S_k$ 是 PSPACE 完全（Jerrum）；有限头数带来时空权衡 $K_m\cdot T_{\rm passes}=\Omega(K_{\rm hom})$。

### 3.2 受挫丛上的自适应规范多重网格 AG-MG（§4.2）

- **临界算子**：$A_0=K_0+(\mu_{\rm crit}-\lambda_1)I$，$\mu_{\rm crit}=0.01$（相关长度 $\xi=10$）。
- **Thm 4.5（π 通量两谷磁 Bloch 定理）**：均匀 π 通量（每个 plaquette 和乐 $H_p=-I_{d_h}$）下能带为 $\lambda_\pm(k)=4\mp2\sqrt{\cos^2k_x+\cos^2k_y}$，谱在 $[4-2\sqrt2,\,4+2\sqrt2]$。基态空间 $2d_h$ 重简并，由 $(0,0)$ 与 $(0,\pi)$ 两个"磁谷"组成，二者在每个 2×2 块上正交。因此静态与 1 槽块延拓必然失败（论文称 1.0×），2 槽（$n_c=2d_h=8$）既必要又充分。（这是标准的 Hofstadter $\alpha=1/2$ / Affleck–Marston π 通量谱。）
- **Thm 4.6**：2 槽 Stiefel 延拓有两种能量形式：(A) 罚耦合胞，通过"毕达哥拉斯"（平行轴/König–Huygens）恒等式在平坦场上**严格退化**回 v1.0 的 $E_{\rm RG}$；(B) 加性多层拉格朗日量，其阻尼动力学收敛到 $A_0^{-1}f_0$。构造是规范协变的。
- **Algorithm 2（Mode I，无特征向量的层级构建）**：8 个测试向量的嵌套 Chebyshev 滤波 → $O(\log L)$ 树归约的 8×8 Gram–Schmidt → 2×2 块 QR → 5 点 Galerkin 粗化 → W-cycle（$\gamma=2$，前后各 2 次平滑，$\omega=0.14$）。
- **Remark 4.7**：通信与宽度的帕累托权衡；联络缓慢漂移时可廉价地在线热启动更新层级。
- **Table 4**：10 种规范背景下，每个 cycle 相对 4 次裸平滑的加速为 39–144×。
- **Thm 4.8（适用边界）**：在 Lüscher 局部相干假设下，两网格界（Xu–Zikatanov 恒等式）与 $L$ 无关；Haar 无序会降低相干性（Anderson 口袋）；**任何线性预条件器都无法跨越非线性自旋玻璃势垒**（8×8 Haar-SO(4) Higgs 玻璃上，15 条轨迹落入 10 个不同的亚稳极小）。

---

## 4. §5 计算表达力、3D 路由界、语言绑定与皮层–海马世界模型

### 4.1 表达力与复杂度（§5.1）

- **Def 5.1（有限精度 4D-CTF 动力学机）**：在 $N=L^2$ 表面的金字塔上，用 $b$ 比特坐标、$O(1)$ 比特锁存器、Lyapunov 能量运行；输出经验证的答案或弃权。
- **Table 5（四个资源区）**：
  - **A（常数规模）**：有限状态，即正则语言；但能鲁棒地跟踪 $S_5$（Thm 5.2）。
  - **B1（问题规模格点）**：迷宫/路径（Thm 5.6）。
  - **B2（多项式时间）**：模拟元胞自动机/图灵机（Prop 5.3）。
  - **B3（3-SAT）**：3 体子句能量，答案可靠，无法求解时诚实输出 UNKNOWN（Thm 5.7）。
- **Thm 5.2（常数精度无限时域 $S_k$ 跟踪）**：线性各向同性 sig 波导把"哪个对换"编码为方向，经色散后保持不变（精确规范固定）；Schmitt 峰值锁存器用 Rodrigues 旋转 $R(\hat a,\hat b,\pi)=\rho((pq))$ 精确写入；$\ell_4$ 晶体在每次写入后再量化。所需精度为 $b=O(\log k)$，而不随序列长度 $N$ 增长。**新颖点被定位为"常数精度"，而不是能否跟踪 $S_5$。**
- **Thm 5.4 / Table 6（群标记可达性 G-STCON 的四区）**：固定 $G$ 上的游走为 NL 完全（覆盖图 $V\times G$）；某路口不同和乐数超过头数时出现 $K_m$ 头鸽笼权衡；有向简单路径为 NP 完全（即使对 $S_5$）；规模增长的 $S_k$ 加二进制长度界为 PSPACE 完全（Jerrum），在分层 DAG 上为 NP 完全。
- **Prop 5.5**：线性屏蔽泊松扩散按 $r^{L_{\rm path}}$ 衰减，在 45×45 蛇形迷宫上下溢（$10^{-102.3}$、$10^{-317.9}$）。由此引出 **Thm 5.6**：把 Higgs 双势阱倾斜到旋节点附近，格点成为可兴奋介质，前沿不衰减；条件 (5.2) 保证度 4 路口的去钉扎（$\lambda=4,h=1.42,c^2=3$ 时裕度为 +2.3815）；每个节点过零时锁存 3 比特"通量"父指针，形成无环父树，据此读出路径。实验结果：45×45 迷宫 1,056/1,056（蛇形）+ 5/5（分支）。
- **Thm 5.7（布尔 CSP）**：奇偶约束（2-XOR）可由规范和乐精确认证（奇环即 UNSAT）；3-SAT 需要真正的 3 体能量项。临界 3-SAT 上 $E^{(3)}_{\rm cell}$ 解出 9/10，成对 QUBO 为 0/10（$n=20$）。
- **Prop 5.8**：有限容量的信息论上限。精确复制/回忆长输入必须依赖外部记忆，这是引入海马端口的动机。

### 4.2 物理可扩展性（§5.2）

- **Thm 5.9（二分瓶颈与 MH-FatRG）**：常宽金字塔直径为 $O(\log L)$，但二分宽度只有 $(2L-2)d_0<2\sqrt N d_0$（顶点"扼流"）。MH-FatRG 每层头数翻倍，使每层割宽为 $L d_0$，总计 $L d_0\log_2L$；$\phi$ 状态 $<2Nd_0$，链路存储 $<8NK_0d_h^2=O(N)$。
- **Thm 5.10 / Table 7（时空功对比）**：用 Thompson/Leiserson 的 VLSI 二分论证，把"需求/割宽"换算为延迟与功。结论：3D 立方 4D-CTF 的功 $\Theta(N^{4/3}d_0d_h)$ 在 $N\gg d_h^{3/2}$ 时优于稠密注意力的 $\Theta(N^2d_0)$，但注意力在深度（延迟）上占优。
- **Thm 5.11（FDM 无免费午餐）**：频分复用不提供免费带宽（Gabor 窗 $T_o\ge2\pi M/W$，速率与 TDM 相同）；三次 Higgs 互调（IMD3）给出 $\mathrm{SINDR}=\Theta(d\omega_0^4/(\lambda^2P_{\rm tot}^2))$，与通道数 $M$ 无关。

### 4.3 语言、绑定与变分 CLS 世界模型（§5.3）

- 感知表面 $z=0$ 被划分为四个功能区：句法栈带 $\Omega_{\rm syn}$、实体槽图集 $\Omega_{\rm ent}$、上下文缓冲 $\Omega_{\rm buf}$、正交 Query/Value 海马端口 $\Omega_{\rm hipp}$。
- **Thm 5.12（Dyck-k）**：深度 $D$ 至少需要 $D\log_2k$ 比特；有限精度 SO(d) 单矩阵栈 $D\le O(bd^2/\log k)$（尽管 $F_2\hookrightarrow$ SO(3)）。构造上用 $D_{\rm cort}$ 格手性移位寄存器带识别有界深度，外部 LIFO 溢出到 $\Omega_{\rm hipp}$ 以实现无界深度。实验：Dyck-4 在 $D\le12$ 时 25/25，$D=20$ 无辅助时 0/25，有溢出时 25/25。
- **Prop 5.13（规范纤维角色-填充绑定 GFRB vs. VSA/HRR）**：HRR 叠加串扰把容量限制在 $O(d/\log(M/\delta))$；GFRB 把实体放在正交 SO($M+1$) 轴上，交换即再量化的 Rodrigues 对换，没有串扰。10 实体 250 次交换 QA：100/100（0.0% 交换错误），无 $E_{\rm disc}$ 时 61/100，VSA/HRR 错误率 4.6–59.7%。
- **变分皮层–海马自由能**：$\mathcal F_{\rm CH}=\mathcal L_{\rm cort}+g_hE_{\rm hipp}+\mu_h\mathrm{KL}(g_h\Vert g_{\rm prior})$，其中 $E_{\rm hipp}$ 为 Ramsauer 型键值 Hopfield 能量，$g_h$ 为惊奇门控；$g_h\equiv0$ 时严格退化为 v1.0。
- **Thm 5.14**：$\Phi_{\rm MH}$ 非负且强制（coercive）；闭环保持全局 Lyapunov 下降；由于 $E_{\rm mc}$ 只在边界且经 tanh 饱和，离散极大值原理可界住 mem 振幅，从而 $\epsilon^{\max}_{\rm mem}<1/2$，任意记忆库都不会破坏晶体锁定（100× 情景驱动尖峰下 $\epsilon_{\rm mem}=0.0166$）。
- **Thm 5.15（反模糊）**：Higgs 对称破缺使"模糊的原点"成为严格极大，$\Delta E_{\rm blur}=(\lambda-\lambda_{\min}(A))^2/(4\lambda)$（$A=0$ 时为 $\lambda/4$）；反对称陀螺力保持 Gibbs 测度（模糊率 0.00–0.07%，"EBT/MSE 基线"为 100%）。
- **Remark 5.16**：速度空间的洛伦兹型 $Gv$ **不会**加速 Kramers 势垒逃逸（反而略慢），加速需要位置空间的环流或分层阻尼。**Remark 5.17**：开放域语言的交叉规模估计。

### 4.4 "皇冠基准" E5 NAG-Maze 与六路分离（§5.4）

- **NAG-Maze**：$L\times L$ 迷宫，包含墙、手性传送门、由 token 流更新的 $S_k$ 边门，以及群约束路径或环挫折查询；在 $L=15$ 训练、外推到 45，$N=2{,}048$ token。
- **Thm 5.18 / Table 8**：声称六个前沿范式（Transformer、DeltaProduct、TRM、AKOrN、CTM、EBT）各自在外推、常数精度在线群跟踪、环曲率检测中的某一项上遇到"可证明的结构瓶颈"，而 4D-CTF 三项全部满足。

---

## 5. §6 可扩展局部信用分配、WRITE 可训练性与规范协变 RG

§6 实际上使用**两套**信用分配机制：
- **R-GEP**（平衡式，$O(1)$ 内存）：训练慢变的 comp 模板（KL 门基础 logit $q^{\rm base}$、锚模板 $U^{\rm base}\in$ SO($d_c$)、Higgs 质量矩阵 $A_z$）。
- **伴随法 + Revolve 检查点**（$O(\log T)$ 内存）：端到端训练 sig→mem 的 Rodrigues 写入门 $\psi_\theta$。WRITE 是受驱动的、非平衡的阶段，而且晶体势会使 EP 梯度以 $O(1/\mu_{\rm disc})$ 熄灭，所以不能用 EP。

### 5.1 R-GEP：SO(d) 上的黎曼广义平衡传播（§6.1）

- **Prop 6.1**：SO(d) 上的外蕴黎曼梯度 $U\,\mathrm{skew}(U^TB)$，以及 Weingarten 修正 Hessian $U\,\mathrm{skew}(U^TD^2f[U\Omega])-\tfrac12U(\Omega S+S\Omega)$，其中 $S=\mathrm{sym}(U^TB)$（标准结果）。
- **Thm 6.2（轨道-稳定子零空间）**：局部规范不变性使 Hess $E$ 沿整条规范轨道奇异（核维数 $V\binom d2-\binom{d-1}2$，即格点 Higgs 机制 SO(d)→SO(d−1)），因此损失不规范不变时 EP 的敏感度方程无解。两种补救：**R1**（comp 默认）开启 log-det 锚（每边曲率 $\lambda_{\rm gauge}=\mu_U/(2(c_U+1))$）并用表面标架钉住全局旋转；**R2** 在商空间 $\mathcal M/\mathcal G$ 上配合规范不变损失。
- **Thm 6.3（中心化 R-GEP）**：零功陀螺力不移动平衡点。对 $\pm\beta$ 两次微扰弛豫，取局部能量梯度差：
  $$\hat g=\frac{\nabla_\theta E(x^{+\beta})-\nabla_\theta E(x^{-\beta})}{2\beta},\qquad \text{偏差 }O(\beta^2),\ \text{内存 }O(1)$$
  并给出 $q^{\rm base}$、$U^{\rm base}$、$A_z$ 的显式局部对比学习规则。
- **Thm 6.4（绝对 Hopf 抑制）**：全阻尼下，任何反对称 $G$ 都不会引起 Hopf 失稳（Kelvin–Tait–Chetaev 型）；强陀螺会导致"导心漂移"式减速，由此得到设计规则 $\mathrm{Pe}_{\rm gyro}\lesssim1$。

### 5.2 离散吸引子悖论与端到端 WRITE 可训练性（§6.2）

四个障碍：EP 熄灭与错误势阱锁定、开放端反射回声、死阈值平台、非阿贝尔梯度抵消。
- **Thm 6.5**：sig 波导临界阻尼 $\gamma^*=2\sqrt\alpha$ 使谱横坐标最小；$\alpha\ge(\ln(1/\epsilon_{\rm ISI})/\Delta T_{\rm gap})^2$ 界住符号间干扰（ISI 0.55%）；包络 softmax 软峰读出在任意温度下都精确返回被传输的输入方向。
- **Thm 6.6（非阿贝尔 Haar 抵消贫瘠高原）**：只用 $L$ 个随机群元素的终端乘积训练写入门时，期望梯度为 $-\tfrac1dR\,\mathrm{skew}\big(R^T\mathcal T_L^{t-1}(I)\rho(g_t)\mathcal T_R^{L-t}(I)\big)$，其中 $\mathcal T_L(X)=\mathbb E[R^TX\rho]$、$\mathcal T_R(X)=\mathbb E[\rho XR^T]$ 是"扭曲转移超算子"；梯度按 $\rho_{\rm mix}^{L-1}$ 衰减（$\rho_{\rm mix}=0.2927$），噪声却不衰减。Remark 6.7 提醒：$\mathcal T_L^{t-1}(I)$ 不能用平均矩阵的幂代替。
- **Thm 6.8（解药）**：4 因子 Rodrigues 门；格点处的各向同性 snap Jacobian $e^{-\eta_U\mu\Delta t}\mathrm{Id}$（黎曼直通估计器）；三阶段课程–同伦（先 $L=1$，再 $L=3$，最后 $\mu_{\rm disc}$ 升到 8 且 $\tau_{\rm latch}\to0$）；Cayley/Strang 积分器 + Revolve 检查点（逆向积分阻尼动力学会把舍入误差放大 $e^{(\gamma_{\max}/m_{\min})T}$ 倍）。推理时使用硬 Schmitt 锁存。
- **Table 9**：直接训练 $L=3$ 得 0/120；按课程得 120/120（最大角误差 8.23°）；2,000 token 流 2000/2000（去掉 $E_{\rm disc}$ 后 0/2000）。

### 5.3 多势阱学习与 Echo PO-EP（§6.3）

- **Thm 6.9（$\Omega(1/|\beta|)$ 稀有分裂方差发散）**：有限温度下，$\pm\beta$ 有限差分 Langevin 估计器中，两条耦合链以 $\propto|\beta|$ 的概率落入不同势阱，每次分裂贡献 $O(1)$ 的分子再除以 $2\beta$，所以方差 $\ge c_{\rm split}\Delta g^2/(4|\beta|)-O(1)$。共同随机数和 SO(d) 反射耦合都无法消除这一项。
- **Thm 6.10**：(1) 完整的陀螺 Langevin 动力学精确保持乘积 Gibbs 测度（任意 $G$）；(2) **Regime A**：得分函数恒等式 $\nabla J_T=-\tfrac1T\mathrm{Cov}(\mathcal L,\nabla_\theta E)$ 给出单相、零 $\beta$、三因子规则（全局标量 $-(\mathcal L-\bar{\mathcal L})/T$ × 局部 $\nabla_\theta E_{\rm loc}$）；(3) **Regime B**（低温）：Rao–Blackwell 混合，把样本淬火到所在势阱的极小，势阱内用确定性 R-GEP，势阱间用协方差项。
- **Table 10**：受挫双阱 SO(4) 上，Regime A 无偏（1.65 SE 内），方差比 CRN 低 568.6×；Regime B 方差低 16.2×。
- **Thm 6.12（Echo 周期轨道 EP）**：对稳定 $T_p$ 周期轨道，周期伴随算子的阻尼是反号的，直接对前向系统做 nudging 会有偏。解决办法是把记录的轨道**时间反向回放**，同时翻转手性（$G\to-G$）、保持被动阻尼（$+\Gamma$）、施加预录的开环驱动 $J(T_p-t)+2\Gamma\dot x_{\rm rev}$。这个 "Echo" 精确实现时间反向伴随，其单值矩阵与前向单值矩阵的转置相似，因此 Floquet 乘子相同、稳定性相同。不做 Echo 的偏差为 $C_{\rm PO}/Q$，由此得到三区硬件规则：极高 $Q$ 可省略 Echo，中等 $Q$ 用 Echo，其余情况用数字 Revolve。

### 5.4 规范协变实空间 RG 与多重网格（§6.4）

- **规范协变块自旋**：通过跨尺度 SO($d_h$) 链路做块自旋限制；APE/Swendsen 极分解链路分块；树图级标度（四次耦合 $\propto b^2$ 为相关算子，plaquette 耦合 $\propto b^{-2}$ 故按 $b^{2z}$ 提升）。
- **Thm 6.13（体积匹配 RG 多重网格）**：把深度 $z$ 的导率、质量、阻尼都按所代表体积 $V_z=2^{Dz}$ 缩放，则 $\lambda_{\max}(M^{-1}K)=O(1)$，没有 CFL 惩罚，且 $\lambda_2=\Theta(1/\log^2L)$，临界阻尼二阶动力学在 $\Theta(\log L)$ 内稳定（单层扩散需 $\Theta(L^2)$，单层波动需 $\Theta(L)$）。
- **Thm 6.14（零全局归约的 1 跳在线 AG-MG，Mode II）**：近零向量只由局部 Chebyshev 扫描产生，不做 Gram–Schmidt；块延拓精确正交且规范协变；π 通量需要 12 个过采样向量（或用 §4 的 $O(\log L)$ GS 保持 8 个）；联络漂移 $\epsilon_U$ 后热启动只需 $O(\ln(\epsilon_U/(\Delta_{\rm gap}\epsilon_{\rm tol})))$ 次扫描。
- **Table 11**：$L\le16$ 时迭代次数降低 108–162×；$L=20$ 时 67.4×；3 网格 47.7×；静态平均 1.1×；自旋玻璃（仅线性化问题）24–32×。

---

## 6. §7 验证账本、硬墙与证伪门

### 6.1 Table 12：合并的数值验证账本（11 行，节选）

| # | 对应 | 测试 | 报告结果 |
|---|---|---|---|
| 1 | Thm 3.7 | MH-FatRG 平坦模与规范不变 | 平坦 $E^\perp_{\rm RG}=0.00$（朴素带号边 1.000）；规范不变 1.78e-15；5 个有限差分梯度 <1.6e-11 |
| 2 | Thm 3.5, Prop 3.20 | 3-胞 Bianchi 与 log-det 锚 | 残差 ~3e-15；峰值力矩在 $d_c\in\{2..16\}$ 均为 155.38°（迹型锚塌缩到 93.63°） |
| 3 | Thm 3.14, 3.21 | 耦合晶体鞍结与 6 探针读出 | $\epsilon=0.499$ 锁定、0.501 逃逸；各向同性恢复 1.07e-15 |
| 4 | Lem 4.1, Thm 4.2 | 机制 1A | 共振间隙 0.500；切断短诱饵与等长诱饵；隔离正确走廊 |
| 5 | Thm 4.3 | 机制 1B | 15×15 NAG-Maze 0.000 误差 + UNSAT 认证；$K_m=4$ 失败、5 通过 |
| 6 | Thm 4.5, 4.6, 6.14 | π 通量 AG-MG | 静态 RG 捕获 12.5%、1.000×；2 槽 100.2–143.6×（至 $L=64$）；热启动 6–12 次扫描 84.3–109.1× |
| 7 | Thm 5.6, 5.7 | 迷宫与 3-SAT | 45×45 迷宫 1,056/1,056 + 5/5；临界 3-SAT 9/10 vs QUBO 0/10 |
| 8 | Thm 5.12, Prop 5.13 | Dyck-4 与 250 次交换 QA | Dyck 25/25（溢出辅助）；QA 100/100 vs HRR 4.6–59.7% 错误 |
| 9 | Thm 5.14, 5.15 | $\mathcal F_{\rm CH}$ 与反模糊 | 100× 尖峰 $\epsilon_{\rm mem}=0.0166$；模糊 0.00–0.07% vs EBT/MSE 100% |
| 10 | Thm 6.5, 6.6, 6.8 | 端到端 WRITE | 120/120 vs 直接训练 0/120；2000/2000 |
| 11 | Thm 6.3, 6.10, 6.12 | R-GEP、得分协方差、Echo | 中心化 R-GEP 误差 2.29e-8；方差降低 568.6×；Echo 梯度精确 |

### 6.2 §7.2 五道"硬墙"（作者自陈的根本限制）

1. **自动机天花板**：固定体积的场只能识别正则语言（Myhill–Nerode）；Dyck-$k$ 深度超过 $S_{\rm bits}/\log_2k$ 时需要海马溢出。
2. **路由复杂度**：NL / NP / PSPACE 分区 + 鸽笼界；超出可处理范围时由三残差弃权。
3. **自旋玻璃墙**：任何线性多重网格都无法移除非线性势垒。
4. **3D VLSI 与 FDM 极限**：在 Rent $p=1$ 的扩展图或随机 3-SAT 上，$T=\Omega(N^{1/3})$；频分复用无免费带宽。
5. **陀螺极限**：速度空间的 $Gv$ 不加速 Kramers 逃逸。

### 6.3 证伪门

- **§7.3 Gates A–E（开放问题）**：A 融合 GPU 内核（墙钟交叉点约 $N\gtrsim$ 32k–128k）；B 局部化控制变量（$N\gg10^4$ 时全局奖励噪声为 $O(\sqrt N)$）；C 无监督写入课程；D $z=0$ 图集的自组织涌现；E 并行 token 解码（对比扩散 LLM 与世界模型）。
- **Table 13（分阶段路线图，Gates 0–3）**：
  - Gate 0：参考实现，复现全部 v1.0 单元恒等式与 Table 12 不变量；
  - Gate 1：4×4→32×32 原型完成 E1–E5，在相同 FLOPs 下胜过 Transformer++、DeltaProduct、TRM、AKOrN、CTM、EBT；
  - Gate 2：Triton 内核与真实 GPU 墙钟交叉；
  - Gate 3：网络规模预训练。

---

## 7. 批判性评估（经对抗性复核）

_【待第二轮复核完成后填写】_

---

## 8. 术语与符号速查

| 符号/术语 | 含义 |
|---|---|
| $b_{\rm rg}=2$ | 二进重整化（每层 2×2 合并）的金字塔 |
| $\phi_i, v_i$ | 顶点物质场及其速度 |
| $U_{ij}$ | 边上的 SO(d) 规范联络（$j\to i$ 平行移动），块对角 |
| $w_{ij}=w_{\min}+\Delta w\,\sigma(q_e)$ | 门控边导率，$q_e$ 为门 logit |
| $H_p$ / $H_p^{\rm base}$ | plaquette 和乐（绕面一圈的联络乘积）/ 其模板 |
| sig / mem / comp | 信号波导 / 离散记忆寄存器 / 连续计算扇区 |
| $d_{\rm sig},d_m,d_c,d_h$ | 各扇区头维度；$d_h$ 为一般头维度；$d_m=6$ 以承载 $S_5$ |
| $K_m,K_c,K_z$ | mem/comp 头数；第 $z$ 层头数（MH-FatRG 中 $K_{z+1}=2K_z$） |
| $B^+_d$ | 行列式为 +1 的带符号置换矩阵群（超八面体群的旋转部分） |
| $\rho(\sigma)=\mathrm{blockdiag}(P_\sigma,\mathrm{sgn}\,\sigma)$ | $S_5\hookrightarrow$ SO(6) 的嵌入 |
| $\mu_{\rm disc}$ | $\ell_4$ 晶体势强度（仅 mem） |
| $\beta_{\rm comp}$ | Wilson plaquette 耦合（仅 comp） |
| $\mu_U, c_U$ | log-det 锚强度与偏移（$c_U=1.1$） |
| $\mu_w$ | KL 门先验强度 |
| $\epsilon_{\rm mem}$ | 读出探针力矩 / 晶体峰值力矩；锁定条件 $<1/2$ |
| $G(U)v$, $\kappa_{ij}$, $\Omega^{\rm gyro}$ | 零功手性陀螺力及其参数 |
| $\Gamma,\ \tilde\gamma=\gamma/m$ | 阻尼；质量归一化阻尼 |
| $\mathcal R_{\rm dyn},\mathcal R_{\rm curv},\mathcal R_{\rm obs}$ | READ 的三通道残差：稳态性 / 曲率挫折 / 观测拟合 |
| WRITE / RELAX / READ | 三个运行阶段 |
| MH-FatRG | 多头"胖"RG 金字塔：每层头数翻倍以消除顶点二分瓶颈 |
| AG-MG | 自适应规范多重网格（Mode I：Algorithm 2；Mode II：Thm 6.14） |
| $\mu_{\rm crit}$, $A_0$ | 临界质量 0.01；临界算子 $K_0+(\mu_{\rm crit}-\lambda_1)I$ |
| $\rho_{2G},\rho_W$ | 两网格 / W-cycle 收敛因子 |
| $N_v$ | 自适应多重网格的测试向量数 |
| $K_{\rm hom}$, $T_{\rm passes}$ | 到达某顶点的不同和乐数；波前遍数 |
| Protocol 1B | $K_m$ 头热带覆盖纤维波前 + 反向 KL 锁（Algorithm 1） |
| GFRB | 规范纤维角色-填充绑定 |
| $\mathcal F_{\rm CH}$, $\Omega_{\rm hipp}$ | 皮层–海马变分自由能；海马端口（$z=0$ 表面的一个区） |
| R-GEP | 黎曼广义平衡传播 |
| PO-EP / Echo | 周期轨道平衡传播 / 时间反向回放的伴随实现 |
| $\mathcal T_L,\mathcal T_R$ | 扭曲转移超算子（贫瘠高原分析） |
| ISI | 符号间干扰 |
| NAG-Maze (E5) | 非阿贝尔门控迷宫"皇冠基准" |
| Revolve | 最优检查点算法（$O(\log T)$ 内存的反向传播） |

---

## 9. 与本仓库的关系：若要实现 Gate 0 参考求解器

论文 Table 13 的 Gate 0 要求一个"统一批处理"的 FP64/FP32 参考实现，复现所有单元恒等式与 Table 12 不变量。按依赖顺序，大致需要这些模块：

1. **胞复形构建器**（Def 3.1）：层、边、三类 plaquette、三类 3-胞及其有向边界。
2. **三扇区多头丛**（Def 3.3）：块对角 SO($d_h$) 联络、门控导率、$\rho(S_5)\subset$ SO(6)。
3. **能量 9 项及其解析梯度**（式 3.6–3.10、3.16–3.19）：用有限差分校验（论文阈值 <1e-11）。
4. **动力学积分器**（3.11–3.13）：二阶阻尼 + 陀螺项、门与联络的黎曼梯度流（Cayley/指数映射回缩）。
5. **WRITE/RELAX/READ 周期**：Rodrigues 锁存写入、$\ell_4$ 再量化、三残差决策。
6. **Protocol 1B**（Algorithm 1）与**机制 1A**（KL 退火）。
7. **AG-MG**：Mode I（Algorithm 2）与 Mode II（Thm 6.14）。
8. **学习**：中心化 R-GEP（Thm 6.3）、得分协方差估计器（Thm 6.10）、Echo PO-EP（Thm 6.12）、WRITE 课程 + Revolve（Thm 6.8）。
9. **基准**：Table 3/4/9/10/11 的各个玩具任务，以及 NAG-Maze。

**实现前需要先补齐的规格缺口**：见第 7 节中标为"规格不足"的条目（例如层间链路在头数变化时的类型、积分器与步长、Algorithm 2 的多项式阶数与 $\lambda_{\rm lo}$ 调度、NAG-Maze 生成器等）。
