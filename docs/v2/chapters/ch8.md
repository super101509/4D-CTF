## 第 8 章 AG-MG 与连续极限的修订陈述

本章处理评审条目 A05、D14、D18、H36、B10、B11 以及 V5 附加发现（v1.1 Thm 4.8(2) 与 Table 4 中 48.8× 一行的矛盾）；评审条目 A06 只涉及其中的加速数字部分（命题 8.23 第 6 条与 §8.9 的替换文字），能景的计算复杂度与势垒随 $L$ 的标度不在本章范围内。修订对象是 v2.0 §6 第一条、第三条 bullet 与 v2.0 §10.1 表中 `exp_agmg_timing` 一行。所有数值都由 `scripts/T8/` 下的脚本重新计算（运行方式 `OMP_NUM_THREADS=1 python3 -I scripts/T8/<file>.py`，单进程，每个脚本至多约 3 分钟）；文中引用的数字都是脚本的实际输出。审稿时补充的对抗性检验在 `scripts/T8/t8_referee_checks.py` 中。舍入水平的数字（$10^{-13}$ 以下的差）随 ARPACK 的随机起始向量在不同运行之间略有变化。

记号：$\rho$ 为 A-范数下的渐近（每周期）收缩因子；$\ln$ 为自然对数；$L$ 为基底边长（偶数，周期边界）；$d_h$ 为 Higgs 纤维维数；$\xi:=\delta^{-1/2}$ 为关联长度（沿用 v1.1 (4.6) 的约定 $\mu_{\rm crit}=0.01\Leftrightarrow\xi=10$）；$Z$ 为金字塔的顶层指标，沿用 v2.0 §2.1 的 $V_\Omega=\sum_{z=0}^{Z}N/4^z$：层 $z=0,\dots,Z$（共 $Z+1$ 层），$L=2^Z$，第 Z 层为 $1\times1$ 顶点（v1.1 Thm 6.13/C.11 记层数为 $Z$，即本章的 $Z+1$；两种记法只在精确和式与 $Z$、$Z+1$ 之类的因子上不同，$\Theta$ 结论不受影响）。脚本 `scripts/T8/t8_common.py`、`scripts/T8/t8_pyramid_fiedler.py`、`scripts/T8/t8_pyramid_hybrid.py` 与 `scripts/T8/t8_referee_checks.py` 中的变量 `Z` 是层数 $Z+1=\log_2L+1$，其输出列 `lambda_2 Z^2` 与 `lambda_2 (Z-1)` 依次即本章的 $\lambda_2(Z+1)^2$ 与 $\lambda_2Z$；`scripts/T8/t8_speedup_defs.py` 中的 `Z` 是 $\log_2L$，与本章相同。本章不依赖第 1–7 章的结果。

### 8.1 模型问题与四种"加速比"

**定义 8.1（模型算子、光滑子、裸迭代与理想 2-slot 层级）**

(a) 均匀 π-flux：Landau 规范 $U_{x\to x+\hat 1}=I_{d_h}$，$U_{x\to x+\hat 2}=(-1)^{x_1}I_{d_h}$（每个 plaquette 的和乐 $H_p=-I$）。协变 Laplacian $K_0$ 的谱为 $4\pm2\sqrt{\cos^2k_1+\cos^2k_2}$，$\lambda_1(K_0)=4-2\sqrt2$，重数 $2d_h$，对应两个磁谷 $(0,0),(0,\pi)$。临界 Higgs 切向算子为 $A:=K_0+(\delta-\lambda_1)I$，$\sigma(A)\subset[\delta,\lambda_{\max}]$，$\lambda_{\max}=\delta+4\sqrt2$。SO($d_h$) 搅乱（scrambled）情形为 $GAG^T$，$G$ 是逐点正交的块对角阵。

(b) 光滑子 $S=I-\omega A$（Richardson），前、后光滑各 $\nu$ 次。v1.1 Table 4 称之为 "weighted Jacobi"，但其 $\rho_{\rm bare}$ 对应步长 0.14 的 Richardson（V5 附加发现）。裸迭代的一"步"是 $2\nu$ 次扫描，$\rho_{\rm bare}:=(1-\omega\delta)^{2\nu}$。v1.1 取 $\omega=0.14,\ \nu=2,\ \delta=0.01$，于是 $\rho_{\rm bare}=0.994412$，$\omega\lambda_{\max}=0.793$。

(c) 理想 2-slot 层级：第 0 层在每个 $2\times2$ 聚合块 $B$ 上，对精确基态空间（$2d_h$ 维）的限制作块-QR，得到 $P_0|_B\in{\rm St}(2d_h,4d_h)$；更粗的各层对每个 slot 作分片常数聚合；Galerkin 粗算子为 $A_{z+1}=P_z^TA_zP_z$；W-cycle 取 $\gamma=2$，最粗层（$2\times2$ 站点）直接求解。粗层光滑子有两种："scaled"（$\omega_z=0.14\,\lambda_{\max}(A_0)/\lambda_{\max}(A_z)$）与 "plain"（$\omega_z\equiv0.14$）。

**定义 8.2（四种加速比）** 对方法 M 记 $\rho_M$ 为每周期收缩因子，$W_M$ 为每周期工作量（以细层 matvec 当量计），$N_M(\tau)$ 为相对残差降到 $\tau$ 所需的迭代数。裸迭代的 $W_{\rm bare}=2\nu=4$。

1. 周期收缩率比 $\kappa_{\rm cyc}:=\ln\rho_M/\ln\rho_{\rm bare}$，即 v1.1 Table 4 的 "Speedup"；
2. 迭代计数比 $\kappa_{\rm it}:=N_{\rm base}(\tau)/N_M(\tau)$，即 v1.1 Table 11 的 "Bare/Iters"，须注明基线求解器；
3. 工作量归一化比 $\kappa_{\rm work}:=\kappa_{\rm cyc}\,W_{\rm bare}/W_M$；对一般基线取 $\kappa_{\rm work}:={\rm Work}_{\rm base}(\tau)/{\rm Work}_M(\tau)$（matvec 当量或 flop）；
4. 挂钟比 $\kappa_{\rm wall}:=T_{\rm base}/T_M$，它依赖实现与硬件，不是数学量。

只有 3 和 4 衡量"更快"；1 只比较每周期的误差衰减，与每周期的代价无关。

**命题 8.3（v2.0 加速数字的归类与核对）**【v2.0 原陈述有误，已更正】 v2.0 §6 与 §10.1 中的数字分属下表所列的不同类型，不能合并为同一个"加速比"。

| v2.0 数字（位置） | 类型 | 基线 / 工况 | 核对结果 |
|---|---|---|---|
| 均匀 84.0×–143.6×（§6 第一条） | $\kappa_{\rm cyc}$ | 4 次 Richardson；$\delta=0.01$（$\xi=10$），L=8–64，Mode I | 即 Table 4 均匀 π 行：143.6/109.9/84.0/102.3×（L=8/16/32/64），对 L 非单调 |
| 搅乱 83.6×–143.5×（§6） | 推定为 $\kappa_{\rm cyc}$ | 同上 | 143.5× 即 Table 4 的 L=8 值；Table 4 搅乱 π 的最小值是 100.2×，83.6× 不在 Table 4 中（反推 $\rho_W=0.6259$），来源未给出 |
| 收缩率比 83.6×–143.6×（§10.1） | $\kappa_{\rm cyc}$ | 同上 | 上两行的并集 |
| 4.00× FLOPs（§6、§10.1） | $\kappa_{\rm work}$（flop） | 神谕 Chebyshev，$\delta=10^{-4}$（$\xi=100$） | 基线不同，见命题 8.13 |
| 1.41× 挂钟（§6、§10.1） | $\kappa_{\rm wall}$ | 同上 | 缺实现、硬件与 L，无法核对 |
| 热启动 3.6×–12.2×（§6、§10.1） | 子空间刷新代价比，不是求解加速 | 冷启动刷新；L、漂移、容差均未给出 | 见定理 8.14 |
| 漂移后 $\rho_W=0.4636$（§6） | 收缩因子 | L 未给出 | 对应 $\kappa_{\rm cyc}=137.2\times$；理想层级 L=8 冷启动值为 0.4638（scaled 粗层光滑子；plain 为 0.5689） |
| Haar 24–61×（§6 第三条） | $\kappa_{\rm it}\cup\kappa_{\rm cyc}$ | Table 11 Mode II 24.1–32.3×（按 2412/74 重算上端为 32.6×）与 Table 4 Mode I 45.5–61.5× | 两种定义、两种基线的并集 |

此外，按 D18 的 matvec 计数模型，每个 W-cycle 的工作量为
$$W_W=\frac{1}{{\rm nnz}(A_0)}\Big[\sum_{z=0}^{Z-2}2^z\big(5\,{\rm nnz}(A_z)+2\,{\rm nnz}(P_z)\big)+2^{Z-1}n_{Z-1}^2\Big],$$
其中 $Z=\log_2L$，多重网格层为 $z=0,\dots,Z-1$（第 z 层有 $n_z$ 个未知数；最粗层 $Z-1$ 为 $2\times2$ 站点，金字塔的 $1\times1$ 顶层不参与求解）；每次访问第 z 层（$z\le Z-2$）包含 4 次光滑、1 次残差、1 次限制与 1 次延拓，最粗层用稠密直接解。对均匀 π-flux，取通用块-QR 基（粗层为 $8\times8$ 稠密块、5 点模板，每行 40 个非零元；$P_0$ 每行 8 个非零元）时，上式给出 $W_W=54.6$–$89.6$ 个细层 matvec 当量（L=8–64），即 6.66–10.93 次细层访问（一次细层访问为 $5+2\cdot8/5=8.2$ 个 matvec 当量），约为一步裸迭代（$W_{\rm bare}=4$）的 13.7–22.4 倍。v1.1 Algorithm 2 第 12 行声称的 $W_W<2W_0$ 不成立。

**证明（核对）.** 由 Table 4 的 $\rho_W$ 重算 $\ln\rho_W/\ln\rho_{\rm bare}$，所得值与印刷值之差不超过 ±0.2；Table 4 中没有任何一行给出 83.6×。工作量公式是逐项计数：$2\times2$ 粗化把 $4d_h=16$ 个细层自由度映到 $n_c=8$ 个，所以每层自由度只减半，而不是减到 1/4。$\kappa_{\rm work}$ 由定义 8.2 直接得到。∎

**数值核验**（`scripts/T8/t8_speedup_defs.py`）：
- $\kappa_{\rm cyc}(\rho)=-178.4464\ln\rho$。均匀 π：L=8/16/32/64 依次为 143.7/110.0/83.9/102.2×，印刷值 143.6/109.9/84.0/102.3×。flat 行印刷 73.7–110.8×，但它自己的 $\rho_W$ 区间 0.488–0.662 对应 73.6–128.0×，该行自相矛盾。
- 工作量归一化（通用记账）：均匀 π 的 $W_W$ 为 54.6/74.6/84.6/89.6 次 matvec，$\kappa_{\rm work}$ = 10.5/5.9/4.0/4.6×；搅乱 π 为 29.3/17.2/14.1/13.6×。按规范基稀疏记账（引理 8.4、注 8.8）的均匀 π 为 39.9/28.4/20.9/25.1×。但 v1.1 的运行用的是无本征向量的随机 setup 与通用块-QR 基，规范记账对其数据只是假设性的最好情形；适用于 v1.1 数字的是通用记账。
- Table 11：$\kappa_{\rm it}/\kappa_{\rm cyc}=0.765$–$1.104$。裸迭代计数（π 族 1956、平坦族 2759–2765、Haar 2412）都不等于 Table 4 基线按误差缩减 $10^{-6}$ 估计的 $\ln(10^{-6})/\ln\rho_{\rm bare}=2465$。由于 Table 11 没有给出停机范数与初值，这只说明两者很可能不是同一基线，须由作者注明。
- 反推：83.6× 对应 $\rho_W=0.6259$；$\rho_W=0.4636$ 对应 137.2×；搅乱 83.6× 按通用工作量归一化为 11.8×（L=32）和 11.2×（L=64）。

**对 v2.0 的修改建议**：v2.0 §6 第一条括号内的"均匀 `84.0×–143.6×` / 搅乱 `83.6×–143.5×`"改为："（v1.1 Table 4 的单次 Mode I 运行，$\delta=0.01$：每周期收缩率比 $\kappa_{\rm cyc}=\ln\rho_W/\ln\rho_{\rm bare}$，均匀 143.6×/109.9×/84.0×/102.3×，搅乱 143.5×/109.7×/100.2×/101.8×（L=8/16/32/64）；按每个 W-cycle 的工作量归一化后，均匀约 4–11×、搅乱约 14–29×（通用稠密块记账，适用于 v1.1 的随机 setup；若采用以精确基态空间构造的规范基稀疏实现，均匀约 21–40×）；83.6× 的出处须注明）"。全文每个加速数字都须标注类型（$\kappa_{\rm cyc}/\kappa_{\rm it}/\kappa_{\rm work}/\kappa_{\rm wall}$）、基线、$\delta$ 与 L。

### 8.2 均匀 π-flux 上 2-slot 两网格的严格理论

下面先讨论标量情形 $d_h=1$；对一般 $d_h$，算子是标量算子 $\otimes I_{d_h}$，结论不变。

**引理 8.4（块符号与 Galerkin 粗算子）**【已证明】 设 P 为由精确基态空间构造的规范（canonical）2-slot 延拓子，$P^TP=I$。对 $2\times2$ 聚合作块 Fourier 变换后，在每个粗动量上有：

(i) 记粗（块）动量为 $2\theta$，$\theta=(\theta_1,\theta_2)\in\frac{2\pi}{L}\mathbb Z^2$（θ 是粗动量的一半）。hopping 的 $4\times4$ 块符号 $T$ 满足 $T^2=s^2I$，其中 $s=2\sqrt{\cos^2\theta_1+\cos^2\theta_2}$。记 $t:=s/(2\sqrt2)\in[0,1]$，则 $A=(\delta+2\sqrt2)I-T$ 的块符号有两个本征值 $\lambda_{\rm lo}=\delta+2\sqrt2(1-t)$ 与 $\lambda_{\rm hi}=\delta+2\sqrt2(1+t)$，各为二重。

(ii) 粗空间块符号 $C$（$4\times2$）满足 $C^TC=I$ 与 $C^TTC=\frac{s^2}{2\sqrt2}I$。因此 $C^T\Pi_{\rm lo}C=\frac{1+t}{2}I$，即 range $C$ 与低本征空间的两个主角相等，$\cos^2\psi=\frac{1+t}{2}$。

(iii) $P^TAP=\big(\delta I+\tfrac{1}{2\sqrt2}\Delta_{L/2}\big)\otimes I_2$，其中 $\Delta_{L/2}$ 是 $(L/2)\times(L/2)$ 粗环面上的平坦 5 点 Laplacian。也就是说，粗层是两份解耦的平坦有质量 Laplacian：两个能谷都被保留，π-flux 的挫败在粗层上消失。

**证明.** (i)(ii) 是块符号的直接计算，由 sympy 精确验证。由 $\Pi_{\rm lo}=(I+T/s)/2$ 得 $C^T\Pi_{\rm lo}C=\frac{1+t}{2}I$。(iii) 粗符号为 $\delta+2\sqrt2-\frac{s^2}{2\sqrt2}=\delta+2\sqrt2(1-t^2)=\delta+\frac{\sin^2\theta_1+\sin^2\theta_2}{1/\sqrt2}=\delta+\frac{4-2\cos2\theta_1-2\cos2\theta_2}{2\sqrt2}$，正是粗动量 $2\theta$ 处的平坦 Laplacian 符号。∎

**数值核验**（`scripts/T8/t8_twogrid_bounds.py` (0)，`scripts/T8/t8_twogrid_exact.py` (2)(3)）：sympy 给出 $T^2-s^2I=0$、$C^TC-I=0$、$C^TTC-\frac{s^2}{2\sqrt2}I=0$（精确为零）。对 L=8/16/32，$\max|P^TAP-(\delta+\Delta/(2\sqrt2))\otimes I_2|=2.22\times10^{-16}$。

**对 v2.0 的修改建议**：在 v2.0 §6 第一条"采用局部块正交 Stiefel 延拓子"之后加入："以精确基态空间构造时，Galerkin 粗算子精确为 $(\delta+\Delta/(2\sqrt2))\otimes I_{2d_h}$（平坦、无挫败）"。

**定理 8.5（两网格收缩因子的闭式）**【已证明】 设 $E_{\rm TG}=S^\nu(I-PA_c^{-1}P^TA)S^\nu$，$\sigma_{L}=(1-\omega\lambda_{\rm lo})^{2\nu}$，$\sigma_{H}=(1-\omega\lambda_{\rm hi})^{2\nu}$，并令
$$R(t)=\sigma_H+(\sigma_L-\sigma_H)\,g(t),\qquad g(t)=\frac{\lambda_{\rm hi}(1-t)}{2\big(\delta+2\sqrt2(1-t^2)\big)}\in[0,\tfrac12].$$
则 $\rho_{\rm TG}(L,\delta)=\|E_{\rm TG}\|_A=\max_{t\in\mathcal T_L}R(t)$，其中 $\mathcal T_L$ 是格点动量实现的 t 值集合；当 $L\to\infty$ 时 $\rho_{\rm TG}\to\rho_\infty(\delta):=\sup_{t\in[0,1]}R(t)$。

**证明.** 由引理 8.4(ii)，可在每个块中取正交归一基 $c_k=\cos\psi\,l_k+\sin\psi\,h_k$（$k=1,2$），其中 $l_k\in{\rm range}\,\Pi_{\rm lo}$、$h_k\in{\rm range}\,\Pi_{\rm hi}$ 都正交归一。理由是 $\Pi_{\rm lo}c_k$ 的 Gram 阵为 $\cos^2\psi\,I$，$\Pi_{\rm hi}c_k$ 的 Gram 阵为 $\sin^2\psi\,I$。于是 ${\rm span}\{l_k,h_k\}$（$k=1,2$）是两个相互正交、A- 与 S-不变的二维子空间，且 $c_2^TAc_1=0$，问题分解为两份相同的 $2\times2$ 问题。

在 $2\times2$ 问题中，$I-Q_A$（$Q_A$ 是到 ${\rm span}\,c$ 的 A-正交投影）的值域由 $r=(\lambda_{\rm hi}\sin\psi,-\lambda_{\rm lo}\cos\psi)$ 张成。秩一算子 $E=S^\nu r(r^TAr)^{-1}r^TAS^\nu$ 满足 $\|E\|_A=r^TAS^{2\nu}r/r^TAr$，即
$$R=\frac{\lambda_{\rm hi}\sin^2\psi\,\sigma_L+\lambda_{\rm lo}\cos^2\psi\,\sigma_H}{\lambda_{\rm hi}\sin^2\psi+\lambda_{\rm lo}\cos^2\psi}.$$
代入 $\cos^2\psi=\frac{1+t}2$，并利用 $\lambda_{\rm hi}(1-t)+\lambda_{\rm lo}(1+t)=2(\delta+2\sqrt2(1-t^2))$，即得所述公式。$g\le\frac12\iff\delta(1-t)\le\delta$。∎

**数值核验**（`scripts/T8/t8_twogrid_exact.py` (1)(1b)）：$\delta=0.01$，$\omega=0.14$，$\nu=2$。

| L | 8 | 12 | 16 | 32 | 64 | 128 | ∞ |
|---|---|---|---|---|---|---|---|
| $\rho_{\rm TG}$ | 0.3971486480 | 0.4381540246 | 0.4489140588 | 0.4489140588 | 0.4493132495 | 0.4493250046 | 0.4493563654 |

L≤16 时，闭式与 $d_h=4$ 均匀块-QR、SO(4) 搅乱块-QR 的稠密计算逐位一致；L=32–128 与稀疏 Lanczos 的差 $\le3.4\times10^{-15}$（舍入水平，随 ARPACK 起始向量而变）。在 6000 个随机参数（$\delta\in[10^{-10},1]$，$\omega\lambda_{\max}\in[0.02,1]$，$\nu=1..3$）上，闭式与稠密块符号的最大相对误差为 $9.68\times10^{-8}$。v1.1 Table 4 的 $\rho_{2G}$ 为 0.397（L=8，一致）与 0.443（L=16，偏差 0.006）；均匀 L=32 的 0.528 与精确值 0.4489 不符（A05）。

**对 v2.0 的修改建议**：v2.0 §6 第一条可引用本闭式作为"恢复两谷"的定量依据：理想 2-slot 两网格因子为 0.3971（L=8）、0.4489（L=16、32），L→∞ 时为 0.4494（$\delta=0.01$）。

**推论 8.6（对 δ 与 L 一致的上界）**【已证明】 若 $\omega(\delta+2\sqrt2)\le1$，即 $0<\delta\le\omega^{-1}-2\sqrt2$（对一般的 ω，此条件允许 $\omega\lambda_{\max}$ 接近 2；$\omega=0.14$ 时即 $\delta\le4.3144$），则对一切偶数 L，
$$\rho_{\rm TG}\le\tfrac12(\sigma_L+\sigma_H)\le B_1(\delta):=\tfrac12\big(\rho_{\rm bare}+(1-\omega\lambda_{\max})^{2\nu}\big).$$
$B_1$ 是 δ 的凸函数，它在该区间上的上确界是两端值中的较大者；$\omega=0.14$、$\nu=2$ 时为左端极限 $\frac12(1+(1-4\sqrt2\cdot0.14)^4)=0.500937$。这个界是紧的：$\delta\to0$ 时 $\rho_\infty(\delta)\uparrow0.500937$。注意：较粗的表达式 $\frac12(1+(1-\omega\lambda_{\max})^{2\nu})$ 在区间右端可达 0.5123，不能用来给出 0.500937；区间之外结论可以不成立（例如 $\delta=8$、$\omega\lambda_{\max}=1.91$ 时 $\rho_\infty=0.692$）。

**证明.** 记 $x=\omega\lambda_{\rm lo}$、$y=\omega\lambda_{\rm hi}$，则 $x+y=2\omega(\delta+2\sqrt2)\le2$ 且 $0<x\le1$，所以 $|1-y|\le1-x$，即 $\sigma_L\ge\sigma_H$；再由 $g\le\frac12$ 得第一个不等式。$f(x)=(1-x)^{2\nu}+(1-2c+x)^{2\nu}$（$c:=\omega(\delta+2\sqrt2)$）在 $[\omega\delta,c]$ 上是凸的，最大值在端点取得。在 $x=c$ 处 $f=2(1-c)^{2\nu}$，而 $1-c$ 是 $1-\omega\delta$ 与 $1-\omega\lambda_{\max}$ 的中点，由凸性可知 $x=\omega\delta$ 的端点值更大，故 $\le\rho_{\rm bare}+(1-\omega\lambda_{\max})^{2\nu}=2B_1(\delta)$。最后，$(1-\omega\delta)^{2\nu}$ 与 $(1-\omega\delta-4\sqrt2\omega)^{2\nu}$ 都是 δ 的凸函数，所以 $B_1$ 的上确界在区间端点取得：左端极限为 $\frac12(1+(1-4\sqrt2\omega)^{2\nu})$；右端 $\delta_*=\omega^{-1}-2\sqrt2$ 处 $1-\omega\delta_*=2\sqrt2\omega$、$1-\omega\lambda_{\max}=-2\sqrt2\omega$，$B_1=(2\sqrt2\omega)^{2\nu}$（$\omega=0.14$ 时为 0.0246）。∎

**数值核验**（`scripts/T8/t8_twogrid_bounds.py` (2)，`scripts/T8/t8_twogrid_exact.py` (4)）：$2\times10^5$ 个随机样本上 $\max[R-(\sigma_L+\sigma_H)/2]=1.110\times10^{-16}$；Nelder–Mead（90 个起点）上 $\max[R-\text{界}]=4.441\times10^{-16}$，均为舍入误差。$\rho_\infty(\delta)$ 在 $\delta=1,10^{-1},10^{-2},10^{-4},10^{-6},10^{-9}$ 时依次为 0.112786、0.346313、0.449356、0.495684、0.500410、0.500920。假设被违反时界失效：$\omega=0.36$（$\omega(\delta+2\sqrt2)=1.022$）时 $\max_t[R-(\sigma_L+\sigma_H)/2]=+9.2\times10^{-2}$，且 $\rho_\infty=1.17$（发散）。审稿补充（`scripts/T8/t8_referee_checks.py` (1)）：在 $\delta\in[10^{-9},4.3144]$ 的 320 个值上 $\max(\rho_\infty-B_1)=5.6\times10^{-17}$，$\sup B_1=0.500937$；而 $\frac12(1+(1-\omega\lambda_{\max})^4)$ 在 $\delta=4.3144$ 处达到 0.512293。区间外 $\delta=5/6/8$ 时 $\rho_\infty=0.0586/0.1595/0.6917$，分别大于 $B_1=0.0333/0.0801/0.3459$。

**对 v2.0 的修改建议**：v2.0 §6 第一条的"恢复尺度无关 W-cycle 加速"应改为可证的陈述："两网格因子对一切 L 与 $0<\delta\le\omega^{-1}-2\sqrt2$（$\omega=0.14$ 时 $\delta\le4.31$，临界附近的 δ 都在其中）一致满足 $\rho_{\rm TG}\le\frac12(\rho_{\rm bare}+(1-\omega\lambda_{\max})^{2\nu})\le0.500937$（$\omega=0.14,\nu=2$；$\delta\to0$ 时逼近，界是紧的）"。W-cycle 的相应结论见命题 8.12。

**命题 8.7（逼近性质与 Xu–Zikatanov 界）**【已证明】 (i) 弱逼近常数满足 $C_{\rm wap}:=\sup_e\|(I-PP^T)e\|^2/\langle Ae,e\rangle=\sup_t\big[\frac{\sin^2\psi}{\lambda_{\rm lo}}+\frac{\cos^2\psi}{\lambda_{\rm hi}}\big]\le\frac{1}{2\sqrt2}$；对 $\delta>0$ 严格小于 $1/(2\sqrt2)$，$\delta\to0$ 时趋于它。整个 $2d_h$ 维基态空间（两个能谷）都落在 range P 中，因为 $t=1$ 时 $\sin\psi=0$。(ii) 当 $\omega\lambda_{\max}<2$ 时，由 Xu–Zikatanov 恒等式（Xu & Zikatanov 2002，J. Amer. Math. Soc. 15:573–597）得 $\rho_{\rm TG}\le1-\frac{1-(1-\omega\lambda_{\max})^{2\nu}}{C_{\rm wap}\lambda_{\max}}\le1-\frac{2\sqrt2\,(1-(1-\omega\lambda_{\max})^{2\nu})}{\lambda_{\max}}$；当 $\delta\to0$ 时右端等于 0.500937，与推论 8.6 一致。

**证明.** (i) 在 $2\times2$ 约化中，$\sup_e\|(I-pp^T)e\|^2/e^TAe=q^TA^{-1}q$，其中 $q=p^\perp$；代入 $\lambda_{\rm lo},\lambda_{\rm hi}$ 后得到 $\frac{1-t}{2\lambda_{\rm lo}}+\frac{1+t}{2\lambda_{\rm hi}}\le\frac{1}{4\sqrt2}+\frac{1}{4\sqrt2}$。(ii) 对称化光滑子 $\bar M=A(I-S^{2\nu})^{-1}$ 的本征值 $h(\lambda)=\lambda/(1-(1-\omega\lambda)^{2\nu})$ 在 $(0,2/\omega)$ 上递增，所以 $\|\cdot\|^2_{\bar M}\le h(\lambda_{\max})\|\cdot\|^2$，$K\le C_{\rm wap}h(\lambda_{\max})$，再用 $\rho_{\rm TG}=1-1/K$。∎

**数值核验**（`scripts/T8/t8_twogrid_bounds.py` (3)，`scripts/T8/t8_twogrid_exact.py` (5)）：$\delta=10^{-2}$ 时 $C_{\rm wap}=0.35230779$，XZ 界 0.500031，精确 $\rho_\infty=0.449356$；$\delta=10^{-8}$ 时 $C_{\rm wap}=0.35355339=1/(2\sqrt2)$，XZ 界 0.500937，精确值 0.500884。L=8、16 的稀疏计算与符号公式一致。

**对 v2.0 的修改建议**：v2.0 §6 第一条的"近零模分裂至 $(0,0),(0,\pi)$ 双能谷"之后补充："2-slot 粗空间以弱逼近常数 $\le1/(2\sqrt2)$ 同时捕获两个能谷"。

**注 8.8（任意规范下的等价性）**【已证明】 在 $d_h=4$、均匀 Landau 规范或 SO(4) 搅乱下，由精确基态空间作块-QR 得到的层级与规范层级相差一个块正交的粗基变换，因此 $\rho_{\rm TG}$ 完全相同。L=8/12/16 时三种实现都给出 0.3971486480/0.4381540246/0.4489140588；粗谱与 $(\delta+\Delta/(2\sqrt2))\otimes I_8$ 的差在舍入水平（L=8 约 $3\times10^{-15}$，L=16 约 $1.7\times10^{-13}$）。但在通用基下 $A_1$ 是稠密 $8\times8$ 块，每行约 39.4–39.7 个非零元（随机基；完全稠密时为 40），这正是命题 8.3 中通用记账与规范记账的区别。由此可知，A05 指出的 L=32 均匀/搅乱差异（$\rho_W$ 0.625 对 0.570）来自无本征向量的随机 setup，不是方法本身的性质。

**状态说明**：$\rho_{\rm TG}$ 在块正交粗基变换下的等价性是精确的；所列数字为数值核验；关于 v1.1 L=32 数据的最后一句是据此作出的推断

### 8.3 D14：块秩 ≤ d_h 的粗空间与 W-cycle

**定理 8.9（静态 / 1-slot 粗化的下界）**【已证明】 设延拓子 P 的值域含于 $W=\bigoplus_BW_B$，其中每个 $2\times2$ 聚合块上 $\dim W_B\le d_h$。静态协变平均、1-slot 自适应以及 Tier-1 SO+s 都属于这一类。设 $\omega\lambda_{\max}<2$，并记 $\mathcal G$ 为 A 的 $2d_h$ 维基态空间，$c_{\min}:=\min_{v\in\mathcal G}\|\Pi_Wv\|^2/\|v\|^2$。则
$$\rho_{\rm TG}\ \ge\ 1-\frac{1-\rho_{\rm bare}}{1-c_{\min}}\ \ge\ 2\rho_{\rm bare}-1,\qquad c_{\min}\le\tfrac12 .$$
在 v1.1 的参数下右端为 0.988823，对应 $\kappa_{\rm cyc}\le2.0056$。若 $c_{\min}=0$（收敛的 1-slot 与 Landau 规范静态平均都属此情形），则 $\rho_{\rm TG}=\rho_{\rm bare}$，即 1.000×。

**证明.** Xu–Zikatanov 恒等式给出 $\|E_{\rm TG}\|_A=1-1/K$，其中 $K=\sup_v\inf_w\|v-Pw\|_{\bar M}^2/\|v\|_A^2$，$\bar M=A(I-S^{2\nu})^{-1}$。由于 $h(\lambda)=\lambda/(1-(1-\omega\lambda)^{2\nu})$ 在 $(0,2/\omega)$ 上递增，$\bar M\succeq h(\delta)I$。对 $v\in\mathcal G$ 有 $\|v\|_A^2=\delta\|v\|^2$，并且 $\inf_w\|v-Pw\|^2_{\bar M}\ge h(\delta)\|(I-\Pi_W)v\|^2$（投影到更大的空间 $W\supseteq{\rm range}\,P$ 只会减小残差）。因此 $K\ge\frac{h(\delta)}{\delta}(1-c(v))=\frac{1-c(v)}{1-\rho_{\rm bare}}$，取 $c(v)=c_{\min}$ 即得第一个不等式。

再估计捕获率的迹。取 $\mathcal G$ 的正交归一基 $G$（$n\times2d_h$），有 ${\rm tr}(G^T\Pi_WG)=\sum_B{\rm tr}(\Pi_{W_B}G_BG_B^T)\le\sum_Bd_h\|G_BG_B^T\|$。块 Gram 恒等式 $G_B^TG_B=\frac{4}{L^2}I_{2d_h}$ 给出 $\|G_BG_B^T\|=4/L^2$，共有 $L^2/4$ 个块，所以迹 $\le d_h$，平均捕获率 $\le\frac12$，从而 $c_{\min}\le\frac12$。该恒等式可由 v1.1 A.17 给出的块限制显式形式 $v_1|_B\propto(\cos\frac\pi8,\sin\frac\pi8,\cos\frac\pi8,\sin\frac\pi8)$、$v_2|_B\propto(\sin\frac\pi8,\cos\frac\pi8,-\sin\frac\pi8,-\cos\frac\pi8)$ 直接验证：两者正交且等长，并且在逐点规范变换下不变。

若 $c_{\min}=0$，则 $\rho_{\rm TG}\ge\rho_{\rm bare}$；反过来，A-正交投影的 A-范数不超过 1，$\|S^\nu\|_A^2=\rho_{\rm bare}$（当 $\omega\lambda_{\max}\le2-\omega\delta$ 时），所以等号成立。∎

**数值核验**（`scripts/T8/t8_twogrid_bounds.py` (4)，`scripts/T8/t8_speedup_defs.py`）：
- 块 Gram：L=8、12，$d_h=1$ 以及 $d_h=2$ 搅乱，$\max|G_B-(4/L^2)I|\le3.7\times10^{-16}$。
- Landau 规范（$d_h=1$）下的静态平均与收敛 1-slot：$\rho_{\rm TG}=0.99441175=\rho_{\rm bare}$，最小捕获率 $\le10^{-16}$。搅乱规范（$d_h=2$）下静态平均的最小捕获率为 0.114，$\rho_{\rm TG}=0.99405831$，仍高于下界；收敛 1-slot 仍精确等于 $\rho_{\rm bare}$。
- 棋盘 1-slot（捕获率恰为 1/2）：0.99138365（$\kappa=1.5442$）。
- 60 个随机块秩 1 空间：最小 $\rho_{\rm TG}=0.99306592$。
- 对平移不变与棋盘 1-slot 空间作 Nelder–Mead 优化：最小值 0.99138843，比下界 0.988823 高 $2.56\times10^{-3}$。
- 由此，v1.1 Table 4 的 $\rho_{\rm Stat}/\rho_{1\text{-Slot}}$ 条目 0.949/0.953/0.965/0.976/0.980 将分别意味着 9.34/8.59/6.36/4.33/3.61×，作为渐近速率都不可能（D14）。

**对 v2.0 的修改建议**：v2.0 §6 第一条"静态常向量粗化坍塌为 `1.000×`"是正确的，可改为更强的可证形式："任何每个 $2\times2$ 块秩 $\le d_h$ 的粗空间都满足 $\rho_{\rm TG}\ge2\rho_{\rm bare}-1=0.9888$（$\kappa_{\rm cyc}\le2.01\times$）；收敛的 1-slot 与 Landau 规范静态平均精确给出 $\rho=\rho_{\rm bare}$（1.000×）。v1.1 Table 4 中 L≥16 的 Stat/1-Slot 条目（0.949–0.980）不是渐近速率，应删除或注明为有限迭代估计。"

**引理 8.10（$\rho_W\ge\rho_{\rm TG}$）**【已证明】 设每层都用对称的 A-自伴光滑，W-cycle 取 $\gamma=2$。则 $E_W\succeq E_{\rm TG}\succeq0$（A-序），从而 $\rho_W\ge\rho_{\rm TG}$。

**证明.** 用 $\gamma$ 次粗层迭代代替精确粗解时，$E_W=E_{\rm TG}+S^\nu PE_c^\gamma A_c^{-1}P^TAS^\nu$，其中 $E_c$ 是 $A_c$-自伴的粗层误差算子。当 $\gamma=2$ 时，$E_c^2A_c^{-1}=E_cA_c^{-1}E_c^T\succeq0$，与 $E_c$ 的本征值符号无关，所以差项是 A-半正定的。∎

**数值核验**（`scripts/T8/t8_twogrid_bounds.py` (5)）：$(L,\delta)=(8,10^{-2})$：$\rho_W=0.463783\ge\rho_{\rm TG}=0.397149$；$(16,10^{-2})$：$0.564344\ge0.448914$；$(32,9.77\times10^{-4})$：$0.666794\ge0.484536$。全部 6 组均成立。

**对 v2.0 的修改建议**：在定理 8.9 的替换文字后加一句："由 W-cycle（$\gamma=2$）误差算子在 A-序下支配两网格误差算子，同一下界对 W-cycle 成立。"

### 8.4 "尺度无关"的正确含义与 ξ = 100 的比较

**定义 8.11（两种极限）** (F) 固定关联长度：$\delta$（等价地 $\xi=\delta^{-1/2}$）固定，$L\to\infty$。(C) 临界标度：$\delta=L^{-2}$（$\xi=L$），$L\to\infty$。v1.1 Table 4 与 v2.0 §6 第一条的加速数字属于 (F)，且 $\xi=10$（v1.1 (4.6)）；当 $L\gtrsim3\xi$ 时，问题已远离临界（D18 第 (3) 点）。

**命题 8.12（固定 ξ 下的 L-一致性与临界区的退化）**【数值支持，未证明】

(i) 两网格：在 (F) 与 (C) 中都有 $\rho_{\rm TG}\le0.500937$（推论 8.6，已证明）。

(ii) W-cycle（理想层级，scaled 粗层光滑子）：
- (F)、$\xi=10$ 时，$\rho_W$ 在 $L\ge32$ 后饱和于 0.5948，$\kappa_{\rm cyc}\to92.7\times$；
- (F)、$\xi=100$ 时，$\rho_W$ 从 0.4721 增至 0.7692，到 $L=256\approx2.5\xi$ 时趋于饱和；
- (C) 时，$\rho_W$ 随 L 单调上升，在 $L\le256$ 内没有观察到饱和。

(iii) 在 (C) 中 $\ln\rho_{\rm bare}=2\nu\ln(1-\omega L^{-2})\approx-2\nu\omega L^{-2}$，所以即使 $\rho$ 有界，$\kappa_{\rm cyc}\approx L^2|\ln\rho|/(2\nu\omega)$ 也按 $L^2$ 增长。这反映的是基线变差，而不是多重网格变好。

因此，"尺度无关"只能指两件事：两网格因子对 $(L,\delta)$ 一致有界（已证明）；以及在固定 $\xi$ 下 W-cycle 因子对 L 一致（数值）。它不意味着 W-cycle 没有临界慢化，也不意味着 (C) 中的"加速比"与 L 无关。

**证明.** (i) 即推论 8.6（(F) 与 (C) 中的 δ 都远小于 4.31）。(iii) 由定义直接得到。(ii) 是数值观察，本章没有给出证明。

部分机理可以严格写出。更粗各层对每个 slot 作分片常数聚合（每个聚合块的权为 1/2，$P_{\rm agg}^TP_{\rm agg}=I$），对平坦周期 5 点 Laplacian 有精确恒等式 $P_{\rm agg}^T\Delta_MP_{\rm agg}=\frac12\Delta_{M/2}$：块内对角元为 $(16-8)/4=2$，相邻两块之间有 2 条边，给出 $-\frac12$。结合引理 8.4(iii)，理想层级的粗算子为 $A_z=\delta I+2^{-z}\Delta_{L/2^z}/\sqrt2\otimes I_2$（$z\ge1$）。因此对 $|k|^2\gg\delta$ 的光滑误差，分片常数延拓在粗层上的能量约为光滑插值的 2 倍（$\frac12|2k|^2$ 对 $|k|^2$），粗层校正只消去约一半。这是无光滑聚合 W-cycle 层数依赖的常见来源（文献待核），与 (C) 中 $\rho_W$ 的增长方向一致，但不构成证明。∎

**数值核验**（`scripts/T8/t8_wcycle_scaling.py`，`scripts/T8/t8_twogrid_exact.py` (4)，`scripts/T8/t8_referee_checks.py` (5)），L=8, 16, 32, 64, 128, 256：

| 工况 | $\rho_W$（scaled） | 备注 |
|---|---|---|
| $\xi=10$ | 0.4638, 0.5643, 0.5948, 0.5948, 0.5948, 0.5948 | plain 粗层光滑子：0.5689 → 0.8221 |
| $\xi=100$ | 0.4721, 0.5893, 0.6745, 0.7306, 0.7634, 0.7692 | — |
| $\xi=L$ | 0.4591, 0.5795, 0.6668, 0.7261, 0.7676, 0.7980 | plain：0.5643 → 0.9783 |

临界标度下的两网格因子为 0.3932, 0.4629, 0.4845, 0.4927, 0.4968, 0.4989（L=8–256，L=1024 时为 0.5004），对应 $\kappa_{\rm cyc}$ = 106.6, 352.0, 1324.8, 5177.2, 20466.3（L=8–128）。每个 W-cycle 的工作量为 14.4–21.6 次细层 matvec（规范标量实现，`scripts/T8/t8_wcycle_scaling.py`）；若再计入停机检验的残差与向量运算，则为 20.3–22.7（`scripts/T8/t8_xi100_krylov.py`，L≥32）。v1.1 Table 4 均匀 π 的 $\rho_W$（0.447/0.540/0.625/0.564）与理想层级（0.4638/0.5643/0.5948/0.5948）相差至多约 0.03，但 L=32 处不单调。聚合恒等式对 M=4/6/8/16/32 精确成立（差为 0），理想层级粗算子与 $\delta+2^{-z}\Delta/\sqrt2\otimes I_2$ 的谱差 $\le1.9\times10^{-14}$（L=32、64，全部各层）。

**对 v2.0 的修改建议**：v2.0 §6 第一条的"恢复尺度无关 W-cycle 加速"改为："两网格因子对 L 与 $0<\delta\le4.31$ 一致满足 $\rho_{\rm TG}\le0.501$（定理）；在固定关联长度 $\xi=\delta^{-1/2}$ 下，理想层级的 W-cycle 因子数值上随 L 饱和（$\xi=10$：$\rho_W\to0.595$）。在临界标度 $\xi\sim L$ 下，W-cycle 因子随 L 增大（L=8→256：0.46→0.80），此时的收缩率比随 $L^2$ 增长，只反映裸迭代的退化。"

**命题 8.13（ξ = 100 的工作量比较）**【数值支持，未证明】 设均匀 π-flux，$\delta=10^{-4}$，b 随机，$x_0=0$，停机条件 $\|r\|/\|b\|\le10^{-8}$，不计 setup（P 取自精确基态空间）。比较四种求解器：神谕 Chebyshev（使用精确谱区间 $[\delta,\lambda_{\max}]$）、无预条件 CG、独立 W-cycle（W-stat）、以一个 W-cycle 为预条件的 CG（W-PCG）。结论如下：

(i) "相对神谕 Chebyshev 的 4.00× FLOPs"缺少 L、记账规则与粗层光滑子，是未定陈述。在本章测试的配置中（三种记账、scaled 粗层光滑子），只有规范（结构化稀疏）记账、L=32 给出接近 4 的值（4.11×），且随 L 下降（L=256 时为 2.69×）；在通用稠密块记账下，该比值为 0.62–0.97×（均匀）或 1.38–2.15×（搅乱）。其他光滑子或实现会给出其他值（V5 审计用 Jacobi-0.5 粗层光滑得到均匀 0.73–1.45×、搅乱 1.6–3.1×）。

(ii) 神谕 Chebyshev 是弱基线：它只用到 $[\delta,\lambda_{\max}]$（$\kappa(A)=56570$），无法利用孤立的 $2d_h$ 重基态簇。不使用任何谱信息的 CG 比它快 2.6–20 倍，并且快于独立 W-cycle：规范记账下到 $L=128$ 为止（L=256 时两者持平，CG/W-stat=1.02），通用记账下直到 L=256。

(iii) 多重网格要明显优于 CG，须作为 CG 的预条件子：W-PCG 优于 CG 的范围是规范记账下 $L\ge128$、通用搅乱记账下 $L\ge256$；通用均匀记账下直到 L=256 都不优于 CG。

(iv) "1.41× 挂钟"无法由数学核对。

**证明.** (i)–(iii) 是在给定记账规则下的计数；迭代数是实测值。(ii) 的机理是标准的 Krylov 理论：CG 的迭代数受 $\sqrt{\kappa_{\rm eff}}$ 控制，其中 $\kappa_{\rm eff}=\lambda_{\max}/\lambda_{2d_h+1}$，对 L=32/64/128/256 分别为 208/820/3138/10757；Chebyshev 的迭代数则受 $\sqrt{\kappa(A)}$ 控制。由于 $\lambda_{2d_h+1}-\delta=\Delta_g=\Theta(L^{-2})$（定理 8.14），CG 的优势随 L 减小。三种记账给出相同的迭代数（注 8.8），只有每次迭代的代价不同。∎

**数值核验**（`scripts/T8/t8_xi100_krylov.py`）。迭代数（括号内为规范记账下的细层 matvec 当量）：

| L | $\rho_W$ | Cheb-oracle | CG | W-stat | W-PCG |
|---|---|---|---|---|---|
| 32 | 0.6745 | 2250 (3422) | 77 (169) | 41 (832) | 14 (299) |
| 64 | 0.7306 | 2240 (3406) | 154 (339) | 49 (1034) | 16 (355) |
| 128 | 0.7634 | 2240 (3406) | 303 (666) | 57 (1226) | 17 (384) |
| 256 | 0.7692 | 2230 (3391) | 585 (1287) | 58 (1259) | 18 (410) |

工作量比（L=32/64/128/256）：

| 比值 | 规范记账 | 通用记账（均匀） | 通用记账（搅乱） |
|---|---|---|---|
| Cheb / W-stat | 4.11/3.29/2.78/2.69 | 0.97/0.77/0.64/0.62 | 2.15/1.71/1.43/1.38 |
| CG / W-stat | 0.20/0.33/0.54/1.02 | 0.05/0.08/0.13/0.23 | 0.09/0.14/0.23/0.43 |
| CG / W-PCG | 0.57/0.95/1.74/3.14 | 0.14/0.23/0.42/0.75 | 0.25/0.42/0.75/1.36 |

在临界标度 $\delta=L^{-2}$ 下，规范记账的 Cheb/W-stat 为 1.29/2.06/3.49/5.80。

**对 v2.0 的修改建议**：v2.0 §6 第一条的"强临界慢化 $\xi=100$ 反超神谕 Chebyshev `4.00×` FLOPs 与 `1.41×` 真实 CPU 挂钟"改为（v2.0 未给出 L、记账与粗层光滑子，以下采用本章可复现的读法）："在 $\xi=\delta^{-1/2}=100$、L=32、不计 setup 时，独立 W-cycle 相对神谕 Chebyshev 的 flop 比为 4.1×（规范稀疏记账；通用稠密块记账为 0.97×（均匀）与 2.15×（搅乱）），并随 L 下降。无预条件 CG 在 $L\le128$ 时已快于独立 W-cycle；W-cycle 预条件 CG 在 $L\ge128$ 时优于 CG（规范记账，L=256 时为 3.1×）。挂钟比依赖实现，须注明硬件、L 与代码版本。"v2.0 §10.1 `exp_agmg_timing` 行作同样修改。

**状态说明**：迭代数与工作量都是实测值；v2.0 的 4.00× 在一种读法下可复现，但缺少定义，见命题 8.23。需要更正的是"反超神谕 Chebyshev"所隐含的优越性：不用谱信息的 CG 更快

### 8.5 H36：修正的热启动（warm-start）定理

**定理 8.14（漂移后基态子空间的刷新代价）**【已证明】 设 $K_0,K_1$ 是对称矩阵（漂移前后的协变 Laplacian），$A_j:=K_j+(\delta-\lambda_1(K_j))I$ 是平移到 $\lambda_{\min}=\delta$ 的算子。平移不改变本征向量，所以下面的子空间对 $K_j$ 与 $A_j$ 相同。令 $k:=2d_h$，$V_j$ 为 $K_j$ 最低 k 个本征向量张成的子空间，$\Delta_g:=\lambda_{k+1}(K_0)-\lambda_k(K_0)$，$\varepsilon_K:=\|K_1-K_0\|_2$。

(i)（Davis–Kahan + Weyl）若 $\varepsilon_K<\Delta_g/2$，则
$$\|\sin\Theta(V_0,V_1)\|\le\frac{\|(K_1-K_0)V_0\|}{\lambda_{k+1}(K_1)-\lambda_k(K_0)}\le\frac{\varepsilon_K}{\Delta_g-\varepsilon_K}<1 .$$
对平移后的 $A_j$ 有同样形式的界（$\varepsilon_K$ 换成 $\varepsilon_A:=\|A_1-A_0\|_2\le2\varepsilon_K$），但它更弱。

(ii) 设连杆漂移为 $U_e\mapsto U_e\exp(\epsilon X_e)$，$\|X_e\|_2\le1$，则 $\varepsilon_K\le4\max_e\|\Delta U_e\|_2\le4\epsilon$（块 Schur 检验）。对均匀 π-flux 有闭式
$$\Delta_g(L)=2\sqrt2-2\sqrt{1+\cos^2(2\pi/L)}=\frac{2\sqrt2\pi^2}{L^2}\big(1+O(L^{-2})\big).$$
所以 $\max_e\|\Delta U_e\|<\Delta_g/8\approx3.49/L^2$ 是 (i) 的假设的一个充分条件：由此得到保证的漂移幅度必须按 $L^{-2}$ 缩小。

(iii)（刷新）作子空间迭代 $X\leftarrow{\rm orth}(p_m(A_1)X)$，$p_m$ 是区间 $[a,\lambda_{\max}]$ 上的 m 阶 Chebyshev 多项式，$\lambda_k(A_1)<a<\lambda_{\max}$（下面的 γ 对任何在 $\lambda\le\lambda_k$ 上非零的多项式都有定义；神谕区间取 $a=\lambda_{k+1}$，v1.1 的固定区间取 $a=0.12$）。记 W 为 $V_1$ 的正交基，若 $W^TX_0$ 可逆，则 $\tan\Theta(X_j,V_1)\le\gamma^j\tan\Theta(X_0,V_1)$，其中 $\gamma=\max_{\lambda\in\sigma(A_1),\,\lambda\ge\lambda_{k+1}}|p_m(\lambda)|\big/\min_{\lambda\in\sigma(A_1),\,\lambda\le\lambda_k}|p_m(\lambda)|$。

- 若区间与谱隙匹配（神谕区间 $a=\lambda_{k+1}(A_1)$），则 $\gamma\le1/T_m(1+2\zeta)$，$\zeta=\frac{\lambda_{k+1}-\lambda_k}{\lambda_{\max}-\lambda_{k+1}}$，$\ln(1/\gamma)\ge m\,{\rm arccosh}(1+2\zeta)-\ln2\approx2m\sqrt\zeta=\Theta(m/L)$。要让"每个数量级所需扫描数"与 L 无关，必须取 $m=\Theta(L)$。
- 若区间固定为 $[0.12,\lambda_{\max}]$（v1.1 Table 11），则当 $\lambda_{k+1}<0.12$（$L\ge16$）时 $\gamma_{\rm fixed}=T_m(y_{k+1})/T_m(y_k)$，其中 $y=\frac{\lambda_{\max}+0.12-2\lambda}{\lambda_{\max}-0.12}$。对固定的 m 且 $L\to\infty$，$1-\gamma_{\rm fixed}=\Theta(m\Delta_g)=\Theta(m/L^2)$；这要求 $m\vartheta\gtrsim1$，其中 $\vartheta={\rm arccosh}\,y_{k+1}\approx0.28$（即 $m\gtrsim4$），m 很小时为 $\Theta(m^2\Delta_g)$。

(iv)（热启动对比冷启动）由 (iii)，达到 $\tan\Theta\le\tau$ 所需的扫描数至多为 $j(\tau)=\lceil\ln(\tan\Theta_0/\tau)/\ln(1/\gamma)\rceil$。热启动（$X_0=V_0$）只是把 $\tan\Theta_0$ 换成 $\tan\Theta(V_0,V_1)\le s/\sqrt{1-s^2}$，$s=\varepsilon_K/(\Delta_g-\varepsilon_K)$。因此 $j_{\rm cold}/j_{\rm warm}\approx\ln(\tan\Theta_{\rm cold}/\tau)/\ln(\tan\Theta_{\rm warm}/\tau)$ 是由漂移/隙比、$\tau$ 与初值共同决定的对数比；热启动不改变 $\gamma$。

**证明.** (i) 用 Davis–Kahan sinΘ 定理（Davis & Kahan 1970，SIAM J. Numer. Anal. 7:1–46）的单侧形式。$K_0$ 在 $V_0$ 上的本征值 $\le\lambda_k(K_0)$；$K_1$ 在 $V_1^\perp$ 上的本征值 $\ge\lambda_{k+1}(K_1)\ge\lambda_{k+1}(K_0)-\varepsilon_K$（Weyl），故分离度 $\ge\Delta_g-\varepsilon_K>0$。残差为 $K_1V_0-V_0(V_0^TK_0V_0)=(K_1-K_0)V_0$。对 $A_j$：$A_1-A_0=K_1-K_0-(\lambda_1(K_1)-\lambda_1(K_0))I$，且 $|\lambda_1(K_1)-\lambda_1(K_0)|\le\varepsilon_K$（Weyl），故 $\varepsilon_A\le2\varepsilon_K$。

(ii) $\Delta K$ 的每个块行、块列至多有 4 个非零块，每块的范数 $\le\max_e\|\Delta U_e\|$，由 Schur 检验得 $\|\Delta K\|\le4\max_e\|\Delta U_e\|$；又 $\|\exp(\epsilon X)-I\|=2\sin(\epsilon\|X\|/2)\le\epsilon$。隙的闭式来自色散关系：最低簇对应 hopping 本征值 $2\sqrt2$，下一能级对应 $2\sqrt{1+\cos^2(2\pi/L)}$（在某一方向上离开能谷一步）。

(iii) 写 $A_1=W\Lambda_lW^T+W_\perp\Lambda_hW_\perp^T$。对满列秩且 $W^TY$ 可逆的 Y，有 $\tan\Theta(Y,W)=\|(W_\perp^TY)(W^TY)^{-1}\|$：此式与 Y 的基无关；若 $Y$ 列正交且 $W^TY=U\cos\Theta\,V^T$，则 $W_\perp^TY=Q\sin\Theta\,V^T$（Q 列正交），故 $(W_\perp^TY)(W^TY)^{-1}=Q\tan\Theta\,U^T$。由于 $W^Tp(A_1)X=p(\Lambda_l)W^TX$、$W_\perp^Tp(A_1)X=p(\Lambda_h)W_\perp^TX$，
$$\tan\Theta(p(A_1)X,W)=\big\|p(\Lambda_h)\,(W_\perp^TX)(W^TX)^{-1}\,p(\Lambda_l)^{-1}\big\|\le\gamma\,\tan\Theta(X,W).$$
正交化不改变张成的子空间，归纳即得。两种 γ 的估计来自 Chebyshev 多项式的性质：$|T_m(y)|\le1$（$|y|\le1$），$T_m(\cosh\vartheta)=\cosh(m\vartheta)\ge\frac12e^{m\vartheta}$，且 $T_m$ 在 $y\ge1$ 上递增。固定区间时，$[\lambda_{k+1},0.12]$ 上的最大值在 $\lambda_{k+1}$ 处取得，$[0.12,\lambda_{\max}]$ 上 $|T_m|\le1$；再对 $y_k-y_{k+1}=2\Delta_g/(\lambda_{\max}-0.12)$ 作一阶展开，并用 $T_m'/T_m=m\tanh(m\vartheta)/\sinh\vartheta$：$m\vartheta\gtrsim1$ 时它为 $\Theta(m)$，$m\vartheta\ll1$ 时为 $\Theta(m^2)$。

(iv) 是 (iii) 的直接推论。∎

**数值核验**（`scripts/T8/t8_warmstart.py`，$d_h=4$，$\delta=0.01$；`scripts/T8/t8_referee_checks.py` (2)(3)）：
- (A) 谱隙。$\Delta_gL^2$ 在 L=8/16/32/64/128 时为 24.2520/27.0136/27.6909/27.8594/27.9014（极限 27.9155）；Lanczos 结果与闭式一致到 8 位。(ii) 的充分条件 $\max\|\Delta U_e\|<\Delta_g/8$ 给出的上限为 $4.74\times10^{-2}$（L=8）、$2.28\times10^{-2}$（L=12）、$1.32\times10^{-2}$（L=16）、$3.38\times10^{-3}$（L=32）、$8.50\times10^{-4}$（L=64），即 $(3.0$–$3.49)/L^2$；若对平移后的 $A_j$ 应用 Davis–Kahan，上限再减半（`scripts/T8/t8_warmstart.py` 打印的 $2.37\times10^{-2}$、$1.14\times10^{-2}$、$6.60\times10^{-3}$、$1.69\times10^{-3}$、$4.25\times10^{-4}$（L=8/12/16/32/64）即这一版本）。v1.1 的 L=12 测试取 $\epsilon_U\approx0.04$，两种版本都不满足（H36）。
- (B) DK 检验。A-形式（`scripts/T8/t8_warmstart.py`）：L=12、$\epsilon=0.04$ 时 $\varepsilon_A=0.1174$，先验界 1.798（无信息），后验界 0.3768，实测 $\sin\Theta=0.0765$；L=64、$\epsilon=0.002$ 时先验界 5.608，后验界 0.4473，实测 0.0166；全部 12 组的实测 $\sin\Theta/(\epsilon L)=0.130$–$0.194$。K-形式（`scripts/T8/t8_referee_checks.py` (2)；L=8/12/16，随机、相干、交错三类漂移，$\epsilon=0.002/0.01/0.04$）：$\varepsilon_K/(4\max\|\Delta U\|)=0.69$–$0.72$，先验界在适用的 24 组中都成立（其余 3 组 $\varepsilon_K\ge\Delta_g$，界不适用）；对把基态空间转向第 $k+1$ 个本征向量的秩二扰动 $E=e(wg^T+gw^T)$，$\sin\Theta$ 与界之比在 $e=10^{-4}\Delta_g$ 时为 0.9999，所以 (i) 的常数不能改进。
- (iii) 的 tanΘ 不等式：3000 个随机 SPD 矩阵、随机多项式与 Chebyshev 滤波上，$\max\tan\Theta(pX)/(\gamma\tan\Theta(X))=0.983$；取极值 X 时等号成立（比值 1.000000000000）。
- (C) 刷新扫描数（到 $\tan\Theta\le10^{-3}$，冷启动 / 热启动，$m=36$）：

| L | 漂移 $\epsilon$ | 固定滤波区间 | 神谕滤波区间 |
|---|---|---|---|
| 64 | 0.002 | 38 / 9（4.22×） | 8 / 2（4.00×） |
| 64 | 0.04 | 57 / 41（1.39×） | 12 / 6（2.00×） |
| 32 | 0.002 | 9 / 2（4.50×） | 3 / 1（3.00×） |
| 32 | 0.04 | 9 / 5（1.80×） | 4 / 2（2.00×） |

- (D) 无漂移时的速率。固定区间、m=36 时，每个数量级所需扫描数为 0.3/1.7/7.3/29.5/118.3（L=16/32/64/128/256），对应 $\gamma_{\rm fixed}=0.7295$（L=64）和 $0.9807$（L=256）。神谕区间下 $m_{\min}$（使 $\ln(1/\gamma)\ge1$）为 7/13/25/49/98，即 0.38–0.44 L。

**注（随机漂移的数值观察，未证明）** 对逐链独立的随机漂移，实测 $\sin\Theta\approx(0.13\text{–}0.19)\,\epsilon L$，远小于最坏情形 DK 界的 $\epsilon/\Delta_g\propto\epsilon L^2$。一个二阶微扰的启发式解释是：$\sin^2\Theta\approx\sum_q|\langle q|\Delta A|g\rangle|^2/(\lambda_q-\delta)^2\sim\epsilon^2L^{-2}\sum_qL^4/|q|^4\sim\epsilon^2L^2$。

**注（"修复 L=64 停滞"的两种读法）** v2.0 §10.1 没有定义"停滞"。(a) 若指 L=64 冷启动刷新所需的扫描数过多（v1.1 Remark 4.7：冷启动需要 $\lambda_{\rm lo}=0.016$ 与 O(L) 阶滤波），则由 (iv)，当热启动角 $\tan\Theta(V_0,V_1)$ 接近容差时热启动确能减少扫描数：(C) 中固定区间 L=64 的扫描数从 38 降到 9（$\epsilon=0.002$），但 $\epsilon=0.04$ 时只从 57 降到 41。(b) 若指每次扫描的收缩率随 L 退化，则热启动不能修复：$\gamma$ 与初值无关，只有 $m=\Theta(L)$ 阶或与谱隙匹配的滤波才能使速率与 L 无关（(iii)）。哪一种读法成立，须由作者给出定义、漂移幅度与容差。

**对 v2.0 的修改建议**：
- v2.0 §6 第一条的"漂移热启动刷新快 `3.6×–12.2×` 并保持漂移后 `ρ_W = 0.4636`"改为："漂移后基态子空间的刷新代价由定理 8.14 刻画：热启动只缩短初始误差，冷/热扫描数之比是由漂移/隙比与容差决定的对数比（L=64 时实测 1.4–4.2×），不改变每次扫描的收缩率。Davis–Kahan 保证的一个充分条件是逐链漂移 $<\Delta_g/8\approx3.5/L^2$。"
- v2.0 §10.1 `exp_agmg_timing` 行的"并修复 `L=64` 停滞"须先定义"停滞"，并按上注的读法 (a) 或 (b) 改写；在读法 (b) 下应删除，代之以"固定滤波区间下的速率由 $\Delta_g=\Theta(L^{-2})$ 决定，只有 Chebyshev 阶数 $m=\Theta(L)$ 或与谱隙匹配的滤波区间才能消除这一退化"。
- v1.1 Thm 6.14 / C.12 的"$k_{\rm warm}=O(\ln(\varepsilon_U/(\Delta_{\rm gap}\varepsilon_{\rm tol})))$，与体积 $L^2$ 无关"改为定理 8.14 的 (i)–(iv)：$\Delta_{\rm gap}=\Theta(L^{-2})$，DK 假设要求漂移 $\lesssim L^{-2}$，而 $\gamma$ 只有在 $m=\Theta(L)$ 时才与 L 无关。

**状态说明**：被更正的是 v1.1 Thm 6.14(3)/C.12 的体积无关表述；v2.0 的 3.6×–12.2×、$\rho_W=0.4636$ 与"修复停滞"缺少定义，见命题 8.23

### 8.6 平坦丛上体积匹配 RG 的 Fiedler 值

**定义 8.15（体积匹配 pyramid 算子）** 设 $b_{\rm rg}=2$ 的 pyramid 建在 $L\times L$ 基底上，$L=2^Z$，层 $z=0,\dots,Z$（顶点为第 Z 层的 $1\times1$ 节点；Z 是 v2.0 §2.1 的顶层指标，共 $Z+1$ 层）。
- 第 z 层的水平最近邻边权为 $4^zw_0$（自由或周期边界）；
- 竖直边连接子节点（第 z 层）与父节点，每个子节点的边权为 $\eta4^zw_0=w_\perp(z_P)/4$（取 $w_\perp(z)=\eta4^zw_0$）。这与 v2.0 §3.1 第 3 条 slot-0 项以及 v1.1 C.11 的约定 $V_{z_c}\eta_\perp w_0$ 一致；若把 v1.1 (3.16) 按子层 $w_\perp(z_c)/4$ 解读，则相差因子 4，只影响常数；
- 节点质量 $m(z)=4^z\tau_0^2e^{2\alpha z}$（v2.0 §2.2，$\alpha=\alpha_\tau$）。

$\lambda_2$ 定义为 $Ku=\lambda Mu$ 的最小非零本征值。平坦（纯规范、平凡和乐）丛在平凡化后等价于 d 份这一标量问题。记 $c_0:=\eta w_0/\tau_0^2$，$S(\alpha,Z):=\sum_{j=1}^{Z}j\,e^{2\alpha(Z-j)}$。

**定理 8.16（Fiedler 值的三分律）**【v2.0 原陈述有误，已更正】 对自由或周期基底：

(o) 对任意 $\alpha$，$\lambda_2\ge c_0/S(\alpha,Z)$。

(i) $\alpha=0$（例如 v1.1 的快头 $\alpha_\tau=\alpha_\gamma=0$）：$\dfrac{2c_0}{Z(Z+1)}\le\lambda_2\le2c_0\big(1-\cos\tfrac{\pi}{Z+1}\big)\le\dfrac{\pi^2c_0}{(Z+1)^2}$，所以 $\lambda_2=\Theta(1/\log^2L)$；并且 $\lambda_{\max}(M^{-1}K)\le2(4+2\eta)w_0/\tau_0^2$。

(ii) $\alpha>0$（分层质量头）：记 $q:=e^{-2\alpha Z}=L^{-2\alpha/\ln2}$，则 $c_0e^{2\alpha}(1-e^{-2\alpha})^2q\le\lambda_2\le c_0\,q\,(e^{2\alpha}-q)/(1-q)$，所以 $\lambda_2=\Theta_\alpha(L^{-2\alpha/\ln2})$，按幂律衰减。

(iii) $\alpha<0$：$c_0(1-e^{-2|\alpha|})/Z\le\lambda_2\le c_0/Z+c_b\,(w_0/\tau_0^2)/Z^2$，其中 $c_b=24$（自由）或 48（周期），所以 $\lambda_2=\Theta(1/\log L)$；但 $\lambda_{\max}(M^{-1}K)$ 按 $e^{2|\alpha|Z}=L^{2|\alpha|/\ln2}$ 增长。$M=I$ 是 $\alpha=-\ln2$、$\tau_0=1$ 的特例：$\lambda_2=\Theta(1/\log L)$，$\lambda_{\max}=\Theta(L^2)$，条件数为 $\Theta(L^2\log L)$。

本定理按质量指数 $\alpha=\alpha_\tau$ 分类（$\lambda_2(M^{-1}K)$ 只依赖刚度与质量，与阻尼无关）；v2.0 §3.2 则按质量归一化阻尼 $\tilde\gamma(z)=\gamma(z)/m(z)=(\gamma_0/\tau_0^2)e^{-(\alpha_\gamma+2\alpha_\tau)z}$ 划分快头（均质 $\tilde\gamma$，即 $\alpha_\gamma+2\alpha_\tau=0$）与慢头（分层 $\tilde\gamma(z)$），这一判据不决定 $\alpha_\tau$，所以 v2.0 意义下的快头只在 $\alpha_\tau=\alpha_\gamma=0$ 时适用 (i)，$\alpha_\tau>0$、$\alpha_\gamma=-2\alpha_\tau$ 的快头适用 (ii)，而 $\alpha_\tau=0$、$\alpha_\gamma\ne0$ 的慢头适用 (i)；$\alpha_\tau<0$ 的头无论快慢都适用 (iii)。

**证明.** (o) 水平边只增加能量，所以只需考虑竖直四叉树。对满足 $\sum m_iu_i=0$ 的 u，有 $\sum m_iu_i^2=\min_c\sum m_i(u_i-c)^2\le\sum m_i(u_i-u_{\rm apex})^2$。沿第 k 层节点 i 到顶点的路径（共 $Z-k$ 条边）用 Cauchy–Schwarz 不等式，得到 $(u_i-u_{\rm apex})^2\le(Z-k)\sum_{e\in\gamma_i}(\Delta_eu)^2$。交换求和次序：对子节点在第 $z_e$ 层的边 e，其下子树的加权和为 $\sum_{i\in T}m_i(Z-k_i)=4^{z_e}\tau_0^2\sum_{k=0}^{z_e}(Z-k)e^{2\alpha k}$。除以 $w_e=\eta4^{z_e}w_0$ 并取 $z_e\le Z-1$，得 $\sum m_iu_i^2\le(S/c_0)\,u^TKu$。

(i) 下界即 (o) 在 $S=Z(Z+1)/2$ 时的情形。对每层常值的向量，水平边不起作用；每个第 z 层节点向上与向下的竖直总权都是 $\eta4^zw_0$。除以 $m(z)=4^z\tau_0^2$ 后，问题化为 $Z+1$ 个节点、带 Neumann 端点的单位权路径，所以 $\cos(\pi(z+\frac12)/(Z+1))$ 是本征值为 $2c_0(1-\cos\frac{\pi}{Z+1})$ 的精确本征向量，且与常数 M-正交。$\lambda_{\max}$ 的界来自 Gershgorin。

(ii) 下界：$S\le e^{2\alpha Z}\sum_{j\ge1}je^{-2\alpha j}=e^{2\alpha Z}e^{-2\alpha}/(1-e^{-2\alpha})^2$。上界：取试探函数 $u=e_{\rm apex}-\frac{m_{\rm apex}}{M_{\rm tot}}\mathbf 1$，其能量为 $\eta4^{Z}w_0$，质量为 $m_{\rm apex}(1-m_{\rm apex}/M_{\rm tot})$，Rayleigh 商化简即得。

(iii) 下界：$S\le Z/(1-e^{-2|\alpha|})$。上界：取半分试探函数 $u=s(x)(1-\frac{z}{Z})$，$s=\pm1$ 分别对应基底左右两半。竖直能量为 $\eta L^2w_0/Z$；跨中线的水平能量 $\le4Lw_0\sum_k L2^{-k}k^2/Z^2=24L^2w_0/Z^2$（周期基底有两条跨线，加倍）；质量 $\ge L^2\tau_0^2$（第 0 层）。$\lambda_{\max}$ 的上界由 Gershgorin 行和 $\propto e^{-2\alpha z}$ 在 $z=Z$ 附近取得；下界取 $e_{\rm apex}$ 的 Rayleigh 商 $c_0e^{2|\alpha|Z}$，两者同阶。∎

**数值核验**（`scripts/T8/t8_pyramid_fiedler.py`，$w_0=\tau_0=1$）：
- (A) $\alpha=0$，$\eta=0.5$，自由基底。$\lambda_2(Z+1)^2$ 在 L=8/16/32/64/128/256 时为 4.686/4.775/4.198/3.500/3.035/2.715。L=8、16 时 $\lambda_2$ 等于深度模，即 $0.2928932188=1-\cos\frac\pi4$ 与 $0.1909830056=1-\cos\frac\pi5$，与 v1.1 Thm 6.13 报告的 0.29289/0.19098 一致。L=32 时 $\lambda_2=0.1166216087$、$\lambda_{\max}=8.9787$，与 v1.1 报告的 2D $32\times32$ 值（0.1166、8.979）一致，说明约定相同。对全部 $\eta\in\{0.25,0.5,1,2\}$ 与两种基底，$\min\lambda_2/\text{下界}=1.9231$，$\min\text{上界}/\lambda_2=1.0000$；$\lambda_{\max}$ 均满足 Gershgorin 界 $2(4+2\eta)$（$\eta=0.5$：最大 9.062，界 10；$\eta=2$：最大 12.885，界 16）。
- (B) $\alpha>0$。$\alpha=0.5$ 时 $\lambda_2L^{2\alpha/\ln2}$ 为 1.193→1.092（L=8→256），局部斜率 −1.446，预测值 −1.443。$\alpha=0.1$ 时斜率为 −0.578，预测值 −0.289：$\alpha Z\lesssim1$ 时仍处在 $1/\log^2L$ 的预渐近区。$\alpha<0$ 时，$\alpha=-0.25$ 的 $\lambda_2Z$ 从 1.37 降到 0.43，与下界 $\eta(1-e^{-0.5})=0.197$ 相容。所有情形都满足上下界（ok=True）。
- (C) $M=I$。自由基底 L=256 时 $\lambda_2=0.075765$，$\lambda_{\max}=82162.1=1.2537L^2$，条件数 $1.084\times10^6$。

**对 v2.0 的修改建议**：v2.0 §6 第一条的"平坦丛上体积匹配 RG 给出 $\lambda_2=\Theta(1/\log^2L)$"改为："平坦丛上，质量指数 $\alpha_\tau=0$ 的头（例如 v1.1 的快头 $\alpha_\tau=\alpha_\gamma=0$）的体积匹配 RG 满足 $2c_0/(Z(Z+1))\le\lambda_2\le2c_0(1-\cos\frac{\pi}{Z+1})$（$c_0=\eta w_0/\tau_0^2$，$Z=\log_2L$ 为 §2.1 的顶层指标），即 $\lambda_2=\Theta(1/\log^2L)$，且 $\lambda_{\max}=O(1)$；$\alpha_\tau>0$ 的分层质量头（v2.0 §2.2 的 $m(z)=4^z\tau_0^2e^{2\alpha_\tau z}$）满足 $\lambda_2=\Theta(L^{-2\alpha_\tau/\ln2})$；若阻尼矩阵与 M 成比例（v2.0 §2.2 中即 $\alpha_\gamma=-2\alpha_\tau$）并按 $2\sqrt{\lambda_2}$ 调谐，二阶流的弛豫时间为 $\Theta(L^{\alpha_\tau/\ln2})$，阻尼固定时为 $\Theta(L^{2\alpha_\tau/\ln2})$；无质量加权（$M=I$）时 $\lambda_2=\Theta(1/\log L)$，但 $\lambda_{\max}=\Theta(L^2)$。这里按质量指数 $\alpha_\tau$ 分类，与 §3.2 按 $\tilde\gamma=\gamma/m$ 是否均质划分的快/慢头不同：均质 $\tilde\gamma$ 只要求 $\alpha_\gamma+2\alpha_\tau=0$，不要求 $\alpha_\tau=0$。"

**状态说明**：定理本身的证明是完整的；被更正的是 v2.0 §6 第一条缺少 $\alpha_\tau=0$ 假设的 $\Theta(1/\log^2L)$ 表述

**注 8.17**【已证明】 (1) v1.1 C.11 的下界常数 $\eta w_0/(2\tau_0^2Z_{\rm v1.1}^2)$（v1.1 的 $Z_{\rm v1.1}=\log_2L+1$ 是层数，即本章的 $Z+1$）正确但偏松；(o) 的界是它的 $4(Z+1)/Z$ 倍（$L\to\infty$ 时趋于 4）。(2) 当 L 较大时，自由基底的 Fiedler 向量是"水平"模（深度分量为 0），$\lambda_2(Z+1)^2$ 缓慢下降；把它看作顶端 Dirichlet 的四分之一波模，可猜测极限为 $\eta\pi^2/4$（$\eta=0.5$ 时为 1.2337）。这只是数值观察，未证明，但不影响定理 8.16 的 $\Theta$ 结论。(3) $T_{\rm eq}=\Theta(\log L)$ 还要求阻尼按 $\gamma_0/\tau_0^2\simeq2\sqrt{\lambda_2}$ 调谐；若 $\gamma_0$ 固定，则 $T_{\rm eq}=\Theta(\log^2L)$（reader notes H 对 Thm 6.13 的意见 (ii)）。(4) 由 (ii)，$\alpha_\tau=\ln2$（$m(z)\propto16^z$）时 $\lambda_2=\Theta(L^{-2})$，与单层平坦格同阶：$\eta=0.5$ 时 $\lambda_2L^2=1.879/1.848/1.840/1.838/1.837$（L=8–128，都在 (ii) 的上下界内），而 $L\times L$ 平坦格为 $2(1-\cos\frac\pi L)L^2\approx9.87$（`scripts/T8/t8_referee_checks.py` (6)）。在 v2.0 的 $w\propto4^z$ 参数化下，这正是使各层物质方程系数一致的质量标度（命题 8.22(iii)），所以在该参数化中，层间一致与 pyramid 的谱加速不能兼得。

**状态说明**：第 (2) 条的极限 $\eta\pi^2/4$ 除外：那只是数值观察下的猜测，未证明；第 (4) 条的数字为数值核验

**命题 8.18（混合胞腔保持 Θ(1/log²L)）**【已证明】 在定义 8.15（$\alpha=0$）的基础上，为每个父节点 P（$z_P\ge1$）加入 slot-1 变量 $y_P$。其质量为 $\mu_P=s_\mu4^{z_P}\tau_0^2$，胞腔能量为 $\frac12a_P\|y_P-(Bx)_P\|^2$（取 $c=1$，与 v2.0 的 $\frac{c^2}2w_\perp(z_P)\|\cdot\|^2$ 一致；总能量为 $\frac12u^TKu$），其中 $(Bx)_P=\frac14\sum_{c\in{\rm ch}(P)}\epsilon_cx_c$，$\epsilon_c=\pm1$，$\sum_c\epsilon_c=0$，$a_P=w_\perp(z_P)=\eta4^{z_P}w_0$（v2.0 §3.1 第 3 条 comp/sig 形式）。另外可选同层 slot-1 水平边 $K_{1h}\succeq0$。记 $\ell_0$ 为 slot-0 pyramid 的 $\lambda_2$，$\rho:=\max_P\mu_P/(4w_c(P))$（$w_c(P)$ 为 P 的每个子节点的竖直边权），$\nu_1:=\max_P\mu_P/a_P$；在体积匹配下 $\rho=\nu_1=s_\mu\tau_0^2/(\eta w_0)$。则：
(a) 平坦场 $(\mathbf 1,0)$ 是唯一零模；
(b) 深度模 $(x_{\rm depth},0)$ 仍是本征值为 $2c_0(1-\cos\frac{\pi}{Z+1})$ 的精确本征向量；
(c) $\min\Big(\dfrac{\ell_0}{1+2\rho\,\ell_0},\dfrac{1}{2\nu_1}\Big)\le\lambda_2^{\rm hyb}\le2c_0\big(1-\cos\tfrac{\pi}{Z+1}\big)$。
(d) $\lambda_{\max}(M^{-1}K)\le\max\big((8+6\eta)\,w_0/\tau_0^2,\ (2\eta+8h)\,w_0/(s_\mu\tau_0^2)\big)$，其中 h=1 表示有权为 $4^{z_P}w_0$ 的 slot-1 水平边，h=0 表示没有。
因此 $\lambda_2^{\rm hyb}=\Theta(1/\log^2L)$，且 $\lambda_{\max}=O(1)$。`mem` 扇区（方案 5A）的 slot-1 是代数从属的（v2.0：$y=B\Psi(x)$），没有质量，也没有独立能量；在 $\Psi_{R_z}$ 的线性工作区内线性化后 $y=Bx$，所以线性化算子的 $\lambda_2=\ell_0$。饱和区不在本命题范围内。

**证明.** 全刚度矩阵为 $K=\begin{pmatrix}K_0+B^TAB&-B^TA\\-AB&A+K_{1h}\end{pmatrix}$，$M={\rm diag}(M_0,M_1)$。(a)(b) 由 $B\mathbf 1=0$（因为 $\sum\epsilon_c=0$）以及对层常值 x 有 $Bx=0$ 得到。(c) 的上界来自 (b)。下界：约束只有 $\sum m_0x=0$，所以 $x^TM_0x\le x^TK_0x/\ell_0$。由 $\sum_c\epsilon_c=0$ 可写 $(Bx)_P=\frac14\sum_c\epsilon_c(x_c-x_P)$，于是 $\|(Bx)_P\|^2\le\frac14\sum_c\|x_c-x_P\|^2$，从而 $\sum_P\mu_P\|(Bx)_P\|^2\le\rho\,x^TK_0x$。又 $\mu_P\|y_P\|^2\le2\mu_P\|y_P-(Bx)_P\|^2+2\mu_P\|(Bx)_P\|^2$，所以总质量 $\le(1/\ell_0+2\rho)\,x^TK_0x+2\nu_1E_1\le\max(1/\ell_0+2\rho,2\nu_1)\,u^TKu$，其中 $E_1:=\sum_Pa_P\|y_P-(Bx)_P\|^2$，并用了 $u^TKu=x^TK_0x+E_1+y^TK_{1h}y\ge x^TK_0x+E_1$。(d) 用 Gershgorin（质量为对角阵）：slot-0 节点在 pyramid 中的绝对行和至多为 $(8+4\eta)4^zw_0$（定理 8.16(i)），$B^TAB$ 与 $-B^TA$ 再贡献 $a_P/4+a_P/4=2\eta4^zw_0$（P 为其父节点），除以 $4^z\tau_0^2$；slot-1 行的绝对行和为 $2a_P+2(K_{1h})_{PP}\le(2\eta+8h)4^{z_P}w_0$，除以 $\mu_P$。∎

**数值核验**（`scripts/T8/t8_pyramid_hybrid.py`，$\eta=0.5$，$w_0=\tau_0=1$，自由基底）：
- 条纹 $\epsilon$、$s_\mu=1$：$\lambda_2^{\rm hyb}/\ell_0$ 为 1.0000/1.0000/0.9865/0.9939/0.9968/0.9981（L=8–256），$\lambda_2(Z+1)^2=4.686\to2.710$。
- 棋盘 $\epsilon$：$\lambda_2^{\rm hyb}/\ell_0$ 在 L=8–128 都为 1.0000（显示精度内相等）。
- $s_\mu=8$（slot-1 偏重）：$\lambda_2$ 从 0.0517（L=8）变为 0.0429（L=128），比值 $\lambda_2/\ell_0$ 从 0.177 升到 0.905：小 L 时明显低于 $\ell_0$，但随 L 增大趋于 1。这里 $\rho=\nu_1=16$，起作用的是下界的第一分支 $\ell_0/(1+2\rho\ell_0)$（L=8 时为 0.028237）。
- 加水平 slot-1 边后结果几乎不变。
- 全部情形：$\min\lambda_2/\text{下界}=1.1320$，深度模残差 $\le2.9\times10^{-16}$，$|K(\mathbf 1,0)|=0$，$\lambda_{\max}\le9.56$。
- (d)（`scripts/T8/t8_referee_checks.py` (4)）：在 144 种配置（$\eta\in\{0.25,0.5,1,2\}$，$s_\mu\in\{0.25,1,8\}$，两种 ε，有无水平边，L=8/16/32）上都有 $\lambda_{\max}\le$ Gershgorin 行和 $\le$ 解析界。例如 $\eta=0.5$、$s_\mu=1$：$8.984\le10.75\le11$；$\eta=0.5$、$s_\mu=0.25$、有水平边（slot-1 行起主导）：$33.73\le36\le36$。

**对 v2.0 的修改建议**：v2.0 §3.1 第 3 条（混合胞腔）之后加入："在 $\alpha_\tau=0$ 且 slot-1 质量 $\mu_P\propto4^{z_P}$ 时，混合胞腔保持 $\Theta(1/\log^2L)$：$\min\big(\frac{\ell_0}{1+2\rho\ell_0},\frac{1}{2\nu_1}\big)\le\lambda_2^{\rm hyb}\le2c_0(1-\cos\frac{\pi}{Z+1})$（$Z=\log_2L$；$\ell_0$、$\rho$、$\nu_1$、$c_0$ 见命题 8.18），且 $\lambda_{\max}=O(1)$（命题 8.18）。"这补上了 v1.1 Thm 6.13 中"混合胞腔恒等保持 (6.30)"缺失的证明（reader notes H (iii)）。

### 8.7 v1.1 Thm 4.8(2) 的适用范围（V5 附加发现）

**命题 8.19（Thm 4.8(2) 的修正陈述）**【已证明】 v1.1 Thm 4.8(2) 声称，对"平坦、规范搅乱平坦、均匀/搅乱 π-flux、相干畴壁与光滑粗糙 $\sigma_F\lesssim0.3$"这一类，在 $L\le64$ 时有 $\rho_{2G}\approx0.44$–$0.49$、$\rho_W\approx0.54$–$0.69$ 与 66×–143×。在同一类内，v1.1 Table 4 本身给出的是 $\rho_{2G}\in[0.374,0.528]$、$\rho_W\in[0.447,0.761]$、$\kappa_{\rm cyc}\in[48.8,143.6]\times$。越界的行（共 9 行）分为两类。

实质性越界：
- 畴壁 L=32：$\rho_W=0.761$（48.8×）；
- 均匀 π、L=32：$\rho_{2G}=0.528$；
- 均匀与搅乱 π 的 L=8：$\rho_{2G}=0.397$，$\rho_W=0.447$；搅乱平坦的 L=8：$\rho_{2G}=0.374$；
- 平坦行：Table 4 只给出 L=8–64 上的区间 $\rho_{2G}\in(0.377,0.449)$、$\rho_W\in(0.488,0.662)$，其下端越界（把下端归于 L=8 是推断）。

舍入级越界（Thm 4.8(2) 写的是"≈"）：畴壁 L=16 的 $\rho_{2G}=0.436$；均匀 π、L=64 的 $\rho_{2G}=0.439$（搅乱 π 的 L=64 为 0.440，在区间内）；搅乱平坦 L=8 的 $\rho_W=0.535$；粗糙 $\sigma_F=0.25$、L=32 的 $\rho_W=0.692$（65.8×）；π 的 L=8 为 143.6×/143.5×（声称上限 143×）。

此外，对均匀与搅乱 π-flux，理想 2-slot 的精确值在 L=8 时为 $\rho_{\rm TG}=0.3971<0.44$（定理 8.5）。所以 0.44 的下端不仅与有噪声的数据矛盾，也与精确理论矛盾。

**证明.** 逐行读取 Table 4（转录于 reader notes D §3.7），并与定理 8.5 的精确值比较。∎

**数值核验**（`scripts/T8/t8_speedup_defs.py` 末段）：脚本列出 9 行越界（平坦区间行；搅乱平坦 L=8；均匀 π L=8/32/64；搅乱 π L=8；畴壁 L=16/32；粗糙 0.25 L=32）；在所声称的类上实际范围为 "rho_2G 0.374-0.528, rho_W 0.447-0.761, printed speedup 48.8-143.6x"。

**对 v2.0 的修改建议**：v2.0 未重述 Thm 4.8(2)，但 §6 第一条"恢复尺度无关 W-cycle 加速"以它为依据。若 v2.0 的附录保留该定理，应将 (2) 替换为："在 $\delta=0.01$、$\omega=0.14$、$\nu=2$ 下，v1.1 Table 4 的单次运行在上述类中给出 $\rho_{2G}$ 0.37–0.53、$\rho_W$ 0.45–0.76、$\kappa_{\rm cyc}$ 49–144×（未作工作量归一化）。对均匀与搅乱 π-flux，以精确基态空间构造的 2-slot 延拓子的两网格因子精确为 0.3971/0.4489/0.4489/0.4493（L=8/16/32/64），且对一切 L 与 $0<\delta\le\omega^{-1}-2\sqrt2$（$\approx4.31$）不超过 0.500937。畴壁、粗糙与 Haar 情形没有证明，只有单次数值。"

### 8.8 连续极限：B10/B11 的修正规范方程

**定义 8.20（连续能量）** 在 D 维空间中，取 $A_\mu\in so(d)$（实反对称），$D_\mu=\partial_\mu+A_\mu$，$F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu]$，Frobenius 度量 $\langle X,Y\rangle={\rm tr}(X^TY)$。定义
$$E[A,\phi]=\int\Big[\frac{1}{4g^2}\sum_{\mu,\nu}\|F_{\mu\nu}\|^2+\frac{\kappa}{2}\sum_\mu\|D_\mu\phi\|^2+\frac{m_U^2}{2}\sum_\mu\|A_\mu\|^2\Big]d^Dx,\qquad\kappa:=c_{\rm phys}^2w_0 .$$
质量项来自 v2.0 §3.1 第 6 条的 log-det 锚定（$U_{\rm base}=I$）；$m_U=0$ 时就是纯 Yang–Mills–Higgs 能量。

**定理 8.21（修正的规范流方程 (3.22′)）**【已证明】

(i) E 的精确 $L^2$ 梯度为
$$\frac{\delta E}{\delta A_\mu}=-g^{-2}\sum_\nu D_\nu F_{\nu\mu}+\frac\kappa2J_\mu+m_U^2A_\mu,\qquad J_\mu:=(D_\mu\phi)\phi^T-\phi(D_\mu\phi)^T .$$
因此耗散梯度流为
$$\partial_tA_\mu=\eta_A\Big[g^{-2}\sum_\nu D_\nu F_{\nu\mu}+\frac\kappa2\big(\phi(D_\mu\phi)^T-(D_\mu\phi)\phi^T\big)-m_U^2A_\mu\Big].\tag{3.22′}$$

(ii) 在 Abelian 线性化下，(3.22′) 的符号本征值为 $-\eta_A(m_U^2+|k|^2/g^2)$（横向）与 $-\eta_Am_U^2$（纵向），是抛物、耗散的。v1.1 印刷的 (3.22) 中 YM 部分的符号为 $+\eta|k|^2/g^2$，即后向热方程，问题不适定（B10）。在 $\phi_0$ 附近，Higgs 流项的线性化是半正定算子 $A\mapsto\frac\kappa2(A\Pi+\Pi A)$（$\Pi=\phi_0\phi_0^T$）的负号作用：在 (3.22′) 中耗散，在原符号下反耗散。

(iii) 锚定项展开为 $-\frac{\mu_U}2\ln\det(c_UI+{\rm sym}\,e^{aX})={\rm const}+\frac{\mu_Ua^2}{4(c_U+1)}\|X\|^2+O(a^4)$，因此规范谷曲率为 $\mu_U/(2(c_U+1))$，与 v2.0 §3.1 第 6 条一致。

**证明.** (i) 用 jet 变量计算 Euler–Lagrange 导数；$\|F\|^2$ 项给出 $-g^{-2}D_\nu F_{\nu\mu}$，$\|D\phi\|^2$ 项对 $A_\mu$ 的导数是 $(D_\mu\phi)\phi^T$ 在 so(d) 上的投影，即 $\frac12J_\mu$ 乘以 $\kappa$。(ii) Fourier 变换。(iii) ${\rm sym}\,e^{aX}=\cosh(aX)=I+\frac{a^2}2X^2+O(a^4)$，再利用 ${\rm tr}X^2=-\|X\|^2$。∎

**数值核验**（`scripts/T8/t8_continuum_sympy.py`，精确有理运算，so(3)，3 维，随机二次多项式场）：
- (1) 9 个分量上 $\delta E/\delta A-[\cdots]$ 的集合为 {0}，对 $g,\kappa,m_U$ 恒等成立。印刷 (3.22) 括号中的 YM 项与精确 YM 梯度项之比为 [−1]，流项之比为 [−2]。
- (2) 在 $k=(1,2,-2)$ 处，修正方程的本征值为 $[-\eta m_U^2,\,-\eta m_U^2-9\eta/g^2\,(\times2)]$；印刷版 YM 部分为 $[0,\,9\eta/g^2\,(\times2)]$；Higgs 质量算子的本征值为 $[0,9/2,9/2]\ge0$。
- (3) 锚定项 $a^2$ 系数的差为 0；so(3)/so(4) 数值比在 $a=0.0125$ 时为 1.00001025/1.00001046。

**对 v2.0 的修改建议**：v2.0 未重述 (3.22)，但 §3.2 的连杆流沿用 v1.1 的格点流 (3.12)（v1.1 Thm 3.9 与 (3.22) 讨论的正是它的连续极限），§2.2 的标度律沿用 v1.1 (3.20)。建议在 v2.0 的附录中以下文替换 v1.1 Thm 3.9 与 (3.22)：

> **定理 3.9（v1.1 编号；修订：均匀格的连续极限）** 设均匀 D 维立方格（间距 a，$D\in\{2,3\}$），$A_\mu\in so(d)$，$D_\mu=\partial_\mu+A_\mu$，$F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu]$，Frobenius 度量；连杆 $U_\mu(x)=\exp(aA_\mu(x+a\hat\mu/2))$，$\phi$ 为逐站点场。取逐站点归一化 $\beta=g^{-2}a^{-4}$、$c_{\rm lat}^2w_0=\kappa a^{-2}$、$\mu_U=2(c_U+1)m_U^2a^{-2}$、$\eta_U=\eta_Aa^2$，站点质量与 a 无关（一般地，任取 $p_k$，$(p_\beta,p_\eta,p_m,p_\mu)=(p_k-2,-p_k,p_k+2,p_k)$，站点势 $\propto a^{p_k+2}$，手性通量 $\propto a^{p_k+1}$；D=3 的密度归一化对应 $p_k=1$）。则物质方程 (3.21) 不变；对光滑场，连杆流 (3.12) 的右端在领头阶等于 (3.22′) 的右端，即定义 8.20 中能量的 $L^2$ 梯度流（$m_U=0$ 时为 Yang–Mills 梯度流（Lüscher 2010，JHEP 08 (2010) 071）与 Higgs 流的耦合），线性化符号 $-\eta_A(m_U^2+|k|^2/g^2)\le0$；数值上相对 $\ell^2$ 误差为 $O(a)$。解轨道的收敛需要另外的稳定性论证，本定理不涉及。原 (3.22) 的 YM 项与流项符号都相反，流项系数多一倍；原标度 $\beta=g^{-2}a^{-1}$ 与 $c_{\rm lat}^2=c^2/a^2$ 不在上述族中（YM/流 $\propto a^3\to0$），应删除。本定理只适用于均匀水平子格或均匀立方格（v1.1 Remark 3.10）。

**命题 8.22（标度族、格点相容性与金字塔层间比）**【已证明】 在均匀 D 维格上记 $\beta\sim a^{p_\beta}$，$k=c_{\rm lat}^2w_0\sim a^{p_k}$，站点质量 $\sim a^{p_m}$，$\eta_U\sim a^{p_\eta}$，$\mu_U\sim a^{p_\mu}$。

(i) 在幂律标度下，所有连续系数（$g,\kappa,m_U,\eta_A$ 以及 (3.21) 的系数）都与 a 无关，当且仅当 $(p_\beta,p_\eta,p_m,p_\mu)=(p_k-2,-p_k,p_k+2,p_k)$，且站点势 $\propto a^{p_V}$、手性通量 $\propto a^{p_\chi}$ 满足 $p_V=p_k+2$、$p_\chi=p_k+1$。这是以 $p_k$（总能量归一化）为参数的单参数族；$p_k=-2$ 时 $p_V=0$、$p_\chi=-1$，正是 v1.1 物质部分的 $\tilde\kappa_\mu/(2a)$。

(ii) v1.1 Thm 3.9 取 $p_\beta=-1$、$p_k=-2$，不在该族中。YM/流之比 $\propto a^{(p_\beta+2)-p_k}=a^3\to0$，所以领头阶的 A-方程只剩物质流（B11）。

(iii) 在 pyramid 第 z 层（D=2，$a_z=2^za_0$）上，若采用 v2.0 §2.2 的 $\beta_{\rm comp}(z),w(z)\propto4^z$，则 YM/流 $\propto\beta(z)a_z^2/k(z)=4^z\times$（第 0 层的值）。因此各层的连杆流不逼近同一个连续方程。其必要条件是 $\beta_{\rm comp}(z)a_z^2/k(z)$ 与 z 无关（$w\propto4^z$ 时即 $\beta_{\rm comp}$ 与 z 无关）；完整条件还要求 $\eta_U(z)k(z)$ 与 $\mu_U(z)/k(z)$ 与 z 无关。若还要求各层物质方程的系数 $k(z)a_z^2/m(z)$ 一致，则在 $w\propto4^z$、$m(z)=4^z\tau_0^2e^{2\alpha_\tau z}$ 下须 $\alpha_\tau=\ln2$。

**证明.** 由 $d-{\rm tr}P\approx\frac{a^4}2\|F\|^2$ 与 $\|\phi(x)-U\phi(x+a\hat\mu)\|^2\approx a^2\|D_\mu\phi\|^2$，可得 $E_{\rm lat}\approx N(a)\,a^D\sum_xe(x)$，其中要求 $\beta a^4\propto ka^2$，即 $p_\beta=p_k-2$，并且 $N(a)=a^{p_k-D+2}$。连杆角 $\theta=aA$ 满足 $\partial E/\partial\theta=N a^{D-1}\delta E/\delta A$，所以 $\partial_tA=-\eta_UNa^{D-2}\delta E/\delta A$，从而 $p_\eta=-p_k$。站点质量须为 $Na^Dm$，即 $p_m=p_k+2$；锚定项须满足 $\mu_Ua^2\propto Na^D$，即 $p_\mu=p_k$。站点势须为 $Na^DV$，与站点质量同标度，故 $p_V=p_k+2$；手性力 $\kappa_{\rm site}\cdot2a\,D_\mu\partial_t\phi$ 须与 $Na^D$ 同标度，故 $p_\chi=p_k+1$。(ii)(iii) 由 (i) 中的比值 $\beta a^2/k$ 直接得到；(iii) 的物质方程条件即 $k(z)a_z^2/m(z)\propto4^ze^{-2\alpha_\tau z}$ 与 z 无关。∎

**数值核验**（`scripts/T8/t8_continuum_sympy.py` (4)，`scripts/T8/t8_continuum_lattice.py`，SO(3)，$g=1.3$，$\kappa=0.9$，$m_U=0.7$，$c_U=1.5$；解析链梯度与中心差分的相对偏差 $\le1.7\times10^{-7}$）：
- sympy 给出解族 `{p_beta: p_k - 2, p_eta: -p_k, p_m: p_k + 2, p_mu: p_k}`，以及金字塔比值 `4**z*a_0**2*beta_0/k_0`。
- D=2，修正标度，N=16→256：格点 $dA/dt$ 与 (3.22′) 的相对误差为 $1.126\times10^{-1}\to6.327\times10^{-3}$（$\sim a^{1.002}$），YM/流之比稳定在 0.369→0.377，与印刷 (3.22) 的余弦为 −0.948（比较时在印刷式的"…"中补入了与 (3.22′) 同号的锚定质量项，所以该余弦只作参考）。
- D=3，修正标度，N=8→48：相对误差为 $3.684\times10^{-1}\to3.100\times10^{-2}$（$\sim a^{1.144}$），YM/流之比从 0.974 收敛到 1.330（N=32→48 为 1.320→1.330，$\sim a^{-0.018}$）。
- D=3，v1.1 标度：比值为 $0.472\to2.98\times10^{-3}$（$\sim a^{2.982}$），与 (3.22′) 的相对误差增长到 28.1（$\sim a^{-2.10}$）。
- 审稿补充（`scripts/T8/t8_referee_checks.py` (6)）：扩展的解族为 `{p_V: p_k + 2, p_beta: p_k - 2, p_chi: p_k + 1, p_eta: -p_k, p_m: p_k + 2, p_mu: p_k}`，$p_k=-2$ 时 $p_\chi=-1$；pyramid 的物质系数 $\propto4^ze^{-2\alpha z}$，与 z 无关当且仅当 $\alpha=\ln2$。

**对 v2.0 的修改建议**：v2.0 §2.2 的标度律之后加入："若要求各层的连杆流逼近同一连续规范方程，须令 $\beta_{\rm comp}(z)a_z^2/k(z)$、$\eta_U(z)k(z)$ 与 $\mu_U(z)/k(z)$ 都与 z 无关；在 $w\propto4^z$ 时，第一条要求 $\beta_{\rm comp}$ 与 z 无关。否则第 z 层的有效 $g_z^{-2}=4^zg_0^{-2}$；若这是多尺度的有意设计，须明确声明。各层物质方程的系数 $k(z)a_z^2/m(z)\propto4^ze^{-2\alpha_\tau z}$ 同样随 z 变化，除非 $\alpha_\tau=\ln2$（此时由定理 8.16(ii)，$\lambda_2=\Theta(L^{-2})$）。"

### 8.9 未定项与 v2.0 修改汇总

**命题 8.23（v2.0 中无法由数学或现有数据核对的数字）**【需作者补充定义】 下列 v2.0 数字缺少必要的定义或工况，只能由作者补充后才能核对：
1. 搅乱 83.6×（§6、§10.1）：Table 4 中没有对应的行。若它是 $\kappa_{\rm cyc}$，则 $\rho_W=0.6259$，须给出 L 与运行来源。
2. 1.41× 挂钟（§6、§10.1）：须给出硬件、实现（含 Chebyshev 基线的实现）、L 与是否计入 setup。
3. 热启动 3.6×–12.2×（§6、§10.1）：须给出 L、逐链漂移幅度、容差 $\tau$、滤波器（阶数 m 与区间）以及计量单位（扫描数、flop 或挂钟）。按定理 8.14，这一比值是对数比，不是方法的常数。
4. 漂移后 $\rho_W=0.4636$（§6）：须给出 L、漂移幅度与刷新扫描数。它与理想层级 L=8 的冷启动值 0.4638（scaled 粗层光滑子；plain 为 0.5689）几乎相同，因此只在小 L 上有信息量。
5. "$\xi=100$"（§6、§10.1）：须明确 $\xi$ 的定义。本章按 v1.1 (4.6) 取 $\xi=\delta^{-1/2}$，即 $\delta=10^{-4}$，并给出 L 的范围。
6. Haar 24–61×（§6 第三条；对应评审项 (A06) 中的加速数字部分）：须分别给出 $\kappa_{\rm it}$（Table 11，24.1–32.3×；按 2412/74 应为 32.6×）与 $\kappa_{\rm cyc}$（Table 4，45.5–61.5×），并注明 Table 11 的裸基线求解器与停机准则：其裸迭代数（π 族 1956、平坦族 2759–2765、Haar 2412）都不等于按 4 次 Richardson、误差缩减 $10^{-6}$ 估计的 2465，两者很可能不是同一基线。
7. "修复 `L=64` 停滞"（§10.1）：须定义"停滞"、漂移幅度与容差；两种读法下的结论见 §8.5 的注。

**证明.** 逐项核对：v2.0 正文与 §10.1 都没有给出上述参数，v1.1 的表中也没有对应条目（命题 8.3、8.13 与定理 8.14 的数值核验）。∎

**数值核验**（`scripts/T8/t8_speedup_defs.py`）：83.6× 对应 $\rho_W=0.6259$；0.4636 对应 137.2×；Table 11 的 haar 行按 Bare/Iters 计算为 32.6× 与 24.1×。

**对 v2.0 的修改建议**：在 v2.0 §10.1 表后增加脚注，逐项给出以上参数；在补全之前，§6 与 §10.1 只保留命题 8.3、8.13 与定理 8.14 的修订表述。

**汇总表（v2.0 原文 → 本章结论）**

| v2.0 位置与原文 | 结论 | 本章依据 |
|---|---|---|
| §6 第一条"平坦丛上体积匹配 RG 给出 $\lambda_2=\Theta(1/\log^2L)$" | 只对 $\alpha_\tau=0$ 成立；$\alpha_\tau>0$ 时为 $\Theta(L^{-2\alpha_\tau/\ln2})$，$M=I$ 时为 $\Theta(1/\log L)$ | 定理 8.16，命题 8.18 |
| §6 第一条"静态常向量粗化坍塌为 1.000×" | 正确；可加强为 $\rho_{\rm TG}\ge2\rho_{\rm bare}-1$（块秩 $\le d_h$） | 定理 8.9，引理 8.10 |
| §6 第一条"恢复尺度无关 W-cycle 加速" | 两网格 $\le0.500937$（紧，$\delta\to0$ 时逼近）对一切 L 与 $0<\delta\le4.31$ 成立；W-cycle 只在固定 $\xi$ 时（数值上）对 L 一致 | 推论 8.6，命题 8.12 |
| §6 第一条"均匀 84.0×–143.6× / 搅乱 83.6×–143.5×" | 是 $\kappa_{\rm cyc}$，不是工作量加速；工作量归一化后约 4–29×（通用记账）；83.6× 无出处 | 命题 8.3，命题 8.23 |
| §6 第一条与 §10.1"ξ=100 反超神谕 Chebyshev 4.00× FLOPs、1.41× 挂钟" | 未定义；在规范记账、L=32 的读法下可复现（4.1×），通用记账下 L=32 为 0.97–2.15×、L=32–256 为 0.62–2.15×；不用谱信息的 CG 更快；挂钟无法核对 | 命题 8.13，命题 8.23 |
| §6 第一条与 §10.1"热启动 3.6×–12.2×，$\rho_W=0.4636$，修复 L=64 停滞" | 比值与"停滞"都未定义；热启动只缩短初始误差（L=64 实测 1.4–4.2×），不改变由 $\Delta_g=\Theta(L^{-2})$ 决定的每次扫描速率 | 定理 8.14，命题 8.23 |
| §6 第三条"Haar 24–61×" | 混合了 $\kappa_{\rm it}$ 与 $\kappa_{\rm cyc}$ | 命题 8.3 |
| （继承）v1.1 Thm 4.8(2) | 实际范围为 0.37–0.53 / 0.45–0.76 / 49–144× | 命题 8.19 |
| （继承）v1.1 Thm 6.14(3)、C.12 | 热启动步数与体积无关的表述不成立 | 定理 8.14 |
| （继承）v1.1 Thm 3.9、(3.22) | 符号、系数与标度都须更正 | 定理 8.21，命题 8.22 |

**v2.0 §6 第一条的完整替换文字（建议）**：

> **双谷磁布洛赫定理与双模式工作点**：平坦丛上，质量指数 $\alpha_\tau=0$ 的头（例如 v1.1 的快头 $\alpha_\tau=\alpha_\gamma=0$）的体积匹配 RG 满足 $2c_0/(Z(Z+1))\le\lambda_2\le2c_0(1-\cos\frac{\pi}{Z+1})$（$Z=\log_2L$ 为 §2.1 的顶层指标），即 $\lambda_2=\Theta(1/\log^2L)$，且 $\lambda_{\max}=O(1)$；$\alpha_\tau>0$ 的分层质量头为 $\lambda_2=\Theta(L^{-2\alpha_\tau/\ln2})$；$\alpha_\tau<0$ 的头 $\lambda_2=\Theta(1/\log L)$，但 $\lambda_{\max}$ 按 $L^{2|\alpha_\tau|/\ln2}$ 增长；混合胞腔保持 $\alpha_\tau=0$ 时的结论。这里按质量指数 $\alpha_\tau$ 分类，不同于 §3.2 按 $\tilde\gamma=\gamma/m$ 是否均质划分的快/慢头（均质 $\tilde\gamma$ 只要求 $\alpha_\gamma+2\alpha_\tau=0$）。强受挫的均匀 π-通量下，基态 $2d_h$ 重简并，分布于 $(0,0),(0,\pi)$ 两个能谷。任何每个 $2\times2$ 块秩 $\le d_h$ 的粗空间都满足 $\rho\ge2\rho_{\rm bare}-1=0.9888$；静态常向量粗化与收敛的 1-slot 精确为 $\rho_{\rm bare}$（1.000×）。采用以精确基态空间构造的局部块正交 Stiefel 延拓子 $P_{B_P}\in{\rm St}(2d_h,4d_h)$ 时，Galerkin 粗算子精确为 $(\delta+\Delta/(2\sqrt2))\otimes I_{2d_h}$，两网格因子有闭式，并对一切 L 与 $0<\delta\le\omega^{-1}-2\sqrt2$ 满足 $\rho_{\rm TG}\le0.500937$（$\omega=0.14,\nu=2$；$\delta\to0$ 时逼近，界是紧的）。在 $\delta=0.01$（$\xi=10$）下，v1.1 Table 4 单次 Mode I 运行的每周期收缩率比 $\kappa_{\rm cyc}$ 为：均匀 143.6×/109.9×/84.0×/102.3×，搅乱 143.5×/109.7×/100.2×/101.8×（L=8/16/32/64）；按每个 W-cycle 的工作量归一化后约为 4–29×（通用块-QR 记账）。在固定 $\xi$ 下，W-cycle 因子数值上随 L 饱和；在临界标度 $\xi\sim L$ 下随 L 增大。$\xi=100$、L=32 时，独立 W-cycle 相对神谕 Chebyshev 的 flop 比为 4.1×（规范稀疏记账；通用稠密块记账为 0.97×（均匀）与 2.15×（搅乱）），并随 L 下降，但无预条件 CG 在 $L\le128$ 时已快于独立 W-cycle（L=256 时两者持平）；W-cycle 要明显占优，须作为 CG 的预条件子且 $L\ge128$（规范记账）。漂移后子空间刷新的代价由 Davis–Kahan 与 Chebyshev 子空间迭代刻画：热启动只缩短初始误差，不改变每次扫描的收缩率；固定滤波区间下（$m\gtrsim4$）$1-\gamma=\Theta(m/L^2)$，要使每个数量级所需扫描数与 L 无关，须取与谱隙匹配、阶数 $m=\Theta(L)$ 的滤波。

**v2.0 §6 第三条的替换文字（建议）**：

> **非线性自旋玻璃硬墙**：在强粗糙 Haar-SO(4) 希格斯玻璃盆内，线性化 AG-MG 的每周期收缩率比为 45.5–61.5×（v1.1 Table 4，Mode I，$\kappa_{\rm cyc}$），迭代计数比为 24.1–32.3×（v1.1 Table 11 印刷值，Mode II，$\kappa_{\rm it}$，裸基线另行注明；按 2412/74 重算上端为 32.6×）。两者定义不同，不应合并为单一区间；两者都是单次运行、未作工作量归一化。任何 SPD 预条件都保持临界点及其 Morse 指数（Sylvester 惯性），且预条件梯度流的能量单调不增，因此确定性流不能越过高于初始能级的势垒。本文不对该能景的计算复杂度或势垒随 $L$ 的标度作任何断言（评审项 (A06)）。

**v2.0 §10.1 `exp_agmg_timing` 行的替换文字（建议）**：

> 每周期收缩率比 $\kappa_{\rm cyc}=\ln\rho_W/\ln\rho_{\rm bare}$ = 83.6×–143.6×（$\delta=0.01$，L=8–64，未作工作量归一化；83.6× 须注明出处）；$\xi=100$ 时相对神谕 Chebyshev 的 flop 比为 4.1×（L=32，规范记账；通用稠密块记账为 0.97×（均匀）与 2.15×（搅乱）；L≤128 时无预条件 CG 更快）；挂钟比 1.41× 须注明实现、硬件与 L；热启动刷新比 3.6×–12.2× 须注明 L、漂移、容差与计量单位；"修复 `L=64` 停滞"须定义"停滞"：热启动只能缩短初始误差，不能改变由 $\Delta_g=\Theta(L^{-2})$ 决定的每次扫描速率（定理 8.14）。
