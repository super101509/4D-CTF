# 《4D-CTF v1.1》论文复核材料

本目录保存审阅《4D-CTF v1.1》论文时留下的全部材料。主文档在上一级：[`../paper-notes-zh.md`](../paper-notes-zh.md)（中文解读），其中第 7 节是经过对抗复核的批判性评估。

审阅分两轮：

1. **第一轮（阅读）**：8 个阅读代理分节精读全文（正文与对应的附录证明配对），覆盖 76 个编号条目，并对可计算的结论做了数值复算。共提出 158 个问题：1 个严重、36 个主要、101 个次要、20 个排版。
2. **第二轮（对抗复核）**：只针对其中 37 个"严重 / 主要"问题。这些问题按主题分成 8 组，每组交给一个"怀疑者"代理，任务是**尽力推翻**它们。怀疑者回到原始页面图像核对原文、独立推导，并编写独立脚本。结论：**27 个确认，10 个部分确认（修正或收窄了原表述），0 个被推翻**。其余 121 个次要 / 排版问题**未经对抗复核**。

| 内容 | 说明 |
|---|---|
| [`verdicts-en.md`](verdicts-en.md) | 第二轮的完整裁决（英文）：每个问题修正后的表述、页码证据、计算结果，以及各组的额外发现。与其他材料冲突时以此为准。 |
| [`scripts/`](scripts/) | 第二轮复核用到的独立验证脚本，按组 `V1`–`V8` 分目录。 |
| [`first-round-concerns.md`](first-round-concerns.md) | 第一轮全部 158 个问题，按阅读者 A–H 排列。37 个已复核问题带全局编号 A01–H37 与裁决；其余 121 个用局部编号（如 A-m01），标注 *not adversarially verified*（未复核），只能当作线索。 |
| [`first-round-structured.json`](first-round-structured.json) | 第一轮 8 个阅读代理的结构化输出，字段包括 `items`（逐条目摘要）、`key_equations`、`notation`、`numerical_claims`、`concerns`、`cross_links`。适合程序化查找，例如实现时检索公式和符号。 |
| [`reader-notes/`](reader-notes/) | 第一轮 8 份逐节英文长笔记（共约 680 KB），对论文内容的复述最为详尽。其中提出的问题若与 `verdicts-en.md` 冲突，以后者为准。 |
| [`reader-scripts/`](reader-scripts/) | 第一轮阅读代理写的核验脚本。 |
| [`workflows/`](workflows/) | 两轮审阅实际运行的多代理编排脚本（含发给各代理的完整提示词），以及第二轮的分组输入 `concern_groups.json`。脚本中的绝对路径（PDF、暂存区）指向原会话；重新运行前需改成新路径，并重新生成逐页文本。 |

## 运行脚本

- 依赖：Python 3、`numpy`、`scipy`、`sympy`、`networkx`。
- 脚本会把自身所在目录加入 `sys.path`，所以从任何位置用 `python3 -I <路径>` 都能运行。例如：

  ```bash
  python3 -I docs/paper-review/scripts/V4_routing_protocol/d15_d16_examples.py
  ```

- 大多数脚本几秒到几分钟即可完成。较慢的有：
  - `scripts/V6_complexity/e20_search_fast.py`：2160 点参数扫描，多进程，会在**当前目录**写出 `e20_search_fast_results.json`；
  - `scripts/V3_memory_lock_chain/check_F29_*.py`；
  - `scripts/V4_routing_protocol/d17_postbif*.py`。
- 脚本是复核过程中的工作代码，不是打磨过的库。它们的作用是让第 7 节里的每个数值都能被重新算出来。

## 关键结论与脚本对照

（§ 编号指 `../paper-notes-zh.md` 第 7 节中的位置）

| 结论 | 脚本 | 预期输出要点 |
|---|---|---|
| Protocol 1B 给出错误 UNSAT；非简单见证路径会打开含错误和乐的门（§7.4(c)） | `scripts/V4_routing_protocol/d15_d16_examples.py`、`d15_d16_random.py`、`d16_random_gate.py` | $K_m=2/4/120$ 均输出 UNSAT，而无限制 BFS 找到 `[0, 2, 3, 0, 1]`（即 $s\to a\to b\to s\to t$）；"棒棒糖"图打开的子图中有长度 2、4、$M=1/3$ 的错误游走 |
| 式 (3.22) 两项符号皆反（§7.4(a)） | `scripts/V2_foundations/b10_sympy_continuum.py` | 论文 YM 项与精确梯度之比在全部 9 个分量上都是 −1.0000000 |
| 按 Thm 3.9 的标度，YM 项随 $a^3$ 消失（§7.4(a)） | `scripts/V2_foundations/b10_b11_lattice.py` | Wilson 力与物质流之比随 $a$ 的全局拟合指数约 2.92，$N=32\to64$ 的局部指数约 2.99，趋近 3 |
| (3.27) 紧且很可能为真（§7.3） | `scripts/V3_memory_lock_chain/check_327.py`、`check_327_bigd.py`、`check_327_local.py`、`check_327_random.py` | 最小值恰为 $1/(2\sqrt2)=0.35355339$，在坐标平面取到；随机抽样最小值约 0.40，远离下确界 |
| B.1(c) 的递推条件有误（§7.3） | `scripts/V3_memory_lock_chain/check_E22.py` | 满足论文条件，第二次写入后角度却达 0.96 > π/4；$\pi/4$ 附近斜率为 $1/\gamma$ |
| Thm 6.8 证明梗概中的"严格凸"不成立（§7.3） | `scripts/V3_memory_lock_chain/check_G33.py` | $\theta>\pi/8$ 后 $V''<0$；Frobenius 距离 $\pi/4$ 处最小 Hessian 特征值为 −0.606 |
| Thm 5.14(iv) 的反例（§7.3） | `scripts/V3_memory_lock_chain/check_F29_verifyB.py` 等 `check_F29_*` | 稳定平衡（Hessian 正定）下 $\max\lVert\phi^{\rm mem}\rVert/r_{\rm bound}=1.0176$ |
| π 通量静态 / 1 槽 $\rho=\rho_{\rm bare}$；2 槽列可复现（§7.4(e)） | `scripts/V5_multigrid_speedups/d14_twogrid.py` | static / 1-slot 的 $\rho_{TG}=0.994412$（1.00×）；2-slot 为 0.3971 / 0.4489 |
| W-cycle 的实际功（§7.4(e)） | `scripts/V5_multigrid_speedups/d18_work.py` | 均匀 π 通量约 6.7–10.9 $W_0$，乱化约 3.3–5.0 $W_0$（论文称 $<2W_0$） |
| 热启动所需谱隙随 $L$ 缩小（§7.4(e)） | `scripts/V5_multigrid_speedups/h36_gap.py` | 跨 $\lambda_{\rm lo}=0.12$ 的谱隙从 0.110（$L=16$）缩到 0.0033（$L=128$） |
| "有向可达"机制实际判定无向连通（§7.4(f)） | `scripts/V6_complexity/e20_grid2.py` | 激发集等于无向分量（100 个节点），不等于有向可达集（13–24 个节点） |
| 2-XOR 属于 L（§7.4(f)） | `scripts/V6_complexity/e21_2xor.py` | 暴力求解、双覆盖连通性、和乐判据在 3000/3000 个实例上一致 |
| PSPACE 需要长度界；群阶大不等于困难（§7.4(f)） | `scripts/V6_complexity/a04_group_reach.py`、`a04_np_hard_dag.py` | Schreier–Sims 在多项式时间内完成；子集和到分层 DAG 的归约 300/300 一致 |
| Table 7 的二叉树膨胀（§7.4(f)） | `scripts/V6_complexity/e24_table7.py` | $N=2^{30}$ 时膨胀 ≥ 33 > 30 |
| 门 logit 方向 Gibbs 测度不可归一（§7.4(g)） | `scripts/V8_learning/h37_q_normalizability.py` | $Z_R/(2R)\to0.111$，即 $Z$ 随截断线性发散；Langevin 链向饱和门扩散 |
| $\lambda_{\min}$ 取决于钉扎方式；$b_1$ 条件（§7.4(g)） | `scripts/V8_learning/g34_gap.py`、`g35_kernel.py` | 链上单点钉扎 $\lambda_{\min}\propto V^{-2}$；金字塔 $b_1=0$；环面多出 $b_1\binom{d-1}{2}$ 维零模 |
| DeltaProduct 的精度要求不是下界（§7.2） | `scripts/V7_language_cls_e5/f26_deltaprod.py` | FP16 归一化反射与整数键反射在 $10^6$ 步内零误差 |
| HRR 错误率可复现；$S_{10}$ 不可约表示维数（§7.4(h)） | `scripts/V7_language_cls_e5/f31_hrr.py`、`f31_swaps.py`、`f31_irreps.py` | 60.3% / 4.5%；维数 1, 1, 9, 9, 35, … |
| Thm 5.6 的常数与仿真（§7.1、§7.4(h)） | `scripts/V7_language_cls_e5/e23_*.py`、`scripts/V6_complexity/e20_margin.py` | 裕度 2.38153；30 个随机 45×45 迷宫全部覆盖、无环 |
| 反模糊并非 Higgs 独有（§7.2） | `scripts/V1_framing_claims/blur_baseline.py` | 普通混合能量加 Langevin 噪声，模糊率 0.0% |
| 验证账本中的闭式数值（§7.1、§7.6） | `scripts/V1_framing_claims/check_ledger_analytic.py` | $\max M=0.5$；$\lambda_1=4-2\sqrt2$，8 重简并；$\mathcal R_{\rm curv}=6.0$ |
| Haar 玻璃的极小数取决于停止准则（§7.4(i)） | `scripts/V1_framing_claims/haar_glass_*.py` | 充分收敛时每个实例只有 2–6 个不同极小 |
