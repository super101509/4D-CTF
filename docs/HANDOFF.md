# 上下文交接快照：4D-CTF 仓库

> **快照时间**：2026-12-07（UTC）。
> **基线提交**：`a4d8345`（中文解读 + 复核材料）。本文件和少量补充导出文件在其后的提交中加入。
> **分支**：`claude/optimistic-cori-3vobey`。经 GitHub API 核实，它也是仓库当前的默认分支，仓库为**私有**。仓库只有这一个分支。
> **用途**：让一个**没有本次对话上下文**的新会话或协作者直接接手。建议先通读本文件，再按需深入。

## 1. 现状一览

- 用户上传了论文 PDF《4D-CTF v1.1》（82 页），要求"理解上传论文的内容"。之后又要求生成本交接快照。
- 已完成两轮多代理审阅：
  - **第一轮**：8 个阅读代理逐节精读，覆盖全部 76 个编号条目，提出 158 个问题。
  - **第二轮**：8 个"怀疑者"代理对其中 37 个"严重 / 主要"问题做对抗复核，结果 **27 个确认、10 个部分确认、0 个被推翻**。
- 产出包括：
  - 中文解读 `docs/paper-notes-zh.md`；
  - 完整复核材料 `docs/paper-review/`。

  两者都已提交并推送。工作区是干净的。
- **没有进行中或已承诺的任务**。可选的后续方向见 §7，开始前都需要用户确认。

## 2. 用户与工作约定

- **语言**：用户用中文交流，回复也用中文。技术名词、公式和代码标识保持英文。
- **用户的全部请求**（按时间顺序）：
  1. "理解上传论文的内容"，附 PDF，同时调用了 workflow-authoring 技能；
  2. "生成上下文交接快照"，再次调用 workflow-authoring 技能。
- **Ultracode**：本会话中由系统消息确认开启，即对实质性任务默认使用 Workflow 多代理编排，并做对抗式验证。新会话是否开启，以新会话自己的系统消息为准。
- **Git**：
  - 只在 `claude/optimistic-cori-3vobey` 上提交，并推送到这个分支：`git push -u origin claude/optimistic-cori-3vobey`。网络错误时最多重试 4 次，采用指数退避。
  - 用户没有明确要求时，**不要创建 PR**。
  - 提交信息末尾附上署名行。署名行的确切内容，以新会话系统提示中给出的为准（本会话用的是 `Co-Authored-By` 和 `Claude-Session` 两行）。
  - 提交信息、代码和推送到仓库的文档里，都不写模型标识。
  - 会话结束时，Stop hook 会要求把未提交或未跟踪的改动提交并推送。
- **推送时的误导性报错**：推送可能打印 `fatal: expected 'acknowledgments', received 'packfile'`，但推送其实已经成功。用 `git ls-remote origin` 核对。
- **隐私**：用户的邮箱等个人信息，不得写进仓库，也不得出现在任何外部请求中。

## 3. 仓库文件地图（全部已推送）

仓库目前只有 `docs/` 一个目录：除了复核用的 Python 脚本，没有任何实现代码，也没有构建系统、`CLAUDE.md` 或顶层 README。

```
docs/
├── HANDOFF.md                     # 本文件
├── paper-notes-zh.md              # 主文档：论文中文解读（约 700 行）
└── paper-review/
    ├── README.md                  # 复核材料索引，以及"结论 ↔ 验证脚本"对照表
    ├── verdicts-en.md             # 37 个严重/主要问题的完整对抗复核裁决（英文；冲突时以此为准）
    ├── first-round-concerns.md    # 第一轮全部 158 个问题；37 个已复核的带编号与裁决，121 个标为"未复核"
    ├── first-round-structured.json# 第一轮结构化输出：条目摘要、关键方程、符号、数值声明、问题、交叉引用
    ├── reader-notes/              # 第一轮 8 份逐节英文长笔记 A–H（共约 680 KB，最详尽的内容复述）
    ├── reader-scripts/            # 第一轮核验脚本（49 个）
    ├── scripts/V1_…/ … V8_…/      # 第二轮复核脚本（76 个），可用 python3 -I 从任意目录运行
    └── workflows/                 # 两轮实际运行的编排脚本（含全部代理提示词）+ concern_groups.json
```

**`paper-notes-zh.md` 的结构**：
- §0 一页速览，以及**总体判断**；
- §1 论文定位与"四路分离论"；
- §2 统一场论（对应论文 §3）；
- §3 路由与 AG-MG（对应论文 §4）；
- §4 表达力、VLSI、语言、CLS 与 E5（对应论文 §5）；
- §5 学习（对应论文 §6）；
- §6 验证账本、硬墙与证伪门（对应论文 §7）；
- §7 **批判性评估（经对抗复核）**，分为：
  - 7.0 方法与总览；
  - 7.1 站得住的部分；
  - 7.2 核心卖点的证据最薄弱；
  - 7.3 记忆锁定链；
  - 7.4 确认的错误 (a)–(i)；
  - 7.5 规格缺口；
  - 7.6 可复现性；
  - 7.7 阅读建议；
- §8 符号速查；
- §9 实现 Gate 0 参考求解器所需的模块，以及应做成回归测试的复核结论。

§0–§6 中凡与复核结论不符的陈述，都带有 **〔复核：…，见 §7.x〕** 标注，共 35 处。

**阅读者分工**（第一轮），对应论文页码如下：

| 阅读者 | 论文范围 |
|---|---|
| A | 摘要、§1–§2（含 Table 1、四路分离论）、§7（账本、硬墙、Gates、Table 13）、参考文献（pp.1–8、46–53） |
| B | §3.1–3.3 及附录 A.1–A.5（pp.8–14、54–57） |
| C | §3.4–3.5 及附录 A.6–A.13（pp.14–19、57–62） |
| D | §4 及附录 A.14–A.19（pp.19–26、62–66） |
| E | §5.1–5.2 及附录 B.1–B.4（pp.26–32、66–71） |
| F | §5.3–5.4 及附录 B.5（pp.32–35、71–73） |
| G | §6.1–6.2 及附录 C.1–C.7（pp.35–41、73–78） |
| H | §6.3–6.4 及附录 C.8–C.12（pp.41–46、78–82） |

**复核分组**（第二轮）：问题编号的首字母就是提出该问题的阅读者。

| 组 | 主题 | 问题编号 |
|---|---|---|
| V1 | 框架性主张 | A01 A02 A06 A07 A08 F27 |
| V2 | §3 基础 | B09 B10 B11 |
| V3 | 记忆锁定链 | A03 C12 C13 E22 G33 F29 |
| V4 | 路由协议 | D15 D16 D17 |
| V5 | 多重网格加速 | A05 D14 D18 H36 |
| V6 | 复杂度 | A04 E19 E20 E21 E24 E25 |
| V7 | 语言 / CLS / E5 | F26 F28 F30 F31 F32 E23 |
| V8 | 学习 | G34 G35 H37 |

## 4. 不在仓库里的东西（容器回收后会消失）

| 内容 | 位置（本会话） | 状态 |
|---|---|---|
| **论文 PDF**（4.0 MB） | `/root/.claude/uploads/2fc8e59a-7eef-544d-be22-648ad7e7d859/258cae81-4D-CTF_v1.1_Paper_EN.pdf` | **未提交到仓库**：用户没有要求，是否把原文放进仓库由用户决定。新会话如需查原文，要请用户重新上传或自行加入仓库。 |
| 逐页文本 | 暂存区 `paper/page_01.txt` … `page_82.txt`，以及 `full_layout.txt`、`full_raw.txt` | 由 pdftotext 生成，仅用于检索。拿到 PDF 后可重新生成：`pdftotext -layout -f N -l N <pdf> page_NN.txt` |
| 页面图像 | 暂存区 `imgA/`、`imgB/`、`C_img/`、`E_img/`、`F_imgs/`、`H_img/`、`g_render/` 等 | 由 pdftoppm 渲染，用于核对公式和表格。可重新生成：`pdftoppm -r 200 -f N -l N -png <pdf> out` |
| 条目清单 | 暂存区 `paper/expected_items.txt`（76 行，格式 `chunk\|item\|page`） | 只用于覆盖率检查，内容已体现在笔记中 |
| 第一、二轮的原始 JSON | 暂存区 `paper/wf1_parsed.json`、`verify/verdicts_all.json` | **已导出**到 `first-round-structured.json` 和 `verdicts-en.md` |
| 编排日志 | `/root/.claude/projects/-home-user-4D-CTF/2fc8e59a-7eef-544d-be22-648ad7e7d859/subagents/workflows/wf_46e3bb6b-955/`、`wf_50d16464-0a4/journal.jsonl` | 只能在本会话内用 `resumeFromRunId` 续跑，跨会话不可用。脚本副本见 `docs/paper-review/workflows/` |

暂存区根目录为 `/tmp/claude-0/s/273833691320/scratchpad/`，约 120 MB，大部分是页面图像。**所有需要长期保留的分析结果都已导出进仓库**。暂存区丢失只意味着没法直接看页面图像，而重新生成图像需要 PDF。

## 5. 论文速记

更完整的内容见 `paper-notes-zh.md` §0–§6。

- **书目信息**：*Four-Dimensional Cortical Tensor Fields: A Multiscale Lattice Gauge–Higgs–Gyroscopic Field Theory for Structured Computation, Memory, and Scalable Local Learning*，v1.1，2026 年 12 月，82 页，匿名署名 "4D-CTF Foundational Theory Research Collective"，用 Typst 排版。
- **性质**：理论专著，附 FP64/FP32 玩具规模的"定理验证"。作者明确表示，不声称在网络规模基准上胜过 Transformer。
- **核心思想**：把计算、记忆和学习统一为格点上一个场的耗散弛豫过程。
  - **空间**：$b_{\rm rg}=2$ 的二进金字塔胞复形。所谓"3+1D"，是 2 个空间方向、1 个尺度方向 $z$，加上审议时间 $t$；其内禀几何是 $\mathbb H^3$。
  - **场与联络**：每个顶点有物质场 $\phi$（及速度 $v$）；每条边有 SO(d) 联络 $U$ 和门控导率 $w=w_{\min}+\Delta w\,\sigma(q)$。
  - **规范群**：$G=\mathrm{SO}(d_{\rm sig})\times\mathrm{SO}(d_m)^{K_m}\times\mathrm{SO}(d_c)^{K_c}$，分三个扇区：
    - **sig**：手性波导，联络是静态的；
    - **mem**：$\ell_4$ 晶体势构成的离散寄存器，$d_m=6$ 时存放 $S_5\subset B_6^+$；
    - **comp**：Wilson 曲率、log-det 锚、KL 门和 3 体子句。
  - **能量与动力学**：Lyapunov 泛函由动能加 9 项势能组成，满足 $\dot{\mathcal L}\le0$。另有一个零功的陀螺力。
  - **运行周期**：WRITE → RELAX → READ。READ 根据三通道残差，在 COMMIT/SAT、CONTINUE、ABSTAIN/UNKNOWN 中选一个。
- **论文结构**：
  - §3 统一场论（pp.8–19）；
  - §4 路由与 AG-MG（pp.19–26）；
  - §5 表达力、VLSI、语言、CLS 与 E5（pp.26–35）；
  - §6 学习（pp.35–46）；
  - §7 账本、硬墙与证伪门（pp.46–49）；
  - 参考文献（pp.50–53）；
  - 附录 A 是 §3–§4 的证明（pp.54–66），附录 B 是 §5 的证明（pp.66–73），附录 C 是 §6 的证明（pp.73–82）。
- **常用数值**：

  | 主题 | 数值 |
  |---|---|
  | 记忆锁定 | $\epsilon_{\rm mem}<1/2$，$\epsilon_\perp=2\sqrt6/9$ |
  | log-det 锚 | $c_U=1.1$，峰值力矩在 155.38° |
  | $S_5$ 路由 | $M\le1/2$，阈值 $\tau=0.75$ |
  | AG-MG | $\mu_{\rm crit}=0.01$（$\xi=10$），$\omega=0.14$，W-cycle $\gamma=2$，2+2 次平滑，$\rho_{\rm bare}=0.99441$，$n_c=2d_h=8$ |
  | π 通量 | $\lambda_1=4-2\sqrt2$ |
  | Thm 5.6 | $\lambda=4$，$h=1.42$，$c^2=3$，$\gamma=1.5$，裕度 +2.3815 |
  | 贫瘠高原 | $\rho_{\rm mix}=0.2927$ |
  | Table 9 | 120/120，2000/2000 |
  | Table 10 | 568.6×，16.2× |
  | Table 11 | 108–162×，67.4×，47.7×，静态 1.1× |

- **读 PDF 的坑**：
  - 许多编号列表的首项渲染为空的 "1."，所以正文的条目号与附录证明里的 "Part k" 差一位（Thm 3.14、5.4、5.7、5.9、5.12、5.14、6.2–6.5、6.10、6.12–6.14 等都是这样）。
  - 公式和表格要看页面图像，建议 ≥200 dpi；提取出来的文本只适合检索。

## 6. 复核结论速记

完整内容见 `paper-notes-zh.md` §7 和 `paper-review/verdicts-en.md`。

- **站得住的部分**：可以闭式复算的恒等式和数值基本都对，但其中多数是已知数学换了新名字。包括：
  - Bianchi 恒等式；
  - π 通量谱及"必须 2 槽"的论证；
  - $S_5$ 特征标间隙 1/2；
  - 155.38°；
  - 裕度 +2.3815；
  - $\Delta E_{\rm blur}$ 公式；
  - 2 槽两网格收敛率 0.397 / 0.449。
- **核心卖点没有证明**：
  - Thm 5.18（唯一的分离定理）没有证明，E5 实验从未运行（F26）；
  - "四路分离"没有形式化，"单一变分方程"的说法与离散算法组件相矛盾（A02）；
  - Table 1 中"Transformer+CoT 不能跟踪 $S_5$"是错的（A01）；
  - Table 1 与 Table 8 互相矛盾（F27）。
- **条件性结论被写成"无条件"**：
  - $\epsilon_{\rm mem}<1/2$ 锁定只在坐标平面上被严格证明（A03、C12）；
  - Thm 3.15 是条件定理（C13）；
  - B.1(c) 的递推条件有误（E22）；
  - Thm 6.8 声称的"严格凸"不成立（G33）；
  - Thm 5.14(iv) 存在反例（F29）。

  这些问题在数值上大概率不影响结论本身。
- **确认的错误**：
  - (3.22) 两项符号都反了，标度也不一致（B10、B11）；
  - 层间链路的类型不一致（B09）；
  - Protocol 1B 会给出错误的 UNSAT，也会发生诱饵污染（D15、D16）；
  - 旋节断裂阈值的常数有误（D17）；
  - AG-MG 的头条数字有问题（A05、D14、D18、H36）：区间与自己的表格不符，静态 / 1 槽列违反下界，没有按计算量归一（归一后约 4–29×），热启动并非与体积无关；
  - 复杂度标签有误（A04、E19、E20、E21、E24）：PSPACE 需要长度界，"捕获全部 P"不成立，"有向可达"实为无向，2-XOR 属于 L，Table 7 把下界写成了 Θ；
  - Thm 6.10 的 Gibbs 测度不可归一（H37）；
  - $\lambda_{\rm gauge}$ 是每条边的量，不是全局谱隙；(6.5) 需要 $b_1=0$（G34、G35）；
  - Dyck 构造、GFRB 和 Thm 5.6 的证明各有缺口（F30、F31、E23）；
  - "自旋玻璃 NP 难"没有证明（A06）；
  - Def 5.1 没有给出转移函数（E25）；
  - E5 定义不足（F32）；
  - 不可复现（A08）；
  - 反模糊的基线是解析构造的，而且这种效应并非 Higgs 独有（A07、F28）。
- **大概率不受影响**：Table 3 的路由基准（走廊都是简单路径）、Table 10（无门系统）、2 槽 AG-MG 的两网格收敛率。

## 7. 可选的后续方向

以下方向均未开始，需要用户确认。

1. **实现 Gate 0 参考求解器**。论文 Table 13 把它定义为统一的 FP64/FP32 参考实现，用来复现单元恒等式和 Table 12 的不变量。上一轮回复的结尾已提议过这一项，用户尚未回应。
   - 模块清单和建议的回归测试见 `paper-notes-zh.md` §9。
   - **动手前**，要先和用户确定 §7.5 中的规格缺口怎么补，至少包括：
     - 层间链路的类型（B09）；
     - 积分器、步长和数制（E25）；
     - Protocol 1B 的游走语义（D15）；
     - AG-MG 的平滑器与测量协议。
   - 还要先和用户确定语言和技术栈（建议 Python + NumPy 起步，与现有脚本一致）。
   - 复核脚本中有不少可以直接改写成测试，例如：
     - `scripts/V4_routing_protocol/protocol1b.py`（Algorithm 1 的逐行实现）；
     - `scripts/V5_multigrid_speedups/pf.py`（π 通量算子）；
     - `scripts/V8_learning/hess_lib.py`（完整的 Hessian）。
2. **复核剩余的 121 个次要 / 排版问题**。清单见 `first-round-concerns.md`。可以套用 `workflows/round2-verify-concerns.js` 的结构（按主题分组，每组一个怀疑者）；需要 PDF 和逐页文本。
3. **若用户是论文作者**：可以根据 §7 起草勘误或修订清单。很多问题有直接的修法：
   - 翻转 (3.22) 的符号；
   - 改正 B.1(c) 的递推条件；
   - 声明 Protocol 1B 的游走语义，或改为允许回到 $s$；
   - 采样时冻结门 logit；
   - 把加速比按计算量归一；
   - 修正复杂度标签；
   - 补上 Thm 5.18 的证明，或者删去该定理。
4. **把解读做成可分享的网页**（artifact）。上一轮回复中已提议过，用户尚未回应。
5. **把 PDF 加入仓库**，便于今后核对原文。需要用户同意。

## 8. 新会话如何接手

```bash
cd /home/user/4D-CTF   # 或者自行 clone 后：git checkout claude/optimistic-cori-3vobey
git log --oneline -5    # 应能看到 a4d8345 及其之后加入本文件的提交
pip install numpy scipy sympy networkx   # 本会话的版本：numpy 2.5.3、scipy 1.18.1、sympy 1.14.0、networkx 3.7，Python 3.13
python3 -I docs/paper-review/scripts/V4_routing_protocol/d15_d16_examples.py   # 冒烟测试，几秒内完成
```

冒烟测试的预期输出：例 1 中 $K_m=2/4/120$ 都报 UNSAT（$K_m=1$ 报 OVERFLOW），而无限制 BFS 找到有效游走 `[0, 2, 3, 0, 1]`；例 2 同样报 UNSAT；最后是 D16 的"棒棒糖"例子，被打开的子图里存在 $M=+0.3333$ 的错误游走。

本会话中 scipy、sympy 和 networkx 是用 pip 临时装的，新容器里可能需要重装。PDF 工具 `pdftotext` 和 `pdftoppm` 在本容器中已经存在。

**可以直接粘贴给新会话的开场提示**：

```text
请先阅读 docs/HANDOFF.md（上下文交接快照），再读 docs/paper-notes-zh.md 的 §0 和 §7。
我们之前对《4D-CTF v1.1》论文做了两轮多代理审阅，结果已在仓库中。
接下来我想：<在这里写下一步，例如"开始实现 Gate 0 参考求解器"或"复核剩余的次要问题">。
```

## 9. 过程备忘

这些信息有助于估算重跑的成本。

- **第一轮**：8 个阅读代理，每个负责一段正文和对应的附录证明。产出包括结构化 JSON 和英文长笔记，并经过覆盖率检查：76 个编号条目，0 个遗漏。运行统计：约 177 分钟、约 207 万 subagent token、587 次工具调用。
- **第二轮**：8 个怀疑者，每组一个，并发度为 2。中途容器重启过一次，用 `resumeFromRunId` 续跑时，已完成的 2 组直接命中缓存。续跑那次运行的统计：约 93 分钟、约 149 万 subagent token、280 次工具调用。
- **整理 §7 时**，又亲自重跑了 7 个关键脚本，结果都一致：
  - `d15_d16_examples.py`、`d15_khom.py`；
  - `b10_sympy_continuum.py`；
  - `h37_q_normalizability.py`；
  - `check_G33.py`；
  - `d14_twogrid.py`；
  - `e20_grid2.py`。
- **记号约定**：裁决分为 "confirmed" 和 "partially confirmed"。即使是 "confirmed"，复核者也可能修正了原问题的细节；一律以 `verdicts-en.md` 中的 *corrected statement* 为准。
