## 第 4 章 路由协议 1B：声明域内的正确性定理、读出修复与旋节阈值

本章处理评审条目 D15、D16、D17 以及 A04 中关于鸽巢界的附注，覆盖 v2.0 §5 的全部五条与 §9 接口表的 IF3、IF4 两行，并修订 v1.1 的 Algorithm 1、Thm 4.2、Thm 4.3、Prop 4.4(i)、Thm 5.4(ii) 与 App. A.15、A.16、B.2 中的相应陈述。v2.0 引入的声明域 $\mathcal D$ 正是 D15 所要求的修复方向：协议只对“自 $s$ 出发、不返回 $s$、首达 $t$ 即止”的游走作断言。本章把这一语义写成可证明的定理，并补齐 v2.0 未写出的部分。新内容如下：

1. **形式模型（§4.1）.** 受限覆叠图 $\widetilde{\mathcal G}_{\mathcal D}$、域内游走与 $K_{\rm hom}(\mathcal D)$。若 v1.1 的 $K_{\rm hom}$ 把 $t$ 计入，则 $K_{\rm hom}(\mathcal D)\le K_{\rm hom}^{\rm v1.1}$，620 个随机实例中有 485 个严格小于；若不计入 $t$，该不等式可以反向。
2. **正确性（§4.2）.**
   - 可靠性对任意 $K_m$ 成立。
   - 在同步跳节拍 (H5) 下：无溢出时 UNSAT_IN_DOMAIN 精确且 SAT 链最短，从而对任意 $K_m$ 零伪 UNSAT。去掉 (H5) 时零伪 UNSAT 可失效。
   - 溢出当且仅当 $K_m<K_{\rm hom}(\mathcal D)$（v1.1 的 $t$ 规则）或 $K_m<K'_{\rm hom}(\mathcal D)$（$t$ 只锁存 $g_{\rm target}$ 的改进规则）。
   - 改进规则下，SAT 当且仅当 $t$ 的某个邻居在 $H-1$ 跳内锁存了目标的前像。“溢出不掩蔽存活 SAT”只在此规则下成立。
   - 关闭 absorbed-$t$ 或 no-$s$-return，等价于加悬挂顶点后在开启两开关的域内求解（命题 4.10）。
   - 定义 4.5 的槽分配允许写入任一空槽。在 v2.0 按头分块的 mem 联络上，这需要顶点内的跨头写入，v2.0 未定义；若只写同号头，协议退化为 $K_m=1$。
3. **鸽巢界（§4.3）.** 只在“传输寄存器模型”内成立。最坏情形下在瓶颈族上是紧的；逐实例的必要条件是 $K_mT\deg(t)\ge|R_{\mathcal D}(t)|$，而 $K_mT\ge K_{\rm hom}(\mathcal D)$ 不是逐实例必要条件。它不是问题的复杂度下界（A04）。
4. **共振谱（§4.4）.**
   - $d_m=8$ 指针子群的谱隙是 $(5/8,1)$，不是 $(3/4,1)$；$\tau=0.875$ 仍能分离。
   - 精细正交半径只依赖 $y=d_m(1-\tau)$，最大值为 $(\sqrt{42}-\sqrt6)/3\approx1.344$。IF3 的 $d_F\le0.50$ 对 $d_m\in\{6,8,16\}$ 都足够；建议 $\tau^{(16)}=29/32$。
5. **读出（§4.5，D16）.**
   - 追踪游走若非简单，开启边集必含更短的错积游走与受挫环。在单环棒棒糖上，v1.1 第 20 行的门级读出必然给出捷径的积，而不是 $g_{\rm target}$。
   - 路径有序读出可用时分方式物理实现；槽级门需要 v2.0 没有的跨头耦合。
   - 列出 8 字段证书必须包含的内容。
6. **IF4（§4.6）.** 证明 SAT 的三条重验规则（两种升级判词都须清除“最短”标志），并补上 v2.0 缺失的 UNSAT_IN_DOMAIN 重验规则。
7. **乘序（§4.7）.** 反向边必须左乘更新；跨边 token 流的路径积为 $R_3R_4R_1R_2$，$g_{\rm target}$ 的语义须由作者声明。
8. **机制 1A（§4.8，D17）.**
   - 证明 $G$ 的单峰性，由此得到精确的不稳定窗口 $(\mu_r,\mu_c)$。
   - 给出失稳存在的充分条件与必要条件；失稳次序由 $\Delta^2/L^2$ 决定。
   - v1.1 显式阈值的偏差方向不定。
   - $\mu\to0$ 时的全局极小点：$w_{\min}=0$ 时为单边塌缩，$w_{\min}>0$ 时全部关闭。

全部脚本位于 `scripts/T4/`，运行方式为 `OMP_NUM_THREADS=1 python3 -I <file>.py`；正文引用的数字均为脚本的实际输出。`scripts/T4/check_referee_*.py` 是审稿时新增的独立核验，均不调用 `scripts/T4/t4_lib.py`。其中 `scripts/T4/check_referee_protocol.py` 随机化前沿次序与邻居次序，并覆盖 $d_m=8$ 的 $\rho_8(S_5)$ 与 $\rho(S_7)$；`scripts/T4/check_referee_supplement.py` 补充核验三件事：棒棒糖读出的闭式（定理 4.16）、IF4 重验后的“最短”标志（定义 4.18）、按头分配槽的语义（定义 4.5 后的说明）。

---

### 4.1 形式模型

**定义 4.1（群标号图与乘序约定）**【已证明】
- *图与指针群.* $\Gamma=(V,E)$ 为有限无向简单图。指针群 $G\subset B_d^+$ 由 $\rho_d(\sigma)=\mathrm{blockdiag}(P_\sigma,I_{d-n-1},\operatorname{sgn}\sigma)$ 给出，其中 $\sigma\in S_n$，$(P_\sigma)_{\sigma(i),i}=1$。合成约定为 $(\sigma\pi)(i)=\sigma(\pi(i))$，故 $\rho(\sigma\pi)=\rho(\sigma)\rho(\pi)$。默认取 v2.0 §2.2 的无符号指针子群 $\rho(S_{d-1})$；$d_m=6$ 时即为 $\rho(S_5)$。
- *边标号.* 每条边 $\{u,v\}\in E$ 带标号 $U_{vu}\in G$，表示 $u\to v$ 的输运，且 $U_{uv}=U_{vu}^T=U_{vu}^{-1}$。
- *游走积.* 游走 $W=(v_0,\dots,v_L)$ 的积为 $\Pi(W):=U_{v_Lv_{L-1}}\cdots U_{v_1v_0}$（左乘输运）。这与 Algorithm 1 第 6 行 $Q_{\rm in}\leftarrow U_{vu}\Phi_u$ 及 v2.0 §5 第 3 条一致。
- *共振.* $\mathcal M(P,Q)=\mathrm{tr}(P^TQ)/d$。

在 `scripts/T4/t4_lib.py` 中，协议所用的乘法表与 $\mathcal M$ 表都由矩阵直接生成；参照 BFS 与穷举只用置换合成，两者互相独立。`scripts/T4/check_referee_protocol.py` 另写了一套实现：协议只用矩阵与浮点阈值，参照只用置换。

**数值核验**（`scripts/T4/check_order.py`）：用置换算术沿父指针链重算每个槽帧，结果与槽帧一致，违例 0/52115。

**定义 4.2（声明域、域内游走与受限覆叠图）**【需作者补充定义】 声明域为 $\mathcal D=(v_{\rm snap},s,t,g_{\rm target},H,\text{absorbed-}t,\text{no-}s\text{-return},K_m)$，其中 $s\ne t$；$\Gamma=\Gamma(v_{\rm snap})$ 为快照版本表 $\mathcal E^{(v_{\rm snap})}$ 中的边与标号。
- (i) *域内游走*：$W=(v_0,\dots,v_L)$，满足
  - $v_0=s$，$v_L=t$，$1\le L\le H$；
  - no-$s$-return：$k\ge1$ 时 $v_k\ne s$；
  - absorbed-$t$：$k<L$ 时 $v_k\ne t$。

  实例为“域内 SAT”，当且仅当存在域内游走 $W$ 使 $\Pi(W)=g_{\rm target}$。
- (ii) *受限覆叠图* $\widetilde{\mathcal G}_{\mathcal D}$：顶点集 $V\times G$。对 $\{u,v\}\in E$，当 $u\ne t$ 且 $v\ne s$ 时有弧 $(u,g)\to(v,U_{vu}g)$。这正是 v1.1 App. A.16(2) 实际使用的图。
- (iii) $R_{\mathcal D}(v):=\{g:\ (v,g)$ 在 $\widetilde{\mathcal G}_{\mathcal D}$ 中自 $(s,I)$ 经 $\le H$ 条弧可达$\}$。$\mathrm{dist}_{\mathcal D}(v,g)$ 为相应的最短弧数。

$K_m$ 是资源参数而非语义参数：域内真值与 $K_m$ 无关，只有协议的输出依赖 $K_m$。v2.0 的 $\mathcal D$ 未排除 $s=t$。此时 Algorithm 1 第 4 行使 $(s,1)$ 永不展开：$g_{\rm target}=I$ 时输出长为 0 的 SAT 链，其余目标输出 UNSAT_IN_DOMAIN，而按 (i) 不存在任何域内游走。因此接口层必须拒绝 $s=t$，或另行定义 $L=0$ 的查询。v2.0 把两个开关列为 $\mathcal D$ 的字段，但未说明能否关闭。本章的定理针对两开关都开启的情形，即 Algorithm 1 第 4、5 行；关闭的情形由命题 4.10 化归到开启的情形，算法无需改写。

**数值核验**（`scripts/T4/check_referee_protocol.py` C 部分）：在 $s=t=0$ 上，$g_{\rm target}=I$ 时输出 `SAT, chain length 0`，$g_{\rm target}=(01)$ 时输出 `UNSAT_IN_DOMAIN`。

**对 v2.0 的修改建议.** §5 第 4 条“声明域 $\mathcal D$”之后补写：

> “域内游走：自 $s$ 出发、此后不再进入 $s$、首次到达 $t$ 即终止、长度 $1\le L\le H$，且 $s\ne t$；`UNSAT_IN_DOMAIN` 只对这类游走作断言。两个开关关闭时的语义按命题 4.10 用悬挂顶点实现。”

**引理 4.3（域内游走与覆叠路径的双射）**【已证明】 映射 $W\mapsto\big((v_k,\Pi(W_{\le k}))\big)_{k=0}^{L}$ 是双射。它把长为 $L$ 的域内游走一一对应到 $\widetilde{\mathcal G}_{\mathcal D}$ 中满足以下条件的路径（覆叠图中的游走，允许重复状态）：自 $(s,I)$ 出发，长为 $L$，终点在 $\{t\}\times G$。路径的终点为 $(t,\Pi(W))$。因此：
- 域内 SAT $\iff g_{\rm target}\in R_{\mathcal D}(t)$；
- 最短域内见证的长度等于 $\mathrm{dist}_{\mathcal D}(t,g_{\rm target})$。

**证明.** 由 $\Pi(W_{\le k+1})=U_{v_{k+1}v_k}\Pi(W_{\le k})$，相邻状态之间的弧存在，当且仅当 $\{v_k,v_{k+1}\}\in E$、$v_k\ne t$、$v_{k+1}\ne s$，这恰是域内条件对相邻两点的要求。反之，$\widetilde{\mathcal G}_{\mathcal D}$ 中的路径不能离开 $t$（$t$ 无出弧），也不能进入 $s$（$s$ 无入弧），故其底投影是域内游走。底投影即为逆映射。∎

**数值核验**（`scripts/T4/check_protocol_domain.py`）：见定理 4.7。在 $G(8,11)$、$H=7$ 上，把 $\widetilde{\mathcal G}_{\mathcal D}$ 上的 BFS 与全部域内游走的穷举对照，失配为 0/120。

**对 v2.0 的修改建议.** §5 第 1 条与 §10.1 中“与符号 $(v,g)$ BFS 对照”的 BFS，须明确在 $\widetilde{\mathcal G}_{\mathcal D}$ 上进行：用左作用，删去进入 $s$ 的弧与离开 $t$ 的弧。

**定义 4.4（域内同伦重数）**【需作者补充定义】 令 $K_{\rm hom}(\mathcal D):=\max_{v\in V}|R_{\mathcal D}(v)|$，$K'_{\rm hom}(\mathcal D):=\max_{v\ne t}|R_{\mathcal D}(v)|$。

v1.1 Thm 4.3 的 $K^{\rm v1.1}_{\rm hom}(i)$ 统计“$t$-回避游走”到达 $i$ 的不同群元，这类游走允许重入 $s$。对 $i=t$，这一定义字面上不成立。
- 若把 $t$ 计入（到 $t$ 的游走在 $t$ 处吸收）：每个域内前缀都是这样的游走，故对一切 $v$ 有 $R_{\mathcal D}(v)\subseteq R^{\rm v1.1}(v)$，从而 $K_{\rm hom}(\mathcal D)\le K_{\rm hom}^{\rm v1.1}$。
- 若不计入 $t$：只有 $K'_{\rm hom}(\mathcal D)\le K^{\rm v1.1}_{\rm hom}$，而 $K_{\rm hom}(\mathcal D)$ 可以更大（例 (6b)：5 对 1）。

v2.0 §5 第 5 条只写“$K_{\rm hom}$”，未说明采用哪个定义。

**数值核验**（`scripts/T4/check_protocol_domain.py`；`scripts/T4/check_referee_protocol.py` D 部分）：
- 五个随机族中，$K_{\rm hom}(\mathcal D)<K_{\rm hom}^{\rm v1.1}$（计入 $t$）的实例数依次为 107/150、113/150、74/100、92/100、99/120，合计 485/620；从未出现大于。
- 不计入 $t$ 时，$G(10,14)$、$H=8$ 上 $K_{\rm hom}(\mathcal D)$ 更大的有 35/120。

**对 v2.0 的修改建议.** §5 第 5 条的 $K_{\rm hom}$ 一律改为 $K_{\rm hom}(\mathcal D)$（max 含 $t$），并注明它不超过计入 $t$ 的 v1.1 定义。

**定义 4.5（Protocol 1B 在 $\mathcal D$ 上的语义）**【需作者补充定义】

*状态与初始化.* 每个顶点至多 $K_m$ 个一次写入槽，槽内存帧 $\Phi$ 与父指针。初始化时 $(s,1)$ 存 $I$，前沿 $F_0=\{(s,1)\}$。

*推进.* 对 $\ell=0,\dots,H-1$，取 $F_\ell$ 中 $u\ne t$ 的每个槽，以及每个 $v\in N(u)\setminus\{s\}$，令 $Q=U_{vu}\Phi_u$：
- 若 $\max_k\mathcal M(\Phi_v^{(k)},Q)>\tau$，作为重复丢弃；
- 否则，若 $v$ 的已占槽数 $<K_m$，锁存 $\mathrm{Snap}(Q)$ 及父指针，并把新槽放入 $F_{\ell+1}$；
- 否则，记录一次丢弃 $(\ell+1,v,Q)$，并置 overflow $\leftarrow$ true。

这就是 v1.1 Algorithm 1 第 1–17 行。分析中所说槽的“跳数”，指它所进入的前沿的下标：放入 $F_{\ell+1}$ 的槽，跳数为 $\ell+1$。

*$t$ 规则.* v1.1 规则对 $t$ 与其他顶点同样处理。改进规则在 $v=t$ 时直接丢弃 $\mathcal M(Q,g_{\rm target})\le\tau$ 的到达，且不记为溢出。

*三态输出.*
- 若 $t$ 有槽满足 $\mathcal M(\Phi_t^{(k)},g_{\rm target})>\tau$，则输出 SAT，证书为该槽的父指针链；此时不论是否溢出。
- 否则，若 overflow $=$ false，输出 UNSAT_IN_DOMAIN。
- 否则输出 OVERFLOW_INCOMPLETE。

*假设.*
- (H1) 标号精确属于 $G$，且 $\max_{g\ne h\in G}\mathcal M(g,h)<\tau<1$。
- (H2) $\mathrm{Snap}$ 在 $G$ 上为恒等。
- (H3) overflow 是所有顶点、所有跳上丢弃事件的全局“或”，并在判定前汇总完毕。
- (H4) 非重复到达未被锁存，只可能源于有记录的丢弃，即不存在丢包或超时。
- (H5) *同步跳节拍*：第 $\ell+1$ 跳的任何提议，都在第 $\ell$ 跳的全部提议处理完毕之后处理；同一跳内的次序任意。Algorithm 1 的外层循环逐跳处理 $F_\ell$，按构造满足 (H5)；需要另行保证 (H5) 的是物理实现或异步实现。

在 (H1)(H2) 下，对 $P,Q\in G$ 有 $\mathcal M(P,Q)>\tau\iff P=Q$。本定义的实现即 `scripts/T4/t4_lib.py` 中的 `protocol1b`。

*关于“无时间戳”.* 在 (H5) 下，跳数由全局节拍计数给出，槽内无需存储时间戳。槽为一次写入，且父槽严格先于子槽锁存，所以指针链无环。v2.0 所称的“无时间戳态内父槽指针”在此意义下成立。但 (H5) 不可省略：若按任意全局次序处理，即使保留跳计数以执行 $H$ 界，经长路径先到的元也会使经短路径后到的同一元被判为重复；其后继在剩余跳数内丢失，于是出现无溢出的伪 UNSAT。

*槽分配与按头耦合*【需作者补充定义】. 定义 4.5 允许经 $u$ 的任一槽到达的元写入 $v$ 的任一空槽。v2.0 §2.2 的 mem 联络 $\mathrm{blockdiag}(\{U^{{\rm mem},(k)}_{ij}\}_{k=1}^{K_m})$ 只沿同号头输运，所以这种分配在物理上需要顶点内的跨头写入，而 v2.0 没有定义这一操作。若只允许写入到达的同号头，则所有槽都留在 $(s,1)$ 所在的头上，协议与 $K_m=1$ 完全相同，定理 4.8 随之失效。例：菱形 $s$–$\{a,b\}$–$c$–$t$，$U_{bs}=(01)$，其余标号为 $I$，$H=3$。此时 $K_{\rm hom}(\mathcal D)=2$；取 $K_m=2$，任意空槽分配无溢出，同号头分配则在 $c$ 处溢出。本章的定理都针对定义 4.5 的分配方式。

**数值核验**（`scripts/T4/check_referee_protocol.py` F 部分；`scripts/T4/check_referee_supplement.py` C 部分）：
- *异步次序.* $G(10,14)$、$H=7$、$K_m=120$，目标均为域内可达。随机全局次序下，897 次运行出现伪 UNSAT_IN_DOMAIN 33 次；864 次 SAT 中有 20 次链长不是最短。同步实现的失败为 0。
- *同号头分配.* 菱形例中 $K_m=K_{\rm hom}(\mathcal D)=2$：任意空槽分配两个目标都输出 SAT 且无溢出；同号头分配两个目标都溢出，$g_{\rm target}=(01)$ 时输出 OVERFLOW_INCOMPLETE。在随机 $G(10,14)$、$H=7$、$K_m=K_{\rm hom}(\mathcal D)$ 的 200 次运行中，任意空槽分配溢出 0 次；同号头分配溢出 197 次，恰为 $K_{\rm hom}(\mathcal D)\ge2$ 的实例数。同号头运行的输出与 $K_m=1$ 运行相同，计 200/200。

**对 v2.0 的修改建议.** v2.0 没有写出 (H3)(H4)(H5)、$t$ 规则，也没有写出溢出记录的内容，§5 第 4 条应补写这些项。§5 第 1 条的“无时间戳”须改为：“在全局同步跳节拍下无需时间戳；异步实现须另行保证按跳处理，否则零伪 `UNSAT` 不成立”。此外须说明槽分配如何实现：若到达元可写入 $v$ 的任一空槽，须定义顶点内的跨头写入；若只写同号头，则容量退化为 $K_m=1$。

---

### 4.2 正确性

**定理 4.6（可靠性）**【已证明】 设 (H1)(H2) 成立。对任意 $K_m\ge1$、任一 $t$ 规则，无论是否溢出：
- (a) 设槽 $(v,k)$ 在第 $\ell$ 跳锁存，其父指针链为 $(s,1)=(v_0,k_0),\dots,(v_\ell,k_\ell)=(v,k)$，底投影为 $W$。则 $j\ge1$ 时 $v_j\ne s$，$j<\ell$ 时 $v_j\ne t$，且 $\Phi_v^{(k)}=\Pi(W)$。
- (b) 同一顶点的各槽两两不同；链上的状态 $(v_j,\Phi_j)$ 两两不同。
- (c) 若输出 SAT，则证书链是长为 $\ell\le H$ 的域内游走，且 $\Pi(W)=g_{\rm target}$ 精确成立。
- (d) overflow 标志为真时永不输出 UNSAT_IN_DOMAIN；若 (H3) 成立，任一次丢弃都会使该标志为真。

**证明.**
- (a) 对 $\ell$ 归纳。第 $\ell+1$ 跳锁存的槽由某个 $(u,k_u)\in F_\ell$ 产生，其中 $u\ne t$（第 4 行），$v\ne s$（第 5 行）。由 (H2) 得 $\Phi_v=U_{vu}\Phi_u$；由归纳假设 $\Phi_u=\Pi(W_u)$，故 $\Phi_v=\Pi(W_uv)$。父槽跳数为 $\ell$，而跳数为 0 的槽只有 $(s,1)$，所以链经 $\ell+1$ 步终止于 $(s,1)$。链上的非末端点都曾作为前沿被展开，故不等于 $t$。
- (b) 新元只有在对所有已占槽都满足 $\mathcal M\le\tau$ 时才被锁存，由 (H1) 它与这些槽都不同。链上跳数依次为 $0,1,\dots,\ell$，严格递增，所以各状态落在不同的槽中；同一顶点的不同槽存不同的元。
- (c) 由 (H1)，$\mathcal M(\Phi_t,g_{\rm target})>\tau$ 蕴含 $\Phi_t=g_{\rm target}$。再由 (a) 得结论。
- (d) 由输出规则；后半句即 (H3)。∎

**数值核验**（`scripts/T4/check_protocol_domain.py`；`scripts/T4/check_referee_protocol.py` A 部分）：
- 五个随机 $S_5$ 族，取 $K_m\in\{120,24,8,4,2,1\}$ 与两种 $t$ 规则，共 7440 次运行。每条 SAT 链都用独立的置换算术核对：起点与终点、不回 $s$、不提前经过 $t$、长度、邻接关系、乘积。不可靠的链为 0。
- 独立实现、随机次序下共 2280 次运行，含 $\rho_8(S_5)$ 与 $\rho(S_7)\subset B_8^+$（$\tau=0.875$）。不可靠的链为 0。
- 棒棒糖例（D16）输出 SAT，链为 `[0, 2, 3, 4, 2, 1]`；它可靠，但不是简单路。

**对 v2.0 的修改建议.** §5 第 4 条“零伪 `UNSAT`”之前补一句：

> “`SAT` 证书链对任意 $K_m$ 都是域内游走，其积精确等于 $g_{\rm target}$，不论是否溢出。”

**定理 4.7（域内完备性、最短性与零伪 UNSAT）**【已证明】 设 (H1)–(H5) 成立。
- (a) 若运行结束时 overflow $=$ false，则每个顶点 $v$ 锁存的元集恰为 $R_{\mathcal D}(v)$（改进规则下要求 $v\ne t$），且槽的跳数等于 $\mathrm{dist}_{\mathcal D}(v,\Phi)$。改进规则下，$t$ 的槽集为 $R_{\mathcal D}(t)\cap\{g_{\rm target}\}$。
- (b) 在 (a) 的条件下，输出 SAT 当且仅当实例域内 SAT；否则输出 UNSAT_IN_DOMAIN。
- (c) 在 (a) 的条件下，若输出 SAT，则证书链是最短域内见证。
- (d) *零伪 UNSAT.* 对任意 $K_m\ge1$，输出 UNSAT_IN_DOMAIN 蕴含 $g_{\rm target}\notin R_{\mathcal D}(t)$。

*溢出标志必须记录什么.* “overflow $=$ false”必须证明没有任何非重复到达被拒绝。Algorithm 1 第 13 行恰在“非重复到达遇到 $K_m$ 个槽全满”时置位，所以它的规则是足够的，但有两个前提：
- (i) 标志是全局“或”。在 v1.1 $t$ 规则下，它必须包括 $t$ 上的丢弃；否则命题 4.9 的例 (6b) 会给出伪 UNSAT。
- (ii) 没有其他丢失途径，即 (H4)。

为便于审计，证书至少应记录丢弃计数与最大占用，最好记录完整的丢弃表 $(\ell,v,g)$。

**证明.** 对 $\ell$ 归纳证明命题 $A_\ell$：跳数 $\le\ell$ 的已锁存状态集恰为 $\{(v,g):\mathrm{dist}_{\mathcal D}(v,g)\le\ell\}$，且 $F_\ell$ 恰为距离等于 $\ell$ 的状态集。改进规则下，$t$ 处的集合取与 $\{g_{\rm target}\}$ 的交。
- $A_0$ 显然成立。
- 设 $A_\ell$ 成立，取距离为 $\ell+1$ 的状态 $y$，它是某条弧 $x\to y$ 的终点，且 $\mathrm{dist}(x)=\ell$。由 $A_\ell$，$x\in F_\ell$；弧存在说明 $x$ 的底点 $\ne t$。所以 $x$ 在第 $\ell$ 跳被展开并提出 $y$。由 (H5) 与 $A_\ell$，$y$ 不在更早的跳锁存，所以它或已在本跳锁存（重复），或此时被锁存；后一情形不会丢弃，因为 overflow $=$ false。
- 反之，第 $\ell+1$ 跳锁存的状态是某个距离为 $\ell$ 的状态的出弧终点，所以其距离 $\le\ell+1$。若其距离 $\le\ell$，由 $A_\ell$ 它早已锁存，这次到达应为重复，矛盾。
- 改进规则下，$t$ 的槽从不展开（第 4 行），所以丢弃 $t$ 处的非目标到达不影响其他顶点。

$A_H$ 即 (a)。(b) 由引理 4.3 得到。(c)：$g_{\rm target}$ 所在槽的跳数等于 $\mathrm{dist}_{\mathcal D}(t,g_{\rm target})$，而链长等于跳数（定理 4.6(a)）。(d)：UNSAT_IN_DOMAIN 只在 overflow $=$ false 时输出，再用 (b)。∎

**数值核验**（`scripts/T4/check_protocol_domain.py`；`scripts/T4/check_referee_protocol.py` A 部分）：
- *总体.* 7440 次运行中：无溢出时与参照 BFS 不一致 0 次；SAT 链长不等于最短距离 0 次；伪 UNSAT 0 次。$K_m=120$ 时与 $\widetilde{\mathcal G}_{\mathcal D}$ 上 BFS 的失配为 0/620。
- *独立实现.* 2280 次随机次序运行中，伪 UNSAT、无溢出时的不精确、非最短都是 0；无溢出时逐顶点核对锁存集与跳数，失配也是 0。
- *v1.1 反例 1（重入 $s$）.* 无限制见证为 `[0, 2, 3, 0, 1]`；穷举得到 $t$ 处的域内积只有 $\{I\}$，$K_{\rm hom}(\mathcal D)=2$。$K_m=2,4,120$ 时输出 UNSAT_IN_DOMAIN（overflow=False）；$K_m=1$ 时输出 OVERFLOW_INCOMPLETE。
- *v1.1 反例 2（穿越 $t$）.* 无限制见证为 `[0, 1, 2, 3, 1]`，$K_{\rm hom}(\mathcal D)=1$；所有 $K_m$ 都输出 UNSAT_IN_DOMAIN。
- *随机族中的域外见证.* $K_m=120$ 的 UNSAT_IN_DOMAIN 判决中，存在无限制（域外）见证的比例依次为 8/63、29/57、13/18、0/36（4×4 网格）、11/46。所以 UNSAT_IN_DOMAIN 只能读作域内断言。

**对 v2.0 的修改建议.** §5 第 4 条中关于三态证书的一句改为：

> “`SAT`：证书链为域内游走且积精确等于 $g_{\rm target}$，对任意 $K_m$ 成立。`UNSAT_IN_DOMAIN`：仅当全局溢出标志为假时输出；在同步跳节拍下，此时判定在受限覆叠图 $\widetilde{\mathcal G}_{\mathcal D}$ 上精确，且 `SAT` 链为最短域内见证。`OVERFLOW_INCOMPLETE`：不作断言。‘零伪 `UNSAT`’只指域内语义；对重入 $s$ 或穿越 $t$ 的游走，`UNSAT_IN_DOMAIN` 不作断言（D15）。”

**定理 4.8（$K_m\ge K_{\rm hom}(\mathcal D)$ 蕴含无溢出）**【已证明】 设 (H1)–(H4) 成立。
- (a) 若在 v1.1 $t$ 规则下 $K_m\ge K_{\rm hom}(\mathcal D)$，或在改进规则下 $K_m\ge K'_{\rm hom}(\mathcal D)$，则不发生溢出。这一步不需要 (H5)；再加上 (H5)，定理 4.7 的全部结论成立。$K_m\ge|G|$ 总是足够。
- (b) 若 v1.1 Thm 4.3(3) 的 $K_{\rm hom}^{\rm v1.1}$ 把 $t$ 计入，则其假设（$K_m\ge K_{\rm hom}^{\rm v1.1}$ 或 $K_m\ge|G|$）蕴含 (a)，所以 v1.1 中“无溢出”这一部分成立。但其结论只对域内游走成立：对重入 $s$ 的 $t$-回避游走（反例 1）和穿越 $t$ 的游走（反例 2），结论都不成立。若不计入 $t$，则在 v1.1 $t$ 规则下 $K_m\ge K^{\rm v1.1}_{\rm hom}$ 不蕴含无溢出（例 (6b)）。

**证明.** 每次锁存的元都是某条长 $\le H$ 的域内游走的积，故属于 $R_{\mathcal D}(v)$。若 $v$ 处出现非重复到达而槽已满，则 $v$ 已存 $K_m$ 个 $R_{\mathcal D}(v)$ 中的元，且到达元是第 $K_m+1$ 个，所以 $|R_{\mathcal D}(v)|>K_m$，与假设矛盾（改进规则下 $t$ 至多存一个元，不会溢出）。这一论证不涉及处理次序。(b) 由定义 4.4 后的讨论得到。∎

**数值核验**（`scripts/T4/check_protocol_domain.py`；`scripts/T4/check_referee_protocol.py` D 部分）：
- 关系“溢出 $\iff K_m<K_{\rm hom}(\mathcal D)$”（v1.1 规则）与“溢出 $\iff K_m<K'_{\rm hom}(\mathcal D)$”（改进规则）各在 3720 次运行上检验，违例均为 0；独立实现的 2280 次运行中也是 0。
- 五族 $K_{\rm hom}(\mathcal D)$ 的五数概括依次为 `[1, 8, 16, 24, 110]`、`[1, 20, 31, 59, 120]`、`[1, 75, 100, 114, 120]`、`[57, 80, 87, 91, 98]`、`[1, 8, 12, 19, 63]`。4×4 网格族在 $K_m=1$ 时 100/100 溢出。
- 不计入 $t$ 的读法：在 $K_{\rm hom}(\mathcal D)$ 更大的 35 个实例上，取 $K_m$ 等于这个 v1.1 值，v1.1 规则 35/35 溢出。例 (6b) 中 $K^{\rm v1.1}_{\rm hom}$ 不计 $t$ 时为 1，$K_m=1$ 输出 OVERFLOW_INCOMPLETE。

**对 v2.0 的修改建议.**
- v1.1 Thm 4.3(3) 与 Prop 4.4(i) 中的“在所有图上单遍精确（$K_m=|G|=120$）”改为“在所有图上对**域内游走**单遍精确”。
- v1.1 Prop 4.4(i) 的“$K_{\rm hom}>K_m$ 时如实给出 ABSTAIN/OVERFLOW”不成立，应改为：“v1.1 $t$ 规则下，溢出标志置位当且仅当 $K_m<K_{\rm hom}(\mathcal D)$；即使溢出，只要 $t$ 已锁存 $g_{\rm target}$，输出仍为（可靠的）SAT；未溢出时输出精确的 SAT 或 UNSAT_IN_DOMAIN。”数值上，在 $K_m<K^{\rm v1.1}_{\rm hom}$ 的 569 次运行中，输出 SAT 114 次（其中 88 次溢出标志已置位），输出 UNSAT_IN_DOMAIN 17 次；完全无溢出的 43 次（`scripts/T4/check_referee_protocol.py` D 部分）。
- v1.1 Thm 5.4(ii) 中“两种局部机制解所有实例”改为：“Protocol 1B 在 $K_m\ge K_{\rm hom}(\mathcal D)$ 时精确判定域内问题；机制 1A 的完备性未证明（§4.8）。”

**命题 4.9（溢出的精确刻画与“不掩蔽”）**【v2.0 原陈述有误，已更正】 设 (H1)–(H5) 成立。
- (a) v1.1 规则下，overflow $=$ false $\iff K_m\ge K_{\rm hom}(\mathcal D)$；改进规则下，overflow $=$ false $\iff K_m\ge K'_{\rm hom}(\mathcal D)$。
- (b) 槽为一次写入、判定时 SAT 优先，所以已锁存在 $t$ 的 $g_{\rm target}$ 不会被任何溢出撤销。这对两种规则都成立。
- (c) *改进规则下的精确刻画.* 输出 SAT，当且仅当存在已锁存槽 $(v,k)$，满足 $v\in N(t)$、跳数 $\le H-1$、$U_{tv}\Phi_v^{(k)}=g_{\rm target}$。特别地，若某条长为 $L$ 的域内见证 $W$ 的前像状态 $x_{L-1}=(v_{L-1},\Pi(W_{\le L-1}))$ 在跳数 $\le H-1$ 被锁存，则输出 SAT；无溢出时前像状态必以跳数 $\mathrm{dist}_{\mathcal D}(x_{L-1})\le L-1$ 被锁存，此条件自动成立。溢出时前像状态可能只在跳数 $H$ 被锁存（较短来路被丢弃），此时它不被展开，结论不保证。
- (c′) v1.1 规则下 (c) 的“$\Leftarrow$”不成立：$t$ 的 $K_m$ 个槽可能已被非目标元占满。
- (d) 溢出时 SAT 见证仍然可靠，但未必最短。

**证明.**
- (a) “$\Leftarrow$”即定理 4.8。“$\Rightarrow$”：无溢出时，由定理 4.7(a)，锁存集为 $R_{\mathcal D}(v)$，故 $|R_{\mathcal D}(v)|\le K_m$（改进规则下只对 $v\ne t$）。
- (b) 由定义 4.5。
- (c) “$\Leftarrow$”：设槽 $(v,k)$ 跳数为 $\ell\le H-1$，则它属于 $F_\ell$；$\Gamma$ 无自环，故 $v\ne t$，于是它在第 $\ell$ 轮被展开，提出跳数为 $\ell+1\le H$ 的到达 $(t,g_{\rm target})$（$t\ne s$，第 5 行不阻挡）。改进规则下 $t$ 至多存 $g_{\rm target}$ 一个元，所以这次到达或是重复（此时已为 SAT），或有空槽可用（$K_m\ge1$）。“$\Rightarrow$”：SAT 槽的父槽就是这样的槽，其跳数比 SAT 槽少 1，故 $\le H-1$。“特别地”一句是“$\Leftarrow$”的特例；无溢出时由定理 4.7(a)，$x_{L-1}$（底点 $\ne t$）以跳数 $\mathrm{dist}_{\mathcal D}(x_{L-1})\le L-1\le H-1$ 被锁存。
- (c′) 见下面的例 (6b)。
- (d) 见下面的例 (6a)。∎

**数值核验**（`scripts/T4/check_protocol_domain.py`；`scripts/T4/check_pigeonhole.py` 的 (6a)(6b)；`scripts/T4/check_referee_protocol.py` A 部分）：
- *刻画 (a).* 7440 次运行与独立实现的 2280 次运行中，违例均为 0。
- *刻画 (c).* 改进规则下，“SAT $\iff$ 前像槽存在”在 1140 次运行中违例为 0。v1.1 规则下，前像槽已锁存而输出不是 SAT（$t$ 被占满）的情形有 96/490。
- *例 (6b).* $K=4$ 条平行 2-路 $s$–$y_j$–$t$，外加一条长为 3 的见证 $s$–$z$–$z_2$–$t$；$K_{\rm hom}(\mathcal D)=5$，$K'_{\rm hom}=1$。v1.1 规则下，$K_m=1,4$ 输出 OVERFLOW_INCOMPLETE，$K_m=5$ 输出 SAT。改进规则下三种 $K_m$ 都输出 SAT，且无溢出。见证分支本身从不拥堵，SAT 是被 $t$ 处的拥堵掩蔽的。
- *例 (6a).* 改进规则、$K_m=2$：输出 SAT 且 overflow=True，见证为 `[0, 5, 6, 7, 1]`，长 4，而最短域内见证长 3。$K_m=3$ 时无溢出，见证长 3。
- *随机族.* “溢出时仍为 SAT”很常见，例如 $K_m=24$ 时五族依次为 18、37、20、31、10 例。随机运行中没有出现过非最短的 SAT；(d) 需要专门构造的实例。

**对 v2.0 的修改建议.** §5 第 4 条“局部拥堵分支溢出不掩蔽存活 `SAT` 分支”改为：

> “槽为一次写入、判定时 `SAT` 优先，故溢出不撤销已锁存于 $t$ 的 `SAT`。$t$ 只锁存 $g_{\rm target}$（改进 $t$ 规则）时，输出 `SAT` 当且仅当 $t$ 的某个邻居在 $H-1$ 跳内锁存了目标的前像；因此其他分支的拥堵不会掩蔽见证分支。溢出当且仅当 $K_m<K'_{\rm hom}(\mathcal D)$。溢出时 `SAT` 见证仍可靠但不保证最短，证书须清除‘最短’标志。”

若保留 v1.1 的 $t$ 规则，“不掩蔽”一句须删除。

**命题 4.10（开关关闭的悬挂顶点化归）**【已证明】 设 $\Gamma$ 带标号，$s\ne t$。令 $\Gamma'$ 由 $\Gamma$ 加下列悬挂顶点得到：
- 关闭 no-$s$-return 时，加新顶点 $s'$，只与 $s$ 相邻，$U_{ss'}=I$；
- 关闭 absorbed-$t$ 时，加新顶点 $t'$，只与 $t$ 相邻，$U_{t't}=I$。

记 $H'=H+(\text{所加顶点数})$，源与汇分别为 $s^\ast\in\{s,s'\}$、$t^\ast\in\{t,t'\}$。则对任意 $g$：在 $\Gamma$ 中存在长 $\le H$、积为 $g$、满足所选开关语义的 $s\to t$ 游走，当且仅当在 $\Gamma'$ 上关于 $(s^\ast,t^\ast,H')$、两开关都开启的声明域内为 SAT。所以在 $\Gamma'$ 上运行 Protocol 1B，即可得到开关关闭时的判定，定理 4.6–4.8 与命题 4.9 原样适用，所需容量为 $\Gamma'$ 上的 $K_{\rm hom}$。

**证明.** 以两开关都关闭为例。$\Gamma'$ 中自 $s'$ 至 $t'$ 的域内游走必形如 $s'\,W\,t'$：$s'$ 只与 $s$ 相邻且不得重入，$t'$ 只与 $t$ 相邻且首达即止。这里 $W$ 是 $\Gamma$ 中任意 $s\to t$ 游走：在 $\Gamma'$ 中 $s$ 不是源，$t$ 不是汇，故不受限制。反之，任一这样的 $W$ 都给出域内游走 $s'Wt'$。两者长度差 2，积为 $U_{t't}\Pi(W)U_{ss'}=\Pi(W)$。只关闭一个开关时，只加相应的一个顶点，论证相同。∎

**数值核验**（`scripts/T4/check_referee_protocol.py` B 部分；$\rho(S_5)$、$G(8,11)$、$H=6$、$K_m=120$）：
- 三种开关配置共 240 个，开关关闭语义下的可达集与 $\Gamma'$ 上域内可达集的失配为 0。
- 在 $\Gamma'$ 上运行 Protocol 1B，判决与开关关闭语义的失配为 0。
- 80 个实例中有 69 个，无限制可达集严格大于域内可达集；这正是关闭开关的容量代价。

**对 v2.0 的修改建议.** §5 第 4 条补写：“absorbed-$t$、no-$s$-return 若要关闭，在接口层加悬挂顶点 $s'$、$t'$（标号 $I$）并令 $H'=H+$（所加顶点数），协议本身不变（命题 4.10）。”这同时给出 v1.1 Thm 5.4 所说无限制游走 G-STCON 的精确判定途径。

---

### 4.3 鸽巢界

**命题 4.11（传输寄存器模型中的鸽巢界）**【v2.0 原陈述有误，已更正】

*模型 $\mathrm{TR}(K_m,T)$.* 确定性算法运行 $T$ 遍。第 $p$ 遍中，每个顶点持有寄存器集 $S_p(v)\subseteq G$，$|S_p(v)|\le K_m$，并满足：
- (P1) *来源可追溯*：$S_p(s)\subseteq\{I\}$；对 $v\ne s$，$S_p(v)\subseteq\bigcup_{u\in N(v)\setminus\{t\}}U_{vu}S_p(u)$。
- (P2) *目标无关*：对 $v\ne t$，$S_p(v)$ 只依赖 $\Gamma$、不含 $g_{\rm target}$ 的 $\mathcal D$，以及前 $p-1$ 遍的结果。第 $q$ 遍的结果指“找到”（$g_{\rm target}\in S_q(t)$）或“未找到”。
- (P3) 仅当某遍满足 $g_{\rm target}\in S_p(t)$ 时才输出 SAT。

两种 $t$ 规则下的 Algorithm 1 都属于 $\mathrm{TR}(K_m,1)$：改进规则只影响 $S(t)$，而 (P2) 不约束 $t$。称算法在 $(\Gamma,s,t,H)$ 上*完备*，若它对每个域内 SAT 的目标都输出 SAT。

*瓶颈族 $B_K$.* 顶点为 $s,t,u,x_1,\dots,x_K$。边 $s$–$x_j$ 的标号 $U_{x_js}=h_j$ 两两不同；边 $x_j$–$u$ 与 $u$–$t$ 的标号为 $I$；$H\ge3$。此时 $R_{\mathcal D}(u)=R_{\mathcal D}(t)=R_{\mathcal D}(x_j)=\{h_1,\dots,h_K\}$，故 $K_{\rm hom}(\mathcal D)=K$。

*结论.*
- (a) *最坏情形下界.* 若 $K_mT<K$，则对 $\mathrm{TR}(K_m,T)$ 中任一算法，存在 $i$，使实例 $(B_K,g_{\rm target}=h_i)$ 为域内 SAT（见证为 $s$–$x_i$–$u$–$t$），而该算法永不输出 SAT。
- (b) *紧性.* 此界在 $B_K$ 上是紧的。取分块调度，$T=\lceil K/K_m\rceil$：第 $p$ 遍只允许首跳走第 $p$ 块中的 $x_j$，每块至多 $K_m$ 个。该调度属于 $\mathrm{TR}(K_m,T)$，各遍都无溢出，并能精确判定 $B_K$ 上的全部实例。
- (c) *逐实例必要条件.* 若 $\mathrm{TR}(K_m,T)$ 中某算法在 $(\Gamma,s,t,H)$ 上完备，则 $|R_{\mathcal D}(t)|\le K_mT\deg(t)$。$K_mT\ge K_{\rm hom}(\mathcal D)$ 不是逐实例必要条件：例 (6b) 中改进规则的 Algorithm 1 属于 $\mathrm{TR}(1,1)$，它完备且无溢出，而 $K_{\rm hom}(\mathcal D)=5$。在 $B_K$ 上 $\deg(t)=1$、$|R_{\mathcal D}(t)|=K$，(c) 化为 (a)。
- (d) $T=1$ 时，$K_m\ge K_{\rm hom}(\mathcal D)$（改进规则下 $K_m\ge K'_{\rm hom}(\mathcal D)$）在所有图上都足够（定理 4.8），而且是“无溢出”的必要条件（命题 4.9）。
- (e) 若允许随机化（(P2) 中再允许依赖与目标无关的随机种子），则在 $B_K$ 上对每个种子至多 $K_mT$ 个目标可解，所以存在某个 $h_i$，其成功概率 $\le K_mT/K$。

**证明.**
- (a) $t$ 的唯一邻居是 $u$，且 $U_{tu}=I$，由 (P1) 得 $S_p(t)\subseteq S_p(u)$。考虑每一遍都报告“未找到”的那条执行。由 (P2)，这条执行上的各 $S_p(u)$ 与 $g_{\rm target}$ 无关，所以 $\Lambda:=\bigcup_pS_p(u)$ 是一个固定集合，且 $|\Lambda|\le K_mT<K$。取 $h_i\notin\Lambda$，令 $g_{\rm target}=h_i$。此时每一遍都有 $g_{\rm target}\notin S_p(t)$，与“未找到”一致；由 (P3)，算法永不输出 SAT。
- (b) 每条域内游走恰用一条首边 $s$–$x_j$，其后的标号均为 $I$，所以到达 $t$ 时的积为 $h_j$。第 $p$ 遍中，$u$、$t$ 与各 $x_k$ 收到的元都属于 $\{h_j:j\in\text{第 }p\text{ 块}\}$，个数 $\le K_m$，所以无溢出。由定理 4.7，该遍在对应的子实例上是精确的；各块之并覆盖了全部首边。
- (c) 记各遍都报告“未找到”的执行中的寄存器集为 $S^{\circ}_p$。由 (P2)，它们对 $v\ne t$ 与目标无关。设 $h\in R_{\mathcal D}(t)$，且以 $h$ 为目标的运行在第 $p$ 遍首次找到。则前 $p-1$ 遍都未找到，故该运行在第 $p$ 遍的 $S_p(u)$ 对 $u\ne t$ 等于 $S^{\circ}_p(u)$。由 (P1)(P3)，$h\in S_p(t)\subseteq\bigcup_{u\in N(t)}U_{tu}S^{\circ}_p(u)$。所以 $R_{\mathcal D}(t)\subseteq\bigcup_p\bigcup_{u\in N(t)}U_{tu}S^{\circ}_p(u)$，右端至多 $K_mT\deg(t)$ 个元。例 (6b) 的论断见数值核验。
- (d) 见定理 4.8 与命题 4.9。
- (e) 固定种子后用 (a) 的论证：$\Lambda$ 只依赖种子，至多 $K_mT$ 个目标落在 $\Lambda$ 中；对种子取平均，$K$ 个目标的成功概率之和 $\le K_mT$。∎

**数值核验**（`scripts/T4/check_pigeonhole.py`；`scripts/T4/check_referee_protocol.py` E 部分）：
- *单遍.* 取 $K=3,5,8,12,24$。
  - $K_{\rm hom}(\mathcal D)=K$，在 $u$、$x_1$、$t$ 处都等于 $K$。
  - 在所有 $K$ 个目标下，前向槽内容完全相同，即算法与目标无关。
  - $K_m<K$ 时，恰有 $K_m$ 个目标输出 SAT，其余 $K-K_m$ 个输出 OVERFLOW_INCOMPLETE，输出 UNSAT 的为 0。例如 $K=24$、$K_m=12$ 时 SAT 为 12/24。$K_m=K$ 时全部 SAT。
- *分块调度.* 对 $(K,K_m,T)=(5,2,3),(8,3,3),(12,4,3),(24,5,5)$：全部目标都输出 SAT 且可靠，各遍都无溢出；不在 $\{h_j\}$ 中的目标被证为 UNSAT_IN_DOMAIN。
- *逐实例.* $G(8,11)$、$H=6$，随机抽取 60 个实例，取其中 $R_{\mathcal D}(t)\ne\emptyset$ 的 54 个；$K_m\in\{1,2,4,8\}$，两种 $t$ 规则，逐一检验 $R_{\mathcal D}(t)$ 中的全部目标，共 432 组。其中完备的 139 组；完备而 $K_m<K_{\rm hom}(\mathcal D)$ 的 71 组，完备而 $K_m<K'_{\rm hom}(\mathcal D)$ 的 34 组。必要条件 $|R_{\mathcal D}(t)|\le K_m\deg(t)$（改进规则）与 $|R_{\mathcal D}(t)|\le K_m$（v1.1 规则，$t$ 的槽与目标无关）的违例都是 0。例 (6b)：改进规则、$K_m=T=1$，5/5 个目标输出 SAT。
- 这与 v1.1 Table 3 的“Pigeonhole Bottleneck，$K_{\rm hom}=5$”一致：$K_m=4$ 时溢出，$K_m=5$ 时为 SAT。

**对 v2.0 的修改建议.** §5 第 5 条“鸽巢界 $K_mT_{\rm passes}=\Omega(K_{\rm hom})$”改为：

> “在传输寄存器模型中（每顶点每遍至多 $K_m$ 个群元、来源可追溯、与目标无关）：最坏情形下，完备性要求 $K_mT_{\rm passes}\ge K_{\rm hom}(\mathcal D)$——存在 $K_{\rm hom}(\mathcal D)=K$ 的瓶颈实例，使 $K_mT_{\rm passes}<K$ 的任何此类算法漏判，且该界在瓶颈族上是紧的；对单个实例，必要条件只是 $K_mT_{\rm passes}\deg(t)\ge|R_{\mathcal D}(t)|$。这不是问题的复杂度下界。”

此外须给出 $T_{\rm passes}$ 遍的语义。本模型与第 5 章定义 5.6、命题 5.7 的因果槽协议类在瓶颈族上给出相同的界。

**推论 4.12（鸽巢界不是问题下界；A04）**【已证明】
- (a) *目标感知算法.* 先在 $\widetilde{\mathcal G}_{\mathcal D}$ 上自 $(t,g_{\rm target})$ 做反向 BFS，再做前向遍历；在 $v$ 处只存仍能在剩余跳数内到达 $(t,g_{\rm target})$ 的状态。该算法在 $B_K$ 的每个实例上每顶点只需 1 个寄存器，它违反的是 (P2)。
- (b) *bitset BFS.* 在 $\widetilde{\mathcal G}_{\mathcal D}$ 上做一遍 BFS，每顶点用 $|G|$ 位 bitset，即可单遍精确判定任意实例；它违反的是 $|S(v)|\le K_m$。

所以 $K_mT\ge K_{\rm hom}$ 只是 $\mathrm{TR}$ 模型的性质。问题本身的复杂度见第 5 章定理 5.5：$\Gamma$ 无向且 $H$ 不起约束时为 L-完全；$H$ 起约束，或允许任意多条单向门户（一般有向标号图）时，为 NL-完全；单向门户至多 $O(1)$ 条、其余弧都满足无向标号条件时，仍为 L-完全。

**证明.**
- (a) 设目标为 $h_i$。反向可达的状态为：$t$、$u$ 以及每个 $x_j$ 处都是 $h_i$（$x_j$ 处的元经 $u$ 回传）；$s$ 处收到 $K$ 个反向提议 $h_j^{-1}h_i$。$s$ 无需存储它们，只需逐个与前向在 $s$ 处唯一的元 $I$ 比较，只有 $j=i$ 时相等。$x_j$ 不能经 $s$ 回传（不得进入 $s$），所以 $x_j$ 处反向可达的元只有 $h_i$。前向遍历只保留前向、反向都可达的状态：$s$ 处为 $I$，其余顶点处都是 $h_i$（$H\ge5$ 时 $x_j$（$j\ne i$）也可经 $s$–$x_i$–$u$–$x_j$ 存入 $h_i$）。所以每顶点至多存 1 个元。
- (b) 由引理 4.3。∎

**数值核验**（`scripts/T4/check_pigeonhole.py` 第 (5) 部分）：$K=5,12,24$ 时，目标求解数依次为 5/5、12/12、24/24。前向、反向都可达的状态，每顶点最多 1 个。作为对比，目标无关算法在 $\mathrm{TR}$ 模型中需要 $K_m\ge K$。

**对 v2.0 的修改建议.** 把鸽巢界移出 §5 第 5 条的“四界”复杂度列表，放入 Protocol 1B 的资源条款，并注明“bitset BFS 不受此界约束”。

---

### 4.4 共振谱与阈值

**命题 4.13（共振谱与谱隙）**【v2.0 原陈述有误，已更正】 设 $G=\rho_d(S_n)\subset B_d^+$，$g\ne h\in G$，则 $\mathcal M(g,h)=\chi(g^{-1}h)/d$，其中 $\chi(\sigma)=\mathrm{fix}(\sigma)+(d-n-1)+\operatorname{sgn}\sigma$。
- (a) *指针子群（$n=d-1$，v2.0 §2.2）.*
  - $\max_{g\ne h}\mathcal M=(d-3)/d$，恰在 3-循环处取到；谱隙为 $(1-3/d,1)$。
  - 对任意 $d$，$\min\|g-h\|_F^2=6$。
  - 谱隙：$d=6$ 时为 $(1/2,1)$；$d=8$ 时谱为 $\{-1/8,0,\dots,5/8\}$，谱隙为 $(5/8,1)$；$d=16$ 时为 $(13/16,1)$。
- (b) *$\rho(S_5)\subset B_8^+$（$n=5$）.* 谱为 $\{1/8,\dots,5/8\}$，谱隙同为 $(5/8,1)$。在上述嵌入下 $\rho_8(S_5)\subset\rho_8(S_7)$，与 v2.0 §2.2 的嵌套一致。
- (c) *整个 $B_d^+$.* $\max_{g\ne I}\mathcal M(I,g)=(d-2)/d$，在坐标平面内的 90° 旋转处取到；$\min\|g-h\|^2=4$。$d=8$ 时该最大值为 $3/4$。

所以 v2.0 写的“$d_m=8$ 谱隙 $(0.75,1.00)$”与协议实际使用的指针子群不符，后者的谱隙是 $(0.625,1)$。$(0.75,1)$ 有两个可能来源：整个 $B_8^+$ 的谱隙；或不带奇偶位的无符号嵌入 $\mathrm{diag}(P_\sigma,I_3)$（$\sigma\in S_5$），其迹为 $\mathrm{fix}(\sigma)+3$，在 $\sigma\ne e$ 中以对换处的 6 为最大，即 $\mathcal M$ 的最大值为 $3/4$；但其行列式为 $\operatorname{sgn}\sigma$，对奇置换不在 $SO(8)$ 中。v2.0 的数字取自哪一种，须作者确认。$\tau^{(8)}=0.875$ 落在两种谱隙之内，仍能分离。

**证明.** $\mathrm{tr}\,\rho(\sigma)=\mathrm{fix}(\sigma)+(d-n-1)+\operatorname{sgn}\sigma$，且 $\mathcal M(g,h)=\mathrm{tr}(g^Th)/d$。
- (a) 设 $n=d-1$，$\sigma\ne e$。
  - 恰移动 2 点：$\chi=(d-3)-1=d-4$。
  - 恰移动 3 点（3-循环）：$\chi=(d-4)+1=d-3$。
  - 移动 $\ge4$ 点：$\mathrm{fix}\le d-5$，故 $\chi\le d-4$。

  又 $\|g-h\|^2=2d-2\,\mathrm{tr}(g^Th)\ge6$。
- (b) 3-循环处 $\chi=2+2+1=5$，其余情形同 (a)。
- (c) 若底层置换为恒等，矩阵为对角阵，含偶数个（$\ge2$）$-1$，迹 $\le d-4$。否则至少有两个对角元为 0，迹 $\le d-2$；90° 旋转取到等号。∎

**数值核验**（`scripts/T4/check_spectra.py` 第 (1)–(5) 部分）：
- $\rho(S_5)\subset B_6^+$：谱 $\{-1/6,0,1/6,1/3,1/2\}$，最小距离平方 6。
- $\rho(S_5)\subset B_8^+$：谱 $\{1/8,1/4,3/8,1/2,5/8\}$。
- $\rho(S_7)\subset B_8^+$（5040 元，暴力枚举全部有序对）：谱 $\{-1/8,0,1/8,1/4,3/8,1/2,5/8\}$，最小距离平方 6。
- 特征公式在 $S_5$（$d=6$）与 $S_7$（$d=8$）的全部元上成立。
- $\rho(S_{15})\subset B_{16}^+$：最大值 $13/16$，在循环型 $(3,1,1,\dots)$ 处取到。
- $|B_6^+|=23040$，最大值 $2/3$；$|B_8^+|=5160960$，最大值 $3/4$；两者的最小距离平方都是 4。

**对 v2.0 的修改建议.** §5 第 1 条“$d_m=8$ 谱隙 $(0.75,1.00)$ 对应 $\tau_{\mathrm{match}}^{(8)}=0.875$”改为：

> “指针子群 $\rho(S_{d_m-1})$ 的谱隙为 $(1-3/d_m,1)$：$d_m=8$ 时 $\rho(S_7)$（以及嵌套其中的 $\rho(S_5)$）为 $(0.625,1.00)$，$\tau^{(8)}_{\mathrm{match}}=0.875$ 严格分离；$(0.75,1)$ 是整个 $B_8^+$ 的谱隙。$d_m=16$ 时 $\rho(S_{15})$ 的谱隙为 $(0.8125,1)$，$\tau=0.75$ 失效，建议取谱隙中点 $\tau^{(16)}_{\mathrm{match}}=29/32$（推论 4.14）。”

§9 IF3 行须写明 $d_m=16$ 的阈值。

**推论 4.14（阈值的鲁棒半径与 IF3 的衔接）**【已证明】 设 $G=\rho(S_{d-1})\subset B_d^+$，$g\in G$，$\|\tilde Q-g\|_F\le\delta$。称“对所有 $h\in G$，$\mathcal M(h,\tilde Q)>\tau\iff h=g$”为判定 $T_\tau$。记 $y:=d(1-\tau)\in(0,3)$，它与 $\tau\in(1-3/d,1)$ 一一对应。
- (a) *任意矩阵 $\tilde Q$.* 若 $\delta<d_a(\tau):=\sqrt d\min(1-\tau,\tau-\mathcal M_{\max})=\min(y,3-y)/\sqrt d$，则 $T_\tau$ 精确，且这个半径是紧的。
- (b) *$\tilde Q\in SO(d)$.* 若 $\delta<d_o(\tau):=\min(r,\sqrt6-r)$，其中 $r=\sqrt{2d(1-\tau)}=\sqrt{2y}$，则 $T_\tau$ 精确。对指针群，有更强的半径
$$\delta_{\rm ref}(\tau)=\min\big(r,\ \delta_3,\ \sqrt8-r\big),\qquad \delta_3=2\Big(\sqrt{\tfrac32+\tau d-(d-3)}-\sqrt{\tfrac32}\Big)=2\Big(\sqrt{\tfrac92-y}-\sqrt{\tfrac32}\Big).$$
- (c) *只依赖 $y$.* $\delta_{\rm ref}$ 只通过 $y$ 依赖 $(d,\tau)$。它在 $y^\ast=\delta^{\ast2}/2\approx0.9028$ 处取到最大值 $\delta^\ast=(\sqrt{42}-\sqrt6)/3\approx1.3438$，此时 $r=\delta_3$。谱隙中点 $\tau=1-3/(2d)$（$y=3/2$）给出 $\delta_{\rm ref}=2(\sqrt3-\sqrt{3/2})\approx1.0146$ 与 $d_a=3/(2\sqrt d)$。
- (d) *与 IF3 的衔接.*
  - IF3 的后置条件是发布精确群元，此时 (H1) 直接成立。
  - 若改为直接用 NS 之后的正交连续帧作判定：由 $\|\tilde Q-g\|_F=\|e^X-I\|_F\le\|X\|_F=d_F(\tilde Q,g)$（$X=\log(g^T\tilde Q)$），$d_F\le0.50$ 在以下配置下都足够：$d_m=6$、$\tau=0.75$ 时 $\delta_{\rm ref}=1.0146$；$d_m=8$、$\tau=0.875$ 时为 $1.2922$；$d_m=16$ 时，$\tau=29/32$ 为 $1.0146$，$\tau=0.875$ 为 $0.7128$。
  - $d_m=16$、$\tau=0.875$ 时，粗半径 $d_o=0.4495$ 不足以覆盖 0.50。
  - 未经 NS 的非正交帧只有加性半径。$d_m=8$、$\tau=0.875$ 时 $d_a=0.354<0.50$，所以 NS 必须在判定之前完成；若取 $\tau^{(8)}=13/16$，则 $d_a=0.530$。

**证明.**
- (a) $\mathcal M$ 对 $\tilde Q$ 是线性的：$\mathcal M(h,\tilde Q)=\mathcal M(h,g)+\langle h,E\rangle/d$，其中 $E=\tilde Q-g$，且 $|\langle h,E\rangle|\le\sqrt d\,\delta$，由此得到判定所需的两个不等式。取 $E=-\delta g/\sqrt d$，或 $E=\delta h/\sqrt d$（$h$ 为最近元），等号成立。代入 $\mathcal M_{\max}=(d-3)/d$ 即得用 $y$ 的表达式。
- (b) 正交时 $\mathcal M(h,\tilde Q)=1-\|h-\tilde Q\|^2/(2d)$，由三角不等式得到 $d_o$。精细半径的推导如下。
  - 记 $\tilde Q=g(I+E)$，正交性给出 $E+E^T=-E^TE$，且 $\|E\|_F=\|\tilde Q-g\|_F\le\delta$。令 $c=g^Th$，则 $\mathrm{tr}(h^T\tilde Q)=\mathrm{tr}\,c+\langle c,E\rangle$，并且
$$\langle c,E\rangle=-\tfrac12\langle\mathrm{sym}\,c,E^TE\rangle+\langle\mathrm{skew}\,c,\mathrm{skew}\,E\rangle\le\tfrac12\mu_-(c)\delta^2+\lVert\mathrm{skew}\,c\rVert_F\,\delta,$$
    其中 $\mu_-=\max(0,-\lambda_{\min}(\mathrm{sym}\,c))$。
  - 当 $c$ 为 3-循环时，$\lVert\mathrm{skew}\,c\rVert_F=\sqrt{3/2}$；$\mathrm{sym}\,c$ 在 3 维块上的特征值为 $1,-\tfrac12,-\tfrac12$，故 $\mu_-=\tfrac12$。于是 $\mathcal M(h,\tilde Q)\le[(d-3)+\sqrt{3/2}\,\delta+\delta^2/4]/d$，当 $\delta<\delta_3$ 时它小于 $\tau$。
  - 其余 $h\ne g$ 满足 $\mathrm{tr}\,c\le d-4$，即 $\|h-g\|^2\ge8$；由三角不等式，$\delta<\sqrt8-r$ 时这些 $h$ 不会被误判。
  - $h=g$ 时只需 $\delta<r$。
- (c) $\tau d-(d-3)=3-y$，$r=\sqrt{2y}$，故三项都只依赖 $y$。在 $(0,3)$ 上 $\sqrt{2y}$ 递增，$\delta_3$ 递减；在交点处 $\delta=\sqrt{2y}$ 满足 $3\delta^2+4\sqrt{3/2}\,\delta-12=0$，正根为 $(\sqrt{42}-\sqrt6)/3$。此时 $\sqrt8-r\approx1.485>\delta^\ast$，所以交点就是最大点。
- (d) 把 (b)(c) 的公式代入具体数值即可。$\|e^X-I\|_F\le\|X\|_F$ 逐个旋转平面验证：转角 $\theta$ 的平面贡献 $8\sin^2(\theta/2)\le2\theta^2$。∎

**数值核验**（`scripts/T4/check_spectra.py` 第 (6)–(8) 部分；`scripts/T4/check_referee_radius.py`）：
- *阈值表.*
  - $\tau=0.75$：$\rho(S_5)\subset B_6^+$ 的 $(d_o,d_a)=(0.717,0.612)$；$\rho_8(S_5)$ 与 $\rho(S_7)\subset B_8^+$ 仍能分离，为 $(0.449,0.354)$；$\rho(S_{15})\subset B_{16}^+$ 与整个 $B_8^+$ 都失效。
  - $\tau=0.875$：$(d_o,d_a)$ 在 $d_m=6$ 时为 $(1.225,0.306)$，$d_m=8$ 时为 $(1.035,0.354)$，$d_m=16$ 时为 $(0.449,0.250)$。
- *$y$ 参数化.* 输出 `y* = 0.902832, delta_ref(y*) = 1.343750`。$(d_a,\delta_{\rm ref})$ 为：$d_m=8$ 中点 $\tau=0.8125$ 时 $(0.5303,1.0146)$；$d_m=16$ 时，$\tau=0.875$ 为 $(0.2500,0.7128)$，中点 $\tau=0.90625$ 为 $(0.3750,1.0146)$，$\tau=0.9375$ 为 $(0.2500,1.2922)$，最优 $\tau=0.94357$ 为 $(0.2257,1.3438)$。
- *蒙特卡罗.* 加性半径在 $0.99\times$ 处误判 0/200，在 $1.01\times$ 处误判 200/200，所以它是紧的。正交半径在 $0.99\times$ 与 $1.01\times$ 处误判都是 0/200，所以它是充分的。$d=6$、$\tau=0.875$ 时，在 $1.25\times$ 处误判 200/200。
- *精细半径的对抗核验.* 用 SLSQP 在 $\mathfrak{so}(d)$ 上最大化 $\langle c,e^X\rangle$，约束为弦距 $\le\delta$。
  - $d=16$、$\tau=0.875$、$\delta=0.50$：3-循环处最大 $\mathcal M=0.8541$（界为 0.8547），对换处为 0.7578；$\mathcal M(g,\tilde Q)=0.9922$；余量 $+0.0209$。在 $0.99\,\delta_{\rm ref}$ 处余量为 $+0.0024$；在 $1.01\,\delta_{\rm ref}$ 处仍精确，余量 $+0.0011$。可见此时精细半径不紧。
  - $d=8$、$\tau=0.875$ 在 $0.99\,\delta_{\rm ref}$ 与 $1.01\,\delta_{\rm ref}$ 处的余量分别为 $+0.0227$ 与 $+0.0185$。
  - $d=6$、$\tau=0.875$ 时 $\delta_{\rm ref}=r$；在 $1.01\,r$ 处恒等侧失败（余量 $-0.0025$），此时半径是紧的。
  - 新阈值在 $0.99\,\delta_{\rm ref}$ 处的余量：$d=16$、$\tau=29/32$ 为 $+0.0061$；$d=16$ 最优 $\tau$ 为 $+0.0011$；$d=8$、$\tau=13/16$ 为 $+0.0122$；$d=6$ 最优 $\tau$ 为 $+0.0030$。
  - 在全部情形中，对抗搜索得到的最大值都不超过 (b) 中的界。

**对 v2.0 的修改建议.** §5 第 2 条与 §9 IF3 行补写：

> “IF3 发布的是解码后的精确群元。若以 NS 之后的连续正交帧直接做共振判定，须有 $\|\tilde Q-g\|_F<\delta_{\rm ref}(\tau)$。$\delta_{\rm ref}$ 只依赖 $y=d_m(1-\tau)$：$y=1.5$（谱隙中点）时为 1.0146，$y=1$ 时为 1.2922，$y=2$ 时为 0.7128，最大为 $(\sqrt{42}-\sqrt6)/3\approx1.344$。因 $\|\tilde Q-g\|_F\le d_F(\tilde Q,g)$，$d_F\le0.50$ 对 $d_m=6/\tau=0.75$、$d_m=8/\tau=0.875$、$d_m=16/\tau=29/32$ 都足够，但只对 NS 之后的正交帧成立。”

---

### 4.5 读出（D16）

**引理 4.15（非简单追踪游走的门级污染）**【已证明】 设 $C=((v_0,k_0),\dots,(v_L,k_L))$ 为 SAT 证书链，$K_m$ 任意，是否溢出均可。记 $W$ 为其底游走，$g_j$ 为第 $j$ 个槽的帧（$g_0=I$，$g_L=g_{\rm target}$），$E_{\rm open}$ 为 $W$ 经过的底边集。若存在 $i<j$ 使 $v_i=v_j$，则：
- (a) $g_i\ne g_j$，且 $i\ge1$。
- (b) $W':=(v_0,\dots,v_i,v_{j+1},\dots,v_L)$ 是只用 $E_{\rm open}$ 中边的域内游走，严格短于 $W$，且 $\Pi(W')=g_{\rm target}g_j^{-1}g_i\ne g_{\rm target}$。
- (c) 闭子游走 $(v_i,\dots,v_j)$ 的和乐为 $g_jg_i^{-1}\ne I$，即开启子图是受挫的。
- (d) 应变泛函 $\mathcal E(\Phi)=\sum_{\{a,b\}\in E_{\rm open}}\|\Phi_b-U_{ba}\Phi_a\|_F^2$ 定义在 $\Phi\in(\mathbb R^{d\times d})^{V(W)}$ 上。只固定 $\Phi_s=I$ 时，其最小值已大于 0；再固定 $\Phi_t=g_{\rm target}$ 时更是如此。

**证明.**
- (a) 由定理 4.6(b)。又 $v_j\ne s$，故 $i\ge1$。
- (b) 令 $P=U_{v_Lv_{L-1}}\cdots U_{v_{j+1}v_j}$，则 $g_{\rm target}=Pg_j$。由 $v_i=v_j$ 得 $\Pi(W')=Pg_i=g_{\rm target}g_j^{-1}g_i$。$j<L$（否则 $v_i=t$ 且 $i<L$），故 $W'$ 长度 $\ge1$。$W'$ 起点之后的各点都是 $W$ 起点之后的点，故不等于 $s$；终点之前的各点都是 $W$ 终点之前的点，故不等于 $t$。
- (c) 从 $v_i$ 处的 $g_i$ 输运到 $v_j$ 处得到 $g_j$。
- (d) 取第一次重复，即 $j$ 最小者，则 $v_0,\dots,v_{j-1}$ 两两不同。$E_{\rm open}$ 含这条简单路及边 $\{v_{j-1},v_j\}$。若 $\mathcal E=0$，从 $\Phi_s=I$ 出发依次得到 $\Phi_{v_k}=g_k$（$k\le j$）。但 $\Phi_{v_j}=\Phi_{v_i}=g_i\ne g_j$，矛盾。$\mathcal E$ 是有下界的凸二次函数，可取到最小值，而 $\mathcal E=0$ 不可行，故最小值 $>0$。∎

**数值核验**（`scripts/T4/check_readout.py`）：
- $K_m=120$、$H=9$，四个族共 580 张 SAT 证书。底游走非简单的有 203 张：$G(10,14)$ 置换标号族 47/146，$G(10,14)$ 均匀标号族 75/142，$G(12,18)$ 族 81/142，4×4 网格族 0/150。
- 引理 4.15 的 (a)(b)(c)(d) 在 203/203 张上都成立。最小应变的最小值为 1.3714（固定 $s,t$）与 0.4000（只固定 $s$）。

**定理 4.16（读出修复）**【已证明】 设 $W$ 为 SAT 链的底游走。
- (R1) *v1.1 Algorithm 1 第 20 行的门级读出.* $E_{\rm open}$ 上的门全开（权 1），其余边硬关闭；以 $\Phi_s=I$、吸收的 $\Phi_t=0$ 做线性输运，对流入 $t$ 的通量取极分解。
  - $W$ 为简单路时，读出精确，各奇异值相等。
  - $W$ 非简单时，由引理 4.15，开启边集中含更短的错积游走与受挫环，读出没有精确性保证。
  - *单环棒棒糖.* 设 $E_{\rm open}$ 由三部分组成：简单路 $P_s:s=p_0,\dots,p_m=a$（$m\ge1$）；过 $a$ 的简单环 $C$（长 $\ge3$，环上其余顶点度为 2）；简单路 $P_t:a=q_0,\dots,q_n=t$（$n\ge1$）。三者除 $a$ 外两两不交，$W=P_sCP_t$，环在 $a$ 处的和乐 $h\ne I$。则流入 $t$ 的通量非奇异，其极分解因子恰为捷径积 $\Pi(W')=U_{t\leftarrow a}U_{a\leftarrow s}\ne g_{\rm target}$，且各奇异值不全相等。
- (R2) *路径有序读出.* 沿有序链计算 $\Phi^{(k)}=U_{v_kv_{k-1}}\Phi^{(k-1)}$，$\Phi^{(0)}=I$，恒有 $\Phi^{(L)}=g_{\rm target}$。物理上可用时分方式实现：第 $k$ 拍只开边 $\{v_{k-1},v_k\}$，把帧单跳输运一次。重复访问的底顶点在不同拍被复用，不需要跨头耦合。
- (R3) *槽级门.* 门挂在链的覆叠弧 $(v_{k-1},k_{k-1})\to(v_k,k_k)$ 上，即每个槽指针一个门。链在 $\widetilde{\mathcal G}_{\mathcal D}$ 中是简单路，所以 R1 的调和读出在这条路上精确。但这要求相邻顶点的任意两头之间都能设门。v2.0 §2.2 的 mem 联络为 $\mathrm{blockdiag}(\{U^{{\rm mem},(k)}_{ij}\}_{k=1}^{K_m})$，只耦合同号头，所以 R3 只在链上槽号恒定时可直接实现；否则须由作者补充跨头门的定义。

修复规则：仅当 $W$ 为简单路时允许门级读出 R1，否则回退到 R2（或在提供跨头门时用 R3）。证书须带“简单”标志与读出模式。

**证明.**
- (R1，简单) 令 $\Phi_k=g_k\Psi_k$。由 $U_{v_kv_{k-1}}g_{k-1}=g_k$，应变化为 $\sum_k\|\Psi_k-\Psi_{k-1}\|^2$，边界条件为 $\Psi_0=I$、$\Psi_L=0$。其极小解为 $\Psi_k=(1-k/L)I$，流入 $t$ 的通量为 $U_{tv_{L-1}}\Phi_{L-1}=g_{\rm target}/L$。
- (R1，棒棒糖) 门权为 1 时，调和条件为 $\Phi_x=\deg(x)^{-1}\sum_{y\sim x}U_{xy}\Phi_y$。
  - 沿 $P_t$ 令 $\Psi_i=U_{q_i\leftarrow a}^T\Phi_{q_i}$，则 $\Psi$ 在路上为线性且 $\Psi_n=0$，故通量为 $F=n^{-1}U_{t\leftarrow a}\Phi_a$。
  - 用离散调和函数的随机游走表示：$\Phi_a=\mathbb E_a[\,T(\gamma)\,\mathbf 1\{\gamma\text{ 先到 }s\}\,]$。这里 $\gamma$ 是自 $a$ 出发、在 $\{s,t\}$ 吸收的简单随机游走，$T(\gamma)$ 是沿 $\gamma$ 逆向自 $s$ 到 $a$ 的输运积。$P_s$、$P_t$ 是树枝，其上往返的输运相消。每次进入环的游程回到 $a$ 时，净绕数 $\varepsilon\in\{-1,0,1\}$，相应输运为 $h^\varepsilon$；由环的反射对称性，$\varepsilon=\pm1$ 等概率。
  - 按 $a$ 处的强 Markov 性，把自 $a$ 出发的一个游程分为四类：直接吸收于 $s$、被 $t$ 吸收、经树枝返回 $a$、经环返回 $a$，概率依次为 $\alpha_s,\alpha_t,\alpha_o,\alpha_c$，和为 1，其中 $\alpha_s,\alpha_t,\alpha_c>0$、$\alpha_o\ge0$（$m=n=1$ 时 $\alpha_o=0$）。经树枝返回的游程输运为 $I$，吸收于 $s$ 的游程输运为 $U_{a\leftarrow s}$；各游程独立，故乘积的期望等于期望的乘积。于是 $\Phi_a=\alpha_s\sum_{k\ge0}(\alpha_oI+\alpha_cM)^kU_{a\leftarrow s}=\alpha_s(I-\alpha_oI-\alpha_cM)^{-1}U_{a\leftarrow s}$，其中 $M=\mathbb E[h^\varepsilon]=(1-f)I+\tfrac f2(h+h^T)$，$f\in(0,1)$ 为环游程改变绕数的概率。
  - $M$ 对称且 $\|M\|\le1$，故 $I-\alpha_oI-\alpha_cM\succeq(\alpha_s+\alpha_t)I\succ0$，$X:=\alpha_s(I-\alpha_oI-\alpha_cM)^{-1}$ 对称正定。所以 $F=n^{-1}U_{t\leftarrow a}XU_{a\leftarrow s}$ 非奇异，极因子为 $U_{t\leftarrow a}U_{a\leftarrow s}=\Pi(W')$。由引理 4.15(b)，它 $\ne g_{\rm target}$。
  - $F$ 的奇异值是 $X$ 的特征值乘以 $n^{-1}$，即 $n^{-1}\alpha_s/(1-\alpha_o-\alpha_c m_\theta)$，$m_\theta=1-f+f\cos\theta$，$e^{i\theta}$ 取遍 $h$ 的特征值。$h=\rho(\sigma)$、$\sigma\ne e$：$P_\sigma$ 的每个轮换都贡献特征值 1（$m_0=1$），而长度 $\ge2$ 的轮换贡献特征值 $e^{i\theta}\ne1$（$m_\theta<1$）；又 $\alpha_cf>0$，所以奇异值不全相等。这一步用到 $h$ 属于指针群：对一般正交 $h$（如偶数维的 $-I$），$(h+h^T)/2$ 可以是纯量阵，奇异值可以全相等。
  - *显式常数.* 门权全为 1 时游走是简单随机游走，$\deg(a)=4$。由赌徒破产公式，$\alpha_s=1/(4m)$，$\alpha_t=1/(4n)$，$\alpha_c=1/2$，$f=1/\ell$（$\ell$ 为环长）。故 $F$ 的奇异值为 $\frac1n\cdot\frac{\alpha_s}{\alpha_s+\alpha_t+(1-\cos\theta)/(2\ell)}$。$h=I$ 时它化为 $\frac1n\cdot\frac{n}{m+n}$，正是长 $m+n$ 的路上调和函数在 $a$ 处的值除以 $n$。
- (R2) 由定理 4.6(a)。
- (R3) 由定理 4.6(b)，覆叠链的各状态两两不同；覆叠弧所带的标号与底边相同，论证同 R1 的简单情形。∎

**数值核验**（`scripts/T4/check_readout.py`；`scripts/T4/check_referee_protocol.py` H 部分；`scripts/T4/check_referee_supplement.py` A 部分）：
- R1：简单链 377/377 精确，非简单链 0/203 精确。
- R2：580/580 精确。R3：580/580 精确。
- 296 个随机单环棒棒糖（环和乐 $\ne I$，其中 69 个和乐为对合）：R1 的极因子等于 $g_{\rm target}$ 的为 0，等于捷径积的为 296。（脚本另报“中间因子对称 296/296”；这一项可由“极因子等于捷径积”推出，不是独立证据。）
- 随机 $G(10,14)$ 上的 134 条非简单链中，只看极因子而不看奇异值，等于 $g_{\rm target}$ 的为 0。
- *闭式的直接核验.* 400 个棒棒糖：300 个取 $\rho(S_5)\subset B_6^+$，100 个取 $\rho(S_7)\subset B_8^+$；$m,n\in\{1,\dots,4\}$，环长 3–7，其中 20 个 $m=n=1$（$\alpha_o=0$）。直接解调和方程，结果如下。
  - $X=nU_{t\leftarrow a}^TFU_{a\leftarrow s}^T$ 的非对称部分最大为 $1.1\times10^{-16}$，400/400 正定。
  - $X$ 的谱与上面的显式常数公式之差最大为 $1.1\times10^{-15}$。
  - 极因子等于捷径积 400/400，等于 $g_{\rm target}$ 0/400；奇异值不全相等 400/400，$\sigma_{\max}/\sigma_{\min}$ 的最小值为 1.2500。
  - 对照：通用 $SO(6)$ 标号、环和乐取 $-I$ 时，奇异值全相等 40/40，极因子仍等于捷径积 40/40。

**命题 4.17（软关闭读出）**【数值支持，未证明】 若 $E_{\rm open}$ 之外的边不硬关闭，而以权 $w_{\min}>0$ 软关闭，则即使 $W$ 为简单路，R1 读出也不精确；偏差随 $w_{\min}$ 增大，小 $w_{\min}$ 时约为 $O(w_{\min}L)$。

**数值核验**（`scripts/T4/check_readout.py`，377 条简单链）：按 $10^{-9}$ 判定的精确次数，$w_{\min}\le0.1$ 时为 18/377，$w_{\min}=0.3$ 时为 14/377。

| $w_{\min}$ | $\max\lVert\mathrm{polar}-g\rVert_F$ | 就近 snap 恢复 $g_{\rm target}$ | $\max\,\mathrm{dev}/(w_{\min}L)$ |
| :--- | :--- | :--- | :--- |
| $10^{-3}$ | $2.577\times10^{-2}$ | 377/377 | 2.981 |
| $10^{-2}$ | 0.2914 | 377/377 | 3.265 |
| 0.1 | 3.275 | 322/377 | 5.459 |
| 0.3 | 4.036 | 144/377 | 4.714 |

**对 v2.0 的修改建议.** v2.0 §5 对 v1.1 第 20 行的门级锁定未置一词；按约定，沉默不等于删除。§5 第 4 条的“8 字段证书”没有列出字段【需作者补充定义】。如果下游读的是门模式，D16 仍然存在：在单环棒棒糖上，门级读出必然给出错积（定理 4.16）。建议 8 个字段如下：
1. verdict；
2. $v_{\rm snap}$；
3. 语义域 $(s,t,g_{\rm target},H,\text{flags},t\text{-rule},\tau,d_m)$；
4. $K_m$ 与溢出记录（标志、丢弃计数、最大占用）；
5. 有序链 $((v_k,\mathrm{slot}_k,g_k))_{k=0}^L$；
6. $L$ 与“最短”标志；
7. “简单”标志与读出模式（R1/R2/R3）；
8. 带版本号的读集：SAT 时为链上各边；UNSAT 时为定义 4.18 的 $\mathrm{Rel}$，以及观测到的 $K_{\rm hom}$。

v1.1 Thm 4.3(3) 的“零诱饵污染”应限定为：“对指针链成立；门级读出只对简单链成立”。

---

### 4.6 IF4 实时重验

**定义 4.18（RevalidateLive 规则）**【需作者补充定义】 证书在 $v_{\rm snap}$ 上计算，实时表为 $v_{\rm live}$。令 $\Delta$ 为两版之间存在性或标号不同的底边对，每个元素标注 add、del 或 relabel。
- $\Delta=\emptyset$：输出 LIVE_VALID。
- *SAT 证书.*
  - 若 $E(W)\cap\Delta=\emptyset$，输出 SAT_LIVE_UPGRADED，并清除“最短”标志。
  - 否则，若 $W$ 的边在 $v_{\rm live}$ 中都存在，且 $\Pi_{\rm live}(W)=g_{\rm target}$，输出 SAT_LIVE_REVERIFIED，同样清除“最短”标志。
  - 否则输出 STALE_ABORT。
- *UNSAT_IN_DOMAIN 证书.* 令 $X:=\{v:\exists g,\ \mathrm{dist}^{\rm snap}_{\mathcal D}(v,g)\le H-1\}$，可由证书中跳数 $\le H-1$ 的槽读出；令 $\mathrm{Rel}:=\{\{a,b\}:a\in X\setminus\{t\},\ b\ne s\}$（无序对，有一个定向满足即可）。
  - 若 $\Delta\cap\mathrm{Rel}$ 中的改动全是 del，输出 UNSAT_LIVE_UPGRADED。
  - 否则输出 UNSAT_STALE，须重跑。
- *OVERFLOW_INCOMPLETE 证书.* 不作断言。

v2.0 只列了 SAT 一侧的判词，没有 UNSAT 规则，也没有定义“离路径”。$\mathrm{Rel}$ 是保守的：其中某些增边或改标号并不能在剩余跳数内到达 $(t,g_{\rm target})$，此时 UNSAT_STALE 只造成一次多余的重跑。

**定理 4.19（实时重验的正确性）**【已证明】 设两版都满足 (H1)(H2)，快照上的运行满足 (H3)–(H5)。
- (a) 若对 SAT 证书输出 LIVE_VALID、SAT_LIVE_UPGRADED 或 SAT_LIVE_REVERIFIED，则 $W$ 在 $\Gamma(v_{\rm live})$ 中是积为 $g_{\rm target}$ 的域内游走。LIVE_VALID 时最短性保持；SAT_LIVE_UPGRADED 与 SAT_LIVE_REVERIFIED 的证书都未必最短。STALE_ABORT 不蕴含 UNSAT。
- (b) 若快照证书为 UNSAT_IN_DOMAIN（因而无溢出），且规则输出 UNSAT_LIVE_UPGRADED 或 LIVE_VALID，则 $g_{\rm target}\notin R^{\rm live}_{\mathcal D}(t)$。
- (c) 纯删除总保持 UNSAT。
- (d) 若不加规则，$\mathrm{Rel}$ 中的一次增边即可翻转 UNSAT：设快照上 $s,t$ 不相邻且 UNSAT 成立，加边 $\{s,t\}$ 且 $U_{ts}=g_{\rm target}$ 即得长为 1 的域内见证；而 $\{s,t\}\in\mathrm{Rel}$（$s\in X$，$t\ne s$）。改标号的情形同理。

**证明.**
- (a) 链上边未变则标号未变，积也不变；REVERIFIED 直接重算了积。域内约束只是顶点序列的性质。$\Delta=\emptyset$ 时两版覆叠图相同，最短性保持。$\Delta\ne\emptyset$ 时，$\Delta$ 中的增边可能造出更短的见证，两种升级都可能失去最短性：UPGRADED 的例子见数值核验；REVERIFIED 的例子是，在链的一个内点作规范变换（链积不变，但链边的标号改变），同时增加一条直达边。
- (b) 设 $W$ 是 $v_{\rm live}$ 上长 $L\le H$、积为 $g_{\rm target}$ 的域内游走，覆叠路径为 $x_0,\dots,x_L$。
  - 若各弧都在 $\widetilde{\mathcal G}^{\rm snap}_{\mathcal D}$ 中，则与快照上精确的 UNSAT（定理 4.7）矛盾。
  - 否则，取第一条不在快照中的弧 $x_k\to x_{k+1}$。$x_0,\dots,x_k$ 是快照覆叠图中的路径，所以 $\mathrm{dist}^{\rm snap}(x_k)\le k\le H-1$，即 $v_k\in X$。由域内条件，$v_k\ne t$，$v_{k+1}\ne s$，故 $\{v_k,v_{k+1}\}\in\mathrm{Rel}$。
  - 这条边在 $v_{\rm live}$ 中存在，而对应的弧不在快照中，所以它在快照中要么不存在（add），要么标号不同（relabel）。两者都是 $\mathrm{Rel}$ 中的非删除改动，矛盾。
- (c) 删除只会去掉弧。
- (d) 由构造直接验证。∎

**数值核验**（`scripts/T4/check_live.py`；$G(10,15)$ 与 3×4 网格，$H=8$，$K_m=120$；1500 次抽样中有 1136 次有效，其余 364 次因所抽改动模式不适用而跳过；`scripts/T4/check_referee_protocol.py` G 部分）：
- *判词分布.*
  - SAT 证书：LIVE_VALID 4，SAT_LIVE_REVERIFIED 116，SAT_LIVE_UPGRADED 473，STALE_ABORT 173。
  - UNSAT 证书：LIVE_VALID 3，UNSAT_LIVE_UPGRADED 108，UNSAT_STALE 259。
- *可靠性.* 四项违例计数都是 0：SAT 误接受、UNSAT 误接受、$\mathrm{Rel}$ 外改动导致翻转、纯删除导致翻转。
- *升级与中止.* 升级后的证书不再最短的有 17/473；STALE_ABORT 时 $g_{\rm target}$ 实际仍可达的有 21/173。
- *重验与最短*（`scripts/T4/check_referee_supplement.py` B 部分）. 显式例：快照为路 $0$–$1$–$2$–$3$，$H=4$，链 `[0, 1, 2, 3]` 最短；实时在顶点 1 以 $k=(01)$ 作规范变换，并加边 $\{0,3\}$、$U_{30}=g_{\rm target}$。规则输出 SAT_LIVE_REVERIFIED，链积仍为 $g_{\rm target}$，而实时最短长度为 1。随机普查：$G(10,15)$、$H=8$，在最短快照见证的一个内点作规范变换，再加 1–2 条随机边。288 次运行全部输出 SAT_LIVE_REVERIFIED，其中 28 次证书不再最短。
- *不加规则.* 随机改动后 UNSAT 真值翻转的有 36/367，所以朴素的“UNSAT 一直有效”不可靠。
- *(d) 的显式例.* 快照为 UNSAT_IN_DOMAIN（无溢出）；加边 $\{s,t\}$、$U_{ts}=g_{\rm target}$ 后实时为域内 SAT；该边属于 $\mathrm{Rel}$，规则输出 UNSAT_STALE。

**对 v2.0 的修改建议.** §5 第 4 条与 §9 IF4 行的异常语义改为：

> “`LIVE_VALID`（无改动）；`SAT_LIVE_UPGRADED`（链的边集与改动集不交；清除最短标志）；`SAT_LIVE_REVERIFIED`（链边有改动，但仍全部存在且积不变；清除最短标志）；`STALE_ABORT`（其余情形，仅表示证书失效，不表示 `UNSAT`）；`UNSAT_LIVE_UPGRADED`（相关边集 $\mathrm{Rel}$ 内只有删除）；`UNSAT_STALE`（其余情形，须重跑）。”

---

### 4.7 乘序

**命题 4.20（乘序一致性）**【已证明】
- (a) *写入.* 由 $U^{(n)}=U^{(n-1)}R_n$ 得 $U^{(n)}=U^{(0)}R_1\cdots R_n$；输运 $U^{(n)}\Phi$ 时最先作用的是 $R_n$。
- (b) *反向边.* 要保持 $U_{uv}=U_{vu}^T$，独立存储的反向边必须左乘更新：$U^{(n)}_{uv}=R_n^TU^{(n-1)}_{uv}$。若对反向边沿用同一右乘规则 $U_{uv}R_n^T$，则第 $n$ 步后正确当且仅当 $U^{(0)}_{uv}R_1^T\cdots R_n^T=R_n^T\cdots R_1^TU^{(0)}_{uv}$。各 $R_i$ 两两可交换且与 $U^{(0)}$ 可交换是充分条件，但不是必要条件。
- (c) *输运.* Algorithm 1 第 6 行给出“槽帧 $=\Pi(W)$”（定理 4.6(a)）。$s\to u\to t$ 的积为 $BA$；反向游走的积为 $\Pi(W)^T$。
- (d) *和乐.* 换基点时和乐被共轭，反向时取逆；$\mathcal M(I,\mathrm{hol})$ 与基点无关。
- (e) *时间×空间复合.* 若 $s\to u$ 写入 $R_1,R_2$，$u\to t$ 写入 $R_3,R_4$（两边初值为 $I$），则路径积为 $R_3R_4R_1R_2$；它一般既非 $R_1R_2R_3R_4$，亦非 $R_4R_3R_2R_1$。
- (f) *规范变换.*
  - 作 $U_{vu}\mapsto g_vU_{vu}g_u^T$，根帧仍初始化为 $I$，则 $\Phi'_v=g_v\Pi(W)g_s^T$，一切重复判定不变。
  - 此时取 $g_{\rm target}\mapsto g_tg_{\rm target}g_s^T$，目标判定对一切 $\Pi$ 不变；若规范取值于 $G$ 且新目标仍须是 $G$ 中元，这是唯一取法。若根帧也随规范取 $\Phi'_s=g_s$，则 $\Phi'_v=g_v\Pi(W)$，目标应取 $g_tg_{\rm target}$。v1.1 Thm 4.3(2) 对目标的变换未置一词。
  - 协议整体（含 Snap 与 3A 子群校验）不变，要求变换后的标号仍属于 $G$，即对一切边 $g_vU_{vu}g_u^T\in G$。$G$ 值规范是充分条件；一致的 $g_v\equiv c$、$c$ 正规化 $G$（例如偶数维的 $-I$）也满足。一般的 $B_d^+$ 或 $SO(d)$ 规范会把标号移出指针群。
- (g) v1.1 App. B.2（Thm 5.4 的证明）用右作用 $(v,g\cdot\sigma_{uv})$，得到的积与 (c) 的次序相反。映射 $g\mapsto g^{-1}$ 把它化为标号取逆的左作用覆叠图，故对复杂度无影响，只影响 $g_{\rm target}$ 的读法。

**证明.**
- (a) 归纳。
- (b) $(U^{(n-1)}_{vu}R_n)^T=R_n^T(U^{(n-1)}_{vu})^T$，归纳得正确值 $R_n^T\cdots R_1^TU^{(0)}_{uv}$；右乘规则给出 $U^{(0)}_{uv}R_1^T\cdots R_n^T$。取 $U^{(0)}=I$、$R_1=R_2=\rho((0123))$、$R_3=\rho((02))$：$R_1R_2=\rho((02)(13))$ 与 $R_3$ 可交换，故 $R_3R_2R_1=R_1R_2R_3$，前三步都正确，但 $R_1$ 与 $R_3$ 不可交换。
- (c) 由定理 4.6(a)。反向积为 $U_{v_1v_0}^T\cdots U_{v_Lv_{L-1}}^T=\Pi(W)^T$。
- (d) 设 $P$ 为 $v_0\to v_k$ 的输运，则 $\mathrm{hol}_{v_k}=P\,\mathrm{hol}_{v_0}P^T$，而迹在共轭下不变。
- (e) $BA=(R_3R_4)(R_1R_2)$。
- (f) 归纳得 $\Phi'_v=g_v\Pi(W)g_s^T$，故 $\mathcal M(\Phi'_v,Q')=\mathcal M(\Pi,\Pi')$；又 $\mathcal M(g_t\Pi g_s^T,g'_{\rm target})=\mathcal M(\Pi,X)$，$X:=g_t^Tg'_{\rm target}g_s$。$X=g_{\rm target}$ 时判定不变。若 $X\in G$，则 $\tau$ 在谱隙中，$\{\Pi\in G:\mathcal M(\Pi,X)>\tau\}=\{X\}$，判定不变迫使 $X=g_{\rm target}$。根帧取 $g_s$ 时同理，只是少了右因子 $g_s^T$。$c$ 正规化 $G$ 时 $cU c^T\in G$。
- (g) 右作用沿游走累积 $\sigma_1\sigma_2\cdots$，次序与左作用相反；$(g\sigma)^{-1}=\sigma^{-1}g^{-1}$。∎

**数值核验**（`scripts/T4/check_order.py`）：
- (a) 违例 0/2000。此项按同一递推计算，只是自洽检查。
- (b) 左乘更新违例 0/2000；同规则右乘违例 1966/2000。例如 $R_1=(01)$、$R_2=(12)$ 时，$(R_1R_2)^T=R_2^TR_1^T$ 为 True，$=R_1^TR_2^T$ 为 False。
- (c) 槽帧等于链积，违例 0/52115。两跳积 $=BA$ 为 True，$=AB$ 为 False；反向积等于转置为 True。
- (d) 违例 0/500。
- (e) 路径积 $=R_3R_4R_1R_2$ 为 True，$=R_1R_2R_3R_4$ 与 $=R_4R_3R_2R_1$ 均为 False。
- (f) 根帧固定、目标取 $g_tg_{\rm target}g_s^T$ 时违例 0。根帧也随规范变换而目标仍取 $g_tg_{\rm target}g_s^T$ 时，有 3651 次判定改变——这是用错了目标公式，应取 $g_tg_{\rm target}$。$\rho(S_5)$ 值规范保持标号 300/300；符号翻转规范 $\mathrm{diag}(-1,-1,1,1,1,1)$ 把 120/120 个标号移出 $\rho(S_5)$。
- (g) 在随机 $S_5$ 字上，左右作用之积不同的有 964/1000。

**定义 4.21（跨边写入流的 $g_{\rm target}$ 语义）**【需作者补充定义】 若一条查询的目标来自多条边上按时间先后写入的 token 流（如命题 4.20(e)），v2.0 须声明 $g_{\rm target}$ 指哪一种积：沿路径的输运积 $BA=R_3R_4R_1R_2$，或按写入时间排列的 $R_1R_2R_3R_4$，或其他约定。三者一般互不相等。本章的定理只对第一种（输运积）成立。

**对 v2.0 的修改建议.** §5 第 3 条末尾补写：

> “反向边若独立存储，须左乘更新 $U_{u,v}\leftarrow R_n^TU_{u,v}$，或只存一个方向、读时取转置。跨多条边的写入流，其路径积为 $BA=R_3R_4R_1R_2$，查询须声明 $g_{\rm target}$ 指哪一种积。规范变换 $U_{vu}\mapsto g_vU_{vu}g_u^T$（根帧仍为 $I$）下 $g_{\rm target}\mapsto g_tg_{\rm target}g_s^T$；3A 子群校验要求变换后的标号仍属于 $\rho(S_{d_m-1})$。”

§9 IF3 行“严格保持写右乘 / 路左乘 / 逆转置”应补上“反向边左乘”。v1.1 App. B.2 的覆叠弧应改为 $((u,g),(v,\sigma_{vu}g))$。E5 的参照 BFS 也必须用左作用。

---

### 4.8 机制 1A 的自洽旋节阈值（D17）

设定沿用 v1.1 Thm 4.2：
- $\lambda=0$；
- 单走廊 $\gamma$ 长为 $L\ge2$，两端固定，失配 $\Delta^2=\|P_\gamma-g_{\rm target}\|_F^2>0$；
- 门 $w_e=w_{\min}+\Delta w\,\tilde w_e$，其中 $\tilde w_e\in(0,1)$，$\Delta w=w_{\max}-w_{\min}$；数值部分取 $c=1$、$w_{\max}=1$。

$L=1$ 时能量严格凸，不会失稳；$\Delta^2=0$ 见推论 4.24(b)。“$K_m=1$”指单头。若把机制 1A 放在 Regime 1（$K_{\rm hom}(\mathcal D)\le K_m=1$），则到达 $t$ 的全部域内游走同积，根本不存在诱饵，“剪诱饵”一说无从谈起。本节分析的是 $\Delta^2>0$ 的诱饵走廊。

约化能量为 v1.1 (4.2)(4.3)：
$$\mathcal E(\tilde w)=\frac{c^2\Delta^2}{2\sum_ew_e^{-1}}+\mu\sum_e\mathrm{KL}(\tilde w_e\|\tilde w_0).$$
记 $x:=\Delta^2/L^2$，$r:=w_{\min}/\Delta w$，$\ell_0:=\mathrm{logit}\,\tilde w_0$，$h(u):=u(1-u)/(w_{\min}+\Delta w\,u)$，以及
$$G(u):=\frac{2(\ell_0-\mathrm{logit}\,u)\,u(1-u)}{r+u}.$$

**定理 4.22（自洽旋节起点与精确不稳定窗口）**【v2.0 原陈述有误，已更正】
- (a) *均匀临界点.* 对每个 $\mu>0$，均匀点 $\tilde w_e\equiv u(\mu)$ 是临界点，其中 $\mathrm{logit}\,u=\ell_0-c^2\Delta w\,x/(2\mu)$。$u(\mu)$ 关于 $\mu$ 严格递增；$\mu\to\infty$ 时 $u\to\tilde w_0$，$\mu\to0$ 时 $u\to0$。
- (b) *Hessian.* 均值方向的特征值为 $\mu/(u(1-u))>0$。全部均值零方向共享一个 $L-1$ 重特征值
$$\lambda(\mu)=\frac{\mu}{u(1-u)}-\frac{c^2\Delta w^2x}{w(u)},\qquad w(u)=w_{\min}+\Delta w\,u,$$
它就是 v1.1 (4.4) 在均匀态处的值。
- (c) *失稳判据.* $\lambda(\mu)<0\iff G(u(\mu))>1$。
- (d) *单峰性.* 在 $(0,\tilde w_0)$ 上，$r>0$ 时 $G$ 先严格增后严格减，$r=0$ 时 $G$ 严格减。
- (e) *精确窗口.* 若 $\sup G>1$：$r>0$ 时 $G=1$ 恰有两根 $u_r<u_c$，$r=0$ 时恰有一根 $u_c$。$\{\mu:\lambda(\mu)<0\}$ 恰为 $(\mu_r,\mu_c)$（$r=0$ 时为 $(0,\mu_c)$），其中
$$\mu_c=c^2\Delta w^2\,h(u_c)\,\frac{\Delta^2}{L^2}=\frac{c^2\Delta w\,x}{2(\ell_0-\mathrm{logit}\,u_c)},\qquad \mu_r=c^2\Delta w^2h(u_r)\,x .$$
  从大 $\mu$ 开始退火，均匀态在 $\mu_c$ 处失稳，$w_{\min}>0$ 时在 $\mu_r$ 以下重新稳定。若 $\sup G\le1$，则对一切 $\mu$ 有 $\lambda(\mu)\ge0$。$u_c,u_r$ 只依赖 $(r,\tilde w_0)$，所以是否失稳与走廊无关。
- (f) *与 v1.1 的比较.* v1.1 Thm 4.2(4) 的显式阈值用 $\tilde w_0$ 代替了 $u_c$，即 $\mu^{\rm v1.1}=c^2\Delta w^2h(\tilde w_0)x$，与正确值相差因子 $h(u_c)/h(\tilde w_0)$。$r=0$ 时 $h$ 严格递减，该因子 $>1$（v1.1 低估 $\mu_c$）；$r>0$ 时两个方向都可能出现。$\sup G\le1$ 时该阈值无意义。

**证明.**
- (a) 记 $S=\sum_e1/w_e$，则 $\partial\mathcal E/\partial\tilde w_e=c^2\Delta^2\Delta w/(2S^2w_e^2)+\mu(\mathrm{logit}\,\tilde w_e-\ell_0)$。均匀时 $S=L/w$，第一项等于 $c^2\Delta w\,x/2$，令偏导为 0 即得。
- (b) 应变项的 Hessian 为 $c^2\Delta^2\Delta w^2[1/(S^3w_e^2w_f^2)-\delta_{ef}/(S^2w_e^3)]$，在均匀点等于 $(c^2\Delta w^2x/w)[\tfrac1L\mathbf 1\mathbf 1^T-I]$。KL 项的 Hessian 为 $\mu I/(u(1-u))$。
- (c) 把 $\mu=c^2\Delta w\,x/(2(\ell_0-\mathrm{logit}\,u))$ 代入 $\lambda<0$，得到 $r+u<2(\ell_0-\mathrm{logit}\,u)u(1-u)$。
- (d) 记 $\varphi=\ell_0-\mathrm{logit}\,u>0$，$\varphi'=-1/(u(1-u))$，$\psi(u):=1-2u-u(1-u)/(r+u)$。直接求导得
$$\frac{d\ln G}{du}=\frac{\varphi\psi-1}{\varphi\,u(1-u)},\qquad \psi'(u)=-1-\frac{r(1+r)}{(r+u)^2}\le-1 .$$
  在 $\{\psi\le0\}$ 上 $\varphi\psi-1\le-1$。$\{\psi>0\}$ 是一个区间 $(0,u_\psi)$，其上 $\varphi,\psi$ 均为正且严格递减，故 $\varphi\psi-1$ 严格递减。所以 $\varphi\psi-1$ 至多变号一次，且只能由正变负。$r>0$ 时 $\psi(0^+)=1$、$\varphi(0^+)=+\infty$，故 $G$ 先增后减；$r=0$ 时 $\psi=-u<0$，故 $G$ 严格减。
- (e) $r=0$ 时 $G=2(\ell_0-\mathrm{logit}\,u)(1-u)$，$G(0^+)=\infty$；$r>0$ 时 $G\le2(\ell_0-\mathrm{logit}\,u)u/r\to0$，即 $G(0^+)=0$。又 $G(\tilde w_0)=0$。结合 (d) 得根数与 $\{G>1\}=(u_r,u_c)$（$r=0$ 时为 $(0,u_c)$）。$\mu\mapsto u(\mu)$ 是 $(0,\infty)\to(0,\tilde w_0)$ 的严格递增双射，由 (c) 得窗口。由 $G(u_c)=1$ 得 $1/(2(\ell_0-\mathrm{logit}\,u_c))=\Delta w\,h(u_c)$，再代入 (a) 中 $\mu$ 与 $u$ 的关系。
- (f) 与 (e) 比较。$r=0$ 时 $h(u)=(1-u)/\Delta w$，而 $u_c<\tilde w_0$。$r>0$ 时 $\mu_c<\mu^{\rm v1.1}$ 的例子见数值核验。∎

**数值核验**（`scripts/T4/check_spinodal.py` 第 (1)(2) 部分；`scripts/T4/check_referee_spinodal.py`；走廊 C 为 $L=4$、$\Delta^2=6$，走廊 B 为 $L=6$、$\Delta^2=10$）：
- *一致性.* 在 12 种情形中，闭式起点都落在有限差分 Hessian 扫描所给的区间内。90 位精度的均值零曲率在 $\mu_c(1\mp10^{-3})$ 与 $\mu_r(1\mp10^{-3})$ 处都变号，计 26/26。均匀分支的相对梯度为 $7.4\times10^{-14}$。
- *(d) 的恒等式.* sympy 化简 $d\ln G/du-(\varphi\psi-1)/(\varphi u(1-u))$ 与 $\psi'+1+r(1+r)/(r+u)^2$，结果都是 `0`。在 2989 个网格点上（含 $r=0$），$G$ 有多于一个临界点的为 0，$\varphi\psi-1$ 变号多于一次的为 0，根数异常的为 0。
- *起点表.*

| $(w_{\min},\tilde w_0)$ | $\mu_c$（C / B） | $u_c$ | v1.1 显式（C） | 比值 | $\mu_r$（C / B） |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $(0,0.88)$ | 0.1337 / 0.0991 | 0.6434 | 0.0450 | 2.97 | 不重新稳定 |
| $(10^{-3},0.88)$ | 0.1335 / 0.0989 | 0.6432 | 0.0449 | 2.97 | $1.556\times10^{-2}$ / $1.153\times10^{-2}$ |
| $(10^{-3},0.5)$ | 0.2529 / 0.1873 | 0.3229 | 0.1869 | 1.35 | $1.905\times10^{-2}$ / $1.411\times10^{-2}$ |
| $(0.01,0.5)$ | 0.2450 / 0.1815 | 0.3192 | 0.1819 | 1.35 | $2.583\times10^{-2}$ / $1.913\times10^{-2}$ |
| $(0.1,0.5)$ | 0.1743 / 0.1291 | 0.2752 | 0.1381 | 1.26 | $4.064\times10^{-2}$ / $3.010\times10^{-2}$ |
| $(0.02,0.3)$ | 0.2709 / 0.2007 | 0.1786 | 0.2409 | 1.12 | $3.465\times10^{-2}$ / $2.567\times10^{-2}$ |

- *不失稳的情形.* $(0.1,0.1)$ 与 $(0.05,0.05)$ 不失稳，$\sup G$ 分别为 0.5282 与 0.5429。90 位曲率在网格上的最小值：前者为 $+2.14$（C）与 $+1.58$（B），后者为 $+4.45$ 与 $+3.29$。v1.1 的显式公式却预言前者在 0.1439/0.1066 失稳，后者在 0.1649/0.1221 失稳。
- *$\tilde w_0=0.9$、$w_{\min}=0$.* C 为 0.1248，显式值 0.0375（比值 3.33）；B 为 0.0925，显式值 0.0278。
- *偏差方向.* $r=0$ 的 49 个网格点上，比值 $h(u_c)/h(\tilde w_0)$ 的最小值为 1.0080。$r>0$ 时，2221 个失稳点中有 157 个比值 $<1$，最小 0.5797（$\tilde w_0=0.06$、$r=0.02681$）。在该点的走廊 C 上，精确窗口为 $(0.10203,0.13754)$，而 $\mu^{\rm v1.1}=0.23728$。在 $\mu=0.18741$ 处，有限差分 Hessian 的最小均值零特征值为 $+0.9026$：均匀态稳定，v1.1 却预言已失稳。

**推论 4.23（失稳的存在区域）**【已证明】
- (a) *充分条件.* 若 $0<r<\tilde w_0$ 且 $(1-r)(\ell_0-\mathrm{logit}\,r)>1$，则失稳存在。
- (b) *必要条件.* 若失稳存在，则 $2(\tilde w_0/r)\big(1/e+\ln\frac1{1-\tilde w_0}\big)>1$。
- (c) $r=0$ 时失稳总是存在。

特别地，评审 D17 的两组参数都被严格证明不失稳：$(w_{\min},\tilde w_0)=(0.1,0.1)$ 时 $r=0.1111$，(b) 的左端为 0.8518；$(0.05,0.05)$ 时 $r=0.0526$，左端为 0.7964。

**证明.**
- (a) $G(r)=(\ell_0-\mathrm{logit}\,r)(1-r)>1$。
- (b) 在 $(0,\tilde w_0)$ 上，$\ell_0-\mathrm{logit}\,u=\ln(\tilde w_0/u)+\ln\frac{1-u}{1-\tilde w_0}$，两项均为正。由 $u(1-u)\ln(\tilde w_0/u)\le u\ln(\tilde w_0/u)\le\tilde w_0/e$ 与 $u(1-u)\ln\frac{1-u}{1-\tilde w_0}\le\tilde w_0\ln\frac1{1-\tilde w_0}$ 得
$$G(u)\le\frac2r\,u(1-u)(\ell_0-\mathrm{logit}\,u)\le\frac{2\tilde w_0}{r}\Big(\frac1e+\ln\frac1{1-\tilde w_0}\Big).$$
- (c) 见定理 4.22(e)。∎

**数值核验**（`scripts/T4/check_spinodal.py` 第 (3) 部分）：
- 2940 个网格点中有 2221 个失稳。充分条件的违例为 0，必要条件的违例为 0。
- 临界比 $r^*(\tilde w_0)$ 与必要条件给出的界：

| $\tilde w_0$ | 0.02 | 0.1 | 0.3 | 0.5 | 0.7 | 0.88 | 0.98 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $r^*$ | 0.0090 | 0.0467 | 0.1565 | 0.3008 | 0.5178 | 0.9094 | 1.7045 |
| 必要条件界 | 0.0155 | 0.0946 | 0.4347 | 1.0610 | 2.2006 | 4.3791 | 8.3886 |

**推论 4.24（失稳次序与有效走廊）**【v2.0 原陈述有误，已更正】
- (a) *次序.* 在同一组网络参数 $(c,w_{\min},\Delta w,\tilde w_0)$ 下，若失稳存在，则 $\mu_c(\gamma_1)>\mu_c(\gamma_2)\iff\Delta_1^2/L_1^2>\Delta_2^2/L_2^2$。“短诱饵先断”只在 $\Delta^2$ 相同时成立。$S_5$ 中 $\Delta^2$ 可取 $\{6,8,10,12,14\}$ 中的不同值，所以这一说法会失效。
- (b) *有效走廊.* $\Delta^2=0$ 时 $u\equiv\tilde w_0$，$\lambda=\mu/(\tilde w_0(1-\tilde w_0))>0$，永远稳定。
- (c) *均匀分支.* 对 $\Delta^2>0$ 的走廊，$\mu\to0$ 时均匀临界点 $u(\mu)\to0$。但 $w_{\min}=0$ 时它在一切 $\mu<\mu_c$ 上都不稳定，所以不代表系统所处的状态；系统的去向见命题 4.25。

**证明.**
- (a) 由定理 4.22(e)，$\mu_c=\kappa(r,\tilde w_0)\,x$，而 $\kappa>0$ 与走廊无关。
- (b) $x=0$ 时应变项消失。
- (c) $\mathrm{logit}\,u=\ell_0-c^2\Delta w\,x/(2\mu)\to-\infty$；不稳定性由定理 4.22(e) 得到。∎

**数值核验**（`scripts/T4/check_spinodal.py` 第 (2)(4) 部分；$w_{\min}=10^{-3}$，$\tilde w_0=0.88$）：
- *长走廊先断的例子.* $L=9$、$\Delta^2=14$ 时 $\mu_c=0.0615$，先于 $L=8$、$\Delta^2=6$ 时的 0.0334；$L=6$、$\Delta^2=14$ 时为 0.1384，先于 $L=4$、$\Delta^2=6$ 时的 0.1335。
- *全部有序对.* 取 $L\in\{2,\dots,12\}$ 与上述五个 $\Delta^2$ 值：“短者先断”在 1288/1375 对上成立，87 对失效；在 $\Delta^2$ 相同的 275/275 对上成立。失稳次序与 $\Delta^2/L^2$ 次序在 2970/2970 对上一致；这一项只是闭式 $\mu_c=\kappa x$ 的自洽检查。

**命题 4.25（$\mu\to0$ 时的全局极小点）**【已证明】 设 $L\ge2$，$\Delta^2>0$，$\mathcal E_\mu$ 定义在 $[0,1]^L$ 上（KL 在端点连续延拓）。
- (a) $w_{\min}>0$：$\mathcal E_\mu$ 的任一族全局极小点满足 $\tilde w^\ast(\mu)\to0$，即全部门趋于 $w_{\min}$，走廊有效电导 $1/S\to w_{\min}/L$（其最小值）。
- (b) $w_{\min}=0$：全局极小点的每个极限点恰有一个门为 0，其余 $L-1$ 个门等于 $\tilde w_0$（单边塌缩），有效电导为 0。

动力学在退火中是否到达全局极小点，未证明。

**证明.** 记 $\mathcal E_0=c^2\Delta^2/(2S)$，$K=\sum_e\mathrm{KL}(\tilde w_e\|\tilde w_0)$，二者在 $[0,1]^L$ 上连续（$w_{\min}=0$ 时某个 $w_e=0$ 意味着 $1/S=0$）。
- (a) $S$ 对每个坐标严格递减，所以 $\mathcal E_0$ 的唯一极小点是 $0$。由 $\mathcal E_0(\tilde w^\ast)\le\mathcal E_\mu(\tilde w^\ast)\le\mathcal E_\mu(0)=\mathcal E_0(0)+\mu K(0)$，得 $\mathcal E_0(\tilde w^\ast)-\mathcal E_0(0)\to0$；由紧性与极小点唯一，$\tilde w^\ast\to0$。
- (b) $Z:=\{\mathcal E_0=0\}$ 即至少一个门为 0 的点集。在 $Z$ 上 $K\ge k_1:=\ln\frac1{1-\tilde w_0}$，等号当且仅当恰一个门为 0、其余为 $\tilde w_0$。取这样的单边塌缩点作比较，得 $\mathcal E_\mu(\tilde w^\ast)\le\mu k_1$，故 $\mathcal E_0(\tilde w^\ast)\le\mu k_1\to0$，且 $K(\tilde w^\ast)\le k_1$。任一极限点 $\bar w$ 满足 $\mathcal E_0(\bar w)=0$、$K(\bar w)\le k_1$，即为单边塌缩点。∎

**数值核验**（`scripts/T4/check_referee_spinodal.py` 第 (3) 部分；走廊 C，$\tilde w_0=0.88$；多起点 L-BFGS-B）：
- $w_{\min}=0$：$\mu$ 从 0.2 到 $10^{-5}$，全局极小点都是单边塌缩，例如 $\mu=0.05$ 时为 `[1.00e-14, 8.80e-01, 8.80e-01, 8.80e-01]`。
- $w_{\min}=10^{-3}$：$\mu\ge10^{-3}$ 时为单边塌缩，$\mu\le10^{-4}$ 时全部关闭，电导 $2.500\times10^{-4}=w_{\min}/L$。
- $w_{\min}=0.1$：$\mu=0.2$ 时均匀态（0.759）即全局极小；$\mu=0.05$ 时为单边塌缩；$\mu\le0.01$ 时全部关闭。
- *旋节点不是全局切换点.* $w_{\min}=0$、$\mu=0.2>\mu_c=0.1337$ 时，均匀态虽线性稳定，其能量仍比全局极小高 0.189。所以 $\mu_c$ 只是均匀态的亚稳极限；有噪声的退火可能更早离开均匀态。【数值支持，未证明】

**对 v2.0 的修改建议.** §5 第 1 条“机制 1A（$K_m=1$ 自发旋节 KL 断裂，先剪短诱饵路径）”改为：

> “机制 1A（$K_m=1$，$\lambda=0$ 的单走廊模型，走廊长 $L\ge2$）：记 $r=w_{\min}/\Delta w$，$h(u)=u(1-u)/(w_{\min}+\Delta w\,u)$，$\tilde w_c$ 为方程 $2(\mathrm{logit}\,\tilde w_0-\mathrm{logit}\,u)\,u(1-u)=r+u$ 在 $(0,\tilde w_0)$ 内的最大根（无根或只有一个重根时不失稳）。慢退火下，均匀门态在 $\mu_c=c^2(\Delta w)^2h(\tilde w_c)\Delta^2/L^2$ 处失去线性稳定性；$\tilde w_c$ 只依赖 $(r,\tilde w_0)$，所以是否失稳与走廊无关。$0<r<\tilde w_0$ 且 $(1-r)(\mathrm{logit}\,\tilde w_0-\mathrm{logit}\,r)>1$ 时必失稳；失稳的必要条件为 $2(\tilde w_0/r)(1/e+\ln\frac{1}{1-\tilde w_0})>1$；$w_{\min}=0$ 时总失稳。失稳先后按 $\Delta^2/L^2$ 排序；只有当 $\Delta^2$ 相同时，才是‘短诱饵先断’。$w_{\min}>0$ 时不稳定窗口恰为 $(\mu_r,\mu_c)$，$\mu$ 更小时均匀态重新稳定。$\mu\to0$ 时能量的全局极小点把受应变走廊的有效电导降到最小：$w_{\min}=0$ 时为单边塌缩，$w_{\min}>0$ 时为全部关闭。退火动力学是否到达全局极小点、多走廊网络的情形均未证明；$\mu_c$ 只是均匀态的亚稳极限。”

v1.1 Thm 4.2(4) 的显式常数作同样替换。原式与正确值之比为 $h(\tilde w_0)/h(u_c)$，方向不定：$\tilde w_0\approx0.88$、$w_{\min}\approx0$ 时原式约偏小 2.97 倍；$\tilde w_0=0.06$、$r\approx0.027$ 时原式偏大约 1.7 倍；在 $(w_{\min},\tilde w_0)=(0.1,0.1)$ 时，原式所预言的失稳根本不存在。v1.1 Thm 4.2(3) 的“单边塌缩（$w_{e_*}\to w_{\min}$）”：$w_{\min}=0$ 时作为 $\mu\to0$ 全局极小点的极限成立；$w_{\min}>0$ 时 $\mu\to0$ 的极限是全部关闭（命题 4.25），单边塌缩只在中间一段 $\mu$ 上数值地出现（如 $w_{\min}=10^{-3}$、$10^{-3}\le\mu\le0.2$），未证明。

---

### 4.9 小结：v2.0 陈述逐条对照

| v2.0 / v1.1 陈述 | 结论 | 依据 |
| :--- | :--- | :--- |
| v2.0 §5 第 1 条 机制 1A“先剪短诱饵路径” | 部分有误：按 $\Delta^2/L^2$ 排序，有存在条件，窗口精确为 $(\mu_r,\mu_c)$ | 定理 4.22、推论 4.23–4.24 |
| v2.0 §5 第 1 条 $d_m=6$ 谱隙 $(0.5,1)$，$\tau=0.75$ | 正确 | 命题 4.13 |
| v2.0 §5 第 1 条 $d_m=8$ 谱隙 $(0.75,1)$，$\tau=0.875$ | 谱隙有误，应为 $(0.625,1)$；$\tau$ 可用 | 命题 4.13 |
| v2.0 §5 第 1 条 “0/210 失配” | 无法核验。本章对 $\widetilde{\mathcal G}_{\mathcal D}$ 为 0/620；若参照的是无限制 BFS，则会出现失配 | 定理 4.7 |
| v2.0 §5 第 1 条 无时间戳父槽指针 | 只在全局同步跳节拍下成立 | 定义 4.5 |
| v2.0 §5 第 2 条 IF3 $d_F\le0.50$ | 对 NS 后的正交帧，在 $d_m\in\{6,8,16\}$ 下都足够；$d_m=16$ 须另给阈值 | 推论 4.14 |
| v2.0 §5 第 3 条 乘序铁律 | 与第 6 行及和乐一致；反向边须左乘；跨边语义须声明 | 命题 4.20、定义 4.21 |
| v2.0 §5 第 4 条 三态证书与零伪 UNSAT | 在域内语义与同步跳节拍下成立；关闭开关时用悬挂顶点 | 定理 4.6–4.8、命题 4.10 |
| v2.0 §5 第 4 条 溢出不掩蔽存活 SAT | 只在改进 $t$ 规则下成立 | 命题 4.9 |
| v2.0 §5 第 4 条 8 字段证书 | 字段未定义；须含有序链与简单标志 | 定理 4.16 |
| v2.0 §5 第 4 条 RevalidateLive | SAT 规则成立，但两种升级都须清除最短标志；须补 UNSAT 规则 | 定义 4.18、定理 4.19 |
| v2.0 §2.2 按头分块的 mem 联络与 Protocol 1B 的槽分配 | 任意空槽分配需要顶点内跨头写入，v2.0 未定义；只写同号头则退化为 $K_m=1$ | 定义 4.5 后的说明 |
| v2.0 §5 第 5 条 鸽巢界 | 只是模型内的最坏情形必要条件，不是逐实例条件，也不是问题下界 | 命题 4.11、推论 4.12 |
| v2.0 §5 第 5 条 曲率语义与复杂度四象限 | 复杂度见第 5 章；曲率语义本章未单独核验 | — |
| v2.0 §2.2 $\rho(S_5)\subset\rho(S_7)\subset B_8^+$ | 正确，谱也相应嵌套 | 命题 4.13(b) |
| v1.1 Thm 4.3(3)、Thm 5.4(ii) | 只对域内游走成立；$K_{\rm hom}$ 须计入 $t$ | 定理 4.7–4.8 |
| v1.1 Prop 4.4(i)“$K_{\rm hom}>K_m$ 时给出 OVERFLOW” | 有误：溢出后仍可输出 SAT | 定理 4.8 后的修改建议 |
| v1.1 Algorithm 1 第 20 行门级读出 | 非简单链无保证，单环棒棒糖上必错 | 定理 4.16 |
| v1.1 Thm 4.2(4) | 常数有误，偏差方向不定，次序陈述有误 | 定理 4.22、推论 4.24 |
| v1.1 Thm 4.2(3) 单边塌缩 | 作为 $\mu\to0$ 的全局极小点，只在 $w_{\min}=0$ 时成立；$w_{\min}>0$ 时极限为全部关闭 | 命题 4.25 |
