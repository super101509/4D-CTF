## 第 7 章 结构良定性与离散时间动力学：MH-FatRG 头数翻倍的跨层链接、耗散积分器与 6A 交接

本章处理审稿意见 (B09)、(E25) 与 (A02) 中"单一变分方程"一项，对应 v2.0 §1、§2.1、§2.2、§3.1 第 3 条、§3.2、§6（6A、6B）与 §9 IF6。
新内容有五项。(i) 给出 MH-FatRG 在头数翻倍 $K_{z+1}=2K_z$ 下的良类型（well-typed）跨层链接（头森林、槽映射、头分辨的 $E_{\mathrm{RG}}^{\perp}$ 与 $E_{\mathrm{YM}}$），证明开边界下头复形单连通、平坦丛零挫败；指出 v2.0 字面类型化在 5A 下产生"孤儿头"，非二进底面上单子块的 $\pm1$ Haar 号会破坏 `sig`/`comp` 的平坦模，而 §3.1 希格斯规则是否造成挫败取决于一个 v2.0 未定义的读法；重新给出状态量、联络存储、二分带宽与度数的精确计数，其中 $V_\Omega<\tfrac43N$、"$<2\times$""$<4\times$"三条须加上"二进方形底面"这一假设。
(ii) 写出 §3.2 精确耗散恒等式的完整假设，证明不存在非常值周期轨道，证明任意平衡点的线性化在虚轴上没有非零特征值，因此不可能发生 Hopf 分岔；同时说明 $J\neq0$ 时哪些结论失效。
(iii) 针对 (E25) 构造一个对任意步长都满足 $L_{n+1}\le L_n$ 的确定性离散更新映射（DG-Lie，含有界深度的回退规则），给出各种复合方式的精度阶，给出一个步长受限的显式单调格式并说明其步长界在最坏情形下近乎紧，再与 v1.1 Thm 6.8 的 Strang/Cayley 分裂以及 v2.0 的 $T_2+\mathrm{NS}$ 作比较。
(iv) 把 6A 交接写成"持久总量 + 缓存"的形式并证明其恒等式；把 6B 精确表述为一条 Schur 补等价定理并给出证明。(v) 对 v2.0 做混合（hybrid）结构清单，用可证明的分离陈述代替"不存在单一变分方程"这类无法证明的说法，并为 §1 提出不夸大的措辞。
所有数值均取自 `scripts/T7/` 下脚本的实际输出（公共函数在 `scripts/T7/t7lib.py`）；文件名以 `t7_ref_` 开头的三个脚本是复核时补充的检验。

---

### 7.1 MH-FatRG 的良类型头森林（B09）

**定义 7.1（头森林与槽映射）.** 扇区记为 $s\in\{\mathrm{sig},\mathrm{mem},\mathrm{comp}\}$，层记为 $z=0,\dots,p$。二进情形取 $L=2^p$、$N=L^2$；一般情形第 $z$ 层为 $\lceil X/2^z\rceil\times\lceil Y/2^z\rceil$ 网格（逐层向上取整）。每层每个顶点上的头集合 $H_s(z)$ 与顶点无关（平移等变），$K_s(z):=|H_s(z)|$。对 $z\ge1$，槽映射
$$\pi_z:\;H_s(z)\to H_s(z-1)\times\{0,1\},\qquad a\mapsto(\mathrm{src}(a),\sigma(a))$$
为单射，其中 $\sigma=0$ 为标度槽，$\sigma=1$ 为小波槽。头 $a$ 的槽串 $\mathrm{str}(a)\in\{0,1\}^z$ 由 $\sigma$ 沿 $\mathrm{src}$ 链拼接而成。
若 $\mathrm{str}(a)=0^z$，称 $a$ 为纯标度链头；每个底层头 $b\in H_s(0)$ 在每层恰有一个以它为根的链头。头 $a$ 在顶点 $P$ 上携带 $\phi_P^a\in\mathbb R^{d_s}$。
若 $a$ 有水平连接，则在水平边上携带 $U^a_{P,P'}\in\mathrm{SO}(d_s)$。在每个子顶点 $c\in\mathrm{ch}(P)$ 上，父头 $a$ 与子头 $\mathrm{src}(a)$ 由垂直联络 $U^a_{P,c}\in\mathrm{SO}(d_s)$ 相连。
v2.0 §3.1 中的 $U^{(\sigma)}_{P,c}$ 即 $\mathrm{blockdiag}_h\,U^{\pi^{-1}(h,\sigma)}_{P,c}$。
本章用 $\sigma$ 记槽、用 $s$ 记扇区，以消除 (B09) 指出的上标 $(s)$ 一符两义。

**定义 7.2（类型化）.**
- **T1（v2.0 字面）**：三个扇区的 $\pi_z$ 都是到 $H_s(z-1)\times\{0,1\}$ 的双射，所以 $K_s(z)=2^zK_s(0)$。`mem` 小波头（$\sigma=1$）按 5A 既无水平边也无向上连边（v2.0 §3.1 第 3 条"切断全部 5 条外耦合……且无祖父连边"）。于是以 `mem` 小波头为 src 的父头虽被分配了存储，却没有任何垂直耦合，本章称之为**孤儿头**。
- **T2（推荐）**：`sig`、`comp` 与 T1 相同，即 $K_s(z)=2^zK_s(0)$。`mem` 中只有链头派生父头，即 $\pi_z$ 的像为 $H^{\mathrm{chain}}_{\mathrm{mem}}(z-1)\times\{0,1\}$。由此 $K_{\mathrm{mem}}(z)=2K_{\mathrm{mem}}(0)$（$z\ge1$），即 $K_{\mathrm m}(0)$ 个链头加 $K_{\mathrm m}(0)$ 个终端小波头。
- **T3**：在 T2 基础上令 `sig` 只保留标度槽，即 $K_{\mathrm{sig}}(z)=K_{\mathrm{sig}}(0)$。
- **T-A（计数约定）**：三个扇区都按 $K_s(z)=2^zK_s(0)$ 翻倍、不施加 5A，所有头都有水平边和有效垂直边。它与 T1 的分配量相同，只用于与 v2.0 §2.1 的计数对照。

**定义 7.3（良类型能量与希格斯读法）.** 设 $P$ 位于第 $z\ge1$ 层，$\mathrm{ch}(P)$ 是其在第 $z-1$ 层的子顶点（非二进底面时 $|\mathrm{ch}(P)|\in\{1,2,4\}$）。
对 $c=(2X+\alpha,2Y+\beta)$ 取 Haar 号 $\epsilon_c=(-1)^{\alpha+\beta}$，并定义零均值号 $\tilde\epsilon_c:=\epsilon_c-|\mathrm{ch}(P)|^{-1}\sum_{c'}\epsilon_{c'}$。
令 $\Psi_{s,z}$ 在 `mem` 上为 $\Psi_{R_z}$（$R_z=2^{-z}R_0$），在 `sig`、`comp` 上为恒等映射。对每个有垂直链接的父头 $a$（记 $h=\mathrm{src}(a)$），定义
$$e^{\perp}_a(P)=\begin{cases}\dfrac{c^2w_\perp}{8}\displaystyle\sum_{c\in\mathrm{ch}(P)}\big\|\Psi_{s,z-1}(\phi_P^a)-U^a_{P,c}\Psi_{s,z-1}(\phi_c^h)\big\|^2,&\sigma(a)=0,\\[2mm]\dfrac{c^2w_\perp}{2}\Big\|\phi_P^a-\dfrac14\displaystyle\sum_{c}\tilde\epsilon_c\,U^a_{P,c}\Psi_{s,z-1}(\phi_c^h)\Big\|^2,&\sigma(a)=1,\end{cases}$$
并令 $E_{\mathrm{RG}}^{\perp}=\sum_{s,z,P,a}e^\perp_a(P)$。`comp` 上头分辨的 $E_{\mathrm{YM}}=\beta\sum_{\square}(d-\mathrm{tr}\,H_\square)$ 对三类 2-胞腔求和：(a) 同一头的水平方格；(b) 三角形 $H=U^a_{P,c_2}U^h_{c_2,c_1}(U^a_{P,c_1})^T$，其中 $c_1,c_2$ 为同块相邻子顶点；(c) 梯形 $H=U^a_{P,P'}U^a_{P',c'}U^h_{c',c}(U^a_{P,c})^T$，其中 $c\in\mathrm{ch}(P)$ 与 $c'\in\mathrm{ch}(P')$ 跨块相邻。
在位势取 $V(\psi)=\tfrac{\lambda}{4}(\|\psi\|^2-1)^2+\tfrac{\alpha}{2}\|\psi\|^2$。v2.0 §3.1 第 1 条只对"顶点场"写出 $E_{\mathrm{pot}}$，并规定"小波槽 $\lambda^{(1)}=0$"，但没有说明 $z\ge1$ 时顶点场如何由头组成。本章区分四种读法：
- **(R1) 逐头字面读法**：每个头 $a$ 有自己的 $V_a(\phi^a_P)$，$\lambda_a>0$ 当且仅当 $a$ 为底层头或 $\sigma(a)=0$；
- **(R2) 链规则**：每个头有自己的 $V_a$，$\lambda_a>0$ 当且仅当 $a$ 为纯标度链头；
- **(R3) 槽块读法**：在每个 $(s,P)$ 上，$z=0$ 时 $V$ 作用于整个扇区纤维；$z\ge1$ 时 $\lambda>0$ 作用于标度槽块 $\phi_P^{(0)}$（全部 $\sigma=0$ 头拼接）的范数，小波槽块 $\phi_P^{(1)}$ 只有 $\tfrac{\alpha^{(1)}}2\|\phi_P^{(1)}\|^2$；
- **(R4) 扇区顶点读法**：$V$ 作用于整个扇区纤维 $(\phi_P^a)_{a\in H_s(z)}$ 的范数。

**引理 7.4（头复形单连通）.** 【已证明】 设底面为开边界，粗化为逐层向上取整。对任意类型化（T1、T2、T3、T-A）与任意扇区，取头复形如下：顶点为 $(z,P,a)$；边为水平边（$a$ 有水平连接时）与有效垂直边 $(z,P,a)$–$(z-1,c,\mathrm{src}(a))$；2-胞腔为定义 7.3 中的水平方格、同块三角形与跨块梯形。则头复形的每个连通分支都单连通。
因此在开边界下，平坦（所有方格、三角形与梯形的和乐都等于 $I$）当且仅当在每个连通分支上 $U^a_{P,Q}=g^a_P(g^{a'}_Q)^T$（纯规范）。

**证明.** 对层归纳，并在每层内按字典序逐个加入顶点。第 0 层：每个根头的网格连同全部方格是一个矩形盘，单连通。设已加入部分 $K$ 的每个分支单连通，现加入第 $z$ 层头 $a$（$h=\mathrm{src}(a)$）在 $P$ 处的顶点。
(1) 若 $a$ 有有效垂直边，则 $h$ 有水平连接（没有水平连接的只有 5A 下的 `mem` 小波头，而它们在 T2/T3 中不派生父头，在 T1 中派生的是孤儿头）。$P$ 与 $|\mathrm{ch}(P)|\in\{1,2,4\}$ 个子顶点相连，同块相邻子顶点之间的三角形把 $P$ 的星形填成一个锥。
锥可缩，它沿子顶点诱导子图粘到 $K$ 上。该子图是一个点、一条边，或由 $h$ 的一个方格围成的 4-圈。前两种情形粘合集可缩，同伦型不变；第三种情形由 van Kampen 定理，$\pi_1$ 变为 $\pi_1(K)$ 模去该 4-圈的类，仍然平凡。
(2) 若 $a$ 没有有效垂直边（T1 孤儿头），$P$ 不与下层相连：$a$ 有水平连接时，同层同头的顶点合成一个新的连通分支；否则（作为孤儿的 `mem` 小波头）每个顶点自成一个分支。
(3) 再加入 $P$ 与已加入的左邻或下邻 $P'$ 之间的水平边（$a$ 有水平连接时）。若 $P,P'$ 已在同一分支，每条新边给 $\pi_1$ 增加一个自由生成元。
跨块梯形 $(P,P',c',c)$ 的边界恰是一条这样的新回路 $P\to P'\to c'\to c\to P$，把该生成元消去。这样的梯形总存在：对 $P=(x,y)$、$P'=(x+1,y)$，由 $x+1\le X_z-1$ 得 $2x+2\le 2X_z-2<X_{z-1}$，所以 $c=(2x+1,2y)$ 与 $c'=(2x+2,2y)$ 都存在；竖直方向同理。
其余梯形以及方格 $(P,P',P'',P''')$ 都沿已可缩的回路粘合，只增加 $H_2$，不改变 $\pi_1$。孤儿情形下加入水平边与方格只是在搭一个矩形盘。
所以每个分支都单连通。对单连通 2-复形，所有 2-胞腔和乐平凡意味着平行移动只依赖端点；取 $g$ 为从基点出发的平行移动，即得纯规范形式。反向蕴含是直接计算。∎
周期边界下第 0 层是环面，$b_1\neq0$，平坦不再蕴含纯规范；这正是定理 7.5 需要开边界的原因。

**定理 7.5（平坦丛零挫败）.** 【已证明】 假设：(Z1) 类型化为 T2 或 T3；(Z2) 小波项使用零均值号 $\tilde\epsilon$；(Z3) 每个 $\Psi_{s,z}$ 是 $\mathrm O(d)$-等变单射，即 $\Psi(gx)=g\Psi(x)$；(Z4) 希格斯读法为 (R2)、(R3) 或 (R4)，非链头（对 (R3) 为小波槽块）有 $\alpha\ge0$、$\lambda=0$，且所用在位势在各层有公共极小半径 $r_s^*$（例如 $\lambda,\alpha$ 与 $z$ 无关）；(Z5) 底面为开边界。
则对任意平坦丛（由引理 7.4，$U^a_{P,Q}=g^a_P(g^{a'}_Q)^T$）以及任意向量族 $\{x_b\}_{b\in H_s(0)}$（(R2) 下要求每个 $\|x_b\|=r_s^*$；(R3)、(R4) 下要求 $\sum_b\|x_b\|^2=(r_s^*)^2$），构型
$$\phi_P^a=g^a_P\,x_a,\qquad x_a=\begin{cases}x_{\mathrm{root}(a)},&a\ \text{为纯标度链头},\\0,&\text{否则}\end{cases}$$
满足 $E_s^{\parallel}=E_{\mathrm{RG}}^\perp=E_{\mathrm{YM}}^{\mathrm{comp}}=0$，且每个在位势项都取到全局极小，因此该构型是 $E$ 中这些项之和的全局极小点。

**证明.** 水平项：$\Psi(g_Px_a)-g_Pg_{P'}^T\Psi(g_{P'}x_a)=g_P\Psi(x_a)-g_P\Psi(x_a)=0$，这里用到 (Z3)。
标度槽：若 $a$ 是链头，则 $\mathrm{src}(a)$ 也是链头，且二者有同一个根，$x_a=x_{\mathrm{src}(a)}$，残差同理为零；若 $a$ 不是链头，则 $\mathrm{str}(a)=\mathrm{str}(\mathrm{src}(a))\,0$ 中含 1，$\mathrm{src}(a)$ 也不是链头，两端都为 0。
小波槽：$x_a=0$，且 $\tfrac14\sum_c\tilde\epsilon_c g_Pg_c^T\Psi(g_cx_h)=\tfrac14g_P\Psi(x_h)\sum_c\tilde\epsilon_c=0$，这里用到 (Z2)。
平坦联络的所有方格、三角形与梯形和乐都等于 $I$，所以 $E_{\mathrm{YM}}=0$。
在位势：(R2) 下链头位于公共极小半径 $r^*_s$，非链头有 $\lambda_a=0$、$\alpha_a\ge0$，在 0 处取极小。(R3) 下 $z\ge1$ 的标度槽块范数平方为 $\sum_{\text{链头}}\|x_{\mathrm{root}}\|^2=\sum_b\|x_b\|^2=(r_s^*)^2$（每个根在每层恰有一个链头，非链标度槽头取 0），小波槽块为 0；$z=0$ 时块即整个纤维，结论相同。(R4) 同理。
其余各项都非负，命题得证。∎

**推论 7.6（单子块、希格斯读法与孤儿头）.** 【v2.0 原陈述有误，已更正】
(a) 逐层向上取整的非二进底面上 $|\mathrm{ch}(P)|\in\{1,2,4\}$，且两子块的两个子顶点必在同一行或同一列相邻，故 $\sum_c\epsilon_c=0$；**只有单子块**满足 $\sum_c\epsilon_c\neq0$。
若在单子块上使用 $\pm1$ 号，并且该小波头有水平邻居或父头（`sig`、`comp`），则零能量构型在该扇区必须取 $\Psi(x_h)=0$。原因是：零能量要求链头取平坦值 $g\,x$，平衡块中的小波头取 0，而单子块中的小波头取 $\tfrac14\epsilon_c g_P\Psi(x_h)$，二者之间的水平残差（或其父头的标度槽残差）只有在 $\Psi(x_h)=0$ 时才为零。
所以该扇区的非零平坦模消失；若 $r_s^*>0$，最小能量严格为正。`mem` 小波头在 5A 下既无水平边也无父头，且 $\lambda^{(1)}=\alpha^{(1)}=0$，不受影响。零均值号 $\tilde\epsilon$ 等价于"单子块的小波槽没有输入"。
(b) 在 (R1) 逐头字面读法下，形如 $\mathrm{str}(a)=(\dots1\dots0)$ 的标度槽头要求 $\lambda_a>0$。设底层头的真空半径 $r^*>0$，块平衡或使用零均值号，且 $a$ 不在 T1 的孤儿分支中。若所有应变项与 $E_{\mathrm{YM}}$ 都为零且底层头位于真空半径，则 $a$ 必须取 0：$a$ 的槽串含 1，所以它的 src 链上有一个以链头为 src 的小波头，该小波头的零残差值为 0，这个 0 再经后续槽的残差传到 $a$。于是只要 $0\le\alpha_a<\lambda_a$，这样的头在每个顶点比自身在位势的极小多出 $(\lambda_a-\alpha_a)^2/(4\lambda_a)$（$\alpha_a=0$ 时为 $\lambda_a/4$）。所以各项的极小不能同时取到；能量强制时极小点存在，总能量的极小值严格大于各项极小值之和，平坦模受挫。在 (R2)、(R3)、(R4) 下没有这种挫败（定理 7.5）。因此 v2.0 是否受挫取决于它采用哪种读法（定义 7.7 (D1)）。
(c) T1 中的孤儿头没有有效垂直边，它连同经有效垂直边与它相连的较粗层后代头构成头复形的一个独立连通分支（以 `mem` 小波头为 src 的更粗层孤儿另成分支）；作为孤儿的 `mem` 小波头没有水平边，其每个顶点各成一个分支（引理 7.4 证明的情形 (2)）。每个这样的分支上，孤儿头只受水平项约束（成为一个平坦截面，孤立顶点上则完全自由），不受任何垂直约束，分支内其余头的零残差值由它确定。所以每个孤儿分支额外贡献 $d_{\mathrm{mem}}$ 个与物理平坦模无关的零模。

**证明.** (a) 子顶点为 $(2X+\alpha,2Y+\beta)$；两子块只能是 $\{(0,\beta),(1,\beta)\}$ 或 $\{(\alpha,0),(\alpha,1)\}$，其号为 $\pm1$ 各一个。挫败部分已在陈述中给出：零能量迫使全部残差为零，再沿上述水平（或父头）残差比较两个小波头的取值即可。
(b) 陈述中已给出论证；超额 $(\lambda_a-\alpha_a)^2/(4\lambda_a)$ 由 $V$ 关于 $\|\psi\|^2$ 的极小点 $1-\alpha_a/\lambda_a$ 直接算出。(c) 分支上的零能量条件中，水平项把孤儿头约束为平坦截面 $g\,x$（孤立顶点上无约束），$x\in\mathbb R^{d_{\mathrm{mem}}}$ 任意；分支内的垂直项把其余头确定为 $x$ 的函数（标度子头取平行移动后的值，小波子头取 0）。所以线性化后的零能量集合维数是 $d_{\mathrm{mem}}$，且与其余分支独立。∎

**定义 7.7（作者需补充的类型化数据）.** 【需作者补充定义】 下列各项 v2.0 未作规定（outline silent），本章的结论在每一项上都写明了所采用的读法：
- (D1) 希格斯项的读法：(R1)–(R4) 中的哪一种（推论 7.6(b)）。
- (D2) `sig` 的类型化：T2（与 §3.1 第 3 条对 `comp`/`sig` 的双槽胞腔一致，但需把 §2.2 的结构群改为逐层形式），或 T3（与 §2.2 的单个 $\mathrm{SO}(d_{\mathrm{sig}})$ 及铁律 D.1 的波导角色一致，但需从 §3.1 第 3 条中删去 `sig` 的小波项）。
- (D3) 头分辨形式下，$E^{\mathrm{mem}}_{\mathrm{disc}}$、$E^{\mathrm{spec}}_{\mathrm{anchor}}$、$E^{\mathrm{comp}}_{\mathrm{gate}}$ 与陀螺耦合 $G(U)$ 是否作用于垂直联络 $U^a_{P,c}$；三角形与梯形胞腔所用的层权重 $\beta_{\mathrm{comp}}(z_\square)$；以及 $w_\perp(z_P)$ 中的层指标。若 $E_{\mathrm{disc}}^{\mathrm{mem}}$ 作用于垂直联络，则定理 7.5 还要求纯规范联络取在晶体点 $B_{d_m}^+$ 上。
- (D4) 非二进底面的粗化规则（本章取逐层向上取整）与边界条件（开或周期）。
- (D5) `mem` 链上的公共真空半径：v2.0 §3.1 写 $A_i^{\mathrm{mem}}=\alpha^{\mathrm{mem}}(z_i)I$，若 $\lambda^{\mathrm{mem}}>0$ 且 $\alpha^{\mathrm{mem}}(z)/\lambda^{\mathrm{mem}}(z)$ 随 $z$ 变化，则链上各层的极小半径不同，(Z4) 不成立。
- (D6) 6A-Reset 的系数映射与 6B 中"旋转"一词的所指（见 7.4 节）。

**数值核验**（`scripts/T7/t7_mhfatrg.py`、`scripts/T7/t7_ref_mhfatrg.py`）。纯规范平坦构型下，T1/T2/T3 在 $8\times8$ 底面上 $E_\parallel\le2.4\times10^{-29}$、$E_\perp\le4.4\times10^{-30}$、$E_{\mathrm{YM}}\le3.6\times10^{-14}$（423 个 comp 胞腔），而随机联络对照为 $E_\parallel+E_\perp=456.375$、$E_{\mathrm{YM}}=1239.091$（T2）；规范不变性误差 $|\Delta E|\le2\times10^{-13}$。
头复形 Betti 数（R4，开边界）：T1/T2 的 `comp` 与 T2 的 `mem` 在 $4\times4$、$8\times8$、$6\times6$ 上都有 $b_0=1$、$b_1=0$；T1 的 `mem` 有 $b_1=0$，但 $b_0=3,10,10$（孤儿分支）。
单子块普查（R1）：$6\times6$、$5\times7$、$10\times6$、$12\times12$、$15\times15$ 各有 1 个单子块，$257\times257$ 有 8 个；它们全部不平衡，而所有两子块（例如 $257^2$ 上的 510 个、$1024\times1$ 上的 1023 个）与四子块全部平衡；$6\times4$ 没有单子块。
线性化应变算子的零空间（T2，三个扇区 $d=2$，$d_0=6$）：没有单子块的 $6\times4$、$12\times8$ 用 $\pm1$ 号时就是 6（次小奇异值 $0.722$、$0.416$）；有单子块的 $6\times6$、$10\times6$ 用 $\pm1$ 号时降为 $2=d_{\mathrm{mem}}$（次小奇异值 $2.68\times10^{-2}$、$2.12\times10^{-2}$），用零均值号时恢复为 6。
能量（T2）：$6\times6$ 时 $\pm1$ 号的 $E_\perp=7.813\times10^{-2}$，零均值号为 $2.4\times10^{-30}$；$5\times7$ 时分别为 $8.750\times10^{-2}$ 与 $2.7\times10^{-30}$。
希格斯读法（R3，$8\times8$，$K_0=(1,2,2)$，$d=3$，$\lambda=1$，$\alpha=0$；只统计 `mem` 与 `comp`，因为 $\lambda_{\mathrm{sig}}=0$）：平坦构型的在位势在 (R1) 下为 T1 $7.0000$、T2/T3 $3.5000$，在 (R2)、(R3)、(R4) 下都 $\le7.9\times10^{-30}$。T2/T3 的 $3.5=14\times\tfrac14$ 恰好来自 `comp` 的 14 个非链标度头（$z=2$ 层 $4\times2$ 个，$z=3$ 层 $1\times2\times3$ 个）。T1 多出的 $3.5$ 来自孤儿分支中取 0 的 `mem` 标度头。在这个例子里孤儿分支不受垂直约束：$z=3$ 层的孤儿是孤立点，$z=2$ 层孤儿的标度子头随它取真空值，所以整个分支可以取真空平坦值而不产生应变。因此这一部分不是挫败，T1 在此例中真正的 (R1) 挫败与 T2 相同。`scripts/T7/t7_mhfatrg.py` B 段（$K_0=(1,1,1)$）相应为 T1 $3.5000$、T2/T3 $1.7500$。
孤儿零模：T1 在 $4\times4$ 与 $8\times8$ 上的零空间维数为 **10** 与 **24**，即 $6+2\times2$ 与 $6+2\times9$，与孤儿分支数 $b_0-1=2,9$ 一致；T2/T3 二进情形恰为 6，次小奇异值 $0.58$。

**对 v2.0 的修改建议.** v2.0 §3.1 第 3 条中的"$\epsilon_c\in\{+1,-1,+1,-1\},\sum_c\epsilon_c=0$"改为："对 $c=(2X+\alpha,2Y+\beta)$ 取 $\epsilon_c=(-1)^{\alpha+\beta}$；非二进底面上，单子块（$|\mathrm{ch}(P)|=1$）的小波槽无输入（等价于零均值号 $\tilde\epsilon_c$），两子块与四子块不变。
$U^{(\sigma)}_{P,c}$ 按头分块，父头 $(\sigma,h)$ 只与子头 $h$ 相连。"
§3.1 第 1 条的"小波槽 $\lambda^{(1)}=0$"须写明读法，可在下面两种措辞中选一："$\lambda>0$ 作用于整个标度槽块 $\phi_P^{(0)}$ 的范数，小波槽块 $\lambda^{(1)}=0$"（槽块读法），或"仅纯标度链头（槽串 $0^z$）取 $\lambda>0$"（链规则）；两种措辞都须补上"沿各层有公共真空半径"。逐头字面读法会使平坦模受挫，不应采用。
§2.1 的"令头数随尺度翻倍 $K_{z+1}=2K_z$"改为："`sig`/`comp` 满足 $K_{s}(z)=2^zK_s(0)$；在 5A 下 `mem` 仅链头派生父头，$K_{\mathrm{mem}}(z)=2K_{\mathrm{mem}}(0)$（$z\ge1$），不分配孤儿头。"
§2.2 的结构群 $\mathcal G_{\mathrm{struct}}=\mathrm{SO}(d_{\mathrm{sig}})\times\cdots$ 与 §3.1 第 3 条的 `sig` 双槽胞腔不一致，须按定义 7.7 (D2) 二选一：采用 T2 时改为逐层 $\mathcal G_{\mathrm{struct}}(z)=\mathrm{SO}(d_{\mathrm{sig}})^{K_{\mathrm{sig}}(z)}\times\mathrm{SO}(d_m)^{K_m(z)}\times\mathrm{SO}(d_c)^{K_c(z)}$；采用 T3 时保留单个 $\mathrm{SO}(d_{\mathrm{sig}})$，并删去 `sig` 的小波项。另须注明零挫败只在开边界下成立。

**命题 7.8（计数，开边界）.** 【已证明】 设底面为二进方形 $L=2^p$，并统一记水平边的容量为头宽 $d$，垂直边的容量为 $2d$（一个子头连两个父槽）。v2.0 §2.1 的求和式 $\sum_zN/4^z$ 隐含了这一假设；在此假设下它的三条界都成立（第 1–3 项），但假设须写明，因为第 4 项表明非二进底面上 $V_\Omega<\tfrac43N$ 不成立。
1. $V_\Omega=\sum_{z=0}^p4^{p-z}=\frac{4N-1}{3}<\frac43N$。最大顶点度为 $4+1+4=9$；最大头度为 $4$（水平）$+4$（向下）$+2$（向上，两个父槽）$=10$。
2. T-A 下，状态比为 $\sum_z2^{-z}=2-2^{-p}$；联络存储比为 $\dfrac{8L^2-8L-2pL}{2L(L-1)}=4-\dfrac{p}{L-1}$；中平面割为 $(p+2)Ld_0$，其中 $pLd_0$ 来自各层水平边，$2Ld_0$ 来自顶点（apex）到跨面两个子顶点的垂直边。
3. T2：记 $D=\sum_{s\in\{\mathrm{sig},\mathrm{comp}\}}d_sK_s(0)$、$D_m=d_mK_m(0)$、$D_2=\sum d_s^2K_s(0)$、$D_{2m}=d_m^2K_m(0)$、$d_0=D+D_m$。
则状态比为 $[D(2-2^{-p})+D_m(\tfrac53-\tfrac23 4^{-p})]/d_0$；存储比为 $\dfrac{D_2(8L^2-8L-2pL)+D_{2m}(\tfrac{16}{3}L^2-4L-\tfrac43)}{2L(L-1)(D_2+D_{2m})}$；中平面割为 $(p+2)LD+(2L+2)D_m$。
三者分别严格小于 2、小于 4，割为 $\Theta(Ld_0\log L)$（只要 $D>0$）。
4. 非二进底面（逐层向上取整）时，$V_\Omega<\tfrac43N$ 一般**不成立**。只能得到 $V_\Omega\le\tfrac43N+2(X+Y)+p+1$，其中用到 $\lceil X/2^z\rceil\lceil Y/2^z\rceil\le N4^{-z}+(X+Y)2^{-z}+1$。
5. 以上均为开边界；周期边界会改变低阶项。

**证明.** 第 1、2 项是几何级数求和。存储：第 $z$ 层每个头有 $2L_z(L_z-1)$ 条水平边与 $4L_z^2$ 条垂直边，头数为 $2^zK$，对 $z$ 求和即得。
割：第 $z<p$ 层恰有 $L_z$ 条水平边跨中平面，每层贡献 $L_z\cdot2^zd_0=Ld_0$；顶点有两个子顶点在另一侧，贡献 $2\cdot2\cdot2^{p-1}d_0=2Ld_0$。
第 3 项对 `mem` 单独求和：链头的水平边贡献 $\sum_{z<p}L_zD_m=(2L-2)D_m$；顶点处 $2K_m(0)$ 个头各有两条跨面垂直边，贡献 $4D_m$；存储项按同样方法逐层累加（水平 $\tfrac83L^2-4L+\tfrac43$，垂直 $\tfrac83L^2-\tfrac83$）。第 4 项逐层求和。∎

**数值核验**（`scripts/T7/t7_mhfatrg.py` D 段）。闭式与枚举完全一致：例如 $p=8$ 时存储比 $3.968627$、状态比 $1.996094$、割$/(Ld_0)=10$。
T2 取维数 $(8,8,8)$、$K_0=(1,2,2)$、$d_0=40$：$p=8$ 时状态比 $1.8643$、存储比 $3.4489$、割 $69664$，与公式一致；$p=12$ 时为 $1.8665$、$3.4650$、$1507360$，同样一致。
T1 在 $p=12$ 时状态比 $1.9998$，其中有效部分仅 $1.8998$；分配存储比 $3.7977$。所有情形头度均为 10，最大顶点度为 9。二进情形 $V_\Omega=(4N-1)/3$（5, 21, 85, 341）。
**反例**：$3\times3$ 时 $V_\Omega=14>12$，$15\times15$ 时 $310>300$，$257\times257$ 时 $88413>88065.3$；$257^2$ 的状态比为 $2.066$、存储比为 $4.089$；$1024\times1$ 的条带上状态比与存储比分别达到 $11.0$ 与 $29.0$。

**对 v2.0 的修改建议.** v2.0 §2.1 的"$V_\Omega=\sum_zN/4^z<\tfrac43N$ …… 总物质场状态 $O(Nd_0)$（$<2\times$ 底层）；总联络存储 …（$<4\times$ 底层）"改为："对二进方形底面 $L=2^p$（开边界）：$V_\Omega=(4N-1)/3$；T2 类型化下状态比为 $[D(2-2^{-p})+D_m(\tfrac53-\tfrac23 4^{-p})]/d_0<2$、存储比 $<4$（闭式见命题 7.8）。
非二进方形底面上这些常数不成立，只保持 $O(\cdot)$ 量级；长条底面上连量级也不成立，例如 $1024\times1$ 条带的状态比为 $11=\log_2X+1$，随 $X$ 无界增长。""最大邻域度 $\max\deg\le9$"保留，但须注明这是顶点度，头级度为 10。

**命题 7.9（二分带宽）.** 【已证明】 在 T-A 计数约定下，二分带宽 $B:=\min_{|A|=\lfloor V/2\rfloor}\mathrm{cap}(\partial A)$ 满足
$$\big(\lfloor p/2\rfloor+1\big)\frac{Ld_0}{8}\;\le\;B\;\le\;(p+2)Ld_0 .$$
T2 下 $\big(\lfloor p/2\rfloor+1\big)LD/8\le B_{\mathrm{T2}}\le(p+2)LD+(2L+2)D_m$；T3 下下界中的 $D$ 换成 $d_cK_c(0)$。因此只要 $D>0$（T3 时 $K_c(0)>0$），v2.0 §2.1 的"$\Theta(Ld_0\log_2L)$"成立。
v1.1 Thm 5.9(iii) 的"Cut $=Ld_0\log_2L$，无跨尺度边穿越"不成立，因为中平面必然切断顶点的两条垂直边。若垂直边只按子头宽度计容量（单槽约定），中平面割为 $(p+1)Ld_0$，同样大于 $pLd_0$。

**证明.** 上界即命题 7.8 的中平面割。下界：记 $a_z=|A\cap\text{第 }z\text{ 层}|/(N4^{-z})$，$\mu_z=\min(a_z,1-a_z)$。
由 $|A|=\lfloor V/2\rfloor=\tfrac{2N-2}{3}$ 且第 $z\ge1$ 各层合计只有 $(N-1)/3$ 个顶点，得 $a_0\in[\tfrac13-\tfrac1{3N},\,\tfrac23-\tfrac2{3N}]$，从而 $\mu_0\ge\tfrac13-\tfrac1{3N}\ge\tfrac14$（$N\ge4$）。
初等网格等周引理：在 $k\times k$ 网格中，大小为 $m\le k^2/2$ 的子集的边界至少为 $m/k$。证明：若没有一列整列属于该子集，则每个与它相交的列至少贡献一条边界边，而相交的列至少有 $m/k$ 个；若有整列属于该子集，则每一行都与它相交，而整行属于它的行至多 $m/k\le k/2$ 个，其余至少 $k/2\ge m/k$ 行各贡献一条边界边。
由此，第 $z$ 层的水平割容量 $\ge\mu_zL_z\cdot2^zd_0=\mu_zLd_0$。
第 $z$ 与 $z+1$ 层之间被割的垂直边至少有 $|s_z-4s_{z+1}|=N4^{-z}|a_z-a_{z+1}|$ 条（$s_z$ 为 $A$ 在第 $z$ 层的点数），每条容量 $2^{z+1}d_0$，所以垂直割容量 $\ge2N2^{-z}d_0|a_z-a_{z+1}|$。
取 $z_1=\lfloor p/2\rfloor$。若对所有 $z\le z_1$ 都有 $\mu_z\ge\tfrac18$，则 $B\ge(z_1+1)Ld_0/8$。
否则存在 $z'\le z_1$ 使 $\mu_{z'}<\tfrac18$；由于 $\mu$ 是 1-Lipschitz 的且 $\mu_0\ge\tfrac14$，有 $\sum_{z<z'}|a_z-a_{z+1}|>\tfrac18$，于是 $B\ge2N2^{-z_1}d_0/8\ge L^{3/2}d_0/4$，这个量不小于 $(z_1+1)Ld_0/8$。
T2/T3 的下界：删去容量不会增大最小割，而 T2 的 `sig`+`comp` 部分（T3 的 `comp` 部分）本身就是 $d_0$ 换成 $D$（换成 $d_cK_c(0)$）的 T-A 金字塔。单槽约定下顶点的两条跨面垂直边容量各为 $2^{p-1}d_0$。∎

**数值核验**（`scripts/T7/t7_mhfatrg.py` E 段、`scripts/T7/t7_ref_mhfatrg.py` R5）。等周引理在 $2\times2$、$3\times3$、$4\times4$ 网格上穷举成立，余量分别为 $1.000/1.667/1.750$；Bollobás–Leader 型界 $\min(k,2\sqrt m)$ 的余量为 $0.000$（紧）。
$L=4$ 时对全部 352716 个平衡划分穷举，最小二分为 $16=(p+2)L$，而 v1.1 公式给出 $pL=8$。
精确混合整数规划（HiGHS，相对间隙 0，状态为最优）：$V$ 为奇数，两侧大小不等，所以把顶点（apex）分别固定在较大侧与较小侧各解一次，取较小者。T-A（$d_0=1$，双槽垂直容量）在 $L=4,8,16$ 上两种放置的最优值为 $16/40/96$ 与 $19/43/99$，最小二分为 $16/40/96$，恰为 $(p+2)L$；T2（维数 8，$K_0=(1,2,2)$）在 $L=4,8$ 上为 $544/1248$（另一种放置为 $664/1368$），恰为 $(p+2)LD+(2L+2)D_m$。$L=32$ 只有 Kernighan–Lin 上界 $224=(p+2)L$。
因此"$B=(p+2)Ld_0$ 精确成立"在 $L\le16$ 上已由精确求解确认，一般 $L$ 未证明；已证下界的常数 $1/8$ 很松。

**对 v2.0 的修改建议.** v2.0 §2.1 的"总跨层二分带宽 $\Theta(Ld_0\log_2L)$"保留，并补充："中平面割恰为 $(p+2)Ld_0$（T2 下为 $(p+2)LD+(2L+2)D_m$），其中 $2Ld_0$ 来自顶点的跨面垂直边；可证下界为 $(\lfloor p/2\rfloor+1)Ld_0/8$；$L\le16$ 时中平面割就是最小二分。"

---

### 7.2 精确耗散、无周期轨道与无 Hopf（v2.0 §3.2）

**定义 7.10（耗散假设 H1–H5）.** H1：$M_i\succ0$ 为常矩阵，不依赖 $(\phi,q,U,t)$。H2：$\Gamma_i\succ0$（正定，不只是半正定）。
H3：$\Omega_i^T=-\Omega_i$，$\kappa_{ji}=-\kappa_{ij}$，$U_{ji}=U_{ij}^T$，每条无向边只存一个联络变量，由此 $G(U)^T=-G(U)$ 对**任意**矩阵 $U$ 成立，不必正交。
H4：$\eta_q,\eta_U>0$，$E\in C^1$（线性化时要求 $C^2$），$\mathrm{grad}_UE=U\,\mathrm{skew}(U^T\nabla_UE)$。
H5：$J\equiv0$，且无 WRITE 跳变或门控事件。

**定理 7.11（精确耗散恒等式）.** 【已证明】 在 H1–H5 下，沿 v2.0 §3.2 的解有
$$\frac{dL}{dt}=-\sum_iv_i^T\Gamma_iv_i-\eta_q\|\nabla_qE\|_2^2-\eta_U\|\mathrm{grad}_UE\|_F^2\le0 .$$
**证明.** $\frac{d}{dt}\tfrac12v^TMv=v^T(-\nabla_\phi E-\Gamma v+G(U)v)$，而 $v^TGv=0$。
$\frac{d}{dt}E=\nabla_\phi E\cdot v+\nabla_qE\cdot\dot q+\langle\nabla_UE,\dot U\rangle$，其中 $\langle\nabla_UE,-\eta_UU\Omega\rangle=-\eta_U\langle U^T\nabla_UE,\Omega\rangle=-\eta_U\|\Omega\|_F^2$，$\Omega=\mathrm{skew}(U^T\nabla_UE)$；该流保持 $U$ 正交，故 $\|U\Omega\|_F=\|\Omega\|_F$。
两式相加即得。若 $M$ 依赖状态，会多出 $\tfrac12v^T\dot Mv$ 一项，此时恒等式失效。∎

**推论 7.12（无非常值周期轨道；LaSalle）.** 【已证明】 在 H1–H5 下：(a) 不存在非常值周期解。理由：若 $L(T)=L(0)$，则在 $[0,T]$ 上 $v\equiv0$、$\nabla_qE\equiv0$、$\mathrm{grad}_UE\equiv0$，于是 $\dot v\equiv0$，进而 $\nabla_\phi E\equiv0$，解是平衡点。
(b) 平衡点集 $\mathcal E=\{v=0,\nabla_\phi E=\nabla_qE=\mathrm{grad}_UE=0\}$ 与 $M,\Gamma,G,\eta$ 无关。
(c) 若轨道预紧，则 $\omega$-极限集包含于 $\mathcal E$。预紧性的充分条件：$E$ 在每个头上关于 $\phi$ 强制（例如所有头 $\alpha_a>0$ 或 $\lambda_a>0$），$U$ 位于紧群上，且门力在亚水平集上有恢复性。
对 KL 门 $\nabla_qE=\sigma'(q)[\tfrac12c^2\Delta w\,\|r_e\|^2+\mu_w(q-\mathrm{logit}\,p_0)]$，只要应变残差有界，方括号对 $q$ 线性递增，于是 $q$ 被限制在紧区间内。
注意 $E$ 关于 $q$ 并不强制（KL 先验有界），所以这一点必须靠门力的恢复性单独论证。还要注意，$L$ 只给出 $\dot L\le0$，而不是在所有非平衡点上 $\dot L<0$，因为集合 $\{v=0\}$ 上存在非平衡点，所以这里必须用 LaSalle 不变原理，而不是严格 Lyapunov 论证。
v2.0 中链规则以外的头若 $\alpha_a=0$，强制性可能失效（outline silent）。

**证明.** (a)(b) 见陈述。(c) $L$ 沿轨道单调且下有界，$\omega$-极限集非空、紧、不变，且其上 $\dot L\equiv0$；由 (a) 的论证，$\{\dot L=0\}$ 中的最大不变集就是 $\mathcal E$。∎
注：收敛到**单点**还需要 Łojasiewicz 型论证（$E$ 实解析；关于带解析非线性的二阶梯度型系统可参考 Haraux–Jendoubi 1998（文献待核））。该论证对含陀螺项与 $(q,U)$ 梯度流的混合系统是否适用，本章没有核验，因此不作断言。

**定理 7.13（平衡点线性化：虚轴上无非零特征值）.** 【已证明】 在 H1–H5 且 $E\in C^2$ 下，设 $x^*\in\mathcal E$，以指数坐标 $U=U^*\exp(\hat\xi)$ 线性化得 Jacobi 矩阵 $A$，并令 $S=\nabla^2L(x^*)$。则
$$A^TS+SA=-2C^TC,\qquad C^TC=\mathrm{diag}(0,\Gamma,0,0)+\eta_qS_q^TS_q+\tfrac{\eta_U}{2}S_\xi^TS_\xi ,$$
其中 $S_q,S_\xi$ 为 $S$ 的对应行块。并且 $A$ 没有形如 $i\omega$（$\omega\in\mathbb R\setminus\{0\}$）的特征值；这一点对极小点与鞍点都成立，不需要 $S\succeq0$。
因此，在任何满足 H1–H5 的光滑参数族（$M,\Gamma,\kappa,\Omega,\eta$ 及能量参数）中，平衡点都不可能发生 Hopf 分岔。零特征值（规范轨道、环面上的平坦模）可以存在，相应的分岔只能是零特征值型（稳态）分岔；再由推论 7.12(a)，任何参数下都不存在周期轨道，所以由全局分岔产生的周期轨道也被排除。

**证明.** 恒等式是定理 7.11 的二阶展开。由于 $x^*$ 处 $\Omega=0$，$\xi$ 方向的 $\mathrm{dexp}$ 修正只在二阶出现；$\xi$ 坐标中 $\partial E/\partial\xi=2\,\mathrm{vee}(\Omega)$，于是 $\dot\xi=-\eta_U\mathrm{vee}(\Omega)=-\tfrac{\eta_U}2\partial E/\partial\xi$，由此得到系数 $\eta_U/2$。
设 $Aw=i\omega w$，$\omega\neq0$，则 $w^*(A^TS+SA)w=(-i\omega+i\omega)w^*Sw=0$，从而 $Cw=0$，即 $\delta v=0$、$S_qw=0$、$S_\xi w=0$。
由 $A$ 的各行：$i\omega\delta\phi=\delta v=0$；$i\omega\delta q=-\eta_qS_qw=0$；$i\omega\delta\xi=-\tfrac{\eta_U}2S_\xi w=0$。
所以 $w=0$，矛盾。∎
若只假设 $\Gamma\succeq0$，上面的论证仍然成立，只要不存在满足 $Aw=i\omega w$、$Cw=0$ 的非零 $w$（Hautus 型可观测条件）；这需要对具体的 $\Gamma$ 另行验证。

**数值核验**（`scripts/T7/t7_toy.py`、`scripts/T7/t7_dissipation.py`、`scripts/T7/t7_ref_dynamics.py` R6；$4\times4$ 周期格点，`comp`+`mem`，$d=3$，含门、Wilson 项、$\Psi_R$ 应变、$\ell_4$ 晶体势与陀螺项，416 维）。
梯度方向导数与有限差分的相对误差为 $3.2\times10^{-10}$；$\|G+G^T\|_{\max}=0$。陀螺尺度 $s\in\{0,1,10,100\}$ 下，$dL/dt$ 的有限差分值与公式的最大相对误差为 $5.8\times10^{-11}$。
平衡点经 Newton 精修后 $|\nabla E|=1.1\times10^{-15}$，且对 $s=0,1,100$ 向量场都为 $8.3\times10^{-16}$。Lyapunov 恒等式的相对残差为 $1.4\times10^{-11}$。
R6 把陀螺矩阵精确写入 $A(s)=A_0+sA_1$（与有限差分 Jacobi 矩阵相差 $6.1\times10^{-11}$），并在 $\ker S$ 的商空间上求谱（$\ker S=\ker A$）。
极小点处 $\dim\ker S=51$，截断两侧的 $|\mu|$ 为 $8.3\times10^{-11}$ 与 $7.5\times10^{-2}$，商空间维数 365。这一计数与"规范轨道 47 + 环面平坦模 2 + `mem` 真空方向 2"吻合（逐项分解未单独证明）。
对 $s\in\{0,1,3,10,30,100,300,1000\}$，商空间特征值全部 $\mathrm{Re}\,\lambda<0$；最大实部依次为 $-3.75\times10^{-2}$、$-1.11\times10^{-2}$、$-1.58\times10^{-3}$、$-1.47\times10^{-4}$、$-1.64\times10^{-5}$、$-1.48\times10^{-6}$、$-1.64\times10^{-7}$、$-1.48\times10^{-8}$。对每个特征对，$\mathrm{Re}\,\lambda$ 与 Lyapunov 商 $-\|Cw\|^2/(w^*Sw)$ 相差 $\le3.8\times10^{-13}$，且没有 $Cw=0$ 的特征向量。
`scripts/T7/t7_dissipation.py` D3 在 $s=100$ 时报告"零特征值 53 个"，这是以 $10^{-6}|\lambda|_{\max}$ 为阈值造成的分类假象；商空间计算表明零特征值恰为 51 个。
鞍点 $(\phi,q,U)=(0,0,I)$：$\dim\ker S=51$；对每个 $s$ 都恰有 6 个不稳定特征值，非零特征值的 $\min|\mathrm{Re}|$ 从 $3.75\times10^{-2}$（$s=0$）降到 $7.4\times10^{-7}$（$s=100$）与 $8.3\times10^{-8}$（$s=300$），均大于 0。$s=1000$ 时为 $7.4\times10^{-9}$，但该处 Lyapunov 商的偏差已达 $7\times10^{-10}$，分辨率只是勉强够用。
**慢模衰减**：极小点处 $-\max\mathrm{Re}\,\lambda$ 对 $s$ 的双对数斜率在 $s=30\to300$ 与 $s=100\to1000$ 上都是 $2.000$。二自由度各向同性例子 $\ddot z+(\gamma+is)\dot z+kz=0$（$z=x_1+ix_2$）中，慢根满足 $\mathrm{Re}\,\lambda_{\mathrm{slow}}=-\tfrac{k\gamma}{\gamma^2+s^2}(1+O(k/s^2))$；$k=1$、$\gamma=0.3$ 时 $\mathrm{Re}\,\lambda\cdot(\gamma^2+s^2)/(k\gamma)$ 在 $s=10,100,1000$ 上为 $-0.971,-0.9997,-0.999997$。
所以强陀螺项虽不产生 Hopf 分岔，却可以使弛豫按 $s^{-2}$ 变慢：上面的例子与玩具模型都表现出这一点，但一般情形下的 $s^{-2}$ 律没有证明。这可以作为 v2.0 §3.2"$\mathrm{Pe}_{\mathrm{gyro}}\lesssim1$"设计条件的一个定量理由。

**对 v2.0 的修改建议.** v2.0 §3.2 的"反对称 $G(U)^T=-G(U)$ 严格不做功且静态平衡点绝对无 Hopf 分岔"改为："在 H1–H5（常质量、$\Gamma\succ0$、$\eta_q,\eta_U>0$、$\kappa_{ji}=-\kappa_{ij}$、$U_{ji}=U_{ij}^T$、$J\equiv0$、无离散事件）下，$L$ 沿轨道单调不增，系统无非常值周期轨道，任意平衡点（含鞍点）的线性化在虚轴上没有非零特征值，因而不发生 Hopf 分岔；预紧轨道的 $\omega$-极限集包含于平衡点集（LaSalle）。
强陀螺耦合下慢模的衰减率可随陀螺强度按 $s^{-2}$ 减小。"

**命题 7.14（$J\neq0$ 时的失效与保留）.** 【已证明】 (a) $J$ 为常数时，$L_J:=L-J^T\phi$ 仍满足定理 7.11，推论 7.12 与定理 7.13 对 $E-J^T\phi$ 成立，即恒定驱动只是倾斜了势能。
(b) $J=J(t)$ 时，$\dot L=-v^T\Gamma v-\eta_q\|\nabla_qE\|^2-\eta_U\|\mathrm{grad}_UE\|^2+v^TJ$，于是有耗散不等式 $L(t)-L(0)\le\tfrac14\int_0^tJ^T\Gamma^{-1}J\,ds$（由 $-v^T\Gamma v+v^TJ\le\tfrac14J^T\Gamma^{-1}J$ 得到）。
此时 $L$ 不再单调，周期驱动下可以出现被驱动的周期响应；系统非自治，"无 Hopf"这一陈述不再有意义。
(c) 状态反馈 $J=K(x)$（门控 WRITE、回声、锁存）一般破坏耗散性，可以产生 Hopf 型穿越与极限环。例：单自由度 $M\ddot x+\gamma\dot x+kx=J$，取 $J=\kappa\dot x$，则在 $\kappa=\gamma$ 处一对特征值 $\pm i\sqrt{k/M}$ 横截穿越虚轴（$d\,\mathrm{Re}\,\lambda/d\kappa=1/(2M)>0$）；取 $J=(\kappa-\beta x^2)\dot x$（$\kappa>\gamma$，$\beta>0$）得到 van der Pol 型方程，由 Liénard 定理它有唯一的吸引极限环。
(d) WRITE 的离散跳变 $U\mapsto UR$ 使 $L$ 跳变 $\Delta E_{\mathrm{write}}$，可正可负，因此一般只有 $L(t)\le L(0)+\sum_k\Delta E_{\mathrm{write},k}^++\tfrac14\int J^T\Gamma^{-1}J$。
所以，在 H1–H5 下不存在周期轨道；v2.0 §8 的"持续 FDM 极限环"必须来自 H5 之外的机制，即 (b)、(c) 或 (d)。

**证明.** (a) $\frac{d}{dt}(-J^T\phi)=-J^Tv$ 正好抵消新增的功率项 $v^TJ$；强制性在加上线性项后保持（$E$ 至少二次增长时）。(b) 对 $v$ 配方即得。
(c) 线性情形的特征方程为 $M\lambda^2+(\gamma-\kappa)\lambda+k=0$；van der Pol 情形写成 Liénard 形式 $\ddot x+f(x)\dot x+g(x)=0$，$f(x)=(\gamma-\kappa+\beta x^2)/M$ 为偶函数，$F(x)=\int_0^xf$ 只有一个正零点且此后单调趋于无穷，$g(x)=kx/M$ 为奇函数且 $xg(x)>0$，满足 Liénard 定理的条件。
(d) 跳变前后分别应用 (b)，再把跳变量逐项累加。∎

**数值核验**（`scripts/T7/t7_dissipation.py` D4，冻结 $q,U$，RK4，$h=0.01$）。恒定 $J$（$|J|=4.589$）：$L_J$ 每步的最大变化为 $-2.29\times10^{-4}$，即每一步都在下降；而 $L$ 本身在 6000 步中上升了 2188 次，最大升幅 $3.84\times10^{-2}$。
周期 $J=0.05J_0\cos1.3t$：频闪距离在第 10、60、119 个周期为 $1.24$、$4.7\times10^{-2}$、$5.0\times10^{-3}$，收敛到周期轨道，最后一个周期内 $L\in[3.5398,3.5479]$。
幅度取 $1.0J_0$ 时，120 个周期内未见收敛（$2.56\to1.16$）。局部反馈 $J=kv$：施加在一个 comp 站点时，$k_c=1.1191$，穿越特征值为 $\pm4.3685i$；施加在一个 mem 站点时，$k_c=0.9929$，穿越特征值为 $\pm2.0458i$。
这两例都是复共轭对穿越虚轴（只检验了特征值条件）。若对全部速度分量施加反馈，则在 $k=\min\Gamma=0.2$ 处以近零频率退化穿越。

**对 v2.0 的修改建议.** v2.0 §3.2 的耗散式只写了 $J=0$ 的情形。建议补一句："$J\neq0$ 时 $L$ 满足耗散不等式 $L(t)\le L(0)+\tfrac14\int J^T\Gamma^{-1}J$；恒定 $J$ 等价于势能倾斜；状态反馈与 WRITE 跳变不在本定理覆盖范围内。§8 的持续极限环属于 $J\neq0$ 的工作区。"

---

### 7.3 离散时间更新映射：任意步长下 $L_{n+1}\le L_n$（E25）

(E25) 指出 v1.1 Def 5.1 没有给出更新映射：没有积分器、步长、数制，也没有舍入规则；v2.0 §3.2 同样只写了连续时间方程。本节构造一个确定性映射，使 $L_{n+1}\le L_n$ 对任意步长 $h>0$ 成立，给出它的精度阶，同时给出一个更便宜但步长受限的显式单调格式。

**定义 7.15（DG-Lie 步 $\Phi_h$）.** 给定 $x_n=(\phi,v,q,U)$、步长 $h>0$、参数 $\theta\in(0,1)$、$c\in(0,\tfrac12)$、最大减半次数 $k_{\max}$、最大递归深度 $D_{\max}$，以及收缩映射 $\mathcal R\in\{\exp,\ \mathrm{Cayley},\ T_2+\mathrm{NS}\ \text{加正交门}\}$，一步分两段。
1. **C 段（门与联络）**：令 $g_q=\nabla_qE$，$\Omega=\mathrm{skew}(U^T\nabla_UE)$。对 $\tau=h,h/2,\dots,h2^{-k_{\max}}$ 依次取候选 $q'=q-\tau\eta_qg_q$、$U'=\mathcal R(U,-\tau\eta_U\Omega)$。
接受第一个满足 Armijo 条件 $E(\phi,q',U')\le E(\phi,q,U)-c\tau(\eta_q\|g_q\|^2+\eta_U\|\Omega\|_F^2)$ 的候选；对 $T_2+\mathrm{NS}$ 还要求正交门 $\max_e\|U_e'^TU_e'-I\|\le\delta_{\mathrm{gate}}$。
若始终不满足，则取恒等步。（参考实现取 $\eta_q=\eta_U=:\eta$，其初始试探步长参数 `tau0` 取 $\eta h$，即上式中 $\tau=h$ 的情形。）
2. **M 段（力学部分，$q',U'$ 冻结）**：采用 Gonzalez（1996）离散梯度
$$\bar\nabla E(x,x')=\nabla E(\bar x)+\frac{E(x')-E(x)-\nabla E(\bar x)\cdot\Delta}{\|\Delta\|^2}\Delta ,\qquad \bar x=\tfrac{x+x'}2,\ \Delta=x'-x,$$
其残差为 $r(\bar v):=\tfrac2hM(\bar v-v)+\bar\nabla E(\phi,\phi+h\bar v)+\Gamma\bar v-G(U')\bar v$。
求 $\bar v$ 使 $\|r\|\le\mathrm{tol}$ 且满足**接受判据** $\bar v^Tr\le(1-\theta)\bar v^T\Gamma\bar v$，然后令 $\phi'=\phi+h\bar v$、$v'=2\bar v-v$。陀螺项在 $\bar v$ 处取值，即对陀螺部分使用隐式中点。
若求解器失败或判据不满足，则把本步拆成两个半步递归执行；**递归达到 $D_{\max}$ 仍未接受时，取恒等 M 段 $(\phi',v')=(\phi,v)$**。

**引理 7.16（残差恒等式）.** 【已证明】 固定 $q,U$。对**任意** $\bar v\in\mathbb R^N$，令 $\phi'=\phi+h\bar v$、$v'=2\bar v-v$，则
$$L(\phi',v')-L(\phi,v)=-h\,\bar v^T\Gamma\bar v+h\,\bar v^Tr(\bar v).$$
**证明.** $\tfrac12v'^TMv'-\tfrac12v^TMv=\bar v^TM(v'-v)=2\bar v^TM(\bar v-v)=h\bar v^T[r-\bar\nabla E-\Gamma\bar v+G\bar v]$；又 $E(\phi')-E(\phi)=\bar\nabla E\cdot h\bar v$（离散梯度性质），且 $\bar v^TG\bar v=0$。两式相加即得。∎

**定理 7.17（DG-Lie：任意步长单调且可解）.** 【已证明】 设 H1–H4 成立，$J\equiv0$（常值 $J$ 可并入 $E$），$E\in C^1$ 且下有界，C 段收缩取 $\exp$ 或 Cayley（$T_2+\mathrm{NS}$ 见命题 7.20(c)）。则：
(i) 每一步都有 $L_{n+1}\le L_n-\theta h\,\bar v^T\Gamma\bar v-c\tau(\eta_q\|g_q\|^2+\eta_U\|\Omega\|_F^2)$（取恒等 C 段时最后一项为 0；取恒等 M 段时中间一项为 0；M 段经回退拆分时，中间一项换成各子步 $\theta h_k\bar v_k^T\Gamma\bar v_k$ 之和）。
(ii) 对每个 $h>0$，方程 $r(\bar v)=0$ 都有解，于是接受判据在精确算术下总可以以 $r=0$ 满足。
(iii) 记 $f(\tau)=E(\phi,q-\tau\eta_qg_q,\mathcal R(U,-\tau\eta_U\Omega))$。若 $|f''(t)|\le\ell_C\,(\eta_q^2\|g_q\|^2+\eta_U^2\|\Omega\|_F^2)$（即 $E$ 沿单位速度收缩曲线的二阶导数以 $\ell_C$ 为界），则当 $\tau\le2(1-c)/(\ell_C\max(\eta_q,\eta_U))$ 时 Armijo 条件必然满足，回溯在有限步内终止。
(iv) 配合定义 7.15 的回退规则（含最大深度处的恒等 M 段），$\Phi_h$ 是从状态空间到自身、处处有定义的确定性映射，且 $L$ 单调不增。

**证明.** (i) M 段由引理 7.16 与接受判据得到；C 段不改变 $v$，因而 $K$ 不变，$E$ 按 Armijo 条件下降（$G(U')$ 不出现在 $L$ 中）；恒等步不改变 $L$。
(ii) 令 $\Phi(u):=2M(u-v)+h\bar\nabla E(\phi,\phi+hu)+h\Gamma u-hG(U')u$，它等于 $h\,r(u)$。
于是 $\langle\Phi(u),u\rangle=2u^TMu-2v^TMu+[E(\phi+hu)-E(\phi)]+hu^T\Gamma u\ge2\mu_{\min}\|u\|^2-2\|Mv\|\|u\|+(\inf E-E(\phi))$，当 $\|u\|=\rho$ 充分大时为正。
对 $E\in C^1$，由中值定理，修正项的模不超过 $\sup_{t\in[0,1]}\|\nabla E(x+t\Delta)-\nabla E(\bar x)\|=o(1)$，所以 $\bar\nabla E$ 连续（$\Delta=0$ 处取 $\nabla E(x)$）。
锐角引理：若 $\Phi$ 连续且在球面 $\|u\|=\rho$ 上 $\langle\Phi(u),u\rangle>0$，则 $\Phi$ 在球内有零点。证明：否则 $F(u):=-\rho\,\Phi(u)/\|\Phi(u)\|$ 把闭球连续地映入自身，由 Brouwer 定理有不动点 $u^*$，它满足 $\|u^*\|=\rho$ 且 $\langle\Phi(u^*),u^*\rangle=-\rho\|\Phi(u^*)\|<0$，矛盾。
(iii) $f'(0)=-(\eta_q\|g_q\|^2+\eta_U\|\Omega\|_F^2)=:-\mathcal D$（$\exp$ 与 Cayley 在 0 处的微分都是 $A\mapsto UA$），而 $\eta_q^2\|g_q\|^2+\eta_U^2\|\Omega\|^2\le\max(\eta_q,\eta_U)\mathcal D$，于是 $f(\tau)\le f(0)-\tau\mathcal D+\tfrac12\ell_C\max(\eta_q,\eta_U)\tau^2\mathcal D\le f(0)-c\tau\mathcal D$。
(iv) 由 (i)–(iii) 与回退规则直接得到。∎
若 $\nabla E$ 局部 Lipschitz，则 $h$ 小时 $r(\bar v)=0$ 的解唯一（压缩映射）；$h$ 大时解可能不唯一，此时以固定初值 $\bar v^0=v$ 与固定迭代顺序使映射确定。浮点实现中，最大深度处的恒等规则不可省略：在平衡点附近 $\bar v^T\Gamma\bar v$ 落到求解容差以下，接受判据可能在所有深度都不满足（见下文 R9）。参考实现 `scripts/T7/t7_integrators.py` 中的 `m_step_dg` 现已按此规则返回恒等 M 段，复核前的版本在这里抛出异常。

**命题 7.18（复合方式的精度阶）.** 【已证明】 设 $E\in C^3$，$M_h$ 为精确求解的 M 段，$C_\tau$ 为一次显式黎曼梯度步 $(q,U)\mapsto(q-\tau\eta_qg_q,\,U\exp(-\tau\eta_U\Omega))$（即 Armijo 首次试探被接受的情形），$C^*_\tau$ 为其伴随，即隐式步 $q'=q-\tau\eta_qg_q(q',U')$、$U'=U\exp(-\tau\eta_U\Omega(q',U'))$。则：
(a) $M_h$ 是对称的二阶方法。
(b) Lie 复合 $M_h\circ C_h$ 是一阶的；对称复合 $C_{h/2}\circ M_h\circ C_{h/2}$ 一般也只有一阶。
(c) $C^*_{h/2}\circ M_h\circ C_{h/2}$ 是对称的相容方法，因而是二阶的。
所以，C 段为显式（Armijo）步时，DG-Lie 的整体精度是一阶；要得到二阶，必须把其中一个 C 半步换成它的伴随。

**证明.** (a) 交换 $(x,x')$ 并把 $h$ 换成 $-h$ 后，M 段的方程不变，因为 Gonzalez 离散梯度关于两个自变量对称，阻尼与陀螺项都在中点速度 $\bar v$ 处取值；又 $\bar\nabla E(x,x')=\nabla E(\bar x)+O(\|\Delta\|^2)$，所以 $M_h$ 是隐式中点法的 $O(h^3)$ 局部扰动，为二阶。
(b) 反例：$E=E_1(\phi)+\tfrac a2\|q\|^2$（$a>0$）时 $q$ 分量与 $(\phi,v)$ 解耦，Lie 复合在 $q$ 上就是显式 Euler 法，对称复合在 $q$ 上是每步两次 $h/2$ 的显式 Euler，$(1-\eta_qah/2)^2-e^{-\eta_qah}=-\tfrac14\eta_q^2a^2h^2+O(h^3)$，局部误差为 $O(h^2)$，两者都只有一阶。
(c) 伴随满足 $(A\circ B)^*=B^*\circ A^*$，于是 $(C^*_{h/2}\circ M_h\circ C_{h/2})^*=C^*_{h/2}\circ M_h^*\circ C_{h/2}=C^*_{h/2}\circ M_h\circ C_{h/2}$；对称的相容方法的阶必为偶数（Hairer–Lubich–Wanner《Geometric Numerical Integration》第 II.3 节），故至少为二阶。∎
$C^*$ 的单调性：当近端问题 $\min E+\|\cdot-q\|^2/(2\tau\eta_q)$ 强凸（$\tau$ 小）时，隐式步即其唯一极小点，于是 $E$ 不增；大步长时这一点没有保证。实用做法是加守卫：若 $C^*$ 使 $L$ 上升，则退回显式 Armijo 步。这样按构造单调，但守卫触发的步只有一阶。

**数值核验**（`scripts/T7/t7_integrators.py`、`scripts/T7/t7_ref_dynamics.py` R8、R9；与 7.2 节为同一 416 维玩具模型，$L_0=296.81$，$T=30$）。
引理 7.16 对随机 $\bar v$、$h\in\{0.01,\dots,10\}$ 的相对失配为 $1.4\times10^{-16}$。DG-Lie(exp) 在 $h=0.05,0.25,1,4$ 下 $L$ 上升次数均为 **0**，不设容差的原始计数也是 0。下文其余格式的上升次数以相对 $10^{-12}$ 为阈值（I1c 的对抗例以 $10^{-13}$ 为阈值）。
每步代价依次为：梯度 $13.1/58.7/207.5/779.4$ 次；有限差分 Hessian $0/0.04/1.9/7.1$ 次；$h=4$ 时发生 13 次半步回退。
大步长（R9，三个随机初态，各 3 步）：$h=2,8,32$ 时 $L$ 上升 0 次，半步回退分别为 0、9–10、35–38 次，没有触发恒等回退，每步耗时约 0.05、0.2、0.8 s；$L$ 例如从 $108.61$ 降到 $57.37$、$51.28$、$20.06$。
平衡点附近（R9，各 5 步）：扰动 $10^{-3},10^{-6},10^{-9}$ 时 $h=0.25,1,4$ 都正常；扰动 $10^{-12}$、$h=4$ 时，有 4 个最深子步的接受判据在 6 层递归内始终不满足（$\|\bar v\|$ 已低于求解容差），按定义 7.15 取恒等 M 段，$L$ 没有上升。复核前的参考实现在这里抛出异常，可见定义 7.15 中"最大深度处取恒等 M 段"一条是必需的。
精度阶（R8，C 段为一次显式步，$h=0.04/2^k$，$T=0.4$，逐次差分）：Lie 复合的观测阶为 $1.25,1.08,1.02,1.01,1.00$；对称复合为 $1.96,1.88,1.67,1.35,1.13$（前渐近段像二阶，随 $h$ 减小趋向一阶）；伴随对称复合 $C^*_{h/2}M_hC_{h/2}$ 为 $1.99,2.00,2.00,2.00,2.00$；单独的 M 段为 $2.00$。各情形 $L$ 都没有上升。

**定理 7.19（显式 RDKD 的单调步长界）.** 【已证明】 设 H1–H4 成立且 $J\equiv0$，并设 $M_i=m_iI$（每个站点为标量质量）、每个 $U_e$ 正交。一步依次为：
R，即按边拆分的陀螺旋转，每个因子取精确解：对 $\tilde v=M^{1/2}v$、$\omega_e=\kappa_e/\sqrt{m_im_j}$，$(\tilde v_i,\tilde v_j)\mapsto(\cos\omega_et\,\tilde v_i+\sin\omega_et\,U_e\tilde v_j,\ \cos\omega_et\,\tilde v_j-\sin\omega_et\,U_e^T\tilde v_i)$，站点项取 $\exp(t\Omega_i/m_i)$，每个因子都保持 $K$。
D，即精确阻尼 $v\leftarrow e^{-hM^{-1}\Gamma}v$。K，即冲量 $v\leftarrow v-hM^{-1}\nabla_\phi E$。D，即漂移 $\phi\leftarrow\phi+hv$。最后执行 C 段。
记 $\nu_{\min}=\lambda_{\min}(M^{-1/2}\Gamma M^{-1/2})$。固定 $h_0>0$，设亚水平集 $\{E\le L_0\}$ 有界，记 $\ell_M$ 为 $M^{-1/2}\nabla_\phi E(M^{-1/2}\cdot)$ 在一个包含所有可能线段 $[\phi_n,\phi_{n+1}]$（$h\le h_0$）的凸集上的 Lipschitz 常数（对所有可达的 $(q,U)$ 一致）。若
$$h\le h^*:=\min\big(h_0,\ \nu_{\min}/\ell_M,\ 1/\sqrt{2\ell_M}\big),$$
则 $L_{n+1}\le L_n$。这是充分条件，不是必要条件。

**证明.** 在质量归一变量下 $K=\tfrac12\|\tilde v\|^2$。R 步保持 $K$（$U_e$ 正交、$M_i=m_iI$ 保证每个边因子是 $(\tilde v_i,\tilde v_j)$ 平面上的旋转）；D 步后 $K_d\le e^{-2h\nu}K$。记 $\tilde g=M^{-1/2}\nabla E$，$\tilde v^+=\tilde v_d-h\tilde g$。
则 $\Delta K=-h\tilde v_d\cdot\tilde g+\tfrac{h^2}2\|\tilde g\|^2$，$\Delta E\le h\tilde g\cdot\tilde v^+ +\tfrac{\ell_M}2h^2\|\tilde v^+\|^2$。
两者相加，并用 $\|\tilde v^+\|^2\le2\|\tilde v_d\|^2+2h^2\|\tilde g\|^2$，得 $\Delta K+\Delta E\le-\tfrac{h^2}2(1-2\ell_Mh^2)\|\tilde g\|^2+\ell_Mh^2\|\tilde v_d\|^2$。
另一方面，阻尼已移除 $K-K_d\ge(e^{2h\nu}-1)K_d\ge h\nu\|\tilde v_d\|^2$。合计 $L_{n+1}-L_n\le-h(\nu-\ell_Mh)\|\tilde v_d\|^2-\tfrac{h^2}{2}(1-2\ell_Mh^2)\|\tilde g\|^2\le0$；C 段由 Armijo 保证非增。
对 $n$ 归纳，迭代始终停留在亚水平集内，速度与梯度有界，所以只需上述局部 Lipschitz 常数。∎

**数值核验**（`scripts/T7/t7_integrators.py`、`scripts/T7/t7_ref_dynamics.py` R10、`scripts/T7/t7_ref_rdkd_scan.py`）。玩具模型：沿 DG 轨道采样得 $\ell_M=35.28$、$\nu_{\min}=0.1$，从而 $h^*=0.00283$（$\ell_M$ 为采样值，不是严格上界）；在 $h^*,4h^*,16h^*$ 下上升 0 次，在 $64h^*$ 下上升 1 次（相对升幅 $3.9\times10^{-2}$）。只看力学部分时，RDKD 在 $h=0.1$ 上升 1/300 次，$h=0.2$ 上升 37/84 次。
二次能量的对抗检验（$\ell_M$ 精确）：800 个随机实例（$n=1,\dots,6$，$K$ 正定且条件数 $\le10^4$，$m\in[0.1,10]$，$\Gamma$ 正定，陀螺尺度 $10^{-2}$–$10^{2}$），对全部状态取最坏的一步增长率 $\rho(h)=\lambda_{\max}(Q^{-1/2}\Phi^TQ\Phi Q^{-1/2})$，$Q=\mathrm{diag}(K,M)$。
在 $h\in\{0.05,0.25,0.5,0.75,1\}\cdot h^*$ 这五个点上，双精度计算的 $\rho-1$ 最大为 $+1.6\times10^{-12}$（舍入）；对 96 个出现正值的实例用 50 位精度重算，最大为 $-1.6\times10^{-17}$。`scripts/T7/t7_ref_rdkd_scan.py` 补查了整个区间：600 个新实例在 $(0,h^*]$ 的 64 点网格上，双精度最大为 $+1.1\times10^{-12}$；123 个出现正值的实例在各自的最大点用 40 位精度重算，最大为 $-2.3\times10^{-18}$。Nelder–Mead 对抗最大化（$n=1,2$，含陀螺，各 24 个起点）在 $h=h^*$ 处得到的最大值用 40 位重算为 $-4.9\times10^{-16}$ 与 $-1.2\times10^{-18}$，而且只在 $h^*\sqrt{\ell_M}\to0$ 的退化参数处才逼近 0。没有发现违反定理的情形。
首次越界的 $h_{\mathrm{crit}}/h^*$ 最小为 $1.02$（网格分辨率），中位数 $9.4$，最大 $1614$：最坏情形下 $h^*$ 近乎紧，典型情形则偏保守。单自由度网格（$k\in[10^{-2},10^2]$、$\gamma\in[10^{-3},10^2]$）上 $h_{\mathrm{crit}}/h^*\ge1.195$。
定理假设力严格是 $E$ 的梯度。若浮点实现中的力只近似是梯度（例如 $K$ 的存储不严格对称），单调性只在相应的误差量级内成立；这也是下文"计算 $L$ 并拒绝上升步"这一守卫的理由。

**命题 7.20（与 v1.1 Thm 6.8 及 v2.0 $T_2+\mathrm{NS}$ 的关系）.** 【已证明】 (a) v1.1 Thm 6.8 的 Strang 格式 $C_{h/2}O_{h/2}R_{G(h/2)}B_{h/2}D_hB_{h/2}R_{G(h/2)}O_{h/2}C_{h/2}$（审稿意见记为第 (4) 项，阅读笔记中记为 Part 3）：力学部分 $O R B D B R O$ 是对称的二阶格式，Cayley 子步精确保持 $K$。
v1.1 没有定义 C 子步（outline silent）；若取显式梯度步，则由命题 7.18(b)，整体对 $(q,U)$ 只有一阶。
该格式**不单调**：取单自由度 $k=m=1$、阻尼 $\gamma$、状态 $(x,v)=(0,1)$（$L=\tfrac12$），一步后 $L'=\tfrac12[h^2e^{-\gamma h}+(1-\tfrac{h^2}2)^2e^{-2\gamma h}]$；$h=1$、$\gamma=0.1$ 时 $L'=0.55476>\tfrac12$，而 $h=1$ 在 Verlet 稳定域 $h\omega<2$ 之内。粗略地说，$\gamma\lesssim h^3/8$ 时该状态的 $L$ 上升。Strang 格式还有稳定性步长上限 $h\omega<2$，而 DG-Lie 没有。
(b) 全局 Cayley 子步 $R_G$ 每次需要求解一次稀疏非对称方程 $(I-\tfrac s2\tilde G)x=y$，每步两次。把它换成定理 7.19 的按边闭式旋转，并采用对称扫描（正序 $s/2$ 再逆序 $s/2$），得到完全显式的格式（下称 STR-X）。扫描是精确子流的对称复合，因此 STR-X 的力学部分仍是对称二阶格式，并且精确保持 $K$。
(c) 在 C 段中把 $T_2+\mathrm{NS}$（v2.0 §4.2）用作收缩时，由于 $T_2(A)^TT_2(A)-I=\tfrac14A^4\succeq0$，它只是近似收缩。Armijo 只保证环境延拓（ambient extension）上的 $L$ 单调。
设正交门以 $\max_e\|U_e^TU_e-I\|_F\le\delta_{\mathrm{gate}}$ 表述，并记 $C_E:=\sum_e\sup\|\nabla_{U_e}E\|_F$（在可达集合上）。由于极分解因子 $Q_e$ 满足 $\|U_e-Q_e\|_F\le\|U_e^TU_e-I\|_F$，投影到 $\mathrm{SO}(d)$ 上的 $L$ 对所有 $n$ 满足 $L_{\mathrm{polar}}(n)\le L_{\mathrm{amb}}(n)+C_E\delta_{\mathrm{gate}}\le L_{\mathrm{polar}}(0)+2C_E\delta_{\mathrm{gate}}$，误差不随步数累积。
若要求投影后的 $L$ 逐步单调，只需把 Armijo 阈值再扣除 $2C_E\delta_{\mathrm{gate}}$，否则取恒等步。不加门时，大步长会把迭代推离流形很远。

**证明.** (a) 对称性：各子步都是精确子流或对称格式，并按回文顺序排列。阶：对称相容方法的阶为偶数。$L'$ 的表达式由逐个子步直接计算得到：$O$ 把 $v$ 乘以 $e^{-\gamma h/2}$，$BDB$ 把 $(0,u)$ 映为 $(hu,(1-\tfrac{h^2}2)u)$。
(b) 每个边因子是精确旋转，正序与逆序扫描互为伴随，复合是对称的。(c) $\|U-Q\|_F=\|(U^TU)^{1/2}-I\|_F$，而对 $x\ge-1$ 有 $|\sqrt{1+x}-1|\le|x|$；再用 $|E(Q)-E(U)|\le C_E\max_e\|U_e-Q_e\|_F$ 与环境 $L$ 的单调性即可。∎

**数值核验**（`scripts/T7/t7_integrators.py`、`scripts/T7/t7_ref_dynamics.py` R10）。$T_2+\mathrm{NS}$ 不加门、$\tau=0.5$（$h=1$）时，最大正交缺陷达 $0.81$（$m=1$）和 $0.65$（$m=2$）；加门 $10^{-10}$ 后缺陷 $\le9.7\times10^{-11}$，环境 $L$ 与投影 $L$ 的上升次数都是 0。
完整系统上，Strang（STR-C 与 STR-X）在 $h\le0.4$ 时未出现上升，$h=0.8$ 时发散（$L\to3.5\times10^{13}$）。
**对抗反例**（冻结 $q,U$，关闭陀螺项，起点为最硬模态，$v=0$）：STR-C 与 STR-X 在 $h=0.2$ 时 100 步中上升 10 次，最大升幅 $+9.2\times10^{-6}$；DG 在 $h=0.05,0.1,0.2$ 下均为 0 次。
单自由度闭式反例（R10）：$(h,\gamma)=(1,0.1)$、$(0.5,0.01)$、$(0.2,10^{-3})$ 时 $L'-L=+5.48\times10^{-2}$、$+3.38\times10^{-3}$、$+3.96\times10^{-6}$；$(0.2,2\times10^{-3})$ 时为 $-1.92\times10^{-4}$。
能量误差阶（$\Gamma=0$，$T=1$，$h=0.02/0.01/0.005$）：DG $\le1.7\times10^{-10}$（求解容差量级）；STR-C 与 STR-X 都是 $2.13\times10^{-2}/5.32\times10^{-3}/1.33\times10^{-3}$（三位有效数字一致），阶 $2.00$；Lie-RKD 为 $0.70/0.36/0.18$，阶 $0.96$–$0.98$。
单位时间梯度代价：DG($h=0.25$) 约 235；RDKD($h^*$) 约 707；Strang($h=0.4$) 约 10，STR-C 另加每单位时间 5 次求解。

**对 v2.0 的修改建议.** 在 v2.0 §3.2 末尾增补："离散时间实现取 DG-Lie 映射 $\Phi_h$（Gonzalez 离散梯度 + 陀螺隐式中点 + Armijo 联络步 + 有界深度回退，最大深度处取恒等步），对任意 $h>0$ 有 $L_{n+1}\le L_n$；C 段为显式步时整体为一阶，用 $C^*_{h/2}M_hC_{h/2}$ 可得二阶。
显式 RDKD（每个站点为标量质量 $M_i=m_iI$，联络正交）在 $h\le\min(h_0,\nu_{\min}/\ell_M,1/\sqrt{2\ell_M})$ 时保证单调（充分条件；$\ell_M$ 为亚水平集上质量归一化梯度的 Lipschitz 常数）。Strang/Cayley 分裂的力学部分是二阶的，但不保证单调。$T_2+\mathrm{NS}$ 用作联络步收缩时必须配正交门。"
针对 (E25)，v1.1 Def 5.1 的转移函数应定义为 $\mathrm{round}_b\circ\Phi_h$ 加单调守卫：若计算得到的 $L_{n+1}>L_n$，则拒绝该步并取恒等步。这样，计算得到的 $L$ 序列在任意数制下按构造单调。
另外须注意步长与层标度的关系：在 v2.0 §2.2 的标度律 $m(z)=4^z\tau_0^2e^{2\alpha_\tau z}$、$\gamma(z)=4^z\gamma_0e^{-\alpha_\gamma z}$ 下，$\tilde\gamma(z)=(\gamma_0/\tau_0^2)e^{-(\alpha_\gamma+2\alpha_\tau)z}$，故 $\nu_{\min}=\min_z\tilde\gamma(z)=(\gamma_0/\tau_0^2)\min\big(1,L^{-(\alpha_\gamma+2\alpha_\tau)/\ln2}\big)$；$\alpha_\gamma+2\alpha_\tau>0$ 时它就是顶层的 $\tilde\gamma(p)$。若 $\alpha_\tau\ge0$，质量归一化刚度不随层数增大，$\ell_M$ 由底层决定、为 $\Theta(1)$（这是量级估计，未作证明）。
因此快头（均质 $\tilde\gamma$，即 $\alpha_\gamma+2\alpha_\tau=0$）的显式步长与 $L$ 无关；慢头若采用随 $z$ 递减的分层 $\tilde\gamma(z)$（$\alpha_\gamma+2\alpha_\tau>0$），显式 RDKD 的保证步长按 $L^{-(\alpha_\gamma+2\alpha_\tau)/\ln2}$ 缩小（若 $\gamma$ 与层无关而 $m(z)\propto4^z$，则 $\nu_{\min}=\Theta(1/N)$）。DG-Lie 不受这一限制。数制所需的指数位宽（E25 的另一半）不在本章处理范围内；M0 再生部分的确定性舍入更新映射见第 5 章定义 5.3。

---

### 7.4 6A 保场交接与 6B Schur 补定理（v2.0 §6，IF6）

**定义 7.21（持久态、缓存与刷新）.** 持久物理态为 $Z=(\phi_{\mathrm{tot}},v_{\mathrm{tot}})\in\mathbb R^N\times\mathbb R^N$，细层质量 $M_0\succ0$，总能量 $E_{\mathrm{tot}}(Z;U)=\tfrac12v_{\mathrm{tot}}^TM_0v_{\mathrm{tot}}+E(\phi_{\mathrm{tot}};U)$。
缓存为 $\mathcal C=(P,c_\phi,c_v,r_\phi,r_v)$，其中 $P\in\mathbb R^{N\times m}$ 任意，可以秩亏，也可以为零。
刷新 $P\to P'$ 时取任意系数映射 $\mathcal A$，令 $c'=\mathcal A(\phi_{\mathrm{tot}})$，并作残差调整 $r':=\phi_{\mathrm{tot}}-P'c'$（$v$ 同理）。
6A-Orth 取 $\mathcal A=P'^{+,(M_0)}:=(M_0^{1/2}P')^+M_0^{1/2}$。v2.0 没有定义 6A-Reset（outline silent）；本章取 $\mathcal A=0$ 的读法（定义 7.7 (D6)），而下面的定理 7.22(i)(ii) 对任意 $\mathcal A$ 成立，所以结论与读法无关。

**定理 7.22（6A 交接恒等式）.** 【已证明】 (i) 刷新不改变 $Z$，所以对任意 $P'$（非正交、秩亏、零、病态）与任意 $\mathcal A$，都有 $\Delta\phi_{\mathrm{tot}}=\Delta v_{\mathrm{tot}}=0$。
若物理联络在同一时刻从 $U$ 变为 $U'$，则 $\Delta E_{\mathrm{tot}}=E_{\mathrm{tot}}(Z;U')-E_{\mathrm{tot}}(Z;U)=:\Delta W_{\mathrm{phys}}$，坐标功恒为 0。
(ii) 缓存不变式 $P'c'+r'=\phi_{\mathrm{tot}}$ 在精确算术下严格成立。若不存储总量而由缓存重构，则在浮点下逐分量误差不超过 $u(2|\phi_{\mathrm{tot}}|+|\hat y|)+O(u^2)$。
这里 $u$ 为单位舍入，$\hat y=\mathrm{fl}(P'c')$，且计算 $r'$ 与重构时必须复用同一个 $\hat y$。该界与 $c'$ 及矩阵向量积的精度无关，因为残差调整吸收了它们的全部误差。
(iii) 若 $\mathcal A=P'^{+,(M_0)}$，则对每个 $P'$，$P'c'$ 都是 $\phi_{\mathrm{tot}}$ 在 $\mathrm{range}\,P'$ 上的 $M_0$-正交投影，于是 $P'^TM_0r'=0$，且 $K=\tfrac12\|P'c_v'\|_{M_0}^2+\tfrac12\|r_v'\|_{M_0}^2$，没有交叉项。
(iv) 朴素有态更新（保留 $(c,r)$ 只换基）给出 $\Delta\phi_{\mathrm{tot}}=(P'-P)c$，一般不为零。

**证明.** (i) 由定义直接得到。(ii) 记 $r'=\mathrm{fl}(\phi-\hat y)=(\phi-\hat y)(1+\delta_1)$，则 $\mathrm{fl}(\hat y+r')=(\phi+(\phi-\hat y)\delta_1)(1+\delta_2)$，其中 $|\delta_i|\le u$，误差为 $(\phi-\hat y)\delta_1+\phi\delta_2+O(u^2)$。
(iii) 由 Moore–Penrose 性质，$(M_0^{1/2}P')(M_0^{1/2}P')^+$ 是到 $\mathrm{range}(M_0^{1/2}P')$ 的正交投影 $\Pi$，故 $P'c'=M_0^{-1/2}\Pi M_0^{1/2}\phi$，它正是 $M_0$-正交投影，且 $P'^TM_0r'=(M_0^{1/2}P')^T(I-\Pi)M_0^{1/2}\phi=0$；$P'=0$ 时 $c'=0$。
(iv) 显然。∎
这是一个簿记恒等式，不是动力学定理。它真正的要求是：物理量必须在 $Z$ 上积分，缓存绝不能独立地被积分。

**命题 7.23（$P$ 只进入预条件器时，物理与 $P$ 无关）.** 【已证明】 若每个隐式步的线性方程 $Ax=b$（$A\succ0$）用某个预条件 Krylov 法求解，预条件子为 $B(P)=\mathrm{diag}(A)^{-1}+P(P^TAP)^+P^T$，则 $B(P)\succ0$ 对任意 $P$ 成立；在精确求解下，不同缓存给出的轨道完全相同。
**证明.** $\mathrm{diag}(A)^{-1}\succ0$，$P(P^TAP)^+P^T\succeq0$，故 $B(P)\succ0$。预条件子只改变迭代路径，不改变方程的解。∎
不精确求解时，每步解的误差受相对残差容差与 $\mathrm{cond}(A)$ 控制，多步之后的偏差还取决于映射的稳定性；"轨道只相差容差量级"在一般情形下没有证明，下面只给出数值支持。

**数值核验**（`scripts/T7/t7_handoff.py`，$N=64$，$m=16$，稠密 SPD $M_0$）。六类缓存（Stiefel、随机、秩亏、零、病态 $\mathrm{cond}\sim10^{12}$、元素量级 $10^8$）下：重构误差 $\le1.9\times10^{-16}$；$\Delta E_{\mathrm{tot}}-W_{\mathrm{phys}}=0.0$（逐位精确，Reset 读法同样为 0）；$M_0$-正交性 $\le4.4\times10^{-16}$（病态情形为 $1.1\times10^{-5}$，但总量仍精确）；交叉项（相对 $K$）在病态情形以外 $\le1.3\times10^{-16}$，病态情形为 $-1.4\times10^{-6}$（与正交性的损失同源）；若改用欧氏伪逆，交叉项为 $-0.004$。
朴素有态跳变 $|\Delta\phi|/|\phi|=0.62$–$0.93$，能量偏差为 $-72$ 到 $+50$；量级 $10^8$ 的缓存下分别为 $6.1\times10^{7}$ 与 $5.5\times10^{32}$。
这与 v2.0 报告的 `1.11e-16 / 9.54e-17` 对 `0.1807 / 0.0186` 同类。隐式中点 40 步、PCG 容差 $10^{-13}$：各缓存之间的轨道偏差 $\le3.3\times10^{-12}$，PCG 总迭代数 840–1040（缓存只影响代价，不影响物理）；每步 $L$ 均下降。
两层递推刷新的重构误差为 $2.2\times10^{-16}$。

**定理 7.24（6B 精确版：Schur 补等价）.** 【已证明】 设冗余坐标 $(c,r)$ 的速度经 $A=[P,\ I_N]$ 映为 $v_{\mathrm{tot}}=A(\dot c,\dot r)$，冗余动能 $K_{\mathrm{red}}(w)=\tfrac12w^T\mathbb Mw$，其中 $\mathbb M=\begin{pmatrix}M_{cc}&M_{cf}\\M_{fc}&M_{ff}\end{pmatrix}\succeq0$，$M_{ff}\succ0$。
以下四条等价：(a) 任意重分裂不做坐标功，即 $K_{\mathrm{red}}(w+n)=K_{\mathrm{red}}(w)$ 对所有 $w$ 与所有 $n\in\ker A$ 成立；(b) $\ker A\subseteq\ker\mathbb M$；(c) $\mathbb M=A^TM_{ff}A$；(d) $M_{fc}=M_{ff}P$ **且** Schur 补 $S:=M_{cc}-M_{cf}M_{ff}^{-1}M_{fc}=0$。
(d) 中两个条件缺一不可：只有 $S=0$ 并不够（例如 $\mathbb M=A'^TM_{ff}A'$，$A'=[P',I_N]$，$P'\neq P$ 时 $S=0$ 但 $M_{fc}\neq M_{ff}P$）。
若再要求 $K_{\mathrm{red}}(w)=\tfrac12\|Aw\|_{M_0}^2$，则 $M_{ff}=M_0$。**推论**：粗层不能携带独立惯量。
任何不满足 (d) 的表述，例如 v1.1 Formulation B 型的块对角 $\mathbb M=\mathrm{diag}(M_c,M_0)$、$M_c\succ0$（此时 $S=M_c\neq0$），都会在重分裂时做坐标功；其松弛有效质量 $M_{\mathrm{eff}}^{-1}=A\mathbb M^{-1}A^T=M_0^{-1}+PM_c^{-1}P^T$ 依赖于缓存 $P$，即使 $\mathrm{range}\,P$ 固定也是如此。

**证明.** (a)⇒(b)：取 $w=0$ 得 $n^T\mathbb Mn=0$，由半正定性得 $\mathbb Mn=0$。(b)⇒(a)：直接展开。(b)⇒(c)：$\ker A=\{(\delta,-P\delta)\}$，由 $\mathbb M(\delta,-P\delta)=0$ 对所有 $\delta$ 成立，得 $M_{cc}=M_{cf}P$、$M_{fc}=M_{ff}P$；再由对称性得 $M_{cf}=P^TM_{ff}$、$M_{cc}=P^TM_{ff}P$，即 $\mathbb M=A^TM_{ff}A$。
(c)⇒(d)：直接计算，$S=P^TM_{ff}P-P^TM_{ff}M_{ff}^{-1}M_{ff}P=0$。(d)⇒(b)：$\mathbb M(\delta,-P\delta)=((M_{cc}-P^TM_{ff}P)\delta,\,0)=(S\delta,0)=0$。
反例：$\mathbb M=A'^TM_{ff}A'$ 的 Schur 补为 $P'^TM_{ff}P'-P'^TM_{ff}P'=0$，但 $\mathbb M(\delta,-P\delta)$ 的细层分量为 $M_{ff}(P'-P)\delta\neq0$。
有效质量：在约束 $Aw=v$ 下最小化 $\tfrac12w^T\mathbb Mw$（Lagrange 乘子法，$\mathbb M\succ0$）即得。∎

**数值核验**（`scripts/T7/t7_handoff.py` H4，$N=12$，$m=4$；`scripts/T7/t7_ref_dynamics.py` R11，$N=6$，$m=2$）。拉回度量：$\|S\|_2=7.7\times10^{-15}$，$\|\mathbb M\ker A\|=4.3\times10^{-15}$，重分裂坐标功 $\le2.8\times10^{-14}$。
块对角度量：$\|S\|_2=1.50$，$\|\mathbb M\ker A\|=13.0$，坐标功可达 $110$。$\|M_{\mathrm{eff}}(P)-M_{\mathrm{eff}}(PQ)\|=1.335$，尽管两者值域相同；$\|M_{\mathrm{eff}}(P)-M_0\|=3.932$。
动态冗余坐标积分到 $T=5$：$|\phi_{\mathrm{tot}}(P)-\phi_{\mathrm{tot}}(PQ)|=0.852$；与只用细层的物理解相差 $3.617$（$|\phi|\approx3.42$）。
只有 $S=0$ 的反例（R11）：$\|S\|_2=3.0\times10^{-14}$，但 $|M_{fc}-M_{ff}P|_{\max}=16.4$，200 次随机重分裂的最大坐标功为 $411$；对照的拉回度量为 $1.4\times10^{-13}$。

**对 v2.0 的修改建议.** v2.0 §6 中"（由 6B Schur 补不可能定理证明粗层不可带独立旋转物理质量）"改为："6B（定理 7.24）：冗余粗/细坐标的重分裂零坐标功 ⇔ $\mathbb M=A^TM_{ff}A$ ⇔ $M_{fc}=M_{ff}P$ 且粗层 Schur 补 $S=0$（两个条件缺一不可）；细层块取物理质量 $M_{ff}=M_0$（即 $K_{\rm red}(w)=\tfrac12\|Aw\|^2_{M_0}$）时即 $\mathbb M=A^TM_0A$。
因此粗层不带独立惯量；若赋予独立惯量，有效质量 $M_{\mathrm{eff}}^{-1}=M_0^{-1}+PM_c^{-1}P^T$ 依赖缓存。"同节"对任意非正交/秩亏乃至零基底恒保 $\Delta\phi_{\mathrm{tot}}\equiv0$ …"保留，并注明："这是持久总量 + 残差调整的构造性恒等式，与 $P^{+,(M_0)}$ 的数值精度无关；$P^{+,(M_0)}$ 只决定缓存是否 $M_0$-正交。"
另须写明 6A-Reset 的系数映射，以及"旋转物理质量"中"旋转"的所指。v1.1 Thm 4.6 中关于 Formulation B 的一项（正文渲染为第 4 项；附录 A.18 的证明记为 Part 3，(A02) 据此称为 Thm 4.6(3)；另一处审稿意见所说的 Thm 4.6(3) 指正文第 3 项的规范协变性）给粗层独立质量 $M_z\succ0$，正是定理 7.24 中 (d) 不成立的块对角情形。它关于平衡点就是基层解的结论仍然成立（平衡点集与质量无关），但它的瞬态动力学依赖缓存 $P$。v2.0 应声明 Formulation B 不再作为物理动力学，只可作为求解器使用。§9 IF6 的"$\Delta E_{\mathrm{switch}}\equiv0$"保留。

---

### 7.5 (A02)：v2.0 的混合结构清单与 §1 措辞

v2.0 §1 已不再使用 v1.1 §2.7 的"单一变分场方程"说法，但仍以"……连续动力学为核心"概括全系统，§3 的标题也是"统一李雅普诺夫泛函"。§1 第 2 条已经使用"分层混合场"一词，下面的措辞把它落实为可检验的陈述。下表列出 v2.0 中的离散或算法组件。(A02) 还指出 v1.1 Thm 5.18（六路结构分离）及其表 8 没有证明；它们的撤回与替代结果见第 5 章（§5.7 的定理 5.18、定理 5.20 与表 5.1）。

| # | 组件 | v2.0 位置 | 数学类型 | 正确性来源 |
| :-: | :-- | :-- | :-- | :-- |
| 1 | 规范–希格斯–陀螺弛豫 | §3.1–3.2 | 自治耗散 ODE（$J=0$） | 定理 7.11、推论 7.12 与定理 7.13 |
| 2 | 外驱 $J_i(t)$、WRITE 右乘写入、XY-DFE | §2.2、§3.2、§5、§9 S0→S1 | 非自治输入 / 离散跳变 | 命题 7.14 |
| 3 | $\Psi_{2^{-z}R_0}$ 饱和、5A 代数跟踪 $\phi_P^{(1)}\equiv\tfrac14\sum\epsilon U\Psi(\phi_c)$ | §3.1 第 3 条、IF5 | 能量中的静态非线性 / 代数约束（DAE） | 定理 7.5，第 3 章 |
| 4 | $T_2+\mathrm{NS}$ 再生、三重入口门、退出门 $\Delta_4\le0.413$、三类拒发码 | §4.2、IF1+IF2 | 离散迭代映射 + 布尔谓词 | 第 1、2 章 |
| 5 | 3A 发布门：预检 → NS 回拉 → $O(d_m^3)$ 匈牙利解码 → 零码本结构校验 → 双边界，五类拒发码 | §5、IF3 | 组合优化 + 判定程序 | 算法本身；匈牙利解码的一致性见第 1 章定理 1.16 |
| 6 | 原子提交的单调版本表 $\mathcal E^{(v)}$ 与快照 $v_{\mathrm{snap}}$ | §5、IF4 | 事务性数据结构 | 规范说明 |
| 7 | 8 字段三态证书与 `RevalidateLive` | §5、IF4 | 判定过程 | 第 4 章 |
| 8 | Protocol 1B 波前、父槽指针、$\tau_{\mathrm{match}}$ 阈值、溢出 | §5 | 离散算法 | 第 4 章 |
| 9 | 曲率探针 → 模式升级 / 惊讶门 | §5 | 离散切换 | 尚无（outline silent） |
| 10 | AG-MG W-cycle、Stiefel 延拓、热启动、6A 刷新 | §6、IF6 | 线性求解器 + 刷新事件 | 定理 7.22、命题 7.23、定理 7.24；求解器收敛性见第 8 章定理 8.5、推论 8.6 与引理 8.10，子空间刷新代价见第 8 章定理 8.14 |
| 11 | 中心化 R-GEP（$\pm\beta$ 两相）、SLCV-RB、IR-Coarse RB | §8 | 多相弛豫 + 随机估计器 | 第 6 章 |
| 12 | Gate 4 写入器：零 $Q_t$ 谱对齐、就绪门、$\mu_{\mathrm{disc}}$ 同伦、`Revolve` 伴随 | §4.3、§8 | 学习算法 + 检查点调度 | 尚无（outline silent） |
| 13 | PO-EP 回声（被动开环前馈，反转 $G\to-G$） | §8 | 开环驱动（$J\neq0$） | 第 6 章，命题 7.14(b) |
| 14 | Dyck-$k$ 局域栈 + LIFO 溢出；Langevin 采样 | §7 | 离散栈 / SDE | Langevin 采样：第 6 章（定理 6.4、命题 6.21）；Dyck-$k$ 栈：尚无（outline silent） |
| 15 | S0–S6 生命周期与 IF1–IF6 | §9 | 有限状态机 | 接口表 |

**命题 7.25（$L$ 的适用范围与混合性）.** 【已证明】 在 H1–H4 下：
(a) $L$ 在每个满足 $J\equiv0$ 且无离散事件的区间上单调不增；在 6A 刷新时刻 $\Delta L=\Delta W_{\mathrm{phys}}$（$U$ 不变时为 0）；$P$ 只进入预条件器时，求解器内部不改变物理轨道（精确求解，命题 7.23）。
(b) 表中第 2、4、5、6、8、9、11、12、13、14、15 项要么令状态跳变（含 Langevin 噪声注入与有限状态机的切换），要么改变 $E$ 本身（学习更新参数），要么是非自治驱动；它们都不受定理 7.11 控制。第 7 项本身只读取状态，由它触发的动作属于第 4–6 类事件。第 3 项属于 $E$ 及其约化系统，第 10 项由 (a) 覆盖。
(c) H1–H5 下系统没有非常值周期轨道（推论 7.12），而 v2.0 §8 的"持续 FDM 极限环"是周期轨道；所以它不可能是 $J\equiv0$ 弛豫段的轨道，必须来自 H5 之外的机制：$J\neq0$（PO-EP 的开环前馈驱动，命题 7.14(b)）、状态反馈（命题 7.14(c)）或离散事件（命题 7.14(d)）。
(d) WRITE 跳变与学习更新都可以使 $L$ 上升。例如某条不接 $z=0$ 边界端口的 `mem` 水平边，其 $U$ 位于晶体势极小点 $B^+_{d_m}$，且该边两端 $\phi=0$。这时依赖该联络的其余能量项都不变：应变项经 $\Psi(0)=0$ 与 $U$ 无关，而 `mem` 上 $\beta^{\mathrm{mem}}=\mu_U^{\mathrm{mem}}=0$。所以任何使 $UR\notin B^+_{d_m}$ 的写入 $U\mapsto UR$ 都给出 $\Delta L=\Delta E^{\mathrm{mem}}_{\mathrm{disc}}>0$。因此整个系统不能写成一个以 $L$ 为李雅普诺夫函数的自治梯度型系统；v2.0 是一个**混合系统**：连续段是梯度型的，算法层由各自的定理或证书保证。

**证明.** (a) 由定理 7.11、定理 7.22 与命题 7.23 直接得到。(b) 逐项对照定义：跳变改变状态，学习改变能量泛函，驱动与噪声不在 $\dot L$ 的表达式之内。
(c) 由推论 7.12(a)。(d) v2.0 §3.1 第 5 条写明 $E^{\mathrm{mem}}_{\mathrm{disc}}$ 的极小值集精确等于 $B^+_{d_m}$，且它在极小点取 0、其余处为正；写入不改变 $v$，故 $\Delta K=0$。∎
本命题不断言"不存在任何能复现算法层的单一变分方程"：这样的否定性陈述既没有精确的含义，也无法证明。可以证明的只是 (c)(d) 中的分离：$J\equiv0$ 的弛豫动力学不能产生持续极限环，而写入与学习会使 $L$ 上升。

**数值核验.** (c) 的数值对应见命题 7.14 之后的数值核验：周期驱动下轨道收敛到周期响应，局部反馈 $J=kv$ 在 $k_c=1.1191$ 与 $0.9929$ 处出现复共轭对穿越。(d) 可以直接计算：$U=I$ 上做单平面 $45^\circ$ 写入 $R$ 时 $\sum_{ab}(UR)_{ab}^4=(d_m-2)+4\cdot\tfrac14=d_m-1$，故 $\Delta E^{\mathrm{mem}}_{\mathrm{disc}}=\mu_{\mathrm{disc}}/4$，与 v2.0 §2.3 的单边 $45^\circ$ 反例一致。

**对 v2.0 的修改建议.** v2.0 §1 首段"它以 3+1 维多尺度胞腔复形……上的局域规范–希格斯–陀螺连续动力学为核心"改为："4D-CTF v2.0 是一个**混合（hybrid）计算系统**。
其连续核心是 §3.2 的耗散常微分方程组：在无外驱（$J\equiv0$）、无离散事件的弛豫段内，系统由李雅普诺夫函数 $L=K+E$ 支配并单调弛豫（定理 7.11、推论 7.12 与定理 7.13），且不存在周期轨道。
$T_2+\mathrm{NS}$ 再生与三重门、3A 发布门（含匈牙利解码与结构校验）、版本化边表与 IF4 证书、Protocol 1B 波前、曲率探针的模式切换、AG-MG 外层求解与 6A 刷新、R-GEP/SLCV-RB/IR-Coarse RB 学习估计器、`Revolve` 伴随、PO-EP 开环驱动、Langevin 采样以及 S0–S6 生命周期，则属于在弛豫段之间或之外执行的离散算法层与驱动层；它们的正确性由各自的算法定理与证书保证，而不来自 $L$ 的单调性。
本文不主张存在统一上述全部功能的单一变分方程。"§3 的标题"统一李雅普诺夫泛函"建议改为"统一总能量与弛豫段的李雅普诺夫泛函"，或在 §3 开头注明 $L$ 只在弛豫段为李雅普诺夫函数。

---

### 7.6 本章小结与开放问题

已证明的结果：开边界下头复形单连通；良类型头森林的平坦丛零挫败（T2/T3、零均值号、链规则或槽块/扇区顶点读法、公共真空半径）；单子块、逐头希格斯读法与孤儿头三处问题的精确刻画；二进底面上的精确计数与二分带宽 $\Theta(Ld_0\log L)$ 的上下界；§3.2 的耗散恒等式、无周期轨道与无 Hopf（H1–H5，含鞍点）；$J\neq0$ 时的耗散不等式与反馈导致的 Hopf 型穿越；DG-Lie 对任意步长单调、可解且处处有定义；各种复合的精度阶；显式 RDKD 的单调步长界；Strang/Cayley 分裂不单调的闭式反例；6A 交接恒等式与 6B 的 Schur 补等价；v2.0 的混合性。
v2.0 中被更正的陈述：$V_\Omega<\tfrac43N$ 与"$<2\times$""$<4\times$"须加上二进方形底面的假设；T1 字面类型化会产生孤儿头；非二进底面上 $\pm1$ 号在单子块处破坏 `sig`/`comp` 的平坦模；§2.2 的单一 $\mathrm{SO}(d_{\mathrm{sig}})$ 与 §3.1 的 `sig` 双槽胞腔不一致；6B 的条件须同时包含 $M_{fc}=M_{ff}P$ 与 $S=0$（细层块取物理质量时 $M_{ff}=M_0$）；§1 的"连续动力学为核心"措辞。
开放问题如下。
1. 精确二分带宽 $B=(p+2)Ld_0$ 已在 $L\le16$（T-A）与 $L\le8$（T2 例子）上由精确混合整数规划确认（顶点的两种放置都已求解），$L=32$ 只有 KL 上界；一般 $L$ 未证明，已证下界的常数 $1/8$ 偏松。
2. 定义 7.7 列出的各项（希格斯读法、`sig` 的 T2/T3 取舍、晶体势/锚定/门控/陀螺项在垂直联络上的类型化、粗化与边界约定、`mem` 链上的公共真空半径、6A-Reset 与"旋转"的所指）需作者补充定义。
3. 带陀螺项时收敛到单点的 Łojasiewicz 论证需要核对文献；慢模衰减按 $s^{-2}$ 的规律只在二自由度例子中有闭式、在玩具模型中有数值证据，一般情形未证明。
4. 伴随对称复合 $C^*_{h/2}M_hC_{h/2}$ 在大步长下的单调性没有证明（目前靠守卫保证）。
5. DG-Lie 在大步长下的 Newton–Krylov 代价与硬件映射，以及 (E25) 中数制与指数位宽的要求，本章未处理。恒等回退保证单调与良定，但不保证向平衡点的进展；R9 中它只在距平衡点 $10^{-12}$ 量级时触发，浮点下它是否会在别处造成停滞没有分析。
