# v2 工作的编排脚本

本目录收录 v2 工作实际运行过的多代理编排脚本，含全部代理提示词。它们用来说明工作方法，并估算重跑成本，不能直接重跑：

- 这些是 Claude Code 的 Workflow 工具脚本，要由该工具执行，不能用 `node` 直接运行；
- 脚本中的路径（如常量 `SCR`）指向原工作环境的临时目录。重跑前要改成新的路径，并准备好同样的输入文件，例如逐页文本和前一阶段的输出。

| 文件 | 作用 | 产出 |
|---|---|---|
| `1-audit-verify.js` | 按 V1–V8 分组对照审计 37 个问题；VB、VC、VD 三组独立核验 v2.0 的新主张 | `../reports/audit-V1-V4.md`、`audit-V5-V8.md`、`VB.md`、`VC.md`、`VD.md`；`../scripts/audit/`、`VB/`、`VC/`、`VD/` |
| `2-theory-core.js`、`2-theory-ext.js` | 第 1–4 章、第 5–8 章的起草与对抗式评审 | 各章草稿 |
| `3-core-referee.js`、`3-ext-referee.js` | 在已有草稿上重新启动评审；第 8 章先补完草稿 | 部分评审结果 |
| `4-core-resume.js`、`4-ext-resume.js` | 从磁盘上的中间结果接着完成评审 | 评审后的各章定稿、`../reports/referee-T1.md`–`referee-T8.md`、`../scripts/T1/`–`T8/` |
| `5-assemble.js` | 跨章一致性编辑、四份文档的写作、两轮文档审校、跨文档一致性检查与 README 检查。参数 `phase` 选择阶段，每次运行一个阶段 | `../chapters/`、`../01-对照审计.md`–`../04-v2.0修改清单.md`；对 `../README.md` 的核对与修改（README 由主会话起草） |

第 2–4 号脚本对应同一批任务：运行期间容器重启过几次，起草和评审因此分几次完成，后一次运行接着前一次留在磁盘上的中间结果做。

`runs.json` 记录有运行摘要的 17 次运行：所用脚本、开始时间（UTC）、时长（分钟）、代理数、subagent token、工具调用次数，以及传入的参数 `args`。主会话为部分阶段补充的说明（`args.extra`）也是代理提示词的一部分，只记录在这里。`5-assemble.js` 是最后一版，只有最后一次运行用的是它；较早的 `v2-assemble` 运行用的是它的早期版本，收在 `history/5-assemble.v1.js`–`v4.js`，`runs.json` 的 `script` 字段注明了每次运行用的是哪一版。第 2、3 号脚本的运行因容器重启中断，没有留下运行摘要，不在 `runs.json` 中。
