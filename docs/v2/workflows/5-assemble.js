export const meta = {
  name: 'v2-assemble',
  description: 'Cross-chapter consistency pass, Chinese deliverable documents and final critics for the 4D-CTF v2.0 theory work',
  phases: [
    { title: 'Consistency', detail: 'per-chapter consistency editor against the global digest and reference facts' },
    { title: 'Docs', detail: 'write the Chinese audit, claim-check, change-list and index documents' },
    { title: 'Critic', detail: 'adversarial check of each document against the chapters and the verification results' },
  ],
}

const SCR = '/tmp/claude-0/s/273833691320/scratchpad/v2'
const F = `${SCR}/final`
const CTX = `
CONTEXT
We are helping the author of "4D-CTF" (a multiscale lattice gauge-Higgs-gyroscopic field theory for neural computation, memory and local learning) perfect the theory of the paper. The author uploaded a revised theory outline, v2.0 (Chinese, 263 lines): /home/user/4D-CTF/docs/v2/source/4D-CTF_v2.0_完整理论总纲.md, and asked (in Chinese) to "start perfecting this paper's theory, following your suggestions". Our earlier review of v1.1 (82 pages) had 37 adversarially verified concerns A01..H37 (authoritative verdicts: /home/user/4D-CTF/docs/paper-review/verdicts-en.md).

Work done so far (all files are inputs for you):
- Audit of the 37 concerns against v2.0: ${SCR}/results/audit-V1-V4.md and ${SCR}/results/audit-V5-V8.md (English; every item has status, v2.0 evidence, residual problem, recommended fix; plus "Additional findings" and "New issues"). Their scripts: ${SCR}/audit/*.py.
- Independent verification of v2.0's new claims: ${SCR}/results/VB.md (§4.2 regeneration algebra, gates, step counts), ${SCR}/results/VC.md (§4.3 representation theory, §5 resonance spectra), ${SCR}/results/VD.md (§1-§3). Scripts: ${SCR}/VB/, ${SCR}/VC/, ${SCR}/VD/. Raw JSON of all of this: ${SCR}/results/audit_verify.json.
- Eight theory chapters (Chinese, each drafted by a theorist and corrected by an adversarial referee): ${SCR}/T1..T8/chapter_final.md, referee reports ${SCR}/T1..T8/referee_report.md, scripts in ${SCR}/T1..T8/. Chapter K numbers its results K.n with status labels 【已证明】, 【数值支持，未证明】, 【需作者补充定义】, 【v2.0 原陈述有误，已更正】. Chapter topics: 1 memory lock (all-direction radial bound, eps_prov, Delta4 bounds, entry/exit gates); 2 regeneration chain (contraction, write-regenerate-exit protocol, discrete T2+NS step certificate); 3 saturation Psi_R and scheme 5A (torque ceiling); 4 Protocol 1B (declared-domain correctness, D16 readout, D17 spinodal, resonance gaps); 5 expressivity and complexity (corrected complexity table, provable M0 separation, transformer comparison); 6 learning and statistics (normalisable Gibbs measure, SLCV-RB, IR-Coarse RB, anti-blur, F_CH >= 0, PO-EP); 7 structural well-posedness and discrete-time dynamics (MH-FatRG typing, dissipation, discrete integrator, 6A handoff); 8 AG-MG and the continuum limit.
- Mechanical aids: ${F}/digest_all.md (every numbered result of every chapter: number, name, status label, statement excerpt), ${F}/crossref.txt (suspicious cross-chapter references), ${F}/constants_scan.md (where key constants occur in the chapters), ${F}/suggestions_all.md (every "对 v2.0 的修改建议" block of every chapter, with the result it belongs to).
- Final repository layout (for paths you write into documents): docs/v2/README.md, docs/v2/01-对照审计.md, docs/v2/02-新主张核验.md, docs/v2/03-理论完善稿.md (index) with chapters docs/v2/chapters/ch1.md .. ch8.md, docs/v2/04-v2.0修改清单.md, scripts in docs/v2/scripts/{T1..T8,VB,VC,VD,audit}/ with unchanged file names. Inside chapters, scripts are cited as scripts/TK/<file>.py; in the top-level documents cite them as scripts/<dir>/<file>.py (relative to docs/v2/).

Reference facts (recomputed at high precision; they override anything that disagrees):
- phi_opt = 21.6285904229 deg, s_opt = 0.5338516409, eps_prov = 0.4896049605, phi_crit = 40.0194251721 deg (v2.0 says 40.0192: wrong in the 4th decimal), s_crit = 0.9877867850, chord slope s_opt/eps_prov = 1.0903722063, sqrt2 g(pi/8) = 0.4885344925.
- Delta4 <= 0.960 => d_F <= 0.9683392; Delta4 <= 0.413 => d_F <= arcsin(sqrt(0.413))/sqrt2 = 0.4935273490 (phi <= 19.994883 deg). Quoted as an upper bound with fewer digits it must be rounded UP: write 0.49352735 (never 0.4935273 or 0.493527, which lie slightly below the true bound). With the sharp eps4 at d=16 the observable bound is 0.4935848 (exact 0.4935847935). v2.0's 0.493649 is valid but loose (it corresponds to Delta4 = 0.41316942). inf over phi >= 45 deg of Delta4 = 1 exactly (attained), not 1.000071. sup Delta4/d_F^2 = 2 (not attained), not 1.999966.
- d_m = 8 resonance gap is (0.625, 1), not (0.75, 1); in general the maximal off-diagonal resonance is 1 - 3/d_m; tau = 0.875 still separates.
- When chapters disagree with each other or with the verification files, the chapter that owns the topic wins only if its referee verified it; otherwise determine the truth (re-derive or re-compute) before writing.

Ground rules:
- /home/user/4D-CTF is READ-ONLY for you. Write only the files named in your task (under ${F}/).
- MEMORY SAFETY: if you run a script, run it in the foreground as "(ulimit -v 3000000; OMP_NUM_THREADS=1 timeout 900 python3 -I script.py)"; never start background processes. Up to 7 other agents share 4 CPUs and 15 GB; an out-of-memory event restarts the container and kills everyone's work.
- Save progress early: write your output file in stages so that an interruption loses little.
- Never put model names, personal names, e-mail addresses or other personal data in any file.
`
const ZH = `
WRITING RULES for Chinese documents:
- Write in Chinese; keep technical terms, symbols, formulas and code identifiers in English. Math in LaTeX: inline $...$, display $$...$$ (GitHub renders it). No emoji. Plain, precise sentences; no marketing language.
- Status words: resolved = 已解决; partially_resolved = 部分解决; unresolved = 未解决; outline_silent = 总纲未提及; claim_withdrawn = 已撤回; new_conflict = 新冲突. Verdicts: verified = 已核实; verified_with_caveats = 成立但需附加条件; partially_refuted = 部分有误; refuted = 有误; underdetermined = 定义不足，无法判定; not_checkable = 无法核验.
- Cite chapters as 第 K 章 定理 K.n (with the exact number and kind from ${F}/digest_all.md), v2.0 as v2.0 §x.y, v1.1 as v1.1 Thm x.y, review items as (A03), verification items as VB-5 / VC-6b / VD-3.
- Every number you write must come from the sources; do not round differently from them; never invent a number.
`
const SCRIPT_ITEM = { type: 'object', properties: { path: { type: 'string' }, purpose: { type: 'string' }, key_output: { type: 'string' } }, required: ['path', 'purpose', 'key_output'] }
const CONS_SCHEMA = { type: 'object', properties: {
  out_path: { type: 'string' },
  edits: { type: 'array', items: { type: 'object', properties: { location: { type: 'string' }, kind: { type: 'string', enum: ['crossref', 'constant', 'statement', 'notation', 'numbering', 'label', 'script_ref', 'style', 'other'] }, before: { type: 'string' }, after: { type: 'string' }, reason: { type: 'string' } }, required: ['location', 'kind', 'before', 'after', 'reason'] } },
  conflicts_for_other_chapters: { type: 'array', items: { type: 'object', properties: { chapter: { type: 'string' }, location: { type: 'string' }, issue: { type: 'string' }, evidence: { type: 'string' } }, required: ['chapter', 'location', 'issue', 'evidence'] } },
  scripts_cited_missing: { type: 'array', items: { type: 'string' } },
  remaining: { type: 'array', items: { type: 'string' } },
  summary_en: { type: 'string' } },
  required: ['out_path', 'edits', 'conflicts_for_other_chapters', 'scripts_cited_missing', 'remaining', 'summary_en'] }
const ROW = { type: 'object', properties: { key: { type: 'string' }, cells: { type: 'array', items: { type: 'string' } } }, required: ['key', 'cells'] }
const DOC_SCHEMA = { type: 'object', properties: {
  out_path: { type: 'string' },
  table_rows: { type: 'array', items: ROW },
  issues_found: { type: 'array', items: { type: 'string' } },
  summary_en: { type: 'string' } },
  required: ['out_path', 'table_rows', 'issues_found', 'summary_en'] }
const CRIT_SCHEMA = { type: 'object', properties: {
  doc_path: { type: 'string' },
  findings: { type: 'array', items: { type: 'object', properties: { location: { type: 'string' }, severity: { type: 'string', enum: ['major', 'minor', 'cosmetic'] }, issue: { type: 'string' }, fix_applied: { type: 'string' } }, required: ['location', 'severity', 'issue', 'fix_applied'] } },
  unresolved: { type: 'array', items: { type: 'string' } },
  summary_en: { type: 'string' } },
  required: ['doc_path', 'findings', 'unresolved', 'summary_en'] }

const EXTRA = (args && args.extra) || {}
function consPrompt(k) {
  return `${CTX}
TASK: cross-chapter consistency editor for chapter ${k} (source ${SCR}/T${k}/chapter_final.md; its referee report ${SCR}/T${k}/referee_report.md).
1. Copy the chapter to ${F}/ch${k}.md and edit only that copy.
2. Read the chapter in full, then ${F}/digest_all.md, ${F}/crossref.txt and ${F}/constants_scan.md. Open other chapters only where this chapter relies on them.
3. Fix, with minimal edits:
   (a) every reference to another chapter's result: the number, the kind (定理/引理/...) and the content must match that chapter as summarised in the digest (open the chapter when in doubt);
   (b) every constant that disagrees with the reference facts above or with the chapter that owns it (chapter 1: lock constants, Delta4 bounds and thresholds, eps_4; chapter 2: regeneration times and step counts; chapter 3: torque ceilings; chapter 4: protocol and resonance gaps; chapter 5: complexity classes; chapter 6: statistics; chapter 7: counts and integrators; chapter 8: multigrid numbers). If the owning chapter itself looks wrong, do not change your chapter to match it: report it under conflicts_for_other_chapters with evidence;
   (c) statements about v2.0 or v1.1 that contradict the audit or verification files (check the files; if the chapter is right and the file wrong, keep the chapter and say so in remaining);
   (d) numbering: one shared counter K.n for all numbered items of the chapter; if two items share a number, renumber and update every reference inside the chapter, and list the mapping in edits (kind 'numbering');
   (e) every result has exactly one status label from the four allowed; script citations have the form scripts/T${k}/<file>.py and the file exists in ${SCR}/T${k}/ (list missing ones in scripts_cited_missing; do not invent scripts);
   (f) obvious style problems (English sentences left in the Chinese text, broken LaTeX, unbalanced $). Do not rewrite proofs, do not shorten, do not change a status label without a concrete reason.
4. Return the structured result (edits with before/after snippets).${EXTRA[k] ? '\nKNOWN CONFLICTS reported by the editors of other chapters (resolve each one: if this chapter is wrong, fix it here; if it is right, keep it and explain in remaining; re-derive when in doubt):\n' + EXTRA[k] : ''}`
}

const DOCS = {
  '01a': { out: `${F}/docs/01a.md`, task: `Write part 1 of 01-对照审计.md: the status of review items A01 A02 A06 A07 A08 F27 B09 B10 B11 A03 C12 C13 E22 G33 F29 D15 D16 D17 (groups V1-V4), from ${SCR}/results/audit-V1-V4.md, cross-checked against the chapters (${F}/ch1.md .. ch8.md if present, else ${SCR}/T*/chapter_final.md; use ${F}/digest_all.md to find which results address which item - chapters mention the item ids in parentheses).
Format, for each item in this order:
## <ID>：<中文短标题>
- **v1.1 问题**：（一两句）
- **v2.0 现状**：<状态>。依据：v2.0 §x「短引文」。
- **残留问题**：...
- **本稿处理**：第 K 章 定理 K.n（状态标签）...；可以是多个结果；若无则写"本稿未处理"并说明原因。
- **建议修改**：可直接替换进论文的中文文字（来自审计建议，若本稿给出了更强或更正的结果，以本稿为准）。
- **优先级**：高/中/低；**严格修复可行性**：可/部分/否（一句话说明）。
After the items: "### 附加发现（V1–V4 组）" as a Markdown table (组 | 发现 | v2.0 状态 | 说明) and "### v2.0 新问题（V1–V4 相关）" as a list (v2.0 位置 | 问题 | 严重度 | 依据).
table_rows: one row per item, key = ID, cells = [中文短标题, v2.0 状态, 本稿处理（短）, 剩余工作（短）, 优先级].` },
  '01b': { out: `${F}/docs/01b.md`, task: `Write part 2 of 01-对照审计.md: the status of review items A05 D14 D18 H36 A04 E19 E20 E21 E24 E25 F26 F28 F30 F31 F32 E23 G34 G35 H37 (groups V5-V8), from ${SCR}/results/audit-V5-V8.md, cross-checked against the chapters (${F}/ch1.md .. ch8.md if present, else ${SCR}/T*/chapter_final.md; use ${F}/digest_all.md to find which results address which item - chapters mention the item ids in parentheses).
Format, for each item in this order:
## <ID>：<中文短标题>
- **v1.1 问题**：（一两句）
- **v2.0 现状**：<状态>。依据：v2.0 §x「短引文」。
- **残留问题**：...
- **本稿处理**：第 K 章 定理 K.n（状态标签）...；可以是多个结果；若无则写"本稿未处理"并说明原因。
- **建议修改**：可直接替换进论文的中文文字（来自审计建议，若本稿给出了更强或更正的结果，以本稿为准）。
- **优先级**：高/中/低；**严格修复可行性**：可/部分/否（一句话说明）。
After the items: "### 附加发现（V5–V8 组）" as a Markdown table (组 | 发现 | v2.0 状态 | 说明) and "### v2.0 新问题（V5–V8 相关）" as a list (v2.0 位置 | 问题 | 严重度 | 依据).
table_rows: one row per item, key = ID, cells = [中文短标题, v2.0 状态, 本稿处理（短）, 剩余工作（短）, 优先级].` },
  '02a': { out: `${F}/docs/02a.md`, task: `Write part 1 of 02-新主张核验.md: every checkable claim of v2.0 §1, §2, §3, §4.1 and §4.2 (in outline order), with our verdict. Sources: ${SCR}/results/VD.md (§1-§3), ${SCR}/results/VB.md (§4.2), the chapters' own claim checks (the claims_checked lists in ${SCR}/results/drafts.json for T1, T2, T3, T7, and the corrected chapters ${F}/ch1.md, ch2.md, ch3.md, ch7.md - or ${SCR}/T*/chapter_final.md if those are missing - which contain tables of v2.0 numbers they checked) and the "New issues" of both audit files for these sections. Where a chapter's referee-corrected result supersedes a VB/VD verdict, use the chapter and mention both.
Format: one "## v2.0 §x <节名>" heading per section, then for each claim:
### <编号>：<主张短述>
- **v2.0 原文**：「短引文」
- **结论**：<verdict>
- **方法与证据**：（关键数字、余量）
- **更正后的表述**：（若需要；可直接替换的中文文字）
- **脚本**：scripts/<dir>/<file>.py（多个用逗号）
Use the VB/VC/VD ids as 编号 where they exist (VB-5, VD-3); for chapter-derived claims use C<K>-<n> (e.g. C1-3).
table_rows: one row per claim, key = 编号, cells = [v2.0 节, 主张（短）, 结论, 更正要点（短）].` },
  '02b': { out: `${F}/docs/02b.md`, task: `Write part 2 of 02-新主张核验.md: every checkable claim of v2.0 §4.3, §5, §6, §7, §8, §9 and §10 (in outline order), with our verdict. Sources: ${SCR}/results/VC.md (§4.3, §5), the chapters' own claim checks (the claims_checked lists in ${SCR}/results/drafts.json for T4, T5, T6, T8, and the corrected chapters ${F}/ch4.md, ch5.md, ch6.md, ch8.md - or ${SCR}/T*/chapter_final.md if those are missing - which contain tables of v2.0 numbers they checked), ${SCR}/results/VB.md for §9 IF1-IF2 and §10.2 item 4, and the "New issues" of both audit files for these sections. Where a chapter's referee-corrected result supersedes a VB/VC verdict, use the chapter and mention both.
Format: one "## v2.0 §x <节名>" heading per section, then for each claim:
### <编号>：<主张短述>
- **v2.0 原文**：「短引文」
- **结论**：<verdict>
- **方法与证据**：（关键数字、余量）
- **更正后的表述**：（若需要；可直接替换的中文文字）
- **脚本**：scripts/<dir>/<file>.py（多个用逗号）
Use the VB/VC/VD ids as 编号 where they exist (VC-6b); for chapter-derived claims use C<K>-<n> (e.g. C4-2).
table_rows: one row per claim, key = 编号, cells = [v2.0 节, 主张（短）, 结论, 更正要点（短）].` },
  '04a': { out: `${F}/docs/04a.md`, task: `Write part 1 of 04-v2.0修改清单.md: a section-by-section list of concrete changes to v2.0 §0 (header/positioning), §1, §2, §3 and §4 (all subsections), in outline order. Sources: ${F}/suggestions_all.md (the chapters' replacement texts), the "recommended fix" fields of ${SCR}/results/audit-V1-V4.md and audit-V5-V8.md, the corrected statements in VB.md / VC.md / VD.md, and the chapters themselves when a suggestion needs context. Merge duplicates; when sources conflict, use the referee-corrected chapter and check the numbers against the reference facts.
Format: "## v2.0 §x <节名>" per section, then for each change:
### §x-n <短标题>
- **原文要点**：「短引文」
- **改为**：可直接替换的中文文字（完整句子；公式用 LaTeX）
- **类型**：数值更正 / 表述收窄 / 补充定义 / 补充证明 / 撤回 / 新增内容
- **依据**：第 K 章 定理 K.n；VB-n；(A03) ...
table_rows: one row per change, key = §x-n, cells = [短标题, 类型, 依据（短）].` },
  '04b': { out: `${F}/docs/04b.md`, task: `Write part 2 of 04-v2.0修改清单.md: a section-by-section list of concrete changes to v2.0 §5, §6, §7, §8, §9 and §10 (all subsections), in outline order, plus items the outline is silent on but the paper must address (v1.1 theorems to restate or withdraw: Thm 3.9, 3.15, 4.3, 4.8, 5.2(c), 5.14, 5.18, 6.8, Tables 1, 4, 7, 8, ...) under a final heading "## 总纲未提及、但论文必须处理的 v1.1 条目". Sources: ${F}/suggestions_all.md, the "recommended fix" fields of ${SCR}/results/audit-V1-V4.md and audit-V5-V8.md, the corrected statements in VB.md / VC.md / VD.md, and the chapters themselves when a suggestion needs context. Merge duplicates; when sources conflict, use the referee-corrected chapter and check the numbers against the reference facts.
Format: "## v2.0 §x <节名>" per section, then for each change:
### §x-n <短标题>
- **原文要点**：「短引文」
- **改为**：可直接替换的中文文字（完整句子；公式用 LaTeX）
- **类型**：数值更正 / 表述收窄 / 补充定义 / 补充证明 / 撤回 / 新增内容
- **依据**：第 K 章 定理 K.n；VC-n；(F26) ...
table_rows: one row per change, key = §x-n, cells = [短标题, 类型, 依据（短）].` },
  '03idx': { out: `${F}/docs/03idx.md`, task: `Write 03-理论完善稿.md, the index of the eight theory chapters (the chapters themselves are separate files docs/v2/chapters/ch1.md .. ch8.md; link to them with relative links chapters/chK.md). Sources: ${F}/digest_all.md, the chapter introductions and summaries (${F}/chK.md or ${SCR}/TK/chapter_final.md), the referee reports.
Content:
1. "## 导言": what the eight chapters do relative to v2.0 and to the 37 review items (one paragraph per chapter: main results, what is now proved, what was corrected, what remains open), and how to read the status labels.
2. "## 统一记号与约定": a table of the shared symbols and normalisations (E_disc, mu, Delta4, d_F, phi = d_F/sqrt2, R, g, Gamma, eps (torque budget convention ||tau||_F <= eps mu/sqrt2), eps_prov, s_opt, s_crit, eps_4, delta_perp, T2, R_NS, B_d^+, d_m, K_m, tau, Psi_R, ...) with the chapter that defines each; flag any conflicting usage between chapters in a short list (do not fix chapters).
3. "## 章节依赖关系": a mermaid flowchart (GitHub renders \`\`\`mermaid) of which chapter uses which results of which other chapter (by result number).
4. "## 结果总表": for each chapter a table: 编号 | 名称 | 状态 | 对应 v2.0 节 | 评审项 — built from the digest (check every row against the chapter).
5. "## 尚未解决的问题": the open problems collected from all chapters (conjectures, 【需作者补充定义】 items), grouped by chapter, each with what is needed to close it.
table_rows: one row per chapter, key = 第K章, cells = [标题, 已证明数, 数值支持数, 需补充定义数, v2.0 有误已更正数].` },
}

function docPrompt(id) {
  const d = DOCS[id]
  return `${CTX}
${ZH}
TASK ${id}: ${d.task}
Write the document to ${d.out} (create ${F}/docs/ if needed). It will be merged with its sibling part by the main session, so do not add a document title (start directly with the first ## heading) except for 03idx, which starts with "# 4D-CTF v2.0 理论完善稿".
Return the structured result (table_rows as specified; issues_found = problems you noticed in the sources, e.g. a chapter contradicting a verification file).${EXTRA[id] ? '\nNOTES FROM THE MAIN SESSION: ' + EXTRA[id] : ''}`
}

const CRITICS = {
  'c01': { doc: `${F}/docs/01-对照审计.md`, task: `Check 01-对照审计.md (the audit of the 37 review items) against ${SCR}/results/audit-V1-V4.md, audit-V5-V8.md and the final chapters ${F}/ch1.md .. ch8.md. For every item: is the v2.0 status faithful to the audit file and to v2.0 itself (spot-check quotes in the outline); does every "本稿处理" reference name an existing result with the right number, kind and status label, and does that result actually address the item; are the suggested texts consistent with the final chapters (a chapter result supersedes an older audit suggestion); are the summary table and the per-item sections consistent; are all 37 items present exactly once.` },
  'c02': { doc: `${F}/docs/02-新主张核验.md`, task: `Check 02-新主张核验.md (verdicts on v2.0's new claims) against ${SCR}/results/VB.md, VC.md, VD.md, the chapters ${F}/ch1.md .. ch8.md and the reference facts. For every claim: is the verdict faithful to the evidence, are the numbers exact copies of the sources, is the corrected statement correct (re-derive or re-compute anything doubtful, memory-safe), do the script paths exist (map scripts/<dir>/<file>.py to ${SCR}/<dir>/<file>.py), and is the summary table consistent with the sections.` },
  'c04': { doc: `${F}/docs/04-v2.0修改清单.md`, task: `Check 04-v2.0修改清单.md (the section-by-section change list for v2.0) against the chapters ${F}/ch1.md .. ch8.md, ${F}/docs/02-新主张核验.md, ${F}/docs/01-对照审计.md, the verification files and the reference facts. Every replacement text must be mathematically correct, must not overclaim relative to the chapter result it cites (status labels!), must use the corrected numbers, and must not contradict another entry; every cited result must exist with the right number; every v2.0 quote must exist in the outline (spot-check). Merge or remove duplicates.` },
  'c03': { doc: `${F}/docs/03-理论完善稿.md`, task: `Check 03-理论完善稿.md (the index of the eight chapters) against the chapters ${F}/ch1.md .. ch8.md: every row of the result tables (number, name, status, v2.0 section, review ids) must match the chapter; the notation table must match the chapters' definitions; the dependency graph must reflect actual citations; the open-problem list must be complete (every 【需作者补充定义】 and 猜想 of every chapter) and each item must say what is needed. Check that the mermaid block is syntactically valid (node ids without spaces or special characters; labels in quotes).` },
}
const CRITICS2 = {
  'k01': { doc: `${F}/docs/01-对照审计.md`, task: `Coverage and usability check of 01-对照审计.md. (1) All 37 items A01..H37 present exactly once, each with all six fields filled; (2) every "本稿处理" names concrete numbered results (not just a chapter) when the chapters contain them: search ${F}/digest_all.md and the chapters for the item id in parentheses, e.g. "(B09)", and add results that address the item but are missing; (3) every "建议修改" is finished Chinese text the author can paste (no English sentences, no vague "should be revised"), consistent with the referee-corrected chapter results; (4) the "附加发现" tables and "v2.0 新问题" lists cover every bullet of the "Additional findings" and "New issues" sections of ${SCR}/results/audit-V1-V4.md and audit-V5-V8.md (add missing ones; mark ones superseded by a chapter result); (5) the summary table at the top matches the per-item sections (status, priority).` },
  'k02': { doc: `${F}/docs/02-新主张核验.md`, task: `Coverage check of 02-新主张核验.md. Read the v2.0 outline (/home/user/4D-CTF/docs/v2/source/4D-CTF_v2.0_完整理论总纲.md) section by section and list every checkable claim: every number, inequality, threshold, step count, complexity class, spectrum, measured value or "proved/guaranteed" statement. For each, find its entry in the document. If a claim is missing, add an entry in the right place (keep the format and numbering scheme; new ids C<K>-n or X-n), with the verdict taken from the sources (VB/VC/VD, chapters, audits); if no source settles it, say 无法核验 and why (for example: depends on theory_research/20 or on experiment logs that were not provided), or compute it yourself if that is cheap and memory-safe. Also check that the summary table at the top lists every entry exactly once with the same verdict as the section.` },
  'k04': { doc: `${F}/docs/04-v2.0修改清单.md`, task: `Coverage and usability check of 04-v2.0修改清单.md. (1) Every "对 v2.0 的修改建议" block in ${F}/suggestions_all.md (regenerate nothing; read it) must be represented by an entry (possibly merged with others); list the blocks and add the missing ones. (2) Every "recommended fix" in ${SCR}/results/audit-V1-V4.md and audit-V5-V8.md must be represented or explicitly superseded. (3) No entry may contradict the verdicts in ${F}/docs/02-新主张核验.md or the statuses in ${F}/docs/01-对照审计.md; fix contradictions in favour of the referee-corrected chapters. (4) Every "改为" text must be finished Chinese text that can be pasted into the outline, with correct LaTeX, and must keep the status of the cited result (a numerically supported result is stated as an observation, not a theorem). (5) The summary table at the top lists every entry exactly once.` },
  'k03': { doc: `${F}/docs/03-理论完善稿.md`, task: `Completeness check of 03-理论完善稿.md. (1) The result tables must list every numbered result of every chapter (compare with ${F}/digest_all.md and the chapters; add missing rows; remove rows for results that do not exist); (2) every 【需作者补充定义】 result and every 猜想 must appear in "尚未解决的问题" with what is needed; (3) the chapter paragraphs in "导言" must match the chapters' own summaries (main results, corrections, open items); (4) the counts in the summary table at the top must match the label counts you get from the chapters (count them; definitions without labels are not counted); (5) relative links chapters/chK.md must be correct.` },
}
function crit2Prompt(id) {
  const c = CRITICS2[id]
  return `${CTX}
${ZH}
TASK ${id}: you are the second, coverage-focused critic of ${c.doc} (a first critic already checked faithfulness and numbers; do not undo its fixes without evidence). ${c.task}
Edit ${c.doc} directly (minimal, precise edits; keep the format). Return the structured result listing every finding and the fix you applied; list in unresolved what you could not settle.${EXTRA[id] ? '\nNOTES FROM THE MAIN SESSION: ' + EXTRA[id] : ''}`
}
const XDOC = `${CTX}
${ZH}
TASK xdoc: cross-document consistency check of the four deliverables ${F}/docs/01-对照审计.md, 02-新主张核验.md, 03-理论完善稿.md and 04-v2.0修改清单.md (all in ${F}/docs/), against the chapters ${F}/ch1.md .. ch8.md.
For every review item, claim and v2.0 passage that appears in more than one document, the documents must agree: the same corrected numbers, the same status / verdict (or a stated reason for a difference), the same chapter result numbers, and compatible replacement texts (04 is the place for replacement texts; 01 and 02 may quote shorter versions but must not contradict 04). Also check every link between documents (relative paths such as chapters/ch3.md, 02-新主张核验.md) and that every script path scripts/<dir>/<file>.py exists as ${SCR}/<dir>/<file>.py.
Fix contradictions directly in the document that is wrong (minimal edits). After your edits, the count line at the top of 01, 02 and 04 ("共 N 条。…统计：…") must still match the summary table; if you change a status, verdict or type, update both the section and the summary-table row. Return the structured result (doc_path = "${F}/docs/", findings with location given as "<document>: <section>").${EXTRA.xdoc ? '\nNOTES FROM THE MAIN SESSION: ' + EXTRA.xdoc : ''}`
const README_CRIT = `${CTX}
${ZH}
TASK readme: adversarial check of ${F}/README.md, the entry page of docs/v2/ (Chinese), against the chapters ${F}/ch1.md .. ch8.md, the four documents in ${F}/docs/ (01-对照审计.md, 02-新主张核验.md, 03-理论完善稿.md, 04-v2.0修改清单.md) and the v2.0 outline /home/user/4D-CTF/docs/v2/source/4D-CTF_v2.0_完整理论总纲.md. Another agent is editing the four documents at the same time (cross-document consistency); read them, but do not edit them.
Check every sentence of sections 1-4, 7 and 8:
(1) every number must be an exact copy of the chapters or documents; counts (37 items and their status distribution, number of claims and verdict distribution, 189 results and the label counts, number of change-list entries and type distribution, 142 runnable scripts and 12 imported helper modules) must match what you count in the documents and in ${SCR}/stage/docs/v2/scripts/ (a *.py with a same-name *.log is runnable);
(2) every cited result (第 K 章 定理 K.n and so on) must exist with that number and kind, and must say what the README says. No overclaiming relative to its status label: a 【数值支持，未证明】 result must not be called proved, a 猜想 must not be called a theorem, and a theorem with hypotheses must not be stated unconditionally;
(3) every v2.0 location in the table of section 4 (§x.y 第 k 条, §8 第 k 行 and so on; the documents count the bullets of a section in order as 第 k 条) must point at the passage that contains the quoted v2.0 text, and the quoted text must be in the outline;
(4) each correction must agree with the chapter and with 02/04 (same numbers, same verdict);
(5) the 17 author items in section 8 must match the 【需作者补充定义】 results of the chapters exactly (number, kind, what the author must supply);
(6) relative links must resolve inside docs/v2/: chapters/chK.md, 01-对照审计.md … 04-v2.0修改清单.md, source/…, scripts/<dir>/<file>.py (exists as ${SCR}/stage/docs/v2/scripts/<dir>/<file>.py), reports/<file>.md (exists as ${SCR}/stage/docs/v2/reports/<file>.md), workflows/.
Fix every problem directly in ${F}/README.md (minimal, precise edits; keep the structure, the tables and the plain Chinese style). Do not edit any other file. Return the structured result (doc_path = "${F}/README.md").${EXTRA.readme ? '\nNOTES FROM THE MAIN SESSION: ' + EXTRA.readme : ''}`
function critPrompt(id) {
  const c = CRITICS[id]
  return `${CTX}
${ZH}
TASK ${id}: you are the adversarial critic of ${c.doc}. ${c.task}
Fix every problem directly in ${c.doc} (minimal, precise edits; keep the format). Return the structured result listing every finding and the fix you applied; list in unresolved what you could not settle.${EXTRA[id] ? '\nNOTES FROM THE MAIN SESSION: ' + EXTRA[id] : ''}`
}

const phase = args.phase
const keys = args.keys
log(`phase ${phase}: ${keys.join(', ')}`)
let out
if (phase === 'consistency') {
  out = await parallel(keys.map(k => () => agent(consPrompt(k), { label: `cons:ch${k}`, phase: 'Consistency', schema: CONS_SCHEMA }).then(r => ({ key: `ch${k}`, result: r }))))
} else if (phase === 'docs') {
  out = await parallel(keys.map(k => () => agent(docPrompt(k), { label: `doc:${k}`, phase: 'Docs', schema: DOC_SCHEMA }).then(r => ({ key: k, result: r }))))
} else if (phase === 'critic') {
  out = await parallel(keys.map(k => () => agent(critPrompt(k), { label: `critic:${k}`, phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: k, result: r }))))
} else if (phase === 'critic2') {
  out = await parallel(keys.map(k => () => agent(crit2Prompt(k), { label: `critic2:${k}`, phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: k, result: r }))))
} else if (phase === 'critic_seq') {
  // first critic then coverage critic for the same document, sequentially; documents in parallel
  out = await pipeline(keys, k => agent(critPrompt('c' + k), { label: `critic:c${k}`, phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: 'c' + k, result: r })),
    (prev, k) => agent(crit2Prompt('k' + k), { label: `critic2:k${k}`, phase: 'Critic', schema: CRIT_SCHEMA }).then(r => [prev, { key: 'k' + k, result: r }]))
  out = out.filter(Boolean).flat()
} else if (phase === 'final') {
  out = await parallel([
    () => agent(XDOC, { label: 'xdoc', phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: 'xdoc', result: r })),
    () => agent(README_CRIT, { label: 'readme', phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: 'readme', result: r })),
  ])
} else if (phase === 'xdoc') {
  out = [await agent(XDOC, { label: 'xdoc', phase: 'Critic', schema: CRIT_SCHEMA }).then(r => ({ key: 'xdoc', result: r }))]
} else {
  throw new Error('unknown phase ' + phase)
}
return out
