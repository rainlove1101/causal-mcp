# Causal-MCP 推进计划 v4.0 —— 面向投稿的论文修订计划

> 版本日期：2026-06-16
> 取代关系：承接 `plan_v3.md`（开发完成）与 `PAPER_EXPERIMENTS_PLAN.md`（补充实验）；本计划把**同行评审意见**转成可执行修订工作包。
> 关联：评审报告（Cowork 对话，2026-06-16）、`manuscript/Causal-MCP_manuscript_v2.md`。
> 目标：消除评审指出的"核心证据链空缺/循环论证 + 题文不符"，达到 software/methods 论文**可投稿**状态。
> 用法：与 plan_v3 相同，一次一个 RP（Revision Package），做完跑验收、回填 manuscript 对应小节、更新 `run_metadata.json`、贴回 Cowork。

---

## 0. 评审结论与本计划定位

评审给出 **Major Revision**。工程与可复现性（97 测试、冻结输入、IVW 对 R r=1.000）已达标；但论文新颖性几乎全押在"MCP/agent 封装"和"grounded 可审计解释"两点，而后者的评估存在方法学硬伤，且标题里 large-scale / LLM-agent / drug-target prioritization 三处主张超出现有证据。

**v4 第一原则：先补两条决定接收与否的证据链——(A) 真实 LLM 评估（去循环、加人工盲评）；(B) 真实 cis-pQTL + coloc 药靶。** 其余按"强化 → 打磨"推进。

### 评审问题 → 工作包映射

| 评审条目 | 严重度 | 工作包 | 修复的论文小节 |
|----------|--------|--------|----------------|
| M1 LLM 评估循环 + 未用真实模型 | 致命 | RP-1 | §2.7/§3.3, Abstract, Table 3 |
| M2 题文不符（large-scale / agent / 药靶） | 高 | RP-2, RP-11 | Title/Abstract, §3.5, Fig 7 |
| M3 MR-Egger 对 R 不一致(冻结输入下) | 高 | RP-3 | §2.3/§3.1, Table 1 |
| M4 MR-PRESSO 模拟失准 + 交叉验证 n=1 | 高 | RP-4 | §2.4/§3.2, Table 2 |
| M5 阳性对照召回 58% 偏弱 | 中-高 | RP-6 | §3.4 |
| M6 阴性对照 HDL→CHD 显著 + 缺 MVMR | 中-高 | RP-5 | §3.4, 新增 MVMR 结果 |
| M7 跨人种仅 1 对 + 量级差未释 | 中 | RP-7 (=MP-6) | §3.4 |
| M8 易用性/速度无数据 | 中 | RP-8 (=MP-1) | 新增 §3, Fig 4, Abstract |
| Minor（RE/FE切换、Steiger、demo/real、FDR、图、参考文献、front-matter） | 低-中 | RP-9, RP-10 | 多处 |

---

## 1. 三层优先级

```
Tier A —— 投稿阻断（必须做完才能投）
  RP-1  真实 LLM 评估 + 指标解耦 + 人工盲评        (M1)
  RP-2  真实 cis-pQTL + coloc 药靶 + 修正优先级评分 (M2 药靶)
  RP-3  修复 MR-Egger 与 R 不一致                  (M3)
  RP-4  MR-PRESSO 分布级交叉验证 + 校准修复         (M4)
  RP-11 标题/摘要回退 + 端到端 agent 案例           (M2 框架)

Tier B —— 强化（显著提升接收概率）
  RP-5  MVMR 演示 + 解决 HDL 阴性对照               (M6)
  RP-6  阳性对照召回诊断与增强                       (M5)
  RP-7  扩展跨人种 ≥5 对 + 效应量异质性讨论 (=MP-6)  (M7)
  RP-8  易用性/运行时 benchmark (=MP-1)             (M8)

Tier C —— 打磨（投稿前收尾）
  RP-9  方法学透明化（RE/FE、Steiger/I²_GX、demo/real、FDR）
  RP-10 图 1/2/4/7 (=MP-8) + 参考文献 + 作者/伦理/可用性声明
  (并入) MP-4 coloc vs R 验证；MP-5 中介真实案例；MP-7 grounding 消融/校准
```

依赖：RP-2 blockedBy MP-3 数据（pQTL 本地文件）；RP-11 agent 案例 blockedBy 无（可立即做）；RP-10 图依赖 RP-2/RP-8 结果。

---

## 2. Tier A 工作包（投稿阻断）

### RP-1 ｜重做 LLM 解释可信度评估（致命，最高优先）
**问题**：现评估默认 grounded=DeterministicBackend、control=UnconstrainedBackend（手写模板，注定 overclaim），且打分用的就是 grounding 自带的 `detect_overclaim`——指标与方法不独立，且很可能全程没用到真实 LLM；factual accuracy 两臂均 1.0 无区分度。

**要做**：
1. **真实模型双臂**：两臂都用真实 LLM（`AnthropicBackend`，`--use-anthropic`，key 经环境变量）。
   - **constrained 臂**：grounding 约束 prompt（只能引用证据字段 + 置信门控）。
   - **unconstrained 臂**：同模型、自由 prompt（"解读这些 MR 结果"），**不是手写模板**。
2. **指标与机制解耦**：over-claim 等不能只用 `detect_overclaim` 自评；引入：
   - 独立的**人工盲评**（≥2 名生信/流行病学评审，rubric 已有 `expert_rubric_template.csv`）作为**主**指标，报均值 + 一致性（Cohen's κ / ICC）。
   - 第三方/留出的自动检测（如用另一模型做 judge）作为辅证，与 grounding 的 `detect_overclaim` **分开报告**。
3. **统计严谨**：每个指标报率值 + 95% CI（Wilson/bootstrap）；说明有效样本（独立 case 数，不止 100 条渲染）；分类别（6 类）分层报告。
4. **新增脚本**：`benchmark/scripts/run_llm_eval_real.py`（双真实臂）、`benchmark/scripts/aggregate_expert_scores.py`（读回填评分 → κ/ICC → CSV）。

**文件**：`benchmark/scripts/run_llm_eval_real.py`, `aggregate_expert_scores.py`；`engine/grounding.py`（确保 AnthropicBackend 两种 prompt 模式可切换）。
**产物**：`results/tables/llm_eval_real.csv`（双臂 × 指标 × CI）、`results/tables/expert_scores_summary.csv`（含 κ/ICC）、`results/figures/llm_reliability.png`。
**验收**：(i) 两臂均为真实 LLM；(ii) 主结论由**独立人工评分**支撑（grounded overclaim 显著低于 unconstrained，报 CI 与 p）；(iii) 自动审计仅作辅助且明确声明其与 grounding 同源的局限。
**回填**：§2.7 评估设计、§3.3、Table 3（加 CI + 专家评分列）、Abstract（据真实结果改写，去循环表述）。
**注**：需 `ANTHROPIC_API_KEY` 与人工评审者；后者请尽早启动招募。

### RP-2 ｜真实 cis-pQTL + coloc 药靶 + 修正优先级评分（= MP-3 升级）
**问题**：题目承诺 drug-target prioritization，但当前 high-priority 命中的是 LDL-C/吸烟/BMI 等**风险因子**，且评分表里 coloc(20)/druggability(10) 列基本为 0——评分框架描述了但没真正用上。
**要做**：
1. 本地载入 cis 窗口 pQTL（deCODE / UKB-PPP，经 `data/qtl_sources.py`），对 `gene_disease_pairs.tsv` 的 18 个 `pqtl:` 对跑：cis-IV 选择 → harmonise → `drug_target_mr` → `run_colocalization`(PP.H4) → grounded interp。
2. **打通评分**：确保 coloc PP.H4 与 druggability 真正进入 100 分制（核对 `run_target_prioritization.py` 是否读取 coloc 列；当前为 0 说明未接上）。
3. 至少 1 个完整 case：PCSK9→CHD（已知阳性，coloc 应支持）+ 1 个对照（如 IL6R→RA）。
**文件**：`benchmark/scripts/run_drug_target_pqtl.py`、修订 `run_target_prioritization.py`；`case_studies/pcsk9_chd/`。
**产物**：`results/tables/drug_target_pqtl.csv`（β/p、PP.H4、各分项得分）、`results/figures/coloc_regional_PCSK9.png`、PCSK9 case study。
**验收**：≥2 个真实 cis-pQTL 靶点有 MR + PP.H4；优先级表里 coloc/druggability 列非零并影响排名；PCSK9 方向与药理一致、grounded `overclaim_detected=False`。
**回填**：§3.5 用真实 PCSK9/IL6R 替换 `[PENDING MP-3]`；Fig 7；Abstract 转化亮点。

### RP-3 ｜修复 MR-Egger 与 R 的不一致（冻结输入下 r=0.949、显著一致仅 62.5%）
**问题**：输入已冻结，差异只能来自实现；很可能缺 I²_GX 报告 / SIMEX 回归稀释校正，或 SE 公式差异。
**要做**：定位差异（逐 pair 比较 Causal-MCP vs R 的 Egger β/SE/intercept）；按 MendelianRandomization 对齐 SE；实现并报告 **I²_GX**，I²_GX 偏低时给出 **SIMEX** 校正或显式告警；重跑一致性 benchmark。
**文件**：`engine/mr_methods.py`（Egger SE / I²_GX / 可选 SIMEX）、`benchmark/scripts/compare_consistency.py`。
**验收**：冻结输入下 Egger β Pearson r ≥ 0.99 或差异有明确可解释来源（书面记录）；显著性一致率提升并解释残差。
**回填**：§2.3、§3.1、Table 1。

### RP-4 ｜MR-PRESSO 分布级交叉验证 + 校准修复
**问题**：模拟里 PRESSO global 在 balanced_pleiotropy / weak_iv 下检出=1.0（疑似把异质性/弱工具当多效性，假阳性高），而 directional_pleiotropy 下仅 0.339（与预期相反）；且与 R 的"一致"仅 n=1。
**要做**：
1. **分布级**比较 Python fallback vs R MRPRESSO：多次模拟（≥200 复制 × 各场景）比 global p、离群识别、corrected β 的分布一致性。
2. **诊断 directional 低检出**：核对 global RSS 零分布构造与 IVW 残差定义；修正使 directional 场景检出 > null。
3. **明确语义**：在正文区分 PRESSO global（异质性/离群）与 Egger 截距（定向多效性），不把高异质性检出包装成"定向多效性检出"。
**文件**：`engine/mr_presso.py`、`benchmark/scripts/validate_presso_vs_r.py`、`run_simulations.py`。
**验收**：directional_pleiotropy 检出 > null；与 R 在分布层面一致（report 相关/一致率）；正文表述与统计语义吻合。
**回填**：§2.4、§3.2、Table 2（澄清 PRESSO 行）。

### RP-11 ｜标题/摘要回退 + 端到端 agent 案例
**要做**：
1. 措辞：`large-scale` → `systematic / multi-pair`（或扩规模后再用）；`drug-target prioritization` 仅在 RP-2 完成后保留；明确"LLM-agent-ready"的证据边界。
2. **补一个真实 agent 案例**：一段从自然语言指令（如"评估 PCSK9 对冠心病是否有因果作用并做共定位"）→ agent 依次调用 MCP 工具 → 产出 grounded 报告的 transcript，作为 Box/Figure 2 的实证。
**文件**：`case_studies/agent_walkthrough.md`（transcript）；manuscript 标题/摘要编辑。
**验收**：标题主张均有对应实证；agent 案例可复述工具调用链。
**回填**：Title、Abstract、§3（新增 agent 案例）、Fig 2。

---

## 3. Tier B 工作包（强化）

### RP-5 ｜MVMR 演示 + 解决 HDL 阴性对照（M6）
平台已有 `multivariable_mr` 却无 MVMR 结果。跑 **LDL-C + HDL-C + TG → CHD** 的 MVMR：预期 HDL 边际显著（β=−0.18, p=6e-4）在校正 LDL/TG 后衰减，从而把"阴性对照异常"转成"单变量混杂、MVMR 纠正"的正面演示。
**文件**：`benchmark/scripts/run_mvmr_lipids.py`。**产物**：`results/tables/mvmr_lipids.csv` + forest 图。**验收**：报告条件 F 统计量；HDL 边际 vs 条件效应对比。**回填**：§3.4 新增 MVMR 段。

### RP-6 ｜阳性对照召回诊断与增强（M5）
列出 12 个阳性对照中**未召回的 5 个**，逐一给原因（功效/工具数/结局 GWAS 强度），尽量更换更强的 exposure/outcome GWAS 提升召回，或在正文坦诚说明并据此校准"召回率"的解读。
**产物**：`results/tables/positive_control_diagnosis.csv`。**回填**：§3.4。

### RP-7 ｜扩展跨人种 ≥5 对 + 效应量异质性讨论（= MP-6, M7）
扩到 ≥5 对 EUR/EAS；讨论 LDL→CAD 中 EAS(0.674) vs EUR(0.398) 量级差（单位/SD 标准化、winner's curse、人群 LD）；报方向一致率与 IV 可迁移率分布。
**产物**：`results/tables/cross_ancestry_summary.csv`（多行）、`results/figures/cross_ancestry_effects.png`。**回填**：§3.4。

### RP-8 ｜易用性/运行时 benchmark（= MP-1, M8）
冷/热缓存运行时、分段计时、工具步数 vs 手动 R 代码行数、报告/脚本导出人工步骤。
**产物**：`results/tables/usability_runtime.csv`、`results/figures/usability_runtime.png`。**回填**：新增 §3 易用性小节、Fig 4、Abstract 量化措辞。

---

## 4. Tier C 工作包（打磨）

### RP-9 ｜方法学透明化（Minor）
- **RE/FE**：默认同时报 fixed + multiplicative random effects；保留自动切换但在正文说明其逻辑与 I²>50% 阈值依据，去"黑箱"。
- **Steiger / I²_GX**：正文交代 Steiger 过滤与 Egger 的回归稀释处理。
- **demo vs real**：明确声明"本文所有真实数据结果均 real mode（OpenGWAS）"。
- **多重检验**：真实批量补 FDR/Bonferroni 说明。
**回填**：§2.2–2.4、§3.4。

### RP-10 ｜图与 front-matter（= MP-8）
Figure 1 架构、Figure 2 agent/web workflow、Figure 4 易用性（RP-8 后）、Figure 7 多组学/中介（RP-2/MP-5 后）；补全参考文献（年份卷期、Sun pQTL）、作者贡献、伦理/OpenGWAS 使用声明、competing interests、data/code availability。
**文件**：`benchmark/scripts/make_paper_figures.py`。**回填**：图清单去 `[PENDING]`、front/back matter。

### 并入的补充实验
- **MP-4** coloc vs R `coloc` 验证（≥3 loci，PP.H4 差<0.02）→ §2.5/§3.1。
- **MP-5** 真实中介 MR 案例 → §3.5/Fig 7。
- **MP-7** grounding 消融 + 置信度校准 → §3.3 + supplementary（与 RP-1 协同，增强可信度论证）。

---

## 5. 时间表（建议，单人；trial token 6/29 过期，依赖 token 的尽早）

| 周 | 内容 |
|----|------|
| 第 1 周 | RP-2（pQTL+coloc，依赖 token）、RP-7、RP-8（依赖 token，先跑） |
| 第 1-2 周 | RP-3（Egger 修复）、RP-4（PRESSO 校准）、RP-5（MVMR） |
| 第 2-3 周 | RP-1（真实 LLM 评估 + 启动人工盲评）、RP-11（agent 案例 + 措辞） |
| 第 3-4 周 | RP-6、RP-9、RP-10、MP-4/5/7；回填 manuscript v3、刷新 docx |
| 第 4 周 | 投稿门槛自检 + 内部定稿 |

人工盲评（RP-1）为外部依赖，第 1 周即启动招募，结果可在第 3-4 周并入。

---

## 6. 投稿门槛清单（Submission Gate）

**必须全部满足才投：**
- [ ] RP-1：两臂均真实 LLM；人工盲评（≥2 评审，报 κ/ICC）支撑 grounded 优势；自动审计与 grounding 解耦并声明局限；率值带 CI。
- [ ] RP-2：≥2 个真实 cis-pQTL 靶点有 MR + coloc PP.H4；优先级评分 coloc/druggability 列生效；PCSK9 case 完整。
- [ ] RP-3：Egger 与 R 一致（r≥0.99）或差异有书面可解释来源。
- [ ] RP-4：PRESSO directional 检出 > null 且与 R 分布级一致；正文语义正确。
- [ ] RP-11：标题/摘要无超主张；有 1 个真实 agent 端到端案例。
- [ ] RP-5：MVMR 结果在文；HDL 阴性对照得到解释。
- [ ] RP-8：易用性/运行时有数据支撑摘要措辞。
- [ ] RP-9/10：方法透明、Fig 1/2/4/7 齐、参考文献与 front-matter 完整。
- [ ] 全测试绿（含新增 RP 测试）；所有数字可由脚本一键复现。

**目标期刊（达门槛后定）**：首选 *Bioinformatics*（Application Note/原创）或 *GigaScience*（强调可复现 + 数据）；若 RP-1 人工盲评 + RP-2 转化案例足够强，可冲 *Genome Medicine*/*Genome Biology* software。

---

## 7. 风险

| 风险 | 缓解 |
|------|------|
| 人工盲评招募困难（RP-1 外部依赖） | 早启动；先用第二个独立 LLM 做 judge 作辅助，人工到位后替换为主指标 |
| pQTL 数据下载/格式（RP-2） | 优先 deCODE/UKB-PPP 公开 cis 文件；先 PCSK9 单点打通再扩 |
| token 6/29 过期 | 依赖 token 的 RP-2/7/8 第 1 周完成；必要时机构密钥续期 |
| PRESSO 校准修复影响既有数字（RP-4） | 修复后重跑 §3.2 并同步回填，保持一致 |
| ANTHROPIC_API_KEY 可用性（RP-1） | 无 key 时先完成数据集与人工盲评物料，key 到位再跑双臂 |

---

## 8. 结论

v4 把评审意见落成 11 个修订包，核心是补齐两条决定接收的证据链：**真实、去循环的 LLM 评估（RP-1）**与**真实 cis-pQTL + coloc 药靶（RP-2）**，并修复 Egger/PRESSO 两处方法学问题、回退超主张、补 MVMR/跨人种/易用性。完成投稿门槛清单即进入正式 SCI 投稿。
