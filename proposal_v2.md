# Causal-MCP: 面向可发表 SCI 论文的孟德尔随机化自动化平台提案 v2.0

> 版本日期：2026-06-15  
> 项目位置：`R:\project\Mendelian_randomization`  
> 核心目标：将当前 MR 自动化原型升级为具备真实数据验证、方法对比、可信 LLM 解释和临床转化案例的可发表生信软件/方法应用论文项目。

---

## 一、项目重新定位

### 1.1 工作标题

**Causal-MCP: an LLM-agent-ready platform for reproducible, large-scale Mendelian randomization, multi-omics causal inference, and drug-target prioritization**

中文表述：

**Causal-MCP：面向大模型 Agent 的可复现孟德尔随机化、多组学因果推断与药物靶点优先级平台**

### 1.2 论文类型定位

本项目不再只定位为“MR 自动化 demo”，而定位为一篇**生物信息学软件 + 方法评估 + 转化应用案例**论文。

优先投稿类型：

| 类型 | 可行性 | 说明 |
|------|--------|------|
| 生信软件/平台论文 | 高 | 重点证明易用性、准确性、速度、可复现性、真实数据适用性 |
| 方法应用论文 | 中-高 | 通过 50+ 基因-疾病对和新靶点发现支撑 |
| 纯 MR 实证论文 | 中 | 可作为子案例，但不足以承载整个平台创新 |
| 纯统计方法论文 | 低 | 当前没有新的 MR 估计器或理论证明 |

### 1.3 一句话创新主张

Causal-MCP 将标准 MR、敏感性分析、多组学 QTL、批量药物靶点筛选和 STROBE-MR 报告生成封装为可由 LLM Agent 调用的 MCP 工具链，并通过 Web Server 提供低门槛交互界面，在真实 GWAS/QTL 数据上实现比传统 R 工作流更易用、可复现且可审计的因果分析。

### 1.4 核心科学问题

1. Causal-MCP 能否在真实 GWAS 数据上复现主流 MR 工具的结果？
2. Causal-MCP 是否比 TwoSampleMR、MR-Base、MendelianRandomization R 包更易上手、更快或更稳定？
3. Causal-MCP 在跨人种、稀有变异、小样本 GWAS、多组学 QTL 场景中是否具有泛化能力？
4. LLM 生成的 MR 解释是否可信，能否被结构化证据和专家评分约束？
5. Causal-MCP 是否能产出具有临床转化价值的新候选靶点？

---

## 二、v2 核心新增模块

### 2.1 Web Server 与用户手册

当前 Web 前端已有研究设计、MR 分析、报告面板和高级分析入口，但仍偏开发演示。v2 需要补齐“普通生物医学研究者可上手”的产品层。

新增内容：

- 一键启动 Web Server：
  - 后端 MCP/HTTP 服务
  - 前端 React Web UI
  - Docker Compose 部署
  - 示例数据自动加载
- 用户手册：
  - 5 分钟快速开始
  - 标准两样本 MR 教程
  - 药物靶点 MR 教程
  - pQTL/mQTL 多组学教程
  - 批量分析教程
  - 结果解释与常见错误
- 示例项目：
  - BMI -> CHD
  - LDL-C -> CHD
  - CRP -> RA
  - PCSK9 protein -> CHD
  - IL6R / APOB / CETP 等药物靶点示例

用户体验目标：

| 指标 | 目标 |
|------|------|
| 首次运行时间 | < 10 分钟完成安装与示例分析 |
| 无代码用户 | 可通过 Web UI 完成完整 MR |
| 有代码用户 | 可导出 R/Python/JSON 脚本复现 |
| 报告生成 | 一键生成 STROBE-MR 风格 Markdown/HTML |

### 2.2 MR 方法完整性与对比实验

当前已有：

- IVW fixed effect
- IVW multiplicative random effects
- MR-Egger
- Weighted median
- Weighted mode
- Steiger directionality
- heterogeneity / pleiotropy / leave-one-out
- MVMR、bidirectional MR、Phe-MR、drug-target MR 初步实现

v2 需补齐：

| 方法 | 优先级 | 实现策略 |
|------|--------|----------|
| MR-PRESSO | 高 | 优先 R subprocess 调用 `MRPRESSO`，后续考虑 Python 实现 |
| MR-RAPS | 高 | R 包 `mr.raps` 或 Python 近似实现 |
| Simple mode / weighted mode 完整 QC | 中 | 与 TwoSampleMR 对齐 |
| Wald ratio | 高 | 单 SNP 场景必须独立输出 |
| Maximum likelihood | 中 | 对齐 MendelianRandomization |
| Robust adjusted profile score | 高 | 小样本/弱工具场景重要 |
| Contamination mixture / ConMix | 中 | 多效性鲁棒性 |
| cML-MA | 中 | 无效 IV 场景 |
| coloc / SuSiE coloc | 高 | 药物靶点 MR 必备 |
| mediation MR | 高 | 支持暴露-中介-结局链条 |

对比工具：

- TwoSampleMR
- MR-Base Web/API
- MendelianRandomization R 包
- MR-PRESSO
- MR-RAPS
- coloc / coloc.susie

对比指标：

| 维度 | 指标 |
------|------|
| 结果一致性 | beta、SE、P 值、OR、95% CI、方向一致率、显著性一致率 |
| SNP 匹配率 | 暴露 SNP 数、结局匹配 SNP 数、harmonised SNP 数、回文 SNP 移除比例 |
| 运行速度 | 单任务耗时、批量任务总耗时、缓存命中后耗时 |
| 假阳性率 | null simulation 下 P<0.05 / FDR<0.05 比例 |
| 统计功效 | simulated causal effect 下检出率 |
| 稳健性 | 弱工具、多效性、样本重叠、异质性场景表现 |
| 易用性 | 步骤数、代码行数、用户完成时间、错误率 |

预期论文图表：

- Figure 1：Causal-MCP 架构图
- Figure 2：Web UI 与 Agent workflow
- Figure 3：与主流工具结果一致性散点图/ Bland-Altman 图
- Figure 4：运行时间与 SNP 匹配率对比
- Figure 5：模拟实验下假阳性率与统计功效

### 2.3 大规模真实数据验证与泛化性

v2 增加真实数据评估集，避免只靠 demo 数据。

#### 2.3.1 50+ 基因-疾病对批量测试

候选任务：

- 药物靶点基因 -> 疾病
- pQTL / eQTL / mQTL -> 疾病
- 经典阳性对照与阴性对照混合

建议基因类别：

| 类别 | 示例 |
|------|------|
| 心血管靶点 | PCSK9, APOB, CETP, HMGCR, LPA, ANGPTL3 |
| 炎症/免疫 | IL6R, TNF, JAK2, TYK2, CCR5 |
| 代谢 | GLP1R, GCK, SLC30A8, FTO |
| 神经/精神 | APP, BACE1, TREM2, APOE, DRD2 |
| 肿瘤/免疫治疗 | PDCD1, CTLA4, CD274, EGFR |

疾病结局：

- coronary heart disease
- myocardial infarction
- stroke
- type 2 diabetes
- rheumatoid arthritis
- inflammatory bowel disease
- Alzheimer disease
- Parkinson disease
- depression
- breast cancer / lung cancer / colorectal cancer

输出：

- `benchmark/gene_disease_pairs.tsv`
- `results/benchmark_50_pairs/*.json`
- `results/tables/real_world_validation_summary.csv`
- `results/figures/batch_validation_heatmap.pdf`

#### 2.3.2 跨人种验证

必须覆盖：

- European GWAS
- East Asian GWAS

可扩展：

- African / South Asian / Hispanic, 若数据可得

关键指标：

- 同一暴露-结局在不同人种中的方向一致性
- 工具 SNP 可迁移比例
- LD clumping 后 SNP 保留率
- 效应大小异质性
- meta-analysis 合并结果

#### 2.3.3 稀有变异与小样本 GWAS 鲁棒性

测试场景：

- 工具变量数量 < 10
- 单 SNP / 少 SNP Wald ratio
- 弱工具 F-stat 接近 10
- 低 MAF / 稀有变异
- 小样本 outcome GWAS

应输出：

- 自动方法推荐是否合理
- Wald ratio / exact CI 是否可用
- MR-Egger 是否自动禁用或标记不稳定
- 报告中是否出现质量警告

### 2.4 多组学扩展

v2 将 Causal-MCP 从 GWAS-only MR 扩展为 multi-omics causal inference 平台。

新增数据类型：

| 数据 | 用途 |
|------|------|
| eQTL | 基因表达 -> 疾病 |
| pQTL | 蛋白水平 -> 疾病，药物靶点优先级 |
| mQTL | DNA 甲基化 -> 基因表达/蛋白/疾病 |
| metabolite QTL | 代谢物 -> 疾病 |

新增工具：

```text
search_qtl
fetch_qtl
map_qtl_to_gene
run_qtl_mr
run_colocalization
run_mediation_mr
multi_exposure_mr
multi_outcome_mr
omics_chain_mr
drug_target_prioritization
```

多组学分析链示例：

```text
mQTL -> methylation site
  -> eQTL / gene expression
  -> pQTL / protein abundance
  -> disease outcome
  -> druggability / known drugs
```

重点论文案例：

- mQTL -> gene expression -> protein -> CHD
- pQTL -> disease with coloc support
- multi-exposure MR: LDL-C + HDL-C + TG -> CHD
- multi-outcome MR: one target -> efficacy outcomes + safety outcomes

### 2.5 LLM 解释可信度评估

当前平台已有 LLM/自然语言解释接口，但论文中必须证明“解释靠谱”，不能只展示好看的文字。

新增机制：

1. 结构化证据约束：
   - LLM 只能基于 JSON 结果解释
   - 每一句结论绑定对应字段：beta、SE、P、CI、Q、Egger intercept、PRESSO、Steiger、coloc PP.H4
   - 禁止没有证据的机制推断

2. 可信度评分：
   - statistical confidence
   - robustness confidence
   - biological plausibility
   - translational relevance
   - overall claim strength

3. 专家评估：
   - 至少 2 名生信/流行病学研究者盲评
   - 评分维度：准确性、完整性、保守性、是否过度推断、是否符合 STROBE-MR

4. 自动审计：
   - citation/field grounding 检查
   - hallucination checklist
   - contradiction detection
   - “claim ladder”: observation -> statistical result -> interpretation -> manuscript claim

评估指标：

| 指标 | 定义 |
|------|------|
| factual accuracy | LLM 陈述与结构化结果一致比例 |
| overclaim rate | 将关联夸大为确定因果/临床建议的比例 |
| missing limitation rate | 未提及关键局限性的比例 |
| expert agreement | 专家评分均值与一致性 |
| correction gain | 使用证据约束后错误率下降幅度 |

预期图表：

- LLM 解释准确率柱状图
- 有/无 grounding 的错误率对比
- 专家评分雷达图

### 2.6 临床转化价值与新靶点发现

v2 应加入一个“可写进摘要”的发现型案例，而不仅是平台功能展示。

目标：

- 用 Causal-MCP 在 50+ 基因-疾病对中筛选候选靶点
- 输出 3-5 个高优先级靶点
- 至少 1 个靶点作为重点案例深入分析

优先级评分：

```text
total score = MR evidence + coloc support + instrument strength
            + cross-ancestry consistency + safety Phe-MR
            + druggability + novelty
```

推荐证据链：

1. cis-pQTL / cis-eQTL 显著
2. MR 主结果显著
3. MR-Egger / weighted median 方向一致
4. 无明显水平多效性
5. coloc PP.H4 >= 0.7 或 0.8
6. Phe-MR 安全性扫描无强风险信号
7. DrugBank / ChEMBL / Open Targets 支持可成药性
8. 文献中未被充分验证，具有新颖性

输出：

- `results/tables/target_prioritization_ranked.csv`
- `results/figures/target_evidence_map.pdf`
- `case_studies/novel_target_case.md`

---

## 三、系统架构 v2

```text
                 ┌──────────────────────────────────────┐
                 │          Web Server / Web UI          │
                 │  Study wizard | Batch jobs | Reports  │
                 │  Benchmark dashboard | Tutorials      │
                 └──────────────────┬───────────────────┘
                                    │
                 ┌──────────────────▼───────────────────┐
                 │             Causal-MCP Server          │
                 │  MCP tools + optional REST bridge      │
                 │  session tracking + provenance log     │
                 └──────────────────┬───────────────────┘
                                    │
        ┌───────────────────────────┼───────────────────────────┐
        │                           │                           │
┌───────▼────────┐        ┌─────────▼─────────┐       ┌─────────▼─────────┐
│ Data connectors │        │ MR analysis engine │       │ Report/LLM engine │
│ GWAS/QTL/cache  │        │ IVW/Egger/RAPS/... │       │ grounded narrative │
│ OpenGWAS/QTL    │        │ coloc/MVMR/Phe-MR  │       │ confidence audit   │
└───────┬────────┘        └─────────┬─────────┘       └─────────┬─────────┘
        │                           │                           │
┌───────▼───────────────────────────▼───────────────────────────▼────────┐
│                 Reproducibility and Benchmark Layer                     │
│  Docker | fixed configs | benchmark datasets | CI tests | result audit  │
└─────────────────────────────────────────────────────────────────────────┘
```

---

## 四、论文实验设计

### Experiment 1: 方法一致性 Benchmark

目的：证明 Causal-MCP 与主流工具结果一致。

设计：

- 20 个经典 exposure-outcome MR 任务
- 每个任务用 Causal-MCP、TwoSampleMR、MendelianRandomization 跑相同 harmonised 数据
- 对 beta、SE、P、CI、方向、显著性进行比较

成功标准：

- IVW beta 相关系数 > 0.99
- 方向一致率 > 95%
- 显著性一致率 > 90%
- 差异可解释为 harmonisation 或 clumping 策略差异

### Experiment 2: 性能与易用性 Benchmark

目的：证明 Causal-MCP 更易用、更快或更自动化。

设计：

- 单任务和批量任务运行时间
- 冷缓存 vs 热缓存
- 代码行数/操作步骤比较
- 新用户完成标准 MR 分析所需时间

成功标准：

- Web UI 用户可在 10 分钟内完成示例分析
- 批量任务热缓存速度明显优于重复手动 R 流程
- 生成报告和脚本导出的人工步骤显著减少

### Experiment 3: 模拟假阳性率与鲁棒性

目的：证明方法组合和质量控制不会制造过多假阳性。

设计：

- null causal effect
- true causal effect
- directional pleiotropy
- balanced pleiotropy
- weak instruments
- sample overlap
- small n / few SNPs

指标：

- type I error
- power
- bias
- RMSE
- coverage
- false discovery rate

### Experiment 4: 50+ 真实基因-疾病对泛化测试

目的：证明平台可扩展到真实高通量任务。

设计：

- 50-100 个 gene/protein-disease pairs
- 包含阳性、阴性和不确定对照
- 欧洲与东亚数据分层
- 输出批量报告和排名表

### Experiment 5: 多组学因果链与中介 MR

目的：证明平台不仅能跑 GWAS MR，还能跑 QTL multi-omics MR。

设计：

- pQTL -> disease
- mQTL -> expression/protein -> disease
- multi-exposure MR
- multi-outcome safety MR
- mediation MR

### Experiment 6: LLM 解释可信度评估

目的：证明 AI 解读不是不可控生成。

设计：

- 100 份 MR 结果生成解释
- 比较无约束 LLM vs grounded LLM
- 专家盲评与自动审计

### Experiment 7: 临床转化靶点发现案例

目的：给论文一个生物医学发现亮点。

设计：

- 从批量 pQTL/eQTL MR 结果中选择 top target
- 完整展示 MR、敏感性分析、coloc、Phe-MR safety、druggability、文献定位

---

## 五、预期论文结构

```text
Abstract
Introduction
  MR 自动化需求
  现有工具痛点
  LLM Agent 与 MCP 的机会
Methods
  Causal-MCP architecture
  MR methods
  Data sources
  Benchmark design
  LLM grounding and evaluation
  Target prioritization score
Results
  Platform and Web UI
  Method consistency with existing tools
  Speed/usability benchmark
  Simulation false-positive and robustness results
  50+ real-world gene-disease validation
  Multi-omics extension
  LLM interpretation reliability
  Novel/translational target case study
Discussion
  Strengths
  Limitations
  Clinical and research utility
  Future work
```

---

## 六、最低可发表版本与增强版本

### 6.1 最低可发表版本

必须完成：

- Web Server 可一键运行
- 用户手册和 3 个教程
- 与 TwoSampleMR/MendelianRandomization 的一致性 benchmark
- 20 个真实 MR 任务
- 50 个基因-疾病对批量测试
- pQTL 支持
- LLM 解释可信度评估
- 1 个药物靶点案例

### 6.2 强化版本

尽量完成：

- mQTL + mediation MR
- 东亚/欧洲跨人种系统比较
- MR-PRESSO、MR-RAPS、coloc.susie
- 稀有变异/小样本专门 benchmark
- 完整专家盲评
- Docker Compose + CI + demo dataset release

---

## 七、主要风险与缓解

| 风险 | 影响 | 缓解 |
|------|------|------|
| OpenGWAS API 限制或不稳定 | 批量测试受阻 | 本地缓存、分批下载、支持用户上传、本地示例数据 |
| 不同工具 harmonisation 策略不一致 | 结果差异难解释 | 固定同一 harmonised 输入后再比较算法输出 |
| pQTL/mQTL 数据格式不统一 | 多组学开发慢 | 先定义标准 QTL schema，再做适配器 |
| LLM 解释被审稿人质疑 | 创新点削弱 | grounding、审计、专家评分、错误率对比 |
| 新靶点不够新 | 临床转化亮点不足 | 输出“优先级靶点”而非过度声称新发现，结合文献定位 |
| 时间不足 | 无法完成所有增强项 | 以最低可发表版本为主线，增强项作为补充材料 |

---

## 八、结论

v2 的核心变化是：从“实现 MR 自动化工具”升级为“证明 Causal-MCP 在真实数据、主流工具对比、泛化性、LLM 可信解释和临床靶点发现上具有可发表价值”。  

最终论文不应只声称“平台能跑 MR”，而应证明：

1. Causal-MCP 跑得对；
2. Causal-MCP 跑得稳；
3. Causal-MCP 比传统流程更易用；
4. Causal-MCP 能扩展到真实大规模和多组学场景；
5. Causal-MCP 的 AI 解读可审计；
6. Causal-MCP 能产生可追踪的临床转化候选靶点。

这六点构成正式 SCI 投稿的主证据链。

