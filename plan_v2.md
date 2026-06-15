# Causal-MCP 开发与论文推进计划 v2.0

> 版本日期：2026-06-15  
> 预计投稿准备周期：3-4 个月  
> 当前状态：已有 MR MCP Server、React 前端、核心 MR 方法、基础测试；v2 目标是补齐可发表证据链。

---

## 总体目标

围绕用户提出的六类意见，v2 分为 6 条主线：

1. Web Server、使用说明、用户手册，确保易上手；
2. MR 方法完整性与主流工具对比实验；
3. 大规模真实数据验证与泛化性；
4. 多组学扩展；
5. LLM 解释可信度评估；
6. 临床转化价值与候选新靶点发现。

最终交付物包括：

- 可运行 Web Server
- 用户手册和教程
- benchmark 数据集与结果表
- 真实数据批量分析结果
- 多组学 MR 模块
- LLM 解释评估报告
- 药物靶点优先级案例
- SCI 论文初稿素材包

---

## Phase 0：项目整理与基线冻结（第 1 周）

### 目标

冻结当前 v1 功能，建立 v2 可复现实验目录，避免后续工程和论文结果混乱。

### 任务

| 任务 | 状态 | 输出 |
|------|------|------|
| 统一项目命名为 Causal-MCP | 待做 | README、UI、报告模板更新 |
| 建立 reproducibility 目录 | 待做 | `benchmark/`, `case_studies/`, `docs/`, `results/` |
| 建立配置文件体系 | 待做 | `configs/*.yaml` |
| 固定随机种子和版本记录 | 待做 | `environment.lock`, `run_metadata.json` |
| 清理 demo/mock 与真实模式边界 | 待做 | UI 明确显示 demo/real mode |
| 建立 CI 测试 | 待做 | GitHub Actions 或本地 pytest 脚本 |

### 建议目录

```text
mr_platform/
  docs/
    user_manual.md
    quick_start.md
    tutorials/
      two_sample_mr.md
      drug_target_mr.md
      batch_analysis.md
      multi_omics_mr.md
  benchmark/
    datasets/
    configs/
    scripts/
    results/
  case_studies/
    pcsk9_chd/
    novel_target/
  results/
    tables/
    figures/
    reports/
  configs/
    default.yaml
    benchmark.yaml
    real_data.yaml
```

### 验收标准

- `pytest` 通过；
- 一条命令可运行基础 demo；
- demo 数据和真实数据模式不会混淆；
- 所有后续实验都有固定配置文件。

---

## Phase 1：Web Server 与用户手册（第 1-3 周）

### 目标

让非程序用户也能在 5-10 分钟内完成一次 MR 分析。

### 工程任务

| 优先级 | 任务 | 输出 |
|--------|------|------|
| P0 | Web Server 一键启动 | `docker-compose.yml`, `start_server.ps1`, `start_server.sh` |
| P0 | 前端真实/模拟模式提示 | UI 状态条：Demo / OpenGWAS / Local Cache |
| P0 | 示例项目入口 | BMI->CHD、LDL->CHD、PCSK9->CHD |
| P0 | 分析进度可视化 | 数据加载、harmonise、IV 选择、MR、敏感性、报告 |
| P1 | 批量任务页面 | 上传 TSV 或选择内置 50 pairs |
| P1 | 结果下载中心 | JSON、CSV、Markdown、HTML、R/Python 脚本 |
| P1 | 错误提示优化 | JWT 缺失、SNP 不匹配、工具变量不足、API 限流 |
| P2 | 可视化增强 | scatter plot、funnel plot、LOO plot、target heatmap |

### 文档任务

| 文档 | 内容 |
|------|------|
| `docs/quick_start.md` | 安装、启动、完成第一个分析 |
| `docs/user_manual.md` | 完整功能说明和界面说明 |
| `docs/tutorials/two_sample_mr.md` | 标准 MR 教程 |
| `docs/tutorials/drug_target_mr.md` | 药物靶点 MR 教程 |
| `docs/tutorials/batch_analysis.md` | 50+ 批量任务教程 |
| `docs/tutorials/multi_omics_mr.md` | pQTL/mQTL 多组学教程 |
| `docs/faq.md` | 常见问题与统计解释 |

### 易用性测试

设计 3 个用户任务：

1. 新用户完成 BMI->CHD；
2. 上传一个 exposure-outcome pair 表并批量运行；
3. 导出报告和复现脚本。

记录：

- 完成时间；
- 点击/步骤数；
- 是否需要命令行；
- 错误次数；
- 主观易用性评分。

### 验收标准

- 新用户按文档可完成示例分析；
- Web UI 可明确告诉用户当前使用 demo 数据还是真实数据；
- 所有关键结果可下载；
- 至少 3 个教程可直接复现。

---

## Phase 2：MR 方法完整性与主流工具对比（第 2-6 周）

### 目标

证明 Causal-MCP 与主流 MR 工具结果一致，并在自动化、速度、易用性上具有优势。

### 方法补充任务

| 方法 | 优先级 | 任务 |
|------|--------|------|
| Wald ratio | P0 | 单 SNP MR 输出，精确处理少 SNP 场景 |
| MR-PRESSO | P0 | R subprocess 调用，输出 global/outlier/distortion test |
| MR-RAPS | P0 | R 包或 Python 实现，弱工具场景 benchmark |
| Maximum likelihood | P1 | 对齐 MendelianRandomization |
| Simple mode | P1 | 与 TwoSampleMR 输出一致 |
| coloc | P0 | coloc.abf 最小可用版本 |
| coloc.susie | P2 | 若时间允许 |
| cML-MA / ConMix | P2 | 作为增强项 |

### 对比实验设计

#### 2.1 结果一致性

对比对象：

- Causal-MCP
- TwoSampleMR
- MendelianRandomization
- MR-PRESSO
- MR-RAPS

任务：

- 20 个经典 exposure-outcome pairs；
- 使用相同 harmonised 输入；
- 输出各方法 beta、SE、P、CI。

输出文件：

```text
benchmark/results/method_consistency_raw.csv
benchmark/results/method_consistency_summary.csv
results/figures/method_beta_correlation.pdf
results/figures/method_bland_altman.pdf
```

#### 2.2 SNP 匹配率

记录：

- exposure top hits 数量；
- outcome association 匹配数量；
- harmonised SNP 数量；
- palindromic 移除数量；
- proxy SNP 使用数量；
- final IV 数量。

#### 2.3 运行速度

场景：

- 单任务冷缓存；
- 单任务热缓存；
- 20 任务批量；
- 50+ 任务批量。

记录：

- total time；
- data fetch time；
- harmonisation time；
- MR calculation time；
- report generation time。

#### 2.4 假阳性率与功效

模拟场景：

| 场景 | 目的 |
------|------|
| null effect | 假阳性率 |
| true effect | statistical power |
| directional pleiotropy | MR-Egger / PRESSO 检测 |
| balanced pleiotropy | IVW 稳健性 |
| weak IV | MR-RAPS 优势 |
| few SNPs | Wald ratio / exact warning |
| sample overlap | 偏倚警告 |

输出：

```text
benchmark/results/simulation_type1_power.csv
results/figures/type1_error_by_method.pdf
results/figures/power_by_method.pdf
```

### 成功标准

- IVW 与主流工具 beta 相关 > 0.99；
- 主效应方向一致率 > 95%；
- 显著性一致率 > 90%；
- null simulation 假阳性率接近设定 alpha；
- Causal-MCP 自动化步骤数显著少于传统 R 手动流程。

---

## Phase 3：真实数据大规模验证与泛化性（第 4-9 周）

### 目标

用真实数据证明 Causal-MCP 可以支撑大规模、跨疾病、跨人种分析。

### 3.1 构建 50+ 基因-疾病对

任务：

| 优先级 | 内容 |
|--------|------|
| P0 | 创建 `benchmark/datasets/gene_disease_pairs.tsv` |
| P0 | 至少 50 对 gene/protein-disease |
| P0 | 每对记录 exposure QTL、outcome GWAS、population、expected evidence |
| P1 | 加入阳性/阴性/不确定标签 |
| P1 | 加入 known drug / novelty 注释 |

字段建议：

```text
pair_id
gene
exposure_type
exposure_dataset
outcome_trait
outcome_dataset
population
expected_direction
known_drug
positive_control
notes
```

### 3.2 欧洲 / 东亚跨人种验证

任务：

- 收集 EUR 与 EAS 可用 GWAS/QTL；
- 对同一 gene-disease pair 分别运行；
- 比较效应方向、工具 SNP 重叠、LD 后保留率；
- 输出跨人种一致性评分。

输出：

```text
results/tables/cross_ancestry_summary.csv
results/figures/cross_ancestry_effects.pdf
```

### 3.3 稀有变异、小样本鲁棒性

测试集合：

- 工具变量 < 10；
- 单 SNP；
- F-stat 低；
- outcome 小样本；
- 低 MAF 变异。

平台行为要求：

- 自动切换或推荐 Wald ratio / MR-RAPS；
- 禁用不适合的方法并说明原因；
- 报告质量警告；
- 不输出夸大的 LLM 结论。

### 3.4 批量运行系统

新增脚本：

```text
benchmark/scripts/run_batch_pairs.py
benchmark/scripts/summarize_batch_results.py
benchmark/scripts/plot_batch_results.py
```

### 成功标准

- 50+ pairs 可自动批量运行；
- 每个 pair 有 JSON、CSV、报告和 QC；
- 至少完成 EUR/EAS 的子集比较；
- 批量结果可复现。

---

## Phase 4：多组学扩展（第 6-11 周）

### 目标

让平台从 GWAS-only MR 扩展到 pQTL、mQTL、eQTL 和中介 MR。

### 4.1 标准 QTL 数据模型

定义统一 schema：

```text
qtl_id
omics_type
gene
probe_id
rsid
chr
pos
effect_allele
other_allele
eaf
beta
se
p
n
tissue
population
cis_trans
source
```

### 4.2 新增工具

| 工具 | 优先级 | 功能 |
|------|--------|------|
| `search_qtl` | P0 | 搜索 pQTL/eQTL/mQTL |
| `fetch_qtl` | P0 | 获取标准化 QTL |
| `run_qtl_mr` | P0 | QTL -> disease MR |
| `run_colocalization` | P0 | coloc.abf |
| `mediation_mr` | P0 | two-step MR / delta method |
| `multi_exposure_mr` | P1 | 多暴露联合 MR |
| `multi_outcome_mr` | P1 | 多结果/安全性 MR |
| `omics_chain_mr` | P2 | mQTL->eQTL->pQTL->disease 链条 |

### 4.3 数据源优先级

| 数据类型 | 优先数据源 |
|----------|------------|
| pQTL | UKB-PPP, deCODE, INTERVAL, SCALLOP |
| eQTL | GTEx, eQTLGen |
| mQTL | GoDMC, ARIES |
| disease GWAS | OpenGWAS, FinnGen, GWAS Catalog |

### 4.4 分析案例

最低完成：

- PCSK9 pQTL -> CHD；
- IL6R pQTL/eQTL -> RA or CHD；
- LDL/HDL/TG multi-exposure -> CHD；
- methylation -> gene/protein -> disease 中介示例，若数据可得。

### 成功标准

- pQTL MR 可稳定运行；
- coloc 最小版本可用；
- mediation MR 有示例；
- 多暴露/多结果至少有一个真实案例。

---

## Phase 5：LLM 解释可信度评估（第 8-12 周）

### 目标

证明平台中的 LLM 解释可审计、可信、不过度推断。

### 5.1 Grounded Interpretation 机制

每条解释必须绑定结构化字段：

```text
claim_id
claim_text
evidence_fields
statistical_support
limitations
confidence_score
```

实现：

- `interpret_results` 输出 JSON + narrative；
- 每个自然语言结论附证据来源；
- 低质量 MR 自动降低 confidence；
- 禁止生成临床治疗建议。

### 5.2 自动审计

新增工具：

```text
audit_llm_interpretation
score_claim_grounding
detect_overclaim
check_strobe_mr_compliance
```

### 5.3 专家评估

准备 50-100 个解释样本：

- 经典正结果；
- 阴性结果；
- 多效性强；
- 弱工具；
- 小样本；
- coloc 支持/不支持。

专家评分维度：

| 维度 | 评分 |
|------|------|
| 事实准确性 | 1-5 |
| 统计解释正确性 | 1-5 |
| 局限性完整性 | 1-5 |
| 是否过度推断 | 1-5 |
| 临床表达谨慎性 | 1-5 |

输出：

```text
results/tables/llm_eval_scores.csv
results/figures/llm_grounding_error_rate.pdf
```

### 成功标准

- grounded LLM 错误率低于无约束 LLM；
- overclaim rate 明显下降；
- 专家平均评分达到可接受标准；
- 所有报告都有 confidence 和 limitation。

---

## Phase 6：临床转化靶点发现（第 10-15 周）

### 目标

用 Causal-MCP 找到并展示 1 个有转化潜力的候选靶点。

### 6.1 靶点优先级评分

评分组成：

| 证据 | 分值 |
|------|------|
| MR 主效应 | 25 |
| 多方法一致性 | 15 |
| coloc 支持 | 20 |
| 工具变量强度 | 10 |
| 跨人种一致性 | 10 |
| Phe-MR 安全性 | 10 |
| 可成药性 | 10 |

总分 100。

### 6.2 筛选流程

```text
50+ gene-disease pairs
  -> cis-QTL instrument selection
  -> MR
  -> sensitivity analysis
  -> coloc
  -> Phe-MR safety scan
  -> druggability annotation
  -> literature novelty check
  -> top target case study
```

### 6.3 输出

```text
results/tables/target_prioritization_ranked.csv
results/tables/top_target_evidence.csv
results/figures/target_prioritization_heatmap.pdf
case_studies/novel_target_case.md
case_studies/novel_target_report.html
```

### 成功标准

- 至少 3 个 high-priority targets；
- 至少 1 个完整 case study；
- 不能夸大为“已验证治疗靶点”，应表述为“genetically supported candidate target”。

---

## Phase 7：论文材料整合（第 13-16 周）

### 目标

将工程结果、benchmark、真实数据分析、图表和案例整理为论文初稿。

### 论文图表计划

| 图 | 内容 |
|----|------|
| Figure 1 | Causal-MCP 架构 |
| Figure 2 | Web UI 和 LLM Agent workflow |
| Figure 3 | 与主流工具结果一致性 |
| Figure 4 | 速度、SNP 匹配率、易用性对比 |
| Figure 5 | 模拟实验假阳性率和功效 |
| Figure 6 | 50+ 真实 gene-disease 批量验证 |
| Figure 7 | 多组学/中介 MR 案例 |
| Figure 8 | LLM 解释可信度评估 |
| Figure 9 | 临床靶点优先级案例 |

### 表格计划

| 表 | 内容 |
|----|------|
| Table 1 | Causal-MCP 与现有工具功能对比 |
| Table 2 | benchmark 数据集 |
| Table 3 | 方法一致性统计 |
| Table 4 | 50+ gene-disease pairs 总结 |
| Table 5 | LLM 专家评分 |
| Table 6 | top drug targets |

### 文稿任务

| 章节 | 负责人/状态 |
|------|-------------|
| Introduction | 待写 |
| Methods: platform | 待写 |
| Methods: MR methods | 待写 |
| Methods: benchmark | 待写 |
| Results: UI/platform | 待写 |
| Results: benchmark | 待写 |
| Results: real data | 待写 |
| Results: LLM evaluation | 待写 |
| Results: target case | 待写 |
| Discussion | 待写 |

---

## 时间表

| 周期 | 主要目标 | 关键产物 |
|------|----------|----------|
| 第 1 周 | 项目整理、v2 目录、配置冻结 | reproducibility layout |
| 第 1-3 周 | Web Server + 用户手册 | docs + one-click server |
| 第 2-6 周 | 方法补齐 + 主流工具对比 | method benchmark |
| 第 4-9 周 | 50+ 真实数据和跨人种验证 | real-world validation |
| 第 6-11 周 | pQTL/mQTL/中介 MR | multi-omics module |
| 第 8-12 周 | LLM 可信度评估 | LLM audit results |
| 第 10-15 周 | 靶点发现案例 | target case study |
| 第 13-16 周 | 论文图表与初稿 | manuscript draft |

---

## 优先级取舍

如果时间不足，必须保留：

1. Web Server + 用户手册；
2. TwoSampleMR / MendelianRandomization 对比；
3. 50+ gene-disease batch；
4. pQTL drug-target MR；
5. LLM grounded evaluation；
6. 1 个靶点 case study。

可以延后：

- mQTL 完整支持；
- coloc.susie；
- rare variant 深度模型；
- 多用户权限；
- 完整 REST API；
- 所有跨人种大规模比较。

---

## 当前项目到 v2 的关键差距

| 差距 | 当前状态 | v2 目标 |
|------|----------|---------|
| Web 易用性 | 有前端 MVP | 一键启动 + 教程 + 示例项目 |
| 数据真实性 | demo/cache/API 混合 | 真实 OpenGWAS/QTL benchmark |
| 方法完整性 | 基础 MR 为主 | MR-PRESSO/RAPS/coloc/mediation |
| 对比实验 | 尚无系统对比 | 与主流工具定量比较 |
| 泛化性 | 少量内置 GWAS | 50+ pairs + EUR/EAS |
| 多组学 | 药物靶点雏形 | pQTL/mQTL/eQTL 标准支持 |
| LLM 可信度 | 有解释但未评估 | grounding + audit + expert review |
| 临床价值 | 示例型 | 靶点优先级和 case study |

---

## 最终验收清单

### 工程验收

- [ ] `pytest` 全部通过；
- [ ] Web Server 一键启动；
- [ ] Docker Compose 可运行；
- [ ] demo 和真实模式清楚区分；
- [ ] 结果可导出 JSON/CSV/HTML/Markdown/R/Python；
- [ ] benchmark 脚本可复现。

### 科研验收

- [ ] 至少 20 个经典 MR 任务对比；
- [ ] 至少 50 个 gene-disease pairs；
- [ ] 至少 1 个 EUR/EAS 跨人种子分析；
- [ ] 至少 1 个 pQTL 药物靶点案例；
- [ ] 至少 1 个 mediation 或 multi-exposure 案例；
- [ ] LLM 解释完成自动审计和专家评分；
- [ ] 论文主图和主表初版完成。

### 论文验收

- [ ] 摘要有明确发现和性能指标；
- [ ] Methods 可复现；
- [ ] Results 不只展示 UI，而有 benchmark 数据；
- [ ] Discussion 明确限制，不夸大临床结论；
- [ ] Supplementary 包含配置、数据列表、版本和脚本。

---

## 结论

v2 的执行原则是“能解决多少是多少，但优先解决审稿人最可能卡住的证据问题”。  

最高优先级不是继续堆功能，而是用系统 benchmark 和真实数据证明：

- Causal-MCP 的结果可靠；
- Causal-MCP 的流程更易用；
- Causal-MCP 能扩展到真实大规模任务；
- Causal-MCP 的 LLM 解释可审计；
- Causal-MCP 能产出有转化潜力的候选靶点。

只要这五条证据链成立，项目就从原型平台进入可投稿阶段。

