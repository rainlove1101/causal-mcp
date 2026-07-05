# Causal-MCP — 论文补充实验执行方案（给 Claude Code）

> 目的：把 `manuscript/Causal-MCP_manuscript_v2.md` 里标注 `[PENDING MP-x]` 的实验补齐，使其达到高质量 SCI 投稿的完整证据链。
> 用法同 `CODE_EXECUTION_PLAN.md`：一次一个 MP，做完跑「验收命令」全绿、产出指定表/图，再把结果回填到 manuscript 对应小节并贴回 Cowork。
> 仓库根 `R:\project\Mendelian_randomization`，包在 `mr_platform/`。已有：23 MCP 工具、引擎全套、benchmark 脚本、97 测试。当前日期 2026-06-16；OpenGWAS token 2026-06-29 过期（MP-2/3/6 依赖，尽早跑）。

## 0. 通用 DoD
① 代码+单测；② `pytest -q` 全绿；③ 产出落到 `results/tables/` 或 `results/figures/`，命名见各 MP；④ 把真实数字回填 manuscript（替换该处 `[PENDING MP-x]`）；⑤ 更新 `run_metadata.json` 的 `wp_progress`；⑥ 随机过程用 seed=20260615；⑦ 不提交 token；⑧ 无网络/无 R 时优雅降级（mock 或 skip 守卫）。

每个 MP 标注它**填补 manuscript 的哪个占位**，便于回填。

---

## MP-1 ｜易用性与运行时 benchmark（Experiment 2）→ 填 §3（新增 3.x）+ Figure 4 + Abstract「more usable」
**目标**：量化 Causal-MCP 相对传统手动 R 流程在步骤数、代码行数、墙钟时间、缓存收益上的优势。
**文件**：`benchmark/scripts/run_usability_benchmark.py`；R 对照模板 `benchmark/scripts/r/manual_workflow_template.R`。
**测量**：
- 运行时：单任务**冷缓存** vs **热缓存**；20 任务批量；50 任务批量。分段计时（data fetch / harmonise / MR / report）。用 `time.perf_counter()`，每条件重复 3 次取中位数。
- 自动化度：完成一次标准 MR 的「工具调用步数」(Causal-MCP) vs 「手动 R 代码行数/函数调用数」(对照模板，静态计数即可)。
- 报告/脚本导出的人工步骤数（Causal-MCP 一键 vs 手动）。
**产出**：`benchmark/results/usability_runtime.csv`、`results/figures/usability_runtime.{png,pdf}`（分段条形图 + 冷/热缓存对比）。
**验收**：热缓存单任务 < 冷缓存；批量随任务数近线性；导出脚本/报告人工步骤 Causal-MCP 明显更少。**回填**：§3 新增「3.x Usability and runtime」+ Figure 4 + Abstract 量化措辞。
```bash
python benchmark/scripts/run_usability_benchmark.py --mode real --repeats 3
```

## MP-2 ｜SNP 匹配率对比 vs TwoSampleMR → 填 §2.2/§3.1 + 风险缓解叙述
**目标**：量化工具变量管线各步保留率，并与 TwoSampleMR 对比。
**文件**：`benchmark/scripts/run_snp_match_audit.py`；R `benchmark/scripts/r/twosamplemr_pipeline.R`。
**记录（每 pair）**：exposure top hits 数、outcome 匹配数、harmonised 数、回文移除数、proxy 使用数、final IV 数；Causal-MCP（OpenGWAS ld/clump）vs TwoSampleMR（同 panel）保留率差异。
**产出**：`results/tables/snp_match_rate.csv`、`results/figures/snp_match_waterfall.png`。
**验收**：每 pair 完整 waterfall；与 TwoSampleMR 的 final IV 重叠率报告并能解释差异（clumping 参数/proxy 策略）。**回填**：§3.1 末 + §2.2。
```bash
python benchmark/scripts/run_snp_match_audit.py --pairs benchmark/datasets/gene_disease_pairs.tsv --limit 20
Rscript benchmark/scripts/r/twosamplemr_pipeline.R
```

## MP-3 ｜真实 pQTL + coloc 药靶分析（最高价值）→ 填 §3.5 + Figure 7 + Abstract 转化亮点
**目标**：跑通真实 cis-pQTL→疾病的 drug-target MR + 共定位，给论文一个可写进摘要的转化案例（PCSK9→CHD、IL6R→CHD/RA）。
**数据**：本地下载 cis 窗口 pQTL（deCODE / UKB-PPP）；用 `data/qtl_sources.py` 适配器读入。提供 `--pqtl-dir` 指向本地文件。
**文件**：`benchmark/scripts/run_drug_target_pqtl.py`（对 `gene_disease_pairs.tsv` 中 18 个 `pqtl:` 对：取 cis 工具变量→harmonise→drug_target_mr→run_colocalization→grounded interp）。
**产出**：`results/tables/drug_target_pqtl.csv`（每靶点 beta/p、PP.H4、priority score）、`results/figures/coloc_regional_<gene>.png`（区域 coloc 图）、`case_studies/pcsk9_chd/`（完整 case）。
**验收**：≥1 个 cis-pQTL 靶点 MR + coloc PP.H4 报告；PCSK9 方向与已知药理一致；grounded interp `overclaim_detected=False`。**回填**：§3.5 把「[PENDING MP-3]」替换为真实 PCSK9/IL6R 结果；Figure 7。
```bash
python benchmark/scripts/run_drug_target_pqtl.py --pqtl-dir /path/to/pqtl --genes PCSK9,IL6R
```

## MP-4 ｜coloc 模块对 R `coloc` 验证 → 填 §2.5/§3.1（交叉验证句）
**目标**：把 `engine/coloc.py` 的 PP.H0–H4 与 R `coloc::coloc.abf` 在同一 locus 上对齐。
**文件**：`benchmark/scripts/validate_coloc_vs_r.py` + R `benchmark/scripts/r/coloc_ref.R`；测试 `tests/test_engine/test_coloc.py` 追加。
**验收**：≥3 个 locus（含 known coloc 与非 coloc），Python vs R 的 PP.H4 绝对差 < 0.02。**回填**：§2.5/§3.1 增「coloc 与 R coloc 一致（PP.H4 差<0.02）」。
```bash
python benchmark/scripts/validate_coloc_vs_r.py
```

## MP-5 ｜真实中介 MR 案例 → 填 §3.5/Figure 7
**目标**：用 `engine/mediation.py` 跑一条真实组学因果链（如 LDL-C→ApoB→CHD，或 mQTL→eQTL→疾病，数据可得时）。
**文件**：`benchmark/scripts/run_mediation_case.py`。
**产出**：`results/tables/mediation_case.csv`（total/direct/indirect effect + proportion mediated + delta-method SE）、`results/figures/mediation_path.png`。
**验收**：间接效应点估计 + CI；proportion mediated 合理（0–1）。**回填**：§3.5 多组学/中介句。
```bash
python benchmark/scripts/run_mediation_case.py --exposure ieu-a-300 --mediator <apoB id> --outcome ieu-a-7
```

## MP-6 ｜扩展跨人种 → 填 §3.4
**目标**：把跨人种从 1 条主链扩到 ≥5 对（EUR vs EAS），用现有 `run_cross_ancestry.py`。
**文件**：扩 `benchmark/scripts/run_cross_ancestry.py`（接受 pair 列表 + 自动 resolve EAS 结局）。
**产出**：`results/tables/cross_ancestry_summary.csv`（多行）、`results/figures/cross_ancestry_effects.png`（EUR vs EAS 效应散点 + 方向一致率）。
**验收**：≥5 对有 EUR/EAS 结果，报告方向一致率与 IV 可迁移率分布。**回填**：§3.4。
```bash
python benchmark/scripts/run_cross_ancestry.py --pairs pair_001,pair_004,pair_005,pair_052,pair_053
```

## MP-7 ｜grounding 消融 + 置信度校准 → 填 §3.3 + 新增 supplementary
**目标**：(a) 消融——逐个关闭 grounding 三要素（证据绑定/派生置信/因果门控）量化各自对 overclaim 的贡献；(b) 置信度校准——confidence_score 与「人工/规则标注的真实可信度」的校准曲线。
**文件**：`benchmark/scripts/run_grounding_ablation.py`。
**产出**：`results/tables/grounding_ablation.csv`、`results/figures/confidence_calibration.png`。
**验收**：消融显示移除因果门控时 overclaim 显著回升；校准曲线接近对角。**回填**：§3.3 增消融句 + supplementary 图。
```bash
python benchmark/scripts/run_grounding_ablation.py --eval-set benchmark/results/llm_eval_set.json
```

## MP-8 ｜论文示意图 Figure 1/2/4/7 → 填对应图占位
**目标**：生成架构图（Fig 1）、Agent/Web workflow（Fig 2）、易用性对比（Fig 4，依赖 MP-1）、多组学/中介示意（Fig 7，依赖 MP-3/5）。
**文件**：`benchmark/scripts/make_paper_figures.py`（用 matplotlib 画架构/流程；或输出 graphviz/mermaid 源码到 `results/figures/`）。
**产出**：`results/figures/fig1_architecture.{png,pdf}`、`fig2_workflow.png`。
**验收**：4 张图生成、分辨率 ≥300dpi、可直接插入 docx。**回填**：manuscript 图清单去掉对应 `[PENDING]`。

---

## 非 Code 任务（需人工，Code 仅准备物料）
**MP-EXPERT ｜专家盲评**：`results/tables/expert_rubric_template.csv` 已就绪（5 维 1–5 分）。需 ≥2 名生信/流行病学研究者对 50–100 份解释盲评，Code 可写 `benchmark/scripts/aggregate_expert_scores.py`（读回填好的评分→均值/一致性 ICC→`results/tables/expert_scores_summary.csv`），但评分本身需人工完成。**回填**：§3.3 + Table 3 增专家评分列。

---

## 建议执行顺序（趁 token 未过期）
1. **MP-3**（真实 pQTL+coloc，最高论文价值，依赖 token）
2. **MP-2 / MP-6**（SNP 匹配率、扩展跨人种，依赖 token）
3. **MP-1**（易用性/运行时，依赖 token 但可热缓存）
4. **MP-4 / MP-5 / MP-7**（coloc 验证、中介、消融，本地可跑）
5. **MP-8**（出图，依赖前面结果）
6. **MP-EXPERT**（并行启动招募评审者）

每个 MP 完成后回报：① pytest 统计；② 新增文件；③ 关键数字（如 PP.H4、运行时、消融 overclaim 差）；④ 已回填 manuscript 的小节。
