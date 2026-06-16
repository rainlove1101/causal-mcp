# Causal-MCP — Claude Code 执行方案（Layer B，v3）

> 配套文档：`plan_v3.md`（战略层）。本文件是**给 Claude Code 的工程执行规格**：按工作包（WP）逐个实现，每个 WP 自带文件路径、函数签名、算法参考、集成点、验收标准、测试与命令。
> 仓库根：`R:\project\Mendelian_randomization`，Python 包在 `mr_platform/`（`pyproject.toml`，src-layout，`pythonpath=["src"]`）。
> 当前日期 2026-06-15；OpenGWAS token 2026-06-29 过期。

---

## 0. 如何使用本文档

- **一次一个 WP**：每个 Code 会话挑一个 WP，做完跑该 WP 的「验收命令」全绿再提交。
- **完成定义（DoD）通用项**：① 代码 + 单测；② `pytest -q` 全绿；③ `ruff check src` 无新增错误；④ 若新增 MCP 工具，在 `server.py` 的 `list_tools()` 和 `call_tool()` 路由都注册；⑤ 更新 `run_metadata.json` 与 `plan_v3.md` 第 6 节清单。
- **不要做的事**：不要把 `openGWAS_Token.txt` 写入代码或提交（已在 `.gitignore`）；不要在测试里发真实网络请求（用 mock / demo）；不要降低既有数值方法精度。
- **可复现铁律**：所有随机过程接受 `seed`，默认取 `configs/default.yaml` 的 `project.seed=20260615`。

---

## 1. 环境与守则

```bash
cd mr_platform
python -m pip install -e ".[dev]"      # numpy/scipy/pandas/mcp/httpx/pytest/ruff...
# R 工具（WP-3/4/7 需要）：本机装 R，并在 R 内：
#   install.packages(c("TwoSampleMR","MendelianRandomization","MRPRESSO","mr.raps","coloc"))
export OPENGWAS_JWT="$(cat ../openGWAS_Token.txt)"   # 或依赖客户端自动从文件读取
pytest -q                               # 基线必须先全绿
```

R 集成统一走 `engine/r_bridge.py`（WP-3 建立），**Rscript 不存在时所有 R 方法优雅降级**（返回 `{"available": false, "reason": ...}`），绝不让缺 R 导致主流程崩。

---

## 2. 仓库现状（已完成，勿重复造）

| 区域 | 文件 | 状态 |
|------|------|------|
| 核心 MR | `engine/mr_methods.py` | IVW(FE/MRE)/Egger/weighted median·mode/Steiger/Q/F；`run_mr_analysis` 调度 |
| 高级 | `engine/advanced_mr.py` | MVMR / bidirectional / Phe-MR / drug_target（**未接 coloc**） |
| coloc | `engine/coloc.py` | `coloc_abf(...) -> ColocResult`，工具 `run_colocalization` ✅ |
| grounding | `engine/grounding.py` | claims+audit+`DeterministicBackend`+`LLMBackend` 协议 ✅ |
| IV 选择 | `engine/iv_selection.py` | `select_instruments(..., clumper, clumping)`，记录 `clumping_method` ✅ |
| 数据 | `data/opengwas_client.py` | 完整 API 客户端 + token 文件自动加载 ✅ |
| server | `server.py` | 17 个 MCP 工具 |
| benchmark | `benchmark/scripts/{check_opengwas,run_batch_pairs,summarize_batch_results}.py`、`datasets/gene_disease_pairs.tsv`(56 对) | ✅ 脚手架完成，待真实数据跑 |
| 测试 | `tests/test_engine/{test_mr_methods,test_coloc,test_grounding,test_iv_selection}.py` | 新增 23 个全绿（沙箱内） |

`MRInput` / `MRResult` / `MRAnalysisResult` 数据结构见 `engine/mr_methods.py`，所有新方法复用它们。

---

## 3. 工作包（WP）

### WP-0 ｜基线回归（先做，~0.5d）
**目标**：在装好 scipy/R 的真机上确认既有 + 新测试全绿，记录基线。
- 跑 `pytest -q --cov=mr_analysis_mcp`；修复任何因环境/依赖导致的失败（不改算法语义）。
- 跑 `python benchmark/scripts/check_opengwas.py`，把输出贴回 Cowork。
**验收**：全测试绿；smoke 测试打印 BMI→CHD 正向显著。

---

### WP-1 ｜独立 Wald ratio（~0.5d）
**文件**：`engine/mr_methods.py`（新增函数 + 调度）；测试 `tests/test_engine/test_mr_methods.py`。
**签名**：
```python
def wald_ratio(data: MRInput) -> MRResult:
    """Single-instrument MR. beta = by/bx; SE via first-order delta:
       se = |se_y / bx|  (Burgess 2017). For n_snp>1, return ratio-IVW
       equivalent but flag method='Wald ratio' only when n_snp==1."""
```
**集成**：在 `run_mr_analysis` 调度里加 `"wald_ratio"`；当 `len(beta_exposure)==1` 时自动把 primary 设为 Wald ratio（而非 IVW），并在 `diagnostics["single_instrument"]=True`。
**验收/测试**：`single_instrument` fixture 下 `wald_ratio` beta==by/bx（±1e-9）、se==|se_y/bx|；`run_mr_analysis` 单 SNP 时 primary.method=="Wald ratio"。
```bash
pytest -q tests/test_engine/test_mr_methods.py -k wald
```

---

### WP-2 ｜R 桥接层（~1d，WP-3/4/7 的基础）
**文件**：新增 `engine/r_bridge.py`；测试 `tests/test_engine/test_r_bridge.py`。
**接口**：
```python
def r_available() -> bool: ...                       # which Rscript
def run_r(script: str, inputs: dict[str, pd.DataFrame],
          outputs: list[str], timeout: float = 300) -> dict:
    """把 inputs 写成临时 CSV，注入 R 脚本（变量名=key），
       运行 Rscript，读回 outputs 指定的 CSV/JSON。
       R 不可用或报错 -> 返回 {"available": False, "reason": ...}。"""
```
**实现要点**：用 `tempfile.TemporaryDirectory`；R 脚本通过 `--vanilla` 运行；数据用 `data.table::fread`/`fwrite`；捕获 stderr 进 reason。
**验收/测试**：mock `shutil.which` 返回 None → `r_available()` False、`run_r` 返回 `available=False`；若真机有 R，跑一个 `1+1` 往返写 CSV 的 smoke。
```bash
pytest -q tests/test_engine/test_r_bridge.py
```

---

### WP-3 ｜MR-PRESSO（~1.5d）
**文件**：`engine/mr_presso.py`；R 脚本 `benchmark/scripts/r/mr_presso.R`；测试 `tests/test_engine/test_mr_presso.py`。
**签名**：
```python
def run_mr_presso(data: MRInput, n_sim: int = 1000, seed: int | None = None,
                  outlier_test: bool = True) -> dict:
    """优先经 r_bridge 调 R 包 MRPRESSO::mr_presso；
       返回 {available, global_pval, n_outliers, outlier_indices,
              distortion_pval, corrected_beta, corrected_se}.
       R 不可用 -> 走纯 Python 后备：global RSS 观测 vs 模拟
       (Verbanck 2018, Nat Genet) 给 global_pval；离群点用每点 RSS
       的 leave-one-out 贡献 + 经验 p。"""
```
**集成**：`handle_sensitivity_analysis` 增加 `mr_presso` 段（默认开，可 `run_presso=false` 关）；report 模板加 PRESSO 行；grounding 增加 presso 证据字段。
**验收**：人造 directional-pleiotropy 数据（复用 `pleiotropic_input` 思路，植入 2 个离群 SNP）→ global_pval<0.05 且离群点被识别；无多效性数据 global_pval>0.05。R 缺失时后备路径仍给出有限但合理的结果且不抛错。
```bash
pytest -q tests/test_engine/test_mr_presso.py
```

---

### WP-4 ｜MR-RAPS（~1d）
**文件**：`engine/mr_raps.py`；R 脚本 `benchmark/scripts/r/mr_raps.R`；测试同名。
**签名**：
```python
def run_mr_raps(data: MRInput, over_dispersion: bool = True,
                loss: str = "huber") -> MRResult:
    """弱工具稳健估计 (Zhao et al. 2020, Ann Stat)。
       优先 R 包 mr.raps::mr.raps；后备：profile-likelihood
       的 robust (Huber/Tukey) 加权估计的 Python 近似。"""
```
**集成**：加入 `run_mr_analysis` 可选方法 `"mr_raps"`；`recommend_methods` 在 `mean_F<20 / weak_iv` 时推荐 RAPS。
**验收**：弱工具模拟（bx 信噪比低）下 RAPS 偏差 < IVW；与 R `mr.raps` 在强工具数据上 beta 相对差 <2%（有 R 时）。

---

### WP-5 ｜Maximum likelihood + simple median/mode 对齐（~0.5d）
**文件**：`engine/mr_methods.py`；测试追加。
- `maximum_likelihood(data) -> MRResult`（Burgess 2013 ML estimator，数值优化 `scipy.optimize.minimize`）。
- 复核 `weighted_median`/`weighted_mode` 与 TwoSampleMR 的权重定义一致；补 `simple_median`（等权）。
**验收**：ML 在 `valid_mr_input` 上 beta 接近 IVW（±0.05）；新增方法纳入 `run_mr_analysis` 调度与一致性测试。

---

### WP-6 ｜把 coloc 接入 drug-target 证据链（~1d）
**文件**：`engine/advanced_mr.py`、`server.py`；测试 `tests/test_engine/test_advanced_mr.py`（新建）。
**改动**：
1. `drug_target_mr_analysis(...)` 增参 `coloc_result: ColocResult | None = None`；评分表加入 coloc（按 `plan_v3` C2：MR 25 / 多方法一致 15 / **coloc 20** / IV 强度 10 / 跨人种 10 / Phe-MR 安全 10 / 可成药 10，总 100；旧的 0–40/30/20/10 评分替换为该体系）。
2. `handle_drug_target_mr`：fetch 蛋白 QTL + 疾病后，调 `coloc_abf` 得 `pp_h4`，传入打分；把 `coloc_pp_h4` 一并塞进 `interpret_results` 的输入（grounding 已支持该字段）。
**验收**：高 PP.H4(≥0.8)+显著 MR → priority="high" 且 score 含 coloc 20 分；PP.H4<0.5 → 总分与 priority 明显下降；grounding 输出含 colocalisation claim。
```bash
pytest -q tests/test_engine/test_advanced_mr.py
```

---

### WP-7 ｜方法一致性 benchmark vs R 工具（~2d，Experiment 1）
**文件**：`benchmark/scripts/run_method_consistency.py`、`benchmark/scripts/r/run_r_tools.R`、`benchmark/scripts/compare_consistency.py`。
**关键设计（解决 plan_v3 的 LD 差异风险）**：
1. 用 Causal-MCP 选 IV + harmonise，把**冻结后的** harmonised 输入存 `benchmark/results/frozen_inputs/<pair>.csv`（列：rsid,beta_exp,se_exp,beta_out,se_out,eaf）。
2. Causal-MCP 在该冻结输入上跑 ivw/egger/weighted_median → `method_consistency_raw.csv`。
3. `run_r_tools.R` **读同一冻结 CSV**，用 `MendelianRandomization::mr_*` 与 `TwoSampleMR` 跑同样方法 → 追加到 raw。
4. `compare_consistency.py` 计算 beta 相关、方向一致率、显著一致率，出 `method_consistency_summary.csv` + `results/figures/method_beta_correlation.pdf`、`method_bland_altman.pdf`（matplotlib）。
**验收（plan 成功标准）**：IVW beta Pearson r>0.99；方向一致>95%；显著一致>90%；差异能在报告里归因到（此处已冻结输入，故应主要为数值实现差异）。
```bash
python benchmark/scripts/run_method_consistency.py --pairs benchmark/datasets/gene_disease_pairs.tsv --limit 20
Rscript benchmark/scripts/r/run_r_tools.R benchmark/results/frozen_inputs
python benchmark/scripts/compare_consistency.py
```

---

### WP-8 ｜模拟：假阳性率与功效（~1.5d，Experiment 3）
**文件**：`benchmark/scripts/run_simulations.py`；输出 `benchmark/results/simulation_type1_power.csv` + 图。
**场景**（每个 1000 次重复，种子固定）：`null_effect, true_effect, directional_pleiotropy, balanced_pleiotropy, weak_iv, few_snps, sample_overlap`。
**指标**：type I error（null 下 p<0.05 比例）、power、bias、RMSE、CI coverage、FDR。逐方法（IVW/Egger/median/RAPS/PRESSO）。
**验收**：null 场景 IVW type-I ≈ alpha(0.05±0.01)；directional_pleiotropy 下 Egger/PRESSO 检出率显著高于 IVW；weak_iv 下 RAPS 偏差最小。

---

### WP-9 ｜真实数据批量 + 跨人种（~2d，Experiment 4；依赖 token）
**文件**：增强 `benchmark/scripts/run_batch_pairs.py`；新增 `benchmark/scripts/run_cross_ancestry.py`、`plot_batch_results.py`。
- 批量：并行（`--max-workers`，默认 4）、失败重试 3 次、每对落 JSON+QC；`select_instruments` 用 OpenGWAS `ld/clump`（`clumping="opengwas"`）。
- 跨人种：对同一 pair 跑 EUR vs EAS（`resolve:...|EAS`），算方向一致性、IV 可迁移比例、LD 后保留率，出 `results/tables/cross_ancestry_summary.csv` + 图。
**验收**：≥38 个非-pqtl 对自动跑通、可复现（同种子同结果）；阳性对照召回与方向一致率打印；≥1 个 EUR/EAS 子集比较产出。
```bash
python benchmark/scripts/run_batch_pairs.py --mode real --max-workers 4
python benchmark/scripts/summarize_batch_results.py
python benchmark/scripts/run_cross_ancestry.py --pairs pair_055,pair_056
```

---

### WP-10 ｜多组学扩展（~3–4d，Layer B5）
**文件**：`data/qtl_schema.py`（统一 QTL dataclass，字段见 plan §4.1）、`data/qtl_sources.py`（deCODE/UKB-PPP/GTEx/eQTLGen 适配器：读本地下载文件 → 标准 schema）、`engine/mediation.py`（two-step MR + delta-method 间接效应）、新工具 `search_qtl/fetch_qtl/run_qtl_mr/mediation_mr/multi_exposure_mr/multi_outcome_mr`（`multi_exposure` 复用 `advanced_mr.multivariable_mr`）。
**pQTL 数据**：`pqtl:GENE` 对在此 WP 落地——提供 `--pqtl-dir` 读取本地 deCODE/UKB-PPP cis 窗口文件。
**验收**：PCSK9 pQTL→CHD 跑通且 coloc 可用；≥1 个 mediation（如 methylation→expression→protein→disease 的可得子链）或 multi-exposure（LDL+HDL+TG→CHD）真实案例。

---

### WP-11 ｜LLM 解释可信度评估（~2d，Experiment 6 / C1）
**文件**：`benchmark/scripts/build_llm_eval_set.py`（从批量结果抽 100 份，覆盖正/负/强多效/弱工具/coloc 支持与否）、`engine/grounding.py` 增 `AnthropicBackend(LLMBackend)`（读 `ANTHROPIC_API_KEY`，prompt 强制只引用证据字段）、`benchmark/scripts/run_llm_eval.py`（grounded vs unconstrained，算 factual accuracy / overclaim rate / missing-limitation rate / correction gain）、`results/tables/llm_eval_scores.csv` + 专家盲评模板 `results/tables/expert_rubric_template.csv`（5 维 1–5 分）。
**验收**：grounded 后 overclaim rate 与错误率较 unconstrained 显著下降（用 `detect_overclaim`/`score_claim_grounding` 自动量化）；专家模板可导出。

---

### WP-12 ｜靶点优先级 + case study（~2d，Experiment 7 / C2）
**文件**：`benchmark/scripts/run_target_prioritization.py`（汇总批量 + coloc + Phe-MR 安全 + 可成药注释 `advanced_mr.DRUGGABLE_GENES` → `results/tables/target_prioritization_ranked.csv`、heatmap）、`case_studies/novel_target/` 下生成 `novel_target_case.md` + `.html`。
**措辞守则**：一律「genetically supported candidate target」，禁止「validated therapeutic target」（由 `grounding.detect_overclaim` 把关）。
**验收**：≥3 个 high-priority 靶点 + 1 个完整 case study（MR+敏感性+coloc+Phe-MR 安全+可成药+文献定位）。

---

## 4. 依赖与建议顺序

```
WP-0 ─► WP-1 ─► WP-5
   └──► WP-2 ─► WP-3
            └─► WP-4
WP-6  (依赖 coloc ✅, 可与 WP-3/4 并行)
WP-7  (依赖 WP-1/5 + WP-2)        ← Experiment 1
WP-8  (依赖 WP-3/4)               ← Experiment 3
WP-9  (依赖 token, 独立)          ← Experiment 4
WP-10 (依赖 WP-6)                 ← Layer B5
WP-11 (依赖 WP-9 产出)            ← C1
WP-12 (依赖 WP-9/10/6/11)         ← C2
```
**推荐近期顺序**：WP-0 → WP-1 → WP-6 → WP-2 → WP-3 → WP-9（真实数据趁 token 未过期）→ WP-7 → WP-4/5/8 → WP-10/11/12。

---

## 5. 横切要求

- **测试**：每个 WP 配 `tests/`；网络/R 一律 mock 或 demo；数值方法给「已知答案」断言。目标覆盖率核心引擎 ≥80%。
- **CI**：`.github/workflows/ci.yml` 已建（py3.10–3.12）；R 方法测试用 `r_available()` skip 守卫，CI 无 R 也要绿。
- **复现**：脚本统一 `--seed`，默认 20260615；批量产物带 `run_metadata`（git sha、config、时间、token-less 标记）。
- **STROBE-MR**：报告与 LLM 解释经 `grounding.check_strobe_mr_compliance` 自检。
- **安全**：token 只经环境变量/文件读取，永不入日志/产物/提交。

---

## 6. 交接给 Cowork 的回报点

每个 WP 完成后，把以下贴回 Cowork 以便我复核与衔接：
1. `pytest -q` 末尾统计；2. 新增/改动文件清单；3. 关键数值产出（如 WP-7 的 beta 相关、WP-8 的 type-I）；4. 任何偏离本规格的决定与原因。
```

