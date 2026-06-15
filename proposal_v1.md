# MR自动化分析平台——提示词提案

## 项目定位

构建一个「MCP服务 + Web前端」的双层架构平台，实现孟德尔随机化研究的端到端自动化。后端以MCP Server形式提供完整的MR分析能力（供大模型Agent调用），前端以Web应用形式提供可视化的交互式分析界面。两者共享同一计算引擎，保持输出一致。

---

## 总体架构

```
┌─────────────────────────────────────────────────────┐
│                    Web 前端 (React)                  │
│  ┌─────────┐ ┌──────────┐ ┌────────┐ ┌───────────┐ │
│  │研究设计  │ │IV探索    │ │MR执行   │ │结果解读    │ │
│  │向导      │ │仪表盘    │ │面板     │ │报告        │ │
│  └─────────┘ └──────────┘ └────────┘ └───────────┘ │
└──────────────────────┬──────────────────────────────┘
                       │ REST / WebSocket / MCP
┌──────────────────────┴──────────────────────────────┐
│              MCP Server (Python/R 混合)              │
│  ┌──────────────────────────────────────────────┐   │
│  │              工具层 (18-22 tools)              │   │
│  │  search_gwas  fetch_gwas  harmonise_data     │   │
│  │  select_iv   run_mr   sensitivity_analysis    │   │
│  │  coloc   multivariable_mr   bidirectional_mr  │   │
│  │  phenome_wide_mr   drug_target_mr            │   │
│  │  mediation_mr   generate_report   interpret   │   │
│  └──────────────────────────────────────────────┘   │
│  ┌──────────────────────────────────────────────┐   │
│  │              计算引擎                          │   │
│  │  R: TwoSampleMR, MendelianRandomization,      │   │
│  │     coloc, MR-PRESSO, RadialMR, MVMR          │   │
│  │  Python: numpy, scipy, pandas, statsmodels    │   │
│  └──────────────────────────────────────────────┘   │
│  ┌──────────────────────────────────────────────┐   │
│  │              数据层                            │   │
│  │  GWAS 缓存  LD参考面板   队列管理   会话存储   │   │
│  └──────────────────────────────────────────────┘   │
└─────────────────────────────────────────────────────┘
```

---

## 一、MCP Server 设计（后端核心）

### 1.1 设计原则

- **无状态工具函数**：每个MCP tool独立可调用，输入明确，输出结构化JSON
- **渐进式复杂度**：简单分析只需3-4个工具调用，高级分析可按需组合
- **大模型友好**：每个工具返回结果包含人类可读的摘要 + 结构化数据，便于模型理解和转发
- **可复现**：每个分析会话生成唯一的分析ID，完整记录参数链

### 1.2 工具清单（22个）

#### 数据获取层

**1. `search_gwas`**
```
输入: trait_keyword (str), source_filter ("ieu"|"finn"|"ukb"|"all"),
      population ("EUR"|"EAS"|"AFR"|"SAS"|"AMR"|"all"),
      min_sample_size (int), max_results (int, default=20)
输出: [{id, trait, author, year, sample_size, n_snp, population, 
        source, unit, pmid, url}]
描述: 从 IEU OpenGWAS / GWAS Catalog / FinnGen 检索匹配的GWAS数据集
```

**2. `fetch_gwas`**
```
输入: gwas_id (str), snp_list (str[], optional - 按RSID过滤)
输出: {id, trait, sample_size, data: [{rsid, chr, pos, ea, oa, 
       eaf, beta, se, pval, n}], metadata: {build, imputation, ...}}
描述: 获取指定GWAS的完整汇总统计量，支持按SNP列表过滤
```

**3. `harmonise_data`**
```
输入: exposure_gwas_id (str), outcome_gwas_id (str),
      snp_list (str[], optional), proxy_lookup (bool, default=true)
输出: {harmonised_snps: [{rsid, ea_exp, oa_exp, ea_out, oa_out,
       beta_exp, se_exp, pval_exp, beta_out, se_out, pval_out, 
       palindromic, ambiguous, action}], n_original, n_harmonised,
       n_removed, removal_reasons}
描述: 协调暴露和结局GWAS间的等位基因方向，处理回文SNP和歧义SNP
```

#### 工具变量选择层

**4. `select_instruments`**
```
输入: exposure_gwas_id (str), p_threshold (float, default=5e-8),
      ld_reference ("1kg_v3"|"ukb_10k"|"custom"), ld_window_kb (int, default=10000),
      ld_r2_threshold (float, default=0.001), 
      f_stat_threshold (float, default=10),
      steiger_filter (bool, default=true),
      harmonise_with_outcome (str|bool, default=false)
输出: {n_instruments, instruments: [{rsid, chr, pos, ea, oa, beta, 
       se, pval, f_stat, ld_proxies, steiger_correct}], 
       diagnostic: {mean_f_stat, n_strong_iv, ld_plot_data}}
描述: 自动完成p值筛选、LD clumping、F统计量计算和Steiger方向过滤
```

**5. `refine_instruments`**
```
输入: current_instruments (str[]), 
      filters: {remove_palindromic (bool), remove_pleiotropic (bool, 
      using_phenoscanner (bool)), maf_threshold (float)}
输出: {kept: str[], removed: [{rsid, reason}]}
描述: 对已选IV进行后处理精细化，支持PhenoScanner查询已知多效性
```

#### 核心MR分析层

**6. `run_mr`**
```
输入: exposure_gwas_id (str), outcome_gwas_id (str),
      instruments (str[], optional - 为null时自动选择),
      methods (["ivw", "mr_egger", "weighted_median", "weighted_mode",
               "mr_presso", "mr_raps", "cml_ma", "conmix",
               "mr_ivw_fe", "mr_ivw_mre"], 
               default=["ivw", "mr_egger", "weighted_median"]),
      robust_se (bool, default=true), n_boot (int, default=1000)
输出: {
  results: [{method, n_snp, beta, se, pval, ci_lower, ci_upper,
             or (for binary outcome)}],
  interpretation: {primary_result (str), consistency_check (str),
                   recommended_citation (str)},
  diagnostics: {heterogeneity: {Q, Q_pval, I2}, 
                pleiotropy: {egger_intercept, egger_intercept_pval}}
}
描述: 批量执行多种MR方法，自动选择主结果并检查一致性
```

**7. `sensitivity_analysis`**
```
输入: mr_result_id (str, from run_mr)
输出: {
  heterogeneity: {method, Q_stat, Q_pval, I2},
  pleiotropy: {mr_egger_intercept, mr_egger_intercept_pval,
               presso_global_test, presso_global_pval,
               presso_outliers: [{rsid, pval}]},
  leave_one_out: [{rsid_removed, beta, se, pval}],
  funnel_plot_data: {x, y, method},
  single_snp: [{rsid, beta, se, pval}],
  summary: {overall_robustness ("robust"|"cautious"|"concerning"),
            key_concerns: [str]}
}
描述: 执行全套敏感性分析，自动评估结果稳健性
```

**8. `mr_steiger_directionality`**
```
输入: exposure_gwas_id (str), outcome_gwas_id (str), instruments (str[])
输出: {correct_direction (bool), steiger_pval, 
       r2_exposure, r2_outcome, snp_wise: [{rsid, direction_correct}]}
描述: 检验假定的因果方向是否正确
```

#### 高级分析层

**9. `multivariable_mr`**
```
输入: exposure_gwas_ids ([str...]), outcome_gwas_id (str),
      instruments (str[], optional)
输出: {results: [{exposure, method, beta, se, pval, ci}],
       conditional_f_stat, diagnostics}
描述: 多变量MR，估计多个暴露的独立因果效应
```

**10. `run_colocalization`**
```
输入: gwas1_id (str), gwas2_id (str), region (str, like "chr1:100000-200000"),
      prior_p1 (float, default=1e-4), prior_p2 (float, default=1e-4),
      prior_p12 (float, default=1e-5), method ("coloc"|"susie")
输出: {posterior_probabilities: {pp_h0, pp_h1, pp_h2, pp_h3, pp_h4},
       credible_set: [{rsid, pp}], snp_results: [{rsid, pp_h4}],
       interpretation: {is_colocalized (bool), confidence_level (str)}}
描述: 贝叶斯共定位分析，区分因果共享与连锁不平衡
```

**11. `bidirectional_mr`**
```
输入: trait_a_gwas_id (str), trait_b_gwas_id (str), 
      methods (str[], as run_mr)
输出: {forward: mr_result, reverse: mr_result, 
       steiger_forward: {}, steiger_reverse: {},
       conclusion: {likely_direction (str), evidence_strength (str)}}
描述: 双向MR分析，同时检验A→B和B→A，结合Steiger方向检验
```

**12. `mediation_mr`**
```
输入: exposure_gwas_id (str), mediator_gwas_id (str), 
      outcome_gwas_id (str)
输出: {total_effect, direct_effect, indirect_effect, 
       proportion_mediated, mediation_pval,
       sobel_test, delta_method_se}
描述: 两步MR中介分析，分解总效应为直接和间接效应
```

**13. `phenome_wide_mr`**
```
输入: exposure_gwas_id (str), 
       outcome_catalog ("ieu-a"|"ieu-b"|"finn"|"ukb"|"all"),
       methods (str[], default=["ivw"]),
       p_threshold (float), min_outcome_n (int)
输出: [{outcome_gwas_id, trait, category, method, beta, se, pval,
        fdr_adjusted_pval, n_instruments, n_outcome}]
描述: 单暴露 × 多结局扫描，自动FDR校正，按类别分组
```

**14. `drug_target_mr`**
```
输入: protein_qtl_gwas_id (str), disease_gwas_id (str),
      druggable_genome_filter (bool, default=true),
      drugbank_lookup (bool, default=true)
输出: {cis_mr_result, coloc_result, 
       druggable_info: {gene_name, 
       known_drugs: [{drug_name, indication, phase, mechanism}]},
       phenome_wide_safety: [{outcome, beta, pval}],
       target_prioritization_score (float)}
描述: 药物靶点MR全套分析，整合共定位证据、已有药物信息和Phe-MR安全性扫描
```

**15. `network_mr`**
```
输入: trait_ids ([str...]), method (str, default="ivw")
输出: {nodes: [{trait_id, trait_name, category}],
       edges: [{from, to, beta, se, pval, direction}],
       centrality_metrics, network_diagnostics}
描述: 多性状因果网络分析
```

**16. `time_varying_mr`**
```
输入: exposure_gwas_ids_chronological ([str...]), 
      outcome_gwas_id (str)
输出: {time_points: [{age_window, n_instruments, beta, se, pval}],
       trend_test, critical_window_detected (bool|str)}
描述: 利用不同年龄窗口的GWAS进行时间变化MR
```

#### 报告与解释层

**17. `generate_report`**
```
输入: session_id (str), format ("md"|"html"|"pdf"),
      template ("standard"|"drug_target"|"brief"),
      language ("en"|"zh")
输出: {report_path, report_preview (str), 
       sections: [{title, content, key_finding}],
       figures: [{path, caption}]}
描述: 根据分析会话的完整记录生成标准化研究报告
```

**18. `interpret_results`**
```
输入: result_ids ([str...]), audience ("researcher"|"clinician"|"lay"),
      context (str, optional)
输出: {interpretation: {narrative (str), 
        key_points: [str], limitations: [str], 
        clinical_relevance (str, if applicable),
        comparison_to_literature (str, if applicable)},
       confidence_assessment: {overall ("high"|"moderate"|"low"),
        instrument_strength, pleiotropy_concern, 
        consistency_across_methods, external_validity}}
描述: 基于分析结果生成适合目标受众的解读文本
```

**19. `recommend_methods`**
```
输入: exposure_type ("continuous"|"binary"|"ordinal"),
      expected_n_instruments (int), expected_heritability (float),
      known_pleiotropy_risk ("low"|"moderate"|"high"),
      outcome_type ("continuous"|"binary"), outcome_sample_size (int)
输出: {primary_method (str), sensitivity_methods: [str],
       rationale: [{method, why_appropriate, limitations}],
       additional_checks: [str]}
描述: 根据数据特征推荐最合适的MR方法组合
```

#### 会话管理层

**20. `create_session`**
```
输入: study_title (str), description (str), hypothesis (str)
输出: {session_id, created_at, expires_at}
描述: 创建分析会话，绑定所有后续分析
```

**21. `get_session_summary`**
```
输入: session_id (str)
输出: {study_info, analysis_steps: [{step, tool, params, status, 
       created_at, result_summary}], data_files, figures}
描述: 获取会话的完整分析链条
```

**22. `export_session`**
```
输入: session_id (str), format ("json"|"r_script"|"python_script")
输出: {export_path, script_preview}
描述: 导出可复现的分析脚本
```

### 1.3 MCP Server 技术选型

```
语言: Python 3.12+
MCP框架: FastMCP (mcp package)
R集成:   rpy2 或 subprocess调用 Rscript
计算层:
  - 核心MR方法: 自实现 + 封装 TwoSampleMR/MendelianRandomization R包
  - LD clumping: plink2 subprocess
  - 共定位: coloc R包 via rpy2
数据层:
  - GWAS缓存: SQLite + Parquet文件存储
  - LD参考: 1000 Genomes Phase 3 (预下载)
  - 会话存储: SQLite
部署:
  - Docker容器化
  - 可发布为 PyPI 包 + MCP配置示例
```

---

## 二、Web前端设计

### 2.1 设计目标

- **非编程用户可直接使用**：通过向导式界面完成完整的MR分析
- **研究级输出**：生成可发表的图表和报告
- **与大模型协同**：支持在任意步骤调用大模型进行咨询、解读和建议
- **会话持久化**：分析状态在浏览器刷新后保留

### 2.2 页面结构

```
/                          → 首页：项目列表 + 新建分析
/session/:id               → 分析会话主页
/session/:id/design        → 步骤1：研究设计
/session/:id/instruments   → 步骤2：工具变量选择与探索
/session/:id/analysis      → 步骤3：MR分析与敏感性检验
/session/:id/coloc         → 步骤4（可选）：共定位分析
/session/:id/advanced      → 步骤5（可选）：高级分析
/session/:id/report        → 步骤6：报告生成与导出
/session/:id/chat          → AI助手面板（全局可调用）
```

### 2.3 核心功能模块

#### 模块A：研究设计向导

```
界面要素:
├── 研究问题输入框 (自然语言，如"评估BMI对冠心病的因果效应")
├── 暴露选择:
│   ├── 搜索框 (调 search_gwas)
│   ├── 结果卡片 (sample_size, population, year, citation)
│   └── 自定义上传 (CSV/VCF)
├── 结局选择 (同上)
├── 协变量选择 (用于MVMR，可选)
├── 分析方法推荐 (调 recommend_methods)
│   └── 显示推荐理由
└── 启动分析按钮
```

#### 模块B：IV探索仪表盘

```
界面要素:
├── 曼哈顿图 (暴露GWAS，高亮选中的IV)
├── IV统计摘要卡片:
│   ├── n_iv, mean_f_stat, min_f_stat
│   ├── variance_explained (R²)
│   └── LD矩阵热力图
├── IV参数调节面板:
│   ├── p值阈值滑块 (1e-8 ↔ 1e-5)
│   ├── LD r² 阈值
│   ├── F统计量阈值
│   └── Steiger过滤开关
├── 实时更新: 每次参数变化自动重新选择IV
└── IV详情表 (可排序、可筛选、点击查看PhenoScanner信息)
```

#### 模块C：MR分析面板

```
界面要素:
├── 主结果森林图 (各方法 beta + CI)
├── 散点图 (SNP-暴露 vs SNP-结局，含回归线)
├── 漏斗图 (对称性评估)
├── Leave-one-out图
├── 单SNP分析图
├── 结果表格:
│   ├── 方法 | nSNP | Beta | SE | P-value | CI | OR
│   └── 高亮主结果行
├── 敏感性检验面板:
│   ├── Cochran's Q (异质性)
│   ├── MR-Egger intercept (多效性)
│   ├── MR-PRESSO global test
│   └── I² 统计量
├── 自动解释卡片 (调 interpret_results):
│   ├── 一句话结论
│   ├── 证据强度评级
│   └── 注意事项
└── 导出按钮 (图表PNG/SVG, 数据CSV, 报告)
```

#### 模块D：高级分析

```
子模块:
├── 共定位分析:
│   ├── LocusCompare风格图
│   ├── 后验概率表格 (PP.H0-H4)
│   ├── 可信集可视化
│   └── 区域选择器 (基因组坐标或基因名)
├── Phe-MR扫描:
│   ├── 分类树状图 (心血管、代谢、神经、...)
│   ├── Volcano图 (beta vs -log10(p))
│   └── 显著关联详情
├── 药物靶点MR:
│   ├── 靶点优先级评分卡片
│   ├── DrugBank对接结果
│   └── 安全性Phe-MR热力图
├── 中介分析:
│   └── 路径图 (暴露→中介→结局，带宽度的因果箭头)
└── 因果网络:
    └── 交互式网络图 (D3.js/ECharts)
```

#### 模块E：AI助手面板

```
功能:
├── 自然语言交互 (调用大模型)
│   ├── "这个结果可靠吗？"
│   ├── "有哪些方法可以加强我的分析？"
│   ├── "帮我解释MR-Egger intercept的含义"
│   └── "根据我的结果，下一步应该做什么？"
├── 上下文感知: 自动附带当前分析状态
├── 文献搜索建议
├── 方法选择建议
└── 报告撰写辅助
```

#### 模块F：报告生成

```
报告模板:
├── 标准MR分析报告 (STROBE-MR兼容)
├── 药物靶点MR报告
├── 简报 (1页摘要)
└── 补充材料 (完整统计输出)

报告内容:
├── 研究设计摘要
├── IV选择诊断
├── 主要分析结果
├── 敏感性分析
├── 图表
├── 解释与局限性
└── 参考文献 (自动引用)
```

### 2.4 技术栈

```
前端框架:   React 18 + TypeScript
构建工具:   Vite
样式:       Tailwind CSS
图表:       Recharts / ECharts / Plotly.js
表格:       TanStack Table (React Table v8)
状态管理:   Zustand
网络请求:   TanStack Query (React Query v5)
可视化:
  - 基因组浏览器: 自定义 Canvas/SVG
  - LocusCompare: Plotly.js 3D
  - 网络图:     Cytoscape.js 或 ECharts
  - 曼哈顿图:   基于 D3.js 自定义
```

---

## 三、MCP Server 与 Web 前端的协同

```
场景1: 纯MCP调用 (大模型Agent用户)
  User: "用BMI作为暴露，冠心病作为结局，运行MR分析"
  → LLM Agent 依次调用:
     search_gwas("body mass index") 
     → search_gwas("coronary heart disease")
     → select_instruments(exposure_id)
     → run_mr(exposure_id, outcome_id)
     → sensitivity_analysis(result_id)
     → interpret_results(result_ids)
  → Agent 将结果以自然语言返回给用户

场景2: Web前端调用 (研究用户)
  用户在界面中点击按钮 → 前端通过MCP协议调用同一组工具
  → 结果在Web界面中以图表形式呈现

场景3: 混合模式
  用户在Web界面中完成分析 → 点击"AI解读"按钮 
  → 前端将session_id传给MCP interpret_results 
  → 大模型生成解读文本 → 显示在Web界面AI面板中
```

### MCP Server配置示例

```json
{
  "mcpServers": {
    "mr-analysis": {
      "command": "python",
      "args": ["-m", "mr_analysis_mcp.server"],
      "env": {
        "GWAS_CACHE_DIR": "/data/gwas_cache",
        "LD_REFERENCE_DIR": "/data/ld_reference",
        "R_LIBS_USER": "/data/r_packages",
        "MAX_WORKERS": "4"
      }
    }
  }
}
```

---

## 四、实现路线图

### Phase 1: 核心MVP（6-8周）
- [x] MCP Server 基础框架 + 8个核心工具
  - `search_gwas`, `fetch_gwas`, `harmonise_data`, `select_instruments`
  - `run_mr` (IVW + MR-Egger + Weighted Median)
  - `sensitivity_analysis`, `generate_report`, `create_session`
- [x] 最小Web前端
  - 研究设计向导 (暴露+结局选择)
  - 基础MR结果展示 (森林图 + 散点图 + 表格)
  - 会话管理
- [x] Docker部署方案

### Phase 2: 功能扩展（6-8周）
- [ ] 高级MR方法 (MR-PRESSO, MR-RAPS, cML-MA, MVMR)
- [ ] 共定位分析 (`run_colocalization`)
- [ ] IV探索仪表盘
- [ ] 敏感性分析完整可视化
- [ ] AI助手面板 (调用大模型解读)

### Phase 3: 高级功能（6-8周）
- [ ] Phenome-wide MR (`phenome_wide_mr`)
- [ ] 药物靶点MR (`drug_target_mr`)
- [ ] 中介分析 (`mediation_mr`)
- [ ] 双向MR (`bidirectional_mr`)
- [ ] 自定义GWAS上传
- [ ] R/Python脚本导出

### Phase 4: 完善与发布（4-6周）
- [ ] 多语言报告生成 (中/英)
- [ ] 共定位可视化
- [ ] 多用户支持 + 权限
- [ ] 性能优化 (GWAS缓存策略)
- [ ] 文档 + 教程 + 示例项目
- [ ] PyPI 发布 + MCP应用市场提交

---

## 五、风险评估与缓解

| 风险 | 影响 | 缓解措施 |
|------|------|---------|
| GWAS API不稳定 | 数据获取失败 | 多数据源冗余 + 本地缓存 + 定期同步 |
| LD参考面板过大 | 部署困难 | 提供精简版 (1kG Phase 3 EUR only, ~3GB) |
| R/Python集成复杂度 | 开发延迟 | 优先纯Python实现核心方法，R方法通过subprocess隔离调用 |
| 大模型误读统计结果 | 用户误信错误结论 | interpret_results 强制返回置信度评估 + 局限性列表 |
| 低质量研究被快速生成 | 学术污染 | 每个报告强制包含稳健性评级和质量警告 |

---

## 六、竞争力分析

### 现有工具对比

| 特性 | TwoSampleMR (R) | MR-Base Web | SMR (软件) | 本平台 |
|------|----------------|-------------|-----------|--------|
| 编程门槛 | 需R知识 | 无需 | 需命令行 | 无需/LLM均可 |
| MCP支持 | ❌ | ❌ | ❌ | ✅ |
| 大模型集成 | ❌ | ❌ | ❌ | ✅ |
| 解释性报告 | ❌ | 有限 | ❌ | ✅ (LLM驱动) |
| 药物靶点管道 | 手动 | ❌ | 部分 | ✅ 自动化 |
| 多祖先支持 | 部分 | ❌ | ❌ | ✅ |
| 前端可视化 | ❌ | ✅ (有限) | ❌ | ✅ |
| 共定位 | ❌ | ❌ | 部分 | ✅ |
| 可复现导出 | 脚本 | ❌ | ❌ | ✅ 脚本+JSON |
| 批处理/API | 脚本 | ❌ | 脚本 | ✅ MCP + REST |
```

---

*提案版本: v1.0 | 日期: 2026-06-12*
