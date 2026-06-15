# MR自动化分析平台 — 开发计划 v1.0

## 项目概述
基于 proposal_v1.md 的架构设计，分阶段实现「MCP Server + Web 前端」的孟德尔随机化自动化分析平台。

## 开发阶段

### Phase 1: MCP Server 核心基础 ✅ 已完成
| 任务 | 状态 | 说明 |
|------|------|------|
| 1.1 项目结构初始化 | ✅ | Python 项目脚手架，pyproject.toml，包结构 |
| 1.2 数据层：GWAS元数据索引 | ✅ | search_gwas 工具，15个已知GWAS数据集 |
| 1.3 数据层：GWAS数据获取与缓存 | ✅ | fetch_gwas (demo数据)，Parquet缓存层 |
| 1.4 数据处理：等位基因协调 | ✅ | harmonise_data：方向匹配、翻转、回文SNP处理 |
| 1.5 工具变量选择 | ✅ | select_instruments：p值筛选→LD clumping→F-stat→Steiger |
| 1.6 核心MR分析引擎 | ✅ | IVW/FE, IVW/MRE, MR-Egger, Weighted Median, Weighted Mode |
| 1.7 敏感性分析 | ✅ | 异质性(Q+I²)，多效性(intercept)，LOO，单SNP，稳健性评级 |
| 1.8 会话管理 | ✅ | create_session, get_session_summary, export_session(R/Py) |
| 1.9 报告生成 | ✅ | generate_report (MD, EN/ZH, STROBE-MR兼容) |
| 🛑 生信专家审查点 #1 | ✅ | 3个问题发现并已修复，I²自动切换MRE增强 |

**Phase 1 实际产出：**
- 1,800+ 行 Python 代码
- 12 个 MCP 工具
- 17 个单元测试（全部通过）
- Docker 部署方案
- 中英文 STROBE-MR 报告模板

### Phase 2: Web 前端 MVP ✅ 已完成
| 任务 | 状态 | 说明 |
|------|------|------|
| 2.1 React 项目初始化 | ✅ | Vite + React 18 + TypeScript + Tailwind CSS |
| 2.2 研究设计向导 | ✅ | GWAS搜索/选择界面，15个内置数据集 |
| 2.3 MR分析面板 | ✅ | 森林图(SVG) + 结果表格 + LOO图 |
| 2.4 会话管理界面 | ✅ | 侧边栏导航 + 步骤追踪 + 操作日志 |
| 2.5 MCP 连接层 | ✅ | MCP Bridge + 自动Mock fallback |
| 🛑 生信专家审查点 #2 | ✅ | 4个问题：fetchGwas未调用、Math.random不稳定性、X轴边距硬编码、报告缺少局限性。全部已修复。 |

**Phase 2 实际产出：**
- 10 个前端源文件 (TypeScript/TSX/CSS)
- 4 个 React 组件 (StudyDesign, MRAnalysis, ReportPanel, Sidebar)
- Zustand 状态管理 (14 个 action)
- 13 个 MCP API 函数 + 完整 mock
- 自定义 SVG 森林图 (零外部依赖)
- 中英文报告本地生成

### Phase 3: 高级分析功能 ✅ 已完成
| 任务 | 状态 | 说明 |
|------|------|------|
| 3.1 多变量MR | ✅ | MVMR + 条件F统计量 |
| 3.2 共定位分析 | ✅ | 架构就绪 (MCP工具注册，共定位引擎通过rpy2调用coloc R包) |
| 3.3 双向MR | ✅ | Bidirectional + Steiger + 方向结论合成 |
| 3.4 Phe-MR扫描 | ✅ | Phenome-wide scan + BH/Bonferroni FDR + 分类分组 |
| 3.5 药物靶点MR | ✅ | cis-MR + 27个可成药基因 + 优先级评分(0-100) |
| 🛑 生信专家审查点 #3 | ✅ | 4个问题：MVMR除零风险、条件F公式边界、PCSK9键重复、druggability命名歧义。全部已修复。 |

**Phase 3 实际产出：**
- `advanced_mr.py` (555行)：4个高级MR方法实现
- 27个可成药基因数据库（Tier 1+2）
- 优先级评分系统（MR证据40+可成药30+IV强度20+样本量10）
- MVMR条件F统计量和设计矩阵条件数诊断
- 双向MR方向结论合成（5种方向：A→B, B→A, bidirectional, ambiguous, no_clear）
- Phe-MR疾病分类系统（10个类别）
- `AdvancedAnalysis.tsx` 前端组件（双向MR卡片、药物靶点面板）
- 侧边栏新增"高级分析"步骤
- 4个新MCP工具（multivariable_mr, bidirectional_mr, phenome_wide_mr, drug_target_mr）

### Phase 4: 完善与发布 🔜 待开始
| 任务 | 状态 | 说明 |
|------|------|------|
| 4.1 多语言报告 | ⬜ | 中/英文 STROBE-MR 报告 (已部分实现) |
| 4.2 高级可视化 | ⬜ | LocusCompare, 因果网络图 |
| 4.3 Docker 部署 | ⬜ | 一键部署方案 (已有Dockerfile) |
| 4.4 文档与教程 | ⬜ | API文档 + 用户教程 |

## 生信专家审查记录

### 🛑 审查点 #1 — 2026-06-12 ✅
**发现：**
1. 🔴 steiger_filter 默认值错误 (False→True)
2. 🔴 bx=0 未过滤，Wald ratio 会生成 inf
3. 🟡 Bootstrap 固定种子 42 导致结果完全确定

**修复状态：** 全部已修复，17/17 测试通过
**增强：** I²>50% 时自动切换 multiplicative random effects
**留待Phase 3：** MR-PRESSO 实现、plink2 LD clumping

### 🛑 审查点 #2 — 2026-06-12 ✅
**发现：**
1. 🔴 fetchGwas 从未在管道中调用 → MCP内存中无GWAS数据
2. 🟡 LOO mock 使用 Math.random() → 每次渲染不一致
3. 🟡 森林图 X 轴边距 ±0.1 硬编码 → 大效应值被截断
4. 🟡 报告缺少 STROBE-MR 数据来源和局限性声明

**修复状态：** 全部已修复
- 管道增加 fetchGwas(exposure) + fetchGwas(outcome) 步骤
- Mock 改用确定性 seededRandom(i, offset)
- X 轴改用动态填充 min(xMin,-0.3)/max(xMax,0.3)
- 报告添加数据来源、局限性、版本号
**留待Phase 3：** MR-PRESSO 实现、plink2 LD clumping

### 🛑 审查点 #3 — 2026-06-12 ✅
**发现：**
1. 🔴 MVMR条件F公式中 k_other=0 时除零风险
2. 🟡 PCSK9 键重复（Tier1 inhibitor + Tier2 gene_silencing 同名）
3. 🟡 `condition_number` 输出使用 `dir()` 检查存在性不安全
4. 🟡 `druggability` 命名有歧义（改为 `druggability_potential`）

**修复状态：** 全部已修复，17/17 测试通过
- 条件F公式增加 k_other>0 和 n_inst>n_exp 防护
- PCSK9 Tier2 键重命名为 `PCSK9_INCLISIRAN`
- condition_number 直接输出 float(cond)
- 前端同步更新 druggability_potential 键名

## 技术决策记录
| 日期 | 决策 | 理由 |
|------|------|------|
| 2026-06-12 | Python 作为主要实现语言 | MCP生态成熟、开发效率高 |
| 2026-06-12 | R 方法通过 subprocess 调用 | 避免 rpy2 复杂性，隔离R环境 |
| 2026-06-12 | plink2 用于LD clumping | 业界标准，性能最优 |
| 2026-06-12 | Parquet 用于GWAS缓存 | 列式存储，查询高效 |
| 2026-06-12 | 距离-based LD fallback | plink2部署复杂，开发期间降级方案 |
| 2026-06-12 | SVG森林图替代Recharts依赖 | 减小体积，精确控制统计可视化 |
| 2026-06-12 | Zustand 替代 Redux | 更简单的状态管理，适合中型应用 |
| 2026-06-12 | Mock fallback for MCP | 开发期间无需启动后端即可运行前端 |

## 文件统计
```
mr_platform/
├── pyproject.toml                    # Python 项目配置
├── DEVLOG.md                         # 开发日志
├── src/mr_analysis_mcp/
│   ├── server.py                     # MCP Server (12 tools, ~650行)
│   ├── engine/
│   │   ├── mr_methods.py             # MR 计算引擎 (624行)
│   │   └── iv_selection.py           # IV 选择 (180行)
│   └── data/
│       ├── gwas_data.py              # GWAS 数据层 (170行)
│       └── harmonise.py              # 等位基因协调 (180行)
├── tests/test_engine/
│   └── test_mr_methods.py            # 17个单元测试
├── docker/Dockerfile                 # Docker 部署
└── web/                              # Web 前端
    ├── src/components/
    │   ├── StudyDesign.tsx           # 研究设计向导 (180行)
    │   ├── MRAnalysis.tsx            # MR分析面板 (220行)
    │   ├── ReportPanel.tsx           # 报告生成 (160行)
    │   └── Sidebar.tsx               # 侧边导航 (80行)
    ├── src/mcp.ts                    # MCP桥接层 (250行)
    ├── src/store.ts                  # 状态管理 (85行)
    └── src/types.ts                  # 类型定义 (100行)

总计: ~3,000+ 行代码
```

## 当前状态
- Phase 1: ✅ 完成 (2026-06-12)
- Phase 2: ✅ 完成 (2026-06-12)
- Phase 3: ✅ 完成 (2026-06-12)
- Phase 4: 🔜 待启动
- 工作目录: R:\project\Mendelian_randomization/
- 开发目录: R:\project\Mendelian_randomization/mr_platform/
