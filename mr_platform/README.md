# Causal-MCP

基于「MCP 服务 + Web 前端」双层架构的孟德尔随机化自动化分析平台。v3 目标是支持可发表级别的真实数据验证、主流工具 benchmark、多组学扩展、LLM 可信解释和药物靶点优先级分析。

---

## 目录

- [快速开始](#快速开始)
- [项目架构](#项目架构)
- [MCP Server 使用](#mcp-server-使用)
  - [安装与启动](#安装与启动)
  - [工具清单](#工具清单)
  - [大模型调用示例](#大模型调用示例)
- [Web 前端使用](#web-前端使用)
  - [安装与启动](#安装与启动-1)
  - [分析流程](#分析流程)
- [API 参考](#api-参考)
- [开发指南](#开发指南)
- [Docker 部署](#docker-部署)
- [项目结构](#项目结构)
- [技术栈](#技术栈)
- [许可证](#许可证)

---

## 快速开始

### 前置条件

- Python 3.10+
- Node.js 24+ (仅 Web 前端需要；CI 使用 Node.js 24)
- (可选) R 4.0+ 用于 coloc/MR-PRESSO
- (可选) plink2 用于 LD clumping

### 一键启动（推荐）

```bash
# Windows PowerShell
cd mr_platform
.\scripts\start_v2_dev.ps1

# macOS/Linux
cd mr_platform
bash scripts/start_v2_dev.sh
```

打开 `http://localhost:3000`。顶部状态条会显示当前是 Real MCP data mode 还是 Demo fallback mode。

首次运行前如未安装依赖：

```bash
cd mr_platform
pip install -e .
cd web
npm install
```

---

## 项目架构

```
┌─────────────────────────────────────────┐
│            Web 前端 (React)              │
│  研究设计 → IV选择 → MR分析 → 报告       │
└──────────────┬──────────────────────────┘
               │ MCP / HTTP
┌──────────────┴──────────────────────────┐
│          MCP Server (Python)             │
│  23 个工具：search_gwas, run_mr,         │
│  coloc, QTL-MR, mediation, drug_target  │
│  ┌─────────────────────────────────┐    │
│  │ 计算引擎 (Python + R subprocess) │    │
│  │ IVW, MR-Egger, WMedian, MVMR,   │    │
│  │ coloc, Steiger, F-stat ...      │    │
│  └─────────────────────────────────┘    │
│  ┌─────────────────────────────────┐    │
│  │ 数据层 (GWAS 缓存 + LD 参考)     │    │
│  └─────────────────────────────────┘    │
└─────────────────────────────────────────┘
```

---

## MCP Server 使用

### 安装与启动

```bash
# 从 PyPI 安装 (未来)
pip install mr-analysis-mcp

# 或从源码安装
cd mr_platform
pip install -e . --break-system-packages
```

#### 配置 Claude/Cowork 使用

在 Claude 的 MCP 配置文件中添加：

```json
{
  "mcpServers": {
    "mr-analysis": {
      "command": "python",
      "args": ["-m", "mr_analysis_mcp.server"],
      "env": {
        "GWAS_CACHE_DIR": "/data/gwas_cache",
        "LD_REFERENCE_DIR": "/data/ld_reference",
        "R_LIBS_USER": "/data/r_packages"
      }
    }
  }
}
```

### 工具清单

| # | 工具名 | 功能 | 类别 |
|---|--------|------|------|
| 1 | `search_gwas` | 搜索 GWAS 数据集（15个内置，支持 IEU OpenGWAS 扩展） | 数据层 |
| 2 | `fetch_gwas` | 获取 GWAS 汇总统计量 | 数据层 |
| 3 | `harmonise_data` | 协调暴露和结局等位基因方向 | 数据处理 |
| 4 | `select_instruments` | 选择工具变量（p值→LD clumping→F统计量→Steiger） | IV选择 |
| 5 | `run_mr` | 执行 MR 分析（IVW/MR-Egger/Weighted Median/Weighted Mode） | 核心分析 |
| 6 | `sensitivity_analysis` | 敏感性分析（异质性/多效性/LOO/单SNP/MR-PRESSO/稳健性评级） | 核心分析 |
| 7 | `multivariable_mr` | 多变量 MR（加权最小二乘法 + 条件F统计量） | 高级分析 |
| 8 | `bidirectional_mr` | 双向 MR（正向+反向+Steiger+结论合成） | 高级分析 |
| 9 | `phenome_wide_mr` | Phe-MR 扫描（单暴露×多结局，BH FDR 校正） | 高级分析 |
| 10 | `drug_target_mr` | 药物靶点 MR（cis-MR+可成药基因组+优先级评分） | 高级分析 |
| 11 | `create_session` | 创建分析会话 | 会话管理 |
| 12 | `get_session_summary` | 获取会话分析链条 | 会话管理 |
| 13 | `export_session` | 导出为 R/Python/JSON 脚本 | 会话管理 |
| 14 | `generate_report` | 生成 STROBE-MR 兼容报告（中/英文） | 报告 |
| 15 | `interpret_results` | 基于分析结果生成受众适配解读 | 报告 |
| 16 | `recommend_methods` | 根据数据特征推荐 MR 方法组合 | 辅助 |
| 17 | `run_colocalization` | 贝叶斯共定位（coloc.abf, PP.H0-H4） | 高级分析 |
| 18 | `search_qtl` | 搜索本地 pQTL/eQTL/mQTL/sQTL 特征 | 多组学 |
| 19 | `fetch_qtl` | 加载本地 QTL 特征到统一 schema | 多组学 |
| 20 | `run_qtl_mr` | 分子 QTL → 结局 MR（cis-MR） | 多组学 |
| 21 | `mediation_mr` | 两步中介 MR | 高级分析 |
| 22 | `multi_exposure_mr` | 多暴露 → 单结局 MR | 高级分析 |
| 23 | `multi_outcome_mr` | 单暴露 → 多结局 MR + BH-FDR | 高级分析 |

### 大模型调用示例

#### 标准两样本 MR

```
用户: 用 BMI 作为暴露，冠心病作为结局，运行 MR 分析

Claude 将依次调用:
1. search_gwas("body mass index")     → 返回 GWAS 列表，选择 ieu-b-40
2. search_gwas("coronary heart disease") → 选择 ieu-a-7
3. create_session("BMI → CHD MR Analysis")
4. fetch_gwas("ieu-b-40") + fetch_gwas("ieu-a-7")
5. harmonise_data("ieu-b-40", "ieu-a-7")
6. select_instruments("ieu-b-40", "ieu-a-7")
7. run_mr("ieu-b-40", "ieu-a-7", methods=["ivw","mr_egger","weighted_median"])
8. sensitivity_analysis("ieu-b-40", "ieu-a-7")
9. interpret_results(session_id)
10. generate_report(session_id, language="zh")
```

#### 药物靶点 MR

```
用户: 评估 PCSK9 蛋白水平对冠心病的因果效应

Claude 将依次调用:
1. search_gwas("PCSK9 protein")       → 选择 pQTL 数据集
2. search_gwas("coronary heart disease") → 选择疾病数据集
3. drug_target_mr(
     protein_qtl_gwas_id="...",
     disease_gwas_id="ieu-a-7",
     gene_name="PCSK9"
   )
→ 返回: 优先级评分 70/100, 已知药物 [alirocumab, evolocumab]
```

#### Phe-MR 扫描

```
用户: 用 LDL 胆固醇扫描所有已加载的结局表型

Claude 将依次调用:
1. fetch_gwas("ieu-a-300")  # LDL
2. [批量 fetch_gwas 加载多个结局]
3. phenome_wide_mr("ieu-a-300", fdr_method="bh")
→ 返回: 按疾病类别分组的显著关联列表
```

---

## Web 前端使用

### 安装与启动

```bash
cd mr_platform/web
npm ci
npm run dev
```

打开浏览器访问 `http://localhost:3000`。

> **注意**：Web 前端内置了 Mock 数据层。当 MCP Server 未启动时，前端自动使用模拟数据运行，方便开发和演示。连接真实 MCP Server 后自动切换。

### 分析流程

整个分析分为 6 个步骤，通过左侧边栏导航：

#### 步骤 1：研究设计

- 输入研究假设（可选）
- 搜索暴露性状（如 "body mass index"）
- 从搜索结果中选择 GWAS 数据集（每个数据集显示样本量、人群、年份、PMID）
- 搜索并选择结局性状
- 系统自动推荐合适的 MR 方法组合
- 点击「开始分析」创建会话

#### 步骤 2-4：MR 分析与敏感性检验

- 自动执行完整的分析管道：
  1. 加载 GWAS 数据
  2. 工具变量选择（p<5e-8, LD clumping, F>10, Steiger 过滤）
  3. 运行 4 种 MR 方法（IVW + MR-Egger + Weighted Median + Weighted Mode）
  4. 全套敏感性分析
- 可视化输出：
  - **森林图**：SVG 绘制，显示各方法的效应估计和 95% CI
  - **结果表格**：主结果 ★ 高亮，包含 OR（二分类结局）
  - **诊断信息**：异质性（Q/I²）、多效性（MR-Egger intercept）、方法一致性
  - **Leave-one-out 图**：逐个剔除 SNP 后的效应变化
- 点击「重新分析」可随时更新结果

#### 步骤 5：高级分析

| 分析类型 | 功能 | 用途 |
|---------|------|------|
| **双向 MR** | 同时检验 A→B 和 B→A | 排除反向因果关系 |
| **Phe-MR 扫描** | 单暴露 × 多结局系统性扫描 | 发现新的因果关系和潜在副作用 |
| **药物靶点** | cis-MR + 可成药基因组 + 优先级评分 | 药物靶点发现和再利用 |
| **因果网络** | 多性状因果图 | 即将推出 |

药物靶点分析包含：
- 27 个已知可成药基因数据库（Tier 1: 已获批药物, Tier 2: 临床试验阶段）
- 优先级评分 0-100（MR证据 40 + 可成药性 30 + IV强度 20 + 样本量 10）
- 已知药物列表和机制信息

#### 步骤 6：报告生成

- 支持中文/英文双语
- 符合 STROBE-MR 报告规范
- 包含：研究设计、IV 选择、主要结果、敏感性分析、局限性、数据来源
- 导出格式：
  - **Markdown** — 可直接复制或保存
  - **JSON** — 完整分析数据
  - **R 脚本** — 使用 TwoSampleMR 包的复现代码
  - **Python 脚本** — 使用本平台的复现代码

---

## API 参考

### MR 方法实现对照

| 方法 | 函数 | 参考文献 |
|------|------|---------|
| IVW (固定效应) | `ivw_fixed_effect()` | Burgess et al. (2013) *Genetic Epidemiology* |
| IVW (乘性随机效应) | `ivw_multiplicative_random_effects()` | Bowden et al. (2018) *IJE* |
| MR-Egger | `mr_egger()` | Bowden et al. (2015) *IJE* |
| Weighted Median | `weighted_median()` | Bowden et al. (2016) *IJE* |
| Weighted Mode | `weighted_mode()` | Hartwig et al. (2017) *IJE* |
| MVMR | `multivariable_mr()` | Burgess & Thompson (2015); Sanderson et al. (2019) |
| Steiger 方向检验 | `steiger_directionality_test()` | Hemani et al. (2017) *eLife* |

### 药物靶点评分系统

| 维度 | 最高分 | 评分标准 |
|------|--------|---------|
| MR 证据 | 40 | p<1e-10: 40, p<1e-6: 32, p<1e-4: 24, p<0.01: 16, p<0.05: 8 |
| 可成药性 | 30 | 抑制剂/拮抗剂: 30, 其他机制: 20, 未知: 5 |
| IV 强度 | 20 | mean F>100: 20, >50: 15, >10: 10 |
| 样本量 | 10 | n>50000: 10, n>10000: 5 |

- **high priority**: ≥70 分
- **medium priority**: 40-69 分
- **low priority**: <40 分

### GWAS 数据集目录

**内置目录：** 15 个常用 GWAS 数据集的元数据已预置。完整的 GWAS 数据集列表通过 IEU OpenGWAS API 可动态检索超过 40,000 个 GWAS。

**获取真实数据（四种方式）：**

| 方式 | 操作 | 适用场景 |
|------|------|---------|
| **IEU OpenGWAS API**（推荐） | 设置环境变量 `OPENGWAS_JWT=<你的token>` | 公开 GWAS 数据，无需手动下载 |
| **导入自有 GWAS** | 将 Parquet 文件放入 `data/gwas_db/`，自动识别 | 自有 GWAS 汇总统计，零代码 |
| **CSV 上传** | Web 前端上传 CSV/VCF 文件 | 自有 GWAS 数据 |
| **手动缓存** | 调用 `GWASDataCache.save_gwas_data()` | 批量预加载常用数据 |

> 📖 **新手入门**：如果你有自己的 GWAS 汇总统计，想把它们用于 MR 分析，请先阅读 [导入自有 GWAS 数据指南](docs/custom_gwas_import_guide.md)。只需把数据整理成 Parquet 放入指定目录，平台自动识别，无需改代码。

**IEU OpenGWAS API 使用方法：**

1. 打开 https://api.opengwas.io/profile 注册/登录
2. 生成 JWT Token（有效期 14 天）
3. 设置环境变量：
   ```bash
   export OPENGWAS_JWT="你的token"
   # 或在 MCP 配置的 env 字段中设置
   ```
4. 之后调用 `fetch_gwas` 时会自动从 API 下载真实数据并本地缓存为 Parquet 文件

数据优先级：**API 实时下载 → 本地缓存 → Demo 模拟数据**（自动逐级回退）

内置 15 个常用 GWAS 数据集：

| ID | 性状 | 样本量 | 人群 |
|----|------|--------|------|
| ieu-b-40 | 体重指数 (BMI) | 681,275 | 欧洲 |
| ieu-a-2 | 体重指数 (BMI) | 339,224 | 欧洲 |
| ieu-a-7 | 冠心病 | 184,305 | 混合 |
| ieu-a-97 | 房颤 | 537,409 | 混合 |
| ieu-a-23 | 2型糖尿病 | 149,821 | 欧洲 |
| ieu-a-299 | HDL 胆固醇 | 188,577 | 混合 |
| ieu-a-300 | LDL 胆固醇 | 188,577 | 混合 |
| ieu-a-302 | 甘油三酯 | 188,577 | 混合 |
| ieu-a-25 | 收缩压 | 201,529 | 欧洲 |
| ieu-a-89 | 身高 | 253,288 | 欧洲 |
| ieu-a-31 | 类风湿关节炎 | 103,638 | 混合 |
| ieu-a-794 | C反应蛋白 | 204,402 | 欧洲 |
| ieu-b-25 | 吸烟起始 | 1,232,091 | 欧洲 |
| ieu-a-66 | 阿尔茨海默病 | 74,046 | 欧洲 |
| ieu-b-73 | 饮酒量 | 941,280 | 欧洲 |

---

## 开发指南

### 运行测试

```bash
cd mr_platform
python -m pytest tests -q
ruff check src tests

# 当前状态：110/110 测试通过；ruff clean
```

### 前端验证

```bash
cd mr_platform/web
npm ci
npm audit --audit-level=moderate
npm run build

# 当前状态：0 vulnerabilities；production build 通过
```

### 代码审查

项目内置了 `bioinformatics-mr-review` 技能，包含 MR 方法的领域知识。审查会检查：

- MR 方法选择是否适合数据特征
- LD clumping 参数是否记录
- 敏感性分析是否覆盖异质性/多效性/LOO
- 边界情况错误处理
- STROBE-MR 报告合规性

### 开发日志

详细的开发记录见 [DEVLOG.md](mr_platform/DEVLOG.md)，包含：
- 每个 Phase 的完成内容
- 3 次生信专家审查的发现和修复
- 技术决策记录

---

## Docker 部署

```bash
# 构建 MCP Server 镜像
cd mr_platform
docker build -t mr-analysis-mcp -f docker/Dockerfile .

# 运行
docker run -p 8765:8765 \
  -v /path/to/gwas_cache:/data/gwas_cache \
  -v /path/to/ld_reference:/data/ld_reference \
  mr-analysis-mcp
```

---

## 项目结构

```
mr_platform/
├── pyproject.toml                          # Python 项目配置
├── DEVLOG.md                               # 开发日志
├── plan_v1.md                              # 开发计划（项目根目录）
├── src/mr_analysis_mcp/
│   ├── __init__.py
│   ├── server.py                           # MCP Server（23 tools）
│   ├── engine/
│   │   ├── __init__.py
│   │   ├── mr_methods.py                   # 核心 MR 引擎（IVW/Egger/WMedian/WMode）
│   │   ├── iv_selection.py                 # IV 选择（LD clumping/F-stat/Steiger）
│   │   ├── advanced_mr.py                  # 高级分析（MVMR/Bidirectional/Phe-MR/Drug-target）
│   │   ├── coloc.py                        # 贝叶斯共定位
│   │   ├── mediation.py                    # 中介 MR
│   │   ├── mr_presso.py                    # MR-PRESSO（R优先/Python后备）
│   │   ├── mr_raps.py                      # MR-RAPS（R优先/Python后备）
│   │   ├── grounding.py                    # grounded 解释与审计
│   │   └── r_bridge.py                     # R subprocess 桥接
│   └── data/
│       ├── __init__.py
│       ├── gwas_data.py                    # GWAS 元数据索引 + 缓存层
│       ├── harmonise.py                    # 等位基因协调
│       ├── opengwas_client.py              # IEU OpenGWAS API 客户端
│       ├── qtl_schema.py                   # 统一 QTL schema
│       └── qtl_sources.py                  # 本地 QTL 文件适配器
├── tests/test_engine/
│   ├── test_mr_methods.py                  # 核心 MR 方法测试
│   ├── test_data_layer.py                  # GWAS/cache/harmonise/OpenGWAS 数据层测试
│   ├── test_coloc.py                       # 共定位测试
│   ├── test_grounding.py                   # 解释审计测试
│   ├── test_iv_selection.py                # IV 选择测试
│   ├── test_mediation.py                   # QTL schema + 中介测试
│   ├── test_mr_presso.py                   # MR-PRESSO 后备实现测试
│   ├── test_mr_raps.py                     # MR-RAPS 后备实现测试
│   └── test_r_bridge.py                    # R 桥接测试
├── docker/
│   └── Dockerfile                          # Docker 部署配置
└── web/                                    # Web 前端
    ├── index.html
    ├── vite.config.ts
    ├── tailwind.config.js
    └── src/
        ├── main.tsx                        # React 入口
        ├── index.css                       # Tailwind + 自定义样式
        ├── types.ts                        # TypeScript 类型定义
        ├── store.ts                        # Zustand 状态管理
        ├── mcp.ts                          # MCP 桥接层 + Mock 数据
        ├── App.tsx                         # 主应用布局
        └── components/
            ├── Sidebar.tsx                 # 侧边栏导航 + 操作日志
            ├── StudyDesign.tsx             # 研究设计向导
            ├── MRAnalysis.tsx              # MR 分析面板 + SVG 森林图
            ├── AdvancedAnalysis.tsx        # 高级分析（双向/Phe-MR/药物靶点）
            └── ReportPanel.tsx             # 报告生成与导出
```

**验证状态：Python 110 tests passed；ruff clean；Web production build passed；npm audit 0 vulnerabilities。**

---

## 技术栈

| 层 | 技术 | 用途 |
|----|------|------|
| MCP Server | Python 3.10+ | MCP 协议实现 |
| 计算引擎 | NumPy, SciPy, statsmodels | 统计计算 |
| 可视化 | SVG (自绘) | 森林图、LOO 图 |
| Web 前端 | React 18, TypeScript | 用户界面 |
| 样式 | Tailwind CSS | 组件样式 |
| 状态管理 | Zustand | 应用状态 |
| 图标 | Lucide React | UI 图标 |
| 部署 | Docker | 容器化 |
| (可选) | R 4.0+, plink2 | coloc, LD clumping |

---

## 开发状态

| Phase | 内容 | 状态 |
|-------|------|------|
| Phase 1 | MCP Server 核心基础 | ✅ 完成 |
| Phase 2 | Web 前端 MVP | ✅ 完成 |
| Phase 3 | 高级分析功能 | ✅ 完成 |
| Phase 4 | 完善与发布、CI、文档同步 | ✅ 完成 |

3 次生信专家审查全部通过 ✅

---

## 许可证

MIT License
