# 导入自有 GWAS 数据 — 用户指南

**版本**：2026-07-08
**适用人群**：已有 GWAS 汇总统计数据，想在 Causal-MCP 中直接使用的研究者
**难度**：入门级，无需修改代码

---

## 一分钟速览

把你自己的 GWAS 汇总统计做成 Parquet 文件，放到 `data/gwas_db/` 目录，Causal-MCP 自动识别和加载。

```
你的操作                          Causal-MCP 的响应
────────────                      ─────────────────
① 准备数据 (列名对齐)
② 存为 .parquet 文件
③ 放入 data/gwas_db/       →     自动出现在可用列表中
④ 调用 load("你的ID")     →     返回完整 DataFrame
```

**不需要**：改代码、注册数据集、重启服务、更新配置文件。

---

## 第一步：准备数据

### 1.1 你的数据必须包含以下列

Causal-MCP 对列名的要求很宽松——大小写不敏感，支持多种别名。但最终会被标准化为统一名称。

| 含义 | 推荐列名 | 也接受 | 是否必须 |
|---|---|---|---|
| SNP ID | `rsid` | — | ✅ 必须 |
| 染色体 | `chr` | `chromosome` | ✅ 必须 |
| 位置 (bp) | `position` | `pos`, `bp` | ✅ 必须 |
| 效应等位基因 | `ea` | `effect_allele` | ✅ 必须 |
| 非效应等位基因 | `oa` | `nea`, `other_allele` | ✅ 必须 |
| 效应等位基因频率 | `eaf` | — | 推荐 |
| 效应值 | `beta` | `effect` | ✅ 必须 |
| 标准误 | `se` | `standard_error` | ✅ 必须 |
| P 值 | `p` | `pval`, `p_value` | ✅ 必须 |
| 样本量 | `n` | `sample_size`, `samplesize` | 推荐 |

> **关于 beta**：如果你手里是 OR（比值比，用于二分类结局），需要用 `beta = ln(OR)` 转换。如果你手里是线性回归的 beta，直接使用即可。

### 1.2 数据来源示例

无论你的数据来自哪里，只要整理成上述列名即可：

| 来源 | 原始格式 | 处理方式 |
|---|---|---|
| PLINK 输出 | `.assoc.linear` / `.glm.logistic` | 重命名列 → 导出 Parquet |
| SAIGE / REGENIE | `.txt.gz` | 读入 pandas → 列名映射 → 导出 Parquet |
| 自己跑的 meta-analysis | `.csv` / `.tsv` | 同上 |
| 从 GWAS Catalog 下载 | `.tsv.gz` | 同上 |
| 文献中提取的 lead SNPs | 手动整理 | 直接构造 DataFrame → 导出 Parquet |

### 1.3 最小可工作的 Python 示例

```python
import pandas as pd

# 假设你的原始数据长这样（列名随意）
raw = pd.read_csv("my_gwas_results.csv")

# 做列名映射
df = pd.DataFrame({
    "rsid":     raw["SNP"],
    "chr":      raw["CHR"],
    "position": raw["BP"],
    "ea":       raw["A1"],
    "oa":       raw["A2"],
    "eaf":      raw["FREQ"],
    "beta":     raw["BETA"],
    "se":       raw["SE"],
    "p":        raw["P"],
    "n":        50000,  # 你的样本量
})

# 存入 data/gwas_db/
df.to_parquet("data/gwas_db/my-study-gwas.parquet", index=False)
```

---

## 第二步：放入目录

将 `.parquet` 文件放入：

```
mr_platform/data/gwas_db/
```

### 命名规则

- **文件名（去掉 `.parquet`）= GWAS ID**
- 例如 `my-bmi-eur-gwas.parquet` → ID 为 `my-bmi-eur-gwas`
- 建议用有意义的名称：`[性状缩写]-[人群]-[年份].parquet`

### 目录结构示例

```
mr_platform/data/gwas_db/
├── manifest.json                  ← 已有，无需修改
├── ieu-a-2.parquet                ← 预置数据
├── ieu-a-7.parquet                ← 预置数据
├── bbj-a-1.parquet                ← 预置数据
├── my-bmi-eur-gwas.parquet        ← 你刚放进去的 ✅
└── colorectal-crc-eur.parquet     ← 你刚放进去的 ✅
```

---

## 第三步：验证

### 3.1 确认文件被发现

```python
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB

db = LocalGWASDB()

# 查看所有可用 GWAS（你的应该在里面）
print(db.list_available())
# → ['bbj-a-1', ..., 'my-bmi-eur-gwas', ...]

# 确认你的 ID 存在
print(db.has("my-bmi-eur-gwas"))
# → True
```

### 3.2 确认数据正确加载

```python
# 加载数据
data = db.load("my-bmi-eur-gwas")

print(f"行数: {len(data)}")
print(f"列: {list(data.columns)}")
print(data.head())

# 检查关键统计
print(f"全基因组显著 SNP (p<5e-8): {len(data[data['pval'] < 5e-8])}")
print(f"最小 P 值: {data['pval'].min():.2e}")
```

> 注意：加载后列名会被标准化——`position` → `pos`，`p` → `pval`。

---

## 第四步：在 Web 界面中使用

启动 HTTP bridge 和前端后，你的自定义 GWAS 会自动出现在可搜索的数据集列表中。

```powershell
# 终端 1：启动后端
cd mr_platform
causal-mcp-http --host 127.0.0.1 --port 8765

# 终端 2：启动前端
cd mr_platform\web
npm run dev
```

在 Web UI 中搜索你的性状关键词，如果你的 `manifest.json` 中登记了 trait 信息，会直接出现在搜索结果中。

---

## 第五步（可选）：注册元数据以支持搜索

如果想让你的 GWAS 在 Web 界面通过关键词搜到，在 `manifest.json` 中添加条目：

```json
{
  "datasets": {
    ...已有的条目...,
    "my-bmi-eur-gwas": {
      "id": "my-bmi-eur-gwas",
      "trait": "Body mass index",
      "n_rows": 8500000,
      "sample_size": 500000,
      "columns": ["rsid", "chr", "position", "ea", "oa", "eaf", "beta", "se", "p", "n"]
    }
  }
}
```

> 不更新 manifest 也不影响加载，只是搜索时搜不到你的数据。

---

## 数据加载优先级

当你通过 `load()` 或 `fetch_gwas` 请求某个 GWAS ID 时，系统按此顺序查找：

```
第 1 优先级：data/gwas_db/<id>.parquet        ← 你的自定义数据在这里，最快
第 2 优先级：~/.mr_analysis/gwas_cache/        ← OpenGWAS 曾下载过的缓存
第 3 优先级：https://api.opengwas.io           ← 在线实时获取（需 JWT）
第 4 优先级：内置演示数据                       ← 仅用于 UI 测试，不可用于论文
```

如果你的文件 ID 与 OpenGWAS 上的某个 ID 同名（比如你也命名了一个 `ieu-a-2.parquet`），**你的本地文件优先级最高**——系统会直接用本地版本，不会去 OpenGWAS 拉取。

---

## 进阶：从 R 导出 GWAS 数据

如果你在 R 中处理 GWAS 数据，可以先导出为 CSV，再用 Python 转 Parquet：

```r
# R 中导出
write.csv(gwas_data, "my_gwas.csv", row.names = FALSE)
```

```python
# Python 中转
import pandas as pd
df = pd.read_csv("my_gwas.csv")
df = df.rename(columns={
    "SNP": "rsid", "CHR": "chr", "BP": "position",
    "A1": "ea", "A2": "oa", "BETA": "beta", "SE": "se", "P": "p"
})
df["n"] = 123456  # 填上你的样本量
df.to_parquet("data/gwas_db/my-gwas.parquet", index=False)
```

---

## 完整实操示例

以**结直肠癌 GWAS**（16 个文献已知的 lead SNPs，手动整理）为例：

### 数据来源

| 文献 | 信息 |
|---|---|
| Laskar et al. 2024, *Annals of Oncology* | 早发 CRC GWAS，12 个位点 |
| 跨人群精细定位, *Nature Communications* 2024 | 4 个东亚/欧洲共享位点 |

### 代码

```python
import pandas as pd
import numpy as np

# 文献中的位点信息
loci = [
    {"rsid": "rs16892766", "chr": 8,  "pos": 128413000, "ea": "A", "oa": "C",
     "eaf": 0.08,  "or": 1.33, "ci_low": 1.22, "ci_high": 1.45, "p": 3.56e-18},
    {"rsid": "rs73376930", "chr": 15, "pos": 33000000,  "ea": "A", "oa": "G",
     "eaf": 0.14,  "or": 1.28, "ci_low": 1.20, "ci_high": 1.35, "p": 7.05e-38},
    # ... 其余位点 ...
]

# 转换为 Causal-MCP 格式
records = []
for s in loci:
    beta = np.log(s["or"])                              # OR → beta
    se = (np.log(s["ci_high"]) - np.log(s["ci_low"])) / (2 * 1.96)  # CI → SE
    records.append({
        "rsid": s["rsid"], "chr": s["chr"], "position": s["pos"],
        "ea": s["ea"], "oa": s["oa"], "eaf": s["eaf"],
        "beta": round(beta, 6), "se": round(se, 6),
        "p": s["p"], "n": 184305,
    })

df = pd.DataFrame(records)

# 保存
df.to_parquet("data/gwas_db/crc-eur-gwas-2024.parquet", index=False)
```

### 验证结果

```
load() 返回 16 行
rs16892766: beta=0.2852, OR=1.33 → 与文献一致 ✅
全部 16 个 SNP 加载正确
```

---

## 常见问题

### Q: 我的数据没有 rsID，只有 chr:pos，怎么办？

可以在 `rsid` 列填入 `chr:pos` 格式的标识符，如 `"1:55464527"`。但建议尽量匹配 rsID，因为 harmonisation 步骤依赖 rsID 做等位基因对齐。

### Q: 我的列名不一样怎么办？

不需要重命名源文件。在读入 pandas 后用 `.rename()` 映射一次就行（见上面的示例代码）。

### Q: 文件很大（几百万行），Parquet 合适吗？

合适。Parquet 是列式压缩格式，GWAS 规模的表格数据通常压缩率很高（10:1 甚至更好），且加载速度远快于 CSV。

### Q: 能不能用 CSV 代替 Parquet？

不能。`LocalGWASDB` 只扫描 `.parquet` 文件。不过 CSV 转 Parquet 只需一行：

```python
pd.read_csv("my_data.csv").to_parquet("my_data.parquet", index=False)
```

### Q: 我放了文件但 `list_available()` 里没有？

检查清单：
- [ ] 文件扩展名是 `.parquet` 吗？
- [ ] 文件直接放在 `data/gwas_db/` 目录下吗（不是子目录）？
- [ ] 文件名不含特殊字符吗？
- [ ] 文件可以被 pandas 读取吗？用 `pd.read_parquet("你的文件.parquet")` 单独测试。

### Q: 我想要把数据分享给同事，怎么办？

直接把 `.parquet` 文件发给他们，放入他们的 `data/gwas_db/` 即可。无需导出项目配置。

---

## 总结

| 步骤 | 操作 |
|---|---|
| 1 | 确保数据包含 `rsid, chr, position, ea, oa, beta, se, p` 列 |
| 2 | `df.to_parquet("data/gwas_db/<你的ID>.parquet", index=False)` |
| 3 | `db.load("<你的ID>")` 验证 |
| 4 | （可选）更新 `manifest.json` 添加 trait 描述以支持搜索 |

全程无需修改 Causal-MCP 代码，无需注册，无需重启服务。
