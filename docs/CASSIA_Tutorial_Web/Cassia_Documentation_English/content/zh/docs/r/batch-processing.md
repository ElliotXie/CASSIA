---
title: 批量处理
---

## 概述

批量处理允许您一次性注释单细胞数据集中的所有簇。CASSIA 并行处理多个簇，为每个簇生成带有详细推理的细胞类型预测。

---

## 快速开始

```R
runCASSIA_batch(
    marker = markers,
    output_name = "my_annotation",
    model = "anthropic/claude-sonnet-5.6",
    tissue = "brain",
    species = "human",
    provider = "openrouter"
)
```

---

## 输入

### 标记数据格式

CASSIA 接受三种输入格式：

**1. Seurat FindAllMarkers 输出（推荐）**

Seurat 的 `FindAllMarkers` 函数的标准输出，包含差异表达统计信息：

| p_val | avg_log2FC | pct.1 | pct.2 | p_val_adj | cluster | gene |
|-------|------------|-------|-------|-----------|---------|------|
| 0 | 3.02 | 0.973 | 0.152 | 0 | 0 | CD79A |
| 0 | 2.74 | 0.938 | 0.125 | 0 | 0 | MS4A1 |
| 0 | 2.54 | 0.935 | 0.138 | 0 | 0 | CD79B |
| 0 | 1.89 | 0.812 | 0.089 | 0 | 1 | IL7R |
| 0 | 1.76 | 0.756 | 0.112 | 0 | 1 | CCR7 |

**2. Scanpy rank_genes_groups 输出**

Scanpy 的 `sc.tl.rank_genes_groups()` 函数的输出，通常使用 `sc.get.rank_genes_groups_df()` 导出：

| group | names | scores | pvals | pvals_adj | logfoldchanges |
|-------|-------|--------|-------|-----------|----------------|
| 0 | CD79A | 28.53 | 0 | 0 | 3.02 |
| 0 | MS4A1 | 25.41 | 0 | 0 | 2.74 |
| 0 | CD79B | 24.89 | 0 | 0 | 2.54 |
| 1 | IL7R | 22.15 | 0 | 0 | 1.89 |
| 1 | CCR7 | 20.87 | 0 | 0 | 1.76 |

**3. 简化格式**

包含簇 ID 和逗号分隔标记基因的两列数据框：

| cluster | marker_genes |
|---------|--------------|
| 0 | CD79A,MS4A1,CD79B,HLA-DRA,TCL1A |
| 1 | IL7R,CCR7,LEF1,TCF7,FHIT,MAL |
| 2 | CD8A,CD8B,GZMK,CCL5,NKG7 |

### 加载标记数据

```R
# 选项1：直接使用 Seurat 的 FindAllMarkers 输出（推荐）
#（假设您已经有一个 Seurat 对象）
markers <- FindAllMarkers(seurat_obj)

# 选项2：加载 Scanpy rank_genes_groups 输出（导出为 CSV）
markers <- read.csv("scanpy_markers.csv")

# 选项3：加载您自己的简化格式标记数据
markers <- read.csv("path/to/your/markers.csv")

# 加载示例标记数据进行测试
markers <- loadExampleMarkers()

# 预览数据
head(markers)
```

---

## 参数

### 必需参数

| 参数 | 描述 |
|------|------|
| `marker` | 标记数据（数据框或文件路径） |
| `output_name` | 输出文件的基本名称 |
| `model` | LLM 模型 ID（见下方模型选择） |
| `tissue` | 组织类型（例如 `"brain"`、`"blood"`） |
| `species` | 物种（例如 `"human"`、`"mouse"`） |
| `provider` | API 提供商（`"openrouter"`、`"openai"`、`"anthropic"`）或自定义 base URL |

### 可选参数

| 参数 | 默认值 | 描述 |
|------|--------|------|
| `max_workers` | 10 | 并行工作进程数。建议使用约 75% 的 CPU 核心。 |
| `n_genes` | 50 | 每个簇使用的顶部标记基因数 |
| `additional_info` | `NULL` | 额外的实验上下文（见下方） |
| `temperature` | 0 | 输出随机性（0=确定性，1=创造性）。保持为 0 以获得可重复的结果。 |
| `validator_involvement` | `"v1"` | 验证强度：`"v1"`（中等）或 `"v0"`（高，较慢） |
| `reasoning` | `NULL` | 推理深度，适用于支持该参数的模型（如 GPT-6 系列）：`"low"`、`"medium"`、`"high"` |
| `ranking_method` | `"avg_log2FC"` | 基因排序：`"avg_log2FC"`、`"p_val_adj"`、`"pct_diff"`、`"Score"`、`"logfc_pval"`、`"rank_product"`、`"specificity"`、`"auc"`（见下文） |
| `ascending` | `NULL` | 排序方向（使用方法默认值） |
| `marker_filters` | `NULL` | 排序前使用的筛选条件（见下文） |
| `marker_layers` | `NULL` | 使用分层标记表中的哪些层（见[子聚类分析](subclustering-analysis.md#子聚类的分层标记基因)） |
| `include_parent_name` | `FALSE` | 在提示词中写出子簇的父群体名称（仅分层标记表；只在父群体标签可信且为宽泛谱系时使用） |
| `celltype_column` | `NULL` | 簇 ID 的列名 |
| `gene_column_name` | `NULL` | 基因符号的列名 |
| `max_retries` | 1 | 失败 API 调用的最大重试次数 |
| `validate_api_key_before_start` | `TRUE` | 开始前用一次很小的调用测试 API 密钥（自定义 base URL 会跳过） |

### 参数详情

**模型选择**
- OpenRouter 的默认模型为 `openai/gpt-6.1-terra`；`anthropic/claude-sonnet-5.6` 是高性能的替代选择
- 使用 `google/gemini-helium` 进行更快的初步分析
- 详细的模型推荐请参阅 [如何选择模型和提供商](setting-up-cassia.md#如何选择模型和提供商)

**标记基因选择**
- 默认：每个簇的前 50 个基因
- `ranking_method` 控制标记基因的排序和选择方式：
  - `"avg_log2FC"`（默认）：按平均 log2 倍数变化排序
  - `"p_val_adj"`：按调整后的 p 值排序（并列时，例如大量 p = 0 的基因，按 log2 倍数变化排序）
  - `"pct_diff"`：按表达百分比差异（`pct.1 - pct.2`）排序
  - `"Score"`：按自定义的 `Score` 列排序
  - `"logfc_pval"`：按 `avg_log2FC × -log10(p_val_adj)` 排序，同时考虑效应大小和显著性
  - `"rank_product"`：对 log2 倍数变化、调整后 p 值和 `pct_diff` 分别排名后取平均，比单一指标更稳健
  - `"specificity"`：对在很多簇中都是标记的基因降低权重，把核糖体、应激等"到处都高"的基因压到后面
  - `"auc"`：按 AUC 列（`auc`/`AUC`）排序，例如来自 `presto::wilcoxauc`
- 默认在排序前筛选：调整后的 p 值 < 0.05，avg_log2FC > 0.25，最小百分比 ≥ 0.1
- 可以用 `marker_filters` 修改，例如 `marker_filters = list(max_p_val_adj = 0.01, min_pct = NA)`。将某一项设为 `NA` 即关闭该筛选，传入 `FALSE` 则不做任何筛选、直接对所有基因排序（例如单纯按 p 值排序）
- 如果通过筛选的基因少于 50 个，则使用所有通过的基因

**附加上下文**
- 使用 `additional_info` 提供实验上下文
- 示例：
  - 处理条件：`"Samples were antibody-treated"`
  - 分析重点：`"Please carefully distinguish between cancer and non-cancer cells"`
- 提示：比较有无附加上下文的结果

---

## 输出

### 生成的文件

| 文件 | 描述 |
|------|------|
| `{output_name}_summary.csv` | 包含细胞类型、标记和元数据的注释结果 |
| `{output_name}_conversations.json` | 用于调试的完整对话历史 |
| `{output_name}_report.html` | 带有可视化的交互式 HTML 报告 |

### 将结果添加回 Seurat 对象

您可以使用 `add_cassia_to_seurat` 轻松将注释结果添加回您的 Seurat 对象。此函数根据簇标识符将 CASSIA 结果映射到您的 Seurat 对象。

```R
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "my_annotation_summary.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster ID",
    columns_to_include = 2  # 1 = 仅合并分组（默认），2 = 所有指标
)
```

这将向您的 Seurat 对象添加以下列：
- `CASSIA_general_celltype`：一般细胞类型
- `CASSIA_sub_celltype`：最可能的具体细胞类型
- `CASSIA_sub_celltype_all`：具体细胞类型的完整列表
- `CASSIA_sub_celltype_1`、`CASSIA_sub_celltype_2`、`CASSIA_sub_celltype_3`：按可能性排序的具体细胞类型
- `CASSIA_mixed_celltype`：关于潜在混合群体的信息
- `CASSIA_combined_celltype`：一般细胞类型与最可能的具体细胞类型，格式为 "General :: Subtype"
- `CASSIA_score` 和 `CASSIA_merged_grouping_1/2/3`：仅当 CSV 包含评分或合并分组时添加（例如[快速模式](fast-mode.md)生成的 `{name}_FINAL_RESULTS.csv`）
