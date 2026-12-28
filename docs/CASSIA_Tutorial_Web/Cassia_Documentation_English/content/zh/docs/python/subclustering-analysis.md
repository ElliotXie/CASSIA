---
title: 亚群聚类分析（可选）
---

## 概述

亚群聚类分析是一种更详细地研究特定细胞群体的强大技术。此功能允许您在初始 CASSIA 注释后分析亚群（如 T 细胞或成纤维细胞）。

## 快速开始

```python
CASSIA.runCASSIA_subclusters(
    marker = subcluster_results,
    major_cluster_info = "cd8 t cell",
    output_name = "subclustering_results",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    tissue = "lung",
    species = "human"
)
```

## 输入

### 工作流程摘要
1. 在完整数据集上进行初始 CASSIA 分析
2. 亚群提取和处理（使用 Seurat 或 Scanpy）
3. 亚群标记基因识别
4. CASSIA 亚群聚类分析
5. 不确定性评估（可选）

### 必需输入
- **标记基因**：包含每个亚群标记基因的 DataFrame 或文件路径（来自 Seurat 中的 `FindAllMarkers` 或 Scanpy 中的 `sc.tl.rank_genes_groups` 的输出）

我们建议首先应用默认的 CASSIA。然后，在目标聚类上，应用标准流程（Seurat/Scanpy）进行亚群聚类并获取标记结果。

### 子聚类的分层标记基因

只在父群体内部计算的标记基因（子簇对比兄弟子簇）能区分亚型，但会丢失共有的谱系标记。比如把神经元单独拿出来做子聚类、只和神经元比较，神经元本身的标记基因就看不到了。CASSIA 可以为每个子簇计算三组标记基因，并一起交给模型：

| 层 | 比较方式 | 反映的信息 |
|----|----------|------------|
| `target_vs_background` | 子簇对比父群体**之外**的细胞（排除兄弟子簇） | 谱系身份（"这是 T 细胞"） |
| `local` | 子簇对比父群体内的**兄弟**子簇 | 亚型（"哪一种 T 细胞"） |
| `global_relabel` | 子簇对比**所有其他**细胞 | 最终标签的标记基因 |

单个父群体（AnnData，需要 `scanpy`）：

```python
sets = CASSIA.compute_subcluster_marker_sets(
    adata,
    parent_col = "major_celltype",
    parent_label = "T cell",
    subcluster_col = "t_subcluster",
    n_genes = 50,
)
CASSIA.runCASSIA_subclusters(
    marker = sets["combined_markers"],
    major_cluster_info = "T cell",
    output_name = "t_subclusters_layered",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
)
```

对于任意层数的完整层级（从粗到细），`compute_hierarchical_marker_sets` 会对每个父节点做上述计算。子标签只需在同一父节点下唯一：

```python
hier = CASSIA.compute_hierarchical_marker_sets(
    adata,
    level_cols = ["major", "minor", "subtype"],   # 例如 Immune > T > CD8 Tem
    n_genes = 50,
    output_dir = "hierarchical_markers",
)
level2 = hier["by_level"][2]          # 第 2 层每个节点一行

CASSIA.runCASSIA_batch(
    marker = level2,
    output_name = "subtype_annotation",
    tissue = "colon",
    species = "human",
    marker_layers = ["target_vs_background", "local"],   # 可选；默认使用所有层
)
```

`runCASSIA_batch` 收到分层标记表时，每个子簇的提示词中会包含合并后的标记列表和按层标注的分组。最顶层的簇没有父节点，只有簇对比其余细胞的列表（`global_relabel_markers`）。独生子节点（父节点只有一个子簇）没有 `local` 列表，它的谱系列表与全局列表相同，因此只用这一个列表注释。

默认**不会**把父群体的名称写进提示词。在 7 个基准数据集上，仅分层标记列表就把 strict 准确率从 flat 的 78% 提高到 85%；正确的父群体名称只再多约 2 个百分点，而来自上一轮自动注释的父群体名称往往不够准确（例如把混合的淋巴群叫成 "T cell"），会把子簇拉向该名称，抵消大部分提升。只有当父群体标签可信且是宽泛的谱系名称（"T cell"、"Myeloid"）时才设置 `include_parent_name = True`，不要用亚型名称。CLI 对应参数为 `--include-parent-name`。

基因先经过过滤（log2FC ≥ 0.25、校正 p ≤ 0.05、在 ≥ 10% 的目标细胞中检测到），再按 `rank_by` 排序：`"avg_log2FC"`（默认）、`"logfc_pval"`、`"p_val_adj"` 或 `"pct_diff"`。可用 `min_log2fc`、`max_p_val_adj`、`min_pct` 调整过滤条件（设为 `None` 即关闭该项）。Python 版本还支持 `rank_by="score"`（scanpy 自身的排序，容易把核糖体蛋白等管家基因排在前面）。

## 参数

### 必需参数

| 参数 | 描述 |
|------|------|
| `marker` | 亚群的标记基因（DataFrame 或 CSV 文件路径） |
| `major_cluster_info` | 父聚类或背景的描述（例如，"CD8+ T 细胞"或"与其他细胞类型混合的 cd8 t 细胞"） |
| `output_name` | 输出 CSV 文件的基本名称 |
| `model` | 要使用的 LLM 模型 |
| `provider` | API 提供商 |

### 可选参数

| 参数 | 默认值 | 描述 |
|------|--------|------|
| `temperature` | 0 | 采样温度 (0-1) |
| `n_genes` | 50 | 要使用的顶部标记基因数 |
| `tissue` | None | 分析的组织类型（例如 "lung"、"brain"） |
| `species` | None | 分析的物种（例如 "human"、"mouse"） |
| `additional_context` | None | 加入提示词的额外上下文 |
| `use_reference` | False | 检索专家亚型参考并注入到子聚类提示词中 |
| `reference_model` | None | 用于参考选择的模型（默认使用提供商的快速模型） |
| `reference_provider` | None | 用于参考选择的提供商（默认与 `provider` 相同） |
| `reference_cell_type_hint` | None | 参考选择的父级谱系提示（例如 "macrophage"） |
| `reference_depth` | "detailed" | 读取参考内容的详细程度："detailed" 或 "summary" |

### 参考辅助子聚类

参考模式适合巨噬细胞、成纤维细胞或免疫细胞等亚型较难判断的场景。例如：

启用后，reference agent 会先读取该谱系的 overview/router，并同时查看本次所有
子簇 marker sets；随后只读取本次需要的详细 reference 文档。最终注入的不是整个
reference 库，而是一段简洁的参考简报，包含论文中的客观事实、逐簇指导和容易混淆
的亚型区别。

```python
CASSIA.runCASSIA_subclusters(
    marker = macrophage_subcluster_results,
    major_cluster_info = "human tumor macrophage",
    output_name = "macrophage_subclustering_reference",
    model = "moonshotai/kimi-k3.1-pro",
    provider = "openrouter",
    tissue = "tumor",
    species = "human",
    use_reference = True,
    reference_model = "moonshotai/kimi-k3.1-pro",
    reference_cell_type_hint = "macrophage"
)
```

如果要记录一次运行的 token 用量和 provider cost：

```python
CASSIA.reset_llm_usage_log()
CASSIA.runCASSIA_subclusters(..., use_reference = True)
usage = CASSIA.get_llm_usage_summary(reset = True)
print(usage)
```

对于 OpenRouter，CASSIA 会记录 API 返回的 `usage.cost`。

### 不确定性评估函数

为了获得更可信的结果，使用多次迭代计算一致性分数 (CS)：

**`runCASSIA_n_subcluster()`** - 运行多次注释迭代：

```python
CASSIA.runCASSIA_n_subcluster(
    n=5,
    marker=subcluster_results,
    major_cluster_info="cd8 t cell",
    base_output_name="subclustering_results_n",
    model="anthropic/claude-sonnet-5.6",
    temperature=0,
    provider="openrouter",
    max_workers=5,
    n_genes=50,
    tissue="lung",
    species="human"
)
```

| 参数 | 描述 |
|------|------|
| `n` | 运行的迭代次数 |
| `base_output_name` | 输出文件的基本名称（附加迭代编号） |
| `max_workers` | 并行工作线程数 |

**`runCASSIA_similarity_score_batch()`** - 计算跨迭代的相似性评分：

```python
CASSIA.runCASSIA_similarity_score_batch(
    marker = subcluster_results,
    file_pattern = "subclustering_results_n_*.csv",
    output_name = "subclustering_uncertainty",
    max_workers = 6,
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    main_weight = 0.5,
    sub_weight = 0.5
)
```

| 参数 | 默认值 | 描述 |
|------|--------|------|
| `file_pattern` | - | 匹配迭代结果文件的 Glob 模式 |
| `main_weight` | 0.5 | 主要细胞类型相似性的权重 |
| `sub_weight` | 0.5 | 亚型相似性的权重 |

## 输出

| 文件 | 描述 |
|------|------|
| `{output_name}.csv` | 基本 CASSIA 分析结果 |
| `{output_name}.html` | 包含可视化的 HTML 报告 |
| `{base_output_name}_{n}.csv` / `.html` | `runCASSIA_n_subcluster()` 每次迭代的结果，汇总见 `iterations_summary.html` |
| `subclustering_uncertainty.csv` | 相似性评分，文件名取自传给 `runCASSIA_similarity_score_batch()` 的 `output_name`（如果进行了不确定性评估） |
| `subclustering_uncertainty_report.html` | 相似性评分的 HTML 报告 |

> **自动报告生成**：在 CSV 输出的同时会自动生成 HTML 报告，便于可视化亚群聚类结果。
