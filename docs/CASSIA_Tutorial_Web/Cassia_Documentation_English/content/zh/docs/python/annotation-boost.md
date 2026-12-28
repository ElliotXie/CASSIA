---
title: 注释增强（可选）
---

## 概述

注释增强是一种高级验证工具，通过多次分析迭代增强注释置信度。它特别适用于：
- 验证低置信度注释
- 深入了解特定细胞聚类
- 解决模棱两可的细胞类型分配
- 生成全面的验证报告

## 直接 Fused Boost v2（推荐用于新注释）

Fused Boost v2 把初次注释和主动 marker 验证融合在同一个流程中。它**不需要**已有的 CASSIA 结果，也不需要 `full_result_path`。这里使用的 prompt 版本和 marker query 协议，与 CLI 的 `cassia annotate --mode fused-boost`（以及向后兼容的 `cassia boost run --mode fused`）完全相同。

```python
result = CASSIA.runCASSIA(
    marker_list=raw_marker_data,
    tissue="PBMC",
    species="human",
    mode="fused_boost",
    cluster_name="0",
    model="anthropic/claude-sonnet-5.6",
    provider="openrouter",
)

print(result["final_result"])
```

当 `mode="fused_boost"` 时，请把未过滤的 target-vs-rest 差异表达表传给 `marker_list`，其中应包含 `gene`、`cluster`，以及可用的 `avg_log2FC`、`pct.1`、`pct.2`、`p_val_adj` 等统计量。Fused Boost 必须至少查询一次 marker 表后才能生成最终结果，并且不限制每轮查询的基因数，与 benchmark 配置一致。`output_name` 可省略，`boost_iterations` 默认为 5。默认的 `mode="standard"` 保持原有 `runCASSIA()` 行为。

函数会返回结构化注释、所有输出路径、LLM 调用次数、token usage，以及 provider 可提供时的单 cluster 成本；同时生成 Markdown transcript、query 表、final JSON 和 `{output_name}_fused_boost/summary.html`。Fused Boost 专用报告会把结果作为主注释展示，包括最终 call、排序后的备选 subtype、证据汇总、主动 marker-query 时间线与运行 provenance。HTML 完全由确定性的代码 formatter 生成，不增加 LLM 调用，也不会改变 annotation 结果。

如果你明确需要检查或修正已有的 CASSIA 注释，仍可使用下面原有的 `runCASSIA_annotationboost()`。

## 快速开始

```python
CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    cluster_name = "CD4+ T cell",
    major_cluster_info = "Human PBMC",
    output_name = "Cluster1_report",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
)
```

## 同时 Boost 多个 Cluster

给 `cluster_name` 传入一个列表，就可以在一次调用中 boost 多个 cluster。各 cluster 并行运行（最多同时 `max_workers` 个），每个 cluster 生成各自的报告：

```python
result = CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    cluster_name = ["3", "7", "12"],
    major_cluster_info = "Human PBMC",
    output_name = "boost/pbmc",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    max_workers = 3,
)

print(result["status"])        # "success"、"partial" 或 "error"
print(result["summary_csv"])   # boost/pbmc_boost_summary.csv
```

所有 cluster 名称都会在调用 LLM 之前先检查，写错名字会立即报错，而不是等其他 cluster 跑完才发现。`runCASSIA_annotationboost_additional_task()` 同样支持传入列表。

如果想 boost 所有低分 cluster，不用传 `cluster_name`，改为设置 `score_threshold`：

```python
CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    major_cluster_info = "Human PBMC",
    output_name = "boost/low_score",
    score_threshold = 75,
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
)
```

分数来自 `runCASSIA_score_batch()` 的输出。CASSIA 会在 `batch_results_summary.csv` 旁边寻找 `batch_results_scored.csv`；如果评分文件保存在别处，请通过 `scored_result_path` 指定（也可以直接把评分 CSV 作为 `full_result_path` 传入）。如果没有低于阈值的 cluster，则不会运行任何分析。

`runCASSIA_pipeline()` 可以一次完成整个流程（批量注释 → 质量评分 → 对低于 `score_threshold` 的 cluster 进行 boost），详见 [Fast Mode](fast-mode.md)。

## 输入

- 来自 CASSIA 批量分析的完整结果 CSV（`_summary.csv`）
- 原始标记基因文件（***建议使用原始标记文件 - 请勿过滤！***）
- 聚类背景信息
- 特定聚类标识符
- （可选）批量注释的对话 JSON 文件（`_conversations.json`）

## 参数

### 必需参数

| 参数 | 描述 |
|------|------|
| `full_result_path` | CASSIA 结果 CSV 文件的路径（`_summary.csv`） |
| `marker` | 标记基因数据（数据帧或路径）。使用与初始分析相同的标记数据（不要过滤） |
| `cluster_name` | 要验证的目标聚类的确切名称；也可以传入多个 cluster 名称组成的列表，并行 boost。设置了 `score_threshold` 时可以省略 |
| `major_cluster_info` | 关于数据集的背景信息（例如，"Human PBMC"，"Mouse Brain"） |
| `output_name` | 输出验证报告的基本名称 |

### 可选参数

| 参数 | 默认值 | 描述 |
|------|--------|------|
| `num_iterations` | 10 | 验证轮数 |
| `model` | - | 使用的 LLM 模型。推荐：`anthropic/claude-sonnet-5.6` 或更好的模型 |
| `provider` | - | 模型的 API 提供商 |
| `conversations_json_path` | `"auto"` | 对话 JSON 文件路径，或 `"auto"` 从 `full_result_path` 自动检测（例如，`batch_summary.csv` → `batch_conversations.json`） |
| `conversation_history_mode` | `"full"` | 如何使用先前的对话历史：`"full"`、`"final"` 或 `"none"` |
| `search_strategy` | `"breadth"` | 探索假设的策略：`"breadth"` 或 `"depth"` |
| `report_style` | `"per_iteration"` | 最终报告的格式：`"per_iteration"` 或 `"total_summary"` |
| `reasoning` | - | 推理深度级别：`"low"`、`"medium"`、`"high"`。适用于支持该参数的模型，如 OpenAI GPT-6 系列 |
| `max_workers` | 4 | `cluster_name` 包含多个 cluster 时，最多同时 boost 的 cluster 数 |
| `score_threshold` | - | 代替 `cluster_name`：boost 所有质量评分低于该值（0-100）的 cluster |
| `scored_result_path` | - | `runCASSIA_score_batch()` 输出的评分 CSV，配合 `score_threshold` 使用。默认使用 `full_result_path` 旁边的 `{base}_scored.csv` |
| `temperature` | 0 | 采样温度 (0-1) |
| `species` | `"human"` | 用于基因 ID 转换的物种（`"human"` 或 `"mouse"`） |
| `auto_convert_ids` | `True` | 将 Ensembl/Entrez 基因 ID 转换为基因符号 |
| `additional_task` | `"check if this is a cancer cluster"` | 需要额外回答的问题。仅适用于 `runCASSIA_annotationboost_additional_task()`（其 `num_iterations` 默认为 5） |

## 输出

分析生成以下输出文件：
- `{output_name}_summary.html`：包含详细分析结果和可视化的 HTML 报告。
- `{output_name}_raw_conversation.txt`：包含完整分析对话的原始对话文本。

传入多个 cluster 时，每个 cluster 分别写出 `{output_name}_{cluster}_summary.html` 和 `{output_name}_{cluster}_raw_conversation.txt`，并额外生成 `{output_name}_boost_summary.csv`，列出每个 cluster 的状态、报告路径和错误信息。
