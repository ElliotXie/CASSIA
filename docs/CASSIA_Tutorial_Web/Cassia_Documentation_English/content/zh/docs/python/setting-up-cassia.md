---
title: 安装 CASSIA
---

首先，使用 pip 安装 CASSIA 包：

```bash
pip install CASSIA
```

## 导入 CASSIA

```python
import CASSIA
```

## 命令行界面

Python 包也会安装 `cassia` 命令，适合 Claude Code、Codex CLI、Cursor
Agent、OpenCode、Devin CLI、DeepSeek Harness (DSH) 这类 agent-native 工作流。CLI 可以走标准 CASSIA API provider，也可以调用本机
agent CLI 或自定义 shell 命令。
全部后端、模式、输出文件以及 DSH 配置请参阅
[CASSIA CLI 与 Agent Subscription 模式](./cassia-cli)。

```bash
cassia doctor
cassia backends list
cassia examples --out cassia_example
cassia validate markers.csv

cassia annotate \
  --input markers.csv \
  --backend codex-cli \
  --tissue brain \
  --species human \
  --out runs/brain_codex

# 通过 DeepSeek Harness (DSH) 运行同样的注释；模型由 DSH 配置文件决定
cassia annotate \
  --input markers.csv \
  --backend dsh-cli \
  --tissue brain \
  --species human \
  --out runs/brain_dsh

# 加入原版 CASSIA coupling validator 和 revision 循环
cassia annotate \
  --input markers.csv \
  --backend cursor-agent \
  --model composer-2.5 \
  --mode validated \
  --prompt-version v1 \
  --tissue brain \
  --out runs/brain_validated

cassia boost query \
  --markers raw_findallmarkers.csv \
  --cluster 3 \
  --genes CD3D,CD3E,TRAC

cassia boost run \
  --run runs/brain_codex \
  --markers raw_findallmarkers.csv \
  --cluster 3 \
  --backend codex-cli

# 将原版 CASSIA annotation reasoning 与主动 full-marker query 融合为一次主注释
cassia annotate \
  --input raw_findallmarkers.csv \
  --cluster 3 \
  --major-cluster-info "human brain" \
  --mode fused-boost \
  --backend cursor-agent \
  --model composer-2.5 \
  --out runs/brain_fused

cassia boost auto \
  --run runs/brain_codex \
  --markers raw_findallmarkers.csv \
  --backend codex-cli \
  --max-clusters 5

cassia boost auto \
  --run runs/brain_codex \
  --markers raw_findallmarkers.csv \
  --backend codex-cli \
  --clusters 3,7,12

cassia subcluster run \
  --markers cd8_subcluster_markers.csv \
  --major-cluster-info "CD8 T cell in human tumor" \
  --backend codex-cli \
  --out runs/cd8_subcluster

cassia consensus \
  --inputs runs/brain_codex/summary.csv runs/brain_claude/summary.csv \
  --out runs/brain_consensus.csv
```

agent CLI backend 不需要 CASSIA API key；它会复用本机工具自己的登录状态。API backend
仍然使用下面介绍的 API key。agent annotation 默认使用 `--mode one-shot`；指定
`--mode validated` 后，会运行原版 CASSIA coupling validator，最多进行三次
annotation/validation attempt（第一次回答加最多两次 revision）。`--prompt-version v1`
使用基于原版 CASSIA 的 annotation prompt，`v2` 是
精简版 CLI prompt。最终 JSON 由纯代码提取，不会额外调用 LLM formatter。
`cassia annotate --mode fused-boost` 不读取之前的 one-shot annotation，而是在同一个
session 中将原版 CASSIA annotation reasoning 与主动 full-marker query 融合起来。
gene query 默认不设数量上限；只有显式指定 `--max-genes-per-round` 时才会限制。
每种 agent annotation mode 完成后都会在同一次运行中写出结构化 JSON，以及由纯代码生成的
Markdown/HTML report。所有模式共享带版本号的 `cassia.annotation.v1` 核心字段；
Fused Boost 同时保留额外的 `final_*`、marker query 和 evidence 字段。
`cassia report RUN_DIR` 可以只读取已有 artifact 重建两种 report，不调用 LLM。
旧的 `--workflow` 参数继续作为 `--mode` 的兼容别名。
`cassia examples` 会生成一个可直接运行的 mini project，
里面包含 marker table、consensus 输入、shell 脚本和离线 toy agent。`cassia validate`
会在 annotation 前检查 marker CSV 结构、自动识别到的列、ranking column 和每个
cluster 准备出的 marker 数量。`cassia boost auto` 会自动优先处理低置信度、疑似混合
或证据不明确的 cluster，并在 `RUN/boost/_auto` 下生成汇总 CSV/HTML 报告；也可以用 `--clusters 3,7,12` 直接指定要 boost 的 cluster。`cassia
subcluster run` 会读取某个 parent cluster 内部的 subcluster marker table，输出
subcluster 注释 CSV/HTML 报告。`cassia consensus` 会对多个 CASSIA summary/subcluster
CSV 做本地确定性投票，并生成 CSV/HTML consensus 报告，不调用 LLM。

## 设置 API 密钥

要使用 OpenAI 的 GPT、Anthropic 的 Claude 或通过 OpenRouter 使用模型，您首先需要从提供商处获取 API 密钥，然后使用 `set_api_key` 函数设置您的 API 密钥。

**注意：使用 API backend 的 CASSIA 工作流需要至少一个 API 密钥。**

**您只需选择一个提供商。** 推荐使用 OpenRouter，因为它提供多种模型的访问。您也可以使用**[自定义 API 提供商](#自定义-api-提供商)**，如 DeepSeek 或本地 LLM。

```python
# 设置 API 密钥（选择一个提供商）
CASSIA.set_api_key("your-openrouter-key", provider="openrouter")  # 推荐
# CASSIA.set_api_key("your-openai-key", provider="openai")
# CASSIA.set_api_key("your-anthropic-key", provider="anthropic")
```

- 将 `"your-key"` 替换为您的实际 API 密钥。
- 根据您的提供商，将 `provider` 设置为 `"openai"`、`"anthropic"` 或 `"openrouter"`。

## 验证 API 密钥

您可以在运行分析之前验证 API 密钥是否正常工作：

```python
# 验证所有已配置的提供商
CASSIA.validate_api_keys(force_revalidate=True)

# 验证特定提供商
CASSIA.validate_api_keys("openai", force_revalidate=True)
```

## 如何选择模型和提供商

有三个提供商可供选择：`openrouter`、`openai` 和 `anthropic`。每个提供商都有自己的模型和定价。
**注意，模型名称必须完全按照下面所示设置，否则将找不到模型。**

> **中国大陆用户注意**：OpenAI 和 Anthropic 在中国大陆无法直接访问。建议使用 **OpenRouter**（可访问所有主流模型）、**DeepSeek**、**智谱 GLM**、**Moonshot Kimi** 等国内可访问的提供商，或使用 **本地 LLM**（如 Ollama）。详见下方 [其他提供商](#其他提供商) 和 [本地 LLM](#本地-llm) 部分。

### OpenRouter

OpenRouter 是一个平台，提供对主要提供商支持的几乎所有模型的访问。建议使用 OpenRouter，因为它具有更高的速率限制，并且可以访问包括开源选项在内的各种模型。

- `anthropic/claude-sonnet-5.6`: 高性能模型；评分、注释增强和亚群聚类的默认模型。
- `openai/gpt-6.1-terra`: 平衡的选项；注释的默认模型。
- `google/gemini-4-carbon`: Google 最强的 Gemini 4 模型，适合最复杂的推理和智能体任务。
- `google/gemini-4-neon`: 速度快、价格适中的 Gemini 4 模型。
- `google/gemini-helium`: Google 最新的快速、高性价比模型；合并步骤的默认模型。
- `deepseek/deepseek-v4.1-flash-1214`: 价格极低的强大开源权重模型。

### OpenAI

- `gpt-6.1-terra`: 均衡默认（推荐）。
- `gpt-6.3-astra`: 旗舰模型，费用最高。
- `gpt-6-luna`: 最快、最便宜。

### Anthropic

- `claude-sonnet-5-6`: 高性能模型（推荐）。
- `claude-opus-5-6`: 能力最强的 Claude 模型。
- `claude-haiku-5-5`: 快速、低成本。

### 其他提供商

这些模型可以通过其自有 API 使用。设置方法请参阅 **[自定义 API 提供商](#自定义-api-提供商)**。

- `deepseek-flash` (DeepSeek V4.1 Flash 1214): 价格极低的强大开源权重模型（推荐）。提供商：`https://api.deepseek.com`
- `glm-5.4` (GLM 5.4): 快速且经济实惠。提供商：`https://api.z.ai/api/paas/v4/`
- `kimi-k3.1-pro` (Kimi K3.1 Pro): 强大的推理能力。提供商：`https://api.moonshot.cn/v1`

### 本地 LLM

- `gpt-oss:20b`: 可通过 Ollama 在本地运行。适合大批量分析，准确率可接受。设置方法请参阅 **[本地 LLM](#本地-llmollamalm-studio)**。

## 智能模型设置（推荐）

CASSIA 包含一个智能模型选择系统，允许您使用简单的别名或“层级”代替记住确切的模型版本字符串。这使您的代码对模型版本更新更具鲁棒性。

### 层级快捷方式
您可以将这些快捷方式与 `openai`、`anthropic` 和 `openrouter` 一起使用，以获取适合您需求的模型：

- `"best"`: 选择性能最高的模型（例如，`gpt-6.3-astra`，`claude-opus-5-6`）
- `"balanced"`: 选择性能和成本平衡良好的模型（例如，`gpt-6.1-terra`，`claude-sonnet-5-6`）
- `"fast"`: 选择最快/最便宜的模型（例如，`gpt-6-luna`，`claude-haiku-5-5`）
- `"recommended"`: 选择推荐的默认模型（例如，`gpt-6.1-terra`，`claude-sonnet-5-6`）

示例：
```python
# 这将自动为 OpenAI 选择最佳模型
CASSIA.runCASSIA_batch(..., model = "best", provider = "openai")
```

### 模糊匹配和别名
您也可以使用常用名称，CASSIA 将把它们解析为正确的版本：

- `"gpt"` -> 解析为 `gpt-6.1-terra` (用于 OpenAI)
- `"claude"` -> 解析为 `claude-sonnet-5-6` (用于 Anthropic)
- `"gemini"` -> 解析为 `google/gemini-helium` (用于 OpenRouter)
- `"deepseek"` -> 解析为 `deepseek/deepseek-v4.1-flash-1214` (用于 OpenRouter)

## 自定义 API 提供商

CASSIA 支持任何兼容 OpenAI 的 API 端点，让您可以使用自定义提供商，如 DeepSeek、本地 LLM 服务器或其他第三方服务。

> **中国大陆用户推荐**：由于 Claude 和 GPT 等模型在中国大陆可能存在访问限制，我们推荐使用 **DeepSeek**。DeepSeek 是中国公司开发的高性能大语言模型，性能与 GPT-4o 相当，价格实惠，访问稳定。

### 设置自定义提供商

使用自定义 API 提供商时，将完整的基础 URL 作为 `provider` 参数：

```python
# 为自定义提供商设置 API 密钥
CASSIA.set_api_key("your-api-key", provider="https://api.your-provider.com")

# 在分析中使用
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="results",
    provider="https://api.your-provider.com",
    model="your-model-name",
    tissue="brain",
    species="human"
)
```

### DeepSeek 使用示例（推荐）

DeepSeek 提供高性能模型，价格实惠，特别适合中国用户：

1. 从 [DeepSeek 开放平台](https://platform.deepseek.com/) 获取 API 密钥
2. 在 CASSIA 中配置：

```python
CASSIA.set_api_key("your-deepseek-key", provider="https://api.deepseek.com")

CASSIA.runCASSIA_pipeline(
    output_file_name="analysis",
    marker=markers,
    overall_provider="https://api.deepseek.com",
    annotation_model="deepseek-flash",
    score_model="deepseek-flash",
    annotationboost_model="deepseek-flash",
    merge_model="deepseek-flash",
    tissue="brain",
    species="human"
)
```

请同时设置四个模型：自定义提供商没有内置的默认模型；如果某个阶段使用其他提供商，则需要该提供商的 API 密钥。

### 本地 LLM（Ollama、LM Studio）

为了完全的数据隐私和零 API 费用，您可以在本地运行 LLM。CASSIA 支持任何兼容 OpenAI 的本地服务器。

**本地 URL 无需 API 密钥。**

#### Ollama 设置

1. 从 [ollama.ai](https://ollama.ai) 安装 Ollama
2. 拉取模型：`ollama pull gpt-oss:20b`
3. Ollama 自动运行在 `http://localhost:11434`

#### 使用方法

```python
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="results",
    provider="http://localhost:11434/v1",
    model="gpt-oss:20b",
    tissue="brain",
    species="human"
)
```

## 推理深度参数

**注意：** 此参数适用于可调节推理深度的模型，主要是 OpenAI GPT-6 系列（如 `gpt-6.1-terra`）。OpenAI 模型推荐通过 OpenRouter 使用，或作为已验证的 OpenAI 用户使用。

`reasoning` 参数控制兼容模型的推理深度。

### 语法

```python
# 简单字符串格式
reasoning="high"    # 最大推理深度
reasoning="medium"  # 平衡（推荐用于 GPT-6）
reasoning="low"     # 最小推理

# 字典格式（仅限 Python）
reasoning={"effort": "high"}

# 默认：GPT-6 模型使用 "low"
reasoning=None  # 或省略该参数
```

### 提供商说明

- **OpenRouter**: CASSIA 会把该参数发送给支持它的模型，包括 GPT-6、Claude 5、Gemini 4 和 Helium、DeepSeek V4、Grok 4、Kimi K3、Qwen4 和 GLM 5。其他模型运行时不带该参数。
- **OpenAI 通过 OpenRouter**: 完全控制推理参数。**推荐**使用以避免直接 OpenAI API 所需的身份验证。
- **OpenAI 直接访问**: 需要身份验证才能使用推理模型。
- **Anthropic 直接访问**: `reasoning` 会作为 effort 级别传给 Claude。省略时使用模型自身的默认值。
- **Gemini**: 动态思考 - 模型自行决定何时以及思考多少。

### 建议

- **GPT-6 系列**: 使用 `reasoning="medium"` - 最高深度可能需要很长时间
- **Claude**: 无需设置 - 使用模型自身的默认值
- **一般**: 更高深度 = 更长处理时间 + 更高成本

示例：
```python
# 通过 OpenRouter 使用 GPT-6.1 Terra 的推理功能
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="results",
    model="openai/gpt-6.1-terra",
    provider="openrouter",
    reasoning="medium",  # 推荐用于平衡速度/质量
    tissue="brain",
    species="human"
)
```
