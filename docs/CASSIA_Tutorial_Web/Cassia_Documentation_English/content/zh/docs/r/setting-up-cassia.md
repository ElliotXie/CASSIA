---
title: 设置CASSIA
---


首先，确保您已安装reticulate包和devtools包。

```r
install.packages("reticulate")
install.packages("devtools")
```

接下来，您需要安装CASSIA包。

```r
# 安装CASSIA包
library(devtools)
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

## 设置Python环境

CASSIA依赖Python进行一些后端处理。当您加载CASSIA包时，它会尝试自动设置所需的Python环境。但是，如果您遇到问题，可以使用`setup_cassia_env()`函数自动创建和配置必要的Python环境。

```r
library(CASSIA)

# 如有需要，自动设置Python环境
setup_cassia_env(conda_env = "cassia_env")
```

此函数将：

- 创建一个名为`cassia_env`的新Python虚拟环境（默认）。如果创建虚拟环境失败，它将尝试创建一个Conda环境。
- 安装所需的Python包：`openai`、`pandas`、`numpy`、`requests`、`anthropic`、`matplotlib`、`seaborn`和`mygene`。

## 设置API密钥

要使用如OpenAI的GPT、Anthropic的Claude或通过OpenRouter访问的模型，您需要先从提供商获取API密钥，再通过setLLMApiKey()函数设置API密钥。从提供商获取API密钥大约需要3分钟。（推荐优先设置Openrouter API密钥）

**注意：您必须至少设置一个API密钥才能使用CASSIA。** 您也可以使用**[自定义 API 提供商](#自定义-api-提供商)**，如 DeepSeek 或本地 LLM。

```r
# 对于OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# 对于Anthropic
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)

# 对于OpenRouter
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)
```

- 将`"your_api_key"`替换为您的实际API密钥。
- 根据您的提供商将`provider`设置为`"openai"`、`"anthropic"`或`"openrouter"`。
- 设置`persist = TRUE`将密钥保存在您的`.Renviron`文件中，供future会话使用。

## 验证 API 密钥

您可以在运行分析之前验证 API 密钥是否正常工作：

```r
# 验证所有已配置的提供商
validate_api_keys(force_revalidate = TRUE)

# 验证特定提供商
validate_api_keys("openai", force_revalidate = TRUE)
```

## 如何选择模型和提供商

有三个提供商可供选择：`openrouter`、`openai`和`anthropic`。每个提供商都有自己的模型和定价。
请注意，模型名称必须完全按照下面所示设置，否则将找不到模型。

> **中国大陆用户注意**：OpenAI 和 Anthropic 在中国大陆无法直接访问。建议使用 **OpenRouter**（可访问所有主流模型）、**DeepSeek**、**智谱 GLM**、**Moonshot Kimi** 等国内可访问的提供商，或使用 **本地 LLM**（如 Ollama）。详见下方 [其他提供商](#其他提供商) 和 [本地 LLM](#本地-llm) 部分。

### OpenRouter

OpenRouter是一个平台，提供对主要提供商支持的几乎所有模型的访问。建议使用OpenRouter，因为它具有更高的速率限制，并且可以访问包括开源选项在内的各种模型。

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

## 智能模型设置

CASSIA包含一个智能模型选择系统，允许您使用简单的别名或"层级"而不是记住确切的模型版本字符串。

### 层级快捷方式
您可以将这些快捷方式与 `openai`、`anthropic` 和 `openrouter` 一起使用，以获得适合您需求的模型：

- `"best"`: 选择性能最高的模型（例如，`gpt-6.3-astra`，`claude-opus-5-6`）
- `"balanced"`: 选择性能和成本平衡良好的模型（例如，`gpt-6.1-terra`，`claude-sonnet-5-6`）
- `"fast"`: 选择最快/最便宜的模型（例如，`gpt-6-luna`，`claude-haiku-5-5`）
- `"recommended"`: 选择推荐的默认模型（例如，`gpt-6.1-terra`，`claude-sonnet-5-6`）

示例：
```r
# 这将自动选择OpenAI的最佳模型 (gpt-6.3-astra)
runCASSIA_batch(..., model = "best", provider = "openai")
```

### 模糊匹配和别名
您还可以使用通用名称，CASSIA会将它们解析为正确的版本：

- `"gpt"` -> 解析为 `gpt-6.1-terra` (对于OpenAI)
- `"claude"` -> 解析为 `claude-sonnet-5-6` (对于Anthropic)
- `"gemini"` -> 解析为 `google/gemini-helium` (对于OpenRouter)
- `"deepseek"` -> 解析为 `deepseek/deepseek-v4.1-flash-1214` (对于OpenRouter)

这使您的代码对模型版本更新更加稳健。

## 自定义 API 提供商

CASSIA 支持任何兼容 OpenAI 的 API 端点，让您可以使用自定义提供商，如 DeepSeek、本地 LLM 服务器或其他第三方服务。

> **中国大陆用户推荐**：由于 Claude 和 GPT 等模型在中国大陆可能存在访问限制，我们推荐使用 **DeepSeek**。DeepSeek 是中国公司开发的高性能大语言模型，性能与 GPT-4o 相当，价格实惠，访问稳定。

### 设置自定义提供商

使用自定义 API 提供商时，将完整的基础 URL 作为 `provider` 参数：

```r
# 为自定义提供商设置 API 密钥
setLLMApiKey("your-api-key", provider = "https://api.your-provider.com", persist = TRUE)

# 在分析中使用
runCASSIA_batch(
    marker = markers,
    output_name = "results",
    provider = "https://api.your-provider.com",
    model = "your-model-name",
    tissue = "brain",
    species = "human"
)
```

### DeepSeek 使用示例（推荐）

DeepSeek 提供高性能模型，价格实惠，特别适合中国用户：

1. 从 [DeepSeek 开放平台](https://platform.deepseek.com/) 获取 API 密钥
2. 在 CASSIA 中配置：

```r
setLLMApiKey("your-deepseek-key", provider = "https://api.deepseek.com", persist = TRUE)

runCASSIA_pipeline(
    output_file_name = "analysis",
    marker = markers,
    overall_provider = "https://api.deepseek.com",
    annotation_model = "deepseek-flash",
    score_model = "deepseek-flash",
    annotationboost_model = "deepseek-flash",
    merge_model = "deepseek-flash",
    tissue = "brain",
    species = "human"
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

```r
runCASSIA_batch(
    marker = markers,
    output_name = "results",
    provider = "http://localhost:11434/v1",
    model = "gpt-oss:20b",
    tissue = "brain",
    species = "human"
)
```

## 推理深度参数

**注意：** 此参数适用于可调节推理深度的模型，主要是 OpenAI GPT-6 系列（如 `gpt-6.1-terra`）。OpenAI 模型推荐通过 OpenRouter 使用，或作为已验证的 OpenAI 用户使用。

`reasoning` 参数控制兼容模型的推理深度。

### 语法

```r
reasoning = "high"    # 最大推理深度
reasoning = "medium"  # 平衡（推荐用于 GPT-6）
reasoning = "low"     # 最小推理
reasoning = NULL      # 默认（或省略）：GPT-6 为 "low"
```

### 提供商说明

- **OpenRouter**: CASSIA 会把该参数发送给支持它的模型，包括 GPT-6、Claude 5、Gemini 4 和 Helium、DeepSeek V4、Grok 4、Kimi K3、Qwen4 和 GLM 5。其他模型运行时不带该参数。
- **OpenAI 通过 OpenRouter**: 完全控制推理参数。**推荐**使用以避免直接 OpenAI API 所需的身份验证。
- **OpenAI 直接访问**: 需要身份验证才能使用推理模型。
- **Anthropic 直接访问**: `reasoning` 会作为 effort 级别传给 Claude。省略时使用模型自身的默认值。
- **Gemini**: 动态思考 - 模型自行决定何时以及思考多少。

### 建议

- **GPT-6 系列**: 使用 `reasoning = "medium"` - 最高深度可能需要很长时间
- **Claude**: 无需设置 - 使用模型自身的默认值
- **一般**: 更高深度 = 更长处理时间 + 更高成本

示例：
```r
# 通过 OpenRouter 使用 GPT-6.1 Terra 的推理功能
runCASSIA_batch(
    marker = markers,
    output_name = "results",
    model = "openai/gpt-6.1-terra",
    provider = "openrouter",
    reasoning = "medium",  # 推荐用于平衡速度/质量
    tissue = "brain",
    species = "human"
)
```
