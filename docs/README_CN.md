<div align="center">

<img src="finallogo.png" width="150" style="vertical-align: middle;" />

[English](README.md) | [中文](README_CN.md)

</div>

**CASSIA** 是一个基于multi-agent多智能体的大型语言模型工具，用于快速，准确，简单地进行单细胞的可解释分群注释。

🌐 [体验 CASSIA 网页界面 (cassia.bio)](https://cassia.bio/) - 在线体验 CASSIA 核心功能。如需使用全部高级功能，请安装我们的 R 或 Python 包。

📚 [完整文档及示例/中英文版 (docs.cassia.bio)](https://docs.cassia.bio/zh)

🤖 [模型注释能力排行榜](https://sc-llm-benchmark.pages.dev/methods/cassia)



## 📰 更新

> **2026-12-28**
> 🔧 **CASSIA v1.4.5 发布：细胞类型名称完整显示，命令行启动更快。**
> - 括号内带逗号的细胞类型名称（例如 "Enteric glia (mature, PLP1+)"）在共识、合并、不确定性打分和报告中不再被截断。
> - `cassia` 命令和 `import CASSIA` 启动更快：绘图库和 Scanpy 只在需要时才加载。

> **2026-12-27**
> 🔧 **CASSIA v1.4.4 发布：修复不确定性打分。**
> - `runCASSIA_n_times_similarity_score()` 恢复可用；v1.4.3 中每次调用都会报错。
> - 不确定性打分只在名称完全匹配（标准名或同义词）时才采用细胞本体的标准名。此前的近似匹配可能把一种细胞换成另一种，例如把 "NK cell" 换成 "mature NK T cell"。相似度分数可能与旧版本略有不同。

> **2026-12-27**
> 🔧 **CASSIA v1.4.3 发布：更新到最新模型并修复问题。**
> 更新方式：`pip install --upgrade cassia` 或 `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`。
> - **最新模型**：默认模型与别名已更新为 Claude Opus 5.6 / Sonnet 5.6 和 Gemini Helium。推理模型的输出上限已调大，不会再因思考过长而返回空答案。
> - **R 修复**：`runCASSIA()` 恢复可用，`symphonyCompare()` 的默认预设有效，`runCASSIA_n_times()` 支持 `reasoning`，`runCASSIA_pipeline()` 的 `search_strategy` 会生效。
> - **Python 修复**：合并时 `temperature` 会生效，亚群分析可直接传入 CSV 路径，评分报告支持当前的批量注释输出。

> **2026-12-13**
> 🚀 **CASSIA v1.4.2 发布：新模型、更多智能体后端和新的注释流程。**
> 更新方式：`pip install --upgrade cassia` 或 `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`。
> - **最新模型**：默认模型与别名已更新为 GPT-6.3 Astra / GPT-6.1 Terra / GPT-6 Luna、Claude Opus / Sonnet / Haiku 5.5、Gemini 4 Carbon / Neon / Hydrogen（Gemini 4 Argon 已弃用，自动映射到 Carbon）、DeepSeek V4.1 Flash、Kimi K3.1 Pro 和 Grok 4.7。
> - **更多 CLI 智能体后端**：`cassia` 命令新增 DeepSeek Harness（`--backend dsh-cli`）和 Devin CLI（`--backend devin-cli`），与 Claude Code、Codex CLI、Cursor Agent、OpenCode 并列可用。
> - **多 cluster 注释增强**（[#26](https://github.com/ElliotXie/CASSIA/issues/26)）：`runCASSIA_annotationboost(cluster_name = c("3", "7", "12"))` 可并行增强多个 cluster，也可使用 `cassia boost auto --clusters 3,7,12`。
> - **R 与 Python 均支持直接 Fused Boost**：`runCASSIA(mode = "fused_boost", cluster_name = ...)` 在注释的同时主动查询完整标记基因表。
> - **标记基因排序与分层标记**：新增排序方法（`logfc_pval`、`rank_product`、`specificity`、`auc`）、可调的 `marker_filters`，以及用于批量注释和亚群分析的分层标记基因函数 `compute_hierarchical_marker_sets()`。
> - **问题修复**（[#25](https://github.com/ElliotXie/CASSIA/issues/25)）：打分分析的 HTML 报告现在会完整显示分析过程。

<details>
<summary>📜 历史更新 (点击展开)</summary>

> **2026-04-08**
> 🐛 **Bug 修复版本发布 — 请更新到最新版本（v1.3.7）。**
> 最近一次对 CASSIA 网络层的改动引入了一个问题，可能导致部分用户在运行注释时遇到错误。该问题现已修复。
> - **R / Python 用户：** 请更新到 **v1.3.7** —
>   `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`
>   或 `pip install --upgrade cassia`
> - **网页用户：** 请使用浏览器的隐私/无痕窗口打开 [cassia.bio](https://cassia.bio/)（或清除浏览器缓存）以加载最新版本。
> - 如果更新后仍然遇到错误，欢迎在 [Issues](https://github.com/ElliotXie/CASSIA/issues) 反馈。

> **2025-11-29**
>🎇 **重大更新，新功能和改进！**
> - **Python 文档**：完整的 Python 文档和示例现已上线
> - **注释增强改进**：侧边栏导航、更好的报告、Bug修复
> - **更好的 Scanpy 支持**：修复了标记基因处理问题，改进了 R/Python 同步
> - **Symphony Compare 更新**：改进了比较模块
> - **批量输出和排序**：更新了 runCASSIA_batch 的 HTML 输出，新增排序方法选项
> - **模糊模型别名**：更简便的模型选择，无需记住精确名称

> **2025-05-05**
> 📊 **CASSIA注释基准测试平台现已上线！**
> 本次更新推出了一个全新的基准测试平台，用于评估不同大型语言模型在单细胞注释任务中的表现与成本。
> **LLaMA4 Maverick、Gemini Flash 和 DeepSeek V4 Flash 是目前性价比较高的模型选择。**
> 🔧 新增"自动合并功能"，可统一输出不同层级的细胞类型标签，大幅简化子聚类分析流程。
> 🐛 修复了注释增强代理中的一个错误，提高了低质量注释的优化效果。

> **2025-04-19**
> 🔄 **CASSIA 添加了重试机制和优化的报告存储！**
> 最新更新引入了失败任务的自动重试机制，并优化了报告的存储方式，使访问和管理更加便捷。
> 🎨 **完成CASSIA标志设计！**

> **2025-04-17**
> 🚀 **CASSIA 现在支持自动单细胞注释基准测试！**
> 最新更新引入了一个新功能，可以实现完全自动化的单细胞注释基准测试。结果由 LLMs 自动评估，性能与人类专家相当。
> **专门的基准测试网站即将推出—敬请期待！**

</details>


## 🏗️ 安装

### Python 与命令行工具

```bash
pip install --upgrade cassia
cassia doctor
cassia examples --out cassia_example
```

安装后的 CLI 同时支持 API 后端，以及本地 Codex、Claude Code、Cursor、
OpenCode、Devin、DeepSeek Harness（DSH，`--backend dsh-cli`）或自定义 shell agent。运行 `cassia help` 可查看 one-shot、validated、
Fused Boost、subcluster、consensus、稳定 Judge 和可选 Seurat agent 工作流。
详见 [Python CLI 指南](../CASSIA_python/README.md#cli-quick-start) 与
[发布 benchmark 快照](../Benchmark/cli_release/README.md)。

`cassia agent auto` 可直接完成 Seurat 的聚类修正与注释整合。默认架构采用
短生命周期、带版本的 R 事务，不需要 daemon；支持 `fixed`、`conservative`
和 `adaptive` 三种拓扑策略。例如：`cassia agent auto object.rds --out
runs/conservative --strategy conservative --backend codex-cli --model
gpt-6.3-astra --reasoning-effort high`。使用 `cassia agent compare RUN...` 可在
不再次调用 LLM 的情况下比较已审计的编辑次数、碎片化、QA 和细胞注释覆盖率。

### R

```R
# 安装依赖
install.packages("devtools")
install.packages("reticulate")

# 安装 CASSIA
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

如果因网络问题无法从 GitHub 安装，可以从源码包安装：

```R
# 下载源码包后安装
install.packages("path/to/CASSIA_1.3.2.tar.gz", repos = NULL, type = "source")
```

源码包下载地址：[CASSIA_1.3.2.tar.gz](https://github.com/ElliotXie/CASSIA/raw/main/CASSIA_source_R/CASSIA_1.3.2.tar.gz)

***注意：如果环境第一次没有正确设置，请重启R并运行以下代码***

```R
library(CASSIA)
setup_cassia_env()
```

### 🔑 设置 API 密钥

获取 API 密钥大约需要 3 分钟时间。

**您只需要一个 API 密钥即可使用 CASSIA。** 我们推荐使用 OpenRouter，因为它通过单个 API 密钥即可访问大多数模型（OpenAI、Anthropic、Google 等），无需注册多个服务商。针对国内用户尤其推荐，因为 OpenAI 和 Anthropic 都对国内访问有限制。

```R
# 对于 OpenRouter
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# 对于 OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# 对于 Anthropic
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)

# 自定义 OpenAI 兼容 API（如 DeepSeek）
setLLMApiKey("your_deepseek_api_key", provider = "https://api.deepseek.com", persist = TRUE)

# 本地 LLM - 无需 API 密钥（如 Ollama）
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)
```

> **自定义 API**：CASSIA 支持任何 OpenAI 兼容的 API 端点。只需将 API 的基础 URL 作为 provider 参数即可。

> **本地 LLM**：为了数据隐私和零 API 费用，可使用 Ollama 或 LM Studio 等本地 LLM。本地 URL 无需 API 密钥。

- **API 提供商指南:**
	- [如何获取 OpenRouter API 密钥](https://openrouter.ai/settings/keys)
	- [如何充值 OpenRouter](https://zhuanlan.zhihu.com/p/1898753591528908109)
	- [DeepSeek API 文档](https://api-docs.deepseek.com/)
	- [Ollama API 文档](https://docs.ollama.com/api/introduction)



## 🧬 示例数据

CASSIA 包含两种格式的示例标记数据：
```R
# 加载示例数据
markers_unprocessed <- loadExampleMarkers(processed = FALSE)  # Seurat findallmarkers 输出文件
markers_processed <- loadExampleMarkers(processed = TRUE)     # 处理后格式
```

## ⚙️ 快速开始

```R
# 核心注释功能
runCASSIA_batch(
    marker = markers_unprocessed,                # FindAllMarkers 输出的标记基因数据
    output_name = "cassia_results",              # 输出文件名
    tissue = "Large Intestine",                  # 组织类型
    species = "Human",                           # 物种
    model = "anthropic/claude-sonnet-5.6",         # 使用的模型
    provider = "openrouter",                     # API 提供商
    max_workers = 4                              # 并行工作线程数
)
```

> **想要更好的结果？** 使用 `runCASSIA_pipeline()`，它会自动添加质量评分和 AnnotationBoost 智能体来处理困难的聚类。详见[完整文档](https://docs.cassia.bio/zh)。

## 🤖 支持的模型

您可以为注释和评分选择任何模型。CASSIA 还支持自定义提供商（如 DeepSeek）和本地开源模型（如通过 Ollama 运行的 `gpt-oss:20b`）。

下面列出当前默认与兼容性推荐（2026 年 12 月更新）。这些不是新的 CASSIA 基准测试结果；上方带日期的基准信息仍作为历史记录保留。

### OpenAI

- `gpt-6.3-astra`: 当前旗舰，适合最复杂任务（可用范围可能受限）
- `gpt-6.1-terra`: 均衡默认（推荐）
- `gpt-6-luna`: 快速、低成本选项
- `gpt-4o`: 用于文章的基准测试

### OpenRouter

- `anthropic/claude-sonnet-5.6`: 均衡默认（推荐）
- `openai/gpt-6.3-astra`: 当前 OpenAI 旗舰
- `openai/gpt-6.1-terra`: OpenAI 均衡选项
- `google/gemini-4-carbon`: Google 最强的 Gemini 4 模型
- `google/gemini-4-neon`: 速度快、价格适中的 Gemini 4 选项
- `google/gemini-helium`: 最新的快速、高性价比 Gemini
- `anthropic/claude-haiku-5.5`: 快速、低成本选项
- `deepseek/deepseek-v4.1-flash-1214`: 极低成本选项
- 同时支持 `x-ai/grok-4.7`、`moonshotai/kimi-k3.1-pro` 和 `z-ai/glm-5.4`

### Anthropic

- `claude-sonnet-5-6`: 均衡默认（推荐）
- `claude-opus-5-6`: 当前旗舰
- `claude-haiku-5-5`: 快速选项

### 其他提供商

这些模型可以通过其自有 API 使用。设置方法请参阅 [自定义 API 提供商](https://docs.cassia.bio/zh/docs/r/setting-up-cassia/#自定义-api-提供商)。

- `deepseek-flash`（DeepSeek V4.1 Flash 1214）。提供商：`https://api.deepseek.com`
- `glm-5.4`（GLM 5.4）。提供商：`https://api.z.ai/api/paas/v4/`

### 本地 LLM

- `gpt-oss:20b`: 可通过 Ollama 在本地运行。适合大批量分析，准确率可接受。设置方法请参阅 [本地 LLM](https://docs.cassia.bio/zh/docs/r/setting-up-cassia/#本地-llmollama-lm-studio)。

## 📖 引用

📖 [阅读我们在 Nature Communications 上的论文](https://doi.org/10.1038/s41467-025-67084-x)

Xie, E., Cheng, L., Shireman, J. et al. CASSIA: a multi-agent large language model for automated and interpretable cell annotation. Nat Commun (2025). https://doi.org/10.1038/s41467-025-67084-x

## 📬 联系方式

如有任何问题或需要帮助，欢迎随时邮件联系我们，我们一定会尽力协助：
**xie227@wisc.edu**
如果您觉得我们的项目对您有帮助，请留下一个⭐或者将项目分享给你的朋友，感激不尽！
