<div align="center">

<img src="finallogo.png" width="150" style="vertical-align: middle;" />

[English](README.md) | [中文](README_CN.md)

</div>

**CASSIA** (Collaborative Agent System for Single-cell Interpretable Annotation) is a tool that enhances cell type annotation using multi-agent Large Language Models (LLMs).


🌐 [CASSIA Web UI (cassia.bio)](https://cassia.bio/) - Try CASSIA's core features online. For a comprehensive experience with all advanced features, use our R or Python package.

📚 [Complete Documentation/Vignette (docs.cassia.bio)](https://docs.cassia.bio/en)

🤖 [LLMs Annotation Benchmark (sc-llm-benchmark.pages.dev)](https://sc-llm-benchmark.pages.dev/methods/cassia)



## 📰 News

> **2026-12-28**
> 🔧 **CASSIA v1.4.5 — complete cell type names and a faster CLI.**
> - Cell type names with a comma inside brackets, such as "Enteric glia (mature, PLP1+)", are no longer cut off in consensus, merging, uncertainty scoring and reports.
> - `cassia` commands and `import CASSIA` start faster, because plotting and Scanpy libraries now load only when needed.

> **2026-12-27**
> 🔧 **CASSIA v1.4.4 — uncertainty scoring fixes.**
> - `runCASSIA_n_times_similarity_score()` works again; it failed on every call in v1.4.3.
> - Uncertainty scoring now uses a Cell Ontology name only when it matches exactly (label or synonym). Before, a near match could turn one cell type into another, such as "NK cell" into "mature NK T cell". Similarity scores can differ slightly from earlier versions.

> **2026-12-27**
> 🔧 **CASSIA v1.4.3 — current models and bug fixes.**
> Update with `pip install --upgrade cassia` or `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`.
> - **Latest models**: defaults and aliases now use Claude Opus 5.6 / Sonnet 5.6 and Gemini Helium. Reasoning models get a larger output limit, so long thinking no longer leaves an empty answer.
> - **R fixes**: `runCASSIA()` works again, `symphonyCompare()` has a valid default preset, `runCASSIA_n_times()` accepts `reasoning`, and `runCASSIA_pipeline()` applies `search_strategy`.
> - **Python fixes**: merging respects `temperature`, subclustering accepts a CSV path, and score reports work with current batch output.

> **2026-12-13**
> 🚀 **CASSIA v1.4.2 — new models, more agent backends, and new annotation workflows.**
> Update with `pip install --upgrade cassia` or `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`.
> - **Latest models**: defaults and aliases now point to GPT-6.3 Astra / GPT-6.1 Terra / GPT-6 Luna, Claude Opus / Sonnet / Haiku 5.5, Gemini 4 Carbon / Neon / Hydrogen (Gemini 4 Argon is deprecated and now maps to Carbon), DeepSeek V4.1 Flash, Kimi K3.1 Pro and Grok 4.7.
> - **More CLI agent backends**: the `cassia` command can now run through DeepSeek Harness (`--backend dsh-cli`) and Devin CLI (`--backend devin-cli`), alongside Claude Code, Codex CLI, Cursor Agent and OpenCode.
> - **Multi-cluster Annotation Boost** ([#26](https://github.com/ElliotXie/CASSIA/issues/26)): pass several clusters to `runCASSIA_annotationboost(cluster_name = c("3", "7", "12"))` to boost them in parallel, or use `cassia boost auto --clusters 3,7,12`.
> - **Direct Fused Boost in R and Python**: `runCASSIA(mode = "fused_boost", cluster_name = ...)` annotates a cluster while actively querying the full marker table.
> - **Marker ranking and layered markers**: new ranking methods (`logfc_pval`, `rank_product`, `specificity`, `auc`), adjustable `marker_filters`, and `compute_hierarchical_marker_sets()` for layered marker tables in batch and subclustering runs.
> - **Fix** ([#25](https://github.com/ElliotXie/CASSIA/issues/25)): the scored analysis HTML report now shows the full analysis history.

<details>
<summary>📜 Previous Updates (click to expand)</summary>

> **2026-04-08**
> 🐛 **Bug fix released — please update to the latest version (v1.3.7).**
> A recent change to CASSIA's networking layer introduced an issue that could cause some users to see errors when running annotations. This is now fixed.
> - **R / Python users:** update to **v1.3.7** —
>   `remotes::install_github("ElliotXie/CASSIA/CASSIA_R", force = TRUE, upgrade = "never")`
>   or `pip install --upgrade cassia`
> - **Web users:** open [cassia.bio](https://cassia.bio/) in an incognito window (or clear your browser cache) to pick up the new build.
> - If you still see an error after updating, please open an [issue](https://github.com/ElliotXie/CASSIA/issues).

> **2025-11-29**
>🎇 **Major update with new features and improvements!**
> - **Python Documentation**: Complete Python docs and vignettes now available
> - **Annotation Boost Improvements**: Sidebar navigation, better reports, bug fixes
> - **Better Scanpy Support**: Fixed marker processing, improved R/Python sync
> - **Symphony Compare Update**: Improved comparison module
> - **Batch Output & Ranking**: Updated HTML output for runCASSIA_batch with new ranking method option
> - **Fuzzy Model Aliases**: Easier model selection without remembering exact names

> **2025-05-05**
> 📊 **CASSIA annotation benchmark is now online!**
> The latest update introduces a new benchmarking platform that evaluates how different LLMs perform on single-cell annotation tasks, including accuracy and cost.
> **LLaMA4 Maverick, Gemini Flash, and DeepSeek V4 Flash** are highly cost-effective options.
> 🔧 A new **auto-merge** function unifies CASSIA output across different levels, making subclustering much easier.
> 🐛 Fixed a bug in the annotation boost agent to improve downstream refinement.

> **2025-04-19**
> 🔄 **CASSIA adds a retry mechanism and optimized report storage!**
> The latest update introduces an automatic retry mechanism for failed tasks and optimizes how reports are stored for easier access and management.
> 🎨 **The CASSIA logo has been drawn and added to the project!**

> **2025-04-17**
> 🚀 **CASSIA now supports automatic single-cell annotation benchmarking!**
> The latest update introduces a new function that enables fully automated benchmarking of single-cell annotation. Results are evaluated automatically using LLMs, achieving performance on par with human experts.
> **A dedicated benchmark website is coming soon—stay tuned!**

</details>


## 🏗️ Installation

### Python and CLI

```bash
pip install --upgrade cassia
cassia doctor
cassia examples --out cassia_example
```

The installed CLI supports API backends and local Codex, Claude Code, Cursor,
OpenCode, Devin, DeepSeek Harness (DSH, `--backend dsh-cli`), or custom-shell agents. Run `cassia help` to see one-shot, validated, Fused
Boost, subcluster, consensus, stable Judge, and optional Seurat agent workflows.
See the [Python CLI guide](../CASSIA_python/README.md#cli-quick-start) and the
[release benchmark snapshot](../Benchmark/cli_release/README.md).

Integrated Seurat clustering and annotation is available through `cassia agent
auto`. It runs short-lived, versioned R transactions by default—no daemon is
required—and supports `fixed`, `conservative`, and `adaptive` topology policies.
For example: `cassia agent auto object.rds --out runs/conservative --strategy
conservative --backend codex-cli --model gpt-6.3-astra --reasoning-effort high`.
Use `cassia agent compare RUN...` to compare audited edit, fragmentation, QA,
and labeled-cell coverage metrics without another LLM call.

### R

```R
# Install dependencies
install.packages("devtools")
install.packages("reticulate")

# Install CASSIA
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

If you have network issues installing from GitHub, you can install from source:

```R
# Install from downloaded source package
install.packages("path/to/CASSIA_1.3.2.tar.gz", repos = NULL, type = "source")
```

Download source package: [CASSIA_1.3.2.tar.gz](https://github.com/ElliotXie/CASSIA/raw/main/CASSIA_source_R/CASSIA_1.3.2.tar.gz)

***Note: If the environment is not set up correctly the first time, please restart R and run the code below***

```R
library(CASSIA)
setup_cassia_env()
```



### 🔑 Set Up API Key

It should take about 3 minutes to get your API key.

**You only need one API key to use CASSIA.** We recommend OpenRouter since it provides access to most models (OpenAI, Anthropic, Google, etc.) through a single API key — no need to sign up for multiple providers.

```R
# For OpenRouter
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# For OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# For Anthropic
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)

# For custom OpenAI-compatible APIs (e.g., DeepSeek)
setLLMApiKey("your_deepseek_api_key", provider = "https://api.deepseek.com", persist = TRUE)

# For local LLMs - no API key needed (e.g., Ollama)
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)
```

> **Custom APIs**: CASSIA supports any OpenAI-compatible API endpoint. Simply use the base URL as the provider parameter.

> **Local LLMs**: For data privacy and zero API costs, use local LLMs like Ollama or LM Studio. No API key required for localhost URLs.


- **API Provider Guides:**
	- [How to get an OpenAI api key](https://platform.openai.com/api-keys)
	- [How to get an Anthropic api key](https://console.anthropic.com/settings/keys)
	- [How to get an OpenRouter api key](https://openrouter.ai/settings/keys)
    - [OpenAI API Documentation](https://developers.openai.com/api/docs/)
    - [Anthropic API Documentation](https://docs.anthropic.com/)
    - [OpenRouter API Documentation](https://openrouter.ai/docs/quick-start)
    - [DeepSeek API Documentation](https://api-docs.deepseek.com/)
    - [Ollama API Documentation](https://docs.ollama.com/api/introduction)


## 🧬 Example Data

CASSIA includes example marker data in two formats:
```R
# Load example data
markers_unprocessed <- loadExampleMarkers(processed = FALSE)  # Direct Seurat output
markers_processed <- loadExampleMarkers(processed = TRUE)     # Processed format
```

## ⚙️ Quick Start

```R
# Core annotation
runCASSIA_batch(
    marker = markers_unprocessed,                # Marker data from FindAllMarkers
    output_name = "cassia_results",              # Output file name
    tissue = "Large Intestine",                  # Tissue type
    species = "Human",                           # Species
    model = "anthropic/claude-sonnet-5.6",         # Model to use
    provider = "openrouter",                     # API provider
    max_workers = 4                              # Number of parallel workers
)
```

> **Want even better results?** Use `runCASSIA_pipeline()` which adds automatic quality scoring and the AnnotationBoost agent for difficult clusters. See [complete documentation](https://docs.cassia.bio/en) for details.

## 🤖 Supported Models

You can choose any model for annotation and scoring. CASSIA also supports custom providers (e.g., DeepSeek) and local open-source models (e.g., `gpt-oss:20b` via Ollama).

The current defaults are listed below (updated December 2026). They are compatibility recommendations, not new CASSIA benchmark results; the dated benchmark entries above remain historical records.

### OpenAI

- `gpt-6.3-astra`: Current flagship for the hardest workloads (availability may vary)
- `gpt-6.1-terra`: Balanced default (Recommended)
- `gpt-6-luna`: Fast, cost-sensitive option
- `gpt-4o`: Used in the benchmark

### OpenRouter

- `anthropic/claude-sonnet-5.6`: Balanced default (Recommended)
- `openai/gpt-6.3-astra`: Current OpenAI flagship
- `openai/gpt-6.1-terra`: Balanced OpenAI option
- `google/gemini-4-carbon`: Google's frontier Gemini 4 model
- `google/gemini-4-neon`: Fast, mid-priced Gemini 4 option
- `google/gemini-helium`: Newest fast, high-efficiency Gemini
- `anthropic/claude-haiku-5.5`: Fast, low-cost option
- `deepseek/deepseek-v4.1-flash-1214`: Very low-cost option
- `x-ai/grok-4.7`, `moonshotai/kimi-k3.1-pro`, and `z-ai/glm-5.4` are also supported

### Anthropic

- `claude-sonnet-5-6`: Balanced default (Recommended)
- `claude-opus-5-6`: Current flagship
- `claude-haiku-5-5`: Fast option

### Other Providers

These models can be used via their own APIs. See [Custom API Providers](https://docs.cassia.bio/en/docs/r/setting-up-cassia/#custom-api-providers) for setup.

- `deepseek-flash` (DeepSeek V4.1 Flash 1214). Provider: `https://api.deepseek.com`
- `glm-5.4` (GLM 5.4). Provider: `https://api.z.ai/api/paas/v4/`

### Local LLMs

- `gpt-oss:20b`: Can run locally via Ollama. Good for large bulk analysis with acceptable accuracy. See [Local LLMs](https://docs.cassia.bio/en/docs/r/setting-up-cassia/#local-llms-ollama-lm-studio) for setup.

## 📖 Citation

📖 [Read our paper in Nature Communications](https://doi.org/10.1038/s41467-025-67084-x)

Xie, E., Cheng, L., Shireman, J. et al. CASSIA: a multi-agent large language model for automated and interpretable cell annotation. Nat Commun (2025). https://doi.org/10.1038/s41467-025-67084-x

## 📬 Contact

If you have any questions or need help, feel free to email us. We are always happy to help:
**xie227@wisc.edu**
If you find this project helpful, please share it with your friends, and give this repo a star ⭐
Many thanks!
