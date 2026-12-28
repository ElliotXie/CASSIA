---
title: Setting Up CASSIA
---

First, install the CASSIA package using pip:

```bash
pip install CASSIA
```

## Import CASSIA

```python
import CASSIA
```

## Command-Line Interface

The Python package also installs a `cassia` command for agent-native workflows.
It can run through the standard CASSIA API providers or through local agent CLIs
such as Claude Code, Codex CLI, Cursor Agent, OpenCode, Devin CLI, DeepSeek Harness (DSH),
or a custom shell command.
See [CASSIA CLI and Agent Subscription Mode](./cassia-cli) for every backend,
mode, output file and the DSH setup.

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

# Same run through DeepSeek Harness (DSH); the model comes from your DSH profile
cassia annotate \
  --input markers.csv \
  --backend dsh-cli \
  --tissue brain \
  --species human \
  --out runs/brain_dsh

# Add the original CASSIA coupling validator/revision loop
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

# Primary annotation fused with active full-marker queries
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

Agent CLI backends do not require CASSIA API keys; they reuse the local tool's
own authentication. API-backed CLI runs still use the same keys described below.
Agent annotation defaults to `--mode one-shot`. Select `--mode validated`
to run the original CASSIA coupling validator for up to three annotation/
validation attempts (the initial answer plus at most two revisions).
Prompt `v1` is based on the original CASSIA annotation prompt; `v2` is the concise
CLI prompt. Final JSON extraction is deterministic code and does not make a
separate formatter call. `cassia annotate --mode fused-boost` does not read a
prior one-shot annotation: it combines the original CASSIA annotation reasoning
with active full-marker queries in one session. Gene requests have no default cap;
`--max-genes-per-round` is an optional explicit limit.
Each completed agent annotation mode writes structured JSON and deterministic
Markdown/HTML reports in the same run. The versioned `cassia.annotation.v1`
core fields are shared across modes, while Fused Boost retains its additional
`final_*`, marker-query, and evidence fields. `cassia report RUN_DIR` rebuilds
both reports entirely from saved artifacts without an LLM call. The legacy
`--workflow` option remains available as an alias for `--mode`.
`cassia examples` creates a runnable mini project with marker tables, consensus
inputs, shell scripts, and an offline toy agent. `cassia validate` checks marker
CSV structure, inferred columns, ranking columns, and prepared marker counts
before annotation. `cassia boost auto` prioritizes low-confidence, mixed, or
ambiguous clusters and writes aggregate CSV/HTML reports under `RUN/boost/_auto`;
use `--clusters 3,7,12` to boost an explicit list of clusters instead.
`cassia subcluster run` annotates subclusters inside one parent cluster from a
subcluster marker table and writes CSV/HTML reports in the requested output
directory. `cassia consensus` votes across multiple CASSIA summary/subcluster
CSVs and writes CSV/HTML consensus reports without calling an LLM.

## Setting API Keys

To use LLMs like OpenAI's GPT, Anthropic's Claude, or models via OpenRouter, you will first need to get your API keys from the provider and then set your API keys using the `set_api_key` function.

**Note: API-backed CASSIA workflows require at least one API key.**

**You only need to choose one provider.** OpenRouter is recommended as it provides access to multiple models. You can also use **[custom API providers](#custom-api-providers)** like DeepSeek or local LLMs.

```python
# Set API key (choose one provider)
CASSIA.set_api_key("your-openrouter-key", provider="openrouter")  # Recommended
# CASSIA.set_api_key("your-openai-key", provider="openai")
# CASSIA.set_api_key("your-anthropic-key", provider="anthropic")
```

- Replace `"your-key"` with your actual API key.
- Set `provider` to `"openai"`, `"anthropic"`, or `"openrouter"` depending on your provider.

## Validating API Keys

You can verify that your API keys are working correctly before running analyses:

```python
# Validate all configured providers
CASSIA.validate_api_keys(force_revalidate=True)

# Validate a specific provider
CASSIA.validate_api_keys("openai", force_revalidate=True)
```

## How to Select Models and Providers

There are three providers to choose from: `openrouter`, `openai`, and `anthropic`. Each provider has its own models and pricing.
**Note that the model name must be set exactly as shown below or the model will not be found.**

### OpenRouter

OpenRouter is a platform that offers access to almost all the models supported by major providers. It is recommended to use OpenRouter due to its higher rate limits and access to a variety of models including open source options.

- `anthropic/claude-sonnet-5.6`: High-performance model; default for scoring, annotation boost and subclustering.
- `openai/gpt-6.1-terra`: Balanced option; default for annotation.
- `google/gemini-4-carbon`: Google's frontier Gemini 4 model for the hardest reasoning and agentic work.
- `google/gemini-4-neon`: Fast, mid-priced Gemini 4 model.
- `google/gemini-helium`: Google's newest fast, high-efficiency model; default for merging.
- `deepseek/deepseek-v4.1-flash-1214`: Very low cost, strong open-weight model.

### OpenAI

- `gpt-6.1-terra`: Balanced default (recommended).
- `gpt-6.3-astra`: Flagship model, highest cost.
- `gpt-6-luna`: Fastest and cheapest.

### Anthropic

- `claude-sonnet-5-6`: High-performance model (recommended).
- `claude-opus-5-6`: Highest-capability Claude model.
- `claude-haiku-5-5`: Fast and low-cost.

### Other Providers

These models can be used via their own APIs. See **[Custom API Providers](#custom-api-providers)** for setup.

- `deepseek-flash` (DeepSeek V4.1 Flash 1214): Very low cost, strong open-weight model (recommended). Provider: `https://api.deepseek.com`
- `glm-5.4` (GLM 5.4): Fast and cost-effective. Provider: `https://api.z.ai/api/paas/v4/`
- `kimi-k3.1-pro` (Kimi K3.1 Pro): Strong reasoning capabilities. Provider: `https://api.moonshot.cn/v1`

### Local LLMs

- `gpt-oss:20b`: Can run locally via Ollama. Good for large bulk analysis with acceptable accuracy. See **[Local LLMs](#local-llms-ollama-lm-studio)** for setup.

## Smart Model Settings (Recommended)

CASSIA includes a smart model selection system that allows you to use simple aliases or "tiers" instead of remembering exact model version strings. This makes your code more robust to model version updates.

### Tier Shortcuts
You can use these shortcuts with `openai`, `anthropic` and `openrouter` to get the appropriate model for your needs:

- `"best"`: Selects the highest performing model (e.g., `gpt-6.3-astra`, `claude-opus-5-6`)
- `"balanced"`: Selects a good balance of performance and cost (e.g., `gpt-6.1-terra`, `claude-sonnet-5-6`)
- `"fast"`: Selects the fastest/cheapest model (e.g., `gpt-6-luna`, `claude-haiku-5-5`)
- `"recommended"`: Selects the recommended default (e.g., `gpt-6.1-terra`, `claude-sonnet-5-6`)

Example:
```python
# This will automatically select the best model for OpenAI
CASSIA.runCASSIA_batch(..., model = "best", provider = "openai")
```

### Fuzzy Matching & Aliases
You can also use common names, and CASSIA will resolve them to the correct version:

- `"gpt"` -> resolves to `gpt-6.1-terra` (for OpenAI)
- `"claude"` -> resolves to `claude-sonnet-5-6` (for Anthropic)
- `"gemini"` -> resolves to `google/gemini-helium` (for OpenRouter)
- `"deepseek"` -> resolves to `deepseek/deepseek-v4.1-flash-1214` (for OpenRouter)

## Custom API Providers

CASSIA supports any OpenAI-compatible API endpoint, allowing you to use custom providers like DeepSeek, local LLM servers, or other third-party services.

### Setting Up Custom Providers

To use a custom API provider, specify the full base URL as the `provider` parameter:

```python
# Set API key for custom provider
CASSIA.set_api_key("your-api-key", provider="https://api.your-provider.com")

# Use in analysis
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="results",
    provider="https://api.your-provider.com",
    model="your-model-name",
    tissue="brain",
    species="human"
)
```

### DeepSeek Example

DeepSeek offers high-performance models at competitive prices:

1. Get your API key from [DeepSeek Platform](https://platform.deepseek.com/)
2. Set up in CASSIA:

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

Set all four models: custom providers have no built-in default models, and any stage left on another provider needs that provider's API key.

### Local LLMs (Ollama, LM Studio)

For complete data privacy and zero API costs, you can run LLMs locally. CASSIA supports any OpenAI-compatible local server.

**No API key required for localhost URLs.**

#### Ollama Setup

1. Install Ollama from [ollama.ai](https://ollama.ai)
2. Pull a model: `ollama pull gpt-oss:20b`
3. Ollama runs automatically on `http://localhost:11434`

#### Usage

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

## Reasoning Effort Parameter

**Note:** This parameter is meant for models with adjustable reasoning, mainly the OpenAI GPT-6 series (e.g., `gpt-6.1-terra`). Use OpenAI models via OpenRouter (recommended) or as a verified OpenAI user.

The `reasoning` parameter controls the model's reasoning depth for compatible models.

### Syntax

```python
# Simple string format
reasoning="high"    # Maximum reasoning depth
reasoning="medium"  # Balanced (recommended for GPT-6)
reasoning="low"     # Minimal reasoning

# Dictionary format (Python only)
reasoning={"effort": "high"}

# Default: CASSIA uses "low" for GPT-6 models
reasoning=None  # or omit the parameter
```

### Provider Notes

- **OpenRouter**: CASSIA sends the parameter to models that support it, including GPT-6, Claude 5, Gemini 4 and Helium, DeepSeek V4, Grok 4, Kimi K3, Qwen4 and GLM 5. Other models run without it.
- **OpenAI via OpenRouter**: Full control with reasoning parameter. **Recommended** to avoid identity verification required by direct OpenAI API.
- **OpenAI direct**: Requires identity verification for reasoning models.
- **Anthropic direct**: `reasoning` is passed to Claude as its effort level. If omitted, the model's own default is used.
- **Gemini**: Dynamic thinking - model decides when and how much to think.

### Recommendations

- **GPT-6 series**: Use `reasoning="medium"` - highest effort may take a very long time
- **Claude**: No need to set - the model's own default is used
- **General**: Higher effort = longer processing time + higher cost

Example:
```python
# Using reasoning with GPT-6.1 Terra via OpenRouter
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="results",
    model="openai/gpt-6.1-terra",
    provider="openrouter",
    reasoning="medium",  # Recommended for balanced speed/quality
    tissue="brain",
    species="human"
)
```
