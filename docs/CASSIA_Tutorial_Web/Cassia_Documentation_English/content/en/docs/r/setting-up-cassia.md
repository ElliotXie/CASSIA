---
title: Setting Up CASSIA
---

First, ensure you have the reticulate package and the devtools package installed.

```r
install.packages("reticulate")
install.packages("devtools")
```

Next, you can install the CASSIA package from github:

```r
# Install the CASSIA package
library(devtools)
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

## Setting Up the Python Environment

CASSIA relies on Python for some of its backend processing. When you load the CASSIA package, it attempts to set up the required Python environment automatically. However, if you encounter issues, you can use the `setup_cassia_env()` function to create and configure the necessary Python environment automatically.

```r
library(CASSIA)

# Automatically set up the Python environment if needed
setup_cassia_env()
```

This function will:

- Create a new Python virtual environment named `cassia_env` (default). If virtual environment creation fails, it will attempt to create a Conda environment instead.
- Install the required Python packages: `openai`, `pandas`, `numpy`, `requests`, `anthropic`, `matplotlib`, `seaborn`, and `mygene`.

## Setting API Keys


To use LLMs like OpenAI's GPT, Anthropic's Claude, or models via OpenRouter, you will first need to get your API keys from the provider and then set your API keys using the `setLLMApiKey()` function. Normally it will take about 3 minutes to get the API key from the provider. We recommend starting with OpenRouter, as it offers access to a variety of models including open source options.

**Note: You must set at least one API key to use CASSIA.** You can also use **[custom API providers](#custom-api-providers)** like DeepSeek or local LLMs.

```r

# For OpenRouter
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# For OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# For Anthropic
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)
```

- Replace `"your_api_key"` with your actual API key.
- Set `provider` to `"openai"`, `"anthropic"`, or `"openrouter"` depending on your provider.
- Setting `persist = TRUE` saves the key in your `.Renviron` file for future sessions.

## Validating API Keys

You can verify that your API keys are working correctly before running analyses:

```r
# Validate all configured providers
validate_api_keys(force_revalidate = TRUE)

# Validate a specific provider
validate_api_keys("openai", force_revalidate = TRUE)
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

## Smart Model Settings

CASSIA includes a smart model selection system that allows you to use simple aliases or "tiers" instead of remembering exact model version strings.

### Tier Shortcuts
You can use these shortcuts with `openai`, `anthropic` and `openrouter` to get the appropriate model for your needs:

- `"best"`: Selects the highest performing model (e.g., `gpt-6.3-astra`, `claude-opus-5-6`)
- `"balanced"`: Selects a good balance of performance and cost (e.g., `gpt-6.1-terra`, `claude-sonnet-5-6`)
- `"fast"`: Selects the fastest/cheapest model (e.g., `gpt-6-luna`, `claude-haiku-5-5`)
- `"recommended"`: Selects the recommended default (e.g., `gpt-6.1-terra`, `claude-sonnet-5-6`)

Example:
```r
# This will automatically select the best model for OpenAI (gpt-6.3-astra)
runCASSIA_batch(..., model = "best", provider = "openai")
```

### Fuzzy Matching & Aliases
You can also use common names, and CASSIA will resolve them to the correct version:

- `"gpt"` -> resolves to `gpt-6.1-terra` (for OpenAI)
- `"claude"` -> resolves to `claude-sonnet-5-6` (for Anthropic)
- `"gemini"` -> resolves to `google/gemini-helium` (for OpenRouter)
- `"deepseek"` -> resolves to `deepseek/deepseek-v4.1-flash-1214` (for OpenRouter)

This makes your code more robust to model version updates.

## Custom API Providers

CASSIA supports any OpenAI-compatible API endpoint, allowing you to use custom providers like DeepSeek, local LLM servers, or other third-party services.

### Setting Up Custom Providers

To use a custom API provider, specify the full base URL as the `provider` parameter:

```r
# Set API key for custom provider
setLLMApiKey("your-api-key", provider = "https://api.your-provider.com", persist = TRUE)

# Use in analysis
runCASSIA_batch(
    marker = markers,
    output_name = "results",
    provider = "https://api.your-provider.com",
    model = "your-model-name",
    tissue = "brain",
    species = "human"
)
```

### DeepSeek Example

DeepSeek offers high-performance models at competitive prices:

1. Get your API key from [DeepSeek Platform](https://platform.deepseek.com/)
2. Set up in CASSIA:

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

Set all four models: custom providers have no built-in default models, and any stage left on another provider needs that provider's API key.

### Local LLMs (Ollama, LM Studio)

For complete data privacy and zero API costs, you can run LLMs locally. CASSIA supports any OpenAI-compatible local server.

**No API key required for localhost URLs.**

#### Ollama Setup

1. Install Ollama from [ollama.ai](https://ollama.ai)
2. Pull a model: `ollama pull gpt-oss:20b`
3. Ollama runs automatically on `http://localhost:11434`

#### Usage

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

## Reasoning Effort Parameter

**Note:** This parameter is meant for models with adjustable reasoning, mainly the OpenAI GPT-6 series (e.g., `gpt-6.1-terra`). Use OpenAI models via OpenRouter (recommended) or as a verified OpenAI user.

The `reasoning` parameter controls the model's reasoning depth for compatible models.

### Syntax

```r
reasoning = "high"    # Maximum reasoning depth
reasoning = "medium"  # Balanced (recommended for GPT-6)
reasoning = "low"     # Minimal reasoning
reasoning = NULL      # Default (or omit): "low" for GPT-6
```

### Provider Notes

- **OpenRouter**: CASSIA sends the parameter to models that support it, including GPT-6, Claude 5, Gemini 4 and Helium, DeepSeek V4, Grok 4, Kimi K3, Qwen4 and GLM 5. Other models run without it.
- **OpenAI via OpenRouter**: Full control with reasoning parameter. **Recommended** to avoid identity verification required by direct OpenAI API.
- **OpenAI direct**: Requires identity verification for reasoning models.
- **Anthropic direct**: `reasoning` is passed to Claude as its effort level. If omitted, the model's own default is used.
- **Gemini**: Dynamic thinking - model decides when and how much to think.

### Recommendations

- **GPT-6 series**: Use `reasoning = "medium"` - highest effort may take a very long time
- **Claude**: No need to set - the model's own default is used
- **General**: Higher effort = longer processing time + higher cost

Example:
```r
# Using reasoning with GPT-6.1 Terra via OpenRouter
runCASSIA_batch(
    marker = markers,
    output_name = "results",
    model = "openai/gpt-6.1-terra",
    provider = "openrouter",
    reasoning = "medium",  # Recommended for balanced speed/quality
    tissue = "brain",
    species = "human"
)
```
