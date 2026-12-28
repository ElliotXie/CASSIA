---
title: CASSIA CLI and Agent Subscription Mode
---

## Overview

`pip install CASSIA` installs a `cassia` command. It runs the same CASSIA annotation workflow from the terminal, either through the standard API providers (`openrouter`, `openai`, `anthropic`, or any OpenAI-compatible base URL) or through a coding-agent CLI that is already installed and signed in on your machine. Agent backends reuse that tool's own subscription or API key, so they do not need a CASSIA API key.

```bash
cassia doctor              # check Python, packages and which backends are available
cassia backends list       # list every backend and whether it is ready
cassia validate markers.csv
cassia annotate -i markers.csv --backend codex-cli --tissue brain --species human --out runs/brain_codex
```

## Backends

| Backend | Tool | Executable | Model selection |
|---------|------|------------|-----------------|
| `openrouter` | OpenRouter API | — | `--model`, e.g. `anthropic/claude-sonnet-5.6` (needs `OPENROUTER_API_KEY`) |
| `openai` | OpenAI API | — | `--model`, e.g. `gpt-6.1-terra` (needs `OPENAI_API_KEY`) |
| `anthropic` | Anthropic API | — | `--model`, e.g. `claude-sonnet-5-6` (needs `ANTHROPIC_API_KEY`) |
| `https://...` | Any OpenAI-compatible API | — | `--model`, passed through unchanged |
| `claude-cli` | Claude Code | `claude` | `--model`, e.g. `claude-sonnet-5-6` |
| `codex-cli` | OpenAI Codex CLI | `codex` | `--model`, e.g. `gpt-6-luna` |
| `cursor-agent` | Cursor Agent | `cursor-agent` | `--model`, e.g. `composer-2.5` |
| `opencode` | OpenCode | `opencode` | `--model`, e.g. `opencode/ling-3.0-flash-fin-free` |
| `devin-cli` | Devin CLI | `devin` | `--model` (prompt passed as a file) |
| `dsh-cli` | DeepSeek Harness (DSH) | `dsh` | From your DSH profile config (no `--model`) |
| `shell` | Any command | — | Supply `--command-template` |

API backends accept the same tier shortcuts and aliases as the Python package (`best`, `balanced`, `fast`, `gpt`, `claude`, `gemini`, `deepseek`, ...). See [Setting Up CASSIA](./setting-up-cassia) for the current model list.

### DeepSeek Harness (DSH)

`dsh-cli` calls DeepSeek Harness in headless one-shot mode:

```bash
dsh --profile headless --approval-policy never    # prompt is sent on stdin
```

- The final answer is read from stdout. DSH writes its reasoning to stderr, which CASSIA does not parse.
- `--approval-policy never` makes DSH reject any tool call that would need a human approval instead of waiting forever, so unattended runs never hang.
- DSH chooses the model from its profile config (`@deepseek-ai/dsh-agent-default-model`, for example `model: deepseek-flash`), so CASSIA refuses `--model` with this backend. Change the model in DSH instead.
- DSH reads `DEEPSEEK_API_KEY` from the environment, then from `.env` in the working directory, then from `$DSH_HOME/.env`.
- The `dsh` executable must be on `PATH`; `cassia doctor` shows whether it was found.

```bash
export DEEPSEEK_API_KEY=sk-...
cassia annotate -i markers.csv --backend dsh-cli --tissue brain --species human --out runs/brain_dsh
```

### Custom shell backend

Any tool that reads a prompt and prints an answer can be used with `--backend shell`. Placeholders are shell-quoted: `{prompt}`, `{prompt_file}`, `{input}`, `{out}`, `{cluster}`, `{agent_output_file}` (on macOS and Linux, the unquoted `_raw` variants are rejected).

```bash
cassia annotate -i markers.csv --backend shell \
  --command-template 'my-agent --file {prompt_file}' --out runs/custom
```

## Annotation Modes

| Mode | What it does |
|------|--------------|
| `one-shot` (default) | One annotation call per cluster. |
| `validated` | The same annotation followed by the original CASSIA validator/revision loop (initial answer plus at most two revisions). |
| `fused-boost` | Primary annotation with active queries against the full marker table. Requires `--cluster`. Gene queries are unlimited unless `--max-genes-per-round` is set. |

```bash
cassia annotate -i markers.csv --backend cursor-agent --model composer-2.5 \
  --mode validated --prompt-version v1 --tissue brain --out runs/brain_validated

cassia annotate -i raw_findallmarkers.csv --cluster 3 --major-cluster-info "human brain" \
  --mode fused-boost --backend claude-cli --out runs/brain_fused
```

`--prompt-version v1` uses the original CASSIA annotation prompt; `v2` is the concise CLI prompt. The final JSON is extracted with code, so no extra formatter LLM call is made.

## Outputs

Every completed run writes structured JSON plus deterministic reports:

- API backends: `cassia_results_summary.csv`, `cassia_results_conversations.json`, `cassia_results_report.html`, `run_manifest.json`
- `one-shot` / `validated` with an agent backend: `results.json`, `summary.csv`, `report.md`, `report.html`, `run_manifest.json`
- `fused-boost`: `final.json`, `boost_manifest.json`, `report.md`, `summary.html`

`cassia report RUN_DIR` rebuilds the Markdown and HTML reports from saved artifacts without an LLM call. `cassia resume RUN_DIR` continues an interrupted agent run.

## Other Commands

```bash
# Annotation Boost on one cluster, or automatically on low-confidence clusters
cassia boost run  --run runs/brain_codex --markers raw_findallmarkers.csv --cluster 3 --backend codex-cli
cassia boost auto --run runs/brain_codex --markers raw_findallmarkers.csv --backend codex-cli --max-clusters 5

# Subclusters inside one parent cluster
cassia subcluster run --markers cd8_subcluster_markers.csv \
  --major-cluster-info "CD8 T cell in human tumor" --backend dsh-cli --out runs/cd8_subcluster

# Deterministic majority vote across several runs (no LLM call)
cassia consensus --inputs runs/brain_codex/summary.csv runs/brain_dsh/summary.csv --out runs/consensus.csv

# Blind evaluation against ground truth
cassia judge --truth truth.csv --prediction baseline:predictions.csv --backend codex-cli \
  --judge-model gpt-6-luna --judge-reasoning-effort high --out runs/judge
```

## Using CASSIA from a Coding Agent

`cassia guide` prints an operating guide written for coding agents (Codex, Claude Code, Cursor, OpenCode, DSH). Save it into the project so the agent reads it before it starts:

```bash
cassia guide --out CASSIA_AGENT_GUIDE.md
cassia examples --out cassia_example   # runnable mini project with an offline toy agent
```

## Seurat Clustering Agent

`cassia agent auto` runs integrated Seurat clustering and annotation through short-lived R transactions, with `fixed`, `conservative`, or `adaptive` topology policies:

```bash
cassia agent auto object.rds --out runs/conservative --strategy conservative \
  --backend codex-cli --model gpt-6.3-astra --reasoning-effort high
cassia agent compare runs/conservative runs/adaptive
```

Use `cassia help COMMAND` or `cassia COMMAND --help` for every option.
