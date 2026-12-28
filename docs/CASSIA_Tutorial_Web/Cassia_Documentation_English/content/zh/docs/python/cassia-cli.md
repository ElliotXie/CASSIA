---
title: CASSIA CLI 与 Agent Subscription 模式
---

## 概述

`pip install CASSIA` 会同时安装 `cassia` 命令。它在终端中运行与 Python 包相同的 CASSIA 注释流程，既可以使用标准 API 提供商（`openrouter`、`openai`、`anthropic` 或任意 OpenAI 兼容的 base URL），也可以调用您本机已安装并登录的编程智能体 CLI。智能体后端复用该工具自身的订阅或 API 密钥，因此不需要 CASSIA API 密钥。

```bash
cassia doctor              # 检查 Python、依赖包以及可用的后端
cassia backends list       # 列出所有后端及其是否就绪
cassia validate markers.csv
cassia annotate -i markers.csv --backend codex-cli --tissue brain --species human --out runs/brain_codex
```

## 后端

| 后端 | 工具 | 可执行文件 | 模型选择 |
|------|------|------------|----------|
| `openrouter` | OpenRouter API | — | `--model`，如 `anthropic/claude-sonnet-5.6`（需要 `OPENROUTER_API_KEY`） |
| `openai` | OpenAI API | — | `--model`，如 `gpt-6.1-terra`（需要 `OPENAI_API_KEY`） |
| `anthropic` | Anthropic API | — | `--model`，如 `claude-sonnet-5-6`（需要 `ANTHROPIC_API_KEY`） |
| `https://...` | 任意 OpenAI 兼容 API | — | `--model`，原样传递 |
| `claude-cli` | Claude Code | `claude` | `--model`，如 `claude-sonnet-5-6` |
| `codex-cli` | OpenAI Codex CLI | `codex` | `--model`，如 `gpt-6-luna` |
| `cursor-agent` | Cursor Agent | `cursor-agent` | `--model`，如 `composer-2.5` |
| `opencode` | OpenCode | `opencode` | `--model`，如 `opencode/ling-3.0-flash-fin-free` |
| `devin-cli` | Devin CLI | `devin` | `--model`（提示词通过文件传入） |
| `dsh-cli` | DeepSeek Harness (DSH) | `dsh` | 由 DSH 配置文件决定（不支持 `--model`） |
| `shell` | 任意命令 | — | 通过 `--command-template` 指定 |

API 后端支持与 Python 包相同的档位快捷方式和别名（`best`、`balanced`、`fast`、`gpt`、`claude`、`gemini`、`deepseek` 等）。当前模型列表见 [设置 CASSIA](./setting-up-cassia)。

### DeepSeek Harness (DSH)

`dsh-cli` 以 headless 一次性模式调用 DeepSeek Harness：

```bash
dsh --profile headless --approval-policy never    # 提示词通过 stdin 发送
```

- 最终答案从 stdout 读取；DSH 的推理过程写入 stderr，CASSIA 不会解析它。
- `--approval-policy never` 会让 DSH 直接拒绝需要人工批准的工具调用，而不是一直等待，因此无人值守运行不会卡住。
- DSH 从配置文件（`@deepseek-ai/dsh-agent-default-model`，例如 `model: deepseek-flash`）选择模型，因此该后端不接受 `--model`，请在 DSH 中修改模型。
- DSH 依次从环境变量、工作目录下的 `.env`、`$DSH_HOME/.env` 读取 `DEEPSEEK_API_KEY`。
- `dsh` 可执行文件需要在 `PATH` 中；`cassia doctor` 会显示是否找到。

```bash
export DEEPSEEK_API_KEY=sk-...
cassia annotate -i markers.csv --backend dsh-cli --tissue brain --species human --out runs/brain_dsh
```

### 自定义 shell 后端

任何读取提示词并输出答案的工具都可以通过 `--backend shell` 使用。占位符会自动做 shell 转义：`{prompt}`、`{prompt_file}`、`{input}`、`{out}`、`{cluster}`、`{agent_output_file}`（在 macOS 和 Linux 上，未转义的 `_raw` 形式会被拒绝）。

```bash
cassia annotate -i markers.csv --backend shell \
  --command-template 'my-agent --file {prompt_file}' --out runs/custom
```

## 注释模式

| 模式 | 说明 |
|------|------|
| `one-shot`（默认） | 每个聚类一次注释调用。 |
| `validated` | 在同样的注释之后运行原始 CASSIA 验证/修订循环（初始答案加最多两次修订）。 |
| `fused-boost` | 在主注释过程中主动查询完整标记基因表。需要 `--cluster`。除非设置 `--max-genes-per-round`，基因查询数量不受限制。 |

```bash
cassia annotate -i markers.csv --backend cursor-agent --model composer-2.5 \
  --mode validated --prompt-version v1 --tissue brain --out runs/brain_validated

cassia annotate -i raw_findallmarkers.csv --cluster 3 --major-cluster-info "human brain" \
  --mode fused-boost --backend claude-cli --out runs/brain_fused
```

`--prompt-version v1` 使用原始 CASSIA 注释提示词；`v2` 为精简的 CLI 提示词。最终 JSON 由代码提取，不会额外调用格式化 LLM。

## 输出

每次完成的运行都会写入结构化 JSON 和确定性报告：

- API 后端：`cassia_results_summary.csv`、`cassia_results_conversations.json`、`cassia_results_report.html`、`run_manifest.json`
- 使用智能体后端的 `one-shot` / `validated`：`results.json`、`summary.csv`、`report.md`、`report.html`、`run_manifest.json`
- `fused-boost`：`final.json`、`boost_manifest.json`、`report.md`、`summary.html`

`cassia report RUN_DIR` 可在不调用 LLM 的情况下根据已保存的结果重新生成 Markdown 和 HTML 报告。`cassia resume RUN_DIR` 可继续被中断的智能体运行。

## 其他命令

```bash
# 对单个聚类运行 Annotation Boost，或自动处理低置信度聚类
cassia boost run  --run runs/brain_codex --markers raw_findallmarkers.csv --cluster 3 --backend codex-cli
cassia boost auto --run runs/brain_codex --markers raw_findallmarkers.csv --backend codex-cli --max-clusters 5

# 对某个大类内部的亚群进行注释
cassia subcluster run --markers cd8_subcluster_markers.csv \
  --major-cluster-info "CD8 T cell in human tumor" --backend dsh-cli --out runs/cd8_subcluster

# 跨多次运行的确定性多数投票（不调用 LLM）
cassia consensus --inputs runs/brain_codex/summary.csv runs/brain_dsh/summary.csv --out runs/consensus.csv

# 与真实标签进行盲评
cassia judge --truth truth.csv --prediction baseline:predictions.csv --backend codex-cli \
  --judge-model gpt-6-luna --judge-reasoning-effort high --out runs/judge
```

## 在编程智能体中使用 CASSIA

`cassia guide` 会输出一份为编程智能体（Codex、Claude Code、Cursor、OpenCode、DSH）编写的操作指南。将其保存到项目中，让智能体在开始前阅读：

```bash
cassia guide --out CASSIA_AGENT_GUIDE.md
cassia examples --out cassia_example   # 生成带离线示例智能体的可运行小项目
```

## Seurat 聚类智能体

`cassia agent auto` 通过短生命周期的 R 事务完成 Seurat 聚类与注释，支持 `fixed`、`conservative`、`adaptive` 三种拓扑策略：

```bash
cassia agent auto object.rds --out runs/conservative --strategy conservative \
  --backend codex-cli --model gpt-6.3-astra --reasoning-effort high
cassia agent compare runs/conservative runs/adaptive
```

所有选项请使用 `cassia help COMMAND` 或 `cassia COMMAND --help` 查看。
