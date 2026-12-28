/**
 * Request rules that depend on the model, shared by every provider path.
 *
 * Matching is by model family, so a point release (gpt-6.3-astra, claude-opus-5-6)
 * inherits the rules of its family instead of needing a new entry.
 */

const REASONING_FAMILIES = /gpt-?[56]|claude-(?:opus|sonnet|haiku)-5|claude-(?:fable|mythos)|deepseek-(?:v4|flash)|gemini-(?:[34]|helium)|grok-4|kimi-k3|qwen4|glm-5|minimax-m[34]|mistral-5/i;
const CLAUDE_5 = /claude-(?:(?:opus|sonnet|haiku)-5|fable|mythos)/i;

/** Models that reject reasoning effort "none" on OpenRouter. */
const ALWAYS_REASONS = /gpt-6\.[23]|gpt-6(?:\.\d)?-astra|claude-(?:opus|sonnet)-5[.-][5-9]|claude-(?:fable|mythos)|gemini-(?:[34]|helium)|grok-4\.[5-9]|glm-5\.[34]|minimax-m(?:3\.1|4)/i;

const REASONING_OUTPUT_TOKENS = 16384;

export function isClaude5(model: string) {
    return CLAUDE_5.test(model || '');
}

/** GPT-5, GPT-6 and current Claude models do not accept a sampling temperature. */
export function omitsTemperature(model: string) {
    return /gpt-?[56]|claude-opus-4[.-][78]/i.test(model || '') || isClaude5(model);
}

export function alwaysReasons(model: string) {
    return ALWAYS_REASONS.test(model || '');
}

/**
 * Reasoning is billed against the output limit, so the 4,096 to 7,000 token
 * budgets CASSIA was written with can run out before any text is produced.
 * Short budgets (connection tests) are left alone.
 */
export function outputTokenBudget(model: string, requested: number) {
    return requested >= 4096 && REASONING_FAMILIES.test(model || '')
        ? Math.max(requested, REASONING_OUTPUT_TOKENS)
        : requested;
}
