import type { ChatMessage, ReasoningConfig, Row } from './types'
import OpenAI from 'openai';
import axios from 'axios';
import modelSettings from '@/../public/examples/model_settings.json';
import { DEFAULT_MODELS } from '../config/model-data.ts';
import { getProviderBaseUrl } from './proxy-config';
import { alwaysReasons, isClaude5, omitsTemperature, outputTokenBudget } from './model_params';

function isDeepSeekV4(provider: string|URL, model: string) {
    try {
        return new URL(provider).hostname === 'api.deepseek.com'
            && /deepseek-(v4|flash)/i.test(model);
    } catch {
        return false;
    }
}

/** The provider's own explanation, when /api/proxy passed one on. */
function proxyErrorMessage(errorData: { details?: string; error?: string }, status: number) {
    let detail = '';
    try {
        const body = JSON.parse(errorData.details ?? '');
        detail = body.error?.message || body.message || '';
    } catch {
        // Not JSON: the generic message has to do
    }
    const message = errorData.error || `HTTP ${status}`;
    return detail ? `${message} - ${detail}` : message;
}

function getDeepSeekThinkingParams(reasoningConfig: ReasoningConfig | null) {
    const effort = reasoningConfig?.effort?.toLowerCase();
    if (!effort) return {};
    if (effort === 'none') return { thinking: { type: 'disabled' } };

    const normalizedEffort = ({
        minimal: 'low',
        medium: 'high',
        xhigh: 'high',
    } as Record<string, string>)[effort] || effort;
    const params: Row = { thinking: { type: 'enabled' } };
    if (['low', 'high', 'max'].includes(normalizedEffort)) {
        params.reasoning_effort = normalizedEffort;
    }
    return params;
}

/**
 * Call an LLM from various providers and return the generated text.
 *
 * @param {string} prompt - The user prompt to send to the LLM
 * @param {string} provider - One of "openai", "anthropic", or "openrouter", or custom HTTP URL
 * @param {string} model - Specific model from the provider to use (e.g., "gpt-6.1-terra" for OpenAI)
 * @param {string} apiKey - API key for the provider (if null, gets from environment)
 * @param {number} temperature - Sampling temperature (0-1)
 * @param {number} maxTokens - Maximum tokens to generate
 * @param {string} systemPrompt - Optional system prompt for providers that support it
 * @param {object} additionalParams - Additional parameters to pass to the provider's API
 * @param {object} reasoningConfig - Optional reasoning config (OpenAI, OpenRouter, custom HTTP)
 * @param {string} [reasoningConfig.effort] - "high"|"medium"|"low"|"minimal"|"none"
 * @param {number} [reasoningConfig.max_tokens] - Max tokens for reasoning
 * @param {boolean} [reasoningConfig.exclude] - Exclude reasoning from response
 * @param {boolean} [reasoningConfig.enabled] - Enable with default settings
 * @returns {Promise<string>} The generated text response
 */
export async function callLLM(
    prompt: string,
    provider: string = "openai",
    model: string | null = null,
    apiKey: string | null = null,
    temperature: number = 0.7,
    maxTokens: number = 7000,
    systemPrompt: string | null = null,
    additionalParams: Row | null = null,
    reasoningConfig: ReasoningConfig | null = null,
    signal: AbortSignal | null = null
): Promise<string> {
    provider = provider.toLowerCase();
    additionalParams = additionalParams || {};
    
    // Use default model if not specified
    if (!model) {
        model = DEFAULT_MODELS[provider];
        if (!model) {
            throw new Error(`No model specified and no default available for provider: ${provider}`);
        }
    }
    
    maxTokens = outputTokenBudget(model, maxTokens);

    // API key is required in browser environment
    if (!apiKey) {
        throw new Error(`API key is required for provider: ${provider}`);
    }
    
    // Prepare messages format
    let messages = [];
    if (systemPrompt) {
        messages.push({ role: "system", content: systemPrompt });
    }
    messages.push({ role: "user", content: prompt });
    
    // OpenAI API call - uses Responses API for current reasoning models
    if (provider === "openai") {
        try {
            const { baseUrl: proxyUrl } = getProviderBaseUrl('openai');
            const clientOpts: ConstructorParameters<typeof OpenAI>[0] = { apiKey, dangerouslyAllowBrowser: true };
            if (proxyUrl) clientOpts.baseURL = proxyUrl;
            const client = new OpenAI(clientOpts);

            // Handle message history properly for OpenAI
            let apiMessages = [...messages];

            // If additional_params contains message history, merge it properly
            if ('messages' in additionalParams) {
                // Use the full conversation history from additional_params instead
                const historyMessages = { ...additionalParams }.messages;
                delete additionalParams.messages;
                apiMessages = historyMessages;

                // Only add system prompt if it's not already in the history
                if (systemPrompt && !apiMessages.some(msg => msg.role === 'system')) {
                    apiMessages.unshift({ role: "system", content: systemPrompt });
                }
            }

            // Valid OpenAI reasoning effort values (excludes 'none')
            const VALID_REASONING_EFFORTS = ['high', 'medium', 'low'];

            const openAIModelLower = model.toLowerCase();
            if (!reasoningConfig && (openAIModelLower.includes('gpt-6') || openAIModelLower.includes('gpt6'))) {
                reasoningConfig = { effort: 'low' };
            } else if (!reasoningConfig && (openAIModelLower.includes('gpt-5.6') || openAIModelLower.includes('gpt5.6'))) {
                reasoningConfig = { effort: 'medium' };
            }

            // Only use Responses API if effort is a valid value
            const useResponsesAPI = reasoningConfig
                && reasoningConfig.effort
                && VALID_REASONING_EFFORTS.includes(reasoningConfig.effort.toLowerCase());

            if (useResponsesAPI) {
                // Responses API for reasoning models (GPT-5.6, GPT-6, o-series)
                const requestOptions = {
                    model,
                    input: apiMessages,
                    reasoning: { effort: reasoningConfig?.effort?.toLowerCase() },
                    max_output_tokens: maxTokens,
                    ...additionalParams
                };
                const response = await client.responses.create(requestOptions as OpenAI.Responses.ResponseCreateParamsNonStreaming, { signal });
                return response.output_text;
            } else {
                // Chat Completions API (default - more stable, widely supported)
                // Newer OpenAI reasoning models require max_completion_tokens.
                const requestOptions = {
                    model,
                    messages: apiMessages,
                    ...(omitsTemperature(model) ? {} : { temperature }),
                    max_completion_tokens: maxTokens,
                    ...additionalParams
                };
                const response = await client.chat.completions.create(requestOptions as OpenAI.Chat.ChatCompletionCreateParamsNonStreaming, { signal });
                return response.choices[0].message.content ?? '';
            }
        } catch (error: any) {
            if (error.name === 'AbortError' || signal?.aborted) throw error;
            throw new Error(`OpenAI API error: ${error.message}`);
        }
    }
    
    // Custom OpenAI-compatible API call (base_url as provider)
    else if (provider.startsWith("http")) {
        try {
            if (!apiKey) {
                throw new Error("API key is required for custom endpoint");
            }

            // Handle message history properly
            let apiMessages = [...messages];

            // If additional_params contains message history, merge it properly
            if ('messages' in additionalParams) {
                // Use the full conversation history from additional_params instead
                const historyMessages = { ...additionalParams }.messages;
                delete additionalParams.messages;
                apiMessages = historyMessages;

                // Only add system prompt if it's not already in the history
                if (systemPrompt && !apiMessages.some(msg => msg.role === 'system')) {
                    apiMessages.unshift({ role: "system", content: systemPrompt });
                }
            }

            // Check if we're in a browser environment
            const isBrowser = typeof window !== 'undefined';
            const deepSeekV4 = isDeepSeekV4(provider, model);
            const deepSeekThinkingParams = deepSeekV4
                ? getDeepSeekThinkingParams(reasoningConfig)
                : {};

            if (isBrowser) {
                // Use proxy to bypass CORS in browser
                const requestBody = {
                    baseUrl: provider,
                    apiKey: apiKey,
                    model,
                    messages: apiMessages,
                    temperature,
                    max_tokens: maxTokens,
                    ...deepSeekThinkingParams,
                    ...additionalParams
                };

                const response = await fetch('/api/proxy', {
                    method: 'POST',
                    headers: { 'Content-Type': 'application/json' },
                    body: JSON.stringify(requestBody),
                    ...(signal ? { signal } : {})
                });

                if (!response.ok) {
                    const errorData = await response.json().catch(() => ({}));
                    throw new Error(proxyErrorMessage(errorData, response.status));
                }

                const data = await response.json();
                return data.choices[0].message.content;
            } else {
                // Direct call in Node.js environment (no CORS issues)
                const client = new OpenAI({
                    apiKey: apiKey,
                    baseURL: provider,
                });

                // DeepSeek V4 uses native Chat Completions thinking controls.
                // Other compatible endpoints keep the existing Responses API path.
                if (deepSeekV4) {
                    const requestOptions = {
                        model,
                        messages: apiMessages,
                        temperature,
                        max_tokens: maxTokens,
                        ...deepSeekThinkingParams,
                        ...additionalParams
                    };
                    const response = await client.chat.completions.create(requestOptions as OpenAI.Chat.ChatCompletionCreateParamsNonStreaming, { signal });
                    return response.choices[0].message.content ?? '';
                } else if (reasoningConfig && reasoningConfig.effort) {
                    // Responses API for reasoning models
                    const requestOptions = {
                        model,
                        input: apiMessages,
                        reasoning: { effort: reasoningConfig.effort },
                        ...additionalParams
                    };
                    const response = await client.responses.create(requestOptions as OpenAI.Responses.ResponseCreateParamsNonStreaming, { signal });
                    return response.output_text;
                } else {
                    // Chat Completions API (default - more compatible)
                    const requestOptions = {
                        model,
                        messages: apiMessages,
                        temperature,
                        max_tokens: maxTokens,
                        ...additionalParams
                    };
                    const response = await client.chat.completions.create(requestOptions as OpenAI.Chat.ChatCompletionCreateParamsNonStreaming, { signal });
                    return response.choices[0].message.content ?? '';
                }
            }
        } catch (error: any) {
            if (error.name === 'AbortError' || signal?.aborted) throw error;
            throw new Error(`Custom API error: ${error.message}`);
        }
    }
    
    // Anthropic API call
    else if (provider === "anthropic") {
        try {
            // Using direct HTTP call to match Python implementation exactly
            const headers: Record<string, string> = {
                'Content-Type': 'application/json',
                'x-api-key': apiKey,
                'anthropic-version': '2023-06-01'
            };

            const effort = reasoningConfig?.effort && reasoningConfig.effort !== 'none'
                ? reasoningConfig.effort
                : null;
            if (effort && !isClaude5(model)) {
                headers['anthropic-beta'] = 'effort-2025-11-24';
            }

            // Handle message history properly for Anthropic
            let apiMessages = messages;

            // If additional_params contains message history, use it
            if ('messages' in additionalParams) {
                const historyMessages = { ...additionalParams }.messages;
                delete additionalParams.messages;
                apiMessages = historyMessages;
            }

            // Convert messages to Anthropic format (text content structure)
            const anthropicMessages = apiMessages.map(msg => ({
                role: msg.role === 'system' ? 'user' : msg.role, // Anthropic doesn't have system role in messages
                content: [{ type: "text", text: msg.content }]
            })).filter(msg => msg.role !== 'user' || msg.content[0].text.trim() !== ''); // Remove empty user messages

            // Create the message params
            const messageParams: Row = {
                model,
                max_tokens: maxTokens,
                messages: anthropicMessages
            };

            if (!omitsTemperature(model)) {
                messageParams.temperature = temperature;
            }

            // Add system prompt if provided (Anthropic uses separate system field)
            if (systemPrompt) {
                messageParams.system = systemPrompt;
            }

            // Add effort config if provided (Anthropic uses output_config.effort)
            if (effort) {
                messageParams.output_config = { effort };
            }

            // Add any additional parameters
            Object.assign(messageParams, additionalParams);

            // Call the API (use proxy if active for China users)
            const { baseUrl: anthropicProxy } = getProviderBaseUrl('anthropic');
            const anthropicApiUrl = anthropicProxy
                ? `${anthropicProxy}/v1/messages`
                : 'https://api.anthropic.com/v1/messages';
            // Anthropic rejects cross-origin browser requests without this header.
            // The proxy strips Origin, so it does not need it.
            if (!anthropicProxy) {
                headers['anthropic-dangerous-direct-browser-access'] = 'true';
            }
            const response = await axios.post(
                anthropicApiUrl,
                messageParams,
                { headers, ...(signal ? { signal } : {}) }
            );
            
            // Thinking-capable models can return thinking blocks before text.
            if (response.data.content && response.data.content.length > 0) {
                const contentBlock = response.data.content.find((block: Row) => block && typeof block.text === 'string');
                return contentBlock ? contentBlock.text : String(response.data.content);
            } else {
                return "No content returned from Anthropic API";
            }
        } catch (error: any) {
            if (error.name === 'AbortError' || error.name === 'CanceledError' || signal?.aborted) throw error;
            throw new Error(`Anthropic API error: ${error.message}`);
        }
    }
    
    // OpenRouter API call
    else if (provider === "openrouter") {
        try {
            const { baseUrl: openrouterProxy } = getProviderBaseUrl('openrouter');
            const url = openrouterProxy
                ? `${openrouterProxy}/chat/completions`
                : "https://openrouter.ai/api/v1/chat/completions";
            
            const headers = {
                "Authorization": `Bearer ${apiKey}`,
                "Content-Type": "application/json"
            };
            
            // Handle message history properly for OpenRouter
            let apiMessages = [...messages];
            
            // If additional_params contains message history, merge it properly
            if ('messages' in additionalParams) {
                // Use the full conversation history from additional_params instead
                const historyMessages = { ...additionalParams }.messages;
                delete additionalParams.messages;
                apiMessages = historyMessages;
                
                // Only add system prompt if it's not already in the history
                if (systemPrompt && !apiMessages.some(msg => msg.role === 'system')) {
                    apiMessages.unshift({ role: "system", content: systemPrompt });
                }
            }
            
            const data: Row = {
                model,
                messages: apiMessages,
                max_tokens: maxTokens,
                ...additionalParams
            };

            if (!omitsTemperature(model)) {
                data.temperature = temperature;
            }

            // Add reasoning config if provided (OpenRouter reasoning tokens feature)
            if (reasoningConfig && !(reasoningConfig.effort === 'none' && alwaysReasons(model))) {
                data.reasoning = {};
                if (reasoningConfig.effort !== undefined) {
                    data.reasoning.effort = reasoningConfig.effort;
                }
                if (reasoningConfig.max_tokens !== undefined) {
                    data.reasoning.max_tokens = reasoningConfig.max_tokens;
                }
                if (reasoningConfig.exclude !== undefined) {
                    data.reasoning.exclude = reasoningConfig.exclude;
                }
                if (reasoningConfig.enabled !== undefined) {
                    data.reasoning.enabled = reasoningConfig.enabled;
                }
            }

            const response = await axios.post(url, data, { headers, ...(signal ? { signal } : {}) });

            return response.data.choices[0].message.content;
        } catch (error: any) {
            if (error.name === 'AbortError' || error.name === 'CanceledError' || signal?.aborted) throw error;
            if (error.response) {
                throw new Error(`OpenRouter API error: ${error.response.status} - ${error.response.data?.error?.message || error.message}`);
            } else {
                throw new Error(`OpenRouter API error: ${error.message}`);
            }
        }
    }
    
    else {
        throw new Error(`Unsupported provider: ${provider}`);
    }
}

/**
 * Get the cheapest/fastest model for a provider from model_settings.json.
 * Uses provider_shortcuts.{provider}.cheap or .fast as the test model.
 *
 * @param {string} provider - One of "openai", "anthropic", "openrouter", or "custom"
 * @returns {string} The model name to use for testing
 */
function getTestModel(provider: string): string {
    const shortcuts = (modelSettings.provider_shortcuts as Record<string, Record<string, string>>)?.[provider];
    if (shortcuts) {
        // Prefer 'cheap' shortcut, fall back to 'fast', then 'default'
        return shortcuts.cheap || shortcuts.fast || shortcuts.default || '';
    }
    return '';
}

/**
 * Test an API key by sending a minimal request to the provider.
 * Uses the cheapest model from model_settings.json provider_shortcuts.
 *
 * @param {string} provider - One of "openai", "anthropic", "openrouter", or "custom"
 * @param {string} apiKey - The API key to test
 * @param {string} customBaseUrl - Base URL for custom provider (required if provider is "custom")
 * @param {string} customModel - Model to use for custom provider (required if provider is "custom")
 * @returns {Promise<{success: boolean, error?: string}>} Result of the test
 */
export async function testApiKey(provider: string, apiKey: string, customBaseUrl: string | null = null, customModel: string | null = null): Promise<{ success: boolean; error?: string; }> {
    if (!apiKey || !apiKey.trim()) {
        return { success: false, error: 'API key is required' };
    }

    try {
        // Determine the model and provider URL to use
        let model;
        let providerUrl;

        if (provider === 'custom') {
            if (!customBaseUrl) {
                return { success: false, error: 'Base URL is required for custom provider' };
            }
            if (!customModel) {
                return { success: false, error: 'Model is required for custom provider' };
            }
            model = customModel;
            providerUrl = customBaseUrl;
        } else {
            model = getTestModel(provider);
            if (!model) {
                return { success: false, error: `No test model configured for provider: ${provider}` };
            }
            providerUrl = provider;
        }

        const deepSeekV4 = isDeepSeekV4(providerUrl, model);

        // Send a minimal test request. Reasoning models need room to think, and
        // OpenAI's Responses API rejects very small output limits.
        await callLLM(
            "say 'a'",      // Simple prompt
            providerUrl,    // Provider or custom URL
            model,          // Model from settings or custom
            apiKey,         // API key to test
            0.0,            // Temperature (deterministic)
            256,
            null,           // No system prompt
            null,           // No additional params
            deepSeekV4 ? { effort: 'low' } : null
        );

        return { success: true };
    } catch (error: any) {
        return { success: false, error: error.message };
    }
}

const llmUtils = { callLLM, testApiKey };

export default llmUtils;
