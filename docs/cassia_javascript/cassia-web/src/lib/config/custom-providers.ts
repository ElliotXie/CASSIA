/**
 * Custom provider presets for third-party OpenAI-compatible API endpoints.
 * Shared across ApiKeyInput, AgentModelSelector, and page.tsx.
 *
 * These contain API base URLs and provider-specific model lists,
 * NOT managed by model_settings.json (which handles standard providers only).
 */

export const CUSTOM_PROVIDER_PRESETS = {
  deepseek: {
    name: 'DeepSeek',
    baseUrl: 'https://api.deepseek.com',
    // deepseek-flash is DeepSeek's own name for the current Flash release (V4.1-Flash-1214).
    models: ['deepseek-flash', 'deepseek-v4-pro'],
    helpUrl: 'https://platform.deepseek.com/api_keys'
  },
  qwen: {
    name: 'Qwen (Alibaba)',
    baseUrl: 'https://dashscope-intl.aliyuncs.com/compatible-mode/v1',
    models: ['qwen4-max', 'qwen-plus', 'qwen-turbo'],
    helpUrl: 'https://dashscope.console.aliyun.com/apiKey'
  },
  kimi: {
    name: 'Kimi (Moonshot)',
    baseUrl: 'https://api.moonshot.cn/v1',
    models: ['kimi-k3.1-pro', 'kimi-k3.2-flash'],
    helpUrl: 'https://platform.moonshot.cn/console/api-keys'
  },
  siliconflow: {
    name: 'SiliconFlow',
    baseUrl: 'https://api.siliconflow.cn/v1',
    models: ['deepseek-ai/DeepSeek-V4.1-Flash', 'deepseek-ai/DeepSeek-V4-Pro'],
    helpUrl: 'https://cloud.siliconflow.cn/account/ak'
  },
  minimax: {
    name: 'MiniMax',
    baseUrl: 'https://api.minimax.io/v1',
    models: ['MiniMax-M4', 'MiniMax-M3.1-Flash'],
    helpUrl: 'https://platform.minimaxi.com/user-center/basic-information/interface-key'
  },
  zhipuai: {
    name: 'Zhipu AI',
    baseUrl: 'https://open.bigmodel.cn/api/paas/v4',
    models: ['glm-5.4', 'glm-5.3-flash'],
    helpUrl: 'https://open.bigmodel.cn/usercenter/apikeys'
  },
  manual: {
    name: 'Manual Entry',
    baseUrl: '',
    models: [],
    helpUrl: '#'
  }
} as const;

export type CustomPresetKey = keyof typeof CUSTOM_PROVIDER_PRESETS;
