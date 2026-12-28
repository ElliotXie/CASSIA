import type { APIRoute } from 'astro';
import { ALLOWED_PROXY_HOSTS } from 'astro:env/server';

export const prerender = false;

const DEFAULT_ALLOWED_PROXY_HOSTS = new Set<string>([
    'api.openai.com',
    'api.anthropic.com',
    'openrouter.ai',
    'api.deepseek.com',
    'generativelanguage.googleapis.com',
    'api.together.xyz',
    'api.groq.com',
    'api.mistral.ai',
    'api.fireworks.ai',
    'api.x.ai',
    'api.siliconflow.cn',
    'api.siliconflow.com',
    'dashscope.aliyuncs.com',
    'dashscope-intl.aliyuncs.com',
    'api.moonshot.cn',
    'api.moonshot.ai',
    'api.minimax.io',
    'open.bigmodel.cn',
    'api.z.ai',
]);

function getAllowedProxyHosts(): Set<string> {
    const hosts = new Set(DEFAULT_ALLOWED_PROXY_HOSTS);
    const extra = ALLOWED_PROXY_HOSTS || '';
    for (const raw of extra.split(',')) {
        const h = raw.trim().toLowerCase();
        if (h) hosts.add(h);
    }
    return hosts;
}

function isDisallowedHost(hostname: string): boolean {
    const h = hostname.toLowerCase().replace(/^\[|\]$/g, '');
    if (
        h === 'localhost' ||
        h === '0.0.0.0' ||
        h === '::1' ||
        h === '::' ||
        h.endsWith('.local') ||
        h.endsWith('.internal') ||
        h.endsWith('.localhost')
    ) {
        return true;
    }
    // Block IPv4 loopback, private, link-local, CGNAT, and metadata ranges
    const ipv4 = /^(\d{1,3})\.(\d{1,3})\.(\d{1,3})\.(\d{1,3})$/.exec(h);
    if (ipv4) {
        const [a, b] = [Number(ipv4[1]), Number(ipv4[2])];
        if (
            a === 0 ||
            a === 10 ||
            a === 127 ||
            (a === 169 && b === 254) ||
            (a === 172 && b >= 16 && b <= 31) ||
            (a === 192 && b === 168) ||
            (a === 100 && b >= 64 && b <= 127)
        ) {
            return true;
        }
    }
    // Block IPv6 private / link-local / loopback literals
    if (h.includes(':')) {
        if (h.startsWith('fc') || h.startsWith('fd') || h.startsWith('fe80') || h === '::1') {
            return true;
        }
    }
    return false;
}

function buildValidatedChatCompletionsUrl(rawBaseUrl: string): string {
    const parsed = new URL(rawBaseUrl);
    if (parsed.protocol !== 'https:') {
        throw new Error('Only HTTPS baseUrl endpoints are permitted');
    }
    if (parsed.username || parsed.password || parsed.search || parsed.hash) {
        throw new Error('baseUrl must not include credentials, query strings, or fragments');
    }
    const hostname = parsed.hostname.toLowerCase();
    if (isDisallowedHost(hostname)) {
        throw new Error('Target host is not permitted');
    }
    if (!getAllowedProxyHosts().has(hostname)) {
        throw new Error(`Host "${hostname}" is not in the proxy allowlist`);
    }

    const cleanPath = parsed.pathname.replace(/\/+$/, '');
    const isDeepSeek = hostname === 'api.deepseek.com';
    // Most endpoints end in /v1; Zhipu's ends in /v4.
    const targetPath = /\/v\d+$/.test(cleanPath) || isDeepSeek
        ? `${cleanPath}/chat/completions`
        : `${cleanPath}/v1/chat/completions`;

    return `${parsed.origin}${targetPath}`;
}

/**
 * Proxy API route for allowlisted OpenAI-compatible HTTPS endpoints.
 * Bypasses browser CORS restrictions while blocking SSRF to internal/arbitrary hosts.
 */
export const POST: APIRoute = async ({ request }) => {
    try {
        const body = await request.json();
        const { baseUrl, apiKey, ...openaiRequest } = body;

        if (!baseUrl || !apiKey) {
            return Response.json(
                { error: 'baseUrl and apiKey are required' },
                { status: 400 }
            );
        }

        let url: string;
        try {
            url = buildValidatedChatCompletionsUrl(String(baseUrl));
        } catch (validationError) {
            return Response.json(
                { error: validationError instanceof Error ? validationError.message : 'Invalid baseUrl' },
                { status: 400 }
            );
        }

        console.log(`[Proxy] Forwarding request to: ${url}`);

        const response = await fetch(url, {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
                'Authorization': `Bearer ${apiKey}`,
            },
            body: JSON.stringify(openaiRequest),
            // Workers do not support redirect: 'error'. Never follow one: it could
            // carry the key to a host that is not on the allowlist.
            redirect: 'manual',
        });

        if (response.status >= 300 && response.status < 400) {
            return Response.json({ error: 'Upstream redirected the request' }, { status: 502 });
        }

        if (!response.ok) {
            const errorText = await response.text();
            console.error(`[Proxy] Error from upstream: ${response.status} - ${errorText}`);
            return Response.json(
                { error: `Upstream error: ${response.status}`, details: errorText },
                { status: response.status }
            );
        }

        const data = await response.json();
        return Response.json(data);

    } catch (error) {
        console.error('[Proxy] Error:', error);
        return Response.json(
            { error: error instanceof Error ? error.message : 'Proxy request failed' },
            { status: 500 }
        );
    }
};
