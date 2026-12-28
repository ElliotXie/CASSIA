import type { APIRoute } from 'astro';

/**
 * Health check endpoint for CASSIA Free API service
 * Used by R/Python packages to verify server availability
 */
export const prerender = false;

// Set to false to resume the free API service
const PAUSED: boolean = true;

export const GET: APIRoute = async () => {
    if (PAUSED) return Response.json({
        status: 'paused',
        message: 'Free API service is temporarily paused',
    }, { status: 503 });

    return Response.json({
        status: 'ok',
        service: 'cassia-free-api',
        version: '1.0.0',
        timestamp: new Date().toISOString(),
        limits: {
            max_free_clusters: 2,
            supported_providers: ['google', 'together', 'openrouter']
        }
    });
}
