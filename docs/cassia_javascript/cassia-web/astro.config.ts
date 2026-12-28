import cloudflare from '@astrojs/cloudflare'
import react from '@astrojs/react'
import tailwindcss from '@tailwindcss/vite'
import { defineConfig, envField } from 'astro/config'

// Pages are prerendered to static files. Only src/pages/api and
// src/pages/auth run in the Worker (they set `prerender = false`).
export default defineConfig({
  site: 'https://www.cassia.bio',
  trailingSlash: 'ignore',
  build: { format: 'file' },
  session: false,
  adapter: cloudflare({ imageService: 'passthrough' }),
  integrations: [react()],
  vite: { plugins: [tailwindcss()] },
  env: {
    schema: {
      // Required on purpose: without them the build stops, instead of
      // shipping a site where sign-in silently fails.
      PUBLIC_SUPABASE_URL: envField.string({ context: 'client', access: 'public', url: true }),
      PUBLIC_SUPABASE_ANON_KEY: envField.string({ context: 'client', access: 'public' }),
      SUPABASE_SERVICE_ROLE_KEY: envField.string({ context: 'server', access: 'secret', optional: true }),
      ALLOWED_PROXY_HOSTS: envField.string({ context: 'server', access: 'secret', optional: true }),
    },
  },
})
