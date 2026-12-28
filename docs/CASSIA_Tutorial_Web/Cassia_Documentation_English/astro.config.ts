import cloudflare from '@astrojs/cloudflare'
import { satteri } from '@astrojs/markdown-satteri'
import react from '@astrojs/react'
import tailwindcss from '@tailwindcss/vite'
import { defineConfig, envField } from 'astro/config'
import { codeBlocks, headingAnchors, scrollableTables } from './src/lib/markdown-plugins'

// Every documentation page is prerendered to a static file. Only the locale
// redirects and src/pages/api run in the Worker (they set `prerender = false`).
export default defineConfig({
  site: 'https://docs.cassia.bio',
  trailingSlash: 'ignore',
  build: { format: 'file' },
  session: false,
  prefetch: { prefetchAll: true, defaultStrategy: 'hover' },
  adapter: cloudflare({ imageService: 'compile' }),
  integrations: [react()],
  markdown: {
    syntaxHighlight: false,
    processor: satteri({
      // Straight quotes stay straight: readers copy parameter names and values.
      features: { smartPunctuation: false },
      hastPlugins: [headingAnchors, codeBlocks, scrollableTables],
    }),
  },
  vite: { plugins: [tailwindcss()] },
  env: {
    schema: {
      PUBLIC_SUPABASE_URL: envField.string({ context: 'client', access: 'public', url: true }),
      PUBLIC_SUPABASE_ANON_KEY: envField.string({ context: 'client', access: 'public' }),
      SUPABASE_SERVICE_ROLE_KEY: envField.string({ context: 'server', access: 'secret', optional: true }),
      ADMIN_PASSWORD: envField.string({ context: 'server', access: 'secret', optional: true }),
    },
  },
})
