import { defineConfig } from 'cf/config'

export default defineConfig({
  worker: {
    name: 'cassia-web',
    compatibilityDate: '2026-09-23',
    // cassia.bio redirects here through a redirect rule in the Cloudflare zone.
    domains: ['www.cassia.bio'],
    workersDev: true,
  },
})
