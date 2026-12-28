import { defineConfig } from 'cf/config'

export default defineConfig({
  worker: {
    name: 'cassia-docs',
    compatibilityDate: '2026-09-23',
    domains: ['docs.cassia.bio'],
    workersDev: true,
  },
})
