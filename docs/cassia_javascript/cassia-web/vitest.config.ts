import { fileURLToPath } from 'node:url'
import { defineConfig } from 'vitest/config'

const path = (file: string) => fileURLToPath(new URL(file, import.meta.url))

export default defineConfig({
  resolve: {
    alias: {
      '@': path('./src'),
      'astro:env/server': path('./test/env.ts'),
      'astro:env/client': path('./test/env.ts'),
    },
  },
})
