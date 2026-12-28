import { defineCollection } from 'astro:content'
import { glob } from 'astro/loaders'
import { z } from 'astro/zod'

// content/<locale>/<docs|vignette>/<r|python>/<slug>.md
const pages = defineCollection({
  loader: glob({ base: './content', pattern: '*/{docs,vignette}/{r,python}/*.md' }),
  schema: z.object({ title: z.string() }),
})

export const collections = { pages }
