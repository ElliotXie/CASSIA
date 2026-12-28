import type { APIRoute } from 'astro'
import { render } from 'astro:content'
import { loadEntries } from '@/lib/content'
import { localeParams } from '@/lib/i18n'
import { listPages, pageHref } from '@/lib/pages'
import { markdownToText, type SearchItem } from '@/lib/search'

export const getStaticPaths = localeParams

export const GET: APIRoute = async ({ params }) => {
  const entries = await loadEntries()
  const pages = listPages(new Set(entries.keys())).filter((p) => p.locale === params.locale && !p.isPythonFallback)
  const items = await Promise.all(
    pages.map(async (page): Promise<SearchItem> => {
      const entry = entries.get(page.id)!
      const { headings } = await render(entry)
      return {
        title: entry.data.title,
        section: page.section,
        lang: page.lang,
        url: pageHref(page),
        headings: headings.map((h) => h.text),
        text: markdownToText(entry.body ?? ''),
      }
    }),
  )
  return Response.json(items)
}
