import type { Lang, Section } from './pages'

export interface SearchItem {
  title: string
  section: Section
  lang: Lang
  url: string
  headings: string[]
  text: string
}

export interface SearchResult extends SearchItem {
  snippet: string
}

/** Plain text of a Markdown file, for searching. */
export function markdownToText(body: string): string {
  return body
    .replace(/^\s*```.*$/gm, '') // fences, but keep the code: people search for function names
    .replace(/!\[[^\]]*\]\([^)]*\)/g, '')
    .replace(/\[([^\]]+)\]\([^)]+\)/g, '$1')
    .replace(/^#{1,6}\s/gm, '')
    .replace(/[*`|]/g, ' ')
    .replace(/-{3,}/g, ' ')
    .replace(/\s+/g, ' ')
    .trim()
}

const SNIPPET_LENGTH = 90

function makeSnippet(text: string, term: string): string {
  const at = term ? text.toLowerCase().indexOf(term) : -1
  const start = at > 30 ? at - 30 : 0
  const end = start + SNIPPET_LENGTH
  return (start > 0 ? '…' : '') + text.slice(start, end) + (end < text.length ? '…' : '')
}

/**
 * Pages that contain every word of the query. Titles count most, then
 * headings, then text; ties go to the programming language being read.
 */
export function search(items: SearchItem[], query: string, lang: Lang): SearchResult[] {
  const terms = query.toLowerCase().split(/\s+/).filter(Boolean)
  const scored: { item: SearchItem; score: number }[] = []
  for (const item of items) {
    const title = item.title.toLowerCase()
    const headings = item.headings.join('\n').toLowerCase()
    const text = item.text.toLowerCase()
    let score = item.lang === lang ? 1 : 0
    const matches = terms.every((term) => {
      if (title.includes(term)) score += 20
      else if (headings.includes(term)) score += 6
      else if (text.includes(term)) score += 2
      else return false
      return true
    })
    if (matches) scored.push({ item, score })
  }
  return scored
    .sort((a, b) => b.score - a.score)
    .map(({ item }) => ({ ...item, snippet: makeSnippet(item.text, terms[0] ?? '') }))
}
