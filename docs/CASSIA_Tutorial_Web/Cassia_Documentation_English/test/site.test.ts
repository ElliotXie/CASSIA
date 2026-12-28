import { markdownToHtml, type MarkdownToHtmlResult } from 'satteri'
import { describe, expect, it } from 'vitest'
import { checkAdminPassword } from '@/lib/admin-auth'
import { negotiateLocale } from '@/lib/i18n'
import { codeBlocks, headingAnchors, scrollableTables } from '@/lib/markdown-plugins'
import { listPages, pageHref, resolveLink, resolvePage, type PageRef } from '@/lib/pages'
import { markdownToText, search, type SearchItem } from '@/lib/search'

const ids = new Set([
  'en/docs/r/setup', 'en/docs/r/merging', 'en/docs/python/setup', 'en/docs/python/cli',
  'zh/docs/r/setup', 'zh/docs/python/cli', 'en/vignette/r/basic',
])
const page = (path: string): PageRef => {
  const [locale, section, lang, slug] = path.split('/')
  return { locale, section, lang, slug } as PageRef
}

describe('pages', () => {
  it('falls back to R first, then to English', () => {
    expect(resolvePage(page('zh/docs/r/setup'), ids)).toMatchObject({ id: 'zh/docs/r/setup', isFallback: false, isPythonFallback: false })
    expect(resolvePage(page('zh/docs/python/setup'), ids)).toMatchObject({ id: 'zh/docs/r/setup', isFallback: false, isPythonFallback: true })
    expect(resolvePage(page('zh/docs/r/merging'), ids)).toMatchObject({ id: 'en/docs/r/merging', isFallback: true, isPythonFallback: false })
    expect(resolvePage(page('zh/docs/python/merging'), ids)).toMatchObject({ id: 'en/docs/r/merging', isFallback: true, isPythonFallback: true })
    expect(resolvePage(page('en/docs/r/cli'), ids)).toBeUndefined()
  })

  it('lists every page once, without R pages that only exist for Python', () => {
    const urls = listPages(ids).map(pageHref)
    expect(new Set(urls).size).toBe(urls.length)
    expect(urls).toContain('/zh/vignette/python/basic')
    expect(urls).not.toContain('/en/docs/r/cli')
  })
})

describe('resolveLink', () => {
  const link = (href: string, from = 'zh/docs/python/setup') => resolveLink(href, page(from), ids)
  it.each([
    ['merging.md', '/zh/docs/python/merging'],
    ['merging.md#部分', '/zh/docs/python/merging#部分'],
    ['./cli', '/zh/docs/python/cli'],
    ['/docs/r/setup', '/zh/docs/r/setup'],
    ['/docs/setup', '/zh/docs/python/setup'],
    ['/en/docs/setup#a', '/zh/docs/python/setup#a'],
    ['#here', '#here'],
    ['https://example.org/docs/x', 'https://example.org/docs/x'],
    ['mailto:a@example.org', 'mailto:a@example.org'],
  ])('%s → %s', (href, expected) => expect(link(href)).toBe(expected))

  it('stops the build on a broken link', () => expect(() => link('missing.md')).toThrow('Broken link'))
})

describe('negotiateLocale', () => {
  it.each([
    [null, 'en'], ['', 'en'], ['zh-CN,zh;q=0.9,en;q=0.8', 'zh'], ['en-US,en;q=0.9,zh;q=0.8', 'en'],
    ['fr-FR,fr;q=0.9,zh;q=0.5,en;q=0.3', 'zh'], ['de', 'en'], ['zh;q=0,en', 'en'],
  ])('%s → %s', (header, expected) => expect(negotiateLocale(header)).toBe(expected))
})

describe('markdown', () => {
  const convert = (md: string) =>
    markdownToHtml(md, { hastPlugins: [headingAnchors, codeBlocks, scrollableTables] }) as MarkdownToHtmlResult
  const html = (md: string) => convert(md).html

  it('links headings to themselves, with unique ids', () => {
    expect(html('## A `b`\n\n## A `b`')).toBe(
      '<h2 id="a-b"><a class="anchor-link" href="#a-b">A <code>b</code></a></h2>\n<h2 id="a-b-1"><a class="anchor-link" href="#a-b-1">A <code>b</code></a></h2>\n',
    )
  })
  it('adds a label and a copy button to code', () => {
    const out = html('```r\nx <- 1\n```')
    expect(out).toContain('<div class="code-block"><pre><code class="language-r">x &#x3C;- 1\n</code></pre>'.replace('&#x3C;', '&lt;'))
    expect(out).toContain('<span class="code-language">R</span>')
    expect(out).toContain('class="copy-button"')
  })
  it('puts tables in a scroll box', () => {
    expect(html('|a|\n|-|\n|b|')).toMatch(/^<div class="table-scroll"><table>/)
  })
})

describe('search', () => {
  const item = (over: Partial<SearchItem>): SearchItem => ({ title: '', section: 'docs', lang: 'r', url: '', headings: [], text: '', ...over })
  const items = [
    item({ url: 'text', text: 'about fast mode' }),
    item({ url: 'title-py', title: 'Fast Mode', lang: 'python' }),
    item({ url: 'title-r', title: 'Fast Mode' }),
    item({ url: 'heading', headings: ['Fast mode'] }),
    item({ url: 'other', text: 'fast' }),
  ]
  it('ranks titles, headings, text and prefers the current language', () => {
    expect(search(items, ' fast  MODE ', 'python').map((r) => r.url)).toEqual(['title-py', 'title-r', 'heading', 'text'])
  })
  it('returns everything for an empty query', () => expect(search(items, '', 'r')).toHaveLength(5))
  it('keeps code but not markup', () => {
    expect(markdownToText('## Run\n```r\nrunCASSIA(x_y)\n```\nSee [this](a.md) **now**')).toBe('Run runCASSIA(x_y) See this now')
  })
})

describe('checkAdminPassword', () => {
  it('fails closed', async () => {
    expect(await checkAdminPassword('x', undefined)).toBe('unconfigured')
    expect(await checkAdminPassword('', '')).toBe('unconfigured')
    expect(await checkAdminPassword(null, 'secret')).toBe('unauthorized')
    expect(await checkAdminPassword('secret1', 'secret')).toBe('unauthorized')
    expect(await checkAdminPassword('secret', 'secret')).toBe('ok')
  })
})
