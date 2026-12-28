import type { Locale } from './i18n'
import { LOCALES } from './i18n'

export const SECTIONS = ['docs', 'vignette'] as const
export type Section = (typeof SECTIONS)[number]

export const LANGS = ['r', 'python'] as const
export type Lang = (typeof LANGS)[number]

export interface PageRef {
  locale: Locale
  section: Section
  lang: Lang
  slug: string
}

export interface ResolvedPage extends PageRef {
  /** Content id of the Markdown file that is shown. */
  id: string
  /** The page has no translation, so the English text is shown. */
  isFallback: boolean
  /** The page has no Python version, so the R version is shown. */
  isPythonFallback: boolean
}

export const pageHref = ({ locale, section, lang, slug }: PageRef) => `/${locale}/${section}/${lang}/${slug}`

const idOf = (page: PageRef) => pageHref(page).slice(1)

/**
 * Finds the Markdown file for a page. Order: the page itself, its R version in
 * the same language, the English page, the English R version.
 */
export function resolvePage(page: PageRef, ids: ReadonlySet<string>): ResolvedPage | undefined {
  for (const locale of new Set<Locale>([page.locale, 'en'])) {
    for (const lang of new Set<Lang>([page.lang, 'r'])) {
      const id = idOf({ ...page, locale, lang })
      if (ids.has(id)) {
        return { ...page, id, isFallback: locale !== page.locale, isPythonFallback: lang !== page.lang }
      }
    }
  }
}

/** Every page of the site, including those shown through a fallback. */
export function listPages(ids: ReadonlySet<string>): ResolvedPage[] {
  const slugs = new Map<Section, Set<string>>(SECTIONS.map((s) => [s, new Set()]))
  for (const id of ids) {
    const [, section, , slug] = id.split('/')
    slugs.get(section as Section)?.add(slug!)
  }
  return LOCALES.flatMap((locale) =>
    SECTIONS.flatMap((section) =>
      LANGS.flatMap((lang) =>
        [...slugs.get(section)!]
          .map((slug) => resolvePage({ locale, section, lang, slug }, ids))
          .filter((page) => page !== undefined),
      ),
    ),
  )
}

/**
 * Turns the link styles used in the Markdown files (`other-page.md`,
 * `/docs/r/page`, `/zh/docs/page`) into the final URL, in the reader's
 * language. Returns other links unchanged.
 */
export function resolveLink(href: string, from: PageRef, ids: ReadonlySet<string>): string {
  if (/^([a-z]+:|\/\/|#)/i.test(href)) return href
  const [path = '', hash] = href.split('#', 2)
  const parts = path.replace(/\.md$/, '').split('/').filter((p) => p && p !== '.')

  let target: PageRef
  if (path.startsWith('/')) {
    if (LOCALES.some((l) => l === parts[0])) parts.shift()
    const section = SECTIONS.find((s) => s === parts[0])
    if (!section) return href
    const lang = LANGS.find((l) => l === parts[1])
    target = { locale: from.locale, section, lang: lang ?? from.lang, slug: parts.at(-1)! }
  } else {
    if (parts.length !== 1) return href
    target = { ...from, slug: parts[0]! }
  }

  if (!resolvePage(target, ids)) {
    throw new Error(`Broken link "${href}" in ${pageHref(from)}`)
  }
  return pageHref(target) + (hash ? `#${hash}` : '')
}
