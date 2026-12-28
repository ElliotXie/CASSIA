import en from '@/i18n/en.json'
import zh from '@/i18n/zh.json'

export const LOCALES = ['en', 'zh'] as const
export type Locale = (typeof LOCALES)[number]
export type Messages = typeof en

const MESSAGES: Record<Locale, Messages> = { en, zh }

export const getMessages = (locale: Locale) => MESSAGES[locale]

export const localeParams = () => LOCALES.map((locale) => ({ params: { locale } }))

/** Picks the best supported language from an Accept-Language header. */
export function negotiateLocale(acceptLanguage: string | null): Locale {
  const wanted = (acceptLanguage ?? '')
    .split(',')
    .map((part) => {
      const [tag = '', ...params] = part.trim().split(';')
      const q = params.map((p) => /^\s*q=([\d.]+)/.exec(p)?.[1]).find(Boolean)
      return { language: tag.toLowerCase().split('-')[0], q: q ? Number(q) : 1 }
    })
    .filter(({ q }) => q > 0)
    .sort((a, b) => b.q - a.q)
  for (const { language } of wanted) {
    const match = LOCALES.find((l) => l === language)
    if (match) return match
  }
  return 'en'
}
