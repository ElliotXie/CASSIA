import type { APIRoute } from 'astro'
import { negotiateLocale } from './i18n'

/** Sends a URL without a language prefix to the reader's language. */
export const redirectToLocale: APIRoute = ({ request, url }) => {
  const locale = negotiateLocale(request.headers.get('accept-language'))
  const path = url.pathname.replace(/\/+$/, '')
  return new Response(null, {
    status: 307,
    headers: { Location: `/${locale}${path}${url.search}`, Vary: 'Accept-Language', 'Cache-Control': 'private, no-store' },
  })
}
