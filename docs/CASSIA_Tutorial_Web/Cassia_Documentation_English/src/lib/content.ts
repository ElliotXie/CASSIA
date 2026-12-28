import type { ImageMetadata } from 'astro'
import { getImage } from 'astro:assets'
import { getCollection } from 'astro:content'
import { resolveLink, type PageRef } from './pages'

export async function loadEntries() {
  const entries = await getCollection('pages')
  return new Map(entries.map((entry) => [entry.id, entry]))
}

const images = import.meta.glob<ImageMetadata>('../assets/images/*.{webp,png}', { eager: true, import: 'default' })

/** Width of the article column in CSS pixels. */
const COLUMN_WIDTH = 768

/** `![alt|width=480](/images/x.webp)` → an optimized, responsive <img>. */
async function renderImage(src: string, altText: string): Promise<string> {
  const image = images[`../assets${src}`]
  if (!image) throw new Error(`Image not found: ${src}`)
  const [alt = '', size = ''] = altText.split('|')
  const [, amount, unit] = /width=(\d+)(%?)/.exec(size) ?? []
  const wanted = amount ? (unit ? (COLUMN_WIDTH * Number(amount)) / 100 : Number(amount)) : COLUMN_WIDTH
  const width = Math.min(Math.round(wanted), image.width)
  const widths = [...new Set([width, Math.min(width * 2, image.width)])]
  const result = await getImage({ src: image, format: 'webp', quality: 85, width, widths })
  const height = Math.round((width * image.height) / image.width)
  return `<img src="${result.src}" srcset="${result.srcSet.attribute}" sizes="(min-width: ${width}px) ${width}px, 100vw" width="${width}" height="${height}" alt="${alt}" loading="lazy" decoding="async">`
}

/** Final touches on rendered Markdown that depend on the page it is shown on. */
export async function finishHtml(html: string, page: PageRef, ids: ReadonlySet<string>): Promise<string> {
  const linked = html.replace(/(<a [^>]*?href=")([^"]*)"/g, (_, start: string, href: string) => {
    return `${start}${resolveLink(href, page, ids)}"`
  })

  const parts: Promise<string>[] = []
  let last = 0
  for (const match of linked.matchAll(/<img [^>]*>/g)) {
    const src = /\ssrc="([^"]*)"/.exec(match[0])?.[1] ?? ''
    const alt = /\salt="([^"]*)"/.exec(match[0])?.[1] ?? ''
    parts.push(Promise.resolve(linked.slice(last, match.index)), renderImage(src, alt))
    last = match.index + match[0].length
  }
  return (await Promise.all(parts)).join('') + linked.slice(last)
}
