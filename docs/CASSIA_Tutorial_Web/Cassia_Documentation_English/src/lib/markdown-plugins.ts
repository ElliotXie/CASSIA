import type { Element, ElementContent } from 'hast'
import Slugger from 'github-slugger'
import type { HastPluginDefinition } from 'satteri'

/** Gives each heading an id and makes the heading a link to itself. */
export const headingAnchors = (): HastPluginDefinition => {
  const slugger = new Slugger()
  return {
    name: 'heading-anchors',
    element: {
      filter: ['h1', 'h2', 'h3', 'h4', 'h5', 'h6'],
      visit(node, ctx) {
        const id = slugger.slug(ctx.textContent(node))
        ctx.setProperty(node, 'id', id)
        ctx.setField(node, 'children', [
          {
            type: 'element',
            tagName: 'a',
            properties: { className: ['anchor-link'], href: `#${id}` },
            children: [...node.children],
          },
        ])
      },
    },
  }
}

const LANGUAGE_LABELS: Record<string, string> = { r: 'R', python: 'Python' }

/** Wraps fenced code in a box with a language label and a copy button. */
export const codeBlocks: HastPluginDefinition = {
  name: 'code-blocks',
  element: {
    filter: ['pre'],
    visit(node, ctx) {
      const code = node.children.find((c): c is Element => c.type === 'element' && c.tagName === 'code')
      const className = code?.properties.className
      const language = Array.isArray(className)
        ? className.map(String).find((c) => c.startsWith('language-'))?.slice('language-'.length)
        : undefined

      const extras: ElementContent[] = [
        {
          type: 'element',
          tagName: 'button',
          properties: { type: 'button', className: ['copy-button'], ariaLabel: 'Copy code' },
          children: [],
        },
      ]
      if (language) {
        extras.unshift({
          type: 'element',
          tagName: 'span',
          properties: { className: ['code-language'] },
          children: [{ type: 'text', value: LANGUAGE_LABELS[language.toLowerCase()] ?? language }],
        })
      }
      ctx.wrapNode(node, {
        type: 'element',
        tagName: 'div',
        properties: { className: ['code-block'] },
        children: extras,
      })
    },
  },
}

/** Wide tables scroll inside their own box instead of widening the page. */
export const scrollableTables: HastPluginDefinition = {
  name: 'scrollable-tables',
  element: {
    filter: ['table'],
    visit(node, ctx) {
      ctx.wrapNode(node, {
        type: 'element',
        tagName: 'div',
        properties: { className: ['table-scroll'] },
        children: [],
      })
    },
  },
}
