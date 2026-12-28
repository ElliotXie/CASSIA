import type { ReactNode } from 'react'

/** Page frame shared by every analysis tool: title, one-line description, content. */
export function ToolPage({ title, description, action, children }: {
  title: string
  description: string
  action?: ReactNode
  children: ReactNode
}) {
  return (
    <main className="mx-auto max-w-[1160px] px-[max(20px,3vw)] py-10 md:py-14">
      <div className="mb-10 flex flex-wrap items-end justify-between gap-4 border-b-2 border-ink pb-7">
        <div>
          <h1 className="text-4xl font-medium md:text-5xl">{title}</h1>
          <p className="mt-3 max-w-2xl text-lg text-dim">{description}</p>
        </div>
        {action}
      </div>
      {children}
    </main>
  )
}
