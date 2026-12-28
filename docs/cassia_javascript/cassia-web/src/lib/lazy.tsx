import { lazy, Suspense, type ComponentProps, type ComponentType } from 'react'

/** A component that is downloaded the first time it is shown. */
// eslint-disable-next-line @typescript-eslint/no-explicit-any
export function lazyComponent<T extends ComponentType<any>>(load: () => Promise<T>) {
  const Component = lazy(async () => ({ default: await load() }))
  return function LazyComponent(props: ComponentProps<T>) {
    return <Suspense fallback={null}><Component {...props} /></Suspense>
  }
}
