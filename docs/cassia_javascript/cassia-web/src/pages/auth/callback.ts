import { createServerClient, parseCookieHeader } from '@supabase/ssr'
import type { APIRoute } from 'astro'
import { PUBLIC_SUPABASE_ANON_KEY, PUBLIC_SUPABASE_URL } from 'astro:env/client'

export const prerender = false

/** Google sign-in and email confirmation links land here with a one-time code. */
export const GET: APIRoute = async ({ request, cookies, redirect, url }) => {
  const code = url.searchParams.get('code')
  if (!code) return redirect('/')

  const supabase = createServerClient(PUBLIC_SUPABASE_URL, PUBLIC_SUPABASE_ANON_KEY, {
    cookies: {
      getAll: () =>
        parseCookieHeader(request.headers.get('Cookie') ?? '').map(({ name, value }) => ({ name, value: value ?? '' })),
      setAll: (all: { name: any; value: any; options: any }[]) => all.forEach(({ name, value, options }) => cookies.set(name, value, options)),
    },
  })

  try {
    const { error } = await supabase.auth.exchangeCodeForSession(code)
    if (error) {
      console.error('Error exchanging code for session:', error)
      return redirect('/?error=auth_callback_error')
    }
    return redirect('/?confirmed=true')
  } catch (error) {
    console.error('Exception in auth callback:', error)
    return redirect('/?error=auth_callback_exception')
  }
}
