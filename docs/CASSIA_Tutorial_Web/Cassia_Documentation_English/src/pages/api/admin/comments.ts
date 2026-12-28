import type { APIRoute } from 'astro'
import { PUBLIC_SUPABASE_URL } from 'astro:env/client'
import { ADMIN_PASSWORD, SUPABASE_SERVICE_ROLE_KEY } from 'astro:env/server'
import { createClient, type SupabaseClient } from '@supabase/supabase-js'
import { checkAdminPassword } from '@/lib/admin-auth'

export const prerender = false

const STATUSES = ['approved', 'rejected', 'pending']

const fail = (error: string, status: number) => Response.json({ error }, { status })

/** Runs an action for the admin only, with a client that bypasses row-level security. */
const adminRoute =
  (failure: string, action: (db: SupabaseClient, request: Request, url: URL) => Promise<Response>): APIRoute =>
  async ({ request, url }) => {
    const auth = await checkAdminPassword(request.headers.get('x-admin-password'), ADMIN_PASSWORD)
    if (auth === 'unconfigured') return fail('Admin authentication is not configured', 503)
    if (auth === 'unauthorized') return fail('Unauthorized', 401)
    try {
      if (!SUPABASE_SERVICE_ROLE_KEY) throw new Error('SUPABASE_SERVICE_ROLE_KEY is not set')
      return await action(createClient(PUBLIC_SUPABASE_URL, SUPABASE_SERVICE_ROLE_KEY), request, url)
    } catch (error) {
      console.error(`${failure}:`, error)
      return fail(failure, 500)
    }
  }

// All comments, optionally only those with ?status=pending|approved|rejected
export const GET = adminRoute('Failed to fetch comments', async (db, _request, url) => {
  const status = url.searchParams.get('status')
  let query = db.from('comments').select('*').order('created_at', { ascending: false })
  if (status) query = query.eq('status', status)
  const { data, error } = await query
  if (error) throw error
  return Response.json({ comments: data })
})

// Approve or reject a comment
export const PATCH = adminRoute('Failed to update comment', async (db, request) => {
  const { id, status, admin_notes } = await request.json()
  if (!id || !status) return fail('Missing id or status', 400)
  if (!STATUSES.includes(status)) return fail('Invalid status', 400)
  const { data, error } = await db.from('comments').update({ status, admin_notes }).eq('id', id).select().single()
  if (error) throw error
  return Response.json({ comment: data })
})

export const DELETE = adminRoute('Failed to delete comment', async (db, _request, url) => {
  const id = url.searchParams.get('id')
  if (!id) return fail('Missing comment id', 400)
  const { error } = await db.from('comments').delete().eq('id', id)
  if (error) throw error
  return Response.json({ success: true })
})
