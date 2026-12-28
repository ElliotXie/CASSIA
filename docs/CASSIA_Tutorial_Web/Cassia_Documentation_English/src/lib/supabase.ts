import { PUBLIC_SUPABASE_ANON_KEY, PUBLIC_SUPABASE_URL } from 'astro:env/client'
import { createClient } from '@supabase/supabase-js'

export const supabase = createClient(PUBLIC_SUPABASE_URL, PUBLIC_SUPABASE_ANON_KEY)

// Types for our comments table
export type CommentCategory = 'feature_request' | 'bug_report'
export type CommentStatus = 'pending' | 'approved' | 'rejected'

export interface Comment {
  id: string
  created_at: string
  category: CommentCategory
  name: string | null
  email: string | null
  title: string
  content: string
  status: CommentStatus
  admin_notes: string | null
}

export interface NewComment {
  category: CommentCategory
  name?: string
  email?: string
  title: string
  content: string
}
