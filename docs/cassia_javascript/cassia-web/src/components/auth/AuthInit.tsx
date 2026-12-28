import { useEffect } from 'react'
import { useAuthStore } from '@/lib/stores/auth-store'
import { cleanupOldStorage } from '@/lib/utils/storage-cleanup'

// Module state survives client-side navigation, so auth starts once per visit.
let started = false

export function AuthInit() {
  useEffect(() => {
    if (started) return
    started = true
    cleanupOldStorage()
    useAuthStore.getState().initialize()
  }, [])
  return null
}
