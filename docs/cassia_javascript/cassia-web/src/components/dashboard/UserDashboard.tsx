import { useAuthStore } from '@/lib/stores/auth-store'
import { ApiKeyManager } from './ApiKeyManager'

interface UserDashboardProps {
  onNavigate?: (path: string) => void
}

export function UserDashboard({ onNavigate }: UserDashboardProps) {
  const { user, profile } = useAuthStore()

  if (!user) {
    return (
      <div className="p-6 text-center">
        <p className="font-semibold">Sign in to see your dashboard</p>
        <p className="text-dim">Your API keys and settings will appear here.</p>
      </div>
    )
  }

  return (
    <div className="space-y-6">
      <p>
        Signed in as <b>{profile?.full_name || user.email}</b>, member since {new Date(user.created_at).toLocaleDateString()}.
      </p>

      {/* API Key Management */}
      <ApiKeyManager />
    </div>
  )
}
