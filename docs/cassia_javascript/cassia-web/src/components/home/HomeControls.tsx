import { lazyComponent } from '@/lib/lazy'
import { Button } from '@/components/ui/button'
import { Key, CheckCircle, XCircle, Loader2, Eye, EyeOff, ChevronDown, ExternalLink } from 'lucide-react'
import { useEffect, useRef, useState } from 'react'
import { useApiKeyStore } from '@/lib/stores/api-key-store-simple'
import { useAuthStore } from '@/lib/stores/auth-store'
import { LoadApiKeysButton } from '@/components/LoadApiKeysButton'
import { loadModelSettings, getCachedSettings, type ModelSettings } from '@/lib/utils/model-settings'
import { EmailConfirmationHandler } from '@/components/EmailConfirmationHandler'
import { AuthButton } from '@/components/auth/AuthButton'
import { Dialog, DialogContent, DialogDescription, DialogHeader, DialogTitle } from '@/components/ui/dialog'
import { DEFAULT_MODELS } from '@/lib/config/model-data'

// Lazy-load components that are only shown after user interaction
const ContactDialog = lazyComponent(() => import('@/components/ContactDialog').then(mod => mod.ContactDialog))
const FeedbackSection = lazyComponent(() => import('@/components/FeedbackSection').then(mod => mod.FeedbackSection))
const UserDashboard = lazyComponent(() => import('@/components/dashboard/UserDashboard').then(mod => mod.UserDashboard))

import { CUSTOM_PROVIDER_PRESETS, type CustomPresetKey } from '@/lib/config/custom-providers'

export function HomeControls() {
  const [showApiKeyModal, setShowApiKeyModal] = useState(false)
  const [showContactModal, setShowContactModal] = useState(false)
  const [showDashboard, setShowDashboard] = useState(false)
  const [showFeedback, setShowFeedback] = useState(false)
  const { provider, model, setApiKey, setProvider, setModel, setCustomBaseUrl, getCustomBaseUrl, getApiKey, getCustomApiKey, selectedCustomPreset, setSelectedCustomPreset } = useApiKeyStore()
  const customBaseUrl = getCustomBaseUrl()
  const { isAuthenticated } = useAuthStore()
  const [tempApiKey, setTempApiKey] = useState(getApiKey(provider) || '')
  const [tempProvider, setTempProvider] = useState(provider)
  const [tempModel, setTempModel] = useState(model)
  const [isTestingApi, setIsTestingApi] = useState(false)
  const [testResult, setTestResult] = useState<'success' | 'error' | null>(null)
  const [testMessage, setTestMessage] = useState('')
  const [showApiKey, setShowApiKey] = useState(false)
  const [isSaving, setIsSaving] = useState(false)
  const [saveSuccess, setSaveSuccess] = useState(false)
  // Custom provider state - showPresetDropdown for UI, selectedCustomPreset from store
  const [showPresetDropdown, setShowPresetDropdown] = useState(false)
  const [tempCustomBaseUrl, setTempCustomBaseUrl] = useState(customBaseUrl || CUSTOM_PROVIDER_PRESETS.deepseek.baseUrl)

  // Lazy-loaded model settings
  const [modelSettings, setModelSettings] = useState<ModelSettings | null>(getCachedSettings())

  // Preload model settings on mount
  useEffect(() => {
    loadModelSettings().then(setModelSettings).catch(console.error)
  }, [])

  // The key lives in localStorage, so the server cannot know it. Show it only
  // after mounting, otherwise the first client render differs from the HTML.
  const [mounted, setMounted] = useState(false)
  useEffect(() => setMounted(true), [])

  // Get current API key
  const apiKey = getApiKey(provider) || ''

  // Default models for each provider from model_settings.json (with fallback)
  const getDefaultModel = (providerName: string) => {
    if (modelSettings) {
      const providerData = modelSettings.providers[providerName]
      return providerData?.default_model || modelSettings.providers.openrouter?.default_model || DEFAULT_MODELS[providerName] || ''
    }
    return DEFAULT_MODELS[providerName] || DEFAULT_MODELS.openrouter
  }

  // Swap in the key saved for another provider, but keep one the user just typed
  const showStoredKey = (storedKey: string) => {
    const current = tempProvider === 'custom' ? getCustomApiKey(selectedCustomPreset) : getApiKey(tempProvider)
    if (tempApiKey === (current || '')) setTempApiKey(storedKey || '')
  }

  const recommendedModel = tempProvider === 'custom'
    ? CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].models[0]
    : getDefaultModel(tempProvider)

  // Update model when provider changes
  const handleProviderChange = (newProvider: string) => {
    showStoredKey(getApiKey(newProvider as typeof provider))
    setTempProvider(newProvider as typeof provider)
    setTestResult(null)
    setTestMessage('')

    if (newProvider === 'custom') {
      const currentPreset = CUSTOM_PROVIDER_PRESETS[selectedCustomPreset]
      setTempCustomBaseUrl(currentPreset.baseUrl)
      setTempModel(currentPreset.models[0] || '')
    } else {
      setTempModel(getDefaultModel(newProvider))
    }
  }

  // Test API key function
  const testApiKey = async () => {
    if (!tempApiKey.trim()) {
      setTestResult('error')
      setTestMessage('Please enter an API key')
      return
    }

    setIsTestingApi(true)
    setTestResult(null)
    setTestMessage('')

    try {
      // Handle custom provider using the imported testApiKeyFn
      if (tempProvider === 'custom') {
        if (!tempCustomBaseUrl) {
          setTestResult('error')
          setTestMessage('Base URL is required for custom provider')
          setIsTestingApi(false)
          return
        }

        // Get test model from the selected preset
        const preset = CUSTOM_PROVIDER_PRESETS[selectedCustomPreset]
        const testModel = tempModel || preset?.models?.[0]
        if (!testModel) {
          setTestResult('error')
          setTestMessage('Model is required for custom provider testing')
          setIsTestingApi(false)
          return
        }

        const { testApiKey: testApiKeyFn } = await import('@/lib/cassia/llm_utils')
        const result = await testApiKeyFn('custom', tempApiKey, tempCustomBaseUrl, testModel)

        if (result.success) {
          setTestResult('success')
          setTestMessage('API key is valid and working!')
        } else {
          setTestResult('error')
          setTestMessage(`API test failed: ${result.error}`)
        }
        setIsTestingApi(false)
        return
      }

      // Use testApiKeyFn which routes through proxy automatically for China users
      const { testApiKey: testApiKeyFn } = await import('@/lib/cassia/llm_utils')
      const result = await testApiKeyFn(tempProvider, tempApiKey, null, tempModel)

      if (result.success) {
        setTestResult('success')
        setTestMessage('API key is valid and working!')
      } else {
        setTestResult('error')
        setTestMessage(`API test failed: ${result.error || 'Unknown error'}`)
      }
    } catch (error: any) {
      setTestResult('error')
      setTestMessage(`Connection failed: ${error.message}`)
    } finally {
      setIsTestingApi(false)
    }
  }

  const handleSaveApiKey = async () => {
    setIsSaving(true)
    try {
      await setApiKey(tempApiKey, tempProvider)
      setProvider(tempProvider)
      setModel(tempModel)

      // Save custom base URL if using custom provider
      if (tempProvider === 'custom') {
        setCustomBaseUrl(tempCustomBaseUrl)
      }

      setSaveSuccess(true)
      // Show success message briefly, keep modal open for additional actions
      setTimeout(() => {
        setSaveSuccess(false)
      }, 1500)
    } catch (error) {
      console.error('Failed to save API key:', error)
      setTestResult('error')
      setTestMessage('Failed to save API key. Please try again.')
    } finally {
      setIsSaving(false)
    }
  }
  
  const handleLoadApiKeysSuccess = () => {
    // Get the latest API keys from the store
    const store = useApiKeyStore.getState()
    const loadedKey = store.getApiKey(tempProvider)

    if (loadedKey) {
      setTempApiKey(loadedKey)
      setTestResult('success')
      setTestMessage('API key loaded from your account')
    }

    // Also load customBaseUrl if custom provider is selected
    if (tempProvider === 'custom') {
      const storedBaseUrl = store.getCustomBaseUrl()
      if (storedBaseUrl) {
        setTempCustomBaseUrl(storedBaseUrl)
      }
    }
  }

  const openApiKeyModal = () => {
    setTempApiKey(apiKey)
    setTempProvider(provider)
    setTempModel(model || getDefaultModel(provider))
    setTempCustomBaseUrl(customBaseUrl || CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].baseUrl)
    setShowPresetDropdown(false)
    setTestResult(null)
    setTestMessage('')
    setIsSaving(false)
    setSaveSuccess(false)
    setShowApiKeyModal(true)
  }

  // Buttons in the static page ask for a dialog through this event
  const open = useRef<(name: string) => void>(() => {})
  open.current = (name) => {
    if (name === 'key') openApiKeyModal()
    if (name === 'feedback') setShowFeedback(true)
  }
  useEffect(() => {
    const onOpen = (event: Event) => open.current((event as CustomEvent<string>).detail)
    window.addEventListener('cassia:open', onOpen)
    return () => window.removeEventListener('cassia:open', onOpen)
  }, [])

  const keyVerb = mounted && apiKey ? 'Update' : 'Set'

  return (
    <>
      <EmailConfirmationHandler />

      <button type="button" className="plain" onClick={() => setShowContactModal(true)}>Help</button>
      {mounted && isAuthenticated && <button type="button" className="plain" onClick={() => setShowDashboard(true)}>Dashboard</button>}
      <button type="button" className="btn" aria-label={`${keyVerb} API key`} onClick={openApiKeyModal}><span className="verb">{keyVerb}&nbsp;</span>API key</button>
      <div className="auth"><AuthButton /></div>

      <Dialog open={showApiKeyModal} onOpenChange={setShowApiKeyModal}>
        <DialogContent>
          <DialogHeader>
            <DialogTitle>Set your API key</DialogTitle>
            <DialogDescription>Choose a provider and paste its key.</DialogDescription>
          </DialogHeader>
            <div className="space-y-6">
              <div>
                <label className="mb-1.5 block font-semibold">AI Provider</label>
                <select
                  value={tempProvider}
                  onChange={(e) => handleProviderChange(e.target.value)}
                  className="h-11 w-full rounded border border-input bg-white px-3 text-base"
                >
                  <option value="openrouter">OpenRouter (Recommended)</option>
                  <option value="openai">OpenAI</option>
                  <option value="anthropic">Anthropic</option>
                  <option value="custom">Custom Provider</option>
                </select>
              </div>

              {/* Custom Provider Configuration */}
              {tempProvider === 'custom' && (
                <div className="space-y-4 p-4 border border-line rounded-xl bg-pale">
                  {/* Preset Selection */}
                  <div className="space-y-2">
                    <label className="block font-semibold">Provider Preset</label>
                    <div className="relative">
                      <button
                        type="button"
                        onClick={() => setShowPresetDropdown(!showPresetDropdown)}
                        className="w-full p-3 text-left border border-line rounded-xl bg-white flex items-center justify-between hover:border-brand transition-colors"
                      >
                        <span className="text-foreground">{CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].name}</span>
                        <ChevronDown className={`h-4 w-4 text-dim transition-transform ${showPresetDropdown ? 'rotate-180' : ''}`} />
                      </button>
                      {showPresetDropdown && (
                        <div className="absolute z-20 w-full mt-1 bg-white border border-line rounded-xl overflow-hidden">
                          {Object.entries(CUSTOM_PROVIDER_PRESETS).map(([key, preset]) => (
                            <button
                              key={key}
                              type="button"
                              onClick={() => {
                                showStoredKey(getCustomApiKey(key as CustomPresetKey))
                                setSelectedCustomPreset(key as CustomPresetKey)
                                setTempCustomBaseUrl(preset.baseUrl)
                                setTempModel(preset.models[0] || '')
                                setTestResult(null)
                                setTestMessage('')
                                setShowPresetDropdown(false)
                              }}
                              className={`w-full p-3 text-left hover:bg-pale transition-colors ${
                                selectedCustomPreset === key ? 'bg-pale' : ''
                              }`}
                            >
                              <div className="font-medium text-sm text-foreground">{preset.name}</div>
                              {preset.baseUrl && (
                                <div className="text-xs text-dim truncate">{preset.baseUrl}</div>
                              )}
                            </button>
                          ))}
                        </div>
                      )}
                    </div>
                  </div>

                  {/* Base URL */}
                  <div className="space-y-2">
                    <label className="block font-semibold">Base URL</label>
                    {selectedCustomPreset === 'manual' ? (
                      <input
                        type="url"
                        placeholder="https://api.example.com/v1"
                        value={tempCustomBaseUrl}
                        onChange={(e) => setTempCustomBaseUrl(e.target.value)}
                        className="h-11 w-full rounded border border-input bg-white px-3 text-base"
                      />
                    ) : (
                      <input
                        type="url"
                        value={CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].baseUrl}
                        readOnly
                        className="h-11 w-full rounded border border-input bg-white px-3 text-base cursor-not-allowed bg-wash text-dim"
                      />
                    )}
                    <p className="text-xs text-dim">
                      {selectedCustomPreset === 'manual'
                        ? 'Enter any OpenAI-compatible endpoint URL'
                        : `Pre-configured for ${CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].name}`
                      }
                    </p>
                  </div>

                  {/* Help Link */}
                  {selectedCustomPreset !== 'manual' && (
                    <a
                      href={CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].helpUrl}
                      target="_blank"
                      rel="noopener noreferrer"
                      className="inline-flex items-center text-sm text-brand hover:underline"
                    >
                      Get {CUSTOM_PROVIDER_PRESETS[selectedCustomPreset].name} API Key
                      <ExternalLink className="h-3 w-3 ml-1" />
                    </a>
                  )}
                </div>
              )}

              {/* Default Model */}
              <div>
                <label className="mb-1.5 block font-semibold">Default Model</label>
                <input
                  type="text"
                  value={tempModel}
                  onChange={(e) => setTempModel(e.target.value)}
                  className="h-11 w-full rounded border border-input bg-white px-3 text-base"
                />
                <p className="text-xs text-dim mt-2">
                  {recommendedModel ? `Recommended: ${recommendedModel}` : 'Enter the model name your endpoint uses'}
                </p>
              </div>
              
              <div>
                <label className="mb-1.5 block font-semibold">API Key</label>
                <div className="space-y-3">
                  <div className="relative">
                    <input 
                      type={showApiKey ? 'text' : 'password'} 
                      value={tempApiKey} 
                      onChange={(e) => {
                        setTempApiKey(e.target.value)
                        setTestResult(null)
                        setTestMessage('')
                      }}
                      placeholder="Enter your API key"
                      className="h-11 w-full rounded border border-input bg-white px-3 text-base pr-12"
                    />
                    <button
                      type="button"
                      onClick={() => setShowApiKey(!showApiKey)}
                      className="absolute right-3 top-1/2 transform -translate-y-1/2 text-dim hover:text-foreground transition-colors"
                    >
                      {showApiKey ? (
                        <EyeOff className="h-5 w-5" />
                      ) : (
                        <Eye className="h-5 w-5" />
                      )}
                    </button>
                  </div>
                  
                  {/* Load API Keys Button */}
                  {isAuthenticated && (
                    <LoadApiKeysButton 
                      onSuccess={handleLoadApiKeysSuccess}
                      className="w-full"
                    />
                  )}
                  
                  <Button 
                    onClick={testApiKey}
                    disabled={!tempApiKey.trim() || isTestingApi}
                    variant="outline"
                    className="w-full"
                  >
                    {isTestingApi ? (
                      <>
                        <Loader2 className="h-4 w-4 mr-2 animate-spin" />
                        Testing API Key...
                      </>
                    ) : (
                      <>
                        <Key className="h-4 w-4 mr-2" />
                        Test API Key
                      </>
                    )}
                  </Button>

                  {testResult && (
                    <div className={`p-4 rounded-xl border ${
                      testResult === 'success' 
                        ? 'bg-green-50 border-green-200' 
                        : 'bg-red-50 border-red-200'
                    }`}>
                      <div className="flex items-start space-x-3">
                        {testResult === 'success' ? (
                          <CheckCircle className="h-5 w-5 text-green-700 flex-shrink-0 mt-0.5" />
                        ) : (
                          <XCircle className="h-5 w-5 text-red-700 flex-shrink-0 mt-0.5" />
                        )}
                        <div>
                          <p className={`text-sm font-semibold ${
                            testResult === 'success' 
                              ? 'text-green-800' 
                              : 'text-red-800'
                          }`}>
                            {testResult === 'success' ? 'Success!' : 'Test Failed'}
                          </p>
                          <p className={`text-xs ${
                            testResult === 'success' 
                              ? 'text-green-700' 
                              : 'text-red-700'
                          }`}>
                            {testMessage}
                          </p>
                        </div>
                      </div>
                    </div>
                  )}
                </div>
              </div>
              
              <p className="border-t border-line pt-4 text-sm text-dim">
                Your key and model settings stay in this browser.{' '}
                {isAuthenticated
                  ? 'While you are signed in, your keys are also encrypted and saved to your account.'
                  : 'Sign in to save your keys to your account and use them on other devices.'}
              </p>

              <div className="flex gap-3">
                <Button
                  onClick={handleSaveApiKey}
                  disabled={!tempApiKey.trim() || !tempModel.trim() || isSaving || saveSuccess}
                  className={`flex-1 ${
                    saveSuccess
                      ? 'disabled:opacity-100'
                      : ''
                  }`}
                >
                  {isSaving ? (
                    <>
                      <Loader2 className="h-5 w-5 mr-2 animate-spin" />
                      Saving...
                    </>
                  ) : saveSuccess ? (
                    <>
                      <CheckCircle className="h-5 w-5 mr-2" />
                      Configuration Saved!
                    </>
                  ) : (
                    <>
                      <CheckCircle className="h-5 w-5 mr-2" />
                      Save Configuration
                    </>
                  )}
                </Button>
                <Button
                  variant="outline"
                  onClick={() => {
                    setTempApiKey(apiKey)
                    setTempProvider(provider)
                    setTempModel(model)
                    setTestResult(null)
                    setTestMessage('')
                    setIsSaving(false)
                    setSaveSuccess(false)
                    setShowApiKeyModal(false)
                  }}
                  className="flex-1"
                >
                  Cancel
                </Button>
              </div>
            </div>
        </DialogContent>
      </Dialog>

      <Dialog open={showContactModal} onOpenChange={setShowContactModal}>
        <DialogContent>
          <DialogHeader>
            <DialogTitle>Help</DialogTitle>
            <DialogDescription>Read the guides, report a problem or write to us.</DialogDescription>
          </DialogHeader>
          <ContactDialog />
        </DialogContent>
      </Dialog>

      <Dialog open={showFeedback} onOpenChange={setShowFeedback}>
        <DialogContent>
          <DialogHeader>
            <DialogTitle>Feedback</DialogTitle>
            <DialogDescription>Request a feature or report a bug.</DialogDescription>
          </DialogHeader>
          <FeedbackSection />
        </DialogContent>
      </Dialog>

      <Dialog open={showDashboard} onOpenChange={setShowDashboard}>
        <DialogContent className="max-w-5xl">
          <DialogHeader>
            <DialogTitle>Dashboard</DialogTitle>
            <DialogDescription>Your profile and saved API keys.</DialogDescription>
          </DialogHeader>
          <UserDashboard onNavigate={(path) => { window.location.href = path }} />
        </DialogContent>
      </Dialog>
    </>
  )
}
