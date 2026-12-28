import { ToolPage } from '@/components/layout/ToolPage'
import React, { useState } from 'react'
import { lazyComponent } from '@/lib/lazy'
import { Button } from '@/components/ui/button'
import { Card, CardContent, CardHeader, CardTitle } from '@/components/ui/card'
import { Input } from '@/components/ui/input'
import { Select, SelectContent, SelectItem, SelectTrigger, SelectValue } from '@/components/ui/select'
import { ArrowLeft, Play, Settings, HelpCircle, Users, Zap, Sparkles, FileText, Brain, Square, FolderOpen } from 'lucide-react'
import { modelSupportsReasoning, getReasoningEffortOptions, type ReasoningEffort } from '@/lib/config/model-presets'
import { ErrorBoundary } from '@/components/ErrorBoundary'
import { MODELS } from '@/lib/config/model-data'
import modelSettings from '@/../public/examples/model_settings.json'

// Lazy-load heavy components to reduce initial page load time
const FileUpload = lazyComponent(() => import('@/components/FileUpload').then(mod => mod.FileUpload))
const ApiKeyInput = lazyComponent(() => import('@/components/ApiKeyInput').then(mod => mod.ApiKeyInput))
const ProgressTracker = lazyComponent(() => import('@/components/ProgressTracker').then(mod => mod.ProgressTracker))
const ResultsViewer = lazyComponent(() => import('@/components/ResultsViewer').then(mod => mod.ResultsViewer))
import { useConfigStore } from '@/lib/stores/config-store'
import { useAnalysisStore } from '@/lib/stores/analysis-store'
import { useApiKeyStore } from '@/lib/stores/api-key-store'
import { Badge } from '@/components/ui/badge'
import { cn } from '@/lib/utils'

// Lazy-load components that are only shown after user interaction
const ReportViewerModal = lazyComponent(() => import('@/components/reports').then(mod => mod.ReportViewerModal))

// Model options come from the shared catalogue in model_settings.json
const listModels = (provider: 'openrouter' | 'openai' | 'anthropic') =>
  Object.values(modelSettings.providers[provider].models as Record<string, { actual_name: string; description: string; cost_tier: string }>).map(m => ({
    id: m.actual_name,
    name: m.description.split(' - ')[0],
    cost: m.cost_tier.replace('_', ' '),
    speed: m.cost_tier === 'high' ? 'slow' : m.cost_tier === 'medium' ? 'medium' : 'fast'
  }))

const modelOptions = {
  openrouter: listModels('openrouter'),
  openai: listModels('openai'),
  anthropic: listModels('anthropic'),
  custom: []  // User enters model name manually
}

const modelName = (id: string) => modelOptions.openrouter.find(m => m.id === id)?.name ?? id

export default function BatchClient() {
  const [showAdvanced, setShowAdvanced] = useState(false)
  const [showReportModal, setShowReportModal] = useState(false)
  const [selectedMode, setSelectedMode] = useState<'performance' | 'balanced' | undefined>('balanced')
  const [useCustomModel, setUseCustomModel] = useState(false)
  const [customModel, setCustomModel] = useState('')
  const [openaiIdentityVerified, setOpenaiIdentityVerified] = useState(false)

  const {
    outputName,
    tissue,
    species,
    maxWorkers,
    additionalInfo,
    setAnalysisConfig
  } = useConfigStore()
  
  const {
    provider,
    model,
    reasoningEffort,
    getApiKey,
    setModel,
    setReasoningEffort,
    getCustomBaseUrl
  } = useApiKeyStore()

  const customBaseUrl = getCustomBaseUrl()

  const reasoningOptions = getReasoningEffortOptions()
  
  // Get the API key for the current provider
  const apiKey = getApiKey()
  
  const {
    uploadedFile,
    fileData,
    fileMetadata,
    isRunning,
    results,
    startAnalysis,
    stopAnalysis,
    failAnalysis,
    updateProgress,
    addLog,
    setResults
  } = useAnalysisStore()


  // Batch-specific config
  const [batchConfig, setBatchConfig] = useState({
    nGenes: 50,
    maxRetries: 1,
    rankingMethod: 'avg_log2FC',
    validatorInvolvement: 'v1',
    formatType: 'auto'
  })

  const canStartAnalysis = uploadedFile && fileData && apiKey && tissue && species

  // Preload analysis modules on button hover for instant start
  const preloadAnalysisModules = () => {
    import('@/lib/cassia/runCASSIA_batch')
  }

  const handleStartBatchAnalysis = async () => {
    if (!canStartAnalysis) return

    const controller = startAnalysis()
    const signal = controller.signal

    try {
      updateProgress(5, 'Preparing batch analysis...')
      addLog('🚀 Starting CASSIA batch analysis in browser')
      
      updateProgress(10, 'Processing uploaded file...')
      addLog('📤 Processing marker data...')
      
      // Import CASSIA functions dynamically
      const { runCASSIABatch } = await import('@/lib/cassia/runCASSIA_batch')
      
      updateProgress(15, 'CASSIA modules loaded')
      addLog('✅ CASSIA analysis engine loaded')
      
      // Use the fileData that was already processed when the file was uploaded
      if (!fileData) {
        throw new Error('No file data available')
      }
      
      updateProgress(20, 'Starting batch analysis...')
      addLog(`📊 Processing ${fileData.length} marker rows`)
      
      const config = {
        marker: fileData,
        apiKey,
        outputName,
        nGenes: batchConfig.nGenes,
        model,
        temperature: 0,
        tissue,
        species,
        additionalInfo: additionalInfo || '',
        maxWorkers,
        provider,
        customBaseUrl,  // Custom provider base URL
        maxRetries: batchConfig.maxRetries,
        rankingMethod: batchConfig.rankingMethod,
        validatorInvolvement: batchConfig.validatorInvolvement,
        formatType: batchConfig.formatType,
        reasoningEffort: reasoningEffort
      }
      
      addLog(`🔧 Configuration: ${maxWorkers} workers, ${provider}/${model} model`)
      addLog(`🧠 Reasoning effort: ${reasoningEffort || 'none'}`)
      addLog(`🎯 Target: ${tissue} ${species}`)
      addLog(`🔑 API Key: ${apiKey ? 'Set' : 'Not set'} for ${provider}`)
      
      // Run CASSIA batch analysis directly in browser
      updateProgress(25, 'Running CASSIA analysis...')
      addLog('🧬 Starting cell type annotation...')
      
      const results = await runCASSIABatch({
        ...config,
        onLog: addLog,
        signal
      } as any)
      
      updateProgress(95, 'Analysis complete, preparing results...')
      addLog('📋 Generating downloadable reports...')
      
      // CSV data is already in results, ResultsViewer will handle downloads
      const csvData = (results as any).csv_data
      if (csvData) {
        addLog('✅ CSV data prepared for download')
        addLog(`📄 Full CSV: ${csvData.full.filename} (${(csvData.full.content.length / 1024).toFixed(1)}KB)`)
        addLog(`📄 Summary CSV: ${csvData.summary.filename} (${(csvData.summary.content.length / 1024).toFixed(1)}KB)`)
      }
      
      updateProgress(100, 'Batch analysis complete!')
      addLog('🎉 Analysis completed successfully!')
      addLog(`✅ ${(results as any).successful_analyses}/${(results as any).total_clusters} clusters analyzed successfully`)
      
      setResults({
        ...results,
        // Add display fields for compatibility
        clusters: (results as any).total_clusters,
        totalGenes: fileData.length
      })

    } catch (error) {
      if ((error as any).name === 'AbortError' || signal.aborted) {
        addLog('🛑 Analysis was stopped by user')
        updateProgress(0, 'Analysis stopped')
      } else {
        console.error('Batch analysis error:', error)
        addLog(`❌ Error: ${(error as any).message}`)
        failAnalysis('Analysis failed')
      }
    }
  }

  return (
    <ToolPage title="Batch" description="Annotate many clusters in parallel. Upload a marker file, choose a model, and download the results when the run ends.">
        <div className="grid grid-cols-1 lg:grid-cols-3 gap-8">
          {/* Configuration Panel */}
          <div className="lg:col-span-2 space-y-8">

            {/* API Configuration */}
            <ApiKeyInput />

            {/* Model Selection Guide - Only show for OpenRouter */}
            {provider === 'openrouter' && (
              <Card>
                <CardHeader>
                  <CardTitle className="flex items-center gap-2">
                    Quick Model Selection
                  </CardTitle>
                </CardHeader>
                <CardContent>
                  <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                    {/* Performance Mode */}
                    <button
                      onClick={() => {
                        setSelectedMode('performance')
                        setModel(MODELS.openrouter.recommended)
                      }}
                      className={cn(
                        "relative p-4 rounded-lg border transition-all text-left",
                        selectedMode === 'performance' && model === MODELS.openrouter.recommended
                          ? "border-brand bg-pale"
                          : "border-line hover:border-brand"
                      )}
                    >
                      <div className="flex items-center gap-3 mb-3">
                        <div className="w-10 h-10 bg-ink rounded-lg flex items-center justify-center">
                          <Zap className="h-5 w-5 text-white" />
                        </div>
                        <div>
                          <h3 className="font-medium text-lg">Performance</h3>
                          <p className="text-sm text-muted-foreground">Best quality results</p>
                        </div>
                      </div>
                      <div className="space-y-2">
                        <div className="flex items-center gap-2">
                          <span className="text-sm font-medium">Model:</span>
                          <span className="text-sm">{modelName(MODELS.openrouter.recommended)}</span>
                        </div>
                        <div className="flex gap-1 flex-wrap">
                          <Badge variant="default" className="text-xs">
                            high quality
                          </Badge>
                          <Badge variant="secondary" className="text-xs">
                            medium speed
                          </Badge>
                          <Badge variant="outline" className="text-xs">
                            $high cost
                          </Badge>
                        </div>
                      </div>
                      {selectedMode === 'performance' && model === MODELS.openrouter.recommended && (
                        <div className="absolute top-2 right-2">
                          <Badge className="bg-ink">Selected</Badge>
                        </div>
                      )}
                    </button>

                    {/* Balanced Mode */}
                    <button
                      onClick={() => {
                        setSelectedMode('balanced')
                        setModel(MODELS.openrouter.fast)
                      }}
                      className={cn(
                        "relative p-4 rounded-lg border transition-all text-left",
                        selectedMode === 'balanced' && model === MODELS.openrouter.fast
                          ? "border-green-500 bg-green-50"
                          : "border-line hover:border-brand"
                      )}
                    >
                      <div className="flex items-center gap-3 mb-3">
                        <div className="w-10 h-10 bg-ink rounded-lg flex items-center justify-center">
                          <Settings className="h-5 w-5 text-white" />
                        </div>
                        <div>
                          <h3 className="font-medium text-lg">Balanced</h3>
                          <p className="text-sm text-muted-foreground">Good quality, fast speed</p>
                        </div>
                      </div>
                      <div className="space-y-2">
                        <div className="flex items-center gap-2">
                          <span className="text-sm font-medium">Model:</span>
                          <span className="text-sm">{modelName(MODELS.openrouter.fast)}</span>
                        </div>
                        <div className="flex gap-1 flex-wrap">
                          <Badge variant="secondary" className="text-xs">
                            medium quality
                          </Badge>
                          <Badge variant="default" className="text-xs">
                            fast speed
                          </Badge>
                          <Badge variant="default" className="text-xs">
                            $low cost
                          </Badge>
                        </div>
                      </div>
                      {selectedMode === 'balanced' && model === MODELS.openrouter.fast && (
                        <div className="absolute top-2 right-2">
                          <Badge className="bg-green-500">Selected</Badge>
                        </div>
                      )}
                    </button>
                  </div>
                  <div className="mt-4 p-3 bg-muted/50 rounded-lg">
                    <p className="text-sm text-muted-foreground">
                      <strong>Tip:</strong> Use Performance mode for complex or critical analyses. 
                      Use Balanced mode for routine processing or large datasets where speed matters.
                    </p>
                  </div>
                </CardContent>
              </Card>
            )}

            {/* Model Selection Dropdown */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">
                  Model Selection
                </CardTitle>
              </CardHeader>
              <CardContent className="space-y-4">
                <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Select Model</label>
                    {provider === 'custom' ? (
                      // Custom provider: always show model input
                      <div className="space-y-2">
                        <Input
                          placeholder="Enter model name (e.g., qwen4-max)"
                          value={model}
                          onChange={(e) => setModel(e.target.value)}
                        />
                        <p className="text-xs text-muted-foreground">
                          Enter the model name as required by your custom endpoint
                        </p>
                      </div>
                    ) : (
                      // Standard providers: show dropdown
                      <>
                        <Select
                          value={model}
                          onValueChange={(value) => {
                            setModel(value)
                            setSelectedMode(undefined)
                          }}
                        >
                          <SelectTrigger>
                            <SelectValue placeholder="Choose a model" />
                          </SelectTrigger>
                          <SelectContent>
                            {modelOptions[provider as keyof typeof modelOptions]?.map((m) => (
                              <SelectItem key={m.id} value={m.id}>
                                <div className="flex items-center gap-2">
                                  <span>{m.name}</span>
                                  <span className="text-xs text-muted-foreground">
                                    (${m.cost} cost, {m.speed})
                                  </span>
                                </div>
                              </SelectItem>
                            ))}
                          </SelectContent>
                        </Select>
                        <p className="text-xs text-muted-foreground">
                          Currently selected: <span className="font-medium">{useCustomModel ? customModel || '(enter model name)' : model}</span>
                        </p>

                        {/* Custom Model Option */}
                        <div className="flex items-center gap-2 mt-3">
                          <input
                            type="checkbox"
                            id="useCustomModel"
                            checked={useCustomModel}
                            onChange={(e) => {
                              setUseCustomModel(e.target.checked)
                              if (!e.target.checked) {
                                setCustomModel('')
                              }
                            }}
                            className="rounded border-line"
                          />
                          <label htmlFor="useCustomModel" className="text-sm cursor-pointer">
                            Use custom model name
                          </label>
                        </div>
                        {useCustomModel && (
                          <Input
                            placeholder="Enter model name (e.g., gpt-6.1-terra, claude-sonnet-5.6)"
                            value={customModel}
                            onChange={(e) => {
                              setCustomModel(e.target.value)
                              setModel(e.target.value)
                            }}
                            className="mt-2"
                          />
                        )}
                      </>
                    )}
                  </div>

                  {/* Reasoning Effort Section - with OpenAI verification requirement */}
                  {provider === 'openai' ? (
                    // OpenAI-specific: requires identity verification for reasoning
                    <div className="space-y-3">
                      {/* Info note */}
                      <div className="p-3 bg-amber-50 border border-amber-200 rounded-md text-sm">
                        <p className="text-amber-800">
                          <strong>Note:</strong> OpenAI requires identity verification to use reasoning models (GPT-5 and GPT-6 with high/medium/low effort).
                          If you haven&apos;t verified, use <strong>OpenRouter</strong> provider instead for GPT-5 and GPT-6 reasoning.
                        </p>
                      </div>

                      {/* Identity verification checkbox */}
                      <div className="flex items-center gap-2">
                        <input
                          type="checkbox"
                          id="openaiIdentityVerified"
                          checked={openaiIdentityVerified}
                          onChange={(e) => {
                            setOpenaiIdentityVerified(e.target.checked)
                            if (!e.target.checked) {
                              // Reset reasoning to none when unchecked
                              setReasoningEffort(null)
                            }
                          }}
                          className="rounded border-line"
                        />
                        <label htmlFor="openaiIdentityVerified" className="text-sm cursor-pointer">
                          I have verified my identity with OpenAI
                        </label>
                      </div>

                      {/* Show reasoning dropdown only if verified AND the model supports it */}
                      {openaiIdentityVerified && modelSupportsReasoning('openai', model) && (
                        <div className="space-y-2">
                          <label className="text-sm font-medium flex items-center gap-1">
                            <Brain className="h-4 w-4" />
                            Reasoning Effort
                          </label>
                          <Select
                            value={reasoningEffort || 'none'}
                            onValueChange={(value) => {
                              setReasoningEffort(value === 'none' ? null : value as ReasoningEffort)
                            }}
                          >
                            <SelectTrigger>
                              <SelectValue placeholder="Choose reasoning effort" />
                            </SelectTrigger>
                            <SelectContent>
                              {reasoningOptions.map((option) => (
                                <SelectItem key={option.value} value={option.value}>
                                  <div className="flex items-center gap-2">
                                    <span>{option.label}</span>
                                    <span className="text-xs text-muted-foreground">
                                      ({option.description})
                                    </span>
                                  </div>
                                </SelectItem>
                              ))}
                            </SelectContent>
                          </Select>
                          <p className="text-xs text-muted-foreground">
                            Higher effort = more thorough reasoning, slower response
                          </p>
                        </div>
                      )}
                    </div>
                  ) : (
                    // Non-OpenAI providers: show reasoning if model supports it
                    modelSupportsReasoning(provider, model) && (
                      <div className="space-y-2">
                        <label className="text-sm font-medium flex items-center gap-1">
                          <Brain className="h-4 w-4" />
                          Reasoning Effort
                        </label>
                        <Select
                          value={reasoningEffort || 'none'}
                          onValueChange={(value) => {
                            setReasoningEffort(value === 'none' ? null : value as ReasoningEffort)
                          }}
                        >
                          <SelectTrigger>
                            <SelectValue placeholder="Choose reasoning effort" />
                          </SelectTrigger>
                          <SelectContent>
                            {reasoningOptions.map((option) => (
                              <SelectItem key={option.value} value={option.value}>
                                <div className="flex items-center gap-2">
                                  <span>{option.label}</span>
                                  <span className="text-xs text-muted-foreground">
                                    ({option.description})
                                  </span>
                                </div>
                              </SelectItem>
                            ))}
                          </SelectContent>
                        </Select>
                        <p className="text-xs text-muted-foreground">
                          Higher effort = more thorough reasoning, slower response
                        </p>
                      </div>
                    )
                  )}
                </div>
              </CardContent>
            </Card>

            {/* File Upload */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Marker Data Upload</CardTitle>
              </CardHeader>
              <CardContent>
                <ErrorBoundary>
                  <FileUpload showSimpleFormat />
                </ErrorBoundary>
              </CardContent>
            </Card>

            {/* Basic Configuration */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Batch Configuration</CardTitle>
              </CardHeader>
              <CardContent className="space-y-4">
                <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Output Name</label>
                    <Input
                      placeholder="batch_analysis"
                      value={outputName}
                      onChange={(e) => setAnalysisConfig({ outputName: e.target.value })}
                    />
                  </div>
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Tissue Type</label>
                    <Input
                      placeholder="large_intestine"
                      value={tissue}
                      onChange={(e) => setAnalysisConfig({ tissue: e.target.value })}
                    />
                  </div>
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Species</label>
                    <Input
                      placeholder="human"
                      value={species}
                      onChange={(e) => setAnalysisConfig({ species: e.target.value })}
                    />
                  </div>
                </div>

                <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Max Workers</label>
                    <Input
                      type="number"
                      min="1"
                      max="20"
                      value={maxWorkers}
                      onChange={(e) => setAnalysisConfig({ maxWorkers: parseInt(e.target.value) || 10 })}
                    />
                    <p className="text-xs text-muted-foreground">Number of parallel analysis workers (1-20)</p>
                  </div>
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Genes per Cluster</label>
                    <Input
                      type="number"
                      min="10"
                      max="200"
                      value={batchConfig.nGenes}
                      onChange={(e) => setBatchConfig({ ...batchConfig, nGenes: parseInt(e.target.value) || 50 })}
                    />
                    <p className="text-xs text-muted-foreground">Top marker genes to analyze per cluster</p>
                  </div>
                </div>

                {/* Advanced Options */}
                <div className="pt-4 border-t">
                  <Button
                    variant="ghost"
                    size="sm"
                    onClick={() => setShowAdvanced(!showAdvanced)}
                    className="mb-4"
                  >
                    <Settings className="h-4 w-4 mr-2" />
                    {showAdvanced ? 'Hide' : 'Show'} Advanced Options
                  </Button>

                  {showAdvanced && (
                    <>
                    <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Max Retries</label>
                        <Input
                          type="number"
                          min="0"
                          max="5"
                          value={batchConfig.maxRetries}
                          onChange={(e) => setBatchConfig({ ...batchConfig, maxRetries: parseInt(e.target.value) || 1 })}
                        />
                        <p className="text-xs text-muted-foreground">Retry failed clusters (0-5)</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Ranking Method</label>
                        <select 
                          value={batchConfig.rankingMethod}
                          onChange={(e) => setBatchConfig({ ...batchConfig, rankingMethod: e.target.value })}
                          className="w-full px-3 py-2 border border-input bg-background text-sm rounded-md"
                        >
                          <option value="avg_log2FC">Average Log2 Fold Change</option>
                          <option value="p_val_adj">Adjusted P-value</option>
                          <option value="pct_diff">Percentage Difference</option>
                          <option value="Score">Custom Score</option>
                        </select>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Format Type</label>
                        <select
                          value={batchConfig.formatType}
                          onChange={(e) => setBatchConfig({ ...batchConfig, formatType: e.target.value })}
                          className="w-full px-3 py-2 border border-input bg-background text-sm rounded-md"
                        >
                          <option value="auto">Auto-detect</option>
                          <option value="seurat">Seurat Format</option>
                          <option value="scanpy">Scanpy Format</option>
                        </select>
                      </div>
                    </div>
                    <div className="space-y-2 mt-4">
                      <label className="text-sm font-medium">Additional Information</label>
                      <textarea
                        placeholder="e.g., This dataset contains cells from a tumor microenvironment with expected immune infiltration..."
                        value={additionalInfo}
                        onChange={(e) => setAnalysisConfig({ additionalInfo: e.target.value })}
                        className="w-full px-3 py-2 border border-input bg-background text-sm rounded-md min-h-[80px] resize-y"
                        rows={3}
                      />
                      <p className="text-xs text-muted-foreground">
                        Provide any additional context about your dataset to help improve annotation accuracy (optional)
                      </p>
                    </div>
                    </>
                  )}
                </div>
              </CardContent>
            </Card>

            {/* Start Analysis */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Batch Analysis Control</CardTitle>
              </CardHeader>
              <CardContent className="space-y-4">
                <div className="flex gap-3">
                  <Button
                    onClick={handleStartBatchAnalysis}
                    onMouseEnter={preloadAnalysisModules}
                    onFocus={preloadAnalysisModules}
                    disabled={!canStartAnalysis || isRunning}
                    className="flex-1 "
                    size="lg"
                  >
                    <Zap className="h-5 w-5 mr-2" />
                    {isRunning ? 'Batch Analysis Running...' : 'Start Batch Analysis'}
                  </Button>
                  {isRunning && (
                    <Button
                      onClick={stopAnalysis}
                      variant="destructive"
                      size="lg"
                    >
                      <Square className="h-5 w-5 mr-2" />
                      Stop
                    </Button>
                  )}
                </div>
              </CardContent>
            </Card>
          </div>

          {/* Progress Panel */}
          <div className="space-y-6">
            <ProgressTracker />
            
            {/* Results Panel */}
            {results && <ResultsViewer />}

            {/* Batch Info */}
            <Card>
              <CardHeader>
                <CardTitle className="text-base flex items-center gap-2">Batch Settings</CardTitle>
              </CardHeader>
              <CardContent className="space-y-3 text-sm">
                <div className="flex justify-between">
                  <span className="text-muted-foreground">Provider:</span>
                  <span className="font-medium capitalize">{provider}</span>
                </div>
                <div className="flex justify-between">
                  <span className="text-muted-foreground">Model:</span>
                  <span className="font-medium">{model}</span>
                </div>
                {provider === 'openai' ? (
                  openaiIdentityVerified && modelSupportsReasoning('openai', model) && (
                    <div className="flex justify-between">
                      <span className="text-muted-foreground">Reasoning:</span>
                      <span className="font-medium capitalize">{reasoningEffort || 'none'}</span>
                    </div>
                  )
                ) : (
                  modelSupportsReasoning(provider, model) && (
                    <div className="flex justify-between">
                      <span className="text-muted-foreground">Reasoning:</span>
                      <span className="font-medium capitalize">{reasoningEffort || 'none'}</span>
                    </div>
                  )
                )}
                <div className="flex justify-between">
                  <span className="text-muted-foreground">Workers:</span>
                  <span className="font-medium">{maxWorkers}</span>
                </div>
                <div className="flex justify-between">
                  <span className="text-muted-foreground">Genes/Cluster:</span>
                  <span className="font-medium">{batchConfig.nGenes}</span>
                </div>
                {uploadedFile && (
                  <>
                    <div className="flex justify-between">
                      <span className="text-muted-foreground">File:</span>
                      <span className="font-medium">{uploadedFile.name}</span>
                    </div>
                    {fileData && (
                      <>
                        <div className="flex justify-between">
                          <span className="text-muted-foreground">Rows:</span>
                          <span className="font-medium">{fileMetadata?.rowCount?.toLocaleString() || fileData.length.toLocaleString()}</span>
                        </div>
                        <div className="flex justify-between">
                          <span className="text-muted-foreground">Clusters:</span>
                          <span className="font-medium">{fileMetadata?.clusterCount || 0}</span>
                        </div>
                        <div className="flex justify-between">
                          <span className="text-muted-foreground">Genes:</span>
                          <span className="font-medium">{fileMetadata?.geneCount || 0}</span>
                        </div>
                        <div className="flex justify-between">
                          <span className="text-muted-foreground">Est. Time:</span>
                          <span className="font-medium">
                            {Math.ceil((fileMetadata?.clusterCount || 0) / maxWorkers * 2)} min
                          </span>
                        </div>
                      </>
                    )}
                  </>
                )}
              </CardContent>
            </Card>
          </div>
        </div>
    </ToolPage>
  )
}
