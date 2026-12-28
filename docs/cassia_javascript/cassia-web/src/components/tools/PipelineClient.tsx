import { ToolPage } from '@/components/layout/ToolPage'
import type { PipelineConfig } from '@/lib/cassia/types'
import React, { useState } from 'react'
import { lazyComponent } from '@/lib/lazy'
import { Button } from '@/components/ui/button'
import { Card, CardContent, CardHeader, CardTitle } from '@/components/ui/card'
import { Input } from '@/components/ui/input'
import { ArrowLeft, Play, Settings, HelpCircle, FileText, Workflow, FolderOpen, Rocket, BarChart3, Search, Zap } from 'lucide-react'
import { FileUpload } from '@/components/FileUpload'
import { ApiKeyInput } from '@/components/ApiKeyInput'
import { ProgressTracker } from '@/components/ProgressTracker'
import { ResultsViewer } from '@/components/ResultsViewer'
import { ErrorBoundary } from '@/components/ErrorBoundary'
import { useConfigStore } from '@/lib/stores/config-store'
import { useApiKeyStore } from '@/lib/stores/api-key-store'
import { useAnalysisStore } from '@/lib/stores/analysis-store'
import type { BatchReportData } from '@/components/reports'

// Lazy-load components that are only shown after user interaction
const ModelSelectionMatrix = lazyComponent(() => import('@/components/ModelSelectionMatrix').then(mod => mod.ModelSelectionMatrix))
const ResultsDownloader = lazyComponent(() => import('@/components/ResultsDownloader').then(mod => mod.ResultsDownloader))
const ReportViewerModal = lazyComponent(() => import('@/components/reports').then(mod => mod.ReportViewerModal))

export default function PipelineClient() {
  const [showAdvanced, setShowAdvanced] = useState(false)
  const [showReportModal, setShowReportModal] = useState(false)

  const {
    pipelineModels,
    outputName,
    tissue,
    species,
    scoreThreshold,
    maxWorkers,
    mergeAnnotations,
    additionalInfo,
    maxRetries,
    boostIterations,
    boostSearchStrategy,
    setAnalysisConfig
  } = useConfigStore()

  const { provider, model, getApiKey, getCustomBaseUrl } = useApiKeyStore()
  const apiKey = getApiKey()
  const customBaseUrl = getCustomBaseUrl()

  const {
    uploadedFile,
    fileData,
    fileMetadata,
    isRunning,
    results,
    startAnalysis,
    failAnalysis,
    updateProgress,
    addLog,
    setResults
  } = useAnalysisStore()


  const canStartAnalysis = uploadedFile && fileData && apiKey && tissue && species

  // Preload pipeline modules on button hover for instant start
  const preloadPipelineModules = () => {
    import('@/lib/cassia/runCASSIA_pipeline')
  }

  const handleStartAnalysis = async () => {
    if (!canStartAnalysis) return

    startAnalysis()

    try {
      // Import the pipeline orchestrator
      const { runCASSIAPipeline } = await import('@/lib/cassia/runCASSIA_pipeline')

      // Configure the pipeline
      const pipelineConfig: PipelineConfig = {
        marker: fileData,
        outputName: outputName || 'cassia_analysis',
        tissue,
        species,
        models: pipelineModels,
        scoreThreshold,
        maxWorkers,
        maxRetries,
        additionalInfo,
        boostIterations,
        boostSearchStrategy,
        mergeAnnotations,
        apiKey,
        provider,
        customBaseUrl,
        onProgress: (progressData) => {
          updateProgress(progressData.progress, progressData.step)
        },
        onLog: (message) => {
          addLog(message)
        },
        onComplete: (finalResults) => {
          // Set final results
          setResults({
            clusters: finalResults.summary.totalClusters,
            avgScore: finalResults.metadata?.averageScore || 0,
            totalFiles: finalResults.summary.totalFiles,
            lowScoreClusters: finalResults.summary.lowScoreClusters,
            downloadUrls: finalResults.downloadUrls,
            finalResults
          })

        },
        onError: (error) => {
          console.error('Pipeline error:', error)
        }
      }

      // Run the complete pipeline
      const results = await runCASSIAPipeline(pipelineConfig)

      addLog('🎉 Pipeline completed successfully!')

    } catch (error: any) {
      console.error('Pipeline execution failed:', error)
      addLog(`❌ Pipeline failed: ${error.message}`)
      failAnalysis('Analysis failed')
    }
  }

  return (
    <ToolPage title="Pipeline" description="Annotation, scoring, merging and boost analysis in one run.">
        <div className="grid grid-cols-1 lg:grid-cols-3 gap-8">
          {/* Configuration Panel */}
          <div className="lg:col-span-2 space-y-6">
            {/* API Configuration */}
            <ApiKeyInput />

            {/* Model Selection Matrix - Show for OpenRouter, OpenAI, and Anthropic */}
            {['openrouter', 'openai', 'anthropic'].includes(provider) && (
              <ModelSelectionMatrix
                lockedProvider={provider !== 'openrouter' ? (provider as 'openai' | 'anthropic') : null}
              />
            )}

            {/* File Upload */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Data Upload</CardTitle>
              </CardHeader>
              <CardContent>
                <ErrorBoundary>
                  <FileUpload />
                </ErrorBoundary>
              </CardContent>
            </Card>

            {/* Analysis Configuration */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Analysis Configuration</CardTitle>
              </CardHeader>
              <CardContent className="space-y-4">
                <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                  <div className="space-y-2">
                    <label className="text-sm font-medium">Output Name</label>
                    <Input
                      placeholder="my_analysis"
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
                    <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Score Threshold</label>
                        <Input
                          type="number"
                          min="0"
                          max="100"
                          value={scoreThreshold}
                          onChange={(e) => setAnalysisConfig({ scoreThreshold: parseInt(e.target.value) || 75 })}
                        />
                        <p className="text-xs text-muted-foreground">Clusters below this score will trigger boost analysis</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Max Workers</label>
                        <Input
                          type="number"
                          min="1"
                          max="8"
                          value={maxWorkers}
                          onChange={(e) => setAnalysisConfig({ maxWorkers: parseInt(e.target.value) || 4 })}
                        />
                        <p className="text-xs text-muted-foreground">Parallel processing workers</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Merge Annotations</label>
                        <div className="flex items-center space-x-2">
                          <input
                            type="checkbox"
                            checked={mergeAnnotations}
                            onChange={(e) => setAnalysisConfig({ mergeAnnotations: e.target.checked })}
                            className="rounded"
                          />
                          <span className="text-sm">Enable LLM-powered annotation grouping</span>
                        </div>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Additional Info</label>
                        <Input
                          placeholder="Additional context for analysis..."
                          value={additionalInfo}
                          onChange={(e) => setAnalysisConfig({ additionalInfo: e.target.value })}
                        />
                        <p className="text-xs text-muted-foreground">Extra information to help with analysis</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Max Retries</label>
                        <Input
                          type="number"
                          min="1"
                          max="5"
                          value={maxRetries}
                          onChange={(e) => setAnalysisConfig({ maxRetries: parseInt(e.target.value) || 1 })}
                        />
                        <p className="text-xs text-muted-foreground">Number of retry attempts for failed requests</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Boost Iterations</label>
                        <Input
                          type="number"
                          min="1"
                          max="10"
                          value={boostIterations}
                          onChange={(e) => setAnalysisConfig({ boostIterations: parseInt(e.target.value) || 5 })}
                        />
                        <p className="text-xs text-muted-foreground">Max iterations for annotation boost analysis</p>
                      </div>
                      <div className="space-y-2">
                        <label className="text-sm font-medium">Boost Search Strategy</label>
                        <select
                          value={boostSearchStrategy}
                          onChange={(e) => setAnalysisConfig({ boostSearchStrategy: e.target.value as 'breadth' | 'depth' })}
                          className="w-full h-10 px-3 rounded-md border border-input bg-background text-sm"
                        >
                          <option value="breadth">Breadth-First</option>
                          <option value="depth">Depth-First</option>
                        </select>
                        <p className="text-xs text-muted-foreground">Search strategy for marker gene analysis</p>
                      </div>
                    </div>
                  )}
                </div>
              </CardContent>
            </Card>

            {/* Start Analysis */}
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">Analysis Control</CardTitle>
              </CardHeader>
              <CardContent className="space-y-4">
                <Button
                  onClick={handleStartAnalysis}
                  onMouseEnter={preloadPipelineModules}
                  onFocus={preloadPipelineModules}
                  disabled={!canStartAnalysis || isRunning}
                  className="w-full"
                  size="lg"
                >
                  <Play className="h-5 w-5 mr-2" />
                  {isRunning ? 'Analysis Running...' : 'Start Pipeline Analysis'}
                </Button>

              </CardContent>
            </Card>
          </div>

          {/* Progress Panel */}
          <div className="space-y-6">
            <ProgressTracker />

            {/* Results Panel */}
            {results && <ResultsViewer />}

            {/* Results Download Panel */}
            {results && results.finalResults && (
              <ErrorBoundary>
                <ResultsDownloader
                  finalResults={results.finalResults}
                  isVisible={!isRunning && results.finalResults}
                />
              </ErrorBoundary>
            )}

            {/* Quick Info */}
            <Card>
              <CardHeader>
                <CardTitle className="text-base flex items-center gap-2">Analysis Info</CardTitle>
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

                {/* Agent Model Configuration */}
                <div className="pt-2 border-t">
                  <div className="mb-2">
                    <span className="text-muted-foreground text-xs font-medium">Agent Models:</span>
                  </div>
                  <div className="space-y-2">
                    <div className="flex justify-between items-center">
                      <span className="text-muted-foreground text-xs flex items-center gap-1"><Search className="h-3 w-3" /> Annotation:</span>
                      <span className="font-medium text-xs">{pipelineModels.annotation.model}</span>
                    </div>
                    <div className="flex justify-between items-center">
                      <span className="text-muted-foreground text-xs flex items-center gap-1"><BarChart3 className="h-3 w-3" /> Scoring:</span>
                      <span className="font-medium text-xs">{pipelineModels.scoring.model}</span>
                    </div>
                    <div className="flex justify-between items-center">
                      <span className="text-muted-foreground text-xs flex items-center gap-1"><Zap className="h-3 w-3" /> Boost:</span>
                      <span className="font-medium text-xs">{pipelineModels.annotationBoost.model}</span>
                    </div>
                  </div>
                </div>

                {uploadedFile && (
                  <>
                    <div className="pt-2 border-t">
                      <div className="flex justify-between">
                        <span className="text-muted-foreground">File:</span>
                        <span className="font-medium">{uploadedFile.name}</span>
                      </div>
                      {fileMetadata && (
                        <>
                          <div className="flex justify-between">
                            <span className="text-muted-foreground">Rows:</span>
                            <span className="font-medium">{fileMetadata.rowCount?.toLocaleString() || 0}</span>
                          </div>
                          <div className="flex justify-between">
                            <span className="text-muted-foreground">Clusters:</span>
                            <span className="font-medium">{fileMetadata.clusterCount || 0}</span>
                          </div>
                          <div className="flex justify-between">
                            <span className="text-muted-foreground">Genes:</span>
                            <span className="font-medium">{fileMetadata.geneCount || 0}</span>
                          </div>
                        </>
                      )}
                    </div>
                  </>
                )}
              </CardContent>
            </Card>
          </div>
        </div>

      {/* Interactive Report Viewer Modal */}
      {results && results.finalResults && (
        <ReportViewerModal
          open={showReportModal}
          onOpenChange={setShowReportModal}
          data={{
            batch: results.finalResults.batchResults?.map((row: any) => ({
              clusterId: row.cluster_id || row.Cluster || row['Cluster ID'] || `Cluster ${row.index || 0}`,
              mainType: row.predicted_cell_type || row.main_cell_type || row['Predicted Cell Type'] || 'Unknown',
              subTypes: row.sub_cell_types || row['Sub Cell Types'] || '',
              mixedTypes: row.possible_mixed_cell_types || row['Mixed Cell Types'] || '',
              markers: row.markers || row.marker_list || row.Markers || '',
              markerCount: row.marker_count || row['Marker Count'] || 0,
              score: row.score || row.quality_score || row.Score,
              tissue: row.tissue || tissue,
              species: row.species || species,
              model: row.model || pipelineModels.annotation.model,
              provider: row.provider || 'openrouter',
              iterations: row.iterations || 1,
              conversationHistory: row.conversation_history || row.conversationHistory || '',
              mergedGrouping1: row.merged_grouping_1 || row['Merged Grouping 1'] || '',
              mergedGrouping2: row.merged_grouping_2 || row['Merged Grouping 2'] || '',
              mergedGrouping3: row.merged_grouping_3 || row['Merged Grouping 3'] || ''
            })) || []
          }}
          title="CASSIA Analysis Report"
        />
      )}
    </ToolPage>
  )
}
