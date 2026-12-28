import type { ReasoningEffort } from '../config/model-presets'

/** One line of a CSV file, or any other record whose columns are only known at run time. */
// eslint-disable-next-line @typescript-eslint/no-explicit-any
export type Row = Record<string, any>

export interface ChatMessage { role: string; content: string }

export interface ReasoningConfig { effort?: string; max_tokens?: number; exclude?: boolean; enabled?: boolean }

export type Log = (message: string) => void

/** Same arguments as callLLM. Tests pass their own version. */
export type CallModel = (
  prompt: string, provider?: string, model?: string | null, apiKey?: string | null, temperature?: number, maxTokens?: number,
  systemPrompt?: string | null, additionalParams?: Row | null, reasoningConfig?: ReasoningConfig | null, signal?: AbortSignal | null,
) => Promise<string>

/** Which model runs one step of the pipeline. */
export interface ModelChoice { provider: string; model: string; reasoningEffort?: ReasoningEffort | null }

/** [role, text] */
export type AnnotationTurn = [string, string]

export interface AnnotationIteration {
  iteration?: number
  annotation?: AnnotationTurn[]
  validation_result?: string
  validation_passed?: boolean
  role?: string
  content?: string
}

export interface ConversationHistory { all_iterations: AnnotationIteration[]; final_result: Row; input_data: Row }

export interface ClusterResult { analysis_result: Row; conversation_history: ConversationHistory; iterations: number }

export interface FileContent { filename: string; content: string; type: string; size: number }

interface CsvContent { filename: string; content: string; headers: string[]; data: string[][] }

export interface BatchResult {
  total_clusters: number
  successful_analyses: number
  failed_analyses: number
  config: Row
  csv_data: { full: CsvContent; summary: CsvContent }
  html_report: FileContent
  results: Record<string, ClusterResult>
}

export interface ScoringResult {
  results: Row[]
  csvContent: string
  totalRows: number
  processedRows: number
  alreadyScored: number
  totalProcessed: number
  averageScore: number
  highQuality: number
}

export interface LowScoreCluster { cellType: string; score: number; predictedType: string; markers: string; conversationHistory: string }

export interface BoostResult {
  error?: string
  conversation?: string
  messages?: ChatMessage[]
  summaryReport?: string
  cluster?: string
  originalScore?: number
}

export interface PipelineConfig {
  marker: Row[]
  outputName?: string
  tissue?: string
  species?: string
  models?: { annotation: ModelChoice; scoring: ModelChoice; annotationBoost: ModelChoice }
  scoreThreshold?: number
  maxWorkers?: number
  maxRetries?: number
  additionalInfo?: string
  boostIterations?: number
  boostSearchStrategy?: string
  mergeAnnotations?: boolean
  apiKey: string
  /** Kept with the config for the report; each step uses its own provider. */
  provider?: string
  customBaseUrl?: string | null
  onProgress?: ((progress: PipelineProgress) => void) | null
  onLog?: Log | null
  onComplete?: ((results: PipelineResult) => void) | null
  onError?: ((error: Error) => void) | null
}

export interface PipelineProgress {
  step: string
  progress: number
  totalSteps: number
  completedSteps: number
  logs: { timestamp: string; message: string }[]
  results: PipelineResults
  lowScoreClusters: LowScoreCluster[]
  isRunning: boolean
}

/** What each step has produced so far. */
export interface PipelineResults {
  annotation?: BatchResult
  scoring?: ScoringResult
  merged?: Record<string, Row>
  boost?: Record<string, BoostResult>
  reports?: Row
  htmlReport?: string
  final?: PipelineResult
}

export interface DownloadUrls {
  individual: Record<string, { url: string; filename: string; size: number; type: string }>
  blobs: Blob[]
}

export interface PipelineResult {
  summary: {
    outputName: string; tissue: string; species: string; timestamp: string
    totalFiles: number; totalClusters: number; lowScoreClusters: number
  }
  files: {
    annotation: FileContent | null
    scoring: FileContent | null
    reports: Record<string, FileContent>
    boost: Record<string, FileContent>
  }
  downloadUrls: DownloadUrls | Record<string, never>
  rawScoringData?: Row[]
  metadata: Row
}
