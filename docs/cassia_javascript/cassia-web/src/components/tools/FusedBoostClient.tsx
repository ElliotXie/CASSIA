import { ToolPage } from '@/components/layout/ToolPage'
import { useEffect, useRef, useState } from 'react'
import { useDropzone } from 'react-dropzone'
import { AgentModelSelector } from '@/components/AgentModelSelector'
import { LoadApiKeysButton } from '@/components/LoadApiKeysButton'
import { useApiKeyStore, type Provider } from '@/lib/stores/api-key-store'
import { useAuthStore } from '@/lib/stores/auth-store'
import { AGENT_DEFAULTS } from '@/lib/config/model-data'
import type { ReasoningEffort } from '@/lib/config/model-presets'
import { listClusters, prepareMarkerTable, runFusedBoost, type MarkerRow, type QueryRound } from '@/lib/cassia/fusedBoost'
import { buildFusedBoostReport, formatStat, QUERY_COLUMNS } from '@/lib/cassia/fusedBoostReport'

type Output = Awaited<ReturnType<typeof runFusedBoost>>

const primary = 'inline-flex min-h-12 items-center justify-center rounded bg-ink px-6 font-semibold text-white hover:bg-ink-hover disabled:cursor-not-allowed disabled:opacity-45'
const secondary = 'inline-flex min-h-11 items-center justify-center rounded border border-ink bg-white px-4 font-semibold text-ink hover:bg-pale'
const field = 'min-h-11 w-full rounded border border-line bg-white px-3 text-base text-foreground'
const heading = 'text-2xl font-medium text-ink'

function save(content: string, type: string, name: string) {
  const url = URL.createObjectURL(new Blob([content], { type }))
  const link = Object.assign(document.createElement('a'), { href: url, download: name })
  link.click()
  URL.revokeObjectURL(url)
}

export default function FusedBoostClient() {
  const { getApiKey, provider: savedProvider, selectedCustomPreset } = useApiKeyStore()
  const { isAuthenticated } = useAuthStore()
  const [provider, setProvider] = useState<Provider>('openrouter')
  const [model, setModel] = useState<string>(AGENT_DEFAULTS.openrouter.annotation_boost.model)
  const [customBaseUrl, setCustomBaseUrl] = useState('')
  const [reasoningEffort, setReasoningEffort] = useState<ReasoningEffort | null>(null)
  const [apiKey, setApiKey] = useState('')

  const [table, setTable] = useState<MarkerRow[]>([])
  const [fileName, setFileName] = useState('')
  const [cluster, setCluster] = useState('')
  const [context, setContext] = useState('')
  const [maxRounds, setMaxRounds] = useState(5)

  const [running, setRunning] = useState(false)
  const [error, setError] = useState('')
  const [rounds, setRounds] = useState<QueryRound[]>([])
  const [output, setOutput] = useState<Output | null>(null)
  const controller = useRef<AbortController | null>(null)

  useEffect(() => { setProvider(savedProvider) }, [savedProvider])
  useEffect(() => { setApiKey(getApiKey(provider)) }, [provider, selectedCustomPreset, getApiKey])
  useEffect(() => () => controller.current?.abort(), [])

  const loadFile = async (source: File | string, name: string) => {
    setError('')
    try {
      const { default: Papa } = await import('papaparse')
      const text = typeof source === 'string' ? source : await source.text()
      const rows = prepareMarkerTable(Papa.parse(text, { header: true, skipEmptyLines: true }).data as Record<string, string>[])
      setTable(rows)
      setFileName(name)
      setCluster(listClusters(rows)[0])
      setRounds([])
      setOutput(null)
    } catch (e) {
      setTable([])
      setFileName('')
      setError(`Could not read ${name}. ${(e as Error).message}`)
    }
  }

  const loadExample = async () => {
    const response = await fetch('/examples/batch_raw_seurat_example.csv')
    if (!response.ok) return setError('Could not load the example file. Try again.')
    await loadFile(await response.text(), 'batch_raw_seurat_example.csv')
    setContext('Human large intestine')
  }

  const { getRootProps, getInputProps, isDragActive } = useDropzone({
    onDrop: ([file]) => { if (file) loadFile(file, file.name) },
    accept: { 'text/csv': ['.csv'] },
    multiple: false,
  })

  const run = async () => {
    controller.current = new AbortController()
    setRunning(true)
    setError('')
    setRounds([])
    setOutput(null)
    try {
      setOutput(await runFusedBoost({
        table, cluster, context, model, apiKey, reasoningEffort, maxRounds,
        provider: provider === 'custom' ? customBaseUrl : provider,
        signal: controller.current.signal,
        onProgress: event => {
          const { entry } = event
          if (entry) setRounds(previous => [...previous, entry])
        },
      }) as Output)
    } catch (e) {
      if (!controller.current.signal.aborted) setError((e as Error).message)
    } finally {
      setRunning(false)
    }
  }

  const clusters = listClusters(table)
  const missing = !table.length ? 'Add a marker file to start.'
    : !context.trim() ? 'Enter the species and tissue.'
    : !apiKey ? 'Enter an API key.'
    : provider === 'custom' && !customBaseUrl ? 'Enter the base URL of your provider.' : ''
  const result = output?.result
  const reportName = `fused_boost_${cluster.replace(/[^\w-]+/g, '_')}`

  return (
    <ToolPage title="Fused Boost" description="Annotate one cluster from scratch. The agent proposes cell types, checks the genes that separate them in your full marker table, then makes the call.">
        <div className="grid gap-12 lg:grid-cols-[minmax(0,5fr)_minmax(0,6fr)]">
          <div className="space-y-9">
            <section className="space-y-4">
              <div className="flex flex-wrap items-center justify-between gap-3">
                <h2 className={heading}>Your data</h2>
                <button type="button" className={secondary} onClick={loadExample} disabled={running}>Load example</button>
              </div>
              <div {...getRootProps()} className={`cursor-pointer rounded border-2 border-dashed px-5 py-7 text-center ${isDragActive ? 'border-brand bg-pale' : 'border-line hover:bg-wash'}`}>
                <input {...getInputProps()} aria-label="Marker file" />
                {fileName
                  ? <p><b className="break-all">{fileName}</b><br />{table.length.toLocaleString()} rows, {clusters.length} clusters</p>
                  : <p><b>Choose a marker file</b> or drop it here<br />Unfiltered CSV from FindAllMarkers or Scanpy</p>}
              </div>
              {clusters.length > 0 && (
                <label className="block font-semibold">Cluster
                  <select id="fused-cluster" className={`${field} mt-1 font-normal`} value={cluster} onChange={e => setCluster(e.target.value)} disabled={running}>
                    {clusters.map(name => <option key={name}>{name}</option>)}
                  </select>
                </label>
              )}
              <label className="block font-semibold">Species and tissue
                <input id="fused-context" className={`${field} mt-1 font-normal`} value={context} onChange={e => setContext(e.target.value)} placeholder="Human large intestine" />
              </label>
              <label className="block font-semibold">Maximum query rounds
                <select id="fused-rounds" className={`${field} mt-1 font-normal`} value={maxRounds} onChange={e => setMaxRounds(Number(e.target.value))}>
                  {[2, 3, 4, 5, 6, 8].map(n => <option key={n}>{n}</option>)}
                </select>
              </label>
            </section>

            <section className="space-y-4">
              <AgentModelSelector
                title="Model"
                provider={provider}
                model={model}
                onProviderChange={setProvider}
                onModelChange={setModel}
                customBaseUrl={customBaseUrl}
                onCustomBaseUrlChange={setCustomBaseUrl}
                reasoningEffort={reasoningEffort}
                onReasoningEffortChange={setReasoningEffort}
              />
              <label className="block font-semibold">API key
                <input id="fused-api-key" type="password" autoComplete="off" className={`${field} mt-1 font-normal`} value={apiKey} onChange={e => setApiKey(e.target.value)} />
              </label>
              {isAuthenticated && <LoadApiKeysButton className="w-full" onSuccess={() => setApiKey(useApiKeyStore.getState().getApiKey(provider))} />}
            </section>

            <div>
              {running
                ? <button type="button" className={`${secondary} min-h-12 w-full`} onClick={() => controller.current?.abort()}>Stop</button>
                : <button type="button" className={`${primary} w-full`} onClick={run} disabled={!!missing}>Run Fused Boost</button>}
              {missing && !running && <p className="mt-2 text-dim">{missing}</p>}
            </div>
          </div>

          <div className="min-w-0 space-y-8" aria-live="polite">
            {error && <p role="alert" className="break-words border-l-4 border-[#b3261e] bg-[#fdf1f0] px-5 py-4">{error}</p>}

            {result && (
              <section className="bg-pale p-6">
                <h2 className="text-3xl font-medium text-ink">{result.final_cell_type}</h2>
                <p className="mt-1 font-semibold">{result.final_sub_cell_type}</p>
                <p className="mt-4 whitespace-pre-wrap">{result.evidence}</p>
                <dl className="mt-5 grid grid-cols-[8rem_minmax(0,1fr)] gap-x-4 gap-y-2">
                  <dt>Confidence</dt><dd className="font-semibold capitalize">{result.confidence || 'Not given'}</dd>
                  <dt>Supporting</dt><dd className="italic">{result.supporting_markers.join(', ') || 'None'}</dd>
                  <dt>Refuting</dt><dd className="italic">{result.refuting_markers.join(', ') || 'None'}</dd>
                  <dt>Subtypes</dt><dd><ol className="list-inside list-decimal">{result.ranked_sub_cell_types.map(name => <li key={name}>{name}</li>)}</ol></dd>
                  {result.recommended_next_steps && <><dt>Next step</dt><dd>{result.recommended_next_steps}</dd></>}
                </dl>
                <div className="mt-6 flex flex-wrap gap-3">
                  <button type="button" className={primary} onClick={() => save(buildFusedBoostReport(output, { provider, model, context }), 'text/html', `${reportName}.html`)}>Download report</button>
                  <button type="button" className={secondary} onClick={() => save(JSON.stringify(result, null, 2), 'application/json', `${reportName}.json`)}>Download JSON</button>
                </div>
              </section>
            )}

            {(running || rounds.length > 0) && (
              <section>
                <h2 className={heading}>Marker queries</h2>
                {rounds.map((round, i) => (
                  <details key={i} open={i === rounds.length - 1} className="mt-4 border-t border-line pt-4">
                    <summary className="cursor-pointer font-semibold">Round {i + 1}: {round.rows.length} genes checked</summary>
                    <div className="mt-3 overflow-x-auto">
                      <table className="w-full text-right text-[15px] tabular-nums">
                        <thead><tr className="text-dim"><th className="py-2 text-left font-medium">gene</th>{QUERY_COLUMNS.map(c => <th key={c} className="py-2 pl-4 font-medium">{c}</th>)}</tr></thead>
                        <tbody>{round.rows.map((row, j) => (
                          <tr key={j} className="border-t border-line">
                            <td className="py-2 text-left italic">{row.gene}</td>
                            {row.status === 'found'
                              ? QUERY_COLUMNS.map(c => <td key={c} className="py-2 pl-4">{formatStat(row[c], c)}</td>)
                              : <td colSpan={QUERY_COLUMNS.length} className="py-2 pl-4 text-dim">not found</td>}
                          </tr>))}</tbody>
                      </table>
                    </div>
                    <p className="mt-4 whitespace-pre-wrap break-words text-base">{round.reasoning}</p>
                  </details>
                ))}
                {running && <p className="mt-4 text-dim">{rounds.length ? 'Reading the statistics…' : 'Studying the top markers…'}</p>}
              </section>
            )}

            {!running && !rounds.length && !error && (
              <section className="border-t-2 border-ink pt-5">
                <h2 className={heading}>Results appear here</h2>
                <p className="mt-2">You’ll see each gene the agent checks as it works, then the final cell type with supporting and refuting markers.</p>
                <p className="mt-3">Use the unfiltered marker file. If genes were removed earlier, the agent can’t find them.</p>
              </section>
            )}
          </div>
        </div>
    </ToolPage>
  )
}
