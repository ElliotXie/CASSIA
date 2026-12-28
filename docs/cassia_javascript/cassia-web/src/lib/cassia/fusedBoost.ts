import type { CallModel, ChatMessage, Row } from './types'
import { splitLabels } from './markerRows'
/**
 * Fused Boost: annotate one cluster while querying its full marker table.
 *
 * JavaScript port of CASSIA_python/CASSIA/agents/annotation_boost/fused_annotation_boost.py.
 * Prompts must stay identical to build_fused_boost_prompt (v2-compact) and
 * build_boost_followup_prompt; test/agents.test.mjs checks the loop.
 */

const COLUMN_ALIASES: Record<string, string> = {
    group: 'cluster',
    names: 'gene',
    logfoldchanges: 'avg_log2FC',
    pvals: 'p_val',
    pvals_adj: 'p_val_adj',
};
const GENE_COLUMNS = ['gene', 'Gene', 'GENE'];
const CLUSTER_COLUMNS = ['cluster', 'Cluster', 'Cluster ID', 'ident', 'seurat_clusters'];
const STAT_COLUMNS = ['avg_log2FC', 'pct.1', 'pct.2', 'p_val_adj', 'p_val'];
const MAX_OUTPUT_TOKENS = 16384;

export function buildFusedBoostPrompt(cluster: string, context: string, topMarkers: string[]) {
    return `CASSIA ACTIVE-EVIDENCE EXTENSION

You are the primary annotator in a fused Annotation Boost session. No prior annotation is available or trusted.
Perform a preliminary annotation from the supplied markers, while actively querying the full
target-vs-rest marker table whenever the supplied top-ranked markers do not decisively distinguish
the leading hypotheses.

Cluster: ${cluster}
Dataset context: ${context}
Top ranked markers from the raw differential expression table:
${topMarkers.join(', ')}

Active-evidence workflow:
1. Analyze functional markers, cell-type markers, general type, and top-three subtypes.
2. Use a breadth-first strategy: maintain up to three plausible cell-type or state hypotheses, then choose decisive positive and negative markers that separate them.
3. Consider mixed populations, doublets, transitional states, and ambient RNA only when supported by coherent evidence.
4. Request local marker statistics using exactly:
<check_genes>GENE1,GENE2,GENE3</check_genes>
5. There is no numerical gene cap. Request every gene needed for a decisive comparison, while keeping each panel hypothesis-driven rather than exhaustive. Use official gene symbols and include both confirming and refuting markers where useful.
6. Evidence boundary: do not inspect the filesystem or workspace, run shell/browser tools, or invent query results. The only valid evidence is the ranked markers in this prompt and statistics explicitly returned by CASSIA after a <check_genes> request. After requesting genes, stop and wait; never simulate the results in the same response.
7. Always complete at least one marker-query round before finalizing. After each result, refine, retain, or pivot; do not repeat genes unnecessarily.
8. When the evidence is sufficient, return only one valid JSON object with this exact schema:
{
  "final_cell_type": "general cell type",
  "final_sub_cell_type": "most likely specific subtype or state",
  "ranked_sub_cell_types": ["most likely", "second", "third"],
  "possible_mixed_cell_types": [],
  "confidence": "low|medium|high",
  "changed_from_original": null,
  "checked_genes": ["GENE1", "GENE2"],
  "supporting_markers": ["GENE1", "GENE2"],
  "refuting_markers": ["GENE3"],
  "alternatives": ["alternative if confidence is not high"],
  "evidence": "concise evidence based on ranked and queried marker statistics",
  "recommended_next_steps": "optional next validation step"
}

Start with the original CASSIA preliminary analysis and the first targeted <check_genes> request.
Do not output final JSON before receiving marker-query results.
`;
}

export function buildFollowupPrompt(transcript: string, queryText: string, isFinalRound: boolean) {
    const instruction = isFinalRound
        ? 'You are at the final round. Return only the final JSON object now.'
        : 'Continue the boost analysis. Either request another <check_genes> list or return the final JSON object.';
    const querySection = queryText ? `\nLatest CASSIA marker query results:\n${queryText}\n` : '';
    return `Continue this CASSIA annotation boost session.

Transcript so far:
${transcript}
${querySection}
${instruction}

Remember:
- Use <check_genes>GENE1,GENE2</check_genes> for more local marker checks.
- Do not inspect files or use tools yourself; only use marker statistics explicitly returned in this prompt.
- If requesting genes, stop after the <check_genes> request and wait for CASSIA results.
- Final output must be one valid JSON object only, with no markdown fences or commentary.
`;
}

/** Rename Scanpy columns and check that the table can be used. */
export function prepareMarkerTable(rows: Row[]): MarkerRow[] {
    if (!rows?.length) throw new Error('The marker file has no rows');
    const headers = Object.keys(rows[0]);
    const pick = (names: any[], scanpyName: string, label: string) => {
        const found = names.find((n) => headers.includes(n)) || (headers.includes(scanpyName) ? scanpyName : null);
        if (!found) throw new Error(`Could not find a ${label} column. Columns in this file: ${headers.filter(Boolean).join(', ')}`);
        return found;
    };
    const geneColumn = pick(GENE_COLUMNS, 'names', 'gene');
    const clusterColumn = pick(CLUSTER_COLUMNS, 'group', 'cluster');

    return rows.map((row) => {
        const out: MarkerRow = { gene: String(row[geneColumn] ?? '').trim(), cluster: String(row[clusterColumn] ?? '').trim() };
        for (const header of headers) {
            const column = COLUMN_ALIASES[header] || header;
            if (!STAT_COLUMNS.includes(column)) continue;
            const raw = row[header];
            const value = raw === '' || raw === null || raw === undefined ? NaN : Number(raw);
            if (Number.isFinite(value)) out[column] = value;
        }
        return out;
    }).filter((row) => row.gene && row.cluster);
}

export function listClusters(table: MarkerRow[]) {
    return [...new Set(table.map((row) => row.cluster))];
}

/** Same filters and ranking as get_cluster_top_markers in Python. */
export function getTopMarkers(table: MarkerRow[], cluster: string | number, count = 50) {
    const rows = table.filter((row) => row.cluster === String(cluster));
    if (!rows.length) throw new Error(`No marker rows found for cluster "${cluster}"`);
    const has = (column: string) => rows.some((row) => column in row);
    const hasFC = has('avg_log2FC'), hasP = has('p_val_adj'), hasPct1 = has('pct.1'), hasPct2 = has('pct.2');
    const passing = rows.filter((row) =>
        (!hasP || row.p_val_adj < 0.05) &&
        (!hasFC || row.avg_log2FC > 0.25) &&
        (!hasPct1 || row['pct.1'] >= 0.1 || (hasPct2 && row['pct.2'] >= 0.1))
    );
    const ranked = passing.length ? passing : [...rows];
    if (hasFC) ranked.sort((a, b) => (b.avg_log2FC ?? -Infinity) - (a.avg_log2FC ?? -Infinity));
    return ranked.slice(0, count);
}

export function extractCheckGenes(text: string) {
    const genes = [];
    const seen = new Set();
    for (const [, block] of text.matchAll(/<check_genes>\s*([^<>]*?)\s*<\/check_genes>/gi)) {
        for (const gene of block.split(/[,\s]+/)) {
            if (!/^[A-Za-z][A-Za-z0-9._-]*$/.test(gene) || seen.has(gene.toUpperCase())) continue;
            seen.add(gene.toUpperCase());
            genes.push(gene);
        }
    }
    return genes;
}

export function queryGenes(table: MarkerRow[], cluster: string | number, genes: string[]): QueriedRow[] {
    return genes.flatMap((gene): QueriedRow[] => {
        const matches = table.filter((row) => row.cluster === String(cluster) && row.gene.toUpperCase() === gene.toUpperCase());
        return matches.length
            ? matches.map((row) => ({ ...row, status: 'found' as const }))
            : [{ gene, cluster: String(cluster), status: 'not_found' }];
    });
}

function formatQuery(rows: Row[]) {
    const columns = ['gene', 'cluster', ...STAT_COLUMNS.filter(c => rows.some((row) => c in row)), 'status'];
    return [columns.join('\t'), ...rows.map((row) => columns.map(c => row[c] ?? 'NaN').join('\t'))].join('\n');
}

/** Return the longest valid JSON object in a model response. */
export function extractJsonObject(text: string): Row | null {
    let best: Row | null = null;
    let bestLength = 0;
    const consider = (candidate: string) => {
        try {
            const value = JSON.parse(candidate);
            if (!value || typeof value !== 'object' || Array.isArray(value)) return;
            const length = JSON.stringify(value).length;
            if (length > bestLength) [best, bestLength] = [value, length];
        } catch { /* not JSON; keep looking */ }
    };
    consider(text.trim());
    for (let start = text.indexOf('{'); start !== -1; start = text.indexOf('{', start + 1)) {
        let depth = 0, inString = false, escaped = false;
        for (let i = start; i < text.length; i++) {
            const c = text[i];
            if (inString) {
                if (escaped) escaped = false;
                else if (c === '\\') escaped = true;
                else if (c === '"') inString = false;
            } else if (c === '"') inString = true;
            else if (c === '{') depth++;
            else if (c === '}' && --depth === 0) {
                consider(text.slice(start, i + 1));
                break;
            }
        }
    }
    if (!best) throw new Error('The model did not return a valid JSON result');
    return best;
}

const toText = (value: unknown): string => value === null || value === undefined ? '' : typeof value === 'object' ? JSON.stringify(value) : String(value).trim();

function toList(value: unknown): string[] {
    const items = Array.isArray(value) ? value : typeof value === 'string' ? splitLabels(value) : value ? [value] : [];
    const seen = new Set();
    return items.map(toText).filter(item => item && !seen.has(item.toLowerCase()) && seen.add(item.toLowerCase()));
}

export function normalizeResult(payload: Row, cluster: string) {
    const main = toText(payload.main_cell_type) || toText(payload.final_cell_type);
    if (!main) throw new Error('The result has no main cell type');
    const listed = [payload.ranked_sub_cell_types, payload.sub_cell_types].map(toList).find(list => list.length) || [];
    const top = toText(payload.final_sub_cell_type) || listed[0] || '';
    return {
        cluster: String(cluster),
        final_cell_type: main,
        final_sub_cell_type: top,
        ranked_sub_cell_types: top ? [top, ...listed.filter(item => item.toLowerCase() !== top.toLowerCase())] : [],
        possible_mixed_cell_types: toList(payload.possible_mixed_cell_types),
        confidence: toText(payload.confidence),
        checked_genes: toList(payload.checked_genes),
        supporting_markers: toList(payload.supporting_markers),
        refuting_markers: toList(payload.refuting_markers),
        alternatives: toList(payload.alternatives),
        evidence: toText(payload.evidence),
        recommended_next_steps: toText(payload.recommended_next_steps),
    };
}

/**
 * Run Fused Boost for one cluster.
 *
 * @param {object} options
 * @param {object[]} options.table - Output of prepareMarkerTable
 * @param {string} options.cluster
 * @param {string} options.context - For example "human large intestine"
 * @param {string} options.provider - Provider name, or a custom base URL
 * @param {string} options.model
 * @param {string} options.apiKey
 * @param {string | null} [options.reasoningEffort]
 * @param {number} [options.maxRounds=5]
 * @param {(event: {type: string, round: number, entry?: any}) => void} [options.onProgress]
 * @param {AbortSignal | null} [options.signal]
 * @param {Function | null} [options.callModel] - Replaces callLLM in tests
 */
/** A marker row with the columns the prompts rely on; other columns are kept as they are. */
export type MarkerRow = Row & { gene: string; cluster: string }
export type QueriedRow = MarkerRow & { status: 'found' | 'not_found' }
export interface QueryRound { reasoning: string; rows: QueriedRow[] }
export interface FusedBoostOptions {
    table: MarkerRow[]; cluster: string; context: string; provider: string; model: string; apiKey: string
    reasoningEffort?: string | null; maxRounds?: number; signal?: AbortSignal | null
    onProgress?: (event: { type: string; round: number; entry?: QueryRound }) => void
    callModel?: CallModel | null
}

export async function runFusedBoost({
    table, cluster, context, provider, model, apiKey, reasoningEffort = null,
    maxRounds = 5, onProgress = () => {}, signal = null, callModel = null,
}: FusedBoostOptions) {
    if (maxRounds < 1) throw new Error('At least one round is required');
    const callLLM = callModel || (await import('./llm_utils')).callLLM;
    const topMarkers = getTopMarkers(table, cluster);
    const messages: ChatMessage[] = [];
    const rounds: QueryRound[] = [];
    const checked: string[] = [];
    const seen = new Set<string>();
    let queryText = '';

    const ask = async (prompt: string) => {
        signal?.throwIfAborted();
        onProgress({ type: 'thinking', round: rounds.length + 1 });
        messages.push({ role: 'USER', content: prompt });
        const reply = await callLLM(
            prompt, provider, model, apiKey, 0, MAX_OUTPUT_TOKENS, null, null,
            reasoningEffort && reasoningEffort !== 'none' ? { effort: reasoningEffort } : null, signal
        );
        if (!reply) throw new Error('The model returned an empty response. Try lower reasoning effort or another model.');
        messages.push({ role: 'ASSISTANT', content: reply });
        return reply;
    };
    const followup = (isFinal: boolean) => buildFollowupPrompt(
        messages.map(m => `## ${m.role}\n${m.content}`).join('\n\n'), queryText, isFinal
    );
    const finish = (reply: string) => {
        const result = normalizeResult(extractJsonObject(reply) ?? {}, cluster);
        result.checked_genes = toList([...checked, ...result.checked_genes]);
        return { result, rounds, topMarkers, messages };
    };

    for (let round = 1; round <= maxRounds; round++) {
        const reply = await ask(round === 1
            ? buildFusedBoostPrompt(cluster, context, topMarkers.map((row) => row.gene))
            : followup(round === maxRounds));
        const genes = extractCheckGenes(reply).filter(gene => !seen.has(gene.toUpperCase()));
        if (!genes.length) {
            if (!rounds.length) throw new Error('The model tried to finish without checking any genes. Run it again or choose another model.');
            return finish(reply);
        }
        genes.forEach(gene => { seen.add(gene.toUpperCase()); checked.push(gene); });
        const rows = queryGenes(table, cluster, genes);
        queryText = formatQuery(rows);
        const entry = { reasoning: reply.replace(/<check_genes>[\s\S]*?<\/check_genes>/gi, '').trim(), rows };
        rounds.push(entry);
        onProgress({ type: 'round', round: rounds.length, entry });
    }

    const last = await ask(followup(true));
    if (extractCheckGenes(last).length) throw new Error('The model asked for more genes after the final round. Increase the number of rounds and run it again.');
    return finish(last);
}
