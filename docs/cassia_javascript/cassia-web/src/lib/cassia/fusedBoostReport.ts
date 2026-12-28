import type { runFusedBoost } from './fusedBoost'

type FusedBoostOutput = Awaited<ReturnType<typeof runFusedBoost>>

/** Standalone HTML report for a Fused Boost run. All run content is escaped. */

const escape = (value: unknown) => String(value ?? '').replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);
const list = (items: string[]) => items.length ? `<p class="genes">${items.map(escape).join(', ')}</p>` : '<p class="dim">None</p>';

export function formatStat(value: number | null | undefined, column: string) {
    if (value === undefined || value === null || Number.isNaN(value)) return '';
    if (column.startsWith('p_val') && value !== 0 && Math.abs(value) < 0.001) return value.toExponential(2);
    return String(Number(value.toFixed(3)));
}

export const QUERY_COLUMNS = ['avg_log2FC', 'pct.1', 'pct.2', 'p_val_adj'];

export function buildFusedBoostReport({ result, rounds, topMarkers }: FusedBoostOutput, { provider, model, context }: { provider: string; model: string; context: string }) {
    const section = (title: string, body: string) => `<section><h2>${title}</h2>${body}</section>`;
    const evidence = rounds.map((round, i) => `<h3>Query round ${i + 1}</h3><p class="pre">${escape(round.reasoning)}</p>
<div class="scroll"><table><thead><tr><th>gene</th>${QUERY_COLUMNS.map(c => `<th>${c}</th>`).join('')}</tr></thead><tbody>${round.rows.map((row) => `<tr><td><i>${escape(row.gene)}</i></td>${row.status === 'found'
        ? QUERY_COLUMNS.map(c => `<td>${formatStat(row[c], c)}</td>`).join('')
        : `<td colspan="${QUERY_COLUMNS.length}" class="dim">not found</td>`}</tr>`).join('')}</tbody></table></div>`).join('');

    return `<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Fused Boost: cluster ${escape(result.cluster)}</title>
<style>body{margin:0;color:#1b2a30;background:#fff;font:17px/1.6 "Source Sans 3",system-ui,sans-serif}main{max-width:860px;margin:auto;padding:40px 20px}h1,h2,h3{color:#0b3b4c;font-family:"Source Serif 4",Georgia,serif;font-weight:500;line-height:1.15}h1{font-size:38px;margin:0 0 6px}h2{font-size:25px;margin:0 0 10px}h3{font-size:19px;margin:24px 0 6px}section{border-top:1px solid #d5dde0;padding:26px 0}.dim{color:#55666e}.genes{font-style:italic}.pre{white-space:pre-wrap;overflow-wrap:anywhere}.scroll{overflow-x:auto}table{width:100%;border-collapse:collapse;font-size:15px}th,td{text-align:right;padding:7px 0 7px 14px;border-top:1px solid #d5dde0}th:first-child,td:first-child{text-align:left;padding-left:0}</style></head><body><main>
<h1>${escape(result.final_cell_type)}</h1><p><b>${escape(result.final_sub_cell_type)}</b></p>
<p class="dim">Cluster ${escape(result.cluster)}, ${escape(context)}. Confidence: ${escape(result.confidence || 'not given')}. Model: ${escape(model)} (${escape(provider)}). CASSIA Fused Boost.</p>
${section('Why this call', `<p class="pre">${escape(result.evidence)}</p><h3>Supporting markers</h3>${list(result.supporting_markers)}<h3>Refuting markers</h3>${list(result.refuting_markers)}`)}
${section('Ranked subtypes', `<ol>${result.ranked_sub_cell_types.map((t) => `<li>${escape(t)}</li>`).join('')}</ol><h3>Alternatives</h3>${list(result.alternatives)}<h3>Possible mixed cell types</h3>${list(result.possible_mixed_cell_types)}`)}
${section('Marker queries', evidence)}
${result.recommended_next_steps ? section('Suggested next step', `<p>${escape(result.recommended_next_steps)}</p>`) : ''}
${section('Top markers supplied', list(topMarkers.map((row) => row.gene)))}
</main></body></html>`;
}
