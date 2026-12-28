/**
 * Fused Boost loop, merging, marker lookup and model request rules. No network or real model calls.
 * Run with: pnpm test
 */
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'vitest';
import {
    buildFusedBoostPrompt, extractCheckGenes, extractJsonObject, getTopMarkers, listClusters,
    prepareMarkerTable, runFusedBoost,
} from '@/lib/cassia/fusedBoost';
import { rowsForCluster, splitLabels } from '@/lib/cassia/markerRows';
import { runCASSIABatch } from '@/lib/cassia/runCASSIA_batch';
import { Semaphore } from '@/lib/cassia/semaphore';
import { mergeAnnotations, mergeAnnotationsAll } from '@/lib/cassia/mergingAnnotation';
import { alwaysReasons, omitsTemperature, outputTokenBudget } from '@/lib/cassia/model_params';

const rows = [
    { cluster: '0', gene: 'CD3D', avg_log2FC: '3.2', 'pct.1': '0.91', 'pct.2': '0.04', p_val_adj: '1e-20' },
    { cluster: '0', gene: 'TRAC', avg_log2FC: '2.8', 'pct.1': '0.88', 'pct.2': '0.05', p_val_adj: '1e-18' },
    { cluster: '0', gene: 'MS4A1', avg_log2FC: '-0.4', 'pct.1': '0.02', 'pct.2': '0.31', p_val_adj: '0.01' },
    { cluster: '1', gene: 'MS4A1', avg_log2FC: '3.4', 'pct.1': '0.89', 'pct.2': '0.03', p_val_adj: '1e-24' },
];
const table = prepareMarkerTable(rows);
const final = JSON.stringify({ final_cell_type: 'T cell', final_sub_cell_type: 'CD4 T cell', ranked_sub_cell_types: ['CD8 T cell', 'CD4 T cell'], confidence: 'high', supporting_markers: ['CD3D'] });
const run = (replies, options = {}) => {
    const prompts = [];
    return runFusedBoost({
        table, cluster: '0', context: 'human PBMC', provider: 'openrouter', model: 'm', apiKey: 'k',
        callModel: async prompt => { prompts.push(prompt); return replies.shift(); }, ...options,
    }).then(output => ({ ...output, prompts }));
};

test('queries the marker table before it finishes', async () => {
    const { result, rounds, prompts } = await run(['Likely T cell. <check_genes>CD3D, ms4a1, FOXP3</check_genes>', final]);
    assert.equal(result.final_cell_type, 'T cell');
    assert.deepEqual(result.ranked_sub_cell_types, ['CD4 T cell', 'CD8 T cell']);
    assert.deepEqual(rounds[0].rows.map(r => r.status), ['found', 'found', 'not_found']);
    assert.equal(rounds[0].rows[1].avg_log2FC, -0.4, 'uses the row from the requested cluster');
    assert.match(prompts[1], /FOXP3\t0\tNaN/);
});

test('rejects a result that skipped the marker query', () => assert.rejects(run([final]), /without checking any genes/));

test('asks for a final answer once the rounds are used up', async () => {
    const { prompts } = await run(['<check_genes>CD3D</check_genes>', '<check_genes>TRAC</check_genes>', final], { maxRounds: 2 });
    assert.equal(prompts.length, 3);
    assert.match(prompts[2], /final round/);
});

test('stops when cancelled', () => {
    const controller = new AbortController();
    controller.abort();
    return assert.rejects(run([final], { signal: controller.signal }), { name: 'AbortError' });
});

test('reads Scanpy columns and ranks like the Python package', () => {
    const scanpy = prepareMarkerTable([{ group: '2', names: 'GCG', logfoldchanges: '5', pvals_adj: '0' }]);
    assert.deepEqual(scanpy, [{ gene: 'GCG', cluster: '2', avg_log2FC: 5, p_val_adj: 0 }]);
    assert.deepEqual(listClusters(table), ['0', '1']);
    assert.deepEqual(getTopMarkers(table, '0').map(r => r.gene), ['CD3D', 'TRAC']);
    assert.throws(() => prepareMarkerTable([{ a: 1 }]), /gene column/);
});

test('parses gene requests and wrapped JSON', () => {
    assert.deepEqual(extractCheckGenes('<check_genes>A1, a1 HLA-DRA\nB2</check_genes>'), ['A1', 'HLA-DRA', 'B2']);
    assert.deepEqual(extractJsonObject('Sure:\n```json\n{"a":{"b":"}"}}\n```'), { a: { b: '}' } });
    assert.match(buildFusedBoostPrompt('0', 'human PBMC', ['CD3D']), /Always complete at least one marker-query round/);
});

test('point releases follow the rules of their family', () => {
    for (const m of ['gpt-6.3-astra', 'openai/gpt-6.1-terra', 'claude-opus-5-6', 'anthropic/claude-haiku-5.5']) assert.ok(omitsTemperature(m), m);
    for (const m of ['google/gemini-helium', 'deepseek-flash', 'gpt-4o', 'anthropic/claude-sonnet-4.6']) assert.ok(!omitsTemperature(m), m);
    assert.ok(alwaysReasons('openai/gpt-6.3-astra') && !alwaysReasons('openai/gpt-6-luna'));
    assert.equal(outputTokenBudget('claude-sonnet-5-6', 7000), 16384);
    assert.equal(outputTokenBudget('claude-sonnet-5-6', 256), 256);
    assert.equal(outputTokenBudget('meta-llama/llama-4-maverick', 7000), 7000);
});

test('every model the app selects by default is in the catalogue', () => {
    const settings = JSON.parse(readFileSync(new URL('../public/examples/model_settings.json', import.meta.url)));
    for (const [name, provider] of Object.entries(settings.providers)) {
        if (name === 'custom') continue;
        for (const model of [provider.default_model, ...Object.values(settings.provider_shortcuts[name])]) {
            assert.ok(provider.models[model], `${name}: ${model}`);
        }
    }
});

const annotated = ['10', '2'].map(id => ({ 'True Cell Type': id, 'Predicted Main Cell Type': 'x', 'Predicted Sub Cell Types': 'y' }));

test('merged groupings follow the cluster, not the response order', async () => {
    const callModel = async () => '```json\n{"2": "B cells", "Cluster 10": "T cells"}\n```';
    const merged = await mergeAnnotationsAll({ csvData: annotated, apiKey: 'k', reasoningEffort: 'low', callModel });
    assert.deepEqual(merged.map(r => r.Merged_Grouping_1), ['T cells', 'B cells']);
    assert.deepEqual(merged.map(r => r.Merged_Grouping_3), ['T cells', 'B cells']);
});

test('merging reports a total failure instead of success', () => assert.rejects(
    mergeAnnotations({ csvData: annotated, apiKey: 'k', callModel: async () => { throw new Error('401'); } }), /401/));

test('boost only sees rows of its own cluster', () => {
    assert.deepEqual(rowsForCluster(rows, '1').map(r => [r.gene, r.avg_log2FC]), [['MS4A1', '3.4']]);
    assert.deepEqual(rowsForCluster([{ Cluster: 'Plasma cell ', gene: 'A' }], 'plasma cell').length, 1);
});

test('batch reports why every cluster failed', async () => {
    const run = runCASSIABatch({
        marker: [{ cluster: 'a', markers: 'CD3D, CD3E' }], apiKey: '', provider: 'openrouter', model: 'm',
        tissue: 'blood', species: 'human', maxRetries: 0,
    });
    await assert.rejects(run, /No cluster could be annotated\. .*API key is required/);
});

test('the semaphore never runs more tasks than allowed', async () => {
    const semaphore = new Semaphore(2);
    let running = 0, peak = 0;
    await Promise.all(Array.from({ length: 7 }, async () => {
        await semaphore.acquire();
        peak = Math.max(peak, ++running);
        await new Promise(resolve => setTimeout(resolve, 1));
        running--;
        semaphore.release();
    }));
    assert.equal(peak, 2);
});

test('merges a results file from the Python and R packages', async () => {
    const rows = [{ 'Cluster ID': '0', 'Predicted General Cell Type': 'T cell', 'Predicted Detailed Cell Type': 'CD4, CD8' }];
    const prompts: string[] = [];
    const merged = await mergeAnnotations({ csvData: rows, apiKey: 'k', callModel: async (prompt: string) => { prompts.push(prompt); return '{"0": "Lymphoid"}'; } });
    assert.match(prompts[0], /Cluster 0: General annotation: T cell, Subtype: CD4/);
    assert.equal(merged[0].Merged_Grouping_1, 'Lymphoid');
    await assert.rejects(mergeAnnotations({ csvData: [{ a: 1 }], apiKey: 'k' }), /Cluster ID/);
});

test('keeps commas inside brackets when splitting cell types', () => {
    assert.deepEqual(splitLabels('Enteric glia (mature, PLP1+), Schwann cell'), ['Enteric glia (mature, PLP1+)', 'Schwann cell']);
    assert.deepEqual(splitLabels('A (x, B'), ['A (x', 'B']);
});
