import type { Row } from './types'
const CLUSTER_COLUMNS = ['cluster', 'celltype', 'cell_type', 'cell type', 'cell_cluster', 'group'];

/**
 * Marker rows that belong to one cluster. The same gene appears once per cluster
 * in a FindAllMarkers table, so looking a gene up in the whole table can return
 * another cluster's statistics.
 */
export function rowsForCluster(marker: Row[], cluster: string) {
    if (!Array.isArray(marker) || !marker.length) return marker;
    const column = Object.keys(marker[0]).find(key => CLUSTER_COLUMNS.includes(key.trim().toLowerCase()));
    if (!column) return marker;
    const wanted = String(cluster).trim().toLowerCase();
    return marker.filter(row => String(row[column] ?? '').trim().toLowerCase() === wanted);
}

/** Annotation columns as this site names them, and as the Python and R packages do. */
const RESULT_COLUMNS = {
    cluster: ['True Cell Type', 'Cluster ID'],
    general_annotation: ['Predicted Main Cell Type', 'Predicted General Cell Type'],
    subtype_annotation: ['Predicted Sub Cell Types', 'Predicted Detailed Cell Type'],
};

/** Find the annotation columns of a CASSIA results row; throws when one is missing. */
export function resultColumns(row: Row | undefined) {
    const find = (names: string[]) => {
        const name = names.find(candidate => row && candidate in row);
        if (!name) {
            throw new Error(`Required column not found: ${names.join(' or ')}. Available columns: ${Object.keys(row ?? {}).join(', ')}`);
        }
        return name;
    };
    return {
        cluster: find(RESULT_COLUMNS.cluster),
        general_annotation: find(RESULT_COLUMNS.general_annotation),
        subtype_annotation: find(RESULT_COLUMNS.subtype_annotation),
    };
}

/** Split a comma-separated list of cell types, leaving commas inside brackets alone. */
export function splitLabels(text: string): string[] {
    const parts = [''];
    let depth = 0;
    for (const char of text) {
        if ('([{'.includes(char)) depth++;
        else if (')]}'.includes(char) && --depth < 0) break;
        if (char === ',' && depth === 0) parts.push('');
        else parts[parts.length - 1] += char;
    }
    return (depth === 0 ? parts : text.split(',')).map(part => part.trim());
}
