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
