import React, { useState, useMemo } from 'react'
import { Calendar, Layers, ChevronDown, ChevronUp, FileText } from 'lucide-react'
import { Button } from '@/components/ui/button'
import {
  Dialog,
  DialogContent,
  DialogHeader,
  DialogTitle,
} from '@/components/ui/dialog'
import { ScrollArea } from '@/components/ui/scroll-area'
import { ReportFilters, useReportFilters } from './ReportFilters'
import { cn } from '@/lib/utils'

export interface SubclusterResult {
  clusterId: string
  mainCellType: string
  subCellType?: string
  keyMarkers?: string
  reason?: string
  parentCluster?: string
}

export interface SubclusteringReportProps {
  data: SubclusterResult[]
  modelName?: string
  className?: string
}

/**
 * Marker Modal for displaying full marker list
 */
function MarkerModal({
  open,
  onOpenChange,
  clusterId,
  markers
}: {
  open: boolean
  onOpenChange: (open: boolean) => void
  clusterId: string
  markers: string
}) {
  return (
    <Dialog open={open} onOpenChange={onOpenChange}>
      <DialogContent className="max-w-2xl">
        <DialogHeader>
          <DialogTitle className="text-lg font-bold text-ink">
            Markers for {clusterId}
          </DialogTitle>
        </DialogHeader>
        <ScrollArea className="max-h-96">
          <div className="p-4 bg-pale rounded-lg">
            <p className="text-sm text-foreground leading-relaxed whitespace-pre-wrap">
              {markers || 'No markers available'}
            </p>
          </div>
        </ScrollArea>
      </DialogContent>
    </Dialog>
  )
}

/**
 * Subclustering Report component
 * Displays hierarchical annotation results with marker modals
 */
export function SubclusteringReport({
  data,
  modelName,
  className
}: SubclusteringReportProps) {
  // Modal state
  const [selectedCluster, setSelectedCluster] = useState<{ id: string; markers: string } | null>(null)
  const [markerModalOpen, setMarkerModalOpen] = useState(false)

  // Search filter
  const searchFields: (keyof SubclusterResult)[] = ['clusterId', 'mainCellType', 'subCellType']
  const {
    searchValue,
    setSearchValue,
    filteredData,
    handleClearAll,
    totalCount,
    visibleCount
  } = useReportFilters(data, searchFields)

  // Timestamp
  const timestamp = useMemo(() => new Date().toLocaleString(), [])

  // Group by parent cluster if available
  const groupedData = useMemo(() => {
    const groups: Record<string, SubclusterResult[]> = {}

    filteredData.forEach(item => {
      const parent = item.parentCluster || 'Main Clusters'
      if (!groups[parent]) groups[parent] = []
      groups[parent].push(item)
    })

    return groups
  }, [filteredData])

  // Handle marker view
  const handleShowMarkers = (clusterId: string, markers: string) => {
    setSelectedCluster({ id: clusterId, markers })
    setMarkerModalOpen(true)
  }

  if (data.length === 0) {
    return (
      <div className={cn("text-center py-12 text-dim", className)}>
        <Layers className="h-12 w-12 mx-auto mb-4 text-dim" />
        <p>No subclustering data available to display.</p>
      </div>
    )
  }

  return (
    <div className={cn("space-y-6", className)}>
      {/* Header */}
      <header className="bg-ink text-white rounded-2xl p-8">
        <div className="flex items-center gap-3 mb-2">
          <Layers className="h-8 w-8" />
          <h1 className="text-3xl font-medium">
            Subclustering Annotation Report
            {modelName && <span className="text-white/80"> - {modelName}</span>}
          </h1>
        </div>
        <p className="text-white/80 flex items-center gap-2">
          <Calendar className="h-4 w-4" />
          Generated: {timestamp}
        </p>
      </header>

      {/* Filters */}
      <ReportFilters
        searchPlaceholder="Search clusters, cell types..."
        searchValue={searchValue}
        onSearchChange={setSearchValue}
        onClearAll={handleClearAll}
        totalCount={totalCount}
        visibleCount={visibleCount}
      />

      {/* Results Table */}
      <div className="bg-white rounded-xl border border-line overflow-hidden">
        <div className="overflow-x-auto">
          <table className="w-full text-sm">
            <thead>
              <tr className="bg-ink text-white">
                <th className="px-4 py-3 text-left font-semibold w-24">Cluster</th>
                <th className="px-4 py-3 text-left font-semibold w-1/4">Annotation</th>
                <th className="px-4 py-3 text-left font-semibold w-32">Markers</th>
                <th className="px-4 py-3 text-left font-semibold">Reasoning</th>
              </tr>
            </thead>
            <tbody>
              {Object.entries(groupedData).map(([parentCluster, clusters]) => (
                <React.Fragment key={parentCluster}>
                  {/* Parent cluster header if there are multiple groups */}
                  {Object.keys(groupedData).length > 1 && (
                    <tr className="bg-pale">
                      <td colSpan={4} className="px-4 py-2">
                        <span className="font-semibold text-ink flex items-center gap-2">
                          <Layers className="h-4 w-4" />
                          {parentCluster}
                        </span>
                      </td>
                    </tr>
                  )}

                  {clusters.map((row, i) => (
                    <tr
                      key={row.clusterId || i}
                      className={cn(
                        "border-b border-line hover:bg-pale transition-colors",
                        i % 2 === 0 ? "bg-white" : "bg-wash"
                      )}
                    >
                      <td className="px-4 py-3">
                        <span className="font-bold text-brand text-lg">
                          {row.clusterId}
                        </span>
                      </td>
                      <td className="px-4 py-3">
                        <div className="font-semibold text-foreground">
                          {row.mainCellType}
                        </div>
                        {row.subCellType && (
                          <div className="text-dim text-sm mt-0.5">
                            {row.subCellType}
                          </div>
                        )}
                      </td>
                      <td className="px-4 py-3">
                        {row.keyMarkers ? (
                          <Button
                            variant="outline"
                            size="sm"
                            onClick={() => handleShowMarkers(row.clusterId, row.keyMarkers || '')}
                            className="text-brand border-line hover:bg-pale"
                          >
                            Show Markers
                          </Button>
                        ) : (
                          <span className="text-dim text-sm">N/A</span>
                        )}
                      </td>
                      <td className="px-4 py-3">
                        <div className="bg-wash rounded-lg p-3 text-dim text-sm max-w-lg">
                          {row.reason || 'No reasoning available'}
                        </div>
                      </td>
                    </tr>
                  ))}
                </React.Fragment>
              ))}

              {filteredData.length === 0 && (
                <tr>
                  <td colSpan={4} className="px-4 py-12 text-center text-dim">
                    No clusters match your search.
                  </td>
                </tr>
              )}
            </tbody>
          </table>
        </div>
      </div>

      {/* Summary Stats */}
      <div className="bg-white rounded-xl border border-line p-6">
        <h2 className="text-lg font-medium mb-4 flex items-center gap-2">
          <FileText className="h-5 w-5 text-brand" />
          Summary
        </h2>
        <div className="grid grid-cols-2 md:grid-cols-4 gap-4">
          <div className="bg-pale rounded-lg p-4 text-center">
            <div className="text-2xl font-bold text-ink">{data.length}</div>
            <div className="text-sm text-dim">Total Subclusters</div>
          </div>
          <div className="bg-pale rounded-lg p-4 text-center">
            <div className="text-2xl font-bold text-ink">
              {new Set(data.map(d => d.mainCellType)).size}
            </div>
            <div className="text-sm text-dim">Unique Main Types</div>
          </div>
          <div className="bg-pale rounded-lg p-4 text-center">
            <div className="text-2xl font-bold text-ink">
              {new Set(data.map(d => d.subCellType).filter(Boolean)).size}
            </div>
            <div className="text-sm text-dim">Unique Sub Types</div>
          </div>
          <div className="bg-pale rounded-lg p-4 text-center">
            <div className="text-2xl font-bold text-ink">
              {new Set(data.map(d => d.parentCluster).filter(Boolean)).size || 1}
            </div>
            <div className="text-sm text-dim">Parent Clusters</div>
          </div>
        </div>
      </div>

      {/* Marker Modal */}
      <MarkerModal
        open={markerModalOpen}
        onOpenChange={setMarkerModalOpen}
        clusterId={selectedCluster?.id || ''}
        markers={selectedCluster?.markers || ''}
      />
    </div>
  )
}

export default SubclusteringReport
