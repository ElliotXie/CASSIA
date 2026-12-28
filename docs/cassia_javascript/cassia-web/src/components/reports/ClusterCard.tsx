import React from 'react'
import { Eye, Layers, Activity, Globe, Beaker } from 'lucide-react'
import { Button } from '@/components/ui/button'
import { ScoreBadge } from './ScoreBadge'
import type { ClusterData } from './ConversationModal'
import { cn } from '@/lib/utils'

export interface ClusterCardProps {
  data: ClusterData
  onClick?: () => void
  className?: string
}

/**
 * Truncate text with ellipsis
 */
function truncate(text: string, maxLength: number = 100): string {
  if (!text) return ''
  if (text.length <= maxLength) return text
  return text.slice(0, maxLength) + '...'
}

/**
 * Card component for displaying individual cluster information
 * Part of the batch report view
 */
export function ClusterCard({ data, onClick, className }: ClusterCardProps) {
  const subTypes = data.subTypes || []
  const mixedTypes = data.mixedTypes || []

  return (
    <div
      className={cn(
        "bg-white border border-line rounded-2xl p-5",
        "hover:border-brand",
        "transition-all duration-300",
        "flex flex-col gap-4",
        className
      )}
    >
      {/* Header */}
      <div className="flex justify-between items-start gap-3">
        <h3 className="font-medium text-lg leading-tight">
          {data.clusterId}
        </h3>
        <div className="flex gap-1.5 flex-wrap justify-end">
          <span className="px-2 py-0.5 bg-ink text-white text-xs font-semibold rounded-md">
            {data.markerCount || 0} markers
          </span>
          {data.iterations && (
            <span className="px-2 py-0.5 bg-amber-400 text-white text-xs font-semibold rounded-md">
              {data.iterations} iter
            </span>
          )}
          {data.score !== undefined && data.score !== null && data.score !== 'N/A' && (
            <ScoreBadge score={data.score} size="sm" />
          )}
        </div>
      </div>

      {/* Main Type */}
      <div className="bg-pale rounded-xl p-4 border-l-4 border-brand">
        <span className="text-xs font-semibold uppercase tracking-wider text-brand block mb-1">
          Predicted
        </span>
        <span className="text-lg font-bold text-ink">
          {data.mainType || 'Unknown'}
        </span>
      </div>

      {/* Sub Cell Types */}
      <div>
        <span className="text-xs font-semibold uppercase tracking-wider text-dim block mb-2">
          Sub Cell Types
        </span>
        {subTypes.length > 0 ? (
          <ul className="space-y-1.5">
            {subTypes.slice(0, 3).map((type, i) => (
              <li
                key={i}
                className={cn(
                  "px-3 py-1.5 rounded-md text-sm",
                  i === 0 && "bg-pale text-ink font-semibold border-l-3 border-brand",
                  i === 1 && "bg-pale text-ink border-l-3 border-brand",
                  i === 2 && "bg-green-50 text-green-700 border-l-3 border-green-300",
                )}
              >
                {type}
              </li>
            ))}
            {subTypes.length > 3 && (
              <li className="text-dim text-sm italic pl-3">
                +{subTypes.length - 3} more
              </li>
            )}
          </ul>
        ) : (
          <span className="text-dim italic text-sm">None identified</span>
        )}
      </div>

      {/* Merged Groupings */}
      {(data.mergedGrouping1 || data.mergedGrouping2 || data.mergedGrouping3) && (
        <div className="mt-1">
          <span className="text-xs font-semibold uppercase tracking-wider text-dim block mb-2">
            Merged Cell Type Groups
          </span>
          <div className="flex flex-col gap-1.5">
            {data.mergedGrouping1 && (
              <div className="flex items-center gap-2">
                <span className="text-[10px] font-bold uppercase text-dim w-12">Broad:</span>
                <span className="px-2 py-0.5 bg-pale text-ink rounded text-xs border border-line">
                  {truncate(data.mergedGrouping1, 40)}
                </span>
              </div>
            )}
            {data.mergedGrouping2 && (
              <div className="flex items-center gap-2">
                <span className="text-[10px] font-bold uppercase text-dim w-12">Detail:</span>
                <span className="px-2 py-0.5 bg-green-100 text-green-700 rounded text-xs border border-green-200">
                  {truncate(data.mergedGrouping2, 40)}
                </span>
              </div>
            )}
            {data.mergedGrouping3 && (
              <div className="flex items-center gap-2">
                <span className="text-[10px] font-bold uppercase text-dim w-12">Specific:</span>
                <span className="px-2 py-0.5 bg-amber-100 text-amber-700 rounded text-xs border border-amber-200">
                  {truncate(data.mergedGrouping3, 40)}
                </span>
              </div>
            )}
          </div>
        </div>
      )}

      {/* Mixed Types */}
      {mixedTypes.length > 0 && (
        <div className="flex items-start gap-2 text-sm text-dim">
          <span className="text-dim mt-0.5">+</span>
          <div>
            <span className="font-medium">Mixed Types:</span>{' '}
            <span className="text-dim">{truncate(mixedTypes.join(', '), 60)}</span>
          </div>
        </div>
      )}

      {/* Metadata */}
      <div className="bg-wash rounded-lg p-3 space-y-2">
        <div className="flex flex-wrap gap-x-4 gap-y-1">
          <span className="flex items-center gap-1.5 text-xs text-dim">
            <Layers className="h-3 w-3 text-brand" />
            {data.model || 'N/A'}
          </span>
          <span className="flex items-center gap-1.5 text-xs text-dim">
            <Activity className="h-3 w-3 text-brand" />
            {data.provider || 'N/A'}
          </span>
        </div>
        <div className="flex flex-wrap gap-x-4 gap-y-1">
          <span className="flex items-center gap-1.5 text-xs text-dim">
            <Beaker className="h-3 w-3 text-brand" />
            {data.tissue || 'N/A'}
          </span>
          <span className="flex items-center gap-1.5 text-xs text-dim">
            <Globe className="h-3 w-3 text-brand" />
            {data.species || 'N/A'}
          </span>
        </div>
      </div>

      {/* Marker Preview */}
      <div className="text-xs text-dim">
        <span className="font-medium">Markers:</span>{' '}
        <span className="text-dim">{truncate(data.markers || '', 80)}</span>
      </div>

      {/* View Analysis Button */}
      {onClick && (
        <Button
          onClick={onClick}
          className="w-full mt-auto bg-ink text-white font-semibold"
        >
          <Eye className="h-4 w-4 mr-2" />
          View Full Analysis
        </Button>
      )}
    </div>
  )
}

export default ClusterCard
