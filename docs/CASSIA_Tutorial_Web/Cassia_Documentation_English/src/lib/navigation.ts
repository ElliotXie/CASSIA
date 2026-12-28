import type { Messages } from './i18n'
import type { Lang, Section } from './pages'

interface Chapter<K extends 'docs' | 'vignettes'> {
  title: keyof Messages['sidebar']
  items: { title: keyof Messages[K]; slug: string; only?: Lang }[]
}

const docs: Chapter<'docs'>[] = [
  {
    title: 'gettingStarted',
    items: [
      { title: 'introduction', slug: 'introduction' },
      { title: 'settingUpCassia', slug: 'setting-up-cassia' },
      { title: 'cassiaCLI', slug: 'cassia-cli', only: 'python' },
    ],
  },
  {
    title: 'basicWorkflow',
    items: [
      { title: 'batchProcessing', slug: 'batch-processing' },
      { title: 'qualityScoring', slug: 'quality-scoring-and-report-generation' },
      { title: 'singleClusterAnalysis', slug: 'single-cluster-analysis' },
      { title: 'fastMode', slug: 'fast-mode' },
      { title: 'anndataUtilities', slug: 'anndata-scanpy-utilities', only: 'python' },
    ],
  },
  {
    title: 'advancedWorkflow',
    items: [
      { title: 'introToOptionalAgents', slug: 'introduction-to-optional-agents' },
      { title: 'uncertaintyQuantification', slug: 'uncertainty-quantification' },
      { title: 'annotationBoost', slug: 'annotation-boost' },
      { title: 'mergingAnnotations', slug: 'merging-annotations' },
      { title: 'compareCellTypes', slug: 'compare-cell-types' },
      { title: 'subclusteringAnalysis', slug: 'subclustering-analysis' },
      { title: 'ragAgent', slug: 'ragagent' },
    ],
  },
  {
    title: 'help',
    items: [{ title: 'troubleshooting', slug: 'troubleshooting' }],
  },
]

const vignettes: Chapter<'vignettes'>[] = [
  {
    title: 'gettingStarted',
    items: [{ title: 'introduction', slug: 'introduction' }],
  },
  {
    title: 'analysisWithMarker',
    items: [
      { title: 'basicAnnotation', slug: 'basic-annotation' },
      { title: 'extendedAnalysis', slug: 'extended-analysis' },
    ],
  },
  {
    title: 'analysisWithSeurat',
    items: [{ title: 'clusteringAndAnnotation', slug: 'clustering-and-annotation' }],
  },
]

export function getNavigation(section: Section, lang: Lang, t: Messages) {
  const build = <K extends 'docs' | 'vignettes'>(chapters: Chapter<K>[], titles: Messages[K]) =>
    chapters.map((chapter) => ({
      title: t.sidebar[chapter.title],
      items: chapter.items
        .filter((item) => !item.only || item.only === lang)
        .map((item) => ({ title: String(titles[item.title]), slug: item.slug })),
    }))
  return section === 'docs' ? build(docs, t.docs) : build(vignettes, t.vignettes)
}
