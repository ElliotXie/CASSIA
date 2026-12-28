import { useState } from 'react'

type Marker = [gene: string, log2fc: number, pct1: number, pct2: number]

// Taken from the example dataset shipped with CASSIA.
const EXAMPLES: { call: string; subtype: string; why: string; markers: Marker[] }[] = [
  {
    call: 'Enteroendocrine cells',
    subtype: 'Most likely subtype: L-cells',
    why: 'GCG, PYY and INSL5 rank near the top, which favours L-cells. TPH1 suggests some enterochromaffin cells may be mixed in.',
    markers: [['GCG', 15.14, 0.509, 0.001], ['PCSK1', 13.57, 0.582, 0], ['PYY', 13.07, 0.655, 0.024], ['INSL5', 12.66, 0.436, 0.009], ['CHGA', 12.44, 0.691, 0.006], ['TPH1', 11.06, 0.291, 0.004]],
  },
  {
    call: 'Plasma cells',
    subtype: 'Most likely subtype: IgA-secreting plasma cells',
    why: 'Immunoglobulin genes dominate the list. IGHA1 and IGHA2 point to IgA secretion, and JCHAIN to polymeric antibody.',
    markers: [['JCHAIN', 9.82, 0.988, 0.147], ['IGKC', 9.05, 0.997, 0.704], ['TNFRSF17', 8.84, 0.8, 0.002], ['IGHA1', 8.23, 0.994, 0.686], ['MZB1', 8.1, 0.961, 0.013], ['DERL3', 6.95, 0.855, 0.014]],
  },
  {
    call: 'Proliferating cells',
    subtype: 'Most likely subtype: transit-amplifying cells',
    why: 'The markers are almost all cell cycle and mitosis genes. In large intestine, that fits transit-amplifying cells in the crypt.',
    markers: [['UBE2C', 7.96, 0.486, 0.006], ['AURKB', 7.42, 0.394, 0.003], ['BIRC5', 6.73, 0.466, 0.007], ['MKI67', 6.6, 0.611, 0.014], ['TOP2A', 6.47, 0.51, 0.011], ['CDK1', 6.15, 0.49, 0.007]],
  },
]
const MAX_LOG2FC = 15.14


export function ExampleFigure() {
  const [selected, setSelected] = useState(0)
  const example = EXAMPLES[selected]
  return (
    <figure>
      <div className="pick" role="group" aria-label="Example cluster">
        {EXAMPLES.map((e, i) => (
          <button key={e.call} type="button" aria-pressed={i === selected} onClick={() => setSelected(i)}>Cluster {i + 1}</button>
        ))}
      </div>
      <div className="fig">
        <div>
          <h3>Markers in your file</h3>
          <table>
            <thead><tr><th>gene</th><th></th><th>avg_log2FC</th><th>pct.1</th><th>pct.2</th></tr></thead>
            <tbody>
              {example.markers.map(([gene, log2fc, pct1, pct2]) => (
                <tr key={gene}>
                  <td className="g">{gene}</td>
                  <td className="b"><span className="bar" style={{ width: `${(log2fc / MAX_LOG2FC) * 100}%` }} /></td>
                  <td>{log2fc.toFixed(2)}</td><td>{pct1.toFixed(3)}</td><td>{pct2.toFixed(3)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div aria-live="polite">
          <h3>CASSIA’s annotation</h3>
          <p className="call">{example.call}</p>
          <p className="sub">{example.subtype}</p>
          <p>{example.why}</p>
          <dl>
            <div><dt>Validation agent</dt><dd>Passed</dd></div>
            <div><dt>Tissue</dt><dd>Human large intestine</dd></div>
          </dl>
        </div>
      </div>
      <figcaption>Example results from the dataset included with CASSIA. Six of the top 50 markers are shown for each cluster, and the reasoning is condensed from the full report.</figcaption>
    </figure>
  )
}
