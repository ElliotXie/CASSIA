import { useState } from 'react'

export function CopyButton({ text, label }: { text: string; label: string }) {
  const [status, setStatus] = useState('')
  const copy = async () => {
    try {
      await navigator.clipboard.writeText(text)
      setStatus('Copied')
    } catch {
      setStatus('Copy failed')
    }
    setTimeout(() => setStatus(''), 1600)
  }
  return <button type="button" className="copy" onClick={copy}>{status || label}</button>
}
