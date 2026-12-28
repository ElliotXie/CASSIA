import assert from 'node:assert/strict'
import type { APIContext } from 'astro'
import { afterEach, test, vi } from 'vitest'
import { POST } from '@/pages/api/proxy'

const call = (body: unknown) =>
  POST({ request: new Request('http://test/api/proxy', { method: 'POST', body: JSON.stringify(body) }) } as APIContext) as Promise<Response>
const upstream = (response: Response) => {
  const fetchMock = vi.fn(async (_url: string, _init: RequestInit) => response)
  vi.stubGlobal('fetch', fetchMock)
  return fetchMock
}
afterEach(() => vi.unstubAllGlobals())

test('forwards to an allowed provider and keeps the key out of the body', async () => {
  const fetchMock = upstream(Response.json({ ok: true }))
  const response = await call({ baseUrl: 'https://api.deepseek.com', apiKey: 'k', model: 'deepseek-flash', messages: [] })
  assert.deepEqual(await response.json(), { ok: true })
  const [url, init] = fetchMock.mock.calls[0]
  assert.equal(url, 'https://api.deepseek.com/chat/completions')
  assert.equal((init.headers as Record<string, string>).Authorization, 'Bearer k')
  assert.deepEqual(JSON.parse(init.body as string), { model: 'deepseek-flash', messages: [] })
})

test.each(['http://api.deepseek.com', 'https://evil.example', 'https://localhost', 'https://169.254.169.254', 'not a url'])(
  'refuses %s', async baseUrl => {
    const fetchMock = upstream(Response.json({}))
    assert.equal((await call({ baseUrl, apiKey: 'k' })).status, 400)
    assert.equal(fetchMock.mock.calls.length, 0)
  })

test('does not follow redirects', async () => {
  const fetchMock = upstream(new Response(null, { status: 302, headers: { Location: 'https://evil.example' } }))
  assert.equal((await call({ baseUrl: 'https://api.deepseek.com', apiKey: 'k' })).status, 502)
  assert.equal(fetchMock.mock.calls[0][1].redirect, 'manual')
})

test('passes on the provider error', async () => {
  upstream(new Response('{"error":{"message":"bad key"}}', { status: 401 }))
  const response = await call({ baseUrl: 'https://api.deepseek.com', apiKey: 'k' })
  assert.equal(response.status, 401)
  assert.match((await response.json()).details, /bad key/)
})
