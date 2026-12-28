const digest = async (text: string) =>
  new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(text)))

/** Checks the admin password in constant time. No configured password means no access. */
export async function checkAdminPassword(
  given: string | null,
  expected: string | undefined,
): Promise<'ok' | 'unconfigured' | 'unauthorized'> {
  if (!expected) return 'unconfigured'
  if (!given) return 'unauthorized'
  const [a, b] = await Promise.all([digest(given), digest(expected)])
  let difference = 0
  for (let i = 0; i < a.length; i++) difference |= a[i]! ^ b[i]!
  return difference === 0 ? 'ok' : 'unauthorized'
}
