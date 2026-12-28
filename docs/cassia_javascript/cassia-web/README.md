# CASSIA web app

Astro + React + TypeScript, deployed as a Cloudflare Worker. Pages are static; only
`src/pages/api` and `src/pages/auth` run on the server.

```sh
cp .env.example .env   # fill in the Supabase URL and anon key
pnpm install
pnpm dev               # local server
pnpm check && pnpm test
pnpm build && pnpm preview   # runs the built Worker locally
```

## Deploying

Set `PUBLIC_SUPABASE_URL` and `PUBLIC_SUPABASE_ANON_KEY` as build variables. The build stops
if they are missing. Add `SUPABASE_SERVICE_ROLE_KEY` as a Worker secret, never as a build variable.
In Supabase, allow `https://<your host>/auth/callback` as a redirect URL.

Default models come from `CASSIA_python/CASSIA/data/model_settings.json`; run
`CASSIA_python/sync_model_config.py` after changing them.
