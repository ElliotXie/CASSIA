# CASSIA documentation (docs.cassia.bio)

Astro + TypeScript. All pages are static files; only the language redirect and the comment admin API run in a Cloudflare Worker.

```bash
cp .env.example .env   # fill in the two PUBLIC_ values
pnpm install
pnpm dev               # http://localhost:4321
pnpm check && pnpm test
pnpm deploy            # build and deploy to Cloudflare
```

- Text: `content/<en|zh>/<docs|vignette>/<r|python>/<page>.md`. Link to another page with `[text](other-page.md)`; a link to a missing page stops the build.
- Menu: `src/lib/navigation.ts`. Interface text: `src/i18n/*.json`.
- Images: put them in `src/assets/images/` and write `![Description|width=480](/images/name.webp)`. Sizes for each screen are made at build time.
- Missing translations show the English page; missing Python pages show the R page.
- `/admin/comments` needs the Worker secrets `ADMIN_PASSWORD` and `SUPABASE_SERVICE_ROLE_KEY`.
