# Brief — single-home your conda env as `exprmatch_env` (NTC-038)
_From EO · 2026-12-12 · overlay/comms; your code & branches untouched._

**Policy.** One canonical conda YAML per env, owned by this repo. Envs are `-p` prefix installs, so
**filename = `name:` = prefix leaf = `exprmatch_env`**. Full policy: ntc-ecosystem-context `docs/update-workflow.md` (Envs & ownership).

**Seed is ready — from what actually works on O2, not the old spec.** See **`.claude/env-seed/exprmatch_env.yaml`**.

**Your actions** (branch `claude/env-single-home`):
1. Review `.claude/env-seed/exprmatch_env.yaml`, then `git mv` it to the **repo root** as `exprmatch_env.yaml`.
2. Remove the old env file: **— (no env today)**.
3. **MatchIt lives HERE** (decided: not in `ntc_basic`). The seed is a **starter** — add the exact deps `matchit_match.R` needs. This **closes NTC-027a**. Human builds it on O2 after you finalize.
4. Note completion with a line in `ntc-changelog.md`; EO then drops any central `ntc_env` duplicate and regenerates `ENV-INDEX`.

**Going forward:** update `exprmatch_env.yaml` in the same PR as any dependency change; reference shared
`ntc_basic`/`ntc_extra` by name, never fork them. The **human** rebuilds the live env on O2 (`-p` install); you only propose the YAML.

_Seeding method: live `conda env export --from-history` (the `pinned` lock is archived in `ntc_env/env-index/exports-2026-12-12/`)._
