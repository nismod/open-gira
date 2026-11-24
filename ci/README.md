# Proposed GitHub Actions workflows

Workflows that could not be committed under `.github/workflows/` from the
session that wrote them. A maintainer should copy them in:

```bash
cp ci/datapkg.yml .github/workflows/datapkg.yml
git rm -r ci/
```

| File | What it runs |
| --- | --- |
| `datapkg.yml` | `tests/test_datapkg.py` and `tests/integration/test_fetch_datapkg.py` in the pixi environment (same setup-pixi step as `test.yml`), with irv-datapkg installed from git at `IRV_DATAPKG_REF` (default `main`; a workflow_dispatch input overrides it). Runs on push, pull requests and weekly. |

Until irv-datapkg 0.3.0 is released, run it with `irv_datapkg_ref` set to the
irv-datapkg integration branch (or change the default in `env:`). After the
release, tighten `irv-datapkg = ">=0.3.0"` in pixi.toml and re-lock; the main
`pyTest` workflow then covers these tests too, and this job stays as the
weekly cross-repository check against irv-datapkg `main`.
