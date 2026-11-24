# Using irv-datapkg inputs

[irv-datapkg](https://github.com/nismod/irv-datapkg) is becoming the single
producer of the analysis-ready global open datasets open-gira uses
(gridfinder, GHSL, Aqueduct, ...). It publishes them as a static
[STAC](https://stacspec.org/) catalogue under one base URI, in twice-yearly
**releases** that pin one version of each dataset, with a size and sha256
checksum for every file.

open-gira can take its third-party inputs from that catalogue instead of
running its own `download_*` rules. This is **stage A** of the integration:
catalogue items are fetched into the **same** `{OUTPUT_DIR}/input/...` paths
the download rules write, so no downstream rule changes. Datasets switch over
one at a time, in config. Every dataset is disabled by default, so open-gira
behaves as before until you enable one.

## Quick start

In `config/config.yaml`:

```yaml
datapkg:
  base: "s3://<bucket>/irv-datapkg"   # or a local path / https:// mirror
  release: "2026.1"
  lock_file: "config/datapkg.lock.yaml"
  sources:
    gridfinder:
      enabled: true        # <- switch this dataset to the catalogue
```

Then request inputs or results as usual:

```bash
snakemake -c1 -- results/power/gridfinder.geoparquet
```

The first run creates `config/datapkg.lock.yaml` (rule `datapkg_lock`), which
pins the version, checksum and size of each file the enabled sources use (see
[Lock files](#lock-files)). Commit it. Later runs fetch through the lock file,
so they get exactly the same bytes (the client refuses a file whose checksum
differs from the lock).

To check which rules a run would use, dry-run it: enabled datasets show up as
`datapkg_<dataset>_<key>` jobs instead of `download_*` jobs.

```bash
snakemake -n -- results/input/gridfinder/grid.gpkg
```

## Configuration

| Key | Meaning |
| --- | --- |
| `base` | Catalogue base URI (local path, `file://`, `s3://`, `https://`, any fsspec URL) |
| `private_base` | Base for authenticated datasets (IRIS, CHAZ, ...). `null` means `{base}-private` |
| `mirror` | Read from this location instead of `base`, e.g. a local or institutional copy of the catalogue. Its private root is `{mirror}-private`. Lock files still record `base`, so a lock made through a mirror works for everyone. `null` reads from `base` (or the base recorded in the lock file) |
| `release` | Release to pin, `YYYY.N`. `null` follows the latest version of each dataset, and then `lock_file` must be `null` |
| `lock_file` | Lock file path. Created by rule `datapkg_lock` if absent, then used for all fetches. `null` resolves against `base` + `release` on every fetch |
| `cache_dir` | Download cache. `null` uses `$IRV_DATAPKG_CACHE` or `~/.cache/irv-datapkg` |
| `storage_options` | fsspec options for `base`, e.g. `{anon: true}` for public S3 |
| `link` | How a cached file is placed at its `input/` path: `copy` (default), `hardlink` (saves disk for global rasters, falls back to copying across filesystems) or `symlink` (saves disk across filesystems too, but the input breaks if the cache is cleared). Cached files are read-only, so hardlinked and symlinked inputs are too. Converted files (see [Format differences](#format-differences)) are always written as new files |
| `sources` | Per-dataset mapping from catalogue items to open-gira input paths, see below |

Each entry of `sources` is keyed by the irv-datapkg dataset id (irv-datapkg
`docs/datasets.csv`):

```yaml
ghsl_pop:
  enabled: false
  replaces: download_ghsl            # legacy rule(s) to bypass
  outputs:
    pop:                             # -> rule datapkg_ghsl_pop_pop
      path: input/ghsl/GHS_POP_E{YEAR}_GLOBE_{RELEASE}_54009_{RESOLUTION}_V1_0.tif
      wildcard_constraints:          # claim only what the catalogue serves
        RELEASE: R2023A
      upstream_version: "{RELEASE}"  # assert the pinned version is R2023A-rN
      filters:                       # STAC item properties; {WILDCARDS} substituted
        epoch: "{YEAR}"
        resolution: "{RESOLUTION}"
```

- `outputs.<key>.path` is relative to `{OUTPUT_DIR}` and normally equals the
  legacy rule's output pattern, wildcards included.
- An output selects exactly one item, by `item` id, by `filters`, or both.
  Selecting zero or several items is an error.
- `filters` keys must be dimensions of the collection (its `irv:dimensions`),
  so a misspelt key is an error rather than a silent non-match. Values are
  compared as strings; a list accepts any of its values, and `null` matches
  an item where the property is absent or null.
- `wildcard_constraints` narrows the paths the rule claims. Paths it does not
  claim fall through to the legacy rule. In the example, the R2022A GHSL
  raster that `gridfinder-targets.smk` reads still comes from
  `download_ghsl`, because the catalogue pins R2023A.
- `hazards.<hazard_datasets key>` serves a hazard raster folder, see below.

The `sources` in `config/config.yaml` already map gridfinder, WRI power
plants, GHSL population, GHSL built-up surface and Aqueduct. The item ids and
property names follow irv-datapkg's draft recipes. Check them against the
published catalogue before you enable a dataset
(`irv-datapkg fetch --help` and the collection's `irv:dimensions` list
them).

## How it works

`workflow/datapkg/fetch.smk` reads `config["datapkg"]` and, for each output of
each **enabled** source, defines one rule `datapkg_<dataset>_<key>` with:

- `output`: `{OUTPUT_DIR}/<path>`, the same pattern as the legacy rule;
- `input`: the lock file, when `lock_file` is set, so that a changed lock
  re-fetches;
- `run`: `open_gira.datapkg`, which selects the item with the
  `irv_datapkg.catalog` client and fetches it to the output path with
  `Catalog.fetch(item, dest, link=...)` (sha256 verified, cached, then copied
  or linked per `link`), or converts the cached file if the formats differ.
  With a lock file, items are selected from the lock entries and fetched with
  `Catalog.fetch_locked`, which reads no STAC documents (see below).

Each generated rule gets a `ruleorder` ahead of the rule(s) it `replaces`.
When both could make a file, Snakemake picks the catalogue rule. The legacy
rules stay defined, so references such as
`rules.download_gridfinder.output.electricity_grid_global` in downstream rules
still resolve to the same path. Disabled datasets define no rules at all.

Hazard rasters are the exception. Downstream rules depend on the
`download_hazard_datasets` checkpoint by name (`trim_hazard_data.smk` globs
its `raw/` folder). So a hazard mapping is served from inside that checkpoint
rather than by a new rule. When `hazard_datasets` key `aqueduct-river` is
mapped under an enabled source's `hazards`, the checkpoint fetches every
matching item into `input/hazard-aqueduct-river/raw/` and skips the file list:

```yaml
aqueduct_flood:
  enabled: true
  hazards:
    aqueduct-river:
      filters: {hazard: river}
```

Hazard files are named after the upstream file (the asset's
`irv:source_filename`, else the basename of its `irv:source_url`;
`Asset.source_filename`), e.g. `inunriver_rcp4p5_00000NorESM1-M_2030_rp00100.tif`,
because damage tables use the raster basename as a key. Use `filename: item`
for the catalogue's own file name.

## Lock files

Rule `datapkg_lock` writes the lock file with
`Catalog.write_lock(select=...)`, so it lists only the items the enabled
sources can use, not every item of each dataset (a global hazard dataset can
have thousands). The selection comes from each output's and hazard folder's
`item` and `filters`:

- literal item ids and filter values are locked as given;
- a value that is exactly one wildcard, such as `epoch: "{YEAR}"`, locks
  every value listed in that wildcard's `wildcard_constraints`
  (`YEAR: "2020|2025"`);
- any other wildcard value is left out of the filter, which locks every item
  the remaining filters match.

The lock also records each item's dimension properties and upstream file
name. A fetch through the lock therefore selects items, and names hazard
files, from the lock alone, and downloads with `Catalog.fetch_locked` (href,
sha256 and size from the lock entry): no collection or item JSON is read.
Selection falls back to reading the catalogue only for a filter key the lock
does not record.

The lock file is checked at two levels:

- **Every Snakemake invocation (parse time)**: a cheap check of the file
  alone, with no catalogue reads: the release matches `release`, every
  enabled dataset is locked, and every literal `item` id is locked. Reading
  the release manifest on every `snakemake` call would be slow on remote
  catalogues and would fail offline, so this check does not.
- **On demand**: `snakemake -c1 datapkg_check_lock` runs
  `Catalog.lock_matches`, which reads the release manifest and the selected
  items, and fails if the lock pins a different version or access than the
  release, pins a retired version, or lacks a selected item or its current
  checksum. Run it after editing `sources`, or in CI. Mirrors are not
  compared against `base`, so a lock used with a mirror still matches.

A stale lock is fixed by deleting it and re-running rule `datapkg_lock`.

## Mirrors

To read from a copy of the catalogue (an institutional mirror, or a local
copy for offline runs), set `mirror`. Fetches through the lock file then use
`Catalog.from_lock(lock_file, base=mirror)`: the lock entries hold
base-relative hrefs, so the same lock works against `base` and any mirror.
Without a lock file, the catalogue is opened at `mirror`. A lock written
while `mirror` is set records `base`, not the mirror. With a lock, a mirror
only needs the data files, since no STAC documents are read when the lock
records everything a source selects.

## Format differences

irv-datapkg T1 publishes rasters as COGs, which are valid GeoTIFFs, and
vectors as GeoParquet. Where a legacy input was another format, the fetch step
converts by file suffix so downstream readers are untouched:

| Catalogue | Legacy input | Conversion | Options |
| --- | --- | --- | --- |
| COG `.tif` | `.tif` | none (`link`: copy, hardlink or symlink) | |
| GeoParquet | `.gpkg`, `.geojson`, `.shp`, `.fgb` | `geopandas.to_file` | `layer` (GeoPackage layer, default file stem), `columns` |
| (Geo)Parquet | `.csv` | geometry dropped | `xy_columns: [lon, lat]` re-derives point coordinates if absent, `columns` |

For gridfinder, `grid.gpkg` is written from the published GeoParquet. Its only
reader, `gridfinder_to_geoparquet`, immediately converts it back to
GeoParquet. For WRI power plants, the CSV is rebuilt from the GeoParquet
attribute columns, and the integration test checks it matches the upstream
CSV byte for byte. Formats without a converter, such as NetCDF, XLSX or zip
archives, need either a converter or a stage B change. See the table below.

## Dataset mapping

How each current download rule maps onto the catalogue. "Wired" means the
mapping is in `config/config.yaml` and ready to enable.

| Legacy rule(s) | open-gira input path(s) | irv-datapkg dataset | Stage A mapping | Status |
| --- | --- | --- | --- | --- |
| `download_gridfinder` | `input/gridfinder/grid.gpkg`, `targets.tif` | `gridfinder` | items `grid` (GeoParquet -> GPKG), `targets` (COG) | wired |
| `download_powerplants` | `input/powerplants/global_power_plant_database.csv` | `wri_powerplants` | item `global_power_plant_database` (GeoParquet -> CSV) | wired |
| `download_ghsl` | `input/ghsl/GHS_POP_E{YEAR}_GLOBE_{RELEASE}_54009_{RESOLUTION}_V1_0.tif` | `ghsl_pop` | filters `epoch`, `resolution`; `RELEASE` constrained to the pinned version | wired (R2022A still legacy) |
| `download_ghsl_built_s` | `input/ghsl/GHS_{VAR}_E{YEAR}_GLOBE_R2023A_4326_3ss_V1_0.tif` | `ghsl_built_s` | filters `variable`, `epoch` | wired |
| `download_hazard_datasets` (aqueduct-river, aqueduct-coast) | `input/hazard-aqueduct-{river,coast}/raw/*.tif` | `aqueduct_flood` | `hazards` filters, upstream file names | wired |
| `download_hazard_datasets` (river-jrc) + `download_river_jrc`, `extract_river_jrc` | `input/hazard-river-jrc/raw/floodMapGL_rp{RP}y.tif` | `jrc_flood_globalmaps` | `hazards` with `filename: item`, or `outputs` filter `return_period: "{RP}"`, replaces `extract_river_jrc` | mapping only |
| `download_hazard_datasets` (landslide-arup), `download_landslides` | `input/hazard-landslide-arup/raw/*.tif` | `arup_landslide` | `hazards` / `outputs` per raster; the PDF report and metadata JSON are not published | mapping only |
| `download_deltares` | `input/hazard-coastal-deltares/raw/raw/*.nc` | `deltares_coastal_flood` | T1 is COG, not NetCDF: map to `hazards` (`raw/*.tif`) and drop the NetCDF step downstream | needs downstream change |
| `download_gadm_levels`, `simplify_admin_bounds` | `input/admin-boundaries/gadm36_levels.gpkg`, `{ADMIN_SLUG}.geoparquet` | `boundaries_gadm` | map the simplified `admin-level-{N}.geoparquet` directly (filter `level`), replacing `simplify_admin_bounds`; simplification moves to irv-datapkg (ADR 0007). A multi-layer GPKG would need a multi-item converter | mapping only |
| `download_ne_50m`, `unzip_ne_50m` | `input/admin-boundaries/ne_50m/` (directory) | `boundaries_naturalearth` | directory output: needs a directory form of `outputs` (as for hazards) | needs extension |
| `download_coastlines` | `input/coastlines/ne_10m_ocean/` (shapefile directory) | `naturalearth_coastlines` | directory output; GeoParquet -> `.shp` inside it | needs extension |
| `download_hydrobasins`, `extract_hydrobasins*` | `input/hydrobasins/hybas_lev{N}_v1c.geoparquet` | `hydrobasins` | map the merged per-level GeoParquet directly (filter `level`), replacing `extract_hydrobasins_level` (merge moves to irv-datapkg) | mapping only |
| `download_glob_cover_2009`, `unzip_glob_cover_2009` | `input/land_cover/glob_cover_2009/GLOBCOVER_L4_200901_200912_V2.3.tif` | `globcover_2009` | single item, replaces `unzip_glob_cover_2009` | mapping only |
| `download_copernicus_global_dynamic_land_cover` | `input/land_cover/copernicus_global_dynamic_land_cover/*.tif` | `copernicus_lc100` | one output per layer, filter `layer` | mapping only |
| `download_nbs_suitability` | `input/nbs-suitability/raw/G_*_9s.tif` | `nbs_suitability` (private) | one output per layer; needs `private_base` credentials | mapping only |
| `download_GDP` | `input/GDP/*.nc` | `dryad_gdp_hdi` | T1 is COG/Parquet, not NetCDF: downstream readers of the `.nc` files need a small change, or a NetCDF converter | needs converter |
| `download_giri_bem` | `input/giri/bem_5x5_valfis_{res,nres}.tif` | `giri_bem` | one output per layer | mapping only |
| `download_pwt`, `extract_pwt` | `input/capital-stocks/pwt.csv` | `penn_world_table` | map the tidy table to `pwt.csv`, replacing `extract_pwt` (XLSX tidying moves to irv-datapkg) | mapping only |
| `download_cwon`, `extract_cwon_produced_capital` | `input/capital-stocks/CWON2021.csv` | `worldbank_cwon` | as PWT, replacing `extract_cwon_produced_capital` | mapping only |
| `download_imf_icsd`, `extract_imf_icsd` | `input/capital-stocks/icsd.csv` | `imf_icsd` | as PWT, replacing `extract_imf_icsd` | mapping only |
| `download_IBTrACS` | `input/IBTrACS/raw/v4.csv` | `ibtracs` | single item (CSV or Parquet -> CSV); track parsing stays in open-gira | mapping only |
| `download_STORM`, `extract_storm_event`, `extract_all_storm_events` | `input/STORM/events/{MODEL}/{BASIN}/*.txt` | `storm_tracks` | per-file outputs filtered by `model`, `basin`, `sample`, or a directory form | needs extension |
| `extract_storm_*_raster`, `wrap_*`, `mosaic_*` | `input/STORM/{wind_speed,RP}_raster/{MODEL}/STORM_FIXED_*.tif` | `storm_fixed_rp` | map the published mosaics straight to the mosaic paths, replacing `mosaic_storm_*_raster`; wrap and mosaic are dropped (ADR 0007) | mapping only |
| `download_IRIS`, `extract_IRIS` | `input/IRIS/iris-data/` (directory) | `iris` (private) | directory form; private base | needs extension |
| (manual) CHAZ, Emanuel | `input/CHAZ/*.gpq`, `input/emanuel/*_tracks.gpq` | `chaz_tracks`, `emanuel_tracks` (private) | GeoParquet straight to `.gpq` (same format); filters `ssp`, `gcm`, `epoch`, `sample` | mapping only |
| `download_osm` + `create_overall_bbox`, `create_bbox_extracts`, `slice`, `filter_osm_data` | `input/OSM/{DATASET}.osm.pbf` and slices | `openstreetmap` | stage A can fetch the pinned filtered planet only if published as PBF. The intended route is stage B: windowed reads on partitioned GeoParquet, which replaces bbox slicing | stage B |

"Mapping only" means the generic mechanism already supports the mapping. It
is a few lines of config once the dataset is published and its item ids and
properties are known. "Needs extension" means a directory output that is not
a hazard folder, or several items into one file. Both are small additions to
`open_gira.datapkg`.

## Retiring the download rules

The `download_*` (and `extract_*`/`unzip_*`) rules in the table above are
deprecated, but none is removed yet: they stay as the fallback for every
dataset that is not enabled. A rule is removed only when all of these hold
for the dataset(s) it fetches:

1. the dataset version is pinned by a published irv-datapkg release, and the
   remote passes `irv-datapkg validate --deep` and `irv-datapkg audit --release`;
2. its source is enabled in the committed `config/config.yaml`, the committed
   lock file pins that release, and `snakemake -c1 datapkg_check_lock` passes;
3. a run on the production machine with the source enabled reproduced the
   legacy downstream results, recorded in the removal PR;
4. any blocker in the table's "Status" column (converter, directory outputs,
   stage B) is resolved.

The removal PR deletes the rule and its `replaces:` entry and updates the
table. The cross-repository list of legacy rules and their status is kept in
irv-datapkg [`docs/deprecation.md`](https://github.com/nismod/irv-datapkg/blob/main/docs/deprecation.md).
`ci/datapkg.yml` (to copy to `.github/workflows/`) runs the datapkg tests
against a chosen irv-datapkg version.

## Stage B: reading remote data directly

Stage B drops the `input/` copies. Downstream rules read catalogue assets
remotely, with windowed reads, instead of from local files. Stage A is laid
out to make that switch small:

1. **One place resolves locations.** Every catalogue access goes through
   `open_gira.datapkg.Datapkg` (`select`, then `place`). Stage B adds
   `Datapkg.href(dataset, spec, wildcards)`, which returns
   `Catalog.href(asset, gdal=True)` (a `/vsis3/...` or `/vsicurl/...` path for
   rasters, an fsspec URL for GeoParquet). The `sources` config, lock file and
   item selection do not change.
2. **Downstream rules take a location, not an input file.** For each enabled
   dataset, a rule's `input:` entry for the `input/...` path becomes a
   `params:` entry from `Datapkg.href`. A helper such as
   `datapkg_input(dataset, key)` can return the local path when the dataset is
   disabled and the remote href when it is enabled. The lock file stays an
   input, so a re-lock re-runs consumers.
3. **Rules that only exist to copy or reshape go away:**
   `gridfinder_to_geoparquet` (the catalogue is GeoParquet already), the GPKG
   and CSV conversions here, the OSM bbox slicing chain (`create_overall_bbox`,
   `create_bbox_extracts`, `slice`) in favour of bbox-filtered reads of
   partitioned GeoParquet, and STORM `wrap_*` and `mosaic_*` in favour of the
   published mosaics. `trim_raster` becomes a windowed read (or
   `irv_datapkg.catalog.extract`) at the point of use.
4. **Hazard folders become item lists.** `generate_trimmed_tif_paths` globs a
   local `raw/` folder today. In stage B it lists the selected items (lock
   file) instead, so the checkpoint is no longer needed for catalogue-backed
   hazards.
5. **Reproducibility is the same.** Remote reads go through the lock-pinned,
   immutable version directories, so results stay reproducible without local
   copies. `Catalog.fetch` remains available for offline runs.

## Testing

`tests/integration/test_fetch_datapkg.py` builds a tiny synthetic catalogue
with the irv-datapkg producer API (`tests/integration/datapkg_catalogue.py`).
It enables gridfinder, WRI power plants, GHSL population and Aqueduct through
`tests/config/datapkg.yaml`, then checks:

- the fetched `input/` files match what the legacy downloads produce, and
  `parse_powerplants` output is identical to the legacy route;
- dry runs plan `datapkg_*` jobs only when enabled, and `download_*` jobs
  otherwise;
- the lock file pins every enabled dataset.

`tests/test_datapkg.py` unit-tests item selection, conversion, selective
locks, fetching from a mirror without STAC documents, symlinks, stale lock
detection (`check` and `lock_matches`) and config validation. No test
downloads real data.

The client API used here (`fetch(link=)`, `fetch_locked`, `LockFile`,
`write_lock(select=)`, `lock_matches`, `from_lock(base=)`,
`Asset.source_filename`) needs irv-datapkg>=0.3.0.
