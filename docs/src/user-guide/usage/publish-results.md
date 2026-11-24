# Publishing results for visualisation

infra-risk-vis (the GRI risk viewer) displays some open-gira outputs:
transport damages, the rail network, nature-based solution (NbS)
opportunities, admin boundaries and HydroBASINS with GADM codes. Until now
these were copied by hand from a results directory on the cluster
(`/mnt/linux-filestore/.../open-gira/results`) and reshaped in notebooks.

open-gira now publishes them as an irv-datapkg **results run**: a static STAC
catalogue under

```
{BASE}/results/open-gira/{run}/
```

where `{BASE}` is the irv-datapkg catalogue location. infra-risk-vis reads a
run with the irv-datapkg client, by `{BASE}` and run id. The contract is
section 8 of irv-datapkg's `docs/catalogue-spec.md`; this page is the
open-gira side.

## What a run contains

```
{BASE}/results/open-gira/
  catalog.json                       # index of published runs
  20261124-fc04e93-r1/
    catalog.json                     # run root: commit, config hash, input lock
    inputs/config.yaml               # the workflow config (minus publish_results)
    inputs/datapkg.lock.yaml         # the irv-datapkg lock inputs were read through
    rail_edges/collection.json       # one collection per layer
    rail_edges/20261124-fc04e93-r1/planet-latest.json      # STAC item
    rail_edges/20261124-fc04e93-r1/planet-latest.parquet   # GeoParquet 1.1
    ...
```

- **Run id**: `{YYYYMMDD}-{commit7}-r{N}` by default (today's date and the
  open-gira commit), or `publish_results.run`. It must match
  `^[a-z0-9][a-z0-9.-]*-r[1-9][0-9]*$`.
- **Provenance** on the run root: `irv:commit` (open-gira HEAD), `irv:dirty`
  (uncommitted changes to tracked files), `irv:config_hash` (sha256 of the
  config as canonical JSON, `publish_results` excluded), `irv:input_lock`
  (sha256, release and base of the `datapkg.lock.yaml` used, copied to
  `inputs/`).
- **Files** are rewritten as GeoParquet 1.1 in EPSG:4326 with a `bbox`
  covering column; a named index (e.g. `HYBAS_ID`) becomes a column. Each item
  records `irv:source_path`, the file's path under the results directory, and
  its dimensions (below).
- **Immutable**: rebuilding or re-publishing identical outputs is a no-op;
  any difference for an existing run id (a changed file, layer set, commit or
  config) is refused. Publish changed outputs as a new run (`-r2`, or a new
  date/commit).

## Layers

Layers are found by path patterns under `publish_results.results_dir`. A
`{name}` placeholder becomes an item property. Built-in layers
(`open_gira.results.DEFAULT_LAYERS`):

| Layer | open-gira output (rule) | Dimensions | infra-risk-vis input (today) |
| --- | --- | --- | --- |
| `road_edges_damages` | `direct_damages/{osm_extract}_filter-road/hazard-{hazard}/EAD_and_cost_per_RP/slice-{slice}.geoparquet` (`return_period_direct_damages`) | `osm_extract`, `hazard`, `slice` | `etl/pipelines/osm_roads` `transport_roads_edges` (`20221103_global_road_EAD_and_cost_per_RP/`) |
| `rail_edges_damages` | `direct_damages/{osm_extract}_filter-rail/hazard-{hazard}/EAD_and_cost_per_RP/slice-{slice}.geoparquet` | `osm_extract`, `hazard`, `slice` | none yet: `osm_rail` loads edges without damages; can be loaded like `osm_roads` |
| `rail_edges` | `{osm_extract}_filter-rail/edges.gpq` (`join_network`) | `osm_extract` | `etl/pipelines/osm_rail` `transport_rail_edges` (`20221021_global_rail_edges.geoparquet`) |
| `rail_nodes` | `{osm_extract}_filter-rail/nodes.gpq` (`join_network`) | `osm_extract` | `etl/pipelines/osm_rail` `transport_rail_nodes` (`20221027_global_rail_stations.geoparquet`) |
| `nbs_opportunities` | `nbs-adaptation/{osm_extract}/{nbs}_with_EAD.parquet` (`combine_with_ead`) | `osm_extract`, `nbs` | `etl/pipelines/nbs-adaptation` opportunities notebook (`results/slices/planet-latest_nbs/slice-*/{nbs}_with_EAD.parquet`) |
| `admin_boundaries` | `input/admin-boundaries/admin-level-{0,1,2}.geoparquet` (`simplify_admin_bounds`) | `admin_level` | `etl/pipelines/nbs-adaptation` boundaries (`raw_data/boundaries/admin-level-*.geoparquet`) |
| `hydrobasins_gadm` | `input/hydrobasins/hybas_lev12_v1c_with_gadm_codes.geoparquet` (`hydrobasins_add_admin_codes`) | `level` | `etl/pipelines/nbs-adaptation` boundaries (`raw_data/boundaries/hybas_lev12_v1c_with_gadm_codes.geoparquet`) |

Scenario dimensions that vary inside a file (RCP, epoch, return period,
statistic) stay in open-gira's column names, e.g.
`hazard-inunriver_rcp4p5_MEAN_2030_EAD`; infra-risk-vis parses them as before.

Disable or change a layer under `publish_results.layers`, e.g.

```yaml
publish_results:
  layers:
    admin_boundaries: {enabled: false}
    road_edges_damages:
      paths:
        - "direct_damages/{osm_extract}_filter-road-primary/hazard-{hazard}/EAD_and_cost_per_RP/slice-{slice}.geoparquet"
      required: true     # fail if nothing matches (default: skip the layer)
```

A new layer needs `paths`, `item` (item id template), `title`, `license`,
`citation` and usually `dimensions`.

## Running it

Publishing is disabled by default. It never recomputes anything: the rules
declare no inputs, read whatever the results directory holds, and run each
time they are asked for by name.

```bash
# 1. build (or confirm) the local run catalogue, publish/results/open-gira/{run}/
snakemake -c1 results_catalogue --config 'publish_results={"enabled": true}'

# 2. dry run against the remote: what would be uploaded
snakemake -c1 results_publish --config 'publish_results={"enabled": true,
    "remote": "s3://nismod/irv-datapkg/results/open-gira"}'

# 3. publish for real
snakemake -c1 results_publish --config 'publish_results={"enabled": true,
    "remote": "s3://nismod/irv-datapkg/results/open-gira", "dry_run": false}'
```

(Or set the same keys in `config/config.yaml`.) `results_publish` writes a
report to `publish/results/open-gira/reports/publish-{run}.json`. Publishing:

1. refuses a run built from uncommitted changes (`allow_dirty: true` to
   override, e.g. for a test run);
2. validates the run with irv-datapkg (`validate_catalog`, checksums
   included, and the results-run fields);
3. plans the sync with `irv_datapkg.publish.publish` and refuses if the run
   already exists on the remote with any difference;
4. uploads data files, then items, collections and the run root (so readers
   never see a dangling link), then adds the run to
   `{remote}/catalog.json`.

Credentials come from the environment (`AWS_ACCESS_KEY_ID`, ... or an AWS
profile in `publish_results.storage_options`), as for irv-datapkg's own
publishing.

## Licences

`admin_boundaries` and `hydrobasins_gadm` derive from GADM 3.6, whose terms
allow non-commercial use and do not allow redistribution without permission.
Check the terms (or disable these layers) before publishing a run publicly;
they are marked `license: other`.

## Handing a run to infra-risk-vis

Give the infra-risk-vis maintainers `{BASE}` and the run id. Their vector ETL
(`etl/pipelines/osm_roads`, `osm_rail`, `nbs-adaptation`) takes an
`open_gira_results` block with `base` and `run` (or a results lock file) and
fetches the layers above with the irv-datapkg client, instead of reading
`/opt/etl/raw_data/...` copies. See infra-risk-vis `etl/README.md`,
"Vector layers from open-gira results".
