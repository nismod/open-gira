"""
Publish open-gira outputs as an irv-datapkg results run (WP12).

infra-risk-vis displays some open-gira outputs (transport damages, rail
network, NbS opportunities, admin boundaries, HydroBASINS with GADM codes).
Rather than copying them by hand from a results directory, a run publishes
them under ``{BASE}/results/open-gira/{run}/`` following irv-datapkg's
catalogue specification (``docs/catalogue-spec.md`` section 8):

- a run root is an ordinary irv-datapkg catalogue root: one collection per
  output layer, whose only version is the run id;
- its ``catalog.json`` records the open-gira commit, whether the working
  tree was dirty, a hash of the workflow config and the irv-datapkg input lock
  (copied to ``inputs/``);
- every file is rewritten as GeoParquet 1.1 (EPSG:4326, ``bbox`` covering
  column) and registered with the irv-datapkg producer API (``build_item``,
  ``CatalogWriter``), then checked with ``validate_catalog``;
- a published run is immutable; ``publish_run`` syncs it with
  ``irv_datapkg.publish.publish`` (dry run by default) and then adds it to
  the ``results/open-gira/catalog.json`` index.

Outputs are found in an existing results directory by path patterns (see
``DEFAULT_LAYERS``); nothing is recomputed. Driven by the ``publish_results``
config block and ``workflow/publish/results.smk``; see
``docs/src/user-guide/usage/publish-results.md``.
"""

import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import yaml

PRODUCER = "open-gira"
REPOSITORY = "https://github.com/nismod/open-gira"
RUN_RE = re.compile(r"^[a-z0-9][a-z0-9.-]*-r[1-9][0-9]*$")
ITEM_RE = re.compile(r"^[a-z0-9][a-z0-9_.-]*$")
LAYER_RE = re.compile(r"^[a-z][a-z0-9_]*$")
PLACEHOLDER_RE = re.compile(r"\{(\w+)\}")
DEFAULT_CONSTRAINT = r"[^/_]+"

DEFAULTS = {
    "enabled": False,
    # open-gira results directory (OUTPUT_DIR) to publish from
    "results_dir": "results",
    # run id; null: {YYYYMMDD}-{commit7}-r1
    "run": None,
    # local results root: holds catalog.json (index) and {run}/
    "catalogue_dir": "publish/results/open-gira",
    # remote results root, {BASE}/results/open-gira
    "remote": None,
    "storage_options": {},
    # report what would be uploaded, upload nothing
    "dry_run": True,
    # publish a run made from a working tree with uncommitted changes
    "allow_dirty": False,
    # irv-datapkg lock the inputs were read through; null: datapkg.lock_file
    # when it exists
    "input_lock": None,
    # per-layer overrides of DEFAULT_LAYERS (e.g. {admin_boundaries: {enabled: false}})
    "layers": {},
}

ODBL = "ODbL-1.0"
OSM_CITATION = (
    "Russell, T., Thomas, F., nismod/open-gira contributors and OpenStreetMap "
    "contributors (2026) Global transport network and direct damages, derived "
    "from OpenStreetMap with open-gira."
)
DAMAGES_PROCESSING = [
    "open-gira transport network from OpenStreetMap (filter-{network})",
    "intersect network edges with hazard rasters",
    "direct damages per return period and EAD/EAEL from damage curves",
    "rewrite as GeoParquet 1.1 with bbox covering column",
]

# Layer id -> how to find its files under results_dir and describe them.
# paths: patterns relative to results_dir; {name} placeholders become item
#   properties (digits become integers), matched by constraints.{name}
#   (default: no "/" or "_")
# item: item id template (lower-cased; other characters become "_")
# dimensions: irv:dimensions; a dimension absent from a pattern is null
# required: fail if no file matches (default: skip the layer with a warning)
DEFAULT_LAYERS = {
    "road_edges_damages": {
        "title": "Road network edges with direct damages",
        "description": (
            "OpenStreetMap road edges with direct damages per return period and "
            "expected annual damages (EAD) and losses (EAEL), one hazard per item. "
            "Scenario columns follow open-gira naming: "
            "hazard-{hazard file}_{statistic}_{EAD|EAEL|rp}."
        ),
        "license": ODBL,
        "citation": OSM_CITATION,
        "processing": [p.format(network="road") for p in DAMAGES_PROCESSING],
        "dimensions": ["osm_extract", "hazard", "slice"],
        "paths": [
            "direct_damages/{osm_extract}_filter-road/hazard-{hazard}/EAD_and_cost_per_RP/slice-{slice}.geoparquet"
        ],
        "constraints": {"slice": r"\d+"},
        "item": "{osm_extract}_{hazard}_slice-{slice}",
    },
    "rail_edges_damages": {
        "title": "Rail network edges with direct damages",
        "description": (
            "OpenStreetMap rail edges with direct damages per return period and "
            "EAD/EAEL, one hazard per item."
        ),
        "license": ODBL,
        "citation": OSM_CITATION,
        "processing": [p.format(network="rail") for p in DAMAGES_PROCESSING],
        "dimensions": ["osm_extract", "hazard", "slice"],
        "paths": [
            "direct_damages/{osm_extract}_filter-rail/hazard-{hazard}/EAD_and_cost_per_RP/slice-{slice}.geoparquet"
        ],
        "constraints": {"slice": r"\d+"},
        "item": "{osm_extract}_{hazard}_slice-{slice}",
    },
    "rail_edges": {
        "title": "Rail network edges",
        "description": "OpenStreetMap rail network edges (open-gira join_network).",
        "license": ODBL,
        "citation": OSM_CITATION,
        "processing": [
            "open-gira rail network from OpenStreetMap",
            "rewrite as GeoParquet 1.1",
        ],
        "dimensions": ["osm_extract"],
        "paths": ["{osm_extract}_filter-rail/edges.gpq"],
        "item": "{osm_extract}",
    },
    "rail_nodes": {
        "title": "Rail network nodes",
        "description": "OpenStreetMap rail network nodes, including stations (tag_railway).",
        "license": ODBL,
        "citation": OSM_CITATION,
        "processing": [
            "open-gira rail network from OpenStreetMap",
            "rewrite as GeoParquet 1.1",
        ],
        "dimensions": ["osm_extract"],
        "paths": ["{osm_extract}_filter-rail/nodes.gpq"],
        "item": "{osm_extract}",
    },
    "nbs_opportunities": {
        "title": "Nature-based solution opportunities",
        "description": (
            "Opportunity areas for river basin afforestation, mangrove and "
            "landslide slope vegetation, joined with expected annual damages to "
            "road and rail in the same HydroBASINS level 12 basin."
        ),
        "license": "other",
        "citation": OSM_CITATION,
        "processing": [
            "open-gira NbS suitability and opportunity areas",
            "join with EAD per HydroBASINS level 12 basin (combine_with_ead)",
            "rewrite as GeoParquet 1.1",
        ],
        "dimensions": ["osm_extract", "nbs"],
        "paths": ["nbs-adaptation/{osm_extract}/{nbs}_with_EAD.parquet"],
        "constraints": {
            "nbs": "river_basin_afforestation|mangrove|landslide_slope_vegetation"
        },
        "item": "{osm_extract}_{nbs}",
    },
    "admin_boundaries": {
        "title": "Administrative boundaries (GADM 3.6, simplified)",
        "description": (
            "GADM 3.6 boundaries at admin levels 0-2, simplified to 0.01 degrees "
            "(open-gira simplify_admin_bounds)."
        ),
        # GADM: non-commercial use; redistribution needs permission
        "license": "other",
        "citation": "GADM (2018) GADM database of Global Administrative Areas, version 3.6. https://gadm.org",
        "processing": [
            "simplify GADM 3.6 levels to 0.01 degrees",
            "rewrite as GeoParquet 1.1",
        ],
        "dimensions": ["admin_level"],
        "paths": ["input/admin-boundaries/admin-level-{admin_level}.geoparquet"],
        "constraints": {"admin_level": "[0-2]"},
        "item": "admin-level-{admin_level}",
    },
    "hydrobasins_gadm": {
        "title": "HydroBASINS with GADM codes",
        "description": (
            "HydroBASINS v1c level 12 basins with the GADM 3.6 level 0-2 codes "
            "and names of the region containing each basin centroid."
        ),
        "license": "other",
        "citation": (
            "Lehner, B., Grill G. (2013) Global river hydrography and network "
            "routing: baseline data and new approaches to study the world's large "
            "river systems. Hydrological Processes, 27(15): 2171-2186; GADM 3.6."
        ),
        "processing": [
            "merge HydroBASINS v1c regions",
            "join GADM 3.6 codes by basin centroid (hydrobasins_add_admin_codes)",
            "rewrite as GeoParquet 1.1",
        ],
        "dimensions": ["level"],
        "paths": ["input/hydrobasins/hybas_lev{level}_v1c_with_gadm_codes.geoparquet"],
        "constraints": {"level": r"\d+"},
        "item": "hybas_lev{level}_v1c_with_gadm_codes",
    },
}


class ResultsConfigError(ValueError):
    pass


class RunImmutableError(Exception):
    """A run would change content that is already published (or written)."""


@dataclass
class Output:
    """One open-gira output file registered as one item."""

    layer: str
    item_id: str
    path: Path  # absolute
    source_path: str  # relative to results_dir
    properties: dict


@dataclass
class Layer:
    id: str
    spec: dict
    outputs: list = field(default_factory=list)


def as_bool(value) -> bool:
    """A config flag; ``--config`` passes nested values as strings ("false")."""
    if isinstance(value, str):
        if value.strip().lower() in ("false", "no", "off", "0", "", "null", "none"):
            return False
        if value.strip().lower() in ("true", "yes", "on", "1"):
            return True
        raise ResultsConfigError(f"expected true or false, not {value!r}")
    return bool(value)


def _opt(value):
    """An optional config string; ``--config`` may pass null as "None"/"null"."""
    if value is None or (isinstance(value, str) and value.strip() in ("", "null", "None", "~")):
        return None
    return value


def _value(text: str):
    return int(text) if text.isdigit() else text


def _item_id(template: str, values: dict) -> str:
    raw = template.format(**{k: ("" if v is None else v) for k, v in values.items()})
    item_id = re.sub(r"[^a-z0-9_.-]", "_", raw.lower()).strip("_")
    if not ITEM_RE.match(item_id):
        raise ResultsConfigError(f"item id {item_id!r} (from {template!r}) is invalid")
    return item_id


def pattern_regex(pattern: str, constraints: dict) -> re.Pattern:
    """Regex for a path pattern with ``{name}`` placeholders."""
    out, pos = [], 0
    for m in PLACEHOLDER_RE.finditer(pattern):
        out.append(re.escape(pattern[pos : m.start()]))
        out.append(f"(?P<{m[1]}>{constraints.get(m[1], DEFAULT_CONSTRAINT)})")
        pos = m.end()
    out.append(re.escape(pattern[pos:]))
    return re.compile("^" + "".join(out) + "$")


def canonical_hash(data) -> str:
    """sha256 of ``data`` as canonical JSON (sorted keys, no whitespace)."""
    text = json.dumps(data, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(text.encode()).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_state(repo: str | os.PathLike) -> tuple[str, bool]:
    """(HEAD commit, dirty) of the open-gira checkout; dirty ignores untracked files."""
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            cwd=repo,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as e:
        raise ResultsConfigError(
            f"cannot read the open-gira git commit in {repo}: {e}"
        ) from e
    return commit, bool(status)


def to_geoparquet(src: Path, dest: Path) -> None:
    """Rewrite a GeoParquet file as GeoParquet 1.1 in EPSG:4326 with a bbox
    covering column. A named index (e.g. HYBAS_ID) becomes an ordinary column,
    so readers other than pandas see it; an unnamed index is dropped."""
    import geopandas

    gdf = geopandas.read_parquet(src)
    named = [n for n in gdf.index.names if n is not None]
    gdf = gdf.reset_index(drop=not named)
    if gdf.crs is None:
        raise ResultsConfigError(f"{src} has no CRS")
    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs(epsg=4326)
    dest.parent.mkdir(parents=True, exist_ok=True)
    gdf.to_parquet(dest, index=False, schema_version="1.1.0", write_covering_bbox=True)


class ResultsPublisher:
    """The ``publish_results`` block of the workflow config."""

    def __init__(self, config: dict, repo: str | os.PathLike = "."):
        raw = (config or {}).get("publish_results") or {}
        self.config = config or {}
        self.cfg = {**DEFAULTS, **raw}
        for key in ("run", "remote", "input_lock"):
            self.cfg[key] = _opt(self.cfg[key])
        self.repo = Path(repo)
        overrides = self.cfg["layers"] or {}
        unknown = [k for k, v in overrides.items() if k not in DEFAULT_LAYERS and not (v or {}).get("paths")]
        if unknown:
            raise ResultsConfigError(
                f"publish_results.layers: unknown layers {unknown} (new layers need paths)"
            )
        self.layers = {}
        for layer_id in list(DEFAULT_LAYERS) + [k for k in overrides if k not in DEFAULT_LAYERS]:
            spec = {"enabled": True, **DEFAULT_LAYERS.get(layer_id, {}), **(overrides.get(layer_id) or {})}
            if as_bool(spec.get("enabled", True)):
                self.layers[layer_id] = spec

    @property
    def run_config(self) -> dict:
        """The workflow config the run records (``inputs/config.yaml``,
        ``irv:config_hash``): everything but ``publish_results``, so publish
        options do not change a run's identity."""
        return {k: v for k, v in self.config.items() if k != "publish_results"}

    @property
    def enabled(self) -> bool:
        return as_bool(self.cfg["enabled"])

    @property
    def results_dir(self) -> Path:
        return Path(self.cfg["results_dir"])

    @property
    def catalogue_dir(self) -> Path:
        return Path(self.cfg["catalogue_dir"])

    def check(self) -> None:
        if not self.enabled:
            return
        run = self.cfg["run"]
        if run is not None and not RUN_RE.match(str(run)):
            raise ResultsConfigError(
                f"publish_results.run {run!r} must match {RUN_RE.pattern}, e.g. 20261124-fc04e93-r1"
            )
        for layer_id, spec in self.layers.items():
            if not LAYER_RE.match(layer_id):
                raise ResultsConfigError(f"layer id {layer_id!r} must match {LAYER_RE.pattern}")
            for key in ("paths", "item", "title", "license", "citation"):
                if not spec.get(key):
                    raise ResultsConfigError(f"publish_results.layers.{layer_id}: no {key}")
            for pattern in spec["paths"]:
                if pattern.startswith("/") or ".." in pattern.split("/"):
                    raise ResultsConfigError(
                        f"publish_results.layers.{layer_id}: paths are relative to results_dir"
                    )

    # -- discovery ------------------------------------------------------------

    def discover(self) -> dict[str, Layer]:
        """Layers with the output files found under results_dir."""
        root = self.results_dir
        if not root.is_dir():
            raise FileNotFoundError(f"publish_results.results_dir {root} does not exist")
        found = {}
        for layer_id, spec in self.layers.items():
            layer = Layer(layer_id, spec)
            constraints = spec.get("constraints") or {}
            seen = set()
            for pattern in spec["paths"]:
                regex = pattern_regex(pattern, constraints)
                glob = PLACEHOLDER_RE.sub("*", pattern)
                for path in sorted(root.glob(glob)):
                    rel = path.relative_to(root).as_posix()
                    m = regex.match(rel)
                    if not m or not path.is_file() or rel in seen:
                        continue
                    seen.add(rel)
                    values = {k: _value(v) for k, v in m.groupdict().items()}
                    props = {d: values.get(d) for d in spec.get("dimensions") or []}
                    props.update(values)
                    item_id = _item_id(spec["item"], {**dict.fromkeys(spec.get("dimensions") or []), **values})
                    layer.outputs.append(Output(layer_id, item_id, path.resolve(), rel, props))
            ids = [o.item_id for o in layer.outputs]
            dupes = sorted({i for i in ids if ids.count(i) > 1})
            if dupes:
                raise ResultsConfigError(f"layer {layer_id}: duplicate item ids {dupes}")
            if not layer.outputs:
                if as_bool(spec.get("required", False)):
                    raise FileNotFoundError(
                        f"layer {layer_id}: no file under {root} matches {spec['paths']}"
                    )
                continue
            found[layer_id] = layer
        return found

    # -- provenance -----------------------------------------------------------

    def input_lock(self) -> Path | None:
        path = self.cfg["input_lock"]
        if path:
            if not os.path.exists(path):
                raise FileNotFoundError(f"publish_results.input_lock {path} does not exist")
            return Path(path)
        datapkg = self.config.get("datapkg") or {}
        lock = datapkg.get("lock_file")
        if lock and any((s or {}).get("enabled") for s in (datapkg.get("sources") or {}).values()):
            if os.path.exists(lock):
                return Path(lock)
        return None

    def run_id(self, commit: str, today: dt.date | None = None) -> str:
        if self.cfg["run"]:
            return str(self.cfg["run"])
        today = today or dt.datetime.now(dt.timezone.utc).date()
        return f"{today:%Y%m%d}-{commit[:7]}-r1"

    def run_root(self, run: str) -> Path:
        return self.catalogue_dir / run

    # -- build ----------------------------------------------------------------

    def build(self, log=print, commit: str | None = None, dirty: bool | None = None) -> Path:
        """Write (or confirm) the local run catalogue; return the run root.

        Idempotent: rebuilding identical outputs is a no-op. Different content
        for an existing run raises ``RunImmutableError`` (bump ``-rN``)."""
        from irv_datapkg.catalog import (
            CatalogWriter,
            ImmutableError,
            build_collection,
            build_item,
        )

        self.check()
        if commit is None or dirty is None:
            git_commit, git_dirty = git_state(self.repo)
            commit = commit or git_commit
            dirty = git_dirty if dirty is None else dirty
        run = self.run_id(commit)
        layers = self.discover()
        if not layers:
            raise FileNotFoundError(
                f"no publishable outputs under {self.results_dir} (layers: {', '.join(self.layers)})"
            )
        root = self.run_root(run)
        root_json = root / "catalog.json"
        existing = json.loads(root_json.read_text()) if root_json.exists() else None
        if existing is not None:
            had = sorted(
                lk["href"].split("/")[1] for lk in existing["links"] if lk["rel"] == "child"
            )
            if had != sorted(layers):
                raise RunImmutableError(
                    f"run {run} at {root} has layers {had}, now found {sorted(layers)}; "
                    "use a new run id (bump -rN)"
                )

        config_hash = canonical_hash(self.run_config)
        lock = self.input_lock()
        lock_info = None
        if lock is not None:
            lock_data = yaml.safe_load(lock.read_text()) or {}
            lock_info = {
                "href": "./inputs/datapkg.lock.yaml",
                "sha256": sha256_file(lock),
                "release": lock_data.get("release"),
                "base": lock_data.get("base"),
            }
        provenance = {
            "irv:producer": PRODUCER,
            "irv:run": run,
            "irv:commit": commit,
            "irv:dirty": bool(dirty),
            "irv:config_hash": config_hash,
            "irv:input_lock": lock_info,
        }
        if existing is not None:
            changed = {k: (existing.get(k), v) for k, v in provenance.items() if existing.get(k) != v}
            if changed:
                raise RunImmutableError(
                    f"run {run} already exists at {root} with different provenance "
                    f"({', '.join(f'{k}: {a} -> {b}' for k, (a, b) in changed.items())}); "
                    "use a new run id (bump -rN)"
                )
            created = existing["irv:created"]
        else:
            created = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        retrieved = created[:10]

        self._write_inputs(root, lock, existing is not None)
        writer = CatalogWriter(root, title=f"open-gira results {run}")
        staging = self.catalogue_dir / ".staging" / run
        try:
            for layer in layers.values():
                spec = layer.spec
                writer.add_collection(
                    build_collection(
                        layer.id,
                        title=spec["title"],
                        description=spec.get("description") or spec["title"],
                        license=spec["license"],
                        citation=spec["citation"],
                        upstream_url=REPOSITORY,
                        upstream_version=commit,
                        processing=spec.get("processing") or [],
                        dimensions=spec.get("dimensions") or [],
                        keywords=["open-gira", "results"],
                    )
                )
                for out in layer.outputs:
                    tmp = staging / layer.id / f"{out.item_id}.parquet"
                    to_geoparquet(out.path, tmp)
                    item = build_item(
                        tmp,
                        layer.id,
                        run,
                        out.item_id,
                        properties={**out.properties, "irv:source_path": out.source_path},
                        source_url=f"open-gira://results/{out.source_path}",
                        source_filename=os.path.basename(out.source_path),
                        retrieved=retrieved,
                        commit=commit,
                        title=out.source_path,
                    )
                    try:
                        writer.add_item(item, tmp)
                    except ImmutableError as e:
                        raise RunImmutableError(
                            f"{layer.id}/{out.item_id} differs from run {run} as written: {e}; "
                            "use a new run id (bump -rN)"
                        ) from e
                    log(f"{layer.id}/{out.item_id} <- {out.source_path}")
        finally:
            shutil.rmtree(staging, ignore_errors=True)

        doc = json.loads(root_json.read_text())
        doc.update(
            {
                "id": f"{PRODUCER}-{run}",
                "title": f"open-gira results {run}",
                "description": (
                    f"open-gira outputs published for visualisation: run {run}, "
                    f"open-gira commit {commit[:7]}"
                ),
                **provenance,
                "irv:created": created,
            }
        )
        if existing is not None and existing != doc:
            raise RunImmutableError(
                f"run {run} root catalogue would change (layers added or removed?); "
                "use a new run id (bump -rN)"
            )
        root_json.write_text(json.dumps(doc, indent=2))
        problems = self.validate(root)
        if problems:
            raise RunImmutableError(f"run {run} is not a valid results run:\n  " + "\n  ".join(problems))
        update_index(str(self.catalogue_dir), run)
        return root

    def _write_inputs(self, root: Path, lock: Path | None, exists: bool) -> None:
        inputs = root / "inputs"
        inputs.mkdir(parents=True, exist_ok=True)
        config_path = inputs / "config.yaml"
        text = yaml.safe_dump(json.loads(json.dumps(self.run_config, default=str)), sort_keys=True)
        if not (exists and config_path.exists()):
            config_path.write_text(text)
        if lock is not None and not (inputs / "datapkg.lock.yaml").exists():
            shutil.copyfile(lock, inputs / "datapkg.lock.yaml")

    @staticmethod
    def validate(root: Path) -> list:
        """Problems with a local run root: irv-datapkg validation (checksums
        included) plus the results-run fields of catalogue-spec section 8."""
        from irv_datapkg.catalog import validate as v

        problems = v.validate_catalog(str(root), check_files=True)
        doc = json.loads((root / "catalog.json").read_text())
        if "results_run" in v.schema()["$defs"]:
            problems += [f"catalog.json: {e}" for e in v.check(doc, "results_run")]
            return problems
        # irv-datapkg without the results_run schema: the same checks by hand
        for key in ("irv:producer", "irv:run", "irv:commit", "irv:config_hash", "irv:input_lock", "irv:created"):
            if key not in doc:
                problems.append(f"catalog.json: missing {key}")
        if doc.get("irv:run") != root.name or not RUN_RE.match(root.name):
            problems.append(f"catalog.json: irv:run {doc.get('irv:run')!r} does not match {root.name}")
        lock = doc.get("irv:input_lock")
        if lock and sha256_file(root / lock["href"]) != lock["sha256"]:
            problems.append("inputs/datapkg.lock.yaml: sha256 does not match irv:input_lock")
        for link in doc.get("links", []):
            if link["rel"] == "child":
                coll = json.loads((root / link["href"]).read_text())
                if coll.get("irv:versions") != [root.name]:
                    problems.append(f"{link['href']}: irv:versions must be [{root.name!r}]")
        return problems

    # -- publish --------------------------------------------------------------

    def publish(self, run_root: Path, dry_run: bool | None = None, log=print) -> dict:
        """Sync a local run root to ``{remote}/{run}`` and add it to the remote
        index. Refuses a dirty run (unless ``allow_dirty``) and any change to a
        run already on the remote. Returns a report dict."""
        from irv_datapkg.publish import publish

        remote = self.cfg["remote"]
        if not remote:
            raise ResultsConfigError(
                "publish_results.remote must be set, e.g. s3://nismod/irv-datapkg/results/open-gira"
            )
        dry_run = as_bool(self.cfg["dry_run"]) if dry_run is None else dry_run
        run_root = Path(run_root)
        doc = json.loads((run_root / "catalog.json").read_text())
        run = doc["irv:run"]
        if doc.get("irv:dirty") and not as_bool(self.cfg["allow_dirty"]):
            raise RunImmutableError(
                f"run {run} was built from a working tree with uncommitted changes; "
                "commit them and rebuild, or set publish_results.allow_dirty"
            )
        problems = self.validate(run_root)
        if problems:
            raise RunImmutableError("refusing to publish an invalid run:\n  " + "\n  ".join(problems))
        remote_run = remote.rstrip("/") + "/" + run
        options = self.cfg["storage_options"] or {}
        plan = publish(str(run_root), remote_run, include_private=False, dry_run=True, remote_options=options)
        changed = [a for a in plan.actions if a.action not in ("skip", "upload")]
        published = any(a.path == "catalog.json" and a.action != "upload" for a in plan.actions)
        if published:
            changed += [a for a in plan.actions if a.action == "upload"]
        if changed:
            details = "\n".join(f"  {a.path}: {a.action} {a.reason}".rstrip() for a in changed)
            raise RunImmutableError(
                f"run {run} is already published at {remote_run} with different content; "
                f"publish a new run id instead.\n{details}"
            )
        summary = plan
        if not dry_run:
            summary = publish(str(run_root), remote_run, include_private=False, remote_options=options, log=log)
            update_index(remote, run, options)
        report = {
            "run": run,
            "remote": remote_run,
            "dry_run": dry_run,
            "index": remote.rstrip("/") + "/catalog.json",
            **summary.to_dict(),
        }
        log(summary.format())
        if dry_run:
            log(f"dry run: nothing uploaded; would add {run} to {report['index']}")
        return report


def update_index(results_root: str, run: str, storage_options: dict | None = None) -> None:
    """Add ``run`` to ``{results_root}/catalog.json``, the index of published runs."""
    import fsspec

    fs, path = fsspec.core.url_to_fs(str(results_root), **(storage_options or {}))
    index_path = path.rstrip("/") + "/catalog.json"
    if fs.exists(index_path):
        with fs.open(index_path, "r") as f:
            index = json.load(f)
    else:
        index = {
            "type": "Catalog",
            "stac_version": "1.0.0",
            "id": f"{PRODUCER}-results",
            "title": "open-gira results",
            "description": "Published open-gira runs (irv-datapkg catalogue-spec section 8)",
            "links": [{"rel": "root", "href": "./catalog.json", "type": "application/json"}],
        }
    href = f"./{run}/catalog.json"
    if any(lk["rel"] == "child" and lk["href"] == href for lk in index["links"]):
        return
    index["links"].append({"rel": "child", "href": href, "type": "application/json", "title": run})
    fs.makedirs(path, exist_ok=True)
    with fs.open(index_path, "w") as f:
        json.dump(index, f, indent=2)


def write_report(report: dict, path: str | os.PathLike) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2, default=str))
    return path


__all__ = [
    "DEFAULT_LAYERS",
    "DEFAULTS",
    "ResultsConfigError",
    "ResultsPublisher",
    "RunImmutableError",
    "canonical_hash",
    "pattern_regex",
    "update_index",
    "write_report",
]
