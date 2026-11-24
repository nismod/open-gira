"""
Source open-gira inputs from the irv-datapkg catalogue (WP10 stage A).

irv-datapkg publishes analysis-ready copies of the third-party datasets
open-gira uses as a static STAC catalogue. This module maps the ``datapkg``
block of the workflow config onto that catalogue and fetches items into the
same ``{OUTPUT_DIR}/input/...`` paths that the legacy ``download_*`` rules
write, so downstream rules are unchanged.

See ``docs/src/user-guide/usage/datapkg-inputs.md`` and
``workflow/datapkg/fetch.smk``.

The ``irv_datapkg.catalog`` client is imported lazily, so that a workflow with
every source disabled does not need it.
"""

import os
import re
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

# irv-datapkg release expected to ship ``irv_datapkg.catalog`` with the API
# used here (Catalog.fetch(link=), fetch_locked, LockFile, write_lock(select=),
# lock_matches, Asset.source_filename, from_lock(base=)).
# TODO(WP10): confirm once irv-datapkg 0.3.0 is published to PyPI
MIN_IRV_DATAPKG = "0.3.0"

DEFAULTS = {
    "base": None,
    "private_base": None,
    "mirror": None,
    "release": None,
    "lock_file": None,
    "cache_dir": None,
    "storage_options": {},
    "link": "copy",
    "sources": {},
}

LINK_MODES = ("copy", "hardlink", "symlink")
LOCK_RULE = "datapkg_lock"
CHECK_LOCK_RULE = "datapkg_check_lock"
RULE_NAME_RE = re.compile(r"[^A-Za-z0-9_]")
# "{NAME}": a value that is exactly one wildcard
WILDCARD_RE = re.compile(r"^\{(\w+)\}$")
# "a|b|c": a wildcard constraint that is a list of literal values
ALTERNATIVES_RE = re.compile(r"^[\w.:-]+(\|[\w.:-]+)*$")


class DatapkgConfigError(ValueError):
    pass


@dataclass
class FileOutput:
    """One ``{OUTPUT_DIR}/<path>`` produced from one catalogue item."""

    dataset: str
    key: str
    spec: dict
    replaces: tuple  # names of the legacy rules this output bypasses

    @property
    def rule_name(self) -> str:
        return RULE_NAME_RE.sub("_", f"datapkg_{self.dataset}_{self.key}")

    @property
    def path(self) -> str:
        return self.spec["path"]

    @property
    def wildcard_constraints(self) -> dict:
        return dict(self.spec.get("wildcard_constraints") or {})


def _format(value, wildcards: dict):
    """Substitute ``{WILDCARD}`` in strings (recursively in lists)."""
    if isinstance(value, str):
        return value.format(**wildcards)
    if isinstance(value, (list, tuple)):
        return [_format(v, wildcards) for v in value]
    return value


_DYNAMIC = object()  # a selection value only known once wildcards are


def _static(value, constraints: dict):
    """A selection value as known before wildcards are: the value itself, a
    list of values for ``"{NAME}"`` constrained to ``a|b|c``, or _DYNAMIC."""
    if isinstance(value, (list, tuple)):
        values = [_static(v, constraints) for v in value]
        if any(v is _DYNAMIC for v in values):
            return _DYNAMIC
        return [x for v in values for x in (v if isinstance(v, list) else [v])]
    if not isinstance(value, str) or "{" not in value:
        return value
    m = WILDCARD_RE.match(value)
    constraint = str(constraints.get(m[1], "")) if m else ""
    if constraint and ALTERNATIVES_RE.match(constraint):
        return constraint.split("|")
    return _DYNAMIC


def _lock_entries(spec: dict) -> list:
    """Lock selection entries (item ids or a filter dict) covering every item
    ``spec`` can select, for any wildcard values. ``[{}]`` means all items."""
    constraints = spec.get("wildcard_constraints") or {}
    if "item" in spec:
        ids = _static(spec["item"], constraints)
        if ids is not _DYNAMIC:
            return [str(i) for i in ids] if isinstance(ids, list) else [str(ids)]
    filters = {}
    for key, value in (spec.get("filters") or {}).items():
        value = _static(value, constraints)
        if value is not _DYNAMIC:
            filters[key] = value
    return [filters]


class Datapkg:
    """The ``datapkg`` block of the workflow config."""

    def __init__(self, config: dict):
        raw = (config or {}).get("datapkg") or {}
        self.cfg = {**DEFAULTS, **raw}
        self.sources = {
            dataset: dict(spec or {})
            for dataset, spec in (self.cfg["sources"] or {}).items()
            if (spec or {}).get("enabled", False)
        }
        self._catalog = None

    # -- configuration --------------------------------------------------------

    @property
    def active(self) -> bool:
        return bool(self.sources)

    @property
    def lock_file(self) -> str | None:
        return self.cfg["lock_file"]

    def lock_inputs(self) -> list:
        """Input list for fetch rules: the lock file, if locking is configured."""
        return [self.lock_file] if (self.active and self.lock_file) else []

    def file_outputs(self) -> Iterator[FileOutput]:
        for dataset, spec in self.sources.items():
            for key, out in (spec.get("outputs") or {}).items():
                replaces = spec.get("replaces") or ()
                if isinstance(replaces, str):
                    replaces = (replaces,)
                yield FileOutput(dataset, key, out, tuple(replaces))

    def hazard_source(self, hazard_key: str) -> tuple | None:
        """(dataset, spec) serving ``hazard_datasets[hazard_key]``, or None."""
        for dataset, spec in self.sources.items():
            hazards = spec.get("hazards") or {}
            if hazard_key in hazards:
                return dataset, dict(hazards[hazard_key] or {})
        return None

    def lock_selection(self) -> dict:
        """``select=`` for ``write_lock``/``lock_matches``: per enabled dataset,
        the items its outputs and hazard folders can use.

        Item ids and filter values that contain wildcards are only known per
        job. A value that is exactly ``"{NAME}"``, with a wildcard constraint
        listing literal values (``1990|2000``), locks those values; any other
        wildcard value is dropped from the filter, so the lock covers every
        item the remaining filters match.
        """
        select = {}
        for dataset, spec in self.sources.items():
            specs = list((spec.get("outputs") or {}).values())
            specs += list((spec.get("hazards") or {}).values())
            entries = []
            for s in specs:
                for entry in _lock_entries(s or {}):
                    if entry not in entries:
                        entries.append(entry)
            if {} in entries:
                entries = [{}]  # everything
            select[dataset] = entries or [{}]
        return select

    def check(self) -> None:
        """Parse-time validation, so mistakes fail before any job runs.

        The lock file is checked cheaply, from the file alone (release,
        datasets and literal item ids): no catalogue reads, since this runs
        on every Snakemake invocation. ``verify_lock`` (rule
        ``datapkg_check_lock``) compares it with the catalogue.
        """
        if not self.active:
            return
        if not self.cfg["base"]:
            raise DatapkgConfigError(
                "datapkg.base must be set when a datapkg source is enabled"
            )
        if self.lock_file and not self.cfg["release"]:
            raise DatapkgConfigError(
                "datapkg.lock_file pins a release: set datapkg.release, "
                "or set lock_file: null to follow the latest published versions"
            )
        if self.cfg["link"] not in LINK_MODES:
            raise DatapkgConfigError(
                f"datapkg.link must be one of {', '.join(LINK_MODES)}"
            )
        seen = {}
        for out in self.file_outputs():
            if "path" not in out.spec:
                raise DatapkgConfigError(
                    f"datapkg.sources.{out.dataset}.outputs.{out.key}: no path"
                )
            if out.path.startswith("/") or out.path.startswith("{OUTPUT_DIR}"):
                raise DatapkgConfigError(
                    f"datapkg.sources.{out.dataset}.outputs.{out.key}.path is relative to "
                    "{OUTPUT_DIR}, e.g. input/gridfinder/grid.gpkg"
                )
            if out.path in seen:
                raise DatapkgConfigError(
                    f"{out.path} is mapped twice ({seen[out.path]}, {out.rule_name})"
                )
            seen[out.path] = out.rule_name
        if self.lock_file and os.path.exists(self.lock_file):
            stale = self._quick_lock_problems()
            if stale:
                raise DatapkgConfigError(self._stale_message("; ".join(stale)))

    def _stale_message(self, problems: str) -> str:
        return (
            f"{self.lock_file} is stale ({problems}). Delete it and run "
            f"`snakemake -c1 -- {self.lock_file}` (rule {LOCK_RULE}) to re-lock, "
            "then commit the result."
        )

    def _quick_lock_problems(self) -> list:
        """Lock file problems visible without reading the catalogue."""
        catalog = self._client()
        try:
            lock = catalog.LockFile.load(self.lock_file)
        except catalog.CatalogError as e:
            return [str(e)]
        if str(lock.release) != str(self.cfg["release"]):
            return [f"release {lock.release} != {self.cfg['release']}"]
        problems = []
        missing = sorted(set(self.sources) - set(lock.datasets))
        if missing:
            problems.append(f"datasets not locked: {', '.join(missing)}")
        for dataset, entries in self.lock_selection().items():
            if dataset not in lock.datasets:
                continue
            ids = set(lock.item_ids(dataset))
            unlocked = sorted(e for e in entries if isinstance(e, str) and e not in ids)
            if unlocked:
                problems.append(f"{dataset} items not locked: {', '.join(unlocked)}")
        return problems

    def verify_lock(self):
        """Compare the lock file with the catalogue (``Catalog.lock_matches``):
        release pins, retirement, and every selected item locked with its
        current checksum. Reads the release manifest and the selected items.
        Returns a ``LockDiff``, truthy when the lock is up to date."""
        return self.open_unlocked().lock_matches(
            self.lock_file,
            datasets=sorted(self.sources),
            release=self.cfg["release"],
            select=self.lock_selection(),
        )

    # -- catalogue ------------------------------------------------------------

    @staticmethod
    def _client():
        try:
            from irv_datapkg import catalog
        except ImportError as e:  # pragma: no cover - depends on environment
            raise ImportError(
                f"datapkg sources need irv-datapkg>={MIN_IRV_DATAPKG} (irv_datapkg.catalog)"
            ) from e
        if not hasattr(catalog.Catalog, "fetch_locked"):  # pragma: no cover
            raise ImportError(
                f"datapkg sources need irv-datapkg>={MIN_IRV_DATAPKG}: this "
                "irv_datapkg.catalog has no Catalog.fetch_locked"
            )
        return catalog

    def _client_kwargs(self) -> dict:
        kwargs = {"storage_options": self.cfg["storage_options"] or {}}
        if self.cfg["cache_dir"]:
            kwargs["cache_dir"] = os.path.abspath(self.cfg["cache_dir"])
        return kwargs

    def open_unlocked(self):
        """The catalogue at ``mirror`` (or ``base``), pinned to ``release`` (or latest)."""
        kwargs = self._client_kwargs()
        if self.cfg["mirror"]:
            base = self.cfg["mirror"]  # private root: {mirror}-private
        else:
            base = self.cfg["base"]
            if self.cfg["private_base"]:
                kwargs["private_base"] = self.cfg["private_base"]
        return self._client().Catalog.open(
            base, release=self.cfg["release"], **kwargs
        )

    def catalog(self):
        """Catalogue view used for fetching: from the lock file when configured
        (read from ``mirror`` if set, else the base recorded in the lock)."""
        if self._catalog is None:
            if self.lock_file:
                if not os.path.exists(self.lock_file):
                    raise FileNotFoundError(
                        f"{self.lock_file} missing: it is created by rule {LOCK_RULE}"
                    )
                self._catalog = self._client().Catalog.from_lock(
                    self.lock_file, base=self.cfg["mirror"], **self._client_kwargs()
                )
            else:
                self._catalog = self.open_unlocked()
        return self._catalog

    def write_lock(self, path: str) -> Path:
        """Write ``datapkg.lock.yaml``: the items the enabled sources use.

        The lock records ``base``/``private_base`` from the config, even when
        reading through a ``mirror``, so it stays valid for other users."""
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        return self.open_unlocked().write_lock(
            path,
            datasets=sorted(self.sources),
            select=self.lock_selection(),
            base=self.cfg["base"],
            private_base=self.cfg["private_base"],
        )

    # -- selection and fetching ----------------------------------------------

    def select(self, dataset: str, spec: dict, wildcards: dict | None = None) -> list:
        """Assets (primary asset of each item) of ``dataset`` matching ``spec``
        (``item`` id and/or ``filters``), with ``{WILDCARD}`` placeholders
        substituted.

        With a lock file, items are selected from the lock entries alone
        (item ids, and filters on the recorded item properties), so no STAC
        documents are read. Without one, or for filter keys the lock does not
        record, items are read from the catalogue; filter keys must then be
        dimensions of the collection (``items(strict=True)``). A filter value
        ``null`` matches a property that is absent or null.
        """
        wildcards = dict(wildcards or {})
        cat = self.catalog()
        lock = cat.lockfile
        if lock is not None and dataset not in lock.datasets:
            raise DatapkgConfigError(self._stale_message(f"{dataset} not locked"))
        upstream = spec.get("upstream_version")
        if upstream is not None:
            version = lock.version(dataset) if lock is not None else cat.version(dataset)
            wanted = _format(str(upstream), wildcards)
            if not version.startswith(f"{wanted}-r"):
                raise DatapkgConfigError(
                    f"{dataset}: requested upstream version {wanted}, but the catalogue "
                    f"view pins {version}"
                )
        filters = {
            k: _format(v, wildcards) for k, v in (spec.get("filters") or {}).items()
        }
        item_id = _format(spec["item"], wildcards) if "item" in spec else None

        if lock is not None:
            if item_id is not None and item_id not in lock.item_ids(dataset):
                raise DatapkgConfigError(
                    self._stale_message(f"{dataset} item {item_id} not locked")
                )
            if self._lock_records(lock, dataset, filters):
                ids = lock.select(dataset, [item_id] if item_id else (), **filters)
                return [cat.locked_asset(dataset, i) for i in ids]

        if item_id is not None and not filters:
            try:
                return [cat.item(dataset, item_id).asset]
            except self._client().CatalogError as e:
                if "not found" not in str(e):
                    raise
                return []
        items = cat.items(dataset, strict=True, **filters)
        return [i.asset for i in items if item_id is None or i.id == item_id]

    @staticmethod
    def _lock_records(lock, dataset: str, filters: dict) -> bool:
        """Whether the lock records every property ``filters`` uses."""
        if not filters:
            return True
        recorded = lock.datasets[dataset].get("properties")
        if recorded is None:
            return False
        return all(set(filters) <= set(props or {}) for props in recorded.values())

    def fetch_file(self, dataset: str, spec: dict, dest: str, wildcards=None) -> Path:
        """Fetch exactly one item to ``dest``, converting format by suffix if needed."""
        assets = self.select(dataset, spec, wildcards)
        if len(assets) != 1:
            ids = [a.item_id for a in assets]
            raise DatapkgConfigError(
                f"{dataset} -> {dest}: expected exactly one matching item, got {len(assets)} {ids}"
            )
        return self.place(assets[0], dest, spec)

    def fetch_hazard_dir(self, dataset: str, spec: dict, target_dir: str) -> list:
        """Fetch every matching raster into ``target_dir`` (the hazard ``raw/`` folder).

        Files are named after the upstream file (``Asset.source_filename``)
        by default, because downstream tables use the raster basename as a
        column/key. ``filename: item`` uses the catalogue file name instead.
        """
        assets = self.select(dataset, spec)
        if not assets:
            raise DatapkgConfigError(f"{dataset}: no items match {spec.get('filters')}")
        Path(target_dir).mkdir(parents=True, exist_ok=True)
        written = []
        for asset in assets:
            name = self.dest_name(asset, spec.get("filename", "source"))
            dest = os.path.join(target_dir, name)
            if os.path.basename(dest) in {os.path.basename(w) for w in written}:
                raise DatapkgConfigError(f"{dataset}: two items map to {dest}")
            written.append(str(self.place(asset, dest, spec)))
        return written

    @staticmethod
    def dest_name(asset, mode: str = "source") -> str:
        """File name for an asset (or an item's primary asset) in a hazard folder.

        ``source``: the upstream file name (``irv:source_filename``, else the
        basename of ``irv:source_url``) when it has the asset's suffix, else
        the catalogue file name. ``item``: the catalogue file name."""
        asset = getattr(asset, "asset", asset)  # an Item: its primary asset
        if mode == "source":
            name = asset.source_filename
            if name and Path(name).suffix.lower() == Path(asset.filename).suffix.lower():
                return name
        elif mode != "item":
            raise DatapkgConfigError(f"filename must be 'source' or 'item', not {mode}")
        return asset.filename

    def place(self, asset, dest, spec: dict | None = None) -> Path:
        """Fetch ``asset`` (sha256-verified, cached) and put it at ``dest``:
        linked or copied from the cache per ``datapkg.link`` when the format
        matches, else converted from the cached file."""
        spec = spec or {}
        asset = getattr(asset, "asset", asset)  # an Item: its primary asset
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        src_suffix = Path(asset.filename).suffix.lower()
        dest_suffix = dest.suffix.lower()
        same = src_suffix == dest_suffix or {src_suffix, dest_suffix} <= {
            ".tif",
            ".tiff",
        }
        if same:
            return Path(self._fetch(asset, dest, self.cfg["link"]))
        convert(Path(self._fetch(asset)), dest, spec)
        return dest

    def _fetch(self, asset, dest=None, link: str = "copy") -> Path:
        cat = self.catalog()
        if cat.lockfile is not None:
            # lock entry alone: href, sha256, size; no STAC reads
            return cat.fetch_locked(
                asset.dataset, asset.item_id, dest, key=asset.key, link=link
            )
        return cat.fetch(asset, dest, link=link)


VECTOR_OUT = {
    ".gpkg": "GPKG",
    ".geojson": "GeoJSON",
    ".shp": "ESRI Shapefile",
    ".fgb": "FlatGeobuf",
}


def convert(src: Path, dest: Path, spec: dict) -> None:
    """Convert a catalogue asset to the format a legacy download produced.

    Supported: GeoParquet -> GeoPackage/GeoJSON/Shapefile/FlatGeobuf, and
    (Geo)Parquet -> CSV. For CSV, the geometry column is dropped; with
    ``xy_columns: [lon, lat]`` those columns are added from point geometry if
    the table does not already carry them. ``columns`` reorders/selects.
    """
    src_suffix, dest_suffix = src.suffix.lower(), dest.suffix.lower()
    if src_suffix != ".parquet":
        raise DatapkgConfigError(f"No conversion from {src_suffix} to {dest_suffix}")

    import geopandas as gpd
    import pandas as pd

    if dest_suffix in VECTOR_OUT:
        gdf = gpd.read_parquet(src)
        if "columns" in spec:
            gdf = gdf[list(spec["columns"]) + [gdf.geometry.name]]
        kwargs = {"driver": VECTOR_OUT[dest_suffix]}
        if dest_suffix == ".gpkg":
            kwargs["layer"] = spec.get("layer", dest.stem)
        if dest.exists():
            dest.unlink()
        gdf.to_file(dest, **kwargs)
    elif dest_suffix == ".csv":
        try:
            df = gpd.read_parquet(src)
        except ValueError:  # plain Parquet (no geo metadata)
            df = pd.read_parquet(src)
        if isinstance(df, gpd.GeoDataFrame):
            xy = spec.get("xy_columns")
            if xy:
                x, y = xy
                if x not in df.columns:
                    df[x] = df.geometry.x
                if y not in df.columns:
                    df[y] = df.geometry.y
            df = pd.DataFrame(df.drop(columns=df.geometry.name))
        if "columns" in spec:
            df = df[list(spec["columns"])]
        df.to_csv(dest, index=False)
    else:
        raise DatapkgConfigError(f"No conversion from {src_suffix} to {dest_suffix}")
