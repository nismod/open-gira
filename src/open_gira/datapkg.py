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
import shutil
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import yaml

# first irv-datapkg release expected to ship ``irv_datapkg.catalog``
# TODO: confirm once irv-datapkg publishes the client to PyPI
MIN_IRV_DATAPKG = "0.3.0"

DEFAULTS = {
    "base": None,
    "private_base": None,
    "release": None,
    "lock_file": None,
    "cache_dir": None,
    "storage_options": {},
    "link": "copy",
    "sources": {},
}

LOCK_RULE = "datapkg_lock"
RULE_NAME_RE = re.compile(r"[^A-Za-z0-9_]")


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

    def check(self) -> None:
        """Parse-time validation, so mistakes fail before any job runs."""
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
        if self.cfg["link"] not in ("copy", "hardlink"):
            raise DatapkgConfigError("datapkg.link must be 'copy' or 'hardlink'")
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
            with open(self.lock_file) as f:
                lock = yaml.safe_load(f) or {}
            stale = []
            if str(lock.get("release")) != str(self.cfg["release"]):
                stale.append(f"release {lock.get('release')} != {self.cfg['release']}")
            missing = sorted(set(self.sources) - set(lock.get("datasets") or {}))
            if missing:
                stale.append(f"datasets not locked: {', '.join(missing)}")
            if stale:
                raise DatapkgConfigError(
                    f"{self.lock_file} is stale ({'; '.join(stale)}). Delete it and run "
                    f"`snakemake -c1 -- {self.lock_file}` (rule {LOCK_RULE}) to re-lock, "
                    "then commit the result."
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
        return catalog

    def _client_kwargs(self) -> dict:
        kwargs = {"storage_options": self.cfg["storage_options"] or {}}
        if self.cfg["cache_dir"]:
            kwargs["cache_dir"] = os.path.abspath(self.cfg["cache_dir"])
        return kwargs

    def open_unlocked(self):
        """The catalogue at ``base``, pinned to ``release`` (or latest)."""
        kwargs = self._client_kwargs()
        if self.cfg["private_base"]:
            kwargs["private_base"] = self.cfg["private_base"]
        return self._client().Catalog.open(
            self.cfg["base"], release=self.cfg["release"], **kwargs
        )

    def catalog(self):
        """Catalogue view used for fetching: from the lock file when configured."""
        if self._catalog is None:
            if self.lock_file:
                if not os.path.exists(self.lock_file):
                    raise FileNotFoundError(
                        f"{self.lock_file} missing: it is created by rule {LOCK_RULE}"
                    )
                self._catalog = self._client().Catalog.from_lock(
                    self.lock_file, **self._client_kwargs()
                )
            else:
                self._catalog = self.open_unlocked()
        return self._catalog

    def write_lock(self, path: str) -> Path:
        """Write ``datapkg.lock.yaml`` for every enabled dataset."""
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        return self.open_unlocked().write_lock(path, datasets=sorted(self.sources))

    # -- selection and fetching ----------------------------------------------

    def select(self, dataset: str, spec: dict, wildcards: dict | None = None) -> list:
        """Items of ``dataset`` matching ``spec`` (``item`` id and/or ``filters``),
        with ``{WILDCARD}`` placeholders substituted."""
        wildcards = dict(wildcards or {})
        cat = self.catalog()
        upstream = spec.get("upstream_version")
        if upstream is not None:
            version = cat.version(dataset)
            wanted = _format(str(upstream), wildcards)
            if not version.startswith(f"{wanted}-r"):
                raise DatapkgConfigError(
                    f"{dataset}: requested upstream version {wanted}, but the catalogue "
                    f"view pins {version}"
                )
        filters = {
            k: _format(v, wildcards) for k, v in (spec.get("filters") or {}).items()
        }
        items = cat.items(dataset, **filters)
        if "item" in spec:
            wanted_id = _format(spec["item"], wildcards)
            items = [i for i in items if i.id == wanted_id]
        return items

    def fetch_file(self, dataset: str, spec: dict, dest: str, wildcards=None) -> Path:
        """Fetch exactly one item to ``dest``, converting format by suffix if needed."""
        items = self.select(dataset, spec, wildcards)
        if len(items) != 1:
            ids = [i.id for i in items]
            raise DatapkgConfigError(
                f"{dataset} -> {dest}: expected exactly one matching item, got {len(items)} {ids}"
            )
        return self.place(items[0], dest, spec)

    def fetch_hazard_dir(self, dataset: str, spec: dict, target_dir: str) -> list:
        """Fetch every matching raster into ``target_dir`` (the hazard ``raw/`` folder).

        Files are named after the upstream file (basename of the asset's
        ``irv:source_url``) by default, because downstream tables use the
        raster basename as a column/key. ``filename: item`` uses the catalogue
        file name instead.
        """
        items = self.select(dataset, spec)
        if not items:
            raise DatapkgConfigError(f"{dataset}: no items match {spec.get('filters')}")
        Path(target_dir).mkdir(parents=True, exist_ok=True)
        written = []
        for item in items:
            name = self.dest_name(item, spec.get("filename", "source"))
            dest = os.path.join(target_dir, name)
            if os.path.basename(dest) in {os.path.basename(w) for w in written}:
                raise DatapkgConfigError(f"{dataset}: two items map to {dest}")
            written.append(str(self.place(item, dest, spec)))
        return written

    @staticmethod
    def dest_name(item, mode: str = "source") -> str:
        asset = item.asset
        if mode == "source":
            source = asset.fields.get("irv:source_url") or ""
            name = os.path.basename(source.split("?")[0].rstrip("/"))
            if Path(name).suffix.lower() == Path(asset.filename).suffix.lower():
                return name
        elif mode != "item":
            raise DatapkgConfigError(f"filename must be 'source' or 'item', not {mode}")
        return asset.filename

    def place(self, item, dest, spec: dict | None = None) -> Path:
        """Fetch ``item`` (sha256-verified, cached) and write it at ``dest``."""
        spec = spec or {}
        cached = Path(self.catalog().fetch(item))
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        src_suffix, dest_suffix = cached.suffix.lower(), dest.suffix.lower()
        same = src_suffix == dest_suffix or {src_suffix, dest_suffix} <= {
            ".tif",
            ".tiff",
        }
        if same:
            _link_or_copy(cached, dest, self.cfg["link"])
        else:
            convert(cached, dest, spec)
        return dest


def _link_or_copy(src: Path, dest: Path, mode: str) -> None:
    if dest.exists() or dest.is_symlink():
        dest.unlink()
    if mode == "hardlink":
        try:
            os.link(src, dest)
            return
        except OSError:
            pass  # different filesystem: fall back to copying
    shutil.copyfile(src, dest)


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
