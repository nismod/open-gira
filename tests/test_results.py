"""Unit tests for open_gira.results (publishing results for visualisation, WP12)."""

import json
import shutil

import pyarrow.parquet as pq
import pytest
import yaml

from irv_datapkg.catalog import Catalog
from open_gira.results import (
    DEFAULT_LAYERS,
    ResultsConfigError,
    ResultsPublisher,
    RunImmutableError,
    pattern_regex,
)
from tests.integration import results_fixture

COMMIT = "fc04e937" + "0" * 32
RUN = "20261124-fc04e93-r1"


def load(path):
    with open(path) as f:
        return yaml.safe_load(f)


@pytest.fixture
def results(tmp_path):
    return results_fixture.build(tmp_path / "results")


def make(tmp_path, results, **overrides):
    config = load("tests/config/config.yaml")
    cfg = {
        "enabled": True,
        "results_dir": str(results),
        "catalogue_dir": str(tmp_path / "catalogue"),
        "remote": str(tmp_path / "remote" / "results" / "open-gira"),
        **overrides,
    }
    config["publish_results"] = cfg
    return ResultsPublisher(config)


def build(pub, **kwargs):
    return pub.build(log=lambda *_: None, commit=COMMIT, dirty=False, **kwargs)


def test_disabled_by_default():
    pub = ResultsPublisher(load("config/config.yaml"))
    assert not pub.enabled
    pub.check()
    assert set(pub.layers) == set(DEFAULT_LAYERS)


def test_pattern_regex():
    regex = pattern_regex("a/{x}_b/slice-{n}.gpq", {"n": r"\d+"})
    assert regex.match("a/planet-latest_b/slice-12.gpq").groupdict() == {
        "x": "planet-latest",
        "n": "12",
    }
    assert not regex.match("a/x_y_b/slice-1.gpq")  # default: no "_" or "/"
    assert not regex.match("a/x_b/slice-z.gpq")


def test_discover_maps_rule_outputs_to_layers(tmp_path, results):
    found = make(tmp_path, results).discover()
    assert {k: [o.item_id for o in v.outputs] for k, v in found.items()} == (
        results_fixture.EXPECTED_ITEMS
    )
    (road0, _) = found["road_edges_damages"].outputs
    assert road0.properties == {
        "osm_extract": "djibouti-latest",
        "hazard": "aqueduct-river",
        "slice": 0,
    }
    assert found["admin_boundaries"].outputs[2].properties == {"admin_level": 2}


def test_run_id_and_check(tmp_path, results):
    pub = make(tmp_path, results)
    assert pub.run_id(COMMIT, today=__import__("datetime").date(2026, 11, 24)) == RUN
    with pytest.raises(ResultsConfigError, match="must match"):
        make(tmp_path, results, run="Not_A_Run").check()
    with pytest.raises(ResultsConfigError, match="unknown layers"):
        make(tmp_path, results, layers={"nope": {"enabled": True}})


def test_build_run_catalogue(tmp_path, results):
    lock = tmp_path / "datapkg.lock.yaml"
    lock.write_text(yaml.safe_dump({"lock_version": 1, "base": "s3://x", "release": "2026.1", "datasets": {}}))
    pub = make(tmp_path, results, run=RUN, input_lock=str(lock))
    root = build(pub)
    assert root == tmp_path / "catalogue" / RUN
    assert pub.validate(root) == []

    doc = json.loads((root / "catalog.json").read_text())
    assert doc["irv:producer"] == "open-gira"
    assert doc["irv:run"] == RUN
    assert doc["irv:commit"] == COMMIT
    assert doc["irv:dirty"] is False
    assert len(doc["irv:config_hash"]) == 64
    assert doc["irv:input_lock"]["release"] == "2026.1"
    assert (root / "inputs" / "datapkg.lock.yaml").read_text() == lock.read_text()
    assert "publish_results" not in load(root / "inputs" / "config.yaml")

    cat = Catalog.open(str(root))
    assert sorted(cat.datasets()) == sorted(results_fixture.EXPECTED_ITEMS)
    assert cat.version("rail_edges") == RUN
    (item,) = cat.items("road_edges_damages", hazard="aqueduct-river", slice=1)
    assert item.properties["irv:source_path"].endswith("EAD_and_cost_per_RP/slice-1.geoparquet")
    assert item.asset.source_filename == "slice-1.geoparquet"
    assert item.asset.fields["irv:commit"] == COMMIT
    # GeoParquet 1.1 in EPSG:4326 with a bbox covering column
    meta = pq.ParquetFile(item.asset.href)
    geo = json.loads(meta.metadata.metadata[b"geo"])
    assert geo["version"] == "1.1.0"
    assert geo["columns"]["geometry"]["covering"]["bbox"]["xmin"] == ["bbox", "xmin"]
    assert 42 < item.stac["bbox"][0] < 44  # reprojected from EPSG:3857
    # a named index becomes a column (HydroBASINS are indexed by HYBAS_ID)
    hb = cat.item("hydrobasins_gadm", "hybas_lev12_v1c_with_gadm_codes")
    assert "HYBAS_ID" in pq.ParquetFile(hb.asset.href).schema_arrow.names

    index = json.loads((tmp_path / "catalogue" / "catalog.json").read_text())
    assert [lk["title"] for lk in index["links"] if lk["rel"] == "child"] == [RUN]


def test_rebuild_is_idempotent_and_runs_are_immutable(tmp_path, results):
    pub = make(tmp_path, results, run=RUN)
    root = build(pub)
    before = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    assert build(pub) == root
    assert {p: p.read_bytes() for p in root.rglob("*") if p.is_file()} == before

    # changed output for the same run id
    results_fixture.edges("rail", "tag_railway", ["rail", "rail", "rail"], n=2).to_parquet(
        results / "djibouti-latest_filter-rail" / "edges.gpq"
    )
    with pytest.raises(RunImmutableError, match="bump -rN"):
        build(pub)
    # a different commit for the same run id
    with pytest.raises(RunImmutableError, match="different provenance"):
        make(tmp_path, results, run=RUN).build(log=lambda *_: None, commit="1" * 40, dirty=False)
    # a new run id is fine
    assert build(make(tmp_path, results, run="20261124-fc04e93-r2")).name.endswith("-r2")


def test_layer_overrides(tmp_path, results):
    pub = make(tmp_path, results, layers={"admin_boundaries": {"enabled": False}})
    assert "admin_boundaries" not in pub.discover()
    pub = make(tmp_path, results, layers={"rail_nodes": {"required": True, "paths": ["nope/{x}.gpq"]}})
    with pytest.raises(FileNotFoundError, match="rail_nodes"):
        pub.discover()


def test_publish_dry_run_then_publish(tmp_path, results):
    pub = make(tmp_path, results, run=RUN)
    root = build(pub)
    remote = tmp_path / "remote" / "results" / "open-gira"

    report = pub.publish(root, log=lambda *_: None)  # dry_run: true by default
    assert report["dry_run"] and not remote.exists()
    assert report["counts"]["upload"] > 0

    report = pub.publish(root, dry_run=False, log=lambda *_: None)
    assert not report["dry_run"]
    cat = Catalog.open(str(remote / RUN))
    item = cat.item("rail_nodes", "djibouti-latest")
    out = cat.fetch(item, tmp_path / "nodes.parquet", cache=False)
    assert out.stat().st_size == item.asset.size
    index = json.loads((remote / "catalog.json").read_text())
    assert [lk["href"] for lk in index["links"] if lk["rel"] == "child"] == [f"./{RUN}/catalog.json"]

    # re-publishing the same run is a no-op
    again = pub.publish(root, dry_run=False, log=lambda *_: None)
    assert again["counts"]["upload"] == 0

    # a remote run with different content is refused, before anything is written
    shutil.rmtree(tmp_path / "catalogue")
    results_fixture.edges("rail", "tag_railway", ["rail", "rail", "rail"], n=2).to_parquet(
        results / "djibouti-latest_filter-rail" / "edges.gpq"
    )
    changed = build(make(tmp_path, results, run=RUN))
    with pytest.raises(RunImmutableError, match="already published"):
        pub.publish(changed, dry_run=False, log=lambda *_: None)


def test_publish_refuses_dirty_runs(tmp_path, results):
    pub = make(tmp_path, results, run=RUN)
    root = pub.build(log=lambda *_: None, commit=COMMIT, dirty=True)
    with pytest.raises(RunImmutableError, match="uncommitted"):
        pub.publish(root, log=lambda *_: None)
    pub = make(tmp_path, results, run=RUN, allow_dirty=True)
    assert pub.publish(root, log=lambda *_: None)["dry_run"]


def test_publish_needs_remote(tmp_path, results):
    pub = make(tmp_path, results, run=RUN, remote=None)
    with pytest.raises(ResultsConfigError, match="remote"):
        pub.publish(build(pub), log=lambda *_: None)
