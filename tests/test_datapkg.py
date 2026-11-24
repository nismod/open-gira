"""Unit tests for open_gira.datapkg (irv-datapkg inputs, WP10 stage A)."""

import pandas as pd
import pytest
import yaml

from open_gira.datapkg import Datapkg, DatapkgConfigError
from tests.integration import datapkg_catalogue


def load(path):
    with open(path) as f:
        return yaml.safe_load(f)


@pytest.fixture(scope="module")
def base(tmp_path_factory):
    return datapkg_catalogue.build(tmp_path_factory.mktemp("datapkg"))


def make(catalogue_base, tmp_path, **overrides):
    cfg = load("config/config.yaml")["datapkg"]
    cfg.update(
        base=str(catalogue_base), lock_file=None, cache_dir=str(tmp_path / "cache")
    )
    for dataset in ("gridfinder", "wri_powerplants", "ghsl_pop", "aqueduct_flood"):
        cfg["sources"][dataset]["enabled"] = True
    cfg.update(overrides)
    return Datapkg({"datapkg": cfg})


def test_sources_identical_in_test_config():
    main = load("config/config.yaml")["datapkg"]["sources"]
    test = load("tests/config/config.yaml")["datapkg"]["sources"]
    assert main == test


def test_disabled_by_default():
    dp = Datapkg(load("config/config.yaml"))
    assert not dp.active
    assert list(dp.file_outputs()) == []
    assert dp.lock_inputs() == []
    assert dp.hazard_source("aqueduct-river") is None
    dp.check()


def test_rule_names_and_hazards(base, tmp_path):
    dp = make(base, tmp_path)
    names = {o.rule_name: o.replaces for o in dp.file_outputs()}
    assert names == {
        "datapkg_gridfinder_grid": ("download_gridfinder",),
        "datapkg_gridfinder_targets": ("download_gridfinder",),
        "datapkg_wri_powerplants_csv": ("download_powerplants",),
        "datapkg_ghsl_pop_pop": ("download_ghsl",),
    }
    assert dp.hazard_source("aqueduct-river") == (
        "aqueduct_flood",
        {"filters": {"hazard": "river"}},
    )


def test_wildcard_filters(base, tmp_path):
    dp = make(base, tmp_path)
    spec = dp.sources["ghsl_pop"]["outputs"]["pop"]
    items = dp.select(
        "ghsl_pop", spec, {"YEAR": "2020", "RELEASE": "R2023A", "RESOLUTION": "100"}
    )
    assert [i.id for i in items] == ["ghs_pop_e2020_globe_r2023a_54009_100_v1_0"]
    with pytest.raises(DatapkgConfigError, match="pins R2023A-r1"):
        dp.select(
            "ghsl_pop", spec, {"YEAR": "2020", "RELEASE": "R2022A", "RESOLUTION": "100"}
        )


def test_fetch_converts_to_legacy_formats(base, tmp_path):
    dp = make(base, tmp_path)
    legacy = datapkg_catalogue.legacy_files(tmp_path / "legacy")
    spec = dp.sources["wri_powerplants"]["outputs"]["csv"]
    csv = dp.fetch_file("wri_powerplants", spec, tmp_path / "out" / "pp.csv")
    assert csv.read_bytes() == legacy["csv"].read_bytes()
    pd.testing.assert_frame_equal(pd.read_csv(csv), pd.read_csv(legacy["csv"]))

    import geopandas as gpd

    spec = dp.sources["gridfinder"]["outputs"]["grid"]
    gpkg = dp.fetch_file("gridfinder", spec, tmp_path / "out" / "grid.gpkg")
    assert gpd.read_file(gpkg).equals(gpd.read_file(legacy["gpkg"]))


def test_hazard_dir_uses_upstream_names(base, tmp_path):
    dp = make(base, tmp_path, link="hardlink")
    spec = dp.hazard_source("aqueduct-river")[1]
    written = dp.fetch_hazard_dir("aqueduct_flood", spec, tmp_path / "raw")
    assert sorted(p.split("/")[-1] for p in written) == sorted(
        datapkg_catalogue.RIVER_FILES
    )


def test_exactly_one_item(base, tmp_path):
    dp = make(base, tmp_path)
    with pytest.raises(DatapkgConfigError, match="exactly one"):
        dp.fetch_file("ghsl_pop", {"filters": {"epoch": 2020}}, tmp_path / "x.tif")


def test_lock_roundtrip_and_stale_lock(base, tmp_path):
    lock = tmp_path / "datapkg.lock.yaml"
    dp = make(base, tmp_path, lock_file=str(lock))
    dp.check()  # no lock yet: fine, rule datapkg_lock creates it
    assert dp.lock_inputs() == [str(lock)]
    dp.write_lock(str(lock))
    locked = make(base, tmp_path, lock_file=str(lock))
    locked.check()
    assert [i.id for i in locked.select("gridfinder", {"item": "grid"})] == ["grid"]

    stale = make(base, tmp_path, lock_file=str(lock), release="2026.2")
    with pytest.raises(DatapkgConfigError, match="stale"):
        stale.check()


def test_config_errors(base, tmp_path):
    with pytest.raises(DatapkgConfigError, match="base"):
        make(base, tmp_path, base=None).check()
    with pytest.raises(DatapkgConfigError, match="release"):
        make(base, tmp_path, release=None, lock_file="x.yaml").check()
    make(base, tmp_path, release=None).check()  # latest, unlocked
