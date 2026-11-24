"""
irv-datapkg inputs (WP10 stage A): fetching from a synthetic catalogue writes
the same input/ paths the legacy download rules write, and downstream rules
consume them unchanged.

Expected outputs come from the legacy route: the CSV and GeoPackage are what
the upstream downloads look like (tests/integration/datapkg_catalogue.py
legacy_files), and powerplants.geoparquet is parse_powerplants run on that
legacy CSV with datapkg disabled.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from . import datapkg_catalogue, runner

DATAPKG_CONFIG = "tests/config/datapkg.yaml"

TARGETS = (
    "results/input/gridfinder/grid.gpkg",
    "results/input/gridfinder/targets.tif",
    "results/input/ghsl/GHS_POP_E2020_GLOBE_R2023A_54009_1000_V1_0.tif",
    "results/input/hazard-aqueduct-river/raw",
    # downstream of input/powerplants/global_power_plant_database.csv
    "results/power/powerplants.geoparquet",
)

FETCH_RULES = (
    "datapkg_lock",
    "datapkg_gridfinder_grid",
    "datapkg_gridfinder_targets",
    "datapkg_wri_powerplants_csv",
    "datapkg_ghsl_pop_pop",
    "download_hazard_datasets",
)


def build_catalogue(workdir: Path) -> None:
    # tests/config/datapkg.yaml points datapkg.base at external_files/datapkg/base
    datapkg_catalogue.build(workdir / "external_files" / "datapkg")


def check_lock(workdir: Path) -> None:
    lock = yaml.safe_load((workdir / "config" / "datapkg.lock.yaml").read_text())
    assert lock["release"] == datapkg_catalogue.RELEASE
    assert set(lock["datasets"]) == {
        "gridfinder",
        "wri_powerplants",
        "ghsl_pop",
        "aqueduct_flood",
    }
    assert lock["datasets"]["aqueduct_flood"]["version"] == "v2-r1"
    # selective lock, with the properties and upstream names that let fetches
    # use the lock alone (Catalog.fetch_locked)
    assert sorted(lock["datasets"]["gridfinder"]["items"]) == ["grid", "targets"]
    assert "properties" in lock["datasets"]["ghsl_pop"]
    river = lock["datasets"]["aqueduct_flood"]["items"][
        "inunriver_rcp4p5_noresm1-m_2030_rp00100"
    ]
    assert river["data"]["source_filename"] == datapkg_catalogue.RIVER_FILES[0]
    # fetched through the sha256-verified client cache
    assert list((workdir / "external_files" / "datapkg-cache").rglob("*.sha256"))


def test_fetch_datapkg():
    runner.run_snakemake_test(
        FETCH_RULES + ("parse_powerplants",),
        TARGETS,
        configfiles=(DATAPKG_CONFIG,),
        setup=build_catalogue,
        check=check_lock,
    )


def planned_jobs(*configfiles, targets=TARGETS, workdir=None) -> dict:
    """Dry-run the workflow and return {rule: job count}."""
    cmd = [
        sys.executable,
        "-m",
        "snakemake",
        "--dry-run",
        "--configfile",
        "tests/config/config.yaml",
        *configfiles,
        "--directory",
        str(workdir),
        *targets,
    ]
    out = subprocess.run(cmd, check=False, capture_output=True, text=True)
    assert out.returncode == 0, out.stdout + out.stderr
    stats = out.stdout.split("Job stats:")[1].split("total")[0]
    return {
        m[0]: int(m[1]) for m in re.findall(r"^(\w+)\s+(\d+)$", stats, re.MULTILINE)
    }


@pytest.fixture
def dry_workdir(tmp_path):
    shutil.copytree("tests/config", tmp_path / "config")
    shutil.copytree("tests/external_files", tmp_path / "external_files")
    return tmp_path


def test_datapkg_disabled_uses_download_rules(dry_workdir):
    jobs = planned_jobs(workdir=dry_workdir)
    assert not any(rule.startswith("datapkg_") for rule in jobs)
    assert {"download_gridfinder", "download_powerplants", "download_ghsl"} <= set(jobs)


def test_datapkg_enabled_bypasses_download_rules(dry_workdir):
    # a GHSL release the catalogue does not pin falls through to download_ghsl
    legacy_ghsl = "results/input/ghsl/GHS_POP_E2020_GLOBE_R2022A_54009_1000_V1_0.tif"
    jobs = planned_jobs(
        DATAPKG_CONFIG, targets=TARGETS + (legacy_ghsl,), workdir=dry_workdir
    )
    assert set(FETCH_RULES) <= set(jobs)
    assert "download_gridfinder" not in jobs
    assert "download_powerplants" not in jobs
    assert jobs["download_ghsl"] == 1  # R2022A only
    assert jobs["parse_powerplants"] == 1
