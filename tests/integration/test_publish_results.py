"""
Publishing results for visualisation (WP12): the results_catalogue and
results_publish rules register a synthetic results directory as an
irv-datapkg results run and publish it to a local "remote".
"""

import json
import shutil
import subprocess
import sys

import pytest

from irv_datapkg.catalog import Catalog

from . import results_fixture

RUN = "20261124-test-r1"


@pytest.fixture
def workdir(tmp_path):
    shutil.copytree("tests/config", tmp_path / "config")
    shutil.copytree("tests/external_files", tmp_path / "external_files")
    results_fixture.build(tmp_path / "results")
    return tmp_path


def snakemake(workdir, *args, publish=None, check=True):
    cmd = [
        sys.executable,
        "-m",
        "snakemake",
        "-c1",
        "--configfile",
        "tests/config/config.yaml",
        "--directory",
        str(workdir),
        *args,
    ]
    if publish is not None:
        cmd += ["--config", "publish_results=" + json.dumps(publish)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    if check:
        assert out.returncode == 0, out.stdout + out.stderr
    return out


def config(workdir, **kwargs):
    return {
        "enabled": True,
        "run": RUN,
        "remote": str(workdir / "remote" / "results" / "open-gira"),
        # the test checkout may have uncommitted changes
        "allow_dirty": True,
        **kwargs,
    }


def test_rules_absent_unless_enabled(workdir):
    out = snakemake(workdir, "-n", "results_publish", check=False)
    assert out.returncode != 0
    assert "results_publish" in out.stdout + out.stderr


def test_results_publish(workdir):
    remote = workdir / "remote" / "results" / "open-gira"
    out = snakemake(workdir, "-n", "results_publish", publish=config(workdir))
    assert "results_publish" in out.stdout

    # dry run (the default): local run catalogue and report, nothing uploaded
    snakemake(workdir, "results_publish", publish=config(workdir))
    root = workdir / "publish" / "results" / "open-gira" / RUN
    report = json.loads((root.parent / "reports" / f"publish-{RUN}.json").read_text())
    assert report["dry_run"] and report["counts"]["upload"] > 0
    assert not remote.exists()
    doc = json.loads((root / "catalog.json").read_text())
    assert doc["irv:run"] == RUN and len(doc["irv:commit"]) == 40

    # publish for real
    snakemake(workdir, "results_publish", publish=config(workdir, dry_run=False))
    cat = Catalog.open(str(remote / RUN))
    assert sorted(cat.datasets()) == sorted(results_fixture.EXPECTED_ITEMS)
    for layer, ids in results_fixture.EXPECTED_ITEMS.items():
        assert sorted(i.id for i in cat.items(layer)) == sorted(ids)
    index = json.loads((remote / "catalog.json").read_text())
    assert [lk["title"] for lk in index["links"] if lk["rel"] == "child"] == [RUN]

    # rebuilding and re-publishing unchanged outputs is a no-op
    snakemake(workdir, "results_publish", publish=config(workdir, dry_run=False))
    report = json.loads((root.parent / "reports" / f"publish-{RUN}.json").read_text())
    assert report["counts"]["upload"] == 0
