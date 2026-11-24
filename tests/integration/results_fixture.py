"""
Tiny synthetic open-gira results directory for testing results publishing (WP12).

Files sit at the paths the real rules write (direct_damages/.../slice-N.geoparquet,
{DATASET}_filter-rail/edges.gpq, nbs-adaptation/..., input/admin-boundaries/...,
input/hydrobasins/...), with a few columns of the right names. Nothing is
downloaded.

    python tests/integration/results_fixture.py /tmp/somewhere/results
"""

import sys
from pathlib import Path

import geopandas as gpd
from shapely.geometry import LineString, Point, box

DATASET = "djibouti-latest"
HAZARD = "aqueduct-river"
EAD = "hazard-inunriver_rcp4p5_MEAN_2030_EAD"
RP = "hazard-inunriver_rcp4p5_MEAN_2030_rp100"


def _write(gdf, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    gdf.to_parquet(path)
    return path


def edges(prefix: str, tag: str, values, n: int = 3, offset: float = 0.0, crs="EPSG:4326"):
    gdf = gpd.GeoDataFrame(
        {
            "edge_id": [f"{prefix}_{i}" for i in range(n)],
            tag: values[:n],
            EAD: [float(i) for i in range(n)],
            RP: [10.0 * i for i in range(n)],
        },
        geometry=[
            LineString([(42.5 + offset + 0.1 * i, 11.5), (42.55 + offset + 0.1 * i, 11.6)])
            for i in range(n)
        ],
        crs="EPSG:4326",
    )
    return gdf.to_crs(crs)


def build(results: Path) -> Path:
    """Write the synthetic results directory; return it."""
    results = Path(results)
    dd = results / "direct_damages"
    road = dd / f"{DATASET}_filter-road" / f"hazard-{HAZARD}"
    _write(edges("road", "tag_highway", ["motorway", "trunk", "primary"]),
           road / "EAD_and_cost_per_RP" / "slice-0.geoparquet")
    # a projected slice: rewritten in EPSG:4326
    _write(edges("road1", "tag_highway", ["motorway", "primary", "trunk"], offset=0.5, crs="EPSG:3857"),
           road / "EAD_and_cost_per_RP" / "slice-1.geoparquet")
    # other damage outputs of the same rule: not published
    _write(edges("road", "tag_highway", ["motorway", "trunk", "primary"]), road / "EAD" / "slice-0.geoparquet")
    rail = dd / f"{DATASET}_filter-rail" / f"hazard-{HAZARD}"
    _write(edges("rail", "tag_railway", ["rail", "rail", "rail"]),
           rail / "EAD_and_cost_per_RP" / "slice-0.geoparquet")

    network = results / f"{DATASET}_filter-rail"
    _write(edges("rail", "tag_railway", ["rail", "rail", "rail"]), network / "edges.gpq")
    _write(
        gpd.GeoDataFrame(
            {"node_id": ["n0", "n1"], "tag_railway": ["station", "halt"], "name": ["Djibouti", "Ali Sabieh"]},
            geometry=[Point(43.1, 11.6), Point(42.7, 11.15)],
            crs="EPSG:4326",
        ),
        network / "nodes.gpq",
    )

    nbs = gpd.GeoDataFrame(
        {
            "HYBAS_ID": [1120000010, 1120000020],
            "GID_0": ["DJI", "DJI"],
            "option_shoreline": ["retreat", "protect"],
            "area_ha": [1.5, 2.5],
            "hazard-GFM_MERITDEM1km_2018_EAD__road": [3.0, 0.0],
        },
        geometry=[box(43.0, 11.5, 43.1, 11.6), box(43.2, 11.5, 43.3, 11.6)],
        crs="EPSG:4326",
    )
    _write(nbs, results / "nbs-adaptation" / DATASET / "mangrove_with_EAD.parquet")

    admin = results / "input" / "admin-boundaries"
    for level in range(4):  # level 3 is not published
        cols = {f"GID_{i}": [f"DJI.{i}"] for i in range(level + 1)}
        cols.update({f"NAME_{i}": [f"Name {i}"] for i in range(level + 1)})
        _write(gpd.GeoDataFrame(cols, geometry=[box(41.7, 10.9, 43.5, 12.8)], crs="EPSG:4326"),
               admin / f"admin-level-{level}.geoparquet")

    hb = gpd.GeoDataFrame(
        {"HYBAS_ID": [1120000010, 1120000020], "GID_0": ["DJI", "DJI"], "NAME_0": ["Djibouti"] * 2},
        geometry=[box(43.0, 11.5, 43.1, 11.6), box(43.2, 11.5, 43.3, 11.6)],
        crs="EPSG:4326",
    ).set_index("HYBAS_ID")
    _write(hb, results / "input" / "hydrobasins" / "hybas_lev12_v1c_with_gadm_codes.geoparquet")
    return results


EXPECTED_ITEMS = {
    "road_edges_damages": [
        f"{DATASET}_{HAZARD}_slice-0",
        f"{DATASET}_{HAZARD}_slice-1",
    ],
    "rail_edges_damages": [f"{DATASET}_{HAZARD}_slice-0"],
    "rail_edges": [DATASET],
    "rail_nodes": [DATASET],
    "nbs_opportunities": [f"{DATASET}_mangrove"],
    "admin_boundaries": ["admin-level-0", "admin-level-1", "admin-level-2"],
    "hydrobasins_gadm": ["hybas_lev12_v1c_with_gadm_codes"],
}


if __name__ == "__main__":
    print(build(Path(sys.argv[1])))
