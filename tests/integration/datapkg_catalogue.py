"""
Tiny synthetic irv-datapkg catalogue for testing datapkg inputs (WP10).

Built with the irv-datapkg producer API, mirroring irv-datapkg's own
tests/conftest.py. Nothing here touches the network: every "upstream" file is
generated locally. Dataset ids are the real ones (docs/datasets.csv in
irv-datapkg); item ids and properties follow the mapping in config/config.yaml.

Run as a script to (re)build the catalogue and the legacy-format files that
the test's expected outputs are derived from:

    python tests/integration/datapkg_catalogue.py /tmp/somewhere
"""

import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rasterio.shutil
from irv_datapkg.catalog import CatalogWriter, build_collection, build_item
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from shapely.geometry import LineString

COMMIT = "0123456789abcdef0123456789abcdef01234567"
RETRIEVED = "2026-01-15"
RELEASE = "2026.1"
AQUEDUCT = "http://wri-projects.s3.amazonaws.com/AqueductFloodTool/download/v2"

# hazard rasters expected in input/hazard-aqueduct-river/raw (upstream names)
RIVER_FILES = (
    "inunriver_rcp4p5_00000NorESM1-M_2030_rp00100.tif",
    "inunriver_rcp4p5_00000NorESM1-M_2030_rp01000.tif",
)


def make_cog(
    path, value, dtype="float32", nodata=-9999.0, width=20, height=10, unit="m"
):
    """width x height grid over lon 42..44, lat 11..12 (Djibouti-ish), as a COG."""
    data = np.full((1, height, width), value, dtype=dtype)
    data[0, 0, 0] = nodata
    profile = {
        "driver": "GTiff",
        "width": width,
        "height": height,
        "count": 1,
        "dtype": dtype,
        "crs": "EPSG:4326",
        "transform": from_origin(42, 12, 2 / width, 1 / height),
        "nodata": nodata,
    }
    with MemoryFile() as mem:
        with mem.open(**profile) as ds:
            ds.write(data)
            if unit:
                ds.set_band_unit(1, unit)
        with mem.open() as ds:
            rasterio.shutil.copy(ds, str(path), driver="COG", compress="DEFLATE")
    return Path(path)


def powerplants_frame() -> pd.DataFrame:
    """Rows in the layout of WRI's global_power_plant_database.csv."""
    return pd.DataFrame(
        {
            "country": ["DJI", "DJI", "DJI"],
            "name": ["Boulaos", "Marabout", "Ghoubet Wind"],
            "gppd_idnr": ["WRI0000001", "WRI0000002", "WRI0000003"],
            "capacity_mw": [120.5, 6.0, 60.0],
            "latitude": [11.58, 11.55, 11.62],
            "longitude": [43.15, 43.13, 42.57],
            "primary_fuel": ["Oil", "Oil", "Wind"],
            "other_fuel3": [None, None, None],
            "estimated_generation_gwh_2017": [410.2, 12.1, 150.0],
        }
    )


def grid_frame() -> gpd.GeoDataFrame:
    """Lines in the layout of gridfinder grid.gpkg."""
    return gpd.GeoDataFrame(
        {"source": ["gridfinder", "osm", "osm"]},
        geometry=[
            LineString([(42.5, 11.5), (43.0, 11.6)]),
            LineString([(43.0, 11.6), (43.15, 11.58)]),
            LineString([(43.15, 11.58), (43.13, 11.55)]),
        ],
        crs="EPSG:4326",
    )


def legacy_files(out: Path) -> dict:
    """The files the legacy download rules would produce, from the same data."""
    out.mkdir(parents=True, exist_ok=True)
    csv = out / "global_power_plant_database.csv"
    powerplants_frame().to_csv(csv, index=False)
    gpkg = out / "grid.gpkg"
    grid_frame().to_file(gpkg, driver="GPKG", layer="grid")
    return {"csv": csv, "gpkg": gpkg}


def _collection(writer, dataset, **kwargs):
    defaults = {
        "title": f"Synthetic {dataset}",
        "description": f"Tiny synthetic stand-in for {dataset}",
        "license": "CC-BY-4.0",
        "citation": "Synthetic (2026) test data.",
        "upstream_url": f"https://example.org/{dataset}",
        "upstream_version": "1",
    }
    writer.add_collection(build_collection(dataset, **{**defaults, **kwargs}))


def _add(writer, path, dataset, version, item_id, source_url, **properties):
    item = build_item(
        path,
        dataset,
        version,
        item_id,
        properties=properties,
        source_url=source_url,
        retrieved=RETRIEVED,
        commit=COMMIT,
    )
    writer.add_item(item, path)


def build(root) -> Path:
    """Write the synthetic catalogue under ``root/base``; return the base path."""
    root = Path(root)
    src = root / "src"
    src.mkdir(parents=True, exist_ok=True)
    base = root / "base"
    writer = CatalogWriter(base)

    # gridfinder: grid lines (GeoParquet) and targets raster
    _collection(writer, "gridfinder", upstream_version="1.0", dimensions=["layer"])
    grid = src / "grid.parquet"
    grid_frame().to_parquet(grid, write_covering_bbox=True)
    _add(
        writer,
        grid,
        "gridfinder",
        "1.0-r1",
        "grid",
        "https://zenodo.org/records/3628142/files/grid.gpkg",
        layer="grid",
    )
    targets = make_cog(src / "targets.tif", 1, dtype="uint8", nodata=0, unit=None)
    _add(
        writer,
        targets,
        "gridfinder",
        "1.0-r1",
        "targets",
        "https://zenodo.org/records/3628142/files/targets.tif",
        layer="targets",
    )

    # WRI power plants: GeoParquet of the CSV rows, point geometry
    _collection(writer, "wri_powerplants", upstream_version="1.3")
    df = powerplants_frame()
    plants = gpd.GeoDataFrame(
        df, geometry=gpd.points_from_xy(df.longitude, df.latitude), crs="EPSG:4326"
    )
    pq = src / "global_power_plant_database.parquet"
    plants.to_parquet(pq, write_covering_bbox=True)
    _add(
        writer,
        pq,
        "wri_powerplants",
        "1.3-r1",
        "global_power_plant_database",
        "https://wri-dataportal-prod.s3.amazonaws.com/manual/global_power_plant_database_v_1_3.zip",
    )

    # GHSL population: two resolutions of one epoch
    _collection(
        writer,
        "ghsl_pop",
        upstream_version="R2023A",
        dimensions=["epoch", "resolution", "crs"],
    )
    for resolution, value in ((100, 5.0), (1000, 500.0)):
        name = f"GHS_POP_E2020_GLOBE_R2023A_54009_{resolution}_V1_0"
        tif = make_cog(src / f"{name}.tif", value, unit="people")
        _add(
            writer,
            tif,
            "ghsl_pop",
            "R2023A-r1",
            name.lower(),
            f"https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/{name}.zip",
            epoch=2020,
            resolution=resolution,
            crs="ESRI:54009",
        )

    # Aqueduct: two river maps and one coastal map (which must be filtered out)
    _collection(
        writer,
        "aqueduct_flood",
        upstream_version="v2",
        dimensions=["hazard", "rcp", "epoch", "gcm", "return_period"],
    )
    for filename, rp, value in zip(RIVER_FILES, (100, 1000), (0.5, 2.0)):
        tif = make_cog(src / f"river_rp{rp}.tif", value)
        _add(
            writer,
            tif,
            "aqueduct_flood",
            "v2-r1",
            f"inunriver_rcp4p5_noresm1-m_2030_rp{rp:05d}",
            f"{AQUEDUCT}/{filename}",
            hazard="river",
            rcp="4.5",
            epoch=2030,
            gcm="noresm1-m",
            return_period=rp,
        )
    tif = make_cog(src / "coast_rp100.tif", 1.0)
    _add(
        writer,
        tif,
        "aqueduct_flood",
        "v2-r1",
        "inuncoast_rcp4p5_wtsub_2030_rp0100_0",
        f"{AQUEDUCT}/inuncoast_rcp4p5_wtsub_2030_rp0100_0.tif",
        hazard="coastal",
        rcp="4.5",
        epoch=2030,
        gcm="none",
        return_period=100,
        subsidence="wtsub",
        sea_level_percentile=95,
    )

    writer.release(RELEASE)
    return base


if __name__ == "__main__":
    target = Path(sys.argv[1])
    print(build(target / "catalogue"))
    print(legacy_files(target / "legacy"))
