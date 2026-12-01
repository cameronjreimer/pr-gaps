"""Island C-CAP 2010 forest area per stratum (AGU scaling denominator, 2026-12-01).

    python python/island_forest.py      # writes runs/canopy/island/<run>/analysis/island_forest.csv

Every 30 m C-CAP cell with a forest code (area.CCAP_FOREST) is counted in the Holdridge
stratum holding it (zones rasterised on the C-CAP grid; strata as forest_bins.STRATA).
"""
import os
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize

DATA = Path(os.environ.get("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data"))
RUN = os.environ.get("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
COV = DATA / "interim" / "covariates"
CCAP_FOREST = (9, 10, 11, 13, 16)
STRATA = {"Subtropical Dry Forest": "dry", "Subtropical Moist Forest": "moist",
          "Subtropical Wet Forest": "wet", "Subtropical Rain Forest": "wet",
          "Lower Montane Wet Forest": "montane", "Lower Montane Rain Forest": "montane"}
NAMES = ["none", "dry", "moist", "wet", "montane", "other"]

with rasterio.open(next((COV / "ccap").glob("*_30m_32161.tif"))) as r:
    values, transform, res = r.read(1), r.transform, r.res
forest = np.isin(values, CCAP_FOREST)
zones = gpd.read_file(next((COV / "holdridge").glob("*.gpkg"))).to_crs("EPSG:32161")
code = {n: NAMES.index(s) for n, s in STRATA.items()}
grid = rasterize(((geom, code.get(name, 5)) for geom, name in zip(zones.geometry, zones.LifeZonesDesc) if name),
                 out_shape=values.shape, transform=transform, fill=0, dtype="uint8")
ha = res[0] * res[1] / 1e4
rows = [{"stratum": n, "forest_ha": float(forest[grid == i].sum() * ha)} for i, n in enumerate(NAMES)]
table = pd.DataFrame(rows)
table = pd.concat([table, pd.DataFrame([{"stratum": "all", "forest_ha": table.forest_ha.sum()}])])
dest = DATA / "runs" / "canopy" / "island" / RUN / "analysis" / "island_forest.csv"
table.to_csv(dest, index=False)
print(table.round(0).to_string(index=False), "\nwrote", dest)
