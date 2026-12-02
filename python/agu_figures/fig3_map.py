"""Fig 3: plan-view result at LFDP. 2017 canopy height in grey, 2 m damage extent as a fill,
3 m gap objects as outlines (one colour per gap), plot boundary and study-area buffer."""
import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from rasterio.windows import from_bounds

from common import (GLIHT, INK, INK2, ORANGE, PLOT_SHP, STUDY_AREA, T_EXT, T_OBJ, footprints,
                    gap_colors, save, scale_bar, style, voxels)

style()
area = gpd.read_file(STUDY_AREA)
plot = gpd.read_file(PLOT_SHP).to_crs(area.crs)
x0, y0, x1, y1 = area.total_bounds
x0, y0, x1, y1 = np.floor(x0), np.floor(y0), np.ceil(x1), np.ceil(y1)

chm_path = GLIHT / "PR_5March2017_EV1" / "lidar" / "geotiff" / "PR_5March2017_EV1_CHM.tif"
with rasterio.open(chm_path) as r:
    chm = r.read(1, window=from_bounds(x0, y0, x1, y1, r.transform), masked=True)

# 2 m extent: every 1 m column holding a 2 m gap voxel
v = voxels(T_EXT, 26).drop_duplicates(["ix", "iy"])
ext = np.zeros((int(y1 - y0), int(x1 - x0)), bool)
i = (y1 - 1 - v.iy).astype(int)
j = (v.ix - x0).astype(int)
ok = (i >= 0) & (i < ext.shape[0]) & (j >= 0) & (j < ext.shape[1])
ext[i[ok], j[ok]] = True

fp = footprints(T_OBJ, 26)
fp["color"] = list(map(tuple, gap_colors(fp.object_id.to_numpy())))

fig, ax = plt.subplots(figsize=(9, 10.5))
ax.imshow(np.clip(chm, 0, 35), extent=(x0, x1, y0, y1), cmap="Greys", vmin=-20, vmax=45,
          interpolation="nearest")
ax.imshow(np.ma.masked_where(~ext, ext), extent=(x0, x1, y0, y1),
          cmap=mpl.colors.ListedColormap([ORANGE]), alpha=0.42, interpolation="nearest")
fp.boundary.plot(ax=ax, color=fp["color"], lw=1.0)
area.boundary.plot(ax=ax, color=INK2, lw=1.2, ls="--")
plot.boundary.plot(ax=ax, color=INK, lw=2)
ax.set_xlim(x0 - 5, x1 + 5)
ax.set_ylim(y0 - 5, y1 + 5)
ax.set_aspect("equal")
ax.set_axis_off()
scale_bar(ax, 100, loc=(0.04, 0.02))
pct = ext.sum() / area.area.sum() * 100
h = [mpl.patches.Patch(color=ORANGE, alpha=0.4, label=f"Damage extent, T = {T_EXT:g} m ({pct:.0f}% of area)"),
     mpl.lines.Line2D([], [], color="#2a78d6", lw=1.5, label=f"Gap objects, T = {T_OBJ:g} m (n = {len(fp):,}; outline colour = gap)"),
     mpl.lines.Line2D([], [], color=INK, lw=2, label="LFDP plot (16 ha)"),
     mpl.lines.Line2D([], [], color=INK2, lw=1.2, ls="--", label="50 m buffer (study area)"),
     mpl.patches.Patch(color="#6f6e69", label="Background: March 2017 canopy height (darker = taller)")]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0, 0), fontsize=12)
# ax.set_title("Two products from one set of distances", fontsize=17)

save(fig, "fig3_lfdp_map")
