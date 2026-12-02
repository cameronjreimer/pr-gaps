"""Extra: one large 3 m gap as voxels, inside the surviving April 2018 canopy (grey points).
Picks the largest 26-connected 3 m gap whose footprint fits in a 45 m box."""
import matplotlib.pyplot as plt
import numpy as np

from common import ORANGE, POST_GREY, T_OBJ, gaps_table, in_box, load_post, save, style, voxels

style()
g = gaps_table(T_OBJ, 26)
fit = g[((g.xmax - g.xmin) <= 45) & ((g.ymax - g.ymin) <= 45)]
gid = int(fit.sort_values("voxel_volume_m3").object_id.iloc[-1])
row = g[g.object_id == gid].iloc[0]
v = voxels(T_OBJ, 26)
v = v[v.object_id == gid]

pad = 8
box = (row.xmin - pad, row.xmax + pad, row.ymin - pad, row.ymax + pad)
qx, qy, qz, qc = load_post()
k = in_box(qx, qy, box) & ~np.isin(qc, (7, 18))
rng = np.random.default_rng(1)
k = np.where(k)[0]
k = rng.choice(k, size=min(len(k), 60_000), replace=False)
ox, oy, oz = np.floor(box[0]), np.floor(box[2]), np.floor(min(qz[k].min(), v.iz.min()))

ijk = v[["ix", "iy", "iz"]].to_numpy() - np.array([ox, oy, oz], int)
nx, ny = int(np.ceil(box[1] - ox)), int(np.ceil(box[3] - oy))
nz = int(max(ijk[:, 2].max() + 1, np.ceil(qz[k].max() - oz)))
filled = np.zeros((nx, ny, nz), bool)
filled[tuple(ijk.T)] = True

fig = plt.figure(figsize=(11, 7))
ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
ax.scatter(qx[k] - ox, qy[k] - oy, qz[k] - oz, s=0.8, color=POST_GREY, alpha=0.18, lw=0,
           depthshade=False)
ax.voxels(filled, facecolors=ORANGE, edgecolor=(1, 1, 1, 0.35), linewidth=0.3)
ax.view_init(24, -62)
ax.set_box_aspect((nx, ny, nz), zoom=1.7)
ax.set_axis_off()
# ax.set_title(f"One 3 m gap: {row.voxel_volume_m3:,.0f} m³ of canopy lost "
#              f"({row.footprint_area_m2:,.0f} m² footprint, {row.mean_hag_m:.0f} m mean height)",
#              fontsize=15, loc="left")
# fig.text(0.13, 0.08, "orange: 1 m voxels of the gap    grey: April 2018 returns (what survived)",
#          fontsize=12, color="#52514e")
save(fig, "extra_gap3d")
print("gap", gid, row.voxel_volume_m3)
