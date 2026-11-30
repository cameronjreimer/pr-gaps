"""Extra: animated plan view sweeping T from 1 to 8 m (26-connected). Each 1 m column takes the
colour of its topmost gap voxel; the largest gap is always orange, the rest grey, so the
audience watches one canopy-wide web break into separate gaps.
Writes extra_threshold_sweep.gif and one PNG per frame."""
import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from common import FIGCACHE, INK2, MUTED, ORANGE, OUT, STUDY_AREA, gaps_table, save, style, voxels

style()
area = gpd.read_file(STUDY_AREA)
x0, y0, x1, y1 = np.floor(area.total_bounds[:2]).tolist() + np.ceil(area.total_bounds[2:]).tolist()
H, W = int(y1 - y0), int(x1 - x0)
GREY = mpl.colors.to_rgb("#9f9e98")
frames = []
for t in (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0):
    v = voxels(t, 26).sort_values("iz").drop_duplicates(["ix", "iy"], keep="last")
    g = gaps_table(t, 26)
    big = int(g.loc[g.voxel_volume_m3.idxmax(), "object_id"])
    share = g.voxel_volume_m3.max() / g.voxel_volume_m3.sum() * 100
    img = np.ones((H, W, 3))
    i = (y1 - 1 - v.iy).astype(int).to_numpy()
    j = (v.ix - x0).astype(int).to_numpy()
    ok = (i >= 0) & (i < H) & (j >= 0) & (j < W)
    col = np.where((v.object_id.to_numpy() == big)[:, None], mpl.colors.to_rgb(ORANGE), GREY)
    img[i[ok], j[ok]] = col[ok]
    fig, ax = plt.subplots(figsize=(6.4, 8))
    ax.imshow(img, extent=(x0, x1, y0, y1), interpolation="nearest")
    area.boundary.plot(ax=ax, color=MUTED, lw=1)
    ax.set_axis_off()
    ax.set_title(f"T = {t:g} m", fontsize=22, loc="left")
    ax.text(0.0, -0.03, f"{len(g):,} gaps   largest = {share:.0f}% of gap volume",
            transform=ax.transAxes, fontsize=14, color=INK2, va="top")
    name = f"extra_sweep_T{t:g}m".replace(".", "p")
    fig.savefig(OUT / f"{name}.png", dpi=150)
    plt.close(fig)
    frames.append(Image.open(OUT / f"{name}.png").convert("RGB"))

size = frames[0].size
frames = [f.resize(size) for f in frames]
durations = [1400] * (len(frames) - 1) + [2600]
frames[0].save(OUT / "extra_threshold_sweep.gif", save_all=True, append_images=frames[1:],
               duration=durations, loop=0)
print("wrote", OUT / "extra_threshold_sweep.gif")
