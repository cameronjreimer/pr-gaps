"""Fig 2: the pipeline on one 70 x 70 m subplot, same camera in every panel.
  (a) 2017 returns by height  (b) by C2C distance  (c) returns >= T binned into 1 m voxels
  (d) voxels grouped into 26-connected gaps (one colour per gap).
Each panel is also written on its own (fig2_step1..4) for a click-through build."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from common import (CHANGE_CMAP, ORANGE, T_OBJ, UNCHANGED, eligible, gap_colors, in_box,
                    load_pre, save, style, voxels)
from window import SUBPLOT

style()
ELEV, AZIM = 28, -58
x0, x1, y0, y1 = SUBPLOT
a = load_pre()
xyz = np.asarray(a["xyz"])
rows = np.where(in_box(xyz[:, 0], xyz[:, 1], SUBPLOT))[0]
rows = rows[eligible(a, rows)]
p, c2c, hag = xyz[rows], np.asarray(a["c2c"][rows]), np.asarray(a["hag"][rows])
rng = np.random.default_rng(0)
sub = rng.choice(len(p), size=min(len(p), 70_000), replace=False)
z0 = np.floor(p[:, 2].min())

changed = c2c >= T_OBJ
vox_changed = np.unique(np.floor(p[changed]).astype(int), axis=0)
gv = voxels(T_OBJ, 26)
gv = gv[(gv.ix >= x0) & (gv.ix < x1) & (gv.iy >= y0) & (gv.iy < y1)]

HEIGHT_CMAP = mpl.colors.LinearSegmentedColormap.from_list("h", ["#d6e8cf", "#7fb069", "#2f6b2a", "#173d14"])
TITLES = ["1  2017 canopy (March)", "2  Distance to nearest 2018 return",
          f"3  Returns ≥ {T_OBJ:g} m → 1 m voxels", "4  Connected voxels = 3D gaps"]


def frame(ax):
    ax.view_init(ELEV, AZIM)
    ax.set_xlim(0, x1 - x0)
    ax.set_ylim(0, y1 - y0)
    ax.set_zlim(0, np.ceil(p[:, 2].max() - z0))
    ax.set_box_aspect((1, 1, 0.55), zoom=1.05)
    ax.set_axis_off()


def cubes(ax, ijk, colours, alpha=1.0):
    """Draw unit voxels (integer world coords) with ax.voxels on a local grid."""
    i = ijk[:, 0] - int(x0)
    j = ijk[:, 1] - int(y0)
    k = ijk[:, 2] - int(z0)
    shape = (int(x1 - x0), int(y1 - y0), int(k.max()) + 1)
    filled = np.zeros(shape, bool)
    fc = np.zeros(shape + (4,))
    filled[i, j, k] = True
    fc[i, j, k] = colours
    fc[..., 3] = np.where(filled, alpha, 0)
    ax.voxels(filled, facecolors=fc, edgecolor=(1, 1, 1, 0.25), linewidth=0.2, shade=True)


def panel(ax, step):
    s = sub
    if step == 0:
        ax.scatter(*(p[s] - [x0, y0, z0]).T, c=np.clip(hag[s], 0, 35), cmap=HEIGHT_CMAP,
                   s=0.6, lw=0, depthshade=False)
    elif step == 1:
        norm = mpl.colors.Normalize(T_OBJ, 15)
        col = CHANGE_CMAP(norm(np.clip(c2c[s], T_OBJ, 15)))
        col[c2c[s] < T_OBJ] = mpl.colors.to_rgba(UNCHANGED, 0.35)
        o = np.argsort(c2c[s])
        ax.scatter(*(p[s][o] - [x0, y0, z0]).T, c=col[o], s=np.where(c2c[s][o] >= T_OBJ, 2.2, 0.6), lw=0, depthshade=False)
    elif step == 2:
        u = ~changed[s]
        ax.scatter(*(p[s][u] - [x0, y0, z0]).T, color=UNCHANGED, alpha=0.12, s=0.4, lw=0,
                   depthshade=False)
        cubes(ax, vox_changed, mpl.colors.to_rgba(ORANGE))
    else:
        u = ~changed[s]
        ax.scatter(*(p[s][u] - [x0, y0, z0]).T, color=UNCHANGED, alpha=0.12, s=0.4, lw=0,
                   depthshade=False)
        ijk = gv[["ix", "iy", "iz"]].to_numpy()
        col = np.c_[gap_colors(gv.object_id.to_numpy()), np.ones(len(gv))]
        cubes(ax, ijk, col)
    frame(ax)
    # step labels are text in the slide deck:
    # ax.set_title(TITLES[step], fontsize=15, loc="left", pad=-4)


fig = plt.figure(figsize=(18, 4.8))
for step in range(4):
    panel(fig.add_subplot(1, 4, step + 1, projection="3d", computed_zorder=False), step)
fig.subplots_adjust(wspace=-0.05, left=0, right=1)
save(fig, "fig2_pipeline_strip")

for step in range(4):
    fig = plt.figure(figsize=(7, 6))
    panel(fig.add_subplot(111, projection="3d", computed_zorder=False), step)
    save(fig, f"fig2_step{step + 1}")
print("subplot changed voxels", len(vox_changed), "gap voxels", len(gv),
      "gaps", gv.object_id.nunique())
