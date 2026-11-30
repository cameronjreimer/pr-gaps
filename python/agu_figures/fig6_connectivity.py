"""Fig 6: connectivity. (a,b) the 6 and 26 neighbours of one voxel; (c) a real 3 m gap that is
one object under 26-connectivity and three under 6-connectivity (LFDP gap 608)."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from common import BLUE, CATEGORICAL, INK2, ORANGE, UNCHANGED, save, style, voxels

style()
EXAMPLE = 608  # 26-connected 3 m gap id; splits into 3 under 6-connectivity, no voxel lost


def neighbour_panel(ax, kind):
    # Separate ax.voxels calls, because one call hides faces shared by two filled cells
    # (the centre would never show).
    n = np.abs(np.indices((3, 3, 3)) - 1).sum(0)
    centre = n == 0
    nbr = (n == 1) if kind == 6 else (n > 0)
    rest = ~centre & ~nbr
    if rest.any():
        ax.voxels(rest, facecolors=mpl.colors.to_rgba(UNCHANGED, 0.03),
                  edgecolor=(0.3, 0.3, 0.3, 0.25), linewidth=0.5, shade=False)
    ax.voxels(centre, facecolors=ORANGE, edgecolor=(0.3, 0.3, 0.3, 0.6), linewidth=0.6)
    ax.voxels(nbr, facecolors=mpl.colors.to_rgba(BLUE, 0.16 if kind == 26 else 0.45),
              edgecolor=(0.15, 0.3, 0.6, 0.5), linewidth=0.6, shade=False)
    ax.view_init(22, -55)
    ax.set_box_aspect((1, 1, 1), zoom=0.95)
    ax.set_axis_off()
    sub = "faces only" if kind == 6 else "faces + edges + corners"
    ax.set_title(f"{kind}-connected\n{sub}", fontsize=15, loc="center", pad=-6)


fig = plt.figure(figsize=(16, 5.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.6], wspace=0.0)
neighbour_panel(fig.add_subplot(gs[0], projection="3d"), 6)
neighbour_panel(fig.add_subplot(gs[1], projection="3d"), 26)

v26 = voxels(3.0, 26)
v6 = voxels(3.0, 6)
g = v26[v26.object_id == EXAMPLE].merge(v6[["ix", "iy", "iz", "object_id"]],
                                         on=["ix", "iy", "iz"], suffixes=("", "_6"))
parts = {k: i for i, k in enumerate(g.object_id_6.value_counts().index)}
ax = fig.add_subplot(gs[2], projection="3d")
ijk = g[["ix", "iy", "iz"]].to_numpy()
ijk = ijk - ijk.min(0)
shape = tuple(ijk.max(0) + 1)
filled = np.zeros(shape, bool)
fc = np.zeros(shape + (4,))
for (i, j, k), part in zip(ijk, g.object_id_6.map(parts)):
    filled[i, j, k] = True
    fc[i, j, k] = mpl.colors.to_rgba(CATEGORICAL[[0, 1, 2][part]])
ax.voxels(filled, facecolors=fc, edgecolor=(1, 1, 1, 0.6), linewidth=0.4)
ax.view_init(24, -60)
ax.set_box_aspect(shape, zoom=1.0)
ax.set_axis_off()
ax.set_title(f"A real 3 m gap ({len(g)} m³ of voxels):\n1 gap at 26-connectivity, "
             f"{len(parts)} at 6", fontsize=15, loc="center", pad=-6)
fig.text(0.68, 0.06, "colours: the separate 6-connected gaps; they touch only at edges or corners",
         ha="center", color=INK2, fontsize=12)
fig.text(0.03, 0.06, "orange: a changed voxel    blue: neighbours that join it into the same gap",
         color=INK2, fontsize=12)
save(fig, "fig6_connectivity")
