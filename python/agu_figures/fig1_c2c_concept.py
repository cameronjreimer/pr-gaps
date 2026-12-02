"""Fig 1: what one-way C2C measures.
  fig1a  schematic: a toy 2017 crown and the 2018 crown after it lost a limb, with the exact
         nearest-neighbour distance from each 2017 return to the 2018 cloud (computed, not drawn).
  fig1b  a real 5 m-wide transect through LFDP: 2017 returns coloured by their C2C distance,
         2018 returns in grey.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

from common import (CHANGE_CMAP, INK2, POST_GREY, T_OBJ, UNCHANGED, eligible, in_box,
                    load_post, load_pre, save, style)
from window import SUBPLOT

style()
NORM = mpl.colors.Normalize(T_OBJ, 15)


def colour(d):
    rgba = CHANGE_CMAP(NORM(np.clip(d, T_OBJ, 15)))
    rgba[d < T_OBJ] = mpl.colors.to_rgba(UNCHANGED)
    return rgba


# ---------------------------------------------------------------- 1a schematic
rng = np.random.default_rng(3)


def crown(cx, cy, rx, ry, n):
    t = rng.uniform(0, np.pi, n)
    r = np.sqrt(rng.uniform(0.75, 1, n))
    return np.c_[cx + rx * r * np.cos(t), cy + ry * r * np.sin(t)]


def stem(x, y0, y1, n):
    return np.c_[x + rng.normal(0, 0.12, n), rng.uniform(y0, y1, n)]


ground = np.c_[np.linspace(-17, 17, 80), rng.normal(0, 0.08, 80)]
pre = np.vstack([crown(-9, 14, 5.5, 5, 140), stem(-9, 0, 14, 18),
                 crown(8, 17, 5.5, 6, 160), stem(8, 0, 17, 22)])
# 2018: the right-hand tree lost its upper crown (snapped at ~10 m); left survives with jitter
post = np.vstack([crown(-9, 14, 5.4, 4.9, 130), stem(-9, 0, 14, 16),
                  stem(8, 0, 10, 14), crown(9.5, 9, 2.2, 1.2, 25)])
post = post + rng.normal(0, 0.12, post.shape)
post_all = np.vstack([post, ground])
d, nn = cKDTree(post_all).query(pre)

fig, ax = plt.subplots(figsize=(8.2, 6.4))
ax.scatter(*ground.T, s=10, color=POST_GREY, lw=0)
ax.scatter(*post.T, s=16, color=POST_GREY, lw=0, zorder=2, label="2018 return")
ax.scatter(*pre.T, s=26, c=colour(d), edgecolor="white", lw=0.4, zorder=3)
# arrows from a few 2017 returns to their nearest 2018 return
pick = np.r_[np.where(d >= T_OBJ)[0][::9], np.where(d < T_OBJ)[0][::40]]
for i in pick:
    a, b = pre[i], post_all[nn[i]]
    ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", color="#3d3c39", lw=1.1,
                                          shrinkA=3, shrinkB=2, mutation_scale=10), zorder=4)
ax.text(-9, 21.5, "survived:\nnearest 2018 return is close", ha="center", fontsize=12, color=INK2)
ax.text(8, 25.3, "lost crown:\nnearest 2018 return is far", ha="center", fontsize=12,
        color="#c4481a", fontweight="bold")
ax.text(-0.5, 7.5, "nearest return can be a\nneighbouring crown, so C2C\nis a lower bound on change",
        ha="center", fontsize=11, color=INK2, style="italic")
ax.set_xlim(-17, 17)
ax.set_ylim(-1, 28)
ax.set_aspect("equal")
ax.set_xticks([])
ax.set_ylabel("Height (m)")
ax.spines["bottom"].set_visible(False)
h = [plt.Line2D([], [], marker="o", ls="", color=UNCHANGED, ms=7, label=f"2017 return, C2C < {T_OBJ:g} m"),
     plt.Line2D([], [], marker="o", ls="", color="#c4481a", ms=7, label=f"2017 return, C2C ≥ {T_OBJ:g} m"),
     plt.Line2D([], [], marker="o", ls="", color=POST_GREY, ms=5, label="2018 return"),
     plt.Line2D([], [], color="#3d3c39", lw=1.2, label="distance to nearest 2018 return")]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0, -0.02), ncol=2, fontsize=11)
# ax.set_title("C2C: for every 2017 return, how far is the nearest 2018 return?", fontsize=14)
save(fig, "fig1a_c2c_schematic")

# ---------------------------------------------------------------- 1b real transect
a = load_pre()
x0, x1, y0, y1 = SUBPLOT
xyz = np.asarray(a["xyz"])
_r = np.where(in_box(xyz[:, 0], xyz[:, 1], SUBPLOT))[0]
_r = _r[eligible(a, _r) & (np.asarray(a["c2c"][_r]) >= T_OBJ)]
_h, _e = np.histogram(xyz[_r, 1], bins=np.arange(y0, y1 + 1, 5))
yc = _e[np.argmax(_h)] + 2.5  # 5 m slab holding the most changed returns
box = (x0 - 40, x1 + 40, yc - 2.5, yc + 2.5)
xyz = np.asarray(a["xyz"])
rows = np.where(in_box(xyz[:, 0], xyz[:, 1], box))[0]
rows = rows[eligible(a, rows)]
p, c2c = xyz[rows], np.asarray(a["c2c"][rows])
qx, qy, qz, qc = load_post()
k = in_box(qx, qy, box) & ~np.isin(qc, (7, 18))
zmin = min(p[:, 2].min(), qz[k].min())

fig, ax = plt.subplots(figsize=(15, 5.2))
ax.scatter(qx[k] - box[0], qz[k] - zmin, s=2.5, color=POST_GREY, lw=0, alpha=0.7, zorder=2)
order = np.argsort(c2c)
ax.scatter(p[order, 0] - box[0], p[order, 2] - zmin, s=4, c=colour(c2c[order]), lw=0, zorder=3)
ax.set_aspect("equal")
ax.set_xlim(0, box[1] - box[0])
ax.set_xlabel("Distance along transect (m)")
ax.set_ylabel("Elevation (m, relative)")
sm = mpl.cm.ScalarMappable(norm=NORM, cmap=CHANGE_CMAP)
cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01, extend="max")
cb.set_label("C2C distance (m)")
cb.outline.set_visible(False)
h = [plt.Line2D([], [], marker="o", ls="", color=UNCHANGED, ms=6, label=f"2017, C2C < {T_OBJ:g} m"),
     plt.Line2D([], [], marker="o", ls="", color=POST_GREY, ms=6, label="2018 (post-Maria)")]
ax.legend(handles=h, loc="upper left", ncol=2, fontsize=12, bbox_to_anchor=(0, 1.0))
# ax.set_title("LFDP transect, 5 m wide: March 2017 returns coloured by distance to the April 2018 cloud",
#              fontsize=15)
save(fig, "fig1b_c2c_transect")
