"""Fig 5: the merging transition. Largest gap's share of gap volume vs threshold, plus
plan-view maps of the largest 26-connected gap at 2 m and at 3 m."""
import geopandas as gpd
import matplotlib.pyplot as plt
import pandas as pd

from common import (BLUE, INK2, MUTED, ORANGE, STUDY_AREA, SWEEP, T_OBJ, UNCHANGED,
                    footprints, gaps_table, save, scale_bar, style)

style()
c = pd.read_csv(SWEEP / "comparison.csv")
area = gpd.read_file(STUDY_AREA)

fig = plt.figure(figsize=(15, 5.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.08)
ax = fig.add_subplot(gs[0])
for conn, col, lab in ((26, BLUE, "26-connected (faces, edges, corners)"),
                       (6, ORANGE, "6-connected (faces only)")):
    d = c[c.connectivity == conn].sort_values("threshold_m")
    ax.plot(d.threshold_m, d.largest_gap_share * 100, "-o", color=col, ms=8,
            mec="white", mew=1.5, label=lab, zorder=3)
ax.axhline(10, color=MUTED, lw=1.2, ls="--", zorder=1)
ax.text(8.0, 11.5, "separation limit (10%)", ha="right", va="bottom", color=INK2, fontsize=12)
ax.axvspan(2.75, 3.25, color=BLUE, alpha=0.10, lw=0, zorder=0)
ax.text(3, 101, "T = 3 m", ha="center", va="bottom", color=BLUE, fontsize=12, fontweight="bold")
for t, y, txt in ((2, 35.1, "35%"), (3, 5.2, "5%")):
    ax.annotate(txt, (t, y), xytext=(10, 6), textcoords="offset points", color=BLUE,
                fontsize=13, fontweight="bold")
ax.set_xlabel("C2C threshold T (m)")
ax.set_ylabel("Largest gap, % of all gap volume")
ax.set_ylim(0, 108)
ax.set_xticks([1, 1.5, 2, 3, 4, 5, 8], ["1", "1.5", "2", "3", "4", "5", "8"])
ax.grid(axis="y")
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.92))
ax.set_title("Low T chains the canopy into one gap", fontsize=15)

for i, t in enumerate((2.0, T_OBJ)):
    a = fig.add_subplot(gs[i + 1])
    fp = footprints(t, 26)
    g = gaps_table(t, 26).set_index("object_id")
    fp["vol"] = fp["object_id"].map(g["voxel_volume_m3"])
    big = fp.loc[[fp["vol"].idxmax()]]
    area.boundary.plot(ax=a, color=MUTED, lw=1)
    fp.drop(big.index).plot(ax=a, color=UNCHANGED, lw=0)
    big.plot(ax=a, color=ORANGE, lw=0)
    a.set_aspect("equal")
    a.set_axis_off()
    share = big["vol"].iloc[0] / g["voxel_volume_m3"].sum() * 100
    a.set_title(f"T = {t:g} m: largest gap = {share:.0f}%", fontsize=15)
    if i == 0:
        scale_bar(a, 100)
fig.text(0.62, 0.0, "orange: the single largest gap    grey: all other gaps    (LFDP + 50 m, 26-connected)",
         color=INK2, fontsize=12, ha="center")
save(fig, "fig5_merging_transition")
