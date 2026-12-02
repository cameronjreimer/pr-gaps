"""Fig 7: field agreement. 40 m quadrats, gap area (26-connected) vs census damage,
and R^2 across thresholds with the 90%-of-best line (ADR 009 field test)."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import BLUE, INK2, MUTED, ORANGE, SWEEP, save, style

style()
q = pd.read_csv(SWEEP / "validation" / "quadrat_comparison.csv")
f = pd.read_csv(SWEEP / "validation" / "fit_stats.csv")
q = q[(q.layer == "q40") & (q.connectivity == 26)]
f = f[(f.layer == "q40") & (f.connectivity == 26) & (f.gap_metric == "gap_area_pct")]
DAMAGE = {"pct_loss": ("Stem loss", BLUE), "balr": ("Basal-area loss", ORANGE)}

# --- 7a: scatter at 2, 3, 5 m vs stem loss (fit: damage = a + b * gap area)
fig, axes = plt.subplots(1, 3, figsize=(15, 5.4), sharey=True)
for ax, t in zip(axes, (2.0, 3.0, 5.0)):
    d = q[q.threshold_m == t]
    s = f[(f.threshold_m == t) & (f.damage_metric == "pct_loss")].iloc[0]
    ax.plot([0, 100], [0, 100], color=MUTED, lw=1, ls="--", zorder=1)
    ax.scatter(d.gap_area_pct, d.pct_loss, s=46, color=BLUE, edgecolor="white", lw=1, zorder=3)
    xs = np.linspace(0, 100, 50)
    ys = s.intercept + s.slope * xs
    ok = (ys >= 0) & (ys <= 100)
    ax.plot(xs[ok], ys[ok], color=INK2, lw=2, zorder=2)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    ax.set_title(f"T = {t:g} m", fontsize=16, color=BLUE if t == 3 else "#0b0b0b")
    ax.text(4, 95, f"R² = {s.r2:.2f}", fontsize=15, fontweight="bold", va="top")
    ax.set_xlabel("Lidar gap area (% of quadrat)")
    ax.grid(True)
axes[0].set_ylabel("Census stem loss (%)")
# fig.suptitle(f"40 m census quadrats (n = {len(d)}): lidar gap area tracks stem loss",
#              x=0.06, ha="left", fontweight="bold", fontsize=17)
# fig.text(0.06, -0.01, "dashed: 1:1    solid: least-squares fit    LFDP post-Maria census, 26-connected gaps",
#          color=INK2, fontsize=12)
save(fig, "fig7a_quadrat_scatter")

# --- 7b: R^2 vs threshold, both damage metrics, 90% of best
fig, ax = plt.subplots(figsize=(9.5, 5.4))
for m, (lab, col) in DAMAGE.items():
    d = f[f.damage_metric == m].sort_values("threshold_m")
    ax.plot(d.threshold_m, d.r2, "-o", color=col, ms=8, mec="white", mew=1.5, zorder=3)
    best = d.r2.max()
    ax.hlines(0.9 * best, 0.8, 8.2, color=col, lw=1.8, ls=":", zorder=2)
    last = d.iloc[-1]
    ax.text(8.35, last.r2, lab, color=col, va="center", fontsize=13, fontweight="bold")
ax.text(8.2, 0.9 * f[f.damage_metric == "pct_loss"].r2.max() + 0.012,
        "dotted: 90% of best R²", ha="right", color=INK2, fontsize=11)
ax.axvspan(2.75, 3.25, color=BLUE, alpha=0.12, lw=0)
ax.text(3, 0.03, "T = 3 m", color=BLUE, ha="center", fontweight="bold", fontsize=12)
ax.set_xticks([1, 1.5, 2, 3, 4, 5, 8], ["1", "1.5", "2", "3", "4", "5", "8"])
ax.set_xlim(0.8, 8.2)
ax.set_ylim(0, 0.65)
ax.set_xlabel("C2C threshold T (m)")
ax.set_ylabel("R², gap area vs census loss")
ax.grid(axis="y", alpha=0.5)
# ax.set_title("Field agreement peaks at 2–3 m (40 m quadrats)")
save(fig, "fig7b_r2_by_threshold")
