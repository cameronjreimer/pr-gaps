"""Fig 4: choosing the noise floor. Distribution of 2017 -> 2018 C2C distance for ground returns
(class 2: should not have moved) and for vegetation returns (the Maria interval), with the
excluded zone below 2 m and the candidate thresholds."""
import matplotlib.pyplot as plt
import numpy as np

from common import BLUE, INK2, MUTED, ORANGE, eligible, load_pre, save, style

style()
a = load_pre()
c2c = np.asarray(a["c2c"])
valid = np.asarray(a["valid"])
cls = np.asarray(a["classification"])
ground = c2c[valid & (cls == 2)]
veg = c2c[eligible(a)]
p99 = np.percentile(ground, 99)

bins = np.logspace(-2.5, np.log10(40), 120)
fig, ax = plt.subplots(figsize=(11, 5.6))
for d, col, lab in ((ground, MUTED, f"Ground returns (n = {len(ground)/1e6:.1f} M)"),
                    (veg, ORANGE, f"Vegetation returns (n = {len(veg)/1e6:.1f} M)")):
    h, e = np.histogram(d, bins=bins)
    share = h / h.sum() * 100
    ax.fill_between(e[:-1], share, step="post", color=col, alpha=0.25, lw=0)
    ax.step(e[:-1], share, where="post", color=col, lw=2, label=lab)
ymax = ax.get_ylim()[1]
ax.axvspan(1e-3, 2, color=MUTED, alpha=0.10, lw=0, zorder=0)
ax.axvline(p99, color=INK2, lw=1.2, ls=":")
ax.text(p99 * 0.92, ymax * 0.97, f"ground p99\n{p99:.2f} m", ha="right", va="top", fontsize=12, color=INK2)
ax.text(1.9, ymax * 0.97, "excluded:\nwithin\nnoise", ha="right", va="top", fontsize=12, color=INK2)
rows = []
for t in (2, 3, 4, 5):
    above = (veg >= t).mean() * 100
    ax.axvline(t, color=BLUE if t == 3 else INK2, lw=2 if t == 3 else 1, ls="-" if t == 3 else "--")
    ax.text(t, ymax * 1.005, f"{t}", ha="center", va="bottom", fontsize=12,
            color=BLUE if t == 3 else INK2, fontweight="bold")
    rows.append(f"T = {t} m:  {above:.1f}%")
ax.text(0.985, 0.62, "Vegetation returns ≥ T\n" + "\n".join(rows), transform=ax.transAxes,
        ha="right", va="top", fontsize=12.5, color=INK2, linespacing=1.5,
        bbox=dict(fc="white", ec="#e4e3df", boxstyle="round,pad=0.5"))
ax.set_xscale("log")
ax.set_xlim(10 ** -2.5, 40)
ax.set_xticks([0.01, 0.1, 1, 2, 3, 5, 10, 30], ["0.01", "0.1", "1", "2", "3", "5", "10", "30"])
ax.set_xlabel("C2C distance, 2017 return → nearest 2018 return (m, log scale)")
ax.set_ylabel("% of returns per bin")
ax.legend(loc="upper left", fontsize=12)
# ax.set_title("Thresholds start above the distance that unchanged ground already shows", pad=22)
save(fig, "fig4_noise_floor")
print("ground p50/p90/p99", np.percentile(ground, [50, 90, 99]))
