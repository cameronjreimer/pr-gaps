"""Fig 8: threshold trade-off table (ADR 009). Two versions:
  fig8a  LFDP only (the provisional rule), fig8b  M3 island windows + nulls (outcome).
Values are copied from docs/decisions/009-gap-definition-rule.md (Evidence, Outcome)."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from common import BLUE, INK, INK2, save, style

style()
PASS_BG, FAIL_BG = "#d8efe3", "#f9d9d6"
PASS_FG, FAIL_FG = "#0d6b3f", "#a3221f"


def table(name, title, cols, rows, note):
    nr, nc = len(rows), len(cols)
    fig, ax = plt.subplots(figsize=(1.6 + 2.9 * nc, 1.7 + 0.9 * nr))
    ax.set_xlim(0, 1.1 + nc)
    ax.set_ylim(nr + 0.9, -0.55)
    ax.axis("off")
    ax.text(0.15, -0.05, "T", fontsize=15, fontweight="bold", va="center")
    for j, (h, sub) in enumerate(cols):
        ax.text(1.1 + j + 0.5, -0.17, h, ha="center", va="center", fontsize=15, fontweight="bold")
        ax.text(1.1 + j + 0.5, 0.22, sub, ha="center", va="center", fontsize=11, color=INK2)
    for i, (t, cells, chosen) in enumerate(rows):
        y = i + 1.0
        if chosen:
            ax.add_patch(FancyBboxPatch((0.03, y - 0.45), 1.04 + nc, 0.9,
                                        boxstyle="round,pad=0,rounding_size=0.08",
                                        fill=False, ec=BLUE, lw=2.5, zorder=4))
        ax.text(0.15, y, t, fontsize=16, fontweight="bold", va="center",
                color=BLUE if chosen else INK)
        for j, (ok, txt) in enumerate(cells):
            ax.add_patch(FancyBboxPatch((1.1 + j + 0.06, y - 0.36), 0.88, 0.72,
                                        boxstyle="round,pad=0,rounding_size=0.06",
                                        fc=PASS_BG if ok else FAIL_BG, ec="none"))
            ax.text(1.1 + j + 0.5, y, ("✓  " if ok else "✗  ") + txt, ha="center", va="center",
                    fontsize=14, color=PASS_FG if ok else FAIL_FG, fontweight="bold",
                    fontfamily=["DejaVu Sans"])
    # ax.set_title(title, loc="left", fontsize=17, pad=4)
    ax.text(0.05, nr + 0.7, note, fontsize=11, color=INK2, va="center")
    save(fig, name)


table("fig8a_tradeoff_lfdp", "Choosing the gap-object threshold (LFDP)",
      [("Separation", "largest gap ≤ 10% of volume"),
       ("Field: stem loss", "R² ≥ 0.500"),
       ("Field: basal-area loss", "R² ≥ 0.417")],
      [("2 m", [(False, "35%"), (True, "0.56"), (True, "0.45")], False),
       ("3 m", [(True, "5.2%"), (True, "0.51"), (True, "0.46")], True),
       ("4 m", [(True, "3.1%"), (False, "0.40"), (False, "0.39")], False),
       ("5 m", [(True, "4.2%"), (False, "0.26"), (False, "0.29")], False)],
      "LFDP + 50 m (25 ha), 26-connected, 40 m quadrats. Field limit = 90% of the best threshold's R².")

table("fig8b_tradeoff_island", "No threshold passes everywhere: 3 m chosen, failures reported",
      [("Separation", "windows passing, of 15"),
       ("Noise: EV1 null", "≤ 10% of Maria gap area"),
       ("Noise: FIA18 null", "≤ 10% of Maria gap area"),
       ("Field (LFDP)", "both R² ≥ 90% of best")],
      [("2 m", [(False, "2 / 15"), (False, "20.2%"), (True, "8.7%"), (True, "pass")], False),
       ("3 m", [(False, "5 / 15"), (False, "11.5%"), (True, "7.0%"), (True, "pass")], True),
       ("4 m", [(False, "8 / 15"), (True, "8.3%"), (True, "7.6%"), (False, "fail")], False),
       ("5 m", [(False, "7 / 15"), (True, "7.5%"), (True, "9.5%"), (False, "fail")], False)],
      "15 random 25 ha windows (dry, moist, wet, montane, EV1); same-epoch nulls = two 2017 flights days apart.")
