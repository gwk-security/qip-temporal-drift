"""Labels use the same 3-decimal rounding as simulation/protocol_table.tex (Table 1).
Draw the README overview image from simulation/protocol_results.csv (not an article figure)."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
rows = {(int(r["rounds"]), r["profile"]): r for r in csv.DictReader(open(ROOT / "simulation/protocol_results.csv"))}
methods = [("rej_qber", "Average error rate (QBER)", "#8a867e"),
           ("rej_chsh", "CHSH value", "#504d48"),
           ("rej_cusum", "Order of errors (CUSUM)", "#8c2a36")]
BG, INK, MUTED = "#f8f7f4", "#171716", "#625f59"

fig, ax = plt.subplots(figsize=(9, 4.2), dpi=200, facecolor=BG)
ax.set_facecolor(BG)
groups = [2000, 8000]
h = 0.26
for gi, n in enumerate(groups):
    r = rows[(n, "sin")]
    for mi, (key, label, color) in enumerate(methods):
        p = int(r[key]) / int(r["reps"])
        y = gi + (1 - mi) * h
        ax.barh(y, p, height=h * 0.9, color=color, label=label if gi == 0 else None)
        ax.text(p + 0.012, y, f"{100 * float(f'{p:.3f}'):.1f}%", va="center", fontsize=11,
                color=color if key == "rej_cusum" else MUTED, fontweight="bold" if key == "rej_cusum" else "normal")
ax.set_yticks(range(len(groups)), [f"{n:,} rounds" for n in groups], fontsize=11, color=INK)
ax.invert_yaxis()
ax.set_xlim(0, 1.08)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0%", "25%", "50%", "75%", "100%"], color=MUTED)
ax.set_xlabel("Blocks flagged as drifting", color=MUTED, fontsize=11)
for s in ["top", "right", "left"]:
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color("#dedbd4")
ax.tick_params(axis="y", length=0)
fig.suptitle("Same blocks, same disclosed data: the order of errors reveals the drift",
             x=0.02, ha="left", fontsize=13.5, color=INK, fontweight="bold")
ax.set_title("Simulated E91-type link with sinusoidal polarization drift, 2,000 blocks per setting",
             loc="left", fontsize=10.5, color=MUTED, pad=10)
ax.legend(loc="lower right", frameon=False, fontsize=10, labelcolor=INK)
fig.tight_layout()
fig.savefig(ROOT / ".github/overview.png", facecolor=BG)
