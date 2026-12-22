"""The README figure: the arrow survives the scattering, and disappears when the tissue moves.

Reads only frozen results from verification/:
  left   data/deep_sweep.json        two-detector estimate, regions buried, at each separation
  right  epr_gram_matched.json       two-detector estimate as the background motion speeds up
         epr_stage2_balanced.json    one-detector estimate (ordinal EPR), same sweep

Run from the repository root:  uv run python docs/make_figure.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V = os.path.join(ROOT, "verification")
EXACT = 0.448132          # the asymmetry fixed by the medium, before any light is simulated

SURFACE, INK, INK2, GRID = "#ffffff", "#111111", "#555555", "#e6e6e6"
BLUE, ORANGE, GREY, SHADE = "#2a78d6", "#eb6834", "#9a9a9a", "#fbe3d8"
plt.rcParams.update({
    "font.size": 15, "axes.labelsize": 15, "axes.titlesize": 19, "xtick.labelsize": 14,
    "ytick.labelsize": 14, "legend.fontsize": 14, "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE, "text.color": INK, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID})


def load(name):
    with open(os.path.join(V, name)) as f:
        return json.load(f)


def style(ax):
    ax.grid(True, axis="y", color=GRID, lw=1, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_ylim(-8, 118)
    ax.set_yticks([0, 25, 50, 75, 100])


fig, (a, b) = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw=dict(wspace=0.28))

# ---- left: through tissue, the arrow is still there --------------------------------------
deep = load("data/deep_sweep.json")
rho = [r["rho"] for r in deep]
kept = [100 * r["u_test"] / EXACT for r in deep]
null = [100 * r["u_null"] / EXACT for r in deep]
style(a)
x = range(len(rho))
a.bar([i - 0.2 for i in x], kept, width=0.38, color=BLUE, zorder=3,
      label="tissue whose motion has a direction")
a.bar([i + 0.2 for i in x], null, width=0.38, color=GREY, zorder=3,
      label="control with no direction")
a.set_xticks(list(x), [f"{r:.0f}" for r in rho])
a.set_xlabel("distance from light source to detector (mm)")
a.set_ylabel("arrow of time recovered (%)")
a.set_title("Through tissue, the arrow survives", loc="left", pad=14)
a.legend(loc="upper left", bbox_to_anchor=(0, 1.0), frameon=False, ncol=1)
a.set_ylim(-8, 140)

# ---- right: when the background tissue moves, it disappears -------------------------------
gram = load("epr_gram_matched.json")
two = [100 * r["u_driven"] / EXACT for r in gram]
labels = ["still"] + [f"{r['tau_h'] * 1e3:g}" for r in gram[1:]]
st2 = load("epr_stage2_balanced.json")["rows"]
ar1 = [r for r in st2 if r["carrier"] in ("frozen", "ar1")][:5]
one = [100 * r["diff"] / ar1[0]["diff"] for r in ar1]
style(b)
xs = list(range(len(labels)))
b.axvspan(2.5, 4.4, color=SHADE, zorder=0)
b.text(3.45, 108, "living tissue\n(well under 1 ms)", ha="center", va="top", color=ORANGE, fontsize=14)
b.plot(xs, two, color=BLUE, lw=3.5, marker="o", ms=11, zorder=3, label="two detectors")
b.plot(xs, one, color=ORANGE, lw=3.5, marker="s", ms=10, zorder=3, label="one detector")
b.set_xticks(xs, labels)
b.set_xlim(-0.4, 4.4)
b.set_xlabel("time for background motion to scramble the light (ms)")
b.set_ylabel("arrow of time recovered (%)")
b.set_title("When the tissue moves, it disappears", loc="left", pad=14)
b.legend(loc="center left", bbox_to_anchor=(0.25, 0.5), frameon=False)

out = os.path.join(ROOT, "docs", "arrow-survives-then-disappears.png")
fig.savefig(out, dpi=150, bbox_inches="tight", facecolor=SURFACE)
print("wrote", out)
