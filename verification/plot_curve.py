import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de"
BLUE, ORANGE = "#2a78d6", "#eb6834"

d = json.load(open("curve.json"))
rows = d["rows"]
leak = np.array([r["leak"] for r in rows])
u = np.array([r["u_mean"] for r in rows])
usem = np.array([r["u_sem"] for r in rows])
eff = np.array([r["eff"] for r in rows])
effth = np.array([r["eff_th"] for r in rows])
sem_eff = 2 * np.array([r["p_sem"] for r in rows])
n5 = 25.0 / eff**2

# honest asymmetric bars on the cost: propagate +-1 s.e. on the efficiency
lo_eff = np.clip(eff - sem_eff, 1e-3, None)
hi_eff = eff + sem_eff
n5_hi, n5_lo = 25.0 / lo_eff**2, 25.0 / hi_eff**2

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "xtick.labelsize": 8, "ytick.labelsize": 8,
})
fig, ax = plt.subplots(1, 3, figsize=(12.0, 3.7))
for a in ax:
    a.grid(True, color=GRID, lw=0.7, zorder=0)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    a.set_xlabel("region confusion   $Y_{other}/Y_{own}$")
    a.set_xlim(-0.05, 1.0)

# --- A: magnitude survives -------------------------------------------------
a = ax[0]
a.axhline(d["u_pred"], color=INK2, lw=1.3, ls=(0, (5, 3)), zorder=1)
a.errorbar(leak, u, yerr=usem, color=BLUE, lw=2, marker="o", ms=5.5,
           capsize=2.5, elinewidth=1.2, zorder=3)
a.set_ylim(0, 0.62)
a.set_ylabel("|U|   recovered asymmetry")
a.set_title("Magnitude survives intact", color=INK, loc="left", pad=9)
a.annotate(f"exact value {d['u_pred']:.4f}", xy=(0.62, d["u_pred"]),
           xytext=(0.30, 0.545), color=INK2, fontsize=8,
           arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=2))
a.annotate("flat to the 4th decimal\nacross the whole range", xy=(0.02, 0.09),
           color=INK2, fontsize=8)

# --- B: direction degrades -------------------------------------------------
a = ax[1]
a.plot(leak, effth, color=ORANGE, lw=2, zorder=2,
       label=r"theory  $\frac{2}{\pi}\arcsin r$  (upper bound)")
a.errorbar(leak, eff, yerr=sem_eff, color=BLUE, lw=0, marker="o", ms=6,
           capsize=2.5, elinewidth=1.2, zorder=3, label="measured")
a.axhline(0, color=GRID, lw=1)
a.set_ylim(-0.10, 1.12)
a.set_ylabel("direction efficiency   $2P-1$")
a.set_title("Direction is what transport costs you", color=INK, loc="left", pad=9)
a.legend(frameon=False, fontsize=7.5, loc="upper right", labelcolor=INK2,
         handlelength=1.6, borderpad=0.2)
a.annotate("1 = arrow always read correctly\n0 = coin flip", xy=(-0.03, -0.055),
           color=INK2, fontsize=8, va="bottom")

# --- C: what it costs ------------------------------------------------------
a = ax[2]
a.errorbar(leak, n5, yerr=[n5 - n5_lo, n5_hi - n5], color=BLUE, lw=2, marker="o",
           ms=5.5, capsize=2.5, elinewidth=1.2, zorder=3)
a.set_yscale("log")
a.set_ylim(12, 6e4)
a.set_ylabel("speckle draws for a 5$\\sigma$ direction call")
a.set_title("Cost of calling A$\\rightarrow$B", color=INK, loc="left", pad=9)
for x, y, dx, dy, ha in ((0.0, 25, 9, -3, "left"), (0.20, 146, 0, 9, "center"),
                         (0.50, 291, 0, 9, "center"), (0.85, 2197, -6, 9, "right")):
    a.annotate(f"{y:,.0f}", xy=(x, y), xytext=(dx, dy), textcoords="offset points",
               ha=ha, fontsize=7.5, color=INK2)
a.annotate("bars are $\\pm1$ s.e.\nbeyond ~0.8 the cost is\nunbounded within noise",
           xy=(-0.03, 2.6e4), color=INK2, fontsize=7.5, va="top")

fig.suptitle("Diffuse transport does not average the arrow of time away — it randomises which way it points",
             color=INK, fontsize=11.5, x=0.006, ha="left", y=0.995)
fig.text(0.006, 0.005, "150 speckle draws per point (3 photon-tally realisations x 50 carriers); "
         "synthetic tallies, leakage as a proxy for optical depth. "
         "Medium: alpha=0.8, tau_0=3e-4 s, tau_c=1e-3 s.",
         color=INK2, fontsize=7, ha="left")
fig.tight_layout(rect=(0, 0.035, 1, 0.925))
fig.savefig("../paper/figures/direction-vs-confusion.png", dpi=200, facecolor=SURFACE)
print("wrote direction-vs-confusion.png")
