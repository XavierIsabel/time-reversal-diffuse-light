"""The geometric-depth axis: |U| against source-detector separation, with real overburden.

Companion to `fig-real-transport.png`, which is the OPTICAL axis (mu_s 0.05 -> 20 at fixed,
surface-tangent geometry). This is the axis that sweep never touched. Reads the JSON written by
`jtissue/examples/irreversibility_deep.py --json`.

Run: python plot_deep.py   (reads data/deep_sweep.json)
"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de"
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#2f8f5b"
plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "xtick.labelsize": 8, "ytick.labelsize": 8})
U_EXACT = 0.448132


def style(a):
    a.grid(True, color=GRID, lw=0.7, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)


rows = [r for r in json.load(open(sys.argv[1] if len(sys.argv) > 1 else "data/deep_sweep.json"))
        if not r.get("empty")]
rho = np.array([r["rho"] for r in rows])
u = np.array([r["u_test"] for r in rows])
se = np.array([r["u_sem"] for r in rows])
un = np.array([r["u_null"] for r in rows])
ev = np.array([r["events"] for r in rows])
ov = np.array([r["overburden"] for r in rows])

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3), gridspec_kw={"width_ratios": [1.35, 1]})
style(ax); style(ax2)

ax.axhline(U_EXACT, color=INK2, lw=1.2, ls="--", zorder=2)
ax.annotate(f"closed form  |U| = {U_EXACT:.6f}\n(medium constants only — no photon involved)",
            xy=(rho[len(rho)//2], U_EXACT), xytext=(0, 16), textcoords="offset points",
            ha="center", fontsize=8, color=INK2)
ax.errorbar(rho, u, yerr=se, color=BLUE, lw=2, marker="o", ms=7, capsize=3, elinewidth=1.3,
            zorder=3, label="|U| measured, regions BURIED")
ax.errorbar(rho, un, yerr=[r["u_null_sem"] for r in rows], color=ORANGE, lw=2, marker="s", ms=6,
            capsize=3, elinewidth=1.3, zorder=3, label="α = 0 null (no arrow in the medium)")
ax.set_xlabel("source–detector separation  ρ  (mm)   →  deeper interrogation")
ax.set_ylabel("|U(τ*)|")
ax.set_ylim(-0.03, 0.55)
ax.set_title("The asymmetry survives burial and clinical separation", loc="left")
ax.legend(frameon=False, fontsize=8, loc="center right")

ax2.plot(rho, ev, color=GREEN, lw=2, marker="D", ms=6, zorder=3, label="scattering events / photon")
ax2.plot(rho, ov * 100, color=INK2, lw=1.6, ls=":", marker="v", ms=5, zorder=3,
         label="static overburden (mm × 100)")
ax2.axhline(446, color=ORANGE, lw=1.2, ls="--", zorder=2)
ax2.annotate("deepest point of the OPTICAL sweep\n(446 events, zero overburden)",
             xy=(rho[0], 446), xytext=(4, 10), textcoords="offset points", fontsize=8, color=ORANGE)
ax2.set_xlabel("source–detector separation  ρ  (mm)")
ax2.set_ylabel("events per detected photon")
ax2.set_title("What the geometry actually buys", loc="left")
ax2.legend(frameon=False, fontsize=8, loc="upper left")

fig.tight_layout()
fig.savefig("../paper/figures/fig-deep-geometry.png", dpi=170)
print("wrote ../paper/figures/fig-deep-geometry.png")
