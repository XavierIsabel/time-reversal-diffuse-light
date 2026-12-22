"""One figure per result. Palette validated with the dataviz validator (light mode)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import os
FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "paper", "figures")

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de"
BLUE, ORANGE = "#2a78d6", "#eb6834"
plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "xtick.labelsize": 8, "ytick.labelsize": 8})


def style(a):
    a.grid(True, color=GRID, lw=0.7, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)


# ============================ 1. SINGLE DETECTOR =============================
phi = np.array([0.006, 0.063, 0.634, 3.169, 15.847, 63.389])
bal = np.array([-0.00004, 0.00021, 0.00931, 0.00662, -0.00001, -0.00004])
bse = np.array([0.00010, 0.00017, 0.00267, 0.00166, 0.00017, 0.00012])
iso = np.zeros(6); ise = np.array([0.00000, 0.00001, 0.00009, 0.00010, 0.00007, 0.00011])

fig, ax = plt.subplots(figsize=(8.2, 4.4))
style(ax)
ax.axhspan(-1, 1, xmin=0, xmax=0, color="none")
ax.axvspan(0.35, 6.0, color=BLUE, alpha=0.07, zorder=0)
ax.axhline(0, color=INK2, lw=1.0, ls="--", zorder=1)
ax.errorbar(phi, bal, yerr=bse, color=BLUE, lw=2, marker="o", ms=7, capsize=3,
            elinewidth=1.3, zorder=3, label="detector sees BOTH regions")
ax.errorbar(phi, iso, yerr=ise, color=ORANGE, lw=2, marker="s", ms=6, capsize=3,
            elinewidth=1.3, zorder=3, label="control: sees ONE region only")
ax.set_xscale("log")
ax.set_xlabel("accumulated phase  φ_rms  (radians)   →  bigger displacements, deeper light")
ax.set_ylabel("irreversibility detected\n(EPR, driven − control)")
ax.set_ylim(-0.0038, 0.0135)
ax.set_title("One detector CAN see the arrow of time — but only in a window",
             color=INK, loc="left", pad=10)
ax.legend(frameon=False, fontsize=8.5, loc="upper left", labelcolor=INK2)
ax.annotate("nothing here:\nsignal is Gaussian,\nand a Gaussian is\nalways reversible",
            xy=(0.0095, 0.0035), color=INK2, fontsize=8, ha="left", va="center")
ax.annotate("IT WORKS", xy=(1.4, 0.0107), color=BLUE, fontsize=10.5, ha="center", weight="bold")
ax.annotate("nothing here either:\nspeckle fully scrambled\nbetween samples",
            xy=(11.0, 0.0035), color=INK2, fontsize=8, ha="left", va="center")
ax.annotate("", xy=(0.35, -0.0022), xytext=(6.0, -0.0022),
            arrowprops=dict(arrowstyle="<->", color=BLUE, lw=1.3))
ax.annotate("useful window", xy=(1.45, -0.00245), color=BLUE, fontsize=8.5, ha="center", va="top")
fig.text(0.008, 0.012, "Ordinal-pattern entropy production on ONE intensity trace, minus a matched "
         "undriven control. Error bars ±1 s.e. over 8 speckle draws.", color=INK2, fontsize=7.5)
fig.tight_layout(rect=(0, 0.045, 1, 1))
fig.savefig(os.path.join(FIGS, "fig-single-detector.png"), dpi=200, facecolor=SURFACE); print("fig-single-detector.png")

# ============================ 2. FLOW PHANTOM ================================
q = np.array([1, 2, 3, 4, 5], float)
weak = np.array([3.38, 5.96, 8.88, 12.16, 12.25])
tiss = np.array([3.21, 6.27, 9.05, 11.95, 15.13])
fig, ax = plt.subplots(figsize=(7.4, 4.6)); style(ax)
xx = np.linspace(0, 5.4, 20)
ax.plot(xx, 3 * xx, color=INK2, lw=1.3, ls="--", zorder=1)
ax.plot(q, weak, color=ORANGE, lw=2, marker="s", ms=7, zorder=3,
        label="weak scattering  (μ$_s'$ = 0.2/mm)")
ax.plot(q, tiss, color=BLUE, lw=2, marker="o", ms=7.5, zorder=4,
        label="normal tissue  (μ$_s'$ = 1/mm)")
ax.set_xlim(0, 5.5); ax.set_ylim(0, 17)
ax.set_xlabel("detector separation  (channel segments, 4 mm each)")
ax.set_ylabel("measured lag  (time steps)")
ax.set_title("Flow phantom: the measured lag is the transit time the geometry imposes",
             color=INK, loc="left", pad=10)
ax.legend(frameon=False, fontsize=8.5, loc="upper left", labelcolor=INK2)
ax.annotate("imposed by the flow speed\n(3 steps per segment)", xy=(4.4, 13.2),
            xytext=(2.55, 15.4), color=INK2, fontsize=8,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.annotate("weak scattering loses\nthe widest separation", xy=(4.92, 12.1), xytext=(4.25, 5.4),
            color=ORANGE, fontsize=8, ha="center", va="top",
            arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.0,
                            connectionstyle="arc3,rad=-0.25"))
fig.text(0.008, 0.012, "Recovered speed 13550 mm/s at tissue scattering vs an imposed 13333 (+1.6%); "
         "13671 (+2.5%) at weak. More scattering is better.", color=INK2, fontsize=7.5)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(os.path.join(FIGS, "fig-flow-phantom.png"), dpi=200, facecolor=SURFACE); print("fig-flow-phantom.png")

# ============================ 3. REAL TRANSPORT ==============================
mus = np.array([0.05, 2.0, 10.0, 20.0]); U = np.array([0.45790, 0.44417, 0.43921, 0.43544])
Us = np.array([0.00006, 0.00074, 0.00291, 0.00873])
Yl = ["Y≈0.2", "Y≈9", "Y≈26", "Y≈44"]
fig, ax = plt.subplots(figsize=(7.4, 4.4)); style(ax)
ax.axhline(0.448132, color=INK2, lw=1.3, ls="--", zorder=1)
ax.errorbar(mus, U, yerr=Us, color=BLUE, lw=2, marker="o", ms=7, capsize=3, elinewidth=1.3, zorder=3)
ax.set_xscale("log"); ax.set_ylim(0, 0.60)
ax.set_xlabel("optical depth  μ$_s$  (1/mm)   →  more scattering")
ax.set_ylabel("|U|   recovered asymmetry")
ax.set_title("Real Monte Carlo transport: flat at the value predicted before any photon was launched",
             color=INK, loc="left", pad=10)
for x, y, l in zip(mus, U, Yl):
    ax.annotate(l, xy=(x, y), xytext=(0, -17), textcoords="offset points",
                ha="center", fontsize=7.5, color=INK2)
ax.annotate("exact 0.4481", xy=(6.0, 0.448132), xytext=(0.9, 0.535), color=INK2, fontsize=8.5,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.annotate("near-ballistic:\nonly 17 and 7 photons\nreach the two detectors",
            xy=(0.058, 0.451), xytext=(0.075, 0.22), color=INK2, fontsize=8,
            arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8,
                            connectionstyle="arc3,rad=0.2"))
fig.text(0.008, 0.012, "16 speckle draws per depth. Earlier normalisations scattered by 0.29–9.12 "
         "on these same traces; this one by 0.0002–0.035.", color=INK2, fontsize=7.5)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(os.path.join(FIGS, "fig-real-transport.png"), dpi=200, facecolor=SURFACE); print("fig-real-transport.png")

# ============================ 4. DIRECTION THRESHOLD =========================
r = np.array([1.0, 1.1, 1.25, 1.5, 2.0, 3.0, 4.0, 8.0])
frac = np.array([43.8, 80.0, 85.0, 83.3, 83.3, 85.2, 89.3, 89.7])
fig, ax = plt.subplots(figsize=(7.4, 4.4)); style(ax)
ax.axhline(50, color=INK2, lw=1.2, ls="--", zorder=1)
ax.plot(r, frac, color=BLUE, lw=2, marker="o", ms=7, zorder=3)
ax.set_xlim(0.9, 8.4); ax.set_ylim(35, 100)
ax.set_xscale("log"); ax.set_xticks([1, 1.25, 1.5, 2, 3, 4, 8])
ax.set_xticklabels(["1.0", "1.25", "1.5", "2", "3", "4", "8"])
from matplotlib.ticker import NullFormatter, NullLocator
ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel("how different the two regions' decorrelation times are   (τ$_c$ ratio)")
ax.set_ylabel("direction read correctly  (% of draws)")
ax.set_title("Telling which region drives which needs only ~10% contrast",
             color=INK, loc="left", pad=10)
ax.annotate("coin flip", xy=(6.6, 51.4), color=INK2, fontsize=8.5, ha="left")
ax.annotate("identical regions:\nno direction, ever\n(a symmetry, not noise)",
            xy=(1.01, 43.8), xytext=(1.28, 40.5), color=INK2, fontsize=8, va="center",
            arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
ax.annotate("10% is already enough", xy=(1.105, 78.6), xytext=(1.55, 68.0), color=BLUE,
            fontsize=8.5, arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.0,
                                          connectionstyle="arc3,rad=0.25"))
fig.text(0.008, 0.012, "Real tissue compartments differ by far more than 10% in decorrelation time. "
         "Differing in amplitude instead does NOT work.", color=INK2, fontsize=7.5)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(os.path.join(FIGS, "fig-direction-threshold.png"), dpi=200, facecolor=SURFACE); print("fig-direction-threshold.png")
