"""Figures for EPR-REAL-TRANSPORT.md.

  fig-epr-real-transport.png   stage 1: the phi window on real transport, with the isolated
                               control and the synthetic curve it replaces.
  fig-epr-carrier.png          stage 2: the EPR difference against tau_H on the SAME axes as
                               |U|'s decay -- the whole question in one panel.
  fig-epr-photons.png          stage 3: the photon-count floor.
"""
import json, os, sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "..", "paper", "figures")


def load(name):
    p = os.path.join(HERE, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def rows(d):
    return d["rows"] if isinstance(d, dict) and "rows" in d else d


def fig_stage1(out="fig-epr-real-transport.png"):
    main = load("epr_stage1_balanced.json")
    iso = load("epr_stage1_balanced_isolated.json")
    syn = load("epr_axis_check.json")
    if main is None:
        return None
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    r = rows(main)
    phi = np.array([x["phi"] for x in r]); d = np.array([x["diff"] for x in r])
    se = np.array([x["se"] for x in r])
    ax.errorbar(phi, d, yerr=se, marker="o", lw=1.8, ms=6, color="#1f77b4", capsize=3,
                label="real transport, both regions")
    if iso:
        ri = rows(iso)
        ax.errorbar([x["phi"] for x in ri], [x["diff"] for x in ri], yerr=[x["se"] for x in ri],
                    marker="s", lw=1.4, ms=5, color="#d62728", capsize=3,
                    label="real transport, ONE region (control)")
    r20 = load("epr_stage1_rho20.json")
    if r20:
        rr = rows(r20)
        ax.errorbar([x["phi"] for x in rr], [x["diff"] for x in rr], yerr=[x["se"] for x in rr],
                    marker="D", lw=1.6, ms=5, color="#ff7f0e", capsize=3,
                    label=r"real transport, clinical $\rho$ = 20 mm")
    if syn:
        s = [x for x in syn if x["mode"] == "PAIRED" and x["leak"] == 1.0]
        ax.errorbar([x["phi"] for x in s], [x["diff"] for x in s], yerr=[x["se"] for x in s],
                    marker="^", lw=1.2, ms=5, ls="--", color="#7f7f7f", capsize=3, alpha=0.8,
                    label="synthetic detector (what this replaces)")
    ax.axhline(0, lw=0.8, color="k")
    ax.axvspan(0.5, 5.0, color="#2ca02c", alpha=0.10, lw=0)
    ax.text(1.5, ax.get_ylim()[1] * 0.93, "phi = 0.5-5 rad", color="#2ca02c", fontsize=9)
    ax.axvline(1.18, color="#2ca02c", ls=":", lw=1.4)
    ax.text(1.18, ax.get_ylim()[1] * 0.80, " DCS at rho=25 mm", color="#2ca02c", fontsize=8.5)
    ax.set_xscale("log")
    ax.set_xlabel(r"accumulated phase $\phi_{\rm rms}$ (rad)")
    ax.set_ylabel("EPR(test) - EPR(null)")
    ax.set_title("Ordinal EPR on one speckle trace, real Monte Carlo transport, frozen carrier",
                 fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    p = os.path.join(FIGS, out)
    fig.savefig(p, dpi=150)
    print("wrote", p)
    return p


def fig_stage2(out="fig-epr-carrier.png"):
    """Two panels because the story spans two scales: the drop from 1, and what is left after it."""
    s2 = load("epr_stage2_balanced.json")
    gram = load("epr_gram_matched.json")
    mit = load("epr_mitigate_balanced.json")
    if s2 is None:
        return None
    r = rows(s2)
    FROZ_X = 4e3                       # where "frozen" sits on a log tau_H axis
    base = next(x["diff"] for x in r if x["tau_h"] is None)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.4, 4.5),
                                 gridspec_kw=dict(width_ratios=[1.25, 1]))

    def series(ax, xs, ys, es, **kw):
        ax.errorbar(xs, ys, yerr=es, capsize=3, **kw)

    def add_all(ax):
        for kind, c, m, lbl in (("ar1", "#1f77b4", "o", "EPR difference, ar1 carrier"),
                                ("dws", "#9467bd", "D", "EPR difference, dws carrier")):
            pts = [x for x in r if x["carrier"] == kind and x["tau_h"] is not None]
            if not pts:
                continue
            xs = [FROZ_X] + [x["tau_h"] * 1e3 for x in pts]
            ys = [1.0] + [x["diff"] / base for x in pts]
            es = [0.0] + [x["se"] / abs(base) for x in pts]
            series(ax, xs, ys, es, marker=m, lw=1.8, ms=6, color=c, label=lbl)
        if mit:
            # a FIXED filter, not the best-of -- picking the largest z per tau_H out of four
            # filters would be selecting on the noise. 51 steps = 5.1 ms is the shortest length
            # measured to leave the frozen-carrier signal intact (0.00802 vs 0.00822).
            W = 51
            sel = {x["tau_h"]: x for x in rows(mit) if x.get("highpass") == W}
            ks = sorted(k for k in sel if k is not None)
            if ks and None in sel:
                b2 = sel[None]["diff"]
                series(ax, [FROZ_X] + [k * 1e3 for k in ks],
                       [1.0] + [sel[k]["diff"] / b2 for k in ks],
                       [0.0] + [sel[k]["se"] / abs(b2) for k in ks],
                       marker="v", lw=1.4, ms=6, ls="--", color="#2ca02c",
                       label="EPR, 5.1 ms high-pass (mitigation 5a)")
        # NOT plotted: mitigation 5b (windowing at tau_H). Its estimator sits on a floor 160x
        # larger, so normalising to the frozen difference gives error bars of +-0.11 on this
        # scale -- wider than |U|'s whole surviving signal. It is flat at zero like 5a; the
        # numbers are in the section 5b table, where the matched null is visible beside them.
        if gram:
            g = [x for x in rows(gram) if x["tau_h"] is not None]
            fz = [x for x in rows(gram) if x["tau_h"] is None]
            b = fz[0]["u_driven"] if fz else 1.0
            ax.plot([FROZ_X] + [x["tau_h"] * 1e3 for x in g],
                    [1.0] + [x["u_driven"] / b for x in g], marker="s", lw=1.8, ms=6,
                    color="#d62728", label="|U|, two-detector Gram (OVERBURDEN.md §2)")
            ax.plot([x["tau_h"] * 1e3 for x in g], [x["u_null"] / b for x in g], marker="x",
                    lw=1.0, ms=5, ls=":", color="#d62728", alpha=0.75, label="|U| null (its floor)")
        ax.axvline(1.0, color="k", ls="--", lw=1.0)
        ax.axhline(0, lw=0.8, color="k")
        ax.set_xscale("log")
        ax.set_xlabel(r"host carrier decorrelation time $\tau_H$ (ms)")
        ax.set_xticks([0.1, 1, 10, 100, FROZ_X])
        ax.set_xticklabels(["0.1", "1", "10", "100", "frozen"])

    add_all(a1); add_all(a2)
    a1.set_ylim(-0.08, 1.08)
    a1.set_ylabel("signal, as a fraction of its frozen-carrier value")
    a1.text(1.15, 0.86, "$\\tau_c$ = 1 ms\nin vivo, $\\tau_H$ is below this", fontsize=8.5)
    a1.legend(fontsize=8, loc="center left")
    a2.set_ylim(-0.03, 0.09)
    a2.set_title("same, zoomed on the live-carrier end", fontsize=10)
    fig.suptitle(r"Does the single-detector route hold where $|U|$ floored?   "
                 r"(real transport, T = 10 s, $\phi_{\rm rms}$ = 0.56 rad)")
    fig.tight_layout()
    p = os.path.join(FIGS, out)
    fig.savefig(p, dpi=150)
    print("wrote", p)
    return p


def fig_stage3(out="fig-epr-photons.png"):
    s3 = load("epr_stage3_balanced.json")
    if s3 is None:
        return None
    r = rows(s3)
    n = np.array([x["n_ph"] for x in r]); d = np.array([x["diff"] for x in r])
    se = np.array([x["se"] for x in r])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
    a1.errorbar(n, d, yerr=se, marker="o", lw=1.8, capsize=3, color="#1f77b4")
    a1.axhline(0, lw=0.8, color="k"); a1.set_xscale("log")
    a1.set_xlabel("photons in the detector mask"); a1.set_ylabel("EPR(test) - EPR(null)")
    a2.plot(n, d / np.where(se > 0, se, np.nan), marker="o", lw=1.8, color="#ff7f0e")
    a2.axhline(0, lw=0.8, color="k"); a2.axhline(2, lw=0.9, ls="--", color="gray")
    a2.set_xscale("log"); a2.set_xlabel("photons in the detector mask"); a2.set_ylabel("z")
    fig.suptitle("Ordinal EPR against detected-photon count, real transport")
    fig.tight_layout()
    p = os.path.join(FIGS, out)
    fig.savefig(p, dpi=150)
    print("wrote", p)
    return p


def fig_decompose(out="fig-epr-decompose.png"):
    """The spec's stage-2 check: does the QUADRATIC coefficient survive where the linear one does
    not? Both are plotted against sqrt(tau_H/T), the law OVERBURDEN.md section 2 predicts for the
    linear one alone."""
    d = load("epr_decompose_balanced.json")
    if d is None:
        return None
    r = [x for x in rows(d) if x["tau_h"] is not None]
    if not r:
        return None
    t = np.array([x["tau_h"] for x in r]) * 1e3
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(t, [x["sqrt_tau_T"] for x in r], lw=2.4, color="#999999", ls="-", zorder=1,
            label=r"$\sqrt{\tau_H/T}$  (OVERBURDEN.md §2's law)")
    ax.plot(t, [x["R_over_frozen"] for x in r], marker="o", ms=7, lw=1.8, color="#1f77b4",
            label=r"$|\langle R\rangle|$ — LINEAR coefficient")
    ax.plot(t, [x["G_over_frozen"] for x in r], marker="D", ms=7, lw=1.8, color="#d62728",
            label=r"$\|\langle G\rangle\|$ — QUADRATIC coefficient")
    ax.axhline(1.0, lw=0.9, ls=":", color="k")
    ax.text(t.min() * 1.1, 1.05, "predicted for the quadratic term: flat at 1", fontsize=9)
    ax.axvline(1.0, color="k", ls="--", lw=1.0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"host carrier decorrelation time $\tau_H$ (ms)")
    ax.set_ylabel("time-averaged coefficient, / frozen-carrier value")
    ax.set_title("Both coefficients decay, and both on the same law\n"
                 r"(real transport, $\phi_{\rm rms}$ = 0.56 rad, T = 10 s, 24 traces)",
                 fontsize=11)
    ax.legend(fontsize=9, loc="lower right")
    fig.tight_layout()
    p = os.path.join(FIGS, out)
    fig.savefig(p, dpi=150)
    print("wrote", p)
    return p


if __name__ == "__main__":
    os.makedirs(FIGS, exist_ok=True)
    which = sys.argv[1:] or ["1", "2", "3", "4"]
    if "1" in which: fig_stage1()
    if "2" in which: fig_stage2()
    if "3" in which: fig_stage3()
    if "4" in which: fig_decompose()
