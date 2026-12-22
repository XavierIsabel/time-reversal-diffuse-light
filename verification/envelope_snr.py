"""How good must the per-window mobility estimate be for the envelope arrow to be measurable?

Bypasses the optics entirely: take the TRUE mobility series, add independent measurement noise at
a controlled signal-to-noise ratio, and read the asymmetry. This maps the one number a real
instrument controls -- per-window mobility SNR -- onto the thing that must be detected.
"""
import numpy as np, importlib.util, sys
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "envelope_route.py")).read()
src = src[:src.index('print(f"{N_PH} photons/detector')]
ns = {}
exec(compile(src, "er", "exec"), ns)
slow_pair, asym, LAG = ns["slow_pair"], ns["asym"], ns["LAG_SLOW"]

print(f"{'SNR (sd_sig/sd_noise)':>22} {'n_win':>8} {'driven':>20} {'null':>20} {'sep':>8}")
for nwin in (2500, 40_000):
    ns["N_WIN"] = nwin
    for snr in (np.inf, 3.0, 1.0, 0.5, 0.33, 0.2):
        d, n = [], []
        for s in range(8):
            r = np.random.default_rng(300 + s)
            for alpha, acc in ((0.8, d), (0.0, n)):
                m = np.log(slow_pair(alpha, np.random.default_rng(300 + s)))
                sd = m.std(0)
                noise = 0.0 if np.isinf(snr) else r.normal(0, sd / snr, m.shape)
                z = m + noise
                acc.append(asym(z[:, 0], z[:, 1], LAG))
        d, n = np.array(d), np.array(n)
        sep = (d.mean() - n.mean()) / np.hypot(d.std(ddof=1), n.std(ddof=1)) * np.sqrt(8)
        lbl = "inf (perfect)" if np.isinf(snr) else f"{snr:.2f}"
        print(f"{lbl:>22} {nwin:8d} {d.mean():9.5f} +-{d.std(ddof=1)/np.sqrt(8):7.5f} "
              f"{n.mean():9.5f} +-{n.std(ddof=1)/np.sqrt(8):7.5f} {sep:7.1f}", flush=True)
    print()
