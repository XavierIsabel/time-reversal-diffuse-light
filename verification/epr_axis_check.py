"""Which axis does single_detector.py's error bar average over?

`single_detector.run()` draws ONE displacement trace per arm and then loops `n_draws` times over
the SPECKLE PHASE only. Its standard error is therefore a speckle-to-speckle quantity, and the
reported z = 3.5 / 4.0 says "this speckle draw sees an arrow on THIS trace", not "the medium has
one". OVERBURDEN.md records the same trap being sprung on 2026-08-14 and costing a finding.

This script runs the identical experiment three ways and prints them side by side:

  ONE-TRACE     the original: one displacement trace per arm, n_draws speckle draws.
  INDEP         n_draws INDEPENDENT displacement traces, one speckle draw each. Unpaired.
  PAIRED        n_draws independent displacement traces; test and null share the trace's
                underlying noise (same `a`, same `xi`, only alpha differs) and the same speckle
                phases, so the difference is taken within a draw. Same axis as INDEP, less noise.

Nothing else differs. Synthetic detector throughout -- this is a statistics check, not physics.
"""
import json
import multiprocessing as mp
import sys

import numpy as np

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_estimator as V
from single_detector import ordinal_epr, one_detector, N_PH, SIGMAS

N_STEPS = 100_000
N_DRAWS = 24


def _epr(det, psi, x_a, x_b):
    return ordinal_epr(np.asarray(V.intensity(det, psi, x_a, x_b), float))


def _one_trace(args):
    """Original: displacement seed fixed, speckle seed varies."""
    sigma, leak, d, seed = args
    det = one_detector(np.random.default_rng(seed), leak=leak)
    psi = np.random.default_rng(900_000 + d).uniform(0, 2 * np.pi, N_PH)
    out = []
    for alpha in (V.ALPHA, 0.0):
        x_a, x_b = V.coupled_regions(np.random.default_rng(seed + 1), N_STEPS, alpha, sigma)
        out.append(_epr(det, psi, x_a, x_b))
    return out


def _indep(args):
    """Independent trace per draw. Test and null get DIFFERENT traces (unpaired)."""
    sigma, leak, d, seed = args
    det = one_detector(np.random.default_rng(seed), leak=leak)
    out = []
    for k, alpha in ((0, V.ALPHA), (1, 0.0)):
        tr = np.random.default_rng([seed, d, k, 11])
        x_a, x_b = V.coupled_regions(tr, N_STEPS, alpha, sigma)
        psi = np.random.default_rng([seed, d, k, 12]).uniform(0, 2 * np.pi, N_PH)
        out.append(_epr(det, psi, x_a, x_b))
    return out


def _paired(args):
    """Independent trace per draw, but test and null share it: same `a`, same `xi`, same psi."""
    sigma, leak, d, seed = args
    det = one_detector(np.random.default_rng(seed), leak=leak)
    psi = np.random.default_rng([seed, d, 12]).uniform(0, 2 * np.pi, N_PH)
    out = []
    for alpha in (V.ALPHA, 0.0):
        tr = np.random.default_rng([seed, d, 11])       # SAME stream for both arms
        x_a, x_b = V.coupled_regions(tr, N_STEPS, alpha, sigma)
        out.append(_epr(det, psi, x_a, x_b))
    return out


MODES = {"ONE-TRACE": _one_trace, "INDEP": _indep, "PAIRED": _paired}


def sweep(mode, leak, pool, n_draws=N_DRAWS, seed=17):
    fn = MODES[mode]
    rows = []
    for sigma in SIGMAS:
        res = np.array(pool.map(fn, [(sigma, leak, d, seed) for d in range(n_draws)]))
        t, n = res[:, 0], res[:, 1]
        if mode == "PAIRED":
            diff = t - n
            d_, se = diff.mean(), diff.std(ddof=1) / np.sqrt(n_draws)
        else:
            d_ = t.mean() - n.mean()
            se = np.hypot(t.std(ddof=1), n.std(ddof=1)) / np.sqrt(n_draws)
        phi = np.sqrt(12.0) * V.K0 * np.sqrt(2 / 3) * sigma
        rows.append(dict(mode=mode, leak=leak, sigma=sigma, phi=phi, test=t.mean(),
                         null=n.mean(), diff=d_, se=se, z=d_ / se if se > 0 else np.nan,
                         sd_test=t.std(ddof=1), sd_null=n.std(ddof=1)))
    return rows


if __name__ == "__main__":
    print(f"{N_STEPS} steps, {N_PH} photons, {N_DRAWS} draws, synthetic detector\n")
    allrows = []
    with mp.Pool(12) as pool:
        for leak, tag in ((1.0, "BALANCED (sees both regions)"), (0.0, "ISOLATED (region A only)")):
            for mode in MODES:
                print(f"--- {tag} | {mode} ---")
                print(f"{'sigma_r':>9} {'phi(rad)':>10} {'EPR test':>10} {'EPR null':>10} "
                      f"{'diff':>12} {'+-':>9} {'z':>7}")
                for r in sweep(mode, leak, pool):
                    allrows.append(r)
                    print(f"{r['sigma']:>9.1e} {r['phi']:>10.3f} {r['test']:>10.5f} "
                          f"{r['null']:>10.5f} {r['diff']:>+12.5f} {r['se']:>9.5f} "
                          f"{r['z']:>7.1f}", flush=True)
                print()
    json.dump(allrows, open("epr_axis_check.json", "w"), indent=1)
