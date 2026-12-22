"""Does the arrow survive a FULLY decorrelating speckle, if you read it off the envelope?

THE PROBLEM THIS ADDRESSES. `brownian_overburden.py` showed that a live overburden decorrelates
the speckle carrier and destroys the raw-intensity two-detector estimator, because M_ij's ensemble
mean over speckle realisations is ZERO. Real tissue decorrelates in ~10-100 us at clinical
separations, while the physiology whose arrow we want lives at 0.1-1 s. So the raw-intensity route
is asked to hold a carrier still for 10^3-10^5 decorrelation times. It cannot.

THE ALTERNATIVE. Do what DCS actually does: never try to hold the carrier. Estimate a MOBILITY
INDEX per detector per short window from that window's own g2 decay -- a single-detector,
self-normalised, POSITIVE quantity whose ensemble mean is not zero -- and then cross-correlate the
two index time series at PHYSIOLOGICAL lags. Speckle averaging is then harmless by construction,
because the speckle has already been averaged inside each index.

WHAT IS SIMULATED. A field, not a linearised intensity -- this deliberately abandons the
linear-phase regime the Gram estimator lives in.

  E_d(t) = sum_p sqrt(w_p) exp(i[psi_p + phi_p(t)])

with phi_p a random walk whose STEP VARIANCE is modulated by the mobility of the region photon p
samples: var_p(t) = s0^2 * (wA_p m_A(t) + wB_p m_B(t)). The regional mobilities m_A, m_B are slow
OU processes with a directed lagged coupling A -> B -- the arrow lives in the MOBILITY, which is
what tissue actually offers, not in a rigid displacement shared by every scatterer.

Detector i's photons mostly sample region A, detector j's mostly B, with leakage.

TWO READOUTS COMPARED ON THE SAME FIELD:
  raw       cross-correlate the window-mean INTENSITIES        -- expected: destroyed
  envelope  cross-correlate the per-window MOBILITY INDEX      -- expected: survives

and both against a matched null with the coupling switched off.
"""
import numpy as np

rng = np.random.default_rng(29)

N_PH, N_WIN, W, TAU_H = 150, 2500, 160, 10      # photons/detector, windows, steps/window, decorr
TAU1 = 3                                         # fast lag for the g2 probe
TAU_C_SLOW, LAG_SLOW, ALPHA = 12.0, 4, 0.8       # slow OU time, coupling lag, drive (in windows)
LEAK, S0 = 0.15, 1.0 / np.sqrt(TAU_H)


def slow_pair(alpha, r):
    """Regional MOBILITIES m_A, m_B: slow OU, directed lagged coupling A -> B. (n_win, 2), >0."""
    n = N_WIN + LAG_SLOW
    a = np.exp(-1.0 / TAU_C_SLOW)
    e = r.normal(0, np.sqrt(1 - a * a), (n, 2))
    u = np.empty((n, 2)); u[0] = r.normal(0, 1, 2)
    for t in range(1, n):
        u[t] = a * u[t - 1] + e[t]
    ua, xi = u[LAG_SLOW:, 0], u[:N_WIN, 1]
    ub = alpha * u[:-LAG_SLOW, 0] + np.sqrt(1 - alpha**2) * xi
    # Log-normal, not 1 + c*u: mobility is a POSITIVE quantity and an additive parametrisation
    # goes negative on the tails (it did, and produced NaN). exp() is monotone, so the directed
    # coupling's asymmetry survives the transform.
    return np.exp(0.5 * np.stack([ua, ub], 1))


def run(alpha, r):
    """(raw_i, raw_j, env_i, env_j): per-window mean intensity and mobility index, per detector."""
    m = slow_pair(alpha, r)
    wa_i = np.clip(r.normal(1 - LEAK, 0.08, N_PH), 0, 1); wb_i = 1 - wa_i
    wb_j = np.clip(r.normal(1 - LEAK, 0.08, N_PH), 0, 1); wa_j = 1 - wb_j
    amp = [np.sqrt(r.uniform(0.5, 1.5, N_PH)), np.sqrt(r.uniform(0.5, 1.5, N_PH))]
    psi = [r.uniform(0, 2 * np.pi, N_PH), r.uniform(0, 2 * np.pi, N_PH)]
    phase = [psi[0].copy(), psi[1].copy()]
    mix = [(wa_i, wb_i), (wa_j, wb_j)]
    raw = np.zeros((N_WIN, 2)); env = np.zeros((N_WIN, 2))
    for k in range(N_WIN):
        for d in (0, 1):
            wa, wb = mix[d]
            sd = S0 * np.sqrt(wa * m[k, 0] + wb * m[k, 1])           # per-photon step std
            steps = r.normal(0, 1, (W, N_PH)) * sd
            ph = phase[d] + np.cumsum(steps, 0)
            phase[d] = ph[-1]
            fld = (amp[d] * np.exp(1j * ph)).sum(1)
            I = np.abs(fld) ** 2
            raw[k, d] = I.mean()
            g2 = float(np.mean(I[:-TAU1] * I[TAU1:]) / (I.mean() ** 2))
            env[k, d] = -np.log(max(g2 - 1.0, 1e-6))                  # monotone in mobility
    return raw, env


def asym(a, b, lag):
    """Normalised |C_ab(lag) - C_ba(lag)|, the envelope analogue of the estimator's numerator."""
    a = a - a.mean(); b = b - b.mean()
    cab = float(np.mean(a[:-lag] * b[lag:])); cba = float(np.mean(b[:-lag] * a[lag:]))
    return abs(cab - cba) / np.sqrt(float(np.mean(a * a)) * float(np.mean(b * b)))


print(f"{N_PH} photons/detector, {N_WIN} windows x {W} steps, speckle decorr tau_H = {TAU_H} steps")
print(f"window is {W//TAU_H}x tau_H, and the physiology (tau_c = {TAU_C_SLOW:.0f} windows, "
      f"lag {LAG_SLOW}) is {TAU_C_SLOW*W/TAU_H:.0f}x tau_H away.")
print("So the carrier decorrelates ~2000x within one physiological correlation time --")
print("the regime that kills the raw two-detector route.\n")

# INDEPENDENT REALISATIONS, not one. This project's own scar tissue: the 2026-08-14 "|U| excess"
# was four single-realisation points that evaporated at 24 traces per arm. One number per
# condition is not a result.
N_SEEDS = 8
out = {k: [] for k in ("drv_raw", "drv_env", "nul_raw", "nul_env")}
for sd in range(N_SEEDS):
    raw_d, env_d = run(ALPHA, np.random.default_rng(100 + sd))
    raw_n, env_n = run(0.0, np.random.default_rng(100 + sd))
    out["drv_raw"].append(asym(raw_d[:, 0], raw_d[:, 1], LAG_SLOW))
    out["drv_env"].append(asym(env_d[:, 0], env_d[:, 1], LAG_SLOW))
    out["nul_raw"].append(asym(raw_n[:, 0], raw_n[:, 1], LAG_SLOW))
    out["nul_env"].append(asym(env_n[:, 0], env_n[:, 1], LAG_SLOW))
    print(f"  seed {sd}: env driven {out['drv_env'][-1]:.5f}  null {out['nul_env'][-1]:.5f} | "
          f"raw driven {out['drv_raw'][-1]:.5f}  null {out['nul_raw'][-1]:.5f}", flush=True)

def ms(v):
    v = np.array(v); return v.mean(), v.std(ddof=1) / np.sqrt(len(v))

print(f"\n{N_SEEDS} independent realisations")
print(f"{'readout':<28} {'driven':>18} {'null':>18} {'separation':>12}")
for name, dk, nk in (("raw window intensity", "drv_raw", "nul_raw"),
                     ("MOBILITY INDEX (envelope)", "drv_env", "nul_env")):
    dm, ds = ms(out[dk]); nm, ns = ms(out[nk])
    sig = (dm - nm) / np.hypot(ds, ns)
    print(f"{name:<28} {dm:9.5f} +- {ds:6.5f} {nm:9.5f} +- {ns:6.5f} {sig:10.1f} s.e.")
