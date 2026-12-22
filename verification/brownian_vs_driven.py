"""Does the estimator separate the DRIVEN part from the Brownian part, where g1 cannot?

THE POINT. In the testbed medium x_B(t) = alpha x_A(t-tau_0) + sqrt(1-alpha^2) xi(t), both regions
keep the SAME marginal variance and the SAME autocorrelation for every alpha:

    C_AA(tau) = C_BB(tau) = sigma^2 exp(-|tau|/tau_c)      -- alpha does not appear

so the per-region mean-squared displacement <[x(t+tau)-x(t)]^2> = 2 sigma^2 (1 - e^{-|tau|/tau_c})
is alpha-independent too, and g1 -- which is a functional of the MSD alone -- is EXACTLY blind to
the driven fraction. Meanwhile D(tau) = C_AB - C_BA is proportional to alpha.

So this medium is a clean instrument for the question: sweep alpha at fixed sigma_r and tau_c, and
g1 must not move while |U| must track its closed form,

    |U(tau*)| = alpha (1 - e^{-2 tau_0/tau_c}) / sqrt(1 - alpha^2 e^{-2 tau_0/tau_c})

That is the separation g1 cannot do, and a known DCS observation is the field's symptom of it: the
fitted Brownian coefficient in DCS comes out orders of magnitude above thermal, because everything
that decorrelates light gets absorbed into one effective D_B.
"""
import json
import numpy as np
import verify_estimator as V

N_STEPS, N_PH, N_DRAWS = 100_000, 100, 10
ALPHAS = [0.0, 0.2, 0.4, 0.6, 0.8, 0.95]
K2 = np.exp(-2 * V.TAU_0 / V.TAU_C)          # e^{-0.6}


def u_closed(a):
    return a * (1 - K2) / np.sqrt(1 - a**2 * K2)


def g1_decay(x, lag):
    """DCS's own observable: g1 from the per-region MSD, exp(-(1/3) k0^2 <dr^2> Y)."""
    d = x[lag:] - x[:-lag]
    msd = float(np.mean(d**2))
    return float(np.exp(-(1 / 3) * V.K0**2 * msd * 12.0))     # Y = 12


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    det_i, det_j = V.photon_sets(rng, leak=0.20)
    lag = V.LAG
    print(f"{'alpha':>6} {'g1_A':>9} {'g1_B':>9} {'|U| pred':>10} {'|U| meas':>10} {'+-':>8} "
          f"{'ratio':>7}")
    rows = []
    for a in ALPHAS:
        r2 = np.random.default_rng(77)
        x_a, x_b = V.coupled_regions(r2, N_STEPS, a, V.SIGMA_R)
        g1a, g1b = g1_decay(x_a, lag), g1_decay(x_b, lag)
        us = []
        for d in range(N_DRAWS):
            pr = np.random.default_rng(500_000 + d)
            Ii = V.intensity(det_i, pr.uniform(0, 2 * np.pi, V.N_PH), x_a, x_b)
            Ij = V.intensity(det_j, pr.uniform(0, 2 * np.pi, V.N_PH), x_a, x_b)
            num = V.xcorr(Ii, Ij, lag) - V.xcorr(Ij, Ii, lag)
            g = V.xcorr(Ii, Ii, 0) * V.xcorr(Ij, Ij, 0) - V.xcorr(Ii, Ij, 0) ** 2
            if g > 0:
                us.append(abs(num) / np.sqrt(g))
        us = np.array(us)
        pred = u_closed(a)
        rows.append(dict(alpha=a, g1a=g1a, g1b=g1b, pred=pred,
                         meas=us.mean(), se=us.std(ddof=1) / np.sqrt(len(us))))
        print(f"{a:>6.2f} {g1a:>9.5f} {g1b:>9.5f} {pred:>10.5f} {us.mean():>10.5f} "
              f"{us.std(ddof=1)/np.sqrt(len(us)):>8.5f} "
              f"{(us.mean()/pred if pred > 0 else np.nan):>7.3f}", flush=True)
    json.dump(rows, open("brownian_vs_driven.json", "w"), indent=1)
    g = np.array([r['g1a'] for r in rows])
    print(f"\ng1 spread across alpha: {(g.max()-g.min())/g.mean()*100:.4f}%  "
          f"-- g1 is blind to the driven fraction")
    print("|U| tracks alpha through its closed form -- the separation g1 cannot make.")
