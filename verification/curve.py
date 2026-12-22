"""The deliverable curve: magnitude survival and DIRECTION recoverability vs region confusion.

For each leakage level (Y_other/Y_own -- the proxy for optical depth, since deeper light makes
each detector's banana sample both regions more equally) measure, over independent photon-tally
realisations and independent speckle draws:

  * |U|                  -- the corrected estimator.  Should be pinned at 0.4481.
  * direction efficiency -- 2*P(correct sign) - 1, where the direction call per draw is
                            sign( U(tau*) x sign(Den) ).  1.0 = always right, 0.0 = a coin flip.
  * n_draws for 5 sigma  -- 25 / efficiency^2, the speckle draws needed to call A->B at 5 sigma.
  * r (theory)           -- tr(Gi J Gj S) / sqrt(E[K^2] tr(Gi S Gj S)), and the predicted
                            efficiency (2/pi) arcsin(r).

Writes curve.json.
"""
import json
import numpy as np
import verify_estimator as V

V.N_STEPS = 50_000
V.N_PH = 80
LEAKS = [0.0, 0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 0.95]
N_TALLY = 3          # independent photon-tally realisations per leakage level
N_PSI = 50           # speckle draws per tally

Jm = np.array([[0.0, 1.0], [-1.0, 0.0]])
Sm = V.SIGMA_R**2 * np.array([[1.0, V.kappa], [V.kappa, 1.0]])


def r_theory(det_i, det_j):
    Gi, Gj = V.G(det_i), V.G(det_j)
    adjGj = np.array([[Gj[1, 1], -Gj[0, 1]], [-Gj[1, 0], Gj[0, 0]]])
    EK2 = np.trace(Gi @ adjGj)
    Lam = np.trace(Gi @ Jm @ Gj @ Sm)
    return float(Lam / np.sqrt(EK2 * np.trace(Gi @ Sm @ Gj @ Sm)))


out = []
for leak in LEAKS:
    us, calls, rs = [], [], []
    for t in range(N_TALLY):
        rng = np.random.default_rng(500 + t)
        det_i, det_j = V.photon_sets(rng, leak=leak)
        rs.append(r_theory(det_i, det_j))
        x_a, x_b = V.coupled_regions(rng, V.N_STEPS, V.ALPHA, V.SIGMA_R)
        for d in range(N_PSI):
            pr = np.random.default_rng(700_000 + 1000 * t + d)
            Ii = V.intensity(det_i, pr.uniform(0, 2 * np.pi, V.N_PH), x_a, x_b)
            Ij = V.intensity(det_j, pr.uniform(0, 2 * np.pi, V.N_PH), x_a, x_b)
            L = V.LAG
            num = V.xcorr(Ii, Ij, L) - V.xcorr(Ij, Ii, L)
            den = 2 * V.xcorr(Ii, Ij, 0)
            gram = V.xcorr(Ii, Ii, 0) * V.xcorr(Ij, Ij, 0) - 0.25 * den**2
            if gram <= 0:
                continue
            u = num / np.sqrt(gram)
            us.append(abs(u))
            calls.append(1 if u * np.sign(den) > 0 else 0)   # +1 => reads the arrow as A->B
    calls = np.array(calls, float)
    us = np.array(us, float)
    p = calls.mean()
    eff = 2 * p - 1
    r = float(np.mean(rs))
    eff_th = 2 / np.pi * np.arcsin(np.clip(r, -1, 1))
    rec = dict(leak=leak, n=len(calls),
               u_mean=float(us.mean()), u_sem=float(us.std() / np.sqrt(len(us))),
               u_sd=float(us.std()),
               p=float(p), p_sem=float(np.sqrt(p * (1 - p) / len(calls))),
               eff=float(eff), eff_th=float(eff_th), r=r,
               n5=float(25.0 / eff**2) if eff > 0.02 else float("inf"))
    out.append(rec)
    print(f"leak {leak:5.2f}  n={rec['n']:4d} | |U| {rec['u_mean']:.5f}+-{rec['u_sem']:.5f} "
          f"(pred {V.U_pred:.5f}) | P {p:.3f}+-{rec['p_sem']:.3f}  eff {eff:+.3f} "
          f"(theory {eff_th:+.3f}, r={r:+.3f}) | draws for 5sig: {rec['n5']:.0f}", flush=True)

json.dump(dict(u_pred=V.U_pred, a_true=V.A_true, rows=out), open("curve.json", "w"), indent=1)
print("\nwrote curve.json")
