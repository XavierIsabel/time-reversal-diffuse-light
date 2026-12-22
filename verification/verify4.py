"""TEST F -- the claim that decides the sweep (derivation §6.4).

Increasing optical depth makes each detector's banana sample both regions more equally, i.e. it
raises the leakage Y_other/Y_own towards 1.  Prediction: |U| stays pinned at 0.4481 all the way,
while E[K^2] -- the detector pair's region-discriminability -- collapses and the per-draw scatter
blows up.  Transport dilutes the CONDITIONING, not the asymmetry.

The current normalisation N/Den is shown alongside on the same draws, for contrast.
"""
import numpy as np
import verify_estimator as V

V.N_STEPS = 200_000
Jm = np.array([[0.0, 1.0], [-1.0, 0.0]])
Sm = V.SIGMA_R**2 * np.array([[1.0, V.kappa], [V.kappa, 1.0]])

print(f"predicted |U| = {V.U_pred:.6f}   (A_true = {V.A_true:.6f})\n")
print(f"{'leak':>6} {'E[K^2]':>11} {'r':>7} | {'|U| mean':>10} {'sd/mean':>9} {'bias':>9} | "
      f"{'Rold med':>10} {'Rold sd':>9} {'pos/n':>7}")
print("-" * 100)

orig = V.photon_sets
for leak in (0.0, 0.05, 0.20, 0.40, 0.70, 0.90, 0.98):
    V.photon_sets = lambda rng, _l=leak: orig(rng, leak=_l)
    det_i, det_j, _, rows = V.run(seed=1, n_draws=24)
    Gi, Gj = V.G(det_i), V.G(det_j)
    adjGj = np.array([[Gj[1, 1], -Gj[0, 1]], [-Gj[1, 0], Gj[0, 0]]])
    EK2 = np.trace(Gi @ adjGj)
    Lam = np.trace(Gi @ Jm @ Gj @ Sm)
    r = Lam / np.sqrt(EK2 * np.trace(Gi @ Sm @ Gj @ Sm))

    u = np.abs([x["U"] for x in rows])
    ro = np.array([x["Rold"] for x in rows], float)
    print(f"{leak:6.2f} {EK2:11.3e} {r:+7.3f} | {u.mean():10.6f} {u.std()/u.mean()*100:8.3f}% "
          f"{(u.mean()/V.U_pred-1)*100:+8.3f}% | {np.nanmedian(ro):+10.4f} {np.nanstd(ro):9.4f} "
          f"{int((ro>0).sum()):>4}/{len(ro)}")
V.photon_sets = orig

print()
print("leak = 0.0  is perfect isolation (the ballistic anchor).  leak -> 1 is the fully")
print("A/B-symmetric detector pair, where K -> 0 and no estimator can work -- correctly, since")
print("the two detectors have become physically unable to tell the regions apart.")
