"""HOW different do the two regions have to be?

direction_test.py showed 4x in tau_c recovers the arrow (91%) and 1x does not (50%). 4x was
picked arbitrarily. This sweeps the ratio to find where it actually breaks, which is the number
that decides whether the requirement is satisfiable in real tissue.

The governing quantity is the conditioning of

    C_ii(tau) = A_iA^2 C_AA(tau) + A_iB^2 C_BB(tau) + 2 A_iA A_iB h(tau)

as a linear system in the three unknowns. cond(M) is measurable in closed form from the medium
parameters ALONE -- no photons, no speckle -- so it is a design rule, not a measurement.

Note what the coupling does. With x_B = alpha (sB/sA) x_A(t - tau_0) + sqrt(1-alpha^2) xi,
    C_BB(tau) = alpha^2 sB^2 e_A(tau) + (1 - alpha^2) sB^2 e_B(tau)
so only the (1 - alpha^2) fraction of region B's variance carries the distinguishing shape. At
alpha = 0.8 that is 36%. Strong coupling and easy direction recovery pull against each other.
"""
import json
import numpy as np
import verify_estimator as V
import direction_test as D

RATIOS = [1.0, 1.1, 1.25, 1.5, 2.0, 3.0, 4.0, 8.0]
N_DRAWS = 40
TAU_A = 1e-3
LEAK = 0.20

D.N_DRAWS = N_DRAWS
D.N_STEPS = 100_000
D.N_PH = 100

print("cond(M) is a property of the MEDIUM alone -- computable before any photon is launched.\n")
print(f"{'tau_cB/tau_cA':>13} {'cond(M)':>10} {'sign correct':>14} {'frac':>7} "
      f"{'D_hat/D_true':>13} {'spread':>9}")
print("-" * 74)
out = []
for r in RATIOS:
    res = D.run(f"ratio {r}", V.SIGMA_R, V.SIGMA_R, TAU_A, TAU_A * r, LEAK,
                n_draws=N_DRAWS, seed=11)
    res["ratio"] = r
    out.append(res)

print("\nsummary")
print(f"{'ratio':>7} {'cond(M)':>11} {'frac correct':>13}")
for res in out:
    print(f"{res['ratio']:>7.2f} {res['cond']:>11.3g} {res['frac']*100:>12.1f}%")
json.dump(out, open("tau_threshold.json", "w"), indent=1)
print("\nwrote tau_threshold.json")
