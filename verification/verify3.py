"""TEST E -- the decisive one.

If U is an exact per-realisation identity, |U| should track the REALISED trace's own
D(tau) = C_AB(tau) - C_BA(tau), measured directly from x_A(t), x_B(t), NOT the ensemble D(tau).
The ensemble value is what a finite trace only approaches.
"""
import numpy as np
import verify_estimator as V

print(f"{'n_steps':>9} {'|U| mean':>12} {'sd/mean':>9} | {'D_ens':>12} {'D_real':>12} | "
      f"{'|U| vs ens':>11} {'|U| vs REALISED':>16}")
print("-" * 104)
for n in (50_000, 100_000, 400_000):
    V.N_STEPS = n
    det_i, det_j, (xa, xb), rows = V.run(seed=0, n_draws=16)
    au = np.abs([r["U"] for r in rows])

    # D(tau) of the actual realised trace, same estimator as the intensity correlations
    dA, dB = xa - xa.mean(), xb - xb.mean()
    L = V.LAG
    c_ab = float(np.mean(dA[:-L] * dB[L:]))       # <x_A(t) x_B(t+tau)>
    c_ba = float(np.mean(dB[:-L] * dA[L:]))       # <x_B(t) x_A(t+tau)>
    D_real = c_ab - c_ba
    U_real = abs(D_real) / np.sqrt(V.det_S)

    print(f"{n:>9d} {au.mean():12.6f} {au.std()/au.mean()*100:8.3f}% | "
          f"{V.D_tau:12.5e} {D_real:12.5e} | "
          f"{(au.mean()/V.U_pred-1)*100:+10.3f}% {(au.mean()/U_real-1)*100:+15.4f}%")

print()
print("If the last column is ~0 while the second-to-last is not, U is recovering the realised")
print("trace exactly and the offset is the trace's own finite-length sampling of the medium.")
