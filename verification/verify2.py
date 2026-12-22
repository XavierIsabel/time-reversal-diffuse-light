"""Follow-up checks: finite-trace bias, linearity regime, null, and the A<->B mirror symmetry."""
import numpy as np
import verify_estimator as V

U_pred = V.U_pred


def summarise(tag, rows, pred=U_pred):
    u = np.array([r["U"] for r in rows], float)
    au = np.abs(u)
    print(f"  {tag:<40s} |U| = {au.mean():.6f} +- {au.std()/np.sqrt(len(au)):.6f} "
          f"(sd {au.std():.4f})   bias {(au.mean()/pred - 1)*100:+7.3f}%   sign {int((u>0).sum())}/{len(u)}")
    return au


print("=" * 108)
print("TEST A -- is the -1.9% a finite-trace estimation bias?  (gram = C_ii C_jj - Den^2/4 is a")
print("          difference of noisy positive quantities, so it is biased UP and |U| biased DOWN)")
print("=" * 108)
for n in (50_000, 100_000, 400_000):
    V.N_STEPS = n
    _, _, _, rows = V.run(seed=0, n_draws=16)
    summarise(f"n_steps = {n:>7d}", rows)

print()
print("=" * 108)
print("TEST B -- linearity.  Sec 8.1 says |U| is invariant in sigma_r while phi_rms << 1,")
print("          and acquires an O(phi^2) bias beyond it.  phi_rms = sqrt(Y) k0 sqrt(2/3) sigma_r")
print("=" * 108)
V.N_STEPS = 100_000
for mult in (0.1, 1.0, 10.0, 100.0):
    phi = np.sqrt(12.0) * V.K0 * np.sqrt(2 / 3) * V.SIGMA_R * mult
    _, _, _, rows = V.run(sigma=V.SIGMA_R * mult, seed=0, n_draws=16)
    summarise(f"sigma_r x {mult:<6g}  (phi_rms = {phi:8.2e} rad)", rows)

print()
print("=" * 108)
print("TEST C -- null.  alpha = 0 => D(tau) = 0 identically => N(tau) = 0 (Sec 5, exact).")
print("=" * 108)
V.N_STEPS = 100_000
_, _, _, rows_t = V.run(alpha=0.8, seed=0, n_draws=16)
_, _, _, rows_n = V.run(alpha=0.0, seed=0, n_draws=16)
nt = np.abs([r["N"] for r in rows_t]).mean()
nn = np.abs([r["N"] for r in rows_n]).mean()
print(f"  mean |N|  test (alpha=0.8) = {nt:.4e}")
print(f"  mean |N|  null (alpha=0.0) = {nn:.4e}     ratio null/test = {nn/nt:.2e}")

print()
print("=" * 108)
print("TEST D -- the A<->B mirror of Sec 7.1.  Swap each detector's Y_A and Y_B columns, keeping")
print("          the SAME carrier draws, weights and displacement trace.  Prediction: every")
print("          time-symmetric observable is invariant; N(tau) flips sign.")
print("=" * 108)
V.N_STEPS = 100_000
_, _, _, plain = V.run(seed=0, n_draws=6, swap=False)
_, _, _, mirr = V.run(seed=0, n_draws=6, swap=True)
print(f"  {'draw':>5} {'gram plain':>14} {'gram mirror':>14} {'rel diff':>10} | "
      f"{'N plain':>13} {'N mirror':>13} {'ratio':>8}")
for d, (a, b) in enumerate(zip(plain, mirr)):
    rel = abs(b["gram"] / a["gram"] - 1)
    print(f"  {d:>5} {a['gram']:14.6e} {b['gram']:14.6e} {rel:10.2e} | "
          f"{a['N']:+13.5e} {b['N']:+13.5e} {b['N']/a['N']:+8.4f}")
print("\n  (gram is built only from C_ii(0), C_jj(0), C_ij(0)+C_ji(0) -- all time-symmetric.)")
print("  Invariant gram + exactly reversed N  ==>  intensity cannot distinguish the two hypotheses,")
print("  which is the obstruction: |U| is measurable, sign(U) is not.")
