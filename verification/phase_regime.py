"""Where does the testbed sit in accumulated phase, and where does a real DCS instrument sit?

Sec 5 of the write-up lists "linear phase" and (implicitly, via the frozen host) "stationary
carrier" as two separate caveats. They are not independent. Both are conditions on ACCUMULATED
PHASE, differing only in whose phase and over what time:

    linear order     the REGIONS' phase over the lag tau*     << 1 rad   (exactness of U)
    frozen carrier   the HOST's phase over the whole trace T  << 1 rad   (R stays constant)

A speckle field decorrelates precisely when accumulated phase reaches ~1 rad, which is also where
the linear expansion fails. So there is no operating point with a frozen carrier AND a nonlinear
phase, and none with a decorrelating carrier AND a valid linear expansion. They bite together.

CONVENTIONS, taken from the write-up's 2.1 so this is comparable with everything else here:
    beta = sqrt(2/3) k0 sqrt(Y)          phase per unit displacement
    phi(tau)^2 = (2/3) k0^2 Y <dr^2(tau)>
    g1(tau) = exp(-phi(tau)^2 / 2)
`regime()` prints phi from the region's TOTAL rms displacement sigma_r, not from the displacement
over a lag, so the lag-tau* phase is smaller by sqrt(<dr^2(tau*)>)/sigma_r -- corrected below.
"""
import numpy as np

K0 = 2 * np.pi * 1.4 / (785e-6)          # 1/mm, the testbed's wavelength and index
SIGMA_R, TAU_C, TAU_0 = 2e-7, 1e-3, 3e-4  # mm, s, s

# --- 1. where the testbed sits ---------------------------------------------
# OU: <dr^2(tau)> = 2 sigma^2 (1 - exp(-tau/tau_c)).
msd_ratio = np.sqrt(2 * (1 - np.exp(-TAU_0 / TAU_C)))     # sqrt(<dr^2(tau*)>) / sigma_r
print(f"OU lag correction at tau* : sqrt(<dr^2>)/sigma_r = {msd_ratio:.3f}\n")

MEASURED = {"optical sweep, mu_s=0.05": 5.72e-4, "optical sweep, mu_s=2": 5.17e-3,
            "optical sweep, mu_s=10": 9.23e-3, "optical sweep, mu_s=20 (deepest)": 1.25e-2}
print(f"{'configuration':<34} {'phi(sigma_r)':>13} {'phi(tau*)':>11} {'1 - g1(tau*)':>14}")
for k, phi_sig in MEASURED.items():
    phi = phi_sig * msd_ratio
    print(f"{k:<34} {phi_sig:13.2e} {phi:11.2e} {1-np.exp(-phi**2/2):14.2e}")

# --- 2. where a real DCS measurement sits ----------------------------------
# Brownian scatterers: <dr^2(tau)> = 6 D tau, so phi^2 = 4 k0^2 Y D tau.
# alpha*D_B ~ 1e-8 cm^2/s = 1e-6 mm^2/s is the standard adult-head figure.
D_B = 1e-6                                  # mm^2/s
Y_DEEP = 141.4                              # total momentum transfer at rho = 25 mm, MEASURED
print()
print(f"Real DCS, adult head: alpha*D_B = {D_B:.0e} mm^2/s, total Y = {Y_DEEP:.0f} at rho = 25 mm")
print(f"{'lag tau':>12} {'phi (rad)':>11} {'g1':>9}")
for tau in (1e-6, 5e-6, 2e-5, 1e-4, 3e-4):
    phi = np.sqrt(4 * K0**2 * Y_DEEP * D_B * tau)
    print(f"{tau*1e6:9.0f} us {phi:11.3f} {np.exp(-phi**2/2):9.4f}")

tau_half = (2 * np.log(2)) / (4 * K0**2 * Y_DEEP * D_B)
print(f"\ng1 = 0.5 at tau = {tau_half*1e6:.1f} us, phi = {np.sqrt(2*np.log(2)):.3f} rad")
print("   -- which is the decorrelation time DCS actually reports at rho = 25 mm on adult head.")

deep_phi = 1.25e-2 * msd_ratio
print()
print(f"THE GAP. Testbed deepest point: phi(tau*) = {deep_phi:.2e} rad.")
print(f"Real instrument at its own operating lag: phi = {np.sqrt(2*np.log(2)):.3f} rad.")
print(f"Factor {np.sqrt(2*np.log(2))/deep_phi:.0f} in phase; {(np.sqrt(2*np.log(2))/deep_phi)**2:.0e} "
      f"in the neglected quadratic term.")
print(f"The write-up already records that at phi = 0.63 rad the estimator loses 36% of its")
print("amplitude. A real instrument does not visit 0.63 rad on the way to its operating point --")
print("it LIVES past it, because phi ~ 1 rad IS the decorrelation that constitutes its signal.")

# --- 3. which route does that operating point fall inside? ------------------
# Sec 7 measured the single-detector ordinal-EPR route across four decades of phi
# (`single_detector.json`): z = -0.36, 1.24, 3.48, 3.99 at phi = 0.0063, 0.063, 0.634, 3.17.
# So its window is roughly phi in [0.5, 5] rad -- it needs the SECOND-order term, which needs
# phi ~ 1, and it needs the detector to see BOTH regions (leakage mandatory, not harmful).
print()
print("WHICH ROUTE OWNS THE INSTRUMENT'S OPERATING POINT?")
phi_op = np.sqrt(2 * np.log(2))
print(f"  DCS at rho = 25 mm operates at phi = {phi_op:.2f} rad (g1 = 0.5, tau = 19.5 us).")
print(f"  two-detector Gram route  needs phi << 1     -> {phi_op:.2f} is {phi_op/9.0e-3:.0f}x OUTSIDE")
print(f"  single-detector EPR route works 0.5 - 5 rad -> {phi_op:.2f} is INSIDE")
print()
print("  These are not independent facts. Speckle decorrelates at phi ~ 1 rad, which is exactly")
print("  where the linear expansion dies AND where the quadratic term the EPR route needs is born.")
print("  The write-up's Sec 7 already calls the two routes 'complementary in regime'. What this")
print("  adds is WHICH regime a living instrument occupies -- and it is the other one.")
print()
print("  CAVEAT, and it matters: `single_detector.py` prescribes R rather than deriving it from")
print("  transport, so the EPR route has NOT been shown to survive real diffuse transport the way")
print("  |U| has. It is the better-placed route, not the demonstrated one.")
