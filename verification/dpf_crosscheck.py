"""Is the deep testbed's scattering-event count physically right, and was 10^4 ever the target?

The manuscript's framing question asks whether the asymmetry survives "~10^4 scattering events".
That number was never derived. This checks it against tabulated tissue optics rather than against
the simulation, so the simulation is the thing being tested.

  mean pathlength in reflectance   <L> = DPF * rho          DPF ~ 6 for adult head at ~780 nm
  scattering events                N   = <L> * mu_s         mu_s = mu_s'/(1-g) = 1/0.1 = 10 /mm

Both routes are independent: DPF is measured by time-resolved spectroscopy in vivo, the simulated
count comes from summing the per-medium momentum transfer, N = sum(Y)/(1-g).
"""
DPF, MU_S = 6.0, 10.0
MEASURED = {5: 282, 10: 615, 15: 881, 20: 1183, 25: 1414}   # irreversibility_deep --pilot

print(f"{'rho (mm)':>9} {'<L> (mm)':>9} {'N predicted':>12} {'N simulated':>12} {'diff':>7}")
for rho, sim in MEASURED.items():
    L = DPF * rho
    pred = L * MU_S
    print(f"{rho:9d} {L:9.1f} {pred:12.0f} {sim:12d} {(sim/pred-1)*100:+6.1f}%")
print()
print("CONCLUSION. The two routes agree to within 6% at every separation, which validates the")
print("transport independently of the estimator. And it settles the framing figure: a REFLECTANCE")
print("DCS measurement at a clinical rho of 20-30 mm involves ~1.2-1.5e3 scattering events, not")
print("1e4. The '~10^4' in the framing question overstates it by about 7x. The deep run")
print("reaches the real number; the shallow optical sweep (446-720) did not, because its rho was")
print("2.5 mm.")
