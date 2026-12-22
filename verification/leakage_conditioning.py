"""Does LEAKAGE set the estimator's scatter, or does something correlated with it?

The rho sweep showed sd over carrier draws collapsing 0.0373 -> 0.0653 -> 0.00129 as leakage fell
0.296 -> 0.059 -> 0.003. Tempting, and exactly the kind of read this project has been burned by
before: the 2026-08-14 "|U| excess" was four single-realisation points that turned out to be
nothing. In the rho sweep, rho, photon count, overburden, event count and leakage ALL move
together, so it cannot separate them.

The control holds rho, depth, optics, photon count and step budget fixed and slides the two
regions along x (`--offset-scale`), which changes leakage and nothing else.

MECHANISM UNDER TEST. `U = M-(tau)/sqrt(Gram)` with `M- = D(tau) K` and `Gram = det(S) K^2`, so K
cancels exactly -- in the noiseless limit. With a finite trace both numerator and denominator
carry additive noise, so the ratio's scatter grows as |K| shrinks. Writing the response vectors as
`R_i = R_iA (1, l_i)` and `R_j = R_jB (l_j, 1)` with `l` the leakage ratios,

    K = R_i x R_j = R_iA R_jB (1 - l_i l_j)

so leakage suppresses K directly, AND -- the part that matters more -- it makes the two vectors
approach collinearity, turning near-degeneracy from an accident (one factor near zero) into a
continuum (the angle between them near zero).

PREDICTION: sd rises monotonically with leakage at fixed everything else. If it does not, the rho
sweep's apparent trend is something else and must not be written up as conditioning.

Run: python leakage_conditioning.py /path/to/leak_*.json
"""
import json, sys, glob

paths = sys.argv[1:] or sorted(glob.glob("data/leak_*.json"))
rows = []
for p in paths:
    for r in json.load(open(p)):
        if not r.get("empty"):
            r["_file"] = p.split("/")[-1]
            rows.append(r)
rows.sort(key=lambda r: r["leakage"])

print(f"{'file':>14} {'rho':>5} {'leak':>7} {'n_i':>5} {'n_j':>5} {'|U|':>9} {'vs exact':>9} "
      f"{'sd':>9} {'sd/|U|':>8}")
for r in rows:
    print(f"{r['_file']:>14} {r['rho']:5.1f} {r['leakage']:7.4f} {r['n_i']:5d} {r['n_j']:5d} "
          f"{r['u_test']:9.5f} {r['vs_exact_pct']:+8.2f}% {r['sd']:9.5f} "
          f"{r['sd']/max(r['u_test'],1e-9):8.4f}")

if len(rows) >= 3:
    lk = [r["leakage"] for r in rows]
    sd = [r["sd"] for r in rows]
    mono = all(sd[i] <= sd[i + 1] for i in range(len(sd) - 1))
    print()
    print(f"sd monotone increasing in leakage: {mono}")
    print(f"leakage range {min(lk):.4f} -> {max(lk):.4f}   sd range {min(sd):.5f} -> {max(sd):.5f}"
          f"   ({max(sd)/max(min(sd),1e-12):.0f}x)")
    print()
    if mono:
        print("READ: consistent with leakage setting the conditioning. Note this is a rank check on")
        print("      a handful of points, not a fit -- state it as 'sd tracks leakage', not as a law.")
    else:
        print("READ: NOT monotone. The rho sweep's apparent trend is not leakage alone. Do not")
        print("      write the conditioning claim; find the confound first.")
