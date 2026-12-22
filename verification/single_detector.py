"""Can ONE detector see the arrow of time?

Dmochowski & Wolpert (bioRxiv 2026-04-26) estimate entropy production from a single scalar
fibre-photometry trace, using ordinal-pattern analysis: delay-embed, map each vector to the rank
ordering of its components, take the symmetrised KL divergence between the forward and
time-reversed pattern distributions. This asks whether the same thing works on one speckle trace.

THE THEOREM THAT SAYS IT SHOULD FAIL IN THE LINEAR REGIME. A stationary SCALAR GAUSSIAN process
is time-reversible -- exactly, not approximately: its finite-dimensional laws depend only on time
differences. At linear order dI_i(t) = sum_r R_{i,r} x_r(t) is a linear combination of jointly
Gaussian processes, hence scalar Gaussian, hence reversible. So EPR must vanish IDENTICALLY as
sigma_r -> 0, and no estimator of any order can rescue it.

Instantaneous nonlinearity does not help either: if {x(t)} and {x(-t)} have the same law then so
do {f(x(t))} and {f(x(-t))}. So a detector watching ONE region can never work, however nonlinear.

THE ONE DOOR. |E|^2 is a nonlinear function of a VECTOR process that is itself irreversible. So
the detector must see BOTH regions -- which means LEAKAGE, the very thing that hurts the
two-detector Gram estimator, is REQUIRED here. This script uses a deliberately balanced detector.

PREDICTIONS, in order of how badly they would falsify the picture:
  1. EPR(test) - EPR(null) -> 0 as sigma_r -> 0.       [the theorem]
  2. it becomes non-zero once phi_rms ~ 1 rad.          [the nonlinear door opens]
  3. it stays ~0 at all sigma_r for a detector that sees only ONE region.   [the control]
A flat-in-sigma_r signal would mean we are measuring an artefact, not physics.
"""
import json
import numpy as np
import verify_estimator as V

N_STEPS = 100_000
N_PH = 80
N_DRAWS = 8
M_EMB, TAU_EMB = 4, 2          # ordinal embedding dimension and delay
SIGMAS = [2e-7, 2e-6, 2e-5, 1e-4, 5e-4, 2e-3]


def ordinal_epr(x, m=M_EMB, tau=TAU_EMB):
    """Symmetrised KL divergence between forward and time-reversed ordinal-pattern distributions.

    Positive by construction on finite data even for a reversible process, so this is only ever
    read as a DIFFERENCE against a matched null of the same length.
    """
    def dist(s):
        n = len(s) - (m - 1) * tau
        emb = np.stack([s[i * tau:i * tau + n] for i in range(m)], axis=1)
        # rank ordering -> a unique integer code per pattern
        order = np.argsort(emb, axis=1, kind="stable")
        w = np.array([m ** k for k in range(m)])
        code = (order * w).sum(axis=1)
        _, counts = np.unique(code, return_counts=True)
        p = counts / counts.sum()
        full = np.zeros(m ** m)
        full[:len(p)] = 0
        return p, code
    _, cf = dist(x)
    _, cb = dist(x[::-1])
    keys = np.union1d(cf, cb)
    pf = np.array([(cf == k).sum() for k in keys], float)
    pb = np.array([(cb == k).sum() for k in keys], float)
    pf /= pf.sum(); pb /= pb.sum()
    eps = 1e-12
    return float(np.sum(pf * np.log((pf + eps) / (pb + eps)))
                 + np.sum(pb * np.log((pb + eps) / (pf + eps))))


def one_detector(rng, y_own=12.0, leak=1.0, spread=0.55):
    """A single detector. leak=1.0 means it responds to BOTH regions equally -- the case the
    two-detector estimator hates and this one needs."""
    w = rng.lognormal(0.0, 0.7, N_PH)
    y_a = y_own * np.exp(rng.normal(0, spread, N_PH))
    y_b = y_own * leak * np.exp(rng.normal(0, spread, N_PH))
    return w, y_a, y_b


def run(sigma, leak, n_draws=N_DRAWS, seed=17):
    rng = np.random.default_rng(seed)
    det = one_detector(rng, leak=leak)
    out = {"test": [], "null": []}
    for arm, alpha in (("test", V.ALPHA), ("null", 0.0)):
        r2 = np.random.default_rng(seed + 1)
        x_a, x_b = V.coupled_regions(r2, N_STEPS, alpha, sigma)
        for d in range(n_draws):
            pr = np.random.default_rng(900_000 + d)
            I = V.intensity(det, pr.uniform(0, 2 * np.pi, N_PH), x_a, x_b)
            out[arm].append(ordinal_epr(np.asarray(I, float)))
    t, n = np.array(out["test"]), np.array(out["null"])
    d = t.mean() - n.mean()
    se = np.hypot(t.std(ddof=1), n.std(ddof=1)) / np.sqrt(n_draws)
    phi = np.sqrt(12.0) * V.K0 * np.sqrt(2 / 3) * sigma
    return dict(sigma=sigma, leak=leak, phi=phi, test=t.mean(), null=n.mean(),
                diff=d, se=se, z=d / se if se > 0 else np.nan)


if __name__ == "__main__":
    print("ordinal-pattern EPR on ONE speckle intensity trace, m=%d delay=%d, %d steps, %d draws\n"
          % (M_EMB, TAU_EMB, N_STEPS, N_DRAWS))
    rows = []
    for leak, tag in ((1.0, "BALANCED detector (sees both regions)"),
                      (0.0, "ISOLATED control (sees region A only)")):
        print(f"--- {tag} ---")
        print(f"{'sigma_r':>10} {'phi_rms(rad)':>13} {'EPR test':>10} {'EPR null':>10} "
              f"{'difference':>12} {'+-':>9} {'z':>7}")
        for s in SIGMAS:
            r = run(s, leak)
            rows.append(r)
            print(f"{r['sigma']:>10.1e} {r['phi']:>13.3f} {r['test']:>10.5f} {r['null']:>10.5f} "
                  f"{r['diff']:>+12.5f} {r['se']:>9.5f} {r['z']:>7.1f}", flush=True)
        print()
    json.dump(rows, open("single_detector.json", "w"), indent=1)
    print("READ")
    print("  balanced detector: difference must be ~0 at small phi (the scalar-Gaussian theorem)")
    print("     and rise once phi ~ 1 rad (the nonlinear door).")
    print("  isolated control:  difference must be ~0 at EVERY phi -- one region can never work,")
    print("     because an instantaneous function of a reversible process is reversible.")
