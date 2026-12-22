"""Is `ordinal_epr` the thing it claims to be?

The whole result is a DIFFERENCE of this estimator against its own null, so a bug in it would be
invisible in every table. Four checks, none of which reuse its code:

  1. a second implementation, written differently (scipy rankdata + a factorial-base permutation
     index, dict counting, KL assembled term by term) must agree to machine precision.
  2. the symmetrised KL is even under time reversal, so EPR(x) == EPR(x[::-1]) identically.
  3. an OU trace -- stationary scalar Gaussian, hence EXACTLY reversible -- must give the same
     value as its own reversal, i.e. the estimator's positive finite-data bias and nothing else.
  4. an explicitly irreversible scalar series (a sawtooth: slow rise, fast fall) must give a LARGE
     value. Without this, checks 1-3 are also passed by a function that returns a constant.
"""
import numpy as np
from scipy.stats import rankdata

from single_detector import ordinal_epr, M_EMB, TAU_EMB


def ordinal_epr_v2(x, m=M_EMB, tau=TAU_EMB):
    """Independent implementation. Ranks via scipy, patterns keyed by tuple, KL by hand."""
    def counts(s):
        n = len(s) - (m - 1) * tau
        emb = np.stack([s[i * tau:i * tau + n] for i in range(m)], axis=1)
        r = rankdata(emb, axis=1, method="ordinal").astype(int)      # 1..m per row
        d = {}
        for row in map(tuple, r):
            d[row] = d.get(row, 0) + 1
        return d
    cf, cb = counts(np.asarray(x, float)), counts(np.asarray(x, float)[::-1])
    nf, nb = sum(cf.values()), sum(cb.values())
    tot = 0.0
    eps = 1e-12
    for k in set(cf) | set(cb):
        pf, pb = cf.get(k, 0) / nf, cb.get(k, 0) / nb
        tot += pf * np.log((pf + eps) / (pb + eps)) + pb * np.log((pb + eps) / (pf + eps))
    return float(tot)


def ou(rng, n, tau_steps=10.0):
    a = np.exp(-1.0 / tau_steps)
    e = rng.normal(0, np.sqrt(1 - a * a), n)
    x = np.empty(n); acc = rng.normal()
    for k in range(n):
        acc = a * acc + e[k]
        x[k] = acc
    return x


if __name__ == "__main__":
    rng = np.random.default_rng(4242)
    print(f"{'series':<34} {'ordinal_epr':>13} {'v2 (fresh impl)':>17} {'|diff|':>10}")
    worst = 0.0
    cases = [("white noise, 100k", rng.normal(size=100_000)),
             ("OU tau=10 steps, 100k", ou(rng, 100_000)),
             ("OU tau=10 steps, 20k", ou(rng, 20_000)),
             ("lognormal speckle-like, 100k", rng.lognormal(0, 1.0, 100_000)),
             ("sawtooth + noise, 100k",
              (np.arange(100_000) % 37) / 37.0 + rng.normal(0, 0.05, 100_000))]
    for name, s in cases:
        a, b = ordinal_epr(s), ordinal_epr_v2(s)
        worst = max(worst, abs(a - b))
        print(f"{name:<34} {a:>13.8f} {b:>17.8f} {abs(a-b):>10.2e}")
    print(f"\n1. two implementations agree to {worst:.1e}"
          f"   {'PASS' if worst < 1e-9 else 'FAIL'}")

    s = ou(rng, 100_000)
    f, r = ordinal_epr(s), ordinal_epr(s[::-1])
    print(f"2. EPR(x) - EPR(x reversed) = {f-r:+.2e}   {'PASS' if abs(f-r) < 1e-12 else 'FAIL'}")

    vals = [ordinal_epr(ou(np.random.default_rng(1000 + i), 100_000)) for i in range(12)]
    v = np.array(vals)
    print(f"3. OU (exactly reversible), 12 traces: mean {v.mean():.5f} +- "
          f"{v.std(ddof=1)/np.sqrt(len(v)):.5f}   -- this is the finite-data floor the null "
          f"subtracts")
    saw = ordinal_epr((np.arange(100_000) % 37) / 37.0 + rng.normal(0, 0.05, 100_000))
    print(f"4. sawtooth (grossly irreversible): {saw:.5f}  = {saw/v.mean():.0f}x the OU floor   "
          f"{'PASS' if saw > 50 * v.mean() else 'FAIL'}")

    # 5. the high-pass used by the mitigation must commute with time reversal, or it could
    #    fabricate an arrow out of a reversible trace.
    from epr_real_transport import highpass
    x = ou(np.random.default_rng(9), 50_000)
    worst_c = max(np.max(np.abs(highpass(x, w)[::-1] - highpass(x[::-1], w)))
                  for w in (3, 11, 51, 201))
    print(f"5. highpass commutes with time reversal to {worst_c:.1e}   "
          f"{'PASS' if worst_c < 1e-12 else 'FAIL'}")
    ous = [highpass(ou(np.random.default_rng(2000 + i), 100_000), 51) for i in range(12)]
    fs = np.array([ordinal_epr(y) for y in ous])
    bs = np.array([ordinal_epr(y[::-1]) for y in ous])
    print(f"   high-passed OU: EPR {fs.mean():.5f}, forward-vs-reversed identical "
          f"{np.allclose(fs, bs)}  (the filter raises the floor, which is why the null is "
          f"recomputed under it)")
