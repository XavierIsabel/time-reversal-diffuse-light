"""Ordinal-EPR on ONE speckle trace, on REAL transport, with a LIVE carrier.

`single_detector.py` prescribed the detector -- photon weights and per-region momentum transfers
drawn from lognormals. This replaces that with `w_p`, `Y_{A,p}`, `Y_{B,p}`, `Y_{H,p}` from a
jtissue Monte Carlo run (`examples/irreversibility_epr_transport.py`) and then does the thing that
run cannot: lets the speckle carrier decorrelate, which is what `OVERBURDEN.md` section 2 showed
destroys the two-detector Gram estimator.

The measurement chain is unchanged and NOT linearised:

    E(t) = sum_p sqrt(w_p) exp( i[ psi_p + dpsi_p(t) + sum_r beta_{r,p} x_r(t) ] )
    beta_{r,p} = sqrt(2/3) k0 sqrt(Y_{r,p}),          I(t) = |E(t)|^2

`dpsi_p(t)` is the new term: the host's Brownian scatterers, which are independent per photon and
so add no component to the response vector -- they make the frozen speckle phase drift.

THREE NON-NEGOTIABLES, ENFORCED HERE
  1. every condition carries a matched alpha = 0 null of the SAME length. `ordinal_epr` is
     positive by construction on finite data.
  2. the signed difference and its standard error are reported, never a magnitude.
  3. the error bar averages over INDEPENDENT DISPLACEMENT TRACES. `single_detector.run()` drew one
     trace per arm and varied only the speckle phase, which is the trap OVERBURDEN.md records
     being sprung on 2026-08-14. Test and null are PAIRED within a draw -- same underlying noise
     (`a`, `xi`), same speckle phases, same carrier realisation, only alpha differs -- so the
     difference is taken inside a draw and the error bar is its trace-to-trace scatter.

TWO CARRIER MODELS, and the second is a fresh implementation of the first's physics.

  ar1   section 2's own machinery, lifted: dpsi_p(t) is a stationary OU process, the SAME
        amplitude for every photon, correlation time chosen so the FIELD decorrelates as
        exp(-tau/tau_H). Comparable to section 2 point for point.

  dws   photon-by-photon, which OVERBURDEN.md lists as a limit of section 2 ("carrier
        decorrelation is modelled as an AR(1) vector process, not photon-by-photon").
        dpsi_p(t) = sqrt(2/3) k0 sqrt(Y_{H,p}) x_{H,p}(t) with x_{H,p} an independent Wiener walk
        of diffusivity D_B -- the actual DWS phase a free-Brownian host imposes. The amplitude is
        then MEASURED from the transport's own Y_host rather than swept, and tau_H means the mean
        photon's 1/e field decorrelation time, which is the quantity in-vivo DCS reports.

Run:
    python epr_real_transport.py calibrate --npz <f>       # carrier tau_H is what it claims
    python epr_real_transport.py stage1    --npz <f>       # phi sweep, frozen carrier
    python epr_real_transport.py stage2    --npz <f>       # tau_H sweep, live carrier
    python epr_real_transport.py stage3    --npz <f>       # photon-count floor
    python epr_real_transport.py gram                      # section 2's |U| decay at matched T
"""
import argparse, json, os, sys

import numpy as np
from scipy.signal import lfilter, lfilter_zi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_estimator as V                                    # noqa: E402
from single_detector import ordinal_epr, M_EMB, TAU_EMB         # noqa: E402

DT, TAU_C, TAU_0, ALPHA = V.DT, V.TAU_C, V.TAU_0, V.ALPHA
K0, LAG = V.K0, V.LAG
BETA = np.sqrt(2.0 / 3.0) * K0                  # rad per mm per sqrt(Y)
N_STEPS = 100_000                               # T = 10 s at dt = 1e-4
N_DRAWS = 24
SIGMAS = [2e-7, 2e-6, 2e-5, 1e-4, 5e-4, 2e-3]
TAU_HS = [None, 60e-3, 6e-3, 0.6e-3, 0.06e-3]   # frozen, then OVERBURDEN.md section 2's grid
CHUNK = 5_000                                   # time steps per block; bounds peak memory
SIGMA_PSI = 2.0 * np.pi                         # ar1 carrier phase amplitude, rad


# --------------------------------------------------------------------------- the detector
def load(path, n_ph=None, seed=0, isolate=False):
    """(det, meta) from a transport npz. `det` = (w, y_a, y_b, y_h), one row per kept photon.

    `n_ph` randomly subsamples the mask -- a smaller detected population of the SAME photons, not
    a different geometry, which is what stage 3 needs. `isolate` zeroes the B response: the
    control that must return zero at every phase, because an instantaneous function of a
    reversible process is reversible however nonlinear it is.
    """
    z = np.load(path, allow_pickle=True)
    Y, w = np.asarray(z["Y"], float), np.asarray(z["w"], float)
    meta = json.loads(str(z["meta"])) if "meta" in z else {}
    if n_ph is not None and n_ph < len(w):
        idx = np.random.default_rng([seed, 777]).choice(len(w), n_ph, replace=False)
        Y, w = Y[idx], w[idx]
    y_a, y_b, y_h = Y[:, 2].copy(), Y[:, 3].copy(), Y[:, 1].copy()
    if isolate:
        y_b[:] = 0.0
    meta = dict(meta, n_used=len(w), isolate=bool(isolate), path=os.path.basename(path))
    return (w, y_a, y_b, y_h), meta


def describe(det):
    w, y_a, y_b, y_h = det
    sw = w.sum()
    ya, yb, yh = float(w @ y_a / sw), float(w @ y_b / sw), float(w @ y_h / sw)
    ra, rb = np.sqrt(np.maximum(y_a, 0)), np.sqrt(np.maximum(y_b, 0))
    ok = ra.std() > 0 and rb.std() > 0
    hi = max(ya, yb)
    return dict(n=len(w), Y_A=ya, Y_B=yb, Y_host=yh,
                leakage=(min(ya, yb) / hi if hi > 0 else np.nan),
                rho_AB=float(np.corrcoef(ra, rb)[0, 1]) if ok else np.nan,
                phi_per_sigma=float(np.sqrt(hi) * BETA))


# --------------------------------------------------------------------------- the carrier
class Frozen:
    """tau_H = infinity: psi_p is a constant. Every run in this directory before today."""
    kind = "frozen"

    def block(self, n_t):
        return None


class AR1Carrier:
    """Section 2's model, in phase. Stationary OU, same amplitude for every photon.

    An OU phase gives <exp(i dpsi)> = exp(-sigma^2 (1 - exp(-tau/tau_ou))), so demanding that
    the FIELD reach 1/e at tau = tau_H fixes tau_ou = -tau_H / ln(1 - 1/sigma^2) exactly. tau_H
    then labels the same thing here as in section 2, where the carrier R_i(t) was itself the
    AR(1): the speckle's 1/e decorrelation time, which is the quantity in-vivo DCS reports.
    """
    kind = "ar1"

    def __init__(self, rng, n_ph, tau_h, sigma_psi=SIGMA_PSI):
        self.tau_ou = -tau_h / np.log1p(-1.0 / sigma_psi ** 2)
        self.a = np.exp(-DT / self.tau_ou)
        self.sigma, self.rng, self.n_ph = sigma_psi, rng, n_ph
        self.zi = None

    def block(self, n_t):
        e = self.rng.normal(0.0, self.sigma * np.sqrt(1 - self.a ** 2), (n_t, self.n_ph))
        if self.zi is None:                       # start in stationarity, no burn-in
            e[0] = self.rng.normal(0.0, self.sigma, self.n_ph)
            zi = np.zeros((1, self.n_ph))
        else:
            zi = self.zi
        out, self.zi = lfilter([1.0], [1.0, -self.a], e, axis=0, zi=zi)
        return out


class DWSCarrier:
    """What a free-Brownian host actually does, photon by photon.

    dpsi_p(t) = sqrt(2/3) k0 sqrt(Y_{H,p}) x_{H,p}(t), x_{H,p} an INDEPENDENT Wiener walk with
    <dx^2(tau)> = 6 D_B tau. The detected field then decorrelates as

        g1(tau) = sum_p w_p exp(-2 k0^2 Y_{H,p} D_B tau) / sum_p w_p

    -- a MIXTURE over the mask's own Y_host distribution, not a single exponential, exactly as a
    real DCS g1 is. Calibrating D_B on the weight-MEAN photon would therefore mislabel the axis:
    measured against a mask with the transport's real Y_host spread it came out 1.3-1.7x slower
    than the tau_H it was asked for, and slower means less damage, i.e. an error in the
    flattering direction. So D_B is solved for instead, by bisection, so that g1(tau_H) = 1/e
    exactly. tau_H is then the speckle's 1/e decorrelation time -- the quantity in-vivo DCS
    reports and the quantity section 2's tau_H means.
    """
    kind = "dws"

    @staticmethod
    def _solve(w, y_h, tau_h):
        """u such that sum_p w_p exp(-u Y_{H,p}/Ybar) / sum_p w_p = 1/e; then D_B = u/(2 k0^2 Ybar tau_H)."""
        ybar = float(w @ y_h / w.sum())
        r = np.maximum(y_h, 0.0) / ybar
        f = lambda u: float(w @ np.exp(-u * r) / w.sum()) - np.exp(-1.0)
        lo, hi = 1e-6, 1.0
        while f(hi) > 0:
            hi *= 2.0
            if hi > 1e6:
                break
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        u = 0.5 * (lo + hi)
        return ybar, u / (2.0 * K0 ** 2 * ybar * tau_h)

    def __init__(self, rng, w, y_h, tau_h):
        ybar, d_b = self._solve(w, y_h, tau_h)
        self.step_sd = np.sqrt(6.0 * d_b * DT)
        self.beta_h = BETA * np.sqrt(np.maximum(y_h, 0.0))       # (P,)
        self.rng, self.last = rng, np.zeros(len(y_h))
        self.d_b, self.ybar = d_b, ybar

    def block(self, n_t):
        inc = self.rng.normal(0.0, self.step_sd, (n_t, len(self.last)))
        x = np.cumsum(inc, axis=0) + self.last
        self.last = x[-1].copy()
        return x * self.beta_h


def make_carrier(kind, tau_h, det, seed):
    if kind == "frozen" or tau_h is None:
        return Frozen()
    rng = np.random.default_rng(seed)
    if kind == "ar1":
        return AR1Carrier(rng, len(det[0]), tau_h)
    if kind == "dws":
        return DWSCarrier(rng, det[0], det[3], tau_h)
    raise ValueError(kind)


# --------------------------------------------------------------------------- the replay
def intensity(det, psi, x_a, x_b, carrier=None, chunk=CHUNK):
    """|E|^2 from the spec, exactly. Full nonlinear modulus -- the quadratic term IS the signal.

    Blocks are consumed in time order because the carrier is a stateful process; do not reorder.
    """
    w, y_a, y_b, _ = det
    amp = np.sqrt(w) * np.exp(1j * psi)
    b_a, b_b = BETA * np.sqrt(np.maximum(y_a, 0)), BETA * np.sqrt(np.maximum(y_b, 0))
    n = len(x_a)
    out = np.empty(n)
    for s in range(0, n, chunk):
        e = slice(s, min(s + chunk, n))
        ph = np.outer(x_a[e], b_a) + np.outer(x_b[e], b_b)
        if carrier is not None:
            c = carrier.block(ph.shape[0])
            if c is not None:
                ph += c
        out[e] = np.abs((np.exp(1j * ph) * amp).sum(axis=1)) ** 2
    return out


def highpass(x, w):
    """Remove everything slower than `w` steps with a CENTRED moving-average high-pass.

    THE MITIGATION, AND WHY IT IS ALLOWED TO EXIST. A decorrelating host makes the speckle boil:
    it adds a large, slow, REVERSIBLE component to I(t). Ordinal patterns inside a 0.6 ms
    embedding window then mostly report that component's local ramp, and the KL divergence is a
    RELATIVE measure, so the irreversible part is diluted rather than destroyed. Subtracting the
    slow part is the single-detector analogue of section 2's "window the trace at tau_H".

    THE FILTER MUST BE CENTRED. A moving average of odd length applied symmetrically commutes
    with time reversal -- highpass(x)[::-1] == highpass(x[::-1]) exactly -- so it CANNOT
    manufacture an arrow. A causal filter does not commute and would fabricate one out of a
    reversible trace. `epr_estimator_check.py` asserts the commutation.
    """
    w = int(w) | 1                                   # force odd, so the window is centred
    if w <= 1:
        return x
    pad = w // 2
    xp = np.concatenate([x[pad:0:-1], x, x[-2:-2 - pad:-1]])   # reflect, so no edge step
    c = np.cumsum(np.concatenate([[0.0], xp]))
    ma = (c[w:] - c[:-w]) / w
    return x - ma[:len(x)]


def windowed_epr(x, w, m=M_EMB, tau=TAU_EMB):
    """Ordinal EPR computed PER WINDOW of `w` steps and averaged over windows.

    THE TRUE ANALOGUE OF SECTION 2's MITIGATION. `OVERBURDEN.md` windows the trace at tau_H, where
    the carrier IS frozen, evaluates |U| inside each window and pools -- "the estimator's own
    per-realisation discipline, with nature supplying the draws instead of the RNG". That recovers
    0.254 of 0.452 at tau_H = 60 ms for the Gram route. `highpass` is a different idea (remove the
    carrier's slow component); this is the same idea.

    A short window inflates the estimator's finite-data floor enormously -- measured in
    `epr_estimator_check.py`, an exactly-reversible OU trace gives 0.00041 at 100 000 samples and
    0.0028 at 20 000 -- so this is readable ONLY against a matched alpha = 0 null of the same
    window length, which is what `point` supplies.
    """
    n = len(x)
    if not w or w >= n:
        return ordinal_epr(x, m, tau)
    k = n // w
    if k < 1 or w <= (m - 1) * tau + 1:
        return np.nan
    return float(np.mean([ordinal_epr(x[i * w:(i + 1) * w], m, tau) for i in range(k)]))


def one_draw(args):
    """One independent displacement trace -> (EPR_test, EPR_null).

    PAIRED (default): same `a` and `xi` streams, same speckle phases and same carrier realisation
    in both arms; only alpha differs, so the difference is taken inside a draw and 24 traces are
    enough. UNPAIRED: test and null get independent everything.

    The isolated control MUST be read unpaired. With y_b = 0 the trace does not depend on x_B at
    all, so a paired isolated control returns exactly 0.00000 with zero variance -- which checks
    that the pairing is exact and says nothing whatever about the physics.
    """
    det, sigma, kind, tau_h, d, seed, n_steps, paired, sub, hp, win = args
    if sub is not None and sub < len(det[0]):
        # A FRESH photon subset per draw. A single fixed subset would put mask-realisation
        # scatter -- which at 8 photons is the dominant term, since Y is heavy-tailed and a
        # small mask's mean Y is mostly noise -- OUTSIDE the error bar, on the wrong axis again.
        idx = np.random.default_rng([seed, d, 99]).choice(len(det[0]), sub, replace=False)
        det = tuple(a[idx] for a in det)
    out = []
    for k, alpha in ((0, ALPHA), (1, 0.0)):
        tag = 11 if paired else (110 + k)                         # SAME stream iff paired
        tr = np.random.default_rng([seed, d, tag])
        x_a, x_b = V.coupled_regions(tr, n_steps, alpha, sigma)
        psi = np.random.default_rng([seed, d, (12 if paired else 120 + k)]).uniform(
            0, 2 * np.pi, len(det[0]))
        car = make_carrier(kind, tau_h, det, [seed, d, (13 if paired else 130 + k)])
        I = np.asarray(intensity(det, psi, x_a, x_b, car), float)
        if hp:
            I = highpass(I, hp)
        out.append(windowed_epr(I, win) if win else ordinal_epr(I))
    return out


def point(det, sigma, kind, tau_h, pool, n_draws=N_DRAWS, seed=17, n_steps=N_STEPS, paired=True,
          sub=None, hp=0, win=0):
    """One condition: the signed difference, its standard error, and z. Never a magnitude."""
    jobs = [(det, sigma, kind, tau_h, d, seed, n_steps, paired, sub, hp, win)
            for d in range(n_draws)]
    res = np.array(pool.map(one_draw, jobs) if pool else [one_draw(j) for j in jobs])
    t, nl = res[:, 0], res[:, 1]
    if paired:
        diff = t - nl
        d_, se = float(diff.mean()), float(diff.std(ddof=1) / np.sqrt(n_draws))
    else:
        d_ = float(t.mean() - nl.mean())
        se = float(np.hypot(t.std(ddof=1), nl.std(ddof=1)) / np.sqrt(n_draws))
    return dict(sigma=sigma, carrier=kind, tau_h=tau_h, seed=seed, n_draws=n_draws,
                n_steps=n_steps,
                paired=paired, highpass=hp, window=win, test=float(t.mean()),
                null=float(nl.mean()),
                diff=d_, se=se,
                z=d_ / se if se > 0 else np.nan,
                sd_test=float(t.std(ddof=1)), sd_null=float(nl.std(ddof=1)))


# --------------------------------------------------------------------------- carrier calibration
def field(det, psi, x_a, x_b, carrier=None, chunk=CHUNK):
    """E(t), not |E|^2. Only for checking that tau_H means what the carrier claims."""
    w, y_a, y_b, _ = det
    amp = np.sqrt(w) * np.exp(1j * psi)
    b_a, b_b = BETA * np.sqrt(np.maximum(y_a, 0)), BETA * np.sqrt(np.maximum(y_b, 0))
    n = len(x_a)
    out = np.empty(n, complex)
    for s in range(0, n, chunk):
        e = slice(s, min(s + chunk, n))
        ph = np.outer(x_a[e], b_a) + np.outer(x_b[e], b_b)
        if carrier is not None:
            c = carrier.block(ph.shape[0])
            if c is not None:
                ph += c
        out[e] = (np.exp(1j * ph) * amp).sum(axis=1)
    return out


def g1_tau(E, lags):
    """|<E(t) E*(t+lag)>| / <|E|^2>, the field correlation the host imposes."""
    n0 = float(np.mean(np.abs(E) ** 2))
    return np.array([abs(np.mean(E[:len(E) - k] * np.conj(E[k:]))) / n0 if k else 1.0
                     for k in lags])


def calibrate(det, taus, n_steps=N_STEPS, seed=5):
    """Measure each carrier's 1/e field-decorrelation time against the tau_H it was asked for.

    Regions held still (sigma_r = 0), so the ONLY thing decorrelating the field is the host.
    """
    rows = []
    zero = np.zeros(n_steps)
    for kind in ("ar1", "dws"):
        for tau_h in taus:
            if tau_h is None:
                continue
            car = make_carrier(kind, tau_h, det, [seed, 1])
            psi = np.random.default_rng([seed, 2]).uniform(0, 2 * np.pi, len(det[0]))
            E = field(det, psi, zero, zero, car)
            lags = np.unique(np.round(np.geomspace(1, max(2, n_steps // 4), 60)).astype(int))
            g = g1_tau(E, lags)
            below = np.flatnonzero(g < np.exp(-1.0))
            if below.size:
                k = below[0]
                lo = lags[k - 1] if k else 0
                t_e = (lo + (lags[k] - lo) * (g[k - 1] - np.exp(-1.0)) /
                       max(g[k - 1] - g[k], 1e-12)) * DT if k else lags[0] * DT
            else:
                t_e = np.nan
            rows.append(dict(carrier=kind, tau_h=tau_h, tau_measured=float(t_e),
                             ratio=float(t_e / tau_h)))
    return rows


# --------------------------------------------------------------------------- section 2's |U|
def gram_decay(taus, n_steps, n_draws=240, leak=0.15, seed=17):
    """`OVERBURDEN.md` section 2's |U| decay, re-run at THIS trace length so the two curves in
    the stage-2 figure share an x-axis and a T. Fresh implementation of `brownian_overburden.py`
    -- same model, written from its docstring rather than copied: R_i(t), R_j(t) are AR(1) vector
    processes of correlation time tau_H and the estimator is pooled sum|M-| / sum sqrt(Gram).
    """
    rng = np.random.default_rng(seed)
    kappa = ALPHA * np.exp(-TAU_0 / TAU_C)
    u_exact = ALPHA * V.SIGMA_R ** 2 * (1 - np.exp(-2 * TAU_0 / TAU_C)) / np.sqrt(
        V.SIGMA_R ** 4 * (1 - kappa ** 2))

    def ar1(n, tau, sigma, cols):
        if tau is None:
            return np.repeat(rng.normal(0, sigma, (1, cols)), n, axis=0)
        a = np.exp(-DT / tau)
        e = rng.normal(0, sigma * np.sqrt(1 - a * a), (n, cols))
        e[0] = rng.normal(0, sigma, cols)
        return lfilter([1.0], [1.0, -a], e, axis=0)

    def regions(alpha, r):
        a_full = np.empty(n_steps + LAG)
        aa = np.exp(-DT / TAU_C)
        for name, dst in (("a", a_full),):
            e = r.normal(0, V.SIGMA_R * np.sqrt(1 - aa * aa), len(dst))
            e[0] = r.normal(0, V.SIGMA_R)
            dst[:] = lfilter([1.0], [1.0, -aa], e)
        e = r.normal(0, V.SIGMA_R * np.sqrt(1 - aa * aa), n_steps)
        e[0] = r.normal(0, V.SIGMA_R)
        xi = lfilter([1.0], [1.0, -aa], e)
        return np.stack([a_full[LAG:], alpha * a_full[:-LAG] + np.sqrt(1 - alpha ** 2) * xi], 1)

    def moments(ii, jj):
        ii, jj = ii - ii.mean(), jj - jj.mean()
        m = float(np.mean(ii[:-LAG] * jj[LAG:])) - float(np.mean(jj[:-LAG] * ii[LAG:]))
        gram = float(np.mean(ii * ii)) * float(np.mean(jj * jj)) - float(np.mean(ii * jj)) ** 2
        return m, gram

    def u_of(x, tau_h):
        si, sj = np.array([1.0, leak]), np.array([leak, 1.0])
        num = den = 0.0
        for _ in range(n_draws):
            ii = np.einsum("tr,tr->t", ar1(n_steps, tau_h, 1.0, 2) * si, x)
            jj = np.einsum("tr,tr->t", ar1(n_steps, tau_h, 1.0, 2) * sj, x)
            m, g = moments(ii, jj)
            if g > 0:
                num += abs(m); den += np.sqrt(g)
        return num / den

    x_d = regions(ALPHA, np.random.default_rng(3))
    x_n = regions(0.0, np.random.default_rng(3))
    return [dict(tau_h=t, u_driven=u_of(x_d, t), u_null=u_of(x_n, t), u_exact=u_exact,
                 T=n_steps * DT) for t in taus]


# --------------------------------------------------------------------------- drivers
ROW = "{sigma:>9.1e} {phi:>10.3f} {test:>10.5f} {null:>10.5f} {diff:>+12.5f} {se:>9.5f} {z:>7.1f}"
HDR = (f"{'sigma_r':>9} {'phi_rms':>10} {'EPR test':>10} {'EPR null':>10} {'difference':>12} "
       f"{'+-':>9} {'z':>7}")


def _phi(desc, sigma):
    return desc["phi_per_sigma"] * sigma


def show(det, meta):
    d = describe(det)
    print(f"  detector: {d['n']} photons | Y_A {d['Y_A']:.3f}  Y_B {d['Y_B']:.3f}  "
          f"leakage {d['leakage']:.3f}  rho_AB {d['rho_AB']:+.3f}  Y_host {d['Y_host']:.2f}"
          f"{'   [ISOLATED: y_b := 0]' if meta.get('isolate') else ''}")
    return d


def run_stage1(det, meta, pool, sigmas, draws, paired, n_steps, hp=0, seed=17):
    desc = show(det, meta)
    print(f"\n{HDR}", flush=True)
    rows = []
    for s in sigmas:
        r = point(det, s, "frozen", None, pool, draws, seed=seed, n_steps=n_steps,
                  paired=paired, hp=hp)
        r.update(phi=_phi(desc, s), **{f"det_{k}": v for k, v in desc.items()})
        rows.append(r)
        print(ROW.format(**r), flush=True)
    return rows


def run_stage2(det, meta, pool, sigma, taus, kinds, draws, n_steps, hp=0, seed=17):
    desc = show(det, meta)
    print(f"  sigma_r = {sigma:.1e}  ->  phi_rms = {_phi(desc, sigma):.3f} rad", flush=True)
    rows = []
    for kind in kinds:
        print(f"\n--- carrier: {kind} ---")
        print(f"{'tau_H':>10} {'N_eff=T/tau':>12} {'EPR test':>10} {'EPR null':>10} "
              f"{'difference':>12} {'+-':>9} {'z':>7}", flush=True)
        for t in taus:
            r = point(det, sigma, "frozen" if t is None else kind, t, pool, draws, seed=seed,
                      n_steps=n_steps, hp=hp)
            r.update(phi=_phi(desc, sigma), **{f"det_{k}": v for k, v in desc.items()})
            rows.append(r)
            lab = "frozen" if t is None else f"{t*1e3:.3g} ms"
            neff = 1.0 if t is None else n_steps * DT / t
            print(f"{lab:>10} {neff:>12.0f} {r['test']:>10.5f} {r['null']:>10.5f} "
                  f"{r['diff']:>+12.5f} {r['se']:>9.5f} {r['z']:>7.1f}", flush=True)
    return rows


def run_stage3(det, meta, pool, sigma, counts, kind, tau_h, draws, n_steps, hp=0, seed=17):
    """The photon-count floor, with a FRESH photon subset per draw at every count.

    Y is heavy-tailed, so an 8-photon mask's mean Y is mostly which 8 photons it got. Holding one
    subset fixed and varying only the trace would report the scatter of a single small detector as
    if it were the scatter of small detectors.
    """
    full = describe(det)
    print(f"  full mask: {full['n']} photons, Y_A {full['Y_A']:.3f}, Y_B {full['Y_B']:.3f}, "
          f"phi_rms {_phi(full, sigma):.3f} rad", flush=True)
    print(f"{'n_photons':>10} {'EPR test':>10} {'EPR null':>10} {'difference':>12} {'+-':>9} "
          f"{'z':>7}", flush=True)
    rows = []
    for n in counts:
        r = point(det, sigma, kind, tau_h, pool, draws, seed=seed, n_steps=n_steps, hp=hp,
                  sub=(None if n >= full["n"] else n))
        r.update(phi=_phi(full, sigma), n_ph=n, **{f"det_{k}": v for k, v in full.items()})
        rows.append(r)
        print(f"{n:>10d} {r['test']:>10.5f} {r['null']:>10.5f} {r['diff']:>+12.5f} "
              f"{r['se']:>9.5f} {r['z']:>7.1f}", flush=True)
    return rows


def run_window(det, meta, pool, sigma, taus, kind, wins, draws, n_steps, seed=17):
    """Section 2's OWN mitigation, in single-detector form: evaluate the estimator inside windows
    short enough that the carrier is frozen, and average across windows."""
    desc = show(det, meta)
    print(f"  sigma_r = {sigma:.1e} -> phi_rms = {_phi(desc, sigma):.3f} rad, carrier {kind}\n")
    print(f"{'tau_H':>10} {'window':>8} {'ms':>7} {'n_win':>6} {'EPR test':>10} {'EPR null':>10} "
          f"{'difference':>12} {'+-':>9} {'z':>7}", flush=True)
    rows = []
    for t in taus:
        for w in wins:
            r = point(det, sigma, "frozen" if t is None else kind, t, pool, draws, seed=seed,
                      n_steps=n_steps, win=w)
            r.update(phi=_phi(desc, sigma), **{f"det_{k}": v for k, v in desc.items()})
            rows.append(r)
            lab = "frozen" if t is None else f"{t*1e3:.3g} ms"
            print(f"{lab:>10} {(w or 0):>8d} {(w or 0)*DT*1e3:>7.1f} "
                  f"{(n_steps//w if w else 1):>6d} {r['test']:>10.5f} {r['null']:>10.5f} "
                  f"{r['diff']:>+12.5f} {r['se']:>9.5f} {r['z']:>7.1f}", flush=True)
    return rows


def run_mitigate(det, meta, pool, sigma, taus, kind, hps, draws, n_steps, seed=17):
    """Section 2's mitigation, in the single-detector form: strip the carrier's slow reversible
    component and see whether the arrow comes back. Swept over high-pass length AND tau_H, with
    the matched alpha = 0 null recomputed at every cell -- a high-pass changes the estimator's
    finite-data floor, so a raw EPR compared against an unfiltered null would be meaningless."""
    desc = show(det, meta)
    print(f"  sigma_r = {sigma:.1e} -> phi_rms = {_phi(desc, sigma):.3f} rad, carrier {kind}\n")
    print(f"{'tau_H':>10} {'highpass':>9} {'ms':>7} {'EPR test':>10} {'EPR null':>10} "
          f"{'difference':>12} {'+-':>9} {'z':>7}", flush=True)
    rows = []
    for t in taus:
        for w in hps:
            r = point(det, sigma, "frozen" if t is None else kind, t, pool, draws, seed=seed,
                      n_steps=n_steps, hp=w)
            r.update(phi=_phi(desc, sigma), **{f"det_{k}": v for k, v in desc.items()})
            rows.append(r)
            lab = "frozen" if t is None else f"{t*1e3:.3g} ms"
            print(f"{lab:>10} {(w or 0):>9d} {(w or 0)*DT*1e3:>7.1f} {r['test']:>10.5f} "
                  f"{r['null']:>10.5f} {r['diff']:>+12.5f} {r['se']:>9.5f} {r['z']:>7.1f}",
                  flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["stage1", "stage2", "stage3", "mitigate",
                                      "decompose", "window", "calibrate", "gram"])
    ap.add_argument("--npz", type=str, default=None)
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--isolate", action="store_true", help="zero the B response (the control)")
    ap.add_argument("--unpaired", action="store_true")
    ap.add_argument("--n-ph", type=int, default=None)
    ap.add_argument("--draws", type=int, default=N_DRAWS)
    ap.add_argument("--steps", type=int, default=N_STEPS)
    ap.add_argument("--sigma", type=float, default=2e-5)
    ap.add_argument("--sigmas", type=str, default=None)
    ap.add_argument("--carrier", type=str, default="ar1,dws")
    ap.add_argument("--tau-h", type=float, default=None)
    ap.add_argument("--counts", type=str, default=None)
    ap.add_argument("--hps", type=str, default="0,11,51,201")
    ap.add_argument("--wins", type=str, default="0,60,600,6000")
    ap.add_argument("--taus", type=str, default=None, help="ms, comma separated; 'frozen' allowed")
    ap.add_argument("--highpass", type=int, default=0,
                    help="centred moving-average high-pass length in steps; 0 = off")
    ap.add_argument("--procs", type=int, default=min(12, os.cpu_count() or 4))
    ap.add_argument("--seed", type=int, default=17)
    a = ap.parse_args()

    if a.stage == "gram":
        rows = gram_decay([None] + [t for t in TAU_HS if t is not None], a.steps)
        print(f"section 2's |U|, T = {a.steps*DT:.1f} s, closed form {rows[0]['u_exact']:.6f}")
        print(f"{'tau_H':>10} {'|U| driven':>11} {'|U| null':>10} {'fraction':>9} "
              f"{'sqrt(tau/T)':>12}")
        for r in rows:
            lab = "frozen" if r["tau_h"] is None else f"{r['tau_h']*1e3:.3g} ms"
            frac = r["u_driven"] / r["u_exact"]
            st = "" if r["tau_h"] is None else f"{np.sqrt(r['tau_h']/r['T']):12.4f}"
            print(f"{lab:>10} {r['u_driven']:>11.5f} {r['u_null']:>10.5f} {frac:>9.3f} {st}")
        json.dump(rows, open(a.out or "epr_gram_matched.json", "w"), indent=1)
        return

    det, meta = load(a.npz, n_ph=a.n_ph, seed=a.seed, isolate=a.isolate)
    sigmas = [float(x) for x in a.sigmas.split(",")] if a.sigmas else SIGMAS
    print(f"{a.stage}: {meta.get('path')}  tag={meta.get('tag')}  rho={meta.get('rho')}  "
          f"{a.draws} independent traces x {a.steps} steps (T = {a.steps*DT:.0f} s), "
          f"m={M_EMB} delay={TAU_EMB}, {'UNPAIRED' if a.unpaired else 'paired'}")

    import multiprocessing as mp
    with mp.Pool(a.procs) as pool:
        if a.stage == "calibrate":
            rows = calibrate(det, TAU_HS)
            print(f"\n{'carrier':>8} {'tau_H asked':>12} {'tau_1/e measured':>18} {'ratio':>7}")
            for r in rows:
                print(f"{r['carrier']:>8} {r['tau_h']*1e3:>10.3g} ms {r['tau_measured']*1e3:>15.4g}"
                      f" ms {r['ratio']:>7.3f}")
        elif a.stage == "stage1":
            rows = run_stage1(det, meta, pool, sigmas, a.draws, not a.unpaired, a.steps,
                                          a.highpass, a.seed)
        elif a.stage == "window":
            taus = ([None if x == "frozen" else float(x) * 1e-3 for x in a.taus.split(",")]
                    if a.taus else TAU_HS)
            rows = run_window(det, meta, pool, a.sigma, taus, a.carrier.split(",")[0],
                              [int(x) for x in a.wins.split(",")], a.draws, a.steps, a.seed)
        elif a.stage == "decompose":
            taus = ([None if x == "frozen" else float(x) * 1e-3 for x in a.taus.split(",")]
                    if a.taus else TAU_HS)
            rows = run_decompose(det, meta, pool, a.sigma, taus, a.carrier.split(",")[0],
                                 a.draws, a.steps, a.seed)
        elif a.stage == "mitigate":
            taus = ([None if x == "frozen" else float(x) * 1e-3 for x in a.taus.split(",")]
                    if a.taus else TAU_HS)
            rows = run_mitigate(det, meta, pool, a.sigma, taus, a.carrier.split(",")[0],
                                [int(x) for x in a.hps.split(",")], a.draws, a.steps, a.seed)
        elif a.stage == "stage2":
            rows = run_stage2(det, meta, pool, a.sigma, TAU_HS, a.carrier.split(","),
                              a.draws, a.steps, a.highpass, a.seed)
        else:
            counts = ([int(x) for x in a.counts.split(",")] if a.counts
                      else [8, 16, 32, 64, 128, 256, 512, len(det[0])])
            counts = sorted({min(c, len(det[0])) for c in counts})
            rows = run_stage3(det, meta, pool, a.sigma, counts,
                              "frozen" if a.tau_h is None else a.carrier.split(",")[0],
                              a.tau_h, a.draws, a.steps, a.highpass, a.seed)
    tag = meta.get("tag", "x")
    name = a.out or f"epr_{a.stage}_{tag}{'_isolated' if a.isolate else ''}.json"
    json.dump(dict(meta=meta, rows=rows), open(name, "w"), indent=1)
    print(f"\nwrote {name}")



# --------------------------------------------------------------------------- the spec's stage-2
# decomposition check: is the signal EVEN in the carrier?
#
# Expand E(t) = sum_p a_p(t) exp(i theta_p(t)) in the REGION phase theta_p = sum_r beta_{r,p} x_r,
# with a_p(t) = sqrt(w_p) exp(i[psi_p + dpsi_p(t)]) the carrier:
#
#   A0 = sum_p a_p           B_r = sum_p a_p beta_{r,p}        C_rs = sum_p a_p beta_r beta_s
#   I0 = |A0|^2
#   I1 = sum_r R_r x_r,        R_r  = -2 Im(conj(A0) B_r)                    <- LINEAR
#   I2 = sum_rs G_rs x_r x_s,  G_rs = Re(B_r conj(B_s)) - Re(conj(A0) C_rs)  <- QUADRATIC
#
# `R_r` is the response vector of the linear theory; `G_rs` is the quadratic coefficient the
# ordinal route is supposed to live on. A decorrelating carrier makes both TIME-DEPENDENT, and the
# question the spec poses is which of their time averages survives.
#
# ALGEBRA FIRST, BEFORE ANY RUN. Over independent uniform psi, E[a_p conj(a_q)] = w_p delta_pq, so
#
#   E[Re(B_r conj(B_s))] = sum_p w_p beta_r beta_s      and      E[Re(conj(A0) C_rs)] = the same
#
# and therefore  **E[G_rs] = 0 exactly**, by the same cancellation that gives E[M_ij] = 0 for the
# Gram route. The quadratic coefficient is NOT even in the carrier in the sense that matters: it is
# invariant under a global phase, but its ENSEMBLE MEAN over speckle realisations vanishes, just as
# the linear one's does. This function measures both and lets the numbers decide.


def _decomp_draw(args):
    """One draw: carrier-averaged |<R>| and ||<G>||, and the EPR difference on I0+I1 vs I0+I2."""
    det, sigma, kind, tau_h, d, seed, n_steps, chunk = args
    w, y_a, y_b, _ = det
    amp0 = np.sqrt(w)
    b = np.stack([BETA * np.sqrt(np.maximum(y_a, 0)), BETA * np.sqrt(np.maximum(y_b, 0))])  # (2,P)
    psi = np.random.default_rng([seed, d, 12]).uniform(0, 2 * np.pi, len(w))

    out = {}
    for arm, alpha in (("test", ALPHA), ("null", 0.0)):
        tr = np.random.default_rng([seed, d, 11])
        x_a, x_b = V.coupled_regions(tr, n_steps, alpha, sigma)
        x = np.stack([x_a, x_b], 1)                                    # (T,2)
        car = make_carrier(kind, tau_h, det, [seed, d, 13])
        I0 = np.empty(n_steps); I1 = np.empty(n_steps); I2 = np.empty(n_steps)
        Ifull = np.empty(n_steps)
        Rsum = np.zeros(2); Gsum = np.zeros((2, 2))
        Rsq = np.zeros(2); Gsq = np.zeros((2, 2))
        for s0 in range(0, n_steps, chunk):
            e = slice(s0, min(s0 + chunk, n_steps))
            nt = e.stop - e.start
            dps = car.block(nt)
            ph0 = np.zeros((nt, len(w))) if dps is None else dps
            a = amp0 * np.exp(1j * (psi + ph0))                        # (T,P)
            A0 = a.sum(1)
            B = np.stack([(a * b[0]).sum(1), (a * b[1]).sum(1)], 1)    # (T,2)
            C = np.stack([(a * b[0] * b[0]).sum(1), (a * b[0] * b[1]).sum(1),
                          (a * b[1] * b[1]).sum(1)], 1)                # (T,3): AA, AB, BB
            cA0 = np.conj(A0)
            R = -2.0 * np.imag(cA0[:, None] * B)                       # (T,2)
            gAA = np.real(B[:, 0] * np.conj(B[:, 0])) - np.real(cA0 * C[:, 0])
            gAB = np.real(B[:, 0] * np.conj(B[:, 1])) - np.real(cA0 * C[:, 1])
            gBB = np.real(B[:, 1] * np.conj(B[:, 1])) - np.real(cA0 * C[:, 2])
            xe = x[e]
            I0[e] = np.abs(A0) ** 2
            I1[e] = R[:, 0] * xe[:, 0] + R[:, 1] * xe[:, 1]
            I2[e] = (gAA * xe[:, 0] ** 2 + 2 * gAB * xe[:, 0] * xe[:, 1]
                     + gBB * xe[:, 1] ** 2)
            ph = ph0 + np.outer(xe[:, 0], b[0]) + np.outer(xe[:, 1], b[1])
            Ifull[e] = np.abs((np.exp(1j * ph) * (amp0 * np.exp(1j * psi))).sum(1)) ** 2
            Rsum += R.sum(0); Rsq += (R ** 2).sum(0)
            g = np.stack([gAA, gAB, gBB], 1)
            Gsum += np.array([[g[:, 0].sum(), g[:, 1].sum()], [g[:, 1].sum(), g[:, 2].sum()]])
            Gsq += np.array([[(g[:, 0] ** 2).sum(), (g[:, 1] ** 2).sum()],
                             [(g[:, 1] ** 2).sum(), (g[:, 2] ** 2).sum()]])
        n = float(n_steps)
        out[arm] = dict(
            full=ordinal_epr(Ifull), lin=ordinal_epr(I0 + I1), quad=ordinal_epr(I0 + I2),
            R_mean=float(np.linalg.norm(Rsum / n)), R_rms=float(np.sqrt((Rsq / n).sum())),
            G_mean=float(np.linalg.norm(Gsum / n)), G_rms=float(np.sqrt((Gsq / n).sum())),
            resid=float(np.std(Ifull - (I0 + I1 + I2)) / np.std(Ifull)))
    return out


def run_decompose(det, meta, pool, sigma, taus, kind, draws, n_steps, seed=17, chunk=2000):
    """The spec's stage-2 check: track the LINEAR and QUADRATIC parts of |E|^2 separately as
    tau_H drops. Prediction under test: |<R>| decays as sqrt(tau_H/T), ||<G>|| stays flat."""
    desc = show(det, meta)
    print(f"  sigma_r = {sigma:.1e} -> phi_rms = {_phi(desc, sigma):.3f} rad, carrier {kind}, "
          f"{draws} traces\n")
    print(f"{'tau_H':>9} {'|<R>|/froz':>11} {'sqrt(t/T)':>10} {'||<G>||/froz':>13} "
          f"{'<R>/rms':>9} {'<G>/rms':>9} | {'EPR full':>10} {'EPR lin':>10} {'EPR quad':>10} "
          f"{'resid':>7}", flush=True)
    rows, base = [], {}
    for t in taus:
        jobs = [(det, sigma, kind if t is not None else "frozen", t, d, seed, n_steps, chunk)
                for d in range(draws)]
        res = pool.map(_decomp_draw, jobs) if pool else [_decomp_draw(j) for j in jobs]
        agg = {}
        for k in ("R_mean", "R_rms", "G_mean", "G_rms", "resid"):
            agg[k] = float(np.mean([r["test"][k] for r in res]))
        for k in ("full", "lin", "quad"):
            tt = np.array([r["test"][k] for r in res])
            nn = np.array([r["null"][k] for r in res])
            dd = tt - nn
            agg[k] = float(dd.mean())
            agg[k + "_se"] = float(dd.std(ddof=1) / np.sqrt(draws))
        if t is None:
            base = dict(R=agg["R_mean"], G=agg["G_mean"])
        r = dict(tau_h=t, sigma=sigma, carrier=kind, n_draws=draws, n_steps=n_steps,
                 R_over_frozen=agg["R_mean"] / base["R"], G_over_frozen=agg["G_mean"] / base["G"],
                 sqrt_tau_T=(1.0 if t is None else np.sqrt(t / (n_steps * DT))), **agg)
        rows.append(r)
        lab = "frozen" if t is None else f"{t*1e3:.3g} ms"
        print(f"{lab:>9} {r['R_over_frozen']:>11.4f} {r['sqrt_tau_T']:>10.4f} "
              f"{r['G_over_frozen']:>13.4f} {agg['R_mean']/agg['R_rms']:>9.4f} "
              f"{agg['G_mean']/agg['G_rms']:>9.4f} | {agg['full']:>+10.5f} {agg['lin']:>+10.5f} "
              f"{agg['quad']:>+10.5f} {agg['resid']:>7.4f}", flush=True)
    return rows

if __name__ == "__main__":
    main()
