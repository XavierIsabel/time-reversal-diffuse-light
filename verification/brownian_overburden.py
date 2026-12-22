"""A LIVE overburden: Brownian scatterers, not a rigid layer sliding as one.

CORRECTS `moving_overburden.py`, which modelled the host as a third RIGID region -- one coordinate
x_H(t) shared by every photon. That is a bulk mode (the scalp moving with the pulse) and it is not
what live tissue above the region does. In live tissue the overburden's scatterers undergo
independent Brownian motion, and the two cases enter the physics through completely different
doors.

WHY A RIGID REGION AND A BROWNIAN ONE ARE NOT THE SAME OBJECT.

  rigid    every photon p picks up the SAME displacement, weighted: phase += beta_{H,p} x_H(t).
           A common mode. It survives the sum over photons and appears as a third component of
           the response vector R. That is the n = 3 algebra of `moving_overburden.py`.

  Brownian each photon p accumulates phi_{H,p}(t) = sum_k q_k . dr_k(t) over the scatterers IT
           visited. Different photons visit different scatterers, so these are independent across
           p. They do NOT add a component to R. They make the frozen speckle phase psi_p drift.

So a Brownian overburden does not add a coordinate -- it makes the CARRIER decorrelate, i.e.
R_i and R_j become slowly-varying processes R_i(t), R_j(t) with correlation time tau_H rather
than constants.

WHY THAT IS WORSE THAN DILUTION, AND IT IS THE ESTIMATOR'S OWN DESIGN THAT SAYS SO. `U` is exact
PER SPECKLE REALISATION -- for a FIXED R_i, R_j. The file already records what happens when you
average over realisations instead: M_ij's ensemble mean is ZERO, because two disjoint detectors
share no photon and each carries its own random speckle sign (`pooled`'s docstring: 8 positive /
8 negative, |mean|/sd = 0.199). The whole reason `U` works is that it never takes that average.

A decorrelating overburden takes it FOR you, inside a single trace. Over a trace of length T the
measurement averages over N_eff ~ T / tau_H independent carriers, so

    numerator   M-(tau) = <K(t)> D(tau)          -> 0   as 1/sqrt(N_eff)   (K is sign-random)
    denominator M_ii(0) M_jj(0) - M_ij(0)^2      -> M_ii M_jj > 0          (quadratic, positive)

    => |U| decays as 1/sqrt(N_eff) = sqrt(tau_H / T)

This is NOT a false positive. Brownian motion is reversible, so it adds no arrow -- the alpha = 0
null must stay at zero throughout. It is signal destruction, and the reported in-vivo speckle decorrelation (
in vivo DCS decays start within ~1-10 us, James & Munro 2023) puts the operating point deep inside it.

MITIGATION UNDER TEST. If the damage is "the trace averages over carriers", then window the trace
at tau_H, compute U per window where the carrier IS frozen, and pool |U| across windows -- exactly
the per-realisation discipline the estimator was built on, with nature supplying the draws instead
of the RNG. The cost is that each window holds few lags.
"""
import numpy as np
from scipy.signal import lfilter

DT, TAU_C, TAU_0, ALPHA, SIGMA_R = 1e-4, 1e-3, 3e-4, 0.8, 2e-7
N_STEPS, N_DRAWS, LEAK = 60_000, 240, 0.15
T_TRACE = N_STEPS * DT
KAPPA = ALPHA * np.exp(-TAU_0 / TAU_C)
U_EXACT = ALPHA * SIGMA_R**2 * (1 - np.exp(-2 * TAU_0 / TAU_C)) / np.sqrt(
    SIGMA_R**4 * (1 - KAPPA**2))
LAG = int(round(TAU_0 / DT))
rng = np.random.default_rng(17)


def ar1(n, tau, sigma, r, cols=1):
    """Stationary AR(1) / Ornstein-Uhlenbeck columns, vectorised. tau = None means FROZEN."""
    if tau is None:                       # infinitely slow: one constant draw, the current model
        return np.repeat(r.normal(0, sigma, (1, cols)), n, axis=0)
    a = np.exp(-DT / tau)
    e = r.normal(0, sigma * np.sqrt(1 - a * a), (n, cols))
    e[0] = r.normal(0, sigma, cols)       # start in stationarity, no burn-in needed
    return lfilter([1.0], [1.0, -a], e, axis=0)


def regions(alpha, r):
    """(n_steps, 2) rigid A and B with the directed lagged coupling A -> B. Unchanged."""
    a_full = ar1(N_STEPS + LAG, TAU_C, SIGMA_R, r)[:, 0]
    xi = ar1(N_STEPS, TAU_C, SIGMA_R, r)[:, 0]
    return np.stack([a_full[LAG:], alpha * a_full[:-LAG] + np.sqrt(1 - alpha**2) * xi], 1)


def moments(ii, jj):
    ii = ii - ii.mean(); jj = jj - jj.mean()
    m_ij = float(np.mean(ii[:-LAG] * jj[LAG:]))
    m_ji = float(np.mean(jj[:-LAG] * ii[LAG:]))
    gram = float(np.mean(ii * ii)) * float(np.mean(jj * jj)) - float(np.mean(ii * jj)) ** 2
    return m_ij - m_ji, gram


def u_of(x, tau_h, window=None, n_draws=N_DRAWS):
    """|U| pooled as sum|M-| / sum sqrt(Gram). `window` = steps per sub-window, None = whole trace."""
    si = np.array([1.0, LEAK]); sj = np.array([LEAK, 1.0])
    num = den = 0.0
    for _ in range(n_draws):
        r_i = ar1(N_STEPS, tau_h, 1.0, rng, 2) * si
        r_j = ar1(N_STEPS, tau_h, 1.0, rng, 2) * sj
        ii = np.einsum("tr,tr->t", r_i, x)
        jj = np.einsum("tr,tr->t", r_j, x)
        w = window or N_STEPS
        for s in range(0, N_STEPS - w + 1, w):
            m_minus, gram = moments(ii[s:s + w], jj[s:s + w])
            if gram > 0:
                num += abs(m_minus); den += np.sqrt(gram)
    return num / den


x_drive = regions(ALPHA, np.random.default_rng(3))
x_null = regions(0.0, np.random.default_rng(3))

TAUS = [(None, "frozen (every run so far)"), (6.0, "6 s = whole trace"), (0.6, "0.6 s"),
        (6e-2, "60 ms"), (6e-3, "6 ms"), (1e-3, "1 ms  <- in vivo"), (3e-4, "0.3 ms = tau*")]

print(f"closed form, frozen carrier: |U| = {U_EXACT:.6f}")
print(f"trace T = {T_TRACE:.1f} s, dt = {DT}, tau* = {TAU_0} s, {N_DRAWS} draws, leakage {LEAK}\n")
print(f"{'host tau_H':<28} {'N_eff':>8} {'|U| driven':>11} {'|U| null':>10} "
      f"{'vs frozen':>10} {'1/sqrt(N_eff)':>14}")
for tau, label in TAUS:
    n_eff = 1.0 if tau is None else max(T_TRACE / tau, 1.0)
    ud = u_of(x_drive, tau); un = u_of(x_null, tau)
    print(f"{label:<28} {n_eff:8.0f} {ud:11.5f} {un:10.5f} {ud/U_EXACT:10.3f} "
          f"{1/np.sqrt(n_eff):14.3f}", flush=True)

print()
print("MITIGATION: window the trace at tau_H so the carrier is frozen inside each window,")
print("            and pool |U| across windows.")
print(f"{'host tau_H':<28} {'window':>8} {'|U| whole trace':>16} {'|U| windowed':>14} "
      f"{'null windowed':>14}")
for tau, label in [(6e-2, "60 ms"), (6e-3, "6 ms"), (1e-3, "1 ms  <- in vivo")]:
    w = max(int(round(tau / DT)), 4 * LAG)
    print(f"{label:<28} {w:8d} {u_of(x_drive, tau):16.5f} {u_of(x_drive, tau, w):14.5f} "
          f"{u_of(x_null, tau, w):14.5f}", flush=True)
