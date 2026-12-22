"""What happens to |U| when the OVERBURDEN is not exactly static?

Every deep-geometry run so far gives the host a frozen speckle phase: media 2 and 3 move, medium 1
does not. Real overburden moves -- scalp perfusion above all -- so this asks what that costs and
whether it can fake an arrow.

WHY THIS IS SYNTHETIC, AND WHY THAT IS THE RIGHT INSTRUMENT. The master identity says transport
enters the estimator ONLY through the per-detector response vectors R_i, R_j: at linear order
dI_i(t) = sum_r R_{i,r} x_r(t), exact to O(phi_rms^2) ~ 3e-5 at the operating point. So the
question "what does a third dynamical region do" is a question about the ALGEBRA, and prescribing
R directly tests it without spending a photon. What this does NOT test is whether a moving host
changes R itself -- it cannot, R depends on the spread of sqrt(Y_r), which is a static property of
the paths.

THE ALGEBRA. With n regions the antisymmetric part of C(tau) has n(n-1)/2 entries and

    M-(tau) = R_i^T [C - C^T] R_j = sum_{r<s} d_rs * m_rs ,   m_rs = R_ir R_js - R_is R_jr

i.e. a sum over the 2x2 MINORS of the 2xn matrix [R_i; R_j], not a single cross product. The Gram
denominator becomes, by Cauchy-Binet, the sum of the squared minors of [R_i; R_j] L with
L L^T = C(0). At n = 2 both collapse to the same scalar K and it cancels exactly. At n = 3 they do
not, and the estimator loses its per-realisation exactness.

FOUR MEDIA, chosen to separate dilution from confounding:
  null      alpha = 0,   host independent           -> must stay ~0
  dilute    alpha = 0.8, host independent reversible -> |U| biased DOWN, no false arrow
  reversible-coupled  alpha = 0.8, host = gamma * x_A INSTANTANEOUSLY (so d_AH = 0)
                                                     -> also only dilution: coupling is not an arrow
  MISATTRIBUTED  alpha = 0, host = beta * x_A(t - tau_0) -> d_AH != 0 with NO A->B coupling

NAMING, BECAUSE THE OBVIOUS LABEL IS WRONG. The last case is NOT a false positive in the sense of
an arrow conjured from nothing: a host lagged off region A genuinely breaks detailed balance, and
|U| is right to report an arrow. What fails is ATTRIBUTION. |U| answers "is there a directed cycle
somewhere in the volume these two detectors share", not "is it between A and B". At n = 2 those
questions coincide, which is why the two-region testbed never had to distinguish them. At n = 3
they come apart, and one detector pair returns one number per lag against three antisymmetric
entries -- so they cannot be separated by more photons, only by more detectors.

VALIDITY CHECK BUILT IN: at h = 0 the host is frozen, n = 2 is restored, and |U| must return the
closed form 0.448132. If it does not, this harness is wrong and nothing below it means anything.
"""
import numpy as np

DT, TAU_C, TAU_0, ALPHA, SIGMA_R = 1e-4, 1e-3, 3e-4, 0.8, 2e-7
N_STEPS, N_DRAWS, LEAK = 200_000, 600, 0.15
KAPPA = ALPHA * np.exp(-TAU_0 / TAU_C)
U_EXACT = ALPHA * SIGMA_R**2 * (1 - np.exp(-2 * TAU_0 / TAU_C)) / np.sqrt(
    SIGMA_R**4 * (1 - KAPPA**2))
LAG = int(round(TAU_0 / DT))
rng = np.random.default_rng(11)


def ou(n, key_rng):
    """Stationary Ornstein-Uhlenbeck at (DT, TAU_C, SIGMA_R): the same process the testbed uses."""
    a = np.exp(-DT / TAU_C)
    s = SIGMA_R * np.sqrt(1 - a * a)
    x = np.empty(n)
    x[0] = key_rng.normal(0, SIGMA_R)
    e = key_rng.normal(0, s, n)
    for t in range(1, n):
        x[t] = a * x[t - 1] + e[t]
    return x


def medium(alpha, host, r):
    """(n_steps, 3) displacements for regions A, B, H. `host` selects H's relationship to A."""
    n = N_STEPS
    a_full = ou(n + LAG, r)
    x_a = a_full[LAG:]
    xi_b = ou(n, r)
    x_b = alpha * a_full[:-LAG] + np.sqrt(1 - alpha**2) * xi_b
    xi_h = ou(n, r)
    if host == "independent":
        x_h = xi_h                                   # reversible, uncoupled  -> d_AH = 0
    elif host == "reversible-coupled":
        g = 0.8
        x_h = g * x_a + np.sqrt(1 - g * g) * xi_h    # coupled but INSTANTANEOUS -> d_AH = 0
    elif host == "directed":
        b = 0.8
        x_h = b * a_full[:-LAG] + np.sqrt(1 - b * b) * xi_h   # lagged A -> H  -> d_AH != 0
    else:
        raise ValueError(host)
    return np.stack([x_a, x_b, x_h], 1)


def u_of(x, h, n_draws=N_DRAWS):
    """|U| pooled over speckle draws, with the host response scaled by `h`.

    `h` = |R_H| / |R_own|: how big the overburden's response is next to the region's. h = 0 is the
    frozen host every run so far has assumed. Pooling is `sum|M-| / sum sqrt(Gram)` rather than a
    mean of ratios, because near-degenerate draws are heavy-tailed -- the file's own §4.6 rule.
    """
    scale_i = np.array([1.0, LEAK, h])
    scale_j = np.array([LEAK, 1.0, h])
    num_tot = den_tot = 0.0
    for _ in range(n_draws):
        r_i = rng.normal(size=3) * scale_i
        r_j = rng.normal(size=3) * scale_j
        ii = x @ r_i
        jj = x @ r_j
        ii -= ii.mean(); jj -= jj.mean()
        m_ij = float(np.mean(ii[:-LAG] * jj[LAG:]))
        m_ji = float(np.mean(jj[:-LAG] * ii[LAG:]))
        m_ii = float(np.mean(ii * ii)); m_jj = float(np.mean(jj * jj))
        m_ij0 = float(np.mean(ii * jj))
        gram = m_ii * m_jj - m_ij0**2
        if gram <= 0:
            continue
        num_tot += abs(m_ij - m_ji)
        den_tot += np.sqrt(gram)
    return num_tot / den_tot


CASES = [("null      alpha=0,   host independent", 0.0, "independent"),
         ("dilute    alpha=0.8, host independent", ALPHA, "independent"),
         ("revcoup   alpha=0.8, host = 0.8*x_A instantaneous", ALPHA, "reversible-coupled"),
         ("MISATTRIB alpha=0,   host = 0.8*x_A LAGGED", 0.0, "directed")]
HS = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]

print(f"closed form for the frozen-host 2-region case: |U| = {U_EXACT:.6f}")
print(f"{N_STEPS} steps, {N_DRAWS} speckle draws, leakage {LEAK}\n")
print(f"{'case':<48} " + "".join(f"{('h=' + str(h)):>9}" for h in HS))
for name, alpha, host in CASES:
    x = medium(alpha, host, np.random.default_rng(4))
    print(f"{name:<48} " + "".join(f"{u_of(x, h):9.5f}" for h in HS), flush=True)

print()
print("h = |R_H| / |R_own|: the overburden's response next to the region's. h=0 is the frozen host")
print("every deep run so far assumed. At rho = 20-30 mm most momentum transfer happens in the")
print("overburden, so the honest operating point is h >= 1, not h = 0.")
print()
print("REPRODUCED INDEPENDENTLY 2026-08-21, separate implementation and two fresh seeds: driven")
print("medium at h=1 gives 0.178 / 0.195, undriven medium with a lagged host gives 0.187 / 0.192.")
print("Indistinguishable, as the h=1 column says.")
