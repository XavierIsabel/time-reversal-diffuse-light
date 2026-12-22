"""Independent numerical check of the estimator derivation (paper §2).

Implements the measurement chain STRAIGHT FROM THE SPEC TEXT -- full |E|^2, no linearisation,
no reuse of the derivation's own algebra -- and tests the derivation's predictions against it.
Pure numpy. Touches nothing in jtissue.

    E_i(t) = sum_{p in i} sqrt(w_p) exp( i[ psi_p + sum_r sqrt(Y_{r,p}) k0 sqrt(2/3) x_r(t) ] )
    I_i(t) = |E_i(t)|^2
"""
import numpy as np

# ---------------------------------------------------------------- medium (matches dynamics.py)
DT, TAU_C, TAU_0, ALPHA, SIGMA_R = 1e-4, 1e-3, 3e-4, 0.8, 2e-7
K0 = 2 * np.pi * 1.4 / (785e-6)
LAG = int(round(TAU_0 / DT))            # tau* = tau_0, in steps
N_STEPS = 100_000
N_PH = 120                              # photons per detector
N_DRAWS = 60
CHUNK = 20_000


def ou(rng, n, sigma):
    rho = np.exp(-DT / TAU_C)
    w = rng.normal(size=n) * sigma * np.sqrt(1 - rho**2)
    x = np.empty(n)
    x[0] = rng.normal() * sigma
    for k in range(1, n):               # explicit; n is small enough
        x[k] = rho * x[k - 1] + w[k]
    return x


def ou_fast(rng, n, sigma):
    """lfilter-free AR(1) via cumulative trick is awkward; use scipy-free direct loop on chunks."""
    rho = np.exp(-DT / TAU_C)
    w = rng.normal(size=n) * sigma * np.sqrt(1 - rho**2)
    w[0] = rng.normal() * sigma
    x = np.empty(n)
    acc = 0.0
    for k in range(n):
        acc = rho * acc + w[k] if k else w[0]
        x[k] = acc
    return x


def coupled_regions(rng, n, alpha, sigma=SIGMA_R):
    """x_A stationary OU; x_B(t) = alpha*x_A(t-tau_0) + sqrt(1-alpha^2)*xi(t)."""
    a = ou_fast(rng, n + LAG, sigma)
    xi = ou_fast(rng, n, sigma)
    x_a = a[LAG:]
    x_b = alpha * a[:-LAG] + np.sqrt(1 - alpha**2) * xi
    return x_a, x_b


# ---------------------------------------------------------------- detectors (synthetic tallies)
def photon_sets(rng, y_own=12.0, leak=0.20, spread=0.55):
    """Two disjoint photon sets. Detector i is A-dominant, j is B-dominant, with realistic
    per-photon spread in Y (the spread, not the mean, is what drives the response)."""
    def one(y_a_mean, y_b_mean):
        w = rng.lognormal(0.0, 0.7, N_PH)
        y_a = y_a_mean * np.exp(rng.normal(0, spread, N_PH))
        y_b = y_b_mean * np.exp(rng.normal(0, spread, N_PH))
        return w, y_a, y_b
    wi, yia, yib = one(y_own, y_own * leak)
    wj, yja, yjb = one(y_own * leak, y_own)
    return (wi, yia, yib), (wj, yja, yjb)


def intensity(det, psi, x_a, x_b):
    """|E|^2 from the spec, exactly. Chunked over time."""
    w, y_a, y_b = det
    amp = np.sqrt(w) * np.exp(1j * psi)                  # (P,)
    b_a = np.sqrt(2 / 3) * K0 * np.sqrt(y_a)             # (P,) rad/mm
    b_b = np.sqrt(2 / 3) * K0 * np.sqrt(y_b)
    out = np.empty(len(x_a))
    for s in range(0, len(x_a), CHUNK):
        e = slice(s, min(s + CHUNK, len(x_a)))
        ph = np.outer(x_a[e], b_a) + np.outer(x_b[e], b_b)   # (T,P)
        out[e] = np.abs((np.exp(1j * ph) * amp).sum(axis=1)) ** 2
    return out


def xcorr(u, v, lag):
    """<du(t) dv(t+lag)>_t"""
    du, dv = u - u.mean(), v - v.mean()
    return float(np.mean(du[:len(du) - lag] * dv[lag:])) if lag else float(np.mean(du * dv))


# ---------------------------------------------------------------- analytic targets
kappa = ALPHA * np.exp(-TAU_0 / TAU_C)
det_S = SIGMA_R**4 * (1 - kappa**2)
D_tau = ALPHA * SIGMA_R**2 * (1 - np.exp(-2 * TAU_0 / TAU_C))
U_pred = D_tau / np.sqrt(det_S)
A_true = D_tau / (2 * SIGMA_R**2 * kappa)


def G(det):
    """G_rs = 2[ W*sum_p w_p b_r b_s - (sum w b_r)(sum w b_s) ], from the derivation Sec 2.2."""
    w, y_a, y_b = det
    b = np.stack([np.sqrt(2 / 3) * K0 * np.sqrt(y_a), np.sqrt(2 / 3) * K0 * np.sqrt(y_b)])
    W = w.sum()
    M = (b * w) @ b.T
    m = (b * w).sum(axis=1)
    return 2 * (W * M - np.outer(m, m))


def run(alpha=ALPHA, sigma=SIGMA_R, seed=0, n_draws=N_DRAWS, swap=False):
    rng = np.random.default_rng(seed)
    det_i, det_j = photon_sets(rng)
    if swap:                                   # the A<->B mirror of Sec 7.1
        det_i = (det_i[0], det_i[2], det_i[1])
        det_j = (det_j[0], det_j[2], det_j[1])
    x_a, x_b = coupled_regions(rng, N_STEPS, alpha, sigma)
    rows = []
    for d in range(n_draws):
        pr = np.random.default_rng(10_000 + d)
        Ii = intensity(det_i, pr.uniform(0, 2 * np.pi, N_PH), x_a, x_b)
        Ij = intensity(det_j, pr.uniform(0, 2 * np.pi, N_PH), x_a, x_b)
        cij_t, cji_t = xcorr(Ii, Ij, LAG), xcorr(Ij, Ii, LAG)
        cij_0, cji_0 = xcorr(Ii, Ij, 0), xcorr(Ij, Ii, 0)
        cii_0, cjj_0 = xcorr(Ii, Ii, 0), xcorr(Ij, Ij, 0)
        N_ = cij_t - cji_t
        Den = cij_0 + cji_0
        gram = cii_0 * cjj_0 - 0.25 * Den**2
        rows.append(dict(
            U=N_ / np.sqrt(gram) if gram > 0 else np.nan,          # this derivation
            R4=N_ / np.sqrt(cii_0 * cjj_0),                        # candidate #4
            Rold=N_ / Den if Den != 0 else np.nan,                 # current normalisation
            N=N_, Den=Den, gram=gram))
    return det_i, det_j, (x_a, x_b), rows


def report(tag, rows, key, expect=None):
    v = np.array([r[key] for r in rows], float)
    pos = int((v > 0).sum())
    s = (f"  {tag:<34s} median {np.nanmedian(v):+10.4f}  |med| {abs(np.nanmedian(v)):9.4f}  "
         f"sd {np.nanstd(v):9.4f}  pos {pos}/{len(v)}")
    if expect is not None:
        s += f"   [predicted |.| = {expect:.4f}]"
    print(s)
    return v


if __name__ == "__main__":
    print(f"kappa={kappa:.6f}  det_S={det_S:.4e}  D(tau*)={D_tau:.4e}")
    print(f"PREDICTIONS:  |U(tau*)| = {U_pred:.6f}    A_true(tau*) = {A_true:.6f}")
    print(f"              A = U * sqrt(1-k^2)/(2k) = U * {np.sqrt(1-kappa**2)/(2*kappa):.6f}\n")

    det_i, det_j, x, rows = run()
    Gi, Gj = G(det_i), G(det_j)
    print(f"G_i =\n{Gi}\nG_j =\n{Gj}")
    Jm = np.array([[0.0, 1.0], [-1.0, 0.0]])
    Sm = SIGMA_R**2 * np.array([[1.0, kappa], [kappa, 1.0]])
    Lam = np.trace(Gi @ Jm @ Gj @ Sm)
    EK2 = np.trace(Gi @ (np.array([[Gj[1, 1], -Gj[0, 1]], [-Gj[1, 0], Gj[0, 0]]])))
    GSGS = np.trace(Gi @ Sm @ Gj @ Sm)
    r = Lam / np.sqrt(EK2 * GSGS)
    print(f"\n  Lambda = {Lam:.4e}   E[K^2] = {EK2:.4e}   tr(GSGS) = {GSGS:.4e}")
    print(f"  r = {r:+.4f}  ->  predicted P(sign>0) for N*Den = {0.5 + np.arcsin(np.clip(r,-1,1))/np.pi:.4f}"
          f"  = {(0.5 + np.arcsin(np.clip(r,-1,1))/np.pi)*len(rows):.1f}/{len(rows)}\n")

    print("TEST (alpha=0.8, sigma_r=2e-7):")
    U = report("U  (this derivation)", rows, "U", U_pred)
    report("R4 (candidate #4)", rows, "R4")
    report("Rold (current normalisation)", rows, "Rold")
    report("N   (numerator alone)", rows, "N")
    report("Den (denominator alone)", rows, "Den")
    print(f"\n  |U| relative scatter: {np.nanstd(np.abs(U))/np.nanmean(np.abs(U))*100:.3f}%"
          f"   |U| mean {np.nanmean(np.abs(U)):.6f} vs predicted {U_pred:.6f}"
          f"   ({(np.nanmean(np.abs(U))/U_pred-1)*100:+.3f}%)")
    A_meas = np.nanmean(np.abs(U)) * np.sqrt(1-kappa**2)/(2*kappa)
    print(f"  ==> A(tau*) = {A_meas:.6f}   ground truth {A_true:.6f}   ({(A_meas/A_true-1)*100:+.3f}%)")
