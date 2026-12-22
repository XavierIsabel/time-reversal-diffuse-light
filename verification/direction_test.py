"""Can a MORE TISSUE-LIKE medium keep the direction?

Sec 7 says the arrow is lost because the two regions are statistical identical twins: with
C_AA(tau) == C_BB(tau) the map "swap which region each detector watches" preserves every
time-symmetric observable and flips the sign of the antisymmetric part.

Sec 7.2 route 1 claimed "different sigma_r OR different tau_c" lifts it. Counting the measurable
tau-shapes says that is HALF WRONG, and this script tests it:

  C_ii(tau) = A_iA^2 C_AA(tau) + A_iB^2 C_BB(tau) + 2 A_iA A_iB h(tau),  h = (C_AB + C_BA)/2

To separate A_iA^2 from A_iB^2 the three basis functions must be linearly INDEPENDENT in tau.
  * different sigma, same tau_c  ->  C_AA and C_BB are PROPORTIONAL. Only 2 shapes. Degenerate.
  * different tau_c              ->  3 independent shapes. Resolvable.
So the regions must differ in their DYNAMICS IN TIME, not merely in amplitude -- which is exactly
what distinguishes real tissue compartments, and is the basis of DCS in the first place.

Medium (generalised from dynamics.coupled_regions):
    x_A : OU(tau_cA, sigma_A)
    x_B(t) = alpha (sigma_B/sigma_A) x_A(t - tau_0) + sqrt(1-alpha^2) xi(t),  xi : OU(tau_cB, sigma_B)
    C_AA(tau) = sigma_A^2 e_A(tau)
    C_BB(tau) = alpha^2 sigma_B^2 e_A(tau) + (1-alpha^2) sigma_B^2 e_B(tau)
    C_AB(tau) = alpha sigma_A sigma_B e_A(tau - tau_0)
    C_BA(tau) = alpha sigma_A sigma_B e_A(tau + tau_0)
with e_X(tau) = exp(-|tau|/tau_cX).

Estimator under test (full sign recovery, no ensemble average):
  1. least-squares fit C_ii(tau) over many lags -> (A_iA^2, A_iB^2, A_iA A_iB);  same for jj
  2. fit [C_ij(tau)+C_ji(tau)]/2                -> (P_AA, P_BB, S2)
  3. fix A_i's global sign by A_iA > 0; sgn(A_jA) = sgn(P_AA) then fixes A_j
  4. K = A_iA A_jB - A_iB A_jA   -- WITH ITS SIGN
  5. D_hat(tau*) = [C_ij(tau*) - C_ji(tau*)] / K
Success = D_hat has the right sign AND the right magnitude, every draw.
"""
import json
import numpy as np
import verify_estimator as V

DT, TAU_0, ALPHA = V.DT, V.TAU_0, V.ALPHA
LAG = V.LAG
N_STEPS = 100_000
N_PH = 100
N_DRAWS = 60
FIT_LAGS = np.arange(0, 14)          # 0 .. 1.3 ms, spans the tau_0 window and beyond


def ou(rng, n, sigma, tau_c):
    rho = np.exp(-DT / tau_c)
    w = rng.normal(size=n) * sigma * np.sqrt(1 - rho**2)
    w[0] = rng.normal() * sigma
    x = np.empty(n)
    acc = 0.0
    for k in range(n):
        acc = rho * acc + w[k] if k else w[0]
        x[k] = acc
    return x


def medium(rng, n, sa, sb, tca, tcb, alpha=ALPHA):
    a = ou(rng, n + LAG, sa, tca)
    xi = ou(rng, n, sb, tcb)
    x_a = a[LAG:]
    x_b = alpha * (sb / sa) * a[:-LAG] + np.sqrt(1 - alpha**2) * xi
    return x_a, x_b


def basis(lags_s, sa, sb, tca, tcb, alpha=ALPHA):
    """(C_AA, C_BB, h) and D, all in closed form, at the given lags in seconds."""
    eA = lambda t: np.exp(-np.abs(t) / tca)
    eB = lambda t: np.exp(-np.abs(t) / tcb)
    c_aa = sa**2 * eA(lags_s)
    c_bb = alpha**2 * sb**2 * eA(lags_s) + (1 - alpha**2) * sb**2 * eB(lags_s)
    c_ab = alpha * sa * sb * eA(lags_s - TAU_0)
    c_ba = alpha * sa * sb * eA(lags_s + TAU_0)
    return c_aa, c_bb, 0.5 * (c_ab + c_ba), c_ab - c_ba


def solve3(meas, M):
    """Least squares for the three coefficients against the basis matrix M (n_lags x 3)."""
    return np.linalg.lstsq(M, meas, rcond=None)[0]


def run(tag, sa, sb, tca, tcb, leak, n_draws=N_DRAWS, seed=3):
    rng = np.random.default_rng(seed)
    V.N_PH = N_PH
    det_i, det_j = V.photon_sets(rng, leak=leak)
    x_a, x_b = medium(rng, N_STEPS, sa, sb, tca, tcb)

    lags_s = FIT_LAGS * DT
    c_aa, c_bb, h, dvec = basis(lags_s, sa, sb, tca, tcb)
    M = np.stack([c_aa, c_bb, 2.0 * h], axis=1)          # for C_ii / C_jj
    Mx = np.stack([c_aa, c_bb, h], axis=1)               # for (C_ij + C_ji)/2
    d_true = float(basis(np.array([LAG * DT]), sa, sb, tca, tcb)[3][0])

    ok, dh, cond = 0, [], np.linalg.cond(M)
    for d in range(n_draws):
        pr = np.random.default_rng(300_000 + d)
        Ii = V.intensity(det_i, pr.uniform(0, 2 * np.pi, N_PH), x_a, x_b)
        Ij = V.intensity(det_j, pr.uniform(0, 2 * np.pi, N_PH), x_a, x_b)

        cii = np.array([V.xcorr(Ii, Ii, L) for L in FIT_LAGS])
        cjj = np.array([V.xcorr(Ij, Ij, L) for L in FIT_LAGS])
        sym = np.array([0.5 * (V.xcorr(Ii, Ij, L) + V.xcorr(Ij, Ii, L)) for L in FIT_LAGS])

        aiA2, aiB2, piAB = solve3(cii, M)
        ajA2, ajB2, pjAB = solve3(cjj, M)
        pAA, pBB, s2 = solve3(sym, Mx)
        if min(aiA2, aiB2, ajA2, ajB2) <= 0:
            continue
        # global sign of A_i fixed by A_iA > 0; sgn(A_jA) then follows from sgn(P_AA)
        AiA, AiB = np.sqrt(aiA2), np.sign(piAB) * np.sqrt(aiB2)
        sj = np.sign(pAA) if pAA != 0 else 1.0
        AjA, AjB = sj * np.sqrt(ajA2), sj * np.sign(pjAB) * np.sqrt(ajB2)
        K = AiA * AjB - AiB * AjA
        if K == 0:
            continue
        num = V.xcorr(Ii, Ij, LAG) - V.xcorr(Ij, Ii, LAG)
        est = num / K
        dh.append(est)
        ok += int(np.sign(est) == np.sign(d_true))

    dh = np.array(dh)
    res = dict(tag=tag, n=len(dh), cond=float(cond), d_true=d_true,
               correct=ok, frac=ok / max(len(dh), 1),
               d_med=float(np.median(dh)), d_ratio=float(np.median(dh) / d_true),
               d_sd_rel=float(np.std(dh) / abs(np.median(dh))))
    print(f"{tag:<46s} n={res['n']:3d}  sign correct {ok:3d}/{res['n']:<3d} "
          f"({res['frac']*100:5.1f}%)  D_hat/D_true (median) {res['d_ratio']:+.4f}  "
          f"spread {res['d_sd_rel']*100:.1f}%  cond(M)={cond:.1e}", flush=True)
    return res


if __name__ == "__main__":
    s = V.SIGMA_R
    print("Sign-recovery test. 'sign correct' should be ~50% when the regions are "
          "indistinguishable in TIME, ~100% when they are not.\n")
    out = []
    out.append(run("1. identical twins (control)",        s, s,      1e-3, 1e-3, 0.20))
    out.append(run("2. different sigma only  (sB = 2 sA)", s, 2 * s, 1e-3, 1e-3, 0.20))
    out.append(run("3. different tau_c  (4x)",             s, s,     1e-3, 4e-3, 0.20))
    out.append(run("4. different tau_c, heavy leakage 0.7", s, s,    1e-3, 4e-3, 0.70))
    out.append(run("5. different tau_c, extreme leak 0.95", s, s,    1e-3, 4e-3, 0.95))
    json.dump(out, open("direction_test.json", "w"), indent=1)
    print("\nwrote direction_test.json")
