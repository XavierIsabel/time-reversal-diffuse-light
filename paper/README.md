# The results in numbers

The detail behind the top-level README. The argument and every limit are in [paper.md](paper.md). Figures are in `figures/`, and the scripts are in `../verification/`.

## What it shows

**1. The estimator holds on real transport, and burial costs nothing.** Four optical depths, with per-region momentum transfer from 0.1 to 47, all land on the closed form.

![The recovered asymmetry stays on the value fixed by the medium alone, from near-ballistic to fully diffusive transport](figures/fig-real-transport.png)

Buried regions at 5–25 mm separation (`plot_deep.py`, from `../verification/data/deep_sweep.json`):

![Recovered asymmetry against source–detector separation with buried regions, and scattering events per detected photon](figures/fig-deep-geometry.png)

 The near-ballistic point works with 17 and 7 detected photons. With the regions buried and read at clinical separations, the deviations stay in the same unexplained 1–2% band. The simulated scattering-event counts (282 to 1252 per detected photon) match the textbook differential pathlength factor to within 6%.

**2. A flow phantom recovers an imposed speed.** Here the asymmetry comes from geometry and speed, so the lag is a number the estimator cannot invent. At tissue scattering (μ_s′ = 1/mm) the fitted lag gives 13,550 mm/s against an imposed 13,333 mm/s (+1.6%), and the fit improves with more scattering.

![Recovered lag against detector separation in the flow phantom, linear as required](figures/fig-flow-phantom.png)

**3. g₁ cannot see the driven part at all.** In the test medium the per-region motion statistics do not depend on the driven fraction α. So g₁ moves by 0.0000% from α = 0 to 0.95, while `|U|` tracks its closed form to 0.8%. A reversible flow inflates the fitted Brownian coefficient 1.92× but cannot fake the arrow.

![g₁ flat across the driven fraction while the two-detector estimator follows its closed form](figures/fig-brownian-vs-driven.png)

**4. The direction is recoverable when the two regions differ in decorrelation time.** With identical regions it is a coin flip. A 10% difference gives 80% recovery.

## Where it stops

**The frozen carrier.** The estimator is exact for one fixed speckle pattern. In living tissue the host above and around the regions moves, so the pattern drifts. Frozen carrier and linear phase turn out to be one condition, because speckle decorrelates when the accumulated phase reaches about 1 rad. A real DCS instrument works on the far side of it. Its signal *is* that decorrelation.

**The escape route, tested.** A single detector, using ordinal-pattern entropy production, is not limited by the linear phase, and DCS at ρ = 25 mm sits inside its window. It was put on real transport.

- With a frozen carrier it works: 3.1–4.3σ across φ = 0.056–2.8, no photon floor down to 8 detected photons, and 4.8σ at ρ = 20 mm with 1224 scattering events per detected photon.
- With a moving carrier it returns zero at every τ_H tested, under two independent carrier models. The windowed mitigation recovers −0.8σ.
- The reason is the same as for the two-detector route. The quadratic term it relies on has zero mean over speckle phases, so it averages away at the same √(τ_H/T) rate.

![Signal against host carrier decorrelation time. Both routes keep their full value only with a frozen carrier](figures/fig-epr-carrier.png)

**The quantity behind both failures.** At ρ = 20 mm the static host carries 17.4× the momentum transfer of the region of interest. The region supplies about 5.7% of a detected photon's accumulated phase, and that share falls as the separation grows.

## Where every number comes from

All transport was computed with `jtissue` (W. Boucher), branch `feat/irreversibility`. Its code is not included. Everything downstream of transport is here, with the results frozen as JSON, so the figures can be checked without `jtissue`.

| Paper section | Script | Frozen result | Runs without `jtissue` |
|---|---|---|---|
| §2 estimator, linear regime, null | `verify_estimator.py`, `verify2.py`, `verify3.py`, `verify4.py` | printed | yes |
| §4.1 optical-depth sweep | transport in `jtissue` (`examples/irreversibility_sweep.py`); figure by `plot_all.py` | numbers in `plot_all.py`, `gram_real_transport.log` | figure yes, transport no |
| §4.1b buried regions, clinical ρ | transport in `jtissue` (`examples/irreversibility_deep.py`); `dpf_crosscheck.py`, `leakage_conditioning.py` | `data/deep_sweep.json`, `data/leak_10.json`; figure by `plot_deep.py` | figure and checks yes, transport no |
| §4.1b / §5 event counts | `count_events.py` | `count_events.json` | **no**, imports `jtissue` |
| §4.2 flow phantom | transport in `jtissue` (`examples/irreversibility_flow_phantom.py`); figure by `plot_all.py` | numbers in `plot_all.py` | figure yes |
| §4.3 direction | `direction_test.py`, `tau_threshold.py`, `curve.py`, `plot_curve.py` | `direction_test.json`, `tau_threshold.json`, `curve.json` | yes |
| §4.4 g₁ blindness, flow | `brownian_vs_driven.py`, `drift_test.py` | `brownian_vs_driven.json`, `drift_test.json` | yes |
| §4.5 specificity | `driven_region.py` | `driven_region.json` | yes |
| §5 phase regime (φ = 1.18 rad, 131×) | `phase_regime.py` | printed | yes |
| §5 moving overburden | `moving_overburden.py`, `brownian_overburden.py`, write-up in `OVERBURDEN.md` | `moving_overburden.json`, `brownian_overburden.json` | yes |
| §7 single detector, synthetic | `single_detector.py`, figure by `plot_all.py` | `single_detector.json` | yes |
| §8 ordinal EPR on real transport | `epr_real_transport.py`, `epr_estimator_check.py`, `epr_axis_check.py`, `plot_epr.py`, write-up in `EPR-REAL-TRANSPORT.md` | `epr_*.json`, console logs in `runs/` | figures and checks yes; replay yes, from the transport outputs in `data/epr_transport_*.npz` |
| §8 envelope route | `envelope_route.py`, `envelope_snr.py` | `envelope_route.json` | yes |

## Run the checks

You need Python 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/XavierIsabel/time-reversal-diffuse-light
cd time-reversal-diffuse-light
uv sync
cd verification
uv run python verify_estimator.py      # the estimator against the closed form, pure numpy
uv run python phase_regime.py          # where the testbed and a DCS instrument sit in phase
uv run python plot_all.py              # remake the paper's four main figures into paper/figures
uv run python plot_epr.py              # remake the four EPR figures from the frozen JSON
uv run python plot_deep.py             # the buried-region sweep, from data/deep_sweep.json
uv run python epr_real_transport.py stage1 --npz data/epr_transport_balanced_rho10.npz --draws 24
```

Scripts that write a result overwrite the frozen JSON next to them, so a run can be compared with `git diff`. Most finish in seconds to a few minutes; the heavier sweeps take 10–15 minutes and `curve.py` longer.

**Checked on 2026-12-22 in a clean `uv` environment** (Python 3.12, numpy, scipy, matplotlib):

- 23 of 26 scripts, plus `epr_real_transport.py gram`, ran to completion.
- Their JSON matches the frozen files exactly, except the singular coin-flip controls of `direction_test.py` and `tau_threshold.py` (condition number ~10¹⁶). There the count moves with floating-point noise (28/50 instead of 25/50), and every well-conditioned row matches.
- The regenerated figures match the committed ones.
- With the transport outputs now in `data/`, `plot_deep.py` runs, and `epr_real_transport.py stage1` on `data/epr_transport_balanced_rho10.npz` (24 draws) reproduces every number in `epr_stage1_balanced.json` exactly. The other EPR stages use the same loader and were not rerun.
- `count_events.py` needs `jtissue` and JAX. `curve.py` did not finish within 15 minutes and was not checked.

## Limits

Two dynamical regions with rigid, fully correlated motion. A static host in every transport run. Linear order in the displacement for the two-detector route. No shot or read noise. The 1–2% residual on real transport is unexplained. `fig-brownian-vs-driven.png` has no plotting script; its numbers are in `brownian_vs_driven.json` and §4.4. The three `setup-*.png` views are rendered by `jtissue` (`examples/irreversibility_setup_view.py`).

