# time-reversal-diffuse-light

**Does the arrow of time in a tissue's motion survive diffuse light? Yes. Can it be measured in a living body this way? Not as it stands.**

![The recovered asymmetry stays on the value fixed by the medium alone, from near-ballistic to fully diffusive transport](figures/fig-real-transport.png)

Living tissue is driven, so its motion looks different played backwards. Diffuse correlation spectroscopy cannot see that, because a single detector's autocorrelation is even in time. Two detectors can. This repository is a draft paper and its checks. They show that the asymmetry survives strong multiple scattering and that a closed-form estimator recovers it exactly, per speckle realisation.

- **It survives transport.** On real Monte Carlo transport `|U|` lands within 3% of 0.448132, a value fixed by the medium before any photon is launched, at every optical depth. Buried under 1.5–4.2 mm of static tissue and read at ρ = 5–20 mm, it stays within −2.14% to +0.70%.
- **It cannot be measured in vivo as it stands.** Every result assumes the host's speckle phase is frozen. Real tissue's background motion (Brownian motion and blood flow) decorrelates it. A DCS instrument at ρ = 25 mm operates at φ ≈ 1.18 rad, 131× the testbed's phase and past the point where the frozen-carrier condition breaks.
- **The tested escape routes failed.** The single-detector ordinal-EPR route, put on real transport, returns zero at every carrier decorrelation time tested. At τ_H = 60 ms, where `|U|` still keeps 5.3%, it keeps nothing. The windowed mitigation recovers −0.8σ.

This is a draft, not a preprint, and it has not been peer reviewed. It has **not yet been cross-checked** against Li, Miao & Tong, *JOSA A* 43(7), 1125 (2026), the published dynamic electric-field Monte Carlo, which is paywalled and has not been read.

## The idea

A stationary signal's autocorrelation obeys C(τ) = C(−τ). So DCS, DWS and SCOS, which all measure an autocorrelation, cannot report whether a motion runs forward or backward. Two detectors give two cross-correlations, M_ij(τ) and M_ji(τ). They differ exactly when the motion has a direction.

The question is whether that difference survives thousands of scattering events, since averaging over paths is exactly what symmetrises. Linearising the detected intensity in the scatterer displacement gives the answer. Transport enters only through one response vector per detector. It can multiply the medium's asymmetry by one random number, the cross product of the two vectors, and it can do nothing else. The zero-lag correlations reconstruct that same number, so it divides out.

```
U(τ) = [M_ij(τ) − M_ji(τ)] / √( M_ii(0)·M_jj(0) − M_ij(0)² ) = ±[C_AB(τ) − C_BA(τ)] / √(det S)
```

- M_ij(τ) is the cross-correlation of detector i's intensity with detector j's, at lag τ.
- C_AB(τ) is the correlation of region A's displacement with region B's. Its antisymmetric part is the arrow of time.
- S = C(0) is the zero-lag displacement covariance of the two regions.

The sign is lost (a symmetry, not noise). The magnitude is exact for each speckle realisation.

## What it shows

**1. The estimator holds on real transport, and burial costs nothing.** Four optical depths, with per-region momentum transfer from 0.1 to 47, all land on the closed form (figure above). The near-ballistic point works with 17 and 7 detected photons. With the regions buried and read at clinical separations, the deviations stay in the same unexplained 1–2% band. The simulated scattering-event counts (282 to 1252 per detected photon) match the textbook differential pathlength factor to within 6%.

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

## Open questions

These are directions, not results. None of them has been tested here.

- **Measure the field instead of the intensity.** A reference arm (interferometric or heterodyne detection) records the field's phase. The reference steadies the measurement, not the tissue, so the host's speckle phase still drifts. But with the field it may be possible to track that drift over time, estimate the background motion and remove it, instead of needing the host frozen. Whether that escapes the moving-carrier limit is open.
- **Reduce the host's share of the phase.** Path-length gating on the optical path length the transport already records, or a short-separation reference channel.
- **The envelope/mobility route** (`verification/envelope_route.py`), the one candidate not yet tested on transport. It has toy-model support only and needs its own derivation.
- **More detectors than moving compartments.** With three or more, one detector pair cannot say where the arrow lies.
- **The cross-check.** Reproduce `U` on the independent transport code of Li, Miao & Tong once the paper has been read.
- **Two literatures not yet searched.** XPCS two-time correlation functions, and NMR/MRI diffusion-correlation methods.

## Where every number comes from

All transport was computed with `jtissue` (W. Boucher), branch `feat/irreversibility`. Its code is not included. Everything downstream of transport is here, with the results frozen as JSON, so the figures can be checked without `jtissue`.

| Paper section | Script | Frozen result | Runs without `jtissue` |
|---|---|---|---|
| §2 estimator, linear regime, null | `verify_estimator.py`, `verify2.py`, `verify3.py`, `verify4.py` | printed | yes |
| §4.1 optical-depth sweep | transport in `jtissue` (`examples/irreversibility_sweep.py`); figure by `plot_all.py` | numbers in `plot_all.py`, `gram_real_transport.log` | figure yes, transport no |
| §4.1b buried regions, clinical ρ | transport in `jtissue` (`examples/irreversibility_deep.py`); `dpf_crosscheck.py`, `leakage_conditioning.py` | `data/leak_10.json`, numbers in the paper's table | checks yes, transport no |
| §4.1b / §5 event counts | `count_events.py` | `count_events.json` | **no**, imports `jtissue` |
| §4.2 flow phantom | transport in `jtissue` (`examples/irreversibility_flow_phantom.py`); figure by `plot_all.py` | numbers in `plot_all.py` | figure yes |
| §4.3 direction | `direction_test.py`, `tau_threshold.py`, `curve.py`, `plot_curve.py` | `direction_test.json`, `tau_threshold.json`, `curve.json` | yes |
| §4.4 g₁ blindness, flow | `brownian_vs_driven.py`, `drift_test.py` | `brownian_vs_driven.json`, `drift_test.json` | yes |
| §4.5 specificity | `driven_region.py` | `driven_region.json` | yes |
| §5 phase regime (φ = 1.18 rad, 131×) | `phase_regime.py` | printed | yes |
| §5 moving overburden | `moving_overburden.py`, `brownian_overburden.py`, write-up in `OVERBURDEN.md` | `moving_overburden.json`, `brownian_overburden.json` | yes |
| §7 single detector, synthetic | `single_detector.py`, figure by `plot_all.py` | `single_detector.json` | yes |
| §8 ordinal EPR on real transport | `epr_real_transport.py`, `epr_estimator_check.py`, `epr_axis_check.py`, `plot_epr.py`, write-up in `EPR-REAL-TRANSPORT.md` | `epr_*.json`, console logs in `runs/` | figures and checks yes; re-running the replay needs the transport `.npz` files (see Scope) |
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
uv run python plot_all.py              # remake the paper's four main figures into ../figures
uv run python plot_epr.py              # remake the four EPR figures from the frozen JSON
```

Scripts that write a result overwrite the frozen JSON next to them, so a run can be compared with `git diff`. Most finish in seconds to a few minutes; the heavier sweeps take 10–15 minutes and `curve.py` longer.

**Checked on 2026-12-22 in a clean `uv` environment** (Python 3.12, numpy, scipy, matplotlib):

- 23 of 26 scripts, plus `epr_real_transport.py gram`, ran to completion.
- Their JSON matches the frozen files exactly, except the singular coin-flip controls of `direction_test.py` and `tau_threshold.py` (condition number ~10¹⁶). There the count moves with floating-point noise (28/50 instead of 25/50), and every well-conditioned row matches.
- The regenerated figures match the committed ones.
- `count_events.py` needs `jtissue` and JAX. `plot_deep.py` needs the deep-sweep table, which is not included yet. `curve.py` did not finish within 15 minutes and was not checked.

## Scope

This is a draft manuscript with its verification scripts. It is not a preprint and has not been peer reviewed. It has not been cross-checked against an independent transport code, and in particular not against Li, Miao & Tong (2026), which has not been read. All results are simulations; nothing here has been measured on tissue or a phantom.

The analysis and scripts were written in 2026 with AI coding agents (Claude Code), directed and reviewed by the author.

**Limits.** Two dynamical regions with rigid, fully correlated motion. A static host in every transport run. Linear order in the displacement for the two-detector route. No shot or read noise. The 1–2% residual on real transport is unexplained. The per-photon transport files that `epr_real_transport.py` replays and the deep-sweep table that `plot_deep.py` reads are not included yet. `fig-brownian-vs-driven.png` has no plotting script; its numbers are in `brownian_vs_driven.json` and §4.4. The three `setup-*.png` views are rendered by `jtissue` (`examples/irreversibility_setup_view.py`).

## Structure

```
paper/paper.md        the draft manuscript
figures/              every figure, the paper's and the supporting ones
verification/         the scripts, their frozen JSON results, and two write-ups
  OVERBURDEN.md         what a moving host does to the estimator
  EPR-REAL-TRANSPORT.md the single-detector route on real transport, and why it fails
  data/                 small results exported from jtissue runs
  runs/                 console logs of the EPR runs
```

## Acknowledgements

All transport results come from `jtissue`, a differentiable Monte Carlo photon-transport simulator in JAX written by William Boucher. Cite it as: W. Boucher, *jtissue*, branch `feat/irreversibility`.

## License

Code (MIT) and text and figures (CC BY 4.0). Copyright (c) 2026 Xavier Isabel. See [LICENSE](LICENSE).
