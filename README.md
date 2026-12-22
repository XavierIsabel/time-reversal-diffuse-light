# Does scattered light remember the arrow of time?

`time-reversal-diffuse-light`

![Left, bar chart. With the light source and detector 5 to 25 mm apart, about 100% of the arrow of time is recovered, and a control with no arrow stays near 0%. Right, line chart. As the background tissue moves faster, from still to 0.06 ms, the recovered arrow drops from 100% to near 0% for both one and two detectors.](docs/arrow-survives-then-disappears.png)

On the left, the arrow of time in the tissue's motion is still there after the light has scattered through it, even with the detector 25 mm from the source. On the right, it vanishes as soon as the tissue around it moves, well before the speed of living tissue (shaded).

Living tissue is busy. Its motion has a direction, so a film of it played backwards looks wrong. This project asks whether near-infrared light that has scattered through tissue still carries that direction, and whether a measurement could read it. It is a draft paper with the simulations and scripts that check it.

- **The light keeps the arrow.** In simulation, two detectors and one formula recover the direction to within about 2%, under 1.5 to 5 mm of still tissue and with the detectors up to 25 mm from the source.
- **Moving tissue erases it.** All of this assumes the tissue around the region of interest stays still. In living tissue the speckle starts to scramble within about 1 to 10 µs [^1], far faster than the arrow can be read.
- **The workarounds tried so far fail.** A method with a single detector and a version of the formula applied over short time windows were both tested. Neither recovers anything once the background moves.

## How it works

Light that has scattered through tissue forms a speckle pattern, and the pattern flickers as the tissue moves. One detector cannot tell forward from backward. Its signal compared with itself a moment later looks the same whichever way time runs. Two detectors can. With detector i watching region A and detector j watching region B, "i then j" and "j then i" differ only if the motion goes one way.

Scattering mixes every path, so the worry was that it would average this difference away. It does not. Each detector responds to each region with one random weight, fixed by the speckle pattern. Scattering scales the difference by those weights and cannot otherwise change it. The same weights show up in how strongly the two detectors' signals move together, so they can be divided out.

```
U(τ) = [M_ij(τ) − M_ji(τ)] / √( M_ii(0)·M_jj(0) − M_ij(0)² )
```

M_ij(τ) is how much detector i's signal now predicts detector j's signal a time τ later. The top line is "i then j" minus "j then i", which is the arrow. The bottom line uses the same signals at the same instant and removes the random weights. What is left depends only on the tissue's motion, whatever the speckle pattern.

That last step only works while the speckle pattern stays put. When the surrounding tissue moves, the pattern drifts, the weights change during the measurement, and the arrow averages away. That is the right half of the figure.

## Open questions

These are directions to explore, not results. None was tested here.

- **Measure the light's field, not just its brightness.** A reference beam (interferometric or heterodyne detection) records the phase of the light. The reference steadies the measurement, not the tissue, so the speckle still drifts. But knowing the phase might make it possible to follow that drift, estimate the background motion and remove it, instead of needing still tissue.
- **Keep the light that reached the region and drop the rest.** At 20 mm most of the scrambling comes from the tissue around the region, not the region itself. Selecting photons by path length, or a second detector close to the source, might remove it.
- **Read the arrow from slower changes.** A version based on how the flicker rate changes over time has only been tried on a toy model.
- **More detectors than moving compartments.** With three or more, one pair of detectors cannot say where the arrow is.

## Status

This is a draft, not a preprint, and it has not been peer reviewed. It has **not been cross-checked** against an independent simulation, in particular the published one by Li, Miao and Tong (J. Opt. Soc. Am. A 43(7), 1125, 2026), which is paywalled and has not been read. Everything is simulation. Nothing has been measured on tissue.

The code was built in 2026 with AI coding agents.

## Credit

All light-transport simulations were run with jtissue, a differentiable Monte Carlo photon-transport simulator in JAX written by William Boucher (branch `feat/irreversibility`). Its code is not included here. The outputs the scripts need are saved in `verification/data/`, so nothing below needs jtissue.

## Layout

```
paper/paper.md           the draft paper, with every number and its limits
paper/README.md          the results in numbers, and which script produced each one
paper/figures/           the paper's figures
docs/                    the figure above and the script that draws it
verification/            the analysis scripts and their saved results
  data/                  outputs exported from jtissue runs
  OVERBURDEN.md          what moving tissue above the region does
  EPR-REAL-TRANSPORT.md  the single-detector method on full simulation, and why it fails
```

## Run it

You need Python 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/XavierIsabel/time-reversal-diffuse-light
cd time-reversal-diffuse-light
uv sync
uv run python docs/make_figure.py      # the figure above, from saved results
cd verification
uv run python verify_estimator.py      # the formula against its exact value
uv run python plot_all.py              # the paper's main figures
```

Most scripts take seconds to a few minutes. Which ones were rerun, and what they reproduced, is in [paper/README.md](paper/README.md).

[^1]: E. James and P. R. T. Munro, *Sensors* 23, 9338 (2023), [doi:10.3390/s23239338](https://doi.org/10.3390/s23239338). In vivo measurements, the intensity autocorrelation starts to decay at about 1 to 10 µs.

## License

Code under MIT. Text and figures under CC BY 4.0. Copyright (c) 2026 Xavier Isabel. See [LICENSE](LICENSE).
