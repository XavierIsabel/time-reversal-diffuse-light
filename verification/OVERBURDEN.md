# The overburden is not static, and that is two separate problems

**2026-08-21.** Every run in this directory — the optical sweep, the flow phantom, and the deep
geometric sweep — gives the host a **frozen speckle phase**: media 2 and 3 move, medium 1 does not.
Real overburden moves. Asking what that costs turned up **two distinct failure modes with opposite
characters**, and neither was in the manuscript.

Both were reproduced independently (separate implementation, fresh seeds) before being recorded.

---

## 1. A rigid moving overburden — MISATTRIBUTION

`moving_overburden.py`. A bulk mode: the scalp sliding with the pulse, one coordinate `x_H(t)`
shared by every photon. It survives the sum over photons and appears as a **third component of the
response vector R**, so this is the n = 3 algebra.

`h = |R_H| / |R_own|` — the overburden's response next to the region's. `h = 0` is what every run
so far assumed.

| case | h=0 | 0.5 | **1.0** | 2.0 | 8.0 |
|---|---|---|---|---|---|
| α=0, host independent (null) | 0.0005 | 0.0020 | 0.0023 | 0.0028 | 0.0030 |
| α=0.8, host independent | 0.447 | 0.285 | **0.195** | 0.100 | 0.027 |
| α=0.8, host = 0.8·x_A instantaneous | 0.447 | 0.365 | 0.307 | 0.260 | 0.243 |
| **α=0, host = 0.8·x_A LAGGED** | 0.0005 | 0.140 | **0.198** | 0.217 | 0.248 |

**The name matters.** This is **not** a false positive. A host lagged off region A genuinely breaks
detailed balance, and `|U|` is *right* to report an arrow. What fails is **attribution**: `|U|`
answers "is there a directed cycle somewhere in the volume these two detectors share", not "is it
between A and B". At n = 2 those questions coincide, which is why the two-region testbed never had
to distinguish them. At n = 3 they come apart — and one detector pair returns one number per lag
against three antisymmetric entries, so **no photon budget separates them; only more detectors do.**

**The crossover sits at h ≈ 1**, and past it the misattributed signal exceeds the real one
(true/false = 4.6, 2.0, 0.98, 0.46, 0.20, 0.11 across h = 0.25 → 8). At ρ = 20–30 mm most momentum
transfer happens in the overburden, so **h ≥ 1 is the honest operating point** — and scalp
perfusion is pulsatile and directed, i.e. the bottom row, not the independent one.

Also worth keeping: a *correlated but undirected* overburden (row 3) dilutes far less than an
independent one, saturating near 0.24 instead of decaying as 1/h. "The host moves a lot" is not by
itself a prediction of signal loss — what matters is whether its motion is **shared** with the
regions.

*Independent reproduction: driven medium at h=1 gives 0.178 / 0.195 on two fresh seeds; undriven
medium with a lagged host gives 0.187 / 0.192. Indistinguishable.*

---

## 2. A Brownian overburden — DESTRUCTION

**Correction, and it widens the finding.** An earlier draft of this file called this the *live*
overburden case and said the obstacle was that the medium is alive. **That is wrong.** Brownian
motion is *thermal*: it happens in a phantom, in Intralipid, in a cadaver. The sharp statement is

> **Thermal motion destroys the carrier. Only driven motion creates an arrow.**

Thermal jiggling carries no arrow — detailed balance holds at equilibrium, by definition — but it
scrambles the speckle phase just as effectively as driven motion does. A dead medium therefore
delivers all of the destruction and none of the signal. **So the frozen-carrier assumption is not
"true ex vivo, false in vivo": it is essentially only true in a SOLID** — a resin block, a static
scattering slab. This testbed's frozen host is a solid, whether or not that was the intent.

`brownian_overburden.py`. Not a bulk mode. Each photon accumulates its own phase walk over the
scatterers **it** visited, independent across photons. That adds **no component to R at all**.
Instead it makes the frozen speckle phase drift, so `R_i` and `R_j` become slow **processes** with
correlation time `τ_H` rather than constants.

**And that attacks the estimator at its foundation.** `|U|` is exact *per speckle realisation* —
for fixed `R`. `pooled`'s own docstring records what happens if you average over realisations
instead: `M_ij`'s ensemble mean is **zero**, 8 positive / 8 negative, |mean|/sd = 0.199, because two
disjoint detectors share no photon and each carries its own random speckle sign. The estimator
works precisely because it never takes that average. **A decorrelating overburden takes it for you,
inside a single trace.** The numerator averages `K(t)` toward zero as `1/√N_eff` with
`N_eff = T/τ_H`; the Gram denominator is quadratic and stays positive.

Independent check, T = 20 s, τ_c = 1 ms:

| τ_H | \|U\| driven | \|U\| null | fraction of frozen | √(τ_H/T) |
|---|---|---|---|---|
| frozen | **0.44519** | 0.00321 | 1.00 | — |
| 6 ms | 0.00600 | 0.00302 | 0.013 | 0.0173 |
| 0.6 ms | 0.00503 | 0.00398 | 0.011 | 0.0055 |
| 0.06 ms | 0.00308 | 0.00347 | 0.007 | 0.0017 |

The frozen row reproduces the closed form, so the harness is valid. The decay follows `√(τ_H/T)`
until it **floors on the null**, below which driven and undriven are indistinguishable.

**No false positive here** — Brownian motion is reversible, so the null is flat across five decades
of `τ_H`. This is signal destruction, the opposite of §1.

**Mitigation, and its limit.** Window the trace at `τ_H`, compute `U` per window where the carrier
*is* frozen, and pool across windows — the estimator's own per-realisation discipline, with nature
supplying the draws instead of the RNG. That recovers 0.254 of 0.452 at `τ_H` = 60 ms
(driven/null = 4.6). At 6 ms the ratio is 1.7; at 1 ms it is 1.1, because short windows inflate
driven **and** null equally. **A large `|U|` from a short window means nothing without its matched
null.**

**The requirement is `τ_H ≫ τ_c`, not `τ_H ≫ τ*`.** Sampling faster does not help: within one
coherence window the number of *independent* samples is `~τ_H/τ_c`, set by the dynamics' own
correlation time. In vivo, DCS intensity autocorrelations start to decay within about 1–10 µs (E. James and
P. R. T. Munro, *Sensors* 23, 9338 (2023), doi:10.3390/s23239338), well below 1 ms, and the
testbed's `τ_c` is 1 ms — so that ratio is below 1.

---

## What this changes

- **The deep sweep's result is an upper bound.** It has a perfectly frozen overburden. "Live
  overburden" is a **separate axis** from the geometric one, and no run to date has touched it.
- **`|U|` is a common-mode instrument.** It sees *coherent* motion of a compartment — advection,
  bulk displacement — and independent Brownian motion anywhere, in the regions or above them, is
  noise that dilutes or destroys it. §5's "rigid, fully-correlated region motion — the best case
  for survival, per design" is doing more work than that phrasing admits. This is consistent with
  the flow phantom working *well*: advection is common mode.
- **In-vivo speckle decorrelation becomes a quantified, curve-attached threat to the estimator**, and it points
  at path-length gating on the `opl` already recorded, a short-separation reference channel, or
  interferometric detection.
- **Extracerebral contamination is inside this problem**, not beside it.
- **The n ≥ 3 item is an identifiability barrier**, not a resolution one. That is a stronger reason
  to do it and a different specification: the question is not "can we image more compartments" but
  "can we tell where the arrow is".

## Limits of these two experiments

Linear order only. Both prescribe `R` (or `R(t)`) directly rather than deriving it from transport —
legitimate, because the master identity says transport enters *only* through `R`, and a moving host
cannot change the static path properties `R` depends on — but it makes `h` and `τ_H` swept
parameters rather than measured ones. Carrier decorrelation is modelled as an AR(1) vector process,
not photon-by-photon. Neither has been run on real transport with a dynamic host.

**The cheap next measurement:** `h` need not stay a swept parameter. `R` depends on the *spread* of
`√Y_r` across a detector's photons, not its mean, so `std_p(√Y[:, r])` per medium — computable from
what the transport already records — turns `h` into a measured number.
