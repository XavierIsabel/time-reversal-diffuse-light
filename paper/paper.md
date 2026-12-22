# Time-reversal asymmetry survives diffuse photon transport

**Xavier Isabel.** Draft manuscript, 2026-08-14; revised 2026-09-02. **This is a draft, not a
preprint, and it has not been peer reviewed.**

> **Conclusion.** The time-reversal asymmetry of a medium's dynamics **survives diffuse photon
> transport**, including with the dynamic regions buried under static tissue and read at clinical
> source–detector separations, and it is **recovered per speckle realisation** by a closed-form
> estimator. **It cannot be measured in vivo as it stands.** Every result here assumes the host's
> speckle phase is frozen. Real tissue's background motion (Brownian motion and flow) decorrelates
> it, and a DCS instrument at ρ = 25 mm operates at φ ≈ 1.18 rad: **131× the testbed's phase**, and past
> the φ ~ 1 rad at which the frozen-carrier condition breaks (§5). The escape routes that were tested **failed**: the
> single-detector ordinal-EPR route, put on real transport, returns zero at every carrier
> decorrelation time tested and retains nothing at τ_H = 60 ms, where `|U|` still keeps 5.3%; the
> windowed mitigation recovers **−0.8σ** (§7, §8).
>
> **Not yet cross-checked** against Li, Miao & Tong, *JOSA A* **43**(7), 1125 (2026), the published
> dynamic electric-field Monte Carlo. That paper is paywalled and has not been read (§8).

Figures are in `paper/figures/`. Every number traces to a script in `verification/` or to the Monte Carlo
simulator `jtissue` (W. Boucher), branch `feat/irreversibility` [1].

---

## Abstract

Living tissue is driven, so its microdynamics break detailed balance and possess an arrow of time.
No optical measurement reports it. The obstruction is structural rather than technical: diffuse
correlation spectroscopy measures the field autocorrelation `g₁(τ)`, and for any stationary signal
`C(τ) = C(−τ)` identically, so the entire measured quantity is even under time reversal. The same
is true of the field's theory, which propagates `g₁` and nothing else.

Two detectors escape this, because cross-correlations need not be symmetric under exchange. Whether
that asymmetry survives strong multiple scattering had not been checked, and averaging over paths
is exactly the operation that symmetrises.

We show it survives — including with the dynamic regions **buried under static overburden and read
at clinical source–detector separations** — and that transport destroys nothing recoverable. Linearising the detected
intensity in the scatterer displacement shows that photon transport enters only through a
**rank-one linear response per detector**: it cannot mix lags, cannot deform the medium's
asymmetry, and cannot generate one. It multiplies it by a single speckle-random scalar — the cross
product of the two detectors' response vectors — and the **Gram determinant of the measured
correlations reconstructs that same scalar**, so it divides out exactly, per speckle realisation:

> **U(τ) = [M_ij(τ) − M_ji(τ)] / √( M_ii(0)·M_jj(0) − M_ij(0)² ) = ±[C_AB(τ) − C_BA(τ)] / √(det S)**

Monte Carlo transport confirms this from near-ballistic to fully diffusive, and a flow phantom in
which the asymmetry is a consequence of geometry and speed recovers an imposed propagation speed
to 1.6% — improving, not degrading, at realistic tissue scattering.

**One limit is stated here rather than buried in §5, because it bounds the claim.** Every result
below freezes the host's speckle phase. That assumption and the linear-phase expansion are the same
condition — a speckle field decorrelates exactly when accumulated phase reaches ~1 rad — and a DCS
instrument at ρ = 25 mm operates at φ ≈ 1.18 rad, a factor 131 past the testbed. **So this paper
establishes that diffuse transport preserves the asymmetry; it does not establish that the
asymmetry is measurable in vivo by this estimator.** The single-detector route that would have
escaped the linear-phase limit was then put on real transport. With a frozen carrier it works; with
a moving one it returns zero at every carrier decorrelation time tested (§7, §8). The boundary is
measured, not assumed.

The *direction* of the arrow is a separate question with a symmetry answer: it is a single bit that
no intensity observable determines while the two regions are statistical identical twins. A
difference of ~10% in decorrelation time lifts the degeneracy.

---

## 1. The problem, and why the field cannot see it

At equilibrium a film of the microdynamics looks equally plausible reversed. Driven systems —
motors burning ATP, treadmilling filaments — do not, and the amount by which they do not is a
thermodynamic quantity that reports metabolic activity directly.

**A single detector provably cannot measure it, from its correlation function.** For any stationary
signal, substituting `t → t − τ` gives `C(τ) = ⟨x(t)x(t+τ)⟩ = C(−τ)` — algebra, not approximation.
No detector, photon budget or averaging time recovers an odd quantity from an even one. DCS, DWS,
SCOS and iDWS all measure exactly this object, and so does the most general theory available
(Pierrat's Bethe–Salpeter correlation transport equation). **The field's instruments and its
mathematics are both built around the one quantity that cannot answer the question.**

*This claim needs its qualifier: it is the* correlation function *of one signal that is blind.
Higher-order statistics of a single scalar series are not so constrained — see §7.*

Two detectors give `M_ij(τ)` and `M_ji(τ)`, which need not be equal, and their difference is
non-zero exactly when the dynamics have a directed cyclic structure. **Two detectors are therefore
the minimum for the correlation route.** The question this paper answers is whether that difference
survives the transport.

## 2. Theory

### 2.1 The response decomposition

Detected field at detector `i`, with `p` indexing photons, `w_p` weights, `ψ_p` a static speckle
phase, `Y_{r,p}` the momentum transfer photon `p` accumulates in region `r`:

```
E_i(t) = Σ_p √w_p · exp( i[ ψ_p + Σ_r β_{r,p}·x_r(t) ] ),    β_{r,p} = √(2/3)·k₀·√(Y_{r,p})
```

The measured intensity is `I_i = |E_i|²`. Linearising in the displacement (validity in §5):

> **δI_i(t) = Σ_r R_{i,r}·x_r(t)**, with
> `R_{i,r} = −2 Σ_{p<q} √(w_p w_q)·(β_{r,p} − β_{r,q})·sin(ψ_p − ψ_q)`

`R_{i,r}` is detector `i`'s response to region `r`. It is speckle-random, exactly zero-mean, and
depends on the *spread* of `√Y_r` across the detector's photons rather than its mean.

### 2.2 The master identity

With `C(τ)` the medium's 2×2 displacement correlation matrix and `R_i = (R_{i,A}, R_{i,B})`:

```
M_ij(τ) = R_iᵀ C(τ) R_j          M_ji(τ) = R_iᵀ C(τ)ᵀ R_j
```

so, splitting `C` into symmetric and antisymmetric parts and writing `D(τ) = C_AB(τ) − C_BA(τ)`:

> **M⁻(τ) ≡ M_ij(τ) − M_ji(τ) = D(τ)·K**,  `K = R_i × R_j`

Three consequences. **(a)** `K` is the 2-D cross product — the signed area the two response vectors
span. **(b)** Single-detector autocorrelations contract `C` with a *symmetric* matrix, so they see
only the symmetric part: the matrix-level restatement of `C(τ) = C(−τ)`. **(c)** Transport enters
only through `R_i` and `R_j`. It cannot deform `D(τ)`; it can only multiply it by `K`.

### 2.3 The estimator

Lagrange's identity in the metric `S = C(0)` gives

```
M_ii(0)·M_jj(0) − M_ij(0)² = det(S)·K²
```

— every term on the left is measured. Dividing:

> **U(τ) = M⁻(τ) / √( M_ii(0)M_jj(0) − M_ij(0)² ) = ±D(τ)/√(det S)**, per realisation

Equivalently `U(τ) = M⁻(τ) / (sd_i·sd_j·√(1−ρ²))` with `ρ` the ordinary zero-lag correlation of the
two intensity traces. The naive normalisation `√(M_ii M_jj)` is this without the `√(1−ρ²)`: it
reconstructs the *product of the vector lengths* where the *area they span* is needed.

### 2.4 What the sign costs

`U` determines `|D(τ)|` but not its sign. This is a **symmetry**, not a sensitivity limit: when
`C_AA(τ) = C_BB(τ)`, the map "swap which region each detector watches" preserves every
time-symmetric observable and flips the antisymmetric part. No photon budget fixes it.

The degeneracy lifts if the two regions' autocorrelations are **not proportional as functions of
τ** — a difference in decorrelation *time*. A difference in amplitude does not work.

## 3. Methods

Monte Carlo photon transport in `jtissue` [1], W. Boucher's differentiable simulator in JAX. Transport is run **once** per
configuration; the time series is a phase replay off per-photon per-region momentum transfer, which
makes the control exact rather than merely reproducible — test and null share the transport result
and the displacement trace, and differ only in the coupling scalar `α`.

Medium: two rigid regions with a directed lagged coupling A→B and no reverse path, exposing its own
closed-form asymmetry (`jtissue/modalities/dynamics.py`). Flow phantom: a six-segment channel with
one disturbance advecting along it, and six independent source–detector pairs.

## 4. Results

### 4.1 The estimator on real transport

![real transport](figures/fig-real-transport.png)

Four optical depths spanning per-region momentum transfer `Y` from 0.1 to 47. `|U|` lands within
3% of `0.448132` — a value fixed by the medium constants alone, before any photon is launched — at
every depth, with draw-to-draw scatter of 0.0002–0.035. The two earlier normalisations scattered
by 0.29–9.12 on the same traces. The near-ballistic point works with **17 and 7 photons** reaching
the two detectors.

The `α = 0` null returns 0.6–1.9% of the test value at every depth; the numerator vanishes
identically when `D ≡ 0`, non-perturbatively (a `sinh` structure survives the full resummation).

A residual 1–2% deviation is not explained. Correcting for each depth's own realised displacement
trace removes part of it. It is not the `O(φ_rms²)` nonlinearity, which is 2–3 orders too small.
Only the shallowest deviation is significant at the draw count used.

### 4.1b The geometric axis: buried regions at clinical separation

§4.1 sweeps *optical* depth at a fixed, shallow geometry. Its regions are tangent to the front face
— **zero overburden** — with a 2.5 mm source–detector separation and their surfaces 0.2 mm apart.
Those are three separate criticisms with one cause, and a geometry that fixes them fixes all three:
put each region at the deepest point of *its own* banana, at `(∓ρ/2, 0, depth)`, and read it at
separation `ρ`.

Tissue-realistic optics (`μ_s′ = 1/mm` host), regions buried under static host, photon count scaled
with `ρ` so the deep points are not starved, and **the same displacement realisation at every `ρ`** —
which removes the per-depth realisation confound that produced §4.1's residual.

| ρ (mm) | overburden (mm) | region gap (mm) | events/photon | leakage | \|U\| | vs 0.448132 | null |
|---|---|---|---|---|---|---|---|
| 5 | 1.5 | 5 | 282 | 0.296 | 0.44534 | −0.62% | 0.0072 |
| 10 | 1.8 | 10 | 615 | 0.059 | 0.44042 | −1.72% | 0.0072 |
| 15 | 3.1 | 15 | 881 | 0.003 | 0.45126 | +0.70% | 0.0073 |
| 20 | 4.2 | 20 | 1252 | 0.004 | 0.43853 | −2.14% | 0.0071 |
| 25 | 5.2 | 25 | 1729 | 0.008 | 0.43937 | −1.96% | 0.0071 |

The ρ = 25 mm row comes from the same run (`verification/data/deep_sweep.json`). Its event count is
15% above the DPF estimate below (1729 against 1500), so the 6% agreement quoted there holds for
ρ = 5–20 mm.

**Burial and clinical separation cost nothing.** The deviations are non-monotone and sit in the
same 1–2% band as §4.1's, i.e. the unexplained residual of §4.1, so the geometric axis adds no error of its own.

**An independent check on the transport, by a route with nothing to do with the estimator.** Mean
pathlength in reflectance is `⟨L⟩ = DPF·ρ` with `DPF ≈ 6` for adult head at ~780 nm, and scattering
events are `⟨L⟩·μ_s` with `μ_s = μ_s′/(1−g) = 10/mm`. That predicts 300, 600, 900, 1200 against the
simulated 282, 615, 881, 1252 — **within 6% at every separation**
(`verification/dpf_crosscheck.py`).

**And it retires the framing figure.** The question this work was posed against asks whether the
asymmetry survives "~10⁴ scattering events". It does not need to: a *reflectance* measurement at a
clinical ρ of 20–30 mm involves **~1.2–1.5×10³**. The number was never right for this geometry.

**One negative result worth recording**, because the shape of the data invites the opposite. The
scatter over carrier draws is not a function of leakage: ρ = 15 and ρ = 20 have leakage 0.003 and
0.004 and standard deviations 0.00129 and 0.0589 — 45× apart, with *more* photons at the noisier
point. The sd over 48 draws is itself heavy-tailed, dominated by whichever draw came nearest
degeneracy, exactly as §4.6 warns. **Do not read a conditioning trend off it.**

### 4.2 The flow phantom

![flow phantom](figures/fig-flow-phantom.png)

Here the asymmetry is a consequence of geometry and speed, so the lag is a number the estimator
cannot invent, and its **linearity in detector separation** is unfakeable by any artefact of finite
sampling. At normal tissue scattering (`μ_s′ = 1/mm`):

```
lag = 2.952·q + 0.266 steps   (imposed 3.000·q + 0.000),  rms residual 0.091
recovered speed 13550 mm/s    (imposed 13333)  → +1.6%
```

**The result improves with realistic scattering.** At `μ_s′ = 0.2/mm` the fit was 2.926 and the
widest separation had to be dropped; at 1/mm all five are in and the residual halves. More
momentum transfer per photon means more phase imprinted per segment.

Controls: forward and reverse give *identical* `|lag|`, as required — `M⁻` is odd, so `|M⁻|` is
even and its magnitude cannot distinguish upstream from downstream. The synchronous arm shows no
interior peak.

The channel has **six dynamical modes**, so this runs outside the two-mode regime of §2: the lag
survives many modes even where the magnitude inversion is formally underdetermined.

### 4.3 Recovering the direction

![direction threshold](figures/fig-direction-threshold.png)

With identical regions the direction is a coin flip (25/50) at design-matrix condition number
3.4×10¹⁶. **A 10% difference in decorrelation time gives 80% recovery**, saturating near 90% by
1.25×. Differing in amplitude does not work (20/57, condition 4.6×10¹⁶). The conditioning is a
function of the medium parameters alone, so **feasibility is decidable before any photon is
launched**.

Real tissue compartments differ by far more than 10% in decorrelation time; two-compartment `τ_c`
contrast is the basis of multi-layer DCS.

### 4.4 What g₁ cannot see at all

In this medium both regions keep the same marginal variance and the same autocorrelation for every
coupling strength α, so the per-region mean-squared displacement — and therefore `g₁`, a functional
of the MSD alone — is **exactly α-independent**. Sweeping the driven fraction at fixed σ_r and τ_c:
**`g₁` moves by 0.0000%** across α = 0 → 0.95, while `|U|` tracks its closed form to 0.8%
(0.091, 0.187, 0.300, 0.445, 0.599 against 0.091, 0.189, 0.302, 0.448, 0.603).

**The driven component is not merely conflated with the thermal one in `g₁`; it is invisible.**

Adding a reversible within-region flow (a slow OU component, ballistic MSD over the relevant lags)
inflates the effective `D_B` to 1.92× while `|U|` at α = 0 stays at 0.0007–0.0019 — under 0.4% of
the driven signal. **Flow cannot fake the arrow. It does dilute it**, `|U|` falling 0.448 → 0.024
as flow grows, because `det S` carries the total variance while `D(τ)` carries only the coupled
part. In tissue, where flow dominates decorrelation, that is the cost to budget.

### 4.5 Specificity

`|U|` responds to *between-region* directed coupling and not to *within-region* irreversibility. A
directed 3-state cycle inside one region, with the regions independent, gives signed means of
−0.00050 (reversible control) and −0.00051 (maximal drive), both within 0.5 s.e. of zero, sd ratio
1.04×. The single-detector ordinal-EPR route *does* see that drive (+2.0–2.1 s.e.), so the two
routes detect different things: `|U|` is a spatial instrument, EPR a scalar one.

**Consequence for interpretation: `|U|` is not a measure of total irreversibility.** A medium driven
with no spatial organisation returns zero, correctly.

### 4.6 Convergence: the photon budget is not the binding constraint

`|U|` divides out the detector response, so it is invariant to the photon count by construction.
Measured across a 24× range at fixed everything else: 0.437, 0.425, 0.445, 0.445, 0.434, 0.445 for
5, 10, 20, 40, 80, 120 photons per detector — **no trend**, consistent with the real sweep, whose
near-ballistic point works with 17 and 7 photons in the two masks.

What the photon budget buys is a non-empty mask (the implementation refuses by name otherwise) and
a lower rate of near-degenerate speckle draws, where `R_i` and `R_j` come out nearly collinear and
`K̂` is small. Those are heavy-tailed, which is why the recommended pooling is `Σ|M⁻| / Σ|K̂|`
rather than a mean of ratios.

**The binding constraint is the MC step budget, through `Y`.** Detected weight converges long
before per-region momentum transfer does, because `Y` is dominated by the longest paths and those
arrive last: at μ_s = 20, weight converges to +3% over a doubling while `Y` runs 17.8 → 24.5 → 35.9
across 1200 → 2400 → 4800 steps.

> **Consequence, and it applies to §4.1: the `Y` values quoted at the two deepest points are lower
> bounds, so the depth axis of that curve is a lower bound on the true optical depth.** It does not
> bias `|U|`, which divides the response out — but the labels are conservative and should be read
> that way.

**A convergence test that most Monte Carlo cannot run.** `|U| = 0.448132` is fixed by the medium
constants alone, independent of depth, geometry, leakage and photon count. So convergence needs no
heuristic: **halve the budget and check whether `|U|` moves outside its error bar.** Do it for the
*step* budget, which is the one that moves it, as well as the photon budget, which does not.

## 5. Regime of validity

- **Linear phase, and the frozen carrier, are ONE condition — not two.** Exact to
  `O(φ_rms²) ≈ 3×10⁻⁵` at the operating point (`φ_rms ≈ 5×10⁻³ rad`, measured); at
  `φ_rms ≈ 0.63 rad` the estimator loses 36% of its amplitude. **What was not previously stated is
  that this is the same condition as the static host every run assumes**, because a speckle field
  decorrelates precisely when accumulated phase reaches ~1 rad. There is no operating point with a
  frozen carrier and a nonlinear phase, and none with a decorrelating carrier and a valid linear
  expansion.
  **And an instrument lives on the far side of it.** Taking this work's own phase convention, the
  deep run's *measured* total `Y = 141` at `ρ = 25 mm`, and the standard adult-head
  `αD_B = 10⁻⁸ cm²/s`, `g₁` falls to 0.5 at **τ = 19.5 µs with φ = 1.18 rad** — and 19.5 µs is the
  decorrelation time DCS actually reports at that separation, so three independent inputs agree.
  The testbed's deepest point sits at `φ(τ*) = 9.0×10⁻³ rad`: **a factor 131 in phase, 2×10⁴ in
  the neglected quadratic term.** A real instrument does not pass through 0.63 rad on its way to
  its operating point; it lives past it, because `φ ~ 1 rad` *is* the decorrelation that
  constitutes DCS's signal. `verification/phase_regime.py`.
- **Two dynamical regions.** With `n` regions the antisymmetric part has `n(n−1)/2` entries and one
  detector pair returns one number per lag. Necessary condition: **at least as many detectors as
  compartments.** The phantom shows the *lag* survives `n = 6`; the magnitude inversion is not
  demonstrated there.
- **Depth. Separate the three axes that "deep" conflates — measured 2026-08-21.**
  - **Scattering density: run hard, and past tissue.** The host reaches `μ_s′ = 2/mm` and the
    regions `μ_s′ = 20/mm`, against `μ_s′ ≈ 1/mm` in real tissue. On this axis the medium is
    denser than the target, not thinner.
  - **Scattering events: not 10⁴, and now counted rather than estimated.** `momentum_transfer` is
    recorded per *medium*, and the host column had never been read. Summing it in, a detected
    photon at the deepest sweep point undergoes **446 and 720 scattering events** in the two masks
    (`N = ΣY/(1−g)`), with mean optical path 10.4 and 14.9 mm. The host supplies 25–35% of the
    total. Since `Y` is a lower bound at 4800 steps (§4.6), the converged figure is plausibly
    ~10³. **The abstract's "10⁴" was struck on 2026-08-21** — and §4.1b shows the figure was not
    merely unreached but wrong for this geometry: reflectance at clinical ρ is ~1.2–1.5×10³.
  - **Geometry: RUN, same day.** The §4.1 sweep's regions are r = 2.4 mm spheres centred at
    z = −0.1 in a slab spanning z ∈ [−2.5, +2.5] — **tangent to the front face, so no overburden at
    all** — read at a 2.5 mm separation. That is a surface measurement wearing a depth label, and
    the tangency was chosen for meshing (`scene()`'s docstring adopts it to stop the sphere poking
    through the face and mislabelling vacuum as host), not for physics. **§4.1b replaces it**:
    regions buried under 1.5–4.2 mm of static host at ρ = 5–20 mm, `|U|` on the closed form to
    −2.14%/+0.70%, 1252 events per detected photon, event counts matching `DPF ≈ 6` within 6%.
    **The geometric axis is no longer the open one. The open one is the bullet below.**
- **Rigid, fully-correlated region motion** — the best case for survival, per design. **Stronger
  than the phrasing admits:** `|U|` is a *common-mode* instrument. Only motion shared across the
  photons that reach a detector contributes to `R`; independent per-photon motion does not, so
  Brownian motion anywhere — inside the regions or above them — is noise rather than signal. This
  is consistent with the flow phantom working *well*, since advection is common mode.
- **A static overburden, and this is the largest untested assumption in the paper.** Every run here
  — optical sweep, flow phantom, deep sweep — freezes the host's speckle phase. Real overburden
  moves, and it does so in two ways with opposite consequences
  (`verification/OVERBURDEN.md`, both reproduced independently):
  **(a) a rigid moving overburden misattributes.** Writing `h = |R_H|/|R_own|`, an entirely
  *undriven* medium (`α = 0`) with an overburden lagged off region A returns `|U| = 0.198` at
  `h = 1`, against `0.195` for a genuinely driven medium. Indistinguishable. This is not a false
  positive — the arrow is real — but `|U|` reports "a directed cycle exists somewhere in the shared
  volume", not "it lies between A and B". **At `n = 3` one detector pair returns one number per lag
  against three antisymmetric entries, so no photon budget separates them; only more detectors do.**
  At `ρ = 20–30 mm` the overburden carries most of the momentum transfer, so `h ≥ 1` is the honest
  operating point, and scalp perfusion is pulsatile and directed.
  **(b) a Brownian overburden destroys — and this is thermal, not vital.** Brownian motion happens
  in a phantom and in a cadaver; it carries no arrow, since detailed balance holds at equilibrium,
  yet it scrambles the speckle phase just as effectively as driven motion. **A dead medium gives
  all of the destruction and none of the signal, so the frozen-carrier assumption is not "true ex
  vivo, false in vivo" — it is essentially only true in a solid.** This testbed's frozen host is a
  solid. It adds no coordinate; it makes the carrier
  decorrelate, which performs the very ensemble average the estimator exists to avoid — `M_ij`'s
  ensemble mean is zero, as §4.6's pooling note already records. `|U|` decays as `√(τ_H/T)` and then
  floors on the null. The null stays flat throughout, so no false arrow; but at the decorrelation
  times found in vivo (DCS autocorrelations start to decay within about 1–10 µs [5]), driven and undriven are
  indistinguishable.
- **Shot and read noise absent.** They enter `M_ii(0)` and `M_jj(0)` but not `M_ij(0)`, biasing the
  Gram term up and `|U|` down.
- **The direction fit assumes more than an experiment has.** It separates three basis functions;
  DCS supplies two, and the third depends on the coupling being measured, so a real instrument
  faces a joint nonlinear fit. The 80–91% figures were measured with it supplied exactly.

## 6. Relation to prior work

**The statistic is not new.** Broken-detailed-balance estimation from two coupled coordinates is
established, and the two-detector comparison is structurally the INSIDEOUT framework, applied to
fMRI, MEG, EEG and LFP since 2022. **The novelty is the channel, not the statistic** — and the
specific claim is that the *diffuse-optical* channel preserves the asymmetry, which was unknown.

**A false friend worth naming.** Functional ultrasound reports "directional functional
connectivity" with time delays of 0.27 s and 0.9 s (Macé et al., *Nat. Commun.* **10**, 1400, 2019).
Read in full, the statistic is seed-based correlation with lag extraction and the directionality
comes from *spatial ordering across cortical layers* — no comparison of `M_ij` with `M_ji`, and no
mention of detailed balance. Kinematic propagation through a **resolved** image, which is what
ultrasound does well and this work does not claim.

**And one genuine precedent, optical.** Dmochowski & Wolpert (bioRxiv 2026-04-26) estimate entropy
production in vivo from fibre-photometry recordings. Different observable — calcium fluorescence
through an implanted fibre with a genetically encoded indicator, not scatterer microdynamics in
diffuse light — and far more invasive. But "no optical measurement of irreversibility in vivo"
would be false, and this paper does not claim it.

## 7. A single detector: what it can do, and where it stops

![single detector](figures/fig-single-detector.png)

An energy detector is an *instantaneous* map, `I(t) = F(x_A(t), x_B(t))`. Two theorems follow. An
instantaneous function of a reversible process is reversible; and a stationary *scalar Gaussian*
process is reversible. Together: a detector seeing **one** region returns zero as an identity, for
any `F`, at any phase — confirmed at 0.00000 across four decades of φ.

With two regions at linear order, the detector's own correlation carries `C_AB` and `C_BA` with the
*same* coefficient, so `D(τ)` cancels identically. **This is the same algebra as the two-detector
estimator**: one detector is forced to use one coefficient on both orderings and therefore
symmetrises, while two detectors weight them differently and the difference of the weights *is* `K`.

Second order breaks the cancellation, and ordinal-pattern entropy production on one trace becomes
significant (3.5–4σ) in a window `φ_rms ≈ 0.5–5 rad`. The figure is a synthetic detector:
`single_detector.py` prescribes `R` rather than deriving it from transport. It requires the
detector to see **both** regions; on real transport (§8 item 1) the quantity that enables it is the
per-photon decorrelation of the two responses, `ρ_AB ≈ 0`, rather than mean leakage. The upper edge
is aliasing: sampling faster widens it.

**So the two routes are complementary in phase**, and "two detectors are the minimum" holds only
for the correlation route. DCS at ρ = 25 mm operates at `φ = 1.18 rad` (§5): 131× outside the Gram
route's `φ ≪ 1`, and inside this route's window.

**That does not make it a way into living tissue.** Two things disqualify the correlation route
there: a large φ, and a moving carrier. This route escapes the first and not the second. It was put
on real Monte Carlo transport (§8 item 1, `verification/EPR-REAL-TRANSPORT.md`). With a frozen
carrier it works: 3.1–4.3σ across φ = 0.056–2.8, no photon floor down to 8 detected photons, and
4.8σ at ρ = 20 mm. With a moving carrier it returns zero at every τ_H tested, under two independently
implemented carrier models, and the windowed mitigation recovers −0.8σ. **The single-detector route
is the better-placed route in phase only; it is not an escape from the moving-carrier limit.**

## 8. Status and open items

Three items. Item 1 is settled and bounds the claim; item 2 is the one check this draft still
lacks; item 3 is discharged.

1. **The moving-carrier problem, and it is the paper's real limit. UPDATED 2026-09-02: the escape
   route has now been tested and it fails, so this item is no longer "promising" — it is settled,
   and the paper's claim must be bounded accordingly.** §5 states the condition: linear-phase and
   frozen-carrier are one condition, and a real DCS instrument operates a factor 131 in phase past
   it. **The paper must claim "the asymmetry survives diffuse photon transport" and must not imply
   "this can be measured in vivo as it stands."**

   **What changed.** The single-detector ordinal-EPR route — the way out an earlier draft of §7 proposed — was put on real
   Monte Carlo transport (`verification/EPR-REAL-TRANSPORT.md`). **Stage 1 passed cleanly and is a
   result in its own right:** all three predictions held (3.1–4.3σ across φ = 0.056–2.8, an isolated
   one-region control flat at |z| ≤ 1.8 over four decades, vanishing as σ_r → 0), **no photon floor
   down to 8 detected photons**, the enabling quantity identified as the **per-photon response
   decorrelation ρ_AB ≈ 0** rather than mean leakage, and it is **better at clinical separation**
   (ρ = 20 mm, 1224 scattering events, leakage 0.90, **4.8σ**). **Stage 2 failed completely:** zero
   at every τ_H under two independently implemented carrier models, and at τ_H = 60 ms — where `|U|`
   still retains 5.3% — the EPR difference retains nothing. `OVERBURDEN.md` §2's windowed mitigation, applied in
   its own form with a validated frozen control, recovers **−0.8σ**.

   **And the structural argument for expecting survival was falsified by the check designed to test
   it.** The claim was that the quadratic coefficient is *even* in the carrier, hence protected. The
   premise is right and the conclusion does not follow: averaging over speckle phases gives
   **E[G_rs] = 0 exactly**, by the same cancellation that gives E[M_ij] = 0. Invariance under a
   global phase does not protect a zero-mean quantity from being *sampled* over N_eff = T/τ_H draws.
   Measured, ‖⟨G⟩‖ falls on **√(τ_H/T)** — the same law as the linear term.

   **The binding constraint is therefore one measured quantity, and it is not the estimator:**
   `Y_host / Y_own` = **5.3 at ρ = 10 mm and 17.4 at ρ = 20 mm**, so the region of interest supplies
   **~5.7% of a detected photon's accumulated phase** at clinical separation, and the ratio *grows*
   with separation. Both routes die through it, by different mechanisms — misattribution for the
   correlation route, dilution of the pattern histogram for the ordinal one. **What to work on is
   not "one detector or two" but suppressing the overburden's share of the phase:** path-length
   gating on the `opl` the transport already records, a short-separation reference channel, or
   field-resolved detection.

   **The envelope/mobility route (`verification/envelope_route.py`) is untouched by any of this and
   remains the only untested candidate** — still toy-model support only, still needing its own
   derivation before it appears as anything but a direction.
2. **Not yet cross-checked against Li, Miao & Tong, *JOSA A* 43(7), 1125 (2026)** [2] — the
   published dynamic electric-field Monte Carlo. It has not been read. It bears directly on §6 and is the best available external
   cross-check (reproducing `U` on an independent transport code). **Confirmed 2026-08-21 as a
   genuine paywall** (Unpaywall `is_oa: false`, no preprint). Its published MATLAB code is
   readable, so the method can be inspected even while the paper is not. Until it is read, the
   result rests on one transport code.
3. ~~**Depth.**~~ **Largely discharged 2026-08-21.** The geometric axis has now been run: regions
   buried under 1.5–4.2 mm of static host and read at ρ = 5–20 mm, with `|U|` on the closed form to
   −2.1%/+0.7% and 1252 scattering events per detected photon at ρ = 20 mm. Event counts match the
   textbook `DPF ≈ 6` to within 6%. **And the "10⁴ scattering events" of the framing question was
   never the right target** — a reflectance measurement at clinical ρ involves ~1.2–1.5×10³. What
   remains open on this axis is not depth but item 1: the overburden was static.

### 8.1 Open questions

These are directions, not results. None of them has been tested here.

- **Measure the field, not the intensity.** With a reference arm (interferometric or heterodyne
  detection), the detector records the field's phase. A reference stabilises the measurement, not
  the tissue, so the host's speckle phase still drifts. But with the field it may be possible to
  track that drift over time, estimate the background motion and remove it, instead of needing the
  host frozen. Whether that escapes the moving-carrier limit is open.
- **Suppress the overburden's share of the phase.** At ρ = 20 mm the host carries 17.4× the
  region's momentum transfer (§8 item 1). Path-length gating on the optical path length the
  transport already records, or a short-separation reference channel, might reduce it.
- **The envelope/mobility route** (`verification/envelope_route.py`), the one candidate not tested
  on transport. It has toy-model support only and needs its own derivation.
- **More detectors than compartments** (§5). With three or more moving compartments, one detector
  pair cannot say where the arrow lies.
- **Two literatures not yet searched**: XPCS two-time correlation functions, and NMR/MRI
  diffusion-correlation methods.

## Acknowledgements

All transport results were computed with `jtissue`, a differentiable Monte Carlo photon-transport
simulator in JAX written by William Boucher, on its branch `feat/irreversibility`. Its code is not
included here.

## References

1. W. Boucher, *jtissue*: differentiable Monte Carlo photon transport in JAX (software), branch
   `feat/irreversibility`.
2. Li, Miao & Tong, *J. Opt. Soc. Am. A* **43**(7), 1125 (2026). Dynamic electric-field Monte Carlo.
   Not read (paywalled).
3. E. Macé et al., *Nat. Commun.* **10**, 1400 (2019).
4. Dmochowski & Wolpert, bioRxiv (2026-04-26).
5. E. James and P. R. T. Munro, "Diffuse correlation spectroscopy: a review of recent advances in
   parallelisation and depth discrimination techniques", *Sensors* **23**, 9338 (2023),
   doi:10.3390/s23239338. In vivo, g₂(τ) starts to decay at about 1–10 µs.
