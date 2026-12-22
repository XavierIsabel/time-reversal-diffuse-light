# The ordinal-EPR route on real transport, and what a live carrier does to it

**2026-09-02.** The replay specification (not included) asked for three stages — put the single-detector ordinal-EPR
estimator on real Monte Carlo transport instead of a synthetic detector; then let the speckle
carrier decorrelate, as a Brownian host makes it; then find the photon floor — plus one specific
check inside stage 2: decompose `|E|²` into its linear and quadratic parts and track each as `τ_H`
drops. **All three stages ran, and so did the check.**

> **Stage 1 passes, cleanly and on all three predictions. Stage 2 fails, completely and at every
> `τ_H` tested, under two independently-implemented carrier models. And the spec's own decisive
> check — decompose `|E|²` and watch the linear and quadratic parts separately — comes out against
> the structural argument: the quadratic coefficient the route lives on decays as `√(τ_H/T)`, the
> same law as the linear one, because its ensemble mean over speckle realisations is zero for
> exactly the same reason `E[M_ij] = 0`.**

**Repeated at clinical separation, ρ = 20 mm** — 1224 scattering events per detected photon,
4.17 mm of overburden — stage 1 gets *better* (leakage 0.90, peak **4.8σ**) and stage 2 collapses
identically (§4b). **The failure is not geometry, not depth, and not the detector.**

**`OVERBURDEN.md` §2's own mitigation was then tried in its own form** — evaluate the estimator
inside windows short enough that the carrier is frozen, and pool across windows, which recovers
0.254 of 0.452 for `|U|` at `τ_H` = 60 ms. In windows validated against a frozen-carrier control it
recovers **−0.8σ** for the EPR route (§5b).

That is the specification's third outcome: **the optical claim is restricted to solids and to
cold or halted-perfusion tissue.** The consequences are in *What this changes*, at the end. The
three structural reasons the spec gives for expecting survival are taken one at a time in §4a —
the first is falsified by the data, the second is correct and insufficient, and the third is
falsified by both algebra and measurement.

Everything below was run 2026-09-02. Scripts and data are in this directory; the transport lives
in `jtissue` on branch `feat/irreversibility` as `examples/irreversibility_epr_transport.py`.

---

## 0. Before anything else: three things that had to be checked first

**The old result's error bar was on the wrong axis, and it survives being moved.**
`single_detector.py`'s `run()` draws **one** displacement trace per arm and then loops `n_draws`
times over the *speckle phase*. Its s.e. is therefore speckle-to-speckle, and `OVERBURDEN.md`
records exactly this trap firing on 2026-08-14, where four monotone points with real error bars
became no effect at all once the traces were made independent. `epr_axis_check.py` re-runs the
synthetic experiment three ways at 24 draws:

| φ_rms (rad) | z, ONE-TRACE *(the original)* | z, INDEP *(independent traces)* | z, PAIRED |
|---|---|---|---|
| 0.006 | −1.3 | −0.4 | −0.9 |
| 0.063 | 3.1 | 1.9 | 1.5 |
| **0.634** | **3.7** | **4.1** | **4.8** |
| **3.169** | **4.8** | **2.3** | **4.6** |
| 15.85 | 0.3 | 1.0 | 1.3 |
| 63.39 | 0.0 | −0.4 | −0.1 |

**It holds.** The window's lower edge thins (3.1 → 1.5–1.9 at φ = 0.063) and the core does not.
Unlike the 2026-08-14 case, this one was measuring the right thing by luck rather than by design.
Every number in this document uses independent traces.

**PAIRED**, used throughout below, gives test and null the same underlying noise (`a`, `xi`), the
same speckle phases and the same carrier realisation, differing only in `α`, so the difference is
taken inside a draw. Note the isolated control must be read **unpaired**: with `y_b ≡ 0` the trace
does not depend on `x_B` at all, so a paired isolated control returns exactly 0.00000 with zero
variance — which checks that the pairing is exact and says nothing about the physics.

**The estimator itself was verified independently** (`epr_estimator_check.py`), because the whole
result is a difference of `ordinal_epr` against its own null and a bug in it would be invisible in
every table:

1. a second implementation, written differently (scipy `rankdata`, tuple-keyed counting, KL
   assembled term by term) agrees to **8.9e-16**;
2. the symmetrised KL is even under time reversal — `EPR(x) − EPR(x[::-1]) = 0` exactly;
3. an OU trace (stationary scalar Gaussian, hence exactly reversible) gives **0.00041 ± 0.00005**
   at 100 000 samples — this is the finite-data floor, and it is what the matched null subtracts.
   At 20 000 samples the same floor is 0.0028, ~7× larger, which is why the null must be the
   **same length**;
4. a sawtooth gives 5.01, **12 000×** that floor — without this, 1–3 are also passed by a function
   that returns a constant.

**`OVERBURDEN.md` §2's `|U|` decay reproduces from a fresh implementation** (`epr_real_transport.py
gram`, written from `brownian_overburden.py`'s docstring rather than copied), and doing so **resolves a discrepancy in
the record**: `OVERBURDEN.md`'s table is `T = 20 s`, while the committed `brownian_overburden.py`
is `N_STEPS = 60_000`, i.e. `T = 6 s`. At `T = 20 s` the fresh implementation gives

| τ_H | `OVERBURDEN.md` §2 | fresh implementation, T = 20 s |
|---|---|---|
| frozen | 0.44519 / null 0.00321 | 0.45001 / 0.00597 |
| 6 ms | 0.00600 / 0.00302 | 0.00581 / 0.00282 |
| 0.6 ms | 0.00503 / 0.00398 | 0.00476 / 0.00369 |
| 0.06 ms | 0.00308 / 0.00347 | 0.00352 / 0.00270 |

`brownian_overburden.py` as committed (T = 6 s) gives 0.45201 / 0.02894 / 0.01117 at
frozen / 60 ms / 6 ms — consistent, and slower to decay because `√(τ_H/T)` is larger. **The
comparison curve used in §3 below is re-run at T = 10 s**, this document's own trace length, so the
two estimators share an x-axis and a T.

---

## 1. The transport, and the one number that decides whether the route can work at all

`jtissue` Monte Carlo, tissue-realistic optics, **one** source and **one** detector, with both
dynamic regions buried under the same banana. Host `μ_s = 10 /mm`, `g = 0.9` (so `μ_s' = 1 /mm`),
`μ_a = 0.01 /mm`, `n = 1.4`, slab 140×140×60 mm; regions at ×10 scattering contrast, radius
1.5 mm, centres 3.33 mm deep, so **1.83 mm of static overburden** above each. Pencil source at
(−ρ/2, 0), 3 mm detector disc at (+ρ/2, 0), ρ = 10 mm. 200 000 photons, 2000 MC steps,
**642 scattering events per detected photon**.

`irreversibility_deep.py`'s two-detector geometry is wrong for this route and that is why a new one
exists: it puts one region under each of two separate bananas and earns a leakage of **0.02**,
while the ordinal-EPR route *requires* the detector to see both regions. Sliding the region pair
along the banana is the only knob that changes leakage, with ρ, depth, optics and photon count all
fixed:

| config | region separation | shift | photons in mask | Y_A | Y_B | **leakage** | **ρ_AB** | Y_host |
|---|---|---|---|---|---|---|---|---|
| `balanced` | 5.0 mm | 0 | 1499 | 9.384 | 5.456 | **0.581** | **−0.003** | 49.41 |
| `tight` | 3.4 mm | 0 | 1514 | 8.036 | 6.138 | **0.764** | +0.080 | 50.32 |
| `offset` | 5.0 mm | +2.5 mm | 1642 | 7.425 | 2.985 | **0.402** | +0.040 | 50.55 |
| `split` | 10.0 mm | 0 | 1668 | 6.773 | 3.543 | **0.523** | −0.011 | 49.46 |

**What the geometry actually delivers is leakage 0.40–0.76**, not the synthetic version's imposed
1.0 and not the deep sweep's 0.02. It never reaches 1 even with the regions symmetric about the
banana's midpoint, because the source is a *pencil* and the detector a 3 mm *disc*: reciprocity
does not make the sensitivity map symmetric about x = 0, fluence is peaked at the injection point,
and the region nearer the source sees more momentum transfer at every shift.

**`ρ_AB` is the number that decides the route, and it is the one the synthetic detector got right
for the wrong reason.** This testbed's dynamics have `C_AA(τ) ≡ C_BB(τ)`, so for a Gaussian process
**time reversal is exactly the A↔B swap**. A detector whose response is symmetric under that swap —
`β_{A,p} = β_{B,p}` for every photon p — therefore returns an *exactly* reversible trace and zero
EPR, however nonlinear it is and however large φ is. So the mean leakage is not the enabling
quantity; the **per-photon** decorrelation of `√Y_A` from `√Y_B` is. `single_detector.py` drew
`y_a` and `y_b` from *independent* lognormals, which assumed that decorrelation rather than
measuring it.

**Real transport delivers it: `ρ_AB` = −0.003 to +0.080 across all four geometries.** Photons that
go deep enough to see one region are not the photons that see the other. The route's door is open
on real transport, and it is open by a mechanism the synthetic version never articulated.

**One thing the synthetic detector got badly wrong, and it moves both edges of the window.** Real
per-photon `√Y` is far more dispersed than a lognormal(0, 0.55):

| | mean √Y | sd | **sd/mean** |
|---|---|---|---|
| synthetic `y_a` | 3.745 | 1.018 | 0.272 |
| **real Y_A** | 1.537 | 2.644 | **1.720** |
| **real Y_B** | 1.081 | 2.116 | **1.957** |
| real Y_host | 7.558 | 2.639 | 0.349 |

**6.3× wider in relative terms.** Most detected photons barely graze a region and a few plough
through it. Quoted `φ_rms = √(Y̅) k₀ √(2/3) σ_r` uses the weight-mean `Y`, the conventional DCS
definition, but the *photons* are spread over more than a decade around it — so a few reach φ ~ 1
while the mean is still 0.06, and a few alias while the mean is still 3. Both edges of the window
move down, and §2 below shows they do.

**And the host dominates the phase.** `Y_host = 49.4` against `Y_A = 9.4`: a detected photon picks
up ~5× more momentum transfer in the static host than in the region it is supposed to report.
That is a measured number, not an assumption, and it is the reason §4 comes out the way it does.

---

## 2. Stage 1 — real transport, frozen carrier. All three predictions hold.

`balanced` geometry, 1499 photons, frozen speckle carrier, 24 **independent** displacement traces
of 100 000 steps (T = 10 s), ordinal embedding m = 4, delay 2, matched α = 0 null at every point.
The measurement chain is the full nonlinear `|E|²` — verified bit-identical to
`verify_estimator.intensity` with the carrier switched off — with no linearisation anywhere.

![stage 1](figures/fig-epr-real-transport.png)

| σ_r | φ_rms (rad) | EPR test | EPR null | **difference** | ± | **z** | isolated control, z |
|---|---|---|---|---|---|---|---|
| 2e-7 | 0.006 | 0.00062 | 0.00049 | +0.00013 | 0.00012 | 1.1 | −0.9 |
| 2e-6 | 0.056 | 0.00309 | 0.00054 | **+0.00255** | 0.00082 | **3.1** | −1.8 |
| 2e-5 | **0.561** | 0.00873 | 0.00052 | **+0.00822** | 0.00192 | **4.3** | −0.5 |
| 1e-4 | 2.803 | 0.00108 | 0.00053 | **+0.00055** | 0.00014 | **3.9** | −0.9 |
| 5e-4 | 14.014 | 0.00047 | 0.00042 | +0.00006 | 0.00007 | 0.8 | +0.1 |
| 2e-3 | 56.056 | 0.00041 | 0.00052 | −0.00011 | 0.00007 | −1.7 | +0.6 |

**Prediction 1 — vanishes as σ_r → 0.** +0.00013 ± 0.00012 at φ = 0.006, z = 1.1. Consistent with
zero, as the scalar-Gaussian theorem requires: at linear order the trace is a stationary scalar
Gaussian process, exactly reversible, and no estimator of any order can rescue it.

**Prediction 2 — significant once φ ~ 1 rad.** z = 3.1, 4.3, 3.9 across φ = 0.056 → 2.8.

**Prediction 3 — a detector seeing one region returns zero at every φ.** Zeroing the B response
gives |z| ≤ 1.8 across four decades, with no structure. An instantaneous function of a reversible
process is reversible, however nonlinear.

**It is not flat in σ_r**, which is the artefact test the spec set: rise, peak, fall, over four
decades. **And the null is flat at 0.0004–0.0006 everywhere**, consistent with the
100 000-sample finite-data floor measured independently on OU traces in §0 (0.00041 ± 0.00005) —
a little above it, as a non-Gaussian speckle intensity should be.

**The window on real transport is φ ≈ 0.06 – 3 rad**, against the synthetic detector's 0.5 – 5.
Both edges moved *down*, and by roughly the factor §1 predicts: real per-photon `√Y` is 6.3× more
dispersed, so a few photons reach the nonlinear regime while the mean phase is still 0.06, and a
few alias while the mean is still 3. **This matters for the operating point.** DCS at ρ = 25 mm
runs at φ = 1.18 rad — inside the real-transport window, as it was inside the synthetic one, and
now with a margin on the *upper* side of only ~2.5× rather than ~4×.

## 3. Stage 3 — the photon floor. There isn't one.

*(Out of order deliberately: stage 3 is another frozen-carrier result and belongs beside stage 1.
Stage 2 is §4, because it is the answer.)*

Same conditions at σ_r = 2e-5, with a **fresh random photon subset drawn per trace** at every
count — `Y` is heavy-tailed, so an 8-photon mask's mean `Y` is mostly which 8 photons it got, and
holding one subset fixed would report the scatter of a single small detector as if it were the
scatter of small detectors.

![photon floor](figures/fig-epr-photons.png)

| photons in mask | 8 | 16 | 32 | 64 | 128 | 256 | 512 | 1024 | 1499 |
|---|---|---|---|---|---|---|---|---|---|
| difference (×10⁻³) | 7.26 | 5.96 | 4.66 | 6.94 | 8.01 | 6.02 | 5.72 | 4.99 | 8.22 |
| ± (×10⁻³) | 2.60 | 1.45 | 0.77 | 1.86 | 2.54 | 1.63 | 1.04 | 1.17 | 1.92 |
| **z** | 2.8 | 4.1 | 6.1 | 3.7 | 3.2 | 3.7 | 5.5 | 4.3 | 4.3 |

**No trend and no floor down to 8 photons.** This mirrors `|U|`, which is photon-count invariant
for a different reason (it divides the detector response out), and it means the same thing here:
**the photon budget is not what this route is short of.** Stage 3 was run because stages 1–2 were
supposed to gate it; it is reported because it is cheap, unambiguous, and it removes one candidate
explanation for §4.

---

## 4. Stage 2 — the live carrier. This is the answer, and it is no.

A Brownian host does not add a coordinate to the response vector, because each photon accumulates
its own phase walk over the scatterers *it* visited. It makes the frozen speckle phase `ψ_p` drift.
Two carrier models, implemented independently, both calibrated so that `τ_H` means the **1/e field
decorrelation time of the detected speckle** — the quantity in-vivo DCS reports, and the quantity
`OVERBURDEN.md` §2's `τ_H` means:

- **`ar1`** — `OVERBURDEN.md` §2's own machinery lifted into phase: a stationary OU process, the same amplitude
  (σ_ψ = 2π rad) for every photon, with `τ_OU = −τ_H / ln(1 − 1/σ_ψ²)` so that
  `⟨e^{iΔψ}⟩ = 1/e` at exactly `τ = τ_H`.
- **`dws`** — photon by photon, which `OVERBURDEN.md` lists as a limit of its §2 (*"carrier
  decorrelation is modelled as an AR(1) vector process, not photon-by-photon"*).
  `δψ_p(t) = √(2/3) k₀ √(Y_{H,p}) x_{H,p}(t)` with `x_{H,p}` an independent Wiener walk of
  diffusivity `D_B`. The detected field then decays as `Σ_p w_p exp(−2k₀²Y_{H,p}D_B τ) / Σ_p w_p`
  — a **mixture** over the mask's own `Y_host` distribution, non-exponential, as a real DCS `g₁`
  is — and `D_B` is solved by bisection so that mixture reaches 1/e at `τ_H`. **So this carrier's
  amplitude is measured from the transport's own `Y_host`, not swept.**

Measured against the traces themselves (`calibrate`), the 1/e time comes out at 1.16, 0.96, 1.02×
the requested `τ_H` for `ar1` and 1.07, 1.08, 1.01× for `dws` at 60 / 6 / 0.6 ms. At
`τ_H` = 0.06 ms both floor at 0.1 ms, which is `DT` — the carrier decorrelates faster than the
sampling interval, so that point is a white carrier and `τ_H` is not resolvable there.
`OVERBURDEN.md` §2 had the same limit.

![stage 2](figures/fig-epr-carrier.png)

`balanced` geometry, σ_r = 2e-5 (φ_rms = 0.561 rad, the peak of the §2 window), 24 independent
traces, matched α = 0 null at every cell.

| τ_H | N_eff = T/τ_H | EPR test | EPR null | **difference** | ± | **z** | fraction of frozen |
|---|---|---|---|---|---|---|---|
| **frozen** | 1 | 0.00873 | 0.00052 | **+0.00822** | 0.00192 | **4.3** | 1.000 |
| `ar1` 60 ms | 167 | 0.00048 | 0.00055 | −0.00007 | 0.00006 | −1.2 | **−0.009** |
| `ar1` 6 ms | 1 667 | 0.00041 | 0.00040 | +0.00001 | 0.00004 | 0.2 | +0.001 |
| `ar1` 0.6 ms | 16 667 | 0.00042 | 0.00051 | −0.00009 | 0.00006 | −1.5 | −0.011 |
| `ar1` 0.06 ms | 166 667 | 0.00048 | 0.00052 | −0.00004 | 0.00008 | −0.5 | −0.005 |
| `dws` 60 ms | 167 | 0.00047 | 0.00045 | +0.00002 | 0.00005 | 0.4 | +0.002 |
| `dws` 6 ms | 1 667 | 0.00052 | 0.00055 | −0.00003 | 0.00007 | −0.4 | −0.004 |
| `dws` 0.6 ms | 16 667 | 0.00042 | 0.00051 | −0.00010 | 0.00006 | −1.6 | −0.012 |
| `dws` 0.06 ms | 166 667 | 0.00046 | 0.00049 | −0.00003 | 0.00006 | −0.4 | −0.004 |

**Zero at every τ_H, under both carriers.** Not degraded — gone. The EPR of the *test* arm itself
falls from 0.00873 to 0.00041–0.00052, which is the finite-data floor: the irreversible signature
is not merely buried in noise, it is absent from the ordinal-pattern distribution.

**Against `|U|` on the same axis and the same trace length** (`gram`, T = 10 s):

| τ_H | \|U\| driven | \|U\| null | \|U\| fraction of frozen | **EPR fraction of frozen** |
|---|---|---|---|---|
| frozen | 0.45233 | 0.00499 | 1.000 | **1.000** |
| 60 ms | 0.02401 | 0.00390 | **0.053** | **−0.009 ± 0.007** |
| 6 ms | 0.00670 | 0.00422 | 0.015 | +0.001 ± 0.005 |
| 0.6 ms | 0.00631 | 0.00517 | 0.014 | −0.011 ± 0.007 |
| 0.06 ms | 0.00496 | 0.00391 | 0.011 | −0.005 ± 0.010 |

**At τ_H = 60 ms — sixty times τ_c, the one place `|U|` still has something — `|U|` retains 5.3% of
its frozen value against a null at 0.9%, and the EPR difference retains nothing.** Below that both
are on their floors. So the answer to the spec's question is not merely "EPR floors too": **on the
one point of the sweep where the comparison discriminates, the single-detector route is worse.**

**No false positive anywhere**, which matters as much as the null result. Brownian motion is
reversible, it adds no arrow, and the α = 0 null stays at 0.0004–0.0006 across five decades of
`τ_H` — flat, and identical to the isolated control's floor and to the OU floor measured in §0.
**This is signal destruction, not contamination**, exactly as `OVERBURDEN.md` §2 found for `|U|`.

### The other half of the mechanism: the host owns the phase

§4a takes the spec's structural argument apart on its own terms — the short version is that the
quadratic coefficient's ensemble mean vanishes just as the linear one's does, so a decorrelating
carrier averages *both* away. That is the coefficient half. There is a second half, and it is
specific to an estimator that reads a *distribution* rather than a moment:

**The KL divergence is a *relative* measure, and a live host adds a large reversible component to
the very trace it is read from.** `Y_host = 49.4` against `Y_A = 9.4` (§1): the host imposes ~5×
the momentum transfer of the region a detected photon is meant to report. Once the host is alive,
`I(t)` is dominated by speckle boiling — large, slow, and perfectly reversible. The ordinal
patterns inside a 0.6 ms embedding window then mostly report that component, the forward and
reversed pattern distributions are driven together, and the irreversible part is **diluted** rather
than averaged away. Nothing cancels; the signal is simply outvoted.

**So the two routes fail through the same door and one extra one**, and the reason is
the one number neither route controls: in diffuse reflectance most momentum transfer happens in the
overburden, not in the region of interest. `OVERBURDEN.md` §1 already said this about
misattribution ("*at ρ = 20–30 mm most momentum transfer happens in the overburden, so h ≥ 1 is the
honest operating point*"). It is the same fact, now measured on this geometry, doing the damage a
second way.

## 4a. The spec's three structural reasons, taken one at a time

The replay specification gives three reasons to expect route 2 to survive a live carrier, and asks for
the third to be checked directly because it predicts a specific measurable signature. All three are
addressed here. **The first is falsified by data already in §4, the second is correct and
insufficient, and the third is falsified by algebra and then by measurement.**

**1. "Ordinal patterns are local in time. With m = 4, τ = 2 a pattern spans 7 samples; the
requirement collapses from `τ_H ≫ T` to `τ_H ≫ 7·Δt`."**

At `Δt` = 0.1 ms, 7 samples is **0.7 ms**. At `τ_H` = 60 ms the carrier is **86× slower** than
that — deep inside the claimed requirement — and §4 measures the difference at
−0.00007 ± 0.00006. Gone. **The locality is real and it is not sufficient**, because the estimator
does not read one pattern: it reads a *histogram* accumulated over the whole trace, and that
histogram is pooled across ~T/τ_H carrier realisations even though each individual pattern saw a
frozen one.

**2. "The estimator counts rather than sums, so it cannot suffer sign cancellation."**

Correct, and §4 says the same thing from the other side: nothing here cancels. But **being immune
to cancellation is not being immune to averaging.** A histogram pooled over many carriers is the
carrier-*average* histogram, and the forward and reverse carrier-average histograms are closer
together than any single realisation's pair. The difference is diluted rather than cancelled, and
it reaches the same place.

**3. "The signal is EVEN in the carrier — under `R → −R` the linear term flips and the quadratic
term is unchanged."** The premise is right. The conclusion does not follow, and the algebra says so
before any run.

Expand `E(t) = Σ_p a_p(t) e^{iθ_p(t)}` in the *region* phase `θ_p = Σ_r β_{r,p} x_r`, with
`a_p(t) = √w_p e^{i[ψ_p + δψ_p(t)]}` the carrier, and write
`A₀ = Σ_p a_p`, `B_r = Σ_p a_p β_{r,p}`, `C_rs = Σ_p a_p β_{r,p} β_{s,p}`:

```
I₀ = |A₀|²
I₁ = Σ_r R_r x_r        R_r  = −2 Im( conj(A₀) B_r )                        <- LINEAR
I₂ = Σ_rs G_rs x_r x_s  G_rs = Re( B_r conj(B_s) ) − Re( conj(A₀) C_rs )    <- QUADRATIC
```

`R_r` is the response vector of the linear theory; `G_rs` is the quadratic coefficient the ordinal
route lives on. Now average over independent uniform speckle phases, where
`E[a_p conj(a_q)] = w_p δ_pq`:

```
E[ Re(B_r conj(B_s)) ] = Σ_p w_p β_{r,p} β_{s,p}
E[ Re(conj(A₀) C_rs) ] = Σ_p w_p β_{r,p} β_{s,p}        the same sum
                                              ⟹   E[G_rs] = 0   exactly
```

> **The quadratic coefficient's ensemble mean over speckle realisations vanishes — by the same
> cancellation that gives `E[M_ij] = 0` for the Gram route.** `G` is indeed invariant under a
> global phase, and it is indeed the term `|U|` does not use. Neither fact protects it from being
> averaged away, because what a decorrelating carrier does is not flip a sign: it *samples* `G`
> over `N_eff = T/τ_H` independent draws of a zero-mean quantity.

**Measured, on real transport** (`decompose`, σ_r = 2e-5 → φ = 0.561 rad, `ar1` carrier, 24
independent traces; `|⟨R⟩|` and `‖⟨G⟩‖` are time averages over the trace, normalised to their
frozen-carrier values):

| τ_H | **\|⟨R⟩\| / frozen** | √(τ_H/T) *predicted* | **‖⟨G⟩‖ / frozen** | EPR, full trace | EPR, I₀+I₁ (linear) | EPR, I₀+I₂ (quadratic) |
|---|---|---|---|---|---|---|
| frozen | 1.000 | 1.000 | 1.000 | **+0.00822** | **−0.00000** | **+0.01661** |
| 60 ms | **0.0799** | 0.0775 | **0.0766** | −0.00010 | −0.00004 | −0.00001 |
| 6 ms | **0.0303** | 0.0245 | **0.0261** | +0.00001 | +0.00007 | −0.00009 |
| 0.6 ms | **0.0091** | 0.0077 | **0.0079** | −0.00009 | +0.00002 | +0.00000 |
| 0.06 ms | **0.0031** | 0.0024 | **0.0041** | −0.00008 | +0.00006 | +0.00005 |

![decomposition](figures/fig-epr-decompose.png)

**Both decay, and both sit on `√(τ_H/T)` across three decades of `τ_H`.** The linear coefficient
does exactly what `OVERBURDEN.md` §2 says it does — 0.0799 / 0.0303 / 0.0091 / 0.0031 against a
predicted 0.0775 / 0.0245 / 0.0077 / 0.0024 — which is that mechanism confirmed for the first time
on real transport, and for a *single-detector* observable rather than a detector pair. **And the
quadratic coefficient does the same thing: 0.0766 / 0.0261 / 0.0079 / 0.0041**, indistinguishable
from the linear one over the whole range and nowhere near the flat line at 1 that the structural
argument predicts. The prediction the spec asked to be checked — *"the linear
part decays as √(τ_H/T) while the quadratic part stays flat"* — is false in its second half.

**Read the last three columns with the residual column in hand.** At φ = 0.561 the second-order
expansion is *not* convergent — `std(I − (I₀+I₁+I₂)) / std(I)` is **1.87**, the truncation is
larger than the trace, and `I₀+I₂` is a constructed observable rather than a faithful piece of the
real intensity. So the run was repeated at φ = 0.056, where the same residual is **0.022** and the
expansion is good to 2%:

| φ_rms | residual | EPR, full trace | EPR, I₀+I₁ (linear) | EPR, I₀+I₂ (quadratic) |
|---|---|---|---|---|
| 0.056 | **0.022** | +0.00255 | **−0.00000** | **+0.01661** |
| 0.561 | 1.87 | +0.00822 | **−0.00000** | **+0.01661** |

**The `⟨R⟩` and `⟨G⟩` columns carry no such caveat** — they are exact derivatives of `|E|²` at
`x = 0`, so they depend on the carrier alone and not on `σ_r` at all. They came out identical in
the two runs to four decimals (0.0799 / 0.0766 at 60 ms in both), which is the check that they are
what they claim to be. The falsification above rests on them alone. The full-trace column
separately reproduces §2's measurement exactly (+0.00255 and +0.00822) from a different code path.

**And at φ = 0.056, where the decomposition is faithful, the isolated quadratic trace dies too:**

| τ_H | EPR, full trace | EPR, I₀+I₁ (linear) | EPR, I₀+I₂ (quadratic) | residual |
|---|---|---|---|---|
| frozen | +0.00255 | −0.00000 | **+0.01661** | 0.022 |
| 60 ms | +0.00000 | −0.00003 | **−0.00002** | 0.002 |
| 6 ms | +0.00003 | +0.00002 | **+0.00000** | 0.002 |
| 0.6 ms | +0.00005 | +0.00004 | **+0.00002** | 0.002 |
| 0.06 ms | +0.00005 | +0.00005 | **−0.00001** | 0.002 |

That is the statement in its strongest form. It is not that the full trace loses the arrow while
the quadratic part keeps it and is merely swamped — **the quadratic part, isolated and measured on
its own with a 0.2%-faithful expansion, has no arrow left either.**

**Two things in that table are worth keeping for their own sake, independent of the negative
result.**

- **EPR of the linear-only trace is −0.00000 at frozen carrier, at both phases.** Not small: zero
  to five decimals, with the full trace at +0.00822 in the same run. That is the scalar-Gaussian
  theorem confirmed *directly*, rather than inferred from the σ_r → 0 limit as in §2 above.

- **EPR of the quadratic trace is +0.01661 at *both* phases — identical to five decimals — and that
  is not a coincidence.** At a frozen carrier `I₀ = |A₀|²` is *constant in time*, so the ordinal
  patterns of `I₀ + I₂` are the patterns of `I₂` alone, and `I₂ = Σ_rs G_rs x_r x_s` scales with
  `σ_r²`. Ordinal statistics are invariant under scaling. **So 0.01661 is a φ-independent ceiling:
  the whole arrow the quadratic coupling can deliver, at any phase.**

**Which reinterprets stage 1's φ window, and this is the most useful thing in this section.** The
standing story (the paper's §7, and §2 above as first written) is that the window exists because
"the nonlinear door opens" at φ ~ 1 rad. **It does not.** The quadratic coupling's arrow is at full
strength — 0.01661 — at *every* φ, including φ = 0.056 where the full trace manages only 0.00255.
What changes with φ is how much of the trace the **reversible linear term** occupies:

| φ_rms | 0.056 | 0.561 |
|---|---|---|
| full trace / quadratic ceiling | 0.15 | **0.49** |

**The window is the linear term getting out of the way, not the quadratic term switching on.** At
small φ the trace is dominated by `I₁`, which carries no arrow, and the pattern histogram is
diluted; as φ grows the quadratic term catches up and the fraction recovered rises toward the
ceiling; at the top the expansion fails and the per-photon phases alias. That is a mechanism for
the window's *shape* rather than a restatement of its existence, and it is measured rather than
argued.

## 4b. The clinical separation, ρ = 20 mm — the ratio that does the damage, tripled

§7 first argued that stage 2 should be *worse* at clinical separation, because `Y_host / Y_own`
grows with ρ, and flagged that as an argument rather than a measurement. **It is now a
measurement.** Same geometry rule at ρ = 20 mm: regions 2.5 mm in radius at 6.67 mm depth, so
4.17 mm of static overburden; 2.8 million photons at 2400 MC steps, 1482 in the mask.

| | ρ = 10 mm | **ρ = 20 mm** |
|---|---|---|
| scattering events per detected photon | 642 | **1224** |
| static overburden | 1.83 mm | **4.17 mm** |
| `Y_own` | 9.38 | 6.34 |
| **`Y_host`** | 49.4 | **110.3** |
| **`Y_host / Y_own`** | **5.3** | **17.4** |
| leakage the geometry earns | 0.581 | **0.901** |
| ρ_AB | −0.003 | −0.013 |

**1224 events is inside the 1.2–1.5×10³ that the paper (§4.1b) records for a clinical reflectance
measurement**, so this is the operating point rather than an extrapolation toward it.

**Stage 1 gets *better* here**, which is worth stating because it is the opposite of what one might
assume about depth:

| σ_r | φ_rms | difference | ± | **z** | *(ρ = 10 for comparison)* |
|---|---|---|---|---|---|
| 2e-7 | 0.005 | −0.00006 | 0.00006 | −1.0 | 1.1 |
| 2e-6 | 0.046 | +0.00217 | 0.00076 | **2.8** | 3.1 |
| 2e-5 | **0.461** | **+0.01071** | 0.00222 | **4.8** | 4.3 |
| 1e-4 | 2.304 | +0.00032 | 0.00011 | **3.0** | 3.9 |
| 5e-4 | 11.519 | +0.00014 | 0.00007 | 2.0 | 0.8 |
| 2e-3 | 46.075 | +0.00002 | 0.00005 | 0.4 | −1.7 |

The frozen-carrier signal rises from +0.00822 to **+0.01071** and the peak significance from 4.3σ
to **4.8σ**. The reason is in the table above: burying the regions deeper under a longer banana
pushes the earned leakage from 0.581 to **0.901** while leaving `ρ_AB` at −0.013. **The geometry
that a clinical probe actually produces is a *better* detector for this route than the shallow
one** — more balanced, and still with the two per-photon responses uncorrelated.

**And stage 2 collapses exactly as it did at ρ = 10, under both carriers:**

| τ_H | `ar1` difference | ± | z | `dws` difference | ± | z |
|---|---|---|---|---|---|---|
| **frozen** | **+0.01071** | 0.00222 | **4.8** | **+0.01071** | 0.00222 | **4.8** |
| 60 ms | +0.00003 | 0.00007 | 0.4 | +0.00004 | 0.00008 | 0.5 |
| 6 ms | −0.00015 | 0.00008 | −1.8 | +0.00001 | 0.00006 | 0.2 |
| 0.6 ms | −0.00004 | 0.00008 | −0.5 | −0.00000 | 0.00006 | −0.1 |
| 0.06 ms | −0.00006 | 0.00005 | −1.2 | +0.00002 | 0.00006 | 0.3 |

**So the two axes come apart cleanly, and that is the useful thing this section adds.** Going to
clinical separation *helps* the route on every axis it controls — leakage, `ρ_AB`, photon count,
even the peak significance — and changes the live-carrier answer not at all. **Whatever is wrong
here is not geometry, not depth and not the detector.** **The decomposition at ρ = 20 says the same, and sharpens it:**

| τ_H | `\|⟨R⟩\|` / frozen | √(τ_H/T) | `‖⟨G⟩‖` / frozen | **G / R** | EPR, I₀+I₂ |
|---|---|---|---|---|---|
| frozen | 1.000 | 1.000 | 1.000 | 1.00 | **+0.02448** |
| 60 ms | 0.0621 | 0.0775 | 0.1100 | 1.77 | +0.00004 |
| 6 ms | 0.0226 | 0.0245 | 0.0324 | 1.43 | −0.00001 |
| 0.6 ms | 0.0066 | 0.0077 | 0.0111 | 1.68 | −0.00002 |
| 0.06 ms | 0.0028 | 0.0024 | 0.0047 | 1.68 | −0.00008 |

The quadratic coefficient sits a **constant factor 1.4–1.8 above** the linear one and falls on the
**same power law** — not the flat line the structural argument needs. Across the sweep both drop by
two to three orders of magnitude, and the isolated quadratic trace goes to zero with them. **A
heavier host does not protect the term that was supposed to be protected; it just raises the
ceiling that then gets destroyed** — the frozen-carrier quadratic ceiling is 0.02448 here against
0.01661 at ρ = 10, because leakage is higher, and none of it survives.


## 5. Two mitigations, tried

`OVERBURDEN.md` §2 gets **0.254 of 0.452 back** for `|U|` at `τ_H` = 60 ms by windowing the trace
at `τ_H`, where the carrier *is* frozen, and pooling across windows. Two single-detector analogues
were tried. **Neither recovers anything.**

### 5a. A centred high-pass — remove the carrier's slow component

**It cannot fabricate an arrow, and that is checked rather than asserted.** A centred moving
average of odd length commutes with time reversal exactly — `highpass(x)[::-1] == highpass(x[::-1])`
to 1.1e-13, asserted in `epr_estimator_check.py`. A *causal* filter does not commute and would
manufacture an arrow out of a reversible trace. The filter also raises the estimator's finite-data
floor, so the matched α = 0 null is recomputed under the filter at every cell.

σ_r = 2e-5, `ar1` carrier, 24 independent traces:

| τ_H | high-pass off | 11 steps (1.1 ms) | 51 steps (5.1 ms) | 201 steps (20.1 ms) |
|---|---|---|---|---|
| **frozen** | +0.00822 (**4.3σ**) | +0.00403 (**4.0σ**) | +0.00802 (**4.2σ**) | +0.00807 (**4.2σ**) |
| **60 ms** | −0.00007 (−1.2σ) | −0.00004 (−0.6σ) | −0.00007 (−0.9σ) | −0.00004 (−0.6σ) |
| **6 ms** | +0.00001 (0.2σ) | −0.00005 (−1.0σ) | −0.00000 (−0.1σ) | −0.00008 (−2.0σ) |

**The frozen row is the control that makes the null rows mean something.** At 51 and 201 steps the
filter leaves the frozen-carrier signal intact — 0.00802 and 0.00807 against 0.00822 unfiltered —
so it is demonstrably not removing the physics. (At 11 steps = 1.1 ms it *does* cost half the
signal, because that is `τ_c` itself and the filter starts eating the dynamics it is meant to
preserve. That is the lower bound on a usable filter length, and it is measured.)

**With a filter proven not to destroy signal, nothing is recovered at any live `τ_H`.**

### 5b. Windowing at τ_H — `OVERBURDEN.md` §2's own mitigation, in its own form

The high-pass is a *different idea* from §2's (remove slow structure, rather than evaluate the
estimator per realisation). This is the same idea: compute the ordinal EPR **inside** windows short
enough that the carrier is frozen, and average across windows — "the estimator's own
per-realisation discipline, with nature supplying the draws instead of the RNG".

A short window inflates the estimator's finite-data floor enormously — §0 measures 0.00041 at
100 000 samples against 0.0028 at 20 000 — so the α = 0 null is recomputed at every window length.
The floor column below is the proof that this matters: at 60-step windows the *null itself* reads
6.06.

σ_r = 2e-5, `ar1` carrier, 24 independent traces. **Difference (z), with the EPR null in italics:**

| τ_H | whole trace | 60 steps = 6 ms | 600 steps = 60 ms | 6000 steps = 600 ms |
|---|---|---|---|---|
| | *null 0.0005* | *null 5.77–6.31* | *null 0.081–0.086* | *null 0.0076–0.0081* |
| **frozen** | +0.00822 (**4.3**) | −0.04269 (−1.2) | +0.00812 (**4.3**) | +0.00857 (**4.4**) |
| **60 ms** | −0.00007 (−1.2) | −0.00737 (−0.3) | −0.00069 (−0.8) | −0.00002 (−0.1) |
| **6 ms** | +0.00001 (0.2) | −0.02188 (−0.9) | +0.00013 (0.2) | +0.00038 (2.2) |
| **0.6 ms** | −0.00009 (−1.5) | +0.08092 (2.5) | +0.00101 (1.1) | +0.00005 (0.2) |

**The frozen row again does the work.** Windows of 600 and 6000 steps preserve the frozen-carrier
signal completely — 4.3σ and 4.4σ against 4.3σ unwindowed — so those two window lengths are
validated instruments. **The 60-step window is not**: it fails on its own frozen control at −1.2σ,
because a 54-pattern window cannot populate a 24-bin histogram (m = 4 has 4! = 24 ordinal
patterns, and a 60-step window at delay 2 yields 54 of them), and its null runs to 6.3. Any
number in that column is uninterpretable, including the +2.5.

**In the validated windows, at the `τ_H` where `OVERBURDEN.md` §2 recovers 56% for `|U|`, this
recovers −0.8σ.** That is the sharpest single comparison in this document: **§2's own mitigation,
applied in its own form and with its own discipline, rescues route 1 and does nothing whatever for
route 2.**

**The one cell that is not obviously nothing, and why it is not read as something.** τ_H = 6 ms in
the 6000-step window gives +0.00038 ± 0.00017, **z = 2.2**. Against it: 15 cells were tested, so
under the null ~0.7 of them are expected past |z| = 2; it is **non-monotone** — τ_H = 60 ms, which
is ten times *less* damaging, gives −0.1σ in the same window; and per non-negotiable 4 it was
re-run on fresh seeds (90210), where the same cell gives **−0.00012 ± 0.00033, z = −0.4** while
its frozen control still reads **+0.00436 ± 0.00111, 3.9σ**. **It does not reproduce.** It was
noise, and it is recorded here rather than dropped because a table with fifteen cells and no
2σ entries anywhere would be the more suspicious object.

## 6. The leakage axis — and mean leakage is not the controlling variable

Four geometries, frozen carrier, 24 independent traces each, at the two in-window phases. The only
thing that differs between rows is where the region pair sits along the banana.

| config | **leakage** | ρ_AB | Y_A / Y_B | φ = 0.5 rad: difference (z) | φ = 2.5 rad: difference (z) |
|---|---|---|---|---|---|
| `offset` | **0.402** | +0.040 | 7.43 / 2.99 | +0.01143 (**3.5**) | +0.00137 (**3.5**) |
| `split` | **0.523** | −0.011 | 6.77 / 3.54 | +0.00515 (**5.2**) | +0.00054 (**3.3**) |
| `balanced` | **0.581** | −0.003 | 9.38 / 5.46 | +0.00822 (**4.3**) | +0.00055 (**3.9**) |
| `tight` | **0.764** | +0.080 | 8.04 / 6.14 | +0.00496 (**4.9**) | +0.00076 (**4.3**) |

**Significant at every geometry, with no monotone dependence on leakage** — the largest difference
comes from the *lowest*-leakage geometry. That is the §1 argument confirmed: what the route needs
is the per-photon **decorrelation** of the two responses, not a balanced mean, and `ρ_AB` is near
zero in all four. It also means the route does not require an artificially contrived detector: any
of these geometries works, and all four are ones a single source–detector pair actually produces.

**This does not survive into stage 2.** Leakage was never the binding constraint; the carrier is.

---

## 7. Limits of these experiments — stated, not implied

- **~~One geometry family and one separation.~~ Two separations, ρ = 10 and 20 mm** — §4b, added
  after this list was first written, which turns the argument that used to sit here into a
  measurement. What remains untested on this axis is ρ = 25–30 mm and any geometry rule other than
  this one.
- **One transport realisation per configuration.** Each `npz` is one Monte Carlo seed. Photon
  statistics are covered (§3 resamples the mask) but transport-seed-to-transport-seed variation is
  not.
- **`τ_H` = 0.06 ms is below the sampling interval** (`DT` = 0.1 ms). At that point the carrier is
  white and `τ_H` is not resolvable; the measured 1/e time floors at one step. `OVERBURDEN.md` §2
  has the same limit at the same place.
- **Sampling faster was not tested.** The specification predicts that a smaller `DT` widens the
  φ window at its upper edge, which is aliasing rather than physics. That is a change to `DT` in
  the shared harness and it was left alone; the upper edge quoted in §2 above is therefore an
  aliasing-limited edge at this sample rate, not a physical one.
- **Ordinal parameters were not optimised.** m = 4, delay = 2 throughout, inherited from
  `single_detector.py`. The embedding window is 0.6 ms, which straddles τ₀ = 0.3 ms and sits
  inside τ_c = 1 ms — reasonable, and not tuned. A different (m, delay) might do better under a
  live carrier; nothing here rules that out.
- **Region motion is rigid and fully correlated within each region**, which the paper (§5) already
  flags as the best case for survival.
- **No shot or read noise.** Both would add a reversible component to `I(t)`, and §4's mechanism
  says that dilutes the KL further. Again conservative in the right direction, and again not
  measured.
- **`⟨G⟩ → 0` is a statement about the coefficient, not directly about the estimator.** The EPR is
  a nonlinear functional of the trace, so in principle it could feed on the *fluctuations* of
  `G(t)` about zero rather than on its mean. §4a covers that empirically rather than by argument —
  the isolated quadratic trace `I₀+I₂`, which contains those fluctuations in full, measures
  −0.00002 to +0.00002 at every live `τ_H` where the expansion is faithful — but the algebra alone
  would not have settled it, and it is worth being explicit that it did not.
- **The dynamics are the testbed's, not tissue's.** `C_AA ≡ C_BB` makes time reversal exactly the
  A↔B swap (§1). Real tissue compartments need not have identical autocorrelations, and if they
  do not, the swap is no longer a symmetry and the detector's *mean* response asymmetry becomes
  usable in a way it is not here. **That is the most interesting untested loophole in this
  document**, and it cuts in the direction of the route working better, not worse.

---

## 8. What this changes

**The optical claim was conditional on this route. The condition has now been tested and it fails.**
Stated as consequences:

1. **The optical claim is restricted to media with a frozen speckle carrier.** Solids, resin
   blocks, static tissue-mimicking phantoms, and cold or halted-perfusion organs. It is **not** a
   living-tissue programme as it stands, on *either* route. `OVERBURDEN.md` §2 already narrowed
   route 1 to that class; this narrows route 2 to the same class, and removes the escape hatch.

2. **The "two routes are complementary in regime" framing survives in φ and dies in τ_H.**
   the paper's §7 is right that route 2 owns the φ ≳ 1 rad regime where route 1's linear expansion
   fails, and right that a living instrument sits there (DCS at ρ = 25 mm, φ = 1.18 rad). §2 of
   this document confirms that on real transport, with the window measured at **φ ≈ 0.06–3 rad**.
   But φ and τ_H are **not** the same axis, and §7's central sentence — *"everything that
   disqualifies the correlation route in living tissue is what enables this one"* — is false as
   written. What disqualifies route 1 in living tissue is **two** things: large φ *and* a live
   carrier. Route 2 is immune to the first and not to the second. §7 needs rewriting; the
   ordinal-EPR route is the better-placed route **in phase**, and is not better placed overall.

3. **The binding constraint on this result is now one quantity, and it is not the estimator.** Both routes
   die because `Y_host ≫ Y_own`: **49.4 against 9.4** at ρ = 10 mm and **110.3 against 6.3** at
   ρ = 20 mm — a ratio of 5.3 rising to **17.4** as the probe becomes clinical (§4b).
   §4a shows route 2's quadratic coefficient decaying on the *same* `√(τ_H/T)` law as route 1's
   linear one, and §5b shows route 1's own mitigation doing nothing for route 2. **One cause, and
   now measured to be the same mechanism rather than merely the same outcome.** That reframes what to
   work on: not "one detector or two", but **suppressing the overburden's share of the accumulated
   phase** — path-length gating on the `opl` the transport already records, a short-separation
   reference channel, or interferometric/field-resolved detection. `OVERBURDEN.md` named those
   three for in-vivo speckle decorrelation; they are now prerequisites for *both* routes rather than an improvement to
   one.

4. **In-vivo speckle decorrelation is now the deciding item.** It was a photon-budget obstacle, then
   (`OVERBURDEN.md`) a quantified threat to route 1's estimator. It now decides whether there is an
   in-vivo optical route at all.

5. **the paper's §8's blocking item 1 is confirmed and sharpened.** It says the paper must claim
   *"the asymmetry survives diffuse transport"* and must not imply *"this can be measured in vivo
   as it stands"*. That is correct and it now applies to the single-detector route as well, which
   §7 currently offers as the way out. The envelope/mobility route
   (`verification/envelope_route.py`) is untouched by this document and remains the only untested
   candidate for the live-carrier problem.

6. **What is *not* damaged.** Stage 1 is a genuine advance and it stands on its own: the
   ordinal-EPR route now works on real Monte Carlo transport with real detector masks, at a
   leakage the geometry earns rather than one imposed, with the enabling quantity identified
   (`ρ_AB`) and measured, with a null and a control that both behave, and with no photon floor
   down to **8** detected photons, **at both ρ = 10 and ρ = 20 mm, and better at the clinical one**
   (§4b). In a frozen-carrier medium this is a working single-detector measurement of a
   time-reversal asymmetry, and that was not previously demonstrated on transport.

7. **The one direction this document actually opens, and it is about the estimator rather than
   the tissue.** §4a measures a **φ-independent ceiling of 0.01661** for the arrow carried by the
   quadratic coupling, against which the full trace recovers 0.15 at φ = 0.056 and 0.49 at
   φ = 0.561. The shortfall is the **reversible linear term diluting the pattern histogram** — its
   own EPR is −0.00000, it contributes nothing but noise, and at the operating point it is costing
   a factor of two. That reinterprets the paper's §7's "the nonlinear door opens at φ ~ 1 rad":
   the door is open at every φ, and what the window tracks is how much of the trace the useless
   linear term occupies. **So there is a defined thing to attack** — preprocessing that suppresses
   the linear-in-displacement part of `I(t)` relative to the quadratic part — with a known prize
   (up to 2× at the operating point, up to 6.5× at low φ) and a known ceiling. A centred high-pass
   is **not** it (§5a: it removes slow structure, not linear response). Whether anything is, is
   open, cheap, and independent of the carrier problem.

8. **The cheapest next measurement**, and it is a loophole rather than a fix: this testbed has
   `C_AA(τ) ≡ C_BB(τ)`, which makes time reversal **exactly** the A↔B swap and forces the route to
   live entirely on the per-photon response decorrelation `ρ_AB`. Real tissue compartments need not
   have equal autocorrelation times. Giving A and B different `τ_c` breaks the swap symmetry and
   should make the route *strictly* easier — `direction_test.py` already establishes that a 10%
   `τ_c` contrast is enough for the two-detector direction test. Whether that is enough to survive
   a live carrier is a one-parameter question, it reuses everything in this directory, and it is
   the only remaining reason not to close the route.

---

## 9. Reproduction

**Everything surprising here was run twice**, per the spec's fourth non-negotiable.

**The stage-2 collapse is reproduced by construction**, because the two carrier models are separate
implementations of the same physics with different amplitudes, different processes (bounded OU vs
Wiener), different per-photon structure (uniform vs `√Y_{H,p}`-weighted) and different random
streams. They agree to within noise at all four `τ_H` (§4).

**Fresh seeds** (`--seed 90210`, an independent set of 24 displacement traces, speckle phases and
carrier realisations):

| | seed 17 | seed 90210 |
|---|---|---|
| stage 1, φ = 0.561 | +0.00822 ± 0.00192 (**4.3σ**) | +0.00467 ± 0.00106 (**4.4σ**) |
| stage 1, φ = 2.803 | +0.00055 ± 0.00014 (**3.9σ**) | +0.00098 ± 0.00033 (**3.0σ**) |
| stage 2, τ_H = 60 ms | −0.00007 ± 0.00006 (−1.2σ) | +0.00008 ± 0.00007 (1.1σ) |
| stage 2, τ_H = 6 ms | +0.00001 ± 0.00004 (0.2σ) | −0.00006 ± 0.00006 (−0.9σ) |
| stage 2, τ_H = 0.6 ms | −0.00009 ± 0.00006 (−1.5σ) | −0.00002 ± 0.00008 (−0.3σ) |
| stage 2, τ_H = 0.06 ms | −0.00004 ± 0.00008 (−0.5σ) | −0.00002 ± 0.00006 (−0.3σ) |

**The significance reproduces; the amplitude does not, and that is worth stating plainly.** At
24 draws the magnitude moves by a factor 1.8 between seeds while z stays at 4.3–4.4. `|U|`
recovers the *realised* trace's own asymmetry rather than the ensemble value (`verify3.py`), and the same is evidently true here. **Read the significance and the sign of these
numbers, not their amplitude** — nothing in this document depends on the amplitude, and any future
use of the EPR difference as a *quantity* would need many more traces than 24.

**The stage-2 collapse is not specific to one phase.** Repeating the whole `τ_H` sweep at the
other in-window phase, φ = 2.803 rad: frozen +0.00055 (3.9σ), then 60 ms +0.00009 ± 0.00009
(0.9σ), 6 ms −0.00008 ± 0.00008 (−1.0σ), 0.6 ms −0.00007 ± 0.00007 (−1.0σ), 0.06 ms
−0.00006 ± 0.00004 (−1.4σ). Same collapse, same shape.

**And the leakage axis is four independent transport runs** (§6), all significant at frozen
carrier, which is a reproduction across *photons and geometry* rather than across seeds.

**One positive that did not survive reproduction is reported as such** — the +2.2σ cell in §5b's
windowed sweep, which on fresh seeds reads −0.4σ. Nothing in this document rests on it.

### Files

| file | what it is |
|---|---|
| `epr_real_transport.py` | the replay: carriers, `\|E\|²`, the stages, §2's `\|U\|` re-run |
| `epr_axis_check.py` / `.json` | which axis the old error bar averaged over (§0) |
| `epr_estimator_check.py` | five independent checks of `ordinal_epr` and the high-pass (§0, §5) |
| `plot_epr.py` | the four figures |
| `epr_stage1_balanced*.json` | §2, with the isolated control |
| `epr_stage2_balanced*.json` | §4, both carriers, and the φ = 2.803 repeat |
| `epr_decompose_balanced*.json` | §4a — the spec's linear/quadratic check, at two phases |
| `epr_stage1_rho20.json`, `epr_stage2_rho20.json`, `epr_decompose_rho20.json` | §4b — clinical ρ = 20 mm |
| `epr_stage3_balanced.json` | §3 |
| `epr_mitigate_balanced.json` | §5a — the high-pass |
| `epr_window_balanced.json` | §5b — §2's own windowed mitigation |
| `epr_leak_*.json` | §6 |
| `epr_calibrate_balanced.json` | the carriers' measured 1/e times |
| `epr_gram_matched.json` | `OVERBURDEN.md` §2's `\|U\|` decay at T = 10 s, for §4's comparison |
| `epr_repro_*_seed90210.json`, `epr_window_repro_seed90210.json` | §9 |

**The transport lives in `jtissue`**, necessarily — it imports `jtissue`:
`jtissue:examples/irreversibility_epr_transport.py`, branch `feat/irreversibility`. Its outputs
(the per-photon `.npz` files) are frozen in `data/`, so every replay below runs without `jtissue`.

```sh
# transport, once (needs jtissue; outputs frozen in data/)
python examples/irreversibility_epr_transport.py --rho 10 --photons 200000

# replay, from this directory
NPZ=data/epr_transport_balanced_rho10.npz
python epr_real_transport.py stage1   --npz $NPZ --draws 24
python epr_real_transport.py stage2   --npz $NPZ --sigma 2e-5 --carrier ar1,dws
python epr_real_transport.py stage3   --npz $NPZ --sigma 2e-5
python epr_real_transport.py mitigate  --npz $NPZ --sigma 2e-5 --taus frozen,60,6
python epr_real_transport.py decompose --npz $NPZ --sigma 2e-5   # the spec's stage-2 check
python epr_real_transport.py window    --npz $NPZ --sigma 2e-5 --taus frozen,60,6,0.6
python plot_epr.py

# the two checks that need no transport at all
python epr_estimator_check.py
python epr_axis_check.py
```
