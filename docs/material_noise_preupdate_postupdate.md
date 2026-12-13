# Material-noise Pre/PostUpdate conventions and the start-layer scattering in the HPS refit chain

_Written 2026-12-12 (main-session discussion, user + agent), for independent cross-checking.
Context: the hps-acts refit chain (sequencer plan §3b), ACTS v49.0.0 (pristine checkout,
`/data/alice/pbutti/sw/HPS/acts` @ tag v49.0.0, 0 local modifications), stock
`acts.examples.makeKalmanFitterFunction`, hps-java `KalmanFullTracks` reference. Sample:
`muon_filt_readout_recon.slcio` (4816 single-µ events, v10-dev geometry)._

This document is written to be **checked line-by-line against the code and re-measured**.
Every claim carries a status tag: **[code]** verified by reading the named file/line,
**[meas]** measured on data (source given), **[deriv]** mathematical derivation to re-do,
**[study]** reported by the 2026-12-10/11 pull study (see `HPS/pulls_acts_java.md`) and to
re-derive, **[open]** not established.

---

## 1. The claim list (check these)

| # | Claim | Status |
|---|---|---|
| C1 | ACTS v49 applies the surface material of a measurement surface as a **PreUpdate**: noise added to the predicted covariance *before* the Kalman update at that surface. | [code] §3.1 |
| C2 | `determineMaterialUpdateMode` restricts Pre/PostUpdate only at the propagation **start/target** surfaces; the first measurement surface (L1) gets its full PreUpdate. | [code] §3.2 |
| C3 | The hps-acts geometry attaches each sensor's combined silicon slab **to the sensor surface** (`HomogeneousSurfaceMaterial`), so L1's slab is applied by C1. | [code] §4 |
| C4 | `GainMatrixSmoother` is the **exact RTS** recursion: process noise Q booked on a step *between* two states feeds back into the upstream state's smoothed covariance. | [code] §3.3 |
| C5 | The perigee output = the smoothed **first-measurement state** extrapolated to the reference surface; no noise is added on that extrapolation. | [code] §3.4 |
| C6 | Under PreUpdate, the state at L1 **is** the post-L1-scatter direction, and its smoothed covariance contains `R_fit` (hit noise + MS of layers ≥2) but **not** `Q(L1)`. | [deriv] §2.2 |
| C7 | The fitted perigee direction follows the L1→L2 scattering kink with gain ≈ 1 (measured 1.01 ± 0.03). | [meas] §6 |
| C8 | The reported perigee σ² behaves as `Σ_{j≥2} b_j²·Highland_j + hit noise` (layer 1 absent); predicted pull rms `sqrt(1 + Q(L1)/σ²) = 1.38` vs measured 1.42. | [study] §6 |
| C9 | ACTS and Java perigee σ agree to ~1.5%; Java reaches the same post-scatter-like perigee convention ("excludes the start layer going upstream"). | [study] §6, [open] on the 1.5% provenance |
| C10 | **General rule:** material crossed upstream of a measurement must be in the predicted covariance before that update. A PostUpdate-at-sensor-surfaces scheme is only globally correct when **no other material exists upstream of any measurement** — which holds in HPS (empty target→L1 gap, empty inter-sensor gaps, Kapton/CF excluded from the ACTS geometry). | [rule] §8 |
| C11 | Under PostUpdate ordering, the perigee state becomes pre-scatter-consistent: parameters ≈ post-scatter direction (gain 1, unavoidable), covariance `R_fit + Q(L1)` → pulls vs pre-L1 truth calibrated (rms → ~1). | [deriv] §2.2 |
| C12 | The observed θ/z0 pull inflation (rms ~1.4) is a **convention mismatch** (reported state describes the trajectory downstream of L1; the truth reference is upstream), not a missing-noise bug in either fitter. | [study]+[deriv] §7 |

---

## 2. The conventions and the math to re-derive

### 2.1 The three orderings

A Kalman filter at measurement surface `i` has three choices for the sensor's own slab noise
`Q_i`:

| Convention | Q_i applied | model state at surface i is | Q_i in C_smoothed(i)? | pull vs pre-sensor truth |
|---|---|---|---|---|
| **PreUpdate** (ACTS default) | on arrival, before the update at i | post-scatter direction | **no** — it is the noise *between* the pre- and post-states, not an uncertainty *of* the post-state | inflated: `sqrt(1 + Q_i/R)` |
| **PostUpdate** | after the update at i, before propagating to i+1 | pre-scatter direction | **yes** — booked on the step out, RTS feeds it back (C4) | calibrated (→ ~1) |
| **Virtual crossing on the back-extrapolation** | when transporting the smoothed state i back to an upstream reference surface | — | **yes** — added directly | calibrated |

The virtual crossing is algebraically the PostUpdate bookkeeping applied at the last moment;
all three differ *only* in what the reported upstream state claims to describe. The fitted
**parameters** are essentially identical in all three (Q_i is tiny next to the constrained
covariances; the gains barely move).

### 2.2 The toy derivations to re-check (single direction angle, first two layers)

Setup: `x1` = direction at L1, kink `w1 ~ N(0, Q1)` inside L1's slab, `x2 = x1 + w1` =
outgoing direction; measurement `m2` at L2 constrains `x2` with resolution `R`; the L1
measurement constrains position only; seed prior `P → ∞`.

**PreUpdate** (state at L1 = post-scatter): predicted at L1 is `P + Q1`; update with m1
(position only); RTS gives `C_s(1) = R_fit` — the `Q1` is absorbed into the *definition* of
the state and cancels in the large-prior algebra. The estimate `x̂1 ≈ x1 + w1 + ε`
(response gain 1 on the kink), spread `R_fit`. Pull vs the *pre-L1* truth:
`(w1 + ε)/sqrt(R_fit)` → rms `sqrt(1 + Q1/R_fit)` ≈ **1.38–1.42** with HPS numbers
(Q1 ≈ 1.03×10⁻⁷ rad², σ_θ²(perigee) ≈ 1×10⁻⁷ rad²).

**PostUpdate** (state at L1 = pre-scatter): noise booked on the step L1→L2 (inside
`C_pred(2)`); RTS feeds it back: `C_s(1) = Q1 + R_fit`, while the estimate still sits at
`x̂1 ≈ x1 + w1 + ε` (the incoming direction is unobservable; unbiased because `E[w1]=0`,
correctly spread by `Q1 + R`). Pull vs the pre-L1 truth: `(w1 + ε)/sqrt(Q1 + R)` →
rms ≈ **1**. The state is a consistent representation of the *incoming* trajectory.

**Middle layers are consistent either way**: for L2…Ln the kink inside sensor i is visible
to the fit as a chord change, its noise is booked on a real step, and the smoothed covariance
contains it; the start layer is the only surface where the state-definition asymmetry bites.

### 2.3 Why only θ and z0 inflate

The kink's vertical component is fully measured (axial sensors measure the z_trk coordinate),
so the fitted perigee tanλ/θ/z0 absorb it; the horizontal component is nearly unmeasured (the
bend plane is only seen through the 50–100 mrad stereo tilt), so d0/φ/ω do not follow it.
Measured pull rms (whole file): θ 1.40/1.42 (ACTS/Java), z0 1.14/1.20; d0 0.97/1.03, φ
1.08/1.20, q/p 1.13/1.40. [study]

---

## 3. What ACTS v49 does (code references, all in `/data/alice/pbutti/sw/HPS/acts`)

### 3.1 PreUpdate at measurement surfaces — [code]

`Core/include/Acts/TrackFitting/KalmanFitter.hpp`, `filter()` (~lines 460–510): at every
measurement surface, **before** the Kalman update:

```cpp
const Result<detail::PointwiseMaterialEffects> materialInteractionPreRes =
    detail::performMaterialInteraction(state, stepper, surface,
        detail::determineMaterialUpdateMode(state, navigator,
                                            MaterialUpdateMode::PreUpdate),
        NoiseUpdateMode::addNoise, multipleScattering, energyLoss, logger());
```

then `trackStateProxy.predictedCovariance() = stepper.covariance(state.stepping).value();`
(~line 506) — the noise is inside the predicted covariance written to the track state.
The chain runs with `multipleScattering=true, energyLoss=false`.

### 3.2 The mode guard — [code]

`Core/src/Propagator/detail/PointwiseMaterialInteraction.cpp` (~lines 16–29):

```cpp
if (&surface == startSurface)  { updateMode &= MaterialUpdateMode::PostUpdate; }
else if (&surface == targetSurface) { updateMode &= MaterialUpdateMode::PreUpdate; }
```

Only the propagation **start/target** surfaces are restricted. In our chain the
start = target = the beam-spot perigee (the seed and the fitter `referenceSurface` are the
same surface), and L1 is neither → L1's PreUpdate fires in full.

### 3.3 The smoother is exact RTS — [code]

`Core/src/TrackFitting/GainMatrixSmoother.cpp` (~lines 29–43, 76–77):

```cpp
BoundMatrix G = filteredCovariance * prevJacobian.transpose()
              * prevPredictedCovariance.inverse();
smoothed = filtered + G * subtractBoundParameters(prevSmoothed, prevPredicted);
smoothedCovariance = filteredCovariance
                   + G * (prevSmoothedCovariance - prevPredictedCovariance)
                     * G.transpose();
```

Textbook RTS. Consequence used in §2.2: Q that sits in `prevPredictedCovariance` (i.e.
booked on a step **between** states, the PostUpdate case) feeds back into the upstream
smoothed covariance; Q added *into a state's own predicted covariance on arrival* (PreUpdate)
does not reappear as that state's smoothed uncertainty.

### 3.4 The perigee output path — [code]

`KalmanFitter.hpp` `fit()` (~lines 937–977): smoothing via `extensions.smoother` (the chain
disables reverse filtering: `reverseFilteringMomThreshold=0.0`), then, if a reference surface
is configured and the track is not already on it:

```cpp
auto extrapolationResult = extrapolateTrackToReferenceSurface(
    track, *kfOptions.referenceSurface, m_propagator, extrapolationOptions,
    kfOptions.referenceSurfaceStrategy /*firstOrLast*/, logger());
```

with plain propagator options (no material interactor) → **no noise added** on the
extrapolation from the first measurement state to the perigee. (Nothing to add anyway: the
target→L1 gap is empty, see §8.)

---

## 4. What the hps-acts geometry does — [code]

`hps-acts/src/hpsacts/HpsGeometry.cxx` (~lines 152–194): each sensor's slabs from the exporter
JSON are combined (`MaterialSlab::combineLayers`) into one slab and attached directly to the
sensor surface via `assignSurfaceMaterial` with `HomogeneousSurfaceMaterial`. So
`surface.hasMaterial()` is true for every sensor including L1 → §3.1 applies at L1.
Silicon only; the Kapton/CF module slabs of the real detector are **not** in the exported
geometry (open item of the main plan, deliberately excluded 2026-12-12).

The chain (`hps-acts/python/chains/hps_refit_chain.py`, ~lines 211–224) runs the stock fitter
with `chi2Cut=inf` (no outlier rejection), MS on, E-loss off, no reverse filtering,
`FreeToBoundCorrection(False)`, pass-through calibrator, and
`referenceSurface = PerigeeSurface(beam spot)` — the seed and reference are the same
perigee, at the Kalman beam spot (−1.1, 0, 0) mm taken from the file's AtPerigee states.

---

## 5. Correction of earlier statements (do not trust these in old notes)

- **"The L1 material noise has no step to hang on"** — wrong. The noise IS applied, as a
  PreUpdate on arrival at L1 (§3.1 + §4). The correct statement is C6: the state at L1 is
  the *post-scatter* direction, so the noise is not an uncertainty of that state.
- **`hps-java_bugs.md` §4 was cited for the start-layer convention** — wrong citation. §4 is
  the AtCalorimeter double-noise bug. The Java-side convention statement comes from the
  propagation tests (`hps-acts/tests/JavaPropagation.h`): *the state at a site is the state
  before that sensor's own scattering*, and the study's characterization of the perigee
  result as "excludes the start layer going upstream". The exact Java-internal mechanism
  producing the post-scatter-like perigee σ remains **[open]**.

---

## 6. The empirical evidence (2026-12-10/11 study; `HPS/pulls_acts_java.md`)

All from the 4816-event µ sample, truth proto tracks (Part I of the monitoring); sources:
the monitoring ROOT trees, `SimTrackerHit` momenta (kinks), and scratch tools
(`truth_kinks.cxx`, `pull_decomp.cxx`, `toy_kf.py` — kept in `/tmp` at the time, may not
persist; re-derivable from the plan doc's description).

1. Pull rms vs truth at the perigee: θ 1.40 (ACTS) / 1.42 (Java); z0 1.14/1.20; d0 0.97/1.03;
   φ 1.08/1.20; q/p 1.13/1.40. Core σ ≈ 1.0 for both (iterative Gaussian). [meas]
2. Fit-response profile (fitted perigee direction vs per-layer true kinks):
   b = 1.18 (target region), **1.01** (L1→2), 0.97, 0.47, 0.41, 0.19, 0.07 → gain ≈ 1 on the
   L1→L2 kink: the reported direction sits on the outgoing chord. [meas]
3. σ² model that reproduces the reported perigee σ: `Σ_{j≥2} b_j²·Highland_j + hit noise` —
   **layer 1's term is absent** from the reported covariance. [study]
4. Predicted pull rms `sqrt(1 + Q(L1)/σ²) = 1.38` vs measured 1.42. Variance decomposition of
   the excess (pull²−1 ≈ 1.0): ~50% start-layer convention, ~35% real non-Gaussian scattering
   tails (per-layer kink rms/core = 1.40–1.85, variance real/modeled 1.4–3.5), ~10–15%
   thick-sensor delta-cluster hit-noise under-coverage, ~1% Kapton+CF. [study]
5. ACTS−Java perigee σ agreement quoted as 1.5% in the study; ACTS−Java parameter rms
   (whole file): d0 0.39 mm, z0 0.058 mm, φ 4.1e−3, θ 3.3e−4, q/p 0.099 — the fitters agree
   with each other far better than either agrees with truth. **The exact provenance of the
   1.5% (which observable, which subset) should be re-checked** from the study's notes.
   [study, partially open]
6. With MS off the pulls explode (rms 89) → the reported σ is MS-dominated; a toy KF with
   Gaussian-truth-equals-model gives pull rms 1.003 (machinery validated) and reproduces
   ~1.53 with the measured kink distribution. [study]
7. Q(L1) ≈ 1.03×10⁻⁷ rad² (Highland of the L1 silicon), σ_θ²(perigee) ≈ 1×10⁻⁷ rad² →
   sqrt(2) ≈ 1.41, the observed scale. [meas]

**A decisive falsification test for C6/C9**: if ACTS's perigee σ contained Q(L1) while
Java's did not, the two would differ by ~40% in σ_θ (sqrt((R+Q)/R)), not 1.5%. The σ parity is
therefore evidence that both report the post-scatter-consistent (R_fit-only) covariance.
[deriv]

---

## 7. Interpretation (C12)

The reported perigee state — parameters AND covariance — is a self-consistent description of
the trajectory **downstream of L1** (PreUpdate convention, C1+C6): the direction is the
outgoing one (C7), and the covariance `R_fit` correctly describes how well the fit knows the
outgoing direction. The pull against **pre-L1 truth** compares an upstream state with a
downstream statement → numerator carries the L1 kink (var Q1) that the denominator (R_fit)
does not → rms ≈ 1.4. Neither fitter is wrong; the comparison mixes conventions. The
remaining excess after aligning (tails + hit-noise under-coverage) should give rms ≈ 1.1–1.2.

---

## 8. The general rule and where it applies (C10)

**Rule:** noise of material crossed *upstream of a measurement* must be in the predicted
covariance before that measurement's update — otherwise the Kalman gain is mis-weighted
against real, already-realized scattering. This is mandatory, not a convention.

- ACTS satisfies it generally: material on navigable surfaces is added **when crossed**; the
  Pre/PostUpdate logic of §3.2 only settles the ambiguous slab attached *at* a surface.
- A "PostUpdate at each measurement surface" scheme is only globally correct if the sensor
  slabs are the **only** material and nothing sits upstream of any measurement. That is the
  HPS case as built: the target→L1 gap is empty (measured target→L1 scattering rms 5.1×10⁻⁵
  rad — nothing in the LCDD), inter-sensor gaps are empty, Kapton/CF excluded.
- **Consequence for the excluded material item:** the Kapton/CF module slabs sit at the
  module, partly upstream of the sensor planes. If they are ever added to the exported
  geometry they are material-before-a-measurement and must land in `C_pred` before the
  corresponding update (correct automatically if placed on their own navigable surfaces;
  wrong if merged into the sensitive-surface slab on the far side of the strip plane).
- Under PostUpdate in HPS, all gains remain correctly weighted (the intra-sensor scatter
  barely moves the strip position), and the perigee state becomes pre-scatter-consistent
  (C11) — the physically cleanest statement of what the perigee state is, at the cost of
  breaking convention parity with hps-java (C9) and of being a local deviation from the
  stock ACTS default.

---

## 9. Fix options (as of 2026-12-12, agreed direction)

1. **Comparison-side (recommended first)**: when computing pulls vs pre-L1 truth, align the
   reference — add the projected `Q(L1)` to the pull denominator, or smear the truth
   direction by the L1 Highland angle. Monitoring-only; fitters untouched; Java parity kept;
   CTest expectations re-baselined (θ/z0 pulls → ~1.1–1.2).
2. **Fitter-side virtual crossing**: add the projected `Q(L1)` when extrapolating the
   smoothed first state to the reference surface. Equivalent math; changes the reported
   covariance (breaks Java parity); consider as an opt-in if ACTS perigee states ever feed a
   vertex fit (a vertexer consuming the perigee summary would otherwise be overconfident by
   ~√2 in θ-direction).
3. **Switch to PostUpdate ordering**: the consistent global statement for HPS (C11), but a
   local deviation from stock ACTS and from the Java-matching design rule; revisit only with
   a deliberate decision.

---

## 10. Checklist for the independent reviewer

- [ ] Re-derive §2.2 (both orderings) independently.
- [ ] Confirm §3.1–3.4 against the ACTS v49 source (file:line given; the tree is pristine).
- [ ] Confirm §4 (geometry material binding; `buildTrackingGeometry` tracking frame).
- [ ] Re-measure the response profile (§6.2) and the σ² model (§6.3) from
      `monitoring_out/hps_refit_monitoring.root` + the SimTrackerHit kinks; check layer 1
      is absent from σ².
- [ ] Re-check the provenance and exact value of the ACTS−Java σ "1.5%" (§6.5).
- [ ] Trace the hps-java side to the source (site-state convention, perigee construction;
      currently [open]) — `hps-java/tracking/.../kalman/`, `KalmanInterface.java`.
- [ ] Sanity-check the falsification test of §6 (σ parity ⇒ both conventions equal).
- [ ] If fixing per §9.1: re-baseline `python/tests/monitoring_expectations.json` and
      `java_refit_expectations.json`.

**Related documents:** `HPS/pulls_acts_java.md` (the pull study, §3 for the variance
decomposition), `hps-acts/docs/hps-java_bugs.md` (§4 = the unrelated AtCalorimeter bug;
see §5 of this document), `HPS/HPS_ACTS_SEQUENCER_PLAN.md` (chain context; the 2026-12-12
entries for the java source and the conventions discussion).
