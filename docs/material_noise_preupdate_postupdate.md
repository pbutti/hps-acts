# Material-noise Pre/PostUpdate conventions and the start-layer scattering in the HPS refit chain

_Written 2026-12-12 (main-session discussion, user + agent), for independent cross-checking.
**Revised 2026-12-13 after the independent review (§0): the original central conclusion was
inverted.** Context: the hps-acts refit chain (sequencer plan §3b), ACTS v49.0.0 (pristine
checkout, `/data/alice/pbutti/sw/HPS/acts` @ tag v49.0.0, 0 local modifications), stock
`acts.examples.makeKalmanFitterFunction`, hps-java `KalmanFullTracks` reference. Sample:
`muon_filt_readout_recon.slcio` (4816 single-µ events, v10-dev geometry)._

Status tags: **[code]** verified by reading the named file/line, **[run]** verified by running
the chain (source given), **[meas]** measured on data, **[deriv]** derivation, **[study]**
reported by the 2026-12-10/11 pull study (`HPS/pulls_acts_java.md`) and not re-derived,
**[open]** not established. **[retracted]** marks a statement of the 2026-12-12 version that the
review showed to be wrong; it is kept, struck through or quoted, so that old notes can be matched.

---

## 0. Review outcome (2026-12-13)

**The 2026-12-12 version claimed** that ACTS applies each sensor's slab as a *PreUpdate*, so that
the first sensor's (L1) scattering is *not* in the reported perigee covariance, and that this
convention mismatch with the pre-L1 truth explains ~50% of the θ/z0 pull excess (rms 1.40).

**What the chain actually does:** the sensor slab is applied as a **PostUpdate** in the forward
filter. The first sensor's scattering **is** in the smoothed first state and in the perigee
covariance. The same holds for hps-java. The θ pull excess comes from **non-Gaussian tails**, not
from a convention mismatch.

Evidence:

1. **[code] The split factor**, which the 2026-12-12 version did not consider.
   `determineMaterialUpdateMode` only selects the *requested* mode. The amount of material each
   mode gets comes from `ISurfaceMaterial::factor` (`Core/src/Material/ISurfaceMaterial.cpp:17-26`):
   in the forward direction PreUpdate gets `1 − splitFactor` and PostUpdate gets `splitFactor`.
   `HomogeneousSurfaceMaterial`'s default is `splitFactor = 1.`
   (`Core/include/Acts/Material/HomogeneousSurfaceMaterial.hpp:34`), and
   `hps-acts/src/hpsacts/HpsGeometry.cxx:192` uses the default. Forward PreUpdate therefore gets
   **nothing** and PostUpdate gets the **full** slab.
2. **[run] VERBOSE fitter log**, stock chain, 2 events: every measurement surface prints
   `No material effects on surface: … PreUpdate`, followed by
   `Material effects … PostUpdate … varianceTheta = 1.94e-08` (first sensor, first track).
3. **[run] A/B with the split flipped.** A scratch build of hps-acts identical except
   `HomogeneousSurfaceMaterial(slab, 0.0)` gives forward PreUpdate = full slab, which is the
   convention the 2026-12-12 version described. Whole file, same chain arguments:

   | | **stock (split 1, PostUpdate)** | **split 0 (PreUpdate)** |
   |---|---|---|
   | θ pull rms, all ACTS tracks (4646 / 4647) | **1.397** (q05/q95 −1.78/+1.77) | 1.919 (−2.25/+2.23) |
   | z0 pull rms, all ACTS tracks | **1.135** | 1.261 |
   | φ / d0 / q/p pull rms | 1.076 / 0.967 / 1.132 | 1.092 / 0.969 / 1.131 |
   | *4430 tracks with a Java match:* | | |
   | θ pull core (iterative 2σ-truncated Gaussian) | **1.017** | 1.266 |
   | θ pull rms for \|pull\| < 3 / fraction \|pull\| > 3 | 1.009 / 2.1% | 1.196 / 3.9% |
   | z0 pull core / rms for \|pull\| < 3 | 0.975 / 0.981 | 1.074 / 1.063 |
   | σ_θ ACTS/Java, median (mean) | **1.013** (1.023) | 0.810 (0.815) |
   | σ_z0 ACTS/Java, median (mean) | **1.010** (1.012) | 0.925 (0.919) |
   | Java θ pull: rms / core / rms for \|pull\| < 3 | 1.419 / 1.017 / 1.021 | (unchanged) |

   Per track, σ_θ²(stock) − σ_θ²(split 0) is the first sensor's own Highland term. On the first
   track it is 6.260e-8 − 4.322e-8 = 1.938e-8, against `varianceTheta = 1.943e-8` in the log.
   Over the file the median is 4.11e-8 rad² (p median 2.39 GeV) and the median σ_θ²(stock) is
   1.16e-7. The RTS smoother therefore feeds the PostUpdate noise back into the first state, as
   §2.2 derives for PostUpdate.
4. **[run] The §2.2 algebra itself holds.** It predicts that the PreUpdate core inflates by
   sqrt(1 + ⟨Q₁/σ²_pre⟩) = 1.267; the split-0 build measures 1.266.
5. **[meas] Java uses the same convention as the stock build.** σ parity holds only for split 1
   (1.3% median, the study's "~1.5%"); split 0 breaks it by 19%. Java's θ core (1.017) equals the
   stock ACTS core. The project had already recorded this:
   `hps-acts/tests/JavaPropagation.h:17-21` says a Java site state is the state *before* its own
   sensor's scattering, and that this is "ACTS's default for surface material (splitFactor 1)".
   The opposite convention fails that test's hole-state checks.
6. **[meas] The data already contradicted the 2026-12-12 explanation.** Both fitters have core
   σ ≈ 1.0 (§6.1; `pulls_acts_java.md` §1: "the whole inflation lives in the tails"). A missing
   Gaussian L1 term would widen the **core** to ~1.25, which is what the split-0 build shows.

Reproduce: §11.

---

## 1. The claim list, with the review verdicts

| # | Claim (2026-12-12 wording) | Verdict (2026-12-13) |
|---|---|---|
| C1 | ACTS v49 applies the surface material of a measurement surface as a **PreUpdate**. | **[retracted]** The fitter *requests* both Pre and Post at every measurement surface (§3.1). The split factor decides the amount, and with the default/HPS split 1 the forward fit applies it as **PostUpdate** (§0.1-0.2). |
| C2 | `determineMaterialUpdateMode` restricts Pre/PostUpdate only at the propagation start/target surfaces; L1 gets its full PreUpdate. | **[code] partly right.** The guard is correct, but the forward pass has **no target surface** (§3.2, `KalmanFitter.hpp` ~883). "Full PreUpdate" **[retracted]**: L1 is unrestricted and gets its full *PostUpdate*. |
| C3 | The geometry attaches each sensor's combined silicon slab to the sensor surface, so L1's slab is applied by C1. | **[code]** The attachment is right. "Applied by C1" **[retracted]**: it is applied as PostUpdate (split 1, `HpsGeometry.cxx:192`). |
| C4 | `GainMatrixSmoother` is the exact RTS recursion. | **[code] confirmed**; **[run]** the A/B shows the feed-back (§0.3). |
| C5 | Perigee = smoothed first-measurement state extrapolated with no noise. | **[code] confirmed** (§3.4). |
| C6 | The state at L1 is the post-L1-scatter direction and its smoothed covariance lacks Q(L1). | **[retracted]** for the chain as built. It holds only for split 0 (§0.3). In the stock chain the L1 state is **pre-scatter** and its smoothed covariance **contains** Q(L1). |
| C7 | The fitted perigee direction follows the L1→L2 kink with gain ≈ 1. | **[study], not re-measured.** It does not depend on the convention, because the fitted parameters are the same either way (§2.1). |
| C8 | Perigee σ² ≈ Σ_{j≥2} b_j²·Highland_j + hit noise (layer 1 absent); predicted pull rms 1.38. | **[retracted]** The layer-1 term is present (§0.3). The arithmetic also did not close: with the quoted numbers, sqrt(1 + 1.03/1.0) = 1.425, not 1.38. The study's scratch tools are not preserved, so the source of the error is **[open]** (suspected kink/layer indexing). |
| C9 | ACTS and Java σ agree to ~1.5%; Java "excludes the start layer going upstream". | **[meas]** Parity reproduced (σ_θ 1.3% median, 2.3% mean). The conclusion is **reversed**: both *include* the first sensor's scattering. Java's "start layer excluded going upstream" (`hps-java_bugs.md` §4) is about the AtTarget/AtPerigee *extrapolation*: the start site is already pre-scatter, so no noise is due on the way to the target. |
| C10 | General rule; PostUpdate-at-sensors is only correct when no other material is upstream of any measurement. | **Rule kept.** The condition is **corrected** in §8: material on its own navigable surfaces is applied (FullUpdate) when crossed. The real condition is *no upstream material merged into a sensor's slab*. |
| C11 | Under PostUpdate the perigee state is pre-scatter-consistent and pulls vs pre-L1 truth are calibrated. | **[deriv] correct**, and **[run] it is what the stock chain already does** (θ core 1.017). |
| C12 | The θ/z0 inflation is a convention mismatch. | **[retracted]** The cores are calibrated (θ 1.017, z0 0.975). The rms excess lives in the tails: 2.1% of tracks beyond 3σ, against 0.27% for a Gaussian (§7). |

---

## 2. The conventions and the math (re-derived, correct)

### 2.1 The three orderings

A Kalman filter at measurement surface `i` has three choices for the sensor's own slab noise `Q_i`:

| Convention | Q_i applied | model state at surface i is | Q_i in C_smoothed(i)? | pull vs pre-sensor truth |
|---|---|---|---|---|
| **PreUpdate** (ACTS forward with split 0) | on arrival, before the update at i | post-scatter direction | **no**: it is the noise *between* the pre- and post-states | inflated: `sqrt(1 + Q_i/R)` |
| **PostUpdate** (ACTS forward with split 1: the ACTS default **and the HPS chain**; hps-java) | after the update at i, before propagating to i+1 | pre-scatter direction | **yes**: booked on the step out; RTS feeds it back (C4) | calibrated (→ ~1) |
| **Virtual crossing on the back-extrapolation** | when transporting the smoothed state i back to an upstream reference surface | n/a | **yes**: added directly | calibrated |

All three differ *only* in which marginal of the same joint posterior the reported upstream state
is. For position-only measurements the update at `i` is unchanged by `Q_i`, because a pointwise
kink at the measurement plane does not move the position there. At the first state with a
non-informative prior, the fitted parameters are identical (`E[w₁ | data] = 0`). At middle layers
the pre- and post-scatter estimates differ by `E[w_i | data]`, but the fit is the same.

The seed prior in the chain is effectively infinite: σ_θ = 5e-3 × cov-inflation 10, against
sqrt(Q) ~ 2e-4 (`hps_refit_chain.py` defaults).

### 2.2 The toy derivations (single direction angle, first two layers)

Setup: `x1` = direction at L1, kink `w1 ~ N(0, Q1)` inside L1's slab, `x2 = x1 + w1` = outgoing
direction. Measurement `m2` at L2 constrains `x2` with resolution `R`; the L1 measurement
constrains position only; seed prior `P → ∞`.

**PreUpdate** (state at L1 = post-scatter): the prediction at L1 is `P + Q1`, then the update
with m1 (position only). RTS gives `C_s(1) = R_fit`; Q1 drops out in the large-prior limit. The
estimate is `x̂1 ≈ x1 + w1 + ε`, with spread `R_fit`. The pull against the *pre-L1* truth is
`(w1 + ε)/sqrt(R_fit)`, so its rms is `sqrt(1 + Q1/R_fit)`. With the measured per-track ratios
this predicts a core of 1.267; the split-0 build gives 1.266 (§0.4).

**PostUpdate** (state at L1 = pre-scatter, **the stock chain**): the noise is booked on the step
L1→L2 (inside `C_pred(2)`) and RTS feeds it back: `C_s(1) = Q1 + R_fit`. The estimate is the same
`x̂1`. The pull against the pre-L1 truth has rms ≈ 1.

**Middle layers are consistent either way**: the kink inside sensor i sits between two
measurements and is booked on a real step. The start layer is the only surface where the
state-definition asymmetry matters.

### 2.3 Which parameters the start-layer term affects

The start-layer term matters for a parameter in proportion to `Q1/σ²` for that parameter, not in
proportion to whether the fit "follows" the kink. The axial sensors measure the vertical (z_trk)
coordinate, so σ_θ and σ_z0 are small and Q1/σ² is O(0.5) (median Q1/σ²_θ,pre = 0.55). The bend
plane is seen only through the 50–100 mrad stereo tilt, so σ_φ, σ_d0 and σ_q/p are large and the
start-layer term is a small fraction of them. The A/B shows this: θ 1.40 → 1.92 and z0
1.14 → 1.26, against φ 1.08 → 1.09 and d0/q/p unchanged.

---

## 3. What ACTS v49 does (code references, all in `/data/alice/pbutti/sw/HPS/acts`)

### 3.1 Pre and Post requests at measurement surfaces, and the split factor: [code] + [run]

`Core/include/Acts/TrackFitting/KalmanFitter.hpp`, `Actor::filter()`:
- At a measurement surface, before the update (~lines 466-475), `performMaterialInteraction` is
  called with `determineMaterialUpdateMode(..., PreUpdate)`. The predicted covariance is then
  written from the stepper (~line 507).
- After the update and `stepper.update(... filteredCovariance ...)` (~lines 571-580), it is called
  again with `PostUpdate`. This noise lands in the stepper covariance and so in `C_pred` of the
  next state.
- Non-measurement surfaces with material (holes and passive surfaces) get `FullUpdate`
  (~line 664).

**How much each request applies** is set by the surface material
(`Core/src/Material/ISurfaceMaterial.cpp:17-26`):

```cpp
} else if (mode == MaterialUpdateMode::PreUpdate) {
  return pDir == Direction::Negative() ? m_splitFactor : 1 - m_splitFactor;
} else if (mode == MaterialUpdateMode::PostUpdate) {
  return pDir == Direction::Positive() ? m_splitFactor : 1 - m_splitFactor;
}
```

`HomogeneousSurfaceMaterial(const MaterialSlab&, double splitFactor = 1., ...)`
(`HomogeneousSurfaceMaterial.hpp:34`). With split 1 the forward fit applies the whole slab as
**PostUpdate**; a backward propagation would apply it as PreUpdate. The chain runs with
`multipleScattering=true, energyLoss=false`. Noise added (`PointwiseMaterialInteraction.hpp`
~220-230): var(θ) += θ₀², var(φ) += θ₀²/sin²θ (sinθ ≈ 1 here).

### 3.2 The mode guard: [code]

`Core/src/Propagator/detail/PointwiseMaterialInteraction.cpp:16-29`: at the propagation start
surface the mode is masked to PostUpdate, at the target surface to PreUpdate. In the chain the
forward pass starts on the seed's surface (the beam-spot perigee) and has **no target surface**:
`fit_impl` calls `filter_impl(sParameters, forwardPropagatorOptions, nullptr, ...)`
(`KalmanFitter.hpp` ~883). Only the reverse filter, which is not used here, would target
`referenceSurface`. (The 2026-12-12 text said "start = target = the perigee"; that was wrong.)
L1 is neither start nor target, so it gets the unrestricted requests of §3.1.

### 3.3 The smoother is exact RTS: [code] + [run]

`Core/src/TrackFitting/GainMatrixSmoother.cpp` (~lines 29-43):
`G = C_f · J_prevᵀ · C_p,prev⁻¹`, `C_s = C_f + G (C_s,prev − C_p,prev) Gᵀ`. Noise booked in
`C_p` of the *next* state (the PostUpdate case) feeds back into the upstream smoothed covariance.
The A/B shows it: removing the first sensor's PostUpdate noise lowers σ_θ²(first state) by
exactly that noise (§0.3).

### 3.4 The perigee output path: [code]

`KalmanFitter.hpp` `fit_impl()` (~lines 960-977): after smoothing (no reverse filtering,
`reverseFilteringMomThreshold=0.0`), `extrapolateTrackToReferenceSurface` runs with
`typename propagator_t::template Options<>`, which has no actors and hence no material
interactor. It starts from the first measurement state (`TrackHelpers.hpp` ~214-235;
`createParametersFromState` takes `parameters()`/`covariance()`, i.e. the smoothed ones). No
noise is added on the way back to the perigee, and none is due: in the stock chain the first
state is already pre-scatter.

---

## 4. What the hps-acts geometry does: [code]

`hps-acts/src/hpsacts/HpsGeometry.cxx` (~lines 152-194): each sensor's slabs from the exporter
JSON are combined (`MaterialSlab::combineLayers`) into one slab and attached to the sensor
surface as `HomogeneousSurfaceMaterial(slab)` with the **default split factor 1** (line 192).
Every sensor has material, and the forward fit applies it as **PostUpdate** (§3.1). The
convention therefore currently depends on an implicit ACTS default; §9 proposes making it
explicit. Silicon only: the Kapton/CF module slabs are **not** in the exported geometry (open item
of the main plan, deliberately excluded 2026-12-12).

The chain (`hps-acts/python/chains/hps_refit_chain.py`, ~lines 211-236) runs the stock fitter
with:
- `chi2Cut=inf` (no outlier rejection), MS on, E-loss off, no reverse filtering;
- `FreeToBoundCorrection(False)`, a pass-through calibrator;
- `referenceSurface = PerigeeSurface(beam spot)`, at the Kalman beam spot taken from the file's
  AtPerigee states.

---

## 5. Corrections of earlier statements (do not trust these in old notes)

- **"The L1 material noise has no step to hang on"** (before 2026-12-12): wrong. The noise is
  booked on the L1→L2 step (PostUpdate) and RTS feeds it back.
- ~~"The noise IS applied, as a PreUpdate on arrival at L1; the state at L1 is the post-scatter
  direction, so the noise is not an uncertainty of that state"~~ (2026-12-12): **[retracted]**,
  see §0.
- **`hps-java_bugs.md` §4 was cited for the start-layer convention**: that is the AtCalorimeter
  double-noise bug. Its "toward the target … the start layer is excluded" refers to the
  extrapolation from the innermost (pre-scatter) site to AtTarget/AtPerigee, where no noise is
  due. It is consistent with the PostUpdate convention, not evidence for PreUpdate.
- **Also carrying the retracted explanation:** `HPS/pulls_acts_java.md` §3 (the "~50%
  first-sensor MS convention" row) and §4.2 ("σ² += 1.03e-7"), and
  `HPS/HPS_ACTS_SEQUENCER_PLAN.md` (2026-12-12 entry "Material-noise Pre/PostUpdate
  conventions").

---

## 6. The empirical evidence (2026-12-10/11 study; `HPS/pulls_acts_java.md`), re-read

Sample: the 4816-event µ sample, truth proto tracks. Sources: the monitoring ROOT trees,
`SimTrackerHit` momenta (kinks), and scratch tools of the study (kept in `/tmp`; not preserved for
the review).

1. Pull rms vs truth at the perigee: θ 1.40 (ACTS) / 1.42 (Java); z0 1.14/1.20; d0 0.97/1.03;
   φ 1.08/1.20; q/p 1.13/1.40. Core σ ≈ 1.0 for both. **[meas], reproduced** (§0.3). The
   calibrated cores were already incompatible with a missing Gaussian L1 term.
2. Fit-response profile: b = 1.18 (target region), 1.01 (L1→2), 0.97, 0.47, 0.41, 0.19, 0.07.
   **[study], not re-measured.** Gain ≈ 1 on the first kink is expected under both conventions.
   The 1.18 on the tiny target-region kink (rms 5.1e-5 rad) needs its uncertainty quoted.
3. ~~σ² model with layer 1 absent~~ **[retracted]**: the layer-1 term is present (§0.3).
4. Variance decomposition of the excess: ~~~50% start-layer convention~~ **[retracted]** (→ ~0).
   The remaining items are **[study], to be re-normalised**: real non-Gaussian scattering tails
   (per-layer kink rms/core 1.40–1.85), thick-sensor delta-cluster hit-noise under-coverage, and
   Kapton+CF (~1%). The "predicted 1.38 vs measured 1.42" included the retracted term and no
   longer stands as a closure test.
5. ACTS−Java σ parity: **[meas]** σ_θ ACTS/Java median 1.013 (mean 1.023), σ_z0 1.010 (1.012) on
   4430 tracks. That is the provenance of the "~1.5%". Parameter rms: d0 0.39 mm, z0 0.058 mm,
   φ 4.1e−3, θ 3.3e−4, q/p 0.099 GeV⁻¹ (reproduced).
6. MS off → pulls explode (rms 89); the toy KF validates the machinery (1.003). **[study]**
7. ~~Q(L1) ≈ 1.03×10⁻⁷ rad² → sqrt(2) ≈ 1.41~~ **[retracted]**. Measured per track: Q(first
   sensor) median 4.11e-8 rad², σ_θ²(perigee) median 1.16e-7, ratio ~0.35. The stock covariance
   already contains Q.

**The falsification test** ("if one fitter contained Q(L1) and the other did not, σ_θ would
differ by ~40%, not 1.5%") was sound. Its outcome is that both fitters are in the **same**
convention, and the A/B identifies it as the one that **includes** Q(L1): split 0 breaks parity
by 19%.

---

## 7. Interpretation (replaces the 2026-12-12 §7)

The reported perigee state of both fitters is a consistent description of the trajectory
**upstream of L1** (pre-scatter, PostUpdate convention). Its covariance contains the first
sensor's scattering, so comparing it with the production-vertex truth is like with like. The θ
and z0 pull **cores** are calibrated (1.017, 0.975). The rms of 1.40 / 1.14 comes from tails:
2.1% (θ) of tracks beyond 3σ, against 0.27% for a Gaussian. These are real hard scatters
(`pulls_acts_java.md` §3: the |pull|>5 tracks have kink sums of rms 4.8e-3 against 1.5e-3 in the
bulk) that a Gaussian (Highland) model cannot cover, plus thick-sensor delta clusters. Neither
fitter is wrong, and no reference alignment is needed.

Small unmodeled item: target→L1 scattering, rms 5.1e-5 rad (variance 2.6e-9, ~2% of the median
σ_θ²). It is not in the ACTS geometry, so the gap is "empty of modeled material", not
scattering-free.

---

## 8. The general rule and where it applies (C10, corrected)

**Rule:** the noise of material crossed *upstream of a measurement* must be in the predicted
covariance before that measurement's update. Otherwise the gain is mis-weighted against real,
already-realized scattering. This is mandatory, not a convention.

- ACTS satisfies it for material on its own navigable surfaces: it is applied (FullUpdate) when
  crossed and lands in `C_pred` of the next measurement. The Pre/Post split only settles the slab
  attached *at* a measurement surface.
- For a sensor's **own** slab the choice is free. Its scattering happens at the measurement plane
  and does not move the position measured there, so Pre and Post give the same update. They
  differ only in which state (pre- or post-scatter) is reported, which matters only at the ends of
  the track.
- The correct condition for PostUpdate-at-sensors is therefore: **no upstream material merged
  into a sensor's slab**. It does *not* require "no other material anywhere upstream". HPS as built
  satisfies it: silicon only in the slabs.
- **Consequence for the excluded material item:** the Kapton/CF module slabs sit partly upstream
  of the strip planes. If added, they must be on their own navigable surfaces, or merged only with
  a split that puts their noise before the update. Merging them into the sensor slab with split 1
  would apply them *after* the update they physically precede.
- PostUpdate is the **Java-parity** configuration (C9; §0.5). The 2026-12-12 text had this
  backwards.

---

## 9. Actions (replaces the 2026-12-12 fix options)

1. **No change to the fitters or to the pull reference.** The 2026-12-12 options 1 and 2 (add
   Q(L1) to the pull denominator, or to the perigee covariance by a virtual crossing) would
   **count it twice**: the covariance already contains it. Pulls would become over-covered (core
   ~0.8) and Java parity would break. Option 3 (switch to PostUpdate) **is the status quo**. The
   monitoring already quotes core σ and tail fractions (`pulls_acts_java.md` §4.1), which is the
   right summary for tail-dominated pulls. No re-baselining of
   `monitoring_expectations.json` / `java_refit_expectations.json` is needed. Vertexing: the
   perigee covariance is *not* overconfident by √2 from the start layer.
2. **Proposed: pass `splitFactor = 1.0` explicitly in `HpsGeometry.cxx:192`, with a comment and
   a test.** Right now the convention depends on an ACTS default, and switching it costs 0.5 in
   θ pull rms (1.40 → 1.92) and 19% in σ_θ Java parity. The existing `java_propagation` test
   catches a flip only indirectly: every hole-state comparison becomes "unclean" and is silently
   skipped, and the only failure is `class4_mutation_material_off`'s "no clean track with holes:
   the material mutation is not exercised", which does not name the cause. **Work package for
   implementation: §12** (task A). Status 2026-12-13: **applied** (§12 task A, carried out
   2026-12-13 on hps-acts at 16e94f9). `ninja -C build-lcg110`: clean, no new warnings from the
   three touched files (only ROOT's own RConfigure.h one). Full `ctest --test-dir build-lcg110 -j6`:
   "100% tests passed, 0 tests failed out of 33" — none skipped, including
   `python_refit_chain` and `python_monitoring_chain` (no numerical change). A.3 negative check
   with `kSensorMaterialSplitFactor = 0.0`: `m2_material_split` fails with **160** error lines
   (40 sensors × 4 checks) and exit code 201; restored to 1.0, rebuilt, it passes. Task B applied
   the same day; final tree: 1.0.
3. **Correct the notes that carry the retracted explanation** (§5, last bullet). Work package:
   §12, task B.
4. **Open:** why the study's σ² model fitted without the layer-1 term (C8). Re-measure the
   response profile and the tail decomposition with preserved tools if the decomposition is
   still needed.

---

## 10. Checklist for the independent reviewer (status 2026-12-13)

- [x] Re-derive §2.2 (both orderings): correct, and confirmed numerically (§0.4).
- [x] Confirm §3.1–3.4 against the ACTS v49 source: §3.1/3.2 corrected (split factor, no forward
      target); §3.3/3.4 confirmed.
- [x] Confirm §4 (geometry material binding): binding confirmed; default split 1 → PostUpdate.
- [ ] Re-measure the response profile (§6.2) and the σ² model (§6.3). The A/B shows layer 1 is
      **present** in σ²; the study's model is **[open]**.
- [x] Provenance of the ACTS−Java σ "1.5%": σ_θ ratio median 1.013 / mean 1.023, 4430 tracks
      (§6.5).
- [ ] Trace the hps-java source (site-state convention, perigee construction). Only the project's
      own statement in `tests/JavaPropagation.h:17-21` and the σ parity were checked, not
      `KalmanInterface.java` itself.
- [x] Sanity-check the falsification test of §6: sound; the outcome is "both include Q(L1)".
- [x] ~~Re-baseline the expectations~~: not needed (§9.1).

---

## 11. Reproducing the review A/B

```bash
# stock chain, whole file (writes hps_refit_monitoring.{json,root} in the CWD)
bash -c 'source hps-acts/env.sh && python3 hps-acts/python/chains/hps_refit_chain.py \
  --input muon_filt_readout_recon.slcio \
  --geometry hps-acts/data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json \
  --fieldmap hps-acts/data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat'
# split-0 variant: a copy of hps-acts with HpsGeometry.cxx:192 ->
#   HomogeneousSurfaceMaterial(sensorMaterialSlab(spec, s), 0.0)
# built into its own build dir (HPSACTS_BUILD_DIR=<copy>/build before sourcing env.sh;
# -DFETCHCONTENT_SOURCE_DIR_PYBIND11=hps-acts/build-lcg110/_deps/pybind11-src), same command.
# Material modes per surface: set level=acts.logging.VERBOSE in makeKalmanFitterFunction(...)
# and grep "Material effects on surface" / "No material effects".
# Per-track comparison: tracks tree, actsCov/javaCov packed lower-triangular
# (z0 = [2], theta = [9]); core = iterative 2-sigma-truncated Gaussian (std / 0.880).
```

**Related documents:** `HPS/pulls_acts_java.md` (the pull study; §3/§4.2 carry the retracted
explanation), `hps-acts/docs/hps-java_bugs.md` (§4 = the unrelated AtCalorimeter bug),
`hps-acts/tests/JavaPropagation.h` (the site-state convention, lines 17-21),
`HPS/HPS_ACTS_SEQUENCER_PLAN.md` (chain context; the 2026-12-12 conventions entry carries the
retracted explanation).

---

## 12. Work package for implementation (proposed 2026-12-13, to be carried out by GLM5.3)

Self-contained: everything needed is in this section. Paths are relative to
`/data/alice/pbutti/sw/HPS` unless they start with `src/`, `tests/` or `docs/`, which are relative
to `hps-acts/` (a git repository). `HPS/` itself is **not** a git repository.

**Constraints**
- Do **not** modify ACTS (`acts/`, `acts-install-v49-lcg110/`). All changes go into `hps-acts/` or
  into the notes named in task B.
- Do **not** commit and do not push. Leave the changes in the working tree for the user to review.
- Build and test only through `hps-acts/env.sh` and the existing build directory `build-lcg110`
  (Ninja). Keep caches off `$HOME` (1.2 GB quota); `env.sh` already does this.
- Report back the exact commands run and their outputs: build result, test summary lines, and the
  negative check of A.3.

### Task A: explicit split factor and a direct guard test

**Why:** see §0, §4 and §9.2. The explicit value equals the ACTS default, so **no numerical change**
is expected anywhere. The change makes the convention independent of the ACTS default, documents
it at the point of use, and adds a test whose failure names the cause.

**A.1: apply this diff** (base: hps-acts commit 16e94f9; three files; it applies with
`git apply` from `hps-acts/`). It can also be applied by hand: it adds one constant, changes one
constructor call and adds three includes plus one Boost.Test case.

```diff
--- a/src/hpsacts/HpsGeometry.h
+++ b/src/hpsacts/HpsGeometry.h
@@ -189,4 +189,13 @@
 /// Homogeneous material slab of a sensor (all its slabs combined into one along w).
 Acts::MaterialSlab sensorMaterialSlab(const SvtSpec& spec, const SensorSpec& sensor);
 
+/// Pre/post split of each sensor's surface material (Acts::ISurfaceMaterial::factor). 1: the whole slab is applied
+/// when the track LEAVES the sensor going forward (KalmanFitter PostUpdate; PreUpdate gets nothing) and when it
+/// arrives going backward. This is hps-java's convention (a site state is the state before its own sensor's
+/// scattering) and puts the first sensor's scattering into the smoothed first state and the perigee covariance.
+/// It equals the ACTS default and is passed explicitly so that the fit convention does not depend on that default:
+/// 0 drops the first sensor's scattering from the perigee covariance (theta pull rms 1.40 -> 1.92).
+/// See docs/material_noise_preupdate_postupdate.md; guarded by test_java_propagation (m2_material_split).
+inline constexpr double kSensorMaterialSplitFactor = 1.0;
+
 }  // namespace hpsacts
--- a/src/hpsacts/HpsGeometry.cxx
+++ b/src/hpsacts/HpsGeometry.cxx
@@ -189,7 +189,8 @@
                                                : Acts::Vector2(s.activeCenter.x(), s.activeCenter.y());
     auto bounds = std::make_shared<Acts::RectangleBounds>(Acts::Vector2(c.x() - hu, c.y() - hv),
                                                           Acts::Vector2(c.x() + hu, c.y() + hv));
-    auto material = std::make_shared<Acts::HomogeneousSurfaceMaterial>(sensorMaterialSlab(spec, s));
+    auto material =
+        std::make_shared<Acts::HomogeneousSurfaceMaterial>(sensorMaterialSlab(spec, s), kSensorMaterialSplitFactor);
     out.elements.push_back(std::make_shared<HpsSensorElement>(s, bounds, material, 2 * s.halfLengths.z()));
   }
   for (std::size_t i = 0; i < spec.sensors.size(); ++i) {
--- a/tests/test_java_propagation.cxx
+++ b/tests/test_java_propagation.cxx
@@ -45,6 +45,10 @@
 #define BOOST_TEST_NO_MAIN
 #include "JavaPropagation.h"
 
+#include <Acts/Definitions/Common.hpp>
+#include <Acts/Definitions/Direction.hpp>
+#include <Acts/Material/ISurfaceMaterial.hpp>
+
 #include <cstdio>
 #include <iostream>
 
@@ -332,6 +336,29 @@
   BOOST_TEST(e.javaYScat.size() == 14u);
 }
 
+BOOST_AUTO_TEST_CASE(m2_material_split) {
+  // A sensor's slab is applied when the track LEAVES the sensor going forward (KalmanFitter PostUpdate; PreUpdate
+  // gets nothing) and when it arrives going backward: hps-java's convention (a site state is the state before its
+  // own sensor's scattering, see JavaPropagation.h), set by hpsacts::kSensorMaterialSplitFactor = 1. With the
+  // opposite split the first sensor's scattering drops out of the perigee covariance: theta pull rms 1.40 -> 1.92,
+  // sigma_theta ACTS/Java 1.01 -> 0.81 (docs/material_noise_preupdate_postupdate.md, section 0).
+  using Mode = Acts::MaterialUpdateMode;
+  const auto& e = env();
+  const Acts::Vector2 lp = Acts::Vector2::Zero();
+  for (const auto& el : e.geo.elements) {
+    BOOST_TEST_CONTEXT(el->spec().name) {
+      const Acts::ISurfaceMaterial* mat = el->surface().surfaceMaterial();
+      BOOST_TEST_REQUIRE(mat != nullptr);
+      const double full = mat->materialSlab(lp).thickness();
+      BOOST_TEST(full > 0.);
+      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Forward(), Mode::PreUpdate).thickness(), 0., 1e-12);
+      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Forward(), Mode::PostUpdate).thickness(), full, 1e-12);
+      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Backward(), Mode::PreUpdate).thickness(), full, 1e-12);
+      HPSACTS_CHECK_ABS(mat->materialSlab(lp, Acts::Direction::Backward(), Mode::PostUpdate).thickness(), 0., 1e-12);
+    }
+  }
+}
+
 BOOST_AUTO_TEST_CASE(fixture_content) {
   if (gIn.fileMode()) {
     BOOST_TEST_MESSAGE("file mode: no fixture content to check");
```

**A.2: build and run the tests**

```bash
cd /data/alice/pbutti/sw/HPS/hps-acts
source env.sh
ninja -C build-lcg110
# the new case alone (needs the fixture, present in tests/data/):
build-lcg110/tests/test_java_propagation --run_test=m2_material_split -- \
  --geometry data/geometry/HPS_Run2021Pass1_v10-dev_14272_geometry.json \
  --fieldmap data/fieldmaps/334acm3_8kg_corrected_unfolded_scaled_1.06172.dat \
  --fixture tests/data/java_propagation_fixture.txt
# the whole suite:
ctest --test-dir build-lcg110 -j6 --output-on-failure
```

**A.3: negative check (mandatory; it proves the test guards the convention).** Temporarily set
`kSensorMaterialSplitFactor = 0.0` in `src/hpsacts/HpsGeometry.h` and run
`ninja -C build-lcg110 test_java_propagation`, then the `--run_test=m2_material_split` command of
A.2. Expected: the run fails with **160** `error:` lines (40 sensors × 4 checks) and a non-zero
exit code. Then **restore 1.0**, rebuild with `ninja -C build-lcg110`, and rerun the
`m2_material_split` command: it must pass. Make sure the final tree has 1.0.

**A.4: acceptance criteria**
- `ninja -C build-lcg110` succeeds with no new warnings from the three touched files. The
  `RConfigure.h` "C++ standard … does not match ROOT" warning comes from ROOT's own header (it
  also appeared in the reviewer's scratch build) and is not related to this change.
- `m2_material_split` passes with split 1.0 and fails as described in A.3 with 0.0.
- Full `ctest` in `build-lcg110`: 33 tests, **all pass, none skipped**. Before the change,
  `lcio_trackstates_lcsim_reference` passes there too (checked 2026-12-13); it skips only when the
  hps-java distribution jar cannot be found, as happened in the reviewer's scratch copy. Any
  failure or skip is a finding: report it, don't work around it.
- `python_refit_chain` and `python_monitoring_chain` pass. They carry the whole-file expected
  numbers, so this confirms "no numerical change".
- `git -C hps-acts diff --stat` shows exactly `src/hpsacts/HpsGeometry.h`,
  `src/hpsacts/HpsGeometry.cxx` and `tests/test_java_propagation.cxx`, plus this document if
  task C is done.

### Task B: correct the notes that carry the retracted explanation

Mark the statements as retracted and point to §0 of this document. Do not delete them, so that
old references stay traceable. Use the same style as this document: a struck-through statement,
then "**[retracted 2026-12-13]**" with a one-line reason.
1. `HPS/pulls_acts_java.md`:
   - §3, the "Predicted pull = … 1.38 vs measured 1.42 ✓" sentence: retracted. The model
     included the L1 term that is in fact present in the covariance.
   - §3 table, the "**~50%** First-sensor MS convention, shared by both fitters" row: retracted.
     Both fitters **include** the first sensor's scattering (ACTS forward PostUpdate, split 1;
     Java site state = pre-scatter). A/B: split 0 gives θ rms 1.92 and core 1.27; stock gives
     1.40 and core 1.017. The share of this item is ~0, and the remaining shares need
     re-normalising (**[open]**).
   - §4 item 2 ("transport the reference across the first sensor's material (σ² += 1.03e−7)…"):
     retracted. It would count the term twice. No reference alignment is needed; quote core +
     tails (item 1).
   - Add one line under the title: "2026-12-13: §3/§4.2 partly retracted, see
     `hps-acts/docs/material_noise_preupdate_postupdate.md` §0."
2. `HPS/HPS_ACTS_SEQUENCER_PLAN.md`, the status-log entry "2026-12-12: **Material-noise
   Pre/PostUpdate conventions written up for independent review**": leave it unchanged. Append a
   new dated entry directly after it:
   "2026-12-13: **Independent review of the Pre/PostUpdate write-up: central conclusion
   retracted.** The sensor slab is applied as a forward *PostUpdate* (HomogeneousSurfaceMaterial
   default split 1, `HpsGeometry.cxx:192`); the first sensor's scattering IS in the perigee
   covariance of both ACTS and Java (σ_θ parity 1.3%; a split-0 A/B breaks it by 19% and inflates θ
   pull rms 1.40 → 1.92). The θ/z0 rms excess is non-Gaussian tails (cores 1.017/0.975). No
   change to fitters or pull reference; proposed: explicit split factor + test (doc §9.2/§12).
   Details: `hps-acts/docs/material_noise_preupdate_postupdate.md` §0."
   If task A has been applied by then, say so in the entry and quote its test summary.

### Task C: update this document when done

In §9.2 change "Status 2026-12-13: proposed, not applied" to the date it was applied, with the
`ctest` summary line and the A.3 result. Tick the matching boxes in §10 if any apply. Do not
change §0–§8.
