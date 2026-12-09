#pragma once
// LCIO (hps-java) helix track parameters <-> ACTS BoundTrackParameters on a PerigeeSurface.
//
// Framework-free: ACTS Core only, no LCIO, no ActsExamples. Everything is in the HPS tracking frame
// (x_trk = z_det = beam, y_trk = x_det, z_trk = y_det), which is the ACTS global frame of hps-acts and the
// frame of the hps-java LCIO TrackStates. ACTS native units throughout (mm, GeV, ns*c, B in native units:
// pass e.g. -0.85 * Acts::UnitConstants::T).
//
// ---------------------------------------------------------------------------------------------------------
// Conventions, and where they come from (paths relative to /data/alice/pbutti/sw/HPS)
// ---------------------------------------------------------------------------------------------------------
// LCIO parameter and covariance order
//   * Parameters (d0, phi0, omega, z0, tanLambda), in this order:
//     LCIO/src/aid/EVENT/TrackState.aid:54-77; hps-java writes them by ParameterName ordinal
//     (KalmanInterface.java:737-747).
//   * cov15 = lower triangle, row by row: (d0,d0), (phi,d0), (phi,phi), (omega,d0), (omega,phi), (omega,omega),
//     (z0,d0), ..., (tanL,tanL): LCIO/src/aid/EVENT/TrackState.aid:80-83. hps-java packs with
//     SymmetricMatrix.asPackedArray(true) (KalmanInterface.java:452, 620) and unpacks in exactly this order in
//     ungetLCSimCov (KalmanInterface.java:784-805).
//   * LCIO stores everything as float: expect ~1e-7 relative precision on data.
//
// Helix geometry (signs of d0, phi0, omega)
//   * PCA in the xy plane: x = x_ref - d0 sin(phi0), y = y_ref + d0 cos(phi0), z = z_ref + z0
//     (hps-java TrackUtils.getX0/getY0, tracking/src/main/java/org/hps/recon/tracking/TrackUtils.java:451-469).
//   * Momentum at the PCA: p_T (cos phi0, sin phi0, tanLambda), p_T = |B * fieldConversion / omega|
//     (TrackUtils.java:2004-2012).
//   * Circle centre: PCA - (1/omega) (-sin phi0, cos phi0), i.e. omega > 0 turns clockwise seen from +z.
//     Derived from the Kalman helix (HelixState.java:112-117, atPhi; HelixState.java:162-167, getMom) and the
//     Kalman->tracking map (x,y,z)_trk = (y,x,-z)_kal (KalmanInterface.java:290-296, 311-328) together with
//     getLCSimParams (d0 = drho, phi0 = -phi_K, omega = -K/alpha, z0 = -dz, tanL = -tanL_K,
//     KalmanInterface.java:737-747). The unit test "java_kalman_chain" checks this numerically.
//   * ACTS perigee: global = centre + loc1 * z + loc0 * normalize(z x dir) (acts/Core/src/Surfaces/
//     LineSurface.cpp:61-72). With dir = (cos phi, sin phi, .), z x dir ~ (-sin phi, cos phi, 0), so
//     loc0 = +d0 and loc1 = z0 with the SAME sign (no flip); checked by the unit test "pca_by_hand".
//   * Mapping: loc0 = d0, loc1 = z0, phi = phi0, theta = pi/2 - atan(tanLambda),
//     q/p = q / (p_T sqrt(1 + tanL^2)), p_T = |B| / |omega| (native units; = 0.299792458e-3 |B[T]| / |omega[1/mm]|
//     GeV). Note: hps-java's Kalman alpha uses c = 2.99793e8 m/s (KalmanInterface.java:109-110), not
//     2.99792458e8; the p_T we get from a Java omega is therefore low by 1.8e-6 relative. Ignored.
//
// Pivot vs reference point (hps-java, current hps-java checkout)
//   * LCIO defines the reference point AS the point the parameters refer to (TrackState.aid:87-89).
//   * KalmanInterface.saveTrackStateAtIntercept = true (KalmanInterface.java:112, since 2025-05-13 per git blame):
//     the AtFirstHit / AtLastHit / per-layer states (createTrackState, :359-374 -> toHPShelix :392-463, branch
//     :435-436), and the AtCalorimeter and AtTarget states (:693-714, helix propagated with
//     KalTrack.getHelixAtPlane(..., true)) have pivot = reference point = the helix/plane intersection
//     (so d0 ~ 0, z0 ~ 0). The comment at :361-363 ("pivot point at the origin") is stale; it only holds for
//     pivotAtIntercept = false (:437-438) i.e. files written with hps-java older than 2025-05-13.
//   * AtPerigee/AtIP (the first state, :605-626): params of KalTrack.helixAtOrigin (KalTrack.java:825-856),
//     pivot = kPar.beamSpot = reference point (HelixState.java:414-417, pivotAtIntersect = false). Those params
//     are in the local B-field frame at the beam spot (z along B there), not rotated to the global frame.
//   * The RK target extrapolation TrackUtils.getTrackExtrapAtTargetRK (KalmanInterface.java:719) is commented out
//     since 2025-09-23 (:716-722). When it is used, its parameters refer to the pivot
//     (target_z, beamX, beamY) while the stored reference point is the track position at the target
//     (TrackUtils.java:785-799): pivot != reference point for that state only, and its B is the signed
//     B_y,det at that position (:780, :785).
//   => The pivot is an explicit input here; for the current hps-java it is the TrackState reference point.
//
// Which B hps-java uses for omega
//   * |B| (magnitude), at: the sensor-plane centre for per-layer/FirstHit/LastHit (KalmanInterface.java:372);
//     the plane intersection for AtCalorimeter/AtTarget (:696-699, :707-710, helix origin = intersection when
//     pivotAtIntersect, HelixState.java:414-415); the beam spot for AtPerigee (:614-618, but note getField() is
//     handed tracking-frame coordinates there although it expects Kalman ones: field evaluated at a permuted
//     point). bLocal = |B| is written to every TrackState (:473-474, :620); the patched LCIO keeps it in
//     IMPL::TrackStateImpl::getBLocal(). Pass bz = -bLocal (HPS, B_z,trk < 0) to reproduce Java's momentum.
//   * Data check (2026-12-09, muon_filt_readout_recon.slcio, v10-dev map scaled_1.06172): median
//     |B_map(stored ref point)| / bLocal is 1.0000 at loc 0, 2, 4, 5, 0.9996 at loc 3 (AtFirstHit: Java uses the
//     plane centre) and 0.9950 at loc 1 (AtPerigee): there bLocal = 0.69790 T equals our map at the permuted point
//     (tracking (0, -1.1, 0)) exactly, vs 0.69441 T at the true beam spot. p_T(omega, bLocal) / p_T(MC) has
//     median 0.999 at every location.
//   * TrackState locations in hps-java files use the lcsim numbering, NOT the C++ LCIO one: lcsim
//     AtOther=0, AtPerigee=1, AtTarget=AtIP=2, AtFirstHit=3, AtLastHit=4, AtCalorimeter=5, AtVertex=6
//     (javap of org.lcsim.event.TrackState, lcsim-event-model 4.5.0), vs C++ AtIP=1, AtFirstHit=2, AtLastHit=3,
//     AtCalorimeter=4 (TrackState.aid:30-35). The stored reference points confirm the lcsim numbering
//     (median x_trk: loc 1 and 2 at -1.1 mm, loc 3 at 54 mm, loc 4 at 895 mm, loc 5 at 1448 mm).
//
// Charge
//   * Default ChargeConvention::FieldSign: q = sign(omega) * sign(B_z). This is the charge that makes a
//     particle in a field B_z * z_hat follow the LCIO helix geometry above (omega > 0 = clockwise): LCIO's own
//     statement "sign of omega = sign of the charge" (TrackState.aid:64-66) is the B_z > 0 special case. For HPS,
//     B_z,trk < 0, so q = -sign(omega), which is what hps-java uses: TrackUtils.getCharge = -sign(1/omega)
//     (TrackUtils.java:499-501, also :601, :768). The Kalman side agrees: K > 0 <=> Q > 0 with B along +z_kal
//     (HelixState.java:361, RK charge), +z_kal = -z_trk, omega = -K/alpha.
//   * Confirmed with MC truth (2026-12-09, muon_filt_readout_recon.slcio, 4430 truth-matched KalmanFullTracks,
//     all mu-): q_MC = -sign(omega) for 4426/4430 tracks at every TrackState location; the 4 exceptions are
//     mis-reconstructed tracks (p_T off by 32-63%; chi2/ndf 4.1/3, 19.6/4, 31.3/2, 33.4/3). KalmanFullTracksTruth: 4430/4430. The MC muon
//     propagated by ACTS in the field map hits its SimTrackerHits within 0.28 mm on average with q_MC, and misses
//     them by 24 mm with -q_MC, so the field-map sign and the ACTS bending agree with the rule.
//     Not covered: positive charges (the sample has only mu-).
//   * OmegaSign (q = +sign(omega)) and MinusOmegaSign (q = -sign(omega)) ignore the field sign.
//   * The unit test "propagation_helper" checks that FieldSign makes the ACTS propagation in a constant field
//     B_z follow the analytic LCIO helix, for both signs of B_z.
// ---------------------------------------------------------------------------------------------------------
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/TrackParametrization.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/Utilities/Result.hpp>

#include <array>
#include <limits>
#include <memory>
#include <optional>

namespace Acts {
class BasePropagator;
class MagneticFieldProvider;
}  // namespace Acts

namespace hpsacts {

/// LCIO TrackState helix parameters (tracking frame, mm, rad, 1/mm) and covariance.
struct LcioHelix {
  double d0 = 0.;
  double phi0 = 0.;
  double omega = 0.;
  double z0 = 0.;
  double tanLambda = 0.;
  /// Lower triangle row by row in the order (d0, phi0, omega, z0, tanLambda), as LCIO TrackState::getCovMatrix.
  std::array<double, 15> cov{};
};

/// How the charge is obtained from omega (and the field). See the header comment (FieldSign confirmed on mu- MC).
enum class ChargeConvention {
  FieldSign,       ///< q = sign(omega) * sign(B_z)   (default; = -sign(omega) for HPS where B_z,trk < 0)
  OmegaSign,       ///< q = +sign(omega)
  MinusOmegaSign,  ///< q = -sign(omega)
};

/// s in q = s * sign(omega). Throws std::invalid_argument for FieldSign with bz == 0.
double chargeFactor(ChargeConvention conv, double bz);

/// cov15 (LCIO lower-triangle packing) <-> symmetric 5x5.
Acts::SquareMatrix<5> unpackCov15(const std::array<double, 15>& cov15);
std::array<double, 15> packCov15(const Acts::SquareMatrix<5>& cov);

/// (d0, phi0, omega, z0, tanLambda) as a vector, and back (the cov15 of the result is left zero).
Acts::Vector<5> helixVector(const LcioHelix& h);
LcioHelix helixFromVector(const Acts::Vector<5>& v);

/// Bound vector (loc0, loc1, phi, theta, q/p, t) on a perigee surface at the helix pivot.
/// bz = signed field along z_trk, native units; |bz| is the |B| hps-java used for omega.
/// Throws std::invalid_argument if bz == 0 or omega == 0.
Acts::BoundVector lcioToBoundVector(const Acts::Vector<5>& helix, double bz, ChargeConvention conv,
                                    double time = 0.);
/// Inverse of lcioToBoundVector (time is dropped). phi0 is returned in [-pi, pi).
Acts::Vector<5> boundVectorToLcio(const Acts::BoundVector& bound, double bz, ChargeConvention conv);

/// Analytic Jacobian d(loc0, loc1, phi, theta, q/p, t) / d(d0, phi0, omega, z0, tanLambda); the time row is zero.
Acts::Matrix<6, 5> lcioToBoundJacobian(const Acts::Vector<5>& helix, double bz, ChargeConvention conv);
/// Analytic Jacobian d(d0, phi0, omega, z0, tanLambda) / d(loc0, loc1, phi, theta, q/p, t); the time column is zero.
Acts::Matrix<5, 6> boundToLcioJacobian(const Acts::BoundVector& bound, double bz, ChargeConvention conv);

struct LcioToActsConfig {
  ChargeConvention charge = ChargeConvention::FieldSign;
  /// Bound time and its variance (not in LCIO). Default: t = 0 with sigma_t = 1 us.
  double time = 0.;
  double timeVariance = (1000. * Acts::UnitConstants::ns) * (1000. * Acts::UnitConstants::ns);
  Acts::ParticleHypothesis particleHypothesis = Acts::ParticleHypothesis::electron();
};

/// LCIO -> ACTS. The surface is a PerigeeSurface at `pivot` (tracking frame, axis along z_trk, no rotation).
/// The 6x6 covariance is J C5 J^T (analytic J) plus the configured time variance.
Acts::BoundTrackParameters lcioToActs(const LcioHelix& helix, const Acts::Vector3& pivot, double bz,
                                      const LcioToActsConfig& cfg = {});

/// ACTS -> LCIO for parameters already on a PerigeeSurface whose axis is z_trk (throws std::invalid_argument
/// otherwise). The pivot of the result is the surface centre, referenceSurface().center(gctx).
/// The cov15 is zero if the parameters have no covariance.
LcioHelix actsToLcio(const Acts::BoundTrackParameters& params, double bz, const Acts::GeometryContext& gctx,
                     ChargeConvention conv = ChargeConvention::FieldSign);

struct PerigeePropagationConfig {
  ChargeConvention charge = ChargeConvention::FieldSign;
  /// Signed B_z used for omega and the charge rule. If unset: sign(B_z) * |B| of the field provider at
  /// bFieldPoint (hps-java uses |B|; at the sensor-plane centre for the per-layer states).
  std::optional<double> bz;
  /// Where |B| is evaluated when bz is unset. Default: the perigee reference point.
  std::optional<Acts::Vector3> bFieldPoint;
  /// Propagation direction. If unset: forward if (ref - start position) . start direction >= 0, else backward.
  std::optional<Acts::Direction> direction;
  unsigned int maxSteps = 10000;
  double pathLimit = std::numeric_limits<double>::max();
  double stepTolerance = 1e-4;
  /// Distance at which the target surface counts as reached (ACTS default s_onSurfaceTolerance = 1e-4 mm).
  /// loc1 (z0) is read at the stopping point, so it is off by up to ~tanL * surfaceTolerance.
  double surfaceTolerance = 1e-4;
  double maxStepSize = std::numeric_limits<double>::max();
};

/// Propagate any bound parameters to PerigeeSurface(ref) with the given propagator (e.g. with a navigator and
/// material); the options are built from cfg (direction, maxSteps, pathLimit, stepTolerance, maxStepSize).
Acts::Result<Acts::BoundTrackParameters> propagateToPerigee(const Acts::BoundTrackParameters& start,
                                                            const Acts::Vector3& ref,
                                                            const Acts::BasePropagator& propagator,
                                                            const Acts::GeometryContext& gctx,
                                                            const Acts::MagneticFieldContext& mctx,
                                                            const PerigeePropagationConfig& cfg = {});

/// Same, with an EigenStepper in `field` and no navigator (no material, no geometry).
Acts::Result<Acts::BoundTrackParameters> propagateToPerigee(
    const Acts::BoundTrackParameters& start, const Acts::Vector3& ref,
    std::shared_ptr<const Acts::MagneticFieldProvider> field, const Acts::GeometryContext& gctx,
    const Acts::MagneticFieldContext& mctx, const PerigeePropagationConfig& cfg = {});

/// propagateToPerigee (EigenStepper in `field`) followed by actsToLcio; bz from cfg or from `field` (see cfg.bz).
Acts::Result<LcioHelix> propagateToLcio(const Acts::BoundTrackParameters& start, const Acts::Vector3& ref,
                                        std::shared_ptr<const Acts::MagneticFieldProvider> field,
                                        const Acts::GeometryContext& gctx, const Acts::MagneticFieldContext& mctx,
                                        const PerigeePropagationConfig& cfg = {});

/// The signed B_z rule used by propagateToLcio when cfg.bz is unset: sign(B_z(point)) * |B(point)|.
double signedFieldMagnitude(const Acts::MagneticFieldProvider& field, const Acts::Vector3& point,
                            const Acts::MagneticFieldContext& mctx);

}  // namespace hpsacts
