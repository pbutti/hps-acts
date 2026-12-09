#include "hpsacts/HpsTrackParams.h"

#include <Acts/Definitions/Direction.hpp>
#include <Acts/MagneticField/MagneticFieldProvider.hpp>
#include <Acts/Propagator/EigenStepper.hpp>
#include <Acts/Propagator/Propagator.hpp>
#include <Acts/Propagator/PropagatorOptions.hpp>
#include <Acts/Propagator/VoidNavigator.hpp>
#include <Acts/Surfaces/PerigeeSurface.hpp>
#include <Acts/Surfaces/Surface.hpp>

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace hpsacts {

namespace {

enum H : int { kD0 = 0, kPhi0, kOmega, kZ0, kTanL };

double wrapPhi(double phi) {
  // [-pi, pi)
  constexpr double twoPi = 2. * std::numbers::pi;
  double w = std::fmod(phi + std::numbers::pi, twoPi);
  if (w < 0.) w += twoPi;
  return w - std::numbers::pi;
}

void checkField(double bz) {
  if (bz == 0. || !std::isfinite(bz)) throw std::invalid_argument("HpsTrackParams: B_z must be finite and non-zero");
}

}  // namespace

double chargeFactor(ChargeConvention conv, double bz) {
  switch (conv) {
    case ChargeConvention::FieldSign:
      checkField(bz);
      return bz > 0. ? 1. : -1.;
    case ChargeConvention::OmegaSign:
      return 1.;
    case ChargeConvention::MinusOmegaSign:
      return -1.;
  }
  throw std::invalid_argument("HpsTrackParams: unknown ChargeConvention");
}

Acts::SquareMatrix<5> unpackCov15(const std::array<double, 15>& cov15) {
  Acts::SquareMatrix<5> c;
  int k = 0;
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j <= i; ++j) {
      c(i, j) = cov15[k];
      c(j, i) = cov15[k];
      ++k;
    }
  }
  return c;
}

std::array<double, 15> packCov15(const Acts::SquareMatrix<5>& cov) {
  std::array<double, 15> out{};
  int k = 0;
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j <= i; ++j) out[k++] = 0.5 * (cov(i, j) + cov(j, i));
  }
  return out;
}

Acts::Vector<5> helixVector(const LcioHelix& h) {
  Acts::Vector<5> v;
  v << h.d0, h.phi0, h.omega, h.z0, h.tanLambda;
  return v;
}

LcioHelix helixFromVector(const Acts::Vector<5>& v) {
  LcioHelix h;
  h.d0 = v[kD0];
  h.phi0 = v[kPhi0];
  h.omega = v[kOmega];
  h.z0 = v[kZ0];
  h.tanLambda = v[kTanL];
  return h;
}

// q/p = q / p = s sign(omega) |omega| cos(lambda) / |B| = s omega / (|B| sqrt(1 + tanL^2))
Acts::BoundVector lcioToBoundVector(const Acts::Vector<5>& helix, double bz, ChargeConvention conv, double time) {
  checkField(bz);
  if (helix[kOmega] == 0.) throw std::invalid_argument("HpsTrackParams: omega == 0 (infinite momentum)");
  const double s = chargeFactor(conv, bz);
  const double t = helix[kTanL];
  Acts::BoundVector b;
  b[Acts::eBoundLoc0] = helix[kD0];
  b[Acts::eBoundLoc1] = helix[kZ0];
  b[Acts::eBoundPhi] = helix[kPhi0];
  b[Acts::eBoundTheta] = 0.5 * std::numbers::pi - std::atan(t);
  b[Acts::eBoundQOverP] = s * helix[kOmega] / (std::abs(bz) * std::sqrt(1. + t * t));
  b[Acts::eBoundTime] = time;
  return b;
}

// omega = s (q/p) |B| / cos(lambda) = s (q/p) |B| / sin(theta), tanL = cot(theta)
Acts::Vector<5> boundVectorToLcio(const Acts::BoundVector& b, double bz, ChargeConvention conv) {
  checkField(bz);
  const double s = chargeFactor(conv, bz);
  const double th = b[Acts::eBoundTheta];
  Acts::Vector<5> h;
  h[kD0] = b[Acts::eBoundLoc0];
  h[kZ0] = b[Acts::eBoundLoc1];
  h[kPhi0] = wrapPhi(b[Acts::eBoundPhi]);
  h[kTanL] = std::cos(th) / std::sin(th);
  h[kOmega] = s * b[Acts::eBoundQOverP] * std::abs(bz) / std::sin(th);
  return h;
}

Acts::Matrix<6, 5> lcioToBoundJacobian(const Acts::Vector<5>& helix, double bz, ChargeConvention conv) {
  checkField(bz);
  const double s = chargeFactor(conv, bz);
  const double t = helix[kTanL];
  const double w = helix[kOmega];
  const double absB = std::abs(bz);
  const double opt2 = 1. + t * t;
  Acts::Matrix<6, 5> j = Acts::Matrix<6, 5>::Zero();
  j(Acts::eBoundLoc0, kD0) = 1.;
  j(Acts::eBoundLoc1, kZ0) = 1.;
  j(Acts::eBoundPhi, kPhi0) = 1.;
  j(Acts::eBoundTheta, kTanL) = -1. / opt2;
  j(Acts::eBoundQOverP, kOmega) = s / (absB * std::sqrt(opt2));
  j(Acts::eBoundQOverP, kTanL) = -s * w * t / (absB * opt2 * std::sqrt(opt2));
  return j;
}

Acts::Matrix<5, 6> boundToLcioJacobian(const Acts::BoundVector& b, double bz, ChargeConvention conv) {
  checkField(bz);
  const double s = chargeFactor(conv, bz);
  const double th = b[Acts::eBoundTheta];
  const double qop = b[Acts::eBoundQOverP];
  const double absB = std::abs(bz);
  const double sn = std::sin(th);
  const double cs = std::cos(th);
  Acts::Matrix<5, 6> j = Acts::Matrix<5, 6>::Zero();
  j(kD0, Acts::eBoundLoc0) = 1.;
  j(kZ0, Acts::eBoundLoc1) = 1.;
  j(kPhi0, Acts::eBoundPhi) = 1.;
  j(kTanL, Acts::eBoundTheta) = -1. / (sn * sn);
  j(kOmega, Acts::eBoundQOverP) = s * absB / sn;
  j(kOmega, Acts::eBoundTheta) = -s * qop * absB * cs / (sn * sn);
  return j;
}

Acts::BoundTrackParameters lcioToActs(const LcioHelix& helix, const Acts::Vector3& pivot, double bz,
                                      const LcioToActsConfig& cfg) {
  const Acts::Vector<5> h = helixVector(helix);
  const Acts::BoundVector b = lcioToBoundVector(h, bz, cfg.charge, cfg.time);
  const Acts::Matrix<6, 5> j = lcioToBoundJacobian(h, bz, cfg.charge);
  Acts::BoundMatrix cov = j * unpackCov15(helix.cov) * j.transpose();
  cov(Acts::eBoundTime, Acts::eBoundTime) = cfg.timeVariance;
  auto surface = Acts::Surface::makeShared<Acts::PerigeeSurface>(pivot);
  return Acts::BoundTrackParameters(std::move(surface), b, cov, cfg.particleHypothesis);
}

LcioHelix actsToLcio(const Acts::BoundTrackParameters& params, double bz, const Acts::GeometryContext& gctx,
                     ChargeConvention conv) {
  const Acts::Surface& surf = params.referenceSurface();
  if (surf.type() != Acts::Surface::Perigee) {
    throw std::invalid_argument("HpsTrackParams::actsToLcio: parameters are not on a PerigeeSurface");
  }
  const Acts::RotationMatrix3 rot = surf.localToGlobalTransform(gctx).rotation();
  if (!rot.isApprox(Acts::RotationMatrix3::Identity(), 1e-12)) {
    throw std::invalid_argument("HpsTrackParams::actsToLcio: perigee axis is not z_trk (rotated surface)");
  }
  LcioHelix out = helixFromVector(boundVectorToLcio(params.parameters(), bz, conv));
  if (params.covariance().has_value()) {
    const Acts::Matrix<5, 6> j = boundToLcioJacobian(params.parameters(), bz, conv);
    out.cov = packCov15(j * (*params.covariance()) * j.transpose());
  }
  return out;
}

double signedFieldMagnitude(const Acts::MagneticFieldProvider& field, const Acts::Vector3& point,
                            const Acts::MagneticFieldContext& mctx) {
  auto cache = field.makeCache(mctx);
  auto res = field.getField(point, cache);
  if (!res.ok()) throw std::runtime_error("HpsTrackParams: field lookup failed: " + res.error().message());
  const Acts::Vector3 b = *res;
  return (b.z() >= 0. ? 1. : -1.) * b.norm();
}

Acts::Result<Acts::BoundTrackParameters> propagateToPerigee(const Acts::BoundTrackParameters& start,
                                                            const Acts::Vector3& ref,
                                                            const Acts::BasePropagator& propagator,
                                                            const Acts::GeometryContext& gctx,
                                                            const Acts::MagneticFieldContext& mctx,
                                                            const PerigeePropagationConfig& cfg) {
  auto target = Acts::Surface::makeShared<Acts::PerigeeSurface>(ref);
  Acts::PropagatorPlainOptions opt(gctx, mctx);
  if (cfg.direction) {
    opt.direction = *cfg.direction;
  } else {
    const double proj = (ref - start.position(gctx)).dot(start.direction());
    opt.direction = proj >= 0. ? Acts::Direction::Forward() : Acts::Direction::Backward();
  }
  opt.maxSteps = cfg.maxSteps;
  opt.pathLimit = cfg.pathLimit;
  opt.surfaceTolerance = cfg.surfaceTolerance;
  opt.stepping.stepTolerance = cfg.stepTolerance;
  opt.stepping.maxStepSize = cfg.maxStepSize;
  return propagator.propagateToSurface(start, *target, opt);
}

Acts::Result<Acts::BoundTrackParameters> propagateToPerigee(
    const Acts::BoundTrackParameters& start, const Acts::Vector3& ref,
    std::shared_ptr<const Acts::MagneticFieldProvider> field, const Acts::GeometryContext& gctx,
    const Acts::MagneticFieldContext& mctx, const PerigeePropagationConfig& cfg) {
  using Prop = Acts::Propagator<Acts::EigenStepper<>, Acts::VoidNavigator>;
  const Prop prop(Acts::EigenStepper<>(std::move(field)), Acts::VoidNavigator());
  return propagateToPerigee(start, ref, static_cast<const Acts::BasePropagator&>(prop), gctx, mctx, cfg);
}

Acts::Result<LcioHelix> propagateToLcio(const Acts::BoundTrackParameters& start, const Acts::Vector3& ref,
                                        std::shared_ptr<const Acts::MagneticFieldProvider> field,
                                        const Acts::GeometryContext& gctx, const Acts::MagneticFieldContext& mctx,
                                        const PerigeePropagationConfig& cfg) {
  const double bz = cfg.bz ? *cfg.bz : signedFieldMagnitude(*field, cfg.bFieldPoint.value_or(ref), mctx);
  auto res = propagateToPerigee(start, ref, std::move(field), gctx, mctx, cfg);
  if (!res.ok()) return res.error();
  return actsToLcio(*res, bz, gctx, cfg.charge);
}

}  // namespace hpsacts
