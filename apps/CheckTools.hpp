#pragma once
// Shared pieces of the geometry check apps: an independent copy of the frame rotation, the
// straight-line ray set and an ACTS straight-line propagation that records the sensors crossed.
#include "hpsacts/HpsGeometry.h"

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/Propagator/ActorList.hpp>
#include <Acts/Propagator/MaterialInteractor.hpp>
#include <Acts/Propagator/Navigator.hpp>
#include <Acts/Propagator/Propagator.hpp>
#include <Acts/Propagator/StraightLineStepper.hpp>
#include <Acts/Propagator/SurfaceCollector.hpp>

#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace hpscheck {

/// Detector -> tracking frame, written out here independently of hpsacts::detToTracking() so that
/// the checks catch a broken library matrix: x_trk = z_det, y_trk = x_det, z_trk = y_det.
inline Acts::RotationMatrix3 referenceDetToTracking() {
  Acts::RotationMatrix3 r = Acts::RotationMatrix3::Zero();
  r(0, 2) = 1;  // x_trk <- z_det
  r(1, 0) = 1;  // y_trk <- x_det
  r(2, 1) = 1;  // z_trk <- y_det
  return r;
}
inline Acts::RotationMatrix3 referenceDetToFrame(hpsacts::Frame f) {
  return f == hpsacts::Frame::Tracking ? referenceDetToTracking() : Acts::RotationMatrix3::Identity();
}

/// Ray directions from the target, in the DETECTOR frame: one to every sensor centre, then nRandom
/// random rays towards the SVT acceptance (and some beyond it, and through the beam gap).
inline std::vector<Acts::Vector3> detectorFrameRays(const hpsacts::SvtSpec& detSpec, std::size_t nRandom,
                                                    std::uint64_t seed = 12345) {
  std::vector<Acts::Vector3> dirs;
  for (const auto& sp : detSpec.sensors) dirs.push_back(sp.translation.normalized());
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> slopeX(-0.25, 0.35), slopeY(-0.09, 0.09);
  for (std::size_t i = 0; i < nRandom; ++i) dirs.push_back(Acts::Vector3(slopeX(rng), slopeY(rng), 1).normalized());
  return dirs;
}

struct RayResult {
  bool ok = false;
  std::string error;
  std::vector<std::size_t> sensors;       // indices into geo.elements, in crossing order
  std::vector<Acts::Vector3> positions;   // global crossing positions
  double materialInX0 = 0;
};

/// Straight-line propagation through an HpsTrackingGeometry with the Gen3 Navigator.
class RayPropagator {
 public:
  RayPropagator(const hpsacts::HpsTrackingGeometry& geo, const Acts::Logger& logger)
      : m_geo(geo), m_prop(Stepper{}, Acts::Navigator(navConfig(geo), logger.clone("Navigator")),
                           logger.clone("Propagator")) {}

  RayResult propagate(const Acts::GeometryContext& gctx, const Acts::Vector3& origin, const Acts::Vector3& dir) const {
    using namespace Acts::UnitLiterals;
    RayResult res;
    const auto start = Acts::BoundTrackParameters::createCurvilinear(
        Acts::Vector4(origin.x(), origin.y(), origin.z(), 0), dir, 1 / 1_GeV, std::nullopt,
        Acts::ParticleHypothesis::electron());
    const Acts::MagneticFieldContext mctx;
    typename Prop::template Options<Actors> options(gctx, mctx);
    options.pathLimit = 3_m;
    options.stepping.maxStepSize = 1_m;
    auto& mi = options.actor.template get<Acts::MaterialInteractor>();
    mi.energyLoss = false;
    mi.multipleScattering = false;
    mi.recordInteractions = true;
    auto state = m_prop.makeState(options);
    auto result = m_prop.propagate(state, start);
    if (!result.ok()) {
      res.error = result.error().message();
      return res;
    }
    res.ok = true;
    for (const auto& h : state.actor.template get<Acts::SurfaceCollector<>::State>().collected) {
      auto it = m_geo.byGeometryId.find(h.surface->geometryId().value());
      if (it != m_geo.byGeometryId.end()) {
        res.sensors.push_back(it->second);
        res.positions.push_back(h.position);
      }
    }
    res.materialInX0 = state.actor.template get<Acts::MaterialInteractor::State>().materialInX0;
    return res;
  }

 private:
  using Stepper = Acts::StraightLineStepper;
  using Prop = Acts::Propagator<Stepper, Acts::Navigator>;
  using Actors = Acts::ActorList<Acts::DefaultActor, Acts::SurfaceCollector<>, Acts::MaterialInteractor>;

  static Acts::Navigator::Config navConfig(const hpsacts::HpsTrackingGeometry& geo) {
    Acts::Navigator::Config ncfg{geo.trackingGeometry};
    ncfg.resolveSensitive = true;
    ncfg.resolveMaterial = true;
    ncfg.resolvePassive = false;
    return ncfg;
  }

  const hpsacts::HpsTrackingGeometry& m_geo;
  Prop m_prop;
};

}  // namespace hpscheck
