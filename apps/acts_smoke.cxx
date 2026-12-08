// Smoke test: ACTS + LCIO link together; propagate a 3.5 GeV muon through a
// constant 1 T field (B along y, beam along z as in the HPS detector frame) to a
// plane at z = 100 mm and print the bending. Analytic sagitta check included.
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>
#include <Acts/EventData/ParticleHypothesis.hpp>

#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/MagneticField/ConstantBField.hpp>
#include <Acts/MagneticField/MagneticFieldContext.hpp>
#include <Acts/Propagator/EigenStepper.hpp>
#include <Acts/Propagator/Propagator.hpp>
#include <Acts/Propagator/VoidNavigator.hpp>
#include <Acts/Surfaces/PerigeeSurface.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>
#include <Acts/Utilities/Logger.hpp>
#include <Acts/ActsVersion.hpp>
#include <IOIMPL/LCFactory.h>
#include <cmath>
#include <iostream>

using namespace Acts::UnitLiterals;

int main() {
  std::cout << "ACTS version " << Acts::VersionMajor << "." << Acts::VersionMinor << "."
            << Acts::VersionPatch << "\n";
  const Acts::GeometryContext gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
  Acts::MagneticFieldContext mctx;
  const double B = 1.0_T;
  auto field = std::make_shared<Acts::ConstantBField>(Acts::Vector3(0, B, 0));
  using Stepper = Acts::EigenStepper<>;
  using Prop = Acts::Propagator<Stepper, Acts::VoidNavigator>;
  Prop prop(Stepper(field), Acts::VoidNavigator{});

  auto perigee = Acts::Surface::makeShared<Acts::PerigeeSurface>(Acts::Vector3(0, 0, 0));
  const double p = 3.5_GeV;
  Acts::BoundVector par = Acts::BoundVector::Zero();
  par[Acts::eBoundPhi] = 0.;               // direction in x-y plane...
  par[Acts::eBoundTheta] = 0.;             // ...theta = 0 -> along +z (beam)
  par[Acts::eBoundTheta] = 1e-6;           // avoid exact theta=0 singularity
  par[Acts::eBoundQOverP] = -1. / p;       // mu-
  Acts::BoundTrackParameters start(perigee, par, std::nullopt, Acts::ParticleHypothesis::muon());

  Acts::Transform3 t = Acts::Transform3::Identity();
  t.translation() = Acts::Vector3(0, 0, 100_mm);
  auto plane = Acts::Surface::makeShared<Acts::PlaneSurface>(t);

  Prop::Options<> opt(gctx, mctx);
  auto res = prop.propagate(start, *plane, opt);
  if (!res.ok()) { std::cerr << "propagation failed: " << res.error().message() << "\n"; return 1; }
  auto pos = res->endParameters->position(gctx);
  // circle radius R = p / (0.3 B) [m, GeV, T]; sagitta-like deflection dx = R - sqrt(R^2 - z^2)
  const double R = (p / 1_GeV) / (0.299792458 * (B / 1_T)) * 1_m;
  const double zz = 100_mm, dx = R - std::sqrt(R * R - zz * zz);
  std::cout << "end position (mm): " << pos.transpose() / 1_mm << "\n";
  std::cout << "|x| deflection: ACTS " << std::abs(pos.x()) / 1_mm << " mm, analytic "
            << dx / 1_mm << " mm\n";
  auto* rd = IOIMPL::LCFactory::getInstance()->createLCReader();
  delete rd;
  std::cout << "LCIO reader created OK\n";
  return std::abs(std::abs(pos.x()) - dx) < 1e-3 * dx ? 0 : 3;
}
