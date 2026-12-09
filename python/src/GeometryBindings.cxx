#include "HpsActsBindings.h"
#include "hpsacts/HpsFrame.h"
#include "hpsacts/HpsGeometry.h"

#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Surfaces/Surface.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <pybind11/stl.h>

#include <memory>
#include <string>

namespace py = pybind11;
using namespace pybind11::literals;

namespace hpsacts::python {

namespace {

using GeoPtr = std::shared_ptr<HpsTrackingGeometry>;
using ElementPtr = std::shared_ptr<HpsSensorElement>;

// Lifetime: the sensor surfaces refer to their HpsSensorElement (placement) by raw pointer, and the elements are
// owned by HpsTrackingGeometry, not by the Acts::TrackingGeometry. Every pointer handed to Python therefore shares
// ownership of its owner (aliasing constructor): the acts.TrackingGeometry keeps the whole HpsTrackingGeometry
// alive, a sensor surface keeps its element alive.
std::shared_ptr<const Acts::TrackingGeometry> trackingGeometryOf(const GeoPtr& geo) {
  return {geo, geo->trackingGeometry.get()};
}

ElementPtr findBySensorId(const GeoPtr& geo, std::int64_t sensorId) {
  auto it = geo->bySensorId.find(sensorId);
  return it == geo->bySensorId.end() ? nullptr : geo->elements[it->second];
}

ElementPtr findByGeometryId(const GeoPtr& geo, std::uint64_t value) {
  auto it = geo->byGeometryId.find(value);
  return it == geo->byGeometryId.end() ? nullptr : geo->elements[it->second];
}

}  // namespace

void addGeometry(py::module_& m) {
  py::enum_<Frame>(m, "Frame", "Global frame of a geometry or field: HPS tracking frame (default) or detector frame")
      .value("Tracking", Frame::Tracking)
      .value("Detector", Frame::Detector);
  m.def("parseFrame", [](const std::string& s) { return parseFrame(s); }, "name"_a,
        "Frame from 'tracking'/'trk' or 'detector'/'det'");

  {
    const BuildOptions d;
    py::class_<BuildOptions>(m, "BuildOptions", "Options of buildTrackingGeometry (see HpsGeometry.h)")
        .def(py::init([](Frame frame, bool physicalBounds, double envelopeBeam, double envelopeTransverse,
                         double worldEnvelope, double upstreamStart) {
               BuildOptions o;
               o.frame = frame;
               o.physicalBounds = physicalBounds;
               o.envelopeBeam = envelopeBeam;
               o.envelopeTransverse = envelopeTransverse;
               o.worldEnvelope = worldEnvelope;
               o.upstreamStart = upstreamStart;
               return o;
             }),
             py::kw_only(), "frame"_a = d.frame, "physicalBounds"_a = d.physicalBounds,
             "envelopeBeam"_a = d.envelopeBeam, "envelopeTransverse"_a = d.envelopeTransverse,
             "worldEnvelope"_a = d.worldEnvelope, "upstreamStart"_a = d.upstreamStart)
        .def_readwrite("frame", &BuildOptions::frame)
        .def_readwrite("physicalBounds", &BuildOptions::physicalBounds)
        .def_readwrite("envelopeBeam", &BuildOptions::envelopeBeam)
        .def_readwrite("envelopeTransverse", &BuildOptions::envelopeTransverse)
        .def_readwrite("worldEnvelope", &BuildOptions::worldEnvelope)
        .def_readwrite("upstreamStart", &BuildOptions::upstreamStart);
  }

  // One SVT sensor (read-only view of the JSON spec + its ACTS surface).
  py::class_<HpsSensorElement, ElementPtr>(m, "HpsSensor")
      .def_property_readonly("name", [](const HpsSensorElement& e) { return e.spec().name; })
      .def_property_readonly("sensorId", [](const HpsSensorElement& e) { return e.spec().sensorId; })
      .def_property_readonly("layer", [](const HpsSensorElement& e) { return e.spec().layer; })
      .def_property_readonly("moduleLayer", [](const HpsSensorElement& e) { return e.spec().moduleLayer(); })
      .def_property_readonly("module", [](const HpsSensorElement& e) { return e.spec().module; })
      .def_property_readonly("millepedeId", [](const HpsSensorElement& e) { return e.spec().millepedeId; })
      .def_property_readonly("top", [](const HpsSensorElement& e) { return e.spec().top; })
      .def_property_readonly("axial", [](const HpsSensorElement& e) { return e.spec().axial; })
      .def_property_readonly("side", [](const HpsSensorElement& e) { return e.spec().side; })
      .def_property_readonly("readoutPitch", [](const HpsSensorElement& e) { return e.spec().readoutPitch; })
      .def_property_readonly("nReadoutStrips", [](const HpsSensorElement& e) { return e.spec().nReadoutStrips; })
      .def_property_readonly("geometryId",
                             [](const HpsSensorElement& e) { return e.surface().geometryId(); })
      .def_property_readonly(
          "surface",
          [](const ElementPtr& e) { return std::shared_ptr<Acts::Surface>(e, &e->surface()); },
          "The sensitive acts.Surface (keeps the sensor alive)")
      .def("__repr__", [](const HpsSensorElement& e) {
        return "<hpsacts.HpsSensor " + e.spec().name + " sensorId=" + std::to_string(e.spec().sensorId) +
               " geometryId=" + std::to_string(e.surface().geometryId().value()) + ">";
      });

  py::class_<HpsTrackingGeometry, GeoPtr>(m, "HpsTrackingGeometry",
                                          "HPS SVT tracking geometry; trackingGeometry is the acts.TrackingGeometry")
      .def_property_readonly("trackingGeometry", &trackingGeometryOf,
                             "acts.TrackingGeometry, usable directly by acts.examples algorithms")
      .def_readonly("frame", &HpsTrackingGeometry::frame)
      .def_property_readonly("detector", [](const HpsTrackingGeometry& g) { return g.spec.detector; })
      .def_property_readonly("alignmentSource", [](const HpsTrackingGeometry& g) { return g.spec.alignmentSource; })
      .def_property_readonly("sensors", [](const HpsTrackingGeometry& g) { return g.elements; },
                             "All sensors, in the order of the JSON")
      .def("__len__", [](const HpsTrackingGeometry& g) { return g.elements.size(); })
      .def("findBySensorId", &findBySensorId, "sensorId"_a, "Sensor of an hps sensor id (JSON sensor_id), or None")
      .def("findByGeometryId", &findByGeometryId, "geometryId"_a, "Sensor of a geometry id value, or None")
      .def(
          "findByGeometryId",
          [](const GeoPtr& g, const Acts::GeometryIdentifier& id) { return findByGeometryId(g, id.value()); },
          "geometryId"_a, "Sensor of an acts.GeometryIdentifier, or None");

  m.def(
      "buildTrackingGeometry",
      [](const std::string& jsonPath, const BuildOptions& options, Acts::Logging::Level level) {
        auto logger = Acts::getDefaultLogger("HpsGeometry", level);
        const auto gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
        return std::make_shared<HpsTrackingGeometry>(
            buildTrackingGeometry(readSvtJson(jsonPath), gctx, options, *logger));
      },
      "jsonPath"_a, "options"_a = BuildOptions{}, "level"_a = Acts::Logging::WARNING,
      "Build the Gen3 tracking geometry from the hps-java SvtGeometryExportDriver JSON. Returns an "
      "HpsTrackingGeometry; pass its .trackingGeometry to ACTS.");
}

}  // namespace hpsacts::python
