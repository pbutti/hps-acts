#include "HpsActsBindings.h"
#include "hpsacts/HpsField.h"

#include <Acts/MagneticField/MagneticFieldProvider.hpp>

#include <memory>
#include <string>

namespace py = pybind11;
using namespace pybind11::literals;

namespace hpsacts::python {

void addField(py::module_& m) {
  const FieldMapConfig d;
  py::class_<FieldMapConfig>(m, "FieldMapConfig", "HPS dipole field map (hps-fieldmaps text format), see HpsField.h")
      .def(py::init([](const std::string& file, double xOffset, double yOffset, double zOffset, double scale,
                       Frame frame) {
             FieldMapConfig c;
             c.file = file;
             c.xOffset = xOffset;
             c.yOffset = yOffset;
             c.zOffset = zOffset;
             c.scale = scale;
             c.frame = frame;
             return c;
           }),
           "file"_a = std::string{}, py::kw_only(), "xOffset"_a = d.xOffset, "yOffset"_a = d.yOffset,
           "zOffset"_a = d.zOffset, "scale"_a = d.scale, "frame"_a = d.frame)
      .def_readwrite("file", &FieldMapConfig::file)
      .def_readwrite("xOffset", &FieldMapConfig::xOffset)
      .def_readwrite("yOffset", &FieldMapConfig::yOffset)
      .def_readwrite("zOffset", &FieldMapConfig::zOffset)
      .def_readwrite("scale", &FieldMapConfig::scale)
      .def_readwrite("frame", &FieldMapConfig::frame);

  // Returned as the ACTS base class; pybind11 resolves the dynamic type, InterpolatedBFieldMap<Grid<Vector3,
  // 3 x Equidistant>>, which acts registers as acts.InterpolatedMagneticField3.
  m.def(
      "loadFieldMap",
      [](const FieldMapConfig& cfg) -> std::shared_ptr<Acts::MagneticFieldProvider> { return loadFieldMap(cfg); },
      "config"_a, "Load an HPS field map; returns an acts.MagneticFieldProvider (in config.frame)");
}

}  // namespace hpsacts::python
