// hpsacts Python module: HPS geometry and field builders as ACTS Python objects, and the hps-acts ACTS Examples
// algorithms. Imported through the package python/hpsacts (import hpsacts).
#include "HpsActsBindings.h"

#include <pybind11/pybind11.h>

namespace py = pybind11;

PYBIND11_MODULE(_hpsacts, m) {
  m.doc() = "HPS SVT tracking with ACTS: geometry, field and Examples algorithms";

  // Register ACTS's types (core: TrackingGeometry, MagneticFieldProvider, logging.Level, ...; examples:
  // IAlgorithm, Sequencer) before ours refer to them as bases, arguments, defaults or return types.
  py::module_::import("acts");
  py::module_::import("acts.examples");

  hpsacts::python::addGeometry(m);
  hpsacts::python::addField(m);
  hpsacts::python::addAlgorithms(m);
  hpsacts::python::addReaders(m);
  hpsacts::python::addRefit(m);
}
