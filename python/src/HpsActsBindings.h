#pragma once
// Pieces of the hpsacts Python module (_hpsacts). Each add* function registers one group of bindings.
// The module imports acts and acts.examples first, so every ACTS type used here (TrackingGeometry, Surface,
// GeometryIdentifier, MagneticFieldProvider, logging.Level, IAlgorithm) is already registered with pybind11 and
// is shared with ACTS's own modules (same pybind11 version and ABI, see cmake/ExternSources.cmake).
#include <pybind11/pybind11.h>

namespace hpsacts::python {

void addGeometry(pybind11::module_& m);
void addField(pybind11::module_& m);
void addAlgorithms(pybind11::module_& m);
void addReaders(pybind11::module_& m);
void addRefit(pybind11::module_& m);

}  // namespace hpsacts::python
