#include "HpsActsBindings.h"
#include "hpsacts/algorithms/HpsEventCounterAlgorithm.h"

#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsPython/Utilities/Macros.hpp>

namespace py = pybind11;

namespace hpsacts::python {

void addAlgorithms(py::module_& m) {
  // ACTS_PYTHON_DECLARE_ALGORITHM(type, module, name, config members...) is all a new algorithm needs. Here it is
  // spelled out (the macro is declareAlgorithm + ACTS_PYTHON_STRUCT) only to add the read-only counters.
  {
    auto [alg, c] = declareAlgorithm<HpsEventCounterAlgorithm, ActsExamples::IAlgorithm>(
        m, "HpsEventCounterAlgorithm");
    ACTS_PYTHON_STRUCT(c, logEvery, expectedEvents);
    alg.def_property_readonly("nEvents", &HpsEventCounterAlgorithm::nEvents)
        .def_property_readonly("eventNumberSum", &HpsEventCounterAlgorithm::eventNumberSum);
  }
}

}  // namespace hpsacts::python
