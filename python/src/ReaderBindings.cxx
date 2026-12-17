#include "HpsActsBindings.h"
#include "hpsacts/algorithms/HpsLcioCheckAlgorithm.h"
#include "hpsacts/algorithms/HpsLcioReader.h"
#include "hpsacts/algorithms/HpsMeasurementMaker.h"

#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsPython/Utilities/Macros.hpp>

namespace py = pybind11;

namespace hpsacts::python {

void addReaders(py::module_& m) {
  // The LCIO reader: ACTS_PYTHON_DECLARE_READER binds the (config, level) constructor and Config
  // members; Sequencer.addReader takes it as an IReader (bound in acts.examples).
  ACTS_PYTHON_DECLARE_READER(
      HpsLcioReader, m, "HpsLcioReader",  //
      input, clusters, tracks, trackToParticle, mcParticles, simHits, rawToSim,  //
      clustersOut, javaTracksOut, clusterTruthOut, simHitsOut, particlesOut, eventInfoOut,   //
      expectedEvents, logEvery, allowOutOfOrder);

  // The whiteboard check of the reader chain: spelled-out declareAlgorithm (like
  // HpsEventCounterAlgorithm) to add the read-only totals.
  {
    auto [alg, c] =
        declareAlgorithm<HpsLcioCheckAlgorithm, ActsExamples::IAlgorithm>(m, "HpsLcioCheckAlgorithm");
    ACTS_PYTHON_STRUCT(c, clusters, javaTracks, clusterTruth, particles, eventInfo,
                       expectedEvents, expectedClusters, expectedTracks, expectedTrackHits);
    alg.def_property_readonly("nEvents", &HpsLcioCheckAlgorithm::nEvents)
        .def_property_readonly("nClusters", &HpsLcioCheckAlgorithm::nClusters)
        .def_property_readonly("nTracks", &HpsLcioCheckAlgorithm::nTracks)
        .def_property_readonly("nTrackHits", &HpsLcioCheckAlgorithm::nTrackHits)
        .def_property_readonly("nTrackHitsUnmapped", &HpsLcioCheckAlgorithm::nTrackHitsUnmapped)
        .def_property_readonly("nClustersWithTruth", &HpsLcioCheckAlgorithm::nClustersWithTruth)
        .def_property_readonly("nTracksWithParticle", &HpsLcioCheckAlgorithm::nTracksWithParticle);
  }

  // The hit-to-surface attachment: hps_clusters -> measurements on the ACTS sensor surfaces.
  {
    auto [alg, c] =
        declareAlgorithm<HpsMeasurementMaker, ActsExamples::IAlgorithm>(m, "HpsMeasurementMaker");
    ACTS_PYTHON_STRUCT(c, geometry, inputClusters, inputClusterTruth, outputMeasurements,
                       outputMeasurementParticlesMap, outputParticleMeasurementsMap,
                       outputClusterToMeasurement, planeTolerance, boundsTolerance,
                       expectedDropped, expectedFlagged);
    alg.def_property_readonly("nMeasurements", &HpsMeasurementMaker::nMeasurements)
        .def_property_readonly("nDropped", &HpsMeasurementMaker::nDropped)
        .def_property_readonly("nFlagged", &HpsMeasurementMaker::nFlagged)
        .def_property_readonly("maxAbsW", &HpsMeasurementMaker::maxAbsW);
  }
}

}  // namespace hpsacts::python
