#include "HpsActsBindings.h"
#include "hpsacts/HpsBeamSpot.h"
#include "hpsacts/algorithms/HpsFitComparisonWriter.h"
#include "hpsacts/algorithms/HpsProtoTrackCreator.h"
#include "hpsacts/algorithms/HpsRefitCheckAlgorithm.h"

#include <ActsExamples/Framework/IAlgorithm.hpp>
#include <ActsPython/Utilities/Macros.hpp>

namespace py = pybind11;

namespace hpsacts::python {

void addRefit(pybind11::module_& m) {
  using namespace pybind11::literals;
  // Proto-track source and beam-spot mismatch policy of HpsProtoTrackCreator
  py::enum_<ProtoTrackSource>(m, "ProtoTrackSource",
                              "Where HpsProtoTrackCreator takes the hit lists from: one proto "
                              "track per MCParticle (truth) or one per hps-java "
                              "KalmanFullTracks track, with Java's own hits (java)")
      .value("Truth", ProtoTrackSource::Truth)
      .value("Java", ProtoTrackSource::Java);
  py::enum_<JavaSeedParameters>(m, "JavaSeedParameters",
                                "Where the initial parameters of a java-source proto track come "
                                "from: the track's own TrackState (java) or the truth of the "
                                "matched particle, smeared like the truth source (TruthSmeared)")
      .value("TruthSmeared", JavaSeedParameters::TruthSmeared)
      .value("Java", JavaSeedParameters::Java);
  py::enum_<BeamSpotMismatch>(m, "BeamSpotMismatch",
                              "What HpsProtoTrackCreator does when two AtPerigee reference points "
                              "disagree")
      .value("Warn", BeamSpotMismatch::Warn)
      .value("Abort", BeamSpotMismatch::Abort);

  // The proto-track + initial-parameter step of the refit chain.
  {
    auto [alg, c] =
        declareAlgorithm<HpsProtoTrackCreator, ActsExamples::IAlgorithm>(m, "HpsProtoTrackCreator");
    ACTS_PYTHON_STRUCT(c, source, geometry, beamSpotFromFile, beamSpot, beamSpotTolerance,
                       beamSpotMismatch, inputParticles, inputParticleMeasurementsMap,
                       inputMeasurements, inputJavaTracks, inputClusterToMeasurement,
                       outputProtoTracks, outputInitialParameters, outputProtoOrigin, minHits,
                       sigmaD0, sigmaZ0, sigmaPhi, sigmaTheta, sigmaRelP, covInflation,
                       sigmaTime, randomSeed, field, initialParameters, javaCovInflation,
                       expectedProtoTracks, expectedSharedMeasurements, expectedSeedFailures);
    alg.def_property_readonly("nEvents", &HpsProtoTrackCreator::nEvents)
        .def_property_readonly("nProtoTracks", &HpsProtoTrackCreator::nProtoTracks)
        .def_property_readonly("nInitialParameters", &HpsProtoTrackCreator::nInitialParameters)
        .def_property_readonly("nEventsWithProto", &HpsProtoTrackCreator::nEventsWithProto)
        .def_property_readonly("nSharedMeasurements", &HpsProtoTrackCreator::nSharedMeasurements)
        .def_property_readonly("nBelowMinHits", &HpsProtoTrackCreator::nBelowMinHits)
        .def_property_readonly("nSeedFailures", &HpsProtoTrackCreator::nSeedFailures)
        .def_property_readonly("nBeamSpotMismatches", &HpsProtoTrackCreator::nBeamSpotMismatches)
        .def_property_readonly("nUnmappedHits", &HpsProtoTrackCreator::nUnmappedHits)
        .def_property_readonly("nUnmappedClusters", &HpsProtoTrackCreator::nUnmappedClusters)
        .def_property_readonly("nMissingPerigee", &HpsProtoTrackCreator::nMissingPerigee)
        .def_property_readonly("nWithoutBLocal", &HpsProtoTrackCreator::nWithoutBLocal)
        .def_property_readonly("nPivotMismatches", &HpsProtoTrackCreator::nPivotMismatches)
        .def_property_readonly("nDuplicateMeasurements",
                               &HpsProtoTrackCreator::nDuplicateMeasurements)
        .def_property_readonly("nJavaSeeds", &HpsProtoTrackCreator::nJavaSeeds)
        .def_property_readonly("nTruthSeeds", &HpsProtoTrackCreator::nTruthSeeds)
        .def_property_readonly("beamSpotFound", &HpsProtoTrackCreator::beamSpotFound)
        .def_property_readonly("beamSpot", &HpsProtoTrackCreator::beamSpot);
  }

  // The printed truth/Java validation of the refit chain.
  {
    auto [alg, c] =
        declareAlgorithm<HpsRefitCheckAlgorithm, ActsExamples::IAlgorithm>(m, "HpsRefitCheckAlgorithm");
    ACTS_PYTHON_STRUCT(c, inputTracks, inputProtoTracks, inputProtoOrigin, inputParticles,
                       inputMeasurementParticlesMap, inputJavaTracks, beamSpot, field,
                       expectedFittedTracks, expectedFitFailures, expectedUnmatchedTracks);
    alg.def_property_readonly("nEvents", &HpsRefitCheckAlgorithm::nEvents)
        .def_property_readonly("nProtoTracks", &HpsRefitCheckAlgorithm::nProtoTracks)
        .def_property_readonly("nFittedTracks", &HpsRefitCheckAlgorithm::nFittedTracks)
        .def_property_readonly("nFitFailures", &HpsRefitCheckAlgorithm::nFitFailures)
        .def_property_readonly("nUnmatchedTracks", &HpsRefitCheckAlgorithm::nUnmatchedTracks)
        .def_property_readonly("nJavaCompared", &HpsRefitCheckAlgorithm::nJavaCompared)
        .def_property_readonly("nJavaWithoutPerigee", &HpsRefitCheckAlgorithm::nJavaWithoutPerigee);
  }

  // The file-level Kalman beam spot lookup: the chain needs the beam spot before the run starts
  // (the fitter's referenceSurface), while the creator asserts constancy during the run.
  m.def(
      "readKalmanBeamSpot",
      [](const std::string& input, const std::string& tracks, std::size_t maxEvents,
         double tolerance) { return readKalmanBeamSpot(input, tracks, maxEvents, tolerance); },
      "input"_a, "tracks"_a = "KalmanFullTracks", "maxEvents"_a = std::size_t(0),
      "tolerance"_a = 1e-6,
      "The Kalman beam spot of an hps-java recon file: the AtPerigee TrackState reference point "
      "(tracking frame, mm). Throws when the points disagree; found=false when there is none.");
  {
    py::class_<KalmanBeamSpot>(m, "KalmanBeamSpot")
        .def_readonly("position", &KalmanBeamSpot::position)
        .def_readonly("found", &KalmanBeamSpot::found)
        .def_readonly("nTracks", &KalmanBeamSpot::nTracks)
        .def_readonly("nEvents", &KalmanBeamSpot::nEvents);
  }

#ifdef HPSACTS_HAVE_ROOT
  // The standing monitoring of the refit chain (plan section 3b, Component 6): per-track and
  // per-hit ROOT trees plus a fixed-key JSON summary. Needs ROOT (CMake found it, or this block
  // would not be compiled); HpsRefitCheckAlgorithm stays the printed CTest validation.
  {
    auto [alg, c] = declareAlgorithm<HpsFitComparisonWriter, ActsExamples::IAlgorithm>(
        m, "HpsFitComparisonWriter");
    ACTS_PYTHON_STRUCT(c, filePath, summaryPath, geometry, beamSpot, field,
                       javaStatePlaneTolerance, inputTracks, inputProtoTracks, inputProtoOrigin,
                       inputParticles, inputMeasurementParticlesMap, inputJavaTracks,
                       inputClusters, inputClusterTruth, inputClusterToMeasurement, inputSimHits,
                       inputEventInfo);
    alg.def_property_readonly("nEvents", &HpsFitComparisonWriter::nEvents)
        .def_property_readonly("nFittedTracks", &HpsFitComparisonWriter::nFittedTracks)
        .def_property_readonly("nJavaCompared", &HpsFitComparisonWriter::nJavaCompared)
        .def_property_readonly("nHits", &HpsFitComparisonWriter::nHits)
        .def_property_readonly("nHitsMismatchJava", &HpsFitComparisonWriter::nHitsMismatchJava)
        .def_property_readonly("summaryPath", &HpsFitComparisonWriter::summaryPath);
  }
#endif
}

}  // namespace hpsacts::python
