#include "hpsacts/algorithms/HpsLcioReader.h"

#include <ActsExamples/Framework/WhiteBoard.hpp>

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/LCRelation.h>
#include <EVENT/MCParticle.h>
#include <EVENT/SimTrackerHit.h>
#include <EVENT/Track.h>
#include <EVENT/TrackState.h>
#include <EVENT/TrackerHit.h>
#include <EVENT/TrackerRawData.h>
#include <IMPL/TrackStateImpl.h>
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>
#include <LCIOSTLTypes.h>

#include "hpsacts/HpsFrame.h"
#include "hpsacts/HpsLcioClusters.h"

#include <algorithm>
#include <exception>
#include <format>
#include <unordered_map>

namespace hpsacts {

namespace {
/// LCIO C++ has no LCEvent::hasCollection: look the name up in getCollectionNames().
const EVENT::LCCollection* findCollection(const EVENT::LCEvent& event, const std::string& name) {
  const auto* names = event.getCollectionNames();
  if (names == nullptr ||
      std::find(names->begin(), names->end(), name) == names->end()) {
    return nullptr;
  }
  return event.getCollection(name);
}
}  // namespace

HpsLcioReader::HpsLcioReader(const Config& cfg, Acts::Logging::Level level)
    : m_cfg(cfg), m_logger(Acts::getDefaultLogger(name(), level)) {
  if (m_cfg.input.empty()) {
    throw std::invalid_argument("HpsLcioReader: no input file given");
  }
  // Counting pass (in the CONSTRUCTOR: the Sequencer queries availableEvents() before
  // initialize()). Record (run, event) of every event in file order: LCIO's own random-access
  // event map is unreliable on hps-java files (4731 vs 4816), so the pass is the only safe index.
  auto counter(IOIMPL::LCFactory::getInstance()->createLCReader());
  try {
    counter->open(m_cfg.input.c_str());
  } catch (const std::exception& e) {
    throw std::runtime_error(std::format("HpsLcioReader: cannot open {}: {}", m_cfg.input, e.what()));
  }
  while (const EVENT::LCEvent* event = counter->readNextEvent()) {
    m_eventNumbers.emplace_back(event->getRunNumber(), event->getEventNumber());
  }
  counter->close();
  if (m_cfg.expectedEvents > 0 && m_eventNumbers.size() != m_cfg.expectedEvents) {
    throw std::runtime_error(std::format("HpsLcioReader: expected {} events in {}, found {}",
                                         m_cfg.expectedEvents, m_cfg.input,
                                         m_eventNumbers.size()));
  }
  // Handle keys from the constructor (the stock pattern): the Sequencer checks the whiteboard
  // consistency of every element's handles when it is ADDED, before initialize() runs.
  m_particles.initialize(m_cfg.particlesOut);
  m_clusters.initialize(m_cfg.clustersOut);
  m_clusterTruth.initialize(m_cfg.clusterTruthOut);
  m_simHits.initialize(m_cfg.simHitsOut);
  m_javaTracks.initialize(m_cfg.javaTracksOut);
  m_eventInfo.initialize(m_cfg.eventInfoOut);
}

std::pair<std::size_t, std::size_t> HpsLcioReader::availableEvents() const {
  return {0, m_eventNumbers.size()};
}

ActsExamples::ProcessCode HpsLcioReader::initialize() {
  try {
    // Fresh reader for the sequential read pass.
    m_reader.reset(IOIMPL::LCFactory::getInstance()->createLCReader());
    m_reader->open(m_cfg.input.c_str());
    m_next = 0;
  } catch (const std::exception& e) {
    ACTS_ERROR("failed to open " << m_cfg.input << ": " << e.what());
    return ActsExamples::ProcessCode::ABORT;
  }
  ACTS_INFO("opened " << m_cfg.input << ": " << m_eventNumbers.size() << " events");
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsLcioReader::read(const ActsExamples::AlgorithmContext& ctx) {
  std::lock_guard<std::mutex> lock(m_readMutex);
  if (ctx.eventNumber != m_next) {
    ACTS_ERROR("out-of-order read: event " << ctx.eventNumber << ", expected " << m_next
                                           << " (the LCIO reader is sequential; run the Sequencer"
                                              " with 1 thread, allowOutOfOrder="
                                           << m_cfg.allowOutOfOrder << ")");
    return ActsExamples::ProcessCode::ABORT;
  }
  EVENT::LCEvent* event = nullptr;
  try {
    event = m_reader->readNextEvent();
  } catch (const std::exception& e) {
    ACTS_ERROR("LCIO read failed at event " << ctx.eventNumber << ": " << e.what());
    return ActsExamples::ProcessCode::ABORT;
  }
  if (event == nullptr) {
    ACTS_ERROR("unexpected end of file at event " << ctx.eventNumber);
    return ActsExamples::ProcessCode::ABORT;
  }
  const auto& [run, lcioEvent] = m_eventNumbers.at(m_next);
  if (event->getRunNumber() != run || event->getEventNumber() != lcioEvent) {
    ACTS_ERROR("file order changed under the reader: event " << ctx.eventNumber << " is ("
                                                             << event->getRunNumber() << ","
                                                             << event->getEventNumber()
                                                             << "), counted (" << run << ","
                                                             << lcioEvent << ")");
    return ActsExamples::ProcessCode::ABORT;
  }
  const ActsExamples::ProcessCode code = decode(ctx, *event);
  ++m_next;
  if (m_cfg.logEvery > 0 && ctx.eventNumber % m_cfg.logEvery == 0) {
    ACTS_INFO("event " << ctx.eventNumber << " (run " << run << ", LCIO event " << lcioEvent
                       << ")");
  }
  return code;
}

ActsExamples::ProcessCode HpsLcioReader::skip(std::size_t events) {
  std::lock_guard<std::mutex> lock(m_readMutex);
  for (std::size_t i = 0; i < events; ++i) {
    try {
      if (m_reader->readNextEvent() == nullptr) {
        ACTS_ERROR("skip: unexpected end of file after " << i << " of " << events << " events");
        return ActsExamples::ProcessCode::ABORT;
      }
      ++m_next;
    } catch (const std::exception& e) {
      ACTS_ERROR("skip failed: " << e.what());
      return ActsExamples::ProcessCode::ABORT;
    }
  }
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsLcioReader::finalize() {
  if (m_reader) {
    m_reader->close();
    m_reader.reset();
  }
  ACTS_INFO("read " << m_next << " of " << m_eventNumbers.size() << " events from " << m_cfg.input);
  return ActsExamples::ProcessCode::SUCCESS;
}

ActsExamples::ProcessCode HpsLcioReader::decode(const ActsExamples::AlgorithmContext& ctx,
                                                const EVENT::LCEvent& event) {
  try {
    // --- collections ---------------------------------------------------------
    auto* clustersCol = event.getCollection(m_cfg.clusters);
    auto* tracksCol = event.getCollection(m_cfg.tracks);
    auto* particlesCol = event.getCollection(m_cfg.mcParticles);
    // optional: truth relations. The SimTrackerHit positions are decoded independently of the
    // relations (HpsFitComparisonWriter's cluster-vs-simhit residuals): an event without
    // SVTTrueHitRelations still gets its sim hits (hps_sim_hits).
    const EVENT::LCCollection* trackToParticleCol = nullptr;
    const EVENT::LCCollection* rawToSimCol = nullptr;
    const EVENT::LCCollection* simHitsCol = nullptr;
    if ((trackToParticleCol = findCollection(event, m_cfg.trackToParticle)) == nullptr) {
      ACTS_WARNING("no '" << m_cfg.trackToParticle << "' collection: Java tracks carry no match");
    }
    simHitsCol = findCollection(event, m_cfg.simHits);
    if (simHitsCol == nullptr) {
      ACTS_WARNING("no '" << m_cfg.simHits << "' collection: no sim-hit positions on the whiteboard");
    }
    if (simHitsCol == nullptr || (rawToSimCol = findCollection(event, m_cfg.rawToSim)) == nullptr) {
      rawToSimCol = nullptr;
      ACTS_WARNING("no '" << m_cfg.rawToSim << "' or '" << m_cfg.simHits
                          << "' collection: clusters carry no truth");
    }

    // --- sim hits (detector frame, as stored; one entry per SimTrackerHit, collection order) ---
    SimHitContainer simHits;
    if (simHitsCol != nullptr) {
      simHits.reserve(simHitsCol->getNumberOfElements());
      for (int i = 0; i < simHitsCol->getNumberOfElements(); ++i) {
        auto* sim = dynamic_cast<const EVENT::SimTrackerHit*>(simHitsCol->getElementAt(i));
        if (sim == nullptr) {
          // keep the collection indexing: ClusterTruth::simHits counts positions, not entries
          ACTS_WARNING("SimTrackerHit " << i << " of '" << m_cfg.simHits
                                        << "' is not a SimTrackerHit: zeroed");
        }
        const double* p = sim != nullptr ? sim->getPosition() : nullptr;
        SimHitInfo info;
        if (p != nullptr) {
          info.position = Acts::Vector3(p[0], p[1], p[2]);
          info.time = sim->getTime();
        }
        simHits.push_back(info);
      }
    }

    // --- particles (tracking frame) ------------------------------------------
    const Acts::RotationMatrix3 r = detToTracking();
    std::unordered_map<const EVENT::LCObject*, int> particleIndex;
    particleIndex.reserve(particlesCol->getNumberOfElements());
    ActsExamples::SimParticleContainer particles;
    for (int i = 0; i < particlesCol->getNumberOfElements(); ++i) {
      auto* mcp = dynamic_cast<const EVENT::MCParticle*>(particlesCol->getElementAt(i));
      if (mcp == nullptr) {
        throw std::runtime_error(
            std::format("MCParticle {} is not an MCParticle", i));
      }
      particleIndex.emplace(mcp, i);
      const auto pdg = static_cast<Acts::PdgParticle>(mcp->getPDG());
      ActsExamples::SimParticle particle(ActsExamples::SimBarcode().withParticle(
                                              static_cast<std::uint64_t>(i) + 1),
                                          pdg, mcp->getCharge(), mcp->getMass());
      const double* v = mcp->getVertex();
      const Acts::Vector3 vTrk = r * Acts::Vector3(v[0], v[1], v[2]);
      const double* p = mcp->getMomentum();
      const Acts::Vector3 pTrk = r * Acts::Vector3(p[0], p[1], p[2]);
      particle.initialState().setPosition4(vTrk.x(), vTrk.y(), vTrk.z(), mcp->getTime());
      particle.initialState().setDirection(pTrk.normalized());
      particle.initialState().setAbsoluteMomentum(pTrk.norm());
      particles.insert(particle);
    }

    // --- clusters (detector frame, as stored) ---------------------------------
    ClusterContainer clusters = readStripClusters(*clustersCol);

    // --- cluster truth --------------------------------------------------------
    ClusterTruthContainer truth(clusters.size());
    if (rawToSimCol != nullptr) {
      // raw hit -> SimTrackerHit indices (hps-java SVTTrueHitRelations: from raw, to sim)
      std::unordered_map<const EVENT::LCObject*, std::vector<std::uint32_t>> rawToSim;
      for (int i = 0; i < rawToSimCol->getNumberOfElements(); ++i) {
        auto* rel = dynamic_cast<const EVENT::LCRelation*>(rawToSimCol->getElementAt(i));
        if (rel == nullptr || rel->getFrom() == nullptr || rel->getTo() == nullptr) {
          continue;
        }
        auto* sim = dynamic_cast<const EVENT::SimTrackerHit*>(rel->getTo());
        if (sim == nullptr) {
          continue;
        }
        // index of the SimTrackerHit in its collection
        int simIndex = -1;
        for (int j = 0; j < simHitsCol->getNumberOfElements(); ++j) {
          if (simHitsCol->getElementAt(j) == sim) {
            simIndex = j;
            break;
          }
        }
        if (simIndex < 0) {
          ACTS_WARNING("SimTrackerHit of a truth relation is not in '" << m_cfg.simHits << "'");
          continue;
        }
        rawToSim[rel->getFrom()].push_back(static_cast<std::uint32_t>(simIndex));
      }
      for (int i = 0; i < clustersCol->getNumberOfElements(); ++i) {
        auto* hit = dynamic_cast<const EVENT::TrackerHit*>(clustersCol->getElementAt(i));
        if (hit == nullptr) {
          continue;
        }
        ClusterTruth& t = truth.at(i);
        for (const EVENT::LCObject* raw : hit->getRawHits()) {
          auto it = rawToSim.find(raw);
          if (it == rawToSim.end()) {
            continue;
          }
          for (std::uint32_t simIndex : it->second) {
            auto* sim = dynamic_cast<const EVENT::SimTrackerHit*>(simHitsCol->getElementAt(simIndex));
            if (sim == nullptr || sim->getMCParticle() == nullptr) {
              continue;
            }
            auto pit = particleIndex.find(sim->getMCParticle());
            if (pit == particleIndex.end()) {
              continue;
            }
            t.simHits.push_back(simIndex);
            t.particles.push_back(static_cast<std::uint32_t>(pit->second));
          }
        }
        std::sort(t.simHits.begin(), t.simHits.end());
        t.simHits.erase(std::unique(t.simHits.begin(), t.simHits.end()), t.simHits.end());
        std::sort(t.particles.begin(), t.particles.end());
        t.particles.erase(std::unique(t.particles.begin(), t.particles.end()), t.particles.end());
      }
    }

    // --- Java tracks ----------------------------------------------------------
    std::vector<std::vector<int>> clusterIndices = trackClusterIndices(*tracksCol, *clustersCol);
    // track -> MCParticle
    std::unordered_map<const EVENT::LCObject*, int> trackToParticle;
    if (trackToParticleCol != nullptr) {
      for (int i = 0; i < trackToParticleCol->getNumberOfElements(); ++i) {
        auto* rel = dynamic_cast<const EVENT::LCRelation*>(trackToParticleCol->getElementAt(i));
        if (rel == nullptr || rel->getFrom() == nullptr || rel->getTo() == nullptr) {
          continue;
        }
        auto pit = particleIndex.find(rel->getTo());
        if (pit == particleIndex.end()) {
          continue;
        }
        trackToParticle[rel->getFrom()] = pit->second;
      }
    }
    JavaTrackContainer javaTracks;
    javaTracks.reserve(tracksCol->getNumberOfElements());
    for (int t = 0; t < tracksCol->getNumberOfElements(); ++t) {
      auto* trk = dynamic_cast<const EVENT::Track*>(tracksCol->getElementAt(t));
      if (trk == nullptr) {
        throw std::runtime_error(std::format("track {} is not a Track", t));
      }
      JavaTrack jt;
      jt.clusterIndices = std::move(clusterIndices.at(t));
      jt.chi2 = trk->getChi2();
      jt.ndf = trk->getNdf();
      auto it = trackToParticle.find(trk);
      jt.matchedParticle = it == trackToParticle.end() ? -1 : it->second;
      for (const EVENT::TrackState* ts : trk->getTrackStates()) {
        JavaTrackState js;
        js.location = ts->getLocation();
        js.params = {ts->getD0(), ts->getPhi(), ts->getOmega(), ts->getZ0(), ts->getTanLambda()};
        const auto& cov = ts->getCovMatrix();
        if (cov.size() != 15) {
          throw std::runtime_error(
              std::format("track {} has a TrackState with {} covariance elements", t, cov.size()));
        }
        std::copy(cov.begin(), cov.end(), js.cov.begin());
        const float* ref = ts->getReferencePoint();
        js.referencePoint = {ref[0], ref[1], ref[2]};
        // bLocal needs the patched LCIO (lcsim 4.5 writes an extra float per TrackState)
        if (const auto* impl = dynamic_cast<const IMPL::TrackStateImpl*>(ts)) {
          js.bLocal = impl->getBLocal();
        }
        jt.states.push_back(std::move(js));
      }
      javaTracks.push_back(std::move(jt));
    }

    // --- event info -----------------------------------------------------------
    HpsEventInfo info;
    info.runNumber = event.getRunNumber();
    info.eventNumber = event.getEventNumber();
    info.detectorName = event.getDetectorName();

    // --- whiteboard ------------------------------------------------------------
    m_particles(ctx, std::move(particles));
    m_clusters(ctx, std::move(clusters));
    m_clusterTruth(ctx, std::move(truth));
    m_simHits(ctx, std::move(simHits));
    m_javaTracks(ctx, std::move(javaTracks));
    m_eventInfo(ctx, std::move(info));
  } catch (const std::exception& e) {
    ACTS_ERROR("decoding failed: " << e.what());
    return ActsExamples::ProcessCode::ABORT;
  }
  return ActsExamples::ProcessCode::SUCCESS;
}

}  // namespace hpsacts
