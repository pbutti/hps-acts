#include "hpsacts/HpsBeamSpot.h"

#include "hpsacts/HpsTrackStateLocation.h"

#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <EVENT/Track.h>
#include <EVENT/TrackState.h>
#include <IOIMPL/LCFactory.h>

#include <algorithm>
#include <format>
#include <stdexcept>

namespace hpsacts {

namespace {
std::string xyz(const Acts::Vector3& v) {
  return std::format("({:.6g}, {:.6g}, {:.6g})", v.x(), v.y(), v.z());
}
}  // namespace

KalmanBeamSpot readKalmanBeamSpot(const std::string& input,
                                  const std::string& tracksCollection, std::size_t maxEvents,
                                  double tolerance) {
  KalmanBeamSpot result;
  auto reader(IOIMPL::LCFactory::getInstance()->createLCReader());
  try {
    reader->open(input.c_str());
  } catch (const std::exception& e) {
    throw std::runtime_error(std::format("readKalmanBeamSpot: cannot open {}: {}", input, e.what()));
  }
  std::string error;
  try {
    while (maxEvents == 0 || result.nEvents < maxEvents) {
      const EVENT::LCEvent* event = reader->readNextEvent();
      if (event == nullptr) {
        break;
      }
      result.nEvents += 1;
      // LCIO C++ has no LCEvent::hasCollection: look the name up first
      const auto* names = event->getCollectionNames();
      if (names == nullptr ||
          std::find(names->begin(), names->end(), tracksCollection) == names->end()) {
        continue;
      }
      auto* tracks = event->getCollection(tracksCollection);
      for (int i = 0; i < tracks->getNumberOfElements(); ++i) {
        const auto* track = dynamic_cast<const EVENT::Track*>(tracks->getElementAt(i));
        if (track == nullptr) {
          continue;
        }
        for (const EVENT::TrackState* state : track->getTrackStates()) {
          if (state->getLocation() != toLcio(TrackStateLocation::AtPerigee)) {
            continue;
          }
          // hps-java writes TrackState reference points in the tracking frame already
          // (KalmanInterface; no rotation here, unlike MCParticle vertices)
          const float* ref = state->getReferencePoint();  // LCIO stores floats
          const Acts::Vector3 point(ref[0], ref[1], ref[2]);
          if (!result.found) {
            result.position = point;
            result.found = true;
          } else if ((point - result.position).norm() > std::abs(tolerance)) {
            error = std::format("AtPerigee reference points disagree: {} vs {} mm (tracking frame)",
                                xyz(point), xyz(result.position));
          }
          result.nTracks += 1;
          if (!error.empty()) {
            break;
          }
        }
        if (!error.empty()) {
          break;
        }
      }
      if (!error.empty()) {
        break;
      }
    }
  } catch (const std::exception& e) {
    reader->close();
    throw std::runtime_error(std::format("readKalmanBeamSpot: reading {} failed: {}", input, e.what()));
  }
  reader->close();
  if (!error.empty()) {
    throw std::runtime_error(std::format("readKalmanBeamSpot: {}", error));
  }
  return result;
}

}  // namespace hpsacts
