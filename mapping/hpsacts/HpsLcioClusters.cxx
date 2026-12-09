#include "hpsacts/HpsLcioClusters.h"

#include "hpsacts/HpsCellId.h"

#include <EVENT/Track.h>
#include <EVENT/TrackerHit.h>
#include <EVENT/TrackerRawData.h>

#include <format>
#include <stdexcept>
#include <unordered_map>

namespace hpsacts {

Acts::SquareMatrix3 covFromLcioLowerTriangle(const EVENT::FloatVec& v) {
  if (v.size() != 6) throw std::invalid_argument(std::format("LCIO covariance has {} elements, need 6", v.size()));
  Acts::SquareMatrix3 c;
  c(0, 0) = v[0];
  c(1, 0) = c(0, 1) = v[1];
  c(1, 1) = v[2];
  c(2, 0) = c(0, 2) = v[3];
  c(2, 1) = c(1, 2) = v[4];
  c(2, 2) = v[5];
  return c;
}

namespace {
std::uint64_t firstRawCellId(const EVENT::TrackerHit& hit) {
  const auto& raw = hit.getRawHits();
  if (raw.empty() || raw[0] == nullptr) return 0;
  if (auto* r = dynamic_cast<const EVENT::TrackerRawData*>(raw[0])) {
    return cellIdFromLcio(r->getCellID0(), r->getCellID1());
  }
  if (auto* h = dynamic_cast<const EVENT::TrackerHit*>(raw[0])) {
    return cellIdFromLcio(h->getCellID0(), h->getCellID1());
  }
  return 0;
}
}  // namespace

std::vector<StripCluster> readStripClusters(const EVENT::LCCollection& col) {
  std::vector<StripCluster> out;
  const int n = col.getNumberOfElements();
  out.reserve(n);
  for (int i = 0; i < n; ++i) {
    auto* hit = dynamic_cast<const EVENT::TrackerHit*>(col.getElementAt(i));
    if (hit == nullptr) throw std::runtime_error(std::format("element {} of the cluster collection is not a TrackerHit", i));
    StripCluster c;
    const std::uint64_t own = cellIdFromLcio(hit->getCellID0(), hit->getCellID1());
    c.cellId = own != 0 ? own : firstRawCellId(*hit);
    const double* p = hit->getPosition();
    c.globalPos = Acts::Vector3(p[0], p[1], p[2]);
    c.globalCov = covFromLcioLowerTriangle(hit->getCovMatrix());
    c.time = hit->getTime();
    c.nStrips = static_cast<int>(hit->getRawHits().size());
    c.index = static_cast<std::size_t>(i);
    out.push_back(c);
  }
  return out;
}

std::vector<std::vector<int>> trackClusterIndices(const EVENT::LCCollection& tracks,
                                                  const EVENT::LCCollection& clusters) {
  std::unordered_map<const EVENT::LCObject*, int> index;
  for (int i = 0; i < clusters.getNumberOfElements(); ++i) index.emplace(clusters.getElementAt(i), i);
  std::vector<std::vector<int>> out;
  for (int t = 0; t < tracks.getNumberOfElements(); ++t) {
    auto* trk = dynamic_cast<const EVENT::Track*>(tracks.getElementAt(t));
    if (trk == nullptr) throw std::runtime_error(std::format("element {} of the track collection is not a Track", t));
    std::vector<int> idx;
    for (const EVENT::TrackerHit* h : trk->getTrackerHits()) {
      auto it = index.find(h);
      idx.push_back(it == index.end() ? -1 : it->second);
    }
    out.push_back(std::move(idx));
  }
  return out;
}

}  // namespace hpsacts
