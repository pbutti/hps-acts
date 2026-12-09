#pragma once
// LCIO -> StripCluster conversion for hps-java strip clusters
// (StripClusterer_SiTrackerHitStrip1D, LCIO type TrackerHit), and the track -> cluster index map.
#include "hpsacts/HpsMeasurementMapper.h"

#include <EVENT/LCCollection.h>
#include <LCIOSTLTypes.h>

#include <vector>

namespace hpsacts {

/// LCIO TrackerHit covariance -> symmetric 3x3. LCIO stores the lower triangle row by row:
/// (xx, yx, yy, zx, zy, zz) (EVENT/TrackerHit.h). Throws std::invalid_argument if size != 6.
Acts::SquareMatrix3 covFromLcioLowerTriangle(const EVENT::FloatVec& cov);

/// Clusters of a TrackerHit collection, in collection order (index = position in the collection).
/// cellId is taken from getRawHits()[0] (TrackerRawData, or TrackerHit); 0 if there is none.
std::vector<StripCluster> readStripClusters(const EVENT::LCCollection& clusters);

/// For each track of a Track collection, the positions of its getTrackerHits() in `clusters`
/// (by object identity); -1 for a hit that is not in `clusters`.
std::vector<std::vector<int>> trackClusterIndices(const EVENT::LCCollection& tracks,
                                                  const EVENT::LCCollection& clusters);

}  // namespace hpsacts
