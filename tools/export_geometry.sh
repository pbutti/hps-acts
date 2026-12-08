#!/bin/bash
# Export SVT geometry/field/local hits from hps-java for a given detector and run.
# Usage: export_geometry.sh DETECTOR RUN input.slcio [nHitEvents=200] [outdir=data/geometry]
set -e
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DET=$1; RUN=$2; IN=$3; NHIT=${4:-200}; OUT=${5:-$HERE/data/geometry}
JAR=$(ls "$HERE"/../hps-java/distribution/target/hps-distribution-*-bin.jar | head -1)
CACHE="$HERE/../tools/lcsim-cache"   # keep lcsim downloads (field maps) off the 1.2 GB home quota
mkdir -p "$OUT" "$CACHE"
java -Xmx4g -Dorg.lcsim.cacheDir="$CACHE" -jar "$JAR" -b \
  -d "$DET" -R "$RUN" -i "$IN" -n "$NHIT" \
  -DoutputBase="$OUT/$DET" -DnHitEvents="$NHIT" \
  -r /org/hps/steering/acts/SvtGeometryExport.lcsim
