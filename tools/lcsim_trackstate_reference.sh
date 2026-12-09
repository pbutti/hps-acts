#!/bin/bash
# Dump every Track/TrackState of an slcio file as lcsim reads it (reference for the C++ LCIO reader test).
# Usage: lcsim_trackstate_reference.sh <file.slcio> <detector> <run> <nEvents> <out.txt> [workdir]
# Needs java and the hps-java distribution jar (HPSACTS_HPS_JAR or ../hps-java/distribution/target).
# Exit code 77 (CTest skip) if java, the jar or the input file are missing.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ $# -ge 5 ] || { echo "usage: $0 <file.slcio> <detector> <run> <nEvents> <out.txt> [workdir]" >&2; exit 2; }
IN="$1"; DET="$2"; RUN="$3"; NEV="$4"; OUT="$5"; WORK="${6:-$(dirname "$OUT")/lcsim_reference_classes}"

rm -f "$OUT"   # never leave a stale reference behind
JAR="${HPSACTS_HPS_JAR:-$(ls "$HERE"/../../hps-java/distribution/target/hps-distribution-*-bin.jar 2>/dev/null | head -1 || true)}"
command -v javac >/dev/null || { echo "HPSACTS_SKIP: javac not found"; exit 77; }
[ -n "$JAR" ] && [ -f "$JAR" ] || { echo "HPSACTS_SKIP: hps-java distribution jar not found"; exit 77; }
[ -f "$IN" ] || { echo "HPSACTS_SKIP: input $IN not found"; exit 77; }
# lcsim detector/field-map cache: keep it off the 1.2 GB home quota
CACHE="${HPSACTS_LCSIM_CACHE:-$HERE/../../tools/lcsim-cache}"

mkdir -p "$WORK"
javac -nowarn -cp "$JAR" -d "$WORK" "$HERE/lcsim_reference/LcsimTrackStateDumpDriver.java"
java -Xmx2g -Dorg.lcsim.cacheDir="$CACHE" -cp "$JAR:$WORK" org.hps.job.JobManager -b \
     -d "$DET" -R "$RUN" -i "$IN" -n "$NEV" -DoutputFile="$OUT" \
     "$HERE/lcsim_reference/TrackStateDump.lcsim"
[ -s "$OUT" ] || { echo "no output written to $OUT" >&2; exit 1; }
