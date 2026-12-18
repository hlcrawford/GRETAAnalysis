#!/bin/sh
# Copy shared GRETAAnalysis changes into TrackBackToMe/GRETAAnalysis.
# Preserves TrackBackToMe-only files (see TRACKBACKTOME.md).
set -e
SRC="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
DST="${2:-$SRC/../TrackBackToMe/GRETAAnalysis}"

if [ ! -d "$DST" ]; then
  echo "Destination not found: $DST" >&2
  exit 1
fi

FILES="
include/GretaTrackingDebug.h
include/GretaTracking.h
include/GretaTracked.h
include/LinkDefGRETA.h
src/GretaTrackingDebug.cpp
src/GretaTracking.cpp
src/GretaTracked.cpp
tracking/track.cpp
tracking/greta_tracking_std.hpp
tracking/greta_readGreta.chat
scripts/trackGretaParallel.sh
src/trackGretaFromRoot.cpp
LoadGretaLibrary.C
plotTrackedWithFOM.C
printTrackGammaE.C
"

for f in $FILES; do
  if [ -f "$SRC/$f" ]; then
    mkdir -p "$DST/$(dirname "$f")"
    cp "$SRC/$f" "$DST/$f"
    echo "synced $f"
  fi
done

# SConstruct: merge TRACK_DEBUG/rpath from SRC if DST differs (manual merge still needed)
echo ""
echo "Manual merge may be required for:"
echo "  src/GRETA.cpp          (TrackBackToMe: crystal remap, ipmsg timing)"
echo "  src/readGretaMultiCrystal.cpp  (TrackBackToMe: EB_DIFF_TIME=210)"
echo "  src/SortingStructures.cpp"
echo "  SConstruct             (compare rpath / TRACK_DEBUG blocks)"
echo ""
echo "After sync: cd $DST && scons readGreta"
