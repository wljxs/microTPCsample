#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)
cd "$PROJECT_DIR"
MODE=${1:---analysis-only}
CONFIG=${2:?Usage: $0 [--analysis-only|--draw-only] <config.json>}
case "$MODE" in
    --analysis-only|--draw-only) ;;
    *) echo "Usage: $0 [--analysis-only|--draw-only] [config]" >&2; exit 1 ;;
esac
RAW_OUTPUT=$(awk -F'"' '/"outputFile"[[:space:]]*:/ {print $4; exit}' "$CONFIG")
if [[ -z "$RAW_OUTPUT" ]]; then
    echo "Cannot parse outputFile from config: $CONFIG" >&2
    exit 1
fi
RESULT_FILE=$(realpath -m "$RAW_OUTPUT")
RESULT_DIR=$(dirname -- "$RESULT_FILE")
mkdir -p "$RESULT_DIR/logs"
if [[ "$MODE" == --analysis-only ]]; then
    cmake -S analysis/sim/beamlib -B analysis/sim/beamlib/build -DCMAKE_BUILD_TYPE=Release
    cmake --build analysis/sim/beamlib/build --target BeamAnalysisLib -j2
    root -l -b -q "analysis/sim/macro/microtpc/track/track_analysis.C(\"$CONFIG\")" \
        > "$RESULT_DIR/logs/analysis.log" 2>&1
    test -s "$RESULT_FILE"
else
    root -l -b -q "analysis/sim/macro/microtpc/track/track_draw.C(\"$RESULT_FILE\")" \
        > "$RESULT_DIR/logs/draw.log" 2>&1
    test -s "${RESULT_FILE%.root}_draw.root"
fi
echo "Completed: $RESULT_DIR"
