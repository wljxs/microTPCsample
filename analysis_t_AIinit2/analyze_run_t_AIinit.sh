#!/usr/bin/env bash
# 参数为 334 或 338，默认 338。可指定单步子命令：tracker|delay|nnls|align|plot|map。
set -euo pipefail

usage() {
    echo "用法：bash $0 [334|338] [tracker|delay|nnls|align|plot|map]（map 目前只在 338）" >&2
}

run="${1:-338}"
if [[ $# -gt 2 || ( "$run" != 334 && "$run" != 338 ) ]]; then
    usage
    exit 1
fi

result="${run}t"
script_args=()
case "${2:-}" in
    "") ;;
    tracker|"${run}t_tracker")
        result="study/${result}_tracker"
        script_args=(TrackAnalysis)
        ;;
    delay)
        script_args=(DeconvDelayScript_AIinit)
        ;;
    nnls)
        script_args=(DeconvNNLSScript_AIinit)
        ;;
    align)
        script_args=(DeconvAlignScript_AIinit)
        ;;
    plot)
        script_args=(DeconvPlotScript_AIinit)
        ;;
    map)
        if [[ "$run" != 338 ]]; then
            usage
            exit 1
        fi
        script_args=(TrackGuidedMAPNNLS_AIinit)
        ;;
    *)
        usage
        exit 1
        ;;
esac

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cmake -S "$SCRIPT_DIR" -B "$SCRIPT_DIR/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$SCRIPT_DIR/build" --target BeamAnalysis -j2
cd "$SCRIPT_DIR/build"
exec ./BeamAnalysis "$result" "../config/config${run}_t.json" "${script_args[@]}"
