#!/usr/bin/env bash
# 参数：run [step] [config_path]
# 默认 run=338，step 可选：tracker|delay|nnls|align|track|plot|pathseg|map（留空则按配置顺序执行启用脚本）
set -euo pipefail

usage() {
    echo "用法：bash $0 [run_id，默认338] [tracker|delay|nnls|align|track|plot|pathseg|map] [配置文件路径，可选]" >&2
}

run="${1:-338}"
step="${2:-}"
custom_cfg="${3:-}"
if [[ $# -gt 3 ]]; then
    usage
    exit 1
fi

result="${run}t"
script_args=()
case "$step" in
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
    track)
        script_args=(DeconvTrackScript_AIinit)
        ;;
    plot)
        script_args=(DeconvPlotScript_AIinit)
        ;;
    pathseg)
        script_args=(PathSegmentNNLS_AIinit)
        ;;
    map)
        script_args=(TrackGuidedMAPNNLS_AIinit)
        ;;
    *)
        usage
        exit 1
        ;;
esac

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ -n "$custom_cfg" ]]; then
    cfg_path="$custom_cfg"
elif [[ -f "$SCRIPT_DIR/config/config${run}_t.json" ]]; then
    cfg_path="../config/config${run}_t.json"
elif [[ -f "$SCRIPT_DIR/config/M0/500/config${run}_t.json" ]]; then
    cfg_path="../config/M0/500/config${run}_t.json"
elif [[ -f "$SCRIPT_DIR/config/M0/250/config${run}_t.json" ]]; then
    cfg_path="../config/M0/250/config${run}_t.json"
else
    echo "找不到 run=${run} 对应的默认配置文件，请作为第 3 参数显式传入。" >&2
    exit 1
fi

cmake -S "$SCRIPT_DIR" -B "$SCRIPT_DIR/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$SCRIPT_DIR/build" --target BeamAnalysis -j2
cd "$SCRIPT_DIR/build"
exec ./BeamAnalysis "$result" "$cfg_path" "${script_args[@]}"
