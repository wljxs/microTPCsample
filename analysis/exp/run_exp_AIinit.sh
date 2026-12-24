#!/usr/bin/env bash
# 用法：bash analysis/exp/run_exp_AIinit.sh [run_id，默认338] [step] [config_path，可选] [result_subdir，可选]
# step 可选：tracker | delay | nnls | pathseg | align | track | plot | all（默认）
# 开关：USE_PATHSEG=1（默认，nnls 后接力 pathseg 精修）；USE_PATHSEG=0（跳过 pathseg，纯普通 NNLS）
set -euo pipefail

run="${1:-338}"
step="${2:-all}"
custom_cfg="${3:-}"
custom_result="${4:-}"
export USE_PATHSEG="${USE_PATHSEG:-1}"
case "$USE_PATHSEG" in
    1) method=pathseg ;;
    0) method=nnls ;;
    *) echo "USE_PATHSEG 仅支持 0 或 1" >&2; exit 1 ;;
esac
if [[ "$step" == pathseg && "$method" == nnls ]]; then
    echo "pathseg 单步需 USE_PATHSEG=1，请与上游步骤使用同一方法目录" >&2
    exit 1
fi

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ -n "$custom_cfg" ]]; then
    cfg_path="$custom_cfg"
elif [[ -f "$SCRIPT_DIR/config/M0/500/config${run}_t.json" ]]; then
    cfg_path="$SCRIPT_DIR/config/M0/500/config${run}_t.json"
elif [[ -f "$SCRIPT_DIR/config/M0/250/config${run}_t.json" ]]; then
    cfg_path="$SCRIPT_DIR/config/M0/250/config${run}_t.json"
else
    echo "找不到 run=${run} 对应的配置文件，请作为第 3 参数显式传入。" >&2
    exit 1
fi

# 单步和 all 使用同一目录。第四参数仍直接指定最终目录，不再追加方法名。
if [[ -n "$custom_result" ]]; then
    if [[ "$custom_result" = /* ]]; then
        out_dir="$custom_result"
    else
        out_dir="$SCRIPT_DIR/result/$custom_result"
    fi
else
    case "/$cfg_path" in
        */M0/*)       scheme=M0 ;;
        */M1/*)       scheme=M1 ;;
        */aiinit2/*)  scheme=aiinit2 ;;
        */fitpoint/*) scheme="fitpoint/$(basename "${cfg_path%.json}")" ;;
        *)            scheme="$(basename "${cfg_path%.json}")" ;;
    esac
    out_dir="$SCRIPT_DIR/result/${run}t/$scheme/$method"
fi

build_dir="${EXP_BUILD_DIR:-$SCRIPT_DIR/build}"
echo "[exp] $step $method config=$cfg_path output=$out_dir"
cmake -S "$SCRIPT_DIR" -B "$build_dir" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build_dir" -j4

run_one() {
    local bin="$1"
    "$build_dir/$bin" "$cfg_path" "$out_dir"
}

case "$step" in
    tracker) run_one exp_tracker ;;
    delay)   run_one exp_delay ;;
    nnls)    run_one exp_nnls ;;
    pathseg) run_one exp_path_seg ;;
    align)   run_one exp_align ;;
    track)   run_one exp_track ;;
    plot)    run_one exp_plot ;;
    all)
        run_one exp_tracker
        run_one exp_delay
        run_one exp_nnls
        if [[ "$USE_PATHSEG" == "1" ]]; then
            run_one exp_path_seg
        fi
        run_one exp_align
        run_one exp_track
        run_one exp_plot
        ;;
    *)
        echo "未知 step: $step（可选：tracker|delay|nnls|pathseg|align|track|plot|all）" >&2
        exit 1
        ;;
esac
