#!/bin/sh
# AddressSanitizer acceptance for the phase-change work.
#
#   sh tools/asan-phase.sh [build-dir]
#
# Configures (when needed) and builds a separate ASan/Debug tree, then runs:
#   * the `phase` in-process suite under ASan (phase entry/exit, checkpoint
#     recovery, same-temperature/different-history);
#   * every `phase` CTest, including the CLI pause/resume byte-equivalence;
#   * explicit ASan CLI runs of the synthetic heat/cool case (crossing into
#     and out of the phase zone) and the layered handoff recovery.
set -eu

root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build=${1:-"$root/build-asan"}
app="$build/thermal-handoff"
suite="$build/thermal-tests"
scene_dir="$root/fixtures"

cmake -S "$root" -B "$build" -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build "$build" --parallel "$(nproc 2>/dev/null || echo 4)"

export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=1:halt_on_error=1:abort_on_error=0}"
export UBSAN_OPTIONS="${UBSAN_OPTIONS:-halt_on_error=1:print_stacktrace=1}"

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

echo "== ASan: phase unit suite (phase-zone entry/exit + recovery) =="
"$suite" phase

echo "== ASan: phase CTest entries =="
ctest --test-dir "$build" -R 'phase' --output-on-failure

echo "== ASan CLI: uniform heating and re-cooling crosses the phase zone twice =="
"$app" run "$scene_dir/phase-uniform.therm" "$work/uniform.report"
"$app" verify "$scene_dir/phase-uniform.therm" "$work/uniform.report"

echo "== ASan CLI: equal-temperature pair handoffs and continuation =="
for p in a b; do
    "$app" pause "$scene_dir/phase-pair-$p.therm" 1 "$work/pair-$p.ckpt"
    "$app" phase "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.ckpt" \
        > "$work/pair-$p.phase.txt"
    "$app" resume "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.ckpt" "$work/pair-$p.report"
    "$app" verify "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.report"
done

echo "== ASan CLI: layered buffer handoff recovery =="
"$app" run "$scene_dir/phase.therm" "$work/layered.full.report"
"$app" pause "$scene_dir/phase.therm" 1 "$work/layered.ckpt"
"$app" phase "$scene_dir/phase.therm" "$work/layered.ckpt"
"$app" resume "$scene_dir/phase.therm" "$work/layered.ckpt" "$work/layered.resumed.report"
cmp "$work/layered.full.report" "$work/layered.resumed.report"
"$app" verify "$scene_dir/phase.therm" "$work/layered.resumed.report"

echo "ASAN_PHASE_OK"
