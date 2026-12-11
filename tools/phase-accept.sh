#!/bin/sh
# Phase-change acceptance for the thermal handoff project.
#
#   sh tools/phase-accept.sh [build-dir]
#
# Uses the ordinary (non-ASan) build.  It verifies:
#   1. the in-process phase suite (analytic energy, checkpoint recovery,
#      same-temperature/different-history distinction);
#   2. an independent Python re-derivation of the synthetic heating/cooling
#      cases with the energy-balance relative error <= 1e-6;
#   3. CLI pause/resume byte-equivalence for the layered buffer case and for
#      the equal-temperature pair, plus the `phase` handoff review output.
set -eu

root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build=${1:-"$root/build"}
app="$build/thermal-handoff"
suite="$build/thermal-tests"
scene_dir="$root/fixtures"
checker="$root/tools/check_phase_energy.py"

if [ ! -x "$app" ] || [ ! -x "$suite" ]; then
    echo "phase-accept: missing binaries in $build; configure and build first" >&2
    exit 2
fi

if [ -x /usr/bin/python3 ]; then
    PY=/usr/bin/python3
else
    PY=python3
fi

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

echo "== phase unit suite =="
"$suite" phase

run_checker() {
    scene=$1
    report=$2
    "$PY" -I "$checker" --scenario "$scene_dir/$scene.therm" --report "$report" \
        | grep -E '\[gate\]|PHASE_CHECK_(OK|FAIL)|FAIL'
}

echo "== independent energy check: uniform heating + re-cooling =="
"$app" run "$scene_dir/phase-uniform.therm" "$work/uniform.report"
run_checker phase-uniform "$work/uniform.report" | tee "$work/uniform.check"
grep -q 'PHASE_CHECK_OK' "$work/uniform.check"
if awk '/total energy relative residual/{v=$7; exit !(v+0 <= 1e-6)}' "$work/uniform.check"; then
    echo "uniform energy gate <= 1e-6: OK"
else
    echo "uniform energy gate failed" >&2
    exit 1
fi
"$app" verify "$scene_dir/phase-uniform.therm" "$work/uniform.report"

echo "== equal-temperature / different-history pair =="
for p in a b; do
    "$app" run "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.full.report"
    run_checker "phase-pair-$p" "$work/pair-$p.full.report" | tee "$work/pair-$p.check"
    grep -q 'PHASE_CHECK_OK' "$work/pair-$p.check"
    "$app" pause "$scene_dir/phase-pair-$p.therm" 1 "$work/pair-$p.ckpt"
    "$app" phase "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.ckpt" \
        > "$work/pair-$p.phase.txt"
    cat "$work/pair-$p.phase.txt"
    "$app" resume "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.ckpt" "$work/pair-$p.resumed.report"
    cmp "$work/pair-$p.full.report" "$work/pair-$p.resumed.report"
    "$app" verify "$scene_dir/phase-pair-$p.therm" "$work/pair-$p.resumed.report"
done

ta=$(awk '/^probe center /{print $3}' "$work/pair-a.phase.txt")
tb=$(awk '/^probe center /{print $3}' "$work/pair-b.phase.txt")
ra=$(awk '/^phase buffer /{print $5}' "$work/pair-a.phase.txt")
rb=$(awk '/^phase buffer /{print $5}' "$work/pair-b.phase.txt")
echo "handoff probe temperatures: A=$ta B=$tb ; residual latent: A=$ra B=$rb"
[ "$ta" = "20" ] && [ "$tb" = "20" ] || { echo "pair probes must both read Tm=20" >&2; exit 1; }
awk -v r="$ra" 'BEGIN{exit !(r+0 > 19199 && r+0 < 19201)}' \
    || { echo "specimen A residual latent must be ~19200" >&2; exit 1; }
awk -v r="$rb" 'BEGIN{exit !(r+0 > 57599 && r+0 < 57601)}' \
    || { echo "specimen B residual latent must be ~57600" >&2; exit 1; }
awk -v a="$ra" -v b="$rb" 'BEGIN{exit !(b > 2.5*a)}' \
    || { echo "same-temperature handoffs must carry different phase state" >&2; exit 1; }

echo "== layered buffer handoff recovery (pause at stage 1) =="
"$app" run "$scene_dir/phase.therm" "$work/layered.full.report"
"$app" pause "$scene_dir/phase.therm" 1 "$work/layered.ckpt"
"$app" phase "$scene_dir/phase.therm" "$work/layered.ckpt" > "$work/layered.phase.txt"
cat "$work/layered.phase.txt"
grep -q '^probe rim 16' "$work/layered.phase.txt"
awk '/^phase buffer /{exit !($5+0 > 1 && $5+0 < $4+0)}' "$work/layered.phase.txt"
"$app" resume "$scene_dir/phase.therm" "$work/layered.ckpt" "$work/layered.resumed.report"
cmp "$work/layered.full.report" "$work/layered.resumed.report"
"$app" verify "$scene_dir/phase.therm" "$work/layered.resumed.report"
"$app" section "$scene_dir/phase.therm" "$work/layered.ckpt" 0 6 2 8 15 \
    | grep -q '^material buffer .* [0-9.e+-]\+ [0-9.e+-]\+$'

echo "PHASE_ACCEPT_OK"
