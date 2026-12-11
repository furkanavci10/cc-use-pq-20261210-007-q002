#!/usr/bin/env python3
"""Independent energy/exposure checker for synthetic phase-change runs.

This checker does not link the C++ solver.  For the uniform, fully insulated,
uniform-source phase scenarios shipped under fixtures/ it re-derives the exact
piecewise-linear enthalpy trajectory in pure Python, parses the sealed report
produced by thermal-handoff, and verifies:

  * stage-end temperatures and per-stage latent absorbed/released heat;
  * per-stage and cumulative probe above-threshold duration and excess integral;
  * the discrete energy-balance relative error is <= 1e-6 (the acceptance gate).

Usage: check_phase_energy.py --scenario SCENE.therm --report REPORT
"""
from __future__ import annotations

import argparse
import math
import sys
from dataclasses import dataclass, field


def token_lines(text: str):
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if line:
            yield line.split()


@dataclass
class Scenario:
    nx: int = 0
    ny: int = 0
    width: float = 0.0
    height: float = 0.0
    materials: dict[str, tuple[float, float, float]] = field(default_factory=dict)
    phases: dict[str, tuple[float, float]] = field(default_factory=dict)
    blocks: list[tuple[int, int, int, int, str, float]] = field(default_factory=list)
    stages: list[dict] = field(default_factory=list)
    probes: list[tuple[str, int, int, float, float]] = field(default_factory=list)


def parse_scenario(path: str) -> Scenario:
    sc = Scenario()
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    for tok in token_lines(text):
        tag = tok[0]
        if tag == "THERMAL":
            assert tok[1] == "1", "expected THERMAL 1"
        elif tag == "grid":
            sc.nx, sc.ny = int(tok[1]), int(tok[2])
            sc.width, sc.height = float(tok[3]), float(tok[4])
        elif tag == "material":
            sc.materials[tok[1]] = (float(tok[2]), float(tok[3]), float(tok[4]))
        elif tag == "phase":
            sc.phases[tok[1]] = (float(tok[2]), float(tok[3]))
        elif tag == "block":
            sc.blocks.append((int(tok[1]), int(tok[2]), int(tok[3]), int(tok[4]),
                              tok[5], float(tok[6])))
        elif tag == "stage":
            sides = []
            i = 4
            while i < len(tok):
                kind = tok[i]
                if kind == "insulated":
                    sides.append(("insulated", 0.0, 0.0))
                    i += 1
                elif kind == "fixed":
                    sides.append(("fixed", float(tok[i + 1]), 0.0))
                    i += 2
                elif kind == "film":
                    sides.append(("film", float(tok[i + 1]), float(tok[i + 2])))
                    i += 3
                else:
                    raise AssertionError(f"unknown boundary {kind}")
            sc.stages.append({"name": tok[1], "end": float(tok[2]),
                              "generation": float(tok[3]), "sides": sides})
        elif tag == "probe":
            sc.probes.append((tok[1], int(tok[2]), int(tok[3]),
                              float(tok[4]), float(tok[5])))
    return sc


def uniform_model(sc: Scenario):
    """Return (area, capacity_total, latent_total, t_melt, t0) for the uniform class."""
    assert len(sc.blocks) == 1, "independent checker handles one uniform block"
    x0, x1, y0, y1, mat_name, t0 = sc.blocks[0]
    assert (x0, x1, y0, y1) == (0, sc.nx, 0, sc.ny), "block must cover the grid"
    assert all(m == mat_name for *_, m, _ in [(b[0], b[1], b[2], b[3], b[4], b[5]) for b in sc.blocks])
    assert mat_name in sc.phases, "uniform checker needs a phase material"
    _, _, capacity_vol = sc.materials[mat_name]
    t_melt, latent_vol = sc.phases[mat_name]
    area = sc.width * sc.height
    return area, capacity_vol * area, latent_vol * area, t_melt, t0


def phase_state(energy: float, c_total: float, l_total: float, t_melt: float):
    e_solid = c_total * t_melt
    e_liquid = e_solid + l_total
    if energy <= e_solid:
        return energy / c_total, 0.0
    if energy >= e_liquid:
        return t_melt + (energy - e_liquid) / c_total, 1.0
    return t_melt, (energy - e_solid) / l_total


def trajectory_segments(sc: Scenario):
    """Exact piecewise-linear T(t) segments plus per-stage analytic ledgers."""
    area, c_tot, l_tot, t_melt, t0 = uniform_model(sc)
    segments: list[tuple[float, float, float, float]] = []
    stage_info = []
    energy = c_tot * t0
    t_start = 0.0
    phi = 0.0 if t0 <= t_melt else 1.0
    for st in sc.stages:
        t_end = st["end"]
        duration = t_end - t_start
        power = st["generation"] * area
        e_start = energy
        e_end = e_start + power * duration
        phi_start = phi
        # Walk the enthalpy kinks in travel direction to build linear T pieces.
        kinks = [e_start, c_tot * t_melt, c_tot * t_melt + l_tot, e_end]
        if e_end >= e_start:
            critical = sorted(set(round(k, 12) for k in kinks if e_start - 1e-9 <= k <= e_end + 1e-9))
        else:
            critical = sorted(set(round(k, 12) for k in kinks if e_end - 1e-9 <= k <= e_start + 1e-9),
                              reverse=True)
        for ea, eb in zip(critical, critical[1:]):
            ta = t_start + duration * (ea - e_start) / (e_end - e_start) if e_end != e_start else t_start
            tb = t_start + duration * (eb - e_start) / (e_end - e_start) if e_end != e_start else t_end
            ta, tb = min(ta, tb), max(ta, tb)
            ta = max(t_start, min(t_end, ta))
            tb = max(t_start, min(t_end, tb))
            if tb <= ta:
                continue
            ta_t, _ = phase_state(ea, c_tot, l_tot, t_melt)
            tb_t, _ = phase_state(eb, c_tot, l_tot, t_melt)
            segments.append((ta, tb, ta_t, tb_t))
        t_end_t, phi_end = phase_state(e_end, c_tot, l_tot, t_melt)
        if power >= 0:
            absorbed = l_tot * max(0.0, phi_end - phi_start)
            released = 0.0
        else:
            absorbed = 0.0
            released = l_tot * max(0.0, phi_start - phi_end)
        stage_info.append({"name": st["name"], "t0": t_start, "t1": t_end,
                           "t_final": t_end_t, "phi_final": phi_end,
                           "absorbed": absorbed, "released": released,
                           "energy_start": e_start, "energy_end": e_end})
        energy = e_end
        phi = phi_end
        t_start = t_end
    return segments, stage_info


def exposure_on_segments(segments, threshold: float, window=None):
    """Exact above-duration and positive-excess integral of piecewise-linear T."""
    above = 0.0
    excess = 0.0
    for ta, tb, ta_t, tb_t in segments:
        if window is not None:
            wa, wb = window
            if tb <= wa or ta >= wb:
                continue
            # Clip the linear segment to the window by re-interpolating.
            span = tb - ta
            lo = max(ta, wa)
            hi = min(tb, wb)
            if hi <= lo:
                continue
            def temp_at(t):
                return ta_t + (tb_t - ta_t) * (t - ta) / span
            ta, tb, ta_t, tb_t = lo, hi, temp_at(lo), temp_at(hi)
        a = ta_t - threshold
        b = tb_t - threshold
        if a <= 0.0 and b <= 0.0:
            continue
        begin, end = ta, tb
        if a <= 0.0:
            begin = ta + (tb - ta) * (-a) / (b - a)
        if b <= 0.0:
            end = ta + (tb - ta) * a / (a - b)
        if end < begin:
            continue
        pos_a = max(a, 0.0)
        pos_b = max(b, 0.0)
        above += end - begin
        excess += 0.5 * (pos_a + pos_b) * (end - begin)
    return above, excess


def parse_report(path: str):
    content = open(path, encoding="utf-8").read()
    first_nl = content.find("\n")
    body = content[first_nl + 1:]
    readings: dict[tuple[str, str], list[float]] = {}
    phase_rows: list[tuple[str, list[float]]] = []
    probe_totals: dict[str, list[float]] = {}
    energy_values = None
    stage_residuals: list[float] = []
    current_stage = None
    for line in body.splitlines():
        parts = line.split()
        if not parts:
            continue
        tag = parts[0]
        if tag == "stage":
            current_stage = parts[1]
            # name from index 1; residual is token index 12
            stage_residuals.append(float(parts[12]))
        elif tag == "reading":
            probe, stage = parts[1], parts[2]
            vals = [float(v) for v in parts[3:11]]
            readings[(probe, stage)] = vals
        elif tag == "phase":
            phase_rows.append((parts[1], [float(v) for v in parts[2:6]]))
        elif tag == "energy":
            energy_values = [float(v) for v in parts[1:]]
        elif tag == "probe":
            # probe name threshold limit Tfinal min max above excess onset lastEnd episodes [status]
            probe_totals[parts[1]] = [float(v) for v in parts[2:12]]
    return readings, phase_rows, probe_totals, energy_values, stage_residuals


def rel_err(actual: float, expected: float) -> float:
    return abs(actual - expected) / max(1.0, abs(expected), abs(actual))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    sc = parse_scenario(args.scenario)
    segments, stage_info = trajectory_segments(sc)
    readings, phase_rows, probe_totals, energy_values, stage_residuals = parse_report(args.report)

    failures = []

    def check(name: str, actual: float, expected: float, tol: float):
        err = rel_err(actual, expected)
        status = "ok " if err <= tol else "FAIL"
        print(f"[{status}] {name}: actual={actual:.12g} expected={expected:.12g} rel={err:.3e} tol={tol:.0e}")
        if err > tol:
            failures.append(name)

    print(f"scenario={args.scenario} stages={len(sc.stages)} probes={len(sc.probes)}")
    # 1. Stage-end temperatures and per-stage phase heat ledgers.
    for i, info in enumerate(stage_info):
        for probe_name, _, _, threshold, _ in sc.probes:
            reading = readings.get((probe_name, info["name"]))
            if reading is None:
                failures.append(f"missing reading {probe_name}/{info['name']}")
                continue
            check(f"Tfinal {probe_name}/{info['name']}", reading[0], info["t_final"], 1e-9)
        if i < len(phase_rows):
            mat, vals = phase_rows[i]
            check(f"phase-absorbed/{info['name']} ({mat})", vals[0], info["absorbed"], 1e-8)
            check(f"phase-released/{info['name']} ({mat})", vals[1], info["released"], 1e-8)

    # Latent inventories at stage boundaries, derived independently from phi.
    area, c_tot, l_tot, t_melt, t0 = uniform_model(sc)
    energy = c_tot * t0
    t_start = 0.0
    for i, st in enumerate(sc.stages):
        e_start = energy
        e_end = e_start + st["generation"] * area * (st["end"] - t_start)
        _, phi_start = phase_state(e_start, c_tot, l_tot, t_melt)
        _, phi_end = phase_state(e_end, c_tot, l_tot, t_melt)
        if i < len(phase_rows):
            _, vals = phase_rows[i]
            check(f"latent-start/{st['name']}", vals[2], l_tot * phi_start, 1e-8)
            check(f"latent-end/{st['name']}", vals[3], l_tot * phi_end, 1e-8)
        energy = e_end
        t_start = st["end"]

    # 2. Probe exposure: cumulative over the whole timeline and per stage.
    for probe_name, _, _, threshold, _limit in sc.probes:
        total_above, total_excess = exposure_on_segments(segments, threshold)
        total = probe_totals.get(probe_name)
        if total is None:
            failures.append(f"missing probe total {probe_name}")
            continue
        # probe line: threshold, limit, Tfinal, min, max, above, excess, onset, lastEnd, episodes, status
        check(f"cumulative-above/{probe_name} (thr={threshold})", total[5], total_above, 1e-7)
        check(f"cumulative-excess/{probe_name} (thr={threshold})", total[6], total_excess, 1e-7)
        for i, st in enumerate(sc.stages):
            stage_start = sc.stages[i - 1]["end"] if i else 0.0
            a_above, a_excess = exposure_on_segments(
                segments, threshold, window=(stage_start, st["end"]))
            reading = readings.get((probe_name, st["name"]))
            if reading is not None:
                # reading line: Tfinal, min, max, above, excess, onset, lastEnd, episodes
                check(f"stage-above/{probe_name}/{st['name']}", reading[3], a_above, 1e-6)
                check(f"stage-excess/{probe_name}/{st['name']}", reading[4], a_excess, 1e-6)

    # 3. Energy balance relative error gate (must be <= 1e-6).
    assert energy_values is not None, "missing energy line"
    residual_total = energy_values[-1]
    heat_total = sum(energy_values[:-1])
    scale = max(1.0, abs(heat_total), max((info["energy_end"] for info in stage_info), default=0.0),
                max((info["energy_start"] for info in stage_info), default=0.0))
    rel_total = abs(residual_total) / scale
    print(f"[gate] total energy relative residual = {rel_total:.3e} (limit 1e-6)")
    if rel_total > 1e-6:
        failures.append(f"energy relative error {rel_total} > 1e-6")
    for i, resid in enumerate(stage_residuals):
        info = stage_info[i]
        stage_scale = max(1.0, abs(info["energy_start"]), abs(info["energy_end"]))
        rel = abs(resid) / stage_scale
        print(f"[gate] stage {info['name']} relative residual = {rel:.3e} (limit 1e-6)")
        if rel > 1e-6:
            failures.append(f"stage {info['name']} energy relative error {rel} > 1e-6")

    if failures:
        print("PHASE_CHECK_FAIL: " + ", ".join(failures))
        return 1
    print("PHASE_CHECK_OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
