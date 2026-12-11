#include "tests/check.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include "evidence/field-review.hpp"
#include <algorithm>
#include <filesystem>
#include <numeric>
#include <unistd.h>

using namespace thermal;
namespace {
struct Scratch {
    std::filesystem::path path;
    Scratch() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-phase-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private phase scratch");
        path = created;
    }
    ~Scratch() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

// Mirrors fixtures/phase-uniform.therm: insulated uniform buffer with a
// sharp transition, constant source heating then negative-source cooling.
Config uniform_phase(double heat_generation = 40000.0, double cool_generation = -40000.0) {
    Config c;
    c.nx = 8;
    c.ny = 8;
    c.width = 0.8;
    c.height = 0.8;
    c.max_step = 0.5;
    c.step_budget = 100000;
    c.materials = {{"buffer", 1.0, 1.0, 200000.0}};
    c.phases = {PhaseSpec{0, 20.0, 120000.0}};
    c.blocks = {{0, 8, 0, 8, 0, 10.0}};
    c.stages = {
        {"heat", 56.0, {}, heat_generation},
        {"cool", 110.0, {}, cool_generation},
    };
    c.probes = {{"center", 4, 4, 15.0, 1000000.0}};
    return c;
}

double mean_liquid(const Run& run) {
    return std::accumulate(run.phase.begin(), run.phase.end(), 0.0) /
        static_cast<double>(run.phase.size());
}

void uniform_analytic_and_gate() {
    const auto c = uniform_phase();
    Integrator solver(c);
    auto stopped = solver.begin();
    solver.advance(stopped, 1);
    check(std::all_of(stopped.field.begin(), stopped.field.end(),
            [](double t) { return std::abs(t - 20.6) < 1e-10; }),
        "uniform heat stage ends at analytic liquid temperature 20.6");
    check(std::all_of(stopped.phase.begin(), stopped.phase.end(),
            [](double p) { return std::abs(p - 1.0) < 1e-10; }),
        "uniform buffer fully melted at heat stage end");
    const auto& heat = stopped.history[0];
    near(heat.probe_final[0], 20.6, 1e-10, "heat probe final");
    near(heat.phase[0].absorbed, 76800.0, 1e-6, "independent latent absorption");
    near(heat.phase[0].released, 0.0, 0.0, "no release during heating");
    near(heat.phase[0].latent_start, 0.0, 0.0, "initial latent inventory");
    near(heat.phase[0].latent_end, 76800.0, 1e-6, "melted latent inventory");

    auto run = solver.begin();
    solver.advance(run, 2);
    check(std::all_of(run.field.begin(), run.field.end(),
            [](double t) { return std::abs(t - 10.4) < 1e-9; }),
        "uniform cool stage ends at analytic solid temperature 10.4");
    check(std::all_of(run.phase.begin(), run.phase.end(),
            [](double p) { return std::abs(p) < 1e-10; }),
        "uniform buffer fully re-solidified");
    const auto& cool = run.history[1];
    near(cool.probe_final[0], 10.4, 1e-10, "cool probe final");
    near(cool.phase[0].released, 76800.0, 1e-6, "independent latent release");
    near(cool.phase[0].absorbed, 0.0, 0.0, "no re-melting in monotone cool");
    near(cool.phase[0].latent_end, 0.0, 1e-9, "final residual latent zero");

    const auto exposure = combined_exposure(c, run.history, 0);
    near(exposure.first_onset, 25.0, 1e-10, "analytic upward crossing of 15");
    near(exposure.last_above_end, 87.0, 1e-9, "analytic downward crossing of 15");
    near(exposure.above, 62.0, 1e-9, "continuous above-threshold duration");
    near(exposure.excess, 186.8, 1e-8, "independently integrated heating+cooling excess");
    check(exposure.episodes == 1 && !exposure.active, "one excursion closed by cooldown");
    near(run.history[1].probes[0].above, 31.0, 1e-9, "cool-stage effective exposure duration");
    near(run.history[1].probes[0].excess, 93.4, 1e-8, "cool-stage effective excess integral");

    double worst = 0;
    for (const auto& stage : run.history) {
        const double residual = std::abs(balance_residual(stage));
        const double scale = std::max({1.0, std::abs(stage.energy_start),
            std::abs(stage.energy_end), std::abs(stage.integrated.total())});
        worst = std::max(worst, residual / scale);
        check(residual / scale <= 1e-6, "phase energy balance gate 1e-6");
    }
    std::cout << "phase_energy_relative_error " << worst << '\n';
    check(worst < 1e-12, "phase discrete balance closes to round-off");

    const auto review = inspect_phase(c, stopped);
    near(review.probes[0].second, 20.6, 1e-12, "phase review carries probe reading");
    near(review.rows[0].residual, 76800.0, 1e-6, "phase review residual latent");
    near(review.rows[0].liquid_mean, 1.0, 1e-12, "phase review liquid mean");
    check(format_phase_review(c, review).find("phase buffer 20 76800") != std::string::npos,
        "phase review rendered");
}

// Layered buffer/core scenario with a spatial phase zone and a handoff after
// the heating stage; mirrors fixtures/phase.therm.
Config layered_handoff() {
    Config c;
    c.nx = 20;
    c.ny = 10;
    c.width = 0.4;
    c.height = 0.2;
    c.max_step = 0.05;
    c.step_budget = 200000;
    c.materials = {{"buffer", 0.35, 0.28, 40000.0}, {"core", 0.8, 0.6, 90000.0}};
    c.phases = {PhaseSpec{0, 16.0, 60000.0}};
    c.blocks = {
        {0, 3, 0, 10, 0, 12.0},
        {3, 17, 0, 10, 1, 12.0},
        {17, 20, 0, 10, 0, 12.0},
    };
    c.stages = {
        {"warm", 40.0, {}, 0.0},
        {"cool", 90.0, {}, 0.0},
    };
    c.stages[0].sides = {{{BoundaryKind::fixed, 34.0, 0.0},
        {BoundaryKind::film, 22.0, 25.0}, {}, {BoundaryKind::film, 22.0, 25.0}}};
    c.stages[1].sides = {{{BoundaryKind::film, 4.0, 40.0},
        {BoundaryKind::fixed, 6.0, 0.0}, {}, {BoundaryKind::fixed, 6.0, 0.0}}};
    c.probes = {{"rim", 1, 5, 15.0, 1000000.0}, {"core", 10, 5, 15.0, 1000000.0}};
    return c;
}

void handoff_recovery_matches_uninterrupted() {
    Scratch scratch;
    const auto c = layered_handoff();
    Integrator solver(c);
    auto stopped = solver.begin();
    solver.advance(stopped, 1);
    const double handoff_rim = stopped.history[0].probe_final[0];
    near(handoff_rim, 16.0, 1e-9, "rim probe sits on transition at handoff");
    const auto handoff_review = inspect_phase(c, stopped);
    check(handoff_review.rows[0].residual > 1.0 &&
        handoff_review.rows[0].residual < handoff_review.rows[0].latent_capacity - 1.0,
        "handoff state has a partial melted buffer");
    check(handoff_review.rows[0].liquid_mean > 0.05 && handoff_review.rows[0].liquid_mean < 0.95,
        "spatial phase history is neither fully solid nor fully liquid");

    const auto checkpoint = scratch.path / "phase-handoff.checkpoint";
    save_checkpoint(checkpoint, c, stopped);
    const auto checkpoint_bytes = read_file(checkpoint, 16u << 20);
    save_checkpoint(checkpoint, c, stopped);
    check(checkpoint_bytes == read_file(checkpoint, 16u << 20), "phase checkpoint retry stable");

    auto resumed = load_checkpoint(checkpoint, c);
    check(resumed.field == stopped.field, "checkpoint restores exact temperature field");
    check(resumed.phase == stopped.phase, "checkpoint restores exact liquid fraction state");
    check(resumed.history[0].phase.size() == 1 &&
        resumed.history[0].phase[0].absorbed == stopped.history[0].phase[0].absorbed,
        "checkpoint restores phase ledger");
    solver.advance(resumed, c.stages.size());

    auto direct = solver.begin();
    solver.advance(direct, c.stages.size());
    check(direct.field == resumed.field, "resumed temperature trajectory is bitwise continuous");
    check(direct.phase == resumed.phase, "resumed phase trajectory is bitwise continuous");
    for (std::size_t p = 0; p < c.phases.size(); ++p) {
        check(direct.history[1].phase[p].absorbed == resumed.history[1].phase[p].absorbed,
            "continued absorption matches uninterrupted");
        check(direct.history[1].phase[p].released == resumed.history[1].phase[p].released,
            "continued release matches uninterrupted");
        check(direct.history[1].phase[p].latent_end == resumed.history[1].phase[p].latent_end,
            "residual heat matches uninterrupted");
    }
    for (std::size_t i = 0; i < c.probes.size(); ++i) {
        const auto a = combined_exposure(c, direct.history, i);
        const auto b = combined_exposure(c, resumed.history, i);
        check(a.above == b.above && a.excess == b.excess && a.episodes == b.episodes,
            "cumulative exposure matches uninterrupted");
        check(direct.history.back().probe_final[i] == resumed.history.back().probe_final[i],
            "final probe readings match");
    }

    const auto direct_report = scratch.path / "direct.report";
    const auto resumed_report = scratch.path / "resumed.report";
    save_report(direct_report, c, direct);
    save_report(resumed_report, c, resumed);
    check(read_file(direct_report, 8u << 20) == read_file(resumed_report, 8u << 20),
        "full and phase-resumed reports are byte identical");
    verify_report(resumed_report, c);

    const auto section = inspect_section(c, stopped, {0, 6, 2, 8}, 15.0);
    const auto buffer_zone = std::find_if(section.zones.begin(), section.zones.end(),
        [](const Zone& z) { return z.material == "buffer"; });
    check(buffer_zone != section.zones.end() && buffer_zone->has_phase && buffer_zone->latent > 0,
        "section reports buffer latent content at handoff");
    check(format_section(c, stopped, section).find("material buffer") != std::string::npos,
        "phase section rendered");
}

// Two specimens with the same handoff time and probe temperature (Tm) but
// different melted fractions.  q = (Cv*(Tm-T0) + Lv*phi)/H with H = 100.
Config pair_config(double heating_generation) {
    Config c;
    c.nx = 8;
    c.ny = 8;
    c.width = 0.8;
    c.height = 0.8;
    c.max_step = 0.5;
    c.step_budget = 100000;
    c.materials = {{"buffer", 1.0, 1.0, 200000.0}};
    c.phases = {PhaseSpec{0, 20.0, 120000.0}};
    c.blocks = {{0, 8, 0, 8, 0, 10.0}};
    c.stages = {
        {"warm", 100.0, {}, heating_generation},
        {"cool", 120.0, {}, -20000.0},
    };
    c.probes = {{"center", 4, 4, 19.0, 1000000.0}};
    return c;
}

void same_temperature_different_history() {
    // q = (Cv*(Tm-T0) + Lv*phi)/H with H=100.
    const auto a = pair_config(20300.0);  // phi_handoff = 0.25
    const auto b = pair_config(20900.0);  // phi_handoff = 0.75
    Integrator solver_a(a);
    Integrator solver_b(b);
    auto handoff_a = solver_a.begin();
    auto handoff_b = solver_b.begin();
    solver_a.advance(handoff_a, 1);
    solver_b.advance(handoff_b, 1);
    const std::size_t center = a.cell(4, 4);
    near(handoff_a.field[center], 20.0, 1e-10, "specimen A handoff probe at transition");
    near(handoff_b.field[center], 20.0, 1e-10, "specimen B handoff probe at transition");
    check(handoff_a.history[0].probe_final[0] == handoff_b.history[0].probe_final[0],
        "equal probe temperature is not a distinguishing handoff state");
    near(mean_liquid(handoff_a), 0.25, 1e-9, "specimen A melted fraction");
    near(mean_liquid(handoff_b), 0.75, 1e-9, "specimen B melted fraction");
    const double residual_gap = handoff_b.history[0].phase[0].latent_end -
        handoff_a.history[0].phase[0].latent_end;
    near(residual_gap, 38400.0, 1e-4, "same-temperature handoffs carry different residual heat");

    const auto review_a = format_phase_review(a, inspect_phase(a, handoff_a));
    const auto review_b = format_phase_review(b, inspect_phase(b, handoff_b));
    check(review_a.find("probe center 20\n") != std::string::npos &&
        review_b.find("probe center 20\n") != std::string::npos,
        "phase review records identical handoff probe temperature");
    check(review_a.find("phase buffer 20 76800") != std::string::npos &&
        review_b.find("phase buffer 20 76800") != std::string::npos,
        "phase review carries material latent capacity");
    check(review_a.find(" 19200") != std::string::npos && review_b.find(" 57600") != std::string::npos,
        "phase review distinguishes residual latent heat");

    // Continue both from their own intermediate handoff states.
    solver_a.advance(handoff_a, 2);
    solver_b.advance(handoff_b, 2);
    near(handoff_a.history[1].phase[0].released, 19200.0, 1e-5,
        "A releases only its 25% latent inventory during cooldown");
    near(handoff_b.history[1].phase[0].released, 57600.0, 1e-5,
        "B releases its 75% latent inventory during the same cooldown");
    near(handoff_a.history[1].probes[0].above, 11.5, 1e-8,
        "A effective cooldown above-threshold duration");
    near(handoff_a.history[1].probes[0].excess, 6.5, 1e-8,
        "A effective cooldown excess integral");
    near(handoff_b.history[1].probes[0].above, 14.5, 1e-8,
        "B effective cooldown above-threshold duration");
    near(handoff_b.history[1].probes[0].excess, 9.5, 1e-8,
        "B effective cooldown excess integral");
    const auto exposure_a = combined_exposure(a, handoff_a.history, 0);
    const auto exposure_b = combined_exposure(b, handoff_b.history, 0);
    check(exposure_b.above > exposure_a.above + 1.0 && exposure_b.excess > exposure_a.excess + 1.0,
        "different phase histories yield different cumulative probe exposure");

    // A checkpoint taken at A's intermediate handoff must resume to exactly the
    // same continuation as the in-memory run.
    Scratch scratch;
    auto stopped_a = solver_a.begin();
    solver_a.advance(stopped_a, 1);
    const auto path_a = scratch.path / "a-handoff.ckpt";
    save_checkpoint(path_a, a, stopped_a);
    auto restored_a = load_checkpoint(path_a, a);
    check(restored_a.field == stopped_a.field && restored_a.phase == stopped_a.phase,
        "pair handoff checkpoint preserves phase history");
    solver_a.advance(restored_a, 2);
    check(restored_a.field == handoff_a.field && restored_a.phase == handoff_a.phase,
        "pair checkpoint recovery matches uninterrupted continuation");
    check(restored_a.history[1].phase[0].released == handoff_a.history[1].phase[0].released,
        "pair recovery matches released heat");
}

void phase_rejects_bad_phase() {
    auto c = uniform_phase();
    c.phases[0].latent = -1;
    rejects([&] { validate(c); }, "invalid phase latent heat");
    c = uniform_phase();
    c.phases[0].temperature = 5000;
    rejects([&] { validate(c); }, "phase transition temperature outside");
    c = uniform_phase();
    c.materials.push_back({"other", 1.0, 1.0, 100.0});
    c.phases.push_back(PhaseSpec{0, 25.0, 1000.0});
    rejects([&] { validate(c); }, "duplicate phase record");
    c = uniform_phase();
    c.phases[0].material = 9;
    rejects([&] { validate(c); }, "phase references an unknown material");
}
}

void phase() {
    uniform_analytic_and_gate();
    handoff_recovery_matches_uninterrupted();
    same_temperature_different_history();
    phase_rejects_bad_phase();
    std::cout << "phase checks passed\n";
}
