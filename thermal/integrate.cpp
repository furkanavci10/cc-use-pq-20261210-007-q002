#include "thermal/integrate.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {
bool close(double a, double b) {
    return std::abs(a - b) <= 1e-9 * std::max({1.0, std::abs(a), std::abs(b)});
}

class Stepper {
public:
    Stepper(const HeatOperator& op, const BoundaryOperator& rhs, std::size_t count)
        : op_(op), rhs_(rhs), u1_(count), u2_(count), slope_(count), next_(count) {}

    void step(Field& field, double dt, HeatRates& integrated) {
        const auto a = op_.evaluate(rhs_, field, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u1_[i] = field[i] + dt * slope_[i];
        }
        const auto b = op_.evaluate(rhs_, u1_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        const auto c = op_.evaluate(rhs_, u2_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("temperature advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        field.swap(next_);
    }
    const Field& prior() const { return next_; }
private:
    const HeatOperator& op_;
    const BoundaryOperator& rhs_;
    Field u1_, u2_, slope_, next_;
};

// SSPRK3 advanced on the conserved enthalpy E = C*T + L*phi.  Each stage
// projects its enthalpy state onto the piecewise phase diagram so that flux
// evaluations see the equilibrium temperature (including the isothermal
// transition plateau).  The final enthalpy increment uses the same Simpson
// weights as the heat ledger, which makes the discrete energy balance close
// to round-off while preserving the third-order stage structure.
class PhaseStepper {
public:
    PhaseStepper(const HeatOperator& op, const BoundaryOperator& rhs, std::size_t count)
        : op_(op), rhs_(rhs), heat_a_(count), heat_b_(count), heat_c_(count),
          stage_t_(count), t_next_(count), phi_next_(count) {}

    void step(Field& temperature, Field& liquid, double dt, HeatRates& integrated,
        std::vector<double>& absorbed, std::vector<double>& released) {
        const std::size_t n = temperature.size();
        const auto rates_a = op_.evaluate_power(rhs_, temperature, heat_a_);
        for (std::size_t i = 0; i < n; ++i) {
            const double energy = op_.cell_capacity()[i] * temperature[i] +
                op_.cell_latent()[i] * liquid[i];
            double stage_t = 0, stage_phi = 0;
            op_.project_enthalpy(energy + dt * heat_a_[i], i, stage_t, stage_phi);
            stage_t_[i] = stage_t;
        }
        const auto rates_b = op_.evaluate_power(rhs_, stage_t_, heat_b_);
        for (std::size_t i = 0; i < n; ++i) {
            const double energy = op_.cell_capacity()[i] * temperature[i] +
                op_.cell_latent()[i] * liquid[i];
            const double energy_2 = energy + dt * heat_a_[i];
            const double energy_3 = 0.75 * energy + 0.25 * (energy_2 + dt * heat_b_[i]);
            double stage_t = 0, stage_phi = 0;
            op_.project_enthalpy(energy_3, i, stage_t, stage_phi);
            stage_t_[i] = stage_t;
        }
        const auto rates_c = op_.evaluate_power(rhs_, stage_t_, heat_c_);
        for (std::size_t i = 0; i < n; ++i) {
            const double energy = op_.cell_capacity()[i] * temperature[i] +
                op_.cell_latent()[i] * liquid[i];
            const double increment = dt * (heat_a_[i] + heat_b_[i] + 4.0 * heat_c_[i]) / 6.0;
            double t_new = 0, phi_new = 0;
            op_.project_enthalpy(energy + increment, i, t_new, phi_new);
            t_next_[i] = t_new;
            phi_next_[i] = phi_new;
            const int phase_id = op_.cell_phase()[i];
            if (phase_id >= 0) {
                const double latent_cell = op_.cell_latent()[i];
                const double delta = phi_new - liquid[i];
                if (delta > 0.0) {
                    absorbed[static_cast<std::size_t>(phase_id)] += latent_cell * delta;
                } else if (delta < 0.0) {
                    released[static_cast<std::size_t>(phase_id)] += latent_cell * (-delta);
                }
            }
        }
        integrate_heat(integrated, rates_a, rates_b, rates_c, dt);
        temperature.swap(t_next_);
        liquid.swap(phi_next_);
    }
    // After the swap this buffer holds the pre-step temperature endpoints.
    const Field& prior_temperature() const { return t_next_; }
    // After the swap this buffer holds the pre-step liquid fractions.
    const Field& prior_liquid() const { return phi_next_; }
private:
    const HeatOperator& op_;
    const BoundaryOperator& rhs_;
    Field heat_a_, heat_b_, heat_c_;
    Field stage_t_;
    Field t_next_, phi_next_;
};

Field initial_liquid_fractions(const Config& config) {
    Field phase(config.nx * config.ny, 0.0);
    std::vector<int> phase_of_material(config.materials.size(), -1);
    for (std::size_t p = 0; p < config.phases.size(); ++p) {
        phase_of_material[config.phases[p].material] = static_cast<int>(p);
    }
    for (const auto& block : config.blocks) {
        const int phase_id = phase_of_material[block.material];
        if (phase_id < 0) continue;
        const double transition = config.phases[static_cast<std::size_t>(phase_id)].temperature;
        // A cell starting exactly at the transition is treated as fully solid
        // at melting onset; only an initial temperature above Tm is liquid.
        const double initial_fraction = block.initial > transition ? 1.0 : 0.0;
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                phase[config.cell(x, y)] = initial_fraction;
            }
        }
    }
    return phase;
}
}

Integrator::Integrator(const Config& config) : config_(config), op_(config) {}

Run Integrator::begin() const {
    Run run;
    run.completed = 0;
    run.steps = 0;
    run.field = op_.initial();
    run.phase = initial_liquid_fractions(config_);
    return run;
}

std::size_t Integrator::count_steps(std::size_t ordinal, const BoundaryOperator& rhs,
    std::size_t remaining) const {
    const double duration = config_.stages[ordinal].end - config_.start(ordinal);
    const double bound = std::min(config_.max_step, rhs.stable_step);
    const double needed = std::ceil(duration / bound);
    if (!std::isfinite(needed) || needed < 1 || needed > static_cast<double>(remaining)) {
        throw std::runtime_error("step budget would be exceeded in stage: " + config_.stages[ordinal].name);
    }
    return static_cast<std::size_t>(needed);
}

StageEvidence Integrator::run_stage(Field& field, Field& phase, std::size_t ordinal,
    const BoundaryOperator& boundary, std::size_t count) const {
    StageEvidence ledger;
    ledger.ordinal = ordinal;
    ledger.steps = count;
    ledger.from = config_.start(ordinal);
    ledger.to = config_.stages[ordinal].end;
    const bool phase_enabled = !config_.phases.empty();
    ledger.energy_start = phase_enabled ? op_.enthalpy(field, phase) : op_.energy(field);
    ledger.smallest_step = std::numeric_limits<double>::infinity();
    std::vector<std::size_t> indices;
    for (const auto& probe : config_.probes) {
        const auto index = config_.cell(probe.x, probe.y);
        indices.push_back(index);
        ledger.probes.push_back(initial_exposure(field[index], probe.threshold, ledger.from));
    }
    double time = ledger.from;
    const double nominal = (ledger.to - ledger.from) / static_cast<double>(count);
    if (!phase_enabled) {
        Stepper method(op_, boundary, field.size());
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? ledger.to : ledger.from + nominal * static_cast<double>(i);
            const double dt = next - time;
            if (dt <= 0 || dt > boundary.stable_step * (1 + 1e-9)) {
                throw std::runtime_error("time step cannot be represented safely");
            }
            ledger.smallest_step = std::min(ledger.smallest_step, dt);
            ledger.largest_step = std::max(ledger.largest_step, dt);
            method.step(field, dt, ledger.integrated);
            for (std::size_t j = 0; j < indices.size(); ++j) {
                const auto index = indices[j];
                observe(ledger.probes[j], method.prior()[index], field[index],
                    config_.probes[j].threshold, time, next);
            }
            time = next;
        }
    } else {
        PhaseStepper method(op_, boundary, field.size());
        std::vector<double> absorbed(config_.phases.size(), 0.0);
        std::vector<double> released(config_.phases.size(), 0.0);
        std::vector<double> latent_start(config_.phases.size(), 0.0);
        for (std::size_t cell = 0; cell < field.size(); ++cell) {
            const int phase_id = op_.cell_phase()[cell];
            if (phase_id >= 0) {
                latent_start[static_cast<std::size_t>(phase_id)] +=
                    op_.cell_latent()[cell] * phase[cell];
            }
        }
        ledger.phase.resize(config_.phases.size());
        for (std::size_t p = 0; p < config_.phases.size(); ++p) {
            ledger.phase[p].material = config_.phases[p].material;
            ledger.phase[p].latent_start = latent_start[p];
        }
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? ledger.to : ledger.from + nominal * static_cast<double>(i);
            const double dt = next - time;
            if (dt <= 0 || dt > boundary.stable_step * (1 + 1e-9)) {
                throw std::runtime_error("time step cannot be represented safely");
            }
            ledger.smallest_step = std::min(ledger.smallest_step, dt);
            ledger.largest_step = std::max(ledger.largest_step, dt);
            method.step(field, phase, dt, ledger.integrated, absorbed, released);
            for (std::size_t j = 0; j < indices.size(); ++j) {
                const auto index = indices[j];
                const int phase_id = op_.cell_phase()[index];
                const double transition = phase_id >= 0
                    ? config_.phases[static_cast<std::size_t>(phase_id)].temperature : 0.0;
                observe_phase(ledger.probes[j], config_.probes[j].threshold, time, next,
                    method.prior_temperature()[index], field[index],
                    method.prior_liquid()[index], phase[index],
                    op_.cell_capacity()[index], op_.cell_latent()[index], transition);
            }
            time = next;
        }
        for (std::size_t p = 0; p < config_.phases.size(); ++p) {
            double latent_end = 0.0;
            for (std::size_t cell = 0; cell < field.size(); ++cell) {
                if (op_.cell_phase()[cell] == static_cast<int>(p)) {
                    latent_end += op_.cell_latent()[cell] * phase[cell];
                }
            }
            ledger.phase[p].absorbed = absorbed[p];
            ledger.phase[p].released = released[p];
            ledger.phase[p].latent_end = latent_end;
        }
    }
    for (const auto index : indices) ledger.probe_final.push_back(field[index]);
    ledger.energy_end = phase_enabled ? op_.enthalpy(field, phase) : op_.energy(field);
    validate_stage_evidence(config_, ledger, ordinal);
    const double scale = std::max({1.0, std::abs(ledger.energy_start), std::abs(ledger.energy_end),
        std::abs(ledger.integrated.total())});
    if (std::abs(balance_residual(ledger)) > 1e-8 * scale) {
        throw std::runtime_error("discrete energy balance outside tolerance");
    }
    return ledger;
}

void Integrator::advance(Run& run, std::size_t target) const {
    validate_run(run);
    if (target < run.completed || target > config_.stages.size()) {
        throw std::runtime_error("target is outside the remaining handoff stages");
    }
    while (run.completed < target) {
        auto boundary = op_.prepare(config_.stages[run.completed]);
        const auto count = count_steps(run.completed, boundary, config_.step_budget - run.steps);
        Field candidate = run.field;
        Field candidate_phase = run.phase;
        auto evidence = run_stage(candidate, candidate_phase, run.completed, boundary, count);
        run.history.push_back(std::move(evidence));
        run.field.swap(candidate);
        run.phase.swap(candidate_phase);
        ++run.completed;
        run.steps += count;
    }
}

void Integrator::validate_run(const Run& run) const {
    if (run.completed > config_.stages.size() || run.completed != run.history.size() ||
        run.field.size() != op_.initial().size() || run.phase.size() != run.field.size() ||
        run.steps > config_.step_budget) {
        throw std::runtime_error("invalid checkpoint dimensions or progress");
    }
    if (!std::all_of(run.field.begin(), run.field.end(), [](double t) {
        return std::isfinite(t) && std::abs(t) <= 1e16;
    })) throw std::runtime_error("checkpoint contains invalid temperature");
    if (!std::all_of(run.phase.begin(), run.phase.end(), [](double p) {
        return std::isfinite(p) && p >= -1e-12 && p <= 1.0 + 1e-12;
    })) throw std::runtime_error("checkpoint contains invalid phase fraction");
    const bool phase_enabled = !config_.phases.empty();
    const Field initial_phase = initial_liquid_fractions(config_);
    std::size_t steps = 0;
    double energy = phase_enabled ? op_.enthalpy(op_.initial(), initial_phase)
                                  : op_.energy(op_.initial());
    for (std::size_t i = 0; i < run.completed; ++i) {
        const auto& stage = run.history[i];
        validate_stage_evidence(config_, stage, i);
        if (!close(stage.energy_start, energy) || stage.steps > config_.step_budget - steps) {
            throw std::runtime_error("checkpoint history has a gap");
        }
        steps += stage.steps;
        energy = stage.energy_end;
    }
    const double current_energy = phase_enabled ? op_.enthalpy(run.field, run.phase)
                                               : op_.energy(run.field);
    if (steps != run.steps || !close(energy, current_energy)) {
        throw std::runtime_error("checkpoint field conflicts with energy ledger");
    }
    for (std::size_t i = 0; i < config_.probes.size(); ++i) {
        const auto& p = config_.probes[i];
        const auto index = config_.cell(p.x, p.y);
        const double expected = run.completed ? run.history.back().probe_final[i] : op_.initial()[index];
        if (expected != run.field[index]) throw std::runtime_error("checkpoint conflicts with probe ledger");
    }
    if (!run.completed && (run.field != op_.initial() || run.phase != initial_phase)) {
        throw std::runtime_error("initial field mismatch");
    }
}
}
