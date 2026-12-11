#pragma once
#include "model/config.hpp"
#include "thermal/operator.hpp"
#include <cstdint>
#include <vector>

namespace thermal {
struct Exposure {
    double minimum, maximum;
    double above;
    double excess;
    double first_onset;
    double last_above_end;
    std::uint64_t episodes;
    bool active;
};

// Per-phase-material latent heat ledger for one stage.  absorbed/released are
// gross energies (J per unit thickness) taken up by melting and given back by
// freezing; latent_start/end are the stored latent inventories at the stage
// boundaries, so latent_end - latent_start == absorbed - released.
struct PhaseLedger {
    std::size_t material = 0;
    double absorbed = 0;
    double released = 0;
    double latent_start = 0;
    double latent_end = 0;
};

struct StageEvidence {
    std::size_t ordinal = 0;
    std::size_t steps = 0;
    double from = 0, to = 0;
    double energy_start = 0, energy_end = 0;
    HeatRates integrated;
    std::vector<Exposure> probes;
    std::vector<double> probe_final;
    std::vector<PhaseLedger> phase;
    double smallest_step = 0;
    double largest_step = 0;
};

Exposure initial_exposure(double temp, double threshold, double at);
void observe(Exposure& evidence, double previous, double next, double threshold, double from, double to);
// Phase-aware variant: integrates the probe temperature along the step's
// enthalpy path through the melting/freezing plateau instead of assuming a
// single straight line between endpoints.  C/L/Tm describe the probe cell's
// phase material (L == 0 for an ordinary cell, where this reduces to observe).
void observe_phase(Exposure& evidence, double threshold, double from, double to,
    double start_temperature, double end_temperature, double start_liquid, double end_liquid,
    double sensible_capacity, double latent_capacity, double transition_temperature);
void integrate_heat(HeatRates& integrated, const HeatRates& first, const HeatRates& second,
    const HeatRates& third, double dt);
double balance_residual(const StageEvidence& stage);
Exposure combined_exposure(const Config& config, const std::vector<StageEvidence>& stages, std::size_t probe);
bool exceeds(const Exposure& exposure, const Probe& probe);
void validate_stage_evidence(const Config& config, const StageEvidence& stage, std::size_t expected);
}
