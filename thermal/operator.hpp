#pragma once
#include "model/config.hpp"
#include <array>
#include <vector>

namespace thermal {
using Field = std::vector<double>;
struct HeatRates {
    std::array<double, 4> boundary{};
    double source = 0;
    double total() const;
};
struct FaceConnection {
    std::size_t from;
    std::size_t to;
    double conductance;
};
struct OuterConnection {
    std::size_t cell;
    double area;
    double half_resistance;
};
struct BoundaryOperator {
    std::vector<double> diagonal;
    std::vector<double> forcing;
    std::array<std::vector<double>, 4> entering;
    std::array<double, 4> reservoir{};
    double source = 0;
    double stable_step = 0;
};
class HeatOperator {
public:
    explicit HeatOperator(const Config& config);
    BoundaryOperator prepare(const Stage& stage) const;
    HeatRates evaluate(const BoundaryOperator& boundary, const Field& values, Field& slope) const;
    // Like evaluate(), but `heat` receives the net power entering each cell
    // (W per unit thickness) before division by the sensible heat capacity.
    HeatRates evaluate_power(const BoundaryOperator& boundary, const Field& values, Field& heat) const;
    double energy(const Field& values) const;
    // Sensible plus latent inventory for a temperature/liquid-fraction state.
    double enthalpy(const Field& values, const Field& liquid) const;
    // Invert E = C*T + L*phi on the piecewise phase diagram, returning the
    // equilibrium temperature and liquid fraction for one cell's enthalpy.
    void project_enthalpy(double enthalpy, std::size_t cell, double& temperature,
        double& liquid_fraction) const;
    const Field& cell_capacity() const { return capacity_; }
    const Field& cell_latent() const { return latent_; }
    const std::vector<int>& cell_phase() const { return phase_cell_; }
    double volume() const;
    const Field& initial() const;
private:
    const Config& config_;
    Field capacity_;
    Field latent_;
    Field initial_;
    Field internal_degree_;
    std::vector<int> phase_cell_;
    std::vector<FaceConnection> links_;
    std::array<std::vector<OuterConnection>, 4> exterior_;
};
}
