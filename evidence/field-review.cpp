#include "evidence/field-review.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {
class Moments {
public:
    void sample(double value, double capacity) {
        ++count;
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        sum += value;
        energy += static_cast<long double>(value) * capacity;
    }
    double mean() const {
        if (!count) throw std::runtime_error("empty section");
        return static_cast<double>(sum / count);
    }
    std::size_t count = 0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    long double sum = 0;
    long double energy = 0;
};

std::vector<std::size_t> layout(const Config& config) {
    std::vector<std::size_t> cells(config.nx * config.ny);
    for (const auto& block : config.blocks) {
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                cells[config.cell(x, y)] = block.material;
            }
        }
    }
    return cells;
}

void check_range(const Config& config, Section section) {
    if (section.x0 >= section.x1 || section.y0 >= section.y1 ||
        section.x1 > config.nx || section.y1 > config.ny) {
        throw std::runtime_error("section must be a nonempty rectangle inside the grid");
    }
}

double interface_heat(double left, double right, double k_left, double k_right,
    double area, double distance) {
    return (right - left) * area / (0.5 * distance / k_left + 0.5 * distance / k_right);
}

double horizontal(const Config& config, const Run& run, const std::vector<std::size_t>& materials,
    std::size_t x, std::size_t y, int sign) {
    const auto cell = config.cell(x, y);
    const auto neighbour = sign < 0 ? cell - 1 : cell + 1;
    return interface_heat(run.field[cell], run.field[neighbour], config.materials[materials[cell]].kx,
        config.materials[materials[neighbour]].kx, config.dy(), config.dx());
}

double vertical(const Config& config, const Run& run, const std::vector<std::size_t>& materials,
    std::size_t x, std::size_t y, int sign) {
    const auto cell = config.cell(x, y);
    const auto neighbour = sign < 0 ? cell - config.nx : cell + config.nx;
    return interface_heat(run.field[cell], run.field[neighbour], config.materials[materials[cell]].ky,
        config.materials[materials[neighbour]].ky, config.dx(), config.dy());
}

void boundary_rates(const Config& config, const Run& run, const std::vector<std::size_t>& materials,
    SectionReview& result) {
    const auto& s = result.section;
    for (std::size_t y = s.y0; y < s.y1; ++y) {
        if (s.x0 > 0) result.lower_interface += horizontal(config, run, materials, s.x0, y, -1);
        if (s.x1 < config.nx) result.higher_interface += horizontal(config, run, materials, s.x1 - 1, y, 1);
    }
    for (std::size_t x = s.x0; x < s.x1; ++x) {
        if (s.y0 > 0) result.lower_interface += vertical(config, run, materials, x, s.y0, -1);
        if (s.y1 < config.ny) result.higher_interface += vertical(config, run, materials, x, s.y1 - 1, 1);
    }
}
}

SectionReview inspect_section(const Config& config, const Run& run, Section section, double threshold) {
    Integrator(config).validate_run(run);
    check_range(config, section);
    if (!std::isfinite(threshold)) throw std::runtime_error("section threshold must be finite");
    const auto materials = layout(config);
    std::vector<int> phase_of_material(config.materials.size(), -1);
    for (std::size_t p = 0; p < config.phases.size(); ++p) {
        phase_of_material[config.phases[p].material] = static_cast<int>(p);
    }
    std::vector<Moments> by_material(config.materials.size());
    std::vector<long double> latent_by_material(config.materials.size(), 0);
    std::vector<long double> liquid_sum_by_material(config.materials.size(), 0);
    Moments total;
    SectionReview result;
    result.section = section;
    const double volume = config.dx() * config.dy();
    for (std::size_t y = section.y0; y < section.y1; ++y) {
        for (std::size_t x = section.x0; x < section.x1; ++x) {
            const auto cell = config.cell(x, y);
            const auto m = materials[cell];
            const double value = run.field[cell];
            const double capacity = config.materials[m].capacity * volume;
            if (value > total.maximum) {
                result.hottest_x = (static_cast<double>(x) + 0.5) * config.dx();
                result.hottest_y = (static_cast<double>(y) + 0.5) * config.dy();
            }
            if (value > threshold) ++result.above;
            total.sample(value, capacity);
            by_material[m].sample(value, capacity);
            if (run.phase.size() == run.field.size() && phase_of_material[m] >= 0) {
                const double latent_cell = volume * config.phases[
                    static_cast<std::size_t>(phase_of_material[m])].latent;
                latent_by_material[m] += static_cast<long double>(latent_cell) * run.phase[cell];
                liquid_sum_by_material[m] += run.phase[cell];
            }
        }
    }
    result.cells = total.count;
    result.minimum = total.minimum;
    result.maximum = total.maximum;
    result.mean = total.mean();
    result.heat_content = static_cast<double>(total.energy);
    for (std::size_t i = 0; i < by_material.size(); ++i) {
        const auto& m = by_material[i];
        if (!m.count) continue;
        Zone zone;
        zone.material = config.materials[i].name;
        zone.cells = m.count;
        zone.minimum = m.minimum;
        zone.maximum = m.maximum;
        zone.mean = m.mean();
        zone.energy = static_cast<double>(m.energy);
        if (phase_of_material[i] >= 0) {
            zone.has_phase = true;
            zone.latent = static_cast<double>(latent_by_material[i]);
            zone.liquid_mean = static_cast<double>(liquid_sum_by_material[i] /
                static_cast<long double>(m.count));
        }
        result.zones.push_back(zone);
    }
    boundary_rates(config, run, materials, result);
    return result;
}

std::string format_section(const Config& config, const Run& run, const SectionReview& review) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto& box = review.section;
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "progress " << run.completed << ' ' << config.stages.size() << '\n';
    out << "cells " << box.x0 << ' ' << box.x1 << ' ' << box.y0 << ' ' << box.y1 << ' '
        << review.cells << ' ' << review.above << '\n';
    out << "temperature " << review.minimum << ' ' << review.maximum << ' ' << review.mean << '\n';
    out << "hotspot_center " << review.hottest_x << ' ' << review.hottest_y << '\n';
    out << "heat_content " << review.heat_content << '\n';
    out << "inside_interface " << review.lower_interface << ' ' << review.higher_interface << '\n';
    for (const auto& zone : review.zones) {
        out << "material " << zone.material << ' ' << zone.cells << ' ' << zone.minimum
            << ' ' << zone.maximum << ' ' << zone.mean << ' ' << zone.energy;
        if (zone.has_phase) {
            out << ' ' << zone.latent << ' ' << zone.liquid_mean;
        }
        out << '\n';
    }
    return out.str();
}

PhaseReview inspect_phase(const Config& config, const Run& run) {
    Integrator(config).validate_run(run);
    PhaseReview review;
    review.completed = run.completed;
    review.stages = config.stages.size();
    for (std::size_t i = 0; i < config.probes.size(); ++i) {
        const auto& probe = config.probes[i];
        const auto index = config.cell(probe.x, probe.y);
        const double temperature = run.completed
            ? run.history.back().probe_final.at(i) : run.field[index];
        review.probes.push_back({probe.name, temperature});
    }
    const double cell_area = config.dx() * config.dy();
    for (const auto& phase : config.phases) {
        PhaseRow row;
        row.material = config.materials[phase.material].name;
        row.transition = phase.temperature;
        double latent_capacity = 0;
        double residual = 0;
        double liquid_equivalent = 0;
        std::size_t cells = 0;
        for (const auto& block : config.blocks) {
            if (block.material != phase.material) continue;
            const double latent_cell = cell_area * phase.latent;
            for (std::size_t y = block.y0; y < block.y1; ++y) {
                for (std::size_t x = block.x0; x < block.x1; ++x) {
                    const auto cell = config.cell(x, y);
                    latent_capacity += latent_cell;
                    residual += latent_cell * run.phase[cell];
                    liquid_equivalent += run.phase[cell];
                    ++cells;
                }
            }
        }
        row.latent_capacity = latent_capacity;
        row.residual = residual;
        row.liquid_equivalent_cells = liquid_equivalent;
        row.cells = cells;
        row.liquid_mean = cells ? liquid_equivalent / static_cast<double>(cells) : 0;
        review.rows.push_back(row);
    }
    return review;
}

std::string format_phase_review(const Config& config, const PhaseReview& review) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "progress " << review.completed << ' ' << review.stages << '\n';
    for (const auto& [name, temperature] : review.probes) {
        out << "probe " << name << ' ' << temperature << '\n';
    }
    for (const auto& row : review.rows) {
        out << "phase " << row.material << ' ' << row.transition << ' ' << row.latent_capacity << ' '
            << row.residual << ' ' << row.liquid_mean << ' ' << row.liquid_equivalent_cells << ' '
            << row.cells << '\n';
    }
    return out.str();
}
}
