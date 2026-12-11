#pragma once
#include "thermal/integrate.hpp"

namespace thermal {
struct Section {
    std::size_t x0, x1, y0, y1;
};
struct Zone {
    std::string material;
    std::size_t cells = 0;
    double minimum = 0, maximum = 0, mean = 0, energy = 0;
    // Phase-change evidence for materials that declare a transition: latent
    // inventory inside the window (J per unit thickness) and mean liquid
    // fraction over the zone's cells.  Zero / unused for ordinary materials.
    bool has_phase = false;
    double latent = 0;
    double liquid_mean = 0;
};
struct SectionReview {
    Section section;
    std::size_t cells = 0, above = 0;
    double minimum = 0, maximum = 0, mean = 0;
    double hottest_x = 0, hottest_y = 0;
    double heat_content = 0;
    double lower_interface = 0, higher_interface = 0;
    std::vector<Zone> zones;
};
SectionReview inspect_section(const Config& config, const Run& run, Section section, double threshold);
std::string format_section(const Config& config, const Run& run, const SectionReview& review);

struct PhaseRow {
    std::string material;
    double transition = 0;
    double latent_capacity = 0;  // total latent inventory of the material grid
    double residual = 0;         // current stored latent heat (releasable on freeze)
    double liquid_mean = 0;
    double liquid_equivalent_cells = 0;
    std::size_t cells = 0;
};
struct PhaseReview {
    std::size_t completed = 0;
    std::size_t stages = 0;
    std::vector<std::pair<std::string, double>> probes;
    std::vector<PhaseRow> rows;
};
PhaseReview inspect_phase(const Config& config, const Run& run);
std::string format_phase_review(const Config& config, const PhaseReview& review);
}
