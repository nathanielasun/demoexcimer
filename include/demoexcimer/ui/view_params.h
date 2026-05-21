#pragma once

#include <array>

#include "demoexcimer/core/species.h"

namespace demoexcimer {

// Viewport-only rendering options. Never read by Simulation, backends, or export.
struct ViewParams {
    double particle_draw_fraction = 1.0;
    std::array<bool, kSpeciesCount> species_layer_visible{};
    bool show_charge_heatmap = true;
    bool show_field_overlay = true;

    ViewParams() { species_layer_visible.fill(true); }
};

}  // namespace demoexcimer
