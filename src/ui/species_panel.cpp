#include "demoexcimer/ui/species_panel.h"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

#include <FL/Fl_Group.H>
#include <FL/Fl_Output.H>

#include "demoexcimer/core/species.h"
#include "demoexcimer/diag/diagnostics.h"
#include "demoexcimer/simulation.h"
#include "demoexcimer/ui/view_params.h"

namespace demoexcimer {

namespace {

std::string format_sci(double value, int precision = 6) {
    std::ostringstream ss;
    ss << std::scientific << std::setprecision(precision) << value;
    return ss.str();
}

std::string format_count(std::size_t n) {
    if (n < 1000) {
        return std::to_string(n);
    }
    const double k = static_cast<double>(n) / 1000.0;
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << k << "k";
    return ss.str();
}

const char* layer_visible_char(bool visible) {
    return visible ? "on " : "off";
}

}  // namespace

SpeciesPanel::SpeciesPanel() {
    Fl_Group* const previous = Fl_Group::current();
    window_ = std::make_unique<Fl_Window>(340, 320, "Species inventory");
    window_->color(FL_BACKGROUND_COLOR);
    window_->begin();
    output_ = new Fl_Output(10, 10, 320, 300, nullptr);
    output_->box(FL_DOWN_BOX);
    output_->color(FL_BACKGROUND2_COLOR);
    output_->textfont(FL_COURIER);
    output_->textsize(12);
    output_->type(FL_MULTILINE_OUTPUT);
    output_->readonly(1);
    window_->end();
    window_->hide();
    if (previous) {
        Fl_Group::current(previous);
    }
}

SpeciesPanel::~SpeciesPanel() = default;

void SpeciesPanel::show() {
    if (window_) {
        window_->show();
    }
}

void SpeciesPanel::hide() {
    if (window_) {
        window_->hide();
    }
}

bool SpeciesPanel::visible() const {
    return window_ && window_->shown();
}

void SpeciesPanel::toggle() {
    if (visible()) {
        hide();
    } else {
        show();
    }
}

void SpeciesPanel::update_from(const Simulation& sim, const ViewParams& view,
                               std::size_t drawn_particles, std::size_t total_particles) {
    if (!output_ || !visible()) {
        return;
    }

    const Diagnostics& d = sim.diagnostics;
    std::ostringstream ss;
    ss << "Species       Weighted N    Macros   Layer\n";
    ss << "--------------------------------------------\n";

    for (int s = 0; s < kSpeciesCount; ++s) {
        const auto species = static_cast<Species>(s);
        ss << std::left << std::setw(10) << species_symbol(species)
           << std::right << std::setw(16) << format_sci(d.species[species])
           << std::setw(9) << d.species.superparticle_count[static_cast<std::size_t>(s)]
           << "  " << layer_visible_char(view.species_layer_visible[static_cast<std::size_t>(s)])
           << "\n";
    }

    ss << "\nTotal Kr weight: " << format_sci(d.total_krypton_weight)
       << "\nKr inventory err: " << format_sci(d.krypton_charge_state_max_error, 1)
       << " (0 = conserved)"
       << "\nElectron weight: " << format_sci(d.electron_weight)
       << "\nIon weight:      " << format_sci(d.ion_weight)
       << "\nCharge balance:  " << format_sci(d.charge_balance_error(), 1)
       << "\nKr->Kr+ weight:  " << format_sci(d.cumulative_ionized_weight_by_channel[0])
       << "\n\nViewport draw: " << format_count(drawn_particles)
       << " / " << format_count(total_particles);
    if (total_particles > 0 && drawn_particles < total_particles) {
        const double pct = 100.0 * static_cast<double>(drawn_particles) /
            static_cast<double>(total_particles);
        ss << " (" << std::fixed << std::setprecision(1) << pct << "%)";
    }
    ss << "\nSim superparticles: " << sim.particles.size();

    if (sim.last_ionization_events > 0) {
        ss << "\nLast step ionizations: " << sim.last_ionization_events;
    }

    const std::string text = ss.str();
    output_->value(text.c_str());
    output_->redraw();
}

}  // namespace demoexcimer
