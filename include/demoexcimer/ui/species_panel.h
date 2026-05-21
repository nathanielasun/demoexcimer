#pragma once

#include <cstddef>
#include <memory>

#include <FL/Fl_Output.H>
#include <FL/Fl_Window.H>

namespace demoexcimer {

class Simulation;
struct ViewParams;

class SpeciesPanel {
public:
    SpeciesPanel();
    ~SpeciesPanel();

    void show();
    void hide();
    void toggle();
    bool visible() const;

    void update_from(const Simulation& sim, const ViewParams& view,
                     std::size_t drawn_particles, std::size_t total_particles);

private:
    std::unique_ptr<Fl_Window> window_;
    Fl_Output* output_ = nullptr;
};

}  // namespace demoexcimer
