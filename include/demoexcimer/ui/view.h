#pragma once

#include <cstddef>

#include <FL/Fl_Gl_Window.H>

#include "demoexcimer/core/math.h"
#include "demoexcimer/simulation.h"
#include "demoexcimer/ui/view_params.h"

namespace demoexcimer {

class View : public Fl_Gl_Window {
public:
    View(int x, int y, int w, int h, const char* label = nullptr);

    Simulation& simulation() { return sim_; }
    const Simulation& simulation() const { return sim_; }

    ViewParams& view_params() { return view_; }
    const ViewParams& view_params() const { return view_; }

    std::size_t last_drawn_particles() const { return last_drawn_particles_; }
    std::size_t last_total_particles() const { return last_total_particles_; }

    void set_species_panel_open(bool open) { species_panel_open_ = open; }
    bool species_panel_open() const { return species_panel_open_; }

    void draw() override;
    void resize(int x, int y, int w, int h) override;

private:
    void setup_opengl();
    void update_fps();
    void draw_background();
    void draw_particles();
    void draw_charge_heatmap();
    void draw_field_overlay();
    void draw_plots();
    void draw_history_plot_charge_panel(int x, int y, int width, int height);
    void draw_species_population_plot(int x, int y, int width, int height);
    void draw_histogram_plot(
        int x, int y, int width, int height,
        const char* title, const DistributionStats& stats,
        float red, float green, float blue);
    template <typename Selector>
    void draw_history_plot(
        int x, int y, int width, int height,
        const char* title, Selector selector,
        double band_low, double band_high, bool log_scale);
    void draw_axes(int x, int y, int width, int height);
    void draw_filled_rect(int x, int y, int width, int height,
                          float r, float g, float b, float a);
    void draw_rect_outline(int x, int y, int width, int height,
                           float r, float g, float b, float a);
    void draw_text_overlay();
    void draw_string(int x, int y, const char* s);

    void set_particle_color(const Particle& p) const;

    Vec2 to_screen(const Vec2& pos_m) const;

    Simulation sim_;
    ViewParams view_;
    bool species_panel_open_ = false;
    std::size_t last_drawn_particles_ = 0;
    std::size_t last_total_particles_ = 0;
    double last_time_ = 0.0;
    double frame_accum_time_ = 0.0;
    int frame_count_ = 0;
};

}  // namespace demoexcimer
