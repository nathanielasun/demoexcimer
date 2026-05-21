#pragma once

#include <array>
#include <memory>

#include <FL/Fl_Box.H>
#include <FL/Fl_Button.H>
#include <FL/Fl_Check_Button.H>
#include <FL/Fl_Choice.H>
#include <FL/Fl_Input.H>
#include <FL/Fl_Progress.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Scroll.H>
#include <FL/Fl_Slider.H>
#include <FL/Fl_Window.H>

#include "demoexcimer/core/species.h"
#include "demoexcimer/ui/species_panel.h"

namespace demoexcimer {

class View;

// FLTK ownership note: child widgets (Fl_Button, Fl_Input, Fl_Choice, ...)
// are owned by their parent Fl_Group and deleted when the group destructs.
// Only the top-level Fl_Window has no parent — wrap it in unique_ptr so the
// entire widget tree is freed deterministically on App destruction.
struct App {
    std::unique_ptr<Fl_Window> window;
    Fl_Group* layout = nullptr;
    View* view = nullptr;
    Fl_Scroll* controls = nullptr;
    int panel_width = 360;
    std::unique_ptr<SpeciesPanel> species_panel;

    Fl_Button* start_pause_button = nullptr;
    Fl_Button* reset_button = nullptr;
    Fl_Button* kick_button = nullptr;
    Fl_Button* export_button = nullptr;
    Fl_Button* hdf5_export_button = nullptr;

    Fl_Input* seed_count_input = nullptr;
    Fl_Input* kick_input = nullptr;

    Fl_Input* dt_input = nullptr;
    Fl_Input* pressure_input = nullptr;
    Fl_Input* gas_temperature_input = nullptr;
    Fl_Input* domain_width_input = nullptr;
    Fl_Input* domain_height_input = nullptr;
    Fl_Input* grid_cols_input = nullptr;
    Fl_Input* grid_rows_input = nullptr;
    Fl_Input* poisson_iterations_input = nullptr;
    Fl_Input* poisson_sor_omega_input = nullptr;
    Fl_Input* slab_thickness_input = nullptr;
    Fl_Input* seed_temperature_input = nullptr;
    Fl_Input* superparticle_weight_input = nullptr;
    Fl_Input* microwave_frequency_input = nullptr;
    Fl_Input* microwave_e0_input = nullptr;
    Fl_Input* hdf5_window_input = nullptr;
    Fl_Input* hdf5_interval_input = nullptr;
    Fl_Input* bounce_input = nullptr;

    Fl_Input* field_phase_input = nullptr;
    Fl_Input* field_angle_input = nullptr;
    Fl_Input* field_ellipticity_input = nullptr;
    Fl_Input* field_wave_number_input = nullptr;
    Fl_Input* magnetic_bz_input = nullptr;
    Fl_Choice* drive_mode_choice = nullptr;
    Fl_Check_Button* include_self_field_check = nullptr;
    Fl_Input* beam_waist_input = nullptr;
    Fl_Input* beam_center_x_input = nullptr;
    Fl_Input* beam_center_y_input = nullptr;
    Fl_Input* ebeam_power_input = nullptr;
    Fl_Input* ebeam_radius_input = nullptr;

    Fl_Check_Button* plots_check = nullptr;
    Fl_Check_Button* plot_log_check = nullptr;
    Fl_Check_Button* field_enabled_check = nullptr;
    Fl_Choice* polarization_choice = nullptr;
    Fl_Choice* boundary_choice = nullptr;
    Fl_Choice* plot_choice = nullptr;
    Fl_Choice* ion_density_stop_choice = nullptr;
    Fl_Choice* backend_choice = nullptr;
    Fl_Choice* bench_preset_choice = nullptr;
    Fl_Button* bench_run_button = nullptr;
    Fl_Box* status_box = nullptr;
    Fl_Progress* hdf5_progress = nullptr;
    Fl_Box* hdf5_progress_box = nullptr;

    Fl_Slider* particle_draw_slider = nullptr;
    Fl_Check_Button* heatmap_check = nullptr;
    Fl_Check_Button* field_overlay_check = nullptr;
    std::array<Fl_Check_Button*, kSpeciesCount> species_layer_checks{};
    Fl_Button* species_layers_all_button = nullptr;
    Fl_Button* species_layers_none_button = nullptr;
    Fl_Button* species_panel_button = nullptr;
};

int build_app(App& app, int window_w, int window_h, int panel_w, int argc, char** argv);

}  // namespace demoexcimer
